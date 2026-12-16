/*
md_render_meshlet.c

A mesh's meshlets for md_render (md_render_meshlets_t): meshoptimizer's clusterizer, then each meshlet's order
optimized and its vertices' positions quantized. On the CPU; the layout is flat arrays that a GPU pass could write as
well (a clusterizer on the GPU, for meshes made there).

THE GRID. A vertex's position is origin + step * q, q three unsigned integers below 2^24 (exact in a float), the grid
the mesh's own: a point that is a vertex of two meshlets has the same q in both, so the same position to the bit
whichever meshlet draws it (and whichever raster: the hardware's, or the compute kernel's), and the mesh stays
watertight. A meshlet stores its q less a base of its own, 16 bits an axis: its extent is then at most 65535 steps,
which sets the step (the largest meshlet's extent / 65534), or 2^24 steps the whole mesh's, whichever is coarser. A
meshlet a few Angstrom across on a mesh tens across: steps of about 10^-5 of a meshlet.

PACKED (position_bits 18..32): its q less its base in a uint32, position_bits of it, split between the axes by the
meshlet's own extent (bx bits for x, by, bz; in its header); the bits above them 0, free for a use of their own (a
sign, a flag): 32 - position_bits of them in every vertex, more in a small meshlet. The step is then the finest at
which every meshlet fits: for each, the bits its extents take at that step, bitlen(floor(extent / step) + 1) an axis (a
bound on its q's range, however the rounding falls), add up to position_bits at most. About the cube root of the
largest meshlet box's volume / 2^position_bits: a bit fewer, a step 2^(1/3) coarser.
*/

#include "md_render.h"

#include <core/md_allocator.h>
#include <core/md_log.h>

#include <meshoptimizer.h>

#include <float.h>
#include <math.h>
#include <string.h>

#define MESHLET_VERTS 64u
#define MESHLET_TRIS  64u
#define GRID_MAX      16777215u     /* 2^24 - 1: exact in a float */

static size_t align16(size_t x) { return (x + 15u) & ~(size_t)15u; }

static const float* pos_at(const float* p, size_t stride, uint32_t i) { return (const float*)((const char*)p + (size_t)i * stride); }

/* The bits a value up to r takes: 0 for 0 */
static uint32_t bitlen(uint64_t r) { uint32_t n = 0; while (r) { ++n; r >>= 1; } return n; }

/* Whether every meshlet's extents fit in `total` bits at step s (PACKED, above) */
static bool packed_fits(const double* ext, size_t n, double s, uint32_t total) {
    for (size_t m = 0; m < n; ++m) {
        uint32_t b = 0;
        for (int a = 0; a < 3; ++a) {
            const double r = floor(ext[3 * m + a] / s) + 1.0;
            if (r > 4294967295.0) return false;
            b += bitlen((uint64_t)r);
        }
        if (b > total) return false;
    }
    return true;
}

bool md_render_meshlets_build(md_render_meshlets_build_t* out, const md_render_meshlets_input_t* in, struct md_allocator_i* alloc) {
    if (!out) return false;
    memset(out, 0, sizeof(*out));
    if (!in) return false;
    const float* position = in->position;
    const uint32_t point_count = in->point_count, index_count = in->index_count;
    const uint32_t* index = in->index;
    const bool packed = in->position_bits != 0u && in->position_bits <= 32u;
    const uint32_t total = in->position_bits;
    if (in->position_bits != 0u && in->position_bits != 48u && (in->position_bits < 18u || in->position_bits > 32u)) {
        MD_LOG_ERROR("md_render_meshlets_build: position_bits are 48, or 18 to 32 (got %u)", in->position_bits);
        return false;
    }
    if (!position || !index || point_count == 0 || index_count == 0 || index_count % 3u != 0u) {
        MD_LOG_ERROR("md_render_meshlets_build: no positions, or no triangles (index_count a multiple of 3)");
        return false;
    }
    for (uint32_t i = 0; i < index_count; ++i) {
        if (index[i] >= point_count) {
            MD_LOG_ERROR("md_render_meshlets_build: index %u is %u, past the %u points", i, index[i], point_count);
            return false;
        }
    }
    if (!alloc) alloc = md_get_heap_allocator();
    const size_t stride = in->position_stride ? in->position_stride : 12u;

    const size_t max_m = meshopt_buildMeshletsBound(index_count, MESHLET_VERTS, MESHLET_TRIS);
    struct meshopt_Meshlet* ml = md_alloc(alloc, max_m * sizeof(*ml));
    unsigned int*  mv = md_alloc(alloc, max_m * MESHLET_VERTS * sizeof(unsigned int));
    unsigned char* mt = md_alloc(alloc, max_m * MESHLET_TRIS * 3u);
    if (!ml || !mv || !mt) {
        if (ml) md_free(alloc, ml, max_m * sizeof(*ml));
        if (mv) md_free(alloc, mv, max_m * MESHLET_VERTS * sizeof(unsigned int));
        if (mt) md_free(alloc, mt, max_m * MESHLET_TRIS * 3u);
        MD_LOG_ERROR("md_render_meshlets_build: out of memory");
        return false;
    }
    /* No cone weight: a triangle is seen from both sides, nothing is culled by its facing */
    const size_t n = meshopt_buildMeshlets(ml, mv, mt, index, index_count, position, point_count, stride, MESHLET_VERTS, MESHLET_TRIS, 0.0f);
    uint32_t nv = 0, nt = 0;
    for (size_t m = 0; m < n; ++m) {
        meshopt_optimizeMeshlet(mv + ml[m].vertex_offset, mt + ml[m].triangle_offset, ml[m].triangle_count, ml[m].vertex_count);
        nv += ml[m].vertex_count;
        nt += ml[m].triangle_count;
    }

    /* The grid: the mesh's box, the largest meshlet's extent (packed: each one's) */
    float lo[3] = { FLT_MAX, FLT_MAX, FLT_MAX }, hi[3] = { -FLT_MAX, -FLT_MAX, -FLT_MAX };
    double mext = 0.0;
    double* mlext = packed ? md_alloc(alloc, n * 3u * sizeof(double)) : NULL;     /* (exact: a float's difference rounds) */
    if (packed && !mlext) {
        md_free(alloc, ml, max_m * sizeof(*ml));
        md_free(alloc, mv, max_m * MESHLET_VERTS * sizeof(unsigned int));
        md_free(alloc, mt, max_m * MESHLET_TRIS * 3u);
        MD_LOG_ERROR("md_render_meshlets_build: out of memory");
        return false;
    }
    for (size_t m = 0; m < n; ++m) {
        float ml_lo[3] = { FLT_MAX, FLT_MAX, FLT_MAX }, ml_hi[3] = { -FLT_MAX, -FLT_MAX, -FLT_MAX };
        for (uint32_t k = 0; k < ml[m].vertex_count; ++k) {
            const float* p = pos_at(position, stride, mv[ml[m].vertex_offset + k]);
            for (int a = 0; a < 3; ++a) { ml_lo[a] = fminf(ml_lo[a], p[a]); ml_hi[a] = fmaxf(ml_hi[a], p[a]); }
        }
        for (int a = 0; a < 3; ++a) {
            lo[a] = fminf(lo[a], ml_lo[a]);
            hi[a] = fmaxf(hi[a], ml_hi[a]);
            if ((double)ml_hi[a] - ml_lo[a] > mext) mext = (double)ml_hi[a] - ml_lo[a];
            if (packed) mlext[3 * m + a] = (double)ml_hi[a] - ml_lo[a];
        }
    }
    double ext = 0.0;
    for (int a = 0; a < 3; ++a) if ((double)hi[a] - lo[a] > ext) ext = (double)hi[a] - lo[a];
    const double gstep = ext / (double)(GRID_MAX - 1u);         /* the finest: 2^24 steps the mesh */
    double step = mext / 65534.0;
    if (packed) {
        /* the finest step every meshlet fits at, between the grid's finest and one at which any fits (6 bits) */
        double s_lo = gstep > 0.0 ? gstep : 1.0e-30, s_hi = ext > 0.0 ? ext : 1.0;
        if (!packed_fits(mlext, n, s_lo, total)) {
            for (int it = 0; it < 64 && s_hi > s_lo * (1.0 + 1.0e-6); ++it) {
                const double mid = sqrt(s_lo * s_hi);
                if (packed_fits(mlext, n, mid, total)) s_hi = mid; else s_lo = mid;
            }
            step = s_hi;
        } else {
            step = s_lo;
        }
        /* as stored: a float, which must fit too */
        while (!packed_fits(mlext, n, (double)(float)step, total)) step *= 1.0 + 1.0e-6;
        md_free(alloc, mlext, n * 3u * sizeof(double));
    }
    if (gstep > step) step = gstep;
    if (!(step > 0.0)) step = 1.0;
    const float fstep = (float)step;

    const size_t head_b = (size_t)n * 32u, tri_b = (size_t)nt * 4u, ref_b = (size_t)nv * 4u, pos_b = (size_t)nv * (packed ? 4u : 8u);
    const size_t tri_o = align16(head_b), ref_o = tri_o + align16(tri_b), pos_o = ref_o + align16(ref_b), bytes = pos_o + align16(pos_b);
    uint8_t* data = md_alloc(alloc, bytes);
    bool ok = data != NULL;
    if (!ok) MD_LOG_ERROR("md_render_meshlets_build: out of memory (%zu bytes)", bytes);
    float max_err = 0.0f;
    if (ok) {
        memset(data, 0, bytes);
        uint32_t* head = (uint32_t*)data;
        uint32_t* tri  = (uint32_t*)(data + tri_o);
        uint32_t* ref  = (uint32_t*)(data + ref_o);
        uint32_t* pos  = (uint32_t*)(data + pos_o);
        uint32_t vo = 0, to = 0;
        for (size_t m = 0; m < n && ok; ++m) {
            const uint32_t vc = ml[m].vertex_count, tc = ml[m].triangle_count;
            uint32_t q[MESHLET_VERTS][3];
            uint32_t base[3] = { GRID_MAX, GRID_MAX, GRID_MAX };
            for (uint32_t k = 0; k < vc; ++k) {
                const float* p = pos_at(position, stride, mv[ml[m].vertex_offset + k]);
                for (int a = 0; a < 3; ++a) {
                    double g = floor(((double)p[a] - lo[a]) / (double)fstep + 0.5);     /* (fstep: the grid as stored, so that anyone can redo it) */
                    if (g < 0.0) g = 0.0;
                    if (g > (double)GRID_MAX) g = (double)GRID_MAX;
                    q[k][a] = (uint32_t)g;
                    if (q[k][a] < base[a]) base[a] = q[k][a];
                }
            }
            /* packed: the bits each axis takes, of its q's range */
            uint32_t bits[3] = { 16u, 16u, 16u };
            if (packed) {
                for (int a = 0; a < 3; ++a) {
                    uint32_t r = 0;
                    for (uint32_t k = 0; k < vc; ++k) if (q[k][a] - base[a] > r) r = q[k][a] - base[a];
                    bits[a] = bitlen(r);
                }
                if (bits[0] + bits[1] + bits[2] > total) { ok = false; MD_LOG_ERROR("md_render_meshlets_build: meshlet %zu takes more than %u bits", m, total); }
            }
            float dec[MESHLET_VERTS][3];
            for (uint32_t k = 0; k < vc; ++k) {
                const uint32_t pi = mv[ml[m].vertex_offset + k];
                uint32_t d[3];
                double e2 = 0.0;
                for (int a = 0; a < 3; ++a) {
                    d[a] = q[k][a] - base[a];
                    if (!packed && d[a] > 0xFFFFu) { ok = false; MD_LOG_ERROR("md_render_meshlets_build: meshlet %zu spans more than the grid's 16 bits", m); }
                    dec[k][a] = fmaf(fstep, (float)(base[a] + d[a]), lo[a]);     /* as the GPU decodes (meshlet_pos) */
                    const double e = (double)dec[k][a] - pos_at(position, stride, pi)[a];
                    e2 += e * e;
                }
                if ((float)sqrt(e2) > max_err) max_err = (float)sqrt(e2);
                ref[vo + k] = pi;
                if (packed) {
                    uint32_t w = d[0];
                    if (bits[0] < 32u) w |= d[1] << bits[0];
                    if (bits[0] + bits[1] < 32u) w |= d[2] << (bits[0] + bits[1]);
                    pos[vo + k] = w;
                } else {
                    pos[2u * (vo + k) + 0u] = (d[0] & 0xFFFFu) | ((d[1] & 0xFFFFu) << 16);
                    pos[2u * (vo + k) + 1u] = d[2] & 0xFFFFu;
                }
            }
            float edge = 0.0f;
            const unsigned char* t = mt + ml[m].triangle_offset;
            for (uint32_t k = 0; k < tc; ++k) {
                const uint32_t c0 = t[3u * k], c1 = t[3u * k + 1u], c2 = t[3u * k + 2u];
                tri[to + k] = c0 | (c1 << 8) | (c2 << 16);
                const uint32_t cs[3] = { c0, c1, c2 };
                for (int e = 0; e < 3; ++e) {
                    const float* a = dec[cs[e]];
                    const float* b = dec[cs[(e + 1) % 3]];
                    const float dx = a[0] - b[0], dy = a[1] - b[1], dz = a[2] - b[2];
                    const float l = sqrtf(dx * dx + dy * dy + dz * dz);
                    if (l > edge) edge = l;
                }
            }
            uint32_t* h = head + 8u * m;
            h[0] = vo;
            h[1] = to;
            h[2] = vc | (tc << 8);
            memcpy(&h[3], &edge, 4);
            h[4] = base[0];
            h[5] = base[1];
            h[6] = base[2];
            h[7] = packed ? (1u << 31) | bits[0] | (bits[1] << 8) | (bits[2] << 16) : 0u;
            vo += vc;
            to += tc;
        }
    }
    md_free(alloc, ml, max_m * sizeof(*ml));
    md_free(alloc, mv, max_m * MESHLET_VERTS * sizeof(unsigned int));
    md_free(alloc, mt, max_m * MESHLET_TRIS * 3u);
    if (!ok) {
        if (data) md_free(alloc, data, bytes);
        return false;
    }
    out->desc.data          = 0;
    out->desc.meshlet_count = (uint32_t)n;
    out->desc.tri_offset    = (uint32_t)tri_o;
    out->desc.ref_offset    = (uint32_t)ref_o;
    out->desc.pos_offset    = (uint32_t)pos_o;
    out->desc.origin[0]     = lo[0];
    out->desc.origin[1]     = lo[1];
    out->desc.origin[2]     = lo[2];
    out->desc.step          = fstep;
    out->data               = data;
    out->bytes              = bytes;
    out->element_count      = (uint32_t)n * MESHLET_TRIS;
    out->triangle_count     = nt;
    out->vertex_count       = nv;
    out->max_error          = max_err;
    return true;
}

void md_render_meshlets_free(md_render_meshlets_build_t* m, struct md_allocator_i* alloc) {
    if (!m) return;
    if (!alloc) alloc = md_get_heap_allocator();
    if (m->data) md_free(alloc, m->data, m->bytes);
    memset(m, 0, sizeof(*m));
}
