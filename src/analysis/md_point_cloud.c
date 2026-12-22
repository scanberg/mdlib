// Point clouds: points over the frames, made into volumes (md_point_cloud.h)

#include "md_point_cloud.h"

#include <core/md_allocator.h>
#include <core/md_common.h>
#include <core/md_log.h>
#include <core/md_str.h>
#include <md_attributes.h>

#include <stdio.h>

#include <math.h>

void md_point_cloud_layout(uint32_t bits[4], uint32_t num_groups, const double len[3]) {
    uint32_t g = 0, p = 11;
    if (num_groups > 32)      { g = 8; p = 8; }
    else if (num_groups > 4)  { g = 5; p = 9; }
    else if (num_groups > 1)  { g = 2; p = 10; }
    for (int a = 0; a < 3; ++a) bits[a] = p;
    bits[3] = g;
    if (g == 0) {
        // 32 bits of position: the shortest axis takes the 10
        int s = 0;
        for (int a = 1; a < 3; ++a) if (len[a] < len[s]) s = a;
        bits[s] = 10;
    }
}

void md_point_cloud_deposit(int64_t* sum, const uint32_t dims[3], const md_point_cloud_box_t* box, const uint32_t* codes,
                            const float* weights, size_t n, const double* group_weights, const uint8_t* group_mask, double scale) {
    const bool periodic = box->periodic;
    for (size_t i = 0; i < n; ++i) {
        double u[3];
        uint32_t grp;
        md_point_cloud_decode(box, codes[i], u, &grp);
        if (group_mask && !group_mask[grp]) continue;
        const double gw = group_weights ? group_weights[grp] : 1.0;
        if (gw == 0.0) continue;
        const float w = (float)((weights ? (double)weights[i] : 1.0) * gw * scale);
        if (w == 0.0f) continue;
        int64_t i0[3];
        double f[3];
        for (int a = 0; a < 3; ++a) {
            // Grid positions, voxel centres at whole numbers
            const double g = u[a] * dims[a] - 0.5;
            const double fl = floor(g);
            i0[a] = (int64_t)fl;
            f[a] = g - fl;
        }
        for (int dx = 0; dx < 2; ++dx) {
            int64_t ix = i0[0] + dx;
            if (periodic) ix = ((ix % dims[0]) + dims[0]) % dims[0];
            else if (ix < 0 || ix >= dims[0]) continue;
            const double wx = dx ? f[0] : 1.0 - f[0];
            for (int dy = 0; dy < 2; ++dy) {
                int64_t iy = i0[1] + dy;
                if (periodic) iy = ((iy % dims[1]) + dims[1]) % dims[1];
                else if (iy < 0 || iy >= dims[1]) continue;
                const double wy = dy ? f[1] : 1.0 - f[1];
                for (int dz = 0; dz < 2; ++dz) {
                    int64_t iz = i0[2] + dz;
                    if (periodic) iz = ((iz % dims[2]) + dims[2]) % dims[2];
                    else if (iz < 0 || iz >= dims[2]) continue;
                    const double wz = dz ? f[2] : 1.0 - f[2];
                    const int64_t c = (int64_t)llround((double)w * wx * wy * wz * MD_POINT_CLOUD_ONE);
                    if (c) sum[((size_t)ix * dims[1] + (size_t)iy) * dims[2] + (size_t)iz] += c;
                }
            }
        }
    }
}

double md_point_cloud_sigma_voxels(double sigma, double step) {
    if (!(sigma > 0.0) || !(step > 0.0)) return 0.0;
    const double s2 = sigma * sigma - step * step / 6.0;
    return s2 > 0.0 ? sqrt(s2) / step : 0.0;
}

void md_volume_smooth(float* v, const uint32_t dims[3], const double sigma[3], bool periodic) {
    md_allocator_i* heap = md_get_heap_allocator();
    for (int a = 0; a < 3; ++a) {
        const double s = sigma[a];
        const int r = (int)ceil(3.0 * s);
        if (!(s > 0.0) || r < 1) continue;
        float* kern = md_alloc(heap, (2 * (size_t)r + 1) * sizeof(float));
        double tot = 0.0;
        for (int i = -r; i <= r; ++i) tot += exp(-0.5 * (double)i * i / (s * s));
        for (int i = -r; i <= r; ++i) kern[i + r] = (float)(exp(-0.5 * (double)i * i / (s * s)) / tot);
        const uint32_t n = dims[a];
        float* line = md_alloc(heap, (size_t)n * sizeof(float));
        const size_t stride[3] = {(size_t)dims[1] * dims[2], dims[2], 1};
        const int b = (a + 1) % 3, c = (a + 2) % 3;
        for (uint32_t i = 0; i < dims[b]; ++i) {
            for (uint32_t j = 0; j < dims[c]; ++j) {
                float* base = v + i * stride[b] + j * stride[c];
                for (uint32_t x = 0; x < n; ++x) line[x] = base[x * stride[a]];
                for (uint32_t x = 0; x < n; ++x) {
                    double acc = 0.0;
                    for (int t = -r; t <= r; ++t) {
                        int64_t y = (int64_t)x + t;
                        if (periodic) y = ((y % n) + n) % n;
                        else if (y < 0 || y >= n) continue;
                        acc += (double)kern[t + r] * line[y];
                    }
                    base[x * stride[a]] = (float)acc;
                }
            }
        }
        md_free(heap, line, (size_t)n * sizeof(float));
        md_free(heap, kern, (2 * (size_t)r + 1) * sizeof(float));
    }
}

static double det3(const double A[3][3]) {
    return A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0]) +
           A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
}

static bool has_cell(const double* c) {
    return c && fabs(det3((const double(*)[3])c)) > 0.0;
}

// The grid of a volume of pc, what its frames added, and the voxel volume its shares are of
static bool grid_of(md_point_cloud_grid_t* out, double* out_vref, const md_point_cloud_t* pc, const md_point_cloud_volume_desc_t* desc) {
    static const md_point_cloud_volume_desc_t none = {0};
    if (!desc) desc = &none;
    if (!pc || pc->num_frames < 0 || (pc->num_frames && (!pc->offsets || !pc->added || !pc->bulk)) || !pc->num_groups ||
        pc->num_groups > MD_POINT_CLOUD_MAX_GROUPS || (pc->box.periodic && pc->num_frames && !pc->cells)) {
        return false;
    }
    uint32_t dims[3];
    for (int a = 0; a < 3; ++a) dims[a] = desc->dims[a] ? desc->dims[a] : pc->dims[a];
    if (!dims[0] || !dims[1] || !dims[2]) return false;
    const size_t nv = (size_t)dims[0] * dims[1] * dims[2];
    const int64_t nf = pc->num_frames;
    const uint8_t* chosen = desc->frames;
    md_point_cloud_grid_t g = {.dims = {dims[0], dims[1], dims[2]}, .bulk = NAN};
    double bulk = 0.0, mean[3][3] = {{0}}, vref = 0.0;
    uint64_t bulk_n = 0, cells_n = 0;
    for (int64_t f = 0; f < nf; ++f) {
        const double* cf = pc->cells ? pc->cells + 9 * f : NULL;
        // Over a cell, shares are of the first cell's voxels, whichever frames are chosen
        if (pc->box.periodic && vref == 0.0 && has_cell(cf)) vref = fabs(det3((const double(*)[3])cf)) / (double)nv;
        if (chosen && !chosen[f]) continue;
        g.added += pc->added[f];
        if (!isnan(pc->bulk[f])) { bulk += pc->bulk[f]; bulk_n += 1; }
        if (pc->box.periodic && has_cell(cf)) {
            for (int q = 0; q < 3; ++q) for (int c = 0; c < 3; ++c) mean[q][c] += cf[3 * q + c];
            cells_n += 1;
        }
    }
    if (bulk_n) g.bulk = bulk / (double)bulk_n;
    if (pc->box.periodic) {
        for (int q = 0; q < 3; ++q) for (int c = 0; c < 3; ++c) g.basis[q][c] = cells_n ? mean[q][c] / (double)cells_n / dims[q] : 0.0;
    } else {
        for (int q = 0; q < 3; ++q) {
            g.origin[q] = pc->box.origin[q];
            for (int c = 0; c < 3; ++c) g.basis[q][c] = pc->box.axes[q][c] / dims[q];
        }
        vref = fabs(det3(g.basis));
    }
    *out = g;
    if (out_vref) *out_vref = vref;
    return true;
}

bool md_point_cloud_grid(md_point_cloud_grid_t* out, const md_point_cloud_t* pc, const md_point_cloud_volume_desc_t* desc) {
    return out && grid_of(out, NULL, pc, desc);
}

size_t md_point_cloud_volume(float* out, size_t cap, md_point_cloud_grid_t* grid, const md_point_cloud_t* pc, const md_point_cloud_volume_desc_t* desc) {
    static const md_point_cloud_volume_desc_t none = {0};
    if (!desc) desc = &none;
    md_point_cloud_grid_t g;
    double vref = 0.0;
    if (!grid_of(&g, &vref, pc, desc)) return 0;
    const uint32_t* dims = g.dims;
    const size_t nv = (size_t)dims[0] * dims[1] * dims[2];
    if (!out || cap < nv) return nv;
    const int64_t nf = pc->num_frames;
    const uint8_t* chosen = desc->frames;
    const double* gw = desc->group_weights ? desc->group_weights : pc->group_weights;
    const double norm = g.added && vref > 0.0 ? 1.0 / (MD_POINT_CLOUD_ONE * vref * (double)g.added) : 0.0;

    // The groups by their smoothing: one pass for each distinct sigma. The desc's, else the cloud's for every group, else
    // (the cloud's NaN: none was given) each group's own
    const double sigma0 = desc->sigma_given ? desc->sigma : pc->sigma;
    double sig[MD_POINT_CLOUD_MAX_GROUPS];
    for (uint32_t k = 0; k < pc->num_groups; ++k) {
        sig[k] = desc->group_sigmas ? desc->group_sigmas[k] : !isnan(sigma0) ? sigma0 : pc->group_sigmas ? pc->group_sigmas[k] : 0.0;
        if (!(sig[k] > 0.0)) sig[k] = 0.0;
    }
    uint8_t done[MD_POINT_CLOUD_MAX_GROUPS] = {0}, mask[MD_POINT_CLOUD_MAX_GROUPS];
    md_allocator_i* heap = md_get_heap_allocator();
    int64_t* sum = md_alloc(heap, nv * sizeof(int64_t));
    float* part = NULL;
    if (!sum) { MD_LOG_ERROR("md_point_cloud_volume: %zu voxels do not fit in memory", nv); return 0; }
    md_memset(out, 0, nv * sizeof(float));
    bool first = true;
    for (uint32_t k0 = 0; k0 < pc->num_groups; ++k0) {
        if (done[k0]) continue;
        for (uint32_t k = 0; k < pc->num_groups; ++k) { mask[k] = !done[k] && sig[k] == sig[k0]; done[k] |= mask[k]; }
        md_memset(sum, 0, nv * sizeof(int64_t));
        for (int64_t f = 0; f < nf; ++f) {
            if (chosen && !chosen[f]) continue;
            const uint64_t beg = pc->offsets[f], end = pc->offsets[f + 1];
            if (end <= beg) continue;
            double scale = 1.0;
            if (pc->box.periodic) {
                const double* cf = pc->cells + 9 * f;
                const double v = has_cell(cf) ? fabs(det3((const double(*)[3])cf)) / (double)nv : 0.0;
                scale = v > 0.0 ? vref / v : 1.0;
            }
            md_point_cloud_deposit(sum, dims, &pc->box, pc->codes + beg, pc->weights ? pc->weights + beg : NULL, (size_t)(end - beg), gw, mask, scale);
        }
        // The first pass is written in place, the others beside it and added
        float* dst = first ? out : part;
        if (!dst) {
            part = md_alloc(heap, nv * sizeof(float));
            if (!part) { md_free(heap, sum, nv * sizeof(int64_t)); MD_LOG_ERROR("md_point_cloud_volume: %zu voxels do not fit in memory", nv); return 0; }
            dst = part;
        }
        for (size_t i = 0; i < nv; ++i) dst[i] = (float)((double)sum[i] * norm);
        if (sig[k0] > 0.0) {
            double s[3];
            for (int a = 0; a < 3; ++a) {
                const double step = sqrt(g.basis[a][0] * g.basis[a][0] + g.basis[a][1] * g.basis[a][1] + g.basis[a][2] * g.basis[a][2]);
                s[a] = md_point_cloud_sigma_voxels(sig[k0], step);
            }
            md_volume_smooth(dst, dims, s, pc->box.periodic);
        }
        if (!first) for (size_t i = 0; i < nv; ++i) out[i] += part[i];
        first = false;
    }
    if (part) md_free(heap, part, nv * sizeof(float));
    md_free(heap, sum, nv * sizeof(int64_t));
    if (grid) *grid = g;
    return nv;
}

// <prefix>/points/<leaf> of type and count values, its data; NULL when it is not so. Any count when count is 0.
static const void* points_attr(const md_attributes_t* at, const char* prefix, const char* leaf, md_attribute_type_t type, size_t count, size_t* out_count) {
    char path[256];
    snprintf(path, sizeof(path), "%s/points/%s", prefix, leaf);
    const md_attribute_t* a = md_attributes_find(at, md_str_from_cstr(path));
    if (!a || a->format.type != type || a->format.components != 1 || !a->data) return NULL;
    const size_t n = md_attribute_value_count(&a->format);
    if (count && n != count) return NULL;
    if (out_count) *out_count = n;
    return a->data;
}

bool md_point_cloud_from_attributes(md_point_cloud_t* out, const md_attributes_t* at, const char* prefix) {
    if (!out || !at || !prefix) return false;
    md_memset(out, 0, sizeof(*out));
    const uint32_t* bits = points_attr(at, prefix, "bits", MD_ATTRIBUTE_TYPE_U32, 4, NULL);
    const double* origin = points_attr(at, prefix, "origin", MD_ATTRIBUTE_TYPE_F64, 3, NULL);
    const double* axes = points_attr(at, prefix, "axes", MD_ATTRIBUTE_TYPE_F64, 9, NULL);
    const double* pad = points_attr(at, prefix, "pad", MD_ATTRIBUTE_TYPE_F64, 3, NULL);
    const uint8_t* periodic = points_attr(at, prefix, "periodic", MD_ATTRIBUTE_TYPE_U8, 1, NULL);
    const uint32_t* dims = points_attr(at, prefix, "dims", MD_ATTRIBUTE_TYPE_U32, 3, NULL);
    const double* sigma = points_attr(at, prefix, "sigma", MD_ATTRIBUTE_TYPE_F64, 1, NULL);
    size_t no = 0, ng = 0;
    const uint64_t* offsets = points_attr(at, prefix, "offsets", MD_ATTRIBUTE_TYPE_U64, 0, &no);
    const double* gw = points_attr(at, prefix, "group_weights", MD_ATTRIBUTE_TYPE_F64, 0, &ng);
    // Each group's own smoothing, of the same groups
    const double* gs = ng ? points_attr(at, prefix, "group_sigmas", MD_ATTRIBUTE_TYPE_F64, ng, NULL) : NULL;
    if (!bits || !origin || !axes || !pad || !periodic || !dims || !sigma || !offsets || no < 1 || !gw || !gs || !ng || ng > MD_POINT_CLOUD_MAX_GROUPS) return false;
    if (bits[0] + bits[1] + bits[2] + bits[3] > 32 || (bits[3] < 8 && ng > (1ull << bits[3]))) return false;
    const size_t nf = no - 1;
    const uint64_t np = offsets[nf];
    for (size_t f = 0; f < nf; ++f) if (offsets[f] > offsets[f + 1]) return false;
    const uint32_t* codes = np ? points_attr(at, prefix, "codes", MD_ATTRIBUTE_TYPE_U32, (size_t)np, NULL) : NULL;
    const uint32_t* added = nf ? points_attr(at, prefix, "added", MD_ATTRIBUTE_TYPE_U32, nf, NULL) : NULL;
    const double* bulk = nf ? points_attr(at, prefix, "bulk", MD_ATTRIBUTE_TYPE_F64, nf, NULL) : NULL;
    const double* cells = nf && *periodic ? points_attr(at, prefix, "cells", MD_ATTRIBUTE_TYPE_F64, nf * 9, NULL) : NULL;
    if ((np && !codes) || (nf && (!added || !bulk)) || (nf && *periodic && !cells)) return false;
    // Weights of their own, when the points keep them
    char path[256];
    snprintf(path, sizeof(path), "%s/points/weights", prefix);
    const float* weights = NULL;
    if (np && md_attributes_find(at, md_str_from_cstr(path))) {
        weights = points_attr(at, prefix, "weights", MD_ATTRIBUTE_TYPE_F32, (size_t)np, NULL);
        if (!weights) return false;
    }
    for (int q = 0; q < 3; ++q) {
        out->box.origin[q] = origin[q];
        out->box.pad[q] = pad[q];
        out->dims[q] = dims[q];
        for (int c = 0; c < 3; ++c) out->box.axes[q][c] = axes[3 * q + c];
    }
    for (int a = 0; a < 4; ++a) out->box.bits[a] = bits[a];
    out->box.periodic = *periodic != 0;
    out->sigma = *sigma;
    out->num_frames = (int64_t)nf;
    out->offsets = offsets;
    out->codes = codes;
    out->weights = weights;
    out->added = added;
    out->bulk = bulk;
    out->cells = cells;
    out->num_groups = (uint32_t)ng;
    out->group_weights = gw;
    out->group_sigmas = gs;
    return true;
}
