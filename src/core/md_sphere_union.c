#include <core/md_sphere_union.h>

#include <core/md_allocator.h>
#include <core/md_array.h>
#include <core/md_common.h>
#include <core/md_spatial_acc.h>
#include <core/md_vec_math.h>

#include <float.h>
#include <math.h>

#define NONE UINT32_MAX

typedef struct {
    uint32_t i, j;
} pair_t;

typedef struct {
    const md_float4_t* sphere;
    md_array(pair_t) pairs;
    md_allocator_i* alloc;
} pairs_t;

static inline double distance(md_float4_t a, md_float4_t b) {
    const double x = (double)a.x - (double)b.x, y = (double)a.y - (double)b.y, z = (double)a.z - (double)b.z;
    return sqrt(x * x + y * y + z * z);
}

// Those which overlap, of all that are near
static void pairs_add(const uint32_t* i, const uint32_t* j, const float* d2, size_t count, void* user) {
    pairs_t* p = user;
    for (size_t k = 0; k < count; ++k) {
        const float r = p->sphere[i[k]].w + p->sphere[j[k]].w;
        if (d2[k] < r * r) {
            const pair_t pair = {i[k], j[k]};
            md_array_push(p->pairs, pair, p->alloc);
        }
    }
}

// What b cuts from a. They overlap, and neither is inside of the other
static md_float4_t cap_of(md_float4_t a, md_float4_t b) {
    const double d = distance(a, b), ra = a.w, rb = b.w;
    return md_float4_set((float)((b.x - a.x) / d), (float)((b.y - a.y) / d), (float)((b.z - a.z) / d), (float)((ra * ra + d * d - rb * rb) / (2.0 * ra * d)));
}

// The largest first, which hides the most, without those that are within a larger one. Returns how many are left
static uint32_t caps_reduce(md_float4_t* cap, uint32_t count) {
    for (uint32_t i = 1; i < count; ++i) {
        const md_float4_t c = cap[i];
        uint32_t k = i;
        for (; k > 0 && cap[k - 1].w > c.w; --k) cap[k] = cap[k - 1];
        cap[k] = c;
    }
    uint32_t kept = 0;
    for (uint32_t i = 0; i < count; ++i) {
        const md_float4_t c = cap[i];
        const float s = sqrtf(MD_MAX(1.0f - c.w * c.w, 0.0f));
        bool within = false;
        for (uint32_t k = 0; k < kept && !within; ++k) {
            // The angle between them and that of the smaller are together no more than that of the larger
            const md_float4_t l = cap[k];
            within = l.x * c.x + l.y * c.y + l.z * c.z >= l.w * c.w + s * sqrtf(MD_MAX(1.0f - l.w * l.w, 0.0f));
        }
        if (!within) cap[kept++] = c;
    }
    return kept;
}

void md_sphere_union_init(md_sphere_union_t* out, const md_float4_t* spheres, size_t count, md_allocator_i* alloc) {
    MD_ASSERT(out && alloc);
    MD_ASSERT(spheres || count == 0);
    *out = (md_sphere_union_t){.alloc = alloc};
    md_allocator_i* heap = md_get_heap_allocator();

    md_array(md_float4_t) sphere = 0;
    md_array(uint32_t)    index  = 0;
    float radius_max = 0.0f;
    for (size_t i = 0; i < count; ++i) {
        const md_float4_t s = spheres[i];
        if (!(s.w > 0.0f) || !isfinite(s.x + s.y + s.z + s.w)) continue;
        md_array_push(sphere, s, heap);
        md_array_push(index, (uint32_t)i, heap);
        radius_max = MD_MAX(radius_max, s.w);
    }
    const size_t n = md_array_size(sphere);
    if (n == 0) return;

    pairs_t p = {.sphere = sphere, .alloc = heap};
    const double cutoff = 2.0 * (double)radius_max;
    md_spatial_acc_t acc = {.alloc = heap};
    md_spatial_acc_init(&acc, &(md_spatial_acc_desc_t){.xyz = sphere[0].elem, .stride = sizeof(md_float4_t), .count = n, .cutoff = cutoff});
    md_spatial_acc_for_each_internal_pair_within_cutoff(&acc, cutoff, pairs_add, &p);
    md_spatial_acc_free(&acc);

    // Those inside of another one have nothing on the surface, and what they cut from others that one cuts as well. Of two that are
    // the same the first one is kept
    const size_t bytes = sizeof(uint32_t) * (n + 1);
    uint32_t* place  = md_alloc(heap, bytes);       // Of each, among those kept
    uint32_t* offset = md_alloc(heap, bytes);
    md_memset(place,  0, bytes);
    md_memset(offset, 0, bytes);
    for (size_t k = 0; k < md_array_size(p.pairs); ++k) {
        const uint32_t i = MD_MIN(p.pairs[k].i, p.pairs[k].j), j = MD_MAX(p.pairs[k].i, p.pairs[k].j);
        const double d = distance(sphere[i], sphere[j]), ri = sphere[i].w, rj = sphere[j].w;
        if (d + rj <= ri)      place[j] = NONE;
        else if (d + ri <= rj) place[i] = NONE;
    }
    uint32_t kept = 0;
    for (size_t i = 0; i < n; ++i) {
        if (place[i] != NONE) place[i] = kept++;
    }

    // The caps of each, one after another
    size_t cap_count = 0;
    for (size_t k = 0; k < md_array_size(p.pairs); ++k) {
        pair_t* pair = &p.pairs[k];
        if (place[pair->i] == NONE || place[pair->j] == NONE || distance(sphere[pair->i], sphere[pair->j]) >= (double)sphere[pair->i].w + (double)sphere[pair->j].w) {
            pair->i = pair->j = NONE;
            continue;
        }
        offset[place[pair->i] + 1] += 1;
        offset[place[pair->j] + 1] += 1;
        cap_count += 2;
    }
    for (size_t i = 0; i < kept; ++i) offset[i + 1] += offset[i];

    md_array_resize(out->sphere,     kept, alloc);
    md_array_resize(out->index,      kept, alloc);
    md_array_resize(out->cap_offset, kept + 1, alloc);
    md_array_resize(out->cap,        MD_MAX(cap_count, 1), alloc);
    for (size_t k = 0; k < md_array_size(p.pairs); ++k) {
        const pair_t pair = p.pairs[k];
        if (pair.i == NONE) continue;
        out->cap[offset[place[pair.i]]++] = cap_of(sphere[pair.i], sphere[pair.j]);
        out->cap[offset[place[pair.j]]++] = cap_of(sphere[pair.j], sphere[pair.i]);
    }

    // Each offset is at the end of its own by now, which is where the next one begins
    out->bounds_min = (md_float3_t){ FLT_MAX,  FLT_MAX,  FLT_MAX};
    out->bounds_max = (md_float3_t){-FLT_MAX, -FLT_MAX, -FLT_MAX};
    uint32_t beg = 0, to = 0;
    for (size_t i = 0; i < n; ++i) {
        const uint32_t at = place[i];
        if (at == NONE) continue;
        const md_float4_t s = sphere[i];
        const uint32_t end = offset[at];
        const uint32_t left = caps_reduce(out->cap + beg, end - beg);
        for (uint32_t k = 0; k < left; ++k) out->cap[to + k] = out->cap[beg + k];
        out->sphere[at]     = s;
        out->index[at]      = index[i];
        out->cap_offset[at] = to;
        to += left;
        beg = end;
        for (int k = 0; k < 3; ++k) {
            out->bounds_min.elem[k] = MD_MIN(out->bounds_min.elem[k], s.elem[k] - s.w);
            out->bounds_max.elem[k] = MD_MAX(out->bounds_max.elem[k], s.elem[k] + s.w);
        }
    }
    out->cap_offset[kept] = to;
    out->count       = kept;
    out->index_count = kept;
    out->cap_count   = to;

    md_free(heap, place,  bytes);
    md_free(heap, offset, bytes);
    md_array_free(p.pairs, heap);
    md_array_free(sphere,  heap);
    md_array_free(index,   heap);
}

void md_sphere_union_free(md_sphere_union_t* u) {
    MD_ASSERT(u);
    if (u->alloc) {
        md_array_free(u->sphere,     u->alloc);
        md_array_free(u->index,      u->alloc);
        md_array_free(u->cap_offset, u->alloc);
        md_array_free(u->cap,        u->alloc);
    }
    *u = (md_sphere_union_t){.alloc = u->alloc};
}

bool md_sphere_union_exposed(const md_sphere_union_t* u, uint32_t i, md_float3_t normal) {
    MD_ASSERT(u && i < u->count);
    for (uint32_t k = u->cap_offset[i]; k < u->cap_offset[i + 1]; ++k) {
        const md_float4_t c = u->cap[k];
        if (normal.x * c.x + normal.y * c.y + normal.z * c.z > c.w) return false;
    }
    return true;
}
