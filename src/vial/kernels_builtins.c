// The interpreter's built-ins: geometry, properties, reductions, math and the array functions. Each takes its
// arguments by parameter, as the check bound them. Built with floating-point contraction off, like kernels.c.

// No contraction: where a multiply and an add fuse is the IR's decision (VIAL_IR_FMA). GCC and Clang get
// -ffp-contract=off for this file from CMake; MSVC's /fp:contract is taken back here, which it allows per file.
#if defined(_MSC_VER) && !defined(__clang__)
#pragma fp_contract(off)
#endif

#include "interp.h"
#include "infer_internal.h"
#include "ast.h"
#include "accum.h"

#include <md_system.h>
#include <md_system_state.h>
#include <core/md_bitset.h>
#include <core/md_hash.h>
#include <md_bond.h>
#include <md_hbond.h>
#include <md_interaction.h>
#include <md_contact.h>
#include <md_dssp.h>
#include <md_pucker.h>
#include <md_attributes.h>
#include <md_element.h>
#include <md_point_cloud.h>
#include <core/md_geom.h>
#include <core/md_simd.h>
#include <core/md_spatial_acc.h>
#include <core/md_allocator.h>
#include <core/md_array.h>
#include <core/md_common.h>
#include <core/md_vec_math.h>

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#define DEG_PER_RAD 57.29577951308232
#define RAD_PER_DEG 0.017453292519943295

bool vial_k_index_set(vial_kctx_t* k, const vial_val_t* a, const vial_index_item_t* it, vial_val_t* out);

typedef struct bargs_t {
    const vial_val_t* const* v;
    const md_str_t*      names;
    uint32_t          n;
} bargs_t;

// An argument by parameter name when the check bound them, or else the pos-th positional one; NULL when not given
static const vial_val_t* arg(const bargs_t* a, const char* name, uint32_t pos) {
    bool bound = false;
    for (uint32_t i = 0; i < a->n; ++i) {
        if (!a->names[i].len) continue;
        if (a->names[i].ptr[0] == name[0] && md_str_eq(a->names[i], md_str_from_cstr(name))) return a->v[i];
        if (i == 0) bound = true;   // a bound call names its first parameter
    }
    if (bound) return NULL;
    uint32_t p = 0;
    for (uint32_t i = 0; i < a->n; ++i) {
        if (a->names[i].len) continue;
        if (p++ == pos) return a->v[i];
    }
    return NULL;
}

// The type of the i-th argument as the IR has it
static const vial_type_t* arg_type(vial_kctx_t* k, const bargs_t* a, const vial_val_t* v) {
    for (uint32_t i = 0; i < a->n; ++i) {
        if (a->v[i] == v) return &k->in->ir->values[k->in->ir->args[k->op->arg_beg + i]].type;
    }
    return NULL;
}

static double num_at(const vial_val_t* v, size_t i) {
    switch (v->dtype) {
    case VIAL_DT_BOOL:    return ((const uint8_t*)v->data)[i];
    case VIAL_DT_INT:     return ((const int32_t*)v->data)[i];
    case VIAL_DT_FLOAT:   return ((const float*)v->data)[i];
    case VIAL_DT_FLOAT64: return ((const double*)v->data)[i];
    default:              return 0.0;
    }
}

static bool is_num(uint8_t dt) { return dt == VIAL_DT_BOOL || dt == VIAL_DT_INT || dt == VIAL_DT_FLOAT || dt == VIAL_DT_FLOAT64; }


static bool str_is(const vial_val_t* v, const char* s) {
    return v && v->dtype == VIAL_DT_STR && v->ndim == 0 && md_str_eq(*(const md_str_t*)v->data, md_str_from_cstr(s));
}

// ### POSITIONS ###

// Each particle's mass, looked up once for the interpreter's life, as v1 did: a property of the system, not of a frame
static const float* k_masses(vial_kctx_t* k) {
    vial_interp_t* in = k->in;
    if (in->masses || !in->msys) return in->masses;
    const size_t n = in->msys->atom.count;
    float* m = md_alloc(in->alloc, (n ? n : 1) * sizeof(float));
    for (size_t i = 0; i < n; ++i) m[i] = md_atom_mass(&in->msys->atom, i);
    in->masses = m;
    return m;
}

static inline float k_mass(const float* masses, const md_system_t* sys, size_t i) {
    return i < sys->atom.count ? masses[i] : 0.0f;
}

static const float* frame_xyz(vial_kctx_t* k) {
    if (!k->in->frame || !k->in->frame->xyz) { vial_rt_fail(k, "R0103", "positions need a frame"); return NULL; }
    return k->in->frame->xyz;
}

// The positions of particles idx[n] into out[3n]: one copy where they are a run, as slices and residues are (a set's
// particles are sorted and distinct, so they are a run when the last is n - 1 past the first). False past the frame.
static bool gather_xyz(float* out, const float* xyz, size_t na, const uint32_t* idx, uint32_t n) {
    if (!n) return true;
    if (idx[n - 1] >= na || idx[0] >= na) return false;
    if (idx[n - 1] - idx[0] == n - 1) {
        memcpy(out, xyz + 3 * (size_t)idx[0], 3 * sizeof(float) * n);
        return true;
    }
    for (uint32_t i = 0; i < n; ++i) {
        if (idx[i] >= na) return false;
        const float* p = xyz + 3 * (size_t)idx[i];
        out[3 * i + 0] = p[0];
        out[3 * i + 1] = p[1];
        out[3 * i + 2] = p[2];
    }
    return true;
}

bool vial_k_positions(vial_kctx_t* k, const vial_val_t* s, vial_val_t* out) {
    if (!s) return vial_rt_fail(k, "R0103", "a missing argument");
    if (s->dtype != VIAL_DT_SET) { *out = *s; return true; }   // coordinates are themselves
    const float* xyz = frame_xyz(k);
    if (!xyz) return false;
    const size_t na = k->in->frame->num_atoms;
    const vial_sets_t* set = s->sets;
    if (s->ndim == 0) {
        const uint32_t n = vial_sets_size(set, 0);
        vial_val_t o; if (!vial_k_make(k, VIAL_DT_FLOAT, 2, (uint32_t[]){n, 3}, &o)) return false;
        const uint32_t* idx = vial_sets_items(set, 0);
        if (!gather_xyz(o.data, xyz, na, idx, n)) return vial_rt_fail(k, "R0103", "a particle is beyond the frame's %zu", na);
        o.origin = set;
        *out = o;
        return true;
    }
    // An array of sets of one particle each: one position per set
    const size_t cnt = vial_val_count(s);
    uint32_t dims[VIAL_MAX_DIMS + 1];
    memcpy(dims, s->dims, s->ndim * sizeof(uint32_t));
    dims[s->ndim] = 3;
    vial_val_t o; if (!vial_k_make(k, VIAL_DT_FLOAT, s->ndim + 1, dims, &o)) return false;
    for (size_t i = 0; i < cnt; ++i) {
        const uint32_t sz = vial_sets_size(set, (uint32_t)i);
        if (sz == 1) {
            const uint32_t a = vial_sets_items(set, (uint32_t)i)[0];
            if (a >= na) return vial_rt_fail(k, "R0103", "particle %u is beyond the frame's %zu", a, na);
            memcpy((float*)o.data + 3 * i, xyz + 3 * (size_t)a, 3 * sizeof(float));
        } else if (sz == 0) {
            for (int c = 0; c < 3; ++c) vial_val_set_missing(&o, 3 * i + c, k->alloc);
        } else {
            return vial_rt_fail(k, "R0103", "positions of sets of several particles do not form one array");
        }
    }
    *out = o;
    return true;
}

// A spatial search of this op's: built with the cell extent its last one was, so the spread of the points is
// estimated once, in the first frame, not in every frame (md_spatial_acc_desc_t.cell_ext)
static void k_spatial_init(vial_kctx_t* k, md_spatial_acc_t* acc, const float* xyz, size_t count, double cutoff, const md_unitcell_t* cell) {
    vial_interp_t* in = k->in;
    double* ext = NULL;
    if (k->op && in->cell_ext) {
        const size_t opi = (size_t)(k->op - in->ir->ops);
        if (opi < md_array_size(in->cell_ext)) ext = &in->cell_ext[opi];
    }
    md_spatial_acc_init(acc, &(md_spatial_acc_desc_t){.xyz = xyz, .count = count, .cutoff = cutoff, .unitcell = cell, .cell_ext = ext ? *ext : 0.0});
    if (ext) *ext = md_spatial_acc_cell_ext(acc);
}

static md_unitcell_t frame_cell(vial_kctx_t* k) {
    return k->in->frame ? k->in->frame->cell : (md_unitcell_t){0};
}

// ### GEOMETRY ###

// Points from a value: positions of a set, or coordinates; the last dimension is 3
static bool points(vial_kctx_t* k, const vial_val_t* v, vial_val_t* out) {
    if (!vial_k_positions(k, v, out)) return false;
    if (out->dtype != VIAL_DT_FLOAT) *out = vial_val_as(out, VIAL_DT_FLOAT, k->alloc);
    if (!out->ndim || out->dims[out->ndim - 1] != 3) return vial_rt_fail(k, "R0103", "points have a last dimension of 3");
    return true;
}

// A point parameter's argument: a set of one particle is its position, float[3]; an array of them, one per set
static bool point(vial_kctx_t* k, const vial_val_t* v, vial_val_t* out) {
    if (v->dtype == VIAL_DT_SET && v->ndim == 0) return vial_k_kind(k, VX_KIND_POINT, v, out);
    return points(k, v, out);
}

// b - a under the minimum image, broadcast over leading dimensions
static bool k_displacement(vial_kctx_t* k, const vial_val_t* a, const vial_val_t* b, vial_val_t* out) {
    if (!a || !b) return vial_rt_fail(k, "R0103", "a missing argument");
    vial_val_t pa, pb;
    if (!point(k, a, &pa) || !point(k, b, &pb)) return false;
    // Broadcast the leading dimensions
    vial_val_t la = pa, lb = pb;
    la.ndim -= 1; lb.ndim -= 1;
    uint8_t nd = la.ndim > lb.ndim ? la.ndim : lb.ndim;
    uint32_t dims[VIAL_MAX_DIMS];
    for (uint8_t d = 0; d < nd; ++d) dims[d] = 1;
    for (int w = 0; w < 2; ++w) {
        const vial_val_t* v = w ? &lb : &la;
        for (uint8_t d = 0; d < v->ndim; ++d) {
            uint32_t* o = &dims[nd - v->ndim + d];
            if (*o == 1) *o = v->dims[d];
            else if (v->dims[d] != 1 && v->dims[d] != *o) return vial_rt_fail(k, "R0103", "extents %u and %u do not broadcast", *o, v->dims[d]);
        }
    }
    size_t n = 1;
    for (uint8_t d = 0; d < nd; ++d) n *= dims[d];
    uint32_t odims[VIAL_MAX_DIMS + 1];
    memcpy(odims, dims, nd * sizeof(uint32_t));
    odims[nd] = 3;
    vial_val_t o; if (!vial_k_make(k, VIAL_DT_FLOAT, nd + 1, odims, &o)) return false;
    const md_unitcell_t cell = frame_cell(k);
    const size_t na = vial_val_count(&pa) / 3, nb = vial_val_count(&pb) / 3;
    if (!pa.missing && !pb.missing && (na == n || na == 1) && (nb == n || nb == 1)) {
        // Each side all the points, in order, or one point: the same differences without an index per dimension
        const size_t fa = na == n ? 3 : 0, fb = nb == n ? 3 : 0;
        const float* A = (const float*)pa.data;
        const float* B = (const float*)pb.data;
        float* O = (float*)o.data;
        for (size_t i = 0; i < n; ++i) {
            const float* a3 = A + fa * i;
            const float* b3 = B + fb * i;
            O[3 * i + 0] = b3[0] - a3[0]; O[3 * i + 1] = b3[1] - a3[1]; O[3 * i + 2] = b3[2] - a3[2];
        }
    } else for (size_t i = 0; i < n; ++i) {
        size_t rem = i, ia = 0, ib = 0, sa = 1, sb = 1;
        for (int d = nd - 1; d >= 0; --d) {
            const uint32_t x = (uint32_t)(rem % dims[d]);
            rem /= dims[d];
            const int da = d - (nd - la.ndim), db = d - (nd - lb.ndim);
            if (da >= 0) { if (la.dims[da] != 1) ia += x * sa; sa *= la.dims[da]; }
            if (db >= 0) { if (lb.dims[db] != 1) ib += x * sb; sb *= lb.dims[db]; }
        }
        const float* A = (const float*)pa.data + 3 * ia;
        const float* B = (const float*)pb.data + 3 * ib;
        float* O = (float*)o.data + 3 * i;
        O[0] = B[0] - A[0]; O[1] = B[1] - A[1]; O[2] = B[2] - A[2];
        bool miss = false;
        for (int c = 0; c < 3; ++c) miss = miss || vial_val_is_missing(&pa, 3 * ia + c) || vial_val_is_missing(&pb, 3 * ib + c);
        if (miss) for (int c = 0; c < 3; ++c) vial_val_set_missing(&o, 3 * i + c, k->alloc);
    }
    // The minimum image over every difference in one call
    md_geom_min_image((float*)o.data, 0, n, &cell);
    if (pb.origin && nd == lb.ndim) o.origin = pb.origin;
    *out = o;
    return true;
}

// Memory aligned to 64 bytes. mdlib's packed kernels peel scalar iterations up to the alignment of their input, so
// where an array starts decides how its sum is grouped: given a 64-aligned array, they group the same way wherever
// it is, and a result does not depend on the address of its operands.
static void* k_alloc64(vial_kctx_t* k, size_t bytes) {
    uint8_t* p = md_alloc(k->alloc, bytes + 64);
    return (void*)(((uintptr_t)p + 63) & ~(uintptr_t)63);
}

// weights= as every built-in takes it: 'mass' (the default where by_mass_default), None, or one number per point.
// Fills w for n points whose particles are ids (NULL when not known); false with the failure reported.
static bool k_weights(vial_kctx_t* k, const vial_val_t* weights, bool by_mass_default, const char* fname, const uint32_t* ids, uint32_t n,
                      float* w, bool* any) {
    const md_system_t* sys = k->in->msys;
    const bool by_mass = weights ? str_is(weights, "mass") : by_mass_default;
    *any = by_mass || (weights && weights->dtype != VIAL_DT_NONE && weights->dtype != VIAL_DT_STR);
    if (by_mass) {
        if (!ids || !sys) return vial_rt_fail(k, "R0103", "%s by mass needs points whose particles are known; write weights=None", fname);
        const float* ms = k_masses(k);
        for (uint32_t q = 0; q < n; ++q) w[q] = k_mass(ms, sys, (size_t)ids[q]);
        return true;
    }
    if (!*any) { for (uint32_t q = 0; q < n; ++q) w[q] = 1.0f; return true; }
    if (!is_num(weights->dtype) || vial_val_count(weights) != n) {
        return vial_rt_fail(k, "R0103", "weights= of %s has one number per point: %u, not %zu", fname, n, vial_val_count(weights));
    }
    for (uint32_t q = 0; q < n; ++q) w[q] = vial_val_is_missing(weights, q) ? 0.0f : (float)num_at(weights, q);
    return true;
}

// weight(p, weights): one weight per point, as weights= means it
static bool k_weight(vial_kctx_t* k, const vial_val_t* pv, const vial_val_t* weights, vial_val_t* out) {
    if (!pv) return vial_rt_fail(k, "R0103", "a missing argument");
    uint32_t n;
    const uint32_t* ids = NULL;
    if (pv->dtype == VIAL_DT_SET) {
        if (pv->ndim) return vial_rt_fail(k, "R0103", "weight takes one set");
        n = vial_sets_size(pv->sets, 0);
        ids = vial_sets_items(pv->sets, 0);
    } else {
        vial_val_t p;
        if (!points(k, pv, &p)) return false;
        if (p.ndim != 2) return vial_rt_fail(k, "R0103", "weight takes one group of points");
        n = p.dims[0];
        if (p.origin && vial_sets_size(p.origin, 0) == n) ids = vial_sets_items(p.origin, 0);
    }
    vial_val_t o; if (!vial_k_make(k, VIAL_DT_FLOAT, 1, &n, &o)) return false;
    bool any;
    if (!k_weights(k, weights, true, "weight", ids, n, (float*)o.data, &any)) return false;
    *out = o;
    return true;
}

// The weighted mean of n points (w NULL: equal weights), periodic-aware: the mean of the points placed in the images
// nearest it, seeded from their circular mean and settled to a fixed point (md_geom_deperiodize_self), so for a group
// smaller than half the cell it is the mean of the group made whole. The circular mean alone is not: the farther the
// points spread, the farther it is from their mean, which then enters every second moment about it squared.
static md_float3_t centre_of(vial_kctx_t* k, const md_float3_t* p, const float* w, uint32_t n, const md_unitcell_t* cell) {
    md_float4_t* q = k_alloc64(k, (n ? n : 1) * sizeof(md_float4_t));
    for (uint32_t i = 0; i < n; ++i) q[i] = (md_float4_t){{p[i].x, p[i].y, p[i].z, w ? w[i] : 1.0f}};
    md_float3_t c;
    md_geom_deperiodize_self(q, n, cell, &c);
    return c;
}

// The centre of mass of each set or group of points; periodic-aware (centre_of)
static bool k_com(vial_kctx_t* k, const vial_val_t* s, const vial_val_t* weights, vial_val_t* out) {
    if (!s) return vial_rt_fail(k, "R0103", "a missing argument");
    const md_unitcell_t cell = frame_cell(k);
    if (s->dtype == VIAL_DT_SET) {
        const float* xyz = frame_xyz(k);
        if (!xyz) return false;
        const size_t cnt = s->ndim ? vial_val_count(s) : 1;
        uint32_t dims[VIAL_MAX_DIMS + 1];
        memcpy(dims, s->dims, s->ndim * sizeof(uint32_t));
        dims[s->ndim] = 3;
        vial_val_t o; if (!vial_k_make(k, VIAL_DT_FLOAT, s->ndim + 1, dims, &o)) return false;
        for (size_t i = 0; i < cnt; ++i) {
            const uint32_t n = vial_sets_size(s->sets, (uint32_t)i);
            const int32_t* idx = (const int32_t*)vial_sets_items(s->sets, (uint32_t)i);
            if (!n) { for (int c = 0; c < 3; ++c) vial_val_set_missing(&o, 3 * i + c, k->alloc); continue; }
            // Gathered, so mdlib's packed kernel runs over contiguous positions and weights
            md_float3_t* g = k_alloc64(k, n * sizeof(md_float3_t));
            float* w = md_alloc(k->alloc, n * sizeof(float));
            bool any;
            if (!gather_xyz((float*)g, xyz, k->in->frame->num_atoms, (const uint32_t*)idx, n)) {
                return vial_rt_fail(k, "R0103", "a particle is beyond the frame's %zu", k->in->frame->num_atoms);
            }
            if (!k_weights(k, weights, true, "com", (const uint32_t*)idx, n, w, &any)) return false;
            const md_float3_t c = centre_of(k, g, any ? w : NULL, n, &cell);
            float* O = (float*)o.data + 3 * i;
            O[0] = c.x; O[1] = c.y; O[2] = c.z;
        }
        *out = o;
        return true;
    }
    vial_val_t p;
    if (!points(k, s, &p)) return false;
    if (p.ndim < 2) { *out = p; return true; }
    const uint32_t n = p.dims[p.ndim - 2];
    const size_t groups = vial_val_count(&p) / (3 * (size_t)(n ? n : 1));
    vial_val_t o; if (!vial_k_make(k, VIAL_DT_FLOAT, p.ndim - 1, p.dims, &o)) return false;
    o.dims[p.ndim - 2] = 3;
    float* w = md_alloc(k->alloc, (n ? n : 1) * sizeof(float));
    bool any;
    const uint32_t* ids = p.origin && vial_sets_size(p.origin, 0) == n ? vial_sets_items(p.origin, 0) : NULL;
    if (!k_weights(k, weights, true, "com", ids, n, w, &any)) return false;
    if (!any) w = NULL;
    // Each group copied to one aligned buffer, for the same grouping of its sum (k_alloc64)
    md_float3_t* buf = n ? k_alloc64(k, n * sizeof(md_float3_t)) : NULL;
    for (size_t g = 0; g < groups; ++g) {
        float* O = (float*)o.data + 3 * g;
        if (!n) { for (int c = 0; c < 3; ++c) vial_val_set_missing(&o, 3 * g + c, k->alloc); continue; }
        memcpy(buf, (const float*)p.data + 3 * (size_t)n * g, n * sizeof(md_float3_t));
        const md_float3_t c = centre_of(k, buf, w, n, &cell);
        O[0] = c.x; O[1] = c.y; O[2] = c.z;
    }
    *out = o;
    return true;
}

// The angle at b between a and c, in degrees
static float angle3(const float* a, const float* b, const float* c, const md_unitcell_t* cell) {
    md_float3_t u = {{a[0] - b[0], a[1] - b[1], a[2] - b[2]}};
    md_float3_t v = {{c[0] - b[0], c[1] - b[1], c[2] - b[2]}};
    md_geom_min_image(u.elem, 0, 1, cell);
    md_geom_min_image(v.elem, 0, 1, cell);
    const double uu = (double)u.x * u.x + (double)u.y * u.y + (double)u.z * u.z;
    const double vv = (double)v.x * v.x + (double)v.y * v.y + (double)v.z * v.z;
    const double uv = (double)u.x * v.x + (double)u.y * v.y + (double)u.z * v.z;
    double cs = uv / sqrt(uu * vv);
    if (cs > 1.0) cs = 1.0;
    if (cs < -1.0) cs = -1.0;
    return (float)(acos(cs) * DEG_PER_RAD);
}

// The dihedral of a-b-c-d, in degrees, in (-180, 180]
static float dihedral4(const float* a, const float* b, const float* c, const float* d, const md_unitcell_t* cell) {
    md_float3_t b1 = {{b[0] - a[0], b[1] - a[1], b[2] - a[2]}};
    md_float3_t b2 = {{c[0] - b[0], c[1] - b[1], c[2] - b[2]}};
    md_float3_t b3 = {{d[0] - c[0], d[1] - c[1], d[2] - c[2]}};
    md_geom_min_image(b1.elem, 0, 1, cell);
    md_geom_min_image(b2.elem, 0, 1, cell);
    md_geom_min_image(b3.elem, 0, 1, cell);
    // Blondel and Karplus: atan2(|b2| b1 . (b2 x b3), (b1 x b2) . (b2 x b3)), positive clockwise, as IUPAC
    const double n1[3] = {(double)b1.y * b2.z - (double)b1.z * b2.y, (double)b1.z * b2.x - (double)b1.x * b2.z, (double)b1.x * b2.y - (double)b1.y * b2.x};
    const double n2[3] = {(double)b2.y * b3.z - (double)b2.z * b3.y, (double)b2.z * b3.x - (double)b2.x * b3.z, (double)b2.x * b3.y - (double)b2.y * b3.x};
    const double lb2 = sqrt((double)b2.x * b2.x + (double)b2.y * b2.y + (double)b2.z * b2.z);
    const double y = lb2 * ((double)b1.x * n2[0] + (double)b1.y * n2[1] + (double)b1.z * n2[2]);
    const double x = n1[0] * n2[0] + n1[1] * n2[1] + n1[2] * n2[2];
    double r = atan2(y, x) * DEG_PER_RAD;
    if (r <= -180.0) r += 360.0;
    return (float)r;
}

// angle(a, b, c) or angle(m) with m's last two dimensions [3][3]; dihedral likewise with 4
static bool k_angle(vial_kctx_t* k, const bargs_t* ba, int npts, vial_val_t* out) {
    const char* pn[4] = {"a", "b", "c", "d"};
    vial_val_t p[4];
    const vial_val_t* one = arg(ba, "points", 0);
    const vial_val_t* first = one ? one : arg(ba, "a", 0);
    const vial_val_t* second = one ? NULL : arg(ba, "b", 1);
    const md_unitcell_t cell = frame_cell(k);
    if (first && !second) {
        // One array of npts points as rows
        vial_val_t m;
        if (!points(k, first, &m)) return false;
        if (m.ndim < 2 || m.dims[m.ndim - 2] != (uint32_t)npts) return vial_rt_fail(k, "R0103", "%d points as rows", npts);
        const size_t g = vial_val_count(&m) / (3 * (size_t)npts);
        vial_val_t o; if (!vial_k_make(k, VIAL_DT_FLOAT, m.ndim - 2, m.dims, &o)) return false;
        for (size_t i = 0; i < g; ++i) {
            const float* r = (const float*)m.data + 3 * npts * i;
            ((float*)o.data)[i] = npts == 3 ? angle3(r, r + 3, r + 6, &cell) : dihedral4(r, r + 3, r + 6, r + 9, &cell);
            for (int q = 0; q < 3 * npts; ++q) if (vial_val_is_missing(&m, 3 * npts * i + q)) { vial_val_set_missing(&o, i, k->alloc); break; }
        }
        *out = o;
        return true;
    }
    for (int i = 0; i < npts; ++i) {
        const vial_val_t* v = arg(ba, pn[i], (uint32_t)i);
        if (!v) return vial_rt_fail(k, "R0103", "%s needs %d points", npts == 3 ? "angle" : "dihedral", npts);
        if (!point(k, v, &p[i])) return false;
    }
    // Leading dimensions broadcast
    uint8_t nd = 0;
    for (int i = 0; i < npts; ++i) if (p[i].ndim - 1 > nd) nd = p[i].ndim - 1;
    uint32_t dims[VIAL_MAX_DIMS];
    for (uint8_t d = 0; d < nd; ++d) dims[d] = 1;
    for (int i = 0; i < npts; ++i) {
        const uint8_t pn2 = p[i].ndim - 1;
        for (uint8_t d = 0; d < pn2; ++d) {
            uint32_t* o = &dims[nd - pn2 + d];
            if (*o == 1) *o = p[i].dims[d];
            else if (p[i].dims[d] != 1 && p[i].dims[d] != *o) return vial_rt_fail(k, "R0103", "extents do not broadcast");
        }
    }
    size_t n = 1;
    for (uint8_t d = 0; d < nd; ++d) n *= dims[d];
    vial_val_t o; if (!vial_k_make(k, VIAL_DT_FLOAT, nd, dims, &o)) return false;
    for (size_t i = 0; i < n; ++i) {
        const float* q[4];
        bool miss = false;
        for (int j = 0; j < npts; ++j) {
            const uint8_t pn2 = p[j].ndim - 1;
            size_t rem = i, off = 0, s = 1;
            for (int d = nd - 1; d >= 0; --d) {
                const uint32_t x = (uint32_t)(rem % dims[d]);
                rem /= dims[d];
                const int dd = d - (nd - pn2);
                if (dd >= 0) { if (p[j].dims[dd] != 1) off += x * s; s *= p[j].dims[dd]; }
            }
            q[j] = (const float*)p[j].data + 3 * off;
            for (int c = 0; c < 3; ++c) miss = miss || vial_val_is_missing(&p[j], 3 * off + c);
        }
        ((float*)o.data)[i] = npts == 3 ? angle3(q[0], q[1], q[2], &cell) : dihedral4(q[0], q[1], q[2], q[3], &cell);
        if (miss) vial_val_set_missing(&o, i, k->alloc);
    }
    *out = o;
    return true;
}

// The closest or farthest pair of points of p and q under the minimum image: (distance, i, j). Distinct leaves out
// the pairs of a particle with itself, by the points' particles; or, mapped over a dimension that runs over the units
// q's points do, the pair of the call's own unit, skip.
static bool k_pair_x(vial_kctx_t* k, const vial_val_t* pv, const vial_val_t* qv, bool closest, bool distinct, int64_t skip, vial_val_t* out);
// The matrix's entry for points a and b: the length of b - a under the minimum image, as distance() computes it
static inline float pair_entry(const float* a, const float* b, const md_unitcell_t* cell) {
    md_float3_t v = {{b[0] - a[0], b[1] - a[1], b[2] - a[2]}};
    md_geom_min_image(v.elem, 0, 1, cell);
    return sqrtf(v.x * v.x + v.y * v.y + v.z * v.z);
}

// Row i of the matrix, each entry as pair_entry gives it, into d[m]; row holds m
static void pair_row(const float* a, const float* Q, uint32_t m, const md_unitcell_t* cell, md_float3_t* row, float* d) {
    for (uint32_t j = 0; j < m; ++j) {
        const float* b = Q + 3 * j;
        row[j] = (md_float3_t){{b[0] - a[0], b[1] - a[1], b[2] - a[2]}};
    }
    md_geom_min_image((float*)row, 0, m, cell);
    for (uint32_t j = 0; j < m; ++j) d[j] = sqrtf(row[j].x * row[j].x + row[j].y * row[j].y + row[j].z * row[j].z);
}

// The extreme pair of points P[n] and Q[m] under the minimum image, by the matrix's entries: the first pair in row
// order at the extreme of them wins ties, and the distance is its entry, the same bits distance() gives for that pair.
// Distinct leaves out j == skip and, given pp and qp, pairs of one particle. bi is -1 when no pair is left. row and d
// hold m each. One definition for a call and for a map's calls at once (vial_k_pair_batch), so both give the same
// bits; pair_extreme_fast finds the same pair faster.
static void pair_extreme(const float* P, uint32_t n, const float* Q, uint32_t m, const md_unitcell_t* cell, bool closest, bool distinct,
                         int64_t skip, const uint32_t* pp, const uint32_t* qp, md_float3_t* row, float* d, float* best_out, int32_t* bi_out, int32_t* bj_out) {
    float best = 0.0f;
    int32_t bi = -1, bj = -1;
    for (uint32_t i = 0; i < n; ++i) {
        pair_row(P + 3 * i, Q, m, cell, row, d);
        for (uint32_t j = 0; j < m; ++j) {
            if (distinct && ((int64_t)j == skip || (pp && qp && pp[i] == qp[j]))) continue;
            if (bi < 0 || (closest ? d[j] < best : d[j] > best)) { best = d[j]; bi = (int32_t)i; bj = (int32_t)j; }
        }
    }
    *best_out = best;
    *bi_out = bi;
    *bj_out = bj;
}

// The largest magnitude of v[n], false if one is not finite. Eight at a time: positions of every particle of a
// trajectory pass through it each frame.
static bool finite_scale(const float* v, size_t n, float* scale) {
    const md_256 abs_mask = md_mm256_castsi256_ps(md_mm256_set1_epi32(0x7FFFFFFF));
    const md_256 fmax = md_mm256_set1_ps(FLT_MAX);
    md_256 s = md_mm256_set1_ps(*scale);
    int bad = 0;
    size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        const md_256 a = md_mm256_and_ps(md_mm256_loadu_ps(v + i), abs_mask);
        // A NaN or an infinity is not <= FLT_MAX
        bad |= md_mm256_movemask_ps(md_mm256_cmple_ps(a, fmax)) ^ 0xFF;
        s = md_mm256_max_ps(s, a);
    }
    float m = md_mm256_reduce_max_ps(s);
    for (; i < n; ++i) {
        const float a = fabsf(v[i]);
        bad |= !(a <= FLT_MAX);
        m = a > m ? a : m;
    }
    *scale = m;
    return !bad;
}

// pair_extreme without distinct, by mdlib's distance kernel, which skips what cannot be the extreme: the same pair
// and the same bits. The kernel squares and reduces in another order than the matrix's entries, so its distances may
// be a few ulps off them, within slack, a bound with ample room. The pair at the extreme of the entries is then within
// twice that of the kernel's extreme, so the kernel collects every pair within it, in the same pass, and the extreme
// of their entries is the matrix's. False where it does not apply: small inputs, which pair_extreme does as fast, a
// triclinic cell, whose minimum image the kernel takes otherwise than distance() does, positions that are not
// finite, and more near pairs than a tie of a few thousand.
static bool pair_extreme_fast(md_allocator_i* alloc, const float* P, uint32_t n, const float* Q, uint32_t m, const md_unitcell_t* cell,
                              bool closest, float* best_out, int32_t* bi_out, int32_t* bj_out) {
    if ((uint64_t)n * m < 64 || (md_unitcell_flags(cell) & MD_UNITCELL_TRICLINIC)) return false;
    float scale = 0.0f;
    if (!finite_scale(P, 3 * (size_t)n, &scale) || !finite_scale(Q, 3 * (size_t)m, &scale)) return false;
    float ext[3];
    md_unitcell_diag_extract_float(ext, cell);
    const float slack = (scale + ext[0] + ext[1] + ext[2]) * 1.0e-5f + 1.0e-4f;
    for (size_t cap = 64; cap <= 4096; cap *= 8) {
        int64_t* a = md_alloc(alloc, cap * sizeof(int64_t));
        int64_t* b = md_alloc(alloc, cap * sizeof(int64_t));
        const size_t cnt = closest ? md_geom_min_distance_near(a, b, cap, 2.0f * slack, (const md_float3_t*)P, n, (const md_float3_t*)Q, m, cell)
                                   : md_geom_max_distance_near(a, b, cap, 2.0f * slack, (const md_float3_t*)P, n, (const md_float3_t*)Q, m, cell);
        if (cnt > cap) continue;
        float best = 0.0f;
        int32_t bi = -1, bj = -1;
        for (size_t c = 0; c < cnt; ++c) {
            const int32_t i = (int32_t)a[c], j = (int32_t)b[c];
            const float e = pair_entry(P + 3 * (size_t)i, Q + 3 * (size_t)j, cell);
            // The first in row order among equal entries, as pair_extreme has it
            if (bi < 0 || (closest ? e < best : e > best) || (e == best && (i < bi || (i == bi && j < bj)))) { best = e; bi = i; bj = j; }
        }
        if (bi < 0) return false;   // cannot be: the kernel's own extreme is near itself
        *best_out = best;
        *bi_out = bi;
        *bj_out = bj;
        return true;
    }
    return false;
}

bool vial_k_pair_batch(vial_kctx_t* k, bool closest, const vial_sets_t* A, const vial_sets_t* B, const uint32_t* ia, const uint32_t* ib,
                       size_t count, vial_val_t* out) {
    const float* xyz = frame_xyz(k);
    if (!xyz) return false;
    const size_t na = k->in->frame->num_atoms;
    const md_unitcell_t cell = frame_cell(k);
    // Every group's positions once, packed, as vial_k_positions gives them
    const vial_sets_t* G[2] = {A, B};
    float* pos[2];
    uint32_t mx[2] = {0, 0};
    for (int g = 0; g < 2; ++g) {
        const vial_sets_t* s = G[g];
        const uint32_t total = s->offset[s->count];
        pos[g] = md_alloc(k->alloc, (total ? total : 1) * 3 * sizeof(float));
        for (uint32_t t = 0; t < total; ++t) {
            if (s->idx[t] >= na) return vial_rt_fail(k, "R0103", "particle %u is beyond the frame's %zu", s->idx[t], na);
            memcpy(pos[g] + 3 * (size_t)t, xyz + 3 * (size_t)s->idx[t], 3 * sizeof(float));
        }
        for (uint32_t c = 0; c < s->count; ++c) if (vial_sets_size(s, c) > mx[g]) mx[g] = vial_sets_size(s, c);
    }
    md_float3_t* row = md_alloc(k->alloc, (mx[1] ? mx[1] : 1) * sizeof(md_float3_t));
    float* d2 = md_alloc(k->alloc, (mx[1] ? mx[1] : 1) * sizeof(float));
    float* O = out->data;
    for (size_t c = 0; c < count; ++c) {
        if ((c & 255) == 0 && k->in->stop && md_atomic_load64(k->in->stop)) { k->in->interrupted = true; return false; }
        const uint32_t n = vial_sets_size(A, ia[c]), m = vial_sets_size(B, ib[c]);
        float best = 0.0f;
        int32_t bi = -1, bj = -1;
        if (n && m) {
            const float* P = pos[0] + 3 * (size_t)A->offset[ia[c]];
            const float* Q = pos[1] + 3 * (size_t)B->offset[ib[c]];
            if (k->in->plain || !pair_extreme_fast(k->alloc, P, n, Q, m, &cell, closest, &best, &bi, &bj)) {
                pair_extreme(P, n, Q, m, &cell, closest, false, -1, NULL, NULL, row, d2, &best, &bi, &bj);
            }
        }
        if (bi < 0) { O[c] = 0.0f; vial_val_set_missing(out, c, k->alloc); }
        else O[c] = best;
    }
    return true;
}

static bool k_pair_x(vial_kctx_t* k, const vial_val_t* pv, const vial_val_t* qv, bool closest, bool distinct, int64_t skip, vial_val_t* out) {
    vial_val_t p, q;
    if (!points(k, pv, &p) || !points(k, qv, &q)) return false;
    if (p.ndim != 2 || q.ndim != 2) return vial_rt_fail(k, "R0103", "closest_pair over arrays of groups is mapped by its def");
    const uint32_t n = p.dims[0], m = q.dims[0];
    const md_unitcell_t cell = frame_cell(k);
    vial_val_t* el = md_alloc(k->alloc, 3 * sizeof(vial_val_t));
    el[0] = vial_val_float(0.0f, k->alloc);
    el[1] = vial_val_int(0, k->alloc);
    el[2] = vial_val_int(0, k->alloc);
    if (!n || !m) {
        vial_val_set_missing(&el[0], 0, k->alloc);
        vial_val_set_missing(&el[1], 0, k->alloc);
        vial_val_set_missing(&el[2], 0, k->alloc);
    } else {
        const bool by_particle = distinct && p.origin && q.origin;
        md_float3_t* row = md_alloc(k->alloc, m * sizeof(md_float3_t));
        float* d2 = md_alloc(k->alloc, m * sizeof(float));
        float best = 0.0f;
        int32_t bi = -1, bj = -1;
        if (distinct || p.missing || q.missing || k->in->plain ||
            !pair_extreme_fast(k->alloc, (const float*)p.data, n, (const float*)q.data, m, &cell, closest, &best, &bi, &bj)) {
            pair_extreme((const float*)p.data, n, (const float*)q.data, m, &cell, closest, distinct, skip,
                by_particle ? vial_sets_items(p.origin, 0) : NULL, by_particle ? vial_sets_items(q.origin, 0) : NULL, row, d2, &best, &bi, &bj);
        }
        *(float*)el[0].data = best;
        *(int32_t*)el[1].data = bi;
        *(int32_t*)el[2].data = bj;
        if (bi < 0) for (int e = 0; e < 3; ++e) vial_val_set_missing(&el[e], 0, k->alloc);
    }
    *out = (vial_val_t){.dtype = VIAL_DT_TUPLE, .elems = el, .num_elems = 3};
    return true;
}

// ### PROPERTIES ###

static bool k_property(vial_kctx_t* k, const char* name, const vial_val_t* s, vial_val_t* out) {
    if (!s) return vial_rt_fail(k, "R0103", "a missing argument");
    const md_system_t* sys = k->in->msys;
    if (!sys) return vial_rt_fail(k, "R0103", "%s needs a system", name);
    if (s->dtype != VIAL_DT_SET) {
        if (s->origin) return k_property(k, name, &(vial_val_t){.dtype = VIAL_DT_SET, .sets = s->origin}, out);
        return vial_rt_fail(k, "R0103", "%s of what is not a set", name);
    }
    if (s->ndim) {
        // An array of sets of one particle: one value per set
        const size_t cnt = vial_val_count(s);
        uint32_t* one = md_alloc(k->alloc, (cnt ? cnt : 1) * sizeof(uint32_t));
        for (size_t i = 0; i < cnt; ++i) {
            if (vial_sets_size(s->sets, (uint32_t)i) != 1) return vial_rt_fail(k, "R0103", "%s of sets of several particles", name);
            one[i] = vial_sets_items(s->sets, (uint32_t)i)[0];
        }
        vial_val_t flat;
        if (!k_property(k, name, &(vial_val_t){.dtype = VIAL_DT_SET, .sets = vial_sets_one(one, (uint32_t)cnt, k->alloc)}, &flat)) return false;
        flat.ndim = s->ndim;
        memcpy(flat.dims, s->dims, sizeof(s->dims));
        *out = flat;
        return true;
    }
    const uint32_t n = vial_sets_size(s->sets, 0);
    const uint32_t* idx = vial_sets_items(s->sets, 0);
    enum { P_MASS, P_CHARGE, P_BFACTOR, P_NAME, P_ELEMENT, P_KIND, P_TYPE, P_HYBRIDIZATION, P_AROMATIC, P_METALLIC, P_HYDROGENS,
           P_FORMAL_CHARGE };
    static const char* names[] = {"mass", "charge", "bfactor", "name", "element", "kind", "type", "hybridization", "aromatic", "metallic",
                                  "hydrogens", "formal_charge"};
    int which = -1;
    for (int p = 0; p < (int)MD_COUNTOF(names) && which < 0; ++p) if (!strcmp(name, names[p])) which = p;
    if (which < 0) return vial_rt_fail(k, "R0103", "%s is not evaluated yet", name);
    const uint8_t dt = which == P_NAME || which == P_ELEMENT || which == P_KIND || which == P_TYPE || which == P_HYBRIDIZATION ? VIAL_DT_STR :
                       which == P_AROMATIC || which == P_METALLIC ? VIAL_DT_BOOL :
                       which == P_HYDROGENS || which == P_FORMAL_CHARGE ? VIAL_DT_INT : VIAL_DT_FLOAT;
    vial_val_t o; if (!vial_k_make(k, dt, 1, &n, &o)) return false;
    const md_attribute_t* charges = which == P_CHARGE ? md_attributes_find(&sys->attributes, MD_STR_LIT("atom/charge")) : NULL;
    const float* cq = charges ? md_attribute_view(charges, MD_ATTRIBUTE_TYPE_F32, 1, 1) : NULL;
    // B-factors, in Å², as the PDB and mmCIF loaders publish them; NAN, an atom the file gives none, and every atom where
    // there is no column, are missing
    const md_attribute_t* bfactors = which == P_BFACTOR ? md_attributes_find(&sys->attributes, MD_STR_LIT("atom/b_factor")) : NULL;
    const float* bq = bfactors ? md_attribute_view(bfactors, MD_ATTRIBUTE_TYPE_F32, 1, 1) : NULL;
    const float* ms = which == P_MASS ? k_masses(k) : NULL;
    uint8_t* metallic = NULL;
    if (which == P_METALLIC) {
        metallic = md_alloc(k->alloc, sys->atom.count + 1);
        md_bond_metallic_atoms(metallic, &sys->bond, sys->atom.count);
    }
    // As the keywords of particle() spell them, and total: what has no such property has '' or False or 0, so a value
    // is defined for every particle (a bead has no hybridization, is not aromatic and carries no hydrogens)
    static const char* kinds[] = {"atom", "bead", "virtual"};     // md_particle_kind_t
    for (uint32_t i = 0; i < n; ++i) {
        const size_t a = idx[i];
        const bool chem = md_atom_atomic_number(&sys->atom, a) != 0;
        switch (which) {
        case P_MASS:    ((float*)o.data)[i] = k_mass(ms, sys, a); break;
        case P_CHARGE:  ((float*)o.data)[i] = cq ? cq[a] : (float)md_atom_formal_charge(&sys->atom, a); break;
        case P_BFACTOR:
            ((float*)o.data)[i] = bq ? bq[a] : 0.0f;
            if (!bq || isnan(bq[a])) vial_val_set_missing(&o, i, k->alloc);
            break;
        case P_NAME:    ((md_str_t*)o.data)[i] = md_atom_name(&sys->atom, a); break;
        case P_ELEMENT: ((md_str_t*)o.data)[i] = md_atomic_number_symbol(md_atom_atomic_number(&sys->atom, a)); break;
        case P_KIND: {
            const uint32_t pk = (uint32_t)md_atom_particle_kind(&sys->atom, a);
            ((md_str_t*)o.data)[i] = md_str_from_cstr(pk < MD_COUNTOF(kinds) ? kinds[pk] : "");
            break;
        }
        case P_TYPE: ((md_str_t*)o.data)[i] = md_particle_type_ff_type(&sys->atom.type, (size_t)md_atom_particle_type_idx(&sys->atom, a)); break;
        case P_HYBRIDIZATION: {
            const md_hybridization_t h = chem ? md_atom_flags_hybridization(md_system_atom_flags(sys, a)) : MD_HYBRIDIZATION_UNKNOWN;
            ((md_str_t*)o.data)[i] = h == MD_HYBRIDIZATION_UNKNOWN ? (md_str_t){0} : md_str_from_cstr(md_hybridization_name(h));
            break;
        }
        case P_AROMATIC: ((uint8_t*)o.data)[i] = chem && (md_system_atom_flags(sys, a) & MD_ATOM_FLAG_AROMATIC); break;
        case P_METALLIC: ((uint8_t*)o.data)[i] = chem && metallic[a]; break;
        case P_HYDROGENS: {
            const int h = chem ? md_atom_hydrogen_count(&sys->atom, a) : 0;
            ((int32_t*)o.data)[i] = h > 0 ? h : 0;
            break;
        }
        default: ((int32_t*)o.data)[i] = chem ? md_atom_formal_charge(&sys->atom, a) : 0; break;
        }
    }
    o.origin = s->sets;
    *out = o;
    return true;
}

// The row of a per-frame attribute at the frame being evaluated: where the frame's time on the run's axis, <run>/time,
// lands on the attribute's own axis (an energy file's has its own rate), or the frame's index where it has none. False
// where there is no frame or the attribute has no sample at it.
static bool attr_row(const vial_kctx_t* k, const md_attribute_t* a, size_t* row) {
    const vial_frame_t* fr = k->in->frame;
    if (!fr || fr->index < 0) return false;
    const md_attributes_t* attrs = &k->in->msys->attributes;
    const md_str_t run = k->in->run;
    char p[512];
    snprintf(p, sizeof(p), "%.*s/time", (int)run.len, run.ptr);
    const md_attribute_t* frames = md_attributes_find(attrs, md_str_from_cstr(p));
    const md_attribute_t* axis = md_attributes_axis(attrs, a);
    if (!frames || !axis || axis->id == frames->id) {
        if ((uint64_t)fr->index >= a->format.shape[0]) return false;
        *row = (size_t)fr->index;
        return true;
    }
    return md_attribute_axis_map(row, attrs, frames, (size_t)fr->index, attrs, axis);
}

// An attribute's elements at the frame being evaluated, cnt of them into dst, as stored: a static attribute whole, a
// per-frame one at its row (attr_row). False where it has no value at the frame, as a per-frame one with no sample.
static bool attr_at_frame(const vial_kctx_t* k, const md_attribute_t* a, double* dst, size_t cnt) {
    const md_attributes_t* attrs = &k->in->msys->attributes;
    if (!(a->flags & MD_ATTRIBUTE_FLAG_TEMPORAL)) {
        return md_attribute_extract_f64(dst, cnt, attrs, a, md_attribute_slice_all(), md_unit_none()) == cnt;
    }
    size_t row;
    if (!attr_row(k, a, &row)) return false;
    return md_attribute_extract_f64(dst, cnt, attrs, a, md_attribute_slice_1((uint32_t)row), md_unit_none()) == cnt;
}

// Elements of an attribute at one frame: of one row of a per-frame one
static size_t attr_frame_count(const md_attribute_t* a) {
    const size_t all = md_attribute_element_count(&a->format);
    return (a->flags & MD_ATTRIBUTE_FLAG_TEMPORAL) && a->format.shape[0] ? all / a->format.shape[0] : all;
}

static bool attr_real(const md_attribute_t* a) {
    return a->format.type == MD_ATTRIBUTE_TYPE_F32 || a->format.type == MD_ATTRIBUTE_TYPE_F64;
}

// attr(path): an attribute of the run, <run>/<path>, at the frame being evaluated, with its shape less the frame axis
// and its components; a path with * or ? gives one member per match, in the order the check found them. Missing where
// a per-frame one has no sample at the frame.
static bool k_attr(vial_kctx_t* k, const vial_val_t* path, vial_val_t* out) {
    if (!path || path->dtype != VIAL_DT_STR || !path->data) return vial_rt_fail(k, "R0103", "attr takes a path");
    const md_system_t* sys = k->in->msys;
    const md_str_t run = k->in->run;
    if (!sys || md_str_empty(run)) return vial_rt_fail(k, "R0103", "attr needs a run");
    const md_attributes_t* attrs = &sys->attributes;
    const md_str_t pattern = *(const md_str_t*)path->data;
    // The members: one path, or what the pattern matches among the run's numeric attributes
    md_array(const md_attribute_t*) members = 0;
    const bool glob = vial_is_glob(pattern);
    if (!glob) {
        char full[512];
        snprintf(full, sizeof(full), "%.*s/%.*s", (int)run.len, run.ptr, (int)pattern.len, pattern.ptr);
        const md_attribute_t* a = md_attributes_find(attrs, md_str_from_cstr(full));
        if (a && md_attribute_type_is_numeric(a->format.type)) md_array_push(members, a, k->alloc);
    } else {
        for (md_attribute_iter_t it = md_attributes_iter(attrs, run); md_attributes_next(&it);) {
            const md_str_t p = it.attr->path;
            if (p.len <= run.len + 1 || p.ptr[run.len] != '/' || !md_attribute_type_is_numeric(it.attr->format.type)) continue;
            if (vial_glob(pattern, (md_str_t){p.ptr + run.len + 1, p.len - run.len - 1})) md_array_push(members, it.attr, k->alloc);
        }
    }
    const uint32_t nm = (uint32_t)md_array_size(members);
    if (!nm) return vial_rt_fail(k, "R0103", "the run has no attribute %.*s", (int)pattern.len, pattern.ptr);
    // The first member's shape, less its frame axis, and components: what the check typed for each
    const md_attribute_t* a0 = members[0];
    const md_attribute_format_t* f = &a0->format;
    const bool temporal = a0->flags & MD_ATTRIBUTE_FLAG_TEMPORAL;
    uint32_t dims[VIAL_MAX_DIMS];
    uint8_t nd = 0;
    if (glob) dims[nd++] = nm;
    for (uint32_t r = temporal ? 1 : 0; r < f->rank && nd < VIAL_MAX_DIMS; ++r) dims[nd++] = f->shape[r];
    if (f->components > 1 && nd < VIAL_MAX_DIMS) dims[nd++] = f->components;
    const bool real = attr_real(a0);
    vial_val_t o; if (!vial_k_make(k, real ? VIAL_DT_FLOAT : VIAL_DT_INT, nd, dims, &o)) return false;
    const size_t per = attr_frame_count(a0);
    double* v = md_alloc(k->alloc, (per ? per : 1) * sizeof(double));
    for (uint32_t m = 0; m < nm; ++m) {
        const size_t base = (size_t)m * per;
        const bool has = attr_frame_count(members[m]) == per && attr_at_frame(k, members[m], v, per);
        for (size_t e = 0; e < per; ++e) {
            const double x = has ? v[e] : 0.0;
            if (real) ((float*)o.data)[base + e] = (float)x;
            else ((int32_t*)o.data)[base + e] = (int32_t)x;
            if (!has) vial_val_set_missing(&o, base + e, k->alloc);
        }
    }
    *out = o;
    return true;
}

// attr(name, of=s): the per-atom attribute <name> at each particle of s: the run's at the frame being evaluated
// (<run>/atom/<name>) where it has one, else the system's (atom/<name>). Its variants and components follow the
// particle. Missing where the run's has no sample at the frame, and where the system's is NAN.
static bool k_attr_of(vial_kctx_t* k, const vial_val_t* path, const vial_val_t* s, vial_val_t* out) {
    if (!path || path->dtype != VIAL_DT_STR || !path->data) return vial_rt_fail(k, "R0103", "attr takes a name");
    const md_system_t* sys = k->in->msys;
    if (!sys) return vial_rt_fail(k, "R0103", "attr needs a system");
    if (s->dtype != VIAL_DT_SET) {
        if (s->origin) return k_attr_of(k, path, &(vial_val_t){.dtype = VIAL_DT_SET, .sets = s->origin}, out);
        return vial_rt_fail(k, "R0103", "attr of what is not a set");
    }
    if (s->ndim) return vial_rt_fail(k, "R0103", "attr of an array of sets");
    const md_str_t name = *(const md_str_t*)path->data;
    const uint32_t num_atoms = (uint32_t)sys->atom.count;
    const md_str_t run = k->in->run;
    char full[512];
    const md_attribute_t* a = NULL;
    if (!md_str_empty(run)) {
        snprintf(full, sizeof(full), "%.*s/atom/%.*s", (int)run.len, run.ptr, (int)name.len, name.ptr);
        a = md_attributes_find(&sys->attributes, md_str_from_cstr(full));
        const md_attribute_format_t* f = a ? &a->format : NULL;
        if (a && (!(a->flags & MD_ATTRIBUTE_FLAG_TEMPORAL) || !md_attribute_type_is_numeric(f->type) || f->rank < 2 || f->rank > 3 ||
                  f->shape[f->rank - 1] != num_atoms)) a = NULL;
    }
    if (!a) {
        snprintf(full, sizeof(full), "atom/%.*s", (int)name.len, name.ptr);
        a = md_attributes_find(&sys->attributes, md_str_from_cstr(full));
        const md_attribute_format_t* f = a ? &a->format : NULL;
        if (a && ((a->flags & MD_ATTRIBUTE_FLAG_TEMPORAL) || !md_attribute_type_is_numeric(f->type) || f->rank < 1 || f->rank > 2 ||
                  f->shape[f->rank - 1] != num_atoms)) a = NULL;
    }
    if (!a) return vial_rt_fail(k, "R0103", "the particles have no attribute %.*s", (int)name.len, name.ptr);
    const md_attribute_format_t* f = &a->format;
    const bool temporal = a->flags & MD_ATTRIBUTE_FLAG_TEMPORAL;
    const uint32_t var = f->rank == (temporal ? 3u : 2u) ? f->shape[temporal ? 1 : 0] : 1, comp = f->components;
    const size_t per = attr_frame_count(a);
    double* all = md_alloc(k->alloc, (per ? per : 1) * sizeof(double));
    const bool has = attr_at_frame(k, a, all, per);
    if (!has && !temporal) return vial_rt_fail(k, "R0103", "%s could not be read", full);
    const uint32_t n = vial_sets_size(s->sets, 0);
    const uint32_t* idx = vial_sets_items(s->sets, 0);
    uint32_t dims[3] = {n};
    uint8_t nd = 1;
    if (var > 1 || f->rank == (temporal ? 3u : 2u)) dims[nd++] = var;
    if (comp > 1) dims[nd++] = comp;
    const bool real = attr_real(a);
    vial_val_t o; if (!vial_k_make(k, real ? VIAL_DT_FLOAT : VIAL_DT_INT, nd, dims, &o)) return false;
    // Stored [variant][atom][component] at a frame; given [particle][variant][component]
    size_t e = 0;
    for (uint32_t i = 0; i < n; ++i) {
        for (uint32_t v = 0; v < var; ++v) {
            for (uint32_t c = 0; c < comp; ++c, ++e) {
                const double x = has ? all[((size_t)v * num_atoms + idx[i]) * comp + c] : 0.0;
                if (real) ((float*)o.data)[e] = (float)x;
                else ((int32_t*)o.data)[e] = (int32_t)x;
                if (!has || (real && !temporal && isnan(x))) vial_val_set_missing(&o, e, k->alloc);
            }
        }
    }
    o.origin = s->sets;
    *out = o;
    return true;
}

// ### REDUCTIONS ###

// Which dimensions a reduction takes: axis= as an int, 'frame', a tuple of them, or none for every dimension but the
// frame. On a series (VIAL_VAL_FRAMES) the frame is dimension 0 and the value's own dimensions follow it.
static bool axes_of(vial_kctx_t* k, const vial_val_t* axis, const vial_val_t* a, bool* red) {
    const uint8_t ndim = a->ndim;
    const bool frames = a->flags & VIAL_VAL_FRAMES;
    const uint8_t first = frames ? 1 : 0;
    for (uint8_t d = 0; d < ndim; ++d) red[d] = (axis == NULL || axis->dtype == VIAL_DT_NONE) && d >= first;
    if (!axis || axis->dtype == VIAL_DT_NONE) return true;
    const vial_val_t* items = axis->dtype == VIAL_DT_TUPLE ? axis->elems : axis;
    const uint32_t n = axis->dtype == VIAL_DT_TUPLE ? axis->num_elems : 1;
    for (uint32_t i = 0; i < n; ++i) {
        if (items[i].dtype == VIAL_DT_STR) {
            if (!frames) return vial_rt_fail(k, "R0103", "axis='frame' reduces a series of frames");
            red[0] = true;
            continue;
        }
        if (items[i].dtype != VIAL_DT_INT) return vial_rt_fail(k, "R0103", "axis= takes ints or 'frame'");
        int64_t ax = *(const int32_t*)items[i].data;
        const int64_t own = ndim - first;
        if (ax < 0) ax += own;
        if (ax < 0 || ax >= own) return vial_rt_fail(k, "R0103", "axis %d of %lld dimensions", *(const int32_t*)items[i].data, (long long)own);
        red[ax + first] = true;
    }
    return true;
}

// The circle that the periodic values of an op's first argument lie on; no width when they are not periodic
typedef struct circle_t { double beg, end, width; } circle_t;

static circle_t circle_of(const vial_kctx_t* k) {
    circle_t c = {0};
    if (!k->op || !k->op->num_args) return c;
    const vial_type_t* t = &k->in->ir->values[k->in->ir->args[k->op->arg_beg]].type;
    if (t->flags & VIAL_TYPE_PERIODIC) c = (circle_t){t->period_beg, t->period_end, (double)(t->period_end - t->period_beg)};
    return c;
}

static inline double circle_radians(circle_t c, double v) { return (v - c.beg) / c.width * 2.0 * 3.141592653589793; }

// The mean direction, in ]beg, end], of n values whose sines and cosines add up to sx and cx. Returns the length of their
// mean vector, 0 where the values cancel and there is no mean direction
static double circle_mean(circle_t c, double sx, double cx, double n, double* mean) {
    const double R = sqrt(sx * sx + cx * cx) / n;
    if (R < VIAL_CIRCLE_CANCELS) return 0.0;
    double m = atan2(sx, cx) / (2.0 * 3.141592653589793) * c.width + c.beg;
    while (m <= c.beg) m += c.width;
    while (m > c.end) m -= c.width;
    *mean = m;
    return R;
}

// A difference of two values of the circle, by the shorter way round
static inline double circle_short_way(circle_t c, double d) { return d - c.width * nearbyint(d / c.width); }

typedef enum { R_SUM, R_MEAN, R_MIN, R_MAX, R_STD, R_VAR, R_ANY, R_ALL, R_ARGMIN, R_ARGMAX, R_PROD, R_MEDIAN, R_PERCENTILE } red_t;

static int cmp_double(const void* a, const void* b) {
    const double x = *(const double*)a, y = *(const double*)b;
    return x < y ? -1 : x > y ? 1 : 0;
}

// The q-th percentile of n sorted values, interpolated linearly between the two nearest, as NumPy's default
static double percentile_of(const double* v, size_t n, double q) {
    if (!n) return NAN;
    const double pos = (q / 100.0) * (double)(n - 1);
    size_t lo = (size_t)pos;
    if (lo >= n - 1) return v[n - 1];
    const double f = pos - (double)lo;
    return v[lo] + (v[lo + 1] - v[lo]) * f;
}

// One reduction over a strided run of n values. Sums go to 8 lanes in order, then a pairwise tree, in 64 bits: the
// same order on every machine, whatever its vector width.
typedef struct racc_t {
    double lane[8], lane_sin[8], lane_cos[8], lane_sq[8];
    size_t count;
    double best;
    int64_t best_at;
    bool any_nan;
} racc_t;

static double tree8(const double* l) { return ((l[0] + l[1]) + (l[2] + l[3])) + ((l[4] + l[5]) + (l[6] + l[7])); }

static bool k_reduce(vial_kctx_t* k, red_t red, const vial_val_t* a, const vial_val_t* axis, double q, vial_val_t* out) {
    if (!a) return vial_rt_fail(k, "R0103", "a missing argument");
    const vial_type_t* rt = k->type;
    if (a->dtype == VIAL_DT_SET) {
        // any and all of sets: their union and intersection
        if (red != R_ANY && red != R_ALL) return vial_rt_fail(k, "R0103", "a reduction of sets other than any and all");
        const uint32_t n = a->sets->count;
        vial_sets_t* acc = NULL;
        for (uint32_t i = 0; i < n; ++i) {
            if (!acc) { acc = vial_sets_pick(a->sets, &i, 1, k->alloc); continue; }
            acc = red == R_ANY ? vial_sets_or(acc, 0, a->sets, i, k->alloc) : vial_sets_and(acc, 0, a->sets, i, k->alloc);
        }
        if (!acc) acc = vial_sets_one(NULL, 0, k->alloc);
        acc->single = true;
        *out = vial_val_sets(acc);
        return true;
    }
    if (!is_num(a->dtype)) return vial_rt_fail(k, "R0103", "a reduction of what is not a number");
    bool rd[VIAL_MAX_DIMS];
    if (!axes_of(k, axis, a, rd)) return false;
    // Output dimensions: those not reduced; the reduced ones are walked for each output element
    uint32_t odims[VIAL_MAX_DIMS], rdims[VIAL_MAX_DIMS];
    size_t ostr[VIAL_MAX_DIMS], rstr[VIAL_MAX_DIMS], st[VIAL_MAX_DIMS];
    uint8_t ond = 0, rnd = 0;
    {
        size_t s = 1;
        for (int d = a->ndim - 1; d >= 0; --d) { st[d] = s; s *= a->dims[d]; }
    }
    for (uint8_t d = 0; d < a->ndim; ++d) {
        if (rd[d]) { rdims[rnd] = a->dims[d]; rstr[rnd++] = st[d]; }
        else { odims[ond] = a->dims[d]; ostr[ond++] = st[d]; }
    }
    size_t on = 1, rn = 1;
    for (uint8_t d = 0; d < ond; ++d) on *= odims[d];
    for (uint8_t d = 0; d < rnd; ++d) rn *= rdims[d];
    const circle_t circle = circle_of(k);
    const bool periodic = (red == R_MEAN || red == R_STD || red == R_VAR) && circle.width > 0.0;
    const uint8_t odt = rt->dtype;
    vial_val_t o; if (!vial_k_make(k, odt, ond, odims, &o)) return false;
    // Sums of floats over the trailing dimensions with nothing missing: each output's inputs are rn in a row, so the
    // walk below is a plain loop, the same values into the same lanes in the same order, so the same bits
    bool trailing = !a->missing && a->dtype == VIAL_DT_FLOAT && !periodic && (red == R_SUM || red == R_MEAN || red == R_STD || red == R_VAR);
    for (uint8_t d = 0; trailing && d < a->ndim; ++d) trailing = rd[d] == (d >= a->ndim - rnd);
    trailing = trailing && rn > 0;     // an empty reduction has no data to point into
    // An order statistic gathers its values and sorts them
    const bool gathers = red == R_MEDIAN || red == R_PERCENTILE;
    double* gathered = gathers ? md_alloc(k->alloc, (rn ? rn : 1) * sizeof(double)) : NULL;
    for (size_t oi = 0; oi < on; ++oi) {
        size_t base = 0, rem = oi;
        for (int d = ond - 1; d >= 0; --d) { base += (rem % odims[d]) * ostr[d]; rem /= odims[d]; }
        racc_t acc;
        memset(&acc, 0, sizeof(acc));
        acc.best_at = -1;
        bool bool_acc = red == R_ALL;
        double prod = 1.0;
        size_t j = 0;
        if (trailing) {
            const float* X = (const float*)a->data + oi * rn;
            for (size_t ri = 0; ri < rn; ++ri) {
                const double v = X[ri];
                acc.lane[ri & 7] += v;
                acc.lane_sq[ri & 7] += v * v;
            }
            acc.count = rn;
        }
        for (size_t ri = 0; !trailing && ri < rn; ++ri) {
            size_t off = base, r2 = ri;
            for (int d = rnd - 1; d >= 0; --d) { off += (r2 % rdims[d]) * rstr[d]; r2 /= rdims[d]; }
            if (vial_val_is_missing(a, off)) continue;     // reductions skip missing entries
            const double v = num_at(a, off);
            const int lane = (int)(j & 7);
            j += 1;
            acc.count += 1;
            switch (red) {
            case R_SUM: case R_MEAN: case R_STD: case R_VAR:
                if (periodic) {
                    const double rad = circle_radians(circle, v);
                    acc.lane_sin[lane] += sin(rad);
                    acc.lane_cos[lane] += cos(rad);
                } else {
                    acc.lane[lane] += v;
                    acc.lane_sq[lane] += v * v;
                }
                break;
            case R_MIN: case R_ARGMIN:
                if (v != v) acc.any_nan = true;
                if (acc.best_at < 0 || v < acc.best) { acc.best = v; acc.best_at = (int64_t)ri; }
                break;
            case R_MAX: case R_ARGMAX:
                if (v != v) acc.any_nan = true;
                if (acc.best_at < 0 || v > acc.best) { acc.best = v; acc.best_at = (int64_t)ri; }
                break;
            case R_ANY: bool_acc = bool_acc || v != 0.0; break;
            case R_ALL: bool_acc = bool_acc && v != 0.0; break;
            case R_PROD: prod *= v; break;
            case R_MEDIAN: case R_PERCENTILE: gathered[acc.count - 1] = v; break;
            }
        }
        double r = 0.0;
        bool miss = false;
        switch (red) {
        case R_SUM: r = tree8(acc.lane); break;
        case R_MEAN: case R_STD: case R_VAR:
            if (!acc.count) { miss = true; break; }
            if (periodic) {
                const double sx = tree8(acc.lane_sin), cx = tree8(acc.lane_cos);
                const double R = circle_mean(circle, sx, cx, (double)acc.count, &r);
                if (R <= 0.0) { miss = true; break; }
                if (red != R_MEAN) {
                    const double sd = sqrt(-2.0 * log(R > 1.0 ? 1.0 : R)) * circle.width / (2.0 * 3.141592653589793);
                    r = red == R_STD ? sd : sd * sd;
                }
            } else {
                const double mean = tree8(acc.lane) / (double)acc.count;
                if (red == R_MEAN) r = mean;
                else {
                    double var = tree8(acc.lane_sq) / (double)acc.count - mean * mean;
                    if (var < 0.0) var = 0.0;
                    r = red == R_VAR ? var : sqrt(var);
                }
            }
            break;
        case R_MIN: case R_MAX:
            if (!acc.count) miss = true;
            r = acc.any_nan ? NAN : acc.best;
            break;
        case R_ARGMIN: case R_ARGMAX:
            if (!acc.count) miss = true;
            r = (double)acc.best_at;
            break;
        case R_ANY: case R_ALL: r = bool_acc; break;
        case R_PROD: r = prod; break;
        case R_MEDIAN: case R_PERCENTILE:
            if (!acc.count) { miss = true; break; }
            qsort(gathered, acc.count, sizeof(double), cmp_double);
            r = percentile_of(gathered, acc.count, red == R_MEDIAN ? 50.0 : q);
            break;
        }
        switch (odt) {
        case VIAL_DT_BOOL:    ((uint8_t*)o.data)[oi] = r != 0.0; break;
        case VIAL_DT_INT:
            if (r > INT32_MAX || r < INT32_MIN) miss = true;     // R0102
            else ((int32_t*)o.data)[oi] = (int32_t)r;
            break;
        case VIAL_DT_FLOAT:   ((float*)o.data)[oi] = (float)r; break;
        case VIAL_DT_FLOAT64: ((double*)o.data)[oi] = r; break;
        default: return vial_rt_fail(k, "R0103", "a reduction to what is not a number");
        }
        if (miss) vial_val_set_missing(&o, oi, k->alloc);
    }
    *out = o;
    return true;
}

// ### REDUCTIONS OVER EVERY PAIR ###
// VIAL_IR_PAIRS: a line of the matrix at a time, a row or a column, computed as displacement and norm compute an entry
// (b - a, mdlib's minimum image over the line, the squares summed in order and sqrtf) and reduced by k_reduce itself,
// so every result has the matrix's bits. Over every pair, each row is reduced and then the rows' results, which min,
// max, a count and any allow exactly. Memory is a line, not n * m.

// A count or any of d < r over the pairs the spatial search finds within a hair past r, each tested with the matrix's
// own entry: the same pairs pass as in the matrix, without computing the others.
typedef struct pairs_search_t {
    const float*        px;
    const float*        py;
    const md_unitcell_t* cell;
    uint32_t            test;
    double              r;
    bool                rows;
    int32_t*            counts;     // per row or column
} pairs_search_t;

static void pairs_search_cb(const uint32_t* i_idx, const uint32_t* j_idx, const float* d2, size_t n, void* user) {
    (void)d2;
    pairs_search_t* s = user;
    for (size_t q = 0; q < n; ++q) {
        const uint32_t i = i_idx[q], j = j_idx[q];
        const float* A = s->px + 3 * (size_t)i;
        const float* B = s->py + 3 * (size_t)j;
        md_float3_t v = {{B[0] - A[0], B[1] - A[1], B[2] - A[2]}};
        md_geom_min_image(v.elem, 0, 1, s->cell);
        float e = 0.0f;
        e += v.x * v.x;
        e += v.y * v.y;
        e += v.z * v.z;
        const float d = sqrtf(e);
        const bool pass = s->test == VIAL_CMP_LT ? (double)d < s->r : (double)d <= s->r;
        if (pass) s->counts[s->rows ? i : j] += 1;
    }
}

// Whether the search reports every pair within reach once, as one image: no triclinic cell, and reach short of half
// of every orthorhombic period
static bool search_ok(const md_unitcell_t* cell, double reach) {
    if (cell->flags & MD_UNITCELL_TRICLINIC) return false;
    if (!(cell->flags & MD_UNITCELL_PBC_ALL)) return true;
    float ext[3];
    md_unitcell_diag_extract_float(ext, cell);
    const uint32_t pbc[3] = {MD_UNITCELL_PBC_X, MD_UNITCELL_PBC_Y, MD_UNITCELL_PBC_Z};
    for (int c = 0; c < 3; ++c) if ((cell->flags & pbc[c]) && !(reach < 0.5 * ext[c])) return false;
    return true;
}

static bool all_finite(const float* v, size_t n) {
    for (size_t i = 0; i < n; ++i) if (!isfinite(v[i])) return false;
    return true;
}

// The nearest of each line among the pairs the search finds, each with the matrix's own entry; ties to the first
typedef struct pairs_nearest_t {
    const float*        px;
    const float*        py;
    const md_unitcell_t* cell;
    bool                rows;
    float*              best;
    int32_t*            at;
} pairs_nearest_t;

static void pairs_nearest_cb(const uint32_t* i_idx, const uint32_t* j_idx, const float* d2, size_t n, void* user) {
    (void)d2;
    pairs_nearest_t* s = user;
    for (size_t q = 0; q < n; ++q) {
        const uint32_t i = i_idx[q], j = j_idx[q];
        const float* A = s->px + 3 * (size_t)i;
        const float* B = s->py + 3 * (size_t)j;
        md_float3_t v = {{B[0] - A[0], B[1] - A[1], B[2] - A[2]}};
        md_geom_min_image(v.elem, 0, 1, s->cell);
        float e = 0.0f;
        e += v.x * v.x;
        e += v.y * v.y;
        e += v.z * v.z;
        const float d = sqrtf(e);
        const uint32_t L = s->rows ? i : j, other = s->rows ? j : i;
        if (s->at[L] < 0 || d < s->best[L] || (d == s->best[L] && (int32_t)other < s->at[L])) { s->best[L] = d; s->at[L] = (int32_t)other; }
    }
}

// within(): every particle against groups of eight points of `of`, rather than a spatial search over every particle,
// up to this many tests of eight particles against a group, about a millisecond
#define VIAL_WITHIN_BRUTE 262144

// How far the search for nearest pairs looks: a line whose nearest is past it is computed whole
#define VIAL_PAIRS_NEAR 8.0

bool vial_k_pairs(vial_kctx_t* k, uint32_t red, uint32_t axis, uint32_t test, const vial_val_t* x, const vial_val_t* y, const vial_val_t* r,
                  vial_val_t* out) {
    if (!x || !y || (test && !r)) return vial_rt_fail(k, "R0103", "a missing argument");
    vial_val_t px, py;
    if (!point(k, x, &px) || !point(k, y, &py)) return false;
    const size_t n = vial_val_count(&px) / 3, m = vial_val_count(&py) / 3;
    const red_t rd = red == VIAL_PAIRS_MIN ? R_MIN : red == VIAL_PAIRS_MAX ? R_MAX : red == VIAL_PAIRS_ARGMIN ? R_ARGMIN :
                     red == VIAL_PAIRS_ARGMAX ? R_ARGMAX : red == VIAL_PAIRS_COUNT ? R_SUM : R_ANY;
    const uint8_t odt = k->type->dtype;
    const md_unitcell_t cell = frame_cell(k);
    const double rv = test ? num_at(r, 0) : 0.0;
    const bool r_missing = test && vial_val_is_missing(r, 0);
    // The lines: rows of m entries, or columns of n
    const bool rows = axis != 0;

    // A count or any within a cutoff: the spatial search, where every pair it reports is one image, the cutoff short
    // of half an orthorhombic period, and no position is missing
    if (test && (red == VIAL_PAIRS_COUNT || red == VIAL_PAIRS_ANY) && !px.missing && !py.missing && !r_missing && rv >= 0.0 && rv < 1e6 && n && m) {
        const double reach = nextafter(rv, 1e30) * 1.00001 + 1e-4;
        if (search_ok(&cell, reach)) {
            int32_t* counts = md_alloc(k->alloc, (rows ? n : m) * sizeof(int32_t));
            memset(counts, 0, (rows ? n : m) * sizeof(int32_t));
            pairs_search_t ps = {.px = px.data, .py = py.data, .cell = &cell, .test = test, .r = rv, .rows = rows, .counts = counts};
            md_spatial_acc_t acc = {.alloc = k->alloc};
            k_spatial_init(k, &acc, py.data, m, reach, &cell);
            md_spatial_acc_for_each_external_vs_internal_pair_within_cutoff(&acc, px.data, 0, NULL, n, reach, pairs_search_cb, &ps, 0);
            md_spatial_acc_free(&acc);
            const size_t nl = rows ? n : m;
            if (axis == VIAL_PAIRS_ALL) {
                int64_t total = 0;
                for (size_t L = 0; L < nl; ++L) total += counts[L];
                vial_val_t o;
                if (!vial_k_make(k, odt, 0, NULL, &o)) return false;
                if (red == VIAL_PAIRS_ANY) *(uint8_t*)o.data = total > 0;
                else if (total > INT32_MAX) vial_val_set_missing(&o, 0, k->alloc);     // R0102, as the sum gives
                else *(int32_t*)o.data = (int32_t)total;
                *out = o;
                return true;
            }
            vial_val_t o;
            const uint32_t od[1] = {(uint32_t)nl};
            if (!vial_k_make(k, odt, 1, od, &o)) return false;
            for (size_t L = 0; L < nl; ++L) {
                if (red == VIAL_PAIRS_ANY) ((uint8_t*)o.data)[L] = counts[L] > 0;
                else ((int32_t*)o.data)[L] = counts[L];
            }
            *out = o;
            return true;
        }
    }
    // The minimum or maximum over every pair: the closest or farthest pair's entry, by the kernels
    if (!test && axis == VIAL_PAIRS_ALL && (red == VIAL_PAIRS_MIN || red == VIAL_PAIRS_MAX) && odt == VIAL_DT_FLOAT && !px.missing && !py.missing && n && m && !k->in->plain) {
        float best;
        int32_t bi, bj;
        if (pair_extreme_fast(k->alloc, px.data, (uint32_t)n, py.data, (uint32_t)m, &cell, red == VIAL_PAIRS_MIN, &best, &bi, &bj)) {
            vial_val_t o;
            if (!vial_k_make(k, odt, 0, NULL, &o)) return false;
            *(float*)o.data = best;
            *out = o;
            return true;
        }
    }
    const size_t lines = rows ? n : m, len = rows ? m : n;
    md_float3_t* buf = md_alloc(k->alloc, (len ? len : 1) * sizeof(md_float3_t));
    vial_val_t line = {.dtype = test ? VIAL_DT_BOOL : VIAL_DT_FLOAT, .ndim = 1, .dims = {(uint32_t)len}};
    line.data = md_alloc(k->alloc, (len ? len : 1) * sizeof(float));
    const size_t mask_bytes = ((len ? len : 1) + 63) / 64 * sizeof(uint64_t);
    uint64_t* mask = md_alloc(k->alloc, mask_bytes);
    // One line's reduction to a scalar of the result's dtype, or of the partial's over every pair
    const vial_type_t lt = vial_type_scalar((vial_dtype_t)odt);
    vial_kctx_t lk = *k;
    lk.type = &lt;
    vial_val_t o;
    const uint32_t odims[1] = {(uint32_t)lines};
    if (!vial_k_make(k, odt, 1, odims, &o)) return false;
    const size_t es = vial_dtype_size(odt);

    // The nearest of each line: every pair within VIAL_PAIRS_NEAR is found by the search, so a line whose nearest found
    // is that close has it exactly, ties to the first as argmin has them; the other lines are computed whole below
    uint8_t* resolved = NULL;
    const double near_reach = VIAL_PAIRS_NEAR * 1.00001 + 1e-4;
    if (!test && (red == VIAL_PAIRS_MIN || red == VIAL_PAIRS_ARGMIN) && !px.missing && !py.missing && n && m && search_ok(&cell, near_reach) &&
        all_finite(px.data, 3 * n) && all_finite(py.data, 3 * m)) {
        float* best = md_alloc(k->alloc, lines * sizeof(float));
        int32_t* at = md_alloc(k->alloc, lines * sizeof(int32_t));
        for (size_t L = 0; L < lines; ++L) { best[L] = 0.0f; at[L] = -1; }
        pairs_nearest_t ns = {.px = px.data, .py = py.data, .cell = &cell, .rows = rows, .best = best, .at = at};
        md_spatial_acc_t acc = {.alloc = k->alloc};
        k_spatial_init(k, &acc, py.data, m, near_reach, &cell);
        md_spatial_acc_for_each_external_vs_internal_pair_within_cutoff(&acc, px.data, 0, NULL, n, near_reach, pairs_nearest_cb, &ns, 0);
        md_spatial_acc_free(&acc);
        resolved = md_alloc(k->alloc, lines);
        for (size_t L = 0; L < lines; ++L) {
            resolved[L] = at[L] >= 0 && (double)best[L] <= VIAL_PAIRS_NEAR;
            if (!resolved[L]) continue;
            if (red == VIAL_PAIRS_MIN) ((float*)o.data)[L] = best[L];
            else ((int32_t*)o.data)[L] = at[L];
        }
    }
    for (size_t L = 0; L < lines; ++L) {
        if ((L & 63) == 0 && k->in->stop && md_atomic_load64(k->in->stop)) { k->in->interrupted = true; return false; }
        if (resolved && resolved[L]) continue;
        bool any_missing = r_missing;
        for (size_t e = 0; e < len; ++e) {
            const size_t i = rows ? L : e, j = rows ? e : L;
            const float* A = (const float*)px.data + 3 * i;
            const float* B = (const float*)py.data + 3 * j;
            buf[e] = (md_float3_t){{B[0] - A[0], B[1] - A[1], B[2] - A[2]}};
        }
        md_geom_min_image((float*)buf, 0, len, &cell);
        memset(mask, 0, mask_bytes);
        for (size_t e = 0; e < len; ++e) {
            const size_t i = rows ? L : e, j = rows ? e : L;
            float s = 0.0f;
            s += buf[e].x * buf[e].x;
            s += buf[e].y * buf[e].y;
            s += buf[e].z * buf[e].z;
            const float d = sqrtf(s);
            bool miss = r_missing;
            for (int c = 0; c < 3 && !miss; ++c) miss = vial_val_is_missing(&px, 3 * i + c) || vial_val_is_missing(&py, 3 * j + c);
            if (miss) { mask[e >> 6] |= 1ull << (e & 63); any_missing = true; }
            if (test) ((uint8_t*)line.data)[e] = test == VIAL_CMP_LT ? (double)d < rv : (double)d <= rv;
            else ((float*)line.data)[e] = d;
        }
        line.missing = any_missing ? mask : NULL;
        vial_val_t res;
        if (!k_reduce(&lk, rd, &line, NULL, 0.0, &res)) return false;
        memcpy((uint8_t*)o.data + L * es, res.data, es);
        if (vial_val_is_missing(&res, 0)) vial_val_set_missing(&o, L, k->alloc);
    }
    if (axis != VIAL_PAIRS_ALL) { *out = o; return true; }
    // Over every pair: the rows' results reduced, as the matrix's entries are; a count sums the rows' counts
    return k_reduce(k, rd, &o, NULL, 0.0, out);
}

// ### ELEMENTWISE MATH ###

static bool k_math1(vial_kctx_t* k, const char* name, const vial_val_t* a, vial_val_t* out) {
    if (!a) return vial_rt_fail(k, "R0103", "a missing argument");
    const uint8_t odt = k->type->dtype;
    const vial_type_t* at = k->op && k->op->num_args ? &k->in->ir->values[k->in->ir->args[k->op->arg_beg]].type : NULL;
    // sin, cos and tan take an angle to radians: from its unit, or from degrees where it has none
    double scale = 1.0;
    if (!strcmp(name, "sin") || !strcmp(name, "cos") || !strcmp(name, "tan")) {
        if (!(at && at->unit_kind == VIAL_UNIT_KNOWN && md_unit_conversion_factor(&scale, at->unit, md_unit_radian()))) scale = 1.0 / DEG_PER_RAD;
    }
    const size_t n = vial_val_count(a);
    if (odt == VIAL_DT_INT) {
        const vial_val_t x = vial_val_as(a, VIAL_DT_INT, k->alloc);
        vial_val_t o; if (!vial_k_make(k, VIAL_DT_INT, x.ndim, x.dims, &o)) return false;
        const bool is_abs = !strcmp(name, "abs");
        for (size_t i = 0; i < n; ++i) {
            const int32_t v = ((const int32_t*)x.data)[i];
            if (is_abs) { if (v == INT32_MIN) vial_val_set_missing(&o, i, k->alloc); else ((int32_t*)o.data)[i] = v < 0 ? -v : v; }
            else ((int32_t*)o.data)[i] = v;    // floor, ceil and round of ints
        }
        o.missing = o.missing ? o.missing : x.missing;
        *out = o;
        return true;
    }
    // In double, rounded once to the result's dtype: a float's sin is the float nearest the sine of its value, not
    // whatever sinf makes of it, and an angle in degrees is turned to radians before any rounding
    enum { M_ABS, M_FLOOR, M_CEIL, M_ROUND, M_SQRT, M_EXP, M_LOG, M_LOG10, M_SIN, M_COS, M_TAN, M_ASIN, M_ACOS, M_ATAN, M_COUNT };
    static const char* names[M_COUNT] = {"abs", "floor", "ceil", "round", "sqrt", "exp", "log", "log10", "sin", "cos", "tan", "asin", "acos", "atan"};
    int fn = -1;
    for (int f = 0; f < M_COUNT; ++f) if (!strcmp(name, names[f])) fn = f;
    if (fn < 0) return vial_rt_fail(k, "R0103", "%s is not evaluated yet", name);
    const vial_val_t x = vial_val_as(a, odt, k->alloc);
    vial_val_t o; if (!vial_k_make(k, odt, x.ndim, x.dims, &o)) return false;
    // Floats through sqrt, abs, floor and ceil: as the loop below computes them, without its switches per element
    const bool plain = odt == VIAL_DT_FLOAT && x.dtype == VIAL_DT_FLOAT && (fn == M_SQRT || fn == M_ABS || fn == M_FLOOR || fn == M_CEIL);
    if (plain) {
        const float* X = (const float*)x.data;
        float* O = (float*)o.data;
        switch (fn) {
        case M_SQRT:  for (size_t i = 0; i < n; ++i) O[i] = (float)sqrt((double)X[i] * scale); break;
        case M_ABS:   for (size_t i = 0; i < n; ++i) O[i] = (float)fabs((double)X[i] * scale); break;
        case M_FLOOR: for (size_t i = 0; i < n; ++i) O[i] = (float)floor((double)X[i] * scale); break;
        default:      for (size_t i = 0; i < n; ++i) O[i] = (float)ceil((double)X[i] * scale); break;
        }
    }
    for (size_t i = 0; !plain && i < n; ++i) {
        const double v = num_at(&x, i) * scale;
        double r;
        switch (fn) {
        case M_ABS:   r = fabs(v); break;
        case M_FLOOR: r = floor(v); break;
        case M_CEIL:  r = ceil(v); break;
        case M_ROUND: r = nearbyint(v); break;
        case M_SQRT:  r = sqrt(v); break;
        case M_EXP:   r = exp(v); break;
        case M_LOG:   r = log(v); break;
        case M_LOG10: r = log10(v); break;
        case M_SIN:   r = sin(v); break;
        case M_COS:   r = cos(v); break;
        case M_TAN:   r = tan(v); break;
        case M_ASIN:  r = asin(v) * DEG_PER_RAD; break;
        case M_ACOS:  r = acos(v) * DEG_PER_RAD; break;
        default:      r = atan(v) * DEG_PER_RAD; break;
        }
        if (odt == VIAL_DT_FLOAT) ((float*)o.data)[i] = (float)r;
        else ((double*)o.data)[i] = r;
    }
    o.missing = x.missing;
    o.origin = a->origin;
    *out = o;
    return true;
}

// Elementwise over broadcast arguments, in the result's dtype: where, clip, atan2, min and max of two
static bool k_elementwise(vial_kctx_t* k, const char* name, const vial_val_t* const* xs, uint32_t nx, vial_val_t* out) {
    const uint8_t odt = k->type->dtype;
    uint8_t nd = 0;
    for (uint32_t i = 0; i < nx; ++i) if (xs[i]->ndim > nd) nd = xs[i]->ndim;
    uint32_t dims[VIAL_MAX_DIMS];
    for (uint8_t d = 0; d < nd; ++d) dims[d] = 1;
    for (uint32_t i = 0; i < nx; ++i) {
        for (uint8_t d = 0; d < xs[i]->ndim; ++d) {
            uint32_t* o = &dims[nd - xs[i]->ndim + d];
            if (*o == 1) *o = xs[i]->dims[d];
            else if (xs[i]->dims[d] != 1 && xs[i]->dims[d] != *o) return vial_rt_fail(k, "R0103", "extents %u and %u do not broadcast", *o, xs[i]->dims[d]);
        }
    }
    size_t n = 1;
    for (uint8_t d = 0; d < nd; ++d) n *= dims[d];
    vial_val_t o; if (!vial_k_make(k, odt, nd, dims, &o)) return false;
    for (size_t i = 0; i < n; ++i) {
        double v[4] = {0};
        bool missing[4] = {0}, miss = false;
        for (uint32_t q = 0; q < nx; ++q) {
            size_t rem = i, off = 0, s = 1;
            for (int d = nd - 1; d >= 0; --d) {
                const uint32_t x = (uint32_t)(rem % dims[d]);
                rem /= dims[d];
                const int dd = d - (nd - xs[q]->ndim);
                if (dd >= 0) { if (xs[q]->dims[dd] != 1) off += x * s; s *= xs[q]->dims[dd]; }
            }
            v[q] = num_at(xs[q], off);
            missing[q] = vial_val_is_missing(xs[q], off);
            miss = miss || missing[q];
        }
        double r;
        if (!strcmp(name, "where")) {
            // Only the chosen side's missing counts, and the condition's
            const int side = v[0] != 0.0 ? 1 : 2;
            r = v[side];
            miss = missing[0] || missing[side];
        } else if (!strcmp(name, "clip")) {
            r = v[0] < v[1] ? v[1] : v[0] > v[2] ? v[2] : v[0];
        } else if (!strcmp(name, "atan2")) {
            r = odt == VIAL_DT_FLOAT ? (double)(atan2f((float)v[0], (float)v[1]) * (float)DEG_PER_RAD) : atan2(v[0], v[1]) * DEG_PER_RAD;
        } else if (!strcmp(name, "min")) {
            r = v[0] != v[0] || v[1] != v[1] ? NAN : v[0] < v[1] ? v[0] : v[1];
        } else if (!strcmp(name, "max")) {
            r = v[0] != v[0] || v[1] != v[1] ? NAN : v[0] > v[1] ? v[0] : v[1];
        } else {
            return vial_rt_fail(k, "R0103", "%s is not evaluated yet", name);
        }
        switch (odt) {
        case VIAL_DT_BOOL:    ((uint8_t*)o.data)[i] = r != 0.0; break;
        case VIAL_DT_INT:     ((int32_t*)o.data)[i] = (int32_t)r; break;
        case VIAL_DT_FLOAT:   ((float*)o.data)[i] = (float)r; break;
        case VIAL_DT_FLOAT64: ((double*)o.data)[i] = r; break;
        }
        if (miss) vial_val_set_missing(&o, i, k->alloc);
    }
    *out = o;
    return true;
}

// The length over a dimension, the last unless axis= says otherwise, or v divided by it (over the last always). In float
// with a fixed order, as dot below
static bool k_norm(vial_kctx_t* k, const vial_val_t* a, const vial_val_t* axis, bool normalize, vial_val_t* out) {
    if (!a) return vial_rt_fail(k, "R0103", "a missing argument");
    const vial_val_t x = vial_val_as(a, VIAL_DT_FLOAT, k->alloc);
    if (!x.ndim) return vial_rt_fail(k, "R0103", "norm of a scalar");
    int64_t ax = axis && axis->dtype == VIAL_DT_INT ? *(const int32_t*)axis->data : -1;
    if (ax < 0) ax += x.ndim;
    if (ax < 0 || ax >= x.ndim) return vial_rt_fail(k, "R0103", "axis out of range");
    const uint32_t m = x.dims[ax];
    uint32_t dims[VIAL_MAX_DIMS];
    uint8_t nd = 0;
    size_t outer = 1, inner = 1;
    for (uint8_t d = 0; d < x.ndim; ++d) {
        if (d != ax || normalize) dims[nd++] = x.dims[d];
        if (d < ax) outer *= x.dims[d];
        if (d > ax) inner *= x.dims[d];
    }
    vial_val_t o;
    if (!vial_k_make(k, VIAL_DT_FLOAT, nd, dims, &o)) return false;
    if (m == 3 && inner == 1 && !normalize && !x.missing) {
        // Lengths of vectors, the commonest: the sum below in the same order, ((0 + a) + b) + c being (a + b) + c
        const float* v = (const float*)x.data;
        float* O = (float*)o.data;
        for (size_t i = 0; i < outer; ++i) {
            const float a0 = v[3 * i], a1 = v[3 * i + 1], a2 = v[3 * i + 2];
            O[i] = sqrtf((a0 * a0 + a1 * a1) + a2 * a2);
        }
        o.origin = a->origin;
        *out = o;
        return true;
    }
    for (size_t i = 0; i < outer * inner; ++i) {
        const size_t beg = (i / inner) * m * inner + i % inner;     // of the vector, its components inner apart
        const float* v = (const float*)x.data + beg;
        float s = 0.0f;
        bool miss = false;
        for (uint32_t c = 0; c < m; ++c) s += v[c * inner] * v[c * inner];
        for (uint32_t c = 0; x.missing && c < m; ++c) miss = miss || vial_val_is_missing(&x, beg + c * inner);
        const float l = sqrtf(s);
        if (normalize) {
            for (uint32_t c = 0; c < m; ++c) {
                ((float*)o.data)[beg + c] = v[c] / l;
                if (miss) vial_val_set_missing(&o, beg + c, k->alloc);
            }
        } else {
            ((float*)o.data)[i] = l;
            if (miss) vial_val_set_missing(&o, i, k->alloc);
        }
    }
    if (!normalize && ax == x.ndim - 1) o.origin = a->origin;
    *out = o;
    return true;
}

static bool k_dot_cross(vial_kctx_t* k, const vial_val_t* a, const vial_val_t* b, bool cross, vial_val_t* out) {
    if (!a || !b) return vial_rt_fail(k, "R0103", "a missing argument");
    const vial_val_t x = vial_val_as(a, VIAL_DT_FLOAT, k->alloc), y = vial_val_as(b, VIAL_DT_FLOAT, k->alloc);
    if (!x.ndim || !y.ndim || x.dims[x.ndim - 1] != y.dims[y.ndim - 1]) return vial_rt_fail(k, "R0103", "last dimensions differ");
    const uint32_t m = x.dims[x.ndim - 1];
    if (cross && m != 3) return vial_rt_fail(k, "R0103", "cross takes a last dimension of 3");
    // Rows broadcast
    vial_val_t lx = x, ly = y;
    lx.ndim -= 1; ly.ndim -= 1;
    uint8_t nd = lx.ndim > ly.ndim ? lx.ndim : ly.ndim;
    uint32_t dims[VIAL_MAX_DIMS + 1];
    for (uint8_t d = 0; d < nd; ++d) dims[d] = 1;
    for (int w = 0; w < 2; ++w) {
        const vial_val_t* v = w ? &ly : &lx;
        for (uint8_t d = 0; d < v->ndim; ++d) {
            uint32_t* o = &dims[nd - v->ndim + d];
            if (*o == 1) *o = v->dims[d];
            else if (v->dims[d] != 1 && v->dims[d] != *o) return vial_rt_fail(k, "R0103", "rows do not broadcast");
        }
    }
    size_t n = 1;
    for (uint8_t d = 0; d < nd; ++d) n *= dims[d];
    if (cross) dims[nd] = 3;
    vial_val_t o; if (!vial_k_make(k, VIAL_DT_FLOAT, cross ? nd + 1 : nd, dims, &o)) return false;
    for (size_t i = 0; i < n; ++i) {
        size_t rem = i, ia = 0, ib = 0, sa = 1, sb = 1;
        for (int d = nd - 1; d >= 0; --d) {
            const uint32_t q = (uint32_t)(rem % dims[d]);
            rem /= dims[d];
            const int da = d - (nd - lx.ndim), db = d - (nd - ly.ndim);
            if (da >= 0) { if (lx.dims[da] != 1) ia += q * sa; sa *= lx.dims[da]; }
            if (db >= 0) { if (ly.dims[db] != 1) ib += q * sb; sb *= ly.dims[db]; }
        }
        const float* u = (const float*)x.data + ia * m;
        const float* v = (const float*)y.data + ib * m;
        if (cross) {
            float* r = (float*)o.data + 3 * i;
            r[0] = u[1] * v[2] - u[2] * v[1];
            r[1] = u[2] * v[0] - u[0] * v[2];
            r[2] = u[0] * v[1] - u[1] * v[0];
        } else {
            float s = 0.0f;
            for (uint32_t c = 0; c < m; ++c) s += u[c] * v[c];
            ((float*)o.data)[i] = s;
        }
    }
    *out = o;
    return true;
}

// ### ARRAYS ###

static bool k_fill(vial_kctx_t* k, double v, vial_val_t* out) {
    const vial_type_t* t = k->type;
    uint32_t dims[VIAL_MAX_DIMS];
    for (uint8_t d = 0; d < t->ndim; ++d) {
        if (t->dims[d].kind != VIAL_EXT_STATIC) return vial_rt_fail(k, "R0103", "a shape not known when compiling");
        dims[d] = t->dims[d].n;
    }
    vial_val_t o; if (!vial_k_make(k, t->dtype, t->ndim, dims, &o)) return false;
    const size_t n = vial_val_count(&o);
    for (size_t i = 0; i < n; ++i) {
        switch (t->dtype) {
        case VIAL_DT_BOOL:    ((uint8_t*)o.data)[i] = v != 0.0; break;
        case VIAL_DT_INT:     ((int32_t*)o.data)[i] = (int32_t)v; break;
        case VIAL_DT_FLOAT:   ((float*)o.data)[i] = (float)v; break;
        case VIAL_DT_FLOAT64: ((double*)o.data)[i] = v; break;
        }
    }
    *out = o;
    return true;
}

static bool k_like(vial_kctx_t* k, const vial_val_t* a, double v, vial_val_t* out) {
    if (!a) return vial_rt_fail(k, "R0103", "a missing argument");
    vial_val_t o; if (!vial_k_make(k, k->type->dtype, a->ndim, a->dims, &o)) return false;
    const size_t n = vial_val_count(&o);
    for (size_t i = 0; i < n; ++i) {
        switch (o.dtype) {
        case VIAL_DT_BOOL:    ((uint8_t*)o.data)[i] = v != 0.0; break;
        case VIAL_DT_INT:     ((int32_t*)o.data)[i] = (int32_t)v; break;
        case VIAL_DT_FLOAT:   ((float*)o.data)[i] = (float)v; break;
        case VIAL_DT_FLOAT64: ((double*)o.data)[i] = v; break;
        }
    }
    *out = o;
    return true;
}

static bool k_range(vial_kctx_t* k, const bargs_t* ba, vial_val_t* out) {
    int64_t lo = 0, hi = 0, step = 1;
    const vial_val_t* a0 = arg(ba, "", 0);
    const vial_val_t* a1 = arg(ba, "", 1);
    const vial_val_t* a2 = arg(ba, "", 2);
    if (!a0) return vial_rt_fail(k, "R0103", "range takes 1 to 3 ints");
    if (a1) { lo = (int64_t)num_at(a0, 0); hi = (int64_t)num_at(a1, 0); } else hi = (int64_t)num_at(a0, 0);
    if (a2) step = (int64_t)num_at(a2, 0);
    if (!step) return vial_rt_fail(k, "R0103", "range's step is 0");
    int64_t c = step > 0 ? (hi - lo + step - 1) / step : (lo - hi - step - 1) / (-step);
    if (c < 0) c = 0;
    if (!vial_k_room(k, (size_t)c)) return false;
    const uint32_t n = (uint32_t)c;
    vial_val_t o; if (!vial_k_make(k, VIAL_DT_INT, 1, &n, &o)) return false;
    for (uint32_t i = 0; i < n; ++i) ((int32_t*)o.data)[i] = (int32_t)(lo + (int64_t)i * step);
    *out = o;
    return true;
}

static bool k_concatenate(vial_kctx_t* k, const vial_val_t* items, const vial_val_t* axis, vial_val_t* out) {
    if (!items || items->dtype != VIAL_DT_TUPLE) return vial_rt_fail(k, "R0103", "concatenate takes a tuple or list of arrays");
    const uint32_t n = items->num_elems;
    if (!n) return vial_rt_fail(k, "R0103", "concatenate of nothing");
    const vial_val_t* e = items->elems;
    const uint8_t nd = e[0].ndim;
    int64_t ax = axis && axis->dtype == VIAL_DT_INT ? *(const int32_t*)axis->data : 0;
    if (ax < 0) ax += nd;
    if (ax < 0 || ax >= nd) return vial_rt_fail(k, "R0103", "axis %lld of %u dimensions", (long long)ax, nd);
    uint32_t dims[VIAL_MAX_DIMS];
    memcpy(dims, e[0].dims, nd * sizeof(uint32_t));
    dims[ax] = 0;
    for (uint32_t i = 0; i < n; ++i) {
        if (e[i].ndim != nd) return vial_rt_fail(k, "R0103", "concatenate of different ranks");
        for (uint8_t d = 0; d < nd; ++d) if (d != ax && e[i].dims[d] != e[0].dims[d]) return vial_rt_fail(k, "R0103", "concatenate of different shapes");
        dims[ax] += e[i].dims[ax];
    }
    const uint8_t dt = k->type->dtype;
    if (dt == VIAL_DT_SET) {
        // Sets are stored flat, row-major, so joining along the first dimension appends them, whatever each one's count
        if (ax != 0 || nd > 2) return vial_rt_fail(k, "R0103", "concatenate of sets joins the first dimension");
        uint32_t count = 0, total = 0;
        for (uint32_t i = 0; i < n; ++i) {
            if (!e[i].sets) return vial_rt_fail(k, "R0103", "concatenate of sets without sets");
            count += e[i].sets->count;
            total += e[i].sets->offset[e[i].sets->count];
        }
        vial_sets_t* s = md_alloc(k->alloc, sizeof(vial_sets_t));
        memset(s, 0, sizeof(*s));
        s->count = count;
        s->offset = md_alloc(k->alloc, ((size_t)count + 1) * sizeof(uint32_t));
        s->idx = md_alloc(k->alloc, ((size_t)total + 1) * sizeof(uint32_t));
        s->offset[0] = 0;
        uint32_t c = 0, at = 0;
        for (uint32_t i = 0; i < n; ++i) {
            const vial_sets_t* q = e[i].sets;
            for (uint32_t j = 0; j < q->count; ++j) {
                const uint32_t sz = vial_sets_size(q, j);
                memcpy(s->idx + at, vial_sets_items(q, j), sz * sizeof(uint32_t));
                at += sz;
                s->offset[++c] = at;
            }
        }
        *out = vial_val_sets(s);
        out->ndim = nd;
        memcpy(out->dims, dims, nd * sizeof(uint32_t));
        return true;
    }
    vial_val_t o; if (!vial_k_make(k, dt, nd, dims, &o)) return false;
    const size_t es = vial_dtype_size(dt);
    size_t outer = 1, inner = 1;
    for (int64_t d = 0; d < ax; ++d) outer *= dims[d];
    for (uint8_t d = (uint8_t)(ax + 1); d < nd; ++d) inner *= dims[d];
    size_t at = 0;
    for (uint32_t i = 0; i < n; ++i) {
        const vial_val_t c = vial_val_as(&e[i], dt, k->alloc);
        const size_t chunk = (size_t)e[i].dims[ax] * inner;
        for (size_t q = 0; q < outer; ++q) {
            memcpy((uint8_t*)o.data + (q * dims[ax] * inner + at) * es, (const uint8_t*)c.data + q * chunk * es, chunk * es);
            for (size_t r = 0; r < chunk; ++r) if (vial_val_is_missing(&c, q * chunk + r)) vial_val_set_missing(&o, q * dims[ax] * inner + at + r, k->alloc);
        }
        at += chunk;
    }
    *out = o;
    return true;
}

static bool k_missing_where(vial_kctx_t* k, const vial_val_t* c, const vial_val_t* x, vial_val_t* out) {
    if (!c || !x) return vial_rt_fail(k, "R0103", "a missing argument");
    // Data of its own: marking an entry missing zeroes what is under it, which in x's data would change x, as every
    // other reader of x sees it
    const size_t n = vial_val_count(x);
    vial_val_t o = *x;
    o.missing = NULL;
    if (x->data && vial_dtype_size(x->dtype)) {
        if (!vial_k_make(k, x->dtype, x->ndim, x->dims, &o)) return false;
        md_memcpy(o.data, x->data, n * vial_dtype_size(x->dtype));
        o.origin = x->origin;
        o.flags = x->flags;
    }
    // c broadcasts against x
    for (size_t i = 0; i < n; ++i) {
        size_t rem = i, off = 0, s = 1;
        for (int d = x->ndim - 1; d >= 0; --d) {
            const uint32_t q = (uint32_t)(rem % x->dims[d]);
            rem /= x->dims[d];
            const int dd = d - (x->ndim - c->ndim);
            if (dd >= 0) { if (c->dims[dd] != 1) off += q * s; s *= c->dims[dd]; }
        }
        if (vial_val_is_missing(x, i) || (((const uint8_t*)c->data)[off] && !vial_val_is_missing(c, off))) vial_val_set_missing(&o, i, k->alloc);
    }
    *out = o;
    return true;
}

static bool k_valid(vial_kctx_t* k, const vial_val_t* x, vial_val_t* out) {
    if (!x) return vial_rt_fail(k, "R0103", "a missing argument");
    vial_val_t o; if (!vial_k_make(k, VIAL_DT_BOOL, x->ndim, x->dims, &o)) return false;
    const size_t n = vial_val_count(x);
    for (size_t i = 0; i < n; ++i) ((uint8_t*)o.data)[i] = !vial_val_is_missing(x, i);
    *out = o;
    return true;
}

static bool k_filled(vial_kctx_t* k, const vial_val_t* x, const vial_val_t* v, vial_val_t* out) {
    if (!x || !v) return vial_rt_fail(k, "R0103", "a missing argument");
    const uint8_t dt = k->type->dtype;
    vial_val_t o = vial_val_as(x, dt, k->alloc);
    vial_val_t c; if (!vial_k_make(k, dt, o.ndim, o.dims, &c)) return false;
    const size_t n = vial_val_count(&o), es = vial_dtype_size(dt);
    memcpy(c.data, o.data, n * es);
    const vial_val_t fv = vial_val_as(v, dt, k->alloc);
    for (size_t i = 0; i < n; ++i) if (vial_val_is_missing(x, i)) memcpy((uint8_t*)c.data + i * es, fv.data, es);
    *out = c;
    return true;
}

static bool k_diff(vial_kctx_t* k, const vial_val_t* a, const vial_val_t* axis, vial_val_t* out) {
    if (!a) return vial_rt_fail(k, "R0103", "a missing argument");
    const uint8_t dt = k->type->dtype;
    const vial_val_t x = vial_val_as(a, dt, k->alloc);
    int64_t ax = axis && axis->dtype == VIAL_DT_INT ? *(const int32_t*)axis->data : 0;
    if (ax < 0) ax += x.ndim;
    if (ax < 0 || ax >= x.ndim) return vial_rt_fail(k, "R0103", "axis out of range");
    uint32_t dims[VIAL_MAX_DIMS];
    memcpy(dims, x.dims, x.ndim * sizeof(uint32_t));
    if (!dims[ax]) return vial_rt_fail(k, "R0103", "diff of an empty dimension");
    dims[ax] -= 1;
    vial_val_t o; if (!vial_k_make(k, dt, x.ndim, dims, &o)) return false;
    size_t outer = 1, inner = 1;
    for (int64_t d = 0; d < ax; ++d) outer *= x.dims[d];
    for (uint8_t d = (uint8_t)(ax + 1); d < x.ndim; ++d) inner *= x.dims[d];
    for (size_t q = 0; q < outer; ++q) {
        for (uint32_t i = 0; i < dims[ax]; ++i) {
            for (size_t r = 0; r < inner; ++r) {
                const size_t s0 = (q * x.dims[ax] + i) * inner + r, s1 = s0 + inner, d0 = (q * dims[ax] + i) * inner + r;
                switch (dt) {
                case VIAL_DT_FLOAT:   ((float*)o.data)[d0] = ((const float*)x.data)[s1] - ((const float*)x.data)[s0]; break;
                case VIAL_DT_FLOAT64: ((double*)o.data)[d0] = ((const double*)x.data)[s1] - ((const double*)x.data)[s0]; break;
                case VIAL_DT_INT:     ((int32_t*)o.data)[d0] = ((const int32_t*)x.data)[s1] - ((const int32_t*)x.data)[s0]; break;
                }
                if (vial_val_is_missing(&x, s0) || vial_val_is_missing(&x, s1)) vial_val_set_missing(&o, d0, k->alloc);
            }
        }
    }
    *out = o;
    return true;
}

// cumsum, sort and argsort along one axis, keeping the shape. A missing value stays missing in a cumsum, and what
// follows it too; sorted, missing values go last, as NaN does in NumPy, and argsort gives their positions last.
typedef struct sort_key_t { double v; uint32_t i; bool miss; } sort_key_t;

static int cmp_sort_key(const void* a, const void* b) {
    const sort_key_t* x = a;
    const sort_key_t* y = b;
    if (x->miss != y->miss) return x->miss ? 1 : -1;
    if (x->v < y->v) return -1;
    if (x->v > y->v) return 1;
    return x->i < y->i ? -1 : x->i > y->i ? 1 : 0;     // stable
}

static bool k_along(vial_kctx_t* k, const char* name, const vial_val_t* a, const vial_val_t* axis, vial_val_t* out) {
    if (!a) return vial_rt_fail(k, "R0103", "a missing argument");
    const bool cum = !strcmp(name, "cumsum"), arg = !strcmp(name, "argsort");
    const uint8_t dt = k->type->dtype;
    if (!is_num(a->dtype)) return vial_rt_fail(k, "R0103", "%s of what is not a number", name);
    const vial_val_t x = arg ? *a : vial_val_as(a, dt, k->alloc);     // argsort reads a's values as they are
    int64_t ax = axis && axis->dtype == VIAL_DT_INT ? *(const int32_t*)axis->data : cum ? 0 : -1;
    if (ax < 0) ax += x.ndim;
    if (ax < 0 || ax >= x.ndim) return vial_rt_fail(k, "R0103", "axis out of range");
    vial_val_t o; if (!vial_k_make(k, dt, x.ndim, x.dims, &o)) return false;
    const uint32_t n = x.dims[ax];
    size_t outer = 1, inner = 1;
    for (int64_t d = 0; d < ax; ++d) outer *= x.dims[d];
    for (uint8_t d = (uint8_t)(ax + 1); d < x.ndim; ++d) inner *= x.dims[d];
    sort_key_t* keys = cum ? NULL : md_alloc(k->alloc, (n ? n : 1) * sizeof(sort_key_t));
    for (size_t q = 0; q < outer; ++q) {
        for (size_t r = 0; r < inner; ++r) {
            if (cum) {
                double acc = 0.0;
                bool miss = false;
                for (uint32_t i = 0; i < n; ++i) {
                    const size_t at = (q * n + i) * inner + r;
                    miss = miss || vial_val_is_missing(&x, at);
                    if (!miss) acc += num_at(&x, at);
                    switch (dt) {
                    case VIAL_DT_INT:     ((int32_t*)o.data)[at] = (int32_t)acc; break;
                    case VIAL_DT_FLOAT:   ((float*)o.data)[at] = (float)acc; break;
                    case VIAL_DT_FLOAT64: ((double*)o.data)[at] = acc; break;
                    default: return vial_rt_fail(k, "R0103", "cumsum of what is not a number");
                    }
                    if (miss) vial_val_set_missing(&o, at, k->alloc);
                }
                continue;
            }
            for (uint32_t i = 0; i < n; ++i) {
                const size_t at = (q * n + i) * inner + r;
                keys[i] = (sort_key_t){.v = num_at(&x, at), .i = i, .miss = vial_val_is_missing(&x, at)};
                if (keys[i].v != keys[i].v) keys[i].miss = true;
            }
            qsort(keys, n, sizeof(sort_key_t), cmp_sort_key);
            for (uint32_t i = 0; i < n; ++i) {
                const size_t at = (q * n + i) * inner + r;
                if (arg) { ((int32_t*)o.data)[at] = (int32_t)keys[i].i; continue; }
                const size_t from = (q * n + keys[i].i) * inner + r;
                switch (dt) {
                case VIAL_DT_BOOL:    ((uint8_t*)o.data)[at] = ((const uint8_t*)x.data)[from]; break;
                case VIAL_DT_INT:     ((int32_t*)o.data)[at] = ((const int32_t*)x.data)[from]; break;
                case VIAL_DT_FLOAT:   ((float*)o.data)[at] = ((const float*)x.data)[from]; break;
                case VIAL_DT_FLOAT64: ((double*)o.data)[at] = ((const double*)x.data)[from]; break;
                default: return vial_rt_fail(k, "R0103", "sort of what is not a number");
                }
                if (keys[i].miss) vial_val_set_missing(&o, at, k->alloc);
            }
        }
    }
    if (!arg) o.origin = NULL;
    *out = o;
    return true;
}

// ### MORE GEOMETRY ###

// Whether point a is within r of point b, d <= r with d as distance() gives it, bit for bit. A search's own squared
// distance decides where it is clearly on one side, beyond slack of r; between, the exact distance does.
typedef struct within_t {
    uint8_t*            hit;
    float               r;
    float               lo2, hi2;       // (r - slack)^2, -1 when r <= slack; (r + slack)^2
    const float*        p;              // the points of `of`
    const float*        xyz;            // every particle's position
    const md_unitcell_t* cell;
} within_t;

static inline bool within_decide(const within_t* w, float d2, uint32_t i, uint32_t j) {
    if (d2 <= w->lo2) return true;
    if (d2 > w->hi2) return false;
    return pair_entry(w->p + 3 * (size_t)i, w->xyz + 3 * (size_t)j, w->cell) <= w->r;   // near r, or not a number
}

static void within_cb(const uint32_t* i_idx, const uint32_t* j_idx, const float* d2, size_t n, void* user) {
    within_t* w = user;
    for (size_t q = 0; q < n; ++q) {
        const uint32_t j = j_idx[q];
        if (!w->hit[j] && within_decide(w, d2[q], i_idx[q], j)) w->hit[j] = 1;
    }
}

// Every particle against every point of `of`, eight particles at a time, skipping the groups of eight points of `of`
// too far from them: unless `of` is large, cheaper than building a search over every particle each frame. False
// where it does not apply: a triclinic cell.
static bool within_brute(vial_kctx_t* k, const within_t* w, size_t na, size_t np) {
    const md_unitcell_t* cell = w->cell;
    if (md_unitcell_flags(cell) & MD_UNITCELL_TRICLINIC) return false;
    float ext[3];
    md_unitcell_diag_extract_float(ext, cell);
    const bool ortho = (md_unitcell_flags(cell) & MD_UNITCELL_ORTHO) != 0;
    md_256 vext[3], vinv[3];
    for (int c = 0; c < 3; ++c) {
        const float e = ortho ? ext[c] : 0.0f;
        vext[c] = md_mm256_set1_ps(e);
        vinv[c] = md_mm256_set1_ps(e != 0.0f ? 1.0f / e : 0.0f);
    }
    // The particles, one array per axis, padded to eight with the last
    const size_t cap = (na + 7) & ~(size_t)7;
    float* ax = md_alloc(k->alloc, 3 * cap * sizeof(float));
    float* ay = ax + cap;
    float* az = ay + cap;
    for (size_t j = 0; j < cap; ++j) {
        const float* q = w->xyz + 3 * MD_MIN(j, na - 1);
        ax[j] = q[0]; ay[j] = q[1]; az[j] = q[2];
    }
    // `of` in groups of eight points in order, each as one image around its first point: a centre and a radius. A
    // particle further from the centre than r, the radius and the rounding is within r of none of them.
    const size_t nc = (np + 7) / 8;
    float* cen = md_alloc(k->alloc, 4 * nc * sizeof(float));
    for (size_t c = 0; c < nc; ++c) {
        const float* p0 = w->p + 24 * c;
        const size_t cnt = MD_MIN((size_t)8, np - 8 * c);
        float q[8][3], lo[3] = {0, 0, 0}, hi[3] = {0, 0, 0};
        for (size_t i = 0; i < cnt; ++i) {
            for (int d = 0; d < 3; ++d) {
                float v = p0[3 * i + d] - p0[d];
                if (ortho && ext[d] != 0.0f) v -= ext[d] * nearbyintf(v / ext[d]);
                q[i][d] = p0[d] + v;
                lo[d] = i ? MD_MIN(lo[d], q[i][d]) : q[i][d];
                hi[d] = i ? MD_MAX(hi[d], q[i][d]) : q[i][d];
            }
        }
        float r2 = 0.0f;
        for (int d = 0; d < 3; ++d) cen[4 * c + d] = 0.5f * (lo[d] + hi[d]);
        for (size_t i = 0; i < cnt; ++i) {
            float e = 0.0f;
            for (int d = 0; d < 3; ++d) e += (q[i][d] - cen[4 * c + d]) * (q[i][d] - cen[4 * c + d]);
            r2 = MD_MAX(r2, e);
        }
        cen[4 * c + 3] = sqrtf(r2);
    }
    const float margin = sqrtf(w->hi2) - w->r;   // the slack
    const md_256 lo2 = md_mm256_set1_ps(w->lo2), hi2 = md_mm256_set1_ps(w->hi2);
    for (size_t j0 = 0; j0 < na; j0 += 8) {
        const int valid = na - j0 >= 8 ? 0xFF : (1 << (na - j0)) - 1;
        const md_256 x = md_mm256_loadu_ps(ax + j0), y = md_mm256_loadu_ps(ay + j0), z = md_mm256_loadu_ps(az + j0);
        int hit = 0;
        for (size_t c = 0; c < nc && hit != valid; ++c) {
            md_256 dx = md_mm256_sub_ps(x, md_mm256_set1_ps(cen[4 * c + 0]));
            md_256 dy = md_mm256_sub_ps(y, md_mm256_set1_ps(cen[4 * c + 1]));
            md_256 dz = md_mm256_sub_ps(z, md_mm256_set1_ps(cen[4 * c + 2]));
            dx = md_mm256_sub_ps(dx, md_mm256_mul_ps(vext[0], md_mm256_round_ps(md_mm256_mul_ps(dx, vinv[0]))));
            dy = md_mm256_sub_ps(dy, md_mm256_mul_ps(vext[1], md_mm256_round_ps(md_mm256_mul_ps(dy, vinv[1]))));
            dz = md_mm256_sub_ps(dz, md_mm256_mul_ps(vext[2], md_mm256_round_ps(md_mm256_mul_ps(dz, vinv[2]))));
            const md_256 dc2 = md_mm256_add_ps(md_mm256_add_ps(md_mm256_mul_ps(dx, dx), md_mm256_mul_ps(dy, dy)), md_mm256_mul_ps(dz, dz));
            const float reach = w->r + cen[4 * c + 3] + 2.0f * margin;
            // Not a number passes, for the exact distance to decide
            const int near = (md_mm256_movemask_ps(md_mm256_cmpgt_ps(dc2, md_mm256_set1_ps(reach * reach))) ^ 0xFF) & valid & ~hit;
            if (!near) continue;
            for (size_t i = 8 * c; i < MD_MIN(np, 8 * c + 8); ++i) {
                const float* p = w->p + 3 * i;
                dx = md_mm256_sub_ps(x, md_mm256_set1_ps(p[0]));
                dy = md_mm256_sub_ps(y, md_mm256_set1_ps(p[1]));
                dz = md_mm256_sub_ps(z, md_mm256_set1_ps(p[2]));
                dx = md_mm256_sub_ps(dx, md_mm256_mul_ps(vext[0], md_mm256_round_ps(md_mm256_mul_ps(dx, vinv[0]))));
                dy = md_mm256_sub_ps(dy, md_mm256_mul_ps(vext[1], md_mm256_round_ps(md_mm256_mul_ps(dy, vinv[1]))));
                dz = md_mm256_sub_ps(dz, md_mm256_mul_ps(vext[2], md_mm256_round_ps(md_mm256_mul_ps(dz, vinv[2]))));
                const md_256 d2 = md_mm256_add_ps(md_mm256_add_ps(md_mm256_mul_ps(dx, dx), md_mm256_mul_ps(dy, dy)), md_mm256_mul_ps(dz, dz));
                const int in = md_mm256_movemask_ps(md_mm256_cmple_ps(d2, lo2));
                const int out = md_mm256_movemask_ps(md_mm256_cmpgt_ps(d2, hi2));
                hit |= in & near;
                // Near r, or not a number: the exact distance decides
                int unsure = ~(in | out) & near & ~hit;
                while (unsure) {
                    const int lane = md_ctz32((uint32_t)unsure);
                    unsure &= unsure - 1;
                    if (pair_entry(p, w->xyz + 3 * (j0 + lane), cell) <= w->r) hit |= 1 << lane;
                }
            }
        }
        while (hit) {
            const int lane = md_ctz32((uint32_t)hit);
            hit &= hit - 1;
            w->hit[j0 + lane] = 1;
        }
    }
    return true;
}

// The scope's particles within r of any point of `of`, d <= r under the minimum image, d as distance() gives it
static bool k_within(vial_kctx_t* k, const vial_val_t* rv, const vial_val_t* of, vial_val_t* out) {
    const float* xyz = frame_xyz(k);
    if (!xyz) return false;
    if (!rv || !of) return vial_rt_fail(k, "R0103", "within takes r and of=");
    const float r = (float)num_at(rv, 0);
    vial_val_t p;
    if (!points(k, of, &p)) return false;
    const size_t np = vial_val_count(&p) / 3;
    const size_t na = k->in->frame->num_atoms;
    uint8_t* hit = md_alloc(k->alloc, na ? na : 1);
    memset(hit, 0, na);
    if (np && na && r >= 0.0f) {
        const md_unitcell_t cell = frame_cell(k);
        // How far a search's squared distance may be from the exact one's square (see pair_extreme_fast)
        float scale = 0.0f;
        finite_scale(xyz, 3 * na, &scale);
        finite_scale(p.data, 3 * np, &scale);
        float ext[3];
        md_unitcell_diag_extract_float(ext, &cell);
        const float slack = (scale + ext[0] + ext[1] + ext[2]) * 1.0e-5f + 1.0e-4f;
        within_t w = {.hit = hit, .r = r, .lo2 = r > slack ? (r - slack) * (r - slack) : -1.0f, .hi2 = (r + slack) * (r + slack),
                      .p = p.data, .xyz = xyz, .cell = &cell};
        // A few points of `of`: every pair, which costs less than building a search over every particle
        if (k->in->plain || ((np + 7) / 8) * ((na + 7) / 8) > VIAL_WITHIN_BRUTE || !within_brute(k, &w, na, np)) {
            // The search may leave out a pair at exactly r; it is asked past r by the slack, and the exact distance
            // decides there. The structure is built for that same cutoff: built for r, a query past it reaches two
            // cells around, not one.
            const double reach = (double)r + slack;
            md_spatial_acc_t acc = {.alloc = k->alloc};
            k_spatial_init(k, &acc, xyz, na, reach, &cell);
            md_spatial_acc_for_each_external_vs_internal_pair_within_cutoff(&acc, (const float*)p.data, 0, NULL, np, reach, within_cb, &w, 0);
            md_spatial_acc_free(&acc);
        }
    }
    uint32_t n = 0;
    for (size_t i = 0; i < na; ++i) n += hit[i];
    uint32_t* idx = md_alloc(k->alloc, (n ? n : 1) * sizeof(uint32_t));
    uint32_t w = 0;
    for (size_t i = 0; i < na; ++i) if (hit[i]) idx[w++] = (uint32_t)i;
    vial_sets_t* s = vial_sets_one(idx, n, k->alloc);
    s->level = VIAL_LEVEL_PARTICLE;
    *out = vial_val_sets(s);
    return true;
}

// p superposed onto ref, by the rows of p whose particles are in `on` (all rows without it), with equal or mass weights
static bool k_fit(vial_kctx_t* k, const vial_val_t* pv, const vial_val_t* rv, const vial_val_t* on, const vial_val_t* weights, vial_val_t* out) {
    if (!pv || !rv) return vial_rt_fail(k, "R0103", "a missing argument");
    vial_val_t p, r;
    if (!points(k, pv, &p) || !points(k, rv, &r)) return false;
    if (p.ndim != 2 || r.ndim != 2) return vial_rt_fail(k, "R0103", "fit takes one group of points each");
    const uint32_t n = p.dims[0];
    if (r.dims[0] != n) return vial_rt_fail(k, "R0103", "fit pairs %u points with %u", n, r.dims[0]);
    // The rows that fit, and their weights
    uint8_t* use = md_alloc(k->alloc, n ? n : 1);
    double* w = md_alloc(k->alloc, (n ? n : 1) * sizeof(double));
    float* wf = md_alloc(k->alloc, (n ? n : 1) * sizeof(float));
    bool any;
    const uint32_t* pids = p.origin && vial_sets_size(p.origin, 0) == n ? vial_sets_items(p.origin, 0) : NULL;
    if (!k_weights(k, weights, false, "fit", pids, n, wf, &any)) return false;
    for (uint32_t i = 0; i < n; ++i) {
        const uint32_t particle = p.origin ? vial_sets_items(p.origin, 0)[i] : 0;
        use[i] = 1;
        if (on && on->dtype == VIAL_DT_SET) {
            if (!p.origin) return vial_rt_fail(k, "R0103", "fit on= needs points whose particles are known");
            use[i] = 0;
            const uint32_t m = vial_sets_size(on->sets, 0);
            const uint32_t* oi = vial_sets_items(on->sets, 0);
            for (uint32_t q = 0; q < m && !use[i]; ++q) use[i] = oi[q] == particle;
        }
        w[i] = wf[i];
    }
    double cp[3] = {0}, cr[3] = {0}, ws = 0.0;
    for (uint32_t i = 0; i < n; ++i) {
        if (!use[i]) continue;
        for (int c = 0; c < 3; ++c) { cp[c] += w[i] * ((const float*)p.data)[3 * i + c]; cr[c] += w[i] * ((const float*)r.data)[3 * i + c]; }
        ws += w[i];
    }
    if (ws <= 0.0) return vial_rt_fail(k, "R0103", "fit on no particles");
    for (int c = 0; c < 3; ++c) { cp[c] /= ws; cr[c] /= ws; }
    md_float4_t* rel_p = md_alloc(k->alloc, (n ? n : 1) * sizeof(md_float4_t));
    md_float4_t* rel_r = md_alloc(k->alloc, (n ? n : 1) * sizeof(md_float4_t));
    uint32_t m = 0;
    for (uint32_t i = 0; i < n; ++i) {
        if (!use[i]) continue;
        const float* a = (const float*)p.data + 3 * i;
        const float* b = (const float*)r.data + 3 * i;
        rel_p[m] = md_float4_set((float)(a[0] - cp[0]), (float)(a[1] - cp[1]), (float)(a[2] - cp[2]), (float)w[i]);
        rel_r[m] = md_float4_set((float)(b[0] - cr[0]), (float)(b[1] - cr[1]), (float)(b[2] - cr[2]), (float)w[i]);
        m++;
    }
    const md_float3x3_t R = md_geom_optimal_rotation_rel(rel_r, rel_p, m);
    vial_val_t o; if (!vial_k_make(k, VIAL_DT_FLOAT, 2, p.dims, &o)) return false;
    for (uint32_t i = 0; i < n; ++i) {
        const float* a = (const float*)p.data + 3 * i;
        const md_float3_t v = md_float3x3_mul_float3(R, (md_float3_t){{(float)(a[0] - cp[0]), (float)(a[1] - cp[1]), (float)(a[2] - cp[2])}});
        float* d = (float*)o.data + 3 * i;
        d[0] = (float)(v.x + cr[0]); d[1] = (float)(v.y + cr[1]); d[2] = (float)(v.z + cr[2]);
    }
    o.origin = p.origin;
    *out = o;
    return true;
}

// ### MORE ARRAYS ###

static bool k_component(vial_kctx_t* k, const vial_val_t* a, int c, vial_val_t* out) {
    if (!a) return vial_rt_fail(k, "R0103", "a missing argument");
    vial_val_t p;
    if (!points(k, a, &p)) return false;
    const size_t g = vial_val_count(&p) / 3;
    vial_val_t o; if (!vial_k_make(k, VIAL_DT_FLOAT, p.ndim - 1, p.dims, &o)) return false;
    for (size_t i = 0; i < g; ++i) {
        ((float*)o.data)[i] = ((const float*)p.data)[3 * i + c];
        if (vial_val_is_missing(&p, 3 * i + c)) vial_val_set_missing(&o, i, k->alloc);
    }
    o.origin = p.origin;
    *out = o;
    return true;
}

static bool k_transpose(vial_kctx_t* k, const vial_val_t* a, vial_val_t* out) {
    if (!a) return vial_rt_fail(k, "R0103", "a missing argument");
    if (a->ndim < 2) { *out = *a; return true; }
    uint32_t dims[VIAL_MAX_DIMS];
    for (uint8_t d = 0; d < a->ndim; ++d) dims[d] = a->dims[a->ndim - 1 - d];
    vial_val_t o; if (!vial_k_make(k, a->dtype, a->ndim, dims, &o)) return false;
    const size_t n = vial_val_count(a), es = vial_dtype_size(a->dtype);
    size_t st[VIAL_MAX_DIMS];
    {
        size_t s = 1;
        for (int d = a->ndim - 1; d >= 0; --d) { st[d] = s; s *= a->dims[d]; }
    }
    // Sets have no data of fixed size: they are picked in the new order, as lists of their own
    uint32_t* pos = a->dtype == VIAL_DT_SET ? md_alloc(k->alloc, (n ? n : 1) * sizeof(uint32_t)) : NULL;
    for (size_t i = 0; i < n; ++i) {
        // Output index i over reversed dims: its source offset
        size_t rem = i, off = 0;
        for (int d = a->ndim - 1; d >= 0; --d) {
            const uint32_t x = (uint32_t)(rem % dims[d]);
            rem /= dims[d];
            off += x * st[a->ndim - 1 - d];
        }
        if (pos) pos[i] = (uint32_t)off;
        else memcpy((uint8_t*)o.data + i * es, (const uint8_t*)a->data + off * es, es);
        if (vial_val_is_missing(a, off)) vial_val_set_missing(&o, i, k->alloc);
    }
    if (pos) {
        if (!a->sets) return vial_rt_fail(k, "R0103", "an array of sets without its sets");
        o.sets = vial_sets_pick(a->sets, pos, (uint32_t)n, k->alloc);
    }
    *out = o;
    return true;
}

static bool k_reshape(vial_kctx_t* k, const vial_val_t* a, vial_val_t* out) {
    if (!a) return vial_rt_fail(k, "R0103", "a missing argument");
    // The shape is the result type's; one extent may be known only now, as the rest's remainder
    const vial_type_t* t = k->type;
    vial_val_t o = *a;
    o.ndim = t->ndim;
    size_t known = 1;
    int open = -1;
    for (uint8_t d = 0; d < t->ndim; ++d) {
        if (t->dims[d].kind == VIAL_EXT_STATIC) { o.dims[d] = t->dims[d].n; known *= t->dims[d].n; }
        else if (open < 0) open = d;
        else return vial_rt_fail(k, "R0103", "a shape with two extents not known");
    }
    const size_t n = vial_val_count(a);
    if (open >= 0) { if (!known || n % known) return vial_rt_fail(k, "R0103", "%zu values do not reshape", n); o.dims[open] = (uint32_t)(n / known); }
    else if (known != n) return vial_rt_fail(k, "R0103", "%zu values do not reshape to %zu", n, known);
    o.origin = NULL;
    *out = o;
    return true;
}

static bool k_linspace(vial_kctx_t* k, const vial_val_t* lo, const vial_val_t* hi, const vial_val_t* nv, vial_val_t* out) {
    if (!lo || !hi || !nv) return vial_rt_fail(k, "R0103", "a missing argument");
    const double a = num_at(lo, 0), b = num_at(hi, 0);
    const double nd = num_at(nv, 0);
    if (!(nd >= 0.0) || !vial_k_room(k, nd > 1e18 ? SIZE_MAX : (size_t)nd)) return nd >= 0.0 ? false : vial_rt_fail(k, "R0103", "linspace of a negative count");
    const int64_t n = (int64_t)nd;
    const uint32_t cnt = (uint32_t)n;
    vial_val_t o; if (!vial_k_make(k, VIAL_DT_FLOAT, 1, &cnt, &o)) return false;
    // NumPy's: start + i * step, and the last exactly hi
    const double step = cnt > 1 ? (b - a) / (double)(cnt - 1) : 0.0;
    for (uint32_t i = 0; i < cnt; ++i) ((float*)o.data)[i] = (float)(a + (double)i * step);
    if (cnt > 1) ((float*)o.data)[cnt - 1] = (float)b;
    *out = o;
    return true;
}

static bool k_arange(vial_kctx_t* k, const vial_val_t* lo, const vial_val_t* hi, const vial_val_t* sv, vial_val_t* out) {
    if (!lo || !hi) return vial_rt_fail(k, "R0103", "a missing argument");
    const double a = num_at(lo, 0), b = num_at(hi, 0), s = sv ? num_at(sv, 0) : 1.0;
    if (s == 0.0) return vial_rt_fail(k, "R0103", "arange's step is 0");
    double c = ceil((b - a) / s);
    if (!(c >= 0)) c = 0;
    if (!vial_k_room(k, c > 1e18 ? SIZE_MAX : (size_t)c)) return false;
    const uint32_t cnt = (uint32_t)c;
    vial_val_t o; if (!vial_k_make(k, k->type->dtype, 1, &cnt, &o)) return false;
    for (uint32_t i = 0; i < cnt; ++i) {
        const double v = a + (double)i * s;
        if (o.dtype == VIAL_DT_INT) ((int32_t*)o.data)[i] = (int32_t)v; else ((float*)o.data)[i] = (float)v;
    }
    *out = o;
    return true;
}

static bool k_eye(vial_kctx_t* k, const vial_val_t* nv, vial_val_t* out) {
    if (!nv) return vial_rt_fail(k, "R0103", "a missing argument");
    const double nd = num_at(nv, 0);
    if (!(nd >= 0.0) || nd > 65536.0) return vial_rt_fail(k, "R0105", "eye of %g", nd);
    const uint32_t n = (uint32_t)nd;
    vial_val_t o; if (!vial_k_make_zero(k, VIAL_DT_FLOAT, 2, (uint32_t[]){n, n}, &o)) return false;
    for (uint32_t i = 0; i < n; ++i) ((float*)o.data)[i * n + i] = 1.0f;
    *out = o;
    return true;
}

// Each particle of the groups gets its group's value; the result runs over the groups' particles, merged and ascending
static bool k_spread(vial_kctx_t* k, const vial_val_t* values, const vial_val_t* groups, const vial_val_t* combine, vial_val_t* out) {
    if (!values) return vial_rt_fail(k, "R0103", "a missing argument");
    if (!groups || groups->dtype != VIAL_DT_SET || groups->ndim != 1) return vial_rt_fail(k, "R0103", "spread takes groups");
    const uint32_t g = groups->dims[0];
    if (!values->ndim || values->dims[0] != g) return vial_rt_fail(k, "R0103", "spread gives each of %u groups one value", g);
    const vial_sets_t* merged = vial_sets_merge(groups->sets, k->alloc);
    const uint32_t n = vial_sets_size(merged, 0);
    const uint32_t* mi = vial_sets_items(merged, 0);
    const uint8_t dt = k->type->dtype;
    const vial_val_t v = vial_val_as(values, dt == VIAL_DT_BOOL ? VIAL_DT_BOOL : VIAL_DT_FLOAT64, k->alloc);
    size_t inner = 1;
    for (uint8_t d = 1; d < values->ndim; ++d) inner *= values->dims[d];
    uint32_t dims[VIAL_MAX_DIMS];
    memcpy(dims, values->dims, values->ndim * sizeof(uint32_t));
    dims[0] = n;
    double* acc = md_alloc(k->alloc, MD_MAX((size_t)n * inner, (size_t)1) * sizeof(double));
    uint32_t* cnt = md_alloc(k->alloc, (n ? n : 1) * sizeof(uint32_t));
    memset(acc, 0, (size_t)n * inner * sizeof(double));
    memset(cnt, 0, n * sizeof(uint32_t));
    const bool mean = str_is(combine, "mean"), mx = str_is(combine, "max");
    for (uint32_t q = 0; q < g; ++q) {
        const uint32_t sz = vial_sets_size(groups->sets, q);
        const uint32_t* gi = vial_sets_items(groups->sets, q);
        for (uint32_t a = 0; a < sz; ++a) {
            // The particle's place among the merged ones
            uint32_t lo = 0, hi = n;
            while (lo < hi) { const uint32_t mid = (lo + hi) / 2; if (mi[mid] < gi[a]) lo = mid + 1; else hi = mid; }
            for (size_t r = 0; r < inner; ++r) {
                const double x = v.dtype == VIAL_DT_BOOL ? ((const uint8_t*)v.data)[q * inner + r] : ((const double*)v.data)[q * inner + r];
                double* dst = &acc[(size_t)lo * inner + r];
                if (!cnt[lo]) *dst = x;
                else if (mean) *dst += x;
                else if (mx) *dst = x > *dst ? x : *dst;
            }
            cnt[lo] += 1;
        }
    }
    vial_val_t o; if (!vial_k_make(k, dt, values->ndim, dims, &o)) return false;
    for (uint32_t p = 0; p < n; ++p) {
        for (size_t r = 0; r < inner; ++r) {
            double x = acc[(size_t)p * inner + r];
            if (mean && cnt[p]) x /= cnt[p];
            switch (dt) {
            case VIAL_DT_BOOL:    ((uint8_t*)o.data)[p * inner + r] = x != 0.0; break;
            case VIAL_DT_INT:     ((int32_t*)o.data)[p * inner + r] = (int32_t)x; break;
            case VIAL_DT_FLOAT:   ((float*)o.data)[p * inner + r] = (float)x; break;
            case VIAL_DT_FLOAT64: ((double*)o.data)[p * inner + r] = x; break;
            }
        }
    }
    o.origin = merged;
    *out = o;
    return true;
}

// ### MAPPING ###
// Built-ins whose kernels take one call's arguments are mapped here over the dimensions their kinds leave, as a def
// with kinds is: closest_pair, farthest_pair and fit.

static uint8_t core_rank(uint8_t kind, const vial_val_t* v) {
    switch (kind) {
    case VX_KIND_POINT:  return v->dtype == VIAL_DT_SET ? 0 : 1;
    case VX_KIND_POINTS: return v->dtype == VIAL_DT_SET ? 0 : (v->ndim >= 2 ? 2 : 1);
    case VX_KIND_SET: case VX_KIND_FLOAT: case VX_KIND_INT: case VX_KIND_BOOL: return 0;
    default:             return v->ndim;
    }
}

typedef bool (*core_fn)(vial_kctx_t* k, const vial_val_t* const* a, vial_val_t* out);

static bool distinct_of(const vial_val_t* d) { return d && d->dtype == VIAL_DT_BOOL && d->data && *(const uint8_t*)d->data; }
static bool core_pair_c(vial_kctx_t* k, const vial_val_t* const* a, vial_val_t* out) {
    return k_pair_x(k, a[0], a[1], true, distinct_of(a[2]), k->map_index, out);
}
static bool core_pair_f(vial_kctx_t* k, const vial_val_t* const* a, vial_val_t* out) {
    return k_pair_x(k, a[0], a[1], false, distinct_of(a[2]), k->map_index, out);
}
static bool core_fit(vial_kctx_t* k, const vial_val_t* const* a, vial_val_t* out) { return k_fit(k, a[0], a[1], a[2], a[3], out); }

static vial_val_t elem_of(vial_kctx_t* k, const vial_val_t* a, uint8_t lead, size_t i) {
    vial_val_t e = *a;
    e.drawn = NULL;
    e.ndim = a->ndim - lead;
    memmove(e.dims, a->dims + lead, e.ndim * sizeof(uint32_t));
    size_t inner = 1;
    for (uint8_t q = 0; q < e.ndim; ++q) inner *= e.dims[q];
    if (a->dtype == VIAL_DT_SET) {
        uint32_t pos = (uint32_t)i;
        vial_sets_t* s = vial_sets_pick(a->sets, &pos, 1, k->alloc);
        s->single = true;
        e.sets = s;
    } else if (a->data) {
        e.data = (uint8_t*)a->data + i * inner * vial_dtype_size(a->dtype);
        e.missing = NULL;
        for (size_t q = 0; q < inner; ++q) if (vial_val_is_missing(a, i * inner + q)) vial_val_set_missing(&e, q, k->alloc);
    }
    return e;
}

static bool mapped(vial_kctx_t* k, const vial_val_t* const* args, const uint8_t* kinds, uint32_t n, core_fn fn, vial_val_t* out) {
    uint8_t lead[8], lnd = 0;
    for (uint32_t i = 0; i < n; ++i) {
        lead[i] = args[i] ? (uint8_t)(args[i]->ndim - core_rank(kinds[i], args[i])) : 0;
        if (args[i] && args[i]->dtype == VIAL_DT_SET && args[i]->ndim == 0) lead[i] = 0;
        if (lead[i] > lnd) lnd = lead[i];
    }
    if (!lnd) return fn(k, args, out);
    uint32_t ldims[VIAL_MAX_DIMS];
    for (uint8_t d = 0; d < lnd; ++d) ldims[d] = 1;
    for (uint32_t i = 0; i < n; ++i) {
        for (uint8_t d = 0; d < lead[i]; ++d) {
            uint32_t* o = &ldims[lnd - lead[i] + d];
            const uint32_t e = args[i]->dims[d];
            if (*o == 1) *o = e;
            else if (e != 1 && e != *o) return vial_rt_fail(k, "R0103", "mapped extents %u and %u do not broadcast", *o, e);
        }
    }
    size_t count = 1;
    for (uint8_t d = 0; d < lnd; ++d) count *= ldims[d];
    if (!count && k->type && vial_dtype_size(k->type->dtype)) {
        // No call: the type's dtype, and its shape past the mapped dimensions where it is static
        uint32_t dims[VIAL_MAX_DIMS];
        memcpy(dims, ldims, lnd * sizeof(uint32_t));
        uint8_t nd = lnd;
        for (uint8_t q = lnd; q < k->type->ndim && nd < VIAL_MAX_DIMS; ++q) dims[nd++] = k->type->dims[q].kind == VIAL_EXT_STATIC ? k->type->dims[q].n : 0;
        return vial_k_make(k, k->type->dtype, nd, dims, out);
    }
    vial_val_t* res = md_alloc(k->alloc, (count ? count : 1) * sizeof(vial_val_t));
    for (size_t c = 0; c < count; ++c) {
        uint32_t idx[VIAL_MAX_DIMS];
        size_t rem = c;
        for (int d = lnd - 1; d >= 0; --d) { idx[d] = (uint32_t)(rem % ldims[d]); rem /= ldims[d]; }
        vial_val_t el[8];
        const vial_val_t* ep[8];
        for (uint32_t i = 0; i < n; ++i) {
            if (!args[i] || !lead[i]) { ep[i] = args[i]; continue; }
            size_t lin = 0;
            for (uint8_t d = 0; d < lead[i]; ++d) {
                const uint32_t e = args[i]->dims[d];
                lin = lin * e + (e == 1 ? 0 : idx[lnd - lead[i] + d]);
            }
            el[i] = elem_of(k, args[i], lead[i], lin);
            ep[i] = &el[i];
        }
        k->map_index = lnd == 1 ? (int64_t)c : -1;
        const bool ok = fn(k, ep, &res[c]);
        k->map_index = -1;
        if (!ok) return false;
    }
    // Stacked: a tuple's elements each stacked, or the values themselves
    if (res[0].dtype == VIAL_DT_TUPLE) {
        const uint32_t ne = res[0].num_elems;
        vial_val_t* el = md_alloc(k->alloc, ne * sizeof(vial_val_t));
        for (uint32_t e = 0; e < ne; ++e) {
            const vial_val_t* f = &res[0].elems[e];
            uint32_t dims[VIAL_MAX_DIMS];
            memcpy(dims, ldims, lnd * sizeof(uint32_t));
            memcpy(dims + lnd, f->dims, f->ndim * sizeof(uint32_t));
            if (!vial_k_make(k, f->dtype, lnd + f->ndim, dims, &el[e])) return false;
            const size_t inner = vial_val_count(f), es = vial_dtype_size(f->dtype);
            for (size_t c = 0; c < count; ++c) {
                memcpy((uint8_t*)el[e].data + c * inner * es, res[c].elems[e].data, inner * es);
                for (size_t q = 0; q < inner; ++q) if (vial_val_is_missing(&res[c].elems[e], q)) vial_val_set_missing(&el[e], c * inner + q, k->alloc);
            }
        }
        *out = (vial_val_t){.dtype = VIAL_DT_TUPLE, .elems = el, .num_elems = ne};
        return true;
    }
    const vial_val_t* f = &res[0];
    uint32_t dims[VIAL_MAX_DIMS];
    memcpy(dims, ldims, lnd * sizeof(uint32_t));
    memcpy(dims + lnd, f->dims, f->ndim * sizeof(uint32_t));
    vial_val_t o; if (!vial_k_make(k, f->dtype, lnd + f->ndim, dims, &o)) return false;
    const size_t inner = vial_val_count(f), es = vial_dtype_size(f->dtype);
    for (size_t c = 0; c < count; ++c) {
        if (vial_val_count(&res[c]) != inner) return vial_rt_fail(k, "R0103", "mapped calls give values of different shapes");
        memcpy((uint8_t*)o.data + c * inner * es, res[c].data, inner * es);
        for (size_t q = 0; q < inner; ++q) if (vial_val_is_missing(&res[c], q)) vial_val_set_missing(&o, c * inner + q, k->alloc);
    }
    *out = o;
    return true;
}

// ### DRAWING ###
// A primitive per element of its broadcast arguments: points map by their last dimension, lengths and a numeric label
// as floats, a set for highlight. A primitive with a missing or empty input draws nothing there.

typedef struct prim_core_t {
    vial_prim_kind_t kind;
    const char*      name;
    md_unit_t        label_unit;
    bool             text_label;    // the label is one string for every element
    const vial_val_t* label;
} prim_core_t;

// A point: a coordinate, or the centre of a set's particles at the frame, as a point of one particle is its position
static bool point_of(vial_kctx_t* k, const vial_val_t* v, float out[3]) {
    if (!v || v->dtype == VIAL_DT_NONE) return false;
    if (v->dtype == VIAL_DT_SET) {
        vial_val_t p;
        if (!vial_k_positions(k, v, &p)) return false;
        const size_t n = vial_val_count(&p) / 3;
        if (!n || !p.data) return false;
        double c[3] = {0, 0, 0};
        const float* x = p.data;
        for (size_t i = 0; i < n; ++i) for (int q = 0; q < 3; ++q) c[q] += x[i * 3 + q];
        for (int q = 0; q < 3; ++q) out[q] = (float)(c[q] / (double)n);
        return true;
    }
    if (!v->data || vial_val_count(v) < 3) return false;
    for (int q = 0; q < 3; ++q) {
        if (vial_val_is_missing(v, (size_t)q)) return false;
        out[q] = (float)num_at(v, (size_t)q);
        if (!isfinite(out[q])) return false;
    }
    return true;
}

static bool scalar_of(const vial_val_t* v, double* out) {
    if (!v || !v->data || !is_num(v->dtype) || vial_val_is_missing(v, 0)) return false;
    *out = num_at(v, 0);
    return isfinite(*out);
}

// b moved to its image nearest a, as displacement() has it, so no segment spans the box
static void nearest_image(vial_kctx_t* k, const float a[3], float b[3]) {
    if (!k->in->frame) return;
    md_float3_t d = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
    md_geom_min_image(d.elem, 0, 1, &k->in->frame->cell);
    b[0] = a[0] + d.x; b[1] = a[1] + d.y; b[2] = a[2] + d.z;
}

static void label_text(vial_kctx_t* k, vial_prim_t* p, const prim_core_t* c, const vial_val_t* lab) {
    if (c->text_label) {
        p->labelled = true;
        p->value = NAN;
        p->unit = md_unit_none();
        p->text = lab->data ? *(const md_str_t*)lab->data : (md_str_t){0};
        return;
    }
    double x;
    if (!scalar_of(lab, &x)) return;
    p->labelled = true;
    p->value = x;
    p->unit = c->label_unit;
    char buf[96];
    int len = snprintf(buf, sizeof(buf), lab->dtype == VIAL_DT_INT || lab->dtype == VIAL_DT_BOOL ? "%.0f" : "%.2f", x);
    if (!md_unit_is_none(p->unit) && len > 0 && len < (int)sizeof(buf) - 2) {
        buf[len++] = ' ';
        len += (int)md_unit_print(buf + len, sizeof(buf) - (size_t)len, p->unit);
    }
    p->text = md_alloc_str(k->alloc, (md_str_t){buf, (size_t)MD_MIN(len, (int)sizeof(buf) - 1)});
}

static bool core_prim(vial_kctx_t* k, const vial_val_t* const* a, vial_val_t* out) {
    const prim_core_t* c = k->core;
    vial_prim_t p = {.kind = (uint8_t)c->kind, .value = NAN};
    bool ok = true;
    double r = 0.0;
    switch (c->kind) {
    case VIAL_PRIM_MARKER:
        ok = point_of(k, a[0], p.p[0]);
        break;
    case VIAL_PRIM_LINE:
        ok = point_of(k, a[0], p.p[0]) && point_of(k, a[1], p.p[1]);
        if (ok) nearest_image(k, p.p[0], p.p[1]);
        if (ok && a[2]) label_text(k, &p, c, a[2]);
        break;
    case VIAL_PRIM_ARROW:
        ok = point_of(k, a[0], p.p[0]);
        if (ok && a[1]) {
            ok = point_of(k, a[1], p.p[1]);
            if (ok) nearest_image(k, p.p[0], p.p[1]);
        } else if (ok) {
            // From a along direction= for length=
            float d[3];
            ok = point_of(k, a[2], d) && scalar_of(a[3], &r);
            const double n = ok ? sqrt((double)d[0] * d[0] + (double)d[1] * d[1] + (double)d[2] * d[2]) : 0.0;
            ok = ok && n > 0.0;
            for (int q = 0; ok && q < 3; ++q) p.p[1][q] = (float)(p.p[0][q] + d[q] / n * r);
        }
        break;
    case VIAL_PRIM_SPHERE:
        ok = point_of(k, a[0], p.p[0]) && scalar_of(a[1], &r) && r >= 0.0;
        p.r = (float)r;
        break;
    case VIAL_PRIM_ARC:
        ok = point_of(k, a[0], p.p[0]) && point_of(k, a[1], p.p[1]) && point_of(k, a[2], p.p[2]);
        if (ok) { nearest_image(k, p.p[0], p.p[1]); nearest_image(k, p.p[0], p.p[2]); }
        if (ok && a[3]) label_text(k, &p, c, a[3]);
        break;
    case VIAL_PRIM_DISK: {
        float nv[3];
        ok = point_of(k, a[0], p.p[0]) && point_of(k, a[1], nv) && scalar_of(a[2], &r) && r >= 0.0;
        const double n = ok ? sqrt((double)nv[0] * nv[0] + (double)nv[1] * nv[1] + (double)nv[2] * nv[2]) : 0.0;
        ok = ok && n > 0.0;
        for (int q = 0; ok && q < 3; ++q) p.p[1][q] = (float)(nv[q] / n);
        p.r = (float)r;
        break;
    }
    case VIAL_PRIM_LABEL:
        ok = point_of(k, a[0], p.p[0]) && a[1];
        if (ok) label_text(k, &p, c, a[1]);
        ok = ok && p.labelled;
        break;
    case VIAL_PRIM_HIGHLIGHT:
        ok = a[0] && a[0]->dtype == VIAL_DT_SET && a[0]->sets;
        if (ok) {
            p.num_atoms = vial_sets_size(a[0]->sets, 0);
            p.atoms = vial_sets_items(a[0]->sets, 0);
        }
        break;
    }
    *out = vial_val_make_uninit(VIAL_DT_DRAWING, 0, NULL, k->alloc);
    *(const vial_drawing_t**)out->data = vial_drawing_make(&p, ok ? 1 : 0, k->alloc);
    return true;
}

static bool k_primitive(vial_kctx_t* k, const char* name, const bargs_t* ba, vial_val_t* out) {
    static const struct { const char* name; vial_prim_kind_t kind; const char* params[4]; uint8_t kinds[4]; uint32_t np; int label; } tab[] = {
        {"marker",    VIAL_PRIM_MARKER,    {"p"},                            {VX_KIND_POINT}, 1, -1},
        {"line",      VIAL_PRIM_LINE,      {"a", "b", "text"},              {VX_KIND_POINT, VX_KIND_POINT, VX_KIND_FLOAT}, 3, 2},
        {"arrow",     VIAL_PRIM_ARROW,     {"a", "b", "direction", "length"}, {VX_KIND_POINT, VX_KIND_POINT, VX_KIND_POINT, VX_KIND_FLOAT}, 4, -1},
        {"sphere",    VIAL_PRIM_SPHERE,    {"c", "r"},                       {VX_KIND_POINT, VX_KIND_FLOAT}, 2, -1},
        {"arc",       VIAL_PRIM_ARC,       {"c", "a", "b", "text"},         {VX_KIND_POINT, VX_KIND_POINT, VX_KIND_POINT, VX_KIND_FLOAT}, 4, 3},
        {"disk",      VIAL_PRIM_DISK,      {"c", "n", "r"},                  {VX_KIND_POINT, VX_KIND_POINT, VX_KIND_FLOAT}, 3, -1},
        {"text",      VIAL_PRIM_LABEL,     {"p", "x"},                       {VX_KIND_POINT, VX_KIND_FLOAT}, 2, 1},
        {"highlight", VIAL_PRIM_HIGHLIGHT, {"s"},                            {VX_KIND_SET}, 1, -1},
    };
    for (size_t t = 0; t < MD_COUNTOF(tab); ++t) {
        if (strcmp(name, tab[t].name)) continue;
        const vial_val_t* a[4] = {0};
        uint8_t kinds[4];
        for (uint32_t i = 0; i < tab[t].np; ++i) {
            a[i] = arg(ba, tab[t].params[i], i);
            if (a[i] && a[i]->dtype == VIAL_DT_NONE) a[i] = NULL;
            kinds[i] = tab[t].kinds[i];
        }
        prim_core_t c = {.kind = tab[t].kind, .name = name, .label_unit = md_unit_none()};
        if (tab[t].label >= 0 && a[tab[t].label]) {
            const vial_val_t* lab = a[tab[t].label];
            c.label = lab;
            if (lab->dtype == VIAL_DT_STR) {
                // One string labels every element
                c.text_label = true;
                kinds[tab[t].label] = VX_KIND_WHOLE;
            } else {
                const vial_type_t* lt = arg_type(k, ba, lab);
                if (lt && lt->unit_kind == VIAL_UNIT_KNOWN) c.label_unit = lt->unit;
            }
        }
        const void* prev = k->core;
        k->core = &c;
        const bool ok = mapped(k, a, kinds, tab[t].np, core_prim, out);
        k->core = prev;
        return ok;
    }
    return vial_rt_fail(k, "R0103", "an unknown primitive %s", name);
}

// What a built-in draws of its own, as the reference's Drawing section has it: angle its two arms and an arc at the
// vertex labelled with the angle, dihedral the two planes, the arc between them about the axis and a label on it, within a sphere around
// each point and the particles in them. Computed only while drawing, after the built-in's value, which labels it.
static void near3(const md_unitcell_t* cell, const float a[3], const float b[3], float out[3]) {
    md_float3_t d = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
    md_geom_min_image(d.elem, 0, 1, cell);
    out[0] = a[0] + d.x; out[1] = a[1] + d.y; out[2] = a[2] + d.z;
}

// The arms, from b to the nearest images of a and c, and the arc at b between them: the arc alone is a third of the
// shorter arm in viamd, a speck where the vertex is bonded to a hydrogen
static bool core_angle_draw(vial_kctx_t* k, const vial_val_t* const* a, vial_val_t* out) {
    const prim_core_t* c = k->core;
    float p[3][3];
    bool ok = true;
    for (int i = 0; i < 3 && ok; ++i) ok = point_of(k, a[i], p[i]);
    vial_prim_t pr[3];
    uint32_t n = 0;
    if (ok) {
        const md_unitcell_t cell = frame_cell(k);
        float A[3], C[3];
        near3(&cell, p[1], p[0], A);
        near3(&cell, p[1], p[2], C);
        for (int arm = 0; arm < 2; ++arm) {
            pr[n] = (vial_prim_t){.kind = VIAL_PRIM_LINE, .value = NAN};
            for (int q = 0; q < 3; ++q) { pr[n].p[0][q] = p[1][q]; pr[n].p[1][q] = arm ? C[q] : A[q]; }
            ++n;
        }
        pr[n] = (vial_prim_t){.kind = VIAL_PRIM_ARC, .value = NAN};
        for (int q = 0; q < 3; ++q) { pr[n].p[0][q] = p[1][q]; pr[n].p[1][q] = A[q]; pr[n].p[2][q] = C[q]; }
        if (a[3]) label_text(k, &pr[n], c, a[3]);
        ++n;
    }
    *out = vial_val_make_uninit(VIAL_DT_DRAWING, 0, NULL, k->alloc);
    *(const vial_drawing_t**)out->data = vial_drawing_make(pr, n, k->alloc);
    return true;
}

static bool core_dihedral_draw(vial_kctx_t* k, const vial_val_t* const* a, vial_val_t* out) {
    const prim_core_t* c = k->core;
    float p[4][3];
    bool ok = true;
    for (int i = 0; i < 4 && ok; ++i) ok = point_of(k, a[i], p[i]);
    vial_prim_t pr[4];
    uint32_t n = 0;
    if (ok) {
        const md_unitcell_t cell = frame_cell(k);
        float A[3], C[3], D[3];
        near3(&cell, p[1], p[0], A);
        near3(&cell, p[1], p[2], C);
        near3(&cell, C, p[3], D);
        const float* B = p[1];
        const float u[3] = {A[0] - B[0], A[1] - B[1], A[2] - B[2]};
        const float w[3] = {C[0] - B[0], C[1] - B[1], C[2] - B[2]};
        const float x[3] = {D[0] - C[0], D[1] - C[1], D[2] - C[2]};
        // The planes (a, b, c) and (b, c, d), each a disk through its end of the axis, as wide as the axis is long
        float n1[3] = {u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]};
        float n2[3] = {w[1] * x[2] - w[2] * x[1], w[2] * x[0] - w[0] * x[2], w[0] * x[1] - w[1] * x[0]};
        const float l1 = sqrtf(n1[0] * n1[0] + n1[1] * n1[1] + n1[2] * n1[2]), l2 = sqrtf(n2[0] * n2[0] + n2[1] * n2[1] + n2[2] * n2[2]);
        const float axis = sqrtf(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
        if (l1 > 0.0f && l2 > 0.0f && axis > 0.0f) {
            pr[n] = (vial_prim_t){.kind = VIAL_PRIM_DISK, .r = axis, .value = NAN};
            for (int q = 0; q < 3; ++q) { pr[n].p[0][q] = B[q]; pr[n].p[1][q] = n1[q] / l1; }
            ++n;
            pr[n] = (vial_prim_t){.kind = VIAL_PRIM_DISK, .r = axis, .value = NAN};
            for (int q = 0; q < 3; ++q) { pr[n].p[0][q] = C[q]; pr[n].p[1][q] = n2[q] / l2; }
            ++n;
            // The arc of the angle between the planes: about the axis at its middle, from a's arm to d's, each with
            // its part along the axis taken out
            const float m[3] = {0.5f * (B[0] + C[0]), 0.5f * (B[1] + C[1]), 0.5f * (B[2] + C[2])};
            const float e[3] = {w[0] / axis, w[1] / axis, w[2] / axis};
            const float du = u[0] * e[0] + u[1] * e[1] + u[2] * e[2], dx = x[0] * e[0] + x[1] * e[1] + x[2] * e[2];
            pr[n] = (vial_prim_t){.kind = VIAL_PRIM_ARC, .value = NAN};
            for (int q = 0; q < 3; ++q) {
                pr[n].p[0][q] = m[q];
                pr[n].p[1][q] = m[q] + u[q] - du * e[q];
                pr[n].p[2][q] = m[q] + x[q] - dx * e[q];
            }
            ++n;
        }
        if (a[4]) {
            pr[n] = (vial_prim_t){.kind = VIAL_PRIM_LABEL, .value = NAN};
            for (int q = 0; q < 3; ++q) pr[n].p[0][q] = 0.5f * (B[q] + C[q]);
            label_text(k, &pr[n], c, a[4]);
            if (pr[n].labelled) ++n;
        }
    }
    *out = vial_val_make_uninit(VIAL_DT_DRAWING, 0, NULL, k->alloc);
    *(const vial_drawing_t**)out->data = vial_drawing_make(pr, n, k->alloc);
    return true;
}

bool vial_k_builtin_draw(vial_kctx_t* k, const char* name, const vial_val_t* const* args, const md_str_t* names, uint32_t n,
                         const vial_val_t* result, vial_val_t* out) {
    bargs_t ba = {.v = args, .names = names, .n = n};
    const bool is_angle = !strcmp(name, "angle"), is_dihedral = !strcmp(name, "dihedral");
    prim_core_t c = {.label_unit = k->type && k->type->unit_kind == VIAL_UNIT_KNOWN ? k->type->unit : md_unit_none()};
    const void* prev = k->core;
    bool ok = false;
    if ((is_angle || is_dihedral) && result && result->data) {
        const int np = is_angle ? 3 : 4;
        const char* pn[4] = {"a", "b", "c", "d"};
        const vial_val_t* a[5] = {0};
        const vial_val_t* stacked = arg(&ba, "points", 0);
        if (stacked) {
            // One argument, the points stacked along the last dimension but one (angle(r[[2, 8, 9]]), angle(rs.particle[[1, 0, 2]])):
            // the i-th point of every row as an array of its own, so the arcs are drawn as for angle(a, b, c)
            vial_val_t p;
            if (!points(k, stacked, &p) || p.ndim < 2 || p.dims[p.ndim - 1] != 3 || p.dims[p.ndim - 2] != (uint32_t)np) return false;
            const size_t rows = vial_val_count(&p) / (3 * (size_t)np);
            uint32_t dims[VIAL_MAX_DIMS];
            const uint8_t nd = (uint8_t)(p.ndim - 1);
            memcpy(dims, p.dims, (p.ndim - 2) * sizeof(uint32_t));
            dims[nd - 1] = 3;
            for (int i = 0; i < np; ++i) {
                vial_val_t* pi = md_alloc(k->alloc, sizeof(vial_val_t));
                if (!vial_k_make(k, VIAL_DT_FLOAT, nd, dims, pi)) return false;
                for (size_t r = 0; r < rows; ++r) {
                    const size_t from = (r * np + (size_t)i) * 3;
                    md_memcpy((float*)pi->data + 3 * r, (const float*)p.data + from, 3 * sizeof(float));
                    for (int d = 0; d < 3; ++d) if (vial_val_is_missing(&p, from + d)) vial_val_set_missing(pi, 3 * r + d, k->alloc);
                }
                a[i] = pi;
            }
        } else {
            for (int i = 0; i < np; ++i) if (!(a[i] = arg(&ba, pn[i], (uint32_t)i))) return false;
        }
        const uint8_t kinds[5] = {VX_KIND_POINT, VX_KIND_POINT, VX_KIND_POINT, VX_KIND_POINT, VX_KIND_FLOAT};
        k->core = &c;
        if (is_angle) {
            a[3] = result;
            ok = mapped(k, a, kinds + 1, 4, core_angle_draw, out);
        } else {
            a[4] = result;
            ok = mapped(k, a, kinds, 5, core_dihedral_draw, out);
        }
    } else if (!strcmp(name, "within") && result && result->dtype == VIAL_DT_SET) {
        const vial_val_t* rv = arg(&ba, "r", 0);
        const vial_val_t* of = arg(&ba, "of", 1);
        vial_val_t p;
        double r;
        if (!rv || !of || !scalar_of(rv, &r) || !points(k, of, &p)) return false;
        const size_t np = vial_val_count(&p) / 3;
        vial_prim_t* pr = md_alloc(k->alloc, (np + 1) * sizeof(vial_prim_t));
        uint32_t m = 0;
        for (size_t i = 0; i < np; ++i) {
            const float* x = (const float*)p.data + 3 * i;
            if (!isfinite(x[0]) || !isfinite(x[1]) || !isfinite(x[2])) continue;
            pr[m] = (vial_prim_t){.kind = VIAL_PRIM_SPHERE, .r = (float)r, .value = NAN, .p = {{x[0], x[1], x[2]}}};
            ++m;
        }
        pr[m++] = (vial_prim_t){.kind = VIAL_PRIM_HIGHLIGHT, .value = NAN, .atoms = vial_sets_items(result->sets, 0),
                                .num_atoms = vial_sets_size(result->sets, 0)};
        *out = vial_val_make_uninit(VIAL_DT_DRAWING, 0, NULL, k->alloc);
        *(const vial_drawing_t**)out->data = vial_drawing_make(pr, m, k->alloc);
        ok = true;
    }
    k->core = prev;
    return ok;
}

// ### GROUPS: by= ###

// A reduction in groups along a's dimension over particles: one result per group, over the group's particles there
static bool k_reduce_by(vial_kctx_t* k, red_t red, const vial_val_t* a, const vial_val_t* by, double q, vial_val_t* out) {
    if (!a) return vial_rt_fail(k, "R0103", "a missing argument");
    if (!by || by->dtype != VIAL_DT_SET || by->ndim != 1) return vial_rt_fail(k, "R0103", "by= takes an array of sets");
    // The particles a's first dimension runs over: from the values, or the type's description
    const vial_sets_t* over = a->origin;
    const vial_type_t* at = &k->in->ir->values[k->in->ir->args[k->op->arg_beg]].type;
    if (!over && at->ndim && at->dims[0].desc && k->in->ir->descs) over = k->in->ir->descs[at->dims[0].desc].sets;
    if (!over || !a->ndim || vial_sets_size(over, 0) != a->dims[0]) return vial_rt_fail(k, "R0103", "by= on values whose particles are not known");
    const uint32_t g = by->dims[0], n = a->dims[0];
    const uint32_t* oi = vial_sets_items(over, 0);
    size_t inner = 1;
    for (uint8_t d = 1; d < a->ndim; ++d) inner *= a->dims[d];
    // One value per group: every value of the group's rows, all their dimensions, as a reduction without axis= takes
    vial_val_t o; if (!vial_k_make(k, k->type->dtype, 1, &g, &o)) return false;
    vial_kctx_t k2 = *k;
    k2.op = NULL;
    vial_type_t t1 = *k->type;
    t1.ndim = 0;
    k2.type = &t1;
    const size_t es = vial_dtype_size(a->dtype), os = vial_dtype_size(o.dtype);
    for (uint32_t c = 0; c < g; ++c) {
        // The group's rows of a, in a's order
        const uint32_t sz = vial_sets_size(by->sets, c);
        const uint32_t* gi = vial_sets_items(by->sets, c);
        uint32_t* rows = md_alloc(k->alloc, (n ? n : 1) * sizeof(uint32_t));
        uint32_t nr = 0;
        for (uint32_t r = 0; r < n; ++r) {
            uint32_t lo = 0, hi = sz;
            while (lo < hi) { const uint32_t mid = (lo + hi) / 2; if (gi[mid] < oi[r]) lo = mid + 1; else hi = mid; }
            if (lo < sz && gi[lo] == oi[r]) rows[nr++] = r;
        }
        uint32_t sdims[VIAL_MAX_DIMS];
        memcpy(sdims, a->dims, a->ndim * sizeof(uint32_t));
        sdims[0] = nr;
        vial_val_t sub; if (!vial_k_make(k, a->dtype, a->ndim, sdims, &sub)) return false;
        for (uint32_t r = 0; r < nr; ++r) {
            memcpy((uint8_t*)sub.data + r * inner * es, (const uint8_t*)a->data + rows[r] * inner * es, inner * es);
            for (size_t z = 0; z < inner; ++z) if (vial_val_is_missing(a, rows[r] * inner + z)) vial_val_set_missing(&sub, r * inner + z, k->alloc);
        }
        vial_val_t one;
        if (!k_reduce(&k2, red, &sub, NULL, q, &one)) return false;
        memcpy((uint8_t*)o.data + c * os, one.data, os);
        if (vial_val_is_missing(&one, 0)) vial_val_set_missing(&o, c, k->alloc);
    }
    *out = o;
    return true;
}

// ### MATRICES ###

// NumPy's matmul: a vector is a row on the left and a column on the right, and leading dimensions broadcast
static bool k_matmul(vial_kctx_t* k, const vial_val_t* a, const vial_val_t* b, vial_val_t* out) {
    if (!a || !b) return vial_rt_fail(k, "R0103", "a missing argument");
    const vial_val_t x = vial_val_as(a, VIAL_DT_FLOAT, k->alloc), y = vial_val_as(b, VIAL_DT_FLOAT, k->alloc);
    if (!x.ndim || !y.ndim) return vial_rt_fail(k, "R0103", "@ takes arrays");
    const bool xv = x.ndim == 1, yv = y.ndim == 1;
    const uint32_t n = xv ? 1 : x.dims[x.ndim - 2], kk = x.dims[x.ndim - 1];
    const uint32_t kk2 = yv ? y.dims[0] : y.dims[y.ndim - 2], m = yv ? 1 : y.dims[y.ndim - 1];
    if (kk != kk2) return vial_rt_fail(k, "R0103", "@ of %u columns and %u rows", kk, kk2);
    const uint8_t bx = xv ? 0 : x.ndim - 2, by = yv ? 0 : y.ndim - 2;
    const uint8_t nb = bx > by ? bx : by;
    uint32_t bd[VIAL_MAX_DIMS];
    for (uint8_t d = 0; d < nb; ++d) bd[d] = 1;
    for (int w = 0; w < 2; ++w) {
        const vial_val_t* v = w ? &y : &x;
        const uint8_t nv = w ? by : bx;
        for (uint8_t d = 0; d < nv; ++d) {
            uint32_t* o = &bd[nb - nv + d];
            if (*o == 1) *o = v->dims[d];
            else if (v->dims[d] != 1 && v->dims[d] != *o) return vial_rt_fail(k, "R0103", "@'s leading dimensions do not broadcast");
        }
    }
    uint32_t od[VIAL_MAX_DIMS];
    uint8_t ond = 0;
    for (uint8_t d = 0; d < nb; ++d) od[ond++] = bd[d];
    if (!xv) od[ond++] = n;
    if (!yv) od[ond++] = m;
    vial_val_t o; if (!vial_k_make(k, VIAL_DT_FLOAT, ond, od, &o)) return false;
    size_t nbatch = 1;
    for (uint8_t d = 0; d < nb; ++d) nbatch *= bd[d];
    for (size_t q = 0; q < nbatch; ++q) {
        size_t rem = q, ox = 0, oy = 0, sx = 1, sy = 1;
        for (int d = nb - 1; d >= 0; --d) {
            const uint32_t i = (uint32_t)(rem % bd[d]);
            rem /= bd[d];
            const int dx = d - (nb - bx), dy = d - (nb - by);
            if (dx >= 0) { if (x.dims[dx] != 1) ox += i * sx; sx *= x.dims[dx]; }
            if (dy >= 0) { if (y.dims[dy] != 1) oy += i * sy; sy *= y.dims[dy]; }
        }
        const float* A = (const float*)x.data + ox * n * kk;
        const float* B = (const float*)y.data + oy * kk * m;
        float* C = (float*)o.data + q * n * m;
        for (uint32_t i = 0; i < n; ++i) {
            for (uint32_t j = 0; j < m; ++j) {
                float s = 0.0f;
                for (uint32_t z = 0; z < kk; ++z) s += A[i * kk + z] * B[z * m + j];
                C[i * m + j] = s;
            }
        }
    }
    *out = o;
    return true;
}

bool vial_k_matmul(vial_kctx_t* k, const vial_val_t* a, const vial_val_t* b, vial_val_t* out) { return k_matmul(k, a, b, out); }

// Square matrices over the last two dimensions, each in doubles: n, and how many
static bool square(vial_kctx_t* k, const vial_val_t* m, uint32_t* n, size_t* count) {
    if (m->ndim < 2 || m->dims[m->ndim - 1] != m->dims[m->ndim - 2]) return vial_rt_fail(k, "R0103", "a square matrix is [n][n]");
    *n = m->dims[m->ndim - 1];
    *count = *n ? vial_val_count(m) / ((size_t)*n * *n) : 0;
    return true;
}

// Symmetric eigendecomposition: Householder tridiagonalization and the implicit QL algorithm (tred2 / tql2 as in
// EISPACK and JAMA; the same as md_gto_iso.c's), in doubles. In: V = S (row major). Out: V's columns the eigenvectors,
// val the eigenvalues; e is scratch of n. About 9 n^3 operations against cyclic Jacobi's 3 n^3 per sweep, with
// several sweeps, and it reads rows rather than columns: a 433 x 433 matrix in milliseconds rather than seconds.
static void sym_eigen(double* V, double* val, int n, double* e) {
#define EIG_V(i, j) V[(size_t)(i) * n + (j)]
    double* d = val;
    for (int j = 0; j < n; ++j) e[j] = 0.0;
    for (int j = 0; j < n; ++j) d[j] = EIG_V(n - 1, j);
    for (int i = n - 1; i > 0; --i) {
        double scale = 0.0, h = 0.0;
        for (int k = 0; k < i; ++k) scale += fabs(d[k]);
        if (scale == 0.0) {
            e[i] = d[i - 1];
            for (int j = 0; j < i; ++j) { d[j] = EIG_V(i - 1, j); EIG_V(i, j) = 0.0; EIG_V(j, i) = 0.0; }
        } else {
            for (int k = 0; k < i; ++k) { d[k] /= scale; h += d[k] * d[k]; }
            double f = d[i - 1];
            double g = sqrt(h);
            if (f > 0) g = -g;
            e[i] = scale * g;
            h -= f * g;
            d[i - 1] = f - g;
            for (int j = 0; j < i; ++j) e[j] = 0.0;
            for (int j = 0; j < i; ++j) {
                f = d[j];
                EIG_V(j, i) = f;
                g = e[j] + EIG_V(j, j) * f;
                for (int k = j + 1; k <= i - 1; ++k) { g += EIG_V(k, j) * d[k]; e[k] += EIG_V(k, j) * f; }
                e[j] = g;
            }
            f = 0.0;
            for (int j = 0; j < i; ++j) { e[j] /= h; f += e[j] * d[j]; }
            const double hh = f / (h + h);
            for (int j = 0; j < i; ++j) e[j] -= hh * d[j];
            for (int j = 0; j < i; ++j) {
                f = d[j];
                g = e[j];
                for (int k = j; k <= i - 1; ++k) EIG_V(k, j) -= (f * e[k] + g * d[k]);
                d[j] = EIG_V(i - 1, j);
                EIG_V(i, j) = 0.0;
            }
        }
        d[i] = h;
    }
    for (int i = 0; i < n - 1; ++i) {
        EIG_V(n - 1, i) = EIG_V(i, i);
        EIG_V(i, i) = 1.0;
        const double h = d[i + 1];
        if (h != 0.0) {
            for (int k = 0; k <= i; ++k) d[k] = EIG_V(k, i + 1) / h;
            for (int j = 0; j <= i; ++j) {
                double g = 0.0;
                for (int k = 0; k <= i; ++k) g += EIG_V(k, i + 1) * EIG_V(k, j);
                for (int k = 0; k <= i; ++k) EIG_V(k, j) -= g * d[k];
            }
        }
        for (int k = 0; k <= i; ++k) EIG_V(k, i + 1) = 0.0;
    }
    for (int j = 0; j < n; ++j) { d[j] = EIG_V(n - 1, j); EIG_V(n - 1, j) = 0.0; }
    EIG_V(n - 1, n - 1) = 1.0;
    e[0] = 0.0;

    for (int i = 1; i < n; ++i) e[i - 1] = e[i];
    e[n - 1] = 0.0;
    double f = 0.0, tst1 = 0.0;
    const double eps = DBL_EPSILON;
    for (int l = 0; l < n; ++l) {
        tst1 = fmax(tst1, fabs(d[l]) + fabs(e[l]));
        int m = l;
        while (m < n) {
            if (fabs(e[m]) <= eps * tst1) break;
            m++;
        }
        if (m > l) {
            int iter = 0;
            do {
                if (++iter > 60) break;
                double g = d[l];
                double p = (d[l + 1] - g) / (2.0 * e[l]);
                double r = hypot(p, 1.0);
                if (p < 0) r = -r;
                d[l] = e[l] / (p + r);
                d[l + 1] = e[l] * (p + r);
                const double dl1 = d[l + 1];
                double h = g - d[l];
                for (int i = l + 2; i < n; ++i) d[i] -= h;
                f += h;
                p = d[m];
                double c = 1.0, c2 = c, c3 = c;
                const double el1 = e[l + 1];
                double s = 0.0, s2 = 0.0;
                for (int i = m - 1; i >= l; --i) {
                    c3 = c2;
                    c2 = c;
                    s2 = s;
                    g = c * e[i];
                    h = c * p;
                    r = hypot(p, e[i]);
                    e[i + 1] = s * r;
                    s = e[i] / r;
                    c = p / r;
                    p = c * d[i] - s * g;
                    d[i + 1] = h + s * (c * g + s * d[i]);
                    for (int k = 0; k < n; ++k) {
                        h = EIG_V(k, i + 1);
                        EIG_V(k, i + 1) = s * EIG_V(k, i) + c * h;
                        EIG_V(k, i) = c * EIG_V(k, i) - s * h;
                    }
                }
                p = -s * s2 * c3 * el1 * e[l] / dl1;
                e[l] = s * p;
                d[l] = c * p;
            } while (fabs(e[l]) > eps * tst1);
        }
        d[l] += f;
        e[l] = 0.0;
    }
#undef EIG_V
}

static bool k_eigh(vial_kctx_t* k, const vial_val_t* m, vial_val_t* out) {
    if (!m) return vial_rt_fail(k, "R0103", "a missing argument");
    uint32_t n = 0;
    size_t cnt = 0;
    if (!square(k, m, &n, &cnt)) return false;
    vial_val_t w; if (!vial_k_make(k, VIAL_DT_FLOAT, m->ndim - 1, m->dims, &w)) return false;
    vial_val_t v; if (!vial_k_make(k, VIAL_DT_FLOAT, m->ndim, m->dims, &v)) return false;
    double* A = md_alloc(k->alloc, MD_MAX((size_t)n * n, (size_t)1) * sizeof(double));
    double* V = md_alloc(k->alloc, MD_MAX((size_t)n * n, (size_t)1) * sizeof(double));
    uint32_t* order = md_alloc(k->alloc, (n ? n : 1) * sizeof(uint32_t));
    double* val = md_alloc(k->alloc, (n ? n : 1) * sizeof(double));
    double* scratch = md_alloc(k->alloc, (n ? n : 1) * sizeof(double));
    for (size_t q = 0; q < cnt; ++q) {
        // The lower triangle, as NumPy's eigh reads it
        for (uint32_t i = 0; i < n; ++i) for (uint32_t j = 0; j < n; ++j) {
            const uint32_t a = i >= j ? i : j, b = i >= j ? j : i;
            A[i * n + j] = num_at(m, q * n * n + (size_t)a * n + b);
        }
        // Eigenvalues ascending, eigenvectors in the columns, each with its largest component positive so the sign
        // is the same on every machine
        memcpy(V, A, (size_t)n * n * sizeof(double));
        if (n) sym_eigen(V, val, (int)n, scratch);
        for (uint32_t i = 0; i < n; ++i) order[i] = i;
        for (uint32_t i = 1; i < n; ++i) {
            const uint32_t x = order[i];
            uint32_t j = i;
            while (j > 0 && val[order[j - 1]] > val[x]) { order[j] = order[j - 1]; --j; }
            order[j] = x;
        }
        for (uint32_t c = 0; c < n; ++c) {
            const uint32_t src = order[c];
            ((float*)w.data)[q * n + c] = (float)val[src];
            uint32_t big = 0;
            for (uint32_t r = 1; r < n; ++r) if (fabs(V[r * n + src]) > fabs(V[big * n + src])) big = r;
            const double sign = V[big * n + src] < 0 ? -1.0 : 1.0;
            for (uint32_t r = 0; r < n; ++r) ((float*)v.data)[q * n * n + (size_t)r * n + c] = (float)(sign * V[r * n + src]);
        }
    }
    vial_val_t* el = md_alloc(k->alloc, 2 * sizeof(vial_val_t));
    el[0] = w;
    el[1] = v;
    *out = (vial_val_t){.dtype = VIAL_DT_TUPLE, .elems = el, .num_elems = 2};
    return true;
}

// LU with partial pivoting, in doubles: the determinant, and solutions for rhs columns
static bool lu_solve(double* A, double* B, uint32_t n, uint32_t nrhs, double* det) {
    double d = 1.0;
    for (uint32_t c = 0; c < n; ++c) {
        uint32_t p = c;
        for (uint32_t r = c + 1; r < n; ++r) if (fabs(A[r * n + c]) > fabs(A[p * n + c])) p = r;
        if (A[p * n + c] == 0.0) { *det = 0.0; return false; }
        if (p != c) {
            for (uint32_t j = 0; j < n; ++j) { const double t = A[c * n + j]; A[c * n + j] = A[p * n + j]; A[p * n + j] = t; }
            for (uint32_t j = 0; j < nrhs; ++j) { const double t = B[c * nrhs + j]; B[c * nrhs + j] = B[p * nrhs + j]; B[p * nrhs + j] = t; }
            d = -d;
        }
        d *= A[c * n + c];
        for (uint32_t r = c + 1; r < n; ++r) {
            const double f = A[r * n + c] / A[c * n + c];
            for (uint32_t j = c; j < n; ++j) A[r * n + j] -= f * A[c * n + j];
            for (uint32_t j = 0; j < nrhs; ++j) B[r * nrhs + j] -= f * B[c * nrhs + j];
        }
    }
    for (int r = (int)n - 1; r >= 0; --r) {
        for (uint32_t j = 0; j < nrhs; ++j) {
            double s = B[r * nrhs + j];
            for (uint32_t c = r + 1; c < n; ++c) s -= A[r * n + c] * B[c * nrhs + j];
            B[r * nrhs + j] = s / A[r * n + r];
        }
    }
    *det = d;
    return true;
}

static bool k_linalg(vial_kctx_t* k, const char* name, const vial_val_t* m, const vial_val_t* b, vial_val_t* out) {
    if (!m) return vial_rt_fail(k, "R0103", "a missing argument");
    uint32_t n = 0;
    size_t cnt = 0;
    if (!square(k, m, &n, &cnt)) return false;
    const bool is_trace = !strcmp(name, "trace"), is_det = !strcmp(name, "det"), is_inv = !strcmp(name, "inv");
    vial_val_t o;
    uint32_t nrhs = n;
    if (is_trace || is_det) { if (!vial_k_make(k, VIAL_DT_FLOAT, m->ndim - 2, m->dims, &o)) return false; }
    else if (is_inv) { if (!vial_k_make(k, VIAL_DT_FLOAT, m->ndim, m->dims, &o)) return false; }
    else {
        // solve(m, b): b a vector [n] or a matrix [n][k]
        if (!b || !b->ndim || b->dims[0] != n || cnt != 1) return vial_rt_fail(k, "R0103", "solve takes [n][n] and [n] or [n][k]");
        nrhs = b->ndim == 1 ? 1 : b->dims[1];
        if (!vial_k_make(k, VIAL_DT_FLOAT, b->ndim, b->dims, &o)) return false;
    }
    double* A = md_alloc(k->alloc, MD_MAX((size_t)n * n, (size_t)1) * sizeof(double));
    double* B = md_alloc(k->alloc, MD_MAX((size_t)n * nrhs, (size_t)1) * sizeof(double));
    for (size_t q = 0; q < cnt; ++q) {
        for (size_t i = 0; i < (size_t)n * n; ++i) A[i] = num_at(m, q * n * n + i);
        if (is_trace) {
            double t = 0.0;
            for (uint32_t i = 0; i < n; ++i) t += A[i * n + i];
            ((float*)o.data)[q] = (float)t;
            continue;
        }
        if (is_inv) for (uint32_t i = 0; i < n; ++i) for (uint32_t j = 0; j < n; ++j) B[i * n + j] = i == j;
        else if (!is_det) for (size_t i = 0; i < (size_t)n * nrhs; ++i) B[i] = num_at(b, i);
        double det;
        const bool ok = lu_solve(A, B, n, is_det ? 0 : nrhs, &det);
        if (is_det) { ((float*)o.data)[q] = (float)det; continue; }
        const size_t sz = (size_t)n * nrhs;
        for (size_t i = 0; i < sz; ++i) {
            ((float*)o.data)[q * sz + i] = (float)B[i];
            if (!ok) vial_val_set_missing(&o, q * sz + i, k->alloc);     // singular
        }
    }
    *out = o;
    return true;
}

// The covariance of the rows of x along axis: x[axis] are the samples, the rest the variables
static bool k_covariance(vial_kctx_t* k, const vial_val_t* x, const vial_val_t* axis, vial_val_t* out) {
    if (!x) return vial_rt_fail(k, "R0103", "a missing argument");
    if (!axis || axis->dtype == VIAL_DT_STR) return vial_rt_fail(k, "R0103", "covariance over frames is a trajectory value");
    if (x->ndim != 2) return vial_rt_fail(k, "R0103", "covariance takes samples by variables, [m][n]");
    int64_t ax = *(const int32_t*)axis->data;
    if (ax < 0) ax += 2;
    const uint32_t m = x->dims[ax], n = x->dims[1 - ax];
    vial_val_t o; if (!vial_k_make(k, VIAL_DT_FLOAT, 2, (uint32_t[]){n, n}, &o)) return false;
    double* mean = md_alloc(k->alloc, (n ? n : 1) * sizeof(double));
    for (uint32_t j = 0; j < n; ++j) {
        double s = 0.0;
        for (uint32_t i = 0; i < m; ++i) s += num_at(x, ax == 0 ? (size_t)i * n + j : (size_t)j * m + i);
        mean[j] = m ? s / m : 0.0;
    }
    for (uint32_t a = 0; a < n; ++a) {
        for (uint32_t b = 0; b < n; ++b) {
            double s = 0.0;
            for (uint32_t i = 0; i < m; ++i) {
                const double xa = num_at(x, ax == 0 ? (size_t)i * n + a : (size_t)a * m + i) - mean[a];
                const double xb = num_at(x, ax == 0 ? (size_t)i * n + b : (size_t)b * m + i) - mean[b];
                s += xa * xb;
            }
            ((float*)o.data)[a * n + b] = (float)(m > 1 ? s / (m - 1) : 0.0);
        }
    }
    *out = o;
    return true;
}

// ### SELECTORS, WHEN EVALUATED ###
// What the check could not select when compiling: a positional set that changes per frame, as residue(within(...)).
// Keywords are the same filters the check builds.

static uint8_t level_of(const char* name, uint8_t* pkind) {
    *pkind = 0;
    if (!strcmp(name, "particle")) return VIAL_LEVEL_PARTICLE;
    if (!strcmp(name, "atom")) { *pkind = 1; return VIAL_LEVEL_PARTICLE; }
    if (!strcmp(name, "bead")) { *pkind = 2; return VIAL_LEVEL_PARTICLE; }
    if (!strcmp(name, "residue")) return VIAL_LEVEL_RESIDUE;
    if (!strcmp(name, "part")) return VIAL_LEVEL_PART;
    if (!strcmp(name, "polymer")) { *pkind = 1; return VIAL_LEVEL_PART; }
    if (!strcmp(name, "molecule")) return VIAL_LEVEL_MOLECULE;
    if (!strcmp(name, "chain")) return VIAL_LEVEL_CHAIN;
    if (!strcmp(name, "tail")) return VIAL_LEVEL_TAIL;
    if (!strcmp(name, "head")) return VIAL_LEVEL_HEAD;
    if (!strcmp(name, "ring")) return VIAL_LEVEL_RING;
    if (!strcmp(name, "group")) return VIAL_LEVEL_GROUP;
    if (!strcmp(name, "fragment")) return VIAL_LEVEL_FRAGMENT;
    return VIAL_LEVEL_NONE;
}

// A keyword's value as evaluation has it, a value or a list of them, as a filter: an or of its values; with and/or/not,
// the filter as the check resolved it (VIAL_VAL_FILTER)
static bool keyword_filter(vial_kctx_t* k, uint8_t key, const vial_val_t* v, vial_filter_t* f) {
    *f = (vial_filter_t){.key = key};
    if (v->flags & VIAL_VAL_FILTER) {
        const size_t n = v->dtype == VIAL_DT_STR && v->data ? vial_val_count(v) : 0;
        for (size_t i = 0; i < n; ++i) {
            vial_match_t m;
            if (!vial_match_decode(((const md_str_t*)v->data)[i], &m)) break;
            md_array_push(f->expr, m, k->alloc);
        }
        if (!n || md_array_size(f->expr) != n) return vial_rt_fail(k, "R0103", "a keyword's and/or/not the check did not resolve");
        return true;
    }
    const size_t cnt = vial_val_count(v);
    md_array_push(f->expr, ((vial_match_t){.kind = VIAL_MATCH_OR, .num = (uint32_t)cnt}), k->alloc);
    for (size_t e = 0; e < cnt; ++e) {
        vial_match_t m = {0};
        if (v->dtype == VIAL_DT_STR) { m.kind = VIAL_MATCH_STR; m.s = ((const md_str_t*)v->data)[e]; }
        else if (v->dtype == VIAL_DT_RANGE) { m.kind = VIAL_MATCH_RANGE; m.lo = (int64_t)((const double*)v->data)[0]; m.hi = (int64_t)((const double*)v->data)[1]; }
        else if (v->dtype == VIAL_DT_INT) { m.kind = VIAL_MATCH_INT; m.lo = ((const int32_t*)v->data)[e]; }
        else if (v->dtype == VIAL_DT_BOOL) { m.kind = VIAL_MATCH_BOOL; m.lo = ((const uint8_t*)v->data)[e]; }
        else return vial_rt_fail(k, "R0103", "a keyword's value here is a string, an int, a range or a bool");
        md_array_push(f->expr, m, k->alloc);
    }
    return true;
}

// bond(s, kind=, order=, origin=) where the check could not give it: of a set that changes per frame, the bonds with both
// ends in it of the kinds, orders and origins given (vial_select_bonds), its particles as one-particle sets [n][2]
static bool k_bond(vial_kctx_t* k, const bargs_t* ba, vial_val_t* out) {
    if (!k->in->sys) return vial_rt_fail(k, "R0103", "bond needs a system");
    if (k->op && k->op->sub == 1) {
        // `bond` written bare: every bond stored, in the system's order
        vial_sets_t* all = vial_select_stored_bonds(k->in->sys, k->alloc);
        vial_val_t o = {.dtype = VIAL_DT_SET, .sets = all, .ndim = 2};
        o.dims[0] = all->count / 2;
        o.dims[1] = 2;
        *out = o;
        return true;
    }
    const vial_sets_t* within = NULL;
    vial_filter_t filters[3];
    size_t nf = 0;
    for (uint32_t i = 0; i < ba->n; ++i) {
        const vial_val_t* v = ba->v[i];
        if (!v) continue;
        const md_str_t kw = ba->names[i];
        if (!kw.len || md_str_eq(kw, MD_STR_LIT("s"))) {
            if (v->dtype == VIAL_DT_SET) within = v->sets;
            else if (v->dtype != VIAL_DT_NONE) return vial_rt_fail(k, "R0103", "bond takes a set");
            continue;
        }
        const uint8_t key = vial_select_key(kw);
        if ((key != VIAL_KEY_KIND && key != VIAL_KEY_ORDER && key != VIAL_KEY_ORIGIN) || nf == MD_COUNTOF(filters)) {
            return vial_rt_fail(k, "R0103", "bond takes no keyword %.*s", (int)kw.len, kw.ptr);
        }
        if (!keyword_filter(k, key, v, &filters[nf])) return false;
        nf += 1;
    }
    vial_sets_t* r = vial_select_bonds(k->in->sys, within, filters, nf, k->alloc);
    const uint32_t found_kinds = vial_select_bonds_found(filters, nf);
    if (found_kinds) {
        // The hydrogen, ionic and halogen bonds of the frame, from the geometry: H...A, the hydrogen first as the system
        // stores one, the cation's atom first, X first; within the set, and those the system holds already left to it
        const md_system_t* sys = k->in->msys;
        const vial_frame_t* fr = k->in->frame;
        if (!fr) return vial_rt_fail(k, "R0103", "bond's hydrogen, ionic and halogen bonds are of a frame");
        vial_interp_t* in = k->in;
        md_array(uint32_t) sel = 0;
        uint64_t key = 0x9E3779B97F4A7C15ull;
        if (within) {
            for (uint32_t u = 0; u < within->count; ++u) {
                const uint32_t* it = vial_sets_items(within, u);
                for (uint32_t q = 0, n = vial_sets_size(within, u); q < n; ++q) md_array_push(sel, it[q], k->alloc);
            }
            key = md_hash64(sel, md_array_size(sel) * sizeof(uint32_t), key ^ md_array_size(sel));
        }
        md_bitset_t set = {0};
        if (within) set = md_bitset_from_indices(sel, md_array_size(sel), k->alloc);
        md_system_state_t state = {.num_atoms = fr->num_atoms, .xyz = (md_float3_t*)fr->xyz, .unitcell = fr->cell, .alloc = k->alloc};
        md_array(uint32_t) idx = 0;
        md_array_push_array(idx, r->idx, r->count, k->alloc);
        if (found_kinds & VIAL_FOUND_HYDROGEN) {
            if (!in->hbond.query || in->hbond.key != key) {
                md_allocator_i* heap = md_get_heap_allocator();
                if (in->hbond.query) md_hbond_query_free(in->hbond.query);
                else in->hbond.query = md_alloc(heap, sizeof(md_hbond_query_t));
                memset(in->hbond.query, 0, sizeof(md_hbond_query_t));
                const md_hbond_desc_t desc = {.set_a = within ? &set : NULL};
                if (!md_hbond_query_init(in->hbond.query, &desc, sys, heap)) {
                    md_free(heap, in->hbond.query, sizeof(md_hbond_query_t));
                    in->hbond.query = NULL;
                    return vial_rt_fail(k, "R0103", "the hydrogen bonds could not be prepared");
                }
                in->hbond.key = key;
            }
            md_hbond_set_t hs = {0};
            if (md_hbond_query_eval(&hs, in->hbond.query, &state, k->alloc)) {
                const md_bond_flags_t found = md_bond_flags_set_origin(md_bond_flags_set_kind(MD_BOND_FLAG_NONE, MD_BOND_KIND_HYDROGEN), MD_BOND_ORIGIN_INFERRED);
                for (size_t i = 0; i < hs.count; ++i) {
                    if (md_bond_find_interaction(&sys->bond, hs.hydrogen[i], hs.acceptor[i]) >= 0) continue;
                    md_array_push(idx, hs.hydrogen[i], k->alloc);
                    md_array_push(idx, hs.acceptor[i], k->alloc);
                    vial_interp_found_bond(in, (uint32_t)hs.hydrogen[i], (uint32_t)hs.acceptor[i], (uint32_t)found);
                }
            }
        }
        if (found_kinds & (VIAL_FOUND_IONIC | VIAL_FOUND_HALOGEN)) {
            md_interaction_params_t p = md_interaction_params_default();
            p.kinds = ((found_kinds & VIAL_FOUND_IONIC) ? MD_INTERACTION_IONIC : 0) | ((found_kinds & VIAL_FOUND_HALOGEN) ? MD_INTERACTION_HALOGEN : 0);
            const uint64_t ikey = key ^ ((uint64_t)p.kinds << 56);
            if (!in->interaction.query || in->interaction.key != ikey) {
                md_allocator_i* heap = md_get_heap_allocator();
                if (in->interaction.query) md_interaction_query_free(in->interaction.query);
                else in->interaction.query = md_alloc(heap, sizeof(md_interaction_query_t));
                memset(in->interaction.query, 0, sizeof(md_interaction_query_t));
                const md_interaction_desc_t desc = {.params = &p, .set = within ? &set : NULL};
                if (!md_interaction_query_init(in->interaction.query, &desc, sys, heap)) {
                    md_free(heap, in->interaction.query, sizeof(md_interaction_query_t));
                    in->interaction.query = NULL;
                    return vial_rt_fail(k, "R0103", "the ionic and halogen bonds could not be prepared");
                }
                in->interaction.key = ikey;
            }
            md_interaction_set_t is = {0};
            if (md_interaction_query_eval(&is, in->interaction.query, &state, k->alloc)) {
                for (size_t i = 0; i < is.count; ++i) {
                    if (md_bond_find_interaction(&sys->bond, (md_atom_idx_t)is.a[i], (md_atom_idx_t)is.b[i]) >= 0) continue;
                    const md_bond_kind_t kind = is.kind[i] == MD_INTERACTION_IONIC ? MD_BOND_KIND_IONIC : MD_BOND_KIND_HALOGEN;
                    const md_bond_flags_t found = md_bond_flags_set_origin(md_bond_flags_set_kind(MD_BOND_FLAG_NONE, kind), MD_BOND_ORIGIN_INFERRED);
                    md_array_push(idx, is.a[i], k->alloc);
                    md_array_push(idx, is.b[i], k->alloc);
                    vial_interp_found_bond(in, is.a[i], is.b[i], (uint32_t)found);
                }
            }
        }
        const uint32_t n2 = (uint32_t)md_array_size(idx);
        r->idx = idx;
        r->count = n2;
        r->offset = md_alloc(k->alloc, (n2 + 1) * sizeof(uint32_t));
        for (uint32_t q = 0; q <= n2; ++q) r->offset[q] = q;
    }
    vial_val_t o = {.dtype = VIAL_DT_SET, .sets = r, .ndim = 2};
    o.dims[0] = r->count / 2;
    o.dims[1] = 2;
    *out = o;
    return true;
}

// formed(s, tolerance=, breakable=), broken(...): the bonds of the frame against the system's, with an atom in s
// (md_bond_delta_compute): those formed that the system lacks, lower particle first, sorted; or the system's broken,
// in its order. As one-particle sets [n][2], as bond() gives bonds.
static bool k_bond_changes(vial_kctx_t* k, const bargs_t* ba, bool formed, vial_val_t* out) {
    const char* fname = formed ? "formed" : "broken";
    const md_system_t* sys = k->in->msys;
    const vial_frame_t* fr = k->in->frame;
    if (!sys || !fr) return vial_rt_fail(k, "R0103", "%s reads a frame of the system", fname);
    const vial_val_t* s = arg(ba, "s", 0);
    const vial_val_t* tol = arg(ba, "tolerance", 1);
    const vial_val_t* brk = arg(ba, "breakable", 2);
    md_bond_delta_desc_t desc = {.tolerance = MD_BOND_DELTA_TOLERANCE, .breakable = MD_BOND_DELTA_BREAKABLE};
    md_bitset_t scope = {0};
    if (s && s->dtype == VIAL_DT_SET) {
        md_array(uint32_t) idx = 0;
        for (uint32_t u = 0; u < s->sets->count; ++u) {
            const uint32_t* it = vial_sets_items(s->sets, u);
            for (uint32_t q = 0, n = vial_sets_size(s->sets, u); q < n; ++q) md_array_push(idx, it[q], k->alloc);
        }
        scope = md_bitset_from_indices(idx, md_array_size(idx), k->alloc);
        desc.scope = &scope;
    }
    if (tol && tol->data) desc.tolerance = (float)num_at(tol, 0);
    if (brk && brk->dtype == VIAL_DT_STR && brk->data) {
        desc.breakable = 0;
        for (size_t i = 0, n = vial_val_count(brk); i < n; ++i) {
            const md_str_t o = ((const md_str_t*)brk->data)[i];
            for (int b = MD_BOND_ORIGIN_FILE; b <= MD_BOND_ORIGIN_INFERRED; ++b) {
                if (md_str_eq(o, md_str_from_cstr(md_bond_origin_name((md_bond_origin_t)b)))) desc.breakable |= 1u << b;
            }
        }
    }
    // One delta per frame for a scope and its settings: formed() and broken() of them read the same (frame_epoch)
    vial_interp_t* in = k->in;
    uint64_t key = md_hash64(&desc.tolerance, sizeof(desc.tolerance), desc.breakable);
    if (desc.scope) {
        md_bitset_iter_t it = md_bitset_iter(scope);
        while (md_bitset_iter_next(&it)) key = md_hash64(&it.idx, sizeof(it.idx), key);
    } else {
        key = md_hash64("all", 3, key);
    }
    if (!in->bond_delta.delta || in->bond_delta.epoch != in->frame_epoch || in->bond_delta.key != key) {
        md_system_state_t state = {.num_atoms = fr->num_atoms, .xyz = (md_float3_t*)fr->xyz, .unitcell = fr->cell, .alloc = in->temp};
        md_bond_delta_t* nd = md_alloc(in->temp, sizeof(md_bond_delta_t));
        memset(nd, 0, sizeof(*nd));
        md_bond_delta_compute(nd, sys, &state, &desc, in->temp);  // an empty delta where there is none, as of a coarse grained system
        in->bond_delta.delta = nd;
        in->bond_delta.epoch = in->frame_epoch;
        in->bond_delta.key = key;
    }
    const md_bond_delta_t d = *in->bond_delta.delta;
    md_array(uint32_t) pairs = 0;
    if (formed) {
        for (size_t i = 0; i < d.num_formed; ++i) {
            md_array_push(pairs, (uint32_t)d.formed_pair[i].idx[0], k->alloc);
            md_array_push(pairs, (uint32_t)d.formed_pair[i].idx[1], k->alloc);
            vial_interp_found_bond(in, (uint32_t)d.formed_pair[i].idx[0], (uint32_t)d.formed_pair[i].idx[1], d.formed_flags ? (uint32_t)d.formed_flags[i] : 0u);
        }
    } else {
        for (md_bitset_iter_t it = md_bitset_iter(d.broken); md_bitset_iter_next(&it);) {
            if (it.idx >= sys->bond.count) break;
            const md_atom_pair_t pair = md_bond_pair(&sys->bond, (md_bond_idx_t)it.idx);
            md_array_push(pairs, (uint32_t)pair.idx[0], k->alloc);
            md_array_push(pairs, (uint32_t)pair.idx[1], k->alloc);
        }
    }
    const uint32_t n2 = (uint32_t)md_array_size(pairs);
    vial_sets_t* r = md_alloc(k->alloc, sizeof(vial_sets_t));
    memset(r, 0, sizeof(*r));
    r->count = n2;
    r->idx = pairs ? pairs : md_alloc(k->alloc, sizeof(uint32_t));
    r->offset = md_alloc(k->alloc, (n2 + 1) * sizeof(uint32_t));
    for (uint32_t q = 0; q <= n2; ++q) r->offset[q] = q;
    vial_val_t o = {.dtype = VIAL_DT_SET, .sets = r, .ndim = 2};
    o.dims[0] = n2 / 2;
    o.dims[1] = 2;
    *out = o;
    return true;
}

// The secondary structure of the frame, once a frame for every selector that asks (vial_interp_t.ss)
static const int32_t* frame_secondary_structure(vial_kctx_t* k) {
    vial_interp_t* in = k->in;
    if (in->ss.states && in->ss.epoch == in->frame_epoch) return in->ss.states;
    const float* xyz = frame_xyz(k);
    if (!xyz || !in->msys) return NULL;
    const md_protein_backbone_data_t* bb = &in->msys->protein_backbone;
    const size_t n = bb->segment.count;
    md_allocator_i* a = in->temp ? in->temp : k->alloc;
    md_secondary_structure_t* ss = md_alloc(a, (n ? n : 1) * sizeof(md_secondary_structure_t));
    MD_STATIC_ASSERT(sizeof(md_secondary_structure_t) == sizeof(int32_t), "a state per segment, as an int32");
    if (!n || in->frame->num_atoms < in->msys->atom.count) md_memset(ss, 0, (n ? n : 1) * sizeof(md_secondary_structure_t));
    else {
        const md_unitcell_t cell = frame_cell(k);
        if (!md_dssp_compute(ss, n, (const md_float3_t*)xyz, &cell, bb)) md_memset(ss, 0, n * sizeof(md_secondary_structure_t));
    }
    in->ss.states = (int32_t*)ss;
    in->ss.epoch = in->frame_epoch;
    return in->ss.states;
}

// The frame as a state for mdlib's functions of one: its positions and cell, nothing kept
static md_system_state_t frame_state_view(vial_kctx_t* k, const float* xyz) {
    md_system_state_t st = {0};
    st.num_atoms = k->in->frame->num_atoms;
    st.xyz = (md_float3_t*)xyz;
    st.unitcell = frame_cell(k);
    return st;
}

// Ring ring_idx of the system puckered in the frame (md_pucker_ring); false for one of another size than 5 to 7
static bool frame_ring_pucker(vial_kctx_t* k, uint32_t ring_idx, md_pucker_ring_t* out) {
    const float* xyz = frame_xyz(k);
    if (!xyz || !k->in->msys || k->in->frame->num_atoms < k->in->msys->atom.count) return false;
    const md_system_state_t st = frame_state_view(k, xyz);
    return md_pucker_ring(out, k->in->msys, &st, ring_idx);
}

// The kind of each ring's conformation in the frame, once a frame for every selector that asks (vial_interp_t.pucker)
static const uint8_t* frame_ring_puckers(vial_kctx_t* k) {
    vial_interp_t* in = k->in;
    if (in->pucker.kinds && in->pucker.epoch == in->frame_epoch) return in->pucker.kinds;
    if (!frame_xyz(k) || !in->msys) return NULL;
    const size_t n = md_ring_data_count(&in->msys->ring);
    uint8_t* kinds = md_alloc(in->temp ? in->temp : k->alloc, n ? n : 1);
    for (size_t r = 0; r < n; ++r) {
        md_pucker_ring_t p;
        kinds[r] = frame_ring_pucker(k, (uint32_t)r, &p) ? (uint8_t)md_pucker_conformer(&p.cp).kind : (uint8_t)MD_PUCKER_KIND_NONE;
    }
    in->pucker.kinds = kinds;
    in->pucker.epoch = in->frame_epoch;
    return kinds;
}

static bool k_select(vial_kctx_t* k, const char* name, const bargs_t* ba, vial_val_t* out) {
    if (!k->in->sys) return vial_rt_fail(k, "R0103", "%s needs a system", name);
    uint8_t pkind;
    const uint8_t level = level_of(name, &pkind);
    if (level == VIAL_LEVEL_NONE) {
        // A predefined set
        vial_sets_t* s = vial_select_predefined(k->in->sys, md_str_from_cstr(name), k->alloc);
        if (!s) return vial_rt_fail(k, "R0103", "%s is not a set", name);
        *out = vial_val_sets(s);
        return true;
    }
    vial_select_t q = {.level = level, .particle_kind = pkind};
    for (uint32_t i = 0; i < ba->n; ++i) {
        const vial_val_t* v = ba->v[i];
        if (!v) continue;
        uint8_t key = VIAL_KEY_NONE;
        if (!ba->names[i].len) {
            // A set is what the units contain; a string the name, a chain's id, as the check reads it
            if (v->dtype == VIAL_DT_SET) { q.within = v->sets; continue; }
            if (v->dtype != VIAL_DT_STR && !(v->flags & VIAL_VAL_FILTER)) return vial_rt_fail(k, "R0103", "%s takes a set or a name as its positional argument", name);
            key = level == VIAL_LEVEL_CHAIN ? VIAL_KEY_ID : VIAL_KEY_NAME;
        } else {
            key = vial_select_key(ba->names[i]);
        }
        if (key == VIAL_KEY_SCOPE) {
            if (v->dtype == VIAL_DT_SET) q.scope = v->sets->single ? v->sets : vial_sets_merge(v->sets, k->alloc);
            continue;
        }
        if (key == VIAL_KEY_NONE) return vial_rt_fail(k, "R0103", "%s takes no keyword %.*s", name, (int)ba->names[i].len, ba->names[i].ptr);
        vial_filter_t f;
        if (!keyword_filter(k, key, v, &f)) return false;
        if (key == VIAL_KEY_SS && !(q.ss = frame_secondary_structure(k))) return false;
        if (key == VIAL_KEY_PUCKER && !(q.pucker = frame_ring_puckers(k))) return false;
        md_array_push(q.filters, f, k->alloc);
    }
    vial_sets_t* s = vial_select(k->in->sys, &q, k->alloc);
    if (!s) return vial_rt_fail(k, "R0103", "%s selects nothing it can", name);
    vial_val_t o = vial_val_sets(s);
    // A selector the check typed as one set gives one set: one with a positional set that is one set, a group by one
    // name or a chain by one id (group('Protein'), chain('A'): the units of that name or id merged)
    if (k->type && k->type->ndim == 0 && !s->single) {
        vial_sets_t* m = vial_sets_merge(s, k->alloc);
        m->single = true;
        o = vial_val_sets(m);
    }
    *out = o;
    return true;
}

// ### SERIES OF FRAMES ###

static bool frames_in(vial_kctx_t* k, const vial_val_t* x, const char* name) {
    if (!x || !(x->flags & VIAL_VAL_FRAMES)) return vial_rt_fail(k, "R0103", "%s reads a series of frames", name);
    return true;
}

// Counts of the values in bins over range; values outside it are left out. density=True divides by count and width.
static bool k_histogram(vial_kctx_t* k, const vial_val_t* x, const vial_val_t* bins, const vial_val_t* range, const vial_val_t* density, vial_val_t* out) {
    if (!bins) return vial_rt_fail(k, "R0103", "a missing argument");
    if (!frames_in(k, x, "histogram")) return false;
    const double bd = num_at(bins, 0);
    if (!(bd >= 1.0) || !vial_k_room(k, bd > 1e18 ? SIZE_MAX : (size_t)bd)) return bd >= 1.0 ? false : vial_rt_fail(k, "R0103", "bins= is at least 1");
    const uint32_t nb = (uint32_t)bd;
    if (!range || !((range->dtype == VIAL_DT_TUPLE && range->num_elems == 2) || range->dtype == VIAL_DT_RANGE)) {
        return vial_rt_fail(k, "R0103", "range= is lo..hi or (lo, hi)");
    }
    const double lo = range->dtype == VIAL_DT_RANGE ? ((const double*)range->data)[0] : num_at(&range->elems[0], 0);
    const double hi = range->dtype == VIAL_DT_RANGE ? ((const double*)range->data)[1] : num_at(&range->elems[1], 0);
    vial_val_t o; if (!vial_k_make(k, VIAL_DT_FLOAT, 1, &nb, &o)) return false;
    double* c = md_alloc(k->alloc, (nb ? nb : 1) * sizeof(double));
    memset(c, 0, nb * sizeof(double));
    const size_t n = vial_val_count(x);
    size_t inside = 0;
    const double w = (hi - lo) / nb;
    for (size_t i = 0; i < n; ++i) {
        if (vial_val_is_missing(x, i)) continue;
        const double v = num_at(x, i);
        if (!(v >= lo && v <= hi)) continue;
        uint32_t b = (uint32_t)((v - lo) / w);
        if (b >= nb) b = nb - 1;    // hi itself falls in the last bin, as NumPy's
        c[b] += 1.0;
        inside += 1;
    }
    const bool dens = density && density->dtype == VIAL_DT_BOOL && *(const uint8_t*)density->data;
    for (uint32_t b = 0; b < nb; ++b) ((float*)o.data)[b] = (float)(dens && inside ? c[b] / ((double)inside * w) : c[b]);
    *out = o;
    return true;
}

// A series' value in its own precision: time() is a float64 and what keeps its frames is one too
static inline void series_set(vial_val_t* o, size_t i, double v) {
    if (o->dtype == VIAL_DT_FLOAT64) ((double*)o->data)[i] = v;
    else ((float*)o->data)[i] = (float)v;
}

// A centred window of n frames that shrinks at the ends, so it stays centred. Of a periodic value the mean direction, as
// mean() gives it: about 180 degrees an arithmetic one is about 0
static bool k_smooth(vial_kctx_t* k, const vial_val_t* x, const vial_val_t* nv, vial_val_t* out) {
    if (!nv) return vial_rt_fail(k, "R0103", "a missing argument");
    if (!frames_in(k, x, "smooth")) return false;
    const int64_t n = (int64_t)num_at(nv, 0), h = n / 2;
    const uint32_t nf = x->dims[0];
    const size_t inner = nf ? vial_val_count(x) / nf : 0;
    const circle_t circle = circle_of(k);
    vial_val_t o; if (!vial_k_make(k, x->dtype == VIAL_DT_FLOAT64 ? VIAL_DT_FLOAT64 : VIAL_DT_FLOAT, x->ndim, x->dims, &o)) return false;
    o.flags = VIAL_VAL_FRAMES;
    for (uint32_t f = 0; f < nf; ++f) {
        int64_t w = h;
        if (w > f) w = f;
        if (w > (int64_t)nf - 1 - f) w = (int64_t)nf - 1 - f;
        for (size_t e = 0; e < inner; ++e) {
            double s = 0.0, sx = 0.0, cx = 0.0;
            uint32_t cnt = 0;
            for (int64_t g = (int64_t)f - w; g <= (int64_t)f + w; ++g) {
                const size_t at = (size_t)g * inner + e;
                if (vial_val_is_missing(x, at)) continue;
                const double v = num_at(x, at);
                if (circle.width > 0.0) {
                    const double rad = circle_radians(circle, v);
                    sx += sin(rad);
                    cx += cos(rad);
                } else {
                    s += v;
                }
                cnt += 1;
            }
            double mean = cnt ? s / cnt : 0.0;
            if (cnt && (circle.width <= 0.0 || circle_mean(circle, sx, cx, cnt, &mean) > 0.0)) series_set(&o, f * inner + e, mean);
            else vial_val_set_missing(&o, f * inner + e, k->alloc);
        }
    }
    *out = o;
    return true;
}

// Central differences over time(); one-sided at the ends. A periodic value goes the short way round from each frame to
// the next, so it may turn by up to half its period between two frames, and by a whole one over the two of a difference
static bool k_derivative(vial_kctx_t* k, const vial_val_t* x, vial_val_t* out) {
    if (!frames_in(k, x, "derivative")) return false;
    const uint32_t nf = x->dims[0];
    const size_t inner = nf ? vial_val_count(x) / nf : 0;
    const circle_t circle = circle_of(k);
    vial_val_t o; if (!vial_k_make(k, x->dtype == VIAL_DT_FLOAT64 ? VIAL_DT_FLOAT64 : VIAL_DT_FLOAT, x->ndim, x->dims, &o)) return false;
    o.flags = VIAL_VAL_FRAMES;
    const double* t = k->in->times;
    for (uint32_t f = 0; f < nf; ++f) {
        const uint32_t a = f > 0 ? f - 1 : 0, b = f + 1 < nf ? f + 1 : f;
        for (size_t e = 0; e < inner; ++e) {
            const size_t ia = (size_t)a * inner + e, ib = (size_t)b * inner + e, im = (size_t)f * inner + e;
            if (a == b || vial_val_is_missing(x, ia) || vial_val_is_missing(x, ib) || t[b] == t[a]) { vial_val_set_missing(&o, im, k->alloc); continue; }
            double d = num_at(x, ib) - num_at(x, ia);
            if (circle.width > 0.0) {
                d = vial_val_is_missing(x, im) ? circle_short_way(circle, d) :
                    circle_short_way(circle, num_at(x, im) - num_at(x, ia)) + circle_short_way(circle, num_at(x, ib) - num_at(x, im));
            }
            series_set(&o, im, d / (t[b] - t[a]));
        }
    }
    *out = o;
    return true;
}

// The mean removed, normalized to 1 at lag 0; the elements of an array add up
static bool k_autocorrelation(vial_kctx_t* k, const vial_val_t* x, const vial_val_t* lagv, vial_val_t* out) {
    if (!lagv) return vial_rt_fail(k, "R0103", "a missing argument");
    if (!frames_in(k, x, "autocorrelation")) return false;
    const double ld = num_at(lagv, 0);
    if (!(ld >= 0.0) || !vial_k_room(k, ld > 1e18 ? SIZE_MAX : (size_t)ld + 1)) return ld >= 0.0 ? false : vial_rt_fail(k, "R0103", "max_lag is at least 0");
    const uint32_t nl = (uint32_t)ld + 1;
    const uint32_t nf = x->dims[0];
    const size_t inner = nf ? vial_val_count(x) / nf : 0;
    vial_val_t o; if (!vial_k_make(k, VIAL_DT_FLOAT, 1, &nl, &o)) return false;
    double* mean = md_alloc(k->alloc, (inner ? inner : 1) * sizeof(double));
    for (size_t e = 0; e < inner; ++e) {
        double s = 0.0;
        uint32_t c = 0;
        for (uint32_t f = 0; f < nf; ++f) if (!vial_val_is_missing(x, (size_t)f * inner + e)) { s += num_at(x, (size_t)f * inner + e); c++; }
        mean[e] = c ? s / c : 0.0;
    }
    double c0 = 0.0;
    for (uint32_t lag = 0; lag < nl; ++lag) {
        double s = 0.0;
        uint32_t c = 0;
        for (uint32_t f = 0; f + lag < nf; ++f) {
            for (size_t e = 0; e < inner; ++e) {
                const size_t ia = (size_t)f * inner + e, ib = (size_t)(f + lag) * inner + e;
                if (vial_val_is_missing(x, ia) || vial_val_is_missing(x, ib)) continue;
                s += (num_at(x, ia) - mean[e]) * (num_at(x, ib) - mean[e]);
                c++;
            }
        }
        const double v = c ? s / c : 0.0;
        if (lag == 0) c0 = v;
        if (!c || c0 == 0.0) vial_val_set_missing(&o, lag, k->alloc);
        else ((float*)o.data)[lag] = (float)(v / c0);
    }
    *out = o;
    return true;
}

// backbone_angles(r): per set, the residue of its first particle, its phi, psi and omega in degrees, each missing where
// it has none (md_backbone_segment_dihedrals)
static bool k_backbone_angles(vial_kctx_t* k, const vial_val_t* r, vial_val_t* out) {
    if (!r || r->dtype != VIAL_DT_SET || !r->sets) return vial_rt_fail(k, "R0103", "backbone_angles takes residues");
    if (!k->in->sys || !k->in->msys) return vial_rt_fail(k, "R0103", "backbone_angles needs a system");
    const float* xyz = frame_xyz(k);
    if (!xyz) return false;
    const md_system_t* sys = k->in->msys;
    if (k->in->frame->num_atoms < sys->atom.count) return vial_rt_fail(k, "R0103", "the frame has fewer particles than the system");
    const md_unitcell_t cell = frame_cell(k);
    const size_t cnt = r->ndim ? vial_val_count(r) : 1;
    uint32_t dims[VIAL_MAX_DIMS + 1];
    memcpy(dims, r->dims, r->ndim * sizeof(uint32_t));
    dims[r->ndim] = 3;
    vial_val_t o;
    if (!vial_k_make(k, VIAL_DT_FLOAT, r->ndim + 1, dims, &o)) return false;
    for (size_t i = 0; i < cnt; ++i) {
        const uint32_t n = vial_sets_size(r->sets, (uint32_t)i);
        const int32_t seg = n ? vial_sys_atom_segment(k->in->sys, vial_sets_items(r->sets, (uint32_t)i)[0]) : -1;
        float a[3] = {0};
        const uint32_t has = seg >= 0 ? md_backbone_segment_dihedrals(a, (size_t)seg, (const md_float3_t*)xyz, &cell, &sys->protein_backbone) : 0;
        float* O = (float*)o.data + 3 * i;
        for (uint32_t c = 0; c < 3; ++c) {
            if (has & (1u << c)) O[c] = (float)MD_RAD_TO_DEG(a[c]);
            else { O[c] = 0.0f; vial_val_set_missing(&o, 3 * i + c, k->alloc); }
        }
    }
    *out = o;
    return true;
}

// pucker(r): of the ring each set is, its Cremer-Pople amplitude Q (Å), theta (°, of a ring of six) and phi (°, phi2),
// the phases missing where the ring's order is not fixed by its chemistry (md_pucker_ring_order); pseudorotation(r):
// the phase P and amplitude tau_m (°) of a furanose. A tuple of arrays of the sets' shape
static bool k_pucker(vial_kctx_t* k, const vial_val_t* r, bool pseudo, vial_val_t* out) {
    const char* fname = pseudo ? "pseudorotation" : "pucker";
    if (!r || r->dtype != VIAL_DT_SET || !r->sets) return vial_rt_fail(k, "R0103", "%s takes rings", fname);
    if (r->sets->level != VIAL_LEVEL_RING || !r->sets->unit) return vial_rt_fail(k, "R0103", "%s takes rings, as ring() gives them", fname);
    const size_t cnt = r->ndim ? vial_val_count(r) : 1;
    const uint32_t ne = pseudo ? 2 : 3;
    vial_val_t* el = md_alloc(k->alloc, ne * sizeof(vial_val_t));
    for (uint32_t e = 0; e < ne; ++e) if (!vial_k_make(k, VIAL_DT_FLOAT, r->ndim, r->dims, &el[e])) return false;
    for (size_t i = 0; i < cnt; ++i) {
        md_pucker_ring_t p = {0};
        const bool ok = i < r->sets->count && frame_ring_pucker(k, r->sets->unit[i], &p);
        float v[3] = {0};
        bool has[3] = {false, false, false};
        if (pseudo) {
            has[0] = has[1] = ok && p.has_pseudo;
            v[0] = p.pseudo_phase;
            v[1] = p.pseudo_amplitude;
        } else {
            has[0] = ok;
            has[1] = ok && p.anchored && p.size == 6;
            has[2] = ok && p.anchored;
            v[0] = p.cp.amplitude;
            v[1] = p.cp.theta;
            v[2] = p.cp.phi2;
        }
        for (uint32_t e = 0; e < ne; ++e) {
            ((float*)el[e].data)[i] = has[e] ? v[e] : 0.0f;
            if (!has[e]) vial_val_set_missing(&el[e], i, k->alloc);
        }
    }
    *out = (vial_val_t){.dtype = VIAL_DT_TUPLE, .elems = el, .num_elems = ne};
    return true;
}

// contacts(a, b, surface_distance, cutoff, bond_separation): per frame, of each set of a and each of b, whether two of
// their particles touch (md_contact_query_eval): their van der Waals surfaces within surface_distance, 1 Å by default, or
// their centres within cutoff; with the dimensions of a then of b; of a with itself without b. Two sets joined by a path
// of at most bond_separation bonds, 4 by default, are in no contact. The queries are kept by their sets.
static bool k_contacts(vial_kctx_t* k, const bargs_t* ba, vial_val_t* out) {
    const vial_val_t* a = arg(ba, "a", 0);
    const vial_val_t* b = arg(ba, "b", 1);
    const vial_val_t* surf = arg(ba, "surface_distance", 2);
    const vial_val_t* cut = arg(ba, "cutoff", 3);
    const vial_val_t* sep = arg(ba, "bond_separation", 4);
    const md_system_t* sys = k->in->msys;
    const vial_frame_t* fr = k->in->frame;
    if (!sys || !fr) return vial_rt_fail(k, "R0103", "contacts reads a frame of the system");
    if (!a || a->dtype != VIAL_DT_SET || !a->sets) return vial_rt_fail(k, "R0103", "contacts takes sets");
    const bool self = !b || b->dtype == VIAL_DT_NONE;
    if (!self && (b->dtype != VIAL_DT_SET || !b->sets)) return vial_rt_fail(k, "R0103", "contacts takes sets");
    // Between the van der Waals surfaces of the particles by default, 1 Å apart; between their centres with cutoff=
    const bool centres = cut && cut->data;
    const float cutoff = centres ? (float)num_at(cut, 0) : surf && surf->data ? (float)num_at(surf, 0) : 1.0f;
    const uint32_t bond_sep = sep && sep->data ? (uint32_t)MD_MAX(0.0, num_at(sep, 0)) : 4u;
    const vial_sets_t* sa = a->sets;
    const vial_sets_t* sb = self ? a->sets : b->sets;
    const uint32_t na = sa->count, nb = sb->count;

    // The query of these sets, made once
    uint64_t key = md_hash64(sa->offset, ((size_t)na + 1) * sizeof(uint32_t), 0x9E3779B97F4A7C15ull);
    key = md_hash64(sa->idx, (size_t)sa->offset[na] * sizeof(uint32_t), key);
    if (!self) {
        key = md_hash64(sb->offset, ((size_t)nb + 1) * sizeof(uint32_t), key ^ 1);
        key = md_hash64(sb->idx, (size_t)sb->offset[nb] * sizeof(uint32_t), key);
    }
    key = md_hash64(&cutoff, sizeof(cutoff), key ^ ((uint64_t)bond_sep << 32) ^ (uint64_t)self ^ ((uint64_t)centres << 1));
    vial_interp_t* in = k->in;
    md_contact_query_t* q = NULL;
    for (size_t i = 0; i < md_array_size(in->contacts.keys) && !q; ++i) if (in->contacts.keys[i] == key) q = in->contacts.queries[i];
    if (!q) {
        md_allocator_i* heap = md_get_heap_allocator();
        md_bitset_t* ga = md_alloc(k->alloc, ((size_t)na + 1) * sizeof(md_bitset_t));
        md_bitset_t* gb = self ? NULL : md_alloc(k->alloc, ((size_t)nb + 1) * sizeof(md_bitset_t));
        for (uint32_t i = 0; i < na; ++i) ga[i] = md_bitset_from_indices(vial_sets_items(sa, i), vial_sets_size(sa, i), k->alloc);
        for (uint32_t i = 0; gb && i < nb; ++i) gb[i] = md_bitset_from_indices(vial_sets_items(sb, i), vial_sets_size(sb, i), k->alloc);
        const md_contact_desc_t desc = {
            .group_a = ga, .num_a = na, .group_b = gb, .num_b = self ? 0 : nb,
            .criterion = centres ? MD_CONTACT_CRITERION_DISTANCE : MD_CONTACT_CRITERION_RADII, .cutoff = cutoff,
            .bond_separation = bond_sep,
        };
        q = md_alloc(heap, sizeof(md_contact_query_t));
        memset(q, 0, sizeof(*q));
        if (!md_contact_query_init(q, &desc, sys, heap)) {
            md_free(heap, q, sizeof(md_contact_query_t));
            return vial_rt_fail(k, "R0103", "the contacts could not be prepared");
        }
        md_array_push(in->contacts.keys, key, heap);
        md_array_push(in->contacts.queries, q, heap);
    }

    uint32_t dims[VIAL_MAX_DIMS];
    uint8_t nd = 0;
    if (a->ndim) dims[nd++] = na;
    if (self ? a->ndim : b->ndim) dims[nd++] = nb;
    vial_val_t o;
    if (!vial_k_make_zero(k, VIAL_DT_BOOL, nd, dims, &o)) return false;
    md_system_state_t state = {.num_atoms = fr->num_atoms, .xyz = (md_float3_t*)fr->xyz, .unitcell = fr->cell, .alloc = k->alloc};
    md_contact_set_t cs = {0};
    if (!md_contact_query_eval(&cs, q, &state, k->alloc)) return vial_rt_fail(k, "R0103", "the contacts could not be evaluated");
    uint8_t* m = (uint8_t*)o.data;
    for (size_t c = 0; c < cs.count; ++c) {
        const uint32_t i = cs.i[c], j = cs.j[c];
        if (i >= na || j >= nb) continue;
        m[(size_t)i * nb + j] = 1;
        if (self) m[(size_t)j * nb + i] = 1;
    }
    *out = o;
    return true;
}

// ### POINT CLOUDS ###

// volume(cloud, samples=None, sigma=None): the cloud's volume (md_point_cloud.h) on a grid of samples per Å over its
// box, as sdf() and density() work theirs out, smoothed by sigma; by default the cloud's own. Of what the run added:
// the cloud is its accumulator's, which this interpreter holds once its sweep has ended.
static bool k_volume(vial_kctx_t* k, vial_val_t* out) {
    const md_point_cloud_t* pc = NULL;
    md_point_cloud_volume_desc_t desc;
    if (!vial_volume_op(k->in, (uint32_t)(k->op - k->in->ir->ops), &pc, &desc)) {
        return vial_rt_fail(k, "R0103", "`volume` is made of the points a volume added over the frames, which this evaluation does not hold");
    }
    const size_t nv = md_point_cloud_volume(NULL, 0, NULL, pc, &desc);
    if (!nv) return vial_rt_fail(k, "R0103", "a point cloud that makes no volume");
    if (!vial_k_room(k, nv)) return false;
    const uint32_t dims[3] = {desc.dims[0] ? desc.dims[0] : pc->dims[0], desc.dims[1] ? desc.dims[1] : pc->dims[1], desc.dims[2] ? desc.dims[2] : pc->dims[2]};
    vial_val_t o;
    if (!vial_k_make_zero(k, VIAL_DT_FLOAT, 3, dims, &o)) return false;
    if (md_point_cloud_volume((float*)o.data, nv, NULL, pc, &desc) != nv) return vial_rt_fail(k, "R0105", "a volume of %zu voxels could not be made", nv);
    *out = o;
    return true;
}

// ### DISPATCH ###

bool vial_k_builtin(vial_kctx_t* k, const char* name, const vial_val_t* const* args, const md_str_t* names, uint32_t n, vial_val_t* out) {
    bargs_t ba = {.v = args, .names = names, .n = n};
    // The first letter first: most names differ there, and a mapped call dispatches once per element
    #define IS(s) (name[0] == (s)[0] && strcmp(name, s) == 0)
    if (IS("xyz")) return vial_k_positions(k, arg(&ba, "s", 0), out);   // s.xyz
    if (IS("com")) return k_com(k, arg(&ba, "s", 0), arg(&ba, "weights", 1), out);
    if (IS("weight")) return k_weight(k, arg(&ba, "p", 0), arg(&ba, "weights", 1), out);
    if (IS("displacement")) return k_displacement(k, arg(&ba, "a", 0), arg(&ba, "b", 1), out);
    if (IS("angle")) return k_angle(k, &ba, 3, out);
    if (IS("dihedral")) return k_angle(k, &ba, 4, out);
    if (IS("backbone_angles")) return k_backbone_angles(k, arg(&ba, "r", 0), out);
    if (IS("pucker")) return k_pucker(k, arg(&ba, "r", 0), false, out);
    if (IS("contacts")) return k_contacts(k, &ba, out);
    if (IS("pseudorotation")) return k_pucker(k, arg(&ba, "r", 0), true, out);
    if (IS("closest_pair") || IS("farthest_pair")) {
        const vial_val_t* a[3] = {arg(&ba, "p", 0), arg(&ba, "q", 1), arg(&ba, "distinct", 2)};
        if (!a[0] || !a[1]) return vial_rt_fail(k, "R0103", "%s takes p and q", name);
        k->map_index = -1;
        return mapped(k, a, (const uint8_t[]){VX_KIND_POINTS, VX_KIND_POINTS, VX_KIND_WHOLE}, 3, IS("closest_pair") ? core_pair_c : core_pair_f, out);
    }
    if (IS("fit")) {
        const vial_val_t* a[4] = {arg(&ba, "p", 0), arg(&ba, "ref", 1), arg(&ba, "on", 2), arg(&ba, "weights", 3)};
        return mapped(k, a, (const uint8_t[]){VX_KIND_POINTS, VX_KIND_POINTS, VX_KIND_WHOLE, VX_KIND_WHOLE}, 4, core_fit, out);
    }
    if (IS("within")) return k_within(k, arg(&ba, "r", 0), arg(&ba, "of", 1), out);
    if (IS("eigh")) return k_eigh(k, arg(&ba, "m", 0), out);
    if (IS("trace") || IS("det") || IS("inv") || IS("solve")) return k_linalg(k, name, arg(&ba, "m", 0), arg(&ba, "b", 1), out);
    if (IS("covariance")) {
        const vial_val_t* x = arg(&ba, "x", 0);
        const vial_val_t* axis = arg(&ba, "axis", 1);
        if (x && (x->flags & VIAL_VAL_FRAMES) && axis && axis->dtype == VIAL_DT_STR) {
            // Over frames: the frames are the samples
            if (x->ndim != 2) return vial_rt_fail(k, "R0103", "covariance over frames takes one array of values per frame");
            vial_val_t plain = *x;
            plain.flags &= ~VIAL_VAL_FRAMES;
            return k_covariance(k, &plain, &(vial_val_t){.dtype = VIAL_DT_INT, .data = (int32_t[]){0}}, out);
        }
        return k_covariance(k, x, axis, out);
    }
    if (IS("mcs")) return vial_k_mcs(k, args, names, n, NULL, out);
    if (IS("volume")) return k_volume(k, out);
    if (vial_accum_builtin(name)) return vial_rt_fail(k, "R0103", "`%s` is added up over the frames, at the top level of a script", name);
    if (IS("histogram")) return k_histogram(k, arg(&ba, "x", 0), arg(&ba, "bins", 2), arg(&ba, "range", 3), arg(&ba, "density", 4), out);
    if (IS("smooth")) return k_smooth(k, arg(&ba, "x", 0), arg(&ba, "n", 1), out);
    if (IS("derivative")) return k_derivative(k, arg(&ba, "x", 0), out);
    if (IS("autocorrelation")) return k_autocorrelation(k, arg(&ba, "x", 0), arg(&ba, "max_lag", 1), out);
    if (IS("x") || IS("y") || IS("z")) return k_component(k, args[0], IS("x") ? 0 : IS("y") ? 1 : 2, out);
    if (IS("T")) return k_transpose(k, args[0], out);
    if (IS("reshape")) return k_reshape(k, arg(&ba, "a", 0), out);
    if (IS("flatten")) {
        const vial_val_t* a = arg(&ba, "a", 0);
        vial_val_t o = *a;
        o.ndim = 1;
        o.dims[0] = (uint32_t)vial_val_count(a);
        o.origin = NULL;
        *out = o;
        return true;
    }
    if (IS("linspace")) return k_linspace(k, arg(&ba, "lo", 0), arg(&ba, "hi", 1), arg(&ba, "n", 2), out);
    if (IS("arange")) return k_arange(k, arg(&ba, "lo", 0), arg(&ba, "hi", 1), arg(&ba, "step", 2), out);
    if (IS("eye")) return k_eye(k, arg(&ba, "n", 0), out);
    if (IS("spread")) return k_spread(k, arg(&ba, "values", 0), arg(&ba, "groups", 1), arg(&ba, "combine", 2), out);
    if (IS("bond")) return k_bond(k, &ba, out);
    if (IS("formed") || IS("broken")) return k_bond_changes(k, &ba, IS("formed"), out);
    if (IS("attr")) {
        const vial_val_t* of = arg(&ba, "of", 1);
        return of ? k_attr_of(k, arg(&ba, "path", 0), of, out) : k_attr(k, arg(&ba, "path", 0), out);
    }
    if (IS("mass") || IS("charge") || IS("bfactor") || IS("name") || IS("element") || IS("kind") || IS("type") || IS("hybridization") ||
        IS("aromatic") || IS("metallic") || IS("hydrogens") || IS("formal_charge")) return k_property(k, name, arg(&ba, "s", 0), out);
    if (IS("norm") || IS("normalize")) return k_norm(k, arg(&ba, "v", 0), IS("norm") ? arg(&ba, "axis", 1) : NULL, IS("normalize"), out);
    if (IS("dot") || IS("cross")) return k_dot_cross(k, arg(&ba, "u", 0), arg(&ba, "v", 1), IS("cross"), out);
    if (IS("sum") || IS("mean") || IS("std") || IS("var") || IS("any") || IS("all") || IS("argmin") || IS("argmax") ||
        IS("prod") || IS("median") || IS("percentile") || ((IS("min") || IS("max")) && !arg(&ba, "b", 1))) {
        const red_t r = IS("sum") ? R_SUM : IS("mean") ? R_MEAN : IS("std") ? R_STD : IS("var") ? R_VAR : IS("any") ? R_ANY :
                        IS("all") ? R_ALL : IS("argmin") ? R_ARGMIN : IS("argmax") ? R_ARGMAX : IS("min") ? R_MIN : IS("max") ? R_MAX :
                        IS("prod") ? R_PROD : IS("median") ? R_MEDIAN : R_PERCENTILE;
        // percentile(a, q, axis=, by=): q comes second, so axis and by move one along
        const uint32_t shift = r == R_PERCENTILE ? 1 : 0;
        double q = 0.0;
        if (r == R_PERCENTILE) {
            const vial_val_t* qv = arg(&ba, "q", 1);
            if (!qv || !is_num(qv->dtype) || vial_val_count(qv) != 1) return vial_rt_fail(k, "R0103", "percentile takes one q, 0 to 100");
            q = num_at(qv, 0);
            if (!(q >= 0.0 && q <= 100.0)) return vial_rt_fail(k, "R0103", "percentile's q is 0 to 100");
        }
        if (arg(&ba, "by", 99)) return k_reduce_by(k, r, arg(&ba, "a", 0), arg(&ba, "by", 99), q, out);
        return k_reduce(k, r, arg(&ba, "a", 0), arg(&ba, "axis", 1 + shift), q, out);
    }
    if (IS("min") || IS("max")) {
        const vial_val_t* xs[2] = {arg(&ba, "a", 0), arg(&ba, "b", 1)};
        return k_elementwise(k, name, xs, 2, out);
    }
    if (IS("abs") || IS("floor") || IS("ceil") || IS("round") || IS("sqrt") || IS("exp") || IS("log") || IS("log10") ||
        IS("sin") || IS("cos") || IS("tan") || IS("asin") || IS("acos") || IS("atan")) {
        return k_math1(k, name, arg(&ba, "x", 0), out);
    }
    if (IS("atan2")) { const vial_val_t* xs[2] = {arg(&ba, "y", 0), arg(&ba, "x", 1)}; return k_elementwise(k, name, xs, 2, out); }
    if (IS("clip")) { const vial_val_t* xs[3] = {arg(&ba, "x", 0), arg(&ba, "lo", 1), arg(&ba, "hi", 2)}; return k_elementwise(k, name, xs, 3, out); }
    if (IS("where")) {
        const vial_val_t* xs[3] = {arg(&ba, "c", 0), arg(&ba, "a", 1), arg(&ba, "b", 2)};
        if (!xs[0] || !xs[1] || !xs[2]) return vial_rt_fail(k, "R0103", "where takes three arguments");
        return k_elementwise(k, name, xs, 3, out);
    }
    if (IS("unitless") || IS("float") || IS("int")) return vial_k_convert(k, arg(&ba, "x", 0), k->type->dtype, out);
    if (IS("len")) {
        const vial_val_t* a = arg(&ba, "a", 0);
        const int32_t v = a->dtype == VIAL_DT_SET && a->ndim == 0 ? (int32_t)vial_sets_size(a->sets, 0) : a->ndim ? (int32_t)a->dims[0] : 1;
        *out = vial_val_int(v, k->alloc);
        return true;
    }
    if (IS("count")) {
        const vial_val_t* s = arg(&ba, "s", 0);
        if (!s || s->dtype != VIAL_DT_SET) return vial_rt_fail(k, "R0103", "count takes sets");
        vial_val_t o; if (!vial_k_make(k, VIAL_DT_INT, s->ndim, s->dims, &o)) return false;
        const size_t c = s->ndim ? vial_val_count(s) : 1;
        for (size_t i = 0; i < c; ++i) ((int32_t*)o.data)[i] = (int32_t)vial_sets_size(s->sets, (uint32_t)i);
        *out = o;
        return true;
    }
    if (IS("shown")) { *out = *arg(&ba, "x", 0); return true; }
    if (IS("marker") || IS("line") || IS("arrow") || IS("sphere") || IS("arc") || IS("disk") || IS("text") || IS("highlight")) {
        return k_primitive(k, name, &ba, out);
    }
    if (IS("range")) return k_range(k, &ba, out);
    if (IS("zeros")) return k_fill(k, 0.0, out);
    if (IS("ones")) return k_fill(k, 1.0, out);
    if (IS("full")) { const vial_val_t* v = arg(&ba, "value", 1); return k_fill(k, v ? num_at(v, 0) : 0.0, out); }
    if (IS("zeros_like")) return k_like(k, arg(&ba, "x", 0), 0.0, out);
    if (IS("ones_like")) return k_like(k, arg(&ba, "x", 0), 1.0, out);
    if (IS("concatenate")) return k_concatenate(k, arg(&ba, "arrays", 0), arg(&ba, "axis", 1), out);
    if (IS("missing_where")) return k_missing_where(k, arg(&ba, "c", 0), arg(&ba, "x", 1), out);
    if (IS("valid")) return k_valid(k, arg(&ba, "x", 0), out);
    if (IS("filled")) return k_filled(k, arg(&ba, "x", 0), arg(&ba, "v", 1), out);
    if (IS("diff")) return k_diff(k, arg(&ba, "a", 0), arg(&ba, "axis", 1), out);
    if (IS("cumsum") || IS("sort") || IS("argsort")) return k_along(k, name, arg(&ba, "a", 0), arg(&ba, "axis", 1), out);
    if (IS("frame")) {
        if (!k->in->frame) return vial_rt_fail(k, "R0103", "frame() needs a frame");
        *out = vial_val_int((int32_t)k->in->frame->index, k->alloc);
        return true;
    }
    if (IS("time")) {
        if (!k->in->frame) return vial_rt_fail(k, "R0103", "time() needs a frame");
        *out = vial_val_float64(k->in->frame->time, k->alloc);
        return true;
    }
    if (IS("shape")) {
        const vial_val_t* a = arg(&ba, "a", 0);
        vial_val_t* el = md_alloc(k->alloc, (a->ndim ? a->ndim : 1) * sizeof(vial_val_t));
        for (uint8_t d = 0; d < a->ndim; ++d) el[d] = vial_val_int((int32_t)a->dims[d], k->alloc);
        *out = (vial_val_t){.dtype = VIAL_DT_TUPLE, .elems = el, .num_elems = a->ndim};
        return true;
    }
    if (IS("particle") && n == 1 && !names[0].len && args[0]->dtype != VIAL_DT_SET) {
        // The particles an array runs over
        if (!args[0]->origin) return vial_rt_fail(k, "R0103", "the particles of an array not computed from positions");
        vial_sets_t* s = vial_sets_pick(args[0]->origin, (uint32_t[]){0}, 1, k->alloc);
        s->single = true;
        *out = vial_val_sets(s);
        return true;
    }
    {
        uint8_t pk;
        if (level_of(name, &pk) != VIAL_LEVEL_NONE || IS("protein") || IS("nucleic") || IS("water") || IS("ion") || IS("lipid") ||
            IS("backbone") || IS("sidechain") || IS("nucleobase") || IS("nucleoside") || IS("system")) {
            return k_select(k, name, &ba, out);
        }
    }
    #undef IS
    return vial_rt_fail(k, "R0103", "%s is not evaluated yet", name);
}
