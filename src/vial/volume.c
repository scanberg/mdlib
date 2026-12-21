// Volumes: sdf() and density() (volume.h)

#include "accum.h"
#include "builtins.h"

#include <md_system.h>
#include <md_element.h>
#include <core/md_geom.h>
#include <md_mcs.h>
#include <core/md_unitcell.h>
#include <core/md_spatial_acc.h>
#include <core/md_os.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_common.h>
#include <core/md_vec_math.h>

#include <float.h>
#include <math.h>
#include <string.h>

bool vial_k_positions(vial_kctx_t* k, const vial_val_t* s, vial_val_t* out);

// ### CORRESPONDENCE ###

// Whether two structures are alike: as many particles, of the same elements, or names where an element is not known
static bool alike_structures(const md_system_t* sys, const uint32_t* a, const uint32_t* b, uint32_t n) {
    for (uint32_t i = 0; i < n; ++i) {
        if (a[i] >= sys->atom.count || b[i] >= sys->atom.count) return false;
        const md_atomic_number_t za = md_atom_atomic_number(&sys->atom, a[i]), zb = md_atom_atomic_number(&sys->atom, b[i]);
        if ((za && zb) ? za != zb : !md_str_eq(md_atom_name(&sys->atom, a[i]), md_atom_name(&sys->atom, b[i]))) return false;
    }
    return true;
}

// The position of atom in an ascending set, or -1
static int pos_in(const uint32_t* items, uint32_t n, int32_t atom) {
    uint32_t lo = 0, hi = n;
    while (lo < hi) { const uint32_t mid = (lo + hi) / 2; if ((int32_t)items[mid] < atom) lo = mid + 1; else hi = mid; }
    return lo < n && (int32_t)items[lo] == atom ? (int)lo : -1;
}

// One structure's mapping onto the first, as positions: col_of[p] for each particle position p of the first is the
// position in the structure that plays its part, or -1. Shared by alike structures.
typedef struct mcs_map_t {
    uint32_t    first_of;   // the structure it was found on
    int32_t*    col_of;     // [n0]
    size_t      pairs, heavy;
    bool        incomplete;
} mcs_map_t;

bool vial_mcs(vial_mcs_t* out, const md_system_t* sys, const vial_sets_t* st, bool by_name, const float* xyz, md_allocator_i* alloc) {
    memset(out, 0, sizeof(*out));
    if (!sys || !st || !st->count) return false;
    const uint32_t k = st->count, n0 = vial_sets_size(st, 0);
    const uint32_t* first = vial_sets_items(st, 0);
    mcs_map_t* maps = md_alloc(alloc, k * sizeof(mcs_map_t));
    uint32_t num_maps = 0;
    uint32_t* map_of = md_alloc(alloc, k * sizeof(uint32_t));
    uint8_t* in_all = md_alloc(alloc, (n0 ? n0 : 1));
    memset(in_all, 1, n0);
    for (uint32_t i = 0; i < k; ++i) {
        const uint32_t n = vial_sets_size(st, i);
        const uint32_t* items = vial_sets_items(st, i);
        // An alike structure already mapped: the same positions
        uint32_t m = UINT32_MAX;
        for (uint32_t q = 0; q < num_maps && m == UINT32_MAX; ++q) {
            const uint32_t f = maps[q].first_of;
            if (vial_sets_size(st, f) == n && alike_structures(sys, vial_sets_items(st, f), items, n)) m = q;
        }
        if (m == UINT32_MAX) {
            const md_mcs_desc_t d = {
                .a = {.sys = sys, .atoms = (const int32_t*)first, .count = n0, .xyz = (const md_float3_t*)xyz},
                .b = {.sys = sys, .atoms = (const int32_t*)items, .count = n, .xyz = (const md_float3_t*)xyz},
                .flags = by_name ? MD_MCS_FLAG_BY_NAME : 0,
            };
            md_mcs_result_t r;
            if (!md_mcs(&r, &d, md_get_heap_allocator())) return false;
            mcs_map_t* mp = &maps[num_maps];
            mp->first_of = i;
            mp->col_of = md_alloc(alloc, (n0 ? n0 : 1) * sizeof(int32_t));
            for (uint32_t p = 0; p < n0; ++p) mp->col_of[p] = -1;
            for (size_t j = 0; j < r.count; ++j) {
                const int pa = pos_in(first, n0, r.a[j]), pb = pos_in(items, n, r.b[j]);
                if (pa >= 0 && pb >= 0) mp->col_of[pa] = pb;
            }
            mp->pairs = r.count;
            mp->heavy = r.a_heavy < r.b_heavy ? r.a_heavy : r.b_heavy;
            mp->incomplete = r.incomplete;
            if (i == 0) out->first_heavy = r.a_heavy;
            md_mcs_result_free(&r);
            m = num_maps++;
            if (i && (!out->least_at || mp->pairs < out->least_common)) { out->least_at = i + 1; out->least_common = mp->pairs; out->least_heavy = mp->heavy; }
            out->incomplete = out->incomplete || mp->incomplete;
        }
        map_of[i] = m;
        for (uint32_t p = 0; p < n0; ++p) if (maps[m].col_of[p] < 0) in_all[p] = 0;
    }
    // The columns: the first's particles every structure has a part for, ascending; then each row
    uint32_t w = 0;
    for (uint32_t p = 0; p < n0; ++p) w += in_all[p];
    int32_t* flat = md_alloc(alloc, ((size_t)k * w + 1) * sizeof(int32_t));
    for (uint32_t i = 0; i < k; ++i) {
        const uint32_t* items = vial_sets_items(st, i);
        const mcs_map_t* mp = &maps[map_of[i]];
        uint32_t c = 0;
        for (uint32_t p = 0; p < n0; ++p) if (in_all[p]) flat[(size_t)i * w + c++] = (int32_t)items[mp->col_of[p]];
    }
    out->rows = vial_sets_particles(flat, k * w, alloc);
    out->k = k;
    out->width = w;
    return true;
}

bool vial_k_mcs(vial_kctx_t* k, const vial_val_t* const* args, const md_str_t* names, uint32_t n, const float* xyz, vial_val_t* out) {
    // Every positional argument is structures; match= and least= are named
    const vial_sets_t* parts[64];
    uint32_t np = 0;
    const vial_val_t* by = NULL;
    for (uint32_t i = 0; i < n; ++i) {
        if (names && names[i].len) { if (md_str_eq(names[i], MD_STR_LIT("match"))) by = args[i]; continue; }
        if (!args[i] || args[i]->dtype != VIAL_DT_SET || !args[i]->sets || !args[i]->sets->count) return vial_rt_fail(k, "R0103", "mcs takes sets, or arrays of sets");
        if (np < 64) parts[np++] = args[i]->sets;
    }
    if (!np) return vial_rt_fail(k, "R0103", "mcs takes at least one structure");
    const vial_sets_t* st = np == 1 ? parts[0] : vial_sets_concat(parts, np, k->alloc);
    const bool by_name = by && by->dtype == VIAL_DT_STR && by->data && md_str_eq(*(const md_str_t*)by->data, MD_STR_LIT("name"));
    vial_mcs_t m;
    if (!vial_mcs(&m, k->in->msys, st, by_name, xyz, k->alloc)) return vial_rt_fail(k, "R0103", "mcs: a structure is too large to search");
    *out = vial_val_sets(m.rows);
    out->ndim = 2;
    out->dims[0] = m.k;
    out->dims[1] = m.width;
    return true;
}

bool vial_volume_builtin(const char* name) {
    return name && (!strcmp(name, "sdf") || !strcmp(name, "density"));
}

double vial_volume_grid(const double len[3], double samples, uint32_t dims[3], bool* coarser) {
    bool c = false;
    double s = samples > 0.0 ? samples : VIAL_VOLUME_SAMPLES;
    for (int it = 0; it < 64; ++it) {
        uint64_t total = 1;
        for (int a = 0; a < 3; ++a) {
            // A length a whole number of steps long is that many voxels, not one more for the rounding of the product:
            // samples= written as 128 / 12 is a float
            double v = ceil(len[a] * s * (1.0 - 1.0e-6));
            if (!(v >= 1.0)) v = 1.0;
            if (v > 1.0e6) v = 1.0e6;
            const uint64_t d = ((uint64_t)v + 7) & ~(uint64_t)7;
            dims[a] = (uint32_t)d;
            total *= d;
        }
        if (total <= VIAL_VOLUME_MAX_VOXELS) break;
        s *= cbrt((double)VIAL_VOLUME_MAX_VOXELS / (double)total) * 0.999;
        c = true;
    }
    if (coarser) *coarser = c;
    return s;
}

// ### ARGUMENTS ###

// Three numbers: one for all three, a tuple of three, or float[3]
static bool three(const vial_val_t* v, double out[3]) {
    if (!v) return false;
    if (v->dtype == VIAL_DT_TUPLE) {
        if (v->num_elems != 3) return false;
        for (int a = 0; a < 3; ++a) {
            if (!vial_arg_is_num(&v->elems[a]) || vial_val_count(&v->elems[a]) != 1) return false;
            out[a] = vial_arg_num(&v->elems[a], 0);
        }
        return true;
    }
    if (!vial_arg_is_num(v)) return false;
    const size_t c = vial_val_count(v);
    if (c == 1) { out[0] = out[1] = out[2] = vial_arg_num(v, 0); return true; }
    if (c != 3) return false;
    for (int a = 0; a < 3; ++a) out[a] = vial_arg_num(v, a);
    return true;
}

// A box: a tuple (lo, hi) of three numbers each, or float[2][3]
static bool box_of(const vial_val_t* v, double lo[3], double hi[3]) {
    if (!v) return false;
    if (v->dtype == VIAL_DT_TUPLE) return v->num_elems == 2 && three(&v->elems[0], lo) && three(&v->elems[1], hi);
    if (!vial_arg_is_num(v) || vial_val_count(v) != 6) return false;
    for (int a = 0; a < 3; ++a) { lo[a] = vial_arg_num(v, a); hi[a] = vial_arg_num(v, 3 + a); }
    return true;
}

// ### SUMS ###

// An integer added from any thread: two's complement, so a negative share (a charge) adds as it should
static bool has_cell(const md_unitcell_t* cell) {
    return (md_unitcell_flags(cell) & (MD_UNITCELL_ORTHO | MD_UNITCELL_TRICLINIC)) != 0;
}

static double cell_volume(const md_unitcell_t* cell) {
    return has_cell(cell) ? fabs(cell->x * cell->y * cell->z) : 0.0;
}

// ### SETTING UP ###

static int cmp_u32(const void* a, const void* b) {
    const uint32_t x = *(const uint32_t*)a, y = *(const uint32_t*)b;
    return (x > y) - (x < y);
}

// The positions and masses of particles idx[n] of xyz, as v1 weighs a structure
static void gather(md_float4_t* out, const float* xyz, size_t num_atoms, const uint32_t* idx, uint32_t n, const md_system_t* sys) {
    for (uint32_t i = 0; i < n; ++i) {
        const uint32_t p = idx[i];
        const float* q = p < num_atoms ? xyz + 3 * (size_t)p : NULL;
        const float m = sys && p < sys->atom.count ? md_atom_mass(&sys->atom, p) : 1.0f;
        out[i] = q ? md_float4_set(q[0], q[1], q[2], m > 0.0f ? m : 1.0f) : md_float4_set(0, 0, 0, 0);
    }
}

// One kind's structures from its argument: one set, an array of sets alike, or set[k][w] paired by column
static bool kind_from(vial_kctx_t* k, vial_sdf_kind_t* kind, const vial_val_t* v, md_allocator_i* alloc) {
    memset(kind, 0, sizeof(*kind));
    kind->R = md_float3x3_ident();
    if (!v || v->dtype != VIAL_DT_SET || !v->sets || !v->sets->count) return vial_rt_fail(k, "R0103", "sdf takes a set, an array of sets or set[k][w] of structures");
    const vial_sets_t* s = v->sets;
    if (v->ndim == 2) {
        kind->count = v->dims[0];
        kind->n = v->dims[1];
        if ((size_t)kind->count * kind->n != s->count) return vial_rt_fail(k, "R0103", "set[k][w] that does not hold k * w sets");
        kind->atoms = md_alloc(alloc, ((size_t)s->count + 1) * sizeof(uint32_t));
        for (uint32_t i = 0; i < s->count; ++i) {
            if (vial_sets_size(s, i) != 1) return vial_rt_fail(k, "R0103", "the structures of sdf as set[k][w] are of one particle each");
            kind->atoms[i] = vial_sets_items(s, i)[0];
        }
    } else {
        kind->count = s->count;
        kind->n = vial_sets_size(s, 0);
        kind->atoms = md_alloc(alloc, ((size_t)kind->count * kind->n + 1) * sizeof(uint32_t));
        for (uint32_t i = 0; i < s->count; ++i) {
            if (vial_sets_size(s, i) != kind->n) return vial_rt_fail(k, "R0103", "the structures of sdf have different sizes");
            memcpy(kind->atoms + (size_t)i * kind->n, vial_sets_items(s, i), kind->n * sizeof(uint32_t));
        }
    }
    if (!kind->n) return vial_rt_fail(k, "R0103", "the structures of sdf are empty");
    kind->own = md_alloc(alloc, ((size_t)kind->count * kind->n + 1) * sizeof(uint32_t));
    memcpy(kind->own, kind->atoms, (size_t)kind->count * kind->n * sizeof(uint32_t));
    for (uint32_t i = 0; i < kind->count; ++i) qsort(kind->own + (size_t)i * kind->n, kind->n, sizeof(uint32_t), cmp_u32);
    return true;
}

// A kind's reference: ref= (its positions in the kind's order) or the kind's first structure at frame 0, by mass, in
// mutually consistent images about its own centre, as v1 places it
static bool kind_ref(vial_kctx_t* k, vial_sdf_kind_t* kind, const vial_val_t* ref, const vial_frame_t* first, const md_system_t* sys, md_allocator_i* alloc) {
    kind->ref_xyzw = md_alloc(alloc, kind->n * sizeof(md_float4_t));
    if (!vial_arg_none(ref)) {
        vial_val_t r = *ref;
        if (r.dtype == VIAL_DT_FLOAT64) r = vial_val_as(ref, VIAL_DT_FLOAT, k->alloc);
        if (r.dtype != VIAL_DT_FLOAT || vial_val_count(&r) != 3 * (size_t)kind->n || !r.data) {
            return vial_rt_fail(k, "R0103", "ref= has the positions of one structure: float[%u][3]", kind->n);
        }
        for (uint32_t i = 0; i < kind->n; ++i) {
            const float* q = (const float*)r.data + 3 * (size_t)i;
            const float m = sys && kind->atoms[i] < sys->atom.count ? md_atom_mass(&sys->atom, kind->atoms[i]) : 1.0f;
            kind->ref_xyzw[i] = md_float4_set(q[0], q[1], q[2], m > 0.0f ? m : 1.0f);
        }
    } else {
        if (!first || !first->xyz) return vial_rt_fail(k, "R0104", "sdf fits onto frame 0, which the run does not have");
        gather(kind->ref_xyzw, first->xyz, first->num_atoms, kind->atoms, kind->n, sys);
    }
    const md_unitcell_t cell = first ? first->cell : md_unitcell_none();
    md_geom_deperiodize_self(kind->ref_xyzw, kind->n, &cell, &kind->ref_com);
    return true;
}

// The structures and their reference: one kind, fitted particle by particle, in the reference's principal axes
static bool sdf_structures(vial_kctx_t* k, vial_volume_t* vol, const vial_val_t* st, const vial_val_t* ref, const vial_frame_t* first,
                           md_allocator_i* alloc) {
    const md_system_t* sys = k->in->msys;
    vol->sys = sys;
    vol->num_kinds = 1;
    vol->kinds = md_alloc(alloc, sizeof(vial_sdf_kind_t));
    vial_sdf_kind_t* kind = &vol->kinds[0];
    if (!kind_from(k, kind, st, alloc)) return false;
    if (!kind_ref(k, kind, ref, first, sys, alloc)) return false;
    vol->num_structures = kind->count;
    vol->max_n = kind->n;
    const md_float3x3_eigen_t eig = md_float3x3_eigen(md_float3x3_covariance_matrix_float4(kind->ref_xyzw, 0, kind->n, kind->ref_com));
    vol->axes = md_float3x3_transpose(eig.vectors);
    return true;
}

// One frame's points, as it added them: written once, by the thread that added the frame
typedef struct vial_volume_frame_t {
    md_array(uint32_t)  codes;
    md_array(float)     weights;        // with VIAL_WEIGH_POINTS
    uint32_t            added;
    double              bulk;           // the target's weight over the cell's volume, NaN without a cell
    double              cell[9];        // over a cell: the frame's
    bool                set;            // the frame was added
    double              radii;          // one group of none: the van der Waals radii of the particles of its points known
    uint64_t            radii_n;        // ... and how many they are
} vial_volume_frame_t;

// The groups of a volume's points, and how they weigh. A target that is a set is grouped by element, or by element and
// mass with weights='mass' (each group weighing its mass), over the set's particles when the set is known before the
// frames, else over the system's; at most 256 groups, else one. weights= of numbers, known only per frame, and
// weights='mass' in one group, weigh each point.
static bool volume_groups(vial_kctx_t* k, vial_volume_t* vol, const vial_args_t* a, bool sdf, md_allocator_i* alloc) {
    const md_system_t* sys = k->in ? k->in->msys : NULL;
    const int ti = vial_arg_index(a, sdf ? "target" : "points", sdf ? 1 : 0);
    const int wi = vial_arg_index(a, "weights", sdf ? 5 : 3);
    // By the arguments' types: their values are there only when known before the frames
    const vial_ir_t* ir = k->in ? k->in->ir : NULL;
    const vial_ssa_t ws = wi >= 0 && ir && k->op ? ir->args[k->op->arg_beg + (uint32_t)wi] : 0;
    const uint8_t wdt = ws ? ir->values[ws].type.dtype : VIAL_DT_NONE;
    const bool mass = wdt == VIAL_DT_STR;                       // weights='mass'
    const bool numbers = wdt != VIAL_DT_NONE && !mass;          // a number per point, at each frame
    vol->num_groups = 1;
    vol->group_weights[0] = 1.0;
    vol->group_of = NULL;
    vol->radii_sys = sys;
    vol->weigh = (numbers || mass) ? VIAL_WEIGH_POINTS : VIAL_WEIGH_GROUPS;
    const vial_ssa_t ts = ti >= 0 && ir && k->op ? ir->args[k->op->arg_beg + (uint32_t)ti] : 0;
    if (!sys || !ts || ir->values[ts].type.dtype != VIAL_DT_SET || !sys->atom.count) return true;
    // The particles the target may hold
    const vial_val_t* tv = a->v[ti];
    const uint32_t* items = NULL;
    size_t count = sys->atom.count;
    if (tv && tv->dtype == VIAL_DT_SET && tv->sets && tv->sets->count == 1) {
        items = vial_sets_items(tv->sets, 0);
        count = vial_sets_size(tv->sets, 0);
    }
    uint8_t* group_of = md_alloc(alloc, sys->atom.count);
    if (!group_of) return vial_rt_fail(k, "R0105", "a volume's groups do not fit in memory");
    md_memset(group_of, 0, sys->atom.count);
    uint32_t ng = 0;
    for (size_t i = 0; i < count; ++i) {
        const uint32_t p = items ? items[i] : (uint32_t)i;
        if (p >= sys->atom.count) continue;
        const md_atomic_number_t z = md_atom_atomic_number(&sys->atom, p);
        const double m = mass ? md_atom_mass(&sys->atom, p) : 1.0;
        uint32_t g = 0;
        while (g < ng && !(vol->group_z[g] == z && vol->group_weights[g] == m)) ++g;
        if (g == ng) {
            if (ng == MD_POINT_CLOUD_MAX_GROUPS) {     // too many: one group
                md_free(alloc, group_of, sys->atom.count);
                vol->group_z[0] = 0;
                vol->group_weights[0] = 1.0;
                return true;
            }
            vol->group_z[ng] = (uint8_t)z;
            vol->group_weights[ng] = m;
            ng += 1;
        }
        group_of[p] = (uint8_t)g;
    }
    if (!ng) { md_free(alloc, group_of, sys->atom.count); vol->group_weights[0] = 1.0; return true; }
    vol->num_groups = ng;
    vol->group_of = group_of;
    vol->sys_atoms = sys->atom.count;
    if (mass) vol->weigh = VIAL_WEIGH_GROUPS;
    return true;
}

bool vial_volume_begin(vial_kctx_t* k, vial_volume_t* vol, const char* name, const vial_val_t* const* args, const md_str_t* names,
                       uint32_t n, const vial_frame_t* first, bool add, md_allocator_i* alloc) {
    memset(vol, 0, sizeof(*vol));
    vol->alloc = alloc;
    const vial_args_t a = {args, names, n};
    const bool sdf = !strcmp(name, "sdf");
    const vial_val_t* samples = sdf ? vial_arg(&a, "samples", 3) : vial_arg(&a, "samples", 1);
    const vial_val_t* sigma = sdf ? vial_arg(&a, "sigma", 6) : vial_arg(&a, "sigma", 4);
    const double want = vial_arg_is_num(samples) ? vial_arg_num(samples, 0) : VIAL_VOLUME_SAMPLES;
    if (!(want > 0.0)) return vial_rt_fail(k, "R0103", "samples= is a number of samples per Å, more than 0");
    // Not given: NaN, each group smoothed by its own (group_sigmas, at the end)
    const bool sigma_given = vial_arg_is_num(sigma);
    vol->sigma = sigma_given ? vial_arg_num(sigma, 0) : NAN;
    if (sigma_given && !(vol->sigma >= 0.0)) return vial_rt_fail(k, "R0103", "sigma= is a length, 0 or more");
    double len[3];
    if (sdf) {
        vol->kind = VIAL_VOLUME_SDF;
        const vial_val_t* st = vial_arg(&a, "structures", 0);
        const vial_val_t* ext = vial_arg(&a, "extent", 2);
        const vial_val_t* ref = vial_arg(&a, "ref", 4);
        if (!three(ext, vol->extent) || !(vol->extent[0] > 0.0 && vol->extent[1] > 0.0 && vol->extent[2] > 0.0)) {
            return vial_rt_fail(k, "R0103", "extent= is a length more than 0, or three");
        }
        if (!sdf_structures(k, vol, st, ref, first, alloc)) return false;
        for (int q = 0; q < 3; ++q) {
            len[q] = 2.0 * vol->extent[q];
            vol->origin[q] = -vol->extent[q];
        }
    } else {
        const vial_val_t* box = vial_arg(&a, "box", 2);
        if (!vial_arg_none(box)) {
            vol->kind = VIAL_VOLUME_BOX;
            double hi[3];
            if (!box_of(box, vol->lo, hi)) return vial_rt_fail(k, "R0103", "box= is (lo, hi), each three lengths");
            for (int q = 0; q < 3; ++q) {
                len[q] = hi[q] - vol->lo[q];
                if (!(len[q] > 0.0)) return vial_rt_fail(k, "R0103", "box= has hi above lo along every axis");
                vol->len[q] = len[q];
                vol->origin[q] = vol->lo[q];
            }
        } else {
            vol->kind = VIAL_VOLUME_CELL;
            if (!first || !has_cell(&first->cell)) return vial_rt_fail(k, "R0103", "density over the unit cell needs a cell; give box=");
            float A[3][3];
            md_unitcell_A_extract_float(A, &first->cell);
            for (int q = 0; q < 3; ++q) len[q] = sqrt((double)A[q][0] * A[q][0] + (double)A[q][1] * A[q][1] + (double)A[q][2] * A[q][2]);
        }
    }
    vol->samples = vial_volume_grid(len, want, vol->dims, NULL);
    if (vol->kind == VIAL_VOLUME_CELL) {
        float A[3][3];
        md_unitcell_A_extract_float(A, &first->cell);
        for (int q = 0; q < 3; ++q) for (int c = 0; c < 3; ++c) vol->basis[q][c] = A[q][c] / vol->dims[q];
    } else {
        for (int q = 0; q < 3; ++q) vol->basis[q][q] = len[q] / vol->dims[q];
    }
    if (!add) return true;
    const size_t nv = (size_t)vol->dims[0] * vol->dims[1] * vol->dims[2];
    if (!vial_k_room(k, nv)) return false;
    // The box the points are kept in: the grid's span, half a voxel more each side, so a point that far out still
    // reaches the edge voxels; over a cell, fractional, wrapping, frame 0's cell its axes
    md_point_cloud_box_t* box = &vol->box;
    double span[3];
    if (vol->kind == VIAL_VOLUME_CELL) {
        box->periodic = true;
        for (int q = 0; q < 3; ++q) for (int c = 0; c < 3; ++c) box->axes[q][c] = vol->basis[q][c] * vol->dims[q];
        for (int q = 0; q < 3; ++q) span[q] = len[q];
    } else {
        for (int q = 0; q < 3; ++q) {
            box->origin[q] = vol->origin[q];
            box->axes[q][q] = len[q];
            box->pad[q] = 0.5 / vol->dims[q];
            span[q] = len[q];
        }
    }
    if (!volume_groups(k, vol, &a, sdf, alloc)) return false;
    md_point_cloud_layout(box->bits, vol->num_groups, span);
    vol->num_frames = k->in ? k->in->num_frames : 0;
    const size_t nfp = vol->num_frames > 0 ? (size_t)vol->num_frames : 1;
    vol->frame_points = md_alloc(md_get_heap_allocator(), nfp * sizeof(vial_volume_frame_t));
    if (!vol->frame_points) return vial_rt_fail(k, "R0105", "a volume's points over %lld frames do not fit in memory", (long long)vol->num_frames);
    md_memset(vol->frame_points, 0, nfp * sizeof(vial_volume_frame_t));
    return true;
}

bool vial_volume_like(vial_volume_t* out, const vial_volume_t* vol, md_allocator_i* alloc) {
    *out = *vol;
    out->alloc = alloc;
    // Its kinds, their structures and references, and its groups, are read only: shared with vol, which outlives it
    out->offsets = NULL; out->codes = NULL; out->weights = NULL;
    out->frame_added = NULL; out->frame_bulk = NULL; out->frame_cells = NULL;
    out->value = NULL;
    out->make_value = true;
    md_memset(&out->cloud, 0, sizeof(out->cloud));
    out->added = 0;
    out->bulk = 0.0;
    const size_t nfp = vol->num_frames > 0 ? (size_t)vol->num_frames : 1;
    out->frame_points = md_alloc(md_get_heap_allocator(), nfp * sizeof(vial_volume_frame_t));
    if (!out->frame_points) return false;
    md_memset(out->frame_points, 0, nfp * sizeof(vial_volume_frame_t));
    return true;
}

static void free_frame_points(vial_volume_t* vol) {
    md_allocator_i* heap = md_get_heap_allocator();
    if (!vol->frame_points) return;
    const size_t nfp = vol->num_frames > 0 ? (size_t)vol->num_frames : 1;
    for (size_t f = 0; f < nfp; ++f) {
        md_array_free(vol->frame_points[f].codes, heap);
        md_array_free(vol->frame_points[f].weights, heap);
    }
    md_free(heap, vol->frame_points, nfp * sizeof(vial_volume_frame_t));
    vol->frame_points = NULL;
}

void vial_volume_free(vial_volume_t* vol) {
    if (!vol) return;
    md_allocator_i* heap = md_get_heap_allocator();
    free_frame_points(vol);
    const size_t nf = vol->num_frames > 0 ? (size_t)vol->num_frames : 0;
    const size_t np = vol->offsets ? (size_t)vol->offsets[nf] : 0;
    if (vol->offsets) md_free(heap, vol->offsets, (nf + 1) * sizeof(uint64_t));
    if (vol->codes) md_free(heap, vol->codes, (np ? np : 1) * sizeof(uint32_t));
    if (vol->weights) md_free(heap, vol->weights, (np ? np : 1) * sizeof(float));
    if (vol->frame_added) md_free(heap, vol->frame_added, (nf ? nf : 1) * sizeof(uint32_t));
    if (vol->frame_bulk) md_free(heap, vol->frame_bulk, (nf ? nf : 1) * sizeof(double));
    if (vol->frame_cells) md_free(heap, vol->frame_cells, (nf ? nf : 1) * 9 * sizeof(double));
    if (vol->value) md_free(heap, vol->value, (size_t)vol->dims[0] * vol->dims[1] * vol->dims[2] * sizeof(float));
    md_memset(vol, 0, sizeof(*vol));
}

double vial_volume_bulk(const vial_volume_t* vol) {
    return vol->bulk;
}

const md_point_cloud_t* vial_volume_cloud(const vial_volume_t* vol) {
    return vol && vol->cloud.offsets && (vol->cloud.codes || !vol->offsets[vol->num_frames > 0 ? vol->num_frames : 0]) ? &vol->cloud : NULL;
}

void vial_volume_drop_points(vial_volume_t* vol) {
    if (!vol || !vol->offsets) return;
    md_allocator_i* heap = md_get_heap_allocator();
    const size_t np = (size_t)vol->offsets[vol->num_frames > 0 ? vol->num_frames : 0];
    if (vol->codes) md_free(heap, vol->codes, (np ? np : 1) * sizeof(uint32_t));
    if (vol->weights) md_free(heap, vol->weights, (np ? np : 1) * sizeof(float));
    vol->codes = NULL;
    vol->weights = NULL;
    vol->cloud.codes = NULL;
    vol->cloud.weights = NULL;
}

// ### ADDING A FRAME ###

// Structure s, over the kinds: its kind and its place in it
static const vial_sdf_kind_t* kind_at(const vial_volume_t* vol, uint32_t s, uint32_t* j) {
    for (uint32_t i = 0; i < vol->num_kinds; ++i) {
        if (s < vol->kinds[i].count) { *j = s; return &vol->kinds[i]; }
        s -= vol->kinds[i].count;
    }
    return NULL;
}

const uint32_t* vial_volume_structure(const vial_volume_t* vol, uint32_t s, uint32_t* n) {
    uint32_t j = 0;
    const vial_sdf_kind_t* kind = vol && vol->kind == VIAL_VOLUME_SDF ? kind_at(vol, s, &j) : NULL;
    if (!kind) { *n = 0; return NULL; }
    *n = kind->n;
    return kind->own + (size_t)j * kind->n;
}

// Structure j of a kind fitted at positions xyz: the rotation onto the kind's reference and its centre, in the image
// it arrived in. False when it is too spread over the cell to place.
static bool fit_structure(const vial_sdf_kind_t* kind, uint32_t j, const float* xyz, size_t num_atoms, const md_unitcell_t* cell,
                          const md_system_t* sys, md_float4_t* scratch, md_float3x3_t* R, md_float3_t* com) {
    gather(scratch, xyz, num_atoms, kind->atoms + (size_t)j * kind->n, kind->n, sys);
    const float residual = md_geom_optimal_rotation_pbc(R, com, NULL, kind->ref_xyzw, kind->ref_com, scratch, kind->n, cell, 8, 1.0e-6f);
    // The residual is the margin to an ambiguous choice of images: near half a cell no choice per point represents
    // this copy, so it is left out rather than smeared into the volume in a wrong orientation
    float min_ext = FLT_MAX;
    if (has_cell(cell)) {
        float ext[3];
        md_unitcell_diag_extract_float(ext, cell);
        for (int q = 0; q < 3; ++q) if (ext[q] > 0.0f) min_ext = MD_MIN(min_ext, ext[q]);
    }
    return residual <= 0.25f * min_ext;
}

// The run's frame to the volume's for a structure of a kind fitted by R about com: axes (Rk (R (p - com)) + tk), as
// Q (p - com) + o
static void structure_frame(const vial_volume_t* vol, const vial_sdf_kind_t* kind, md_float3x3_t R, md_float3x3_t* Q, md_float3_t* o) {
    *Q = md_float3x3_mul(vol->axes, md_float3x3_mul(kind->R, R));
    *o = md_float3x3_mul_float3(vol->axes, kind->t);
}

bool vial_volume_pose(const vial_volume_t* vol, uint32_t s, const float* xyz, size_t num_atoms, const md_unitcell_t* cell, md_float4x4_t* out) {
    uint32_t j = 0;
    const vial_sdf_kind_t* kind = vol && vol->kind == VIAL_VOLUME_SDF ? kind_at(vol, s, &j) : NULL;
    if (!kind) return false;
    md_allocator_i* heap = md_get_heap_allocator();
    md_float4_t* scratch = md_alloc(heap, kind->n * sizeof(md_float4_t));
    md_float3x3_t R;
    md_float3_t com;
    const bool ok = fit_structure(kind, j, xyz, num_atoms, cell, vol->sys, scratch, &R, &com);
    md_free(heap, scratch, kind->n * sizeof(md_float4_t));
    if (!ok) return false;
    md_float3x3_t Q;
    md_float3_t o;
    structure_frame(vol, kind, R, &Q, &o);
    const md_float3_t qc = md_float3x3_mul_float3(Q, com);
    *out = md_float4x4_from_float3x3(Q);
    out->elem[3][0] = o.x - qc.x;
    out->elem[3][1] = o.y - qc.y;
    out->elem[3][2] = o.z - qc.z;
    return true;
}

// The points of one frame as they are kept: its own, from the thread adding it
typedef struct frame_buf_t {
    md_array(uint32_t)  codes;
    md_array(float)     weights;
    double              radii;          // vial_volume_frame_t's
    uint64_t            radii_n;
} frame_buf_t;

// Point u of the box, of particle id (UINT32_MAX when not known), weighing w, kept when the box takes it
static inline void keep(frame_buf_t* fb, const vial_volume_t* vol, const double u[3], uint32_t id, float w) {
    if (!md_point_cloud_within(&vol->box, u)) return;
    const uint32_t g = vol->group_of && id < vol->sys_atoms ? vol->group_of[id] : 0;
    md_allocator_i* heap = md_get_heap_allocator();
    md_array_push(fb->codes, md_point_cloud_encode(&vol->box, u, g), heap);
    // One group of none: its smoothing by the radii of the particles its points are of
    if (!vol->group_of && vol->radii_sys && id < vol->radii_sys->atom.count) {
        // Of a particle of no known element: no radius
        const md_atomic_number_t z = md_atom_atomic_number(&vol->radii_sys->atom, id);
        const float r = z ? md_atomic_number_vdw_radius(z) : 0.0f;
        if (r > 0.0f) {
            fb->radii += r;
            fb->radii_n += 1;
        }
    }
    if (vol->weigh == VIAL_WEIGH_POINTS) md_array_push(fb->weights, w, heap);
}

typedef struct sdf_cb_t {
    const vial_volume_t*    vol;
    frame_buf_t*            fb;
    md_float3x3_t           Q;          // the run's frame to the volume's
    md_float3_t             centre;     // where the points come in around
    const uint32_t*         own;        // the structure's particles, ascending, which are not its target
    uint32_t                num_own;
    const uint32_t*         ids;        // each point's particle, or NULL when not known
    const float*            w;          // each point's weight
    double                  inv_span[3];
} sdf_cb_t;

static bool owns(const uint32_t* own, uint32_t n, uint32_t p) {
    uint32_t lo = 0, hi = n;
    while (lo < hi) {
        const uint32_t mid = (lo + hi) / 2;
        if (own[mid] < p) lo = mid + 1;
        else hi = mid;
    }
    return lo < n && own[lo] == p;
}

static void sdf_cb(const uint32_t* idx, const float* x, const float* y, const float* z, size_t num_points, void* user) {
    const sdf_cb_t* c = user;
    const vial_volume_t* vol = c->vol;
    for (size_t i = 0; i < num_points; ++i) {
        const uint32_t pi = idx[i];
        if (c->ids && owns(c->own, c->num_own, c->ids[pi])) continue;
        const float w = c->w[pi];
        if (w == 0.0f) continue;
        const md_float3_t d = {{x[i] - c->centre.x, y[i] - c->centre.y, z[i] - c->centre.z}};
        const md_float3_t l = md_float3x3_mul_float3(c->Q, d);
        const double u[3] = {((double)l.x - vol->origin[0]) * c->inv_span[0], ((double)l.y - vol->origin[1]) * c->inv_span[1],
                             ((double)l.z - vol->origin[2]) * c->inv_span[2]};
        keep(c->fb, vol, u, c->ids ? c->ids[pi] : UINT32_MAX, w);
    }
}

bool vial_volume_add(vial_kctx_t* k, vial_volume_t* vol, const vial_val_t* const* args, const md_str_t* names, uint32_t n) {
    const vial_frame_t* fr = k->in->frame;
    if (!fr || !fr->xyz) return vial_rt_fail(k, "R0103", "a volume adds frames");
    if (!vol->frame_points || fr->index < 0 || fr->index >= vol->num_frames) return vial_rt_fail(k, "R0103", "frame %lld is not of the run", (long long)fr->index);
    const vial_args_t a = {args, names, n};
    const bool sdf = vol->kind == VIAL_VOLUME_SDF;
    const vial_val_t* tv = sdf ? vial_arg(&a, "target", 1) : vial_arg(&a, "points", 0);
    const vial_val_t* wv = sdf ? vial_arg(&a, "weights", 5) : vial_arg(&a, "weights", 3);
    if (!tv) return vial_rt_fail(k, "R0103", "a missing argument");
    vial_val_t p;
    if (!vial_k_positions(k, tv, &p)) return false;
    if (p.dtype == VIAL_DT_FLOAT64) p = vial_val_as(&p, VIAL_DT_FLOAT, k->alloc);
    if (p.dtype != VIAL_DT_FLOAT || !p.ndim || p.dims[p.ndim - 1] != 3) return vial_rt_fail(k, "R0103", "a volume takes points, float[n][3], or a set");
    const size_t np = vial_val_count(&p) / 3;
    // Which particle each point is: a set's, or what the points are positions of
    const uint32_t* ids = NULL;
    if (tv->dtype == VIAL_DT_SET && tv->sets && tv->sets->count == 1 && vial_sets_size(tv->sets, 0) == np) ids = vial_sets_items(tv->sets, 0);
    else if (p.origin && p.origin->count == 1 && vial_sets_size(p.origin, 0) == np) ids = vial_sets_items(p.origin, 0);
    // Each point's weight; a missing point weighs nothing. Points in groups that weigh them keep none of their own.
    float* w = md_alloc(k->alloc, (np ? np : 1) * sizeof(float));
    double total = 0.0;
    if (!vial_arg_none(wv) && wv->dtype == VIAL_DT_STR) {
        // weights='mass': the particles' masses, so the points must be particles
        const md_system_t* sys = k->in->msys;
        if (!ids || !sys) return vial_rt_fail(k, "R0103", "weights='mass' needs points whose particles are known");
        for (size_t i = 0; i < np; ++i) {
            const double x = ids[i] < sys->atom.count ? md_atom_mass(&sys->atom, ids[i]) : 0.0;
            w[i] = (float)x;
            total += x;
        }
    } else if (!vial_arg_none(wv)) {
        if (!vial_arg_is_num(wv) || vial_val_count(wv) != np) return vial_rt_fail(k, "R0103", "weights= has one number per point: %zu, not %zu", np, wv ? vial_val_count(wv) : 0);
        for (size_t i = 0; i < np; ++i) {
            const double x = vial_val_is_missing(wv, i) ? 0.0 : vial_arg_num(wv, i);
            w[i] = (float)x;
            total += x;
        }
    } else {
        for (size_t i = 0; i < np; ++i) w[i] = 1.0f;
        total = (double)np;
    }
    for (size_t i = 0; i < np; ++i) {
        const float* q = (const float*)p.data + 3 * i;
        if (vial_val_is_missing(&p, 3 * i) || !isfinite(q[0]) || !isfinite(q[1]) || !isfinite(q[2])) w[i] = 0.0f;
    }
    const md_unitcell_t cell = fr->cell;
    frame_buf_t fb = {0};
    uint32_t added = 0;
    if (sdf) {
        md_float4_t* scratch = md_alloc(k->alloc, vol->max_n * sizeof(md_float4_t));
        double reach = 0.0;
        for (int q = 0; q < 3; ++q) reach = MD_MAX(reach, vol->extent[q] + sqrt(vol->basis[q][0] * vol->basis[q][0] + vol->basis[q][1] * vol->basis[q][1] + vol->basis[q][2] * vol->basis[q][2]));
        md_spatial_acc_t acc = {.alloc = k->alloc};
        // The cell extent of the last frame this interpreter built for, so the spread of the points is estimated once
        vial_interp_t* in = k->in;
        const size_t opi = k->op ? (size_t)(k->op - in->ir->ops) : SIZE_MAX;
        double* ext = in->cell_ext && opi < md_array_size(in->cell_ext) ? &in->cell_ext[opi] : NULL;
        if (np) {
            md_spatial_acc_init(&acc, &(md_spatial_acc_desc_t){.xyz = (const float*)p.data, .count = np, .cutoff = reach, .unitcell = &cell, .cell_ext = ext ? *ext : 0.0});
            if (ext) *ext = md_spatial_acc_cell_ext(&acc);
        }
        for (uint32_t s = 0; s < vol->num_structures; ++s) {
            uint32_t j = 0;
            const vial_sdf_kind_t* kind = kind_at(vol, s, &j);
            md_float3x3_t R;
            md_float3_t com;
            if (!fit_structure(kind, j, fr->xyz, fr->num_atoms, &cell, k->in->msys, scratch, &R, &com)) continue;
            added += 1;
            if (!np) continue;
            // The volume's box is about cen in the run's frame, Q (p - cen) in the volume's. The points come in around
            // the query's centre, folded into the cell: a lattice vector off cen when the structure sits outside it.
            md_float3x3_t Q;
            md_float3_t o;
            structure_frame(vol, kind, R, &Q, &o);
            const md_float3_t back = md_float3x3_mul_float3(md_float3x3_transpose(Q), o);
            const double cen[3] = {com.x - back.x, com.y - back.y, com.z - back.z};
            double qc[3];
            md_spatial_acc_aabb_query_center(qc, &acc, cen);
            sdf_cb_t c = {.vol = vol, .fb = &fb, .Q = Q, .centre = {{(float)qc[0], (float)qc[1], (float)qc[2]}},
                          .own = kind->own + (size_t)j * kind->n, .num_own = kind->n, .ids = ids, .w = w};
            for (int q = 0; q < 3; ++q) c.inv_span[q] = 1.0 / (2.0 * vol->extent[q]);
            // The box about it along each axis of the run's frame: what encloses the turned box, a voxel more for the
            // eight voxels a point spreads over
            double rad[3];
            for (int q = 0; q < 3; ++q) {
                rad[q] = 0.0;
                for (int j = 0; j < 3; ++j) rad[q] += fabs(c.Q.elem[q][j]) * (vol->extent[j] + vol->basis[j][j]);
            }
            md_spatial_acc_for_each_point_in_aabb(&acc, cen, rad, sdf_cb, &c);
        }
        if (np) md_spatial_acc_free(&acc);
    } else if (vol->kind == VIAL_VOLUME_BOX) {
        const bool periodic = has_cell(&cell);
        double c[3];
        for (int q = 0; q < 3; ++q) c[q] = vol->lo[q] + 0.5 * vol->len[q];
        for (size_t i = 0; i < np; ++i) {
            if (w[i] == 0.0f) continue;
            const float* q = (const float*)p.data + 3 * i;
            // The image nearest the box's centre
            md_float3_t d = {{(float)(q[0] - c[0]), (float)(q[1] - c[1]), (float)(q[2] - c[2])}};
            if (periodic) md_geom_min_image(d.elem, 0, 1, &cell);
            const double u[3] = {(c[0] + d.x - vol->lo[0]) / vol->len[0], (c[1] + d.y - vol->lo[1]) / vol->len[1], (c[2] + d.z - vol->lo[2]) / vol->len[2]};
            keep(&fb, vol, u, ids ? ids[i] : UINT32_MAX, w[i]);
        }
        added = 1;
    } else if (has_cell(&cell)) {
        float I[3][3];
        md_unitcell_I_extract_float(I, &cell);
        for (size_t i = 0; i < np; ++i) {
            if (w[i] == 0.0f) continue;
            const float* q = (const float*)p.data + 3 * i;
            double u[3];
            for (int r = 0; r < 3; ++r) {
                // Fractional, I[col][row] as A is; wrapped by the box
                u[r] = (double)I[0][r] * q[0] + (double)I[1][r] * q[1] + (double)I[2][r] * q[2];
            }
            keep(&fb, vol, u, ids ? ids[i] : UINT32_MAX, w[i]);
        }
        added = 1;
    } else {
        vial_rt_note(k, "R0101", "frame %lld has no unit cell; a density over the cell leaves it out", (long long)fr->index);
    }
    // This frame's own place: written once, by this thread
    vial_volume_frame_t* fp = &vol->frame_points[fr->index];
    md_allocator_i* heap = md_get_heap_allocator();
    md_array_free(fp->codes, heap);
    md_array_free(fp->weights, heap);
    fp->codes = fb.codes;
    fp->weights = fb.weights;
    fp->added = added;
    fp->set = true;
    fp->radii = fb.radii;
    fp->radii_n = fb.radii_n;
    const double cv = cell_volume(&cell);
    fp->bulk = cv > 0.0 ? total / cv : NAN;
    if (vol->kind == VIAL_VOLUME_CELL && has_cell(&cell)) {
        float A[3][3];
        md_unitcell_A_extract_float(A, &cell);
        for (int q = 0; q < 3; ++q) for (int c = 0; c < 3; ++c) fp->cell[3 * q + c] = A[q][c];
    }
    return true;
}

// ### THE END ###

// Whether the value of the op k ends is read by another op, but as the cloud of volume()
static bool value_read(const vial_kctx_t* k) {
    const vial_interp_t* in = k->in;
    if (!in || !in->ir || !k->op) return true;
    const vial_ir_t* ir = in->ir;
    const uint32_t opi = (uint32_t)(k->op - ir->ops);
    for (size_t i = 0; i < md_array_size(ir->ops); ++i) {
        const vial_ir_op_t* op = &ir->ops[i];
        const bool conv = op->kind == VIAL_IR_BUILTIN && !strcmp(vial_builtin_at(op->aux)->name, "volume");
        for (uint32_t j = 0; j < op->num_args; ++j) {
            const vial_ssa_t a = ir->args[op->arg_beg + j];
            if (!a || a >= md_array_size(ir->values) || ir->values[a].op != opi) continue;
            if (!conv || j != 0) return true;
        }
    }
    return false;
}

bool vial_volume_op(const vial_interp_t* in, uint32_t opi, const md_point_cloud_t** pc, md_point_cloud_volume_desc_t* desc) {
    md_memset(desc, 0, sizeof(*desc));
    *pc = NULL;
    if (!in || !in->ir || opi >= md_array_size(in->ir->ops)) return false;
    const vial_ir_t* ir = in->ir;
    const vial_ir_op_t* op = &ir->ops[opi];
    if (op->kind != VIAL_IR_BUILTIN || strcmp(vial_builtin_at(op->aux)->name, "volume") || op->num_args > 16) return false;
    const vial_val_t* av[16] = {0};
    for (uint32_t i = 0; i < op->num_args; ++i) {
        const vial_ssa_t a = ir->args[op->arg_beg + i];
        av[i] = a && in->state[a] ? &in->vals[a] : NULL;
    }
    const vial_args_t a = {av, op->num_args ? ir->names + op->arg_beg : NULL, op->num_args};
    const int ci = vial_arg_index(&a, "cloud", 0);
    if (ci < 0) return false;
    *pc = vial_volume_cloud(vial_interp_volume(in, ir->args[op->arg_beg + (uint32_t)ci]));
    if (!*pc) return false;
    const vial_val_t* sv = vial_arg(&a, "samples", 1);
    const vial_val_t* gv = vial_arg(&a, "sigma", 2);
    if (vial_arg_is_num(sv)) {
        const double samples = vial_arg_num(sv, 0);
        if (!(samples > 0.0)) return false;
        double len[3];
        for (int q = 0; q < 3; ++q) len[q] = sqrt((*pc)->box.axes[q][0] * (*pc)->box.axes[q][0] + (*pc)->box.axes[q][1] * (*pc)->box.axes[q][1] + (*pc)->box.axes[q][2] * (*pc)->box.axes[q][2]);
        vial_volume_grid(len, samples, desc->dims, NULL);
    }
    if (vial_arg_is_num(gv)) {
        desc->sigma_given = true;
        desc->sigma = vial_arg_num(gv, 0);
        if (!(desc->sigma >= 0.0)) return false;
    }
    return true;
}


bool vial_volume_end(vial_kctx_t* k, vial_volume_t* vol, vial_val_t* out) {
    md_allocator_i* heap = md_get_heap_allocator();
    const size_t nf = vol->num_frames > 0 ? (size_t)vol->num_frames : 0;
    const size_t nfa = nf ? nf : 1;
    const size_t nv = (size_t)vol->dims[0] * vol->dims[1] * vol->dims[2];
    // The frames' points, frame-major
    uint64_t total = 0;
    for (size_t f = 0; f < nf; ++f) total += md_array_size(vol->frame_points[f].codes);
    const bool weighs = vol->weigh == VIAL_WEIGH_POINTS;
    vol->offsets = md_alloc(heap, (nf + 1) * sizeof(uint64_t));
    vol->codes = md_alloc(heap, (total ? (size_t)total : 1) * sizeof(uint32_t));
    vol->weights = weighs ? md_alloc(heap, (total ? (size_t)total : 1) * sizeof(float)) : NULL;
    vol->frame_added = md_alloc(heap, nfa * sizeof(uint32_t));
    vol->frame_bulk = md_alloc(heap, nfa * sizeof(double));
    vol->frame_cells = vol->kind == VIAL_VOLUME_CELL ? md_alloc(heap, nfa * 9 * sizeof(double)) : NULL;
    if (!vol->offsets || !vol->codes || (weighs && !vol->weights) || !vol->frame_added || !vol->frame_bulk ||
        (vol->kind == VIAL_VOLUME_CELL && !vol->frame_cells)) {
        return vial_rt_fail(k, "R0105", "a volume of %llu points does not fit in memory", (unsigned long long)total);
    }
    uint64_t at = 0;
    double radii = 0.0;
    uint64_t radii_n = 0;
    for (size_t f = 0; f < nf; ++f) {
        const vial_volume_frame_t* fp = &vol->frame_points[f];
        const size_t m = md_array_size(fp->codes);
        radii += fp->radii;
        radii_n += fp->radii_n;
        vol->offsets[f] = at;
        if (m) md_memcpy(vol->codes + at, fp->codes, m * sizeof(uint32_t));
        if (weighs && m) md_memcpy(vol->weights + at, fp->weights, m * sizeof(float));
        at += m;
        // A frame not added: added 0, no bulk
        vol->frame_added[f] = fp->added;
        vol->frame_bulk[f] = fp->set ? fp->bulk : NAN;
        if (vol->frame_cells) md_memcpy(vol->frame_cells + 9 * f, fp->cell, 9 * sizeof(double));
        // Let the frame's own go as it is gathered: the points are never held three times
        md_array_free(vol->frame_points[f].codes, heap);
        md_array_free(vol->frame_points[f].weights, heap);
    }
    vol->offsets[nf] = at;
    free_frame_points(vol);
    // Each group's smoothing when sigma= is not given: the van der Waals radius of its element, or of one group of none
    // the mean radius of its points' particles, over VIAL_VOLUME_RADIUS_SIGMAS; 0 (none) when no radius is known
    for (uint32_t g = 0; g < vol->num_groups; ++g) {
        double r = 0.0;
        if (vol->group_of) r = vol->group_z[g] ? md_atomic_number_vdw_radius(vol->group_z[g]) : 0.0;
        else if (radii_n) r = radii / (double)radii_n;
        vol->group_sigmas[g] = r > 0.0 ? r / VIAL_VOLUME_RADIUS_SIGMAS : 0.0;
    }
    vol->cloud = (md_point_cloud_t){
        .box = vol->box, .dims = {vol->dims[0], vol->dims[1], vol->dims[2]}, .sigma = vol->sigma, .num_frames = (int64_t)nf,
        .offsets = vol->offsets, .codes = vol->codes, .weights = vol->weights, .added = vol->frame_added, .bulk = vol->frame_bulk,
        .cells = vol->frame_cells, .num_groups = vol->num_groups, .group_weights = vol->group_weights, .group_sigmas = vol->group_sigmas,
    };
    md_point_cloud_grid_t g;
    if (!md_point_cloud_grid(&g, &vol->cloud, NULL)) return vial_rt_fail(k, "R0105", "a volume of %zu voxels could not be made", nv);
    vol->added = g.added;
    vol->bulk = g.bulk;
    if (vol->kind == VIAL_VOLUME_CELL && g.added) md_memcpy(vol->basis, g.basis, sizeof(vol->basis));
    // The volume itself only when something reads it but volume(), which makes its own
    if (vol->make_value || value_read(k)) {
        vol->value = md_alloc(heap, (nv ? nv : 1) * sizeof(float));
        if (!vol->value) return vial_rt_fail(k, "R0105", "a volume of %zu voxels does not fit in memory", nv);
        if (md_point_cloud_volume(vol->value, nv, NULL, &vol->cloud, NULL) != nv) return vial_rt_fail(k, "R0105", "a volume of %zu voxels could not be made", nv);
    }
    // Not made, nothing reads it: an empty volume stands for it, and the cloud is what is published
    if (vol->value) *out = (vial_val_t){.dtype = VIAL_DT_FLOAT, .ndim = 3, .dims = {vol->dims[0], vol->dims[1], vol->dims[2]}, .data = vol->value};
    else *out = (vial_val_t){.dtype = VIAL_DT_FLOAT, .ndim = 3};
    return true;
}
