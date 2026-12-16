#include "md_render_mol.h"
#include "md_render_debug.h"

#include <md_system.h>
#include <md_bond.h>
#include <md_element.h>
#include <md_system_state.h>
#include <core/md_log.h>
#include <core/md_simd.h>
#include <core/md_array.h>
#include <core/md_arena_allocator.h>
#include <core/md_vec_math.h>
#include <core/md_geom.h>
#include <core/md_sort.h>
#include <md_lipid.h>
#include <md_ring.h>
#include <md_chem.h>

#include <float.h>
#include <string.h>

#include "md_render_mol_shaders.inl"

/* The bonds' groups are the kinds' three bits (MD_RENDER_MOL_BOND_KIND) */
_Static_assert(MD_BOND_FLAG_KIND_MASK == (MD_RENDER_MOL_BOND_KIND_COUNT - 1) << 5, "md_bond_kind_t is no longer bits 5-7");
_Static_assert(MD_RENDER_MOL_PART_NUCLEIC_TUBE + 1 <= MD_RENDER_MOL_PART_HALF, "the parts run into PART_HALF");
#define COVALENT MD_RENDER_MOL_BOND_KIND(MD_BOND_KIND_COVALENT)

/* md_gl's BOND DASHES, and the ionic and halogen bonds between them */
const md_render_mol_bond_style_t md_render_mol_bond_styles[MD_RENDER_MOL_BOND_KIND_COUNT] = {
    [MD_RENDER_MOL_BOND_KIND(MD_BOND_KIND_COVALENT)]   = { 1.00f, 0.0f, 0.0f, 0 },
    [MD_RENDER_MOL_BOND_KIND(MD_BOND_KIND_COORDINATE)] = { 0.70f, 2.0f, 0.8f, 0 },
    [MD_RENDER_MOL_BOND_KIND(MD_BOND_KIND_ELASTIC)]    = { 1.00f, 0.0f, 0.0f, 0 },
    [MD_RENDER_MOL_BOND_KIND(MD_BOND_KIND_METALLIC)]   = { 1.00f, 0.0f, 0.0f, 0 },
    [MD_RENDER_MOL_BOND_KIND(MD_BOND_KIND_CONTACT)]    = { 0.35f, 0.5f, 1.1f, 0 },
    [MD_RENDER_MOL_BOND_KIND(MD_BOND_KIND_HYDROGEN)]   = { 0.45f, 0.9f, 0.9f, 0 },
    [MD_RENDER_MOL_BOND_KIND(MD_BOND_KIND_IONIC)]      = { 0.55f, 1.5f, 0.8f, 0 },
    [MD_RENDER_MOL_BOND_KIND(MD_BOND_KIND_HALOGEN)]    = { 0.45f, 1.6f, 1.6f, 0 },
};

static uint64_t align256(uint64_t x) { return (x + 255u) & ~(uint64_t)255u; }

#define CLUSTER     64u     /* atoms or bonds per static cluster, at most       */
#define CELL_ATOMS  48u     /* grid capacity: one cell per this many small atoms (the
                               kernels aim at 64 per cell, so about 3/4 are used) */

/* ---- Layouts of the blocks ------------------------------------------------------- */

/* The topology block, as offsets */
typedef struct topo_layout_t {
    uint64_t state, atom_type, type_radius, atom_order, static_runs, resident, atom_cluster_offset, bond_pairs, bond_base, bond_ids;
    uint64_t bond_cluster_offset[MD_RENDER_MOL_BOND_KIND_COUNT];
    uint64_t backbone_index, backbone_segment, backbone_carbonyl, backbone_chain;
    uint64_t nucleic_index, nucleic_segment, nucleic_face;
    uint64_t derived_offset, derived_member, derived_weight, derived_radius, derived_run_start, derived_run_info, derived_run_hint, derived_template, derived_attr;
    uint64_t lod_range, lod_residue, lod_bond, lod_cluster_offset[MD_RENDER_MOL_LOD_LEVELS], lod_key[MD_RENDER_MOL_LOD_LEVELS];
    uint64_t ring_points[MD_RENDER_MOL_RING_SIZES], ring_segment[MD_RENDER_MOL_RING_SIZES], stick_points, stick_segment;
    uint64_t rod_points, rod_segment, nucleotide_key;
    uint64_t gap_points, gap_residue;
    uint64_t single_bonds;
    uint64_t lipid_spheres, lipid_tubes, lipid_slab_profile, lipid_slab_side;
    uint64_t small_tables, size;
} topo_layout_t;

/* The small tables, as offsets from small_tables */
typedef struct small_layout_t {
    uint64_t kinds, kind_atom, kind_type, kind_bond_local, kind_bond_id, recs0, recs1, run_start, run_hint, pt_start, pt_hint, mixed_pos, mixed_atoms,
             mix0, mix1, mix_point, mol_first, slot_of_mol, size;
} small_layout_t;

/* The kinds of small molecule: per kind its atom and bond counts and where
   its entries start (uint4), then per atom of a kind its atom less the
   molecule's first and its particle type (the regroup's write fills the
   points' types from those, in order), and per bond its atoms' places in the
   molecule (k0 | k1 << 16; a molecule's bonds sorted by that) and its id
   less the molecule's least (with compact bonds, md_bond_data_t, alike for
   every copy of a molecule; else a molecule whose ids run otherwise is a
   kind of its own). A box of water is one kind or a few. The kinds are the
   templates of the small bonds' runs (md_render_runs_t). Then the
   molecules' records (uint4: first atom, its bonds' least id, kind with bit
   31 for one with mixed bonds, first point), in cluster order: the runs'
   records; and the regroup's output, copied back over them. Then the runs'
   starts (per molecule + 1, its first bond among the small bonds) and
   hints (per 64 small bonds + 1), written by the regroup with the records;
   and the same of their points (md_render_point_runs_t: its first point
   among the small ones; per 64 small points the run of the first).
   Then the mixed bonds: those that touch a small molecule without being
   within one (their place in the bond arrays, and their atoms as references,
   MIX_REF), rewritten by every regroup. Then, with mixed molecules (small
   ones with mixed bonds or whose atoms derived points read), each slot's
   mixed molecule (or ~0) in the records' order and the regroup's (mix0,
   mix1, moved with the records), and each mixed molecule's first point now
   (mix_point: topo->mixed_point). */
/* A reference to a point that survives regroups (derived members, mixed bonds' atoms): bit 31 clear, a static point;
   set, a mixed molecule's (bits 4..30, its index in mix_point) atom at its place (bits 0..3, below MD_RENDER_MOL_SMALL) */
#define MIX_REF     0x80000000u
#define MIX_REF_MAX (1u << 27)
_Static_assert(MD_RENDER_MOL_SMALL <= 16, "a place in 4 bits");

static small_layout_t small_layout(uint32_t n_mol, uint32_t n_kinds, uint32_t n_katoms, uint32_t n_kbonds, uint32_t n_sbonds, uint32_t n_satoms, uint32_t n_mixed,
                                   uint32_t n_mm) {
    small_layout_t L;
    uint64_t o = 0;
    L.kinds           = o; o = align256(o + (uint64_t)n_kinds * 16u);
    L.kind_atom       = o; o = align256(o + (uint64_t)n_katoms * 4u);
    L.kind_type       = o; o = align256(o + (uint64_t)n_katoms * 4u);
    L.kind_bond_local = o; o = align256(o + (uint64_t)n_kbonds * 4u);
    L.kind_bond_id    = o; o = align256(o + (uint64_t)n_kbonds * 4u);
    L.recs0           = o; o = align256(o + (uint64_t)n_mol * 16u);
    L.recs1           = o; o = align256(o + (uint64_t)n_mol * 16u);
    L.run_start       = o; o = align256(o + ((uint64_t)n_mol + 1u) * 4u);
    L.run_hint        = o; o = align256(o + ((uint64_t)(n_sbonds + 63u) / 64u + 1u) * 4u);
    L.pt_start        = o; o = align256(o + ((uint64_t)n_mol + 1u) * 4u);
    L.pt_hint         = o; o = align256(o + ((uint64_t)(n_satoms + 63u) / 64u + 1u) * 4u);
    L.mixed_pos       = o; o = align256(o + (uint64_t)n_mixed * 4u);
    L.mixed_atoms     = o; o = align256(o + (uint64_t)n_mixed * 8u);
    L.mix0            = o; o = align256(o + (n_mm ? (uint64_t)n_mol * 4u : 0u));
    L.mix1            = o; o = align256(o + (n_mm ? (uint64_t)n_mol * 4u : 0u));
    L.mix_point       = o; o = align256(o + (uint64_t)n_mm * 4u);
    L.mol_first       = o; o = align256(o + (uint64_t)n_mol * 4u);    /* atom -> point (atom_point_of): ascending */
    L.slot_of_mol     = o; o = align256(o + (uint64_t)n_mol * 4u);    /* ... each molecule's slot, the regroups' */
    L.size = o;
    return L;
}

/* uint32 pairs by their first */
static int cmp_u32_first(const void* x, const void* y) {
    const uint32_t a = *(const uint32_t*)x, b = *(const uint32_t*)y;
    return (a > b) - (a < b);
}

/* Derived points as the plan builds them (see the topology), made into runs of templates as they come: the points
   of a run (consecutive, their members of one small molecule, or not) held until it ends, then its entries matched
   with the templates (a hash of them) or kept as a new one, and let go. Not every point's members to the end and
   the runs made after (the mitochondrion's 6.7M lipids: 94M points, 214M members, 2.6 GB held through the stage for
   a few templates). Each array in an arena of its own (md_render_mol_plan's): alone in it, it grows in place. */
enum { DER_OFFSET, DER_MEMBER, DER_WEIGHT, DER_RADIUS, DER_ATOM,                         /* the run being built */
       DER_RSTART, DER_RINFO, DER_EATTR, DER_ERAD, DER_EOFF, DER_EMEM, DER_EW, DER_TFIRST, DER_THASH, DER_HTAB, DER_ARRAYS };
typedef struct derived_build_t {
    md_allocator_i*    alloc[DER_ARRAYS];
    /* the run being built */
    md_array(uint32_t) offset;           /* [its points + 1], into member */
    md_array(uint32_t) member;           /* atoms */
    md_array(float)    weight;
    md_array(float)    radius;           /* the w it is written with */
    md_array(uint32_t) atom;             /* the atom it stands for */
    int32_t            owner;            /* the small molecule (its small index) of every member, -1 none */
    uint32_t           first;            /* its first point */
    uint32_t           count;            /* the points made */
    /* what a point's owner is of */
    const int32_t*     mol_of;
    const uint8_t*     small;            /* 2: a small molecule with resident atoms */
    const uint32_t*    sm_index;
    const uint32_t*    sm_aoff;
    const uint32_t*    sm_atoms;
    const uint32_t*    inv;
    uint32_t           static_atoms;
    /* the runs of templates (the topology's derived_run_*, derived_template, derived_*): a run's info [1] its owner
       until the mixed molecules are known (mm_of), the members of a run of none atoms until then (MIX_REF_OF) */
    md_array(uint32_t) run_start;        /* [runs + 1] */
    md_array(uint32_t) run_info;         /* [4] a run */
    md_array(uint32_t) e_attr;
    md_array(float)    e_rad;
    md_array(uint32_t) e_off;            /* [entries + 1] */
    md_array(uint32_t) e_mem;
    md_array(float)    e_w;
    md_array(uint32_t) t_first;          /* [templates + 1] */
    md_array(uint32_t) t_hash;
    md_array(uint32_t) htab;             /* template + 1, of the small molecules' templates */
    uint32_t           hn;
} derived_build_t;

static void derived_init(derived_build_t* d) {
    md_array_push(d->offset, 0u, d->alloc[DER_OFFSET]);
    md_array_push(d->e_off, 0u, d->alloc[DER_EOFF]);
    md_array_push(d->t_first, 0u, d->alloc[DER_TFIRST]);
    md_array_resize(d->htab, 1024, d->alloc[DER_HTAB]);
    memset(d->htab, 0, 1024 * 4u);
    d->owner = -1;
}

/* The run being built into the templates: its entries at their end, kept as a new template or dropped for an alike
   one (a small molecule's: its members places in it, a template alike for every copy); a run of none its own */
static void derived_flush(derived_build_t* d) {
    const uint32_t np = (uint32_t)md_array_size(d->atom);
    if (!np) return;
    const int32_t  o = d->owner;
    const uint32_t ent0 = (uint32_t)md_array_size(d->e_attr), mem0 = (uint32_t)md_array_size(d->e_mem);
    const uint32_t base = o >= 0 ? d->sm_aoff[o] : 0u;
    uint32_t h = 0x811C9DC5u ^ (np * 0x9E3779B1u);
    for (uint32_t q = 0; q < np; ++q) {
        for (uint32_t j = d->offset[q]; j < d->offset[q + 1]; ++j) {
            const uint32_t a = d->member[j];
            const uint32_t m = o >= 0 ? d->inv[a] - d->static_atoms - base : a;
            const float    w = d->weight[j];
            md_array_push(d->e_mem, m, d->alloc[DER_EMEM]);
            md_array_push(d->e_w, w, d->alloc[DER_EW]);
            uint32_t wb; memcpy(&wb, &w, 4);
            h ^= m; h *= 0x01000193u; h ^= wb; h *= 0x01000193u; h ^= h >> 15;
        }
        const uint32_t attr = o >= 0 ? d->atom[q] - d->sm_atoms[base] : d->atom[q];   /* less the molecule's first atom */
        md_array_push(d->e_rad, d->radius[q], d->alloc[DER_ERAD]);
        md_array_push(d->e_attr, attr, d->alloc[DER_EATTR]);
        uint32_t rb; memcpy(&rb, &d->radius[q], 4);
        h ^= rb ^ ((d->offset[q + 1] - d->offset[q]) << 24); h *= 0x01000193u;
        h ^= attr; h *= 0x01000193u;
        md_array_push(d->e_off, (uint32_t)md_array_size(d->e_mem), d->alloc[DER_EOFF]);
    }
    const uint32_t n_ent = (uint32_t)md_array_size(d->e_attr), n_mem = (uint32_t)md_array_size(d->e_mem);
    const uint32_t hcap = (uint32_t)md_array_size(d->htab);
    uint32_t t = UINT32_MAX;
    if (o >= 0) {
        for (uint32_t slot = h & (hcap - 1); d->htab[slot]; slot = (slot + 1) & (hcap - 1)) {
            const uint32_t c = d->htab[slot] - 1, c0 = d->t_first[c], c1 = d->t_first[c + 1];
            if (d->t_hash[c] != h || c1 - c0 != n_ent - ent0 || d->e_off[c1] - d->e_off[c0] != n_mem - mem0) continue;
            bool same = true;
            for (uint32_t q = 0; same && q < c1 - c0; ++q) same = d->e_off[c0 + q + 1] - d->e_off[c0] == d->e_off[ent0 + q + 1] - mem0 && d->e_rad[c0 + q] == d->e_rad[ent0 + q] &&
                                                                 d->e_attr[c0 + q] == d->e_attr[ent0 + q];
            for (uint32_t j = 0; same && j < n_mem - mem0; ++j) same = d->e_mem[d->e_off[c0] + j] == d->e_mem[mem0 + j] && d->e_w[d->e_off[c0] + j] == d->e_w[mem0 + j];
            if (same) { t = c; break; }
        }
    }
    if (t != UINT32_MAX) {                          /* alike: the one held */
        md_array_shrink(d->e_attr, ent0); md_array_shrink(d->e_rad, ent0); md_array_shrink(d->e_off, ent0 + 1u);
        md_array_shrink(d->e_mem, mem0);  md_array_shrink(d->e_w, mem0);
    } else {
        t = (uint32_t)md_array_size(d->t_hash);
        md_array_push(d->t_hash, h, d->alloc[DER_THASH]);
        md_array_push(d->t_first, n_ent, d->alloc[DER_TFIRST]);
        if (o >= 0) {
            if (2 * (d->hn + 1) > hcap) {           /* grow: every small molecule's template again */
                const uint32_t ncap = hcap * 2;
                md_array(uint32_t) nt = NULL;
                md_array_resize(nt, ncap, d->alloc[DER_HTAB]);
                memset(nt, 0, (size_t)ncap * 4u);
                for (uint32_t i = 0; i < hcap; ++i) if (d->htab[i]) {
                    uint32_t slot = d->t_hash[d->htab[i] - 1] & (ncap - 1);
                    while (nt[slot]) slot = (slot + 1) & (ncap - 1);
                    nt[slot] = d->htab[i];
                }
                d->htab = nt;
            }
            const uint32_t cap = (uint32_t)md_array_size(d->htab);
            uint32_t slot = h & (cap - 1);
            while (d->htab[slot]) slot = (slot + 1) & (cap - 1);
            d->htab[slot] = t + 1;
            d->hn++;
        }
    }
    md_array_push(d->run_start, d->first, d->alloc[DER_RSTART]);
    const uint32_t info[4] = { o >= 0 ? d->sm_atoms[base] : 0u,     /* its attributes' base (md_render_point_runs_t) */
                               o >= 0 ? (uint32_t)o : 0u,           /* (its owner: mm_of[o] once known) */
                               t | (o >= 0 ? 0x80000000u : 0u), 0u };
    md_array_push_array(d->run_info, info, 4, d->alloc[DER_RINFO]);
    md_array_shrink(d->offset, 1);
    md_array_shrink(d->member, 0);
    md_array_shrink(d->weight, 0);
    md_array_shrink(d->radius, 0);
    md_array_shrink(d->atom, 0);
}

/* A point of atoms[0 .. n) with weights w (NULL: the mean), standing for
   `attr`; its index among the derived points */
static uint32_t derived_add(derived_build_t* d, const int32_t* atoms, const float* w, uint32_t n, uint32_t attr, float radius) {
    /* its owner: the small molecule of every member, if it has resident atoms */
    int32_t o = -1;
    for (uint32_t k = 0; k < n; ++k) {
        const int32_t m = d->mol_of[atoms[k]];
        const int32_t s = (m >= 0 && d->small[m] == 2) ? (int32_t)d->sm_index[m] : -1;
        if (s < 0 || (k > 0 && s != o)) { o = -1; break; }
        o = s;
    }
    if (md_array_size(d->atom) && o != d->owner) derived_flush(d);
    if (!md_array_size(d->atom)) { d->owner = o; d->first = d->count; }
    for (uint32_t k = 0; k < n; ++k) {
        md_array_push(d->member, (uint32_t)atoms[k], d->alloc[DER_MEMBER]);
        md_array_push(d->weight, w ? w[k] : 1.0f / (float)n, d->alloc[DER_WEIGHT]);
    }
    md_array_push(d->offset, (uint32_t)md_array_size(d->member), d->alloc[DER_OFFSET]);
    md_array_push(d->radius, radius, d->alloc[DER_RADIUS]);
    md_array_push(d->atom, attr, d->alloc[DER_ATOM]);
    return d->count++;
}

static bool ring_has_atom(const md_ring_data_t* rd, uint32_t ring, int32_t atom) {
    const int32_t* ra = md_ring_atoms(rd, ring);
    const size_t   rn = md_ring_size(rd, ring);
    for (size_t k = 0; k < rn; ++k) if (ra[k] == atom) return true;
    return false;
}

/* ---- Bond orders ------------------------------------------------------------------ */

/* The graph the bond orders are made of: the system's bonds (the plan: its
   connectivity as it is), or a frame's around the region where its
   chemistry is its own (the frame's bonds). Its atoms by a local index,
   sorted by their index in the system (atom: NULL, the system's own); each
   one's neighbours through the bonds of the graph, with the bond's edge
   index (its flags; what the candidate bonds name: covered by a circle). */
typedef struct ograph_t {
    uint32_t           n;
    const uint32_t*    atom;        /* [n]: index in the system, ascending; NULL: its own */
    const uint32_t*    off;         /* [n + 1]                                          */
    const int32_t*     nbr;         /* local index                                     */
    const int32_t*     nbr_edge;    /* the bond's edge index                            */
    const md_bond_flags_t* edge_flags;  /* per edge; NULL: none (0)                     */
    uint32_t           edge_count;
    const uint8_t*     hyb;         /* md_hybridization_t per local atom; NULL: the system's */
    const uint8_t*     ok;          /* per local atom: may be drawn (resident)          */
    const md_system_t* sys;         /* the atomic numbers                               */
    const float*       xyz;         /* by index in the system: the off-axis tests; NULL: none */
} ograph_t;

static uint32_t og_flags(const ograph_t* g, uint32_t k) { return g->edge_flags ? (uint32_t)g->edge_flags[g->nbr_edge[k]] : 0u; }

/* A candidate for the bond orders: a bond of the graph (local atoms) */
typedef struct ocand_t {
    uint32_t a, b, flags, id, edge;
} ocand_t;

static uint32_t og_atom(const ograph_t* g, uint32_t x) { return g->atom ? g->atom[x] : x; }

/* The local index of atom `a` of the system; UINT32_MAX for none */
static uint32_t og_local(const ograph_t* g, int64_t a) {
    if (a < 0) return UINT32_MAX;
    if (!g->atom) return (uint64_t)a < g->n ? (uint32_t)a : UINT32_MAX;
    uint32_t lo = 0, hi = g->n;
    while (lo < hi) {
        const uint32_t mid = (lo + hi) / 2;
        if (g->atom[mid] < (uint64_t)a) lo = mid + 1; else hi = mid;
    }
    return lo < g->n && g->atom[lo] == (uint64_t)a ? lo : UINT32_MAX;
}

static md_hybridization_t og_hyb(const ograph_t* g, uint32_t x) {
    return g->hyb ? (md_hybridization_t)g->hyb[x] : md_atom_hybridization(&g->sys->atom, og_atom(g, x));
}

static bool bond_is_multiple(uint32_t f) {
    return md_bond_order((md_bond_flags_t)f) >= 2 || (f & (MD_BOND_FLAG_AROMATIC | MD_BOND_FLAG_DELOCALIZED));
}

/* Atom c bonded to end e of the bond to o off its axis by more than 10 degrees */
static bool off_axis(const ograph_t* g, uint32_t e, uint32_t o, uint32_t c) {
    if (!g->xyz) return true;
    const float* pe = g->xyz + 3 * (size_t)og_atom(g, e), *po = g->xyz + 3 * (size_t)og_atom(g, o), *pc = g->xyz + 3 * (size_t)og_atom(g, c);
    const float u[3] = { po[0] - pe[0], po[1] - pe[1], po[2] - pe[2] };
    const float v[3] = { pc[0] - pe[0], pc[1] - pe[1], pc[2] - pe[2] };
    const float x[3] = { u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0] };
    const float uu = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
    const float vv = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    return x[0] * x[0] + x[1] * x[1] + x[2] * x[2] > 0.03f * uu * vv;
}

/* md_gl's bo_plane_refs: the atoms bonded to end e of the bond to o which
   give the plane of the bond, up to two (out, UINT32_MAX past those found):
   off the axis by more than 10 degrees, through bonds that are not
   coordinate, heavy atoms before hydrogens (whose motion out of the plane
   is the largest). An end which is not sp2 (the S of a sulfone) takes those
   through a multiple bond when it has any, so the bond lies in the plane
   they share (O=S=O); a linear end (sp) gives none. Only atoms with ok[]
   count. Local indices. */
static void plane_refs(const ograph_t* g, uint32_t e, uint32_t o, uint32_t out[2]) {
    out[0] = out[1] = UINT32_MAX;
    const md_hybridization_t hyb = og_hyb(g, e);
    if (hyb == MD_HYBRIDIZATION_SP) return;
    uint32_t n = 0;
    for (int rank = 0; rank < 3 && n < 2; ++rank) {     /* 0 through a multiple bond (not sp2), 1 heavy, 2 hydrogen */
        for (uint32_t k = g->off[e]; k < g->off[e + 1] && n < 2; ++k) {
            const uint32_t c = (uint32_t)g->nbr[k], f = og_flags(g, k);
            if (c == o || !g->ok[c] || md_bond_kind((md_bond_flags_t)f) == MD_BOND_KIND_COORDINATE || !off_axis(g, e, o, c)) continue;
            const int r = (hyb != MD_HYBRIDIZATION_SP2 && bond_is_multiple(f)) ? 0 : md_atom_atomic_number(&g->sys->atom, og_atom(g, c)) == MD_Z_H ? 2 : 1;
            if (r == rank) out[n++] = c;
        }
        if (rank == 0 && n > 0) return;
    }
}

/* The first of plane_refs, for the side of a dashed partner */
static uint32_t plane_ref(const ograph_t* g, uint32_t e, uint32_t o) {
    uint32_t r[2];
    plane_refs(g, e, o, r);
    return r[0];
}

/* md_gl's bo_aromatic_ref: an aromatic bond in no circle has its partner on
   the side of the aromatic bonds that continue from its ends (along its
   ring, when that is too large for a circle), failing those in its plane */
static uint32_t aromatic_ref(const ograph_t* g, uint32_t e, uint32_t o) {
    for (uint32_t k = g->off[e]; k < g->off[e + 1]; ++k) {
        const uint32_t c = (uint32_t)g->nbr[k], f = og_flags(g, k);
        if (c != o && g->ok[c] && (f & MD_BOND_FLAG_AROMATIC) && md_bond_kind((md_bond_flags_t)f) != MD_BOND_KIND_COORDINATE && off_axis(g, e, o, c)) return c;
    }
    return plane_ref(g, e, o);
}

/* md_gl's bo_delocalized_refs: a delocalized bond has its partner within
   the group. The centre of the group is the end with more delocalized bonds
   (the C of a carboxylate or guanidinium, the N of a nitro group); the
   partner lies towards the next of them in order of atom index, so the
   partners of a carboxylate are both between its O, and those of a
   guanidinium one in each angle. No group to speak of: the plane. */
static void delocalized_refs(const ograph_t* g, uint32_t a, uint32_t b, uint32_t out[2]) {
    uint32_t na = 0, nb = 0;
    for (uint32_t k = g->off[a]; k < g->off[a + 1]; ++k) na += (og_flags(g, k) & MD_BOND_FLAG_DELOCALIZED) ? 1u : 0u;
    for (uint32_t k = g->off[b]; k < g->off[b + 1]; ++k) nb += (og_flags(g, k) & MD_BOND_FLAG_DELOCALIZED) ? 1u : 0u;
    out[0] = out[1] = UINT32_MAX;
    if (na < 2 && nb < 2) {
        out[0] = plane_ref(g, a, b);
        out[1] = plane_ref(g, b, a);
        return;
    }
    const uint32_t center = na >= nb ? a : b, other = center == a ? b : a;
    uint32_t nbr[8], n = 0;     /* local indices ascend with the system's */
    for (uint32_t k = g->off[center]; k < g->off[center + 1] && n < 8; ++k) {
        if (!(og_flags(g, k) & MD_BOND_FLAG_DELOCALIZED)) continue;
        const uint32_t c = (uint32_t)g->nbr[k];
        uint32_t j = n++;
        while (j > 0 && nbr[j - 1] > c) { nbr[j] = nbr[j - 1]; --j; }
        nbr[j] = c;
    }
    uint32_t ref = UINT32_MAX;
    for (uint32_t k = 0; k < n; ++k) if (nbr[k] == other) { ref = nbr[(k + 1) % n]; break; }
    if (ref == other || (ref != UINT32_MAX && !g->ok[ref])) ref = UINT32_MAX;
    out[center == a ? 0 : 1] = ref;
}

/* The bond orders of a graph, on the host: md_render_mol_orders_t's arrays,
   atoms by their index in the system; and per candidate whether it is drawn
   as a double or triple bond (multiple) */
typedef struct orders_host_t {
    uint32_t  n_ord[2];
    uint32_t* od_atoms;     /* [2] per bond     */
    uint32_t* od_ref;       /* [4] per double   */
    uint32_t* od_id;
    uint32_t  ar_n[MD_RENDER_MOL_RING_SIZES], ar_d[MD_RENDER_MOL_RING_SIZES];
    uint32_t* ar_atoms[MD_RENDER_MOL_RING_SIZES];
    uint32_t* ar_id[MD_RENDER_MOL_RING_SIZES];
    uint32_t  n_prt;
    uint32_t* pt_atoms;     /* [2] per partner  */
    uint32_t* pt_ref;       /* [2] per partner  */
    uint32_t* pt_id;
    uint8_t*  multiple;     /* per candidate    */
} orders_host_t;

static uint32_t og_ref_atom(const ograph_t* g, uint32_t r) { return r != UINT32_MAX ? og_atom(g, r) : UINT32_MAX; }

/* md_gl's compute_bond_orders, compute_aromatic_rings and
   compute_bond_partners over the candidates (in their order: the doubles,
   the triples, the partners) and the rings of `rings` (ids ring_id + their
   index): bonds and rings with every atom ok[] */
static bool build_orders(orders_host_t* o, const ograph_t* g, const ocand_t* cand, uint32_t nc, const md_ring_data_t* rings, uint32_t ring_id,
                         md_temp_scope_t temp) {
    memset(o, 0, sizeof(*o));
    o->od_atoms = md_temp_alloc(temp, ((size_t)nc + 1) * 8u);
    o->od_ref   = md_temp_alloc(temp, ((size_t)nc + 1) * 16u);
    o->od_id    = md_temp_alloc(temp, ((size_t)nc + 1) * 4u);
    o->pt_atoms = md_temp_alloc(temp, ((size_t)nc + 1) * 8u);
    o->pt_ref   = md_temp_alloc(temp, ((size_t)nc + 1) * 8u);
    o->pt_id    = md_temp_alloc(temp, ((size_t)nc + 1) * 4u);
    o->multiple = md_temp_alloc_zero(temp, (size_t)nc + 1);
    uint8_t* covered = md_temp_alloc_zero(temp, (size_t)g->edge_count + 1);
    if (!o->od_atoms || !o->od_ref || !o->od_id || !o->pt_atoms || !o->pt_ref || !o->pt_id || !o->multiple || !covered) return false;

    /* the double and triple bonds */
    for (int pass = 0; pass < 2; ++pass) {
        for (uint32_t j = 0; j < nc; ++j) {
            const ocand_t* c = &cand[j];
            const int order = md_bond_order((md_bond_flags_t)c->flags);
            if (md_bond_kind((md_bond_flags_t)c->flags) != MD_BOND_KIND_COVALENT || (c->flags & (MD_BOND_FLAG_AROMATIC | MD_BOND_FLAG_DELOCALIZED)) ||
                order < 2 || !g->ok[c->a] || !g->ok[c->b] || c->a == c->b) continue;
            if ((order == 2) != (pass == 0)) continue;
            const uint32_t k = o->n_ord[0] + o->n_ord[1];
            o->multiple[j] = 1;
            o->od_atoms[2 * k + 0] = og_atom(g, c->a);
            o->od_atoms[2 * k + 1] = og_atom(g, c->b);
            o->od_id[k] = c->id;
            if (pass == 0) {
                uint32_t r[4];
                plane_refs(g, c->a, c->b, r + 0);
                plane_refs(g, c->b, c->a, r + 2);
                for (int q = 0; q < 4; ++q) o->od_ref[4 * k + q] = og_ref_atom(g, r[q]);
            }
            o->n_ord[pass]++;
        }
    }

    /* the aromatic rings' circles: per size the solid ones, then the dashed;
       the bonds they cover want no partner */
    const uint32_t n_rng = rings ? (uint32_t)md_ring_data_count(rings) : 0;
    for (uint32_t k = 0; k < MD_RENDER_MOL_RING_SIZES; ++k) {
        o->ar_atoms[k] = md_temp_alloc(temp, ((size_t)n_rng + 1) * (3u + k) * 4u);
        o->ar_id[k]    = md_temp_alloc(temp, ((size_t)n_rng + 1) * 4u);
        if (!o->ar_atoms[k] || !o->ar_id[k]) return false;
    }
    for (int dashed = 0; dashed < 2; ++dashed) {
        for (uint32_t rg = 0; rg < n_rng; ++rg) {
            const md_ring_flags_t rf = md_ring_flags(rings, rg);
            const uint32_t rn = (uint32_t)md_ring_size(rings, rg);
            if (!(rf & MD_RING_FLAG_AROMATIC) || ((rf & MD_RING_FLAG_FUSED_AROMATIC) != 0) != (dashed != 0)) continue;
            if (rn < 3 || rn > 2 + MD_RENDER_MOL_RING_SIZES) continue;
            const int32_t* ra = md_ring_atoms(rings, rg);
            uint32_t loc[2 + MD_RENDER_MOL_RING_SIZES], edge[2 + MD_RENDER_MOL_RING_SIZES];
            bool all = true;
            for (uint32_t l = 0; l < rn && all; ++l) {
                loc[l] = og_local(g, ra[l]);
                all = loc[l] != UINT32_MAX && g->ok[loc[l]];
            }
            for (uint32_t l = 0; l < rn && all; ++l) {      /* each bonded to the next */
                const uint32_t x = loc[l], y = loc[(l + 1) % rn];
                edge[l] = UINT32_MAX;
                for (uint32_t q = g->off[x]; q < g->off[x + 1] && edge[l] == UINT32_MAX; ++q) {
                    if ((uint32_t)g->nbr[q] == y && md_bond_kind((md_bond_flags_t)og_flags(g, q)) == MD_BOND_KIND_COVALENT) edge[l] = (uint32_t)g->nbr_edge[q];
                }
                all = edge[l] != UINT32_MAX;
            }
            if (!all) continue;
            const uint32_t k = rn - 3;
            for (uint32_t l = 0; l < rn; ++l) {
                o->ar_atoms[k][(size_t)o->ar_n[k] * rn + l] = og_atom(g, loc[l]);
                covered[edge[l]] = 1;
            }
            o->ar_id[k][o->ar_n[k]++] = ring_id + rg;
            o->ar_d[k] += dashed ? 1u : 0u;
        }
    }

    /* the dashed partners: the delocalized bonds, the aromatic ones no circle covers */
    for (uint32_t j = 0; j < nc; ++j) {
        const ocand_t* c = &cand[j];
        const uint32_t f = c->flags;
        const bool aromatic    = (f & MD_BOND_FLAG_AROMATIC) && !covered[c->edge];
        const bool delocalized = (f & MD_BOND_FLAG_DELOCALIZED) && !(f & MD_BOND_FLAG_AROMATIC);
        if (!(aromatic || delocalized) || md_bond_kind((md_bond_flags_t)f) != MD_BOND_KIND_COVALENT || !g->ok[c->a] || !g->ok[c->b] || c->a == c->b) continue;
        uint32_t r[2];
        if (aromatic) { r[0] = aromatic_ref(g, c->a, c->b); r[1] = aromatic_ref(g, c->b, c->a); }
        else          delocalized_refs(g, c->a, c->b, r);
        o->pt_atoms[2 * o->n_prt + 0] = og_atom(g, c->a);
        o->pt_atoms[2 * o->n_prt + 1] = og_atom(g, c->b);
        o->pt_ref[2 * o->n_prt + 0] = og_ref_atom(g, r[0]);
        o->pt_ref[2 * o->n_prt + 1] = og_ref_atom(g, r[1]);
        o->pt_id[o->n_prt++] = c->id;
    }
    return true;
}

/* The layout of an orders' arrays at o (the update's sides when `sides`),
   as offsets; the end */
static uint64_t orders_layout(md_render_mol_orders_t* L, const orders_host_t* h, uint64_t o, bool sides) {
    const uint32_t n_all = h->n_ord[0] + h->n_ord[1];
    L->order_count[0] = h->n_ord[0];
    L->order_count[1] = h->n_ord[1];
    L->order_atoms = o; o = align256(o + (uint64_t)n_all * 8u);
    L->order_points = o; o = align256(o + (uint64_t)n_all * 8u);     /* the update's */
    L->order_id    = o; o = align256(o + (uint64_t)n_all * 4u);
    L->order_ref   = o; o = align256(o + (uint64_t)h->n_ord[0] * 16u);
    for (uint32_t k = 0; k < MD_RENDER_MOL_RING_SIZES; ++k) {
        L->aromatic_count[k]  = h->ar_n[k];
        L->aromatic_dashed[k] = h->ar_d[k];
        L->aromatic_atoms[k]  = o; o = align256(o + (uint64_t)h->ar_n[k] * (3u + k) * 4u);
        L->aromatic_points[k] = o; o = align256(o + (uint64_t)h->ar_n[k] * (3u + k) * 4u);
        L->aromatic_id[k]     = o; o = align256(o + (uint64_t)h->ar_n[k] * 4u);
    }
    L->partner_count = h->n_prt;
    L->partner_atoms = o; o = align256(o + (uint64_t)h->n_prt * 8u);
    L->partner_points = o; o = align256(o + (uint64_t)h->n_prt * 8u);
    L->partner_id    = o; o = align256(o + (uint64_t)h->n_prt * 4u);
    L->partner_ref   = o; o = align256(o + (uint64_t)h->n_prt * 8u);
    L->side          = 0;
    if (sides) { L->side = o; o = align256(o + ((uint64_t)h->n_ord[0] + h->n_prt) * 16u); }
    return o;
}

static void orders_image(uint8_t* img, const md_render_mol_orders_t* L, const orders_host_t* h) {
    const uint32_t n_all = h->n_ord[0] + h->n_ord[1];
    memcpy(img + L->order_atoms, h->od_atoms, (size_t)n_all * 8u);
    memcpy(img + L->order_id,    h->od_id,    (size_t)n_all * 4u);
    memcpy(img + L->order_ref,   h->od_ref,   (size_t)h->n_ord[0] * 16u);
    for (uint32_t k = 0; k < MD_RENDER_MOL_RING_SIZES; ++k) {
        memcpy(img + L->aromatic_atoms[k], h->ar_atoms[k], (size_t)h->ar_n[k] * (3u + k) * 4u);
        memcpy(img + L->aromatic_id[k],    h->ar_id[k],    (size_t)h->ar_n[k] * 4u);
    }
    memcpy(img + L->partner_atoms, h->pt_atoms, (size_t)h->n_prt * 8u);
    memcpy(img + L->partner_id,    h->pt_id,    (size_t)h->n_prt * 4u);
    memcpy(img + L->partner_ref,   h->pt_ref,   (size_t)h->n_prt * 8u);
}

/* The offsets of a layout at `base` */
static void orders_at(md_render_mol_orders_t* out, const md_render_mol_orders_t* L, md_gpu_addr_t base) {
    *out = *L;
    out->order_atoms = base + L->order_atoms;
    out->order_points = base + L->order_points;
    out->order_id    = base + L->order_id;
    out->order_ref   = base + L->order_ref;
    for (uint32_t k = 0; k < MD_RENDER_MOL_RING_SIZES; ++k) {
        out->aromatic_atoms[k] = base + L->aromatic_atoms[k];
        out->aromatic_points[k] = base + L->aromatic_points[k];
        out->aromatic_id[k]    = base + L->aromatic_id[k];
    }
    out->partner_atoms = base + L->partner_atoms;
    out->partner_points = base + L->partner_points;
    out->partner_id    = base + L->partner_id;
    out->partner_ref   = base + L->partner_ref;
    out->side          = L->side ? base + L->side : 0;
}

/* A kind's identity: its atoms relative to the first and their types, its bonds' places */
static uint32_t kind_hash(const uint32_t* atoms, uint32_t na, const md_particle_type_idx_t* types, const uint32_t* local, uint32_t nb) {
    uint32_t h = 0x811C9DC5u ^ (na * 0x9E3779B1u) ^ (nb * 0x85EBCA77u);
    #define MIX(w) do { h ^= (w); h *= 0x01000193u; h ^= h >> 15; } while (0)
    for (uint32_t i = 1; i < na; ++i) MIX(atoms[i] - atoms[0]);
    if (types) for (uint32_t i = 0; i < na; ++i) MIX((uint32_t)types[atoms[i]]);
    for (uint32_t j = 0; j < nb; ++j) MIX(local[j]);
    #undef MIX
    return h;
}

/* The per-frame block (scratch of the update) */
#define SCAN_BLOCK 1024u
typedef struct dyn_layout_t {
    uint64_t points, velocity, params, cell, mol_slot, cnt, sums, run_sums, bb_axis, bb_flip, na_axis, ord_side, prt_side, lip_axis, size, size_velocity;
    uint64_t pk_words, pk_w, pk_box, pk_blocks;    /* packed points (md_render_mol_topo_t.packed_points); 0 without */
    uint64_t pk_vbox;                              /* packed, with velocities: the velocities' boxes per block */
    uint32_t scan_n, scan_blocks, run_blocks;
} dyn_layout_t;

/* The points in cluster order, what is drawn: float4 (position, w),
   written whole by every update; w is the point's type (its atom's,
   the topology's atom_type) or the caller's radius for its atom. Then the
   scratch of the regroup. Then the backbone's axes (float4 per control
   point, md_render's) and the orientation's memory: per control point
   whether the next one's axis is turned against it, then a word naming the
   topology instance that wrote them (none yet: no memory). The nucleic
   band's axes (float4 per control point). The double bonds' sides and the
   partners' (float4 each, md_render's). The axes of the sterols' slabs. The points and their velocities
   include the derived points (after the atoms') and the residues' (after those). Last, only in a block
   allocated with them, the points' velocities.
   Not packed positions apart (1dd0efd6): fewer bytes per update, but
   md_render reads the points several times a frame, much of it scattered,
   and a 12-byte position straddles 32-byte sectors (raster after positions
   changed 15.66 -> 16.60 ms on the GTX 1060, +0.3 on the M4).
   Packed (packed_points): no float4 points but per point a word (10 bits an
   axis in its block's box), and per block of 64 of a region (the atoms',
   the derived points', the level of detail's) a float4 box: 4.25 bytes a
   point, not 16; the raster as fast (M4, 1M atoms: 2.27 / 1.79 / 12.49 ms
   spacefill near / far / licorice near against 2.27 / 1.90 / 12.19 as
   floats). No w but the level of detail's radii (they change with the
   frame): md_render reads the others' from the topology, the static
   points' types (atom_type, uint16), the small molecules' and the derived
   points' from their runs' templates (types; radii), the caller's radii per
   atom (md_render_points_t.radius_by_attr). Mitochondrion: 4126 MB
   unpacked, 2421 packed with w, 1599 without. Velocities likewise: a word
   per point in its block's velocity box (pk_vbox), not half3, each writer
   packing its block (put_vel); mitochondrion with velocities 3674 -> 2850
   MB, the updates as fast (M4, 1M atoms, frames cubic + velocity 0.41 ->
   0.37 ms). */
/* Points packed (md_render_mol_topo_t.packed_points) unless MDR_FLOAT_POINTS=1, for comparisons */
static bool mdr_packed_points(void) {
    extern char* getenv(const char*);
    const char* e = getenv("MDR_FLOAT_POINTS");
    return !(e && e[0] == '1');
}

static dyn_layout_t dyn_layout(uint32_t n_sys, uint32_t n_atoms, uint32_t n_small, uint32_t n_mol, uint32_t n_sbonds, uint32_t cells, uint32_t n_cp, uint32_t n_na, uint32_t n_der, uint32_t n_dbl, uint32_t n_prt, uint32_t n_slab, uint32_t n_lod, bool packed) {
    dyn_layout_t L;
    L.scan_n      = cells + 1;
    L.scan_blocks = (L.scan_n + SCAN_BLOCK - 1) / SCAN_BLOCK;
    L.run_blocks  = n_mol ? (n_mol + SCAN_BLOCK - 1) / SCAN_BLOCK : 0;   /* the runs' starts: a scan over the molecules */
    uint64_t o = 0;
    const uint64_t all = (uint64_t)n_atoms + n_der + n_lod;
    L.pk_blocks = packed ? ((uint64_t)n_atoms + 63u) / 64u + ((uint64_t)n_der + 63u) / 64u + ((uint64_t)n_lod + 63u) / 64u : 0;
    L.pk_words = L.pk_w = L.pk_box = 0;
    L.points   = o; o = align256(o + (packed ? 0 : all * 16u));
    if (packed) {
        L.pk_words = o; o = align256(o + all * 4u);
        L.pk_w     = o; o = align256(o + (uint64_t)n_lod * 4u);   /* the level of detail's radii: the others' are the topology's */
        L.pk_box   = o; o = align256(o + L.pk_blocks * 16u);
    }
    L.params   = o; o = align256(o + 16u * 4u);
    L.cell     = o; o = align256(o + 32u * 4u);        /* the positions' cell, as a frame's words */
    L.mol_slot = o; o = align256(o + (uint64_t)n_mol * 16u);
    L.cnt      = o; o = align256(o + (uint64_t)L.scan_n * 16u);
    L.sums     = o; o = align256(o + (uint64_t)L.scan_blocks * 16u);
    L.run_sums = o; o = align256(o + (uint64_t)L.run_blocks * 4u);
    L.bb_axis  = o; o = align256(o + (uint64_t)n_cp * 16u);
    L.bb_flip  = o; o = align256(o + ((uint64_t)n_cp + 1u) * 4u);
    L.na_axis  = o; o = align256(o + (uint64_t)n_na * 16u);
    L.ord_side = o; o = align256(o + (uint64_t)n_dbl * 16u);
    L.prt_side = o; o = align256(o + (uint64_t)n_prt * 16u);
    L.lip_axis = o; o = align256(o + (uint64_t)n_slab * 16u);
    L.size = o;
    L.velocity  = o; o = align256(o + ((uint64_t)n_atoms + n_der + n_lod) * (packed ? 4u : 8u));   /* packed: 10 bits an axis */
    L.pk_vbox   = o; o = align256(o + L.pk_blocks * 16u);
    L.size_velocity = o;
    return L;
}

static dyn_layout_t dyn_of(const md_render_mol_topo_t* t) {
    return dyn_layout(t->atom_count, t->point_count, t->small_atom_count, t->small_molecule_count, t->small_bond_count, t->grid_cells, t->backbone_count, t->nucleic_count, t->derived_count, t->orders.order_count[0], t->orders.partner_count, t->lipid_tube_count[2], t->lod_point_count, t->packed_points != 0);
}

/* The frames block: each slot's parameters (32 words), then the slots' frames
   (x, y, z per point in 16 bits each, three words to two points). A regroup's
   old points of the small atoms are the upload's temp memory */
typedef struct frames_layout_t {
    uint64_t params, frame, buffers, size;
} frames_layout_t;

static uint64_t frame_bytes(uint32_t n_atoms) { return ((3ull * n_atoms + 1u) / 2u) * 4u; }

static frames_layout_t frames_layout(uint32_t n_atoms, uint32_t slots) {
    frames_layout_t L;
    uint64_t o = 0;
    L.params    = o; o = align256(o + (uint64_t)slots * 128u);
    L.frame     = align256(frame_bytes(n_atoms));
    L.buffers   = o; o += (uint64_t)slots * L.frame;
    L.size = o;
    return L;
}

/* ---- Plan ------------------------------------------------------------------------- */

/* Greedy packing of units (runs of atoms) into clusters of at most CLUSTER;
   a unit larger than that is split into chunks */
typedef struct packer_t {
    uint32_t* order;       /* atoms out                 */
    uint32_t* offset;      /* cluster offsets out       */
    uint32_t  count;       /* clusters closed           */
    uint32_t  fill;        /* atoms in the open cluster */
    uint32_t  pos;         /* atoms written             */
} packer_t;

static void pack_close(packer_t* p) {
    if (p->fill) { p->count++; p->offset[p->count] = p->pos; p->fill = 0; }
}

static void pack_unit(packer_t* p, const uint32_t* atoms, uint32_t n) {
    if (n > CLUSTER) {
        pack_close(p);
        for (uint32_t i = 0; i < n; i += CLUSTER) {
            uint32_t m = n - i < CLUSTER ? n - i : CLUSTER;
            memcpy(p->order + p->pos, atoms + i, m * 4u);
            p->pos += m; p->fill = m;
            pack_close(p);
        }
        return;
    }
    if (p->fill + n > CLUSTER) pack_close(p);
    memcpy(p->order + p->pos, atoms, n * 4u);
    p->pos += n; p->fill += n;
}


/* ---- The level of detail (md_render_mol_topo_t: lod_*) -------------------------- */

#define LOD_SPLIT    16.0f   /* a residue (a molecule's run of atoms of none) heavier than this is cut into pieces, */
#define LOD_PIECE    10.0f   /* ... about equal and at most this heavy; lighter ones of a molecule, bonded, merge up to it */
#define LOD_CHILDREN 4u      /* points of a level a point of the next stands for, at most */
#define LOD_STEP MD_RENDER_MOL_LOD_STEP
_Static_assert(LOD_CHILDREN == 4u, "MD_RENDER_MOL_LOD_STEP is 4^(-1/3)");
#define LOD_WIDE_LEVEL 2u    /* the level from which a point's sums are a group's (lod_points_wide): runs of ~300 atoms */

typedef struct lod_level_t {
    uint32_t  count, keyed, clusters, keyed_clusters;
    uint32_t* range;     /* [2 count]: its static points [begin, end) */
    uint32_t* atom;      /* the atom it stands for */
    uint32_t* res;       /* the residue of its first atom, UINT32_MAX for none */
    uint32_t* coff;      /* [clusters + 1] */
    int32_t*  cmol;      /* [clusters]: their molecule */
    uint32_t* key;       /* per point (the keyed ones): its point at the next level */
} lod_level_t;

/* An atom's weight: its volume in carbons, a hydrogen none (it goes with the heavy atom before it); 1 without radii */
static float lod_weight(const md_system_t* sys, uint32_t a) {
    if (md_atom_atomic_number(&sys->atom, a) == 1) return 0.0f;
    const float r = sys->atom.type.radius && sys->atom.type_idx ? sys->atom.type.radius[sys->atom.type_idx[a]] : 0.0f;
    return r > 0.0f ? (r * r * r) * (1.0f / (1.7f * 1.7f * 1.7f)) : 1.0f;
}

/* Whether atom a is within two bonds of one of the atoms at [b0, b1) (pos: atom -> index, UINT32_MAX for none):
   near enough for a sphere over them, where the file's order comes to an atom before what it is bonded to (a
   choline's methyls before their N); has: whether it has bonds */
static bool lod_bonded(const md_system_t* sys, const uint32_t* pos, uint32_t a, uint32_t b0, uint32_t b1, bool* has) {
    md_bond_iter_t it = md_bond_iter(&sys->bond, (size_t)a);
    for (; md_bond_iter_has_next(&it); md_bond_iter_next(&it)) {
        const uint32_t b = (uint32_t)md_bond_iter_atom_index(&it);
        if (has) *has = true;
        if (pos[b] >= b0 && pos[b] < b1) return true;
        md_bond_iter_t jt = md_bond_iter(&sys->bond, (size_t)b);
        for (; md_bond_iter_has_next(&jt); md_bond_iter_next(&jt)) {
            const uint32_t k = pos[md_bond_iter_atom_index(&jt)];
            if (k >= b0 && k < b1) return true;
        }
    }
    return false;
}

/* The first level's pieces of a unit (atoms[0, n): a residue's atoms of one molecule, a molecule's run of atoms of
   no residue, an atom of no molecule): itself while it weighs at most LOD_SPLIT, else pieces of consecutive atoms,
   each its share of the weight left, at most LOD_PIECE, cut short where the next heavy atom is not within two bonds
   of it (the file's order going back along the molecule: from the end of a lipid's tail to its glycerol), where the
   atoms have bonds; a hydrogen goes with the heavy atom before it. Their lengths in len, their count returned. at: atom ->
   UINT32_MAX, left so. */
static uint32_t lod_pieces(const md_system_t* sys, const uint32_t* atoms, uint32_t n, uint32_t* at, uint32_t* len) {
    float W = 0.0f;
    for (uint32_t i = 0; i < n; ++i) W += lod_weight(sys, atoms[i]);
    if (W <= LOD_SPLIT) { len[0] = n; return 1; }
    for (uint32_t i = 0; i < n; ++i) at[atoms[i]] = i;
    uint32_t m = 0;
    float left = W;
    for (uint32_t k = 0; k < n; ) {
        const float pieces = MD_MAX(ceilf(left / LOD_PIECE - 1e-3f), 1.0f), share = left / pieces;
        float acc = 0.0f;
        uint32_t e = k;
        for (; e < n; ++e) {
            const float w = lod_weight(sys, atoms[e]);
            if (w == 0.0f) continue;
            if (acc > 0.0f) {
                if (acc + 0.5f * w > share) break;
                bool has = false;
                if (!lod_bonded(sys, at, atoms[e], k, e, &has) && has) break;
            }
            acc += w;
        }
        len[m++] = e - k;
        left -= acc;
        k = e;
    }
    for (uint32_t i = 0; i < n; ++i) at[atoms[i]] = UINT32_MAX;
    return m;
}

/* Packs a unit by its pieces, marking where each starts in pstart (by the static point): 2 a unit whole, 1 a piece */
static void pack_pieces(packer_t* p, uint8_t* pstart, const md_system_t* sys, const uint32_t* atoms, uint32_t n, uint32_t* at, uint32_t* len) {
    if (!n) return;
    const uint32_t m = lod_pieces(sys, atoms, n, at, len);
    for (uint32_t i = 0, o = 0; i < m; o += len[i++]) {
        pstart[p->pos] = m > 1 ? 1 : 2;           /* where it goes: pack_unit closes the cluster first, if it must */
        pack_unit(p, atoms + o, len[i]);
    }
}

static bool lod_alloc(lod_level_t* L, uint32_t points, md_temp_scope_t temp) {
    memset(L, 0, sizeof(*L));
    L->range = md_temp_alloc(temp, ((size_t)points + 1) * 8u);
    L->atom  = md_temp_alloc(temp, ((size_t)points + 1) * 4u);
    L->res   = md_temp_alloc(temp, ((size_t)points + 1) * 4u);
    L->coff  = md_temp_alloc(temp, ((size_t)points + 2) * 4u);
    L->cmol  = md_temp_alloc(temp, ((size_t)points + 1) * 4u);
    L->key   = md_temp_alloc(temp, ((size_t)points + 1) * 4u);
    return L->range && L->atom && L->res && L->coff && L->cmol && L->key;
}

/* The clusters of a level's points: up to CLUSTER consecutive of a molecule (mol: each point's) */
static void lod_cluster(lod_level_t* L, const int32_t* mol) {
    L->clusters = 0;
    uint32_t fill = 0;
    for (uint32_t k = 0; k < L->count; ++k) {
        if (k == 0 || mol[k] != L->cmol[L->clusters - 1] || fill == CLUSTER) {
            L->coff[L->clusters] = k;
            L->cmol[L->clusters++] = mol[k];
            fill = 0;
        }
        fill++;
    }
    L->coff[L->clusters] = L->count;
}

/* Puts the clusters of more than one point of a molecule first (those that the next level stands in for), and
   renumbers the level before's keys */
static bool lod_order(lod_level_t* L, uint32_t* key_before, uint32_t n_before, md_temp_scope_t temp) {
    uint32_t* perm  = md_temp_alloc(temp, ((size_t)L->count + 1) * 4u);
    uint32_t* range = md_temp_alloc(temp, ((size_t)L->count + 1) * 8u);
    uint32_t* atom  = md_temp_alloc(temp, ((size_t)L->count + 1) * 4u);
    uint32_t* res   = md_temp_alloc(temp, ((size_t)L->count + 1) * 4u);
    uint32_t* coff  = md_temp_alloc(temp, ((size_t)L->clusters + 2) * 4u);
    int32_t*  cmol  = md_temp_alloc(temp, ((size_t)L->clusters + 1) * 4u);
    if (!perm || !range || !atom || !res || !coff || !cmol) return false;
    uint32_t k = 0, c = 0;
    for (int pass = 0; pass < 2; ++pass) {
        for (uint32_t i = 0; i < L->clusters; ++i) {
            const uint32_t b = L->coff[i], e = L->coff[i + 1];
            const bool keyed = e - b > 1u && L->cmol[i] >= 0;
            if (keyed != (pass == 0)) continue;
            coff[c] = k;
            cmol[c++] = L->cmol[i];
            for (uint32_t p = b; p < e; ++p, ++k) {
                perm[p] = k;
                range[2 * k] = L->range[2 * p]; range[2 * k + 1] = L->range[2 * p + 1];
                atom[k] = L->atom[p];
                res[k]  = L->res[p];
            }
        }
        if (pass == 0) { L->keyed = k; L->keyed_clusters = c; }
    }
    coff[c] = k;
    memcpy(L->range, range, (size_t)L->count * 8u);
    memcpy(L->atom,  atom,  (size_t)L->count * 4u);
    memcpy(L->res,   res,   (size_t)L->count * 4u);
    memcpy(L->coff,  coff,  ((size_t)L->clusters + 1) * 4u);
    memcpy(L->cmol,  cmol,  (size_t)L->clusters * 4u);
    for (uint32_t i = 0; i < n_before; ++i) key_before[i] = perm[key_before[i]];
    return true;
}

/* The levels (lv[0 .. returned)), over the static points order[0, n_static) in their clusters coff, and each static
   point's first level point (*atom_key); UINT32_MAX when out of memory. A point lies within one cluster of the level
   before: its centroid within their bounds. */
static uint32_t lod_build(lod_level_t lv[MD_RENDER_MOL_LOD_LEVELS], uint32_t** atom_key, const md_system_t* sys, const uint32_t* order,
                          const uint8_t* pstart, uint32_t n_static, const uint32_t* coff, uint32_t n_clusters, const int32_t* mol_of,
                          md_temp_scope_t temp) {
    const uint32_t n = (uint32_t)sys->atom.count;
    const md_residue_data_t* R = &sys->residue;
    uint32_t* pos    = md_temp_alloc(temp, ((size_t)n + 1) * 4u);       /* atom -> static point */
    uint32_t* res_of = md_temp_alloc(temp, ((size_t)n + 1) * 4u);
    int32_t*  pmol   = md_temp_alloc(temp, ((size_t)n_static + 1) * 4u);
    uint32_t* akey   = md_temp_alloc(temp, ((size_t)n_static + 1) * 4u);
    if (!pos || !res_of || !pmol || !akey || !lod_alloc(&lv[0], n_static, temp)) return UINT32_MAX;
    *atom_key = akey;
    for (uint32_t i = 0; i < n; ++i) { pos[i] = UINT32_MAX; res_of[i] = UINT32_MAX; }
    for (uint32_t k = 0; k < n_static; ++k) pos[order[k]] = k;
    for (size_t r = 0; r < R->count; ++r) {
        const uint32_t e = R->atom_offset[r + 1] < n ? R->atom_offset[r + 1] : n;
        for (uint32_t i = R->atom_offset[r]; i < e; ++i) res_of[i] = (uint32_t)r;
    }

    /* The first level: per cluster of atoms, its pieces (as packed: a cluster holds them whole, but for a piece of
       more than CLUSTER atoms), consecutive light units whole of a molecule merged while bonded and at most
       LOD_PIECE together */
    lod_level_t* L = &lv[0];
    for (uint32_t c = 0; c < n_clusters; ++c) {
        uint32_t open = UINT32_MAX;          /* the point a light unit may join: the last, itself of light units */
        float    open_w = 0.0f;
        for (uint32_t k = coff[c]; k < coff[c + 1]; ) {
            const uint32_t kind = pstart[k] ? pstart[k] : 1u;
            uint32_t u = k + 1;
            while (u < coff[c + 1] && !pstart[u]) ++u;
            float W = 0.0f;
            for (uint32_t j = k; j < u; ++j) W += lod_weight(sys, order[j]);
            const int32_t mol = mol_of[order[k]];
            bool joins = false;
            if (kind == 2u && open != UINT32_MAX && mol >= 0 && mol == mol_of[order[L->range[2 * open]]] && open_w + W <= LOD_PIECE)
                for (uint32_t j = k; j < u && !joins; ++j) joins = lod_bonded(sys, pos, order[j], L->range[2 * open], k, NULL);
            if (joins) {
                L->range[2 * open + 1] = u;
                open_w += W;
            } else {
                open = kind == 2u ? L->count : UINT32_MAX;
                open_w = W;
                L->range[2 * L->count] = k; L->range[2 * L->count + 1] = u; L->count++;
            }
            k = u;
        }
    }
    if (!L->count || 2u * L->count > n_static) return 0;    /* hardly fewer than the atoms: none */
    for (uint32_t p = 0; p < L->count; ++p) {
        /* its atom: the CA, else its first carbon, else its first heavy atom (or bead), else its first. Coloured by
           element, a carbon's grey is the one colour nearest a residue's mix on average (one of its atoms by a
           hash kept the mix over many residues, but at this scale each sphere is seen, and the speckle is the
           larger error; its first atom made a nucleic acid all P). */
        uint32_t ca = UINT32_MAX, carbon = UINT32_MAX, heavy = UINT32_MAX;
        for (uint32_t j = L->range[2 * p]; j < L->range[2 * p + 1] && ca == UINT32_MAX; ++j) {
            const uint32_t a = order[j];
            const md_atomic_number_t z = md_atom_atomic_number(&sys->atom, a);
            if (z == 6 || z == 0) {
                const md_str_t nm = md_atom_name(&sys->atom, a);
                if (nm.len == 2 && nm.ptr[0] == 'C' && nm.ptr[1] == 'A') ca = a;
            }
            if (carbon == UINT32_MAX && z == 6) carbon = a;
            if (heavy == UINT32_MAX && z != 1) heavy = a;
        }
        L->atom[p] = ca != UINT32_MAX ? ca : carbon != UINT32_MAX ? carbon : heavy != UINT32_MAX ? heavy : order[L->range[2 * p]];
        for (uint32_t j = L->range[2 * p]; j < L->range[2 * p + 1]; ++j) akey[j] = p;
        pmol[p] = mol_of[order[L->range[2 * p]]];
        L->res[p] = res_of[order[L->range[2 * p]]];
    }
    lod_cluster(L, pmol);

    /* Each next level: per cluster of the one before of more than one point, runs of up to LOD_CHILDREN, about
       equal, cut where the next is not within two bonds of the run (a point of atoms of no bonds: joining its
       neighbour in the molecule's order); a level of more than 3/4 of the points it runs over not made */
    uint32_t levels = 1;
    while (levels < MD_RENDER_MOL_LOD_LEVELS) {
        lod_level_t* P = &lv[levels - 1];
        if (!lod_order(P, levels == 1 ? akey : lv[levels - 2].key, levels == 1 ? n_static : lv[levels - 2].keyed, temp)) return UINT32_MAX;
        if (!P->keyed) break;
        L = &lv[levels];
        if (!lod_alloc(L, P->keyed, temp)) return UINT32_MAX;
        for (uint32_t c = 0; c < P->keyed_clusters; ++c) {
            const uint32_t c1 = P->coff[c + 1];
            for (uint32_t s = P->coff[c]; s < c1; ) {
                const uint32_t left = c1 - s, runs = (left + LOD_CHILDREN - 1u) / LOD_CHILDREN, share = (left + runs - 1u) / runs;
                const uint32_t b0 = P->range[2 * s];
                uint32_t e = s + 1;
                for (; e < c1 && e - s < share; ++e) {
                    bool joins = false, has = false;
                    for (uint32_t j = P->range[2 * e]; j < P->range[2 * e + 1] && !joins; ++j) joins = lod_bonded(sys, pos, order[j], b0, P->range[2 * e], &has);
                    if (!joins && has) break;       /* bonded elsewhere; without bonds (a model of beads unbonded): its neighbour in the molecule's order */
                }
                L->range[2 * L->count] = b0; L->range[2 * L->count + 1] = P->range[2 * (e - 1) + 1];
                L->atom[L->count] = P->atom[s];
                L->res[L->count]  = P->res[s];
                for (uint32_t j = s; j < e; ++j) P->key[j] = L->count;
                pmol[L->count] = P->cmol[c];
                L->count++;
                s = e;
            }
        }
        if (4u * L->count > 3u * P->keyed) {       /* hardly coarser: none, the one before the last */
            P->keyed = P->keyed_clusters = 0;
            L->count = 0;
            break;
        }
        lod_cluster(L, pmol);
        levels++;
    }
    if (levels == MD_RENDER_MOL_LOD_LEVELS) { lv[levels - 1].keyed = lv[levels - 1].keyed_clusters = 0; }
    return levels;
}

/* ---- The cartoon of lipids and of coarse grained nucleic acids: viamd's
   cartoon_glyphs, on derived points ------------------------------------- */

#define LIPID_HEAD_SCALE        1.6f    /* a head of n heavy atoms: 1.6 cbrt(n), 4.3 for a phosphatidyl choline's 20 */
#define LIPID_HEAD_MIN          1.8f
#define LIPID_HEAD_MAX          7.0f
#define LIPID_ATOMS_PER_BEAD    4.0f    /* what a Martini bead stands for */
#define LIPID_TAIL_RADIUS       1.1f
#define STEROL_HALF_THICKNESS   1.0f    /* the ring system of a sterol: a slab as thick as a chain, */
#define STEROL_HALF_WIDTH       2.0f    /* twice as wide, */
#define STEROL_SECTION          3.2f    /* its sections a ring apart */
#define BACKBONE_TUBE_RADIUS    1.5f    /* its round tube (cartoon.tube; without a profile) */
#define NUCLEIC_ROD_RADIUS      1.0f    /* a nucleotide's rod past the tube band (cartoon.rod_radius) */
#define SKELETON_RADIUS         1.5f    /* without its rings to lay it out: a round tube */

enum { LIPID_TUBE_CHAIN = 0, LIPID_TUBE_SKELETON, LIPID_TUBE_SLAB, LIPID_TUBES };
enum { LIPID_SPHERE_ALWAYS = 0, LIPID_SPHERE_ONE, LIPID_SPHERE_TWO, LIPID_SPHERES };

static bool atom_is_bead(const md_system_t* sys, size_t i) {
    return md_atom_particle_kind(&sys->atom, i) != MD_PARTICLE_ATOM && md_atom_atomic_number(&sys->atom, i) == 0;
}

/* The P of a phosphate, or a Martini phosphate bead (PO and digits: PO4,
   PO41; not the P1 .. P5 of an inositol's phosphates, of the head group) */
static bool is_phosphate_center(const md_system_t* sys, int32_t atom) {
    const md_atomic_number_t z = md_atom_atomic_number(&sys->atom, (size_t)atom);
    if (z != 0) return z == 15;
    const md_str_t name = md_atom_name(&sys->atom, (size_t)atom);
    if (name.len < 3 || name.ptr[0] != 'P' || name.ptr[1] != 'O') return false;
    for (size_t i = 2; i < name.len; ++i) if (name.ptr[i] < '0' || name.ptr[i] > '9') return false;
    return true;
}

/* The atom a head takes its colour from: its heaviest element (the P of a
   phospholipid, the O of a sterol), for beads the phosphate bead */
static int32_t head_color_atom(const md_system_t* sys, const int32_t* atoms, size_t n) {
    int32_t best = atoms[0];
    md_atomic_number_t best_z = md_atom_atomic_number(&sys->atom, (size_t)atoms[0]);
    for (size_t k = 0; k < n; ++k) {
        const md_atomic_number_t z = md_atom_atomic_number(&sys->atom, (size_t)atoms[k]);
        if (z > best_z) { best = atoms[k]; best_z = z; }
        if (best_z == 0 && is_phosphate_center(sys, atoms[k])) best = atoms[k];
    }
    return best;
}

static float head_radius(const md_system_t* sys, const int32_t* atoms, size_t n) {
    const float heavy = (float)n * (atom_is_bead(sys, (size_t)atoms[0]) ? LIPID_ATOMS_PER_BEAD : 1.0f);
    const float r = LIPID_HEAD_SCALE * cbrtf(heavy);
    return r < LIPID_HEAD_MIN ? LIPID_HEAD_MIN : r > LIPID_HEAD_MAX ? LIPID_HEAD_MAX : r;
}

static int32_t head_local(const int32_t* atoms, size_t n, int32_t atom) {
    size_t lo = 0, hi = n;
    while (lo < hi) { const size_t mid = (lo + hi) / 2; if (atoms[mid] < atom) lo = mid + 1; else hi = mid; }
    return (lo < n && atoms[lo] == atom) ? (int32_t)lo : -1;
}

/* The connected parts of the head's atoms that keep, through bonds between such */
static int32_t head_label_parts(int32_t* label, const uint8_t* keep, const md_system_t* sys, const int32_t* atoms, size_t n, int32_t* stack) {
    for (size_t i = 0; i < n; ++i) label[i] = -1;
    int32_t count = 0;
    for (size_t i = 0; i < n; ++i) {
        if (!keep[i] || label[i] != -1) continue;
        size_t top = 0;
        stack[top++] = (int32_t)i;
        label[i] = count;
        while (top > 0) {
            const int32_t a = stack[--top];
            md_bond_iter_t it = md_bond_iter(&sys->bond, (size_t)atoms[a]);
            for (; md_bond_iter_has_next(&it); md_bond_iter_next(&it)) {
                const int32_t b = head_local(atoms, n, md_bond_iter_atom_index(&it));
                if (b >= 0 && keep[b] && label[b] == -1) { label[b] = count; stack[top++] = b; }
            }
        }
        ++count;
    }
    return count;
}

/* A head split at its phosphates (viamd's split_head): the parts the tails
   hang off (the backbone: a glycerol and its esters), then the head group
   with the phosphates (a phosphocholine), a group per connected part. The
   Martini beads split alike, NC3 PO4 | GL1 GL2. None for a head without a
   phosphate, with nothing beyond it or before it, or a tail off a phosphate. */
typedef struct head_split_t {
    md_array(int32_t)  atoms;
    md_array(uint32_t) offset;
    md_array(uint8_t)  outer;
} head_split_t;

static bool split_head(head_split_t* out, const md_system_t* sys, const int32_t* atoms, size_t n, const int32_t* anchors, size_t num_anchors, md_allocator_i* alloc) {
    if (n < 2 || num_anchors == 0) return false;
    uint8_t* center   = md_alloc(alloc, n);
    uint8_t* keep     = md_alloc(alloc, n);
    uint8_t* anchored = md_alloc(alloc, n);
    int32_t* label    = md_alloc(alloc, n * sizeof(int32_t));
    int32_t* olabel   = md_alloc(alloc, n * sizeof(int32_t));
    int32_t* stack    = md_alloc(alloc, n * sizeof(int32_t));
    bool any = false;
    for (size_t i = 0; i < n; ++i) { center[i] = is_phosphate_center(sys, atoms[i]); keep[i] = !center[i]; any |= center[i] != 0; }
    if (!any) return false;
    const int32_t parts = head_label_parts(label, keep, sys, atoms, n, stack);
    memset(anchored, 0, n);
    for (size_t k = 0; k < num_anchors; ++k) {
        const int32_t a = head_local(atoms, n, anchors[k]);
        if (a < 0 || center[a]) return false;
        anchored[label[a]] = 1;
    }
    for (size_t i = 0; i < n; ++i) keep[i] = center[i] || !anchored[label[i]];
    const int32_t outer = head_label_parts(olabel, keep, sys, atoms, n, stack);
    int32_t inner = 0;
    for (int32_t p = 0; p < parts; ++p) inner += anchored[p] ? 1 : 0;
    if (outer == 0 || inner == 0) return false;
    md_array_push(out->offset, 0u, alloc);
    for (int32_t p = 0; p < parts; ++p) {
        if (!anchored[p]) continue;
        for (size_t i = 0; i < n; ++i) if (!center[i] && label[i] == p) md_array_push(out->atoms, atoms[i], alloc);
        md_array_push(out->offset, (uint32_t)md_array_size(out->atoms), alloc);
        md_array_push(out->outer, (uint8_t)0, alloc);
    }
    for (int32_t p = 0; p < outer; ++p) {
        for (size_t i = 0; i < n; ++i) if (olabel[i] == p) md_array_push(out->atoms, atoms[i], alloc);
        md_array_push(out->offset, (uint32_t)md_array_size(out->atoms), alloc);
        md_array_push(out->outer, (uint8_t)1, alloc);
    }
    return true;
}

/* The glyphs as the plan builds them: points are derived (der), at point
   base + their index; the spheres' points per variant; the tubes as md_render
   SPLINES indices per kind; per control point of the slabs, its r, a and the
   point its axis points at */
typedef struct glyph_build_t {
    derived_build_t*   der;
    uint32_t           base;
    const uint32_t*    inv;             /* atom -> point (UINT32_MAX: not resident) */
    uint32_t           n;
    md_allocator_i*    alloc;
    md_array(uint32_t) sphere[LIPID_SPHERES];
    md_array(uint32_t) tube[LIPID_TUBES];
    uint32_t           open[LIPID_TUBES];
    md_array(float)    slab_r;
    md_array(float)    slab_a;
    md_array(uint32_t) slab_side;
    int32_t            ref;             /* the atom the points are taken whole about (-1: their first's) */
    md_array(int32_t)  m;               /* scratch: a point's members and weights */
    md_array(float)    mw;
} glyph_build_t;

/* A point of atoms (weights w, NULL: the mean) standing for attr, with the
   radius w, at their images nearest the ref (a first member of weight 0:
   the derived points' rule, so the points of one lipid stay together across
   the cell); UINT32_MAX where an atom is not resident */
static uint32_t gpoint(glyph_build_t* g, const int32_t* atoms, size_t n, int32_t attr, float radius, const float* w) {
    if (n == 0) return UINT32_MAX;
    for (size_t k = 0; k < n; ++k) if (atoms[k] < 0 || (uint32_t)atoms[k] >= g->n || g->inv[atoms[k]] == UINT32_MAX) return UINT32_MAX;
    const bool lead = g->ref >= 0 && g->ref != atoms[0] && (uint32_t)g->ref < g->n && g->inv[g->ref] != UINT32_MAX;
    md_array_shrink(g->m, 0);
    md_array_shrink(g->mw, 0);
    if (lead) { md_array_push(g->m, g->ref, g->alloc); md_array_push(g->mw, 0.0f, g->alloc); }
    for (size_t k = 0; k < n; ++k) { md_array_push(g->m, atoms[k], g->alloc); md_array_push(g->mw, w ? w[k] : 1.0f / (float)n, g->alloc); }
    return g->base + derived_add(g->der, g->m, g->mw, (uint32_t)md_array_size(g->m), (uint32_t)attr, radius);
}

static void gtube_point(glyph_build_t* g, uint32_t k, uint32_t p, float r, float a, uint32_t side) {
    if (p == UINT32_MAX) return;
    md_array_push(g->tube[k], p, g->alloc);
    if (k == LIPID_TUBE_SLAB) {
        md_array_push(g->slab_r, r, g->alloc);
        md_array_push(g->slab_a, a, g->alloc);
        md_array_push(g->slab_side, side, g->alloc);
    }
}

/* Closes the tube of kind k: two control points at least, else none */
static void gtube_end(glyph_build_t* g, uint32_t k) {
    const uint32_t beg = g->open[k], end = (uint32_t)md_array_size(g->tube[k]);
    if (end - beg >= 2) {
        g->tube[k][beg]     |= MD_RENDER_SPLINE_FIRST;
        g->tube[k][end - 1] |= MD_RENDER_SPLINE_LAST;
    } else {
        md_array_shrink(g->tube[k], beg);
        if (k == LIPID_TUBE_SLAB) { md_array_shrink(g->slab_r, beg); md_array_shrink(g->slab_a, beg); md_array_shrink(g->slab_side, beg); }
    }
    g->open[k] = (uint32_t)md_array_size(g->tube[k]);
}

/* viamd's sterol_slab: the ring system of a sterol as a slab, a tube
   through the middle of its rings in sections along it, flat in their plane,
   from the head's point and on along the side chain as a chain. Laid out once
   from the reference positions: the long axis and the width are the first
   two principal axes of the ring atoms (the ring beads R1 .. R6 of a coarse
   grained one); a section a share of the ring atoms on either side of the
   long axis, about STEROL_SECTION along it, its axis towards those on the
   one side. False where they cannot lay it out: a round tube then. */
/* The atoms of a span of the lipids (md_lipid_span_t) as indices of the
   system, in buf (reused: emptied first) */
static const int32_t* span_atoms(md_array(int32_t)* buf, md_lipid_span_t s, md_allocator_i* alloc) {
    md_array_resize(*buf, s.count, alloc);
    for (size_t k = 0; k < s.count; ++k) (*buf)[k] = md_lipid_span_at(s, k);
    return *buf;
}

static bool sterol_slab(glyph_build_t* g, const md_system_t* sys, const md_lipid_data_t* L, uint32_t t, uint32_t head_point, const uint8_t* in_ring, md_allocator_i* temp) {
    md_array(int32_t) atoms_buf = NULL;
    md_array(int32_t) spine_buf = NULL;
    const size_t num_atoms = md_lipid_tail_atom_count(L, t);
    const int32_t* atoms = span_atoms(&atoms_buf, md_lipid_tail_atoms(L, t), temp);
    const size_t len = md_lipid_tail_spine_size(L, t);
    const int32_t* spine = span_atoms(&spine_buf, md_lipid_tail_spine(L, t), temp);
    const md_system_state_t* refs = &sys->reference;
    if (!refs->xyz || refs->num_atoms != sys->atom.count || len == 0) return false;
    md_array(int32_t) ring = NULL;
    for (size_t k = 0; k < num_atoms; ++k) {
        const int32_t i = atoms[k];
        bool r;
        if (atom_is_bead(sys, (size_t)i)) {
            const md_str_t nm = md_atom_name(&sys->atom, (size_t)i);
            r = nm.len >= 2 && nm.ptr[0] == 'R' && nm.ptr[1] >= '0' && nm.ptr[1] <= '9';
        } else {
            r = in_ring && in_ring[i] && md_atom_atomic_number(&sys->atom, (size_t)i) != MD_Z_H;
        }
        if (r) md_array_push(ring, i, temp);
    }
    const size_t n = md_array_size(ring);
    if (n < 3) return false;
    const int32_t anchor = md_lipid_tail_anchor_beg(L, t);
    md_float3_t* d = md_alloc(temp, n * sizeof(md_float3_t));
    for (size_t k = 0; k < n; ++k) d[k] = md_float3_sub(refs->xyz[ring[k]], refs->xyz[anchor]);
    if (md_unitcell_flags(&refs->unitcell)) md_geom_min_image((float*)d, 0, n, &refs->unitcell);
    md_float3_t c = md_float3_zero();
    for (size_t k = 0; k < n; ++k) c = md_float3_add(c, d[k]);
    c = md_float3_mul1(c, 1.0f / (float)n);
    md_float3x3_t M;
    memset(&M, 0, sizeof(M));
    for (size_t k = 0; k < n; ++k) {
        const md_float3_t x = md_float3_sub(d[k], c);
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) M.elem[i][j] += x.elem[i] * x.elem[j];
    }
    const md_float3x3_eigen_t eig = md_float3x3_eigen(M);
    md_float3_t axis = eig.vectors.col[0];
    const md_float3_t width = eig.vectors.col[1];
    if (md_float3_dot(c, axis) < 0.0f) axis = md_float3_mul1(axis, -1.0f);   /* from the head */
    float* along  = md_alloc(temp, n * sizeof(float));
    float* across = md_alloc(temp, n * sizeof(float));
    float lo = FLT_MAX, hi = -FLT_MAX;
    for (size_t k = 0; k < n; ++k) {
        const md_float3_t x = md_float3_sub(d[k], c);
        along[k]  = md_float3_dot(x, axis);
        across[k] = md_float3_dot(x, width);
        lo = MD_MIN(lo, along[k]);
        hi = MD_MAX(hi, along[k]);
    }
    md_array(int32_t) pos = NULL;
    md_array(int32_t) neg = NULL;
    for (size_t k = 0; k < n; ++k) { if (across[k] > 0.0f) md_array_push(pos, (int32_t)k, temp); else md_array_push(neg, (int32_t)k, temp); }
    const size_t np = md_array_size(pos), nn = md_array_size(neg);
    if (np == 0 || nn == 0) return false;
    for (int side = 0; side < 2; ++side) {          /* each side in order along the axis */
        int32_t* a = side ? neg : pos;
        const size_t m = side ? nn : np;
        for (size_t i = 1; i < m; ++i) {
            const int32_t x = a[i];
            size_t j = i;
            while (j > 0 && along[a[j - 1]] > along[x]) { a[j] = a[j - 1]; --j; }
            a[j] = x;
        }
    }
    int sections = (int)((hi - lo) / STEROL_SECTION + 0.5f);
    sections = MD_CLAMP(sections, 1, (int)MD_MIN(np, nn));
    const float flat = STEROL_HALF_WIDTH - STEROL_HALF_THICKNESS;
    md_array(int32_t)  group  = NULL;
    md_array(uint32_t) points = NULL;
    md_array(uint32_t) sides  = NULL;
    for (int sec = 0; sec < sections; ++sec) {
        const size_t pb = (size_t)sec * np / (size_t)sections, pe = (size_t)(sec + 1) * np / (size_t)sections;
        const size_t nb = (size_t)sec * nn / (size_t)sections, ne = (size_t)(sec + 1) * nn / (size_t)sections;
        md_array_shrink(group, 0);
        for (size_t i = pb; i < pe; ++i) md_array_push(group, ring[pos[i]], temp);
        const size_t m = md_array_size(group);
        for (size_t i = nb; i < ne; ++i) md_array_push(group, ring[neg[i]], temp);
        const uint32_t p  = gpoint(g, group, md_array_size(group), group[0], 0.0f, NULL);
        const uint32_t sd = gpoint(g, group, m, group[0], 0.0f, NULL);
        if (p == UINT32_MAX || sd == UINT32_MAX) return false;    /* (its points so far are left unused) */
        md_array_push(points, p, temp);
        md_array_push(sides, sd, temp);
    }
    /* the dummies of a coarse grained sterol (VOH V1 V2 ...), its rings' mass: of the ring system */
    size_t chain_beg = 0;
    for (size_t k = 0; k < len; ++k) {
        const int32_t i = spine[k];
        bool r;
        if (atom_is_bead(sys, (size_t)i)) {
            const md_str_t nm = md_atom_name(&sys->atom, (size_t)i);
            r = (nm.len >= 2 && nm.ptr[0] == 'R' && nm.ptr[1] >= '0' && nm.ptr[1] <= '9') || (nm.len >= 1 && nm.ptr[0] == 'V');
        } else {
            r = in_ring && in_ring[i] && md_atom_atomic_number(&sys->atom, (size_t)i) != MD_Z_H;
        }
        if (r) chain_beg = k + 1;
    }
    const uint32_t first_side = sides[0], last_side = sides[md_array_size(sides) - 1];
    gtube_point(g, LIPID_TUBE_SLAB, head_point, STEROL_HALF_THICKNESS, 0.0f, first_side);
    for (size_t i = 0; i < md_array_size(points); ++i) gtube_point(g, LIPID_TUBE_SLAB, points[i], STEROL_HALF_THICKNESS, flat, sides[i]);
    size_t k = chain_beg;
    if (k < len && !atom_is_bead(sys, (size_t)spine[k])) {
        for (; k + 1 < len; k += 2) gtube_point(g, LIPID_TUBE_SLAB, gpoint(g, spine + k, 2, spine[k], 0.0f, NULL), LIPID_TAIL_RADIUS, 0.0f, last_side);
        k = len - 1;
    }
    for (; k < len; ++k) gtube_point(g, LIPID_TUBE_SLAB, gpoint(g, spine + k, 1, spine[k], 0.0f, NULL), LIPID_TAIL_RADIUS, 0.0f, last_side);
    gtube_end(g, LIPID_TUBE_SLAB);
    return true;
}

typedef struct tube_root_t { uint32_t head; int32_t anchor; uint32_t point; uint32_t size; } tube_root_t;

/* viamd's build_lipids: per lipid a sphere for each head (at the centre of
   its heavy atoms, sized by how many: head_radius), or for a head that
   splits at its phosphate (split_head) one sphere and, for the other
   variant, one for each part (a point without a sphere where its tails
   start); a tube for each tail from the head's (or its part's) point over the
   atom it hangs off and along its spine, a control point per two atoms (an
   atomistic chain's zigzag smoothed away) or per bead, on to the head a
   spanning chain joins (a bolalipid); a sterol's ring system a slab
   (sterol_slab). A lipid whose heads and tails are not known: one sphere for
   all of it. Every point of a lipid at the images nearest its first's
   (the derived points' rule: their first member). */
static void build_lipids(glyph_build_t* g, const md_system_t* sys, md_allocator_i* temp) {
    const md_lipid_data_t* L = &sys->lipid;
    if (!L->count || !L->head_offset || !L->tail_offset) return;
    uint8_t* in_ring = NULL;
    const size_t num_rings = md_ring_data_count(&sys->ring);
    if (num_rings) {
        in_ring = md_alloc(temp, sys->atom.count + 1);
        memset(in_ring, 0, sys->atom.count + 1);
        for (size_t r = 0; r < num_rings; ++r) {
            const int32_t* ra = md_ring_atoms(&sys->ring, r);
            for (size_t k = 0; k < md_ring_size(&sys->ring, r); ++k) if ((size_t)ra[k] < sys->atom.count) in_ring[ra[k]] = 1;
        }
    }
    /* Each lipid's scratch (its heads' splits, roots, buffers) in the thread's other arena, given back after it, not
       kept to the plan's end (mitochondrion, 6.7M lipids: 1.4 GB) */
    md_temp_scope_t scratch = md_temp_begin_avoid(temp);
    md_allocator_i* st = md_temp_allocator(scratch);
    const md_temp_mark_t mark = md_temp_mark(scratch);
    md_array(tube_root_t) roots = NULL;
    md_array(int32_t) anchors = NULL;
    md_array(int32_t) head_buf = NULL;    /* a head's atoms, of the system */
    md_array(int32_t) spine_buf = NULL;   /* a tail's spine, of the system */
    md_array(int32_t) whole = NULL;
    for (size_t l = 0; l < L->count; ++l) {
        md_temp_reset(scratch, mark);
        roots = NULL; anchors = NULL; head_buf = NULL; spine_buf = NULL; whole = NULL;
        const uint32_t h0 = L->head_offset[l], h1 = L->head_offset[l + 1];
        const uint32_t t0 = L->tail_offset[l], t1 = L->tail_offset[l + 1];
        g->ref = -1;
        if (h1 == h0) {
            md_array_shrink(whole, 0);
            const md_lipid_span_t residues = md_lipid_residues(L, l);
            for (size_t c = 0; c < residues.count; ++c) {
                const md_urange_t r = md_system_residue_atom_range(sys, (size_t)md_lipid_span_at(residues, c));
                for (uint32_t i = r.beg; i < r.end; ++i) if (md_atom_atomic_number(&sys->atom, i) != MD_Z_H) md_array_push(whole, (int32_t)i, st);
            }
            const size_t n = md_array_size(whole);
            if (!n) continue;
            const uint32_t p = gpoint(g, whole, n, head_color_atom(sys, whole, n), head_radius(sys, whole, n), NULL);
            if (p != UINT32_MAX) md_array_push(g->sphere[LIPID_SPHERE_ALWAYS], p, g->alloc);
            continue;
        }
        md_array_shrink(roots, 0);
        g->ref = md_lipid_head_atom_count(L, h0) ? md_lipid_span_at(md_lipid_head_atoms(L, h0), 0) : -1;     /* every point in its first head atom's image */
        for (uint32_t h = h0; h < h1; ++h) {
            const size_t n = md_lipid_head_atom_count(L, h);
            const int32_t* atoms = span_atoms(&head_buf, md_lipid_head_atoms(L, h), st);
            if (!n) continue;
            const int32_t color = head_color_atom(sys, atoms, n);
            md_array_shrink(anchors, 0);
            for (uint32_t t = t0; t < t1; ++t) {
                if (md_lipid_tail_head_beg(L, t) == h) md_array_push(anchors, md_lipid_tail_anchor_beg(L, t), st);
                if (md_lipid_tail_head_end(L, t) == h && md_lipid_tail_anchor_end(L, t) != -1) md_array_push(anchors, md_lipid_tail_anchor_end(L, t), st);
            }
            head_split_t split = { 0 };
            if (!split_head(&split, sys, atoms, n, anchors, md_array_size(anchors), st)) {
                const uint32_t p = gpoint(g, atoms, n, color, head_radius(sys, atoms, n), NULL);
                if (p != UINT32_MAX) md_array_push(g->sphere[LIPID_SPHERE_ALWAYS], p, g->alloc);
                md_array_push(roots, ((tube_root_t){ h, -1, p, (uint32_t)n }), st);
                continue;
            }
            const uint32_t one = gpoint(g, atoms, n, color, head_radius(sys, atoms, n), NULL);
            if (one != UINT32_MAX) md_array_push(g->sphere[LIPID_SPHERE_ONE], one, g->alloc);
            for (uint32_t k = 0; k + 1 < (uint32_t)md_array_size(split.offset); ++k) {
                const int32_t* ga = split.atoms + split.offset[k];
                const size_t   gn = split.offset[k + 1] - split.offset[k];
                const int32_t  gc = head_color_atom(sys, ga, gn);
                const uint32_t ps = gpoint(g, ga, gn, gc, head_radius(sys, ga, gn), NULL);
                if (ps != UINT32_MAX) md_array_push(g->sphere[LIPID_SPHERE_TWO], ps, g->alloc);
                if (split.outer[k]) continue;
                const uint32_t root = gpoint(g, ga, gn, gc, 0.0f, NULL);
                for (size_t a = 0; a < md_array_size(anchors); ++a) {
                    if (head_local(ga, gn, anchors[a]) >= 0) md_array_push(roots, ((tube_root_t){ h, anchors[a], root, (uint32_t)gn }), st);
                }
            }
        }
        for (uint32_t t = t0; t < t1; ++t) {
            const size_t len = md_lipid_tail_spine_size(L, t);
            if (!len) continue;
            const int32_t* spine = span_atoms(&spine_buf, md_lipid_tail_spine(L, t), st);
            const bool skeleton = md_lipid_tail_kind(L, t) == MD_LIPID_TAIL_SKELETON;
            const uint32_t kind = skeleton ? LIPID_TUBE_SKELETON : LIPID_TUBE_CHAIN;
            const bool beads = atom_is_bead(sys, (size_t)spine[0]);
            /* from the head's (or its part's) point, over the atom it hangs off */
            const int32_t anchor_beg = md_lipid_tail_anchor_beg(L, t);
            const uint32_t head_beg = md_lipid_tail_head_beg(L, t);
            tube_root_t beg = { head_beg, -1, UINT32_MAX, 0 };
            for (size_t i = 0; i < md_array_size(roots); ++i) {
                if (roots[i].head != head_beg) continue;
                if (roots[i].anchor == anchor_beg) { beg = roots[i]; break; }
                if (roots[i].anchor == -1) beg = roots[i];
            }
            if (beg.point == UINT32_MAX) continue;
            if (skeleton && sterol_slab(g, sys, L, t, beg.point, in_ring, st)) continue;
            gtube_point(g, kind, beg.point, 0.0f, 0.0f, UINT32_MAX);
            if (beg.size > 1) gtube_point(g, kind, gpoint(g, &anchor_beg, 1, spine[0], 0.0f, NULL), 0.0f, 0.0f, UINT32_MAX);
            size_t k = 0;
            if (!beads) {
                for (; k + 1 < len; k += 2) gtube_point(g, kind, gpoint(g, spine + k, 2, spine[k], 0.0f, NULL), 0.0f, 0.0f, UINT32_MAX);
                k = len - 1;
            }
            for (; k < len; ++k) gtube_point(g, kind, gpoint(g, spine + k, 1, spine[k], 0.0f, NULL), 0.0f, 0.0f, UINT32_MAX);
            /* a spanning chain on to its other head */
            const int32_t  anchor_end = md_lipid_tail_anchor_end(L, t);
            const uint32_t head_end   = md_lipid_tail_head_end(L, t);
            if (anchor_end != -1 && head_end != UINT32_MAX) {
                tube_root_t end = { head_end, -1, UINT32_MAX, 0 };
                for (size_t i = 0; i < md_array_size(roots); ++i) {
                    if (roots[i].head != head_end) continue;
                    if (roots[i].anchor == anchor_end) { end = roots[i]; break; }
                    if (roots[i].anchor == -1) end = roots[i];
                }
                if (end.point != UINT32_MAX) {
                    if (end.size > 1) gtube_point(g, kind, gpoint(g, &anchor_end, 1, spine[len - 1], 0.0f, NULL), 0.0f, 0.0f, UINT32_MAX);
                    gtube_point(g, kind, end.point, 0.0f, 0.0f, UINT32_MAX);
                }
            }
            gtube_end(g, kind);
        }
    }
    g->ref = -1;
    md_temp_end(scratch);
}

/* ---- Coarse grained nucleic acids: the rings of an ideal base where its
   beads are (viamd's coarse_grained_base) ---- */
#define NUCLEOBASE_MAX_REAL    4u
#define NUCLEOBASE_MAX_CORNERS 9u
typedef struct nucleobase_t {
    char        base;           /* A, C, G, T or U */
    uint8_t     num_beads;      /* of the base, real and virtual */
    uint8_t     num_real;       /* the beads the ring atoms are weighted sums of */
    const char* real[NUCLEOBASE_MAX_REAL];
    uint8_t     num_corners;    /* 6 for a pyrimidine, 9 for a purine */
    float       weight[NUCLEOBASE_MAX_CORNERS][NUCLEOBASE_MAX_REAL];
} nucleobase_t;

#include "md_render_mol_nucleobases.inl"

static const uint32_t NUCLEOBASE_RING6[6] = { 0, 1, 2, 3, 4, 5 };    /* N1 C2 N3 C4 C5 C6 */
static const uint32_t NUCLEOBASE_RING5[5] = { 3, 4, 6, 7, 8 };       /* C4 C5 N7 C8 N9 */

/* DA, A, RA, and those of a terminal one (DA5, A3); 0 for none */
static char nucleotide_base(md_str_t name) {
    while (name.len > 1 && (name.ptr[name.len - 1] == '3' || name.ptr[name.len - 1] == '5')) name.len -= 1;
    char c = 0;
    if (name.len == 1) c = name.ptr[0];
    else if (name.len == 2 && (name.ptr[0] == 'D' || name.ptr[0] == 'R')) c = name.ptr[1];
    return (c == 'A' || c == 'C' || c == 'G' || c == 'T' || c == 'U') ? c : 0;
}

/* The corners' points of a coarse grained base (out: 6 or 9, N1 C2 N3 C4 C5
   C6 [N7 C8 N9]), each a weighted sum of its real beads; how many, 0 for a
   base of none of the models (another name, number of beads, a bead missing) */
static uint32_t coarse_grained_base(glyph_build_t* g, const md_system_t* sys, int32_t res, uint32_t out[NUCLEOBASE_MAX_CORNERS]) {
    if (res < 0) return 0;
    const char base = nucleotide_base(md_system_residue_name(sys, (size_t)res));
    if (!base) return 0;
    const md_urange_t range = md_system_residue_atom_range(sys, (size_t)res);
    uint32_t beads = 0;
    for (uint32_t i = range.beg; i < range.end; ++i) beads += (md_atom_flags(&sys->atom, i) & MD_ATOM_FLAG_NUCLEOBASE) ? 1u : 0u;
    const nucleobase_t* t = NULL;
    for (size_t e = 0; e < sizeof(cartoon_nucleobases) / sizeof(cartoon_nucleobases[0]) && !t; ++e) {
        if (cartoon_nucleobases[e].base == base && cartoon_nucleobases[e].num_beads == beads) t = &cartoon_nucleobases[e];
    }
    if (!t) return 0;
    int32_t real[NUCLEOBASE_MAX_REAL];
    for (uint32_t k = 0; k < t->num_real; ++k) {
        real[k] = -1;
        for (uint32_t i = range.beg; i < range.end && real[k] < 0; ++i) if (md_str_eq_cstr(md_atom_name(&sys->atom, i), t->real[k])) real[k] = (int32_t)i;
        if (real[k] < 0) return 0;
    }
    for (uint32_t k = 0; k < t->num_corners; ++k) {
        out[k] = gpoint(g, real, t->num_real, real[0], 0.0f, t->weight[k]);
        if (out[k] == UINT32_MAX) return 0;
    }
    return t->num_corners;
}

/* The plan's memory (the mitochondrion's rest, 83M of 121M atoms: 37.5 GB, its topology 1 GB): what the block's image
   reads to the end in temp; a stage's own scratch in `scratch` (the thread's other arena), given back to a mark at the
   stage's end; the derived points' runs and templates in arenas of their own (der_arena, an array each:
   derived_build_t). md_render_mol_plan owns both. */
static bool plan_body(md_render_mol_plan_t* out, const md_system_t* sys, const md_bitset_t* resident, md_temp_scope_t temp,
                      md_temp_scope_t scratch, md_allocator_i* der_arena[DER_ARRAYS]);

bool md_render_mol_plan(md_render_mol_plan_t* out, const md_system_t* sys, const md_bitset_t* resident, md_temp_scope_t temp) {
    if (!out || !sys) return false;
    memset(out, 0, sizeof(*out));
    md_temp_scope_t scratch   = md_temp_begin_avoid(temp.arena);
    md_allocator_i* der_arena[DER_ARRAYS] = { 0 };
    bool ok = true;
    for (int k = 0; k < DER_ARRAYS; ++k) ok = ok && (der_arena[k] = md_vm_arena_create(md_temp_arena_reservation_size())) != NULL;
    ok = ok && plan_body(out, sys, resident, temp, scratch, der_arena);
    for (int k = 0; k < DER_ARRAYS; ++k) if (der_arena[k]) md_vm_arena_destroy(der_arena[k]);
    md_temp_end(scratch);
    return ok;
}

static bool plan_body(md_render_mol_plan_t* out, const md_system_t* sys, const md_bitset_t* resident, md_temp_scope_t temp,
                      md_temp_scope_t scratch, md_allocator_i* der_arena[DER_ARRAYS]) {
    // The bonds read as arrays here (bpair, bflag): compact ones (md_bond_data_t, COMPACT) expanded in the scope, but
    // not their connectivity (the mitochondrion's 2.5 GB, to the plan's end): what walks the bonds walks sys's own (its
    // templates', md_bond_iter); the bond orders' graph builds one for the stage when it has candidates
    md_render_mol_topo_t* T = &out->layout;
    const uint32_t n      = (uint32_t)sys->atom.count;
    const uint32_t nb_sys = (uint32_t)(sys->bond.count + sys->bond.interaction_count);
    const md_atom_pair_t*  bpair = sys->bond.explicit_pairs;
    const md_bond_flags_t* bflag = sys->bond.explicit_flags;
    if (md_bond_data_compact(&sys->bond) && nb_sys) {
        md_atom_pair_t*  p = md_temp_alloc(temp, (size_t)nb_sys * sizeof(md_atom_pair_t));
        md_bond_flags_t* f = md_temp_alloc(temp, (size_t)nb_sys * sizeof(md_bond_flags_t));
        if (!p || !f) return false;
        md_bond_get(p, f, &sys->bond, 0, nb_sys);
        bpair = p;
        bflag = f;
    }
    T->topology_version = sys->topology_version;
    T->atom_count       = n;

    /* The resident atoms: all, or the members of `resident` below n */
    uint8_t* res = NULL;
    uint32_t n_res = n;
    if (resident) {
        res = md_temp_alloc_zero(temp, (size_t)n + 1);
        if (!res) return false;
        n_res = 0;
        md_bitset_iter_t it = md_bitset_iter_range(*resident, 0, n);
        while (md_bitset_iter_next(&it)) { res[it.idx] = 1; n_res++; }
        if (n_res == n) res = NULL;          /* all of them: no rank needed */
    }
    #define RES(a) (!res || res[a])
    T->point_count = n_res;

    /* The bonds kept: both ends resident (and atoms at all) */
    uint32_t* kept = md_temp_alloc(temp, ((size_t)nb_sys + 1) * 4u);
    if (!kept) return false;
    uint32_t nb = 0;
    for (uint32_t i = 0; i < nb_sys; ++i) {
        uint32_t a = (uint32_t)bpair[i].idx[0], b = (uint32_t)bpair[i].idx[1];
        if (a < n && b < n && RES(a) && RES(b)) kept[nb++] = i;
    }
    T->bond_count = nb;
    #define BA(j) ((uint32_t)bpair[kept[j]].idx[0])
    #define BB(j) ((uint32_t)bpair[kept[j]].idx[1])

    /* Molecules, and which are small */
    const md_molecule_data_t* M = &sys->molecule;
    const uint32_t n_mol = (uint32_t)M->count;
    int32_t*  mol_of = md_temp_alloc(temp, ((size_t)n + 1) * sizeof(int32_t));
    uint8_t*  small  = md_temp_alloc_zero(temp, (size_t)n_mol + 1);
    if (!mol_of || !small) return false;
    for (uint32_t i = 0; i < n; ++i) mol_of[i] = -1;
    /* small[m]: 1 for a small molecule (by its size in the system), 2 for one
       with resident atoms (those are in the tables) */
    uint32_t small_mols = 0, small_atoms = 0;
    for (uint32_t m = 0; m < n_mol; ++m) {
        uint32_t b = M->offset[m], e = M->offset[m + 1], r = 0;
        const md_molecule_t mm = md_system_molecule(sys, m);
        for (uint32_t k = b; k < e; ++k) {
            int32_t a = md_molecule_atom(&mm, k - b);
            if (a >= 0 && (uint32_t)a < n) { mol_of[a] = (int32_t)m; r += RES(a); }
        }
        /* a system of one molecule (a template of replicas) has none: nothing for it to move against, and its
           atoms static points, clustered and with their level of detail */
        if (e > b && e - b <= MD_RENDER_MOL_SMALL && n_mol > 1) {
            small[m] = r ? 2 : 1;
            if (r) { small_mols++; small_atoms += r; }
        }
    }
    #define IS_SMALL(a) (mol_of[a] >= 0 && small[mol_of[a]])

    /* Static atoms: whole residues (a heavy one by its pieces), in file
       order, packed up to CLUSTER, never across molecules; then whatever no
       residue holds, in file order */
    uint32_t* order  = md_temp_alloc(temp, ((size_t)n + 1) * 4u);
    uint32_t* coff   = md_temp_alloc_zero(temp, ((size_t)n + 2) * 4u);
    const md_temp_mark_t sorted_mark = md_temp_mark(scratch);         /* (to the bonds' sort) */
    uint8_t*  placed = md_temp_alloc_zero(scratch, (size_t)n + 1);
    uint32_t* tmp    = md_temp_alloc(scratch, ((size_t)n + 1) * 4u);
    uint32_t* cl_of  = md_temp_alloc(scratch, ((size_t)n + 1) * 4u);
    if (!order || !coff || !placed || !tmp || !cl_of) return false;
    packer_t P = { order, coff, 0, 0, 0 };
    const md_residue_data_t* R = &sys->residue;
    /* Packed by the pieces of the level of detail's first level (lod_pieces), so that a cluster holds its pieces
       whole: a residue's atoms of each molecule; then a molecule's run of atoms of no residue, in file order (a
       molecule's own clusters: a cluster's bounds over one molecule, and the level of detail within them) */
    uint8_t*  pstart = md_temp_alloc_zero(temp, (size_t)n + 1);        /* per static point: a piece's start, its kind */
    uint32_t* at     = md_temp_alloc(temp, ((size_t)n + 1) * 4u);
    uint32_t* plen   = md_temp_alloc(scratch, ((size_t)n + 1) * 4u);
    if (!pstart || !at || !plen) return false;
    for (uint32_t i = 0; i < n; ++i) at[i] = UINT32_MAX;
    int32_t prev_mol = -2;
    for (size_t r = 0; r < R->count; ++r) {
        uint32_t b = R->atom_offset[r], e = R->atom_offset[r + 1], k = 0;
        if (e > n) e = n;
        for (uint32_t i = b; i < e; ++i) if (!placed[i] && !IS_SMALL(i) && RES(i)) { placed[i] = 1; tmp[k++] = i; }
        for (uint32_t u0 = 0; u0 < k; ) {
            const int32_t mol = mol_of[tmp[u0]];
            uint32_t u1 = u0 + 1;
            if (mol >= 0) while (u1 < k && mol_of[tmp[u1]] == mol) ++u1;
            if (mol != prev_mol) pack_close(&P);
            prev_mol = mol;
            pack_pieces(&P, pstart, sys, tmp + u0, u1 - u0, at, plen);
            u0 = u1;
        }
    }
    pack_close(&P);
    prev_mol = -2;
    for (uint32_t i = 0; i < n; ) {
        if (placed[i] || IS_SMALL(i) || !RES(i)) { ++i; continue; }
        const int32_t mol = mol_of[i];
        uint32_t k = 0;
        tmp[k++] = i; placed[i] = 1;
        uint32_t j = i + 1;
        if (mol >= 0) for (; j < n; ++j) {
            if (placed[j] || IS_SMALL(j) || !RES(j)) continue;
            if (mol_of[j] != mol) break;
            tmp[k++] = j; placed[j] = 1;
        }
        if (mol != prev_mol) pack_close(&P);
        prev_mol = mol;
        pack_pieces(&P, pstart, sys, tmp, k, at, plen);
        i = j;
    }
    pack_close(&P);
    const uint32_t static_atoms = P.pos, static_clusters = P.count;
    for (uint32_t c = 0; c < static_clusters; ++c)
        for (uint32_t k = coff[c]; k < coff[c + 1]; ++k) cl_of[order[k]] = c;

    /* The level of detail (see the topology) */
    lod_level_t lv[MD_RENDER_MOL_LOD_LEVELS];
    uint32_t*   lod_atom_key = NULL;
    const uint32_t n_lod = lod_build(lv, &lod_atom_key, sys, order, pstart, static_atoms, coff, static_clusters, mol_of, temp);
    if (n_lod == UINT32_MAX) return false;
    T->lod_levels = 0;
    T->lod_point_count = 0;
    for (uint32_t j = 0; j < MD_RENDER_MOL_LOD_LEVELS; ++j) {
        if (j >= n_lod) { memset(&lv[j], 0, sizeof(lv[j])); }
        T->lod_first[j]          = T->lod_point_count;
        T->lod_count[j]          = lv[j].count;
        T->lod_keyed[j]          = lv[j].keyed;
        T->lod_cluster_count[j]  = lv[j].clusters;
        T->lod_keyed_clusters[j] = lv[j].keyed_clusters;
        T->lod_point_count      += lv[j].count;
    }
    T->lod_levels = n_lod;
    const uint32_t n_lp = T->lod_point_count;

    /* Small molecules: their atoms by molecule (slot order, the first is the
       one the grid places), and their covalent bonds */
    uint32_t* sm_index = md_temp_alloc(temp, ((size_t)n_mol + 1) * 4u);   /* molecule -> small index */
    uint32_t* sm_aoff  = md_temp_alloc(temp, ((size_t)small_mols + 1) * 4u);
    uint32_t* sm_atoms = md_temp_alloc(temp, ((size_t)small_atoms + 1) * 4u);
    uint32_t* sm_boff  = md_temp_alloc_zero(temp, ((size_t)small_mols + 2) * 4u);
    uint8_t*  local    = md_temp_alloc_zero(temp, (size_t)n + 1);     /* a small atom's place in its molecule */
    if (!sm_index || !sm_aoff || !sm_atoms || !sm_boff || !local) return false;
    {
        uint32_t k = 0, a = 0;
        for (uint32_t m = 0; m < n_mol; ++m) {
            if (small[m] != 2) continue;
            sm_index[m] = k;
            sm_aoff[k++] = a;
            uint32_t l = 0;                  /* its place among the molecule's resident atoms */
            const md_molecule_t mm = md_system_molecule(sys, m);
            for (uint32_t s = M->offset[m]; s < M->offset[m + 1]; ++s) {
                uint32_t at = (uint32_t)md_molecule_atom(&mm, s - M->offset[m]);
                if (!RES(at)) continue;
                local[at] = (uint8_t)l++;
                sm_atoms[a++] = at;
            }
        }
        sm_aoff[k] = a;
    }

    /* Bonds by kind; within a kind the static ones by the cluster of their
       first static atom (stable), then those within small molecules
       (covalent only: other kinds between small molecules are rare and stay
       static, in chunks) */
    uint32_t* bkind = md_temp_alloc(scratch, ((size_t)nb + 1) * 4u);
    uint32_t* key   = md_temp_alloc(temp, ((size_t)nb + 1) * 4u);
    if (!bkind || !key) return false;
    const uint32_t NONE = static_clusters;            /* no static atom: sorted last */
    const uint32_t nkeys = static_clusters + 2;       /* + NONE, + small            */
    const uint32_t SMALL_KEY = static_clusters + 1;
    uint32_t small_bonds = 0;
    for (uint32_t i = 0; i < nb; ++i) {
        bkind[i] = MD_RENDER_MOL_BOND_KIND(md_bond_kind(bflag ? bflag[kept[i]] : 0));
        uint32_t a = BA(i), b = BB(i);
        if (bkind[i] == COVALENT && IS_SMALL(a) && mol_of[a] == mol_of[b]) {
            key[i] = SMALL_KEY;
            sm_boff[sm_index[mol_of[a]] + 1]++;
            small_bonds++;
        } else {
            key[i] = !IS_SMALL(a) ? cl_of[a] : !IS_SMALL(b) ? cl_of[b] : NONE;
        }
    }
    for (uint32_t k = 0; k < small_mols; ++k) sm_boff[k + 1] += sm_boff[k];

    /* Counting sort by (kind, key) */
    const size_t nbuckets = (size_t)MD_RENDER_MOL_BOND_KIND_COUNT * nkeys;
    uint32_t* bucket = md_temp_alloc_zero(scratch, (nbuckets + 1) * 4u);
    uint32_t* sorted = md_temp_alloc(temp, ((size_t)nb + 1) * 4u);
    uint32_t* sm_bfill = md_temp_alloc_zero(temp, ((size_t)small_mols + 1) * 4u);
    uint32_t* sm_blocal = md_temp_alloc(temp, ((size_t)small_bonds + 1) * 4u);
    uint32_t* sm_bids   = md_temp_alloc(temp, ((size_t)small_bonds + 1) * 4u);
    if (!bucket || !sorted || !sm_bfill || !sm_blocal || !sm_bids) return false;
    for (uint32_t i = 0; i < nb; ++i) bucket[(size_t)bkind[i] * nkeys + key[i] + 1]++;
    for (size_t k = 0; k < nbuckets; ++k) bucket[k + 1] += bucket[k];
    for (uint32_t i = 0; i < nb; ++i) sorted[bucket[(size_t)bkind[i] * nkeys + key[i]]++] = i;
    for (uint32_t i = 0; i < nb; ++i) {
        if (key[i] != SMALL_KEY) continue;
        uint32_t k = sm_index[mol_of[BA(i)]];
        uint32_t j = sm_boff[k] + sm_bfill[k]++;
        sm_blocal[j] = (uint32_t)local[BA(i)] | ((uint32_t)local[BB(i)] << 16);
        sm_bids[j] = kept[i];
    }
    /* each molecule's bonds by their places (insertion: a few each), so the
       order of the system's bond list does not tell kinds apart */
    for (uint32_t k = 0; k < small_mols; ++k) {
        for (uint32_t j = sm_boff[k] + 1; j < sm_boff[k + 1]; ++j) {
            uint32_t l = sm_blocal[j], id = sm_bids[j], i = j;
            for (; i > sm_boff[k] && sm_blocal[i - 1] > l; --i) { sm_blocal[i] = sm_blocal[i - 1]; sm_bids[i] = sm_bids[i - 1]; }
            sm_blocal[i] = l; sm_bids[i] = id;
        }
    }

    /* The grid's capacity, and the clusters of every kind */
    const uint32_t cells = small_atoms ? (small_atoms + CELL_ATOMS - 1) / CELL_ATOMS : 0;
    const uint32_t bond_cells = small_bonds ? cells : 0;
    uint32_t bonds_of_kind[MD_RENDER_MOL_BOND_KIND_COUNT] = {0};
    for (uint32_t i = 0; i < nb; ++i) bonds_of_kind[bkind[i]]++;
    md_temp_reset(scratch, sorted_mark);                                /* placed, tmp, plen, cl_of, bkind, bucket */
    {
        uint32_t off = 0;
        for (uint32_t c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) { T->bond_kind_offset[c] = off; off += bonds_of_kind[c]; }
        T->bond_kind_offset[MD_RENDER_MOL_BOND_KIND_COUNT] = off;
    }
    /* Static bond clusters: a new one where the key changes or at CLUSTER */
    uint32_t* boff = md_temp_alloc(temp, ((size_t)nb + MD_RENDER_MOL_BOND_KIND_COUNT * ((size_t)cells + 2) + 1) * 4u);
    if (!boff) return false;
    uint32_t boff_base[MD_RENDER_MOL_BOND_KIND_COUNT];
    uint32_t nboff = 0;
    for (uint32_t c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) {
        const uint32_t beg = T->bond_kind_offset[c];
        const uint32_t n_static = bonds_of_kind[c] - (c == COVALENT ? small_bonds : 0);
        boff_base[c] = nboff;
        uint32_t cnt = 0, run = 0, prev = UINT32_MAX;
        for (uint32_t j = 0; j < n_static; ++j) {
            uint32_t k = key[sorted[beg + j]];
            if (j == 0 || k != prev || run == CLUSTER) { boff[nboff + cnt++] = j; run = 0; }
            prev = k; run++;
        }
        if (c == COVALENT) T->bond_cluster_count[c] = cnt + bond_cells;
        else                                  T->bond_cluster_count[c] = cnt;
        nboff += T->bond_cluster_count[c] + 1;
        /* closing entry; the covalent bonds' cell entries follow below */
        if (c != COVALENT || !bond_cells) boff[nboff - 1] = n_static;
    }

    /* The small molecules' initial grouping (before any update): in molecule
       order, cell k holding molecules [k * mols / cells, (k + 1) * mols / cells) */
    const uint32_t c0 = boff_base[COVALENT] + (T->bond_cluster_count[0] - bond_cells);
    const uint32_t static_bonds0 = bonds_of_kind[0] - small_bonds;
    {
        uint32_t m = 0, a = 0, b = 0;
        for (uint32_t k = 0; k < cells; ++k) {
            coff[static_clusters + k] = static_atoms + a;
            if (bond_cells) boff[c0 + k] = static_bonds0 + b;
            uint32_t end = (uint32_t)(((uint64_t)(k + 1) * small_mols) / cells);
            for (; m < end; ++m) {
                for (uint32_t s = sm_aoff[m]; s < sm_aoff[m + 1]; ++s) order[static_atoms + a++] = sm_atoms[s];
                b += sm_boff[m + 1] - sm_boff[m];
            }
        }
        if (cells) coff[static_clusters + cells] = static_atoms + a;
        if (bond_cells) boff[c0 + cells] = static_bonds0 + b;
    }
    /* Every atom's point (the inverse of the order), and the mixed bonds */
    uint32_t* inv = md_temp_alloc(temp, ((size_t)n + 1) * 4u);
    if (!inv) return false;
    for (uint32_t k = 0; k < n; ++k) inv[k] = UINT32_MAX;          /* not resident: no point */
    for (uint32_t k = 0; k < n_res; ++k) inv[order[k]] = k;

    /* The protein backbone's control points: a residue whose CA, C and O (a
       trace's bead) have points that stay (not in a small molecule), in pieces of consecutive
       such residues within a range of sys->protein_backbone; a piece of one
       is left out (a spline needs two) */
    const md_protein_backbone_data_t* PB = &sys->protein_backbone;
    const uint32_t n_seg = (uint32_t)PB->segment.count;
    uint32_t* cp_index = md_temp_alloc(temp, ((size_t)n_seg + 1) * 4u);
    uint32_t* cp_seg   = md_temp_alloc(temp, ((size_t)n_seg + 1) * 4u);
    uint32_t* cp_co    = md_temp_alloc(temp, ((size_t)n_seg + 1) * 8u);
    uint32_t* cp_chain = md_temp_alloc(temp, ((size_t)n_seg + 2) * 4u);
    if (!cp_index || !cp_seg || !cp_co || !cp_chain) return false;
    uint32_t n_cp = 0, n_chain = 0;
    {
        #define BB_ATOM_OK(x) ((x) >= 0 && (uint32_t)(x) < n && inv[(x)] != UINT32_MAX && !IS_SMALL((uint32_t)(x)))
        uint32_t start = 0;
        for (size_t r = 0; r < PB->range.count; ++r) {
            const uint32_t b = PB->range.offset[r], e = PB->range.offset[r + 1];
            for (uint32_t g = b; g <= e; ++g) {
                bool ok = false;
                if (g < e && g < n_seg) {
                    const md_amino_acid_atoms_t at = PB->segment.atoms[g];
                    /* a trace (coarse grained: the bead in ca) has no carbonyl: its
                       C and O are its bead, so a straight stretch of it takes the
                       perpendicular of the trace alone (bb_support) */
                    const bool trace = at.c < 0 && at.o < 0;
                    ok = BB_ATOM_OK(at.ca) && (trace || (BB_ATOM_OK(at.c) && BB_ATOM_OK(at.o)));
                    if (ok) {
                        cp_index[n_cp]       = inv[at.ca];
                        cp_seg[n_cp]         = g;
                        cp_co[2 * n_cp + 0]  = inv[trace ? at.ca : at.c];
                        cp_co[2 * n_cp + 1]  = inv[trace ? at.ca : at.o];
                        n_cp++;
                    }
                }
                if (!ok) {                       /* the piece so far ends here */
                    if (n_cp - start >= 2) {
                        cp_index[start]    |= MD_RENDER_SPLINE_FIRST;
                        cp_index[n_cp - 1] |= MD_RENDER_SPLINE_LAST;
                        cp_chain[n_chain++] = start;
                    } else {
                        n_cp = start;            /* one residue: no spline */
                    }
                    start = n_cp;
                }
            }
        }
        cp_chain[n_chain] = n_cp;
        #undef BB_ATOM_OK
    }
    T->backbone_count       = n_cp;
    T->backbone_chain_count = n_chain;

    /* The nucleic acids (viamd's cartoon_glyphs, for atomistic ranges): the
       band through each C4', in pieces as the protein's; the rings of each
       nucleotide, found from its C1' (the sugar: the ring with it; the base:
       the ring with the atom bonded to it outside the sugar, the glycosidic
       N, and the rings fused to that, sharing a bond); the stick from the
       C1' to that N. Every atom of a ring resident and static, else the
       ring is left out. */
    /* Derived points (see the topology): the coarse grained bases' rings
       (below), then the lipids' glyphs */
    derived_build_t der = { 0 };
    for (int k = 0; k < DER_ARRAYS; ++k) der.alloc[k] = der_arena[k];
    der.mol_of = mol_of; der.small = small; der.sm_index = sm_index; der.sm_aoff = sm_aoff; der.sm_atoms = sm_atoms;
    der.inv = inv; der.static_atoms = static_atoms;
    derived_init(&der);
    glyph_build_t gb;
    memset(&gb, 0, sizeof(gb));
    gb.der = &der; gb.base = n_res; gb.inv = inv; gb.n = n; gb.alloc = md_temp_allocator(temp); gb.ref = -1;

    const md_nucleic_backbone_data_t* NB = &sys->nucleic_backbone;
    const uint32_t n_nseg = NB->segment.atoms ? (uint32_t)NB->segment.count : 0;
    #define RING_PER_NUC 4u                    /* a sugar, a purine's two, one more of a modified base */
    uint32_t* na_index = md_temp_alloc(temp, ((size_t)n_nseg + 1) * 4u);
    uint32_t* na_seg   = md_temp_alloc(temp, ((size_t)n_nseg + 1) * 4u);
    uint32_t* na_face  = md_temp_alloc(temp, ((size_t)n_nseg + 1) * 4u);
    uint32_t* st_pts   = md_temp_alloc(temp, ((size_t)n_nseg + 1) * 8u);
    uint32_t* st_seg   = md_temp_alloc(temp, ((size_t)n_nseg + 1) * 4u);
    uint32_t* rd_pts   = md_temp_alloc(temp, ((size_t)n_nseg + 1) * 8u);
    uint32_t* rd_seg   = md_temp_alloc(temp, ((size_t)n_nseg + 1) * 4u);
    uint32_t* na_key   = md_temp_alloc_zero(temp, ((size_t)n_nseg + 1) * 4u);
    uint32_t* rg_pts[MD_RENDER_MOL_RING_SIZES];
    uint32_t* rg_seg[MD_RENDER_MOL_RING_SIZES];
    uint32_t  rg_n[MD_RENDER_MOL_RING_SIZES] = { 0 };
    for (uint32_t k = 0; k < MD_RENDER_MOL_RING_SIZES; ++k) {
        rg_pts[k] = md_temp_alloc(temp, ((size_t)n_nseg * RING_PER_NUC + 1) * (3u + k) * 4u);
        rg_seg[k] = md_temp_alloc(temp, ((size_t)n_nseg * RING_PER_NUC + 1) * 4u);
        if (!rg_pts[k] || !rg_seg[k]) return false;
    }
    if (!na_index || !na_seg || !na_face || !st_pts || !st_seg || !rd_pts || !rd_seg || !na_key) return false;
    uint32_t n_na = 0, n_stick = 0, n_rod = 0;
    if (n_nseg) {
        /* each atom's rings (sys->ring: 3 to 7 atoms in order around it) */
        const md_ring_data_t* RD = &sys->ring;
        const uint32_t n_rings = (uint32_t)md_ring_data_count(RD);
        const md_temp_mark_t rings_mark = md_temp_mark(scratch);
        uint32_t* ar_off  = md_temp_alloc_zero(scratch, ((size_t)n + 2) * 4u);
        if (!ar_off) return false;
        for (uint32_t r = 0; r < n_rings; ++r) {
            const int32_t* ra = md_ring_atoms(RD, r);
            for (size_t k = 0; k < md_ring_size(RD, r); ++k) if ((uint32_t)ra[k] < n) ar_off[ra[k] + 1]++;
        }
        for (uint32_t i = 0; i < n; ++i) ar_off[i + 1] += ar_off[i];
        uint32_t* ar_ring = md_temp_alloc(scratch, ((size_t)ar_off[n] + 1) * 4u);
        uint32_t* cursor  = md_temp_alloc(scratch, ((size_t)n + 1) * 4u);
        if (!ar_ring || !cursor) return false;
        memcpy(cursor, ar_off, (size_t)n * 4u);
        for (uint32_t r = 0; r < n_rings; ++r) {
            const int32_t* ra = md_ring_atoms(RD, r);
            for (size_t k = 0; k < md_ring_size(RD, r); ++k) if ((uint32_t)ra[k] < n) ar_ring[cursor[ra[k]]++] = r;
        }
        #define NA_ATOM_OK(x) ((x) >= 0 && (uint32_t)(x) < n && inv[(x)] != UINT32_MAX && !IS_SMALL((uint32_t)(x)))
        #define RING_HAS(r, x) ring_has_atom(RD, (r), (x))
        uint32_t start = 0;
        for (size_t rr = 0; rr < NB->range.count; ++rr) {
            const bool beads = md_nucleic_backbone_range_is_coarse_grained(NB, rr);
            const uint32_t b = NB->range.offset[rr], e = NB->range.offset[rr + 1];
            for (uint32_t g = b; g <= e; ++g) {
                bool band = false;
                if (beads && g < e && g < n_nseg) {
                    /* coarse grained (viamd's): the band through the sugar bead with
                       the C4' (BB2), its base the rings of an ideal one where its beads
                       are (derived points), the stick from the band to its glycosidic
                       N; its sugar not drawn (two beads tell neither pucker nor lie) */
                    const md_nucleic_acid_atoms_t at = NB->segment.atoms[g];
                    uint32_t base_n = UINT32_MAX;
                    if (NA_ATOM_OK(at.c4)) {
                        uint32_t cn[NUCLEOBASE_MAX_CORNERS];
                        gb.ref = at.c4;
                        const uint32_t nc = coarse_grained_base(&gb, sys, NB->segment.res_idx ? NB->segment.res_idx[g] : -1, cn);
                        gb.ref = -1;
                        if (nc && rg_n[3] < n_nseg * RING_PER_NUC && rg_n[2] < n_nseg * RING_PER_NUC) {
                            for (uint32_t l = 0; l < 6; ++l) rg_pts[3][(size_t)rg_n[3] * 6 + l] = cn[NUCLEOBASE_RING6[l]];
                            rg_seg[3][rg_n[3]++] = g;
                            if (nc == 9) {
                                for (uint32_t l = 0; l < 5; ++l) rg_pts[2][(size_t)rg_n[2] * 5 + l] = cn[NUCLEOBASE_RING5[l]];
                                rg_seg[2][rg_n[2]++] = g;
                            }
                            base_n = nc == 9 ? cn[8] : cn[0];
                            st_pts[2 * n_stick + 0] = inv[at.c4];
                            st_pts[2 * n_stick + 1] = base_n;
                            st_seg[n_stick++] = g;
                            /* the rod: to the ring corner farthest from the glycosidic N (N1 of a purine, C4 of a
                               pyrimidine: NUCLEOBASE corners N1 C2 N3 C4 C5 C6 N7 C8 N9) */
                            rd_pts[2 * n_rod + 0] = inv[at.c4];
                            rd_pts[2 * n_rod + 1] = nc == 9 ? cn[0] : cn[3];
                            rd_seg[n_rod++] = g;
                        }
                        band = true;
                        na_key[g]      = inv[at.c4];
                        na_index[n_na] = inv[at.c4];
                        na_seg[n_na]   = g;
                        na_face[n_na]  = base_n != UINT32_MAX ? base_n : NA_ATOM_OK(at.c1) ? inv[at.c1] : UINT32_MAX;
                        n_na++;
                    }
                } else if (g < e && g < n_nseg) {
                    const md_nucleic_acid_atoms_t at = NB->segment.atoms[g];
                    /* its rings: the sugar, then the base's */
                    uint32_t rings[2 * RING_PER_NUC], nr = 0, sugar = UINT32_MAX;
                    int32_t  glyco = -1;
                    if (at.c1 >= 0 && (uint32_t)at.c1 < n) {
                        if (ar_off[at.c1] < ar_off[at.c1 + 1]) rings[nr++] = sugar = ar_ring[ar_off[at.c1]];
                        md_bond_iter_t it = md_bond_iter(&sys->bond, (size_t)at.c1);
                        for (; md_bond_iter_has_next(&it) && glyco < 0; md_bond_iter_next(&it)) {
                            const int32_t x = md_bond_iter_atom_index(&it);
                            if (x < 0 || (uint32_t)x >= n || md_atom_atomic_number(&sys->atom, (size_t)x) == MD_Z_H) continue;
                            if (sugar != UINT32_MAX && RING_HAS(sugar, x)) continue;
                            if (ar_off[x] < ar_off[x + 1]) glyco = x;
                        }
                    }
                    const uint32_t first_base = nr;
                    if (glyco >= 0) {
                        for (uint32_t k = ar_off[glyco]; k < ar_off[glyco + 1] && nr < 2 * RING_PER_NUC; ++k) {
                            bool have = false;
                            for (uint32_t q = 0; q < nr; ++q) have |= rings[q] == ar_ring[k];
                            if (!have && ar_ring[k] != sugar) rings[nr++] = ar_ring[k];
                        }
                        for (uint32_t q = first_base; q < nr; ++q) {           /* and those fused to them */
                            const int32_t* ra = md_ring_atoms(RD, rings[q]);
                            const size_t   rn = md_ring_size(RD, rings[q]);
                            for (size_t k = 0; k < rn; ++k) {
                                for (uint32_t j = ar_off[ra[k]]; j < ar_off[ra[k] + 1] && nr < 2 * RING_PER_NUC; ++j) {
                                    const uint32_t o = ar_ring[j];
                                    bool have = o == sugar;
                                    for (uint32_t w = 0; w < nr; ++w) have |= rings[w] == o;
                                    if (have) continue;
                                    uint32_t shared = 0;
                                    for (size_t l = 0; l < rn; ++l) shared += RING_HAS(o, ra[l]) ? 1u : 0u;
                                    if (shared >= 2) rings[nr++] = o;
                                }
                            }
                        }
                    }
                    bool drew_sugar = false, drew_base_n = false;
                    for (uint32_t q = 0; q < nr; ++q) {
                        const int32_t* ra = md_ring_atoms(RD, rings[q]);
                        const uint32_t rn = (uint32_t)md_ring_size(RD, rings[q]);
                        if (rn < 3 || rn > 2 + MD_RENDER_MOL_RING_SIZES) continue;
                        const uint32_t k = rn - 3;
                        if (rg_n[k] >= n_nseg * RING_PER_NUC) continue;
                        bool all = true;
                        for (uint32_t l = 0; l < rn; ++l) all = all && NA_ATOM_OK(ra[l]);
                        if (!all) continue;
                        const bool is_sugar = rings[q] == sugar;
                        uint32_t f0 = 0;                /* from the C1', or a carbon: the colour's corner */
                        for (uint32_t l = 0; l < rn; ++l) {
                            if (is_sugar ? ra[l] == at.c1 : md_atom_atomic_number(&sys->atom, (size_t)ra[l]) == 6) { f0 = l; break; }
                        }
                        uint32_t* dst = rg_pts[k] + (size_t)rg_n[k] * rn;
                        for (uint32_t l = 0; l < rn; ++l) dst[l] = inv[ra[(f0 + l) % rn]];
                        rg_seg[k][rg_n[k]++] = g;
                        if (is_sugar) drew_sugar = true;
                        else if (glyco >= 0 && RING_HAS(rings[q], glyco)) drew_base_n = true;
                    }
                    if (drew_sugar && drew_base_n) {
                        st_pts[2 * n_stick + 0] = inv[at.c1];
                        st_pts[2 * n_stick + 1] = inv[glyco];
                        st_seg[n_stick++] = g;
                    }
                    /* the key: the C4', else the C1' */
                    na_key[g] = NA_ATOM_OK(at.c4) ? inv[at.c4] : NA_ATOM_OK(at.c1) ? inv[at.c1] : 0u;
                    /* the rod: from the C1' (the C4' is in the band, thinner than the rod: its round end stood out
                       of both faces) to the base rings' atom farthest from the glycosidic N in bonds along them (a
                       breadth-first walk over the rings' edges; the first found of the farthest) */
                    if (drew_base_n && NA_ATOM_OK(at.c1)) {
                        enum { RING_ATOMS_MAX = 2 * RING_PER_NUC * 7 };
                        int32_t  ba[RING_ATOMS_MAX];
                        uint8_t  bd[RING_ATOMS_MAX];
                        uint32_t nba = 0;
                        ba[nba] = glyco; bd[nba++] = 0;
                        for (uint32_t head = 0; head < nba; ++head) {
                            for (uint32_t q = first_base; q < nr; ++q) {
                                const int32_t* ra = md_ring_atoms(RD, rings[q]);
                                const uint32_t rn = (uint32_t)md_ring_size(RD, rings[q]);
                                for (uint32_t l = 0; l < rn; ++l) {
                                    if (ra[l] != ba[head]) continue;
                                    const int32_t nbs[2] = { ra[(l + 1) % rn], ra[(l + rn - 1) % rn] };
                                    for (uint32_t w = 0; w < 2; ++w) {
                                        bool seen = false;
                                        for (uint32_t z = 0; z < nba; ++z) seen |= ba[z] == nbs[w];
                                        if (!seen && nba < RING_ATOMS_MAX) { ba[nba] = nbs[w]; bd[nba++] = (uint8_t)(bd[head] + 1); }
                                    }
                                }
                            }
                        }
                        uint32_t far = 0;
                        for (uint32_t z = 1; z < nba; ++z) if (bd[z] > bd[far] && NA_ATOM_OK(ba[z])) far = z;
                        if (far) {
                            rd_pts[2 * n_rod + 0] = inv[at.c1];
                            rd_pts[2 * n_rod + 1] = inv[ba[far]];
                            rd_seg[n_rod++] = g;
                        }
                    }
                    /* the band: faces the base's N, else the C1' */
                    if (NA_ATOM_OK(at.c4)) {
                        band = true;
                        na_index[n_na] = inv[at.c4];
                        na_seg[n_na]   = g;
                        na_face[n_na]  = (glyco >= 0 && NA_ATOM_OK(glyco)) ? inv[glyco] : NA_ATOM_OK(at.c1) ? inv[at.c1] : UINT32_MAX;
                        n_na++;
                    }
                }
                if (!band) {                     /* the piece so far ends here */
                    if (n_na - start >= 2) {
                        na_index[start]    |= MD_RENDER_SPLINE_FIRST;
                        na_index[n_na - 1] |= MD_RENDER_SPLINE_LAST;
                    } else {
                        n_na = start;            /* one nucleotide: no band */
                    }
                    start = n_na;
                }
            }
        }
        #undef NA_ATOM_OK
        #undef RING_HAS
        md_temp_reset(scratch, rings_mark);                        /* ar_off, ar_ring, cursor */
    }
    #undef RING_PER_NUC
    T->nucleic_count = n_na;
    T->stick_count   = n_stick;
    T->rod_count     = n_rod;
    T->nucleotide_count = n_nseg;
    for (uint32_t k = 0; k < MD_RENDER_MOL_RING_SIZES; ++k) T->ring_count[k] = rg_n[k];

    /* The gaps of the chains (md_gl's): per break, the cartoon's where a
       side has one (from its end: the control point, which the spline ends
       at; a side without one from the atom a link would join), and the
       link's between the atoms a link would join. Both ends static. */
    const uint32_t n_rres = (uint32_t)sys->residue.count;
    uint32_t  n_brk = 0;
    for (uint32_t i = 0; i + 1 < n_rres; ++i) n_brk += (md_system_residue_flags(sys, i) & MD_RESIDUE_FLAG_BREAK_AFTER) ? 1u : 0u;
    uint32_t* gp_pts = md_temp_alloc(temp, ((size_t)n_brk + 1) * 16u);     /* the cartoon's, then the links' */
    uint32_t* gp_res = md_temp_alloc(temp, ((size_t)n_brk + 1) * 8u);
    uint32_t  n_gap[2] = { 0, 0 };
    if (!gp_pts || !gp_res) return false;
    if (n_brk) {
        uint32_t* res_end = md_temp_alloc(temp, ((size_t)n_rres + 1) * 4u);  /* each residue's end of the cartoon */
        if (!res_end) return false;
        for (uint32_t i = 0; i < n_rres; ++i) res_end[i] = UINT32_MAX;
        const uint32_t pmask = ~(uint32_t)(MD_RENDER_SPLINE_FIRST | MD_RENDER_SPLINE_LAST);
        for (uint32_t k = 0; k < n_cp && PB->segment.res_idx; ++k) {
            const int32_t rx = PB->segment.res_idx[cp_seg[k]];
            if (rx >= 0 && (uint32_t)rx < n_rres) res_end[rx] = cp_index[k] & pmask;
        }
        for (uint32_t k = 0; k < n_na && NB->segment.res_idx; ++k) {
            const int32_t rx = NB->segment.res_idx[na_seg[k]];
            if (rx >= 0 && (uint32_t)rx < n_rres) res_end[rx] = na_index[k] & pmask;
        }
        uint32_t* lk_pts = gp_pts + 2 * (size_t)n_brk;
        uint32_t* lk_res = gp_res + n_brk;
        #define GAP_ATOM_OK(x) ((x) >= 0 && (uint32_t)(x) < n && inv[(x)] != UINT32_MAX && !IS_SMALL((uint32_t)(x)))
        for (uint32_t i = 0; i + 1 < n_rres; ++i) {
            if (!(md_system_residue_flags(sys, i) & MD_RESIDUE_FLAG_BREAK_AFTER)) continue;
            md_atom_idx_t la[2];
            const bool link = md_system_chain_break_atoms(la, sys, i) && GAP_ATOM_OK(la[0]) && GAP_ATOM_OK(la[1]);
            if (link) {
                lk_pts[2 * n_gap[1] + 0] = inv[la[0]];
                lk_pts[2 * n_gap[1] + 1] = inv[la[1]];
                lk_res[n_gap[1]++] = i;
            }
            const uint32_t ea = res_end[i], eb = res_end[i + 1];
            if (ea == UINT32_MAX && eb == UINT32_MAX) continue;       /* no cartoon on either side */
            if ((ea == UINT32_MAX || eb == UINT32_MAX) && !link) continue;
            gp_pts[2 * n_gap[0] + 0] = ea != UINT32_MAX ? ea : inv[la[0]];
            gp_pts[2 * n_gap[0] + 1] = eb != UINT32_MAX ? eb : inv[la[1]];
            gp_res[n_gap[0]++] = i;
        }
        #undef GAP_ATOM_OK
        /* the links after the cartoon's */
        memmove(gp_pts + 2 * (size_t)n_gap[0], lk_pts, (size_t)n_gap[1] * 8u);
        memmove(gp_res + n_gap[0], lk_res, (size_t)n_gap[1] * 4u);
    }
    T->gap_count[0] = n_gap[0];
    T->gap_count[1] = n_gap[1];

    /* The bond orders (see the topology): over the graph of the system's
       bonds, every resident atom ok; the candidates the covalent bonds in
       their order (the clusters', then the small molecules'), so that the
       multiple bonds of a cluster are near each other. Only those that can
       draw anything (build_orders: a double or triple bond, an aromatic or
       delocalized one), not every covalent bond: the mitochondrion's 123M
       Martini bonds, single all, took 5.6 GB here for none */
    const uint32_t cov_beg = T->bond_kind_offset[COVALENT];
    const uint32_t cov_n   = bonds_of_kind[COVALENT];
    #define ORDER_CAND(f) (md_bond_order((md_bond_flags_t)(f)) >= 2 || ((f) & (MD_BOND_FLAG_AROMATIC | MD_BOND_FLAG_DELOCALIZED)))
    uint32_t n_cand = 0;
    if (bflag) {
        for (uint32_t j = 0; j < cov_n; ++j) n_cand += ORDER_CAND(bflag[kept[sorted[cov_beg + j]]]) ? 1u : 0u;
    }
    orders_host_t oh;
    {
        const md_temp_mark_t orders_mark = md_temp_mark(scratch);
        uint8_t*  g_ok   = md_temp_alloc(scratch, (size_t)n + 1);
        ocand_t*  cand   = md_temp_alloc(scratch, ((size_t)n_cand + 1) * sizeof(ocand_t));
        uint32_t* no_off = NULL;        /* no connectivity: no neighbours */
        // the graph's connectivity: the bonds' own when they are explicit, else built here when there is anything to draw
        md_bond_conn_data_t built = { 0 };
        const md_bond_conn_data_t* conn = &sys->bond.explicit_conn;
        if (md_bond_data_compact(&sys->bond) && n_cand) {
            md_bond_conn_build(&built, bpair, bflag, sys->bond.count, n, md_temp_allocator(scratch));
            conn = &built;
        }
        const bool has_conn = conn->offset && conn->offset_count >= (size_t)n + 1;
        if (!has_conn) no_off = md_temp_alloc_zero(scratch, ((size_t)n + 1) * 4u);
        if (!g_ok || !cand || (!has_conn && !no_off)) return false;
        for (uint32_t i = 0; i < n; ++i) g_ok[i] = inv[i] != UINT32_MAX;
        const ograph_t g = {
            .n = n, .atom = NULL, .off = has_conn ? conn->offset : no_off, .nbr = conn->atom_idx, .nbr_edge = conn->bond_idx,
            .edge_flags = bflag, .edge_count = nb_sys, .hyb = NULL, .ok = g_ok, .sys = sys,
            .xyz = (md_system_state_has_coords(&sys->reference) && sys->reference.num_atoms >= n) ? (const float*)sys->reference.xyz : NULL,
        };
        uint32_t nc = 0;
        if (bflag) {
            for (uint32_t j = 0; j < cov_n; ++j) {
                const uint32_t i = sorted[cov_beg + j];
                const uint32_t f = (uint32_t)bflag[kept[i]];
                if (ORDER_CAND(f)) cand[nc++] = (ocand_t){ .a = BA(i), .b = BB(i), .flags = f, .id = kept[i], .edge = kept[i] };
            }
        }
        if (!build_orders(&oh, &g, cand, nc, &sys->ring, 0, temp)) return false;
        md_temp_reset(scratch, orders_mark);                            /* g_ok, cand, no_off */
    }
    #undef ORDER_CAND

    /* The lipids' glyphs (viamd's build_lipids), on derived points; the
       profile of the sterols' slabs from their control points' r and a, as
       md_render's parts: from the joint before to the joint after (halfway) */
    build_lipids(&gb, sys, md_temp_allocator(temp));
    const uint32_t n_slab = (uint32_t)md_array_size(gb.tube[LIPID_TUBE_SLAB]);
    float* slab_prof = md_temp_alloc(temp, ((size_t)n_slab + 1) * 16u);
    if (!slab_prof) return false;
    for (uint32_t j = 0; j < n_slab; ++j) {
        const uint32_t ie = gb.tube[LIPID_TUBE_SLAB][j];
        const uint32_t jp = (ie & MD_RENDER_SPLINE_FIRST) ? j : j - 1u, jn = (ie & MD_RENDER_SPLINE_LAST) ? j : j + 1u;
        slab_prof[4 * j + 0] = 0.5f * (gb.slab_a[jp] + gb.slab_a[j]);
        slab_prof[4 * j + 1] = 0.5f * (gb.slab_a[j] + gb.slab_a[jn]);
        slab_prof[4 * j + 2] = 0.5f * (gb.slab_r[jp] + gb.slab_r[j]);
        slab_prof[4 * j + 3] = 0.5f * (gb.slab_r[j] + gb.slab_r[jn]);
    }
    uint32_t n_sph = 0, n_tub = 0;
    for (uint32_t k = 0; k < LIPID_SPHERES; ++k) { T->lipid_sphere_count[k] = (uint32_t)md_array_size(gb.sphere[k]); n_sph += T->lipid_sphere_count[k]; }
    for (uint32_t k = 0; k < LIPID_TUBES; ++k)   { T->lipid_tube_count[k]   = (uint32_t)md_array_size(gb.tube[k]);   n_tub += T->lipid_tube_count[k]; }
    derived_flush(&der);                            /* the last run */
    const uint32_t n_der    = der.count;
    T->derived_count = n_der;
    uint32_t n_mixed = 0;
    for (uint32_t i = 0; i < nb; ++i) {
        if (key[i] != SMALL_KEY && (IS_SMALL(BA(i)) || IS_SMALL(BB(i)))) n_mixed++;
    }
    /* The small molecules with mixed bonds: their atoms' points are kept */
    uint8_t* sm_mixed = md_temp_alloc_zero(temp, (size_t)small_mols + 1);
    if (!sm_mixed) return false;
    for (uint32_t i = 0; i < nb; ++i) {
        if (key[i] == SMALL_KEY) continue;
        if (IS_SMALL(BA(i))) sm_mixed[sm_index[mol_of[BA(i)]]] = 1;
        if (IS_SMALL(BB(i))) sm_mixed[sm_index[mol_of[BB(i)]]] = 1;
    }
    /* and those whose atoms derived points read: a run's owner, a member of a run of none */
    const uint32_t n_drun = (uint32_t)md_array_size(der.run_start);
    for (uint32_t r = 0; r < n_drun; ++r) {
        const uint32_t* ri = der.run_info + 4 * (size_t)r;
        if (ri[2] & 0x80000000u) { sm_mixed[ri[1]] = 1; continue; }
        const uint32_t t = ri[2];
        for (uint32_t j = der.e_off[der.t_first[t]]; j < der.e_off[der.t_first[t + 1]]; ++j) if (IS_SMALL(der.e_mem[j])) sm_mixed[sm_index[mol_of[der.e_mem[j]]]] = 1;
    }
    /* each its index among them (mix_point) */
    uint32_t* mm_of = md_temp_alloc(temp, ((size_t)small_mols + 1) * 4u);
    if (!mm_of) return false;
    uint32_t n_mm = 0;
    for (uint32_t k = 0; k < small_mols; ++k) mm_of[k] = sm_mixed[k] ? n_mm++ : ~0u;
    if (n_mm > MIX_REF_MAX) {
        MD_LOG_ERROR("md_render_mol: %u small molecules with mixed bonds or derived points' atoms, more than %u", n_mm, MIX_REF_MAX);
        return false;
    }
    T->mixed_molecule_count = n_mm;
    /* An atom's point as a reference that survives regroups (MIX_REF): a static
       atom's point; a mixed molecule's atom as the molecule and its place */
    #define MIX_REF_OF(a) ((mol_of[a] >= 0 && small[mol_of[a]]) ? (MIX_REF | (mm_of[sm_index[mol_of[a]]] << 4) | (inv[a] - static_atoms - sm_aoff[sm_index[mol_of[a]]])) : inv[a])
    /* The derived points as runs of templates (see the topology), made as they came (derived_flush): a run's owner
       its index among the mixed molecules, a run of none's members references (MIX_REF) */
    for (uint32_t r = 0; r < n_drun; ++r) {
        uint32_t* ri = der.run_info + 4 * (size_t)r;
        if (ri[2] & 0x80000000u) { ri[1] = mm_of[ri[1]]; continue; }
        const uint32_t t = ri[2];
        for (uint32_t j = der.e_off[der.t_first[t]]; j < der.e_off[der.t_first[t + 1]]; ++j) der.e_mem[j] = MIX_REF_OF(der.e_mem[j]);
    }
    md_array_push(der.run_start, n_der, der.alloc[DER_RSTART]);
    const uint32_t  n_dtmpl = (uint32_t)md_array_size(der.t_hash);
    const uint32_t  n_dent  = (uint32_t)md_array_size(der.e_attr);
    const uint32_t  n_dtmem = (uint32_t)md_array_size(der.e_mem);
    const uint32_t* dr_start = der.run_start;
    const uint32_t* dr_info  = der.run_info;
    const uint32_t* de_attr  = der.e_attr;
    const uint32_t* dt_first = der.t_first;
    const uint32_t* de_off   = der.e_off;
    const uint32_t* de_mem   = der.e_mem;
    const float*    de_w     = der.e_w;
    const float*    de_rad   = der.e_rad;
    T->derived_run_count      = n_drun;
    T->derived_template_count = n_dtmpl;
    T->derived_entry_count    = n_dent;
    /* The kinds of small molecule (see small_layout), by a hash of each one's pattern */
    uint32_t* kind_of = md_temp_alloc(temp, ((size_t)small_mols + 1) * 4u);
    uint32_t* kinfo   = md_temp_alloc(temp, ((size_t)small_mols + 1) * 16u);
    uint32_t* katom   = md_temp_alloc(temp, ((size_t)small_atoms + 1) * 4u);
    uint32_t* ktype   = md_temp_alloc(temp, ((size_t)small_atoms + 1) * 4u);
    uint32_t* kblocal = md_temp_alloc(temp, ((size_t)small_bonds + 1) * 4u);
    uint32_t* kbid    = md_temp_alloc(temp, ((size_t)small_bonds + 1) * 4u);
    uint32_t* sm_idb  = md_temp_alloc(temp, ((size_t)small_mols + 1) * 4u);    /* each one's bonds' least id */
    uint32_t  hsize   = 16;
    while (hsize < 2u * small_mols) hsize <<= 1;
    uint32_t* htab    = md_temp_alloc_zero(temp, (size_t)hsize * 4u);
    if (!kind_of || !kinfo || !katom || !ktype || !kblocal || !kbid || !sm_idb || !htab) return false;
    const md_particle_type_idx_t* tidx = sys->atom.type_idx;
    #define TYPE_OF(a) (tidx ? (uint32_t)tidx[a] : 0u)
    uint32_t n_kinds = 0, n_katoms = 0, n_kbonds = 0;
    for (uint32_t k = 0; k < small_mols; ++k) {
        const uint32_t* at = sm_atoms + sm_aoff[k];
        const uint32_t  na = sm_aoff[k + 1] - sm_aoff[k];
        const uint32_t* bl = sm_blocal + sm_boff[k];
        const uint32_t  nbk = sm_boff[k + 1] - sm_boff[k];
        const uint32_t* bid = sm_bids + sm_boff[k];
        uint32_t idb = UINT32_MAX;
        for (uint32_t j = 0; j < nbk; ++j) idb = bid[j] < idb ? bid[j] : idb;
        if (!nbk) idb = 0;
        sm_idb[k] = idb;
        uint32_t h = kind_hash(at, na, tidx, bl, nbk);
        for (uint32_t j = 0; j < nbk; ++j) { h ^= bid[j] - idb; h *= 0x01000193u; h ^= h >> 15; }
        uint32_t slot = h & (hsize - 1);
        uint32_t kind = UINT32_MAX;
        for (; htab[slot]; slot = (slot + 1) & (hsize - 1)) {
            const uint32_t c = htab[slot] - 1, *ki = kinfo + 4 * (size_t)c;
            if (ki[0] != na || ki[1] != nbk) continue;
            bool same = true;
            for (uint32_t i = 1; same && i < na; ++i) same = katom[ki[2] + i] == at[i] - at[0];
            for (uint32_t i = 0; same && i < na; ++i) same = ktype[ki[2] + i] == TYPE_OF(at[i]);
            for (uint32_t j = 0; same && j < nbk; ++j) same = kblocal[ki[3] + j] == bl[j] && kbid[ki[3] + j] == bid[j] - idb;
            if (same) { kind = c; break; }
        }
        if (kind == UINT32_MAX) {
            kind = n_kinds++;
            htab[slot] = kind + 1;
            uint32_t* ki = kinfo + 4 * (size_t)kind;
            ki[0] = na; ki[1] = nbk; ki[2] = n_katoms; ki[3] = n_kbonds;
            for (uint32_t i = 0; i < na; ++i) { ktype[n_katoms] = TYPE_OF(at[i]); katom[n_katoms++] = at[i] - at[0]; }
            for (uint32_t j = 0; j < nbk; ++j) { kbid[n_kbonds] = bid[j] - idb; kblocal[n_kbonds++] = bl[j]; }
        }
        kind_of[k] = kind;
    }
    #undef TYPE_OF

    T->atom_cluster_count   = static_clusters + cells;
    T->mixed_bond_count     = n_mixed;
    T->small_molecule_count = small_mols;
    T->small_atom_count     = small_atoms;
    T->small_bond_count     = small_bonds;
    T->grid_cells           = cells;
    #undef IS_SMALL

    /* The bonds' points, compact (md_render_batch_t.index_base): per kind, runs of 64 bonds from its first, each a
       base point and a word per bond (its first point less the base, its second less its first), or the run's pairs
       whole past the words (an escape) where they do not fit or the regroups rewrite them: the small molecules'
       bonds (the covalent kind's tail, its runs the last and in order) and the mixed bonds */
    /* The words of each kind: the small molecules' bonds (runs) have none */
    uint32_t bw_off[MD_RENDER_MOL_BOND_KIND_COUNT + 1];
    for (uint32_t c = 0; c <= MD_RENDER_MOL_BOND_KIND_COUNT; ++c) {
        bw_off[c] = T->bond_kind_offset[c] - (c > COVALENT ? small_bonds : 0);
        T->bond_word_offset[c] = bw_off[c];
    }
    const uint32_t nbw = nb - small_bonds;                          /* the words held */
    uint32_t* bp_pt  = md_temp_alloc(temp, ((size_t)nb + 1) * 8u);     /* the two points, in bond order */
    uint8_t*  bp_dyn = md_temp_alloc_zero(temp, (size_t)nb + 1);       /* rewritten by the regroups */
    uint32_t  bp_run_off[MD_RENDER_MOL_BOND_KIND_COUNT + 1];
    {
        for (uint32_t c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) {
            const uint32_t beg = T->bond_kind_offset[c];
            const uint32_t n_static = bonds_of_kind[c] - (c == COVALENT ? small_bonds : 0);
            for (uint32_t j = 0; j < n_static; ++j) {
                const uint32_t i = sorted[beg + j], a = BA(i), b = BB(i);
                bp_pt[2 * (beg + j) + 0] = inv[a];
                bp_pt[2 * (beg + j) + 1] = inv[b];
                bp_dyn[beg + j] = (mol_of[a] >= 0 && small[mol_of[a]]) || (mol_of[b] >= 0 && small[mol_of[b]]);
            }
        }
        uint32_t runs = 0;
        for (uint32_t c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) {
            bp_run_off[c] = runs;
            runs += (bonds_of_kind[c] - (c == COVALENT ? small_bonds : 0) + 63u) / 64u;
        }
        bp_run_off[MD_RENDER_MOL_BOND_KIND_COUNT] = runs;
    }
    uint32_t* bp_base = md_temp_alloc(temp, ((size_t)bp_run_off[MD_RENDER_MOL_BOND_KIND_COUNT] + 1) * 4u);
    uint32_t  bp_esc  = 0;          /* escapes: their pairs at word nbw + 128 k of bond_pairs, k in run order */
    for (uint32_t c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) {
        const uint32_t beg = T->bond_kind_offset[c], cnt = bonds_of_kind[c] - (c == COVALENT ? small_bonds : 0);
        for (uint32_t r = 0; r * 64u < cnt; ++r) {
            const uint32_t e0 = beg + 64u * r, e1 = beg + (cnt - 64u * r < 64u ? cnt : 64u * r + 64u);
            uint32_t lo = UINT32_MAX, hi = 0;
            bool fits = true;
            for (uint32_t e = e0; e < e1 && fits; ++e) {
                const uint32_t a = bp_pt[2 * e], b = bp_pt[2 * e + 1];
                const int64_t d = (int64_t)b - (int64_t)a;
                fits = !bp_dyn[e] && d >= -32768 && d <= 32767;
                lo = a < lo ? a : lo; hi = a > hi ? a : hi;
            }
            fits = fits && hi - lo <= 0xFFFFu;
            if (fits) { bp_base[bp_run_off[c] + r] = lo; continue; }
            bp_base[bp_run_off[c] + r] = 0x80000000u | (nbw + 128u * bp_esc - bw_off[c]);   /* words from the kind's first */
            bp_esc++;
        }
    }
    for (uint32_t c = 0; c <= MD_RENDER_MOL_BOND_KIND_COUNT; ++c) T->bond_run_offset[c] = bp_run_off[c];
    T->bond_escape_runs = bp_esc;

    /* Layout of the block */
    topo_layout_t L;
    small_layout_t SL = small_layout(small_mols, n_kinds, n_katoms, n_kbonds, small_bonds, small_atoms, n_mixed, n_mm);
    T->kind_count      = n_kinds;
    T->kind_atom_count = n_katoms;
    T->kind_bond_count = n_kbonds;
    uint64_t o = 0;
    L.state               = o; o = align256(o + 4u);            /* the regroups' count: word 0 */
    L.atom_type           = o; o = align256(o + ((uint64_t)n_res - small_atoms + 1) / 2 * 4u);   /* the static points' (the small ones': their kinds') */
    L.type_radius         = o; o = align256(o + ((uint64_t)sys->atom.type.count + 1) * 4u);
    L.atom_order          = o; o = align256(o + ((uint64_t)n_res - small_atoms + n_lp) * 4u);   /* not the small or derived points: their runs' */
    uint32_t n_sruns = 0;   /* the static points' runs of consecutive atoms (one, in the systems seen: H1N1, the mitochondrion) */
    for (size_t p = 0; p < (size_t)n_res - small_atoms; ++p) n_sruns += p == 0 || order[p] != order[p - 1] + 1;
    L.static_runs         = o; o = align256(o + (uint64_t)n_sruns * 8u);
    /* atom -> point, read where it changes with the regroups (small molecules); without them the derived points'
       members are written as points, and there is none (H1N1: 53 MB, 4 B an atom) */
    const uint32_t rwords = (n + 31) / 32;
    L.resident            = res ? o : 0; o = res ? align256(o + (uint64_t)rwords * 8u) : o;
    L.atom_cluster_offset = o; o = align256(o + (uint64_t)(T->atom_cluster_count + 1) * 4u);
    L.bond_pairs          = o; o = align256(o + ((uint64_t)nbw + 128u * (uint64_t)bp_esc) * 4u);
    L.bond_base           = o; o = align256(o + ((uint64_t)bp_run_off[MD_RENDER_MOL_BOND_KIND_COUNT] + 1) * 4u);
    L.bond_ids            = o; o = align256(o + (uint64_t)nbw * 4u);
    for (uint32_t c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) L.bond_cluster_offset[c] = o + (uint64_t)boff_base[c] * 4u;
    o = align256(o + (uint64_t)nboff * 4u);
    L.backbone_index      = o; o = align256(o + (uint64_t)n_cp * 4u);
    L.backbone_segment    = o; o = align256(o + (uint64_t)n_cp * 4u);
    L.backbone_carbonyl   = o; o = align256(o + (uint64_t)n_cp * 8u);
    L.backbone_chain      = o; o = align256(o + ((uint64_t)n_chain + 1u) * 4u);
    L.nucleic_index       = o; o = align256(o + (uint64_t)n_na * 4u);
    L.nucleic_segment     = o; o = align256(o + (uint64_t)n_na * 4u);
    L.nucleic_face        = o; o = align256(o + (uint64_t)n_na * 4u);
    for (uint32_t k = 0; k < MD_RENDER_MOL_RING_SIZES; ++k) {
        L.ring_points[k]  = o; o = align256(o + (uint64_t)rg_n[k] * (3u + k) * 4u);
        L.ring_segment[k] = o; o = align256(o + (uint64_t)rg_n[k] * 4u);
    }
    L.stick_points        = o; o = align256(o + (uint64_t)n_stick * 8u);
    L.stick_segment       = o; o = align256(o + (uint64_t)n_stick * 4u);
    L.rod_points          = o; o = align256(o + (uint64_t)n_rod * 8u);
    L.rod_segment         = o; o = align256(o + (uint64_t)n_rod * 4u);
    L.nucleotide_key      = o; o = align256(o + (uint64_t)n_nseg * 4u);
    L.gap_points          = o; o = align256(o + ((uint64_t)n_gap[0] + n_gap[1]) * 8u);
    L.gap_residue         = o; o = align256(o + ((uint64_t)n_gap[0] + n_gap[1]) * 4u);
    o = orders_layout(&T->orders, &oh, o, false);
    const uint32_t n_ord_all = oh.n_ord[0] + oh.n_ord[1];
    const uint64_t single_words = ((uint64_t)nb_sys + 31u) / 32u;
    L.single_bonds        = o; o = align256(o + (n_ord_all ? single_words * 4u : 0u));
    L.lipid_spheres       = o; o = align256(o + (uint64_t)n_sph * 4u);
    L.lipid_tubes         = o; o = align256(o + (uint64_t)n_tub * 4u);
    L.lipid_slab_profile  = o; o = align256(o + (uint64_t)n_slab * 16u);
    L.lipid_slab_side     = o; o = align256(o + (uint64_t)n_slab * 4u);
    L.derived_run_start   = o; o = align256(o + ((uint64_t)n_drun + 1u) * 4u);
    L.derived_run_info    = o; o = align256(o + (uint64_t)n_drun * 16u);
    L.derived_run_hint    = o; o = align256(o + ((uint64_t)(n_der + 63u) / 64u + 1u) * 4u);
    L.derived_template    = o; o = align256(o + ((uint64_t)n_dtmpl + 1u) * 16u);
    L.derived_attr        = o; o = align256(o + (uint64_t)n_dent * 4u);
    L.derived_offset      = o; o = align256(o + ((uint64_t)n_dent + 1u) * 4u);
    L.derived_member      = o; o = align256(o + (uint64_t)n_dtmem * 4u);
    L.derived_weight      = o; o = align256(o + (uint64_t)n_dtmem * 4u);
    L.derived_radius      = o; o = align256(o + (uint64_t)n_dent * 4u);
    L.lod_range           = o; o = align256(o + (uint64_t)n_lp * 8u);
    L.lod_residue         = o; o = align256(o + (uint64_t)n_lp * 4u);
    L.lod_bond            = o; o = align256(o + ((uint64_t)n_res - small_atoms + 1) * 4u);   /* the static points' */
    for (uint32_t j = 0; j < MD_RENDER_MOL_LOD_LEVELS; ++j) {
        L.lod_cluster_offset[j] = o; o = align256(o + ((uint64_t)T->lod_cluster_count[j] + 1u) * 4u);
        L.lod_key[j]            = o; o = align256(o + (j < n_lod ? (uint64_t)(j ? T->lod_keyed[j - 1] : n_res + n_der) * 4u : 0u));
    }
    L.small_tables = o; o += small_mols ? SL.size : 0;
    L.size = o ? o : 256;

    uint8_t* img = md_temp_alloc_zero(temp, L.size);
    if (!img) return false;
    {
        const md_particle_type_data_t* PT = &sys->atom.type;
        uint16_t* type   = (uint16_t*)(img + L.atom_type);
        float*    radius = (float*)(img + L.type_radius);
        for (uint32_t p = 0; p < n_res - small_atoms; ++p) type[p] = sys->atom.type_idx ? sys->atom.type_idx[order[p]] : 0;
        for (size_t t = 0; t < PT->count; ++t) radius[t] = PT->radius ? PT->radius[t] : 0.0f;
        T->type_count = (uint32_t)PT->count;
    }
    const size_t n_ord = (size_t)n_res - small_atoms;      /* atom_order's points before the derived */
    memcpy(img + L.atom_order, order, n_ord * 4u);
    {   /* each static point's share of its bonds: half of each, as its covalent radius and its partner's make it
           (md_render_mol_lod_colors' weights: a stick's colours are its two atoms' halves) */
        float* acc = md_temp_alloc_zero(scratch, ((size_t)n + 1) * sizeof(float));
        if (!acc) return false;
        for (uint32_t j = 0; j < nb; ++j) {
            if (kept[j] >= sys->bond.count) continue;          /* interactions are not drawn as sticks */
            const uint32_t ia = BA(j), ib = BB(j);
            float ra = md_atomic_number_covalent_radius(md_atom_atomic_number(&sys->atom, ia));
            float rb = md_atomic_number_covalent_radius(md_atom_atomic_number(&sys->atom, ib));
            if (!(ra > 0.0f)) ra = 0.75f;
            if (!(rb > 0.0f)) rb = 0.75f;
            const float half = 0.5f * (ra + rb);
            acc[ia] += half;
            acc[ib] += half;
        }
        float* lb = (float*)(img + L.lod_bond);
        for (size_t p = 0; p < n_ord; ++p) lb[p] = acc[order[p]];
    }
    {   /* the static points' runs of consecutive atoms, by their first atom: atom -> point (atom_point_of) */
        uint32_t* run = (uint32_t*)(img + L.static_runs);
        uint32_t r = 0;
        for (size_t p = 0; p < n_ord; ++p)
            if (p == 0 || order[p] != order[p - 1] + 1) { run[2 * r] = order[p]; run[2 * r + 1] = (uint32_t)p; r++; }
        MD_ASSERT(r == n_sruns);
        qsort(run, r, 8, cmp_u32_first);
        T->static_run_count = r;
    }
    for (uint32_t j = 0; j < n_lod; ++j) {
        /* each level's points after the derived: their atom, static points and residue, their clusters; the keys of
           the elements of the level before (the static points; else its keyed points) as their batch numbers its
           points (from its first): the level's after them */
        const uint32_t f = T->lod_first[j], m = lv[j].count;
        memcpy(img + L.atom_order + (n_ord + f) * 4u, lv[j].atom, (size_t)m * 4u);
        memcpy(img + L.lod_range + (size_t)f * 8u, lv[j].range, (size_t)m * 8u);
        memcpy(img + L.lod_residue + (size_t)f * 4u, lv[j].res, (size_t)m * 4u);
        memcpy(img + L.lod_cluster_offset[j], lv[j].coff, ((size_t)lv[j].clusters + 1u) * 4u);
        uint32_t* key = (uint32_t*)(img + L.lod_key[j]);
        if (j == 0) {     /* every point: the static atoms' their first level's, the others (small, derived) themselves */
            for (uint32_t k = 0; k < static_atoms; ++k) key[k] = n_res + n_der + lod_atom_key[k];
            for (uint32_t k = static_atoms; k < n_res + n_der; ++k) key[k] = k;
        }
        else        for (uint32_t k = 0; k < T->lod_keyed[j - 1]; ++k) key[k] = T->lod_count[j - 1] + lv[j - 1].key[k];
    }
    if (res) {
        /* the resident atoms as bits, then each word's count of those before it */
        uint32_t* bits = (uint32_t*)(img + L.resident);
        uint32_t* rank = bits + rwords;
        for (uint32_t i = 0; i < n; ++i) if (res[i]) bits[i >> 5] |= 1u << (i & 31);
        uint32_t sum = 0;
        for (uint32_t w = 0; w < rwords; ++w) { rank[w] = sum; sum += (uint32_t)md_popcnt32(bits[w]); }
    }
    memcpy(img + L.atom_cluster_offset, coff, (size_t)(T->atom_cluster_count + 1) * 4u);
    uint32_t* mixed_pos   = small_mols ? (uint32_t*)(img + L.small_tables + SL.mixed_pos)   : NULL;
    uint32_t* mixed_atoms = small_mols ? (uint32_t*)(img + L.small_tables + SL.mixed_atoms) : NULL;
    {
        /* Bonds between points: an atom's point is inv[atom] */
        uint32_t* words = (uint32_t*)(img + L.bond_pairs);
        uint32_t* ids   = (uint32_t*)(img + L.bond_ids);
        uint32_t  nm    = 0;
        memcpy(img + L.bond_base, bp_base, (size_t)bp_run_off[MD_RENDER_MOL_BOND_KIND_COUNT] * 4u);
        /* where bond e's points are: an escape's pair, else its word from its run's base */
        #define BP_WORD(c, e) ((bp_base[bp_run_off[c] + ((e) - T->bond_kind_offset[c]) / 64u] & 0x7FFFFFFFu) + bw_off[c] + 2u * (((e) - T->bond_kind_offset[c]) & 63u))
        for (uint32_t c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) {
            const uint32_t beg = T->bond_kind_offset[c], held = bonds_of_kind[c] - (c == COVALENT ? small_bonds : 0);
            for (uint32_t e = beg; e < beg + held; ++e) {
                const uint32_t base = bp_base[bp_run_off[c] + (e - beg) / 64u], a = bp_pt[2 * e], b = bp_pt[2 * e + 1];
                const uint32_t we = bw_off[c] + (e - beg);
                if (base & 0x80000000u) {
                    const uint32_t w = BP_WORD(c, e);
                    words[we] = 0;
                    words[w] = a;
                    words[w + 1] = b;
                } else {
                    words[we] = (a - base) | (((b - a) & 0xFFFFu) << 16);
                }
            }
        }
        for (uint32_t c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) {
            const uint32_t beg = T->bond_kind_offset[c];
            const uint32_t n_static = bonds_of_kind[c] - (c == COVALENT ? small_bonds : 0);
            for (uint32_t j = 0; j < n_static; ++j) {
                uint32_t i = sorted[beg + j];
                uint32_t a = BA(i), b = BB(i);
                ids[bw_off[c] + j] = kept[i];
                if ((mol_of[a] >= 0 && small[mol_of[a]]) || (mol_of[b] >= 0 && small[mol_of[b]])) {
                    mixed_pos[nm] = BP_WORD(c, beg + j);     /* its pair's first word (sol_mixed) */
                    mixed_atoms[2 * nm + 0] = MIX_REF_OF(a);
                    mixed_atoms[2 * nm + 1] = MIX_REF_OF(b);
                    nm++;
                }
            }
        }
        #undef BP_WORD
    }
    memcpy(img + L.bond_cluster_offset[0], boff, (size_t)nboff * 4u);
    memcpy(img + L.backbone_index,    cp_index, (size_t)n_cp * 4u);
    memcpy(img + L.backbone_segment,  cp_seg,   (size_t)n_cp * 4u);
    memcpy(img + L.backbone_carbonyl, cp_co,    (size_t)n_cp * 8u);
    memcpy(img + L.backbone_chain,    cp_chain, ((size_t)n_chain + 1u) * 4u);
    memcpy(img + L.nucleic_index,     na_index, (size_t)n_na * 4u);
    memcpy(img + L.nucleic_segment,   na_seg,   (size_t)n_na * 4u);
    memcpy(img + L.nucleic_face,      na_face,  (size_t)n_na * 4u);
    for (uint32_t k = 0; k < MD_RENDER_MOL_RING_SIZES; ++k) {
        memcpy(img + L.ring_points[k],  rg_pts[k], (size_t)rg_n[k] * (3u + k) * 4u);
        memcpy(img + L.ring_segment[k], rg_seg[k], (size_t)rg_n[k] * 4u);
    }
    memcpy(img + L.stick_points,      st_pts,   (size_t)n_stick * 8u);
    memcpy(img + L.stick_segment,     st_seg,   (size_t)n_stick * 4u);
    memcpy(img + L.rod_points,        rd_pts,   (size_t)n_rod * 8u);
    memcpy(img + L.rod_segment,       rd_seg,   (size_t)n_rod * 4u);
    memcpy(img + L.nucleotide_key,    na_key,   (size_t)n_nseg * 4u);
    memcpy(img + L.gap_points,        gp_pts,   ((size_t)n_gap[0] + n_gap[1]) * 8u);
    memcpy(img + L.gap_residue,       gp_res,   ((size_t)n_gap[0] + n_gap[1]) * 4u);
    orders_image(img, &T->orders, &oh);
    {
        uint64_t q = 0;
        for (uint32_t k = 0; k < LIPID_SPHERES; ++k) { memcpy(img + L.lipid_spheres + q, gb.sphere[k], (size_t)T->lipid_sphere_count[k] * 4u); q += (uint64_t)T->lipid_sphere_count[k] * 4u; }
        q = 0;
        for (uint32_t k = 0; k < LIPID_TUBES; ++k) { memcpy(img + L.lipid_tubes + q, gb.tube[k], (size_t)T->lipid_tube_count[k] * 4u); q += (uint64_t)T->lipid_tube_count[k] * 4u; }
        memcpy(img + L.lipid_slab_profile, slab_prof, (size_t)n_slab * 16u);
        memcpy(img + L.lipid_slab_side, gb.slab_side, (size_t)n_slab * 4u);
    }
    if (n_ord_all) {       /* all set but the multiple bonds' */
        uint32_t* single = (uint32_t*)(img + L.single_bonds);
        memset(single, 0xFF, (size_t)single_words * 4u);
        for (uint32_t k = 0; k < n_ord_all; ++k) single[oh.od_id[k] >> 5] &= ~(1u << (oh.od_id[k] & 31u));
    }
    memcpy(img + L.derived_run_start, dr_start, ((size_t)n_drun + 1u) * 4u);
    memcpy(img + L.derived_run_info,  dr_info,  (size_t)n_drun * 16u);
    memcpy(img + L.derived_attr,      de_attr,  (size_t)n_dent * 4u);
    {
        uint32_t* hint = (uint32_t*)(img + L.derived_run_hint);
        for (uint32_t r = 0; r < n_drun; ++r) for (uint32_t q = (dr_start[r] + 63u) / 64u; 64u * q < dr_start[r + 1]; ++q) hint[q] = r;
        hint[(n_der + 63u) / 64u] = n_drun ? n_drun - 1u : 0u;
    }
    {
        uint32_t* tm = (uint32_t*)(img + L.derived_template);       /* uint4: its entries, 0, its first, 0 */
        for (uint32_t t = 0; t <= n_dtmpl; ++t) {
            tm[4 * (size_t)t + 0] = t < n_dtmpl ? dt_first[t + 1] - dt_first[t] : 0u;
            tm[4 * (size_t)t + 2] = dt_first[t];
        }
    }
    memcpy(img + L.derived_offset,    de_off,   ((size_t)n_dent + 1u) * 4u);
    memcpy(img + L.derived_member,    de_mem,   (size_t)n_dtmem * 4u);
    memcpy(img + L.derived_weight,    de_w,     (size_t)n_dtmem * 4u);
    memcpy(img + L.derived_radius,    de_rad,   (size_t)n_dent * 4u);
    if (small_mols) {
        uint8_t* st = img + L.small_tables;
        memcpy(st + SL.kinds,           kinfo,   (size_t)n_kinds * 16u);
        memcpy(st + SL.kind_atom,       katom,   (size_t)n_katoms * 4u);
        memcpy(st + SL.kind_type,       ktype,   (size_t)n_katoms * 4u);
        memcpy(st + SL.kind_bond_local, kblocal, (size_t)n_kbonds * 4u);
        memcpy(st + SL.kind_bond_id,    kbid,    (size_t)n_kbonds * 4u);
        /* the records and runs in the initial grouping: molecule order (recs1 is
           the regroups' output) */
        uint32_t* rec   = (uint32_t*)(st + SL.recs0);
        uint32_t* start = (uint32_t*)(st + SL.run_start);
        uint32_t* hint  = (uint32_t*)(st + SL.run_hint);
        for (uint32_t k = 0; k < small_mols; ++k) {
            rec[4 * (size_t)k + 0] = sm_atoms[sm_aoff[k]];
            rec[4 * (size_t)k + 1] = sm_idb[k];
            rec[4 * (size_t)k + 2] = kind_of[k] | (sm_mixed[k] ? 0x80000000u : 0u);
            rec[4 * (size_t)k + 3] = static_atoms + sm_aoff[k];
            start[k] = sm_boff[k];
            for (uint32_t q = (sm_boff[k] + 63u) / 64u; 64u * q < sm_boff[k + 1]; ++q) hint[q] = k;
        }
        start[small_mols] = small_bonds;
        hint[(small_bonds + 63u) / 64u] = small_mols ? small_mols - 1u : 0u;
        uint32_t* pstart = (uint32_t*)(st + SL.pt_start);
        uint32_t* phint  = (uint32_t*)(st + SL.pt_hint);
        for (uint32_t k = 0; k < small_mols; ++k) {
            pstart[k] = sm_aoff[k];
            for (uint32_t q = (sm_aoff[k] + 63u) / 64u; 64u * q < sm_aoff[k + 1]; ++q) phint[q] = k;
        }
        pstart[small_mols] = small_atoms;
        /* each molecule by its record's atom (x: the first of its kind's list, not always its lowest), ascending, and
           its slot (the initial grouping's: its index); then how far from the last molecule whose atom is at most
           an atom its own may be (before, after: a molecule's atoms below its x, interleaved molecules) */
        uint32_t* mfirst = (uint32_t*)(st + SL.mol_first);
        uint32_t* mslot  = (uint32_t*)(st + SL.slot_of_mol);
        uint32_t* pair   = md_temp_alloc(temp, (size_t)small_mols * 8u);
        uint32_t* rank   = md_temp_alloc(temp, (size_t)small_mols * 4u);
        for (uint32_t k = 0; k < small_mols; ++k) { pair[2 * k] = rec[4 * (size_t)k]; pair[2 * k + 1] = k; }
        qsort(pair, small_mols, 8, cmp_u32_first);
        for (uint32_t k = 0; k < small_mols; ++k) { mfirst[k] = pair[2 * k]; mslot[k] = pair[2 * k + 1]; rank[pair[2 * k + 1]] = k; }
        int64_t back = 0, ahead = 0;
        for (uint32_t k = 0; k < small_mols; ++k) {
            const uint32_t* ki = kinfo + 4 * (size_t)kind_of[k];
            const uint32_t  x0 = rec[4 * (size_t)k];
            for (uint32_t e = 0; e < ki[0]; ++e) {
                const uint32_t at = x0 + katom[ki[2] + e];
                uint32_t lo = 0, hi = small_mols;                  /* the molecules whose atom is at most at: [0, lo) */
                while (lo < hi) { const uint32_t mid = (lo + hi) / 2; if (mfirst[mid] <= at) lo = mid + 1; else hi = mid; }
                const int64_t d = (int64_t)rank[k] - ((int64_t)lo - 1);
                back  = MD_MAX(back, -d);
                ahead = MD_MAX(ahead, d);
            }
        }
        T->small_search[0] = (uint32_t)back;
        T->small_search[1] = (uint32_t)ahead;
        phint[(small_atoms + 63u) / 64u] = small_mols ? small_mols - 1u : 0u;
        if (n_mm) {
            uint32_t* mix0 = (uint32_t*)(st + SL.mix0);
            uint32_t* mixp = (uint32_t*)(st + SL.mix_point);
            for (uint32_t k = 0; k < small_mols; ++k) {
                mix0[k] = mm_of[k];
                if (sm_mixed[k]) mixp[mm_of[k]] = static_atoms + sm_aoff[k];
            }
        }
    }
    #undef MIX_REF_OF

    T->size                = L.size;
    T->packed_points          = mdr_packed_points() ? 1u : 0u;
    T->dynamic_size           = dyn_layout(n, n_res, small_atoms, small_mols, small_bonds, cells, n_cp, n_na, n_der, oh.n_ord[0], oh.n_prt, n_slab, n_lp, T->packed_points != 0).size;
    T->dynamic_size_velocity  = dyn_layout(n, n_res, small_atoms, small_mols, small_bonds, cells, n_cp, n_na, n_der, oh.n_ord[0], oh.n_prt, n_slab, n_lp, T->packed_points != 0).size_velocity;
    T->resident            = L.resident;
    T->regroups            = L.state;
    T->atom_type           = L.atom_type;
    T->type_radius         = L.type_radius;
    T->atom_order          = L.atom_order;
    T->static_runs         = L.static_runs;
    T->mixed_point         = n_mm ? L.small_tables + SL.mix_point : 0;
    T->atom_cluster_offset = L.atom_cluster_offset;
    T->bond_pairs          = L.bond_pairs;
    T->bond_base           = L.bond_base;
    T->bond_ids            = L.bond_ids;
    for (uint32_t c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) T->bond_cluster_offset[c] = L.bond_cluster_offset[c];
    T->backbone_index      = L.backbone_index;
    T->backbone_segment    = L.backbone_segment;
    T->backbone_carbonyl   = L.backbone_carbonyl;
    T->backbone_chain      = L.backbone_chain;
    T->nucleic_index       = L.nucleic_index;
    T->nucleic_segment     = L.nucleic_segment;
    T->nucleic_face        = L.nucleic_face;
    for (uint32_t k = 0; k < MD_RENDER_MOL_RING_SIZES; ++k) {
        T->ring_points[k]  = L.ring_points[k];
        T->ring_segment[k] = L.ring_segment[k];
    }
    T->stick_points        = L.stick_points;
    T->stick_segment       = L.stick_segment;
    T->rod_points          = L.rod_points;
    T->rod_segment         = L.rod_segment;
    T->nucleotide_key      = L.nucleotide_key;
    T->gap_points          = L.gap_points;
    T->gap_residue         = L.gap_residue;
    T->single_bonds        = n_ord_all ? L.single_bonds : 0;
    T->lipid_spheres       = L.lipid_spheres;
    T->lipid_tubes         = L.lipid_tubes;
    T->lipid_slab_profile  = L.lipid_slab_profile;
    T->lipid_slab_side     = L.lipid_slab_side;
    T->derived_run_start   = L.derived_run_start;
    T->derived_run_info    = L.derived_run_info;
    T->derived_run_hint    = L.derived_run_hint;
    T->derived_template    = L.derived_template;
    T->derived_attr        = L.derived_attr;
    T->derived_offset      = L.derived_offset;
    T->derived_member      = L.derived_member;
    T->derived_weight      = L.derived_weight;
    T->derived_radius      = L.derived_radius;
    T->lod_range              = L.lod_range;
    T->lod_residue            = L.lod_residue;
    T->lod_bond               = L.lod_bond;
    for (uint32_t j = 0; j < MD_RENDER_MOL_LOD_LEVELS; ++j) { T->lod_cluster_offset[j] = L.lod_cluster_offset[j]; T->lod_key[j] = L.lod_key[j]; }
    T->small_tables        = small_mols ? L.small_tables : 0;
    #undef RES
    #undef BA
    #undef BB
    out->size = L.size;
    out->data = img;
    return true;
}

bool md_render_mol_write(md_gpu_stream_t s, md_render_mol_topo_t* out, const md_render_mol_plan_t* plan,
                         md_gpu_addr_t base, uint64_t content[MD_RENDER_CONTENT_COUNT]) {
    if (!s || !out || !plan || !base || !plan->data) return false;
    if (!md_gpu_upload(s, base, plan->data, (size_t)plan->size)) return false;
    /* Each written topology its own instance: one written again where another
       was (the same address, the same system version) is not the one a copy
       or the frames were made for */
    static volatile MD_U64 instances = 0;
    *out = plan->layout;
    out->instance            = (uint32_t)md_atomic_fetch_add64(&instances, 1) + 1u;
    out->base                = base;
    out->atom_type           = base + plan->layout.atom_type;
    out->type_radius         = base + plan->layout.type_radius;
    out->atom_order          = base + plan->layout.atom_order;
    out->static_runs         = base + plan->layout.static_runs;
    out->mixed_point         = plan->layout.mixed_point ? base + plan->layout.mixed_point : 0;
    out->mixed_molecule_count = plan->layout.mixed_molecule_count;
    out->resident            = plan->layout.resident ? base + plan->layout.resident : 0;
    out->regroups            = base + plan->layout.regroups;
    out->atom_cluster_offset = base + plan->layout.atom_cluster_offset;
    out->bond_pairs          = base + plan->layout.bond_pairs;
    out->bond_base           = base + plan->layout.bond_base;
    out->bond_ids            = base + plan->layout.bond_ids;
    for (uint32_t c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) out->bond_cluster_offset[c] = base + plan->layout.bond_cluster_offset[c];
    out->backbone_index      = base + plan->layout.backbone_index;
    out->backbone_segment    = base + plan->layout.backbone_segment;
    out->backbone_carbonyl   = base + plan->layout.backbone_carbonyl;
    out->backbone_chain      = base + plan->layout.backbone_chain;
    out->nucleic_index       = base + plan->layout.nucleic_index;
    out->nucleic_segment     = base + plan->layout.nucleic_segment;
    out->nucleic_face        = base + plan->layout.nucleic_face;
    for (uint32_t k = 0; k < MD_RENDER_MOL_RING_SIZES; ++k) {
        out->ring_points[k]  = base + plan->layout.ring_points[k];
        out->ring_segment[k] = base + plan->layout.ring_segment[k];
    }
    out->stick_points        = base + plan->layout.stick_points;
    out->stick_segment       = base + plan->layout.stick_segment;
    out->rod_points          = base + plan->layout.rod_points;
    out->rod_segment         = base + plan->layout.rod_segment;
    out->nucleotide_key      = base + plan->layout.nucleotide_key;
    out->gap_points          = base + plan->layout.gap_points;
    out->gap_residue         = base + plan->layout.gap_residue;
    orders_at(&out->orders, &plan->layout.orders, base);
    out->single_bonds        = plan->layout.single_bonds ? base + plan->layout.single_bonds : 0;
    out->lipid_spheres       = base + plan->layout.lipid_spheres;
    out->lipid_tubes         = base + plan->layout.lipid_tubes;
    out->lipid_slab_profile  = base + plan->layout.lipid_slab_profile;
    out->lipid_slab_side     = base + plan->layout.lipid_slab_side;
    out->derived_run_start   = base + plan->layout.derived_run_start;
    out->derived_run_info    = base + plan->layout.derived_run_info;
    out->derived_run_hint    = base + plan->layout.derived_run_hint;
    out->derived_template    = base + plan->layout.derived_template;
    out->derived_attr        = base + plan->layout.derived_attr;
    out->derived_offset      = base + plan->layout.derived_offset;
    out->derived_member      = base + plan->layout.derived_member;
    out->derived_weight      = base + plan->layout.derived_weight;
    out->derived_radius      = base + plan->layout.derived_radius;
    out->lod_range              = base + plan->layout.lod_range;
    out->lod_residue            = base + plan->layout.lod_residue;
    out->lod_bond               = base + plan->layout.lod_bond;
    for (uint32_t j = 0; j < MD_RENDER_MOL_LOD_LEVELS; ++j) {
        out->lod_cluster_offset[j] = base + plan->layout.lod_cluster_offset[j];
        out->lod_key[j]            = base + plan->layout.lod_key[j];
    }
    out->small_tables        = plan->layout.small_molecule_count ? base + plan->layout.small_tables : 0;
    if (content) content[MD_RENDER_CONTENT_GEOMETRY]++;
    return true;
}

/* ---- Bonds of a frame ------------------------------------------------------------ */

static uint32_t search_u32(const uint32_t* v, uint32_t n, uint32_t x) {
    uint32_t lo = 0, hi = n;
    while (lo < hi) {
        const uint32_t mid = (lo + hi) / 2;
        if (v[mid] < x) lo = mid + 1; else hi = mid;
    }
    return lo < n && v[lo] == x ? lo : UINT32_MAX;
}

bool md_render_mol_bonds_plan(md_render_mol_bonds_plan_t* out, const md_system_t* sys, const md_bitset_t* resident,
                              const md_system_state_t* state, const md_bond_delta_t* delta, const md_chem_delta_t* chem, md_temp_scope_t temp) {
    if (!out || !sys) return false;
    memset(out, 0, sizeof(*out));
    md_render_mol_bonds_t* L = &out->layout;
    const uint32_t n       = (uint32_t)sys->atom.count;
    const uint32_t count   = (uint32_t)sys->bond.count;
    const uint32_t nb_sys  = (uint32_t)(sys->bond.count + sys->bond.interaction_count);
    const uint32_t n_rings = (uint32_t)md_ring_data_count(&sys->ring);
    const uint32_t formed  = delta ? (uint32_t)delta->num_formed : 0u;
    if (chem && chem->num_atoms == 0) chem = NULL;
    #define RESIDENT(a) ((uint32_t)(a) < n && (!resident || md_bitset_test(*resident, (uint32_t)(a))))

    /* The system's bonds and rings drawn: all but those broken, those of the
       region (the frame's own), and the rings with an atom in the region or
       a bond broken */
    const uint32_t bwords = (nb_sys + 31) / 32 + 1, rwords = (n_rings + 31) / 32 + 1;
    uint32_t* bvis = md_temp_alloc(temp, (size_t)bwords * 4u);
    uint32_t* rvis = md_temp_alloc(temp, (size_t)rwords * 4u);
    uint8_t*  in_chem = md_temp_alloc_zero(temp, (size_t)formed + 1);     /* a formed bond the region has */
    if (!bvis || !rvis || !in_chem) return false;
    memset(bvis, 0xFF, (size_t)bwords * 4u);
    memset(rvis, 0xFF, (size_t)rwords * 4u);
    #define CLEAR(w, i) ((w)[(i) >> 5] &= ~(1u << ((i) & 31u)))
    if (delta) {
        md_bitset_iter_t it = md_bitset_iter(delta->broken);
        while (md_bitset_iter_next(&it)) if (it.idx < count) CLEAR(bvis, it.idx);
    }
    if (chem) {
        for (size_t k = 0; k < chem->num_bonds; ++k) {
            const uint32_t bi = chem->bond_idx[k];
            if (bi < count) CLEAR(bvis, bi);
            else if (bi - count < formed) in_chem[bi - count] = 1;
        }
    }
    for (uint32_t r = 0; r < n_rings; ++r) {
        const int32_t* ra = md_ring_atoms(&sys->ring, r);
        const uint32_t rn = (uint32_t)md_ring_size(&sys->ring, r);
        bool gone = false;
        for (uint32_t l = 0; l < rn && !gone; ++l) {
            if (chem) {
                gone = ra[l] >= 0 && search_u32((const uint32_t*)chem->atom_idx, (uint32_t)chem->num_atoms, (uint32_t)ra[l]) != UINT32_MAX;
            } else if (delta && !md_bitset_empty(delta->broken)) {
                /* without a region: a bond of the ring broken */
                const int32_t x = ra[l], y = ra[(l + 1) % rn];
                md_bond_iter_t it = md_bond_iter(&sys->bond, (size_t)(x >= 0 ? x : 0));
                for (; x >= 0 && md_bond_iter_has_next(&it) && !gone; md_bond_iter_next(&it)) {
                    const size_t bi = md_bond_iter_bond_index(&it);
                    gone = md_bond_iter_atom_index(&it) == y && bi < count && md_bitset_test(delta->broken, (uint32_t)bi);
                }
            }
        }
        if (gone) CLEAR(rvis, r);
    }
    #undef CLEAR

    /* The frame's own bonds: the region's (md_chem_delta_t's flags), and the
       formed ones it has not (their own flags); both ends resident */
    const uint32_t n_own_max = (uint32_t)(chem ? chem->num_bonds : 0) + formed;
    ocand_t* own = md_temp_alloc(temp, ((size_t)n_own_max + 1) * sizeof(ocand_t));     /* a, b: atoms of the system */
    if (!own) return false;
    uint32_t n_region = 0, n_own = 0;
    for (size_t k = 0; chem && k < chem->num_bonds; ++k) {
        const uint32_t bi = chem->bond_idx[k];
        md_atom_pair_t p;
        if (bi < count) p = md_bond_pair(&sys->bond, (md_bond_idx_t)(bi));
        else if (bi - count < formed) p = delta->formed_pair[bi - count];
        else continue;
        if (!RESIDENT(p.idx[0]) || !RESIDENT(p.idx[1])) continue;
        own[n_own] = (ocand_t){ .a = (uint32_t)p.idx[0], .b = (uint32_t)p.idx[1], .flags = (uint32_t)chem->bond_flags[k], .id = bi, .edge = n_own };
        n_own++;
    }
    n_region = n_own;
    for (uint32_t k = 0; k < formed; ++k) {
        const md_atom_pair_t p = delta->formed_pair[k];
        if (in_chem[k] || !RESIDENT(p.idx[0]) || !RESIDENT(p.idx[1])) continue;
        own[n_own] = (ocand_t){ .a = (uint32_t)p.idx[0], .b = (uint32_t)p.idx[1], .flags = (uint32_t)delta->formed_flags[k], .id = count + k, .edge = n_own };
        n_own++;
    }

    /* The orders of the region's bonds, over the graph of them: its atoms
       those they join (the region's every covalent bond is among them) */
    orders_host_t oh;
    memset(&oh, 0, sizeof(oh));
    uint8_t* multiple = NULL;
    if (n_region) {
        uint32_t* atom = md_temp_alloc(temp, (size_t)n_region * 2u * 4u);
        if (!atom) return false;
        for (uint32_t j = 0; j < n_region; ++j) { atom[2 * j] = own[j].a; atom[2 * j + 1] = own[j].b; }
        md_sort_radix_u32(atom, (size_t)n_region * 2u);
        uint32_t na = 0;
        for (uint32_t j = 0; j < n_region * 2u; ++j) if (na == 0 || atom[na - 1] != atom[j]) atom[na++] = atom[j];
        uint32_t* off  = md_temp_alloc_zero(temp, ((size_t)na + 2) * 4u);
        int32_t*  nbr  = md_temp_alloc(temp, (size_t)n_region * 2u * 4u);
        int32_t*  edge = md_temp_alloc(temp, (size_t)n_region * 2u * 4u);
        md_bond_flags_t* flg = md_temp_alloc(temp, ((size_t)n_region + 1) * sizeof(md_bond_flags_t));
        uint8_t*  hyb  = md_temp_alloc(temp, (size_t)na + 1);
        uint8_t*  ok   = md_temp_alloc(temp, (size_t)na + 1);
        ocand_t*  cand = md_temp_alloc(temp, ((size_t)n_region + 1) * sizeof(ocand_t));
        if (!off || !nbr || !flg || !edge || !hyb || !ok || !cand) return false;
        for (uint32_t j = 0; j < n_region; ++j) {
            cand[j] = own[j];
            flg[j] = (md_bond_flags_t)own[j].flags;
            cand[j].a = search_u32(atom, na, own[j].a);
            cand[j].b = search_u32(atom, na, own[j].b);
            off[cand[j].a + 1]++;
            off[cand[j].b + 1]++;
        }
        for (uint32_t x = 0; x < na; ++x) off[x + 1] += off[x];
        uint32_t* fill = md_temp_alloc(temp, ((size_t)na + 1) * 4u);
        if (!fill) return false;
        memcpy(fill, off, (size_t)na * 4u);
        for (uint32_t j = 0; j < n_region; ++j) {
            const uint32_t a = cand[j].a, b = cand[j].b;
            nbr[fill[a]] = (int32_t)b; edge[fill[a]++] = (int32_t)j;
            nbr[fill[b]] = (int32_t)a; edge[fill[b]++] = (int32_t)j;
        }
        for (uint32_t x = 0; x < na; ++x) {     /* the region's hybridization is the frame's */
            const uint32_t r = search_u32((const uint32_t*)chem->atom_idx, (uint32_t)chem->num_atoms, atom[x]);
            hyb[x] = (uint8_t)(r != UINT32_MAX ? md_atom_flags_hybridization(chem->atom_flags[r]) : md_atom_hybridization(&sys->atom, atom[x]));
            ok[x]  = 1;
        }
        const bool own_xyz = state && state->xyz && state->num_atoms >= n;
        const ograph_t g = {
            .n = na, .atom = atom, .off = off, .nbr = nbr, .nbr_edge = edge, .edge_flags = flg, .edge_count = n_region,
            .hyb = hyb, .ok = ok, .sys = sys,
            .xyz = own_xyz ? (const float*)state->xyz :
                   (md_system_state_has_coords(&sys->reference) && sys->reference.num_atoms >= n) ? (const float*)sys->reference.xyz : NULL,
        };
        if (!build_orders(&oh, &g, cand, n_region, &chem->ring, n_rings, temp)) return false;
        multiple = oh.multiple;
    }

    /* The frame's own bonds drawn as one stick each, by kind */
    uint32_t koff[MD_RENDER_MOL_BOND_KIND_COUNT + 1] = { 0 };
    for (uint32_t j = 0; j < n_own; ++j) {
        if (j < n_region && multiple && multiple[j]) continue;
        koff[MD_RENDER_MOL_BOND_KIND(md_bond_kind((md_bond_flags_t)own[j].flags)) + 1]++;
    }
    for (uint32_t c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) koff[c + 1] += koff[c];
    const uint32_t n_pairs = koff[MD_RENDER_MOL_BOND_KIND_COUNT];

    uint64_t o = 0;
    L->bond_visible = o; o = align256(o + (uint64_t)bwords * 4u);
    L->ring_visible = o; o = align256(o + (uint64_t)rwords * 4u);
    L->pairs        = o; o = align256(o + (uint64_t)n_pairs * 8u);
    L->pair_points  = o; o = align256(o + (uint64_t)n_pairs * 8u);   /* the update's */
    L->pair_id      = o; o = align256(o + (uint64_t)n_pairs * 4u);
    memcpy(L->pair_offset, koff, sizeof(koff));
    o = orders_layout(&L->orders, &oh, o, true);
    out->size = o ? o : 256u;
    uint8_t* img = md_temp_alloc_zero(temp, (size_t)out->size);
    if (!img) return false;
    memcpy(img + L->bond_visible, bvis, (size_t)bwords * 4u);
    memcpy(img + L->ring_visible, rvis, (size_t)rwords * 4u);
    {
        uint32_t at[MD_RENDER_MOL_BOND_KIND_COUNT];
        memcpy(at, koff, sizeof(at));
        uint32_t* pairs = (uint32_t*)(img + L->pairs);
        uint32_t* ids   = (uint32_t*)(img + L->pair_id);
        for (uint32_t j = 0; j < n_own; ++j) {
            if (j < n_region && multiple && multiple[j]) continue;
            const uint32_t q = at[MD_RENDER_MOL_BOND_KIND(md_bond_kind((md_bond_flags_t)own[j].flags))]++;
            pairs[2 * q] = own[j].a;
            pairs[2 * q + 1] = own[j].b;
            ids[q] = own[j].id;
        }
    }
    if (n_region) orders_image(img, &L->orders, &oh);
    out->data = img;
    #undef RESIDENT
    return true;
}

bool md_render_mol_bonds_write(md_gpu_stream_t s, md_render_mol_bonds_t* out, const md_render_mol_bonds_plan_t* plan, md_gpu_addr_t base,
                               uint64_t content[MD_RENDER_CONTENT_COUNT]) {
    if (!s || !out || !plan || !base || !plan->data) return false;
    if (!md_gpu_upload(s, base, plan->data, (size_t)plan->size)) return false;
    *out = plan->layout;
    out->bond_visible = base + plan->layout.bond_visible;
    out->ring_visible = base + plan->layout.ring_visible;
    out->pairs        = base + plan->layout.pairs;
    out->pair_points  = base + plan->layout.pair_points;
    out->pair_id      = base + plan->layout.pair_id;
    orders_at(&out->orders, &plan->layout.orders, base);
    if (content) content[MD_RENDER_CONTENT_GEOMETRY]++;
    return true;
}

/* ---- Kernels and the update ----------------------------------------------------- */

struct md_render_mol {
    md_allocator_i* alloc;
    md_gpu_kernel_t k_clear, k_bounds, k_dims, k_count, k_scan, k_write, k_run_scan, k_place, k_offsets, k_mixed, k_gather, k_velocity, k_points_of;
    md_gpu_kernel_t k_fr_gather[3], k_fr_reorder, k_fr_permute;     /* gather: 1, 2, 4 frames */
    md_gpu_kernel_t k_bb_support, k_bb_orient, k_bb_profile;        /* the cartoon */
    md_gpu_kernel_t k_na_axis;                                       /* the nucleic band */
    md_gpu_kernel_t k_derive;                                        /* the derived points */
    md_gpu_kernel_t k_lod;                                           /* the level of detail's points */
    md_gpu_kernel_t k_lod_wide;                                      /* ... its coarse levels' sums, a group a point */
    md_gpu_kernel_t k_lod_colors;                                    /* ... their colours */
    md_gpu_kernel_t k_bond_sides;                                    /* the double bonds' sides */
    md_gpu_kernel_t k_bond_partners;                                 /* the partners' sides */
    md_gpu_kernel_t k_slab_axes;                                     /* the sterols' slabs' axes */
};

/* Mirrors Args of md_render_mol.slang */
typedef struct gpu_mol_args_t {
    md_gpu_addr_t position, velocity, radius_override, points, vel_out;
    md_gpu_addr_t params, mol_slot, cnt, sums, types, type_radius;
    md_gpu_addr_t kinds, kind_atom, kind_type, kind_bond_local, run_start, recs0, recs1, mixed_pos, mixed_atoms;
    md_gpu_addr_t atom_order, mixed_point, atom_cluster_offset, bond_pairs, run_hint, bond_cluster_offset;
    md_gpu_addr_t frame[4], fpar[4], qsrc, qdst, qpar, src_point, resident, regroups;
    md_gpu_addr_t bb_index, bb_segment, bb_carbonyl, bb_chain, bb_axis, bb_flip, bb_ss, bb_out;
    md_gpu_addr_t na_index, na_face, na_axis;
    md_gpu_addr_t der_offset, der_member, der_weight, der_radius;
    md_gpu_addr_t ord_points, ord_ref, ord_side, prt_points, prt_ref, prt_side, lip_tubes, lip_side, lip_axis;
    md_gpu_addr_t lod_range;
    uint32_t stride, n_mol, cells, n_atoms, static_atoms, static_atom_clusters, static_bonds, static_bond_clusters;
    uint32_t has_bonds, mode, n, atom_count, type_count, vel_stride, has_velocity, has_radius, mixed_count;
    uint32_t fr_threads;
    uint32_t frame_count, quantized, has_src, has_fvel, has_resident, resident_words;
    float    w[4], dw[4];
    uint32_t bb_count, bb_chains, bb_history, has_ss;
    float    bb_scale[3];                                           /* coil, helix, sheet */
    uint32_t dbg, na_count, der_count, der_cell, ord_count, prt_count, lip_count, lod_count;
    uint32_t vel_derive;
    float    vel_inv_dt;
    uint32_t vel_instance, packed, static_run_count, page_shift;
    md_gpu_addr_t static_runs;
    md_gpu_addr_t page_table;
    uint32_t page_base, has_pages;
    md_gpu_addr_t pt_start, pt_hint, mix0, mix1;
    md_gpu_addr_t der_run_start, der_run_info, der_run_hint, der_template;
    md_gpu_addr_t pk_words, pk_w, pk_box, pk_vbox;   /* packed points (topo->packed_points); pk_vbox: the velocities' */
    md_gpu_addr_t mol_first, slot_of_mol, pts_src, pts_dst;   /* atom -> point (atom_point_of); points_of's lists */
    uint32_t mol_count, pts_count, mol_back, mol_ahead;
    float    loc[12];                                               /* md_render_mol_atoms_t.to_local (has_local) */
    uint32_t has_local, lod_wide_first;
    md_gpu_addr_t lod_wide;                                         /* the coarse levels' points, summed (lod_points_wide) */
    md_gpu_addr_t lod_bond;                                         /* lod_colors: per static point, its bonds' halves summed */
    uint32_t lod_weigh;                                             /* lod_colors: 0 alike, 1 spacefill, 2 licorice, 3 ball and stick */
    float    lod_stick, lod_ball, _lwpad;                           /* its stick's radius, ball scale */
} gpu_mol_args_t;
_Static_assert(sizeof(gpu_mol_args_t) == 85 * 8 + 78 * 4, "gpu_mol_args_t mirrors Args");

/* The bench's probes of the regroup's write (not in the header): what it
   leaves out (see Args.dbg in the shader: the atoms' order, the bonds; never
   the records, which the next regroup reads). Wrong topologies until the
   next full regroup; timing only. */
static uint32_t g_write_dbg = 0u;
void md_render_mol_debug_write(uint32_t leave_out) { g_write_dbg = leave_out; }

md_render_mol_ctx_t md_render_mol_create(md_gpu_device_t device, md_allocator_i* alloc) {
    if (!device) return NULL;
    if (!alloc) alloc = md_get_heap_allocator();
    md_render_mol_ctx_t r = md_alloc(alloc, sizeof(struct md_render_mol));
    if (!r) return NULL;
    memset(r, 0, sizeof(*r));
    r->alloc = alloc;
    md_gpu_kernel_desc_t kd;
    kd = md_shader_md_render_mol_sol_clear_kernel();   r->k_clear   = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_sol_bounds_kernel();  r->k_bounds  = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_sol_dims_kernel();    r->k_dims    = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_sol_count_kernel();   r->k_count   = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_sol_scan_kernel();    r->k_scan    = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_sol_write_kernel();   r->k_write   = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_sol_offsets_kernel(); r->k_offsets = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_sol_run_scan_kernel(); r->k_run_scan = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_sol_place_kernel();    r->k_place   = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_sol_mixed_kernel();   r->k_mixed   = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_sol_gather_kernel();  r->k_gather  = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_sol_velocity_kernel(); r->k_velocity = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_points_of_kernel(); r->k_points_of = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_fr_gather1_kernel();  r->k_fr_gather[0] = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_fr_gather2_kernel();  r->k_fr_gather[1] = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_fr_gather4_kernel();  r->k_fr_gather[2] = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_fr_reorder_kernel();  r->k_fr_reorder = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_fr_permute_kernel();  r->k_fr_permute = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_bb_support_kernel();  r->k_bb_support = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_bb_orient_kernel();   r->k_bb_orient  = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_bb_profile_kernel();  r->k_bb_profile = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_na_axis_kernel();     r->k_na_axis    = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_derive_kernel();      r->k_derive     = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_lod_points_kernel();   r->k_lod        = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_lod_points_wide_kernel(); r->k_lod_wide = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_lod_colors_kernel();   r->k_lod_colors = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_bond_sides_kernel();  r->k_bond_sides = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_bond_partners_kernel(); r->k_bond_partners = md_gpu_kernel_create(device, &kd);
    kd = md_shader_md_render_mol_slab_axes_kernel();   r->k_slab_axes  = md_gpu_kernel_create(device, &kd);
    if (!r->k_clear || !r->k_bounds || !r->k_dims || !r->k_count || !r->k_scan || !r->k_write || !r->k_offsets || !r->k_run_scan || !r->k_place ||
        !r->k_mixed || !r->k_gather || !r->k_velocity || !r->k_points_of || !r->k_fr_gather[0] || !r->k_fr_gather[1] || !r->k_fr_gather[2] ||
        !r->k_fr_reorder || !r->k_fr_permute || !r->k_bb_support || !r->k_bb_orient || !r->k_bb_profile || !r->k_na_axis || !r->k_derive || !r->k_lod || !r->k_lod_wide || !r->k_lod_colors || !r->k_bond_sides || !r->k_bond_partners || !r->k_slab_axes) {
        MD_LOG_ERROR("md_render_mol: kernel creation failed: %s", md_gpu_last_error());
        md_render_mol_destroy(r);
        return NULL;
    }
    return r;
}

void md_render_mol_destroy(md_render_mol_ctx_t r) {
    if (!r) return;
    md_gpu_kernel_t* k[] = { &r->k_clear, &r->k_bounds, &r->k_dims, &r->k_count, &r->k_scan, &r->k_write, &r->k_offsets, &r->k_run_scan, &r->k_place,
                             &r->k_mixed, &r->k_gather, &r->k_velocity, &r->k_points_of, &r->k_fr_gather[0], &r->k_fr_gather[1], &r->k_fr_gather[2],
                             &r->k_fr_reorder, &r->k_fr_permute, &r->k_bb_support, &r->k_bb_orient, &r->k_bb_profile, &r->k_na_axis, &r->k_derive, &r->k_lod, &r->k_lod_wide, &r->k_lod_colors, &r->k_bond_sides, &r->k_bond_partners, &r->k_slab_axes };
    for (size_t i = 0; i < sizeof(k) / sizeof(k[0]); ++i) if (*k[i]) md_gpu_kernel_destroy(*k[i]);
    md_free(r->alloc, r, sizeof(*r));
}

/* The frames' gather: at most FR_GROUPS groups of 64, each thread striding
   over the points (at 10M about 19 a thread). Measured against a thread a
   point (up to the launch limit, 2.4 a thread at 10M): the GTX 1060 0.1-0.2
   ms faster for two and four frames (2.21 -> 2.11, 3.74 -> 3.52), the M4 the
   same within its noise. Fewer groups gained nothing more on either.
   md_render_mol_debug_frame_groups (the bench's and the tests', not in the
   header) sets another cap; 0 restores this one. */
#define FR_GROUPS 8192u
static uint32_t g_fr_groups = 0u;
void md_render_mol_debug_frame_groups(uint32_t groups) { g_fr_groups = groups; }

static md_gpu_grid_t groups_for(uint32_t threads, uint32_t per_group) {
    uint32_t g = (threads + per_group - 1) / per_group;
    if (g > 65535) g = 65535;
    if (g == 0) g = 1;
    return md_gpu_grid(g, 1, 1);
}

/* The update's launches, with a hook after each (the bench's per-pass profile) */
typedef void (*pass_hook_t)(void* user, const char* pass);

static bool launch(md_gpu_stream_t s, md_gpu_kernel_t k, md_gpu_grid_t g, const gpu_mol_args_t* a, pass_hook_t hook, void* user, const char* name) {
    if (!md_gpu_launch(s, k, g, a, sizeof(*a))) return false;
    if (hook) hook(user, name);
    return true;
}

/* The arguments every kernel shares: the topology, the per-frame block */
static void base_args(gpu_mol_args_t* a, const md_render_mol_topo_t* topo, md_gpu_addr_t dynamic) {
    const uint32_t cells = topo->grid_cells, n_mol = topo->small_molecule_count;
    const dyn_layout_t   D  = dyn_of(topo);
    const small_layout_t SL = small_layout(n_mol, topo->kind_count, topo->kind_atom_count, topo->kind_bond_count, topo->small_bond_count, topo->small_atom_count, topo->mixed_bond_count,
                                           topo->mixed_molecule_count);
    memset(a, 0, sizeof(*a));
    a->dbg = g_write_dbg;
    if (dynamic) {
        a->points         = dynamic + D.points;
        a->packed         = topo->packed_points ? 1u : 0u;
        a->pk_words       = topo->packed_points ? dynamic + D.pk_words : 0;   /* (at offset 0) */
        a->pk_w           = topo->packed_points ? dynamic + D.pk_w : 0;
        a->pk_box         = topo->packed_points ? dynamic + D.pk_box : 0;
        a->vel_out        = dynamic + D.velocity;
        a->pk_vbox        = topo->packed_points ? dynamic + D.pk_vbox : 0;   /* (in a block with velocities alone) */
        a->params         = dynamic + D.params;
        a->mol_slot       = dynamic + D.mol_slot;
        a->cnt            = dynamic + D.cnt;
        a->sums           = dynamic + D.sums;
    }
    a->atom_count         = topo->point_count;      /* the kernels go over points */
    a->resident           = topo->resident;
    a->regroups           = topo->regroups;
    a->has_resident       = topo->resident ? 1u : 0u;
    a->resident_words     = (topo->atom_count + 31) / 32;
    a->type_count         = topo->type_count;
    a->types              = topo->atom_type;
    a->type_radius        = topo->type_radius;
    if (topo->small_tables) {
        a->kinds           = topo->small_tables + SL.kinds;
        a->kind_atom       = topo->small_tables + SL.kind_atom;
        a->kind_type       = topo->small_tables + SL.kind_type;
        a->kind_bond_local = topo->small_tables + SL.kind_bond_local;
        a->recs0           = topo->small_tables + SL.recs0;
        a->recs1           = topo->small_tables + SL.recs1;
        a->run_start       = topo->small_tables + SL.run_start;
        a->run_hint        = topo->small_tables + SL.run_hint;
        a->pt_start        = topo->small_tables + SL.pt_start;
        a->pt_hint         = topo->small_tables + SL.pt_hint;
        a->mixed_pos       = topo->small_tables + SL.mixed_pos;
        a->mixed_atoms     = topo->small_tables + SL.mixed_atoms;
        a->mix0            = topo->mixed_molecule_count ? topo->small_tables + SL.mix0 : 0;
        a->mix1            = topo->mixed_molecule_count ? topo->small_tables + SL.mix1 : 0;
        a->mol_first       = topo->small_tables + SL.mol_first;
        a->slot_of_mol     = topo->small_tables + SL.slot_of_mol;
        a->mol_count       = topo->small_molecule_count;
        a->mol_back        = topo->small_search[0];
        a->mol_ahead       = topo->small_search[1];
    }
    a->static_runs         = topo->static_runs;
    a->static_run_count    = topo->static_run_count;
    a->atom_order          = topo->atom_order;
    a->mixed_point         = topo->mixed_point;
    a->atom_cluster_offset = topo->atom_cluster_offset;
    a->bond_pairs          = topo->bond_pairs;      /* the covalent bonds are first: they start at 0 */
    a->bond_cluster_offset = topo->bond_cluster_offset[COVALENT];
    a->n_mol               = n_mol;
    a->cells               = cells;
    a->n_atoms             = topo->small_atom_count;
    a->static_atoms        = topo->point_count - topo->small_atom_count;
    a->static_atom_clusters= topo->atom_cluster_count - cells;
    a->has_bonds           = topo->small_bond_count ? 1u : 0u;
    a->static_bonds        = (topo->bond_kind_offset[COVALENT + 1] - topo->bond_kind_offset[COVALENT]) - topo->small_bond_count;
    a->static_bond_clusters= a->has_bonds ? topo->bond_cluster_count[COVALENT] - cells : 0;
    a->mixed_count         = topo->mixed_bond_count;
    a->n                   = D.scan_n;
    a->bb_index            = topo->backbone_index;
    a->bb_segment          = topo->backbone_segment;
    a->bb_carbonyl         = topo->backbone_carbonyl;
    a->bb_chain            = topo->backbone_chain;
    a->bb_count            = topo->backbone_count;
    a->bb_chains           = topo->backbone_chain_count;
    a->na_index            = topo->nucleic_index;
    a->na_face             = topo->nucleic_face;
    a->na_count            = topo->nucleic_count;
    a->der_run_start       = topo->derived_run_start;
    a->der_run_info        = topo->derived_run_info;
    a->der_run_hint        = topo->derived_run_hint;
    a->der_template        = topo->derived_template;
    a->der_offset          = topo->derived_offset;
    a->der_member          = topo->derived_member;
    a->der_weight          = topo->derived_weight;
    a->der_radius          = topo->derived_radius;
    a->der_count           = topo->derived_count;
    a->lod_range           = topo->lod_range;
    a->lod_count           = topo->lod_point_count;
    a->ord_points          = topo->orders.order_atoms;
    a->ord_ref             = topo->orders.order_ref;
    a->ord_count           = topo->orders.order_count[0];
    a->prt_points          = topo->orders.partner_atoms;
    a->prt_ref             = topo->orders.partner_ref;
    a->prt_count           = topo->orders.partner_count;
    a->lip_tubes           = topo->lipid_tubes + ((uint64_t)topo->lipid_tube_count[0] + topo->lipid_tube_count[1]) * 4u;   /* the slabs' */
    a->lip_side            = topo->lipid_slab_side;
    a->lip_count           = topo->lipid_tube_count[2];
    if (dynamic) {
        a->bb_axis  = dynamic + D.bb_axis;
        a->bb_flip  = dynamic + D.bb_flip;
        a->na_axis  = dynamic + D.na_axis;
        a->ord_side = dynamic + D.ord_side;
        a->prt_side = dynamic + D.prt_side;
        a->lip_axis = dynamic + D.lip_axis;
    }
}

/* The small molecules into grid cells, by the positions `a` points at */
static bool run_regroup(md_render_mol_ctx_t r, md_gpu_stream_t s, gpu_mol_args_t* a, const md_render_mol_topo_t* topo, pass_hook_t hook, void* user) {
    const uint32_t cells = topo->grid_cells, n_mol = topo->small_molecule_count;
    const dyn_layout_t D = dyn_of(topo);
    bool ok = true;
    ok = ok && launch(s, r->k_clear,  groups_for(4 * (cells + 1) > 16 ? 4 * (cells + 1) : 16, 64), a, hook, user, "clear");
    ok = ok && launch(s, r->k_bounds, groups_for(n_mol, 64), a, hook, user, "bounds");
    ok = ok && launch(s, r->k_dims,   md_gpu_grid(1, 1, 1), a, hook, user, "dims");
    ok = ok && launch(s, r->k_count,  groups_for(n_mol, 64), a, hook, user, "count");
    a->mode = 0;
    ok = ok && launch(s, r->k_scan, md_gpu_grid(D.scan_blocks, 1, 1), a, hook, user, "scan");
    if (D.scan_blocks > 1) {
        a->mode = 1;
        ok = ok && launch(s, r->k_scan, md_gpu_grid(1, 1, 1), a, hook, user, "scan sums");
        a->mode = 2;
        ok = ok && launch(s, r->k_scan, md_gpu_grid(D.scan_blocks, 1, 1), a, hook, user, "scan add");
    }
    ok = ok && launch(s, r->k_write,   groups_for(n_mol, 64), a, hook, user, "write");
    /* the records in the new order back where they are read (the runs', md_render's), for the next regroup too */
    ok = ok && md_gpu_copy(s, a->recs0, a->recs1, (size_t)n_mol * 16u);
    if (a->mix0) ok = ok && md_gpu_copy(s, a->mix0, a->mix1, (size_t)n_mol * 4u);
    if (ok && hook) hook(user, "records");
    {
        /* the runs' starts: the write left each molecule's points and bonds at its slot; their exclusive prefix in slot
           order (each cell's own counted apart would not follow its molecules' order: separate atomics). Then each
           molecule placed at its first point (sol_place): its atoms' points, its record's, the hints. */
        const uint32_t n_saved = a->n, blocks = D.run_blocks;
        const md_gpu_addr_t sums_saved = a->sums, bonds_start = a->run_start;
        a->n = n_mol;
        a->sums = a->sums - D.sums + D.run_sums;       /* the same block */
        for (int k = 0; k < 2; ++k) {
            if (k == 1 && !topo->small_bond_count) break;
            a->run_start = k == 0 ? a->pt_start : bonds_start;      /* the scan's array */
            a->mode = 0;
            ok = ok && launch(s, r->k_run_scan, md_gpu_grid(blocks, 1, 1), a, hook, user, "run scan");
            if (blocks > 1) {
                a->mode = 1;
                ok = ok && launch(s, r->k_run_scan, md_gpu_grid(1, 1, 1), a, hook, user, "run scan sums");
                a->mode = 2;
                ok = ok && launch(s, r->k_run_scan, md_gpu_grid(blocks, 1, 1), a, hook, user, "run scan add");
            }
        }
        a->run_start = bonds_start;
        ok = ok && launch(s, r->k_place, groups_for(n_mol, 64), a, hook, user, "place");
        a->n = n_saved;
        a->sums = sums_saved;
    }
    ok = ok && launch(s, r->k_offsets, groups_for(cells + 1, 64), a, hook, user, "offsets");
    if (topo->mixed_bond_count) ok = ok && launch(s, r->k_mixed, groups_for(topo->mixed_bond_count, 64), a, hook, user, "mixed");
    return ok;
}

static bool frames_match(const md_render_mol_frames_t* fr, const md_render_mol_topo_t* topo) {
    return fr->base && fr->topology_base == topo->base && fr->topology_version == topo->topology_version &&
           fr->topology_instance == topo->instance && fr->point_count == topo->point_count;
}

static md_gpu_addr_t frame_buffer(const md_render_mol_frames_t* fr, uint32_t b) {
    const frames_layout_t L = frames_layout(fr->point_count, fr->slots);
    return fr->base + L.buffers + (uint64_t)b * L.frame;
}

static md_gpu_addr_t frame_params(const md_render_mol_frames_t* fr, uint32_t slot) {
    return fr->base + frames_layout(fr->point_count, fr->slots).params + (uint64_t)slot * 128u;
}

/* Velocities are written (and drawn) when given, or from frames with a
   derivative */
static bool has_velocity(const md_render_mol_atoms_t* atoms) {
    if (atoms->frames) {
        if (atoms->frame_count < 2) return false;
        for (uint32_t k = 0; k < atoms->frame_count && k < 4; ++k) if (atoms->frame_dw[k] != 0.0f) return true;
        return false;
    }
    return atoms->velocity != 0 || atoms->velocity_dt > 0.0f;
}

static bool frame_param_words(uint32_t out[32], const md_render_mol_frame_t* f);

/* n atoms at src to their points at dst (atom_point_of) */
static bool points_of(md_render_mol_ctx_t r, md_gpu_stream_t s, const gpu_mol_args_t* a, md_gpu_addr_t src, md_gpu_addr_t dst, uint32_t n,
                      pass_hook_t hook, void* user) {
    if (!n) return true;
    gpu_mol_args_t ap = *a;
    ap.pts_src = src; ap.pts_dst = dst; ap.pts_count = n;
    return launch(s, r->k_points_of, groups_for(n, 64), &ap, hook, user, "points of atoms");
}

/* An orders' lists of atoms to their twins of points */
static bool orders_points(md_render_mol_ctx_t r, md_gpu_stream_t s, const gpu_mol_args_t* a, const md_render_mol_orders_t* o, pass_hook_t hook, void* user) {
    bool ok = points_of(r, s, a, o->order_atoms, o->order_points, 2u * (o->order_count[0] + o->order_count[1]), hook, user) &&
              points_of(r, s, a, o->partner_atoms, o->partner_points, 2u * o->partner_count, hook, user);
    for (uint32_t k = 0; ok && k < MD_RENDER_MOL_RING_SIZES; ++k) ok = points_of(r, s, a, o->aromatic_atoms[k], o->aromatic_points[k], (3u + k) * o->aromatic_count[k], hook, user);
    return ok;
}

bool md_render_mol_points_of(md_render_mol_ctx_t r, md_gpu_stream_t s, const md_render_mol_topo_t* topo, md_gpu_addr_t atoms, md_gpu_addr_t points, uint32_t count) {
    if (!r || !s || !topo || (count && (!atoms || !points))) return false;
    gpu_mol_args_t a;
    base_args(&a, topo, 0);
    return points_of(r, s, &a, atoms, points, count, NULL, NULL);
}

bool md_render_mol_lod_colors(md_render_mol_ctx_t r, md_gpu_stream_t s, const md_render_mol_topo_t* topo,
                              const md_render_paged_t* atom_color, uint32_t atom_base, const md_render_mol_rep_t* weigh_as,
                              md_gpu_addr_t out) {
    if (!r || !s || !topo || !atom_color || !atom_color->data || !out) return false;
    if (!topo->lod_point_count) return true;
    gpu_mol_args_t a;
    base_args(&a, topo, 0);
    a.lod_count = topo->lod_point_count;
    a.qsrc      = atom_color->data;
    a.qpar      = atom_color->pages;
    a.mode      = atom_color->pages ? atom_color->page_shift : 0u;
    a.qdst      = out;
    a.n         = atom_base;
    a.lod_bond  = topo->lod_bond;
    a.lod_weigh = 0u;
    if (weigh_as && topo->lod_bond) {
        switch (weigh_as->type) {
        case MD_RENDER_MOL_REP_SPACEFILL: a.lod_weigh = 1u; break;
        case MD_RENDER_MOL_REP_LICORICE:
            a.lod_weigh = 2u;
            a.lod_stick = weigh_as->params.licorice.radius;
            break;
        case MD_RENDER_MOL_REP_BALL_AND_STICK:
            a.lod_weigh = 3u;
            a.lod_stick = weigh_as->params.ball_and_stick.stick_radius;
            a.lod_ball  = weigh_as->params.ball_and_stick.ball_scale;
            break;
        default: break;
        }
    }
    return launch(s, r->k_lod_colors, groups_for(topo->lod_point_count, 64), &a, NULL, NULL, "lod colors");
}

static bool bonds_points(md_render_mol_ctx_t r, md_gpu_stream_t s, const gpu_mol_args_t* a, const md_render_mol_bonds_t* fb, pass_hook_t hook, void* user) {
    const uint32_t np = fb->pair_offset[MD_RENDER_MOL_BOND_KIND_COUNT];
    return points_of(r, s, a, fb->pairs, fb->pair_points, 2u * np, hook, user) && orders_points(r, s, a, &fb->orders, hook, user);
}

bool md_render_mol_bonds_points(md_render_mol_ctx_t r, md_gpu_stream_t s, const md_render_mol_topo_t* topo, const md_render_mol_bonds_t* bonds) {
    if (!r || !s || !topo || !bonds) return false;
    gpu_mol_args_t a;
    base_args(&a, topo, 0);
    return bonds_points(r, s, &a, bonds, NULL, NULL);
}

static bool update_impl(md_render_mol_ctx_t r, md_gpu_stream_t s, const md_render_mol_topo_t* topo,
                        md_gpu_addr_t dynamic, const md_render_mol_atoms_t* atoms,
                        md_render_mol_update_flags_t flags, uint64_t content[MD_RENDER_CONTENT_COUNT],
                        pass_hook_t hook, void* user) {
    const md_render_mol_frames_t* fr = atoms ? atoms->frames : NULL;
    if (!r || !s || !topo || !atoms || !topo->base || !dynamic || (!fr && !atoms->position)) {
        MD_LOG_ERROR("md_render_mol_update: missing context, stream, topology, per-frame block or positions");
        return false;
    }
    if (dynamic & 15u) {
        MD_LOG_ERROR("md_render_mol_update: the per-frame block must be 16-byte aligned");
        return false;
    }
    const bool regroup = (flags & MD_RENDER_MOL_UPDATE_REGROUP) && topo->grid_cells;
    const bool radii   = (flags & MD_RENDER_MOL_UPDATE_RADII) != 0;
    const bool derive  = atoms->velocity_dt > 0.0f;
    if (derive && (fr || atoms->velocity)) {
        MD_LOG_ERROR("md_render_mol_update: velocities from velocity_dt, or given, or of frames: one of them");
        return false;
    }
    if (atoms->velocity_dt < 0.0f || atoms->velocity_dt != atoms->velocity_dt) {
        MD_LOG_ERROR("md_render_mol_update: velocity_dt %g is not a time (0: none)", (double)atoms->velocity_dt);
        return false;
    }
    if (fr) {
        if (regroup) {
            MD_LOG_ERROR("md_render_mol_update: with frames, the regroup belongs to md_render_mol_frame_upload");
            return false;
        }
        if (!frames_match(fr, topo)) {
            MD_LOG_ERROR("md_render_mol_update: the frames are not of this topology");
            return false;
        }
        const uint32_t n = atoms->frame_count;
        if (n != 1 && n != 2 && n != 4) {
            MD_LOG_ERROR("md_render_mol_update: frame_count must be 1, 2 or 4 (is %u)", n);
            return false;
        }
        for (uint32_t k = 0; k < n; ++k) {
            uint32_t sl = atoms->frame_slot[k];
            if (sl >= fr->slots || !(fr->valid & (1u << sl))) {
                MD_LOG_ERROR("md_render_mol_update: frame_slot[%u] = %u holds no frame", k, sl);
                return false;
            }
        }
    }

    gpu_mol_args_t a;
    base_args(&a, topo, dynamic);
    a.position            = atoms->position;
    a.stride              = atoms->stride ? atoms->stride : 12u;
    a.velocity            = atoms->velocity;
    a.vel_stride          = atoms->velocity_stride ? atoms->velocity_stride : 8u;
    a.has_velocity        = !fr && atoms->velocity ? 1u : 0u;
    a.radius_override     = atoms->radius;
    a.has_radius          = atoms->radius ? 1u : 0u;
    if (atoms->page_table) {
        if (atoms->page_shift > 24u) {
            MD_LOG_ERROR("md_render_mol_update: page_shift %u: pages of at most 1 << 24 atoms", atoms->page_shift);
            return false;
        }
        a.page_table = atoms->page_table;
        a.page_shift = atoms->page_shift;
        a.page_base  = atoms->page_base;
        a.has_pages  = 1u;
    }
    for (int k = 0; k < 12; ++k) if (atoms->to_local[k] != 0.0f) a.has_local = 1u;
    if (a.has_local) {
        for (int k = 0; k < 12; ++k) a.loc[k] = atoms->to_local[k];
    }

    bool ok = true;
    const dyn_layout_t D = dyn_of(topo);
    /* the positions' own cell, as a frame's words: the minimum images of the
       velocities derived, and of the derived points */
    bool cell = false;
    for (int k = 0; k < 9; ++k) cell |= atoms->cell[k] != 0.0f;
    bool cell_words = false;
    if (!fr && (cell || derive)) {
        md_render_mol_frame_t cf;
        memset(&cf, 0, sizeof(cf));
        memcpy(cf.cell, atoms->cell, sizeof(cf.cell));
        uint32_t words[32];
        if (frame_param_words(words, &cf)) {
            ok = md_gpu_upload(s, dynamic + D.cell, words, sizeof(words));
            cell_words = true;
        } else if (derive) {        /* not a cell of a along x and b in the xy plane: plain differences */
            md_render_mol_frame_t none;
            memset(&none, 0, sizeof(none));
            frame_param_words(words, &none);
            ok = md_gpu_upload(s, dynamic + D.cell, words, sizeof(words));
        }
    }
    if (derive) {
        /* the velocities from the copy of the last update (sol_velocity),
           through the old points of a regroup's small atoms */
        a.vel_derive   = 1u;
        a.vel_inv_dt   = 1.0f / atoms->velocity_dt;
        a.vel_instance = (flags & MD_RENDER_MOL_UPDATE_RESET_VELOCITY) ? ~topo->instance : topo->instance;   /* no last copy: at rest */
        a.fpar[0]      = dynamic + D.cell;
        a.has_fvel     = 1u;    /* the derived points' and residues' velocities from their atoms' */
    }
    /* a regroup's old points of the small atoms, for sol_velocity: this update's alone (temp memory, its own
       chunk at this size, given back once the GPU is past it and no later regroup takes it) */
    md_gpu_temp_t src_scope = {0};
    if (ok && derive && regroup && topo->small_atom_count) {
        src_scope   = md_gpu_temp_begin(s);
        a.src_point = md_gpu_temp_alloc(src_scope, MD_GPU_MEM_DEVICE, (size_t)topo->small_atom_count * 4u).gpu;
        a.has_src   = 1u;
        ok = a.src_point != 0;
    }
    /* the radii are the types' table's: a change of them is a copy of it, and md_render reads it at draw time */
    if (ok && radii && atoms->radius_table && topo->type_count) ok = md_gpu_copy(s, topo->type_radius, atoms->radius_table, (size_t)topo->type_count * 4u);
    if (ok && regroup) ok = run_regroup(r, s, &a, topo, hook, user);
    if (ok && derive && topo->point_count) ok = launch(s, r->k_velocity, groups_for(topo->point_count, 64), &a, hook, user, "velocity");
    if (topo->point_count) {
        if (fr) {
            a.frame_count = atoms->frame_count;
            for (uint32_t k = 0; k < 4; ++k) {
                uint32_t sl = atoms->frame_slot[k < atoms->frame_count ? k : 0];
                a.frame[k] = frame_buffer(fr, fr->buffer[sl]);
                a.fpar[k]  = frame_params(fr, sl);
                a.w[k]     = k < atoms->frame_count ? atoms->frame_w[k] : 0.0f;
                a.dw[k]    = k < atoms->frame_count ? atoms->frame_dw[k] : 0.0f;
            }
            a.has_fvel = has_velocity(atoms) ? 1u : 0u;
            const md_gpu_kernel_t k = r->k_fr_gather[atoms->frame_count == 1 ? 0 : atoms->frame_count == 2 ? 1 : 2];
            md_gpu_grid_t g = groups_for(topo->point_count, 64);
            const uint32_t cap = g_fr_groups ? g_fr_groups : FR_GROUPS;
            if (cap < g.x) g.x = cap;
            a.fr_threads = 64u * g.x;
            ok = ok && launch(s, k, g, &a, hook, user, "gather");
        } else {
            ok = ok && launch(s, r->k_gather, groups_for(topo->point_count, 64), &a, hook, user, "gather");
        }
        /* the copy's stamp: of this topology, for the next update's velocities */
        ok = ok && md_gpu_upload(s, dynamic + D.params + 16u * 4u, &topo->instance, 4);
    }
    if (ok && fr && topo->point_count) {
        /* the positions' cell, the reference frame's: what the capsules take
           their nearest images in (md_render_mol_emit) */
        ok = md_gpu_copy(s, dynamic + D.cell, frame_params(fr, atoms->frame_slot[atoms->frame_count == 4 ? 1 : 0]), 32u * 4u);
    }
    if (ok && (topo->derived_count || topo->lod_point_count)) {
        /* the derived points and the residues' from the copy just gathered:
           the members at their images nearest the first's in the reference
           frame's cell (that of the gather's minimum images), or as they are */
        a.der_cell = fr ? 1u + (atoms->frame_count == 4 ? 1u : 0u) : 0u;
        if (fr) for (uint32_t k = 0; k < 4; ++k) a.fpar[k] = frame_params(fr, atoms->frame_slot[k < atoms->frame_count ? k : 0]);
        if (!fr && cell && cell_words) {    /* the positions' own, uploaded above */
            a.fpar[0]  = dynamic + D.cell;
            a.der_cell = 1u;
        }
        if (topo->derived_count)       ok = launch(s, r->k_derive, groups_for(topo->derived_count, 64), &a, hook, user, "derived");
        /* the levels from the third on (a point's run about a thousand atoms and up) summed a group a point first,
           into temp memory, then all packed by blocks of 64 points */
        const uint32_t wide_first = topo->lod_levels > LOD_WIDE_LEVEL ? topo->lod_first[LOD_WIDE_LEVEL] : topo->lod_point_count;
        const uint32_t wide = topo->lod_point_count - wide_first;
        md_gpu_temp_t wide_scope = {0};
        a.lod_wide_first = wide_first;
        if (ok && wide) {
            wide_scope = md_gpu_temp_begin(s);
            a.lod_wide = md_gpu_temp_alloc(wide_scope, MD_GPU_MEM_DEVICE, (size_t)wide * 32u).gpu;
            ok = a.lod_wide != 0 && launch(s, r->k_lod_wide, md_gpu_grid(wide < 65535u ? wide : 65535u, 1, 1), &a, hook, user, "lod wide");
        }
        if (ok && topo->lod_point_count) ok = launch(s, r->k_lod, groups_for(topo->lod_point_count, 64), &a, hook, user, "lod");
        if (wide_scope.stream) md_gpu_temp_end(wide_scope);
    }
    if (ok && topo->backbone_count) {
        /* The backbone's axes, from the copy just gathered; whether each is
           turned against the one before with the last update's decision as
           memory, when that update's stamp is this topology's */
        a.bb_history = (flags & MD_RENDER_MOL_UPDATE_RESET_BACKBONE) ? 0u : topo->instance;
        ok = launch(s, r->k_bb_support, groups_for(topo->backbone_count, 64), &a, hook, user, "backbone axes") &&
             launch(s, r->k_bb_orient, groups_for(topo->backbone_chain_count, 64), &a, hook, user, "backbone sides") &&
             md_gpu_upload(s, dynamic + D.bb_flip + (uint64_t)topo->backbone_count * 4u, &topo->instance, 4);
    }
    if (ok && topo->nucleic_count) {             /* the nucleic band's axes, towards the bases */
        ok = launch(s, r->k_na_axis, groups_for(topo->nucleic_count, 64), &a, hook, user, "nucleic axes");
    }
    /* the double bonds' planes and the partners' sides: the system's, and
       those of the frame's own bonds (their sides in its block); each atom
       at its point (atom_point_of) */
    if (ok && topo->orders.order_count[0]) {
        ok = launch(s, r->k_bond_sides, groups_for(topo->orders.order_count[0], 64), &a, hook, user, "bond sides");
    }
    if (ok && topo->orders.partner_count) {
        ok = launch(s, r->k_bond_partners, groups_for(topo->orders.partner_count, 64), &a, hook, user, "bond partners");
    }
    const md_render_mol_bonds_t* fb = atoms->bonds;
    if (ok && fb && (fb->orders.order_count[0] || fb->orders.partner_count) && !fb->orders.side) {
        MD_LOG_ERROR("md_render_mol: the frame's bonds have orders without room for their sides (md_render_mol_bonds_write)");
        ok = false;
    }
    if (ok && fb && fb->orders.order_count[0]) {
        gpu_mol_args_t af = a;
        af.ord_points = fb->orders.order_atoms;
        af.ord_ref    = fb->orders.order_ref;
        af.ord_side   = fb->orders.side;
        af.ord_count  = fb->orders.order_count[0];
        ok = launch(s, r->k_bond_sides, groups_for(af.ord_count, 64), &af, hook, user, "frame bond sides");
    }
    if (ok && fb && fb->orders.partner_count) {
        gpu_mol_args_t af = a;
        af.prt_points = fb->orders.partner_atoms;
        af.prt_ref    = fb->orders.partner_ref;
        af.prt_side   = fb->orders.side + (md_gpu_addr_t)fb->orders.order_count[0] * 16u;
        af.prt_count  = fb->orders.partner_count;
        ok = launch(s, r->k_bond_partners, groups_for(af.prt_count, 64), &af, hook, user, "frame bond partners");
    }
    if (ok && topo->lipid_tube_count[2]) {       /* the sterols' slabs, after the derived points */
        ok = launch(s, r->k_slab_axes, groups_for(topo->lipid_tube_count[2], 64), &a, hook, user, "slab axes");
    }
    /* the lists of atoms md_render draws, as points (their twins): the
       topology's orders and the frame's own bonds; the points of the regroup
       just made */
    if (ok) ok = orders_points(r, s, &a, &topo->orders, hook, user);
    if (ok && fb) ok = bonds_points(r, s, &a, fb, hook, user);
    if (src_scope.stream) md_gpu_temp_end(src_scope);
    if (ok && content) content[MD_RENDER_CONTENT_GEOMETRY]++;
    return ok;
}

uint64_t md_render_mol_cartoon_size(const md_render_mol_topo_t* topo) {
    return topo ? align256((uint64_t)topo->backbone_count * 16u) : 0;
}

bool md_render_mol_cartoon_profile(md_render_mol_ctx_t r, md_gpu_stream_t s, const md_render_mol_topo_t* topo,
                                   md_gpu_addr_t out, md_gpu_addr_t secondary_structure, const float scale[3],
                                   uint64_t content[MD_RENDER_CONTENT_COUNT]) {
    if (!r || !s || !topo || !out || !scale) {
        MD_LOG_ERROR("md_render_mol_cartoon_profile: missing context, stream, topology, output or scales");
        return false;
    }
    if (!topo->backbone_count) return true;
    gpu_mol_args_t a;
    base_args(&a, topo, 0);
    a.bb_out = out;
    a.bb_ss  = secondary_structure;
    a.has_ss = secondary_structure ? 1u : 0u;
    for (int k = 0; k < 3; ++k) a.bb_scale[k] = scale[k];
    if (!launch(s, r->k_bb_profile, groups_for(topo->backbone_count, 64), &a, NULL, NULL, "backbone profile")) return false;
    if (content) content[MD_RENDER_CONTENT_GEOMETRY]++;
    return true;
}

bool md_render_mol_update(md_render_mol_ctx_t r, md_gpu_stream_t s, const md_render_mol_topo_t* topo,
                          md_gpu_addr_t dynamic, const md_render_mol_atoms_t* atoms,
                          md_render_mol_update_flags_t flags, uint64_t content[MD_RENDER_CONTENT_COUNT]) {
    return update_impl(r, s, topo, dynamic, atoms, flags, content, NULL, NULL);
}

/* Not in the header: for md_render_bench, which declares it. The same work
   with hook(user, pass) after each launch. */
bool md_render_mol_update_hooked(md_render_mol_ctx_t r, md_gpu_stream_t s, const md_render_mol_topo_t* topo,
                                 md_gpu_addr_t dynamic, const md_render_mol_atoms_t* atoms,
                                 md_render_mol_update_flags_t flags, void (*hook)(void* user, const char* pass), void* user) {
    return update_impl(r, s, topo, dynamic, atoms, flags, NULL, hook, user);
}

bool md_render_mol_upload_state(md_gpu_stream_t s, md_gpu_addr_t dst, const md_system_state_t* state,
                                uint64_t content[MD_RENDER_CONTENT_COUNT]) {
    if (!s || !dst || !state) return false;
    _Static_assert(sizeof(md_float3_t) == 12, "packed float3");
    if (state->num_atoms && !md_gpu_upload(s, dst, state->xyz, state->num_atoms * 12u)) return false;
    if (content) content[MD_RENDER_CONTENT_GEOMETRY]++;
    return true;
}

/* ---- Frames ---------------------------------------------------------------------- */

static inline uint16_t quant1(float v, float lo, float inv) {
    float t = (v - lo) * inv + 0.5f;
    if (!(t >= 0.0f)) t = 0.0f;                 /* NaN too */
    if (t > 65535.0f) t = 65535.0f;
    return (uint16_t)t;
}

/* The quantize, in windows of 64 atoms: a window of members four atoms to
   three vectors (each its own pattern of axes: xyzx, yzxy, zxyz), a window
   with gaps member by member, each one vector (x, y, z, and a lane ignored).
   min and max ignore a NaN in their first operand; max(t, 0) takes a NaN to
   0. */
typedef struct quant_ctx_t {
    const float* xyz;
    size_t       step;               /* floats from one position to the next */
    uint32_t     count;              /* positions in xyz                      */
    md_128       mn[3], mx[3];       /* bounds in the patterns of four atoms  */
    md_128       mn1, mx1;           /* and of one                            */
    md_128       L[3], I[3];         /* origin and 1 / scale, patterns of four */
    md_128       L1, I1;             /* and of one                            */
} quant_ctx_t;

/* Atom i as (x, y, z, *): four floats when they are all inside xyz */
static inline md_128 load_one(const quant_ctx_t* c, uint32_t i) {
    const float* p = c->xyz + c->step * i;
    if (c->step >= 4 || i + 1 < c->count) return md_mm_loadu_ps(p);
    return md_mm_set_ps(0.0f, p[2], p[1], p[0]);
}

static inline void bounds_four(quant_ctx_t* c, uint32_t beg, uint32_t end) {      /* step 3, (end - beg) % 4 == 0 */
    md_128 mn0 = c->mn[0], mn1 = c->mn[1], mn2 = c->mn[2], mx0 = c->mx[0], mx1 = c->mx[1], mx2 = c->mx[2];
    for (uint32_t i = beg; i < end; i += 4) {
        const float* p = c->xyz + 3 * (size_t)i;
        md_128 v0 = md_mm_loadu_ps(p), v1 = md_mm_loadu_ps(p + 4), v2 = md_mm_loadu_ps(p + 8);
        mn0 = md_mm_min_ps(v0, mn0); mn1 = md_mm_min_ps(v1, mn1); mn2 = md_mm_min_ps(v2, mn2);
        mx0 = md_mm_max_ps(v0, mx0); mx1 = md_mm_max_ps(v1, mx1); mx2 = md_mm_max_ps(v2, mx2);
    }
    c->mn[0] = mn0; c->mn[1] = mn1; c->mn[2] = mn2; c->mx[0] = mx0; c->mx[1] = mx1; c->mx[2] = mx2;
}

static inline uint16_t* quant_four(const quant_ctx_t* c, uint16_t* q, uint32_t beg, uint32_t end) {
    const md_128 half = md_mm_set1_ps(0.5f), zero = md_mm_set1_ps(0.0f), top = md_mm_set1_ps(65535.0f);
    const md_128 L0 = c->L[0], L1 = c->L[1], L2 = c->L[2], I0 = c->I[0], I1 = c->I[1], I2 = c->I[2];
    for (uint32_t i = beg; i < end; i += 4) {
        const float* p = c->xyz + 3 * (size_t)i;
        md_128 t0 = md_mm_add_ps(md_mm_mul_ps(md_mm_sub_ps(md_mm_loadu_ps(p),     L0), I0), half);
        md_128 t1 = md_mm_add_ps(md_mm_mul_ps(md_mm_sub_ps(md_mm_loadu_ps(p + 4), L1), I1), half);
        md_128 t2 = md_mm_add_ps(md_mm_mul_ps(md_mm_sub_ps(md_mm_loadu_ps(p + 8), L2), I2), half);
        t0 = md_mm_min_ps(md_mm_max_ps(t0, zero), top);
        t1 = md_mm_min_ps(md_mm_max_ps(t1, zero), top);
        t2 = md_mm_min_ps(md_mm_max_ps(t2, zero), top);
        md_128i r0 = md_mm_cvttps_epi32(t0), r1 = md_mm_cvttps_epi32(t1), r2 = md_mm_cvttps_epi32(t2);
        md_mm_storeu_si128((md_128i*)q, simde_mm_packus_epi32(r0, r1));
        md_mm_storel_epi64((md_128i*)(q + 8), simde_mm_packus_epi32(r2, r2));
        q += 12;
    }
    return q;
}

/* One atom's three values; `last`: the frame's last, whose fourth value
   would land past the end */
static inline uint16_t* quant_one(const quant_ctx_t* c, uint16_t* q, uint32_t i, bool last) {
    md_128 t = md_mm_add_ps(md_mm_mul_ps(md_mm_sub_ps(load_one(c, i), c->L1), c->I1), md_mm_set1_ps(0.5f));
    t = md_mm_min_ps(md_mm_max_ps(t, md_mm_set1_ps(0.0f)), md_mm_set1_ps(65535.0f));
    md_128i r = simde_mm_packus_epi32(md_mm_cvttps_epi32(t), md_mm_cvttps_epi32(t));
    if (!last) {
        md_mm_storel_epi64((md_128i*)q, r);      /* four values: the fourth is the next atom's first */
    } else {
        uint16_t v[8];
        md_mm_storeu_si128((md_128i*)v, r);
        q[0] = v[0]; q[1] = v[1]; q[2] = v[2];
    }
    return q + 3;
}

/* The members of window [base, base + 64) below `last` */
static inline uint64_t window_members(md_bitset_t s, uint32_t base, uint32_t last) {
    uint64_t m = md_bitset_word(s, base);
    if (last - base < 64) m &= (1ull << (last - base)) - 1;
    return m;
}

/* Windows read ahead: members with gaps between them are a pattern no
   hardware prefetcher follows. 0: none (md_render_mol_debug_prefetch, for
   md_render_bench's sweep; not in the header). 16 from the sweep of a
   scattered tenth of 10M atoms: the M4 Pro 10.75 ms without, 4.22 at 16
   (its best); an i7-6700K 15.39 without, flat at 9.7-10.1 from 4 on. A block
   of molecules costs the same at any distance on both. */
static uint32_t g_windows_ahead = 16u;

void md_render_mol_debug_prefetch(uint32_t windows_ahead) { g_windows_ahead = windows_ahead; }

/* The lines that hold members of the window ahead, each once: a prefetch
   per line of the window would fill the slots for misses in flight with
   lines no member is on (on the M4, a scattered tenth: 12 ms that way, 4.2
   this, 10.8 without). A window of members is a stream, the hardware's to
   follow: none. */
static inline void prefetch_window(const quant_ctx_t* c, md_bitset_t s, uint32_t base, uint32_t last) {
    if (!g_windows_ahead) return;
    const uint32_t ahead = base + g_windows_ahead * 64u;
    if (ahead >= last) return;
    uint64_t m = window_members(s, ahead, last);
    if (m == ~0ull) return;
    uintptr_t prev = 0;
    for (; m; m &= m - 1) {
        const uint32_t i = ahead + (uint32_t)md_ctz64(m);
        const uintptr_t a = (uintptr_t)(c->xyz + c->step * i), b = a + 11;     /* the atom's first and last byte */
        if ((a >> 6) != prev) md_prefetch((const void*)a);
        if ((b >> 6) != (a >> 6)) md_prefetch((const void*)b);
        prev = b >> 6;
    }
}

void md_render_mol_frame_quantize(md_render_mol_frame_t* out, uint16_t* q, const float* xyz, uint32_t stride,
                                  uint32_t count, const float cell[9], const md_bitset_t* resident) {
    if (!out) return;
    memset(out, 0, sizeof(*out));
    out->q = q;
    if (cell) memcpy(out->cell, cell, sizeof(out->cell));
    if (!q || (count && !xyz)) return;
    md_bitset_t set = resident ? *resident : md_bitset_range(0, count);
    const uint32_t last = set.end < count ? set.end : count;
    if (set.beg >= last) set = md_bitset_empty_set();
    quant_ctx_t c;
    memset(&c, 0, sizeof(c));
    c.xyz   = xyz;
    c.step  = (stride ? stride : 12u) / sizeof(float);
    c.count = count;
    const bool four = c.step == 3;                  /* packed float3: four atoms to three vectors */
    for (int k = 0; k < 3; ++k) { c.mn[k] = md_mm_set1_ps(FLT_MAX); c.mx[k] = md_mm_set1_ps(-FLT_MAX); }
    c.mn1 = md_mm_set1_ps(FLT_MAX); c.mx1 = md_mm_set1_ps(-FLT_MAX);

    /* the bounds, and the members */
    uint64_t members = 0;
    if (md_bitset_is_run(set)) {
        uint32_t i = set.beg, e = last;
        if (four) { bounds_four(&c, i, i + (e - i) / 4 * 4); i += (e - i) / 4 * 4; }
        for (; i < e; ++i) { md_128 v = load_one(&c, i); c.mn1 = md_mm_min_ps(v, c.mn1); c.mx1 = md_mm_max_ps(v, c.mx1); }
        members = e - set.beg;
    } else if (!md_bitset_empty(set)) {
        for (uint32_t base = set.beg & ~63u; base < last; base += 64) {
            prefetch_window(&c, set, base, last);
            uint64_t m = window_members(set, base, last);
            members += (uint64_t)md_popcnt64(m);
            /* the window's runs of members: four atoms at a time within one */
            while (m) {
                const uint32_t b = (uint32_t)md_ctz64(m);
                const uint64_t gap = ~(m >> b);
                const uint32_t len = gap ? (uint32_t)md_ctz64(gap) : 64 - b;
                uint32_t i = base + b, e = i + len;
                if (four && len >= 4) { bounds_four(&c, i, i + len / 4 * 4); i += len / 4 * 4; }
                md_128 mn = c.mn1, mx = c.mx1;
                for (; i < e; ++i) { md_128 v = load_one(&c, i); mn = md_mm_min_ps(v, mn); mx = md_mm_max_ps(v, mx); }
                c.mn1 = mn; c.mx1 = mx;
                m = b + len >= 64 ? 0 : m & (~0ull << (b + len));
            }
        }
    }
    float lo[3] = { FLT_MAX, FLT_MAX, FLT_MAX }, hi[3] = { -FLT_MAX, -FLT_MAX, -FLT_MAX };
    {
        float a[4][4], b[4][4];
        for (int k = 0; k < 3; ++k) { md_mm_storeu_ps(a[k], c.mn[k]); md_mm_storeu_ps(b[k], c.mx[k]); }
        md_mm_storeu_ps(a[3], c.mn1); md_mm_storeu_ps(b[3], c.mx1);
        for (int k = 0; k < 3; ++k) for (int l = 0; l < 4; ++l) {
            const int d = (4 * k + l) % 3;
            if (a[k][l] < lo[d]) lo[d] = a[k][l];
            if (b[k][l] > hi[d]) hi[d] = b[k][l];
        }
        for (int d = 0; d < 3; ++d) {
            if (a[3][d] < lo[d]) lo[d] = a[3][d];
            if (b[3][d] > hi[d]) hi[d] = b[3][d];
        }
    }
    float inv[3];
    for (int d = 0; d < 3; ++d) {
        if (!(lo[d] <= hi[d])) lo[d] = hi[d] = 0.0f;
        out->origin[d] = lo[d];
        out->scale[d]  = (hi[d] - lo[d]) / 65535.0f;
        inv[d] = out->scale[d] > 0.0f ? 65535.0f / (hi[d] - lo[d]) : 0.0f;
    }
    for (int k = 0; k < 3; ++k) {
        c.L[k] = md_mm_set_ps(lo[(4 * k + 3) % 3], lo[(4 * k + 2) % 3], lo[(4 * k + 1) % 3], lo[(4 * k) % 3]);
        c.I[k] = md_mm_set_ps(inv[(4 * k + 3) % 3], inv[(4 * k + 2) % 3], inv[(4 * k + 1) % 3], inv[(4 * k) % 3]);
    }
    c.L1 = md_mm_set_ps(0.0f, lo[2], lo[1], lo[0]);
    c.I1 = md_mm_set_ps(0.0f, inv[2], inv[1], inv[0]);

    /* the values, in order */
    uint64_t k = 0;                                  /* members written */
    if (md_bitset_is_run(set)) {
        uint32_t i = set.beg, e = last;
        if (four) { q = quant_four(&c, q, i, i + (e - i) / 4 * 4); i += (e - i) / 4 * 4; }
        for (; i < e; ++i) q = quant_one(&c, q, i, i + 1 == e);
    } else if (!md_bitset_empty(set)) {
        for (uint32_t base = set.beg & ~63u; base < last; base += 64) {
            prefetch_window(&c, set, base, last);
            uint64_t m = window_members(set, base, last);
            while (m) {
                const uint32_t b = (uint32_t)md_ctz64(m);
                const uint64_t gap = ~(m >> b);
                const uint32_t len = gap ? (uint32_t)md_ctz64(gap) : 64 - b;
                uint32_t i = base + b, e = i + len;
                if (four && len >= 4) { q = quant_four(&c, q, i, i + len / 4 * 4); k += len / 4 * 4; i += len / 4 * 4; }
                for (; i < e; ++i, ++k) q = quant_one(&c, q, i, k + 1 == members);
                m = b + len >= 64 ? 0 : m & (~0ull << (b + len));
            }
        }
    }
}

uint64_t md_render_mol_frame_size(const md_render_mol_topo_t* topo) {
    return topo ? frame_bytes(topo->point_count) : 0;
}

void md_render_mol_frame_cell(float out[9], const md_unitcell_t* cell) {
    if (!out) return;
    memset(out, 0, 9 * sizeof(float));
    if (!cell) return;
    float A[3][3];
    md_unitcell_A_extract_float(A, cell);
    const md_unitcell_flags_t pbc[3] = { MD_UNITCELL_PBC_X, MD_UNITCELL_PBC_Y, MD_UNITCELL_PBC_Z };
    for (int c = 0; c < 3; ++c) {
        if (!(cell->flags & pbc[c])) continue;
        for (int k = 0; k < 3; ++k) out[3 * c + k] = A[c][k];
    }
}

/* A frame's 32 words on the GPU: origin, scale, the cell (ax, bx, by, cx, cy,
   cz) and the reciprocals of its diagonal, zero for an axis that is not
   periodic. False for a cell not in that form (a along x, b in the xy plane,
   as md_unitcell_t and every trajectory format has it). */
static bool frame_param_words(uint32_t out[32], const md_render_mol_frame_t* f) {
    float o[32];
    memset(o, 0, sizeof(o));
    for (int d = 0; d < 3; ++d) { o[0 + d] = f->origin[d]; o[3 + d] = f->scale[d]; }
    const float* A = f->cell;       /* columns a, b, c */
    if (A[1] != 0.0f || A[2] != 0.0f || A[5] != 0.0f) return false;
    o[6]  = A[0];                   /* ax */
    o[7]  = A[3]; o[8]  = A[4];     /* bx, by */
    o[9]  = A[6]; o[10] = A[7]; o[11] = A[8];   /* cx, cy, cz */
    o[12] = A[0] > 0.0f ? 1.0f / A[0] : 0.0f;
    o[13] = A[4] > 0.0f ? 1.0f / A[4] : 0.0f;
    o[14] = A[8] > 0.0f ? 1.0f / A[8] : 0.0f;
    memcpy(out, o, sizeof(o));
    return true;
}

uint64_t md_render_mol_frames_size(const md_render_mol_topo_t* topo, uint32_t slots) {
    if (!topo || slots < 1 || slots > MD_RENDER_MOL_FRAME_SLOTS) return 0;
    return frames_layout(topo->point_count, slots).size;
}

bool md_render_mol_frames_init(md_render_mol_frames_t* out, const md_render_mol_topo_t* topo, md_gpu_addr_t base, uint32_t slots) {
    if (!out || !topo || !base || slots < 1 || slots > MD_RENDER_MOL_FRAME_SLOTS) {
        MD_LOG_ERROR("md_render_mol_frames_init: missing block or topology, or slots not in [1, %d]", MD_RENDER_MOL_FRAME_SLOTS);
        return false;
    }
    memset(out, 0, sizeof(*out));
    out->base             = base;
    out->size             = md_render_mol_frames_size(topo, slots);
    out->topology_base    = topo->base;
    out->topology_version = topo->topology_version;
    out->topology_instance= topo->instance;
    out->slots            = slots;
    out->point_count      = topo->point_count;
    for (uint32_t b = 0; b < slots; ++b) out->buffer[b] = b;
    return true;
}

static bool frame_upload_impl(md_render_mol_ctx_t r, md_gpu_stream_t s, const md_render_mol_topo_t* topo, md_gpu_addr_t dynamic,
                              md_render_mol_frames_t* fr, uint32_t slot, const md_render_mol_frame_t* f,
                              md_render_mol_update_flags_t flags, pass_hook_t hook, void* user) {
    if (!r || !s || !topo || !topo->base || !fr || !f || (topo->point_count && !f->q && !f->q_gpu)) {
        MD_LOG_ERROR("md_render_mol_frame_upload: missing context, stream, topology, frames or frame data");
        return false;
    }
    if (!frames_match(fr, topo) || slot >= fr->slots) {
        MD_LOG_ERROR("md_render_mol_frame_upload: frames not of this topology, or slot %u not in [0, %u)", slot, fr->slots);
        return false;
    }
    if (f->q_gpu & 3u) {
        MD_LOG_ERROR("md_render_mol_frame_upload: q_gpu must be 4-byte aligned");
        return false;
    }
    const bool regroup = (flags & MD_RENDER_MOL_UPDATE_REGROUP) && topo->grid_cells;
    if (regroup && !dynamic) {
        MD_LOG_ERROR("md_render_mol_frame_upload: a regroup needs the per-frame block (its scratch)");
        return false;
    }
    const uint32_t n = topo->point_count;
    uint32_t par[32];
    if (!frame_param_words(par, f)) {
        MD_LOG_ERROR("md_render_mol_frame_upload: the cell must have a along x and b in the xy plane (as md_unitcell_t)");
        return false;
    }
    bool ok = md_gpu_upload(s, frame_params(fr, slot), par, sizeof(par));
    bool periodic = false;
    for (int k = 0; k < 9; ++k) periodic |= f->cell[k] != 0.0f;
    if (periodic) fr->periodic |= 1u << slot;
    else          fr->periodic &= ~(1u << slot);
    if (!ok || !n) {
        if (ok) fr->valid |= 1u << slot;
        return ok;
    }

    /* The frame where the GPU reads it: the caller's, or a copy of the host's,
       freed in stream order once the reorder has read it */
    md_gpu_addr_t src = f->q_gpu, tmp = 0;
    if (!src) {
        const size_t bytes = (size_t)n * 6u, head = bytes & ~(size_t)3u;
        tmp = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, frame_bytes(n)).gpu;
        if (!tmp) return false;
        ok = md_gpu_upload(s, tmp, f->q, head);
        if (ok && head < bytes) {                  /* an odd count: the last value in a word of its own */
            uint32_t last = f->q[3 * (size_t)n - 1];
            ok = md_gpu_upload(s, tmp + head, &last, 4);
        }
        src = tmp;
    }

    gpu_mol_args_t a;
    base_args(&a, topo, dynamic);
    uint32_t free_buf = fr->buffer[slot];          /* its frame is replaced: free */
    if (ok && regroup) {
        const uint32_t others = fr->valid & ~(1u << slot);
        a.quantized = 1;
        a.qsrc      = src;
        a.qpar      = frame_params(fr, slot);
        /* the old points of the small atoms, for the other slots' permutes: this upload's alone (temp memory) */
        md_gpu_temp_t src_scope = {0};
        if (others && topo->small_atom_count) {
            src_scope   = md_gpu_temp_begin(s);
            a.src_point = md_gpu_temp_alloc(src_scope, MD_GPU_MEM_DEVICE, (size_t)topo->small_atom_count * 4u).gpu;
            a.has_src   = 1u;
            ok = a.src_point != 0;
        }
        ok = ok && run_regroup(r, s, &a, topo, hook, user);
        a.quantized = 0;
        for (uint32_t j = 0; ok && j < fr->slots; ++j) {
            if (!(others & (1u << j))) continue;
            a.qsrc = frame_buffer(fr, fr->buffer[j]);
            a.qdst = frame_buffer(fr, free_buf);
            ok = launch(s, r->k_fr_permute, groups_for((n + 1) / 2, 64), &a, hook, user, "permute");
            uint32_t t = fr->buffer[j]; fr->buffer[j] = free_buf; free_buf = t;
        }
        if (src_scope.stream) md_gpu_temp_end(src_scope);
    }
    a.qsrc = src;
    a.qdst = frame_buffer(fr, free_buf);
    ok = ok && launch(s, r->k_fr_reorder, groups_for((n + 1) / 2, 64), &a, hook, user, "reorder");
    fr->buffer[slot] = free_buf;
    if (tmp) md_gpu_free(s, tmp);
    if (ok) fr->valid |= 1u << slot;
    else    fr->valid = 0;                         /* the slots' contents are unknown */
    return ok;
}

bool md_render_mol_frame_upload(md_render_mol_ctx_t r, md_gpu_stream_t s, const md_render_mol_topo_t* topo, md_gpu_addr_t dynamic,
                                md_render_mol_frames_t* fr, uint32_t slot, const md_render_mol_frame_t* f,
                                md_render_mol_update_flags_t flags) {
    return frame_upload_impl(r, s, topo, dynamic, fr, slot, f, flags, NULL, NULL);
}

/* For md_render_bench: the compiled kernels, by index, with what the driver
   reports of each (registers, ...). False past the last. Not in the header. */
bool md_render_mol_debug_kernel_info(md_render_mol_ctx_t r, uint32_t i, const char** name, md_gpu_kernel_info_t* info) {
    if (!r) return false;
    const struct { const char* n; md_gpu_kernel_t k; } ks[] = {
        { "sol_count", r->k_count }, { "sol_write", r->k_write }, { "sol_gather", r->k_gather }, { "sol_velocity", r->k_velocity }, { "points_of", r->k_points_of },
        { "fr_gather1", r->k_fr_gather[0] }, { "fr_gather2", r->k_fr_gather[1] }, { "fr_gather4", r->k_fr_gather[2] },
        { "fr_reorder", r->k_fr_reorder }, { "fr_permute", r->k_fr_permute },
        { "bb_support", r->k_bb_support }, { "bb_orient", r->k_bb_orient }, { "bb_profile", r->k_bb_profile },
        { "na_axis", r->k_na_axis }, { "derive", r->k_derive }, { "bond_sides", r->k_bond_sides }, { "bond_partners", r->k_bond_partners }, { "slab_axes", r->k_slab_axes },
    };
    if (i >= sizeof(ks) / sizeof(ks[0])) return false;
    if (name) *name = ks[i].n;
    return info ? md_gpu_kernel_info(ks[i].k, info) : true;
}

/* Not in the header: for md_render_bench, as md_render_mol_update_hooked */
bool md_render_mol_frame_upload_hooked(md_render_mol_ctx_t r, md_gpu_stream_t s, const md_render_mol_topo_t* topo, md_gpu_addr_t dynamic,
                                       md_render_mol_frames_t* fr, uint32_t slot, const md_render_mol_frame_t* f,
                                       md_render_mol_update_flags_t flags, void (*hook)(void* user, const char* pass), void* user) {
    return frame_upload_impl(r, s, topo, dynamic, fr, slot, f, flags, hook, user);
}

void md_render_mol_frame_weights(float w[4], float dw[4], uint32_t frame_count, float t, float dt, float tension) {
    if (!w || !dw) return;
    memset(w, 0, 4 * sizeof(float));
    memset(dw, 0, 4 * sizeof(float));
    t = t < 0.0f ? 0.0f : t > 1.0f ? 1.0f : t;
    const float id = dt > 0.0f ? 1.0f / dt : 0.0f;
    if (frame_count == 2) {
        w[0] = 1.0f - t; w[1] = t;
        dw[0] = -id; dw[1] = id;
    } else if (frame_count == 4) {
        /* Hermite: p = h00 p1 + h10 m1 + h01 p2 + h11 m2, m1 = s (p2 - p0), m2 = s (p3 - p1) */
        const float s = tension, t2 = t * t, t3 = t2 * t;
        const float h00 =  2.0f * t3 - 3.0f * t2 + 1.0f, h10 = t3 - 2.0f * t2 + t;
        const float h01 = -2.0f * t3 + 3.0f * t2,        h11 = t3 - t2;
        const float d00 =  6.0f * t2 - 6.0f * t,         d10 = 3.0f * t2 - 4.0f * t + 1.0f;
        const float d01 = -6.0f * t2 + 6.0f * t,         d11 = 3.0f * t2 - 2.0f * t;
        w[0] = -s * h10;  w[1] = h00 - s * h11;  w[2] = h01 + s * h10;  w[3] = s * h11;
        dw[0] = -s * d10 * id; dw[1] = (d00 - s * d11) * id; dw[2] = (d01 + s * d10) * id; dw[3] = s * d11 * id;
    } else {
        w[0] = 1.0f;
    }
}

void md_render_mol_read_points(const md_render_mol_topo_t* topo, const void* block, uint32_t first, uint32_t count, float* out, float* err) {
    const dyn_layout_t D = dyn_of(topo);
    const uint8_t* b = (const uint8_t*)block;
    if (!topo->packed_points) {
        memcpy(out, b + D.points + (uint64_t)first * 16u, (size_t)count * 16u);
        if (err) memset(err, 0, (size_t)count * 4u);
        return;
    }
    const uint32_t* words = (const uint32_t*)(b + D.pk_words);
    const uint32_t* w     = (const uint32_t*)(b + D.pk_w);
    const float*    box   = (const float*)(b + D.pk_box);
    const uint32_t  s0 = topo->point_count, s1 = topo->point_count + topo->derived_count;
    const uint32_t  nb0 = (s0 + 63u) / 64u, nb1 = (s1 - s0 + 63u) / 64u;
    for (uint32_t i = 0; i < count; ++i) {
        const uint32_t p = first + i;
        const uint32_t blk = p < s0 ? p / 64u : (p < s1 ? nb0 + (p - s0) / 64u : nb0 + nb1 + (p - s1) / 64u);
        const float* bx = box + 4 * (size_t)blk;
        const uint32_t q = words[p];
        out[4 * (size_t)i + 0] = bx[0] + (float)(q & 1023u) * bx[3];                /* (the GPU's may differ in the last bit) */
        out[4 * (size_t)i + 1] = bx[1] + (float)((q >> 10) & 1023u) * bx[3];
        out[4 * (size_t)i + 2] = bx[2] + (float)((q >> 20) & 1023u) * bx[3];
        if (p >= s1) memcpy(&out[4 * (size_t)i + 3], &w[p - s1], 4);
        else out[4 * (size_t)i + 3] = 0.0f;                                          /* (the topology's: its type, or its template's radius) */
        if (err) err[i] = 0.8661f * bx[3] + 1.0e-6f * (fabsf(bx[0]) + fabsf(bx[1]) + fabsf(bx[2]) + 1024.0f * bx[3]);   /* half a step an axis, and the floats' rounding */
    }
}

static float half_to_float(uint32_t h) {
    const uint32_t s = (h >> 15) & 1u, e = (h >> 10) & 31u, m = h & 1023u;
    float v = e == 0 ? ldexpf((float)m, -24) : e == 31 ? (m ? NAN : INFINITY) : ldexpf((float)(m | 1024u), (int)e - 25);
    return s ? -v : v;
}

void md_render_mol_read_velocities(const md_render_mol_topo_t* topo, const void* block, uint32_t first, uint32_t count, float* out, float* err) {
    const dyn_layout_t D = dyn_of(topo);
    const uint8_t* b = (const uint8_t*)block;
    if (!topo->packed_points) {
        const uint32_t* h = (const uint32_t*)(b + D.velocity);
        for (uint32_t i = 0; i < count; ++i) {
            const uint32_t w0 = h[2 * (size_t)(first + i)], w1 = h[2 * (size_t)(first + i) + 1];
            out[3 * (size_t)i + 0] = half_to_float(w0 & 0xFFFFu);
            out[3 * (size_t)i + 1] = half_to_float(w0 >> 16);
            out[3 * (size_t)i + 2] = half_to_float(w1 & 0xFFFFu);
            if (err) err[i] = 0.0f;
        }
        return;
    }
    const uint32_t* words = (const uint32_t*)(b + D.velocity);
    const float*    box   = (const float*)(b + D.pk_vbox);
    const uint32_t  s0 = topo->point_count, s1 = topo->point_count + topo->derived_count;
    const uint32_t  nb0 = (s0 + 63u) / 64u, nb1 = (s1 - s0 + 63u) / 64u;
    for (uint32_t i = 0; i < count; ++i) {
        const uint32_t p = first + i;
        const uint32_t blk = p < s0 ? p / 64u : (p < s1 ? nb0 + (p - s0) / 64u : nb0 + nb1 + (p - s1) / 64u);
        const float* bx = box + 4 * (size_t)blk;
        const uint32_t q = words[p];
        out[3 * (size_t)i + 0] = bx[0] + (float)(q & 1023u) * bx[3];
        out[3 * (size_t)i + 1] = bx[1] + (float)((q >> 10) & 1023u) * bx[3];
        out[3 * (size_t)i + 2] = bx[2] + (float)((q >> 20) & 1023u) * bx[3];
        if (err) err[i] = 0.8661f * bx[3] + 1.0e-6f * (fabsf(bx[0]) + fabsf(bx[1]) + fabsf(bx[2]) + 1024.0f * bx[3]);
    }
}

/* ---- Emit ------------------------------------------------------------------------ */

/* The copy in the per-frame block: points in cluster order, each its atom's
   attributes through atom_order */
static md_render_points_t atom_points(const md_render_mol_topo_t* topo, md_gpu_addr_t dynamic, const md_render_mol_atoms_t* atoms, const md_render_mol_rep_t* rep) {
    const dyn_layout_t D = dyn_of(topo);
    md_render_points_t p;
    memset(&p, 0, sizeof(p));
    p.count           = topo->point_count + topo->derived_count + topo->lod_point_count;
    p.position        = dynamic + D.points;
    p.stride          = 16;
    p.radius          = dynamic + D.points + 12;
    p.radius_stride   = 16;
    if (topo->packed_points) {                 /* the words in place of the positions (moved alike); the radii the topology's */
        p.position        = dynamic + D.pk_words;
        p.stride          = 4;
        p.radius          = atoms->radius ? atoms->radius : topo->atom_type;   /* the caller's per atom, or the static points' types */
        p.radius_stride   = atoms->radius ? 4 : 2;
        p.radius_by_attr  = atoms->radius ? 1 : 0;
        p.packed.words    = dynamic + D.pk_words;
        p.packed.box      = dynamic + D.pk_box;
        p.packed.split[0] = topo->point_count;
        p.packed.split[1] = topo->point_count + topo->derived_count;
    }
    if (!atoms->radius) {                      /* w: the type, the radius from the types' table */
        p.radius_table       = topo->type_radius;
        p.radius_table_count = topo->type_count;
    }
    p.velocity        = has_velocity(atoms) ? dynamic + D.velocity : 0;
    p.velocity_stride = topo->packed_points ? 4 : 8;
    if (topo->packed_points && p.velocity) p.packed.vel_box = dynamic + D.pk_vbox;
    p.attr_count      = topo->atom_count;
    p.attr_index      = topo->atom_order;
    p.color           = rep->atom_color;
    p.palette_index   = rep->atom_palette_index;
    p.visible[0]      = rep->visible;
    p.visible[1]      = atoms->visible;
    p.marks           = atoms->marks;
    p.runs[0]         = md_render_mol_point_runs(topo);   /* the small molecules' points: their kinds' atoms and types */
    if (atoms->radius) p.runs[0].types = 0;               /* the caller's radii are in w */
    p.runs[1]         = md_render_mol_derived_runs(topo); /* the derived points' atoms */
    return p;
}

/* The points from `first` on: a batch over the tail of the copy (its
   positions, radii, velocities and attributes' indices moved; its elements
   counted from there) */
static void move_points(md_render_points_t* p, uint32_t first) {
    p->count     -= first;
    p->position  += (md_gpu_addr_t)first * p->stride;
    if (!p->radius_by_attr) p->radius += (md_gpu_addr_t)first * p->radius_stride;
    if (p->velocity) p->velocity += (md_gpu_addr_t)first * p->velocity_stride;
    p->attr_index += (md_gpu_addr_t)first * 4u;
    if (p->point_color) p->point_color += (md_gpu_addr_t)first * 4u;
    if (p->packed.words) { p->packed.words += (md_gpu_addr_t)first * 4u; p->packed.base += first; }
    for (int k = 0; k < 2; ++k) {
        md_render_point_runs_t* r = &p->runs[k];     /* whole, or none: a batch starts before them or past them */
        if (r->count && first > r->first) {
            MD_ASSERT(first >= r->first + r->points);
            p->attr_index -= (md_gpu_addr_t)r->points * 4u;      /* attr_index holds no entries for them */
            memset(r, 0, sizeof(*r));
        } else if (r->count) {
            r->first -= first;
        }
    }
    if (!p->runs[0].count && p->runs[1].count) {
        p->runs[0] = p->runs[1]; memset(&p->runs[1], 0, sizeof(p->runs[1]));
    }
}

static void put(md_render_batch_t* out, uint32_t cap, uint32_t* n, const md_render_batch_t* b) {
    if (*n < cap) out[*n] = *b;
    (*n)++;
}

/* The topology's level of detail (its spheres, coarser level by level), each level thinning in across its band, the
   first `lod`, each next the one before's times LOD_STEP: spacefill's, and the cartoon's far away. `fade` the representation's
   (its `out` on the spheres that stand in for no coarser ones) */
static void put_lod_levels(md_render_batch_t* out, uint32_t cap, uint32_t* n, const md_render_batch_t* base, const md_render_mol_topo_t* topo,
                           const md_render_mol_rep_t* rep, md_gpu_addr_t dynamic, const float lod[2], const float* lod_far,
                           float sphere_scale, float splat, const md_render_fade_t* fade) {
    float band[2] = { lod[0], lod[1] };
    for (uint32_t j = 0; j < topo->lod_levels; ++j) {
        /* level j: its band the one before's times LOD_STEP; first its points that the next level's stand in for,
           keyed by them, thinning out across the next band (each by its own across this one), then the rest,
           the representation's `out` on them */
        const uint32_t keyed = topo->lod_keyed[j], kc = topo->lod_keyed_clusters[j];
        /* the next level's band: lod_far after the first, if given */
        const bool  far  = j == 0 && lod_far && lod_far[0] > 0.0f;
        const float next[2] = { far ? lod_far[0] : LOD_STEP * band[0], far ? lod_far[1] : LOD_STEP * band[1] };
        md_render_batch_t bl = *base;
        bl.kind  = MD_RENDER_SPHERES;
        bl.id    = topo->lod_residue + (md_gpu_addr_t)topo->lod_first[j] * 4u;
        if (topo->packed_points) {             /* its radii apart, after the others' places */
            bl.points.radius         = dynamic + dyn_of(topo).pk_w - (md_gpu_addr_t)(topo->point_count + topo->derived_count) * 4u;
            bl.points.radius_stride  = 4;
            bl.points.radius_by_attr = 0;
        }
        move_points(&bl.points, topo->point_count + topo->derived_count + topo->lod_first[j]);
        if (rep->lod_color && rep->color.mode == MD_RENDER_COLOR_POINTS)   /* their atoms' mean (md_render_mol_lod_colors) */
            bl.points.point_color = rep->lod_color + (md_gpu_addr_t)topo->lod_first[j] * 4u;
        bl.points.radius_table       = 0;      /* w: the sphere's radius */
        bl.points.radius_table_count = 0;
        bl.cluster_offset = topo->lod_cluster_offset[j];
        bl.style.spheres.radius_scale = sphere_scale;
        bl.style.spheres.splat        = splat;
        bl.fade = *fade;
        bl.fade.mode = MD_RENDER_FADE_THIN;
        memcpy(bl.fade.in, band, sizeof(bl.fade.in));
        if (keyed) {
            md_render_batch_t bk = bl;
            bk.key   = (rep->key << 8) | (MD_RENDER_MOL_PART_LOD + 2u * j);
            bk.count = keyed;
            bk.cluster_count = kc;
            bk.fade.out[0] = next[0];
            bk.fade.out[1] = next[1];
            bk.fade.key = topo->lod_key[j + 1];
            put(out, cap, n, &bk);
        }
        if (topo->lod_count[j] > keyed) {
            md_render_batch_t br = bl;
            br.key   = (rep->key << 8) | (MD_RENDER_MOL_PART_LOD + 2u * j + 1u);
            br.count = topo->lod_count[j] - keyed;
            br.id   += (md_gpu_addr_t)keyed * 4u;
            move_points(&br.points, keyed);
            br.cluster_offset += (md_gpu_addr_t)kc * 4u;
            br.cluster_count   = topo->lod_cluster_count[j] - kc;
            put(out, cap, n, &br);
        }
        band[0] = next[0];
        band[1] = next[1];
    }
}

/* md_gl's chain gaps: the radius relative to the coil (the cartoon's) or to
   the sticks (the links'), dashes and gaps relative to the radius */
#define CHAIN_GAP_RADIUS_TRACE 0.7f
#define CHAIN_GAP_RADIUS_LINK  0.5f
#define CHAIN_GAP_DASH         4.0f
#define CHAIN_GAP_GAP          4.0f

/* The gaps of kind k (0: the cartoon's, 1: the links') */
static void put_gaps(md_render_batch_t* out, uint32_t cap, uint32_t* n, const md_render_batch_t* base, const md_render_mol_topo_t* topo,
                     const md_render_mol_rep_t* rep, uint32_t k, float radius, md_render_sphere_style_t ends) {
    if (!rep->chain_gaps || !topo->gap_count[k] || !(radius > 0.0f)) return;
    const uint32_t first = k ? topo->gap_count[0] : 0u;
    md_render_batch_t b = *base;
    b.key   = (rep->key << 8) | MD_RENDER_MOL_PART_GAPS;
    b.kind  = MD_RENDER_CAPSULES;
    b.count = topo->gap_count[k];
    b.index = topo->gap_points  + (md_gpu_addr_t)first * 8u;
    b.id    = topo->gap_residue + (md_gpu_addr_t)first * 4u;
    b.style.capsules.radius      = radius;
    b.style.capsules.dash_length = CHAIN_GAP_DASH * radius;
    b.style.capsules.gap_length  = CHAIN_GAP_GAP * radius;
    b.style.capsules.dash_ends   = ends;
    if (k == 0) b.color.sharpness = 0.0f;       /* the cartoon's: blended from end to end */
    put(out, cap, n, &b);
}

/* The kinds' styles: each finite and >= 0 */
static bool bond_styles_valid(const md_render_mol_bond_style_t* style) {
    for (uint32_t c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) {
        const md_render_mol_bond_style_t* st = &style[c];
        if (!(st->radius >= 0.0f && st->dash >= 0.0f && st->gap >= 0.0f && st->radius < FLT_MAX && st->dash < FLT_MAX && st->gap < FLT_MAX)) {
            MD_LOG_ERROR("md_render_mol: bond_style[%u] is {radius %g, dash %g, gap %g}: each finite and >= 0", c, st->radius, st->dash, st->gap);
            return false;
        }
    }
    return true;
}

/* A stick of bond kind c in its style: radius times its kind's, dashed
   between the spheres dash_ends, the kind's colour */
static md_render_batch_t kind_batch(const md_render_batch_t* base, const md_render_mol_bond_style_t* st, float radius,
                                    md_render_sphere_style_t dash_ends) {
    md_render_batch_t b = *base;
    b.kind = MD_RENDER_CAPSULES;
    b.style.capsules.radius = radius * st->radius;
    if (st->dash > 0.0f) {
        b.style.capsules.dash_length = radius * st->dash;
        b.style.capsules.gap_length  = radius * st->gap;
        b.style.capsules.dash_ends   = dash_ends;
    }
    if (st->color) {
        b.color.mode    = MD_RENDER_COLOR_UNIFORM;
        b.color.uniform = st->color;
    }
    return b;
}

/* Pairs of atoms (the caller's of PAIRS, a frame's own bonds) of the kinds
   in `kinds`, those of kind k at offset[k] .. offset[k + 1]: sticks of
   `radius` times their kind's style, as the representation's bonds. Their
   index holds points. */
static void put_pairs(md_render_batch_t* out, uint32_t cap, uint32_t* n, const md_render_batch_t* base, uint64_t key,
                      md_gpu_addr_t pairs, md_gpu_addr_t pair_id, const uint32_t* offset, const md_render_mol_bond_style_t* style,
                      uint32_t kinds, float radius, md_render_sphere_style_t dash_ends) {
    for (uint32_t c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) {
        const uint32_t beg = offset[c], end = offset[c + 1];
        if (!(kinds & (1u << c)) || style[c].radius == 0.0f || end <= beg) continue;
        md_render_batch_t b = kind_batch(base, &style[c], radius, dash_ends);
        b.key       = (key << 8) | (MD_RENDER_MOL_PART_PAIRS + c);
        b.count     = end - beg;
        b.index     = pairs + (md_gpu_addr_t)beg * 8u;
        b.id        = pair_id ? pair_id + (md_gpu_addr_t)beg * 4u : 0;
        put(out, cap, n, &b);
    }
}

/* A set of bond orders (md_render_mol_orders_t) as md_gl draws them, its
   points the update's twins of its atoms; its parts the system's (part
   MD_RENDER_MOL_PART_DOUBLE) or a frame's (FRAME_ORDERS); the sides at
   dbl_side and prt_side; the bonds and rings shown by bond_visible and
   ring_visible. stick: a covalent stick (its points, style, colour). */
static void put_orders(md_render_batch_t* out, uint32_t cap, uint32_t* n, const md_render_batch_t* stick, const md_render_batch_t* base,
                       const md_render_mol_orders_t* o, md_gpu_addr_t dbl_side, md_gpu_addr_t prt_side, uint64_t key,
                       uint32_t part, md_gpu_addr_t bond_visible, md_gpu_addr_t ring_visible, const md_render_mol_bond_style_t* cov,
                       float stick_radius, float spread) {
    const uint32_t P = part - MD_RENDER_MOL_PART_DOUBLE;     /* the parts' offset from the system's */
    /* md_gl's: the thinner sticks within spread times the stick, side by
       side (offsets in their own radii) */
    const float env = spread * stick_radius;
    static const float sub[2] = { 0.42f, 0.28f };              /* their radius, of the envelope */
    static const float off[2][3] = { { 1.0f, -1.0f, 0.0f }, { 1.0f, 0.0f, -1.0f } };
    for (uint32_t k = 0; k < 2; ++k) {
        if (!o->order_count[k]) continue;
        const uint32_t first = k ? o->order_count[0] : 0u;
        const float    rs = sub[k] * env, of = (env - rs) / rs;
        for (uint32_t m = 0; m < 2u + k; ++m) {
            md_render_batch_t bo = *stick;
            bo.key       = (key << 8) | (uint64_t)(P + (k ? MD_RENDER_MOL_PART_TRIPLE : MD_RENDER_MOL_PART_DOUBLE) + m);
            bo.count     = o->order_count[k];
            bo.index     = o->order_points + (md_gpu_addr_t)first * 8u;
            bo.id        = o->order_id + (md_gpu_addr_t)first * 4u;
            bo.id_visible[0].data = 0;
            bo.id_visible[1].data = bond_visible;
            bo.cluster_offset = 0;
            bo.cluster_count  = 0;
            bo.style.capsules.radius_scale = 0;
            bo.style.capsules.radius = cov->radius * rs;
            bo.style.capsules.offset = off[k][m] * of;
            bo.style.capsules.side   = k == 0 ? dbl_side : 0;   /* a triple's: none, facing the view */
            put(out, cap, n, &bo);
        }
    }
    /* The aromatic rings' circles (md_gl's ring.vert): a tube a third of the
       stick thick, 1.9 times the envelope inside the edges; dashed in a
       fused system, two dashes over each bond, or one where those would be
       shorter than the tube is thick in the ring of its size with bonds of
       1.39 */
    const float tube = 0.33f * stick_radius, inset = 1.9f * spread * stick_radius;
    for (uint32_t k = 0; k < MD_RENDER_MOL_RING_SIZES; ++k) {
        const uint32_t nr = o->aromatic_count[k], nd = o->aromatic_dashed[k], nc = 3u + k;
        for (uint32_t dsh = 0; dsh < 2; ++dsh) {
            const uint32_t cnt = dsh ? nd : nr - nd, first = dsh ? nr - nd : 0u;
            if (!cnt) continue;
            md_render_batch_t bc = *base;
            if (cov->color) { bc.color.mode = MD_RENDER_COLOR_UNIFORM; bc.color.uniform = cov->color; }
            bc.key       = (key << 8) | (uint64_t)(P + MD_RENDER_MOL_PART_AROMATIC + 2u * k + dsh);
            bc.kind      = MD_RENDER_POLYGONS;
            bc.count     = cnt;
            bc.index     = o->aromatic_points[k] + (md_gpu_addr_t)first * nc * 4u;
            bc.id        = o->aromatic_id[k] + (md_gpu_addr_t)first * 4u;
            bc.id_visible[1].data = ring_visible;
            bc.style.polygons.corners = nc;
            bc.style.polygons.radius  = tube;
            bc.style.polygons.inset   = inset;
            if (dsh) {
                const float ideal = 1.39f / (2.0f * tanf(3.14159265f / (float)nc));
                const float dash  = 2.0f * 3.14159265f * (ideal - inset) / (float)nc / 2.0f * 0.5f;
                bc.style.polygons.dashes = dash >= 2.0f * tube ? 2u : 1u;
            }
            put(out, cap, n, &bc);
        }
    }
    /* The delocalized bonds' partners (and the aromatic bonds' in no
       circle): md_gl's, a third of the stick thick, 1.9 envelopes off it
       towards their group, an inner outline of it, ends pulled in a little
       more; dashes and gaps 0.75 of the stick */
    if (o->partner_count) {
        md_render_batch_t bp = *base;
        if (cov->color) { bp.color.mode = MD_RENDER_COLOR_UNIFORM; bp.color.uniform = cov->color; }
        bp.key       = (key << 8) | (uint64_t)(P + MD_RENDER_MOL_PART_PARTNER);
        bp.kind      = MD_RENDER_CAPSULES;
        bp.count     = o->partner_count;
        bp.index     = o->partner_points;
        bp.id        = o->partner_id;
        bp.id_visible[1].data = bond_visible;
        bp.style.capsules.radius      = tube;
        bp.style.capsules.offset      = inset / tube;
        bp.style.capsules.side        = prt_side;
        bp.style.capsules.trim        = 0.08f;
        bp.style.capsules.dash_length = 0.75f * stick_radius;
        bp.style.capsules.gap_length  = 0.75f * stick_radius;
        put(out, cap, n, &bp);
    }
}

/* The splats' density (md_render_sphere_style_t.splat) of sticks of radius rs and balls of radius rb: a sphere of radius
   R of atoms at SPLAT_RHO a cubic Angstrom holds (4/3) pi R^3 rho of them, each an area a on screen (a bond of
   SPLAT_BOND seen from anywhere, 2 rs SPLAT_BOND pi/4, and its ball, pi rb^2; a licorice's joint's share of
   it, half pi rs^2), against the splat's own area, 2 pi (R / 2.5)^2, about R^2: its peak opacity 1 - e^(-(4/3) pi rho a
   R), the coverage with the overlaps (Beer-Lambert) */
#define SPLAT_RHO  0.1f      /* atoms (hydrogens counted) a cubic Angstrom, a protein's about */
#define SPLAT_BOND 1.2f      /* a bond's mean length (Angstrom), hydrogens' counted */
#define SPLAT_VDW  1.5f      /* an atom's mean van der Waals radius (Angstrom) */
static float splat_density(float rb, float rs) {
    const float pi = 3.14159265f;
    const float a  = 2.0f * rs * SPLAT_BOND * 0.25f * pi + (rb > 0.0f ? pi * rb * rb : 0.5f * pi * rs * rs);
    return (4.0f / 3.0f) * pi * SPLAT_RHO * a;
}

/* A representation's level of detail band (spacefill's, licorice's, ball and stick's): {0, 0} none (false), else valid
   (end / LOD_STEP >= start > end > 0: each level's band the one before's times LOD_STEP), its fade THIN alone and its bands outside the
   levels'. False with an error (*bad) when not */
static bool lod_band(const md_render_mol_rep_t* rep, const md_render_mol_topo_t* topo, const float band[2], const float* far, const char* what,
                     bool* bad) {
    if (band[0] == 0.0f && band[1] == 0.0f) return false;
    if (far && (far[0] != 0.0f || far[1] != 0.0f) && !(far[0] > far[1] && far[1] > 0.0f && far[0] <= band[1] && LOD_STEP * far[0] <= far[1])) {
        MD_LOG_ERROR("md_render_mol: %s's lod_far band is {start, end} with lod's end >= start > end > 0, end / %g >= start (got {%g, %g})",
                     what, LOD_STEP, far[0], far[1]);
        *bad = true;
        return false;
    }
    if (!(band[0] > band[1] && band[1] > 0.0f && LOD_STEP * band[0] <= band[1])) {
        MD_LOG_ERROR("md_render_mol: %s's lod band is {start, end} with end / %g >= start > end > 0 (got {%g, %g})", what, LOD_STEP, band[0], band[1]);
        *bad = true;
        return false;
    }
    if (rep->fade.mode & ~(uint32_t)MD_RENDER_FADE_THIN) {
        MD_LOG_ERROR("md_render_mol: %s with a level of detail fades by THIN only", what);
        *bad = true;
        return false;
    }
    const bool  stepped = far && far[0] > 0.0f && topo->lod_levels > 1;     /* level 1 on from lod_far */
    const float last = !topo->lod_levels ? band[1] : stepped ? far[1] * powf(LOD_STEP, (float)(topo->lod_levels - 2u))
                     : band[1] * powf(LOD_STEP, (float)(topo->lod_levels - 1u));
    if (rep->fade.mode && ((rep->fade.in[0] > 0.0f && rep->fade.in[1] < band[0]) || (rep->fade.out[0] > 0.0f && last < rep->fade.out[0]))) {
        MD_LOG_ERROR("md_render_mol: %s's level of detail bands must lie between its fade's `in` and `out` bands", what);
        *bad = true;
        return false;
    }
    return topo->lod_levels != 0;
}

static uint32_t emit_batches(const md_render_mol_topo_t* topo, md_gpu_addr_t dynamic, const md_render_mol_atoms_t* atoms,
                             const md_render_mol_rep_t* rep, md_render_batch_t* out, uint32_t cap) {
    if (!topo || !atoms || !rep || (cap && !out)) return 0;
    if (!dynamic) {
        MD_LOG_ERROR("md_render_mol: no per-frame block (the copy md_render_mol_update writes)");
        return 0;
    }
    if (rep->key == 0 || rep->key >= (1ull << 56)) {
        MD_LOG_ERROR("md_render_mol: representation key must be in [1, 2^56)");
        return 0;
    }
    md_render_batch_t base;
    memset(&base, 0, sizeof(base));
    base.points          = atom_points(topo, dynamic, atoms, rep);
    base.color           = rep->color;
    base.transform       = rep->transform;
    base.transform_count = rep->transform_count;
    base.transform_gpu      = rep->transform_gpu;
    base.transform_gpu_prev = rep->transform_gpu_prev;
    base.copy            = rep->copy;
    base.copy_count      = rep->copy_count;
    base.fade            = rep->fade;
    base.fade.key        = 0;                   /* keys are the topology's (spacefill's residues) */

    bool  spheres = false, sticks = false, lod = false, bad = false;   /* the level of detail (spacefill's, licorice's, ...) */
    const float* lod_b = NULL;            /* its band */
    float lod_scale = 1.0f;               /* its spheres' radius scale: spacefill's own; the others' whole (they grow) */
    float lod_splat = 0.0f;               /* its spheres as Gaussian splats (the sparse ones'): their density */
    const float* lod_far = NULL;          /* the first level's own band to the second (the splats'), NULL: stepped */
    float sphere_scale = 0.0f, sphere_add = 0.0f, stick_radius = 0.0f, spread = 0.0f;   /* spread: the multiple bonds' (0: none) */
    md_render_sphere_style_t dash_ends = { 0.0f, 0.0f };     /* the spheres the dashes run between */
    uint32_t kinds = rep->bond_kinds;
    const uint32_t default_kinds = MD_RENDER_MOL_BONDS(MD_BOND_KIND_COVALENT) | MD_RENDER_MOL_BONDS(MD_BOND_KIND_COORDINATE);

    if (rep->type == MD_RENDER_MOL_REP_PAIRS) {
        if (!rep->pair_points || !rep->pair_offset) {
            MD_LOG_ERROR("md_render_mol: PAIRS without pairs or their offsets");
            return 0;
        }
        const md_render_mol_bond_style_t* style = rep->bond_style ? rep->bond_style : md_render_mol_bond_styles;
        if (!bond_styles_valid(style)) return 0;
        const md_render_sphere_style_t none = { 0.0f, 0.0f };
        uint32_t n = 0;
        put_pairs(out, cap, &n, &base, rep->key, rep->pair_points, rep->pair_id, rep->pair_offset, style, kinds ? kinds : MD_RENDER_MOL_BONDS_ALL,
                  rep->params.pairs.radius, none);
        return n;
    }
    if (rep->pair_points) {
        MD_LOG_ERROR("md_render_mol: pairs are PAIRS's (a frame's bonds: md_render_mol_atoms_t.bonds)");
        return 0;
    }

    switch (rep->type) {
    case MD_RENDER_MOL_REP_SPACEFILL: {
        spheres = true;
        sphere_scale = rep->params.spacefill.radius_scale;
        lod_b = rep->params.spacefill.lod;
        lod_scale = sphere_scale;
        lod = lod_band(rep, topo, lod_b, NULL, "spacefill", &bad);
        if (bad) return 0;
        break;
    }
    case MD_RENDER_MOL_REP_LICORICE:
        spheres = sticks = true;
        sphere_add = stick_radius = rep->params.licorice.radius;
        if (!kinds) kinds = default_kinds;
        spread = 1.0f;
        lod_b = rep->params.licorice.lod;
        lod_far = rep->params.licorice.lod_far;
        lod = lod_band(rep, topo, lod_b, lod_far, "licorice", &bad);
        if (bad) return 0;
        lod_splat = splat_density(0.0f, stick_radius);
        break;
    case MD_RENDER_MOL_REP_BALL_AND_STICK:
        spheres = sticks = true;
        sphere_scale = rep->params.ball_and_stick.ball_scale;
        stick_radius = rep->params.ball_and_stick.stick_radius;
        if (!kinds) kinds = default_kinds;
        spread = 1.3f;
        lod_b = rep->params.ball_and_stick.lod;
        lod_far = rep->params.ball_and_stick.lod_far;
        lod = lod_band(rep, topo, lod_b, lod_far, "ball and stick", &bad);
        if (bad) return 0;
        lod_splat = splat_density(SPLAT_VDW * sphere_scale, stick_radius);
        break;
    case MD_RENDER_MOL_REP_BONDS:
        sticks = true;
        stick_radius = rep->params.bonds.radius;
        if (!kinds) kinds = MD_RENDER_MOL_BONDS_ALL;
        dash_ends.radius_add = stick_radius;      /* no spheres: as far as a stick's round end */
        break;
    case MD_RENDER_MOL_REP_RIBBONS: {
        /* md_gl's: the backbone's splines, a flat stadium throughout */
        uint32_t n = 0;
        const float hw = rep->params.ribbons.half_width > 0.0f ? rep->params.ribbons.half_width : 1.0f;
        const float ht = rep->params.ribbons.half_thickness > 0.0f ? rep->params.ribbons.half_thickness : 0.1f;
        if (topo->backbone_count) {
            md_render_batch_t b = base;
            b.key   = (rep->key << 8) | MD_RENDER_MOL_PART_BACKBONE;
            b.kind  = MD_RENDER_SPLINES;
            b.count = topo->backbone_count;
            b.index = topo->backbone_index;
            b.id    = topo->backbone_segment;
            b.style.splines.axis   = dynamic + dyn_of(topo).bb_axis;
            b.style.splines.radius = ht;
            b.style.splines.flat   = hw > ht ? hw - ht : 0.0f;
            put(out, cap, &n, &b);
        }
        const md_render_sphere_style_t none = { 0.0f, 0.0f };
        put_gaps(out, cap, &n, &base, topo, rep, 0, CHAIN_GAP_RADIUS_TRACE * 0.2f * (ht / 0.1f), none);
        return n;
    }
    case MD_RENDER_MOL_REP_CARTOON: {
        /* The protein backbone's splines over the copy: the CA's point is
           the control point, its atom the part's attribute (colour,
           selection, visibility); the axes this block's (the update's); the
           pick's id the residue's segment */
        uint32_t n = 0;
        const float* lod = rep->params.cartoon.lod;
        const bool   far = lod[0] > lod[1] && lod[1] > 0.0f;    /* the lipids' tubes to spheres (below) */
        /* The round tube (Molecular Nodes'): the backbone without its secondary structure, a sphere swept along the
           spline; throughout without a profile, else handed over to across `tube`. It goes on to the coarse level
           (lod_coarse), with no spheres between: the spline's samples coarsen with distance and pass beside the CAs
           (a B-spline's), so spheres at the CAs stood loose of the tube they replaced, and cost no less */
        const float  tube_r  = rep->params.cartoon.tube_radius > 0.0f ? rep->params.cartoon.tube_radius : BACKBONE_TUBE_RADIUS;
        const float* tb      = rep->params.cartoon.tube;
        const bool   profile = rep->params.cartoon.profile != 0;
        const bool   tube    = profile && tb[0] > tb[1] && tb[1] > 0.0f;
        if (topo->backbone_count) {
            const dyn_layout_t D = dyn_of(topo);
            md_render_batch_t b = base;
            b.key   = (rep->key << 8) | MD_RENDER_MOL_PART_BACKBONE;
            b.kind  = MD_RENDER_SPLINES;
            b.count = topo->backbone_count;
            b.index = topo->backbone_index;
            b.id    = topo->backbone_segment;
            b.style.splines.axis    = dynamic + D.bb_axis;
            b.style.splines.profile = rep->params.cartoon.profile;
            b.style.splines.radius  = profile ? 0.2f : tube_r;
            if (tube) {
                b.fade.mode  |= MD_RENDER_FADE_THIN;
                b.fade.out[0] = tb[0];
                b.fade.out[1] = tb[1];
            }
            put(out, cap, &n, &b);
            if (tube) {
                md_render_batch_t t = b;
                t.key   = (rep->key << 8) | MD_RENDER_MOL_PART_BACKBONE_TUBE;
                t.style.splines.profile = 0;
                t.style.splines.radius  = tube_r;
                t.fade = base.fade;
                t.fade.mode  |= MD_RENDER_FADE_THIN;
                t.fade.in[0]  = tb[0];
                t.fade.in[1]  = tb[1];
                t.fade.out[0] = 0.0f;           /* (the coarse band's, below) */
                t.fade.out[1] = 0.0f;
                put(out, cap, &n, &t);
            }
        }
        /* The nucleic acids: the band through the C4' (its atom the part's
           attribute), the rings (from the colour's corner), the sticks; each
           picks as its nucleotide's segment */
        const float band = rep->params.cartoon.band_radius > 0.0f ? rep->params.cartoon.band_radius : 0.25f;
        const float ring = rep->params.cartoon.ring_radius > 0.0f ? rep->params.cartoon.ring_radius : 0.2f;
        /* Across the tube band (cartoon.tube) a nucleotide's rings and stick hand over to its rod, whole: by its id
           (its segment) and its key point (nucleotide_key, its C4'), the same in every batch of it (md_render_fade_t
           BY_ID) */
        const bool  rods  = topo->rod_count && topo->nucleotide_key && tb[0] > tb[1] && tb[1] > 0.0f;
        const float rod_r = rep->params.cartoon.rod_radius > 0.0f ? rep->params.cartoon.rod_radius : NUCLEIC_ROD_RADIUS;
        md_render_fade_t near = base.fade, far_f = base.fade;
        if (rods) {
            near.mode  |= MD_RENDER_FADE_THIN | MD_RENDER_FADE_BY_ID;
            near.out[0] = tb[0];
            near.out[1] = tb[1];
            near.key    = topo->nucleotide_key;
            far_f.mode  |= MD_RENDER_FADE_THIN | MD_RENDER_FADE_BY_ID;
            far_f.in[0]  = tb[0];
            far_f.in[1]  = tb[1];
            far_f.key    = topo->nucleotide_key;
        }
        if (topo->nucleic_count) {
            md_render_batch_t b = base;
            b.key   = (rep->key << 8) | MD_RENDER_MOL_PART_NUCLEIC;
            b.kind  = MD_RENDER_SPLINES;
            b.count = topo->nucleic_count;
            b.index = topo->nucleic_index;
            b.id    = topo->nucleic_segment;
            b.style.splines.axis    = dynamic + dyn_of(topo).na_axis;
            b.style.splines.radius  = band;
            b.style.splines.flat    = 1.6f;     /* md_gl's: the width stays */
            b.style.splines.through = true;     /* the sugars hang off the C4' */
            if (rods || (tb[0] > tb[1] && tb[1] > 0.0f)) {
                b.fade.mode  |= MD_RENDER_FADE_THIN;
                b.fade.out[0] = tb[0];
                b.fade.out[1] = tb[1];
            }
            put(out, cap, &n, &b);
            if (tb[0] > tb[1] && tb[1] > 0.0f) {    /* the round tube, as the protein's */
                md_render_batch_t t = b;
                t.key   = (rep->key << 8) | MD_RENDER_MOL_PART_NUCLEIC_TUBE;
                t.style.splines.radius = tube_r;
                t.style.splines.flat   = 0.0f;
                t.fade = base.fade;
                t.fade.mode  |= MD_RENDER_FADE_THIN;
                t.fade.in[0]  = tb[0];
                t.fade.in[1]  = tb[1];
                put(out, cap, &n, &t);
            }
        }
        for (uint32_t k = 0; k < MD_RENDER_MOL_RING_SIZES; ++k) {
            if (!topo->ring_count[k]) continue;
            md_render_batch_t b = base;
            b.key   = (rep->key << 8) | (MD_RENDER_MOL_PART_RINGS + k);
            b.kind  = MD_RENDER_POLYGONS;
            b.count = topo->ring_count[k];
            b.index = topo->ring_points[k];
            b.id    = topo->ring_segment[k];
            b.style.polygons.corners = 3u + k;
            b.style.polygons.radius  = ring;
            b.style.polygons.plate   = rep->params.cartoon.ring_plate > 0.0f ? rep->params.cartoon.ring_plate : 0.6f;   /* viamd's */
            b.fade  = near;
            put(out, cap, &n, &b);
        }
        if (topo->stick_count) {
            md_render_batch_t b = base;
            b.key   = (rep->key << 8) | MD_RENDER_MOL_PART_STICKS;
            b.kind  = MD_RENDER_CAPSULES;
            b.count = topo->stick_count;
            b.index = topo->stick_points;
            b.id    = topo->stick_segment;
            b.style.capsules.radius = ring;
            b.fade  = near;
            put(out, cap, &n, &b);
        }
        if (rods) {
            md_render_batch_t b = base;
            b.key   = (rep->key << 8) | MD_RENDER_MOL_PART_NUCLEIC_RODS;
            b.kind  = MD_RENDER_CAPSULES;
            b.count = topo->rod_count;
            b.index = topo->rod_points;
            b.id    = topo->rod_segment;
            b.style.capsules.radius = rod_r;
            b.fade  = far_f;
            put(out, cap, &n, &b);
        }
        /* The lipids (viamd's): the heads' spheres, their radii the points'
           w (no radius table); the tubes */
        const float ls = rep->params.cartoon.lipid_scale > 0.0f ? rep->params.cartoon.lipid_scale : 1.0f;
        {
            const uint32_t* sc = topo->lipid_sphere_count;
            const uint32_t first[2] = { 0u, rep->params.cartoon.split_heads ? sc[0] + sc[1] : sc[0] };
            const uint32_t count[2] = { sc[0], rep->params.cartoon.split_heads ? sc[2] : sc[1] };
            for (uint32_t k = 0; k < 2; ++k) {
                if (!count[k]) continue;
                md_render_batch_t b = base;
                b.key   = (rep->key << 8) | (uint64_t)(MD_RENDER_MOL_PART_LIPID_SPHERES + k);
                b.kind  = MD_RENDER_SPHERES;
                b.count = count[k];
                b.index = topo->lipid_spheres + (md_gpu_addr_t)first[k] * 4u;
                b.points.radius_table       = 0;
                b.points.radius_table_count = 0;
                b.style.spheres.radius_scale = ls;
                put(out, cap, &n, &b);
            }
            const float radius[3] = { LIPID_TAIL_RADIUS, SKELETON_RADIUS, 0.0f };
            uint32_t first_t = 0;
            for (uint32_t k = 0; k < LIPID_TUBES; ++k) {
                const uint32_t cnt = topo->lipid_tube_count[k];
                if (cnt && far && k != LIPID_TUBE_SLAB) {
                    /* far: a sphere per control point, twice the tube's radius (a control point every bead or two
                       atoms: they overlap), handed over to across `lod` by THIN over the same attributes */
                    md_render_batch_t b = base;
                    b.key   = (rep->key << 8) | (uint64_t)(MD_RENDER_MOL_PART_LIPID_FAR + k);
                    b.kind  = MD_RENDER_SPHERES;
                    b.count = cnt;
                    b.index = topo->lipid_tubes + (md_gpu_addr_t)first_t * 4u;
                    b.points.radius_table       = 0;
                    b.points.radius_table_count = 0;
                    b.style.spheres.radius_scale = 0.0f;
                    b.style.spheres.radius_add   = 2.0f * radius[k] * ls;
                    b.style.spheres.spline_index = true;
                    b.fade.mode  |= MD_RENDER_FADE_THIN;
                    b.fade.in[0]  = lod[0];
                    b.fade.in[1]  = lod[1];
                    put(out, cap, &n, &b);
                }
                if (cnt) {
                    md_render_batch_t b = base;
                    if (far && k != LIPID_TUBE_SLAB) {
                        b.fade.mode  |= MD_RENDER_FADE_THIN;
                        b.fade.out[0] = lod[0];
                        b.fade.out[1] = lod[1];
                    }
                    b.key   = (rep->key << 8) | (uint64_t)(MD_RENDER_MOL_PART_LIPID_TUBES + k);
                    b.kind  = MD_RENDER_SPLINES;
                    b.count = cnt;
                    b.index = topo->lipid_tubes + (md_gpu_addr_t)first_t * 4u;
                    if (k == LIPID_TUBE_SLAB) {
                        b.style.splines.profile = topo->lipid_slab_profile;
                        b.style.splines.axis    = dynamic + dyn_of(topo).lip_axis;
                        b.style.splines.scale   = ls;
                    } else {
                        b.style.splines.radius  = radius[k] * ls;
                    }
                    put(out, cap, &n, &b);
                }
                first_t += cnt;
            }
        }
        const md_render_sphere_style_t none = { 0.0f, 0.0f };     /* the cartoon ends at the points */
        put_gaps(out, cap, &n, &base, topo, rep, 0, CHAIN_GAP_RADIUS_TRACE * 0.2f, none);
        /* Farther (lod_coarse): all of it to the topology's level of detail, as spacefill's, by THIN: what has a far
           band of its own (the lipid tubes, to their spheres) keeps it, nearer */
        const float* lc = rep->params.cartoon.lod_coarse;
        /* (none where the cartoon draws nothing nearer: a molecule of no backbone, lipid nor nucleic acid, as an ion's
           template is, is not shown far either) */
        if (n > 0 && lc[0] > lc[1] && lc[1] > 0.0f && topo->lod_levels && !(rep->fade.mode && rep->fade.out[0] > 0.0f)) {
            const float* lf = rep->params.cartoon.lod;
            float band[2] = { lc[0], lc[1] };
            if (lf[0] > lf[1] && lf[1] > 0.0f && band[0] > lf[1]) band[0] = lf[1];    /* (beyond the tubes' band) */
            if (band[0] > band[1]) {
                for (uint32_t k = 0; k < n && k < cap; ++k) {
                    if (out[k].fade.mode && out[k].fade.out[0] > 0.0f) continue;
                    out[k].fade.mode  |= MD_RENDER_FADE_THIN;
                    out[k].fade.out[0] = band[0];
                    out[k].fade.out[1] = band[1];
                }
                md_render_fade_t f = base.fade;
                if (!f.mode) memset(&f, 0, sizeof(f));
                put_lod_levels(out, cap, &n, &base, topo, rep, dynamic, band, NULL, 1.0f, 0.0f, &f);
            }
        }
        return n;
    }
    default:
        MD_LOG_ERROR("md_render_mol: representation type %d is not implemented yet", (int)rep->type);
        return 0;
    }

    /* At licorice joints the atom's sphere and the stick's round end are the
       same surface: the sticks are its joints (joint_key, below), and md_render
       draws the sphere only where no stick of it is shown, the round ends
       picking as the atom. */
    if (spheres) {
        dash_ends.radius_scale = sphere_scale;
        dash_ends.radius_add   = sphere_add;
    }
    /* The kinds' styles (the caller's, read here and not kept); a kind of
       radius 0 is not drawn */
    const md_render_mol_bond_style_t* style = rep->bond_style ? rep->bond_style : md_render_mol_bond_styles;
    if (sticks) {
        if (!bond_styles_valid(style)) return 0;
        for (uint32_t c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) if (style[c].radius == 0.0f) kinds &= ~(1u << c);
    }
    const md_render_mol_bond_style_t* cov = &style[COVALENT];
    uint32_t n = 0;
    if (sticks) {
        /* The bond orders (md_gl's): the covalent sticks leave the multiple
           bonds out (single_bonds), drawn as thinner sticks; the frame's
           bonds (atoms->bonds) hide the system's that are not the frame's
           and draw its own */
        const md_render_mol_bonds_t* fb = atoms->bonds;
        const bool orders = rep->bond_orders && spread > 0.0f && (kinds & MD_RENDER_MOL_BONDS(MD_BOND_KIND_COVALENT));
        const md_gpu_addr_t bond_visible = fb ? fb->bond_visible : 0, ring_visible = fb ? fb->ring_visible : 0;
        const md_render_batch_t stick = kind_batch(&base, cov, stick_radius, dash_ends);
        for (uint32_t c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) {
            if (!(kinds & (1u << c))) continue;
            uint32_t beg = topo->bond_kind_offset[c], end = topo->bond_kind_offset[c + 1];
            if (end <= beg) continue;
            md_render_batch_t b = kind_batch(&base, &style[c], stick_radius, dash_ends);
            b.key   = (rep->key << 8) | (MD_RENDER_MOL_PART_BONDS + c);
            b.count = end - beg;
            const md_gpu_addr_t w0 = (md_gpu_addr_t)topo->bond_word_offset[c] * 4u;
            b.index = topo->bond_pairs + w0;                                   /* compact: a word per bond */
            b.index_base = topo->bond_base + (md_gpu_addr_t)topo->bond_run_offset[c] * 4u;
            b.id    = topo->bond_ids + w0;
            if (c == COVALENT) b.runs = md_render_mol_bond_runs(topo);   /* the small molecules' bonds */
            b.id_visible[0].data = c == COVALENT && orders ? topo->single_bonds : 0;
            b.id_visible[1].data = bond_visible;
            b.cluster_offset = topo->bond_cluster_offset[c];
            b.cluster_count  = topo->bond_cluster_count[c];
            put(out, cap, &n, &b);
        }
        if (orders) {
            const dyn_layout_t D = dyn_of(topo);
            put_orders(out, cap, &n, &stick, &base, &topo->orders, dynamic + D.ord_side, dynamic + D.prt_side, rep->key,
                       MD_RENDER_MOL_PART_DOUBLE, bond_visible, ring_visible, cov, stick_radius, spread);
        }
        put_gaps(out, cap, &n, &base, topo, rep, 1, CHAIN_GAP_RADIUS_LINK * stick_radius, dash_ends);
        if (fb) {
            /* the frame's own bonds: one stick each but the doubles and
               triples, which are their orders' (or one stick each without) */
            put_pairs(out, cap, &n, &base, rep->key, fb->pair_points, fb->pair_id, fb->pair_offset, style, kinds, stick_radius, dash_ends);
            const md_render_mol_orders_t* fo = &fb->orders;
            if (orders) {
                put_orders(out, cap, &n, &stick, &base, fo, fo->side, fo->side + (md_gpu_addr_t)fo->order_count[0] * 16u, rep->key,
                           MD_RENDER_MOL_PART_FRAME_ORDERS, 0, 0, cov, stick_radius, spread);
            } else if ((kinds & MD_RENDER_MOL_BONDS(MD_BOND_KIND_COVALENT)) && fo->order_count[0] + fo->order_count[1]) {
                md_render_batch_t b = stick;
                b.key       = (rep->key << 8) | MD_RENDER_MOL_PART_FRAME_SINGLE;
                b.count     = fo->order_count[0] + fo->order_count[1];
                b.index     = fo->order_points;
                b.id        = fo->order_id;
                put(out, cap, &n, &b);
            }
        }
    }
    if (sticks && lod) {
        /* The sticks thin out across the band as their atoms do, each end by its atom's first level's point (a small
           molecule's and a derived point by itself): a residue's sticks go as its sphere comes. What the keys cannot
           take (polygons) by its own depth */
        for (uint32_t i = 0; i < n && i < cap; ++i) {
            out[i].fade.mode |= MD_RENDER_FADE_THIN;
            memcpy(out[i].fade.out, lod_b, sizeof(out[i].fade.out));
            if (out[i].kind == MD_RENDER_CAPSULES && !(out[i].fade.mode & MD_RENDER_FADE_BY_ID)) out[i].fade.key = topo->lod_key[0];
        }
    }
    if (spheres && sphere_scale == 0.0f) {
        /* the sticks of the spheres' radius are their joints: md_render keeps those it can */
        const uint64_t atoms_key = (rep->key << 8) | MD_RENDER_MOL_PART_ATOMS;
        for (uint32_t i = 0; i < n && i < cap; ++i) {
            if (out[i].kind == MD_RENDER_CAPSULES && out[i].style.capsules.radius == sphere_add) out[i].style.capsules.joint_key = atoms_key;
        }
    }
    if (spheres && topo->point_count) {
        md_render_batch_t b = base;
        b.key   = (rep->key << 8) | MD_RENDER_MOL_PART_ATOMS;
        b.kind  = MD_RENDER_SPHERES;
        b.count = topo->point_count;         /* the points are in cluster order: no index */
        b.cluster_offset = topo->atom_cluster_offset;
        b.cluster_count  = topo->atom_cluster_count;
        b.style.spheres.radius_scale = sphere_scale;
        b.style.spheres.radius_add   = sphere_add;
        if (!lod) {
            put(out, cap, &n, &b);
            return n;
        }
        /* The level of detail: the static atoms keyed by their first
           level's point, thinning out across the band; each level's points,
           batches over the tail of the copy, thinning in across its band;
           the small molecules' atoms, a batch over their tail, as they are */
        const uint32_t n_static = topo->point_count - topo->small_atom_count;
        const uint32_t c_static = topo->atom_cluster_count - topo->grid_cells;
        if (!rep->fade.mode) memset(&b.fade, 0, sizeof(b.fade));     /* bands without a mode: none */
        if (n_static) {
            md_render_batch_t bs = b;
            bs.count         = n_static;
            bs.cluster_count = c_static;
            bs.fade.mode     = MD_RENDER_FADE_THIN;
            memcpy(bs.fade.out, lod_b, sizeof(bs.fade.out));
            bs.fade.key      = topo->lod_key[0];
            put(out, cap, &n, &bs);
        }
        if (topo->small_atom_count) {
            md_render_batch_t bm = b;
            bm.key   = (rep->key << 8) | MD_RENDER_MOL_PART_SMALL_ATOMS;
            bm.count = topo->small_atom_count;
            move_points(&bm.points, n_static);
            bm.cluster_offset = topo->atom_cluster_offset + (md_gpu_addr_t)c_static * 4u;
            bm.cluster_count  = topo->grid_cells;
            put(out, cap, &n, &bm);
        }
        put_lod_levels(out, cap, &n, &base, topo, rep, dynamic, lod_b, lod_far, lod_scale, lod_splat, &b.fade);
    }
    return n;
}

/* Whether the positions have a periodic cell, as the update writes it (the
   positions' own, in the form frame_param_words takes; or the reference
   frame's of resident frames) */
static bool positions_periodic(const md_render_mol_atoms_t* atoms) {
    if (atoms->frames) {
        const uint32_t ref = atoms->frame_slot[atoms->frame_count == 4 ? 1 : 0];
        return ref < MD_RENDER_MOL_FRAME_SLOTS && ((atoms->frames->periodic >> ref) & 1u);
    }
    const float* A = atoms->cell;
    bool any = false;
    for (int k = 0; k < 9; ++k) any |= A[k] != 0.0f;
    return any && A[1] == 0.0f && A[2] == 0.0f && A[5] == 0.0f;
}

/* In a periodic cell every capsule batch but the gaps' (between residues
   apart) takes its capsules between their points' nearest images, in the
   update's copy of the cell: itself the first halves of those across the
   boundary (and those not across it whole), a twin after all the batches
   the second halves (md_render_capsule_style_t.cell) */
md_render_point_runs_t md_render_mol_point_runs(const md_render_mol_topo_t* topo) {
    if (!topo || !topo->small_atom_count || !topo->small_tables) return (md_render_point_runs_t){0};
    const small_layout_t SL = small_layout(topo->small_molecule_count, topo->kind_count, topo->kind_atom_count, topo->kind_bond_count,
                                           topo->small_bond_count, topo->small_atom_count, topo->mixed_bond_count, topo->mixed_molecule_count);
    return (md_render_point_runs_t){
        .first     = topo->point_count - topo->small_atom_count,
        .count     = topo->small_molecule_count,
        .points    = topo->small_atom_count,
        .record    = topo->small_tables + SL.recs0,
        .start     = topo->small_tables + SL.pt_start,
        .hint      = topo->small_tables + SL.pt_hint,
        .templates = topo->small_tables + SL.kinds,
        .attrs     = topo->small_tables + SL.kind_atom,
        .types     = topo->small_tables + SL.kind_type,
    };
}

md_render_point_runs_t md_render_mol_derived_runs(const md_render_mol_topo_t* topo) {
    if (!topo || !topo->derived_count || !topo->derived_run_count) return (md_render_point_runs_t){0};
    return (md_render_point_runs_t){
        .first     = topo->point_count,
        .count     = topo->derived_run_count,
        .points    = topo->derived_count,
        .record    = topo->derived_run_info,
        .start     = topo->derived_run_start,
        .hint      = topo->derived_run_hint,
        .templates = topo->derived_template,
        .attrs     = topo->derived_attr,
        .types     = topo->derived_radius,         /* each entry's radius */
        .types_radii = 1,
    };
}

md_render_runs_t md_render_mol_bond_runs(const md_render_mol_topo_t* topo) {
    if (!topo || !topo->small_bond_count || !topo->small_tables) return (md_render_runs_t){0};
    const small_layout_t SL = small_layout(topo->small_molecule_count, topo->kind_count, topo->kind_atom_count, topo->kind_bond_count,
                                           topo->small_bond_count, topo->small_atom_count, topo->mixed_bond_count, topo->mixed_molecule_count);
    const uint32_t cov = topo->bond_kind_offset[COVALENT + 1] - topo->bond_kind_offset[COVALENT];
    return (md_render_runs_t){
        .first     = cov - topo->small_bond_count,
        .count     = topo->small_molecule_count,
        .record    = topo->small_tables + SL.recs0,
        .start     = topo->small_tables + SL.run_start,
        .hint      = topo->small_tables + SL.run_hint,
        .templates = topo->small_tables + SL.kinds,
        .pairs     = topo->small_tables + SL.kind_bond_local,
        .ids       = topo->small_tables + SL.kind_bond_id,
    };
}

uint32_t md_render_mol_emit(const md_render_mol_topo_t* topo, md_gpu_addr_t dynamic, const md_render_mol_atoms_t* atoms,
                            const md_render_mol_rep_t* rep, md_render_batch_t* out, uint32_t cap) {
    const uint32_t n = emit_batches(topo, dynamic, atoms, rep, out, cap);
    if (!n || !positions_periodic(atoms)) return n;
    /* every batch, to count the twins of those past cap too */
    md_temp_scope_t temp = md_temp_begin();
    md_render_batch_t* all = out;
    if (n > cap) {
        all = md_temp_alloc(temp, (size_t)n * sizeof(md_render_batch_t));
        if (!all || emit_batches(topo, dynamic, atoms, rep, all, n) != n) {
            md_temp_end(temp);
            return 0;
        }
    }
    const md_gpu_addr_t cell = dynamic + dyn_of(topo).cell + 6u * 4u;   /* ax .. cz, the reciprocals: frame_param_words' */
    uint32_t m = n;
    for (uint32_t i = 0; i < n; ++i) {
        if (all[i].kind != MD_RENDER_CAPSULES || (all[i].key & 0xFFu) == MD_RENDER_MOL_PART_GAPS) continue;
        if (i < cap) {
            out[i].style.capsules.cell = cell;
            out[i].style.capsules.half = 0;
            if (m < cap) {
                out[m] = out[i];
                out[m].key |= MD_RENDER_MOL_PART_HALF;
                out[m].style.capsules.half = 1;
            }
        }
        m++;
    }
    md_temp_end(temp);
    return m;
}

bool md_render_mol_decode_pick(const md_render_pick_t* pick, md_render_mol_hit_t* hit) {
    if (!pick || !hit) return false;
    memset(hit, 0, sizeof(*hit));
    hit->bond = UINT32_MAX;
    hit->segment = UINT32_MAX;
    hit->residue = UINT32_MAX;
    hit->ring = UINT32_MAX;
    if (pick->key == 0) return false;
    uint32_t part = (uint32_t)(pick->key & 0xFFu);
    if (pick->kind == MD_RENDER_CAPSULES) part &= ~(uint32_t)MD_RENDER_MOL_PART_HALF;   /* a second half: its part's */
    hit->rep_key  = pick->key >> 8;
    hit->instance = pick->instance;
    memcpy(hit->position, pick->position, sizeof(hit->position));
    if ((part == MD_RENDER_MOL_PART_ATOMS || part == MD_RENDER_MOL_PART_SMALL_ATOMS) && pick->kind == MD_RENDER_SPHERES) {
        hit->kind = MD_RENDER_MOL_HIT_ATOM;
        hit->atom = pick->attr;
        return true;
    }
    if (part >= MD_RENDER_MOL_PART_LOD && part < MD_RENDER_MOL_PART_LOD + 2u * MD_RENDER_MOL_LOD_LEVELS && pick->kind == MD_RENDER_SPHERES) {
        hit->kind    = pick->id != UINT32_MAX ? MD_RENDER_MOL_HIT_RESIDUE : MD_RENDER_MOL_HIT_ATOM;   /* an atom of none: itself */
        hit->residue = pick->id;
        hit->atom    = pick->attr;
        return true;
    }
    if ((part == MD_RENDER_MOL_PART_BACKBONE || part == MD_RENDER_MOL_PART_BACKBONE_TUBE) && pick->kind == MD_RENDER_SPLINES) {
        hit->kind    = MD_RENDER_MOL_HIT_BACKBONE;
        hit->segment = pick->id;
        hit->atom    = pick->attr;
        return true;
    }
    if (((part == MD_RENDER_MOL_PART_NUCLEIC || part == MD_RENDER_MOL_PART_NUCLEIC_TUBE) && pick->kind == MD_RENDER_SPLINES) ||
        (part >= MD_RENDER_MOL_PART_RINGS && part < MD_RENDER_MOL_PART_RINGS + MD_RENDER_MOL_RING_SIZES && pick->kind == MD_RENDER_POLYGONS) ||
        ((part == MD_RENDER_MOL_PART_STICKS || part == MD_RENDER_MOL_PART_NUCLEIC_RODS) && pick->kind == MD_RENDER_CAPSULES)) {
        hit->kind    = MD_RENDER_MOL_HIT_NUCLEOTIDE;
        hit->segment = pick->id;
        hit->atom    = pick->attr;
        return true;
    }
    if (part == MD_RENDER_MOL_PART_GAPS && pick->kind == MD_RENDER_CAPSULES) {
        hit->kind    = MD_RENDER_MOL_HIT_CHAIN_GAP;
        hit->residue = pick->id;
        hit->atom    = pick->attr;
        return true;
    }
    if ((part == MD_RENDER_MOL_PART_LIPID_SPHERES || part == MD_RENDER_MOL_PART_LIPID_SPHERES + 1u) && pick->kind == MD_RENDER_SPHERES) {
        hit->kind = MD_RENDER_MOL_HIT_LIPID;
        hit->atom = pick->attr;
        return true;
    }
    if (part >= MD_RENDER_MOL_PART_LIPID_FAR && part < MD_RENDER_MOL_PART_LIPID_FAR + 2u && pick->kind == MD_RENDER_SPHERES) {
        hit->kind = MD_RENDER_MOL_HIT_LIPID;
        hit->atom = pick->attr;
        return true;
    }
    if (part >= MD_RENDER_MOL_PART_LIPID_TUBES && part < MD_RENDER_MOL_PART_LIPID_TUBES + 3u && pick->kind == MD_RENDER_SPLINES) {
        hit->kind = MD_RENDER_MOL_HIT_LIPID;
        hit->atom = pick->attr;
        return true;
    }
    if (part >= MD_RENDER_MOL_PART_AROMATIC && part < MD_RENDER_MOL_PART_AROMATIC + 2u * MD_RENDER_MOL_RING_SIZES && pick->kind == MD_RENDER_POLYGONS) {
        hit->kind = MD_RENDER_MOL_HIT_RING;
        hit->ring = pick->id;
        hit->atom = pick->attr;
        return true;
    }
    if (((part >= MD_RENDER_MOL_PART_BONDS && part < MD_RENDER_MOL_PART_BONDS + MD_RENDER_MOL_BOND_KIND_COUNT) ||
         (part >= MD_RENDER_MOL_PART_DOUBLE && part < MD_RENDER_MOL_PART_TRIPLE + 3) || part == MD_RENDER_MOL_PART_PARTNER) && pick->kind == MD_RENDER_CAPSULES) {
        hit->kind = MD_RENDER_MOL_HIT_BOND;
        hit->bond = pick->id;
        hit->atom = pick->attr;
        return true;
    }
    /* the frame's own bonds: their orders as the system's, by the caller's ids */
    const uint32_t F = MD_RENDER_MOL_PART_FRAME_ORDERS - MD_RENDER_MOL_PART_DOUBLE;
    if (part >= F + MD_RENDER_MOL_PART_AROMATIC && part < F + MD_RENDER_MOL_PART_AROMATIC + 2u * MD_RENDER_MOL_RING_SIZES && pick->kind == MD_RENDER_POLYGONS) {
        hit->kind = MD_RENDER_MOL_HIT_RING;
        hit->ring = pick->id;
        hit->atom = pick->attr;
        return true;
    }
    if (((part >= MD_RENDER_MOL_PART_PAIRS && part < MD_RENDER_MOL_PART_PAIRS + MD_RENDER_MOL_BOND_KIND_COUNT) ||
         (part >= F + MD_RENDER_MOL_PART_DOUBLE && part < F + MD_RENDER_MOL_PART_TRIPLE + 3) || part == F + MD_RENDER_MOL_PART_PARTNER ||
         part == MD_RENDER_MOL_PART_FRAME_SINGLE) && pick->kind == MD_RENDER_CAPSULES) {
        hit->kind = MD_RENDER_MOL_HIT_PAIR;
        hit->bond = pick->id;
        hit->atom = pick->attr;
        return true;
    }
    return false;
}
