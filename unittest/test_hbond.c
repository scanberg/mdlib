#include "utest.h"

#include <md_hbond.h>
#include <md_system.h>
#include <md_gro.h>
#include <md_pdb.h>
#include <md_xyz.h>
#include <md_infer.h>
#include <core/md_geom.h>
#include <core/md_unitcell.h>
#include <md_element.h>

#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_bitset.h>
#include <core/md_str.h>
#include <core/md_vec_math.h>

#include <math.h>
#include <stdlib.h>
#include <string.h>

// ### HELPERS ###

static bool load_xyz(md_system_t* sys, md_system_state_t* st, const char* text, const md_unitcell_t* cell, md_allocator_i* alloc) {
    *sys = (md_system_t){ .alloc = alloc };
    *st  = (md_system_state_t){ .alloc = alloc };
    if (!md_xyz_system_init_from_str(sys, st, md_str_from_cstr(text), NULL)) return false;
    if (cell) st->unitcell = *cell;
    return md_system_infer(sys, st, NULL);
}

static inline uint64_t hb_key(uint32_t h, uint32_t a) { return ((uint64_t)h << 32) | a; }

static int compare_u64(const void* a, const void* b) {
    const uint64_t x = *(const uint64_t*)a, y = *(const uint64_t*)b;
    return (x > y) - (x < y);
}

static bool contains_u64(const uint64_t* arr, size_t n, uint64_t key) {
    return n && bsearch(&key, arr, n, sizeof(uint64_t), compare_u64) != NULL;
}

static bool set_is_sorted_by_key(const md_hbond_set_t* s) {
    for (size_t k = 1; k < s->count; ++k) {
        if (hb_key(s->hydrogen[k - 1], s->acceptor[k - 1]) >= hb_key(s->hydrogen[k], s->acceptor[k])) return false;
    }
    return true;
}

static md_bitset_t residue_set(const md_system_t* sys, const char* resname, size_t max_count, md_allocator_i* alloc) {
    md_bitmask_t bf = md_bitmask_create(0, (uint32_t)sys->atom.count, alloc);
    size_t n = 0;
    for (size_t c = 0; c < sys->residue.count && n < max_count; ++c) {
        md_str_t name = md_str_trim(md_system_residue_name(sys, c));
        if (resname && !md_str_eq_cstr(name, resname)) continue;
        md_urange_t r = md_system_residue_atom_range(sys, c);
        md_bitmask_set_range(&bf, r.beg, r.end);
        n += 1;
    }
    return md_bitmask_extract(&bf, alloc);
}

static md_float3_t mi_diff(const md_system_state_t* st, uint32_t from, uint32_t to) {
    md_float3_t d = md_float3_sub(st->xyz[to], st->xyz[from]);
    md_geom_min_image(d.elem, 0, 1, &st->unitcell);
    return d;
}

static double angle_deg(md_float3_t a, md_float3_t b) {
    const double la = sqrt((double)md_float3_dot(a, a));
    const double lb = sqrt((double)md_float3_dot(b, b));
    double c = (double)md_float3_dot(a, b) / (la * lb);
    c = c < -1 ? -1 : (c > 1 ? 1 : c);
    return acos(c) * 180.0 / 3.14159265358979323846;
}

// Brute force over every 'stride'th donor against every acceptor of the query, gates only (no competition, no
// selection), in double precision with the general minimum image and the bond graph walked anew. Pairs within eps of
// a gate are 'border': either answer is acceptable for them.
static void reference_hbonds(md_array(uint64_t)* out_pass, md_array(uint64_t)* out_border, const md_hbond_query_t* q, const md_system_t* sys, const md_system_state_t* st, size_t stride, md_allocator_i* alloc) {
    const md_hbond_params_t* p = &q->params;
    const double eps_d = 1e-3, eps_a = 1e-2;
    md_array(uint32_t) near = 0;
    md_array(uint32_t) queue = 0;
    uint8_t* depth = md_alloc(alloc, sys->atom.count);
    memset(depth, 0, sys->atom.count);

    for (size_t k = 0; k < q->num_donors; k += stride) {
        const uint32_t D = q->donor_d[k], H = q->donor_h[k];
        // Atoms within exclude_bonds of D
        md_array_shrink(near, 0);
        md_array_shrink(queue, 0);
        if (p->exclude_bonds) {
            depth[D] = 1;
            md_array_push(queue, D, alloc);
            for (size_t head = 0; head < md_array_size(queue); ++head) {
                const uint32_t cur = queue[head];
                if (depth[cur] > p->exclude_bonds) continue;
                md_bond_iter_t it = md_bond_iter(&sys->bond, cur);
                while (md_bond_iter_has_next(&it)) {
                    const uint32_t nx = (uint32_t)md_bond_iter_atom_index(&it);
                    if (!depth[nx]) { depth[nx] = depth[cur] + 1; md_array_push(queue, nx, alloc); md_array_push(near, nx, alloc); }
                    md_bond_iter_next(&it);
                }
            }
            for (size_t v = 0; v < md_array_size(queue); ++v) depth[queue[v]] = 0;
        }
        const md_float3_t v_dh = mi_diff(st, D, H);
        for (size_t j = 0; j < q->num_acceptors; ++j) {
            const uint32_t A = q->acceptor[j];
            if (A == D || A == H) continue;
            bool excl = false;
            for (size_t n = 0; n < md_array_size(near); ++n) if (near[n] == A) { excl = true; break; }
            if (excl) continue;
            const md_float3_t v_da = mi_diff(st, D, A);
            const double r_da = sqrt((double)md_float3_dot(v_da, v_da));
            if (r_da > 6.0) continue;
            const md_float3_t v_ha = md_float3_sub(v_da, v_dh);
            const double r_ha = sqrt((double)md_float3_dot(v_ha, v_ha));
            bool pass = true, border = false;
            if (p->max_ha > 0) { if (r_ha > p->max_ha) pass = false; if (fabs(r_ha - p->max_ha) < eps_d) border = true; }
            if (p->max_da > 0) { if (r_da > p->max_da) pass = false; if (fabs(r_da - p->max_da) < eps_d) border = true; }
            const double dha = angle_deg(md_float3_mul1(v_dh, -1.0f), v_ha);
            if (p->min_dha > 0) { if (dha < p->min_dha) pass = false; if (fabs(dha - p->min_dha) < eps_a) border = true; }
            const double hda = angle_deg(v_dh, v_da);
            if (p->max_hda > 0) { if (hda > p->max_hda) pass = false; if (fabs(hda - p->max_hda) < eps_a) border = true; }
            if (p->min_xah > 0) {
                md_bond_iter_t it = md_bond_iter(&sys->bond, A);
                while (md_bond_iter_has_next(&it)) {
                    const uint32_t X = (uint32_t)md_bond_iter_atom_index(&it);
                    md_bond_iter_next(&it);
                    if (X == H || md_atom_atomic_number(&sys->atom, X) == 0) continue;
                    const double xah = angle_deg(mi_diff(st, A, X), md_float3_mul1(v_ha, -1.0f));
                    if (xah < p->min_xah) pass = false;
                    if (fabs(xah - p->min_xah) < eps_a) border = true;
                }
            }
            if (border) md_array_push(*out_border, hb_key(H, A), alloc);
            else if (pass) md_array_push(*out_pass, hb_key(H, A), alloc);
        }
    }
    if (md_array_size(*out_pass))   qsort(*out_pass, md_array_size(*out_pass), sizeof(uint64_t), compare_u64);
    if (md_array_size(*out_border)) qsort(*out_border, md_array_size(*out_border), sizeof(uint64_t), compare_u64);
}

// pass ⊆ result ⊆ pass ∪ border, over the bonds of the hydrogens the reference covered
static bool matches_reference(const md_hbond_set_t* s, const uint8_t* covered_h, const uint64_t* pass, size_t num_pass, const uint64_t* border, size_t num_border) {
    size_t found = 0;
    for (size_t k = 0; k < s->count; ++k) {
        if (!covered_h[s->hydrogen[k]]) continue;
        const uint64_t key = hb_key(s->hydrogen[k], s->acceptor[k]);
        if (contains_u64(pass, num_pass, key)) { found += 1; continue; }
        if (contains_u64(border, num_border, key)) continue;
        printf("Bond H %u ... A %u not in the reference (r_ha %.3f, r_da %.3f, dha %.2f)\n", s->hydrogen[k], s->acceptor[k], s->dist_ha[k], s->dist_da[k], s->angle_dha[k]);
        return false;
    }
    if (found != num_pass) {
        printf("%zu of %zu reference bonds missing\n", num_pass - found, num_pass);
        return false;
    }
    return true;
}

// ### FIXTURE ###

struct hbond {
    md_allocator_i* alloc;
    md_system_t npt;            // Triclinic cell, protein, ligand, Cl- in water
    md_system_state_t npt_state;
    md_system_t centered;       // Large orthorhombic water box with a protein
    md_system_state_t centered_state;
};

UTEST_F_SETUP(hbond) {
    utest_fixture->alloc = md_vm_arena_create(MD_GIGABYTES(8));
    md_allocator_i* alloc = utest_fixture->alloc;

    utest_fixture->npt = (md_system_t){ .alloc = alloc };
    utest_fixture->npt_state = (md_system_state_t){ .alloc = alloc };
    ASSERT_TRUE(md_gro_system_init_from_file(&utest_fixture->npt, &utest_fixture->npt_state, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/npt.gro"), NULL));
    ASSERT_TRUE(md_system_infer(&utest_fixture->npt, &utest_fixture->npt_state, NULL));

    utest_fixture->centered = (md_system_t){ .alloc = alloc };
    utest_fixture->centered_state = (md_system_state_t){ .alloc = alloc };
    ASSERT_TRUE(md_gro_system_init_from_file(&utest_fixture->centered, &utest_fixture->centered_state, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/centered.gro"), NULL));
    ASSERT_TRUE(md_system_infer(&utest_fixture->centered, &utest_fixture->centered_state, NULL));
}

UTEST_F_TEARDOWN(hbond) {
    md_vm_arena_destroy(utest_fixture->alloc);
}

// ### SMALL SYSTEMS WITH KNOWN ANSWERS ###

// O1-H1 points along +x at O2, 2.9 Å away; the hydrogens of the second water point away from the first.
static const char* water_dimer =
    "6\n"
    "water dimer\n"
    "O  0.000  0.000  0.000\n"
    "H  0.957  0.000  0.000\n"
    "H -0.240  0.927  0.000\n"
    "O  2.900  0.000  0.000\n"
    "H  3.140  0.927  0.000\n"
    "H  3.140 -0.464  0.803\n";

UTEST(hbond, water_dimer) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys;
    md_system_state_t st;
    ASSERT_TRUE(load_xyz(&sys, &st, water_dimer, NULL, alloc));
    ASSERT_EQ(4, (int)sys.bond.count);

    for (int pr = 0; pr < MD_HBOND_PRESET_COUNT; ++pr) {
        md_hbond_params_t params = md_hbond_params_preset((md_hbond_preset_t)pr);
        md_hbond_desc_t desc = { .params = &params };
        md_hbond_set_t set;
        ASSERT_TRUE(md_hbond_compute(&set, &desc, &sys, &st, alloc));
        EXPECT_EQ(1, (int)set.count);
        if (set.count == 1) {
            EXPECT_EQ(0u, set.donor[0]);
            EXPECT_EQ(1u, set.hydrogen[0]);
            EXPECT_EQ(3u, set.acceptor[0]);
            EXPECT_NEAR(2.9f, set.dist_da[0], 1e-3f);
            EXPECT_NEAR(1.943f, set.dist_ha[0], 1e-3f);
            EXPECT_NEAR(180.0f, set.angle_dha[0], 0.1f);
            // Linear and short: strong. Under the 3.0 Å D...A gates (MDAnalysis, VMD) 2.9 Å is near the gate.
            EXPECT_GT(set.strength[0], params.max_da == 3.0f ? 0.4f : 0.9f);
            EXPECT_LE(set.strength[0], 1.0f);
        }
    }
    md_vm_arena_destroy(alloc);
}

// The same dimer straddling the boundary of a periodic cell: the donor's own O-H is split, and so is H...A.
UTEST(hbond, water_dimer_periodic) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    const char* shifted =
        "6\n"
        "water dimer across the boundary at x = 10\n"
        "O  9.600  0.000  5.000\n"
        "H  0.557  0.000  5.000\n"
        "H  9.360  0.927  5.000\n"
        "O  2.500  0.000  5.000\n"
        "H  2.740  0.927  5.000\n"
        "H  2.740 -0.464  5.803\n";
    const md_unitcell_t cell = md_unitcell_from_extent(10, 10, 10);
    md_system_t sys;
    md_system_state_t st;
    ASSERT_TRUE(load_xyz(&sys, &st, shifted, &cell, alloc));
    ASSERT_EQ(4, (int)sys.bond.count);

    md_hbond_set_t set;
    ASSERT_TRUE(md_hbond_compute(&set, NULL, &sys, &st, alloc));
    ASSERT_EQ(1, (int)set.count);
    EXPECT_EQ(0u, set.donor[0]);
    EXPECT_EQ(1u, set.hydrogen[0]);
    EXPECT_EQ(3u, set.acceptor[0]);
    EXPECT_NEAR(2.9f, set.dist_da[0], 1e-3f);
    EXPECT_NEAR(180.0f, set.angle_dha[0], 0.1f);
    md_vm_arena_destroy(alloc);
}

// One hydrogen between two acceptors: a bifurcated bond. One bond per hydrogen keeps the stronger, two keep both, and
// the tolerance drops the second when it is much weaker.
UTEST(hbond, bifurcation) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    const char* text =
        "9\n"
        "water donating to two waters\n"
        "O   0.000  0.000  0.000\n"
        "H   0.957  0.000  0.000\n"
        "H  -0.240  0.927  0.000\n"
        "O   2.700  1.300  0.000\n"
        "H   3.300  1.900  0.000\n"
        "H   3.300  1.300  0.800\n"
        "O   2.900 -1.500  0.000\n"
        "H   3.500 -2.100  0.000\n"
        "H   3.500 -1.500 -0.800\n";
    md_system_t sys;
    md_system_state_t st;
    ASSERT_TRUE(load_xyz(&sys, &st, text, NULL, alloc));

    md_hbond_params_t p = md_hbond_params_preset(MD_HBOND_PRESET_REALISTIC);
    p.max_ha = 2.6f;
    p.min_dha = 110.0f;
    md_hbond_desc_t desc = { .params = &p };
    md_hbond_set_t set;

    ASSERT_TRUE(md_hbond_compute(&set, &desc, &sys, &st, alloc));
    ASSERT_EQ(1, (int)set.count);
    EXPECT_EQ(3u, set.acceptor[0]);     // The closer one

    p.h_capacity = 2;
    ASSERT_TRUE(md_hbond_compute(&set, &desc, &sys, &st, alloc));
    ASSERT_EQ(2, (int)set.count);
    const float s0 = set.strength[0], s1 = set.strength[1];
    const float ratio = MD_MIN(s0, s1) / MD_MAX(s0, s1);

    p.bifurcation_tol = MD_MIN(1.0f, ratio + 0.05f);
    ASSERT_TRUE(md_hbond_compute(&set, &desc, &sys, &st, alloc));
    EXPECT_EQ(1, (int)set.count);

    p.bifurcation_tol = MD_MAX(0.0f, ratio - 0.05f);
    ASSERT_TRUE(md_hbond_compute(&set, &desc, &sys, &st, alloc));
    EXPECT_EQ(2, (int)set.count);
    md_vm_arena_destroy(alloc);
}

// A pyramidal NH3 has a free lone pair, a flattened one does not
UTEST(hbond, roles_planarity) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    const char* text =
        "8\n"
        "pyramidal and planar NH3\n"
        "N   0.000  0.000  0.000\n"
        "H   0.940  0.000 -0.380\n"
        "H  -0.470  0.814 -0.380\n"
        "H  -0.470 -0.814 -0.380\n"
        "N  10.000  0.000  0.000\n"
        "H  11.010  0.000  0.000\n"
        "H   9.495  0.875  0.000\n"
        "H   9.495 -0.875  0.000\n";
    md_system_t sys;
    md_system_state_t st;
    ASSERT_TRUE(load_xyz(&sys, &st, text, NULL, alloc));
    uint8_t role[8], cap[8];
    ASSERT_TRUE(md_hbond_perceive_roles(role, cap, &sys, &st, MD_HBOND_ROLES_DEFAULT));
    EXPECT_EQ(MD_HBOND_ROLE_DONOR | MD_HBOND_ROLE_ACCEPTOR, (int)role[0]);
    EXPECT_EQ(1, (int)cap[0]);
    EXPECT_EQ(MD_HBOND_ROLE_DONOR, (int)role[4]);
    EXPECT_EQ(0, (int)cap[4]);

    // Without coordinates the perceived chemistry decides, which takes a conjugated N for flat: a flat NH3, which has
    // nothing to conjugate with, is sp3 there and keeps its lone pair
    EXPECT_EQ(MD_HYBRIDIZATION_SP3, md_atom_hybridization(&sys.atom, 4));
    ASSERT_TRUE(md_hbond_perceive_roles(role, cap, &sys, NULL, MD_HBOND_ROLES_DEFAULT));
    EXPECT_EQ(MD_HBOND_ROLE_DONOR | MD_HBOND_ROLE_ACCEPTOR, (int)role[0]);
    EXPECT_EQ(MD_HBOND_ROLE_DONOR | MD_HBOND_ROLE_ACCEPTOR, (int)role[4]);

    // Every N and O
    ASSERT_TRUE(md_hbond_perceive_roles(role, cap, &sys, &st, MD_HBOND_ROLES_ALL_N_O));
    EXPECT_TRUE(role[4] & MD_HBOND_ROLE_ACCEPTOR);
    md_vm_arena_destroy(alloc);
}

// Without coordinates the N of an amide is sp2 by the perceived chemistry and does not accept, that of an amine does
UTEST(hbond, roles_from_chemistry) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    const char* text =
        "13\n"
        "formamide and methylamine\n"
        "C   0.000  0.000  0.000\n"
        "O   1.210  0.000  0.000\n"
        "N  -0.680  1.170  0.000\n"
        "H  -0.550 -0.950  0.000\n"
        "H  -1.690  1.170  0.000\n"
        "H  -0.170  2.040  0.000\n"
        "C  10.000  0.000  0.000\n"
        "N  11.470  0.000  0.000\n"
        "H   9.640  1.030  0.000\n"
        "H   9.640 -0.510  0.890\n"
        "H   9.640 -0.510 -0.890\n"
        "H  11.810 -0.950  0.000\n"
        "H  11.810  0.475  0.820\n";
    md_system_t sys;
    md_system_state_t st;
    ASSERT_TRUE(load_xyz(&sys, &st, text, NULL, alloc));
    ASSERT_EQ(11, (int)sys.bond.count);
    EXPECT_EQ(MD_HYBRIDIZATION_SP2, md_atom_hybridization(&sys.atom, 2));
    EXPECT_EQ(MD_HYBRIDIZATION_SP3, md_atom_hybridization(&sys.atom, 7));

    uint8_t role[13];
    ASSERT_TRUE(md_hbond_perceive_roles(role, NULL, &sys, NULL, MD_HBOND_ROLES_DEFAULT));
    EXPECT_EQ(MD_HBOND_ROLE_ACCEPTOR, (int)role[1]);                          // O=C
    EXPECT_EQ(MD_HBOND_ROLE_DONOR, (int)role[2]);                             // Amide N
    EXPECT_EQ(MD_HBOND_ROLE_DONOR | MD_HBOND_ROLE_ACCEPTOR, (int)role[7]);    // Amine N

    // The geometry gives the same here
    ASSERT_TRUE(md_hbond_perceive_roles(role, NULL, &sys, &st, MD_HBOND_ROLES_DEFAULT));
    EXPECT_EQ(MD_HBOND_ROLE_DONOR, (int)role[2]);
    EXPECT_EQ(MD_HBOND_ROLE_DONOR | MD_HBOND_ROLE_ACCEPTOR, (int)role[7]);
    md_vm_arena_destroy(alloc);
}

UTEST(hbond, no_hydrogens) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_pdb_system_init_from_file(&sys, &st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/1k4r.pdb"), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    md_hbond_query_t q;
    ASSERT_TRUE(md_hbond_query_init(&q, NULL, &sys, alloc));
    EXPECT_EQ(0, (int)q.num_donors);
    EXPECT_TRUE(q.flags & MD_HBOND_FLAG_NO_HYDROGENS);
    md_hbond_set_t set;
    ASSERT_TRUE(md_hbond_query_eval(&set, &q, &st, alloc));
    EXPECT_EQ(0, (int)set.count);
    EXPECT_TRUE(set.flags & MD_HBOND_FLAG_NO_HYDROGENS);

    // Without hydrogens the standard residues still get their acceptors right: no backbone N
    for (size_t k = 0; k < q.num_acceptors; ++k) {
        const uint32_t a = q.acceptor[k];
        if (md_system_atom_residue_kind(&sys, a) == MD_RESIDUE_KIND_AMINO_ACID) {
            EXPECT_FALSE(md_str_eq_cstr(md_str_trim(md_atom_name(&sys.atom, a)), "N"));
        }
    }
    md_vm_arena_destroy(alloc);
}

UTEST(hbond, invalid_params) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys;
    md_system_state_t st;
    ASSERT_TRUE(load_xyz(&sys, &st, water_dimer, NULL, alloc));
    md_hbond_query_t q;
    md_hbond_params_t p = { 0 };       // No distance gate
    md_hbond_desc_t desc = { .params = &p };
    EXPECT_FALSE(md_hbond_query_init(&q, &desc, &sys, alloc));
    p.max_ha = 2.5f;
    p.min_dha = 200.0f;
    EXPECT_FALSE(md_hbond_query_init(&q, &desc, &sys, alloc));
    p.min_dha = 120.0f;
    EXPECT_TRUE(md_hbond_query_init(&q, &desc, &sys, alloc));
    md_hbond_query_free(&q);
    md_vm_arena_destroy(alloc);
}

// ### ROLES OF REAL SYSTEMS ###

UTEST_F(hbond, roles_protein) {
    const md_system_t* sys = &utest_fixture->centered;
    const size_t N = sys->atom.count;
    md_allocator_i* alloc = utest_fixture->alloc;
    uint8_t* role = md_alloc(alloc, N);
    uint8_t* cap  = md_alloc(alloc, N);
    ASSERT_TRUE(md_hbond_perceive_roles(role, cap, sys, &utest_fixture->centered_state, MD_HBOND_ROLES_DEFAULT));

    size_t his_free_n = 0, his_acc = 0, lys_nz_donor = 0, bb_o = 0, bb_o_acc = 0;
    for (size_t c = 0; c < sys->residue.count; ++c) {
        const md_str_t res = md_str_trim(md_system_residue_name(sys, c));
        const md_urange_t r = md_system_residue_atom_range(sys, c);
        for (uint32_t i = r.beg; i < r.end; ++i) {
            const md_atomic_number_t z = md_atom_atomic_number(&sys->atom, i);
            const md_str_t name = md_str_trim(md_atom_name(&sys->atom, i));
            const bool amino = md_system_residue_kind(sys, c) == MD_RESIDUE_KIND_AMINO_ACID;
            if (amino && z == MD_Z_N) {
                int nh = 0;
                md_bond_iter_t it = md_bond_iter(&sys->bond, i);
                while (md_bond_iter_has_next(&it)) { nh += md_atom_atomic_number(&sys->atom, md_bond_iter_atom_index(&it)) == MD_Z_H; md_bond_iter_next(&it); }
                const bool his_ring = md_str_eq_cstr(res, "HIS") && (md_str_eq_cstr(name, "ND1") || md_str_eq_cstr(name, "NE2"));
                if (role[i] & MD_HBOND_ROLE_ACCEPTOR) {
                    // The only protein N with a free lone pair is the unprotonated ring N of histidine
                    EXPECT_TRUE(his_ring && nh == 0);
                    his_acc += 1;
                }
                if (his_ring && nh == 0) his_free_n += 1;
                if (md_str_eq_cstr(res, "LYS") && md_str_eq_cstr(name, "NZ") && (role[i] & MD_HBOND_ROLE_DONOR)) lys_nz_donor += 1;
                EXPECT_EQ(nh > 0, (role[i] & MD_HBOND_ROLE_DONOR) != 0);
            }
            if (amino && z == MD_Z_O && md_str_eq_cstr(name, "O")) {
                bb_o += 1;
                if ((role[i] & MD_HBOND_ROLE_ACCEPTOR) && cap[i] == 2) bb_o_acc += 1;
            }
        }
    }
    EXPECT_GT(his_free_n, (size_t)0);
    EXPECT_EQ(his_free_n, his_acc);
    EXPECT_GT(lys_nz_donor, (size_t)0);
    EXPECT_GT(bb_o, (size_t)0);
    EXPECT_EQ(bb_o, bb_o_acc);
}

UTEST_F(hbond, roles_water) {
    const md_system_t* sys = &utest_fixture->npt;
    const size_t N = sys->atom.count;
    uint8_t* role = md_alloc(utest_fixture->alloc, N);
    uint8_t* cap  = md_alloc(utest_fixture->alloc, N);
    ASSERT_TRUE(md_hbond_perceive_roles(role, cap, sys, &utest_fixture->npt_state, MD_HBOND_ROLES_DEFAULT));
    size_t water_o = 0;
    for (size_t c = 0; c < sys->residue.count; ++c) {
        if (!md_str_eq_cstr(md_str_trim(md_system_residue_name(sys, c)), "SOL")) continue;
        const md_urange_t r = md_system_residue_atom_range(sys, c);
        for (uint32_t i = r.beg; i < r.end; ++i) {
            if (md_atom_atomic_number(&sys->atom, i) != MD_Z_O) continue;
            EXPECT_EQ(MD_HBOND_ROLE_DONOR | MD_HBOND_ROLE_ACCEPTOR, (int)role[i]);
            EXPECT_EQ(2, (int)cap[i]);
            water_o += 1;
        }
    }
    EXPECT_GT(water_o, (size_t)1000);
}

UTEST(hbond, roles_nucleic) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(2));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_gro_system_init_from_file(&sys, &st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/nucl-dna.gro"), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    const size_t N = sys.atom.count;
    uint8_t* role = md_alloc(alloc, N);
    ASSERT_TRUE(md_hbond_perceive_roles(role, NULL, &sys, &st, MD_HBOND_ROLES_DEFAULT));

    // The N acceptors of each base and nothing else: A N1 N3 N7, G N3 N7, C N3, T none
    size_t checked = 0;
    for (size_t c = 0; c < sys.residue.count; ++c) {
        const md_str_t res = md_str_trim(md_system_residue_name(&sys, c));
        if (res.len < 2 || res.ptr[0] != 'D') continue;
        const char base = res.ptr[1];
        const md_urange_t r = md_system_residue_atom_range(&sys, c);
        for (uint32_t i = r.beg; i < r.end; ++i) {
            if (md_atom_atomic_number(&sys.atom, i) != MD_Z_N) continue;
            const md_str_t name = md_str_trim(md_atom_name(&sys.atom, i));
            bool expect = false;
            switch (base) {
            case 'A': expect = md_str_eq_cstr(name, "N1") || md_str_eq_cstr(name, "N3") || md_str_eq_cstr(name, "N7"); break;
            case 'G': expect = md_str_eq_cstr(name, "N3") || md_str_eq_cstr(name, "N7"); break;
            case 'C': expect = md_str_eq_cstr(name, "N3"); break;
            default:  expect = false; break;
            }
            EXPECT_EQ(expect, (role[i] & MD_HBOND_ROLE_ACCEPTOR) != 0);
            checked += 1;
        }
    }
    EXPECT_GT(checked, (size_t)1000);
    md_vm_arena_destroy(alloc);
}

UTEST_F(hbond, roles_halide) {
    const md_system_t* sys = &utest_fixture->npt;
    md_hbond_query_t q;
    ASSERT_TRUE(md_hbond_query_init(&q, NULL, sys, utest_fixture->alloc));
    size_t num_cl = 0;
    for (size_t k = 0; k < q.num_acceptors; ++k) {
        if (md_atom_atomic_number(&sys->atom, q.acceptor[k]) == MD_Z_Cl) {
            EXPECT_EQ(MD_HBOND_CAPACITY_NO_LIMIT, (int)q.acceptor_cap[k]);
            num_cl += 1;
        }
    }
    EXPECT_GT(num_cl, (size_t)0);

    // A chloride in water takes several bonds
    md_hbond_set_t set;
    ASSERT_TRUE(md_hbond_query_eval(&set, &q, &utest_fixture->npt_state, utest_fixture->alloc));
    int max_per_cl = 0;
    for (size_t k = 0; k < set.count; ) {
        size_t n = 0;
        const uint32_t a = set.acceptor[k];
        for (size_t m = 0; m < set.count; ++m) n += set.acceptor[m] == a;
        if (md_atom_atomic_number(&sys->atom, a) == MD_Z_Cl) max_per_cl = MD_MAX(max_per_cl, (int)n);
        ++k;
    }
    EXPECT_GE(max_per_cl, 3);
}

// ### AGAINST A BRUTE FORCE REFERENCE ###

static void check_preset_against_reference(int* utest_result, const md_system_t* sys, const md_system_state_t* st, md_hbond_params_t params, md_allocator_i* alloc) {
    // The reference has no competition
    params.h_capacity = 0;
    params.acc_capacity_mode = MD_HBOND_CAPACITY_UNLIMITED;
    md_hbond_desc_t desc = { .params = &params };
    md_hbond_query_t q;
    ASSERT_TRUE(md_hbond_query_init(&q, &desc, sys, alloc));
    md_hbond_set_t set;
    ASSERT_TRUE(md_hbond_query_eval(&set, &q, st, alloc));
    EXPECT_TRUE(set_is_sorted_by_key(&set));

    // Every third donor keeps the brute force affordable and still covers thousands of bonds
    const size_t stride = 3;
    uint8_t* covered_h = md_alloc(alloc, sys->atom.count);
    memset(covered_h, 0, sys->atom.count);
    for (size_t k = 0; k < q.num_donors; k += stride) covered_h[q.donor_h[k]] = 1;

    md_array(uint64_t) pass = 0;
    md_array(uint64_t) border = 0;
    reference_hbonds(&pass, &border, &q, sys, st, stride, alloc);
    EXPECT_GT(md_array_size(pass), (size_t)100);
    EXPECT_TRUE(matches_reference(&set, covered_h, pass, md_array_size(pass), border, md_array_size(border)));
}

UTEST_F(hbond, reference_triclinic) {
    for (int pr = 0; pr < MD_HBOND_PRESET_COUNT; ++pr) {
        check_preset_against_reference(utest_result, &utest_fixture->npt, &utest_fixture->npt_state, md_hbond_params_preset((md_hbond_preset_t)pr), utest_fixture->alloc);
    }
}

UTEST_F(hbond, reference_sulfur_fluorine) {
    md_hbond_params_t p = md_hbond_params_preset(MD_HBOND_PRESET_REALISTIC);
    p.roles |= MD_HBOND_ROLES_SULFUR | MD_HBOND_ROLES_FLUORINE;
    p.exclude_bonds = 5;
    p.max_da = 3.3f;
    check_preset_against_reference(utest_result, &utest_fixture->npt, &utest_fixture->npt_state, p, utest_fixture->alloc);
}

// ### COMPETITION ###

UTEST_F(hbond, competition_invariants) {
    const md_system_t* sys = &utest_fixture->npt;
    md_allocator_i* alloc = utest_fixture->alloc;
    md_hbond_params_t p = md_hbond_params_preset(MD_HBOND_PRESET_REALISTIC);
    md_hbond_desc_t desc = { .params = &p };
    md_hbond_query_t q;
    ASSERT_TRUE(md_hbond_query_init(&q, &desc, sys, alloc));
    md_hbond_set_t capped;
    ASSERT_TRUE(md_hbond_query_eval(&capped, &q, &utest_fixture->npt_state, alloc));

    md_hbond_params_t p_all = p;
    p_all.h_capacity = 0;
    p_all.acc_capacity_mode = MD_HBOND_CAPACITY_UNLIMITED;
    md_hbond_desc_t desc_all = { .params = &p_all };
    md_hbond_set_t all;
    ASSERT_TRUE(md_hbond_compute(&all, &desc_all, sys, &utest_fixture->npt_state, alloc));
    EXPECT_GT(capped.count, (size_t)100);
    EXPECT_LE(capped.count, all.count);

    md_array(uint64_t) keys = 0;
    for (size_t k = 0; k < all.count; ++k) md_array_push(keys, hb_key(all.hydrogen[k], all.acceptor[k]), alloc);
    for (size_t k = 0; k < capped.count; ++k) {
        EXPECT_TRUE(contains_u64(keys, md_array_size(keys), hb_key(capped.hydrogen[k], capped.acceptor[k])));
        if (k) EXPECT_NE(capped.hydrogen[k - 1], capped.hydrogen[k]);   // One bond per hydrogen
    }
    // No acceptor beyond its lone pairs
    for (size_t j = 0; j < q.num_acceptors; ++j) {
        if (q.acceptor_cap[j] == MD_HBOND_CAPACITY_NO_LIMIT) continue;
        int n = 0;
        for (size_t k = 0; k < capped.count; ++k) n += capped.acceptor[k] == q.acceptor[j];
        EXPECT_LE(n, (int)q.acceptor_cap[j]);
    }
}

// Every N and O as acceptor through the override equals the ALL_N_O roles
UTEST_F(hbond, role_override) {
    const md_system_t* sys = &utest_fixture->npt;
    md_allocator_i* alloc = utest_fixture->alloc;
    md_bitmask_t n_o_mask = md_bitmask_create(0, (uint32_t)sys->atom.count, alloc);
    for (size_t i = 0; i < sys->atom.count; ++i) {
        const md_atomic_number_t z = md_atom_atomic_number(&sys->atom, i);
        if (z == MD_Z_N || z == MD_Z_O) md_bitmask_set_bit(&n_o_mask, (uint32_t)i);
    }
    const md_bitset_t n_o = md_bitmask_view(&n_o_mask);
    md_hbond_params_t p = md_hbond_params_preset(MD_HBOND_PRESET_MDTRAJ);
    md_hbond_desc_t desc = { .params = &p };
    md_hbond_set_t ref;
    ASSERT_TRUE(md_hbond_compute(&ref, &desc, sys, &utest_fixture->npt_state, alloc));

    p.roles = MD_HBOND_ROLES_DEFAULT;
    desc.acceptors = &n_o;
    md_hbond_set_t set;
    ASSERT_TRUE(md_hbond_compute(&set, &desc, sys, &utest_fixture->npt_state, alloc));
    ASSERT_EQ(ref.count, set.count);
    for (size_t k = 0; k < set.count; ++k) {
        EXPECT_EQ(ref.hydrogen[k], set.hydrogen[k]);
        EXPECT_EQ(ref.acceptor[k], set.acceptor[k]);
    }
}

// ### SELECTIONS ###

static void check_selection_independent(int* utest_result, const md_system_t* sys, const md_system_state_t* st, const md_bitset_t* a, const md_bitset_t* b, md_allocator_i* alloc) {
    md_hbond_set_t full;
    ASSERT_TRUE(md_hbond_compute(&full, NULL, sys, st, alloc));
    md_hbond_desc_t desc = { .set_a = a, .set_b = b };
    md_hbond_set_t sel;
    ASSERT_TRUE(md_hbond_compute(&sel, &desc, sys, st, alloc));
    EXPECT_TRUE(sel.flags & MD_HBOND_FLAG_SELECTION);

    // The bonds of the full system which the selection reports
    size_t expected = 0, m = 0;
    bool same = true;
    for (size_t k = 0; k < full.count; ++k) {
        const bool da = md_bitset_test(*a, full.donor[k]) || md_bitset_test(*a, full.hydrogen[k]);
        const bool aa = md_bitset_test(*a, full.acceptor[k]);
        bool keep;
        if (b) {
            const bool db = md_bitset_test(*b, full.donor[k]) || md_bitset_test(*b, full.hydrogen[k]);
            const bool ab = md_bitset_test(*b, full.acceptor[k]);
            keep = (da && ab) || (db && aa);
        } else {
            keep = da && aa;
        }
        if (!keep) continue;
        expected += 1;
        if (m < sel.count && sel.hydrogen[m] == full.hydrogen[k] && sel.acceptor[m] == full.acceptor[k] && sel.strength[m] == full.strength[k]) {
            m += 1;
        } else {
            same = false;
        }
    }
    EXPECT_GT(expected, (size_t)0);
    EXPECT_EQ(expected, sel.count);
    EXPECT_TRUE(same);
}

UTEST_F(hbond, selection_between) {
    md_allocator_i* alloc = utest_fixture->alloc;
    const md_system_t* sys = &utest_fixture->centered;
    // A few residues against the rest: a small selection, which exercises the shell of competitors
    md_bitset_t few  = residue_set(sys, NULL, 60, alloc);
    md_bitset_t rest = md_bitset_not(few, 0, (uint32_t)sys->atom.count, alloc);
    check_selection_independent(utest_result, sys, &utest_fixture->centered_state, &few, &rest, alloc);
    // Within a small selection
    check_selection_independent(utest_result, sys, &utest_fixture->centered_state, &few, NULL, alloc);
    // Within most of the system
    check_selection_independent(utest_result, sys, &utest_fixture->centered_state, &rest, NULL, alloc);
}

UTEST_F(hbond, selection_ligand) {
    md_allocator_i* alloc = utest_fixture->alloc;
    const md_system_t* sys = &utest_fixture->npt;
    md_bitset_t lys = residue_set(sys, "LYS", 1000, alloc);
    md_bitset_t sol = residue_set(sys, "SOL", 100000, alloc);
    check_selection_independent(utest_result, sys, &utest_fixture->npt_state, &lys, &sol, alloc);
}

// A hydrogen of the selection between two acceptors: the stronger outside the selection, the weaker inside. With one
// bond per hydrogen the full system bonds it to the outside acceptor, so the selection must report nothing, not the
// weaker bond that would win if the competitor were ignored. Distant waters make the selection a small part of the
// system, which is when the shell of competitors is built rather than the whole system taken.
UTEST(hbond, selection_competitor_outside) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    char text[8192];
    int len = 0;
    const int num_far = 20;
    len += snprintf(text + len, sizeof(text) - len, "%d\ncompetitor outside the selection\n", 9 + 3 * num_far);
    len += snprintf(text + len, sizeof(text) - len,
        "O   0.000  0.000  0.000\n"
        "H   0.957  0.000  0.000\n"
        "H  -0.240  0.927  0.000\n"
        "O   2.700  1.300  0.000\n"     // Stronger, outside the selection
        "H   3.300  1.900  0.000\n"
        "H   3.300  1.300  0.800\n"
        "O   2.900 -1.500  0.000\n"     // Weaker, inside
        "H   3.500 -2.100  0.000\n"
        "H   3.500 -1.500 -0.800\n");
    for (int w = 0; w < num_far; ++w) {
        const float x = 30.0f + 6.0f * (float)(w % 5), y = 30.0f + 6.0f * (float)(w / 5);
        len += snprintf(text + len, sizeof(text) - len, "O %.3f %.3f 0.000\nH %.3f %.3f 0.000\nH %.3f %.3f 0.000\n", x, y, x + 0.957f, y, x - 0.240f, y + 0.927f);
    }
    md_system_t sys;
    md_system_state_t st;
    ASSERT_TRUE(load_xyz(&sys, &st, text, NULL, alloc));

    md_hbond_params_t p = md_hbond_params_preset(MD_HBOND_PRESET_REALISTIC);
    p.max_ha = 2.6f;
    p.min_dha = 110.0f;
    md_hbond_desc_t desc = { .params = &p };
    md_hbond_set_t full;
    ASSERT_TRUE(md_hbond_compute(&full, &desc, &sys, &st, alloc));
    ASSERT_EQ(1, (int)full.count);
    EXPECT_EQ(3u, full.acceptor[0]);

    const md_bitset_t sel = md_bitset_or(md_bitset_range(0, 3), md_bitset_range(6, 9), alloc);
    desc.set_a = &sel;
    md_hbond_set_t set;
    ASSERT_TRUE(md_hbond_compute(&set, &desc, &sys, &st, alloc));
    EXPECT_EQ(0, (int)set.count);
    md_vm_arena_destroy(alloc);
}

// A chain of two conflicts. The selection's hydrogen H1 prefers acceptor A2 (outside) over A1 (inside), but A2 takes one
// bond only and a third hydrogen H3, further than one search radius from the selection, bonds to it more strongly.
// So in the full system H1 bonds to A1. Getting that right for the selection needs H3, a competitor's competitor.
UTEST(hbond, selection_competitor_chain) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    char text[8192];
    int len = 0;
    const int num_far = 20;
    len += snprintf(text + len, sizeof(text) - len, "%d\ncompetitor of a competitor\n", 12 + 3 * num_far);
    len += snprintf(text + len, sizeof(text) - len,
        "O   0.000  0.000  0.000\n"     // 0: W1, H1 = 1 in the selection
        "H   0.957  0.000  0.000\n"
        "H  -0.240  0.927  0.000\n"
        "O   2.750  0.900  0.000\n"     // 3: A2, outside
        "H   3.707  0.900  0.000\n"
        "H   2.990  0.900  0.927\n"
        "O   2.600 -1.500  0.000\n"     // 6: A1, in the selection
        "H   2.600 -2.457  0.000\n"
        "H   2.600 -1.740  0.927\n"
        "O   2.750  3.700  0.000\n"     // 9: W4, H3 = 10 points straight at A2
        "H   2.750  2.743  0.000\n"
        "H   3.677  3.940  0.000\n");
    for (int w = 0; w < num_far; ++w) {
        const float x = 30.0f + 6.0f * (float)(w % 5), y = 30.0f + 6.0f * (float)(w / 5);
        len += snprintf(text + len, sizeof(text) - len, "O %.3f %.3f 0.000\nH %.3f %.3f 0.000\nH %.3f %.3f 0.000\n", x, y, x + 0.957f, y, x - 0.240f, y + 0.927f);
    }
    md_system_t sys;
    md_system_state_t st;
    ASSERT_TRUE(load_xyz(&sys, &st, text, NULL, alloc));

    md_hbond_params_t p = md_hbond_params_preset(MD_HBOND_PRESET_REALISTIC);
    p.max_ha = 2.6f;
    p.min_dha = 110.0f;
    p.min_xah = 0.0f;
    p.acc_capacity_mode = MD_HBOND_CAPACITY_FIXED;
    p.acc_capacity_fixed = 1;
    md_hbond_desc_t desc = { .params = &p };
    md_hbond_set_t full;
    ASSERT_TRUE(md_hbond_compute(&full, &desc, &sys, &st, alloc));
    ASSERT_EQ(2, (int)full.count);
    EXPECT_EQ(1u, full.hydrogen[0]);
    EXPECT_EQ(6u, full.acceptor[0]);
    EXPECT_EQ(10u, full.hydrogen[1]);
    EXPECT_EQ(3u, full.acceptor[1]);

    const md_bitset_t sel = md_bitset_or(md_bitset_range(0, 3), md_bitset_range(6, 9), alloc);
    desc.set_a = &sel;
    md_hbond_set_t set;
    ASSERT_TRUE(md_hbond_compute(&set, &desc, &sys, &st, alloc));
    ASSERT_EQ(1, (int)set.count);
    EXPECT_EQ(1u, set.hydrogen[0]);
    EXPECT_EQ(6u, set.acceptor[0]);
    md_vm_arena_destroy(alloc);
}

// Aggressive competition (loose geometry, one bond per hydrogen and per acceptor) creates many conflicts; random
// selections must still report exactly the bonds of the full system.
UTEST_F(hbond, selection_heavy_competition) {
    md_allocator_i* alloc = utest_fixture->alloc;
    const md_system_t* sys = &utest_fixture->npt;
    const md_system_state_t* st = &utest_fixture->npt_state;
    md_hbond_params_t p = md_hbond_params_preset(MD_HBOND_PRESET_REALISTIC);
    p.max_ha = 3.0f;
    p.min_dha = 100.0f;
    p.min_xah = 0.0f;
    p.acc_capacity_mode = MD_HBOND_CAPACITY_FIXED;
    p.acc_capacity_fixed = 1;
    md_hbond_desc_t desc = { .params = &p };
    md_hbond_set_t full;
    ASSERT_TRUE(md_hbond_compute(&full, &desc, sys, st, alloc));

    uint32_t seed = 12345;
    for (int round = 0; round < 8; ++round) {
        // About 5% of the residues
        md_bitmask_t sel_mask = md_bitmask_create(0, (uint32_t)sys->atom.count, alloc);
        for (size_t c = 0; c < sys->residue.count; ++c) {
            seed = seed * 1664525u + 1013904223u;
            if ((seed >> 24) < 13) {
                const md_urange_t r = md_system_residue_atom_range(sys, c);
                md_bitmask_set_range(&sel_mask, r.beg, r.end);
            }
        }
        const md_bitset_t sel = md_bitmask_view(&sel_mask);
        desc.set_a = &sel;
        md_hbond_set_t set;
        ASSERT_TRUE(md_hbond_compute(&set, &desc, sys, st, alloc));
        size_t expected = 0, m = 0;
        bool same = true;
        for (size_t k = 0; k < full.count; ++k) {
            const bool d_in = md_bitset_test(sel, full.donor[k]) || md_bitset_test(sel, full.hydrogen[k]);
            if (!(d_in && md_bitset_test(sel, full.acceptor[k]))) continue;
            expected += 1;
            if (m < set.count && set.hydrogen[m] == full.hydrogen[k] && set.acceptor[m] == full.acceptor[k]) m += 1;
            else same = false;
        }
        EXPECT_EQ(expected, set.count);
        EXPECT_TRUE(same);
    }
}

// Two molecules between which there would be a bond, had one of them not a stronger one elsewhere, in a box large enough
// that what competes with them is a small part of it. Only the shell around them is looked at, and every competitor has to
// be in it: one missed, and the bond that loses in the full system is reported. Pairs from all over the box, so across its
// boundary too.
UTEST_F(hbond, selection_shell_of_competitors) {
    md_allocator_i* alloc = utest_fixture->alloc;
    const md_system_t* sys = &utest_fixture->centered;
    const md_system_state_t* st = &utest_fixture->centered_state;
    md_hbond_params_t p = md_hbond_params_preset(MD_HBOND_PRESET_REALISTIC);
    p.max_ha = 3.0f;
    p.min_dha = 100.0f;
    p.min_xah = 0.0f;
    p.acc_capacity_mode = MD_HBOND_CAPACITY_FIXED;
    p.acc_capacity_fixed = 1;
    md_hbond_desc_t desc = { .params = &p };
    md_hbond_set_t full;
    ASSERT_TRUE(md_hbond_compute(&full, &desc, sys, st, alloc));

    md_hbond_params_t p_all = p;
    p_all.h_capacity = 0;
    p_all.acc_capacity_mode = MD_HBOND_CAPACITY_UNLIMITED;
    md_hbond_desc_t desc_all = { .params = &p_all };
    md_hbond_set_t all;
    ASSERT_TRUE(md_hbond_compute(&all, &desc_all, sys, st, alloc));

    // The pairs which lose. Both sets are in the order of the hydrogen and then the acceptor
    md_array(uint32_t) lost = 0;
    size_t f = 0;
    for (size_t k = 0; k < all.count; ++k) {
        if (f < full.count && full.hydrogen[f] == all.hydrogen[k] && full.acceptor[f] == all.acceptor[k]) f += 1;
        else md_array_push(lost, (uint32_t)k, alloc);
    }
    ASSERT_EQ(full.count, f);
    const size_t num_lost = md_array_size(lost);
    ASSERT_GT(num_lost, (size_t)1000);

    size_t num_wrong = 0;
    for (size_t l = 0; l < num_lost; l += num_lost / 100) {
        const md_residue_idx_t rd = md_system_residue_find_by_atom_idx(sys, all.donor[lost[l]]);
        const md_residue_idx_t ra = md_system_residue_find_by_atom_idx(sys, all.acceptor[lost[l]]);
        ASSERT_TRUE(rd >= 0 && ra >= 0);
        const md_urange_t d = md_system_residue_atom_range(sys, rd), a = md_system_residue_atom_range(sys, ra);
        const md_bitset_t sel = md_bitset_or(md_bitset_range(d.beg, d.end), md_bitset_range(a.beg, a.end), alloc);
        desc.set_a = &sel;
        md_hbond_set_t set;
        ASSERT_TRUE(md_hbond_compute(&set, &desc, sys, st, alloc));

        size_t m = 0;
        bool same = true;
        for (size_t k = 0; k < full.count; ++k) {
            if (!(md_bitset_test(sel, full.donor[k]) && md_bitset_test(sel, full.acceptor[k]))) continue;
            if (m < set.count && set.hydrogen[m] == full.hydrogen[k] && set.acceptor[m] == full.acceptor[k]) m += 1;
            else same = false;
        }
        num_wrong += !same || m != set.count;
    }
    EXPECT_EQ(0u, num_wrong);
}

// ### DETERMINISM ###

UTEST_F(hbond, deterministic) {
    md_allocator_i* alloc = utest_fixture->alloc;
    md_hbond_query_t q;
    ASSERT_TRUE(md_hbond_query_init(&q, NULL, &utest_fixture->npt, alloc));
    md_hbond_set_t a, b;
    ASSERT_TRUE(md_hbond_query_eval(&a, &q, &utest_fixture->npt_state, alloc));
    ASSERT_TRUE(md_hbond_query_eval(&b, &q, &utest_fixture->npt_state, alloc));
    ASSERT_EQ(a.count, b.count);
    EXPECT_TRUE(set_is_sorted_by_key(&a));
    EXPECT_EQ(0, memcmp(a.hydrogen, b.hydrogen, sizeof(uint32_t) * a.count));
    EXPECT_EQ(0, memcmp(a.acceptor, b.acceptor, sizeof(uint32_t) * a.count));
    EXPECT_EQ(0, memcmp(a.strength, b.strength, sizeof(float) * a.count));
    md_hbond_set_free(&a);
    md_hbond_set_free(&b);
    md_hbond_query_free(&q);
}

UTEST_F(hbond, state_mismatch) {
    md_hbond_query_t q;
    ASSERT_TRUE(md_hbond_query_init(&q, NULL, &utest_fixture->npt, utest_fixture->alloc));
    md_hbond_set_t set;
    EXPECT_FALSE(md_hbond_query_eval(&set, &q, &utest_fixture->centered_state, utest_fixture->alloc));
}
