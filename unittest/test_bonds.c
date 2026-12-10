#include "utest.h"
#include <md_io.h>

// Covalent and coordination bond inference: against force field topologies, on structures that clash, at metal sites

#include <md_system.h>
#include <md_gro.h>
#include <md_pdb.h>
#include <md_mmcif.h>
#include <md_tpr.h>
#include <md_lammps.h>
#include <md_infer.h>
#include <core/md_geom.h>
#include <md_xyz.h>

#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_str.h>
#include <core/md_path.h>
#include <core/md_vec_math.h>

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

static inline uint64_t pair_key(md_atom_pair_t p) {
    const uint32_t a = (uint32_t)MD_MIN(p.idx[0], p.idx[1]);
    const uint32_t b = (uint32_t)MD_MAX(p.idx[0], p.idx[1]);
    return ((uint64_t)a << 32) | b;
}

static int compare_u64(const void* a, const void* b) {
    const uint64_t x = *(const uint64_t*)a, y = *(const uint64_t*)b;
    return (x > y) - (x < y);
}

// Bonds given of the system (from its topology) against what inference finds from the coordinates alone
static void expect_inference_matches_topology(int* utest_result, const md_system_t* sys, const md_system_state_t* st, md_allocator_i* alloc) {
    const size_t n = md_bond_list_count(&sys->given_bond);
    uint64_t* ref = md_alloc(alloc, sizeof(uint64_t) * (n + 1));
    for (size_t i = 0; i < n; ++i) ref[i] = pair_key(sys->given_bond.pairs[i]);
    qsort(ref, n, sizeof(uint64_t), compare_u64);

    md_bond_list_t inferred = { 0 };
    md_bond_infer(&inferred, sys, st, alloc, NULL);
    ASSERT_EQ(n, md_bond_list_count(&inferred));
    uint64_t* inf = md_alloc(alloc, sizeof(uint64_t) * (n + 1));
    for (size_t i = 0; i < n; ++i) inf[i] = pair_key(inferred.pairs[i]);
    qsort(inf, n, sizeof(uint64_t), compare_u64);
    EXPECT_EQ(0, memcmp(ref, inf, sizeof(uint64_t) * n));
}

UTEST(bonds, topology_tpr) {
    const char* files[] = { MD_UNITTEST_DATA_DIR "/tpr/peptide_tip3p.tpr", MD_UNITTEST_DATA_DIR "/tpr/peptide_tip4p.tpr" };
    for (size_t f = 0; f < MD_COUNTOF(files); ++f) {
        md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
        md_system_t sys = { .alloc = alloc };
        md_system_state_t st = { .alloc = alloc };
        ASSERT_TRUE(md_tpr_system_init_from_file(&sys, &st, md_str_from_cstr(files[f]), NULL));
        expect_inference_matches_topology(utest_result, &sys, &st, alloc);
        md_vm_arena_destroy(alloc);
    }
}

// The initial configuration of this system has hundreds of atoms of different molecules closer than 1 Å. Without a
// limit on the bonds per atom, inference joins them (900 bonds too many, hydrogens with two or three bonds).
UTEST(bonds, clashing_molecules) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_lammps_system_init_from_file(&sys, &st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/Water_Ethane_Cubic_Init.data"), NULL));
    EXPECT_TRUE(md_bond_list_count(&sys.given_bond) > 0 && md_bond_origin(sys.given_bond.flags[0]) == MD_BOND_ORIGIN_TOPOLOGY);
    expect_inference_matches_topology(utest_result, &sys, &st, alloc);
    md_vm_arena_destroy(alloc);
}

// Acetate with Mg at 2.08 Å from one oxygen and Na at 2.40 Å from the other, a water 2.10 Å from the Mg, and two
// Cu 2.45 Å apart
static const char metal_site_pdb[] =
    "HETATM    1  C1  ACT A   1       0.000   0.000   0.000  1.00  0.00           C\n"
    "HETATM    2  C2  ACT A   1       1.520   0.000   0.000  1.00  0.00           C\n"
    "HETATM    3  O1  ACT A   1       2.150   1.080   0.000  1.00  0.00           O\n"
    "HETATM    4  O2  ACT A   1       2.150  -1.080   0.000  1.00  0.00           O\n"
    "HETATM    5  MG  MG  A   2       3.198   2.877   0.000  1.00  0.00          MG\n"
    "HETATM    6  NA  NA  A   3       3.359  -3.153   0.000  1.00  0.00          NA\n"
    "HETATM    7  O   HOH A   4       3.198   4.977   0.000  1.00  0.00           O\n"
    "HETATM    8  H1  HOH A   4       3.958   5.567   0.000  1.00  0.00           H\n"
    "HETATM    9  H2  HOH A   4       2.438   5.567   0.000  1.00  0.00           H\n"
    "HETATM   10  CU  CU  A   5      20.000   0.000   0.000  1.00  0.00          CU\n"
    "HETATM   11  CU  CU  A   6      22.450   0.000   0.000  1.00  0.00          CU\n"
    "END\n";

static bool has_bond(const md_system_t* sys, int a, int b, md_bond_flags_t* out_flags) {
    const md_bond_idx_t bi = md_system_bond_find(sys, a, b);
    if (bi < 0) return false;
    if (out_flags) *out_flags = md_bond_flags(&sys->bond, (md_bond_idx_t)(bi));
    return true;
}

UTEST(bonds, metal_coordination) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_pdb_system_init_from_str(&sys, &st, md_str_from_cstr(metal_site_pdb), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    md_bond_flags_t f = 0;

    // Acetate
    EXPECT_TRUE(has_bond(&sys, 0, 1, NULL));
    EXPECT_TRUE(has_bond(&sys, 1, 2, NULL));
    EXPECT_TRUE(has_bond(&sys, 1, 3, NULL));
    // Mg to the carboxylate: a coordination bond
    ASSERT_TRUE(has_bond(&sys, 2, 4, &f));
    EXPECT_EQ(MD_BOND_KIND_COORDINATE, md_bond_kind(f));
    EXPECT_EQ(MD_BOND_ORIGIN_INFERRED, md_bond_origin(f));
    // Na is a free ion: nothing
    EXPECT_EQ(0, (int)md_bond_conn_count(&sys.bond, 5));
    // Water is never bonded to a metal
    EXPECT_FALSE(has_bond(&sys, 4, 6, NULL));
    // Cu-Cu: a metal-metal bond, which is not coordination
    ASSERT_TRUE(has_bond(&sys, 9, 10, &f));
    EXPECT_EQ(MD_BOND_KIND_COVALENT, md_bond_kind(f));

    // A bond between a metal and a non-metal is coordination whatever its origin: the Mg-O bond as a topology gives it
    md_system_bonds_make_explicit(&sys);    // Changed by hand: explicit (md_bond_data_t, COMPACT)
    for (size_t b = 0; b < sys.bond.count; ++b) {
        sys.bond.explicit_flags[b] = md_bond_flags_set_origin(MD_BOND_FLAG_NONE, MD_BOND_ORIGIN_TOPOLOGY);
    }
    EXPECT_EQ(1, (int)md_system_infer_coordination(&sys));
    ASSERT_TRUE(has_bond(&sys, 2, 4, &f));
    EXPECT_EQ(MD_BOND_KIND_COORDINATE, md_bond_kind(f));
    EXPECT_EQ(MD_BOND_ORIGIN_TOPOLOGY, md_bond_origin(f));
    ASSERT_TRUE(has_bond(&sys, 9, 10, &f));
    EXPECT_EQ(MD_BOND_KIND_COVALENT, md_bond_kind(f));
    ASSERT_TRUE(has_bond(&sys, 1, 2, &f));
    EXPECT_EQ(MD_BOND_KIND_COVALENT, md_bond_kind(f));
    EXPECT_EQ(0, (int)md_system_infer_coordination(&sys));
    md_vm_arena_destroy(alloc);
}

// Metal sites of deposited structures: the four cysteines of the zinc fingers (Zn-S 2.4-2.7 Å in this cryo-EM
// model), Mg to the GTP phosphates
UTEST(bonds, metal_sites_deposited) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(2));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_mmcif_system_init_from_file(&sys, &st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/8g7u.cif"), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    int num_zn = 0;
    for (size_t i = 0; i < sys.atom.count; ++i) {
        if (md_atom_atomic_number(&sys.atom, i) != 30) continue;
        num_zn += 1;
        int num_s = 0;
        md_bond_iter_t it = md_bond_iter(&sys.bond, i);
        while (md_bond_iter_has_next(&it)) {
            if (md_bond_kind(md_bond_iter_bond_flags(&it)) == MD_BOND_KIND_COORDINATE && md_atom_atomic_number(&sys.atom, md_bond_iter_atom_index(&it)) == 16) num_s += 1;
            md_bond_iter_next(&it);
        }
        EXPECT_GE(num_s, 2);
    }
    EXPECT_EQ(2, num_zn);

    md_system_t tub = { .alloc = alloc };
    md_system_state_t tub_st = { .alloc = alloc };
    ASSERT_TRUE(md_pdb_system_init_from_file(&tub, &tub_st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/tubulin-A-B.pdb"), NULL));
    ASSERT_TRUE(md_system_infer(&tub, &tub_st, NULL));
    for (size_t i = 0; i < tub.atom.count; ++i) {
        if (md_atom_atomic_number(&tub.atom, i) == 12) {
            EXPECT_GE((int)md_bond_conn_count(&tub.bond, i), 2);
        }
    }
    md_vm_arena_destroy(alloc);
}

// The user's edits (md_system_t::bond_edit) of a range, which add a bond or remove one (MD_BOND_FLAG_INACTIVE)
static size_t edits_of(const md_system_t* sys, bool interaction, bool inactive) {
    size_t n = 0;
    for (size_t i = 0; i < md_bond_list_count(&sys->bond_edit); ++i) {
        const md_bond_flags_t f = sys->bond_edit.flags[i];
        n += md_bond_is_interaction(f) == interaction && ((f & MD_BOND_FLAG_INACTIVE) != 0) == inactive;
    }
    return n;
}

// Inferring the bonds again keeps the bonds a user added by hand
UTEST(bonds, reinference_keeps_user_bonds) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_pdb_system_init_from_file(&sys, &st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/tryptophan.pdb"), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    const size_t inferred = sys.bond.count;
    const int a = 0, b = (int)sys.atom.count - 1;
    ASSERT_FALSE(has_bond(&sys, a, b, NULL));
    md_system_bond_insert(&sys, a, b, md_bond_flags_set_origin(MD_BOND_FLAG_NONE, MD_BOND_ORIGIN_USER));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    md_bond_flags_t f = 0;
    EXPECT_TRUE(has_bond(&sys, a, b, &f));
    EXPECT_EQ(MD_BOND_ORIGIN_USER, md_bond_origin(f));
    EXPECT_EQ(inferred + 1, sys.bond.count);
    md_vm_arena_destroy(alloc);
}

// An inferred bond the user removes stays removed when the system is inferred again: inference is not certain
UTEST(bonds, reinference_keeps_removed_bonds) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_pdb_system_init_from_file(&sys, &st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/tryptophan.pdb"), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    const size_t inferred = sys.bond.count;
    ASSERT_GT(inferred, (size_t)0);
    const md_atom_pair_t pair = md_bond_pair(&sys.bond, (md_bond_idx_t)(0));
    const md_bond_flags_t flags = md_bond_flags(&sys.bond, (md_bond_idx_t)(0));
    ASSERT_EQ(MD_BOND_ORIGIN_INFERRED, md_bond_origin(flags));

    EXPECT_TRUE(md_system_bond_remove(&sys, pair.idx[0], pair.idx[1], flags));
    EXPECT_FALSE(md_system_bond_remove(&sys, pair.idx[1], pair.idx[0], flags));
    for (int k = 0; k < 2; ++k) {
        ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
        EXPECT_FALSE(has_bond(&sys, pair.idx[0], pair.idx[1], NULL));
        EXPECT_EQ(inferred - 1, sys.bond.count);
    }

    // Added again, it is the user's, whatever origin it is given
    EXPECT_TRUE(md_system_bond_insert(&sys, pair.idx[0], pair.idx[1], md_bond_flags_set_origin(MD_BOND_FLAG_NONE, MD_BOND_ORIGIN_FILE)));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    md_bond_flags_t f = 0;
    EXPECT_TRUE(has_bond(&sys, pair.idx[0], pair.idx[1], &f));
    EXPECT_EQ(MD_BOND_ORIGIN_USER, md_bond_origin(f));
    EXPECT_EQ(inferred, sys.bond.count);

    // Removed again, the user's goes, and what was removed before stays removed
    EXPECT_TRUE(md_system_bond_remove(&sys, pair.idx[0], pair.idx[1], f));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    EXPECT_FALSE(has_bond(&sys, pair.idx[0], pair.idx[1], NULL));

    // Restored, inference finds it again; of a pair not removed, nothing is restored
    EXPECT_TRUE(md_system_bond_restore(&sys, pair.idx[1], pair.idx[0], flags));
    EXPECT_FALSE(md_system_bond_restore(&sys, pair.idx[0], pair.idx[1], flags));
    EXPECT_EQ(0u, edits_of(&sys, false, true));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    EXPECT_TRUE(has_bond(&sys, pair.idx[0], pair.idx[1], &f));
    EXPECT_EQ(MD_BOND_ORIGIN_INFERRED, md_bond_origin(f));
    EXPECT_EQ(inferred, sys.bond.count);
    md_vm_arena_destroy(alloc);
}

// The persistent interactions sit in a range of their own after the bond graph (md_bond_data_t): the graph and
// everything derived from it never sees them, and inserting, removing and inferring bonds keeps both ranges, of the
// bonds given and of the bonds
static void expect_ranges(int* utest_result, const md_bond_data_t* bond) {
    for (size_t i = 0; i < bond->count; ++i) EXPECT_FALSE(md_bond_is_interaction(md_bond_flags(bond, (md_bond_idx_t)(i))));
    for (size_t i = bond->count; i < bond->count + bond->interaction_count; ++i) EXPECT_TRUE(md_bond_is_interaction(md_bond_flags(bond, (md_bond_idx_t)(i))));
    EXPECT_EQ(bond->count + bond->interaction_count - bond->compact_count, md_array_size(bond->explicit_pairs));
    EXPECT_EQ(bond->count + bond->interaction_count - bond->compact_count, md_array_size(bond->explicit_flags));
}

UTEST(bonds, interaction_range) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_pdb_system_init_from_file(&sys, &st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/tryptophan.pdb"), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    const size_t graph = sys.bond.count;
    const int n = (int)sys.atom.count;
    ASSERT_GE(n, 6);
    EXPECT_EQ(0, (int)sys.bond.interaction_count);

    const md_bond_flags_t user = md_bond_flags_set_origin(MD_BOND_FLAG_KIND_GIVEN, MD_BOND_ORIGIN_USER);
    const md_bond_flags_t hbond = md_bond_flags_set_kind(user, MD_BOND_KIND_HYDROGEN);
    const md_bond_flags_t inter = md_bond_flags_set_kind(user, MD_BOND_KIND_IONIC);
    ASSERT_FALSE(has_bond(&sys, 0, n - 1, NULL));
    ASSERT_FALSE(has_bond(&sys, 1, n - 2, NULL));
    EXPECT_TRUE(md_system_bond_insert(&sys, 0, n - 1, hbond));
    EXPECT_TRUE(md_system_bond_insert(&sys, 1, n - 2, inter));
    EXPECT_EQ(0, (int)edits_of(&sys, false, false));
    EXPECT_EQ(2, (int)edits_of(&sys, true, false));

    // An atom pair has one bond: neither range takes a second one
    EXPECT_FALSE(md_system_bond_insert(&sys, n - 1, 0, inter));
    EXPECT_FALSE(md_system_bond_insert(&sys, 0, n - 1, user));
    EXPECT_EQ(2, (int)edits_of(&sys, true, false));

    // A bond of the graph inserted goes before them
    EXPECT_TRUE(md_system_bond_insert(&sys, 2, n - 3, user));
    EXPECT_EQ(1, (int)edits_of(&sys, false, false));
    EXPECT_EQ(2, (int)edits_of(&sys, true, false));

    // The bonds are of what is given once inferred: the graph does not have them, the second range does
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    EXPECT_EQ(graph + 1, sys.bond.count);
    EXPECT_EQ(2, (int)sys.bond.interaction_count);
    expect_ranges(utest_result, &sys.bond);
    EXPECT_FALSE(has_bond(&sys, 0, n - 1, NULL));
    EXPECT_TRUE(has_bond(&sys, 2, n - 3, NULL));
    const md_bond_idx_t hb = md_bond_find_interaction(&sys.bond, n - 1, 0);
    ASSERT_GE(hb, (md_bond_idx_t)sys.bond.count);
    EXPECT_EQ(hbond, md_system_bond_flags(&sys, hb));
    EXPECT_EQ(-1, md_bond_find_interaction(&sys.bond, 2, n - 3));

    // Inferring the bonds again keeps them, and the user's bond of the graph
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    EXPECT_EQ(graph + 1, sys.bond.count);
    EXPECT_EQ(2, (int)sys.bond.interaction_count);
    EXPECT_GE(md_bond_find_interaction(&sys.bond, 0, n - 1), 0);
    EXPECT_GE(md_bond_find_interaction(&sys.bond, 1, n - 2), 0);
    EXPECT_TRUE(has_bond(&sys, 2, n - 3, NULL));

    // A pair the user marks an interaction is not given a covalent bond by inference as well
    const md_atom_pair_t covalent = md_bond_pair(&sys.bond, (md_bond_idx_t)(0));
    ASSERT_EQ(MD_BOND_ORIGIN_INFERRED, md_bond_origin(md_bond_flags(&sys.bond, (md_bond_idx_t)(0))));
    EXPECT_TRUE(md_system_bond_insert(&sys, covalent.idx[0], covalent.idx[1], hbond));
    EXPECT_EQ(3, (int)edits_of(&sys, true, false));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    EXPECT_FALSE(has_bond(&sys, covalent.idx[0], covalent.idx[1], NULL));
    EXPECT_GE(md_bond_find_interaction(&sys.bond, covalent.idx[0], covalent.idx[1]), 0);
    EXPECT_EQ(graph, sys.bond.count);
    EXPECT_EQ(3, (int)sys.bond.interaction_count);

    // Removing keeps the ranges: the bond of the graph given (the last interaction moves down), then an
    // interaction
    EXPECT_TRUE(md_system_bond_remove(&sys, 2, n - 3, user));
    EXPECT_EQ(0, (int)edits_of(&sys, false, false));
    EXPECT_EQ(3, (int)edits_of(&sys, true, false));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    EXPECT_EQ(graph - 1, sys.bond.count);
    EXPECT_EQ(3, (int)sys.bond.interaction_count);
    expect_ranges(utest_result, &sys.bond);
    EXPECT_TRUE(md_system_bond_remove(&sys, 1, n - 2, inter));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    EXPECT_EQ(2, (int)sys.bond.interaction_count);
    EXPECT_EQ(-1, md_bond_find_interaction(&sys.bond, 1, n - 2));
    EXPECT_GE(md_bond_find_interaction(&sys.bond, 0, n - 1), 0);
    md_vm_arena_destroy(alloc);
}

// A kind which was given stays: a metal-ligand bond marked covalent by hand is not made coordination
UTEST(bonds, kind_given_stays) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_pdb_system_init_from_str(&sys, &st, md_str_from_cstr(metal_site_pdb), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    md_system_bonds_make_explicit(&sys);    // Changed by hand: explicit (md_bond_data_t, COMPACT)
    const md_bond_idx_t b = md_system_bond_find(&sys, 2, 4);
    ASSERT_GE(b, 0);
    sys.bond.explicit_flags[b] = md_bond_flags_set_origin(MD_BOND_FLAG_KIND_GIVEN, MD_BOND_ORIGIN_USER);
    EXPECT_EQ(0, (int)md_system_infer_coordination(&sys));
    EXPECT_EQ(MD_BOND_KIND_COVALENT, md_bond_kind(md_bond_flags(&sys.bond, (md_bond_idx_t)(b))));
    // Without it, the kind is perceived
    sys.bond.explicit_flags[b] = md_bond_flags_set_origin(MD_BOND_FLAG_NONE, MD_BOND_ORIGIN_USER);
    EXPECT_EQ(1, (int)md_system_infer_coordination(&sys));
    EXPECT_EQ(MD_BOND_KIND_COORDINATE, md_bond_kind(md_bond_flags(&sys.bond, (md_bond_idx_t)(b))));
    md_vm_arena_destroy(alloc);
}

// Every flag combination of a kind is of the kinds the name table says, and of no other
UTEST(bonds, kind_names) {
    size_t count = 0;
    const md_bond_kind_name_t* names = md_bond_kind_names(&count);
    ASSERT_EQ(9, (int)count);
    const md_bond_flags_t given = md_bond_flags_set_origin(MD_BOND_FLAG_KIND_GIVEN | MD_BOND_FLAG_ORDER_PERCEIVED, MD_BOND_ORIGIN_INFERRED);
    const struct { md_bond_flags_t flags; const char* kinds; } cases[] = {
        { MD_BOND_FLAG_NONE,                                                    "covalent" },
        { MD_BOND_FLAG_AROMATIC | 2,                                            "covalent" },
        // A coordinate bond is a covalent bond, of the graph
        { (md_bond_flags_t)MD_BOND_KIND_COORDINATE,                             "covalent coordinate" },
        // A spring is of no other kind
        { (md_bond_flags_t)MD_BOND_KIND_ELASTIC,                                "elastic" },
        { (md_bond_flags_t)MD_BOND_KIND_METALLIC,                               "metallic" },
        { (md_bond_flags_t)MD_BOND_KIND_CONTACT,                                "interaction contact" },
        { (md_bond_flags_t)MD_BOND_KIND_HYDROGEN,                               "interaction hydrogen" },
        { (md_bond_flags_t)MD_BOND_KIND_IONIC,                                  "interaction ionic" },
        { (md_bond_flags_t)MD_BOND_KIND_HALOGEN,                                "interaction halogen" },
        // The fields around the kind take no part in it
        { md_bond_flags_set_kind(given | MD_BOND_FLAG_DELOCALIZED | 4, MD_BOND_KIND_COVALENT), "covalent" },
        { md_bond_flags_set_kind(given, MD_BOND_KIND_ELASTIC),                  "elastic" },
        { md_bond_flags_set_kind(given, MD_BOND_KIND_HYDROGEN),                 "interaction hydrogen" },
    };
    for (size_t c = 0; c < MD_COUNTOF(cases); ++c) {
        char buf[128] = "";
        for (size_t i = 0; i < count; ++i) {
            if ((cases[c].flags & names[i].mask) == names[i].value) {
                if (buf[0]) strcat(buf, " ");
                strcat(buf, names[i].name);
            }
        }
        EXPECT_STREQ(cases[c].kinds, buf);
    }
    // Each kind has a word of its own (md_bond_kind_name), which selects it
    for (unsigned int v = 0; v <= (unsigned int)MD_BOND_FLAG_KIND_MASK; v += 0x20u) {
        const char* word = md_bond_kind_name((md_bond_kind_t)v);
        ASSERT_TRUE(word[0] != '\0');
        size_t i = 0;
        while (i < count && strcmp(names[i].name, word) != 0) ++i;
        ASSERT_LT(i, count);
        EXPECT_EQ(names[i].value, (md_bond_flags_t)v & names[i].mask);
    }
}

// The kind is one value of its own: setting it keeps every other field, and its bits say where the bond belongs
UTEST(bonds, kind_code) {
    const md_bond_kind_t kinds[] = { MD_BOND_KIND_COVALENT, MD_BOND_KIND_COORDINATE, MD_BOND_KIND_ELASTIC, MD_BOND_KIND_METALLIC,
                                     MD_BOND_KIND_CONTACT, MD_BOND_KIND_HYDROGEN, MD_BOND_KIND_IONIC, MD_BOND_KIND_HALOGEN };
    const bool graph[]       = { true,  true,  false, false, false, false, false, false };
    const bool interaction[] = { false, false, false, false, true,  true,  true,  true  };
    const md_bond_flags_t rest = md_bond_flags_set_origin(md_bond_flags_set_order(MD_BOND_FLAG_AROMATIC | MD_BOND_FLAG_ORDER_PERCEIVED | MD_BOND_FLAG_KIND_GIVEN, 2), MD_BOND_ORIGIN_USER);
    for (size_t i = 0; i < MD_COUNTOF(kinds); ++i) {
        // Over a bond of another kind, so every bit of the old one goes
        const md_bond_flags_t f = md_bond_flags_set_kind(md_bond_flags_set_kind(rest, kinds[(i + 1) % MD_COUNTOF(kinds)]), kinds[i]);
        EXPECT_EQ(kinds[i], md_bond_kind(f));
        EXPECT_EQ(rest, f & ~MD_BOND_FLAG_KIND_MASK);
        EXPECT_EQ(graph[i], md_bond_is_graph(f));
        EXPECT_EQ(interaction[i], md_bond_is_interaction(f));
    }
}

// Two waters, the hydrogen H1a of the first pointing at the oxygen of the second (2.8 Å apart)
static const char water_pair_pdb[] =
    "HETATM    1  O   HOH A   1       0.000   0.000   0.000  1.00  0.00           O\n"
    "HETATM    2  H1  HOH A   1       0.960   0.000   0.000  1.00  0.00           H\n"
    "HETATM    3  H2  HOH A   1      -0.240   0.930   0.000  1.00  0.00           H\n"
    "HETATM    4  O   HOH A   2       2.800   0.000   0.000  1.00  0.00           O\n"
    "HETATM    5  H1  HOH A   2       3.040   0.930   0.000  1.00  0.00           H\n"
    "HETATM    6  H2  HOH A   2       3.040  -0.930   0.000  1.00  0.00           H\n"
    "END\n";

typedef struct delta_fixture_t {
    md_allocator_i* alloc;
    md_system_t sys;
    md_system_state_t ref;
    md_system_state_t st;   // A copy of ref to move atoms in
} delta_fixture_t;

static bool delta_fixture_init(delta_fixture_t* f) {
    f->alloc = md_vm_arena_create(MD_GIGABYTES(1));
    f->sys = (md_system_t){ .alloc = f->alloc };
    f->ref = (md_system_state_t){ .alloc = f->alloc };
    if (!md_pdb_system_init_from_str(&f->sys, &f->ref, md_str_from_cstr(water_pair_pdb), NULL)) return false;
    if (!md_system_infer(&f->sys, &f->ref, NULL)) return false;
    f->st = f->ref;
    f->st.xyz = md_alloc(f->alloc, sizeof(md_float3_t) * f->ref.num_atoms);
    md_memcpy(f->st.xyz, f->ref.xyz, sizeof(md_float3_t) * f->ref.num_atoms);
    return true;
}

static bool delta_has_formed(const md_bond_delta_t* d, int a, int b) {
    for (size_t k = 0; k < d->num_formed; ++k) {
        if (d->formed_pair[k].idx[0] == MD_MIN(a, b) && d->formed_pair[k].idx[1] == MD_MAX(a, b)) return true;
    }
    return false;
}

static const md_bond_delta_desc_t delta_default = { .tolerance = MD_BOND_DELTA_TOLERANCE, .breakable = MD_BOND_DELTA_BREAKABLE };

// The bonds of the reference state are the graph's: nothing formed or broken
UTEST(bonds, delta_reference_is_empty) {
    delta_fixture_t f = {0};
    ASSERT_TRUE(delta_fixture_init(&f));
    ASSERT_EQ(4, (int)f.sys.bond.count);
    md_bond_delta_t d = {0};
    ASSERT_TRUE(md_bond_delta_compute(&d, &f.sys, &f.ref, &delta_default, f.alloc));
    EXPECT_TRUE(md_bitset_empty(d.broken));
    EXPECT_EQ(0, (int)d.num_formed);

    md_system_t tub = { .alloc = f.alloc };
    md_system_state_t tub_st = { .alloc = f.alloc };
    ASSERT_TRUE(md_pdb_system_init_from_file(&tub, &tub_st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/1k4r.pdb"), NULL));
    ASSERT_TRUE(md_system_infer(&tub, &tub_st, NULL));
    md_bond_delta_t td = {0};
    ASSERT_TRUE(md_bond_delta_compute(&td, &tub, &tub_st, &delta_default, f.alloc));
    EXPECT_EQ(0, (int)md_bitset_count(td.broken));
    EXPECT_EQ(0, (int)td.num_formed);
    md_vm_arena_destroy(f.alloc);
}

// A proton moves to the other water: its bond to the first breaks, one to the second forms
UTEST(bonds, delta_proton_transfer) {
    delta_fixture_t f = {0};
    ASSERT_TRUE(delta_fixture_init(&f));
    const md_bond_idx_t oh = md_system_bond_find(&f.sys, 0, 1);
    ASSERT_GE(oh, 0);
    f.st.xyz[1] = md_float3_set(1.80f, 0.0f, 0.0f);

    md_bond_delta_t d = {0};
    ASSERT_TRUE(md_bond_delta_compute(&d, &f.sys, &f.st, &delta_default, f.alloc));
    EXPECT_EQ(1, (int)md_bitset_count(d.broken));
    EXPECT_TRUE(md_bitset_test(d.broken, (uint32_t)oh));
    ASSERT_EQ(1, (int)d.num_formed);
    EXPECT_TRUE(delta_has_formed(&d, 1, 3));
    EXPECT_EQ(MD_BOND_ORIGIN_INFERRED, md_bond_origin(d.formed_flags[0]));
    EXPECT_EQ(MD_BOND_KIND_COVALENT, md_bond_kind(d.formed_flags[0]));

    // Only within the scope: the second water alone still sees its bond form (an atom of it is in the scope), the
    // first oxygen alone sees its bond break, an atom far from both sees nothing
    md_bitset_t water2 = md_bitset_range(3, 6);
    md_bond_delta_desc_t desc = delta_default;
    desc.scope = &water2;
    ASSERT_TRUE(md_bond_delta_compute(&d, &f.sys, &f.st, &desc, f.alloc));
    EXPECT_TRUE(md_bitset_empty(d.broken));
    EXPECT_TRUE(delta_has_formed(&d, 1, 3));
    md_bitset_t o1 = md_bitset_range(0, 1);
    desc.scope = &o1;
    ASSERT_TRUE(md_bond_delta_compute(&d, &f.sys, &f.st, &desc, f.alloc));
    EXPECT_TRUE(md_bitset_test(d.broken, (uint32_t)oh));
    EXPECT_EQ(0, (int)d.num_formed);
    md_bitset_t h2 = md_bitset_range(2, 3);
    desc.scope = &h2;
    ASSERT_TRUE(md_bond_delta_compute(&d, &f.sys, &f.st, &desc, f.alloc));
    EXPECT_TRUE(md_bitset_empty(d.broken));
    EXPECT_EQ(0, (int)d.num_formed);

    // A bond of an origin which is not breakable stays
    md_system_bonds_make_explicit(&f.sys);  // Changed by hand: explicit (md_bond_data_t, COMPACT)
    f.sys.bond.explicit_flags[oh] = md_bond_flags_set_origin(f.sys.bond.explicit_flags[oh], MD_BOND_ORIGIN_TOPOLOGY);
    ASSERT_TRUE(md_bond_delta_compute(&d, &f.sys, &f.st, &delta_default, f.alloc));
    EXPECT_TRUE(md_bitset_empty(d.broken));
    EXPECT_TRUE(delta_has_formed(&d, 1, 3));
    md_vm_arena_destroy(f.alloc);
}

// Within the band around the cutoffs nothing changes: a bond is neither broken nor formed until it is clearly past them
UTEST(bonds, delta_hysteresis) {
    delta_fixture_t f = {0};
    ASSERT_TRUE(delta_fixture_init(&f));
    // O1-H at 1.25 Å: past the cutoff of an O-H of one molecule (1.05 * 1.15 * 0.97 = 1.17) but within the band (1.29)
    f.st.xyz[1] = md_float3_set(1.25f, 0.0f, 0.0f);
    md_bond_delta_t d = {0};
    ASSERT_TRUE(md_bond_delta_compute(&d, &f.sys, &f.st, &delta_default, f.alloc));
    EXPECT_TRUE(md_bitset_empty(d.broken));
    md_bond_delta_desc_t desc = delta_default;
    desc.tolerance = 0.0f;
    ASSERT_TRUE(md_bond_delta_compute(&d, &f.sys, &f.st, &desc, f.alloc));
    EXPECT_EQ(1, (int)md_bitset_count(d.broken));

    // H to O2 at 1.05 Å: within the cutoff between molecules (1.15 * 0.97 = 1.12) but not past the band (1.00)
    f.st.xyz[1] = md_float3_set(1.75f, 0.0f, 0.0f);
    ASSERT_TRUE(md_bond_delta_compute(&d, &f.sys, &f.st, &delta_default, f.alloc));
    EXPECT_FALSE(delta_has_formed(&d, 1, 3));
    ASSERT_TRUE(md_bond_delta_compute(&d, &f.sys, &f.st, &desc, f.alloc));
    EXPECT_TRUE(delta_has_formed(&d, 1, 3));
    md_vm_arena_destroy(f.alloc);
}

// The transition: the old bond stretched past its cutoff but not broken, the new one formed. Both show.
UTEST(bonds, delta_transition_shows_both) {
    delta_fixture_t f = {0};
    ASSERT_TRUE(delta_fixture_init(&f));
    // The second water 0.6 Å closer, the proton 1.22 Å from O1 and 0.98 Å from O2
    for (int i = 3; i < 6; ++i) f.st.xyz[i].x -= 0.6f;
    f.st.xyz[1] = md_float3_set(1.22f, 0.0f, 0.0f);
    md_bond_delta_t d = {0};
    ASSERT_TRUE(md_bond_delta_compute(&d, &f.sys, &f.st, &delta_default, f.alloc));
    EXPECT_TRUE(md_bitset_empty(d.broken));
    EXPECT_TRUE(delta_has_formed(&d, 1, 3));

    // With the old bond within its cutoff, the hydrogen has all it can take: nothing forms
    f.st.xyz[1] = md_float3_set(1.10f, 0.0f, 0.0f);
    md_bond_delta_desc_t desc = delta_default;
    desc.tolerance = 0.0f;
    ASSERT_TRUE(md_bond_delta_compute(&d, &f.sys, &f.st, &desc, f.alloc));
    EXPECT_TRUE(md_bitset_empty(d.broken));
    EXPECT_FALSE(delta_has_formed(&d, 1, 3));
    md_vm_arena_destroy(f.alloc);
}

// A pair with an interaction in the system forms no bond
UTEST(bonds, delta_keeps_interactions) {
    delta_fixture_t f = {0};
    ASSERT_TRUE(delta_fixture_init(&f));
    md_system_bond_insert(&f.sys, 1, 3, md_bond_flags_set_origin(md_bond_flags_set_kind(MD_BOND_FLAG_KIND_GIVEN, MD_BOND_KIND_HYDROGEN), MD_BOND_ORIGIN_USER));
    ASSERT_TRUE(md_system_infer(&f.sys, &f.st, NULL));
    f.st.xyz[1] = md_float3_set(1.80f, 0.0f, 0.0f);
    md_bond_delta_t d = {0};
    ASSERT_TRUE(md_bond_delta_compute(&d, &f.sys, &f.st, &delta_default, f.alloc));
    EXPECT_EQ(1, (int)md_bitset_count(d.broken));
    EXPECT_EQ(0, (int)d.num_formed);
    md_vm_arena_destroy(f.alloc);
}

// ### METALLIC PHASES ###

// A crystal of n x n x n cubic cells of side a as XYZ text: the atoms of a cell (in fractions of it) with their elements,
// periodic (a Lattice of the crystal) or not
typedef struct crystal_site_t {
    const char* element;
    float x, y, z;
} crystal_site_t;

static md_str_t crystal_xyz(const crystal_site_t* sites, int num_sites, int n, float a, bool periodic, md_allocator_i* alloc) {
    const int num = num_sites * n * n * n;
    char* buf = md_alloc(alloc, 160 + 64 * (size_t)num);
    int len = 0;
    if (periodic) {
        len += sprintf(buf + len, "%d\nLattice=\"%.4f 0 0 0 %.4f 0 0 0 %.4f\" Properties=species:S:1:pos:R:3 pbc=\"T T T\"\n", num, n * a, n * a, n * a);
    } else {
        len += sprintf(buf + len, "%d\ncrystal\n", num);
    }
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) for (int k = 0; k < n; ++k) {
        for (int s = 0; s < num_sites; ++s) {
            len += sprintf(buf + len, "%s %.4f %.4f %.4f\n", sites[s].element, (i + sites[s].x) * a, (j + sites[s].y) * a, (k + sites[s].z) * a);
        }
    }
    return (md_str_t){ buf, (size_t)len };
}

static const crystal_site_t fcc_cu[] = { {"Cu", 0, 0, 0}, {"Cu", 0.5f, 0.5f, 0}, {"Cu", 0.5f, 0, 0.5f}, {"Cu", 0, 0.5f, 0.5f} };

static size_t count_kind(const md_system_t* sys, md_bond_kind_t kind) {
    size_t n = 0;
    for (size_t i = 0; i < sys->bond.count; ++i) n += md_bond_kind(md_bond_flags(&sys->bond, (md_bond_idx_t)(i))) == kind;
    return n;
}

static size_t count_metallic(const md_system_t* sys) {
    uint8_t* metallic = md_alloc(sys->alloc, sys->atom.count + 1);
    return md_bond_metallic_atoms(metallic, &sys->bond, sys->atom.count);
}

// A copper crystal: every atom is metallic, bonded to its 12 nearest neighbours (fewer at the faces, edges and corners
// of a crystal which is not periodic: a corner has 3) and to nothing else, and its bonds are of no ring nor structure
UTEST(bonds, metallic_crystal) {
    for (int periodic = 0; periodic < 2; ++periodic) {
        md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
        const int n = 4;
        const float a = 3.615f;
        md_system_t sys = { .alloc = alloc };
        md_system_state_t st = { .alloc = alloc };
        ASSERT_TRUE(md_xyz_system_init_from_str(&sys, &st, crystal_xyz(fcc_cu, 4, n, a, periodic, alloc), NULL));
        ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
        const size_t num = sys.atom.count;
        EXPECT_EQ(num, count_metallic(&sys));
        EXPECT_EQ(0, (int)count_kind(&sys, MD_BOND_KIND_COVALENT));

        // The nearest neighbour pairs, a / sqrt(2) apart
        const float nn = a / sqrtf(2.0f);
        size_t expected = 0;
        for (size_t i = 0; i < num; ++i) {
            for (size_t j = i + 1; j < num; ++j) {
                md_float3_t d = md_float3_sub(st.xyz[j], st.xyz[i]);
                md_geom_min_image(d.elem, 0, 1, &st.unitcell);
                expected += md_float3_length(d) < 1.1f * nn;
            }
        }
        EXPECT_EQ(periodic ? num * 12 / 2 : expected, count_kind(&sys, MD_BOND_KIND_METALLIC));
        EXPECT_EQ(0, (int)md_ring_data_count(&sys.ring));
        md_vm_arena_destroy(alloc);
    }
}

// Ionic crystals are no metal, though each cation has 12 cations as close as the atoms of a metal are: NaCl and MgO
// (rock salt), with 6 anions to each cation
UTEST(bonds, metallic_not_ionic) {
    const struct { const char* cation; const char* anion; float a; } salts[] = { {"Na", "Cl", 5.640f}, {"Mg", "O", 4.212f} };
    for (size_t s = 0; s < MD_COUNTOF(salts); ++s) {
        md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
        const crystal_site_t rock_salt[] = {
            {salts[s].cation, 0, 0, 0}, {salts[s].cation, 0.5f, 0.5f, 0}, {salts[s].cation, 0.5f, 0, 0.5f}, {salts[s].cation, 0, 0.5f, 0.5f},
            {salts[s].anion, 0.5f, 0, 0}, {salts[s].anion, 0, 0.5f, 0}, {salts[s].anion, 0, 0, 0.5f}, {salts[s].anion, 0.5f, 0.5f, 0.5f},
        };
        md_system_t sys = { .alloc = alloc };
        md_system_state_t st = { .alloc = alloc };
        ASSERT_TRUE(md_xyz_system_init_from_str(&sys, &st, crystal_xyz(rock_salt, 8, 3, salts[s].a, true, alloc), NULL));
        ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
        EXPECT_EQ(0, (int)count_metallic(&sys));
        EXPECT_EQ(0, (int)count_kind(&sys, MD_BOND_KIND_METALLIC));
        md_vm_arena_destroy(alloc);
    }
}

// Deterministic normal deviates (Box-Muller over a 64-bit LCG)
static float gauss(uint64_t* state) {
    float u[2];
    for (int k = 0; k < 2; ++k) {
        *state = *state * 6364136223846793005ULL + 1442695040888963407ULL;
        u[k] = ((float)(*state >> 40) + 0.5f) / (float)(1 << 24);
    }
    return sqrtf(-2.0f * logf(u[0])) * cosf(6.2831853f * u[1]);
}

// A slab of two (111) layers of gold, periodic in the plane, its atoms displaced as by heat (0.1 Å in each direction):
// the distances of the first shell spread across the cutoff of the covalent radii (2.72 Å). Over it a 4-bromophenyl,
// its free carbon 2.0 Å over a gold atom, and a bromomethane, its bromine 2.7 Å over another: within reach of a
// coordination each. The gold is metallic and has its 9 neighbours as metallic bonds, the molecules keep their bonds
// and have none to the gold; per frame the carbon forms its coordination, the bromine (of an organohalide) none.
UTEST(bonds, metallic_slab) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    const int nx = 8, ny = 5;
    const float d = 2.884f;
    const float h = d * 0.8660254f;
    const float lz = 40.0f;
    const float z0 = 10.0f;
    const float dz = d * 0.8164966f;
    const int num_au = 2 * 2 * nx * ny;
    const int num = num_au + 11 + 5;
    char* buf = md_alloc(alloc, 256 + 64 * (size_t)num);
    int len = sprintf(buf, "%d\nLattice=\"%.4f 0 0 0 %.4f 0 0 0 %.4f\" Properties=species:S:1:pos:R:3 pbc=\"T T T\"\n", num, nx * d, ny * 2 * h, lz);

    uint64_t rng = 12345;
    md_float3_t au[2 * 2 * 8 * 5];
    int n = 0;
    for (int layer = 0; layer < 2; ++layer) {
        for (int i = 0; i < nx; ++i) for (int j = 0; j < ny; ++j) for (int b = 0; b < 2; ++b) {
            const float x = i * d + b * 0.5f * d + layer * 0.5f * d;
            const float y = j * 2 * h + b * h + layer * h / 3.0f;
            au[n++] = md_float3_set(x + 0.1f * gauss(&rng), y + 0.1f * gauss(&rng), z0 + layer * dz + 0.1f * gauss(&rng));
        }
    }
    for (int i = 0; i < num_au; ++i) len += sprintf(buf + len, "Au %.4f %.4f %.4f\n", au[i].x, au[i].y, au[i].z);

    // 4-bromophenyl upright in the xz-plane, C1 (the free carbon) 2.0 Å over the gold atom au_c of the top layer
    const int au_c = num_au / 2 + 2 * (1 * ny + 1);
    const md_float3_t c1 = md_float3_add(au[au_c], md_float3_set(0, 0, 2.0f));
    const float r = 1.39f;
    const md_float3_t ring[6] = {
        c1,
        md_float3_add(c1, md_float3_set( r * 0.8660254f, 0, 0.5f * r)), md_float3_add(c1, md_float3_set( r * 0.8660254f, 0, 1.5f * r)),
        md_float3_add(c1, md_float3_set(0, 0, 2 * r)),
        md_float3_add(c1, md_float3_set(-r * 0.8660254f, 0, 1.5f * r)), md_float3_add(c1, md_float3_set(-r * 0.8660254f, 0, 0.5f * r)),
    };
    const md_float3_t center = md_float3_add(c1, md_float3_set(0, 0, r));
    for (int k = 0; k < 6; ++k) len += sprintf(buf + len, "C %.4f %.4f %.4f\n", ring[k].x, ring[k].y, ring[k].z);
    for (int k = 1; k < 6; ++k) {
        const md_float3_t out = md_float3_normalize(md_float3_sub(ring[k], center));
        const md_float3_t p = md_float3_add(ring[k], md_float3_mul1(out, k == 3 ? 1.90f : 1.08f));
        len += sprintf(buf + len, "%s %.4f %.4f %.4f\n", k == 3 ? "Br" : "H", p.x, p.y, p.z);
    }

    // Bromomethane, its bromine 2.7 Å over the gold atom au_br (far from au_c) and its carbon above
    const int au_br = num_au / 2 + 2 * (5 * ny + 3);
    const md_float3_t br = md_float3_add(au[au_br], md_float3_set(0, 0, 2.7f));
    const md_float3_t c = md_float3_add(br, md_float3_set(0, 0, 1.94f));
    len += sprintf(buf + len, "Br %.4f %.4f %.4f\nC %.4f %.4f %.4f\n", br.x, br.y, br.z, c.x, c.y, c.z);
    for (int k = 0; k < 3; ++k) {
        const float phi = k * 2.0943951f;
        const md_float3_t p = md_float3_add(c, md_float3_mul1(md_float3_set(0.943f * cosf(phi), 0.943f * sinf(phi), 0.333f), 1.09f));
        len += sprintf(buf + len, "H %.4f %.4f %.4f\n", p.x, p.y, p.z);
    }

    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_xyz_system_init_from_str(&sys, &st, (md_str_t){ buf, (size_t)len }, NULL));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    ASSERT_EQ(num, (int)sys.atom.count);

    uint8_t* metallic = md_alloc(alloc, sys.atom.count);
    md_bond_metallic_atoms(metallic, &sys.bond, sys.atom.count);
    for (int i = 0; i < num; ++i) {
        EXPECT_EQ(i < num_au, metallic[i] != 0);
    }

    // The metallic bonds are the pairs of the first shell, 9 to each atom; the rest are the bonds of the molecules
    size_t shell = 0;
    for (int i = 0; i < num_au; ++i) {
        for (int j = i + 1; j < num_au; ++j) {
            md_float3_t v = md_float3_sub(st.xyz[j], st.xyz[i]);
            md_geom_min_image(v.elem, 0, 1, &st.unitcell);
            shell += md_float3_length(v) < 3.5f;
        }
    }
    EXPECT_EQ((size_t)num_au * 9 / 2, shell);
    EXPECT_EQ(shell, count_kind(&sys, MD_BOND_KIND_METALLIC));
    EXPECT_EQ(15, (int)(sys.bond.count - count_kind(&sys, MD_BOND_KIND_METALLIC)));
    size_t c_br = 0;
    for (size_t b = 0; b < sys.bond.count; ++b) {
        if (md_bond_kind(md_bond_flags(&sys.bond, (md_bond_idx_t)(b))) == MD_BOND_KIND_METALLIC) continue;
        const int za = md_atom_atomic_number(&sys.atom, md_bond_pair(&sys.bond, (md_bond_idx_t)(b)).idx[0]);
        const int zb = md_atom_atomic_number(&sys.atom, md_bond_pair(&sys.bond, (md_bond_idx_t)(b)).idx[1]);
        EXPECT_TRUE(za != 79 && zb != 79);
        c_br += (za == 6 && zb == 35) || (za == 35 && zb == 6);
    }
    EXPECT_EQ(2, (int)c_br);
    EXPECT_EQ(1, (int)md_ring_data_count(&sys.ring));

    // The frame's own contacts: the free carbon on its gold atom, nothing else
    const md_bond_delta_desc_t desc = { .tolerance = MD_BOND_DELTA_TOLERANCE, .breakable = MD_BOND_DELTA_BREAKABLE };
    md_bond_delta_t delta = {0};
    ASSERT_TRUE(md_bond_delta_compute(&delta, &sys, &st, &desc, alloc));
    EXPECT_TRUE(md_bitset_empty(delta.broken));
    ASSERT_EQ(1, (int)delta.num_formed);
    const int fa = (int)delta.formed_pair[0].idx[0];
    const int fb = (int)delta.formed_pair[0].idx[1];
    EXPECT_TRUE((fa == au_c && fb == num_au) || (fb == au_c && fa == num_au));
    EXPECT_EQ(MD_BOND_KIND_COORDINATE, md_bond_kind(delta.formed_flags[0]));
    md_bond_delta_free(&delta, alloc);
    md_vm_arena_destroy(alloc);
}

// Two DBBA molecules (C28H16Br2) moving over a slab of two layers of gold (448 atoms), whose first shell (2.3-3.3 Å) a
// cutoff on the covalent radii (2.72 Å) would cut through: every gold atom is metallic, bonded to the gold atoms of
// its shell alone, the same in every frame, and the molecules have no bonds to the gold but those formed in a frame.
// Their bromine stays on its carbon throughout, so it coordinates no gold. The trajectory is not of the test data
// repository: the test runs where it has been put there.
UTEST(bonds, metallic_slab_trajectory) {
    const md_str_t path = MD_STR_LIT(MD_UNITTEST_DATA_DIR "/40-40-2-ddba-dyna.xmol");
    if (!md_path_is_valid(path)) UTEST_SKIP("40-40-2-ddba-dyna.xmol not in the test data");
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_xyz_data_t data = {0};
    ASSERT_TRUE(md_xyz_data_parse_file(&data, path, alloc));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_xyz_system_init_from_data(&sys, &st, &data));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    const size_t num = sys.atom.count;
    ASSERT_EQ(540, (int)num);

    size_t num_gold = 0;
    uint8_t* metallic = md_alloc(alloc, num);
    md_bond_metallic_atoms(metallic, &sys.bond, num);
    for (size_t i = 0; i < num; ++i) {
        const bool gold = md_atom_atomic_number(&sys.atom, i) == 79;
        num_gold += gold;
        EXPECT_EQ(gold, metallic[i] != 0);
    }
    ASSERT_EQ(448, (int)num_gold);

    // No bond of the graph touches the gold; the molecules have theirs, the C-Br among them
    size_t c_br = 0;
    for (size_t b = 0; b < sys.bond.count; ++b) {
        const int za = md_atom_atomic_number(&sys.atom, md_bond_pair(&sys.bond, (md_bond_idx_t)(b)).idx[0]);
        const int zb = md_atom_atomic_number(&sys.atom, md_bond_pair(&sys.bond, (md_bond_idx_t)(b)).idx[1]);
        if (md_bond_kind(md_bond_flags(&sys.bond, (md_bond_idx_t)(b))) == MD_BOND_KIND_METALLIC) {
            EXPECT_TRUE(za == 79 && zb == 79);
            continue;
        }
        EXPECT_TRUE(za != 79 && zb != 79);
        c_br += (za == 6 && zb == 35) || (za == 35 && zb == 6);
    }
    EXPECT_EQ(4, (int)c_br);
    EXPECT_EQ(102, (int)(sys.bond.count - count_kind(&sys, MD_BOND_KIND_METALLIC)));

    // The metallic bonds are the pairs of the first shell: all of them within 3.25 Å, none beyond the gap at 3.3-3.4 Å
    size_t within = 0;
    for (size_t i = 0; i < num; ++i) {
        for (size_t j = i + 1; j < num; ++j) {
            if (md_atom_atomic_number(&sys.atom, i) != 79 || md_atom_atomic_number(&sys.atom, j) != 79) continue;
            within += md_float3_distance(st.xyz[i], st.xyz[j]) < 3.25f;
        }
    }
    const size_t num_metallic = count_kind(&sys, MD_BOND_KIND_METALLIC);
    EXPECT_GE(num_metallic, within);
    for (size_t b = 0; b < sys.bond.count; ++b) {
        if (md_bond_kind(md_bond_flags(&sys.bond, (md_bond_idx_t)(b))) != MD_BOND_KIND_METALLIC) continue;
        EXPECT_LT(md_float3_distance(st.xyz[md_bond_pair(&sys.bond, (md_bond_idx_t)(b)).idx[0]], st.xyz[md_bond_pair(&sys.bond, (md_bond_idx_t)(b)).idx[1]]), 3.45f);
    }

    // No ring of gold, and the molecules are two structures of their own
    for (size_t r = 0; r < md_ring_data_count(&sys.ring); ++r) {
        EXPECT_NE(79, (int)md_atom_atomic_number(&sys.atom, md_ring_atoms(&sys.ring, r)[0]));
    }

    // In every frame: the same metallic bonds inferred (within a percent), and the bonds formed to the gold are the
    // contacts of the molecules with it, never a bond between two gold atoms nor the bromine on the gold
    size_t frames_with_contacts = 0;
    for (size_t f = 0; f < data.num_models; ++f) {
        md_system_state_t fs = { .alloc = alloc };
        md_system_state_init(&fs, num);
        for (size_t i = 0; i < num; ++i) {
            const md_xyz_coordinate_t c = data.coordinates[data.models[f].beg_coord_index + i];
            fs.xyz[i] = md_float3_set(c.x, c.y, c.z);
        }
        md_bond_list_t bonds = {0};
        md_bond_infer(&bonds, &sys, &fs, alloc, NULL);
        size_t metallic = 0;
        for (size_t b = 0; b < md_bond_list_count(&bonds); ++b) metallic += md_bond_kind(bonds.flags[b]) == MD_BOND_KIND_METALLIC;
        EXPECT_LT(fabs((double)metallic - (double)num_metallic), 0.01 * (double)num_metallic);

        const md_bond_delta_desc_t desc = { .tolerance = MD_BOND_DELTA_TOLERANCE, .breakable = MD_BOND_DELTA_BREAKABLE };
        md_bond_delta_t d = {0};
        ASSERT_TRUE(md_bond_delta_compute(&d, &sys, &fs, &desc, alloc));
        EXPECT_TRUE(md_bitset_empty(d.broken));
        size_t contacts = 0;
        for (size_t k = 0; k < d.num_formed; ++k) {
            const int za = md_atom_atomic_number(&sys.atom, d.formed_pair[k].idx[0]);
            const int zb = md_atom_atomic_number(&sys.atom, d.formed_pair[k].idx[1]);
            EXPECT_FALSE(za == 79 && zb == 79);
            EXPECT_FALSE(za == 35 || zb == 35);
            if (za == 79 || zb == 79) {
                EXPECT_EQ(MD_BOND_KIND_COORDINATE, md_bond_kind(d.formed_flags[k]));
                contacts += 1;
            }
        }
        frames_with_contacts += contacts > 0;
        md_bond_delta_free(&d, alloc);
    }
    EXPECT_GT(frames_with_contacts, 0);
    md_vm_arena_destroy(alloc);
}

// ---------------------------------------------------------------------------
// On threads
//
// The pairs within reach are found a piece of the cells at a time (md_spatial_acc_for_each_internal_pair_within_cutoff_
// in_pieces), on the threads of an executor: the bonds are the same, in the same order, whatever the threads and in
// whatever order the pieces run. Then everything inferred from them is the same as well.
// ---------------------------------------------------------------------------

#include "test_executor.h"
#include <float.h>
#include <md_run.h>
#include <core/md_sort.h>
#include <md_dssp.h>
#include <md_itp.h>
#include <md_element.h>
#include <core/md_writer.h>
#include <core/md_os.h>
#include <core/md_bitset.h>
#include <core/md_hash.h>
#include "rmsd.h"
#include "system_invariants.h"
#include "system_util.h"

static bool bonds_threads_same(const md_system_t* a, const md_system_t* b) {
    if (a->bond.count != b->bond.count) return false;
    for (size_t i = 0; i < a->bond.count; ++i) {
        const md_atom_pair_t p = md_bond_pair(&a->bond, (md_bond_idx_t)i), q = md_bond_pair(&b->bond, (md_bond_idx_t)i);
        if (p.idx[0] != q.idx[0] || p.idx[1] != q.idx[1]) return false;
        if (md_bond_flags(&a->bond, (md_bond_idx_t)i) != md_bond_flags(&b->bond, (md_bond_idx_t)i)) return false;
    }
    if (memcmp(a->atom.flags, b->atom.flags, a->atom.count * sizeof(md_atom_flags_t)) != 0) return false;
    if (md_array_size(a->ring.rings) != md_array_size(b->ring.rings)) return false;
    return md_system_molecule_count(a) == md_system_molecule_count(b) && a->part.count == b->part.count;
}

UTEST(bonds, threads) {
    static const char* files[] = { "/centered.gro", "/1k4r.pdb", "/nucl-dna.gro", "/martini/martini2_membrane_protein.gro" };
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(4));
    test_executor_t threads  = test_executor_threads(4);
    test_executor_t shuffled = test_executor_shuffled(3);
    for (size_t f = 0; f < MD_COUNTOF(files); ++f) {
        char path[512];
        snprintf(path, sizeof(path), "%s%s", MD_UNITTEST_DATA_DIR, files[f]);
        FILE* exists = fopen(path, "rb");
        if (!exists) continue;
        fclose(exists);
        const bool pdb = strstr(path, ".pdb") != NULL;
        md_system_t ref = { .alloc = alloc };
        md_system_state_t ref_st = { .alloc = alloc };
        ASSERT_TRUE(pdb ? md_pdb_system_init_from_file(&ref, &ref_st, md_str_from_cstr(path), NULL) : md_gro_system_init_from_file(&ref, &ref_st, md_str_from_cstr(path), NULL));
        ASSERT_TRUE(md_system_infer(&ref, &ref_st, NULL));
        EXPECT_GT(ref.bond.count, (size_t)0);
        const md_executor_t* executors[] = { test_executor(&threads), test_executor(&shuffled) };
        for (size_t e = 0; e < MD_COUNTOF(executors); ++e) {
            md_system_t sys = { .alloc = alloc };
            md_system_state_t st = { .alloc = alloc };
            ASSERT_TRUE(pdb ? md_pdb_system_init_from_file(&sys, &st, md_str_from_cstr(path), &(md_load_desc_t){ .executor = executors[e] }) : md_gro_system_init_from_file(&sys, &st, md_str_from_cstr(path), &(md_load_desc_t){ .executor = executors[e] }));
            ASSERT_TRUE(md_system_infer(&sys, &st, executors[e]));
            EXPECT_TRUE_MSG(bonds_threads_same(&ref, &sys), path);
        }
    }
    md_vm_arena_destroy(alloc);
}

// On an executor the molecules are made in the system's allocator, on whichever thread runs them, or in an arena of
// their own and copied into it where that allocator is one of the calling thread's temporary arenas (which its other
// work may use meanwhile): the molecules and their structures are those made on the calling thread either way
UTEST(bonds, threads_molecules) {
    char path[512];
    snprintf(path, sizeof(path), "%s%s", MD_UNITTEST_DATA_DIR, "/nucl-dna.gro");
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t ref = { .alloc = alloc };
    md_system_state_t ref_st = { .alloc = alloc };
    ASSERT_TRUE(md_gro_system_init_from_file(&ref, &ref_st, md_str_from_cstr(path), NULL));
    ASSERT_TRUE(md_system_infer(&ref, &ref_st, NULL));
    const md_molecule_data_t* rm = &ref.molecule;
    ASSERT_GT(rm->count, (size_t)1);
    test_executor_t threads = test_executor_threads(3);
    for (int k = 0; k < 2; ++k) {
        md_temp_scope_t temp = md_temp_begin();
        md_allocator_i* a = k ? md_temp_allocator(temp) : alloc;
        EXPECT_EQ(k == 1, md_temp_is_thread_arena(a));
        md_system_t sys = { .alloc = a };
        md_system_state_t st = { .alloc = a };
        ASSERT_TRUE(md_gro_system_init_from_file(&sys, &st, md_str_from_cstr(path), NULL));
        ASSERT_TRUE(md_system_infer(&sys, &st, test_executor(&threads)));
        EXPECT_TRUE(bonds_threads_same(&ref, &sys));
        const md_molecule_data_t* m = &sys.molecule;
        ASSERT_EQ(rm->count, m->count);
        EXPECT_EQ(0, memcmp(rm->offset, m->offset, (rm->count + 1) * sizeof(*rm->offset)));
        {
            // Of either form (md_molecule_data_t, COMPACT): as arrays
            const int32_t *ra = NULL, *rp = NULL, *ma = NULL, *mp = NULL;
            md_molecule_data_expand(rm, ref.atom.count, &ra, &rp, NULL, a);
            md_molecule_data_expand(m, sys.atom.count, &ma, &mp, NULL, a);
            EXPECT_EQ(0, memcmp(ra, ma, ref.atom.count * sizeof(int32_t)));
            EXPECT_EQ(0, memcmp(rp, mp, ref.atom.count * sizeof(int32_t)));
        }
        EXPECT_EQ(rm->structure_count, m->structure_count);
        EXPECT_EQ(0, memcmp(rm->structure_idx, m->structure_idx, rm->count * sizeof(*rm->structure_idx)));
        EXPECT_TRUE(md_system_molecule_structures_valid(&sys));
        md_temp_end(temp);
    }
    md_vm_arena_destroy(alloc);
}

UTEST(bonds, reference_systems) {
    reference_systems_t refsys;
    reference_systems_load(&refsys);
    EXPECT_EQ(152,      refsys.mol_ala.bond.count);
    EXPECT_EQ(55,       refsys.mol_pftaa.bond.count);
    EXPECT_EQ(40,       refsys.mol_nucleotides.bond.count);
    EXPECT_EQ(163504,   refsys.mol_centered.bond.count);
    reference_systems_free(&refsys);
}

// Bond inference marks what it produces as of origin MD_BOND_ORIGIN_INFERRED, and the bonds are those inferred with
// those given (md_bond_merge): a bond given (read from a file, user defined, from a topology) is kept, is never
// duplicated by an inferred bond naming the same pair, and survives an inference that cannot run.
UTEST(bonds, infer_bonds_replaces_only_inferred) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));

    // Four carbons 1.5A apart along x: inference finds 0-1, 1-2, 2-3
    md_system_t sys = { .alloc = alloc };
    md_particle_type_find_or_add(&sys.atom.type, MD_STR_LIT("?"), 0, 0, 0, 0, 0, alloc);
    md_particle_type_idx_t c = md_particle_type_find_or_add(&sys.atom.type, MD_STR_LIT("C"), 6, 12.011f, 0.76f, 0, 0, alloc);
    for (int i = 0; i < 5; ++i) {
        md_array_push(sys.atom.type_idx, c, alloc);
        md_array_push(sys.atom.flags, MD_ATOM_FLAG_NONE, alloc);
        sys.atom.count += 1;
    }
    float x[] = {0.0f, 1.5f, 3.0f, 4.5f, 20.0f};
    float y[] = {0, 0, 0, 0, 0};
    float z[] = {0, 0, 0, 0, 0};
    md_float3_t xyz[5];
    md_system_state_t state = { .num_atoms = 5, .xyz = pack_xyz(xyz, x, y, z, 5) };

    md_bond_list_t inferred = {0};
    md_bond_infer(&inferred, &sys, &state, alloc, NULL);
    ASSERT_EQ(md_bond_list_count(&inferred), 3u);
    for (size_t i = 0; i < md_bond_list_count(&inferred); ++i) {
        EXPECT_EQ(MD_BOND_ORIGIN_INFERRED, md_bond_origin(inferred.flags[i]));
    }

    // The bonds given: a file bond duplicating an inferred pair, a file bond inference would never find, a user bond
    // and a topology bond
    md_bond_list_t given = {0};
    const md_atom_pair_t kept_pairs[] = {{{1, 2}}, {{3, 4}}, {{0, 4}}, {{2, 4}}};
    const md_bond_flags_t kept_flags[] = {MD_BOND_FLAG_NONE, MD_BOND_FLAG_NONE, md_bond_flags_set_origin(MD_BOND_FLAG_NONE, MD_BOND_ORIGIN_USER), md_bond_flags_set_origin(MD_BOND_FLAG_NONE, MD_BOND_ORIGIN_TOPOLOGY)};
    for (size_t i = 0; i < 4; ++i) {
        md_array_push(given.pairs, kept_pairs[i], alloc);
        md_array_push(given.flags, kept_flags[i], alloc);
    }

    md_bond_data_t merged = {0};
    md_bond_merge(&merged, &given, NULL, &inferred, NULL, sys.atom.count, alloc);
    sys.bond = merged;

    // The four given bonds in their order, then the inferred 0-1 and 2-3 (1-2 is given): the most stable first
    ASSERT_EQ(sys.bond.count, 6u);
    for (size_t i = 0; i < 4; ++i) {
        EXPECT_EQ(md_bond_pair(&sys.bond, (md_bond_idx_t)(i)).idx[0], kept_pairs[i].idx[0]);
        EXPECT_EQ(md_bond_pair(&sys.bond, (md_bond_idx_t)(i)).idx[1], kept_pairs[i].idx[1]);
        EXPECT_EQ((int)md_bond_flags(&sys.bond, (md_bond_idx_t)(i)), (int)kept_flags[i]);
    }
    for (size_t i = 4; i < 6; ++i) EXPECT_EQ(MD_BOND_ORIGIN_INFERRED, md_bond_origin(md_bond_flags(&sys.bond, (md_bond_idx_t)(i))));

    // Atoms whose bonds are given complete get none inferred between them: of 0, 1, 2 the inferred 0-1 goes
    const uint8_t complete[5] = {1, 1, 1, 0, 0};
    md_bond_data_t partial = {0};
    md_bond_merge(&partial, &given, NULL, &inferred, complete, sys.atom.count, alloc);
    EXPECT_EQ(5u, partial.count);
    EXPECT_EQ(-1, md_bond_find(&partial, 0, 1));
    EXPECT_NE(-1, md_bond_find(&partial, 2, 3));

    // The user's edits: the inferred 2-3 and the given 3-4 removed, and a bond of 1-2 added in place of the one given.
    // The given first, then the inferred, then the user's.
    md_bond_list_t edits = {0};
    const md_bond_flags_t user = md_bond_flags_set_origin(MD_BOND_FLAG_NONE, MD_BOND_ORIGIN_USER);
    md_bond_list_push(&edits, 3, 2, md_bond_flags_set_origin(MD_BOND_FLAG_NONE, MD_BOND_ORIGIN_INFERRED) | MD_BOND_FLAG_INACTIVE, alloc);
    md_bond_list_push(&edits, 3, 4, MD_BOND_FLAG_INACTIVE, alloc);
    md_bond_list_push(&edits, 2, 1, user, alloc);
    md_bond_data_t edited = {0};
    md_bond_merge(&edited, &given, &edits, &inferred, NULL, sys.atom.count, alloc);
    ASSERT_EQ(4u, edited.count);
    const md_atom_pair_t edited_pairs[] = {{{0, 4}}, {{2, 4}}, {{0, 1}}, {{2, 1}}};
    for (size_t i = 0; i < 4; ++i) {
        EXPECT_EQ(edited.explicit_pairs[i].idx[0], edited_pairs[i].idx[0]);
        EXPECT_EQ(edited.explicit_pairs[i].idx[1], edited_pairs[i].idx[1]);
        EXPECT_FALSE(edited.explicit_flags[i] & MD_BOND_FLAG_INACTIVE);
    }
    EXPECT_EQ((int)user, (int)edited.explicit_flags[3]);

    // No coordinates: nothing is inferred, the bonds given are still there
    md_system_state_t empty = { .num_atoms = 5 };
    md_bond_list_t none = {0};
    md_bond_data_t kept = {0};
    EXPECT_FALSE(md_bond_infer(&none, &sys, &empty, alloc, NULL));
    md_bond_merge(&kept, &given, NULL, &none, NULL, sys.atom.count, alloc);
    sys.bond = kept;
    EXPECT_EQ(sys.bond.count, 4u);

    md_vm_arena_destroy(alloc);
}

// A bond's index changes only when bonds as stable as it or more do: the given first, then the inferred, then the
// user's, in each range. Inferred again, the given keep theirs; a bond added, the given and the inferred keep theirs.
UTEST(bonds, indices_by_stability) {
    md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    const size_t n = 20;
    const md_bond_flags_t hb = md_bond_flags_set_kind(MD_BOND_FLAG_NONE, MD_BOND_KIND_HYDROGEN);
    const md_bond_flags_t inf = md_bond_flags_set_origin(MD_BOND_FLAG_NONE, MD_BOND_ORIGIN_INFERRED);
    const md_bond_flags_t user = md_bond_flags_set_origin(MD_BOND_FLAG_NONE, MD_BOND_ORIGIN_USER);
    md_bond_list_t given = {0}, inferred_a = {0}, inferred_b = {0}, edits = {0};
    md_bond_list_push(&given, 10, 11, MD_BOND_FLAG_NONE, alloc);
    md_bond_list_push(&given, 12, 13, MD_BOND_FLAG_NONE, alloc);
    md_bond_list_push(&given, 14, 15, hb, alloc);                  // An interaction the file gives
    for (int i = 0; i < 6; ++i) md_bond_list_push(&inferred_a, i, i + 1, inf, alloc);
    // Inferred again: one bond fewer at the start, one more at the end
    for (int i = 1; i < 8; ++i) md_bond_list_push(&inferred_b, i, i + 1, inf, alloc);

    md_bond_data_t a = {0}, b = {0}, c = {0};
    md_bond_merge(&a, &given, NULL, &inferred_a, NULL, n, alloc);
    md_bond_merge(&b, &given, NULL, &inferred_b, NULL, n, alloc);
    ASSERT_EQ(8u, a.count);
    ASSERT_EQ(1u, a.interaction_count);
    // The given first, in their order, whatever is inferred
    for (size_t i = 0; i < 2; ++i) {
        EXPECT_EQ(a.explicit_pairs[i].idx[0], given.pairs[i].idx[0]);
        EXPECT_EQ(b.explicit_pairs[i].idx[0], given.pairs[i].idx[0]);
    }
    EXPECT_EQ(MD_BOND_ORIGIN_INFERRED, md_bond_origin(a.explicit_flags[2]));
    EXPECT_EQ(14, a.explicit_pairs[a.count].idx[0]);

    // A bond added: the given and the inferred keep their indices; the interactions move on by one
    md_bond_list_push(&edits, 16, 17, user, alloc);
    md_bond_merge(&c, &given, &edits, &inferred_a, NULL, n, alloc);
    ASSERT_EQ(a.count + 1, c.count);
    for (size_t i = 0; i < a.count; ++i) {
        EXPECT_EQ(a.explicit_pairs[i].idx[0], c.explicit_pairs[i].idx[0]);
        EXPECT_EQ(a.explicit_pairs[i].idx[1], c.explicit_pairs[i].idx[1]);
    }
    EXPECT_EQ(16, c.explicit_pairs[a.count].idx[0]);
    EXPECT_EQ(14, c.explicit_pairs[c.count].idx[0]);
    md_arena_allocator_destroy(alloc);
}

// The bonds a user adds are apart from those the data gives (md_system_t::bond_edit): a topology's many bonds are not
// copied for a few more, which in the arena of the system would keep the old copy, and stay as the data gave them
UTEST(bonds, user_bonds_apart_from_given) {
    md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_tpr_system_init_from_file(&sys, &st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/tpr/peptide_tip3p.tpr"), NULL));
    const size_t count = md_bond_list_count(&sys.given_bond);
    ASSERT_GT(count, (size_t)0);
    const md_atom_pair_t* pairs = sys.given_bond.pairs;
    const md_bond_flags_t* flags = sys.given_bond.flags;
    const md_bond_flags_t user = md_bond_flags_set_origin(MD_BOND_FLAG_NONE, MD_BOND_ORIGIN_USER);
    for (int i = 0; i < 8; ++i) {
        EXPECT_TRUE(md_system_bond_insert(&sys, i, (md_atom_idx_t)(sys.atom.count - 1 - i), user));
    }
    // A pair the data gives is not given twice
    const md_atom_pair_t g = sys.given_bond.pairs[0];
    EXPECT_FALSE(md_system_bond_insert(&sys, g.idx[1], g.idx[0], user));
    EXPECT_EQ(count, md_bond_list_count(&sys.given_bond));
    EXPECT_TRUE(pairs == sys.given_bond.pairs);
    EXPECT_TRUE(flags == sys.given_bond.flags);
    EXPECT_EQ(8u, md_bond_list_count(&sys.bond_edit));

    // Inferred, the bonds are those of both. The user's bond removed is gone; the data's is removed, and stays as the
    // data gave it
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    for (int i = 0; i < 8; ++i) {
        EXPECT_GE(md_system_bond_find(&sys, i, (md_atom_idx_t)(sys.atom.count - 1 - i)), 0);
    }
    EXPECT_TRUE(md_system_bond_remove(&sys, 0, (md_atom_idx_t)(sys.atom.count - 1), user));
    EXPECT_EQ(7u, md_bond_list_count(&sys.bond_edit));
    EXPECT_EQ(0u, edits_of(&sys, false, true));
    EXPECT_TRUE(md_system_bond_remove(&sys, g.idx[0], g.idx[1], sys.given_bond.flags[0]));
    EXPECT_FALSE(md_system_bond_remove(&sys, g.idx[1], g.idx[0], sys.given_bond.flags[0]));
    EXPECT_EQ(1u, edits_of(&sys, false, true));
    EXPECT_EQ(count, md_bond_list_count(&sys.given_bond));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    EXPECT_EQ(-1, md_system_bond_find(&sys, g.idx[0], g.idx[1]));
    EXPECT_EQ(-1, md_system_bond_find(&sys, 0, (md_atom_idx_t)(sys.atom.count - 1)));
    // Of what is removed, a bond the user adds is the user's
    EXPECT_TRUE(md_system_bond_insert(&sys, g.idx[0], g.idx[1], user));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    const md_bond_idx_t back = md_system_bond_find(&sys, g.idx[0], g.idx[1]);
    ASSERT_GE(back, 0);
    EXPECT_EQ(MD_BOND_ORIGIN_USER, md_bond_origin(md_system_bond_flags(&sys, back)));
    md_system_free(&sys);
    md_arena_allocator_destroy(alloc);
}

// Bonds held compact (md_bond_data_t, COMPACT) read as their expanded arrays do, through every accessor: md_bond_pair,
// md_bond_flags, md_bond_walk, md_bond_get and the connectivity of md_bond_iter
static void compact_agrees(int* utest_result, const md_bond_data_t* bd, size_t N) {
    md_allocator_i* heap = md_get_heap_allocator();
    md_bond_data_t x = {0};
    md_bond_data_expand(&x, bd, N, heap);
    const size_t total = bd->count + bd->interaction_count;
    md_atom_pair_t* pairs = md_alloc(heap, (total + 1) * sizeof(md_atom_pair_t));
    md_bond_flags_t* flags = md_alloc(heap, (total + 1) * sizeof(md_bond_flags_t));
    md_bond_get(pairs, flags, bd, 0, total);
    int bad = 0;
    md_atom_pair_t wp;
    md_bond_flags_t wf;
    for (md_bond_walk_t w = md_bond_walk(bd, 0, total); md_bond_walk_next(&w, &wp, &wf);) {
        const size_t i = w.idx - 1;
        const md_atom_pair_t p = md_bond_pair(bd, (md_bond_idx_t)i);
        bad += p.idx[0] != x.explicit_pairs[i].idx[0] || p.idx[1] != x.explicit_pairs[i].idx[1];
        bad += md_bond_flags(bd, (md_bond_idx_t)i) != x.explicit_flags[i];
        bad += wp.idx[0] != p.idx[0] || wp.idx[1] != p.idx[1] || wf != x.explicit_flags[i];
        bad += pairs[i].idx[0] != p.idx[0] || pairs[i].idx[1] != p.idx[1] || flags[i] != wf;
    }
    for (size_t a = 0; a < N; ++a) {
        md_bond_iter_t c = md_bond_iter(bd, a), e = md_bond_iter(&x, a);
        bad += (c.end_idx - c.i) != (e.end_idx - e.i);
        for (; md_bond_iter_has_next(&c) && md_bond_iter_has_next(&e); md_bond_iter_next(&c), md_bond_iter_next(&e)) {
            bad += md_bond_iter_atom_index(&c) != md_bond_iter_atom_index(&e);
            bad += md_bond_iter_bond_index(&c) != md_bond_iter_bond_index(&e);
            bad += md_bond_iter_bond_flags(&c) != md_bond_iter_bond_flags(&e);
            const md_atom_pair_t p = md_bond_pair(bd, md_bond_iter_bond_index(&c));
            bad += !((p.idx[0] == (int32_t)a && p.idx[1] == md_bond_iter_atom_index(&c)) || (p.idx[1] == (int32_t)a && p.idx[0] == md_bond_iter_atom_index(&c)));
        }
    }
    EXPECT_EQ(0, bad);
    md_bond_data_free(&x, heap);
    md_free(heap, pairs, (total + 1) * sizeof(md_atom_pair_t));
    md_free(heap, flags, (total + 1) * sizeof(md_bond_flags_t));
}

UTEST(bonds, compact_reads_as_explicit) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    {
        // Chains of amyloid and their ligands, inferred: compact, a template per structure, fewer than the molecules
        md_system_t sys = { .alloc = alloc };
        md_system_state_t st = { .alloc = alloc };
        ASSERT_TRUE(md_gro_system_init_from_file(&sys, &st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/centered.gro"), NULL));
        ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
        ASSERT_TRUE(md_bond_data_compact(&sys.bond));
        EXPECT_LT(sys.bond.tmpl_count, md_system_molecule_count(&sys));
        EXPECT_GT(sys.bond.compact_count, 0u);
        compact_agrees(utest_result, &sys.bond, sys.atom.count);
        EXPECT_TRUE(md_system_molecule_structures_valid(&sys));
        md_system_free(&sys);
    }
    {
        // Three chains of four, the last with a bond given the other way round: the same structure, but a template
        // of its own, so that the bonds read as they were given
        md_system_t sys = { .alloc = alloc };
        sys.atom.count = 12;
        md_allocator_i* dalloc = md_system_derived_alloc(&sys);
        const md_atom_pair_t pairs[] = { {{0, 1}}, {{1, 2}}, {{2, 3}}, {{4, 5}}, {{5, 6}}, {{6, 7}}, {{8, 9}}, {{10, 9}}, {{10, 11}} };
        for (size_t b = 0; b < MD_COUNTOF(pairs); ++b) {
            md_array_push(sys.bond.explicit_pairs, pairs[b], dalloc);
            md_array_push(sys.bond.explicit_flags, MD_BOND_FLAG_NONE, dalloc);
        }
        sys.bond.count = MD_COUNTOF(pairs);
        md_bond_build_connectivity(&sys.bond, sys.atom.count, dalloc);
        ASSERT_TRUE(test_infer_molecules(&sys));
        ASSERT_EQ(3u, md_system_molecule_count(&sys));
        md_bond_data_t c = {0};
        ASSERT_TRUE(md_bond_compact(&c, &sys.bond, &sys.molecule, sys.atom.count, dalloc));
        EXPECT_EQ(2u, c.tmpl_count);
        EXPECT_EQ(9u, c.compact_count);
        compact_agrees(utest_result, &c, sys.atom.count);
        const md_atom_pair_t p = md_bond_pair(&c, md_bond_find(&c, 9, 10));
        EXPECT_EQ(10, p.idx[0]);
        EXPECT_EQ(9, p.idx[1]);
        md_system_free(&sys);
    }
    md_vm_arena_destroy(alloc);
}

// The records of a, as arrays, are those of b
static void lists_agree(int* utest_result, const md_bond_list_t* a, const md_bond_list_t* b) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_bond_list_t x, y;
    md_bond_list_expand(&x, a, alloc);
    md_bond_list_expand(&y, b, alloc);
    ASSERT_EQ(md_bond_list_count(&y), md_bond_list_count(&x));
    ASSERT_EQ(md_array_size(y.pairs), md_array_size(x.pairs));
    for (size_t i = 0; i < md_array_size(x.pairs); ++i) {
        EXPECT_EQ(y.pairs[i].idx[0], x.pairs[i].idx[0]);
        EXPECT_EQ(y.pairs[i].idx[1], x.pairs[i].idx[1]);
        EXPECT_EQ(y.flags[i], x.flags[i]);
    }
    md_vm_arena_destroy(alloc);
}

UTEST(bonds, given_compact) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    {
        // Three chains of four: the second with its bonds listed in another order, a template of its own; the third
        // as the first, kinds and all
        md_system_t sys = { .alloc = alloc };
        sys.atom.count = 12;
        md_allocator_i* dalloc = md_system_derived_alloc(&sys);
        const md_atom_pair_t pairs[] = { {{0, 1}}, {{1, 2}}, {{2, 3}}, {{5, 6}}, {{4, 5}}, {{6, 7}}, {{8, 9}}, {{9, 10}}, {{10, 11}} };
        md_bond_list_t given = {0};
        for (size_t b = 0; b < MD_COUNTOF(pairs); ++b) {
            const md_bond_flags_t f = md_bond_flags_set_origin((md_bond_flags_t)(b % 3 == 2 ? MD_BOND_KIND_ELASTIC : MD_BOND_KIND_COVALENT), MD_BOND_ORIGIN_TOPOLOGY);
            md_array_push(sys.bond.explicit_pairs, pairs[b], dalloc);
            md_array_push(sys.bond.explicit_flags, MD_BOND_FLAG_NONE, dalloc);
            md_bond_list_push(&given, pairs[b].idx[0], pairs[b].idx[1], f, alloc);
        }
        sys.bond.count = MD_COUNTOF(pairs);
        md_bond_build_connectivity(&sys.bond, sys.atom.count, dalloc);
        ASSERT_TRUE(test_infer_molecules(&sys));
        ASSERT_EQ(3u, md_system_molecule_count(&sys));

        md_bond_list_t c = {0};
        ASSERT_TRUE(md_bond_list_compact(&c, &given, &sys.molecule, alloc));
        EXPECT_TRUE(md_bond_list_is_compact(&c));
        EXPECT_EQ(9u, md_bond_list_count(&c));
        EXPECT_EQ(3u, c.unit_count);
        EXPECT_EQ(2u, c.tmpl_count);
        EXPECT_EQ(NULL, c.pairs);
        lists_agree(utest_result, &c, &given);

        // Not compact: a bond between two molecules, and the molecules out of their order
        md_bond_list_t across = {0}, back = {0};
        md_bond_list_push(&across, 0, 1, MD_BOND_FLAG_NONE, alloc);
        md_bond_list_push(&across, 3, 4, MD_BOND_FLAG_NONE, alloc);
        EXPECT_FALSE(md_bond_list_compact(&c, &across, &sys.molecule, alloc));
        md_bond_list_push(&back, 4, 5, MD_BOND_FLAG_NONE, alloc);
        md_bond_list_push(&back, 0, 1, MD_BOND_FLAG_NONE, alloc);
        EXPECT_FALSE(md_bond_list_compact(&c, &back, &sys.molecule, alloc));
        md_system_free(&sys);
    }
    {
        // A topology's bonds, kept compact by the inference; inferred again, the same bonds; copied, the same
        md_system_t sys = { .alloc = alloc };
        md_system_state_t st = { .alloc = alloc };
        ASSERT_TRUE(md_tpr_system_init_from_file(&sys, &st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/martini/martini2_lipids.tpr"), NULL));
        md_bond_list_t loaded = {0};
        md_array_push_array(loaded.pairs, sys.given_bond.pairs, md_array_size(sys.given_bond.pairs), alloc);
        md_array_push_array(loaded.flags, sys.given_bond.flags, md_array_size(sys.given_bond.flags), alloc);
        ASSERT_GT(md_bond_list_count(&loaded), 0u);

        ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
        ASSERT_TRUE(md_bond_list_is_compact(&sys.given_bond));
        EXPECT_LT(md_array_size(sys.given_bond.tmpl_pairs), md_bond_list_count(&loaded));
        lists_agree(utest_result, &sys.given_bond, &loaded);

        md_bond_data_t first = {0};
        md_bond_data_copy(&first, &sys.bond, alloc);
        ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
        ASSERT_EQ(first.count + first.interaction_count, sys.bond.count + sys.bond.interaction_count);
        for (size_t i = 0; i < first.count + first.interaction_count; ++i) {
            const md_atom_pair_t p = md_bond_pair(&first, (md_bond_idx_t)i), q = md_bond_pair(&sys.bond, (md_bond_idx_t)i);
            EXPECT_EQ(p.idx[0], q.idx[0]);
            EXPECT_EQ(p.idx[1], q.idx[1]);
            EXPECT_EQ(md_bond_flags(&first, (md_bond_idx_t)i), md_bond_flags(&sys.bond, (md_bond_idx_t)i));
        }
        lists_agree(utest_result, &sys.given_bond, &loaded);

        // A bond added by hand where the topology gives one is refused, compact as the list is
        const md_atom_pair_t g = loaded.pairs[0];
        EXPECT_FALSE(md_system_bond_insert(&sys, g.idx[1], g.idx[0], MD_BOND_FLAG_NONE));

        md_system_t copy = { .alloc = alloc };
        ASSERT_TRUE(md_system_copy(&copy, &sys));
        lists_agree(utest_result, &copy.given_bond, &loaded);
        md_system_free(&copy);
        md_system_free(&sys);
    }
    md_vm_arena_destroy(alloc);
}
