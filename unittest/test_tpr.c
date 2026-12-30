#include "utest.h"
#include <string.h>
#include <math.h>

#include <md_tpr.h>
#include <md_gro.h>
#include <md_xdr.h>
#include <md_system.h>
#include <md_infer.h>
#include <md_nonbonded.h>

#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_file.h>
#include <core/md_str.h>

#define TPR_DIR MD_UNITTEST_DATA_DIR "/tpr/"

// The dipeptide has 46 atoms and 47 bonds, the rest is water and four ions
#define PEPTIDE_ATOMS 46
#define PEPTIDE_BONDS 47

UTEST(xdr, cursor) {
    // 7 (int), -2 (int), 'abcde' as an XDR string, 1.5f, the hyper 0x0000000100000002
    const uint8_t buf[] = {
        0,0,0,7,  0xFF,0xFF,0xFF,0xFE,  0,0,0,5, 'a','b','c','d', 'e',0,0,0,  0x3F,0xC0,0,0,  0,0,0,1, 0,0,0,2,
    };
    md_xdr_t xdr = md_xdr_init(buf, sizeof(buf));
    int32_t i;
    uint32_t u;
    md_str_t str;
    float f;
    int64_t h;
    EXPECT_TRUE(md_xdr_read_i32(&xdr, &i));
    EXPECT_EQ(7, i);
    EXPECT_TRUE(md_xdr_read_i32(&xdr, &i));
    EXPECT_EQ(-2, i);
    EXPECT_TRUE(md_xdr_read_string(&xdr, &str, 64));
    EXPECT_TRUE(md_str_eq(str, MD_STR_LIT("abcde")));
    EXPECT_EQ(20u, xdr.pos);   // Padded to a multiple of 4
    EXPECT_TRUE(md_xdr_read_f32(&xdr, &f));
    EXPECT_EQ(1.5f, f);
    EXPECT_TRUE(md_xdr_read_i64(&xdr, &h));
    EXPECT_EQ((int64_t)0x100000002LL, h);
    EXPECT_EQ(0u, md_xdr_remaining(&xdr));

    // Past the end: fails, stays failed, and leaves the value zeroed
    EXPECT_FALSE(md_xdr_read_u32(&xdr, &u));
    EXPECT_EQ(0u, u);
    EXPECT_FALSE(md_xdr_ok(&xdr));

    // A string longer than allowed fails without moving the cursor
    xdr = md_xdr_init(buf + 8, sizeof(buf) - 8);
    EXPECT_FALSE(md_xdr_read_string(&xdr, &str, 4));
    EXPECT_EQ(0u, xdr.pos);
}

// Checks the system built from a tpr against the .gro gmx writes from the same file
static void compare_with_gro(int* utest_result, const md_system_t* sys, const md_system_state_t* state, md_str_t gro_path) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t gro = { .alloc = alloc };
    md_system_state_t gro_st = { .alloc = alloc };
    ASSERT_TRUE(md_gro_system_init_from_file(&gro, &gro_st, gro_path, NULL));
    ASSERT_EQ(gro.atom.count, sys->atom.count);

    size_t res = 0, gro_res = 0;
    size_t res_mismatch = 0, coord_mismatch = 0;
    for (size_t i = 0; i < sys->atom.count; ++i) {
        while (res + 1 < sys->residue.count && sys->residue.atom_offset[res + 1] <= i) res++;
        while (gro_res + 1 < gro.residue.count && gro.residue.atom_offset[gro_res + 1] <= i) gro_res++;
        if (!md_str_eq(md_system_residue_name(sys, res), md_system_residue_name(&gro, gro_res)) || sys->residue.seq_id[res] != gro.residue.seq_id[gro_res]) {
            res_mismatch += 1;
        }
        // A .gro has three decimals in nm
        if (fabsf(state->xyz[i].x - gro_st.xyz[i].x) > 0.006f || fabsf(state->xyz[i].y - gro_st.xyz[i].y) > 0.006f || fabsf(state->xyz[i].z - gro_st.xyz[i].z) > 0.006f) {
            coord_mismatch += 1;
        }
    }
    EXPECT_EQ(0u, res_mismatch);
    EXPECT_EQ(0u, coord_mismatch);
    EXPECT_NEAR(gro_st.unitcell.x, state->unitcell.x, 0.006);
    EXPECT_NEAR(gro_st.unitcell.y, state->unitcell.y, 0.006);
    EXPECT_NEAR(gro_st.unitcell.z, state->unitcell.z, 0.006);

    md_vm_arena_destroy(alloc);
}

UTEST(tpr, parse_tip3p) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));

    md_tpr_data_t data = {0};
    ASSERT_TRUE(md_tpr_data_parse_file(&data, MD_STR_LIT(TPR_DIR "peptide_tip3p.tpr"), arena));
    EXPECT_EQ(129, data.file_version);
    EXPECT_FALSE(data.double_precision);
    EXPECT_TRUE(md_str_eq(data.name, MD_STR_LIT("Protein in water")));
    EXPECT_EQ(1577u, data.num_atoms);
    EXPECT_EQ(MD_TPR_PBC_XYZ, data.pbc);
    EXPECT_TRUE(data.has_box);
    EXPECT_NEAR(2.5238f, data.box[0][0], 1e-4f);
    EXPECT_TRUE(data.x != NULL);

    ASSERT_EQ(4u, data.num_moltypes);
    ASSERT_EQ(4u, data.num_molblocks);
    const md_tpr_moltype_t* prot = &data.moltypes[0];
    const md_tpr_moltype_t* sol  = &data.moltypes[1];
    EXPECT_TRUE(md_str_eq(prot->name, MD_STR_LIT("Protein_chain_U")));
    EXPECT_EQ(PEPTIDE_ATOMS, (int)prot->num_atoms);
    EXPECT_EQ(2u, prot->num_residues);
    EXPECT_EQ(PEPTIDE_BONDS, (int)prot->num_bonds);
    EXPECT_TRUE(md_str_eq(prot->residues[0].name, MD_STR_LIT("TRP")));
    EXPECT_EQ(221, prot->residues[0].nr);
    EXPECT_TRUE(md_str_eq(prot->atoms[0].name, MD_STR_LIT("N")));
    EXPECT_TRUE(md_str_eq(prot->atoms[0].type, MD_STR_LIT("N3")));
    EXPECT_EQ(7, prot->atoms[0].atomic_number);
    EXPECT_NEAR(14.01f, prot->atoms[0].mass, 1e-4f);

    // SETTLE water: two O-H bonds and no H-H
    EXPECT_TRUE(md_str_eq(sol->name, MD_STR_LIT("SOL")));
    ASSERT_EQ(3u, sol->num_atoms);
    ASSERT_EQ(2u, sol->num_bonds);
    EXPECT_EQ(0, sol->bonds[0].idx[0]);
    EXPECT_EQ(1, sol->bonds[0].idx[1]);
    EXPECT_EQ(0, sol->bonds[1].idx[0]);
    EXPECT_EQ(2, sol->bonds[1].idx[1]);
    EXPECT_EQ(509, data.molblocks[1].nmol);

    double total_charge = 0;
    for (size_t b = 0; b < data.num_molblocks; ++b) {
        const md_tpr_moltype_t* mt = &data.moltypes[data.molblocks[b].moltype];
        for (size_t i = 0; i < mt->num_atoms; ++i) total_charge += mt->atoms[i].charge * data.molblocks[b].nmol;
    }
    EXPECT_NEAR(0.0, total_charge, 1e-3);

    md_arena_allocator_destroy(arena);
}

UTEST(tpr, system_tip3p) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    md_system_t sys = { .alloc = arena };
    md_system_state_t state = { .alloc = arena };

    ASSERT_TRUE(md_tpr_system_init_from_file(&sys, &state, MD_STR_LIT(TPR_DIR "peptide_tip3p.tpr"), NULL));
    EXPECT_EQ(1577u, sys.atom.count);
    EXPECT_EQ(1577u, state.num_atoms);
    EXPECT_EQ(2u + 509u + 4u, sys.residue.count);
    // The topology's bonds, given, and every atom has those alone
    EXPECT_EQ((size_t)PEPTIDE_BONDS + 509 * 2, md_bond_list_count(&sys.given_bond));
    for (size_t i = 0; i < md_bond_list_count(&sys.given_bond); ++i) {
        EXPECT_EQ(MD_BOND_ORIGIN_TOPOLOGY, md_bond_origin(sys.given_bond.flags[i]));
    }
    for (size_t i = 0; i < sys.atom.count; ++i) EXPECT_TRUE(md_atom_bonds_complete(&sys.atom, i));

    // Every atom has its element from the topology
    size_t unknown = 0;
    for (size_t i = 0; i < sys.atom.count; ++i) {
        if (md_particle_type_atomic_number(&sys.atom.type, sys.atom.type_idx[i]) == 0) unknown += 1;
    }
    EXPECT_EQ(0u, unknown);

    const md_attribute_t* charge = md_attributes_find(&sys.attributes, MD_STR_LIT("atom/charge"));
    EXPECT_TRUE(charge != NULL);
    // Mass lives on the type, and is exact there: no per atom copy
    EXPECT_TRUE(md_attributes_find(&sys.attributes, MD_STR_LIT("atom/mass")) == NULL);
    EXPECT_NEAR(14.01f, md_atom_mass(&sys.atom, 0), 1e-4f);         // N
    EXPECT_NEAR(16.0f, md_atom_mass(&sys.atom, PEPTIDE_ATOMS), 1e-4f);     // OW
    // The force field type travels with the type; the sentinel type has none
    EXPECT_EQ(sys.atom.type.count, md_array_size(sys.atom.type.ff_type));
    EXPECT_TRUE(md_str_eq(md_particle_type_ff_type(&sys.atom.type, sys.atom.type_idx[0]), MD_STR_LIT("N3")));
    EXPECT_TRUE(md_str_empty(md_particle_type_ff_type(&sys.atom.type, 0)));

    // No coarse grained types in an all-atom system
    EXPECT_FALSE(md_system_is_coarse_grained(&sys));

    // Residue names, numbers (the waters and ions renumbered the way gmx does) and coordinates
    compare_with_gro(utest_result, &sys, &state, MD_STR_LIT(TPR_DIR "peptide_tip3p.gro"));

    // What a caller does next: the bonds are those given, none inferred. One structure per molecule.
    md_system_infer(&sys, &state, NULL);
    EXPECT_EQ((size_t)PEPTIDE_BONDS + 509 * 2, sys.bond.count);
    EXPECT_EQ(1u + 509u + 4u, md_system_molecule_count(&sys));
    md_system_free(&sys);

    md_arena_allocator_destroy(arena);
}

UTEST(tpr, double_precision) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    md_tpr_data_t s = {0};
    md_tpr_data_t d = {0};
    ASSERT_TRUE(md_tpr_data_parse_file(&s, MD_STR_LIT(TPR_DIR "peptide_tip3p.tpr"), arena));
    ASSERT_TRUE(md_tpr_data_parse_file(&d, MD_STR_LIT(TPR_DIR "peptide_tip3p_double.tpr"), arena));
    EXPECT_TRUE(d.double_precision);
    ASSERT_EQ(s.num_atoms, d.num_atoms);
    ASSERT_EQ(s.num_moltypes, d.num_moltypes);
    for (size_t t = 0; t < s.num_moltypes; ++t) {
        EXPECT_EQ(s.moltypes[t].num_atoms, d.moltypes[t].num_atoms);
        EXPECT_EQ(s.moltypes[t].num_bonds, d.moltypes[t].num_bonds);
    }
    float max_diff = 0;
    for (size_t i = 0; i < s.num_atoms * 3; ++i) {
        max_diff = MD_MAX(max_diff, fabsf(s.x[i] - d.x[i]));
    }
    EXPECT_LT(max_diff, 1e-5f);
    md_arena_allocator_destroy(arena);
}

UTEST(tpr, virtual_sites) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    md_system_t sys = { .alloc = arena };
    md_system_state_t state = { .alloc = arena };

    ASSERT_TRUE(md_tpr_system_init_from_file(&sys, &state, MD_STR_LIT(TPR_DIR "peptide_tip4p.tpr"), NULL));
    EXPECT_EQ(2074u, sys.atom.count);
    // TIP4P: the two O-H bonds of the SETTLE. The charge site is not bonded, as when read from coordinates.
    EXPECT_EQ((size_t)PEPTIDE_BONDS + 506 * 2, md_bond_list_count(&sys.given_bond));

    // The first water: OW HW1 HW2 MW, the virtual site with no element, no radius and no bond
    const size_t ow = PEPTIDE_ATOMS;
    EXPECT_EQ(8, md_particle_type_atomic_number(&sys.atom.type, sys.atom.type_idx[ow]));
    EXPECT_EQ(0, md_particle_type_atomic_number(&sys.atom.type, sys.atom.type_idx[ow + 3]));
    EXPECT_EQ(MD_PARTICLE_VIRTUAL_SITE, md_atom_particle_kind(&sys.atom, ow + 3));
    EXPECT_EQ(0.0f, md_atom_radius(&sys.atom, ow + 3));
    for (size_t i = 0; i < md_bond_list_count(&sys.given_bond); ++i) {
        EXPECT_NE((md_atom_idx_t)(ow + 3), sys.given_bond.pairs[i].idx[0]);
        EXPECT_NE((md_atom_idx_t)(ow + 3), sys.given_bond.pairs[i].idx[1]);
    }

    // None is inferred to it, and the site still belongs to its water's structure: one per molecule
    md_system_infer(&sys, &state, NULL);
    EXPECT_EQ((size_t)PEPTIDE_BONDS + 506 * 2, sys.bond.count);
    EXPECT_EQ(1u + 506u + 4u, md_system_molecule_count(&sys));

    compare_with_gro(utest_result, &sys, &state, MD_STR_LIT(TPR_DIR "peptide_tip4p.gro"));
    md_system_free(&sys);
    md_arena_allocator_destroy(arena);
}

// A topology may leave out the atomic number of some or all of its particle types ([atomtypes] without the
// at.num column, as hand written ligand parameters often are). The elements are then inferred from the
// names and masses, and the atoms are not taken for coarse grained beads.
static void expect_elements_as(int* utest_result, const md_system_t* ref, const md_tpr_data_t* data, md_allocator_i* arena) {
    md_system_t sys = { .alloc = arena };
    md_system_state_t state = { .alloc = arena };
    ASSERT_TRUE(md_tpr_system_init_from_data(&sys, &state, data));
    ASSERT_EQ(ref->atom.count, sys.atom.count);
    size_t mismatch = 0;
    size_t coarse = 0;
    for (size_t i = 0; i < sys.atom.count; ++i) {
        mismatch += md_atom_atomic_number(&sys.atom, i) != md_atom_atomic_number(&ref->atom, i);
        coarse   += md_atom_particle_kind(&sys.atom, i) == MD_PARTICLE_BEAD;
    }
    EXPECT_EQ(0u, mismatch);
    EXPECT_EQ(0u, coarse);
}

UTEST(tpr, missing_atomic_numbers) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    md_tpr_data_t data = {0};
    ASSERT_TRUE(md_tpr_data_parse_file(&data, MD_STR_LIT(TPR_DIR "peptide_tip3p.tpr"), arena));

    md_system_t ref = { .alloc = arena };
    md_system_state_t ref_state = { .alloc = arena };
    ASSERT_TRUE(md_tpr_system_init_from_data(&ref, &ref_state, &data));

    // Only the peptide without: a minority of the system, trusted because the rest has elements
    for (size_t i = 0; i < data.moltypes[0].num_atoms; ++i) {
        data.moltypes[0].atoms[i].atomic_number = -1;
    }
    expect_elements_as(utest_result, &ref, &data, arena);

    // None of it: the peptide, water and ions all by name and mass
    for (size_t t = 0; t < data.num_moltypes; ++t) {
        for (size_t i = 0; i < data.moltypes[t].num_atoms; ++i) {
            data.moltypes[t].atoms[i].atomic_number = -1;
        }
    }
    expect_elements_as(utest_result, &ref, &data, arena);

    md_arena_allocator_destroy(arena);
}

UTEST(tpr, corrupt) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    md_allocator_i* heap = md_get_heap_allocator();

    md_file_t file = {0};
    ASSERT_TRUE(md_file_open(&file, MD_STR_LIT(TPR_DIR "peptide_tip4p.tpr"), MD_FILE_READ));
    const size_t size = (size_t)md_file_size(file);
    uint8_t* buf = md_alloc(heap, size);
    ASSERT_EQ(size, md_file_read(file, buf, size));
    md_file_close(&file);

    md_tpr_data_t data = {0};
    EXPECT_TRUE(md_tpr_data_parse_buffer(&data, buf, size, arena));

    // Every truncation fails, and none of them reads out of bounds
    for (size_t len = 0; len < size; len += 97) {
        EXPECT_FALSE(md_tpr_data_parse_buffer(&data, buf, len, arena));
    }

    // Corrupted values anywhere in the body are rejected or survive, but never read out of bounds
    uint8_t* bad = md_alloc(heap, size);
    uint32_t seed = 12345;
    for (int k = 0; k < 400; ++k) {
        md_memcpy(bad, buf, size);
        seed = seed * 1664525u + 1013904223u;
        const size_t pos = 100 + (seed >> 8) % (size - 100);
        bad[pos] ^= (uint8_t)(0x80 | (seed & 0x7F));
        md_tpr_data_parse_buffer(&data, bad, size, arena);
    }
    md_free(heap, bad, size);

    // Not a tpr at all
    EXPECT_FALSE(md_tpr_data_parse_buffer(&data, "This is not a run input file", 28, arena));
    EXPECT_FALSE(md_tpr_data_parse_file(&data, MD_STR_LIT(TPR_DIR "does_not_exist.tpr"), arena));

    md_free(heap, buf, size);
    md_arena_allocator_destroy(arena);
}

// ### SMALL FILES WRITTEN HERE ###
// Two residues of three atoms bonded in a row (N CA C), GLY 1 and GLY 3, as a file of GROMACS 2019 (tpx 116, all of it
// XDR). What the tests vary is given; the rest is the least a file has.

#define SMALL_ATOMS 6

typedef struct small_tpr_t {
    const char* moltype;                    // The system is named 'Small'
    int residue[SMALL_ATOMS];               // Of each atom
    int num_residues;
    int residue_nr[SMALL_ATOMS];            // Of each residue
    const char* type_name[SMALL_ATOMS];
    int num_lists;
    uint8_t list[8];                        // Exclusion lists: a bit for each atom
    int num_tc;                             // Groups of tc-grps, named 'Protein' and 'LIG', and the number of each atom
    int num_tc_atoms;
    int tc[8];
    int num_comm_atoms;                     // The one group of comm-grps, 'Protein'
    int comm[8];
} small_tpr_t;

typedef struct xdr_out_t {
    uint8_t* buf;
    size_t   len;
} xdr_out_t;

static void put_i32(xdr_out_t* o, int32_t v) {
    for (int s = 24; s >= 0; s -= 8) o->buf[o->len++] = (uint8_t)((uint32_t)v >> s);
}

static void put_f32(xdr_out_t* o, float v) {
    int32_t i;
    memcpy(&i, &v, 4);
    put_i32(o, i);
}

static void put_str(xdr_out_t* o, const char* str) {
    const size_t len = strlen(str);
    put_i32(o, (int32_t)len + 1);
    put_i32(o, (int32_t)len);
    for (size_t i = 0; i < (len + 3) / 4 * 4; ++i) o->buf[o->len++] = i < len ? (uint8_t)str[i] : 0;
}

static const char* small_names[] = { "Small", "MOL", "GLY", "N", "CA", "C", "tN", "tCA", "tC", "tX", "tY", "Protein", "LIG", "rest" };

static void put_sym(xdr_out_t* o, const char* str) {
    int32_t i = 0;
    while (strcmp(small_names[i], str) != 0) ++i;
    put_i32(o, i);
}

// Into a buffer of SMALL_TPR_CAP bytes. The number of bytes written.
#define SMALL_TPR_CAP 4096
static size_t write_small_tpr(uint8_t* buf, const small_tpr_t* t) {
    static const char* atom_name[SMALL_ATOMS] = { "N", "CA", "C", "N", "CA", "C" };
    static const int bond[4][2] = { {0, 1}, {1, 2}, {3, 4}, {4, 5} };
    xdr_out_t o = { buf, 0 };

    // Header: precision, version, generation, atoms, tc groups, free energy state, lambda, and that there are a topology
    // and coordinates, and no simulation parameters, velocities, forces or box
    put_str(&o, "VERSION 2019.6");
    put_i32(&o, 4);
    put_i32(&o, 116);
    put_i32(&o, 26);
    put_str(&o, "release");
    put_i32(&o, SMALL_ATOMS);
    put_i32(&o, 0);
    put_i32(&o, 0);
    put_f32(&o, 0.0f);
    const int has[6] = { 0, 1, 1, 0, 0, 0 };
    for (int i = 0; i < 6; ++i) put_i32(&o, has[i]);

    put_i32(&o, (int32_t)MD_COUNTOF(small_names));
    for (size_t i = 0; i < MD_COUNTOF(small_names); ++i) put_str(&o, small_names[i]);
    put_sym(&o, "Small");

    // Three non-bonded types (function 37, Lennard-Jones) and one bond (function 0). The repulsion power, 12, is a double.
    put_i32(&o, 3);
    put_i32(&o, 10);
    for (int i = 0; i < 10; ++i) put_i32(&o, i < 9 ? 37 : 0);
    put_i32(&o, 0x40280000);
    put_i32(&o, 0);
    put_f32(&o, 1.0f);
    for (int i = 0; i < 9; ++i) { put_f32(&o, 1.0e-3f); put_f32(&o, 1.0e-6f); }
    for (int i = 0; i < 4; ++i) put_f32(&o, 0.15f);

    // The molecule type
    put_i32(&o, 1);
    put_sym(&o, t->moltype);
    put_i32(&o, SMALL_ATOMS);
    put_i32(&o, t->num_residues);
    for (int i = 0; i < SMALL_ATOMS; ++i) {
        for (int state = 0; state < 2; ++state) {
            put_f32(&o, i % 3 == 0 ? 14.007f : 12.011f);
            put_f32(&o, 0.1f * (float)(i - 2));
        }
        put_i32(&o, i % 3);
        put_i32(&o, i % 3);
        put_i32(&o, 0);
        put_i32(&o, t->residue[i]);
        put_i32(&o, i % 3 == 0 ? 7 : 6);
    }
    for (int i = 0; i < SMALL_ATOMS; ++i) put_sym(&o, atom_name[i]);
    for (int state = 0; state < 2; ++state) {
        for (int i = 0; i < SMALL_ATOMS; ++i) put_sym(&o, t->type_name[i]);
    }
    for (int i = 0; i < t->num_residues; ++i) {
        put_sym(&o, "GLY");
        put_i32(&o, t->residue_nr[i]);
        put_i32(&o, ' ');
    }
    // The bonds, and the 90 other kinds of interactions of the version, of which there are none
    put_i32(&o, 4 * 3);
    for (int i = 0; i < 4; ++i) { put_i32(&o, 9); put_i32(&o, bond[i][0]); put_i32(&o, bond[i][1]); }
    for (int i = 0; i < 90; ++i) put_i32(&o, 0);
    // Charge groups, each atom one
    put_i32(&o, SMALL_ATOMS);
    for (int i = 0; i <= SMALL_ATOMS; ++i) put_i32(&o, i);
    // Exclusions
    int32_t offset[9] = {0};
    for (int i = 0; i < t->num_lists; ++i) {
        offset[i + 1] = offset[i];
        for (int k = 0; k < SMALL_ATOMS; ++k) offset[i + 1] += (t->list[i] >> k) & 1;
    }
    put_i32(&o, t->num_lists);
    put_i32(&o, offset[t->num_lists]);
    for (int i = 0; i <= t->num_lists; ++i) put_i32(&o, offset[i]);
    for (int i = 0; i < t->num_lists; ++i) {
        for (int k = 0; k < SMALL_ATOMS; ++k) if ((t->list[i] >> k) & 1) put_i32(&o, k);
    }

    // One molecule, without position restraints. No intermolecular interactions, particle types or CMAP grids.
    const int block[] = { 1, 0, 1, SMALL_ATOMS, 0, 0, SMALL_ATOMS, 0, 0, 0, 0 };
    for (size_t i = 0; i < MD_COUNTOF(block); ++i) put_i32(&o, block[i]);

    // Groups: tc-grps is type 0, comm-grps 6. The others are 'rest'.
    for (int i = 0; i < MD_TPR_GROUP_TYPE_COUNT; ++i) {
        const int count = i == MD_TPR_GROUP_TC ? t->num_tc : 1;
        put_i32(&o, count);
        for (int k = 0; k < count; ++k) put_i32(&o, i == MD_TPR_GROUP_TC || i == MD_TPR_GROUP_COMM ? k : 2);
    }
    put_i32(&o, 3);
    put_sym(&o, "Protein");
    put_sym(&o, "LIG");
    put_sym(&o, "rest");
    for (int i = 0; i < MD_TPR_GROUP_TYPE_COUNT; ++i) {
        const int  count = i == MD_TPR_GROUP_TC ? t->num_tc_atoms : i == MD_TPR_GROUP_COMM ? t->num_comm_atoms : 0;
        const int* group = i == MD_TPR_GROUP_TC ? t->tc : t->comm;
        put_i32(&o, count);
        for (int k = 0; k < count; ++k) put_i32(&o, group[k]);
    }

    for (int i = 0; i < SMALL_ATOMS * 3; ++i) put_f32(&o, 0.1f * (float)i);
    return o.len;
}

// As grompp writes it
static const small_tpr_t small_whole = {
    .moltype = "MOL",
    .residue = { 0, 0, 0, 1, 1, 1 },
    .num_residues = 2,
    .residue_nr = { 1, 3 },
    .type_name = { "tN", "tCA", "tC", "tN", "tCA", "tC" },
    .num_lists = 6,
    .list = { 0x07, 0x07, 0x07, 0x38, 0x38, 0x38 },
    .num_tc = 1,
};

// What a small file holds whatever its groups, exclusions and types: the atoms and the bonds
static void expect_small_system(int* utest_result, const md_tpr_data_t* data, md_system_t* sys, md_allocator_i* arena) {
    md_system_state_t state = { .alloc = arena };
    ASSERT_TRUE(md_tpr_system_init_from_data(sys, &state, data));
    ASSERT_EQ(6u, sys->atom.count);
    ASSERT_EQ(2u, sys->residue.count);
    EXPECT_EQ(1, sys->residue.seq_id[0]);
    EXPECT_EQ(3, sys->residue.seq_id[1]);
    for (uint32_t i = 0; i < 3; ++i) EXPECT_EQ(3 * i, sys->residue.atom_offset[i]);
    const md_str_t name[3] = { MD_STR_LIT("N"), MD_STR_LIT("CA"), MD_STR_LIT("C") };
    for (int i = 0; i < 6; ++i) {
        EXPECT_TRUE(md_str_eq(name[i % 3], md_atom_name(&sys->atom, i)));
        EXPECT_NEAR(0.1f * (float)(i - 2), data->moltypes[0].atoms[i].charge, 1.0e-6f);
        EXPECT_NEAR(0.3f * (float)i, data->x[i * 3], 1.0e-6f);      // The last of the file: all before it was read right
    }
    ASSERT_EQ(4u, md_bond_list_count(&sys->given_bond));
    const md_atom_pair_t bonds[4] = { {{0, 1}}, {{1, 2}}, {{3, 4}}, {{4, 5}} };
    for (int i = 0; i < 4; ++i) {
        EXPECT_EQ(bonds[i].idx[0], sys->given_bond.pairs[i].idx[0]);
        EXPECT_EQ(bonds[i].idx[1], sys->given_bond.pairs[i].idx[1]);
    }
}

// An atom can be in none of the groups of comm-grps: one the option does not name, or one frozen in every dimension. Its
// number is then the one after the last group.
UTEST(tpr, atoms_in_no_group) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    uint8_t buf[SMALL_TPR_CAP];
    small_tpr_t t = small_whole;
    t.num_comm_atoms = 6;
    for (int i = 0; i < 6; ++i) t.comm[i] = i < 4 ? 0 : 1;

    md_tpr_data_t data = {0};
    ASSERT_TRUE(md_tpr_data_parse_buffer(&data, buf, write_small_tpr(buf, &t), arena));
    const md_tpr_groups_t* comm = &data.groups[MD_TPR_GROUP_COMM];
    ASSERT_EQ(1u, comm->count);
    ASSERT_TRUE(comm->atom_group != NULL);
    EXPECT_EQ(0, comm->atom_group[3]);
    EXPECT_EQ(1, comm->atom_group[4]);

    md_system_t sys = { .alloc = arena };
    expect_small_system(utest_result, &data, &sys, arena);
    size_t n;
    const uint32_t* order = md_system_group_role_order(&sys.group, MD_GROUP_ROLE_COMM, &n);
    ASSERT_EQ(1u, n);
    EXPECT_TRUE(md_str_eq(MD_STR_LIT("Protein"), sys.group.name[order[0]]));
    EXPECT_TRUE(md_bitset_equal(md_bitset_range(0, 4), sys.group.atoms[order[0]]));

    // A number past that is no group's
    t.comm[5] = 2;
    EXPECT_FALSE(md_tpr_data_parse_buffer(&data, buf, write_small_tpr(buf, &t), arena));

    md_arena_allocator_destroy(arena);
}

// The same six atoms cut by 'gmx convert-tpr -n' out of a system of eight: a residue LIG 2 of two atoms (types tX and tY)
// was between the two GLY, bonded to both, with nrexcl 2. It leaves exclusion lists of the removed atoms, residues split
// into atoms until the new residue numbers have caught up, and the names of the types and the numbers of the groups as
// they were. The atoms and the bonds are right.
UTEST(tpr, cut_out_of_larger_system) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    uint8_t buf[SMALL_TPR_CAP];
    const small_tpr_t cut = {
        .moltype = "Small",
        .residue = { 0, 0, 0, 1, 2, 2 },
        .num_residues = 3,
        .residue_nr = { 1, 3, 3 },
        .type_name = { "tN", "tCA", "tC", "tX", "tY", "tN" },
        .num_lists = 8,
        .list = { 0x07, 0x07, 0x07, 0x0E, 0x1C, 0x38, 0x38, 0x38 },
        .num_tc = 2,
        .num_tc_atoms = 8,
        .tc = { 0, 0, 0, 1, 1, 0, 0, 0 },
    };
    const md_tpr_nonbonded_t settings = {
        .valid = true,
        .vdw_type = MD_TPR_VDW_CUT, .vdw_modifier = MD_TPR_MODIFIER_NONE, .rvdw = 1.0f,
        .coulomb_type = MD_TPR_COULOMB_CUT, .coulomb_modifier = MD_TPR_MODIFIER_NONE, .rcoulomb = 1.0f,
        .epsilon_r = 1.0f, .epsilon_rf = 1.0f,
    };

    md_tpr_data_t data = {0};
    ASSERT_TRUE(md_tpr_data_parse_buffer(&data, buf, write_small_tpr(buf, &cut), arena));
    ASSERT_EQ(1u, data.num_moltypes);
    ASSERT_EQ(2u, data.moltypes[0].num_residues);
    for (int i = 0; i < 6; ++i) EXPECT_EQ(i / 3, data.moltypes[0].atoms[i].residue);
    // What is another atom's is not given to these
    for (int i = 0; i < 6; ++i) EXPECT_TRUE(md_str_empty(data.moltypes[0].atoms[i].type));
    EXPECT_TRUE(data.moltypes[0].excl_unknown);
    EXPECT_TRUE(data.moltypes[0].excl_offset == NULL);
    EXPECT_EQ(0u, data.groups[MD_TPR_GROUP_TC].count);
    md_system_t sys = { .alloc = arena };
    expect_small_system(utest_result, &data, &sys, arena);
    size_t n;
    md_system_group_role_order(&sys.group, MD_GROUP_ROLE_TC, &n);
    EXPECT_EQ(0u, n);
    // Without exclusions, bonded atoms would interact
    data.nonbonded = settings;
    md_nb_forcefield_t ff = {0};
    EXPECT_FALSE(md_tpr_nb_forcefield_init(&ff, &data, arena));

    // The system as grompp writes it: all of it is read
    ASSERT_TRUE(md_tpr_data_parse_buffer(&data, buf, write_small_tpr(buf, &small_whole), arena));
    EXPECT_TRUE(md_str_eq(MD_STR_LIT("tN"), data.moltypes[0].atoms[3].type));
    EXPECT_FALSE(data.moltypes[0].excl_unknown);
    EXPECT_TRUE(md_tpr_atoms_excluded(&data, 3, 5));
    EXPECT_FALSE(md_tpr_atoms_excluded(&data, 2, 3));
    md_system_t whole = { .alloc = arena };
    expect_small_system(utest_result, &data, &whole, arena);
    data.nonbonded = settings;
    EXPECT_TRUE(md_tpr_nb_forcefield_init(&ff, &data, arena));

    // Residues alike in a row which are not the parts of one: the same residue of two chains, what was between them removed
    small_tpr_t t = small_whole;
    t.moltype = "Small";
    t.residue_nr[1] = 1;
    ASSERT_TRUE(md_tpr_data_parse_buffer(&data, buf, write_small_tpr(buf, &t), arena));
    EXPECT_EQ(2u, data.moltypes[0].num_residues);

    // Lists or groups of more atoms than there are, in a file which was not cut: corrupt
    t = small_whole;
    t.num_lists = 8;
    EXPECT_FALSE(md_tpr_data_parse_buffer(&data, buf, write_small_tpr(buf, &t), arena));
    t = small_whole;
    t.num_tc = 2;
    t.num_tc_atoms = 8;
    EXPECT_FALSE(md_tpr_data_parse_buffer(&data, buf, write_small_tpr(buf, &t), arena));

    md_arena_allocator_destroy(arena);
}

// A Martini 3 system (martinized Trp-Ile, two POPC, ions, water): no atomic numbers anywhere, so
// every particle is a bead whose radius comes from its Lennard-Jones parameters
UTEST(tpr, martini) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));

    md_tpr_data_t data = {0};
    ASSERT_TRUE(md_tpr_data_parse_file(&data, MD_STR_LIT(TPR_DIR "martini3.tpr"), arena));
    EXPECT_EQ(12u, data.num_nb_types);
    // W: sigma 0.47 nm, epsilon 4.65 kJ/mol
    const md_tpr_moltype_t* w = &data.moltypes[4];
    ASSERT_TRUE(md_str_eq(w->name, MD_STR_LIT("W")));
    const md_tpr_lj_t lj = md_tpr_lj_pair(&data, w->atoms[0].type_idx, w->atoms[0].type_idx);
    EXPECT_NEAR(0.47f, powf(lj.c12 / lj.c6, 1.0f / 6.0f), 1e-4f);
    EXPECT_NEAR(0.5f * powf(2.0f, 1.0f / 6.0f) * 4.7f, md_tpr_lj_vdw_radius(lj), 1e-3f);

    // The whole table of type pairs is kept: symmetric, and Martini 3 sets its pairs explicitly rather than
    // mixing the diagonal, so some pair differs from the combination of its two types
    EXPECT_TRUE(data.nb_is_lj);
    const size_t T = data.num_nb_types;
    size_t not_mixed = 0;
    for (size_t a = 0; a < T; ++a) {
        for (size_t b = 0; b < T; ++b) {
            const md_tpr_lj_t ab = md_tpr_lj_pair(&data, a, b);
            const md_tpr_lj_t ba = md_tpr_lj_pair(&data, b, a);
            EXPECT_EQ(ab.c6, ba.c6);
            EXPECT_EQ(ab.c12, ba.c12);
            const md_tpr_lj_t aa = md_tpr_lj_pair(&data, a, a);
            const md_tpr_lj_t bb = md_tpr_lj_pair(&data, b, b);
            // Geometric mixing of c6 and c12 (combination rule 1 and 3 for sigma and epsilon alike)
            const float c6  = sqrtf(aa.c6 * bb.c6);
            const float c12 = sqrtf(aa.c12 * bb.c12);
            if (a != b && (fabsf(ab.c6 - c6) > 1e-3f * c6 || fabsf(ab.c12 - c12) > 1e-3f * c12)) not_mixed += 1;
        }
    }
    EXPECT_GT(not_mixed, (size_t)0);
    // Beyond the table
    EXPECT_EQ(0.0f, md_tpr_lj_pair(&data, T, 0).c6);

    md_system_t sys = { .alloc = arena };
    md_system_state_t state = { .alloc = arena };
    ASSERT_TRUE(md_tpr_system_init_from_data(&sys, &state, &data));
    ASSERT_EQ(619u, sys.atom.count);

    // Every type is a bead with a radius from the force field, and no element. The CL bead has
    // chlorine's name and mass, but in a system of beads that is not taken for chlorine.
    for (size_t t = 1; t < sys.atom.type.count; ++t) {
        EXPECT_EQ(0, sys.atom.type.z[t]);
        EXPECT_EQ(MD_PARTICLE_BEAD, md_particle_type_particle_kind(&sys.atom.type, t));
        EXPECT_GT(sys.atom.type.radius[t], 1.8f);    // Tiny beads: sigma 0.34 nm
        EXPECT_LT(sys.atom.type.radius[t], 3.0f);
    }

    // BB is the same particle (Q5, 72) in both residues and shares a type. SC1 is a TC4 bead of 36 in
    // Trp and an SC2 bead of 54 in Ile: same name, different particles, different types.
    const md_particle_type_idx_t trp_bb = sys.atom.type_idx[0], trp_sc1 = sys.atom.type_idx[1];
    const md_particle_type_idx_t ile_bb = sys.atom.type_idx[6], ile_sc1 = sys.atom.type_idx[7];
    EXPECT_EQ(trp_bb, ile_bb);
    EXPECT_NE(trp_sc1, ile_sc1);
    EXPECT_TRUE(md_str_eq(md_particle_type_ff_type(&sys.atom.type, trp_sc1), MD_STR_LIT("TC4")));
    EXPECT_TRUE(md_str_eq(md_particle_type_ff_type(&sys.atom.type, ile_sc1), MD_STR_LIT("SC2")));
    EXPECT_TRUE(md_str_eq(md_particle_type_ff_type(&sys.atom.type, trp_bb), MD_STR_LIT("Q5")));
    EXPECT_NEAR(36.0f, sys.atom.type.mass[trp_sc1], 1e-4f);
    EXPECT_NEAR(54.0f, sys.atom.type.mass[ile_sc1], 1e-4f);
    EXPECT_NEAR(72.0f, md_atom_mass(&sys.atom, 618), 1e-4f);    // The last water

    // Trp's SC3 is a massless virtual site that interacts: still a bead with a radius
    EXPECT_EQ(0.0f, md_atom_mass(&sys.atom, 3));
    EXPECT_EQ(MD_PARTICLE_BEAD, md_atom_particle_kind(&sys.atom, 3));

    // The bead tables know the protein backbone: one BB bead in each residue, and every other bead side chain, Trp's
    // SC4 and SC5 (Martini 3 has five) included: the roles once inferred (md_system_infer_particle_roles), the kinds
    // told by the typing (typed_kind)
    ASSERT_TRUE(sys.residue.typed_kind != NULL);
    md_system_infer(&sys, &state, NULL);
    EXPECT_TRUE(md_atom_flags(&sys.atom, 0) & MD_ATOM_FLAG_BACKBONE);
    EXPECT_FALSE(md_atom_flags(&sys.atom, 1) & MD_ATOM_FLAG_BACKBONE);
    for (size_t c = 0; c < 2; ++c) {
        EXPECT_EQ(MD_RESIDUE_KIND_AMINO_ACID, (md_residue_kind_t)sys.residue.typed_kind[c]);
        EXPECT_EQ(MD_RESIDUE_KIND_AMINO_ACID, md_system_residue_kind(&sys, c));
        const md_urange_t range = md_system_residue_atom_range(&sys, c);
        size_t num_backbone = 0;
        for (uint32_t i = range.beg; i < range.end; ++i) {
            const md_atom_flags_t flags = md_atom_flags(&sys.atom, i);
            const bool bb = md_str_eq(md_atom_name(&sys.atom, i), MD_STR_LIT("BB"));
            EXPECT_EQ((int)bb,  (int)((flags & MD_ATOM_FLAG_BACKBONE)   != 0));
            EXPECT_EQ((int)!bb, (int)((flags & MD_ATOM_FLAG_SIDE_CHAIN) != 0));
            num_backbone += (flags & MD_ATOM_FLAG_BACKBONE) != 0;
        }
        EXPECT_EQ((size_t)1, num_backbone);
    }

    compare_with_gro(utest_result, &sys, &state, MD_STR_LIT(TPR_DIR "martini3.gro"));

    // Read from the coordinates alone, the beads of the peptide get what the topology gives them: the masses and sizes
    // of Martini 3 (Trp's tiny beads, its massless SC3, Ile's small SC1), and the same roles
    {
        md_system_t gro = { .alloc = arena };
        md_system_state_t gro_state = { .alloc = arena };
        ASSERT_TRUE(md_gro_system_init_from_file(&gro, &gro_state, MD_STR_LIT(TPR_DIR "martini3.gro"), NULL));
        ASSERT_TRUE(md_system_infer(&gro, &gro_state, NULL));
        const uint32_t roles = MD_ATOM_FLAG_BACKBONE | MD_ATOM_FLAG_SIDE_CHAIN | MD_ATOM_FLAG_NUCLEOSIDE | MD_ATOM_FLAG_NUCLEOBASE;
        for (size_t i = 0; i < 8; ++i) {
            EXPECT_EQ(md_atom_mass(&sys.atom, i), md_atom_mass(&gro.atom, i));
            EXPECT_NEAR(md_atom_radius(&sys.atom, i), md_atom_radius(&gro.atom, i), 0.01f);
            EXPECT_EQ(md_atom_particle_kind(&sys.atom, i), md_atom_particle_kind(&gro.atom, i));
            EXPECT_EQ(md_atom_flags(&sys.atom, i) & roles, md_atom_flags(&gro.atom, i) & roles);
            EXPECT_EQ(0, md_atom_atomic_number(&gro.atom, i));
        }
        md_system_free(&gro);
    }

    // One structure per molecule: the peptide, two lipids, four ions, 583 waters
    EXPECT_EQ(1u + 2u + 4u + 583u, md_system_molecule_count(&sys));
    md_system_free(&sys);

    md_arena_allocator_destroy(arena);
}


// ### NON-BONDED INTERACTIONS ###
// The expected values are what 'gmx dump -s' (GROMACS 2023.3) prints for each file. epsilon-rf 'inf' is
// stored as 0.

typedef struct nb_expect_t {
    const char* file;
    int32_t scheme;
    float rlist;
    int32_t coulomb_type, coulomb_modifier;
    float rcoulomb_switch, rcoulomb, epsilon_r, epsilon_rf;
    int32_t vdw_type, vdw_modifier;
    float rvdw_switch, rvdw;
    int32_t disp_corr;
    float ewald_rtol, ewald_rtol_lj;
    int32_t ljpme_comb_rule;
    float fudge_qq;
} nb_expect_t;

UTEST(tpr, nonbonded_settings) {
    const nb_expect_t cases[] = {
        { "martini3.tpr", MD_TPR_CUTOFF_SCHEME_VERLET, 1.21f, MD_TPR_COULOMB_RF, MD_TPR_MODIFIER_POT_SHIFT, 0.0f, 1.1f, 15.0f, 0.0f,
          MD_TPR_VDW_CUT, MD_TPR_MODIFIER_POT_SHIFT, 0.0f, 1.1f, MD_TPR_DISP_CORR_NO, 1e-5f, 1e-3f, 0, 1.0f },
        { "peptide_tip3p.tpr", MD_TPR_CUTOFF_SCHEME_VERLET, 0.99f, MD_TPR_COULOMB_PME, MD_TPR_MODIFIER_POT_SHIFT, 0.0f, 0.9f, 1.0f, 0.0f,
          MD_TPR_VDW_CUT, MD_TPR_MODIFIER_POT_SHIFT, 0.0f, 0.9f, MD_TPR_DISP_CORR_NO, 1e-5f, 1e-3f, 0, 0.8333f },
        { "peptide_tip3p_double.tpr", MD_TPR_CUTOFF_SCHEME_VERLET, 0.99f, MD_TPR_COULOMB_PME, MD_TPR_MODIFIER_POT_SHIFT, 0.0f, 0.9f, 1.0f, 0.0f,
          MD_TPR_VDW_CUT, MD_TPR_MODIFIER_POT_SHIFT, 0.0f, 0.9f, MD_TPR_DISP_CORR_NO, 1e-5f, 1e-3f, 0, 0.8333f },
        { "peptide_tip4p.tpr", MD_TPR_CUTOFF_SCHEME_VERLET, 0.99f, MD_TPR_COULOMB_PME, MD_TPR_MODIFIER_POT_SHIFT, 0.0f, 0.9f, 1.0f, 0.0f,
          MD_TPR_VDW_CUT, MD_TPR_MODIFIER_POT_SHIFT, 0.0f, 0.9f, MD_TPR_DISP_CORR_NO, 1e-5f, 1e-3f, 0, 0.8333f },
        { "nb_fswitch_rf.tpr", MD_TPR_CUTOFF_SCHEME_VERLET, 1.32f, MD_TPR_COULOMB_RF, MD_TPR_MODIFIER_POT_SHIFT, 0.0f, 1.2f, 2.0f, 78.0f,
          MD_TPR_VDW_CUT, MD_TPR_MODIFIER_FORCE_SWITCH, 0.8f, 1.2f, MD_TPR_DISP_CORR_ENER_PRES, 1e-5f, 1e-3f, 0, 0.5f },
        { "nb_pswitch_cut.tpr", MD_TPR_CUTOFF_SCHEME_VERLET, 1.1f, MD_TPR_COULOMB_CUT, MD_TPR_MODIFIER_NONE, 0.0f, 1.0f, 1.0f, 0.0f,
          MD_TPR_VDW_CUT, MD_TPR_MODIFIER_POT_SWITCH, 0.9f, 1.0f, MD_TPR_DISP_CORR_NO, 1e-5f, 1e-3f, 0, 0.5f },
        { "nb_ljpme.tpr", MD_TPR_CUTOFF_SCHEME_VERLET, 1.21f, MD_TPR_COULOMB_PME, MD_TPR_MODIFIER_POT_SHIFT, 0.0f, 1.1f, 1.0f, 0.0f,
          MD_TPR_VDW_PME, MD_TPR_MODIFIER_POT_SHIFT, 0.0f, 1.1f, MD_TPR_DISP_CORR_NO, 1e-6f, 1e-4f, 1, 0.5f },
        { "nb_potshift_pme.tpr", MD_TPR_CUTOFF_SCHEME_VERLET, 1.21f, MD_TPR_COULOMB_PME, MD_TPR_MODIFIER_POT_SHIFT, 0.0f, 1.1f, 1.0f, 0.0f,
          MD_TPR_VDW_CUT, MD_TPR_MODIFIER_POT_SHIFT, 0.0f, 1.1f, MD_TPR_DISP_CORR_NO, 1e-5f, 1e-3f, 0, 0.5f },
    };

    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    for (size_t i = 0; i < MD_COUNTOF(cases); ++i) {
        const nb_expect_t* e = &cases[i];
        char path[512];
        snprintf(path, sizeof(path), "%s%s", TPR_DIR, e->file);
        md_tpr_data_t data = {0};
        ASSERT_TRUE(md_tpr_data_parse_file(&data, md_str_from_cstr(path), arena));
        const md_tpr_nonbonded_t* nb = &data.nonbonded;
        EXPECT_TRUE(nb->valid);
        EXPECT_EQ(e->scheme, nb->cutoff_scheme);
        EXPECT_NEAR(e->rlist, nb->rlist, 1e-5f);
        EXPECT_EQ(e->coulomb_type, nb->coulomb_type);
        EXPECT_EQ(e->coulomb_modifier, nb->coulomb_modifier);
        EXPECT_NEAR(e->rcoulomb_switch, nb->rcoulomb_switch, 1e-6f);
        EXPECT_NEAR(e->rcoulomb, nb->rcoulomb, 1e-6f);
        EXPECT_NEAR(e->epsilon_r, nb->epsilon_r, 1e-6f);
        EXPECT_NEAR(e->epsilon_rf, nb->epsilon_rf, 1e-6f);
        EXPECT_EQ(e->vdw_type, nb->vdw_type);
        EXPECT_EQ(e->vdw_modifier, nb->vdw_modifier);
        EXPECT_NEAR(e->rvdw_switch, nb->rvdw_switch, 1e-6f);
        EXPECT_NEAR(e->rvdw, nb->rvdw, 1e-6f);
        EXPECT_EQ(e->disp_corr, nb->disp_corr);
        EXPECT_NEAR(e->ewald_rtol, nb->ewald_rtol, 1e-9f);
        EXPECT_NEAR(e->ewald_rtol_lj, nb->ewald_rtol_lj, 1e-8f);
        EXPECT_EQ(e->ljpme_comb_rule, nb->ljpme_comb_rule);
        EXPECT_NEAR(e->fudge_qq, data.fudge_qq, 1e-6f);
        EXPECT_EQ(12.0, data.repulsion_power);
        // Reading the simulation parameters leaves the rest as it was
        EXPECT_EQ(MD_TPR_PBC_XYZ, data.pbc);
        md_tpr_data_free(&data, arena);
    }
    md_arena_allocator_destroy(arena);
}

// nb_topol.top: types A (sigma 0.30, epsilon 0.5) and B (0.40, 1.0) mixed by combination rule 2, except for
// A-B which [ nonbond_params ] sets to sigma 0.25, epsilon 2.0. CHAIN is A B A B A bonded in a row with
// nrexcl 2 and an explicit [ exclusions ] 1 4; three of them, then four single atom molecules: two SOLP, two SOLN.
UTEST(tpr, nonbonded_parameters_and_exclusions) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    md_tpr_data_t data = {0};
    ASSERT_TRUE(md_tpr_data_parse_file(&data, MD_STR_LIT(TPR_DIR "nb_fswitch_rf.tpr"), arena));

    // c6 = 4 epsilon sigma^6, c12 = 4 epsilon sigma^12
    ASSERT_EQ(2u, data.num_nb_types);
    ASSERT_TRUE(data.nb_is_lj);
    const md_tpr_lj_t aa = md_tpr_lj_pair(&data, 0, 0);
    const md_tpr_lj_t bb = md_tpr_lj_pair(&data, 1, 1);
    const md_tpr_lj_t ab = md_tpr_lj_pair(&data, 0, 1);
    const md_tpr_lj_t ba = md_tpr_lj_pair(&data, 1, 0);
    EXPECT_NEAR(4.0 * 0.5 * pow(0.30, 6),  aa.c6,  1e-9);
    EXPECT_NEAR(4.0 * 0.5 * pow(0.30, 12), aa.c12, 1e-12);
    EXPECT_NEAR(4.0 * 1.0 * pow(0.40, 6),  bb.c6,  1e-8);
    // The override, not the combination (sigma 0.35, epsilon 0.707)
    EXPECT_NEAR(4.0 * 2.0 * pow(0.25, 6),  ab.c6,  1e-9);
    EXPECT_NEAR(4.0 * 2.0 * pow(0.25, 12), ab.c12, 1e-12);
    EXPECT_EQ(ab.c6, ba.c6);
    EXPECT_EQ(ab.c12, ba.c12);

    ASSERT_EQ(3u, data.num_moltypes);
    const md_tpr_moltype_t* chain = &data.moltypes[0];
    const md_tpr_moltype_t* solo  = &data.moltypes[1];
    ASSERT_TRUE(md_str_eq(solo->name, MD_STR_LIT("SOLP")));
    ASSERT_TRUE(md_str_eq(chain->name, MD_STR_LIT("CHAIN")));
    ASSERT_EQ(5u, chain->num_atoms);
    ASSERT_TRUE(chain->excl_offset && chain->excl);
    // Within two bonds, and 1-4 given explicitly. The atom itself is not listed.
    const uint32_t expected[5][4] = { {1, 2, 3}, {0, 2, 3}, {0, 1, 3, 4}, {0, 1, 2, 4}, {2, 3} };
    const uint32_t expected_len[5] = { 3, 3, 4, 4, 2 };
    for (uint32_t i = 0; i < 5; ++i) {
        ASSERT_EQ(expected_len[i], chain->excl_offset[i + 1] - chain->excl_offset[i]);
        for (uint32_t k = 0; k < expected_len[i]; ++k) {
            EXPECT_EQ(expected[i][k], chain->excl[chain->excl_offset[i] + k]);
        }
    }
    // A single atom is only excluded from itself, which is not listed
    EXPECT_TRUE(solo->excl_offset == NULL);

    // Global: the second chain is atoms 5..9, the solos 15..18
    EXPECT_TRUE(md_tpr_atoms_excluded(&data, 5, 8));
    EXPECT_TRUE(md_tpr_atoms_excluded(&data, 8, 5));
    EXPECT_FALSE(md_tpr_atoms_excluded(&data, 5, 9));
    EXPECT_TRUE(md_tpr_atoms_excluded(&data, 7, 9));
    EXPECT_FALSE(md_tpr_atoms_excluded(&data, 4, 5));     // Last of one chain, first of the next
    EXPECT_FALSE(md_tpr_atoms_excluded(&data, 0, 15));
    EXPECT_FALSE(md_tpr_atoms_excluded(&data, 15, 16));
    EXPECT_TRUE(md_tpr_atoms_excluded(&data, 16, 16));
    EXPECT_FALSE(md_tpr_atoms_excluded(&data, 0, 19));    // Beyond the system

    // SETTLE water excludes its three atoms from each other
    md_tpr_data_t pep = {0};
    ASSERT_TRUE(md_tpr_data_parse_file(&pep, MD_STR_LIT(TPR_DIR "peptide_tip3p.tpr"), arena));
    const md_tpr_moltype_t* sol = &pep.moltypes[1];
    ASSERT_TRUE(md_str_eq(sol->name, MD_STR_LIT("SOL")));
    ASSERT_TRUE(sol->excl_offset != NULL);
    for (uint32_t i = 0; i < 3; ++i) {
        EXPECT_EQ(2u, sol->excl_offset[i + 1] - sol->excl_offset[i]);
    }
    // The peptide excludes up to three bonds (amber: nrexcl 3): the atoms bonded to atom 0 and theirs
    const md_tpr_moltype_t* prot = &pep.moltypes[0];
    ASSERT_TRUE(prot->excl_offset != NULL);
    for (size_t b = 0; b < prot->num_bonds; ++b) {
        const int32_t i = prot->bonds[b].idx[0], j = prot->bonds[b].idx[1];
        bool found = false;
        for (uint32_t k = prot->excl_offset[i]; k < prot->excl_offset[i + 1]; ++k) found |= prot->excl[k] == (uint32_t)j;
        EXPECT_TRUE(found);
    }

    md_tpr_data_free(&pep, arena);
    md_tpr_data_free(&data, arena);
    md_arena_allocator_destroy(arena);
}

// ### ELASTIC BONDS ###

static size_t count_elastic(const md_system_t* sys) {
    size_t n = 0;
    for (size_t i = 0; i < sys->bond.count; ++i) n += md_bond_kind(md_bond_flags(&sys->bond, (md_bond_idx_t)(i))) == MD_BOND_KIND_ELASTIC;
    return n;
}

// The bead of name in residue res (zero based) of a molecule type, -1 when there is none
static int32_t moltype_bead(const md_tpr_moltype_t* mt, int32_t res, const char* name) {
    for (size_t i = 0; i < mt->num_atoms; ++i) {
        if (mt->atoms[i].residue == res && md_str_eq_cstr(mt->atoms[i].name, name)) return (int32_t)i;
    }
    return -1;
}

static const md_tpr_moltype_t* find_moltype(const md_tpr_data_t* data, const char* name) {
    for (size_t t = 0; t < data->num_moltypes; ++t) {
        if (md_str_eq_cstr(data->moltypes[t].name, name)) return &data->moltypes[t];
    }
    return NULL;
}

// The test systems have their elastic networks left out (test_data/martini/README.md), so every bond between residues
// they have is a link of a chain or a disulfide: none is taken for an elastic bond. DNA and RNA link BB3 to BB1 (and
// BB2 to BB1 in Martini 3 RNA), proteins BB to BB.
UTEST(tpr, martini_no_elastic_bonds) {
    static const char* files[] = {
        "martini3_membrane", "martini3_lipids", "martini3_peptides", "martini3_rna", "martini3_small_molecules", "martini3_polymer",
        "martini2_membrane_protein", "martini2_lipids", "martini2p_protein", "martini2_dna", "martini2_rna", "martini2_small_molecules",
    };
    for (size_t f = 0; f < MD_COUNTOF(files); ++f) {
        md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
        md_system_t sys = { .alloc = arena };
        md_system_state_t state = { .alloc = arena };
        char path[512];
        snprintf(path, sizeof(path), MD_UNITTEST_DATA_DIR "/martini/%s.tpr", files[f]);
        ASSERT_TRUE(md_tpr_system_init_from_file(&sys, &state, md_str_from_cstr(path), NULL));
        ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
        EXPECT_EQ(0u, count_elastic(&sys));
        if (count_elastic(&sys)) printf("%s: %zu bonds taken for elastic ones\n", files[f], count_elastic(&sys));
        md_system_free(&sys);
        md_arena_allocator_destroy(arena);
    }
}

// BPTI 13-40 (with its disulfide) and chignolin of martini3_peptides, with an elastic network put in: a bond of type 6
// (which the file keeps apart) and a plain bond between residues which are not neighbours, which the system tells. A bond
// between the ends of chignolin closes it into a cyclic peptide, which is a bond of the chain.
UTEST(tpr, elastic_bonds) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    md_tpr_data_t data = {0};
    ASSERT_TRUE(md_tpr_data_parse_file(&data, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/martini/martini3_peptides.tpr"), arena));

    md_system_t base = { .alloc = arena };
    md_system_state_t base_state = { .alloc = arena };
    ASSERT_TRUE(md_tpr_system_init_from_data(&base, &base_state, &data));
    ASSERT_TRUE(md_system_infer(&base, &base_state, NULL));
    EXPECT_EQ(0u, count_elastic(&base));

    md_tpr_moltype_t* bpti = (md_tpr_moltype_t*)find_moltype(&data, "PEP1_0");
    md_tpr_moltype_t* chig = (md_tpr_moltype_t*)find_moltype(&data, "PEP2_0");
    ASSERT_TRUE(bpti && chig);
    ASSERT_EQ(10u, chig->num_residues);
    EXPECT_EQ(0u, bpti->num_elastic_bonds);

    const int32_t b1 = moltype_bead(bpti, 1, "BB"), b5 = moltype_bead(bpti, 5, "BB");
    const int32_t b2 = moltype_bead(bpti, 2, "BB"), b8 = moltype_bead(bpti, 8, "BB");
    const int32_t c0 = moltype_bead(chig, 0, "BB"), c9 = moltype_bead(chig, 9, "BB");
    ASSERT_TRUE(b1 >= 0 && b5 >= 0 && b2 >= 0 && b8 >= 0 && c0 >= 0 && c9 >= 0);

    md_atom_pair_t plain   = {{ b1, b5 }};
    md_atom_pair_t cyclic  = {{ c0, c9 }};
    md_array_push(bpti->bonds, plain, arena);
    bpti->num_bonds += 1;
    md_array_push(chig->bonds, cyclic, arena);
    chig->num_bonds += 1;
    md_atom_pair_t harmonic = {{ b2, b8 }};
    md_array_push(bpti->elastic_bonds, harmonic, arena);
    bpti->num_elastic_bonds = 1;

    md_system_t sys = { .alloc = arena };
    md_system_state_t state = { .alloc = arena };
    ASSERT_TRUE(md_tpr_system_init_from_data(&sys, &state, &data));
    // The plain bond is told elastic by inference, once the residues are known
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
    EXPECT_EQ(base.bond.count + 3, sys.bond.count);
    EXPECT_EQ(2u, count_elastic(&sys));

    // The atoms of the molecules in the system: BPTI first, then chignolin (one molecule each)
    size_t off_bpti = 0, off_chig = 0, off = 0;
    for (size_t b = 0; b < data.num_molblocks; ++b) {
        const md_tpr_moltype_t* mt = &data.moltypes[data.molblocks[b].moltype];
        if (mt == bpti) off_bpti = off;
        if (mt == chig) off_chig = off;
        off += (size_t)data.molblocks[b].nmol * mt->num_atoms;
    }
    // The elastic bonds are not in the connectivity, the cyclic bond is
    EXPECT_EQ(-1, md_bond_find(&sys.bond, (md_atom_idx_t)(off_bpti + b1), (md_atom_idx_t)(off_bpti + b5)));
    EXPECT_EQ(-1, md_bond_find(&sys.bond, (md_atom_idx_t)(off_bpti + b2), (md_atom_idx_t)(off_bpti + b8)));
    const md_bond_idx_t closure = md_bond_find(&sys.bond, (md_atom_idx_t)(off_chig + c0), (md_atom_idx_t)(off_chig + c9));
    ASSERT_TRUE(closure >= 0);
    EXPECT_NE(MD_BOND_KIND_ELASTIC, md_bond_kind(md_bond_flags(&sys.bond, (md_bond_idx_t)(closure))));
    size_t num_conn = 0;
    for (size_t i = 0; i < sys.atom.count; ++i) num_conn += md_bond_conn_count(&sys.bond, i);
    EXPECT_EQ(num_conn, 2 * (sys.bond.count - 2));

    // The links of the chains and the disulfide stay bonds of the molecules
    for (size_t i = 0; i < sys.bond.count; ++i) {
        if (md_bond_kind(md_bond_flags(&sys.bond, (md_bond_idx_t)(i))) != MD_BOND_KIND_ELASTIC) continue;
        const md_atom_pair_t p = md_bond_pair(&sys.bond, (md_bond_idx_t)(i));
        EXPECT_TRUE(md_str_eq_cstr(md_atom_name(&sys.atom, p.idx[0]), "BB") && md_str_eq_cstr(md_atom_name(&sys.atom, p.idx[1]), "BB"));
    }

    // Structures, rings and chemistry go by the molecules alone
    md_system_infer(&sys, &state, NULL);
    md_system_infer(&base, &base_state, NULL);
    EXPECT_EQ(md_system_molecule_count(&base), md_system_molecule_count(&sys));
    EXPECT_EQ(0, (int)md_ring_data_count(&sys.ring));
    EXPECT_EQ(2u, count_elastic(&sys));

    // Inferring the bonds anew keeps the elastic bonds: nothing infers them
    md_system_infer(&sys, &state, NULL);
    EXPECT_EQ(2u, count_elastic(&sys));
    md_system_free(&sys);
    md_system_free(&base);

    md_arena_allocator_destroy(arena);
}

// energygrps = CHN SOL (nb_*.mdp, nb_index.ndx): atoms 1-15 and 16-19, every atom in one of them, so no 'rest'
UTEST(tpr, groups) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    md_tpr_data_t data = {0};
    ASSERT_TRUE(md_tpr_data_parse_file(&data, MD_STR_LIT(TPR_DIR "nb_fswitch_rf.tpr"), arena));

    const md_tpr_groups_t* ener = &data.groups[MD_TPR_GROUP_ENERGY];
    ASSERT_EQ(2u, ener->count);
    EXPECT_TRUE(md_str_eq(MD_STR_LIT("CHN"), data.group_names[ener->name_idx[0]]));
    EXPECT_TRUE(md_str_eq(MD_STR_LIT("SOL"), data.group_names[ener->name_idx[1]]));
    ASSERT_TRUE(ener->atom_group != NULL);
    for (size_t i = 0; i < 19; ++i) EXPECT_EQ(i < 15 ? 0 : 1, ener->atom_group[i]);
    // No tc-grps: one group of every atom, the type's 'rest'
    const md_tpr_groups_t* tc = &data.groups[MD_TPR_GROUP_TC];
    ASSERT_EQ(1u, tc->count);
    EXPECT_TRUE(md_str_eq(MD_STR_LIT("rest"), data.group_names[tc->name_idx[0]]));

    md_system_t sys = { .alloc = arena };
    md_system_state_t state = { .alloc = arena };
    ASSERT_TRUE(md_tpr_system_init_from_data(&sys, &state, &data));
    const md_group_data_t* g = &sys.group;
    // Only the energy groups: the types not named in the mdp add none
    ASSERT_EQ(2u, g->count);
    size_t r_n;
    const uint32_t* r = md_system_group_role_order(g, MD_GROUP_ROLE_ENERGY, &r_n);
    ASSERT_EQ(2u, r_n);
    const uint32_t chn = r[0], sol = r[1];
    EXPECT_TRUE(md_str_eq(MD_STR_LIT("CHN"), g->name[chn]));
    EXPECT_TRUE(md_str_eq(MD_STR_LIT("SOL"), g->name[sol]));
    EXPECT_TRUE(md_bitset_equal(md_bitset_range(0, 15),  g->atoms[chn]));
    EXPECT_TRUE(md_bitset_equal(md_bitset_range(15, 19), g->atoms[sol]));
    EXPECT_TRUE(md_bitset_is_run(g->atoms[chn]));      // Contiguous: no words
    EXPECT_EQ(1u << MD_GROUP_ROLE_ENERGY, g->roles[chn]);
    for (int role = 0; role < MD_GROUP_ROLE_COUNT; ++role) {
        if (role == MD_GROUP_ROLE_ENERGY) continue;
        size_t rr_n;
        md_system_group_role_order(g, (md_group_role_t)role, &rr_n);
        EXPECT_EQ(0u, rr_n);
    }

    // A copy has groups of its own
    md_system_t copy = { .alloc = md_get_heap_allocator() };
    ASSERT_TRUE(md_system_copy(&copy, &sys));
    ASSERT_EQ(2u, copy.group.count);
    EXPECT_EQ(sys.group.version, copy.group.version);                   // The same groups
    EXPECT_TRUE(md_str_eq(MD_STR_LIT("SOL"), copy.group.name[sol]));
    EXPECT_NE(copy.group.name[sol].ptr, g->name[sol].ptr);
    EXPECT_TRUE(md_bitset_equal(g->atoms[sol], copy.group.atoms[sol]));
    size_t copy_n;
    md_system_group_role_order(&copy.group, MD_GROUP_ROLE_ENERGY, &copy_n);
    EXPECT_EQ(2u, copy_n);
    md_system_free(&copy);

    md_tpr_data_free(&data, arena);
    md_arena_allocator_destroy(arena);
}

// Groups as GROMACS' roles have them: a partition per role in order, one group whatever its roles
UTEST(system, groups_roles) {
    md_allocator_i* alloc = md_get_heap_allocator();
    md_system_t sys = { .alloc = alloc };
    sys.atom.count = 200;

    // Overlapping, and not contiguous
    uint32_t odd[100];
    for (uint32_t i = 0; i < 100; ++i) odd[i] = 2 * i + 1;
    md_bitset_t odd_set = md_bitset_from_indices(odd, 100, alloc);

    const uint64_t topology = md_system_topology_changed(&sys);
    EXPECT_EQ(0u, sys.group.version);
    const size_t a = md_system_group_add(&sys, MD_STR_LIT("Protein"), md_bitset_range(0, 150), MD_GROUP_ORIGIN_GIVEN);
    // The groups have a version of their own: the topology's is left as it is
    const uint64_t v_a = sys.group.version;
    EXPECT_NE(0u, v_a);
    EXPECT_EQ(topology, sys.topology_version);
    const size_t b = md_system_group_add(&sys, MD_STR_LIT("rest"), md_bitset_range(150, 200), MD_GROUP_ORIGIN_GIVEN);
    const size_t c = md_system_group_add(&sys, MD_STR_LIT("Odd"), odd_set, MD_GROUP_ORIGIN_GIVEN);
    EXPECT_NE(v_a, sys.group.version);
    const uint64_t v_c = sys.group.version;
    const size_t a2 = md_system_group_add(&sys, MD_STR_LIT("Protein"), md_bitset_range(0, 150), MD_GROUP_ORIGIN_GIVEN);
    EXPECT_EQ(v_c, sys.group.version);                                                          // Added again: nothing changed
    const size_t d = md_system_group_add(&sys, MD_STR_LIT("rest"), md_bitset_range(0, 10), MD_GROUP_ORIGIN_GIVEN);     // Same name, other atoms
    const size_t e = md_system_group_add(&sys, MD_STR_LIT("Far"), md_bitset_range(190, 400), MD_GROUP_ORIGIN_GIVEN);    // Cut to the atoms
    EXPECT_EQ(a, a2);
    EXPECT_NE(b, d);
    EXPECT_EQ(5u, sys.group.count);
    EXPECT_TRUE(md_bitset_equal(md_bitset_range(190, 200), sys.group.atoms[e]));
    EXPECT_EQ(100u, md_bitset_count(sys.group.atoms[c]));

    const uint32_t tc[] = { (uint32_t)a, (uint32_t)b };
    const uint32_t en[] = { (uint32_t)c, (uint32_t)a, (uint32_t)d };
    const uint64_t v_before_roles = sys.group.version;
    md_system_group_set_role(&sys, MD_GROUP_ROLE_ENERGY, en, 3);
    EXPECT_NE(v_before_roles, sys.group.version);
    md_system_group_set_role(&sys, MD_GROUP_ROLE_TC, tc, 2);
    EXPECT_EQ(topology, sys.topology_version);
    size_t r_n;
    const uint32_t* r = md_system_group_role_order(&sys.group, MD_GROUP_ROLE_TC, &r_n);
    ASSERT_EQ(2u, r_n);
    EXPECT_EQ(a, r[0]);
    EXPECT_EQ(b, r[1]);
    r = md_system_group_role_order(&sys.group, MD_GROUP_ROLE_ENERGY, &r_n);
    ASSERT_EQ(3u, r_n);
    EXPECT_EQ(c, r[0]);
    EXPECT_EQ(d, r[2]);
    EXPECT_EQ((1u << MD_GROUP_ROLE_TC) | (1u << MD_GROUP_ROLE_ENERGY), sys.group.roles[a]);

    // Replacing a role's groups: the others lose it, the roles after it keep theirs
    const uint32_t tc2[] = { (uint32_t)e };
    md_system_group_set_role(&sys, MD_GROUP_ROLE_TC, tc2, 1);
    EXPECT_EQ(1u << MD_GROUP_ROLE_ENERGY, sys.group.roles[a]);
    EXPECT_EQ(0u, sys.group.roles[b]);
    r = md_system_group_role_order(&sys.group, MD_GROUP_ROLE_ENERGY, &r_n);
    ASSERT_EQ(3u, r_n);
    EXPECT_EQ(c, r[0]);
    EXPECT_EQ(a, r[1]);
    EXPECT_STREQ("energygrps", md_group_role_mdp_option(MD_GROUP_ROLE_ENERGY));
    EXPECT_STREQ("energy", md_group_role_name(MD_GROUP_ROLE_ENERGY));

    // Adding a group again gives it no role, and the roles and their order agree: a bit for each group in the order
    EXPECT_EQ(a, md_system_group_add(&sys, MD_STR_LIT("Protein"), md_bitset_range(0, 150), MD_GROUP_ORIGIN_GIVEN));
    EXPECT_EQ(1u << MD_GROUP_ROLE_ENERGY, sys.group.roles[a]);
    for (int role = 0; role < MD_GROUP_ROLE_COUNT; ++role) {
        size_t n;
        const uint32_t* order = md_system_group_role_order(&sys.group, (md_group_role_t)role, &n);
        for (size_t i = 0; i < sys.group.count; ++i) {
            bool in_order = false;
            for (size_t k = 0; k < n; ++k) in_order |= order[k] == i;
            EXPECT_EQ(in_order, (sys.group.roles[i] >> role) & 1u);
        }
    }
    size_t none;
    EXPECT_TRUE(md_system_group_role_order(&sys.group, MD_GROUP_ROLE_COUNT, &none) == NULL);
    EXPECT_EQ(0u, none);

    md_bitset_free(&odd_set, alloc);
    sys.atom.count = 0;
    md_system_free(&sys);
}

// The user's groups: never one of the data's, of no role, and changed and removed as the data's are not
UTEST(system, groups_user) {
    md_allocator_i* alloc = md_get_heap_allocator();
    md_system_t sys = { .alloc = alloc };
    sys.atom.count = 200;
    const uint64_t topology = md_system_topology_changed(&sys);

    const size_t protein = md_system_group_add(&sys, MD_STR_LIT("Protein"), md_bitset_range(0, 150), MD_GROUP_ORIGIN_GIVEN);
    const size_t rest    = md_system_group_add(&sys, MD_STR_LIT("rest"), md_bitset_range(150, 200), MD_GROUP_ORIGIN_GIVEN);
    const uint32_t energy[] = { (uint32_t)protein, (uint32_t)rest };
    md_system_group_set_role(&sys, MD_GROUP_ROLE_ENERGY, energy, 2);

    // The same name and atoms as one of the data's, and still a group of its own; again of the user, the same one
    const size_t mine = md_system_group_add(&sys, MD_STR_LIT("Protein"), md_bitset_range(0, 150), MD_GROUP_ORIGIN_USER);
    EXPECT_NE(protein, mine);
    EXPECT_EQ(MD_GROUP_ORIGIN_USER, sys.group.origin[mine]);
    EXPECT_EQ(MD_GROUP_ORIGIN_GIVEN, sys.group.origin[protein]);
    EXPECT_EQ(mine, md_system_group_add(&sys, MD_STR_LIT("Protein"), md_bitset_range(0, 150), MD_GROUP_ORIGIN_USER));
    EXPECT_EQ(3u, sys.group.count);

    // A role is of the data: the user's group is left out of it
    const uint32_t tc[] = { (uint32_t)mine, (uint32_t)rest };
    md_system_group_set_role(&sys, MD_GROUP_ROLE_TC, tc, 2);
    size_t n;
    const uint32_t* order = md_system_group_role_order(&sys.group, MD_GROUP_ROLE_TC, &n);
    ASSERT_EQ(1u, n);
    EXPECT_EQ(rest, order[0]);
    EXPECT_EQ(0u, sys.group.roles[mine]);

    // The user's changed, cut to the atoms, each a new version of the groups and none of the topology
    uint64_t v = sys.group.version;
    EXPECT_TRUE(md_system_group_set_atoms(&sys, mine, md_bitset_range(190, 400)));
    EXPECT_TRUE(md_bitset_equal(md_bitset_range(190, 200), sys.group.atoms[mine]));
    EXPECT_NE(v, sys.group.version);
    v = sys.group.version;
    EXPECT_TRUE(md_system_group_rename(&sys, mine, MD_STR_LIT("tail")));
    EXPECT_TRUE(md_str_eq(MD_STR_LIT("tail"), sys.group.name[mine]));
    EXPECT_NE(v, sys.group.version);
    EXPECT_EQ(topology, sys.topology_version);

    // The data's as it gave them, and an index out of range: nothing changes
    v = sys.group.version;
    EXPECT_FALSE(md_system_group_set_atoms(&sys, protein, md_bitset_range(0, 10)));
    EXPECT_FALSE(md_system_group_rename(&sys, protein, MD_STR_LIT("P")));
    EXPECT_FALSE(md_system_group_remove(&sys, protein));
    EXPECT_FALSE(md_system_group_remove(&sys, 99));
    EXPECT_EQ(v, sys.group.version);
    EXPECT_EQ(150u, md_bitset_count(sys.group.atoms[protein]));
    EXPECT_TRUE(md_str_eq(MD_STR_LIT("Protein"), sys.group.name[protein]));

    // Removed: those after it one down in their order, the roles naming them by their new indices
    const size_t other = md_system_group_add(&sys, MD_STR_LIT("other"), md_bitset_range(0, 5), MD_GROUP_ORIGIN_USER);
    const size_t late  = md_system_group_add(&sys, MD_STR_LIT("Late"), md_bitset_range(10, 20), MD_GROUP_ORIGIN_GIVEN);
    const uint32_t acc[] = { (uint32_t)late };
    md_system_group_set_role(&sys, MD_GROUP_ROLE_ACC, acc, 1);
    v = sys.group.version;
    EXPECT_TRUE(md_system_group_remove(&sys, mine));
    EXPECT_NE(v, sys.group.version);
    ASSERT_EQ(4u, sys.group.count);
    EXPECT_TRUE(md_str_eq(MD_STR_LIT("other"), sys.group.name[other - 1]));
    EXPECT_EQ(MD_GROUP_ORIGIN_USER, sys.group.origin[other - 1]);
    EXPECT_TRUE(md_str_eq(MD_STR_LIT("Late"), sys.group.name[late - 1]));
    EXPECT_EQ(1u << MD_GROUP_ROLE_ACC, sys.group.roles[late - 1]);
    order = md_system_group_role_order(&sys.group, MD_GROUP_ROLE_ACC, &n);
    ASSERT_EQ(1u, n);
    EXPECT_EQ(late - 1, order[0]);
    order = md_system_group_role_order(&sys.group, MD_GROUP_ROLE_ENERGY, &n);
    ASSERT_EQ(2u, n);
    EXPECT_EQ(protein, order[0]);
    EXPECT_EQ(rest, order[1]);

    // A copy has the origins
    md_system_t copy = { .alloc = alloc };
    ASSERT_TRUE(md_system_copy(&copy, &sys));
    ASSERT_EQ(4u, copy.group.count);
    for (size_t i = 0; i < copy.group.count; ++i) EXPECT_EQ(sys.group.origin[i], copy.group.origin[i]);
    copy.atom.count = 0;
    md_system_free(&copy);

    sys.atom.count = 0;
    md_system_free(&sys);
}
