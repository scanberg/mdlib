#include "utest.h"
#include "system_invariants.h"

#include <md_topology_build.h>
#include <md_system.h>
#include <md_infer.h>
#include <md_gro.h>
#include <md_xyz.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_common.h>
#include <core/md_str.h>
#include <core/md_str_source.h>

#include <math.h>
#include <stdio.h>

// Methanol: C with three H, and O with one
#define METHANOL_ATOMS 6
static const int64_t methanol_z[METHANOL_ATOMS] = { 6, 1, 1, 1, 8, 1 };
static const md_float3_t methanol_xyz[METHANOL_ATOMS] = {
    {-0.748f, -0.015f, 0.024f}, {-1.293f, -0.202f, -0.901f}, {-1.263f, 0.754f, 0.600f}, {-0.699f, -0.934f, 0.609f}, {0.558f, 0.420f, -0.278f}, {0.716f, 1.404f, 0.137f},
};
static const md_atom_pair_t methanol_bonds[] = { {{0, 1}}, {{0, 2}}, {{0, 3}}, {{0, 4}}, {{4, 5}} };

// The coordinates as a caller has them: a view, which owns nothing
static md_system_state_t view_of(const md_float3_t* xyz, size_t count) {
    md_system_state_t state = { .num_atoms = count, .xyz = (md_float3_t*)xyz, .frame = -1 };
    return state;
}

static size_t count_found(const md_system_t* sys, const md_atom_pair_t* pairs, size_t count) {
    size_t found = 0;
    for (size_t i = 0; i < count; ++i) found += md_system_bond_find(sys, pairs[i].idx[0], pairs[i].idx[1]) >= 0;
    return found;
}

// How many atoms are of another type, by all a type is of
static size_t count_other_types(const md_system_t* a, const md_system_t* b) {
    size_t other = 0;
    for (size_t i = 0; i < a->atom.count; ++i) {
        other += !md_str_eq(md_atom_name(&a->atom, i), md_atom_name(&b->atom, i)) ||
            md_atom_atomic_number(&a->atom, i) != md_atom_atomic_number(&b->atom, i) ||
            md_atom_mass(&a->atom, i) != md_atom_mass(&b->atom, i) ||
            md_atom_radius(&a->atom, i) != md_atom_radius(&b->atom, i) ||
            a->atom.type.color[a->atom.type_idx[i]] != b->atom.type.color[b->atom.type_idx[i]] ||
            md_atom_particle_kind(&a->atom, i) != md_atom_particle_kind(&b->atom, i);
    }
    return other;
}

UTEST(topology, elements_and_positions) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    md_system_t sys = { .alloc = arena };
    const md_topology_desc_t desc = { .num_atoms = METHANOL_ATOMS, .atomic_number = methanol_z };
    ASSERT_TRUE(md_topology_system_init(&sys, &desc));
    EXPECT_EQ((size_t)METHANOL_ATOMS, sys.atom.count);
    EXPECT_EQ(0u, sys.residue.count);
    EXPECT_EQ(0u, md_bond_list_count(&sys.given_bond));
    EXPECT_TRUE(sys.atom.bonds_complete == NULL);
    EXPECT_EQ(4u, sys.atom.type.count);     // The unknown one, C, H and O
    EXPECT_TRUE(md_str_eq_cstr(md_atom_name(&sys.atom, 4), "O"));
    EXPECT_EQ(8, md_atom_atomic_number(&sys.atom, 4));
    EXPECT_NEAR(15.999f, md_atom_mass(&sys.atom, 4), 0.01f);
    EXPECT_NEAR(1.52f, md_atom_radius(&sys.atom, 4), 0.001f);

    md_system_state_t state = view_of(methanol_xyz, METHANOL_ATOMS);
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
    EXPECT_VALID_SYSTEM(&sys);
    EXPECT_EQ(5u, md_system_bond_count(&sys));
    EXPECT_EQ(5u, count_found(&sys, methanol_bonds, 5));

    // Another step of the same system, in which the hydrogen has left the oxygen
    md_float3_t moved[METHANOL_ATOMS];
    md_memcpy(moved, methanol_xyz, sizeof(moved));
    moved[5].x += 3.0f;
    state = view_of(moved, METHANOL_ATOMS);
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
    EXPECT_EQ(4u, md_system_bond_count(&sys));
    EXPECT_EQ(4u, count_found(&sys, methanol_bonds, 4));

    md_system_free(&sys);
    md_arena_allocator_destroy(arena);
}

// All there are, none at all, or some of them
UTEST(topology, bonds_given) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    const md_atom_pair_t bonds[] = { {{0, 4}}, {{1, 5}} };      // The second is of no atoms near each other
    const md_system_state_t state = view_of(methanol_xyz, METHANOL_ATOMS);
    md_system_t sys = { .alloc = arena };
    md_topology_desc_t desc = { .num_atoms = METHANOL_ATOMS, .atomic_number = methanol_z, .num_bonds = 2, .bonds = bonds, .bonds_complete = true };
    ASSERT_TRUE(md_topology_system_init(&sys, &desc));
    ASSERT_EQ(2u, md_bond_list_count(&sys.given_bond));
    EXPECT_EQ(MD_BOND_ORIGIN_TOPOLOGY, md_bond_origin(sys.given_bond.flags[0]));
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
    EXPECT_EQ(2u, md_system_bond_count(&sys));
    EXPECT_EQ(2u, count_found(&sys, bonds, 2));

    desc.num_bonds = 0;
    desc.bonds = NULL;
    ASSERT_TRUE(md_topology_system_init(&sys, &desc));
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
    EXPECT_EQ(0u, md_system_bond_count(&sys));

    desc.num_bonds = 2;
    desc.bonds = bonds;
    desc.bonds_complete = false;
    ASSERT_TRUE(md_topology_system_init(&sys, &desc));
    EXPECT_EQ(MD_BOND_ORIGIN_FILE, md_bond_origin(sys.given_bond.flags[0]));
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
    EXPECT_EQ(6u, md_system_bond_count(&sys));
    EXPECT_EQ(5u, count_found(&sys, methanol_bonds, 5));
    EXPECT_EQ(2u, count_found(&sys, bonds, 2));
    EXPECT_VALID_SYSTEM(&sys);
    md_system_free(&sys);
    md_arena_allocator_destroy(arena);
}

// As a matrix of what is connected gives them: each pair from both of its atoms
UTEST(topology, bonds_given_again) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    const md_atom_pair_t few[] = { {{4, 0}}, {{0, 1}}, {{0, 4}}, {{1, 0}}, {{0, 2}}, {{0, 1}} };
    md_system_t sys = { .alloc = arena };
    ASSERT_TRUE(md_topology_system_init(&sys, &(md_topology_desc_t){ .num_atoms = METHANOL_ATOMS, .atomic_number = methanol_z, .num_bonds = 6, .bonds = few, .bonds_complete = true }));
    ASSERT_EQ(3u, md_bond_list_count(&sys.given_bond));
    // The first of each, in their order and as they were given
    const md_atom_pair_t kept[] = { {{4, 0}}, {{0, 1}}, {{0, 2}} };
    EXPECT_EQ(0, memcmp(kept, sys.given_bond.pairs, sizeof(kept)));

    // A ring of many atoms, first forwards and then back
    enum { N = 1000 };
    int64_t* z = md_alloc(arena, N * sizeof(int64_t));
    md_atom_pair_t* ring = md_alloc(arena, 2 * N * sizeof(md_atom_pair_t));
    for (int i = 0; i < N; ++i) {
        z[i] = 6;
        ring[i]     = (md_atom_pair_t){{ i, (i + 1) % N }};
        ring[N + i] = (md_atom_pair_t){{ (i + 1) % N, i }};
    }
    ASSERT_TRUE(md_topology_system_init(&sys, &(md_topology_desc_t){ .num_atoms = N, .atomic_number = z, .num_bonds = 2 * N, .bonds = ring }));
    ASSERT_EQ((size_t)N, md_bond_list_count(&sys.given_bond));
    EXPECT_EQ(0, memcmp(ring, sys.given_bond.pairs, N * sizeof(md_atom_pair_t)));
    md_system_free(&sys);
    md_arena_allocator_destroy(arena);
}

// The atoms of an XYZ file as arrays are the system the file is
UTEST(topology, same_as_an_xyz_file) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    md_system_t file = { .alloc = arena };
    md_system_state_t state = { .alloc = arena };
    ASSERT_TRUE(md_xyz_system_init_from_file(&file, &state, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/tryptophan.xyz"), NULL));
    const size_t N = file.atom.count;
    ASSERT_GT(N, 0u);
    int64_t* z = md_alloc(arena, N * sizeof(int64_t));
    for (size_t i = 0; i < N; ++i) z[i] = md_atom_atomic_number(&file.atom, i);

    md_system_t sys = { .alloc = arena };
    ASSERT_TRUE(md_topology_system_init(&sys, &(md_topology_desc_t){ .num_atoms = N, .atomic_number = z }));
    EXPECT_EQ(file.atom.type.count, sys.atom.type.count);
    EXPECT_EQ(0u, count_other_types(&file, &sys));

    ASSERT_TRUE(md_system_infer(&file, &state, NULL));
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
    ASSERT_EQ(md_system_bond_count(&file), md_system_bond_count(&sys));
    EXPECT_GT(md_system_bond_count(&sys), N - 2);
    for (md_bond_idx_t b = 0; b < (md_bond_idx_t)md_system_bond_count(&sys); ++b) {
        EXPECT_EQ(md_system_bond_flags(&file, b), md_system_bond_flags(&sys, b));
    }
    EXPECT_EQ(file.molecule.count, sys.molecule.count);
    EXPECT_EQ(3u, sys.molecule.count + md_ring_data_count(&sys.ring));      // One molecule with the two rings of indole
    EXPECT_EQ(md_ring_data_count(&file.ring), md_ring_data_count(&sys.ring));
    md_system_free(&file);
    md_system_free(&sys);
    md_arena_allocator_destroy(arena);
}

// Names alone are read as those of a structure file: waters with their virtual site, and the beads of Martini
UTEST(topology, names_as_in_a_gro_file) {
    static const char* texts[] = {
        "Water\n    8\n"
        "    1SOL     OW    1   0.100   0.100   0.100\n"
        "    1SOL    HW1    2   0.160   0.170   0.120\n"
        "    1SOL    HW2    3   0.130   0.020   0.150\n"
        "    1SOL     MW    4   0.110   0.100   0.110\n"
        "    2SOL     OW    5   0.600   0.100   0.100\n"
        "    2SOL    HW1    6   0.660   0.170   0.120\n"
        "    2SOL    HW2    7   0.630   0.020   0.150\n"
        "    2SOL     MW    8   0.610   0.100   0.110\n"
        "   1.00000   1.00000   1.00000\n",
        "Beads\n    6\n"
        "    1ALA     BB    1   0.100   0.100   0.100\n"
        "    2LYS     BB    2   0.450   0.100   0.100\n"
        "    2LYS    SC1    3   0.450   0.400   0.100\n"
        "    2LYS    SC2    4   0.450   0.700   0.100\n"
        "    3W        W    5   1.450   0.700   0.100\n"
        "    4W        W    6   1.450   1.700   0.100\n"
        "   3.00000   3.00000   3.00000\n",
    };
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    for (size_t t = 0; t < MD_COUNTOF(texts); ++t) {
        md_system_t file = { .alloc = arena };
        md_system_state_t state = { .alloc = arena };
        ASSERT_TRUE(md_gro_system_init_from_str(&file, &state, md_str_from_cstr(texts[t]), NULL));
        const size_t N = file.atom.count, R = file.residue.count;
        md_str_t names[8], res_names[8];
        md_name8_t packed[8] = {0};
        int64_t res_number[8];
        ASSERT_LE(N, 8u);
        for (size_t i = 0; i < N; ++i) {
            names[i] = md_atom_name(&file.atom, i);
            packed[i] = md_name8_make(names[i]);
        }
        for (size_t r = 0; r < R; ++r) {
            res_names[r] = md_system_residue_name(&file, r);
            res_number[r] = file.residue.seq_id[r];
        }
        // However the names are kept
        const md_str_source_t kept[2] = { md_str_source(names, N), md_name8_source(packed, N) };
        for (int k = 0; k < 2; ++k) {
            md_system_t sys = { .alloc = arena };
            ASSERT_TRUE(md_topology_system_init(&sys, &(md_topology_desc_t){
                .num_atoms = N, .atom_name = kept[k], .res_name = md_str_source(res_names, R), .res_offset = file.residue.atom_offset, .res_number = res_number }));
            EXPECT_EQ(0u, count_other_types(&file, &sys));
            EXPECT_EQ(R, sys.residue.count);
            ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
            if (k == 0) ASSERT_TRUE(md_system_infer(&file, &state, NULL));
            EXPECT_VALID_SYSTEM(&sys);
            EXPECT_EQ(md_system_bond_count(&file), md_system_bond_count(&sys));
            for (size_t r = 0; r < R; ++r) {
                EXPECT_EQ(md_system_residue_kind(&file, r), md_system_residue_kind(&sys, r));
                EXPECT_EQ(md_system_residue_seq_id(&file, r), md_system_residue_seq_id(&sys, r));
            }
            if (t == 0) EXPECT_EQ(MD_PARTICLE_VIRTUAL_SITE, md_atom_particle_kind(&sys.atom, 3));
            if (t == 1) EXPECT_EQ(MD_PARTICLE_BEAD, md_atom_particle_kind(&sys.atom, 2));
            md_system_free(&sys);
        }
        md_system_free(&file);
    }

    // Without residues
    const md_str_t names[] = { MD_STR_LIT("C1"), MD_STR_LIT("H1"), MD_STR_LIT("O2") };
    md_system_t sys = { .alloc = arena };
    ASSERT_TRUE(md_topology_system_init(&sys, &(md_topology_desc_t){ .num_atoms = 3, .atom_name = md_str_source(names, 3) }));
    EXPECT_EQ(6, md_atom_atomic_number(&sys.atom, 0));
    EXPECT_EQ(8, md_atom_atomic_number(&sys.atom, 2));
    EXPECT_TRUE(md_str_eq_cstr(md_atom_name(&sys.atom, 1), "H1"));
    md_system_free(&sys);
    md_arena_allocator_destroy(arena);
}

UTEST(topology, all_that_can_be_given) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    const md_str_t names[] = { MD_STR_LIT("OH2"), MD_STR_LIT("H1"), MD_STR_LIT("H2"), MD_STR_LIT("CLA") };
    const md_str_t types[] = { MD_STR_LIT("OT"), MD_STR_LIT("HT"), MD_STR_LIT("HT"), MD_STR_LIT("CLA") };
    const double mass[]   = { 15.9994, 3.024, 3.024, 35.45 };
    const double charge[] = { -0.834, 0.417, 0.417, -1.0 };
    const md_str_t res_name[]  = { MD_STR_LIT("TIP3"), MD_STR_LIT("CLA") };
    const md_str_t res_chain[] = { MD_STR_LIT("W"), MD_STR_LIT("I") };
    const uint32_t res_offset[] = { 0, 3, 4 };
    const int64_t  res_number[] = { 17, -2 };
    const md_atom_pair_t bonds[] = { {{0, 1}}, {{0, 2}} };
    md_system_t sys = { .alloc = arena };
    ASSERT_TRUE(md_topology_system_init(&sys, &(md_topology_desc_t){
        .format = "Test", .num_atoms = 4, .atom_name = md_str_source(names, 4), .atom_type = md_str_source(types, 4), .mass = mass, .charge = charge,
        .res_name = md_str_source(res_name, 2), .res_offset = res_offset, .res_number = res_number, .res_chain = md_str_source(res_chain, 2),
        .num_bonds = 2, .bonds = bonds, .bonds_complete = true, .title = MD_STR_LIT("a water and an ion") }));
    EXPECT_VALID_SYSTEM(&sys);
    const int z[] = { 8, 1, 1, 17 };
    for (size_t i = 0; i < 4; ++i) {
        EXPECT_EQ(z[i], md_atom_atomic_number(&sys.atom, i));
        EXPECT_NEAR((float)mass[i], md_atom_mass(&sys.atom, i), 1e-4f);
    }
    EXPECT_TRUE(md_str_eq_cstr(md_name16_str(&sys.atom.type.ff_type[sys.atom.type_idx[1]]), "HT"));
    EXPECT_EQ(17, md_system_residue_seq_id(&sys, 0));
    EXPECT_EQ(-2, md_system_residue_seq_id(&sys, 1));
    ASSERT_EQ(2u, sys.instance.count);
    EXPECT_TRUE(md_str_eq_cstr(MD_NAME8_STR(sys.instance.auth_id[1]), "I"));
    EXPECT_TRUE(md_str_eq_cstr(sys.description, "a water and an ion"));
    const md_attribute_t* q = md_attributes_find(&sys.attributes, MD_STR_LIT("atom/charge"));
    ASSERT_TRUE(q != NULL);
    EXPECT_NEAR(0.417f, ((const float*)q->data)[2], 1e-5f);
    EXPECT_TRUE(md_attributes_find(&sys.attributes, MD_STR_LIT("atom/mass")) != NULL);
    md_system_free(&sys);
    md_arena_allocator_destroy(arena);
}

// What has no element: massless it is a virtual site, and without that known an atom of an unknown element
UTEST(topology, without_an_element) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    const int64_t z[]    = { 8, 1, 1, 0 };
    const double  mass[] = { 15.999, 1.008, 1.008, 0.0 };
    const md_atom_pair_t bonds[] = { {{0, 1}}, {{0, 2}}, {{0, 3}} };
    md_topology_desc_t desc = { .num_atoms = 4, .atomic_number = z, .mass = mass, .num_bonds = 3, .bonds = bonds, .bonds_complete = true };
    md_system_t sys = { .alloc = arena };
    ASSERT_TRUE(md_topology_system_init(&sys, &desc));
    EXPECT_EQ(MD_PARTICLE_VIRTUAL_SITE, md_atom_particle_kind(&sys.atom, 3));
    EXPECT_EQ(2u, md_bond_list_count(&sys.given_bond));

    desc.mass = NULL;
    ASSERT_TRUE(md_topology_system_init(&sys, &desc));
    EXPECT_EQ(MD_PARTICLE_VIRTUAL_SITE, md_atom_particle_kind(&sys.atom, 3));
    EXPECT_EQ(2u, md_bond_list_count(&sys.given_bond));

    const int64_t unknown[] = { 8, 1, 1, -1 };
    desc.atomic_number = unknown;
    ASSERT_TRUE(md_topology_system_init(&sys, &desc));
    EXPECT_EQ(MD_PARTICLE_ATOM, md_atom_particle_kind(&sys.atom, 3));
    EXPECT_EQ(0, md_atom_atomic_number(&sys.atom, 3));
    EXPECT_EQ(3u, md_bond_list_count(&sys.given_bond));

    // One of an unknown element whose name tells it
    const md_str_t names[] = { MD_STR_LIT("O"), MD_STR_LIT("H"), MD_STR_LIT("H"), MD_STR_LIT("Br") };
    desc.atom_name = md_str_source(names, 4);
    ASSERT_TRUE(md_topology_system_init(&sys, &desc));
    EXPECT_EQ(35, md_atom_atomic_number(&sys.atom, 3));
    md_system_free(&sys);
    md_arena_allocator_destroy(arena);
}

// What does not hold together is refused, and the system is as it was
// Masses as hydrogen mass repartitioning leaves them, of which the bonds tell where they went: CHARMM-GUI writes PSF files so
UTEST(topology, repartitioned_masses) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    // Of an ammonium, a methylene, a silicon as heavy as a sulfur is not, and a methyl. Some of the names tell another
    // element (CE, HE1, CD) or none (X9, Y1)
    enum { ATOMS = 17 };
    static const char* name[ATOMS] = { "NZ", "HZ1", "HZ2", "HZ3", "CE", "HE1", "HE2", "SD", "SIA", "HA1", "HA2", "X9", "Y1", "Y2", "Y3", "CD", "O1" };
    static const int      z[ATOMS] = {  7,    1,     1,     1,     6,    1,     1,     16,   14,    1,     1,     6,    1,    1,    1,    6,    8   };
    static const double mass[ATOMS] = { 7.959, 3.024, 3.024, 3.024, 7.979, 3.024, 3.024, 32.06, 24.053, 3.024, 3.024, 5.963, 3.024, 3.024, 3.024, 12.011, 15.999 };
    static const md_atom_pair_t bonds[] = { {{0, 1}}, {{0, 2}}, {{0, 3}}, {{0, 4}}, {{4, 5}}, {{6, 4}}, {{4, 7}}, {{7, 8}}, {{8, 9}}, {{8, 10}}, {{8, 11}}, {{11, 12}}, {{13, 11}}, {{11, 14}}, {{0, 15}}, {{15, 16}} };
    const size_t num_bonds = sizeof(bonds) / sizeof(bonds[0]);
    md_str_t names[ATOMS];
    for (size_t i = 0; i < ATOMS; ++i) names[i] = md_str_from_cstr(name[i]);

    // And the same with every bond from both of its atoms
    md_atom_pair_t both[2 * sizeof(bonds) / sizeof(bonds[0])];
    for (size_t b = 0; b < num_bonds; ++b) {
        both[2 * b] = bonds[b];
        both[2 * b + 1].idx[0] = bonds[b].idx[1];
        both[2 * b + 1].idx[1] = bonds[b].idx[0];
    }
    for (int twice = 0; twice < 2; ++twice) {
        md_system_t sys = { .alloc = arena };
        const md_topology_desc_t desc = {
            .num_atoms = ATOMS, .atom_name = md_str_source(names, ATOMS), .mass = mass,
            .bonds = twice ? both : bonds, .num_bonds = twice ? 2 * num_bonds : num_bonds, .bonds_complete = true,
        };
        ASSERT_TRUE(md_topology_system_init(&sys, &desc));
        for (size_t i = 0; i < ATOMS; ++i) {
            EXPECT_EQ(z[i], md_atom_atomic_number(&sys.atom, i));
            EXPECT_EQ(MD_PARTICLE_ATOM, md_atom_particle_kind(&sys.atom, i));
            EXPECT_NEAR((float)mass[i], md_atom_mass(&sys.atom, i), 1e-4f);     // Which is what the run had
        }
        EXPECT_EQ(num_bonds, md_bond_list_count(&sys.given_bond));
        md_system_free(&sys);
    }

    // Deuterium is as heavy as such a hydrogen can be, but took nothing: the carbon has all of its mass
    static const char* deuterated_name[4] = { "X1", "D1", "D2", "D3" };
    static const double deuterated_mass[4] = { 12.011, 2.014, 2.014, 2.014 };
    static const md_atom_pair_t deuterated_bonds[3] = { {{0, 1}}, {{0, 2}}, {{0, 3}} };
    for (size_t n = 3; n <= 4; ++n) {       // Two of them, which would make a nitrogen of it, and three
        for (size_t i = 0; i < n; ++i) names[i] = md_str_from_cstr(deuterated_name[i]);
        md_system_t sys = { .alloc = arena };
        ASSERT_TRUE(md_topology_system_init(&sys, &(md_topology_desc_t){ .num_atoms = n, .atom_name = md_str_source(names, n), .mass = deuterated_mass, .bonds = deuterated_bonds, .num_bonds = n - 1 }));
        EXPECT_EQ(6, md_atom_atomic_number(&sys.atom, 0));
        for (size_t i = 1; i < n; ++i) EXPECT_EQ(1, md_atom_atomic_number(&sys.atom, i));
        md_system_free(&sys);
    }
    md_arena_allocator_destroy(arena);
}

UTEST(topology, refused) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    md_system_t sys = { .alloc = arena };
    ASSERT_TRUE(md_topology_system_init(&sys, &(md_topology_desc_t){ .num_atoms = METHANOL_ATOMS, .atomic_number = methanol_z, .num_bonds = 5, .bonds = methanol_bonds }));
    const uint64_t version = sys.topology_version;

    const md_str_t names[] = { MD_STR_LIT("C"), MD_STR_LIT("H"), MD_STR_LIT("H"), MD_STR_LIT("H"), MD_STR_LIT("O"), MD_STR_LIT("H") };
    const md_str_source_t two = md_str_source(names, 2), five = md_str_source(names, 5);
    const uint32_t late[] = { 1, 3, 6 }, early[] = { 0, 3, 5 }, beyond[] = { 0, 3, 7 }, none_in_it[] = { 0, 6, 6 }, back[] = { 0, 9, 6 }, good[] = { 0, 3, 6 };
    const md_atom_pair_t past[] = { {{0, 1}}, {{0, 6}} }, negative[] = { {{-1, 0}} }, itself[] = { {{2, 2}} };
    const md_topology_desc_t bad[] = {
        { .num_atoms = 0, .atomic_number = methanol_z },
        { .num_atoms = (size_t)INT32_MAX + 1, .atomic_number = methanol_z },
        { .num_atoms = 6 },
        { .num_atoms = 6, .atom_name = five },
        { .num_atoms = 6, .atomic_number = methanol_z, .atom_name = five },
        { .num_atoms = 6, .atomic_number = methanol_z, .atom_type = five },
        { .num_atoms = 6, .atomic_number = methanol_z, .res_name = two },
        { .num_atoms = 6, .atomic_number = methanol_z, .res_name = two, .res_offset = late },
        { .num_atoms = 6, .atomic_number = methanol_z, .res_name = two, .res_offset = early },
        { .num_atoms = 6, .atomic_number = methanol_z, .res_name = two, .res_offset = beyond },
        { .num_atoms = 6, .atomic_number = methanol_z, .res_name = two, .res_offset = none_in_it },
        { .num_atoms = 6, .atomic_number = methanol_z, .res_name = two, .res_offset = back },
        { .num_atoms = 6, .atomic_number = methanol_z, .res_name = two, .res_offset = good, .res_chain = five },
        { .num_atoms = 6, .atomic_number = methanol_z, .res_chain = two },
        { .num_atoms = 6, .atomic_number = methanol_z, .num_bonds = 2 },
        { .num_atoms = 6, .atomic_number = methanol_z, .num_bonds = 2, .bonds = past },
        { .num_atoms = 6, .atomic_number = methanol_z, .num_bonds = 1, .bonds = negative },
        { .num_atoms = 6, .atomic_number = methanol_z, .num_bonds = 1, .bonds = itself },
    };
    for (size_t i = 0; i < MD_COUNTOF(bad); ++i) {
        const bool taken = md_topology_system_init(&sys, &bad[i]);
        if (taken) printf("description %zu was taken\n", i);
        EXPECT_FALSE(taken);
        EXPECT_FALSE(md_topology_system_supplement(&sys, &bad[i], MD_STR_LIT("arrays")));
        EXPECT_EQ(version, sys.topology_version);
        EXPECT_EQ((size_t)METHANOL_ATOMS, sys.atom.count);
        EXPECT_EQ(5u, md_bond_list_count(&sys.given_bond));
    }
    // The same with nothing wrong
    EXPECT_TRUE(md_topology_system_init(&sys, &(md_topology_desc_t){ .num_atoms = 6, .atomic_number = methanol_z, .res_name = two, .res_offset = good, .res_chain = two }));
    EXPECT_VALID_SYSTEM(&sys);
    md_system_t no_alloc = {0};
    EXPECT_FALSE(md_topology_system_init(&no_alloc, &(md_topology_desc_t){ .num_atoms = 6, .atomic_number = methanol_z }));
    md_system_free(&sys);
    md_arena_allocator_destroy(arena);
}

// A name of its own for each atom: as many types as an index has room for, and one more
UTEST(topology, more_types_than_an_index_holds) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(16));
    enum { MOST = 65535 };      // Beside the unknown one
    md_name8_t* names = md_alloc(arena, (MOST + 1) * sizeof(md_name8_t));
    int64_t* z = md_alloc(arena, (MOST + 1) * sizeof(int64_t));
    md_memset(names, 0, (MOST + 1) * sizeof(md_name8_t));
    for (int i = 0; i <= MOST; ++i) {
        snprintf(names[i].buf, sizeof(names[i].buf), "C%d", i);
        z[i] = 6;
    }
    md_system_t sys = { .alloc = arena };
    ASSERT_TRUE(md_topology_system_init(&sys, &(md_topology_desc_t){ .num_atoms = MOST, .atomic_number = z, .atom_name = md_name8_source(names, MOST) }));
    EXPECT_EQ((size_t)MOST + 1, sys.atom.type.count);
    EXPECT_TRUE(md_str_eq_cstr(md_atom_name(&sys.atom, MOST - 1), "C65534"));
    EXPECT_FALSE(md_topology_system_init(&sys, &(md_topology_desc_t){ .num_atoms = MOST + 1, .atomic_number = z, .atom_name = md_name8_source(names, MOST + 1) }));
    EXPECT_EQ(0u, sys.atom.count);
    md_system_free(&sys);
    md_arena_allocator_destroy(arena);
}

UTEST(topology, supplements_with_some_bonds) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    const md_system_state_t state = view_of(methanol_xyz, METHANOL_ATOMS);
    const md_str_t names[] = { MD_STR_LIT("C"), MD_STR_LIT("H"), MD_STR_LIT("H"), MD_STR_LIT("H"), MD_STR_LIT("O"), MD_STR_LIT("H") };
    const md_atom_pair_t far[] = { {{1, 5}}, {{5, 1}} };
    md_system_t sys = { .alloc = arena };
    ASSERT_TRUE(md_topology_system_init(&sys, &(md_topology_desc_t){ .num_atoms = METHANOL_ATOMS, .atomic_number = methanol_z, .bonds_complete = true }));
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
    EXPECT_EQ(0u, md_system_bond_count(&sys));

    md_topology_desc_t desc = { .num_atoms = METHANOL_ATOMS, .atom_name = md_str_source(names, METHANOL_ATOMS), .num_bonds = 2, .bonds = far };
    ASSERT_TRUE(md_topology_system_supplement(&sys, &desc, MD_STR_LIT("arrays")));
    EXPECT_TRUE(sys.atom.bonds_complete == NULL);
    EXPECT_EQ(1u, md_bond_list_count(&sys.given_bond));
    EXPECT_EQ(6u, md_system_bond_count(&sys));      // Those found beside it

    desc.bonds_complete = true;
    ASSERT_TRUE(md_topology_system_supplement(&sys, &desc, MD_STR_LIT("arrays")));
    EXPECT_EQ(1u, md_system_bond_count(&sys));

    // Nothing to tell the atoms by
    desc.atom_name = (md_str_source_t){0};
    desc.atomic_number = methanol_z;
    EXPECT_FALSE(md_topology_system_supplement(&sys, &desc, MD_STR_LIT("arrays")));
    EXPECT_EQ(1u, md_system_bond_count(&sys));
    md_system_free(&sys);
    md_arena_allocator_destroy(arena);
}
