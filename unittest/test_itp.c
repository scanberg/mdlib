#include "utest.h"
#include <string.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <md_itp.h>
#include <md_gro.h>
#include <md_system.h>
#include <md_infer.h>
#include <core/md_geom.h>

#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_str.h>
#include <core/md_writer.h>
#include <core/md_unit.h>

// Mesoscale cellulose (Mehandzhiyski et al.) in the layout of cellulose_msc_50.itp: every slice is a
// CC hub bonded to two OC and four IC beads, and the CC hubs are chained. The whole molecule is one
// residue. Written with the file's own clutter: parameters, angles and POSRES behind an #ifdef.
static md_str_t make_msc_itp(md_allocator_i* alloc, const char* molname, int slices) {
    md_str_writer_t sb = md_str_writer_create(alloc);
    md_str_writer_fmt(&sb, "\n[ defaults ]\n; nbfunc comb-rule\n    1  3  no\n");
    md_str_writer_fmt(&sb, "[ atomtypes ]\n; name mass charge ptype sigma epsilon\n    IC 3237.780 0.000 A 0.0 0.0\n    OC 3237.780 0.000 A 0.0 0.0\n    CC 3885.336 0.000 A 0.0 0.0\n");
    md_str_writer_fmt(&sb, "[ nonbond_params ]\n  IC IC 1 1.95000E-00 25.00000E-00\n");
    md_str_writer_fmt(&sb, "[ moleculetype ]\n; molname nrexcl\n%s\t    4\n\n[ atoms ]\n", molname);
    static const char* names[7] = {"CC", "OC", "OC", "IC", "IC", "IC", "IC"};
    int nr = 1;
    for (int s = 0; s < slices; ++s) {
        for (int b = 0; b < 7; ++b, ++nr) {
            // The first slice is heavier in the real file, which is what the type mass test below relies on
            const double mass = (b == 0) ? (s == 0 ? 3981.330 : 3885.336) : (s == 0 ? 3317.775 : 3237.780);
            md_str_writer_fmt(&sb, "%6d %5s %6d  MSC %5s %6d  0.00000E+00  %10.3f\n", nr, names[b], 1, names[b], nr, mass);
        }
    }
    md_str_writer_fmt(&sb, "\n[ bonds ]\n;   ai     aj funct   table          k\n");
    for (int s = 0; s < slices; ++s) {
        const int c = 1 + 7 * s;
        md_str_writer_fmt(&sb, "%5d %5d 1 1.745 15000.0\n%5d %5d 1 1.745 15000.0\n", c, c + 4, c, c + 6);
        md_str_writer_fmt(&sb, "%5d %5d 1 1.227 21000.0\n%5d %5d 1 1.227 21000.0\n", c, c + 3, c, c + 5);
        md_str_writer_fmt(&sb, "%5d %5d 1 1.268 22000.0\n%5d %5d 1 1.268 22000.0\n", c, c + 1, c, c + 2);
        if (s + 1 < slices) md_str_writer_fmt(&sb, "%5d %5d 1 2.068 500000.0\n", c, c + 7);
    }
    md_str_writer_fmt(&sb, "[ angles ]\n    4    1    5    1   41.32   65000.000\n");
    md_str_writer_fmt(&sb, "#ifdef POSRES\n[ position_restraints ]\n    1     1    1000.0 1000.0 1000.0\n#endif\n");
    return md_str_writer_to_str(&sb);
}

// One gro residue per molecule. Slices advance 2.19 nm along x from each molecule's origin, the six
// satellites sit around the hub, and everything is wrapped into the box.
static md_str_t make_msc_gro(md_allocator_i* alloc, int num_mol, int slices, const float origin[][3], float box[3], int trailing_water) {
    md_str_writer_t sb = md_str_writer_create(alloc);
    const int n = num_mol * slices * 7 + trailing_water;
    md_str_writer_fmt(&sb, "Mesoscale cellulose\n%d\n", n);
    static const char* names[7] = {"CC", "OC", "OC", "IC", "IC", "IC", "IC"};
    static const float off[7][3] = {{0,0,0}, {0,0.4f,-1.2f}, {0,-0.4f,1.2f}, {0,-0.8f,-0.9f}, {0,0.8f,-0.9f}, {0,-0.8f,0.9f}, {0,0.8f,0.9f}};
    int nr = 1;
    for (int m = 0; m < num_mol; ++m) {
        for (int s = 0; s < slices; ++s) {
            for (int b = 0; b < 7; ++b, ++nr) {
                float p[3] = { origin[m][0] + 2.19f * s + off[b][0], origin[m][1] + off[b][1], origin[m][2] + off[b][2] };
                for (int k = 0; k < 3; ++k) p[k] = fmodf(fmodf(p[k], box[k]) + box[k], box[k]);
                md_str_writer_fmt(&sb, "%5d%-5s%5s%5d%8.3f%8.3f%8.3f\n", m + 1, "MSC", names[b], nr, p[0], p[1], p[2]);
            }
        }
    }
    for (int w = 0; w < trailing_water; ++w, ++nr) {
        md_str_writer_fmt(&sb, "%5d%-5s%5s%5d%8.3f%8.3f%8.3f\n", num_mol + 1 + w, "W", "W", nr, 1.0f, 1.0f, 1.0f + w);
    }
    md_str_writer_fmt(&sb, "%10.5f%10.5f%10.5f\n", box[0], box[1], box[2]);
    return md_str_writer_to_str(&sb);
}

static size_t count_origin(const md_system_t* sys, md_bond_origin_t origin) {
    size_t n = 0;
    for (size_t i = 0; i < sys->bond.count; ++i) {
        if (md_bond_origin(md_bond_flags(&sys->bond, (md_bond_idx_t)(i))) == origin) n += 1;
    }
    return n;
}

UTEST(itp, parse_sections_and_preprocessor) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));

    md_str_t src = MD_STR_INIT(
        "; comment line\n"
        "#define FLEXIBLE\n"
        "[ atomtypes ]\n"
        "  OW   8  15.9994  -0.834  A  0.315 0.636\n"            // name at.num mass charge ptype
        "  HW  HW  1  1.008  0.417  A  0.0 0.0\n"                // name bond_type at.num mass charge ptype
        "  X   12.0  0.0  A  0.0 0.0\n"                         // name mass charge ptype
        "\n"
        "[ moleculetype ]\n"
        "SOL  2\n"
        "[ atoms ]\n"
        "  1  OW  1  SOL  OW   1  -0.834\n"                     // no mass: atomtype fallback
        "  2  HW  1  SOL  HW1  1  +0.417  1.008\n"                 // explicit plus sign
        "  3  HW  1  SOL  HW2  1   0.417  1.008\n"
        "#ifndef FLEXIBLE\n"
        "[ settles ]\n"
        "  1  1  0.09572  0.15139\n"
        "#else\n"
        "[ bonds ]\n"
        "  1  2  1  0.09572 \\\n"                                 // continuation
        "        502416.0\n"
        "  1  3  1  0.09572 502416.0 ; trailing comment\n"
        "#ifdef NOT_DEFINED\n"
        "  2  3  1  0.15139 502416.0\n"
        "#endif\n"
        "#endif\n"
        "[ constraints ]\n"
        "  1  2  1  0.09572\n"                                   // duplicate of a bond
        "\n"
        "[ moleculetype ]\n"
        "VS 1\n"
        "[ atoms ]\n"
        "  1  X  1  VS  A  1  0.0  12.0\n"
        "  2  X  1  VS  B  1  0.0  12.0\n"
        "  3  X  1  VS  M  1  0.0  0.0\n"
        "  4  X  1  VS  N  1  0.0  0.0\n"
        "[ bonds ]\n"
        "  1  2  1\n"
        "[ virtual_sites2 ]\n"
        "  3  1  2  1  0.5\n"
        "[ virtual_sitesn ]\n"
        "  4  2  1  2\n"
        "[ intermolecular_interactions ]\n"
        "[ bonds ]\n"
        "  1  4  1\n"                                            // global indices, must not land in VS
        "[ system ]\n"
        "Water and sites\n"
        "[ molecules ]\n"
        "SOL  2\n"
        "VS   1\n");

    md_itp_data_t data = {0};
    ASSERT_TRUE(md_itp_data_parse_str(&data, src, MD_STR_LIT(""), alloc));

    ASSERT_EQ(md_array_size(data.atomtypes), 3u);
    EXPECT_EQ(data.atomtypes[0].atomic_number, 8);
    EXPECT_NEAR(data.atomtypes[0].mass, 15.9994f, 1e-4f);
    EXPECT_NEAR(data.atomtypes[0].charge, -0.834f, 1e-4f);
    EXPECT_EQ(data.atomtypes[1].atomic_number, 1);
    EXPECT_NEAR(data.atomtypes[1].mass, 1.008f, 1e-4f);
    EXPECT_EQ(data.atomtypes[2].atomic_number, -1);
    EXPECT_NEAR(data.atomtypes[2].mass, 12.0f, 1e-4f);

    ASSERT_EQ(md_array_size(data.moleculetypes), 2u);
    const md_itp_moleculetype_t* sol = &data.moleculetypes[0];
    EXPECT_TRUE(md_str_eq_cstr(sol->name, "SOL"));
    ASSERT_EQ(md_array_size(sol->atoms), 3u);
    EXPECT_TRUE(md_str_eq_cstr(sol->atoms[1].name, "HW1"));
    EXPECT_TRUE(sol->atoms[0].has_charge);
    EXPECT_FALSE(sol->atoms[0].has_mass);
    EXPECT_NEAR(sol->atoms[1].charge, 0.417f, 1e-5f);
    // FLEXIBLE is defined: the bonds branch, not settles, and NOT_DEFINED stays out. The constraint repeats 1-2.
    ASSERT_EQ(md_array_size(sol->bonds), 2u);
    EXPECT_EQ(sol->bonds[0].idx[0], 0);
    EXPECT_EQ(sol->bonds[0].idx[1], 1);
    EXPECT_EQ(sol->bonds[1].idx[0], 0);
    EXPECT_EQ(sol->bonds[1].idx[1], 2);

    const md_itp_moleculetype_t* vs = &data.moleculetypes[1];
    // 1-2, site 3 to its first constructing atom 1, site 4 (funct 2, from 1 2) to 1; nothing from intermolecular
    ASSERT_EQ(md_array_size(vs->bonds), 3u);
    EXPECT_EQ(vs->bonds[0].idx[0], 0); EXPECT_EQ(vs->bonds[0].idx[1], 1);
    EXPECT_EQ(vs->bonds[1].idx[0], 0); EXPECT_EQ(vs->bonds[1].idx[1], 2);
    EXPECT_EQ(vs->bonds[2].idx[0], 0); EXPECT_EQ(vs->bonds[2].idx[1], 3);

    EXPECT_TRUE(md_str_eq_cstr(data.system_name, "Water and sites"));
    ASSERT_EQ(md_array_size(data.molecules), 2u);
    EXPECT_EQ(data.molecules[0].count, 2);

    {
        // settles when FLEXIBLE is not defined
        md_str_t rigid = MD_STR_INIT("[ moleculetype ]\nSOL 2\n[ atoms ]\n1 OW 1 SOL OW 1\n2 HW 1 SOL HW1 1\n3 HW 1 SOL HW2 1\n"
                              "#ifndef FLEXIBLE\n[ settles ]\n1 1 0.1 0.16\n#else\n[ bonds ]\n2 3 1\n#endif\n");
        md_itp_data_t d = {0};
        ASSERT_TRUE(md_itp_data_parse_str(&d, rigid, MD_STR_LIT(""), alloc));
        ASSERT_EQ(md_array_size(d.moleculetypes[0].bonds), 2u);
        EXPECT_EQ(d.moleculetypes[0].bonds[1].idx[1], 2);
    }

    {
        md_str_t broken = MD_STR_INIT("#ifdef A\n[ moleculetype ]\nX 1\n");
        md_itp_data_t d = {0};
        EXPECT_FALSE(md_itp_data_parse_str(&d, broken, MD_STR_LIT(""), alloc));
    }

    md_vm_arena_destroy(alloc);
}

// The case this exists for: a coarse grained gro has no bonds and no bond inference that can find them.
UTEST(itp, supplement_coarse_grained_cellulose) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));

    enum { SLICES = 20, MOLS = 3 };
    float box[3] = {30.0f, 30.0f, 20.0f};
    const float origin[MOLS][3] = {{5, 5, 5}, {12, 15, 10}, {20, 25, 15}};  // 20 slices = 41.6 nm, longer than the box

    md_str_t gro = make_msc_gro(alloc, MOLS, SLICES, origin, box, 2);
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(md_gro_system_init_from_str(&sys, &state, gro, NULL));
    md_system_infer(&sys, &state, NULL);

    md_itp_data_t data = {0};
    ASSERT_TRUE(md_itp_data_parse_str(&data, make_msc_itp(alloc, "MSC", SLICES), MD_STR_LIT(""), alloc));
    ASSERT_TRUE(md_itp_system_supplement(&sys, &data));

    const size_t bonds_per_mol = SLICES * 7 - 1;
    EXPECT_EQ(count_origin(&sys, MD_BOND_ORIGIN_TOPOLOGY), MOLS * bonds_per_mol);
    EXPECT_EQ(sys.bond.count, MOLS * bonds_per_mol);
    // Three fibrils and the two water beads the topology says nothing about
    EXPECT_EQ(md_system_molecule_count(&sys), (size_t)(MOLS + 2));
    // The fibrils are the units of the system now, each of the molecule type of the topology, as GROMACS has them. The
    // water beads are a unit of no type after them, and molecules of a type inferred.
    ASSERT_EQ(md_system_instance_count(&sys), (size_t)(MOLS + 1));
    ASSERT_GE(md_system_molecule_type_count(&sys), 2u);
    EXPECT_TRUE(md_str_eq(md_system_molecule_type_name(&sys, 0), MD_STR_LIT("MSC")));
    EXPECT_EQ(md_system_molecule_type_flags(&sys, 0), MD_MOLECULE_TYPE_FLAG_NONE);
    for (int m = 0; m < MOLS; ++m) {
        EXPECT_EQ(md_system_instance_molecule_type_idx(&sys, (size_t)m), 0);
        const md_molecule_idx_t mol = md_system_molecule_find_by_atom_idx(&sys, (size_t)(m * SLICES * 7));
        EXPECT_EQ(md_system_molecule_type_idx(&sys, (size_t)mol), 0);
    }
    EXPECT_EQ(md_system_instance_molecule_type_idx(&sys, MOLS), -1);
    const md_molecule_idx_t water = md_system_molecule_find_by_atom_idx(&sys, (size_t)(MOLS * SLICES * 7));
    EXPECT_TRUE(md_system_molecule_type_flags(&sys, (size_t)md_system_molecule_type_idx(&sys, (size_t)water)) & MD_MOLECULE_TYPE_FLAG_INFERRED);

    // Per atom mass is published, and it varies (first slice heavier)
    const md_attribute_t* mass_attr = md_attributes_find(&sys.attributes, MD_STR_LIT("atom/mass"));
    ASSERT_TRUE(mass_attr != NULL);
    float masses[SLICES * 7 * MOLS + 2];
    ASSERT_EQ(md_attribute_extract_f32(masses, MD_COUNTOF(masses), &sys.attributes, mass_attr, md_attribute_slice_all(), md_unit_dalton()), MD_COUNTOF(masses));
    EXPECT_NEAR(masses[0], 3981.33f, 0.01f);
    EXPECT_NEAR(masses[7], 3885.336f, 0.01f);

    // Unwrap now makes each fibril whole: consecutive hubs 21.9 A apart along x
    md_system_unwrap(&state, &sys);
    for (int m = 0; m < MOLS; ++m) {
        for (int s = 0; s + 1 < SLICES; ++s) {
            const size_t a = (size_t)(m * SLICES * 7 + s * 7);
            EXPECT_NEAR(state.xyz[a + 7].x - state.xyz[a].x, 21.9f, 0.05f);
            EXPECT_NEAR(state.xyz[a + 7].y - state.xyz[a].y, 0.0f, 0.05f);
        }
    }

    // Re-inferring keeps the topology's bonds and adds nothing on top of them
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
    EXPECT_EQ(count_origin(&sys, MD_BOND_ORIGIN_TOPOLOGY), MOLS * bonds_per_mol);

    md_vm_arena_destroy(alloc);
}

// Atom names repeat along a polymer, so two consecutive 5-slice molecules carry exactly the names of one
// 10-slice molecule. Residue boundaries have to decide, and scanning longest first must not glue them.
UTEST(itp, residue_boundaries_disambiguate_polymers) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));

    float box[3] = {100.0f, 100.0f, 100.0f};
    const float origin[2][3] = {{10, 10, 10}, {10, 60, 10}};
    md_str_t gro = make_msc_gro(alloc, 2, 5, origin, box, 0);
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(md_gro_system_init_from_str(&sys, &state, gro, NULL));

    md_itp_data_t data = {0};
    ASSERT_TRUE(md_itp_data_parse_str(&data, make_msc_itp(alloc, "MSC10", 10), MD_STR_LIT(""), alloc));
    ASSERT_TRUE(md_itp_data_parse_str(&data, make_msc_itp(alloc, "MSC5", 5), MD_STR_LIT(""), alloc));
    ASSERT_EQ(md_array_size(data.moleculetypes), 2u);

    md_itp_instance_t* inst = 0;
    ASSERT_EQ(md_itp_match_system(&inst, &data, &sys, alloc), 2u);
    EXPECT_EQ(inst[0].type, 1u);
    EXPECT_EQ(inst[0].atom_offset, 0u);
    EXPECT_EQ(inst[1].type, 1u);
    EXPECT_EQ(inst[1].atom_offset, 35u);

    ASSERT_TRUE(md_itp_system_supplement(&sys, &data));
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));     // straight from its loader: inferred by its caller
    EXPECT_EQ(md_system_molecule_count(&sys), 2u);
    // Two molecules of the one molecule type matched, the only molecule type of the system
    ASSERT_EQ(md_system_molecule_type_count(&sys), 1u);
    EXPECT_TRUE(md_str_eq(md_system_molecule_type_name(&sys, 0), MD_STR_LIT("MSC5")));
    EXPECT_EQ(md_system_molecule_type_idx(&sys, 0), 0);
    EXPECT_EQ(md_system_molecule_type_idx(&sys, 1), 0);

    md_vm_arena_destroy(alloc);
}

// A .top lays molecules down in order. When its [ molecules ] does not fit, placement falls back to scanning.
UTEST(itp, molecules_section_sequential_and_fallback) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));

    float box[3] = {100.0f, 100.0f, 100.0f};
    const float origin[2][3] = {{10, 10, 10}, {10, 60, 10}};
    md_str_t gro = make_msc_gro(alloc, 2, 3, origin, box, 1);
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(md_gro_system_init_from_str(&sys, &state, gro, NULL));

    md_str_t water = MD_STR_INIT("[ moleculetype ]\nW 1\n[ atoms ]\n1 W 1 W W 1 0.0 72.0\n");
    {
        md_str_writer_t top = md_str_writer_create(alloc);
        md_str_writer_push_str(&top, make_msc_itp(alloc, "MSC", 3));
        md_str_writer_push_str(&top, water);
        md_str_writer_push_cstr(&top, "[ system ]\ntest\n[ molecules ]\nMSC 2\nW 1\n");
        md_itp_data_t data = {0};
        ASSERT_TRUE(md_itp_data_parse_str(&data, md_str_writer_to_str(&top), MD_STR_LIT(""), alloc));
        md_itp_instance_t* inst = 0;
        ASSERT_EQ(md_itp_match_system(&inst, &data, &sys, alloc), 3u);
        EXPECT_EQ(inst[2].type, 1u);
        EXPECT_EQ(inst[2].atom_offset, 42u);
    }
    {
        // Wrong order: W first cannot match atom 0, so the scan places them anyway
        md_str_writer_t top = md_str_writer_create(alloc);
        md_str_writer_push_str(&top, make_msc_itp(alloc, "MSC", 3));
        md_str_writer_push_str(&top, water);
        md_str_writer_push_cstr(&top, "[ molecules ]\nW 1\nMSC 2\n");
        md_itp_data_t data = {0};
        ASSERT_TRUE(md_itp_data_parse_str(&data, md_str_writer_to_str(&top), MD_STR_LIT(""), alloc));
        md_itp_instance_t* inst = 0;
        EXPECT_EQ(md_itp_match_system(&inst, &data, &sys, alloc), 3u);
    }
    {
        // Nothing matches
        md_itp_data_t data = {0};
        ASSERT_TRUE(md_itp_data_parse_str(&data, MD_STR_LIT("[ moleculetype ]\nFOO 1\n[ atoms ]\n1 X 1 FOO X 1\n"), MD_STR_LIT(""), alloc));
        EXPECT_FALSE(md_itp_system_supplement(&sys, &data));
    }

    md_vm_arena_destroy(alloc);
}

// Bonds outside matched molecules and user defined bonds survive; inferred bonds inside are replaced.
UTEST(itp, supplement_replaces_only_covered_bonds) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));

    float box[3] = {100.0f, 100.0f, 100.0f};
    const float origin[1][3] = {{10, 10, 10}};
    md_str_t gro = make_msc_gro(alloc, 1, 2, origin, box, 2);  // 14 beads, then W at 14 and 15
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(md_gro_system_init_from_str(&sys, &state, gro, NULL));

    md_bond_list_push(&sys.given_bond, 1, 2, MD_BOND_FLAG_NONE, sys.alloc);      // from the file, inside: replaced
    md_bond_list_push(&sys.given_bond, 14, 15, MD_BOND_FLAG_NONE, sys.alloc);    // from the file, outside: kept
    md_system_bond_insert(&sys, 3, 4, md_bond_flags_set_origin(MD_BOND_FLAG_NONE, MD_BOND_ORIGIN_USER));   // user: kept, and last

    md_itp_data_t data = {0};
    ASSERT_TRUE(md_itp_data_parse_str(&data, make_msc_itp(alloc, "MSC", 2), MD_STR_LIT(""), alloc));
    ASSERT_TRUE(md_itp_system_supplement(&sys, &data));
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));     // straight from its loader: inferred by its caller

    EXPECT_EQ(sys.bond.count, 1u + 13u + 1u);
    // Held compact (md_bond_data_t, COMPACT), the bonds come by molecule: found by their atoms
    EXPECT_GE(md_bond_find(&sys.bond, 14, 15), 0);
    EXPECT_EQ(MD_BOND_ORIGIN_USER, md_bond_origin(md_bond_flags(&sys.bond, md_bond_find(&sys.bond, 3, 4))));
    EXPECT_EQ(md_bond_find(&sys.bond, 1, 2), -1);
    EXPECT_NE(md_bond_find(&sys.bond, 0, 7), -1);

    md_vm_arena_destroy(alloc);
}

// A Martini 3 hexa-alanine (BB and SC1 per residue) with an elastic network the way topologies write one: bonds of type 6
// and constraints of type 2, which make no connection, and plain bonds and constraints (type 1) between residues other
// than the links of the chain. The elastic bonds are kept, apart from the bonds of the molecule. A type 6 bond doubling
// a bond is no elastic bond of its own.
UTEST(itp, elastic_bonds) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));

    md_str_writer_t gro = md_str_writer_create(alloc);
    md_str_writer_fmt(&gro, "Hexa-alanine\n12\n");
    for (int r = 0; r < 6; ++r) {
        md_str_writer_fmt(&gro, "%5d%-5s%5s%5d%8.3f%8.3f%8.3f\n", r + 1, "ALA", "BB",  2 * r + 1, 1.0f + 0.35f * r, 1.0f, 1.0f);
        md_str_writer_fmt(&gro, "%5d%-5s%5s%5d%8.3f%8.3f%8.3f\n", r + 1, "ALA", "SC1", 2 * r + 2, 1.0f + 0.35f * r, 1.25f, 1.0f);
    }
    md_str_writer_fmt(&gro, "%10.5f%10.5f%10.5f\n", 5.0f, 5.0f, 5.0f);

    // BB of residue r (1 based) is atom 2r - 1, its SC1 atom 2r
    md_str_writer_t itp = md_str_writer_create(alloc);
    md_str_writer_fmt(&itp, "[ moleculetype ]\nPEP 1\n\n[ atoms ]\n");
    for (int r = 1; r <= 6; ++r) {
        md_str_writer_fmt(&itp, "%3d P2  %d ALA BB  %3d 0.0\n", 2 * r - 1, r, 2 * r - 1);
        md_str_writer_fmt(&itp, "%3d TC3 %d ALA SC1 %3d 0.0\n", 2 * r,     r, 2 * r);
    }
    md_str_writer_fmt(&itp, "\n[ bonds ]\n; Backbone bonds\n");
    for (int r = 1; r < 6; ++r) md_str_writer_fmt(&itp, "%3d %3d 1 0.350 4000\n", 2 * r - 1, 2 * r + 1);
    md_str_writer_fmt(&itp, "; Side chain bonds\n");
    for (int r = 1; r <= 6; ++r) md_str_writer_fmt(&itp, "%3d %3d 1 0.270 100000\n", 2 * r - 1, 2 * r);
    md_str_writer_fmt(&itp, "; Rubber bands\n  1   7 1 0.700 500\n  3  11 6 0.800 500\n  1   3 6 0.350 500\n");
    md_str_writer_fmt(&itp, "\n[ constraints ]\n  5   9 2 0.700\n  2   4 1 0.500\n");

    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(md_gro_system_init_from_str(&sys, &state, md_str_writer_to_str(&gro), NULL));
    md_system_infer(&sys, &state, NULL);

    md_itp_data_t data = {0};
    ASSERT_TRUE(md_itp_data_parse_str(&data, md_str_writer_to_str(&itp), MD_STR_LIT(""), alloc));
    ASSERT_EQ(1u, md_array_size(data.moleculetypes));
    const md_itp_moleculetype_t* mol = &data.moleculetypes[0];
    // 5 backbone, 6 side chain, the plain rubber band and the constraint of type 1; 3-11 and 5-9 apart, 1-3 doubles a bond
    EXPECT_EQ(13u, md_array_size(mol->bonds));
    ASSERT_EQ(2u, md_array_size(mol->elastic_bonds));
    EXPECT_EQ(2, mol->elastic_bonds[0].idx[0]);
    EXPECT_EQ(10, mol->elastic_bonds[0].idx[1]);
    EXPECT_EQ(4, mol->elastic_bonds[1].idx[0]);
    EXPECT_EQ(8, mol->elastic_bonds[1].idx[1]);

    ASSERT_TRUE(md_itp_system_supplement(&sys, &data));
    EXPECT_EQ(15u, sys.bond.count);
    size_t elastic = 0;
    for (size_t i = 0; i < sys.bond.count; ++i) {
        if (md_bond_kind(md_bond_flags(&sys.bond, (md_bond_idx_t)(i))) != MD_BOND_KIND_ELASTIC) continue;
        elastic += 1;
        EXPECT_EQ(MD_BOND_ORIGIN_TOPOLOGY, md_bond_origin(md_bond_flags(&sys.bond, (md_bond_idx_t)(i))));
    }
    EXPECT_EQ(4u, elastic);
    // Out of the connectivity: 3-11 and 5-9 by their types, 1-7 (residues 1 and 4) and 2-4 (the side chains of residues 1
    // and 2) as plain bonds between residues which are no link of the chain
    EXPECT_EQ(-1, md_bond_find(&sys.bond, 0, 6));
    EXPECT_EQ(-1, md_bond_find(&sys.bond, 2, 10));
    EXPECT_EQ(-1, md_bond_find(&sys.bond, 4, 8));
    EXPECT_EQ(-1, md_bond_find(&sys.bond, 1, 3));
    for (int r = 0; r < 5; ++r) EXPECT_TRUE(md_bond_find(&sys.bond, 2 * r, 2 * r + 2) >= 0);
    EXPECT_EQ(1u, md_system_molecule_count(&sys));

    md_vm_arena_destroy(alloc);
}

UTEST(itp, supplement_beads_by_mass) {
    // Particles a GRO file leaves for elements by their names are beads when the topology's masses are those of beads
    // (C1 72 Da, not a carbon's 12) and stay atoms when they are atoms: the CH2 and CH3 of a united atom topology are 14
    // and 15 Da, a carbon of 12 by its name; a heavy hydrogen of hydrogen mass repartitioning is 3 Da.
    static const struct { const char* res; const char* names[4]; float mass[4]; md_particle_kind_t kind; } cases[] = {
        { "OCT", { "C1", "C2", "C3", "C4" }, { 72.0f, 72.0f, 72.0f, 72.0f }, MD_PARTICLE_BEAD },
        { "BUT", { "C1", "C2", "C3", "C4" }, { 15.035f, 14.027f, 14.027f, 15.035f }, MD_PARTICLE_ATOM },
        { "MET", { "C",  "H1", "H2", "H3" }, { 5.96f, 3.024f, 3.024f, 3.024f }, MD_PARTICLE_ATOM },
    };
    for (size_t c = 0; c < MD_COUNTOF(cases); ++c) {
        md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
        char gro[1024];
        int len = snprintf(gro, sizeof(gro), "t\n    4\n");
        for (int i = 0; i < 4; ++i) {
            len += snprintf(gro + len, sizeof(gro) - (size_t)len, "%5d%-5s%5s%5d%8.3f%8.3f%8.3f\n", 1, cases[c].res, cases[c].names[i], i + 1, 1.0 + 0.15 * i, 1.0, 1.0);
        }
        len += snprintf(gro + len, sizeof(gro) - (size_t)len, "   5.00000   5.00000   5.00000\n");
        char itp[1024];
        int il = snprintf(itp, sizeof(itp), "[ moleculetype ]\n%s 1\n[ atoms ]\n", cases[c].res);
        for (int i = 0; i < 4; ++i) {
            il += snprintf(itp + il, sizeof(itp) - (size_t)il, "%d X 1 %s %s %d 0 %.3f\n", i + 1, cases[c].res, cases[c].names[i], i + 1, cases[c].mass[i]);
        }
        il += snprintf(itp + il, sizeof(itp) - (size_t)il, "[ bonds ]\n1 2 1\n2 3 1\n3 4 1\n");

        md_system_t sys = { .alloc = alloc };
        md_system_state_t st = { .alloc = alloc };
        ASSERT_TRUE(md_gro_system_init_from_str(&sys, &st, (md_str_t){gro, (size_t)len}, NULL));
        md_system_infer(&sys, &st, NULL);
        md_itp_data_t data = {0};
        ASSERT_TRUE(md_itp_data_parse_str(&data, (md_str_t){itp, (size_t)il}, MD_STR_LIT(""), alloc));
        ASSERT_TRUE(md_itp_system_supplement(&sys, &data));
        for (size_t i = 0; i < 4; ++i) {
            EXPECT_EQ(cases[c].kind, md_atom_particle_kind(&sys.atom, i));
        }
        if (cases[c].kind == MD_PARTICLE_BEAD) {
            EXPECT_EQ(0, (int)md_atom_atomic_number(&sys.atom, 0));
            EXPECT_NEAR(72.0f, md_atom_mass(&sys.atom, 0), 1e-3f);
        } else {
            EXPECT_NE(0, (int)md_atom_atomic_number(&sys.atom, 0));
        }
        md_vm_arena_destroy(alloc);
    }
}

// A topology applied again, here with other charges: its columns replace those of the first
UTEST(itp, supplement_again_replaces_charge_and_mass) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    const md_str_t gro = MD_STR_LIT(
        "water\n"
        "    3\n"
        "    1SOL     OW    1   0.100   0.100   0.100\n"
        "    1SOL    HW1    2   0.196   0.100   0.100\n"
        "    1SOL    HW2    3   0.076   0.193   0.100\n"
        "   3.00000   3.00000   3.00000\n");
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(md_gro_system_init_from_str(&sys, &state, gro, NULL));
    md_system_infer(&sys, &state, NULL);

    const char* itp_fmt =
        "[ moleculetype ]\nSOL 2\n"
        "[ atoms ]\n"
        "1 OW 1 SOL OW  1 %s 15.9994\n"
        "2 HW 1 SOL HW1 1 %s 1.008\n"
        "3 HW 1 SOL HW2 1 %s 1.008\n"
        "[ bonds ]\n1 2\n1 3\n";
    const char* charges[2][2] = { { "-0.834", "0.417" }, { "-1.0484", "0.5242" } };
    for (int k = 0; k < 2; ++k) {
        char itp[512];
        snprintf(itp, sizeof(itp), itp_fmt, charges[k][0], charges[k][1], charges[k][1]);
        md_itp_data_t data = {0};
        ASSERT_TRUE(md_itp_data_parse_str(&data, md_str_from_cstr(itp), MD_STR_LIT(""), alloc));
        ASSERT_TRUE(md_itp_system_supplement(&sys, &data));
        const md_attribute_t* charge = md_attributes_find(&sys.attributes, MD_STR_LIT("atom/charge"));
        ASSERT_TRUE(charge != NULL);
        float q[3];
        ASSERT_EQ(3u, md_attribute_extract_f32(q, 3, &sys.attributes, charge, md_attribute_slice_all(), md_unit_elementary_charge()));
        EXPECT_NEAR((float)atof(charges[k][0]), q[0], 1e-5f);
    }
    md_vm_arena_destroy(alloc);
}

// A charge or mass given as a macro of #define, as the CHARMM and Martini topologies of GROMACS do (grompp substitutes
// them): the atom takes the macro's value, and an #undef takes it back.
UTEST(itp, macros_for_charge_and_mass) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    const md_str_t text = MD_STR_LIT(
        "#define QN  -0.47\n"
        "#define MC  12.011\n"
        "[ moleculetype ]\n"
        "MOL 1\n"
        "[ atoms ]\n"
        "  1 NH1 1 ALA N  1 QN    14.007\n"
        "  2 CT1 1 ALA CA 2 0.07  MC\n"
        "#undef QN\n"
        "  3 C   1 ALA C  3 QN    MC\n");
    md_itp_data_t data = {0};
    ASSERT_TRUE(md_itp_data_parse_str(&data, text, (md_str_t){0}, alloc));
    ASSERT_EQ(1u, (uint32_t)md_array_size(data.moleculetypes));
    const md_itp_moleculetype_t* mol = &data.moleculetypes[0];
    ASSERT_EQ(3u, (uint32_t)md_array_size(mol->atoms));
    EXPECT_TRUE(mol->atoms[0].has_charge);
    EXPECT_NEAR(-0.47f, mol->atoms[0].charge, 1e-6f);
    EXPECT_TRUE(mol->atoms[1].has_mass);
    EXPECT_NEAR(12.011f, mol->atoms[1].mass, 1e-5f);
    EXPECT_FALSE(mol->atoms[2].has_charge);   // QN is no longer defined
    EXPECT_TRUE(mol->atoms[2].has_mass);
    md_vm_arena_destroy(alloc);
}

// A bentopy system shipped without its .itp files: [ molecules ] names types the topology never defines. Each is defined
// by its first copy: lipids as residues of their own (two entries of one name, the two leaflets, taken together), a
// placed protein's copies all in one residue (bentopy's: named by its placement tag), split into one residue each, and a
// homo-dimer's chain not taken for the unit (the copies of two residues, which the atoms after them do not continue).
static void gro_atom(md_str_writer_t* sb, int resid, const char* res, const char* name, int* nr) {
    const float x = 1.0f + 0.3f * (float)(*nr % 50), y = 1.0f + 0.3f * (float)((*nr / 50) % 50), z = 1.0f + 0.3f * (float)(*nr / 2500);
    md_str_writer_fmt(sb, "%5d%-5s%5s%5d%8.3f%8.3f%8.3f\n", resid, res, name, *nr % 100000, x, y, z);
    *nr += 1;
}

UTEST(itp, molecule_types_defined_by_their_first_copies) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_str_writer_t sb = md_str_writer_create(alloc);
    md_str_writer_push_cstr(&sb, "bentopy\n");
    md_str_writer_push_cstr(&sb, "   43\n");
    int nr = 1;
    static const char* lip[3] = {"NC3", "PO4", "C1A"};
    for (int l = 0; l < 3; ++l) for (int a = 0; a < 3; ++a) gro_atom(&sb, 1 + l, "POPC", lip[a], &nr);        // 9: POPC 2 + POPC 1
    static const char* prot[4] = {"BB", "SC1", "BB", "SC2"};
    for (int c = 0; c < 3; ++c) for (int a = 0; a < 4; ++a) gro_atom(&sb, 0, "pm", prot[a], &nr);              // 12: PROT 3, one residue
    for (int r = 0; r < 2; ++r) { gro_atom(&sb, 1 + r, "LYS", "BB", &nr); gro_atom(&sb, 1 + r, "LYS", "SC1", &nr); }   // 4: SOLO 1, two residues
    for (int c = 0; c < 2; ++c) for (int ch = 0; ch < 2; ++ch) {                                                  // 12: DIMER 2, chains of 3
        gro_atom(&sb, 1, "ALA", "BB", &nr); gro_atom(&sb, 1, "ALA", "SC1", &nr); gro_atom(&sb, 2, "GLY", "BB", &nr);
    }
    for (int c = 0; c < 4; ++c) gro_atom(&sb, 1, "ion", "NA", &nr);                                             // 4: NA 4, one residue
    for (int c = 0; c < 2; ++c) gro_atom(&sb, 2, "ixn", "NA", &nr);                                             // 2: NA 2, placed again, another tag
    md_str_writer_push_cstr(&sb, "  20.00000  20.00000  20.00000\n");
    md_str_t gro = md_str_writer_to_str(&sb);

    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(md_gro_system_init_from_str(&sys, &state, gro, NULL));
    ASSERT_EQ(sys.atom.count, 43u);
    const size_t res_before = sys.residue.count;

    md_itp_data_t data = {0};
    md_str_t top = MD_STR_INIT("#include \"martini_v2.2/missing.itp\"\n[ system ]\nbentopy\n[ molecules ]\nPOPC 2\nPOPC 1\nPROT 3\nSOLO 1\nDIMER 2\nNA 4\nNA 2\n");
    ASSERT_TRUE(md_itp_data_parse_str(&data, top, MD_STR_LIT(""), alloc));
    ASSERT_EQ(md_array_size(data.moleculetypes), 0u);

    ASSERT_TRUE(md_itp_system_supplement(&sys, &data));
    // The proteins' residue split at their backbones as loaded (BB SC1, BB SC2: 6 of 1); one residue per ion now: 3
    // lipids, the proteins' 6, the 2 of the one copy, the dimers' 8, 4 ions (from 1) and 2 more (from 1)
    EXPECT_EQ(res_before, 3u + 6u + 2u + 8u + 1u + 1u);
    EXPECT_EQ(sys.residue.count, 3u + 6u + 2u + 8u + 4u + 2u);
    ASSERT_EQ(sys.instance.mol_type.count, 5u);
    EXPECT_TRUE(md_str_eq(sys.instance.mol_type.name[0], MD_STR_LIT("POPC")));
    EXPECT_TRUE(md_str_eq(sys.instance.mol_type.name[2], MD_STR_LIT("SOLO")));
    EXPECT_TRUE(md_str_eq(sys.instance.mol_type.name[3], MD_STR_LIT("DIMER")));
    ASSERT_EQ(md_system_instance_count(&sys), 3u + 3u + 1u + 2u + 4u + 2u);
    // The one copy is both its residues (the next entry fits after them only); the dimer's copies are 6 atoms: from 25, 31
    EXPECT_EQ(md_system_instance_residue_range(&sys, 6).end - md_system_instance_residue_range(&sys, 6).beg, 2u);
    EXPECT_EQ(md_system_residue_atom_range(&sys, md_system_instance_residue_range(&sys, 7).beg).beg, 25u);
    EXPECT_EQ(md_system_residue_atom_range(&sys, md_system_instance_residue_range(&sys, 8).beg).beg, 31u);
    // No bonds given: none are complete, they are inferred
    for (size_t i = 0; i < sys.atom.count; ++i) EXPECT_FALSE(sys.atom.bonds_complete && sys.atom.bonds_complete[i]);
    // Inferred, the instances are the molecules, of the five types
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
    EXPECT_EQ(md_system_molecule_count(&sys), 15u);
    EXPECT_EQ(md_system_molecule_type_idx(&sys, 7), 3);

    md_vm_arena_destroy(alloc);
}
