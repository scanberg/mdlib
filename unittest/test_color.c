#include "utest.h"

#include <md_color.h>
#include <md_pdb.h>
#include <md_system.h>
#include <md_infer.h>
#include <core/md_arena_allocator.h>
#include <core/md_common.h>

#include "system_util.h"

#define WHITE 0xFFFFFFFFu

// Two residues of the same name in chain A, water in chain B
static const char color_pdb[] =
    "ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00  0.00           N\n"
    "ATOM      2  CA  GLY A   1       1.458   0.000   0.000  1.00  0.00           C\n"
    "ATOM      3  C   GLY A   1       2.009   1.420   0.000  1.00  0.00           C\n"
    "ATOM      4  O   GLY A   1       1.251   2.390   0.000  1.00  0.00           O\n"
    "ATOM      5  N   GLY A   2       3.332   1.536   0.000  1.00  0.00           N\n"
    "ATOM      6  CA  GLY A   2       3.988   2.839   0.000  1.00  0.00           C\n"
    "ATOM      7  C   GLY A   2       5.504   2.693   0.000  1.00  0.00           C\n"
    "ATOM      8  O   GLY A   2       6.030   1.580   0.000  1.00  0.00           O\n"
    "TER\n"
    "HETATM    9  O   HOH B   3      20.000  20.000  20.000  1.00  0.00           O\n"
    "HETATM   10  H1  HOH B   3      20.957  20.000  20.000  1.00  0.00           H\n"
    "HETATM   11  H2  HOH B   3      19.760  20.927  20.000  1.00  0.00           H\n"
    "END\n";

// The first value is that of the start of the wheel. Consecutive and large values, which are close in floats, are apart
UTEST(color, values) {
    EXPECT_EQ(0xFF09D0F6u, md_color_of_value(0));
    for (uint32_t i = 0; i < 1000; ++i) {
        EXPECT_NE(md_color_of_value(i), md_color_of_value(i + 1));
        EXPECT_NE(md_color_of_value(UINT32_MAX - i), md_color_of_value(UINT32_MAX - i - 1));
        EXPECT_EQ(0xFFu, md_color_of_value(i) >> 24);
    }
}

UTEST(color, atoms) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = {.alloc = alloc};
    md_system_state_t state = {.alloc = alloc};
    ASSERT_TRUE(md_pdb_system_init_from_str(&sys, &state, md_str_from_cstr(color_pdb), NULL));
    ASSERT_TRUE(test_infer_as_loaded(&sys, &state));
    md_system_infer_type_colors(&sys);

    enum { N = 11 };
    uint32_t c[N];
    ASSERT_EQ((size_t)N, md_system_atom_colors(c, N, &sys, MD_COLOR_BY_PARTICLE_TYPE));
    EXPECT_EQ(c[1], c[5]);      // CA
    EXPECT_NE(c[0], c[1]);

    md_system_atom_colors(c, N, &sys, MD_COLOR_BY_PARTICLE_INDEX);
    for (uint32_t i = 0; i < N; ++i) EXPECT_EQ(md_color_of_value(i), c[i]);

    const md_color_by_t same[] = {MD_COLOR_BY_RESIDUE_TYPE, MD_COLOR_BY_RESIDUE_NAME, MD_COLOR_BY_CHAIN_ID, MD_COLOR_BY_CHAIN_INDEX, MD_COLOR_BY_PART_INDEX};
    for (size_t k = 0; k < MD_COUNTOF(same); ++k) {
        md_system_atom_colors(c, N, &sys, same[k]);
        for (size_t i = 1; i < 8; ++i) EXPECT_EQ(c[0], c[i]);
        EXPECT_NE(c[0], c[8]);
        EXPECT_EQ(c[8], c[10]);
    }

    md_system_atom_colors(c, N, &sys, MD_COLOR_BY_RESIDUE_INDEX);
    EXPECT_EQ(md_color_of_value(0), c[3]);
    EXPECT_EQ(md_color_of_value(1), c[4]);
    EXPECT_EQ(md_color_of_value(2), c[8]);
    md_system_atom_colors(c, N, &sys, MD_COLOR_BY_RESIDUE_SEQ_ID);
    EXPECT_EQ(md_color_of_value(1), c[3]);
    EXPECT_EQ(md_color_of_value(3), c[8]);
    md_system_atom_colors(c, N, &sys, MD_COLOR_BY_CHAIN_ID);
    EXPECT_EQ(md_color_of_value('A'), c[0]);

    // Water is no strand
    md_system_atom_colors(c, N, &sys, MD_COLOR_BY_STRAND_INDEX);
    EXPECT_EQ(md_color_of_value(0), c[0]);
    EXPECT_EQ(c[0], c[7]);
    EXPECT_EQ(WHITE, c[8]);

    // No more than the capacity is written, the count is that of the system
    c[2] = 0;
    EXPECT_EQ((size_t)N, md_system_atom_colors(c, 2, &sys, MD_COLOR_BY_RESIDUE_INDEX));
    EXPECT_EQ(md_color_of_value(0), c[1]);
    EXPECT_EQ(0u, c[2]);
    EXPECT_EQ((size_t)N, md_system_atom_colors(NULL, 0, &sys, MD_COLOR_BY_CHAIN_ID));

    md_vm_arena_destroy(alloc);
}

UTEST(color, secondary_structure) {
    // Six residues of two atoms, of which the last is no protein
    uint32_t atom_offset[] = {0, 2, 4, 6, 8, 10, 12};
    uint32_t range_offset[] = {0, 5};
    md_residue_idx_t res_idx[] = {0, 1, 2, 3, 4};
    md_amino_acid_atoms_t atoms[5] = {0};
    md_system_t sys = {0};
    sys.atom.count = 12;
    sys.residue.count = 6;
    sys.residue.atom_offset = atom_offset;
    sys.protein_backbone.range.count = 1;
    sys.protein_backbone.range.offset = range_offset;
    sys.protein_backbone.segment.count = 5;
    sys.protein_backbone.segment.atoms = atoms;
    sys.protein_backbone.segment.res_idx = res_idx;

    const md_secondary_structure_t ss[] = {
        MD_SECONDARY_STRUCTURE_BETA_SHEET, MD_SECONDARY_STRUCTURE_COIL, MD_SECONDARY_STRUCTURE_BETA_BRIDGE,
        MD_SECONDARY_STRUCTURE_TURN, MD_SECONDARY_STRUCTURE_HELIX_ALPHA,
    };
    const md_secondary_structure_colors_t colors = {.coil = 1, .helix = 2, .sheet = 3, .other = 4};
    const uint32_t expected[] = {3, 3, 3, 1, 2, 4};     // The coil within the sheet is of the sheet

    uint32_t c[12];
    ASSERT_EQ(12u, md_system_atom_colors_secondary_structure(c, 12, &sys, ss, &colors));
    for (size_t i = 0; i < 12; ++i) EXPECT_EQ(expected[i / 2], c[i]);

    md_system_atom_colors_secondary_structure(c, 12, &sys, NULL, &colors);
    for (size_t i = 0; i < 12; ++i) EXPECT_EQ(4u, c[i]);
}
