#include "utest.h"

#include <md_gl_mol.h>

#include <md_infer.h>
#include <md_system.h>
#include <md_system_state.h>
#include <md_topology_build.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_unitcell.h>

#include "gl_context.h"
#include "system_util.h"
#include "test_executor.h"

#include <md_gl_api.h>

#include <math.h>
#include <string.h>

// What the elements of a representation pick as, of the ranges it is given. Making the batches takes no GL, only the molecule does:
// this one is made up.

static md_gl_mol_t some_molecule(void) {
    return (md_gl_mol_t){
        .atoms      = { .xyz = { .id = 1 }, .count = 10 },
        .bonds      = { .index = { .count = 12 } },
        .partner_count = 3,
        .circles    = { .count = 1 },
        .ring_count = 2,
    };
}

static const md_gl_batch_t* find_batch(const md_gl_batch_t* batches, size_t count, md_gl_prim_t kind) {
    for (size_t i = 0; i < count; ++i) {
        if (batches[i].kind == kind) return &batches[i];
    }
    return NULL;
}

UTEST(gl_mol, elements_pick_from_their_ranges) {
    md_gl_mol_t mol = some_molecule();
    const md_gl_rep_t rep = {
        .type = MD_GL_REP_BALL_AND_STICK, .ball = 1.0f, .stick = 1.0f, .bond_orders = true,
        .pick = { .atom = {100, 110}, .bond = {110, 119}, .ring = {119, 121} },     // Just enough
    };
    md_gl_batch_t batches[8];
    const size_t count = md_gl_mol_batches(batches, MD_COUNTOF(batches), &mol, &rep);
    const md_gl_batch_t* spheres = find_batch(batches, count, MD_GL_SPHERES);
    const md_gl_batch_t* sticks  = find_batch(batches, count, MD_GL_STICKS);
    const md_gl_batch_t* circles = find_batch(batches, count, MD_GL_CIRCLES);
    ASSERT_TRUE(spheres && sticks && circles);
    EXPECT_EQ(100u, spheres->pick_points);
    EXPECT_EQ(100u, sticks->pick_points);
    EXPECT_EQ(110u, sticks->pick_prims);
    EXPECT_EQ(119u, circles->pick_prims);
}

UTEST(gl_mol, elements_without_room_in_their_range_do_not_pick) {
    md_gl_mol_t mol = some_molecule();
    // None, and each one short
    const md_gl_mol_pick_t picks[] = { {0}, { .atom = {100, 109}, .bond = {110, 118}, .ring = {119, 120} } };
    for (size_t i = 0; i < MD_COUNTOF(picks); ++i) {
        const md_gl_rep_t rep = { .type = MD_GL_REP_BALL_AND_STICK, .ball = 1.0f, .stick = 1.0f, .bond_orders = true, .pick = picks[i] };
        md_gl_batch_t batches[8];
        const size_t count = md_gl_mol_batches(batches, MD_COUNTOF(batches), &mol, &rep);
        EXPECT_EQ(3u, count);
        for (size_t b = 0; b < count; ++b) {
            EXPECT_EQ(UINT32_MAX, batches[b].pick_points);
            EXPECT_EQ(UINT32_MAX, batches[b].pick_prims);
        }
    }
}

UTEST(gl_mol, buffers_in_memory) {
    const float data[4] = {1, 2, 3, 4};
    md_gl_buffer_t a = {0}, b = {0}, c = {0};
    md_gl_buffer_data_t d;
    EXPECT_FALSE(md_gl_buffer_data(&d, a));
    md_gl_memory_begin();
    md_gl_memory_begin();
    md_gl_buffer_set(&a, MD_GL_F32, 4, data);
    md_gl_memory_end();
    md_gl_buffer_set(&b, MD_GL_F32X4, 1, data);
    md_gl_buffer_set(&c, MD_GL_F32X3, 7, NULL);
    md_gl_memory_end();
    EXPECT_TRUE(a.id && b.id && c.id && a.id != b.id && b.id != c.id);
    ASSERT_TRUE(md_gl_buffer_data(&d, a));
    EXPECT_TRUE(d.data != data);
    EXPECT_EQ(sizeof(data), d.size);
    EXPECT_EQ(4u, d.count);
    EXPECT_EQ(0, memcmp(d.data, data, sizeof(data)));
    ASSERT_TRUE(md_gl_buffer_data(&d, c));
    EXPECT_TRUE(d.data == NULL);
    EXPECT_EQ(84u, d.size);
    // It stays in memory, and what is freed is used again
    const uint32_t id = a.id;
    md_gl_buffer_set(&a, MD_GL_F32, 2, data + 2);
    EXPECT_EQ(id, a.id);
    ASSERT_TRUE(md_gl_buffer_data(&d, a));
    EXPECT_EQ(2u, d.count);
    EXPECT_EQ(3.0f, ((const float*)d.data)[0]);
    md_gl_buffer_set(&a, MD_GL_F32, 0, NULL);
    EXPECT_EQ(0u, a.id);
    md_gl_memory_begin();
    md_gl_buffer_set(&a, MD_GL_F32, 1, data);
    md_gl_memory_end();
    EXPECT_EQ(id, a.id);
    ASSERT_TRUE(md_gl_buffer_data(&d, b));
    EXPECT_EQ(0, memcmp(d.data, data, sizeof(data)));
    md_gl_buffer_free(&a);
    md_gl_buffer_free(&b);
    md_gl_buffer_free(&c);
}

// A molecule and its batches without a context: methanol, C with three H and O with one
UTEST(gl_mol, molecule_in_memory) {
    const int64_t        z[6]    = { 6, 1, 1, 1, 8, 1 };
    const md_atom_pair_t pair[5] = { {{0, 1}}, {{0, 2}}, {{0, 3}}, {{0, 4}}, {{4, 5}} };
    md_float3_t xyz[2][6] = { {
        {-0.748f, -0.015f, 0.024f}, {-1.293f, -0.202f, -0.901f}, {-1.263f, 0.754f, 0.600f}, {-0.699f, -0.934f, 0.609f}, {0.558f, 0.420f, -0.278f}, {0.716f, 1.404f, 0.137f},
    } };
    for (size_t i = 0; i < 6; ++i) xyz[1][i] = (md_float3_t){ xyz[0][i].x + 1.0f, xyz[0][i].y, 2.0f * xyz[0][i].z };

    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    md_system_t sys = { .alloc = arena };
    const md_topology_desc_t desc  = { .num_atoms = 6, .atomic_number = z, .num_bonds = 5, .bonds = pair, .bonds_complete = true };
    const md_system_state_t  state = { .num_atoms = 6, .xyz = xyz[0], .frame = -1 };
    ASSERT_TRUE(md_topology_system_init(&sys, &desc));
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));

    md_gl_mol_t mol = {0};
    md_gl_memory_begin();
    md_gl_mol_init(&mol, &sys, arena);
    for (size_t frame = 0; frame < 2; ++frame) {
        md_gl_mol_set_xyz(&mol, xyz[frame], NULL, true);
        const md_gl_rep_t rep = { .type = MD_GL_REP_BALL_AND_STICK, .ball = 1.0f, .stick = 1.0f };
        md_gl_batch_t batches[8];
        const size_t count = md_gl_mol_batches(batches, MD_COUNTOF(batches), &mol, &rep);
        const md_gl_batch_t* spheres = find_batch(batches, count, MD_GL_SPHERES);
        const md_gl_batch_t* sticks  = find_batch(batches, count, MD_GL_STICKS);
        ASSERT_TRUE(spheres && sticks);
        md_gl_buffer_data_t d;
        ASSERT_TRUE(md_gl_buffer_data(&d, spheres->points.xyz));
        ASSERT_EQ(6u, d.count);
        EXPECT_EQ((int)MD_GL_F32X3, (int)d.format);
        EXPECT_EQ(0, memcmp(d.data, xyz[frame], sizeof(xyz[frame])));
        EXPECT_EQ(0u, spheres->points.velocity.id);         // Those are what the GPU makes
        ASSERT_TRUE(md_gl_buffer_data(&d, spheres->points.radius));
        EXPECT_EQ(md_atom_radius(&sys.atom, 4), ((const float*)d.data)[4]);
        ASSERT_TRUE(md_gl_buffer_data(&d, sticks->sticks.index.buffer));
        ASSERT_EQ(5u, d.count);
        size_t found = 0;
        for (size_t i = 0; i < 5; ++i) {
            const uint32_t* p = (const uint32_t*)d.data + 2 * i;
            for (size_t k = 0; k < 5; ++k) found += MD_MIN(p[0], p[1]) == (uint32_t)pair[k].idx[0] && MD_MAX(p[0], p[1]) == (uint32_t)pair[k].idx[1];
        }
        EXPECT_EQ(5u, found);
    }
    md_gl_memory_end();
    md_gl_mol_free(&mol);
    EXPECT_EQ(0u, mol.atoms.xyz.id);
    md_arena_allocator_destroy(arena);
}

UTEST(gl_mol, max_bond_length) {
    // In a cell: of the axes it is periodic along
    md_unitcell_t cell = md_unitcell_from_extent(30, 20, 40);
    EXPECT_EQ(10.0f, md_gl_max_bond_length(NULL, NULL, &cell));
    cell = md_unitcell_from_extent(30, 20, 0);      // A slab
    EXPECT_EQ(10.0f, md_gl_max_bond_length(NULL, NULL, &cell));
    cell = md_unitcell_from_extent(0, 0, 14);       // A wire
    EXPECT_EQ(7.0f, md_gl_max_bond_length(NULL, NULL, &cell));
    cell = md_unitcell_from_basis_parameters(30, 24, 16, 15, 5, 3);
    EXPECT_EQ(8.0f, md_gl_max_bond_length(NULL, NULL, &cell));
    cell = md_unitcell_from_extent(4, 4, 4);        // Of a crystal
    EXPECT_EQ(3.0f, md_gl_max_bond_length(NULL, NULL, &cell));

    // Without one: by the bonds
    const md_unitcell_t none = md_unitcell_none();
    EXPECT_EQ(5.0f, md_gl_max_bond_length(NULL, NULL, NULL));
    EXPECT_EQ(5.0f, md_gl_max_bond_length(NULL, NULL, &none));

    const int64_t        z[3]    = { 6, 6, 6 };
    const md_atom_pair_t pair[2] = { {{0, 1}}, {{1, 2}} };
    md_float3_t xyz[3] = { {0, 0, 0}, {1.5f, 0, 0}, {1.5f, 1.5f, 0} };
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    md_system_t sys = { .alloc = arena };
    const md_topology_desc_t desc = { .num_atoms = 3, .atomic_number = z, .num_bonds = 2, .bonds = pair, .bonds_complete = true };
    const md_system_state_t state = { .num_atoms = 3, .xyz = xyz, .frame = -1 };
    ASSERT_TRUE(md_topology_system_init(&sys, &desc));
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
    ASSERT_EQ(2u, sys.bond.count);
    EXPECT_EQ(5.0f, md_gl_max_bond_length(&sys, NULL, NULL));
    EXPECT_EQ(5.0f, md_gl_max_bond_length(&sys, xyz, &none));
    xyz[2].y = 8.0f;    // As the springs of an elastic network
    EXPECT_EQ(12.0f, md_gl_max_bond_length(&sys, xyz, NULL));
    // In a cell the bonds do not matter
    cell = md_unitcell_from_extent(30, 20, 40);
    EXPECT_EQ(10.0f, md_gl_max_bond_length(&sys, xyz, &cell));
    // A position which is no number is of no length
    xyz[0].x = NAN;
    EXPECT_EQ(12.0f, md_gl_max_bond_length(&sys, xyz, NULL));
    md_arena_allocator_destroy(arena);
}

// The secondary structure of segments as letters: Helix, h 3-10 helix, Sheet, b bridge, anything else coil
static void ss_from_letters(md_secondary_structure_t* out, const char* str) {
    for (; *str; ++str) {
        *out++ = *str == 'H' ? MD_SECONDARY_STRUCTURE_HELIX_ALPHA : *str == 'h' ? MD_SECONDARY_STRUCTURE_HELIX_310 :
                 *str == 'S' ? MD_SECONDARY_STRUCTURE_BETA_SHEET  : *str == 'b' ? MD_SECONDARY_STRUCTURE_BETA_BRIDGE : MD_SECONDARY_STRUCTURE_COIL;
    }
}

UTEST(gl_mol, secondary_structure_of_a_frame) {
    uint32_t offset[] = { 0, 8, 16 };
    const md_protein_backbone_data_t backbone = { .range = { .count = 2, .offset = offset }, .segment = { .count = 18 } };
    //                          first chain, second, and two of none
    const char* str      = "HHCHCSbC" "CSCSCCSC" "HC";
    const char* expected = "HHHHCSSC" "CSSSCCSC" "HC";
    md_secondary_structure_t ss[18];
    ss_from_letters(ss, str);
    const md_secondary_structure_t* const frames[1] = { ss };
    md_gl_secondary_structure_t w[18];
    md_gl_secondary_structure_weights(w, frames, 1, 0.7f, &backbone, NULL);
    for (size_t i = 0; i < 18; ++i) {
        EXPECT_EQ(expected[i] == 'H' ? 1.0f : 0.0f, w[i].helix);
        EXPECT_EQ(expected[i] == 'S' ? 1.0f : 0.0f, w[i].sheet);
    }
    // The end of a chain is not beside the start of the next
    ss_from_letters(ss, "CCCCCCHC" "HCCCCCCC" "HC");
    md_gl_secondary_structure_weights(w, frames, 1, 0.0f, &backbone, NULL);
    EXPECT_EQ(0.0f, w[7].helix);
}

UTEST(gl_mol, secondary_structure_between_frames) {
    uint32_t offset[] = { 0, 4 };
    md_protein_backbone_data_t backbone = { .range = { .count = 1, .offset = offset }, .segment = { .count = 4 } };
    md_secondary_structure_t ss[4][5];
    const md_secondary_structure_t* const frames[4] = { ss[0], ss[1], ss[2], ss[3] };
    md_gl_secondary_structure_t w[5];

    // The second segment is a coil within a helix in the second of two frames: of it in both, and changes along with the helix
    ss_from_letters(ss[0], "HCCC");
    ss_from_letters(ss[1], "HCHS");
    md_gl_secondary_structure_weights(w, frames, 2, 0.25f, &backbone, NULL);
    EXPECT_EQ(1.0f,  w[0].helix);
    EXPECT_EQ(0.25f, w[1].helix);
    EXPECT_EQ(0.25f, w[2].helix);
    EXPECT_EQ(0.25f, w[3].sheet);
    EXPECT_EQ(0.0f,  w[3].helix);

    // Of four: eased between the two in the middle, without what only one of them has
    ss_from_letters(ss[0], "HCCSS");
    ss_from_letters(ss[1], "CCCSH");
    ss_from_letters(ss[2], "HSCHH");
    ss_from_letters(ss[3], "HCCHH");
    offset[1] = 5;
    backbone.segment.count = 5;
    md_gl_secondary_structure_weights(w, frames, 4, 0.5f, &backbone, NULL);
    EXPECT_EQ(1.0f, w[0].helix);
    EXPECT_EQ(0.0f, w[1].sheet);
    EXPECT_EQ(0.0f, w[2].helix);
    EXPECT_EQ(0.5f, w[3].helix);
    EXPECT_EQ(0.5f, w[3].sheet);
    EXPECT_EQ(1.0f, w[4].helix);
    md_gl_secondary_structure_weights(w, frames, 4, 0.1f, &backbone, NULL);
    EXPECT_NEAR(0.00856f, w[3].helix, 1.0e-6f);
}

// Over a made up trajectory, a chain of every noise there is: no weight jumps, within an interval or over a frame, and none leaves
// 0 to 1
UTEST(gl_mol, secondary_structure_is_continuous) {
    enum { NUM_FRAMES = 40, NUM_SEGMENTS = 3000, STEPS = 32 };
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    md_secondary_structure_t* ss = md_alloc(arena, NUM_FRAMES * NUM_SEGMENTS * sizeof(md_secondary_structure_t));
    uint32_t seed = 1;
    for (size_t i = 0; i < NUM_FRAMES * NUM_SEGMENTS; ++i) {
        seed = seed * 1664525u + 1013904223u;
        const uint32_t r = seed >> 28;
        ss[i] = r < 6 ? MD_SECONDARY_STRUCTURE_COIL : r < 11 ? MD_SECONDARY_STRUCTURE_HELIX_ALPHA : MD_SECONDARY_STRUCTURE_BETA_SHEET;
    }
    uint32_t offset[] = { 0, 1000, 1001, 2500, NUM_SEGMENTS };
    const md_protein_backbone_data_t backbone = { .range = { .count = 4, .offset = offset }, .segment = { .count = NUM_SEGMENTS } };
    md_gl_secondary_structure_t* w      = md_alloc(arena, NUM_SEGMENTS * sizeof(*w));
    md_gl_secondary_structure_t* prev   = md_alloc(arena, NUM_SEGMENTS * sizeof(*w));
    md_gl_secondary_structure_t* shared = md_alloc(arena, NUM_SEGMENTS * sizeof(*w));
    test_executor_t te = test_executor_shuffled(3);

    for (size_t count = 2; count <= 4; count += 2) {
        float most = 0.0f;
        size_t outside = 0;
        for (int step = 0; step < (NUM_FRAMES - 1) * STEPS; ++step) {
            const int   k = step / STEPS;
            const float t = (float)(step % STEPS) / (float)STEPS;
            const md_secondary_structure_t* frames[4] = {
                ss + NUM_SEGMENTS * MD_MAX(k - 1, 0), ss + NUM_SEGMENTS * k, ss + NUM_SEGMENTS * (k + 1), ss + NUM_SEGMENTS * MD_MIN(k + 2, NUM_FRAMES - 1),
            };
            const md_secondary_structure_t* const* used = count == 2 ? frames + 1 : frames;
            md_gl_secondary_structure_weights(w, used, count, t, &backbone, NULL);
            if (step % 101 == 0) {
                md_gl_secondary_structure_weights(shared, used, count, t, &backbone, test_executor(&te));
                EXPECT_EQ(0, memcmp(w, shared, NUM_SEGMENTS * sizeof(*w)));
            }
            for (size_t i = 0; i < NUM_SEGMENTS; ++i) {
                outside += w[i].helix < 0.0f || w[i].sheet < 0.0f || w[i].helix + w[i].sheet > 1.00001f;
                if (step == 0) continue;
                most = MD_MAX(most, fabsf(w[i].helix - prev[i].helix));
                most = MD_MAX(most, fabsf(w[i].sheet - prev[i].sheet));
            }
            md_memcpy(prev, w, NUM_SEGMENTS * sizeof(*w));
        }
        EXPECT_EQ(0u, outside);
        EXPECT_LT(most, 2.0f / STEPS);      // The steepest of the easing is 15/8
        EXPECT_GT(most, 0.9f / STEPS);
    }
    md_arena_allocator_destroy(arena);
}

UTEST(gl_mol, a_surface_is_spheres_saddles_and_probes) {
    md_gl_mol_t mol = some_molecule();
    const md_gl_ses_t surface = { .probe_radius = 1.4f, .saddle_count = 7, .probe_count = 5 };
    md_gl_rep_t rep = {
        .type = MD_GL_REP_SES, .ses = &surface,
        .pick = { .atom = {100, 110} },
    };
    md_gl_batch_t batches[8];
    size_t count = md_gl_mol_batches(batches, MD_COUNTOF(batches), &mol, &rep);
    ASSERT_EQ(3u, count);
    const md_gl_batch_t* spheres = find_batch(batches, count, MD_GL_SPHERES);
    const md_gl_batch_t* saddles = find_batch(batches, count, MD_GL_SADDLES);
    const md_gl_batch_t* probes  = find_batch(batches, count, MD_GL_PROBES);
    ASSERT_TRUE(spheres && saddles && probes);

    // The atoms as they are, those with a patch of their own. The rest is of all points: it is shown when the atoms are
    EXPECT_EQ(1.0f, spheres->spheres.scale);
    EXPECT_TRUE(spheres->subset == &surface.exposed);
    EXPECT_TRUE(saddles->subset == NULL);
    EXPECT_EQ(7u, saddles->count);
    EXPECT_EQ(5u, probes->count);
    for (size_t i = 0; i < count; ++i) EXPECT_EQ(100u, batches[i].pick_points);

    // Of a part of the molecule
    const md_gl_subset_t part = { .count = 10, .size = 4 };
    rep.subset = &part;
    count = md_gl_mol_batches(batches, MD_COUNTOF(batches), &mol, &rep);
    EXPECT_EQ(3u, count);
    for (size_t i = 0; i < count; ++i) EXPECT_TRUE(batches[i].subset == &part);

    // None was given
    rep.ses = NULL;
    EXPECT_EQ(0u, md_gl_mol_batch_count(&mol, &rep));
}

// A bond across the boundary is not drawn: by the cell the molecule is in, and in none by its system
UTEST(gl_mol, bonds_across_the_boundary) {
    const int64_t        z[3]    = { 6, 6, 6 };
    const md_atom_pair_t pair[2] = { {{0, 1}}, {{1, 2}} };
    md_float3_t xyz[3] = { {0, 0, 0}, {1.5f, 0, 0}, {1.5f, 8.0f, 0} };      // The second as a spring of an elastic network
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    md_system_t sys = { .alloc = arena };
    const md_topology_desc_t desc = { .num_atoms = 3, .atomic_number = z, .num_bonds = 2, .bonds = pair, .bonds_complete = true };
    const md_system_state_t state = { .num_atoms = 3, .xyz = xyz, .frame = -1 };
    ASSERT_TRUE(md_topology_system_init(&sys, &desc));
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));

    md_gl_mol_t mol = {0};
    md_gl_memory_begin();
    md_gl_mol_init(&mol, &sys, arena);
    const md_gl_rep_t rep = { .type = MD_GL_REP_LICORICE, .stick = 1.0f };
    const md_unitcell_t cell = md_unitcell_from_extent(30, 20, 40);
    const struct { const md_unitcell_t* cell; float length; } cases[] = { {NULL, 12.0f}, {&cell, 10.0f}, {NULL, 12.0f} };
    for (size_t i = 0; i < MD_COUNTOF(cases); ++i) {
        md_gl_mol_set_xyz(&mol, xyz, cases[i].cell, true);
        if (i == 1) md_gl_mol_set_bonds(&mol, &sys, NULL, NULL);    // Changes nothing of the cell
        md_gl_batch_t batches[8];
        const size_t count = md_gl_mol_batches(batches, MD_COUNTOF(batches), &mol, &rep);
        const md_gl_batch_t* sticks = find_batch(batches, count, MD_GL_STICKS);
        ASSERT_TRUE(sticks);
        EXPECT_EQ(cases[i].length, sticks->max_length);
    }
    md_gl_mol_free(&mol);
    md_gl_memory_end();
    md_arena_allocator_destroy(arena);
}

UTEST(gl_mol, secondary_structure_of_a_molecule) {
    reference_systems_t ref;
    reference_systems_load(&ref);
    md_system_t* sys = &ref.mol_ala;
    const size_t count = sys->protein_backbone.segment.count;
    ASSERT_LT(8u, count);
    md_secondary_structure_t* ss[2] = { md_alloc(ref.alloc, count * sizeof(**ss)), md_alloc(ref.alloc, count * sizeof(**ss)) };
    for (size_t i = 0; i < count; ++i) {
        ss[0][i] = i < count / 2 ? MD_SECONDARY_STRUCTURE_HELIX_ALPHA : MD_SECONDARY_STRUCTURE_COIL;
        ss[1][i] = i < count / 4 ? MD_SECONDARY_STRUCTURE_HELIX_ALPHA : MD_SECONDARY_STRUCTURE_BETA_SHEET;
    }
    const md_secondary_structure_t* const frames[2] = { ss[0], ss[1] };

    md_gl_mol_t mol[2] = {0};
    md_gl_memory_begin();
    for (int i = 0; i < 2; ++i) md_gl_mol_init(&mol[i], sys, ref.alloc);
    md_gl_mol_set_secondary_structure(&mol[0], sys, frames, 2, 0.25f, NULL);
    md_gl_secondary_structure_t* w = md_alloc(ref.alloc, count * sizeof(*w));
    md_gl_secondary_structure_weights(w, frames, 2, 0.25f, &sys->protein_backbone, NULL);
    md_gl_spline_set_cartoon(&mol[1].backbone, w);
    md_gl_buffer_data_t a, b;
    ASSERT_TRUE(md_gl_buffer_data(&a, mol[0].backbone.profile));
    ASSERT_TRUE(md_gl_buffer_data(&b, mol[1].backbone.profile));
    ASSERT_EQ(count, a.count);
    ASSERT_EQ(count, b.count);
    EXPECT_EQ(0, memcmp(a.data, b.data, count * sizeof(uint32_t)));
    EXPECT_NE(((const uint32_t*)a.data)[0], ((const uint32_t*)a.data)[count - 1]);
    for (int i = 0; i < 2; ++i) md_gl_mol_free(&mol[i]);

    // That of its reference from the start
    md_secondary_structure_t* of_ref = md_system_state_secondary_structure_write(&sys->reference, sys);
    ASSERT_TRUE(of_ref);
    memcpy(of_ref, ss[1], count * sizeof(*of_ref));
    for (int i = 0; i < 2; ++i) md_gl_mol_init(&mol[i], sys, ref.alloc);
    md_gl_mol_set_secondary_structure(&mol[1], sys, &frames[1], 1, 0.0f, NULL);
    ASSERT_TRUE(md_gl_buffer_data(&a, mol[0].backbone.profile));
    ASSERT_TRUE(md_gl_buffer_data(&b, mol[1].backbone.profile));
    EXPECT_EQ(0, memcmp(a.data, b.data, count * sizeof(uint32_t)));
    for (int i = 0; i < 2; ++i) md_gl_mol_free(&mol[i]);

    // None to show it
    md_gl_mol_init(&mol[0], &ref.mol_pftaa, ref.alloc);
    md_gl_mol_set_secondary_structure(&mol[0], &ref.mol_pftaa, frames, 2, 0.25f, NULL);
    EXPECT_EQ(0u, mol[0].backbone.count);
    md_gl_mol_free(&mol[0]);
    md_gl_memory_end();
    reference_systems_free(&ref);
}

// The way a point went, whichever of the boundaries of the cell it crossed
UTEST(gl_mol, velocities_across_the_boundary) {
    gl_context_t gl;
    if (!gl_context_init(&gl)) UTEST_SKIP("No OpenGL context");
    // Velocities are found by a draw, which needs a framebuffer, also if nothing is written there. A context may come without one
    GLuint fbo, tex;
    glGenTextures(1, &tex);
    glBindTexture(GL_TEXTURE_2D, tex);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, 1, 1, 0, GL_RGBA, GL_UNSIGNED_BYTE, NULL);
    glGenFramebuffers(1, &fbo);
    glBindFramebuffer(GL_FRAMEBUFFER, fbo);
    glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, tex, 0);
    const md_unitcell_t cells[] = {
        md_unitcell_from_extent(30, 20, 40),
        md_unitcell_from_basis_parameters(30, 30, 20, 12, -9, 14),
        md_unitcell_from_extent(30, 20, 0),
        md_unitcell_none(),
    };
    for (size_t c = 0; c < MD_COUNTOF(cells); ++c) {
        enum { N = 27 };
        float A[3][3] = {0};
        md_unitcell_A_extract_float(A, &cells[c]);
        md_float3_t from[N], to[N], way[N], got[N];
        for (int i = 0; i < N; ++i) {
            const int n[3] = { i % 3 - 1, i / 3 % 3 - 1, i / 9 - 1 };
            way[i]  = (md_float3_t){ 0.5f - 0.1f * (i % 7), 0.03f * i, -0.2f + 0.07f * (i % 5) };
            from[i] = (md_float3_t){ 1.0f * i, 0.5f * i, 20.0f - 0.3f * i };
            for (int d = 0; d < 3; ++d) to[i].elem[d] = from[i].elem[d] + way[i].elem[d] + n[0] * A[0][d] + n[1] * A[1][d] + n[2] * A[2][d];
        }
        md_gl_points_t points = {0};
        md_gl_points_set_xyz(&points, from, N, &cells[c], true);
        EXPECT_EQ(0u, points.velocity.id);      // They were nowhere before
        md_gl_points_set_xyz(&points, to, N, &cells[c], true);
        ASSERT_NE(0u, points.velocity.id);
        glBindBuffer(GL_COPY_READ_BUFFER, points.velocity.id);
        glGetBufferSubData(GL_COPY_READ_BUFFER, 0, sizeof(got), got);
        glBindBuffer(GL_COPY_READ_BUFFER, 0);
        for (int i = 0; i < N; ++i) {
            for (int d = 0; d < 3; ++d) EXPECT_NEAR(way[i].elem[d], got[i].elem[d], 1.0e-4f);
        }
        md_gl_points_set_xyz(&points, to, N, &cells[c], false);
        EXPECT_EQ(0u, points.velocity.id);
        md_gl_points_free(&points);
        EXPECT_EQ(0u, glGetError());
    }
    glBindFramebuffer(GL_FRAMEBUFFER, 0);
    glDeleteFramebuffers(1, &fbo);
    glDeleteTextures(1, &tex);
    md_gl_shutdown();
    gl_context_free(&gl);
}
