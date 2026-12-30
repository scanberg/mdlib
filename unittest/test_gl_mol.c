#include "utest.h"

#include <md_gl_mol.h>

#include <md_infer.h>
#include <md_system.h>
#include <md_system_state.h>
#include <md_topology_build.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>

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
