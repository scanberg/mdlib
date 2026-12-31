#include "utest.h"
#include "test_executor.h"

#include <md_system.h>
#include <md_system_state.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_geom.h>
#include <core/md_vec_math.h>

#include <float.h>
#include <math.h>
#include <string.h>

// The state between frames (md_system_state_interpolate)

enum { NUM_ATOMS = 5003 };      // Several blocks, the last of them short and of no multiple of eight

static md_float3_t velocity_of(size_t i) {
    return (md_float3_t){ 0.9f * sinf((float)i), 0.7f * cosf(1.7f * (float)i), 0.8f * sinf(0.3f * (float)i + 1.0f) };
}

// Atoms that each move along a line, wrapped into the cell, in frame of a trajectory
static void frame_of(md_system_state_t* out, size_t count, double frame, md_unitcell_t cell, md_allocator_i* alloc) {
    out->alloc = alloc;
    md_system_state_init(out, count);
    for (size_t i = 0; i < count; ++i) {
        const md_float3_t v = velocity_of(i);
        out->xyz[i] = (md_float3_t){ (float)(i % 17) + v.x * (float)frame, (float)(i % 23) * 0.8f + v.y * (float)frame, (float)(i % 13) + v.z * (float)frame };
    }
    out->unitcell = cell;
    out->frame    = frame;
    if (cell.flags) md_geom_pbc((float*)out->xyz, 0, NULL, count, &cell);
}

// The farthest any atom is from where it is, by the shortest way
static float farthest(const md_system_state_t* a, const md_system_state_t* b, const md_unitcell_t* cell) {
    float most = 0.0f;
    for (size_t i = 0; i < a->num_atoms; ++i) {
        const md_float3_t d = md_float3_sub(a->xyz[i], b->xyz[i]);
        float least = FLT_MAX;
        for (int n = 0; n < 27; ++n) {
            const double u = n % 3 - 1, v = n / 3 % 3 - 1, w = n / 9 - 1;
            const md_float3_t image = { (float)(u * cell->x + v * cell->xy + w * cell->xz), (float)(v * cell->y + w * cell->yz), (float)(w * cell->z) };
            least = MD_MIN(least, md_float3_length(md_float3_add(d, image)));
        }
        most = MD_MAX(most, least);
    }
    return most;
}

static bool same_cell(const md_unitcell_t* a, const md_unitcell_t* b) {
    return a->x == b->x && a->y == b->y && a->z == b->z && a->xy == b->xy && a->xz == b->xz && a->yz == b->yz && a->flags == b->flags;
}

UTEST(system_state, interpolate_along_lines) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    test_executor_t shuffled = test_executor_shuffled(3);
    test_executor_t threads  = test_executor_threads(4);
    const md_executor_t* executors[] = { NULL, test_executor(&shuffled), test_executor(&threads) };

    const md_unitcell_t cells[] = {
        md_unitcell_none(),
        md_unitcell_from_extent(17, 19, 13),
        md_unitcell_from_extent(17, 19, 0),
        md_unitcell_from_basis_parameters(17, 19, 13, 4, -3, 2),
    };
    for (size_t c = 0; c < MD_COUNTOF(cells); ++c) {
        md_system_state_t frame[4] = {0}, expected = {0}, out = {0};
        for (size_t i = 0; i < 4; ++i) frame_of(&frame[i], NUM_ATOMS, 3.0 + (double)i, cells[c], arena);
        const md_system_state_t* const in[4] = { &frame[0], &frame[1], &frame[2], &frame[3] };
        const md_system_state_t* const two[4] = { NULL, &frame[1], &frame[2], NULL };
        out.alloc = arena;
        md_system_state_init(&out, NUM_ATOMS);
        out.frame = 17.0;

        const float t = 0.3f;
        frame_of(&expected, NUM_ATOMS, 4.3, cells[c], arena);
        // Each of them keeps to a line that is one
        float spline[4], bspline[4];
        md_geom_cubic_spline_weights(spline, t, 0.5f);
        md_geom_cubic_bspline_weights(bspline, t);
        const float line[4] = { 0, 1.0f - t, t, 0 };
        const struct { const md_system_state_t* const* in; const float* w; } ways[] = { { two, line }, { in, line }, { in, spline }, { in, bspline } };

        for (size_t w = 0; w < MD_COUNTOF(ways); ++w) {
            for (size_t e = 0; e < MD_COUNTOF(executors); ++e) {
                md_memset(out.xyz, 0, NUM_ATOMS * sizeof(md_float3_t));
                ASSERT_TRUE(md_system_state_interpolate(&out, ways[w].in, ways[w].w, executors[e]));
                EXPECT_LT(farthest(&out, &expected, &cells[c]), 2.0e-4f);
                EXPECT_TRUE(same_cell(&out.unitcell, &cells[c]));
                EXPECT_EQ((size_t)NUM_ATOMS, out.num_atoms);
                EXPECT_EQ(17.0, out.frame);     // The caller's
            }
        }
    }
    md_arena_allocator_destroy(arena);
}

UTEST(system_state, interpolate_lands_on_frames) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    md_system_state_t frame[4] = {0}, out = { .alloc = arena };
    for (size_t i = 0; i < 4; ++i) {
        frame_of(&frame[i], NUM_ATOMS, (double)(i * i), md_unitcell_from_basis_parameters(17.1 + 0.1 * (double)i, 19, 13, 4.3, 0, 0.1 * (double)i), arena);
    }
    const md_system_state_t* const in[4] = { &frame[0], &frame[1], &frame[2], &frame[3] };
    md_system_state_init(&out, NUM_ATOMS);
    float w[4];
    for (size_t i = 1; i < 3; ++i) {
        md_geom_cubic_spline_weights(w, (float)(i - 1), 0.5f);
        ASSERT_TRUE(md_system_state_interpolate(&out, in, w, NULL));
        EXPECT_EQ(0, memcmp(out.xyz, frame[i].xyz, NUM_ATOMS * sizeof(md_float3_t)));
        EXPECT_TRUE(same_cell(&out.unitcell, &frame[i].unitcell));
    }
    // A frame alone
    const md_system_state_t* const one[4] = { NULL, NULL, &frame[2], NULL };
    const float copy[4] = { 0, 0, 1, 0 };
    md_memset(out.xyz, 0, NUM_ATOMS * sizeof(md_float3_t));
    ASSERT_TRUE(md_system_state_interpolate(&out, one, copy, NULL));
    EXPECT_EQ(0, memcmp(out.xyz, frame[2].xyz, NUM_ATOMS * sizeof(md_float3_t)));
    md_arena_allocator_destroy(arena);
}

UTEST(system_state, interpolate_cell) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    md_system_state_t frame[4] = {0}, out = { .alloc = arena };
    for (size_t i = 0; i < 4; ++i) {
        const double k = (double)i;
        frame_of(&frame[i], 8, k, md_unitcell_from_basis_parameters(20 + k, 30 - k, 25, 2 * k, 1, -k), arena);
    }
    const md_system_state_t* const in[4] = { &frame[0], &frame[1], &frame[2], &frame[3] };
    md_system_state_init(&out, 8);
    float w[4];
    md_geom_cubic_spline_weights(w, 0.25f, 0.5f);
    ASSERT_TRUE(md_system_state_interpolate(&out, in, w, NULL));
    EXPECT_NEAR(21.25, out.unitcell.x,  1.0e-5);
    EXPECT_NEAR(28.75, out.unitcell.y,  1.0e-5);
    EXPECT_EQ(25.0, out.unitcell.z);
    EXPECT_NEAR(2.5,   out.unitcell.xy, 1.0e-5);
    EXPECT_EQ(1.0, out.unitcell.xz);
    EXPECT_NEAR(-1.25, out.unitcell.yz, 1.0e-5);
    EXPECT_TRUE(md_unitcell_is_triclinic(&out.unitcell));

    // One without a cell: nothing is between it and one with, so that of the frame beside it
    frame[2].unitcell = md_unitcell_none();
    const float early[4] = { 0, 0.75f, 0.25f, 0 }, late[4] = { 0, 0.25f, 0.75f, 0 };
    ASSERT_TRUE(md_system_state_interpolate(&out, in, early, NULL));
    EXPECT_TRUE(same_cell(&out.unitcell, &frame[1].unitcell));
    ASSERT_TRUE(md_system_state_interpolate(&out, in, late, NULL));
    EXPECT_EQ(0u, (uint32_t)out.unitcell.flags);
    // What has no weight has no say
    const float ends[4] = { 0, 1, 0, 0 };
    ASSERT_TRUE(md_system_state_interpolate(&out, in, ends, NULL));
    EXPECT_TRUE(same_cell(&out.unitcell, &frame[1].unitcell));
    md_arena_allocator_destroy(arena);
}

UTEST(system_state, interpolate_refuses_other_atoms) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    md_system_state_t a = {0}, b = {0}, empty = {0}, out = {0}, before = {0};
    frame_of(&a, 20, 0, md_unitcell_from_extent(17, 19, 13), arena);
    frame_of(&b, 21, 1, md_unitcell_from_extent(17, 19, 13), arena);
    frame_of(&out, 20, 5, md_unitcell_from_extent(11, 12, 13), arena);
    frame_of(&before, 20, 5, md_unitcell_from_extent(11, 12, 13), arena);
    const float half[4] = { 0, 0.5f, 0.5f, 0 }, none[4] = {0};
    const md_system_state_t* const more[4]    = { NULL, &a, &b, NULL };
    const md_system_state_t* const missing[4] = { NULL, &a, NULL, NULL };
    const md_system_state_t* const failed[4]  = { NULL, &a, &empty, NULL };      // A frame that could not be read
    const md_system_state_t* const fine[4]    = { NULL, &a, &a, NULL };
    EXPECT_FALSE(md_system_state_interpolate(&out, more, half, NULL));
    EXPECT_FALSE(md_system_state_interpolate(&out, missing, half, NULL));
    EXPECT_FALSE(md_system_state_interpolate(&out, failed, half, NULL));
    EXPECT_FALSE(md_system_state_interpolate(&out, fine, none, NULL));
    EXPECT_EQ(0, memcmp(out.xyz, before.xyz, 20 * sizeof(md_float3_t)));
    EXPECT_TRUE(same_cell(&out.unitcell, &before.unitcell));
    // Those without a weight may be anything
    const md_system_state_t* const unused[4] = { &b, &a, &a, &empty };
    EXPECT_TRUE(md_system_state_interpolate(&out, unused, half, NULL));
    EXPECT_LT(farthest(&out, &a, &a.unitcell), 1.0e-5f);
    md_arena_allocator_destroy(arena);
}
