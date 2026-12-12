#include "utest.h"

#include <md_point_cloud.h>

#include <core/md_allocator.h>
#include <core/md_common.h>

#include <math.h>
#include <string.h>

// Point clouds (md_point_cloud.h): the layout, codes, and volumes made from points, checked on clouds made here

UTEST(point_cloud, layout) {
    uint32_t b[4];
    const double cube[3] = {10, 10, 10}, flat[3] = {20, 30, 5};
    md_point_cloud_layout(b, 1, cube);
    EXPECT_EQ(32u, b[0] + b[1] + b[2] + b[3]);
    EXPECT_EQ(0u, b[3]);
    EXPECT_EQ(10u, b[0]);   // ties: the first shortest axis
    md_point_cloud_layout(b, 1, flat);
    EXPECT_EQ(11u, b[0]); EXPECT_EQ(11u, b[1]); EXPECT_EQ(10u, b[2]);
    md_point_cloud_layout(b, 4, flat);
    EXPECT_EQ(10u, b[0]); EXPECT_EQ(10u, b[2]); EXPECT_EQ(2u, b[3]);
    md_point_cloud_layout(b, 5, flat);
    EXPECT_EQ(9u, b[1]); EXPECT_EQ(5u, b[3]);
    md_point_cloud_layout(b, 33, flat);
    EXPECT_EQ(8u, b[0]); EXPECT_EQ(8u, b[3]);
    md_point_cloud_layout(b, 256, flat);
    EXPECT_EQ(8u, b[3]);
}

UTEST(point_cloud, codes) {
    md_point_cloud_box_t box = {.axes = {{10, 0, 0}, {0, 10, 0}, {0, 0, 10}}, .pad = {0.05, 0.05, 0.05}};
    const double len[3] = {10, 10, 10};
    md_point_cloud_layout(box.bits, 32, len);
    // Every position the box takes comes back within half a step, its group whole
    for (int i = 0; i < 1000; ++i) {
        const double u[3] = {-0.05 + 1.0999 * (i % 10) / 9.0, -0.05 + 1.0999 * ((i / 10) % 10) / 9.0, -0.05 + 1.0999 * (i / 100) / 9.0};
        ASSERT_TRUE(md_point_cloud_within(&box, u));
        const uint32_t g = (uint32_t)i % 32;
        double v[3];
        uint32_t gg;
        md_point_cloud_decode(&box, md_point_cloud_encode(&box, u, g), v, &gg);
        EXPECT_EQ(g, gg);
        for (int a = 0; a < 3; ++a) EXPECT_LE(fabs(u[a] - v[a]), 0.5 * 1.1 / 512.0 + 1e-12);
    }
    const double out[3] = {0.5, 1.06, 0.5};
    EXPECT_FALSE(md_point_cloud_within(&box, out));
    // Over a cell: wrapped
    md_point_cloud_box_t cell = {.axes = {{10, 0, 0}, {0, 10, 0}, {0, 0, 10}}, .periodic = true};
    md_point_cloud_layout(cell.bits, 1, len);
    const double w[3] = {1.25, -0.25, 0.5};
    double v[3];
    md_point_cloud_decode(&cell, md_point_cloud_encode(&cell, w, 0), v, NULL);
    EXPECT_NEAR(0.25, v[0], 1e-3);
    EXPECT_NEAR(0.75, v[1], 1e-3);
}

// A cloud of three frames in a box of 8 Å with a 16^3 grid: points of two groups, the box's half voxel of pad
typedef struct cloud_fixture_t {
    md_point_cloud_t pc;
    uint64_t offsets[4];
    uint32_t codes[64];
    uint32_t added[3];
    double   bulk[3];
    double   gw[2];
} cloud_fixture_t;

static void make_cloud(cloud_fixture_t* f, bool shuffled) {
    md_memset(f, 0, sizeof(*f));
    md_point_cloud_t* pc = &f->pc;
    for (int q = 0; q < 3; ++q) { pc->box.axes[q][q] = 8.0; pc->box.origin[q] = -4.0; pc->box.pad[q] = 0.5 / 16; pc->dims[q] = 16; }
    const double len[3] = {8, 8, 8};
    md_point_cloud_layout(pc->box.bits, 2, len);
    pc->num_groups = 2;
    f->gw[0] = 1.0; f->gw[1] = 16.0;
    pc->group_weights = f->gw;
    uint32_t n = 0;
    for (int fr = 0; fr < 3; ++fr) {
        f->offsets[fr] = n;
        for (int i = 0; i < 20; ++i) {
            const int j = shuffled ? 19 - i : i;
            const double u[3] = {0.2 + 0.03 * j + 0.01 * fr, 0.5 + 0.02 * ((j * 7) % 5), 0.3 + 0.01 * j};
            f->codes[n++] = md_point_cloud_encode(&pc->box, u, (uint32_t)(j % 2));
        }
        f->added[fr] = 1;
        f->bulk[fr] = 0.01 * (fr + 1);
    }
    f->offsets[3] = n;
    pc->num_frames = 3;
    pc->offsets = f->offsets;
    pc->codes = f->codes;
    pc->added = f->added;
    pc->bulk = f->bulk;
}

UTEST(point_cloud, volume) {
    cloud_fixture_t f, g;
    make_cloud(&f, false);
    make_cloud(&g, true);
    const size_t nv = 16 * 16 * 16;
    md_allocator_i* heap = md_get_heap_allocator();
    float* a = md_alloc(heap, nv * sizeof(float));
    float* b = md_alloc(heap, nv * sizeof(float));
    md_point_cloud_grid_t grid;
    // Its size, without a place to write
    EXPECT_EQ(nv, md_point_cloud_volume(NULL, 0, NULL, &f.pc, NULL));
    ASSERT_EQ(nv, md_point_cloud_volume(a, nv, &grid, &f.pc, NULL));
    EXPECT_EQ(3u, (unsigned)grid.added);
    EXPECT_NEAR(0.02, grid.bulk, 1e-12);
    EXPECT_EQ(-4.0, grid.origin[0]);
    EXPECT_EQ(0.5, grid.basis[1][1]);
    // Every point inside: the volume holds them all, ten of weight 1 and ten of 16 a frame, per frame
    double sum = 0;
    for (size_t i = 0; i < nv; ++i) sum += a[i];
    EXPECT_NEAR(10.0 + 160.0, sum * 0.125, 1e-4);
    // The order of a frame's points does not matter: the same bits
    ASSERT_EQ(nv, md_point_cloud_volume(b, nv, NULL, &g.pc, NULL));
    EXPECT_EQ(0, memcmp(a, b, nv * sizeof(float)));

    // Chosen frames: the first alone holds the same over one frame
    const uint8_t first[3] = {1, 0, 0};
    ASSERT_EQ(nv, md_point_cloud_volume(b, nv, &grid, &f.pc, &(md_point_cloud_volume_desc_t){.frames = first}));
    EXPECT_EQ(1u, (unsigned)grid.added);
    EXPECT_NEAR(0.01, grid.bulk, 1e-12);
    sum = 0;
    for (size_t i = 0; i < nv; ++i) sum += b[i];
    EXPECT_NEAR(170.0, sum * 0.125, 1e-4);
    EXPECT_NE(0, memcmp(a, b, nv * sizeof(float)));

    // Weighed otherwise: the second group left out
    const double only_first[2] = {1.0, 0.0};
    ASSERT_EQ(nv, md_point_cloud_volume(b, nv, NULL, &f.pc, &(md_point_cloud_volume_desc_t){.group_weights = only_first}));
    sum = 0;
    for (size_t i = 0; i < nv; ++i) sum += b[i];
    EXPECT_NEAR(10.0, sum * 0.125, 1e-4);

    // Smoothed: what is inside stays inside, far from the edges; each group its own sigma, alike, is one sigma
    ASSERT_EQ(nv, md_point_cloud_volume(a, nv, NULL, &f.pc, &(md_point_cloud_volume_desc_t){.sigma_given = true, .sigma = 0.5}));
    sum = 0;
    for (size_t i = 0; i < nv; ++i) sum += a[i];
    EXPECT_NEAR(170.0, sum * 0.125, 1e-2);
    const double same[2] = {0.5, 0.5};
    ASSERT_EQ(nv, md_point_cloud_volume(b, nv, NULL, &f.pc, &(md_point_cloud_volume_desc_t){.group_sigmas = same}));
    EXPECT_EQ(0, memcmp(a, b, nv * sizeof(float)));
    // Groups of sigmas of their own: smoothed apart and added, each still whole
    const double own[2] = {0.25, 0.5};
    ASSERT_EQ(nv, md_point_cloud_volume(b, nv, NULL, &f.pc, &(md_point_cloud_volume_desc_t){.group_sigmas = own}));
    sum = 0;
    for (size_t i = 0; i < nv; ++i) sum += b[i];
    EXPECT_NEAR(170.0, sum * 0.125, 1e-2);
    EXPECT_NE(0, memcmp(a, b, nv * sizeof(float)));

    // On a grid of other dims: still every point
    const size_t nv8 = 8 * 8 * 8;
    ASSERT_EQ(nv8, md_point_cloud_volume(b, nv, &grid, &f.pc, &(md_point_cloud_volume_desc_t){.dims = {8, 8, 8}}));
    EXPECT_EQ(1.0, grid.basis[0][0]);
    sum = 0;
    for (size_t i = 0; i < nv8; ++i) sum += b[i];
    EXPECT_NEAR(170.0, sum, 1e-4);

    md_free(heap, a, nv * sizeof(float));
    md_free(heap, b, nv * sizeof(float));
}
