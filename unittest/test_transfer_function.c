#include "utest.h"

#include <core/md_transfer_function.h>
#include <md_gl_volume.h>
#include <core/md_vec_math.h>

#include <math.h>

typedef md_transfer_function_t tf_t;

UTEST(transfer_function, curve_is_straight_between_its_points_and_level_beyond) {
    tf_t tf = md_transfer_function_default();
    tf.num_points = 0;
    md_transfer_function_insert(&tf, 0.6f, 1.0f);
    md_transfer_function_insert(&tf, 0.2f, 0.0f);
    EXPECT_EQ(0.0f, md_transfer_function_curve(&tf, 0.0f));
    EXPECT_EQ(0.0f, md_transfer_function_curve(&tf, 0.2f));
    EXPECT_NEAR(0.5f, md_transfer_function_curve(&tf, 0.4f), 1e-6f);
    EXPECT_EQ(1.0f, md_transfer_function_curve(&tf, 0.6f));
    EXPECT_EQ(1.0f, md_transfer_function_curve(&tf, 1.0f));
}

UTEST(transfer_function, writes_the_map_and_the_curve_times_the_opacity) {
    tf_t tf = md_transfer_function_default();
    tf.opacity = 0.2f;
    float rgba[5][4];
    md_transfer_function_write(&rgba[0][0], 5, &tf);
    for (int i = 0; i < 5; ++i) {
        const uint32_t c = md_colormap_sample(tf.colormap, (float)i / 4.0f);
        for (int k = 0; k < 3; ++k) EXPECT_NEAR((float)((c >> (8 * k)) & 0xFF) / 255.0f, rgba[i][k], 1e-6f);
        EXPECT_NEAR(0.2f * (float)i / 4.0f, rgba[i][3], 1e-6f);
    }
    // The alpha alone leaves the rest
    rgba[2][0] = 7.0f;
    tf.opacity = 1.0f;
    md_transfer_function_write_alpha(&rgba[0][3], 5, 4, &tf);
    EXPECT_EQ(7.0f, rgba[2][0]);
    EXPECT_NEAR(0.5f, rgba[2][3], 1e-6f);
}

UTEST(transfer_function, points_stay_in_order_and_in_range) {
    tf_t tf = md_transfer_function_default();
    EXPECT_EQ(1, md_transfer_function_insert(&tf, 0.5f, 2.0f));
    EXPECT_EQ(3, tf.num_points);
    EXPECT_EQ(1.0f, tf.points[1].alpha);
    md_transfer_function_move(&tf, 1, 1.5f, 0.3f);
    EXPECT_EQ(tf.points[2].t, tf.points[1].t);
    EXPECT_EQ(0.3f, tf.points[1].alpha);
    EXPECT_TRUE(md_transfer_function_remove(&tf, 0));
    EXPECT_TRUE(md_transfer_function_remove(&tf, 0));
    EXPECT_FALSE(md_transfer_function_remove(&tf, 0));
    EXPECT_EQ(1, tf.num_points);
    for (int k = 0; k < MD_TRANSFER_FUNCTION_MAX_POINTS + 2; ++k) md_transfer_function_insert(&tf, 0.01f * (float)k, 0.5f);
    EXPECT_EQ(MD_TRANSFER_FUNCTION_MAX_POINTS, tf.num_points);
    EXPECT_EQ(-1, md_transfer_function_insert(&tf, 0.5f, 0.5f));
    for (int k = 1; k < tf.num_points; ++k) EXPECT_LE(tf.points[k - 1].t, tf.points[k].t);
}

UTEST(transfer_function, range) {
    tf_t tf = md_transfer_function_default();
    md_transfer_function_set_range(&tf, -0.1f, 0.3f);
    EXPECT_NEAR(0.25f, md_transfer_function_param(&tf, 0.0f), 1e-6f);
    EXPECT_EQ(0.0f, md_transfer_function_param(&tf, -1.0f));
    EXPECT_NEAR(0.3f, md_transfer_function_value(&tf, 1.0f), 1e-6f);
    tf.symmetric = true;
    md_transfer_function_set_range(&tf, -0.1f, 0.3f);
    EXPECT_EQ(-0.3f, tf.range_beg);
    EXPECT_EQ(0.3f, tf.range_end);
    md_transfer_function_set_range(&tf, 0.0f, 0.0f);
    EXPECT_EQ(0.5f, md_transfer_function_param(&tf, 3.0f));
}

UTEST(transfer_function, ramps_and_hash) {
    tf_t tf = md_transfer_function_default();
    md_transfer_function_ramp_magnitude(&tf, 0.2f);
    EXPECT_EQ(1.0f, md_transfer_function_curve(&tf, 0.0f));
    EXPECT_EQ(0.0f, md_transfer_function_curve(&tf, 0.5f));
    EXPECT_NEAR(0.5f, md_transfer_function_curve(&tf, 0.8f), 1e-6f);
    const uint64_t h = md_transfer_function_hash(&tf);
    md_transfer_function_ramp(&tf, 0.5f);
    EXPECT_NE(h, md_transfer_function_hash(&tf));
    EXPECT_NEAR(0.5f, md_transfer_function_curve(&tf, 0.75f), 1e-6f);
}

// The color volume against the plain sum over all of the points, in a volume that is turned and has sides which are not of whole blocks
UTEST(color_volume, is_the_mean_of_the_points_by_their_gaussians) {
    enum { N = 40, DX = 19, DY = 9, DZ = 12 };
    md_float4_t xyzs[N];
    uint32_t    colors[N];
    uint32_t    rng = 1;
    for (int i = 0; i < N; ++i) {
        float r[4];
        for (int k = 0; k < 4; ++k) {
            rng = rng * 1664525u + 1013904223u;
            r[k] = (float)(rng >> 8) / (float)(1 << 24);
        }
        xyzs[i]   = md_float4_set(12.0f * r[0] - 1.0f, 8.0f * r[1], 9.0f * r[2] - 3.0f, 0.5f + 1.5f * r[3]);
        colors[i] = rng;
    }
    const float c = cosf(0.4f), s = sinf(0.4f);
    const md_float4x4_t M = {{{{0.6f * c, 0.6f * s, 0, 0}, {-0.7f * s, 0.7f * c, 0, 0}, {0, 0, 0.5f, 0}, {1.0f, -2.0f, -1.0f, 1}}}};
    const int dim[3] = {DX, DY, DZ};
    static uint32_t out[DX * DY * DZ];
    md_gl_color_volume_write(out, dim, &M, &(md_gl_volume_points_t){.xyzs = xyzs, .colors = colors, .count = N});

    int worst = 0;
    for (int z = 0; z < DZ; ++z) for (int y = 0; y < DY; ++y) for (int x = 0; x < DX; ++x) {
        double sum = 0, acc[4] = {0};
        for (int i = 0; i < N; ++i) {
            double d2 = 0;
            for (int k = 0; k < 3; ++k) {
                const double p = (double)M.elem[0][k] * x + (double)M.elem[1][k] * y + (double)M.elem[2][k] * z + (double)M.elem[3][k] - (double)xyzs[i].elem[k];
                d2 += p * p;
            }
            const double w = exp(-4.0 * d2 / (2.0 * (double)xyzs[i].w * (double)xyzs[i].w));
            sum += w;
            for (int k = 0; k < 4; ++k) acc[k] += w * (double)((colors[i] >> (8 * k)) & 0xFF);
        }
        for (int k = 0; k < 4; ++k) {
            const int d = abs((int)((out[(z * DY + y) * DX + x] >> (8 * k)) & 0xFF) - (int)(acc[k] / sum + 0.5));
            if (d > worst) worst = d;
        }
    }
    EXPECT_LE(worst, 1);
}
