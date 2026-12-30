#include "utest.h"

#include <md_gl_glyph.h>
#include <core/md_colormap.h>
#include <core/md_vec_math.h>

#include <math.h>
#include <stdlib.h>

static bool near3(md_float3_t a, md_float3_t b) { return md_float3_distance(a, b) < 1.0e-5f; }

UTEST(gl_glyph, cylinders) {
    const md_float3_t xyz[3] = {{1, 2, 3}, {0, 0, 0}, {0, 0, 0}};
    const md_float3_t dir[3] = {{0, 2, 0}, {0, 0, 0}, {3, 0, 0}};
    const float length[3] = {-0.5f, 0.0f, 2.0f};
    const float radius[3] = {1.0f, 0.5f, -1.0f};
    md_gl_glyph_desc_t desc = {.shape = MD_GL_GLYPH_CYLINDER, .count = 3, .xyz = xyz, .vector = dir, .length = length, .radius = radius};
    md_float3_t p[6];
    float r[6];
    md_gl_glyph_write(p, r, &desc);
    EXPECT_TRUE(near3(p[0], (md_float3_t){1, 2, 3}));
    EXPECT_TRUE(near3(p[1], (md_float3_t){1, 1.5f, 3}));     // Below 0: the other way
    EXPECT_GT(p[3].z, 0.0f);                                 // Of no height and no direction: a disc
    EXPECT_TRUE(near3(p[5], (md_float3_t){2, 0, 0}));
    EXPECT_EQ(1.0f, r[0]);
    EXPECT_EQ(1.0f, r[1]);
    EXPECT_EQ(0.0f, r[4]);
    // About its middle, and as long as its vector
    desc.length = NULL;
    desc.anchor = 0.5f;
    desc.length_scale = 2.0f;
    md_gl_glyph_write(p, r, &desc);
    EXPECT_TRUE(near3(p[4], (md_float3_t){-3, 0, 0}));
    EXPECT_TRUE(near3(p[5], (md_float3_t){3, 0, 0}));
}

UTEST(gl_glyph, arrows) {
    const md_float3_t xyz[3] = {{0, 0, 0}, {1, 1, 1}, {5, 5, 5}};
    const md_float3_t vec[3] = {{10, 0, 0}, {0, 0.1f, 0}, {0, 0, 0}};
    const md_gl_glyph_desc_t desc = {.shape = MD_GL_GLYPH_ARROW, .count = 3, .xyz = xyz, .vector = vec, .radius_all = 0.2f, .head_radius = 3.0f, .head_length = 4.0f};
    ASSERT_EQ(4u, md_gl_glyph_points(MD_GL_GLYPH_ARROW));
    md_float3_t p[12];
    float r[12];
    md_gl_glyph_write(p, r, &desc);
    EXPECT_TRUE(near3(p[0], (md_float3_t){0, 0, 0}));
    EXPECT_TRUE(near3(p[1], (md_float3_t){9.2f, 0, 0}));
    EXPECT_TRUE(near3(p[2], p[1]));
    EXPECT_TRUE(near3(p[3], (md_float3_t){10, 0, 0}));
    EXPECT_NEAR(0.2f, r[0], 1e-6f);
    EXPECT_NEAR(0.2f, r[1], 1e-6f);
    EXPECT_NEAR(0.6f, r[2], 1e-6f);
    EXPECT_EQ(0.0f, r[3]);
    // Too short for the shaft: all of it is head, and the shaft has no length, exactly
    EXPECT_EQ(0.0f, md_float3_distance(p[4], p[5]));
    EXPECT_TRUE(near3(p[7], (md_float3_t){1, 1.1f, 1}));
    // None
    EXPECT_EQ(0.0f, md_float3_distance(p[8], p[9]));
    EXPECT_EQ(0.0f, md_float3_distance(p[10], p[11]));
}

UTEST(gl_glyph, sizes) {
    float v[200], s[200];
    for (int i = 0; i < 200; ++i) v[i] = (i & 1) ? -(float)i : (float)i;
    md_gl_glyph_sizes(s, v, 200, MD_GL_GLYPH_SIZE_LENGTH, false, 2.0f);
    EXPECT_EQ(-6.0f, s[3]);
    md_gl_glyph_sizes(s, v, 200, MD_GL_GLYPH_SIZE_AREA, true, 1.0f);
    EXPECT_NEAR(3.0f, (float)MD_PI * s[3] * s[3], 1e-5f);
    md_gl_glyph_sizes(s, v, 200, MD_GL_GLYPH_SIZE_OTHER, false, 1.0f);
    EXPECT_NEAR(1.0f, s[198], 1e-6f);
    EXPECT_NEAR(-99.0f / 198.0f, s[99], 1e-6f);
    v[0] = NAN;
    md_gl_glyph_sizes(s, v, 200, MD_GL_GLYPH_SIZE_OTHER, true, 1.0f);
    EXPECT_EQ(0.0f, s[0]);
    EXPECT_NEAR(sqrtf(50.0f / v[198]), s[50], 1e-6f);
    const float none[2] = {0, 0};
    md_gl_glyph_sizes(s, none, 2, MD_GL_GLYPH_SIZE_OTHER, true, 1.0f);
    EXPECT_EQ(0.0f, s[0]);
}

static int cmp(const void* a, const void* b) {
    const float x = *(const float*)a, y = *(const float*)b;
    return (x > y) - (x < y);
}

UTEST(value_span, is_that_of_the_sorted) {
    float v[1000], w[1000];
    uint32_t rng = 1;
    for (int n = 1; n < 1000; n += 1 + n / 7) {
        for (int kind = 0; kind < 3; ++kind) {
            for (int i = 0; i < n; ++i) {
                rng = rng * 1664525u + 1013904223u;
                const float r = (float)(rng >> 8) / (float)(1 << 24) - 0.4f;
                w[i] = v[i] = kind == 0 ? r : kind == 1 ? floorf(4.0f * r) : (float)i;     // Any, many alike, in order
            }
            qsort(w, n, sizeof(float), cmp);
            const md_value_span_t span = md_value_span(v, n);
            ASSERT_EQ((size_t)n, span.count);
            ASSERT_EQ(w[0], span.min);
            ASSERT_EQ(w[n - 1], span.max);
            ASSERT_EQ(w[(size_t)(0.01 * (n - 1))], span.lo);
            ASSERT_EQ(w[(size_t)(0.99 * (n - 1))], span.hi);
            const size_t k = (size_t)(0.5 * n);
            ASSERT_EQ(w[k < (size_t)n ? k : (size_t)n - 1], md_value_quantile(v, n, 0.5f, false));
        }
    }
    const float some[4] = {NAN, 2.0f, -3.0f, NAN};
    const md_value_span_t span = md_value_span(some, 4);
    EXPECT_EQ((size_t)2, span.count);
    EXPECT_EQ(-3.0f, span.min);
    EXPECT_EQ(2.0f, span.max);
    EXPECT_EQ(3.0f, md_value_quantile(some, 4, 1.0f, true));
    EXPECT_EQ((size_t)0, md_value_span(some, 1).count);
}

// What has no value is not shown, and is no NAN to a GPU
UTEST(gl_glyph, without_value) {
    const md_float3_t xyz[2] = {{1, 2, 3}, {4, 5, 6}};
    const md_float3_t vec[2] = {{NAN, 0, 0}, {0, 2, 0}};
    const float length[2] = {1.0f, NAN};
    md_float3_t p[8];
    float r[8];
    for (int k = 0; k < 2; ++k) {
        const md_gl_glyph_t shape = k == 0 ? MD_GL_GLYPH_CYLINDER : MD_GL_GLYPH_ARROW;
        const uint32_t per = md_gl_glyph_points(shape);
        md_gl_glyph_write(p, r, &(md_gl_glyph_desc_t){.shape = shape, .count = 2, .xyz = xyz, .vector = vec, .length = length, .radius_all = 0.5f});
        for (uint32_t i = 0; i < 2 * per; ++i) {
            EXPECT_EQ(0.0f, r[i]);
            EXPECT_TRUE(near3(p[i], xyz[i / per]));
        }
    }
}
