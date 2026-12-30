#include "utest.h"

#include <core/md_point_field.h>
#include <core/md_allocator.h>
#include <core/md_vec_math.h>

#include <math.h>

// Evenly over a sphere
static void sphere_points(md_float3_t* out, int count, md_float3_t center, float radius) {
    for (int i = 0; i < count; ++i) {
        const float z = 1.0f - (2.0f * (float)i + 1.0f) / (float)count, a = 2.3999632f * (float)i, r = sqrtf(1.0f - z * z);
        out[i] = (md_float3_t){center.x + radius * r * cosf(a), center.y + radius * r * sinf(a), center.z + radius * z};
    }
}

UTEST(point_field, is_the_mean_of_the_points_by_their_gaussians) {
    enum { N = 500 };
    static md_float3_t xyz[N];
    static float value[N], area[N], exponent[N];
    sphere_points(xyz, N, (md_float3_t){3, -2, 1}, 4.0f);
    for (int i = 0; i < N; ++i) {
        value[i]    = sinf(1.3f * xyz[i].x) + 0.2f * xyz[i].z;
        area[i]     = 0.2f + 0.3f * (float)(i % 7) / 6.0f;
        exponent[i] = 1.5f + 2.0f * (float)(i % 5) / 4.0f;
    }
    md_point_field_t f;
    md_point_field_init(&f, &(md_point_field_desc_t){.xyz = xyz, .value = value, .area = area, .exponent = exponent, .count = N}, md_get_heap_allocator());
    ASSERT_EQ((uint32_t)N, f.count);

    static md_float3_t at[200];
    sphere_points(at, 200, (md_float3_t){3, -2, 1}, 4.05f);
    double worst = 0.0, worst_gradient = 0.0;
    for (int k = 0; k < 200; ++k) {
        double sum = 0.0, sum_value = 0.0;
        for (int i = 0; i < N; ++i) {
            const double g = area[i] * exp(-(double)exponent[i] * md_float3_distance_squared(at[k], xyz[i]));
            sum += g;
            sum_value += g * value[i];
        }
        float v;
        md_float3_t grad;
        ASSERT_TRUE(md_point_field_eval(&v, &grad, &f, at[k]));
        worst = MD_MAX(worst, fabs(v - sum_value / sum));
        for (int c = 0; c < 3; ++c) {
            const float h = 0.01f;
            md_float3_t a = at[k], b = at[k];
            a.elem[c] -= h;
            b.elem[c] += h;
            float va, vb;
            md_point_field_eval(&va, NULL, &f, a);
            md_point_field_eval(&vb, NULL, &f, b);
            worst_gradient = MD_MAX(worst_gradient, fabs((vb - va) / (2.0f * h) - grad.elem[c]));
        }
    }
    EXPECT_LT(worst, 2.0e-3);
    EXPECT_LT(worst_gradient, 1.0e-2);

    float v = 1.0f;
    EXPECT_FALSE(md_point_field_eval(&v, NULL, &f, (md_float3_t){100, 0, 0}));
    EXPECT_EQ(0.0f, v);
    md_point_field_free(&f);
}

UTEST(point_field, points_without_area_or_value_take_no_part) {
    const md_float3_t xyz[5] = {{{{0, 0, 0}}}, {{{1, 0, 0}}}, {{{0, 1, 0}}}, {{{1, 1, 0}}}, {{{0, 0, NAN}}}};
    const float value[5] = {1.0f, 50.0f, NAN, 3.0f, 1.0f};
    const float area[5]  = {1.0f, 0.0f, 1.0f, 1.0f, 1.0f};
    md_point_field_t f;
    md_point_field_init(&f, &(md_point_field_desc_t){.xyz = xyz, .value = value, .area = area, .count = 5}, md_get_heap_allocator());
    EXPECT_EQ(2u, f.count);
    EXPECT_EQ(1.0f, f.span.min);
    EXPECT_EQ(3.0f, f.span.max);
    EXPECT_NEAR(1.0f, f.spacing, 1e-6f);
    float v;
    EXPECT_TRUE(md_point_field_eval(&v, NULL, &f, (md_float3_t){0.5f, 0.5f, 0}));
    EXPECT_NEAR(2.0f, v, 1e-5f);
    md_point_field_free(&f);

    md_point_field_init(&f, &(md_point_field_desc_t){.xyz = xyz, .value = value + 2, .count = 1}, md_get_heap_allocator());
    EXPECT_EQ(0u, f.count);
    EXPECT_FALSE(md_point_field_eval(&v, NULL, &f, xyz[0]));
    md_point_field_free(&f);
}

// On a sphere the lowest pattern, a value that goes as z, decays by exp(-2 t / R^2), t half the width squared
UTEST(point_field, smoothing_is_the_heat_equation_on_the_surface) {
    enum { N = 3000 };
    static md_float3_t xyz[2 * N];
    static float value[2 * N];
    const float R = 5.0f, width = 3.0f;
    sphere_points(xyz,     N, (md_float3_t){0, 0, 0},  R);
    sphere_points(xyz + N, N, (md_float3_t){14, 0, 0}, R);
    for (int i = 0; i < N; ++i) {
        value[i]     = 2.0f + xyz[i].z;
        value[N + i] = -1.0f;
    }
    static float area[2 * N];
    for (int i = 0; i < 2 * N; ++i) area[i] = 4.0f * 3.14159265f * R * R / (float)N;
    md_point_field_t f;
    md_point_field_init(&f, &(md_point_field_desc_t){.xyz = xyz, .value = value, .area = area, .count = 2 * N, .smoothing = width}, md_get_heap_allocator());
    const double decay = exp(-(double)(width * width) / (double)(R * R));
    double worst = 0.0, sum = 0.0, other = 0.0;
    for (uint32_t i = 0; i < f.count; ++i) {
        const md_float4_t p = f.point[2 * i];
        if (p.x < 7.0f) {
            worst = MD_MAX(worst, fabs(p.w - (2.0 + decay * p.z)));
            sum += p.w;
        } else {
            other = MD_MAX(other, fabs(p.w + 1.0));     // Across the gap
        }
    }
    EXPECT_LT(worst, 0.05 * R);
    EXPECT_NEAR(2.0, sum / N, 1.0e-4);
    EXPECT_LT(other, 1.0e-6);
    md_point_field_free(&f);
}

// Without areas they are alike, each of the square of how far apart they are: values spread as fast as with those given
UTEST(point_field, smoothing_without_areas) {
    enum { N = 40 };
    static md_float3_t xyz[N * N];
    static float value[N * N], area[N * N];
    const float spacing = 0.5f;
    for (int y = 0; y < N; ++y) {
        for (int x = 0; x < N; ++x) {
            const int i = y * N + x;
            xyz[i]   = (md_float3_t){spacing * (float)x, spacing * (float)y, 0};
            value[i] = x < N / 2 ? 0.0f : 1.0f;
            area[i]  = spacing * spacing;
        }
    }
    md_point_field_t with, without;
    md_point_field_desc_t desc = {.xyz = xyz, .value = value, .area = area, .count = N * N, .smoothing = 1.0f};
    md_point_field_init(&with, &desc, md_get_heap_allocator());
    desc.area = NULL;
    md_point_field_init(&without, &desc, md_get_heap_allocator());
    ASSERT_EQ(with.count, without.count);
    EXPECT_NEAR(with.spacing, without.spacing, 1.0e-5f);
    double worst = 0.0;
    for (uint32_t i = 0; i < with.count; ++i) worst = MD_MAX(worst, fabs((double)with.point[2 * i].w - (double)without.point[2 * i].w));
    EXPECT_LT(worst, 1.0e-5);
    md_point_field_free(&with);
    md_point_field_free(&without);
}
