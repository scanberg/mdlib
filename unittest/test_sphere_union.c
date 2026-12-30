#include "utest.h"

#include <core/md_sphere_union.h>
#include <core/md_allocator.h>
#include <core/md_vec_math.h>

#include <math.h>
#include <stdlib.h>

static float random01(uint32_t* rng) {
    *rng = *rng * 1664525u + 1013904223u;
    return (float)(*rng >> 8) / (float)(1 << 24);
}

static md_float3_t random_direction(uint32_t* rng) {
    const float z = 2.0f * random01(rng) - 1.0f, a = 6.2831853f * random01(rng), r = sqrtf(MD_MAX(1.0f - z * z, 0.0f));
    return (md_float3_t){r * cosf(a), r * sinf(a), z};
}

// As dense as atoms are, some of them small and some large enough to have others inside
static void random_spheres(md_float4_t* out, int count, float side, uint32_t seed) {
    uint32_t rng = seed;
    for (int i = 0; i < count; ++i) {
        const float x = side * random01(&rng), y = side * random01(&rng), z = side * random01(&rng);
        const float u = random01(&rng);
        out[i] = md_float4_set(x, y, z, 0.6f + 1.4f * u * u);
    }
}

UTEST(sphere_union, two) {
    // They meet in the plane x = 1.25
    const md_float4_t s[2] = {{{{0, 0, 0, 2}}}, {{{2, 0, 0, 1.5f}}}};
    md_sphere_union_t u;
    md_sphere_union_init(&u, s, 2, md_get_heap_allocator());
    ASSERT_EQ(2u, u.count);
    ASSERT_EQ(2u, u.cap_count);
    const float x = (4.0f + 4.0f - 2.25f) / 4.0f;
    EXPECT_NEAR(1.0f, u.cap[0].x, 1e-6f);
    EXPECT_NEAR(x / 2.0f, u.cap[0].w, 1e-6f);
    EXPECT_NEAR(-1.0f, u.cap[1].x, 1e-6f);
    EXPECT_NEAR((2.0f - x) / 1.5f, u.cap[1].w, 1e-6f);
    EXPECT_TRUE(md_sphere_union_exposed(&u, 0, (md_float3_t){-1, 0, 0}));
    EXPECT_FALSE(md_sphere_union_exposed(&u, 0, (md_float3_t){1, 0, 0}));
    EXPECT_NEAR(-2.0f, u.bounds_min.x, 1e-6f);
    EXPECT_NEAR(3.5f, u.bounds_max.x, 1e-6f);
    EXPECT_NEAR(2.0f, u.bounds_max.y, 1e-6f);
    md_sphere_union_free(&u);
    EXPECT_EQ(0u, u.count);
}

UTEST(sphere_union, leaves_out_what_has_no_surface) {
    const md_float4_t s[8] = {
        {{{0, 0, 0, 0}}},               // No radius
        {{{0, 0, 0, 1}}},
        {{{0.2f, 0, 0, 0.5f}}},         // Inside of the last
        {{{0, 0, 0, 1}}},               // The same as that
        {{{5, 0, 0, 1}}},
        {{{5, 0, 0, -1}}},
        {{{NAN, 0, 0, 1}}},
        {{{7, 0, 0, 1}}},               // Touches the one before
    };
    md_sphere_union_t u;
    md_sphere_union_init(&u, s, 8, md_get_heap_allocator());
    ASSERT_EQ(3u, u.count);
    EXPECT_EQ(0u, u.cap_count);
    EXPECT_EQ(1u, u.index[0]);
    EXPECT_EQ(4u, u.index[1]);
    EXPECT_EQ(7u, u.index[2]);
    md_sphere_union_free(&u);

    md_sphere_union_init(&u, s, 1, md_get_heap_allocator());
    EXPECT_EQ(0u, u.count);
    md_sphere_union_free(&u);
    md_sphere_union_init(&u, NULL, 0, md_get_heap_allocator());
    EXPECT_EQ(0u, u.count);
    md_sphere_union_free(&u);
}

// Points of the spheres against all of the others
UTEST(sphere_union, exposed_is_outside_of_all_others) {
    enum { N = 600 };
    static md_float4_t s[N];
    random_spheres(s, N, 14.0f, 7);
    md_sphere_union_t u;
    md_sphere_union_init(&u, s, N, md_get_heap_allocator());
    EXPECT_LT(u.count, (uint32_t)N);

    uint32_t rng = 3;
    int exposed = 0, hidden = 0, wrong = 0;
    for (uint32_t i = 0; i < u.count; ++i) {
        EXPECT_EQ(s[u.index[i]].x, u.sphere[i].x);
        for (uint32_t k = u.cap_offset[i] + 1; k < u.cap_offset[i + 1]; ++k) EXPECT_LE(u.cap[k - 1].w, u.cap[k].w);
        for (int t = 0; t < 200; ++t) {
            const md_float3_t n = random_direction(&rng);
            const md_float4_t c = u.sphere[i];
            const double p[3] = {(double)c.x + (double)c.w * n.x, (double)c.y + (double)c.w * n.y, (double)c.z + (double)c.w * n.z};
            double out = 1.0e9;         // How far outside of the others
            for (uint32_t j = 0; j < N; ++j) {
                if (j == u.index[i]) continue;
                const double d[3] = {p[0] - s[j].x, p[1] - s[j].y, p[2] - s[j].z};
                out = MD_MIN(out, sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) - s[j].w);
            }
            if (fabs(out) < 1.0e-5) continue;
            const bool is = md_sphere_union_exposed(&u, i, n);
            wrong += is != (out > 0.0);
            if (is) exposed += 1; else hidden += 1;
        }
    }
    EXPECT_EQ(0, wrong);
    EXPECT_GT(exposed, 1000);
    EXPECT_GT(hidden, 1000);
    md_sphere_union_free(&u);
}

typedef struct { double t; int step; } hit_t;

static int hit_compare(const void* a, const void* b) {
    const double x = ((const hit_t*)a)->t, y = ((const hit_t*)b)->t;
    return (x > y) - (x < y);
}

// What drawing it as something that is seen through is built on: along a ray, the hits that are on the surface are where the ray enters
// the union and where it leaves it, in turn, and nothing else
UTEST(sphere_union, rays_enter_and_leave_in_turn) {
    enum { N = 300 };
    static md_float4_t s[N];
    random_spheres(s, N, 11.0f, 21);
    md_sphere_union_t u;
    md_sphere_union_init(&u, s, N, md_get_heap_allocator());
    uint32_t rng = 5;
    int wrong = 0, crossed = 0, several = 0;
    for (int r = 0; r < 3000; ++r) {
        const md_float3_t d = random_direction(&rng);
        const md_float3_t o = {11.0f * random01(&rng) - 40.0f * d.x, 11.0f * random01(&rng) - 40.0f * d.y, 11.0f * random01(&rng) - 40.0f * d.z};
        hit_t all[2 * N], shown[2 * N];
        int all_count = 0, shown_count = 0;
        bool close = false;
        for (uint32_t i = 0; i < u.count; ++i) {
            const md_float4_t c = u.sphere[i];
            const md_float3_t oc = {c.x - o.x, c.y - o.y, c.z - o.z};
            const float b = md_float3_dot(oc, d);
            const md_float3_t p = md_float3_sub(md_float3_mul1(d, b), oc);     // From the center to the nearest point of the ray
            const float h = c.w * c.w - md_float3_dot(p, p);
            if (h < 0.0f) continue;
            for (int side = 0; side < 2; ++side) {
                const float q = side ? sqrtf(h) : -sqrtf(h);
                const hit_t hit = {(double)b + (double)q, side ? -1 : 1};
                all[all_count++] = hit;
                const md_float3_t n = md_float3_mul1(md_float3_add(p, md_float3_mul1(d, q)), 1.0f / c.w);
                if (md_sphere_union_exposed(&u, i, n)) shown[shown_count++] = hit;
            }
        }
        // The union of the intervals
        qsort(all,   (size_t)all_count,   sizeof(hit_t), hit_compare);
        qsort(shown, (size_t)shown_count, sizeof(hit_t), hit_compare);
        for (int i = 1; i < all_count; ++i) close |= all[i].t - all[i - 1].t < 1.0e-4;
        if (close || all_count == 0) continue;      // Too near a seam to tell in floats
        int depth = 0, k = 0;
        for (int i = 0; i < all_count; ++i) {
            const int before = depth;
            depth += all[i].step;
            if (before == 0 || depth == 0) {
                wrong += k >= shown_count || shown[k].t != all[i].t || shown[k].step != all[i].step;
                k += 1;
            }
        }
        wrong += k != shown_count;
        crossed += 1;
        several += shown_count > 2;
    }
    EXPECT_EQ(0, wrong);
    EXPECT_GT(crossed, 1500);
    EXPECT_GT(several, 100);
    md_sphere_union_free(&u);
}
