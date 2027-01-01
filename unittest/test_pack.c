#include "utest.h"

#include <core/md_pack.h>
#include <core/md_common.h>

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

static double random11(uint32_t* rng) {
    *rng = *rng * 1664525u + 1013904223u;
    return (double)(*rng >> 8) / (double)(1 << 23) - 1.0;
}

// Blocks of every width, as coefficients are: of some a few large numbers, of others none
UTEST(pack, there_and_back) {
    enum { N = 5003 };
    double* v = malloc(sizeof(double) * N);
    double* w = malloc(sizeof(double) * N);
    for (int c = 0; c < 4; ++c) {
        const size_t block = (size_t[]){ 16, 256, 1, N + 7 }[c];
        const double step = c == 2 ? 1.0e-5 : ldexp(1.0, -16);
        uint32_t rng = 7;
        for (int i = 0; i < N; ++i) v[i] = random11(&rng) * ldexp(1.0, (int)(i / 16 * 2654435761u >> 27) - 20);
        for (int i = 320; i < 1100; ++i) v[i] = 0.3 * step * random11(&rng);       // less than half a step: nothing
        const size_t size = md_pack_size(v, N, block, step);
        ASSERT_GT(size, 0u);
        uint32_t* p = malloc(sizeof(uint32_t) * (size + 1));
        p[size] = 0xCAFEF00Du;
        md_pack(p, v, N, block, step);
        EXPECT_EQ(p[size], 0xCAFEF00Du);
        ASSERT_TRUE(md_unpack(w, N, block, step, p, size));
        double worst = 0.0;
        for (int i = 0; i < N; ++i) worst = MD_MAX(worst, fabs(v[i] - w[i]));
        EXPECT_LE(worst, 0.5 * step * (1.0 + 1.0e-6));
        EXPECT_GT(worst, 0.4 * step);
        for (int i = 320; i < 1100; ++i) EXPECT_EQ(w[i], 0.0);
        // what came back stays as it is
        EXPECT_EQ(md_pack_size(w, N, block, step), size);
        uint32_t* q = malloc(sizeof(uint32_t) * size);
        md_pack(q, w, N, block, step);
        EXPECT_EQ(0, memcmp(p, q, sizeof(uint32_t) * size));
        EXPECT_FALSE(md_unpack(w, N, block, step, p, size - 1));
        EXPECT_FALSE(md_unpack(w, N, block, step, p, size + 1));
        EXPECT_FALSE(md_unpack(w, N, block, step, p, 0));
        free(p);
        free(q);
    }
    free(v);
    free(w);
}

// The words themselves, as others read them
UTEST(pack, words) {
    const double v[5] = { 1.0, -2.0, 0.0, 0.0, 3.25 };
    uint32_t p[3];
    ASSERT_EQ(md_pack_size(v, 5, 2, 0.5), 2u);
    md_pack(p, v, 5, 2, 0.5);
    EXPECT_EQ(p[0], 4u | 0u << 8 | 4u << 16);                   // 2 and -4 in four bits, nothing, and 6
    EXPECT_EQ(p[1], 2u | 12u << 4 | 6u << 8);
    double w[5];
    ASSERT_TRUE(md_unpack(w, 5, 2, 0.5, p, 2));
    for (int i = 0; i < 4; ++i) EXPECT_EQ(w[i], v[i]);
    EXPECT_EQ(w[4], 3.0);                                       // to the even one of two that are as near
}

UTEST(pack, what_it_refuses) {
    const double v[3] = { 1.0, 1073741822.0, -1073741822.0 };
    uint32_t p[4];
    double w[3];
    ASSERT_EQ(md_pack_size(v, 3, 16, 1.0), 4u);                 // 31 bits for each
    md_pack(p, v, 3, 16, 1.0);
    ASSERT_TRUE(md_unpack(w, 3, 16, 1.0, p, 4));
    EXPECT_EQ(0, memcmp(v, w, sizeof(v)));
    EXPECT_EQ(md_pack_size(v, 3, 16, 0.5), 0u);
    EXPECT_EQ(md_pack_size(v, 3, 0, 1.0), 0u);
    EXPECT_EQ(md_pack_size(v, 3, 16, 0.0), 0u);
    EXPECT_EQ(md_pack_size(v, 0, 16, 1.0), 0u);
    EXPECT_EQ(md_pack_size(&(double){ NAN }, 1, 16, 1.0), 0u);
    EXPECT_EQ(md_pack_size(&(double){ -INFINITY }, 1, 16, 1.0), 0u);
    p[0] = 32;                                                  // of more bits than there are
    EXPECT_FALSE(md_unpack(w, 3, 16, 1.0, p, 4));
}
