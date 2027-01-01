#include "utest.h"

#include <core/md_common.h>
#include <core/md_fft.h>

#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

static float rnd(uint32_t* s) { *s = *s * 1664525u + 1013904223u; return (float)(*s >> 8) / 16777216.0f - 0.5f; }

static bool supported(int n) {
    while (n % 2 == 0) n /= 2;
    while (n % 3 == 0) n /= 3;
    while (n % 5 == 0) n /= 5;
    return n == 1;
}

// As the sums are written, in double precision: first along x, then along y. (nx/2 + 1) * ny complex values
static void dft_2d(double* out, const float* in, int nx, int ny) {
    const int nkx = nx / 2 + 1;
    double* row = (double*)malloc(sizeof(double) * 2 * nkx * ny);
    for (int y = 0; y < ny; ++y) {
        for (int kx = 0; kx < nkx; ++kx) {
            double re = 0, im = 0;
            for (int x = 0; x < nx; ++x) {
                const double a = -MD_TWO_PI * (double)(((int64_t)kx * x) % nx) / nx;
                re += in[y * nx + x] * cos(a);
                im += in[y * nx + x] * sin(a);
            }
            row[2 * (y * nkx + kx) + 0] = re;
            row[2 * (y * nkx + kx) + 1] = im;
        }
    }
    for (int ky = 0; ky < ny; ++ky) {
        for (int kx = 0; kx < nkx; ++kx) {
            double re = 0, im = 0;
            for (int y = 0; y < ny; ++y) {
                const double a = -MD_TWO_PI * (double)(((int64_t)ky * y) % ny) / ny, c = cos(a), s = sin(a);
                const double r = row[2 * (y * nkx + kx) + 0], i = row[2 * (y * nkx + kx) + 1];
                re += r * c - i * s;
                im += r * s + i * c;
            }
            out[2 * (ky * nkx + kx) + 0] = re;
            out[2 * (ky * nkx + kx) + 1] = im;
        }
    }
    free(row);
}

// The largest difference from the sums, in terms of the root of the mean square of their values. Negative if it could not be made
static double error_of(int nx, int ny, uint32_t* seed) {
    md_fft_2d_t* fft = md_fft_2d_create(nx, ny);
    if (!fft) return -1;
    const size_t num = (size_t)(nx / 2 + 1) * ny * 2;
    float*  in      = (float*) md_fft_alloc(sizeof(float)  * nx * ny);
    float*  out     = (float*) md_fft_alloc(sizeof(float)  * num);
    double* ref     = (double*)md_fft_alloc(sizeof(double) * num);
    float*  scratch = (float*) md_fft_alloc(sizeof(float)  * md_fft_2d_scratch_size(fft));
    for (int i = 0; i < nx * ny; ++i) in[i] = rnd(seed);
    dft_2d(ref, in, nx, ny);
    md_fft_2d_r2c(fft, in, out, 0, scratch);
    double most = 0, sum = 0;
    for (size_t i = 0; i < num; ++i) {
        most = MD_MAX(most, fabs(out[i] - ref[i]));
        sum += ref[i] * ref[i];
    }
    md_fft_free(in);
    md_fft_free(out);
    md_fft_free(ref);
    md_fft_free(scratch);
    md_fft_2d_destroy(fft);
    return most / sqrt(sum / (double)(num / 2));
}

UTEST(fft, valid_size) {
    for (int n = -1; n < 3000; ++n) {
        int any = MD_MAX(n, 1), even = MD_MAX(n, 2);
        while (!supported(any)) ++any;
        while (!supported(even) || even % 2) ++even;
        EXPECT_EQ(any,  md_fft_valid_size(n, false));
        EXPECT_EQ(even, md_fft_valid_size(n, true));
    }
    const int last = md_fft_valid_size(2000000000, false);
    EXPECT_GE(last, 2000000000);
    EXPECT_TRUE(supported(last));
    EXPECT_EQ(0, md_fft_valid_size(INT_MAX, false));
    EXPECT_EQ(0, md_fft_valid_size(INT_MAX, true));
}

UTEST(fft, unsupported_length) {
    EXPECT_TRUE(md_fft_2d_create(7, 8) == NULL);
    EXPECT_TRUE(md_fft_2d_create(8, 22) == NULL);
    EXPECT_TRUE(md_fft_2d_create(0, 8) == NULL);
    EXPECT_TRUE(md_fft_2d_create(8, -4) == NULL);
    md_fft_2d_destroy(NULL);
    md_fft_free(NULL);
}

// Every length up to 32 with every other: what is not a multiple of the width of a vector, odd ones and 1 among them
UTEST(fft, small_ones_are_the_sums) {
    uint32_t seed = 1;
    for (int ny = 1; ny <= 32; ++ny) {
        for (int nx = 1; nx <= 32; ++nx) {
            if (!supported(nx) || !supported(ny)) continue;
            const double err = error_of(nx, ny, &seed);
            EXPECT_GE(err, 0.0);
            EXPECT_LT(err, 1.0e-6);
        }
    }
}

// Every factor in every place, and several times
UTEST(fft, larger_ones_are_the_sums) {
    static const int size[][2] = {{128, 96}, {125, 81}, {243, 20}, {20, 243}, {256, 10}, {6, 512}, {150, 135}, {180, 100}, {1024, 3}, {1, 625}, {640, 1}, {2, 729}};
    uint32_t seed = 2;
    for (size_t i = 0; i < MD_COUNTOF(size); ++i) {
        const double err = error_of(size[i][0], size[i][1], &seed);
        EXPECT_GE(err, 0.0);
        EXPECT_LT(err, 1.5e-6);
    }
}

// Only the first columns: they are those of the whole, and nothing else is written. Nor is it to the input, or past the scratch
UTEST(fft, first_columns) {
    enum { NX = 54, NY = 45, NKX = NX / 2 + 1, NUM = NKX * NY * 2, GUARD = 16 };
    md_fft_2d_t* fft = md_fft_2d_create(NX, NY);
    ASSERT_TRUE(fft != NULL);
    const size_t num_scratch = md_fft_2d_scratch_size(fft);
    float* in      = (float*)md_fft_alloc(sizeof(float) * NX * NY);
    float* copy    = (float*)md_fft_alloc(sizeof(float) * NX * NY);
    float* whole   = (float*)md_fft_alloc(sizeof(float) * NUM);
    float* out     = (float*)md_fft_alloc(sizeof(float) * (NUM + GUARD));
    float* scratch = (float*)md_fft_alloc(sizeof(float) * (num_scratch + GUARD));
    uint32_t seed = 3;
    for (int i = 0; i < NX * NY; ++i) in[i] = rnd(&seed);
    memcpy(copy, in, sizeof(float) * NX * NY);
    md_fft_2d_r2c(fft, in, whole, 0, scratch);

    for (int count = 1; count <= NKX; ++count) {
        for (int i = 0; i < NUM + GUARD; ++i) out[i] = 1234.5f;
        for (int i = 0; i < GUARD; ++i) scratch[num_scratch + i] = 1234.5f;
        md_fft_2d_r2c(fft, in, out, count, scratch);
        size_t differ = 0, touched = 0;
        for (int ky = 0; ky < NY; ++ky) {
            for (int kx = 0; kx < NKX; ++kx) {
                const int i = 2 * (ky * NKX + kx);
                if (kx < count) differ  += out[i] != whole[i] || out[i + 1] != whole[i + 1];
                else            touched += out[i] != 1234.5f  || out[i + 1] != 1234.5f;
            }
        }
        for (int i = 0; i < GUARD; ++i) touched += out[NUM + i] != 1234.5f || scratch[num_scratch + i] != 1234.5f;
        EXPECT_EQ(0u, differ);
        EXPECT_EQ(0u, touched);
    }
    EXPECT_EQ(0, memcmp(copy, in, sizeof(float) * NX * NY));
    md_fft_free(in);
    md_fft_free(copy);
    md_fft_free(whole);
    md_fft_free(out);
    md_fft_free(scratch);
    md_fft_2d_destroy(fft);
}

UTEST(fft, any_alignment) {
    enum { NX = 40, NY = 36, NUM = (NX / 2 + 1) * NY * 2 };
    md_fft_2d_t* fft = md_fft_2d_create(NX, NY);
    ASSERT_TRUE(fft != NULL);
    const size_t num_scratch = md_fft_2d_scratch_size(fft);
    float* in      = (float*)md_fft_alloc(sizeof(float) * (NX * NY + 1));
    float* out     = (float*)md_fft_alloc(sizeof(float) * NUM);
    float* other   = (float*)md_fft_alloc(sizeof(float) * (NUM + 1));
    float* scratch = (float*)md_fft_alloc(sizeof(float) * (num_scratch + 1));
    EXPECT_EQ(0u, (uintptr_t)in % 64);
    EXPECT_EQ(0u, (uintptr_t)scratch % 64);
    uint32_t seed = 4;
    for (int i = 0; i < NX * NY; ++i) in[i] = rnd(&seed);
    md_fft_2d_r2c(fft, in, out, 0, scratch);
    memmove(in + 1, in, sizeof(float) * NX * NY);
    md_fft_2d_r2c(fft, in + 1, other + 1, 0, scratch + 1);
    EXPECT_EQ(0, memcmp(out, other + 1, sizeof(float) * NUM));
    md_fft_free(in);
    md_fft_free(out);
    md_fft_free(other);
    md_fft_free(scratch);
    md_fft_2d_destroy(fft);
}

// Of the size that they are used in: waves of known frequencies, each of which is in its place alone
UTEST(fft, waves) {
    enum { NX = 2048, NY = 1080, NKX = NX / 2 + 1 };
    static const int wave[][2] = {{0, 0}, {3, 5}, {1000, 539}, {77, -400}, {512, 0}, {0, 17}};    // Of x and y
    md_fft_2d_t* fft = md_fft_2d_create(NX, NY);
    ASSERT_TRUE(fft != NULL);
    float* in      = (float*)md_fft_alloc(sizeof(float) * NX * NY);
    float* out     = (float*)md_fft_alloc(sizeof(float) * NKX * NY * 2);
    float* scratch = (float*)md_fft_alloc(sizeof(float) * md_fft_2d_scratch_size(fft));
    double cx[NX], sx[NX];
    memset(in, 0, sizeof(float) * NX * NY);
    for (size_t w = 0; w < MD_COUNTOF(wave); ++w) {
        for (int x = 0; x < NX; ++x) {
            const double a = MD_TWO_PI * ((wave[w][0] * x) % NX) / NX;
            cx[x] = cos(a);
            sx[x] = sin(a);
        }
        for (int y = 0; y < NY; ++y) {
            const double b = MD_TWO_PI * ((wave[w][1] * y) % NY) / NY, c = cos(b), s = sin(b);
            for (int x = 0; x < NX; ++x) in[y * NX + x] += (float)((double)(w + 1) * (cx[x] * c - sx[x] * s));
        }
    }
    md_fft_2d_r2c(fft, in, out, 0, scratch);

    // (w + 1) * cos is half of it at the frequency and half at its negative, and both are in the plane where kx is 0
    const double all = (double)NX * NY;
    for (size_t w = 0; w < MD_COUNTOF(wave); ++w) {
        const int kx = wave[w][0], ky = (wave[w][1] + NY) % NY;
        const double amp = (double)(w + 1) * (kx == 0 && ky == 0 ? 1.0 : 0.5);
        for (int i = 0; i < (kx == 0 && ky != 0 ? 2 : 1); ++i) {
            float* z = out + 2 * ((i ? NY - ky : ky) * NKX + kx);
            EXPECT_NEAR(amp, z[0] / all, 1.0e-5);
            EXPECT_NEAR(0.0, z[1] / all, 1.0e-5);
            z[0] = z[1] = 0;
        }
    }
    double most = 0;
    for (int i = 0; i < NKX * NY * 2; ++i) most = MD_MAX(most, fabs(out[i] / all));
    EXPECT_LT(most, 1.0e-5);
    md_fft_free(in);
    md_fft_free(out);
    md_fft_free(scratch);
    md_fft_2d_destroy(fft);
}
