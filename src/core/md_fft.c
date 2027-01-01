#include <core/md_fft.h>

#include <core/md_common.h>
#include <core/md_simd.h>

#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

// HOW IT IS DONE
//
// A vector does not hold neighboring samples of one transform. It holds the same sample of as many transforms as it has lanes, all of
// which run at once: no sample has to change lanes within a transform, whose length is free of the width of the vectors for that reason.
// Columns lie like that in memory already, and rows are transposed in blocks when they are read and written.
//
// The transform is that of Stockham: of each of its steps the result is in another buffer, in the order that the next one needs, so that
// nothing is put in order at the end. A step takes one factor out of the length.

#define W           MD_XV_WIDTH
#define ELEM        (2 * MD_XV_WIDTH)   // Floats of a complex number for every lane: the real parts, then the imaginary ones
#define MAX_STEPS   32                  // 2^31 has 15 factors of 4 and one of 2, 3^19 is the largest power of 3 in an int

typedef struct fft_step_t {
    int radix;
    int m;              // What is left of the length after it
    int s;              // The product of the factors before it
    const float* tw;    // For p in [0, m), for j in [1, radix): exp(-2 * pi * i * j * p / (radix * m))
} fft_step_t;

typedef struct fft_1d_t {
    int n;
    int num_steps;
    fft_step_t step[MAX_STEPS];
    float* tw;
} fft_1d_t;

struct md_fft_2d_t {
    fft_1d_t x, y;
};

// COMPLEX NUMBERS, ONE PER LANE

typedef struct cxv_t {
    md_xv re, im;
} cxv_t;

MD_SIMD_INLINE cxv_t cx_load(const float* ptr) {
    const cxv_t a = { md_xv_loadu_ps(ptr), md_xv_loadu_ps(ptr + W) };
    return a;
}

MD_SIMD_INLINE void cx_store(float* ptr, cxv_t a) {
    md_xv_storeu_ps(ptr,     a.re);
    md_xv_storeu_ps(ptr + W, a.im);
}

MD_SIMD_INLINE cxv_t cx_set1(const float c[2]) {
    const cxv_t a = { md_xv_set1_ps(c[0]), md_xv_set1_ps(c[1]) };
    return a;
}

MD_SIMD_INLINE cxv_t cx_add(cxv_t a, cxv_t b) {
    const cxv_t c = { md_xv_add_ps(a.re, b.re), md_xv_add_ps(a.im, b.im) };
    return c;
}

MD_SIMD_INLINE cxv_t cx_sub(cxv_t a, cxv_t b) {
    const cxv_t c = { md_xv_sub_ps(a.re, b.re), md_xv_sub_ps(a.im, b.im) };
    return c;
}

// a + i * b
MD_SIMD_INLINE cxv_t cx_add_i(cxv_t a, cxv_t b) {
    const cxv_t c = { md_xv_sub_ps(a.re, b.im), md_xv_add_ps(a.im, b.re) };
    return c;
}

// a - i * b
MD_SIMD_INLINE cxv_t cx_sub_i(cxv_t a, cxv_t b) {
    const cxv_t c = { md_xv_add_ps(a.re, b.im), md_xv_sub_ps(a.im, b.re) };
    return c;
}

MD_SIMD_INLINE cxv_t cx_mul(cxv_t a, cxv_t b) {
    const cxv_t c = { md_xv_fmsub_ps(a.re, b.re, md_xv_mul_ps(a.im, b.im)), md_xv_fmadd_ps(a.re, b.im, md_xv_mul_ps(a.im, b.re)) };
    return c;
}

// a * s + b * t, of two real factors
MD_SIMD_INLINE cxv_t cx_mix(cxv_t a, md_xv s, cxv_t b, md_xv t) {
    const cxv_t c = { md_xv_fmadd_ps(a.re, s, md_xv_mul_ps(b.re, t)), md_xv_fmadd_ps(a.im, s, md_xv_mul_ps(b.im, t)) };
    return c;
}

// STEPS
//
// s transforms of a length of radix, which lie after one another. x[j] is where their sample j is, y where the results go. The first of
// every m such groups has no factors to be turned by (turn is false, which is known where these are compiled)

MD_SIMD_INLINE void step_2(float* y, const float* const x[], int s, const cxv_t w[], bool turn) {
    for (int q = 0; q < s; ++q) {
        const size_t o = (size_t)q * ELEM, d = (size_t)s * ELEM;
        const cxv_t a = cx_load(x[0] + o);
        const cxv_t b = cx_load(x[1] + o);
        const cxv_t r1 = cx_sub(a, b);
        cx_store(y + o,     cx_add(a, b));
        cx_store(y + o + d, turn ? cx_mul(r1, w[1]) : r1);
    }
}

MD_SIMD_INLINE void step_3(float* y, const float* const x[], int s, const cxv_t w[], bool turn) {
    const md_xv half = md_xv_set1_ps(-0.5f);
    const md_xv sin1 = md_xv_set1_ps(0.866025403784438647f);
    for (int q = 0; q < s; ++q) {
        const size_t o = (size_t)q * ELEM, d = (size_t)s * ELEM;
        const cxv_t a = cx_load(x[0] + o);
        const cxv_t b = cx_load(x[1] + o);
        const cxv_t c = cx_load(x[2] + o);
        const cxv_t t = cx_add(b, c);
        const cxv_t v = cx_sub(b, c);
        const cxv_t m = { md_xv_fmadd_ps(t.re, half, a.re), md_xv_fmadd_ps(t.im, half, a.im) };
        const cxv_t n = { md_xv_mul_ps(v.re, sin1), md_xv_mul_ps(v.im, sin1) };
        const cxv_t r1 = cx_sub_i(m, n);
        const cxv_t r2 = cx_add_i(m, n);
        cx_store(y + o,         cx_add(a, t));
        cx_store(y + o + d,     turn ? cx_mul(r1, w[1]) : r1);
        cx_store(y + o + 2 * d, turn ? cx_mul(r2, w[2]) : r2);
    }
}

MD_SIMD_INLINE void step_4(float* y, const float* const x[], int s, const cxv_t w[], bool turn) {
    for (int q = 0; q < s; ++q) {
        const size_t o = (size_t)q * ELEM, d = (size_t)s * ELEM;
        const cxv_t a = cx_load(x[0] + o);
        const cxv_t b = cx_load(x[1] + o);
        const cxv_t c = cx_load(x[2] + o);
        const cxv_t e = cx_load(x[3] + o);
        const cxv_t ac = cx_add(a, c), a_c = cx_sub(a, c);
        const cxv_t be = cx_add(b, e), b_e = cx_sub(b, e);
        const cxv_t r1 = cx_sub_i(a_c, b_e);
        const cxv_t r2 = cx_sub(ac, be);
        const cxv_t r3 = cx_add_i(a_c, b_e);
        cx_store(y + o,         cx_add(ac, be));
        cx_store(y + o + d,     turn ? cx_mul(r1, w[1]) : r1);
        cx_store(y + o + 2 * d, turn ? cx_mul(r2, w[2]) : r2);
        cx_store(y + o + 3 * d, turn ? cx_mul(r3, w[3]) : r3);
    }
}

MD_SIMD_INLINE void step_5(float* y, const float* const x[], int s, const cxv_t w[], bool turn) {
    const md_xv cos1 = md_xv_set1_ps( 0.309016994374947424f), cos2 = md_xv_set1_ps(-0.809016994374947424f);
    const md_xv sin1 = md_xv_set1_ps( 0.951056516295153572f), sin2 = md_xv_set1_ps( 0.587785252292473129f);
    const md_xv neg1 = md_xv_set1_ps(-0.951056516295153572f);
    for (int q = 0; q < s; ++q) {
        const size_t o = (size_t)q * ELEM, d = (size_t)s * ELEM;
        const cxv_t a  = cx_load(x[0] + o);
        const cxv_t b  = cx_load(x[1] + o);
        const cxv_t c  = cx_load(x[2] + o);
        const cxv_t e  = cx_load(x[3] + o);
        const cxv_t f  = cx_load(x[4] + o);
        const cxv_t bf = cx_add(b, f), b_f = cx_sub(b, f);
        const cxv_t ce = cx_add(c, e), c_e = cx_sub(c, e);
        const cxv_t m1 = cx_add(a, cx_mix(bf, cos1, ce, cos2));
        const cxv_t m2 = cx_add(a, cx_mix(bf, cos2, ce, cos1));
        const cxv_t n1 = cx_mix(b_f, sin1, c_e, sin2);
        const cxv_t n2 = cx_mix(b_f, sin2, c_e, neg1);
        const cxv_t r1 = cx_sub_i(m1, n1);
        const cxv_t r2 = cx_sub_i(m2, n2);
        const cxv_t r3 = cx_add_i(m2, n2);
        const cxv_t r4 = cx_add_i(m1, n1);
        cx_store(y + o,         cx_add(a, cx_add(bf, ce)));
        cx_store(y + o + d,     turn ? cx_mul(r1, w[1]) : r1);
        cx_store(y + o + 2 * d, turn ? cx_mul(r2, w[2]) : r2);
        cx_store(y + o + 3 * d, turn ? cx_mul(r3, w[3]) : r3);
        cx_store(y + o + 4 * d, turn ? cx_mul(r4, w[4]) : r4);
    }
}

// The transforms of every lane of a, which has n complex numbers per lane, as b has. Returns the one of the two that the result is in
static float* fft_run(const fft_1d_t* fft, float* a, float* b) {
    for (int i = 0; i < fft->num_steps; ++i) {
        const fft_step_t* step = &fft->step[i];
        const int radix = step->radix, m = step->m, s = step->s;
        const float* tw = step->tw;
        for (int p = 0; p < m; ++p, tw += 2 * (radix - 1)) {
            const float* x[5] = {0};
            cxv_t w[5];
            for (int j = 0; j < radix; ++j) x[j] = a + ELEM * ((size_t)s * ((size_t)p + (size_t)j * m));
            for (int j = 1; j < radix; ++j) w[j] = cx_set1(tw + 2 * (j - 1));
            float* y = b + ELEM * ((size_t)s * (size_t)p * radix);
            switch (radix) {
            case 2: if (p) step_2(y, x, s, w, true); else step_2(y, x, s, w, false); break;
            case 3: if (p) step_3(y, x, s, w, true); else step_3(y, x, s, w, false); break;
            case 4: if (p) step_4(y, x, s, w, true); else step_4(y, x, s, w, false); break;
            case 5: if (p) step_5(y, x, s, w, true); else step_5(y, x, s, w, false); break;
            default: MD_ASSERT(false); break;
            }
        }
        float* t = a;
        a = b;
        b = t;
    }
    return a;
}

// PLANS

// The factors of n in the order of the steps, and how many: 0 if it has others than 2, 3 and 5, and 1 (a factor of 1) for 1
static int factorize(int factors[MAX_STEPS], int n) {
    static const int radix[] = {4, 2, 3, 5};
    if (n < 1) return 0;
    int num = 0;
    for (size_t i = 0; i < MD_COUNTOF(radix); ++i) {
        for (; n % radix[i] == 0; n /= radix[i]) factors[num++] = radix[i];
    }
    if (n != 1) return 0;
    if (num == 0) factors[num++] = 1;
    return num;
}

static bool fft_init(fft_1d_t* fft, int n) {
    int factors[MAX_STEPS];
    const int num = factorize(factors, n);
    if (num == 0) return false;

    memset(fft, 0, sizeof(*fft));
    fft->n = n;
    if (n == 1) return true;    // Nothing to do, in no step

    size_t count = 0;
    for (int i = 0, left = n; i < num; ++i) {
        left  /= factors[i];
        count += (size_t)left * (factors[i] - 1) * 2;
    }
    fft->tw = (float*)md_fft_alloc(count * sizeof(float));
    if (!fft->tw) return false;

    float* tw = fft->tw;
    int left = n, done = 1;
    for (int i = 0; i < num; ++i) {
        const int radix = factors[i], length = left;
        left /= radix;
        const fft_step_t step = {.radix = radix, .m = left, .s = done, .tw = tw};
        fft->step[fft->num_steps++] = step;
        done *= radix;
        for (int p = 0; p < left; ++p) {
            for (int j = 1; j < radix; ++j) {
                const double angle = -MD_TWO_PI * (double)((int64_t)p * j) / (double)length;
                *tw++ = (float)cos(angle);
                *tw++ = (float)sin(angle);
            }
        }
    }
    return true;
}

int md_fft_valid_size(int n, bool real) {
    const int64_t least = MD_MAX(n, real ? 2 : 1);
    int64_t best = INT64_MAX;
    for (int64_t n5 = real ? 2 : 1; n5 <= INT_MAX; n5 *= 5) {
        for (int64_t n3 = n5; n3 <= INT_MAX; n3 *= 3) {
            int64_t size = n3;
            while (size < least) size *= 2;
            best = MD_MIN(best, size);
        }
    }
    return best <= INT_MAX ? (int)best : 0;
}

void* md_fft_alloc(size_t bytes) {
    // What malloc gave is kept right before what is handed out
    const size_t align = 64, extra = align + sizeof(void*);
    if (bytes > SIZE_MAX - extra) return NULL;
    void* mem = malloc(bytes + extra);
    if (!mem) return NULL;
    void** ptr = (void**)(((uintptr_t)mem + extra) & ~(uintptr_t)(align - 1));
    ptr[-1] = mem;
    return ptr;
}

void md_fft_free(void* ptr) {
    if (ptr) free(((void**)ptr)[-1]);
}

md_fft_2d_t* md_fft_2d_create(int nx, int ny) {
    md_fft_2d_t* fft = (md_fft_2d_t*)calloc(1, sizeof(md_fft_2d_t));
    if (!fft) return NULL;
    if (!fft_init(&fft->x, nx) || !fft_init(&fft->y, ny)) {
        md_fft_2d_destroy(fft);
        return NULL;
    }
    return fft;
}

void md_fft_2d_destroy(md_fft_2d_t* fft) {
    if (!fft) return;
    md_fft_free(fft->x.tw);
    md_fft_free(fft->y.tw);
    free(fft);
}

size_t md_fft_2d_scratch_size(const md_fft_2d_t* fft) {
    if (!fft) return 0;
    // Two buffers, between which the steps go back and forth
    return (size_t)MD_MAX(fft->x.n, fft->y.n) * ELEM * 2;
}

// THE TRANSFORM IN TWO DIMENSIONS

// The first count floats of a vector, where there are no more in memory. The others are 0
MD_SIMD_INLINE md_xv load_part(const float* ptr, int count) {
    if (count >= W) return md_xv_loadu_ps(ptr);
    float tmp[W] = {0};
    for (int i = 0; i < count; ++i) tmp[i] = ptr[i];
    return md_xv_loadu_ps(tmp);
}

MD_SIMD_INLINE void store_part(float* ptr, md_xv v, int count) {
    if (count >= W) {
        md_xv_storeu_ps(ptr, v);
        return;
    }
    float tmp[W];
    md_xv_storeu_ps(tmp, v);
    for (int i = 0; i < count; ++i) ptr[i] = tmp[i];
}

// num_rows rows of nx real values, at most one per lane, to every second vector of dst: the real or the imaginary parts
static void read_rows(float* dst, const float* src, int nx, int num_rows) {
    for (int x = 0; x < nx; x += W) {
        const int count = MD_MIN(W, nx - x);
        md_xv v[W];
        for (int l = 0; l < W; ++l) v[l] = l < num_rows ? load_part(src + (size_t)l * nx + x, count) : md_xv_setzero_ps();
        md_xv_transpose_ps(v);
        for (int i = 0; i < count; ++i) md_xv_storeu_ps(dst + (size_t)(x + i) * ELEM, v[i]);
    }
}

void md_fft_2d_r2c(const md_fft_2d_t* fft, const float* in, float* out, int kx_count, float* scratch) {
    MD_ASSERT(fft);
    MD_ASSERT(in);
    MD_ASSERT(out);
    MD_ASSERT(scratch);

    const int nx  = fft->x.n;
    const int ny  = fft->y.n;
    const int nkx = nx / 2 + 1;
    const size_t stride = (size_t)nkx * 2;      // Floats of a row of out
    if (kx_count <= 0 || kx_count > nkx) kx_count = nkx;

    float* buf_a = scratch;
    float* buf_b = scratch + (size_t)MD_MAX(nx, ny) * ELEM;

    // Along x. Two rows of real values a and b are transformed as the complex a + i b: a spectrum of real values is its own mirror image,
    // A(-k) = conj(A(k)), which tells the two apart
    const md_xv half = md_xv_set1_ps(0.5f);
    for (int y = 0; y < ny; y += 2 * W) {
        const int num_a = MD_MIN(W, ny - y);
        const int num_b = MD_CLAMP(ny - y - W, 0, W);
        read_rows(buf_a,     in + (size_t)y * nx,                   nx, num_a);
        read_rows(buf_a + W, in + (size_t)y * nx + (size_t)nx * num_a, nx, num_b);
        const float* res = fft_run(&fft->x, buf_a, buf_b);

        for (int kx = 0; kx < kx_count; kx += W / 2) {
            const int num_k = MD_MIN(W / 2, kx_count - kx);
            md_xv a[W], b[W];
            for (int j = 0; j < W / 2; ++j) {
                if (j >= num_k) {
                    a[2 * j] = a[2 * j + 1] = b[2 * j] = b[2 * j + 1] = md_xv_setzero_ps();
                    continue;
                }
                const int k = kx + j;
                const cxv_t z = cx_load(res + (size_t)k * ELEM);
                const cxv_t c = cx_load(res + (size_t)(k ? nx - k : 0) * ELEM);
                a[2 * j]     = md_xv_mul_ps(half, md_xv_add_ps(z.re, c.re));
                a[2 * j + 1] = md_xv_mul_ps(half, md_xv_sub_ps(z.im, c.im));
                b[2 * j]     = md_xv_mul_ps(half, md_xv_add_ps(z.im, c.im));
                b[2 * j + 1] = md_xv_mul_ps(half, md_xv_sub_ps(c.re, z.re));
            }
            md_xv_transpose_ps(a);
            md_xv_transpose_ps(b);
            float* dst = out + (size_t)y * stride + (size_t)kx * 2;
            for (int l = 0; l < num_a; ++l) store_part(dst + (size_t)l       * stride, a[l], 2 * num_k);
            for (int l = 0; l < num_b; ++l) store_part(dst + (size_t)(l + W) * stride, b[l], 2 * num_k);
        }
    }

    // Along y, as many columns at once as there are lanes. Which of them is in which lane is of no matter, as long as it goes back to
    // where it came from: the shuffles do not cross the halves of a vector, and neither do the unpacks that undo them
    for (int kx = 0; kx < kx_count; kx += W) {
        const int num_lo = MD_MIN(W, 2 * (kx_count - kx));
        const int num_hi = MD_CLAMP(2 * (kx_count - kx) - W, 0, W);
        for (int y = 0; y < ny; ++y) {
            const float* src = out + (size_t)y * stride + (size_t)kx * 2;
            const md_xv lo = load_part(src, num_lo);
            const md_xv hi = num_hi ? load_part(src + W, num_hi) : md_xv_setzero_ps();
            const cxv_t z = { md_xv_shuffle_ps(lo, hi, MD_SHUFFLE(2, 0, 2, 0)), md_xv_shuffle_ps(lo, hi, MD_SHUFFLE(3, 1, 3, 1)) };
            cx_store(buf_a + (size_t)y * ELEM, z);
        }
        const float* res = fft_run(&fft->y, buf_a, buf_b);
        for (int y = 0; y < ny; ++y) {
            float* dst = out + (size_t)y * stride + (size_t)kx * 2;
            const cxv_t z = cx_load(res + (size_t)y * ELEM);
            store_part(dst, md_xv_unpacklo_ps(z.re, z.im), num_lo);
            if (num_hi) store_part(dst + W, md_xv_unpackhi_ps(z.re, z.im), num_hi);
        }
    }
}
