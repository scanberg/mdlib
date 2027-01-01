#include "utest.h"

#ifdef __AVX__
// Reference implementation
#include "avx_mathfun.h"
#endif

#include <core/md_common.h>
#include <core/md_simd.h>
#include <math.h>

#include <stdbool.h>

typedef union {
    md_128 vec;
	float val[4];
} v4_t;

typedef union {
    md_256 vec;
    float val[8];
} v8_t;

typedef union {
    md_128i vec;
    int val[4];
} v4i_t;

typedef union {
    md_256i vec;
    int val[8];
} v8i_t;

/*
Cephes Math Library Release 2.2:  June, 1992
Copyright 1985, 1987, 1988, 1992 by Stephen L. Moshier
Direct inquiries to 30 Frost Street, Cambridge, MA 02140
*/

static float FOPI = 1.27323954473516;

static float DP1 = 0.78515625;
static float DP2 = 2.4187564849853515625e-4;
static float DP3 = 3.77489497744594108e-8;

static float sincof[] = {
    -1.9515295891E-4,
    8.3321608736E-3,
    -1.6666654611E-1
};
static float coscof[] = {
    2.443315711809948E-005,
    -1.388731625493765E-003,
    4.166664568298827E-002
};

float cephes_sinf( float xx )
{
    float *p;
    float x, y, z;
    register unsigned long j;
    register int sign;

    if (xx == 2.0f) {
        while(0) {};
    }

    sign = 1;
    x = xx;
    if( xx < 0 )
    {
        sign = -1;
        x = -xx;
    }
    j = (unsigned long)(FOPI * x); /* integer part of x/(PI/4) */
    y = (float)j;
    /* map zeros to origin */
    if( j & 1 )
    {
        j += 1;
        y += 1.0;
    }
    j &= 7; /* octant modulo 360 degrees */
    /* reflect in x axis */
    if( j > 3)
    {
        sign = -sign;
        j -= 4;
    }

    /* Extended precision modular arithmetic */
    x = ((x - y * DP1) - y * DP2) - y * DP3;

    z = x * x;
    if( (j==1) || (j==2) )
    {
        p = coscof;
        y = *p++;
        y = y * z + *p++;
        y = y * z + *p++;
        y *= z * z;
        y -= 0.5 * z;
        y += 1.0;
    }
    else
    {
        p = sincof;
        y = *p++;
        y = y * z + *p++;
        y = y * z + *p++;
        y *= z * x;
        y += x;
    }
    if(sign < 0)
        y = -y;
    return( y);
}

// https://marc-b-reynolds.github.io/math/2019/04/24/ULPDiff.html

// get the bit pattern of 'x'
static uint32_t f32_to_bits(float x) {
    uint32_t u; memcpy(&u, &x, 4); return u;
}

// okay...the name's goofy, but you get what I mean
static uint32_t u32_abs(uint32_t x) {
    return (int32_t)x >= 0 ? x : ~x + 1;
}

static uint32_t f32_ulp_dist(float a, float b) {
    uint32_t ua = f32_to_bits(a);
    uint32_t ub = f32_to_bits(b);
    uint32_t s  = ub^ua;

    if ((int32_t)s >= 0)
        return u32_abs(ua-ub);

    return ua+ub+0x80000000;
}

#if defined(_MSC_VER)
#pragma float_control(precise, on, push)
#endif

UTEST(simd, sin_cos) {

    const float values[] = {
        0.00100000005f,
        0.00999999978f,
        0.100000001f,
        1.0f,
        2.0f,
        3.0f,
        4.0f,
        10.f,
        100.f,
        1000.f,
		8192.f,
        8193.f,
        10001.f,
        10002.f,
        100001.f,
        1000000.f,
        10000000.f,
        100000000.f,
    };

    // Reference sin values computed by wolfram alpha
    const double reference_sin[] = {
        0.0009999998833333166666673015874223985902802826153752216985433025,
        0.0099998331141776645906340811925307282622351416106754492775577823,
        0.0998334176418323175349232560169359110982006816705633483355436365,
        0.8414709848078965066525023216302989996225630607983710656727517099,
        0.9092974268256816953960198659117448427022549714478902683789730115,
        0.1411200080598672221007448028081102798469332642522655841518826412,
        -0.756802495307928251372639094511829094135912887336472571485416773,
        -0.544021110889369813404747661851377281683643012916223891574184012,
        -0.506365641109758793656557610459785432065032721290657323443392473,
        0.8268795405320025602558874291092181412127249678477883209081232758,
        -0.956173152843146286228747525773835843477602162161292598199027227,
        -0.270238329228266638196168321085249325579720412657590400914146482,
        -0.966335274441843598152339541522975821062664960879442783733899435,
        -0.738611965157047291838492797313355681872029717023198046517078829,
        -0.821617964837152459458049701499136588670334311523615525610326265,
        -0.349993502171292952117652486780771469061406605328716273857059054,
        0.4205477931907824912985065897409455951671752475308045898687660412,
        0.9316390271097260080275166536120429704729018385275364343082838951,
    };
    
    for (int i = 0; i < (int)MD_COUNTOF(values); ++i) {
        const float x = values[i];
        const float ref_sin = sin(x);
        const float ref_cos = cos(x);
        printf("Testing for value: %f\n", x);

        {
            float sin = sinf(x);
            const uint32_t ulp_diff_libc  = f32_ulp_dist(ref_sin, sin);
            const double diff_libc        = fabs((double)ref_sin - (double)sin);
            const uint32_t ulp_diff_ref   = f32_ulp_dist(sin, (float)reference_sin[i]);
            const double diff_ref         = fabs((double)sin - reference_sin[i]);
            printf("libc    ulp diff libc, f32 diff libc, ulp diff ref, f32 diff ref: %10d %10.10f %10d %10.10f\n", ulp_diff_libc, diff_libc, ulp_diff_ref, diff_ref);
        }

        {
            float sin = cephes_sinf(x);
            const uint32_t ulp_diff_libc  = f32_ulp_dist(ref_sin, sin);
            const double diff_libc        = fabs((double)ref_sin - (double)sin);
            const uint32_t ulp_diff_ref   = f32_ulp_dist(sin, (float)reference_sin[i]);
            const double diff_ref         = fabs((double)sin - reference_sin[i]);
            printf("cephes  ulp diff libc, f32 diff libc, ulp diff ref, f32 diff ref: %10d %10.10f %10d %10.10f\n", ulp_diff_libc, diff_libc, ulp_diff_ref, diff_ref);
        }

        {
            v4_t vsin, vcos;
            md_mm_sincos_ps(md_mm_set1_ps(x), &vsin.vec, &vcos.vec);
            float sin = vsin.val[0];
            const uint32_t ulp_diff_libc  = f32_ulp_dist(ref_sin, sin);
            const double diff_libc        = fabs((double)ref_sin - (double)sin);
            const uint32_t ulp_diff_ref   = f32_ulp_dist(sin, (float)reference_sin[i]);
            const double diff_ref         = fabs((double)sin - reference_sin[i]);
            printf("sse     ulp diff libc, f32 diff libc, ulp diff ref, f32 diff ref: %10d %10.10f %10d %10.10f\n", ulp_diff_libc, diff_libc, ulp_diff_ref, diff_ref);
        }
    }
}

#if defined(_MSC_VER)
#pragma float_control(pop)
#endif

UTEST(simd, hsum) {
    {
        md_128 x = md_mm_set_ps(1.0f, 2.0f, 3.0f, 4.0f);
        float sum = md_mm_reduce_add_ps(x);
        EXPECT_NEAR(sum, 10.0f, 0.0001f);
    }
    {
        md_256 x = md_mm256_set_ps(1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f);
        float sum = md_mm256_reduce_add_ps(x);
        EXPECT_NEAR(sum, 36.0f, 0.0001f);
    }
}

UTEST(simd, hmax) {
    {
        md_128 x = md_mm_set_ps(1.0f, 2.0f, 3.0f, 4.0f);
        float max = md_mm_reduce_max_ps(x);
        EXPECT_NEAR(max, 4.0f, 0.0001f);
    }
    {
        md_256 x = md_mm256_set_ps(1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f);
        float max = md_mm256_reduce_max_ps(x);
        EXPECT_NEAR(max, 8.0f, 0.0001f);
    }
}

UTEST(simd, hmin) {
    {
        md_128 x = md_mm_set_ps(1.0f, 2.0f, -3.0f, 4.0f);
        float min = md_mm_reduce_min_ps(x);
        EXPECT_NEAR(min, -3.0f, 0.0001f);
    }

    {
        md_256 x = md_mm256_set_ps(1.0f, 2.0f, 3.0f, -4.0f, 5.0f, 6.0f, 7.0f, 8.0f);
        float min = md_mm256_reduce_min_ps(x);
        EXPECT_NEAR(min, -4.0f, 0.0001f);
    }
}

UTEST(simd, exp) {
    {
        v4_t res = { .vec = md_mm_exp_ps(md_mm_set_ps(1.0f, 2.0f, 3.0f, 4.0f)) };
        EXPECT_NEAR(res.val[0], 54.5981500331f, 0.00001f);
        EXPECT_NEAR(res.val[1], 20.0855369232f, 0.00001f);
        EXPECT_NEAR(res.val[2], 7.38905609893f, 0.00001f);
        EXPECT_NEAR(res.val[3], 2.71828182846f, 0.00001f);
    }
    {
        v4_t res = { .vec = md_mm_exp_ps(md_mm_set_ps(0.8f, 0.5f, 0.3f, 0.0f)) };
        EXPECT_NEAR(res.val[0], 1.0f,           0.00001f);
        EXPECT_NEAR(res.val[1], 1.34985880758f, 0.00001f);
        EXPECT_NEAR(res.val[2], 1.6487212707f,  0.00001f);
        EXPECT_NEAR(res.val[3], 2.22554092849f, 0.00001f);
    }
    {
        v8_t res = { .vec = md_mm256_exp_ps(md_mm256_set_ps(1.0f, 2.0f, 3.0f, 4.0f, 0.8f, 0.5f, 0.3f, 0.0f)) };
        EXPECT_NEAR(res.val[0], 1.0f,           0.00001f);
        EXPECT_NEAR(res.val[1], 1.34985880758f, 0.00001f);
        EXPECT_NEAR(res.val[2], 1.6487212707f,  0.00001f);
        EXPECT_NEAR(res.val[3], 2.22554092849f, 0.00001f);
        EXPECT_NEAR(res.val[4], 54.5981500331f, 0.00001f);
        EXPECT_NEAR(res.val[5], 20.0855369232f, 0.00001f);
        EXPECT_NEAR(res.val[6], 7.38905609893f, 0.00001f);
        EXPECT_NEAR(res.val[7], 2.71828182846f, 0.00001f);
    }
}

static inline md_256 md_mm256_fast_pow_ps(md_256 base, md_256i exp) {
    md_256 base1 = base;
    md_256 base2 = md_mm256_mul_ps(base1, base1);
    md_256 base3 = md_mm256_mul_ps(base2, base1);
    md_256 base4 = md_mm256_mul_ps(base2, base2);

    md_256 mask1 = md_mm256_castsi256_ps(md_mm256_cmpeq_epi32(exp, md_mm256_set1_epi32(1)));
    md_256 mask2 = md_mm256_castsi256_ps(md_mm256_cmpeq_epi32(exp, md_mm256_set1_epi32(2)));
    md_256 mask3 = md_mm256_castsi256_ps(md_mm256_cmpeq_epi32(exp, md_mm256_set1_epi32(3)));
    md_256 mask4 = md_mm256_castsi256_ps(md_mm256_cmpeq_epi32(exp, md_mm256_set1_epi32(4)));

    md_256 res = md_mm256_set1_ps(1.0f);
    res = md_mm256_blendv_ps(res, base1, mask1);
    res = md_mm256_blendv_ps(res, base2, mask2);
    res = md_mm256_blendv_ps(res, base3, mask3);
    res = md_mm256_blendv_ps(res, base4, mask4);
    return res;
}

UTEST(simd, fast_pow) {
    v8i_t exp = { .vec = md_mm256_set_epi32(0, 1, 2, 3, 4, 3, 2, 1) };
    v8_t res = { .vec = md_mm256_fast_pow_ps(md_mm256_set1_ps(2.0f), exp.vec) };

    EXPECT_NEAR(2.0f,  res.val[0], 0.00001f);
    EXPECT_NEAR(4.0f,  res.val[1], 0.00001f);
    EXPECT_NEAR(8.0f,  res.val[2], 0.00001f);
    EXPECT_NEAR(16.0f, res.val[3], 0.00001f);
    EXPECT_NEAR(8.0f,  res.val[4], 0.00001f);
    EXPECT_NEAR(4.0f,  res.val[5], 0.00001f);
    EXPECT_NEAR(2.0f,  res.val[6], 0.00001f);
    EXPECT_NEAR(1.0f,  res.val[7], 0.00001f);
}

UTEST(simd, load_xyz_packed) {
    float xyz[12];
    for (int i = 0; i < 12; ++i) xyz[i] = (float)i;
    md_128 x, y, z;
    md_mm_load_xyz_packed_ps(&x, &y, &z, xyz);
    float ox[4], oy[4], oz[4];
    md_mm_storeu_ps(ox, x);
    md_mm_storeu_ps(oy, y);
    md_mm_storeu_ps(oz, z);
    for (int i = 0; i < 4; ++i) {
        EXPECT_EQ(ox[i], (float)(3 * i + 0));
        EXPECT_EQ(oy[i], (float)(3 * i + 1));
        EXPECT_EQ(oz[i], (float)(3 * i + 2));
    }
}

UTEST(simd, store_xyz_packed) {
    const float ix[4] = {0, 3, 6, 9}, iy[4] = {1, 4, 7, 10}, iz[4] = {2, 5, 8, 11};
    float out[13];
    out[12] = -1.0f;
    md_mm_store_xyz_packed_ps(out, md_mm_loadu_ps(ix), md_mm_loadu_ps(iy), md_mm_loadu_ps(iz));
    for (int i = 0; i < 12; ++i) EXPECT_EQ(out[i], (float)i);
    // Exactly twelve floats
    EXPECT_EQ(out[12], -1.0f);
}

UTEST(simd, xyz_packed_256) {
    float xyz[25];
    for (int i = 0; i < 24; ++i) xyz[i] = (float)i;
    xyz[24] = -1.0f;
    md_256 x, y, z;
    md_mm256_load_xyz_packed_ps(&x, &y, &z, xyz);
    float ox[8], oy[8], oz[8];
    md_mm256_storeu_ps(ox, x);
    md_mm256_storeu_ps(oy, y);
    md_mm256_storeu_ps(oz, z);
    for (int i = 0; i < 8; ++i) {
        EXPECT_EQ(ox[i], (float)(3 * i + 0));
        EXPECT_EQ(oy[i], (float)(3 * i + 1));
        EXPECT_EQ(oz[i], (float)(3 * i + 2));
    }
    float back[25];
    back[24] = -1.0f;
    md_mm256_store_xyz_packed_ps(back, x, y, z);
    for (int i = 0; i < 25; ++i) EXPECT_EQ(back[i], xyz[i]);
}

UTEST(simd, transpose) {
    float in[64], out[64];
    for (int i = 0; i < 64; ++i) in[i] = (float)i;

    md_128 v4[4];
    for (int i = 0; i < 4; ++i) v4[i] = md_mm_loadu_ps(in + 4 * i);
    md_mm_transpose_ps(v4);
    for (int i = 0; i < 4; ++i) md_mm_storeu_ps(out + 4 * i, v4[i]);
    for (int i = 0; i < 16; ++i) EXPECT_EQ(in[(i % 4) * 4 + i / 4], out[i]);

    md_256 v8[8];
    for (int i = 0; i < 8; ++i) v8[i] = md_mm256_loadu_ps(in + 8 * i);
    md_mm256_transpose_ps(v8);
    for (int i = 0; i < 8; ++i) md_mm256_storeu_ps(out + 8 * i, v8[i]);
    for (int i = 0; i < 64; ++i) EXPECT_EQ(in[(i % 8) * 8 + i / 8], out[i]);
}

UTEST(simd, i32gather_xyz) {
    float xyz[30];
    for (int i = 0; i < 30; ++i) xyz[i] = (float)i;
    const int32_t idx8[8] = {9, 0, 3, 7, 1, 1, 8, 2};
    md_256 x, y, z;
    md_mm256_i32gather_xyz_ps(&x, &y, &z, xyz, md_mm256_loadu_si256(idx8));
    float ox[8], oy[8], oz[8];
    md_mm256_storeu_ps(ox, x);
    md_mm256_storeu_ps(oy, y);
    md_mm256_storeu_ps(oz, z);
    for (int i = 0; i < 8; ++i) {
        EXPECT_EQ(ox[i], (float)(3 * idx8[i] + 0));
        EXPECT_EQ(oy[i], (float)(3 * idx8[i] + 1));
        EXPECT_EQ(oz[i], (float)(3 * idx8[i] + 2));
    }
    md_128 x4, y4, z4;
    md_mm_i32gather_xyz_ps(&x4, &y4, &z4, xyz, md_mm_loadu_si128(idx8));
    md_mm_storeu_ps(ox, x4);
    md_mm_storeu_ps(oz, z4);
    for (int i = 0; i < 4; ++i) {
        EXPECT_EQ(ox[i], (float)(3 * idx8[i] + 0));
        EXPECT_EQ(oz[i], (float)(3 * idx8[i] + 2));
    }
}

// THE REDUCTIONS, every width and type, with the extreme in each lane in turn (a reduction that skips a lane, as the
// 256 bit min and max of doubles did, misses it there)
UTEST(simd, reduce_all_lanes) {
    for (int k = 0; k < 8; ++k) {
        float f[8];
        double d[4];
        for (int i = 0; i < 8; ++i) f[i] = 1.0f + 0.25f * (float)i;
        for (int i = 0; i < 4; ++i) d[i] = 1.0  + 0.25  * (double)i;
        f[k] = -5.0f;
        if (k < 4) d[k] = -5.0;

        const md_128 f4 = md_mm_loadu_ps(f + (k & 4));
        const md_256 f8 = md_mm256_loadu_ps(f);
        float sum4 = 0, sum8 = 0, min4 = INFINITY, min8 = INFINITY, max4 = -INFINITY, max8 = -INFINITY;
        for (int i = 0; i < 8; ++i) {
            sum8 += f[i]; min8 = MD_MIN(min8, f[i]); max8 = MD_MAX(max8, f[i]);
            if ((i & 4) == (k & 4)) { sum4 += f[i]; min4 = MD_MIN(min4, f[i]); max4 = MD_MAX(max4, f[i]); }
        }
        EXPECT_EQ(sum4, md_mm_reduce_add_ps(f4));
        EXPECT_EQ(min4, md_mm_reduce_min_ps(f4));
        EXPECT_EQ(max4, md_mm_reduce_max_ps(f4));
        EXPECT_EQ(sum8, md_mm256_reduce_add_ps(f8));
        EXPECT_EQ(min8, md_mm256_reduce_min_ps(f8));
        EXPECT_EQ(max8, md_mm256_reduce_max_ps(f8));

        if (k < 4) {
            const md_128d d2 = md_mm_loadu_pd(d + (k & 2));
            const md_256d d4 = md_mm256_loadu_pd(d);
            EXPECT_EQ(d[k & 2] + d[(k & 2) + 1], md_mm_reduce_add_pd(d2));
            EXPECT_EQ(MD_MIN(d[k & 2], d[(k & 2) + 1]), md_mm_reduce_min_pd(d2));
            EXPECT_EQ(MD_MAX(d[k & 2], d[(k & 2) + 1]), md_mm_reduce_max_pd(d2));
            EXPECT_EQ((d[0] + d[2]) + (d[1] + d[3]), md_mm256_reduce_add_pd(d4));
            EXPECT_EQ(-5.0, md_mm256_reduce_min_pd(d4));
            EXPECT_EQ(MD_MAX(MD_MAX(d[0], d[1]), MD_MAX(d[2], d[3])), md_mm256_reduce_max_pd(d4));
        }
    }
}

// The sum adds in one order on every target, ((x0 + x1) + (x2 + x3)): with these values any other order rounds
// differently
UTEST(simd, reduce_add_order) {
    const float v[4] = { 1.0e8f, 1.0f, -1.0e8f, 1.0f };
    EXPECT_EQ((v[0] + v[1]) + (v[2] + v[3]), md_mm_reduce_add_ps(md_mm_loadu_ps(v)));
}

UTEST(simd, min_max) {
    const float a[4] = { 1.0f, -2.0f, 3.0f, -0.5f };
    const float b[4] = { 0.5f, -3.0f, 4.0f, 2.0f };
    v4_t mn = { .vec = md_mm_min_ps(md_mm_loadu_ps(a), md_mm_loadu_ps(b)) };
    v4_t mx = { .vec = md_mm_max_ps(md_mm_loadu_ps(a), md_mm_loadu_ps(b)) };
    for (int i = 0; i < 4; ++i) {
        EXPECT_EQ(MD_MIN(a[i], b[i]), mn.val[i]);
        EXPECT_EQ(MD_MAX(a[i], b[i]), mx.val[i]);
    }
    // A NaN in the first operand gives the second on every target (what min(x, bound) clamps by)
    v4_t c = { .vec = md_mm_min_ps(md_mm_set1_ps(NAN), md_mm_set1_ps(88.0f)) };
    EXPECT_EQ(88.0f, c.val[0]);
    c.vec = md_mm_max_ps(md_mm_set1_ps(NAN), md_mm_set1_ps(-88.0f));
    EXPECT_EQ(-88.0f, c.val[0]);

    float a8[8], b8[8];
    for (int i = 0; i < 8; ++i) { a8[i] = (float)(i * 3 % 8) - 4.0f; b8[i] = (float)(i * 5 % 8) - 3.5f; }
    v8_t mn8 = { .vec = md_mm256_min_ps(md_mm256_loadu_ps(a8), md_mm256_loadu_ps(b8)) };
    v8_t mx8 = { .vec = md_mm256_max_ps(md_mm256_loadu_ps(a8), md_mm256_loadu_ps(b8)) };
    for (int i = 0; i < 8; ++i) {
        EXPECT_EQ(MD_MIN(a8[i], b8[i]), mn8.val[i]);
        EXPECT_EQ(MD_MAX(a8[i], b8[i]), mx8.val[i]);
    }
}

UTEST(simd, cmp_256) {
    float a[8], b[8];
    for (int i = 0; i < 8; ++i) { a[i] = (float)i; b[i] = 3.5f; }
    v8_t lt = { .vec = md_mm256_cmp_ps(md_mm256_loadu_ps(a), md_mm256_loadu_ps(b), SIMDE_CMP_LT_OQ) };
    EXPECT_EQ(0x0F, md_mm256_movemask_ps(lt.vec));
    v8_t ge = { .vec = md_mm256_cmpge_ps(md_mm256_loadu_ps(a), md_mm256_loadu_ps(b)) };
    EXPECT_EQ(0xF0, md_mm256_movemask_ps(ge.vec));
}

UTEST(simd, movemask) {
    for (int m = 0; m < 256; ++m) {
        float f[8];
        for (int i = 0; i < 8; ++i) f[i] = (m >> i) & 1 ? -1.0f - (float)i : 1.0f + (float)i;
        EXPECT_EQ(m, md_mm256_movemask_ps(md_mm256_loadu_ps(f)));
        EXPECT_EQ(m & 15, md_mm_movemask_ps(md_mm_loadu_ps(f)));
    }
}

UTEST(simd, select) {
    const float a[8] = { 1, 2, 3, 4, 5, 6, 7, 8 };
    const float b[8] = { -1, -2, -3, -4, -5, -6, -7, -8 };
    const float k[8] = { 0, 1, 0, 1, 1, 0, 0, 1 };
    v4_t s4 = { .vec = md_mm_select_ps(md_mm_loadu_ps(a), md_mm_loadu_ps(b), md_mm_cmpgt_ps(md_mm_loadu_ps(k), md_mm_setzero_ps())) };
    v8_t s8 = { .vec = md_mm256_select_ps(md_mm256_loadu_ps(a), md_mm256_loadu_ps(b), md_mm256_cmpgt_ps(md_mm256_loadu_ps(k), md_mm256_setzero_ps())) };
    for (int i = 0; i < 8; ++i) {
        if (i < 4) EXPECT_EQ(k[i] > 0 ? b[i] : a[i], s4.val[i]);
        EXPECT_EQ(k[i] > 0 ? b[i] : a[i], s8.val[i]);
    }
}

UTEST(simd, neg) {
    v4_t r = { .vec = md_mm_neg_ps(md_mm_set_ps(-0.0f, 0.0f, -2.0f, 3.0f)) };
    EXPECT_EQ(-3.0f, r.val[0]);
    EXPECT_EQ( 2.0f, r.val[1]);
    // By the bits: signbit() is folded to x < 0 under -ffast-math
    EXPECT_EQ(0x80000000u, f32_to_bits(r.val[2]));
    EXPECT_EQ(0x00000000u, f32_to_bits(r.val[3]));
    v8_t r8 = { .vec = md_mm256_neg_ps(md_mm256_set1_ps(-1.5f)) };
    for (int i = 0; i < 8; ++i) EXPECT_EQ(1.5f, r8.val[i]);
}

// Truncation, and rounding to nearest even, for the lanes in range
UTEST(simd, convert) {
    const float f[8] = { 2.5f, 3.5f, -2.5f, -2.7f, 2.7f, 0.49f, -0.5f, 1.0e6f + 0.5f };
    const int trunc[8] = { 2, 3, -2, -2, 2, 0, 0, 1000000 };
    const int round[8] = { 2, 4, -2, -3, 3, 0, 0, 1000000 };
    v8i_t t8 = { .vec = md_mm256_cvttps_epi32(md_mm256_loadu_ps(f)) };
    v8i_t r8 = { .vec = md_mm256_cvtps_epi32(md_mm256_loadu_ps(f)) };
    v4i_t t4 = { .vec = md_mm_cvttps_epi32(md_mm_loadu_ps(f)) };
    v4i_t r4 = { .vec = md_mm_cvtps_epi32(md_mm_loadu_ps(f)) };
    for (int i = 0; i < 8; ++i) {
        EXPECT_EQ(trunc[i], t8.val[i]);
        EXPECT_EQ(round[i], r8.val[i]);
        if (i < 4) {
            EXPECT_EQ(trunc[i], t4.val[i]);
            EXPECT_EQ(round[i], r4.val[i]);
        }
    }
}

// At least as accurate as the x86 estimate, 1.5 * 2^-12 relative, on every target
UTEST(simd, rsqrt) {
    float worst = 0;
    for (int i = 0; i < 4096; ++i) {
        const float x = ldexpf(1.0f + (float)i / 4096.0f, (i % 40) - 20);
        v4_t r = { .vec = md_mm_rsqrt_ps(md_mm_set1_ps(x)) };
        const double ref = 1.0 / sqrt((double)x);
        worst = MD_MAX(worst, (float)(fabs(r.val[0] - ref) / ref));
    }
    EXPECT_LT(worst, 1.5f / 4096.0f);
}

// sin and cos against the double precision library, and the four and eight lane forms against each other
UTEST(simd, sincos_accuracy) {
    double worst = 0;
    for (int i = -4000; i <= 4000; ++i) {
        const float x = (float)i * 0.0251f;
        v4_t s4, c4;
        v8_t s8, c8;
        md_mm_sincos_ps(md_mm_set1_ps(x), &s4.vec, &c4.vec);
        md_mm256_sincos_ps(md_mm256_set1_ps(x), &s8.vec, &c8.vec);
        worst = MD_MAX(worst, fabs(s4.val[0] - sin((double)x)));
        worst = MD_MAX(worst, fabs(c4.val[0] - cos((double)x)));
        EXPECT_EQ(s4.val[0], s8.val[7]);
        EXPECT_EQ(c4.val[0], c8.val[7]);
    }
    EXPECT_LT(worst, 2.0e-7);
}

UTEST(simd, exp_accuracy) {
    double worst = 0;
    for (int i = -8000; i <= 8000; ++i) {
        const float x = (float)i * 0.01f;
        v4_t e4 = { .vec = md_mm_exp_ps(md_mm_set1_ps(x)) };
        v8_t e8 = { .vec = md_mm256_exp_ps(md_mm256_set1_ps(x)) };
        const double ref = exp((double)x);
        worst = MD_MAX(worst, fabs(e4.val[0] - ref) / ref);
        EXPECT_EQ(e4.val[0], e8.val[3]);
    }
    EXPECT_LT(worst, 3.0e-7);
}

UTEST(simd, deperiodize) {
    // A period of 0 leaves the coordinate as it is
    v4_t r = { .vec = md_mm_deperiodize_ps(md_mm_set_ps(9.0f, 9.0f, -9.0f, 9.0f), md_mm_set1_ps(1.0f), md_mm_set_ps(0.0f, 10.0f, 10.0f, 4.0f)) };
    EXPECT_NEAR( 1.0f, r.val[0], 1.0e-6f);
    EXPECT_NEAR( 1.0f, r.val[1], 1.0e-6f);
    EXPECT_NEAR(-1.0f, r.val[2], 1.0e-6f);
    EXPECT_EQ(9.0f, r.val[3]);
}

// The strided unpack: x, y and z of four (eight) records of 16 bytes
UTEST(simd, unpack_xyz_strided) {
    float xyzw[32];
    for (int i = 0; i < 32; ++i) xyzw[i] = (float)i;
    md_128 x, y, z;
    md_mm_unpack_xyz_ps(&x, &y, &z, xyzw, 4 * sizeof(float));
    v4_t ox = { .vec = x }, oy = { .vec = y }, oz = { .vec = z };
    for (int i = 0; i < 4; ++i) {
        EXPECT_EQ((float)(4 * i + 0), ox.val[i]);
        EXPECT_EQ((float)(4 * i + 1), oy.val[i]);
        EXPECT_EQ((float)(4 * i + 2), oz.val[i]);
    }
    md_256 x8, y8, z8, w8;
    md_mm256_unpack_xyzw_ps(&x8, &y8, &z8, &w8, xyzw, 4 * sizeof(float));
    v8_t ow = { .vec = w8 };
    for (int i = 0; i < 8; ++i) EXPECT_EQ((float)(4 * i + 3), ow.val[i]);
}
