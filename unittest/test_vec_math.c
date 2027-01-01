#include "utest.h"

#include <core/md_vec_math.h>

// The batch forms against the single vector products, on 17 atoms so both the eight wide path and
// the scalar tail are covered, out of place and in place.
UTEST(vec_math, mat3) {
	md_float3x3_t M = {
		1,2,3,
		4,3,2,
		3,4,1,
	};

	md_float3_t xyz[17], out[17];
	for (int i = 0; i < 17; ++i) xyz[i] = md_float3_set(1.0f + i, 2.0f - 0.5f * i, 0.25f * i);

	md_float3x3_batch_transform(out, xyz, 17, M);
	for (int i = 0; i < 17; ++i) {
		const md_float3_t r = md_float3x3_mul_float3(M, xyz[i]);
		EXPECT_NEAR(r.x, out[i].x, 1.0e-4f);
		EXPECT_NEAR(r.y, out[i].y, 1.0e-4f);
		EXPECT_NEAR(r.z, out[i].z, 1.0e-4f);
	}
	md_float3x3_batch_transform_inplace(xyz, 17, M);
	for (int i = 0; i < 17; ++i) {
		EXPECT_EQ(out[i].x, xyz[i].x);
		EXPECT_EQ(out[i].y, xyz[i].y);
		EXPECT_EQ(out[i].z, xyz[i].z);
	}

	md_float3_t one = {1,1,1};
	one = md_float3x3_mul_float3(M, one);
	EXPECT_EQ(8, one.x);
	EXPECT_EQ(9, one.y);
	EXPECT_EQ(6, one.z);
}

UTEST(vec_math, mat4) {
	md_float4x4_t M = {
		1,2,3,4,
		4,3,2,1,
		3,4,1,2,
		4,3,2,1,
	};

	md_float3_t xyz[17], out[17];
	for (int i = 0; i < 17; ++i) xyz[i] = md_float3_set(1.0f + i, 2.0f - 0.5f * i, 0.25f * i);

	md_float4x4_batch_transform(out, xyz, 1.0f, 17, M);
	for (int i = 0; i < 17; ++i) {
		const md_float4_t r = md_float4x4_mul_float4(M, md_float4_from_float3(xyz[i], 1.0f));
		EXPECT_NEAR(r.x, out[i].x, 1.0e-4f);
		EXPECT_NEAR(r.y, out[i].y, 1.0e-4f);
		EXPECT_NEAR(r.z, out[i].z, 1.0e-4f);
	}
	md_float4x4_batch_transform_inplace(xyz, 1.0f, 17, M);
	for (int i = 0; i < 17; ++i) {
		EXPECT_EQ(out[i].x, xyz[i].x);
		EXPECT_EQ(out[i].y, xyz[i].y);
		EXPECT_EQ(out[i].z, xyz[i].z);
	}
}

UTEST(vec_math, translate) {
	md_float3_t xyz[19], out[19];
	for (int i = 0; i < 19; ++i) xyz[i] = md_float3_set((float)i, 100.0f + i, -3.0f * i);
	const md_float3_t t = {0.5f, -2.0f, 7.0f};
	md_float3_batch_translate(out, xyz, 19, t);
	for (int i = 0; i < 19; ++i) {
		EXPECT_EQ(xyz[i].x + t.x, out[i].x);
		EXPECT_EQ(xyz[i].y + t.y, out[i].y);
		EXPECT_EQ(xyz[i].z + t.z, out[i].z);
	}
	md_float3_batch_translate_inplace(xyz, 19, t);
	for (int i = 0; i < 19; ++i) {
		EXPECT_EQ(out[i].x, xyz[i].x);
		EXPECT_EQ(out[i].y, xyz[i].y);
		EXPECT_EQ(out[i].z, xyz[i].z);
	}
}

// md_float4x3_t is THREE columns of four rows. The product combines those three columns using v.x, v.y
// and v.z only: v.w takes no part, and there is no fourth column to reach for. The scalar fallback
// used to read M.elem[3][..], which is past the end of the struct, so this pins whichever path the
// build selects to the same reference computation.
UTEST(vec_math, md_float4x3_mul_float4) {
	md_float4x3_t M;
	M.col[0] = md_float4_set( 1.0f,  2.0f,  3.0f,  4.0f);
	M.col[1] = md_float4_set( 5.0f,  6.0f,  7.0f,  8.0f);
	M.col[2] = md_float4_set( 9.0f, 10.0f, 11.0f, 12.0f);   // a non zero w row, so a path that drops it is caught

	const md_float4_t v = md_float4_set(0.5f, -1.5f, 2.0f, 1000.0f);   // v.w is large on purpose: it must not leak in
	const md_float4_t r = md_float4x3_mul_float4(M, v);

	for (int row = 0; row < 4; ++row) {
		const float expect = M.elem[0][row] * v.x + M.elem[1][row] * v.y + M.elem[2][row] * v.z;
		EXPECT_NEAR(r.elem[row], expect, 1.0e-5f);
	}

	// changing v.w must change nothing at all
	const md_float4_t r2 = md_float4x3_mul_float4(M, md_float4_set(v.x, v.y, v.z, -7.0f));
	for (int row = 0; row < 4; ++row) {
		EXPECT_NEAR(r2.elem[row], r.elem[row], 1.0e-6f);
	}

	// built from a mat3, it has to agree with md_float3x3_mul_float3 on xyz and leave w at zero
	md_float3x3_t A = {
		1,2,3,
		4,5,6,
		7,8,9,
	};
	const md_float4x3_t B = md_float4x3_from_float3x3(A);
	const md_float3_t   e = md_float3x3_mul_float3(A, md_float3_set(v.x, v.y, v.z));
	const md_float4_t   g = md_float4x3_mul_float4(B, v);
	EXPECT_NEAR(g.x, e.x, 1.0e-5f);
	EXPECT_NEAR(g.y, e.y, 1.0e-5f);
	EXPECT_NEAR(g.z, e.z, 1.0e-5f);
	EXPECT_NEAR(g.w, 0.0f, 1.0e-6f);
}

// md_float4_cross is the cross product of the xyz, as md_float3_cross gives it, whatever the w of its operands, and its own w is
// exactly 0: a w that is not representable as a product (1/3) would leave the rounding of a.w * b.w there were it not
// cleared, and md_float4_dot and md_float4_length take w into account.
UTEST(vec_math, md_float4_cross) {
	const md_float3_t a3[4] = { {1, 0, 0}, {0.3f, -1.7f, 2.5f}, {-4.0f, 0.125f, 9.0f}, {1.0e-3f, 2.0e3f, -7.0f} };
	const md_float3_t b3[4] = { {0, 1, 0}, {2.2f, 0.4f, -1.1f}, {3.5f, -6.0f, 0.75f}, {5.0f, -1.0e-2f, 3.0e2f} };
	const float  w[3]  = { 0.0f, 1.0f, 1.0f / 3.0f };
	for (int i = 0; i < 4; ++i) {
		const md_float3_t e = md_float3_cross(a3[i], b3[i]);
		const float tol = 1.0e-6f * (1.0f + md_float3_length(a3[i]) * md_float3_length(b3[i]));
		for (int k = 0; k < 3; ++k) {
			const md_float4_t c = md_float4_cross(md_float4_from_float3(a3[i], w[k]), md_float4_from_float3(b3[i], -w[k] * 7.0f));
			EXPECT_NEAR(c.x, e.x, tol);
			EXPECT_NEAR(c.y, e.y, tol);
			EXPECT_NEAR(c.z, e.z, tol);
			EXPECT_EQ(0.0f, c.w);
		}
	}
	// Right handed: x cross y is z
	const md_float4_t z = md_float4_cross(md_float4_set(1, 0, 0, 0), md_float4_set(0, 1, 0, 0));
	EXPECT_EQ(0.0f, z.x);
	EXPECT_EQ(0.0f, z.y);
	EXPECT_EQ(1.0f, z.z);
}

static double rand_pm1(uint32_t* state) {
    *state = *state * 1664525u + 1013904223u;
    return (double)(*state >> 8) / 16777216.0 * 2.0 - 1.0;
}

static double float3x3_det(md_float3x3_t m) {
    const md_float3_t c = md_float3_cross(m.col[0], m.col[1]);
    return (double)c.x * m.col[2].x + (double)c.y * m.col[2].y + (double)c.z * m.col[2].z;
}

// How far the columns are from perpendicular and of length 1
static double float3x3_not_orthonormal(md_float3x3_t m) {
    double worst = 0.0;
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
        double d = 0.0;
        for (int k = 0; k < 3; ++k) d += (double)m.elem[i][k] * m.elem[j][k];
        worst = MD_MAX(worst, fabs(d - (i == j ? 1.0 : 0.0)));
    }
    return worst;
}

// The principal axes of points whose spread differs by up to a factor of a thousand between them: each is an eigenvector of the
// covariance, to what single precision holds, whatever its value. They are a rotation, in order, and point the way they should.
UTEST(vec_math, eigen_of_covariances) {
    uint32_t state = 4711u;
    double residual = 0.0, orthonormal = 0.0;
    int left_handed = 0, unordered = 0, other_way = 0;
    for (int it = 0; it < 5000; ++it) {
        const double spread[3] = {pow(10.0, rand_pm1(&state) * 1.5), pow(10.0, rand_pm1(&state) * 1.5), it % 7 ? pow(10.0, rand_pm1(&state) * 1.5) : 0.0};
        const md_quat_t q = md_quat_axis_angle(md_float3_normalize(md_float3_set((float)rand_pm1(&state), (float)rand_pm1(&state), 0.1f)), (float)rand_pm1(&state) * 3.0f);
        md_float3_t p[20], mean = {0};
        for (int i = 0; i < 20; ++i) {
            p[i] = md_quat_mul_float3(q, md_float3_set((float)(rand_pm1(&state) * spread[0]), (float)(rand_pm1(&state) * spread[1]), (float)(rand_pm1(&state) * spread[2])));
            mean = md_float3_add(mean, md_float3_mul1(p[i], 1.0f / 20.0f));
        }
        const md_float3x3_t M = md_float3x3_covariance_matrix(p, NULL, NULL, 20, mean);
        const md_float3x3_eigen_t E = md_float3x3_eigen(M);
        orthonormal = MD_MAX(orthonormal, float3x3_not_orthonormal(E.vectors));
        left_handed += float3x3_det(E.vectors) < 0.0;
        unordered   += !(E.values.x == 1.0f && E.values.x >= E.values.y && E.values.y >= E.values.z);

        double Mv[3][3], largest = 0.0;
        for (int k = 0; k < 3; ++k) for (int r = 0; r < 3; ++r) {
            Mv[k][r] = 0.0;
            for (int c = 0; c < 3; ++c) Mv[k][r] += (double)M.elem[c][r] * E.vectors.elem[k][c];
        }
        for (int r = 0; r < 3; ++r) largest += Mv[0][r] * E.vectors.elem[0][r];
        for (int k = 0; k < 3; ++k) for (int r = 0; r < 3; ++r) {
            residual = MD_MAX(residual, fabs(Mv[k][r] / largest - (double)E.values.elem[k] * E.vectors.elem[k][r]));
        }
        for (int k = 0; k < 2; ++k) {
            const md_float3_t v = E.vectors.col[k];
            const float lo = MD_MIN(v.x, MD_MIN(v.y, v.z)), hi = MD_MAX(v.x, MD_MAX(v.y, v.z));
            other_way += -lo > hi + 2.0e-3f;
        }
    }
    EXPECT_LT(residual, 2.0e-7);
    EXPECT_LT(orthonormal, 2.0e-7);
    EXPECT_EQ(0, left_handed);
    EXPECT_EQ(0, unordered);
    EXPECT_EQ(0, other_way);

    // Negative ones are in order too, and equal ones and none at all still give a rotation
    const md_float3x3_eigen_t N = md_float3x3_eigen((md_float3x3_t){ .elem = {{0, 1, 0}, {1, 0, 0}, {0, 0, 0}} });
    EXPECT_NEAR( 1.0f, N.values.x, 1.0e-6f);
    EXPECT_NEAR( 0.0f, N.values.y, 1.0e-6f);
    EXPECT_NEAR(-1.0f, N.values.z, 1.0e-6f);
    EXPECT_NEAR( 1.0,  float3x3_det(N.vectors), 1.0e-6);
    const md_float3x3_eigen_t I = md_float3x3_eigen(md_float3x3_ident());
    EXPECT_EQ(1.0f, I.values.z);
    EXPECT_EQ(1.0,  float3x3_det(I.vectors));
    const md_float3x3_eigen_t Z = md_float3x3_eigen((md_float3x3_t){0});
    EXPECT_EQ(0.0f, Z.values.x);
    EXPECT_EQ(1.0,  float3x3_det(Z.vectors));
}

// M = U diag(s) V^T of any matrix, those of a lower rank and those that mirror included
UTEST(vec_math, svd) {
    uint32_t state = 815u;
    double rebuilt = 0.0, orthonormal = 0.0;
    int not_rotations = 0, unordered = 0, wrong_sign = 0;
    for (int it = 0; it < 5000; ++it) {
        md_float3x3_t M;
        const double scale = pow(10.0, rand_pm1(&state) * 6.0);
        for (int i = 0; i < 9; ++i) M.elem[i / 3][i % 3] = (float)(rand_pm1(&state) * scale * pow(10.0, it % 2 ? rand_pm1(&state) * 2.0 : 0.0));
        const int rank = it % 5 == 0 ? it % 3 : 3;
        if (rank < 3) M.col[2] = md_float3_mul1(M.col[0], 0.5f);
        if (rank < 2) M.col[1] = md_float3_mul1(M.col[0], -2.0f);
        if (rank < 1) M = (md_float3x3_t){0};

        const md_float3x3_svd_t d = md_float3x3_svd(M);
        double largest = 1.0e-30;
        for (int i = 0; i < 9; ++i) largest = MD_MAX(largest, fabs((double)M.elem[i / 3][i % 3]));
        for (int c = 0; c < 3; ++c) for (int r = 0; r < 3; ++r) {
            double x = 0.0;
            for (int k = 0; k < 3; ++k) x += (double)d.U.elem[k][r] * d.s.elem[k] * d.V.elem[k][c];
            rebuilt = MD_MAX(rebuilt, fabs(x - M.elem[c][r]) / largest);
        }
        orthonormal    = MD_MAX(orthonormal, MD_MAX(float3x3_not_orthonormal(d.U), float3x3_not_orthonormal(d.V)));
        not_rotations += float3x3_det(d.U) < 0.0 || float3x3_det(d.V) < 0.0;
        unordered     += !(d.s.x >= d.s.y && d.s.y >= fabsf(d.s.z));
        double det = 0.0;
        for (int k = 0; k < 3; ++k) {
            const int a = (k + 1) % 3, b = (k + 2) % 3;
            det += (double)M.elem[0][k] * ((double)M.elem[1][a] * M.elem[2][b] - (double)M.elem[1][b] * M.elem[2][a]);
        }
        if (rank == 3) wrong_sign += (det < 0.0) != (d.s.z < 0.0f);
    }
    EXPECT_LT(rebuilt, 3.0e-7);
    EXPECT_LT(orthonormal, 2.0e-7);
    EXPECT_EQ(0, not_rotations);
    EXPECT_EQ(0, unordered);
    EXPECT_EQ(0, wrong_sign);
}

// The rotation of a cross covariance: exact for a set of points superposed on itself, however stretched the set is,
// and the rotation that was applied for a set against itself turned. In single precision it was off by up to 0.1 in an
// element here, which gave a stretched peptide fitted on itself an RMSD of 0.15 A.
UTEST(vec_math, extract_rotation_of_stretched_points) {
    uint32_t state = 12345u;
    #define NEXT() (state = state * 1664525u + 1013904223u, (double)(state >> 8) / 16777216.0 * 2.0 - 1.0)
    double worst_self = 0.0, worst_known = 0.0;
    for (int it = 0; it < 2000; ++it) {
        const int n = 5 + it % 40;
        // Spreads of up to a factor of a thousand between the axes
        const double sx = pow(10.0, NEXT() * 1.5), sy = pow(10.0, NEXT() * 1.5), sz = pow(10.0, NEXT() * 1.5);
        double ax = NEXT(), ay = NEXT(), az = NEXT();
        const double an = sqrt(ax * ax + ay * ay + az * az) + 1.0e-12, ang = NEXT() * 3.1;
        ax /= an; ay /= an; az /= an;
        const double c = cos(ang), s = sin(ang), t = 1.0 - c;
        const double Rk[3][3] = {{t * ax * ax + c,      t * ax * ay - s * az, t * ax * az + s * ay},
                                 {t * ax * ay + s * az, t * ay * ay + c,      t * ay * az - s * ax},
                                 {t * ax * az - s * ay, t * ay * az + s * ax, t * az * az + c}};
        double A[3][3] = {{0}}, As[3][3] = {{0}};
        for (int i = 0; i < n; ++i) {
            const double p[3] = {NEXT() * sx, NEXT() * sy, NEXT() * sz};
            double q[3];
            for (int a = 0; a < 3; ++a) q[a] = Rk[0][a] * p[0] + Rk[1][a] * p[1] + Rk[2][a] * p[2];   // q = Rk^T p, so Rk q = p
            for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) { A[a][b] += p[a] * q[b]; As[a][b] += p[a] * p[b]; }
        }
        md_float3x3_t C, Cs;
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) { C.elem[a][b] = (float)(A[a][b] / n); Cs.elem[a][b] = (float)(As[a][b] / n); }
        const md_float3x3_t R = md_float3x3_extract_rotation(C), I = md_float3x3_extract_rotation(Cs);
        for (int col = 0; col < 3; ++col) for (int row = 0; row < 3; ++row) {
            worst_known = MD_MAX(worst_known, fabs((double)R.elem[col][row] - Rk[row][col]));
            worst_self  = MD_MAX(worst_self,  fabs((double)I.elem[col][row] - (col == row ? 1.0 : 0.0)));
        }
    }
    #undef NEXT
    EXPECT_LT(worst_self, 1.0e-6);
    EXPECT_LT(worst_known, 2.0e-4);     // what the covariance, held in single precision, allows
    // Nothing to fit: the identity
    const md_float3x3_t Z = md_float3x3_extract_rotation((md_float3x3_t){0});
    EXPECT_NEAR(1.0f, Z.elem[0][0], 1.0e-6f);
    EXPECT_NEAR(0.0f, Z.elem[0][1], 1.0e-6f);
}

// q and -q are one orientation: between two of them it goes the short way for either sign, half way at t = 0.5
UTEST(vec_math, quat_nlerp_goes_the_short_way_whatever_the_signs) {
    const md_float3_t axis = md_float3_normalize(md_float3_set(0.3f, 1.0f, 0.2f));
    const md_quat_t a   = md_quat_axis_angle(axis, 1.0f);
    const md_quat_t b   = md_quat_axis_angle(axis, 1.7f);
    const md_quat_t mid = md_quat_axis_angle(axis, 1.35f);
    for (int s = -1; s <= 1; s += 2) {
        const md_quat_t c = md_quat_mul1(b, (float)s);
        EXPECT_NEAR(1.0f, fabsf(md_quat_dot(md_quat_nlerp(a, c, 0.0f), a)),   1.0e-6f);
        EXPECT_NEAR(1.0f, fabsf(md_quat_dot(md_quat_nlerp(a, c, 0.5f), mid)), 1.0e-6f);
        EXPECT_NEAR(1.0f, fabsf(md_quat_dot(md_quat_nlerp(a, c, 1.0f), b)),   1.0e-6f);
    }
}
