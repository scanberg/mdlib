#include <core/md_vec_math.h>

// ### DECOMPOSITIONS OF SMALL MATRICES ###
//
// By Jacobi rotations, in double precision: slow for large matrices, and the most accurate there is for small ones. What an
// elongated molecule's covariance has are eigenvalues of very different magnitude, and each comes out to its own precision.

// The turn that takes the off diagonal element apq of a symmetric matrix to zero, by at most 45 degrees
static inline void jacobi_rotation(double* c, double* s, double app, double aqq, double apq) {
    const double theta = (aqq - app) / (2.0 * apq);
    const double t = (theta >= 0.0 ? 1.0 : -1.0) / (fabs(theta) + sqrt(theta * theta + 1.0));
    *c = 1.0 / sqrt(t * t + 1.0);
    *s = t * *c;
}

// The eigenvalues of a symmetric n x n matrix a, which are left on its diagonal, and its eigenvectors, the columns of v, which
// is a rotation. n is at most 4.
static void jacobi_symmetric(double a[4][4], double v[4][4], int n) {
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) v[i][j] = (i == j) ? 1.0 : 0.0;
    }
    for (int sweep = 0; sweep < 32; ++sweep) {
        double off = 0.0, diag = 0.0;
        for (int i = 0; i < n; ++i) {
            diag += a[i][i] * a[i][i];
            for (int j = i + 1; j < n; ++j) off += a[i][j] * a[i][j];
        }
        if (off <= 1.0e-30 * diag || off == 0.0) break;
        for (int p = 0; p < n - 1; ++p) {
            for (int q = p + 1; q < n; ++q) {
                if (a[p][q] == 0.0) continue;
                double c, s;
                jacobi_rotation(&c, &s, a[p][p], a[q][q], a[p][q]);
                for (int k = 0; k < n; ++k) {       // columns p and q
                    const double akp = a[k][p], akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for (int k = 0; k < n; ++k) {       // rows p and q
                    const double apk = a[p][k], aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for (int k = 0; k < n; ++k) {
                    const double vkp = v[k][p], vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
}

static inline double dot3(const double a[3], const double b[3]) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

// Column i changes place with column j of a matrix held by columns, one of them negated: a rotation is still one
static inline void swap_columns(double m[3][3], int i, int j) {
    for (int k = 0; k < 3; ++k) {
        const double t = m[i][k];
        m[i][k] = m[j][k];
        m[j][k] = -t;
    }
}

// A unit vector perpendicular to the unit vector u
static inline void perpendicular3(double out[3], const double u[3]) {
    int k = 0;      // The axis that u is the least along
    for (int i = 1; i < 3; ++i) if (fabs(u[i]) < fabs(u[k])) k = i;
    for (int i = 0; i < 3; ++i) out[i] = (i == k ? 1.0 : 0.0) - u[k] * u[i];
    const double len = sqrt(dot3(out, out));
    for (int i = 0; i < 3; ++i) out[i] /= len;
}

static inline md_float3x3_t float3x3_from_columns(const double m[3][3]) {
    md_float3x3_t out;
    for (int c = 0; c < 3; ++c) {
        for (int r = 0; r < 3; ++r) out.elem[c][r] = (float)m[c][r];
    }
    return out;
}

// One sided Jacobi: V is turned until the columns of M V are perpendicular to each other, which are then those of U times the
// singular values. M^T M, whose eigenvectors V has, is not formed: that would square the values, and lose the small ones.
md_float3x3_svd_t md_float3x3_svd(md_float3x3_t M) {
    double b[3][3], v[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};    // By columns
    for (int c = 0; c < 3; ++c) {
        for (int r = 0; r < 3; ++r) b[c][r] = (double)M.elem[c][r];
    }
    bool turned = true;
    for (int sweep = 0; sweep < 32 && turned; ++sweep) {
        turned = false;
        for (int p = 0; p < 2; ++p) {
            for (int q = p + 1; q < 3; ++q) {
                const double pp = dot3(b[p], b[p]), qq = dot3(b[q], b[q]), pq = dot3(b[p], b[q]);
                if (fabs(pq) <= 1.0e-15 * sqrt(pp * qq)) continue;
                double c, s;
                jacobi_rotation(&c, &s, pp, qq, pq);
                for (int k = 0; k < 3; ++k) {
                    const double bp = b[p][k], bq = b[q][k], vp = v[p][k], vq = v[q][k];
                    b[p][k] = c * bp - s * bq;
                    b[q][k] = s * bp + c * bq;
                    v[p][k] = c * vp - s * vq;
                    v[q][k] = s * vp + c * vq;
                }
                turned = true;
            }
        }
    }
    static const int pairs[3][2] = {{0, 1}, {0, 2}, {1, 2}};
    for (int i = 0; i < 3; ++i) {
        const int p = pairs[i][0], q = pairs[i][1];
        if (dot3(b[p], b[p]) < dot3(b[q], b[q])) {
            swap_columns(b, p, q);
            swap_columns(v, p, q);
        }
    }

    // What a matrix of a lower rank leaves open is completed to a rotation
    double u[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    const double s0 = sqrt(dot3(b[0], b[0])), s1 = sqrt(dot3(b[1], b[1]));
    if (s0 > 0.0) {
        for (int k = 0; k < 3; ++k) u[0][k] = b[0][k] / s0;
        if (s1 > 0.0) {
            for (int k = 0; k < 3; ++k) u[1][k] = b[1][k] / s1;
        } else {
            perpendicular3(u[1], u[0]);
        }
        u[2][0] = u[0][1] * u[1][2] - u[0][2] * u[1][1];
        u[2][1] = u[0][2] * u[1][0] - u[0][0] * u[1][2];
        u[2][2] = u[0][0] * u[1][1] - u[0][1] * u[1][0];
    }
    return (md_float3x3_svd_t) {
        .U = float3x3_from_columns(u),
        .V = float3x3_from_columns(v),
        .s = {(float)s0, (float)s1, (float)dot3(b[2], u[2])},
    };
}

md_float3x3_eigen_t md_float3x3_eigen(md_float3x3_t M) {
    double a[4][4] = {{0}}, v[4][4];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) a[i][j] = 0.5 * ((double)M.elem[i][j] + (double)M.elem[j][i]);
    }
    jacobi_symmetric(a, v, 3);

    double val[3], vec[3][3], largest = 0.0;    // By columns
    for (int i = 0; i < 3; ++i) {
        val[i] = a[i][i];
        largest = MD_MAX(largest, fabs(val[i]));
        for (int k = 0; k < 3; ++k) vec[i][k] = v[k][i];
    }
    static const int pairs[3][2] = {{0, 1}, {0, 2}, {1, 2}};
    for (int i = 0; i < 3; ++i) {
        const int p = pairs[i][0], q = pairs[i][1];
        if (val[p] < val[q]) {
            const double t = val[p];
            val[p] = val[q];
            val[q] = t;
            swap_columns(vec, p, q);
        }
    }
    // Which way they point: along the axis that they are the most along, the first such where that is nearly as much along another
    for (int i = 0; i < 2; ++i) {
        int k = 0;
        for (int j = 1; j < 3; ++j) if (fabs(vec[i][j]) > fabs(vec[i][k]) + 1.0e-3) k = j;
        if (vec[i][k] < 0.0) {
            for (int j = 0; j < 3; ++j) {
                vec[i][j] = -vec[i][j];
                vec[2][j] = -vec[2][j];
            }
        }
    }

    md_float3x3_eigen_t res = { .vectors = float3x3_from_columns(vec) };
    for (int i = 0; i < 3; ++i) res.values.elem[i] = largest > 0.0 ? (float)(val[i] / largest) : 0.0f;
    return res;
}

md_float3x3_t md_float3x3_covariance_matrix(const md_float3_t* in_xyz, const float* in_w, const int32_t* in_idx, size_t count, md_float3_t in_mean) {   
    // The covariance matrix is symmetric, so we only need to compute the upper triangular part
    double A[3][3] = {0};
    double w_sum = 0.0;

    if (in_idx) {
        for (size_t i = 0; i < count; i++) {
            const int32_t idx = in_idx[i];
            const float x = in_xyz[idx].x - in_mean.x;
            const float y = in_xyz[idx].y - in_mean.y;
            const float z = in_xyz[idx].z - in_mean.z;
            const float w = in_w ? in_w[idx] : 1.0f;

            A[0][0] += w * x * x;
            A[0][1] += w * x * y;
            A[0][2] += w * x * z;
            A[1][0] += w * y * x;
            A[1][1] += w * y * y;
            A[1][2] += w * y * z;
            A[2][0] += w * z * x;
            A[2][1] += w * z * y;
            A[2][2] += w * z * z;
            w_sum += w;
        }
    } else {
        for (size_t i = 0; i < count; i++) {
            const float x = in_xyz[i].x - in_mean.x;
            const float y = in_xyz[i].y - in_mean.y;
            const float z = in_xyz[i].z - in_mean.z;
            const float w = in_w ? in_w[i] : 1.0f;

            A[0][0] += w * x * x;
            A[0][1] += w * x * y;
            A[0][2] += w * x * z;
            A[1][0] += w * y * x;
            A[1][1] += w * y * y;
            A[1][2] += w * y * z;
            A[2][0] += w * z * x;
            A[2][1] += w * z * y;
            A[2][2] += w * z * z;
            w_sum += w;
        }
    }

    for (size_t i = 0; i < 3; i++) {
        for (size_t j = 0; j < 3; j++) {
            A[i][j] /= w_sum;
        }
    }

    return (md_float3x3_t) {
        (float)A[0][0], (float)A[0][1], (float)A[0][2],
        (float)A[1][0], (float)A[1][1], (float)A[1][2],
        (float)A[2][0], (float)A[2][1], (float)A[2][2],
    };
}

md_float3x3_t md_float3x3_covariance_matrix_float4(const md_float4_t* in_xyzw, const int32_t* in_idx, size_t count, md_float3_t com) {
    // The covariance matrix is symmetric, so we only need to compute the upper triangular part
    double A[3][3] = {0};
    double w_sum = 0.0;

    if (in_idx) {
        for (size_t i = 0; i < count; i++) {
            const int32_t idx = in_idx[i];
            const float x = in_xyzw[idx].x - com.x;
            const float y = in_xyzw[idx].y - com.y;
            const float z = in_xyzw[idx].z - com.z;
            const float w = in_xyzw[idx].w;

            A[0][0] += w * x * x;
            A[0][1] += w * x * y;
            A[0][2] += w * x * z;
            A[1][0] += w * y * x;
            A[1][1] += w * y * y;
            A[1][2] += w * y * z;
            A[2][0] += w * z * x;
            A[2][1] += w * z * y;
            A[2][2] += w * z * z;
            w_sum += w;
        }
    } else {
        for (size_t i = 0; i < count; i++) {
            const float x = in_xyzw[i].x - com.x;
            const float y = in_xyzw[i].y - com.y;
            const float z = in_xyzw[i].z - com.z;
            const float w = in_xyzw[i].w;

            A[0][0] += w * x * x;
            A[0][1] += w * x * y;
            A[0][2] += w * x * z;
            A[1][0] += w * y * x;
            A[1][1] += w * y * y;
            A[1][2] += w * y * z;
            A[2][0] += w * z * x;
            A[2][1] += w * z * y;
            A[2][2] += w * z * z;
            w_sum += w;
        }
    }

    for (size_t i = 0; i < 3; i++) {
    	for (size_t j = 0; j < 3; j++) {
            A[i][j] /= w_sum;
        }
    }

    return (md_float3x3_t) {
        (float)A[0][0], (float)A[0][1], (float)A[0][2],
        (float)A[1][0], (float)A[1][1], (float)A[1][2],
        (float)A[2][0], (float)A[2][1], (float)A[2][2],
    };
}

md_float3x3_t md_float3x3_cross_covariance_matrix(const md_float3_t* const in_xyz[2], const float* const in_w[2], const int32_t* const in_idx[2], size_t count, const md_float3_t com[2]) {
    double A[3][3] = {0};
    double w_sum = 0.0;

    if (in_idx) {
        MD_ASSERT(in_idx[0]);
        MD_ASSERT(in_idx[1]);
        for (size_t i = 0; i < count; i++) {
            const int32_t i0 = in_idx[0][i];
            const int32_t i1 = in_idx[1][i];
            const float px = in_xyz[0][i0].x - com[0].x;
            const float py = in_xyz[0][i0].y - com[0].y;
            const float pz = in_xyz[0][i0].z - com[0].z;

            const float qx = in_xyz[1][i1].x - com[1].x;
            const float qy = in_xyz[1][i1].y - com[1].y;
            const float qz = in_xyz[1][i1].z - com[1].z;

            const float w = in_w ? (in_w[0][i0] + in_w[1][i1]) * 0.5f : 1.0f;

            A[0][0] += w * px * qx;
            A[0][1] += w * px * qy;
            A[0][2] += w * px * qz;
            A[1][0] += w * py * qx;
            A[1][1] += w * py * qy;
            A[1][2] += w * py * qz;
            A[2][0] += w * pz * qx;
            A[2][1] += w * pz * qy;
            A[2][2] += w * pz * qz;
            w_sum += w;
        }
    } else {
        // A native vector of atoms of each set at a time, split into x, y and z: every entry pairs one axis of
        // the first with one of the second. The weight goes on the first factor.
        size_t i = 0;
        md_xv acc[3][3];
        for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) acc[r][c] = md_xv_setzero_ps();
        md_xv acc_w = md_xv_setzero_ps();
        const md_xv c0[3] = { md_xv_set1_ps(com[0].x), md_xv_set1_ps(com[0].y), md_xv_set1_ps(com[0].z) };
        const md_xv c1[3] = { md_xv_set1_ps(com[1].x), md_xv_set1_ps(com[1].y), md_xv_set1_ps(com[1].z) };
        for (; i + MD_XV_WIDTH <= count; i += MD_XV_WIDTH) {
            md_xv p[3], q[3];
            md_xv_load_xyz_packed_ps(&p[0], &p[1], &p[2], (const float*)(in_xyz[0] + i));
            md_xv_load_xyz_packed_ps(&q[0], &q[1], &q[2], (const float*)(in_xyz[1] + i));
            md_xv w = md_xv_set1_ps(1.0f);
            if (in_w) {
                w = md_xv_mul_ps(md_xv_add_ps(md_xv_loadu_ps(in_w[0] + i), md_xv_loadu_ps(in_w[1] + i)), md_xv_set1_ps(0.5f));
            }
            acc_w = md_xv_add_ps(acc_w, w);
            for (int k = 0; k < 3; ++k) {
                p[k] = md_xv_mul_ps(md_xv_sub_ps(p[k], c0[k]), w);
                q[k] = md_xv_sub_ps(q[k], c1[k]);
            }
            for (int r = 0; r < 3; ++r) {
                for (int c = 0; c < 3; ++c) {
                    acc[r][c] = md_xv_fmadd_ps(p[r], q[c], acc[r][c]);
                }
            }
        }
        for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) A[r][c] += md_xv_reduce_add_ps(acc[r][c]);
        w_sum += md_xv_reduce_add_ps(acc_w);

        for (; i < count; i++) {
            const float px = in_xyz[0][i].x - com[0].x;
            const float py = in_xyz[0][i].y - com[0].y;
            const float pz = in_xyz[0][i].z - com[0].z;

            const float qx = in_xyz[1][i].x - com[1].x;
            const float qy = in_xyz[1][i].y - com[1].y;
            const float qz = in_xyz[1][i].z - com[1].z;

            const float w = in_w ? (in_w[0][i] + in_w[1][i]) * 0.5f : 1.0f;

            A[0][0] += w * px * qx;
            A[0][1] += w * px * qy;
            A[0][2] += w * px * qz;
            A[1][0] += w * py * qx;
            A[1][1] += w * py * qy;
            A[1][2] += w * py * qz;
            A[2][0] += w * pz * qx;
            A[2][1] += w * pz * qy;
            A[2][2] += w * pz * qz;
            w_sum += w;
        }
    }

    for (size_t i = 0; i < 3; i++) {
        for (size_t j = 0; j < 3; j++) {
            A[i][j] /= w_sum;
        }
    }

    return (md_float3x3_t) {
        (float)A[0][0], (float)A[0][1], (float)A[0][2],
        (float)A[1][0], (float)A[1][1], (float)A[1][2],
        (float)A[2][0], (float)A[2][1], (float)A[2][2],
    };
}

md_float3x3_t md_float3x3_cross_covariance_matrix_raw_float4(const md_float4_t* const in_xyzw[2], size_t count) {
    double A[3][3] = {0};
    double w_sum = 0.0;

    for (size_t i = 0; i < count; ++i) {
        md_float4_t p = in_xyzw[0][i];
        md_float4_t q = in_xyzw[1][i];

        // The question here is how to combine the weights.
        // For now we just take the average.
        // This should be equivalent to the other case where the weights for both sets are equal.
        const float w = (p.w + q.w) * 0.5f;

        A[0][0] += w * p.x * q.x;
        A[0][1] += w * p.x * q.y;
        A[0][2] += w * p.x * q.z;
        A[1][0] += w * p.y * q.x;
        A[1][1] += w * p.y * q.y;
        A[1][2] += w * p.y * q.z;
        A[2][0] += w * p.z * q.x;
        A[2][1] += w * p.z * q.y;
        A[2][2] += w * p.z * q.z;
        w_sum += w;
    }

    for (size_t i = 0; i < 3; i++) {
        for (size_t j = 0; j < 3; j++) {
            A[i][j] /= w_sum;
        }
    }

    return (md_float3x3_t) {
        (float)A[0][0], (float)A[0][1], (float)A[0][2],
        (float)A[1][0], (float)A[1][1], (float)A[1][2],
        (float)A[2][0], (float)A[2][1], (float)A[2][2],
    };
}

md_float3x3_t md_float3x3_cross_covariance_matrix_float4(const md_float4_t* const in_xyzw[2], const int32_t* const in_idx[2], size_t count, const md_float3_t com[2]) {
    double A[3][3] = {0};
    double w_sum = 0.0;
    const md_float4_t com0 = md_float4_from_float3(com[0], 0);
    const md_float4_t com1 = md_float4_from_float3(com[1], 0);

    if (in_idx) {
        MD_ASSERT(in_idx[0]);
        MD_ASSERT(in_idx[1]);
        for (size_t i = 0; i < count; ++i) {
            const int32_t i0 = in_idx[0][i];
            const int32_t i1 = in_idx[1][i];
            md_float4_t p = md_float4_sub(in_xyzw[0][i0], com0);
            md_float4_t q = md_float4_sub(in_xyzw[1][i1], com1);

            // The question here is how to combine the weights.
            // For now we just take the average.
            // This should be equivalent to the other case where the weights for both sets are equal.
            const float w = (p.w + q.w) * 0.5f;

            A[0][0] += w * p.x * q.x;
            A[0][1] += w * p.x * q.y;
            A[0][2] += w * p.x * q.z;
            A[1][0] += w * p.y * q.x;
            A[1][1] += w * p.y * q.y;
            A[1][2] += w * p.y * q.z;
            A[2][0] += w * p.z * q.x;
            A[2][1] += w * p.z * q.y;
            A[2][2] += w * p.z * q.z;
            w_sum += w;
        }
    } else {
        for (size_t i = 0; i < count; ++i) {
            md_float4_t p = md_float4_sub(in_xyzw[0][i], com0);
            md_float4_t q = md_float4_sub(in_xyzw[1][i], com1);

            // The question here is how to combine the weights.
            // For now we just take the average.
            // This should be equivalent to the other case where the weights for both sets are equal.
            const float w = (p.w + q.w) * 0.5f;

            A[0][0] += w * p.x * q.x;
            A[0][1] += w * p.x * q.y;
            A[0][2] += w * p.x * q.z;
            A[1][0] += w * p.y * q.x;
            A[1][1] += w * p.y * q.y;
            A[1][2] += w * p.y * q.z;
            A[2][0] += w * p.z * q.x;
            A[2][1] += w * p.z * q.y;
            A[2][2] += w * p.z * q.z;
            w_sum += w;
        }
    }

    for (size_t i = 0; i < 3; i++) {
        for (size_t j = 0; j < 3; j++) {
            A[i][j] /= w_sum;
        }
    }

    return (md_float3x3_t) {
        (float)A[0][0], (float)A[0][1], (float)A[0][2],
        (float)A[1][0], (float)A[1][1], (float)A[1][2],
        (float)A[2][0], (float)A[2][1], (float)A[2][2],
    };
}

// The rotation R that maximizes tr(R M): for M the cross covariance of two sets of points, sum of q p^T, the one that
// takes the points q onto the points p with the least squared deviation, and for any M the rotation of its polar
// decomposition, V D U^T of its singular value decomposition U S V^T, with D keeping it a proper rotation.
//
// Found as Horn's quaternion (Closed-form solution of absolute orientation using unit quaternions, 1987): the
// eigenvector of the largest eigenvalue of a symmetric 4 x 4 matrix built from M, computed in double precision. In single
// precision a set of points superposed on itself came back up to 0.15 A off where its covariance was far from isotropic,
// as a stretched peptide's is.
md_float3x3_t md_float3x3_extract_rotation(md_float3x3_t M) {
    // S[a][b] = sum of q_a p_b, the element of M in row a and column b
    double S[3][3];
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) S[a][b] = (double)M.elem[b][a];
    }
    double N[4][4] = {
        {S[0][0] + S[1][1] + S[2][2], S[1][2] - S[2][1],           S[2][0] - S[0][2],           S[0][1] - S[1][0]},
        {S[1][2] - S[2][1],           S[0][0] - S[1][1] - S[2][2], S[0][1] + S[1][0],           S[2][0] + S[0][2]},
        {S[2][0] - S[0][2],           S[0][1] + S[1][0],          -S[0][0] + S[1][1] - S[2][2], S[1][2] + S[2][1]},
        {S[0][1] - S[1][0],           S[2][0] + S[0][2],           S[1][2] + S[2][1],          -S[0][0] - S[1][1] + S[2][2]},
    };
    double V[4][4], q[4];
    jacobi_symmetric(N, V, 4);
    int best = 0;
    for (int i = 1; i < 4; ++i) if (N[i][i] > N[best][best]) best = i;
    for (int k = 0; k < 4; ++k) q[k] = V[k][best];
    const double len = sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
    if (!(len > 0.0) || !isfinite(len)) return md_float3x3_ident();
    const double w = q[0] / len, x = q[1] / len, y = q[2] / len, z = q[3] / len;
    // R[row][col], stored by columns
    const double R[3][3] = {
        {w * w + x * x - y * y - z * z, 2.0 * (x * y - w * z),         2.0 * (x * z + w * y)},
        {2.0 * (x * y + w * z),         w * w - x * x + y * y - z * z, 2.0 * (y * z - w * x)},
        {2.0 * (x * z - w * y),         2.0 * (y * z + w * x),         w * w - x * x - y * y + z * z},
    };
    md_float3x3_t out;
    for (int c = 0; c < 3; ++c) {
        for (int r = 0; r < 3; ++r) out.elem[c][r] = (float)R[r][c];
    }
    return out;
}

md_float3x3_t md_float3x3_orthonormalize(md_float3x3_t M) {
    M.col[0] = md_float3_normalize(M.col[0]);

    M.col[1] = md_float3_sub(M.col[1], md_float3_mul1(M.col[0], md_float3_dot(M.col[0], M.col[1])));
    M.col[1] = md_float3_normalize(M.col[1]);

    M.col[2] = md_float3_sub(M.col[2], md_float3_add(md_float3_mul1(M.col[0], md_float3_dot(M.col[0], M.col[2])), md_float3_mul1(M.col[1], md_float3_dot(M.col[1], M.col[2]))));
    M.col[2] = md_float3_normalize(M.col[2]);

    return M;
}

md_float3x3_t md_float3x3_optimal_rotation(const md_float3_t* const in_xyz[2], const float* const in_w[2], const int32_t* const in_idx[2], size_t count, const md_float3_t com[2]) {
    if (count < 1) {
        return md_float3x3_ident();
    }

    const md_float3x3_t cov_mat = md_float3x3_cross_covariance_matrix(in_xyz, in_w, in_idx, count, com);
    return md_float3x3_extract_rotation(cov_mat);
}

md_float3x3_t md_float3x3_optimal_rotation_float4(const md_float4_t* const in_xyzw[2], const int32_t* const in_idx[2], size_t count, const md_float3_t com[2]) {
    if (count < 1) {
		return md_float3x3_ident();
	}

	const md_float3x3_t cov_mat = md_float3x3_cross_covariance_matrix_float4(in_xyzw, in_idx, count, com);
	return md_float3x3_extract_rotation(cov_mat);
}

md_float4x4_t md_float4x4_inverse(md_float4x4_t M) {
    const float c00 = M.elem[2][2] * M.elem[3][3] - M.elem[3][2] * M.elem[2][3];
    const float c02 = M.elem[1][2] * M.elem[3][3] - M.elem[3][2] * M.elem[1][3];
    const float c03 = M.elem[1][2] * M.elem[2][3] - M.elem[2][2] * M.elem[1][3];

    const float c04 = M.elem[2][1] * M.elem[3][3] - M.elem[3][1] * M.elem[2][3];
    const float c06 = M.elem[1][1] * M.elem[3][3] - M.elem[3][1] * M.elem[1][3];
    const float c07 = M.elem[1][1] * M.elem[2][3] - M.elem[2][1] * M.elem[1][3];

    const float c08 = M.elem[2][1] * M.elem[3][2] - M.elem[3][1] * M.elem[2][2];
    const float c10 = M.elem[1][1] * M.elem[3][2] - M.elem[3][1] * M.elem[1][2];
    const float c11 = M.elem[1][1] * M.elem[2][2] - M.elem[2][1] * M.elem[1][2];

    const float c12 = M.elem[2][0] * M.elem[3][3] - M.elem[3][0] * M.elem[2][3];
    const float c14 = M.elem[1][0] * M.elem[3][3] - M.elem[3][0] * M.elem[1][3];
    const float c15 = M.elem[1][0] * M.elem[2][3] - M.elem[2][0] * M.elem[1][3];

    const float c16 = M.elem[2][0] * M.elem[3][2] - M.elem[3][0] * M.elem[2][2];
    const float c18 = M.elem[1][0] * M.elem[3][2] - M.elem[3][0] * M.elem[1][2];
    const float c19 = M.elem[1][0] * M.elem[2][2] - M.elem[2][0] * M.elem[1][2];

    const float c20 = M.elem[2][0] * M.elem[3][1] - M.elem[3][0] * M.elem[2][1];
    const float c22 = M.elem[1][0] * M.elem[3][1] - M.elem[3][0] * M.elem[1][1];
    const float c23 = M.elem[1][0] * M.elem[2][1] - M.elem[2][0] * M.elem[1][1];

    const md_float4_t f0 = {c00, c00, c02, c03};
    const md_float4_t f1 = {c04, c04, c06, c07};
    const md_float4_t f2 = {c08, c08, c10, c11};
    const md_float4_t f3 = {c12, c12, c14, c15};
    const md_float4_t f4 = {c16, c16, c18, c19};
    const md_float4_t f5 = {c20, c20, c22, c23};

    const md_float4_t v0 = {M.elem[1][0], M.elem[0][0], M.elem[0][0], M.elem[0][0]};
    const md_float4_t v1 = {M.elem[1][1], M.elem[0][1], M.elem[0][1], M.elem[0][1]};
    const md_float4_t v2 = {M.elem[1][2], M.elem[0][2], M.elem[0][2], M.elem[0][2]};
    const md_float4_t v3 = {M.elem[1][3], M.elem[0][3], M.elem[0][3], M.elem[0][3]};

    const md_float4_t i0 = md_float4_add(md_float4_sub(md_float4_mul(v1, f0), md_float4_mul(v2, f1)), md_float4_mul(v3, f2));
    const md_float4_t i1 = md_float4_add(md_float4_sub(md_float4_mul(v0, f0), md_float4_mul(v2, f3)), md_float4_mul(v3, f4));
    const md_float4_t i2 = md_float4_add(md_float4_sub(md_float4_mul(v0, f1), md_float4_mul(v1, f3)), md_float4_mul(v3, f5));
    const md_float4_t i3 = md_float4_add(md_float4_sub(md_float4_mul(v0, f2), md_float4_mul(v1, f4)), md_float4_mul(v2, f5));

    const md_float4_t sign_a = {+1, -1, +1, -1};
    const md_float4_t sign_b = {-1, +1, -1, +1};

    md_float4x4_t I = {0};
    I.col[0] = md_float4_mul(i0, sign_a);
    I.col[1] = md_float4_mul(i1, sign_b);
    I.col[2] = md_float4_mul(i2, sign_a);
    I.col[3] = md_float4_mul(i3, sign_b);

    const md_float4_t row0 = {I.elem[0][0], I.elem[1][0], I.elem[2][0], I.elem[3][0]};
    const md_float4_t dot0 = md_float4_mul(M.col[0], row0);

    return md_float4x4_mul1(I, 1.0f / (dot0.x + dot0.y + dot0.z + dot0.w));
}

md_float3_t md_float4x4_unproject(md_float3_t window_coords, md_float4x4_t inv_view_proj_mat, md_float4_t viewport) {
    md_float4_t tmp = md_float4_from_float3(window_coords, 1.f);
    tmp.x = (tmp.x - viewport.elem[0]) / viewport.elem[2];
    tmp.y = (tmp.y - viewport.elem[1]) / viewport.elem[3];
    tmp = md_float4_sub1(md_float4_mul1(tmp, 2.f), 1.f);

    md_float4_t obj = md_float4x4_mul_float4(inv_view_proj_mat, tmp);
    obj = md_float4_div1(obj, obj.w);

    return md_float3_from_float4(obj);
}

md_float4x4_t md_float4x4_look_at(md_float3_t look_from, md_float3_t look_at, md_float3_t look_up) {
    const md_float3_t f = md_float3_normalize(md_float3_sub(look_at, look_from));
    const md_float3_t s = md_float3_normalize(md_float3_cross(f, look_up));
    const md_float3_t u = md_float3_cross(s, f);
    const md_float4x4_t M = {
        s.x, u.x, -f.x, 0.0f,
        s.y, u.y, -f.y, 0.0f,
        s.z, u.z, -f.z, 0.0f,
        -md_float3_dot(s, look_from), -md_float3_dot(u, look_from), md_float3_dot(f, look_from), 1.0f,
    };
    return M;
}

md_float4x4_t md_float4x4_ortho(float l, float r, float b, float t, float n, float f) {
    md_float4x4_t M = {0};
    M.elem[0][0] = 2 / (r-l);
    M.elem[1][1] = 2 / (t-b);
    M.elem[2][2] = -2 / (f-n);
    M.elem[3][0] = -(r+l) / (r-l);
    M.elem[3][1] = -(t+b) / (t-b);
    M.elem[3][2] = -(f+n) / (f-n);
    M.elem[3][3] = 1;
    return M;
}

md_float4x4_t md_float4x4_ortho_inv(float l, float r, float b, float t, float n, float f) {
    md_float4x4_t M = {0};
    M.elem[0][0] = (r-l) / 2;
    M.elem[1][1] = (t-b) / 2;
    M.elem[2][2] = (n-f) / 2;
    M.elem[3][0] = (l+r) / 2;
    M.elem[3][1] = (b+t) / 2;
    M.elem[3][2] = -(n+f) / 2;
    M.elem[3][3] = 1;
    return M;
}

md_float4x4_t md_float4x4_ortho_2d(float l, float r, float b, float t) {
    md_float4x4_t M = {0};
    M.elem[0][0] = 2 / (r-l);
    M.elem[1][1] = 2 / (t-b);
    M.elem[2][2] = -1;
    M.elem[3][0] = -(r+l) / (r-l);
    M.elem[3][1] = -(t+b) / (t-b);
    M.elem[3][3] = 1;
    return M;
}

md_float4x4_t md_float4x4_ortho_2d_inv(float l, float r, float b, float t) {
    md_float4x4_t M = {0};
    M.elem[0][0] = (r-l) / 2;
    M.elem[1][1] = (t-b) / 2;
    M.elem[2][2] = -1;
    M.elem[3][0] = (l+r) / 2;
    M.elem[3][1] = (b+t) / 2;
    M.elem[3][3] = 1;
    return M;
}

// NOT 'near' and 'far': windef.h, which windows.h drags in, does '#define near' and
// '#define far' as empty macros for the old segmented-memory keywords, so parameters by
// those names preprocess away and leave a bare 'float,' in the list. It only shows up in
// builds whose include chain reaches that header, so it reads as an architecture problem
// and is not one.
md_float4x4_t md_float4x4_persp(float fovy, float aspect, float z_near, float z_far) {
    const float tan_half_fovy = tanf(fovy * 0.5f);
    md_float4x4_t M = {0};
    M.elem[0][0] = 1.0f / (aspect * tan_half_fovy);
    M.elem[1][1] = 1.0f / (tan_half_fovy);
    M.elem[2][2] = -(z_far + z_near) / (z_far - z_near);
    M.elem[2][3] = -1;
    M.elem[3][2] = -(2 * z_far * z_near) / (z_far - z_near);
    return M;
}

md_float4x4_t md_float4x4_persp_inv(float fovy, float aspect, float z_near, float z_far) {
    const float tan_half_fovy = tanf(fovy * 0.5f);
    md_float4x4_t M = {0};
    M.elem[0][0] = aspect * tan_half_fovy;
    M.elem[1][1] = tan_half_fovy;
    M.elem[2][3] = (z_near - z_far) / (2 * z_far * z_near);
    M.elem[3][2] = -1;
    M.elem[3][3] = (z_near + z_far) / (2 * z_far * z_near);
    return M;
}

md_float4x4_t md_float4x4_frustum(float l, float r, float b, float t, float n, float f) {
    md_float4x4_t M = {0};
    M.elem[0][0] = (2*n) / (r-l);
    M.elem[1][1] = (2*n) / (t-b);
    M.elem[2][0] = (r+l) / (r-l);
    M.elem[2][1] = (t+b) / (t-b);
    M.elem[2][2] = -(f+n) / (f-n);
    M.elem[2][3] = -1;
    M.elem[3][2] = -(2*n*f) / (f-n);
    return M;
}

md_float4x4_t md_float4x4_frustum_inv(float l, float r, float b, float t, float n, float f) {
    md_float4x4_t M = {0};
    M.elem[0][0] = (r-l) / (2*n);
    M.elem[1][1] = (t-b) / (2*n);
    M.elem[2][3] = (n-f) / (2*n*f);
    M.elem[3][0] = (l+r) / (2*n);
    M.elem[3][1] = (b+t) / (2*n);
    M.elem[3][2] = -1;
    M.elem[3][3] = (n+f) / (2*n*f);
    return M;
}

// Translation is the same for every atom, so packed coordinates need no split: 24 floats are eight
// atoms, and the translation repeats with them every three floats.
void md_float3_batch_translate(md_float3_t* out_xyz, const md_float3_t* in_xyz, size_t count, md_float3_t t) {
    const float* src = (const float*)in_xyz;
    float* dst = (float*)out_xyz;
    enum { N = 24 / MD_XV_WIDTH };
    float pattern[24];
    for (int k = 0; k < 24; ++k) pattern[k] = t.elem[k % 3];
    md_xv tv[N];
    for (int j = 0; j < N; ++j) tv[j] = md_xv_loadu_ps(pattern + j * MD_XV_WIDTH);

    size_t i = 0;
    for (; i + 8 <= count; i += 8) {
        for (int j = 0; j < N; ++j) {
            const md_xv v = md_xv_loadu_ps(src + i * 3 + j * MD_XV_WIDTH);
            md_xv_storeu_ps(dst + i * 3 + j * MD_XV_WIDTH, md_xv_add_ps(v, tv[j]));
        }
    }
    for (; i < count; i++) {
        out_xyz[i] = md_float3_add(in_xyz[i], t);
    }
}

void md_float3_batch_translate_inplace(md_float3_t* in_out_xyz, size_t count, md_float3_t translation) {
    md_float3_batch_translate(in_out_xyz, in_out_xyz, count, translation);
}

// A native vector of atoms at a time, split into x, y and z and packed again. In place is allowed:
// each group is read before it is written.
void md_float3x3_batch_transform(md_float3_t* out_xyz, const md_float3_t* in_xyz, size_t count, md_float3x3_t M) {
    const md_xv m11 = md_xv_set1_ps(M.elem[0][0]);
    const md_xv m12 = md_xv_set1_ps(M.elem[0][1]);
    const md_xv m13 = md_xv_set1_ps(M.elem[0][2]);

    const md_xv m21 = md_xv_set1_ps(M.elem[1][0]);
    const md_xv m22 = md_xv_set1_ps(M.elem[1][1]);
    const md_xv m23 = md_xv_set1_ps(M.elem[1][2]);

    const md_xv m31 = md_xv_set1_ps(M.elem[2][0]);
    const md_xv m32 = md_xv_set1_ps(M.elem[2][1]);
    const md_xv m33 = md_xv_set1_ps(M.elem[2][2]);

    size_t i = 0;
    for (; i + MD_XV_WIDTH <= count; i += MD_XV_WIDTH) {
        md_xv x, y, z;
        md_xv_load_xyz_packed_ps(&x, &y, &z, (const float*)(in_xyz + i));

        md_xv rx = md_xv_mul_ps(m11, x);
        md_xv ry = md_xv_mul_ps(m12, x);
        md_xv rz = md_xv_mul_ps(m13, x);

        rx = md_xv_fmadd_ps(m21, y, rx);
        ry = md_xv_fmadd_ps(m22, y, ry);
        rz = md_xv_fmadd_ps(m23, y, rz);

        rx = md_xv_fmadd_ps(m31, z, rx);
        ry = md_xv_fmadd_ps(m32, z, ry);
        rz = md_xv_fmadd_ps(m33, z, rz);

        md_xv_store_xyz_packed_ps((float*)(out_xyz + i), rx, ry, rz);
    }

    for (; i < count; i++) {
        const md_float3_t p = in_xyz[i];
        out_xyz[i] = (md_float3_t) {
            p.x * M.elem[0][0] + p.y * M.elem[1][0] + p.z * M.elem[2][0],
            p.x * M.elem[0][1] + p.y * M.elem[1][1] + p.z * M.elem[2][1],
            p.x * M.elem[0][2] + p.y * M.elem[1][2] + p.z * M.elem[2][2],
        };
    }
}

void md_float3x3_batch_transform_inplace(md_float3_t* in_out_xyz, size_t count, md_float3x3_t M) {
    md_float3x3_batch_transform(in_out_xyz, in_out_xyz, count, M);
}

void md_float4x4_batch_transform(md_float3_t* out_xyz, const md_float3_t* in_xyz, float w_comp, size_t count, md_float4x4_t M) {
    const md_xv m11 = md_xv_set1_ps(M.elem[0][0]);
    const md_xv m12 = md_xv_set1_ps(M.elem[0][1]);
    const md_xv m13 = md_xv_set1_ps(M.elem[0][2]);

    const md_xv m21 = md_xv_set1_ps(M.elem[1][0]);
    const md_xv m22 = md_xv_set1_ps(M.elem[1][1]);
    const md_xv m23 = md_xv_set1_ps(M.elem[1][2]);

    const md_xv m31 = md_xv_set1_ps(M.elem[2][0]);
    const md_xv m32 = md_xv_set1_ps(M.elem[2][1]);
    const md_xv m33 = md_xv_set1_ps(M.elem[2][2]);

    // The fourth row times w is the same for every atom
    const md_xv w  = md_xv_set1_ps(w_comp);
    const md_xv tx = md_xv_mul_ps(md_xv_set1_ps(M.elem[3][0]), w);
    const md_xv ty = md_xv_mul_ps(md_xv_set1_ps(M.elem[3][1]), w);
    const md_xv tz = md_xv_mul_ps(md_xv_set1_ps(M.elem[3][2]), w);

    size_t i = 0;
    for (; i + MD_XV_WIDTH <= count; i += MD_XV_WIDTH) {
        md_xv x, y, z;
        md_xv_load_xyz_packed_ps(&x, &y, &z, (const float*)(in_xyz + i));

        md_xv rx = md_xv_fmadd_ps(m11, x, tx);
        md_xv ry = md_xv_fmadd_ps(m12, x, ty);
        md_xv rz = md_xv_fmadd_ps(m13, x, tz);

        rx = md_xv_fmadd_ps(m21, y, rx);
        ry = md_xv_fmadd_ps(m22, y, ry);
        rz = md_xv_fmadd_ps(m23, y, rz);

        rx = md_xv_fmadd_ps(m31, z, rx);
        ry = md_xv_fmadd_ps(m32, z, ry);
        rz = md_xv_fmadd_ps(m33, z, rz);

        md_xv_store_xyz_packed_ps((float*)(out_xyz + i), rx, ry, rz);
    }

    for (; i < count; i++) {
        const md_float3_t p = in_xyz[i];
        out_xyz[i] = (md_float3_t) {
            p.x * M.elem[0][0] + p.y * M.elem[1][0] + p.z * M.elem[2][0] + w_comp * M.elem[3][0],
            p.x * M.elem[0][1] + p.y * M.elem[1][1] + p.z * M.elem[2][1] + w_comp * M.elem[3][1],
            p.x * M.elem[0][2] + p.y * M.elem[1][2] + p.z * M.elem[2][2] + w_comp * M.elem[3][2],
        };
    }
}

void md_float4x4_batch_transform_inplace(md_float3_t* in_out_xyz, float w_comp, size_t count, md_float4x4_t M) {
    md_float4x4_batch_transform(in_out_xyz, in_out_xyz, w_comp, count, M);
}
