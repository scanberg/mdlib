#include "utest.h"

#include <core/md_allocator.h>
#if MD_ENABLE_GPU
#include <core/md_gpu.h>
#include <core/md_vec_math.h>
#endif

#include "vlx_test_util.h"

#include <md_cube.h>
#include <md_gto.h>
#include <md_gto_iso.h>
#include <core/md_grid.h>
#include "test_executor.h"

#include <float.h>
#include <math.h>

// Conversion from Ångström to Bohr
#define BLK_DIM 8
#define ANGSTROM_TO_BOHR 1.8897261246257702
#define BOHR_TO_ANGSTROM 0.529177210903
#define VALUE_CUTOFF 1.0E-5

// The basis is Cartesian (see the AO CONVENTION block in md_gto.h). These pin the
// counting and the normalization convention so a reader that gets either wrong
// fails here rather than silently producing plausible but wrong orbitals.
UTEST(gto, cartesian_ao_counts) {
    EXPECT_EQ(1u,  md_gto_num_cart_ao(0));
    EXPECT_EQ(3u,  md_gto_num_cart_ao(1));
    EXPECT_EQ(6u,  md_gto_num_cart_ao(2));
    EXPECT_EQ(10u, md_gto_num_cart_ao(3));
    EXPECT_EQ(15u, md_gto_num_cart_ao(4));

    EXPECT_EQ(1u, md_gto_num_sph_ao(0));
    EXPECT_EQ(3u, md_gto_num_sph_ao(1));
    EXPECT_EQ(5u, md_gto_num_sph_ao(2));
    EXPECT_EQ(7u, md_gto_num_sph_ao(3));
    EXPECT_EQ(9u, md_gto_num_sph_ao(4));

    // Documented order: for i = l..0, for j = (l-i)..0, k = l-i-j.
    // l=2 must be xx, xy, xz, yy, yz, zz -- NOT Gaussian's xx, yy, zz, xy, xz, yz.
    const int expect_d[6][3] = {{2,0,0},{1,1,0},{1,0,1},{0,2,0},{0,1,1},{0,0,2}};
    for (uint32_t n = 0; n < 6; ++n) {
        int i, j, k;
        ASSERT_TRUE(md_gto_cart_ijk(&i, &j, &k, 2, n));
        EXPECT_EQ(expect_d[n][0], i);
        EXPECT_EQ(expect_d[n][1], j);
        EXPECT_EQ(expect_d[n][2], k);
    }
    EXPECT_FALSE(md_gto_cart_ijk(NULL, NULL, NULL, 2, 6));

    // f(i,j,k) = 1/sqrt((2i-1)!!(2j-1)!!(2k-1)!!)
    EXPECT_NEAR(1.0,               md_gto_cart_norm_factor(0,0,0), 1.0e-12);  // s
    EXPECT_NEAR(1.0,               md_gto_cart_norm_factor(1,0,0), 1.0e-12);  // p
    EXPECT_NEAR(1.0 / sqrt(3.0),   md_gto_cart_norm_factor(2,0,0), 1.0e-12);  // d xx
    EXPECT_NEAR(1.0,               md_gto_cart_norm_factor(1,1,0), 1.0e-12);  // d xy
    EXPECT_NEAR(1.0 / sqrt(15.0),  md_gto_cart_norm_factor(3,0,0), 1.0e-12);  // f xxx
    EXPECT_NEAR(1.0 / sqrt(105.0), md_gto_cart_norm_factor(4,0,0), 1.0e-12);  // g xxxx
}

// A spherical shell embedded in the Cartesian basis is rank deficient: the pure
// d functions span only 5 of the 6 Cartesian directions. Converting the identity
// spanning set must therefore leave the s-type contaminant direction untouched.
// This catches a transposed or mis-scaled transform, which would otherwise show
// up only as subtly wrong lobes.
UTEST(gto, sph_to_cart_vector_dimensions) {
    md_gto_shell_t shells[3] = {
        { .atom_idx = 0, .primitive_offset = 0, .num_primitives = 1, .l = 0 },
        { .atom_idx = 0, .primitive_offset = 1, .num_primitives = 1, .l = 1 },
        { .atom_idx = 0, .primitive_offset = 2, .num_primitives = 1, .l = 2 },
    };
    float alpha[3] = {1.0f, 1.0f, 1.0f};
    float coeff[3] = {1.0f, 1.0f, 1.0f};
    md_gto_basis_t basis = {
        .num_shells = 3, .num_primitives = 3,
        .shells = shells, .alpha = alpha, .coeff = coeff,
    };

    EXPECT_EQ((size_t)(1 + 3 + 5),  md_gto_basis_num_sph_ao(&basis));
    EXPECT_EQ((size_t)(1 + 3 + 6),  md_gto_basis_num_ao(&basis));

    double in_sph[9]   = {0};
    double out_cart[10] = {0};
    in_sph[4] = 1.0;  // one of the d functions

    EXPECT_EQ((size_t)10, md_gto_sph_to_cart_vector(out_cart, in_sph, &basis));

    // s and p blocks are untouched by a pure-d input.
    EXPECT_NEAR(0.0, out_cart[0], 1.0e-12);
    for (int i = 1; i < 4; ++i) EXPECT_NEAR(0.0, out_cart[i], 1.0e-12);

    double d_norm = 0.0;
    for (int i = 4; i < 10; ++i) d_norm += out_cart[i] * out_cart[i];
    EXPECT_GT(d_norm, 1.0e-6);
}

// md_gto_sph_to_cart_matrix() exploits the block-diagonal structure of the
// transform. This checks it against the dense T^T M T formulation built from the
// vector path, which is the thing the block version is an optimization of.
UTEST(gto, sph_to_cart_matrix_matches_dense) {
    md_temp_scope_t temp = md_temp_begin();

    enum { NUM_ATOMS = 3, MAX_L = 4 };
    md_gto_shell_t shells[(MAX_L + 1) * NUM_ATOMS];
    float alpha[256], coeff[256];

    uint32_t ns = 0, np = 0;
    for (uint32_t l = 0; l <= MAX_L; ++l) {
        for (uint32_t a = 0; a < NUM_ATOMS; ++a) {
            const uint32_t nprim = 2 + (l % 2);
            shells[ns] = (md_gto_shell_t){ .atom_idx = a, .primitive_offset = np, .num_primitives = nprim, .l = l };
            for (uint32_t p = 0; p < nprim; ++p) {
                alpha[np] = (float)(0.4 + 0.7 * p + 0.2 * l);
                coeff[np] = (float)(0.5 + 0.1 * p);
                np++;
            }
            ns++;
        }
    }
    md_gto_basis_t basis = { .num_shells = ns, .num_primitives = np, .shells = shells, .alpha = alpha, .coeff = coeff };

    const size_t n_sph  = md_gto_basis_num_sph_ao(&basis);
    const size_t n_cart = md_gto_basis_num_ao(&basis);

    double* M = md_temp_alloc_zero_array(temp, double, n_sph * n_sph);
    uint32_t seed = 12345;
    for (size_t i = 0; i < n_sph; ++i) {
        for (size_t j = i; j < n_sph; ++j) {
            seed = seed * 1664525u + 1013904223u;
            const double v = (double)(seed >> 8) / (double)(1u << 24) - 0.5;
            M[i * n_sph + j] = v;
            M[j * n_sph + i] = v;
        }
    }

    double* got = md_temp_alloc_zero_array(temp, double, n_cart * n_cart);
    ASSERT_EQ(n_cart, md_gto_sph_to_cart_matrix(got, M, &basis));

    // Dense reference.
    double* T   = md_temp_alloc_zero_array(temp, double, n_sph * n_cart);
    double* e   = md_temp_alloc_zero_array(temp, double, n_sph);
    double* col = md_temp_alloc_zero_array(temp, double, n_cart);
    for (size_t r = 0; r < n_sph; ++r) {
        md_memset(e, 0, sizeof(double) * n_sph);
        e[r] = 1.0;
        md_gto_sph_to_cart_vector(col, e, &basis);
        for (size_t c = 0; c < n_cart; ++c) T[r * n_cart + c] = col[c];
    }

    double* tmp = md_temp_alloc_zero_array(temp, double, n_sph * n_cart);
    for (size_t i = 0; i < n_sph; ++i) {
        for (size_t c = 0; c < n_cart; ++c) {
            double s = 0.0;
            for (size_t k = 0; k < n_sph; ++k) s += M[i * n_sph + k] * T[k * n_cart + c];
            tmp[i * n_cart + c] = s;
        }
    }

    double max_diff = 0.0, peak = 0.0, max_asym = 0.0;
    for (size_t r = 0; r < n_cart; ++r) {
        for (size_t c = 0; c < n_cart; ++c) {
            double s = 0.0;
            for (size_t k = 0; k < n_sph; ++k) s += T[k * n_cart + r] * tmp[k * n_cart + c];
            const double d = fabs(got[r * n_cart + c] - s);
            if (d > max_diff)     max_diff = d;
            if (fabs(s) > peak)   peak     = fabs(s);
            const double a = fabs(got[r * n_cart + c] - got[c * n_cart + r]);
            if (a > max_asym)     max_asym = a;
        }
    }

    // Both comparisons are relative: the block/sparse implementation accumulates in a
    // different order than the dense reference, so it agrees to rounding, not exactly.
    const double scale = (peak > 0.0) ? peak : 1.0;
    EXPECT_LT(max_diff / scale, 1.0e-13);
    // A symmetric input must stay symmetric.
    EXPECT_LT(max_asym / scale, 1.0e-13);

    md_temp_end(temp);
}

// md_gto_sph_to_cart_orbitals against md_gto_sph_to_cart_vector, orbital by orbital: an AO major input
// with its AOs permuted (as a VeloxChem file is) and one large enough to run on several threads; a
// [MO][AO] input in shell order; orbital counts that are not multiples of the block, and every l up to
// MD_GTO_MAX_ANGULAR_MOMENTUM, so that tiles end on shells of every size.
UTEST(gto, sph_to_cart_orbitals_matches_vector) {
    enum { NUM_ATOMS = 40 };
    md_gto_shell_t shells[(MD_GTO_MAX_ANGULAR_MOMENTUM + 1) * NUM_ATOMS];
    float alpha[1] = {1.0f}, coeff[1] = {1.0f};
    uint32_t ns = 0;
    // atom by atom, so that the shells of each l are interleaved with the others
    for (uint32_t a = 0; a < NUM_ATOMS; ++a) {
        for (uint32_t l = 0; l <= MD_GTO_MAX_ANGULAR_MOMENTUM; ++l) {
            shells[ns++] = (md_gto_shell_t){ .atom_idx = a, .primitive_offset = 0, .num_primitives = 1, .l = l };
        }
    }
    md_gto_basis_t basis = { .num_shells = ns, .num_primitives = 1, .shells = shells, .alpha = alpha, .coeff = coeff };
    const size_t n_sph  = md_gto_basis_num_sph_ao(&basis);
    const size_t n_cart = md_gto_basis_num_ao(&basis);

    int* perm = (int*)malloc(sizeof(int) * n_sph);
    for (size_t a = 0; a < n_sph; ++a) perm[a] = (int)a;
    uint64_t seed = 0x2545F4914F6CDD1Dull;
    for (size_t a = n_sph - 1; a > 0; --a) {
        seed = seed * 6364136223846793005ull + 1442695040888963407ull;
        const size_t b = (size_t)(seed >> 33) % (a + 1);
        const int t = perm[a]; perm[a] = perm[b]; perm[b] = t;
    }

    const size_t mos[] = { 1, 37, 3100 };    // 3100 x n_cart is past the threading threshold
    for (size_t c = 0; c < sizeof(mos) / sizeof(mos[0]); ++c) {
        const size_t nm = mos[c];
        double* in  = (double*)malloc(sizeof(double) * nm * n_sph);
        double* out = (double*)malloc(sizeof(double) * nm * n_cart);
        double* sph = (double*)malloc(sizeof(double) * n_sph);
        double* ref = (double*)malloc(sizeof(double) * n_cart);
        ASSERT_TRUE(in && out && sph && ref);
        for (size_t i = 0; i < nm * n_sph; ++i) {
            seed = seed * 6364136223846793005ull + 1442695040888963407ull;
            in[i] = (double)(seed >> 11) / (double)(1ull << 53) - 0.5;
        }
        for (int layout = 0; layout < 2; ++layout) {
            // 0: [AO][MO] through perm; 1: [MO][AO] in shell order
            const size_t mo_stride = layout == 0 ? 1 : n_sph;
            const size_t ao_stride = layout == 0 ? nm : 1;
            const int*   p         = layout == 0 ? perm : NULL;
            for (size_t i = 0; i < nm * n_cart; ++i) out[i] = NAN;
            ASSERT_EQ(nm, md_gto_sph_to_cart_orbitals(out, in, mo_stride, ao_stride, p, nm, &basis, NULL));
            // the same, bit for bit, over threads and out of order (the large case is past the threshold)
            {
                test_executor_t threads = test_executor_threads(4), shuffled = test_executor_shuffled(3);
                const md_executor_t* exs[2] = { test_executor(&threads), test_executor(&shuffled) };
                double* other = (double*)malloc(sizeof(double) * nm * n_cart);
                ASSERT_TRUE(other != NULL);
                for (int e = 0; e < 2; ++e) {
                    ASSERT_EQ(nm, md_gto_sph_to_cart_orbitals(other, in, mo_stride, ao_stride, p, nm, &basis, exs[e]));
                    EXPECT_EQ(0, memcmp(out, other, sizeof(double) * nm * n_cart));
                }
                if (nm * n_cart > 4000000) {
                    EXPECT_GT((uint32_t)threads.pieces, 1u);
                    EXPECT_GT((uint32_t)shuffled.pieces, 1u);
                }
                free(other);
            }
            double max_diff = 0.0, peak = 0.0;
            for (size_t k = 0; k < nm; ++k) {
                for (size_t a = 0; a < n_sph; ++a) sph[a] = in[k * mo_stride + (size_t)(p ? p[a] : (int)a) * ao_stride];
                ASSERT_EQ(n_cart, md_gto_sph_to_cart_vector(ref, sph, &basis));
                for (size_t q = 0; q < n_cart; ++q) {
                    const double d = fabs(out[k * n_cart + q] - ref[q]);
                    max_diff = (d > max_diff || d != d) ? d : max_diff;
                    peak = fmax(peak, fabs(ref[q]));
                }
            }
            EXPECT_LT(max_diff / peak, 1.0e-14);
        }
        free(ref); free(sph); free(out); free(in);
    }
    free(perm);
}

// md_gto_density_from_orbitals against the definition, D_ij = sum_k w_k C_ki C_kj: both layouts of C,
// zero and negative weights, dimensions that are not multiples of the tiles, and one large enough
// to run on several threads.
UTEST(gto, density_from_orbitals_matches_definition) {
    const size_t cases[][2] = { {1, 1}, {7, 5}, {37, 203}, {300, 97}, {2100, 500} };   // {orbitals, AOs}
    uint64_t seed = 0x9E3779B97F4A7C15ull;
    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); ++c) {
        const size_t nm = cases[c][0], na = cases[c][1];
        double* C   = (double*)malloc(sizeof(double) * nm * na);
        double* Ct  = (double*)malloc(sizeof(double) * nm * na);
        double* w   = (double*)malloc(sizeof(double) * nm);
        double* D   = (double*)malloc(sizeof(double) * na * na);
        double* ref = (double*)calloc(na * na, sizeof(double));
        ASSERT_TRUE(C && Ct && w && D && ref);
        for (size_t i = 0; i < nm * na; ++i) {
            seed = seed * 6364136223846793005ull + 1442695040888963407ull;
            C[i] = ((double)(seed >> 11) * (1.0 / 9007199254740992.0)) * 2.0 - 1.0;
        }
        for (size_t k = 0; k < nm; ++k) {
            w[k] = (k % 5 == 3) ? 0.0 : (k % 7 == 2) ? -0.5 : 1.0 + 0.25 * (double)(k % 3);
            for (size_t i = 0; i < na; ++i) Ct[i * nm + k] = C[k * na + i];
        }
        for (size_t k = 0; k < nm; ++k) {
            for (size_t i = 0; i < na; ++i) {
                const double wi = w[k] * C[k * na + i];
                for (size_t j = 0; j < na; ++j) ref[i * na + j] += wi * C[k * na + j];
            }
        }
        for (int layout = 0; layout < 2; ++layout) {
            for (size_t i = 0; i < na * na; ++i) D[i] = NAN;
            const bool ok = layout == 0 ? md_gto_density_from_orbitals(D, C, na, 1, w, nm, na, NULL)
                                        : md_gto_density_from_orbitals(D, Ct, 1, nm, w, nm, na, NULL);
            ASSERT_TRUE(ok);
            // the same, bit for bit, over threads and out of order (the large case is past the threshold)
            {
                test_executor_t threads = test_executor_threads(4), shuffled = test_executor_shuffled(3);
                const md_executor_t* exs[2] = { test_executor(&threads), test_executor(&shuffled) };
                double* other = (double*)malloc(sizeof(double) * na * na);
                ASSERT_TRUE(other != NULL);
                for (int e = 0; e < 2; ++e) {
                    for (size_t i = 0; i < na * na; ++i) other[i] = NAN;
                    ASSERT_TRUE(layout == 0 ? md_gto_density_from_orbitals(other, C, na, 1, w, nm, na, exs[e])
                                            : md_gto_density_from_orbitals(other, Ct, 1, nm, w, nm, na, exs[e]));
                    EXPECT_EQ(0, memcmp(D, other, sizeof(double) * na * na));
                }
                if (nm == 2100) {
                    EXPECT_GT((uint32_t)threads.pieces, 1u);
                    EXPECT_GT((uint32_t)shuffled.pieces, 1u);
                }
                free(other);
            }
            double err = 0.0, asym = 0.0, mag = 0.0;
            for (size_t i = 0; i < na; ++i) {
                for (size_t j = 0; j < na; ++j) {
                    const double d = D[i * na + j];
                    err  = (d == d) ? MD_MAX(err, fabs(d - ref[i * na + j])) : INFINITY;
                    asym = MD_MAX(asym, fabs(d - D[j * na + i]));
                    mag  = MD_MAX(mag, fabs(ref[i * na + j]));
                }
            }
            EXPECT_LE(err, 1.0e-13 * (double)nm * MD_MAX(mag, 1.0));
            EXPECT_EQ(0.0, asym);   // exactly symmetric
        }
        free(ref); free(D); free(w); free(Ct); free(C);
    }
}

// A cancel through the executor: the loops stop, and the kernels say they did not finish
UTEST(gto, kernels_cancelled_through_the_executor) {
    const size_t nm = 2100, na = 500;   // past the density's threshold
    double* C = (double*)calloc(nm * na, sizeof(double));
    double* w = (double*)malloc(sizeof(double) * nm);
    double* D = (double*)malloc(sizeof(double) * na * na);
    ASSERT_TRUE(C && w && D);
    for (size_t k = 0; k < nm; ++k) { w[k] = 1.0; C[k * na + k % na] = 1.0; }
    test_executor_t threads = test_executor_threads(4);
    threads.cancel = 1;
    EXPECT_FALSE(md_gto_density_from_orbitals(D, C, na, 1, w, nm, na, test_executor(&threads)));
    EXPECT_EQ(0u, (uint32_t)threads.pieces);
    free(D); free(w); free(C);
}

// The sign that takes the orbital on the grid to the one in the cube, whose sign as a whole is arbitrary: 1 or -1, from the
// point where the cube's is largest. One sign for all of it, so a lobe of the wrong sign is a difference.
static double orbital_sign(const float* gridf, const double* gridd, const md_cube_t* cube, const int dim[3]) {
    double max = 0.0, sign = 1.0;
    for (int ix = 0; ix < dim[0]; ++ix) for (int iy = 0; iy < dim[1]; ++iy) for (int iz = 0; iz < dim[2]; ++iz) {
        const size_t grid_idx = (size_t)iz * dim[0] * dim[1] + iy * dim[0] + ix;
        const double c = cube->data.val[(size_t)ix * dim[1] * dim[2] + iy * dim[2] + iz];
        const double g = gridf ? (double)gridf[grid_idx] : gridd[grid_idx];
        if (fabs(c) > max) {
            max = fabs(c);
            sign = c * g < 0.0 ? -1.0 : 1.0;
        }
    }
    return sign;
}

// compares vlx file of specific orbital and compares it with a cube file, returns the abs max difference between the two
static double compare_vlx_and_cube_cpu(const float* atom_xyz, const md_gto_basis_t* gto_basis, const double* ao_coeffs, const md_cube_t* cube) {
    md_temp_scope_t temp = md_temp_begin();

    md_float3x3_t orientation = md_float3x3_ident();
    md_float3_t x_axis = md_float3_set(cube->xaxis[0], cube->xaxis[1], cube->xaxis[2]);
    md_float3_t y_axis = md_float3_set(cube->yaxis[0], cube->yaxis[1], cube->yaxis[2]);
    md_float3_t z_axis = md_float3_set(cube->zaxis[0], cube->zaxis[1], cube->zaxis[2]);

    float x_len = md_float3_length(x_axis);
    float y_len = md_float3_length(y_axis);
    float z_len = md_float3_length(z_axis);

    orientation.col[0] = md_float3_div1(x_axis, x_len);
    orientation.col[1] = md_float3_div1(y_axis, y_len);
    orientation.col[2] = md_float3_div1(z_axis, z_len);

    md_grid_t grid = {
        .orientation = orientation,
        .origin = {cube->origin[0], cube->origin[1], cube->origin[2]},
        .spacing = md_float3_set(x_len, y_len, z_len),
        .dim = {cube->data.num_x, cube->data.num_y, cube->data.num_z},
    };
    // The orbital as a field, evaluated at the cube's points (md_gto_iso: the CPU evaluation of an orbital)
    md_gto_iso_field_t* field = md_gto_iso_field_create(gto_basis, atom_xyz, sizeof(md_float3_t), ao_coeffs, md_get_heap_allocator());
    if (!field) {
        md_temp_end(temp);
        return DBL_MAX;
    }

    size_t count = grid.dim[0] * grid.dim[1] * grid.dim[2];
    double* grid_data = md_temp_alloc_array(temp, double, count);
    md_float3_t* xyz = md_temp_alloc_array(temp, md_float3_t, count);
    md_grid_extract_points((float*)xyz, &grid);
    md_gto_iso_field_evaluate(field, (const float*)xyz, count, sizeof(md_float3_t), grid_data, NULL);
    md_gto_iso_field_destroy(field);

    double grid_sum = 0.0;
    double cube_sum = 0.0;

    const double sign = orbital_sign(NULL, grid_data, cube, grid.dim);
    double max_delta  = 0.0;
    int    max_idx[3] = {0};

    for (int iz = 0; iz < grid.dim[2]; ++iz) {
        for (int iy = 0; iy < grid.dim[1]; ++iy) {
            for (int ix = 0; ix < grid.dim[0]; ++ix) {
                int grid_idx = iz * grid.dim[0] * grid.dim[1] + iy * grid.dim[0] + ix;
                int cube_idx = ix * grid.dim[1] * grid.dim[2] + iy * grid.dim[2] + iz;
                double g_val = grid_data[grid_idx];
                double c_val = cube->data.val[cube_idx];
                grid_sum += g_val;
                cube_sum += c_val;

                double delta = fabs(sign * g_val - c_val);
                if (delta > max_delta) {
                    max_delta = delta;
                    max_idx[0] = ix;
                    max_idx[1] = iy;
                    max_idx[2] = iz;
                }
            }
        }
    }

    printf("Max abs delta: %g at [%i,%i,%i]\n", max_delta, max_idx[0], max_idx[1], max_idx[2]);
    printf("GRID SUM: %.5f\n", grid_sum);
    printf("CUBE SUM: %.5f\n", cube_sum);

    md_temp_end(temp);

    return max_delta;
}

UTEST(gto, h2o_lumo_cpu) {
    md_temp_scope_t temp = md_temp_begin();
    md_allocator_i* temp_arena = md_temp_allocator(temp);

    md_cube_t cube_lumo = {0};
    ASSERT_TRUE(md_cube_file_load(&cube_lumo, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/vlx/h2o_lumo.cube"), temp.arena));

    // Loaded as a SYSTEM: the geometry, the basis and the coefficients all come out of the
    // attribute table, which is the only way anything reaches a consumer now.
    vlx_test_t t = {0};
    ASSERT_TRUE(vlx_test_load(&t, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/vlx/h2o.h5"), MD_MEGABYTES(32)));

    size_t num_atoms = t.sys.atom.count;
    float* atom_xyz = (float*)md_temp_alloc_array(temp, float, 3 * num_atoms);
    ASSERT_EQ(vlx_test_atom_xyz_bohr(atom_xyz, 3 * num_atoms, &t), num_atoms);

    md_gto_basis_t basis = {0};
    ASSERT_TRUE(qm_test_basis(&basis, &t));

    // The LUMO, derived from the published occupations by the rule the reader used: the first
    // orbital with zero occupancy.
    const size_t lumo_idx = vlx_test_lumo_idx(&t, MD_STR_LIT("orbital/alpha/occupation"));
    const size_t num_ao   = md_gto_basis_num_ao(&basis);
    double* ao_coeffs = (double*)md_temp_alloc_array(temp, double, num_ao);
    ASSERT_EQ(qm_test_row(ao_coeffs, num_ao, &t, MD_STR_LIT("orbital/alpha/coefficient"), lumo_idx), num_ao);

    double max_delta_lumo = compare_vlx_and_cube_cpu(atom_xyz, &basis, ao_coeffs, &cube_lumo);
    EXPECT_LT(max_delta_lumo, 1.0E-4);  

    qm_test_free(&t);
    md_temp_end(temp);
}

#if MD_ENABLE_GPU

static double compare_vlx_and_cube_gpu(md_gpu_device_t device, const float* atom_xyz, const md_gto_basis_t* gto_basis, const double* ao_coeffs, const md_cube_t* cube) {
    const double cutoff_value = 1.0E-6;

    double max_delta = DBL_MAX;

    md_gto_gpu_basis_t gpu_basis = NULL;
    md_gpu_addr_t    atom_buf  = 0;
    md_gpu_addr_t    coeff_buf = 0;
    md_gpu_mem_t     readback  = {0};
    md_gpu_texture_t out_tex   = NULL;
    md_gpu_stream_t stream    = md_gpu_stream_default(device, MD_GPU_STREAM_COMPUTE);

    md_float3x3_t orientation = md_float3x3_ident();
    md_float3_t x_axis = md_float3_set(cube->xaxis[0], cube->xaxis[1], cube->xaxis[2]);
    md_float3_t y_axis = md_float3_set(cube->yaxis[0], cube->yaxis[1], cube->yaxis[2]);
    md_float3_t z_axis = md_float3_set(cube->zaxis[0], cube->zaxis[1], cube->zaxis[2]);

    float x_len = md_float3_length(x_axis);
    float y_len = md_float3_length(y_axis);
    float z_len = md_float3_length(z_axis);

    orientation.col[0] = md_float3_div1(x_axis, x_len);
    orientation.col[1] = md_float3_div1(y_axis, y_len);
    orientation.col[2] = md_float3_div1(z_axis, z_len);

    md_grid_t grid = {
        .orientation = orientation,
        .origin = {cube->origin[0], cube->origin[1], cube->origin[2]},
        .spacing = md_float3_set(x_len, y_len, z_len),
        .dim = {cube->data.num_x, cube->data.num_y, cube->data.num_z},
    };

    md_gto_gpu_initialize(device);

    gpu_basis = md_gto_gpu_basis_create(stream, &(md_gto_gpu_basis_desc_t){
        .basis = gto_basis,
        .cutoff = 0.0,
    });
    if (!gpu_basis) goto done;

    const uint32_t num_atoms = md_gto_gpu_basis_num_atoms(gpu_basis);
    const uint32_t num_cgtos = md_gto_gpu_basis_num_cgtos(gpu_basis);
    const size_t voxel_count = (size_t)grid.dim[0] * (size_t)grid.dim[1] * (size_t)grid.dim[2];
    const size_t readback_size = sizeof(float) * voxel_count;

    atom_buf  = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, md_gto_gpu_atom_buffer_size(num_atoms)).gpu;
    coeff_buf = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, md_gto_gpu_coeff_size_mo(1, num_cgtos)).gpu;
    readback  = md_gpu_malloc(stream, MD_GPU_MEM_HOST_READ, readback_size);
    out_tex   = md_gpu_texture_create(stream, &(md_gpu_texture_desc_t){
        .type   = MD_GPU_TEX_3D,
        .format = MD_GPU_FORMAT_R32_FLOAT,
        .usage  = MD_GPU_TEX_STORAGE,
        .width  = (uint32_t)grid.dim[0],
        .height = (uint32_t)grid.dim[1],
        .depth_or_layers = (uint32_t)grid.dim[2],
    });
    if (!atom_buf || !coeff_buf || !out_tex || !readback.cpu) goto done;

    /* Pack straight into the destination where that is safe, staging otherwise. */
    {
        float* p = (float*)md_gpu_upload_begin(stream, atom_buf, md_gto_gpu_atom_buffer_size(num_atoms));
        if (!p) goto done;
        md_gto_gpu_atom_pack(p, atom_xyz, sizeof(md_float3_t), num_atoms);
        md_gpu_upload_end(stream);
    }
    const double* mo_coeffs[1] = {ao_coeffs};
    {
        float* p = (float*)md_gpu_upload_begin(stream, coeff_buf, md_gto_gpu_coeff_size_mo(1, num_cgtos));
        if (!p) goto done;
        md_gto_gpu_coeff_pack_mo(p, mo_coeffs, NULL, 1, num_cgtos);
        md_gpu_upload_end(stream);
    }

    md_gto_gpu_orbital_desc_t orb_desc = {
        .basis = gpu_basis,
        .atom_xyz = atom_buf,
        .coeff = coeff_buf,
        .out_tex = out_tex,
        .grid = &grid,
        .sample_offset = {0.0f, 0.0f, 0.0f},
        .num_orbitals = 1,
        .eval_mode = MD_GTO_EVAL_MODE_PSI,
        .op = MD_GTO_OP_SET,
    };

    /* Program order within the stream is the whole dependency model: the copy
       sees the kernel's writes without any explicit barrier. */
    md_gto_gpu_orbital_launch(stream, &orb_desc);
    md_gpu_copy_from_texture(stream, readback.gpu, out_tex, NULL);
    md_gpu_stream_sync(stream);

    const float* grid_data = (const float*)readback.cpu;

    double grid_sum = 0.0;
    double cube_sum = 0.0;
    const double sign = orbital_sign(grid_data, NULL, cube, grid.dim);
    max_delta = 0.0;
    int    max_idx[3] = {0};

    for (int iz = 0; iz < grid.dim[2]; ++iz) {
        for (int iy = 0; iy < grid.dim[1]; ++iy) {
            for (int ix = 0; ix < grid.dim[0]; ++ix) {
                int grid_idx = iz * grid.dim[0] * grid.dim[1] + iy * grid.dim[0] + ix;
                int cube_idx = ix * grid.dim[1] * grid.dim[2] + iy * grid.dim[2] + iz;
                double g_val = grid_data[grid_idx];
                double c_val = cube->data.val[cube_idx];
                grid_sum += g_val;
                cube_sum += c_val;

                double delta = fabs(sign * g_val - c_val);
                if (delta > max_delta) {
                    max_delta = delta;
                    max_idx[0] = ix;
                    max_idx[1] = iy;
                    max_idx[2] = iz;
                }
            }
        }
    }

    printf("Max abs delta: %g at [%i,%i,%i]\n", max_delta, max_idx[0], max_idx[1], max_idx[2]);
    printf("GRID SUM: %.5f\n", grid_sum);
    printf("CUBE SUM: %.5f\n", cube_sum);

done:
    md_gpu_texture_destroy(out_tex);
    md_gto_gpu_basis_destroy(stream, gpu_basis);
    md_gpu_free(stream, readback.gpu);
    md_gpu_free(stream, coeff_buf);
    md_gpu_free(stream, atom_buf);
    md_gto_gpu_shutdown();

    return max_delta;
}

/* Report *why* the device could not be created rather than a bare "skipped". */
static const char* gto_test_no_device_reason(void) {
    const char* err = md_gpu_last_error();
    return (err && err[0]) ? err : "No GPU device available";
}

UTEST(gto, h2o_lumo_gpu) {
    md_gpu_device_t device = md_gpu_device_create(NULL);
    if (!device) {
        UTEST_SKIP(gto_test_no_device_reason());
    }

    md_temp_scope_t temp = md_temp_begin();
    md_allocator_i* temp_arena = md_temp_allocator(temp);

    md_cube_t cube_lumo = {0};
    ASSERT_TRUE(md_cube_file_load(&cube_lumo, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/vlx/h2o_lumo.cube"), temp.arena));

    // Loaded as a SYSTEM: the geometry, the basis and the coefficients all come out of the
    // attribute table, which is the only way anything reaches a consumer now.
    vlx_test_t t = {0};
    ASSERT_TRUE(vlx_test_load(&t, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/vlx/h2o.h5"), MD_MEGABYTES(32)));

    size_t num_atoms = t.sys.atom.count;
    float* atom_xyz = (float*)md_temp_alloc_array(temp, float, 3 * num_atoms);
    ASSERT_EQ(vlx_test_atom_xyz_bohr(atom_xyz, 3 * num_atoms, &t), num_atoms);

    md_gto_basis_t basis = {0};
    ASSERT_TRUE(qm_test_basis(&basis, &t));

    // The LUMO, derived from the published occupations by the rule the reader used: the first
    // orbital with zero occupancy.
    const size_t lumo_idx = vlx_test_lumo_idx(&t, MD_STR_LIT("orbital/alpha/occupation"));
    const size_t num_ao   = md_gto_basis_num_ao(&basis);
    double* ao_coeffs = (double*)md_temp_alloc_array(temp, double, num_ao);
    ASSERT_EQ(qm_test_row(ao_coeffs, num_ao, &t, MD_STR_LIT("orbital/alpha/coefficient"), lumo_idx), num_ao);

    double max_delta_lumo = compare_vlx_and_cube_gpu(device, atom_xyz, &basis, ao_coeffs, &cube_lumo);
    EXPECT_LT(max_delta_lumo, 1.0E-4);

    qm_test_free(&t);
    md_temp_end(temp);
    md_gpu_device_destroy(device);
}



// Every density algorithm against the reference kernel, on the water SCF density.
// Bit test rather than isfinite(): the tests are built with -ffast-math / fp:fast,
// where isfinite() may be folded to true and comparisons with NaN never fail.
static bool gto_test_is_finite(float x) {
    uint32_t u;
    md_memcpy(&u, &x, sizeof(u));
    return (u & 0x7F800000u) != 0x7F800000u;
}

// Fills `tex` with NaN, so that voxels a kernel failed to write cannot pass as
// correct values left over from an earlier launch.
static void gto_test_poison(md_gpu_stream_t stream, md_gpu_texture_t tex, float* host_nan, size_t num_vox) {
    const uint32_t qnan = 0x7FC00000u;
    for (size_t v = 0; v < num_vox; ++v) md_memcpy(&host_nan[v], &qnan, sizeof(qnan));
    md_gpu_upload_texture(stream, tex, NULL, host_nan, sizeof(float) * num_vox);
}

// max |a - ref| / ref_max, or DBL_MAX if any value of `a` is not finite.
static double gto_test_rel_diff(const float* a, const float* ref, size_t n, double ref_max) {
    double max_diff = 0.0;
    for (size_t v = 0; v < n; ++v) {
        if (!gto_test_is_finite(a[v])) return DBL_MAX;
        max_diff = MD_MAX(max_diff, fabs((double)a[v] - (double)ref[v]));
    }
    return max_diff / ref_max;
}

UTEST(gto, density_gpu_algorithms_agree) {
    md_gpu_device_t device = md_gpu_device_create(NULL);
    if (!device) {
        UTEST_SKIP(gto_test_no_device_reason());
    }
    md_gpu_stream_t stream = md_gpu_stream_default(device, MD_GPU_STREAM_COMPUTE);
    md_temp_scope_t temp = md_temp_begin();

    vlx_test_t t = {0};
    ASSERT_TRUE(vlx_test_load(&t, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/vlx/h2o.h5"), MD_MEGABYTES(32)));
    const size_t num_atoms = t.sys.atom.count;
    float* atom_xyz = (float*)md_temp_alloc_array(temp, float, 3 * num_atoms);
    ASSERT_EQ(vlx_test_atom_xyz_bohr(atom_xyz, 3 * num_atoms, &t), num_atoms);
    md_gto_basis_t basis = {0};
    ASSERT_TRUE(qm_test_basis(&basis, &t));
    const size_t num_ao = md_gto_basis_num_ao(&basis);

    size_t dim = 0;
    double* D = qm_test_density(&t, MD_STR_LIT("orbital/total/density"), &dim);
    if (!D) D = qm_test_density(&t, MD_STR_LIT("orbital/alpha/density"), &dim);
    ASSERT_TRUE(D != NULL);
    ASSERT_EQ(dim, num_ao);

    md_gto_gpu_initialize(device);
    md_gto_gpu_basis_t gb = md_gto_gpu_basis_create(stream, &(md_gto_gpu_basis_desc_t){ .basis = &basis, .cutoff = 1.0e-6 });
    ASSERT_TRUE(gb != NULL);
    md_gpu_addr_t atoms = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, md_gto_gpu_atom_buffer_size(num_atoms)).gpu;
    {
        float* p = (float*)md_gpu_upload_begin(stream, atoms, md_gto_gpu_atom_buffer_size(num_atoms));
        md_gto_gpu_atom_pack(p, atom_xyz, 0, num_atoms);
        md_gpu_upload_end(stream);
    }
    // the whole matrix in tiles (every pair kept): the density as the matrix gives it
    md_gto_gpu_dmat_t dmw = qm_test_gpu_dmat_from_matrix(stream, &basis, atom_xyz, 0, D, 1.0e-300, 1.0e6);
    ASSERT_TRUE(dmw != NULL);

    // A grid that is not a multiple of 8 on any axis, around the molecule.
    const int gd[3] = { 37, 29, 34 };
    const float h = 0.3f;
    md_grid_t grid = {
        .orientation = md_float3x3_ident(),
        .origin  = md_float3_set(-5.5f, -4.3f, -5.0f),
        .spacing = md_float3_set(h, h, h),
        .dim     = { gd[0], gd[1], gd[2] },
    };
    const size_t num_vox = (size_t)gd[0] * gd[1] * gd[2];
    md_gpu_texture_t tex = md_gpu_texture_create(stream, &(md_gpu_texture_desc_t){
        .type = MD_GPU_TEX_3D, .format = MD_GPU_FORMAT_R32_FLOAT, .usage = MD_GPU_TEX_STORAGE,
        .width = (uint32_t)gd[0], .height = (uint32_t)gd[1], .depth_or_layers = (uint32_t)gd[2],
    });
    md_gpu_mem_t rb = md_gpu_malloc(stream, MD_GPU_MEM_HOST_READ, sizeof(float) * num_vox);
    ASSERT_TRUE(tex && rb.cpu);

    float* ref = (float*)md_temp_alloc_array(temp, float, num_vox);
    float* nan_buf = (float*)md_temp_alloc_array(temp, float, num_vox);
    // the CPU's, in double at the voxels' centres (rounded to float)
    double ref_max = 0.0;
    {
        double* ao = (double*)md_temp_alloc_array(temp, double, num_ao);
        for (int z = 0; z < gd[2]; ++z) for (int y = 0; y < gd[1]; ++y) for (int x = 0; x < gd[0]; ++x) {
            const double p[3] = { grid.origin.x + (x + 0.5) * h, grid.origin.y + (y + 0.5) * h, grid.origin.z + (z + 0.5) * h };
            qm_test_ao_at(ao, NULL, &basis, atom_xyz, p);
            const size_t v = ((size_t)z * gd[1] + y) * gd[0] + x;
            ref[v] = (float)qm_test_density_from_ao(D, ao, num_ao);
            ref_max = MD_MAX(ref_max, fabs(ref[v]));
        }
        EXPECT_GT(ref_max, 1.0);
    }
    {
        md_gto_gpu_density_desc_t desc = {
            .basis = gb, .atom_xyz = atoms, .dmat = dmw, .out_tex = tex, .grid = &grid,
            .sample_offset = {0.5f, 0.5f, 0.5f}, .op = MD_GTO_OP_SET,
            .scratch_bytes = 256 * 1024,   // force several GEMM batches
        };
        gto_test_poison(stream, tex, nan_buf, num_vox);
        md_gto_gpu_density_launch(stream, &desc);
        md_gpu_copy_from_texture(stream, rb.gpu, tex, NULL);
        md_gpu_stream_sync(stream);
        const double rel = gto_test_rel_diff((const float*)rb.cpu, ref, num_vox, ref_max);
        printf("density (GEMM) against the cpu: max |diff| / max |rho| = %.3e\n", rel);
        EXPECT_LT(rel, 1.0e-5);
    }

    // Both GEMM tile widths, with and without the small-block split, whatever the
    // automatic choice for this GPU is.
    const uint32_t gms[2] = { 32, 64 };
    const int32_t  sns[2] = { -1, 20 };
    for (int im = 0; im < 2; ++im) for (int is = 0; is < 2; ++is) {
        md_gto_gpu_density_desc_t desc = {
            .basis = gb, .atom_xyz = atoms, .dmat = dmw, .out_tex = tex, .grid = &grid,
            .sample_offset = {0.5f, 0.5f, 0.5f}, .op = MD_GTO_OP_SET, .algorithm = MD_GTO_GPU_DENSITY_ALGO_GEMM,
            .scratch_bytes = 256 * 1024,
            .gemm_tile = gms[im], .gemm_small_block = sns[is],
        };
        gto_test_poison(stream, tex, nan_buf, num_vox);
        md_gto_gpu_density_launch(stream, &desc);
        md_gpu_copy_from_texture(stream, rb.gpu, tex, NULL);
        md_gpu_stream_sync(stream);
        const double rel = gto_test_rel_diff((const float*)rb.cpu, ref, num_vox, ref_max);
        printf("gemm 128x%u small<=%d: max |diff| / max |rho| = %.3e\n", gms[im], sns[is], rel);
        EXPECT_LT(rel, 1.0e-5);
    }

    md_gpu_free(stream, rb.gpu);
    md_gpu_texture_destroy(tex);
    md_gto_gpu_dmat_destroy(stream, dmw);
    md_gpu_free(stream, atoms);
    md_gto_gpu_basis_destroy(stream, gb);
    md_gpu_stream_sync(stream);
    md_gto_gpu_shutdown();
    qm_test_free(&t);
    md_temp_end(temp);
    md_gpu_device_destroy(device);
}

// Every orbital algorithm against the CPU (double, at the voxels' centres) on the water orbitals: one orbital (psi), a
// few (psi^2, one pass), many (psi^2, several passes / GEMM), and signed weights after squaring.
UTEST(gto, orbital_gpu_algorithms_agree) {
    md_gpu_device_t device = md_gpu_device_create(NULL);
    if (!device) {
        UTEST_SKIP(gto_test_no_device_reason());
    }
    md_gpu_stream_t stream = md_gpu_stream_default(device, MD_GPU_STREAM_COMPUTE);
    md_temp_scope_t temp = md_temp_begin();

    vlx_test_t t = {0};
    ASSERT_TRUE(vlx_test_load(&t, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/vlx/h2o.h5"), MD_MEGABYTES(32)));
    const size_t num_atoms = t.sys.atom.count;
    float* atom_xyz = (float*)md_temp_alloc_array(temp, float, 3 * num_atoms);
    ASSERT_EQ(vlx_test_atom_xyz_bohr(atom_xyz, 3 * num_atoms, &t), num_atoms);
    md_gto_basis_t basis = {0};
    ASSERT_TRUE(qm_test_basis(&basis, &t));
    const size_t num_ao = md_gto_basis_num_ao(&basis);

    const md_attribute_t* c_attr = md_attributes_find(&t.sys.attributes, MD_STR_LIT("orbital/alpha/coefficient"));
    ASSERT_TRUE(c_attr != NULL);
    const size_t num_mo = md_attribute_element_count(&c_attr->format) / num_ao;
    ASSERT_GE(num_mo, (size_t)12);
    double** mo = (double**)md_temp_alloc_array(temp, double*, num_mo);
    for (size_t m = 0; m < num_mo; ++m) {
        mo[m] = (double*)md_temp_alloc_array(temp, double, num_ao);
        ASSERT_EQ(qm_test_row(mo[m], num_ao, &t, MD_STR_LIT("orbital/alpha/coefficient"), m), num_ao);
    }

    md_gto_gpu_initialize(device);
    md_gto_gpu_basis_t gb = md_gto_gpu_basis_create(stream, &(md_gto_gpu_basis_desc_t){ .basis = &basis, .cutoff = 1.0e-6 });
    ASSERT_TRUE(gb != NULL);
    md_gpu_addr_t atoms   = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, md_gto_gpu_atom_buffer_size(num_atoms)).gpu;
    md_gpu_addr_t coeff   = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, md_gto_gpu_coeff_size_mo(num_mo, num_ao)).gpu;
    md_gpu_addr_t weights = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(float) * num_mo).gpu;
    float* w = (float*)md_temp_alloc_array(temp, float, num_mo);
    for (size_t m = 0; m < num_mo; ++m) w[m] = (m & 1) ? -0.5f : 1.0f + 0.1f * (float)m;
    {
        float* p = (float*)md_gpu_upload_begin(stream, atoms, md_gto_gpu_atom_buffer_size(num_atoms));
        md_gto_gpu_atom_pack(p, atom_xyz, 0, num_atoms);
        md_gpu_upload_end(stream);
        p = (float*)md_gpu_upload_begin(stream, coeff, md_gto_gpu_coeff_size_mo(num_mo, num_ao));
        md_gto_gpu_coeff_pack_mo(p, (const double* const*)mo, NULL, num_mo, num_ao);
        md_gpu_upload_end(stream);
        md_gpu_upload(stream, weights, w, sizeof(float) * num_mo);
    }

    const int gd[3] = { 37, 29, 34 };
    md_grid_t grid = {
        .orientation = md_float3x3_ident(),
        .origin  = md_float3_set(-5.5f, -4.3f, -5.0f),
        .spacing = md_float3_set(0.3f, 0.3f, 0.3f),
        .dim     = { gd[0], gd[1], gd[2] },
    };
    const size_t num_vox = (size_t)gd[0] * gd[1] * gd[2];
    md_gpu_texture_t tex = md_gpu_texture_create(stream, &(md_gpu_texture_desc_t){
        .type = MD_GPU_TEX_3D, .format = MD_GPU_FORMAT_R32_FLOAT, .usage = MD_GPU_TEX_STORAGE,
        .width = (uint32_t)gd[0], .height = (uint32_t)gd[1], .depth_or_layers = (uint32_t)gd[2],
    });
    md_gpu_mem_t rb = md_gpu_malloc(stream, MD_GPU_MEM_HOST_READ, sizeof(float) * num_vox);
    ASSERT_TRUE(tex && rb.cpu);
    float* ref = (float*)md_temp_alloc_array(temp, float, num_vox);
    float* acc = (float*)md_temp_alloc_array(temp, float, num_vox);
    float* nan_buf = (float*)md_temp_alloc_array(temp, float, num_vox);

    // Evaluates into `dst`; mo_first selects the first coefficient row.
    #define RUN_ORBITALS(dst, first, count, mode_, algo_, exact_, w_)                                   \
        do {                                                                                           \
            md_gto_gpu_orbital_desc_t od = {                                                           \
                .basis = gb, .atom_xyz = atoms, .coeff = coeff + sizeof(float) * num_ao * (first),     \
                .out_tex = tex, .grid = &grid, .sample_offset = {0.5f, 0.5f, 0.5f},                    \
                .num_orbitals = (count), .eval_mode = (mode_), .op = MD_GTO_OP_SET,                    \
                .weights = (w_), .algorithm = (algo_),                                                 \
                .exact_screening = (exact_), .scratch_bytes = 256 * 1024,                              \
            };                                                                                         \
            gto_test_poison(stream, tex, nan_buf, num_vox);                                            \
            md_gto_gpu_orbital_launch(stream, &od);                                                    \
            md_gpu_copy_from_texture(stream, rb.gpu, tex, NULL);                                       \
            md_gpu_stream_sync(stream);                                                                \
            md_memcpy((dst), rb.cpu, sizeof(float) * num_vox);                                            \
        } while (0)

    typedef struct { md_gto_gpu_orbital_algo_t algo; bool exact; const char* name; } cfg_t;
    const cfg_t cfgs[] = {
        { MD_GTO_GPU_ORBITAL_ALGO_DEFAULT, false, "default" },
        { MD_GTO_GPU_ORBITAL_ALGO_SHELL,   true,  "shell exact" },
        { MD_GTO_GPU_ORBITAL_ALGO_SHELL,   false, "shell" },
        { MD_GTO_GPU_ORBITAL_ALGO_GEMM,    false, "gemm" },
    };
    typedef struct { size_t first, count; md_gto_eval_mode_t mode; const char* name; } set_t;
    const set_t sets[] = {
        { 4, 1, MD_GTO_EVAL_MODE_PSI,         "1 orbital, psi" },
        { 0, 6, MD_GTO_EVAL_MODE_PSI_SQUARED, "6 orbitals, psi^2" },
        { 0, 12, MD_GTO_EVAL_MODE_PSI_SQUARED, "12 orbitals, psi^2" },
        { 0, num_mo, MD_GTO_EVAL_MODE_PSI,    "all orbitals, psi" },
    };
    // every orbital at every voxel's centre, on the CPU in double: psi[v * num_mo + m]
    double* psi = (double*)md_temp_alloc_array(temp, double, num_vox * num_mo);
    {
        double* ao = (double*)md_temp_alloc_array(temp, double, num_ao);
        for (int z = 0; z < gd[2]; ++z) for (int y = 0; y < gd[1]; ++y) for (int x = 0; x < gd[0]; ++x) {
            const double p[3] = { grid.origin.x + (x + 0.5) * grid.spacing.x, grid.origin.y + (y + 0.5) * grid.spacing.y, grid.origin.z + (z + 0.5) * grid.spacing.z };
            qm_test_ao_at(ao, NULL, &basis, atom_xyz, p);
            const size_t v = ((size_t)z * gd[1] + y) * gd[0] + x;
            for (size_t m = 0; m < num_mo; ++m) {
                double u = 0.0;
                for (size_t i = 0; i < num_ao; ++i) u += mo[m][i] * ao[i];
                psi[v * num_mo + m] = u;
            }
        }
    }
    for (size_t si = 0; si < MD_COUNTOF(sets); ++si) {
        const set_t* S = &sets[si];
        for (size_t v = 0; v < num_vox; ++v) {
            double r = 0.0;
            for (size_t m = S->first; m < S->first + S->count; ++m) r += S->mode == MD_GTO_EVAL_MODE_PSI ? psi[v * num_mo + m] : psi[v * num_mo + m] * psi[v * num_mo + m];
            ref[v] = (float)r;
        }
        double ref_max = 0.0;
        for (size_t v = 0; v < num_vox; ++v) {
            ASSERT_TRUE(gto_test_is_finite(ref[v]));
            ref_max = MD_MAX(ref_max, fabs(ref[v]));
        }
        EXPECT_GT(ref_max, 1.0e-3);
        for (size_t ci = 0; ci < MD_COUNTOF(cfgs); ++ci) {
            RUN_ORBITALS(acc, S->first, S->count, S->mode, cfgs[ci].algo, cfgs[ci].exact, 0);
            const double rel = gto_test_rel_diff(acc, ref, num_vox, ref_max);
            printf("orbitals [%s] %s: max |diff| / max |ref| = %.3e\n", S->name, cfgs[ci].name, rel);
            EXPECT_LT(rel, cfgs[ci].exact || cfgs[ci].algo == MD_GTO_GPU_ORBITAL_ALGO_GEMM ? 1.0e-5 : 1.0e-4);
        }
    }

    // Signed weights after squaring: sum_m w_m psi_m^2.
    {
        const size_t count = 10;
        for (size_t v = 0; v < num_vox; ++v) {
            double r = 0.0;
            for (size_t m = 0; m < count; ++m) r += w[m] * psi[v * num_mo + m] * psi[v * num_mo + m];
            ref[v] = (float)r;
        }
        double ref_max = 0.0;
        for (size_t v = 0; v < num_vox; ++v) ref_max = MD_MAX(ref_max, fabs(ref[v]));
        for (size_t ci = 1; ci < MD_COUNTOF(cfgs); ++ci) {
            RUN_ORBITALS(acc, 0, count, MD_GTO_EVAL_MODE_PSI_SQUARED, cfgs[ci].algo, cfgs[ci].exact, weights);
            const double rel = gto_test_rel_diff(acc, ref, num_vox, ref_max);
            printf("orbitals [10, signed weights] %s: max |diff| / max |ref| = %.3e\n", cfgs[ci].name, rel);
            EXPECT_LT(rel, cfgs[ci].exact || cfgs[ci].algo == MD_GTO_GPU_ORBITAL_ALGO_GEMM ? 1.0e-5 : 1.0e-4);
        }
    }
    #undef RUN_ORBITALS

    md_gpu_free(stream, rb.gpu);
    md_gpu_texture_destroy(tex);
    md_gpu_free(stream, weights);
    md_gpu_free(stream, coeff);
    md_gpu_free(stream, atoms);
    md_gto_gpu_basis_destroy(stream, gb);
    md_gpu_stream_sync(stream);
    md_gto_gpu_shutdown();
    qm_test_free(&t);
    md_temp_end(temp);
    md_gpu_device_destroy(device);
}


// max |a - ref| over every component / max |ref|, or DBL_MAX for a value of a not finite. a: RGBA (xyz the gradient),
// ref: xyz
static double gto_test_grad_rel_diff(const float* a, const double* ref, size_t n, double* out_ref_max) {
    double ref_max = 0.0, d = 0.0;
    for (size_t v = 0; v < n; ++v) for (int q = 0; q < 3; ++q) ref_max = MD_MAX(ref_max, fabs(ref[3 * v + q]));
    for (size_t v = 0; v < n; ++v) for (int q = 0; q < 3; ++q) {
        if (!gto_test_is_finite(a[4 * v + q])) return DBL_MAX;
        d = MD_MAX(d, fabs((double)a[4 * v + q] - ref[3 * v + q]));
    }
    if (out_ref_max) *out_ref_max = ref_max;
    return d / ref_max;
}

// The gradients the GPU evaluations write beside their values (out_grad), against the CPU's analytic ones in double at
// the voxels' centres: an orbital (psi), its magnitude (ABS: sign(psi) grad psi), a sum of two launches (ADD), signed
// weights of squares (sum w 2 psi grad psi), the density (ELF's passes: 2 sum grad phi D phi); and the normals packed
// as RGB10A2 (md_gto_gpu_gradient_pack) against the direction of the density's.
UTEST(gto, gradients_gpu_match_cpu) {
    md_gpu_device_t device = md_gpu_device_create(NULL);
    if (!device) {
        UTEST_SKIP(gto_test_no_device_reason());
    }
    md_gpu_stream_t stream = md_gpu_stream_default(device, MD_GPU_STREAM_COMPUTE);
    md_temp_scope_t temp = md_temp_begin();

    vlx_test_t t = {0};
    ASSERT_TRUE(vlx_test_load(&t, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/vlx/h2o.h5"), MD_MEGABYTES(32)));
    const size_t num_atoms = t.sys.atom.count;
    float* atom_xyz = (float*)md_temp_alloc_array(temp, float, 3 * num_atoms);
    ASSERT_EQ(vlx_test_atom_xyz_bohr(atom_xyz, 3 * num_atoms, &t), num_atoms);
    md_gto_basis_t basis = {0};
    ASSERT_TRUE(qm_test_basis(&basis, &t));
    const size_t num_ao = md_gto_basis_num_ao(&basis);

    const size_t num_mo = 8;
    double** mo = (double**)md_temp_alloc_array(temp, double*, num_mo);
    for (size_t m = 0; m < num_mo; ++m) {
        mo[m] = (double*)md_temp_alloc_array(temp, double, num_ao);
        ASSERT_EQ(qm_test_row(mo[m], num_ao, &t, MD_STR_LIT("orbital/alpha/coefficient"), m), num_ao);
    }
    size_t dim = 0;
    double* D = qm_test_density(&t, MD_STR_LIT("orbital/total/density"), &dim);
    if (!D) D = qm_test_density(&t, MD_STR_LIT("orbital/alpha/density"), &dim);
    ASSERT_TRUE(D != NULL);
    ASSERT_EQ(dim, num_ao);

    md_gto_gpu_initialize(device);
    md_gto_gpu_basis_t gb = md_gto_gpu_basis_create(stream, &(md_gto_gpu_basis_desc_t){ .basis = &basis, .cutoff = 1.0e-6 });
    ASSERT_TRUE(gb != NULL);
    md_gpu_addr_t atoms   = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, md_gto_gpu_atom_buffer_size(num_atoms)).gpu;
    md_gpu_addr_t coeff   = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, md_gto_gpu_coeff_size_mo(num_mo, num_ao)).gpu;
    md_gpu_addr_t weights = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(float) * num_mo).gpu;
    float w[8];
    for (size_t m = 0; m < num_mo; ++m) w[m] = (m & 1) ? -0.5f : 1.0f + 0.1f * (float)m;
    {
        float* p = (float*)md_gpu_upload_begin(stream, atoms, md_gto_gpu_atom_buffer_size(num_atoms));
        md_gto_gpu_atom_pack(p, atom_xyz, 0, num_atoms);
        md_gpu_upload_end(stream);
        p = (float*)md_gpu_upload_begin(stream, coeff, md_gto_gpu_coeff_size_mo(num_mo, num_ao));
        md_gto_gpu_coeff_pack_mo(p, (const double* const*)mo, NULL, num_mo, num_ao);
        md_gpu_upload_end(stream);
        md_gpu_upload(stream, weights, w, sizeof(float) * num_mo);
    }
    // the whole density matrix in tiles (every pair kept)
    md_gto_gpu_dmat_t dmw = qm_test_gpu_dmat_from_matrix(stream, &basis, atom_xyz, 0, D, 1.0e-300, 1.0e6);
    ASSERT_TRUE(dmw != NULL);

    const int gd[3] = { 37, 29, 34 };
    md_grid_t grid = {
        .orientation = md_float3x3_ident(),
        .origin  = md_float3_set(-5.5f, -4.3f, -5.0f),
        .spacing = md_float3_set(0.3f, 0.3f, 0.3f),
        .dim     = { gd[0], gd[1], gd[2] },
    };
    const size_t num_vox = (size_t)gd[0] * gd[1] * gd[2];
    const md_gpu_texture_desc_t td = { .type = MD_GPU_TEX_3D, .format = MD_GPU_FORMAT_R32_FLOAT, .usage = MD_GPU_TEX_STORAGE,
        .width = (uint32_t)gd[0], .height = (uint32_t)gd[1], .depth_or_layers = (uint32_t)gd[2] };
    md_gpu_texture_desc_t gdsc = td;
    gdsc.format = MD_GPU_FORMAT_RGBA32_FLOAT;
    md_gpu_texture_desc_t pdsc = td;
    pdsc.format = MD_GPU_FORMAT_R32_UINT;
    md_gpu_texture_t tex  = md_gpu_texture_create(stream, &td);
    md_gpu_texture_t gtex = md_gpu_texture_create(stream, &gdsc);
    md_gpu_texture_t ptex = md_gpu_texture_create(stream, &pdsc);
    md_gpu_mem_t rb  = md_gpu_malloc(stream, MD_GPU_MEM_HOST_READ, sizeof(float) * num_vox);
    md_gpu_mem_t rbg = md_gpu_malloc(stream, MD_GPU_MEM_HOST_READ, 4 * sizeof(float) * num_vox);
    md_gpu_mem_t rbp = md_gpu_malloc(stream, MD_GPU_MEM_HOST_READ, sizeof(uint32_t) * num_vox);
    ASSERT_TRUE(tex && gtex && ptex && rb.cpu && rbg.cpu && rbp.cpu);

    // the CPU's, in double: psi and grad psi of each orbital, rho and grad rho
    double* psi  = (double*)md_temp_alloc_array(temp, double, num_vox * num_mo);
    double* gpsi = (double*)md_temp_alloc_array(temp, double, 3 * num_vox * num_mo);
    double* rho  = (double*)md_temp_alloc_array(temp, double, num_vox);
    double* grho = (double*)md_temp_alloc_array(temp, double, 3 * num_vox);
    {
        double* ao  = (double*)md_temp_alloc_array(temp, double, num_ao);
        double* aog = (double*)md_temp_alloc_array(temp, double, 3 * num_ao);
        double* Dao = (double*)md_temp_alloc_array(temp, double, num_ao);
        for (int z = 0; z < gd[2]; ++z) for (int y = 0; y < gd[1]; ++y) for (int x = 0; x < gd[0]; ++x) {
            const double p[3] = { grid.origin.x + (x + 0.5) * 0.3, grid.origin.y + (y + 0.5) * 0.3, grid.origin.z + (z + 0.5) * 0.3 };
            qm_test_ao_at(ao, aog, &basis, atom_xyz, p);
            const size_t v = ((size_t)z * gd[1] + y) * gd[0] + x;
            for (size_t m = 0; m < num_mo; ++m) {
                double u = 0.0, g[3] = {0, 0, 0};
                for (size_t i = 0; i < num_ao; ++i) {
                    u += mo[m][i] * ao[i];
                    for (int q = 0; q < 3; ++q) g[q] += mo[m][i] * aog[3 * i + q];
                }
                psi[v * num_mo + m] = u;
                for (int q = 0; q < 3; ++q) gpsi[3 * (v * num_mo + m) + q] = g[q];
            }
            double r = 0.0, g[3] = {0, 0, 0};
            for (size_t i = 0; i < num_ao; ++i) {
                double u = 0.0;
                for (size_t j = 0; j < num_ao; ++j) u += D[i * num_ao + j] * ao[j];
                Dao[i] = u;
                r += ao[i] * u;
                for (int q = 0; q < 3; ++q) g[q] += 2.0 * aog[3 * i + q] * u;
            }
            rho[v] = r;
            for (int q = 0; q < 3; ++q) grho[3 * v + q] = g[q];
        }
    }

    float*  val  = (float*)md_temp_alloc_array(temp, float, num_vox);
    float*  vref = (float*)md_temp_alloc_array(temp, float, num_vox);
    double* gref = (double*)md_temp_alloc_array(temp, double, 3 * num_vox);
    float*  nan_buf = (float*)md_temp_alloc_array(temp, float, 4 * num_vox);
    #define GT_READ()                                                                     \
        do {                                                                              \
            md_gpu_copy_from_texture(stream, rb.gpu, tex, NULL);                          \
            md_gpu_copy_from_texture(stream, rbg.gpu, gtex, NULL);                        \
            md_gpu_stream_sync(stream);                                                   \
            md_memcpy(val, rb.cpu, sizeof(float) * num_vox);                              \
        } while (0)
    #define GT_CHECK(name, tol)                                                           \
        do {                                                                              \
            double vmax = 0.0, gmax = 0.0;                                                \
            for (size_t v_ = 0; v_ < num_vox; ++v_) vmax = MD_MAX(vmax, fabs(vref[v_]));  \
            const double rv = gto_test_rel_diff(val, vref, num_vox, vmax);                \
            const double rg = gto_test_grad_rel_diff((const float*)rbg.cpu, gref, num_vox, &gmax); \
            printf("gradients [%s]: value %.3e, gradient %.3e (max |grad| %.3g)\n", name, rv, rg, gmax); \
            EXPECT_LT(rv, tol);                                                           \
            EXPECT_LT(rg, 3.0 * (tol));     /* three components summed in float */        \
        } while (0)

    // the orbitals, by the shell kernel with its gradient
    #define GT_ORB(first, count, mode_, op_, w_)                                          \
        do {                                                                              \
            md_gto_gpu_orbital_desc_t od = {                                              \
                .basis = gb, .atom_xyz = atoms, .coeff = coeff + sizeof(float) * num_ao * (first), \
                .out_tex = tex, .out_grad = gtex, .grid = &grid, .sample_offset = {0.5f, 0.5f, 0.5f}, \
                .num_orbitals = (count), .eval_mode = (mode_), .op = (op_), .weights = (w_), \
                .exact_screening = true,                                                  \
            };                                                                            \
            md_gto_gpu_orbital_launch(stream, &od);                                       \
        } while (0)

    {   // one orbital
        gto_test_poison(stream, tex, nan_buf, num_vox);
        gto_test_poison(stream, gtex, nan_buf, 4 * num_vox);
        GT_ORB(4, 1, MD_GTO_EVAL_MODE_PSI, MD_GTO_OP_SET, 0);
        GT_READ();
        for (size_t v = 0; v < num_vox; ++v) {
            vref[v] = (float)psi[v * num_mo + 4];
            for (int q = 0; q < 3; ++q) gref[3 * v + q] = gpsi[3 * (v * num_mo + 4) + q];
        }
        GT_CHECK("psi", 1.0e-5);
    }
    {   // its magnitude
        GT_ORB(4, 1, MD_GTO_EVAL_MODE_PSI, MD_GTO_OP_SET | MD_GTO_OP_ABS, 0);
        GT_READ();
        for (size_t v = 0; v < num_vox; ++v) {
            const double x = psi[v * num_mo + 4];
            const double sg = x > 0.0 ? 1.0 : x < 0.0 ? -1.0 : 0.0;
            vref[v] = (float)fabs(x);
            for (int q = 0; q < 3; ++q) gref[3 * v + q] = sg * gpsi[3 * (v * num_mo + 4) + q];
        }
        GT_CHECK("|psi|", 1.0e-5);
    }
    {   // two orbitals, as a set and an add
        GT_ORB(2, 1, MD_GTO_EVAL_MODE_PSI, MD_GTO_OP_SET, 0);
        GT_ORB(3, 1, MD_GTO_EVAL_MODE_PSI, MD_GTO_OP_ADD, 0);
        GT_READ();
        for (size_t v = 0; v < num_vox; ++v) {
            vref[v] = (float)(psi[v * num_mo + 2] + psi[v * num_mo + 3]);
            for (int q = 0; q < 3; ++q) gref[3 * v + q] = gpsi[3 * (v * num_mo + 2) + q] + gpsi[3 * (v * num_mo + 3) + q];
        }
        GT_CHECK("psi_2 + psi_3 (add)", 1.0e-5);
    }
    {   // signed weights of squares, several orbitals a pass
        GT_ORB(0, num_mo, MD_GTO_EVAL_MODE_PSI_SQUARED, MD_GTO_OP_SET, weights);
        GT_READ();
        for (size_t v = 0; v < num_vox; ++v) {
            double r = 0.0, g[3] = {0, 0, 0};
            for (size_t m = 0; m < num_mo; ++m) {
                const double x = psi[v * num_mo + m];
                r += w[m] * x * x;
                for (int q = 0; q < 3; ++q) g[q] += w[m] * 2.0 * x * gpsi[3 * (v * num_mo + m) + q];
            }
            vref[v] = (float)r;
            for (int q = 0; q < 3; ++q) gref[3 * v + q] = g[q];
        }
        GT_CHECK("sum w psi^2", 1.0e-5);
    }
    {   // the density, a launch and a job of the packed matrix, and a launch of it in tiles (a dmat)
        md_gto_gpu_dmat_t dm = qm_test_gpu_dmat_from_matrix(stream, &basis, atom_xyz, 0, D, 1.0e-6, 0.0);
        ASSERT_TRUE(dm != NULL);
        for (int job = 0; job < 3; ++job) {
            gto_test_poison(stream, tex, nan_buf, num_vox);
            gto_test_poison(stream, gtex, nan_buf, 4 * num_vox);
            md_gto_gpu_density_desc_t dd = {
                .basis = gb, .atom_xyz = atoms, .dmat = job == 2 ? dm : dmw,
                .out_tex = tex, .out_grad = gtex, .grid = &grid,
                .sample_offset = {0.5f, 0.5f, 0.5f}, .op = MD_GTO_OP_SET, .scratch_bytes = 256 * 1024,
            };
            if (job == 1) {
                md_gto_gpu_job_t* j = md_gto_gpu_density_job_begin(stream, &dd);
                ASSERT_TRUE(j != NULL);
                while (!md_gto_gpu_job_poll(j, false)) {}
                md_gto_gpu_job_end(j);
            } else {
                md_gto_gpu_density_launch(stream, &dd);
            }
            GT_READ();
            for (size_t v = 0; v < num_vox; ++v) {
                vref[v] = (float)rho[v];
                for (int q = 0; q < 3; ++q) gref[3 * v + q] = grho[3 * v + q];
            }
            GT_CHECK(job == 1 ? "density (job)" : job == 2 ? "density (dmat)" : "density", 1.0e-5);
        }
        md_gto_gpu_dmat_destroy(stream, dm);
    }
    {   // the normals of the density's gradient, packed: the direction of what was evaluated (gtex) to 10 bits, at
        // every voxel; and that of the CPU's where the density is in the range of its isosurfaces (1e-4 to 1)
        md_gto_gpu_gradient_pack(stream, gtex, ptex, &grid);
        md_gpu_copy_from_texture(stream, rbp.gpu, ptex, NULL);
        md_gpu_stream_sync(stream);
        const uint32_t* pk = (const uint32_t*)rbp.cpu;
        const float*    gg = (const float*)rbg.cpu;
        double max_pack = 0.0, max_cpu = 0.0;
        size_t counted = 0, iso = 0, bad_alpha = 0;
        for (size_t v = 0; v < num_vox; ++v) {
            const double g[3] = { gg[4 * v], gg[4 * v + 1], gg[4 * v + 2] };
            const double gl = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
            const uint32_t u = pk[v];
            if ((u >> 30) != 3u) { bad_alpha += gl > 0.0; continue; }
            double n[3] = { (double)(u & 1023u), (double)((u >> 10) & 1023u), (double)((u >> 20) & 1023u) };
            double nl = 0.0;
            for (int q = 0; q < 3; ++q) { n[q] = n[q] / 1023.0 * 2.0 - 1.0; nl += n[q] * n[q]; }
            nl = sqrt(nl);
            double c = 0.0;
            for (int q = 0; q < 3; ++q) c += n[q] / nl * g[q] / gl;
            max_pack = MD_MAX(max_pack, acos(MD_MIN(1.0, MD_MAX(-1.0, c))));
            counted++;
            if (rho[v] >= 1.0e-4 && rho[v] <= 1.0) {
                const double* r = grho + 3 * v;
                const double rl = sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
                double cr = 0.0;
                for (int q = 0; q < 3; ++q) cr += n[q] / nl * r[q] / rl;
                max_cpu = MD_MAX(max_cpu, acos(MD_MIN(1.0, MD_MAX(-1.0, cr))));
                iso++;
            }
        }
        printf("gradients [packed normals]: %zu voxels, max angle %.3e rad to the evaluated gradient; %zu in the isosurfaces' range, "
               "%.3e rad to the CPU's; %zu without a direction\n", counted, max_pack, iso, max_cpu, bad_alpha);
        EXPECT_GT(counted, num_vox / 2);
        EXPECT_LT(max_pack, 3.0e-3);    // 10 bits: a step of 2 / 1023 a component
        EXPECT_GT(iso, (size_t)1000);
        EXPECT_LT(max_cpu, 5.0e-3);
        EXPECT_EQ(bad_alpha, (size_t)0);
    }
    #undef GT_ORB
    #undef GT_CHECK
    #undef GT_READ

    md_gpu_free(stream, rbp.gpu);
    md_gpu_free(stream, rbg.gpu);
    md_gpu_free(stream, rb.gpu);
    md_gpu_texture_destroy(ptex);
    md_gpu_texture_destroy(gtex);
    md_gpu_texture_destroy(tex);
    md_gpu_free(stream, weights);
    md_gto_gpu_dmat_destroy(stream, dmw);
    md_gpu_free(stream, coeff);
    md_gpu_free(stream, atoms);
    md_gto_gpu_basis_destroy(stream, gb);
    md_gpu_stream_sync(stream);
    md_gto_gpu_shutdown();
    qm_test_free(&t);
    md_temp_end(temp);
    md_gpu_device_destroy(device);
}
#endif

// The amide / ne / myjob cube comparisons used to sit here, disabled. They were removed with the
// md_vlx object API they were written against: they called a compare_vlx_and_cube() that no longer
// exists and reference *_homo.cube / *_lumo.cube files that are not in test_data, so there was
// nothing to re-enable. gto.h2o_lumo_cpu is the live version of the same check.

