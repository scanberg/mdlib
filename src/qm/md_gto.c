#include <md_gto.h>
#include <md_gto_dmat.h>
#include <md_system.h>

#include <core/md_platform.h>

#include <core/md_log.h>
#include <core/md_os.h>
#include <core/md_simd.h>
#include <core/md_sort.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_str.h>
#include <core/md_format.h>
#include <core/md_array.h>
#include <core/md_common.h>
#include <core/md_executor.h>
#include <core/md_vec_math.h>
#include <core/md_grid.h>

#include <stdbool.h>
#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

static inline void world_to_model_matrix(float out_mat[4][4], const md_grid_t* grid) {
    // There is no scaling applied in this transformation, only rotation and translation
    out_mat[0][0] = grid->orientation.elem[0][0];
    out_mat[0][1] = grid->orientation.elem[1][0];
    out_mat[0][2] = grid->orientation.elem[2][0];
    out_mat[0][3] = 0.0f;
    out_mat[1][0] = grid->orientation.elem[0][1];
    out_mat[1][1] = grid->orientation.elem[1][1];
    out_mat[1][2] = grid->orientation.elem[2][1];
    out_mat[1][3] = 0.0f;
    out_mat[2][0] = grid->orientation.elem[0][2];
    out_mat[2][1] = grid->orientation.elem[1][2];
    out_mat[2][2] = grid->orientation.elem[2][2];
    out_mat[2][3] = 0.0f;
    out_mat[3][0] = -grid->orientation.elem[0][0] * grid->origin.elem[0] - grid->orientation.elem[0][1] * grid->origin.elem[1] - grid->orientation.elem[0][2] * grid->origin.elem[2],
    out_mat[3][1] = -grid->orientation.elem[1][0] * grid->origin.elem[0] - grid->orientation.elem[1][1] * grid->origin.elem[1] - grid->orientation.elem[1][2] * grid->origin.elem[2],
    out_mat[3][2] = -grid->orientation.elem[2][0] * grid->origin.elem[0] - grid->orientation.elem[2][1] * grid->origin.elem[1] - grid->orientation.elem[2][2] * grid->origin.elem[2],
    out_mat[3][3] = 1.0f;
}

static inline void index_to_world_matrix(float out_mat[4][4], const md_grid_t* grid, const float sample_offset[3]) {
    out_mat[0][0] = grid->orientation.elem[0][0] * grid->spacing.elem[0];
    out_mat[0][1] = grid->orientation.elem[0][1] * grid->spacing.elem[0];
    out_mat[0][2] = grid->orientation.elem[0][2] * grid->spacing.elem[0];
    out_mat[0][3] = 0.0f;
    out_mat[1][0] = grid->orientation.elem[1][0] * grid->spacing.elem[1];
    out_mat[1][1] = grid->orientation.elem[1][1] * grid->spacing.elem[1];
    out_mat[1][2] = grid->orientation.elem[1][2] * grid->spacing.elem[1];
    out_mat[1][3] = 0.0f;
    out_mat[2][0] = grid->orientation.elem[2][0] * grid->spacing.elem[2];
    out_mat[2][1] = grid->orientation.elem[2][1] * grid->spacing.elem[2];
    out_mat[2][2] = grid->orientation.elem[2][2] * grid->spacing.elem[2];
    out_mat[2][3] = 0.0f;
    out_mat[3][0] = grid->origin.elem[0];
    out_mat[3][1] = grid->origin.elem[1];
    out_mat[3][2] = grid->origin.elem[2];
    out_mat[3][3] = 1.0f;

    // Incorporate a half voxel offset to move to voxel centers
    out_mat[3][0] += sample_offset[0] * (out_mat[0][0] + out_mat[1][0] + out_mat[2][0]);
    out_mat[3][1] += sample_offset[1] * (out_mat[0][1] + out_mat[1][1] + out_mat[2][1]);
    out_mat[3][2] += sample_offset[2] * (out_mat[0][2] + out_mat[1][2] + out_mat[2][2]);
}

// ---------------------------------------------------------------------------
// Spherical→Cartesian expansion tables
// Converts md_gto_basis_t (radial shells, pure radial coefficients) into the
// Cartesian layout used by evaluators.
// Coupling coefficients and Cartesian (l,m,n) tables ported from VeloxChem.
// ---------------------------------------------------------------------------

typedef uint8_t gto_lmn_t[3];

static const gto_lmn_t gto_S_lmn[1]  = {{0,0,0}};
static const gto_lmn_t gto_P_lmn[3]  = {{1,0,0},{0,1,0},{0,0,1}};
static const gto_lmn_t gto_D_lmn[6]  = {{2,0,0},{1,1,0},{1,0,1},{0,2,0},{0,1,1},{0,0,2}};
static const gto_lmn_t gto_F_lmn[10] = {{3,0,0},{2,1,0},{2,0,1},{1,2,0},{1,1,1},{1,0,2},{0,3,0},{0,2,1},{0,1,2},{0,0,3}};
static const gto_lmn_t gto_G_lmn[15] = {{4,0,0},{3,1,0},{3,0,1},{2,2,0},{2,1,1},{2,0,2},{1,3,0},{1,2,1},{1,1,2},{1,0,3},{0,4,0},{0,3,1},{0,2,2},{0,1,3},{0,0,4}};

#define GTO_d3  3.464101615137754587
#define GTO_f5  1.581138830084189666
#define GTO_f15 7.745966692414833770
#define GTO_f3  1.224744871391589049
#define GTO_g35 (4.0 * 5.916079783099616042)
#define GTO_g17 (4.0 * 4.183300132670377739)
#define GTO_g5  (4.0 * 2.236067977499789696)
#define GTO_g2  (4.0 * 1.581138830084189666)

static const double  gto_S_factors[] = {1.0};
static const uint8_t gto_S_indices[] = {0};
static const uint8_t gto_S_num_fac[] = {1};

static const double  gto_P_factors[] = {1.0, 1.0, 1.0};
static const uint8_t gto_P_indices[] = {1, 2, 0};
static const uint8_t gto_P_offsets[] = {0, 1, 2};
static const uint8_t gto_P_num_fac[] = {1, 1, 1};

static const double  gto_D_factors[] = {GTO_d3, GTO_d3, -1.0, -1.0, 2.0, GTO_d3, 0.5*GTO_d3, -0.5*GTO_d3};
static const uint8_t gto_D_indices[] = {1, 4, 0, 3, 5, 2, 0, 3};
static const uint8_t gto_D_offsets[] = {0, 1, 2, 5, 6};
static const uint8_t gto_D_num_fac[] = {1, 1, 3, 1, 2};

static const double  gto_F_factors[] = {3.0*GTO_f5, -GTO_f5, GTO_f15, 4.0*GTO_f3, -GTO_f3, -GTO_f3, 2.0, -3.0, -3.0, 4.0*GTO_f3, -GTO_f3, -GTO_f3, 0.5*GTO_f15, -0.5*GTO_f15, GTO_f5, -3.0*GTO_f5};
static const uint8_t gto_F_indices[] = {1, 6, 4, 8, 1, 6, 9, 2, 7, 5, 0, 3, 2, 7, 0, 3};
static const uint8_t gto_F_offsets[] = {0, 2, 3, 6, 9, 12, 14};
static const uint8_t gto_F_num_fac[] = {2, 1, 3, 3, 3, 2, 2};

static const double gto_G_factors[] = {
    GTO_g35, -GTO_g35, 3.0*GTO_g17, -GTO_g17, 6.0*GTO_g5, -GTO_g5, -GTO_g5, 4.0*GTO_g2, -3.0*GTO_g2, -3.0*GTO_g2,
    8.0, 3.0, 3.0, 6.0, -24.0, -24.0, 4.0*GTO_g2, -3.0*GTO_g2, -3.0*GTO_g2, 3.0*GTO_g5,
    -3.0*GTO_g5, -0.5*GTO_g5, 0.5*GTO_g5, GTO_g17, -3.0*GTO_g17, 0.25*GTO_g35, 0.25*GTO_g35, -1.50*GTO_g35};
static const uint8_t gto_G_indices[] = {1, 6, 4, 11, 8, 1, 6, 13, 4, 11, 14, 0, 10, 3, 5, 12, 9, 2, 7, 5, 12, 0, 10, 2, 7, 0, 10, 3};
static const uint8_t gto_G_offsets[] = {0, 2, 4, 7, 10, 16, 19, 23, 25};
static const uint8_t gto_G_num_fac[] = {2, 2, 3, 3, 6, 3, 4, 2, 3};

#undef GTO_d3
#undef GTO_f5
#undef GTO_f15
#undef GTO_f3
#undef GTO_g35
#undef GTO_g17
#undef GTO_g5
#undef GTO_g2

static inline int gto_sph_num_factors(int l, int isph) {
    switch (l) {
    case 0: return gto_S_num_fac[isph];
    case 1: return gto_P_num_fac[isph];
    case 2: return gto_D_num_fac[isph];
    case 3: return gto_F_num_fac[isph];
    case 4: return gto_G_num_fac[isph];
    default: MD_ASSERT(false); return 0;
    }
}

static inline const double* gto_sph_factors(int l, int isph) {
    switch (l) {
    case 0: return gto_S_factors;
    case 1: return gto_P_factors + gto_P_offsets[isph];
    case 2: return gto_D_factors + gto_D_offsets[isph];
    case 3: return gto_F_factors + gto_F_offsets[isph];
    case 4: return gto_G_factors + gto_G_offsets[isph];
    default: MD_ASSERT(false); return NULL;
    }
}

static inline const uint8_t* gto_sph_indices(int l, int isph) {
    switch (l) {
    case 0: return gto_S_indices;
    case 1: return gto_P_indices + gto_P_offsets[isph];
    case 2: return gto_D_indices + gto_D_offsets[isph];
    case 3: return gto_F_indices + gto_F_offsets[isph];
    case 4: return gto_G_indices + gto_G_offsets[isph];
    default: MD_ASSERT(false); return NULL;
    }
}

static inline const gto_lmn_t* gto_cart_lmn(int l) {
    switch (l) {
    case 0: return gto_S_lmn;
    case 1: return gto_P_lmn;
    case 2: return gto_D_lmn;
    case 3: return gto_F_lmn;
    case 4: return gto_G_lmn;
    default: MD_ASSERT(false); return NULL;
    }
}

// ---------------------------------------------------------------------------
// Cartesian AO helpers  (see the AO CONVENTION block in md_gto.h)
// ---------------------------------------------------------------------------

// (2n-1)!! with (-1)!! == 1.
static inline double gto_double_factorial_odd(int n) {
    double r = 1.0;
    for (int k = 2 * n - 1; k > 1; k -= 2) r *= (double)k;
    return r;
}

double md_gto_cart_norm_factor(int i, int j, int k) {
    double d = gto_double_factorial_odd(i) * gto_double_factorial_odd(j) * gto_double_factorial_odd(k);
    return 1.0 / sqrt(d);
}

bool md_gto_cart_ijk(int* out_i, int* out_j, int* out_k, uint32_t l, uint32_t cart_idx) {
    if (l > MD_GTO_MAX_ANGULAR_MOMENTUM || cart_idx >= md_gto_num_cart_ao(l)) return false;
    const gto_lmn_t* lmn = gto_cart_lmn((int)l);
    if (out_i) *out_i = lmn[cart_idx][0];
    if (out_j) *out_j = lmn[cart_idx][1];
    if (out_k) *out_k = lmn[cart_idx][2];
    return true;
}

// Per-(l, cart_idx) normalization factor, matching the lmn tables above.
static inline double gto_cart_norm(int l, int ic) {
    const gto_lmn_t* lmn = gto_cart_lmn(l);
    return md_gto_cart_norm_factor(lmn[ic][0], lmn[ic][1], lmn[ic][2]);
}

size_t md_gto_basis_num_ao(const md_gto_basis_t* basis) {
    if (!basis) return 0;
    size_t n = 0;
    for (uint32_t si = 0; si < basis->num_shells; si++) {
        n += md_gto_num_cart_ao(basis->shells[si].l);
    }
    return n;
}

size_t md_gto_basis_ao_to_atom(uint32_t* out_atom_idx, const md_gto_basis_t* basis) {
    if (!out_atom_idx || !basis) return 0;
    size_t k = 0;
    for (uint32_t si = 0; si < basis->num_shells; si++) {
        const uint32_t n = md_gto_num_cart_ao(basis->shells[si].l);
        for (uint32_t q = 0; q < n; ++q) {
            out_atom_idx[k++] = basis->shells[si].atom_idx;
        }
    }
    return k;
}

size_t md_gto_basis_num_sph_ao(const md_gto_basis_t* basis) {
    if (!basis) return 0;
    size_t n = 0;
    for (uint32_t si = 0; si < basis->num_shells; si++) {
        n += md_gto_num_sph_ao(basis->shells[si].l);
    }
    return n;
}

// Scatter one shell's spherical coefficients onto its Cartesian AOs.
// c_cart[m] = ( sum_isph c_sph[isph] * coupling(isph -> m) ) / f(m)
// The division by f undoes the normalization that the evaluator re-applies, so
// the represented function is unchanged.
static void gto_shell_sph_to_cart(double* out_cart, const double* in_sph, int l) {
    const int ncart = (int)md_gto_num_cart_ao((uint32_t)l);
    const int nsph  = (int)md_gto_num_sph_ao((uint32_t)l);

    for (int m = 0; m < ncart; ++m) out_cart[m] = 0.0;

    for (int isph = 0; isph < nsph; isph++) {
        const double   c      = in_sph[isph];
        const int      ncomp  = gto_sph_num_factors(l, isph);
        const double*  fcarts = gto_sph_factors(l, isph);
        const uint8_t* sidx   = gto_sph_indices(l, isph);
        for (int ic = 0; ic < ncomp; ic++) {
            out_cart[sidx[ic]] += c * fcarts[ic];
        }
    }

    for (int m = 0; m < ncart; ++m) out_cart[m] /= gto_cart_norm(l, m);
}

size_t md_gto_sph_to_cart_vector(double* out_cart, const double* in_sph, const md_gto_basis_t* basis) {
    if (!out_cart || !in_sph || !basis) return 0;
    size_t si_off = 0, ci_off = 0;
    for (uint32_t si = 0; si < basis->num_shells; si++) {
        const int l = (int)basis->shells[si].l;
        if (l > MD_GTO_MAX_ANGULAR_MOMENTUM) return 0;
        gto_shell_sph_to_cart(out_cart + ci_off, in_sph + si_off, l);
        si_off += md_gto_num_sph_ao((uint32_t)l);
        ci_off += md_gto_num_cart_ao((uint32_t)l);
    }
    return ci_off;
}

#define GTO_MAX_SPH_PER_SHELL  (2 * MD_GTO_MAX_ANGULAR_MOMENTUM + 1)
#define GTO_MAX_CART_PER_SHELL (((MD_GTO_MAX_ANGULAR_MOMENTUM + 1) * (MD_GTO_MAX_ANGULAR_MOMENTUM + 2)) / 2)
#define GTO_MAX_FACTORS        8

// The nonzero entries of one column of the per-shell transform, i.e. everything
// spherical function 'isph' contributes to:
//     c_cart[out_idx[t]] += out_w[t] * c_sph[isph]
// Returns the number of entries. A d function touches at most 3 monomials out of 6,
// so iterating these instead of a dense block skips most of the arithmetic.
static int gto_sph_cart_entries(uint8_t* out_idx, double* out_w, int l, int isph) {
    const int      ncomp  = gto_sph_num_factors(l, isph);
    const double*  fcarts = gto_sph_factors(l, isph);
    const uint8_t* sidx   = gto_sph_indices(l, isph);

    for (int t = 0; t < ncomp; ++t) {
        out_idx[t] = sidx[t];
        out_w[t]   = fcarts[t] / gto_cart_norm(l, sidx[t]);
    }
    return ncomp;
}

// M_cart = T^T * M_sph * T.
//
// T is block diagonal (a shell's spherical functions only touch that same shell's
// Cartesian AOs) and each block is sparse (8 nonzeros out of 5x6 for d, 16 of 7x10
// for f). Both are exploited:
//
//   pass 1  A = M[rows of shell I] * T     -- sparse scatter, one shell-row block
//   pass 2  out[rows of shell I] = T_I^T * A  -- AXPY over full rows
//
// Cost is ~3*N^2 rather than the ~30*N^2 of dense small-block multiplies, and both
// inner loops are contiguous, which matters a lot in unoptimized builds. Scratch is
// bounded by (2l+1) rows, a few hundred KB, independent of N.
//
// Symmetry is NOT assumed, so this stays correct for a non-symmetric input.
size_t md_gto_sph_to_cart_matrix(double* out_cart, const double* in_sph, const md_gto_basis_t* basis) {
    if (!out_cart || !in_sph || !basis) return 0;

    const size_t n_sph  = md_gto_basis_num_sph_ao(basis);
    const size_t n_cart = md_gto_basis_num_ao(basis);
    if (n_sph == 0 || n_cart == 0) return 0;

    for (uint32_t si = 0; si < basis->num_shells; si++) {
        if (basis->shells[si].l > MD_GTO_MAX_ANGULAR_MOMENTUM) return 0;
    }

    md_temp_scope_t temp = md_temp_begin();

    size_t* sph_off  = (size_t*)md_temp_alloc(temp, sizeof(size_t) * basis->num_shells);
    size_t* cart_off = (size_t*)md_temp_alloc(temp, sizeof(size_t) * basis->num_shells);
    // At most (2l+1) rows of the intermediate are live at a time.
    double* A        = (double*)md_temp_alloc(temp, sizeof(double) * GTO_MAX_SPH_PER_SHELL * n_cart);

    if (!sph_off || !cart_off || !A) {
        MD_LOG_ERROR("Failed to allocate scratch for spherical to Cartesian matrix conversion");
        md_temp_end(temp);
        return 0;
    }

    {
        size_t so = 0, co = 0;
        for (uint32_t si = 0; si < basis->num_shells; si++) {
            sph_off[si]  = so;
            cart_off[si] = co;
            so += md_gto_num_sph_ao(basis->shells[si].l);
            co += md_gto_num_cart_ao(basis->shells[si].l);
        }
    }

    uint8_t ent_idx[GTO_MAX_FACTORS];
    double  ent_w  [GTO_MAX_FACTORS];

    for (uint32_t si = 0; si < basis->num_shells; si++) {
        const int li     = (int)basis->shells[si].l;
        const int nsph_i = (int)md_gto_num_sph_ao((uint32_t)li);
        const int ncrt_i = (int)md_gto_num_cart_ao((uint32_t)li);

        // Pass 1: right-multiply this shell's rows of M by T.
        // gto_shell_sph_to_cart() writes (and zeroes) exactly one shell block, so the
        // shell loop below covers every column of A without a separate clear.
        for (int p = 0; p < nsph_i; ++p) {
            const double* m_row = in_sph + (sph_off[si] + (size_t)p) * n_sph;
            double*       a_row = A + (size_t)p * n_cart;
            for (uint32_t sj = 0; sj < basis->num_shells; sj++) {
                gto_shell_sph_to_cart(a_row + cart_off[sj], m_row + sph_off[sj], (int)basis->shells[sj].l);
            }
        }

        // Pass 2: left-multiply by T_I^T, accumulating into the output rows.
        for (int a = 0; a < ncrt_i; ++a) {
            md_memset(out_cart + (cart_off[si] + (size_t)a) * n_cart, 0, sizeof(double) * n_cart);
        }

        for (int p = 0; p < nsph_i; ++p) {
            const double* a_row = A + (size_t)p * n_cart;
            const int     ncomp = gto_sph_cart_entries(ent_idx, ent_w, li, p);

            for (int t = 0; t < ncomp; ++t) {
                double*      o_row = out_cart + (cart_off[si] + (size_t)ent_idx[t]) * n_cart;
                const double w     = ent_w[t];
                for (size_t c = 0; c < n_cart; ++c) {
                    o_row[c] += w * a_row[c];
                }
            }
        }
    }

    md_temp_end(temp);
    return n_cart;
}

// ---------------------------------------------------------------------------------------------
// Orbitals, spherical -> Cartesian, in blocks of orbitals
// ---------------------------------------------------------------------------------------------
// It is a transposition as much as a conversion (an AO major file has to become rows of orbitals), so
// it is blocked on both sides. A block is GTO_S2C_NB orbitals; per block the shells are taken a tile
// at a time, a tile being the shells that fit in GTO_S2C_CW Cartesian AOs. Per shell its spherical
// coefficients of the block are read - a run of GTO_S2C_NB values each when the input is contiguous
// along the orbitals - transformed into its Cartesian ones and put into the tile; the full tile then
// goes out as one run per orbital, with non-temporal stores, since nothing reads the output soon. So
// both sides move in runs of a KB or two rather than a value per row, and the output is not read for
// ownership first. Every input value is read once and every output value written once. The threads
// take blocks from a counter.
//
// The 9072 x 9072 coefficients of the protein test case (s, p and d shells), on a 2 core VM: about
// 0.3 s. Writing each shell's values straight into the rows of 64 orbitals instead of through a tile
// took twice that; the separate permutation and transposition this replaced took 2.0 s, and the
// conversion after them 1.5 s.
#define GTO_S2C_NB          256
#define GTO_S2C_CW          128

typedef struct gto_s2c_entries_t {
    int     num;
    uint8_t idx[GTO_MAX_FACTORS];
    double  w  [GTO_MAX_FACTORS];
} gto_s2c_entries_t;

typedef struct gto_s2c_ctx_t {
    double*                  out;
    const double*            in;
    size_t                   mo_stride, ao_stride;
    const int*               perm;
    size_t                   num_mo, n_cart;
    const md_gto_shell_t*    shells;
    uint32_t                 num_shells;
    const uint32_t*          sph_off;
    const uint32_t*          cart_off;  // [num_shells + 1]
    const gto_s2c_entries_t* ent;       // [l][isph], GTO_MAX_SPH_PER_SHELL per l
    double*                  scratch;   // per thread_idx: GTO_S2C_SCRATCH doubles
} gto_s2c_ctx_t;

// A thread's scratch: the accumulators of a shell, a gathered input column and the tile written out
#define GTO_S2C_SCRATCH (GTO_MAX_CART_PER_SHELL * GTO_S2C_NB + GTO_S2C_NB + GTO_S2C_NB * GTO_S2C_CW)

// n values from src to dst, which is written and not read: non-temporal where it is 16 byte aligned
static inline void gto_s2c_stream(double* dst, const double* src, size_t n) {
    size_t i = 0;
    for (; i < n && ((uintptr_t)(dst + i) & 15u); ++i) dst[i] = src[i];
    for (; i + 2 <= n; i += 2) md_mm_stream_pd(dst + i, md_mm_loadu_pd(src + i));
    for (; i < n; ++i) dst[i] = src[i];
}

// Blocks [b_beg, b_end) of orbitals, on the scratch of thread_idx (md_executor.h)
static void gto_s2c_blocks(void* arg, uint32_t b_beg, uint32_t b_end, uint32_t thread_idx) {
    const gto_s2c_ctx_t* c = (const gto_s2c_ctx_t*)arg;
    double* acc  = c->scratch + (size_t)thread_idx * GTO_S2C_SCRATCH;
    double* x    = acc + GTO_MAX_CART_PER_SHELL * GTO_S2C_NB;
    double* tile = x + GTO_S2C_NB;
    for (uint32_t b = b_beg; b < b_end; ++b) {
        const size_t m0 = (size_t)b * GTO_S2C_NB;
        const size_t nb = MD_MIN((size_t)GTO_S2C_NB, c->num_mo - m0);
        for (uint32_t s0 = 0; s0 < c->num_shells; ) {
            // the shells of this tile: at least one (no shell has more than GTO_S2C_CW Cartesian AOs)
            const uint32_t c0 = c->cart_off[s0];
            uint32_t s1 = s0 + 1;
            while (s1 < c->num_shells && c->cart_off[s1 + 1] - c0 <= GTO_S2C_CW) ++s1;
            for (uint32_t si = s0; si < s1; ++si) {
                const uint32_t l    = c->shells[si].l;
                const int      nsph = (int)md_gto_num_sph_ao(l);
                const int      ncrt = (int)md_gto_num_cart_ao(l);
                md_memset(acc, 0, sizeof(double) * (size_t)ncrt * GTO_S2C_NB);
                for (int s = 0; s < nsph; ++s) {
                    const size_t  a   = (size_t)c->sph_off[si] + (size_t)s;
                    const double* src = c->in + (size_t)(c->perm ? c->perm[a] : (int)a) * c->ao_stride + m0 * c->mo_stride;
                    const double* xs  = src;
                    if (c->mo_stride != 1) {
                        for (size_t j = 0; j < nb; ++j) x[j] = src[j * c->mo_stride];
                        xs = x;
                    }
                    const gto_s2c_entries_t* e = c->ent + l * GTO_MAX_SPH_PER_SHELL + (uint32_t)s;
                    for (int t = 0; t < e->num; ++t) {
                        const double w   = e->w[t];
                        double*      row = acc + (size_t)e->idx[t] * GTO_S2C_NB;
                        for (size_t j = 0; j < nb; ++j) row[j] += w * xs[j];
                    }
                }
                double* tl = tile + (c->cart_off[si] - c0);
                for (size_t j = 0; j < nb; ++j) {
                    for (int q = 0; q < ncrt; ++q) tl[j * GTO_S2C_CW + (size_t)q] = acc[(size_t)q * GTO_S2C_NB + j];
                }
            }
            const size_t cw = c->cart_off[s1] - c0;
            for (size_t j = 0; j < nb; ++j) gto_s2c_stream(c->out + (m0 + j) * c->n_cart + c0, tile + j * GTO_S2C_CW, cw);
            s0 = s1;
        }
    }
    // the stores are non-temporal: in order before the piece ends, for whoever reads them after the loop
    md_mm_sfence();
}

size_t md_gto_sph_to_cart_orbitals(double* out_cart, const double* in_sph, size_t mo_stride, size_t ao_stride, const int* ao_perm, size_t num_mo, const md_gto_basis_t* basis,
                                   const md_executor_t* executor) {
    if (!out_cart || !in_sph || !basis || num_mo == 0) return 0;
    const size_t n_sph  = md_gto_basis_num_sph_ao(basis);
    const size_t n_cart = md_gto_basis_num_ao(basis);
    if (n_sph == 0 || n_cart == 0) return 0;
    for (uint32_t si = 0; si < basis->num_shells; si++) {
        if (basis->shells[si].l > MD_GTO_MAX_ANGULAR_MOMENTUM) return 0;
    }

    gto_s2c_entries_t ent[(MD_GTO_MAX_ANGULAR_MOMENTUM + 1) * GTO_MAX_SPH_PER_SHELL];
    md_memset(ent, 0, sizeof(ent));
    for (int l = 0; l <= MD_GTO_MAX_ANGULAR_MOMENTUM; ++l) {
        for (int s = 0; s < (int)md_gto_num_sph_ao((uint32_t)l); ++s) {
            gto_s2c_entries_t* e = ent + l * GTO_MAX_SPH_PER_SHELL + s;
            e->num = gto_sph_cart_entries(e->idx, e->w, l, s);
        }
    }

    uint32_t* off = (uint32_t*)malloc(sizeof(uint32_t) * (2 * (size_t)basis->num_shells + 1));
    if (!off) {
        MD_LOG_ERROR("md_gto_sph_to_cart_orbitals: out of memory");
        return 0;
    }
    uint32_t* sph_off  = off;
    uint32_t* cart_off = off + basis->num_shells;
    {
        uint32_t so = 0, co = 0;
        for (uint32_t si = 0; si < basis->num_shells; si++) {
            sph_off[si]  = so;
            cart_off[si] = co;
            so += md_gto_num_sph_ao(basis->shells[si].l);
            co += md_gto_num_cart_ao(basis->shells[si].l);
        }
        cart_off[basis->num_shells] = co;
    }

    // Over the executor for anything worth it, on the calling thread otherwise
    const uint32_t num_blocks = (uint32_t)((num_mo + GTO_S2C_NB - 1) / GTO_S2C_NB);
    const md_executor_t* ex = (double)num_mo * (double)n_cart > 4.0e6 ? executor : NULL;
    const size_t num_scratch = (size_t)md_executor_num_threads(ex) * GTO_S2C_SCRATCH;
    gto_s2c_ctx_t ctx = {
        .out = out_cart, .in = in_sph, .mo_stride = mo_stride, .ao_stride = ao_stride, .perm = ao_perm,
        .num_mo = num_mo, .n_cart = n_cart, .shells = basis->shells, .num_shells = basis->num_shells,
        .sph_off = sph_off, .cart_off = cart_off, .ent = ent,
        .scratch = (double*)malloc(sizeof(double) * num_scratch),
    };
    bool ok = ctx.scratch != NULL;
    if (!ok) {
        MD_LOG_ERROR("md_gto_sph_to_cart_orbitals: out of memory");
    } else if (!md_parallel_for(ex, num_blocks, 1, gto_s2c_blocks, &ctx)) {
        MD_LOG_DEBUG("md_gto_sph_to_cart_orbitals: cancelled");
        ok = false;
    }

    free(ctx.scratch);
    free(off);
    return ok ? num_mo : 0;
}

// ---------------------------------------------------------------------------------------------
// The density matrix of weighted orbitals, D = C^T W C
// ---------------------------------------------------------------------------------------------
// D in tiles of GTO_DM_NB x GTO_DM_NB, the upper triangle of them computed and mirrored on writing,
// each tile over panels of GTO_DM_KC orbitals: per panel the tile's rows (times the weights) and
// columns are packed into micro panels, and GTO_DM_MR x GTO_DM_NR blocks are summed in registers.
// The tiles are the items of a loop over the executor; a tile's sums never depend on which thread made it.
#define GTO_DM_MR 6
#define GTO_DM_NR 8
#define GTO_DM_NB 96            // a multiple of MR and NR
#define GTO_DM_KC 256

typedef struct gto_dm_ctx_t {
    double*         D;
    const double*   C;
    size_t          mo_stride, ao_stride;
    const uint32_t* mo;         // the orbitals of nonzero weight
    const double*   w;          // and their weights
    size_t          num_mo, num_ao;
    const uint32_t* tiles;      // (I, J) per tile, I <= J
    uint64_t        num_tiles;
    double*         scratch;    // per thread_idx: GTO_DM_SCRATCH doubles
} gto_dm_ctx_t;

// A thread's scratch: the packed panels A and B and the tile's sums T
#define GTO_DM_SCRATCH (2 * GTO_DM_KC * GTO_DM_NB + GTO_DM_NB * GTO_DM_NB)

// Rows r0 .. r0 + nr - 1 (AOs) of panel k0 .. k0 + kc - 1 (orbitals), R at a time: P[(b kc + k) R + m]
// is AO r0 + b R + m of orbital k (times its weight), zero past nr.
static void gto_dm_pack(double* P, const gto_dm_ctx_t* c, size_t k0, size_t kc, size_t r0, size_t nr, size_t R, bool weighted) {
    const size_t nb = (nr + R - 1) / R;
    for (size_t b = 0; b < nb; ++b) {
        double* p = P + b * kc * R;
        const size_t m1 = MD_MIN(R, nr - b * R);
        for (size_t k = 0; k < kc; ++k) {
            const double  s   = weighted ? c->w[k0 + k] : 1.0;
            const double* src = c->C + (size_t)c->mo[k0 + k] * c->mo_stride + (r0 + b * R) * c->ao_stride;
            size_t m = 0;
            for (; m < m1; ++m) p[k * R + m] = s * src[m * c->ao_stride];
            for (; m < R; ++m)  p[k * R + m] = 0.0;
        }
    }
}

// T[m][q] += sum_k a[k][m] b[k][q] for a 6 x 8 block (rows ldt apart)
static void gto_dm_micro(size_t kc, const double* a, const double* b, double* t, size_t ldt) {
    md_256d c00 = md_mm256_setzero_pd(), c01 = md_mm256_setzero_pd();
    md_256d c10 = md_mm256_setzero_pd(), c11 = md_mm256_setzero_pd();
    md_256d c20 = md_mm256_setzero_pd(), c21 = md_mm256_setzero_pd();
    md_256d c30 = md_mm256_setzero_pd(), c31 = md_mm256_setzero_pd();
    md_256d c40 = md_mm256_setzero_pd(), c41 = md_mm256_setzero_pd();
    md_256d c50 = md_mm256_setzero_pd(), c51 = md_mm256_setzero_pd();
    for (size_t k = 0; k < kc; ++k) {
        const md_256d b0 = md_mm256_loadu_pd(b);
        const md_256d b1 = md_mm256_loadu_pd(b + 4);
        md_256d x;
        x = md_mm256_set1_pd(a[0]); c00 = md_mm256_fmadd_pd(x, b0, c00); c01 = md_mm256_fmadd_pd(x, b1, c01);
        x = md_mm256_set1_pd(a[1]); c10 = md_mm256_fmadd_pd(x, b0, c10); c11 = md_mm256_fmadd_pd(x, b1, c11);
        x = md_mm256_set1_pd(a[2]); c20 = md_mm256_fmadd_pd(x, b0, c20); c21 = md_mm256_fmadd_pd(x, b1, c21);
        x = md_mm256_set1_pd(a[3]); c30 = md_mm256_fmadd_pd(x, b0, c30); c31 = md_mm256_fmadd_pd(x, b1, c31);
        x = md_mm256_set1_pd(a[4]); c40 = md_mm256_fmadd_pd(x, b0, c40); c41 = md_mm256_fmadd_pd(x, b1, c41);
        x = md_mm256_set1_pd(a[5]); c50 = md_mm256_fmadd_pd(x, b0, c50); c51 = md_mm256_fmadd_pd(x, b1, c51);
        a += GTO_DM_MR;
        b += GTO_DM_NR;
    }
#define GTO_DM_ADD(row, lo, hi) \
    md_mm256_storeu_pd(t + (row) * ldt,     md_mm256_add_pd(md_mm256_loadu_pd(t + (row) * ldt),     lo)); \
    md_mm256_storeu_pd(t + (row) * ldt + 4, md_mm256_add_pd(md_mm256_loadu_pd(t + (row) * ldt + 4), hi))
    GTO_DM_ADD(0, c00, c01);
    GTO_DM_ADD(1, c10, c11);
    GTO_DM_ADD(2, c20, c21);
    GTO_DM_ADD(3, c30, c31);
    GTO_DM_ADD(4, c40, c41);
    GTO_DM_ADD(5, c50, c51);
#undef GTO_DM_ADD
}

// Tiles [t_beg, t_end), on the scratch of thread_idx (md_executor.h)
static void gto_dm_tiles(void* arg, uint32_t t_beg, uint32_t t_end, uint32_t thread_idx) {
    const gto_dm_ctx_t* c = (const gto_dm_ctx_t*)arg;
    const size_t NB = GTO_DM_NB, KC = GTO_DM_KC, n = c->num_ao;
    double* A = c->scratch + (size_t)thread_idx * GTO_DM_SCRATCH;
    double* B = A + KC * NB;
    double* T = B + KC * NB;
    for (uint32_t t = t_beg; t < t_end; ++t) {
        const size_t i0 = (size_t)c->tiles[2 * t] * NB, j0 = (size_t)c->tiles[2 * t + 1] * NB;
        const size_t ni = MD_MIN(NB, n - i0), nj = MD_MIN(NB, n - j0);
        md_memset(T, 0, sizeof(double) * NB * NB);
        for (size_t k0 = 0; k0 < c->num_mo; k0 += KC) {
            const size_t kc = MD_MIN(KC, c->num_mo - k0);
            gto_dm_pack(A, c, k0, kc, i0, ni, GTO_DM_MR, true);
            gto_dm_pack(B, c, k0, kc, j0, nj, GTO_DM_NR, false);
            for (size_t ib = 0; ib * GTO_DM_MR < ni; ++ib) {
                for (size_t jb = 0; jb * GTO_DM_NR < nj; ++jb) {
                    gto_dm_micro(kc, A + ib * kc * GTO_DM_MR, B + jb * kc * GTO_DM_NR, T + ib * GTO_DM_MR * NB + jb * GTO_DM_NR, NB);
                }
            }
        }
        // the upper triangle, mirrored (a diagonal tile's lower half is not taken from T, so that D
        // is exactly symmetric)
        for (size_t a = 0; a < ni; ++a) {
            for (size_t b = (i0 == j0 ? a : 0); b < nj; ++b) {
                const double v = T[a * NB + b];
                c->D[(i0 + a) * n + j0 + b] = v;
                c->D[(j0 + b) * n + i0 + a] = v;
            }
        }
    }
}

bool md_gto_density_from_orbitals(double* D, const double* C, size_t mo_stride, size_t ao_stride, const double* weight, size_t num_mo, size_t num_ao,
                                  const md_executor_t* executor) {
    if (!D || !C || !weight || num_ao == 0) return false;
    uint32_t* mo = (uint32_t*)malloc(sizeof(uint32_t) * (num_mo + 1));
    double*   w  = (double*)malloc(sizeof(double) * (num_mo + 1));
    const size_t nt = (num_ao + GTO_DM_NB - 1) / GTO_DM_NB;
    const uint64_t num_tiles = (uint64_t)nt * (nt + 1) / 2;
    uint32_t* tiles = (uint32_t*)malloc(sizeof(uint32_t) * 2 * num_tiles);
    if (!mo || !w || !tiles) {
        free(tiles); free(w); free(mo);
        MD_LOG_ERROR("md_gto_density_from_orbitals: out of memory");
        return false;
    }
    size_t nk = 0;
    for (size_t k = 0; k < num_mo; ++k) {
        if (weight[k] == 0.0) continue;
        mo[nk] = (uint32_t)k;
        w[nk++] = weight[k];
    }
    uint64_t t = 0;
    for (size_t J = 0; J < nt; ++J) {
        for (size_t I = 0; I <= J; ++I) {
            tiles[2 * t] = (uint32_t)I;
            tiles[2 * t + 1] = (uint32_t)J;
            ++t;
        }
    }

    bool ok = true;
    if (nk == 0) {
        md_memset(D, 0, sizeof(double) * num_ao * num_ao);
    } else {
        // Over the executor when it is large; small products on the calling thread alone
        const md_executor_t* ex = (double)nk * (double)num_ao * (double)num_ao > 4.0e8 ? executor : NULL;
        gto_dm_ctx_t ctx = {
            .D = D, .C = C, .mo_stride = mo_stride, .ao_stride = ao_stride, .mo = mo, .w = w,
            .num_mo = nk, .num_ao = num_ao, .tiles = tiles, .num_tiles = num_tiles,
            .scratch = (double*)malloc(sizeof(double) * (size_t)md_executor_num_threads(ex) * GTO_DM_SCRATCH),
        };
        if (!ctx.scratch) {
            MD_LOG_ERROR("md_gto_density_from_orbitals: out of memory");
            ok = false;
        } else if (!md_parallel_for(ex, (uint32_t)num_tiles, 1, gto_dm_tiles, &ctx)) {
            MD_LOG_DEBUG("md_gto_density_from_orbitals: cancelled");
            ok = false;
        }
        free(ctx.scratch);
    }
    free(tiles);
    free(w);
    free(mo);
    return ok;
}

// The Cartesian AOs (CGTOs) of a basis
static uint32_t gto_basis_num_cgtos(const md_gto_basis_t* basis) {
    uint32_t nc = 0;
    for (uint32_t si = 0; si < basis->num_shells; si++) nc += md_gto_num_cart_ao(basis->shells[si].l);
    return nc;
}

size_t md_gto_basis_num_atoms(const md_gto_basis_t* basis) {
    if (!basis) return 0;
    uint32_t max_atom_idx = 0;
    for (uint32_t i = 0; i < basis->num_shells; ++i) {
        max_atom_idx = MD_MAX(max_atom_idx, basis->shells[i].atom_idx);
    }
    return basis->num_shells ? (size_t)(max_atom_idx + 1) : 0;
}

static uint32_t gto_basis_num_atoms(const md_gto_basis_t* basis) {
    return (uint32_t)md_gto_basis_num_atoms(basis);
}

static uint32_t gto_basis_num_shell_prims(const md_gto_basis_t* basis) {
    uint32_t n = 0;
    for (uint32_t si = 0; si < basis->num_shells; si++) {
        n += basis->shells[si].num_primitives;
    }
    return n;
}

// A shell's radius of influence at a cutoff: the largest over its Cartesian components and primitives, each
// coefficient rounded to float as the GPU holds it. The one definition every screening of shells uses.
static double gto_shell_radius(const md_gto_basis_t* basis, uint32_t si, double cutoff) {
    const md_gto_shell_t* shell = &basis->shells[si];
    const int l = (int)shell->l;
    const gto_lmn_t* lmn = gto_cart_lmn(l);
    double max_r = 0.0;
    for (int ic = 0; ic < (int)md_gto_num_cart_ao(shell->l); ic++) {
        const double nrm = gto_cart_norm(l, ic);
        for (uint32_t ip = 0; ip < shell->num_primitives; ip++) {
            const float alpha = basis->alpha[shell->primitive_offset + ip];
            const float coeff = (float)(basis->coeff[shell->primitive_offset + ip] * nrm);
            const double r = md_gto_compute_radius_of_influence(lmn[ic][0], lmn[ic][1], lmn[ic][2], (double)coeff, (double)alpha, cutoff);
            max_r = MD_MAX(max_r, r);
        }
    }
    return max_r;
}

void md_gto_basis_shell_radii(float* out_r, const md_gto_basis_t* basis, double cutoff) {
    if (!out_r || !basis) return;
    for (uint32_t si = 0; si < basis->num_shells; si++) out_r[si] = (float)gto_shell_radius(basis, si, cutoff);
}

// Shell-level device data for the shell and GEMM kernels.
// out_shell_atom_idx: [num_shells]
// out_shell_r:        [num_shells] max radius of influence over all Cartesian components and
//                     primitives of the shell (the same per-primitive radii as the per-AO data)
// out_shell_info:     [num_shells * 4] (prim_offset, num_prims, l, ao_offset)
// out_shell_prim:     [num_shell_prims * 2] (coeff, alpha * log2(e)); the per-component
//                     normalisation f(i,j,k) is applied in the shader.
static void gto_expand_basis_gpu_shells(uint32_t* out_shell_atom_idx, float* out_shell_r,
    uint32_t* out_shell_info, float* out_shell_prim, const md_gto_basis_t* basis, double cutoff)
{
    const double LOG2E = 1.4426950408889634;
    uint32_t ao_off = 0, prim_off = 0;
    for (uint32_t si = 0; si < basis->num_shells; si++) {
        const md_gto_shell_t* shell = &basis->shells[si];
        const int l      = (int)shell->l;
        const int ncart  = (int)md_gto_num_cart_ao(shell->l);
        const int nprims = (int)shell->num_primitives;
        const uint32_t prim_base = shell->primitive_offset;
        const double max_r = gto_shell_radius(basis, si, cutoff);
        for (int ip = 0; ip < nprims; ip++) {
            out_shell_prim[2 * (prim_off + ip) + 0] = basis->coeff[prim_base + ip];
            out_shell_prim[2 * (prim_off + ip) + 1] = (float)((double)basis->alpha[prim_base + ip] * LOG2E);
        }
        out_shell_atom_idx[si] = shell->atom_idx;
        out_shell_r[si] = (float)max_r;
        out_shell_info[4 * si + 0] = prim_off;
        out_shell_info[4 * si + 1] = (uint32_t)nprims;
        out_shell_info[4 * si + 2] = (uint32_t)l;
        out_shell_info[4 * si + 3] = ao_off;
        prim_off += (uint32_t)nprims;
        ao_off   += (uint32_t)ncart;
    }
}

// ---------------------------------------------------------------------------
// The derivative basis (md_gto_basis_derivative, md_gto_orbital_gradients)
// ---------------------------------------------------------------------------

// One shell of a derivative basis: of 'src', the one of l - 1 (minus = 1) or l + 1 (minus = 0)
typedef struct gto_dshell_t {
    uint32_t l, atom, src, plus;
} gto_dshell_t;

static int gto_dshell_cmp(const void* pa, const void* pb) {
    const gto_dshell_t* a = (const gto_dshell_t*)pa;
    const gto_dshell_t* b = (const gto_dshell_t*)pb;
    if (a->l != b->l)       return a->l < b->l ? -1 : 1;
    if (a->atom != b->atom) return a->atom < b->atom ? -1 : 1;
    if (a->src != b->src)   return a->src < b->src ? -1 : 1;
    return (int)a->plus - (int)b->plus;
}

// The derivative basis' shells in order (2 num_shells at most, in dshell), and where each shell of 'basis' has its
// l - 1 and l + 1 shells' first AO (minus_ao, plus_ao: num_shells each, UINT32_MAX for none). Returns the number
// of shells; 0 when one would exceed MD_GTO_MAX_ANGULAR_MOMENTUM (logged).
static size_t gto_derivative_layout(gto_dshell_t* dshell, uint32_t* minus_ao, uint32_t* plus_ao, size_t* out_num_ao, const md_gto_basis_t* basis) {
    size_t n = 0;
    for (uint32_t s = 0; s < basis->num_shells; ++s) {
        const md_gto_shell_t* sh = &basis->shells[s];
        if (sh->l + 1 > MD_GTO_MAX_ANGULAR_MOMENTUM) {
            MD_LOG_ERROR("md_gto: shell %u has angular momentum %u, and its derivative one more than the supported %d", s, sh->l, MD_GTO_MAX_ANGULAR_MOMENTUM);
            return 0;
        }
        if (sh->l > 0) dshell[n++] = (gto_dshell_t){ sh->l - 1, sh->atom_idx, s, 0 };
        dshell[n++] = (gto_dshell_t){ sh->l + 1, sh->atom_idx, s, 1 };
    }
    qsort(dshell, n, sizeof(gto_dshell_t), gto_dshell_cmp);
    for (uint32_t s = 0; s < basis->num_shells; ++s) {
        minus_ao[s] = UINT32_MAX;
        plus_ao[s]  = UINT32_MAX;
    }
    uint32_t ao = 0;
    for (size_t k = 0; k < n; ++k) {
        if (dshell[k].plus) plus_ao[dshell[k].src] = ao;
        else                minus_ao[dshell[k].src] = ao;
        ao += md_gto_num_cart_ao(dshell[k].l);
    }
    if (out_num_ao) *out_num_ao = ao;
    return n;
}

bool md_gto_basis_derivative(md_gto_basis_t* out, const md_gto_basis_t* basis, md_allocator_i* alloc) {
    MD_ASSERT(out);
    MD_ASSERT(alloc);
    md_memset(out, 0, sizeof(*out));
    if (!basis || basis->num_shells == 0) return false;

    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    gto_dshell_t* dshell = md_temp_alloc_array(temp, gto_dshell_t, 2 * (size_t)basis->num_shells);
    uint32_t* minus_ao   = md_temp_alloc_array(temp, uint32_t, basis->num_shells);
    uint32_t* plus_ao    = md_temp_alloc_array(temp, uint32_t, basis->num_shells);
    const size_t n = (dshell && minus_ao && plus_ao) ? gto_derivative_layout(dshell, minus_ao, plus_ao, NULL, basis) : 0;
    if (n == 0) {
        md_temp_end(temp);
        return false;
    }
    size_t num_prim = 0;
    for (size_t k = 0; k < n; ++k) num_prim += basis->shells[dshell[k].src].num_primitives;

    md_array_resize(out->shells, n, alloc);
    md_array_resize(out->alpha, num_prim, alloc);
    md_array_resize(out->coeff, num_prim, alloc);
    uint32_t p = 0;
    for (size_t k = 0; k < n; ++k) {
        const md_gto_shell_t* src = &basis->shells[dshell[k].src];
        out->shells[k] = (md_gto_shell_t){
            .atom_idx         = src->atom_idx,
            .primitive_offset = p,
            .num_primitives   = src->num_primitives,
            .l                = dshell[k].l,
        };
        for (uint32_t q = 0; q < src->num_primitives; ++q) {
            const float a = basis->alpha[src->primitive_offset + q];
            const float c = basis->coeff[src->primitive_offset + q];
            out->alpha[p] = a;
            out->coeff[p] = dshell[k].plus ? (float)((double)a * (double)c) : c;
            ++p;
        }
    }
    out->num_shells     = (uint32_t)n;
    out->num_primitives = p;
    md_temp_end(temp);
    return true;
}

size_t md_gto_orbital_gradients(double* out, size_t* out_num_ao, const double* coeff, size_t mo_stride, size_t num_mo, const md_gto_basis_t* basis) {
    if (!basis || basis->num_shells == 0) return 0;
    md_temp_scope_t temp = md_temp_begin();
    gto_dshell_t* dshell = md_temp_alloc_array(temp, gto_dshell_t, 2 * (size_t)basis->num_shells);
    uint32_t* minus_ao   = md_temp_alloc_array(temp, uint32_t, basis->num_shells);
    uint32_t* plus_ao    = md_temp_alloc_array(temp, uint32_t, basis->num_shells);
    size_t nd = 0;
    const size_t n = (dshell && minus_ao && plus_ao) ? gto_derivative_layout(dshell, minus_ao, plus_ao, &nd, basis) : 0;
    if (n == 0) {
        md_temp_end(temp);
        return 0;
    }
    if (out_num_ao) *out_num_ao = nd;
    if (!out) {
        md_temp_end(temp);
        return 3 * num_mo;
    }
    if (!coeff) {
        md_temp_end(temp);
        return 0;
    }

    // Per AO of 'basis' and direction: the two AOs of the derivative basis it goes to and by what factor
    //   d/dx: e = i;  to (i-1, j, k) by e f_ijk / f_(i-1)jk,  to (i+1, j, k) by -2 f_ijk / f_(i+1)jk
    const size_t na = md_gto_basis_num_ao(basis);
    uint32_t* to   = md_temp_alloc_array(temp, uint32_t, na * 6);   // [ao][dir][minus, plus], UINT32_MAX: none
    double*   by   = md_temp_alloc_array(temp, double,   na * 6);
    if (!to || !by) {
        md_temp_end(temp);
        return 0;
    }
    size_t ao = 0;
    for (uint32_t s = 0; s < basis->num_shells; ++s) {
        const uint32_t l = basis->shells[s].l;
        for (uint32_t c = 0; c < md_gto_num_cart_ao(l); ++c, ++ao) {
            int ijk[3] = { 0, 0, 0 };
            md_gto_cart_ijk(&ijk[0], &ijk[1], &ijk[2], l, c);
            const double f = md_gto_cart_norm_factor(ijk[0], ijk[1], ijk[2]);
            for (int d = 0; d < 3; ++d) {
                int lo[3] = { ijk[0], ijk[1], ijk[2] };
                int hi[3] = { ijk[0], ijk[1], ijk[2] };
                lo[d] -= 1;
                hi[d] += 1;
                uint32_t* t = to + ao * 6 + d * 2;
                double*   b = by + ao * 6 + d * 2;
                if (ijk[d] > 0) {
                    // the AO's index in its shell of l - 1: (l-1-i)(l-i)/2 + (l-1-i-j)
                    const int L = (int)l - 1;
                    t[0] = minus_ao[s] + (uint32_t)((L - lo[0]) * (L - lo[0] + 1) / 2 + (L - lo[0] - lo[1]));
                    b[0] = ijk[d] * f / md_gto_cart_norm_factor(lo[0], lo[1], lo[2]);
                } else {
                    t[0] = UINT32_MAX;
                    b[0] = 0.0;
                }
                const int L = (int)l + 1;
                t[1] = plus_ao[s] + (uint32_t)((L - hi[0]) * (L - hi[0] + 1) / 2 + (L - hi[0] - hi[1]));
                b[1] = -2.0 * f / md_gto_cart_norm_factor(hi[0], hi[1], hi[2]);
            }
        }
    }

    md_memset(out, 0, sizeof(double) * 3 * num_mo * nd);
    for (size_t m = 0; m < num_mo; ++m) {
        const double* cm = coeff + m * mo_stride;
        for (size_t a = 0; a < na; ++a) {
            const double v = cm[a];
            if (v == 0.0) continue;
            for (int d = 0; d < 3; ++d) {
                double* row = out + (3 * m + d) * nd;
                const uint32_t* t = to + a * 6 + d * 2;
                const double*   b = by + a * 6 + d * 2;
                if (t[0] != UINT32_MAX) row[t[0]] += v * b[0];
                row[t[1]] += v * b[1];
            }
        }
    }
    md_temp_end(temp);
    return 3 * num_mo;
}

#if MD_ENABLE_GPU

#include <core/md_gpu.h>
#include <gto_gpu_shaders.inl>


// Kernels are created on first use, so that only the path actually taken pays for its (possibly runtime) shader
// compilation.
//
// The set was chosen from measurements on NVIDIA GTX 1060 and L4, Apple M4 Pro and Intel HD 530 (branch
// gto_kernel_eval, results/), and pruned by measurements of each variant against what would replace it on an M4 Pro,
// a GTX 1060 and an HD 530 (gemm-bench r6, isosurface r42-r43; a variant stayed where one of them was more than 5%
// ahead with it): density through the two-pass GEMM with 128 voxels per group and 32- or 64-wide AO tiles; an orbital
// through the kernels of one, with 4 voxels per thread (the best or within 10% of it on every measured GPU: 1 and 2
// were 1.1-2.2x slower). The reference is the CPU's, in double (the GPU tests check against it): the GPU reference kernels (a loop over the screened AOs per
// voxel) were the paths' first versions, and are gone.
static md_gpu_device_t gto_gpu_device = NULL;
static uint32_t        gto_gpu_vendor = 0;
// The block of voxels a group (or a GEMM block) takes: [GTO_SHAPE_3D] 8x8x8, [GTO_SHAPE_2D] 32x16x1 for a grid of
// one layer (the image of a plane, where 8x8x8 would leave 7/8 of every group off the grid). As many voxels either
// way, as near together, so the groups' shared memory and loads are as they were. The GEMM path's kernels take the
// shape as an argument (gto_block_shape_arg), one kernel for both; the shell kernel has one per shape.
enum { GTO_SHAPE_3D = 0, GTO_SHAPE_2D = 1, GTO_SHAPE_COUNT = 2 };
static const uint32_t gto_block_shape[GTO_SHAPE_COUNT][3] = { {8, 8, 8}, {32, 16, 1} };
// MD_GTO_GPU_NO_2D (set): the 3D shape for every grid, to measure what the 2D one saves
static inline int gto_shape_of_dim(uint32_t dim_z) { return dim_z == 1 && !md_os_env_get("MD_GTO_GPU_NO_2D") ? GTO_SHAPE_2D : GTO_SHAPE_3D; }

// args' block_shape (gto_gemm_args.slang): the shape and its log2 x, log2 y
static inline md_gpu_uint4 gto_block_shape_arg(int sh) {
    const uint32_t* b = gto_block_shape[sh];
    uint32_t lx = 0, ly = 0;
    while ((1u << lx) < b[0]) ++lx;
    while ((1u << ly) < b[1]) ++ly;
    return (md_gpu_uint4){ b[0], b[1], b[2], lx | (ly << 8) };
}

// The two-pass (GEMM) path: the counts, Phi (with gradients for ELF and LOL) and the D_b gather
static md_gpu_kernel_t gto_k_density_gemm_count    = NULL;
static md_gpu_kernel_t gto_k_density_gemm_phi      = NULL;
static md_gpu_kernel_t gto_k_density_gemm_phi_grad = NULL;
static md_gpu_kernel_t gto_k_density_gemm_dgather  = NULL;
static md_gpu_kernel_t gto_k_orbital[GTO_SHAPE_COUNT] = {0};         // [shape], 4 voxels per thread
static md_gpu_kernel_t gto_k_orbital_normals          = NULL;        // with the normals, 2 voxels per thread, 8x8x8
static md_gpu_kernel_t gto_k_orbital_old[GTO_SHAPE_COUNT] = {0};     // MD_GTO_ORBITAL=old: the kernels before them
static md_gpu_kernel_t gto_k_orbital_old_grad         = NULL;
static md_gpu_kernel_t gto_k_dmat_tiles_core  = NULL;  // md_gto_gpu_dmat_build, on the GEMM core
static md_gpu_kernel_t gto_k_gradient_pack    = NULL;  // md_gto_gpu_gradient_pack
// The GEMM passes on the GEMM core (gto_gemm_core.slang): the density's, ELF's and LOL's with their finish
static md_gpu_kernel_t gto_k_density_core[2]  = {0};   // [32, 64 AO tile], 128 voxels per group
static md_gpu_kernel_t gto_k_loc_core[2]      = {0};   // [32, 64 AO tile], 128 rows (32 voxels) per group
static md_gpu_kernel_t gto_k_loc_core_finish  = NULL;
// Held while a kernel is made: the evaluations and the dmat may be driven from different threads, each on a
// stream of its own, and both make kernels on first use
static md_mutex_t      gto_kernel_mutex;
static bool            gto_kernel_mutex_ok = false;

static void ensure_kernel(md_gpu_device_t device, md_gpu_kernel_t* slot, md_gpu_kernel_desc_t desc) {
    if (gto_kernel_mutex_ok) md_mutex_lock(&gto_kernel_mutex);
    if (!*slot) {
        *slot = md_gpu_kernel_create(device, &desc);
        if (!*slot) MD_LOG_ERROR("md_gto: failed to create kernel '%s': %s", desc.label, md_gpu_last_error());
    }
    if (gto_kernel_mutex_ok) md_mutex_unlock(&gto_kernel_mutex);
}

static void destroy_kernel(md_gpu_kernel_t* slot) {
    if (*slot) { md_gpu_kernel_destroy(*slot); *slot = NULL; }
}

void md_gto_gpu_initialize(md_gpu_device_t device) {
    if (!device) return;
    gto_gpu_device = device;
    if (!gto_kernel_mutex_ok) gto_kernel_mutex_ok = md_mutex_init(&gto_kernel_mutex);
    md_gpu_device_info_t info;
    gto_gpu_vendor = md_gpu_device_info(device, &info) ? info.vendor_id : 0;
}

void md_gto_gpu_shutdown(void) {
    destroy_kernel(&gto_k_density_gemm_count);
    destroy_kernel(&gto_k_density_gemm_phi);
    destroy_kernel(&gto_k_density_gemm_phi_grad);
    destroy_kernel(&gto_k_density_gemm_dgather);
    for (int sh = 0; sh < GTO_SHAPE_COUNT; ++sh) {
        destroy_kernel(&gto_k_orbital[sh]);
        destroy_kernel(&gto_k_orbital_old[sh]);
    }
    destroy_kernel(&gto_k_orbital_normals);
    destroy_kernel(&gto_k_orbital_old_grad);
    for (int i = 0; i < 2; ++i) {
        destroy_kernel(&gto_k_density_core[i]);
        destroy_kernel(&gto_k_loc_core[i]);
    }
    destroy_kernel(&gto_k_loc_core_finish);
    destroy_kernel(&gto_k_dmat_tiles_core);
    destroy_kernel(&gto_k_gradient_pack);
    gto_gpu_device = NULL;
}

// The counting, Phi and D_b passes
static bool gto_density_gemm_kernels(void) {
    if (!gto_gpu_device) return false;
    ensure_kernel(gto_gpu_device, &gto_k_density_gemm_count,   md_shader_eval_gto_density_gemm_count_main_kernel());
    ensure_kernel(gto_gpu_device, &gto_k_density_gemm_phi,     md_shader_eval_gto_density_gemm_phi_main_kernel());
    ensure_kernel(gto_gpu_device, &gto_k_density_gemm_dgather, md_shader_eval_gto_density_gemm_dgather_main_kernel());
    return gto_k_density_gemm_count && gto_k_density_gemm_phi && gto_k_density_gemm_dgather;
}

// The density's GEMM pass (on the GEMM core), 128 voxels per group, with a 32- or 64-wide AO tile
static md_gpu_kernel_t gto_density_core_kernel(uint32_t gm) {
    const int im = gm == 32 ? 0 : gm == 64 ? 1 : -1;
    if (im < 0 || !gto_gpu_device) return NULL;
    ensure_kernel(gto_gpu_device, &gto_k_density_core[im], im == 0 ? md_shader_eval_gto_density_core_128x32_main_kernel()
                                                                   : md_shader_eval_gto_density_core_128x64_main_kernel());
    return gto_k_density_core[im];
}

// ELF's and LOL's GEMM pass on the GEMM core (32 voxels, 128 rows, per group)
static md_gpu_kernel_t gto_loc_core_kernel(uint32_t gm) {
    const int im = gm == 32 ? 0 : gm == 64 ? 1 : -1;
    if (im < 0 || !gto_gpu_device) return NULL;
    ensure_kernel(gto_gpu_device, &gto_k_loc_core[im], im == 0 ? md_shader_eval_gto_localization_core_128x32_main_kernel()
                                                               : md_shader_eval_gto_localization_core_128x64_main_kernel());
    return gto_k_loc_core[im];
}

// Its finish and the Phi pass with gradients
static bool gto_loc_core_aux_kernels(void) {
    if (!gto_gpu_device) return false;
    ensure_kernel(gto_gpu_device, &gto_k_loc_core_finish,       md_shader_eval_gto_localization_core_128x32_finish_main_kernel());
    ensure_kernel(gto_gpu_device, &gto_k_density_gemm_phi_grad, md_shader_eval_gto_density_gemm_phi_grad_main_kernel());
    return gto_k_loc_core_finish && gto_k_density_gemm_phi_grad;
}

/* Argument structs, mirroring the kernels in src/shaders/gto/. Each leads with two
   float4x4 at offset 0, where SPIR-V and MSL agree.
   tools/check_gpu_arg_layout.py verifies these against the compiled shaders. */

/* Mirrors RootArgs in eval_gto_density_gemm.slang (shared by its three entry points). */
typedef struct {
    md_gpu_float4x4 world_to_model;
    md_gpu_float4x4 index_to_world;
    md_gpu_float4   step;
    md_gpu_uint4    grid_dim;
    md_gpu_uint4    block_dim;
    md_gpu_uint4    block_shape;    // a block's voxels per axis, and w: log2 x | log2 y << 8 (gto_gemm_args.slang)
    uint32_t        num_shells;
    uint32_t        num_aos;
    uint32_t        operation;
    uint32_t        num_blocks;
    uint32_t        d_mode;
    uint32_t        _pad0;
    uint32_t        dm_fmt;
    uint32_t        dm_nt;
    uint32_t        d_spin_offset;
    uint32_t        spin;
    uint32_t        num_spins;
    uint32_t        lol;
    float           rho_min;
    float           d_min;
    uint32_t        terms_stride;
    uint32_t        terms_valid;
    md_gpu_addr_t   shell_atom_idx;
    md_gpu_addr_t   shell_r;
    md_gpu_addr_t   shell_info;
    md_gpu_addr_t   shell_prim;
    md_gpu_addr_t   atom_xyz;
    md_gpu_addr_t   D_matrix;
    md_gpu_addr_t   block_counts;
    md_gpu_addr_t   block_table;
    md_gpu_addr_t   ao_list;
    md_gpu_addr_t   phi;
    md_gpu_addr_t   D_blocks;
    md_gpu_addr_t   dm_tao;
    md_gpu_addr_t   dm_map;
    md_gpu_addr_t   terms;
    md_gpu_storage_tex_t out_tex;
    md_gpu_storage_tex_t out_grad;  // lol 2: the density's gradient
} gto_density_gemm_args_t;

/* Mirrors DmatArgs in gto_dmat.slang. */
typedef struct {
    uint32_t      num_mo;
    uint32_t      num_items;
    uint32_t      items_x;
    uint32_t      ntao;
    md_gpu_addr_t P;
    md_gpu_addr_t w;
    md_gpu_addr_t items;
    md_gpu_addr_t cols;
    md_gpu_addr_t tiles;
} gto_dmat_args_t;

typedef struct {
    uint32_t num_cgtos;
    uint32_t num_atoms;
    uint32_t num_shells;
    uint32_t num_shell_prims;
    // Shell-level data, what every kernel reads (the per-AO arrays went with the reference kernels).
    uint32_t off_shell_atom_idx; // uint  × num_shells
    uint32_t off_shell_r;        // float × num_shells
    uint32_t off_shell_info;     // uint4 × num_shells: (prim_offset, num_prims, l, ao_offset)
    uint32_t off_shell_prim;     // float2 × num_shell_prims: (coeff, alpha * log2(e))
    uint64_t total_size;
} md_gto_basis_layout_t;

static md_gto_basis_layout_t gto_basis_layout_compute(uint32_t num_cgtos, uint32_t num_atoms, uint32_t num_shells, uint32_t num_shell_prims) {
    md_gto_basis_layout_t L = {0};
    L.num_cgtos = num_cgtos;
    L.num_atoms = num_atoms;
    L.num_shells = num_shells;
    L.num_shell_prims = num_shell_prims;

    L.off_shell_atom_idx = 0;
    uint32_t end_shell_atom_idx = L.off_shell_atom_idx + (uint32_t)(sizeof(uint32_t) * num_shells);

    L.off_shell_r      = (uint32_t)MD_ALIGN_TO(end_shell_atom_idx, 256);
    uint32_t end_shell_r = L.off_shell_r + (uint32_t)(sizeof(float) * num_shells);

    L.off_shell_info   = (uint32_t)MD_ALIGN_TO(end_shell_r, 256);
    uint32_t end_shell_info = L.off_shell_info + (uint32_t)(sizeof(uint32_t) * 4 * num_shells);

    L.off_shell_prim   = (uint32_t)MD_ALIGN_TO(end_shell_info, 256);
    uint32_t end_shell_prim = L.off_shell_prim + (uint32_t)(sizeof(float) * 2 * num_shell_prims);

    L.total_size       = (uint64_t)MD_ALIGN_TO(end_shell_prim, 256);
    return L;
}

// ---------------------------------------------------------------------------
// md_gto_gpu_basis_t  -  device-local basis allocation
// ---------------------------------------------------------------------------

// A shell on the host: what an orbital's table is made of (gto_orbital_table)
typedef struct gto_host_shell_t {
    uint32_t atom, l;
    uint32_t prim, num_prims;   // its primitives in the basis's
    float    r;                 // its radius of influence at the basis's cutoff
    float    alpha_min;         // its smallest exponent
} gto_host_shell_t;

typedef struct md_gto_gpu_basis {
    md_gpu_addr_t         buffer;
    md_gto_basis_layout_t layout;
    gto_host_shell_t*     shells;   // [layout.num_shells]
} md_gto_gpu_basis;

md_gto_gpu_basis_t md_gto_gpu_basis_create(md_gpu_stream_t stream, const md_gto_gpu_basis_desc_t* desc) {
    MD_ASSERT(stream);
    MD_ASSERT(desc && desc->basis);
    const md_gto_basis_t* basis = desc->basis;

    md_gto_basis_layout_t layout = gto_basis_layout_compute(gto_basis_num_cgtos(basis), gto_basis_num_atoms(basis), basis->num_shells,
                                                            gto_basis_num_shell_prims(basis));

    md_gpu_addr_t buf = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, (size_t)layout.total_size).gpu;
    if (!buf) {
        MD_LOG_ERROR("md_gto_gpu_basis_create: failed to allocate %zu bytes: %s",
                     (size_t)layout.total_size, md_gpu_last_error());
        return NULL;
    }

    md_gto_gpu_basis* gb = (md_gto_gpu_basis*)calloc(1, sizeof(md_gto_gpu_basis));
    gto_host_shell_t* shells = (gto_host_shell_t*)malloc(sizeof(gto_host_shell_t) * MD_MAX(1, basis->num_shells));
    if (!gb || !shells) {
        md_gpu_free(stream, buf);
        free(shells);
        free(gb);
        return NULL;
    }
    gb->buffer = buf;
    gb->layout = layout;
    gb->shells = shells;

    const md_gto_basis_layout_t* L = &gb->layout;
    md_temp_scope_t temp = md_temp_begin();

    uint32_t* shell_atom_idx = (uint32_t*)md_temp_alloc(temp, sizeof(uint32_t) * MD_MAX(1, L->num_shells));
    float*    shell_r        = (float*)   md_temp_alloc(temp, sizeof(float)    * MD_MAX(1, L->num_shells));
    uint32_t* shell_info     = (uint32_t*)md_temp_alloc(temp, sizeof(uint32_t) * 4 * MD_MAX(1, L->num_shells));
    float*    shell_prim     = (float*)   md_temp_alloc(temp, sizeof(float)    * 2 * MD_MAX(1, L->num_shell_prims));
    gto_expand_basis_gpu_shells(shell_atom_idx, shell_r, shell_info, shell_prim, basis, desc->cutoff);
    for (uint32_t s = 0; s < L->num_shells; ++s) {
        const md_gto_shell_t* sh = &basis->shells[s];
        float alpha_min = FLT_MAX;
        for (uint32_t p = 0; p < sh->num_primitives; ++p) alpha_min = MD_MIN(alpha_min, basis->alpha[sh->primitive_offset + p]);
        shells[s] = (gto_host_shell_t){ .atom = sh->atom_idx, .l = sh->l, .prim = shell_info[4 * s], .num_prims = sh->num_primitives,
                                        .r = shell_r[s], .alpha_min = alpha_min };
    }

    /* One path for both UMA and discrete: md_gpu hands back either the
       destination itself or staging, whichever is safe. */
    uint8_t* dst = (uint8_t*)md_gpu_upload_begin(stream, buf, (size_t)L->total_size);
    bool success = false;
    if (dst) {
        md_memcpy(dst + L->off_shell_atom_idx, shell_atom_idx, sizeof(uint32_t) * 1 * L->num_shells);
        md_memcpy(dst + L->off_shell_r,        shell_r,        sizeof(float)    * 1 * L->num_shells);
        md_memcpy(dst + L->off_shell_info,     shell_info,     sizeof(uint32_t) * 4 * L->num_shells);
        md_memcpy(dst + L->off_shell_prim,     shell_prim,     sizeof(float)    * 2 * L->num_shell_prims);
        success = md_gpu_upload_end(stream);
    } else {
        MD_LOG_ERROR("md_gto_gpu_basis_create: upload failed: %s", md_gpu_last_error());
    }

    md_temp_end(temp);
    if (!success) {
        md_gpu_free(stream, buf);
        free(shells);
        free(gb);
        return NULL;
    }
    return gb;
}

void md_gto_gpu_basis_destroy(md_gpu_stream_t stream, md_gto_gpu_basis_t gb) {
    if (!gb) return;
    /* Stream-ordered: safe with work that uses the basis still in flight on
       `stream`. */
    md_gpu_free(stream, gb->buffer);
    free(gb->shells);
    free(gb);
}

md_gpu_addr_t md_gto_gpu_basis_buffer(md_gto_gpu_basis_t gb) {
    return gb ? gb->buffer : 0;
}

size_t md_gto_gpu_basis_num_cgtos(md_gto_gpu_basis_t gb) {
    if (!gb) return 0;
    return gb->layout.num_cgtos;
}

size_t md_gto_gpu_basis_num_atoms(md_gto_gpu_basis_t gb) {
    if (!gb) return 0;
    return gb->layout.num_atoms;
}

// ---------------------------------------------------------------------------
// md_gto_gpu_dmat_t  -  a density matrix in 16 x 16 tiles of the AO pairs that meet
// ---------------------------------------------------------------------------

#define GTO_DMAT_T    16u
#define GTO_DMAT_NONE 0xFFFFFFFFu
// The build's revision, reported by md_gto_gpu_dmat_info (the benchmark prints it, so a measurement says
// which kernel it is of). Bump with every change to gto_dmat.slang or to how it is launched.
#define GTO_DMAT_REVISION    "r5 (the tile pairs' index a table of every pair up to 65536 AOs, two levels past them; r4: two levels, blocks of 16 x 16 tiles: linear in the tiles kept, not nt^2; r3: 16 x 128 blocks on the GEMM core, 16 x 4 threads of 4 x 8)"

struct md_gto_gpu_dmat {
    md_gto_dmat_t pat;                      // the pattern (md_gto_dmat_init), without host tiles
    uint32_t      num_ao, nt;               // of pat, for the kernels' arguments
    uint64_t      num_tiles, num_items;
    uint64_t      map_words;                // the index (gto_dmat_index): nt^2, or nb^2 + 256 per kept block pair
    uint32_t      map_format;               // GTO_DMAT_TABLE or GTO_DMAT_LEVELS
    md_gpu_addr_t tao, map, tiles, items, cols_buf;
    md_gpu_addr_t P, w;                     // the orbitals of md_gto_gpu_dmat_build, grown as needed
    size_t        P_cap, w_cap;             // floats
    bool          pattern_shared;           // tao, map, items and cols_buf are another dmat's (md_gto_gpu_dmat_create_like)
};

// The device side of dm, whose pattern (dm->pat) is made: its tables uploaded on stream, its tiles zero. False when out
// of memory (dm then for md_gto_gpu_dmat_destroy).
// The tile pairs' index (gto_dmat_common.slang, gto_dmat_entry), in one of two formats:
//   GTO_DMAT_TABLE   a table of every tile pair, nt^2 words: up to GTO_DMAT_TABLE_MAX_AO AOs, where it is the faster
//                    (one read where the other takes two, a warp's reads of a row consecutive: 8-9% of the
//                    isosurfaces on a GTX 1060 at 9636 AOs, 1-4% on an M4 Pro)
//   GTO_DMAT_LEVELS  two levels, nb^2 words (nb = ceil(nt / 16)), one per pair of blocks of 16 x 16 tiles (block
//                    I >> 4, J >> 4, I <= J), each the offset in the index of the block pair's 256 words or none;
//                    after them those words, per tile pair of the block pair (row I & 15, column J & 15) its entry in
//                    the pool or none. Linear in the tiles kept: past that, where the table grows to 1.08 GB at
//                    263k AOs and this is tens of MB.
// Built from the pattern's rows. GTO_DMAT_INDEX=table or levels overrides the choice (read at each build: for tests
// and measurements). Returns the words (temp), their number in *out_words, the format in *out_format.
#define GTO_DMAT_TABLE          0u
#define GTO_DMAT_LEVELS         1u
#define GTO_DMAT_TABLE_MAX_AO   65536u      // the table 64 MB
static uint32_t* gto_dmat_index(md_temp_scope_t temp, const md_gto_dmat_t* pat, uint64_t* out_words, uint32_t* out_format) {
    const uint32_t nt = pat->nt, nb = (nt + 15) / 16;
    const char* force = md_os_env_get("GTO_DMAT_INDEX");
    const bool table = force && force[0] ? !md_str_eq(md_str_from_cstr(force), MD_STR_LIT("levels")) : pat->num_ao <= GTO_DMAT_TABLE_MAX_AO;
    *out_format = table ? GTO_DMAT_TABLE : GTO_DMAT_LEVELS;
    if (table) {
        const uint64_t words = (uint64_t)nt * nt;
        uint32_t* map = (uint32_t*)md_temp_alloc(temp, sizeof(uint32_t) * MD_MAX(1, words));
        if (!map) return NULL;
        for (uint64_t i = 0; i < words; ++i) map[i] = GTO_DMAT_NONE;
        for (uint32_t I = 0; I < nt; ++I) {
            for (uint64_t e = pat->row_ptr[I]; e < pat->row_ptr[I + 1]; ++e) map[(uint64_t)I * nt + pat->cols[e]] = (uint32_t)e;
        }
        *out_words = words;
        return map;
    }
    const uint64_t top = (uint64_t)nb * nb;
    // the kept block pairs, numbered in the order met: first their number, in place of the offsets
    uint32_t* idx = (uint32_t*)md_temp_alloc(temp, sizeof(uint32_t) * MD_MAX(1, top));
    if (!idx) return NULL;
    for (uint64_t i = 0; i < top; ++i) idx[i] = GTO_DMAT_NONE;
    uint32_t nsub = 0;
    for (uint32_t I = 0; I < nt; ++I) {
        for (uint64_t e = pat->row_ptr[I]; e < pat->row_ptr[I + 1]; ++e) {
            uint32_t* t = idx + (uint64_t)(I >> 4) * nb + (pat->cols[e] >> 4);
            if (*t == GTO_DMAT_NONE) *t = nsub++;
        }
    }
    const uint64_t words = top + 256 * (uint64_t)nsub;
    if (words >= GTO_DMAT_NONE) {
        MD_LOG_ERROR("md_gto_gpu_dmat: %u block pairs of tiles kept, more than the index's 32-bit offsets hold", nsub);
        return NULL;
    }
    uint32_t* map = (uint32_t*)md_temp_alloc(temp, sizeof(uint32_t) * words);
    if (!map) return NULL;
    for (uint64_t i = 0; i < top; ++i) map[i] = idx[i] == GTO_DMAT_NONE ? GTO_DMAT_NONE : (uint32_t)(top + 256 * (uint64_t)idx[i]);
    for (uint64_t i = top; i < words; ++i) map[i] = GTO_DMAT_NONE;
    for (uint32_t I = 0; I < nt; ++I) {
        for (uint64_t e = pat->row_ptr[I]; e < pat->row_ptr[I + 1]; ++e) {
            const uint32_t J = pat->cols[e];
            map[map[(uint64_t)(I >> 4) * nb + (J >> 4)] + (I & 15) * 16 + (J & 15)] = (uint32_t)e;
        }
    }
    *out_words = words;
    return map;
}

static bool gto_dmat_gpu_setup(md_gpu_stream_t stream, md_gto_gpu_dmat_t dm) {
    const md_gto_dmat_t* pat = &dm->pat;
    const uint32_t nt = pat->nt;
    dm->num_ao = pat->num_ao;
    dm->nt = nt;
    dm->num_tiles = pat->num_tiles;
    dm->num_items = 0;
    for (uint32_t I = 0; I < nt; ++I) dm->num_items += (pat->row_ptr[I + 1] - pat->row_ptr[I] + 7) / 8;

    md_temp_scope_t temp = md_temp_begin();
    uint64_t map_words = 0;
    uint32_t map_format = GTO_DMAT_TABLE;
    uint32_t* map   = gto_dmat_index(temp, pat, &map_words, &map_format);
    uint32_t* items = (uint32_t*)md_temp_alloc(temp, sizeof(uint32_t) * 4 * (size_t)MD_MAX(1, dm->num_items));
    bool ok = map && items;
    dm->map_words = map_words;
    dm->map_format = map_format;
    if (ok) {
        // work items of up to 8 entries of a row
        uint64_t it = 0;
        for (uint32_t I = 0; I < nt; ++I) {
            for (uint64_t e0 = pat->row_ptr[I]; e0 < pat->row_ptr[I + 1]; e0 += 8) {
                items[4 * it + 0] = I;
                items[4 * it + 1] = (uint32_t)e0;
                items[4 * it + 2] = (uint32_t)MD_MIN(8, pat->row_ptr[I + 1] - e0);
                items[4 * it + 3] = 0;
                ++it;
            }
        }
        dm->tao      = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(uint32_t) * dm->num_ao).gpu;
        dm->map      = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(uint32_t) * map_words).gpu;
        dm->items    = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(uint32_t) * 4 * (size_t)MD_MAX(1, dm->num_items)).gpu;
        dm->cols_buf = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(uint32_t) * (size_t)MD_MAX(1, dm->num_tiles)).gpu;
        dm->tiles    = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(float) * 256 * (size_t)MD_MAX(1, dm->num_tiles)).gpu;
        ok = dm->tao && dm->map && dm->items && dm->cols_buf && dm->tiles;
        if (ok) {
            ok = md_gpu_upload(stream, dm->tao, pat->tao, sizeof(uint32_t) * dm->num_ao)
              && md_gpu_upload(stream, dm->map, map, sizeof(uint32_t) * map_words)
              && md_gpu_upload(stream, dm->items, items, sizeof(uint32_t) * 4 * (size_t)MD_MAX(1, dm->num_items))
              && md_gpu_upload(stream, dm->cols_buf, pat->cols, sizeof(uint32_t) * (size_t)MD_MAX(1, dm->num_tiles))
              && md_gpu_memset(stream, dm->tiles, 0, sizeof(float) * 256 * (size_t)MD_MAX(1, dm->num_tiles));
        }
    }
    md_temp_end(temp);
    if (ok) {
        MD_LOG_DEBUG("md_gto_gpu_dmat: %u AOs, %llu of %llu tile pairs: tiles %.1f MB, index %.2f MB (%s)",
                     dm->num_ao, (unsigned long long)dm->num_tiles, (unsigned long long)nt * (nt + 1) / 2, 1024.0 * (double)dm->num_tiles / 1.0e6,
                     4.0 * (double)map_words / 1.0e6, map_format == GTO_DMAT_TABLE ? "a table of every pair" : "two levels");
    }
    return ok;
}

md_gto_gpu_dmat_t md_gto_gpu_dmat_create(md_gpu_stream_t stream, const md_gto_gpu_dmat_desc_t* desc) {
    if (!stream || !desc) {
        MD_LOG_ERROR("md_gto_gpu_dmat_create: invalid arguments");
        return NULL;
    }
    md_gto_gpu_dmat_t dm = (md_gto_gpu_dmat_t)calloc(1, sizeof(struct md_gto_gpu_dmat));
    if (!dm) return NULL;
    const md_gto_dmat_desc_t pd = { .basis = desc->basis, .atom_xyz = desc->atom_xyz, .atom_xyz_stride = desc->atom_xyz_stride,
                                    .cutoff = desc->cutoff, .margin = desc->margin };
    if (!md_gto_dmat_init(&dm->pat, &pd, md_get_heap_allocator())) {
        free(dm);
        return NULL;
    }
    if (!gto_dmat_gpu_setup(stream, dm)) {
        MD_LOG_ERROR("md_gto_gpu_dmat_create: out of memory");
        md_gto_gpu_dmat_destroy(stream, dm);
        return NULL;
    }
    return dm;
}

// A dmat of the pattern pat (copied), its tiles zero
static md_gto_gpu_dmat_t gto_dmat_create_pattern(md_gpu_stream_t stream, const md_gto_dmat_t* pat, const char* who) {
    md_gto_gpu_dmat_t dm = (md_gto_gpu_dmat_t)calloc(1, sizeof(struct md_gto_gpu_dmat));
    if (!dm) return NULL;
    if (!md_gto_dmat_init_like(&dm->pat, pat, md_get_heap_allocator())) {
        free(dm);
        return NULL;
    }
    if (!gto_dmat_gpu_setup(stream, dm)) {
        MD_LOG_ERROR("%s: out of memory", who);
        md_gto_gpu_dmat_destroy(stream, dm);
        return NULL;
    }
    return dm;
}

md_gto_gpu_dmat_t md_gto_gpu_dmat_create_like(md_gpu_stream_t stream, md_gto_gpu_dmat_t like) {
    if (!stream || !like) {
        MD_LOG_ERROR("md_gto_gpu_dmat_create_like: invalid arguments");
        return NULL;
    }
    md_gto_gpu_dmat_t dm = (md_gto_gpu_dmat_t)calloc(1, sizeof(struct md_gto_gpu_dmat));
    if (!dm) return NULL;
    // the host pattern copied (what same_pattern and the builds read), the device's read where like has it
    if (!md_gto_dmat_init_like(&dm->pat, &like->pat, md_get_heap_allocator())) {
        free(dm);
        return NULL;
    }
    dm->num_ao = like->num_ao;
    dm->nt = like->nt;
    dm->num_tiles = like->num_tiles;
    dm->num_items = like->num_items;
    dm->map_words = like->map_words;
    dm->map_format = like->map_format;
    dm->tao = like->tao;
    dm->map = like->map;
    dm->items = like->items;
    dm->cols_buf = like->cols_buf;
    dm->pattern_shared = true;
    const size_t n = 256 * (size_t)MD_MAX(1, dm->num_tiles);
    dm->tiles = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(float) * n).gpu;
    if (!dm->tiles || !md_gpu_memset(stream, dm->tiles, 0, sizeof(float) * n)) {
        MD_LOG_ERROR("md_gto_gpu_dmat_create_like: out of memory");
        md_gto_gpu_dmat_destroy(stream, dm);
        return NULL;
    }
    return dm;
}

md_gto_gpu_dmat_t md_gto_gpu_dmat_upload(md_gpu_stream_t stream, const md_gto_dmat_t* src) {
    if (!stream || !src || !src->perm) {
        MD_LOG_ERROR("md_gto_gpu_dmat_upload: invalid arguments");
        return NULL;
    }
    if (src->num_tiles > 0 && !src->tiles) {
        MD_LOG_ERROR("md_gto_gpu_dmat_upload: the tiles have not been built (md_gto_dmat_build)");
        return NULL;
    }
    md_gto_gpu_dmat_t dm = gto_dmat_create_pattern(stream, src, "md_gto_gpu_dmat_upload");
    if (!dm || dm->num_tiles == 0) return dm;
    // the same tiles in the same order: their values in float
    const size_t n = 256 * (size_t)dm->num_tiles;
    float* dst = (float*)md_gpu_upload_begin(stream, dm->tiles, sizeof(float) * n);
    bool ok = dst != NULL;
    if (ok) {
        for (size_t i = 0; i < n; ++i) dst[i] = (float)src->tiles[i];
        ok = md_gpu_upload_end(stream);
    }
    if (!ok) {
        MD_LOG_ERROR("md_gto_gpu_dmat_upload: the upload of %.1f MB failed", sizeof(float) * n / (1024.0 * 1024.0));
        md_gto_gpu_dmat_destroy(stream, dm);
        return NULL;
    }
    return dm;
}

void md_gto_gpu_dmat_destroy(md_gpu_stream_t stream, md_gto_gpu_dmat_t dm) {
    if (!dm) return;
    if (!dm->pattern_shared) {
        md_gpu_free(stream, dm->tao);
        md_gpu_free(stream, dm->map);
        md_gpu_free(stream, dm->items);
        md_gpu_free(stream, dm->cols_buf);
    }
    md_gpu_free(stream, dm->tiles);
    md_gpu_free(stream, dm->P);
    md_gpu_free(stream, dm->w);
    md_gto_dmat_free(&dm->pat);
    free(dm);
}

bool md_gto_gpu_dmat_pattern_valid(md_gto_gpu_dmat_t dm, const float* atom_xyz, size_t atom_xyz_stride) {
    return dm && md_gto_dmat_pattern_valid(&dm->pat, atom_xyz, atom_xyz_stride);
}

bool md_gto_gpu_dmat_same_pattern(md_gto_gpu_dmat_t a, md_gto_gpu_dmat_t b) {
    return a && b && md_gto_dmat_same_pattern(&a->pat, &b->pat);
}

static bool gto_dmat_grow(md_gpu_stream_t stream, md_gpu_addr_t* buf, size_t* cap, size_t floats) {
    if (*buf && *cap >= floats) return true;
    md_gpu_free(stream, *buf);
    *buf = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(float) * MD_MAX(1, floats)).gpu;
    *cap = *buf ? floats : 0;
    return *buf != 0;
}

// The kept orbitals (of nonzero weight) packed to float in the tiled AO order: P[k][t]. coeff(k, ao): orbital k's
// coefficient of AO ao, at coeff[k * mo_stride + ao * ao_stride]. Packed by blocks of 64 orbitals and 64 tiled AOs,
// so that orbitals stored as columns ([num_ao][num_mo], ao_stride = num_mo) are read along their rows.
static void gto_dmat_pack(float* P, const md_gto_gpu_dmat_t dm, const double* coeff, size_t mo_stride, size_t ao_stride,
                          const double* weight, size_t num_mo, size_t ntao) {
    enum { B = 64 };
    uint32_t* kept = (uint32_t*)malloc(sizeof(uint32_t) * (num_mo + 1));
    size_t r = 0;
    for (size_t k = 0; k < num_mo; ++k) if (weight[k] != 0.0) kept[r++] = (uint32_t)k;
    for (size_t t0 = 0; t0 < ntao; t0 += B) {
        const size_t t1 = MD_MIN(ntao, t0 + B);
        for (size_t k0 = 0; k0 < r; k0 += B) {
            const size_t k1 = MD_MIN(r, k0 + B);
            for (size_t t = t0; t < t1; ++t) {
                const int32_t ao = dm->pat.perm[t];
                if (ao < 0) {
                    for (size_t k = k0; k < k1; ++k) P[k * ntao + t] = 0.0f;
                    continue;
                }
                const double* src = coeff + (size_t)ao * ao_stride;
                for (size_t k = k0; k < k1; ++k) P[k * ntao + t] = (float)src[(size_t)kept[k] * mo_stride];
            }
        }
    }
    free(kept);
}

static bool gto_dmat_build_packed(md_gpu_stream_t stream, md_gto_gpu_dmat_t dm, const double* coeff, size_t mo_stride, size_t ao_stride,
                                  const double* weight, size_t num_mo) {
    if (!stream || !dm || !coeff || !weight) {
        MD_LOG_ERROR("md_gto_gpu_dmat_build: invalid arguments");
        return false;
    }
    if (!gto_gpu_device) {
        MD_LOG_ERROR("md_gto_gpu_dmat_build: md_gto_gpu_initialize has not been called");
        return false;
    }
    ensure_kernel(gto_gpu_device, &gto_k_dmat_tiles_core, md_shader_gto_dmat_dmat_tiles_core_kernel());
    if (!gto_k_dmat_tiles_core) return false;
    size_t r = 0;
    for (size_t k = 0; k < num_mo; ++k) r += weight[k] != 0.0;
    if (r == 0 || dm->num_tiles == 0) {
        return md_gpu_memset(stream, dm->tiles, 0, sizeof(float) * 256 * (size_t)MD_MAX(1, dm->num_tiles));
    }
    const size_t ntao = (size_t)dm->nt * GTO_DMAT_T;
    if (!gto_dmat_grow(stream, &dm->P, &dm->P_cap, r * ntao) || !gto_dmat_grow(stream, &dm->w, &dm->w_cap, r)) {
        MD_LOG_ERROR("md_gto_gpu_dmat_build: out of device memory (%zu orbitals)", r);
        return false;
    }
    float* P = (float*)md_gpu_upload_begin(stream, dm->P, sizeof(float) * r * ntao);
    if (!P) return false;
    gto_dmat_pack(P, dm, coeff, mo_stride, ao_stride, weight, num_mo, ntao);
    if (!md_gpu_upload_end(stream)) return false;
    float* w = (float*)md_gpu_upload_begin(stream, dm->w, sizeof(float) * r);
    if (!w) return false;
    size_t k1 = 0;
    for (size_t k = 0; k < num_mo; ++k) if (weight[k] != 0.0) w[k1++] = (float)weight[k];
    if (!md_gpu_upload_end(stream)) return false;

    const uint32_t gx = (uint32_t)MD_MIN(dm->num_items, 65535u);
    const uint32_t gy = (uint32_t)MD_DIV_UP(dm->num_items, gx);
    gto_dmat_args_t a = {
        .num_mo = (uint32_t)r, .num_items = (uint32_t)dm->num_items, .items_x = gx, .ntao = (uint32_t)ntao,
        .P = dm->P, .w = dm->w, .items = dm->items, .cols = dm->cols_buf, .tiles = dm->tiles,
    };
    return md_gpu_launch(stream, gto_k_dmat_tiles_core, md_gpu_grid(gx, gy, 1), &a, sizeof(a));
}

bool md_gto_gpu_dmat_build_columns(md_gpu_stream_t stream, md_gto_gpu_dmat_t dm, const double* coeff, size_t ld, const double* weight, size_t num_mo) {
    if (!dm || ld < num_mo) {
        MD_LOG_ERROR("md_gto_gpu_dmat_build_columns: invalid arguments");
        return false;
    }
    return gto_dmat_build_packed(stream, dm, coeff, 1, ld, weight, num_mo);
}

void md_gto_gpu_dmat_view(md_gto_gpu_dmat_view_t* out, md_gto_gpu_dmat_t dm) {
    if (!out) return;
    md_memset(out, 0, sizeof(*out));
    if (!dm) return;
    out->num_ao = dm->num_ao;
    out->nt = dm->nt;
    out->num_tiles = dm->num_tiles;
    out->tao = dm->tao;
    out->map = dm->map;
    out->map_format = dm->map_format;
    out->tiles = dm->tiles;
}

bool md_gto_gpu_dmat_build(md_gpu_stream_t stream, md_gto_gpu_dmat_t dm, const double* coeff, const double* weight, size_t num_mo) {
    if (!dm) {
        MD_LOG_ERROR("md_gto_gpu_dmat_build: invalid arguments");
        return false;
    }
    return gto_dmat_build_packed(stream, dm, coeff, dm->num_ao, 1, weight, num_mo);
}

void md_gto_gpu_dmat_info(md_gto_gpu_dmat_info_t* out, md_gto_gpu_dmat_t dm) {
    if (!out) return;
    md_memset(out, 0, sizeof(*out));
    out->revision = GTO_DMAT_REVISION;     // the build's, with or without a dmat
    if (!dm) return;
    out->num_ao = dm->num_ao;
    out->num_tiles = (size_t)dm->num_tiles;
    out->num_tiles_total = (size_t)dm->nt * (dm->nt + 1) / 2;
    out->cutoff = dm->pat.cutoff;
    out->margin = dm->pat.margin;
    out->index_bytes = sizeof(uint32_t) * (size_t)dm->map_words;
    out->index_format = dm->map_format;
    out->bytes = sizeof(float) * 256 * (size_t)dm->num_tiles + out->index_bytes + sizeof(uint32_t) * ((size_t)dm->num_ao + 4 * (size_t)dm->num_items + (size_t)dm->num_tiles);
}

size_t md_gto_gpu_atom_buffer_size(size_t num_atoms) {
    return sizeof(float) * 4 * num_atoms;
}

void md_gto_gpu_atom_pack(float* dst_atom_xyzw, const float* atom_xyz, size_t atom_xyz_stride, size_t num_atoms) {
    MD_ASSERT(dst_atom_xyzw && atom_xyz);
    const size_t stride = atom_xyz_stride == 0 ? sizeof(float) * 3 : atom_xyz_stride;
    if (stride == 16) {
        md_memcpy(dst_atom_xyzw, atom_xyz, sizeof(float) * 4 * num_atoms);
    } else {
        for (size_t i = 0; i < num_atoms; ++i) {
            const float* ap = (const float*)((const uint8_t*)atom_xyz + i * stride);
            dst_atom_xyzw[i * 4 + 0] = ap[0];
            dst_atom_xyzw[i * 4 + 1] = ap[1];
            dst_atom_xyzw[i * 4 + 2] = ap[2];
            dst_atom_xyzw[i * 4 + 3] = 0.0f;
        }
    }
}

static void gto_fill_common_args(md_gpu_float4x4* w2m, md_gpu_float4x4* i2w, md_gpu_float4* step,
                                 md_gpu_uint4* grid_dim, const md_grid_t* grid, const float sample_offset[3]) {
    world_to_model_matrix((float(*)[4])w2m->m, grid);
    index_to_world_matrix((float(*)[4])i2w->m, grid, sample_offset);
    step->x = grid->spacing.elem[0];
    step->y = grid->spacing.elem[1];
    step->z = grid->spacing.elem[2];
    step->w = 0.0f;
    grid_dim->x = (uint32_t)grid->dim[0];
    grid_dim->y = (uint32_t)grid->dim[1];
    grid_dim->z = (uint32_t)grid->dim[2];
    grid_dim->w = 0;
}

static bool gto_loc_launch_gemm(md_gpu_stream_t stream, const md_gto_gpu_localization_desc_t* desc);

// The algorithm asked for: the GEMM path (the only one; 0 takes it), or false (logged)
static bool gto_loc_algo_ok(const md_gto_gpu_localization_desc_t* desc) {
    if (desc && desc->algorithm != MD_GTO_GPU_LOCALIZATION_ALGO_DEFAULT && desc->algorithm != MD_GTO_GPU_LOCALIZATION_ALGO_GEMM) {
        MD_LOG_ERROR("md_gto_gpu_localization: unknown algorithm %d", (int)desc->algorithm);
        return false;
    }
    return true;
}

bool md_gto_gpu_localization_launch(md_gpu_stream_t stream, const md_gto_gpu_localization_desc_t* desc) {
    return gto_loc_algo_ok(desc) && gto_loc_launch_gemm(stream, desc);
}

#define GTO_GEMM_BLOCK_VOXELS 512u
#define GTO_GEMM_GROUP_VOXELS 128u   // voxels per group of the GEMM-pass kernels
#define GTO_GEMM_DEFAULT_SCRATCH ((size_t)256 << 20)

typedef struct {
    md_gpu_kernel_t large;      // kernel for blocks with more than small_n AOs (and all blocks if small is NULL)
    md_gpu_kernel_t small;      // optional kernel for blocks with at most small_n AOs
    uint32_t large_gp;          // voxels per group of 'large'
    uint32_t small_gp;
    uint32_t small_n;
    char     label[64];
} gto_gemm_cfg_t;

/* Which GEMM pass on the GEMM core: the density's, or ELF's and LOL's */
typedef enum { GTO_GEMM_PASS_DENSITY, GTO_GEMM_PASS_LOC } gto_gemm_pass_t;

/* The AO tile of a GEMM pass (32 or 64), and the block size up to which the 32-wide kernel takes a block instead
   (-1: none). The time of 64 (with 32 for blocks of n <= 32) relative to 32's:
     the density, large systems (C60 on a fine grid, C60 with d/f shells, C240; branch gto_kernel_eval):
       GTX 1060 1.09, L4 0.85, M4 Pro 1.17, HD 530 0.80
     the density, mol and the protein, volumes and planes (gemm-bench r6):
       M4 Pro 0.95-1.11, RTX 3080 0.92 (the protein's volume; the rest, runs of about 1 ms, 0.97-1.02),
       GTX 1060 1.06-1.21, HD 530 0.73-0.85
     ELF and LOL, the same (gemm-bench r6):
       M4 Pro 0.96-1.00 (a plane of mol 1.04-1.11), RTX 3080 0.84-1.00, GTX 1060 0.94-1.00, HD 530 0.78-0.95
   ELF and LOL take 64 on every GPU; the density 32 on Apple, 64 elsewhere: on NVIDIA the L4 and the RTX 3080 are
   faster with 64, the GTX 1060 the exception. AMD is unmeasured and gets the NVIDIA choice. */
static void gto_gemm_auto_config(gto_gemm_pass_t pass, uint32_t* gm, int32_t* small_n) {
    *gm = 64; *small_n = 32;
    if (pass == GTO_GEMM_PASS_DENSITY && gto_gpu_vendor == 0x106B) {   /* Apple */
        *gm = 32; *small_n = -1;
    }
}

/* Voxels per group of the ELF and LOL GEMM pass: 128 rows of four channels */
#define GTO_LOC_CORE_GROUP_VOXELS 32u

static md_gpu_kernel_t gto_gemm_pass_kernel(gto_gemm_pass_t pass, uint32_t gm) {
    return pass == GTO_GEMM_PASS_LOC ? gto_loc_core_kernel(gm) : gto_density_core_kernel(gm);
}

static bool gto_gemm_config_pass(gto_gemm_cfg_t* cfg, gto_gemm_pass_t pass, uint32_t gm, int32_t sn) {
    md_memset(cfg, 0, sizeof(*cfg));
    uint32_t agm; int32_t asn;
    gto_gemm_auto_config(pass, &agm, &asn);
    if (gm == 0) gm = agm;
    if (sn == 0) sn = asn;
    if (gm == 32) sn = -1;   // already the small tile

    const uint32_t gp = pass == GTO_GEMM_PASS_LOC ? GTO_LOC_CORE_GROUP_VOXELS : GTO_GEMM_GROUP_VOXELS;
    const char* what = pass == GTO_GEMM_PASS_LOC ? "4 rows a voxel, " : "";
    if (!gto_density_gemm_kernels()) return false;
    cfg->large    = gto_gemm_pass_kernel(pass, gm);
    cfg->large_gp = gp;
    if (!cfg->large) {
        MD_LOG_ERROR("md_gto_gpu: no GEMM kernel for a %u-wide AO tile (32 or 64)", gm);
        return false;
    }
    if (sn > 0) {
        cfg->small    = gto_gemm_pass_kernel(pass, 32);
        cfg->small_gp = gp;
        cfg->small_n  = (uint32_t)sn;
        md_snprintf(cfg->label, sizeof(cfg->label), "%s%ux%u, %ux32 for n<=%d", what, GTO_GEMM_GROUP_VOXELS, gm, GTO_GEMM_GROUP_VOXELS, sn);
    } else {
        md_snprintf(cfg->label, sizeof(cfg->label), "%s%ux%u", what, GTO_GEMM_GROUP_VOXELS, gm);
    }
    return true;
}

static bool gto_gemm_config(gto_gemm_cfg_t* cfg, const md_gto_gpu_density_desc_t* desc) {
    return gto_gemm_config_pass(cfg, GTO_GEMM_PASS_DENSITY, desc->gemm_tile, desc->gemm_small_block);
}

// Fills the parts of the GEMM-path argument block that the density, ELF and LOL share.
static void gto_gemm_args_init(gto_density_gemm_args_t* a, const md_grid_t* grid, const float sample_offset[3],
                               md_gto_gpu_basis_t gb, md_gpu_addr_t atom_xyz, md_gto_op_t op, md_gpu_storage_tex_t out) {
    md_memset(a, 0, sizeof(*a));
    const md_gto_basis_layout_t* L = &gb->layout;
    const md_gpu_addr_t base = gb->buffer;
    gto_fill_common_args(&a->world_to_model, &a->index_to_world, &a->step, &a->grid_dim, grid, sample_offset);
    const int sh = gto_shape_of_dim(a->grid_dim.z);
    const uint32_t* blk = gto_block_shape[sh];
    a->block_shape    = gto_block_shape_arg(sh);
    a->block_dim.x    = MD_DIV_UP(a->grid_dim.x, blk[0]);
    a->block_dim.y    = MD_DIV_UP(a->grid_dim.y, blk[1]);
    a->block_dim.z    = MD_DIV_UP(a->grid_dim.z, blk[2]);
    a->num_shells     = L->num_shells;
    a->num_aos        = L->num_cgtos;
    a->operation      = (uint32_t)op;
    a->shell_atom_idx = base + L->off_shell_atom_idx;
    a->shell_r        = base + L->off_shell_r;
    a->shell_info     = base + L->off_shell_info;
    a->shell_prim     = base + L->off_shell_prim;
    a->atom_xyz       = atom_xyz;
    a->out_tex        = out;
}

/* ELF or LOL through the two passes (MD_GTO_GPU_LOCALIZATION_ALGO_GEMM): Phi with gradients (four rows per AO), a
   D_b and a GEMM pass per spin, each spin's terms per voxel, and the finish that makes ELF or LOL of them */
typedef struct gto_gemm_loc_t {
    uint32_t        on;
    uint32_t        num_spins;
    md_gpu_addr_t   D[2], tao[2], map[2];   /* each spin's matrix: a dmat's tiles */
    uint32_t        nt, fmt;                /* every spin's in one pattern: one format */
} gto_gemm_loc_t;

// The two-pass path: count, plan batches (blocks the calling thread for the counts),
// then per batch the Phi pass, optionally the D_b gather, and the consumer kernel(s)
// in cfg. `a` must be initialised (gto_gemm_args_init) with the consumer's fields set.
/* The GEMM path in two halves: the counting pass, whose per-block counts come back to the host, and the
   batches planned from them. md_gto_gpu_density_launch waits for the counts between the two on the calling
   thread; a job (md_gto_gpu_density_job_begin) issues the second half when they are there. */
typedef struct gto_gemm_pending_t {
    md_gpu_stream_t         stream;
    gto_density_gemm_args_t a;
    gto_gemm_cfg_t          cfg;
    gto_gemm_loc_t          loc;
    size_t                  scratch_bytes;
    bool                    pregather_D;
    uint32_t                num_blocks;
    md_gpu_addr_t           counts;
    md_gpu_mem_t            counts_rb;
    md_gpu_sync_t           sync;       /* the counts on the host */
    md_tick_t               t_count0;
    double                  waited_ms;  /* the calling thread's wait for them, the launch's */
    uint64_t                piece_work; /* the work of a submission, 0: GTO_GEMM_PIECE_WORK (set after the count) */
} gto_gemm_pending_t;

/* Pass 0: per-block counts, copied to the host to plan the batches. False when there is nothing to do or it
   could not be issued (logged). */
static bool gto_gemm_count(gto_gemm_pending_t* p, md_gpu_stream_t stream, const gto_density_gemm_args_t* ap, size_t scratch_bytes, bool pregather_D, const gto_gemm_cfg_t* cfgp) {
    md_memset(p, 0, sizeof(*p));
    if (!gto_k_density_gemm_count || !gto_k_density_gemm_phi || !gto_k_density_gemm_dgather) {
        MD_LOG_ERROR("md_gto: GEMM-path kernels not available (md_gto_gpu_initialize not called?)");
        return false;
    }
    p->stream = stream;
    p->a = *ap;
    p->cfg = *cfgp;
    p->scratch_bytes = scratch_bytes;
    p->pregather_D = pregather_D;
    p->a.d_mode = pregather_D ? 1 : 0;

    const uint32_t num_blocks = p->a.block_dim.x * p->a.block_dim.y * p->a.block_dim.z;
    if (num_blocks == 0) return false;
    p->num_blocks = num_blocks;

    const size_t counts_size = sizeof(uint32_t) * 2 * num_blocks;
    p->counts = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, counts_size).gpu;
    p->counts_rb = md_gpu_malloc(stream, MD_GPU_MEM_HOST_READ, counts_size);
    if (!p->counts || !p->counts_rb.cpu) {
        MD_LOG_ERROR("md_gto_gpu_density_launch: failed to allocate block counts");
        md_gpu_free(stream, p->counts);
        md_gpu_free(stream, p->counts_rb.gpu);
        return false;
    }
    p->t_count0 = md_tick_now();
    p->a.block_counts = p->counts;
    p->a.num_blocks   = num_blocks;
    md_gpu_launch(stream, gto_k_density_gemm_count, md_gpu_grid(p->a.block_dim.x, p->a.block_dim.y, p->a.block_dim.z), &p->a, sizeof(p->a));
    md_gpu_copy(stream, p->counts_rb.gpu, p->counts, counts_size);
    p->sync = md_gpu_stream_record(stream);
    return true;
}

/* What the counting pass left, dropped without the rest (stream-ordered) */
static void gto_gemm_drop(gto_gemm_pending_t* p) {
    md_gpu_free(p->stream, p->counts);
    md_gpu_free(p->stream, p->counts_rb.gpu);
    p->counts = 0;
    p->counts_rb = (md_gpu_mem_t){0};
}

/* The second half in PIECES: launches of up to about GTO_GEMM_PIECE_WORK, each piece ended by a submission.
   The watchdog (TDR) times what it is handed, the submission, not the dispatch: as one submission, the total
   density of a protein over a fine grid is seconds of GPU work, which on Windows loses the device
   (VK_ERROR_DEVICE_LOST) and until then keeps the display's work off the GPU. As pieces, the OS schedules the
   display between them (md_gto_int met the same: GTO_INT_SUBMIT_DISPATCHES). A launch issues every piece at
   once; a job (md_gto_gpu_density_job_begin) keeps a few in flight and issues the next as the GPU passes one,
   so that it tells how far it is and can be dropped midway.

   The batches are planned as before (by the scratch budget); a piece is consecutive batches, and a batch whose
   GEMM pass is more than a piece is split by its blocks (each entry of the table names its own Phi offsets, so
   any range of a batch's entries is a launch of its own once the batch's Phi pass is issued). */

/* A piece's work in multiply-adds: 512 x n_ao x n_ao per block for the density's GEMM, and GTO_GEMM_PHI_WORK per
   voxel and AO for the Phi pass. 2^34: a few ms on an RTX 3080, ~20 ms on
   a GTX 1060, some hundreds on a low-end integrated GPU, all far from the 2 s watchdog; a submission costs tens
   of microseconds. */
#define GTO_GEMM_PIECE_WORK ((uint64_t)1 << 34)
#define GTO_GEMM_PHI_WORK   64u

typedef struct { uint32_t first, count, num_small; uint64_t n_ao, n_db; } gto_gemm_batch_t;

typedef struct gto_gemm_plan_t {
    md_gpu_stream_t         stream;
    gto_density_gemm_args_t a;
    gto_gemm_cfg_t          cfg;
    gto_gemm_loc_t          loc;
    md_gpu_addr_t           terms_buf;      /* loc: the batch's terms */
    bool                    pregather_D;
    bool                    profile;        /* MD_GTO_GEMM_PROFILE: synchronised after every pass */
    uint64_t                piece_work;
    uint32_t                num_blocks;
    uint32_t                num_entries;
    uint32_t                num_batches;    /* the real ones; batches[num_batches] holds the empty blocks */
    gto_gemm_batch_t*       batches;
    uint32_t*               table;          /* the host's copy, 8 per entry: [3] the block's AO count */
    md_gpu_addr_t           table_buf, phi_buf, ao_buf, db_buf;
    uint64_t                max_ao, max_db;
    /* Where the issuing is: the batch, whether its Phi pass is issued, the next of its entries for the GEMM */
    uint32_t                bi;
    bool                    phi_issued;
    uint32_t                cursor;
    uint64_t                work_total;
    uint64_t                work_issued;
    uint32_t                pieces;
    double                  t_count;        /* ms of the calling thread on the counts and the plan */
    /* profile only (MD_GTO_GEMM_PROFILE): each pass its own submission, its GPU time (the wall time where the queue
       cannot time), and what the passes do: the GEMM's multiply-adds as the core makes them, Phi's values, D_b's */
    double                  t_phi, t_dgather, t_gemm, t_finish;
    bool                    t_wall;         /* some pass timed by the wall clock */
    uint64_t                prof_macs, prof_phi, prof_db;
} gto_gemm_plan_t;

/* Rows of Phi per AO: 4 for ELF and LOL (the value and the gradient), else 1 */
static inline uint64_t gto_gemm_channels(const gto_gemm_plan_t* P) {
    return P->loc.on ? 4 : 1;
}

/* Spins of D_b (ELF and LOL of an open shell: 2) */
static inline uint64_t gto_gemm_spins(const gto_gemm_plan_t* P) {
    return P->loc.on ? P->loc.num_spins : 1;
}

static inline uint64_t gto_gemm_phi_work(const gto_gemm_plan_t* P, uint64_t na) {
    return GTO_GEMM_BLOCK_VOXELS * na * GTO_GEMM_PHI_WORK * gto_gemm_channels(P) + (P->pregather_D ? na * na * gto_gemm_spins(P) : 0);
}

static inline uint64_t gto_gemm_gemm_work(const gto_gemm_plan_t* P, uint64_t na) {
    /* ELF and LOL: four rows a voxel, per spin; + 1: an empty block still writes its voxels */
    return GTO_GEMM_BLOCK_VOXELS * (na * na * gto_gemm_channels(P) * gto_gemm_spins(P) + 1);
}

static void gto_gemm_plan_free(gto_gemm_plan_t* P) {
    if (!P) return;
    /* stream-ordered: what is in flight reads them first */
    md_gpu_free(P->stream, P->terms_buf);
    md_gpu_free(P->stream, P->db_buf);
    md_gpu_free(P->stream, P->ao_buf);
    md_gpu_free(P->stream, P->phi_buf);
    md_gpu_free(P->stream, P->table_buf);
    free(P->table);
    free(P->batches);
    free(P);
}

/* The batches, planned from the counts (which must be on the host: p->sync complete). NULL when the scratch
   could not be had (logged). Takes what the counting pass left either way. */
static gto_gemm_plan_t* gto_gemm_plan(gto_gemm_pending_t* p) {
    md_gpu_stream_t stream = p->stream;
    const md_tick_t t_plan0 = md_tick_now();
    const uint32_t num_blocks = p->num_blocks;
    const md_gpu_mem_t counts_rb = p->counts_rb;
    md_gpu_free(stream, p->counts);
    p->counts = 0;
    p->counts_rb = (md_gpu_mem_t){0};

    gto_gemm_plan_t* P = (gto_gemm_plan_t*)calloc(1, sizeof(gto_gemm_plan_t));
    if (P) {
        P->table   = (uint32_t*)malloc(sizeof(uint32_t) * 8 * MD_MAX(1, num_blocks));
        P->batches = (gto_gemm_batch_t*)malloc(sizeof(gto_gemm_batch_t) * (num_blocks + 1));
    }
    if (!P || !P->table || !P->batches) {
        MD_LOG_ERROR("md_gto_gpu_density_launch: out of memory for the plan of %u blocks", num_blocks);
        md_gpu_free(stream, counts_rb.gpu);
        if (P) { free(P->table); free(P->batches); free(P); }
        return NULL;
    }
    P->stream      = stream;
    P->a           = p->a;
    P->cfg         = p->cfg;
    P->loc         = p->loc;
    P->pregather_D = p->pregather_D;
    P->profile     = getenv("MD_GTO_GEMM_PROFILE") != NULL;
    P->piece_work  = p->piece_work ? p->piece_work : GTO_GEMM_PIECE_WORK;
    P->num_blocks  = num_blocks;
    gto_density_gemm_args_t* a = &P->a;
    const gto_gemm_cfg_t* cfg = &P->cfg;
    const bool pregather_D = P->pregather_D;

    /* Plan: non-empty blocks in linear order, batched so that each batch's Phi (and
       D_b) fits in the scratch budget. Within a batch the blocks for the small-tile
       kernel come first, so each kernel gets one contiguous range of the table.
       Empty blocks go into one trailing GEMM-only launch that just applies the
       operation with rho = 0. */
    const uint32_t* cnt = (const uint32_t*)counts_rb.cpu;
    const size_t budget = p->scratch_bytes ? p->scratch_bytes : GTO_GEMM_DEFAULT_SCRATCH;
    uint32_t* table = P->table;
    gto_gemm_batch_t* batches = P->batches;
    uint32_t num_batches = 0;
    uint32_t num_entries = 0;
    uint64_t max_ao = 0, max_db = 0, max_count = 0;
    const uint64_t channels = gto_gemm_channels(P), spins = gto_gemm_spins(P);
    md_temp_scope_t temp = md_temp_begin();
    uint32_t* order = (uint32_t*)md_temp_alloc(temp, sizeof(uint32_t) * MD_MAX(1, num_blocks));
    {
        uint32_t num_nonempty = 0;
        for (uint32_t b = 0; b < num_blocks; ++b) {
            if (cnt[2 * b + 1] != 0) order[num_nonempty++] = b;
        }
        uint32_t i0 = 0;
        while (i0 < num_nonempty) {
            /* Extend the batch while it fits (a single oversized block gets its own). */
            uint64_t bytes = 0;
            uint32_t i1 = i0;
            while (i1 < num_nonempty) {
                const uint64_t na = cnt[2 * order[i1] + 1];
                /* Phi (four rows per AO for ELF and LOL), D_b per spin, and ELF's and LOL's terms (5 per voxel and spin) */
                const uint64_t bb = sizeof(float) * (na * GTO_GEMM_BLOCK_VOXELS * channels + (pregather_D ? na * na * spins : 0) +
                                                     (P->loc.on ? 5 * spins * GTO_GEMM_BLOCK_VOXELS : 0));
                if (i1 > i0 && bytes + bb > budget) break;
                bytes += bb;
                i1++;
            }
            gto_gemm_batch_t bt = { .first = num_entries };
            for (int pass = 0; pass < 2; ++pass) {
                for (uint32_t i = i0; i < i1; ++i) {
                    const uint32_t b  = order[i];
                    const uint32_t na = cnt[2 * b + 1];
                    const bool is_small = cfg->small && na <= cfg->small_n;
                    if (is_small != (pass == 0)) continue;
                    uint32_t* e = table + 8 * num_entries;
                    e[0] = b % a->block_dim.x;
                    e[1] = (b / a->block_dim.x) % a->block_dim.y;
                    e[2] = b / (a->block_dim.x * a->block_dim.y);
                    e[3] = na;
                    e[4] = (uint32_t)(bt.n_ao * GTO_GEMM_BLOCK_VOXELS * channels);   // phi offset (floats)
                    e[5] = (uint32_t)bt.n_ao;                             // ao_list offset
                    e[6] = (uint32_t)bt.n_db;                             // D_b offset (floats), of each spin
                    e[7] = bt.count;                                      // the entry in its batch: its terms (ELF, LOL)
                    bt.count     += 1;
                    bt.num_small += is_small ? 1 : 0;
                    bt.n_ao      += na;
                    bt.n_db      += pregather_D ? (uint64_t)na * na : 0;
                    num_entries  += 1;
                    P->work_total += gto_gemm_phi_work(P, na) + gto_gemm_gemm_work(P, na);
                    /* the core's: symmetric k >= m, na (na + 1) / 2 per row */
                    P->prof_macs += GTO_GEMM_BLOCK_VOXELS * channels * spins * ((uint64_t)na * (na + 1) / 2);
                    P->prof_phi  += GTO_GEMM_BLOCK_VOXELS * channels * (uint64_t)na;
                    P->prof_db   += pregather_D ? spins * (uint64_t)na * na : 0;
                }
            }
            max_ao = MD_MAX(max_ao, bt.n_ao);
            max_db = MD_MAX(max_db, bt.n_db);
            max_count = MD_MAX(max_count, bt.count);
            batches[num_batches++] = bt;
            i0 = i1;
        }
        /* Empty blocks */
        gto_gemm_batch_t empty = { .first = num_entries };
        for (uint32_t b = 0; b < num_blocks; ++b) {
            if (cnt[2 * b + 1] != 0) continue;
            uint32_t* e = table + 8 * num_entries;
            e[0] = b % a->block_dim.x;
            e[1] = (b / a->block_dim.x) % a->block_dim.y;
            e[2] = b / (a->block_dim.x * a->block_dim.y);
            e[3] = 0; e[4] = 0; e[5] = 0; e[6] = 0; e[7] = 0;
            empty.count += 1;
            num_entries += 1;
            P->work_total += gto_gemm_gemm_work(P, 0);
        }
        batches[num_batches] = empty;   // stored one past the real batches
    }
    md_temp_end(temp);
    md_gpu_free(stream, counts_rb.gpu);
    P->num_batches = num_batches;
    P->num_entries = num_entries;
    P->max_ao = max_ao;
    P->max_db = max_db;

    const size_t table_size = sizeof(uint32_t) * 8 * MD_MAX(1, num_entries);
    P->table_buf = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, table_size).gpu;
    P->phi_buf   = max_ao ? md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(float) * GTO_GEMM_BLOCK_VOXELS * max_ao * channels).gpu : 0;
    P->ao_buf    = max_ao ? md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(uint32_t) * max_ao).gpu : 0;
    P->db_buf    = max_db ? md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(float) * max_db * spins).gpu : 0;
    P->terms_buf = P->loc.on && max_count ? md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(float) * 5 * spins * GTO_GEMM_BLOCK_VOXELS * max_count).gpu : 0;
    if (!P->table_buf || (max_ao && (!P->phi_buf || !P->ao_buf)) || (max_db && !P->db_buf) || (P->loc.on && max_count && !P->terms_buf)) {
        MD_LOG_ERROR("md_gto_gpu: failed to allocate GEMM scratch (%.1f MB)",
                     (double)(sizeof(float) * (GTO_GEMM_BLOCK_VOXELS * max_ao * channels + max_db * spins +
                                               (P->loc.on ? 5 * spins * GTO_GEMM_BLOCK_VOXELS * max_count : 0))) / (1024.0 * 1024.0));
        gto_gemm_plan_free(P);
        return NULL;
    }
    md_gpu_upload(stream, P->table_buf, table, table_size);
    P->t_count = p->waited_ms + md_tick_to_milliseconds(md_tick_now() - t_plan0);

    a->ao_list  = P->ao_buf;
    a->phi      = P->phi_buf;
    a->D_blocks = P->db_buf;
    a->terms        = P->terms_buf;
    a->terms_stride = (uint32_t)max_count;
    if (P->profile) md_gpu_stream_sync(stream);
    return P;
}

static inline bool gto_gemm_plan_issued(const gto_gemm_plan_t* P) {
    return P->bi > P->num_batches;
}

/* Profile: what was issued since the last mark as a submission of its own, waited for; its GPU time added to *ms
   (the wall time since t0 where the queue cannot time it) */
static void gto_gemm_profile_mark(gto_gemm_plan_t* P, double* ms, md_tick_t t0) {
    const md_gpu_sync_t sync = md_gpu_stream_record(P->stream);
    md_gpu_sync_wait(sync);
    const double wall = md_tick_to_milliseconds(md_tick_now() - t0);
    double sec = 0.0;
    for (int i = 0; i < 20; ++i) {
        if (md_gpu_sync_gpu_seconds(sync, &sec)) { *ms += sec * 1.0e3; return; }
        md_thread_sleep(1);     /* Metal: the time comes with the completion handler */
    }
    *ms += wall;
    P->t_wall = true;
}

/* ELF and LOL: the arguments of spin sp's D_b (its gather and its GEMM pass): its matrix, its part of D_blocks */
static void gto_gemm_loc_spin(gto_gemm_plan_t* P, uint32_t sp) {
    gto_density_gemm_args_t* a = &P->a;
    a->spin          = sp;
    a->d_spin_offset = (uint32_t)(sp * P->max_db);
    a->D_matrix      = P->loc.D[sp];
    a->dm_nt         = P->loc.nt;
    a->dm_fmt        = P->loc.fmt;
    a->dm_tao        = P->loc.tao[sp];
    a->dm_map        = P->loc.map[sp];
}

static void gto_gemm_launch_entries(gto_gemm_plan_t* P, md_gpu_kernel_t k, uint32_t per_block_groups, uint32_t first, uint32_t count) {
    P->a.num_blocks  = count;
    P->a.block_table = P->table_buf + sizeof(uint32_t) * 8 * first;
    md_gpu_launch(P->stream, k, md_gpu_grid(count * per_block_groups, 1, 1), &P->a, sizeof(P->a));
}

/* One piece: launches up to about P->piece_work (at least one), not yet submitted. The stream must be in
   implicit order: the GEMM reads what the Phi pass of its batch wrote, the next Phi pass overwrites it. */
static void gto_gemm_issue_piece(gto_gemm_plan_t* P) {
    const gto_gemm_cfg_t* cfg = &P->cfg;
    uint64_t w = 0;
    while (P->bi <= P->num_batches && w < P->piece_work) {
        const gto_gemm_batch_t* bt = &P->batches[P->bi];
        if (bt->count == 0) {
            P->bi++;
            continue;
        }
        if (P->bi < P->num_batches && !P->phi_issued) {
            md_tick_t t0 = md_tick_now();
            gto_gemm_launch_entries(P, P->loc.on ? gto_k_density_gemm_phi_grad : gto_k_density_gemm_phi, 1, bt->first, bt->count);
            if (P->profile) { gto_gemm_profile_mark(P, &P->t_phi, t0); t0 = md_tick_now(); }
            if (P->loc.on) {
                /* each spin's D_b, from its matrix */
                for (uint32_t sp = 0; sp < P->loc.num_spins; ++sp) {
                    gto_gemm_loc_spin(P, sp);
                    gto_gemm_launch_entries(P, gto_k_density_gemm_dgather, 1, bt->first, bt->count);
                }
            } else if (P->pregather_D) {
                gto_gemm_launch_entries(P, gto_k_density_gemm_dgather, 1, bt->first, bt->count);
            }
            if (P->profile && (P->loc.on || P->pregather_D)) gto_gemm_profile_mark(P, &P->t_dgather, t0);
            for (uint32_t i = 0; i < bt->count; ++i) w += gto_gemm_phi_work(P, P->table[8 * (bt->first + i) + 3]);
            P->phi_issued = true;
        }
        /* The GEMM over the batch's entries from the cursor, as many as the piece has room for */
        uint32_t end = P->cursor;
        do {
            w += gto_gemm_gemm_work(P, P->table[8 * (bt->first + end) + 3]);
            end++;
        } while (end < bt->count && w < P->piece_work);
        md_tick_t t0 = md_tick_now();
        if (P->loc.on) {
            /* ELF and LOL: a GEMM pass per spin into the terms, then the values of them; the empty blocks only the latter */
            const bool empty = P->bi == P->num_batches;
            if (!empty) {
                for (uint32_t sp = 0; sp < P->loc.num_spins; ++sp) {
                    gto_gemm_loc_spin(P, sp);
                    const uint32_t s0 = P->cursor, s1 = MD_MIN(end, bt->num_small);
                    if (s1 > s0) gto_gemm_launch_entries(P, cfg->small, GTO_GEMM_BLOCK_VOXELS / cfg->small_gp, bt->first + s0, s1 - s0);
                    const uint32_t l0 = MD_MAX(P->cursor, bt->num_small);
                    if (end > l0) gto_gemm_launch_entries(P, cfg->large, GTO_GEMM_BLOCK_VOXELS / cfg->large_gp, bt->first + l0, end - l0);
                }
            }
            if (P->profile) { gto_gemm_profile_mark(P, &P->t_gemm, t0); t0 = md_tick_now(); }
            P->a.terms_valid = empty ? 0u : 1u;
            gto_gemm_launch_entries(P, gto_k_loc_core_finish, 1, bt->first + P->cursor, end - P->cursor);
            if (P->profile) gto_gemm_profile_mark(P, &P->t_finish, t0);
        } else {
        /* the small kernel's entries first, as the batch holds them */
        const uint32_t s0 = P->cursor, s1 = MD_MIN(end, bt->num_small);
        if (s1 > s0) gto_gemm_launch_entries(P, cfg->small, GTO_GEMM_BLOCK_VOXELS / cfg->small_gp, bt->first + s0, s1 - s0);
        const uint32_t l0 = MD_MAX(P->cursor, bt->num_small);
        if (end > l0) gto_gemm_launch_entries(P, cfg->large, GTO_GEMM_BLOCK_VOXELS / cfg->large_gp, bt->first + l0, end - l0);
        if (P->profile) gto_gemm_profile_mark(P, &P->t_gemm, t0);
        }
        P->cursor = end;
        if (end == bt->count) {
            P->bi++;
            P->cursor = 0;
            P->phi_issued = false;
        }
    }
    P->work_issued += w;
    P->pieces += 1;
}

static void gto_gemm_plan_log(const gto_gemm_plan_t* P) {
    const gto_density_gemm_args_t* a = &P->a;
    const uint32_t nonempty = P->num_entries - P->batches[P->num_batches].count;
    if (P->profile) {
        uint64_t total_ao = 0, total_small = 0;
        for (uint32_t i = 0; i < P->num_batches; ++i) { total_ao += P->batches[i].n_ao; total_small += P->batches[i].num_small; }
        /* the passes' rates: G multiply-adds / s of the GEMM, G values / s of Phi (with its GB written), GB / s of D_b */
        const double gb = 1.0 / (1024.0 * 1024.0 * 1024.0);
        MD_LOG_INFO("GTO %s (GEMM) profile r2 (%s, a submission per pass): count+plan %.2f ms (host) | phi %.2f ms: %.2f G values, %.2f GB, %.1f G values/s | "
                    "dgather %.2f ms: %.2f GB | gemm[%s] %.2f ms: %.1f G multiply-adds, %.0f G/s | finish %.2f ms | %u batches, %u pieces, avg %.0f AOs per non-empty block, %.0f%% small",
                    P->loc.on ? (a->lol == 2 ? "density with gradient" : a->lol ? "LOL" : "ELF") : "density", P->t_wall ? "wall time: the queue does not time" : "GPU time",
                    P->t_count,
                    P->t_phi, (double)P->prof_phi * 1.0e-9, (double)P->prof_phi * sizeof(float) * gb, P->t_phi > 0 ? (double)P->prof_phi * 1.0e-6 / P->t_phi : 0.0,
                    P->t_dgather, (double)P->prof_db * sizeof(float) * gb,
                    P->cfg.label, P->t_gemm, (double)P->prof_macs * 1.0e-9, P->t_gemm > 0 ? (double)P->prof_macs * 1.0e-6 / P->t_gemm : 0.0,
                    P->t_finish, P->num_batches, P->pieces,
                    (double)total_ao / MD_MAX(1, nonempty), 100.0 * (double)total_small / MD_MAX(1, nonempty));
    }
    MD_LOG_DEBUG("GTO %s (GEMM [%s], " MD_GTO_GPU_GEMM_PIECES_REVISION "; " MD_GTO_GPU_GEMM_CORE_REVISION "): %u blocks, %u non-empty, %u batches in %u pieces (%.1f G multiply-adds), max %.1f MB Phi per batch; the calling thread spent %.1f ms on the counts (waiting for them, and what the stream held before them, unless a job) and the plan",
                 P->loc.on ? (a->lol == 2 ? "density with gradient" : a->lol ? "LOL" : "ELF") : "density", P->cfg.label, P->num_blocks, nonempty, P->num_batches, P->pieces, (double)P->work_total * 1.0e-9,
                 (double)(sizeof(float) * GTO_GEMM_BLOCK_VOXELS * P->max_ao * gto_gemm_channels(P)) / (1024.0 * 1024.0), P->t_count);
}

static void gto_gemm_execute(md_gpu_stream_t stream, gto_density_gemm_args_t* ap, size_t scratch_bytes, bool pregather_D, const gto_gemm_cfg_t* cfgp, uint64_t piece_work) {
    gto_gemm_pending_t p;
    if (!gto_gemm_count(&p, stream, ap, scratch_bytes, pregather_D, cfgp)) return;
    p.piece_work = piece_work;
    /* This is the one place the GEMM path blocks the calling thread */
    md_gpu_sync_wait(p.sync);
    p.waited_ms = md_tick_to_milliseconds(md_tick_now() - p.t_count0);
    gto_gemm_plan_t* P = gto_gemm_plan(&p);
    if (!P) return;
    const md_gpu_ordering_t prev_ordering = md_gpu_stream_set_ordering(stream, MD_GPU_ORDER_IMPLICIT);
    while (!gto_gemm_plan_issued(P)) {
        gto_gemm_issue_piece(P);
        md_gpu_stream_flush(stream);    /* a submission of its own */
    }
    md_gpu_stream_set_ordering(stream, prev_ordering);
    gto_gemm_plan_log(P);
    gto_gemm_plan_free(P);
}

/* ELF or LOL on the GEMM core: its counting pass issued into p (as the density's): 1; 0 when there is nothing to
   evaluate (an empty grid), -1 (logged) for invalid input or what could not be issued */
static int gto_loc_gemm_count(gto_gemm_pending_t* p, md_gpu_stream_t stream, const md_gto_gpu_localization_desc_t* desc) {
    md_memset(p, 0, sizeof(*p));
    if (!stream || !desc || !desc->basis || !desc->atom_xyz || !desc->grid || !desc->out_tex ||
        (desc->num_spins != 1 && desc->num_spins != 2)) {
        MD_LOG_ERROR("md_gto_gpu_localization: invalid arguments");
        return -1;
    }
    for (uint32_t s = 0; s < desc->num_spins; ++s) {
        if (!desc->dmat[s]) {
            MD_LOG_ERROR("md_gto_gpu_localization: spin %u's matrix (dmat) is missing", s);
            return -1;
        }
        if (desc->dmat[s]->num_ao != desc->basis->layout.num_cgtos) {
            MD_LOG_ERROR("md_gto_gpu_localization: the dmat spans %u AOs, the basis %u", desc->dmat[s]->num_ao, desc->basis->layout.num_cgtos);
            return -1;
        }
    }
    md_gpu_storage_tex_t out = md_gpu_texture_storage(desc->out_tex, 0);
    if (!out.handle) {
        MD_LOG_ERROR("md_gto_gpu_localization: out_tex needs MD_GPU_TEX_STORAGE usage");
        return -1;
    }
    if (!gto_density_gemm_kernels() || !gto_loc_core_aux_kernels()) {
        MD_LOG_ERROR("md_gto_gpu_localization: GEMM kernels not available (md_gto_gpu_initialize not called?)");
        return -1;
    }
    gto_gemm_cfg_t cfg;
    if (!gto_gemm_config_pass(&cfg, GTO_GEMM_PASS_LOC, 0, 0)) return -1;

    gto_density_gemm_args_t a;
    gto_gemm_args_init(&a, desc->grid, desc->sample_offset, desc->basis, desc->atom_xyz, MD_GTO_OP_SET, out);
    a.num_spins = desc->num_spins;
    a.lol       = desc->kind == MD_GTO_GPU_LOL ? 1u : 0u;
    a.rho_min   = (float)desc->rho_min;
    a.d_min     = desc->d_min > 0.0 ? (float)desc->d_min : 0.0f;

    gto_gemm_loc_t loc = {0};
    loc.on        = 1;
    loc.num_spins = desc->num_spins;
    loc.nt        = desc->dmat[0]->nt;
    loc.fmt       = desc->dmat[0]->map_format;
    for (uint32_t s = 0; s < desc->num_spins; ++s) {
        loc.D[s]   = desc->dmat[s]->tiles;
        loc.tao[s] = desc->dmat[s]->tao;
        loc.map[s] = desc->dmat[s]->map;
    }
    /* spin 0's matrix in the arguments for the count (which reads none) */
    a.D_matrix = loc.D[0]; a.dm_nt = loc.nt; a.dm_fmt = loc.fmt; a.dm_tao = loc.tao[0]; a.dm_map = loc.map[0];

    /* D_b gathered (d_mode 1): the core's B operand reads it */
    if (a.block_dim.x * a.block_dim.y * a.block_dim.z == 0) return 0;
    if (!gto_gemm_count(p, stream, &a, 0, true, &cfg)) return -1;
    p->loc = loc;
    p->piece_work = desc->piece_work;
    return 1;
}

/* The density with its gradient (out_grad): ELF's two passes over the one matrix given, the finish writing rho and
   grad rho by the op (lol 2). Its counting pass issued into p, as gto_loc_gemm_count's */
static int gto_density_grad_count(gto_gemm_pending_t* p, md_gpu_stream_t stream, const md_gto_gpu_density_desc_t* desc, md_gpu_storage_tex_t out) {
    md_memset(p, 0, sizeof(*p));
    const md_gpu_storage_tex_t grad = md_gpu_texture_storage(desc->out_grad, 0);
    if (!grad.handle) {
        MD_LOG_ERROR("md_gto_gpu_density_launch: out_grad needs MD_GPU_TEX_STORAGE usage");
        return -1;
    }
    if (!gto_density_gemm_kernels() || !gto_loc_core_aux_kernels()) {
        MD_LOG_ERROR("md_gto_gpu_density_launch: GEMM kernels not available (md_gto_gpu_initialize not called?)");
        return -1;
    }
    gto_gemm_cfg_t cfg;
    if (!gto_gemm_config_pass(&cfg, GTO_GEMM_PASS_LOC, 0, 0)) return -1;

    gto_density_gemm_args_t a;
    gto_gemm_args_init(&a, desc->grid, desc->sample_offset, desc->basis, desc->atom_xyz, desc->op, out);
    a.out_grad  = grad;
    a.num_spins = 1;
    a.lol       = 2;

    const md_gto_gpu_dmat_t dm = desc->dmat;
    gto_gemm_loc_t loc = {0};
    loc.on        = 1;
    loc.num_spins = 1;
    loc.nt        = dm->nt;
    loc.fmt       = dm->map_format;
    loc.D[0]      = dm->tiles;
    loc.tao[0]    = dm->tao;
    loc.map[0]    = dm->map;
    a.D_matrix = loc.D[0]; a.dm_nt = loc.nt; a.dm_fmt = loc.fmt; a.dm_tao = loc.tao[0]; a.dm_map = loc.map[0];

    if (a.block_dim.x * a.block_dim.y * a.block_dim.z == 0) return 0;
    if (!gto_gemm_count(p, stream, &a, desc->scratch_bytes, true, &cfg)) return -1;
    p->loc = loc;
    p->piece_work = desc->piece_work;
    return 1;
}

/* What a counting pass in p plans, issued: waits for the counts on the calling thread */
static bool gto_gemm_run_pending(md_gpu_stream_t stream, gto_gemm_pending_t* pp) {
    gto_gemm_pending_t p = *pp;
    md_gpu_sync_wait(p.sync);
    p.waited_ms = md_tick_to_milliseconds(md_tick_now() - p.t_count0);
    gto_gemm_plan_t* P = gto_gemm_plan(&p);
    if (!P) return false;
    const md_gpu_ordering_t prev_ordering = md_gpu_stream_set_ordering(stream, MD_GPU_ORDER_IMPLICIT);
    while (!gto_gemm_plan_issued(P)) {
        gto_gemm_issue_piece(P);
        md_gpu_stream_flush(stream);    /* a submission of its own */
    }
    md_gpu_stream_set_ordering(stream, prev_ordering);
    gto_gemm_plan_log(P);
    gto_gemm_plan_free(P);
    return true;
}

static bool gto_loc_launch_gemm(md_gpu_stream_t stream, const md_gto_gpu_localization_desc_t* desc) {
    gto_gemm_pending_t p;
    const int r = gto_loc_gemm_count(&p, stream, desc);
    if (r <= 0) return r == 0;
    return gto_gemm_run_pending(stream, &p);
}

static bool gto_density_gemm_setup(gto_density_gemm_args_t* a, gto_gemm_cfg_t* cfg, const md_gto_gpu_density_desc_t* desc, md_gpu_storage_tex_t out) {
    if (!gto_gemm_config(cfg, desc)) {
        MD_LOG_ERROR("md_gto_gpu_density_launch: GEMM kernels not available (md_gto_gpu_initialize not called?)");
        return false;
    }
    gto_gemm_args_init(a, desc->grid, desc->sample_offset, desc->basis, desc->atom_xyz, desc->op, out);
    a->D_matrix = desc->dmat->tiles;
    a->dm_nt    = desc->dmat->nt;
    a->dm_fmt   = desc->dmat->map_format;
    a->dm_tao   = desc->dmat->tao;
    a->dm_map   = desc->dmat->map;
    return true;
}

static void gto_density_launch_gemm(md_gpu_stream_t stream, const md_gto_gpu_density_desc_t* desc, md_gpu_storage_tex_t out) {
    gto_gemm_cfg_t cfg;
    gto_density_gemm_args_t a;
    if (!gto_density_gemm_setup(&a, &cfg, desc, out)) return;
    /* D_b is gathered once per block before the GEMM pass (d_mode 1), so the GEMM
       streams it with coalesced loads instead of gathering from the tiles. */
    gto_gemm_execute(stream, &a, desc->scratch_bytes, true, &cfg, desc->piece_work);
}

/* The storage the evaluation writes, or false (logged) */
static bool gto_density_check(md_gpu_storage_tex_t* out, md_gpu_stream_t stream, const md_gto_gpu_density_desc_t* desc) {
    if (!stream || !desc || !desc->basis || !desc->atom_xyz || !desc->dmat || !desc->out_tex || !desc->grid) {
        MD_LOG_ERROR("md_gto_gpu_density_launch: invalid input");
        return false;
    }
    if (desc->dmat->num_ao != desc->basis->layout.num_cgtos) {
        MD_LOG_ERROR("md_gto_gpu_density_launch: the dmat spans %u AOs, the basis %u", desc->dmat->num_ao, desc->basis->layout.num_cgtos);
        return false;
    }
    *out = md_gpu_texture_storage(desc->out_tex, 0);
    if (!out->handle) {
        MD_LOG_ERROR("md_gto_gpu_density_launch: out_tex needs MD_GPU_TEX_STORAGE usage");
        return false;
    }
    if (desc->algorithm != MD_GTO_GPU_DENSITY_ALGO_DEFAULT && desc->algorithm != MD_GTO_GPU_DENSITY_ALGO_GEMM) {
        MD_LOG_ERROR("md_gto_gpu_density_launch: unknown algorithm %d", (int)desc->algorithm);
        return false;
    }
    return true;
}

void md_gto_gpu_density_launch(md_gpu_stream_t stream, const md_gto_gpu_density_desc_t* desc) {
    md_gpu_storage_tex_t out;
    if (!gto_density_check(&out, stream, desc)) return;
    if (desc->out_grad) {
        gto_gemm_pending_t p;
        if (gto_density_grad_count(&p, stream, desc, out) > 0) gto_gemm_run_pending(stream, &p);
        return;
    }
    gto_density_launch_gemm(stream, desc, out);
}

/* A job's pieces in flight: enough that the GPU does not run dry between polls, which no fixed count does across
   devices and frame rates. As md_gto_int's jobs: 8 to begin with, doubled whenever a poll finds every piece
   passed with more to issue (the GPU had nothing to do). */
#define GTO_GEMM_JOB_IN_FLIGHT_0   8u
#define GTO_GEMM_JOB_IN_FLIGHT_MAX 48u
#define GTO_GEMM_JOB_MARKS         64u
MD_STATIC_ASSERT(GTO_GEMM_JOB_MARKS >= GTO_GEMM_JOB_IN_FLIGHT_MAX, "a mark per piece in flight");

struct md_gto_gpu_job_t {
    md_gpu_stream_t    stream;
    gto_gemm_pending_t p;
    bool               counting;   /* the counting pass not yet planned */
    gto_gemm_plan_t*   plan;       /* the pieces, while some are not issued */
    bool               issued;     /* all of it on the stream */
    uint32_t           in_flight;
    md_gpu_sync_t      marks[GTO_GEMM_JOB_MARKS];
    uint64_t           mark_work[GTO_GEMM_JOB_MARKS];   /* the work issued up to the mark */
    uint32_t           mark_head, mark_tail;
    uint64_t           work_total, work_done;
};

/* The work issued so far is done once this submission has passed */
static void gto_gemm_job_mark(md_gto_gpu_job_t* j, uint64_t work_issued) {
    const md_gpu_sync_t sync = md_gpu_stream_record(j->stream);
    uint32_t i;
    if (j->mark_tail - j->mark_head < GTO_GEMM_JOB_MARKS) {
        i = j->mark_tail++ % GTO_GEMM_JOB_MARKS;
    } else {
        i = (j->mark_tail - 1) % GTO_GEMM_JOB_MARKS;   /* a later mark covers the newest one's work too */
    }
    j->marks[i] = sync;
    j->mark_work[i] = work_issued;
}

static void gto_gemm_job_take_marks(md_gto_gpu_job_t* j) {
    while (j->mark_head != j->mark_tail) {
        const uint32_t i = j->mark_head % GTO_GEMM_JOB_MARKS;
        if (!md_gpu_sync_is_complete(j->marks[i])) break;
        if (j->mark_work[i] > j->work_done) j->work_done = j->mark_work[i];
        j->mark_head++;
    }
}

md_gto_gpu_job_t* md_gto_gpu_density_job_begin(md_gpu_stream_t stream, const md_gto_gpu_density_desc_t* desc) {
    md_gpu_storage_tex_t out;
    if (!gto_density_check(&out, stream, desc)) return NULL;
    md_gto_gpu_job_t* job = (md_gto_gpu_job_t*)calloc(1, sizeof(md_gto_gpu_job_t));
    if (!job) return NULL;
    job->stream = stream;
    job->in_flight = GTO_GEMM_JOB_IN_FLIGHT_0;
    if (desc->out_grad) {
        // nothing to evaluate, or what could not be issued (logged): done, as the launch would be
        job->counting = gto_density_grad_count(&job->p, stream, desc, out) > 0;
        job->issued = !job->counting;
        return job;
    }
    gto_gemm_cfg_t cfg;
    gto_density_gemm_args_t a;
    // nothing to evaluate, or what could not be issued (logged): done, as the launch would be
    job->counting = gto_density_gemm_setup(&a, &cfg, desc, out) &&
                    gto_gemm_count(&job->p, stream, &a, desc->scratch_bytes, true, &cfg);
    job->p.piece_work = desc->piece_work;
    job->issued = !job->counting;
    return job;
}

md_gto_gpu_job_t* md_gto_gpu_localization_job_begin(md_gpu_stream_t stream, const md_gto_gpu_localization_desc_t* desc) {
    if (!gto_loc_algo_ok(desc)) return NULL;
    md_gto_gpu_job_t* job = (md_gto_gpu_job_t*)calloc(1, sizeof(md_gto_gpu_job_t));
    if (!job) return NULL;
    job->stream = stream;
    job->in_flight = GTO_GEMM_JOB_IN_FLIGHT_0;
    const int r = gto_loc_gemm_count(&job->p, stream, desc);
    if (r < 0) {
        free(job);
        return NULL;
    }
    job->counting = r > 0;
    job->issued = !job->counting;
    return job;
}

bool md_gto_gpu_job_poll(md_gto_gpu_job_t* job, bool wait) {
    if (!job) return true;
    gto_gemm_job_take_marks(job);
    if (job->issued) return true;
    if (job->counting) {
        double waited = 0.0;
        if (!md_gpu_sync_is_complete(job->p.sync)) {
            if (!wait) return false;
            const md_tick_t t0 = md_tick_now();
            md_gpu_sync_wait(job->p.sync);
            waited = md_tick_to_milliseconds(md_tick_now() - t0);
        }
        job->counting = false;
        job->p.waited_ms = waited;
        job->plan = gto_gemm_plan(&job->p);
        if (!job->plan) {
            job->issued = true;     // logged: nothing is written
            return true;
        }
        job->work_total = job->plan->work_total;
    } else if (!wait && job->plan->pieces > 0 && job->mark_head == job->mark_tail && job->in_flight < GTO_GEMM_JOB_IN_FLIGHT_MAX) {
        // every piece issued has passed and there is more: the GPU ran dry between the polls
        job->in_flight = MD_MIN(job->in_flight * 2, GTO_GEMM_JOB_IN_FLIGHT_MAX);
    }
    const md_gpu_ordering_t prev_ordering = md_gpu_stream_set_ordering(job->stream, MD_GPU_ORDER_IMPLICIT);
    while (!gto_gemm_plan_issued(job->plan) && (wait || job->mark_tail - job->mark_head < job->in_flight)) {
        gto_gemm_issue_piece(job->plan);
        gto_gemm_job_mark(job, job->plan->work_issued);     // a submission of its own
    }
    md_gpu_stream_set_ordering(job->stream, prev_ordering);
    if (gto_gemm_plan_issued(job->plan)) {
        // stream-ordered: freed after the pieces
        gto_gemm_plan_log(job->plan);
        gto_gemm_plan_free(job->plan);
        job->plan = NULL;
        job->issued = true;
    }
    return job->issued;
}

float md_gto_gpu_job_progress(md_gto_gpu_job_t* job) {
    if (!job) return 1.0f;
    gto_gemm_job_take_marks(job);
    if (job->work_total == 0) return job->issued ? 1.0f : 0.0f;
    const double f = (double)job->work_done / (double)job->work_total;
    return (float)MD_CLAMP(f, 0.0, 1.0);
}

void md_gto_gpu_job_end(md_gto_gpu_job_t* job) {
    if (!job) return;
    if (job->counting) gto_gemm_drop(&job->p);
    // the pieces in flight complete, nothing more is issued: out_tex is left part written
    gto_gemm_plan_free(job->plan);
    free(job);
}

// ---------------------------------------------------------------------------
// One orbital on a grid (md_gto_gpu_orbital_launch)
// ---------------------------------------------------------------------------

/* Mirrors RootArgs in eval_gto_orbital.slang. */
typedef struct {
    md_gpu_float4x4 index_to_world;
    md_gpu_float4   step;
    md_gpu_uint4    grid_dim;
    md_gpu_uint4    first_block;
    uint32_t        num_shells;
    uint32_t        magnitude;
    uint32_t        _pad0;
    uint32_t        _pad1;
    md_gpu_addr_t   shell_ball;
    md_gpu_addr_t   shell_centre;
    md_gpu_addr_t   shell_info;
    md_gpu_addr_t   chunk_box;
    md_gpu_addr_t   shell_prim;
    md_gpu_addr_t   coeffs;
    md_gpu_storage_tex_t out_tex;
    md_gpu_storage_tex_t out_normals;
} gto_orbital_args_t;

#define GTO_ORBITAL_CHUNK       128u                    // CHUNK_SHELLS in eval_gto_orbital.slang
#define GTO_ORBITAL_PIECE_WORK  ((uint64_t)1 << 34)     // as the density's (GTO_GEMM_PIECE_WORK)

// The shells an orbital is evaluated from, one upload: num_shells balls, centres and infos, 2 boxes per chunk and the
// coefficients, as the kernel's arguments have them, each at its offset in data
typedef struct gto_orbital_table_t {
    uint32_t num_shells;
    uint8_t* data;          // the temp scope's
    size_t   size;
    size_t   off_ball, off_centre, off_info, off_box, off_coeff;
} gto_orbital_table_t;

// A shell is in the table when some of its coefficients are not zero and it reaches the cutoff somewhere: with max|C|
// its largest one, |C| |phi| is below the cutoff outside of r^2 = r_shell^2 + ln(max|C|) / alpha_min, r_shell its
// radius for |phi| (most coefficients are far below 1). The atoms go along a curve through space and a shell with its
// atom, so consecutive shells are together. world_to_model: the grid's axes from its origin.
static void gto_orbital_table(gto_orbital_table_t* t, const md_gto_gpu_orbital_desc_t* desc, const md_gpu_float4x4* world_to_model, md_temp_scope_t temp) {
    const md_gto_basis_layout_t* L = &desc->basis->layout;
    const gto_host_shell_t* shells = desc->basis->shells;
    const uint32_t num_shells = L->num_shells, num_atoms = L->num_atoms;
    const size_t stride = desc->atom_xyz_stride ? desc->atom_xyz_stride : 3 * sizeof(float);

    float*    r2       = md_temp_alloc_array(temp, float, num_shells);             // of the shells taken, else 0
    uint32_t* of_atom  = md_temp_alloc_zero_array(temp, uint32_t, num_atoms + 1);   // shells taken, then where they go
    uint32_t* order    = md_temp_alloc_array(temp, uint32_t, num_atoms);
    uint32_t n = 0, num_coeff = 0;
    for (uint32_t s = 0, ao = 0; s < num_shells; ++s) {
        const uint32_t nc = md_gto_num_cart_ao(shells[s].l);
        double cmax = 0.0;
        for (uint32_t c = 0; c < nc; ++c) cmax = MD_MAX(cmax, fabs(desc->coeff[ao + c]));
        ao += nc;
        const double r = shells[s].r;
        const double q = r > 0.0 && cmax > 0.0 ? r * r + log(cmax) / (double)shells[s].alpha_min : 0.0;
        r2[s] = q > 0.0 ? (float)MD_MIN(q, 1.0e30) : 0.0f;    // no cutoff (0): a radius of infinity
        if (r2[s] > 0.0f) {
            n += 1;
            num_coeff += nc;
            of_atom[shells[s].atom] += 1;
        }
    }

    const uint32_t num_chunks = MD_DIV_UP(n, GTO_ORBITAL_CHUNK);
    t->num_shells = n;
    t->off_ball   = 0;
    t->off_centre = t->off_ball   + sizeof(float) * 4 * n;
    t->off_info   = t->off_centre + sizeof(float) * 4 * n;
    t->off_box    = t->off_info   + sizeof(uint32_t) * 4 * n;
    t->off_coeff  = t->off_box    + sizeof(float) * 8 * num_chunks;
    t->size       = MD_ALIGN_TO(t->off_coeff + sizeof(float) * num_coeff, 16);
    t->data       = t->size ? (uint8_t*)md_temp_alloc(temp, t->size) : NULL;
    if (!t->data) return;
    float*    ball  = (float*)(t->data + t->off_ball);
    float*    ctr   = (float*)(t->data + t->off_centre);
    uint32_t* info  = (uint32_t*)(t->data + t->off_info);
    float*    box   = (float*)(t->data + t->off_box);
    float*    coeff = (float*)(t->data + t->off_coeff);

    md_sort_spatial(order, desc->atom_xyz, stride, num_atoms);
    for (uint32_t k = 0, at = 0; k < num_atoms; ++k) {
        const uint32_t count = of_atom[order[k]];
        of_atom[order[k]] = at;
        at += count;
    }
    for (uint32_t c = 0; c < num_chunks; ++c) {
        for (int k = 0; k < 4; ++k) { box[8 * c + k] = FLT_MAX; box[8 * c + 4 + k] = -FLT_MAX; }
    }
    double norm[MD_GTO_MAX_ANGULAR_MOMENTUM + 1][15];
    for (int l = 0; l <= MD_GTO_MAX_ANGULAR_MOMENTUM; ++l) {
        for (uint32_t c = 0; c < md_gto_num_cart_ao((uint32_t)l); ++c) norm[l][c] = gto_cart_norm(l, (int)c);
    }
    uint32_t at_coeff = 0;
    for (uint32_t s = 0, ao = 0; s < num_shells; ++s) {
        const gto_host_shell_t* sh = &shells[s];
        const uint32_t nc = md_gto_num_cart_ao(sh->l);
        if (r2[s] > 0.0f) {
            const uint32_t i = of_atom[sh->atom]++;
            const float* p = (const float*)((const uint8_t*)desc->atom_xyz + stride * sh->atom);
            const float  r = sqrtf(r2[s]);
            float* lo = box + 8 * (i / GTO_ORBITAL_CHUNK);
            float* hi = lo + 4;
            for (int k = 0; k < 3; ++k) {
                const float x = world_to_model->m[k] * p[0] + world_to_model->m[4 + k] * p[1] + world_to_model->m[8 + k] * p[2] + world_to_model->m[12 + k];
                ball[4 * i + k] = x;
                ctr[4 * i + k]  = p[k];
                lo[k] = MD_MIN(lo[k], x - r);
                hi[k] = MD_MAX(hi[k], x + r);
            }
            ball[4 * i + 3] = r2[s];
            ctr[4 * i + 3]  = 0.0f;
            info[4 * i + 0] = sh->prim;
            info[4 * i + 1] = sh->num_prims;
            info[4 * i + 2] = sh->l;
            info[4 * i + 3] = at_coeff;
            for (uint32_t c = 0; c < nc; ++c) coeff[at_coeff++] = (float)(desc->coeff[ao + c] * norm[sh->l][c]);
        }
        ao += nc;
    }
}

// The arithmetic of each layer of blocks (z), roughly: what the pieces are made of. A shell's is that of its voxels in
// its ball, a block's its own and its passes over the chunks.
static void gto_orbital_layer_work(uint64_t* work, const uint32_t dim[3], const gto_orbital_table_t* t, const md_grid_t* grid, const uint32_t block[3]) {
    const float*    ball = (const float*)(t->data + t->off_ball);
    const uint32_t* info = (const uint32_t*)(t->data + t->off_info);
    const uint64_t  voxels = (uint64_t)block[0] * block[1] * block[2];
    for (uint32_t z = 0; z < dim[2]; ++z) work[z] = (uint64_t)dim[0] * dim[1] * voxels * (16 + MD_DIV_UP(t->num_shells, GTO_ORBITAL_CHUNK));
    for (uint32_t i = 0; i < t->num_shells; ++i) {
        const float r = sqrtf(ball[4 * i + 3]);
        uint32_t lo[3], num[3];
        for (int k = 0; k < 3; ++k) {
            const float edge = grid->spacing.elem[k] * (float)block[k];
            const float a = MD_CLAMP(floorf((ball[4 * i + k] - r) / edge), 0.0f, (float)dim[k]);
            const float b = MD_CLAMP(ceilf((ball[4 * i + k] + r) / edge), 0.0f, (float)dim[k]);
            lo[k]  = (uint32_t)a;
            num[k] = b > a ? (uint32_t)(b - a) : 0;
        }
        const uint64_t w = (uint64_t)num[0] * num[1] * voxels * (16 + 6 * info[4 * i + 1] + 3 * md_gto_num_cart_ao(info[4 * i + 2]));
        for (uint32_t z = lo[2]; z < lo[2] + num[2]; ++z) work[z] += w;
    }
}

static bool gto_orbital_launch_old(md_gpu_stream_t stream, const md_gto_gpu_orbital_desc_t* desc, md_gpu_storage_tex_t out);

bool md_gto_gpu_orbital_launch(md_gpu_stream_t stream, const md_gto_gpu_orbital_desc_t* desc) {
    if (!stream || !desc || !desc->basis || !desc->atom_xyz || !desc->coeff || !desc->out_tex || !desc->grid) {
        MD_LOG_ERROR("md_gto_gpu_orbital_launch: invalid input");
        return false;
    }
    if (!gto_gpu_device) {
        MD_LOG_ERROR("md_gto_gpu_orbital_launch: md_gto_gpu_initialize not called");
        return false;
    }
    const md_gpu_storage_tex_t out     = md_gpu_texture_storage(desc->out_tex, 0);
    const md_gpu_storage_tex_t normals = desc->out_normals ? md_gpu_texture_storage(desc->out_normals, 0) : (md_gpu_storage_tex_t){0};
    if (!out.handle || (desc->out_normals && !normals.handle)) {
        MD_LOG_ERROR("md_gto_gpu_orbital_launch: out_tex and out_normals need MD_GPU_TEX_STORAGE usage");
        return false;
    }
    const char* env = md_os_env_get("MD_GTO_ORBITAL");
    if (env && strcmp(env, "old") == 0) return gto_orbital_launch_old(stream, desc, out);

    // One layer: blocks of its shape; its normals (which nothing asks for) by the 8x8x8 kernel
    const int sh = desc->out_normals ? GTO_SHAPE_3D : gto_shape_of_dim((uint32_t)desc->grid->dim[2]);
    md_gpu_kernel_t* slot = desc->out_normals ? &gto_k_orbital_normals : &gto_k_orbital[sh];
    if (!*slot) ensure_kernel(gto_gpu_device, slot, desc->out_normals ? md_shader_eval_gto_orbital_v2_normals_main_kernel()
                                                  : sh == GTO_SHAPE_2D ? md_shader_eval_gto_orbital_v4_2d_main_kernel()
                                                                       : md_shader_eval_gto_orbital_v4_main_kernel());
    if (!*slot) return false;

    gto_orbital_args_t a = {0};
    md_gpu_float4x4 world_to_model;
    gto_fill_common_args(&world_to_model, &a.index_to_world, &a.step, &a.grid_dim, desc->grid, desc->sample_offset);

    md_temp_scope_t temp  = md_temp_begin();
    md_gpu_temp_t   scope = md_gpu_temp_begin(stream);
    bool ok = true;
    gto_orbital_table_t table = {0};
    gto_orbital_table(&table, desc, &world_to_model, temp);
    if (table.num_shells) {
        const md_gpu_addr_t at = table.data ? md_gpu_temp_upload(scope, table.data, table.size) : 0;
        if (!at) {
            MD_LOG_ERROR("md_gto_gpu_orbital_launch: out of memory for %u shells", table.num_shells);
            ok = false;
        }
        a.shell_ball   = at + table.off_ball;
        a.shell_centre = at + table.off_centre;
        a.shell_info   = at + table.off_info;
        a.chunk_box    = at + table.off_box;
        a.coeffs       = at + table.off_coeff;
    }
    if (ok) {
        a.num_shells  = table.num_shells;
        a.magnitude   = desc->magnitude ? 1 : 0;
        a.shell_prim  = desc->basis->buffer + desc->basis->layout.off_shell_prim;
        a.out_tex     = out;
        a.out_normals = normals;

        const uint32_t* block = gto_block_shape[sh];
        const uint32_t dim[3] = { MD_DIV_UP(a.grid_dim.x, block[0]), MD_DIV_UP(a.grid_dim.y, block[1]), MD_DIV_UP(a.grid_dim.z, block[2]) };
        uint64_t* work = md_temp_alloc_array(temp, uint64_t, MD_MAX(1, dim[2]));
        gto_orbital_layer_work(work, dim, &table, desc->grid, block);
        const uint64_t piece = desc->piece_work ? desc->piece_work : GTO_ORBITAL_PIECE_WORK;
        for (uint32_t z0 = 0; z0 < dim[2];) {
            uint32_t z1 = z0;
            for (uint64_t w = 0; z1 < dim[2] && (z1 == z0 || w + work[z1] <= piece); ++z1) w += work[z1];
            a.first_block.z = z0;
            md_gpu_launch(stream, *slot, md_gpu_grid(dim[0], dim[1], z1 - z0), &a, sizeof(a));
            if (z1 - z0 < dim[2]) md_gpu_stream_flush(stream);      // a submission of its own
            z0 = z1;
        }
    }
    md_gpu_temp_end(scope);
    md_temp_end(temp);
    return ok;
}

/* MD_GTO_ORBITAL=old: the evaluation before eval_gto_orbital.slang, to measure against. Its gradient is written in float
   (16 bytes a voxel) and packed by a pass of its own. Mirrors RootArgs in eval_gto_mo_shell.slang. */
typedef struct {
    md_gpu_float4x4 world_to_model;
    md_gpu_float4x4 index_to_world;
    md_gpu_float4   step;
    md_gpu_uint4    grid_dim;
    uint32_t        num_shells;
    uint32_t        num_aos;
    uint32_t        num_mos;
    uint32_t        mode;
    uint32_t        operation;
    uint32_t        has_weights;
    uint32_t        coeff_screening;
    uint32_t        _pad0;
    md_gpu_addr_t   shell_atom_idx;
    md_gpu_addr_t   shell_r;
    md_gpu_addr_t   shell_info;
    md_gpu_addr_t   shell_prim;
    md_gpu_addr_t   atom_xyz;
    md_gpu_addr_t   coeffs;
    md_gpu_addr_t   weights;
    md_gpu_storage_tex_t out_tex;
    md_gpu_storage_tex_t out_grad;  // the _grad kernels: the gradient
} gto_mo_shell_args_t;

static bool gto_orbital_launch_old(md_gpu_stream_t stream, const md_gto_gpu_orbital_desc_t* desc, md_gpu_storage_tex_t out) {
    const md_gto_basis_layout_t* L = &desc->basis->layout;
    const md_gpu_addr_t base = desc->basis->buffer;
    const int sh = desc->out_normals ? GTO_SHAPE_3D : gto_shape_of_dim((uint32_t)desc->grid->dim[2]);
    md_gpu_kernel_t* slot = desc->out_normals ? &gto_k_orbital_old_grad : &gto_k_orbital_old[sh];
    if (!*slot) ensure_kernel(gto_gpu_device, slot, desc->out_normals ? md_shader_eval_gto_mo_shell_v2_m1_grad_main_kernel()
                                                  : sh == GTO_SHAPE_2D ? md_shader_eval_gto_mo_shell_v4_m1_2d_main_kernel()
                                                                       : md_shader_eval_gto_mo_shell_v4_m1_main_kernel());
    if (!*slot) return false;

    md_gpu_texture_t grad = NULL;
    if (desc->out_normals) {
        grad = md_gpu_texture_create(stream, &(md_gpu_texture_desc_t){
            .type = MD_GPU_TEX_3D, .format = MD_GPU_FORMAT_RGBA32_FLOAT, .usage = MD_GPU_TEX_STORAGE,
            .width = (uint32_t)desc->grid->dim[0], .height = (uint32_t)desc->grid->dim[1], .depth_or_layers = (uint32_t)desc->grid->dim[2],
            .label = "Orbital gradient (old)",
        });
        if (!grad) return false;
    }
    md_temp_scope_t temp  = md_temp_begin();
    md_gpu_temp_t   scope = md_gpu_temp_begin(stream);
    float* xyzw = md_temp_alloc_array(temp, float, 4 * (size_t)L->num_atoms);
    float* c    = md_temp_alloc_array(temp, float, L->num_cgtos);
    md_gto_gpu_atom_pack(xyzw, desc->atom_xyz, desc->atom_xyz_stride, L->num_atoms);
    for (uint32_t i = 0; i < L->num_cgtos; ++i) c[i] = (float)desc->coeff[i];

    gto_mo_shell_args_t a = {0};
    gto_fill_common_args(&a.world_to_model, &a.index_to_world, &a.step, &a.grid_dim, desc->grid, desc->sample_offset);
    a.num_shells      = L->num_shells;
    a.num_aos         = L->num_cgtos;
    a.num_mos         = 1;
    a.operation       = MD_GTO_OP_SET | (desc->magnitude ? MD_GTO_OP_ABS : 0);
    a.coeff_screening = 1;
    a.shell_atom_idx  = base + L->off_shell_atom_idx;
    a.shell_r         = base + L->off_shell_r;
    a.shell_info      = base + L->off_shell_info;
    a.shell_prim      = base + L->off_shell_prim;
    a.atom_xyz        = md_gpu_temp_upload(scope, xyzw, sizeof(float) * 4 * L->num_atoms);
    a.coeffs          = md_gpu_temp_upload(scope, c, sizeof(float) * L->num_cgtos);
    a.out_tex         = out;
    if (grad) a.out_grad = md_gpu_texture_storage(grad, 0);
    const bool ok = a.atom_xyz && a.coeffs;
    if (ok) {
        const uint32_t* blk = gto_block_shape[sh];
        md_gpu_launch(stream, *slot, md_gpu_grid(MD_DIV_UP(a.grid_dim.x, blk[0]), MD_DIV_UP(a.grid_dim.y, blk[1]), MD_DIV_UP(a.grid_dim.z, blk[2])), &a, sizeof(a));
        if (grad) md_gto_gpu_gradient_pack(stream, grad, desc->out_normals, desc->grid);
    }
    md_gpu_temp_end(scope);
    md_temp_end(temp);
    if (grad) md_gpu_texture_destroy(grad);
    return ok;
}

/* Mirrors RootArgs in gto_gradient_pack.slang */
typedef struct {
    md_gpu_uint4         grid_dim;
    md_gpu_storage_tex_t src;
    md_gpu_storage_tex_t dst;
} gto_gradient_pack_args_t;

void md_gto_gpu_gradient_pack(md_gpu_stream_t stream, md_gpu_texture_t src_grad, md_gpu_texture_t dst, const md_grid_t* grid) {
    if (!stream || !src_grad || !dst || !grid) {
        MD_LOG_ERROR("md_gto_gpu_gradient_pack: invalid input");
        return;
    }
    gto_gradient_pack_args_t a = {0};
    a.src = md_gpu_texture_storage(src_grad, 0);
    a.dst = md_gpu_texture_storage(dst, 0);
    if (!a.src.handle || !a.dst.handle) {
        MD_LOG_ERROR("md_gto_gpu_gradient_pack: both textures need MD_GPU_TEX_STORAGE usage");
        return;
    }
    if (!gto_gpu_device) return;
    ensure_kernel(gto_gpu_device, &gto_k_gradient_pack, md_shader_gto_gradient_pack_main_kernel());
    if (!gto_k_gradient_pack) {
        MD_LOG_ERROR("md_gto_gpu_gradient_pack: kernel not available (md_gto_gpu_initialize not called?)");
        return;
    }
    a.grid_dim = (md_gpu_uint4){(uint32_t)grid->dim[0], (uint32_t)grid->dim[1], (uint32_t)grid->dim[2], 0};
    md_gpu_launch(stream, gto_k_gradient_pack, md_gpu_grid(MD_DIV_UP(a.grid_dim.x, 8), MD_DIV_UP(a.grid_dim.y, 8), MD_DIV_UP(a.grid_dim.z, 4)), &a, sizeof(a));
}

#endif // MD_ENABLE_GPU

static inline double fast_pow(double base, int exp){
    double val = 1.0;
    switch(exp) {
    case 4: val *= base; MD_FALLTHROUGH;
    case 3: val *= base; MD_FALLTHROUGH;
    case 2: val *= base; MD_FALLTHROUGH;
    case 1: val *= base; MD_FALLTHROUGH;
    case 0: break;
    }
    return val;
}


static inline double eval_G(double d, double C, int l, double neg_alpha) {
    return C * fast_pow(d, l) * exp(neg_alpha * d * d);
}

static inline void eval_G_and_G_prime(double* out_G, double* out_G_prime, double d, double C, int l, double neg_alpha) {
    double exp_term = exp(neg_alpha * d * d);
    *out_G		 = C * fast_pow(d, l) * exp_term;
    *out_G_prime = C * fast_pow(d, l-1) * (l + 2 * neg_alpha * d * d) * exp_term;
}

#define PRINT_RESULT 0

static double compute_distance_cutoff(double cutoff_value, int i, int j, int k, int l, double coeff, double alpha) {
    double d = 0.0;

    const double neg_alpha = -alpha;

    // Bake into single constant C
    const double C = fabs(coeff * sqrt((fast_pow(i,i) * fast_pow(j,j) * fast_pow(k,k)) / fast_pow(l,l)));

    // Compute maxima
    const double d_maxima = sqrt(l / (2.0 * fabs(neg_alpha)));

    // Check the contribution at the maxima
    const double y_max = eval_G(d_maxima, C, l, neg_alpha);
    if (y_max < cutoff_value) {
        d = 0.0;
        goto done;
    }

    // If we have an S-type orbital (l == 0) the expression collapses into an expression we can invert and evaluate
    if (l == 0) {
        double y = cutoff_value;
        double a = fabs(coeff) / y;
        double la = log(a);
        d = sqrt(fabs(la) / fabs(neg_alpha));
        goto done;
    }

    // If we end up here we need to perform a numerical search for a d value where the value G(d) < cutoff_value
    // We do not want to overestimate d which will result in a too large radius of influence for the PGTO.
    // And will directly negatively impact performance when evaluating on the grid.
    // Therefore we want to find d where G(d) < cutoff_value but within a tolerance of cutoff_value

    // Search parameters
    const double d_min = d_maxima + 0.001;
    const double d_max = d_maxima + 100.0;
    const double y_tol = cutoff_value * 0.001;
    const double d_tol = 1.0e-9;

    // Initial guess
    // This is the analytical solution for d^2/dx^2 G(d) = 0
    // Which should give us a value which corresponds to the point where we have the maximum negative slope
    d = 0.5 * sqrt(sqrt(neg_alpha*neg_alpha * (8*l + 1)) / (neg_alpha*neg_alpha) + (2*l + 1) / fabs(neg_alpha));

    // Newton-Rhapson iterative search
    for (int iter = 0; iter < 100; ++iter) {
        double y, yp;
        eval_G_and_G_prime(&y, &yp, d, C, l, neg_alpha);

        // Shift function so it intersects the x axis at the point we seek (with a bias towards values less than cutoff value)
        y = y - cutoff_value + y_tol;

        //printf ("d: %.10f, y: %.10f, yp: %.10f\n", d, y, yp);

        if (y < 0 && fabs(y) < y_tol) {
            //printf ("y tolerance met after %i iterations\n", iter);
            break;
        }

        if (fabs(yp) < DBL_EPSILON) {
            //printf ("Denominator is too small!\n");
            break;
        }

        double dn = d - y / yp;
        dn = MD_CLAMP(dn, d_min, d_max);

        if (fabs(dn - d) < d_tol) {
            //printf ("d tolerance met after %i iterations\n", iter);
            break;
        }

        d = dn;
    }

done:
#if PRINT_RESULT
    if (d > 0.0) {
        printf("Cutoff dist and value: %15.5f, %15.12f\n", d, eval_G(d, C, l, neg_alpha));
    }
#endif
    return d;
}

double md_gto_compute_radius_of_influence(int i, int j, int k, double coeff, double alpha, double cutoff) {
    int l = i + j + k;
    return compute_distance_cutoff(cutoff, i, j, k, l, coeff, alpha);
}

// ---------------------------------------------------------------------------
// Basis from the attribute table
// ---------------------------------------------------------------------------

// Finds one of our own columns and hands back its storage. Every check is explicit because the
// table is open - anyone may publish under any path - so a basis/ path with the wrong type or rank
// is a mistake to refuse rather than to reinterpret.
static const void* gto_attr_column(size_t* out_count, const md_attributes_t* attributes, md_str_t path, md_attribute_type_t type) {
    const md_attribute_t* attr = md_attributes_find(attributes, path);
    const void* data = md_attribute_view(attr, type, 1, 1);
    if (attr && !data) {
        MD_LOG_ERROR("Attribute '" MD_STR_FMT "' is not the plain column a basis expects", MD_STR_ARG(path));
    }
    if (data && out_count) *out_count = attr->format.shape[0];
    return data;
}

bool md_gto_basis_extract_attributes(md_gto_basis_t* out, const md_attributes_t* attributes, md_allocator_i* alloc) {
    MD_ASSERT(out);
    MD_ASSERT(alloc);

    if (!attributes) {
        return false;
    }

    md_memset(out, 0, sizeof(*out));

    size_t num_atom_idx = 0, num_offset = 0, num_count = 0, num_angl = 0;
    const uint32_t* atom_idx = (const uint32_t*)gto_attr_column(&num_atom_idx, attributes, MD_STR_LIT("basis/shell/atom_index"),        MD_ATTRIBUTE_TYPE_U32);
    const uint32_t* offset   = (const uint32_t*)gto_attr_column(&num_offset,   attributes, MD_STR_LIT("basis/shell/primitive_offset"),  MD_ATTRIBUTE_TYPE_U32);
    const uint32_t* count    = (const uint32_t*)gto_attr_column(&num_count,    attributes, MD_STR_LIT("basis/shell/primitive_count"),   MD_ATTRIBUTE_TYPE_U32);
    const uint32_t* angl     = (const uint32_t*)gto_attr_column(&num_angl,     attributes, MD_STR_LIT("basis/shell/angular_momentum"),  MD_ATTRIBUTE_TYPE_U32);

    size_t num_alpha = 0, num_coeff = 0;
    const float* alpha = (const float*)gto_attr_column(&num_alpha, attributes, MD_STR_LIT("basis/primitive/exponent"),    MD_ATTRIBUTE_TYPE_F32);
    const float* coeff = (const float*)gto_attr_column(&num_coeff, attributes, MD_STR_LIT("basis/primitive/coefficient"), MD_ATTRIBUTE_TYPE_F32);

    if (!atom_idx || !offset || !count || !angl || !alpha || !coeff) {
        return false;
    }

    // These four are COLUMNS of one table, so they must be equal length - that is a property of
    // this particular group and not a general rule about siblings. Anything else is a table written
    // in pieces by more than one producer, and guessing which piece is current is not something to
    // attempt.
    const size_t num_shells = num_atom_idx;
    if (num_offset != num_shells || num_count != num_shells || num_angl != num_shells) {
        MD_LOG_ERROR("basis/shell columns disagree on length");
        return false;
    }
    const size_t num_primitives = num_alpha;
    if (num_coeff != num_primitives) {
        MD_LOG_ERROR("basis/primitive columns disagree on length");
        return false;
    }
    if (num_shells == 0 || num_primitives == 0) {
        return false;
    }

    // The shell list is stored as four columns rather than as a record, so that every value in the
    // table is a self describing quantity and a new field is additive. The cost is this one
    // interleave, paid once when a consumer builds a basis and not per evaluation.
    md_array_resize(out->shells, num_shells, alloc);
    for (size_t i = 0; i < num_shells; ++i) {
        if ((size_t)offset[i] + (size_t)count[i] > num_primitives) {
            MD_LOG_ERROR("Shell %zu spans primitives [%u,%u) beyond the %zu published", i, offset[i], offset[i] + count[i], num_primitives);
            md_array_free(out->shells, alloc);
            md_memset(out, 0, sizeof(*out));
            return false;
        }
        out->shells[i] = (md_gto_shell_t){
            .atom_idx         = atom_idx[i],
            .primitive_offset = offset[i],
            .num_primitives   = count[i],
            .l                = angl[i],
        };
    }

    md_array_resize(out->alpha, num_primitives, alloc);
    md_array_resize(out->coeff, num_primitives, alloc);
    md_memcpy(out->alpha, alpha, num_primitives * sizeof(float));
    md_memcpy(out->coeff, coeff, num_primitives * sizeof(float));

    out->num_shells     = (uint32_t)num_shells;
    out->num_primitives = (uint32_t)num_primitives;
    return true;
}

void md_gto_basis_free(md_gto_basis_t* basis, md_allocator_i* alloc) {
    if (!basis) return;
    MD_ASSERT(alloc);
    md_array_free(basis->shells, alloc);
    md_array_free(basis->alpha,  alloc);
    md_array_free(basis->coeff,  alloc);
    md_memset(basis, 0, sizeof(*basis));
}
