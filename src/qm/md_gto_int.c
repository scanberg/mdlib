#include <md_gto_int.h>
#include <md_gto_dmat.h>

#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_common.h>
#include <core/md_hash.h>
#include <core/md_log.h>
#include <core/md_os.h>
#include <core/md_parse.h>
#include <core/md_grid.h>

#include <math.h>
#include <string.h>

#define GTO_INT_PI 3.14159265358979323846

// Hermite order needed to evaluate the field as well: one above the highest gaussian order.
#define GTO_INT_MAX_R_ORDER (MD_GTO_INT_MAX_ORDER + 1)
#define GTO_INT_MAX_R       (((GTO_INT_MAX_R_ORDER + 1) * (GTO_INT_MAX_R_ORDER + 2) * (GTO_INT_MAX_R_ORDER + 3)) / 6)
#define GTO_INT_MAX_H       (((MD_GTO_INT_MAX_ORDER + 1) * (MD_GTO_INT_MAX_ORDER + 2) * (MD_GTO_INT_MAX_ORDER + 3)) / 6)
#define GTO_INT_MAX_CART    (((MD_GTO_MAX_ANGULAR_MOMENTUM + 1) * (MD_GTO_MAX_ANGULAR_MOMENTUM + 2)) / 2)

// ---------------------------------------------------------------------------
// Hermite index
// ---------------------------------------------------------------------------
// Position of (t,u,v) in the coefficient order documented in md_gto_int.h: degree n = t+u+v
// ascending, then t descending, then u descending. Closed form, so no table has to be kept in
// step with the generated GPU code (tools/gen_gto_int_hermite.py uses the same expression).
static inline uint32_t herm_idx(int t, int u, int v) {
    const int n = t + u + v;
    return (uint32_t)(n * (n + 1) * (n + 2) / 6 + (n - t) * (n - t + 1) / 2 + (n - t - u));
}

// max over Y of |R~_tuv(Y)|, the Hermite Coulomb integral at unit exponent, in herm_idx order, with
// a 1% margin. R_tuv(p, X) = p^((t+u+v)/2) R~_tuv(sqrt(p) X), so this bounds every gaussian's
// potential anywhere in space from its coefficients alone. Sampled on [0,7]^3 at 0.025 (the
// maxima all lie within |Y| < 3; |R~| is even or odd per axis).
static const double gto_int_rmax[GTO_INT_MAX_H] = {
    1.010000e+00, 3.830785e-01, 3.830785e-01, 3.830785e-01, 6.733333e-01, 2.194139e-01,
    2.194139e-01, 6.733333e-01, 2.194139e-01, 6.733333e-01, 9.417070e-01, 4.149862e-01,
    4.149862e-01, 4.149862e-01, 1.427321e-01, 4.149862e-01, 9.417070e-01, 4.149862e-01,
    4.149862e-01, 9.417070e-01, 2.424000e+00, 6.385318e-01, 6.385318e-01, 8.080000e-01,
    2.004960e-01, 8.080000e-01, 6.385318e-01, 2.004960e-01, 2.004960e-01, 6.385318e-01,
    2.424000e+00, 6.385318e-01, 8.080000e-01, 6.385318e-01, 2.424000e+00, 4.905143e+00,
    1.832291e+00, 1.832291e+00, 1.243066e+00, 6.024508e-01, 1.243066e+00, 1.243066e+00,
    3.807891e-01, 3.807891e-01, 1.243066e+00, 1.832291e+00, 6.024508e-01, 3.807891e-01,
    6.024508e-01, 1.832291e+00, 4.905143e+00, 1.832291e+00, 1.243066e+00, 1.243066e+00,
    1.832291e+00, 4.905143e+00, 1.540853e+01, 4.064329e+00, 4.064329e+00, 3.672727e+00,
    1.276992e+00, 3.672727e+00, 2.204017e+00, 9.411368e-01, 9.411368e-01, 2.204017e+00,
    3.672727e+00, 9.411368e-01, 6.019017e-01, 9.411368e-01, 3.672727e+00, 4.064329e+00,
    1.276992e+00, 9.411368e-01, 9.411368e-01, 1.276992e+00, 4.064329e+00, 1.540853e+01,
    4.064329e+00, 3.672727e+00, 2.204017e+00, 3.672727e+00, 4.064329e+00, 1.540853e+01,
    4.476440e+01, 1.459289e+01, 1.459289e+01, 1.017422e+01, 4.426212e+00, 1.017422e+01,
    8.170864e+00, 2.776339e+00, 2.776339e+00, 8.170864e+00, 8.170864e+00, 2.330181e+00,
    1.689962e+00, 2.330181e+00, 8.170864e+00, 1.017422e+01, 2.776339e+00, 1.689962e+00,
    1.689962e+00, 2.776339e+00, 1.017422e+01, 1.459289e+01, 4.426212e+00, 2.776339e+00,
    2.330181e+00, 2.776339e+00, 4.426212e+00, 1.459289e+01, 4.476440e+01, 1.459289e+01,
    1.017422e+01, 8.170864e+00, 8.170864e+00, 1.017422e+01, 1.459289e+01, 4.476440e+01,
    1.885333e+02, 4.937815e+01, 4.937815e+01, 4.380127e+01, 1.429393e+01, 4.380127e+01,
    2.693333e+01, 1.091117e+01, 1.091117e+01, 2.693333e+01, 2.693333e+01, 7.618018e+00,
    6.024051e+00, 7.618018e+00, 2.693333e+01, 4.380127e+01, 1.091117e+01, 6.024051e+00,
    6.024051e+00, 1.091117e+01, 4.380127e+01, 4.937815e+01, 1.429393e+01, 1.091117e+01,
    7.618018e+00, 1.091117e+01, 1.429393e+01, 4.937815e+01, 1.885333e+02, 4.937815e+01,
    4.380127e+01, 2.693333e+01, 2.693333e+01, 4.380127e+01, 4.937815e+01, 1.885333e+02,
    3.786977e+01, 1.401564e+01, 1.616000e+01, 1.401564e+01, 3.786977e+01, 1.885333e+02,
    1.401564e+01, 2.693333e+01, 3.786977e+01,
};

// ---------------------------------------------------------------------------
// Boys function
// ---------------------------------------------------------------------------
// F_n(T) = int_0^1 t^2n exp(-T t^2) dt for n = 0..nmax, to double precision.
// Below T = 30: the series for F_nmax, which has only positive terms, then downward recursion,
// which is stable. Above: F_0 from erf and upward recursion, stable there because
// (2n+1) / 2T < 1 for every n this library needs.
static void gto_int_boys(double* F, int nmax, double T) {
    if (T < 1.0e-15) {
        for (int n = 0; n <= nmax; ++n) F[n] = 1.0 / (2 * n + 1);
        return;
    }
    const double e = exp(-T);
    if (T >= 30.0) {
        const double inv2T = 0.5 / T;
        F[0] = 0.5 * sqrt(GTO_INT_PI / T) * erf(sqrt(T));
        for (int n = 0; n < nmax; ++n) F[n + 1] = ((2 * n + 1) * F[n] - e) * inv2T;
        return;
    }
    double term = 1.0 / (2 * nmax + 1);
    double sum  = term;
    for (int k = 1; k < 200; ++k) {
        term *= 2.0 * T / (2 * nmax + 2 * k + 1);
        sum  += term;
        if (term < 1.0e-17 * sum) break;
    }
    F[nmax] = e * sum;
    for (int n = nmax - 1; n >= 0; --n) F[n] = (2.0 * T * F[n + 1] + e) / (2 * n + 1);
}

// The same, tabulated: what the evaluators use, because the series above is most of what evaluating
// a gaussian at a point costs (it needs dozens of terms, each with a division, at the T a surface
// sees). The table holds F_n(k DT) for n < BOYS_TAB_NN. Below TMAX, F_nmax is the Taylor expansion
// about the nearest node - dF_n/dT = -F_{n+1}, so with d = T_k - T and |d| <= DT/2
//     F_n(T) = sum_j F_{n+j}(T_k) d^j / j!
// which leaves (DT/2)^TERMS / TERMS! < 1e-15 relative - then the downward recursion as above.
// Above TMAX, erf(sqrt T) is 1 to 2e-17 and F_0 its asymptote. The GPU kernel does the same in float.
//
// The table is built by md_gto_int_charges_init and owned by the distribution (see boys_table in
// md_gto_int.h): mdlib has no thread-safe one-time initialisation, and ~50 kB and ~50 us per
// distribution is nothing beside building it.
#define GTO_INT_BOYS_TAB_DT     0.1
#define GTO_INT_BOYS_TAB_INV_DT 10.0
#define GTO_INT_BOYS_TAB_TMAX   36.0
#define GTO_INT_BOYS_TAB_TERMS  8
#define GTO_INT_BOYS_TAB_ROWS   ((int)(GTO_INT_BOYS_TAB_TMAX * GTO_INT_BOYS_TAB_INV_DT) + 2)
#define GTO_INT_BOYS_TAB_NN     (GTO_INT_MAX_R_ORDER + GTO_INT_BOYS_TAB_TERMS)
#define GTO_INT_BOYS_TAB_SIZE   (GTO_INT_BOYS_TAB_ROWS * GTO_INT_BOYS_TAB_NN)

// The nodes come from the series even where gto_int_boys would switch to erf, so that the table
// is the series wherever it is used.
static void gto_int_boys_table_fill(double* tab) {
    for (int k = 0; k < GTO_INT_BOYS_TAB_ROWS; ++k) {
        const double T = k * GTO_INT_BOYS_TAB_DT;
        double* F = tab + k * GTO_INT_BOYS_TAB_NN;
        const int nmax = GTO_INT_BOYS_TAB_NN - 1;
        if (T < 1.0e-15) {
            for (int n = 0; n <= nmax; ++n) F[n] = 1.0 / (2 * n + 1);
            continue;
        }
        const double e = exp(-T);
        double term = 1.0 / (2 * nmax + 1);
        double sum  = term;
        for (int j = 1; j < 400; ++j) {
            term *= 2.0 * T / (2 * nmax + 2 * j + 1);
            sum  += term;
            if (term < 1.0e-17 * sum) break;
        }
        F[nmax] = e * sum;
        for (int n = nmax - 1; n >= 0; --n) F[n] = (2.0 * T * F[n + 1] + e) / (2 * n + 1);
    }
}

MD_STATIC_ASSERT(GTO_INT_BOYS_TAB_TERMS == 8, "gto_int_boys_tab unrolls the expansion for 8 terms");

// Above this exp(-T) is below 1e-17 of (2n+1) F_n(T) for every n <= GTO_INT_MAX_R_ORDER (~1e-24 at
// T = 80, n = 9), so the upward recursion leaves it out. That saves the exp where most pairs of a
// gaussian and a point of any sizeable molecule are, and where it is slowest: it underflows from
// T = 708 on, and with errno semantics that is a slow path.
#define GTO_INT_BOYS_TAB_TNOEXP 80.0

static inline void gto_int_boys_tab(double* F, int nmax, double T, const double* tab) {
    if (T < GTO_INT_BOYS_TAB_TMAX) {
        const double e = exp(-T);
        const int    k = (int)(T * GTO_INT_BOYS_TAB_INV_DT + 0.5);
        const double d = k * GTO_INT_BOYS_TAB_DT - T;
        const double* c = tab + k * GTO_INT_BOYS_TAB_NN + nmax;
        double f = c[7] * (1.0 / 5040.0);
        f = c[6] * (1.0 / 720.0) + d * f;
        f = c[5] * (1.0 / 120.0) + d * f;
        f = c[4] * (1.0 / 24.0)  + d * f;
        f = c[3] * (1.0 / 6.0)   + d * f;
        f = c[2] * 0.5           + d * f;
        f = c[1]                 + d * f;
        F[nmax] = c[0] + d * f;
        for (int n = nmax - 1; n >= 0; --n) F[n] = (2.0 * T * F[n + 1] + e) * (1.0 / (2 * n + 1));
    } else {
        const double e = T < GTO_INT_BOYS_TAB_TNOEXP ? exp(-T) : 0.0;
        const double inv2T = 0.5 / T;
        F[0] = 0.5 * sqrt(GTO_INT_PI / T);
        for (int n = 0; n < nmax; ++n) F[n + 1] = ((2 * n + 1) * F[n] - e) * inv2T;
    }
}

static inline void gto_int_boys_eval(double* F, int nmax, double T, const double* tab) {
    if (tab) {
        gto_int_boys_tab(F, nmax, T, tab);
    } else {
        gto_int_boys(F, nmax, T);
    }
}

// ---------------------------------------------------------------------------
// Hermite Coulomb integrals
// ---------------------------------------------------------------------------
// R[herm_idx(t,u,v)] = R^0_tuv(p, X) for all t+u+v <= L, X = P - C, by the McMurchie-Davidson
// recursion
//     R^n_000       = (-2p)^n F_n(p |X|^2)
//     R^n_{t+1,u,v} = t R^{n+1}_{t-1,u,v} + X_x R^{n+1}_{t,u,v}     (likewise for u, v)
// run from the top auxiliary index down, so every level only reads the one above it.
// boys_tab: the distribution's table, NULL for the series.
// The recursion itself, from base[n] = R^n_000 for n = 0..L: shared with the far field, whose
// R^n_000 are those of 1/|X| (gto_int_coulomb_T).
static void gto_int_hermite_recurse(double* R, int L, const double* base, double x, double y, double z) {
    double buf[2][GTO_INT_MAX_R];
    double* cur = buf[0];
    double* nxt = buf[1];

    nxt[0] = base[L];

    for (int lvl = L - 1; lvl >= 0; --lvl) {
        cur[0] = base[lvl];
        const int top = L - lvl;
        uint32_t i = 1;
        for (int deg = 1; deg <= top; ++deg) {
            for (int t = deg; t >= 0; --t) {
                for (int u = deg - t; u >= 0; --u, ++i) {
                    const int v = deg - t - u;
                    double r;
                    if (t > 0) {
                        r = x * nxt[herm_idx(t - 1, u, v)];
                        if (t > 1) r += (t - 1) * nxt[herm_idx(t - 2, u, v)];
                    } else if (u > 0) {
                        r = y * nxt[herm_idx(t, u - 1, v)];
                        if (u > 1) r += (u - 1) * nxt[herm_idx(t, u - 2, v)];
                    } else {
                        r = z * nxt[herm_idx(t, u, v - 1)];
                        if (v > 1) r += (v - 1) * nxt[herm_idx(t, u, v - 2)];
                    }
                    cur[i] = r;
                }
            }
        }
        double* tmp = cur; cur = nxt; nxt = tmp;
    }
    md_memcpy(R, nxt, sizeof(double) * md_gto_int_num_hermite((uint32_t)L));
}

static void gto_int_hermite_R(double* R, int L, double p, double x, double y, double z, const double* boys_tab) {
    double F[GTO_INT_MAX_R_ORDER + 1] = {0};
    gto_int_boys_eval(F, L, p * (x * x + y * y + z * z), boys_tab);
    double base[GTO_INT_MAX_R_ORDER + 1] = {0};
    const double m2p = -2.0 * p;
    double s = 1.0;
    for (int n = 0; n <= L; ++n) {
        base[n] = s * F[n];
        s *= m2p;
    }
    gto_int_hermite_recurse(R, L, base, x, y, z);
}

// ---------------------------------------------------------------------------
// Hermite expansion of a primitive product
// ---------------------------------------------------------------------------
// One axis: x_A^i x_B^j exp(-a x_A^2) exp(-b x_B^2) = sum_t E[i][j][t] Lambda_t(x; p, P), by
//     E^{00}_0      = exp(-mu X_AB^2)
//     E^{i+1,j}_t   = E^{ij}_{t-1} / 2p + X_PA E^{ij}_t + (t+1) E^{ij}_{t+1}
//     E^{i,j+1}_t   = E^{ij}_{t-1} / 2p + X_PB E^{ij}_t + (t+1) E^{ij}_{t+1}
typedef double gto_int_E_t[MD_GTO_MAX_ANGULAR_MOMENTUM + 1][MD_GTO_MAX_ANGULAR_MOMENTUM + 1][MD_GTO_INT_MAX_ORDER + 1];

static void gto_int_hermite_E(gto_int_E_t E, int la, int lb, double p, double PA, double PB, double K) {
    md_memset(E, 0, sizeof(gto_int_E_t));
    const double o2p = 0.5 / p;
    E[0][0][0] = K;
    for (int i = 0; i <= la; ++i) {
        for (int j = 0; j <= lb; ++j) {
            if (i == 0 && j == 0) continue;
            // Raise i from (i-1, j) while possible, otherwise j from (0, j-1).
            const int pi = (i > 0) ? i - 1 : i;
            const int pj = (i > 0) ? j     : j - 1;
            const double X = (i > 0) ? PA : PB;
            const int top = pi + pj;   // highest t of the parent
            for (int t = 0; t <= i + j; ++t) {
                double v = 0.0;
                if (t <= top)     v += X * E[pi][pj][t];
                if (t > 0)        v += o2p * E[pi][pj][t - 1];
                if (t + 1 <= top) v += (t + 1) * E[pi][pj][t + 1];
                E[i][j][t] = v;
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Far field
// ---------------------------------------------------------------------------
// R_000(p, X) = F_0(p |X|^2) tends to 1/2 sqrt(pi/p) / |X|, and with it every R_tuv to 1/2 sqrt(pi/p)
// times d^tuv (1/|X|): beyond a few multiples of 1/sqrt(p) a gaussian IS a point multipole, with
// moments c_tuv = 1/2 sqrt(pi/p) h'_tuv in derivative form,
//     V_g(C) = sum_tuv c_tuv T_tuv(P - C),     T_tuv(Y) = d^tuv/dY^tuv 1/|Y|.
// The relative error of the order n term is erfc(sqrt(p r^2)) and multiples of exp(-p r^2) by a
// polynomial of degree 2n - 1 in sqrt(p) r, which grows with n: at p r^2 = 12 it is 1e-6 for the
// charge, 1.5e-2 for order 4 and 0.2 for order 6. gto_int_far_T[n] is the p r^2 from where it is
// below 1e-7 for every order up to n (|d^n (erfc(a r) / r)| / |d^n (1 / r)| at a^2 r^2 = T, solved
// with mpmath), so that a diffuse gaussian of a high order, which becomes its multipole right at
// that distance, is not off there by a percent (on def2-SVPD the potential jumped 1e-3 au). The point charges, dipoles and quadrupoles are multipoles
// in the same form (M_000 = q; M_e = mu; M_ea+eb = Q_ab for a != b and Q_aa / 2).
//
// Moments are moved to another centre by the Taylor expansion of T: with Y = O + d - C,
//     T_j(Y) = sum_m d^m / m! T_{j+m}(O - C)   =>   M^O_{j+m} += M_j d^m / m!   (d = from O to the old centre)
// truncated at the order of the node. Its error at distance D from O goes as (|d| / D)^(order+1),
// which is what the opening criterion bounds.
//
// The tree: an octree over the gaussians' centres and the points, split at the centre of the
// bounding box until a node holds gto_int_far_leaf() members (or cannot be split: all at one place,
// as the products of two primitives of one atom are). Breadth first, so that siblings are
// contiguous and a parent comes before its children; the items are partitioned in place, so that
// a node's members are one run of item[]. Leaves' multipoles are summed from their members and
// the others' from their children's.
static const double gto_int_far_T[MD_GTO_INT_MAX_ORDER + 1] = { 14.2, 17.8, 20.9, 23.9, 26.7, 29.5, 32.2, 34.9, 37.5 };
// The error a node's multipoles may have where they are taken for its members (hartree/e): the
// opening distance is where the first term left out, at most this (see gto_int_far_field_build)
#define GTO_INT_FAR_TOL        1.0e-5
#define GTO_INT_FAR_MIN_ORDER  6
// Leaves of up to 128 members: as accurate as any (the error estimate decides where a node's multipoles
// stand for it, whatever its size), and on a def2-SVPD helicene 38% less memory than leaves of 32
// (multipoles were half of it, a node per 7 gaussians) for no more work per point (3.52M vs 3.69M).
// MD_GTO_INT_FAR_LEAF overrides it (8 - 4096), read once: TEMPORARY, to time 128 against 256 on devices.
#define GTO_INT_FAR_LEAF       128u
static uint32_t gto_int_far_leaf(void) {
    static uint32_t leaf = 0;
    if (!leaf) {
        const char* e = md_os_env_get("MD_GTO_INT_FAR_LEAF");
        const int64_t v = e ? md_parse_int(md_str_from_cstr(e)) : 0;
        leaf = (v >= 8 && v <= 4096) ? (uint32_t)v : GTO_INT_FAR_LEAF;
        if (e) MD_LOG_INFO("md_gto_int: the far field's leaves hold up to %u members (MD_GTO_INT_FAR_LEAF=%s)", leaf, e);
    }
    return leaf;
}
#define GTO_INT_FAR_MAX_DEPTH  32
#define GTO_INT_FAR_STACK      (GTO_INT_FAR_MAX_DEPTH * 8 + 8)

MD_STATIC_ASSERT(GTO_INT_FAR_MIN_ORDER + 1 <= GTO_INT_MAX_R_ORDER, "the far field's field needs T one order up");

// T_tuv(Y) = d^tuv (1/|Y|) for t+u+v <= K, in herm_idx order: the Hermite recursion with
// R^n_000 = (-1)^n (2n-1)!! / |Y|^(2n+1), the limit of (-2p)^n F_n(p |Y|^2) without the 1/2 sqrt(pi/p).
static void gto_int_coulomb_T(double* T, int K, double x, double y, double z) {
    const double ir2 = 1.0 / (x * x + y * y + z * z);
    double base[GTO_INT_MAX_R_ORDER + 1];
    base[0] = sqrt(ir2);
    for (int n = 0; n < K; ++n) base[n + 1] = -(double)(2 * n + 1) * base[n] * ir2;
    gto_int_hermite_recurse(T, K, base, x, y, z);
}

// M[j + m] += Min[j] d^m / m! for |j| <= Lin and |j + m| <= K
static void gto_int_translate_add(double* M, int K, const double* Min, int Lin, const double d[3]) {
    double px[GTO_INT_MAX_R_ORDER + 1], py[GTO_INT_MAX_R_ORDER + 1], pz[GTO_INT_MAX_R_ORDER + 1];
    px[0] = py[0] = pz[0] = 1.0;
    for (int n = 1; n <= K; ++n) {
        px[n] = px[n - 1] * d[0] / n;
        py[n] = py[n - 1] * d[1] / n;
        pz[n] = pz[n - 1] * d[2] / n;
    }
    for (int dj = 0; dj <= Lin; ++dj) {
        for (int t = dj; t >= 0; --t) {
            for (int u = dj - t; u >= 0; --u) {
                const int v = dj - t - u;
                const double c = Min[herm_idx(t, u, v)];
                if (c == 0.0) continue;
                for (int dm = 0; dj + dm <= K; ++dm) {
                    for (int a = dm; a >= 0; --a) {
                        for (int b = dm - a; b >= 0; --b) {
                            const int e = dm - a - b;
                            M[herm_idx(t + a, u + b, v + e)] += c * px[a] * py[b] * pz[e];
                        }
                    }
                }
            }
        }
    }
}

static inline uint32_t gto_int_order_of_gaussian(const md_gto_int_charges_t* q, uint32_t g) {
    uint32_t L = 0;
    while (g >= q->order_offset[L + 1]) ++L;
    return L;
}

static inline const double* gto_int_item_xyz(const md_gto_int_charges_t* q, uint32_t it) {
    return it < q->num_gaussians ? q->center + it * 3 : q->point_xyz + (it - q->num_gaussians) * 3;
}

// The moments of one item about its own position, and their order
static int gto_int_item_moments(double* c, const md_gto_int_charges_t* q, uint32_t it) {
    if (it < q->num_gaussians) {
        const uint32_t L = gto_int_order_of_gaussian(q, it);
        const double s = 0.5 * sqrt(GTO_INT_PI / q->exponent[it]);
        const double* h = q->coeff + q->coeff_offset[it];
        for (uint32_t i = 0; i < md_gto_int_num_hermite(L); ++i) c[i] = s * h[i];
        return (int)L;
    }
    const uint32_t k = it - q->num_gaussians;
    md_memset(c, 0, sizeof(double) * 10);
    c[0] = q->point_charge[k];
    int L = 0;
    if (q->point_dipole) {
        for (int a = 0; a < 3; ++a) c[1 + a] = q->point_dipole[k * 3 + a];
        L = 1;
    }
    if (q->point_quadrupole) {
        const double* Q = q->point_quadrupole + k * 6;   // xx xy xz yy yz zz
        c[herm_idx(2, 0, 0)] = 0.5 * Q[0];
        c[herm_idx(1, 1, 0)] = Q[1];
        c[herm_idx(1, 0, 1)] = Q[2];
        c[herm_idx(0, 2, 0)] = 0.5 * Q[3];
        c[herm_idx(0, 1, 1)] = Q[4];
        c[herm_idx(0, 0, 2)] = 0.5 * Q[5];
        L = 2;
    }
    return L;
}

// Beyond this from its position an item is its multipole
static inline double gto_int_item_extent(const md_gto_int_charges_t* q, uint32_t it) {
    return it < q->num_gaussians ? sqrt(gto_int_far_T[gto_int_order_of_gaussian(q, it)] / q->exponent[it]) : 0.0;
}

static bool gto_int_far_field_build(md_gto_int_charges_t* q, double theta, md_allocator_i* alloc) {
    const uint32_t n = q->num_gaussians + q->num_points;
    if (n == 0) return true;
    const uint32_t K  = MD_MAX((uint32_t)GTO_INT_FAR_MIN_ORDER, q->max_order);
    const uint32_t nh = md_gto_int_num_hermite(K);

    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    md_allocator_i* temp_alloc = md_temp_allocator(temp);
    bool result = false;

    uint32_t* item = md_alloc(alloc, sizeof(uint32_t) * n);
    uint32_t* scratch = md_temp_alloc_array(temp, uint32_t, n);
    md_array(md_gto_int_node_t) nodes = NULL;
    md_array(uint8_t) depth = NULL;
    if (!item || !scratch) goto done;
    for (uint32_t i = 0; i < n; ++i) item[i] = i;

    md_array_push(nodes, ((md_gto_int_node_t){ .item_begin = 0, .item_end = n }), temp_alloc);
    md_array_push(depth, 0, temp_alloc);
    for (size_t ni = 0; ni < md_array_size(nodes); ++ni) {
        const uint32_t beg = nodes[ni].item_begin, end = nodes[ni].item_end;
        double lo[3] = { HUGE_VAL, HUGE_VAL, HUGE_VAL }, hi[3] = { -HUGE_VAL, -HUGE_VAL, -HUGE_VAL };
        for (uint32_t i = beg; i < end; ++i) {
            const double* x = gto_int_item_xyz(q, item[i]);
            for (int k = 0; k < 3; ++k) { lo[k] = MD_MIN(lo[k], x[k]); hi[k] = MD_MAX(hi[k], x[k]); }
        }
        const double O[3] = { 0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2]) };
        md_memcpy(nodes[ni].center, O, sizeof(O));

        const bool splittable = (hi[0] > lo[0] || hi[1] > lo[1] || hi[2] > lo[2]);
        if (end - beg <= gto_int_far_leaf() || !splittable || depth[ni] >= GTO_INT_FAR_MAX_DEPTH) continue;

        // Partition into the octants about O (a stable counting sort), one child per non-empty one
        uint32_t count[8] = {0};
        for (uint32_t i = beg; i < end; ++i) {
            const double* x = gto_int_item_xyz(q, item[i]);
            count[(x[0] > O[0]) | ((x[1] > O[1]) << 1) | ((x[2] > O[2]) << 2)]++;
        }
        uint32_t off[8], run = beg;
        for (int o = 0; o < 8; ++o) { off[o] = run; run += count[o]; }
        uint32_t w[8];
        md_memcpy(w, off, sizeof(w));
        for (uint32_t i = beg; i < end; ++i) {
            const double* x = gto_int_item_xyz(q, item[i]);
            scratch[w[(x[0] > O[0]) | ((x[1] > O[1]) << 1) | ((x[2] > O[2]) << 2)]++] = item[i];
        }
        md_memcpy(item + beg, scratch + beg, sizeof(uint32_t) * (end - beg));

        const uint32_t first = (uint32_t)md_array_size(nodes);
        uint32_t num = 0;
        const uint8_t d = depth[ni] + 1;
        for (int o = 0; o < 8; ++o) {
            if (!count[o]) continue;
            md_array_push(nodes, ((md_gto_int_node_t){ .item_begin = off[o], .item_end = off[o] + count[o] }), temp_alloc);
            md_array_push(depth, d, temp_alloc);
            num++;
        }
        nodes[ni].first_child  = first;
        nodes[ni].num_children = num;
    }
    const uint32_t num_nodes = (uint32_t)md_array_size(nodes);

    // Radius and reach over the members; a leaf's members in index order, which for the gaussians is
    // order of order, and the points after them
    for (uint32_t ni = 0; ni < num_nodes; ++ni) {
        md_gto_int_node_t* nd = nodes + ni;
        double rad = 0.0, reach = 0.0;
        for (uint32_t i = nd->item_begin; i < nd->item_end; ++i) {
            const double* x = gto_int_item_xyz(q, item[i]);
            const double r = sqrt((x[0] - nd->center[0]) * (x[0] - nd->center[0]) + (x[1] - nd->center[1]) * (x[1] - nd->center[1]) + (x[2] - nd->center[2]) * (x[2] - nd->center[2]));
            rad   = MD_MAX(rad, r);
            reach = MD_MAX(reach, r + gto_int_item_extent(q, item[i]));
        }
        nd->radius = rad;
        nd->reach  = reach;
        if (nd->num_children == 0) {
            // insertion sort: leaves are small
            for (uint32_t i = nd->item_begin + 1; i < nd->item_end; ++i) {
                const uint32_t v = item[i];
                uint32_t j = i;
                for (; j > nd->item_begin && item[j - 1] > v; --j) item[j] = item[j - 1];
                item[j] = v;
            }
        }
    }

    double* M = md_alloc(alloc, sizeof(double) * nh * num_nodes);
    md_gto_int_node_t* node = md_alloc(alloc, sizeof(md_gto_int_node_t) * num_nodes);
    if (!M || !node) {
        if (M) md_free(alloc, M, sizeof(double) * nh * num_nodes);
        if (node) md_free(alloc, node, sizeof(md_gto_int_node_t) * num_nodes);
        goto done;
    }
    md_memcpy(node, nodes, sizeof(md_gto_int_node_t) * num_nodes);

    // The multipoles one order further than kept (K1), for the error of leaving that order out.
    // Children come after their parent, so in reverse every child is complete before its parent.
    const uint32_t K1  = K + 1;
    const uint32_t nh1 = md_gto_int_num_hermite(K1);
    double* M1 = md_temp_alloc(temp, sizeof(double) * nh1 * num_nodes);
    if (!M1) goto done;
    md_memset(M1, 0, sizeof(double) * nh1 * num_nodes);
    for (uint32_t ni = num_nodes; ni-- > 0; ) {
        const md_gto_int_node_t* nd = node + ni;
        double* Mn = M1 + (size_t)ni * nh1;
        if (nd->num_children == 0) {
            double c[GTO_INT_MAX_H];
            for (uint32_t i = nd->item_begin; i < nd->item_end; ++i) {
                const int L = gto_int_item_moments(c, q, item[i]);
                const double* x = gto_int_item_xyz(q, item[i]);
                const double d[3] = { x[0] - nd->center[0], x[1] - nd->center[1], x[2] - nd->center[2] };
                gto_int_translate_add(Mn, (int)K1, c, L, d);
            }
        } else {
            for (uint32_t c = nd->first_child; c < nd->first_child + nd->num_children; ++c) {
                const double d[3] = { node[c].center[0] - nd->center[0], node[c].center[1] - nd->center[1], node[c].center[2] - nd->center[2] };
                gto_int_translate_add(Mn, (int)K1, M1 + (size_t)c * nh1, (int)K1, d);
            }
        }
        // what is kept: the orders up to K, the first nh of herm_idx order
        md_memcpy(M + (size_t)ni * nh, Mn, sizeof(double) * nh);
    }

    // Where a node's multipoles stand for its members: beyond radius / theta (the expansion
    // converges), beyond the reach (every member is a multipole there), and where the first order
    // left out is below GTO_INT_FAR_TOL. That term is sum_|j|=K1 M_j T_j(Y) = A(Y^) / d^(K1+1),
    // A the order K1 part at unit distance, its largest over 26 directions (the faces, edges and
    // corners of a cube) taken twice for the ones between them; the orders after it shrink by
    // radius / d each, so the whole tail is A / d^(K1+1) / (1 - radius / d). theta alone bounds
    // the relative error, but not the absolute one: a node of diffuse products (def2-SVPD) holds
    // charges of both signs far larger than what is left of them, and its order 7 was 1e-3 au at
    // radius / 0.4.
    {
        const uint32_t h0 = md_gto_int_num_hermite(K);
        for (uint32_t ni = 0; ni < num_nodes; ++ni) {
            md_gto_int_node_t* nd = node + ni;
            const double* Mn = M1 + (size_t)ni * nh1;
            double A = 0.0;
            for (int dx = -1; dx <= 1; ++dx) for (int dy = -1; dy <= 1; ++dy) for (int dz = -1; dz <= 1; ++dz) {
                if (!dx && !dy && !dz) continue;
                const double l = 1.0 / sqrt((double)(dx * dx + dy * dy + dz * dz));
                double T[GTO_INT_MAX_R];
                gto_int_coulomb_T(T, (int)K1, dx * l, dy * l, dz * l);
                double s = 0.0;
                for (uint32_t i = h0; i < nh1; ++i) s += Mn[i] * T[i];
                A = MD_MAX(A, fabs(s));
            }
            A *= 2.0;
            double d = MD_MAX(nd->radius / theta, nd->reach);
            // the d where A / d^(K1+1) / (1 - radius / d) = tol: grows with d's own factor, so a
            // few steps of the fixed point from below
            for (int it = 0; it < 8 && A > 0.0; ++it) {
                const double want = pow(A / (GTO_INT_FAR_TOL * (1.0 - nd->radius / d)), 1.0 / (double)(K1 + 1));
                if (want <= d * (1.0 + 1.0e-6)) break;
                d = want;
            }
            nd->far = d;
        }
    }

    q->far_field_theta = theta;
    q->far_field_order = K;
    q->num_nodes       = num_nodes;
    q->node            = node;
    q->node_multipole  = M;
    q->item            = item;
    item = NULL;
    result = true;
done:
    if (item) md_free(alloc, item, sizeof(uint32_t) * n);
    md_temp_end(temp);
    return result;
}

// ---------------------------------------------------------------------------
// Building the distribution
// ---------------------------------------------------------------------------

typedef struct MD_HASHMAP_T(uint32_t) gto_int_map_t;

// md_hashmap indexes by the low bits of the key, and neither key here is spread out there: a site
// key's low bits are an exponent's mantissa, often mostly zero, and a pair key's are a site index.
// So keys are mixed first. The mix is a bijection, so distinct keys stay distinct; the two values
// the map reserves are moved aside, which could collide with another key with probability 2^-63
// (the same trade md_contact.c makes).
static inline uint64_t gto_int_mix_key(uint64_t x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ull;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebull;
    x ^= x >> 31;
    if (x >= MD_HASH_TOMBSTONE) x ^= (1ull << 63);
    return x;
}

static inline uint32_t gto_int_float_bits(float f) {
    uint32_t u;
    md_memcpy(&u, &f, sizeof(u));
    return u;
}

static inline const float* gto_int_xyz(const float* base, size_t stride, size_t i) {
    return (const float*)((const char*)base + i * stride);
}

typedef struct {
    double   P[3];
    double   p;
    uint32_t L;
    uint32_t coeff_offset;   // into the unsorted scratch coefficients
} gto_int_scratch_t;

static bool gto_int_build_gaussians(md_gto_int_charges_t* out, const md_gto_int_charges_desc_t* desc, md_allocator_i* alloc) {
    const md_gto_basis_t* basis = desc->basis;
    const size_t stride = desc->atom_xyz_stride ? desc->atom_xyz_stride : sizeof(float) * 3;
    const double scale  = desc->density_scale != 0.0 ? desc->density_scale : -1.0;
    const double threshold = MD_MAX(desc->threshold, 0.0);
    const md_gto_dmat_t* dm = desc->dmat;
    const size_t N = md_gto_basis_num_ao(basis);
    if (!dm->tiles || dm->num_ao != N || dm->num_shells != basis->num_shells) {
        MD_LOG_ERROR("md_gto_int: the density's tiles are of another basis (%u AOs, %u shells; the basis %zu, %u), or not built",
                     dm->num_ao, dm->num_shells, N, basis->num_shells);
        return false;
    }

    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    md_allocator_i* temp_alloc = md_temp_allocator(temp);
    bool result = false;

    // Every shell's primitives mapped to a SITE: a unique (atom, exponent) pair. Two primitives at
    // the same site are the same function up to a coefficient, so a pair of sites identifies a
    // gaussian exactly. Keys are exact: the atom index and the bits of the float exponent the
    // basis stores.
    uint32_t* site_off = md_temp_alloc_array(temp, uint32_t, basis->num_shells);
    if (!site_off) goto done;

    uint32_t num_shell_prims = 0;
    {
        for (uint32_t s = 0; s < basis->num_shells; ++s) {
            const md_gto_shell_t* sh = &basis->shells[s];
            if (sh->l > MD_GTO_MAX_ANGULAR_MOMENTUM) {
                MD_LOG_ERROR("md_gto_int: shell %u has angular momentum %u, above the supported %d", s, sh->l, MD_GTO_MAX_ANGULAR_MOMENTUM);
                goto done;
            }
            if ((size_t)sh->primitive_offset + sh->num_primitives > basis->num_primitives) {
                MD_LOG_ERROR("md_gto_int: shell %u spans primitives beyond the basis", s);
                goto done;
            }
            site_off[s] = num_shell_prims;
            num_shell_prims += sh->num_primitives;
        }
    }

    uint32_t* site = md_temp_alloc_array(temp, uint32_t, num_shell_prims);
    if (!site) goto done;
    {
        gto_int_map_t site_map = { .allocator = temp_alloc };
        uint32_t num_sites = 0;
        for (uint32_t s = 0; s < basis->num_shells; ++s) {
            const md_gto_shell_t* sh = &basis->shells[s];
            for (uint32_t k = 0; k < sh->num_primitives; ++k) {
                const uint64_t key = gto_int_mix_key(((uint64_t)sh->atom_idx << 32) | gto_int_float_bits(basis->alpha[sh->primitive_offset + k]));
                uint32_t* found = md_hashmap_get(&site_map, key);
                if (found) {
                    site[site_off[s] + k] = *found;
                } else {
                    site[site_off[s] + k] = num_sites;
                    md_hashmap_add(&site_map, key, num_sites);
                    num_sites++;
                }
            }
        }
    }

    // A shell pair whose every primitive pair the prescreen below would drop is dropped before its
    // block of D is read: by the same bound, taken over the pair's primitives at once (the smallest
    // exponents make the slowest decay, the largest coefficients and the whole matrix's largest
    // element the largest prefactor). On anything bigger than a few dozen atoms most shell pairs
    // are far apart, and reading their blocks - half of them a column of D each - was most of the
    // build: 9 s of the 1152 atom protein's 9.4. Nothing changes but the time: a pair dropped here
    // contributes nothing either way.
    double* sh_amin = md_temp_alloc_array(temp, double, basis->num_shells);
    double* sh_amax = md_temp_alloc_array(temp, double, basis->num_shells);
    double* sh_cmax = md_temp_alloc_array(temp, double, basis->num_shells);
    if (!sh_amin || !sh_amax || !sh_cmax) goto done;
    for (uint32_t sa = 0; sa < basis->num_shells; ++sa) {
        const md_gto_shell_t* A = &basis->shells[sa];
        double amin = HUGE_VAL, amax = 0.0, cmax = 0.0;
        for (uint32_t k = 0; k < A->num_primitives; ++k) {
            amin = MD_MIN(amin, (double)basis->alpha[A->primitive_offset + k]);
            amax = MD_MAX(amax, (double)basis->alpha[A->primitive_offset + k]);
            cmax = MD_MAX(cmax, fabs((double)basis->coeff[A->primitive_offset + k]));
        }
        sh_amin[sa] = amin;
        sh_amax[sa] = amax;
        sh_cmax[sa] = cmax;
    }
    // The powers and the norm factor of every Cartesian AO of a shell, looked up in the inner loop
    int    cart_ijk[MD_GTO_MAX_ANGULAR_MOMENTUM + 1][GTO_INT_MAX_CART][3];
    double cart_norm[MD_GTO_MAX_ANGULAR_MOMENTUM + 1][GTO_INT_MAX_CART];
    for (uint32_t l = 0; l <= MD_GTO_MAX_ANGULAR_MOMENTUM; ++l) {
        for (uint32_t c = 0; c < md_gto_num_cart_ao(l); ++c) {
            md_gto_cart_ijk(&cart_ijk[l][c][0], &cart_ijk[l][c][1], &cart_ijk[l][c][2], l, c);
            cart_norm[l][c] = md_gto_cart_norm_factor(cart_ijk[l][c][0], cart_ijk[l][c][1], cart_ijk[l][c][2]);
        }
    }

    double dmax2 = 0.0;   // bounds |D_mu,nu + D_nu,mu|
    if (threshold > 0.0) {
        for (uint64_t i = 0; i < 256 * dm->num_tiles; ++i) dmax2 = MD_MAX(dmax2, fabs(dm->tiles[i]));
        dmax2 *= 2.0;
    }

    // Largest |D_mu,nu + D_nu,mu| of every shell pair's block, the density part of the prescreen.
    // Pass 1 finds the gaussians and their order, pass 2 accumulates their coefficients. Both visit
    // the same primitive pairs in the same order, so the prescreen decides identically in both.
    gto_int_map_t pair_map = { .allocator = temp_alloc };
    md_array(gto_int_scratch_t) gauss = NULL;
    double* scratch_coeff = NULL;
    size_t num_scratch_coeff = 0;

    for (int pass = 0; pass < 2; ++pass) {
        if (pass == 1) {
            const size_t num = md_array_size(gauss);
            for (size_t g = 0; g < num; ++g) {
                gauss[g].coeff_offset = (uint32_t)num_scratch_coeff;
                num_scratch_coeff += md_gto_int_num_hermite(gauss[g].L);
            }
            scratch_coeff = md_temp_alloc_zero_array(temp, double, MD_MAX(num_scratch_coeff, 1));
            if (!scratch_coeff) goto done;
        }

        for (uint32_t sa = 0; sa < basis->num_shells; ++sa) {
            const md_gto_shell_t* A = &basis->shells[sa];
            const float* Af = gto_int_xyz(desc->atom_xyz, stride, A->atom_idx);
            const double Ar[3] = { Af[0], Af[1], Af[2] };
            const int la = (int)A->l;
            const uint32_t na = md_gto_num_cart_ao(A->l);

            for (uint32_t sb = sa; sb < basis->num_shells; ++sb) {
                const md_gto_shell_t* B = &basis->shells[sb];
                const float* Bf = gto_int_xyz(desc->atom_xyz, stride, B->atom_idx);
                const double Br[3] = { Bf[0], Bf[1], Bf[2] };
                const int lb = (int)B->l;
                const uint32_t nb = md_gto_num_cart_ao(B->l);
                const bool same = (sa == sb);

                if (threshold > 0.0) {
                    const double dx = Ar[0] - Br[0], dy = Ar[1] - Br[1], dz = Ar[2] - Br[2];
                    const double R2 = dx * dx + dy * dy + dz * dz, R = sqrt(R2);
                    const double mu_min = sh_amin[sa] * sh_amin[sb] / (sh_amin[sa] + sh_amin[sb]);
                    const double cc = fabs(scale) * sh_cmax[sa] * sh_cmax[sb] * dmax2 * exp(-mu_min * R2);
                    double poly = (double)(na * nb);
                    const double grow = (1.0 + R) * (1.0 + sqrt(sh_amax[sa] + sh_amax[sb]));
                    for (int k = 0; k < la + lb; ++k) poly *= grow;
                    if (cc * poly * (2.0 * GTO_INT_PI / (sh_amin[sa] + sh_amin[sb])) * gto_int_rmax[0] * 100.0 < 1.0e-6 * threshold) continue;
                }

                // The weight of every AO pair of the block. A diagonal block is summed over its
                // full square, an off-diagonal one over (mu,nu) with both orders folded in: the
                // tiles hold a symmetric D, so that is 2 D_mu,nu.
                double blk[GTO_INT_MAX_CART * GTO_INT_MAX_CART];
                if (!md_gto_dmat_shell_block(blk, dm, sa, na, sb, nb)) continue;
                double w[GTO_INT_MAX_CART][GTO_INT_MAX_CART];
                double wmax = 0.0;
                for (uint32_t ca = 0; ca < na; ++ca) {
                    for (uint32_t cb = 0; cb < nb; ++cb) {
                        const double d = same ? blk[ca * nb + cb] : 2.0 * blk[ca * nb + cb];
                        w[ca][cb] = d;
                        wmax = MD_MAX(wmax, fabs(d));
                    }
                }
                if (wmax == 0.0) continue;

                const double AB[3] = { Ar[0] - Br[0], Ar[1] - Br[1], Ar[2] - Br[2] };
                const double R2 = AB[0] * AB[0] + AB[1] * AB[1] + AB[2] * AB[2];

                for (uint32_t pa = 0; pa < A->num_primitives; ++pa) {
                    const double a  = basis->alpha[A->primitive_offset + pa];
                    const double ca = basis->coeff[A->primitive_offset + pa];
                    for (uint32_t pb = 0; pb < B->num_primitives; ++pb) {
                        const double b  = basis->alpha[B->primitive_offset + pb];
                        const double cb = basis->coeff[B->primitive_offset + pb];
                        const double p  = a + b;
                        const double mu = a * b / p;
                        const double K  = exp(-mu * R2);
                        const double P[3] = { (a * Ar[0] + b * Br[0]) / p, (a * Ar[1] + b * Br[1]) / p, (a * Ar[2] + b * Br[2]) / p };

                        // Prescreen: a generous bound on this pair's potential anywhere. It only
                        // has to be safe; the real screening is on the merged gaussian below.
                        const double cc = fabs(scale * ca * cb) * wmax * K;
                        if (cc == 0.0) continue;
                        if (threshold > 0.0) {
                            const double dPA = sqrt((P[0] - Ar[0]) * (P[0] - Ar[0]) + (P[1] - Ar[1]) * (P[1] - Ar[1]) + (P[2] - Ar[2]) * (P[2] - Ar[2]));
                            const double dPB = sqrt((P[0] - Br[0]) * (P[0] - Br[0]) + (P[1] - Br[1]) * (P[1] - Br[1]) + (P[2] - Br[2]) * (P[2] - Br[2]));
                            const double sp  = 1.0 + sqrt(p);
                            double poly = (double)(na * nb);
                            for (int k = 0; k < la; ++k) poly *= (1.0 + dPA) * sp;
                            for (int k = 0; k < lb; ++k) poly *= (1.0 + dPB) * sp;
                            if (cc * poly * (2.0 * GTO_INT_PI / p) * gto_int_rmax[0] * 100.0 < 1.0e-6 * threshold) continue;
                        }

                        uint32_t s0 = site[site_off[sa] + pa];
                        uint32_t s1 = site[site_off[sb] + pb];
                        if (s0 > s1) { uint32_t t = s0; s0 = s1; s1 = t; }
                        const uint64_t key = gto_int_mix_key(((uint64_t)s0 << 32) | s1);

                        if (pass == 0) {
                            uint32_t* found = md_hashmap_get(&pair_map, key);
                            if (found) {
                                gauss[*found].L = MD_MAX(gauss[*found].L, (uint32_t)(la + lb));
                            } else {
                                gto_int_scratch_t g = { .P = { P[0], P[1], P[2] }, .p = p, .L = (uint32_t)(la + lb) };
                                md_hashmap_add(&pair_map, key, (uint32_t)md_array_size(gauss));
                                md_array_push(gauss, g, temp_alloc);
                            }
                            continue;
                        }

                        uint32_t* found = md_hashmap_get(&pair_map, key);
                        MD_ASSERT(found);
                        double* h = scratch_coeff + gauss[*found].coeff_offset;

                        gto_int_E_t Ex, Ey, Ez;
                        gto_int_hermite_E(Ex, la, lb, p, P[0] - Ar[0], P[0] - Br[0], exp(-mu * AB[0] * AB[0]));
                        gto_int_hermite_E(Ey, la, lb, p, P[1] - Ar[1], P[1] - Br[1], exp(-mu * AB[1] * AB[1]));
                        gto_int_hermite_E(Ez, la, lb, p, P[2] - Ar[2], P[2] - Br[2], exp(-mu * AB[2] * AB[2]));

                        const double pref = scale * ca * cb * 2.0 * GTO_INT_PI / p;
                        for (uint32_t ia_c = 0; ia_c < na; ++ia_c) {
                            const int ia = cart_ijk[A->l][ia_c][0], ja = cart_ijk[A->l][ia_c][1], ka = cart_ijk[A->l][ia_c][2];
                            const double fa = cart_norm[A->l][ia_c];
                            for (uint32_t ib_c = 0; ib_c < nb; ++ib_c) {
                                const double wab = w[ia_c][ib_c];
                                if (wab == 0.0) continue;
                                const int ib = cart_ijk[B->l][ib_c][0], jb = cart_ijk[B->l][ib_c][1], kb = cart_ijk[B->l][ib_c][2];
                                const double fb = cart_norm[B->l][ib_c];
                                const double wt = pref * wab * fa * fb;
                                for (int t = 0; t <= ia + ib; ++t) {
                                    const double wx = wt * Ex[ia][ib][t];
                                    for (int u = 0; u <= ja + jb; ++u) {
                                        const double wxy = wx * Ey[ja][jb][u];
                                        for (int v = 0; v <= ka + kb; ++v) {
                                            h[herm_idx(t, u, v)] += wxy * Ez[ka][kb][v];
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // Screen on the merged gaussians and sort by order (a counting sort, stable).
    {
        const size_t num = md_array_size(gauss);
        double*   bound = md_temp_alloc_array(temp, double, MD_MAX(num, 1));
        uint32_t  count[MD_GTO_INT_MAX_ORDER + 1] = {0};
        size_t    kept_coeffs = 0;
        if (!bound) goto done;

        for (size_t g = 0; g < num; ++g) {
            const double* h = scratch_coeff + gauss[g].coeff_offset;
            const double sp = sqrt(gauss[g].p);
            double B = 0.0;
            uint32_t i = 0;
            double pw = 1.0;   // p^(deg/2)
            for (uint32_t deg = 0; deg <= gauss[g].L; ++deg, pw *= sp) {
                const uint32_t n_deg = (deg + 1) * (deg + 2) / 2;
                for (uint32_t k = 0; k < n_deg; ++k, ++i) B += fabs(h[i]) * pw * gto_int_rmax[i];
            }
            bound[g] = B;
            if (B > 0.0 && B >= threshold) {
                count[gauss[g].L]++;
                kept_coeffs += md_gto_int_num_hermite(gauss[g].L);
            }
        }

        uint32_t num_kept = 0;
        out->order_offset[0] = 0;
        for (uint32_t L = 0; L <= MD_GTO_INT_MAX_ORDER; ++L) {
            out->order_offset[L + 1] = out->order_offset[L] + count[L];
            if (count[L]) out->max_order = L;
        }
        num_kept = out->order_offset[MD_GTO_INT_MAX_ORDER + 1];

        out->num_gaussians = num_kept;
        out->num_coeffs    = kept_coeffs;
        if (num_kept) {
            out->center       = md_alloc(alloc, sizeof(double) * 3 * num_kept);
            out->exponent     = md_alloc(alloc, sizeof(double) * num_kept);
            out->bound        = md_alloc(alloc, sizeof(double) * num_kept);
            out->coeff_offset = md_alloc(alloc, sizeof(uint32_t) * num_kept);
            out->coeff        = md_alloc(alloc, sizeof(double) * kept_coeffs);
            if (!out->center || !out->exponent || !out->bound || !out->coeff_offset || !out->coeff) goto done;

            // Coefficients are laid out in the sorted order too, so that those of order L are one
            // contiguous run and a gaussian's offset is implied by its index (the GPU relies on it).
            uint32_t next[MD_GTO_INT_MAX_ORDER + 1];
            size_t   coeff_next[MD_GTO_INT_MAX_ORDER + 1];
            size_t   run = 0;
            for (uint32_t L = 0; L <= MD_GTO_INT_MAX_ORDER; ++L) {
                next[L] = out->order_offset[L];
                coeff_next[L] = run;
                run += (size_t)count[L] * md_gto_int_num_hermite(L);
            }
            for (size_t g = 0; g < num; ++g) {
                if (!(bound[g] > 0.0 && bound[g] >= threshold)) continue;
                const uint32_t L = gauss[g].L;
                const uint32_t dst = next[L]++;
                const uint32_t nh = md_gto_int_num_hermite(L);
                out->center[dst * 3 + 0] = gauss[g].P[0];
                out->center[dst * 3 + 1] = gauss[g].P[1];
                out->center[dst * 3 + 2] = gauss[g].P[2];
                out->exponent[dst]       = gauss[g].p;
                out->bound[dst]          = bound[g];
                out->coeff_offset[dst]   = (uint32_t)coeff_next[L];
                md_memcpy(out->coeff + coeff_next[L], scratch_coeff + gauss[g].coeff_offset, sizeof(double) * nh);
                coeff_next[L] += nh;
            }
        }
    }
    result = true;

done:
    md_temp_end(temp);
    return result;
}

// The Gaussian charges of desc (md_gto_int_charges_desc_t), put ahead of the gaussians out already has: order 0, so
// that the order sorted layout holds with them first. h'_000 = (2 pi / p) q (p / pi)^(3/2), and the bound of an order 0
// gaussian, |h'_000| times the margin of the table's R_000 (gto_int_rmax[0]).
static bool gto_int_add_gaussian_charges(md_gto_int_charges_t* out, const md_gto_int_charges_desc_t* desc, md_allocator_i* alloc) {
    const size_t m = desc->num_gaussian_charges;
    if (!desc->gaussian_xyz || !desc->gaussian_charge || !desc->gaussian_exponent) {
        MD_LOG_ERROR("md_gto_int_charges_init: Gaussian charges given without positions, charges or exponents");
        return false;
    }
    for (size_t k = 0; k < m; ++k) {
        if (!(desc->gaussian_exponent[k] > 0.0)) {
            MD_LOG_ERROR("md_gto_int_charges_init: a Gaussian charge has exponent %g", desc->gaussian_exponent[k]);
            return false;
        }
    }
    const size_t stride = desc->gaussian_xyz_stride ? desc->gaussian_xyz_stride : sizeof(float) * 3;
    const size_t n_old = out->num_gaussians, c_old = out->num_coeffs;
    const size_t n = n_old + m, c = c_old + m;

    double*   center = md_alloc(alloc, sizeof(double) * 3 * n);
    double*   expo   = md_alloc(alloc, sizeof(double) * n);
    double*   bound  = md_alloc(alloc, sizeof(double) * n);
    uint32_t* offset = md_alloc(alloc, sizeof(uint32_t) * n);
    double*   coeff  = md_alloc(alloc, sizeof(double) * c);
    if (!center || !expo || !bound || !offset || !coeff) {
        if (center) md_free(alloc, center, sizeof(double) * 3 * n);
        if (expo)   md_free(alloc, expo,   sizeof(double) * n);
        if (bound)  md_free(alloc, bound,  sizeof(double) * n);
        if (offset) md_free(alloc, offset, sizeof(uint32_t) * n);
        if (coeff)  md_free(alloc, coeff,  sizeof(double) * c);
        return false;
    }
    for (size_t k = 0; k < m; ++k) {
        const float* x = gto_int_xyz(desc->gaussian_xyz, stride, k);
        const double p = desc->gaussian_exponent[k];
        center[k * 3 + 0] = x[0];
        center[k * 3 + 1] = x[1];
        center[k * 3 + 2] = x[2];
        expo[k]   = p;
        coeff[k]  = 2.0 * GTO_INT_PI / p * desc->gaussian_charge[k] * pow(p / GTO_INT_PI, 1.5);
        bound[k]  = fabs(coeff[k]) * gto_int_rmax[0];
        offset[k] = (uint32_t)k;
    }
    if (n_old) {
        md_memcpy(center + 3 * m, out->center, sizeof(double) * 3 * n_old);
        md_memcpy(expo + m, out->exponent, sizeof(double) * n_old);
        md_memcpy(bound + m, out->bound, sizeof(double) * n_old);
        for (size_t g = 0; g < n_old; ++g) offset[m + g] = out->coeff_offset[g] + (uint32_t)m;
        md_memcpy(coeff + m, out->coeff, sizeof(double) * c_old);
        md_free(alloc, out->center,       sizeof(double) * 3 * n_old);
        md_free(alloc, out->exponent,     sizeof(double) * n_old);
        md_free(alloc, out->bound,        sizeof(double) * n_old);
        md_free(alloc, out->coeff_offset, sizeof(uint32_t) * n_old);
        md_free(alloc, out->coeff,        sizeof(double) * c_old);
    }
    out->center = center;
    out->exponent = expo;
    out->bound = bound;
    out->coeff_offset = offset;
    out->coeff = coeff;
    out->num_gaussians = (uint32_t)n;
    out->num_coeffs = c;
    // order 0 grows by m, every later order starts m later
    for (uint32_t L = 1; L <= MD_GTO_INT_MAX_ORDER + 1; ++L) out->order_offset[L] += (uint32_t)m;
    return true;
}

static bool gto_int_any_nonzero(const double* v, size_t n) {
    for (size_t i = 0; i < n; ++i) {
        if (v[i] != 0.0) return true;
    }
    return false;
}

bool md_gto_int_charges_init(md_gto_int_charges_t* out, const md_gto_int_charges_desc_t* desc, md_allocator_i* alloc) {
    MD_ASSERT(out);
    MD_ASSERT(alloc);
    if (!desc) {
        return false;
    }
    md_memset(out, 0, sizeof(*out));

    const bool has_density = desc->basis && desc->dmat && desc->basis->num_shells > 0;
    if (has_density) {
        if (!desc->atom_xyz) {
            MD_LOG_ERROR("md_gto_int_charges_init: a density was given without atom positions");
            return false;
        }
        if (!gto_int_build_gaussians(out, desc, alloc)) {
            md_gto_int_charges_free(out, alloc);
            return false;
        }
    }
    if (desc->num_gaussian_charges > 0 && !gto_int_add_gaussian_charges(out, desc, alloc)) {
        md_gto_int_charges_free(out, alloc);
        return false;
    }
    if (out->num_gaussians > 0) {
        out->boys_table = md_alloc(alloc, sizeof(double) * GTO_INT_BOYS_TAB_SIZE);
        if (!out->boys_table) {
            md_gto_int_charges_free(out, alloc);
            return false;
        }
        gto_int_boys_table_fill(out->boys_table);
    }

    if (desc->num_points > 0) {
        if (!desc->point_xyz || !desc->point_charge) {
            MD_LOG_ERROR("md_gto_int_charges_init: num_points given without positions or charges");
            md_gto_int_charges_free(out, alloc);
            return false;
        }
        const size_t stride = desc->point_xyz_stride ? desc->point_xyz_stride : sizeof(float) * 3;
        out->point_xyz    = md_alloc(alloc, sizeof(double) * 3 * desc->num_points);
        out->point_charge = md_alloc(alloc, sizeof(double) * desc->num_points);
        if (!out->point_xyz || !out->point_charge) {
            md_gto_int_charges_free(out, alloc);
            return false;
        }
        for (size_t i = 0; i < desc->num_points; ++i) {
            const float* x = gto_int_xyz(desc->point_xyz, stride, i);
            out->point_xyz[i * 3 + 0] = x[0];
            out->point_xyz[i * 3 + 1] = x[1];
            out->point_xyz[i * 3 + 2] = x[2];
            out->point_charge[i] = desc->point_charge[i];
        }
        out->num_points = (uint32_t)desc->num_points;

        // The higher multipoles only when some point has one: the common case, nuclei, then costs
        // nothing more to evaluate
        if (desc->point_dipole && gto_int_any_nonzero(desc->point_dipole, desc->num_points * 3)) {
            out->point_dipole = md_alloc(alloc, sizeof(double) * 3 * desc->num_points);
            if (!out->point_dipole) {
                md_gto_int_charges_free(out, alloc);
                return false;
            }
            md_memcpy(out->point_dipole, desc->point_dipole, sizeof(double) * 3 * desc->num_points);
        }
        if (desc->point_quadrupole && gto_int_any_nonzero(desc->point_quadrupole, desc->num_points * 6)) {
            out->point_quadrupole = md_alloc(alloc, sizeof(double) * 6 * desc->num_points);
            if (!out->point_quadrupole) {
                md_gto_int_charges_free(out, alloc);
                return false;
            }
            md_memcpy(out->point_quadrupole, desc->point_quadrupole, sizeof(double) * 6 * desc->num_points);
        }
    } else if (desc->point_dipole || desc->point_quadrupole) {
        MD_LOG_ERROR("md_gto_int_charges_init: point multipoles given without points");
        md_gto_int_charges_free(out, alloc);
        return false;
    }

    if (desc->far_field_theta > 0.0 && !gto_int_far_field_build(out, desc->far_field_theta, alloc)) {
        MD_LOG_ERROR("md_gto_int_charges_init: failed to build the far field");
        md_gto_int_charges_free(out, alloc);
        return false;
    }
    return true;
}

void md_gto_int_charges_free(md_gto_int_charges_t* q, md_allocator_i* alloc) {
    if (!q) return;
    MD_ASSERT(alloc);
    if (q->center)       md_free(alloc, q->center,       sizeof(double) * 3 * q->num_gaussians);
    if (q->exponent)     md_free(alloc, q->exponent,     sizeof(double) * q->num_gaussians);
    if (q->bound)        md_free(alloc, q->bound,        sizeof(double) * q->num_gaussians);
    if (q->coeff_offset) md_free(alloc, q->coeff_offset, sizeof(uint32_t) * q->num_gaussians);
    if (q->coeff)        md_free(alloc, q->coeff,        sizeof(double) * q->num_coeffs);
    if (q->point_xyz)    md_free(alloc, q->point_xyz,    sizeof(double) * 3 * q->num_points);
    if (q->point_charge) md_free(alloc, q->point_charge, sizeof(double) * q->num_points);
    if (q->point_dipole)     md_free(alloc, q->point_dipole,     sizeof(double) * 3 * q->num_points);
    if (q->point_quadrupole) md_free(alloc, q->point_quadrupole, sizeof(double) * 6 * q->num_points);
    if (q->boys_table)       md_free(alloc, q->boys_table,       sizeof(double) * GTO_INT_BOYS_TAB_SIZE);
    if (q->node)             md_free(alloc, q->node,             sizeof(md_gto_int_node_t) * q->num_nodes);
    if (q->node_multipole)   md_free(alloc, q->node_multipole,   sizeof(double) * md_gto_int_num_hermite(q->far_field_order) * q->num_nodes);
    if (q->item)             md_free(alloc, q->item,             sizeof(uint32_t) * ((size_t)q->num_gaussians + q->num_points));
    md_memset(q, 0, sizeof(*q));
}

// Work of one gaussian at one voxel, in recursion steps: the recursion itself (C(L+4,4) updates),
// the dot product, and a flat allowance for the setup and the Boys function.
static uint64_t gto_int_cost(uint32_t L) {
    return (uint64_t)((L + 1) * (L + 2) * (L + 3) * (L + 4) / 24) + md_gto_int_num_hermite(L) + 16;
}

// The far field's work at C in the same unit: the members of the leaves it opens, and a far node at
// the cost of a gaussian of the far field's order.
static uint64_t gto_int_far_work_at(const double C[3], const md_gto_int_charges_t* q) {
    const uint64_t far_cost = gto_int_cost(q->far_field_order);
    uint64_t w = 0;
    uint32_t stack[GTO_INT_FAR_STACK];
    int sp = 0;
    stack[sp++] = 0;
    while (sp > 0) {
        const md_gto_int_node_t* nd = q->node + stack[--sp];
        const double Y[3] = { nd->center[0] - C[0], nd->center[1] - C[1], nd->center[2] - C[2] };
        const double d = sqrt(Y[0] * Y[0] + Y[1] * Y[1] + Y[2] * Y[2]);
        if (d > 0.0 && d >= nd->far) {
            w += far_cost;
        } else if (nd->num_children == 0) {
            for (uint32_t i = nd->item_begin; i < nd->item_end; ++i) {
                const uint32_t it = q->item[i];
                w += it < q->num_gaussians ? gto_int_cost(gto_int_order_of_gaussian(q, it)) : 1;
            }
        } else {
            for (uint32_t c = 0; c < nd->num_children; ++c) stack[sp++] = nd->first_child + c;
        }
    }
    return w;
}

uint64_t md_gto_int_charges_work_per_point(const md_gto_int_charges_t* q) {
    if (!q) return 0;
    if (q->num_nodes) {
        // Not one number any more: it depends on where the point is. Sampled 3 bohr off members spread
        // over the whole distribution, which is about where a molecular surface is and the dear end.
        const uint32_t n = q->num_gaussians + q->num_points;
        const uint32_t num_samples = MD_MIN(n, 64u);
        uint64_t w = 0;
        for (uint32_t s = 0; s < num_samples; ++s) {
            const double* x = gto_int_item_xyz(q, q->item[(uint64_t)s * n / num_samples]);
            const double C[3] = { x[0] + 3.0, x[1], x[2] };
            w += gto_int_far_work_at(C, q);
        }
        return w / MD_MAX(num_samples, 1u);
    }
    // A point charge is a step; a dipole about as much again, a quadrupole about twice that
    uint64_t w = (uint64_t)q->num_points * (1 + (q->point_dipole ? 1 : 0) + (q->point_quadrupole ? 2 : 0));
    for (uint32_t L = 0; L <= MD_GTO_INT_MAX_ORDER; ++L) {
        w += (uint64_t)(q->order_offset[L + 1] - q->order_offset[L]) * gto_int_cost(L);
    }
    return w;
}

// Order of gaussian g, walking forward from the previous answer: gaussians are visited in order.
static inline uint32_t gto_int_order_of(const md_gto_int_charges_t* q, uint32_t g, uint32_t* L_hint) {
    uint32_t L = *L_hint;
    while (g >= q->order_offset[L + 1]) ++L;
    *L_hint = L;
    return L;
}

// ---------------------------------------------------------------------------
// Moments
// ---------------------------------------------------------------------------
// d^t/dP^t of int x^a exp(-p (x-P)^2) dx, divided by sqrt(pi/p), for a <= 2. Only Hermite terms of
// degree <= a contribute to a moment of order a, which is why moments are cheap.
static inline double gto_int_moment_1d(int a, int t, double P, double p) {
    switch (a) {
    case 0: return t == 0 ? 1.0 : 0.0;
    case 1: return t == 0 ? P : (t == 1 ? 1.0 : 0.0);
    case 2: return t == 0 ? P * P + 0.5 / p : (t == 1 ? 2.0 * P : (t == 2 ? 2.0 : 0.0));
    default: return 0.0;
    }
}

md_gto_int_moments_t md_gto_int_charges_moments(const md_gto_int_charges_t* q, const double origin[3]) {
    md_gto_int_moments_t m = {0};
    if (!q) return m;
    const double O[3] = { origin ? origin[0] : 0.0, origin ? origin[1] : 0.0, origin ? origin[2] : 0.0 };

    // (ax, ay, az) of the ten moments, in the order charge, dipole, second
    static const int mom[10][3] = {
        {0,0,0}, {1,0,0}, {0,1,0}, {0,0,1},
        {2,0,0}, {1,1,0}, {1,0,1}, {0,2,0}, {0,1,1}, {0,0,2},
    };
    double acc[10] = {0};

    uint32_t L_hint = 0;
    for (uint32_t g = 0; g < q->num_gaussians; ++g) {
        const double p = q->exponent[g];
        const double P[3] = { q->center[g * 3 + 0] - O[0], q->center[g * 3 + 1] - O[1], q->center[g * 3 + 2] - O[2] };
        // h' carries 2 pi / p; the density coefficient times (pi/p)^1.5 is h' * p/(2 pi) * (pi/p)^1.5
        const double norm = p / (2.0 * GTO_INT_PI) * pow(GTO_INT_PI / p, 1.5);
        const double* h = q->coeff + q->coeff_offset[g];
        const uint32_t L = gto_int_order_of(q, g, &L_hint);
        const uint32_t top = MD_MIN(L, 2u);
        uint32_t i = 0;
        for (uint32_t deg = 0; deg <= top; ++deg) {
            for (int t = (int)deg; t >= 0; --t) {
                for (int u = (int)deg - t; u >= 0; --u, ++i) {
                    const int v = (int)deg - t - u;
                    const double c = h[i] * norm;
                    for (int k = 0; k < 10; ++k) {
                        acc[k] += c * gto_int_moment_1d(mom[k][0], t, P[0], p)
                                    * gto_int_moment_1d(mom[k][1], u, P[1], p)
                                    * gto_int_moment_1d(mom[k][2], v, P[2], p);
                    }
                }
            }
        }
    }
    for (uint32_t k = 0; k < q->num_points; ++k) {
        const double c = q->point_charge[k];
        const double x = q->point_xyz[k * 3 + 0] - O[0];
        const double y = q->point_xyz[k * 3 + 1] - O[1];
        const double z = q->point_xyz[k * 3 + 2] - O[2];
        const double v[10] = { 1, x, y, z, x * x, x * y, x * z, y * y, y * z, z * z };
        for (int i = 0; i < 10; ++i) acc[i] += c * v[i];
        // A dipole mu at a = A - O adds mu to the dipole and mu_i a_j + a_i mu_j to the second
        // moment; a quadrupole adds itself to the second moment, and nothing below it
        if (q->point_dipole) {
            const double* mu = q->point_dipole + k * 3;
            acc[1] += mu[0]; acc[2] += mu[1]; acc[3] += mu[2];
            acc[4] += 2.0 * mu[0] * x;
            acc[5] += mu[0] * y + x * mu[1];
            acc[6] += mu[0] * z + x * mu[2];
            acc[7] += 2.0 * mu[1] * y;
            acc[8] += mu[1] * z + y * mu[2];
            acc[9] += 2.0 * mu[2] * z;
        }
        if (q->point_quadrupole) {
            const double* Q = q->point_quadrupole + k * 6;
            for (int i = 0; i < 6; ++i) acc[4 + i] += Q[i];
        }
    }

    m.charge = acc[0];
    for (int i = 0; i < 3; ++i) m.dipole[i] = acc[1 + i];
    for (int i = 0; i < 6; ++i) m.second[i] = acc[4 + i];
    return m;
}

// ---------------------------------------------------------------------------
// CPU evaluation
// ---------------------------------------------------------------------------

// The potential of the gaussians [beg, end), all of order L <= 2, with the recursion written out:
// these are the products of s and p shells and nearly all gaussians of a typical basis (95% for
// def2-SVP), and at that size the general recursion below is mostly bookkeeping. Called with a
// literal L, so that each order compiles to its own loop.
static inline double gto_int_potential_low_order(uint32_t L, uint32_t beg, uint32_t end, const double C[3], const md_gto_int_charges_t* q) {
    double V = 0.0;
    double F[3];
    for (uint32_t g = beg; g < end; ++g) {
        const double* P = q->center + g * 3;
        const double* h = q->coeff + q->coeff_offset[g];
        const double  p = q->exponent[g];
        const double  x = P[0] - C[0], y = P[1] - C[1], z = P[2] - C[2];
        gto_int_boys_eval(F, (int)L, p * (x * x + y * y + z * z), q->boys_table);
        // R_000 = F_0, R_t00 etc. with s1 = R^1_000 = -2p F_1 and s2 = R^2_000 = 4p^2 F_2
        double v = h[0] * F[0];
        if (L >= 1) {
            const double s1 = -2.0 * p * F[1];
            v += s1 * (h[1] * x + h[2] * y + h[3] * z);
            if (L >= 2) {
                const double s2 = 4.0 * p * p * F[2];
                v += h[4] * (x * x * s2 + s1) + h[5] * (x * y * s2) + h[6] * (x * z * s2)
                   + h[7] * (y * y * s2 + s1) + h[8] * (y * z * s2) + h[9] * (z * z * s2 + s1);
            }
        }
        V += v;
    }
    return V;
}

// One gaussian by the general recursion: the potential, and the field when E is given
static inline void gto_int_eval_gaussian(double* V, double* E, uint32_t g, uint32_t L, const double C[3], const md_gto_int_charges_t* q) {
    double R[GTO_INT_MAX_R];
    const double* P = q->center + g * 3;
    const double* h = q->coeff + q->coeff_offset[g];
    gto_int_hermite_R(R, (int)L + (E ? 1 : 0), q->exponent[g], P[0] - C[0], P[1] - C[1], P[2] - C[2], q->boys_table);

    uint32_t i = 0;
    double s = 0.0, ex = 0.0, ey = 0.0, ez = 0.0;
    for (int deg = 0; deg <= (int)L; ++deg) {
        for (int t = deg; t >= 0; --t) {
            for (int u = deg - t; u >= 0; --u, ++i) {
                const int v = deg - t - u;
                s += h[i] * R[i];
                if (E) {
                    // E = -grad_C V, and d/dC R_tuv(P - C) = -R_{t+1,u,v} etc.
                    ex += h[i] * R[herm_idx(t + 1, u, v)];
                    ey += h[i] * R[herm_idx(t, u + 1, v)];
                    ez += h[i] * R[herm_idx(t, u, v + 1)];
                }
            }
        }
    }
    *V += s;
    if (E) { E[0] += ex; E[1] += ey; E[2] += ez; }
}

// One point: its charge, and its dipole and quadrupole where the distribution has them
static inline void gto_int_eval_point_item(double* V, double* E, uint32_t k, const double C[3], const md_gto_int_charges_t* q) {
    const double d[3] = { C[0] - q->point_xyz[k * 3 + 0], C[1] - q->point_xyz[k * 3 + 1], C[2] - q->point_xyz[k * 3 + 2] };
    const double r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    if (r2 < 1.0e-20) return;
    const double inv_r = 1.0 / sqrt(r2);
    const double qr = q->point_charge[k] * inv_r;
    *V += qr;
    if (E) {
        const double qr3 = qr * inv_r * inv_r;
        E[0] += qr3 * d[0]; E[1] += qr3 * d[1]; E[2] += qr3 * d[2];
    }
    if (q->point_dipole || q->point_quadrupole) {
        const double inv_r2 = inv_r * inv_r;
        const double inv_r3 = inv_r2 * inv_r;
        const double inv_r5 = inv_r3 * inv_r2;
        if (q->point_dipole) {
            // V = mu.d / r^3,  E = 3 (mu.d) d / r^5 - mu / r^3
            const double* mu = q->point_dipole + k * 3;
            const double md = mu[0] * d[0] + mu[1] * d[1] + mu[2] * d[2];
            *V += md * inv_r3;
            if (E) {
                const double a = 3.0 * md * inv_r5;
                E[0] += a * d[0] - mu[0] * inv_r3;
                E[1] += a * d[1] - mu[1] * inv_r3;
                E[2] += a * d[2] - mu[2] * inv_r3;
            }
        }
        if (q->point_quadrupole) {
            // V = (3 d.Q.d - r^2 tr Q) / (2 r^5),
            // E = 15/2 (d.Q.d) d / r^7 - 3 Q.d / r^5 - 3/2 tr(Q) d / r^5
            const double* Q = q->point_quadrupole + k * 6;   // xx xy xz yy yz zz
            const double Qd[3] = {
                Q[0] * d[0] + Q[1] * d[1] + Q[2] * d[2],
                Q[1] * d[0] + Q[3] * d[1] + Q[4] * d[2],
                Q[2] * d[0] + Q[4] * d[1] + Q[5] * d[2],
            };
            const double dQd = d[0] * Qd[0] + d[1] * Qd[1] + d[2] * Qd[2];
            const double tr  = Q[0] + Q[3] + Q[5];
            *V += 0.5 * (3.0 * dQd - r2 * tr) * inv_r5;
            if (E) {
                const double a = 7.5 * dQd * inv_r5 * inv_r2 - 1.5 * tr * inv_r5;
                E[0] += a * d[0] - 3.0 * Qd[0] * inv_r5;
                E[1] += a * d[1] - 3.0 * Qd[1] * inv_r5;
                E[2] += a * d[2] - 3.0 * Qd[2] * inv_r5;
            }
        }
    }
}

// Through the far field: from the root down, a node is taken whole by its multipoles where the
// criterion of md_gto_int_charges_desc_t::far_field_theta holds at C, and a leaf where it does not
// is evaluated member by member.
static double gto_int_eval_point_far(double field[3], const double C[3], const md_gto_int_charges_t* q) {
    const uint32_t K  = q->far_field_order;
    const uint32_t nh = md_gto_int_num_hermite(K);
    double V = 0.0;
    double E[3] = {0, 0, 0};
    double* Ep = field ? E : NULL;
    double T[GTO_INT_MAX_R];

    uint32_t stack[GTO_INT_FAR_STACK];
    int sp = 0;
    stack[sp++] = 0;
    while (sp > 0) {
        const uint32_t ni = stack[--sp];
        const md_gto_int_node_t* nd = q->node + ni;
        const double Y[3] = { nd->center[0] - C[0], nd->center[1] - C[1], nd->center[2] - C[2] };
        const double d = sqrt(Y[0] * Y[0] + Y[1] * Y[1] + Y[2] * Y[2]);
        if (d > 0.0 && d >= nd->far) {
            const double* M = q->node_multipole + (size_t)ni * nh;
            gto_int_coulomb_T(T, (int)K + (field ? 1 : 0), Y[0], Y[1], Y[2]);
            double s = 0.0, ex = 0.0, ey = 0.0, ez = 0.0;
            uint32_t i = 0;
            for (int deg = 0; deg <= (int)K; ++deg) {
                for (int t = deg; t >= 0; --t) {
                    for (int u = deg - t; u >= 0; --u, ++i) {
                        s += M[i] * T[i];
                        if (field) {
                            // V = sum M_k T_k(O - C): E = -grad_C V = sum M_k T_{k+e}
                            const int v = deg - t - u;
                            ex += M[i] * T[herm_idx(t + 1, u, v)];
                            ey += M[i] * T[herm_idx(t, u + 1, v)];
                            ez += M[i] * T[herm_idx(t, u, v + 1)];
                        }
                    }
                }
            }
            V += s;
            E[0] += ex; E[1] += ey; E[2] += ez;
        } else if (nd->num_children == 0) {
            for (uint32_t i = nd->item_begin; i < nd->item_end; ++i) {
                const uint32_t it = q->item[i];
                if (it < q->num_gaussians) {
                    const uint32_t L = gto_int_order_of_gaussian(q, it);
                    if (!field && L <= 2) {
                        // the written out orders, as in gto_int_eval_point
                        V += L == 0 ? gto_int_potential_low_order(0, it, it + 1, C, q)
                           : L == 1 ? gto_int_potential_low_order(1, it, it + 1, C, q)
                           :          gto_int_potential_low_order(2, it, it + 1, C, q);
                    } else {
                        gto_int_eval_gaussian(&V, Ep, it, L, C, q);
                    }
                } else {
                    gto_int_eval_point_item(&V, Ep, it - q->num_gaussians, C, q);
                }
            }
        } else {
            MD_ASSERT(sp + (int)nd->num_children <= GTO_INT_FAR_STACK);
            for (uint32_t c = 0; c < nd->num_children; ++c) stack[sp++] = nd->first_child + c;
        }
    }

    if (field) { field[0] = E[0]; field[1] = E[1]; field[2] = E[2]; }
    return V;
}

static double gto_int_eval_point(double field[3], const double C[3], const md_gto_int_charges_t* q) {
    if (q->num_nodes) {
        return gto_int_eval_point_far(field, C, q);
    }
    double V = 0.0;
    double E[3] = {0, 0, 0};
    double* Ep = field ? E : NULL;

    // The potential alone of orders 0..2 written out, everything else by the general recursion
    uint32_t g_first = 0;
    if (!field) {
        V += gto_int_potential_low_order(0, q->order_offset[0], q->order_offset[1], C, q);
        V += gto_int_potential_low_order(1, q->order_offset[1], q->order_offset[2], C, q);
        V += gto_int_potential_low_order(2, q->order_offset[2], q->order_offset[3], C, q);
        g_first = q->order_offset[3];
    }

    uint32_t L = 0;
    for (uint32_t g = g_first; g < q->num_gaussians; ++g) {
        gto_int_order_of(q, g, &L);
        gto_int_eval_gaussian(&V, Ep, g, L, C, q);
    }
    for (uint32_t k = 0; k < q->num_points; ++k) {
        gto_int_eval_point_item(&V, Ep, k, C, q);
    }

    if (field) { field[0] = E[0]; field[1] = E[1]; field[2] = E[2]; }
    return V;
}

void md_gto_int_potential_xyz(double* out_potential, double* out_field, const float* xyz, size_t num_xyz, size_t xyz_stride,
                              const md_gto_int_charges_t* charges) {
    MD_ASSERT(out_potential);
    MD_ASSERT(xyz);
    MD_ASSERT(charges);
    const size_t stride = xyz_stride ? xyz_stride : sizeof(float) * 3;
    for (size_t i = 0; i < num_xyz; ++i) {
        const float* x = gto_int_xyz(xyz, stride, i);
        const double C[3] = { x[0], x[1], x[2] };
        out_potential[i] = gto_int_eval_point(out_field ? out_field + i * 3 : NULL, C, charges);
    }
}

void md_gto_int_potential_grid_sub(float* out_values, const md_grid_t* grid, const float sample_offset[3],
                                   const int idx_off[3], const int idx_len[3], const md_gto_int_charges_t* charges) {
    MD_ASSERT(out_values);
    MD_ASSERT(grid);
    MD_ASSERT(charges);
    const double so[3] = { sample_offset ? sample_offset[0] : 0.0, sample_offset ? sample_offset[1] : 0.0, sample_offset ? sample_offset[2] : 0.0 };

    for (int k = idx_off[2]; k < idx_off[2] + idx_len[2]; ++k) {
        for (int j = idx_off[1]; j < idx_off[1] + idx_len[1]; ++j) {
            for (int i = idx_off[0]; i < idx_off[0] + idx_len[0]; ++i) {
                const double l[3] = { (i + so[0]) * grid->spacing.elem[0], (j + so[1]) * grid->spacing.elem[1], (k + so[2]) * grid->spacing.elem[2] };
                double C[3];
                for (int a = 0; a < 3; ++a) {
                    // orientation columns are the grid axes in world space
                    C[a] = grid->origin.elem[a] + grid->orientation.elem[0][a] * l[0] + grid->orientation.elem[1][a] * l[1] + grid->orientation.elem[2][a] * l[2];
                }
                const size_t idx = ((size_t)k * grid->dim[1] + j) * grid->dim[0] + i;
                out_values[idx] = (float)gto_int_eval_point(NULL, C, charges);
            }
        }
    }
}

void md_gto_int_potential_grid(float* out_values, const md_grid_t* grid, const float sample_offset[3], const md_gto_int_charges_t* charges) {
    const int off[3] = {0, 0, 0};
    md_gto_int_potential_grid_sub(out_values, grid, sample_offset, off, grid->dim, charges);
}

// ---------------------------------------------------------------------------
// Bounds over a box
// ---------------------------------------------------------------------------
// Intervals, without directed rounding: the results are widened by a relative margin instead (see
// md_gto_int.h).
typedef struct { double lo, hi; } gto_int_iv_t;

static inline gto_int_iv_t gto_int_iv(double lo, double hi) { gto_int_iv_t r = { lo, hi }; return r; }
static inline gto_int_iv_t gto_int_iv_add(gto_int_iv_t a, gto_int_iv_t b) { return gto_int_iv(a.lo + b.lo, a.hi + b.hi); }
static inline gto_int_iv_t gto_int_iv_scale(gto_int_iv_t a, double s) { return s >= 0 ? gto_int_iv(a.lo * s, a.hi * s) : gto_int_iv(a.hi * s, a.lo * s); }
static inline gto_int_iv_t gto_int_iv_mul(gto_int_iv_t a, gto_int_iv_t b) {
    const double p0 = a.lo * b.lo, p1 = a.lo * b.hi, p2 = a.hi * b.lo, p3 = a.hi * b.hi;
    return gto_int_iv(MD_MIN(MD_MIN(p0, p1), MD_MIN(p2, p3)), MD_MAX(MD_MAX(p0, p1), MD_MAX(p2, p3)));
}
static inline gto_int_iv_t gto_int_iv_sqr(gto_int_iv_t a) {
    const double l2 = a.lo * a.lo, h2 = a.hi * a.hi;
    if (a.lo <= 0.0 && a.hi >= 0.0) return gto_int_iv(0.0, MD_MAX(l2, h2));
    return gto_int_iv(MD_MIN(l2, h2), MD_MAX(l2, h2));
}
static inline double gto_int_iv_mag(gto_int_iv_t a) { return MD_MAX(fabs(a.lo), fabs(a.hi)); }

#define GTO_INT_BOX_ORDER (MD_GTO_INT_MAX_ORDER + 3)
#define GTO_INT_BOX_R     (((GTO_INT_BOX_ORDER + 1) * (GTO_INT_BOX_ORDER + 2) * (GTO_INT_BOX_ORDER + 3)) / 6)

// gto_int_hermite_recurse over intervals: R_tuv for every X in the box x, y, z
static void gto_int_hermite_recurse_iv(gto_int_iv_t* R, int L, const gto_int_iv_t* base, gto_int_iv_t x, gto_int_iv_t y, gto_int_iv_t z) {
    gto_int_iv_t buf[2][GTO_INT_BOX_R];
    gto_int_iv_t* cur = buf[0];
    gto_int_iv_t* nxt = buf[1];
    nxt[0] = base[L];
    for (int lvl = L - 1; lvl >= 0; --lvl) {
        cur[0] = base[lvl];
        const int top = L - lvl;
        uint32_t i = 1;
        for (int deg = 1; deg <= top; ++deg) {
            for (int t = deg; t >= 0; --t) {
                for (int u = deg - t; u >= 0; --u, ++i) {
                    const int v = deg - t - u;
                    gto_int_iv_t r;
                    if (t > 0) {
                        r = gto_int_iv_mul(x, nxt[herm_idx(t - 1, u, v)]);
                        if (t > 1) r = gto_int_iv_add(r, gto_int_iv_scale(nxt[herm_idx(t - 2, u, v)], t - 1));
                    } else if (u > 0) {
                        r = gto_int_iv_mul(y, nxt[herm_idx(t, u - 1, v)]);
                        if (u > 1) r = gto_int_iv_add(r, gto_int_iv_scale(nxt[herm_idx(t, u - 2, v)], u - 1));
                    } else {
                        r = gto_int_iv_mul(z, nxt[herm_idx(t, u, v - 1)]);
                        if (v > 1) r = gto_int_iv_add(r, gto_int_iv_scale(nxt[herm_idx(t, u, v - 2)], v - 1));
                    }
                    cur[i] = r;
                }
            }
        }
        gto_int_iv_t* tmp = cur; cur = nxt; nxt = tmp;
    }
    md_memcpy(R, nxt, sizeof(gto_int_iv_t) * md_gto_int_num_hermite((uint32_t)L));
}

// |X|^2 over the box X = P - C, C in [lo, hi]
static inline gto_int_iv_t gto_int_box_dist2(const double P[3], const double lo[3], const double hi[3], gto_int_iv_t X[3]) {
    gto_int_iv_t d2 = gto_int_iv(0.0, 0.0);
    for (int a = 0; a < 3; ++a) {
        X[a] = gto_int_iv(P[a] - hi[a], P[a] - lo[a]);
        d2 = gto_int_iv_add(d2, gto_int_iv_sqr(X[a]));
    }
    return d2;
}

// The derivatives of order k (2 or 3) of the potential with respect to C, every C in the box: out[i]
// for the i-th of gto_int_deriv_e[k] (xx xy xz yy yz zz; xxx xxy xxz xyy xyz xzz yyy yyz yzz zzz).
// A box of no extent (lo == hi) gives them at a point, exactly but for rounding. False where the box
// holds a point charge, or the points carry dipoles or quadrupoles.
static const int gto_int_deriv_n[4] = { 0, 0, 6, 10 };
static const int gto_int_deriv_e[4][10][3] = {
    {{0}}, {{0}},
    { {2,0,0}, {1,1,0}, {1,0,1}, {0,2,0}, {0,1,1}, {0,0,2} },
    { {3,0,0}, {2,1,0}, {2,0,1}, {1,2,0}, {1,1,1}, {1,0,2}, {0,3,0}, {0,2,1}, {0,1,2}, {0,0,3} },
};

static bool gto_int_derivs_box(gto_int_iv_t* out, int k, const double lo[3], const double hi[3], const md_gto_int_charges_t* q) {
    const int nd = gto_int_deriv_n[k];
    double mag[10] = {0};    // of the terms, for the rounding margin
    for (int m = 0; m < nd; ++m) out[m] = gto_int_iv(0.0, 0.0);

    // Points: the derivatives of c / |d|, d = C - A
    if (q->num_points && (q->point_dipole || q->point_quadrupole)) return false;
    for (uint32_t pi = 0; pi < q->num_points; ++pi) {
        const double* A = q->point_xyz + 3 * pi;
        gto_int_iv_t d[3], d2[3];
        gto_int_iv_t r2 = gto_int_iv(0.0, 0.0);
        for (int a = 0; a < 3; ++a) {
            d[a] = gto_int_iv(lo[a] - A[a], hi[a] - A[a]);
            d2[a] = gto_int_iv_sqr(d[a]);
            r2 = gto_int_iv_add(r2, d2[a]);
        }
        if (r2.lo <= 1.0e-20) return false;     // the box holds the charge
        const double c = q->point_charge[pi];
        if (k == 2) {
            // (3 d_a d_b - r^2 delta_ab) / r^5, the diagonal as 2 d_a^2 - d_b^2 - d_c^2: no interval twice
            const gto_int_iv_t inv_r5 = gto_int_iv(pow(r2.hi, -2.5), pow(r2.lo, -2.5));
            for (int m = 0; m < nd; ++m) {
                const int* e = gto_int_deriv_e[2][m];
                gto_int_iv_t num;
                int a = -1, b = -1;
                for (int x = 0; x < 3; ++x) for (int y = 0; y < e[x]; ++y) { if (a < 0) a = x; else b = x; }
                if (a == b) {
                    const int b1 = (a + 1) % 3, b2 = (a + 2) % 3;
                    num = gto_int_iv_add(gto_int_iv_scale(d2[a], 2.0), gto_int_iv_scale(gto_int_iv_add(d2[b1], d2[b2]), -1.0));
                } else {
                    num = gto_int_iv_scale(gto_int_iv_mul(d[a], d[b]), 3.0);
                }
                const gto_int_iv_t t = gto_int_iv_scale(gto_int_iv_mul(num, inv_r5), c);
                out[m] = gto_int_iv_add(out[m], t);
                mag[m] += gto_int_iv_mag(t);
            }
        } else {
            // -15 d_a d_b d_c / r^7 + 3 (delta_ab d_c + delta_ac d_b + delta_bc d_a) / r^5
            const gto_int_iv_t inv_r5 = gto_int_iv(pow(r2.hi, -2.5), pow(r2.lo, -2.5));
            const gto_int_iv_t inv_r7 = gto_int_iv(pow(r2.hi, -3.5), pow(r2.lo, -3.5));
            for (int m = 0; m < nd; ++m) {
                const int* e = gto_int_deriv_e[3][m];
                int ix[3], n = 0;
                for (int x = 0; x < 3; ++x) for (int y = 0; y < e[x]; ++y) ix[n++] = x;
                gto_int_iv_t prod;
                if (e[0] == 3 || e[1] == 3 || e[2] == 3) {
                    prod = gto_int_iv_mul(d2[ix[0]], d[ix[0]]);
                } else if (e[ix[0]] == 2 || e[ix[2]] == 2) {
                    const int sq = e[ix[0]] == 2 ? ix[0] : ix[2];
                    const int o  = e[ix[0]] == 2 ? ix[2] : ix[0];
                    prod = gto_int_iv_mul(d2[sq], d[o]);
                } else {
                    prod = gto_int_iv_mul(gto_int_iv_mul(d[0], d[1]), d[2]);
                }
                gto_int_iv_t t = gto_int_iv_scale(gto_int_iv_mul(prod, inv_r7), -15.0);
                // the deltas: each pair of equal indices contributes 3 d_other / r^5
                gto_int_iv_t dl = gto_int_iv(0.0, 0.0);
                if (ix[0] == ix[1]) dl = gto_int_iv_add(dl, d[ix[2]]);
                if (ix[0] == ix[2]) dl = gto_int_iv_add(dl, d[ix[1]]);
                if (ix[1] == ix[2]) dl = gto_int_iv_add(dl, d[ix[0]]);
                t = gto_int_iv_add(t, gto_int_iv_scale(gto_int_iv_mul(dl, inv_r5), 3.0));
                t = gto_int_iv_scale(t, c);
                out[m] = gto_int_iv_add(out[m], t);
                mag[m] += gto_int_iv_mag(t);
            }
        }
    }

    // Gaussians: d^k/dC^k R_tuv(P - C) = (-1)^k R_{tuv + e}, R enclosed by the recursion over the box from
    // F_n(T) in [F_n(T_max), F_n(T_min)] (F_n decreases with T), and by its maximum over all space
    // (gto_int_rmax) where that is tighter, as it is near the centre
    const double sign = (k & 1) ? -1.0 : 1.0;
    uint32_t L = 0;
    for (uint32_t g = 0; g < q->num_gaussians; ++g) {
        gto_int_order_of(q, g, &L);
        const int Lh = (int)L + k;
        const double* P = q->center + 3 * g;
        const double  p = q->exponent[g];
        const double* h = q->coeff + q->coeff_offset[g];
        gto_int_iv_t X[3];
        const gto_int_iv_t d2 = gto_int_box_dist2(P, lo, hi, X);
        double Flo[GTO_INT_BOX_ORDER + 1], Fhi[GTO_INT_BOX_ORDER + 1];
        // the table reaches GTO_INT_MAX_R_ORDER (to 1e-15 relative, inside the margin)
        const double* tab = Lh <= GTO_INT_MAX_R_ORDER ? q->boys_table : NULL;
        gto_int_boys_eval(Flo, Lh, p * d2.hi, tab);
        if (d2.lo == d2.hi) md_memcpy(Fhi, Flo, sizeof(double) * (Lh + 1));
        else gto_int_boys_eval(Fhi, Lh, p * d2.lo, tab);
        gto_int_iv_t base[GTO_INT_BOX_ORDER + 1];
        double s = 1.0;
        for (int n = 0; n <= Lh; ++n) {
            base[n] = gto_int_iv_scale(gto_int_iv(Flo[n], Fhi[n]), s);
            s *= -2.0 * p;
        }
        gto_int_iv_t R[GTO_INT_BOX_R];
        gto_int_hermite_recurse_iv(R, Lh, base, X[0], X[1], X[2]);

        uint32_t i = 0;
        double sp = pow(p, 0.5 * k);   // p^((deg + k) / 2)
        for (int deg = 0; deg <= (int)L; ++deg, sp *= sqrt(p)) {
            for (int t = deg; t >= 0; --t) {
                for (int u = deg - t; u >= 0; --u, ++i) {
                    const int v = deg - t - u;
                    if (h[i] == 0.0) continue;
                    for (int m = 0; m < nd; ++m) {
                        const int* e = gto_int_deriv_e[k][m];
                        const uint32_t j = herm_idx(t + e[0], u + e[1], v + e[2]);
                        gto_int_iv_t r = R[j];
                        if (j < GTO_INT_MAX_H) {
                            const double rm = sp * gto_int_rmax[j];
                            r = gto_int_iv(MD_MAX(r.lo, -rm), MD_MIN(r.hi, rm));
                        }
                        const gto_int_iv_t term = gto_int_iv_scale(r, sign * h[i]);
                        out[m] = gto_int_iv_add(out[m], term);
                        mag[m] += gto_int_iv_mag(term);
                    }
                }
            }
        }
    }
    for (int m = 0; m < nd; ++m) {
        const double eps = 1.0e-12 * mag[m] + 1.0e-300;
        out[m] = gto_int_iv(out[m].lo - eps, out[m].hi + eps);
    }
    return true;
}

bool md_gto_int_hessian_box(double out_lo[6], double out_hi[6], const double lo[3], const double hi[3], const md_gto_int_charges_t* q) {
    MD_ASSERT(out_lo && out_hi && lo && hi && q);
    gto_int_iv_t H[6];
    if (!gto_int_derivs_box(H, 2, lo, hi, q)) return false;
    for (int m = 0; m < 6; ++m) { out_lo[m] = H[m].lo; out_hi[m] = H[m].hi; }
    return true;
}

// Third order: V(c), grad V(c) and the Hessian at c exact, the third derivatives enclosed over the box
bool md_gto_int_potential_box3(double* out_lo, double* out_hi, const double lo[3], const double hi[3], const md_gto_int_charges_t* q) {
    MD_ASSERT(out_lo && out_hi && lo && hi && q);
    const double c[3] = { 0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2]) };
    gto_int_iv_t T[10], Hc[6];
    if (!gto_int_derivs_box(T, 3, lo, hi, q)) return false;
    if (!gto_int_derivs_box(Hc, 2, c, c, q)) return false;
    double E[3];
    const double V = gto_int_eval_point(E, c, q);
    gto_int_iv_t d[3], d2[3];
    gto_int_iv_t r = gto_int_iv(V, V);
    for (int a = 0; a < 3; ++a) {
        d[a] = gto_int_iv(lo[a] - c[a], hi[a] - c[a]);
        d2[a] = gto_int_iv_sqr(d[a]);
        r = gto_int_iv_add(r, gto_int_iv_scale(d[a], -E[a]));
    }
    // 1/2 d^T H(c) d, its multiplicities 1 (aa) and 2 (ab) over the 1/2
    for (int m = 0; m < 6; ++m) {
        const int* e = gto_int_deriv_e[2][m];
        gto_int_iv_t prod = gto_int_iv(1.0, 1.0);
        double mult = 0.5;
        for (int a = 0; a < 3; ++a) {
            if (e[a] == 2) prod = gto_int_iv_mul(prod, d2[a]);
            else if (e[a] == 1) { prod = gto_int_iv_mul(prod, d[a]); mult = 1.0; }
        }
        r = gto_int_iv_add(r, gto_int_iv_scale(gto_int_iv_mul(gto_int_iv(0.5 * (Hc[m].lo + Hc[m].hi), 0.5 * (Hc[m].lo + Hc[m].hi)), prod), mult));
        // the centre's Hessian is a point: its rounding margin
        r = gto_int_iv_add(r, gto_int_iv_scale(gto_int_iv_mul(gto_int_iv(-0.5 * (Hc[m].hi - Hc[m].lo), 0.5 * (Hc[m].hi - Hc[m].lo)), prod), mult));
    }
    // 1/6 sum T_abc d_a d_b d_c: multiplicities 1 (aaa), 3 (aab), 6 (abc)
    for (int m = 0; m < 10; ++m) {
        const int* e = gto_int_deriv_e[3][m];
        gto_int_iv_t prod = gto_int_iv(1.0, 1.0);
        int distinct = 0;
        for (int a = 0; a < 3; ++a) {
            if (e[a] == 3) prod = gto_int_iv_mul(prod, gto_int_iv_mul(d2[a], d[a]));
            else if (e[a] == 2) prod = gto_int_iv_mul(prod, d2[a]);
            else if (e[a] == 1) prod = gto_int_iv_mul(prod, d[a]);
            distinct += e[a] > 0;
        }
        const double mult = distinct == 1 ? 1.0 / 6.0 : distinct == 2 ? 0.5 : 1.0;
        r = gto_int_iv_add(r, gto_int_iv_scale(gto_int_iv_mul(T[m], prod), mult));
    }
    const double eps = 1.0e-12 * (fabs(V) + 1.0) + 1.0e-12 * (fabs(E[0]) + fabs(E[1]) + fabs(E[2]));
    *out_lo = r.lo - eps;
    *out_hi = r.hi + eps;
    return true;
}

bool md_gto_int_potential_box(double* out_lo, double* out_hi, const double lo[3], const double hi[3], const double* hessian_lo, const double* hessian_hi,
                              const md_gto_int_charges_t* q) {
    MD_ASSERT(out_lo && out_hi && lo && hi && q);
    double Hlo[6], Hhi[6];
    if (hessian_lo && hessian_hi) {
        md_memcpy(Hlo, hessian_lo, sizeof(Hlo));
        md_memcpy(Hhi, hessian_hi, sizeof(Hhi));
    } else if (!md_gto_int_hessian_box(Hlo, Hhi, lo, hi, q)) {
        return false;
    }
    const double c[3] = { 0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2]) };
    double E[3];
    const double V = gto_int_eval_point(E, c, q);
    gto_int_iv_t d[3], d2[3];
    gto_int_iv_t r = gto_int_iv(V, V);
    for (int a = 0; a < 3; ++a) {
        d[a] = gto_int_iv(lo[a] - c[a], hi[a] - c[a]);
        d2[a] = gto_int_iv_sqr(d[a]);
        // grad V = -E: the linear term's range over the box, exact
        r = gto_int_iv_add(r, gto_int_iv_scale(d[a], -E[a]));
    }
    // 1/2 d^T H d = 1/2 sum_a H_aa d_a^2 + sum_{a<b} H_ab d_a d_b
    static const int ab[6][2] = { {0, 0}, {0, 1}, {0, 2}, {1, 1}, {1, 2}, {2, 2} };
    for (int m = 0; m < 6; ++m) {
        const int a = ab[m][0], b = ab[m][1];
        const gto_int_iv_t Hm = gto_int_iv(Hlo[m], Hhi[m]);
        if (a == b) r = gto_int_iv_add(r, gto_int_iv_scale(gto_int_iv_mul(Hm, d2[a]), 0.5));
        else        r = gto_int_iv_add(r, gto_int_iv_mul(Hm, gto_int_iv_mul(d[a], d[b])));
    }
    // the centre's value is as exact as the point evaluator: a relative 1e-12 of the field's scale
    const double eps = 1.0e-12 * (fabs(V) + 1.0) + 1.0e-12 * (fabs(E[0]) + fabs(E[1]) + fabs(E[2]));
    *out_lo = r.lo - eps;
    *out_hi = r.hi + eps;
    return true;
}

// ---------------------------------------------------------------------------
// GPU
// ---------------------------------------------------------------------------
#if MD_ENABLE_GPU

#include <eval_gto_int_potential_shaders.inl>
#include <eval_gto_int_potential_xyz_shaders.inl>
#include <eval_gto_int_potential_far_shaders.inl>

// Must match eval_gto_int_potential.slang.
#define GTO_INT_BOYS_DT    0.1
#define GTO_INT_BOYS_TMAX  30.0
#define GTO_INT_BOYS_NN    16
#define GTO_INT_BOYS_ROWS  ((int)(GTO_INT_BOYS_TMAX / GTO_INT_BOYS_DT) + 2)

// Largest slab of voxels evaluated at once; its fixed point accumulator is 8 bytes per voxel.
#define GTO_INT_MAX_SLAB_VOXELS (1u << 21)
#define GTO_INT_DEFAULT_WORK    ((uint64_t)1 << 31)

// Short dispatches are not enough. On a GTX 1060 under Windows, the far field over a protein's surface
// band lost the device (VK_ERROR_DEVICE_LOST) about 2 s into a single submission of ~2000 dispatches,
// each well within the work budget: the watchdog (TDR) times what it is handed, and that was the
// submission. So the launches also submit what they have issued each time it adds up to this many
// dispatch budgets, as many short submissions that the OS can schedule the display's work between.
#define GTO_INT_SUBMIT_DISPATCHES 4

typedef struct {
    md_gpu_stream_t stream;
    uint64_t pending;       // work issued since the last submission
    uint64_t limit;
    uint32_t dispatches;
    uint32_t submissions;
} gto_int_pacer_t;

static gto_int_pacer_t gto_int_pacer(md_gpu_stream_t stream, uint64_t budget) {
    return (gto_int_pacer_t){ .stream = stream, .limit = budget * GTO_INT_SUBMIT_DISPATCHES };
}

// A dispatch of about 'work' has been issued. True when what is pending makes a submission: the
// caller submits it.
static bool gto_int_pace(gto_int_pacer_t* p, uint64_t work) {
    p->dispatches += 1;
    p->pending += work;
    if (p->pending < p->limit) return false;
    p->pending = 0;
    return true;
}

/* Mirrors RootArgs in eval_gto_int_potential.slang. */
typedef struct {
    md_gpu_float4x4 index_to_world;
    md_gpu_uint4    box_off;
    md_gpu_uint4    box_dim;
    uint32_t        first;
    uint32_t        count;
    uint32_t        coeff_first;
    uint32_t        num_points;
    uint32_t        operation;
    uint32_t        _pad0;
    uint32_t        _pad1;
    uint32_t        _pad2;
    md_gpu_addr_t   gaussians;
    md_gpu_addr_t   coeffs;
    md_gpu_addr_t   boys;
    md_gpu_addr_t   points;
    md_gpu_addr_t   accum;
    md_gpu_storage_tex_t out_tex;
} gto_int_potential_args_t;

/* Mirrors RootArgs in eval_gto_int_potential_xyz.slang. */
typedef struct {
    float           ref[4];
    uint32_t        first;
    uint32_t        count;
    uint32_t        coeff_first;
    uint32_t        num_points;
    uint32_t        xyz_first;
    uint32_t        xyz_count;
    uint32_t        xyz_stride;
    uint32_t        _pad0;
    md_gpu_addr_t   xyz;
    md_gpu_addr_t   gaussians;
    md_gpu_addr_t   coeffs;
    md_gpu_addr_t   boys;
    md_gpu_addr_t   points;
    md_gpu_addr_t   accum;
    md_gpu_addr_t   out;
    uint32_t        _pad_end[2];
} gto_int_potential_xyz_args_t;
MD_STATIC_ASSERT(sizeof(gto_int_potential_xyz_args_t) == 112, "gto_int_potential_xyz_args_t must match RootArgs in eval_gto_int_potential_xyz.slang");

/* Mirrors RootArgs in eval_gto_int_potential_far.slang. */
typedef struct {
    md_gpu_float4x4 index_to_world;
    md_gpu_uint4    grid_dim;
    md_gpu_uint4    brick_dim;
    float           ref[4];
    uint32_t        list_cap;
    uint32_t        group_first;
    uint32_t        group_end;
    uint32_t        accum_first;
    uint32_t        num_xyz;
    uint32_t        xyz_stride;
    uint32_t        num_ranges;
    uint32_t        operation;
    float           brick_radius;
    uint32_t        far_nh;
    uint32_t        coeff_first;
    uint32_t        order_first;
    uint32_t        sort_j;
    uint32_t        sort_k;
    uint32_t        num_sorted;
    uint32_t        sort_stride;
    md_gpu_addr_t   gaussians;
    md_gpu_addr_t   coeffs;
    md_gpu_addr_t   boys;
    md_gpu_addr_t   points;
    md_gpu_addr_t   node_geom;
    md_gpu_addr_t   node_link;
    md_gpu_addr_t   node_range;
    md_gpu_addr_t   multipoles;
    md_gpu_addr_t   bricks;
    md_gpu_addr_t   xyz;
    md_gpu_addr_t   accum;
    md_gpu_addr_t   out;
    md_gpu_addr_t   lists;
    md_gpu_addr_t   counts;
    md_gpu_addr_t   sorted;
    md_gpu_addr_t   bounds;
    md_gpu_storage_tex_t out_tex;
    uint32_t        _pad_end[2];
} gto_int_potential_far_args_t;
MD_STATIC_ASSERT(sizeof(gto_int_potential_far_args_t) == 320, "gto_int_potential_far_args_t must match RootArgs in eval_gto_int_potential_far.slang");

static md_gpu_device_t gto_int_gpu_device = NULL;
static md_gpu_kernel_t gto_int_k_order[MD_GTO_INT_MAX_ORDER + 1] = {0};
static md_gpu_kernel_t gto_int_k_resolve = NULL;
static md_gpu_kernel_t gto_int_k_xyz_order[MD_GTO_INT_MAX_ORDER + 1] = {0};
static md_gpu_kernel_t gto_int_k_xyz_resolve = NULL;
// The far field's, for the grid [0] and for points [1]
static md_gpu_kernel_t gto_int_k_far[2][3] = {0};                         // multipole order 6, 7, 8
static md_gpu_kernel_t gto_int_k_near[2][MD_GTO_INT_MAX_ORDER + 1] = {0};
static md_gpu_kernel_t gto_int_k_far_resolve[2] = {0};
static md_gpu_kernel_t gto_int_k_far_lists[2] = {0};
static md_gpu_kernel_t gto_int_k_sort[3] = {0};                           // the points': bounds, keys, bitonic

void md_gto_int_gpu_initialize(md_gpu_device_t device) {
    gto_int_gpu_device = device;
}

void md_gto_int_gpu_shutdown(void) {
    for (int L = 0; L <= MD_GTO_INT_MAX_ORDER; ++L) {
        if (gto_int_k_order[L]) { md_gpu_kernel_destroy(gto_int_k_order[L]); gto_int_k_order[L] = NULL; }
    }
    if (gto_int_k_resolve) { md_gpu_kernel_destroy(gto_int_k_resolve); gto_int_k_resolve = NULL; }
    for (int L = 0; L <= MD_GTO_INT_MAX_ORDER; ++L) {
        if (gto_int_k_xyz_order[L]) { md_gpu_kernel_destroy(gto_int_k_xyz_order[L]); gto_int_k_xyz_order[L] = NULL; }
    }
    if (gto_int_k_xyz_resolve) { md_gpu_kernel_destroy(gto_int_k_xyz_resolve); gto_int_k_xyz_resolve = NULL; }
    for (int m = 0; m < 2; ++m) {
        for (int i = 0; i < 3; ++i) {
            if (gto_int_k_far[m][i]) { md_gpu_kernel_destroy(gto_int_k_far[m][i]); gto_int_k_far[m][i] = NULL; }
        }
        for (int L = 0; L <= MD_GTO_INT_MAX_ORDER; ++L) {
            if (gto_int_k_near[m][L]) { md_gpu_kernel_destroy(gto_int_k_near[m][L]); gto_int_k_near[m][L] = NULL; }
        }
        if (gto_int_k_far_resolve[m]) { md_gpu_kernel_destroy(gto_int_k_far_resolve[m]); gto_int_k_far_resolve[m] = NULL; }
        if (gto_int_k_far_lists[m])   { md_gpu_kernel_destroy(gto_int_k_far_lists[m]);   gto_int_k_far_lists[m] = NULL; }
    }
    for (int i = 0; i < 3; ++i) {
        if (gto_int_k_sort[i]) { md_gpu_kernel_destroy(gto_int_k_sort[i]); gto_int_k_sort[i] = NULL; }
    }
    gto_int_gpu_device = NULL;
}

static md_gpu_kernel_t gto_int_kernel(md_gpu_kernel_t* slot, md_gpu_kernel_desc_t desc) {
    if (!*slot && gto_int_gpu_device) {
        *slot = md_gpu_kernel_create(gto_int_gpu_device, &desc);
        if (!*slot) MD_LOG_ERROR("md_gto_int: failed to create kernel '%s': %s", desc.label ? desc.label : desc.entry_point, md_gpu_last_error());
    }
    return *slot;
}

// Created on first use, so a session that never sees a g function never compiles the l8 kernel.
static md_gpu_kernel_t gto_int_order_kernel(uint32_t L) {
    switch (L) {
    case 0: return gto_int_kernel(&gto_int_k_order[0], md_shader_eval_gto_int_potential_l0_kernel());
    case 1: return gto_int_kernel(&gto_int_k_order[1], md_shader_eval_gto_int_potential_l1_kernel());
    case 2: return gto_int_kernel(&gto_int_k_order[2], md_shader_eval_gto_int_potential_l2_kernel());
    case 3: return gto_int_kernel(&gto_int_k_order[3], md_shader_eval_gto_int_potential_l3_kernel());
    case 4: return gto_int_kernel(&gto_int_k_order[4], md_shader_eval_gto_int_potential_l4_kernel());
    case 5: return gto_int_kernel(&gto_int_k_order[5], md_shader_eval_gto_int_potential_l5_kernel());
    case 6: return gto_int_kernel(&gto_int_k_order[6], md_shader_eval_gto_int_potential_l6_kernel());
    case 7: return gto_int_kernel(&gto_int_k_order[7], md_shader_eval_gto_int_potential_l7_kernel());
    case 8: return gto_int_kernel(&gto_int_k_order[8], md_shader_eval_gto_int_potential_l8_kernel());
    default: return NULL;
    }
}

static md_gpu_kernel_t gto_int_xyz_order_kernel(uint32_t L) {
    switch (L) {
    case 0: return gto_int_kernel(&gto_int_k_xyz_order[0], md_shader_eval_gto_int_potential_xyz_l0_kernel());
    case 1: return gto_int_kernel(&gto_int_k_xyz_order[1], md_shader_eval_gto_int_potential_xyz_l1_kernel());
    case 2: return gto_int_kernel(&gto_int_k_xyz_order[2], md_shader_eval_gto_int_potential_xyz_l2_kernel());
    case 3: return gto_int_kernel(&gto_int_k_xyz_order[3], md_shader_eval_gto_int_potential_xyz_l3_kernel());
    case 4: return gto_int_kernel(&gto_int_k_xyz_order[4], md_shader_eval_gto_int_potential_xyz_l4_kernel());
    case 5: return gto_int_kernel(&gto_int_k_xyz_order[5], md_shader_eval_gto_int_potential_xyz_l5_kernel());
    case 6: return gto_int_kernel(&gto_int_k_xyz_order[6], md_shader_eval_gto_int_potential_xyz_l6_kernel());
    case 7: return gto_int_kernel(&gto_int_k_xyz_order[7], md_shader_eval_gto_int_potential_xyz_l7_kernel());
    case 8: return gto_int_kernel(&gto_int_k_xyz_order[8], md_shader_eval_gto_int_potential_xyz_l8_kernel());
    default: return NULL;
    }
}

static md_gpu_kernel_t gto_int_far_kernel(int pts, uint32_t K) {
    md_gpu_kernel_t* slot = (K >= 6 && K <= 8) ? &gto_int_k_far[pts][K - 6] : NULL;
    if (!slot) return NULL;
    switch (K) {
    case 6: return gto_int_kernel(slot, pts ? md_shader_eval_gto_int_potential_far_xyz_far6_kernel() : md_shader_eval_gto_int_potential_far_grid_far6_kernel());
    case 7: return gto_int_kernel(slot, pts ? md_shader_eval_gto_int_potential_far_xyz_far7_kernel() : md_shader_eval_gto_int_potential_far_grid_far7_kernel());
    case 8: return gto_int_kernel(slot, pts ? md_shader_eval_gto_int_potential_far_xyz_far8_kernel() : md_shader_eval_gto_int_potential_far_grid_far8_kernel());
    default: return NULL;
    }
}

static md_gpu_kernel_t gto_int_near_kernel(int pts, uint32_t L) {
    if (L > MD_GTO_INT_MAX_ORDER) return NULL;
    md_gpu_kernel_t* slot = &gto_int_k_near[pts][L];
    switch (L) {
    case 0: return gto_int_kernel(slot, pts ? md_shader_eval_gto_int_potential_far_xyz_near0_kernel() : md_shader_eval_gto_int_potential_far_grid_near0_kernel());
    case 1: return gto_int_kernel(slot, pts ? md_shader_eval_gto_int_potential_far_xyz_near1_kernel() : md_shader_eval_gto_int_potential_far_grid_near1_kernel());
    case 2: return gto_int_kernel(slot, pts ? md_shader_eval_gto_int_potential_far_xyz_near2_kernel() : md_shader_eval_gto_int_potential_far_grid_near2_kernel());
    case 3: return gto_int_kernel(slot, pts ? md_shader_eval_gto_int_potential_far_xyz_near3_kernel() : md_shader_eval_gto_int_potential_far_grid_near3_kernel());
    case 4: return gto_int_kernel(slot, pts ? md_shader_eval_gto_int_potential_far_xyz_near4_kernel() : md_shader_eval_gto_int_potential_far_grid_near4_kernel());
    case 5: return gto_int_kernel(slot, pts ? md_shader_eval_gto_int_potential_far_xyz_near5_kernel() : md_shader_eval_gto_int_potential_far_grid_near5_kernel());
    case 6: return gto_int_kernel(slot, pts ? md_shader_eval_gto_int_potential_far_xyz_near6_kernel() : md_shader_eval_gto_int_potential_far_grid_near6_kernel());
    case 7: return gto_int_kernel(slot, pts ? md_shader_eval_gto_int_potential_far_xyz_near7_kernel() : md_shader_eval_gto_int_potential_far_grid_near7_kernel());
    case 8: return gto_int_kernel(slot, pts ? md_shader_eval_gto_int_potential_far_xyz_near8_kernel() : md_shader_eval_gto_int_potential_far_grid_near8_kernel());
    default: return NULL;
    }
}

static md_gpu_kernel_t gto_int_far_lists_kernel(int pts) {
    return gto_int_kernel(&gto_int_k_far_lists[pts], pts ? md_shader_eval_gto_int_potential_far_xyz_lists_kernel() : md_shader_eval_gto_int_potential_far_grid_lists_kernel());
}

static md_gpu_kernel_t gto_int_far_resolve_kernel(int pts) {
    return gto_int_kernel(&gto_int_k_far_resolve[pts], pts ? md_shader_eval_gto_int_potential_far_xyz_resolve_kernel() : md_shader_eval_gto_int_potential_far_grid_resolve_kernel());
}

typedef struct md_gto_int_gpu_charges {
    md_gpu_addr_t buffer;
    size_t        off_boys;
    size_t        off_gaussians;
    size_t        off_coeffs;
    size_t        off_points;
    // The far field (num_nodes > 0): the tree, with the gaussians and the points in its order
    size_t        off_node_geom;
    size_t        off_node_link;
    size_t        off_node_range;
    size_t        off_multipoles;
    uint32_t      num_nodes;
    uint32_t      num_ranges;
    uint32_t      far_order;
    uint64_t      work_per_point;
    size_t        size;
    uint32_t      num_gaussians;
    uint32_t      num_points;
    uint32_t      max_order;
    uint32_t      order_offset[MD_GTO_INT_MAX_ORDER + 2];
    uint32_t      coeff_first[MD_GTO_INT_MAX_ORDER + 1];   // coefficient index of each order's first gaussian
    double        ref[3];   // device positions are stored relative to this point, see below
} md_gto_int_gpu_charges;

// The far field's layout: the gaussians of each order in the order the tree's item[] has them, the
// points likewise, so that every node's members of an order (and its points) are one run; the
// node's runs, its geometry and links, and its multipoles, all as the kernels read them.
static bool gto_int_gpu_far_layout(const md_gto_int_gpu_charges* g, char* dst, const md_gto_int_charges_t* q) {
    const uint32_t ng = q->num_gaussians, np = q->num_points, n = ng + np;
    const uint32_t nr = g->num_ranges;
    md_temp_scope_t temp = md_temp_begin();
    uint32_t* prefix = md_temp_alloc_array(temp, uint32_t, ((size_t)n + 1) * nr);   // [i][r]: members of run r in item[0..i)
    if (!prefix) {
        md_temp_end(temp);
        MD_LOG_ERROR("md_gto_int_gpu_charges_create: out of memory");
        return false;
    }

    float* gs = (float*)(dst + g->off_gaussians);
    float* cs = (float*)(dst + g->off_coeffs);
    float* ps = (float*)(dst + g->off_points);
    uint32_t next[MD_GTO_INT_MAX_ORDER + 1];
    uint32_t count[MD_GTO_INT_MAX_ORDER + 2] = {0};
    for (uint32_t L = 0; L <= MD_GTO_INT_MAX_ORDER; ++L) next[L] = q->order_offset[L];
    uint32_t next_point = 0;
    for (uint32_t i = 0; i < n; ++i) {
        md_memcpy(prefix + (size_t)i * nr, count, sizeof(uint32_t) * nr);
        const uint32_t it = q->item[i];
        if (it < ng) {
            const uint32_t L = gto_int_order_of_gaussian(q, it);
            const uint32_t d = next[L]++;
            gs[d * 4 + 0] = (float)(q->center[it * 3 + 0] - g->ref[0]);
            gs[d * 4 + 1] = (float)(q->center[it * 3 + 1] - g->ref[1]);
            gs[d * 4 + 2] = (float)(q->center[it * 3 + 2] - g->ref[2]);
            gs[d * 4 + 3] = (float)q->exponent[it];
            const uint32_t nh = md_gto_int_num_hermite(L);
            float* c = cs + g->coeff_first[L] + (size_t)(d - q->order_offset[L]) * nh;
            const double* h = q->coeff + q->coeff_offset[it];
            for (uint32_t k = 0; k < nh; ++k) c[k] = (float)h[k];
            count[L]++;
        } else {
            const uint32_t k = it - ng, d = next_point++;
            ps[d * 4 + 0] = (float)(q->point_xyz[k * 3 + 0] - g->ref[0]);
            ps[d * 4 + 1] = (float)(q->point_xyz[k * 3 + 1] - g->ref[1]);
            ps[d * 4 + 2] = (float)(q->point_xyz[k * 3 + 2] - g->ref[2]);
            ps[d * 4 + 3] = (float)q->point_charge[k];
            count[nr - 1]++;
        }
    }
    md_memcpy(prefix + (size_t)n * nr, count, sizeof(uint32_t) * nr);

    float*    geom  = (float*)(dst + g->off_node_geom);
    uint32_t* link  = (uint32_t*)(dst + g->off_node_link);
    uint32_t* range = (uint32_t*)(dst + g->off_node_range);
    float*    mp    = (float*)(dst + g->off_multipoles);
    const size_t nh = md_gto_int_num_hermite(g->far_order);
    for (uint32_t ni = 0; ni < q->num_nodes; ++ni) {
        const md_gto_int_node_t* nd = q->node + ni;
        geom[ni * 4 + 0] = (float)(nd->center[0] - g->ref[0]);
        geom[ni * 4 + 1] = (float)(nd->center[1] - g->ref[1]);
        geom[ni * 4 + 2] = (float)(nd->center[2] - g->ref[2]);
        // a hair further than the CPU's, for the float rounding of the distances it is compared with
        geom[ni * 4 + 3] = (float)(nd->far * (1.0 + 1.0e-5) + 1.0e-5);
        link[ni * 4 + 0] = nd->first_child;
        link[ni * 4 + 1] = nd->num_children;
        link[ni * 4 + 2] = 0;
        link[ni * 4 + 3] = 0;
        for (uint32_t r = 0; r < nr; ++r) {
            const uint32_t base = (r + 1 < nr) ? q->order_offset[r] : 0;
            range[((size_t)ni * nr + r) * 2 + 0] = base + prefix[(size_t)nd->item_begin * nr + r];
            range[((size_t)ni * nr + r) * 2 + 1] = base + prefix[(size_t)nd->item_end   * nr + r];
        }
        const double* M = q->node_multipole + ni * nh;
        for (size_t k = 0; k < nh; ++k) mp[ni * nh + k] = (float)M[k];
    }
    md_temp_end(temp);
    return true;
}

md_gto_int_gpu_charges_t md_gto_int_gpu_charges_create(md_gpu_stream_t stream, const md_gto_int_charges_t* q) {
    if (!stream || !q) {
        MD_LOG_ERROR("md_gto_int_gpu_charges_create: invalid input");
        return NULL;
    }
    if (q->point_dipole || q->point_quadrupole) {
        // The resolve pass sums point charges only; evaluating without the rest would be wrong
        MD_LOG_ERROR("md_gto_int_gpu_charges_create: point dipoles and quadrupoles are not evaluated on the GPU yet, use the CPU path");
        return NULL;
    }

    md_gto_int_gpu_charges* g = md_alloc(md_get_heap_allocator(), sizeof(md_gto_int_gpu_charges));
    if (!g) return NULL;
    md_memset(g, 0, sizeof(*g));
    g->num_gaussians = q->num_gaussians;
    g->num_points    = q->num_points;
    g->max_order     = q->max_order;
    md_memcpy(g->order_offset, q->order_offset, sizeof(g->order_offset));
    {
        uint32_t run = 0;
        for (uint32_t L = 0; L <= MD_GTO_INT_MAX_ORDER; ++L) {
            g->coeff_first[L] = run;
            run += (q->order_offset[L + 1] - q->order_offset[L]) * md_gto_int_num_hermite(L);
        }
    }

    // Positions go to the device RELATIVE TO THE CENTRE of the distribution, and the launch moves
    // the grid into the same frame in double before rounding. Near a nucleus the potential changes
    // by ~100 au per bohr, so the float resolution of an absolute coordinate (1e-6 bohr at 10 bohr,
    // 1e-5 at 100 - QM files are not always centred) is what limits the result there, not the
    // integrals.
    {
        double lo[3] = { HUGE_VAL, HUGE_VAL, HUGE_VAL }, hi[3] = { -HUGE_VAL, -HUGE_VAL, -HUGE_VAL };
        for (uint32_t i = 0; i < q->num_gaussians; ++i) for (int k = 0; k < 3; ++k) {
            lo[k] = MD_MIN(lo[k], q->center[i * 3 + k]); hi[k] = MD_MAX(hi[k], q->center[i * 3 + k]);
        }
        for (uint32_t i = 0; i < q->num_points; ++i) for (int k = 0; k < 3; ++k) {
            lo[k] = MD_MIN(lo[k], q->point_xyz[i * 3 + k]); hi[k] = MD_MAX(hi[k], q->point_xyz[i * 3 + k]);
        }
        // A float: the xyz kernel subtracts it from the points in float, and a ref the device could not
        // hold would shift every point against the frame the gaussians were placed in.
        for (int k = 0; k < 3; ++k) g->ref[k] = (q->num_gaussians + q->num_points) ? (double)(float)(0.5 * (lo[k] + hi[k])) : 0.0;
    }

    // One allocation: Boys table | gaussians (float4) | coefficients | point charges (float4)
    const size_t boys_bytes  = sizeof(float) * GTO_INT_BOYS_ROWS * GTO_INT_BOYS_NN;
    const size_t gauss_bytes = sizeof(float) * 4 * MD_MAX(q->num_gaussians, 1);
    const size_t coeff_bytes = sizeof(float) * MD_MAX(q->num_coeffs, 1);
    const size_t point_bytes = sizeof(float) * 4 * MD_MAX(q->num_points, 1);
    g->off_boys      = 0;
    g->off_gaussians = MD_ALIGN_TO(g->off_boys      + boys_bytes,  256);
    g->off_coeffs    = MD_ALIGN_TO(g->off_gaussians + gauss_bytes, 256);
    g->off_points    = MD_ALIGN_TO(g->off_coeffs    + coeff_bytes, 256);
    g->size          = MD_ALIGN_TO(g->off_points    + point_bytes, 256);

    // The far field: node geometry (centre, far distance), links (first child, children), the
    // members' run per order and the points' run per node, the multipoles.
    g->work_per_point = md_gto_int_charges_work_per_point(q);
    if (q->num_nodes) {
        g->num_nodes  = q->num_nodes;
        g->num_ranges = q->max_order + 2;
        g->far_order  = q->far_field_order;
        const size_t nh = md_gto_int_num_hermite(q->far_field_order);
        g->off_node_geom  = g->size;
        g->off_node_link  = MD_ALIGN_TO(g->off_node_geom  + sizeof(float) * 4 * q->num_nodes, 256);
        g->off_node_range = MD_ALIGN_TO(g->off_node_link  + sizeof(uint32_t) * 4 * q->num_nodes, 256);
        g->off_multipoles = MD_ALIGN_TO(g->off_node_range + sizeof(uint32_t) * 2 * g->num_ranges * q->num_nodes, 256);
        g->size           = MD_ALIGN_TO(g->off_multipoles + sizeof(float) * nh * q->num_nodes, 256);
    }

    g->buffer = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, g->size).gpu;
    if (!g->buffer) {
        MD_LOG_ERROR("md_gto_int_gpu_charges_create: failed to allocate %zu bytes", g->size);
        md_free(md_get_heap_allocator(), g, sizeof(*g));
        return NULL;
    }

    char* dst = (char*)md_gpu_upload_begin(stream, g->buffer, g->size);
    if (!dst) {
        md_gpu_free(stream, g->buffer);
        md_free(md_get_heap_allocator(), g, sizeof(*g));
        return NULL;
    }
    md_memset(dst, 0, g->size);

    // The table the kernel's Boys function interpolates in, from the double precision one here.
    {
        float* boys = (float*)(dst + g->off_boys);
        double F[GTO_INT_BOYS_NN];
        for (int k = 0; k < GTO_INT_BOYS_ROWS; ++k) {
            gto_int_boys(F, GTO_INT_BOYS_NN - 1, k * GTO_INT_BOYS_DT);
            for (int n = 0; n < GTO_INT_BOYS_NN; ++n) boys[k * GTO_INT_BOYS_NN + n] = (float)F[n];
        }
    }
    if (g->num_nodes) {
        if (!gto_int_gpu_far_layout(g, dst, q)) {
            md_gpu_upload_end(stream);
            md_gpu_free(stream, g->buffer);
            md_free(md_get_heap_allocator(), g, sizeof(*g));
            return NULL;
        }
    } else {
        float* gs = (float*)(dst + g->off_gaussians);
        for (uint32_t i = 0; i < q->num_gaussians; ++i) {
            gs[i * 4 + 0] = (float)(q->center[i * 3 + 0] - g->ref[0]);
            gs[i * 4 + 1] = (float)(q->center[i * 3 + 1] - g->ref[1]);
            gs[i * 4 + 2] = (float)(q->center[i * 3 + 2] - g->ref[2]);
            gs[i * 4 + 3] = (float)q->exponent[i];
        }
        // md_gto_int_charges_init lays the coefficients out contiguously in gaussian order, so the
        // device copy needs no offsets: gaussian i of order L starts at
        // coeff_first[L] + (i - order_offset[L]) * num_hermite(L).
        float* cs = (float*)(dst + g->off_coeffs);
        for (size_t i = 0; i < q->num_coeffs; ++i) cs[i] = (float)q->coeff[i];
        float* ps = (float*)(dst + g->off_points);
        for (uint32_t i = 0; i < q->num_points; ++i) {
            ps[i * 4 + 0] = (float)(q->point_xyz[i * 3 + 0] - g->ref[0]);
            ps[i * 4 + 1] = (float)(q->point_xyz[i * 3 + 1] - g->ref[1]);
            ps[i * 4 + 2] = (float)(q->point_xyz[i * 3 + 2] - g->ref[2]);
            ps[i * 4 + 3] = (float)q->point_charge[i];
        }
    }
    md_gpu_upload_end(stream);
    return g;
}

void md_gto_int_gpu_charges_destroy(md_gpu_stream_t stream, md_gto_int_gpu_charges_t g) {
    if (!g) return;
    if (stream && g->buffer) md_gpu_free(stream, g->buffer);
    md_free(md_get_heap_allocator(), g, sizeof(*g));
}

// Grid index (with the sample offset) to world MINUS ref, column major as the kernel's mul()
// expects (the layout md_gto.c uses for its kernels). The translation is formed in double, so the
// frame shift costs no precision.
static void gto_int_index_to_world(md_gpu_float4x4* out, const md_grid_t* grid, const float so[3], const double ref[3]) {
    float (*m)[4] = (float(*)[4])out->m;
    for (int c = 0; c < 3; ++c) {
        for (int r = 0; r < 3; ++r) m[c][r] = grid->orientation.elem[c][r] * grid->spacing.elem[c];
        m[c][3] = 0.0f;
    }
    for (int r = 0; r < 3; ++r) {
        double t = (double)grid->origin.elem[r] - ref[r];
        for (int c = 0; c < 3; ++c) t += (double)so[c] * (double)grid->orientation.elem[c][r] * (double)grid->spacing.elem[c];
        m[3][r] = (float)t;
    }
    m[3][3] = 1.0f;
}

// ---------------------------------------------------------------------------
// The far field on the device (eval_gto_int_potential_far.slang)
// ---------------------------------------------------------------------------
// Groups of 64 points in batches: a batch has its accumulators (8 bytes a point), cleared, and its
// lists (GTO_INT_FAR_LIST entries a group), made by the lists pass; then the far pass and the near
// pass of every order present over it, each split into dispatches of at most the work budget by the
// distribution's estimate per point, then the resolve.
#define GTO_INT_FAR_GROUP         64u
#define GTO_INT_FAR_LIST          8192u        // entries of a group's list: on a 1152 atom protein's ESP band up to
                                               // 3800 for a brick, 6700 for 64 points
#define GTO_INT_FAR_BATCH_GROUPS  1024u        // 32 MB of lists, 0.5 MB of accumulators
// Dispatches of at least this many groups: by the work estimate alone a protein's would be ~60, which
// leaves most of a GPU idle and waits for the slowest group of the few at every barrier
#define GTO_INT_FAR_MIN_DISPATCH  256u
#define GTO_INT_FAR_MAX_DISPATCH  65535u

// A far field evaluation as a sequence of PIECES: dispatches up to a submission's worth of work
// (gto_int_pace), each ended by a submission and a sync that marks its work done once it passes. A
// launch issues every piece at once; a job keeps a few in flight and issues the next as the GPU
// finishes one. Without a far field the whole evaluation is one piece, issued when the job begins.
// Pieces in flight: enough that the GPU does not run dry between polls, which no fixed count does
// across devices and frame rates. Polled 2 ms of each 16 ms frame, the protein's ESP band as a job
// with 4 in flight took 14% longer than the launch on a GTX 1060 (a piece ~4.7 ms) and 2.4 times as
// long on an M4 Pro (~1.7 ms). So a job starts with 8, and doubles that whenever a poll finds every
// piece done and more to issue: the GPU had nothing to do. (Timing the pieces would not tell: what a
// poll sees includes the time the GPU sat idle since the last one.)
#define GTO_INT_JOB_IN_FLIGHT_0   8
#define GTO_INT_JOB_IN_FLIGHT_MAX 48
#define GTO_INT_JOB_MARKS         64
MD_STATIC_ASSERT(GTO_INT_JOB_MARKS >= GTO_INT_JOB_IN_FLIGHT_MAX, "a mark per piece in flight");

// The points' sort (ORDER in eval_gto_int_potential_far.slang): each kernel loops over what it has
// with a stride of the threads it was given
#define GTO_INT_SORT_MAX_GROUPS 4096u

enum { GTO_INT_JOB_SORT, GTO_INT_JOB_RUN, GTO_INT_JOB_ISSUED, GTO_INT_JOB_DONE, GTO_INT_JOB_FAILED };

struct md_gto_int_gpu_job_t {
    md_gpu_stream_t stream;
    const md_gto_int_gpu_charges* g;
    gto_int_potential_far_args_t a;
    int      pts;            // points (1) or the grid (0)
    int      stage;
    uint32_t num_groups;
    uint32_t batch;
    uint32_t per_dispatch;
    uint64_t per_group;      // a pass's work per group, from the distribution's estimate per point
    // Where the issuing is: the batch at b0, its pass (-2 the lists, -1 the far nodes, 0.. the near
    // gaussians of that order, max_order + 1 the resolve), and the first group of its next dispatch
    uint32_t b0;
    int      pass;
    uint32_t g0;
    // The sort's: 0 the bounds, 1 the keys, 2 the bitonic stages (k, j)
    int      sort_step;
    uint64_t sort_k, sort_j;
    gto_int_pacer_t pacer;
    uint64_t work_total, work_issued, work_done;
    md_gpu_sync_t marks[GTO_INT_JOB_MARKS];
    uint64_t mark_work[GTO_INT_JOB_MARKS];
    uint32_t mark_head, mark_tail;
    uint32_t in_flight;      // pieces kept in flight, see GTO_INT_JOB_IN_FLIGHT_0
    md_gpu_addr_t alloc[8];  // the job's device memory, freed in stream order when it ends
    uint32_t num_alloc;
    md_tick_t t0;
};

static md_gto_int_gpu_job_t* gto_int_job_create(md_gpu_stream_t stream, const md_gto_int_gpu_charges* g, int pts, uint64_t budget) {
    md_gto_int_gpu_job_t* j = (md_gto_int_gpu_job_t*)calloc(1, sizeof(md_gto_int_gpu_job_t));
    if (!j) {
        MD_LOG_ERROR("md_gto_int: out of memory");
        return NULL;
    }
    j->stream = stream;
    j->g      = g;
    j->pts    = pts;
    j->stage  = GTO_INT_JOB_RUN;
    j->pacer  = gto_int_pacer(stream, budget);
    j->t0     = md_tick_now();
    j->in_flight = GTO_INT_JOB_IN_FLIGHT_0;
    return j;
}

static md_gpu_addr_t gto_int_job_alloc(md_gto_int_gpu_job_t* j, size_t bytes) {
    if (j->num_alloc == MD_COUNTOF(j->alloc)) return 0;
    const md_gpu_addr_t addr = md_gpu_malloc(j->stream, MD_GPU_MEM_DEVICE, bytes).gpu;
    if (addr) j->alloc[j->num_alloc++] = addr;
    return addr;
}

// The work issued so far is done once this submission has passed
static void gto_int_job_mark(md_gto_int_gpu_job_t* j) {
    const md_gpu_sync_t sync = md_gpu_stream_record(j->stream);
    j->pacer.submissions += 1;
    uint32_t i;
    if (j->mark_tail - j->mark_head < GTO_INT_JOB_MARKS) {
        i = j->mark_tail++ % GTO_INT_JOB_MARKS;
    } else {
        i = (j->mark_tail - 1) % GTO_INT_JOB_MARKS;   // a later mark covers the newest one's work too
    }
    j->marks[i] = sync;
    j->mark_work[i] = j->work_issued;
}

static void gto_int_job_take_marks(md_gto_int_gpu_job_t* j) {
    const bool any = j->mark_head != j->mark_tail;
    while (j->mark_head != j->mark_tail) {
        const uint32_t i = j->mark_head % GTO_INT_JOB_MARKS;
        if (!md_gpu_sync_is_complete(j->marks[i])) break;
        j->work_done = j->mark_work[i];
        j->mark_head++;
    }
    // every piece done with more to come: the GPU ran dry
    const bool more = j->stage == GTO_INT_JOB_SORT || j->stage == GTO_INT_JOB_RUN;
    if (any && j->mark_head == j->mark_tail && more) j->in_flight = MD_MIN(2 * j->in_flight, (uint32_t)GTO_INT_JOB_IN_FLIGHT_MAX);
}

// One step of the sort: true unless a launch failed; *full when the piece should end
static bool gto_int_job_sort_step(md_gto_int_gpu_job_t* j, bool* full) {
    gto_int_potential_far_args_t* a = &j->a;
    const uint32_t n = a->num_sorted;
    bool ok = true;
    uint32_t groups;
    switch (j->sort_step) {
    case 0: {
        md_gpu_kernel_t k = gto_int_kernel(&gto_int_k_sort[0], md_shader_eval_gto_int_potential_far_xyz_bounds_kernel());
        // min at the largest key, max at the smallest
        ok = k && md_gpu_memset(j->stream, a->bounds, 0xFF, sizeof(uint32_t) * 3);
        ok = ok && md_gpu_memset(j->stream, a->bounds + sizeof(uint32_t) * 3, 0x00, sizeof(uint32_t) * 3);
        groups = MD_MIN(MD_DIV_UP(MD_DIV_UP(a->num_xyz, GTO_INT_FAR_GROUP), GTO_INT_FAR_GROUP), GTO_INT_SORT_MAX_GROUPS);
        a->sort_stride = groups * GTO_INT_FAR_GROUP;
        ok = ok && md_gpu_launch(j->stream, k, md_gpu_grid(groups, 1, 1), a, sizeof(*a));
        j->sort_step = 1;
        break;
    }
    case 1: {
        md_gpu_kernel_t k = gto_int_kernel(&gto_int_k_sort[1], md_shader_eval_gto_int_potential_far_xyz_keys_kernel());
        groups = MD_MIN(MD_DIV_UP(n, GTO_INT_FAR_GROUP), GTO_INT_SORT_MAX_GROUPS);
        a->sort_stride = groups * GTO_INT_FAR_GROUP;
        ok = k && md_gpu_launch(j->stream, k, md_gpu_grid(groups, 1, 1), a, sizeof(*a));
        j->sort_step = 2;
        j->sort_k = 2;
        j->sort_j = 1;
        break;
    }
    default: {
        md_gpu_kernel_t k = gto_int_kernel(&gto_int_k_sort[2], md_shader_eval_gto_int_potential_far_xyz_bitonic_kernel());
        groups = MD_MIN(MD_DIV_UP(n / 2, GTO_INT_FAR_GROUP), GTO_INT_SORT_MAX_GROUPS);
        a->sort_stride = groups * GTO_INT_FAR_GROUP;
        a->sort_j = (uint32_t)j->sort_j;
        a->sort_k = (uint32_t)j->sort_k;
        ok = k && md_gpu_launch(j->stream, k, md_gpu_grid(groups, 1, 1), a, sizeof(*a));
        // a stage moves 16 bytes a place: counted as 64 steps
        *full = gto_int_pace(&j->pacer, (uint64_t)n * 64);
        j->sort_j >>= 1;
        if (j->sort_j == 0) {
            j->sort_k <<= 1;
            j->sort_j = j->sort_k >> 1;
            if (j->sort_k > n) j->stage = GTO_INT_JOB_RUN;
        }
        break;
    }
    }
    return ok;
}

// One step of the evaluation, as the sort's
static bool gto_int_job_run_step(md_gto_int_gpu_job_t* j, bool* full) {
    const md_gto_int_gpu_charges* g = j->g;
    gto_int_potential_far_args_t* a = &j->a;
    md_gpu_stream_t stream = j->stream;
    const uint32_t nb = MD_MIN(j->batch, j->num_groups - j->b0);
    bool ok = true;
    if (j->pass == -2) {
        // a batch begins: its accumulators cleared, its lists made
        a->accum_first = j->b0;
        a->group_first = j->b0;
        a->group_end   = j->b0 + nb;
        ok = md_gpu_memset(stream, a->accum, 0, sizeof(uint32_t) * 2 * GTO_INT_FAR_GROUP * (size_t)nb);
        ok = ok && md_gpu_launch(stream, gto_int_far_lists_kernel(j->pts), md_gpu_grid(MD_DIV_UP(nb, GTO_INT_FAR_GROUP), 1, 1), a, sizeof(*a));
        *full = gto_int_pace(&j->pacer, 0);
        j->pass = -1;
        j->g0 = 0;
        return ok;
    }
    if (j->pass <= (int)g->max_order) {
        md_gpu_kernel_t k;
        if (j->pass < 0) {
            k = gto_int_far_kernel(j->pts, g->far_order);
        } else {
            const uint32_t L = (uint32_t)j->pass;
            if (g->order_offset[L + 1] == g->order_offset[L]) {
                j->pass++;
                return true;
            }
            k = gto_int_near_kernel(j->pts, L);
            // gaussian d of order L has its coefficients at coeff_first[L] + (d - order_offset[L]) nh.
            // Not as one offset coeff_first[L] - order_offset[L] nh plus d nh: that is negative,
            // and a pointer's index is signed (SPIR-V), so it only works where the compiler
            // happens to add in 32 bits first - llvmpipe did not, on the protein.
            a->coeff_first = g->coeff_first[L];
            a->order_first = g->order_offset[L];
        }
        const uint32_t n = MD_MIN(j->per_dispatch, nb - j->g0);
        a->group_first = j->b0 + j->g0;
        ok = md_gpu_launch(stream, k, md_gpu_grid(n, 1, 1), a, sizeof(*a));
        j->work_issued += (uint64_t)n * j->per_group;
        *full = gto_int_pace(&j->pacer, (uint64_t)n * j->per_group);   // the whole estimate each pass: generous
        j->g0 += n;
        if (j->g0 >= nb) {
            j->pass++;
            j->g0 = 0;
        }
        return ok;
    }
    // the resolve, and the next batch
    const uint32_t n = MD_MIN(GTO_INT_FAR_MAX_DISPATCH, nb - j->g0);
    a->group_first = j->b0 + j->g0;
    ok = md_gpu_launch(stream, gto_int_far_resolve_kernel(j->pts), md_gpu_grid(n, 1, 1), a, sizeof(*a));
    *full = gto_int_pace(&j->pacer, 0);
    j->g0 += n;
    if (j->g0 >= nb) {
        j->b0 += nb;
        j->pass = -2;
        j->g0 = 0;
        if (j->b0 >= j->num_groups) j->stage = GTO_INT_JOB_ISSUED;
    }
    return ok;
}

// Issues one piece: steps until it is full or everything is issued, then submits and marks it
static void gto_int_job_piece(md_gto_int_gpu_job_t* j) {
    md_gpu_stream_t stream = j->stream;
    const md_gpu_ordering_t prev_ordering = md_gpu_stream_set_ordering(stream, MD_GPU_ORDER_IMPLICIT);   // every step reads what the one before wrote
    bool ok = true, full = false;
    while (ok && !full && (j->stage == GTO_INT_JOB_SORT || j->stage == GTO_INT_JOB_RUN)) {
        ok = j->stage == GTO_INT_JOB_SORT ? gto_int_job_sort_step(j, &full) : gto_int_job_run_step(j, &full);
    }
    gto_int_job_mark(j);
    md_gpu_stream_set_ordering(stream, prev_ordering);
    if (!ok) {
        MD_LOG_ERROR("md_gto_int: a far field launch failed: %s", md_gpu_last_error() ? md_gpu_last_error() : "(no reason given)");
        j->stage = GTO_INT_JOB_FAILED;
    }
}

static void gto_int_job_log(const md_gto_int_gpu_job_t* j, const char* what) {
    if (j->num_groups == 0) return;
    MD_LOG_DEBUG("md_gto_int: far field over %u groups of %u %s in %u batches: %u dispatches in %u submissions, %s in %.1f ms (%u in flight)", j->num_groups,
                 GTO_INT_FAR_GROUP, j->pts ? "points" : "voxels", MD_DIV_UP(j->num_groups, MD_MAX(j->batch, 1)), j->pacer.dispatches,
                 j->pacer.submissions, what, md_tick_to_milliseconds(md_tick_now() - j->t0), j->in_flight);
}

// The device memory and the state of a far field job over num_groups groups; the caller has set
// what is particular to the grid or the points in j->a
static bool gto_int_job_far_setup(md_gto_int_gpu_job_t* j, uint32_t num_groups, uint64_t budget) {
    const md_gto_int_gpu_charges* g = j->g;
    if (!gto_int_far_kernel(j->pts, g->far_order) || !gto_int_far_resolve_kernel(j->pts) || !gto_int_far_lists_kernel(j->pts)) {
        MD_LOG_ERROR("md_gto_int: far field kernels unavailable (md_gto_int_gpu_initialize not called?)");
        return false;
    }
    uint32_t num_passes = 1;
    for (uint32_t L = 0; L <= g->max_order; ++L) {
        if (g->order_offset[L + 1] == g->order_offset[L]) continue;
        if (!gto_int_near_kernel(j->pts, L)) return false;
        num_passes += 1;
    }
    gto_int_potential_far_args_t* a = &j->a;
    a->gaussians  = g->buffer + g->off_gaussians;
    a->coeffs     = g->buffer + g->off_coeffs;
    a->boys       = g->buffer + g->off_boys;
    a->points     = g->buffer + g->off_points;
    a->node_geom  = g->buffer + g->off_node_geom;
    a->node_link  = g->buffer + g->off_node_link;
    a->node_range = g->buffer + g->off_node_range;
    a->multipoles = g->buffer + g->off_multipoles;
    a->list_cap   = GTO_INT_FAR_LIST;
    a->num_ranges = g->num_ranges;
    a->far_nh     = md_gto_int_num_hermite(g->far_order);

    j->num_groups   = num_groups;
    j->per_group    = MD_MAX(1, g->work_per_point) * GTO_INT_FAR_GROUP;
    j->per_dispatch = (uint32_t)MD_CLAMP(budget / j->per_group, GTO_INT_FAR_MIN_DISPATCH, GTO_INT_FAR_MAX_DISPATCH);
    j->batch        = MD_MAX(1, MD_MIN(num_groups, GTO_INT_FAR_BATCH_GROUPS));
    j->work_total   = (uint64_t)num_groups * j->per_group * num_passes;
    j->pass         = -2;
    if (num_groups == 0) {
        j->stage = GTO_INT_JOB_ISSUED;
        return true;
    }
    const size_t accum_bytes = sizeof(uint32_t) * 2 * GTO_INT_FAR_GROUP * j->batch;
    const size_t list_bytes  = sizeof(uint32_t) * GTO_INT_FAR_LIST * j->batch;
    a->accum  = gto_int_job_alloc(j, accum_bytes);
    a->lists  = gto_int_job_alloc(j, list_bytes);
    a->counts = gto_int_job_alloc(j, sizeof(uint32_t) * j->batch);
    if (!a->accum || !a->lists || !a->counts) {
        MD_LOG_ERROR("md_gto_int: failed to allocate %zu bytes of accumulators and lists", accum_bytes + list_bytes);
        return false;
    }
    if (j->pts) {
        // the sort first
        if (a->num_xyz > (1u << 30)) {
            MD_LOG_ERROR("md_gto_int: %u points, more than the far field's sort takes (2^30)", a->num_xyz);
            return false;
        }
        uint32_t n = 2;
        while (n < a->num_xyz) n <<= 1;
        a->num_sorted = n;
        a->sorted = gto_int_job_alloc(j, sizeof(uint32_t) * 2 * (size_t)n);
        a->bounds = gto_int_job_alloc(j, sizeof(uint32_t) * 8);
        if (!a->sorted || !a->bounds) {
            MD_LOG_ERROR("md_gto_int: failed to allocate %zu bytes to sort the points", sizeof(uint32_t) * 2 * (size_t)n);
            return false;
        }
        if (!gto_int_kernel(&gto_int_k_sort[0], md_shader_eval_gto_int_potential_far_xyz_bounds_kernel()) ||
            !gto_int_kernel(&gto_int_k_sort[1], md_shader_eval_gto_int_potential_far_xyz_keys_kernel()) ||
            !gto_int_kernel(&gto_int_k_sort[2], md_shader_eval_gto_int_potential_far_xyz_bitonic_kernel())) {
            return false;
        }
        j->stage = GTO_INT_JOB_SORT;
    }
    return true;
}

static void gto_int_job_destroy(md_gto_int_gpu_job_t* j) {
    if (!j) return;
    for (uint32_t i = 0; i < j->num_alloc; ++i) md_gpu_free(j->stream, j->alloc[i]);   // after what is in flight
    free(j);
}

// A launch: every piece, now
static bool gto_int_job_issue_all(md_gto_int_gpu_job_t* j) {
    while (j->stage == GTO_INT_JOB_SORT || j->stage == GTO_INT_JOB_RUN) gto_int_job_piece(j);
    if (j->stage != GTO_INT_JOB_FAILED) gto_int_job_log(j, "issued");
    return j->stage != GTO_INT_JOB_FAILED;
}

// A job over the bricks of the grid that desc wants; NULL, logged, on failure
static md_gto_int_gpu_job_t* gto_int_far_grid_job(md_gpu_stream_t stream, const md_gto_int_gpu_charges* g, const md_gto_int_gpu_potential_desc_t* desc,
                                                  md_gpu_storage_tex_t out) {
    const md_grid_t* grid = desc->grid;
    const uint64_t budget = desc->work_per_dispatch ? desc->work_per_dispatch : GTO_INT_DEFAULT_WORK;
    md_gto_int_gpu_job_t* j = gto_int_job_create(stream, g, 0, budget);
    if (!j) return NULL;
    gto_int_potential_far_args_t a = {0};
    gto_int_index_to_world(&a.index_to_world, grid, desc->sample_offset, g->ref);
    const uint32_t dx = (uint32_t)grid->dim[0], dy = (uint32_t)grid->dim[1], dz = (uint32_t)grid->dim[2];
    const uint32_t bx = (dx + 3) / 4, by = (dy + 3) / 4, bz = (dz + 3) / 4;
    a.grid_dim  = (md_gpu_uint4){ dx, dy, dz, 0 };
    a.brick_dim = (md_gpu_uint4){ bx, by, bz, 0 };
    a.operation = (uint32_t)desc->op;
    a.out_tex   = out;
    // half the longest diagonal between a brick's voxel centres
    {
        double r = 0.0;
        for (int sgn = 0; sgn < 4; ++sgn) {
            const double f[3] = { 3.0, (sgn & 1) ? -3.0 : 3.0, (sgn & 2) ? -3.0 : 3.0 };
            double v[3] = {0, 0, 0};
            for (int c = 0; c < 3; ++c) for (int k = 0; k < 3; ++k) v[k] += f[c] * grid->orientation.elem[c][k] * grid->spacing.elem[c];
            r = MD_MAX(r, 0.5 * sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]));
        }
        a.brick_radius = (float)(r * (1.0 + 1.0e-5) + 1.0e-5);
    }

    // The bricks to evaluate: those holding a wanted voxel, or all of them (the kernels always read a
    // list, see eval_gto_int_potential_far.slang)
    const size_t num_bricks = (size_t)bx * by * bz;
    md_temp_scope_t temp = md_temp_begin();
    uint8_t* want = desc->voxel_mask ? md_temp_alloc_zero(temp, num_bricks) : NULL;
    if (desc->voxel_mask && !want) {
        md_temp_end(temp);
        gto_int_job_destroy(j);
        MD_LOG_ERROR("md_gto_int_gpu_potential_launch: out of memory");
        return NULL;
    }
    uint32_t num_groups = (uint32_t)num_bricks;
    if (want) {
        for (uint32_t z = 0; z < dz; ++z) for (uint32_t y = 0; y < dy; ++y) {
            const uint8_t* row = desc->voxel_mask + ((size_t)z * dy + y) * dx;
            uint8_t* wrow = want + ((size_t)(z / 4) * by + y / 4) * bx;
            for (uint32_t x = 0; x < dx; ++x) wrow[x / 4] |= row[x];
        }
        num_groups = 0;
        for (size_t i = 0; i < num_bricks; ++i) num_groups += want[i] != 0;
    }
    if (num_groups > 0) {
        a.bricks = gto_int_job_alloc(j, sizeof(uint32_t) * num_groups);
        uint32_t* dst = a.bricks ? (uint32_t*)md_gpu_upload_begin(stream, a.bricks, sizeof(uint32_t) * num_groups) : NULL;
        if (!dst) {
            md_temp_end(temp);
            gto_int_job_destroy(j);
            MD_LOG_ERROR("md_gto_int_gpu_potential_launch: failed to upload the brick list");
            return NULL;
        }
        uint32_t k = 0;
        for (size_t i = 0; i < num_bricks; ++i) if (!want || want[i]) dst[k++] = (uint32_t)i;
        md_gpu_upload_end(stream);
    }
    md_temp_end(temp);

    j->a = a;
    if (!gto_int_job_far_setup(j, num_groups, budget)) {
        gto_int_job_destroy(j);
        return NULL;
    }
    return j;
}

// The points' far field job; NULL, logged, on failure
static md_gto_int_gpu_job_t* gto_int_far_xyz_job(md_gpu_stream_t stream, const md_gto_int_gpu_charges* g, const md_gto_int_gpu_potential_xyz_desc_t* desc) {
    const uint64_t budget = desc->work_per_dispatch ? desc->work_per_dispatch : GTO_INT_DEFAULT_WORK;
    md_gto_int_gpu_job_t* j = gto_int_job_create(stream, g, 1, budget);
    if (!j) return NULL;
    for (int k = 0; k < 3; ++k) j->a.ref[k] = (float)g->ref[k];
    j->a.num_xyz    = desc->num_xyz;
    j->a.xyz_stride = (desc->xyz_stride ? desc->xyz_stride : 12u) / 4u;
    j->a.xyz        = desc->xyz;
    j->a.out        = desc->out_potential;
    if (!gto_int_job_far_setup(j, MD_DIV_UP(desc->num_xyz, GTO_INT_FAR_GROUP), budget)) {
        gto_int_job_destroy(j);
        return NULL;
    }
    return j;
}

static bool gto_int_grid_desc_check(md_gpu_stream_t stream, const md_gto_int_gpu_potential_desc_t* desc, const char* who, md_gpu_storage_tex_t* out) {
    if (!stream || !desc || !desc->charges || !desc->out_tex || !desc->grid) {
        MD_LOG_ERROR("%s: invalid input", who);
        return false;
    }
    const md_grid_t* grid = desc->grid;
    if (grid->dim[0] <= 0 || grid->dim[1] <= 0 || grid->dim[2] <= 0) {
        MD_LOG_ERROR("%s: empty grid", who);
        return false;
    }
    *out = md_gpu_texture_storage(desc->out_tex, 0);
    if (!out->handle) {
        MD_LOG_ERROR("%s: out_tex needs MD_GPU_TEX_STORAGE usage", who);
        return false;
    }
    return true;
}

static bool gto_int_xyz_desc_check(md_gpu_stream_t stream, const md_gto_int_gpu_potential_xyz_desc_t* desc, const char* who) {
    if (!stream || !desc || !desc->charges || (desc->num_xyz && (!desc->xyz || !desc->out_potential)) || (desc->xyz_stride & 3u)) {
        MD_LOG_ERROR("%s: invalid input", who);
        return false;
    }
    return true;
}

static bool gto_int_exact_grid(md_gpu_stream_t stream, const md_gto_int_gpu_charges* g, const md_gto_int_gpu_potential_desc_t* desc, md_gpu_storage_tex_t out);
static bool gto_int_exact_xyz(md_gpu_stream_t stream, const md_gto_int_gpu_charges* g, const md_gto_int_gpu_potential_xyz_desc_t* desc);

bool md_gto_int_gpu_potential_launch(md_gpu_stream_t stream, const md_gto_int_gpu_potential_desc_t* desc) {
    md_gpu_storage_tex_t out;
    if (!gto_int_grid_desc_check(stream, desc, "md_gto_int_gpu_potential_launch", &out)) return false;
    const md_gto_int_gpu_charges* g = desc->charges;
    if (g->num_nodes) {
        md_gto_int_gpu_job_t* j = gto_int_far_grid_job(stream, g, desc, out);
        if (!j) return false;
        const bool ok = gto_int_job_issue_all(j);
        gto_int_job_destroy(j);
        return ok;
    }
    return gto_int_exact_grid(stream, g, desc, out);
}

bool md_gto_int_gpu_potential_xyz_launch(md_gpu_stream_t stream, const md_gto_int_gpu_potential_xyz_desc_t* desc) {
    if (!gto_int_xyz_desc_check(stream, desc, "md_gto_int_gpu_potential_xyz_launch")) return false;
    if (desc->num_xyz == 0) return true;
    const md_gto_int_gpu_charges* g = desc->charges;
    if (g->num_nodes) {
        md_gto_int_gpu_job_t* j = gto_int_far_xyz_job(stream, g, desc);
        if (!j) return false;
        const bool ok = gto_int_job_issue_all(j);
        gto_int_job_destroy(j);
        return ok;
    }
    return gto_int_exact_xyz(stream, g, desc);
}

// ---------------------------------------------------------------------------
// Jobs (md_gto_int.h)
// ---------------------------------------------------------------------------
// Without a far field: the exact evaluation, issued whole, and one mark
static md_gto_int_gpu_job_t* gto_int_exact_job(md_gpu_stream_t stream, const md_gto_int_gpu_charges* g, bool ok_issued) {
    if (!ok_issued) return NULL;
    md_gto_int_gpu_job_t* j = gto_int_job_create(stream, g, 0, GTO_INT_DEFAULT_WORK);
    if (!j) {
        md_gpu_stream_sync(stream);   // nothing to follow it by: the work issued must not outlive its caller unseen
        return NULL;
    }
    j->work_total = j->work_issued = 1;
    gto_int_job_mark(j);
    j->stage = GTO_INT_JOB_ISSUED;
    return j;
}

md_gto_int_gpu_job_t* md_gto_int_gpu_potential_job_begin(md_gpu_stream_t stream, const md_gto_int_gpu_potential_desc_t* desc) {
    md_gpu_storage_tex_t out;
    if (!gto_int_grid_desc_check(stream, desc, "md_gto_int_gpu_potential_job_begin", &out)) return NULL;
    const md_gto_int_gpu_charges* g = desc->charges;
    if (!g->num_nodes) return gto_int_exact_job(stream, g, gto_int_exact_grid(stream, g, desc, out));
    md_gto_int_gpu_job_t* j = gto_int_far_grid_job(stream, g, desc, out);
    if (j) md_gto_int_gpu_job_poll(j, 0.0);   // the GPU starts at once
    return j;
}

md_gto_int_gpu_job_t* md_gto_int_gpu_potential_xyz_job_begin(md_gpu_stream_t stream, const md_gto_int_gpu_potential_xyz_desc_t* desc) {
    if (!gto_int_xyz_desc_check(stream, desc, "md_gto_int_gpu_potential_xyz_job_begin")) return NULL;
    const md_gto_int_gpu_charges* g = desc->charges;
    if (!g->num_nodes || desc->num_xyz == 0) return gto_int_exact_job(stream, g, gto_int_exact_xyz(stream, g, desc));
    md_gto_int_gpu_job_t* j = gto_int_far_xyz_job(stream, g, desc);
    if (j) md_gto_int_gpu_job_poll(j, 0.0);
    return j;
}

md_gto_int_gpu_job_status_t md_gto_int_gpu_job_poll(md_gto_int_gpu_job_t* j, double budget_ms) {
    if (!j) return MD_GTO_INT_GPU_JOB_FAILED;
    const md_tick_t t0 = md_tick_now();
    for (;;) {
        gto_int_job_take_marks(j);
        if (j->stage == GTO_INT_JOB_FAILED) return MD_GTO_INT_GPU_JOB_FAILED;
        if (j->stage == GTO_INT_JOB_ISSUED && j->mark_head == j->mark_tail) {
            j->stage = GTO_INT_JOB_DONE;
            j->work_done = j->work_total;
            gto_int_job_log(j, "done");
        }
        if (j->stage == GTO_INT_JOB_DONE) return MD_GTO_INT_GPU_JOB_DONE;
        const bool more = j->stage == GTO_INT_JOB_SORT || j->stage == GTO_INT_JOB_RUN;
        if (more && (budget_ms < 0.0 || j->mark_tail - j->mark_head < j->in_flight)) {
            gto_int_job_piece(j);
            continue;
        }
        if (budget_ms < 0.0) {
            md_gpu_sync_wait(j->marks[j->mark_head % GTO_INT_JOB_MARKS]);
            continue;
        }
        if (md_tick_to_seconds(md_tick_now() - t0) * 1.0e3 >= budget_ms) return MD_GTO_INT_GPU_JOB_RUNNING;
    }
}

float md_gto_int_gpu_job_progress(const md_gto_int_gpu_job_t* j) {
    if (!j) return 0.0f;
    if (j->stage == GTO_INT_JOB_DONE) return 1.0f;
    return j->work_total ? (float)((double)j->work_done / (double)j->work_total) : 0.0f;
}

bool md_gto_int_gpu_job_end(md_gto_int_gpu_job_t* j) {
    if (!j) return false;
    const bool done = j->stage == GTO_INT_JOB_DONE;
    if (!done && j->stage != GTO_INT_JOB_FAILED) gto_int_job_log(j, "cancelled");
    gto_int_job_destroy(j);
    return done;
}

static bool gto_int_exact_grid(md_gpu_stream_t stream, const md_gto_int_gpu_charges* g, const md_gto_int_gpu_potential_desc_t* desc, md_gpu_storage_tex_t out) {
    const md_grid_t* grid = desc->grid;
    md_gpu_kernel_t k_resolve = gto_int_kernel(&gto_int_k_resolve, md_shader_eval_gto_int_potential_resolve_kernel());
    if (!k_resolve) {
        MD_LOG_ERROR("md_gto_int_gpu_potential_launch: kernels unavailable (md_gto_int_gpu_initialize not called?)");
        return false;
    }
    for (uint32_t L = 0; L <= g->max_order; ++L) {
        if (g->order_offset[L + 1] > g->order_offset[L] && !gto_int_order_kernel(L)) return false;   // logged by gto_int_kernel
    }

    const uint64_t budget = desc->work_per_dispatch ? desc->work_per_dispatch : GTO_INT_DEFAULT_WORK;
    const uint32_t dx = (uint32_t)grid->dim[0], dy = (uint32_t)grid->dim[1], dz = (uint32_t)grid->dim[2];
    const uint64_t plane = (uint64_t)dx * dy;

    // Slabs of whole z planes: bounded by the accumulator size, and by the budget so that a single
    // gaussian of the highest order present still fits one dispatch.
    uint64_t slab_vox = MD_MIN((uint64_t)GTO_INT_MAX_SLAB_VOXELS, budget / gto_int_cost(g->max_order));
    uint32_t slab_z   = (uint32_t)MD_CLAMP(slab_vox / plane, 1, dz);

    gto_int_potential_args_t a = {0};
    gto_int_index_to_world(&a.index_to_world, grid, desc->sample_offset, g->ref);
    a.num_points = g->num_points;
    a.operation  = (uint32_t)desc->op;
    a.gaussians  = g->buffer + g->off_gaussians;
    a.coeffs     = g->buffer + g->off_coeffs;
    a.boys       = g->buffer + g->off_boys;
    a.points     = g->buffer + g->off_points;
    a.out_tex    = out;

    // Every dispatch below reads what the previous one wrote; say so whatever mode the caller's
    // stream is in, and leave it as it was.
    const md_gpu_ordering_t prev_ordering = md_gpu_stream_set_ordering(stream, MD_GPU_ORDER_IMPLICIT);

    gto_int_pacer_t pacer = gto_int_pacer(stream, budget);
    md_gpu_temp_t scope = md_gpu_temp_begin(stream);
    const size_t accum_bytes = sizeof(uint32_t) * 2 * plane * slab_z;
    a.accum = md_gpu_temp_alloc(scope, MD_GPU_MEM_DEVICE, accum_bytes).gpu;
    if (!a.accum) {
        MD_LOG_ERROR("md_gto_int_gpu_potential_launch: failed to allocate %zu bytes of accumulator", accum_bytes);
    } else {
        for (uint32_t z0 = 0; z0 < dz; z0 += slab_z) {
            const uint32_t nz = MD_MIN(slab_z, dz - z0);
            const uint64_t nvox = plane * nz;
            a.box_off = (md_gpu_uint4){ 0, 0, z0, 0 };
            a.box_dim = (md_gpu_uint4){ dx, dy, nz, 0 };

            md_gpu_memset(stream, a.accum, 0, (size_t)(sizeof(uint32_t) * 2 * nvox));

            for (uint32_t L = 0; L <= g->max_order; ++L) {
                const uint32_t begin = g->order_offset[L], end = g->order_offset[L + 1];
                if (begin == end) continue;
                md_gpu_kernel_t k = gto_int_order_kernel(L);
                const uint64_t per = MD_MAX(1, budget / (nvox * gto_int_cost(L)));
                const uint32_t nh  = md_gto_int_num_hermite(L);
                const md_gpu_grid_t grid_groups = md_gpu_grid_for(k, dx, dy, nz);
                for (uint32_t first = begin; first < end; first += (uint32_t)MD_MIN(per, (uint64_t)(end - first))) {
                    a.first       = first;
                    a.count       = (uint32_t)MD_MIN(per, (uint64_t)(end - first));
                    a.coeff_first = g->coeff_first[L] + (first - begin) * nh;
                    md_gpu_launch(stream, k, grid_groups, &a, sizeof(a));
                    if (gto_int_pace(&pacer, nvox * a.count * gto_int_cost(L))) md_gpu_stream_flush(stream);
                }
            }

            md_gpu_launch(stream, k_resolve, md_gpu_grid_for(k_resolve, dx, dy, nz), &a, sizeof(a));
        }
        md_gpu_stream_flush(stream);
    }
    md_gpu_temp_end(scope);
    md_gpu_stream_set_ordering(stream, prev_ordering);
    return a.accum != 0;
}

static bool gto_int_exact_xyz(md_gpu_stream_t stream, const md_gto_int_gpu_charges* g, const md_gto_int_gpu_potential_xyz_desc_t* desc) {
    if (desc->num_xyz == 0) return true;
    md_gpu_kernel_t k_resolve = gto_int_kernel(&gto_int_k_xyz_resolve, md_shader_eval_gto_int_potential_xyz_resolve_kernel());
    if (!k_resolve) {
        MD_LOG_ERROR("md_gto_int_gpu_potential_xyz_launch: kernels unavailable (md_gto_int_gpu_initialize not called?)");
        return false;
    }
    for (uint32_t L = 0; L <= g->max_order; ++L) {
        if (g->order_offset[L + 1] > g->order_offset[L] && !gto_int_xyz_order_kernel(L)) return false;   // logged by gto_int_kernel
    }

    const uint64_t budget = desc->work_per_dispatch ? desc->work_per_dispatch : GTO_INT_DEFAULT_WORK;
    const uint32_t n = desc->num_xyz;
    // Batches of points: bounded by the accumulator size, and by the budget so that a single gaussian of
    // the highest order present still fits one dispatch
    const uint32_t batch = (uint32_t)MD_CLAMP(MD_MIN((uint64_t)GTO_INT_MAX_SLAB_VOXELS, budget / gto_int_cost(g->max_order)), 1, n);

    gto_int_potential_xyz_args_t a = {0};
    for (int k = 0; k < 3; ++k) a.ref[k] = (float)g->ref[k];
    a.num_points = g->num_points;
    a.xyz_stride = (desc->xyz_stride ? desc->xyz_stride : 12u) / 4u;
    a.xyz        = desc->xyz;
    a.gaussians  = g->buffer + g->off_gaussians;
    a.coeffs     = g->buffer + g->off_coeffs;
    a.boys       = g->buffer + g->off_boys;
    a.points     = g->buffer + g->off_points;
    a.out        = desc->out_potential;

    const md_gpu_ordering_t prev_ordering = md_gpu_stream_set_ordering(stream, MD_GPU_ORDER_IMPLICIT);

    gto_int_pacer_t pacer = gto_int_pacer(stream, budget);
    md_gpu_temp_t scope = md_gpu_temp_begin(stream);
    const size_t accum_bytes = sizeof(uint32_t) * 2 * (size_t)batch;
    a.accum = md_gpu_temp_alloc(scope, MD_GPU_MEM_DEVICE, accum_bytes).gpu;
    if (!a.accum) {
        MD_LOG_ERROR("md_gto_int_gpu_potential_xyz_launch: failed to allocate %zu bytes of accumulator", accum_bytes);
    } else {
        for (uint32_t p0 = 0; p0 < n; p0 += batch) {
            const uint32_t np = MD_MIN(batch, n - p0);
            a.xyz_first = p0;
            a.xyz_count = np;
            md_gpu_memset(stream, a.accum, 0, sizeof(uint32_t) * 2 * (size_t)np);

            for (uint32_t L = 0; L <= g->max_order; ++L) {
                const uint32_t begin = g->order_offset[L], end = g->order_offset[L + 1];
                if (begin == end) continue;
                md_gpu_kernel_t k = gto_int_xyz_order_kernel(L);
                const uint64_t per = MD_MAX(1, budget / ((uint64_t)np * gto_int_cost(L)));
                const uint32_t nh  = md_gto_int_num_hermite(L);
                const md_gpu_grid_t groups = md_gpu_grid_for(k, np, 1, 1);
                for (uint32_t first = begin; first < end; first += (uint32_t)MD_MIN(per, (uint64_t)(end - first))) {
                    a.first       = first;
                    a.count       = (uint32_t)MD_MIN(per, (uint64_t)(end - first));
                    a.coeff_first = g->coeff_first[L] + (first - begin) * nh;
                    md_gpu_launch(stream, k, groups, &a, sizeof(a));
                    if (gto_int_pace(&pacer, (uint64_t)np * a.count * gto_int_cost(L))) md_gpu_stream_flush(stream);
                }
            }
            md_gpu_launch(stream, k_resolve, md_gpu_grid_for(k_resolve, np, 1, 1), &a, sizeof(a));
        }
        md_gpu_stream_flush(stream);
    }
    md_gpu_temp_end(scope);
    md_gpu_stream_set_ordering(stream, prev_ordering);
    return a.accum != 0;
}

#endif
