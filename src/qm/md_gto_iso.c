// md_gto_iso.c - isosurface meshes of orbitals and densities, straight from the basis. See md_gto_iso.h.
//
// How it works, and why it can be trusted
// ---------------------------------------
// An orbital: psi = sum_g sum_n x^i y^j z^k R_gn(|d|^2), one group g per (atom, l) and one radial
// function R_gn per Cartesian component (all shells of an atom with the same l share the
// monomials). R_gn is 1D, so its range over an interval of rho = |d|^2 is exact from precomputed
// critical intervals between which it is monotone. That makes a cheap and tight bound of psi over
// any box (the GROUP bound): sum_n range(monomial over box) * range(R_n over the box's rho interval).
//
// A density: rho = sum_t w_t a_t b_t over orbital-like functions (see "Density fields"). Each
// function is bounded over a box from the AO ranges of the shells that reach it, and the terms as
// interval products (exact squares). Where the products come from (occupied MOs, NTO pairs, or a
// density matrix split here) only decides how many functions there are.
//
// An octree is built top down from the root cube (padded atom box, outside which the tails provably
// stay below iso / 2). A node is kept only when its bound admits +iso or -iso; contributions whose
// bound over a node is below a small epsilon are dropped for the subtree and carried as slack, which
// keeps the bound rigorous. The octree stops at bricks of 4^3 cells: past that point, evaluating
// every corner of a brick is cheaper than bounding smaller boxes.
//
// Surface Nets on the kept cells is the same mesh as Surface Nets on the full lattice (no crossing
// cell can be discarded), then every vertex is moved onto the true surface by Newton steps along
// the analytic gradient.
//
// Other orbital bounds (per primitive, Taylor order 1 and 2) are here too: they are tighter on small
// boxes but cost more than they save in the octree. unittest/test_gto_iso.c compares them, fuzzes
// every bound for containment, and holds the sparse mesh to the dense one, for orbitals and for
// densities.

#include <md_gto_iso.h>

#include <md_gto.h>
#include <md_gto_dmat.h>
#include <core/md_allocator.h>
#include <core/md_format.h>
#include <core/md_array.h>
#include <core/md_executor.h>
#include <core/md_log.h>
#include <core/md_os.h>
#include <core/md_sort.h>

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// ---------------------------------------------------------------------------------------------
// Intervals (no outward rounding; a relative slack is added where enclosures are finalized)
// ---------------------------------------------------------------------------------------------

typedef struct iv_t { double lo, hi; } iv_t;

static inline iv_t   iv(double lo, double hi)   { return (iv_t){lo, hi}; }
static inline iv_t   iv_pt(double x)            { return (iv_t){x, x}; }
static inline iv_t   iv_add(iv_t a, iv_t b)     { return (iv_t){a.lo + b.lo, a.hi + b.hi}; }
static inline double iv_mag(iv_t a)             { return fmax(fabs(a.lo), fabs(a.hi)); }
static inline double iv_width(iv_t a)           { return a.hi - a.lo; }
static inline iv_t   iv_widen(iv_t a, double e) { return (iv_t){a.lo - e, a.hi + e}; }
static inline bool   iv_contains(iv_t a, double x) { return a.lo <= x && x <= a.hi; }

static inline iv_t iv_scale(iv_t a, double s) {
    return s >= 0 ? (iv_t){a.lo * s, a.hi * s} : (iv_t){a.hi * s, a.lo * s};
}

static inline iv_t iv_mul(iv_t a, iv_t b) {
    const double p0 = a.lo * b.lo, p1 = a.lo * b.hi, p2 = a.hi * b.lo, p3 = a.hi * b.hi;
    return (iv_t){fmin(fmin(p0, p1), fmin(p2, p3)), fmax(fmax(p0, p1), fmax(p2, p3))};
}

static inline iv_t iv_hull(iv_t a, double x)  { return (iv_t){fmin(a.lo, x), fmax(a.hi, x)}; }
static inline iv_t iv_hull2(iv_t a, iv_t b)   { return (iv_t){fmin(a.lo, b.lo), fmax(a.hi, b.hi)}; }
static inline iv_t iv_isect(iv_t a, iv_t b)   { return (iv_t){fmax(a.lo, b.lo), fmin(a.hi, b.hi)}; }

// Exact range of x^n over [a.lo, a.hi]
static inline double iso_ipow(double x, int n) {
    double r = 1.0;
    for (int i = 0; i < n; ++i) r *= x;
    return r;
}

static inline iv_t iv_pow(iv_t a, int n) {
    if (n == 0) return iv_pt(1.0);
    if (n == 1) return a;
    const double pl = iso_ipow(a.lo, n), ph = iso_ipow(a.hi, n);
    if (n & 1) return (iv_t){pl, ph};
    if (a.lo >= 0) return (iv_t){pl, ph};
    if (a.hi <= 0) return (iv_t){ph, pl};
    return (iv_t){0.0, fmax(pl, ph)};
}

// ---------------------------------------------------------------------------------------------
// Small utilities: rng, u64 -> u32 hash map, dynamic arrays via md_array
// ---------------------------------------------------------------------------------------------

typedef struct iso_map_t {
    uint64_t* keys;   // stored as key+1, 0 = empty
    uint32_t* vals;
    uint32_t  cap;
    uint32_t  count;
} iso_map_t;

static inline uint64_t iso_hash64(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdull; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ull; x ^= x >> 33;
    return x;
}

static void iso_map_init(iso_map_t* m, uint32_t expected) {
    uint32_t cap = 64;
    while (cap < expected * 2) cap <<= 1;
    m->keys  = (uint64_t*)calloc(cap, sizeof(uint64_t));
    m->vals  = (uint32_t*)calloc(cap, sizeof(uint32_t));
    m->cap   = cap;
    m->count = 0;
}

static void iso_map_free(iso_map_t* m) { free(m->keys); free(m->vals); memset(m, 0, sizeof(*m)); }

static void iso_map_put(iso_map_t* m, uint64_t key, uint32_t val);

static void iso_map_grow(iso_map_t* m) {
    iso_map_t n;
    iso_map_init(&n, m->cap);
    for (uint32_t i = 0; i < m->cap; ++i) {
        if (m->keys[i]) iso_map_put(&n, m->keys[i] - 1, m->vals[i]);
    }
    iso_map_free(m);
    *m = n;
}

static void iso_map_put(iso_map_t* m, uint64_t key, uint32_t val) {
    if ((m->count + 1) * 2 > m->cap) iso_map_grow(m);
    uint32_t mask = m->cap - 1;
    uint32_t i = (uint32_t)iso_hash64(key) & mask;
    while (m->keys[i] && m->keys[i] != key + 1) i = (i + 1) & mask;
    if (!m->keys[i]) { m->keys[i] = key + 1; m->count++; }
    m->vals[i] = val;
}

static bool iso_map_get(const iso_map_t* m, uint64_t key, uint32_t* out) {
    if (!m->cap) return false;
    uint32_t mask = m->cap - 1;
    uint32_t i = (uint32_t)iso_hash64(key) & mask;
    while (m->keys[i]) {
        if (m->keys[i] == key + 1) { *out = m->vals[i]; return true; }
        i = (i + 1) & mask;
    }
    return false;
}

static inline uint64_t iso_key3(int x, int y, int z) {
    return ((uint64_t)(uint32_t)x) | ((uint64_t)(uint32_t)y << 21) | ((uint64_t)(uint32_t)z << 42);
}

static inline double iso_seconds_since(md_tick_t t0) { return md_tick_to_seconds(md_tick_now() - t0); }


// ---------------------------------------------------------------------------------------------
// The field: one MO, grouped by (atom, l)
// ---------------------------------------------------------------------------------------------
//
// Within one atom, every shell of angular momentum l shares the same Cartesian monomials, so the
// group sums to
//
//     psi_g(d) = sum_n  m_n(d) * R_n(|d|^2),   m_n = x^i y^j z^k,   R_n(rho) = sum_q w_nq exp(-a_q rho)
//
// with one radial function per Cartesian component n over the union of the group's exponents.
// This is where an MO cancels: 1s and 2s with opposite coefficients give R_n a radial node, and
// R_n is 1D, so its range over a rho interval is exact from its critical points.
// (Contractions on their own rarely cancel: segmented sets like def2 keep them single signed.)

#define ISO_MAX_PRIM 32
#define ISO_MAX_CART 15
#define ISO_NUM_CRIT 3   // critical intervals precomputed for g_0 (R), g_1 (R'), g_2 (R'')

// One critical interval of g_m: an interval in rho = |d|^2 that may contain a zero of g_{m+1},
// with a rigorous enclosure of g_m over it. Between critical intervals g_m is monotone.
typedef struct iso_crit_t {
    double lo, hi;
    iv_t   g;
} iso_crit_t;

typedef struct iso_shell_t {     // an (atom, l) group
    double  c[3];
    int     l, ncart, nprim, max_prim;
    double* alpha;                           // [nprim]; in the field's 'numbers', as the weights
    double* w;                               // [ncart][max_prim]: MO coeff * f(i,j,k) * contraction coeff (iso_weights)
    int8_t  ijk[ISO_MAX_CART][3];
    bool    live[ISO_MAX_CART];              // component has any nonzero weight (iso_field_reach; before it: may have)
    double  r2_cut;                          // |group| < ISO_EVAL_EPS beyond this squared radius (before it: DBL_MAX)
    int   (*crit_off)[ISO_NUM_CRIT];         // [ncart]; in the field's 'crit_at', with the critical intervals only
    int   (*crit_num)[ISO_NUM_CRIT];
    int     fn;                              // the function the group belongs to (0 for an orbital)
    int     site;                            // the (atom, l) it sits on: groups of one site share c, l, alpha
} iso_shell_t;

typedef struct iso_ao_radial_t {    // a contracted radial function and its l: what its shells share
    int    l, nprim;
    double alpha[ISO_MAX_PRIM];
    double coef[ISO_MAX_PRIM];
    double nrm[ISO_MAX_CART];
    int8_t ijk[ISO_MAX_CART][3];
    double r2_cut;                  // every AO of such a shell below ISO_EVAL_EPS beyond this
    double most;                    // the most any of its AOs is anywhere
    double most_k;                  // and with exp(ISO_AO_DECAY d) at the distance d: an AO is at most most_k exp(-ISO_AO_DECAY d)
} iso_ao_radial_t;

#define ISO_AO_DECAY 0.5

// What an orbital was made of, kept: the CPU's evaluation takes its groups, made of it when they are first asked for
// (iso_field_with_groups), the GPU its shells.
typedef struct iso_orbital_t {
    md_gto_basis_t basis;           // copied, its arrays in one allocation (shells)
    float*         xyz;             // bohr, packed
    size_t         num_atoms;
    double*        coeff;           // [the AOs]
    int*           radial;          // [num_shells] which of these a shell's radial function is
    iso_ao_radial_t* ao_radial;     // md_array: the distinct ones
    double*        size;            // [of them] the sum over its shells' AOs of |coefficient| |normalization|; NULL where its
                                    // shells' exponents are not theirs alone within their groups
} iso_orbital_t;

struct iso_density_t;
struct iso_composite_t;

// An orbital: the groups of one function. A density: the groups of all its functions, ordered by
// site, plus the density description (dens) that says how they combine; see "Density fields" below.
typedef struct iso_field_t {
    iso_shell_t* shells;     // md_array
    double*      numbers;    // the groups' exponents and weights, one block; NULL where they are another field's
    iso_crit_t*  crit;       // md_array, shared storage
    int        (*crit_at)[ISO_NUM_CRIT];    // where each component's are in it, and how many
    bool         has_reach;  // the groups' live and r2_cut are made (iso_field_reach)
    bool         has_crit;   // the critical intervals are there (iso_field_crits): what the bounds read
    int          num_shells;
    int          num_input_shells;
    double       atom_min[3], atom_max[3];
    char         name[64];
    iso_orbital_t* of;            // an orbital made by md_gto_iso_field_create, which has no groups; owned
    struct iso_density_t* dens;   // NULL for an orbital; owned
    struct iso_composite_t* comp; // a function of other fields (see "Composite fields"); owned, and its fields
} iso_field_t;

#define ISO_EVAL_EPS 1.0e-12

// The weights of component n
static inline double* iso_weights(const iso_shell_t* s, int n) {
    return s->w + (size_t)n * s->max_prim;
}

static inline double iso_gw(const iso_shell_t* s, int q, int n, int m) {
    const double a = s->alpha[q], w = iso_weights(s, n)[q];
    return (m == 0) ? w : (m == 1) ? -a * w : (m == 2) ? a * a * w : -a * a * a * w;
}

// g_m(rho) = d^m/drho^m R_n(rho)
static inline double iso_g(const iso_shell_t* s, int n, int m, double rho) {
    double r = 0.0;
    for (int q = 0; q < s->nprim; ++q) r += iso_gw(s, q, n, m) * exp(-s->alpha[q] * rho);
    return r;
}

// Naive enclosure of g_m over [u, v]: every term is monotone in rho, so each is exact on its own.
static inline iv_t iso_g_naive(const iso_shell_t* s, int n, int m, double u, double v) {
    iv_t r = iv_pt(0.0);
    for (int q = 0; q < s->nprim; ++q) {
        const double w = iso_gw(s, q, n, m);
        const double eu = w * exp(-s->alpha[q] * u), ev = w * exp(-s->alpha[q] * v);
        r = iv_add(r, iv(fmin(eu, ev), fmax(eu, ev)));
    }
    return r;
}

static void iso_crit_search(iso_field_t* f, const iso_shell_t* s, int n, int m, int first, double u, double v, int depth) {
    const iv_t d = iso_g_naive(s, n, m + 1, u, v);
    if (d.lo > 0.0 || d.hi < 0.0) return;   // g_{m+1} has no zero, g_m is monotone here
    // every term underflowed to 0 at both ends (a steep primitive, alpha rho past ~745): g_m is 0 here as computed, and
    // splitting would never find a sign. Without this a single primitive of a large exponent recurses over 2^70 halves.
    if (d.lo == 0.0 && d.hi == 0.0) return;
    if (depth >= 70 || (v - u) <= 1.0e-13 * (1.0 + v)) {
        iso_crit_t c = {u, v, iso_g_naive(s, n, m, u, v)};
        if ((int)md_array_size(f->crit) > first && md_array_last(f->crit)->hi >= u) {
            iso_crit_t* last = md_array_last(f->crit);
            last->hi = v;
            last->g  = iv_hull2(last->g, c.g);
        } else {
            md_array_push(f->crit, c, md_get_heap_allocator());
        }
        return;
    }
    const double mid = 0.5 * (u + v);
    iso_crit_search(f, s, n, m, first, u, mid, depth + 1);
    iso_crit_search(f, s, n, m, first, mid, v, depth + 1);
}

// Beyond rho_end the smallest exponent term of g_{m+1} dominates the sum of all the others, so
// g_{m+1} cannot change sign there. The ratio others/dominant only decreases with rho.
static double iso_crit_rho_end(const iso_shell_t* s, int n, int m1) {
    int qmin = -1;
    for (int q = 0; q < s->nprim; ++q) if (iso_weights(s, n)[q] != 0.0 && (qmin < 0 || s->alpha[q] < s->alpha[qmin])) qmin = q;
    if (qmin < 0) return 0.0;
    const double amin = s->alpha[qmin];
    const double wmin = fabs(iso_gw(s, qmin, n, m1));
    for (double rho = 1.0; rho < 1.0e7; rho *= 2.0) {
        double others = 0.0;
        for (int q = 0; q < s->nprim; ++q) {
            if (q == qmin) continue;
            others += fabs(iso_gw(s, q, n, m1)) * exp(-(s->alpha[q] - amin) * rho);
        }
        if (others < 0.5 * wmin) return rho;
    }
    return 1.0e7;
}

// Range of g_m over [u, v], exact up to the width of a critical interval.
static inline iv_t iso_g_range(const iso_field_t* f, const iso_shell_t* s, int n, int m, double u, double v) {
    MD_ASSERT(f->has_crit);
    iv_t r = iv_pt(iso_g(s, n, m, u));
    r = iv_hull(r, iso_g(s, n, m, v));
    const iso_crit_t* c = f->crit + s->crit_off[n][m];
    for (int i = 0; i < s->crit_num[n][m]; ++i) {
        if (c[i].hi >= u && c[i].lo <= v) r = iv_hull2(r, c[i].g);
    }
    return r;
}

// The tail of a group, or of the sum of groups with the same l and exponents: r^l sum_q w_q exp(-a_q r^2), w_q the sum of
// the |weights| of exponent q over the components. It bounds |group| at distance r, and beyond r0, where the last of its
// terms has its maximum, it only decreases.
typedef struct iso_tail_fn_t {
    int           l, nprim;
    const double* alpha;
    double        w[ISO_MAX_PRIM];
    double        r0;
} iso_tail_fn_t;

static double iso_shell_tail_r0(const iso_shell_t* s) {
    double amin = DBL_MAX;
    for (int q = 0; q < s->nprim; ++q) amin = MD_MIN(amin, s->alpha[q]);
    return sqrt(s->l / (2.0 * amin));
}

static void iso_tail_fn_init(iso_tail_fn_t* t, const iso_shell_t* s) {
    t->l = s->l;
    t->nprim = s->nprim;
    t->alpha = s->alpha;
    t->r0 = iso_shell_tail_r0(s);
    for (int q = 0; q < s->nprim; ++q) t->w[q] = 0.0;
}

static void iso_tail_fn_add(iso_tail_fn_t* t, const iso_shell_t* s) {
    for (int n = 0; n < s->ncart; ++n) for (int q = 0; q < s->nprim; ++q) t->w[q] += fabs(iso_weights(s, n)[q]);
}

static double iso_tail_fn_at(const iso_tail_fn_t* t, double r) {
    double sum = 0.0;
    for (int q = 0; q < t->nprim; ++q) sum += t->w[q] * exp(-t->alpha[q] * r * r);
    return pow(r, t->l) * sum;
}

// At least ln x (x > 0), by less than 0.06: x = 2^e m, 1 <= m < 2, and ln m <= (m - 1/m) / 2
static inline double iso_log_up(double x) {
    uint64_t bits;
    md_memcpy(&bits, &x, sizeof(bits));
    const int e = (int)(bits >> 52) - 1023;
    bits = (bits & 0xFFFFFFFFFFFFFull) | 0x3FF0000000000000ull;
    double m;
    md_memcpy(&m, &bits, sizeof(m));
    return 0.6931471805599454 * e + 0.5 * (m - 1.0 / m) + 1.0e-12;
}

// A squared radius beyond which the tail is at most eps, close to the least. From x0 = r^2 on, the terms are at most what they
// are at x0 times exp(-a (r^2 - x0)), a the smallest exponent, so the tail is at most W r^l exp(-a r^2) with W = sum_q w_q
// exp(-(a_q - a) x0): x0 where a's own term gets to eps, and there the others hardly count. That is at eps where
// g(x) = a x - l / 2 ln x - ln(W / eps) is 0; g is convex, so a Newton step from where it grows lands at the zero or beyond.
// The logarithms and exponentials are bounds from above (exp(-y) <= 1 / (1 + y + y^2 / 2)), and so then is the radius: a
// field has a group per atom and l, and is made every frame of a trajectory.
static double iso_tail_fn_reach2(const iso_tail_fn_t* t, double eps) {
    const double r02 = t->r0 * t->r0;
    int qa = -1;
    for (int q = 0; q < t->nprim; ++q) if (t->w[q] > 0.0 && (qa < 0 || t->alpha[q] < t->alpha[qa])) qa = q;
    if (qa < 0) return r02;
    const double a = t->alpha[qa];
    const double xa = iso_log_up(t->w[qa] / eps) / a, x0 = MD_MAX(xa, 0.0);
    double W = 0.0;
    for (int q = 0; q < t->nprim; ++q) {
        const double y = (t->alpha[q] - a) * x0;
        W += t->w[q] / (1.0 + y + 0.5 * y * y);
    }
    const double L = iso_log_up(W / eps);
    if (t->l == 0) return MD_MAX(L / a, x0);
    const double x = MD_MAX(L / a, 2.0 * r02), least = MD_MAX(x0, r02);
    const double r2 = x - (a * x - 0.5 * t->l * iso_log_up(x) - L) / (a - 0.5 * t->l / x);
    return MD_MAX(r2, least);
}

static void iso_density_free(struct iso_density_t* d);

static void iso_field_free(iso_field_t* f) {
    md_array_free(f->shells, md_get_heap_allocator());
    md_array_free(f->crit, md_get_heap_allocator());
    free(f->numbers);
    free(f->crit_at);
    if (f->of) {
        free(f->of->basis.shells);
        free(f->of->xyz);
        free(f->of->coeff);
        free(f->of->radial);
        free(f->of->size);
        md_array_free(f->of->ao_radial, md_get_heap_allocator());
        free(f->of);
    }
    if (f->dens) iso_density_free(f->dens);
    free(f->comp);
    memset(f, 0, sizeof(*f));
}

// Which components of the group have a weight, and how far it reaches
static void iso_shell_finish(iso_shell_t* s) {
    for (int n = 0; n < s->ncart; ++n) {
        s->live[n] = false;
        for (int q = 0; q < s->nprim; ++q) s->live[n] |= iso_weights(s, n)[q] != 0.0;
    }
    iso_tail_fn_t t;
    iso_tail_fn_init(&t, s);
    iso_tail_fn_add(&t, s);
    s->r2_cut = iso_tail_fn_reach2(&t, ISO_EVAL_EPS);
}

// The groups' reach is for the CPU's evaluation, which without it is as right but slower.
static void iso_field_reach(iso_field_t* f) {
    for (int si = 0; si < f->num_shells; ++si) iso_shell_finish(&f->shells[si]);
    f->has_reach = true;
}

// Critical intervals of g_0 .. g_(orders-1) for every live component of every group: what the bounds over a box need, and
// the most of what a field costs, so only where there are bounds to be taken (the CPU's octree, the radial functions of a
// density or a GPU set).
static void iso_field_crits(iso_field_t* f, int orders) {
    if (!f->has_reach) iso_field_reach(f);
    size_t num_cart = 0;
    for (int si = 0; si < f->num_shells; ++si) num_cart += f->shells[si].ncart;
    free(f->crit_at);
    f->crit_at = malloc(sizeof(*f->crit_at) * (2 * num_cart + 1));
    size_t at = 0;
    for (int si = 0; si < f->num_shells; ++si) {
        iso_shell_t* s = &f->shells[si];
        s->crit_off = f->crit_at + at;
        s->crit_num = f->crit_at + num_cart + at;
        at += s->ncart;
        for (int n = 0; n < s->ncart; ++n) {
            for (int m = 0; m < ISO_NUM_CRIT; ++m) {
                const int first = (int)md_array_size(f->crit);
                s->crit_off[n][m] = first;
                if (s->live[n] && m < orders) {
                    const double rho_end = iso_crit_rho_end(s, n, m + 1);
                    if (rho_end > 0.0) iso_crit_search(f, s, n, m, first, 0.0, rho_end, 0);
                }
                s->crit_num[n][m] = (int)md_array_size(f->crit) - first;
            }
        }
    }
    f->has_crit = true;
}

// Builds the field from a basis, positions (bohr) and one Cartesian AO coefficient vector: its groups, without their reach
// (iso_field_reach) and critical intervals (iso_field_crits)
static bool iso_field_init_groups(iso_field_t* f, const md_gto_basis_t* basis, const float* atom_xyz, size_t num_atoms, const double* ao_coeffs, const char* name) {
    memset(f, 0, sizeof(*f));
    md_snprintf(f->name, sizeof(f->name), "%s", name);
    md_allocator_i* heap = md_get_heap_allocator();
    f->num_input_shells = (int)basis->num_shells;

    for (int k = 0; k < 3; ++k) { f->atom_min[k] = DBL_MAX; f->atom_max[k] = -DBL_MAX; }
    for (size_t a = 0; a < num_atoms; ++a) {
        for (int k = 0; k < 3; ++k) {
            f->atom_min[k] = MD_MIN(f->atom_min[k], atom_xyz[3 * a + k]);
            f->atom_max[k] = MD_MAX(f->atom_max[k], atom_xyz[3 * a + k]);
        }
    }

    // group index per (atom, l), before there is one -1 - (the primitives of its shells)
    const int L1 = MD_GTO_MAX_ANGULAR_MOMENTUM + 1;
    int* group_of = (int*)malloc(sizeof(int) * num_atoms * L1);
    for (size_t i = 0; i < num_atoms * L1; ++i) group_of[i] = -1;
    size_t num_groups = 0, num_numbers = 0;
    for (uint32_t si = 0; si < basis->num_shells; ++si) {
        const md_gto_shell_t* sh = &basis->shells[si];
        if (sh->l > MD_GTO_MAX_ANGULAR_MOMENTUM) break;
        int* gi = &group_of[sh->atom_idx * L1 + sh->l];
        num_groups  += *gi == -1;
        num_numbers += (size_t)sh->num_primitives * (1 + md_gto_num_cart_ao(sh->l));
        *gi -= (int)sh->num_primitives;
    }
    md_array_ensure(f->shells, num_groups, heap);
    f->numbers = (double*)calloc(num_numbers + 1, sizeof(double));
    double* numbers = f->numbers;

    double norm[MD_GTO_MAX_ANGULAR_MOMENTUM + 1][ISO_MAX_CART];
    for (uint32_t l = 0; l <= MD_GTO_MAX_ANGULAR_MOMENTUM; ++l) {
        for (uint32_t n = 0; n < md_gto_num_cart_ao(l); ++n) {
            int i, j, k;
            md_gto_cart_ijk(&i, &j, &k, l, n);
            norm[l][n] = md_gto_cart_norm_factor(i, j, k);
        }
    }

    size_t ao_idx = 0;
    bool ok = true;
    for (uint32_t si = 0; si < basis->num_shells; ++si) {
        const md_gto_shell_t* sh = &basis->shells[si];
        const int ncart = (int)md_gto_num_cart_ao(sh->l);
        if (sh->l > MD_GTO_MAX_ANGULAR_MOMENTUM) { ok = false; break; }

        bool any = false;
        for (int n = 0; n < ncart; ++n) any |= ao_coeffs[ao_idx + n] != 0.0;
        if (!any) { ao_idx += ncart; continue; }

        int* gi = &group_of[sh->atom_idx * L1 + sh->l];
        if (*gi < 0) {
            iso_shell_t g = {0};
            g.l = (int)sh->l;
            g.ncart = ncart;
            g.max_prim = -1 - *gi;
            g.alpha = numbers;
            g.w = numbers + g.max_prim;
            numbers += (size_t)g.max_prim * (1 + ncart);
            g.site = (int)md_array_size(f->shells);
            g.r2_cut = DBL_MAX;
            for (int k = 0; k < 3; ++k) g.c[k] = atom_xyz[3 * sh->atom_idx + k];
            for (int n = 0; n < ncart; ++n) {
                int i, j, k;
                g.live[n] = true;
                md_gto_cart_ijk(&i, &j, &k, sh->l, (uint32_t)n);
                g.ijk[n][0] = (int8_t)i; g.ijk[n][1] = (int8_t)j; g.ijk[n][2] = (int8_t)k;
            }
            *gi = (int)md_array_size(f->shells);
            md_array_push(f->shells, g, heap);
        }
        iso_shell_t* g = &f->shells[*gi];
        double x[ISO_MAX_CART];
        for (int n = 0; n < ncart; ++n) x[n] = ao_coeffs[ao_idx + n] * norm[sh->l][n];
        for (uint32_t p = 0; p < sh->num_primitives; ++p) {
            const double a = basis->alpha[sh->primitive_offset + p];
            const double c = basis->coeff[sh->primitive_offset + p];
            int q = 0;
            while (q < g->nprim && g->alpha[q] != a) ++q;
            if (q == g->nprim) {
                if (g->nprim == ISO_MAX_PRIM) { ok = false; break; }
                g->alpha[g->nprim++] = a;
            }
            for (int n = 0; n < ncart; ++n) iso_weights(g, n)[q] += x[n] * c;
        }
        ao_idx += ncart;
    }
    free(group_of);
    if (!ok) return false;
    f->num_shells = (int)md_array_size(f->shells);
    return true;
}

// An orbital's groups for the CPU, which the field itself is made without: one on its way to the GPU, every frame of a
// trajectory, has no use for them. own: they and their reach, freed by iso_field_free; empty, and returned is f, where f was
// not made without them. NULL when they cannot be made (logged).
static const iso_field_t* iso_field_with_groups(iso_field_t* own, const iso_field_t* f) {
    memset(own, 0, sizeof(*own));
    if (!f->of) return f;
    const iso_orbital_t* o = f->of;
    if (!iso_field_init_groups(own, &o->basis, o->xyz, o->num_atoms, o->coeff, f->name)) {
        MD_LOG_ERROR("md_gto_iso: an orbital of more than %d exponents for one atom and angular momentum is evaluated on the GPU only", ISO_MAX_PRIM);
        iso_field_free(own);
        memset(own, 0, sizeof(*own));
        return NULL;
    }
    iso_field_reach(own);
    return own;
}

// And with them
static bool iso_field_init(iso_field_t* f, const md_gto_basis_t* basis, const float* atom_xyz, size_t num_atoms, const double* ao_coeffs, const char* name) {
    if (!iso_field_init_groups(f, basis, atom_xyz, num_atoms, ao_coeffs, name)) return false;
    iso_field_crits(f, ISO_NUM_CRIT);
    return true;
}

// ---------------------------------------------------------------------------------------------
// Point evaluation: value, gradient, Hessian (xx, yy, zz, xy, xz, yz)
// ---------------------------------------------------------------------------------------------

static inline void iso_powers(double* out, double x, int l) {
    out[0] = 1.0;
    for (int i = 1; i <= l; ++i) out[i] = out[i - 1] * x;
}

// order 0: value, 1: + gradient, 2: + Hessian. Accumulates into val/grad/hess.
static inline void iso_shell_eval(const iso_shell_t* s, const double p[3], int order, double* val, double grad[3], double hess[6]) {
    static const int ia[6] = {0, 1, 2, 0, 0, 1};
    static const int ib[6] = {0, 1, 2, 1, 2, 2};
    const double d[3] = {p[0] - s->c[0], p[1] - s->c[1], p[2] - s->c[2]};
    const double rho = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];

    double e[ISO_MAX_PRIM];
    for (int q = 0; q < s->nprim; ++q) e[q] = exp(-s->alpha[q] * rho);

    double px[MD_GTO_MAX_ANGULAR_MOMENTUM + 1], py[MD_GTO_MAX_ANGULAR_MOMENTUM + 1], pz[MD_GTO_MAX_ANGULAR_MOMENTUM + 1];
    iso_powers(px, d[0], s->l);
    iso_powers(py, d[1], s->l);
    iso_powers(pz, d[2], s->l);

    for (int n = 0; n < s->ncart; ++n) {
        if (!s->live[n]) continue;
        const double* w = iso_weights(s, n);
        double R = 0, R1 = 0, R2 = 0;
        for (int q = 0; q < s->nprim; ++q) {
            const double t = w[q] * e[q];
            const double a = s->alpha[q];
            R  += t;
            R1 -= a * t;
            R2 += a * a * t;
        }
        const int i = s->ijk[n][0], j = s->ijk[n][1], k = s->ijk[n][2];
        const double M = px[i] * py[j] * pz[k];
        *val += M * R;
        if (order >= 1) {
            const double Mg[3] = {i ? i * px[i - 1] * py[j] * pz[k] : 0.0,
                                  j ? j * px[i] * py[j - 1] * pz[k] : 0.0,
                                  k ? k * px[i] * py[j] * pz[k - 1] : 0.0};
            const double gR[3] = {2 * d[0] * R1, 2 * d[1] * R1, 2 * d[2] * R1};
            for (int a = 0; a < 3; ++a) grad[a] += Mg[a] * R + M * gR[a];
            if (order >= 2) {
                const double Mh[6] = {i > 1 ? i * (i - 1) * px[i - 2] * py[j] * pz[k] : 0.0,
                                      j > 1 ? j * (j - 1) * px[i] * py[j - 2] * pz[k] : 0.0,
                                      k > 1 ? k * (k - 1) * px[i] * py[j] * pz[k - 2] : 0.0,
                                      (i && j) ? i * j * px[i - 1] * py[j - 1] * pz[k] : 0.0,
                                      (i && k) ? i * k * px[i - 1] * py[j] * pz[k - 1] : 0.0,
                                      (j && k) ? j * k * px[i] * py[j - 1] * pz[k - 1] : 0.0};
                for (int h = 0; h < 6; ++h) {
                    const int a = ia[h], b = ib[h];
                    const double HR = (a == b ? 2 * R1 : 0.0) + 4 * R2 * d[a] * d[b];
                    hess[h] += Mh[h] * R + Mg[a] * gR[b] + gR[a] * Mg[b] + M * HR;
                }
            }
        }
    }
}

static void iso_density_eval(const struct iso_density_t* d, const double p[3], int order, double* val, double grad[3]);
static void iso_composite_eval(const struct iso_composite_t* c, const double p[3], int order, double* val, double grad[3]);

// Full field at a point. active == NULL means all groups with the point evaluation cutoff applied.
// A density ignores 'active' and has no Hessian (order <= 1).
static inline void iso_eval(const iso_field_t* f, const int* active, int num_active, const double p[3], int order, double* val, double grad[3], double hess[6]) {
    *val = 0;
    double g_dummy[3], h_dummy[6];
    if (!grad) grad = g_dummy;
    if (!hess) hess = h_dummy;
    grad[0] = grad[1] = grad[2] = 0;
    for (int h = 0; h < 6; ++h) hess[h] = 0;
    if (f->comp) {
        iso_composite_eval(f->comp, p, order, val, grad);
        return;
    }
    if (f->dens) {
        iso_density_eval(f->dens, p, order, val, grad);
        return;
    }
    MD_ASSERT(!f->of);      // an orbital made without its groups, which would be 0 here (iso_field_with_groups)
    if (active) {
        for (int i = 0; i < num_active; ++i) iso_shell_eval(&f->shells[active[i]], p, order, val, grad, hess);
    } else {
        for (int i = 0; i < f->num_shells; ++i) {
            const iso_shell_t* s = &f->shells[i];
            const double dx = p[0] - s->c[0], dy = p[1] - s->c[1], dz = p[2] - s->c[2];
            if (dx * dx + dy * dy + dz * dz > s->r2_cut) continue;
            iso_shell_eval(s, p, order, val, grad, hess);
        }
    }
}

static inline double iso_value(const iso_field_t* f, const double p[3]) {
    double v;
    iso_eval(f, NULL, 0, p, 0, &v, NULL, NULL);
    return v;
}

// ---------------------------------------------------------------------------------------------
// Bounds over an axis aligned box
// ---------------------------------------------------------------------------------------------

enum {
    ISO_BOUND_PRIM = 0,
    ISO_BOUND_SHELL,
    ISO_BOUND_T1,
    ISO_BOUND_T2,
    ISO_BOUND_BEST,
    ISO_BOUND_COUNT
};


typedef struct iso_encl_t {
    iv_t   e[ISO_BOUND_COUNT];
    double mag;     // sum over shells of max|psi_s| over the box (scale for rounding slack)
    double grad_mag;// bound on |grad psi| over the box (when T1 is computed)
    double hess_diag[3]; // bounds on |d2 psi / dx_a^2| over the box (when T2 is computed)
} iso_encl_t;

// Exact range of t^n exp(-a t^2) over [b.lo, b.hi]
static inline iv_t iso_prim1d_range(int n, double a, iv_t b) {
    double lo = DBL_MAX, hi = -DBL_MAX;
#define ISO_CAND(t) do { const double _t = (t); const double _v = pow(_t, n) * exp(-a * _t * _t); lo = fmin(lo, _v); hi = fmax(hi, _v); } while (0)
    ISO_CAND(b.lo);
    ISO_CAND(b.hi);
    if (b.lo < 0.0 && b.hi > 0.0) ISO_CAND(0.0);
    if (n > 0) {
        const double t = sqrt(n / (2.0 * a));
        if (iv_contains(b, t))  ISO_CAND(t);
        if (iv_contains(b, -t)) ISO_CAND(-t);
    }
#undef ISO_CAND
    return iv(lo, hi);
}

typedef struct iso_box_t {
    double lo[3], hi[3];
} iso_box_t;

typedef struct iso_shell_box_t {
    iv_t   D[3];
    double rho_lo, rho_hi;
    iv_t   pw[3][MD_GTO_MAX_ANGULAR_MOMENTUM + 1];
    double eu[ISO_MAX_PRIM], ev[ISO_MAX_PRIM];   // exp(-a_q rho_lo), exp(-a_q rho_hi): shared by every component and order
} iso_shell_box_t;

static inline void iso_shell_box(iso_shell_box_t* sb, const iso_shell_t* s, const double c[3], const iso_box_t* b) {
    sb->rho_lo = 0.0;
    sb->rho_hi = 0.0;
    for (int a = 0; a < 3; ++a) {
        sb->D[a] = iv(b->lo[a] - c[a], b->hi[a] - c[a]);
        const double l2 = sb->D[a].lo * sb->D[a].lo, h2 = sb->D[a].hi * sb->D[a].hi;
        if (!iv_contains(sb->D[a], 0.0)) sb->rho_lo += fmin(l2, h2);
        sb->rho_hi += fmax(l2, h2);
        for (int n = 0; n <= s->l; ++n) sb->pw[a][n] = iv_pow(sb->D[a], n);
    }
    for (int q = 0; q < s->nprim; ++q) {
        sb->eu[q] = exp(-s->alpha[q] * sb->rho_lo);
        sb->ev[q] = exp(-s->alpha[q] * sb->rho_hi);
    }
}

// iso_g_range over the box's [rho_lo, rho_hi], from the shared exponentials.
static inline iv_t iso_g_range_sb(const iso_field_t* f, const iso_shell_t* s, const iso_shell_box_t* sb, int n, int m) {
    MD_ASSERT(f->has_crit);
    double gu = 0.0, gv = 0.0;
    for (int q = 0; q < s->nprim; ++q) {
        const double w = iso_gw(s, q, n, m);
        gu += w * sb->eu[q];
        gv += w * sb->ev[q];
    }
    iv_t r = iv(fmin(gu, gv), fmax(gu, gv));
    const iso_crit_t* c = f->crit + s->crit_off[n][m];
    for (int i = 0; i < s->crit_num[n][m]; ++i) {
        if (c[i].hi >= sb->rho_lo && c[i].lo <= sb->rho_hi) r = iv_hull2(r, c[i].g);
    }
    return r;
}

static inline iv_t iso_mono(const iso_shell_box_t* sb, int i, int j, int k) {
    if (i < 0 || j < 0 || k < 0) return iv_pt(0.0);
    return iv_mul(iv_mul(sb->pw[0][i], sb->pw[1][j]), sb->pw[2][k]);
}

// GROUP bound of one (atom, l) group over the box: sum_n range(m_n) * range(R_n).
static inline iv_t iso_group_interval_sb(const iso_field_t* f, const iso_shell_t* s, const iso_shell_box_t* sb) {
    iv_t r = iv_pt(0.0);
    for (int n = 0; n < s->ncart; ++n) {
        if (!s->live[n]) continue;
        const iv_t R = iso_g_range_sb(f, s, sb, n, 0);
        r = iv_add(r, iv_mul(iso_mono(sb, s->ijk[n][0], s->ijk[n][1], s->ijk[n][2]), R));
    }
    return r;
}

static inline iv_t iso_group_interval(const iso_field_t* f, const iso_shell_t* s, const iso_box_t* b) {
    iso_shell_box_t sb;
    iso_shell_box(&sb, s, s->c, b);
    return iso_group_interval_sb(f, s, &sb);
}

// Computes the enclosures selected by 'mask' (bit per ISO_BOUND_*) over the active shells.
// 'slack' is the carried bound of shells dropped higher up the tree.
static void iso_enclose(iso_encl_t* out, const iso_field_t* f, const int* active, int num_active, double slack, const iso_box_t* b, uint32_t mask) {
    const bool want_prim  = mask & (1u << ISO_BOUND_PRIM);
    const bool want_shell = mask & ((1u << ISO_BOUND_SHELL) | (1u << ISO_BOUND_BEST));
    const bool want_t1    = mask & ((1u << ISO_BOUND_T1) | (1u << ISO_BOUND_BEST));
    const bool want_t2    = mask & ((1u << ISO_BOUND_T2) | (1u << ISO_BOUND_BEST));

    iv_t prim = iv_pt(0.0), shell = iv_pt(0.0);
    iv_t G[3] = {iv_pt(0), iv_pt(0), iv_pt(0)};
    iv_t H[6] = {iv_pt(0), iv_pt(0), iv_pt(0), iv_pt(0), iv_pt(0), iv_pt(0)};
    double mag = 0.0;

    static const int ia[6] = {0, 1, 2, 0, 0, 1};
    static const int ib[6] = {0, 1, 2, 1, 2, 2};

    for (int si = 0; si < num_active; ++si) {
        const iso_shell_t* s = &f->shells[active[si]];
        iso_shell_box_t sb;
        iso_shell_box(&sb, s, s->c, b);

        if (want_prim) {
            iv_t pr[3][MD_GTO_MAX_ANGULAR_MOMENTUM + 1][ISO_MAX_PRIM];
            for (int a = 0; a < 3; ++a) for (int e = 0; e <= s->l; ++e) for (int q = 0; q < s->nprim; ++q) pr[a][e][q] = iso_prim1d_range(e, s->alpha[q], sb.D[a]);
            for (int n = 0; n < s->ncart; ++n) {
                if (!s->live[n]) continue;
                const int i = s->ijk[n][0], j = s->ijk[n][1], k = s->ijk[n][2];
                for (int q = 0; q < s->nprim; ++q) {
                    if (iso_weights(s, n)[q] == 0.0) continue;
                    const iv_t t = iv_mul(iv_mul(pr[0][i][q], pr[1][j][q]), pr[2][k][q]);
                    prim = iv_add(prim, iv_scale(t, iso_weights(s, n)[q]));
                }
            }
        }

        iv_t DD[6];
        if (want_t2) {
            for (int h = 0; h < 6; ++h) DD[h] = (ia[h] == ib[h]) ? iv_pow(sb.D[ia[h]], 2) : iv_mul(sb.D[ia[h]], sb.D[ib[h]]);
        }

        for (int n = 0; n < s->ncart; ++n) {
            if (!s->live[n]) continue;
            const int i = s->ijk[n][0], j = s->ijk[n][1], k = s->ijk[n][2];
            const iv_t M = iso_mono(&sb, i, j, k);
            const iv_t R = iso_g_range_sb(f, s, &sb, n, 0);
            const iv_t MR = iv_mul(M, R);
            mag += iv_mag(MR);
            if (want_shell) shell = iv_add(shell, MR);
            if (!(want_t1 || want_t2)) continue;

            const iv_t Mg[3] = {iv_scale(iso_mono(&sb, i - 1, j, k), i), iv_scale(iso_mono(&sb, i, j - 1, k), j), iv_scale(iso_mono(&sb, i, j, k - 1), k)};
            const iv_t R1 = iso_g_range_sb(f, s, &sb, n, 1);
            iv_t gR[3];
            for (int a = 0; a < 3; ++a) gR[a] = iv_scale(iv_mul(sb.D[a], R1), 2.0);
            if (want_t1) {
                for (int a = 0; a < 3; ++a) G[a] = iv_add(G[a], iv_add(iv_mul(Mg[a], R), iv_mul(M, gR[a])));
            }
            if (want_t2) {
                const iv_t R2 = iso_g_range_sb(f, s, &sb, n, 2);
                const iv_t Mh[6] = {iv_scale(iso_mono(&sb, i - 2, j, k), i * (i - 1)), iv_scale(iso_mono(&sb, i, j - 2, k), j * (j - 1)),
                                    iv_scale(iso_mono(&sb, i, j, k - 2), k * (k - 1)), iv_scale(iso_mono(&sb, i - 1, j - 1, k), i * j),
                                    iv_scale(iso_mono(&sb, i - 1, j, k - 1), i * k), iv_scale(iso_mono(&sb, i, j - 1, k - 1), j * k)};
                for (int h = 0; h < 6; ++h) {
                    const int a = ia[h], c = ib[h];
                    iv_t HR = iv_scale(iv_mul(DD[h], R2), 4.0);
                    if (a == c) HR = iv_add(HR, iv_scale(R1, 2.0));
                    iv_t t = iv_mul(Mh[h], R);
                    t = iv_add(t, iv_mul(Mg[a], gR[c]));
                    t = iv_add(t, iv_mul(gR[a], Mg[c]));
                    t = iv_add(t, iv_mul(M, HR));
                    H[h] = iv_add(H[h], t);
                }
            }
        }
    }

    double r[3], cen[3];
    for (int a = 0; a < 3; ++a) { r[a] = 0.5 * (b->hi[a] - b->lo[a]); cen[a] = 0.5 * (b->hi[a] + b->lo[a]); }

    double v0 = 0.0, g0[3] = {0};
    if (want_t1 || want_t2) iso_eval(f, active, num_active, cen, want_t2 ? 1 : 0, &v0, g0, NULL);

    for (int k = 0; k < ISO_BOUND_COUNT; ++k) out->e[k] = iv(-INFINITY, INFINITY);
    out->mag = mag;

#define ISO_FINAL(x) iv_widen((x), slack + 1.0e-12 * (mag + iv_width(x) + fabs(v0)))
    if (want_prim)  out->e[ISO_BOUND_PRIM]  = ISO_FINAL(prim);
    if (want_shell) out->e[ISO_BOUND_SHELL] = ISO_FINAL(shell);
    if (want_t1) {
        double w = 0.0;
        double g2 = 0.0;
        for (int a = 0; a < 3; ++a) { w += iv_mag(G[a]) * r[a]; g2 += iv_mag(G[a]) * iv_mag(G[a]); }
        out->e[ISO_BOUND_T1] = ISO_FINAL(iv(v0 - w, v0 + w));
        out->grad_mag = sqrt(g2) * (1.0 + 1.0e-12);
    }
    if (want_t2) {
        double lin = 0.0;
        for (int a = 0; a < 3; ++a) lin += fabs(g0[a]) * r[a];
        iv_t q = iv(v0 - lin, v0 + lin);
        for (int a = 0; a < 3; ++a) q = iv_add(q, iv_mul(iv_scale(H[a], 0.5), iv(0.0, r[a] * r[a])));
        for (int h = 3; h < 6; ++h) {
            const double rr = r[ia[h]] * r[ib[h]];
            const double m = iv_mag(H[h]) * rr;
            q = iv_add(q, iv(-m, m));
        }
        out->e[ISO_BOUND_T2] = ISO_FINAL(q);
        for (int a = 0; a < 3; ++a) out->hess_diag[a] = iv_mag(H[a]) * (1.0 + 1.0e-12);
    }
#undef ISO_FINAL
    if (mask & (1u << ISO_BOUND_BEST)) {
        iv_t e = iv_isect(iv_isect(out->e[ISO_BOUND_SHELL], out->e[ISO_BOUND_T1]), out->e[ISO_BOUND_T2]);
        if (want_prim) e = iv_isect(e, out->e[ISO_BOUND_PRIM]);
        out->e[ISO_BOUND_BEST] = e;
    }
}


// ---------------------------------------------------------------------------------------------
// Density fields: rho = sum_t w_t a_t b_t
// ---------------------------------------------------------------------------------------------
//
// Every one-particle density of a GTO basis is a quadratic form rho(r) = phi(r)^T D phi(r) in the
// AO values. Only the symmetric part of D contributes (phi^T D phi = phi^T D^T phi), and any
// splitting of it into a short sum of products of orbital-like functions,
//
//     rho = sum_t w_t a_t(r) b_t(r),   a_t = A_t . phi,  b_t = B_t . phi,
//
// turns the density into something the orbital machinery bounds: every function is a linear
// combination of AOs, grouped by (atom, l) like an orbital, its GROUP bound over a box is an interval,
// and a product of two intervals - or the exact square of one - bounds each term. Where the products
// come from does not matter to the field:
//
//   * an SCF density is sum_i n_i psi_i^2 over its occupied MOs: no decomposition at all,
//   * the transition density of an excitation is sum_k s_k h_k p_k over its NTO pairs, and its
//     attachment / detachment densities are sums of squares of the same NTOs (or the factor sets
//     md_qm_density_factors reads),
//   * a matrix alone is not taken: a density arrives as the factors it is made of.
//
// Point values come from the AOs (once per point) and the functions' AO coefficients, so the cost
// per point is the AO evaluation plus num_ao x num_functions multiply-adds.

typedef struct iso_term_t { double w; int a, b; } iso_term_t;   // a == b: a square, b < 0: linear (w a)

typedef struct iso_ao_shell_t {     // one contracted shell of the basis, for point evaluation
    double c[3];
    int    l, ncart, nprim, ao;
    int    src;                     // its first AO in the basis: ao, but where not every shell is taken (iso_ao_pick_t)
    double weight;                  // its iso_ao_pick_t.weight
    const double* alpha;            // [nprim]; these and r2_cut are its radial function's
    const double* coef;             // [nprim]
    const double* nrm;              // [ncart]
    const int8_t (*ijk)[3];         // [ncart]
    double r2_cut;
    int    radial;                  // which of the density's radial functions is its own
} iso_ao_shell_t;

// Which shells of a basis to take: those of which an AO times the shell's weight reaches eps somewhere
typedef struct iso_ao_pick_t {
    const double* weight;           // [num_shells]
    double        eps;
    md_array(float) left_out;       // of each other one: its centre, and what its AOs add up to at most (iso_ao_radial_t.most_k)
} iso_ao_pick_t;

#define ISO_TILE 16                 // AOs of a tile of a density matrix (md_gto_dmat_t)
#define ISO_TILES_POINTS 64         // what it is evaluated at at once, at most (iso_tiles_t)

typedef struct iso_density_t {
    int             num_fn, num_terms, num_ao, num_ao_shells;
    iso_term_t*     terms;
    double*         C;              // [num_ao][num_fn]: AO coefficients of every function
    double*         Cabs;           // |C|
    iso_ao_shell_t* ao_shells;
    iso_ao_radial_t* ao_radial;     // md_array: the distinct contracted radial functions of the shells, those of the basis'
                                    // few elements, however many the atoms
    iso_field_t     radial;         // the same, a group each (ncart 1, about no centre), with their critical intervals (iso_radial_init)
    // A density given as its tiles (md_gto_iso_field_create_dmat), no functions nor terms: f = phi^T D phi
    const md_gto_dmat_t* dmat;      // the caller's; NULL for a density of products
    bool            psd;            // D positive semidefinite, as the caller says
    md_gto_basis_t  dbasis;         // the basis, copied: what md_gto_dmat_evaluate reads
    float*          dxyz;           // the atoms (bohr, packed)
    double*         tG;             // per pair of radial functions: the sum over their AO pairs of |D| |nrm| |nrm|
} iso_density_t;

#define ISO_DENSITY_STACK_FN 256

static void iso_density_free(iso_density_t* d) {
    free(d->terms);
    free(d->C);
    free(d->Cabs);
    free(d->ao_shells);
    md_array_free(d->ao_radial, md_get_heap_allocator());
    free(d->dbasis.shells);
    free(d->dbasis.alpha);
    free(d->dbasis.coeff);
    free(d->dxyz);
    free(d->tG);
    iso_field_free(&d->radial);
    free(d);
}

// The density's functions at a point: their values a[nf], and with order >= 1 their gradients ga[3][nf]
static void iso_density_functions(const iso_density_t* d, const double p[3], int order, double* a, double* ga) {
    const int nf = d->num_fn;
    memset(a, 0, sizeof(double) * nf);
    if (order >= 1) memset(ga, 0, sizeof(double) * 3 * nf);

    for (int si = 0; si < d->num_ao_shells; ++si) {
        const iso_ao_shell_t* s = &d->ao_shells[si];
        const double dd[3] = {p[0] - s->c[0], p[1] - s->c[1], p[2] - s->c[2]};
        const double rho = dd[0] * dd[0] + dd[1] * dd[1] + dd[2] * dd[2];
        if (rho > s->r2_cut) continue;
        double R = 0.0, R1 = 0.0;
        for (int q = 0; q < s->nprim; ++q) {
            const double t = s->coef[q] * exp(-s->alpha[q] * rho);
            R  += t;
            R1 -= s->alpha[q] * t;
        }
        double px[MD_GTO_MAX_ANGULAR_MOMENTUM + 1], py[MD_GTO_MAX_ANGULAR_MOMENTUM + 1], pz[MD_GTO_MAX_ANGULAR_MOMENTUM + 1];
        iso_powers(px, dd[0], s->l);
        iso_powers(py, dd[1], s->l);
        iso_powers(pz, dd[2], s->l);
        for (int n = 0; n < s->ncart; ++n) {
            const int i = s->ijk[n][0], j = s->ijk[n][1], k = s->ijk[n][2];
            const double M = px[i] * py[j] * pz[k];
            const double phi = s->nrm[n] * M * R;
            const double* c = d->C + (size_t)(s->ao + n) * nf;
            for (int fi = 0; fi < nf; ++fi) a[fi] += c[fi] * phi;
            if (order >= 1) {
                const double g[3] = {
                    s->nrm[n] * ((i ? i * px[i - 1] * py[j] * pz[k] : 0.0) * R + M * 2.0 * dd[0] * R1),
                    s->nrm[n] * ((j ? j * px[i] * py[j - 1] * pz[k] : 0.0) * R + M * 2.0 * dd[1] * R1),
                    s->nrm[n] * ((k ? k * px[i] * py[j] * pz[k - 1] : 0.0) * R + M * 2.0 * dd[2] * R1),
                };
                for (int ax = 0; ax < 3; ++ax) {
                    double* gx = ga + ax * nf;
                    for (int fi = 0; fi < nf; ++fi) gx[fi] += c[fi] * g[ax];
                }
            }
        }
    }
}

static void iso_tiles_eval(const iso_density_t* d, const double* p, int n, int order, double* val, double* grad);

static void iso_density_eval(const iso_density_t* d, const double p[3], int order, double* val, double grad[3]) {
    if (d->dmat) {
        iso_tiles_eval(d, p, 1, grad ? order : 0, val, grad);
        return;
    }
    const int nf = d->num_fn;
    double stack[4 * ISO_DENSITY_STACK_FN];
    double* buf = nf <= ISO_DENSITY_STACK_FN ? stack : (double*)malloc(sizeof(double) * 4 * nf);
    double* a  = buf;               // function values
    double* ga = buf + nf;          // gradients, [3][nf]
    iso_density_functions(d, p, order, a, ga);

    double v = 0.0, g[3] = {0, 0, 0};
    for (int t = 0; t < d->num_terms; ++t) {
        const iso_term_t* tm = &d->terms[t];
        if (tm->b < 0) {
            v += tm->w * a[tm->a];
            if (order >= 1) for (int ax = 0; ax < 3; ++ax) g[ax] += tm->w * ga[ax * nf + tm->a];
            continue;
        }
        v += tm->w * a[tm->a] * a[tm->b];
        if (order >= 1) {
            for (int ax = 0; ax < 3; ++ax) g[ax] += tm->w * (a[tm->a] * ga[ax * nf + tm->b] + a[tm->b] * ga[ax * nf + tm->a]);
        }
    }
    *val = v;
    if (grad) { grad[0] = g[0]; grad[1] = g[1]; grad[2] = g[2]; }
    if (buf != stack) free(buf);
}

static bool iso_ao_radial_is(const iso_ao_radial_t* r, const md_gto_shell_t* sh, const float* alpha, const float* coeff) {
    if (r->l != (int)sh->l || r->nprim != (int)sh->num_primitives) return false;
    for (int q = 0; q < r->nprim; ++q) if (r->alpha[q] != alpha[q] || r->coef[q] != coeff[q]) return false;
    return true;
}

// The distinct radial functions (and l) of the basis's shells, and of each shell which: radial [num_shells]. False for a
// basis of more primitives or a higher angular momentum than there is room for.
static bool iso_basis_radials(iso_ao_radial_t** ao_radial, int* radial, const md_gto_basis_t* basis) {
    md_allocator_i* heap = md_get_heap_allocator();
    int at[64];                     // by the first exponent's bits: the last one found there
    for (int k = 0; k < 64; ++k) at[k] = -1;
    for (uint32_t si = 0; si < basis->num_shells; ++si) {
        const md_gto_shell_t* sh = &basis->shells[si];
        if (sh->l > MD_GTO_MAX_ANGULAR_MOMENTUM || sh->num_primitives > ISO_MAX_PRIM) return false;
        const int num = (int)md_array_size(*ao_radial);
        const float* alpha = basis->alpha + sh->primitive_offset;
        const float* coeff = basis->coeff + sh->primitive_offset;
        uint32_t bits = 0;
        if (sh->num_primitives) md_memcpy(&bits, alpha, sizeof(bits));
        int* const last = &at[((bits ^ sh->l) * 0x9E3779B1u) >> 26];
        int u = *last;
        if (u < 0 || !iso_ao_radial_is(&(*ao_radial)[u], sh, alpha, coeff)) {
            u = 0;
            while (u < num && !iso_ao_radial_is(&(*ao_radial)[u], sh, alpha, coeff)) ++u;
        }
        *last = u;
        radial[si] = u;
        if (u == num) {
            iso_ao_radial_t r = { .l = (int)sh->l, .nprim = (int)sh->num_primitives };
            double nmax = 0.0;
            for (int n = 0; n < (int)md_gto_num_cart_ao(sh->l); ++n) {
                int i, j, k;
                md_gto_cart_ijk(&i, &j, &k, sh->l, (uint32_t)n);
                r.ijk[n][0] = (int8_t)i; r.ijk[n][1] = (int8_t)j; r.ijk[n][2] = (int8_t)k;
                r.nrm[n] = md_gto_cart_norm_factor(i, j, k);
                nmax = fmax(nmax, fabs(r.nrm[n]));
            }
            iso_tail_fn_t t = { .l = r.l, .nprim = r.nprim, .alpha = r.alpha };
            double amin = DBL_MAX;
            for (int q = 0; q < r.nprim; ++q) {
                r.alpha[q] = alpha[q];
                r.coef[q]  = coeff[q];
                t.w[q] = nmax * fabs(r.coef[q]);
                amin = fmin(amin, r.alpha[q]);
            }
            t.r0 = sqrt(r.l / (2.0 * amin));
            r.r2_cut = iso_tail_fn_reach2(&t, ISO_EVAL_EPS * 1.0e-2);
            // the sum of its primitives' own most, r^l exp(k r - a r^2) at the r where l / r + k = 2 a r
            for (int q = 0; q < r.nprim; ++q) {
                const double a = r.alpha[q], k = ISO_AO_DECAY, r1 = sqrt(r.l / (2.0 * a)), r2 = (k + sqrt(k * k + 8.0 * a * r.l)) / (4.0 * a);
                r.most   += t.w[q] * iso_ipow(r1, r.l) * exp(-a * r1 * r1) * (1.0 + 1.0e-12);
                r.most_k += t.w[q] * iso_ipow(r2, r.l) * exp(k * r2 - a * r2 * r2) * (1.0 + 1.0e-12);
            }
            md_array_push(*ao_radial, r, heap);
        }
    }
    return true;
}

// The basis as contracted shells for point evaluation, what those of one radial function (and l) share kept once: d's
// ao_radial, and radial which is a shell's (iso_basis_radials). pick: not all of them, NULL: all.
static void iso_density_ao_shells(iso_density_t* d, const md_gto_basis_t* basis, const float* atom_xyz, const int* radial, iso_ao_pick_t* pick) {
    d->num_ao_shells = 0;
    d->ao_shells = (iso_ao_shell_t*)malloc(sizeof(iso_ao_shell_t) * (basis->num_shells + 1));
    int ao = 0, src = 0;
    for (uint32_t si = 0; si < basis->num_shells; ++si) {
        const md_gto_shell_t* sh = &basis->shells[si];
        const int u = radial[si];
        const int ncart = (int)((sh->l + 1) * (sh->l + 2) / 2);
        const float* c = atom_xyz + 3 * (size_t)sh->atom_idx;
        const double weight = pick ? pick->weight[si] : 0.0;
        src += ncart;
        if (pick && !(weight * d->ao_radial[u].most >= pick->eps)) {
            if (weight == 0.0) continue;
            const float lo[4] = { c[0], c[1], c[2], (float)(weight * d->ao_radial[u].most_k * ncart) };
            md_array_push_array(pick->left_out, lo, 4, md_get_heap_allocator());
            continue;
        }
        iso_ao_shell_t* s = &d->ao_shells[d->num_ao_shells++];
        s->l = (int)sh->l;
        s->ncart = ncart;
        s->nprim = (int)sh->num_primitives;
        s->ao = ao;
        s->src = src - ncart;
        s->weight = weight;
        s->radial = u;
        for (int k = 0; k < 3; ++k) s->c[k] = c[k];
        ao += ncart;
    }
    for (int si = 0; si < d->num_ao_shells; ++si) {
        iso_ao_shell_t* s = &d->ao_shells[si];
        const iso_ao_radial_t* r = &d->ao_radial[s->radial];
        s->alpha = r->alpha;
        s->coef  = r->coef;
        s->nrm   = r->nrm;
        s->ijk   = r->ijk;
        s->r2_cut = r->r2_cut;
    }
    d->num_ao = ao;
}

// The contracted radial functions of the density's shells as groups (ncart 1, l kept for the monomial powers), with their
// critical intervals: the AO range bounds use them.
static void iso_radial_init(iso_density_t* d) {
    md_allocator_i* heap = md_get_heap_allocator();
    iso_field_t* radial = &d->radial;
    const int num = (int)md_array_size(d->ao_radial);
    size_t num_prim = 0;
    for (int u = 0; u < num; ++u) num_prim += d->ao_radial[u].nprim;
    radial->numbers = (double*)malloc(sizeof(double) * (2 * num_prim + 1));
    double* numbers = radial->numbers;
    for (int u = 0; u < num; ++u) {
        const iso_ao_radial_t* a = &d->ao_radial[u];
        iso_shell_t g = {0};
        g.l = a->l;
        g.ncart = 1;
        g.nprim = g.max_prim = a->nprim;
        g.alpha = numbers;
        g.w = numbers + a->nprim;
        numbers += 2 * a->nprim;
        g.site = u;
        for (int q = 0; q < a->nprim; ++q) { g.alpha[q] = a->alpha[q]; g.w[q] = a->coef[q]; }
        md_array_push(radial->shells, g, heap);
    }
    radial->num_shells = num;
    iso_field_crits(radial, 1);
}

// TEST: whether a density field also gets its functions as (site, function) groups, for the GROUP form of
// the bound (ISO_DENS_BOUND_GROUP). The AO form, which the octree uses, does not need them, and they
// are num_functions times the size of an orbital's; the tests turn them on to compare the two.
static bool iso_density_build_groups = false;

// A density field from num_fn functions (rows of num_ao AO coefficients) and terms over them.
// The groups are ordered by site, so a box is set up once per site and shared by its functions.
static bool iso_field_init_density(iso_field_t* f, const md_gto_basis_t* basis, const float* atom_xyz, size_t num_atoms,
                                   const double* rows, int num_fn, const iso_term_t* terms, int num_terms, const char* name) {
    memset(f, 0, sizeof(*f));
    md_snprintf(f->name, sizeof(f->name), "%s", name);
    md_allocator_i* heap = md_get_heap_allocator();
    f->num_input_shells = (int)basis->num_shells;
    for (int k = 0; k < 3; ++k) { f->atom_min[k] = DBL_MAX; f->atom_max[k] = -DBL_MAX; }
    for (size_t a = 0; a < num_atoms; ++a) {
        for (int k = 0; k < 3; ++k) {
            f->atom_min[k] = fmin(f->atom_min[k], atom_xyz[3 * a + k]);
            f->atom_max[k] = fmax(f->atom_max[k], atom_xyz[3 * a + k]);
        }
    }

    iso_density_t* d = (iso_density_t*)calloc(1, sizeof(iso_density_t));
    f->dens = d;
    d->num_fn = num_fn;
    d->num_terms = num_terms;
    d->terms = (iso_term_t*)malloc(sizeof(iso_term_t) * (num_terms + 1));
    memcpy(d->terms, terms, sizeof(iso_term_t) * num_terms);
    int* radial = (int*)malloc(sizeof(int) * (basis->num_shells + 1));
    const bool radials_ok = iso_basis_radials(&d->ao_radial, radial, basis);
    if (radials_ok) iso_density_ao_shells(d, basis, atom_xyz, radial, NULL);
    free(radial);
    if (!radials_ok) return false;
    const int nao = d->num_ao;
    d->C = (double*)malloc(sizeof(double) * (size_t)nao * num_fn + 1);
    d->Cabs = (double*)malloc(sizeof(double) * (size_t)nao * num_fn + 1);
    for (int fi = 0; fi < num_fn; ++fi) {
        for (int i = 0; i < nao; ++i) {
            d->C[(size_t)i * num_fn + fi] = rows[(size_t)fi * nao + i];
            d->Cabs[(size_t)i * num_fn + fi] = fabs(rows[(size_t)fi * nao + i]);
        }
    }
    iso_radial_init(d);
    f->has_crit = true;     // no groups, no critical intervals of them
    if (!iso_density_build_groups) return true;

    // sites: one per (atom, l), the union of the exponents of its shells
    f->numbers = (double*)calloc((size_t)ISO_MAX_PRIM * (basis->num_shells + (size_t)nao * num_fn) + 1, sizeof(double));
    double* numbers = f->numbers;
    const int L1 = MD_GTO_MAX_ANGULAR_MOMENTUM + 1;
    int* site_of = (int*)malloc(sizeof(int) * num_atoms * L1);
    for (size_t i = 0; i < num_atoms * L1; ++i) site_of[i] = -1;
    int* shell_site = (int*)malloc(sizeof(int) * (basis->num_shells + 1));
    iso_shell_t* sites = NULL;   // md_array: geometry and exponents only
    bool ok = true;
    for (uint32_t si = 0; si < basis->num_shells && ok; ++si) {
        const md_gto_shell_t* sh = &basis->shells[si];
        int* gi = &site_of[sh->atom_idx * L1 + sh->l];
        if (*gi < 0) {
            iso_shell_t g = {0};
            g.l = (int)sh->l;
            g.ncart = (int)md_gto_num_cart_ao(sh->l);
            for (int k = 0; k < 3; ++k) g.c[k] = atom_xyz[3 * sh->atom_idx + k];
            for (int n = 0; n < g.ncart; ++n) {
                int i, j, k;
                md_gto_cart_ijk(&i, &j, &k, sh->l, (uint32_t)n);
                g.ijk[n][0] = (int8_t)i; g.ijk[n][1] = (int8_t)j; g.ijk[n][2] = (int8_t)k;
            }
            *gi = (int)md_array_size(sites);
            g.site = *gi;
            g.max_prim = ISO_MAX_PRIM;
            g.alpha = numbers;
            numbers += ISO_MAX_PRIM;
            md_array_push(sites, g, heap);
        }
        shell_site[si] = *gi;
        iso_shell_t* g = &sites[*gi];
        for (uint32_t p = 0; p < sh->num_primitives; ++p) {
            const double a = basis->alpha[sh->primitive_offset + p];
            int q = 0;
            while (q < g->nprim && g->alpha[q] != a) ++q;
            if (q == g->nprim) {
                if (g->nprim == ISO_MAX_PRIM) { ok = false; break; }
                g->alpha[g->nprim++] = a;
            }
        }
    }

    // one group per (site, function) with any weight
    const int num_sites = (int)md_array_size(sites);
    for (int st = 0; st < num_sites && ok; ++st) {
        for (int fi = 0; fi < num_fn; ++fi) {
            iso_shell_t g = sites[st];
            g.fn = fi;
            g.w = numbers;
            bool any = false;
            int ao = 0;
            for (uint32_t si = 0; si < basis->num_shells; ++si) {
                const md_gto_shell_t* sh = &basis->shells[si];
                const int ncart = (int)md_gto_num_cart_ao(sh->l);
                if (shell_site[si] == st) {
                    for (uint32_t p = 0; p < sh->num_primitives; ++p) {
                        const double a = basis->alpha[sh->primitive_offset + p];
                        const double c = basis->coeff[sh->primitive_offset + p];
                        int q = 0;
                        while (g.alpha[q] != a) ++q;
                        for (int n = 0; n < ncart; ++n) {
                            const double x = d->C[(size_t)(ao + n) * num_fn + fi];
                            if (x == 0.0) continue;
                            iso_weights(&g, n)[q] += x * md_gto_cart_norm_factor(g.ijk[n][0], g.ijk[n][1], g.ijk[n][2]) * c;
                            any = true;
                        }
                    }
                }
                ao += ncart;
            }
            if (!any) continue;
            numbers += (size_t)g.ncart * ISO_MAX_PRIM;
            md_array_push(f->shells, g, heap);
        }
    }
    md_array_free(sites, heap);
    free(shell_site);
    free(site_of);
    if (!ok) return false;
    f->num_shells = (int)md_array_size(f->shells);
    // only g_0 is bounded for a density (the GROUP bound)
    iso_field_crits(f, 1);
    return true;
}

// Bound of |rho| at distance >= r from every atom (r past every radial maximum): every AO is at
// most nrm r^l sum_q |c_q| exp(-a_q r^2) there, and each function at most sum_i |C_i| times that.
//
// An orbital's: the sum of its groups' tails.
//
// Asked at a few dozen r for one surface box, over every AO and function each time that is the AOs x
// functions of |C| read a few dozen times: for a protein's density (2147 orbitals over 9636 AOs) a
// third of a second, before every extraction. The shells' radial functions are those of the basis'
// few elements, though: the sum over each one's AOs of |nrm| |C| is taken once (iso_tail_init), and an
// r costs the distinct radial functions times the functions. An orbital's groups likewise: those of the same l and
// exponents are one tail, their weights summed; one made without groups has the sum over the AOs of each radial function
// (iso_orbital_t.size), which is the same.
typedef struct iso_tail_t {
    iso_tail_fn_t* fn;          // md_array: a density's radial functions, an orbital's distinct groups
    int     nf;                 // functions
    double* G;                  // [fn][nf]: sum over the shells of the radial function of sum over their AOs of |nrm| |C|
    double* fn_tail;            // [nf] scratch; of tiles: per radial function
    iso_field_t own;            // iso_field_with_groups
} iso_tail_t;

static void iso_tail_free(iso_tail_t* t) {
    md_array_free(t->fn, md_get_heap_allocator());
    free(t->G);
    free(t->fn_tail);
    iso_field_free(&t->own);
    memset(t, 0, sizeof(*t));
}

static bool iso_tail_init(iso_tail_t* t, const iso_field_t* f) {
    md_allocator_i* heap = md_get_heap_allocator();
    memset(t, 0, sizeof(*t));
    if (f->of && f->of->size) {
        for (int u = 0; u < (int)md_array_size(f->of->ao_radial); ++u) {
            const iso_ao_radial_t* r = &f->of->ao_radial[u];
            if (f->of->size[u] == 0.0) continue;
            iso_tail_fn_t fn = { .l = r->l, .nprim = r->nprim, .alpha = r->alpha };
            double amin = DBL_MAX;
            for (int q = 0; q < r->nprim; ++q) {
                amin = MD_MIN(amin, r->alpha[q]);
                fn.w[q] = f->of->size[u] * fabs(r->coef[q]);
            }
            fn.r0 = sqrt(r->l / (2.0 * amin));
            md_array_push(t->fn, fn, heap);
        }
        return true;
    }
    f = iso_field_with_groups(&t->own, f);
    if (!f) return false;
    const iso_density_t* d = f->dens;
    const iso_shell_t* shells = d ? d->radial.shells : f->shells;
    const int num_shells      = d ? d->radial.num_shells : f->num_shells;
    for (int si = 0; si < num_shells; ++si) {
        const iso_shell_t* g = &shells[si];
        size_t u = d ? md_array_size(t->fn) : 0;        // a density's are distinct
        while (u < md_array_size(t->fn) && !(t->fn[u].l == g->l && t->fn[u].nprim == g->nprim &&
                                             memcmp(t->fn[u].alpha, g->alpha, sizeof(double) * g->nprim) == 0)) ++u;
        if (u == md_array_size(t->fn)) {
            iso_tail_fn_t fn;
            iso_tail_fn_init(&fn, g);
            md_array_push(t->fn, fn, heap);
        }
        iso_tail_fn_add(&t->fn[u], g);
    }
    if (!d) return true;
    if (d->dmat) {
        t->fn_tail = (double*)malloc(sizeof(double) * (num_shells + 1));
        return t->fn_tail != NULL;
    }
    const int nf = d->num_fn;
    t->nf = nf;
    t->G = (double*)calloc((size_t)num_shells * nf + 1, sizeof(double));
    t->fn_tail = (double*)malloc(sizeof(double) * (nf + 1));
    if (!t->G || !t->fn_tail) return false;
    for (int si = 0; si < d->num_ao_shells; ++si) {
        const iso_ao_shell_t* a = &d->ao_shells[si];
        double* g = t->G + (size_t)a->radial * nf;
        for (int n = 0; n < a->ncart; ++n) {
            const double* ca = d->Cabs + (size_t)(a->ao + n) * nf;
            const double an = fabs(a->nrm[n]);
            for (int fi = 0; fi < nf; ++fi) g[fi] += ca[fi] * an;
        }
    }
    return true;
}

// A density given as its tiles: per pair of its radial functions
// G_uv = sum over AO pairs (i in u, j in v) of |D_ij| |nrm_i| |nrm_j|, both orders: then |phi^T D phi| <= sum_uv G_uv
// t_u t_v at a distance r from every atom, t_u the tail of radial function u (iso_tail_fn_at), and for r past every r0 that
// only decreases. Over the kept tiles: the density as it is evaluated, every pair the pattern holds.
static bool iso_dmat_tail_init(iso_density_t* d) {
    const md_gto_dmat_t* dm = d->dmat;
    const int ns = d->num_ao_shells, nao = d->num_ao;
    int* ao_group = (int*)malloc(sizeof(int) * (nao + 1));
    double* ao_nrm = (double*)malloc(sizeof(double) * (nao + 1));
    bool ok = ao_group && ao_nrm;
    for (int si = 0; si < ns && ok; ++si) {
        const iso_ao_shell_t* a = &d->ao_shells[si];
        for (int n = 0; n < a->ncart; ++n) {
            ao_group[a->ao + n] = a->radial;
            ao_nrm[a->ao + n] = fabs(a->nrm[n]);
        }
    }
    const int T = d->radial.num_shells;
    d->tG = ok ? (double*)calloc((size_t)T * T + 1, sizeof(double)) : NULL;
    ok = ok && d->tG;
    for (uint32_t I = 0; ok && I < dm->nt; ++I) {
        for (uint64_t e = dm->row_ptr[I]; e < dm->row_ptr[I + 1]; ++e) {
            const uint32_t J = dm->cols[e];
            const double* tile = dm->tiles + 256 * e;
            for (uint32_t a = 0; a < 16; ++a) {
                const int32_t i = dm->perm[16 * I + a];
                if (i < 0) continue;
                const int gi = ao_group[i];
                const double ni = ao_nrm[i];
                for (uint32_t c = 0; c < 16; ++c) {
                    const int32_t j = dm->perm[16 * J + c];
                    const double v = tile[16 * a + c];
                    if (j < 0 || v == 0.0) continue;
                    const double x = fabs(v) * ni * ao_nrm[j];
                    d->tG[(size_t)gi * T + ao_group[j]] += x;
                    if (J != I) d->tG[(size_t)ao_group[j] * T + gi] += x;   // the tile (J, I), not kept
                }
            }
        }
    }
    free(ao_group);
    free(ao_nrm);
    return ok;
}

static double iso_density_tail(const iso_field_t* f, double r, iso_tail_t* tl) {
    const iso_density_t* d = f->dens;
    const int T = (int)md_array_size(tl->fn);
    if (d->dmat) {
        // |phi^T D phi| <= sum_uv G_uv t_u t_v, t_u the tail of radial function u (iso_dmat_tail_init); tl->fn_tail
        // holds the t_u
        double* tu = tl->fn_tail;
        for (int u = 0; u < T; ++u) tu[u] = iso_tail_fn_at(&tl->fn[u], r);
        double t = 0.0;
        for (int u = 0; u < T; ++u) {
            if (tu[u] == 0.0) continue;
            const double* g = d->tG + (size_t)u * T;
            double s = 0.0;
            for (int v = 0; v < T; ++v) s += g[v] * tu[v];
            t += tu[u] * s;
        }
        return t;
    }
    const int nf = tl->nf;
    double* fn_tail = tl->fn_tail;
    for (int fi = 0; fi < nf; ++fi) fn_tail[fi] = 0.0;
    for (int u = 0; u < T; ++u) {
        const double tu = iso_tail_fn_at(&tl->fn[u], r);
        const double* g = tl->G + (size_t)u * nf;
        for (int fi = 0; fi < nf; ++fi) fn_tail[fi] += g[fi] * tu;
    }
    double t = 0.0;
    for (int k = 0; k < d->num_terms; ++k) t += fabs(d->terms[k].w) * fn_tail[d->terms[k].a] * (d->terms[k].b < 0 ? 1.0 : fn_tail[d->terms[k].b]);
    return t;
}

// ---------------------------------------------------------------------------------------------
// Octree: lazily built from the bounds, never materializing a volume
// ---------------------------------------------------------------------------------------------

#define ISO_MAX_LEVEL 16

enum { ISO_DENS_BOUND_AO = 0, ISO_DENS_BOUND_GROUP = 1 };   // the density bound the octree uses
static int iso_dens_bound_default = ISO_DENS_BOUND_AO;
#define ISO_SCHEME_CASCADE 100   // GROUP first (free with the drop pass), then T2 (small boxes) or PRIM (large)

typedef struct iso_leaf_t { int32_t x, y, z; uint8_t sheets; } iso_leaf_t;

// A kept node whose children are left for the next round: what of the field is active in them, and the slack of the rest
typedef struct iso_octree_node_t {
    int     level, x, y, z;
    int     nact;
    int*    act;
    double  slack;            // an orbital's
    double* fslack;           // a density's, per function
} iso_octree_node_t;

typedef struct iso_octree_t {
    const iso_field_t* f;
    iso_field_t own;          // an orbital made without its critical intervals: the field with them, which f is then
    double   iso;             // the smallest iso value served (drop threshold, guarantee check)
    double   iso_lo, iso_hi;  // keep cells whose bound meets [iso_lo, iso_hi] or [-iso_hi, -iso_lo]
    double   h;               // leaf edge
    double   origin[3];
    int      L;               // leaf level; root edge = h * 2^L
    int      scheme;          // ISO_BOUND_* deciding pruning, or ISO_SCHEME_CASCADE
    double   t2_max_size;     // cascade: T2 for boxes up to this edge, PRIM above
    uint32_t mask;            // bounds computed
    double   drop_eps;        // groups bounded below this are dropped for the subtree
    int*     active[ISO_MAX_LEVEL + 1];
    // density fields: per function slack per level, and scratch for one node
    double*  fslack[ISO_MAX_LEVEL + 1];
    iv_t*    fiv;             // function intervals
    double*  fsens;           // d rho / d function, bounded over the node
    iv_t*    gint;            // group intervals of the node's active groups
    double*  aomag;           // AO form: max |phi_i| over the node, per AO
    double*  facc;            // AO form: accumulators, 5 per function. Of tiles: 5 per tiled AO, 0 between nodes
    int*     thas;            // of tiles: which have an AO at the node, 0 between nodes, and a list of them
    int*     tile;
    int      dens_bound;      // ISO_DENS_BOUND_*
    struct iso_comp_sub_t* comp_sub;   // a composite field's fields' scratch, 2 per spin (rho, tau)
    iso_leaf_t* leaves;       // md_array
    int      stop;            // nodes of this level are not visited, their parents go to 'left'
    iso_octree_node_t* left;  // md_array
    // stats
    long     visited[ISO_MAX_LEVEL + 1];
    long     kept[ISO_MAX_LEVEL + 1];
    long     group_work;      // sum over enclosures of active groups
    long     enclosures;      // enclosures beyond the GROUP pass every node gets
    long     decided_by[ISO_BOUND_COUNT];
    double   seconds;
} iso_octree_t;

// The eight children of a kept node, visited now or left for the next round
static void iso_octree_children(iso_octree_t* o, int level, int ix, int iy, int iz, const int* act, int nact, double slack, const double* fslack);

static void iso_octree_visit(iso_octree_t* o, int level, int ix, int iy, int iz, const int* act, int nact, double slack) {
    const double size = o->h * (double)(1 << (o->L - level));
    iso_box_t b;
    b.lo[0] = o->origin[0] + ix * size; b.hi[0] = b.lo[0] + size;
    b.lo[1] = o->origin[1] + iy * size; b.hi[1] = b.lo[1] + size;
    b.lo[2] = o->origin[2] + iz * size; b.hi[2] = b.lo[2] + size;
    o->visited[level]++;

    // One pass: drop groups that are provably tiny here (their bound becomes slack for the whole
    // subtree), and sum the GROUP bound of the rest, which that test computes anyway.
    int* next = o->active[level];
    int n = 0;
    iv_t grp = iv_pt(0.0);
    double grp_mag = 0.0;
    for (int i = 0; i < nact; ++i) {
        const iv_t gi = iso_group_interval(o->f, &o->f->shells[act[i]], &b);
        const double m = iv_mag(gi);
        if (m < o->drop_eps) {
            slack += m;
        } else {
            next[n++] = act[i];
            grp = iv_add(grp, gi);
            grp_mag += m;
        }
    }
    o->group_work += nact;
    if (slack >= o->iso) return;   // cannot happen with sane drop_eps; keeps the guarantee honest

    uint8_t sheets = 0;
#define ISO_SHEETS(e) (uint8_t)((((e).lo <= o->iso_hi && (e).hi >= o->iso_lo) ? 1 : 0) | (((e).lo <= -o->iso_lo && (e).hi >= -o->iso_hi) ? 2 : 0))
    if (n > 0) {
        const iv_t eg = iv_widen(grp, slack + 1.0e-12 * (grp_mag + iv_width(grp)));
        if (o->scheme == ISO_BOUND_SHELL) {
            sheets = ISO_SHEETS(eg);
        } else if (o->scheme == ISO_SCHEME_CASCADE) {
            sheets = ISO_SHEETS(eg);
            if (!sheets) {
                o->decided_by[ISO_BOUND_SHELL]++;
            } else {
                const int sc = (size <= o->t2_max_size) ? ISO_BOUND_T2 : ISO_BOUND_PRIM;
                iso_encl_t enc;
                iso_enclose(&enc, o->f, next, n, slack, &b, 1u << sc);
                o->enclosures++;
                o->group_work += n;
                sheets &= ISO_SHEETS(enc.e[sc]);
                if (!sheets) o->decided_by[sc]++;
            }
        } else {
            iso_encl_t enc;
            iso_enclose(&enc, o->f, next, n, slack, &b, o->mask);
            o->enclosures++;
            o->group_work += n;
            sheets = ISO_SHEETS(enc.e[o->scheme]);
        }
    }
#undef ISO_SHEETS
    if (!sheets) return;
    o->kept[level]++;

    if (level == o->L) {
        iso_leaf_t leaf = {ix, iy, iz, sheets};
        md_array_push(o->leaves, leaf, md_get_heap_allocator());
        return;
    }
    iso_octree_children(o, level, ix, iy, iz, next, n, slack, NULL);
}

// The same for a density: GROUP bounds summed per function, each function's interval widened by
// the bounds of its groups dropped higher up, then the terms as interval products (exact squares).
// A group is dropped for the subtree when its bound times the sensitivity of rho to its function
// (sum over its terms of |w| times the partner's magnitude) is below drop_eps.
// Bound of rho over the box from the active groups, each function widened by its carried slack.
// Scratch out: A (function intervals, num_fn), gint (per active group), S (sensitivities, num_fn).
static iv_t iso_density_bound(const iso_field_t* f, const int* act, int nact, const double* fslack, const iso_box_t* b,
                              iv_t* A, iv_t* gint, double* S) {
    const iso_density_t* d = f->dens;
    const int nf = d->num_fn;
    for (int j = 0; j < nf; ++j) A[j] = iv(-fslack[j], fslack[j]);
    iso_shell_box_t sb;
    int site = -1;
    for (int i = 0; i < nact; ++i) {
        const iso_shell_t* g = &f->shells[act[i]];
        if (g->site != site) { iso_shell_box(&sb, g, g->c, b); site = g->site; }
        const iv_t gi = iso_group_interval_sb(f, g, &sb);
        gint[i] = gi;
        A[g->fn] = iv_add(A[g->fn], gi);
    }
    for (int j = 0; j < nf; ++j) S[j] = 0.0;
    iv_t rho = iv_pt(0.0);
    double rmag = 0.0;
    for (int t = 0; t < d->num_terms; ++t) {
        const iso_term_t* tm = &d->terms[t];
        const double aw = fabs(tm->w);
        iv_t q;
        if (tm->b < 0) {
            q = A[tm->a];
            S[tm->a] += aw;
        } else if (tm->a == tm->b) {
            q = iv_pow(A[tm->a], 2);
            S[tm->a] += 2.0 * aw * iv_mag(A[tm->a]);
        } else {
            q = iv_mul(A[tm->a], A[tm->b]);
            S[tm->a] += aw * iv_mag(A[tm->b]);
            S[tm->b] += aw * iv_mag(A[tm->a]);
        }
        rho = iv_add(rho, iv_scale(q, tm->w));
        rmag += aw * iv_mag(q);
    }
    // rounding: the group sums carry a relative error far below 1e-12 of their magnitudes
    return iv_widen(rho, 1.0e-12 * (rmag + iv_width(rho)));
}

// Each of a shell's AOs over a box: its range, from its contracted radial function and the monomials, and its value at the
// centre
static inline void iso_ao_shell_range(iv_t* range, double* at_cen, const iso_density_t* d, const iso_ao_shell_t* a, const iso_box_t* b) {
    const iso_shell_t* g = &d->radial.shells[a->radial];
    iso_shell_box_t sb;
    iso_shell_box(&sb, g, a->c, b);
    const iv_t R = iso_g_range_sb(&d->radial, g, &sb, 0, 0);
    double dc[3];
    for (int k = 0; k < 3; ++k) dc[k] = 0.5 * (b->lo[k] + b->hi[k]) - a->c[k];
    const double rc = dc[0] * dc[0] + dc[1] * dc[1] + dc[2] * dc[2];
    double Rc = 0.0;
    for (int q = 0; q < a->nprim; ++q) Rc += a->coef[q] * exp(-a->alpha[q] * rc);
    double px[MD_GTO_MAX_ANGULAR_MOMENTUM + 1], py[MD_GTO_MAX_ANGULAR_MOMENTUM + 1], pz[MD_GTO_MAX_ANGULAR_MOMENTUM + 1];
    iso_powers(px, dc[0], a->l);
    iso_powers(py, dc[1], a->l);
    iso_powers(pz, dc[2], a->l);
    for (int n = 0; n < a->ncart; ++n) {
        const int i = a->ijk[n][0], j = a->ijk[n][1], k = a->ijk[n][2];
        range[n]  = iv_scale(iv_mul(iso_mono(&sb, i, j, k), R), a->nrm[n]);
        at_cen[n] = a->nrm[n] * px[i] * py[j] * pz[k] * Rc;
    }
}

// The AO form of the same bound (TOPO_ANALYTIC's idea of letting the coefficients multiply exact
// centre data): every active basis shell gives its AOs' range over the box, Phi_i, from its
// contracted radial function and the monomials, and its values at the box centre, phi_i(c). The
// functions then follow as two matrix-vector products with C and |C|, intersected:
//     a in  C mid(Phi)  +- |C| rad(Phi)                       (interval extension)
//     a in  C phi(c)    +- |C| max(Phi.hi - phi(c), phi(c) - Phi.lo)   (centred: cancellations of
//                                                               the centre values survive exactly)
// It sees no cancellation between the shells of one atom inside the radius, which the GROUP form
// does, but costs one pass over the active AOs instead of one per function and site.
// Scratch out: A (num_fn), aomag (num_ao: max |Phi_i|, for the drop pass), S (num_fn),
// acc (5 num_fn).
static iv_t iso_density_bound_ao(const iso_field_t* f, const int* act, int nact, const double* fslack, const iso_box_t* b,
                                 iv_t* A, double* aomag, double* S, double* acc) {
    const iso_density_t* d = f->dens;
    const int nf = d->num_fn;
    double* m1 = acc;
    double* r1 = acc + nf;
    double* m2 = acc + 2 * nf;
    double* r2 = acc + 3 * nf;
    double* mg = acc + 4 * nf;
    memset(acc, 0, sizeof(double) * 5 * nf);
    for (int k = 0; k < nact; ++k) {
        const iso_ao_shell_t* a = &d->ao_shells[act[k]];
        iv_t range[ISO_MAX_CART];
        double at_cen[ISO_MAX_CART];
        iso_ao_shell_range(range, at_cen, d, a, b);
        for (int n = 0; n < a->ncart; ++n) {
            const iv_t P = range[n];
            const double pc = at_cen[n];
            const double mid = 0.5 * (P.lo + P.hi), rad = 0.5 * (P.hi - P.lo);
            const double dev = fmax(fmax(P.hi - pc, pc - P.lo), 0.0);
            const double mag = iv_mag(P);
            aomag[a->ao + n] = mag;
            const double* c  = d->C    + (size_t)(a->ao + n) * nf;
            const double* ca = d->Cabs + (size_t)(a->ao + n) * nf;
            for (int fi = 0; fi < nf; ++fi) {
                m1[fi] += c[fi] * mid;
                r1[fi] += ca[fi] * rad;
                m2[fi] += c[fi] * pc;
                r2[fi] += ca[fi] * dev;
                mg[fi] += ca[fi] * mag;
            }
        }
    }
    for (int fi = 0; fi < nf; ++fi) {
        const double e = fslack[fi] + 1.0e-12 * mg[fi];
        A[fi] = iv_isect(iv(m1[fi] - r1[fi] - e, m1[fi] + r1[fi] + e), iv(m2[fi] - r2[fi] - e, m2[fi] + r2[fi] + e));
    }
    for (int j = 0; j < nf; ++j) S[j] = 0.0;
    iv_t rho = iv_pt(0.0);
    double rmag = 0.0;
    for (int t = 0; t < d->num_terms; ++t) {
        const iso_term_t* tm = &d->terms[t];
        const double aw = fabs(tm->w);
        iv_t q;
        if (tm->b < 0) {
            q = A[tm->a];
            S[tm->a] += aw;
        } else if (tm->a == tm->b) {
            q = iv_pow(A[tm->a], 2);
            S[tm->a] += 2.0 * aw * iv_mag(A[tm->a]);
        } else {
            q = iv_mul(A[tm->a], A[tm->b]);
            S[tm->a] += aw * iv_mag(A[tm->b]);
            S[tm->b] += aw * iv_mag(A[tm->a]);
        }
        rho = iv_add(rho, iv_scale(q, tm->w));
        rmag += aw * iv_mag(q);
    }
    return iv_widen(rho, 1.0e-12 * (rmag + iv_width(rho)));
}

static void iso_octree_visit_density_ao(iso_octree_t* o, int level, int ix, int iy, int iz, const int* act, int nact, const double* fslack) {
    const iso_field_t* f = o->f;
    const iso_density_t* d = f->dens;
    const int nf = d->num_fn;
    const double size = o->h * (double)(1 << (o->L - level));
    iso_box_t b;
    b.lo[0] = o->origin[0] + ix * size; b.hi[0] = b.lo[0] + size;
    b.lo[1] = o->origin[1] + iy * size; b.hi[1] = b.lo[1] + size;
    b.lo[2] = o->origin[2] + iz * size; b.hi[2] = b.lo[2] + size;
    o->visited[level]++;

    const iv_t rho = iso_density_bound_ao(f, act, nact, fslack, &b, o->fiv, o->aomag, o->fsens, o->facc);
    const double* S = o->fsens;
    o->group_work += nact;

    const uint8_t sheets = (uint8_t)(((rho.lo <= o->iso_hi && rho.hi >= o->iso_lo) ? 1 : 0) | ((rho.lo <= -o->iso_lo && rho.hi >= -o->iso_hi) ? 2 : 0));
    if (!sheets) return;
    o->kept[level]++;
    if (level == o->L) {
        iso_leaf_t leaf = {ix, iy, iz, sheets};
        md_array_push(o->leaves, leaf, md_get_heap_allocator());
        return;
    }

    // drop shells whose AOs move rho by less than drop_eps here; their bound becomes per-function slack
    int* next = o->active[level];
    double* ns = o->fslack[level];
    memcpy(ns, fslack, sizeof(double) * nf);
    int n = 0;
    for (int k = 0; k < nact; ++k) {
        const iso_ao_shell_t* a = &d->ao_shells[act[k]];
        double effect = 0.0;
        for (int c = 0; c < a->ncart; ++c) {
            const double* ca = d->Cabs + (size_t)(a->ao + c) * nf;
            double e = 0.0;
            for (int fi = 0; fi < nf; ++fi) e += ca[fi] * S[fi];
            effect += e * o->aomag[a->ao + c];
        }
        if (effect < o->drop_eps) {
            for (int c = 0; c < a->ncart; ++c) {
                const double* ca = d->Cabs + (size_t)(a->ao + c) * nf;
                const double m = o->aomag[a->ao + c];
                for (int fi = 0; fi < nf; ++fi) ns[fi] += ca[fi] * m;
            }
        } else {
            next[n++] = act[k];
        }
    }
    iso_octree_children(o, level, ix, iy, iz, next, n, 0.0, ns);
}

// And of a density given as its tiles, by D itself: with p an AO's value at the centre of the box, e how far from it the AO
// gets in the box and m its magnitude there,
//     |phi^T D phi - p^T D p|  <=  2 sum_i |(D p)_i| e_i + e^T |D| e,    and    |phi^T D phi| <= m^T |D| m.
// Of the density as it is evaluated (iso_tiles_t): an AO is 0 beyond its shell's radius at the tiles' cutoff, and so are all
// pairs that are not kept. What is dropped for the subtree is slack of the density itself.
static void iso_octree_visit_density_tiles(iso_octree_t* o, int level, int ix, int iy, int iz, const int* act, int nact, double slack) {
    const iso_density_t* d = o->f->dens;
    const md_gto_dmat_t* dm = d->dmat;
    const size_t num = ISO_TILE * (size_t)dm->nt;
    double* p = o->facc;
    double* e = p + num;
    double* m = e + num;
    double* g = m + num;    // D p
    double* k = g + num;    // |D| m
    int* has  = o->thas;    // whether a tile has any AO here
    int* tile = o->tile;    // those that have
    int num_tile = 0;
    const double size = o->h * (double)(1 << (o->L - level));
    iso_box_t b;
    b.lo[0] = o->origin[0] + ix * size; b.hi[0] = b.lo[0] + size;
    b.lo[1] = o->origin[1] + iy * size; b.hi[1] = b.lo[1] + size;
    b.lo[2] = o->origin[2] + iz * size; b.hi[2] = b.lo[2] + size;
    o->visited[level]++;
    o->group_work += nact;

    int* next = o->active[level];
    int n = 0;
    for (int i = 0; i < nact; ++i) {
        const iso_ao_shell_t* a = &d->ao_shells[act[i]];
        const double r2 = (double)dm->shell_r[act[i]] * (double)dm->shell_r[act[i]];
        double near2 = 0.0, far2 = 0.0;
        for (int x = 0; x < 3; ++x) {
            const double u = b.lo[x] - a->c[x], v = a->c[x] - b.hi[x], far = fmax(fabs(u), fabs(v)), near = fmax(fmax(u, v), 0.0);
            near2 += near * near;
            far2  += far * far;
        }
        if (near2 > r2 * (1.0 + 1.0e-12)) continue;
        next[n++] = act[i];
        iv_t range[ISO_MAX_CART];
        double at_cen[ISO_MAX_CART];
        iso_ao_shell_range(range, at_cen, d, a, &b);
        const uint32_t t0 = dm->shell_tao[act[i]];
        for (int c = 0; c < a->ncart; ++c) {
            iv_t P = range[c];
            if (far2 > r2 * (1.0 - 1.0e-12)) P = iv(fmin(P.lo, 0.0), fmax(P.hi, 0.0));
            p[t0 + c] = at_cen[c];
            e[t0 + c] = fmax(fmax(P.hi - at_cen[c], at_cen[c] - P.lo), 0.0);
            m[t0 + c] = fmax(iv_mag(P), fabs(at_cen[c]));
        }
        for (uint32_t t = t0 / ISO_TILE; t <= (t0 + (uint32_t)a->ncart - 1) / ISO_TILE; ++t) {
            if (!has[t]) { has[t] = 1; tile[num_tile++] = (int)t; }
        }
    }

    double ee = 0.0;        // e^T |D| e
    for (int x = 0; x < num_tile; ++x) {
        const size_t I = (size_t)tile[x];
        const double *pi = p + ISO_TILE * I, *ei = e + ISO_TILE * I, *mi = m + ISO_TILE * I;
        for (uint64_t at = dm->row_ptr[I]; at < dm->row_ptr[I + 1]; ++at) {
            const size_t J = dm->cols[at];
            if (!has[J]) continue;
            const double *pj = p + ISO_TILE * J, *ej = e + ISO_TILE * J, *mj = m + ISO_TILE * J;
            double *gj = g + ISO_TILE * J, *kj = k + ISO_TILE * J;
            const double* D = dm->tiles + 256 * at;
            double sum = 0.0;
            for (int r = 0; r < ISO_TILE; ++r, D += ISO_TILE) {
                if (mi[r] == 0.0) continue;
                double s[3][4] = {{0}};
                for (int c = 0; c < ISO_TILE; c += 4) {
                    for (int q = 0; q < 4; ++q) {
                        const double v = D[c + q], w = fabs(v);
                        s[0][q] += v * pj[c + q];
                        s[1][q] += w * ej[c + q];
                        s[2][q] += w * mj[c + q];
                    }
                }
                g[ISO_TILE * I + r] += s[0][0] + s[0][1] + s[0][2] + s[0][3];
                sum                 += ei[r] * (s[1][0] + s[1][1] + s[1][2] + s[1][3]);
                k[ISO_TILE * I + r] += s[2][0] + s[2][1] + s[2][2] + s[2][3];
                if (J == I) continue;
                for (int c = 0; c < ISO_TILE; ++c) { gj[c] += pi[r] * D[c]; kj[c] += mi[r] * fabs(D[c]); }
            }
            ee += J == I ? sum : 2.0 * sum;
        }
    }
    double at_cen = 0.0, linear = 0.0, most = 0.0;
    for (int x = 0; x < num_tile; ++x) {
        for (size_t i = ISO_TILE * (size_t)tile[x]; i < ISO_TILE * ((size_t)tile[x] + 1); ++i) {
            at_cen += p[i] * g[i];
            linear += fabs(g[i]) * e[i];
            most   += m[i] * k[i];
        }
    }
    const double more = slack + 1.0e-12 * most;     // the sums carry a relative error far below that
    const double off  = 2.0 * linear + ee + more;
    const iv_t rho = iv_isect(iv(at_cen - off, at_cen + off), iv(d->psd ? 0.0 : -most - more, most + more));

    const uint8_t sheets = (uint8_t)(((rho.lo <= o->iso_hi && rho.hi >= o->iso_lo) ? 1 : 0) | ((rho.lo <= -o->iso_lo && rho.hi >= -o->iso_hi) ? 2 : 0));
    if (sheets) {
        o->kept[level]++;
        if (level == o->L) {
            iso_leaf_t leaf = {ix, iy, iz, sheets};
            md_array_push(o->leaves, leaf, md_get_heap_allocator());
        } else {
            const int all = n;
            n = 0;
            for (int i = 0; i < all; ++i) {
                const uint32_t t0 = dm->shell_tao[next[i]];
                double effect = 0.0;
                for (int c = 0; c < d->ao_shells[next[i]].ncart; ++c) effect += 2.0 * m[t0 + c] * k[t0 + c];
                if (effect < o->drop_eps) slack += effect; else next[n++] = next[i];
            }
        }
    }
    for (int x = 0; x < num_tile; ++x) {
        has[tile[x]] = 0;
        for (int q = 0; q < 5; ++q) memset(p + q * num + ISO_TILE * (size_t)tile[x], 0, sizeof(double) * ISO_TILE);
    }
    if (sheets && level < o->L) iso_octree_children(o, level, ix, iy, iz, next, n, slack, NULL);
}

static void iso_octree_visit_density(iso_octree_t* o, int level, int ix, int iy, int iz, const int* act, int nact, const double* fslack) {
    const iso_field_t* f = o->f;
    const int nf = f->dens->num_fn;
    const double size = o->h * (double)(1 << (o->L - level));
    iso_box_t b;
    b.lo[0] = o->origin[0] + ix * size; b.hi[0] = b.lo[0] + size;
    b.lo[1] = o->origin[1] + iy * size; b.hi[1] = b.lo[1] + size;
    b.lo[2] = o->origin[2] + iz * size; b.hi[2] = b.lo[2] + size;
    o->visited[level]++;

    const iv_t rho = iso_density_bound(f, act, nact, fslack, &b, o->fiv, o->gint, o->fsens);
    const double* S = o->fsens;
    o->group_work += nact;

    const uint8_t sheets = (uint8_t)(((rho.lo <= o->iso_hi && rho.hi >= o->iso_lo) ? 1 : 0) | ((rho.lo <= -o->iso_lo && rho.hi >= -o->iso_hi) ? 2 : 0));
    if (!sheets) return;
    o->kept[level]++;
    if (level == o->L) {
        iso_leaf_t leaf = {ix, iy, iz, sheets};
        md_array_push(o->leaves, leaf, md_get_heap_allocator());
        return;
    }

    int* next = o->active[level];
    double* ns = o->fslack[level];
    memcpy(ns, fslack, sizeof(double) * nf);
    int n = 0;
    for (int i = 0; i < nact; ++i) {
        const iso_shell_t* g = &f->shells[act[i]];
        const double m = iv_mag(o->gint[i]);
        if (m * S[g->fn] < o->drop_eps) {
            ns[g->fn] += m;
        } else {
            next[n++] = act[i];
        }
    }
    iso_octree_children(o, level, ix, iy, iz, next, n, 0.0, ns);
}

// The sum of all group tails at distance r (tl: iso_tail_init)
static double iso_surface_tail(const iso_field_t* f, double r, iso_tail_t* tl) {
    if (f->dens) return iso_density_tail(f, r, tl);
    double t = 0.0;
    for (size_t u = 0; u < md_array_size(tl->fn); ++u) t += iso_tail_fn_at(&tl->fn[u], r);
    return t;
}

// The atom box padded until the sum of all group tails is below iso/2: no surface exists outside.
static void iso_composite_surface_box(const iso_field_t* f, double lo[3], double hi[3]);

static void iso_surface_box(const iso_field_t* f, double iso, double lo[3], double hi[3]) {
    if (f->comp) {
        iso_composite_surface_box(f, lo, hi);
        return;
    }
    iso_tail_t tl;
    const bool tail_ok = iso_tail_init(&tl, f);
    double r0 = 0.0;
    for (size_t u = 0; u < md_array_size(tl.fn); ++u) r0 = fmax(r0, tl.fn[u].r0);
    // the first pad = r0 + 0.05 k (k >= 0) with the tails below iso/2. Beyond r0 every tail decreases
    // (r^l exp(-a r^2) does for r^2 >= l / 2a), so k is found by doubling and bisection.
    if (!tail_ok) {
        // no memory for it: padded by what no Gaussian tail of a basis reaches past (exp(-0.05 * 20^2) = 2e-9)
        MD_LOG_ERROR("md_gto_iso: out of memory for the surface box");
        for (int a = 0; a < 3; ++a) { lo[a] = f->atom_min[a] - (r0 + 20.0); hi[a] = f->atom_max[a] + (r0 + 20.0); }
        iso_tail_free(&tl);
        return;
    }
#define ISO_TAIL_AT(k_) iso_surface_tail(f, r0 + 0.05 * (double)(k_), &tl)
    int k_hi = 0;
    while (ISO_TAIL_AT(k_hi) >= 0.5 * iso && r0 + 0.05 * k_hi <= 1.0e3) k_hi = k_hi ? 2 * k_hi : 1;
    int k_lo = k_hi / 2;    // tail(k_lo) >= iso/2 unless k_hi == 0
    if (k_hi > 0) {
        while (k_hi - k_lo > 1) {
            const int k = (k_lo + k_hi) / 2;
            if (ISO_TAIL_AT(k) < 0.5 * iso) k_hi = k; else k_lo = k;
        }
    }
#undef ISO_TAIL_AT
    const double pad = r0 + 0.05 * (double)k_hi;
    iso_tail_free(&tl);
    for (int a = 0; a < 3; ++a) { lo[a] = f->atom_min[a] - pad; hi[a] = f->atom_max[a] + pad; }
}

// The lattice is given in floats: its origin and its cell size are values a float holds. The GPU path
// forms its lattice points as origin + index * h in float, and an origin or h it cannot hold would move
// (or scale) its whole lattice against the one reported and the CPU's: by up to half an ulp of
// |origin| - the largest coordinate there is, the root's corner lying farthest from the molecule
// (6e-7 bohr at 16 bohr, 3e-4 of a core density's 45 au a tenth of a bohr from an oxygen). Held in
// floats, the two lattices differ only by the rounding of each point.
static inline double iso_lattice_float(double x) { return (double)(float)x; }

// Root over the box [lo, hi]: the cube of edge leaf_edge * 2^L centred on it. Returns L and the
// root's origin. The CPU and the GPU paths both take their root from here, so their lattices agree.
static int iso_root_box(const double lo[3], const double hi[3], double leaf_edge, double origin[3]) {
    double ext = 0.0;
    for (int a = 0; a < 3; ++a) ext = fmax(ext, hi[a] - lo[a]);
    int L = 0;
    while (leaf_edge * (double)(1 << L) < ext) L++;
    const double edge = leaf_edge * (double)(1 << L);
    for (int a = 0; a < 3; ++a) origin[a] = iso_lattice_float(0.5 * (lo[a] + hi[a]) - 0.5 * edge);
    return L;
}

// Root: the cube of edge leaf_edge * 2^L centred on the field's surface box.
static int iso_root(const iso_field_t* f, double iso, double leaf_edge, double origin[3]) {
    double lo[3], hi[3];
    iso_surface_box(f, iso, lo, hi);
    return iso_root_box(lo, hi, leaf_edge, origin);
}

// ---------------------------------------------------------------------------------------------
// Composite fields: a function of density fields, bounded over a box through theirs
// ---------------------------------------------------------------------------------------------
// The localized orbital locator (md_qm_lol),
//     LOL = t / (1 + t),   t = D0 / tau,   D0 = c_F sum_s rho_s^(5/3),   tau = sum_s tau_s,
// is non-decreasing in every rho_s and decreasing in every tau_s, and both are density fields of their own
// (tau over the derivative basis: md_qm_kinetic_orbitals). Over a box it therefore lies between its values at
// the ends of their enclosures, which their own bounds make rigorous: nothing of LOL's own is bounded. It is 0
// where the density is below rho_min - still non-decreasing in it - which keeps the surface inside the box where
// the density reaches rho_min (the root). Its value and gradient come from theirs by the chain rule.
//
// The electron localization function (md_qm_elf),
//     ELF = 1 / (1 + chi^2),   chi = (sum_s D_s + d_min) / D0,   D_s = max(0, tau_s - |grad rho_s|^2 / (8 rho_s)),
// needs |grad rho_s|^2 besides. Its components d_a rho = 2 sum_k w_k phi_k d_a phi_k are products of the density's
// functions (the orbitals) and the kinetic energy density's (their derivatives, three per orbital), whose intervals
// over the box both bounds compute anyway: so they are enclosed from those, and ELF by interval arithmetic over the
// formula, rho counted independently where it appears twice (looser, still rigorous). Its gradient needs the
// density's Hessian and tau's gradient: d_b d_a phi_k are the gradients of tau's functions, so it is closed form
// from the two fields' functions at the point.
enum { ISO_COMP_LOL = 1, ISO_COMP_ELF = 2 };

typedef struct iso_composite_t {
    int kind;
    int num_spins;                // 1: rho[0], tau[0] are a closed shell's totals; 2: alpha and beta
    const iso_field_t* rho[2];
    const iso_field_t* tau[2];
    double rho_min;
    double d_min;                 // ELF
    md_gto_iso_field_t* owned[4]; // the fields, destroyed with it
} iso_composite_t;

#define ISO_CF_SPIN 4.557799872345596   // 3/10 (6 pi^2)^(2/3), md_qm.c's QM_ELF_CF_SPIN

// LOL from the fields' values (rho[s], tau[s] per field of c), and its derivatives with respect to them when
// d_rho and d_tau are given. A closed shell's totals are two equal spins of half of them.
static double iso_lol(const iso_composite_t* c, const double* rho, const double* tau, double* d_rho, double* d_tau) {
    const int ns = c->num_spins;
    double rho_sum = 0.0, tau_sum = 0.0, d0 = 0.0, dd0[2] = {0.0, 0.0};
    for (int s = 0; s < ns; ++s) {
        const double r = rho[s] > 0.0 ? rho[s] : 0.0;
        rho_sum += r;
        tau_sum += tau[s] > 0.0 ? tau[s] : 0.0;
        if (ns == 1) {
            const double h = 0.5 * r;   // each spin
            d0 += 2.0 * ISO_CF_SPIN * pow(h, 5.0 / 3.0);
            dd0[s] = r > 0.0 ? 5.0 / 3.0 * ISO_CF_SPIN * pow(h, 2.0 / 3.0) : 0.0;
        } else {
            d0 += ISO_CF_SPIN * pow(r, 5.0 / 3.0);
            dd0[s] = r > 0.0 ? 5.0 / 3.0 * ISO_CF_SPIN * pow(r, 2.0 / 3.0) : 0.0;
        }
    }
    if (d_rho) for (int s = 0; s < ns; ++s) { d_rho[s] = 0.0; d_tau[s] = 0.0; }
    if (!(rho_sum > 0.0) || rho_sum < c->rho_min) return 0.0;
    if (!(tau_sum > 0.0)) return 1.0;   // t without bound
    const double t = d0 / tau_sum;
    const double dl = 1.0 / ((1.0 + t) * (1.0 + t));
    if (d_rho) {
        for (int s = 0; s < ns; ++s) {
            d_rho[s] = rho[s] > 0.0 ? dl * dd0[s] / tau_sum : 0.0;
            d_tau[s] = tau[s] > 0.0 ? -dl * t / tau_sum : 0.0;
        }
    }
    return t / (1.0 + t);
}

// ELF at a point, and its gradient with order >= 1. Each spin's (a closed shell's two halves of the totals):
// rho, grad rho, its Hessian, tau, grad tau, from the functions of the two fields: phi_k and grad phi_k of the
// density's, d_a phi_k = G_ka and grad G_ka = the Hessian of phi_k of tau's (functions 3k + a).
static void iso_elf_eval(const iso_composite_t* c, const double p[3], int order, double* val, double grad[3]) {
    double rho[2] = {0}, g2[2] = {0}, tau[2] = {0}, gr[2][3] = {{0}}, hr[2][3][3] = {{{0}}}, gt[2][3] = {{0}};
    for (int s = 0; s < c->num_spins; ++s) {
        const iso_density_t* dr = c->rho[s]->dens;
        const iso_density_t* dt = c->tau[s]->dens;
        const int nf = dr->num_fn;
        double* buf = (double*)malloc(sizeof(double) * (4 * nf + 4 * dt->num_fn));
        double* a  = buf;
        double* ga = buf + nf;
        double* G  = buf + 4 * nf;
        double* gG = G + dt->num_fn;
        iso_density_functions(dr, p, 1, a, ga);
        iso_density_functions(dt, p, order >= 1 ? 1 : 0, G, gG);
        for (int k = 0; k < nf; ++k) {
            const double w = dr->terms[k].w;
            const double phi = a[k];
            const double dphi[3] = { ga[k], ga[nf + k], ga[2 * nf + k] };
            rho[s] += w * phi * phi;
            for (int x = 0; x < 3; ++x) {
                const double Gx = G[3 * k + x];
                gr[s][x] += 2.0 * w * phi * dphi[x];
                tau[s] += 0.5 * w * Gx * Gx;
                if (order >= 1) {
                    for (int y = 0; y < 3; ++y) {
                        const double H = gG[y * dt->num_fn + 3 * k + x];   // d_y d_x phi_k
                        hr[s][x][y] += 2.0 * w * (dphi[x] * dphi[y] + phi * H);
                        gt[s][y] += w * Gx * H;
                    }
                }
            }
        }
        free(buf);
    }
    // a closed shell's totals: two spins of half of each
    int ns = c->num_spins;
    if (ns == 1) {
        rho[0] *= 0.5; tau[0] *= 0.5;
        for (int x = 0; x < 3; ++x) { gr[0][x] *= 0.5; gt[0][x] *= 0.5; for (int y = 0; y < 3; ++y) hr[0][x][y] *= 0.5; }
        rho[1] = rho[0]; tau[1] = tau[0];
        memcpy(gr[1], gr[0], sizeof(gr[0])); memcpy(gt[1], gt[0], sizeof(gt[0])); memcpy(hr[1], hr[0], sizeof(hr[0]));
        ns = 2;
    }
    if (grad) grad[0] = grad[1] = grad[2] = 0.0;
    *val = 0.0;
    double rho_sum = 0.0, D = c->d_min > 0.0 ? c->d_min : 0.0, D0 = 0.0, gD[3] = {0, 0, 0}, gD0[3] = {0, 0, 0};
    for (int s = 0; s < ns; ++s) {
        g2[s] = gr[s][0] * gr[s][0] + gr[s][1] * gr[s][1] + gr[s][2] * gr[s][2];
        rho_sum += rho[s];
        if (!(rho[s] > 0.0)) continue;
        D0 += ISO_CF_SPIN * pow(rho[s], 5.0 / 3.0);
        for (int x = 0; x < 3; ++x) gD0[x] += 5.0 / 3.0 * ISO_CF_SPIN * pow(rho[s], 2.0 / 3.0) * gr[s][x];
        const double Ds = tau[s] - g2[s] / (8.0 * rho[s]);
        if (Ds <= 0.0) continue;
        D += Ds;
        for (int x = 0; x < 3; ++x) {
            double dg2 = 0.0;   // d_x |grad rho|^2 = 2 grad rho . H e_x
            for (int y = 0; y < 3; ++y) dg2 += 2.0 * gr[s][y] * hr[s][y][x];
            gD[x] += gt[s][x] - dg2 / (8.0 * rho[s]) + g2[s] * gr[s][x] / (8.0 * rho[s] * rho[s]);
        }
    }
    if (!(rho_sum > 0.0) || rho_sum < c->rho_min || !(D0 > 0.0)) return;
    const double chi = D / D0;
    *val = 1.0 / (1.0 + chi * chi);
    if (order >= 1 && grad) {
        const double f = -2.0 * chi / ((1.0 + chi * chi) * (1.0 + chi * chi));
        for (int x = 0; x < 3; ++x) grad[x] = f * (gD[x] - chi * gD0[x]) / D0;
    }
}

// A composite of densities given as their tiles (tau NULL): each spin's rho, grad rho and tau from its tiles
// (md_gto_dmat_evaluate) at the n points xyz, and the field's values of them; NaN where that fails
static void iso_dmat_loc_values(const iso_composite_t* c, const float* xyz, int n, double* val) {
    double rho[2][7] = {{0}}, gr[2][21] = {{0}}, tau[2][7] = {{0}};
    for (int s = 0; s < c->num_spins; ++s) {
        const iso_density_t* d = c->rho[s]->dens;
        if (!md_gto_dmat_evaluate(rho[s], gr[s], tau[s], d->dmat, &d->dbasis, d->dxyz, 0, xyz, (size_t)n, 0, NULL)) {
            for (int i = 0; i < n; ++i) val[i] = NAN;
            return;
        }
    }
    for (int i = 0; i < n; ++i) {
        double r[2] = {0}, t[2] = {0}, g2[2] = {0};
        for (int s = 0; s < c->num_spins; ++s) {
            r[s] = rho[s][i];
            t[s] = tau[s][i];
            g2[s] = gr[s][3 * i] * gr[s][3 * i] + gr[s][3 * i + 1] * gr[s][3 * i + 1] + gr[s][3 * i + 2] * gr[s][3 * i + 2];
        }
        if (c->kind != ISO_COMP_ELF) {
            val[i] = iso_lol(c, r, t, NULL, NULL);
            continue;
        }
        // ELF as iso_elf_eval: a closed shell's totals two spins of half of each
        int ns = c->num_spins;
        if (ns == 1) { r[0] *= 0.5; t[0] *= 0.5; g2[0] *= 0.25; r[1] = r[0]; t[1] = t[0]; g2[1] = g2[0]; ns = 2; }
        double rho_sum = 0.0, D = c->d_min > 0.0 ? c->d_min : 0.0, D0 = 0.0;
        for (int s = 0; s < ns; ++s) {
            rho_sum += r[s];
            if (!(r[s] > 0.0)) continue;
            D0 += ISO_CF_SPIN * pow(r[s], 5.0 / 3.0);
            const double Ds = t[s] - g2[s] / (8.0 * r[s]);
            if (Ds > 0.0) D += Ds;
        }
        if (!(rho_sum > 0.0) || rho_sum < c->rho_min || !(D0 > 0.0)) { val[i] = 0.0; continue; }
        const double chi = D / D0;
        val[i] = 1.0 / (1.0 + chi * chi);
    }
}

static void iso_composite_eval(const iso_composite_t* c, const double p[3], int order, double* val, double grad[3]) {
    if (!c->tau[0]) {
        // of tiles: the value, and its gradient by central differences (the tiles' AOs have no second derivatives)
        const double h = 1.0e-4;
        float q[7][3];
        for (int k = 0; k < 7; ++k) for (int a = 0; a < 3; ++a) q[k][a] = (float)p[a];
        for (int a = 0; a < 3 && order >= 1; ++a) { q[1 + 2 * a][a] = (float)(p[a] + h); q[2 + 2 * a][a] = (float)(p[a] - h); }
        double v[7];
        iso_dmat_loc_values(c, &q[0][0], order >= 1 ? 7 : 1, v);
        *val = v[0];
        if (order >= 1 && grad) {
            for (int a = 0; a < 3; ++a) grad[a] = (v[1 + 2 * a] - v[2 + 2 * a]) / ((double)q[1 + 2 * a][a] - (double)q[2 + 2 * a][a]);
        }
        return;
    }
    if (c->kind == ISO_COMP_ELF) {
        iso_elf_eval(c, p, order, val, grad);
        return;
    }
    double rho[2], tau[2], gr[2][3], gt[2][3];
    for (int s = 0; s < c->num_spins; ++s) {
        iso_eval(c->rho[s], NULL, 0, p, order > 0 ? 1 : 0, &rho[s], gr[s], NULL);
        iso_eval(c->tau[s], NULL, 0, p, order > 0 ? 1 : 0, &tau[s], gt[s], NULL);
    }
    double d_rho[2], d_tau[2];
    *val = iso_lol(c, rho, tau, order > 0 ? d_rho : NULL, d_tau);
    if (order > 0) {
        for (int a = 0; a < 3; ++a) {
            grad[a] = 0.0;
            for (int s = 0; s < c->num_spins; ++s) grad[a] += d_rho[s] * gr[s][a] + d_tau[s] * gt[s][a];
        }
    }
}

// The union of the boxes where each spin's density reaches its share of rho_min (all of it for a closed
// shell's total): outside, the density is below rho_min and LOL 0
static void iso_composite_surface_box(const iso_field_t* f, double lo[3], double hi[3]) {
    const iso_composite_t* c = f->comp;
    for (int a = 0; a < 3; ++a) { lo[a] = DBL_MAX; hi[a] = -DBL_MAX; }
    for (int s = 0; s < c->num_spins; ++s) {
        double l[3], h[3];
        iso_surface_box(c->rho[s], c->num_spins == 1 ? c->rho_min : 0.5 * c->rho_min, l, h);
        for (int a = 0; a < 3; ++a) { lo[a] = fmin(lo[a], l[a]); hi[a] = fmax(hi[a], h[a]); }
    }
}

// A density field's scratch for its bound over a box, every AO shell active (none dropped)
typedef struct iso_comp_sub_t {
    const iso_field_t* f;
    int*    all;
    double* zero;
    iv_t*   A;
    double* aomag;
    double* S;
    double* acc;
} iso_comp_sub_t;

static void iso_comp_sub_init(iso_comp_sub_t* s, const iso_field_t* f) {
    const iso_density_t* d = f->dens;
    s->f = f;
    s->all   = (int*)malloc(sizeof(int) * (d->num_ao_shells + 1));
    s->zero  = (double*)calloc(d->num_fn + 1, sizeof(double));
    s->A     = (iv_t*)malloc(sizeof(iv_t) * (d->num_fn + 1));
    s->aomag = (double*)malloc(sizeof(double) * (d->num_ao + 1));
    s->S     = (double*)malloc(sizeof(double) * (d->num_fn + 1));
    s->acc   = (double*)malloc(sizeof(double) * 5 * (d->num_fn + 1));
    for (int i = 0; i < d->num_ao_shells; ++i) s->all[i] = i;
}

static void iso_comp_sub_free(iso_comp_sub_t* s) {
    free(s->all); free(s->zero); free(s->A); free(s->aomag); free(s->S); free(s->acc);
    memset(s, 0, sizeof(*s));
}

static iv_t iso_comp_sub_bound(iso_comp_sub_t* s, const iso_box_t* b) {
    const iv_t r = iso_density_bound_ao(s->f, s->all, s->f->dens->num_ao_shells, s->zero, b, s->A, s->aomag, s->S, s->acc);
    return iv(fmax(r.lo, 0.0), fmax(r.hi, 0.0));   // a sum of squares with positive weights: rho, tau >= 0
}

static void iso_octree_visit_composite(iso_octree_t* o, int level, int ix, int iy, int iz) {
    const iso_composite_t* c = o->f->comp;
    const double size = o->h * (double)(1 << (o->L - level));
    iso_box_t b;
    b.lo[0] = o->origin[0] + ix * size; b.hi[0] = b.lo[0] + size;
    b.lo[1] = o->origin[1] + iy * size; b.hi[1] = b.lo[1] + size;
    b.lo[2] = o->origin[2] + iz * size; b.hi[2] = b.lo[2] + size;
    o->visited[level]++;

    double rlo[2], rhi[2], tlo[2], thi[2];
    iv_t g2[2];
    for (int s = 0; s < c->num_spins; ++s) {
        iso_comp_sub_t* sr = &o->comp_sub[2 * s];
        iso_comp_sub_t* st = &o->comp_sub[2 * s + 1];
        const iv_t r = iso_comp_sub_bound(sr, &b);
        const iv_t t = iso_comp_sub_bound(st, &b);
        rlo[s] = r.lo; rhi[s] = r.hi;
        tlo[s] = t.lo; thi[s] = t.hi;
        o->group_work += sr->f->dens->num_ao_shells + st->f->dens->num_ao_shells;
        if (c->kind == ISO_COMP_ELF) {
            // d_a rho = 2 sum_k w_k phi_k d_a phi_k from the functions' intervals the two bounds left in A
            const iso_density_t* dr = sr->f->dens;
            g2[s] = iv_pt(0.0);
            for (int x = 0; x < 3; ++x) {
                iv_t d = iv_pt(0.0);
                double mag = 0.0;
                for (int k = 0; k < dr->num_fn; ++k) {
                    const iv_t q = iv_scale(iv_mul(sr->A[k], st->A[3 * k + x]), 2.0 * dr->terms[k].w);
                    d = iv_add(d, q);
                    mag += iv_mag(q);
                }
                d = iv_widen(d, 1.0e-12 * mag);
                g2[s] = iv_add(g2[s], iv_pow(d, 2));
            }
        }
    }
    double f_lo, f_hi;
    if (c->kind == ISO_COMP_ELF) {
        // each spin's (a closed shell's two halves), rho counted independently in D and D0
        int ns = c->num_spins;
        double r_lo[2], r_hi[2], t_lo[2], t_hi[2];
        iv_t gg[2];
        for (int s = 0; s < ns; ++s) { r_lo[s] = rlo[s]; r_hi[s] = rhi[s]; t_lo[s] = tlo[s]; t_hi[s] = thi[s]; gg[s] = g2[s]; }
        if (ns == 1) {
            r_lo[0] *= 0.5; r_hi[0] *= 0.5; t_lo[0] *= 0.5; t_hi[0] *= 0.5; gg[0] = iv_scale(gg[0], 0.25);
            r_lo[1] = r_lo[0]; r_hi[1] = r_hi[0]; t_lo[1] = t_lo[0]; t_hi[1] = t_hi[0]; gg[1] = gg[0];
            ns = 2;
        }
        const double dmin = c->d_min > 0.0 ? c->d_min : 0.0;
        double D_lo = dmin, D_hi = dmin, D0_lo = 0.0, D0_hi = 0.0, rs_lo = 0.0, rs_hi = 0.0;
        for (int s = 0; s < ns; ++s) {
            rs_lo += fmax(r_lo[s], 0.0);
            rs_hi += r_hi[s];
            if (r_lo[s] > 0.0) {
                D_lo += fmax(0.0, t_lo[s] - fmax(gg[s].hi, 0.0) / (8.0 * r_lo[s]));
                D0_lo += ISO_CF_SPIN * pow(r_lo[s], 5.0 / 3.0);
            }
            if (r_hi[s] > 0.0) {
                D_hi += fmax(0.0, t_hi[s] - fmax(gg[s].lo, 0.0) / (8.0 * r_hi[s]));
                D0_hi += ISO_CF_SPIN * pow(r_hi[s], 5.0 / 3.0);
            }
        }
        if (!(rs_hi >= c->rho_min) || !(D0_hi > 0.0)) {
            f_lo = f_hi = 0.0;
        } else {
            const double chi_lo = D_lo / D0_hi;
            const double chi_hi = D0_lo > 0.0 ? D_hi / D0_lo : INFINITY;
            f_hi = 1.0 / (1.0 + chi_lo * chi_lo);
            f_lo = (rs_lo < c->rho_min || !isfinite(chi_hi)) ? 0.0 : 1.0 / (1.0 + chi_hi * chi_hi);
        }
    } else {
        // monotone: the least at the least densities and the most kinetic energy, the most the other way round
        f_lo = iso_lol(c, rlo, thi, NULL, NULL);
        f_hi = iso_lol(c, rhi, tlo, NULL, NULL);
    }
    // LOL, ELF >= 0: the positive sheet only
    const uint8_t sheets = (f_lo <= o->iso_hi && f_hi >= o->iso_lo) ? 1 : 0;
    if (!sheets) return;
    o->kept[level]++;
    if (level == o->L) {
        iso_leaf_t leaf = {ix, iy, iz, sheets};
        md_array_push(o->leaves, leaf, md_get_heap_allocator());
        return;
    }
    iso_octree_children(o, level, ix, iy, iz, NULL, 0, 0.0, NULL);
}

static bool iso_octree_of_ao_shells(const iso_octree_t* o) {
    return o->f->dens && (o->dens_bound == ISO_DENS_BOUND_AO || o->f->num_shells == 0);
}

static void iso_octree_visit_any(iso_octree_t* o, int level, int ix, int iy, int iz, const int* act, int nact, double slack, const double* fslack) {
    if (o->f->comp)                      iso_octree_visit_composite(o, level, ix, iy, iz);
    else if (o->f->dens && o->f->dens->dmat) iso_octree_visit_density_tiles(o, level, ix, iy, iz, act, nact, slack);
    else if (iso_octree_of_ao_shells(o)) iso_octree_visit_density_ao(o, level, ix, iy, iz, act, nact, fslack);
    else if (o->f->dens)                 iso_octree_visit_density(o, level, ix, iy, iz, act, nact, fslack);
    else                                 iso_octree_visit(o, level, ix, iy, iz, act, nact, slack);
}

static void iso_octree_children(iso_octree_t* o, int level, int ix, int iy, int iz, const int* act, int nact, double slack, const double* fslack) {
    if (level + 1 < o->stop) {
        for (int c = 0; c < 8; ++c) {
            iso_octree_visit_any(o, level + 1, 2 * ix + (c & 1), 2 * iy + ((c >> 1) & 1), 2 * iz + ((c >> 2) & 1), act, nact, slack, fslack);
        }
        return;
    }
    // act and fslack are this node's scratch, which the next node of its level writes over
    iso_octree_node_t n = {.level = level, .x = ix, .y = iy, .z = iz, .nact = nact, .slack = slack};
    if (act) {
        n.act = (int*)malloc(sizeof(int) * (nact + 1));
        memcpy(n.act, act, sizeof(int) * nact);
    }
    if (fslack) {
        const int nf = o->f->dens->num_fn;
        n.fslack = (double*)malloc(sizeof(double) * (nf + 1));
        memcpy(n.fslack, fslack, sizeof(double) * nf);
    }
    md_array_push(o->left, n, md_get_heap_allocator());
}

static void iso_octree_left_free(iso_octree_node_t* left) {
    for (size_t i = 0; i < md_array_size(left); ++i) { free(left[i].act); free(left[i].fslack); }
    md_array_free(left, md_get_heap_allocator());
}

// A walker: the tree's settings, with scratch, leaves and stats of its own, one per thread
static void iso_octree_walker_init(iso_octree_t* w, const iso_octree_t* o) {
    const iso_field_t* f = o->f;
    *w = *o;
    if (f->comp) {
        w->comp_sub = (iso_comp_sub_t*)malloc(sizeof(iso_comp_sub_t) * 4);
        for (int sp = 0; sp < f->comp->num_spins; ++sp) {
            iso_comp_sub_init(&w->comp_sub[2 * sp], f->comp->rho[sp]);
            iso_comp_sub_init(&w->comp_sub[2 * sp + 1], f->comp->tau[sp]);
        }
        return;
    }
    const int num_act = f->num_shells + (iso_octree_of_ao_shells(o) ? f->dens->num_ao_shells : 0);
    for (int l = 0; l <= o->L; ++l) w->active[l] = (int*)malloc(sizeof(int) * (num_act + 1));
    if (f->dens) {
        const int nf = f->dens->num_fn;
        for (int l = 0; l <= o->L; ++l) w->fslack[l] = (double*)malloc(sizeof(double) * (nf + 1));
        w->fiv   = (iv_t*)malloc(sizeof(iv_t) * (nf + 1));
        w->fsens = (double*)malloc(sizeof(double) * (nf + 1));
        w->gint  = (iv_t*)malloc(sizeof(iv_t) * (f->num_shells + 1));
        w->aomag = (double*)malloc(sizeof(double) * (f->dens->num_ao + 1));
        const md_gto_dmat_t* dm = f->dens->dmat;
        w->facc  = dm ? (double*)calloc(5 * ISO_TILE * (size_t)dm->nt, sizeof(double)) : (double*)malloc(sizeof(double) * 5 * (nf + 1));
        if (dm) {
            w->thas = (int*)calloc(dm->nt, sizeof(int));
            w->tile = (int*)malloc(sizeof(int) * dm->nt);
        }
    }
}

static void iso_octree_walker_free(iso_octree_t* w) {
    if (w->comp_sub) for (int k = 0; k < 2 * w->f->comp->num_spins; ++k) iso_comp_sub_free(&w->comp_sub[k]);
    free(w->comp_sub);
    for (int l = 0; l <= ISO_MAX_LEVEL; ++l) { free(w->active[l]); free(w->fslack[l]); }
    free(w->fiv); free(w->fsens); free(w->gint); free(w->aomag); free(w->facc); free(w->thas); free(w->tile);
    md_array_free(w->leaves, md_get_heap_allocator());
    iso_octree_left_free(w->left);
}

typedef struct iso_octree_part_t {
    iso_leaf_t*        leaves;   // md_array
    iso_octree_node_t* left;     // md_array
} iso_octree_part_t;

typedef struct iso_octree_round_t {
    const iso_octree_node_t* nodes;
    iso_octree_t*            walkers;   // per thread_idx
    iso_octree_part_t*       parts;     // per child: eight for each of the nodes
} iso_octree_round_t;

static void iso_octree_round(void* arg, uint32_t beg, uint32_t end, uint32_t thread_idx) {
    iso_octree_round_t* r = (iso_octree_round_t*)arg;
    iso_octree_t* w = &r->walkers[thread_idx];
    for (uint32_t i = beg; i < end; ++i) {
        const iso_octree_node_t* n = &r->nodes[i / 8];
        const int c = (int)(i % 8);
        iso_octree_visit_any(w, n->level + 1, 2 * n->x + (c & 1), 2 * n->y + ((c >> 1) & 1), 2 * n->z + ((c >> 2) & 1), n->act, n->nact, n->slack, n->fslack);
        r->parts[i].leaves = w->leaves;
        r->parts[i].left   = w->left;
        w->leaves = NULL;
        w->left   = NULL;
    }
}

// False if ex was cancelled: the leaves are incomplete then. The leaves and their order do not depend on ex: a round's
// parts are put together in the order of a walk down the tree.
static bool iso_octree_build_range(iso_octree_t* o, const iso_field_t* f, double iso_lo, double iso_hi, double h, int scheme, uint32_t mask, double t2_max_size,
                                   const md_executor_t* ex) {
    md_allocator_i* heap = md_get_heap_allocator();
    const double iso = iso_lo;
    memset(o, 0, sizeof(*o));
    o->L = iso_root(f, iso, h, o->origin);
    if (f->of && !f->has_crit && iso_field_with_groups(&o->own, f)) {
        iso_field_crits(&o->own, ISO_NUM_CRIT);
        f = &o->own;
    }
    o->f = f;
    o->iso = iso;
    o->iso_lo = iso_lo;
    o->iso_hi = iso_hi;
    o->h = h;
    o->scheme = scheme;
    o->t2_max_size = t2_max_size;
    o->mask = scheme == ISO_SCHEME_CASCADE ? 0 : (mask | (1u << scheme));
    o->drop_eps = (f->dens ? 1.0e-6 : 1.0e-4) * iso;
    o->dens_bound = iso_dens_bound_default;

    md_tick_t t0 = md_tick_now();
    const uint32_t num_walkers = md_executor_num_threads(ex);
    iso_octree_t* walkers = (iso_octree_t*)malloc(sizeof(iso_octree_t) * num_walkers);
    for (uint32_t t = 0; t < num_walkers; ++t) {
        iso_octree_walker_init(&walkers[t], o);
        walkers[t].stop = num_walkers > 1 ? 2 : INT_MAX;
    }

    // From the root on this thread: all of it, or the first levels
    const int num_all = iso_octree_of_ao_shells(o) ? f->dens->num_ao_shells : f->num_shells;
    int* all = (int*)malloc(sizeof(int) * (num_all + 1));
    for (int i = 0; i < num_all; ++i) all[i] = i;
    double* zero = f->dens ? (double*)calloc(f->dens->num_fn + 1, sizeof(double)) : NULL;
    iso_octree_visit_any(&walkers[0], 0, 0, 0, 0, all, num_all, 0.0, zero);
    free(zero);
    free(all);
    o->leaves = walkers[0].leaves;
    iso_octree_node_t* nodes = walkers[0].left;
    walkers[0].leaves = NULL;
    walkers[0].left   = NULL;

    // Then what is left of it over ex, two levels a round until there is enough to share, and to the leaves after that
    bool ok = true;
    while (ok && md_array_size(nodes) > 0) {
        const uint32_t num_parts = 8 * (uint32_t)md_array_size(nodes);
        const int stop = num_parts < 16 * num_walkers ? nodes[0].level + 3 : INT_MAX;
        for (uint32_t t = 0; t < num_walkers; ++t) walkers[t].stop = stop;
        iso_octree_round_t round = {.nodes = nodes, .walkers = walkers, .parts = (iso_octree_part_t*)calloc(num_parts, sizeof(iso_octree_part_t))};
        ok = md_parallel_for(ex, num_parts, 1, iso_octree_round, &round);
        iso_octree_node_t* next = NULL;
        for (uint32_t i = 0; i < num_parts; ++i) {
            iso_octree_part_t* p = &round.parts[i];
            if (p->leaves) md_array_push_array(o->leaves, p->leaves, md_array_size(p->leaves), heap);
            if (p->left)   md_array_push_array(next, p->left, md_array_size(p->left), heap);
            md_array_free(p->leaves, heap);
            md_array_free(p->left, heap);
        }
        free(round.parts);
        iso_octree_left_free(nodes);
        nodes = next;
    }
    iso_octree_left_free(nodes);

    for (uint32_t t = 0; t < num_walkers; ++t) {
        const iso_octree_t* w = &walkers[t];
        for (int l = 0; l <= ISO_MAX_LEVEL; ++l) { o->visited[l] += w->visited[l]; o->kept[l] += w->kept[l]; }
        for (int b = 0; b < ISO_BOUND_COUNT; ++b) o->decided_by[b] += w->decided_by[b];
        o->group_work += w->group_work;
        o->enclosures += w->enclosures;
        iso_octree_walker_free(&walkers[t]);
    }
    free(walkers);
    o->seconds = iso_seconds_since(t0);
    return ok;
}

static void iso_octree_build_ex(iso_octree_t* o, const iso_field_t* f, double iso, double h, int scheme, uint32_t mask, double t2_max_size) {
    iso_octree_build_range(o, f, iso, iso, h, scheme, mask, t2_max_size, NULL);
}

static void iso_octree_build(iso_octree_t* o, const iso_field_t* f, double iso, double h, int scheme, uint32_t mask) {
    iso_octree_build_ex(o, f, iso, h, scheme, mask, 2.0);
}

static void iso_octree_free(iso_octree_t* o) {
    md_array_free(o->leaves, md_get_heap_allocator());
    iso_field_free(&o->own);
    memset(o, 0, sizeof(*o));
}

// Leaves of an octree built with leaf edge h * 2^k, expanded into the (2^k)^3 cells of edge h
// they contain. Same root, so the lattice is identical to the one of a tree built at h.
static iso_leaf_t* iso_bricks_to_cells(const iso_octree_t* o, int k, int* out_n) {
    const int B = 1 << k;
    const int nl = (int)md_array_size(o->leaves);
    iso_leaf_t* cells = (iso_leaf_t*)malloc(sizeof(iso_leaf_t) * (size_t)nl * B * B * B + 1);
    int n = 0;
    for (int li = 0; li < nl; ++li) {
        const iso_leaf_t* l = &o->leaves[li];
        for (int z = 0; z < B; ++z) for (int y = 0; y < B; ++y) for (int x = 0; x < B; ++x) {
            cells[n++] = (iso_leaf_t){l->x * B + x, l->y * B + y, l->z * B + z, l->sheets};
        }
    }
    *out_n = n;
    return cells;
}

// ---------------------------------------------------------------------------------------------
// Surface Nets over a sparse set of lattice cells, one sheet at a time (psi = +iso, psi = -iso)
// ---------------------------------------------------------------------------------------------

// Corner values of a set of 4^3 cell bricks, 125 per brick (faces shared between bricks are stored
// twice). The compact form a cache keeps: about 0.5 KB per brick.
typedef struct iso_brick_store_t {
    uint32_t  num_bricks;
    int32_t*  coord;          // 4 per brick: x, y, z in brick units, sheet mask
    float*    corner;         // 125 per brick, x fastest
    iso_map_t map;            // brick key -> index
} iso_brick_store_t;

// The brick lattice corner (x, y, z) is read from: of the up to 8 bricks holding it (a corner on a
// brick face is shared), the owner - the brick holding it at local 0..3 - when present, else the
// first present neighbour in a fixed order. Returns the brick index and the corner's local index
// there, or false. Only that brick has to evaluate the corner.
static bool iso_brick_store_owner(const iso_brick_store_t* s, int x, int y, int z, uint32_t* out_brick, int* out_local) {
    const int g[3] = {x, y, z};
    int b0[3], l0[3];
    for (int a = 0; a < 3; ++a) { b0[a] = g[a] >> 2; l0[a] = g[a] & 3; }
    for (int k = 0; k < 8; ++k) {
        int b[3], l[3];
        bool ok = true;
        for (int a = 0; a < 3 && ok; ++a) {
            const int alt = (k >> a) & 1;
            if (alt && l0[a] != 0) ok = false;
            b[a] = b0[a] - alt;
            l[a] = alt ? 4 : l0[a];
            if (b[a] < 0) ok = false;
        }
        if (!ok) continue;
        uint32_t bi;
        if (iso_map_get(&s->map, iso_key3(b[0], b[1], b[2]), &bi)) {
            *out_brick = bi;
            *out_local = l[0] + 5 * l[1] + 25 * l[2];
            return true;
        }
    }
    return false;
}

static bool iso_brick_store_corner(const iso_brick_store_t* s, int x, int y, int z, float* out) {
    uint32_t bi;
    int li;
    if (!iso_brick_store_owner(s, x, y, z, &bi, &li)) return false;
    *out = s->corner[125 * (size_t)bi + li];
    return true;
}

typedef struct iso_lattice_t {
    const iso_field_t* f;
    double     origin[3];
    double     h;
    iso_map_t  corner_map;
    double*    corner_val;    // md_array
    long       evals;
    const iso_brick_store_t* store;   // when set: corners come from the store, nothing is inserted
} iso_lattice_t;

static double iso_lattice_corner(iso_lattice_t* lat, int x, int y, int z) {
    if (lat->store) {
        float v;
        if (iso_brick_store_corner(lat->store, x, y, z, &v)) return v;
        const double p[3] = {lat->origin[0] + x * lat->h, lat->origin[1] + y * lat->h, lat->origin[2] + z * lat->h};
        return iso_value(lat->f, p);   // outside every brick: no surface there, but stay correct. Not counted: threads read here
    }
    const uint64_t key = iso_key3(x, y, z);
    uint32_t idx;
    if (iso_map_get(&lat->corner_map, key, &idx)) return lat->corner_val[idx];
    const double p[3] = {lat->origin[0] + x * lat->h, lat->origin[1] + y * lat->h, lat->origin[2] + z * lat->h};
    const double v = iso_value(lat->f, p);
    lat->evals++;
    iso_map_put(&lat->corner_map, key, (uint32_t)md_array_size(lat->corner_val));
    md_array_push(lat->corner_val, v, md_get_heap_allocator());
    return v;
}

typedef struct iso_mesh_t {
    int       sheet;          // +1 or -1
    double    iso;
    double    h;
    double*   pos;            // md_array, 3 per vertex
    double*   nrm;            // md_array, 3 per vertex, outward unit normal
    double*   res;            // md_array, 1 per vertex: |f|/|grad f| after the last projection
    uint32_t* quad;           // md_array, 4 per quad
    uint32_t* tri;            // md_array, 3 per triangle
    int       open_edges;     // crossing edges whose four cells were not all present (must be 0)
    int       ambiguous;      // cells the bound kept whose corners show no crossing
} iso_mesh_t;

static inline int iso_mesh_nv(const iso_mesh_t* m) { return (int)(md_array_size(m->pos) / 3); }
static inline int iso_mesh_nt(const iso_mesh_t* m) { return (int)(md_array_size(m->tri) / 3); }

static void iso_mesh_free(iso_mesh_t* m) {
    md_allocator_i* heap = md_get_heap_allocator();
    md_array_free(m->pos, heap); md_array_free(m->nrm, heap); md_array_free(m->res, heap);
    md_array_free(m->quad, heap); md_array_free(m->tri, heap);
    memset(m, 0, sizeof(*m));
}

static const int iso_cube_edges[12][2] = {
    {0, 1}, {2, 3}, {4, 5}, {6, 7},   // x
    {0, 2}, {1, 3}, {4, 6}, {5, 7},   // y
    {0, 4}, {1, 5}, {2, 6}, {3, 7},   // z
};

// What ISO_NETS_PART cells give: put together in the order of the cells, the mesh does not depend on what ran where
#define ISO_NETS_PART 4096

typedef struct iso_nets_part_t {
    int*      cell;           // md_array, the cells with a vertex
    double*   pos;            // md_array, 3 per vertex
    uint32_t* quad;           // md_array, 4 per quad
    int       open_edges;
    int       ambiguous;
} iso_nets_part_t;

typedef struct iso_nets_t {
    iso_lattice_t*    lat;
    const iso_leaf_t* cells;
    int               num_cells;
    int               sheet;
    double            iso;
    iso_map_t         cell_map;   // cell key -> vertex, complete before the quads
    iso_nets_part_t*  parts;
} iso_nets_t;

static void iso_nets_vertices(void* arg, uint32_t beg, uint32_t end, uint32_t thread_idx) {
    (void)thread_idx;
    iso_nets_t* n = (iso_nets_t*)arg;
    iso_lattice_t* lat = n->lat;
    md_allocator_i* heap = md_get_heap_allocator();
    const uint8_t bit = n->sheet > 0 ? 1 : 2;
    for (uint32_t pi = beg; pi < end; ++pi) {
        iso_nets_part_t* out = &n->parts[pi];
        const int first = (int)pi * ISO_NETS_PART, last = first + ISO_NETS_PART < n->num_cells ? first + ISO_NETS_PART : n->num_cells;
        for (int ci = first; ci < last; ++ci) {
            const iso_leaf_t* c = &n->cells[ci];
            if (!(c->sheets & bit)) continue;
            double fv[8];
            int mask = 0;
            for (int k = 0; k < 8; ++k) {
                fv[k] = n->sheet * iso_lattice_corner(lat, c->x + (k & 1), c->y + ((k >> 1) & 1), c->z + ((k >> 2) & 1)) - n->iso;
                if (fv[k] > 0) mask |= 1 << k;
            }
            if (mask == 0 || mask == 0xFF) { out->ambiguous++; continue; }
            double acc[3] = {0}, cnt = 0;
            for (int e = 0; e < 12; ++e) {
                const int a = iso_cube_edges[e][0], b = iso_cube_edges[e][1];
                if (((mask >> a) & 1) == ((mask >> b) & 1)) continue;
                const double t = fv[a] / (fv[a] - fv[b]);
                for (int d = 0; d < 3; ++d) {
                    const double pa = (a >> d) & 1, pb = (b >> d) & 1;
                    acc[d] += pa + t * (pb - pa);
                }
                cnt += 1;
            }
            const double p[3] = {lat->origin[0] + (c->x + acc[0] / cnt) * lat->h,
                                 lat->origin[1] + (c->y + acc[1] / cnt) * lat->h,
                                 lat->origin[2] + (c->z + acc[2] / cnt) * lat->h};
            md_array_push(out->cell, ci, heap);
            md_array_push_array(out->pos, p, 3, heap);
        }
    }
}

// One quad per crossing lattice edge, from the four cells around it
static void iso_nets_quads(void* arg, uint32_t beg, uint32_t end, uint32_t thread_idx) {
    (void)thread_idx;
    iso_nets_t* n = (iso_nets_t*)arg;
    iso_lattice_t* lat = n->lat;
    md_allocator_i* heap = md_get_heap_allocator();
    for (uint32_t pi = beg; pi < end; ++pi) {
        iso_nets_part_t* out = &n->parts[pi];
        for (size_t i = 0; i < md_array_size(out->cell); ++i) {
            const iso_leaf_t* c = &n->cells[out->cell[i]];
            uint32_t v0;
            if (!iso_map_get(&n->cell_map, iso_key3(c->x, c->y, c->z), &v0)) continue;
            const double f0 = n->sheet * iso_lattice_corner(lat, c->x, c->y, c->z) - n->iso;
            for (int a = 0; a < 3; ++a) {
                const int o[3] = {a == 0, a == 1, a == 2};
                const double f1 = n->sheet * iso_lattice_corner(lat, c->x + o[0], c->y + o[1], c->z + o[2]) - n->iso;
                if ((f0 > 0) == (f1 > 0)) continue;
                const int u = (a + 1) % 3, w = (a + 2) % 3;
                int q[4][3];
                for (int k = 0; k < 4; ++k) { q[k][0] = c->x; q[k][1] = c->y; q[k][2] = c->z; }
                q[1][u] -= 1;
                q[2][u] -= 1; q[2][w] -= 1;
                q[3][w] -= 1;
                uint32_t vi[4];
                bool ok = true;
                for (int k = 0; k < 4 && ok; ++k) ok = iso_map_get(&n->cell_map, iso_key3(q[k][0], q[k][1], q[k][2]), &vi[k]);
                if (!ok) { out->open_edges++; continue; }
                if (f0 <= 0) { const uint32_t t = vi[1]; vi[1] = vi[3]; vi[3] = t; }
                md_array_push_array(out->quad, vi, 4, heap);
            }
        }
    }
}

// cells: (x,y,z) triples, each once. sheets: per cell, which sheets the cell may contain (bit 0: +, bit 1: -).
// False if ex was cancelled: the mesh is empty then.
static bool iso_surface_nets(iso_mesh_t* out, iso_lattice_t* lat, const iso_leaf_t* cells, int num_cells, int sheet, double iso, const md_executor_t* ex) {
    md_allocator_i* heap = md_get_heap_allocator();
    memset(out, 0, sizeof(*out));
    out->sheet = sheet;
    out->iso = iso;
    out->h = lat->h;
    if (!lat->store) ex = NULL;     // its corners are evaluated as they are met, and kept in the lattice

    const uint32_t num_parts = (uint32_t)((num_cells + ISO_NETS_PART - 1) / ISO_NETS_PART);
    iso_nets_t n = {.lat = lat, .cells = cells, .num_cells = num_cells, .sheet = sheet, .iso = iso};
    n.parts = (iso_nets_part_t*)calloc(num_parts + 1, sizeof(iso_nets_part_t));

    bool ok = md_parallel_for(ex, num_parts, 1, iso_nets_vertices, &n);
    size_t nv = 0;
    for (uint32_t p = 0; p < num_parts; ++p) nv += md_array_size(n.parts[p].cell);
    iso_map_init(&n.cell_map, (uint32_t)nv);
    if (ok) {
        uint32_t v = 0;
        md_array_ensure(out->pos, 3 * nv, heap);
        for (uint32_t p = 0; p < num_parts; ++p) {
            const iso_nets_part_t* part = &n.parts[p];
            for (size_t i = 0; i < md_array_size(part->cell); ++i) {
                const iso_leaf_t* c = &cells[part->cell[i]];
                iso_map_put(&n.cell_map, iso_key3(c->x, c->y, c->z), v++);
            }
            if (part->pos) md_array_push_array(out->pos, part->pos, md_array_size(part->pos), heap);
        }
        ok = md_parallel_for(ex, num_parts, 1, iso_nets_quads, &n);
    }
    for (uint32_t p = 0; p < num_parts; ++p) {
        iso_nets_part_t* part = &n.parts[p];
        if (ok && part->quad) md_array_push_array(out->quad, part->quad, md_array_size(part->quad), heap);
        out->open_edges += part->open_edges;
        out->ambiguous  += part->ambiguous;
        md_array_free(part->cell, heap);
        md_array_free(part->pos, heap);
        md_array_free(part->quad, heap);
    }
    if (!ok) md_array_shrink(out->pos, 0);
    free(n.parts);
    iso_map_free(&n.cell_map);
    return ok;
}

// ---------------------------------------------------------------------------------------------
// Mesh refinement against the analytic field
// ---------------------------------------------------------------------------------------------

// A Newton step of p towards sheet*psi = iso, psi there being v and its gradient g. Clamped to max_step. Writes |f|/|grad f|
// and the outward unit normal. False, with p as it was: there is none to take, or it is the last look (last).
static bool iso_project_step(double p[3], double nrm[3], double* res, double v, const double grad[3], int sheet, double iso, double max_step, bool last) {
    const double fv = sheet * v - iso;
    const double g[3] = {grad[0] * sheet, grad[1] * sheet, grad[2] * sheet};
    const double g2 = g[0] * g[0] + g[1] * g[1] + g[2] * g[2];
    if (g2 <= 1e-300) { *res = INFINITY; return false; }
    const double gl = sqrt(g2);
    for (int a = 0; a < 3; ++a) nrm[a] = -g[a] / gl;   // f > 0 inside, so outward is -grad f
    *res = fabs(fv) / gl;
    if (last || *res < 1.0e-9) return false;
    double step = fv / g2;
    const double len = fabs(step) * gl;
    if (len > max_step) step *= max_step / len;
    for (int a = 0; a < 3; ++a) p[a] -= step * g[a];
    return true;
}

// Newton projection of p onto sheet*psi = iso. Step clamped to max_step. Returns |f|/|grad f|,
// writes the outward unit normal.
static double iso_project_point(const iso_field_t* f, double p[3], int sheet, double iso, double max_step, int max_iter, double nrm[3]) {
    double res = 0.0;
    for (int it = 0; it <= max_iter; ++it) {
        double v, g[3];
        iso_eval(f, NULL, 0, p, 1, &v, g, NULL);
        if (!iso_project_step(p, nrm, &res, v, g, sheet, iso, max_step, it == max_iter)) break;
    }
    return res;
}

typedef struct iso_project_t {
    iso_mesh_t*        m;
    const iso_field_t* f;
    int                first;
    int                max_iter;
} iso_project_t;

static void iso_project_run(void* arg, uint32_t beg, uint32_t end, uint32_t thread_idx) {
    (void)thread_idx;
    const iso_project_t* p = (const iso_project_t*)arg;
    iso_mesh_t* m = p->m;
    if (p->f->dens && p->f->dens->dmat) {
        // Neighbours at once, which the same AOs reach
        for (uint32_t b = beg; b < end; b += ISO_TILES_POINTS) {
            int of[ISO_TILES_POINTS], n = 0;
            for (uint32_t i = b; i < end && n < ISO_TILES_POINTS; ++i) { of[n++] = p->first + (int)i; m->res[p->first + (int)i] = 0.0; }
            for (int it = 0; it <= p->max_iter && n > 0; ++it) {
                double q[3 * ISO_TILES_POINTS], v[ISO_TILES_POINTS], g[3 * ISO_TILES_POINTS];
                for (int i = 0; i < n; ++i) memcpy(q + 3 * i, m->pos + 3 * of[i], sizeof(double) * 3);
                iso_tiles_eval(p->f->dens, q, n, 1, v, g);
                int left = 0;
                for (int i = 0; i < n; ++i) {
                    const int k = of[i];
                    if (iso_project_step(m->pos + 3 * k, m->nrm + 3 * k, &m->res[k], v[i], g + 3 * i, m->sheet, m->iso, 0.5 * m->h, it == p->max_iter)) of[left++] = k;
                }
                n = left;
            }
        }
        return;
    }
    for (int i = p->first + (int)beg; i < p->first + (int)end; ++i) {
        m->res[i] = iso_project_point(p->f, m->pos + 3 * i, m->sheet, m->iso, 0.5 * m->h, p->max_iter, m->nrm + 3 * i);
    }
}

// The vertices from 'first' on. False if ex was cancelled.
static bool iso_mesh_project_from(iso_mesh_t* m, const iso_field_t* f, int first, int max_iter, const md_executor_t* ex) {
    iso_project_t p = {.m = m, .f = f, .first = first, .max_iter = max_iter};
    return md_parallel_for(ex, (uint32_t)(iso_mesh_nv(m) - first), 32, iso_project_run, &p);
}

static bool iso_mesh_project(iso_mesh_t* m, const iso_field_t* f, int max_iter, const md_executor_t* ex) {
    md_allocator_i* heap = md_get_heap_allocator();
    const int nv = iso_mesh_nv(m);
    md_array_resize(m->nrm, (size_t)(3 * nv), heap);
    md_array_resize(m->res, (size_t)nv, heap);
    return iso_mesh_project_from(m, f, 0, max_iter, ex);
}

static inline double iso_dist2(const double* a, const double* b) {
    const double d[3] = {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
    return d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
}

// Quads to triangles along the shorter diagonal of the (projected) quad.
static void iso_mesh_triangulate(iso_mesh_t* m) {
    md_allocator_i* heap = md_get_heap_allocator();
    md_array_shrink(m->tri, 0);
    const int nq = (int)(md_array_size(m->quad) / 4);
    for (int i = 0; i < nq; ++i) {
        const uint32_t* q = m->quad + 4 * i;
        const double d02 = iso_dist2(m->pos + 3 * q[0], m->pos + 3 * q[2]);
        const double d13 = iso_dist2(m->pos + 3 * q[1], m->pos + 3 * q[3]);
        if (d02 <= d13) {
            const uint32_t t[6] = {q[0], q[1], q[2], q[0], q[2], q[3]};
            md_array_push_array(m->tri, t, 6, heap);
        } else {
            const uint32_t t[6] = {q[0], q[1], q[3], q[1], q[2], q[3]};
            md_array_push_array(m->tri, t, 6, heap);
        }
    }
}

// Vertex one-rings as CSR from the triangle edges.
static void iso_mesh_adjacency(const iso_mesh_t* m, int** out_off, int** out_adj) {
    const int nv = iso_mesh_nv(m), nt = iso_mesh_nt(m);
    int* deg = (int*)calloc(nv + 1, sizeof(int));
    iso_map_t seen;
    iso_map_init(&seen, (uint32_t)(nt * 3));
    uint32_t* pairs = (uint32_t*)malloc(sizeof(uint32_t) * nt * 6);
    int np = 0;
    for (int t = 0; t < nt; ++t) {
        for (int e = 0; e < 3; ++e) {
            uint32_t a = m->tri[3 * t + e], b = m->tri[3 * t + (e + 1) % 3];
            if (a > b) { uint32_t x = a; a = b; b = x; }
            const uint64_t key = ((uint64_t)a << 32) | b;
            uint32_t dummy;
            if (iso_map_get(&seen, key, &dummy)) continue;
            iso_map_put(&seen, key, 1);
            pairs[2 * np] = a; pairs[2 * np + 1] = b; np++;
            deg[a]++; deg[b]++;
        }
    }
    int* off = (int*)malloc(sizeof(int) * (nv + 1));
    off[0] = 0;
    for (int i = 0; i < nv; ++i) off[i + 1] = off[i] + deg[i];
    int* adj = (int*)malloc(sizeof(int) * (off[nv] + 1));
    for (int i = 0; i < nv; ++i) deg[i] = off[i];
    for (int i = 0; i < np; ++i) {
        adj[deg[pairs[2 * i]]++] = (int)pairs[2 * i + 1];
        adj[deg[pairs[2 * i + 1]]++] = (int)pairs[2 * i];
    }
    free(pairs); free(deg);
    iso_map_free(&seen);
    *out_off = off;
    *out_adj = adj;
}

// Tangential Laplacian relaxation: move toward the one-ring centroid within the tangent plane,
// then reproject. Jacobi style so the result does not depend on vertex order. False if ex was cancelled.
static bool iso_mesh_relax(iso_mesh_t* m, const iso_field_t* f, int iterations, double lambda, const md_executor_t* ex) {
    int *off, *adj;
    iso_mesh_adjacency(m, &off, &adj);
    const int nv = iso_mesh_nv(m);
    double* np = (double*)malloc(sizeof(double) * 3 * nv);
    bool ok = true;
    for (int it = 0; it < iterations && ok; ++it) {
        for (int i = 0; i < nv; ++i) {
            const double* p = m->pos + 3 * i;
            const double* n = m->nrm + 3 * i;
            double c[3] = {0}, k = off[i + 1] - off[i];
            for (int j = off[i]; j < off[i + 1]; ++j) for (int a = 0; a < 3; ++a) c[a] += m->pos[3 * adj[j] + a];
            if (k == 0) { memcpy(np + 3 * i, p, sizeof(double) * 3); continue; }
            double d[3] = {c[0] / k - p[0], c[1] / k - p[1], c[2] / k - p[2]};
            const double dn = d[0] * n[0] + d[1] * n[1] + d[2] * n[2];
            for (int a = 0; a < 3; ++a) np[3 * i + a] = p[a] + lambda * (d[a] - dn * n[a]);
        }
        memcpy(m->pos, np, sizeof(double) * 3 * nv);
        ok = iso_mesh_project(m, f, 3, ex);
    }
    free(np); free(off); free(adj);
    return ok;
}

// How far the surface lies outside the middle of an edge, from the normals at its ends (exact for a circle)
static double iso_mesh_edge_sag(const iso_mesh_t* m, uint32_t a, uint32_t b) {
    double s = 0.0;
    for (int k = 0; k < 3; ++k) s += (m->pos[3 * b + k] - m->pos[3 * a + k]) * (m->nrm[3 * b + k] - m->nrm[3 * a + k]);
    return 0.125 * s;
}

// Splits every edge the surface strays from by more than tol, once, and projects the new vertices (iterations Newton
// steps). Red-green: a triangle with 1, 2 or 3 split edges becomes 2, 3 or 4 triangles, so the result is conforming
// without propagation. Not where the normals are more than 120 degrees apart: those are of two sheets that face each
// other over a gap, not of one that bends, and split, such an edge folds. The triangles must be the quads'
// (iso_mesh_triangulate); they are laid along the diagonal the surface strays least from first. Returns the
// vertices added, or -1 if ex was cancelled.
static int iso_mesh_split(iso_mesh_t* m, const iso_field_t* f, double tol, int iterations, const md_executor_t* ex) {
    md_allocator_i* heap = md_get_heap_allocator();
    const int nt = iso_mesh_nt(m);
    for (int i = 0; i < nt / 2; ++i) {
        const uint32_t* q = m->quad + 4 * i;
        const int o = fabs(iso_mesh_edge_sag(m, q[1], q[3])) < fabs(iso_mesh_edge_sag(m, q[0], q[2]));
        const uint32_t t[6] = {q[o], q[o + 1], q[o + 2], q[o], q[o + 2], q[(o + 3) & 3]};
        memcpy(m->tri + 6 * i, t, sizeof(t));
    }

    iso_map_t mid;      // per split edge: its new vertex
    iso_map_init(&mid, (uint32_t)(nt * 2));
    const int nv = iso_mesh_nv(m);
    while (md_array_size(m->res) < (size_t)nv) md_array_push(m->res, 0.0, heap);     // a mesh from elsewhere has none, and the new ones go behind
    int splits = 0;
    for (int t = 0; t < nt; ++t) {
        for (int e = 0; e < 3; ++e) {
            uint32_t a = m->tri[3 * t + e], b = m->tri[3 * t + (e + 1) % 3];
            if (a > b) { uint32_t x = a; a = b; b = x; }
            const uint64_t key = ((uint64_t)a << 32) | b;
            const double sag = iso_mesh_edge_sag(m, a, b);
            uint32_t dummy;
            if (!(fabs(sag) > tol) || iso_map_get(&mid, key, &dummy)) continue;
            const double* na = m->nrm + 3 * a;
            const double* nb = m->nrm + 3 * b;
            if (na[0] * nb[0] + na[1] * nb[1] + na[2] * nb[2] < -0.5) continue;
            double p[3], n[3];
            for (int k = 0; k < 3; ++k) n[k] = na[k] + nb[k];
            const double l = sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);     // 1 at least
            for (int k = 0; k < 3; ++k) p[k] = 0.5 * (m->pos[3 * a + k] + m->pos[3 * b + k]) + sag * n[k] / l;     // the circle's middle
            iso_map_put(&mid, key, (uint32_t)iso_mesh_nv(m));
            md_array_push_array(m->pos, p, 3, heap);
            md_array_push_array(m->nrm, n, 3, heap);
            md_array_push(m->res, 0.0, heap);
            splits++;
        }
    }
    if (!splits) { iso_map_free(&mid); return 0; }
    if (!iso_mesh_project_from(m, f, nv, iterations, ex)) { iso_map_free(&mid); return -1; }

    uint32_t* tri = NULL;
    for (int t = 0; t < nt; ++t) {
        const uint32_t v[3] = {m->tri[3 * t], m->tri[3 * t + 1], m->tri[3 * t + 2]};
        uint32_t mv[3];
        bool has[3];
        int cnt = 0;
        for (int e = 0; e < 3; ++e) {
            uint32_t a = v[e], b = v[(e + 1) % 3];
            if (a > b) { uint32_t x = a; a = b; b = x; }
            has[e] = iso_map_get(&mid, ((uint64_t)a << 32) | b, &mv[e]);
            cnt += has[e];
        }
#define ISO_TRI(a, b, c) do { const uint32_t _t[3] = {(a), (b), (c)}; md_array_push_array(tri, _t, 3, heap); } while (0)
        if (cnt == 0) {
            ISO_TRI(v[0], v[1], v[2]);
        } else if (cnt == 3) {
            ISO_TRI(v[0], mv[0], mv[2]);
            ISO_TRI(v[1], mv[1], mv[0]);
            ISO_TRI(v[2], mv[2], mv[1]);
            ISO_TRI(mv[0], mv[1], mv[2]);
        } else if (cnt == 1) {
            const int e = has[0] ? 0 : has[1] ? 1 : 2;
            ISO_TRI(v[e], mv[e], v[(e + 2) % 3]);
            ISO_TRI(mv[e], v[(e + 1) % 3], v[(e + 2) % 3]);
        } else {
            // two split edges: the unsplit one is e; corner opposite to it is v[(e+2)%3]
            const int e = !has[0] ? 0 : !has[1] ? 1 : 2;
            const uint32_t A = v[e], B = v[(e + 1) % 3], C = v[(e + 2) % 3];
            const uint32_t mBC = mv[(e + 1) % 3], mCA = mv[(e + 2) % 3];
            ISO_TRI(C, mCA, mBC);
            // quad A, B, mBC, mCA: shorter diagonal
            if (iso_dist2(m->pos + 3 * A, m->pos + 3 * mBC) <= iso_dist2(m->pos + 3 * B, m->pos + 3 * mCA)) {
                ISO_TRI(A, B, mBC);
                ISO_TRI(A, mBC, mCA);
            } else {
                ISO_TRI(A, B, mCA);
                ISO_TRI(B, mBC, mCA);
            }
        }
#undef ISO_TRI
    }
    md_array_free(m->tri, heap);
    m->tri = tri;
    iso_map_free(&mid);
    return splits;
}


// ---------------------------------------------------------------------------------------------
// Corner values of one brick: the 5^3 lattice points of a 4^3 cell brick, x fastest
// ---------------------------------------------------------------------------------------------
//
// Both evaluators use separable exponentials, exp(-a |d|^2) = exp(-a dx^2) exp(-a dy^2) exp(-a dz^2):
// 15 per primitive and brick instead of 125, and skip what cannot reach the brick.

static inline double iso_box_dist2(const double c[3], const double lo[3], double edge) {
    double d2 = 0.0;
    for (int a = 0; a < 3; ++a) {
        const double t = c[a] < lo[a] ? lo[a] - c[a] : (c[a] > lo[a] + edge ? c[a] - lo[a] - edge : 0.0);
        d2 += t * t;
    }
    return d2;
}

static void iso_orbital_brick(const iso_field_t* f, const double o[3], double h, const bool* need, double* out) {
    memset(out, 0, sizeof(double) * 125);
    const int L1 = MD_GTO_MAX_ANGULAR_MOMENTUM + 1;
    double P[3][5][MD_GTO_MAX_ANGULAR_MOMENTUM + 1];
    double E[ISO_MAX_PRIM][3][5];
    double Eyz[ISO_MAX_PRIM][25];
    for (int si = 0; si < f->num_shells; ++si) {
        const iso_shell_t* s = &f->shells[si];
        if (iso_box_dist2(s->c, o, 4.0 * h) > s->r2_cut) continue;
        for (int a = 0; a < 3; ++a) {
            for (int k = 0; k < 5; ++k) {
                const double x = o[a] + k * h - s->c[a];
                P[a][k][0] = 1.0;
                for (int e = 1; e <= s->l; ++e) P[a][k][e] = P[a][k][e - 1] * x;
                for (int q = 0; q < s->nprim; ++q) E[q][a][k] = exp(-s->alpha[q] * x * x);
            }
        }
        for (int q = 0; q < s->nprim; ++q) for (int z = 0; z < 5; ++z) for (int y = 0; y < 5; ++y) Eyz[q][5 * z + y] = E[q][1][y] * E[q][2][z];
        for (int n = 0; n < s->ncart; ++n) {
            if (!s->live[n]) continue;
            const int i = s->ijk[n][0], j = s->ijk[n][1], k = s->ijk[n][2];
            const double* w = iso_weights(s, n);
            for (int yz = 0; yz < 25; ++yz) {
                const int y = yz % 5, z = yz / 5;
                const double myz = P[1][y][j] * P[2][z][k];
                for (int x = 0; x < 5; ++x) {
                    if (!need[x + 5 * yz]) continue;
                    double R = 0.0;
                    for (int q = 0; q < s->nprim; ++q) R += w[q] * E[q][0][x] * Eyz[q][yz];
                    out[x + 5 * yz] += P[0][x][i] * myz * R;
                }
            }
        }
    }
    (void)L1;
}

// A shell's AOs at some of the brick's points, pts [np]: out [ncart][stride]. 0 where a point is as far as r2_end, squared
static void iso_ao_shell_brick(double* out, int stride, const iso_ao_shell_t* s, const double o[3], double h, const int* pts, int np, double r2_end) {
    double P[3][5][MD_GTO_MAX_ANGULAR_MOMENTUM + 1];
    double E[ISO_MAX_PRIM][3][5];
    double R[125];
    double X2[3][5];
    for (int ax = 0; ax < 3; ++ax) {
        for (int k = 0; k < 5; ++k) {
            const double x = o[ax] + k * h - s->c[ax];
            X2[ax][k] = x * x;
            P[ax][k][0] = 1.0;
            for (int e = 1; e <= s->l; ++e) P[ax][k][e] = P[ax][k][e - 1] * x;
            for (int q = 0; q < s->nprim; ++q) E[q][ax][k] = exp(-s->alpha[q] * x * x);
        }
    }
    for (int t = 0; t < np; ++t) {
        const int p = pts[t], x = p % 5, y = (p / 5) % 5, z = p / 25;
        double r = 0.0;
        for (int q = 0; q < s->nprim; ++q) r += s->coef[q] * E[q][0][x] * E[q][1][y] * E[q][2][z];
        R[t] = X2[0][x] + X2[1][y] + X2[2][z] < r2_end ? r : 0.0;
    }
    for (int n = 0; n < s->ncart; ++n) {
        const int i = s->ijk[n][0], j = s->ijk[n][1], k = s->ijk[n][2];
        double* ph = out + (size_t)n * stride;
        for (int t = 0; t < np; ++t) {
            const int p = pts[t], x = p % 5, y = (p / 5) % 5, z = p / 25;
            ph[t] = s->nrm[n] * P[0][x][i] * P[1][y][j] * P[2][z][k] * R[t];
        }
    }
}

// A density given as its tiles at points near each other, at most ISO_TILES_POINTS of them: the AOs of the shells that reach
// them in the order of the tiles, and then the tiles that two of them are in. A shell ends at its radius at the tiles' cutoff,
// as in md_gto_dmat_evaluate. What comes out for a point does not depend on which others are with it.
typedef struct iso_tiles_t {
    int     np;             // the points, rounded up to what the sums are made of at once: the rest are 0
    int     num;            // the tiles that are reached, ascending
    int*    tile;           // [num]
    int*    slot;           // [nt] where a tile is in them, or -1
    int*    shell;          // [num_shell] the shells
    int     num_shell;
    double* phi;            // [num][16][np] the AOs' values, and [3][num][16][np] their gradients
    double* grad;
    double* dphi;           // [num][16][np] D phi, where there are gradients
} iso_tiles_t;

static void iso_tiles_free(iso_tiles_t* t) {
    free(t->tile);
    free(t->phi);
}

static bool iso_tiles_init(iso_tiles_t* t, const iso_density_t* d, const double lo[3], const double hi[3], int n, bool grad) {
    const md_gto_dmat_t* dm = d->dmat;
    *t = (iso_tiles_t){ .np = MD_ALIGN_TO(n, 8) };
    t->tile = (int*)malloc(sizeof(int) * (2 * (size_t)dm->nt + d->num_ao_shells));
    if (!t->tile) return false;
    t->slot  = t->tile + dm->nt;
    t->shell = t->slot + dm->nt;
    memset(t->slot, -1, sizeof(int) * dm->nt);
    for (int si = 0; si < d->num_ao_shells; ++si) {
        const iso_ao_shell_t* s = &d->ao_shells[si];
        double r2 = 0.0;
        for (int a = 0; a < 3; ++a) {
            const double x = fmax(fmax(lo[a] - s->c[a], s->c[a] - hi[a]), 0.0);
            r2 += x * x;
        }
        if (!(r2 < (double)dm->shell_r[si] * (double)dm->shell_r[si])) continue;
        t->shell[t->num_shell++] = si;
        const uint32_t t0 = dm->shell_tao[si];
        for (uint32_t I = t0 / ISO_TILE; I <= (t0 + (uint32_t)s->ncart - 1) / ISO_TILE; ++I) t->slot[I] = 0;
    }
    for (uint32_t I = 0; I < dm->nt; ++I) if (t->slot[I] == 0) { t->slot[I] = t->num; t->tile[t->num++] = (int)I; }
    const size_t block = (size_t)t->num * ISO_TILE * t->np;
    t->phi  = (double*)calloc(block * (grad ? 5 : 1) + 1, sizeof(double));
    t->grad = grad ? t->phi + block : NULL;
    t->dphi = grad ? t->phi + 4 * block : NULL;
    return t->phi != NULL;
}

// The values of the AO that is there in the order of the tiles
static inline double* iso_tiles_at(const iso_tiles_t* t, double* of, uint32_t tao) {
    return of + ((size_t)t->slot[tao / ISO_TILE] * ISO_TILE + tao % ISO_TILE) * t->np;
}

// y += sum_c D[c stride] x[c], x and y at the points
static inline void iso_tiles_mul(double* MD_RESTRICT y, const double* D, int stride, const double* MD_RESTRICT x, int np) {
    for (int c = 0; c < ISO_TILE; c += 4) {
        const double d0 = D[c * stride], d1 = D[(c + 1) * stride], d2 = D[(c + 2) * stride], d3 = D[(c + 3) * stride];
        const double *x0 = x + c * np, *x1 = x0 + np, *x2 = x1 + np, *x3 = x2 + np;
        for (int i = 0; i < np; ++i) y[i] += d0 * x0[i] + d1 * x1[i] + d2 * x2[i] + d3 * x3[i];
    }
}

static void iso_tiles_sum(const iso_tiles_t* t, const iso_density_t* d, double* val, double* grad) {
    const md_gto_dmat_t* dm = d->dmat;
    const int np = t->np;
    const size_t tile = (size_t)ISO_TILE * np, block = t->num * tile;
    for (int i = 0; i < np; ++i) val[i] = 0.0;
    for (int x = 0; x < t->num; ++x) {
        const uint32_t I = (uint32_t)t->tile[x];
        const double* fi = t->phi + x * tile;
        for (uint64_t e = dm->row_ptr[I]; e < dm->row_ptr[I + 1]; ++e) {
            const uint32_t J = dm->cols[e];
            if (t->slot[J] < 0) continue;
            const double* D  = dm->tiles + 256 * e;
            const double* fj = t->phi + t->slot[J] * tile;
            if (t->dphi) {
                double *vi = t->dphi + x * tile, *vj = t->dphi + t->slot[J] * tile;
                for (int a = 0; a < ISO_TILE; ++a) iso_tiles_mul(vi + a * np, D + a * ISO_TILE, 1, fj, np);
                if (J != I) for (int c = 0; c < ISO_TILE; ++c) iso_tiles_mul(vj + c * np, D + c, ISO_TILE, fi, np);
                continue;
            }
            const double twice = J == I ? 1.0 : 2.0;
            for (int a = 0; a < ISO_TILE; ++a) {
                double v[ISO_TILES_POINTS] = {0};
                iso_tiles_mul(v, D + a * ISO_TILE, 1, fj, np);
                const double* f = fi + a * np;
                for (int i = 0; i < np; ++i) val[i] += twice * f[i] * v[i];
            }
        }
    }
    if (!t->dphi) return;
    for (int i = 0; i < 3 * np; ++i) grad[i] = 0.0;
    for (size_t a = 0; a < block; a += np) {
        const double *v = t->dphi + a, *f = t->phi + a;
        for (int i = 0; i < np; ++i) val[i] += f[i] * v[i];
        for (int k = 0; k < 3; ++k) {
            const double* g = t->grad + k * block + a;
            for (int i = 0; i < np; ++i) grad[k * np + i] += 2.0 * g[i] * v[i];
        }
    }
}

// p and grad: 3 for each of the n points. NaN without memory
static void iso_tiles_eval(const iso_density_t* d, const double* p, int n, int order, double* val, double* grad) {
    MD_ASSERT(0 < n && n <= ISO_TILES_POINTS);
    double lo[3], hi[3];
    for (int k = 0; k < 3; ++k) {
        lo[k] = hi[k] = p[k];
        for (int i = 1; i < n; ++i) { lo[k] = fmin(lo[k], p[3 * i + k]); hi[k] = fmax(hi[k], p[3 * i + k]); }
    }
    iso_tiles_t t;
    const bool ok = iso_tiles_init(&t, d, lo, hi, n, order > 0);
    for (int s = 0; ok && s < t.num_shell; ++s) {
        const iso_ao_shell_t* a = &d->ao_shells[t.shell[s]];
        const uint32_t t0 = d->dmat->shell_tao[t.shell[s]];
        const double r2_end = (double)d->dmat->shell_r[t.shell[s]] * (double)d->dmat->shell_r[t.shell[s]];
        for (int i = 0; i < n; ++i) {
            const double x[3] = {p[3 * i] - a->c[0], p[3 * i + 1] - a->c[1], p[3 * i + 2] - a->c[2]};
            const double r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
            if (!(r2 < r2_end)) continue;
            double R = 0.0, R1 = 0.0;
            for (int q = 0; q < a->nprim; ++q) {
                const double v = a->coef[q] * exp(-a->alpha[q] * r2);
                R  += v;
                R1 -= 2.0 * a->alpha[q] * v;
            }
            double pw[3][MD_GTO_MAX_ANGULAR_MOMENTUM + 1];
            for (int k = 0; k < 3; ++k) iso_powers(pw[k], x[k], a->l);
            for (int c = 0; c < a->ncart; ++c) {
                const int8_t* e = a->ijk[c];
                const double M = pw[0][e[0]] * pw[1][e[1]] * pw[2][e[2]];
                iso_tiles_at(&t, t.phi, t0 + c)[i] = a->nrm[c] * M * R;
                for (int k = 0; order > 0 && k < 3; ++k) {
                    const int u = (k + 1) % 3, w = (k + 2) % 3;
                    const double dM = e[k] ? e[k] * pw[k][e[k] - 1] * pw[u][e[u]] * pw[w][e[w]] : 0.0;
                    iso_tiles_at(&t, t.grad + k * (size_t)t.num * ISO_TILE * t.np, t0 + c)[i] = a->nrm[c] * (dM * R + M * x[k] * R1);
                }
            }
        }
    }
    double v[ISO_TILES_POINTS], g[3 * ISO_TILES_POINTS];
    if (ok) iso_tiles_sum(&t, d, v, g);
    for (int i = 0; i < n; ++i) {
        val[i] = ok ? v[i] : NAN;
        for (int k = 0; order > 0 && k < 3; ++k) grad[3 * i + k] = ok ? g[k * t.np + i] : NAN;
    }
    iso_tiles_free(&t);
}

static void iso_tiles_brick(const iso_density_t* d, const double o[3], double h, const int* pts, int np, double* out) {
    const double hi[3] = {o[0] + 4.0 * h, o[1] + 4.0 * h, o[2] + 4.0 * h};
    for (int first = 0; first < np; first += ISO_TILES_POINTS) {
        const int n = MD_MIN(np - first, ISO_TILES_POINTS);
        iso_tiles_t t;
        const bool ok = iso_tiles_init(&t, d, o, hi, n, false);
        for (int s = 0; ok && s < t.num_shell; ++s) {
            const int si = t.shell[s];
            const iso_ao_shell_t* a = &d->ao_shells[si];
            double ph[ISO_MAX_CART * ISO_TILES_POINTS];
            iso_ao_shell_brick(ph, ISO_TILES_POINTS, a, o, h, pts + first, n, (double)d->dmat->shell_r[si] * (double)d->dmat->shell_r[si]);
            for (int c = 0; c < a->ncart; ++c) memcpy(iso_tiles_at(&t, t.phi, d->dmat->shell_tao[si] + c), ph + c * ISO_TILES_POINTS, sizeof(double) * n);
        }
        double v[ISO_TILES_POINTS];
        if (ok) iso_tiles_sum(&t, d, v, NULL);
        for (int i = 0; i < n; ++i) out[pts[first + i]] = ok ? v[i] : NAN;
        iso_tiles_free(&t);
    }
}

// AO values at the brick's points (only shells that reach it, only the points it is asked for),
// the functions as one small matrix product with C, then the terms.
static void iso_density_brick(const iso_density_t* d, const double o[3], double h, const bool* need, double* out) {
    const int nf = d->num_fn;
    int pts[125], np = 0;
    for (int p = 0; p < 125; ++p) { out[p] = 0.0; if (need[p]) pts[np++] = p; }
    if (!np) return;
    if (d->dmat) {
        iso_tiles_brick(d, o, h, pts, np, out);
        return;
    }
    double* phi = (double*)malloc(sizeof(double) * np * (d->num_ao + 1));   // [ao][np]
    int*    col = (int*)malloc(sizeof(int) * (d->num_ao + 1));
    double* a   = (double*)calloc((size_t)np * nf + 1, sizeof(double));      // [np][nf]
    int nc = 0;
    for (int si = 0; si < d->num_ao_shells; ++si) {
        const iso_ao_shell_t* s = &d->ao_shells[si];
        if (iso_box_dist2(s->c, o, 4.0 * h) > s->r2_cut) continue;
        iso_ao_shell_brick(phi + (size_t)nc * np, np, s, o, h, pts, np, INFINITY);
        for (int n = 0; n < s->ncart; ++n) col[nc++] = s->ao + n;
    }
    for (int c = 0; c < nc; ++c) {
        const double* cr = d->C + (size_t)col[c] * nf;
        const double* ph = phi + (size_t)c * np;
        for (int t = 0; t < np; ++t) {
            const double v = ph[t];
            double* ap = a + (size_t)t * nf;
            for (int fi = 0; fi < nf; ++fi) ap[fi] += v * cr[fi];
        }
    }
    for (int t = 0; t < np; ++t) {
        const double* ap = a + (size_t)t * nf;
        double v = 0.0;
        for (int k = 0; k < d->num_terms; ++k) v += d->terms[k].w * ap[d->terms[k].a] * (d->terms[k].b < 0 ? 1.0 : ap[d->terms[k].b]);
        out[pts[t]] = v;
    }
    free(a); free(col); free(phi);
}

// A composite's corners from its fields' (each by its own brick evaluation)
static void iso_composite_brick(const iso_composite_t* c, const double o[3], double h, const bool* need, double* out) {
    if (c->kind == ISO_COMP_ELF) {
        // point by point (the functions of both fields at each)
        for (int k = 0; k < 125; ++k) {
            out[k] = 0.0;
            if (!need[k]) continue;
            const double p[3] = { o[0] + (k % 5) * h, o[1] + ((k / 5) % 5) * h, o[2] + (k / 25) * h };
            iso_elf_eval(c, p, 0, &out[k], NULL);
        }
        return;
    }
    double v[4][125];
    for (int s = 0; s < c->num_spins; ++s) {
        iso_density_brick(c->rho[s]->dens, o, h, need, v[2 * s]);
        iso_density_brick(c->tau[s]->dens, o, h, need, v[2 * s + 1]);
    }
    for (int p = 0; p < 125; ++p) {
        if (!need[p]) { out[p] = 0.0; continue; }
        double rho[2], tau[2];
        for (int s = 0; s < c->num_spins; ++s) { rho[s] = v[2 * s][p]; tau[s] = v[2 * s + 1][p]; }
        out[p] = iso_lol(c, rho, tau, NULL, NULL);
    }
}

static void iso_field_brick(const iso_field_t* f, const double o[3], double h, const bool* need, double* out) {
    if (f->comp) iso_composite_brick(f->comp, o, h, need, out);
    else if (f->dens) iso_density_brick(f->dens, o, h, need, out);
    else         iso_orbital_brick(f, o, h, need, out);
}

// =============================================================================================
// Public API
// =============================================================================================

struct md_gto_iso_field_t {
    iso_field_t            f;
    struct md_allocator_i* alloc;
    size_t                 num_coeff;  // an orbital's AOs
    bool                   maxima_at_atoms;   // md_gto_iso_field_set_maxima_at_atoms
#if MD_ENABLE_GPU
    md_gto_gpu_dmat_t      gpu_dmat;          // md_gto_iso_field_set_gpu_dmat: the caller's, not owned
#endif
};

static float* iso_pack_atoms(const md_gto_basis_t* basis, const float* atom_xyz, size_t atom_xyz_stride, size_t* out_num_atoms) {
    const size_t num_atoms = md_gto_basis_num_atoms(basis);
    const size_t stride = atom_xyz_stride ? atom_xyz_stride : sizeof(float) * 3;
    float* xyz = (float*)malloc(sizeof(float) * 3 * (num_atoms + 1));
    for (size_t i = 0; i < num_atoms; ++i) {
        const float* p = (const float*)((const uint8_t*)atom_xyz + i * stride);
        xyz[3 * i + 0] = p[0];
        xyz[3 * i + 1] = p[1];
        xyz[3 * i + 2] = p[2];
    }
    *out_num_atoms = num_atoms;
    return xyz;
}

// An orbital without its groups: what it is made of, and what its surface's box takes
static bool iso_field_init_orbital(iso_field_t* f, const md_gto_basis_t* basis, const float* atom_xyz, size_t atom_xyz_stride, const double* ao_coeffs) {
    f->num_input_shells = (int)basis->num_shells;
    iso_orbital_t* o = f->of = (iso_orbital_t*)calloc(1, sizeof(iso_orbital_t));
    if (!o) return false;
    const uint32_t ns = basis->num_shells;
    const size_t bs = sizeof(md_gto_shell_t) * ns, bp = sizeof(float) * basis->num_primitives, bc = sizeof(double) * md_gto_basis_num_ao(basis);
    uint8_t* mem = (uint8_t*)malloc(bs + 2 * bp + 1);
    o->xyz    = iso_pack_atoms(basis, atom_xyz, atom_xyz_stride, &o->num_atoms);
    o->coeff  = (double*)malloc(bc + 1);
    o->radial = (int*)malloc(sizeof(int) * ((size_t)ns + 1));
    o->basis  = (md_gto_basis_t){ .num_shells = ns, .num_primitives = basis->num_primitives, .shells = (md_gto_shell_t*)mem };
    if (!mem || !o->xyz || !o->coeff || !o->radial) return false;
    o->basis.alpha = (float*)(mem + bs);
    o->basis.coeff = (float*)(mem + bs + bp);
    md_memcpy(o->basis.shells, basis->shells, bs);
    md_memcpy(o->basis.alpha, basis->alpha, bp);
    md_memcpy(o->basis.coeff, basis->coeff, bp);
    md_memcpy(o->coeff, ao_coeffs, bc);
    if (!iso_basis_radials(&o->ao_radial, o->radial, &o->basis)) return false;

    for (int k = 0; k < 3; ++k) { f->atom_min[k] = DBL_MAX; f->atom_max[k] = -DBL_MAX; }
    for (size_t a = 0; a < o->num_atoms; ++a) {
        for (int k = 0; k < 3; ++k) {
            f->atom_min[k] = MD_MIN(f->atom_min[k], o->xyz[3 * a + k]);
            f->atom_max[k] = MD_MAX(f->atom_max[k], o->xyz[3 * a + k]);
        }
    }

    // A group (atom, l) sums its shells' weights per exponent: apart, as here, that is the same where no two of them have
    // one in common, which none have if no two radial functions of an l do, and no atom has one twice
    const int num = (int)md_array_size(o->ao_radial);
    bool apart = true;
    for (int u = 0; u < num; ++u) for (int v = 0; v < u; ++v) {
        const iso_ao_radial_t *a = &o->ao_radial[u], *b = &o->ao_radial[v];
        for (int q = 0; q < a->nprim && a->l == b->l; ++q) for (int p = 0; p < b->nprim; ++p) apart &= a->alpha[q] != b->alpha[p];
    }
    o->size = (double*)calloc((size_t)num + 1, sizeof(double));
    uint32_t* atom = (uint32_t*)malloc(sizeof(uint32_t) * ((size_t)num + 1));      // the last one that had it
    if (!o->size || !atom) { free(atom); return false; }
    for (int u = 0; u < num; ++u) atom[u] = UINT32_MAX;
    const double* c = ao_coeffs;
    for (uint32_t s = 0; s < ns; ++s) {
        const md_gto_shell_t* sh = &o->basis.shells[s];
        const int u = o->radial[s], nc = (int)((sh->l + 1) * (sh->l + 2) / 2);
        const double* nrm = o->ao_radial[u].nrm;
        double sum = 0.0;
        for (int n = 0; n < nc; ++n) sum += fabs(c[n] * nrm[n]);
        o->size[u] += sum;
        apart &= atom[u] != sh->atom_idx;
        atom[u] = sh->atom_idx;
        c += nc;
    }
    free(atom);
    if (!apart) {       // from the groups then (iso_tail_init)
        free(o->size);
        o->size = NULL;
    }
    return true;
}

static md_gto_iso_field_t* iso_field_wrap(iso_field_t* f, bool ok, struct md_allocator_i* alloc, const char* who) {
    if (!ok) {
        MD_LOG_ERROR("%s: unsupported basis (angular momentum or contraction length)", who);
        iso_field_free(f);
        return NULL;
    }
    md_gto_iso_field_t* field = (md_gto_iso_field_t*)md_alloc(alloc, sizeof(md_gto_iso_field_t));
    memset(field, 0, sizeof(*field));
    field->f = *f;
    field->alloc = alloc;
    return field;
}

md_gto_iso_field_t* md_gto_iso_field_create(const md_gto_basis_t* basis, const float* atom_xyz, size_t atom_xyz_stride,
                                            const double* ao_coeffs, struct md_allocator_i* alloc) {
    if (!basis || !atom_xyz || !ao_coeffs || !alloc) {
        MD_LOG_ERROR("md_gto_iso_field_create: missing argument");
        return NULL;
    }
    iso_field_t f = {0};
    const bool ok = iso_field_init_orbital(&f, basis, atom_xyz, atom_xyz_stride, ao_coeffs);
    md_gto_iso_field_t* field = iso_field_wrap(&f, ok, alloc, "md_gto_iso_field_create");
    if (field) field->num_coeff = md_gto_basis_num_ao(basis);
    return field;
}

// rows: num_fn x num_ao functions; terms over them.
static md_gto_iso_field_t* iso_density_create(const md_gto_basis_t* basis, const float* atom_xyz, size_t atom_xyz_stride,
                                              const double* rows, int num_fn, const iso_term_t* terms, int num_terms,
                                              struct md_allocator_i* alloc, const char* who) {
    size_t num_atoms;
    float* xyz = iso_pack_atoms(basis, atom_xyz, atom_xyz_stride, &num_atoms);
    iso_field_t f;
    const bool ok = iso_field_init_density(&f, basis, xyz, num_atoms, rows, num_fn, terms, num_terms, "");
    free(xyz);
    return iso_field_wrap(&f, ok, alloc, who);
}

md_gto_iso_field_t* md_gto_iso_field_create_products(const md_gto_basis_t* basis, const float* atom_xyz, size_t atom_xyz_stride,
                                                     const double* left, const double* right, const double* weight, size_t count,
                                                     struct md_allocator_i* alloc) {
    if (!basis || !atom_xyz || !left || !weight || !alloc || count == 0) {
        MD_LOG_ERROR("md_gto_iso_field_create_products: missing argument");
        return NULL;
    }
    const size_t nao = md_gto_basis_num_ao(basis);
    const int nf = (int)(right ? 2 * count : count);
    double* rows = (double*)malloc(sizeof(double) * nao * nf);
    iso_term_t* terms = (iso_term_t*)malloc(sizeof(iso_term_t) * count);
    int n = 0, nt = 0;
    for (size_t k = 0; k < count; ++k) {
        if (weight[k] == 0.0) continue;
        memcpy(rows + (size_t)n * nao, left + k * nao, sizeof(double) * nao);
        const int a = n++;
        int b = a;
        if (right) {
            memcpy(rows + (size_t)n * nao, right + k * nao, sizeof(double) * nao);
            b = n++;
        }
        terms[nt++] = (iso_term_t){weight[k], a, b};
    }
    md_gto_iso_field_t* field = NULL;
    if (nt == 0) {
        MD_LOG_ERROR("md_gto_iso_field_create_products: every weight is zero");
    } else {
        field = iso_density_create(basis, atom_xyz, atom_xyz_stride, rows, n, terms, nt, alloc, "md_gto_iso_field_create_products");
    }
    free(terms);
    free(rows);
    return field;
}

md_gto_iso_field_t* md_gto_iso_field_create_dmat(const md_gto_basis_t* basis, const float* atom_xyz, size_t atom_xyz_stride,
                                                 const md_gto_dmat_t* tiles, bool psd, struct md_allocator_i* alloc) {
    static const char* who = "md_gto_iso_field_create_dmat";
    if (!basis || !atom_xyz || !tiles || !alloc) {
        MD_LOG_ERROR("%s: missing argument", who);
        return NULL;
    }
    if (!tiles->tiles || tiles->num_ao != md_gto_basis_num_ao(basis) || tiles->num_shells != basis->num_shells) {
        MD_LOG_ERROR("%s: the tiles are not built, or not of this basis (%u AOs, %u shells; the basis %zu, %u)", who, tiles->num_ao,
                     tiles->num_shells, md_gto_basis_num_ao(basis), basis->num_shells);
        return NULL;
    }
    if (!md_gto_dmat_pattern_valid(tiles, atom_xyz, atom_xyz_stride)) {
        MD_LOG_ERROR("%s: the tiles' pattern does not hold at these atom positions", who);
        return NULL;
    }
    const iso_term_t none = {0};
    md_gto_iso_field_t* field = iso_density_create(basis, atom_xyz, atom_xyz_stride, NULL, 0, &none, 0, alloc, who);
    if (!field) return NULL;
    iso_density_t* d = field->f.dens;
    d->dmat = tiles;
    d->psd = psd;
    size_t num_atoms = 0;
    d->dxyz = iso_pack_atoms(basis, atom_xyz, atom_xyz_stride, &num_atoms);
    d->dbasis.num_shells = basis->num_shells;
    d->dbasis.num_primitives = basis->num_primitives;
    d->dbasis.shells = (md_gto_shell_t*)malloc(sizeof(md_gto_shell_t) * (basis->num_shells + 1));
    d->dbasis.alpha = (float*)malloc(sizeof(float) * (basis->num_primitives + 1));
    d->dbasis.coeff = (float*)malloc(sizeof(float) * (basis->num_primitives + 1));
    bool ok = d->dxyz && d->dbasis.shells && d->dbasis.alpha && d->dbasis.coeff;
    if (ok) {
        memcpy(d->dbasis.shells, basis->shells, sizeof(md_gto_shell_t) * basis->num_shells);
        memcpy(d->dbasis.alpha, basis->alpha, sizeof(float) * basis->num_primitives);
        memcpy(d->dbasis.coeff, basis->coeff, sizeof(float) * basis->num_primitives);
    }
    if (!ok || !iso_dmat_tail_init(d)) {
        MD_LOG_ERROR("%s: out of memory", who);
        md_gto_iso_field_destroy(field);
        return NULL;
    }
    return field;
}

md_gto_iso_field_t* md_gto_iso_field_create_lol(const md_gto_iso_field_t* rho_a, const md_gto_iso_field_t* tau_a,
                                                const md_gto_iso_field_t* rho_b, const md_gto_iso_field_t* tau_b,
                                                double rho_min, struct md_allocator_i* alloc) {
    // densities given as their tiles (md_gto_iso_field_create_dmat) bring their own tau and grad rho: no tau
    const bool tiles = rho_a && rho_a->f.dens && rho_a->f.dens->dmat;
    if (!rho_a || (!tiles && (!tau_a || (!rho_b) != (!tau_b))) || !alloc) {
        MD_LOG_ERROR("md_gto_iso_field_create_lol: missing argument");
        return NULL;
    }
    if (tiles) {
        const iso_density_t* da = rho_a->f.dens;
        const iso_density_t* db = rho_b ? rho_b->f.dens : NULL;
        if (tau_a || tau_b || (rho_b && (!db || !db->dmat || db->num_ao != da->num_ao || db->num_ao_shells != da->num_ao_shells))) {
            MD_LOG_ERROR("md_gto_iso_field_create_lol: densities given as their tiles take no kinetic energy densities (theirs are the tiles'), and "
                         "both spins must be of tiles over the same basis");
            return NULL;
        }
    }
    if (!(rho_min > 0.0)) {
        MD_LOG_ERROR("md_gto_iso_field_create_lol: rho_min must be positive: the surface lies where the density reaches it");
        return NULL;
    }
    const md_gto_iso_field_t* in[4] = { rho_a, tau_a, rho_b, tau_b };
    for (int k = 0; k < 4 && !tiles; ++k) {
        if (in[k] && (!in[k]->f.dens || in[k]->f.comp || in[k]->f.dens->num_ao_shells == 0 || in[k]->f.dens->dmat)) {
            MD_LOG_ERROR("md_gto_iso_field_create_lol: the densities and kinetic energy densities must be density fields of products (md_gto_iso_field_create_products)");
            return NULL;
        }
    }
    iso_composite_t* c = (iso_composite_t*)calloc(1, sizeof(iso_composite_t));
    if (!c) return NULL;
    c->kind = ISO_COMP_LOL;
    c->num_spins = rho_b ? 2 : 1;
    c->rho[0] = &rho_a->f;
    c->tau[0] = tau_a ? &tau_a->f : NULL;
    c->rho[1] = rho_b ? &rho_b->f : NULL;
    c->tau[1] = tau_b ? &tau_b->f : NULL;
    c->rho_min = rho_min;
    c->owned[0] = (md_gto_iso_field_t*)rho_a;
    c->owned[1] = (md_gto_iso_field_t*)tau_a;
    c->owned[2] = (md_gto_iso_field_t*)rho_b;
    c->owned[3] = (md_gto_iso_field_t*)tau_b;
    md_gto_iso_field_t* field = (md_gto_iso_field_t*)md_alloc(alloc, sizeof(md_gto_iso_field_t));
    memset(field, 0, sizeof(*field));
    field->alloc = alloc;
    field->f.comp = c;
    snprintf(field->f.name, sizeof(field->f.name), "lol");
    for (int a = 0; a < 3; ++a) {
        field->f.atom_min[a] = fmin(rho_a->f.atom_min[a], rho_b ? rho_b->f.atom_min[a] : DBL_MAX);
        field->f.atom_max[a] = fmax(rho_a->f.atom_max[a], rho_b ? rho_b->f.atom_max[a] : -DBL_MAX);
    }
    return field;
}

md_gto_iso_field_t* md_gto_iso_field_create_elf(const md_gto_iso_field_t* rho_a, const md_gto_iso_field_t* tau_a,
                                                const md_gto_iso_field_t* rho_b, const md_gto_iso_field_t* tau_b,
                                                double rho_min, double d_min, struct md_allocator_i* alloc) {
    // tau's functions must be the density's derivatives, three per function in order, at half its weights
    const md_gto_iso_field_t* r[2] = { rho_a, rho_b };
    const md_gto_iso_field_t* t[2] = { tau_a, tau_b };
    for (int s = 0; s < 2; ++s) {
        if (!r[s] || !t[s] || !r[s]->f.dens || !t[s]->f.dens) continue;
        const iso_density_t* dr = r[s]->f.dens;
        const iso_density_t* dt = t[s]->f.dens;
        bool ok = dt->num_fn == 3 * dr->num_fn && dr->num_terms == dr->num_fn && dt->num_terms == dt->num_fn;
        for (int k = 0; ok && k < dr->num_fn; ++k) {
            ok = dr->terms[k].a == k && dr->terms[k].b == k;
            for (int x = 0; ok && x < 3; ++x) {
                const iso_term_t* tm = &dt->terms[3 * k + x];
                ok = tm->a == 3 * k + x && tm->b == 3 * k + x && tm->w == 0.5 * dr->terms[k].w;
            }
        }
        if (!ok) {
            MD_LOG_ERROR("md_gto_iso_field_create_elf: the kinetic energy density's functions must be the density's derivatives (md_qm_density_orbitals and md_qm_kinetic_orbitals of the same density)");
            return NULL;
        }
    }
    md_gto_iso_field_t* field = md_gto_iso_field_create_lol(rho_a, tau_a, rho_b, tau_b, rho_min, alloc);
    if (!field) return NULL;
    field->f.comp->kind = ISO_COMP_ELF;
    field->f.comp->d_min = d_min;
    snprintf(field->f.name, sizeof(field->f.name), "elf");
    return field;
}

void md_gto_iso_field_destroy(md_gto_iso_field_t* field) {
    if (!field) return;
    if (field->f.comp) {
        for (int k = 0; k < 4; ++k) md_gto_iso_field_destroy(field->f.comp->owned[k]);
    }
    iso_field_free(&field->f);
    md_free(field->alloc, field, sizeof(*field));
}

md_gto_iso_field_t* md_gto_iso_field_composite_density(md_gto_iso_field_t* field, int spin) {
    if (!field || !field->f.comp || spin < 0 || spin >= field->f.comp->num_spins) return NULL;
    return field->f.comp->owned[2 * spin];
}

void md_gto_iso_field_set_maxima_at_atoms(md_gto_iso_field_t* field, bool maxima_at_atoms) {
    if (field) field->maxima_at_atoms = maxima_at_atoms;
}

#if MD_ENABLE_GPU
void md_gto_iso_field_set_gpu_dmat(md_gto_iso_field_t* field, md_gto_gpu_dmat_t dmat) {
    if (field) field->gpu_dmat = dmat;
}
#endif

static size_t iso_field_groups_bytes(const iso_field_t* f) {
    size_t bytes = md_array_size(f->shells) * sizeof(iso_shell_t) + md_array_size(f->crit) * sizeof(iso_crit_t);
    for (int si = 0; si < f->num_shells; ++si) {
        const iso_shell_t* s = &f->shells[si];
        bytes += sizeof(double) * s->max_prim * (1 + s->ncart) + (f->crit_at ? 2 * sizeof(*f->crit_at) * s->ncart : 0);
    }
    return bytes;
}

void md_gto_iso_field_info(md_gto_iso_field_info_t* out, const md_gto_iso_field_t* field) {
    if (!out) return;
    memset(out, 0, sizeof(*out));
    if (!field) return;
    const iso_field_t* f = &field->f;
    out->num_groups = (uint32_t)f->num_shells;
    out->memory_bytes = sizeof(*field) + iso_field_groups_bytes(f);
    if (f->of) {
        iso_field_t own;
        const iso_field_t* g = iso_field_with_groups(&own, f);
        out->num_groups = g ? (uint32_t)g->num_shells : 0;
        iso_field_free(&own);
        const iso_orbital_t* o = f->of;
        out->memory_bytes += sizeof(*o) + (sizeof(md_gto_shell_t) + sizeof(int)) * o->basis.num_shells + 2 * sizeof(float) * o->basis.num_primitives
                           + sizeof(float) * 3 * o->num_atoms + sizeof(double) * field->num_coeff + sizeof(iso_ao_radial_t) * md_array_size(o->ao_radial);
    }
    if (f->comp) {
        out->kind = MD_GTO_ISO_FIELD_COMPOSITE;
        out->num_functions = (uint32_t)(2 * f->comp->num_spins);
    } else if (f->dens) {
        const iso_density_t* d = f->dens;
        out->num_groups = (uint32_t)d->num_ao_shells;
        out->memory_bytes += iso_field_groups_bytes(&d->radial);
        out->kind = MD_GTO_ISO_FIELD_DENSITY;
        out->num_functions = (uint32_t)d->num_fn;
        out->num_terms = (uint32_t)d->num_terms;
        out->memory_bytes += sizeof(*d) + sizeof(iso_term_t) * d->num_terms + 2 * sizeof(double) * (size_t)d->num_ao * d->num_fn
                           + sizeof(iso_ao_shell_t) * d->num_ao_shells + md_array_size(d->ao_radial) * sizeof(iso_ao_radial_t);
        if (d->dmat) {      // what it keeps besides the caller's tiles
            out->memory_bytes += sizeof(md_gto_shell_t) * d->dbasis.num_shells + 2 * sizeof(float) * d->dbasis.num_primitives +
                                 sizeof(float) * 3 * md_gto_basis_num_atoms(&d->dbasis) +
                                 sizeof(double) * (size_t)d->radial.num_shells * d->radial.num_shells;
        }
    } else {
        out->kind = MD_GTO_ISO_FIELD_ORBITAL;
        out->num_functions = 1;
    }
}

void md_gto_iso_field_evaluate(const md_gto_iso_field_t* field, const float* xyz, size_t count, size_t stride, double* out_psi, double* out_grad) {
    if (!field || !xyz) return;
    const iso_density_t* d = field->f.dens;
    if (d && d->dmat) {
        // from the tiles, with the AOs above their cutoff; NaN where that fails (it logs why)
        if (count && !md_gto_dmat_evaluate(out_psi, out_grad, NULL, d->dmat, &d->dbasis, d->dxyz, 0, xyz, count, stride, NULL)) {
            for (size_t i = 0; i < count; ++i) {
                if (out_psi) out_psi[i] = NAN;
                if (out_grad) out_grad[3 * i] = out_grad[3 * i + 1] = out_grad[3 * i + 2] = NAN;
            }
        }
        return;
    }
    const size_t st = stride ? stride : sizeof(float) * 3;
    iso_field_t own;
    const iso_field_t* f = iso_field_with_groups(&own, &field->f);
    for (size_t i = 0; i < count && !f; ++i) {
        if (out_psi) out_psi[i] = NAN;
        if (out_grad) out_grad[3 * i] = out_grad[3 * i + 1] = out_grad[3 * i + 2] = NAN;
    }
    for (size_t i = 0; i < count && f; ++i) {
        const float* q = (const float*)((const uint8_t*)xyz + i * st);
        const double p[3] = {q[0], q[1], q[2]};
        double v, g[3];
        iso_eval(f, NULL, 0, p, out_grad ? 1 : 0, &v, g, NULL);
        if (out_psi) out_psi[i] = v;
        if (out_grad) { out_grad[3 * i] = g[0]; out_grad[3 * i + 1] = g[1]; out_grad[3 * i + 2] = g[2]; }
    }
    iso_field_free(&own);
}

struct md_gto_iso_cache_t {
    const iso_field_t*     f;              // the field's, or own
    iso_field_t            own;            // iso_field_with_groups
    struct md_allocator_i* alloc;
    double                 h, iso_min, iso_max;
    double                 origin[3];
    int                    brick_levels;   // octree levels from the root to the bricks
    iso_brick_store_t      store;
    double                 seconds_octree, seconds_corners;
};

static void iso_cache_evaluate_run(void* arg, uint32_t beg, uint32_t end, uint32_t thread_idx) {
    (void)thread_idx;
    md_gto_iso_cache_evaluate((md_gto_iso_cache_t*)arg, beg, end - beg);
}

md_gto_iso_cache_t* md_gto_iso_cache_create(const md_gto_iso_field_t* field, const md_gto_iso_cache_desc_t* desc, struct md_allocator_i* alloc) {
    if (!field || !desc || !alloc) {
        MD_LOG_ERROR("md_gto_iso_cache_create: missing argument");
        return NULL;
    }
    const double h = iso_lattice_float(desc->cell_size);
    const double iso_min = desc->iso_min;
    const double iso_max = desc->iso_max > iso_min ? desc->iso_max : iso_min;
    if (!(h > 0.0) || !(iso_min > 0.0)) {
        MD_LOG_ERROR("md_gto_iso_cache_create: cell_size and iso_min must be positive");
        return NULL;
    }
    if (field->f.comp && !field->f.comp->tau[0]) {
        MD_LOG_ERROR("md_gto_iso_cache_create: LOL or ELF of densities given as their tiles is extracted on the GPU only (md_gto_iso_gpu_set_create)");
        return NULL;
    }

    iso_field_t own;
    if (!iso_field_with_groups(&own, &field->f)) return NULL;
    iso_octree_t o;
    if (!iso_octree_build_range(&o, &field->f, iso_min, iso_max, 4.0 * h, ISO_BOUND_SHELL, 0, 0.0, desc->executor)) {
        iso_octree_free(&o);
        iso_field_free(&own);
        return NULL;    // cancelled
    }
    if (o.L + 2 > 20) {   // lattice coordinates are packed in 21 bits
        iso_octree_free(&o);
        iso_field_free(&own);
        MD_LOG_ERROR("md_gto_iso_cache_create: lattice too large for cell size %g", h);
        return NULL;
    }

    md_gto_iso_cache_t* c = (md_gto_iso_cache_t*)md_alloc(alloc, sizeof(md_gto_iso_cache_t));
    memset(c, 0, sizeof(*c));
    c->own = own;
    c->f = own.num_shells ? &c->own : &field->f;
    c->alloc = alloc;
    c->h = h;
    c->iso_min = iso_min;
    c->iso_max = iso_max;
    c->brick_levels = o.L;
    c->seconds_octree = o.seconds;
    memcpy(c->origin, o.origin, sizeof(c->origin));

    const uint32_t nb = (uint32_t)md_array_size(o.leaves);
    iso_brick_store_t* s = &c->store;
    s->num_bricks = nb;
    s->coord  = (int32_t*)md_alloc(alloc, sizeof(int32_t) * 4 * (nb + 1));
    s->corner = (float*)md_alloc(alloc, sizeof(float) * 125 * (nb + 1));
    iso_map_init(&s->map, nb + 1);
    for (uint32_t b = 0; b < nb; ++b) {
        const iso_leaf_t* l = &o.leaves[b];
        s->coord[4 * b + 0] = l->x;
        s->coord[4 * b + 1] = l->y;
        s->coord[4 * b + 2] = l->z;
        s->coord[4 * b + 3] = l->sheets;
        iso_map_put(&s->map, iso_key3(l->x, l->y, l->z), b);
    }
    iso_octree_free(&o);
    if (!desc->defer_corners) {
        md_tick_t t_corners = md_tick_now();
        const bool ok = md_parallel_for(desc->executor, nb, 16, iso_cache_evaluate_run, c);
        c->seconds_corners = iso_seconds_since(t_corners);
        if (!ok) {
            md_gto_iso_cache_destroy(c);
            return NULL;    // cancelled
        }
    }
    return c;
}

void md_gto_iso_cache_evaluate(md_gto_iso_cache_t* c, uint32_t first_brick, uint32_t num_bricks) {
    if (!c) return;
    const iso_brick_store_t* s = &c->store;
    const uint32_t end = first_brick + num_bricks < s->num_bricks ? first_brick + num_bricks : s->num_bricks;
    double v[125];
    bool need[125];
    for (uint32_t b = first_brick; b < end; ++b) {
        const int32_t* bc = s->coord + 4 * b;
        // only the corners lookups read from this brick: its own 4^3, and the shared ones on its far
        // faces whose owners are absent (the near-face corners of a present neighbour are its own)
        for (int k = 0; k < 125; ++k) {
            const int lx = k % 5, ly = (k / 5) % 5, lz = k / 25;
            if (lx < 4 && ly < 4 && lz < 4) { need[k] = true; continue; }
            uint32_t ob;
            int ol;
            need[k] = iso_brick_store_owner(s, bc[0] * 4 + lx, bc[1] * 4 + ly, bc[2] * 4 + lz, &ob, &ol) && ob == b && ol == k;
        }
        const double o[3] = {c->origin[0] + bc[0] * 4.0 * c->h, c->origin[1] + bc[1] * 4.0 * c->h, c->origin[2] + bc[2] * 4.0 * c->h};
        iso_field_brick(c->f, o, c->h, need, v);
        float* dst = s->corner + 125 * (size_t)b;
        for (int k = 0; k < 125; ++k) dst[k] = need[k] ? (float)v[k] : NAN;
    }
}

void md_gto_iso_cache_destroy(md_gto_iso_cache_t* c) {
    if (!c) return;
    md_free(c->alloc, c->store.coord, sizeof(int32_t) * 4 * (c->store.num_bricks + 1));
    md_free(c->alloc, c->store.corner, sizeof(float) * 125 * (c->store.num_bricks + 1));
    iso_map_free(&c->store.map);
    iso_field_free(&c->own);
    md_free(c->alloc, c, sizeof(*c));
}

bool md_gto_iso_cache_covers(const md_gto_iso_cache_t* c, double iso) {
    return c && iso >= c->iso_min && iso <= c->iso_max;
}

void md_gto_iso_cache_info(md_gto_iso_cache_info_t* out, const md_gto_iso_cache_t* c) {
    if (!out) return;
    memset(out, 0, sizeof(*out));
    if (!c) return;
    out->cell_size = c->h;
    out->iso_min = c->iso_min;
    out->iso_max = c->iso_max;
    memcpy(out->origin, c->origin, sizeof(out->origin));
    out->num_bricks = c->store.num_bricks;
    out->cells_per_axis = 4u << c->brick_levels;
    out->memory_bytes = sizeof(*c) + (size_t)c->store.num_bricks * (sizeof(int32_t) * 4 + sizeof(float) * 125)
                      + (size_t)c->store.map.cap * (sizeof(uint64_t) + sizeof(uint32_t));
    out->seconds_octree = c->seconds_octree;
    out->seconds_corners = c->seconds_corners;
}

bool md_gto_iso_mesh_extract(md_gto_iso_mesh_t* out, const md_gto_iso_cache_t* c, const md_gto_iso_mesh_desc_t* desc, struct md_allocator_i* alloc) {
    if (!out || !c || !desc || !alloc) {
        MD_LOG_ERROR("md_gto_iso_mesh_extract: missing argument");
        return false;
    }
    memset(out, 0, sizeof(*out));
    out->alloc = alloc;
    const double iso = desc->iso;
    if (!md_gto_iso_cache_covers(c, iso)) {
        MD_LOG_ERROR("md_gto_iso_mesh_extract: iso %g outside the cache's [%g, %g]", iso, c->iso_min, c->iso_max);
        return false;
    }
    const uint32_t sheets = desc->sheets ? desc->sheets : MD_GTO_ISO_SHEET_BOTH;

    // the cells of the bricks; their sheet masks say which sheets a cell may hold
    const uint32_t nb = c->store.num_bricks;
    iso_leaf_t* cells = (iso_leaf_t*)malloc(sizeof(iso_leaf_t) * 64 * (size_t)(nb + 1));
    int nc = 0;
    for (uint32_t b = 0; b < nb; ++b) {
        const int32_t* bc = c->store.coord + 4 * b;
        for (int k = 0; k < 64; ++k) {
            cells[nc++] = (iso_leaf_t){bc[0] * 4 + (k & 3), bc[1] * 4 + ((k >> 2) & 3), bc[2] * 4 + (k >> 4), (uint8_t)bc[3]};
        }
    }

    iso_lattice_t lat = {.f = c->f, .h = c->h, .store = &c->store};
    memcpy(lat.origin, c->origin, sizeof(lat.origin));

    const md_executor_t* ex = desc->executor;
    iso_mesh_t m[2];
    memset(m, 0, sizeof(m));
    bool ok = true;
    for (int s = 0; s < 2 && ok; ++s) {
        if (!(sheets & (1u << s))) continue;
        ok = iso_surface_nets(&m[s], &lat, cells, nc, s == 0 ? 1 : -1, iso, ex);
        if (!ok || iso_mesh_nv(&m[s]) == 0) continue;
        ok = iso_mesh_project(&m[s], c->f, (int)desc->project_iterations, ex);   // 0: normals only
        iso_mesh_triangulate(&m[s]);
        if (ok && desc->relax_iterations) ok = iso_mesh_relax(&m[s], c->f, (int)desc->relax_iterations, 0.5, ex);
        if (ok && desc->split_tol > 0.0)  ok = iso_mesh_split(&m[s], c->f, desc->split_tol, (int)desc->project_iterations, ex) >= 0;
    }
    free(cells);
    if (!ok) {      // cancelled
        for (int s = 0; s < 2; ++s) iso_mesh_free(&m[s]);
        return false;
    }

    uint32_t nv = 0, ni = 0;
    for (int s = 0; s < 2; ++s) {
        out->sheet_vertex_offset[s] = nv;
        out->sheet_vertex_count[s]  = (uint32_t)iso_mesh_nv(&m[s]);
        out->sheet_index_offset[s]  = ni;
        out->sheet_index_count[s]   = (uint32_t)md_array_size(m[s].tri);
        nv += out->sheet_vertex_count[s];
        ni += out->sheet_index_count[s];
    }
    out->vertex_count = nv;
    out->index_count  = ni;
    out->position = (float*)md_alloc(alloc, sizeof(float) * 3 * (nv + 1));
    out->normal   = (float*)md_alloc(alloc, sizeof(float) * 3 * (nv + 1));
    out->index    = (uint32_t*)md_alloc(alloc, sizeof(uint32_t) * (ni + 1));
    for (int s = 0; s < 2; ++s) {
        const uint32_t vo = out->sheet_vertex_offset[s], io = out->sheet_index_offset[s];
        for (uint32_t i = 0; i < out->sheet_vertex_count[s]; ++i) {
            for (int a = 0; a < 3; ++a) {
                out->position[3 * (vo + i) + a] = (float)m[s].pos[3 * i + a];
                out->normal[3 * (vo + i) + a]   = m[s].nrm ? (float)m[s].nrm[3 * i + a] : 0.0f;
            }
        }
        for (uint32_t i = 0; i < out->sheet_index_count[s]; ++i) out->index[io + i] = vo + m[s].tri[i];
        iso_mesh_free(&m[s]);
    }
    return true;
}

void md_gto_iso_mesh_free(md_gto_iso_mesh_t* mesh) {
    if (!mesh || !mesh->alloc) return;
    md_free(mesh->alloc, mesh->position, sizeof(float) * 3 * (mesh->vertex_count + 1));
    md_free(mesh->alloc, mesh->normal, sizeof(float) * 3 * (mesh->vertex_count + 1));
    md_free(mesh->alloc, mesh->index, sizeof(uint32_t) * (mesh->index_count + 1));
    memset(mesh, 0, sizeof(*mesh));
}

// Room for this many more at the end of out, whose counts are not changed yet
static bool iso_surfaces_reserve(md_gto_iso_surfaces_t* out, uint64_t vertices, uint64_t indices, uint32_t count, struct md_allocator_i* alloc) {
    const uint64_t nv = out->vertex_count + vertices, ni = out->index_count + indices;
    if (nv > UINT32_MAX || ni > UINT32_MAX) {
        MD_LOG_ERROR("md_gto_iso_surfaces: more vertices or triangles than one mesh can have");
        return false;
    }
    if (!out->alloc) out->alloc = alloc;
    alloc = out->alloc;
    out->position = (float*)md_realloc(alloc, out->position, sizeof(float) * 3 * (size_t)out->vertex_count, sizeof(float) * 3 * (size_t)nv);
    out->normal   = (float*)md_realloc(alloc, out->normal,   sizeof(float) * 3 * (size_t)out->vertex_count, sizeof(float) * 3 * (size_t)nv);
    out->index    = (uint32_t*)md_realloc(alloc, out->index, sizeof(uint32_t) * (size_t)out->index_count, sizeof(uint32_t) * (size_t)ni);
    out->range    = (md_gto_iso_range_t (*)[2])md_realloc(alloc, out->range, sizeof(*out->range) * (size_t)out->count, sizeof(*out->range) * ((size_t)out->count + count));
    return true;
}

// The surfaces' meshes on the CPU: one for each, or false and none
static bool iso_surfaces_meshes(md_gto_iso_mesh_t* mesh, const md_gto_iso_surface_t* surfaces, uint32_t count, const md_gto_iso_surfaces_desc_t* desc, struct md_allocator_i* alloc) {
    bool ok = true;
    for (uint32_t i = 0; i < count && ok; ++i) {
        if (mesh[i].alloc) continue;    // with an earlier one of its field
        md_gto_iso_cache_t* own = NULL;
        if (!surfaces[i].cache) {
            md_gto_iso_cache_desc_t cd = {.cell_size = desc->cell_size, .iso_min = surfaces[i].iso, .iso_max = surfaces[i].iso, .executor = desc->executor};
            for (uint32_t j = i + 1; j < count; ++j) {
                if (surfaces[j].cache || surfaces[j].field != surfaces[i].field) continue;
                cd.iso_min = MD_MIN(cd.iso_min, surfaces[j].iso);
                cd.iso_max = MD_MAX(cd.iso_max, surfaces[j].iso);
            }
            own = md_gto_iso_cache_create(surfaces[i].field, &cd, alloc);
            ok = own != NULL;
        }
        for (uint32_t j = i; j < count && ok; ++j) {
            if (j > i && (!own || surfaces[j].cache || surfaces[j].field != surfaces[i].field)) continue;
            const md_gto_iso_cache_t* cache = own ? own : surfaces[i].cache;
            ok = md_gto_iso_mesh_extract(&mesh[j], cache, &(md_gto_iso_mesh_desc_t){
                .iso = surfaces[j].iso, .sheets = surfaces[j].sheets, .executor = desc->executor,
                .project_iterations = MD_GTO_ISO_DISPLAY_PROJECT, .relax_iterations = MD_GTO_ISO_DISPLAY_RELAX, .split_tol = MD_GTO_ISO_DISPLAY_SPLIT_CELLS * cache->h,
            }, alloc);
        }
        md_gto_iso_cache_destroy(own);
    }
    if (!ok) for (uint32_t i = 0; i < count; ++i) md_gto_iso_mesh_free(&mesh[i]);
    return ok;
}

#if MD_ENABLE_GPU
static bool iso_surfaces_extract_gpu(md_gto_iso_surfaces_t* out, const md_gto_iso_surface_t* surfaces, uint32_t count, const md_gto_iso_surfaces_desc_t* desc, struct md_allocator_i* alloc);
#endif

bool md_gto_iso_surfaces_extract(md_gto_iso_surfaces_t* out, const md_gto_iso_surface_t* surfaces, uint32_t count, const md_gto_iso_surfaces_desc_t* desc, struct md_allocator_i* alloc) {
    if (!out || !desc || !alloc || (count && !surfaces)) {
        MD_LOG_ERROR("md_gto_iso_surfaces_extract: missing argument");
        return false;
    }
    for (uint32_t i = 0; i < count; ++i) {
        if (surfaces[i].field && surfaces[i].iso > 0.0) continue;
        MD_LOG_ERROR("md_gto_iso_surfaces_extract: surface %u has no field, or an isovalue that is not positive", i);
        return false;
    }
    if (count == 0) return true;
#if MD_ENABLE_GPU
    if (desc->stream) return iso_surfaces_extract_gpu(out, surfaces, count, desc, alloc);
#endif

    md_gto_iso_mesh_t* mesh = (md_gto_iso_mesh_t*)md_alloc(alloc, sizeof(md_gto_iso_mesh_t) * count);
    memset(mesh, 0, sizeof(md_gto_iso_mesh_t) * count);
    bool ok = iso_surfaces_meshes(mesh, surfaces, count, desc, alloc);
    if (ok) {
        uint64_t nv = 0, ni = 0;
        for (uint32_t i = 0; i < count; ++i) {
            nv += mesh[i].vertex_count;
            ni += mesh[i].index_count;
        }
        ok = iso_surfaces_reserve(out, nv, ni, count, alloc);
    }
    for (uint32_t i = 0; i < count; ++i) {
        const md_gto_iso_mesh_t* m = &mesh[i];
        if (ok) {
            const uint32_t v0 = out->vertex_count, i0 = out->index_count;
            memcpy(out->position + 3 * (size_t)v0, m->position, sizeof(float) * 3 * m->vertex_count);
            memcpy(out->normal   + 3 * (size_t)v0, m->normal,   sizeof(float) * 3 * m->vertex_count);
            for (uint32_t k = 0; k < m->index_count; ++k) out->index[i0 + k] = v0 + m->index[k];
            for (int s = 0; s < 2; ++s) {
                out->range[out->count][s] = (md_gto_iso_range_t){v0 + m->sheet_vertex_offset[s], m->sheet_vertex_count[s], i0 + m->sheet_index_offset[s], m->sheet_index_count[s]};
            }
            out->vertex_count += m->vertex_count;
            out->index_count  += m->index_count;
            out->count        += 1;
        }
        md_gto_iso_mesh_free(&mesh[i]);
    }
    md_free(alloc, mesh, sizeof(md_gto_iso_mesh_t) * count);
    return ok;
}

void md_gto_iso_surfaces_free(md_gto_iso_surfaces_t* s) {
    if (!s) return;
    if (s->alloc) {
        if (s->position) md_free(s->alloc, s->position, sizeof(float) * 3 * (size_t)s->vertex_count);
        if (s->normal)   md_free(s->alloc, s->normal,   sizeof(float) * 3 * (size_t)s->vertex_count);
        if (s->index)    md_free(s->alloc, s->index,    sizeof(uint32_t) * (size_t)s->index_count);
        if (s->range)    md_free(s->alloc, s->range,    sizeof(*s->range) * (size_t)s->count);
    }
    memset(s, 0, sizeof(*s));
}

#if MD_ENABLE_GPU
#include "md_gto_iso_gpu.inl"
#endif
