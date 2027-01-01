#include <md_ses.h>

#include <core/md_allocator.h>
#include <core/md_array.h>
#include <core/md_common.h>
#include <core/md_executor.h>
#include <core/md_log.h>
#include <core/md_simd.h>
#include <core/md_spatial_acc.h>
#include <core/md_vec_math.h>

#include <float.h>
#include <math.h>
#include <stdlib.h>

// HOW IT WORKS
//
// The centre of the probe is confined to the spheres of radius r + probe radius about the atoms (the solvent accessible
// surface). Two of them meet in a circle, and the arcs are what no third sphere covers of it. A third sphere covers one
// interval of a circle, so for the circle of a and b:
//
//   - the neighbours of a give the intervals (one which cuts the circle holds a point of the sphere of a, so it is a
//     neighbour of a), and the gaps between them are the arcs;
//   - a gap begins where the interval of some atom ends and ends where that of another begins: at a probe which touches
//     a, b and that atom.
//
// Each probe is found on three circles. The one of its first two atoms emits it, and the arcs of all three look it up
// by its atoms and side, so that arcs and probes are joined by what they are and not by where they came out. That holds
// as long as the three circles agree on whether it is covered. They do, in double precision, unless a fourth sphere
// passes through it: hence the jitter.

typedef struct { double x, y, z; } dvec_t;

static inline dvec_t dv_sub(dvec_t a, dvec_t b)    { return (dvec_t){a.x - b.x, a.y - b.y, a.z - b.z}; }
static inline dvec_t dv_madd(dvec_t a, dvec_t b, double s) { return (dvec_t){a.x + b.x * s, a.y + b.y * s, a.z + b.z * s}; }
static inline dvec_t dv_mul(dvec_t a, double s)    { return (dvec_t){a.x * s, a.y * s, a.z * s}; }
static inline double dv_dot(dvec_t a, dvec_t b)    { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline dvec_t dv_cross(dvec_t a, dvec_t b)  { return (dvec_t){a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
static inline double dv_len(dvec_t a)              { return sqrt(dv_dot(a, a)); }

#define SES_PI 3.14159265358979323846

// An atom which was kept: the position in the arrays of these is what the passes know it by
typedef struct ses_ball_t {
    dvec_t p;
    double r;               // Radius of the atom and the probe, with the jitter
} ses_ball_t;

// The square of its distance, as the bits of a float, above its index: as a number it is in the order they are taken in
typedef uint64_t ses_nbor_t;

// What a sphere covers of a circle: [beg, end], beg in [-pi, pi) and end < beg + 2 pi
typedef struct ses_span_t {
    double   beg, end;
    uint32_t idx;
} ses_span_t;

// An arc before its probes are looked up: the third atom at its beginning and at its end
typedef struct ses_raw_arc_t {
    uint32_t atom[2];
    uint32_t third[2];
} ses_raw_arc_t;

// Where the output of an atom is: in the arrays of the thread which had it
typedef struct ses_piece_t {
    uint32_t thread;
    uint32_t num_arcs;
    uint32_t num_probes;
    uint32_t whole;         // Touches no other sphere, and is inside none: a surface of its own
    size_t   arc_off;
    size_t   probe_off;
} ses_piece_t;

// Where a span begins and ends, to within a sector or two, for each of eight neighbours. The sectors [in_beg, in_end) are surely
// covered, and its ends surely lie in [out_beg, in_beg) and [in_end, out_end)
typedef struct ses_screen_t {
    int32_t out_beg[8], in_beg[8], in_end[8], out_end[8];
    float   beg[8], end[8];
    uint32_t cuts;          // A bit for each neighbour which may cover some of the circle
} ses_screen_t;

typedef struct ses_thread_t {
    md_array(ses_raw_arc_t)  arc;
    md_array(md_ses_probe_t) probe;
    md_array(ses_nbor_t)     nbor;
    md_array(ses_span_t)     span;

    // The neighbours again, as they are relative to the atom, which are looked at eight at a time (ses_screen)
    md_array(float) nx;     // [num neighbours, up to a multiple of 8]
    md_array(float) ny;
    md_array(float) nz;
    md_array(float) nk;     // d^2 + r^2 - rk^2
    md_array(ses_screen_t) screen;

    // The query under way
    const ses_ball_t* ball;
    uint32_t          self;
    bool              buried;

    md_array(uint32_t) near_probe;
} ses_thread_t;

typedef struct ses_pass_t {
    const md_spatial_acc_t* acc;
    const ses_ball_t*       ball;
    double                  max_r;
    double                  probe_radius;
    ses_thread_t*           thread;
    ses_piece_t*            piece;

    // Joining
    const size_t*           arc_off;
    const size_t*           probe_off;
    md_ses_arc_t*           out_arc;
    md_ses_probe_t*         out_probe;
    volatile uint64_t       num_lost;

    // Near probes
    ses_piece_t*            near_piece;     // [num probes], arc_off and num_arcs as those of near_probe
    const uint32_t*         near_off;
    uint32_t*               out_near;
} ses_pass_t;

static inline ses_nbor_t ses_nbor(uint32_t idx, double d2) {
    union { float f; uint32_t u; } bits = { (float)d2 };
    return ((uint64_t)bits.u << 32) | idx;
}

static inline uint32_t ses_nbor_idx(ses_nbor_t n) { return (uint32_t)n; }

static void ses_neighbour_callback(const uint32_t* idx, const float* x, const float* y, const float* z, size_t num, void* user) {
    (void)x; (void)y; (void)z;
    ses_thread_t* t = (ses_thread_t*)user;
    const ses_ball_t a = t->ball[t->self];
    for (size_t k = 0; k < num; ++k) {
        const uint32_t j = idx[k];
        if (j == t->self) continue;
        const ses_ball_t b = t->ball[j];
        const dvec_t d = dv_sub(b.p, a.p);
        const double d2 = dv_dot(d, d);
        const double sum = a.r + b.r;
        if (d2 >= sum * sum) continue;
        const double diff = b.r - a.r;
        if (d2 <= diff * diff) {
            // One is inside the other. Equal ones, which only the same atom twice can be with the jitter, keep the first.
            if (diff > 0 || (diff == 0 && j < t->self)) t->buried = true;
            continue;
        }
        md_array_push(t->nbor, ses_nbor(j, d2), md_get_heap_allocator());
    }
}

// Nearest first: they cover the most, so a circle which is covered is found to be early. Ties by index, so that the
// order, and with it the result, does not depend on how the search visits the cells.
static int ses_compare_nbor(const void* a, const void* b) {
    const ses_nbor_t x = *(const ses_nbor_t*)a;
    const ses_nbor_t y = *(const ses_nbor_t*)b;
    return (x > y) - (x < y);
}

static void ses_sort_nbors(ses_nbor_t* n, size_t count) {
    if (count > 128) {
        qsort(n, count, sizeof(ses_nbor_t), ses_compare_nbor);
        return;
    }
    for (size_t i = 1; i < count; ++i) {
        const ses_nbor_t v = n[i];
        size_t j = i;
        for (; j > 0 && n[j - 1] > v; --j) n[j] = n[j - 1];
        n[j] = v;
    }
}

static void ses_sort_spans(ses_span_t* s, size_t count) {
    for (size_t i = 1; i < count; ++i) {
        const ses_span_t v = s[i];
        size_t j = i;
        for (; j > 0 && (s[j - 1].beg > v.beg || (s[j - 1].beg == v.beg && s[j - 1].idx > v.idx)); --j) s[j] = s[j - 1];
        s[j] = v;
    }
}

// SCREENING. Most circles are covered, and nearly all of the work is to find that they are. That takes no more than knowing it
// roughly: the circle is divided into 64 sectors, and what a neighbour surely covers of them is found in single precision, for
// eight at a time, with bounds on the error. A circle which has all sectors covered is done. Of the others, only the ends of a
// span which are in a sector no other covers can be those of an arc, and only these are worked out exactly.

#define SES_SECTORS 64

// The sectors [beg, end) as bits, around the circle
static inline uint64_t ses_sectors(int beg, int end) {
    const int n = end - beg;
    if (n <= 0) return 0;
    if (n >= SES_SECTORS) return ~0ULL;
    const uint64_t bits = (1ULL << n) - 1;
    const int s = beg & (SES_SECTORS - 1);
    return s ? (bits << s) | (bits >> (SES_SECTORS - s)) : bits;
}

// To within 1e-4 (Abramowitz & Stegun 4.4.45), x in [-1, 1]
static inline md_256 ses_acos(md_256 x) {
    const md_256 a = md_mm256_abs_ps(x);
    md_256 p = md_mm256_set1_ps(-0.0187293f);
    p = md_mm256_fmadd_ps(p, a, md_mm256_set1_ps( 0.0742610f));
    p = md_mm256_fmadd_ps(p, a, md_mm256_set1_ps(-0.2121144f));
    p = md_mm256_fmadd_ps(p, a, md_mm256_set1_ps( 1.5707288f));
    p = md_mm256_mul_ps(p, md_mm256_sqrt_ps(md_mm256_sub_ps(md_mm256_set1_ps(1.0f), a)));
    return md_mm256_blendv_ps(p, md_mm256_sub_ps(md_mm256_set1_ps((float)SES_PI), p), md_mm256_cmplt_ps(x, md_mm256_setzero_ps()));
}

// To within 3e-4, and anything for (0, 0)
static inline md_256 ses_atan2(md_256 y, md_256 x) {
    const md_256 zero = md_mm256_setzero_ps();
    const md_256 ax = md_mm256_abs_ps(x), ay = md_mm256_abs_ps(y);
    const md_256 a  = md_mm256_div_ps(md_mm256_min_ps(ax, ay), md_mm256_max_ps(md_mm256_max_ps(ax, ay), md_mm256_set1_ps(1.0e-20f)));
    const md_256 s  = md_mm256_mul_ps(a, a);
    md_256 p = md_mm256_set1_ps(-0.0464964749f);
    p = md_mm256_fmadd_ps(p, s, md_mm256_set1_ps( 0.15931422f));
    p = md_mm256_fmadd_ps(p, s, md_mm256_set1_ps(-0.327622764f));
    p = md_mm256_fmadd_ps(md_mm256_mul_ps(p, s), a, a);
    p = md_mm256_blendv_ps(p, md_mm256_sub_ps(md_mm256_set1_ps((float)(0.5 * SES_PI)), p), md_mm256_cmpgt_ps(ay, ax));
    p = md_mm256_blendv_ps(p, md_mm256_sub_ps(md_mm256_set1_ps((float)SES_PI), p), md_mm256_cmplt_ps(x, zero));
    return md_mm256_blendv_ps(p, md_mm256_sub_ps(zero, p), md_mm256_cmplt_ps(y, zero));
}

static inline void ses_store_floor(int32_t out[8], md_256 x) { md_mm256_storeu_si256((md_256i*)out, md_mm256_cvttps_epi32(md_mm256_floor_ps(x))); }
static inline void ses_store_ceil (int32_t out[8], md_256 x) { md_mm256_storeu_si256((md_256i*)out, md_mm256_cvttps_epi32(md_mm256_ceil_ps(x))); }

// The neighbours of an atom for ses_screen, in the order they are in
static void ses_screen_prepare(ses_thread_t* t, const ses_ball_t* ball, ses_ball_t a) {
    md_allocator_i* heap = md_get_heap_allocator();
    const size_t num = md_array_size(t->nbor);
    const size_t cap = MD_DIV_UP(num, 8) * 8;
    md_array_resize(t->nx, cap, heap);
    md_array_resize(t->ny, cap, heap);
    md_array_resize(t->nz, cap, heap);
    md_array_resize(t->nk, cap, heap);
    md_array_resize(t->screen, cap / 8, heap);
    for (size_t n = 0; n < cap; ++n) {
        if (n < num) {
            const ses_ball_t k = ball[ses_nbor_idx(t->nbor[n])];
            const dvec_t d = dv_sub(k.p, a.p);
            t->nx[n] = (float)d.x;
            t->ny[n] = (float)d.y;
            t->nz[n] = (float)d.z;
            t->nk[n] = (float)(dv_dot(d, d) + a.r * a.r - k.r * k.r);
        } else {
            // Passes every circle by
            t->nx[n] = t->ny[n] = t->nz[n] = 0.0f;
            t->nk[n] = 1.0e6f;
        }
    }
}

// The sectors which are covered of a circle about the axis u, at h from the atom and of radius r, by all neighbours but the one
// at skip. All of them as soon as that is known. Else t->screen has what it knows of each neighbour.
static uint64_t ses_screen(ses_thread_t* t, dvec_t u, dvec_t e1, dvec_t e2, double h, double r, size_t skip) {
    const md_256 ux = md_mm256_set1_ps((float)u.x),  uy = md_mm256_set1_ps((float)u.y),  uz = md_mm256_set1_ps((float)u.z);
    const md_256 ax = md_mm256_set1_ps((float)e1.x), ay = md_mm256_set1_ps((float)e1.y), az = md_mm256_set1_ps((float)e1.z);
    const md_256 bx = md_mm256_set1_ps((float)e2.x), by = md_mm256_set1_ps((float)e2.y), bz = md_mm256_set1_ps((float)e2.z);
    const md_256 h2   = md_mm256_set1_ps((float)(2.0 * h));
    const md_256 r2   = md_mm256_set1_ps((float)(2.0 * r));
    const md_256 one  = md_mm256_set1_ps(1.0f);
    const md_256 err  = md_mm256_set1_ps(2.0e-4f);      // Of what is squared, some 100 at the most
    const md_256 pi   = md_mm256_set1_ps((float)SES_PI);
    const md_256 scl  = md_mm256_set1_ps((float)(SES_SECTORS / (2.0 * SES_PI)));

    uint64_t covered = 0;
    const size_t num = md_array_size(t->screen);
    for (size_t g = 0; g < num; ++g) {
        const md_256 x = md_mm256_loadu_ps(t->nx + 8 * g);
        const md_256 y = md_mm256_loadu_ps(t->ny + 8 * g);
        const md_256 z = md_mm256_loadu_ps(t->nz + 8 * g);
        const md_256 k = md_mm256_loadu_ps(t->nk + 8 * g);
        const md_256 pu = md_mm256_fmadd_ps(x, ux, md_mm256_fmadd_ps(y, uy, md_mm256_mul_ps(z, uz)));
        const md_256 px = md_mm256_fmadd_ps(x, ax, md_mm256_fmadd_ps(y, ay, md_mm256_mul_ps(z, az)));
        const md_256 py = md_mm256_fmadd_ps(x, bx, md_mm256_fmadd_ps(y, by, md_mm256_mul_ps(z, bz)));

        // As in ses_circle, with the center of the circle on the axis
        const md_256 q   = md_mm256_max_ps(md_mm256_sqrt_ps(md_mm256_fmadd_ps(px, px, md_mm256_mul_ps(py, py))), md_mm256_set1_ps(1.0e-6f));
        const md_256 lhs = md_mm256_mul_ps(r2, q);
        const md_256 rhs = md_mm256_fnmadd_ps(h2, pu, k);

        const uint32_t other = ~(g == skip / 8 ? 1u << (skip & 7) : 0u);
        const uint32_t whole = (uint32_t)md_mm256_movemask_ps(md_mm256_cmplt_ps(md_mm256_add_ps(rhs, err), md_mm256_sub_ps(md_mm256_setzero_ps(), lhs)));
        if (whole & other) return ~0ULL;
        const uint32_t cuts = other & (uint32_t)md_mm256_movemask_ps(md_mm256_cmplt_ps(md_mm256_sub_ps(rhs, err), lhs));
        ses_screen_t* out = &t->screen[g];
        out->cuts = cuts;
        if (!cuts) continue;

        const md_256 inv = md_mm256_div_ps(one, lhs);
        const md_256 tol = md_mm256_fmadd_ps(md_mm256_div_ps(one, q), md_mm256_set1_ps(2.0e-5f), md_mm256_set1_ps(1.0e-3f));
        const md_256 c_in  = md_mm256_max_ps(md_mm256_min_ps(md_mm256_mul_ps(md_mm256_add_ps(rhs, err), inv), one), md_mm256_set1_ps(-1.0f));
        const md_256 c_out = md_mm256_max_ps(md_mm256_min_ps(md_mm256_mul_ps(md_mm256_sub_ps(rhs, err), inv), one), md_mm256_set1_ps(-1.0f));
        const md_256 half_in  = md_mm256_max_ps(md_mm256_sub_ps(ses_acos(c_in), tol), md_mm256_setzero_ps());
        const md_256 half_out = md_mm256_add_ps(ses_acos(c_out), tol);
        const md_256 phi  = ses_atan2(py, px);
        const md_256 from = md_mm256_add_ps(phi, pi);
        const md_256 beg  = md_mm256_sub_ps(phi, half_in);
        const md_256 end  = md_mm256_add_ps(phi, half_in);
        ses_store_floor(out->out_beg, md_mm256_mul_ps(md_mm256_sub_ps(from, half_out), scl));
        ses_store_ceil (out->in_beg,  md_mm256_mul_ps(md_mm256_sub_ps(from, half_in),  scl));
        ses_store_floor(out->in_end,  md_mm256_mul_ps(md_mm256_add_ps(from, half_in),  scl));
        ses_store_ceil (out->out_end, md_mm256_mul_ps(md_mm256_add_ps(from, half_out), scl));
        md_mm256_storeu_ps(out->beg, beg);
        md_mm256_storeu_ps(out->end, end);

        for (uint32_t m = cuts; m; m &= m - 1) {
            const uint32_t i = md_ctz32(m);
            covered |= ses_sectors(out->in_beg[i], out->in_end[i]);
        }
        if (covered == ~0ULL) return covered;
    }
    return covered;
}

// The arcs of the circle of a and its neighbour b, and the probes which have a and b as their first two atoms
static void ses_circle(ses_thread_t* t, const ses_ball_t* ball, uint32_t ia, size_t nb) {
    md_allocator_i* heap = md_get_heap_allocator();
    const uint32_t   ib = ses_nbor_idx(t->nbor[nb]);
    const ses_ball_t a  = ball[ia];
    const ses_ball_t b  = ball[ib];

    const dvec_t ab  = dv_sub(b.p, a.p);
    const double len = dv_len(ab);
    const dvec_t u   = dv_mul(ab, 1.0 / len);
    const double h   = (len * len + a.r * a.r - b.r * b.r) / (2.0 * len);
    const double r2  = a.r * a.r - h * h;
    if (r2 <= 0.0) return;
    const double r   = sqrt(r2);
    const dvec_t c   = dv_madd(a.p, u, h);

    // e1, e2, u is right handed: angles are counter clockwise about u
    const dvec_t ref = fabs(u.x) < 0.8 ? (dvec_t){1, 0, 0} : (dvec_t){0, 1, 0};
    dvec_t e1 = dv_cross(u, ref);
    e1 = dv_mul(e1, 1.0 / dv_len(e1));
    const dvec_t e2 = dv_cross(u, e1);

    const uint64_t covered = ses_screen(t, u, e1, e2, h, r, nb);
    if (covered == ~0ULL) return;

    md_array_shrink(t->span, 0);
    const size_t num_nbors = md_array_size(t->nbor);
    for (size_t n = 0; n < num_nbors; ++n) {
        const ses_screen_t* screen = &t->screen[n / 8];
        const uint32_t i = n & 7;
        if (!(screen->cuts & (1u << i))) continue;
        const uint32_t k = ses_nbor_idx(t->nbor[n]);

        // Both of its ends are well within what others cover: neither is that of an arc, and roughly where they are will do
        const uint64_t ends = ses_sectors(screen->out_beg[i], screen->in_beg[i]) | ses_sectors(screen->in_end[i], screen->out_end[i]);
        if ((ends & ~covered) == 0) {
            ses_span_t s = { screen->beg[i], screen->end[i], k };
            if (s.beg < -SES_PI) { s.beg += 2.0 * SES_PI; s.end += 2.0 * SES_PI; }
            md_array_push(t->span, s, heap);
            continue;
        }

        const double rk = ball[k].r;
        const dvec_t w  = dv_sub(ball[k].p, c);
        const double w2 = dv_dot(w, w);

        // The point at angle t is within rk of k when 2 r q cos(t - phi) > w2 + r2 - rk^2, (q, phi) being where k is in the plane
        const double x = dv_dot(w, e1);
        const double y = dv_dot(w, e2);
        const double lhs = 2.0 * r * sqrt(x * x + y * y);
        const double rhs = w2 + r2 - rk * rk;
        if (rhs <= -lhs) return;        // Covers all of it
        if (rhs >=  lhs) continue;      // Passes it by
        const double phi  = atan2(y, x);
        const double half = acos(rhs / lhs);
        ses_span_t s = { phi - half, phi + half, k };
        if (s.beg < -SES_PI) { s.beg += 2.0 * SES_PI; s.end += 2.0 * SES_PI; }
        md_array_push(t->span, s, heap);
    }

    const size_t num_spans = md_array_size(t->span);
    if (num_spans == 0) {
        md_array_push(t->arc, ((ses_raw_arc_t){ {ia, ib}, {MD_SES_NONE, MD_SES_NONE} }), heap);
        return;
    }
    ses_sort_spans(t->span, num_spans);

    // How far the circle is covered from its start: by the spans which reach around it
    double   end  = -INFINITY;
    uint32_t last = MD_SES_NONE;
    for (size_t i = 0; i < num_spans; ++i) {
        const double e = t->span[i].end - 2.0 * SES_PI;
        if (e > end) { end = e; last = t->span[i].idx; }
    }
    for (size_t i = 0; i < num_spans; ++i) {
        const ses_span_t s = t->span[i];
        if (s.beg > end) {
            md_array_push(t->arc, ((ses_raw_arc_t){ {ia, ib}, {last, s.idx} }), heap);
            // At the end of the span of k the circle leaves it on the side that ab x ak points to, and enters on the other
            if (last > ib) {
                const dvec_t p = dv_madd(dv_madd(c, e1, r * cos(end)), e2, r * sin(end));
                md_array_push(t->probe, ((md_ses_probe_t){ {{{(float)p.x, (float)p.y, (float)p.z}}}, {ia, ib, last} }), heap);
            }
            if (s.idx > ib) {
                const dvec_t p = dv_madd(dv_madd(c, e1, r * cos(s.beg)), e2, r * sin(s.beg));
                md_array_push(t->probe, ((md_ses_probe_t){ {{{(float)p.x, (float)p.y, (float)p.z}}}, {ia, s.idx, ib} }), heap);
            }
        }
        if (s.end > end) { end = s.end; last = s.idx; }
    }
}

static void ses_atom_range(void* arg, uint32_t beg, uint32_t end, uint32_t thread_idx) {
    ses_pass_t* pass = (ses_pass_t*)arg;
    ses_thread_t* t = &pass->thread[thread_idx];
    t->ball = pass->ball;
    for (uint32_t i = beg; i < end; ++i) {
        const ses_ball_t a = pass->ball[i];
        ses_piece_t* piece = &pass->piece[i];
        *piece = (ses_piece_t){ .thread = thread_idx, .arc_off = md_array_size(t->arc), .probe_off = md_array_size(t->probe) };

        t->self = i;
        t->buried = false;
        md_array_shrink(t->nbor, 0);
        const double cen[3] = { a.p.x, a.p.y, a.p.z };
        const double ext = a.r + pass->max_r;
        const double rad[3] = { ext, ext, ext };
        md_spatial_acc_for_each_point_in_aabb(pass->acc, cen, rad, ses_neighbour_callback, t);
        if (t->buried) continue;

        const size_t num_nbors = md_array_size(t->nbor);
        if (num_nbors == 0) {
            piece->whole = 1;
            continue;
        }
        ses_sort_nbors(t->nbor, num_nbors);
        ses_screen_prepare(t, pass->ball, a);
        for (size_t n = 0; n < num_nbors; ++n) {
            if (ses_nbor_idx(t->nbor[n]) > i) ses_circle(t, pass->ball, i, n);
        }
        piece->num_arcs   = (uint32_t)(md_array_size(t->arc)   - piece->arc_off);
        piece->num_probes = (uint32_t)(md_array_size(t->probe) - piece->probe_off);
    }
}

static void ses_copy_probe_range(void* arg, uint32_t beg, uint32_t end, uint32_t thread_idx) {
    (void)thread_idx;
    ses_pass_t* pass = (ses_pass_t*)arg;
    for (uint32_t i = beg; i < end; ++i) {
        const ses_piece_t* piece = &pass->piece[i];
        if (piece->num_probes == 0) continue;
        md_memcpy(pass->out_probe + pass->probe_off[i], pass->thread[piece->thread].probe + piece->probe_off, piece->num_probes * sizeof(md_ses_probe_t));
    }
}

// The probe at rest against a, b and c, on the side that ab x ac points to
static uint32_t ses_find_probe(const ses_pass_t* pass, uint32_t a, uint32_t b, uint32_t c) {
    // The first atom to the front, which keeps the orientation
    while (a > b || a > c) {
        const uint32_t tmp = a;
        a = b; b = c; c = tmp;
    }
    for (size_t i = pass->probe_off[a]; i < pass->probe_off[a + 1]; ++i) {
        const md_ses_probe_t* p = &pass->out_probe[i];
        if (p->atom[1] == b && p->atom[2] == c) return (uint32_t)i;
    }
    return MD_SES_NONE;
}

static void ses_join_arc_range(void* arg, uint32_t beg, uint32_t end, uint32_t thread_idx) {
    (void)thread_idx;
    ses_pass_t* pass = (ses_pass_t*)arg;
    uint64_t num_lost = 0;
    for (uint32_t i = beg; i < end; ++i) {
        const ses_piece_t* piece = &pass->piece[i];
        if (piece->num_arcs == 0) continue;
        const ses_raw_arc_t* src = pass->thread[piece->thread].arc + piece->arc_off;
        md_ses_arc_t* dst = pass->out_arc + pass->arc_off[i];
        for (uint32_t k = 0; k < piece->num_arcs; ++k) {
            const uint32_t a = src[k].atom[0];
            const uint32_t b = src[k].atom[1];
            dst[k] = (md_ses_arc_t){ {a, b}, {MD_SES_NONE, MD_SES_NONE} };
            if (src[k].third[0] == MD_SES_NONE) continue;
            dst[k].probe[0] = ses_find_probe(pass, a, b, src[k].third[0]);
            dst[k].probe[1] = ses_find_probe(pass, a, src[k].third[1], b);
            num_lost += (dst[k].probe[0] == MD_SES_NONE) + (dst[k].probe[1] == MD_SES_NONE);
        }
    }
    if (num_lost) md_atomic_fetch_add64(&pass->num_lost, num_lost);
}

typedef struct ses_near_query_t {
    ses_thread_t* t;
    dvec_t        p;
    uint32_t      self;
    double        max_d2;
    double        rp;
    dvec_t        corner[3];    // Of the patch, as directions from the probe
    dvec_t        edge[3];      // Normals of the planes through the probe and its edges, inwards, edge k across from corner k
} ses_near_query_t;

// The largest component along d of a direction within the patch
static double ses_patch_support(const ses_near_query_t* q, dvec_t d) {
    const double d2 = dv_dot(d, d);
    double most = -INFINITY;
    bool inside = true;
    for (int k = 0; k < 3; ++k) {
        const dvec_t a = q->corner[(k + 1) % 3];
        const dvec_t b = q->corner[(k + 2) % 3];
        most = MD_MAX(most, dv_dot(d, q->corner[k]));
        // Of the circle the edge is on, if the point of it is between the ends
        const double h  = dv_dot(d, q->edge[k]);
        const double ab = dv_dot(a, b);
        const double da = dv_dot(d, a);
        const double db = dv_dot(d, b);
        if (h < 0.0) inside = false;
        if (da >= db * ab && db >= da * ab) most = MD_MAX(most, sqrt(MD_MAX(d2 - h * h, 0.0)));
    }
    return inside ? sqrt(d2) : most;
}

static void ses_near_callback(const uint32_t* idx, const float* x, const float* y, const float* z, size_t num, void* user) {
    ses_near_query_t* q = (ses_near_query_t*)user;
    for (size_t k = 0; k < num; ++k) {
        if (idx[k] == q->self) continue;
        const dvec_t d = dv_sub((dvec_t){x[k], y[k], z[k]}, q->p);
        const double d2 = dv_dot(d, d);
        if (d2 >= q->max_d2) continue;
        // What it cuts off is past the plane half way to it. The margin is for the rounding of positions to float, and for that
        // the patches are drawn a little past their edges.
        if (q->rp * ses_patch_support(q, d) < 0.5 * d2 - 4.0e-3 * sqrt(d2)) continue;
        md_array_push(q->t->near_probe, idx[k], md_get_heap_allocator());
    }
}

static int ses_compare_u32(const void* a, const void* b) {
    const uint32_t x = *(const uint32_t*)a;
    const uint32_t y = *(const uint32_t*)b;
    return (x > y) - (x < y);
}

static void ses_near_range(void* arg, uint32_t beg, uint32_t end, uint32_t thread_idx) {
    ses_pass_t* pass = (ses_pass_t*)arg;
    ses_thread_t* t = &pass->thread[thread_idx];
    const double rp = pass->probe_radius;
    for (uint32_t i = beg; i < end; ++i) {
        const md_ses_probe_t* pr = &pass->out_probe[i];
        const size_t off = md_array_size(t->near_probe);
        pass->near_piece[i] = (ses_piece_t){ .thread = thread_idx, .arc_off = off };

        const dvec_t p = { pr->pos.x, pr->pos.y, pr->pos.z };
        const dvec_t a = pass->ball[pr->atom[0]].p;
        const dvec_t n = dv_cross(dv_sub(pass->ball[pr->atom[1]].p, a), dv_sub(pass->ball[pr->atom[2]].p, a));
        const double nn = dv_len(n);
        // The patch is between the probe and the plane. The margin is for the rounding of its position to float.
        if (nn > 0.0 && dv_dot(dv_sub(p, a), n) / nn > rp + 1.0e-3) continue;

        const double cen[3] = { p.x, p.y, p.z };
        const double rad[3] = { 2.0 * rp, 2.0 * rp, 2.0 * rp };
        ses_near_query_t q = { .t = t, .p = p, .self = i, .max_d2 = 4.0 * rp * rp, .rp = rp };
        for (int k = 0; k < 3; ++k) {
            const dvec_t d = dv_sub(pass->ball[pr->atom[k]].p, p);
            q.corner[k] = dv_mul(d, 1.0 / dv_len(d));
        }
        for (int k = 0; k < 3; ++k) {
            const dvec_t e = dv_cross(q.corner[(k + 1) % 3], q.corner[(k + 2) % 3]);
            const double l = dv_len(e);
            const double s = dv_dot(e, q.corner[k]) < 0.0 ? -1.0 : 1.0;
            q.edge[k] = dv_mul(e, l > 0.0 ? s / l : 0.0);
        }
        md_spatial_acc_for_each_point_in_aabb(pass->acc, cen, rad, ses_near_callback, &q);

        const size_t num = md_array_size(t->near_probe) - off;
        if (num > 1) qsort(t->near_probe + off, num, sizeof(uint32_t), ses_compare_u32);
        pass->near_piece[i].num_arcs = (uint32_t)num;
    }
}

static void ses_copy_near_range(void* arg, uint32_t beg, uint32_t end, uint32_t thread_idx) {
    (void)thread_idx;
    ses_pass_t* pass = (ses_pass_t*)arg;
    for (uint32_t i = beg; i < end; ++i) {
        const ses_piece_t* piece = &pass->near_piece[i];
        if (piece->num_arcs == 0) continue;
        md_memcpy(pass->out_near + pass->near_off[i], pass->thread[piece->thread].near_probe + piece->arc_off, piece->num_arcs * sizeof(uint32_t));
    }
}

static uint32_t ses_hash(uint32_t x) {
    x ^= x >> 16; x *= 0x45d9f3bu;
    x ^= x >> 16; x *= 0x45d9f3bu;
    x ^= x >> 16;
    return x;
}

#define SES_GRAIN 256

// One attempt, with the jitter of seed. False if it was cancelled. The primitives are of the atoms as they were kept.
static bool ses_build(md_ses_t* out, uint64_t* num_lost, ses_ball_t* ball, const float* xyz, const float* radius, const uint32_t* source, uint32_t count,
                      double probe_radius, uint32_t seed, const md_executor_t* ex, md_allocator_i* alloc) {
    md_allocator_i* heap = md_get_heap_allocator();
    const uint32_t num_threads = md_executor_num_threads(ex);

    double max_r = 0.0;
    for (uint32_t i = 0; i < count; ++i) {
        const double jitter = MD_SES_RADIUS_JITTER * (ses_hash(i + 1 + seed * 0x9e3779b9u) / 4294967296.0);
        ball[i].p = (dvec_t){ xyz[3 * i + 0], xyz[3 * i + 1], xyz[3 * i + 2] };
        ball[i].r = (double)radius[source[i]] + probe_radius + jitter;
        max_r = MD_MAX(max_r, ball[i].r);
    }

    md_spatial_acc_t acc = { .alloc = heap };
    md_spatial_acc_init(&acc, &(md_spatial_acc_desc_t){ .xyz = xyz, .count = count, .cutoff = 2.0 * max_r, .executor = ex });

    ses_thread_t* thread = md_alloc(heap, num_threads * sizeof(ses_thread_t));
    md_memset(thread, 0, num_threads * sizeof(ses_thread_t));
    ses_piece_t* piece = md_alloc(heap, count * sizeof(ses_piece_t));
    size_t* off = md_alloc(heap, 2 * ((size_t)count + 1) * sizeof(size_t));
    size_t* arc_off   = off;
    size_t* probe_off = off + count + 1;

    ses_pass_t pass = {
        .acc = &acc, .ball = ball, .max_r = max_r, .probe_radius = probe_radius, .thread = thread, .piece = piece,
        .arc_off = arc_off, .probe_off = probe_off,
    };
    bool ok = md_parallel_for(ex, count, SES_GRAIN, ses_atom_range, &pass);
    md_spatial_acc_free(&acc);

    if (ok) {
        arc_off[0] = probe_off[0] = 0;
        for (uint32_t i = 0; i < count; ++i) {
            arc_off[i + 1]   = arc_off[i]   + piece[i].num_arcs;
            probe_off[i + 1] = probe_off[i] + piece[i].num_probes;
        }
        out->num_arcs   = arc_off[count];
        out->num_probes = probe_off[count];
        md_array_resize(out->arc,   out->num_arcs,   alloc);
        md_array_resize(out->probe, out->num_probes, alloc);
        pass.out_arc   = out->arc;
        pass.out_probe = out->probe;
        ok = md_parallel_for(ex, count, SES_GRAIN * 4, ses_copy_probe_range, &pass) &&
             md_parallel_for(ex, count, SES_GRAIN * 4, ses_join_arc_range, &pass);
        *num_lost = md_atomic_load64(&pass.num_lost);
    }

    if (ok) {
        // An atom has a convex patch if an arc bounds it, or if nothing does
        uint8_t* exposed = md_alloc(heap, count);
        for (uint32_t i = 0; i < count; ++i) exposed[i] = (uint8_t)piece[i].whole;
        for (size_t i = 0; i < out->num_arcs; ++i) {
            exposed[out->arc[i].atom[0]] = 1;
            exposed[out->arc[i].atom[1]] = 1;
        }
        size_t num = 0;
        for (uint32_t i = 0; i < count; ++i) num += exposed[i];
        md_array_resize(out->atom, num, alloc);
        out->num_atoms = num;
        num = 0;
        for (uint32_t i = 0; i < count; ++i) if (exposed[i]) out->atom[num++] = i;
        md_free(heap, exposed, count);
    }

    if (ok) {
        const size_t num_probes = out->num_probes;
        md_array_resize(out->near_off, num_probes + 1, alloc);
        out->near_off[0] = 0;
        if (num_probes) {
            md_spatial_acc_t pacc = { .alloc = heap };
            md_spatial_acc_init(&pacc, &(md_spatial_acc_desc_t){ .xyz = out->probe[0].pos.elem, .stride = sizeof(md_ses_probe_t), .count = num_probes, .cutoff = 2.0 * probe_radius, .executor = ex });
            pass.acc = &pacc;
            pass.near_piece = md_alloc(heap, num_probes * sizeof(ses_piece_t));
            ok = md_parallel_for(ex, (uint32_t)num_probes, SES_GRAIN, ses_near_range, &pass);
            if (ok) {
                for (size_t i = 0; i < num_probes; ++i) out->near_off[i + 1] = out->near_off[i] + pass.near_piece[i].num_arcs;
                md_array_resize(out->near_probe, out->near_off[num_probes], alloc);
                pass.near_off = out->near_off;
                pass.out_near = out->near_probe;
                ok = md_parallel_for(ex, (uint32_t)num_probes, SES_GRAIN * 4, ses_copy_near_range, &pass);
            }
            md_free(heap, pass.near_piece, num_probes * sizeof(ses_piece_t));
            md_spatial_acc_free(&pacc);
        }
    }

    for (uint32_t t = 0; t < num_threads; ++t) {
        md_array_free(thread[t].arc, heap);
        md_array_free(thread[t].probe, heap);
        md_array_free(thread[t].nbor, heap);
        md_array_free(thread[t].span, heap);
        md_array_free(thread[t].nx, heap);
        md_array_free(thread[t].ny, heap);
        md_array_free(thread[t].nz, heap);
        md_array_free(thread[t].nk, heap);
        md_array_free(thread[t].screen, heap);
        md_array_free(thread[t].near_probe, heap);
    }
    md_free(heap, off, 2 * ((size_t)count + 1) * sizeof(size_t));
    md_free(heap, piece, count * sizeof(ses_piece_t));
    md_free(heap, thread, num_threads * sizeof(ses_thread_t));
    return ok;
}

bool md_ses_extract(md_ses_t* out, const md_ses_desc_t* desc, md_allocator_i* alloc) {
    MD_ASSERT(out);
    MD_ASSERT(desc);
    MD_ASSERT(alloc);
    MD_ASSERT(desc->probe_radius > 0.0);
    MD_ASSERT(desc->count == 0 || (desc->xyz && desc->radius));
    MD_ASSERT(desc->count < MD_SES_NONE);

    md_memset(out, 0, sizeof(*out));
    out->alloc = alloc;
    out->probe_radius = (float)desc->probe_radius;

    md_allocator_i* heap = md_get_heap_allocator();
    const size_t cap = desc->count;
    const size_t stride = desc->stride ? desc->stride : 3 * sizeof(float);
    float*      xyz    = md_alloc(heap, MD_MAX(cap, 1) * 3 * sizeof(float));
    uint32_t*   source = md_alloc(heap, MD_MAX(cap, 1) * sizeof(uint32_t));
    ses_ball_t* ball   = md_alloc(heap, MD_MAX(cap, 1) * sizeof(ses_ball_t));

    uint32_t count = 0;
    for (size_t k = 0; k < cap; ++k) {
        const uint32_t i = desc->idx ? (uint32_t)desc->idx[k] : (uint32_t)k;
        if (!(desc->radius[i] > 0.0f)) continue;
        const float* p = (const float*)((const char*)desc->xyz + i * stride);
        xyz[3 * count + 0] = p[0];
        xyz[3 * count + 1] = p[1];
        xyz[3 * count + 2] = p[2];
        source[count++] = i;
    }

    bool ok = true;
    if (count) {
        uint64_t num_lost = 0;
        for (uint32_t seed = 0; seed < 4; ++seed) {
            num_lost = 0;
            ok = ses_build(out, &num_lost, ball, xyz, desc->radius, source, count, desc->probe_radius, seed, desc->executor, alloc);
            if (!ok || num_lost == 0) break;
        }
        if (ok && num_lost) MD_LOG_ERROR("SES: %zu arcs have an end without a probe", (size_t)num_lost);
    } else {
        md_array_resize(out->near_off, 1, alloc);
        out->near_off[0] = 0;
    }

    if (ok) {
        for (size_t i = 0; i < out->num_atoms; ++i) out->atom[i] = source[out->atom[i]];
        for (size_t i = 0; i < out->num_arcs; ++i) {
            for (int k = 0; k < 2; ++k) out->arc[i].atom[k] = source[out->arc[i].atom[k]];
        }
        for (size_t i = 0; i < out->num_probes; ++i) {
            for (int k = 0; k < 3; ++k) out->probe[i].atom[k] = source[out->probe[i].atom[k]];
        }
    } else {
        md_ses_free(out);
    }

    md_free(heap, ball,   MD_MAX(cap, 1) * sizeof(ses_ball_t));
    md_free(heap, source, MD_MAX(cap, 1) * sizeof(uint32_t));
    md_free(heap, xyz,    MD_MAX(cap, 1) * 3 * sizeof(float));
    return ok;
}

void md_ses_free(md_ses_t* ses) {
    MD_ASSERT(ses);
    if (ses->alloc) {
        md_array_free(ses->atom, ses->alloc);
        md_array_free(ses->arc, ses->alloc);
        md_array_free(ses->probe, ses->alloc);
        md_array_free(ses->near_off, ses->alloc);
        md_array_free(ses->near_probe, ses->alloc);
    }
    md_memset(ses, 0, sizeof(*ses));
}

// ### AS PARTS OF SPHERES AND SADDLES ###

static inline const float* desc_xyz(const md_ses_desc_t* desc, uint32_t i) {
    return (const float*)((const char*)desc->xyz + i * (desc->stride ? desc->stride : 3 * sizeof(float)));
}

static inline dvec_t dv_from(const float* p) { return (dvec_t){p[0], p[1], p[2]}; }
static inline md_float4_t f4_from(dvec_t v, double w) { return md_float4_set((float)v.x, (float)v.y, (float)v.z, (float)w); }

// The caps of a hollow: what lies beyond the three planes through its center and two of the atoms, which are as long as the sine of the angle
// between those two, and what is inside of the probes near it
static void hollow_caps(md_array(md_float4_t)* caps, const md_ses_t* ses, size_t i, const md_ses_desc_t* desc, md_allocator_i* alloc) {
    const md_ses_probe_t* p = &ses->probe[i];
    const dvec_t c = dv_from(p->pos.elem);
    const double r = ses->probe_radius;
    dvec_t d[3];
    for (int k = 0; k < 3; ++k) {
        d[k] = dv_sub(dv_from(desc_xyz(desc, p->atom[k])), c);
        d[k] = dv_mul(d[k], 1.0 / dv_len(d[k]));
    }
    // The atoms are clockwise along the directions to them. Out of the surface is the other way, to the center
    for (int k = 0; k < 3; ++k) md_array_push(*caps, f4_from(dv_cross(d[(k + 2) % 3], d[(k + 1) % 3]), 0.0), alloc);
    for (uint32_t n = ses->near_off[i]; n < ses->near_off[i + 1]; ++n) {
        const dvec_t v = dv_sub(dv_from(ses->probe[ses->near_probe[n]].pos.elem), c);
        const double l = dv_len(v);
        if (l > 0.0 && l < 2.0 * r) md_array_push(*caps, f4_from(dv_mul(v, -1.0 / l), l / (2.0 * r)), alloc);
    }
}

bool md_ses_patches_init(md_ses_patches_t* out, const md_ses_desc_t* desc, md_allocator_i* alloc) {
    MD_ASSERT(out && desc && alloc);
    *out = (md_ses_patches_t){.alloc = alloc, .probe_radius = (float)desc->probe_radius, .spheres = {.alloc = alloc}};
    md_allocator_i* heap = md_get_heap_allocator();
    md_ses_t ses;
    if (!md_ses_extract(&ses, desc, heap)) return false;
    if (ses.num_atoms == 0) {
        md_ses_free(&ses);
        return true;
    }

    // The point of an atom in some direction is of the surface if a probe can touch it there: if its center is then outside of all other
    // spheres about atoms on which centers of it are. So what is cut is as it is for the union of those, which are larger by the probe
    uint32_t points = 0;
    for (size_t k = 0; k < desc->count; ++k) points = MD_MAX(points, desc->idx ? (uint32_t)desc->idx[k] + 1 : (uint32_t)k + 1);
    md_float4_t* large = md_alloc(heap, points * sizeof(md_float4_t));
    uint32_t*    place = md_alloc(heap, points * sizeof(uint32_t));     // Of an atom: in the union, then among the spheres
    md_memset(large, 0, points * sizeof(md_float4_t));
    md_memset(place, 0xFF, points * sizeof(uint32_t));
    for (size_t k = 0; k < desc->count; ++k) {
        const uint32_t i = desc->idx ? (uint32_t)desc->idx[k] : (uint32_t)k;
        if (desc->radius[i] > 0.0f) large[i] = f4_from(dv_from(desc_xyz(desc, i)), desc->radius[i] + desc->probe_radius);
    }
    md_sphere_union_t u;
    md_sphere_union_init(&u, large, points, heap);
    for (uint32_t i = 0; i < u.count; ++i) place[u.index[i]] = i;

    md_sphere_union_t* s = &out->spheres;
    const size_t count = ses.num_atoms + ses.num_probes;
    md_array_resize(s->sphere, count, alloc);
    md_array_resize(s->index, count + 3 * ses.num_probes, alloc);
    md_array_resize(s->cap_offset, count + 1, alloc);
    s->bounds_min = (md_float3_t){ FLT_MAX,  FLT_MAX,  FLT_MAX};
    s->bounds_max = (md_float3_t){-FLT_MAX, -FLT_MAX, -FLT_MAX};
    for (size_t i = 0; i < ses.num_atoms; ++i) {
        const uint32_t atom = ses.atom[i], at = place[atom];
        const float* p = desc_xyz(desc, atom), r = desc->radius[atom];
        s->sphere[i]     = md_float4_set(p[0], p[1], p[2], r);
        s->index[i]      = atom;
        s->cap_offset[i] = (uint32_t)md_array_size(s->cap);
        if (at != MD_SES_NONE) {
            md_array_push_array(s->cap, u.cap + u.cap_offset[at], u.cap_offset[at + 1] - u.cap_offset[at], alloc);
        } else {
            // By less than the radii are varied it is not in the union at all: then nothing of it is seen
            md_array_push(s->cap, md_float4_set(0.0f, 0.0f, 0.0f, -1.0f), alloc);
        }
        place[atom] = (uint32_t)i;
        for (int k = 0; k < 3; ++k) {
            s->bounds_min.elem[k] = MD_MIN(s->bounds_min.elem[k], p[k] - r);
            s->bounds_max.elem[k] = MD_MAX(s->bounds_max.elem[k], p[k] + r);
        }
    }
    for (size_t i = 0; i < ses.num_probes; ++i) {
        const md_ses_probe_t* p = &ses.probe[i];
        const size_t at = ses.num_atoms + i, three = count + 3 * i;
        s->sphere[at]     = md_float4_set(p->pos.x, p->pos.y, p->pos.z, -ses.probe_radius);
        s->index[at]      = (uint32_t)three;
        s->cap_offset[at] = (uint32_t)md_array_size(s->cap);
        for (int k = 0; k < 3; ++k) s->index[three + k] = place[p->atom[k]];
        hollow_caps(&s->cap, &ses, i, desc, alloc);
    }
    s->cap_offset[count] = (uint32_t)md_array_size(s->cap);
    s->count       = (uint32_t)count;
    s->index_count = (uint32_t)md_array_size(s->index);
    s->cap_count   = (uint32_t)md_array_size(s->cap);

    md_array_resize(out->saddle, ses.num_arcs, alloc);
    out->num_saddles = ses.num_arcs;
    for (size_t i = 0; i < ses.num_arcs; ++i) {
        const md_ses_arc_t* a = &ses.arc[i];
        for (int k = 0; k < 2; ++k) {
            out->saddle[i].sphere[k] = place[a->atom[k]];
            out->saddle[i].probe[k]  = a->probe[k] == MD_SES_NONE ? MD_SES_NONE : (uint32_t)ses.num_atoms + a->probe[k];
        }
    }

    md_sphere_union_free(&u);
    md_free(heap, place, points * sizeof(uint32_t));
    md_free(heap, large, points * sizeof(md_float4_t));
    md_ses_free(&ses);
    return true;
}

void md_ses_patches_free(md_ses_patches_t* p) {
    MD_ASSERT(p);
    if (p->alloc) {
        md_sphere_union_free(&p->spheres);
        md_array_free(p->saddle, p->alloc);
    }
    *p = (md_ses_patches_t){0};
}

// How many steps of a turn are to be taken on a circle for no more than an error between it and the chords
static int steps_of(double angle, double radius, double error) {
    const double most = 2.0 * acos(MD_CLAMP(1.0 - error / MD_MAX(radius, error), 0.0, 1.0));
    return MD_CLAMP((int)ceil(angle / most), 1, 64);
}

static inline dvec_t dv_turned(dvec_t e, dvec_t f, double angle) { return dv_madd(dv_mul(e, cos(angle)), f, sin(angle)); }

void md_ses_saddles_mesh(md_ses_mesh_t* out, const md_ses_patches_t* patches, double max_error, md_allocator_i* alloc) {
    MD_ASSERT(out && patches && alloc);
    MD_ASSERT(max_error > 0.0);
    *out = (md_ses_mesh_t){.alloc = alloc};
    const double rp = patches->probe_radius;
    for (size_t i = 0; i < patches->num_saddles; ++i) {
        const md_ses_saddle_t* s = &patches->saddle[i];
        const md_float4_t sa = patches->spheres.sphere[s->sphere[0]], sb = patches->spheres.sphere[s->sphere[1]];
        const dvec_t a = dv_from(sa.elem), b = dv_from(sb.elem);
        const double ra = sa.w + rp, rb = sb.w + rp;
        dvec_t u = dv_sub(b, a);
        const double l = dv_len(u), h = 0.5 * (l + (ra - rb) * (ra + rb) / l), R2 = (ra - h) * (ra + h);
        if (!(l > 0.0) || !(R2 > 0.0)) continue;
        u = dv_mul(u, 1.0 / l);
        const double R = sqrt(R2);
        const dvec_t c = dv_madd(a, u, h);

        // From where the arc begins counter clockwise about the axis, to where it ends
        dvec_t e = dv_cross(u, fabs(u.x) < 0.7 ? (dvec_t){1, 0, 0} : (dvec_t){0, 1, 0});
        double turn = 2.0 * SES_PI;
        if (s->probe[0] != MD_SES_NONE) {
            e = dv_sub(dv_from(patches->spheres.sphere[s->probe[0]].elem), c);
            e = dv_madd(e, u, -dv_dot(e, u));
            dvec_t to = dv_sub(dv_from(patches->spheres.sphere[s->probe[1]].elem), c);
            to = dv_madd(to, u, -dv_dot(to, u));
            turn = atan2(dv_dot(dv_cross(e, to), u), dv_dot(e, to));
            if (turn < 0.0) turn = turn > -1.0e-4 ? 0.0 : turn + 2.0 * SES_PI;
        }
        e = dv_mul(e, 1.0 / dv_len(e));
        const dvec_t f = dv_cross(u, e);

        // Around the tube: from the first atom to the second as seen from its center, as the angle from toward the axis, but not past the axis
        double from = -atan2(h, R), to = atan2(l - h, R);
        const double axis = R < rp ? acos(R / rp) : 0.0;
        for (int part = 0; part < (R < rp ? 2 : 1); ++part) {
            const double beg = R < rp && part ? MD_MAX(from, axis) : from, end = R < rp && !part ? MD_MIN(to, -axis) : to;
            if (beg >= end) continue;
            const double widest = MD_MAX(R - rp * cos(MD_MAX(fabs(beg), fabs(end))), 0.0);
            // Of the error both directions have a half
            const int nt = steps_of(turn, widest, 0.5 * max_error), np = steps_of(end - beg, rp, 0.5 * max_error);
            const uint32_t first = (uint32_t)(md_array_size(out->position) / 3);
            for (int t = 0; t <= nt; ++t) {
                const dvec_t away = dv_turned(e, f, turn * t / nt), center = dv_madd(c, away, R);
                for (int p = 0; p <= np; ++p) {
                    const double angle = beg + (end - beg) * p / np;
                    const dvec_t n = dv_madd(dv_mul(away, cos(angle)), u, -sin(angle)), x = dv_madd(center, n, -rp);
                    const float xyz[3] = {(float)x.x, (float)x.y, (float)x.z}, nrm[3] = {(float)n.x, (float)n.y, (float)n.z};
                    md_array_push_array(out->position, xyz, 3, alloc);
                    md_array_push_array(out->normal, nrm, 3, alloc);
                }
            }
            for (int t = 0; t < nt; ++t) for (int p = 0; p < np; ++p) {
                const uint32_t v = first + (uint32_t)(t * (np + 1) + p), w = v + (uint32_t)np + 1;
                const uint32_t six[6] = {v, w, w + 1, v, w + 1, v + 1};
                const uint32_t of[2] = {(uint32_t)i, (uint32_t)i};
                const float middle = (float)((beg + (end - beg) * (p + 0.5) / np - from) / (to - from)), along[2] = {middle, middle};
                md_array_push_array(out->index, six, 6, alloc);
                md_array_push_array(out->saddle, of, 2, alloc);
                md_array_push_array(out->along, along, 2, alloc);
            }
        }
    }
    out->num_vertices  = md_array_size(out->position) / 3;
    out->num_triangles = md_array_size(out->index) / 3;
}

void md_ses_mesh_free(md_ses_mesh_t* m) {
    MD_ASSERT(m);
    if (m->alloc) {
        md_array_free(m->position, m->alloc);
        md_array_free(m->normal, m->alloc);
        md_array_free(m->index, m->alloc);
        md_array_free(m->saddle, m->alloc);
        md_array_free(m->along, m->alloc);
    }
    *m = (md_ses_mesh_t){0};
}
