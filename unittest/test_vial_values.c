// The values VIAL's functions give. The others of its tests check mostly that a script compiles, to which types, and that
// ways of evaluating it agree with each other; here it is that the numbers are the right ones.

#include "utest.h"

#include "vial_test_systems.h"

#include <md_vial.h>
#include <vial/vial_internal.h>
#include <vial/interp.h>
#include <vial/ir.h>

#include <md_element.h>
#include <core/md_arena_allocator.h>
#include <core/md_common.h>
#include <core/md_str.h>

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// ### AGAINST NUMPY ###

#define MAX_VALUES 36

typedef struct vial_value_case_t {
    const char* script;     // Binds x
    char        kind;       // 'f', 'i' or 'b'
    uint8_t     ndim;
    uint32_t    dims[3];
    double      values[MAX_VALUES];
} vial_value_case_t;

#include "vial_values.inl"

static double value_at(const vial_val_t* v, size_t i) {
    switch (v->dtype) {
    case VIAL_DT_FLOAT:   return ((const float*)v->data)[i];
    case VIAL_DT_FLOAT64: return ((const double*)v->data)[i];
    case VIAL_DT_INT:     return ((const int32_t*)v->data)[i];
    case VIAL_DT_BOOL:    return ((const uint8_t*)v->data)[i];
    default:              return 0.0;
    }
}

// What reads a value goes by the type it was given, so a value of another dtype than its type's is a wrong one: NULL
static const vial_val_t* of_its_type(const vial_ir_t* ir, vial_ssa_t id, const vial_val_t* v) {
    if (!v || v->dtype == ir->values[id].type.dtype) return v;
    printf("  the type has dtype %d and the value %d\n", (int)ir->values[id].type.dtype, (int)v->dtype);
    return NULL;
}

// The value the script binds to x, evaluated on its own
static const vial_val_t* evaluate_x(vial_interp_t* in, const char* script, md_allocator_i* alloc) {
    md_vial_program_t* prog = md_vial_compile(md_str_from_cstr(script), NULL, alloc);
    const md_vial_diagnostic_t* diags;
    const size_t num_diags = md_vial_diagnostics(prog, &diags);
    const vial_ir_t* ir = md_vial__run_ir(prog);
    if (ir && vial_interp_init(in, ir, NULL, NULL, alloc) && vial_interp_static(in)) {
        for (size_t i = 0; i < md_array_size(ir->outputs); ++i) {
            if (md_str_eq_cstr(ir->outputs[i].name, "x")) return of_its_type(ir, ir->outputs[i].value, vial_interp_value(in, ir->outputs[i].value));
        }
    }
    for (size_t i = 0; i < num_diags; ++i) printf("  %.5s %.*s\n", diags[i].code, (int)diags[i].message.len, diags[i].message.ptr);
    if (ir && in->failed) printf("  %s %s\n", in->error.code, in->error.message);
    return NULL;
}

static bool matches(const vial_val_t* v, const vial_value_case_t* c) {
    const bool is_float = v->dtype == VIAL_DT_FLOAT || v->dtype == VIAL_DT_FLOAT64;
    const char kind = is_float ? 'f' : v->dtype == VIAL_DT_INT ? 'i' : v->dtype == VIAL_DT_BOOL ? 'b' : '?';
    if (kind != c->kind || v->ndim != c->ndim) return false;
    for (uint8_t d = 0; d < c->ndim; ++d) if (v->dims[d] != c->dims[d]) return false;

    // To the precision of a float, of the largest value there is: an entry may be what is left of a difference
    const size_t n = vial_val_count(v);
    double max = 1.0;
    for (size_t i = 0; i < n; ++i) max = MD_MAX(max, fabs(c->values[i]));
    for (size_t i = 0; i < n; ++i) {
        if (vial_val_is_missing(v, i)) return false;
        const double error = fabs(value_at(v, i) - c->values[i]);
        if (!(error <= (is_float ? 2.0e-6 * max : 0.0))) return false;
    }
    return true;
}

UTEST(vial_values, numpy) {
    char script[2048];
    for (size_t i = 0; i < MD_COUNTOF(vial_value_cases); ++i) {
        const vial_value_case_t* c = &vial_value_cases[i];
        md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
        snprintf(script, sizeof(script), "%s%s", vial_values_prelude, c->script);
        vial_interp_t in = {0};
        const vial_val_t* v = evaluate_x(&in, script, alloc);
        const bool ok = v && matches(v, c);
        EXPECT_TRUE(ok);
        if (!ok) {
            char buf[1024] = "nothing";
            if (v) vial_val_print(buf, sizeof(buf), v, MAX_VALUES);
            printf("  %s  gives %s\n  and NumPy", c->script, buf);
            size_t n = 1;
            for (uint8_t d = 0; d < c->ndim; ++d) n *= c->dims[d];
            for (size_t k = 0; k < n; ++k) printf(" %g", c->values[k]);
            printf("\n");
        }
        md_arena_allocator_destroy(alloc);
    }
}

// The same with its floats in 64 bits: time() is, and stays so beside a bare number. What works in 32 bits must say so
UTEST(vial_values, numpy_in_64_bits) {
    const md_system_t* sys = vial_test_system('P');
    const md_system_state_t* st = vial_test_state('P');
    ASSERT_TRUE(sys && st);
    char prelude[4096];
    size_t len = (size_t)snprintf(prelude, sizeof(prelude), "o = time() / 1 ps\n");
    for (const char* p = vial_values_prelude; *p;) {
        const size_t digits = strspn(p, "0123456789.");
        const bool is_float = digits && memchr(p, '.', digits);
        const int n = (int)MD_MAX(digits, 1);
        const bool negative = is_float && prelude[len - 1] == '-';
        len -= negative;
        len += (size_t)snprintf(prelude + len, sizeof(prelude) - len, is_float ? (negative ? "(o - %.*s)" : "(o + %.*s)") : "%.*s", n, p);
        ASSERT_LT(len, sizeof(prelude));
        p += n;
    }

    const vial_frame_t frame = {.xyz = (const float*)st->xyz, .num_atoms = st->num_atoms, .cell = st->unitcell};     // at time 0
    size_t tested = 0, unpublished = 0, in_64_bits = 0;
    char script[8192];
    for (size_t i = 0; i < MD_COUNTOF(vial_value_cases); ++i) {
        const vial_value_case_t* c = &vial_value_cases[i];
        md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
        snprintf(script, sizeof(script), "%s%s", prelude, c->script);
        md_vial_program_t* prog = md_vial_compile(md_str_from_cstr(script), &(md_vial_compile_desc_t){.sys = sys}, alloc);
        const md_vial_diagnostic_t* diags;
        if (md_vial_diagnostics(prog, &diags) == 1 && !strncmp(diags[0].code, "W0401", 5)) {    // a length that changes per frame is not published
            unpublished += 1;
            md_vial_program_free(prog);
            md_arena_allocator_destroy(alloc);
            continue;
        }
        const vial_ir_t* ir = md_vial__run_ir(prog);
        vial_sys_t vsys;
        vial_sys_init(&vsys, sys, alloc);
        vial_interp_t in = {0};
        bool ok = ir && vial_interp_init(&in, ir, &vsys, sys, alloc) && vial_interp_static(&in) && vial_interp_frame(&in, &frame);
        EXPECT_TRUE(ok);
        for (size_t k = 0; ok && k < md_array_size(ir->outputs); ++k) {
            if (!md_str_eq_cstr(ir->outputs[k].name, "x")) continue;
            const vial_val_t* v = of_its_type(ir, ir->outputs[k].value, vial_interp_value(&in, ir->outputs[k].value));
            ok = v && matches(v, c);
            EXPECT_TRUE(ok);
            tested += 1;
            in_64_bits += v && v->dtype == VIAL_DT_FLOAT64;
        }
        if (!ok) printf("  %s", c->script);
        vial_interp_free(&in);
        md_vial_program_free(prog);
        md_arena_allocator_destroy(alloc);
    }
    EXPECT_EQ(MD_COUNTOF(vial_value_cases), tested + unpublished);
    EXPECT_LT(unpublished, 5u);
    EXPECT_GT(in_64_bits, 50u);
}

// ### MISSING VALUES ###
// Left out of a reduction, and kept missing by what works elementwise

#define MISSING 1.0e30

UTEST(vial_values, missing) {
    static const char* prelude =
        "v = [3.0, -1.5, 2.25, 0.5, -4.0]\n"
        "w = [1.0, 2.0, -0.5, 4.0, 0.25]\n"
        "u = missing_where(v < 0.0, v)\n"
        "U = missing_where([[True, False, False], [False, True, False]], [[1.0, 2.0, 3.0], [4.0, 5.0, 6.5]])\n"
        "none = missing_where(v < 9.0, v)\n";
    static const struct { const char* script; uint32_t n; double values[10]; } cases[] = {
        {"x = u\n",                             5, {3.0, MISSING, 2.25, 0.5, MISSING}},
        {"x = valid(u)\n",                      5, {1.0, 0.0, 1.0, 1.0, 0.0}},
        {"x = filled(u, -1.0)\n",               5, {3.0, -1.0, 2.25, 0.5, -1.0}},
        {"x = u + w\n",                         5, {4.0, MISSING, 1.75, 4.5, MISSING}},
        {"x = abs(-u)\n",                       5, {3.0, MISSING, 2.25, 0.5, MISSING}},
        {"x = sqrt(u)\n",                       5, {1.7320508, MISSING, 1.5, 0.70710678, MISSING}},
        {"x = clip(u, 1.0, 2.0)\n",             5, {2.0, MISSING, 2.0, 1.0, MISSING}},
        // Of where(), the side that is taken: missing only if that is, or the condition
        {"x = where(valid(u), u, 7.0)\n",       5, {3.0, 7.0, 2.25, 0.5, 7.0}},
        {"x = where(w > 1.5, u, w)\n",          5, {1.0, MISSING, -0.5, 0.5, 0.25}},
        {"x = where(u > 1.0, w, 0.0)\n",        5, {1.0, MISSING, -0.5, 0.0, MISSING}},
        {"x = u[::-1]\n",                       5, {MISSING, 0.5, 2.25, MISSING, 3.0}},
        {"x = u[1]\n",                          1, {MISSING}},
        {"x = concatenate((u[:2], w[:2]))\n",   4, {3.0, MISSING, 1.0, 2.0}},
        {"x = diff(u)\n",                       4, {MISSING, MISSING, -1.75, MISSING}},
        {"x = cumsum(u)\n",                     5, {3.0, MISSING, MISSING, MISSING, MISSING}},
        {"x = sort(u)\n",                       5, {0.5, 2.25, 3.0, MISSING, MISSING}},
        {"x = argsort(u)\n",                    5, {3.0, 2.0, 0.0, 1.0, 4.0}},
        {"x = sum(u)\n",                        1, {5.75}},
        {"x = mean(u)\n",                       1, {1.9166667}},
        {"x = min(u)\n",                        1, {0.5}},
        {"x = max(u)\n",                        1, {3.0}},
        {"x = prod(u)\n",                       1, {3.375}},
        {"x = var(u)\n",                        1, {1.0972222}},
        {"x = std(u)\n",                        1, {1.0474837}},
        {"x = median(u)\n",                     1, {2.25}},
        {"x = percentile(u, 25)\n",             1, {1.375}},
        {"x = argmin(u)\n",                     1, {3.0}},
        {"x = argmax(u)\n",                     1, {0.0}},
        {"x = sum(valid(u))\n",                 1, {3.0}},
        {"x = len(u)\n",                        1, {5.0}},
        {"x = norm(u)\n",                       1, {MISSING}},
        {"x = sum(U, axis=0)\n",                3, {4.0, 2.0, 9.5}},
        {"x = mean(U, axis=1)\n",               2, {2.5, 5.25}},
        {"x = argmin(U, axis=1)\n",             2, {1.0, 0.0}},
        {"x = norm(U, axis=0)\n",               3, {MISSING, MISSING, 7.1589105}},
        {"x = sum(none)\n",                     1, {0.0}},
        {"x = prod(none)\n",                    1, {1.0}},
        {"x = mean(none)\n",                    1, {MISSING}},
        {"x = max(none)\n",                     1, {MISSING}},
        {"x = median(none)\n",                  1, {MISSING}},
        {"x = argmax(none)\n",                  1, {MISSING}},
        {"x = std(none)\n",                     1, {MISSING}},
    };
    char script[1024];
    for (size_t i = 0; i < MD_COUNTOF(cases); ++i) {
        md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
        snprintf(script, sizeof(script), "%s%s", prelude, cases[i].script);
        vial_interp_t in = {0};
        const vial_val_t* v = evaluate_x(&in, script, alloc);
        bool ok = v && vial_val_count(v) == cases[i].n;
        for (size_t k = 0; ok && k < cases[i].n; ++k) {
            const bool missing = cases[i].values[k] == MISSING;
            ok = vial_val_is_missing(v, k) == missing && (missing || fabs(value_at(v, k) - cases[i].values[k]) < 1.0e-6);
        }
        EXPECT_TRUE(ok);
        if (!ok) {
            char buf[256] = "nothing";
            if (v) vial_val_print(buf, sizeof(buf), v, 10);
            printf("  %s  gives %s\n", cases[i].script, buf);
        }
        md_arena_allocator_destroy(alloc);
    }
}

// ### OVER THE FRAMES ###
// Against the same worked out here from the values per frame, which the script publishes beside them

typedef struct frames_t {
    md_allocator_i*          alloc;
    md_vial_program_t*       prog;
    md_vial_eval_t*          eval;
    const md_attributes_t*   attrs;
} frames_t;

static bool frames_run(frames_t* r, const char* src, const md_system_t* sys) {
    r->alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    r->prog = md_vial_compile(md_str_from_cstr(src), &(md_vial_compile_desc_t){.sys = sys, .run = MD_STR_LIT("run")}, r->alloc);
    const md_vial_diagnostic_t* d;
    size_t n = md_vial_diagnostics(r->prog, &d);
    for (size_t i = 0; i < n; ++i) printf("  %.5s %.*s\n", d[i].code, (int)d[i].message.len, d[i].message.ptr);
    r->eval = md_vial_eval_create(r->prog, &(md_vial_eval_desc_t){.sys = sys, .run = MD_STR_LIT("run")}, r->alloc);
    if (!r->eval) return false;
    const bool ok = md_vial_eval_run(r->eval);
    n = md_vial_eval_diagnostics(r->eval, &d);
    for (size_t i = 0; i < n; ++i) printf("  %.5s %.*s\n", d[i].code, (int)d[i].message.len, d[i].message.ptr);
    r->attrs = md_vial_eval_attributes(r->eval);
    return ok;
}

static void frames_end(frames_t* r) {
    md_vial_eval_free(r->eval);
    md_vial_program_free(r->prog);
    md_arena_allocator_destroy(r->alloc);
}

// What the script published under the name, in the unit it did, or NULL when that is not count numbers
static const double* published(const frames_t* r, const char* name, size_t count) {
    char path[64];
    snprintf(path, sizeof(path), "script/%s", name);
    const md_attribute_t* a = md_attributes_find(r->attrs, md_str_from_cstr(path));
    double* v = md_alloc(r->alloc, count * sizeof(double));
    size_t n = 1;
    for (uint32_t i = 0; a && i < a->format.rank; ++i) n *= a->format.shape[i];
    if (!a || n != count || md_attribute_extract_f64(v, count, r->attrs, a, md_attribute_slice_all(), a->unit) != count) {
        printf("  %s: not published as %zu numbers\n", name, count);
        return NULL;
    }
    return v;
}

static bool is_near(double want, double got) {
    const bool ok = fabs(want - got) <= 1.0e-5 * MD_MAX(1.0, fabs(want));
    if (!ok) printf("  %.9g, not %.9g\n", got, want);
    return ok;
}

static int compare_double(const void* a, const void* b) {
    const double x = *(const double*)a, y = *(const double*)b;
    return (x > y) - (x < y);
}

#define EXPECT_PUBLISHED(name, want) do { \
    const double* got_ = published(&r, name, 1); \
    const bool ok_ = got_ && is_near(want, got_[0]); \
    if (!ok_) printf("  of %s\n", name); \
    EXPECT_TRUE(ok_); \
} while (0)

UTEST(vial_values, reductions_over_frames) {
    const md_system_t* sys = vial_test_system('P');
    const size_t F = (size_t)vial_test_run('P');
    ASSERT_TRUE(sys && F > 10);
    frames_t r;
    ASSERT_TRUE(frames_run(&r,
        "ca   = particle(name='CA')\n"
        "d    = distance(ca[0], ca[14])\n"
        "dd   = distance(ca.xyz[1:5], ca[0])\n"
        "s    = sum(d, axis='frame')\n"
        "m    = mean(d, axis='frame')\n"
        "sd   = std(d, axis='frame')\n"
        "va   = var(d, axis='frame')\n"
        "lo   = min(d, axis='frame')\n"
        "hi   = max(d, axis='frame')\n"
        "alo  = argmin(d, axis='frame')\n"
        "ahi  = argmax(d, axis='frame')\n"
        "med  = median(d, axis='frame')\n"
        "p30  = percentile(d, 30, axis='frame')\n"
        "nbig = sum(d > 18.0, axis='frame')\n"
        "some = any(d > 18.0, axis='frame')\n"
        "each = all(d > 18.0, axis='frame')\n"
        "mm   = mean(dd, axis='frame')\n"
        "ma   = mean(dd, axis=(0, 'frame'))\n"
        "sds  = std(dd, axis='frame')\n"
        "C    = covariance(dd, axis='frame')\n"
        "h    = histogram(d, axis='frame', bins=7, range=(16.0, 20.0))\n"
        "hd   = histogram(d, axis='frame', bins=7, range=(16.0, 20.0), density=True)\n"
        "a7   = at(d, frame=7)\n", sys));

    const double* d = published(&r, "d", F);
    const double* dd = published(&r, "dd", 4 * F);
    ASSERT_TRUE(d && dd);
    double sum = 0.0, sq = 0.0, lo = d[0], hi = d[0];
    size_t alo = 0, ahi = 0, nbig = 0;
    for (size_t f = 0; f < F; ++f) {
        sum += d[f];
        if (d[f] < lo) { lo = d[f]; alo = f; }
        if (d[f] > hi) { hi = d[f]; ahi = f; }
        nbig += d[f] > 18.0;
    }
    const double mean = sum / F;
    for (size_t f = 0; f < F; ++f) sq += (d[f] - mean) * (d[f] - mean);
    EXPECT_PUBLISHED("s", sum);
    EXPECT_PUBLISHED("m", mean);
    EXPECT_PUBLISHED("va", sq / F);
    EXPECT_PUBLISHED("sd", sqrt(sq / F));
    EXPECT_PUBLISHED("lo", lo);
    EXPECT_PUBLISHED("hi", hi);
    EXPECT_PUBLISHED("alo", (double)alo);
    EXPECT_PUBLISHED("ahi", (double)ahi);
    EXPECT_PUBLISHED("nbig", (double)nbig);
    EXPECT_TRUE(0 < nbig && nbig < F);
    EXPECT_PUBLISHED("some", 1.0);
    EXPECT_PUBLISHED("each", 0.0);
    EXPECT_PUBLISHED("a7", d[7]);

    double* sorted = md_alloc(r.alloc, F * sizeof(double));
    md_memcpy(sorted, d, F * sizeof(double));
    qsort(sorted, F, sizeof(double), compare_double);
    const double at30 = 0.3 * (double)(F - 1);
    const size_t i30 = (size_t)at30;
    EXPECT_PUBLISHED("p30", sorted[i30] + (at30 - (double)i30) * (sorted[i30 + 1] - sorted[i30]));
    EXPECT_PUBLISHED("med", 0.5 * (sorted[(F - 1) / 2] + sorted[F / 2]));

    // Of an array: per element, or over both; and how the elements vary together, over F - 1 as NumPy's cov
    const double* mm = published(&r, "mm", 4);
    const double* sds = published(&r, "sds", 4);
    const double* C = published(&r, "C", 16);
    ASSERT_TRUE(mm && sds && C);
    double means[4] = {0}, all = 0.0;
    for (size_t f = 0; f < F; ++f) for (int i = 0; i < 4; ++i) means[i] += dd[4 * f + i] / F;
    for (int i = 0; i < 4; ++i) {
        all += means[i] / 4.0;
        EXPECT_TRUE(is_near(means[i], mm[i]));
        for (int j = 0; j < 4; ++j) {
            double c = 0.0;
            for (size_t f = 0; f < F; ++f) c += (dd[4 * f + i] - means[i]) * (dd[4 * f + j] - means[j]);
            EXPECT_TRUE(is_near(c / (F - 1), C[4 * i + j]));
            if (i == j) EXPECT_TRUE(is_near(sqrt(c / F), sds[i]));
        }
    }
    EXPECT_PUBLISHED("ma", all);

    const double* h = published(&r, "h", 7);
    const double* hd = published(&r, "hd", 7);
    ASSERT_TRUE(h && hd);
    double counts[7] = {0}, inside = 0.0;
    for (size_t f = 0; f < F; ++f) {
        if (d[f] < 16.0 || d[f] >= 20.0) continue;
        counts[(int)((d[f] - 16.0) / 4.0 * 7.0)] += 1.0;
        inside += 1.0;
    }
    EXPECT_TRUE(0.0 < inside && inside < (double)F);    // some of it is out of the range
    for (int i = 0; i < 7; ++i) {
        EXPECT_EQ(counts[i], h[i]);
        EXPECT_TRUE(is_near(counts[i] / inside / (4.0 / 7.0), hd[i]));
    }
    frames_end(&r);
}

// By the shorter way round, in degrees
static double turn(double from, double to) {
    return remainder(to - from, 360.0);
}

// The mean and the spread of angles are those of directions, and a change of one goes the shorter way round
UTEST(vial_values, angles_over_frames) {
    const md_system_t* sys = vial_test_system('P');
    const size_t F = (size_t)vial_test_run('P');
    ASSERT_TRUE(sys && F > 10);
    frames_t r;
    ASSERT_TRUE(frames_run(&r,
        "bb   = backbone_angles(residue)\n"
        "om   = bb[5, 2]\n"         // about the peptide bond, so near 180 and -180
        "psi  = bb[1:9, 1]\n"
        "m    = mean(om, axis='frame')\n"
        "sd   = std(om, axis='frame')\n"
        "va   = var(om, axis='frame')\n"
        "mpsi = mean(psi)\n"
        "spsi = std(psi)\n"
        "t    = time()\n"
        "sm   = smooth(om, 5)\n"
        "dt   = derivative(om)\n"
        "gap  = missing_where(frame() == 4, om)\n"
        "dgap = derivative(gap)\n", sys));
    const double* om = published(&r, "om", F);
    const double* psi = published(&r, "psi", 8 * F);
    const double* mpsi = published(&r, "mpsi", F);
    const double* spsi = published(&r, "spsi", F);
    ASSERT_TRUE(om && psi && mpsi && spsi);
    const double rad = 3.14159265358979323846 / 180.0;
    double s = 0.0, c = 0.0, lo = 0.0, hi = 0.0;
    for (size_t f = 0; f < F; ++f) {
        s += sin(om[f] * rad) / F;
        c += cos(om[f] * rad) / F;
        lo = MD_MIN(lo, om[f]);
        hi = MD_MAX(hi, om[f]);
    }
    EXPECT_TRUE(lo < -150.0 && hi > 150.0);     // on both sides, where an arithmetic mean is far off
    const double sd = sqrt(-2.0 * log(sqrt(s * s + c * c))) / rad;
    EXPECT_PUBLISHED("m", atan2(s, c) / rad);
    EXPECT_PUBLISHED("sd", sd);
    EXPECT_PUBLISHED("va", sd * sd);
    for (size_t f = 0; f < F; ++f) {
        s = c = 0.0;
        for (int i = 0; i < 8; ++i) {
            s += sin(psi[8 * f + i] * rad) / 8.0;
            c += cos(psi[8 * f + i] * rad) / 8.0;
        }
        EXPECT_NEAR(atan2(s, c) / rad, mpsi[f], 1.0e-3);
        EXPECT_NEAR(sqrt(-2.0 * log(sqrt(s * s + c * c))) / rad, spsi[f], 1.0e-3);
    }

    const double* t = published(&r, "t", F);
    const double* sm = published(&r, "sm", F);
    const double* dt = published(&r, "dt", F);
    const double* dgap = published(&r, "dgap", F);
    ASSERT_TRUE(t && sm && dt && dgap);
    size_t crossings = 0;
    for (size_t f = 0; f < F; ++f) {
        const size_t w = MD_MIN(MD_MIN(f, F - 1 - f), 2);
        s = c = 0.0;
        for (size_t g = f - w; g <= f + w; ++g) {
            s += sin(om[g] * rad);
            c += cos(om[g] * rad);
        }
        EXPECT_NEAR(0.0, turn(atan2(s, c) / rad, sm[f]), 1.0e-3);
        EXPECT_TRUE(-180.0 < sm[f] && sm[f] <= 180.0);
        EXPECT_GT(fabs(sm[f]), 120.0);

        const size_t a = f ? f - 1 : 0, b = f + 1 < F ? f + 1 : f;
        crossings += fabs(om[b] - om[a]) > 180.0;
        EXPECT_NEAR((turn(om[a], om[f]) + turn(om[f], om[b])) / (t[b] - t[a]), dt[f], 1.0e-3);
    }
    EXPECT_GT(crossings, 0u);
    // Without the frame between them, straight from the one before to the one after
    EXPECT_NEAR(turn(om[3], om[5]) / (t[5] - t[3]), dgap[4], 1.0e-3);
    frames_end(&r);
}

// Angles that point in opposite directions have no mean direction, nor a spread
UTEST(vial_values, opposite_angles) {
    static const char* prelude =
        "def turned(p):\n"
        "    return dihedral([1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], p)\n"
        "a = turned([1.0, 0.0, 1.0])\n"        // 0
        "b = turned([-1.0, 0.0, 1.0])\n"       // 180
        "c = turned([0.6, 0.8, 1.0])\n"        // 53.13, either way
        "d = turned([-0.6, -0.8, 1.0])\n";     // and its opposite
    static const struct { const char* script; double value; } cases[] = {
        {"x = a\n",                     0.0},
        {"x = b\n",                     180.0},
        {"x = mean([a, b])\n",          MISSING},
        {"x = std([a, b])\n",           MISSING},
        {"x = var([a, b])\n",           MISSING},
        {"x = mean([c, d])\n",          MISSING},
        {"x = mean([a, a, b])\n",       0.0},
        {"x = mean([a, b, b])\n",       180.0},
        {"x = std([a, a])\n",           0.0},
        {"x = abs(mean([a, c]))\n",     26.565051},
    };
    char script[1024];
    for (size_t i = 0; i < MD_COUNTOF(cases); ++i) {
        md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
        snprintf(script, sizeof(script), "%s%s", prelude, cases[i].script);
        vial_interp_t in = {0};
        const vial_val_t* v = evaluate_x(&in, script, alloc);
        const bool missing = cases[i].value == MISSING;
        const bool ok = v && vial_val_count(v) == 1 && vial_val_is_missing(v, 0) == missing && (missing || fabs(value_at(v, 0) - cases[i].value) < 1.0e-4);
        EXPECT_TRUE(ok);
        if (!ok) {
            char buf[64] = "nothing";
            if (v) vial_val_print(buf, sizeof(buf), v, 1);
            printf("  %s  gives %s\n", cases[i].script, buf);
        }
        md_arena_allocator_destroy(alloc);
    }

    // As the summary of a population does
    float mean[2], var[2], ext[4];
    const vial_summary_t sum = {.mean = mean, .var = var, .ext = ext, .period_beg = -180.0f, .period_end = 180.0f};
    vial_summarize(&sum, 0, (const float[]){0.0f, -180.0f}, 2);
    vial_summarize(&sum, 1, (const float[]){170.0f, -170.0f}, 2);
    EXPECT_TRUE(isnan(mean[0]));
    EXPECT_NEAR(-180.0f, mean[1], 1.0e-3f);
}

// What keeps the frames: from the frames around each, or from those before it
UTEST(vial_values, series) {
    const md_system_t* sys = vial_test_system('P');
    const size_t F = (size_t)vial_test_run('P');
    ASSERT_TRUE(sys && F > 10);
    frames_t r;
    ASSERT_TRUE(frames_run(&r,
        "ca   = particle(name='CA')\n"
        "d    = distance(ca[0], ca[14])\n"
        "dd   = distance(ca.xyz[1:4], ca[0])\n"
        "t    = time()\n"
        "f    = frame()\n"
        "dt   = derivative(d)\n"
        "ddt  = derivative(dd)\n"
        "sm   = smooth(d, 5)\n"
        "ac   = autocorrelation(d, 12)\n"
        "aca  = autocorrelation(dd, 3)\n"
        "acc  = cumulative(d)\n"
        "top  = cumulative(d, op='max')\n"
        "bot  = cumulative(d, op='min')\n"
        "ew   = ema(d, 0.25)\n"
        "n    = sum(dd < 7.0)\n"       // ints
        "smn  = smooth(n, 3)\n"
        "dtn  = derivative(n)\n"
        "smt  = smooth(t, 3)\n"        // and 64 bits
        "dtt  = derivative(t)\n"
        "p3   = filled(previous(d, 3), -1.0)\n", sys));
    const double* d = published(&r, "d", F);
    const double* dd = published(&r, "dd", 3 * F);
    const double* t = published(&r, "t", F);
    const double* fr = published(&r, "f", F);
    const double* dt = published(&r, "dt", F);
    const double* ddt = published(&r, "ddt", 3 * F);
    const double* sm = published(&r, "sm", F);
    const double* acc = published(&r, "acc", F);
    const double* top = published(&r, "top", F);
    const double* bot = published(&r, "bot", F);
    const double* ew = published(&r, "ew", F);
    const double* p3 = published(&r, "p3", F);
    ASSERT_TRUE(d && dd && t && fr && dt && ddt && sm && acc && top && bot && ew && p3);

    const md_attribute_t* times = md_attributes_find(&sys->attributes, MD_STR_LIT("run/time"));
    ASSERT_TRUE(times != NULL);
    double* file_time = md_alloc(r.alloc, F * sizeof(double));
    ASSERT_EQ(F, md_attribute_extract_f64(file_time, F, &sys->attributes, times, md_attribute_slice_all(), times->unit));

    double sum = 0.0, hi = d[0], lo = d[0], e = d[0];
    for (size_t f = 0; f < F; ++f) {
        EXPECT_EQ(file_time[f], t[f]);
        EXPECT_EQ((double)f, fr[f]);
        const size_t a = f ? f - 1 : 0, b = f + 1 < F ? f + 1 : f;
        EXPECT_NEAR((d[b] - d[a]) / (t[b] - t[a]), dt[f], 1.0e-5);
        for (int i = 0; i < 3; ++i) EXPECT_NEAR((dd[3 * b + i] - dd[3 * a + i]) / (t[b] - t[a]), ddt[3 * f + i], 1.0e-5);

        const size_t w = MD_MIN(MD_MIN(f, F - 1 - f), 2);   // the window shrinks at the ends
        double s = 0.0;
        for (size_t g = f - w; g <= f + w; ++g) s += d[g] / (double)(2 * w + 1);
        EXPECT_TRUE(is_near(s, sm[f]));

        sum += d[f];
        hi = MD_MAX(hi, d[f]);
        lo = MD_MIN(lo, d[f]);
        if (f) e += 0.25 * (d[f] - e);
        EXPECT_TRUE(is_near(sum, acc[f]));
        EXPECT_TRUE(is_near(hi, top[f]));
        EXPECT_TRUE(is_near(lo, bot[f]));
        EXPECT_TRUE(is_near(e, ew[f]));
        EXPECT_TRUE(is_near(f < 3 ? -1.0 : d[f - 3], p3[f]));
    }

    const double* n = published(&r, "n", F);
    const double* smn = published(&r, "smn", F);
    const double* dtn = published(&r, "dtn", F);
    const double* smt = published(&r, "smt", F);
    const double* dtt = published(&r, "dtt", F);
    ASSERT_TRUE(n && smn && dtn && smt && dtt);
    size_t changes = 0;
    for (size_t f = 0; f < F; ++f) {
        const size_t a = f ? f - 1 : 0, b = f + 1 < F ? f + 1 : f;
        const bool end = a == f || b == f;
        EXPECT_TRUE(is_near(end ? n[f] : (n[a] + n[f] + n[b]) / 3.0, smn[f]));
        EXPECT_TRUE(is_near((n[b] - n[a]) / (t[b] - t[a]), dtn[f]));
        EXPECT_TRUE(is_near(end ? t[f] : (t[a] + t[f] + t[b]) / 3.0, smt[f]));
        EXPECT_TRUE(is_near(1.0, dtt[f]));
        changes += n[a] != n[b];
    }
    EXPECT_GT(changes, 0u);

    // Autocorrelation, of an array the sum over its elements, each about its own mean
    const double* ac = published(&r, "ac", 13);
    const double* aca = published(&r, "aca", 4);
    ASSERT_TRUE(ac && aca);
    for (int which = 0; which < 2; ++which) {
        const double* x = which ? dd : d;
        const int n = which ? 3 : 1;
        double m[3] = {0}, c0 = 0.0;
        for (size_t f = 0; f < F; ++f) for (int i = 0; i < n; ++i) m[i] += x[n * f + i] / F;
        for (size_t lag = 0; lag < (which ? 4u : 13u); ++lag) {
            double c = 0.0;
            for (size_t f = 0; f + lag < F; ++f) for (int i = 0; i < n; ++i) c += (x[n * f + i] - m[i]) * (x[n * (f + lag) + i] - m[i]);
            c /= (double)(F - lag);
            if (!lag) c0 = c;
            EXPECT_NEAR(c / c0, which ? aca[lag] : ac[lag], 1.0e-4);
        }
    }
    frames_end(&r);
}

// ### OF A SYSTEM ###
// Against the system itself and, for what a selection means, the names in its file

typedef struct on_system_t {
    md_allocator_i*     alloc;
    md_vial_program_t*  prog;
    vial_sys_t          sys;
    vial_interp_t       in;
} on_system_t;

// Everything of the script, on the coordinates the system was loaded with
static bool on_system_start(on_system_t* r, const char* src, char which) {
    memset(r, 0, sizeof(*r));
    const md_system_t* sys = vial_test_system(which);
    const md_system_state_t* st = vial_test_state(which);
    if (!sys || !st) return false;
    r->alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    r->prog = md_vial_compile(md_str_from_cstr(src), &(md_vial_compile_desc_t){.sys = sys}, r->alloc);
    const md_vial_diagnostic_t* d;
    const size_t n = md_vial_diagnostics(r->prog, &d);
    for (size_t i = 0; i < n; ++i) printf("  %.5s %.*s\n", d[i].code, (int)d[i].message.len, d[i].message.ptr);
    const vial_ir_t* ir = md_vial__run_ir(r->prog);
    if (!ir) return false;
    vial_sys_init(&r->sys, sys, r->alloc);
    if (!vial_interp_init(&r->in, ir, &r->sys, sys, r->alloc)) return false;
    const vial_frame_t frame = {.xyz = (const float*)st->xyz, .num_atoms = st->num_atoms, .cell = st->unitcell};
    const bool ok = vial_interp_static(&r->in) && vial_interp_frame(&r->in, &frame);
    if (!ok) printf("  %s %s\n", r->in.error.code, r->in.error.message);
    return ok;
}

static void on_system_end(on_system_t* r) {
    vial_interp_free(&r->in);
    md_vial_program_free(r->prog);
    md_arena_allocator_destroy(r->alloc);
}

// The value bound to the name, NULL when it is not there with that many elements
static const vial_val_t* bound(on_system_t* r, const char* name, size_t count) {
    const vial_ir_t* ir = md_vial__run_ir(r->prog);
    for (size_t i = 0; i < md_array_size(ir->outputs); ++i) {
        if (!md_str_eq_cstr(ir->outputs[i].name, name)) continue;
        const vial_val_t* v = of_its_type(ir, ir->outputs[i].value, vial_interp_value(&r->in, ir->outputs[i].value));
        if (v && vial_val_count(v) == count) return v;
        printf("  %s: %zu elements, not %zu\n", name, v ? vial_val_count(v) : 0, count);
        return NULL;
    }
    printf("  %s is not bound\n", name);
    return NULL;
}

UTEST(vial_values, properties_and_positions) {
    on_system_t r;
    ASSERT_TRUE(on_system_start(&r,
        "p   = particle(chain='C')\n"
        "m   = mass(p)\n"
        "e   = element(p) == 'C'\n"
        "nm  = name(p) == 'N1'\n"
        "pos = p.xyz\n"
        "x   = p.x\n"
        "y   = p.y\n"
        "z   = p.z\n"
        "y2  = p.xyz[:, 1]\n"
        "n   = count(p)\n"
        "nr  = count(residue[0:4])\n"
        "c   = com(p)\n"
        "g   = centroid(p)\n"
        "rg  = gyration(p)\n", 'T'));
    const md_system_t* sys = vial_test_system('T');
    const md_float3_t* xyz = vial_test_state('T')->xyz;

    // Vinblastine, all there is of chain C
    uint32_t beg = 0, end = 0;
    for (size_t i = 0; i < sys->residue.count; ++i) {
        if (!md_str_eq_cstr(md_system_residue_name(sys, i), "VLB")) continue;
        const md_urange_t range = md_system_residue_atom_range(sys, i);
        beg = range.beg;
        end = range.end;
    }
    const size_t N = end - beg;
    ASSERT_EQ(59u, N);
    const vial_val_t* m = bound(&r, "m", N), *e = bound(&r, "e", N), *nm = bound(&r, "nm", N), *pos = bound(&r, "pos", 3 * N);
    const vial_val_t* x = bound(&r, "x", N), *y = bound(&r, "y", N), *z = bound(&r, "z", N), *y2 = bound(&r, "y2", N);
    const vial_val_t* n = bound(&r, "n", 1), *nr = bound(&r, "nr", 4), *c = bound(&r, "c", 3), *g = bound(&r, "g", 3), *rg = bound(&r, "rg", 1);
    ASSERT_TRUE(m && e && nm && pos && x && y && z && y2 && n && nr && c && g && rg);
    EXPECT_EQ((double)N, value_at(n, 0));
    for (size_t i = 0; i < 4; ++i) EXPECT_EQ((double)md_system_residue_atom_count(sys, i), value_at(nr, i));

    double total = 0.0, com[3] = {0}, geom[3] = {0}, num_named = 0.0;
    for (size_t i = 0; i < N; ++i) {
        const md_atomic_number_t elem = md_atom_atomic_number(&sys->atom, beg + i);
        const double mass = md_atomic_number_mass(elem);
        EXPECT_NEAR(mass, value_at(m, i), 1.0e-4);
        EXPECT_EQ(elem == MD_Z_C ? 1.0 : 0.0, value_at(e, i));
        EXPECT_EQ(md_str_eq_cstr(md_atom_name(&sys->atom, beg + i), "N1") ? 1.0 : 0.0, value_at(nm, i));
        num_named += value_at(nm, i);
        EXPECT_EQ(xyz[beg + i].x, value_at(x, i));
        EXPECT_EQ(xyz[beg + i].y, value_at(y, i));
        EXPECT_EQ(xyz[beg + i].y, value_at(y2, i));
        EXPECT_EQ(xyz[beg + i].z, value_at(z, i));
        total += mass;
        for (int k = 0; k < 3; ++k) {
            EXPECT_EQ(xyz[beg + i].elem[k], value_at(pos, 3 * i + k));
            com[k]  += mass * xyz[beg + i].elem[k];
            geom[k] += xyz[beg + i].elem[k] / (double)N;
        }
    }
    EXPECT_EQ(1.0, num_named);
    double spread = 0.0;
    for (int k = 0; k < 3; ++k) {
        com[k] /= total;
        EXPECT_NEAR(com[k], value_at(c, k), 1.0e-3);
        EXPECT_NEAR(geom[k], value_at(g, k), 1.0e-3);
    }
    for (size_t i = 0; i < N; ++i) {
        for (int k = 0; k < 3; ++k) spread += md_atomic_number_mass(md_atom_atomic_number(&sys->atom, beg + i)) * pow(xyz[beg + i].elem[k] - com[k], 2.0);
    }
    EXPECT_NEAR(sqrt(spread / total), value_at(rg, 0), 1.0e-3);
    on_system_end(&r);
}

// A value per group given to each of its particles, and back; where groups overlap, combined as asked
UTEST(vial_values, groups) {
    on_system_t r;
    ASSERT_TRUE(on_system_start(&r,
        "m     = mass(particle)\n"
        "per   = sum(m, by=residue)\n"
        "each  = spread(per, residue)\n"
        "top   = max(m, by=residue)\n"
        "avg   = mean(m, by=residue)\n"
        "mid   = median(m, by=residue)\n"
        "p50   = percentile(m, 50, by=residue)\n"
        "p100  = percentile(m, 100, by=residue)\n"
        "over  = concatenate((residue[0:3], residue[2:5]))\n"
        "vals  = [1.0, 2.0, 3.0, 5.0, 6.0, 7.0]\n"
        "mean3 = spread(vals, over, combine='mean')\n"
        "max3  = spread(vals, over, combine='max')\n"
        "fst3  = spread(vals, over, combine='first')\n", 'P'));
    const md_system_t* sys = vial_test_system('P');
    const size_t N = sys->atom.count, R = sys->residue.count;
    const size_t N5 = md_system_residue_atom_range(sys, 4).end;
    const vial_val_t* per = bound(&r, "per", R), *each = bound(&r, "each", N), *top = bound(&r, "top", R), *avg = bound(&r, "avg", R);
    const vial_val_t* mean3 = bound(&r, "mean3", N5), *max3 = bound(&r, "max3", N5), *fst3 = bound(&r, "fst3", N5);
    const vial_val_t* mid = bound(&r, "mid", R), *p50 = bound(&r, "p50", R), *p100 = bound(&r, "p100", R);
    ASSERT_TRUE(per && each && top && avg && mean3 && max3 && fst3 && mid && p50 && p100);
    for (size_t i = 0; i < R; ++i) {
        const md_urange_t range = md_system_residue_atom_range(sys, i);
        double sum = 0.0, max = 0.0;
        for (uint32_t a = range.beg; a < range.end; ++a) {
            const double mass = md_atomic_number_mass(md_atom_atomic_number(&sys->atom, a));
            sum += mass;
            max = MD_MAX(max, mass);
        }
        EXPECT_NEAR(sum, value_at(per, i), 1.0e-3);
        EXPECT_NEAR(max, value_at(top, i), 1.0e-3);
        EXPECT_NEAR(sum / (range.end - range.beg), value_at(avg, i), 1.0e-3);
        EXPECT_EQ(value_at(mid, i), value_at(p50, i));     // The same percentile of every group
        EXPECT_EQ(value_at(top, i), value_at(p100, i));
        for (uint32_t a = range.beg; a < range.end; ++a) {
            EXPECT_NEAR(sum, value_at(each, a), 1.0e-3);
            if (i >= 5) continue;
            static const double want[5][3] = {{1.0, 1.0, 1.0}, {2.0, 2.0, 2.0}, {4.0, 5.0, 3.0}, {6.0, 6.0, 6.0}, {7.0, 7.0, 7.0}};    // The third is in both
            EXPECT_EQ(want[i][0], value_at(mean3, a));
            EXPECT_EQ(want[i][1], value_at(max3, a));
            EXPECT_EQ(want[i][2], value_at(fst3, a));
        }
    }
    on_system_end(&r);
}

// Whether the set is exactly the particles the test says are in it
typedef bool (*member_t)(const md_system_t* sys, size_t atom);

static bool residue_is_one_of(const md_system_t* sys, size_t atom, const char* names) {
    const md_str_t name = md_system_residue_name(sys, (size_t)md_system_residue_find_by_atom_idx(sys, atom));
    char padded[16];
    snprintf(padded, sizeof(padded), " %.*s ", (int)name.len, name.ptr);
    return strstr(names, padded) != NULL;
}
static bool atom_is_one_of(const md_system_t* sys, size_t atom, const char* names) {
    const md_str_t name = md_atom_name(&sys->atom, atom);
    char padded[16];
    snprintf(padded, sizeof(padded), " %.*s ", (int)name.len, name.ptr);
    return strstr(names, padded) != NULL;
}
static bool in_protein(const md_system_t* sys, size_t i) {
    return residue_is_one_of(sys, i, " ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL ");
}
static bool in_water(const md_system_t* sys, size_t i)     { return residue_is_one_of(sys, i, " HOH "); }
static bool in_backbone(const md_system_t* sys, size_t i)  { return in_protein(sys, i) && atom_is_one_of(sys, i, " N CA C "); }
static bool in_sidechain(const md_system_t* sys, size_t i) { return in_protein(sys, i) && !atom_is_one_of(sys, i, " N CA C O OXT "); }
static bool in_ion(const md_system_t* sys, size_t i)       { return residue_is_one_of(sys, i, " MG "); }     // Of one atom; the sulfates are ligands
static bool in_ligands(const md_system_t* sys, size_t i)   { return residue_is_one_of(sys, i, " GTP GDP VLB "); }
static bool in_all(const md_system_t* sys, size_t i)       { (void)sys; (void)i; return true; }
static bool in_rest(const md_system_t* sys, size_t i)      { return !in_protein(sys, i) && !in_water(sys, i); }

UTEST(vial_values, sets) {
    static const struct { const char* name; member_t is_member; } sets[] = {
        {"pro", in_protein}, {"wat", in_water}, {"bb", in_backbone}, {"sc", in_sidechain}, {"io", in_ion}, {"lig", in_ligands}, {"all_", in_all}, {"rest", in_rest},
        {"rest2", in_rest}, {"sc2", in_sidechain},
    };
    on_system_t r;
    ASSERT_TRUE(on_system_start(&r,
        "pro   = protein\n"
        "wat   = water\n"
        "bb    = backbone\n"
        "sc    = sidechain\n"
        "io    = ion\n"
        "lig   = particle(resname=['GTP', 'GDP', 'VLB'])\n"
        "all_  = system\n"
        "rest  = not (protein or water)\n"
        "rest2 = system and not protein and not water\n"
        "sc2   = protein and not particle(name=['N', 'CA', 'C', 'O', 'OXT'])\n"
        "a, b  = common(residue(chain='A', kind='amino_acid'), residue(chain='B', kind='amino_acid'), match='id')\n"
        "na    = len(a)\n", 'T'));
    const md_system_t* sys = vial_test_system('T');
    for (size_t s = 0; s < MD_COUNTOF(sets); ++s) {
        const vial_val_t* v = bound(&r, sets[s].name, 1);
        ASSERT_TRUE(v && v->sets && v->sets->count == 1);
        size_t num_wrong = 0, num_members = 0;
        uint32_t k = v->sets->offset[0];
        for (size_t i = 0; i < sys->atom.count; ++i) {
            const bool in = k < v->sets->offset[1] && v->sets->idx[k] == i;     // in the order of the particles
            k += in;
            num_members += in;
            num_wrong += in != sets[s].is_member(sys, i);
        }
        if (num_wrong) printf("  %s: %zu particles too many or missing\n", sets[s].name, num_wrong);
        EXPECT_EQ(0u, num_wrong);
        EXPECT_GT(num_members, 0u);
    }

    // The residues of the same id in both chains: paired, in order, and none left out
    const vial_val_t* na = bound(&r, "na", 1);
    ASSERT_TRUE(na != NULL);
    const size_t K = (size_t)value_at(na, 0);
    const vial_val_t* a = bound(&r, "a", K), *b = bound(&r, "b", K);
    ASSERT_TRUE(a && b && a->sets && b->sets);
    int prev = 0;
    for (size_t i = 0; i < K; ++i) {
        const size_t ra = (size_t)md_system_residue_find_by_atom_idx(sys, a->sets->idx[a->sets->offset[i]]);
        const size_t rb = (size_t)md_system_residue_find_by_atom_idx(sys, b->sets->idx[b->sets->offset[i]]);
        EXPECT_LT(ra, rb);
        EXPECT_EQ(md_system_residue_seq_id(sys, ra), md_system_residue_seq_id(sys, rb));
        EXPECT_GT(md_system_residue_seq_id(sys, ra), prev);
        prev = md_system_residue_seq_id(sys, ra);
        EXPECT_EQ(md_system_residue_atom_count(sys, ra), a->sets->offset[i + 1] - a->sets->offset[i]);
    }
    size_t num_both = 0;
    for (size_t i = 0; i < sys->residue.count; ++i) {
        if (!in_protein(sys, md_system_residue_atom_range(sys, i).beg)) continue;
        for (size_t j = i + 1; j < sys->residue.count; ++j) {
            num_both += in_protein(sys, md_system_residue_atom_range(sys, j).beg) && md_system_residue_seq_id(sys, i) == md_system_residue_seq_id(sys, j);
        }
    }
    EXPECT_EQ(num_both, K);
    on_system_end(&r);
}

// The reductions of a matrix of distances are computed without the matrix. A norm over another dimension of the same
// displacements is no matrix of distances, and is left alone
UTEST(vial_values, norm_of_displacements) {
    on_system_t r;
    ASSERT_TRUE(on_system_start(&r,
        "ca  = particle(name='CA').xyz\n"
        "n   = particle(name='N').xyz\n"
        "D   = displacement(ca[:, None], n[1:7])\n"
        "a   = min(norm(displacement(ca[:, None], n[1:7])), axis=1)\n"
        "b   = min(norm(displacement(ca[:, None], n[1:7]), axis=2), axis=1)\n"
        "c   = max(norm(displacement(ca[:, None], n[1:7]), axis=0), axis=1)\n"
        "d   = max(norm(displacement(ca[:, None], n[1:7]), axis=1), axis=0)\n"
        "far = sum(norm(displacement(ca[:, None], n[1:7]), axis=0) < 30.0, axis=1)\n", 'P'));
    enum { N = 15, M = 6 };
    const vial_val_t* D = bound(&r, "D", N * M * 3);
    const vial_val_t* a = bound(&r, "a", N), *b = bound(&r, "b", N), *c = bound(&r, "c", M), *d = bound(&r, "d", 3), *far = bound(&r, "far", M);
    ASSERT_TRUE(D && a && b && c && d && far);
    double over_n[M][3] = {{0}}, over_m[N][3] = {{0}};
    for (int i = 0; i < N; ++i) {
        double best = 1.0e30;
        for (int j = 0; j < M; ++j) {
            double d2 = 0.0;
            for (int k = 0; k < 3; ++k) {
                const double q = value_at(D, (i * M + j) * 3 + k);
                d2 += q * q;
                over_n[j][k] += q * q;
                over_m[i][k] += q * q;
            }
            best = MD_MIN(best, sqrt(d2));
        }
        EXPECT_NEAR(best, value_at(a, i), 1.0e-4);
        EXPECT_NEAR(best, value_at(b, i), 1.0e-4);
    }
    for (int j = 0; j < M; ++j) {
        double most = 0.0, num = 0.0;
        for (int k = 0; k < 3; ++k) {
            most = MD_MAX(most, sqrt(over_n[j][k]));
            num += sqrt(over_n[j][k]) < 30.0;
        }
        EXPECT_NEAR(most, value_at(c, j), 1.0e-4);
        EXPECT_EQ(num, value_at(far, j));
    }
    for (int k = 0; k < 3; ++k) {
        double most = 0.0;
        for (int i = 0; i < N; ++i) most = MD_MAX(most, sqrt(over_m[i][k]));
        EXPECT_NEAR(most, value_at(d, k), 1.0e-4);
    }
    on_system_end(&r);
}
