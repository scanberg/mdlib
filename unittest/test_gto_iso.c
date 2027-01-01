// PROTOTYPE - gridless isosurface extraction for Gaussian orbitals.
//
// The question this file answers: can an orbital isosurface be built directly from the analytic
// function, never manifesting a volume, with a guarantee that no part of the surface is missed?
//
// The pipeline:
//   1. Bound psi over an axis aligned box (four schemes, compared below).
//   2. A lazily built octree: a cell survives only if its bound admits psi = +c or psi = -c.
//      Shells whose contribution over a cell is provably tiny are dropped for the whole subtree,
//      their bound carried down as slack, so deep cells evaluate few shells.
//   3. Surface Nets on the surviving leaves (all at one size h, so no cracks).
//   4. Newton projection onto the true surface with the analytic gradient.
//   5. Tangential relaxation + reprojection.
//   6. Optionally, edges split where the surface strays from them.
//
// The bound is the whole game. Too loose wastes refinement; too tight silently loses surface and
// looks exactly like a correct result. So the tests here are built around catching that:
//   - every bound is fuzzed for containment against point samples,
//   - the sparse Surface Nets mesh must be IDENTICAL to dense Surface Nets over the same lattice
//     (a kept cell set that misses one crossing cell shows up as a count mismatch).
//
// Bound schemes, for psi = sum_s P_s(d) R_s(|d|^2), d = r - centre_s:
//   PRIM  per primitive, exact: x^i e^{-a x^2} factorizes per axis. Loose under cancellation.
//   GROUP per (atom, l) group: sum_n range(x^i y^j z^k over box) * range(R_n over [rho_min, rho_max]).
//         R_n is 1D; its range is exact from precomputed critical intervals, which removes the
//         cancellation between the shells of one atom (radial nodes).
//   T1    psi(c) + sum_d [d psi/dx_d](B) * [-r_d, r_d]          (mean value form)
//   T2    psi(c) + grad psi(c).delta + 1/2 delta^T H(B) delta   (Taylor model, order 2)
//         first order part is exact, only the Hessian enclosure is loose and it scales with r^2.
//   BEST  PRIM n GROUP n T1 n T2
//
// The GPU version (bottom of this file, shaders/gto_iso.slang) runs the shape the CPU experiments
// pointed at on md_gpu: GROUP bound octree down to 4^3 cell bricks, dense corners per brick,
// Surface Nets, projection, relaxation, triangles. gto_iso_gpu.matches_cpu holds it to the double
// precision CPU path on the same lattice.
//
// Environment:
//   GTO_ISO_VALIDATE=1  create the md_gpu device with Vulkan validation
//   GTO_ISO_REPORT=1    also run the scheme comparison and the full mesh pipeline report (~1 min)
//   GTO_ISO_OUT=<dir>   write OBJ meshes and CSV tables there
//   GTO_ISO_FULL=1      report + bigger fuzz counts, finer meshes (h 0.08), all orbitals (slow)
//   GTO_ISO_H=<bohr>    override the pipeline cell size
//   GTO_ISO_ONLY=a,b    run the pipeline for these orbitals only (e.g. amide_homo)
//
// Densities (gto_iso_density.*): SCF, attachment, detachment, difference and transition densities of
// the test files, as products of orbitals (MOs, NTOs); checked against the orbital evaluator, fuzzed
// for containment (both density bounds, with the octree's drop slack) and held to dense Surface Nets.

#include "utest.h"
#include "vlx_test_util.h"
#include "test_executor.h"

#include <md_gto.h>
#include <core/md_grid.h>
#include <core/md_allocator.h>
#include <core/md_array.h>
#include <core/md_os.h>
#include <core/md_vec_math.h>

// To get defines of constants such as M_PI from math
#define _USE_MATH_DEFINES
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <md_gto_iso.c>   // the implementation, internals included

static const char* iso_bound_name[ISO_BOUND_COUNT] = {"prim", "group", "taylor1", "taylor2", "best"};

// ---------------------------------------------------------------------------------------------
// Test utilities
// ---------------------------------------------------------------------------------------------

typedef struct iso_rng_t { uint64_t s; } iso_rng_t;

static inline uint64_t iso_rng_u64(iso_rng_t* r) {
    // splitmix64
    uint64_t z = (r->s += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}
static inline double iso_rng_f64(iso_rng_t* r) { return (double)(iso_rng_u64(r) >> 11) * (1.0 / 9007199254740992.0); }
static inline double iso_rng_range(iso_rng_t* r, double a, double b) { return a + (b - a) * iso_rng_f64(r); }
static inline double iso_rng_normal(iso_rng_t* r) {
    double u1 = fmax(iso_rng_f64(r), 1e-300), u2 = iso_rng_f64(r);
    return sqrt(-2.0 * log(u1)) * cos(6.283185307179586 * u2);
}

static int iso_cmp_double(const void* a, const void* b) {
    const double x = *(const double*)a, y = *(const double*)b;
    return (x > y) - (x < y);
}

static double iso_percentile(double* v, int n, double q) {
    if (n == 0) return NAN;
    qsort(v, n, sizeof(double), iso_cmp_double);
    int i = (int)floor(q * (n - 1) + 0.5);
    return v[i];
}

// ---------------------------------------------------------------------------------------------
// Mesh metrics: topology, triangle quality, deviation from the true surface
// ---------------------------------------------------------------------------------------------

typedef struct iso_metrics_t {
    int    nv, ne, nt;
    int    euler;
    int    components;
    int    boundary_edges;
    int    nonmanifold_edges;
    double min_angle, p1_angle, mean_min_angle, frac_below_20;
    double dev_max, dev_rms;        // at triangle centroids and edge midpoints, units of h
    double vert_res_max;            // units of h
    double orient_ok;               // fraction of triangles whose winding agrees with the field normal
    double dev_where[3];            // where dev_max occurred
    double dev_grad;                // |grad f| there
} iso_metrics_t;

static int iso_uf_find(int* p, int x) { while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; } return x; }

static void iso_mesh_metrics(iso_metrics_t* out, const iso_mesh_t* m, const iso_field_t* f) {
    memset(out, 0, sizeof(*out));
    const int nv = iso_mesh_nv(m), nt = iso_mesh_nt(m);
    out->nv = nv; out->nt = nt;

    iso_map_t edges;
    iso_map_init(&edges, (uint32_t)(nt * 2));
    int* parent = (int*)malloc(sizeof(int) * (nv + 1));
    for (int i = 0; i < nv; ++i) parent[i] = i;
    double* mins = (double*)malloc(sizeof(double) * (nt + 1));
    double dev2 = 0.0;
    long ndev = 0;
    double sum_min = 0.0;
    int below = 0;

    for (int t = 0; t < nt; ++t) {
        const uint32_t* v = m->tri + 3 * t;
        for (int e = 0; e < 3; ++e) {
            uint32_t a = v[e], b = v[(e + 1) % 3];
            if (a > b) { uint32_t x = a; a = b; b = x; }
            const uint64_t key = ((uint64_t)a << 32) | b;
            uint32_t c = 0;
            iso_map_get(&edges, key, &c);
            iso_map_put(&edges, key, c + 1);
            const int ra = iso_uf_find(parent, (int)a), rb = iso_uf_find(parent, (int)b);
            if (ra != rb) parent[ra] = rb;
        }
        // angles
        double mn = 180.0;
        for (int k = 0; k < 3; ++k) {
            const double* p0 = m->pos + 3 * v[k];
            const double* p1 = m->pos + 3 * v[(k + 1) % 3];
            const double* p2 = m->pos + 3 * v[(k + 2) % 3];
            const double u[3] = {p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]};
            const double w[3] = {p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]};
            const double cu = sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
            const double cw = sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
            double ca = (u[0] * w[0] + u[1] * w[1] + u[2] * w[2]) / fmax(cu * cw, 1e-300);
            ca = fmax(-1.0, fmin(1.0, ca));
            mn = fmin(mn, acos(ca) * 180.0 / 3.14159265358979);
        }
        {
            const double* p0 = m->pos + 3 * v[0]; const double* p1 = m->pos + 3 * v[1]; const double* p2 = m->pos + 3 * v[2];
            const double u[3] = {p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]};
            const double w[3] = {p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]};
            const double cr[3] = {u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]};
            double dotn = 0.0;
            if (m->nrm) for (int k = 0; k < 3; ++k) for (int a = 0; a < 3; ++a) dotn += cr[a] * m->nrm[3 * v[k] + a];
            out->orient_ok += dotn > 0.0;
        }
        mins[t] = mn;
        sum_min += mn;
        below += mn < 20.0;
        // deviation at centroid and edge midpoints (first order distance |f|/|grad f|)
        for (int k = 0; k < 4; ++k) {
            double p[3];
            for (int a = 0; a < 3; ++a) {
                p[a] = (k == 3) ? (m->pos[3 * v[0] + a] + m->pos[3 * v[1] + a] + m->pos[3 * v[2] + a]) / 3.0
                                : 0.5 * (m->pos[3 * v[k] + a] + m->pos[3 * v[(k + 1) % 3] + a]);
            }
            double val, g[3];
            iso_eval(f, NULL, 0, p, 1, &val, g, NULL);
            const double gl = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
            double d = fabs(m->sheet * val - m->iso) / fmax(gl, 1e-300) / m->h;
            if (d > 0.25) {
                // the first order distance overestimates where |grad f| is small (near nodes and
                // extrema): walk to the surface in small steps and take the distance travelled
                double q[3] = {p[0], p[1], p[2]}, nn[3];
                const double res = iso_project_point(f, q, m->sheet, m->iso, 0.02 * m->h, 400, nn);
                if (res < 1.0e-3 * m->h) d = fmin(d, sqrt(iso_dist2(p, q)) / m->h);
            }
            if (d > out->dev_max) {
                out->dev_max = d;
                memcpy(out->dev_where, p, sizeof(p));
                out->dev_grad = gl;
            }
            dev2 += d * d;
            ndev++;
        }
    }
    for (uint32_t i = 0; i < edges.cap; ++i) {
        if (!edges.keys[i]) continue;
        out->ne++;
        if (edges.vals[i] == 1) out->boundary_edges++;
        if (edges.vals[i] > 2)  out->nonmanifold_edges++;
    }
    for (int i = 0; i < nv; ++i) if (iso_uf_find(parent, i) == i) out->components++;
    out->euler = out->nv - out->ne + out->nt;
    out->orient_ok = nt ? out->orient_ok / nt : 0.0;
    out->dev_rms = ndev ? sqrt(dev2 / ndev) : 0.0;
    out->min_angle = nt ? iso_percentile(mins, nt, 0.0) : 0.0;
    out->p1_angle = nt ? iso_percentile(mins, nt, 0.01) : 0.0;
    out->mean_min_angle = nt ? sum_min / nt : 0.0;
    out->frac_below_20 = nt ? (double)below / nt : 0.0;
    if (m->res) for (int i = 0; i < nv; ++i) out->vert_res_max = fmax(out->vert_res_max, m->res[i] / m->h);
    free(mins); free(parent);
    iso_map_free(&edges);
}

static void iso_mesh_write_obj(FILE* fp, const iso_mesh_t* m, int vertex_base, const char* group) {
    const int nv = iso_mesh_nv(m), nt = iso_mesh_nt(m);
    fprintf(fp, "g %s\n", group);
    for (int i = 0; i < nv; ++i) fprintf(fp, "v %.6f %.6f %.6f\n", m->pos[3 * i], m->pos[3 * i + 1], m->pos[3 * i + 2]);
    if (m->nrm) for (int i = 0; i < nv; ++i) fprintf(fp, "vn %.5f %.5f %.5f\n", m->nrm[3 * i], m->nrm[3 * i + 1], m->nrm[3 * i + 2]);
    for (int t = 0; t < nt; ++t) {
        const int a = vertex_base + (int)m->tri[3 * t] + 1, b = vertex_base + (int)m->tri[3 * t + 1] + 1, c = vertex_base + (int)m->tri[3 * t + 2] + 1;
        if (m->nrm) fprintf(fp, "f %d//%d %d//%d %d//%d\n", a, a, b, b, c, c);
        else        fprintf(fp, "f %d %d %d\n", a, b, c);
    }
}


// ---------------------------------------------------------------------------------------------
// Test orbitals
// ---------------------------------------------------------------------------------------------

enum { ISO_MO_HOMO = -1, ISO_MO_LUMO = -2, ISO_MO_RANDOM = -3 };

// Loads one orbital of a VeloxChem file as a field. 'which' is an MO index or one of ISO_MO_*.
// ISO_MO_RANDOM: Gaussian random AO coefficients scaled to the HOMO's norm - lots of cancellation.
static bool iso_load(iso_field_t* f, const char* file, int which, const char* name) {
    vlx_test_t t = {0};
    char path[512];
    snprintf(path, sizeof(path), MD_UNITTEST_DATA_DIR "/vlx/%s", file);
    if (!vlx_test_load(&t, md_str_from_cstr(path), MD_MEGABYTES(64))) return false;

    bool ok = false;
    const size_t num_atoms = t.sys.atom.count;
    float* xyz = (float*)malloc(sizeof(float) * 3 * num_atoms);
    md_gto_basis_t basis = {0};
    double* c = NULL;
    if (vlx_test_atom_xyz_bohr(xyz, 3 * num_atoms, &t) != num_atoms) goto done;
    if (!qm_test_basis(&basis, &t)) goto done;

    const size_t num_ao = md_gto_basis_num_ao(&basis);
    c = (double*)calloc(num_ao, sizeof(double));
    const size_t lumo = vlx_test_lumo_idx(&t, MD_STR_LIT("orbital/alpha/occupation"));
    size_t idx = (which >= 0) ? (size_t)which : (which == ISO_MO_LUMO ? lumo : lumo - 1);
    if (qm_test_row(c, num_ao, &t, MD_STR_LIT("orbital/alpha/coefficient"), idx) != num_ao) goto done;

    if (which == ISO_MO_RANDOM) {
        double n0 = 0.0, n1 = 0.0;
        iso_rng_t rng = {12345};
        for (size_t i = 0; i < num_ao; ++i) n0 += c[i] * c[i];
        for (size_t i = 0; i < num_ao; ++i) { c[i] = iso_rng_normal(&rng); n1 += c[i] * c[i]; }
        for (size_t i = 0; i < num_ao; ++i) c[i] *= sqrt(n0 / n1);
    }
    ok = iso_field_init(f, &basis, xyz, num_atoms, c, name);
done:
    free(xyz);
    free(c);
    qm_test_free(&t);
    return ok;
}

typedef struct iso_case_t { const char* file; int which; const char* name; double iso; } iso_case_t;

static const iso_case_t iso_cases[] = {
    {"h2o.h5",   ISO_MO_LUMO,   "h2o_lumo",     0.05},
    {"h2o.h5",   ISO_MO_HOMO,   "h2o_homo",     0.05},
    {"amide.h5", ISO_MO_HOMO,   "amide_homo",   0.05},
    {"amide.h5", ISO_MO_LUMO,   "amide_lumo",   0.05},
    {"amide.h5", 0,             "amide_core",   0.05},
    {"amide.h5", ISO_MO_RANDOM, "amide_random", 0.05},
    {"mol.h5",   ISO_MO_HOMO,   "mol_homo",     0.05},
    {"mol.h5",   ISO_MO_LUMO,   "mol_lumo",     0.05},
};
#define ISO_NUM_CASES (int)(sizeof(iso_cases) / sizeof(iso_cases[0]))

static bool iso_full(void) { const char* e = getenv("GTO_ISO_FULL"); return e && e[0] == '1'; }
static const char* iso_out_dir(void) { return getenv("GTO_ISO_OUT"); }

static FILE* iso_open_out(const char* name, const char* mode) {
    const char* dir = iso_out_dir();
    if (!dir) return NULL;
    char path[1024];
    snprintf(path, sizeof(path), "%s/%s", dir, name);
    return fopen(path, mode);
}

// ---------------------------------------------------------------------------------------------
// The evaluator must agree with mdlib's, and its derivatives with finite differences
// ---------------------------------------------------------------------------------------------

UTEST(gto_iso, point_eval_matches_mdlib) {
    static const int pick[3] = {0, 2, 6};
    for (int ci = 0; ci < 3; ++ci) {
        const iso_case_t* tc = &iso_cases[pick[ci]];
        // reference: mdlib's own float evaluator over the expanded primitives
        vlx_test_t t = {0};
        char path[512];
        snprintf(path, sizeof(path), MD_UNITTEST_DATA_DIR "/vlx/%s", tc->file);
        ASSERT_TRUE(vlx_test_load(&t, md_str_from_cstr(path), MD_MEGABYTES(64)));
        const size_t num_atoms = t.sys.atom.count;
        float* xyz = (float*)malloc(sizeof(float) * 3 * num_atoms);
        ASSERT_EQ(vlx_test_atom_xyz_bohr(xyz, 3 * num_atoms, &t), num_atoms);
        md_gto_basis_t basis = {0};
        ASSERT_TRUE(qm_test_basis(&basis, &t));
        const size_t num_ao = md_gto_basis_num_ao(&basis);
        double* c = (double*)calloc(num_ao, sizeof(double));
        const size_t lumo = vlx_test_lumo_idx(&t, MD_STR_LIT("orbital/alpha/occupation"));
        ASSERT_EQ(qm_test_row(c, num_ao, &t, MD_STR_LIT("orbital/alpha/coefficient"), tc->which == ISO_MO_LUMO ? lumo : lumo - 1), num_ao);

        iso_field_t f;
        ASSERT_TRUE(iso_field_init(&f, &basis, xyz, num_atoms, c, tc->name));

        enum { N = 2000 };
        float* pts = (float*)malloc(sizeof(float) * 3 * N);
        double* ref = (double*)malloc(sizeof(double) * N);
        iso_rng_t rng = {7};
        for (int i = 0; i < N; ++i) {
            for (int a = 0; a < 3; ++a) pts[3 * i + a] = (float)iso_rng_range(&rng, f.atom_min[a] - 3.0, f.atom_max[a] + 3.0);
        }
        for (int i = 0; i < N; ++i) {
            const double p[3] = {pts[3 * i], pts[3 * i + 1], pts[3 * i + 2]};
            ref[i] = qm_test_orbital_at(&basis, xyz, c, p);
        }

        double max_ref = 0.0, max_err = 0.0, max_gerr = 0.0, max_herr = 0.0, max_g = 0.0, max_h = 0.0;
        for (int i = 0; i < N; ++i) {
            const double p[3] = {pts[3 * i], pts[3 * i + 1], pts[3 * i + 2]};
            double v, g[3], h[6];
            iso_eval(&f, NULL, 0, p, 2, &v, g, h);
            max_ref = fmax(max_ref, fabs(ref[i]));
            max_err = fmax(max_err, fabs(v - ref[i]));

            // central differences: gradient from values, Hessian from gradients
            const double e = 1.0e-4;
            for (int a = 0; a < 3; ++a) {
                double pp[3] = {p[0], p[1], p[2]}, pm[3] = {p[0], p[1], p[2]};
                pp[a] += e; pm[a] -= e;
                double vp, vm, gp[3], gm[3];
                iso_eval(&f, NULL, 0, pp, 1, &vp, gp, NULL);
                iso_eval(&f, NULL, 0, pm, 1, &vm, gm, NULL);
                max_g = fmax(max_g, fabs(g[a]));
                max_gerr = fmax(max_gerr, fabs((vp - vm) / (2 * e) - g[a]));
                static const int hi[3][3] = {{0, 3, 4}, {3, 1, 5}, {4, 5, 2}};
                for (int b = 0; b < 3; ++b) {
                    max_h = fmax(max_h, fabs(h[hi[a][b]]));
                    max_herr = fmax(max_herr, fabs((gp[b] - gm[b]) / (2 * e) - h[hi[a][b]]));
                }
            }
        }
        printf("  %-14s |psi|max %.3e  value err %.2e  grad err %.2e (|g|max %.2e)  hess err %.2e (|H|max %.2e)\n",
            tc->name, max_ref, max_err, max_gerr, max_g, max_herr, max_h);
        EXPECT_LT(max_err, 1.0e-5 * max_ref + 1.0e-6);
        EXPECT_LT(max_gerr, 1.0e-5 * max_g);
        EXPECT_LT(max_herr, 1.0e-4 * max_h);

        free(pts); free(ref); free(c); free(xyz);
        iso_field_free(&f);
        qm_test_free(&t);
    }
}

// The radial ranges R, R', R'' over [a, b] must contain dense samples of the function.
UTEST(gto_iso, radial_ranges_contain_samples) {
    static const int pick[3] = {2, 4, 5};
    for (int ci = 0; ci < 3; ++ci) {
        const iso_case_t* tc = &iso_cases[pick[ci]];
        iso_field_t f;
        ASSERT_TRUE(iso_load(&f, tc->file, tc->which, tc->name));
        iso_rng_t rng = {99};
        int violations = 0, num_crit = 0, num_res = 0;
        double worst = 0.0;
        for (int si = 0; si < f.num_shells; ++si) {
            const iso_shell_t* s = &f.shells[si];
            for (int n = 0; n < s->ncart; ++n) {
                if (!s->live[n]) continue;
                num_res++;
                for (int m = 0; m < ISO_NUM_CRIT; ++m) num_crit += s->crit_num[n][m];
                for (int trial = 0; trial < 60; ++trial) {
                    // log-uniform so the tight core region is sampled as well as the tail
                    double a = exp(iso_rng_range(&rng, log(1e-6), log(60.0)));
                    double b = a * exp(iso_rng_range(&rng, 0.0, 3.0));
                    if (iso_rng_f64(&rng) < 0.1) a = 0.0;
                    for (int m = 0; m < ISO_NUM_CRIT; ++m) {
                        const iv_t r = iso_g_range(&f, s, n, m, a, b);
                        const double scale = fmax(iv_mag(r), 1e-300);
                        for (int k = 0; k <= 400; ++k) {
                            const double rho = a + (b - a) * k / 400.0;
                            const double g = iso_g(s, n, m, rho);
                            const double tol = 1e-12 * scale;
                            if (g < r.lo - tol || g > r.hi + tol) {
                                violations++;
                                worst = fmax(worst, fmax(r.lo - g, g - r.hi) / scale);
                            }
                        }
                    }
                }
            }
        }
        printf("  %-14s input shells %d -> (atom,l) groups %d, radial components %d, critical intervals %d, violations %d (worst rel %.2e)\n",
            tc->name, f.num_input_shells, f.num_shells, num_res, num_crit, violations, worst);
        EXPECT_EQ(violations, 0);
        iso_field_free(&f);
    }
}

// ---------------------------------------------------------------------------------------------
// Containment fuzzing and tightness curves
// ---------------------------------------------------------------------------------------------

#define ISO_NUM_SIZES 8
static const double iso_sizes[ISO_NUM_SIZES] = {4.0, 2.0, 1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125};

// A primitive steep enough that exp(-alpha rho) underflows to 0 well inside the range its critical intervals are
// searched over (a tessera of a GOSTSHYP cavity of almost no area: alpha ~ 1e8 bohr^-2): the field is made at once,
// and is the gaussian where it is not 0
UTEST(gto_iso, steep_primitive_is_made) {
    md_gto_shell_t sh[2] = {{0, 0, 1, 0}, {1, 1, 1, 1}};
    float alpha[2] = {1.278e8f, 6.4e7f}, coeff[2] = {1.0f, 1.0f};
    const md_gto_basis_t basis = {2, 2, sh, alpha, coeff};
    const float xyz[6] = {0, 0, 0, 1, 0, 0};
    const double ao[4] = {14828.7, 3.0, -2.0, 0.5};
    const md_tick_t t0 = md_tick_now();
    md_gto_iso_field_t* f = md_gto_iso_field_create(&basis, xyz, 0, ao, md_get_heap_allocator());
    const double ms = md_tick_to_milliseconds(md_tick_now() - t0);
    ASSERT_TRUE(f != NULL);
    EXPECT_LT(ms, 1000.0);
    const float p[6] = {0, 0, 1.0e-5f, 1, 1.0e-4f, 0};
    double v[2];
    md_gto_iso_field_evaluate(f, p, 2, 0, v, NULL);
    EXPECT_NEAR(v[0], 14828.7 * exp(-1.278e8 * 1.0e-10), 1e-6 * 14828.7);
    EXPECT_NEAR(v[1], -2.0 * 1.0e-4 * exp(-6.4e7 * 1.0e-8), 1e-9);
    md_gto_iso_field_destroy(f);
}

UTEST(gto_iso, bounds_contain_samples) {
    const int boxes_per_size = iso_full() ? 2000 : 300;
    const int pts_per_box    = iso_full() ? 256 : 48;
    const int num_cases      = iso_full() ? ISO_NUM_CASES : 6;

    FILE* csv = iso_open_out("gto_iso_tightness.csv", "w");
    if (csv) fprintf(csv, "orbital,size,scheme,category,median,p90,count\n");

    int total_violations[ISO_BOUND_COUNT] = {0};
    long total_checks = 0;

    // pooled ratio statistics over all orbitals, near-surface boxes
    double* pool[ISO_NUM_SIZES][ISO_BOUND_COUNT];
    int     pool_n[ISO_NUM_SIZES][ISO_BOUND_COUNT];
    for (int z = 0; z < ISO_NUM_SIZES; ++z) for (int k = 0; k < ISO_BOUND_COUNT; ++k) {
        pool[z][k] = (double*)malloc(sizeof(double) * boxes_per_size * ISO_NUM_CASES);
        pool_n[z][k] = 0;
    }

    for (int ci = 0; ci < num_cases; ++ci) {
        const iso_case_t* tc = &iso_cases[ci];
        iso_field_t f;
        if (!iso_load(&f, tc->file, tc->which, tc->name)) { ASSERT_TRUE(false); }
        int* all = (int*)malloc(sizeof(int) * f.num_shells);
        for (int i = 0; i < f.num_shells; ++i) all[i] = i;

        const int num_atoms_guess = f.num_shells;  // centres to sample near: shell centres
        iso_rng_t rng = {1000 + ci};
        double* ratios[ISO_BOUND_COUNT];
        for (int k = 0; k < ISO_BOUND_COUNT; ++k) ratios[k] = (double*)malloc(sizeof(double) * boxes_per_size);

        for (int z = 0; z < ISO_NUM_SIZES; ++z) {
            int nr = 0;
            for (int bi = 0; bi < boxes_per_size; ++bi) {
                double cen[3];
                if (bi & 1) {
                    const iso_shell_t* s = &f.shells[iso_rng_u64(&rng) % num_atoms_guess];
                    for (int a = 0; a < 3; ++a) cen[a] = s->c[a] + 0.8 * iso_rng_normal(&rng);
                } else {
                    for (int a = 0; a < 3; ++a) cen[a] = iso_rng_range(&rng, f.atom_min[a] - 4.0, f.atom_max[a] + 4.0);
                }
                iso_box_t b;
                for (int a = 0; a < 3; ++a) {
                    const double half = 0.5 * iso_sizes[z] * iso_rng_range(&rng, 0.5, 1.0);
                    b.lo[a] = cen[a] - half;
                    b.hi[a] = cen[a] + half;
                }
                iso_encl_t enc;
                iso_enclose(&enc, &f, all, f.num_shells, 0.0, &b, 0x1F);

                // observed range: corners, centre, random interior points
                double omin = DBL_MAX, omax = -DBL_MAX;
                for (int k = 0; k < 9 + pts_per_box; ++k) {
                    double p[3];
                    for (int a = 0; a < 3; ++a) {
                        if (k < 8)       p[a] = (k >> a) & 1 ? b.hi[a] : b.lo[a];
                        else if (k == 8) p[a] = 0.5 * (b.lo[a] + b.hi[a]);
                        else             p[a] = iso_rng_range(&rng, b.lo[a], b.hi[a]);
                    }
                    double v;
                    iso_eval(&f, all, f.num_shells, p, 0, &v, NULL, NULL);
                    omin = fmin(omin, v);
                    omax = fmax(omax, v);
                    for (int s = 0; s < ISO_BOUND_COUNT; ++s) {
                        const double tol = 1e-13 * (enc.mag + fabs(v));
                        if (v < enc.e[s].lo - tol || v > enc.e[s].hi + tol) {
                            if (total_violations[s] < 5) {
                                printf("  VIOLATION %s %s size %.4f v=%.9e enc=[%.9e, %.9e]\n", tc->name, iso_bound_name[s], iso_sizes[z], v, enc.e[s].lo, enc.e[s].hi);
                            }
                            total_violations[s]++;
                        }
                    }
                    total_checks++;
                }
                // tightness only where it matters: boxes the surface passes through
                const bool near = (omin <= tc->iso && omax >= tc->iso) || (omin <= -tc->iso && omax >= -tc->iso);
                if (near && omax - omin > 0.0) {
                    for (int s = 0; s < ISO_BOUND_COUNT; ++s) {
                        const double r = iv_width(enc.e[s]) / (omax - omin);
                        ratios[s][nr] = r;
                        pool[z][s][pool_n[z][s]++] = r;
                    }
                    nr++;
                }
            }
            if (csv) {
                for (int s = 0; s < ISO_BOUND_COUNT; ++s) {
                    double tmp[4096];
                    const int n = nr < 4096 ? nr : 4096;
                    memcpy(tmp, ratios[s], sizeof(double) * n);
                    const double med = iso_percentile(tmp, n, 0.5), p90 = iso_percentile(tmp, n, 0.9);
                    fprintf(csv, "%s,%g,%s,near_surface,%g,%g,%d\n", tc->name, iso_sizes[z], iso_bound_name[s], med, p90, n);
                }
            }
        }
        for (int k = 0; k < ISO_BOUND_COUNT; ++k) free(ratios[k]);
        free(all);
        iso_field_free(&f);
    }
    if (csv) fclose(csv);

    printf("\n  Overestimation ratio width(bound)/width(sampled), boxes crossing the surface, median [p90]\n");
    printf("  %8s", "size");
    for (int s = 0; s < ISO_BOUND_COUNT; ++s) printf(" %20s", iso_bound_name[s]);
    printf("\n");
    for (int z = 0; z < ISO_NUM_SIZES; ++z) {
        printf("  %8.4f", iso_sizes[z]);
        for (int s = 0; s < ISO_BOUND_COUNT; ++s) {
            const double med = iso_percentile(pool[z][s], pool_n[z][s], 0.5);
            const double p90 = iso_percentile(pool[z][s], pool_n[z][s], 0.9);
            char buf[64];
            snprintf(buf, sizeof(buf), "%.3g [%.3g]", med, p90);
            printf(" %20s", buf);
        }
        printf("   n=%d\n", pool_n[z][0]);
    }
    printf("\n  containment checks %ld:", total_checks);
    for (int s = 0; s < ISO_BOUND_COUNT; ++s) printf(" %s=%d", iso_bound_name[s], total_violations[s]);
    printf(" violations\n");

    for (int z = 0; z < ISO_NUM_SIZES; ++z) for (int k = 0; k < ISO_BOUND_COUNT; ++k) free(pool[z][k]);
    for (int s = 0; s < ISO_BOUND_COUNT; ++s) EXPECT_EQ(total_violations[s], 0);
}

// ---------------------------------------------------------------------------------------------
// Cells the bound kept but whose corners show no crossing: is anything hiding inside?
// ---------------------------------------------------------------------------------------------


// 0: proven empty, 1: sign change found (a feature smaller than the cell), 2: unresolved at max depth
static int iso_hidden_rec(const iso_field_t* f, const int* all, const iso_box_t* b, int sheet, double iso, bool ref_inside, int depth, int max_depth) {
    iso_encl_t enc;
    iso_enclose(&enc, f, all, f->num_shells, 0.0, b, 1u << ISO_BOUND_SHELL);
    if (!iv_contains(enc.e[ISO_BOUND_SHELL], sheet * iso)) return 0;
    iso_enclose(&enc, f, all, f->num_shells, 0.0, b, 1u << ISO_BOUND_T2);
    if (!iv_contains(enc.e[ISO_BOUND_T2], sheet * iso)) return 0;
    for (int k = 0; k < 27; ++k) {
        const int idx[3] = {k % 3, (k / 3) % 3, k / 9};
        double p[3];
        for (int a = 0; a < 3; ++a) p[a] = b->lo[a] + 0.5 * idx[a] * (b->hi[a] - b->lo[a]);
        if ((sheet * iso_value(f, p) - iso > 0) != ref_inside) return 1;
    }
    if (depth == max_depth) return 2;
    int worst = 0;
    for (int c = 0; c < 8; ++c) {
        iso_box_t cb;
        for (int a = 0; a < 3; ++a) {
            const double mid = 0.5 * (b->lo[a] + b->hi[a]);
            cb.lo[a] = ((c >> a) & 1) ? mid : b->lo[a];
            cb.hi[a] = ((c >> a) & 1) ? b->hi[a] : mid;
        }
        const int r = iso_hidden_rec(f, all, &cb, sheet, iso, ref_inside, depth + 1, max_depth);
        if (r == 1) return 1;
        if (r == 2) worst = 2;
    }
    return worst;
}

typedef struct iso_hidden_cell_t { double p[3]; int sheet; } iso_hidden_cell_t;

// Every cell the octree kept but where Surface Nets sees no crossing must be proven empty, or it is
// reported. Cheap first: a Lipschitz test from a gradient bound per brick (|f| at the nearest corner
// exceeds what the gradient allows over half a cell diagonal). Only the remainder gets the
// recursive bound + sampling check.
typedef struct iso_guarantee_t {
    long candidates, by_trilinear, by_lipschitz, by_recursion, hidden, unresolved;
    double seconds;
    iso_hidden_cell_t* hidden_cells;   // md_array
} iso_guarantee_t;

static void iso_guarantee(iso_guarantee_t* r, const iso_octree_t* o, int k, iso_lattice_t* lat, const iso_leaf_t* cells, int nc, int max_depth) {
    memset(r, 0, sizeof(*r));
    md_tick_t t0 = md_tick_now();
    const iso_field_t* f = o->f;
    int* all = (int*)malloc(sizeof(int) * f->num_shells);
    for (int i = 0; i < f->num_shells; ++i) all[i] = i;

    // gradient bound per brick (all groups: a dropped group's gradient is not covered by the slack)
    const int nl = (int)md_array_size(o->leaves);
    iso_map_t brick_idx;
    iso_map_init(&brick_idx, (uint32_t)nl);
    double* L = (double*)malloc(sizeof(double) * (nl + 1));
    double* E = (double*)malloc(sizeof(double) * (nl + 1));   // trilinear interpolation error bound per cell
    const double bh = o->h;   // brick edge
    for (int li = 0; li < nl; ++li) {
        const iso_leaf_t* l = &o->leaves[li];
        iso_box_t b;
        const int idx[3] = {l->x, l->y, l->z};
        for (int a = 0; a < 3; ++a) { b.lo[a] = o->origin[a] + idx[a] * bh; b.hi[a] = b.lo[a] + bh; }
        iso_encl_t enc;
        iso_enclose(&enc, f, all, f->num_shells, 0.0, &b, (1u << ISO_BOUND_T1) | (1u << ISO_BOUND_T2));
        L[li] = enc.grad_mag;
        E[li] = lat->h * lat->h / 8.0 * (enc.hess_diag[0] + enc.hess_diag[1] + enc.hess_diag[2]);
        iso_map_put(&brick_idx, iso_key3(l->x, l->y, l->z), (uint32_t)li);
    }

    const double half_diag = 0.5 * sqrt(3.0) * lat->h;
    for (int ci = 0; ci < nc; ++ci) {
        const iso_leaf_t* c = &cells[ci];
        for (int s = 0; s < 2; ++s) {
            const int sheet = s == 0 ? 1 : -1;
            if (!(c->sheets & (1 << s))) continue;
            int mask = 0;
            double fmin_abs = DBL_MAX;
            for (int q = 0; q < 8; ++q) {
                const double fv = sheet * iso_lattice_corner(lat, c->x + (q & 1), c->y + ((q >> 1) & 1), c->z + ((q >> 2) & 1)) - o->iso;
                if (fv > 0) mask |= 1 << q;
                fmin_abs = fmin(fmin_abs, fabs(fv));
            }
            if (mask != 0 && mask != 0xFF) continue;
            r->candidates++;
            uint32_t bi = 0;
            iso_map_get(&brick_idx, iso_key3(c->x >> k, c->y >> k, c->z >> k), &bi);
            // all corners on one side: the trilinear interpolant stays there, and f differs from it
            // by at most sum_a h^2/8 max|f_aa| (tensor product linear interpolation error)
            if (fmin_abs > E[bi]) { r->by_trilinear++; continue; }
            if (fmin_abs > L[bi] * half_diag) { r->by_lipschitz++; continue; }

            iso_box_t b;
            const int idx[3] = {c->x, c->y, c->z};
            for (int a = 0; a < 3; ++a) { b.lo[a] = lat->origin[a] + idx[a] * lat->h; b.hi[a] = b.lo[a] + lat->h; }
            const int res = iso_hidden_rec(f, all, &b, sheet, o->iso, mask == 0xFF, 0, max_depth);
            if (res == 0) r->by_recursion++;
            else if (res == 1) {
                r->hidden++;
                iso_hidden_cell_t hc = {{0.5 * (b.lo[0] + b.hi[0]), 0.5 * (b.lo[1] + b.hi[1]), 0.5 * (b.lo[2] + b.hi[2])}, sheet};
                md_array_push(r->hidden_cells, hc, md_get_heap_allocator());
            }
            else r->unresolved++;
        }
    }
    free(L);
    free(E);
    iso_map_free(&brick_idx);
    free(all);
    r->seconds = iso_seconds_since(t0);
}

// ---------------------------------------------------------------------------------------------
// Sparse == dense: the octree may only discard cells without a crossing
// ---------------------------------------------------------------------------------------------

static void iso_mesh_checksum(const iso_mesh_t* m, double out[2]) {
    out[0] = out[1] = 0.0;
    const int nv = iso_mesh_nv(m);
    for (int i = 0; i < nv; ++i) { out[0] += m->pos[3 * i] + 2 * m->pos[3 * i + 1] + 3 * m->pos[3 * i + 2]; }
    out[1] = (double)(md_array_size(m->quad) / 4);
}

UTEST(gto_iso, sparse_surface_nets_equals_dense) {
    static const int pick[3] = {0, 2, 5};
    const double h = iso_full() ? 0.15 : 0.25;
    for (int ci = 0; ci < 3; ++ci) {
        const iso_case_t* tc = &iso_cases[pick[ci]];
        iso_field_t f;
        ASSERT_TRUE(iso_load(&f, tc->file, tc->which, tc->name));

        iso_octree_t o;
        iso_octree_build(&o, &f, tc->iso, h, ISO_BOUND_BEST, 0x1F);
        const int nl = (int)md_array_size(o.leaves);

        // dense lattice over the same root
        const int N = 1 << o.L;
        iso_leaf_t* dense = (iso_leaf_t*)malloc(sizeof(iso_leaf_t) * (size_t)N * N * N);
        size_t nd = 0;
        for (int z = 0; z < N; ++z) for (int y = 0; y < N; ++y) for (int x = 0; x < N; ++x) dense[nd++] = (iso_leaf_t){x, y, z, 3};

        iso_lattice_t ls = {.f = &f, .h = o.h}, ld = {.f = &f, .h = o.h};
        memcpy(ls.origin, o.origin, sizeof(ls.origin));
        memcpy(ld.origin, o.origin, sizeof(ld.origin));
        iso_map_init(&ls.corner_map, (uint32_t)nl * 4);
        iso_map_init(&ld.corner_map, (uint32_t)((N + 1) * (N + 1) * (N + 1)));

        // the production path: GROUP bound only, octree stopped at 4^3 bricks
        iso_octree_t ob;
        iso_octree_build_ex(&ob, &f, tc->iso, h * 4, ISO_BOUND_SHELL, 0, 0.0);
        int nb = 0;
        iso_leaf_t* bcells = iso_bricks_to_cells(&ob, 2, &nb);
        iso_lattice_t lb = {.f = &f, .h = h};
        memcpy(lb.origin, ob.origin, sizeof(lb.origin));
        iso_map_init(&lb.corner_map, (uint32_t)nb * 2);

        md_tick_t t0 = md_tick_now();
        iso_mesh_t sp[2], de[2], br[2];
        for (int s = 0; s < 2; ++s) iso_surface_nets(&sp[s], &ls, o.leaves, nl, s == 0 ? 1 : -1, tc->iso, NULL);
        const double ts = iso_seconds_since(t0) + o.seconds;
        t0 = md_tick_now();
        for (int s = 0; s < 2; ++s) iso_surface_nets(&br[s], &lb, bcells, nb, s == 0 ? 1 : -1, tc->iso, NULL);
        const double tb = iso_seconds_since(t0) + ob.seconds;
        t0 = md_tick_now();
        for (int s = 0; s < 2; ++s) iso_surface_nets(&de[s], &ld, dense, (int)nd, s == 0 ? 1 : -1, tc->iso, NULL);
        const double td = iso_seconds_since(t0);

        printf("  %-13s h=%.3f lattice %d^3: leaf octree %ld evals %.2fs | bricks %ld evals %.2fs | dense %ld evals %.2fs\n",
            tc->name, h, N, ls.evals, ts, lb.evals, tb, ld.evals, td);
        for (int s = 0; s < 2; ++s) {
            double cs[2], cd[2], cb[2];
            iso_mesh_checksum(&sp[s], cs);
            iso_mesh_checksum(&de[s], cd);
            iso_mesh_checksum(&br[s], cb);
            printf("     sheet %c: leaf %d/%d, bricks %d/%d, dense %d/%d verts/quads, open edges %d/%d/%d\n",
                s == 0 ? '+' : '-', iso_mesh_nv(&sp[s]), (int)cs[1], iso_mesh_nv(&br[s]), (int)cb[1], iso_mesh_nv(&de[s]), (int)cd[1], sp[s].open_edges, br[s].open_edges, de[s].open_edges);
            EXPECT_EQ(iso_mesh_nv(&sp[s]), iso_mesh_nv(&de[s]));
            EXPECT_EQ(iso_mesh_nv(&br[s]), iso_mesh_nv(&de[s]));
            EXPECT_EQ(cs[1], cd[1]);
            EXPECT_EQ(cb[1], cd[1]);
            EXPECT_NEAR(cs[0], cd[0], 1e-9 * (1.0 + fabs(cd[0])));
            EXPECT_NEAR(cb[0], cd[0], 1e-9 * (1.0 + fabs(cd[0])));
            EXPECT_EQ(sp[s].open_edges, 0);
            EXPECT_EQ(br[s].open_edges, 0);
            iso_mesh_free(&sp[s]);
            iso_mesh_free(&de[s]);
            iso_mesh_free(&br[s]);
        }
        free(bcells);
        iso_map_free(&lb.corner_map);
        md_array_free(lb.corner_val, md_get_heap_allocator());
        iso_octree_free(&ob);
        free(dense);
        iso_map_free(&ls.corner_map); iso_map_free(&ld.corner_map);
        md_array_free(ls.corner_val, md_get_heap_allocator()); md_array_free(ld.corner_val, md_get_heap_allocator());
        iso_octree_free(&o);
        iso_field_free(&f);
    }
}

// A mesh from elsewhere has no residuals (iso_mesh_t.res): its edges are split like those of one that was projected here
UTEST(gto_iso, split_without_residuals) {
    md_allocator_i* heap = md_get_heap_allocator();
    const iso_case_t* tc = &iso_cases[0];
    const double h = 0.3;
    iso_field_t f;
    ASSERT_TRUE(iso_load(&f, tc->file, tc->which, tc->name));
    iso_octree_t o;
    iso_octree_build_ex(&o, &f, tc->iso, 4 * h, ISO_BOUND_SHELL, 0, 0.0);
    int nc = 0;
    iso_leaf_t* cells = iso_bricks_to_cells(&o, 2, &nc);
    iso_lattice_t lat = {.f = &f, .h = h};
    memcpy(lat.origin, o.origin, sizeof(lat.origin));
    iso_map_init(&lat.corner_map, (uint32_t)nc * 2);

    iso_mesh_t m[2];    // projected here, and without its residuals
    ASSERT_TRUE(iso_surface_nets(&m[0], &lat, cells, nc, 1, tc->iso, NULL));
    ASSERT_TRUE(iso_mesh_project(&m[0], &f, 8, NULL));
    iso_mesh_triangulate(&m[0]);
    const int nv = iso_mesh_nv(&m[0]);
    ASSERT_GT(nv, 0);
    m[1] = m[0];
    m[1].pos = NULL; m[1].nrm = NULL; m[1].res = NULL; m[1].quad = NULL; m[1].tri = NULL;
    md_array_push_array(m[1].pos,  m[0].pos,  md_array_size(m[0].pos),  heap);
    md_array_push_array(m[1].nrm,  m[0].nrm,  md_array_size(m[0].nrm),  heap);
    md_array_push_array(m[1].quad, m[0].quad, md_array_size(m[0].quad), heap);
    md_array_push_array(m[1].tri,  m[0].tri,  md_array_size(m[0].tri),  heap);

    int splits[2];
    for (int i = 0; i < 2; ++i) {
        splits[i] = iso_mesh_split(&m[i], &f, 0.02 * h, 8, NULL);
        EXPECT_EQ(iso_mesh_nv(&m[i]), nv + splits[i]);
        ASSERT_EQ(md_array_size(m[i].res), (size_t)(nv + splits[i]));
    }
    EXPECT_GT(splits[0], 0);
    ASSERT_EQ(splits[1], splits[0]);
    ASSERT_EQ(md_array_size(m[1].tri), md_array_size(m[0].tri));
    EXPECT_EQ(memcmp(m[1].pos, m[0].pos, sizeof(double) * md_array_size(m[0].pos)), 0);
    EXPECT_EQ(memcmp(m[1].nrm, m[0].nrm, sizeof(double) * md_array_size(m[0].nrm)), 0);
    EXPECT_EQ(memcmp(m[1].tri, m[0].tri, sizeof(uint32_t) * md_array_size(m[0].tri)), 0);
    EXPECT_EQ(memcmp(m[1].res + nv, m[0].res + nv, sizeof(double) * (size_t)splits[0]), 0);

    for (int i = 0; i < 2; ++i) iso_mesh_free(&m[i]);
    free(cells);
    iso_map_free(&lat.corner_map);
    md_array_free(lat.corner_val, heap);
    iso_octree_free(&o);
    iso_field_free(&f);
}

// ---------------------------------------------------------------------------------------------
// Which bound should drive the octree: work, kept leaves vs leaves that really cross
// ---------------------------------------------------------------------------------------------

static bool iso_report(void) { const char* e = getenv("GTO_ISO_REPORT"); return iso_full() || (e && e[0] == '1'); }

UTEST(gto_iso, octree_scheme_comparison) {
    if (!iso_report()) UTEST_SKIP("set GTO_ISO_REPORT=1 (about 45 s)");
    static const int pick[4] = {2, 4, 5, 6};
    typedef struct { int scheme; double t2_max; int brick; const char* label; } variant_t;
    static const variant_t variants[] = {
        {ISO_BOUND_PRIM,     0,     0, "prim"},
        {ISO_BOUND_SHELL,    0,     0, "group"},
        {ISO_BOUND_T2,       0,     0, "taylor2"},
        {ISO_BOUND_BEST,     0,     0, "best"},
        {ISO_SCHEME_CASCADE, 1e9,   0, "g>t2"},
        {ISO_BOUND_SHELL,    0,     1, "group b2"},
        {ISO_BOUND_SHELL,    0,     2, "group b4"},
        {ISO_BOUND_SHELL,    0,     3, "group b8"},
        {ISO_SCHEME_CASCADE, 1e9,   2, "g>t2 b4"},
    };
    const int num_variants = (int)(sizeof(variants) / sizeof(variants[0]));
    const double h = iso_full() ? 0.08 : 0.15;
    printf("\n  h = %.3f; bK = octree stops at bricks of K^3 cells, filled densely\n", h);
    printf("  %-13s %-10s %10s %12s %10s %10s %8s %8s %9s %7s %7s\n", "orbital", "bound", "enclosures", "group work", "cells", "crossing", "waste", "tree s", "corners", "eval s", "total s");
    for (int ci = 0; ci < 4; ++ci) {
        const iso_case_t* tc = &iso_cases[pick[ci]];
        iso_field_t f;
        ASSERT_TRUE(iso_load(&f, tc->file, tc->which, tc->name));
        int crossing_ref = -1;
        for (int k = 0; k < num_variants; ++k) {
            const variant_t* v = &variants[k];
            const uint32_t mask = v->scheme == ISO_BOUND_BEST ? 0x1F : v->scheme == ISO_SCHEME_CASCADE ? 0 : (1u << v->scheme);
            iso_octree_t o;
            iso_octree_build_ex(&o, &f, tc->iso, h * (1 << v->brick), v->scheme, mask, v->t2_max);
            int nc = 0;
            iso_leaf_t* cells = iso_bricks_to_cells(&o, v->brick, &nc);

            iso_lattice_t lat = {.f = &f, .h = h};
            memcpy(lat.origin, o.origin, sizeof(lat.origin));
            iso_map_init(&lat.corner_map, (uint32_t)nc * 2);
            int crossing = 0;
            md_tick_t tc0 = md_tick_now();
            for (int li = 0; li < nc; ++li) {
                const iso_leaf_t* c = &cells[li];
                bool any = false;
                for (int s = 0; s < 2 && !any; ++s) {
                    const int sheet = s == 0 ? 1 : -1;
                    int mask8 = 0;
                    for (int q = 0; q < 8; ++q) if (sheet * iso_lattice_corner(&lat, c->x + (q & 1), c->y + ((q >> 1) & 1), c->z + ((q >> 2) & 1)) - tc->iso > 0) mask8 |= 1 << q;
                    any = mask8 != 0 && mask8 != 0xFF;
                }
                crossing += any;
            }
            const double t_corner = iso_seconds_since(tc0);
            if (crossing_ref < 0) crossing_ref = crossing;
            EXPECT_EQ(crossing, crossing_ref);   // every variant must keep every crossing cell
            printf("  %-13s %-10s %10ld %12ld %10d %10d %7.1f%% %8.2f %9ld %7.2f %7.2f\n", tc->name, v->label, o.enclosures, o.group_work, nc, crossing,
                100.0 * (nc - crossing) / fmax(1, nc), o.seconds, lat.evals, t_corner, o.seconds + t_corner);
            free(cells);
            iso_map_free(&lat.corner_map);
            md_array_free(lat.corner_val, md_get_heap_allocator());
            iso_octree_free(&o);
        }
        iso_field_free(&f);
    }
}

// ---------------------------------------------------------------------------------------------
// The whole pipeline, with metrics at every stage
// ---------------------------------------------------------------------------------------------

static double iso_nearest_centre(const iso_field_t* f, const double p[3]) {
    double best = DBL_MAX;
    for (int i = 0; i < f->num_shells; ++i) best = fmin(best, iso_dist2(p, f->shells[i].c));
    return sqrt(best);
}

static void iso_print_metrics(const char* stage, const iso_metrics_t* m) {
    printf("     %-8s V %6d T %6d chi %3d comp %2d bnd %d nm %d | min angle %5.1f p1 %5.1f mean %5.1f | dev max %.4f rms %.5f h | orient %.3f\n",
        stage, m->nv, m->nt, m->euler, m->components, m->boundary_edges, m->nonmanifold_edges,
        m->min_angle, m->p1_angle, m->mean_min_angle, m->dev_max, m->dev_rms, m->orient_ok);
}

UTEST(gto_iso, mesh_pipeline) {
    if (!iso_report() && !getenv("GTO_ISO_ONLY")) UTEST_SKIP("set GTO_ISO_REPORT=1 (about 20 s)");
    const double h = getenv("GTO_ISO_H") ? atof(getenv("GTO_ISO_H")) : iso_full() ? 0.08 : 0.15;
    const int brick = 2;   // octree stops at 4^3 cell bricks, GROUP bound only (see octree_scheme_comparison)
    const int num_cases = iso_full() ? ISO_NUM_CASES : 6;
    const char* only = getenv("GTO_ISO_ONLY");
    FILE* csv = iso_open_out("gto_iso_pipeline.csv", "w");
    if (csv) fprintf(csv, "orbital,sheet,stage,nv,nt,euler,components,min_angle,p1_angle,mean_min_angle,dev_max_h,dev_rms_h,seconds\n");

    for (int ci = 0; ci < (only ? ISO_NUM_CASES : num_cases); ++ci) {
        const iso_case_t* tc = &iso_cases[ci];
        if (only && !strstr(only, tc->name)) continue;
        iso_field_t f;
        ASSERT_TRUE(iso_load(&f, tc->file, tc->which, tc->name));

        iso_octree_t o;
        iso_octree_build_ex(&o, &f, tc->iso, h * (1 << brick), ISO_BOUND_SHELL, 0, 0.0);
        int nc = 0;
        iso_leaf_t* cells = iso_bricks_to_cells(&o, brick, &nc);
        const int Lfine = o.L + brick;
        const long dense_evals = (long)((1 << Lfine) + 1) * ((1 << Lfine) + 1) * ((1 << Lfine) + 1);

        iso_lattice_t lat = {.f = &f, .h = h};
        memcpy(lat.origin, o.origin, sizeof(lat.origin));
        iso_map_init(&lat.corner_map, (uint32_t)nc * 2);

        long tree_nodes = 0;
        for (int l = 0; l <= o.L; ++l) tree_nodes += o.visited[l];
        printf("\n  %s  iso %.3f  h %.3f  root %.1f bohr = %d^3 cells  groups %d\n", tc->name, tc->iso, h, o.h * (1 << o.L), 1 << Lfine, f.num_shells);
        printf("     octree: %ld nodes, %d bricks of %d^3 kept, %.3fs\n", tree_nodes, (int)md_array_size(o.leaves), 1 << brick, o.seconds);

        md_tick_t t0 = md_tick_now();
        iso_mesh_t m[2];
        for (int s = 0; s < 2; ++s) iso_surface_nets(&m[s], &lat, cells, nc, s == 0 ? 1 : -1, tc->iso, NULL);
        const double t_sn = iso_seconds_since(t0);
        printf("     corner evaluations %ld (dense lattice %ld, %.0fx fewer), surface nets incl. evaluation %.3fs\n", lat.evals, dense_evals, (double)dense_evals / fmax(1, lat.evals), t_sn);

        iso_guarantee_t g;
        iso_guarantee(&g, &o, brick, &lat, cells, nc, 4);
        printf("     guarantee: %ld kept cells without a crossing -> %ld trilinear, %ld Lipschitz, %ld recursion, %ld HIDDEN, %ld unresolved at h/16 (%.3fs)\n",
            g.candidates, g.by_trilinear, g.by_lipschitz, g.by_recursion, g.hidden, g.unresolved, g.seconds);
        for (int i = 0; i < (int)md_array_size(g.hidden_cells) && i < 4; ++i) {
            const iso_hidden_cell_t* hc = &g.hidden_cells[i];
            // depth of the feature: how far past the iso value it reaches, as a distance (excess / |grad f|)
            double peak = -DBL_MAX, pk[3] = {0};
            for (int z = 0; z <= 16; ++z) for (int y = 0; y <= 16; ++y) for (int x = 0; x <= 16; ++x) {
                const double p[3] = {hc->p[0] + (x / 16.0 - 0.5) * h, hc->p[1] + (y / 16.0 - 0.5) * h, hc->p[2] + (z / 16.0 - 0.5) * h};
                const double v = hc->sheet * iso_value(&f, p);
                if (v > peak) { peak = v; memcpy(pk, p, sizeof(p)); }
            }
            double v, gr[3];
            iso_eval(&f, NULL, 0, pk, 1, &v, gr, NULL);
            const double depth = (peak - tc->iso) / fmax(sqrt(gr[0] * gr[0] + gr[1] * gr[1] + gr[2] * gr[2]), 1e-12);
            printf("        hidden %c at (%.2f %.2f %.2f), %.3f bohr from the nearest atom: peak %.4f, depth ~%.3f h\n",
                hc->sheet > 0 ? '+' : '-', hc->p[0], hc->p[1], hc->p[2], iso_nearest_centre(&f, hc->p), peak, depth / h);
        }
        md_array_free(g.hidden_cells, md_get_heap_allocator());

        FILE* obj = NULL;
        if (iso_out_dir()) {
            char name[128];
            snprintf(name, sizeof(name), "gto_iso_%s.obj", tc->name);
            obj = iso_open_out(name, "w");
        }
        int vbase = 0;
        for (int s = 0; s < 2; ++s) {
            iso_mesh_t* mm = &m[s];
            if (iso_mesh_nv(mm) == 0) continue;
            const char sc = s == 0 ? '+' : '-';
            printf("   sheet %c (open edges %d)\n", sc, mm->open_edges);
            EXPECT_EQ(mm->open_edges, 0);
            iso_metrics_t met;
#define ISO_STAGE(stage_name, secs) do { iso_mesh_metrics(&met, mm, &f); iso_print_metrics(stage_name, &met); \
            if (csv) fprintf(csv, "%s,%c,%s,%d,%d,%d,%d,%.3f,%.3f,%.3f,%.6f,%.6f,%.4f\n", tc->name, sc, stage_name, met.nv, met.nt, met.euler, met.components, met.min_angle, met.p1_angle, met.mean_min_angle, met.dev_max, met.dev_rms, (double)(secs)); } while (0)

            iso_mesh_triangulate(mm);
            ISO_STAGE("raw", 0.0);

            t0 = md_tick_now();
            iso_mesh_project(mm, &f, 8, NULL);
            iso_mesh_triangulate(mm);
            const double t_proj = iso_seconds_since(t0);
            ISO_STAGE("project", t_proj);
            const iso_metrics_t m_proj = met;

            t0 = md_tick_now();
            iso_mesh_relax(mm, &f, 3, 0.5, NULL);
            const double t_relax = iso_seconds_since(t0);
            ISO_STAGE("relax", t_relax);
            EXPECT_EQ(met.boundary_edges, 0);
            EXPECT_EQ(met.euler, m_proj.euler);   // relaxation must not change topology

            t0 = md_tick_now();
            const int splits = iso_mesh_split(mm, &f, 0.05 * h, 8, NULL);
            const double t_split = iso_seconds_since(t0);
            ISO_STAGE("split", t_split);
            EXPECT_EQ(met.boundary_edges, 0);
            EXPECT_EQ(met.euler, m_proj.euler);
            t0 = md_tick_now();
            iso_mesh_relax(mm, &f, 2, 0.5, NULL);
            ISO_STAGE("relax2", iso_seconds_since(t0));
            EXPECT_EQ(met.euler, m_proj.euler);
            EXPECT_GT(met.orient_ok, 0.99);
            printf("     times: project %.3fs  relax %.3fs  split %.3fs (%d splits); worst deviation at %.3f bohr from an atom, |grad f| %.3g there\n",
                t_proj, t_relax, t_split, splits, iso_nearest_centre(&f, met.dev_where), met.dev_grad);
#undef ISO_STAGE
            if (obj) {
                iso_mesh_write_obj(obj, mm, vbase, s == 0 ? "positive" : "negative");
                vbase += iso_mesh_nv(mm);
            }
        }
        if (obj) fclose(obj);
        for (int s = 0; s < 2; ++s) iso_mesh_free(&m[s]);
        free(cells);
        iso_map_free(&lat.corner_map);
        md_array_free(lat.corner_val, md_get_heap_allocator());
        iso_octree_free(&o);
        iso_field_free(&f);
    }
    if (csv) fclose(csv);
}

// ---------------------------------------------------------------------------------------------
// What the eye gets: dense raycast (viamd's exact mode) vs the gridless mesh, on the same lattice
// ---------------------------------------------------------------------------------------------
//
// Dense: the hit point is the exact crossing of the TRILINEAR interpolant of the lattice, and the
// normal is a central difference one lattice step apart on that interpolant (isosurface.frag,
// gradient_view). Hardware filter quantization is not modelled, so this is the raycaster's best case.
// Mesh: vertices projected onto the true surface, normals analytic at the vertices and
// interpolated across triangles, flat triangles in between.
// Both are measured against the analytic surface: position error = distance to the true surface
// (Newton projection), normal error = angle to the true normal there.

static double iso_lat_trilinear(iso_lattice_t* lat, const double p[3]) {
    int c[3];
    double u[3];
    for (int a = 0; a < 3; ++a) {
        const double t = (p[a] - lat->origin[a]) / lat->h;
        c[a] = (int)floor(t);
        u[a] = t - c[a];
    }
    double v = 0.0;
    for (int k = 0; k < 8; ++k) {
        const int b[3] = {k & 1, (k >> 1) & 1, (k >> 2) & 1};
        const double w = (b[0] ? u[0] : 1 - u[0]) * (b[1] ? u[1] : 1 - u[1]) * (b[2] ? u[2] : 1 - u[2]);
        v += w * iso_lattice_corner(lat, c[0] + b[0], c[1] + b[1], c[2] + b[2]);
    }
    return v;
}

typedef struct iso_err_t { double* pos; double* ang; int n; } iso_err_t;

static void iso_err_push(iso_err_t* e, double pos, double ang) {
    md_allocator_i* heap = md_get_heap_allocator();
    md_array_push(e->pos, pos, heap);
    md_array_push(e->ang, ang, heap);
    e->n++;
}

static void iso_err_print(const char* label, iso_err_t* e, double h) {
    double s2 = 0.0, sa = 0.0;
    for (int i = 0; i < e->n; ++i) { s2 += e->pos[i] * e->pos[i]; sa += e->ang[i]; }
    const double rms = sqrt(s2 / fmax(1, e->n));
    const double p99 = iso_percentile(e->pos, e->n, 0.99), pmax = iso_percentile(e->pos, e->n, 1.0);
    const double a_mean = sa / fmax(1, e->n);
    const double a99 = iso_percentile(e->ang, e->n, 0.99), amax = iso_percentile(e->ang, e->n, 1.0);
    printf("     %-15s position rms %.5f p99 %.5f max %.5f bohr (%.4f / %.4f / %.4f h) | normal mean %5.2f p99 %5.2f max %6.2f deg\n",
        label, rms, p99, pmax, rms / h, p99 / h, pmax / h, a_mean, a99, amax);
    md_array_free(e->pos, md_get_heap_allocator());
    md_array_free(e->ang, md_get_heap_allocator());
    memset(e, 0, sizeof(*e));
}

static double iso_angle_deg(const double a[3], const double b[3]) {
    const double la = sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]), lb = sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
    double c = (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / fmax(la * lb, 1e-300);
    c = fmax(-1.0, fmin(1.0, c));
    return acos(c) * 180.0 / 3.14159265358979;
}

static void iso_mesh_sample_errors(iso_err_t* e, const iso_mesh_t* m, const iso_field_t* f, iso_rng_t* rng, int per_tri) {
    const int nt = iso_mesh_nt(m);
    for (int t = 0; t < nt; ++t) {
        const uint32_t* v = m->tri + 3 * t;
        for (int k = 0; k < per_tri; ++k) {
            double b0 = iso_rng_f64(rng), b1 = iso_rng_f64(rng);
            if (b0 + b1 > 1.0) { b0 = 1.0 - b0; b1 = 1.0 - b1; }
            const double b2 = 1.0 - b0 - b1;
            double p[3], n[3], q[3], nt_true[3];
            for (int a = 0; a < 3; ++a) {
                p[a] = b0 * m->pos[3 * v[0] + a] + b1 * m->pos[3 * v[1] + a] + b2 * m->pos[3 * v[2] + a];
                n[a] = b0 * m->nrm[3 * v[0] + a] + b1 * m->nrm[3 * v[1] + a] + b2 * m->nrm[3 * v[2] + a];
                q[a] = p[a];
            }
            iso_project_point(f, q, m->sheet, m->iso, 0.5 * m->h, 12, nt_true);
            iso_err_push(e, sqrt(iso_dist2(p, q)), iso_angle_deg(n, nt_true));
        }
    }
}

UTEST(gto_iso, visual_dense_vs_mesh) {
    if (!iso_report()) UTEST_SKIP("set GTO_ISO_REPORT=1");
    static const int pick[3] = {2, 7, 5};   // amide_homo, mol_lumo, amide_random
    static const double hs[3] = {0.15, 0.1, 0.05};
    for (int ci = 0; ci < 3; ++ci) {
        const iso_case_t* tc = &iso_cases[pick[ci]];
        iso_field_t f;
        ASSERT_TRUE(iso_load(&f, tc->file, tc->which, tc->name));
        for (int hi = 0; hi < 3; ++hi) {
            const double h = hs[hi];
            iso_octree_t o;
            iso_octree_build_ex(&o, &f, tc->iso, 4.0 * h, ISO_BOUND_SHELL, 0, 0.0);
            int nc = 0;
            iso_leaf_t* cells = iso_bricks_to_cells(&o, 2, &nc);
            iso_lattice_t lat = {.f = &f, .h = h};
            memcpy(lat.origin, o.origin, sizeof(lat.origin));
            iso_map_init(&lat.corner_map, (uint32_t)nc * 2);
            printf("\n  %s  h %.3f bohr\n", tc->name, h);

            iso_rng_t rng = {4242};
            iso_err_t dense = {0}, mesh = {0}, mesh_split = {0};
            int tris = 0, tris_split = 0;
            for (int s = 0; s < 2; ++s) {
                const int sheet = s == 0 ? 1 : -1;
                // dense: points on the trilinear isosurface, 8 per crossing cell
                for (int li = 0; li < nc; ++li) {
                    const iso_leaf_t* c = &cells[li];
                    if (!(c->sheets & (1 << s))) continue;
                    int mask = 0;
                    for (int k = 0; k < 8; ++k) if (sheet * iso_lattice_corner(&lat, c->x + (k & 1), c->y + ((k >> 1) & 1), c->z + ((k >> 2) & 1)) - tc->iso > 0) mask |= 1 << k;
                    if (mask == 0 || mask == 0xFF) continue;
                    const double lo[3] = {lat.origin[0] + c->x * h, lat.origin[1] + c->y * h, lat.origin[2] + c->z * h};
                    for (int k = 0; k < 8; ++k) {
                        double A[3], B[3], fa = 0, fb = 0;
                        int tries = 0;
                        do {
                            for (int a = 0; a < 3; ++a) { A[a] = lo[a] + h * iso_rng_f64(&rng); B[a] = lo[a] + h * iso_rng_f64(&rng); }
                            fa = sheet * iso_lat_trilinear(&lat, A) - tc->iso;
                            fb = sheet * iso_lat_trilinear(&lat, B) - tc->iso;
                        } while ((fa > 0) == (fb > 0) && ++tries < 64);
                        if ((fa > 0) == (fb > 0)) continue;
                        for (int it = 0; it < 50; ++it) {
                            double M[3];
                            for (int a = 0; a < 3; ++a) M[a] = 0.5 * (A[a] + B[a]);
                            const double fm = sheet * iso_lat_trilinear(&lat, M) - tc->iso;
                            if ((fm > 0) == (fa > 0)) { memcpy(A, M, sizeof(M)); fa = fm; } else memcpy(B, M, sizeof(M));
                        }
                        double p[3], q[3], g[3], nt_true[3];
                        for (int a = 0; a < 3; ++a) p[a] = q[a] = 0.5 * (A[a] + B[a]);
                        for (int a = 0; a < 3; ++a) {   // the raycaster's normal: central difference one lattice step apart
                            double pp[3] = {p[0], p[1], p[2]}, pm[3] = {p[0], p[1], p[2]};
                            pp[a] += h; pm[a] -= h;
                            g[a] = -sheet * (iso_lat_trilinear(&lat, pp) - iso_lat_trilinear(&lat, pm));
                        }
                        iso_project_point(&f, q, sheet, tc->iso, 0.5 * h, 12, nt_true);
                        iso_err_push(&dense, sqrt(iso_dist2(p, q)), iso_angle_deg(g, nt_true));
                    }
                }
                // mesh: the GPU path's stages (project, 3 relaxations), then split
                iso_mesh_t m;
                iso_surface_nets(&m, &lat, cells, nc, sheet, tc->iso, NULL);
                if (iso_mesh_nv(&m) == 0) { iso_mesh_free(&m); continue; }
                iso_mesh_triangulate(&m);
                iso_mesh_project(&m, &f, 8, NULL);
                iso_mesh_triangulate(&m);
                iso_mesh_relax(&m, &f, 3, 0.5, NULL);
                tris += iso_mesh_nt(&m);
                iso_mesh_sample_errors(&mesh, &m, &f, &rng, 4);
                iso_mesh_split(&m, &f, 0.05 * h, 8, NULL);
                tris_split += iso_mesh_nt(&m);
                iso_mesh_sample_errors(&mesh_split, &m, &f, &rng, 4);
                iso_mesh_free(&m);
            }
            iso_err_print("dense raycast", &dense, h);
            char l1[64], l2[64];
            snprintf(l1, sizeof(l1), "mesh (%dk tri)", tris / 1000);
            snprintf(l2, sizeof(l2), "split (%dk)", tris_split / 1000);
            iso_err_print(l1, &mesh, h);
            iso_err_print(l2, &mesh_split, h);

            free(cells);
            iso_map_free(&lat.corner_map);
            md_array_free(lat.corner_val, md_get_heap_allocator());
            iso_octree_free(&o);
        }
        iso_field_free(&f);
    }
}

// =============================================================================================
// Public API (md_gto_iso.h)
// =============================================================================================

typedef struct iso_api_case_t {
    vlx_test_t          t;
    md_gto_basis_t      basis;
    float*              xyz;
    double*             coeff;
    md_gto_iso_field_t* field;
} iso_api_case_t;

static bool iso_api_load(iso_api_case_t* c, const iso_case_t* tc) {
    memset(c, 0, sizeof(*c));
    char path[512];
    snprintf(path, sizeof(path), MD_UNITTEST_DATA_DIR "/vlx/%s", tc->file);
    if (!vlx_test_load(&c->t, md_str_from_cstr(path), MD_MEGABYTES(64))) return false;
    const size_t num_atoms = c->t.sys.atom.count;
    c->xyz = (float*)malloc(sizeof(float) * 3 * num_atoms);
    if (vlx_test_atom_xyz_bohr(c->xyz, 3 * num_atoms, &c->t) != num_atoms || !qm_test_basis(&c->basis, &c->t)) return false;
    const size_t num_ao = md_gto_basis_num_ao(&c->basis);
    c->coeff = (double*)calloc(num_ao, sizeof(double));
    const size_t lumo = vlx_test_lumo_idx(&c->t, MD_STR_LIT("orbital/alpha/occupation"));
    const size_t idx = tc->which >= 0 ? (size_t)tc->which : (tc->which == ISO_MO_LUMO ? lumo : lumo - 1);
    if (qm_test_row(c->coeff, num_ao, &c->t, MD_STR_LIT("orbital/alpha/coefficient"), idx) != num_ao) return false;
    if (tc->which == ISO_MO_RANDOM) {
        double n0 = 0.0, n1 = 0.0;
        iso_rng_t rng = {12345};
        for (size_t i = 0; i < num_ao; ++i) n0 += c->coeff[i] * c->coeff[i];
        for (size_t i = 0; i < num_ao; ++i) { c->coeff[i] = iso_rng_normal(&rng); n1 += c->coeff[i] * c->coeff[i]; }
        for (size_t i = 0; i < num_ao; ++i) c->coeff[i] *= sqrt(n0 / n1);
    }
    c->field = md_gto_iso_field_create(&c->basis, c->xyz, 0, c->coeff, md_get_heap_allocator());
    return c->field != NULL;
}

static void iso_api_free(iso_api_case_t* c) {
    md_gto_iso_field_destroy(c->field);
    free(c->xyz);
    free(c->coeff);
    qm_test_free(&c->t);
    memset(c, 0, sizeof(*c));
}

// Dense Surface Nets over the cache's whole lattice, double precision: what the cache must reproduce. The lattice keeps
// the corners it has evaluated, so every iso value after the first costs only the Surface Nets.
typedef struct iso_dense_t {
    iso_lattice_t lat;
    iso_field_t   own;      // iso_field_with_groups
    iso_leaf_t*   cells;
    int           num_cells;
} iso_dense_t;

static void iso_dense_init(iso_dense_t* d, const md_gto_iso_field_t* field, const md_gto_iso_cache_info_t* info) {
    const int N = (int)info->cells_per_axis;
    d->cells = (iso_leaf_t*)malloc(sizeof(iso_leaf_t) * (size_t)N * N * N);
    d->num_cells = 0;
    for (int z = 0; z < N; ++z) for (int y = 0; y < N; ++y) for (int x = 0; x < N; ++x) d->cells[d->num_cells++] = (iso_leaf_t){x, y, z, 3};
    d->lat = (iso_lattice_t){.f = iso_field_with_groups(&d->own, &field->f), .h = info->cell_size};
    memcpy(d->lat.origin, info->origin, sizeof(d->lat.origin));
    iso_map_init(&d->lat.corner_map, (uint32_t)((N + 1) * (N + 1) * (N + 1)));
}

static void iso_dense_counts(iso_dense_t* d, double iso, int out_nv[2], int out_nq[2]) {
    for (int s = 0; s < 2; ++s) {
        iso_mesh_t m;
        iso_surface_nets(&m, &d->lat, d->cells, d->num_cells, s == 0 ? 1 : -1, iso, NULL);
        out_nv[s] = iso_mesh_nv(&m);
        out_nq[s] = (int)(md_array_size(m.quad) / 4);
        iso_mesh_free(&m);
    }
}

static void iso_dense_free(iso_dense_t* d) {
    iso_map_free(&d->lat.corner_map);
    md_array_free(d->lat.corner_val, md_get_heap_allocator());
    iso_field_free(&d->own);
    free(d->cells);
    memset(d, 0, sizeof(*d));
}

// An md_gto_iso_mesh_t sheet as an iso_mesh_t, for the metrics.
static void iso_api_sheet(iso_mesh_t* m, const md_gto_iso_mesh_t* am, int s, double iso, double h) {
    md_allocator_i* heap = md_get_heap_allocator();
    memset(m, 0, sizeof(*m));
    m->sheet = s == 0 ? 1 : -1; m->iso = iso; m->h = h;
    const uint32_t vo = am->sheet_vertex_offset[s];
    for (uint32_t i = 0; i < am->sheet_vertex_count[s]; ++i) {
        const double p[3] = {am->position[3 * (vo + i)], am->position[3 * (vo + i) + 1], am->position[3 * (vo + i) + 2]};
        const double n[3] = {am->normal[3 * (vo + i)], am->normal[3 * (vo + i) + 1], am->normal[3 * (vo + i) + 2]};
        md_array_push_array(m->pos, p, 3, heap);
        md_array_push_array(m->nrm, n, 3, heap);
    }
    for (uint32_t i = 0; i < am->sheet_index_count[s]; ++i) {
        const uint32_t v = am->index[am->sheet_index_offset[s] + i] - vo;
        md_array_push(m->tri, v, heap);
    }
}

UTEST(gto_iso_api, cache_serves_its_interval_exactly) {
    static const int pick[3] = {0, 2, 5};
    for (int ci = 0; ci < 3; ++ci) {
        const iso_case_t* tc = &iso_cases[pick[ci]];
        iso_api_case_t c;
        ASSERT_TRUE(iso_api_load(&c, tc));

        // coarse, so the dense reference stays quick; exactness does not depend on the spacing
        md_gto_iso_cache_desc_t cd = {.cell_size = 0.35, .iso_min = 0.02, .iso_max = 0.1};
        md_tick_t t0 = md_tick_now();
        md_gto_iso_cache_t* cache = md_gto_iso_cache_create(c.field, &cd, md_get_heap_allocator());
        const double t_cache = iso_seconds_since(t0);
        ASSERT_TRUE(cache != NULL);
        md_gto_iso_cache_info_t info;
        md_gto_iso_cache_info(&info, cache);
        printf("  %-13s cache [%.2f, %.2f] at h %.2f: %u bricks of %u^3 cells, %.1f MB (a dense float volume: %.1f MB), %.3fs\n",
            tc->name, info.iso_min, info.iso_max, info.cell_size, info.num_bricks, info.cells_per_axis,
            info.memory_bytes / 1048576.0, pow(info.cells_per_axis + 1, 3) * 4 / 1048576.0, t_cache);

        EXPECT_FALSE(md_gto_iso_cache_covers(cache, 0.01));
        EXPECT_FALSE(md_gto_iso_cache_covers(cache, 0.2));
        md_gto_iso_mesh_t bad;
        EXPECT_FALSE(md_gto_iso_mesh_extract(&bad, cache, &(md_gto_iso_mesh_desc_t){.iso = 0.2}, md_get_heap_allocator()));

        static const double isos[3] = {0.02, 0.05, 0.1};
        iso_dense_t dense;
        iso_dense_init(&dense, c.field, &info);
        for (int k = 0; k < 3; ++k) {
            md_gto_iso_mesh_t raw;
            t0 = md_tick_now();
            ASSERT_TRUE(md_gto_iso_mesh_extract(&raw, cache, &(md_gto_iso_mesh_desc_t){.iso = isos[k]}, md_get_heap_allocator()));
            const double t_raw = iso_seconds_since(t0);
            int dnv[2], dnq[2];
            iso_dense_counts(&dense, isos[k], dnv, dnq);
            printf("     iso %.2f raw: %u + %u vertices (dense lattice %d + %d), %u + %u triangles (dense %d + %d), %.3fs\n", isos[k],
                raw.sheet_vertex_count[0], raw.sheet_vertex_count[1], dnv[0], dnv[1],
                raw.sheet_index_count[0] / 3, raw.sheet_index_count[1] / 3, 2 * dnq[0], 2 * dnq[1], t_raw);
            for (int s = 0; s < 2; ++s) {
                EXPECT_EQ((int)raw.sheet_vertex_count[s], dnv[s]);
                EXPECT_EQ((int)raw.sheet_index_count[s], 6 * dnq[s]);
            }
            md_gto_iso_mesh_free(&raw);
        }
        iso_dense_free(&dense);
        md_gto_iso_cache_destroy(cache);
        iso_api_free(&c);
    }
}

UTEST(gto_iso_api, display_meshes_are_closed_and_on_the_surface) {
    static const int pick[4] = {0, 2, 3, 5};
    const double h = 0.15, iso = 0.05;
    for (int ci = 0; ci < 4; ++ci) {
        const iso_case_t* tc = &iso_cases[pick[ci]];
        iso_api_case_t c;
        ASSERT_TRUE(iso_api_load(&c, tc));
        md_tick_t t0 = md_tick_now();
        md_gto_iso_cache_t* cache = md_gto_iso_cache_create(c.field, &(md_gto_iso_cache_desc_t){.cell_size = h, .iso_min = iso}, md_get_heap_allocator());
        const double t_cache = iso_seconds_since(t0);
        ASSERT_TRUE(cache != NULL);

        md_gto_iso_mesh_t raw, q;
        t0 = md_tick_now();
        ASSERT_TRUE(md_gto_iso_mesh_extract(&raw, cache, &(md_gto_iso_mesh_desc_t){.iso = iso}, md_get_heap_allocator()));
        const double t_raw = iso_seconds_since(t0);
        t0 = md_tick_now();
        ASSERT_TRUE(md_gto_iso_mesh_extract(&q, cache, &(md_gto_iso_mesh_desc_t){.iso = iso, .project_iterations = 8, .relax_iterations = 3}, md_get_heap_allocator()));
        const double t_q = iso_seconds_since(t0);
        md_gto_iso_mesh_t sp;
        ASSERT_TRUE(md_gto_iso_mesh_extract(&sp, cache, &(md_gto_iso_mesh_desc_t){.iso = iso, .project_iterations = 8, .relax_iterations = 3, .split_tol = 0.05 * h}, md_get_heap_allocator()));
        printf("  %-13s h %.2f: cache %.3fs, raw mesh %.3fs, projected + relaxed %.3fs, %u vertices, %u triangles\n",
            tc->name, h, t_cache, t_raw, t_q, q.vertex_count, q.index_count / 3);
        EXPECT_EQ(raw.vertex_count, q.vertex_count);
        EXPECT_EQ(raw.index_count, q.index_count);

        iso_field_t own;
        const iso_field_t* f = iso_field_with_groups(&own, &c.field->f);
        ASSERT_TRUE(f != NULL);
        for (int s = 0; s < 2; ++s) {
            if (!q.sheet_vertex_count[s]) continue;
            iso_mesh_t mr, mq;
            iso_api_sheet(&mr, &raw, s, iso, h);
            iso_api_sheet(&mq, &q, s, iso, h);
            iso_metrics_t er, eq;
            iso_mesh_metrics(&er, &mr, f);
            iso_mesh_metrics(&eq, &mq, f);
            printf("     sheet %c raw      ", s == 0 ? '+' : '-'); iso_print_metrics("", &er);
            printf("     sheet %c display  ", s == 0 ? '+' : '-'); iso_print_metrics("", &eq);
            EXPECT_EQ(eq.boundary_edges, 0);
            EXPECT_EQ(eq.euler, er.euler);
            EXPECT_GT(er.orient_ok, 0.99);
            EXPECT_GT(eq.orient_ok, 0.99);
            EXPECT_LT(eq.dev_rms, 0.05);

            // split: the same surface, closer to it
            iso_mesh_t ms;
            iso_metrics_t es;
            iso_api_sheet(&ms, &sp, s, iso, h);
            iso_mesh_metrics(&es, &ms, f);
            printf("     sheet %c split    ", s == 0 ? '+' : '-'); iso_print_metrics("", &es);
            EXPECT_GT(es.nv, eq.nv);
            EXPECT_EQ(es.boundary_edges, 0);
            EXPECT_EQ(es.euler, eq.euler);
            EXPECT_EQ(es.components, eq.components);
            EXPECT_GT(es.orient_ok, 0.99);
            EXPECT_LT(es.dev_rms, eq.dev_rms);
            iso_mesh_free(&ms);
            iso_mesh_free(&mr);
            iso_mesh_free(&mq);
        }
        iso_field_free(&own);
        md_gto_iso_mesh_free(&raw);
        md_gto_iso_mesh_free(&q);
        md_gto_iso_mesh_free(&sp);
        md_gto_iso_cache_destroy(cache);
        iso_api_free(&c);
    }
}

#if MD_ENABLE_GPU
// One orbital as the kernels of a page read it, evaluated here as they do: the field, wherever a surface may be
UTEST(gto_iso_api, orbital_for_kernels_elsewhere) {
    typedef struct { float c[4]; uint32_t info[4], info2[4]; } shell_t;             // IsoShell
    typedef struct { float k[4]; uint32_t info, rest; float pr[2]; } orb_t;         // IsoOrbShell
    enum { N = 4000 };
    static const int pick[3] = {1, 2, 5};
    const double least = 0.005, h = 0.2;
    float*  p   = malloc(sizeof(float) * 3 * N);
    double* ref = malloc(sizeof(double) * N);
    for (int ci = 0; ci < 3; ++ci) {
        iso_api_case_t c;
        ASSERT_TRUE(iso_api_load(&c, &iso_cases[pick[ci]]));
        md_gto_iso_gpu_orbital_t o;
        ASSERT_TRUE(md_gto_iso_gpu_orbital_create(&o, &c.basis, c.xyz, 0, c.field, least, h, md_get_heap_allocator()));
        const shell_t* sh  = o.shells;
        const orb_t*   orb = o.orb;
        const float (*box)[4] = o.shell_box, (*prims)[2] = o.prims, (*rest)[4] = o.orb_c;
        EXPECT_GT(o.num_shells, 0u);
        EXPECT_LE(o.num_shells, c.basis.num_shells);
        EXPECT_EQ(o.cell_size, (float)h);
        EXPECT_EQ(o.num_boxes, (o.num_shells + 63) / 64);
        EXPECT_GE(o.fn_tail, 0.0f);

        // each shell known by its AO in the basis, and where its atom is; its ball in the box of its 64
        for (uint32_t s = 0; s < o.num_shells; ++s) {
            uint32_t ao = 0, k = 0;
            for (; k < c.basis.num_shells && ao != o.shell_ao[s]; ++k) ao += (uint32_t)((c.basis.shells[k].l + 1) * (c.basis.shells[k].l + 2) / 2);
            ASSERT_LT(k, c.basis.num_shells);
            EXPECT_EQ(c.basis.shells[k].l, sh[s].info[0]);
            const float r = sqrtf(MD_MAX(sh[s].c[3], 0.0f));
            for (int a = 0; a < 3; ++a) {
                EXPECT_EQ(c.xyz[3 * c.basis.shells[k].atom_idx + a], sh[s].c[a]);
                if (sh[s].c[3] < 0.0f) continue;
                EXPECT_LE(box[s / 64 * 2][a], sh[s].c[a] - r + 1.0e-4f);
                EXPECT_GE(box[s / 64 * 2 + 1][a], sh[s].c[a] + r - 1.0e-4f);
            }
        }

        const double edge = 4.0 * h * (double)(1u << o.brick_level);
        srand(1);
        for (int i = 0; i < 3 * N; ++i) p[i] = o.origin[i % 3] + (float)(edge * rand() / RAND_MAX);
        md_gto_iso_field_evaluate(c.field, p, N, 0, ref, NULL);
        double worst = 0.0, most = 0.0;
        for (int i = 0; i < N; ++i) {
            double f = 0.0;
            for (uint32_t s = 0; s < o.num_shells; ++s) {
                const double d[3] = { (double)p[3 * i] - sh[s].c[0], (double)p[3 * i + 1] - sh[s].c[1], (double)p[3 * i + 2] - sh[s].c[2] };
                const double r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
                if (r2 > sh[s].c[3]) continue;
                const int l = (int)(orb[s].info & 15u), nprim = (int)(orb[s].info >> 4 & 255u);
                double P = l == 0 ? orb[s].k[0] : 0.0, R = 0.0;
                if (l == 1) for (int a = 0; a < 3; ++a) P += orb[s].k[1 + a] * d[a];
                int n = 0;
                if (l > 1) for (int x = l; x >= 0; --x) for (int y = l - x; y >= 0; --y, ++n) {
                    P += (n < 4 ? orb[s].k[n] : rest[orb[s].rest + n / 4 - 1][n % 4]) * pow(d[0], x) * pow(d[1], y) * pow(d[2], l - x - y);
                }
                for (int q = 0; q < nprim; ++q) {
                    const float* pr = q ? prims[(orb[s].info >> 12) + q] : orb[s].pr;
                    ASSERT_TRUE(q == 0 || (orb[s].info >> 12) + q < o.num_prims);
                    R += pr[1] * exp(-pr[0] * r2);
                }
                f += P * R;
            }
            worst = MD_MAX(worst, fabs(f - ref[i]));
            most  = MD_MAX(most, fabs(ref[i]));
        }
        printf("  %-13s %u of %u shells, %u + %u coefficients and primitives in fours and twos, level %u: %.1e off at most, of up to %.3f\n", iso_cases[pick[ci]].name,
            o.num_shells, c.basis.num_shells, o.num_orb_c, o.num_prims, o.brick_level, worst, most);
        EXPECT_GT(most, least);
        EXPECT_LT(worst, 1.0e-5);
        md_gto_iso_gpu_orbital_free(&o);
        EXPECT_TRUE(o.shells == NULL && o.num_shells == 0);
        EXPECT_FALSE(md_gto_iso_gpu_orbital_create(&o, &c.basis, c.xyz, 0, c.field, 0.0, h, md_get_heap_allocator()));
        EXPECT_FALSE(md_gto_iso_gpu_orbital_create(&o, &c.basis, c.xyz, 0, c.field, least, 1.0e-4, md_get_heap_allocator()));     // too many cells
        iso_api_free(&c);
    }
    free(p);
    free(ref);
}
#endif

// =============================================================================================
// Density fields: rho = sum_t w_t a_t b_t
// =============================================================================================
//
// The densities viamd shows, as products of what the file already has: occupied MOs with their
// occupations (SCF), NTO pairs (transition density), NTOs squared with their weights (attachment,
// detachment, difference); checked against what md_vlx publishes for them (iso_dens_matrix sums
// them into the matrix for that) and against the orbital evaluator.

enum { ISO_D_SCF, ISO_D_ATTACH, ISO_D_DETACH, ISO_D_DIFF, ISO_D_TRANS, ISO_D_COUNT };
static const char* iso_d_name[ISO_D_COUNT] = {"scf", "attach", "detach", "diff", "trans"};

typedef struct iso_dens_src_t {
    vlx_test_t     t;
    md_gto_basis_t basis;
    float*         xyz;
    size_t         num_atoms, num_ao, num_mo;
    double*        C;          // [num_mo][num_ao]
    double*        occ;        // alpha + beta occupation per MO
    size_t         num_nto;    // significant NTO pairs of state 1
    double*        lambda;     // [num_nto]
    double*        hole;       // [num_nto][num_ao]
    double*        particle;   // [num_nto][num_ao]
} iso_dens_src_t;

static void iso_dens_src_free(iso_dens_src_t* s) {
    free(s->xyz); free(s->C); free(s->occ); free(s->lambda); free(s->hole); free(s->particle);
    qm_test_free(&s->t);
    memset(s, 0, sizeof(*s));
}

static bool iso_dens_src_load_ex(iso_dens_src_t* s, const char* file, bool need_nto) {
    memset(s, 0, sizeof(*s));
    char path[512];
    snprintf(path, sizeof(path), MD_UNITTEST_DATA_DIR "/vlx/%s", file);
    if (!vlx_test_load(&s->t, md_str_from_cstr(path), MD_MEGABYTES(512))) return false;
    s->num_atoms = s->t.sys.atom.count;
    s->xyz = (float*)malloc(sizeof(float) * 3 * s->num_atoms);
    if (vlx_test_atom_xyz_bohr(s->xyz, 3 * s->num_atoms, &s->t) != s->num_atoms || !qm_test_basis(&s->basis, &s->t)) return false;
    s->num_ao = md_gto_basis_num_ao(&s->basis);
    const md_attribute_t* ca = qm_test_attr(&s->t, MD_STR_LIT("orbital/alpha/coefficient"));
    if (!ca) return false;
    s->num_mo = ca->format.shape[0];
    s->C = (double*)malloc(sizeof(double) * s->num_mo * s->num_ao);
    for (size_t m = 0; m < s->num_mo; ++m) {
        if (qm_test_row(s->C + m * s->num_ao, s->num_ao, &s->t, MD_STR_LIT("orbital/alpha/coefficient"), m) != s->num_ao) return false;
    }
    s->occ = (double*)calloc(s->num_mo, sizeof(double));
    double* ob = (double*)calloc(s->num_mo, sizeof(double));
    qm_test_series(s->occ, s->num_mo, &s->t, MD_STR_LIT("orbital/alpha/occupation"));
    qm_test_series(ob, s->num_mo, &s->t, MD_STR_LIT("orbital/beta/occupation"));
    for (size_t m = 0; m < s->num_mo; ++m) s->occ[m] += ob[m];
    free(ob);

    // NTOs of the first excited state, the pairs with a weight above 1e-6
    const md_attribute_t* la = qm_test_attr(&s->t, MD_STR_LIT("vlx/rsp/nto/lambda"));
    const md_attribute_t* pa = qm_test_attr(&s->t, MD_STR_LIT("vlx/rsp/nto/particle/coefficient"));
    const md_attribute_t* ha = qm_test_attr(&s->t, MD_STR_LIT("vlx/rsp/nto/hole/coefficient"));
    if (!la || !pa || !ha) return !need_nto;
    const size_t lmax = la->format.shape[1];
    double* lam = (double*)calloc(lmax, sizeof(double));
    if (md_attribute_extract_f64(lam, lmax, &s->t.sys.attributes, la, md_attribute_slice_1(0), md_unit_none()) != lmax) return false;
    s->lambda = (double*)calloc(lmax, sizeof(double));
    s->hole = (double*)calloc(lmax * s->num_ao, sizeof(double));
    s->particle = (double*)calloc(lmax * s->num_ao, sizeof(double));
    for (size_t k = 0; k < lmax; ++k) {
        if (!(lam[k] > 1.0e-6)) continue;
        const size_t n = s->num_nto++;
        s->lambda[n] = lam[k];
        if (md_attribute_extract_f64(s->hole + n * s->num_ao, s->num_ao, &s->t.sys.attributes, ha, md_attribute_slice_2(0, (uint32_t)k), md_unit_none()) != s->num_ao) return false;
        if (md_attribute_extract_f64(s->particle + n * s->num_ao, s->num_ao, &s->t.sys.attributes, pa, md_attribute_slice_2(0, (uint32_t)k), md_unit_none()) != s->num_ao) return false;
    }
    free(lam);
    return s->num_nto > 0 || !need_nto;
}

static bool iso_dens_src_load(iso_dens_src_t* s, const char* file) { return iso_dens_src_load_ex(s, file, true); }

// The products of one density kind: count terms, rows left/right (right NULL: squares).
typedef struct iso_dens_prod_t {
    size_t  count;
    double* left;
    double* right;
    double* w;
} iso_dens_prod_t;

static void iso_dens_prod_free(iso_dens_prod_t* p) { free(p->left); free(p->right); free(p->w); memset(p, 0, sizeof(*p)); }

static void iso_dens_products(iso_dens_prod_t* p, const iso_dens_src_t* s, int kind) {
    memset(p, 0, sizeof(*p));
    const size_t nao = s->num_ao;
    const size_t cap = s->num_mo + 2 * s->num_nto + 1;
    p->left = (double*)calloc(cap * nao, sizeof(double));
    p->w = (double*)calloc(cap, sizeof(double));
    switch (kind) {
    case ISO_D_SCF: {
        // BENCHMARK: GTO_ISO_SCF_EXTRA=N adds the first N virtual orbitals at weight 0.01 (a set of
        // as many more functions, for the wide kernels on a small system)
        int extra = getenv("GTO_ISO_SCF_EXTRA") ? atoi(getenv("GTO_ISO_SCF_EXTRA")) : 0;
        for (size_t m = 0; m < s->num_mo; ++m) {
            double w = s->occ[m];
            if (w == 0.0) {
                if (extra <= 0) continue;
                extra--;
                w = 0.01;
            }
            memcpy(p->left + p->count * nao, s->C + m * nao, sizeof(double) * nao);
            p->w[p->count++] = w;
        }
        break;
    }
    case ISO_D_ATTACH:
    case ISO_D_DETACH:
    case ISO_D_DIFF:
        for (size_t k = 0; k < s->num_nto; ++k) {
            if (kind != ISO_D_DETACH) {
                memcpy(p->left + p->count * nao, s->particle + k * nao, sizeof(double) * nao);
                p->w[p->count++] = s->lambda[k];
            }
            if (kind != ISO_D_ATTACH) {
                memcpy(p->left + p->count * nao, s->hole + k * nao, sizeof(double) * nao);
                p->w[p->count++] = kind == ISO_D_DIFF ? -s->lambda[k] : s->lambda[k];
            }
        }
        break;
    case ISO_D_TRANS:
        // rho_0n = sum_k sqrt(lambda_k) h_k p_k (up to the spin factor, which only scales it)
        p->right = (double*)calloc(cap * nao, sizeof(double));
        for (size_t k = 0; k < s->num_nto; ++k) {
            memcpy(p->left + p->count * nao, s->hole + k * nao, sizeof(double) * nao);
            memcpy(p->right + p->count * nao, s->particle + k * nao, sizeof(double) * nao);
            p->w[p->count++] = sqrt(s->lambda[k]);
        }
        break;
    }
}

// The same density as an AO matrix: sum_k w_k a_k b_k^T (non-symmetric for a transition density).
static double* iso_dens_matrix(const iso_dens_prod_t* p, size_t nao) {
    double* D = (double*)calloc(nao * nao, sizeof(double));
    for (size_t k = 0; k < p->count; ++k) {
        const double* a = p->left + k * nao;
        const double* b = p->right ? p->right + k * nao : a;
        for (size_t i = 0; i < nao; ++i) {
            const double wa = p->w[k] * a[i];
            if (wa == 0.0) continue;
            for (size_t j = 0; j < nao; ++j) D[i * nao + j] += wa * b[j];
        }
    }
    return D;
}

// max |A - B| / max |A|
static double iso_rel_diff(const double* a, const double* b, size_t n) {
    double m = 0.0, d = 0.0;
    for (size_t i = 0; i < n; ++i) { m = fmax(m, fabs(a[i])); d = fmax(d, fabs(a[i] - b[i])); }
    return d / fmax(m, 1e-300);
}

static md_gto_iso_field_t* iso_dens_field(const iso_dens_src_t* s, const iso_dens_prod_t* p) {
    return md_gto_iso_field_create_products(&s->basis, s->xyz, 0, p->left, p->right, p->w, p->count, md_get_heap_allocator());
}

// The tiles of a density of products, of left and right too: a b = ((a + b)^2 - (a - b)^2) / 4
static bool iso_dens_tiles(md_gto_dmat_t* out, const iso_dens_src_t* s, const iso_dens_prod_t* p, double cutoff) {
    if (!md_gto_dmat_init(out, &(md_gto_dmat_desc_t){ .basis = &s->basis, .atom_xyz = s->xyz, .cutoff = cutoff }, md_get_heap_allocator())) return false;
    if (!p->right) return md_gto_dmat_build(out, p->left, s->num_ao, 1, p->w, p->count, NULL);
    double* rows = (double*)malloc(sizeof(double) * s->num_ao);
    bool ok = md_gto_dmat_clear(out);
    for (size_t k = 0; k < 2 * p->count && ok; ++k) {
        const double sign = k % 2 ? -1.0 : 1.0, w = 0.25 * sign * p->w[k / 2];
        for (size_t i = 0; i < s->num_ao; ++i) rows[i] = p->left[k / 2 * s->num_ao + i] + sign * p->right[k / 2 * s->num_ao + i];
        ok = md_gto_dmat_add(out, rows, s->num_ao, 1, &w, 1, NULL);
    }
    free(rows);
    return ok;
}

// What a page is given to find a density's surfaces with (md_gto_iso_gpu_density_create) is the density: evaluated from that and its tiles alone,
// without what the kernels leave out beyond a shell's radius. And the surfaces are in its root box
UTEST(gto_iso_api, density_for_kernels_elsewhere) {
    typedef struct { float c[4]; uint32_t info[4], info2[4]; } shell_t;             // IsoShell
    enum { N = 1500 };
    const double least = 0.0004, h = 0.2;
    md_allocator_i* alloc = md_get_heap_allocator();
    iso_dens_src_t s;
    ASSERT_TRUE(iso_dens_src_load(&s, "amide.h5"));
    float*  p   = malloc(sizeof(float) * 3 * N);
    double* ref = malloc(sizeof(double) * N);
    double* phi = malloc(sizeof(double) * s.num_ao);
    md_gto_iso_gpu_density_t first = {0};
    for (int kind = 0; kind < ISO_D_COUNT; ++kind) {
        iso_dens_prod_t pr;
        iso_dens_products(&pr, &s, kind);
        md_gto_dmat_t dm;
        ASSERT_TRUE(iso_dens_tiles(&dm, &s, &pr, 1.0e-6));
        md_gto_iso_field_t* field = md_gto_iso_field_create_dmat(&s.basis, s.xyz, 0, &dm, false, alloc);
        md_gto_iso_field_t* products = iso_dens_field(&s, &pr);
        ASSERT_TRUE(field != NULL && products != NULL);
        md_gto_iso_gpu_density_t o;
        ASSERT_TRUE(md_gto_iso_gpu_density_create(&o, &s.basis, s.xyz, 0, field, least, h, alloc));
        const shell_t* sh = o.shells;
        const float (*box)[4] = o.shell_box, (*prims)[2] = o.prims;
        EXPECT_EQ(o.num_shells, s.basis.num_shells);
        EXPECT_EQ(o.num_ao, (uint32_t)s.num_ao);
        EXPECT_EQ(o.num_boxes, (o.num_shells + 63) / 64);
        EXPECT_EQ(o.cutoff, 1.0e-6f);
        for (uint32_t i = 0; i < o.num_shells; ++i) {
            ASSERT_LE(sh[i].info2[0] + sh[i].info[1], o.num_ao);
            ASSERT_LE(sh[i].info[3] + sh[i].info[2], o.num_prims);
            ASSERT_LE(sh[i].info2[1] + sh[i].info2[2], o.num_crit);
            const float r = sqrtf(sh[i].c[3]);
            for (int a = 0; a < 3; ++a) {
                EXPECT_LE(box[i / 64 * 2][a], sh[i].c[a] - r + 1.0e-4f);
                EXPECT_GE(box[i / 64 * 2 + 1][a], sh[i].c[a] + r - 1.0e-4f);
            }
        }
        // the same for all but what is of the density
        if (kind == 0) {
            ASSERT_TRUE(md_gto_iso_gpu_density_create(&first, &s.basis, s.xyz, 0, field, 10.0 * least, h, alloc));
            EXPECT_LE(first.brick_level, o.brick_level);
        }
        EXPECT_EQ(0, memcmp(first.shells, o.shells, sizeof(shell_t) * o.num_shells));
        EXPECT_EQ(0, memcmp(first.shell_box, o.shell_box, 32 * (size_t)o.num_boxes));
        EXPECT_EQ(0, memcmp(first.crit, o.crit, 16 * (size_t)o.num_crit));
        EXPECT_EQ(0, memcmp(first.ao_ijk, o.ao_ijk, sizeof(uint32_t) * o.num_ao));

        const double edge = 4.0 * h * (double)(1u << o.brick_level);
        srand(1);
        for (int i = 0; i < 3 * N; ++i) p[i] = o.origin[i % 3] + (float)(edge * rand() / RAND_MAX);
        md_gto_iso_field_evaluate(products, p, N, 0, ref, NULL);
        double worst = 0.0, most = 0.0, face = 0.0;
        for (int i = 0; i < N; ++i) {
            memset(phi, 0, sizeof(double) * s.num_ao);
            for (uint32_t k = 0; k < o.num_shells; ++k) {
                const double d[3] = { (double)p[3 * i] - sh[k].c[0], (double)p[3 * i + 1] - sh[k].c[1], (double)p[3 * i + 2] - sh[k].c[2] };
                const double r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
                if (r2 > sh[k].c[3]) continue;
                double R = 0.0;
                for (uint32_t q = 0; q < sh[k].info[2]; ++q) R += prims[sh[k].info[3] + q][1] * exp(-prims[sh[k].info[3] + q][0] * r2);
                for (uint32_t n = 0, ao = sh[k].info2[0]; n < sh[k].info[1]; ++n, ++ao) {
                    const uint32_t e = o.ao_ijk[ao];
                    phi[ao] = R * o.ao_nrm[ao] * pow(d[0], e & 15u) * pow(d[1], e >> 4 & 15u) * pow(d[2], e >> 8 & 15u);
                }
            }
            double f = 0.0;
            for (uint32_t u = 0; u < o.num_ao; ++u) for (uint32_t v = 0; v < o.num_ao && phi[u] != 0.0; ++v) if (phi[v] != 0.0) f += phi[u] * phi[v] * (float)md_gto_dmat_at(&dm, u, v);
            worst = MD_MAX(worst, fabs(f - ref[i]));
            most  = MD_MAX(most, fabs(ref[i]));
        }
        for (int i = 0; i < 3 * N; ++i) p[i] = o.origin[i % 3] + (float)(i % 3 == (i / 3) % 3 ? (i / 9 & 1) * edge : edge * rand() / RAND_MAX);
        md_gto_iso_field_evaluate(products, p, N, 0, ref, NULL);
        for (int i = 0; i < N; ++i) face = MD_MAX(face, fabs(ref[i]));
        printf("  %-7s %u tiles, level %u: %.1e off at most, of up to %.3f; %.1e at the faces of the box\n", iso_d_name[kind], (uint32_t)dm.num_tiles, o.brick_level, worst, most, face);
        EXPECT_GT(most, least);
        EXPECT_LT(worst, 1.0e-5);
        EXPECT_LT(face, least);
        md_gto_iso_gpu_density_free(&o);
        EXPECT_TRUE(o.shells == NULL && o.num_shells == 0);
        EXPECT_FALSE(md_gto_iso_gpu_density_create(&o, &s.basis, s.xyz, 0, field, 0.0, h, alloc));
        EXPECT_FALSE(md_gto_iso_gpu_density_create(&o, &s.basis, s.xyz, 0, field, least, 1.0e-4, alloc));      // too many cells
        md_gto_iso_gpu_orbital_t orbital;
        EXPECT_FALSE(md_gto_iso_gpu_orbital_create(&orbital, &s.basis, s.xyz, 0, field, least, h, alloc));      // each only its own
        EXPECT_FALSE(md_gto_iso_gpu_density_create(&o, &s.basis, s.xyz, 0, products, least, h, alloc));
        md_gto_iso_field_destroy(field);
        md_gto_iso_field_destroy(products);
        md_gto_dmat_free(&dm);
        if (kind == 0) {        // tiles that leave out what the kernels read
            ASSERT_TRUE(iso_dens_tiles(&dm, &s, &pr, 1.0e-5));
            field = md_gto_iso_field_create_dmat(&s.basis, s.xyz, 0, &dm, false, alloc);
            EXPECT_FALSE(md_gto_iso_gpu_density_create(&o, &s.basis, s.xyz, 0, field, least, h, alloc));
            md_gto_iso_field_destroy(field);
            md_gto_dmat_free(&dm);
        }
        iso_dens_prod_free(&pr);
    }
    md_gto_iso_field_t* orbital = md_gto_iso_field_create(&s.basis, s.xyz, 0, s.C, alloc);
    EXPECT_FALSE(md_gto_iso_gpu_density_create(&first, &s.basis, s.xyz, 0, orbital, least, h, alloc));
    md_gto_iso_field_destroy(orbital);
    md_gto_iso_gpu_density_free(&first);
    free(p); free(ref); free(phi);
    iso_dens_src_free(&s);
}

// Random points around the molecule, a third of them near atoms where densities are steep.
static void iso_dens_points(double* pts, int n, const iso_dens_src_t* s, iso_rng_t* rng) {
    double lo[3] = {DBL_MAX, DBL_MAX, DBL_MAX}, hi[3] = {-DBL_MAX, -DBL_MAX, -DBL_MAX};
    for (size_t a = 0; a < s->num_atoms; ++a) for (int k = 0; k < 3; ++k) { lo[k] = fmin(lo[k], s->xyz[3 * a + k]); hi[k] = fmax(hi[k], s->xyz[3 * a + k]); }
    for (int i = 0; i < n; ++i) {
        if (i % 3 == 0) {
            const size_t a = iso_rng_u64(rng) % s->num_atoms;
            for (int k = 0; k < 3; ++k) pts[3 * i + k] = s->xyz[3 * a + k] + 0.5 * iso_rng_normal(rng);
        } else {
            for (int k = 0; k < 3; ++k) pts[3 * i + k] = iso_rng_range(rng, lo[k] - 4.0, hi[k] + 4.0);
        }
    }
}

static const char* iso_dens_files[] = {"h2o.h5", "amide.h5"};

UTEST(gto_iso_density, matches_products_of_orbitals) {
    for (int fi = 0; fi < 2; ++fi) {
        iso_dens_src_t s;
        ASSERT_TRUE(iso_dens_src_load(&s, iso_dens_files[fi]));
        const size_t nao = s.num_ao;

        // the products agree with the whole matrix of the same density
        {
            iso_dens_prod_t p;
            iso_dens_products(&p, &s, ISO_D_SCF);
            double* D = iso_dens_matrix(&p, nao);
            size_t dim = 0;
            const double* ref = qm_test_density(&s.t, MD_STR_LIT("orbital/total/density"), &dim);
            ASSERT_TRUE(ref != NULL);
            ASSERT_EQ(dim, nao);
            const double e = iso_rel_diff(ref, D, nao * nao);
            printf("  %-9s %zu AOs, %zu occupied, %zu NTO pairs; SCF products vs the whole matrix: %.1e\n",
                iso_dens_files[fi], nao, p.count, s.num_nto, e);
            EXPECT_LT(e, 1.0e-10);
            free(D);
            iso_dens_prod_free(&p);
        }
        static const char* vlx_path[3] = {"vlx/rsp/transition_density/attachment", "vlx/rsp/transition_density/detachment", "vlx/rsp/transition_density/difference"};
        for (int k = 0; k < 3; ++k) {
            iso_dens_prod_t p;
            iso_dens_products(&p, &s, ISO_D_ATTACH + k);
            double* D = iso_dens_matrix(&p, nao);
            // the factors md_vlx publishes for the same density (md_qm_density_factors), summed here
            double *fr = NULL, *fw = NULL;
            size_t fna = 0;
            const md_attribute_slice_t s0 = md_attribute_slice_1(0);
            const size_t nf = md_qm_density_factors(&fr, &fw, &fna, &s.t.sys, md_str_from_cstr(vlx_path[k]), &s0, md_get_heap_allocator());
            ASSERT_GT(nf, 0u);
            ASSERT_EQ(nao, fna);
            double* ref = (double*)calloc(nao * nao, sizeof(double));
            for (size_t r = 0; r < nf; ++r)
                for (size_t i = 0; i < nao; ++i)
                    for (size_t j = 0; j < nao; ++j) ref[i * nao + j] += fw[r] * fr[r * nao + i] * fr[r * nao + j];
            md_free(md_get_heap_allocator(), fr, sizeof(double) * nf * nao);
            md_free(md_get_heap_allocator(), fw, sizeof(double) * nf);
            const double e = iso_rel_diff(ref, D, nao * nao);
            printf("            %-6s NTO products vs %s's factors: %.1e\n", iso_d_name[ISO_D_ATTACH + k], vlx_path[k], e);
            // the NTOs kept are those with lambda > 1e-6, so this agrees to about that
            EXPECT_LT(e, 1.0e-4);
            free(ref); free(D);
            iso_dens_prod_free(&p);
        }

        // point values: products field against the orbital evaluator
        enum { N = 1500 };
        double* pts = (double*)malloc(sizeof(double) * 3 * N);
        iso_rng_t rng = {99};
        iso_dens_points(pts, N, &s, &rng);
        for (int kind = 0; kind < ISO_D_COUNT; ++kind) {
            iso_dens_prod_t p;
            iso_dens_products(&p, &s, kind);
            md_gto_iso_field_t* fp = iso_dens_field(&s, &p);
            ASSERT_TRUE(fp != NULL);
            md_gto_iso_field_info_t ip;
            md_gto_iso_field_info(&ip, fp);

            // reference: each function as an orbital field (the grouped evaluator, a separate code path)
            const int nfn = (int)(p.right ? 2 * p.count : p.count);
            iso_field_t* orb = (iso_field_t*)calloc(nfn, sizeof(iso_field_t));
            for (size_t k = 0; k < p.count; ++k) {
                ASSERT_TRUE(iso_field_init(&orb[p.right ? 2 * k : k], &s.basis, s.xyz, s.num_atoms, p.left + k * nao, "a"));
                if (p.right) ASSERT_TRUE(iso_field_init(&orb[2 * k + 1], &s.basis, s.xyz, s.num_atoms, p.right + k * nao, "b"));
            }
            double emax_p = 0.0, egrad = 0.0, vmax = 0.0, gmax = 0.0;
            for (int i = 0; i < N; ++i) {
                const double* x = pts + 3 * i;
                double ref = 0.0;
                for (size_t k = 0; k < p.count; ++k) {
                    const double a = iso_value(&orb[p.right ? 2 * k : k], x);
                    const double b = p.right ? iso_value(&orb[2 * k + 1], x) : a;
                    ref += p.w[k] * a * b;
                }
                double vp, gp[3];
                iso_eval(&fp->f, NULL, 0, x, 1, &vp, gp, NULL);
                vmax = fmax(vmax, fabs(ref));
                emax_p = fmax(emax_p, fabs(vp - ref));
                // gradient by central differences
                const double hh = 1.0e-5;
                for (int a = 0; a < 3; ++a) {
                    double xp[3] = {x[0], x[1], x[2]}, xm[3] = {x[0], x[1], x[2]};
                    xp[a] += hh; xm[a] -= hh;
                    const double fd = (iso_value(&fp->f, xp) - iso_value(&fp->f, xm)) / (2.0 * hh);
                    egrad = fmax(egrad, fabs(fd - gp[a]));
                    gmax = fmax(gmax, fabs(gp[a]));
                }
            }
            printf("    %-7s %3u functions: |products - orbitals| %.1e, |grad - fd| %.1e (of max %.1e, %.1e)\n",
                iso_d_name[kind], ip.num_functions, emax_p, egrad, vmax, gmax);
            EXPECT_LT(emax_p, 1.0e-12 * fmax(1.0, vmax) + 1.0e-12);
            EXPECT_LT(egrad, 1.0e-5 * fmax(1.0, gmax));
            for (int k = 0; k < nfn; ++k) iso_field_free(&orb[k]);
            free(orb);
            md_gto_iso_field_destroy(fp);
            iso_dens_prod_free(&p);
        }
        free(pts);
        iso_dens_src_free(&s);
    }
}

// The bound the octree uses, fuzzed for containment: random boxes of every size, plus the octree's
// own state - groups dropped on a parent box, carried as per-function slack into the child.
UTEST(gto_iso_density, bounds_contain_samples) {
    iso_density_build_groups = true;   // the GROUP form is fuzzed too
    const int boxes_per_size = iso_full() ? 200 : 40;
    const int samples = 64;
    for (int fi = 0; fi < 2; ++fi) {
        iso_dens_src_t s;
        ASSERT_TRUE(iso_dens_src_load(&s, iso_dens_files[fi]));
        for (int kind = 0; kind < ISO_D_COUNT; ++kind) {
            iso_dens_prod_t p;
            iso_dens_products(&p, &s, kind);
            md_gto_iso_field_t* field = iso_dens_field(&s, &p);
            ASSERT_TRUE(field != NULL);
            const iso_field_t* f = &field->f;
            const int nf = f->dens->num_fn, ng = f->num_shells;
            iv_t* A = (iv_t*)malloc(sizeof(iv_t) * (nf + 1));
            iv_t* gint = (iv_t*)malloc(sizeof(iv_t) * (ng + 1));
            double* S = (double*)malloc(sizeof(double) * (nf + 1));
            double* slack = (double*)calloc(nf + 1, sizeof(double));
            int* all = (int*)malloc(sizeof(int) * (ng + 1));
            int* act = (int*)malloc(sizeof(int) * (ng + 1));
            for (int i = 0; i < ng; ++i) all[i] = i;
            iso_rng_t rng = {1234 + kind};
            const int nsh = f->dens->num_ao_shells;
            int* sall = (int*)malloc(sizeof(int) * (nsh + 1));
            int* sact = (int*)malloc(sizeof(int) * (nsh + 1));
            for (int k = 0; k < nsh; ++k) sall[k] = k;
            double* aomag = (double*)malloc(sizeof(double) * (f->dens->num_ao + 1));
            double* acc = (double*)malloc(sizeof(double) * 5 * (nf + 1));
            double* aslack = (double*)calloc(nf + 1, sizeof(double));
            long checks = 0, fails = 0;
            double width_ratio = 0.0, width_ratio_ao = 0.0;
            int nratio = 0;
            for (int si = 0; si < ISO_NUM_SIZES; ++si) {
                const double size = iso_sizes[si];
                for (int bi = 0; bi < boxes_per_size; ++bi) {
                    double c[3];
                    iso_dens_points(c, 1, &s, &rng);
                    if (bi & 1) { const size_t a = iso_rng_u64(&rng) % s.num_atoms; for (int k = 0; k < 3; ++k) c[k] = s.xyz[3 * a + k] + iso_rng_range(&rng, -1.5, 1.5); }
                    iso_box_t parent, child;
                    for (int k = 0; k < 3; ++k) { parent.lo[k] = c[k] - size; parent.hi[k] = c[k] + size; }
                    for (int k = 0; k < 3; ++k) { child.lo[k] = parent.lo[k] + (bi & (2 << k) ? size : 0.0); child.hi[k] = child.lo[k] + size; }
                    // the parent's pass: drop groups as the octree would at iso 0.01
                    for (int j = 0; j < nf; ++j) slack[j] = 0.0;
                    iso_density_bound(f, all, ng, slack, &parent, A, gint, S);
                    int na = 0;
                    for (int i = 0; i < ng; ++i) {
                        const double m = iv_mag(gint[i]);
                        if (m * S[f->shells[i].fn] < 1.0e-6 * 0.01) slack[f->shells[i].fn] += m; else act[na++] = i;
                    }
                    double* zero = (double*)calloc(nf + 1, sizeof(double));
                    const iv_t full = iso_density_bound(f, all, ng, zero, &child, A, gint, S);
                    const iv_t carried = iso_density_bound(f, act, na, slack, &child, A, gint, S);
                    // the AO form, with its own drop pass (whole shells) on the parent
                    const iso_density_t* dd = f->dens;
                    for (int j = 0; j < nf; ++j) aslack[j] = 0.0;
                    iso_density_bound_ao(f, sall, nsh, zero, &parent, A, aomag, S, acc);
                    int nas = 0;
                    for (int k = 0; k < nsh; ++k) {
                        const iso_ao_shell_t* a = &dd->ao_shells[k];
                        double effect = 0.0;
                        for (int c = 0; c < a->ncart; ++c) {
                            double e = 0.0;
                            for (int j = 0; j < nf; ++j) e += dd->Cabs[(size_t)(a->ao + c) * nf + j] * S[j];
                            effect += e * aomag[a->ao + c];
                        }
                        if (effect < 1.0e-6 * 0.01) {
                            for (int c = 0; c < a->ncart; ++c) for (int j = 0; j < nf; ++j) aslack[j] += dd->Cabs[(size_t)(a->ao + c) * nf + j] * aomag[a->ao + c];
                        } else {
                            sact[nas++] = k;
                        }
                    }
                    const iv_t ao_full = iso_density_bound_ao(f, sall, nsh, zero, &child, A, aomag, S, acc);
                    const iv_t ao_carried = iso_density_bound_ao(f, sact, nas, aslack, &child, A, aomag, S, acc);
                    free(zero);
                    double vlo = DBL_MAX, vhi = -DBL_MAX;
                    for (int k = 0; k < samples; ++k) {
                        double x[3];
                        for (int a = 0; a < 3; ++a) {
                            const double t = (k < 8) ? ((k >> a) & 1) : (k == 8 ? 0.5 : iso_rng_f64(&rng));
                            x[a] = child.lo[a] + t * (child.hi[a] - child.lo[a]);
                        }
                        const double v = iso_value(f, x);
                        vlo = fmin(vlo, v); vhi = fmax(vhi, v);
                        checks += 4;
                        const int bad = !iv_contains(full, v) + !iv_contains(carried, v) + !iv_contains(ao_full, v) + !iv_contains(ao_carried, v);
                        fails += bad;
                        if (bad && fails < 4) {
                            printf("    FAIL %s %s size %g v %.6e group [%.6e %.6e] carried [%.6e %.6e] ao [%.6e %.6e] carried [%.6e %.6e]\n", iso_d_name[kind], "products", size, v,
                                full.lo, full.hi, carried.lo, carried.hi, ao_full.lo, ao_full.hi, ao_carried.lo, ao_carried.hi);
                        }
                    }
                    if (vhi - vlo > 1e-8) {
                        width_ratio += log(iv_width(full) / (vhi - vlo));
                        width_ratio_ao += log(iv_width(ao_full) / (vhi - vlo));
                        nratio++;
                    }
                }
            }
            printf("  %-9s %-6s %-8s %3d functions %5d groups: %ld checks, %ld outside; bound width / sampled range, geo. mean: group %.2f, AO %.2f\n",
                iso_dens_files[fi], iso_d_name[kind], "products", nf, ng, checks, fails, exp(width_ratio / fmax(1, nratio)), exp(width_ratio_ao / fmax(1, nratio)));
            EXPECT_EQ(fails, 0);
            free(sall); free(sact); free(aomag); free(acc); free(aslack);
            free(A); free(gint); free(S); free(slack); free(all); free(act);
            md_gto_iso_field_destroy(field);
            iso_dens_prod_free(&p);
        }
        iso_dens_src_free(&s);
    }
    iso_density_build_groups = false;
}


// The cache over a density reproduces dense Surface Nets on its lattice, both sheets, for every iso
// value of its interval.
UTEST(gto_iso_density, cache_serves_its_interval_exactly) {
    typedef struct { int file, kind; double iso_min, iso_max; } dcase_t;
    static const dcase_t cases[] = {
        {0, ISO_D_SCF,   0.01,  0.1},
        {0, ISO_D_TRANS, 0.002, 0.02},
        {1, ISO_D_SCF,   0.01,  0.1},
        {1, ISO_D_DIFF,  0.002, 0.02},
        {1, ISO_D_TRANS, 0.002, 0.02},
    };
    for (int ci = 0; ci < (int)(sizeof(cases) / sizeof(cases[0])); ++ci) {
        const dcase_t* dc = &cases[ci];
        iso_dens_src_t s;
        ASSERT_TRUE(iso_dens_src_load(&s, iso_dens_files[dc->file]));
        iso_dens_prod_t p;
        iso_dens_products(&p, &s, dc->kind);
        md_gto_iso_field_t* field = iso_dens_field(&s, &p);
        ASSERT_TRUE(field != NULL);

        md_gto_iso_cache_desc_t cd = {.cell_size = 0.3, .iso_min = dc->iso_min, .iso_max = dc->iso_max};
        md_gto_iso_cache_t* cache = md_gto_iso_cache_create(field, &cd, md_get_heap_allocator());
        ASSERT_TRUE(cache != NULL);
        md_gto_iso_cache_info_t info;
        md_gto_iso_cache_info(&info, cache);
        printf("  %-9s %-6s %-8s [%.3f, %.3f] h %.2f: %u bricks of %u^3 cells, octree %.3fs, corners %.3fs\n",
            iso_dens_files[dc->file], iso_d_name[dc->kind], "products", info.iso_min, info.iso_max, info.cell_size,
            info.num_bricks, info.cells_per_axis, info.seconds_octree, info.seconds_corners);

        const double isos[3] = {dc->iso_min, sqrt(dc->iso_min * dc->iso_max), dc->iso_max};
        iso_dense_t dense;
        iso_dense_init(&dense, field, &info);
        for (int k = 0; k < 3; ++k) {
            md_gto_iso_mesh_t raw;
            ASSERT_TRUE(md_gto_iso_mesh_extract(&raw, cache, &(md_gto_iso_mesh_desc_t){.iso = isos[k]}, md_get_heap_allocator()));
            int dnv[2], dnq[2];
            iso_dense_counts(&dense, isos[k], dnv, dnq);
            printf("     iso %.4f: %u + %u vertices (dense lattice %d + %d), %u + %u triangles (dense %d + %d)\n", isos[k],
                raw.sheet_vertex_count[0], raw.sheet_vertex_count[1], dnv[0], dnv[1],
                raw.sheet_index_count[0] / 3, raw.sheet_index_count[1] / 3, 2 * dnq[0], 2 * dnq[1]);
            for (int sh = 0; sh < 2; ++sh) {
                EXPECT_EQ((int)raw.sheet_vertex_count[sh], dnv[sh]);
                EXPECT_EQ((int)raw.sheet_index_count[sh], 6 * dnq[sh]);
            }
            md_gto_iso_mesh_free(&raw);
        }
        iso_dense_free(&dense);
        md_gto_iso_cache_destroy(cache);
        md_gto_iso_field_destroy(field);
        iso_dens_prod_free(&p);
        iso_dens_src_free(&s);
    }
}

// The CPU's cache and meshes of a density given as its tiles: every cell of the lattice that the surface goes through is in
// them, they are closed, on the surface of the products, and as large as the products' own.
UTEST(gto_iso_density, tiles_on_the_cpu) {
    typedef struct { int file, kind; double iso; } dcase_t;
    static const dcase_t cases[] = {
        {0, ISO_D_SCF,   0.01},
        {0, ISO_D_TRANS, 0.002},
        {1, ISO_D_SCF,   0.002},
        {1, ISO_D_SCF,   0.3},
        {1, ISO_D_DIFF,  0.002},
        {1, ISO_D_TRANS, 0.002},
    };
    test_executor_t threads = test_executor_threads(8);
    const md_executor_t* ex = test_executor(&threads);
    md_allocator_i* heap = md_get_heap_allocator();
    for (int ci = 0; ci < (int)MD_COUNTOF(cases); ++ci) {
        const dcase_t* dc = &cases[ci];
        iso_dens_src_t s;
        ASSERT_TRUE(iso_dens_src_load(&s, iso_dens_files[dc->file]));
        iso_dens_prod_t p;
        iso_dens_products(&p, &s, dc->kind);
        ASSERT_GT(p.count, 0u);
        md_gto_iso_field_t* products = iso_dens_field(&s, &p);
        md_gto_dmat_t dm;
        ASSERT_TRUE(products != NULL && iso_dens_tiles(&dm, &s, &p, 1.0e-6));
        for (int psd = dc->kind == ISO_D_SCF; psd >= 0; --psd) {
            md_gto_iso_field_t* field = md_gto_iso_field_create_dmat(&s.basis, s.xyz, 0, &dm, psd != 0, heap);
            ASSERT_TRUE(field != NULL);

            md_gto_iso_cache_t* cache = md_gto_iso_cache_create(field, &(md_gto_iso_cache_desc_t){.cell_size = 0.4, .iso_min = dc->iso, .executor = ex}, heap);
            ASSERT_TRUE(cache != NULL);
            md_gto_iso_cache_info_t info;
            md_gto_iso_cache_info(&info, cache);
            iso_dense_t dense;
            iso_dense_init(&dense, field, &info);
            int dnv[2], dnq[2];
            iso_dense_counts(&dense, dc->iso, dnv, dnq);
            iso_dense_free(&dense);
            md_gto_iso_mesh_t raw;
            ASSERT_TRUE(md_gto_iso_mesh_extract(&raw, cache, &(md_gto_iso_mesh_desc_t){.iso = dc->iso, .executor = ex}, heap));
            for (int sh = 0; sh < 2; ++sh) {
                EXPECT_EQ((int)raw.sheet_vertex_count[sh], dnv[sh]);
                EXPECT_EQ((int)raw.sheet_index_count[sh], 6 * dnq[sh]);
            }
            md_gto_iso_mesh_free(&raw);
            md_gto_iso_cache_destroy(cache);

            const md_gto_iso_surface_t of[2] = {{.field = field, .iso = dc->iso}, {.field = products, .iso = dc->iso}};
            md_gto_iso_surfaces_t m = {0};
            ASSERT_TRUE(md_gto_iso_surfaces_extract(&m, of, 2, &(md_gto_iso_surfaces_desc_t){.cell_size = 0.2, .executor = ex}, heap));
            double worst = 0.0;
            uint32_t n[2][2];
            for (int sh = 0; sh < 2; ++sh) {
                const md_gto_iso_range_t* r = &m.range[0][sh];
                n[0][sh] = r->index_count / 3;
                n[1][sh] = m.range[1][sh].index_count / 3;
                EXPECT_NEAR((double)n[0][sh], (double)n[1][sh], 0.03 * n[1][sh] + 20.0);
                for (uint32_t i = 0; i < r->vertex_count; ++i) {
                    double v, g[3];
                    md_gto_iso_field_evaluate(products, m.position + 3 * (size_t)(r->vertex_offset + i), 1, 0, &v, g);
                    worst = fmax(worst, fabs(v - (sh ? -dc->iso : dc->iso)) / sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]));
                }
                iso_mesh_t im = {0};
                md_array_push_array(im.tri, m.index + r->index_offset, r->index_count, heap);
                for (uint32_t i = 0; i < r->index_count; ++i) im.tri[i] -= r->vertex_offset;
                for (uint32_t i = 0; i < 3 * r->vertex_count; ++i) md_array_push(im.pos, (double)m.position[3 * (size_t)r->vertex_offset + i], heap);
                for (uint32_t i = 0; i < 3 * r->vertex_count; ++i) md_array_push(im.nrm, (double)m.normal[3 * (size_t)r->vertex_offset + i], heap);
                im.sheet = sh ? -1 : 1; im.iso = dc->iso; im.h = 0.2;
                if (r->index_count) {
                    iso_metrics_t q;
                    iso_mesh_metrics(&q, &im, &products->f);
                    EXPECT_EQ(q.boundary_edges, 0);
                    EXPECT_GT(q.orient_ok, 0.99);
                }
                iso_mesh_free(&im);
            }
            printf("  %-9s %-6s iso %.3f%s: %u bricks, octree %.3fs, corners %.3fs; %u + %u triangles, of the products %u + %u, at most %.1e bohr off\n", iso_dens_files[dc->file],
                iso_d_name[dc->kind], dc->iso, psd ? ", psd" : "", info.num_bricks, info.seconds_octree, info.seconds_corners, n[0][0], n[0][1], n[1][0], n[1][1], worst);
            EXPECT_GT(n[0][0], 100u);
            if (dc->kind == ISO_D_SCF) EXPECT_EQ(n[0][1], 0u);
            EXPECT_LT(worst, 5.0e-3);
            md_gto_iso_surfaces_free(&m);
            md_gto_iso_field_destroy(field);
        }
        md_gto_dmat_free(&dm);
        md_gto_iso_field_destroy(products);
        iso_dens_prod_free(&p);
        iso_dens_src_free(&s);
    }
}

UTEST(gto_iso_density, display_meshes_are_closed_and_on_the_surface) {
    typedef struct { int file, kind; double iso; } dcase_t;
    static const dcase_t cases[] = {
        {1, ISO_D_SCF,   0.002},
        {1, ISO_D_SCF,   0.05},
        {1, ISO_D_DIFF,  0.002},
        {1, ISO_D_TRANS, 0.002},
    };
    const double h = 0.15;
    for (int ci = 0; ci < (int)(sizeof(cases) / sizeof(cases[0])); ++ci) {
        const dcase_t* dc = &cases[ci];
        iso_dens_src_t s;
        ASSERT_TRUE(iso_dens_src_load(&s, iso_dens_files[dc->file]));
        iso_dens_prod_t p;
        iso_dens_products(&p, &s, dc->kind);
        md_gto_iso_field_t* field = iso_dens_field(&s, &p);
        ASSERT_TRUE(field != NULL);
        md_tick_t t0 = md_tick_now();
        md_gto_iso_cache_t* cache = md_gto_iso_cache_create(field, &(md_gto_iso_cache_desc_t){.cell_size = h, .iso_min = dc->iso}, md_get_heap_allocator());
        const double t_cache = iso_seconds_since(t0);
        ASSERT_TRUE(cache != NULL);
        md_gto_iso_cache_info_t info;
        md_gto_iso_cache_info(&info, cache);

        md_gto_iso_mesh_t raw, q;
        t0 = md_tick_now();
        ASSERT_TRUE(md_gto_iso_mesh_extract(&raw, cache, &(md_gto_iso_mesh_desc_t){.iso = dc->iso}, md_get_heap_allocator()));
        const double t_raw = iso_seconds_since(t0);
        t0 = md_tick_now();
        ASSERT_TRUE(md_gto_iso_mesh_extract(&q, cache, &(md_gto_iso_mesh_desc_t){.iso = dc->iso, .project_iterations = 8, .relax_iterations = 3}, md_get_heap_allocator()));
        const double t_q = iso_seconds_since(t0);
        printf("  %-9s %-6s iso %.3f h %.2f: cache %.3fs (octree %.3fs, %u bricks, corners %.3fs), raw mesh %.3fs, display %.3fs, %u vertices, %u triangles\n",
            iso_dens_files[dc->file], iso_d_name[dc->kind], dc->iso, h, t_cache, info.seconds_octree, info.num_bricks, info.seconds_corners,
            t_raw, t_q, q.vertex_count, q.index_count / 3);
        EXPECT_EQ(raw.vertex_count, q.vertex_count);
        EXPECT_EQ(raw.index_count, q.index_count);
        EXPECT_GT(q.vertex_count, 0u);
        for (int sh = 0; sh < 2; ++sh) {
            if (!q.sheet_vertex_count[sh]) continue;
            iso_mesh_t mr, mq;
            iso_api_sheet(&mr, &raw, sh, dc->iso, h);
            iso_api_sheet(&mq, &q, sh, dc->iso, h);
            iso_metrics_t er, eq;
            iso_mesh_metrics(&er, &mr, &field->f);
            iso_mesh_metrics(&eq, &mq, &field->f);
            printf("     sheet %c raw      ", sh == 0 ? '+' : '-'); iso_print_metrics("", &er);
            printf("     sheet %c display  ", sh == 0 ? '+' : '-'); iso_print_metrics("", &eq);
            EXPECT_EQ(eq.boundary_edges, 0);
            EXPECT_EQ(eq.euler, er.euler);
            EXPECT_GT(er.orient_ok, 0.99);
            EXPECT_GT(eq.orient_ok, 0.99);
            EXPECT_LT(eq.dev_rms, 0.05);
            iso_mesh_free(&mr);
            iso_mesh_free(&mq);
        }
        md_gto_iso_mesh_free(&raw);
        md_gto_iso_mesh_free(&q);
        md_gto_iso_cache_destroy(cache);
        md_gto_iso_field_destroy(field);
        iso_dens_prod_free(&p);
        iso_dens_src_free(&s);
    }
}


// desc.defer_corners: the caller evaluates brick ranges, here from threads, and gets the same cache.
typedef struct iso_range_job_t { md_gto_iso_cache_t* cache; uint32_t first, count; } iso_range_job_t;
static void iso_range_job(void* p) { iso_range_job_t* j = (iso_range_job_t*)p; md_gto_iso_cache_evaluate(j->cache, j->first, j->count); }

UTEST(gto_iso_density, deferred_corners_from_threads) {
    iso_dens_src_t s;
    ASSERT_TRUE(iso_dens_src_load(&s, "amide.h5"));
    iso_dens_prod_t p;
    iso_dens_products(&p, &s, ISO_D_SCF);
    md_gto_iso_field_t* field = iso_dens_field(&s, &p);
    ASSERT_TRUE(field != NULL);
    md_gto_iso_cache_desc_t cd = {.cell_size = 0.2, .iso_min = 0.002, .iso_max = 0.02};
    md_gto_iso_cache_t* ref = md_gto_iso_cache_create(field, &cd, md_get_heap_allocator());
    cd.defer_corners = true;
    md_gto_iso_cache_t* def = md_gto_iso_cache_create(field, &cd, md_get_heap_allocator());
    ASSERT_TRUE(ref && def);
    md_gto_iso_cache_info_t info;
    md_gto_iso_cache_info(&info, def);
    enum { T = 4 };
    iso_range_job_t jobs[T];
    md_thread_t* th[T];
    const uint32_t per = (info.num_bricks + T - 1) / T;
    md_tick_t t0 = md_tick_now();
    for (int k = 0; k < T; ++k) {
        jobs[k] = (iso_range_job_t){def, k * per, per};
        th[k] = md_thread_create(iso_range_job, &jobs[k]);
    }
    for (int k = 0; k < T; ++k) md_thread_join(th[k]);
    printf("  %u bricks over %d threads: %.3fs (one thread: %.3fs)\n", info.num_bricks, T, iso_seconds_since(t0), ref->seconds_corners);
    ASSERT_EQ(ref->store.num_bricks, def->store.num_bricks);
    long diff = 0;
    for (size_t i = 0; i < 125 * (size_t)ref->store.num_bricks; ++i) {
        const float a = ref->store.corner[i], b = def->store.corner[i];
        diff += !((a == b) || (a != a && b != b));
    }
    EXPECT_EQ(diff, 0);
    md_gto_iso_mesh_t ma, mb;
    ASSERT_TRUE(md_gto_iso_mesh_extract(&ma, ref, &(md_gto_iso_mesh_desc_t){.iso = 0.005}, md_get_heap_allocator()));
    ASSERT_TRUE(md_gto_iso_mesh_extract(&mb, def, &(md_gto_iso_mesh_desc_t){.iso = 0.005}, md_get_heap_allocator()));
    EXPECT_EQ(ma.vertex_count, mb.vertex_count);
    EXPECT_EQ(ma.index_count, mb.index_count);
    md_gto_iso_mesh_free(&ma);
    md_gto_iso_mesh_free(&mb);
    md_gto_iso_cache_destroy(ref);
    md_gto_iso_cache_destroy(def);
    md_gto_iso_field_destroy(field);
    iso_dens_prod_free(&p);
    iso_dens_src_free(&s);
}

// An orbital as a one-function linear "density" (GTO_ISO_REPORT=1): does the AO-form bound, which a
// unified GPU pipeline would use for both kinds, keep as few bricks as the orbital GROUP bound?
UTEST(gto_iso_density, orbital_as_linear_term) {
    if (!iso_report()) { printf("  (GTO_ISO_REPORT=1 to run)\n"); return; }
    const double h = 0.15;
    for (int ci = 0; ci < ISO_NUM_CASES; ++ci) {
        const iso_case_t* tc = &iso_cases[ci];
        iso_api_case_t c;
        ASSERT_TRUE(iso_api_load(&c, tc));
        const iso_term_t term = {1.0, 0, -1};
        md_gto_iso_field_t* lin = iso_density_create(&c.basis, c.xyz, 0, c.coeff, 1, &term, 1, md_get_heap_allocator(), "linear");
        ASSERT_TRUE(lin != NULL);
        iso_octree_t og, oa;
        iso_octree_build_range(&og, &c.field->f, tc->iso, tc->iso, 4.0 * h, ISO_BOUND_SHELL, 0, 0.0, NULL);
        iso_octree_build_range(&oa, &lin->f, tc->iso, tc->iso, 4.0 * h, ISO_BOUND_SHELL, 0, 0.0, NULL);
        long vg = 0, va = 0;
        for (int l = 0; l <= og.L; ++l) vg += og.visited[l];
        for (int l = 0; l <= oa.L; ++l) va += oa.visited[l];
        // the AO form must keep every brick the dense lattice needs: compare with the GROUP set
        iso_map_t gm;
        iso_map_init(&gm, (uint32_t)md_array_size(oa.leaves) + 1);
        for (size_t i = 0; i < md_array_size(oa.leaves); ++i) iso_map_put(&gm, iso_key3(oa.leaves[i].x, oa.leaves[i].y, oa.leaves[i].z), 1);
        int missing = 0;
        for (size_t i = 0; i < md_array_size(og.leaves); ++i) { uint32_t v; missing += !iso_map_get(&gm, iso_key3(og.leaves[i].x, og.leaves[i].y, og.leaves[i].z), &v); }
        printf("  %-13s GROUP %5d bricks (%6ld nodes, %.3fs) | AO form %5d bricks (%6ld nodes, %.3fs) | %+5.1f%% bricks, %d GROUP bricks not in AO set\n",
            tc->name, (int)md_array_size(og.leaves), vg, og.seconds, (int)md_array_size(oa.leaves), va, oa.seconds,
            100.0 * ((double)md_array_size(oa.leaves) / md_array_size(og.leaves) - 1.0), missing);
        iso_map_free(&gm);
        iso_octree_free(&og);
        iso_octree_free(&oa);
        md_gto_iso_field_destroy(lin);
        iso_api_free(&c);
    }
}

// =============================================================================================
// GPU: the same pipeline on md_gpu (shaders/gto_iso.slang)
// =============================================================================================
//
// The production shape the CPU experiments pointed at: GROUP bound only, octree stopped at 4^3
// cell bricks, bricks filled densely. One launch per octree level, then per brick / cell /
// vertex / quad. Every launch after the first is sized by a device-side count (iso_grid writes
// the indirect grid); the host reads back once, the brick count after the octree, to size the
// mesh buffers.

// =============================================================================================
// Average local ionization energy (md_qm_alie_orbitals): the weights, and I(r) from two product fields
// =============================================================================================
#include <md_qm.h>

typedef struct iso_alie_t {
    md_gto_iso_field_t* rho;    // sum n |phi|^2
    md_gto_iso_field_t* num;    // sum n |e| |phi|^2
    double homo;                // |e| of the least bound occupied orbital, hartree
    size_t count;
} iso_alie_t;

static bool iso_alie_make(iso_alie_t* a, const iso_dens_src_t* s) {
    memset(a, 0, sizeof(*a));
    double *rows = NULL, *w = NULL, *we = NULL;
    size_t na = 0;
    a->count = md_qm_alie_orbitals(&rows, &w, &we, &na, &s->t.sys, md_get_heap_allocator());
    if (!a->count || na != s->num_ao) return false;
    a->homo = DBL_MAX;
    for (size_t k = 0; k < a->count; ++k) a->homo = fmin(a->homo, we[k] / w[k]);
    a->rho = md_gto_iso_field_create_products(&s->basis, s->xyz, 0, rows, NULL, w, a->count, md_get_heap_allocator());
    a->num = md_gto_iso_field_create_products(&s->basis, s->xyz, 0, rows, NULL, we, a->count, md_get_heap_allocator());
    md_free(md_get_heap_allocator(), rows, sizeof(double) * a->count * na);
    md_free(md_get_heap_allocator(), w, sizeof(double) * a->count);
    md_free(md_get_heap_allocator(), we, sizeof(double) * a->count);
    return a->rho && a->num;
}

static void iso_alie_free(iso_alie_t* a) {
    if (a->rho) md_gto_iso_field_destroy(a->rho);
    if (a->num) md_gto_iso_field_destroy(a->num);
    memset(a, 0, sizeof(*a));
}

UTEST(qm_alie, orbitals_and_limits) {
    static const char* files[] = {"h2o.h5", "amide.h5"};
    for (int fi = 0; fi < 2; ++fi) {
        iso_dens_src_t s;
        ASSERT_TRUE(iso_dens_src_load_ex(&s, files[fi], false));
        ASSERT_TRUE(md_qm_alie_available(&s.t.sys));
        double *rows = NULL, *w = NULL, *we = NULL;
        size_t na = 0;
        const size_t count = md_qm_alie_orbitals(&rows, &w, &we, &na, &s.t.sys, md_get_heap_allocator());
        ASSERT_GT(count, 0u);
        // the same orbitals and weights as the total density's
        double *drows = NULL, *dw = NULL;
        size_t dna = 0;
        const size_t dcount = md_qm_density_orbitals(&drows, &dw, &dna, &s.t.sys, MD_STR_LIT("orbital/total/density"), md_get_heap_allocator());
        ASSERT_EQ(count, dcount);
        EXPECT_EQ(0, memcmp(rows, drows, sizeof(double) * count * na));
        EXPECT_EQ(0, memcmp(w, dw, sizeof(double) * count));
        // closed shell: n = 2 and the energy weights 2 |e| of the occupied orbitals in order
        double* e = (double*)calloc(s.num_mo, sizeof(double));
        ASSERT_EQ(qm_test_series(e, s.num_mo, &s.t, MD_STR_LIT("orbital/alpha/energy")), s.num_mo);
        size_t k = 0;
        for (size_t m = 0; m < s.num_mo && k < count; ++m) {
            if (s.occ[m] == 0.0) continue;
            EXPECT_NEAR(w[k], 2.0, 1e-12);
            EXPECT_NEAR(we[k], 2.0 * fabs(e[m]), 1e-12);
            ++k;
        }
        EXPECT_EQ(k, count);
        free(e);
        md_free(md_get_heap_allocator(), rows, sizeof(double) * count * na);
        md_free(md_get_heap_allocator(), w, sizeof(double) * count);
        md_free(md_get_heap_allocator(), we, sizeof(double) * count);
        md_free(md_get_heap_allocator(), drows, sizeof(double) * dcount * dna);
        md_free(md_get_heap_allocator(), dw, sizeof(double) * dcount);

        // I(r): between |e_HOMO| and the deepest |e| everywhere, and on the 0.001 isodensity surface in the
        // usual 0.3 - 0.8 hartree. Not |e_HOMO| far out, as it would be with exact orbitals: in a gaussian basis
        // the tails are the most diffuse primitives' (and the evaluation cutoff's), so far from the molecule
        // I(r) means nothing (water 8.7 bohr out, rho 7e-12: 0.49 against |e_HOMO| 0.29)
        iso_alie_t a;
        ASSERT_TRUE(iso_alie_make(&a, &s));
        enum { N = 2000 };
        iso_rng_t rng = {11};
        double* pd = (double*)malloc(sizeof(double) * 3 * N);
        float* pts = (float*)malloc(sizeof(float) * 3 * N);
        iso_dens_points(pd, N, &s, &rng);
        for (int i = 0; i < 3 * N; ++i) pts[i] = (float)pd[i];
        double* r = (double*)malloc(sizeof(double) * N);
        double* q = (double*)malloc(sizeof(double) * N);
        md_gto_iso_field_evaluate(a.rho, pts, N, 0, r, NULL);
        md_gto_iso_field_evaluate(a.num, pts, N, 0, q, NULL);
        double imin = DBL_MAX, imax = 0.0;
        for (int i = 0; i < N; ++i) {
            if (!(r[i] > 1e-12)) continue;
            const double I = q[i] / r[i];
            imin = fmin(imin, I);
            imax = fmax(imax, I);
        }
        EXPECT_GE(imin, a.homo * (1.0 - 1e-6));
        // on the 0.001 au isodensity surface
        md_gto_iso_cache_t* cache = md_gto_iso_cache_create(a.rho, &(md_gto_iso_cache_desc_t){.cell_size = 0.3, .iso_min = 0.001}, md_get_heap_allocator());
        ASSERT_TRUE(cache != NULL);
        md_gto_iso_mesh_t m;
        ASSERT_TRUE(md_gto_iso_mesh_extract(&m, cache, &(md_gto_iso_mesh_desc_t){.iso = 0.001, .project_iterations = 8, .relax_iterations = 2}, md_get_heap_allocator()));
        const size_t nv = m.sheet_vertex_count[0];
        double* rv = (double*)malloc(sizeof(double) * nv);
        double* qv = (double*)malloc(sizeof(double) * nv);
        const float* sp = m.position + 3 * (size_t)m.sheet_vertex_offset[0];
        md_gto_iso_field_evaluate(a.rho, sp, nv, 0, rv, NULL);
        md_gto_iso_field_evaluate(a.num, sp, nv, 0, qv, NULL);
        double smin = DBL_MAX, smax = 0.0, rdev = 0.0;
        for (size_t i = 0; i < nv; ++i) {
            const double I = qv[i] / rv[i];
            smin = fmin(smin, I);
            smax = fmax(smax, I);
            rdev = fmax(rdev, fabs(rv[i] - 0.001) / 0.001);
        }
        printf("  %-9s %zu occupied, |e_HOMO| %.4f Eh: I(r) at %d points %.4f .. %.4f; on rho = 0.001 (%zu vertices, rho within %.0e) %.4f .. %.4f Eh (%.2f .. %.2f eV)\n",
               files[fi], a.count, a.homo, N, imin, imax, nv, rdev, smin, smax, smin * 27.211386, smax * 27.211386);
        EXPECT_GE(smin, a.homo * (1.0 - 1e-6));
        EXPECT_GT(smin, 0.2);
        EXPECT_LT(smax, 1.0);
        free(rv); free(qv);
        md_gto_iso_mesh_free(&m);
        md_gto_iso_cache_destroy(cache);
        free(r); free(q); free(pd); free(pts);
        iso_alie_free(&a);
        iso_dens_src_free(&s);
    }
}

// The density scale length (md_qm_density_scale_length): its limits, and on the 0.001 au isodensity surface what it
// is there - how far the surface moves along its normal per relative change of the density: a step of eps L outward
// from a vertex lands where rho is c (1 - eps), to second order in eps. With the total density's field and its
// gradient in double (md_gto_iso_field_evaluate), as the CPU path of viamd's surface field takes them.
UTEST(qm_density_scale_length, limits_and_surface) {
    // limits: a single exponential e^(-2 r) has |grad rho| = 2 rho, L = 1/2 everywhere; the cap, the floor
    EXPECT_NEAR(md_qm_density_scale_length(1.0e-3, 4.0e-6, 0.0, 0.0), 0.5, 1e-12);
    EXPECT_EQ(md_qm_density_scale_length(1.0e-3, 0.0, 0.0, 100.0), 100.0);
    EXPECT_EQ(md_qm_density_scale_length(1.0e-3, 1.0e-12, 0.0, 100.0), 100.0);
    EXPECT_EQ(md_qm_density_scale_length(1.0e-3, 0.0, 0.0, 0.0), (double)FLT_MAX);
    EXPECT_EQ(md_qm_density_scale_length(1.0e-5, 1.0, 1.0e-4, 0.0), 0.0);
    EXPECT_EQ(md_qm_density_scale_length(0.0, 1.0, 0.0, 0.0), 0.0);

    static const char* files[] = {"h2o.h5", "amide.h5"};
    for (int fi = 0; fi < 2; ++fi) {
        iso_dens_src_t s;
        ASSERT_TRUE(iso_dens_src_load_ex(&s, files[fi], false));
        ASSERT_TRUE(md_qm_density_available(&s.t.sys));
        double *rows = NULL, *w = NULL;
        size_t na = 0;
        const size_t count = md_qm_density_orbitals(&rows, &w, &na, &s.t.sys, MD_STR_LIT("orbital/total/density"), md_get_heap_allocator());
        ASSERT_GT(count, 0u);
        md_gto_iso_field_t* rho = md_gto_iso_field_create_products(&s.basis, s.xyz, 0, rows, NULL, w, count, md_get_heap_allocator());
        md_free(md_get_heap_allocator(), rows, sizeof(double) * count * na);
        md_free(md_get_heap_allocator(), w, sizeof(double) * count);
        ASSERT_TRUE(rho != NULL);

        const double c = 0.001;
        md_gto_iso_cache_t* cache = md_gto_iso_cache_create(rho, &(md_gto_iso_cache_desc_t){.cell_size = 0.3, .iso_min = c}, md_get_heap_allocator());
        ASSERT_TRUE(cache != NULL);
        md_gto_iso_mesh_t m;
        ASSERT_TRUE(md_gto_iso_mesh_extract(&m, cache, &(md_gto_iso_mesh_desc_t){.iso = c, .project_iterations = 8, .relax_iterations = 2}, md_get_heap_allocator()));
        const size_t nv = m.sheet_vertex_count[0];
        ASSERT_GT(nv, 100u);
        const float* sp = m.position + 3 * (size_t)m.sheet_vertex_offset[0];
        double* r = (double*)malloc(sizeof(double) * nv);
        double* g = (double*)malloc(sizeof(double) * 3 * nv);
        double* L = (double*)malloc(sizeof(double) * nv);
        float* step = (float*)malloc(sizeof(float) * 3 * nv);
        double* rs = (double*)malloc(sizeof(double) * nv);
        md_gto_iso_field_evaluate(rho, sp, nv, 0, r, g);
        const double eps = 0.02;
        double lmin = DBL_MAX, lmax = 0.0, lsum = 0.0;
        for (size_t i = 0; i < nv; ++i) {
            const double* gi = g + 3 * i;
            const double gn = sqrt(gi[0] * gi[0] + gi[1] * gi[1] + gi[2] * gi[2]);
            L[i] = md_qm_density_scale_length(r[i], gn * gn, 0.0, 100.0);
            lmin = fmin(lmin, L[i]); lmax = fmax(lmax, L[i]); lsum += L[i];
            // outward: down the gradient, by eps L
            for (int k = 0; k < 3; ++k) step[3 * i + k] = (float)((double)sp[3 * i + k] - gi[k] / gn * eps * L[i]);
        }
        md_gto_iso_field_evaluate(rho, step, nv, 0, rs, NULL);
        double worst = 0.0;
        for (size_t i = 0; i < nv; ++i) {
            // rho(x + eps L n) / rho(x) = 1 - eps + O(eps^2): the second order term over eps
            const double rel = (rs[i] / r[i] - (1.0 - eps)) / eps;
            worst = fmax(worst, fabs(rel));
        }
        printf("  %-9s rho/|grad rho| on rho = %.3f (%zu vertices): %.3f .. %.3f bohr, mean %.3f; a step of %.2f L outward changes rho by -%.2f within %.1e of it\n",
               files[fi], c, nv, lmin, lmax, lsum / (double)nv, eps, eps, worst * eps);
        // where the surface is, the density falls by e over about half a bohr to a bohr
        EXPECT_GT(lmin, 0.2);
        EXPECT_LT(lmax, 2.0);
        // the first order relation holds to the second order term (curvature of ln rho times eps L^2), a few percent
        EXPECT_LT(worst, 0.05);
        free(r); free(g); free(L); free(step); free(rs);
        md_gto_iso_mesh_free(&m);
        md_gto_iso_cache_destroy(cache);
        md_gto_iso_field_destroy(rho);
        iso_dens_src_free(&s);
    }
}

// Local electron attachment energy (md_qm_attachment_orbitals): the bound virtuals, each closed shell spatial
// orbital twice (Brinck et al. 2016, eq. 10 and Table S1), E(r) <= 0, nothing when no virtual is bound. Checked
// against the paper's Table S4 (CH3Cl -0.28, CH2FCl -0.54, CHF2Cl -1.14, CF3Cl -2.45 eV at the chlorine sigma
// hole, 0.004 au) with B3LYP/6-31+G(d,p) Molden files from PySCF: -0.293, -0.542, -1.142, -2.451 eV.
UTEST(qm_leae, orbitals_and_sign) {
    static const char* files[] = {"h2o.h5", "amide.h5", "mol.h5"};
    for (int fi = 0; fi < 3; ++fi) {
        iso_dens_src_t s;
        ASSERT_TRUE(iso_dens_src_load_ex(&s, files[fi], false));
        double* e = (double*)calloc(s.num_mo, sizeof(double));
        ASSERT_EQ(qm_test_series(e, s.num_mo, &s.t, MD_STR_LIT("orbital/alpha/energy")), s.num_mo);
        size_t bound = 0;
        for (size_t m = 0; m < s.num_mo; ++m) bound += s.occ[m] == 0.0 && e[m] < 0.0;
        EXPECT_EQ(md_qm_attachment_available(&s.t.sys), bound > 0);
        double *rows = NULL, *w = NULL;
        size_t na = 0;
        const size_t count = md_qm_attachment_orbitals(&rows, &w, &na, &s.t.sys, md_get_heap_allocator());
        EXPECT_EQ(count, bound);
        printf("  %-9s %zu bound virtual orbitals", files[fi], bound);
        if (count) {
            // closed shell: each bound virtual once, weight 2 e, in order, its own coefficients
            size_t k = 0;
            for (size_t m = 0; m < s.num_mo && k < count; ++m) {
                if (!(s.occ[m] == 0.0 && e[m] < 0.0)) continue;
                EXPECT_NEAR(w[k], 2.0 * e[m], 1e-12);
                EXPECT_EQ(0, memcmp(rows + k * na, s.C + m * s.num_ao, sizeof(double) * na));
                printf(" %.3f eV", e[m] * 27.211386);
                ++k;
            }
            // E(r) <= 0 at random points
            double *dr = NULL, *dw = NULL;
            size_t dna = 0;
            const size_t dn = md_qm_density_orbitals(&dr, &dw, &dna, &s.t.sys, MD_STR_LIT("orbital/total/density"), md_get_heap_allocator());
            md_gto_iso_field_t* rho = md_gto_iso_field_create_products(&s.basis, s.xyz, 0, dr, NULL, dw, dn, md_get_heap_allocator());
            md_gto_iso_field_t* num = md_gto_iso_field_create_products(&s.basis, s.xyz, 0, rows, NULL, w, count, md_get_heap_allocator());
            enum { N = 1000 };
            iso_rng_t rng = {5};
            double* pd = (double*)malloc(sizeof(double) * 3 * N);
            float* pts = (float*)malloc(sizeof(float) * 3 * N);
            iso_dens_points(pd, N, &s, &rng);
            for (int i = 0; i < 3 * N; ++i) pts[i] = (float)pd[i];
            double r[N], q[N];
            md_gto_iso_field_evaluate(rho, pts, N, 0, r, NULL);
            md_gto_iso_field_evaluate(num, pts, N, 0, q, NULL);
            int positive = 0;
            for (int i = 0; i < N; ++i) positive += q[i] > 0.0;
            EXPECT_EQ(positive, 0);
            md_gto_iso_field_destroy(rho);
            md_gto_iso_field_destroy(num);
            md_free(md_get_heap_allocator(), dr, sizeof(double) * dn * dna);
            md_free(md_get_heap_allocator(), dw, sizeof(double) * dn);
            md_free(md_get_heap_allocator(), rows, sizeof(double) * count * na);
            md_free(md_get_heap_allocator(), w, sizeof(double) * count);
            free(pd); free(pts);
        }
        printf("\n");
        free(e);
        iso_dens_src_free(&s);
    }
}

// =============================================================================================
// Electron localization function: tau through the derivative basis, ELF and LOL (md_qm)
// =============================================================================================

#include <md_molden.h>

// A Molden file of test_data/molden into a fresh system, and its atoms in bohr (3 per atom, malloc)
static bool elf_molden_load(vlx_test_t* t, float** xyz, size_t* num_atoms, const char* file) {
    char path[512];
    snprintf(path, sizeof(path), MD_UNITTEST_DATA_DIR "/molden/%s", file);
    qm_test_init(t, MD_MEGABYTES(64));
    if (!md_molden_system_init_from_file(&t->sys, &t->state, md_str_from_cstr(path), NULL)) return false;
    *num_atoms = t->sys.atom.count;
    *xyz = (float*)malloc(sizeof(float) * 3 * *num_atoms);
    return vlx_test_atom_xyz_bohr(*xyz, 3 * *num_atoms, t) == *num_atoms;
}

// The gradient of an orbital, as the three orbitals over the derivative basis md_gto_orbital_gradients makes, is
// the gradient md_gto_iso computes analytically - to the float rounding of the derivative shells' contraction
// coefficients a_p c_p. A basis with g functions has no derivative basis (its derivatives need h functions).
UTEST(qm_elf, derivative_basis_is_exact) {
    static const char* files[] = {"h2o.h5", "amide.h5"};
    for (int fi = 0; fi < 2; ++fi) {
        iso_dens_src_t s;
        ASSERT_TRUE(iso_dens_src_load_ex(&s, files[fi], false));
        md_gto_basis_t db = {0};
        ASSERT_TRUE(md_gto_basis_derivative(&db, &s.basis, md_get_heap_allocator()));
        size_t nd = 0;
        ASSERT_EQ(md_gto_orbital_gradients(NULL, &nd, NULL, 0, 0, &s.basis), 0u);
        EXPECT_EQ(nd, md_gto_basis_num_ao(&db));
        for (uint32_t k = 1; k < db.num_shells; ++k) {
            const md_gto_shell_t* a = &db.shells[k - 1];
            const md_gto_shell_t* b = &db.shells[k];
            EXPECT_TRUE(a->l < b->l || (a->l == b->l && a->atom_idx <= b->atom_idx));   // ordered as a basis is
        }
        const size_t nm = s.num_mo < 8 ? s.num_mo : 8;
        double* G = (double*)malloc(sizeof(double) * 3 * nm * nd);
        ASSERT_EQ(md_gto_orbital_gradients(G, &nd, s.C, s.num_ao, nm, &s.basis), 3 * nm);

        enum { N = 600 };
        iso_rng_t rng = {7};
        double* pd = (double*)malloc(sizeof(double) * 3 * N);
        float* pts = (float*)malloc(sizeof(float) * 3 * N);
        iso_dens_points(pd, N, &s, &rng);
        for (int i = 0; i < 3 * N; ++i) pts[i] = (float)pd[i];
        double* v = (double*)malloc(sizeof(double) * N);
        double* g = (double*)malloc(sizeof(double) * 3 * N);
        double* dv = (double*)malloc(sizeof(double) * N);
        double worst = 0.0;
        for (size_t m = 0; m < nm; ++m) {
            md_gto_iso_field_t* f = md_gto_iso_field_create(&s.basis, s.xyz, 0, s.C + m * s.num_ao, md_get_heap_allocator());
            ASSERT_TRUE(f != NULL);
            md_gto_iso_field_evaluate(f, pts, N, 0, v, g);
            double gmax = 0.0, err = 0.0;
            for (int d = 0; d < 3; ++d) {
                md_gto_iso_field_t* fd = md_gto_iso_field_create(&db, s.xyz, 0, G + (3 * m + d) * nd, md_get_heap_allocator());
                ASSERT_TRUE(fd != NULL);
                md_gto_iso_field_evaluate(fd, pts, N, 0, dv, NULL);
                for (int i = 0; i < N; ++i) {
                    err  = fmax(err, dv[i] == dv[i] ? fabs(dv[i] - g[3 * i + d]) : INFINITY);
                    gmax = fmax(gmax, fabs(g[3 * i + d]));
                }
                md_gto_iso_field_destroy(fd);
            }
            worst = fmax(worst, err / gmax);
            md_gto_iso_field_destroy(f);
        }
        printf("  %-9s %u shells -> %u, %zu AOs -> %zu: d psi from the derivative basis against grad psi, max relative %.1e\n",
               files[fi], s.basis.num_shells, db.num_shells, s.num_ao, nd, worst);
        EXPECT_LT(worst, 1.0e-6);
        free(G); free(pd); free(pts); free(v); free(g); free(dv);
        md_gto_basis_free(&db, md_get_heap_allocator());
        iso_dens_src_free(&s);
    }

    // a g shell: no derivative basis
    md_gto_shell_t sh[2] = {{0, 0, 1, 0}, {0, 1, 1, MD_GTO_MAX_ANGULAR_MOMENTUM}};
    float alpha[2] = {1.0f, 0.5f}, coeff[2] = {1.0f, 1.0f};
    const md_gto_basis_t gb = {2, 2, sh, alpha, coeff};
    md_gto_basis_t db = {0};
    EXPECT_FALSE(md_gto_basis_derivative(&db, &gb, md_get_heap_allocator()));
    size_t nd = 0;
    EXPECT_EQ(md_gto_orbital_gradients(NULL, &nd, NULL, 0, 0, &gb), 0u);
}

// ELF and LOL: the uniform electron gas gives 1/2; one orbital alone gives ELF = 1 (He); tau >= the von Weizsacker
// tau_W = |grad rho|^2 / (8 rho) everywhere; a closed shell's ELF is its two spins' (Kohout and Savin); and an
// open shell's (the OH radical, UHF/6-31G*, spherical d) is PySCF's at eight points, computed there with its own
// AO evaluation (pyscf.dft.numint, PySCF 2.14) from the same Molden file.
UTEST(qm_elf, limits_and_reference) {
    // the uniform gas: D = D0
    const double rho = 0.3, cf = 0.3 * pow(3.0 * M_PI * M_PI, 2.0 / 3.0), cs = 0.3 * pow(6.0 * M_PI * M_PI, 2.0 / 3.0);
    EXPECT_NEAR(md_qm_elf_closed_shell(rho, 0.0, cf * pow(rho, 5.0 / 3.0), 0.0, 0.0), 0.5, 1e-12);
    EXPECT_NEAR(md_qm_elf(rho, 0.0, cs * pow(rho, 5.0 / 3.0), 0.0, 0.0, 0.0, 0.0, 0.0), 0.5, 1e-12);
    EXPECT_NEAR(md_qm_lol_closed_shell(rho, cf * pow(rho, 5.0 / 3.0), 0.0), 0.5, 1e-12);
    EXPECT_NEAR(md_qm_elf_closed_shell(rho, 8.0 * rho * 0.2, 0.2, 0.0, 0.0), 1.0, 1e-12);   // tau = tau_W: D = 0
    EXPECT_EQ(md_qm_elf_closed_shell(1e-7, 0.0, 1.0, 1e-6, 0.0), 0.0);                      // below rho_min
    // d_min (Multiwfn's D + 1e-5): of no matter where D0 is large, ELF to 0 where D0 is small against it
    EXPECT_NEAR(md_qm_elf_closed_shell(1.0, 8.0 * 0.2, 0.2, 0.0, MD_QM_ELF_D_MIN), 1.0 / (1.0 + pow(MD_QM_ELF_D_MIN / cf, 2.0)), 1e-12);
    EXPECT_LT(md_qm_elf_closed_shell(1e-5, 8.0 * 1e-5 * 0.2, 0.2, 0.0, MD_QM_ELF_D_MIN), 1e-3);
    EXPECT_EQ(md_qm_lol_closed_shell(1e-7, 1.0, 1e-6), 0.0);

    // He: one occupied orbital, so tau = tau_W and ELF = 1 wherever there is density
    {
        vlx_test_t t;
        float* xyz = NULL;
        size_t na = 0;
        ASSERT_TRUE(elf_molden_load(&t, &xyz, &na, "he_ccpvdz.molden"));
        ASSERT_TRUE(md_qm_kinetic_available(&t.sys));
        enum { N = 1000 };
        iso_rng_t rng = {3};
        float* p = (float*)malloc(sizeof(float) * 3 * N);
        for (int i = 0; i < 3 * N; ++i) p[i] = xyz[i % 3] + (float)iso_rng_range(&rng, -3.0, 3.0);
        double* elf = (double*)malloc(sizeof(double) * N);
        ASSERT_EQ(md_qm_elf_evaluate(elf, NULL, p, N, 0, &t.sys, xyz, 0, 1e-6, 0.0), (size_t)N);
        double worst = 0.0;
        int kept = 0;
        for (int i = 0; i < N; ++i) {
            if (elf[i] == 0.0) continue;    // below rho_min
            worst = fmax(worst, fabs(elf[i] - 1.0));
            ++kept;
        }
        printf("  he_ccpvdz  ELF at %d points with rho > 1e-6: max |ELF - 1| %.1e\n", kept, worst);
        EXPECT_GT(kept, N / 2);
        EXPECT_LT(worst, 1e-9);
        free(p); free(elf); free(xyz);
        qm_test_free(&t);
    }

    // water and an amide: tau >= tau_W, ELF and LOL in [0, 1], and the closed shell form is the spin form
    static const char* files[] = {"h2o.h5", "amide.h5"};
    for (int fi = 0; fi < 2; ++fi) {
        iso_dens_src_t s;
        ASSERT_TRUE(iso_dens_src_load_ex(&s, files[fi], false));
        ASSERT_TRUE(md_qm_kinetic_available(&s.t.sys));
        double *rr = NULL, *rw = NULL, *kr = NULL, *kw = NULL;
        size_t rna = 0, kna = 0;
        md_gto_basis_t db = {0};
        const size_t rn = md_qm_density_orbitals(&rr, &rw, &rna, &s.t.sys, MD_STR_LIT("orbital/alpha/density"), md_get_heap_allocator());
        const size_t kn = md_qm_kinetic_orbitals(&kr, &kw, &kna, &db, &s.t.sys, MD_STR_LIT("orbital/alpha/density"), md_get_heap_allocator());
        ASSERT_GT(rn, 0u);
        ASSERT_EQ(kn, 3 * rn);
        EXPECT_EQ(kna, md_gto_basis_num_ao(&db));
        for (size_t k = 0; k < rn; ++k) EXPECT_EQ(kw[3 * k], 0.5 * rw[k]);
        md_gto_iso_field_t* fr = md_gto_iso_field_create_products(&s.basis, s.xyz, 0, rr, NULL, rw, rn, md_get_heap_allocator());
        md_gto_iso_field_t* fk = md_gto_iso_field_create_products(&db, s.xyz, 0, kr, NULL, kw, kn, md_get_heap_allocator());
        ASSERT_TRUE(fr && fk);
        enum { N = 2000 };
        iso_rng_t rng = {13};
        double* pd = (double*)malloc(sizeof(double) * 3 * N);
        float* pts = (float*)malloc(sizeof(float) * 3 * N);
        iso_dens_points(pd, N, &s, &rng);
        for (int i = 0; i < 3 * N; ++i) pts[i] = (float)pd[i];
        double* r = (double*)malloc(sizeof(double) * N);
        double* g = (double*)malloc(sizeof(double) * 3 * N);
        double* tau = (double*)malloc(sizeof(double) * N);
        double* elf = (double*)malloc(sizeof(double) * N);
        double* lol = (double*)malloc(sizeof(double) * N);
        md_gto_iso_field_evaluate(fr, pts, N, 0, r, g);
        md_gto_iso_field_evaluate(fk, pts, N, 0, tau, NULL);
        ASSERT_EQ(md_qm_elf_evaluate(elf, lol, pts, N, 0, &s.t.sys, s.xyz, 0, 1e-6, 0.0), (size_t)N);
        double below = 0.0, form = 0.0, lo = 1.0, hi = 0.0;
        for (int i = 0; i < N; ++i) {
            const double g2 = g[3 * i] * g[3 * i] + g[3 * i + 1] * g[3 * i + 1] + g[3 * i + 2] * g[3 * i + 2];
            if (r[i] > 1e-10) below = fmax(below, (g2 / (8.0 * r[i]) - tau[i]) / fmax(tau[i], 1e-300));
            // a closed shell: alpha's terms are each spin's
            const double e = md_qm_elf(r[i], g2, tau[i], r[i], g2, tau[i], 1e-6, 0.0);
            const double l = md_qm_lol(r[i], tau[i], r[i], tau[i], 1e-6);
            form = fmax(form, fmax(fabs(e - elf[i]), fabs(l - lol[i])));
            lo = fmin(lo, fmin(elf[i], lol[i]));
            hi = fmax(hi, fmax(elf[i], lol[i]));
        }
        printf("  %-9s tau - tau_W >= -%.1e tau; closed shell against spin form %.1e; ELF, LOL in [%.3f, %.3f]\n", files[fi], below, form, lo, hi);
        EXPECT_LT(below, 1e-9);
        EXPECT_LT(form, 1e-12);
        EXPECT_GE(lo, 0.0);
        EXPECT_LE(hi, 1.0);
        md_gto_iso_field_destroy(fr);
        md_gto_iso_field_destroy(fk);
        free(pd); free(pts); free(r); free(g); free(tau); free(elf); free(lol);
        md_free(md_get_heap_allocator(), rr, sizeof(double) * rn * rna);
        md_free(md_get_heap_allocator(), rw, sizeof(double) * rn);
        md_free(md_get_heap_allocator(), kr, sizeof(double) * kn * kna);
        md_free(md_get_heap_allocator(), kw, sizeof(double) * kn);
        md_gto_basis_free(&db, md_get_heap_allocator());
        iso_dens_src_free(&s);
    }

    // the OH radical against PySCF
    {
        static const struct { float p[3]; double elf, lol; } ref[] = {
            { {0.00f, 0.00f, 0.50f}, 0.1578635280, 0.2830355821 },   // rho 0.9857
            { {0.00f, 0.00f, 1.00f}, 0.8975976785, 0.6885978643 },   // rho 0.4815
            { {0.00f, 0.00f, 1.50f}, 0.9884900167, 0.9007809849 },   // rho 0.3473
            { {0.00f, 0.00f, -0.75f}, 0.7803328356, 0.5620427699 },  // rho 0.6983
            { {0.50f, 0.00f, 0.25f}, 0.2533458986, 0.3395894760 },   // rho 0.7772
            { {0.00f, 0.75f, -0.50f}, 0.9242694557, 0.5987320948 },  // rho 0.5557
            { {1.00f, 0.50f, 1.00f}, 0.6913628985, 0.3436567936 },   // rho 0.1127
            { {0.00f, 0.00f, 2.50f}, 0.9985447231, 0.3510352219 },   // rho 0.07595
        };
        enum { N = sizeof(ref) / sizeof(ref[0]) };
        vlx_test_t t;
        float* xyz = NULL;
        size_t na = 0;
        ASSERT_TRUE(elf_molden_load(&t, &xyz, &na, "oh_631gs_uhf.molden"));
        float p[3 * N];
        for (int i = 0; i < N; ++i) for (int k = 0; k < 3; ++k) p[3 * i + k] = ref[i].p[k];
        double elf[N], lol[N];
        ASSERT_EQ(md_qm_elf_evaluate(elf, lol, p, N, 0, &t.sys, xyz, 0, 0.0, 0.0), (size_t)N);
        double err = 0.0;
        for (int i = 0; i < N; ++i) err = fmax(err, fmax(fabs(elf[i] - ref[i].elf), fabs(lol[i] - ref[i].lol)));
        printf("  oh_631gs_uhf (open shell) ELF and LOL against PySCF at %d points: max %.1e\n", N, err);
        EXPECT_LT(err, 2e-6);
        free(xyz);
        qm_test_free(&t);
    }
}


// ---------------------------------------------------------------------------------------------
// LOL as a field of its own (md_gto_iso_field_create_lol): bounded through the density and the kinetic
// energy density, meshed as any other field
// ---------------------------------------------------------------------------------------------
typedef struct iso_lol_src_t {
    iso_dens_src_t      s;
    md_gto_basis_t      dbasis;
    md_gto_iso_field_t* rho;
    md_gto_iso_field_t* tau;            // the LOL's (borrowed)
    md_gto_iso_field_t* lol;
    md_gto_iso_field_t* elf;
} iso_lol_src_t;

// open: two spins, each the alpha density (an open shell's form of a closed one: the same surfaces, through the code
// for two spins)
static bool iso_lol_src_load_ex(iso_lol_src_t* l, const char* file, double rho_min, bool open) {
    memset(l, 0, sizeof(*l));
    if (!iso_dens_src_load_ex(&l->s, file, false)) return false;
    md_allocator_i* heap = md_get_heap_allocator();
    // closed shells: the totals, as viamd takes them
    const md_str_t path = open ? MD_STR_LIT("orbital/alpha/density") : MD_STR_LIT("orbital/total/density");
    double *rr = NULL, *rw = NULL, *kr = NULL, *kw = NULL;
    size_t rna = 0, kna = 0;
    const size_t rn = md_qm_density_orbitals(&rr, &rw, &rna, &l->s.t.sys, path, heap);
    const size_t kn = md_qm_kinetic_orbitals(&kr, &kw, &kna, &l->dbasis, &l->s.t.sys, path, heap);
    // each composite takes its own fields; rho and tau are the LOL's (spin a), for evaluating them alone
    md_gto_iso_field_t* f[8] = {0};
    const int nf = open ? 8 : 4;
    for (int k = 0; k < nf / 2 && rn && kn; ++k) {
        f[2 * k]     = md_gto_iso_field_create_products(&l->s.basis, l->s.xyz, 0, rr, NULL, rw, rn, heap);
        f[2 * k + 1] = md_gto_iso_field_create_products(&l->dbasis, l->s.xyz, 0, kr, NULL, kw, kn, heap);
    }
    if (!open) {
        if (f[0] && f[1]) l->lol = md_gto_iso_field_create_lol(f[0], f[1], NULL, NULL, rho_min, heap);
        if (f[2] && f[3]) l->elf = md_gto_iso_field_create_elf(f[2], f[3], NULL, NULL, rho_min, MD_QM_ELF_D_MIN, heap);
    } else {
        bool all = true;
        for (int k = 0; k < 8; ++k) all &= f[k] != NULL;
        if (all) l->lol = md_gto_iso_field_create_lol(f[0], f[1], f[2], f[3], rho_min, heap);
        if (all) l->elf = md_gto_iso_field_create_elf(f[4], f[5], f[6], f[7], rho_min, MD_QM_ELF_D_MIN, heap);
    }
    l->rho = f[0];
    l->tau = f[1];
    md_free(heap, rr, sizeof(double) * rn * rna);
    md_free(heap, rw, sizeof(double) * rn);
    md_free(heap, kr, sizeof(double) * kn * kna);
    md_free(heap, kw, sizeof(double) * kn);
    return l->lol != NULL && l->elf != NULL;
}

static bool iso_lol_src_load(iso_lol_src_t* l, const char* file, double rho_min) { return iso_lol_src_load_ex(l, file, rho_min, false); }

static void iso_lol_src_free(iso_lol_src_t* l) {
    md_gto_iso_field_destroy(l->elf);   // and the fields each took
    md_gto_iso_field_destroy(l->lol);
    md_gto_basis_free(&l->dbasis, md_get_heap_allocator());
    iso_dens_src_free(&l->s);
}

// Its value is md_qm_lol of the two fields, its gradient the value's
UTEST(gto_iso_lol, value_and_gradient) {
    static const char* files[] = {"h2o.h5", "amide.h5"};
    for (int fi = 0; fi < 2; ++fi) {
        iso_lol_src_t l;
        ASSERT_TRUE(iso_lol_src_load(&l, files[fi], 1e-6));
        md_gto_iso_field_info_t info;
        md_gto_iso_field_info(&info, l.lol);
        EXPECT_EQ(info.kind, (uint32_t)MD_GTO_ISO_FIELD_COMPOSITE);
        enum { N = 1000 };
        iso_rng_t rng = {17};
        double* pd = (double*)malloc(sizeof(double) * 3 * N);
        iso_dens_points(pd, N, &l.s, &rng);
        for (int kind = 0; kind < 2; ++kind) {
        const md_gto_iso_field_t* fld = kind == 0 ? l.lol : l.elf;
        double worst_v = 0.0, worst_g = 0.0;
        for (int i = 0; i < N; ++i) {
            const float p[3] = {(float)pd[3 * i], (float)pd[3 * i + 1], (float)pd[3 * i + 2]};
            double v, g[3], r, t, gr[3];
            md_gto_iso_field_evaluate(fld, p, 1, 0, &v, g);
            md_gto_iso_field_evaluate(l.rho, p, 1, 0, &r, gr);
            md_gto_iso_field_evaluate(l.tau, p, 1, 0, &t, NULL);
            const double g2 = gr[0] * gr[0] + gr[1] * gr[1] + gr[2] * gr[2];
            const double ref = kind == 0 ? md_qm_lol_closed_shell(r, t, 1e-6) : md_qm_elf_closed_shell(r, g2, t, 1e-6, MD_QM_ELF_D_MIN);
            worst_v = fmax(worst_v, fabs(v - ref));
            if (r < 1e-4) continue;   // the gradient where the value is well above rho_min's cut
            const float hh = 1.0f / 512.0f;
            for (int a = 0; a < 3; ++a) {
                float pp[3] = {p[0], p[1], p[2]}, pm[3] = {p[0], p[1], p[2]};
                pp[a] += hh; pm[a] -= hh;
                double vp, vm;
                md_gto_iso_field_evaluate(fld, pp, 1, 0, &vp, NULL);
                md_gto_iso_field_evaluate(fld, pm, 1, 0, &vm, NULL);
                float pp2[3] = {p[0], p[1], p[2]}, pm2[3] = {p[0], p[1], p[2]};
                pp2[a] += 2 * hh; pm2[a] -= 2 * hh;
                double vp2, vm2;
                md_gto_iso_field_evaluate(fld, pp2, 1, 0, &vp2, NULL);
                md_gto_iso_field_evaluate(fld, pm2, 1, 0, &vm2, NULL);
                // fourth order central difference
                const double fd = (vm2 - 8.0 * vm + 8.0 * vp - vp2) / (12.0 * (double)hh);
                worst_g = fmax(worst_g, fabs(fd - g[a]) / fmax(1.0, fabs(g[a])));
            }
        }
        printf("  %-9s %s against md_qm: %.1e; gradient against central differences: %.1e\n", files[fi], kind ? "ELF" : "LOL", worst_v, worst_g);
        EXPECT_LT(worst_v, 1e-12);
        EXPECT_LT(worst_g, 1e-4);
        }
        free(pd);
        iso_lol_src_free(&l);
    }
}

// Bounded through its fields, the cache misses no crossing cell: its meshes are dense Surface Nets'
// over the whole lattice; and the display mesh is closed. How close it lies to the surface is held at the
// finer cell sizes (GTO_ISO_REPORT=1, ~2.5 min for the dense lattices): LOL's surfaces at 0.6 and 0.7 are
// small pieces about its maxima, a few cells across at 0.2 - 0.3 bohr.
UTEST(gto_iso_lol, cache_is_dense_surface_nets_and_meshes_close) {
    typedef struct { const char* file; int elf; double h, iso_min, iso_max; bool fine; } lcase_t;
    static const lcase_t cases[] = {
        {"h2o.h5",   0, 0.2,  0.5, 0.7, false},
        {"amide.h5", 0, 0.3,  0.5, 0.7, false},
        {"h2o.h5",   1, 0.2,  0.75, 0.85, false},
        {"amide.h5", 1, 0.3,  0.75, 0.85, false},
        {"h2o.h5",   0, 0.1,  0.5, 0.7, true},
        {"amide.h5", 0, 0.15, 0.5, 0.7, true},
        {"h2o.h5",   1, 0.1,  0.75, 0.85, true},
        {"amide.h5", 1, 0.15, 0.75, 0.85, true},
    };
    for (int ci = 0; ci < 8; ++ci) {
        const lcase_t* c = &cases[ci];
        if (c->fine && !iso_report()) continue;
        iso_lol_src_t l;
        ASSERT_TRUE(iso_lol_src_load(&l, c->file, 1e-6));
        md_gto_iso_field_t* fld = c->elf ? l.elf : l.lol;
        md_tick_t t0 = md_tick_now();
        md_gto_iso_cache_t* cache = md_gto_iso_cache_create(fld, &(md_gto_iso_cache_desc_t){.cell_size = c->h, .iso_min = c->iso_min, .iso_max = c->iso_max}, md_get_heap_allocator());
        const double t_cache = iso_seconds_since(t0);
        ASSERT_TRUE(cache != NULL);
        md_gto_iso_cache_info_t info;
        md_gto_iso_cache_info(&info, cache);
        const double lattice = pow((double)info.cells_per_axis + 1.0, 3.0);
        printf("  %-9s %s [%.2f, %.2f] h %.2f: %u bricks of %u^3 cells (%.2f%% of the lattice's points), octree %.3fs, corners %.3fs, cache %.3fs\n",
               c->file, c->elf ? "ELF" : "LOL", c->iso_min, c->iso_max, c->h, info.num_bricks, info.cells_per_axis, 100.0 * 125.0 * info.num_bricks / lattice,
               info.seconds_octree, info.seconds_corners, t_cache);
        const double isos[3] = {c->iso_min, 0.5 * (c->iso_min + c->iso_max), c->iso_max};
        iso_dense_t dense;
        iso_dense_init(&dense, fld, &info);
        for (int k = 0; k < 3; ++k) {
            md_gto_iso_mesh_t raw, q;
            ASSERT_TRUE(md_gto_iso_mesh_extract(&raw, cache, &(md_gto_iso_mesh_desc_t){.iso = isos[k]}, md_get_heap_allocator()));
            t0 = md_tick_now();
            int dnv[2], dnq[2];
            iso_dense_counts(&dense, isos[k], dnv, dnq);
            const double t_dense = iso_seconds_since(t0);
            ASSERT_TRUE(md_gto_iso_mesh_extract(&q, cache, &(md_gto_iso_mesh_desc_t){.iso = isos[k], .project_iterations = 8, .relax_iterations = 3}, md_get_heap_allocator()));
            printf("     iso %.2f: %u vertices (dense lattice %d, %.1fs), %u triangles (dense %d); sheet - %u\n", isos[k],
                   raw.sheet_vertex_count[0], dnv[0], t_dense, raw.sheet_index_count[0] / 3, 2 * dnq[0], raw.sheet_vertex_count[1]);
            EXPECT_EQ((int)raw.sheet_vertex_count[0], dnv[0]);
            EXPECT_EQ((int)raw.sheet_index_count[0], 6 * dnq[0]);
            EXPECT_EQ(raw.sheet_vertex_count[1], 0u);
            EXPECT_GT(raw.sheet_vertex_count[0], 0u);
            iso_mesh_t mr, mq;
            iso_api_sheet(&mr, &raw, 0, isos[k], c->h);
            iso_api_sheet(&mq, &q, 0, isos[k], c->h);
            iso_metrics_t er, eq;
            iso_mesh_metrics(&er, &mr, &fld->f);
            iso_mesh_metrics(&eq, &mq, &fld->f);
            printf("       raw      "); iso_print_metrics("", &er);
            printf("       display  "); iso_print_metrics("", &eq);
            printf("       worst at (%.2f %.2f %.2f), |grad| %.3g\n", eq.dev_where[0], eq.dev_where[1], eq.dev_where[2], eq.dev_grad);
            EXPECT_EQ(eq.boundary_edges, 0);
            EXPECT_EQ(eq.euler, er.euler);
            if (c->fine) {
                EXPECT_GT(eq.orient_ok, 0.99);
                EXPECT_LT(eq.dev_rms, 0.07);
            }
            iso_mesh_free(&mr);
            iso_mesh_free(&mq);
            md_gto_iso_mesh_free(&raw);
            md_gto_iso_mesh_free(&q);
        }
        iso_dense_free(&dense);
        md_gto_iso_cache_destroy(cache);
        iso_lol_src_free(&l);
    }
}

// ---------------------------------------------------------------------------------------------
// The caches and meshes over an executor: the same bits as on one thread, for every kind of field
// ---------------------------------------------------------------------------------------------

// Runs its loops on the calling thread, and is cancelled half way through one of them
typedef struct iso_cancel_t {
    md_executor_t ex;
    int           loops;    // begun so far
    int           at;       // the one that is cancelled, < 0: none
} iso_cancel_t;

static bool iso_cancel_for(void* user, uint32_t count, uint32_t grain, md_range_fn body, void* arg) {
    iso_cancel_t* c = (iso_cancel_t*)user;
    const bool cancel = c->loops++ == c->at;
    const uint32_t n = cancel ? count / 2 : count;
    for (uint32_t i = 0; i < n; i += grain) body(arg, i, i + grain < n ? i + grain : n, (i / grain) % c->ex.num_threads);
    return !cancel;
}

static bool iso_same_mesh(const md_gto_iso_mesh_t* a, const md_gto_iso_mesh_t* b) {
    return a->vertex_count == b->vertex_count && a->index_count == b->index_count
        && memcmp(a->sheet_vertex_count, b->sheet_vertex_count, sizeof(a->sheet_vertex_count)) == 0
        && memcmp(a->sheet_index_count, b->sheet_index_count, sizeof(a->sheet_index_count)) == 0
        && memcmp(a->position, b->position, sizeof(float) * 3 * a->vertex_count) == 0
        && memcmp(a->normal, b->normal, sizeof(float) * 3 * a->vertex_count) == 0
        && memcmp(a->index, b->index, sizeof(uint32_t) * a->index_count) == 0;
}

UTEST(gto_iso_executor, same_bits_and_cancelled) {
    md_allocator_i* heap = md_get_heap_allocator();
    enum { ORBITAL, DENSITY, DIFFERENCE, TILES, GROUPS, LOL, ELF, NUM_FIELDS };
    static const char* names[NUM_FIELDS] = {"orbital", "scf density", "difference", "by tiles", "by groups", "lol", "elf, 2 spins"};
    static const double iso[NUM_FIELDS] = {0.05, 0.002, 0.002, 0.002, 0.002, 0.5, 0.8};

    iso_dens_src_t s;
    ASSERT_TRUE(iso_dens_src_load(&s, "amide.h5"));
    iso_lol_src_t l;
    ASSERT_TRUE(iso_lol_src_load_ex(&l, "h2o.h5", 1e-6, true));
    const size_t homo = vlx_test_lumo_idx(&s.t, MD_STR_LIT("orbital/alpha/occupation")) - 1;

    for (int k = 0; k < NUM_FIELDS; ++k) {
        md_gto_iso_field_t* own = NULL;
        md_gto_dmat_t tiles = {0};
        const int bound = iso_dens_bound_default;
        if (k == ORBITAL) {
            own = md_gto_iso_field_create(&s.basis, s.xyz, 0, s.C + homo * s.num_ao, heap);
        } else if (k <= GROUPS) {
            iso_density_build_groups = k == GROUPS;
            if (k == GROUPS) iso_dens_bound_default = ISO_DENS_BOUND_GROUP;
            iso_dens_prod_t p;
            iso_dens_products(&p, &s, k == DIFFERENCE || k == TILES ? ISO_D_DIFF : ISO_D_SCF);
            if (k == TILES) {
                ASSERT_TRUE(iso_dens_tiles(&tiles, &s, &p, 1.0e-6));
                own = md_gto_iso_field_create_dmat(&s.basis, s.xyz, 0, &tiles, false, heap);
            } else {
                own = iso_dens_field(&s, &p);
            }
            iso_dens_prod_free(&p);
            iso_density_build_groups = false;
        }
        const md_gto_iso_field_t* field = k == LOL ? l.lol : k == ELF ? l.elf : own;
        ASSERT_TRUE(field != NULL);
        if (k == GROUPS) EXPECT_GT(field->f.num_shells, 0);

        md_gto_iso_cache_desc_t cd = {.cell_size = 0.4, .iso_min = iso[k], .iso_max = 1.2 * iso[k]};
        md_gto_iso_mesh_desc_t  dd = {.iso = 1.1 * iso[k], .project_iterations = 8, .relax_iterations = 3, .split_tol = 0.05 * cd.cell_size};
        md_gto_iso_cache_t* ref = md_gto_iso_cache_create(field, &cd, heap);
        ASSERT_TRUE(ref != NULL);
        md_gto_iso_mesh_t rm;
        ASSERT_TRUE(md_gto_iso_mesh_extract(&rm, ref, &dd, heap));
        EXPECT_GT(rm.index_count, 0u);

        iso_octree_t ro;
        ASSERT_TRUE(iso_octree_build_range(&ro, &field->f, cd.iso_min, cd.iso_max, 4.0 * cd.cell_size, ISO_BOUND_SHELL, 0, 0.0, NULL));

        test_executor_t ex[] = {test_executor_threads(8), test_executor_threads(2), test_executor_shuffled(5), test_executor_shuffled(64)};
        for (size_t e = 0; e < MD_COUNTOF(ex); ++e) {
            cd.executor = dd.executor = test_executor(&ex[e]);
            md_gto_iso_cache_t* c = md_gto_iso_cache_create(field, &cd, heap);
            ASSERT_TRUE(c != NULL);
            ASSERT_EQ(c->store.num_bricks, ref->store.num_bricks);
            EXPECT_EQ(memcmp(c->store.coord, ref->store.coord, sizeof(int32_t) * 4 * (size_t)ref->store.num_bricks), 0);
            EXPECT_EQ(memcmp(c->store.corner, ref->store.corner, sizeof(float) * 125 * (size_t)ref->store.num_bricks), 0);
            md_gto_iso_mesh_t m;
            ASSERT_TRUE(md_gto_iso_mesh_extract(&m, c, &dd, heap));
            EXPECT_TRUE(iso_same_mesh(&m, &rm));
            md_gto_iso_mesh_free(&m);
            md_gto_iso_cache_destroy(c);

            // the same walk, not only the same leaves
            iso_octree_t o;
            ASSERT_TRUE(iso_octree_build_range(&o, &field->f, cd.iso_min, cd.iso_max, 4.0 * cd.cell_size, ISO_BOUND_SHELL, 0, 0.0, cd.executor));
            EXPECT_EQ(memcmp(o.visited, ro.visited, sizeof(o.visited)), 0);
            EXPECT_EQ(memcmp(o.kept, ro.kept, sizeof(o.kept)), 0);
            EXPECT_EQ(o.group_work, ro.group_work);
            iso_octree_free(&o);
        }

        // cancelled in each of the loops in turn: no cache and no mesh, and nothing of them left behind
        iso_cancel_t cancel = {.ex = {.parallel_for = iso_cancel_for, .num_threads = 3}};
        cancel.ex.user = &cancel;
        cd.executor = dd.executor = &cancel.ex;
        int cache_loops = 0, mesh_loops = 0;
        for (;; ++cache_loops) {
            cancel.loops = 0;
            cancel.at = cache_loops;
            md_gto_iso_cache_t* c = md_gto_iso_cache_create(field, &cd, heap);
            if (c) { md_gto_iso_cache_destroy(c); break; }
            ASSERT_EQ(cancel.loops, cache_loops + 1);
        }
        for (;; ++mesh_loops) {
            cancel.loops = 0;
            cancel.at = mesh_loops;
            md_gto_iso_mesh_t m;
            const bool ok = md_gto_iso_mesh_extract(&m, ref, &dd, heap);
            if (ok) { EXPECT_TRUE(iso_same_mesh(&m, &rm)); md_gto_iso_mesh_free(&m); break; }
            EXPECT_EQ(m.vertex_count, 0u);
            EXPECT_TRUE(m.position == NULL && m.normal == NULL && m.index == NULL);
            ASSERT_EQ(cancel.loops, mesh_loops + 1);
        }
        EXPECT_GE(cache_loops, 2);      // the octree's, and the corners
        EXPECT_GE(mesh_loops, 7);       // the nets' two, the projection, the three of the relaxation, the split edges
        printf("  %-12s %5u bricks, %6u vertices: the same over %zu executors, cancelled in %d + %d loops\n", names[k], ref->store.num_bricks, rm.vertex_count, MD_COUNTOF(ex), cache_loops, mesh_loops);

        iso_octree_free(&ro);
        md_gto_iso_mesh_free(&rm);
        md_gto_iso_cache_destroy(ref);
        md_gto_iso_field_destroy(own);
        md_gto_dmat_free(&tiles);
        iso_dens_bound_default = bound;
    }
    iso_lol_src_free(&l);
    iso_dens_src_free(&s);
}

// ---------------------------------------------------------------------------------------------
// Several surfaces in one mesh (md_gto_iso_surfaces_extract)
// ---------------------------------------------------------------------------------------------

// Surface k of s is this mesh, bit for bit
static bool iso_surface_is(const md_gto_iso_surfaces_t* s, uint32_t k, const md_gto_iso_mesh_t* m) {
    if (k >= s->count) return false;
    for (int sh = 0; sh < 2; ++sh) {
        const md_gto_iso_range_t* r = &s->range[k][sh];
        const uint32_t vo = m->sheet_vertex_offset[sh], io = m->sheet_index_offset[sh];
        if (r->vertex_count != m->sheet_vertex_count[sh] || r->index_count != m->sheet_index_count[sh]) return false;
        if (r->vertex_offset + r->vertex_count > s->vertex_count || r->index_offset + r->index_count > s->index_count) return false;
        if (r->vertex_count && memcmp(s->position + 3 * (size_t)r->vertex_offset, m->position + 3 * (size_t)vo, sizeof(float) * 3 * r->vertex_count) != 0) return false;
        if (r->vertex_count && memcmp(s->normal   + 3 * (size_t)r->vertex_offset, m->normal   + 3 * (size_t)vo, sizeof(float) * 3 * r->vertex_count) != 0) return false;
        for (uint32_t i = 0; i < r->index_count; ++i) if (s->index[r->index_offset + i] - r->vertex_offset != m->index[io + i] - vo) return false;
    }
    return true;
}

static bool iso_same_surfaces(const md_gto_iso_surfaces_t* a, const md_gto_iso_surfaces_t* b) {
    return a->vertex_count == b->vertex_count && a->index_count == b->index_count && a->count == b->count
        && memcmp(a->position, b->position, sizeof(float) * 3 * a->vertex_count) == 0
        && memcmp(a->normal, b->normal, sizeof(float) * 3 * a->vertex_count) == 0
        && memcmp(a->index, b->index, sizeof(uint32_t) * a->index_count) == 0
        && memcmp(a->range, b->range, sizeof(*a->range) * a->count) == 0;
}

UTEST(gto_iso_surfaces, are_the_meshes_of_each) {
    md_allocator_i* heap = md_get_heap_allocator();
    iso_dens_src_t s;
    ASSERT_TRUE(iso_dens_src_load(&s, "amide.h5"));
    const size_t homo = vlx_test_lumo_idx(&s.t, MD_STR_LIT("orbital/alpha/occupation")) - 1;
    iso_dens_prod_t p;
    iso_dens_products(&p, &s, ISO_D_SCF);
    md_gto_iso_field_t* orbital = md_gto_iso_field_create(&s.basis, s.xyz, 0, s.C + homo * s.num_ao, heap);
    md_gto_iso_field_t* density = iso_dens_field(&s, &p);
    iso_dens_prod_free(&p);
    ASSERT_TRUE(orbital != NULL && density != NULL);

    // Of two fields in turn, on one side or both, and one where the field never gets to
    const double h = 0.3;
    md_gto_iso_surface_t of[] = {
        {.field = orbital, .iso = 0.05},
        {.field = density, .iso = 0.002, .sheets = MD_GTO_ISO_SHEET_POSITIVE},
        {.field = orbital, .iso = 0.02,  .sheets = MD_GTO_ISO_SHEET_NEGATIVE},
        {.field = orbital, .iso = 50.0},
        {.field = density, .iso = 0.02,  .sheets = MD_GTO_ISO_SHEET_POSITIVE},
    };
    enum { N = MD_COUNTOF(of) };
    md_gto_iso_cache_t* cache[2] = {
        md_gto_iso_cache_create(orbital, &(md_gto_iso_cache_desc_t){.cell_size = h, .iso_min = 0.02,  .iso_max = 50.0}, heap),
        md_gto_iso_cache_create(density, &(md_gto_iso_cache_desc_t){.cell_size = h, .iso_min = 0.002, .iso_max = 0.02}, heap),
    };
    ASSERT_TRUE(cache[0] != NULL && cache[1] != NULL);
    md_gto_iso_mesh_t ref[N];
    for (int k = 0; k < N; ++k) {
        ASSERT_TRUE(md_gto_iso_mesh_extract(&ref[k], cache[of[k].field == density], &(md_gto_iso_mesh_desc_t){
            .iso = of[k].iso, .sheets = of[k].sheets, .project_iterations = 8, .relax_iterations = 3, .split_tol = 0.05 * h}, heap));
        if (k != 3) EXPECT_GT(ref[k].index_count, 0u);
    }
    EXPECT_EQ(ref[3].vertex_count, 0u);

    md_gto_iso_surfaces_desc_t desc = {.cell_size = h};
    md_gto_iso_surfaces_t all = {0};
    ASSERT_TRUE(md_gto_iso_surfaces_extract(&all, of, N, &desc, heap));
    ASSERT_EQ(all.count, (uint32_t)N);
    uint32_t nv = 0, ni = 0;
    for (int k = 0; k < N; ++k) {
        EXPECT_TRUE(iso_surface_is(&all, (uint32_t)k, &ref[k]));
        nv += ref[k].vertex_count;
        ni += ref[k].index_count;
    }
    EXPECT_EQ(all.vertex_count, nv);
    EXPECT_EQ(all.index_count, ni);
    printf("  %d surfaces of 2 fields: %u vertices, %u triangles\n", N, nv, ni / 3);

    // On threads, and one after another from caches that are kept
    test_executor_t ex = test_executor_threads(8);
    desc.executor = test_executor(&ex);
    md_gto_iso_surfaces_t more = {0};
    ASSERT_TRUE(md_gto_iso_surfaces_extract(&more, of, N, &desc, heap));
    EXPECT_TRUE(iso_same_surfaces(&more, &all));
    md_gto_iso_surfaces_free(&more);
    EXPECT_TRUE(more.position == NULL && more.range == NULL && more.count == 0);
    for (int k = 0; k < N; ++k) {
        of[k].cache = cache[of[k].field == density];
        ASSERT_TRUE(md_gto_iso_surfaces_extract(&more, &of[k], 1, &desc, heap));
        ASSERT_EQ(more.count, (uint32_t)k + 1);
    }
    EXPECT_TRUE(iso_same_surfaces(&more, &all));

    // What fails, or is cancelled in any of its loops, leaves what was there
    const md_gto_iso_surfaces_t was = more;
    EXPECT_TRUE(md_gto_iso_surfaces_extract(&more, NULL, 0, &desc, heap));
    md_gto_iso_surface_t bad = of[0];
    bad.iso = 0.0;
    EXPECT_FALSE(md_gto_iso_surfaces_extract(&more, &bad, 1, &desc, heap));
    bad.iso = 0.001;        // not in the cache it is given with
    EXPECT_FALSE(md_gto_iso_surfaces_extract(&more, &bad, 1, &desc, heap));
    bad = (md_gto_iso_surface_t){.iso = 0.05};
    EXPECT_FALSE(md_gto_iso_surfaces_extract(&more, &bad, 1, &desc, heap));
    for (int k = 0; k < N; ++k) of[k].cache = NULL;
    iso_cancel_t cancel = {.ex = {.parallel_for = iso_cancel_for, .num_threads = 3}};
    cancel.ex.user = &cancel;
    desc.executor = &cancel.ex;
    int loops = 0;
    for (;; ++loops) {
        cancel.loops = 0;
        cancel.at = loops;
        if (md_gto_iso_surfaces_extract(&more, of, 2, &desc, heap)) break;
        ASSERT_EQ(memcmp(&more, &was, sizeof(more)), 0);
    }
    printf("  cancelled in each of %d loops\n", loops);
    EXPECT_GT(loops, 10);       // two caches and two meshes
    EXPECT_EQ(more.count, (uint32_t)N + 2);
    EXPECT_EQ(memcmp(more.position, all.position, sizeof(float) * 3 * all.vertex_count), 0);

    md_gto_iso_surfaces_free(&more);
    md_gto_iso_surfaces_free(&all);
    for (int k = 0; k < N; ++k) md_gto_iso_mesh_free(&ref[k]);
    for (int k = 0; k < 2; ++k) md_gto_iso_cache_destroy(cache[k]);
    md_gto_iso_field_destroy(orbital);
    md_gto_iso_field_destroy(density);
    iso_dens_src_free(&s);
}

#if MD_ENABLE_GPU
#include <core/md_gpu.h>
#include "gto_iso_shaders.inl"

typedef struct iso_gpu_group_t {
    md_gpu_float4 c;
    md_gpu_float4 cut;
    md_gpu_uint4  info;
    md_gpu_uint4  info2;
} iso_gpu_group_t;

typedef struct iso_gpu_args_t {        // mirrors IsoArgs
    md_gpu_float4 origin_h;
    uint32_t      num_groups, level, brick_level, cap;
    float         iso, rel_eps, step_max, lambda;
    uint32_t      hash_mask, newton_iters, grid_mul, _pad0;
    md_gpu_addr_t groups, alpha, weights, residues, crit;
    md_gpu_addr_t nodes_in, nodes_out, count_in, count_out, grid_out;
    md_gpu_addr_t hash_keys, hash_vals, corners, cell_vert;
    md_gpu_addr_t vpos, vpos_out, vnrm, vcell, quads, tris, counters;
} iso_gpu_args_t;

enum { ISO_K_GRID, ISO_K_LEVEL, ISO_K_HASH, ISO_K_CORNERS, ISO_K_CELLS, ISO_K_QUADS, ISO_K_PROJECT, ISO_K_RELAX, ISO_K_TRIS, ISO_K_COUNT };

typedef struct iso_gpu_t {
    md_gpu_device_t dev;
    md_gpu_stream_t s;
    md_gpu_kernel_t k[ISO_K_COUNT];
    md_gpu_temp_t   scope;      // the open extraction's; iso_gpu_alloc allocates in it
} iso_gpu_t;

static bool iso_gpu_init(iso_gpu_t* g) {
    memset(g, 0, sizeof(*g));
    // GTO_ISO_VALIDATE=1: Vulkan validation layers through md_gpu (errors are logged)
    const char* v = getenv("GTO_ISO_VALIDATE");
    md_gpu_device_desc_t dd = {0};
    dd.enable_validation = v && v[0] == '1';
    dd.label = "gto_iso";
    g->dev = md_gpu_device_create(&dd);
    if (!g->dev) return false;
    g->s = md_gpu_stream_default(g->dev, MD_GPU_STREAM_COMPUTE);
    md_gto_gpu_initialize(g->dev);     // the D form's matrices in tiles are md_gto's (md_gto_gpu_dmat)
    const md_gpu_kernel_desc_t d[ISO_K_COUNT] = {
        md_shader_gto_iso_iso_grid_kernel(),
        md_shader_gto_iso_iso_octree_level_kernel(),
        md_shader_gto_iso_iso_brick_hash_kernel(),
        md_shader_gto_iso_iso_corners_kernel(),
        md_shader_gto_iso_iso_cells_kernel(),
        md_shader_gto_iso_iso_quads_kernel(),
        md_shader_gto_iso_iso_project_kernel(),
        md_shader_gto_iso_iso_relax_kernel(),
        md_shader_gto_iso_iso_triangulate_kernel(),
    };
    for (int i = 0; i < ISO_K_COUNT; ++i) {
        g->k[i] = md_gpu_kernel_create(g->dev, &d[i]);
        if (!g->k[i]) return false;
    }
    return true;
}

static void iso_gpu_free(iso_gpu_t* g) {
    if (g->dev) md_gto_gpu_shutdown();
    if (g->dev) md_gpu_device_destroy(g->dev);
    memset(g, 0, sizeof(*g));
}

// All device buffers of one extraction are temp allocations in the extraction's scope.
static md_gpu_addr_t iso_gpu_alloc(iso_gpu_t* g, size_t bytes) {
    return md_gpu_temp_alloc(g->scope, MD_GPU_MEM_DEVICE, bytes ? bytes : 16).gpu;
}

static md_gpu_addr_t iso_gpu_upload(iso_gpu_t* g, const void* src, size_t bytes) {
    md_gpu_addr_t a = iso_gpu_alloc(g, bytes);
    if (a && bytes) md_gpu_upload(g->s, a, src, bytes);
    return a;
}

static md_gpu_addr_t iso_gpu_zeros(iso_gpu_t* g, size_t bytes) {
    md_gpu_addr_t a = iso_gpu_alloc(g, bytes);
    if (a) md_gpu_memset(g->s, a, 0, bytes ? bytes : 16);
    return a;
}

// Blocking readback (prototype convenience): device -> host-read memory -> dst.
static void iso_gpu_read(iso_gpu_t* g, void* dst, md_gpu_addr_t src, size_t bytes) {
    if (!bytes) return;
    md_gpu_mem_t m = md_gpu_malloc(g->s, MD_GPU_MEM_HOST_READ, bytes);
    md_gpu_copy(g->s, m.gpu, src, bytes);
    md_gpu_stream_sync(g->s);
    memcpy(dst, m.cpu, bytes);
    md_gpu_free(g->s, m.gpu);
}

static inline float iso_f32_down(double x) { float f = (float)x; return (double)f > x ? nextafterf(f, -INFINITY) : f; }
static inline float iso_f32_up(double x)   { float f = (float)x; return (double)f < x ? nextafterf(f,  INFINITY) : f; }

// Radius beyond which |psi_g| < eps (tail bound, valid past every radial maximum).
static double iso_shell_radius(const iso_shell_t* s, double eps) {
    double r = iso_shell_tail_r0(s);
    iso_tail_fn_t t;
    iso_tail_fn_init(&t, s);
    iso_tail_fn_add(&t, s);
    while (iso_tail_fn_at(&t, r) > eps) r += 0.02;
    return r;
}

typedef struct iso_gpu_field_t {
    md_gpu_addr_t groups, alpha, weights, residues, crit;
    uint32_t      num_groups;
} iso_gpu_field_t;

static void iso_gpu_field_upload(iso_gpu_t* g, iso_gpu_field_t* out, const iso_field_t* f, double iso) {
    iso_gpu_group_t* groups = (iso_gpu_group_t*)calloc(f->num_shells + 1, sizeof(iso_gpu_group_t));
    float* alpha = NULL; float* w = NULL; md_gpu_uint4* residues = NULL; md_gpu_float4* crit = NULL;
    md_allocator_i* heap = md_get_heap_allocator();
    // Total slack from groups dropped by distance stays below 1e-3 iso.
    const double eps_drop = 1.0e-3 * iso / fmax(1, f->num_shells);
    for (int gi = 0; gi < f->num_shells; ++gi) {
        const iso_shell_t* s = &f->shells[gi];
        const double r_eval = iso_shell_radius(s, 1.0e-9);
        const double r_drop = iso_shell_radius(s, eps_drop);
        iso_gpu_group_t* G = &groups[gi];
        G->c   = (md_gpu_float4){(float)s->c[0], (float)s->c[1], (float)s->c[2], (float)(r_eval * r_eval)};
        // the drop test uses the box's nearest rho, so round the radius down and the epsilon up
        G->cut = (md_gpu_float4){iso_f32_down(r_drop * r_drop * (1.0 - 1e-6)), iso_f32_up(eps_drop), 0, 0};
        G->info  = (md_gpu_uint4){(uint32_t)s->l, (uint32_t)s->ncart, (uint32_t)s->nprim, (uint32_t)md_array_size(alpha)};
        G->info2 = (md_gpu_uint4){(uint32_t)md_array_size(w), (uint32_t)md_array_size(residues), 0, 0};
        for (int q = 0; q < s->nprim; ++q) { float a = (float)s->alpha[q]; md_array_push(alpha, a, heap); }
        for (int n = 0; n < s->ncart; ++n) {
            for (int q = 0; q < s->nprim; ++q) { float x = (float)iso_weights(s, n)[q]; md_array_push(w, x, heap); }
            md_gpu_uint4 cp = {(uint32_t)(s->ijk[n][0] | (s->ijk[n][1] << 4) | (s->ijk[n][2] << 8)), (uint32_t)md_array_size(crit), (uint32_t)s->crit_num[n][0], s->live[n] ? 1u : 0u};
            for (int k = 0; k < s->crit_num[n][0]; ++k) {
                const iso_crit_t* c = &f->crit[s->crit_off[n][0] + k];
                md_gpu_float4 cf = {iso_f32_down(c->lo), iso_f32_up(c->hi), iso_f32_down(c->g.lo - 1e-7 * fabs(c->g.lo)), iso_f32_up(c->g.hi + 1e-7 * fabs(c->g.hi))};
                md_array_push(crit, cf, heap);
            }
            md_array_push(residues, cp, heap);
        }
    }
    out->num_groups = (uint32_t)f->num_shells;
    out->groups  = iso_gpu_upload(g, groups, sizeof(iso_gpu_group_t) * f->num_shells);
    out->alpha   = iso_gpu_upload(g, alpha, sizeof(float) * md_array_size(alpha));
    out->weights = iso_gpu_upload(g, w, sizeof(float) * md_array_size(w));
    out->residues = iso_gpu_upload(g, residues, sizeof(md_gpu_uint4) * md_array_size(residues));
    out->crit    = iso_gpu_upload(g, crit, sizeof(md_gpu_float4) * md_array_size(crit));
    free(groups);
    md_array_free(alpha, heap); md_array_free(w, heap); md_array_free(residues, heap); md_array_free(crit, heap);
}

typedef struct iso_gpu_mesh_t {
    uint32_t  nb, nv, nq, open_edges, overflow;
    uint32_t* bricks;      // 4 per brick: x, y, z, sheets
    float*    corners;     // 125 per brick
    float*    raw_pos;     // 4 per vertex, before projection
    float*    pos;         // 4 per vertex
    float*    nrm;         // 4 per vertex
    uint32_t* quads;       // 4 per quad
    uint32_t* tris;        // 6 per quad
    double    origin[3];
    double    h;
    int       L_brick;     // octree levels to the bricks
    double    t_octree, t_mesh;
} iso_gpu_mesh_t;

static void iso_gpu_mesh_free(iso_gpu_mesh_t* m) {
    free(m->bricks); free(m->corners); free(m->raw_pos); free(m->pos); free(m->nrm); free(m->quads); free(m->tris);
    memset(m, 0, sizeof(*m));
}

#define ISO_GPU_NODE_CAP (1u << 20)

enum { ISO_GPU_STAGE_SETUP, ISO_GPU_STAGE_OCTREE, ISO_GPU_STAGE_CORNERS, ISO_GPU_STAGE_NETS, ISO_GPU_STAGE_PROJECT, ISO_GPU_STAGE_RELAX, ISO_GPU_STAGE_TRIS, ISO_GPU_STAGE_COUNT };
static const char* iso_gpu_stage_name[ISO_GPU_STAGE_COUNT] = {"setup", "octree", "corners", "s.nets", "project", "relax", "tris"};

typedef struct iso_gpu_opts_t {
    int     relax_iters;
    bool    no_readback;       // benchmark: read back counters only
    double* stage_seconds;     // [ISO_GPU_STAGE_COUNT]: sync after every stage and time it (adds syncs)
} iso_gpu_opts_t;

static void iso_gpu_stage(iso_gpu_t* g, const iso_gpu_opts_t* o, int stage, md_tick_t* t) {
    if (!o->stage_seconds) return;
    md_gpu_stream_sync(g->s);
    const md_tick_t now = md_tick_now();
    o->stage_seconds[stage] = md_tick_to_seconds(now - *t);
    *t = now;
}

static bool iso_gpu_extract_ex(iso_gpu_t* g, const iso_field_t* f, double iso, double h, const iso_gpu_opts_t* opt, iso_gpu_mesh_t* out) {
    memset(out, 0, sizeof(*out));
    g->scope = md_gpu_temp_begin(g->s);
    md_tick_t t0 = md_tick_now();
    md_tick_t ts = t0;
    const int relax_iters = opt->relax_iters;

    iso_gpu_field_t fld;
    iso_gpu_field_upload(g, &fld, f, iso);

    const int Lb = iso_root(f, iso, 4.0 * h, out->origin);
    out->h = h;
    out->L_brick = Lb;
    if (Lb >= 10) { md_gpu_temp_end(g->scope); return false; }   // brick coordinates are packed in 10 bits

    iso_gpu_args_t a = {0};
    a.origin_h   = (md_gpu_float4){(float)out->origin[0], (float)out->origin[1], (float)out->origin[2], (float)h};
    a.num_groups = fld.num_groups;
    a.brick_level = (uint32_t)Lb;
    a.iso        = (float)iso;
    a.rel_eps    = 1.0e-4f;
    a.step_max   = (float)(0.5 * h);
    a.lambda     = 0.5f;
    a.groups = fld.groups; a.alpha = fld.alpha; a.weights = fld.weights; a.residues = fld.residues; a.crit = fld.crit;
    iso_gpu_stage(g, opt, ISO_GPU_STAGE_SETUP, &ts);

    // ---- octree, one launch per level, sized by the previous level's device-side count
    md_gpu_addr_t nodes[2] = {iso_gpu_alloc(g, sizeof(md_gpu_uint4) * ISO_GPU_NODE_CAP), iso_gpu_alloc(g, sizeof(md_gpu_uint4) * ISO_GPU_NODE_CAP)};
    md_gpu_addr_t counts   = iso_gpu_zeros(g, sizeof(uint32_t) * 16);
    md_gpu_addr_t grid     = iso_gpu_zeros(g, sizeof(uint32_t) * 4);
    md_gpu_addr_t counters = iso_gpu_zeros(g, sizeof(uint32_t) * 4);
    a.counters = counters;
    a.grid_out = grid;
    const md_gpu_uint4 root = {0, 0, 0, 3};
    const uint32_t one = 1;
    md_gpu_upload(g->s, nodes[0], &root, sizeof(root));
    md_gpu_upload(g->s, counts, &one, sizeof(one));
    for (int l = 0; l < Lb; ++l) {
        a.level     = (uint32_t)l;
        a.nodes_in  = nodes[l & 1];
        a.nodes_out = nodes[(l + 1) & 1];
        a.count_in  = counts + sizeof(uint32_t) * l;
        a.count_out = counts + sizeof(uint32_t) * (l + 1);
        a.cap       = ISO_GPU_NODE_CAP;
        a.grid_mul  = 1;
        MD_GPU_LAUNCH(g->s, g->k[ISO_K_GRID], md_gpu_grid(1, 1, 1), a);
        md_gpu_launch_indirect(g->s, g->k[ISO_K_LEVEL], grid, &a, sizeof(a));
    }
    const md_gpu_addr_t bricks = nodes[Lb & 1];
    const md_gpu_addr_t brick_count = counts + sizeof(uint32_t) * Lb;

    // the one readback: how many bricks, to size the mesh buffers
    uint32_t nb = 0, ctr[4] = {0};
    iso_gpu_read(g, &nb, brick_count, sizeof(nb));
    iso_gpu_read(g, ctr, counters, sizeof(ctr));
    out->t_octree = iso_seconds_since(t0);
    iso_gpu_stage(g, opt, ISO_GPU_STAGE_OCTREE, &ts);
    if (ctr[3] || nb > ISO_GPU_NODE_CAP) { out->overflow = ctr[3] + 1; md_gpu_temp_end(g->scope); return false; }
    out->nb = nb;
    if (nb == 0) { md_gpu_temp_end(g->scope); return true; }

    // ---- bricks: hash, corners, Surface Nets
    md_tick_t t1 = md_tick_now();
    uint32_t hcap = 64;
    while (hcap < 2 * nb) hcap <<= 1;
    const uint32_t cap_v = nb * 128u, cap_q = nb * 64u * 2u * 3u;
    a.nodes_in  = bricks;
    a.count_in  = brick_count;
    a.hash_mask = hcap - 1;
    a.hash_keys = iso_gpu_zeros(g, sizeof(uint32_t) * hcap);
    a.hash_vals = iso_gpu_alloc(g, sizeof(uint32_t) * hcap);
    a.corners   = iso_gpu_alloc(g, sizeof(float) * 125 * nb);
    a.cell_vert = iso_gpu_alloc(g, sizeof(uint32_t) * 128 * nb);
    a.vpos      = iso_gpu_alloc(g, sizeof(md_gpu_float4) * cap_v);
    a.vpos_out  = iso_gpu_alloc(g, sizeof(md_gpu_float4) * cap_v);
    a.vnrm      = iso_gpu_alloc(g, sizeof(md_gpu_float4) * cap_v);
    a.vcell     = iso_gpu_alloc(g, sizeof(md_gpu_uint4) * cap_v);
    a.quads     = iso_gpu_alloc(g, sizeof(md_gpu_uint4) * cap_q);
    a.tris      = iso_gpu_alloc(g, sizeof(uint32_t) * 6 * cap_q);

    a.cap = hcap;
    MD_GPU_LAUNCH(g->s, g->k[ISO_K_HASH], md_gpu_grid_for(g->k[ISO_K_HASH], nb, 1, 1), a);
    MD_GPU_LAUNCH(g->s, g->k[ISO_K_CORNERS], md_gpu_grid_for(g->k[ISO_K_CORNERS], nb * 128, 1, 1), a);
    iso_gpu_stage(g, opt, ISO_GPU_STAGE_CORNERS, &ts);
    a.cap = cap_v;
    MD_GPU_LAUNCH(g->s, g->k[ISO_K_CELLS], md_gpu_grid_for(g->k[ISO_K_CELLS], nb * 64, 1, 1), a);
    a.cap = cap_q;
    MD_GPU_LAUNCH(g->s, g->k[ISO_K_QUADS], md_gpu_grid_for(g->k[ISO_K_QUADS], nb * 64, 1, 1), a);

    iso_gpu_stage(g, opt, ISO_GPU_STAGE_NETS, &ts);
    // raw vertex positions, kept for the comparison with the CPU lattice
    md_gpu_addr_t raw = 0;
    if (!opt->no_readback) {
        raw = iso_gpu_alloc(g, sizeof(md_gpu_float4) * cap_v);
        md_gpu_copy(g->s, raw, a.vpos, sizeof(md_gpu_float4) * cap_v);
    }

    // ---- per vertex: projection, relaxation; per quad: triangles. Sized by device counts.
    iso_gpu_args_t v = a;
    v.count_in = counters;                 // vertices
    v.cap = cap_v;
    v.grid_mul = 1;
    MD_GPU_LAUNCH(g->s, g->k[ISO_K_GRID], md_gpu_grid(1, 1, 1), v);
    v.newton_iters = 8;
    md_gpu_launch_indirect(g->s, g->k[ISO_K_PROJECT], grid, &v, sizeof(v));
    iso_gpu_stage(g, opt, ISO_GPU_STAGE_PROJECT, &ts);
    v.newton_iters = 3;
    for (int it = 0; it < relax_iters; ++it) {
        md_gpu_launch_indirect(g->s, g->k[ISO_K_RELAX], grid, &v, sizeof(v));
        md_gpu_copy(g->s, v.vpos, v.vpos_out, sizeof(md_gpu_float4) * cap_v);
        md_gpu_launch_indirect(g->s, g->k[ISO_K_PROJECT], grid, &v, sizeof(v));
    }
    iso_gpu_stage(g, opt, ISO_GPU_STAGE_RELAX, &ts);
    iso_gpu_args_t q = a;
    q.count_in = counters + sizeof(uint32_t);   // quads
    q.cap = cap_q;
    q.grid_mul = 1;
    MD_GPU_LAUNCH(g->s, g->k[ISO_K_GRID], md_gpu_grid(1, 1, 1), q);
    md_gpu_launch_indirect(g->s, g->k[ISO_K_TRIS], grid, &q, sizeof(q));
    iso_gpu_stage(g, opt, ISO_GPU_STAGE_TRIS, &ts);

    iso_gpu_read(g, ctr, counters, sizeof(ctr));
    out->t_mesh = iso_seconds_since(t1);
    out->nv = ctr[0] < cap_v ? ctr[0] : cap_v;
    out->nq = ctr[1] < cap_q ? ctr[1] : cap_q;
    out->open_edges = ctr[2];
    out->overflow = ctr[3];
    if (opt->no_readback) { md_gpu_temp_end(g->scope); return true; }

    out->bricks  = (uint32_t*)malloc(sizeof(md_gpu_uint4) * nb);
    out->corners = (float*)malloc(sizeof(float) * 125 * nb);
    out->raw_pos = (float*)malloc(sizeof(float) * 4 * (out->nv + 1));
    out->pos     = (float*)malloc(sizeof(float) * 4 * (out->nv + 1));
    out->nrm     = (float*)malloc(sizeof(float) * 4 * (out->nv + 1));
    out->quads   = (uint32_t*)malloc(sizeof(uint32_t) * 4 * (out->nq + 1));
    out->tris    = (uint32_t*)malloc(sizeof(uint32_t) * 6 * (out->nq + 1));
    iso_gpu_read(g, out->bricks, bricks, sizeof(md_gpu_uint4) * nb);
    iso_gpu_read(g, out->corners, a.corners, sizeof(float) * 125 * nb);
    iso_gpu_read(g, out->raw_pos, raw, sizeof(float) * 4 * out->nv);
    iso_gpu_read(g, out->pos, a.vpos, sizeof(float) * 4 * out->nv);
    iso_gpu_read(g, out->nrm, a.vnrm, sizeof(float) * 4 * out->nv);
    iso_gpu_read(g, out->quads, a.quads, sizeof(uint32_t) * 4 * out->nq);
    iso_gpu_read(g, out->tris, a.tris, sizeof(uint32_t) * 6 * out->nq);
    md_gpu_temp_end(g->scope);
    return true;
}

static bool iso_gpu_extract(iso_gpu_t* g, const iso_field_t* f, double iso, double h, int relax_iters, iso_gpu_mesh_t* out) {
    const iso_gpu_opts_t opt = {.relax_iters = relax_iters};
    return iso_gpu_extract_ex(g, f, iso, h, &opt, out);
}

// One sheet of the GPU mesh as an iso_mesh_t (double), so the CPU metrics apply unchanged.
static void iso_gpu_mesh_sheet(iso_mesh_t* m, const iso_gpu_mesh_t* gm, int sheet, double iso, bool raw) {
    md_allocator_i* heap = md_get_heap_allocator();
    memset(m, 0, sizeof(*m));
    m->sheet = sheet; m->iso = iso; m->h = gm->h;
    uint32_t* remap = (uint32_t*)malloc(sizeof(uint32_t) * (gm->nv + 1));
    const float* P = raw ? gm->raw_pos : gm->pos;
    for (uint32_t i = 0; i < gm->nv; ++i) {
        remap[i] = UINT32_MAX;
        if ((P[4 * i + 3] > 0) != (sheet > 0)) continue;
        remap[i] = (uint32_t)iso_mesh_nv(m);
        const double p[3] = {P[4 * i], P[4 * i + 1], P[4 * i + 2]};
        md_array_push_array(m->pos, p, 3, heap);
        if (!raw) {
            const double n[3] = {gm->nrm[4 * i], gm->nrm[4 * i + 1], gm->nrm[4 * i + 2]};
            md_array_push_array(m->nrm, n, 3, heap);
            const double r = gm->nrm[4 * i + 3];
            md_array_push(m->res, r, heap);
        }
    }
    for (uint32_t qi = 0; qi < gm->nq; ++qi) {
        const uint32_t* q = gm->quads + 4 * qi;
        if (remap[q[0]] == UINT32_MAX) continue;
        const uint32_t qq[4] = {remap[q[0]], remap[q[1]], remap[q[2]], remap[q[3]]};
        md_array_push_array(m->quad, qq, 4, heap);
        const uint32_t* t = gm->tris + 6 * qi;
        const uint32_t tt[6] = {remap[t[0]], remap[t[1]], remap[t[2]], remap[t[3]], remap[t[4]], remap[t[5]]};
        md_array_push_array(m->tri, tt, 6, heap);
    }
    free(remap);
}

static const char* iso_gpu_no_device(void) {
    const char* e = md_gpu_last_error();
    return (e && e[0]) ? e : "No GPU device available";
}

// The GPU must find every cell the double precision CPU path finds, produce the same Surface
// Nets mesh over the same lattice, and project it onto the surface just as well.
UTEST(gto_iso_gpu, matches_cpu) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gpu_device_info_t info;
    md_gpu_device_info(g.dev, &info);
    printf("  device: %s (%s)\n", info.name, info.type == MD_GPU_DEVICE_TYPE_CPU ? "software" : "hardware");

    static const int pick[4] = {0, 2, 3, 5};
    const double h = 0.15;
    for (int ci = 0; ci < 4; ++ci) {
        const iso_case_t* tc = &iso_cases[pick[ci]];
        iso_field_t f;
        ASSERT_TRUE(iso_load(&f, tc->file, tc->which, tc->name));

        iso_gpu_mesh_t gm;
        const bool ok = iso_gpu_extract(&g, &f, tc->iso, h, 3, &gm);
        EXPECT_TRUE(ok);
        EXPECT_EQ(gm.overflow, 0u);
        EXPECT_EQ(gm.open_edges, 0u);
        if (!ok) { iso_field_free(&f); continue; }

        // CPU reference on the identical lattice: same root, GROUP bound, 4^3 bricks, double precision
        md_tick_t t0 = md_tick_now();
        iso_octree_t o;
        iso_octree_build_ex(&o, &f, tc->iso, 4.0 * h, ISO_BOUND_SHELL, 0, 0.0);
        int nc = 0;
        iso_leaf_t* cells = iso_bricks_to_cells(&o, 2, &nc);
        iso_lattice_t lat = {.f = &f, .h = h};
        memcpy(lat.origin, o.origin, sizeof(lat.origin));
        iso_map_init(&lat.corner_map, (uint32_t)nc * 2);
        iso_mesh_t cm[2];
        for (int s = 0; s < 2; ++s) iso_surface_nets(&cm[s], &lat, cells, nc, s == 0 ? 1 : -1, tc->iso, NULL);
        const double t_cpu_sn = iso_seconds_since(t0);
        EXPECT_EQ(o.L, gm.L_brick);
        for (int a = 0; a < 3; ++a) EXPECT_NEAR(o.origin[a], gm.origin[a], 1e-12);

        // 1. every brick holding a CPU crossing must be a GPU brick (the float bound stayed conservative)
        iso_map_t gb;
        iso_map_init(&gb, gm.nb);
        for (uint32_t b = 0; b < gm.nb; ++b) iso_map_put(&gb, iso_key3(gm.bricks[4 * b], gm.bricks[4 * b + 1], gm.bricks[4 * b + 2]), b);
        int missing = 0;
        double max_corner_err = 0.0, max_corner_abs = 0.0;
        for (int li = 0; li < (int)md_array_size(o.leaves); ++li) {
            const iso_leaf_t* l = &o.leaves[li];
            uint32_t b;
            const bool have = iso_map_get(&gb, iso_key3(l->x, l->y, l->z), &b);
            // does the CPU see a crossing in this brick?
            bool crossing = false;
            for (int c = 0; c < 64 && !crossing; ++c) {
                const int cx = l->x * 4 + (c & 3), cy = l->y * 4 + ((c >> 2) & 3), cz = l->z * 4 + (c >> 4);
                for (int s = 0; s < 2 && !crossing; ++s) {
                    int mask = 0;
                    for (int k = 0; k < 8; ++k) if ((s == 0 ? 1 : -1) * iso_lattice_corner(&lat, cx + (k & 1), cy + ((k >> 1) & 1), cz + ((k >> 2) & 1)) - tc->iso > 0) mask |= 1 << k;
                    crossing = mask != 0 && mask != 0xFF;
                }
            }
            if (crossing && !have) missing++;
            if (have) {   // 2. corner values: float GPU vs double CPU
                for (int k = 0; k < 125; ++k) {
                    const double cv = iso_lattice_corner(&lat, l->x * 4 + k % 5, l->y * 4 + (k / 5) % 5, l->z * 4 + k / 25);
                    max_corner_err = fmax(max_corner_err, fabs(cv - gm.corners[125 * b + k]));
                    max_corner_abs = fmax(max_corner_abs, fabs(cv));
                }
            }
        }
        EXPECT_EQ(missing, 0);
        EXPECT_LT(max_corner_err, 1e-5 * max_corner_abs);   // float vs double

        printf("\n  %-13s bricks gpu %u / cpu %d, corner |err| max %.2e (max |psi| %.2f)\n", tc->name, gm.nb, (int)md_array_size(o.leaves), max_corner_err, max_corner_abs);
        printf("     gpu (%s): octree %.3fs, mesh + project + 3x relax %.3fs | cpu Surface Nets only %.3fs\n",
            info.type == MD_GPU_DEVICE_TYPE_CPU ? "llvmpipe" : "device", gm.t_octree, gm.t_mesh, t_cpu_sn);

        FILE* obj = NULL;
        if (iso_out_dir()) {
            char name[128];
            snprintf(name, sizeof(name), "gto_iso_gpu_%s.obj", tc->name);
            obj = iso_open_out(name, "w");
        }
        int vbase = 0;
        // 3. the same Surface Nets mesh, and after projection + relaxation a mesh as good as the CPU's
        for (int s = 0; s < 2; ++s) {
            const int sheet = s == 0 ? 1 : -1;
            iso_mesh_t gr, gp;
            iso_gpu_mesh_sheet(&gr, &gm, sheet, tc->iso, true);
            iso_gpu_mesh_sheet(&gp, &gm, sheet, tc->iso, false);
            double cs_g[2], cs_c[2];
            iso_mesh_checksum(&gr, cs_g);
            iso_mesh_checksum(&cm[s], cs_c);
            const int nv_c = iso_mesh_nv(&cm[s]), nq_c = (int)(md_array_size(cm[s].quad) / 4);
            printf("     sheet %c: vertices gpu %d / cpu %d, quads gpu %d / cpu %d, raw position checksum rel diff %.1e\n",
                sheet > 0 ? '+' : '-', iso_mesh_nv(&gr), nv_c, (int)(md_array_size(gr.quad) / 4), nq_c, fabs(cs_g[0] - cs_c[0]) / fmax(1.0, fabs(cs_c[0])));
            EXPECT_EQ(iso_mesh_nv(&gr), nv_c);
            EXPECT_EQ((int)(md_array_size(gr.quad) / 4), nq_c);
            EXPECT_LT(fabs(cs_g[0] - cs_c[0]) / fmax(1.0, fabs(cs_c[0])), 1e-5);

            iso_metrics_t mc, mg;
            iso_mesh_triangulate(&cm[s]);
            iso_mesh_project(&cm[s], &f, 8, NULL);
            iso_mesh_triangulate(&cm[s]);
            iso_mesh_relax(&cm[s], &f, 3, 0.5, NULL);
            iso_mesh_metrics(&mc, &cm[s], &f);
            iso_mesh_metrics(&mg, &gp, &f);
            iso_print_metrics("cpu", &mc);
            iso_print_metrics("gpu", &mg);
            EXPECT_EQ(mg.euler, mc.euler);
            EXPECT_EQ(mg.components, mc.components);
            EXPECT_EQ(mg.boundary_edges, 0);
            EXPECT_GT(mg.orient_ok, 0.99);
            EXPECT_LT(mg.dev_rms, 2.0 * mc.dev_rms + 0.005);
            if (obj) {
                iso_mesh_write_obj(obj, &gp, vbase, sheet > 0 ? "positive" : "negative");
                vbase += iso_mesh_nv(&gp);
            }
            iso_mesh_free(&gr);
            iso_mesh_free(&gp);
            iso_mesh_free(&cm[s]);
        }
        if (obj) fclose(obj);
        iso_map_free(&gb);
        free(cells);
        iso_map_free(&lat.corner_map);
        md_array_free(lat.corner_val, md_get_heap_allocator());
        iso_octree_free(&o);
        iso_gpu_mesh_free(&gm);
        iso_field_free(&f);
    }
    iso_gpu_free(&g);
}
// ---------------------------------------------------------------------------------------------
// Benchmark (GTO_ISO_BENCH=1): gridless extraction on md_gpu against mdlib's dense GPU orbital
// evaluation of the same lattice, which is what an isosurface costs today before any surface
// extraction even starts.
//
//   GTO_ISO_BENCH=1 ./md_unittest --filter='gto_iso_gpu.benchmark'
//   GTO_ISO_BENCH_H=0.2,0.1,0.05    cell sizes (bohr), default 0.15,0.1,0.075,0.05
//   GTO_ISO_BENCH_REPS=7            timed repetitions (median reported), default 5
//
// "total" is one extraction with only the two syncs the pipeline needs (brick count, final
// counters), host side field packing included. "dense" evaluates psi at spacing h over the tight
// padded box (not the power of two octree root) with md_gto_gpu_orbital_launch and no surface extraction at all; dense/tot
// is how many times longer that takes. The per stage columns come from a separate run that syncs after every stage, so they
// include launch and sync overhead and sum to more than the total.
// ---------------------------------------------------------------------------------------------

static int iso_parse_list(const char* s, double* out, int cap) {
    int n = 0;
    while (s && *s && n < cap) {
        char* end;
        const double v = strtod(s, &end);
        if (end == s) break;
        out[n++] = v;
        s = (*end == ',') ? end + 1 : end;
    }
    return n;
}

static double iso_median(double* v, int n) { return iso_percentile(v, n, 0.5); }

typedef struct iso_bench_case_t { const char* file; int which; const char* name; } iso_bench_case_t;

UTEST(gto_iso_gpu, benchmark) {
    const char* on = getenv("GTO_ISO_BENCH");
    if (!on || on[0] != '1') UTEST_SKIP("set GTO_ISO_BENCH=1");
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gpu_device_info_t info;
    md_gpu_device_info(g.dev, &info);
    md_gto_gpu_initialize(g.dev);

    double hs[16];
    int nh = iso_parse_list(getenv("GTO_ISO_BENCH_H"), hs, 16);
    if (nh == 0) { hs[0] = 0.15; hs[1] = 0.1; hs[2] = 0.075; hs[3] = 0.05; nh = 4; }
    const int reps = getenv("GTO_ISO_BENCH_REPS") ? atoi(getenv("GTO_ISO_BENCH_REPS")) : 5;
    const double iso = 0.05;

    static const iso_bench_case_t cases[] = {
        {"amide.h5",          ISO_MO_HOMO, "amide_homo"},
        {"mol.h5",            ISO_MO_HOMO, "mol_homo"},
        {"mol.h5",            ISO_MO_LUMO, "mol_lumo"},
        {"acro-xps.h5",       ISO_MO_HOMO, "acro_homo"},
        {"tq.scf.results.h5", ISO_MO_HOMO, "tq_homo"},
    };

    printf("\n  device: %s, %s | iso %.3f | median of %d\n", info.name, info.driver, iso, reps);
    printf("  %-11s %6s %6s %6s %7s %6s | %8s", "orbital", "h", "root", "bricks", "corners", "verts", "total ms");
    for (int st = 0; st < ISO_GPU_STAGE_COUNT; ++st) printf(" %7s", iso_gpu_stage_name[st]);
    printf(" | %9s %8s %14s\n", "dense ms", "dense/tot", "dense points");

    for (int ci = 0; ci < (int)(sizeof(cases) / sizeof(cases[0])); ++ci) {
        const iso_bench_case_t* bc = &cases[ci];
        vlx_test_t t = {0};
        char path[512];
        snprintf(path, sizeof(path), MD_UNITTEST_DATA_DIR "/vlx/%s", bc->file);
        if (!vlx_test_load(&t, md_str_from_cstr(path), MD_MEGABYTES(256))) { printf("  %-11s (no %s, skipped)\n", bc->name, bc->file); continue; }
        const size_t num_atoms = t.sys.atom.count;
        float* xyz = (float*)malloc(sizeof(float) * 3 * num_atoms);
        md_gto_basis_t basis = {0};
        if (vlx_test_atom_xyz_bohr(xyz, 3 * num_atoms, &t) != num_atoms || !qm_test_basis(&basis, &t)) {
            printf("  %-11s (could not read, skipped)\n", bc->name);
            free(xyz); qm_test_free(&t); continue;
        }
        const size_t num_ao = md_gto_basis_num_ao(&basis);
        double* c = (double*)calloc(num_ao, sizeof(double));
        const size_t lumo = vlx_test_lumo_idx(&t, MD_STR_LIT("orbital/alpha/occupation"));
        qm_test_row(c, num_ao, &t, MD_STR_LIT("orbital/alpha/coefficient"), bc->which == ISO_MO_LUMO ? lumo : lumo - 1);
        iso_field_t f;
        if (!iso_field_init(&f, &basis, xyz, num_atoms, c, bc->name)) { free(xyz); free(c); qm_test_free(&t); continue; }
        printf("  %-11s %zu atoms, %u shells, %zu AOs, %d (atom,l) groups\n", bc->name, num_atoms, basis.num_shells, num_ao, f.num_shells);

        // dense baseline: mdlib's GPU orbital evaluation into a 3D texture
        md_gto_gpu_basis_t gb = md_gto_gpu_basis_create(g.s, &(md_gto_gpu_basis_desc_t){ .basis = &basis, .cutoff = 1.0e-6 });

        for (int hi = 0; hi < nh; ++hi) {
            const double h = hs[hi];
            double origin[3];
            const int Lb = iso_root(&f, iso, 4.0 * h, origin);
            const int N = 4 << Lb;   // cells per axis

            // gridless: warm up, then untimed totals and per stage timings
            iso_gpu_mesh_t gm;
            iso_gpu_opts_t o = {.relax_iters = 3, .no_readback = true};
            if (!iso_gpu_extract_ex(&g, &f, iso, h, &o, &gm)) { printf("  %-11s %6.3f (failed: overflow or lattice too large)\n", bc->name, h); continue; }
            double tot[64], stage[ISO_GPU_STAGE_COUNT][64];
            for (int r = 0; r < reps && r < 64; ++r) {
                md_tick_t t0 = md_tick_now();
                iso_gpu_extract_ex(&g, &f, iso, h, &o, &gm);
                tot[r] = iso_seconds_since(t0) * 1e3;
            }
            double st[ISO_GPU_STAGE_COUNT];
            iso_gpu_opts_t os = {.relax_iters = 3, .no_readback = true, .stage_seconds = st};
            for (int r = 0; r < reps && r < 64; ++r) {
                iso_gpu_extract_ex(&g, &f, iso, h, &os, &gm);
                for (int k = 0; k < ISO_GPU_STAGE_COUNT; ++k) stage[k][r] = st[k] * 1e3;
            }
            const int nr = reps < 64 ? reps : 64;

            // dense: the tight padded box (not the octree's power of two cube) at spacing h,
            // skipped beyond 2^27 points (512 MB of float)
            double dense_ms = NAN;
            double blo[3], bhi[3];
            iso_surface_box(&f, iso, blo, bhi);
            int dd[3];
            for (int a = 0; a < 3; ++a) dd[a] = (int)ceil((bhi[a] - blo[a]) / h) + 1;
            const double nvox = (double)dd[0] * dd[1] * dd[2];
            if (nvox <= (double)(1u << 27)) {
                md_grid_t grid = {
                    .orientation = md_float3x3_ident(),
                    .origin  = md_float3_set((float)blo[0], (float)blo[1], (float)blo[2]),
                    .spacing = md_float3_set((float)h, (float)h, (float)h),
                    .dim     = {dd[0], dd[1], dd[2]},
                };
                md_gpu_texture_t tex = md_gpu_texture_create(g.s, &(md_gpu_texture_desc_t){
                    .type = MD_GPU_TEX_3D, .format = MD_GPU_FORMAT_R32_FLOAT, .usage = MD_GPU_TEX_STORAGE,
                    .width = (uint32_t)dd[0], .height = (uint32_t)dd[1], .depth_or_layers = (uint32_t)dd[2],
                });
                if (tex) {
                    md_gto_gpu_orbital_desc_t od = {
                        .basis = gb, .atom_xyz = xyz, .coeff = c, .out_tex = tex, .grid = &grid,
                    };
                    md_gto_gpu_orbital_launch(g.s, &od);
                    md_gpu_stream_sync(g.s);
                    double dt[64];
                    for (int r = 0; r < nr; ++r) {
                        md_tick_t t0 = md_tick_now();
                        md_gto_gpu_orbital_launch(g.s, &od);
                        md_gpu_stream_sync(g.s);
                        dt[r] = iso_seconds_since(t0) * 1e3;
                    }
                    dense_ms = iso_median(dt, nr);
                    md_gpu_texture_destroy(tex);
                }
            }

            const long corners = (long)gm.nb * 125;
            printf("  %-11s %6.3f %4d^3 %6u %7ld %6u | %8.2f", bc->name, h, N, gm.nb, corners, gm.nv, iso_median(tot, nr));
            for (int k = 0; k < ISO_GPU_STAGE_COUNT; ++k) printf(" %7.2f", iso_median(stage[k], nr));
            if (isnan(dense_ms)) printf(" | %9s %8s %14s\n", "-", "-", "-");
            else printf(" | %9.2f %7.1fx %4dx%4dx%4d\n", dense_ms, dense_ms / iso_median(tot, nr), dd[0], dd[1], dd[2]);
        }
        md_gto_gpu_basis_destroy(g.s, gb);
        iso_field_free(&f);
        free(xyz); free(c);
        qm_test_free(&t);
    }
    md_gto_gpu_shutdown();
    iso_gpu_free(&g);
}

// =============================================================================================
// GPU library path (md_gto_iso_gpu_*, src/shaders/iso/gto_iso_gpu.slang) against the CPU reference
// =============================================================================================

typedef struct iso_gl_case_t { int kind; const char* name; double iso; } iso_gl_case_t;   // kind: -1 HOMO orbital, else ISO_D_*

static md_gto_iso_field_t* iso_gl_field(const iso_dens_src_t* s, int kind, iso_dens_prod_t* p) {
    memset(p, 0, sizeof(*p));
    if (kind < 0) {
        const size_t lumo = vlx_test_lumo_idx((vlx_test_t*)&s->t, MD_STR_LIT("orbital/alpha/occupation"));
        const size_t mo = kind == -1 ? lumo - 1 : lumo;
        return md_gto_iso_field_create(&s->basis, s->xyz, 0, s->C + mo * s->num_ao, md_get_heap_allocator());
    }
    iso_dens_products(p, s, kind);
    return iso_dens_field(s, p);
}

// Converts sheet s of an md_gto_iso_mesh_t for the metrics (as iso_api_sheet).
static double iso_gl_seconds(md_tick_t t0) { return iso_seconds_since(t0); }

UTEST(gto_iso_gpu_lib, matches_cpu_reference) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    iso_dens_src_t s;
    // TEST: GTO_ISO_REF_FILE=mol.h5 compares another system (the cases keep their amide labels)
    ASSERT_TRUE(iso_dens_src_load(&s, getenv("GTO_ISO_REF_FILE") ? getenv("GTO_ISO_REF_FILE") : "amide.h5"));
    static const iso_gl_case_t cases[] = {
        {-1,          "amide_homo",  0.05},
        {ISO_D_SCF,   "amide_scf",   0.02},
        {ISO_D_DIFF,  "amide_diff",  0.004},
        {ISO_D_TRANS, "amide_trans", 0.004},
    };
    const double h = 0.25;
    for (int ci = 0; ci < (int)(sizeof(cases) / sizeof(cases[0])); ++ci) {
        const iso_gl_case_t* gc = &cases[ci];
        iso_dens_prod_t p;
        md_gto_iso_field_t* field = iso_gl_field(&s, gc->kind, &p);
        ASSERT_TRUE(field != NULL);

        // CPU reference: the cache's bricks and double precision corners (stored as float)
        md_gto_iso_cache_t* cache = md_gto_iso_cache_create(field, &(md_gto_iso_cache_desc_t){.cell_size = h, .iso_min = gc->iso}, md_get_heap_allocator());
        ASSERT_TRUE(cache != NULL);
        md_gto_iso_mesh_t cm;
        ASSERT_TRUE(md_gto_iso_mesh_extract(&cm, cache, &(md_gto_iso_mesh_desc_t){.iso = gc->iso, .project_iterations = 8, .relax_iterations = 3}, md_get_heap_allocator()));

        // GPU
        const md_gto_iso_field_t* fl[1] = {field};
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, fl, 1, md_get_heap_allocator());
        ASSERT_TRUE(set != NULL);
        md_gto_iso_gpu_desc_t gd = {.cell_size = h, .project_iterations = 8, .relax_iterations = 3};
        gd.iso[0] = gc->iso;
        isog_debug_t dbg = {0};
        isog_debug = &dbg;
        md_gto_iso_gpu_mesh_t gm;
        md_tick_t t0 = md_tick_now();
        ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &gm));
        const double t_gpu = iso_gl_seconds(t0);
        isog_debug = NULL;

        // same lattice
        EXPECT_NEAR(dbg.origin[0], cache->origin[0], 1e-9);
        EXPECT_EQ(dbg.brick_level, cache->brick_levels);

        // rigor: every cell whose double corners cross lies in a GPU brick with that sheet
        iso_map_t gmap;
        iso_map_init(&gmap, dbg.num_bricks + 1);
        uint32_t gpu_bricks = 0;
        for (uint32_t b = 0; b < dbg.num_bricks; ++b) {
            if (dbg.bricks[4 * b + 3] == 0) continue;   // a rejected sibling that kept its slot (the point list's order)
            iso_map_put(&gmap, iso_key3((int)dbg.bricks[4 * b], (int)dbg.bricks[4 * b + 1], (int)dbg.bricks[4 * b + 2]), b);
            gpu_bricks++;
        }
        long crossing = 0, missed = 0, compared = 0, sign_flips = 0;
        double max_err = 0.0, max_val = 0.0;
        const iso_brick_store_t* st = &cache->store;
        iso_field_t own;
        const iso_field_t* f = iso_field_with_groups(&own, &field->f);
        ASSERT_TRUE(f != NULL);
        iso_lattice_t lat = {.f = f, .h = h, .store = st};
        memcpy(lat.origin, cache->origin, sizeof(lat.origin));
        for (uint32_t b = 0; b < st->num_bricks; ++b) {
            const int32_t* bc = st->coord + 4 * b;
            uint32_t gb;
            const bool have = iso_map_get(&gmap, iso_key3(bc[0], bc[1], bc[2]), &gb);
            for (int cell = 0; cell < 64; ++cell) {
                const int x = bc[0] * 4 + (cell & 3), y = bc[1] * 4 + ((cell >> 2) & 3), z = bc[2] * 4 + (cell >> 4);
                for (int sh = 0; sh < 2; ++sh) {
                    const double sg = sh == 0 ? 1.0 : -1.0;
                    int pos = 0;
                    for (int k = 0; k < 8; ++k) pos += sg * iso_lattice_corner(&lat, x + (k & 1), y + ((k >> 1) & 1), z + ((k >> 2) & 1)) - gc->iso > 0.0;
                    if (pos == 0 || pos == 8) continue;
                    crossing++;
                    if (!have || !((dbg.bricks[4 * gb + 3] >> sh) & 1u)) missed++;
                }
            }
            if (!have) continue;
            // corner values where both have them
            for (int k = 0; k < 125; ++k) {
                const float cv = st->corner[125 * (size_t)b + k];
                if (cv != cv) continue;   // not owned by this CPU brick
                const float gv = dbg.corners[125 * (size_t)dbg.slots[gb] + k];
                compared++;
                max_err = fmax(max_err, fabs((double)gv - cv));
                max_val = fmax(max_val, fabs(cv));
                for (int sh = 0; sh < 2; ++sh) {
                    const double sg = sh == 0 ? 1.0 : -1.0;
                    sign_flips += (sg * cv - gc->iso > 0.0) != (sg * gv - gc->iso > 0.0);
                }
            }
        }
        iso_map_free(&gmap);

        // the GPU mesh against the double precision field
        md_gto_iso_mesh_t hm;
        ASSERT_TRUE(md_gto_iso_gpu_mesh_read(g.s, &gm, 0, &hm, md_get_heap_allocator()));
        printf("  %-12s h %.2f iso %.3f: bricks GPU %u CPU %u | crossing cells %ld, missed by GPU %ld | corners %ld: max |gpu-cpu| %.1e (max |f| %.1e), sign flips at iso %ld | %.2fs\n",
            gc->name, h, gc->iso, gpu_bricks, st->num_bricks, crossing, missed, compared, max_err, max_val, sign_flips, t_gpu);
        EXPECT_EQ(missed, 0);
        EXPECT_LT(max_err, 1.0e-5 * fmax(max_val, 1.0));
        EXPECT_EQ(gm.open_edges, 0u);
        for (int sh = 0; sh < 2; ++sh) {
            printf("     sheet %c: vertices GPU %u CPU %u, triangles GPU %u CPU %u\n", sh == 0 ? '+' : '-',
                hm.sheet_vertex_count[sh], cm.sheet_vertex_count[sh], hm.sheet_index_count[sh] / 3, cm.sheet_index_count[sh] / 3);
            // counts can differ only through corners whose float and double values straddle the iso value
            const double dv = fabs((double)hm.sheet_vertex_count[sh] - cm.sheet_vertex_count[sh]);
            EXPECT_LE(dv, 4.0 * sign_flips + 0.0);
            if (!hm.sheet_vertex_count[sh]) continue;
            iso_mesh_t mg, mc;
            iso_api_sheet(&mg, &hm, sh, gc->iso, h);
            iso_api_sheet(&mc, &cm, sh, gc->iso, h);
            iso_metrics_t eg, ec;
            iso_mesh_metrics(&eg, &mg, f);
            iso_mesh_metrics(&ec, &mc, f);
            printf("     sheet %c GPU  ", sh == 0 ? '+' : '-'); iso_print_metrics("", &eg);
            printf("     sheet %c CPU  ", sh == 0 ? '+' : '-'); iso_print_metrics("", &ec);
            EXPECT_EQ(eg.boundary_edges, 0);
            EXPECT_EQ(eg.euler, ec.euler);
            EXPECT_GT(eg.orient_ok, 0.99);
            // the same pipeline in float: as close to the surface as the double one
            EXPECT_LT(eg.dev_rms, 1.2 * ec.dev_rms + 0.005);
            EXPECT_LT(eg.vert_res_max, 1.0e-3);
            iso_mesh_free(&mg);
            iso_mesh_free(&mc);
        }
        iso_field_free(&own);
        md_gto_iso_mesh_free(&hm);
        md_gto_iso_gpu_mesh_free(g.s, &gm);
        md_gto_iso_gpu_set_destroy(g.s, set);
        free(dbg.bricks); free(dbg.slots); free(dbg.corners);
        md_gto_iso_mesh_free(&cm);
        md_gto_iso_cache_destroy(cache);
        md_gto_iso_field_destroy(field);
        iso_dens_prod_free(&p);
    }
    iso_dens_src_free(&s);
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// LOL and ELF (composite fields) on the GPU against the CPU cache: no crossing cell of the double precision lattice
// outside the GPU's bricks, the corners as close as float allows, and the meshes alike (closed, the same topology, as
// close to the surface). At the default evaluation cutoff (1e-6) the corners in the tails differ by up to 3e-4: rho and
// tau there are of the order of the AOs the cutoff drops, and LOL is their ratio; at 1e-10 the composite's arithmetic
// in float is what is left (1e-5).
UTEST(gto_iso_gpu_lib, composite_matches_cpu) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    typedef struct { const char* file; int elf; double h, iso; bool open; } ccase_t;
    static const ccase_t cases[] = {
        {"h2o.h5",   0, 0.2,  0.6, false},
        {"amide.h5", 0, 0.25, 0.6, false},
        {"h2o.h5",   1, 0.2,  0.8, false},
        {"amide.h5", 1, 0.25, 0.8, false},
        {"h2o.h5",   0, 0.2,  0.6, true},     // two spins
        {"h2o.h5",   1, 0.2,  0.8, true},
    };
    for (int ci = 0; ci < 2 * (int)(sizeof(cases) / sizeof(cases[0])); ++ci) {
        const ccase_t* c = &cases[ci / 2];
        const int eps = ci % 2 ? 10 : 0;    // the switch's (1e-6), 1e-10
        iso_lol_src_t l;
        ASSERT_TRUE(iso_lol_src_load_ex(&l, c->file, 1e-6, c->open));
        md_gto_iso_field_t* field = c->elf ? l.elf : l.lol;
        const double h = c->h;

        md_gto_iso_cache_t* cache = md_gto_iso_cache_create(field, &(md_gto_iso_cache_desc_t){.cell_size = h, .iso_min = c->iso}, md_get_heap_allocator());
        ASSERT_TRUE(cache != NULL);
        md_gto_iso_mesh_t cm;
        ASSERT_TRUE(md_gto_iso_mesh_extract(&cm, cache, &(md_gto_iso_mesh_desc_t){.iso = c->iso, .project_iterations = 8, .relax_iterations = 3}, md_get_heap_allocator()));

        const md_gto_iso_field_t* fl[1] = {field};
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, NULL, NULL, 0, fl, 1, md_get_heap_allocator());
        ASSERT_TRUE(set != NULL);
        ASSERT_TRUE(md_gto_iso_gpu_set_cutoff(g.s, set, eps));
        md_gto_iso_gpu_desc_t gd = {.cell_size = h, .project_iterations = 8, .relax_iterations = 3};
        gd.iso[0] = c->iso;
        isog_debug_t dbg = {0};
        isog_debug = &dbg;
        md_gto_iso_gpu_mesh_t gm;
        md_tick_t t0 = md_tick_now();
        ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &gm));
        const double t_gpu = iso_gl_seconds(t0);
        isog_debug = NULL;
        EXPECT_EQ(gm.num_fields, 1u);
        EXPECT_NEAR(dbg.origin[0], cache->origin[0], 1e-9);
        EXPECT_EQ(dbg.brick_level, cache->brick_levels);

        iso_map_t gmap;
        iso_map_init(&gmap, dbg.num_bricks + 1);
        uint32_t gpu_bricks = 0;
        for (uint32_t b = 0; b < dbg.num_bricks; ++b) {
            if ((dbg.bricks[4 * b + 3] & 3u) == 0) continue;
            iso_map_put(&gmap, iso_key3((int)dbg.bricks[4 * b], (int)dbg.bricks[4 * b + 1], (int)dbg.bricks[4 * b + 2]), b);
            gpu_bricks++;
        }
        long crossing = 0, missed = 0, compared = 0, sign_flips = 0;
        double max_err = 0.0;
        const iso_brick_store_t* st = &cache->store;
        iso_lattice_t lat = {.f = &field->f, .h = h, .store = st};
        memcpy(lat.origin, cache->origin, sizeof(lat.origin));
        for (uint32_t b = 0; b < st->num_bricks; ++b) {
            const int32_t* bc = st->coord + 4 * b;
            uint32_t gb;
            const bool have = iso_map_get(&gmap, iso_key3(bc[0], bc[1], bc[2]), &gb);
            for (int cell = 0; cell < 64; ++cell) {
                const int x = bc[0] * 4 + (cell & 3), y = bc[1] * 4 + ((cell >> 2) & 3), z = bc[2] * 4 + (cell >> 4);
                int pos = 0;
                for (int k = 0; k < 8; ++k) pos += iso_lattice_corner(&lat, x + (k & 1), y + ((k >> 1) & 1), z + ((k >> 2) & 1)) - c->iso > 0.0;
                if (pos == 0 || pos == 8) continue;
                crossing++;
                if (!have || !(dbg.bricks[4 * gb + 3] & 1u)) missed++;
            }
            if (!have) continue;
            for (int k = 0; k < 125; ++k) {
                const float cv = st->corner[125 * (size_t)b + k];
                if (cv != cv) continue;
                const float gv = dbg.corners[125 * (size_t)dbg.slots[gb] + k];
                compared++;
                max_err = fmax(max_err, fabs((double)gv - cv));
                sign_flips += (cv - c->iso > 0.0) != (gv - c->iso > 0.0);
            }
        }
        iso_map_free(&gmap);

        md_gto_iso_mesh_t hm;
        ASSERT_TRUE(md_gto_iso_gpu_mesh_read(g.s, &gm, 0, &hm, md_get_heap_allocator()));
        printf("  %-9s %s%s h %.2f iso %.2f cutoff 1e-%d: bricks GPU %u CPU %u | crossing cells %ld, missed by GPU %ld | corners %ld: max |gpu-cpu| %.1e, sign flips %ld | %.2fs\n",
               c->file, c->elf ? "ELF" : "LOL", c->open ? " (2 spins)" : "", h, c->iso, eps ? eps : 6, gpu_bricks, st->num_bricks, crossing, missed, compared, max_err, sign_flips, t_gpu);
        EXPECT_EQ(missed, 0);
        EXPECT_LT(max_err, eps ? 2.0e-5 : 1.0e-3);
        EXPECT_EQ(gm.open_edges, 0u);
        EXPECT_EQ(hm.sheet_vertex_count[1], 0u);
        printf("     vertices GPU %u CPU %u, triangles GPU %u CPU %u\n", hm.sheet_vertex_count[0], cm.sheet_vertex_count[0], hm.sheet_index_count[0] / 3, cm.sheet_index_count[0] / 3);
        EXPECT_LE(fabs((double)hm.sheet_vertex_count[0] - cm.sheet_vertex_count[0]), 4.0 * sign_flips);
        EXPECT_GT(hm.sheet_vertex_count[0], 0u);
        if (hm.sheet_vertex_count[0]) {
            iso_mesh_t mg, mc;
            iso_api_sheet(&mg, &hm, 0, c->iso, h);
            iso_api_sheet(&mc, &cm, 0, c->iso, h);
            iso_metrics_t eg, ec;
            iso_mesh_metrics(&eg, &mg, &field->f);
            iso_mesh_metrics(&ec, &mc, &field->f);
            printf("     GPU  "); iso_print_metrics("", &eg);
            printf("     CPU  "); iso_print_metrics("", &ec);
            EXPECT_EQ(eg.boundary_edges, 0);
            EXPECT_EQ(eg.euler, ec.euler);
            EXPECT_GT(eg.orient_ok, ec.orient_ok - 0.01);     // LOL's small pieces at 0.2 bohr: 0.96 on both
            EXPECT_LT(eg.dev_rms, 1.2 * ec.dev_rms + 0.005);
            iso_mesh_free(&mg);
            iso_mesh_free(&mc);
        }
        md_gto_iso_mesh_free(&hm);
        md_gto_iso_gpu_mesh_free(g.s, &gm);
        md_gto_iso_gpu_set_destroy(g.s, set);
        free(dbg.bricks); free(dbg.slots); free(dbg.corners);
        md_gto_iso_mesh_free(&cm);
        md_gto_iso_cache_destroy(cache);
        iso_lol_src_free(&l);
    }
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// A lattice as deep as the GPU's takes (ISOG_MAX_BRICK_LEVEL: 1024 bricks a side): two s functions 150, 300 and 600
// bohr apart, psi = phi_A + phi_B at 0.05 (a sphere of 1.6 bohr about each), cells of 0.12 bohr - brick levels 9, 10
// and 11. To 10 the GPU's mesh is the CPU's (its lattice to 2^18 bricks a side): the same level, as many vertices
// within the corners whose float and double straddle the iso value, closed; past it the job is refused (logged),
// the extraction false.
UTEST(gto_iso_gpu_lib, deep_lattice) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    md_gto_shell_t sh[2] = {{0, 0, 1, 0}, {1, 1, 1, 0}};
    const float alpha[2] = {1.0f, 1.0f};
    const float coeff[2] = {(float)pow(2.0 / M_PI, 0.75), (float)pow(2.0 / M_PI, 0.75)};
    const md_gto_basis_t basis = {2, 2, sh, (float*)alpha, (float*)coeff};
    const double c[2] = {1.0, 1.0};
    const double h = 0.12, iso = 0.05;
    static const double dist[3] = {150.0, 300.0, 600.0};
    for (int di = 0; di < 3; ++di) {
        const float xyz[6] = {-0.5f * (float)dist[di], 1.3f, -0.7f, 0.5f * (float)dist[di], -0.4f, 2.1f};
        md_gto_iso_field_t* field = md_gto_iso_field_create(&basis, xyz, 0, c, md_get_heap_allocator());
        ASSERT_TRUE(field != NULL);
        const md_gto_iso_field_t* fl[1] = {field};
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &basis, xyz, 0, fl, 1, md_get_heap_allocator());
        ASSERT_TRUE(set != NULL);
        md_gto_iso_gpu_desc_t gd = {.cell_size = h, .project_iterations = 8, .relax_iterations = 3};
        gd.iso[0] = iso;
        isog_debug_t dbg = {0};
        isog_debug = &dbg;
        md_gto_iso_gpu_mesh_t gm;
        const bool ok = md_gto_iso_gpu_extract(g.s, set, &gd, &gm);
        isog_debug = NULL;
        md_gto_iso_cache_t* cache = md_gto_iso_cache_create(field, &(md_gto_iso_cache_desc_t){.cell_size = h, .iso_min = iso}, md_get_heap_allocator());
        ASSERT_TRUE(cache != NULL);
        const int L = cache->brick_levels;
        if (L > ISOG_MAX_BRICK_LEVEL) {
            printf("  %3.0f bohr apart: brick level %d, past %d: the GPU's extraction refused (%s)\n", dist[di], L, ISOG_MAX_BRICK_LEVEL, ok ? "it was not" : "it was");
            EXPECT_FALSE(ok);
            if (ok) md_gto_iso_gpu_mesh_free(g.s, &gm);
        } else {
            md_gto_iso_mesh_t cm, hm;
            ASSERT_TRUE(md_gto_iso_mesh_extract(&cm, cache, &(md_gto_iso_mesh_desc_t){.iso = iso, .project_iterations = 8, .relax_iterations = 3}, md_get_heap_allocator()));
            ASSERT_TRUE(ok);
            ASSERT_TRUE(md_gto_iso_gpu_mesh_read(g.s, &gm, 0, &hm, md_get_heap_allocator()));
            // the vertices are about the two atoms, within 1.6 bohr and a cell
            double worst = 0.0;
            for (uint32_t v = 0; v < hm.vertex_count; ++v) {
                const float* p = hm.position + 3 * (size_t)v;
                double r = DBL_MAX;
                for (int a = 0; a < 2; ++a) {
                    const double dx = p[0] - xyz[3 * a], dy = p[1] - xyz[3 * a + 1], dz = p[2] - xyz[3 * a + 2];
                    r = fmin(r, sqrt(dx * dx + dy * dy + dz * dz));
                }
                worst = fmax(worst, fabs(r - sqrt(log(coeff[0] / iso))));
            }
            printf("  %3.0f bohr apart: brick level GPU %d CPU %d; vertices GPU %u CPU %u, triangles GPU %u CPU %u, open edges %u; "
                   "max |r - r_iso| %.1e bohr\n", dist[di], dbg.brick_level, L, hm.vertex_count, cm.vertex_count, hm.index_count / 3,
                   cm.index_count / 3, gm.open_edges, worst);
            EXPECT_EQ(dbg.brick_level, L);
            EXPECT_EQ(gm.open_edges, 0u);
            EXPECT_GT(hm.vertex_count, 0u);
            EXPECT_LE(fabs((double)hm.vertex_count - cm.vertex_count), 0.01 * cm.vertex_count);
            EXPECT_LT(worst, 0.01);
            md_gto_iso_mesh_free(&hm);
            md_gto_iso_mesh_free(&cm);
            md_gto_iso_gpu_mesh_free(g.s, &gm);
        }
        free(dbg.bricks); free(dbg.slots); free(dbg.corners);
        md_gto_iso_cache_destroy(cache);
        md_gto_iso_gpu_set_destroy(g.s, set);
        md_gto_iso_field_destroy(field);
    }
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// Several fields in one set give each field exactly the mesh it gets alone.
UTEST(gto_iso_gpu_lib, fields_batch_like_alone) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    iso_dens_src_t s;
    ASSERT_TRUE(iso_dens_src_load(&s, "amide.h5"));
    const size_t lumo = vlx_test_lumo_idx(&s.t, MD_STR_LIT("orbital/alpha/occupation"));
    enum { NF = 5 };
    md_gto_iso_field_t* fields[NF];
    double iso[NF];
    for (int k = 0; k < 4; ++k) { fields[k] = md_gto_iso_field_create(&s.basis, s.xyz, 0, s.C + (lumo - 2 + k) * s.num_ao, md_get_heap_allocator()); iso[k] = 0.05; }
    iso_dens_prod_t p;
    iso_dens_products(&p, &s, ISO_D_TRANS);
    fields[4] = iso_dens_field(&s, &p);
    iso[4] = 0.004;
    for (int k = 0; k < NF; ++k) ASSERT_TRUE(fields[k] != NULL);
    const double h = 0.25;
    md_gto_iso_gpu_set_t* all = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, (const md_gto_iso_field_t* const*)fields, NF, md_get_heap_allocator());
    ASSERT_TRUE(all != NULL);
    md_gto_iso_gpu_desc_t gd = {.cell_size = h, .project_iterations = 4};
    for (int k = 0; k < NF; ++k) gd.iso[k] = iso[k];
    md_gto_iso_gpu_mesh_t gm;
    ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, all, &gd, &gm));
    printf("  %d fields together: %u bricks (union), %u corner slots, %u vertices\n", NF, gm.num_bricks, gm.num_corner_slots, gm.vertex_count);
    uint32_t sum_slots = 0;
    for (int k = 0; k < NF; ++k) {
        const md_gto_iso_field_t* one[1] = {fields[k]};
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, one, 1, md_get_heap_allocator());
        md_gto_iso_gpu_desc_t d1 = {.cell_size = h, .project_iterations = 4};
        d1.iso[0] = iso[k];
        md_gto_iso_gpu_mesh_t m1;
        ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &d1, &m1));
        // the bricks as the batch's octree finds them: an orbital alone is tested more closely (iso_octree_model)
        const int levels = isog_model_levels;
        isog_model_levels = 0;
        md_gto_iso_gpu_mesh_t m0;
        ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &d1, &m0));
        isog_model_levels = levels;
        EXPECT_LE(m1.num_bricks, m0.num_bricks);
        sum_slots += m0.num_bricks;
        md_gto_iso_gpu_mesh_free(g.s, &m0);
        printf("    field %d alone: %u bricks, vertices %u + %u (together %u + %u)\n", k, m1.num_bricks,
            m1.vertex_count_of[0][0], m1.vertex_count_of[0][1], gm.vertex_count_of[k][0], gm.vertex_count_of[k][1]);
        // the union root can be larger than a field's own, which moves its lattice: compare on the same lattice
        const bool same = m1.cells_per_axis == gm.cells_per_axis && m1.origin[0] == gm.origin[0] && m1.origin[1] == gm.origin[1] && m1.origin[2] == gm.origin[2];
        if (same) {
            EXPECT_EQ(m1.vertex_count_of[0][0], gm.vertex_count_of[k][0]);
            EXPECT_EQ(m1.vertex_count_of[0][1], gm.vertex_count_of[k][1]);
            EXPECT_EQ(m1.index_count_of[0][0], gm.index_count_of[k][0]);
            EXPECT_EQ(m1.index_count_of[0][1], gm.index_count_of[k][1]);
        } else {
            printf("      (another lattice: the union's root is larger)\n");
        }
        md_gto_iso_gpu_mesh_free(g.s, &m1);
        md_gto_iso_gpu_set_destroy(g.s, set);
    }
    EXPECT_EQ(gm.num_corner_slots <= sum_slots, true);
    md_gto_iso_gpu_mesh_free(g.s, &gm);
    md_gto_iso_gpu_set_destroy(g.s, all);
    for (int k = 0; k < NF; ++k) md_gto_iso_field_destroy(fields[k]);
    iso_dens_prod_free(&p);
    iso_dens_src_free(&s);
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}


// What the surfaces of a mesh enclose, by the divergence theorem
static double iso_mesh_volume(const md_gto_iso_mesh_t* m) {
    double v = 0.0;
    for (uint32_t i = 0; i + 2 < m->index_count; i += 3) {
        const float* p = m->position + 3 * (size_t)m->index[i];
        const float* q = m->position + 3 * (size_t)m->index[i + 1];
        const float* r = m->position + 3 * (size_t)m->index[i + 2];
        v += (double)p[0] * ((double)q[1] * r[2] - (double)q[2] * r[1])
           + (double)p[1] * ((double)q[2] * r[0] - (double)q[0] * r[2])
           + (double)p[2] * ((double)q[0] * r[1] - (double)q[1] * r[0]);
    }
    return v / 6.0;
}

// Every vertex of an orbital's surface, and not some of them: within the tolerance of the projection of where the field is
// the iso value, and its normal along the gradient there. Near a saddle the gradient is small and turns fast, and the
// last step of the projection is not a small error (step_is_last). One orbital alone and several have kernels of their own.
UTEST(gto_iso_gpu_lib, every_vertex_is_on_the_surface) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    iso_dens_src_t s;
    ASSERT_TRUE(iso_dens_src_load(&s, "mol.h5"));
    enum { NF = 12 };
    const size_t lumo = vlx_test_lumo_idx(&s.t, MD_STR_LIT("orbital/alpha/occupation"));
    const double iso = 0.03, h = 0.2;
    md_allocator_i* alloc = md_get_heap_allocator();
    md_gto_iso_field_t* fields[NF];
    for (int f = 0; f < NF; ++f) {
        fields[f] = md_gto_iso_field_create(&s.basis, s.xyz, 0, s.C + (lumo - NF / 2 + f) * s.num_ao, alloc);
        ASSERT_TRUE(fields[f] != NULL);
    }
    for (int nf = 1; nf <= 4; nf += 3) {
        double off = 0.0, turned = 0.0;
        size_t count = 0;
        for (int first = 0; first < NF; first += nf) {
            md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, (const md_gto_iso_field_t* const*)fields + first, (uint32_t)nf, alloc);
            ASSERT_TRUE(set != NULL);
            md_gto_iso_gpu_desc_t gd = {.cell_size = h, .project_iterations = 8, .relax_iterations = 3};
            for (int f = 0; f < nf; ++f) gd.iso[f] = iso;
            md_gto_iso_gpu_mesh_t gm;
            ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &gm));
            for (int f = 0; f < nf; ++f) {
                md_gto_iso_mesh_t m;
                ASSERT_TRUE(md_gto_iso_gpu_mesh_read(g.s, &gm, (uint32_t)f, &m, alloc));
                double* val  = md_alloc(alloc, sizeof(double) * 4 * m.vertex_count);
                double* grad = val + m.vertex_count;
                md_gto_iso_field_evaluate(fields[first + f], m.position, m.vertex_count, 0, val, grad);
                for (size_t v = 0; v < m.vertex_count; ++v) {
                    const double* gr = grad + 3 * v;
                    const double len = sqrt(gr[0] * gr[0] + gr[1] * gr[1] + gr[2] * gr[2]);
                    const double c   = -(m.normal[3 * v] * gr[0] + m.normal[3 * v + 1] * gr[1] + m.normal[3 * v + 2] * gr[2]) / len * (val[v] < 0.0 ? -1.0 : 1.0);
                    off    = MD_MAX(off, fabs(fabs(val[v]) - iso) / len);
                    turned = MD_MAX(turned, acos(MD_CLAMP(c, -1.0, 1.0)));
                }
                count += m.vertex_count;
                md_free(alloc, val, sizeof(double) * 4 * m.vertex_count);
                md_gto_iso_mesh_free(&m);
            }
            md_gto_iso_gpu_mesh_free(g.s, &gm);
            md_gto_iso_gpu_set_destroy(g.s, set);
        }
        printf("  %d at once: %zu vertices, at most %.4f h off the surface, normals %.2f degrees\n", nf, count, off / h, MD_RAD_TO_DEG(turned));
        EXPECT_LT(off, 1.5e-2 * h);     // converged within 1e-2 h (ISOG_NEWTON_TOL_EXP), or predicted to be
        EXPECT_LT(turned, 0.1);
    }
    for (int f = 0; f < NF; ++f) md_gto_iso_field_destroy(fields[f]);
    iso_dens_src_free(&s);
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// Sets of orbitals, one and several, on a system of thousands of shells (copies of a molecule side by side, each with
// some of its frontier orbitals): the shells ordered in space with their blocks passed over, the angular part as one
// polynomial. Closed surfaces of the CPU's Euler characteristic, which a piece passed over would change, enclosing the
// volume the CPU's do; and at the vertices |f| the isovalue and the normal along -grad f by the CPU, in double.
UTEST(gto_iso_gpu_lib, orbitals_of_many_shells) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    iso_dens_src_t s;
    ASSERT_TRUE(iso_dens_src_load(&s, "mol.h5"));
    const size_t lumo = vlx_test_lumo_idx(&s.t, MD_STR_LIT("orbital/alpha/occupation"));
    enum { NX = 3, NY = 2, NZ = 2, COPIES = NX * NY * NZ, NF = 3 };
    md_allocator_i* arena = md_vm_arena_create(MD_GIGABYTES(1));
    const size_t na = s.num_atoms, nao = s.num_ao;
    float* xyz = md_alloc(arena, sizeof(float) * 3 * na * COPIES);
    md_gto_basis_t basis = s.basis;
    basis.num_shells = s.basis.num_shells * COPIES;
    basis.shells = md_alloc(arena, sizeof(md_gto_shell_t) * basis.num_shells);
    double* C = md_alloc(arena, sizeof(double) * NF * nao * COPIES);
    float lo[3] = {FLT_MAX, FLT_MAX, FLT_MAX}, hi[3] = {-FLT_MAX, -FLT_MAX, -FLT_MAX};
    for (size_t i = 0; i < 3 * na; ++i) { lo[i % 3] = MD_MIN(lo[i % 3], s.xyz[i]); hi[i % 3] = MD_MAX(hi[i % 3], s.xyz[i]); }
    for (int c = 0; c < COPIES; ++c) {
        const int at[3] = { c % NX, (c / NX) % NY, c / (NX * NY) };
        for (size_t i = 0; i < 3 * na; ++i) xyz[3 * na * c + i] = s.xyz[i] + (float)at[i % 3] * (hi[i % 3] - lo[i % 3] + 5.0f);
        for (uint32_t k = 0; k < s.basis.num_shells; ++k) {
            basis.shells[s.basis.num_shells * c + k] = s.basis.shells[k];
            basis.shells[s.basis.num_shells * c + k].atom_idx += (uint32_t)(na * c);
        }
        for (int f = 0; f < NF; ++f) {
            const double w = (c + f) % 3 == 0 ? 0.0 : (c & 1) ? -0.8 : 1.0;     // on some copies, not on others
            for (size_t i = 0; i < nao; ++i) C[(size_t)f * nao * COPIES + nao * c + i] = w * s.C[(lumo - 2 + f) * nao + i];
        }
    }
    md_gto_iso_field_t* fields[NF];
    for (int f = 0; f < NF; ++f) {
        fields[f] = md_gto_iso_field_create(&basis, xyz, 0, C + (size_t)f * nao * COPIES, md_get_heap_allocator());
        ASSERT_TRUE(fields[f] != NULL);
    }
    printf("  %u shells, %zu AOs\n", basis.num_shells, nao * COPIES);

    const double iso = 0.03, h = 0.35;
    double* ao = md_alloc(arena, sizeof(double) * 4 * nao * COPIES);
    double* aog = ao + nao * COPIES;
    double volume[NF];
    int    euler[NF];       // vertices - edges + triangles, 3 edges to 2 triangles of a closed surface
    for (int f = 0; f < NF; ++f) {
        md_gto_iso_cache_t* cache = md_gto_iso_cache_create(fields[f], &(md_gto_iso_cache_desc_t){.cell_size = h, .iso_min = iso}, md_get_heap_allocator());
        ASSERT_TRUE(cache != NULL);
        md_gto_iso_mesh_t m;
        ASSERT_TRUE(md_gto_iso_mesh_extract(&m, cache, &(md_gto_iso_mesh_desc_t){.iso = iso, .project_iterations = 8, .relax_iterations = 3}, md_get_heap_allocator()));
        volume[f] = iso_mesh_volume(&m);
        euler[f]  = (int)m.vertex_count - (int)(m.index_count / 6);
        printf("  orbital %d, CPU: %u vertices, %u triangles, enclosing %.4f bohr^3\n", f, m.vertex_count, m.index_count / 3, volume[f]);
        EXPECT_GT(volume[f], 0.0);
        md_gto_iso_mesh_free(&m);
        md_gto_iso_cache_destroy(cache);
    }
    for (int nf = 1; nf <= NF; nf += NF - 1) {
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &basis, xyz, 0, (const md_gto_iso_field_t* const*)fields, (uint32_t)nf, md_get_heap_allocator());
        ASSERT_TRUE(set != NULL);
        // the radial functions of the molecule, whatever the number of copies
        EXPECT_LT(set->num_radial, s.basis.num_shells);
        md_gto_iso_gpu_desc_t gd = {.cell_size = h, .project_iterations = 8, .relax_iterations = 3};
        for (int f = 0; f < nf; ++f) gd.iso[f] = iso;
        md_gto_iso_gpu_mesh_t gm;
        ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &gm));
        EXPECT_EQ(gm.open_edges, 0u);
        double worst = 0.0, angle = 0.0, off = 0.0;
        for (int f = 0; f < nf; ++f) {
            md_gto_iso_mesh_t m;
            ASSERT_TRUE(md_gto_iso_gpu_mesh_read(g.s, &gm, (uint32_t)f, &m, md_get_heap_allocator()));
            ASSERT_GT(m.vertex_count, 1000u);
            EXPECT_EQ((int)m.vertex_count - (int)(m.index_count / 6), euler[f]);
            off = MD_MAX(off, fabs(iso_mesh_volume(&m) / volume[f] - 1.0));
            for (size_t v = 0; v < m.vertex_count; v += m.vertex_count / 300) {
                const double p[3] = { m.position[3 * v], m.position[3 * v + 1], m.position[3 * v + 2] };
                qm_test_ao_at(ao, aog, &basis, xyz, p);
                double u = 0.0, gr[3] = {0, 0, 0};
                for (size_t i = 0; i < nao * COPIES; ++i) {
                    const double c = C[(size_t)f * nao * COPIES + i];
                    u += c * ao[i];
                    for (int k = 0; k < 3; ++k) gr[k] += c * aog[3 * i + k];
                }
                const double gl = sqrt(gr[0] * gr[0] + gr[1] * gr[1] + gr[2] * gr[2]);
                worst = MD_MAX(worst, fabs(fabs(u) - iso) / gl);
                const double sg = u > 0.0 ? -1.0 : 1.0;
                const double cs = sg * (gr[0] * m.normal[3 * v] + gr[1] * m.normal[3 * v + 1] + gr[2] * m.normal[3 * v + 2]) / gl;
                angle = MD_MAX(angle, acos(MD_MIN(1.0, MD_MAX(-1.0, cs))));
            }
            md_gto_iso_mesh_free(&m);
        }
        printf("  %d orbital%s: %u vertices, %u triangles, %u open edges; the volume within %.1e of the CPU's, the vertices within %.2e bohr of the surface, the normals within %.2e rad\n",
               nf, nf > 1 ? "s" : "", gm.vertex_count, gm.index_count / 3, gm.open_edges, off, worst, angle);
        EXPECT_LT(off, 3.0e-3);           // the vertices stop within a tolerance of the surface, short of the CPU's
        EXPECT_LT(worst, 1.2e-2 * h);     // converged within 1e-2 h (ISOG_NEWTON_TOL_EXP)
        EXPECT_LT(angle, 0.1);            // the normals are of the last evaluation, a step before the vertex's place: 0.076 at the worst of all the vertices
        md_gto_iso_gpu_mesh_free(g.s, &gm);
        md_gto_iso_gpu_set_destroy(g.s, set);
    }
    for (int f = 0; f < NF; ++f) md_gto_iso_field_destroy(fields[f]);
    md_vm_arena_destroy(arena);
    iso_dens_src_free(&s);
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// The density of one orbital, w phi^2 (H2, or He), alone in its set: one function, but squared, so not an orbital's kernels.
// A closed surface of the CPU's Euler characteristic, enclosing the volume the CPU's does.
UTEST(gto_iso_gpu_lib, density_of_one_orbital) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    iso_dens_src_t s;
    ASSERT_TRUE(iso_dens_src_load(&s, "h2o.h5"));
    const double w = 2.0, iso = 0.02, h = 0.2;
    md_gto_iso_field_t* field = md_gto_iso_field_create_products(&s.basis, s.xyz, 0, s.C + 3 * s.num_ao, NULL, &w, 1, md_get_heap_allocator());
    ASSERT_TRUE(field != NULL);

    md_gto_iso_cache_t* cache = md_gto_iso_cache_create(field, &(md_gto_iso_cache_desc_t){.cell_size = h, .iso_min = iso}, md_get_heap_allocator());
    ASSERT_TRUE(cache != NULL);
    md_gto_iso_mesh_t cm, m;
    ASSERT_TRUE(md_gto_iso_mesh_extract(&cm, cache, &(md_gto_iso_mesh_desc_t){.iso = iso, .project_iterations = 8, .relax_iterations = 3}, md_get_heap_allocator()));

    md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, (const md_gto_iso_field_t* const*)&field, 1, md_get_heap_allocator());
    ASSERT_TRUE(set != NULL);
    md_gto_iso_gpu_desc_t gd = {.cell_size = h, .project_iterations = 8, .relax_iterations = 3};
    gd.iso[0] = iso;
    md_gto_iso_gpu_mesh_t gm;
    ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &gm));
    ASSERT_TRUE(md_gto_iso_gpu_mesh_read(g.s, &gm, 0, &m, md_get_heap_allocator()));

    printf("  CPU: %u vertices, %u triangles, enclosing %.4f bohr^3; GPU: %u, %u, %u open edges, %.4f\n",
           cm.vertex_count, cm.index_count / 3, iso_mesh_volume(&cm), m.vertex_count, m.index_count / 3, gm.open_edges, iso_mesh_volume(&m));
    EXPECT_GT(m.vertex_count, 500u);
    EXPECT_EQ(gm.open_edges, 0u);
    EXPECT_EQ((int)m.vertex_count - (int)(m.index_count / 6), (int)cm.vertex_count - (int)(cm.index_count / 6));
    EXPECT_NEAR(iso_mesh_volume(&m) / iso_mesh_volume(&cm), 1.0, 5.0e-3);

    md_gto_iso_mesh_free(&m);
    md_gto_iso_mesh_free(&cm);
    md_gto_iso_gpu_mesh_free(g.s, &gm);
    md_gto_iso_gpu_set_destroy(g.s, set);
    md_gto_iso_cache_destroy(cache);
    md_gto_iso_field_destroy(field);
    iso_dens_src_free(&s);
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// A mesh's triangles by their corners' positions, each from its least corner (the winding kept), sorted:
// the same for two meshes that differ only in the order of their vertices and triangles (the outputs'
// order within a (field, sheet) range comes from atomics)
typedef struct iso_tri9_t { float v[9]; } iso_tri9_t;
static int iso_tri9_cmp(const void* pa, const void* pb) {
    const float* x = ((const iso_tri9_t*)pa)->v;
    const float* y = ((const iso_tri9_t*)pb)->v;
    for (int i = 0; i < 9; ++i) if (x[i] != y[i]) return x[i] < y[i] ? -1 : 1;
    return 0;
}
static iso_tri9_t* iso_canon_tris(const float* pos4, const uint32_t* idx, uint32_t ni) {
    const uint32_t nt = ni / 3;
    iso_tri9_t* t = (iso_tri9_t*)malloc(sizeof(iso_tri9_t) * (nt + 1));
    for (uint32_t i = 0; i < nt; ++i) {
        int r = 0;      // the least corner first
        for (int c = 1; c < 3; ++c) {
            const float* pc = pos4 + 4 * idx[3 * i + c];
            const float* pr = pos4 + 4 * idx[3 * i + r];
            if (pc[0] < pr[0] || (pc[0] == pr[0] && (pc[1] < pr[1] || (pc[1] == pr[1] && pc[2] < pr[2])))) r = c;
        }
        for (int c = 0; c < 3; ++c) {
            const float* pc = pos4 + 4 * idx[3 * i + (r + c) % 3];
            for (int k = 0; k < 3; ++k) t[i].v[3 * c + k] = pc[k];
        }
    }
    qsort(t, nt, sizeof(iso_tri9_t), iso_tri9_cmp);
    return t;
}

// The kernels a set uses are made with it (isog_set_kernels), on the thread which makes it: a mesh of it, or its values at
// points, then wait for no compiler, wherever they are asked for. For every kind of set, from none made; and the kernels of
// other kinds are left alone.
UTEST(gto_iso_gpu_lib, kernels_made_with_the_set) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_allocator_i* heap = md_get_heap_allocator();
    iso_lol_src_t l;        // LOL and ELF from their products, and the basis and orbitals they are of
    ASSERT_TRUE(iso_lol_src_load_ex(&l, "h2o.h5", 1e-6, false));
    const iso_dens_src_t* s = &l.s;
    iso_dens_prod_t p;
    iso_dens_products(&p, s, ISO_D_SCF);
    enum { MANY = 24 };     // copies of the density's orbitals: more than 64 functions, for the wide GEMM
    const size_t nao = s->num_ao;
    double* rows = (double*)malloc(sizeof(double) * MANY * s->num_mo * nao);
    double* w    = (double*)malloc(sizeof(double) * MANY * s->num_mo);
    size_t  num  = 0;
    for (int k = 0; k < MANY; ++k) for (size_t m = 0; m < s->num_mo; ++m) if (s->occ[m] > 0.0) {
        memcpy(rows + num * nao, s->C + m * nao, sizeof(double) * nao);
        w[num++] = s->occ[m] / MANY;
    }
    ASSERT_GT(num, (size_t)64);
    // the density as its tiles, and LOL and ELF of them
    double *rr = NULL, *rw = NULL;
    size_t rna = 0;
    const size_t rn = md_qm_density_orbitals(&rr, &rw, &rna, &s->t.sys, MD_STR_LIT("orbital/total/density"), heap);
    ASSERT_TRUE(rn > 0);
    md_gto_dmat_t tiles;
    ASSERT_TRUE(md_gto_dmat_init(&tiles, &(md_gto_dmat_desc_t){ .basis = &s->basis, .atom_xyz = s->xyz, .cutoff = 1.0e-6, .margin = 1.0 }, heap));
    ASSERT_TRUE(md_gto_dmat_build(&tiles, rr, rna, 1, rw, rn, NULL));
    md_gto_gpu_dmat_t up = md_gto_gpu_dmat_upload(g.s, &tiles);
    ASSERT_TRUE(up != NULL);
    md_gto_iso_field_t* of_tiles[3];
    for (int k = 0; k < 3; ++k) {
        of_tiles[k] = md_gto_iso_field_create_dmat(&s->basis, s->xyz, 0, &tiles, true, heap);
        ASSERT_TRUE(of_tiles[k] != NULL);
        md_gto_iso_field_set_gpu_dmat(of_tiles[k], up);
    }
    md_gto_iso_field_set_maxima_at_atoms(of_tiles[0], true);
    of_tiles[1] = md_gto_iso_field_create_lol(of_tiles[1], NULL, NULL, NULL, 1e-6, heap);
    of_tiles[2] = md_gto_iso_field_create_elf(of_tiles[2], NULL, NULL, NULL, 1e-6, MD_QM_ELF_D_MIN, heap);
    ASSERT_TRUE(of_tiles[1] && of_tiles[2]);

    md_gto_iso_field_t* orbital[2] = {
        md_gto_iso_field_create(&s->basis, s->xyz, 0, s->C + 3 * nao, heap),
        md_gto_iso_field_create(&s->basis, s->xyz, 0, s->C + 4 * nao, heap),
    };
    md_gto_iso_field_t* one  = md_gto_iso_field_create_products(&s->basis, s->xyz, 0, s->C + 3 * nao, NULL, w, 1, heap);
    md_gto_iso_field_t* few  = iso_dens_field(s, &p);
    md_gto_iso_field_t* seed = iso_dens_field(s, &p);
    md_gto_iso_field_t* wide = md_gto_iso_field_create_products(&s->basis, s->xyz, 0, rows, NULL, w, num, heap);
    ASSERT_TRUE(orbital[0] && orbital[1] && one && few && seed && wide);
    md_gto_iso_field_set_maxima_at_atoms(seed, true);

    const struct { const char* what; const md_gto_iso_field_t* f[2]; double iso; bool dform, model, points; } cases[] = {
        {"an orbital",                       {orbital[0]},             0.05, false, false, true},
        {"two orbitals",                     {orbital[0], orbital[1]}, 0.05, false, false, true},
        {"a density of one orbital",         {one},                    0.01, false, false, true},
        {"a density",                        {few},                    0.02, false, false, true},
        {"a density, flooded",               {seed},                   0.02, false, false, true},
        {"a density of many functions",      {wide},                   0.02, false, false, true},
        {"a density, D form",                {few},                    0.02, true,  false, true},
        {"a density and an orbital",         {few, orbital[0]},        0.05, false, false, true},
        {"a density of tiles",               {of_tiles[0]},            0.02, false, false, true},
        {"LOL",                              {l.lol},                  0.6,  false, false, false},
        {"ELF",                              {l.elf},                  0.8,  false, false, false},
        {"LOL of tiles",                     {of_tiles[1]},            0.6,  false, false, false},
        {"ELF of tiles",                     {of_tiles[2]},            0.8,  false, false, false},
        {"ELF of tiles, the corner model",   {of_tiles[2]},            0.8,  false, true,  false},
    };
    md_gto_iso_gpu_switches_t sw0;
    md_gto_iso_gpu_switches(&sw0);
    uint64_t every = ~0ull, any = 0;
    for (int ci = 0; ci < (int)(sizeof(cases) / sizeof(cases[0])); ++ci) {
        const uint32_t nf = cases[ci].f[1] ? 2u : 1u;
        md_gto_iso_gpu_initialize(g.dev);
        md_gto_iso_gpu_switches_t sw = sw0;
        sw.dform = cases[ci].dform;
        sw.corner_model = cases[ci].model;
        md_gto_iso_gpu_switches_set(&sw);
        const md_tick_t t0 = md_tick_now();
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s->basis, s->xyz, 0, cases[ci].f, nf, heap);
        ASSERT_TRUE(set != NULL);
        const uint64_t made = isog_ktried;
        printf("  %-32s %2u of %d kernels, the set in %.0f ms\n", cases[ci].what, md_popcnt64(made), (int)ISOG_K_COUNT, 1.0e3 * md_tick_to_seconds(md_tick_now() - t0));
        md_gto_iso_gpu_desc_t gd = {.cell_size = 0.25, .project_iterations = 8, .relax_iterations = 3, .split_tol = 0.05 * 0.25};
        for (uint32_t k = 0; k < nf; ++k) gd.iso[k] = cases[ci].iso;
        md_gto_iso_gpu_mesh_t gm;
        EXPECT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &gm));
        EXPECT_GT(gm.vertex_count, 100u);
        md_gto_iso_gpu_mesh_free(g.s, &gm);
        if (cases[ci].points) {
            const uint32_t which[2] = {0, 1};
            float val[2] = {0};
            EXPECT_TRUE(md_gto_iso_gpu_evaluate(g.s, set, which, nf, s->xyz, 0, 1, val, NULL));
        }
        EXPECT_EQ(isog_ktried, made);
        for (uint64_t m = isog_ktried & ~made; m; m &= m - 1) printf("    made afterwards: %s\n", isog_kdesc[md_popcnt64((m & (0 - m)) - 1)]().label);
        every &= made;
        any |= made;
        md_gto_iso_gpu_set_destroy(g.s, set);
        md_gto_iso_gpu_switches_set(&sw0);
        md_gto_iso_gpu_shutdown();
    }
    EXPECT_LT(md_popcnt64(every), md_popcnt64(any));

    for (int k = 0; k < 2; ++k) md_gto_iso_field_destroy(orbital[k]);
    for (int k = 0; k < 3; ++k) md_gto_iso_field_destroy(of_tiles[k]);
    md_gto_iso_field_destroy(one);
    md_gto_iso_field_destroy(few);
    md_gto_iso_field_destroy(seed);
    md_gto_iso_field_destroy(wide);
    md_gto_gpu_dmat_destroy(g.s, up);
    md_gpu_stream_sync(g.s);
    md_gto_dmat_free(&tiles);
    md_free(heap, rr, sizeof(double) * rn * rna);
    md_free(heap, rw, sizeof(double) * rn);
    free(rows); free(w);
    iso_dens_prod_free(&p);
    iso_lol_src_free(&l);
    iso_gpu_free(&g);
}

// One orbital's mesh with the octree by its shells' sizes (iso_octree_size) and on the last levels its Taylor model
// (iso_octree_model), and with the one by its AOs' intervals (iso_octree_small), the bricks untested: every surface brick
// must be there, so the two have the same triangles to the bit (no projection: the
// vertices are the cells'), and the model must have dropped bricks.
static void iso_gpu_model_check(int* utest_result, iso_gpu_t* g, const char* what, const md_gto_basis_t* basis, const float* xyz, const double* C, const double* iso, int niso, double h) {
    md_allocator_i* heap = md_get_heap_allocator();
    md_gto_iso_field_t* f = md_gto_iso_field_create(basis, xyz, 0, C, heap);
    ASSERT_TRUE(f != NULL);
    const md_gto_iso_field_t* one[1] = {f};
    md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g->s, basis, xyz, 0, one, 1, heap);
    ASSERT_TRUE(set != NULL);
    const int levels = isog_model_levels;
    uint32_t bricks[2] = {0}, vertices = 0;
    for (int i = 0; i < niso; ++i) {
        md_gto_iso_gpu_desc_t gd = {.cell_size = h};
        gd.iso[0] = iso[i];
        md_gto_iso_gpu_mesh_t gm;
        iso_tri9_t* tris[2];
        uint32_t nv[2], ni[2];
        for (int k = 0; k < 2; ++k) {
            isog_model_levels = k == 0 ? 0 : levels;
            ASSERT_TRUE(md_gto_iso_gpu_extract(g->s, set, &gd, &gm));
            bricks[k] += gm.num_bricks;
            nv[k] = gm.vertex_count;
            ni[k] = gm.index_count;
            float*    pos = (float*)malloc(sizeof(float) * 4 * (nv[k] + 1));
            uint32_t* idx = (uint32_t*)malloc(sizeof(uint32_t) * (ni[k] + 1));
            ASSERT_TRUE(nv[k] == 0 || md_gto_iso_gpu_mesh_read_all(g->s, &gm, pos, NULL, idx));
            tris[k] = iso_canon_tris(pos, idx, ni[k]);
            free(pos); free(idx);
            md_gto_iso_gpu_mesh_free(g->s, &gm);
        }
        vertices += nv[0];
        EXPECT_EQ(nv[0], nv[1]);
        EXPECT_EQ(ni[0], ni[1]);
        uint32_t diff = 0;
        for (uint32_t t = 0; t < MD_MIN(ni[0], ni[1]) / 3; ++t) diff += iso_tri9_cmp(&tris[0][t], &tris[1][t]) != 0;
        EXPECT_EQ(diff, 0u);
        for (int k = 0; k < 2; ++k) free(tris[k]);
    }
    isog_model_levels = levels;
    printf("  %-24s %d isovalues: %7u vertices, %7u bricks untested, %7u by the model\n", what, niso, vertices, bricks[0], bricks[1]);
    EXPECT_GT(vertices, 0u);
    EXPECT_LT(bricks[1], bricks[0]);
    md_gto_iso_gpu_set_destroy(g->s, set);
    md_gto_iso_field_destroy(f);
}

UTEST(gto_iso_gpu_lib, octree_model_loses_no_cell) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    static const double iso[] = {0.002, 0.01, 0.05, 0.12, 0.3};
    static const char* files[] = {"amide.h5", "mol.h5", "tq.scf.results.h5"};
    for (int fi = 0; fi < (int)(sizeof(files) / sizeof(files[0])); ++fi) {
        iso_dens_src_t s;
        ASSERT_TRUE(iso_dens_src_load_ex(&s, files[fi], false));
        const size_t lumo = vlx_test_lumo_idx(&s.t, MD_STR_LIT("orbital/alpha/occupation"));
        const size_t of[] = {0, lumo / 2, lumo - 2, lumo - 1, lumo, lumo + 1, lumo + 20};      // a core orbital to a high virtual one
        for (int k = 0; k < (int)(sizeof(of) / sizeof(of[0])); ++k) {
            char what[64];
            snprintf(what, sizeof(what), "%s orbital %d", files[fi], (int)of[k]);
            if (of[k] < s.num_mo) iso_gpu_model_check(utest_result, &g, what, &s.basis, s.xyz, s.C + of[k] * s.num_ao, iso, (int)(sizeof(iso) / sizeof(iso[0])), 0.2);
        }
        iso_dens_src_free(&s);
    }

    // shells of l 0 to 4, wide and steep primitives, contracted, on a few atoms: each l alone, then together
    enum { NAT = 5, NL = 5, NEXP = 3 };
    static const float exps[NEXP][2] = {{0.18f, 0.9f}, {1.4f, 6.0f}, {25.0f, 140.0f}};
    const float xyz[3 * NAT] = {0, 0, 0,  2.6f, 0.3f, -0.4f,  -1.1f, 2.2f, 0.7f,  0.4f, -1.9f, 2.0f,  5.1f, 1.0f, 1.3f};
    md_gto_shell_t sh[NAT * NL * NEXP];
    float  alpha[NAT * NL * NEXP * 2], coeff[NAT * NL * NEXP * 2];
    double C[NL + 1][NAT * NEXP * 35];
    uint32_t ns = 0, np = 0, seed = 12345;
    size_t   nao = 0;
    for (int a = 0; a < NAT; ++a) for (int l = 0; l < NL; ++l) for (int e = 0; e < NEXP; ++e) {
        sh[ns++] = (md_gto_shell_t){.atom_idx = (uint32_t)a, .primitive_offset = np, .num_primitives = 2, .l = (uint32_t)l};
        for (int q = 0; q < 2; ++q, ++np) { alpha[np] = exps[e][q] * (1.0f + 0.1f * a); coeff[np] = q ? 0.6f : 0.5f; }
        for (uint32_t n = 0; n < md_gto_num_cart_ao((uint32_t)l); ++n, ++nao) {
            seed = seed * 1664525u + 1013904223u;       // a linear congruential generator
            const double c = (seed >> 8) / 8388608.0 - 1.0;
            for (int k = 0; k <= NL; ++k) C[k][nao] = k == l || k == NL ? c : 0.0;
        }
    }
    ASSERT_EQ(nao, (size_t)(NAT * NEXP * 35));
    const md_gto_basis_t basis = {ns, np, sh, alpha, coeff};
    for (int k = 0; k <= NL; ++k) {
        char what[64];
        snprintf(what, sizeof(what), k < NL ? "shells of l %d" : "shells of every l", k);
        iso_gpu_model_check(utest_result, &g, what, &basis, xyz, C[k], iso, (int)(sizeof(iso) / sizeof(iso[0])), 0.2);
    }
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// The vertices of a that have none of b within eps (both sorted by x here)
static int iso_cmp_f4(const void* a, const void* b) { const float x = *(const float*)a, y = *(const float*)b; return (x > y) - (x < y); }
static uint32_t iso_verts_without(float* a, uint32_t na, float* b, uint32_t nb, float eps) {
    qsort(a, na, 4 * sizeof(float), iso_cmp_f4);
    qsort(b, nb, 4 * sizeof(float), iso_cmp_f4);
    uint32_t j0 = 0, lone = 0;
    for (uint32_t i = 0; i < na; ++i) {
        while (j0 < nb && b[4 * j0] < a[4 * i] - eps) ++j0;
        bool found = false;
        for (uint32_t j = j0; j < nb && b[4 * j] <= a[4 * i] + eps && !found; ++j)
            found = fabsf(a[4 * i + 1] - b[4 * j + 1]) <= eps && fabsf(a[4 * i + 2] - b[4 * j + 2]) <= eps;
        lone += !found;
    }
    return lone;
}

// Densities: the octree's test by families of nodes (iso_octree_dform) drops no brick with a surface cell. The meshes, their
// vertices not projected (each in its cell), with every brick kept and with those the test leaves: as many vertices and
// triangles, in the same places (to the evaluation's rounding, which depends on the points evaluated together). LOL's and
// ELF's, which give their bricks the slots of their parts by it: composite_matches_cpu.
static void iso_gpu_dform_octree_check(int* utest_result, iso_gpu_t* g, const char* what, const iso_dens_src_t* s, const md_gto_iso_field_t* f, const double* iso, int niso) {
    const double h = 0.2;
    ASSERT_TRUE(f != NULL);
    md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g->s, &s->basis, s->xyz, 0, &f, 1, md_get_heap_allocator());
    ASSERT_TRUE(set != NULL && set->num_dmat > 0);
    const int levels = isog_dform_levels;
    uint32_t bricks[2] = {0}, vertices = 0;
    for (int i = 0; i < niso; ++i) {
        md_gto_iso_gpu_desc_t gd = {.cell_size = h};
        gd.iso[0] = iso[i];
        float*   pos[2];
        uint32_t nv[2], ni[2];
        for (int k = 0; k < 2; ++k) {
            isog_dform_levels = k == 0 ? 0 : levels;
            md_gto_iso_gpu_mesh_t gm;
            ASSERT_TRUE(md_gto_iso_gpu_extract(g->s, set, &gd, &gm));
            bricks[k] += gm.num_bricks;
            nv[k] = gm.vertex_count;
            ni[k] = gm.index_count;
            pos[k] = (float*)malloc(sizeof(float) * 4 * (nv[k] + 1));
            ASSERT_TRUE(nv[k] == 0 || md_gto_iso_gpu_mesh_read_all(g->s, &gm, pos[k], NULL, NULL));
            md_gto_iso_gpu_mesh_free(g->s, &gm);
        }
        vertices += nv[0];
        EXPECT_EQ(nv[0], nv[1]);
        EXPECT_EQ(ni[0], ni[1]);
        EXPECT_EQ(0u, iso_verts_without(pos[0], nv[0], pos[1], nv[1], (float)(1e-3 * h)));
        for (int k = 0; k < 2; ++k) free(pos[k]);
    }
    isog_dform_levels = levels;
    printf("  %-32s %d isovalues: %7u vertices, %7u bricks untested, %7u by the octree\n", what, niso, vertices, bricks[0], bricks[1]);
    EXPECT_GT(vertices, 0u);
    EXPECT_LT(bricks[1], bricks[0]);
    md_gto_iso_gpu_set_destroy(g->s, set);
}

UTEST(gto_iso_gpu_lib, octree_of_densities_loses_no_cell) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    static const double iso[] = {0.002, 0.05, 0.4};
    static const char* files[] = {"amide.h5", "mol.h5", "tq.scf.results.h5"};
    for (int fi = 0; fi < (int)(sizeof(files) / sizeof(files[0])); ++fi) {
        iso_dens_src_t s;
        ASSERT_TRUE(iso_dens_src_load_ex(&s, files[fi], fi < 2));
        for (int kind = ISO_D_SCF; kind <= ISO_D_DIFF; kind += ISO_D_DIFF - ISO_D_SCF) {     // positive; of both signs
            iso_dens_prod_t p;
            iso_dens_products(&p, &s, kind);
            if (p.count > 0) {
                char what[64];
                snprintf(what, sizeof(what), "%s %s", files[fi], iso_d_name[kind]);
                md_gto_iso_field_t* f = iso_dens_field(&s, &p);      // without its maxima at the atoms: every brick kept is evaluated
                iso_gpu_dform_octree_check(utest_result, &g, what, &s, f, iso, kind == ISO_D_SCF ? 3 : 2);
                md_gto_iso_field_destroy(f);
            }
            iso_dens_prod_free(&p);
        }
        iso_dens_src_free(&s);
    }

    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// A density's lattice points between those evaluated, interpolated where they are far from the isovalue
// (iso_corners_between): the flood reaches the same bricks as with every point evaluated, and each of their points is on
// the same side of the isovalue, so that the surface has the same cells. (But for points evaluated both times, among
// others: their rounding differs, and one within it of the isovalue may change sides.) The set: nf fields of f, an
// isovalue each.
static void iso_gpu_between_check(int* utest_result, iso_gpu_t* g, const char* what, const iso_dens_src_t* s, const md_gto_iso_field_t* f, const double* iso, uint32_t nf) {
    const md_gto_iso_field_t* fl[2] = {f, f};
    md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g->s, &s->basis, s->xyz, 0, fl, nf, md_get_heap_allocator());
    ASSERT_TRUE(set != NULL && isog_set_dform(set) && isog_set_floods(set));
    md_gto_iso_gpu_desc_t gd = {.cell_size = 0.2};
    for (uint32_t k = 0; k < nf; ++k) gd.iso[k] = iso[k];
    isog_debug_t dbg[2] = {0};
    uint32_t nv[2], ni[2];
    const int between = isog_between;
    for (int k = 0; k < 2; ++k) {
        md_gto_iso_gpu_mesh_t gm;
        isog_between = k;
        isog_debug = &dbg[k];
        const bool ok = md_gto_iso_gpu_extract(g->s, set, &gd, &gm);
        isog_debug = NULL;
        isog_between = between;
        ASSERT_TRUE(ok);
        nv[k] = gm.vertex_count;
        ni[k] = gm.index_count;
        md_gto_iso_gpu_mesh_free(g->s, &gm);
    }
    ASSERT_EQ(dbg[0].num_bricks, dbg[1].num_bricks);
    ASSERT_EQ(dbg[0].num_slots, dbg[1].num_slots);
    uint32_t bricks = 0, other_bricks = 0, points = 0, interpolated = 0, wrong = 0, rounded = 0;
    double error = 0.0, nearest = 0.0;      // of ln rho; its share of the way to the isovalue: a side is wrong from 1
    for (uint32_t b = 0; b < dbg[0].num_bricks; ++b) {
        const uint32_t w = dbg[0].bricks[4 * b + 3];
        if (memcmp(&dbg[0].bricks[4 * b], &dbg[1].bricks[4 * b], 4 * sizeof(uint32_t))) { ++other_bricks; continue; }
        if (!w) continue;
        ++bricks;
        uint32_t slot = dbg[0].slots[b];
        for (uint32_t k = 0; k < nf; ++k) {
            if (!((w >> (2 * k)) & 3u)) continue;
            for (uint32_t p = 0; p < 125; ++p) {
                const double e = dbg[0].corners[125 * slot + p], v = dbg[1].corners[125 * slot + p];
                ++points;
                const bool other = (e > iso[k]) != (v > iso[k]);
                if (fabs(v - e) <= 1.0e-5 * iso[k]) { rounded += other; continue; }     // evaluated both times, or as good
                wrong += other;
                if (!(e > 0.0) || !(v > 0.0)) continue;
                const double d = fabs(log(v / e));
                ++interpolated;
                error = MD_MAX(error, d);
                nearest = MD_MAX(nearest, d / fabs(log(v / iso[k])));
            }
            ++slot;
        }
    }
    printf("  %-18s iso %6.4f%s: %6u bricks, %4.1f %% of their points interpolated, ln rho off by %.3f at most, %.2f of the way to the isovalue; %u wrong, %u by rounding\n",
           what, iso[0], nf > 1 ? ".." : "  ", bricks, 100.0 * interpolated / MD_MAX(points, 1u), error, nearest, wrong, rounded);
    EXPECT_GT(bricks, 0u);
    if (iso[0] < 0.5) EXPECT_GT(interpolated, 0u);      // about the cores alone it has little to do
    EXPECT_EQ(0u, other_bricks);
    EXPECT_EQ(0u, wrong);
    if (!rounded) {
        EXPECT_EQ(nv[0], nv[1]);
        EXPECT_EQ(ni[0], ni[1]);
    }
    for (int k = 0; k < 2; ++k) { free(dbg[k].bricks); free(dbg[k].slots); free(dbg[k].corners); }
    md_gto_iso_gpu_set_destroy(g->s, set);
}

UTEST(gto_iso_gpu_lib, densities_between_points_keep_every_side) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    static const double iso[] = {0.0005, 0.002, 0.01, 0.05, 0.1, 0.2, 0.4, 1.0, 3.0}, two[] = {0.002, 0.05};
    static const char* files[] = {"amide.h5", "mol.h5", "tq.scf.results.h5"};
    const int dform = isog_dform;
    isog_dform = 1;
    for (int fi = 0; fi < (int)(sizeof(files) / sizeof(files[0])); ++fi) {
        iso_dens_src_t s;
        ASSERT_TRUE(iso_dens_src_load_ex(&s, files[fi], fi < 2));
        iso_dens_prod_t p;
        iso_dens_products(&p, &s, ISO_D_SCF);
        md_gto_iso_field_t* f = iso_dens_field(&s, &p);
        ASSERT_TRUE(f != NULL);
        md_gto_iso_field_set_maxima_at_atoms(f, true);
        for (int i = 0; i < (int)(sizeof(iso) / sizeof(iso[0])); ++i) iso_gpu_between_check(utest_result, &g, files[fi], &s, f, &iso[i], 1);
        iso_gpu_between_check(utest_result, &g, files[fi], &s, f, two, 2);
        md_gto_iso_field_destroy(f);
        iso_dens_prod_free(&p);
        iso_dens_src_free(&s);
    }
    isog_dform = dform;
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// LOL and ELF by a flood (isog_flood_comp): every brick in which the lattice, evaluated in full, has a surface cell is
// evaluated, and each of its points is on the same side of the isovalue, its value the same but for the rounding, which
// depends on the points evaluated together: the same cells.
static void iso_gpu_comp_flood_check(int* utest_result, iso_gpu_t* g, const char* what, const md_gto_iso_field_t* f, const double* iso, int niso) {
    const double h = 0.2;
    ASSERT_TRUE(f != NULL);
    md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g->s, NULL, NULL, 0, &f, 1, md_get_heap_allocator());
    ASSERT_TRUE(set != NULL && set->comp_kind);
    const int flood = isog_flood_comp;
    for (int i = 0; i < niso; ++i) {
        md_gto_iso_gpu_desc_t gd = {.cell_size = h};
        gd.iso[0] = iso[i];
        isog_debug_t dbg[2] = {0};
        uint32_t nv[2], ni[2];
        for (int k = 0; k < 2; ++k) {
            isog_flood_comp = k;
            isog_debug = &dbg[k];
            md_gto_iso_gpu_mesh_t gm;
            const bool ok = isog_set_floods(set) == (k == 1) && md_gto_iso_gpu_extract(g->s, set, &gd, &gm);
            isog_debug = NULL;
            isog_flood_comp = flood;
            ASSERT_TRUE(ok);
            nv[k] = gm.vertex_count;
            ni[k] = gm.index_count;
            md_gto_iso_gpu_mesh_free(g->s, &gm);
        }
        ASSERT_EQ(dbg[0].num_bricks, dbg[1].num_bricks);
        uint32_t kept = 0, evaluated = 0, surface = 0, missed = 0, wrong = 0;
        double off = 0.0;
        for (uint32_t b = 0; b < dbg[0].num_bricks; ++b) {
            ASSERT_EQ(0, memcmp(&dbg[0].bricks[4 * b], &dbg[1].bricks[4 * b], 3 * sizeof(uint32_t)));
            if (!dbg[0].bricks[4 * b + 3]) continue;
            const float* v = dbg[0].corners + 125 * (size_t)dbg[0].slots[b];
            const float* u = dbg[1].corners + 125 * (size_t)dbg[1].slots[b];
            const bool have = dbg[1].bricks[4 * b + 3] != 0;
            uint32_t above = 0;
            for (int p = 0; p < 125; ++p) {
                above += v[p] > iso[i];
                if (!have) continue;
                wrong += (v[p] > iso[i]) != (u[p] > iso[i]);
                off = MD_MAX(off, fabs((double)u[p] - v[p]));
            }
            const bool cells = above != 0 && above != 125;
            ++kept;
            evaluated += have;
            surface += cells;
            missed += cells && !have;
        }
        printf("  %-26s iso %4.2f: %6u bricks, %5u with a surface, %5u evaluated, %u missed, values off by %.1e at most, %u sides wrong; %u vertices\n",
               what, iso[i], kept, surface, evaluated, missed, off, wrong, nv[0]);
        EXPECT_GT(surface, 0u);
        EXPECT_LT(evaluated, kept);
        EXPECT_EQ(0u, missed);
        EXPECT_EQ(nv[0], nv[1]);
        EXPECT_EQ(ni[0], ni[1]);
        EXPECT_EQ(0u, wrong);
        EXPECT_LT(off, 5.0e-5);
        for (int k = 0; k < 2; ++k) { free(dbg[k].bricks); free(dbg[k].slots); free(dbg[k].corners); }
    }
    md_gto_iso_gpu_set_destroy(g->s, set);
}

UTEST(gto_iso_gpu_lib, composites_flooded_lose_no_brick) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    static const double lol[] = {0.2, 0.3, 0.4, 0.5, 0.6, 0.7}, elf[] = {0.3, 0.5, 0.7, 0.8, 0.85, 0.9, 0.95};
    static const char* files[] = {"amide.h5", "mol.h5", "tq.scf.results.h5"};
    md_allocator_i* heap = md_get_heap_allocator();
    for (int fi = 0; fi < (int)(sizeof(files) / sizeof(files[0])); ++fi) {
        iso_dens_src_t s;
        ASSERT_TRUE(iso_dens_src_load_ex(&s, files[fi], false));
        double *rr = NULL, *rw = NULL;
        size_t rna = 0;
        const size_t rn = md_qm_density_orbitals(&rr, &rw, &rna, &s.t.sys, MD_STR_LIT("orbital/total/density"), heap);
        ASSERT_TRUE(rn > 0);
        md_gto_dmat_t tiles;
        ASSERT_TRUE(md_gto_dmat_init(&tiles, &(md_gto_dmat_desc_t){ .basis = &s.basis, .atom_xyz = s.xyz, .cutoff = 1.0e-6, .margin = 1.0 }, heap));
        ASSERT_TRUE(md_gto_dmat_build(&tiles, rr, rna, 1, rw, rn, NULL));
        md_gto_gpu_dmat_t up = md_gto_gpu_dmat_upload(g.s, &tiles);
        md_gpu_stream_sync(g.s);
        for (int e = 0; e < 2; ++e) {       // each takes its own density
            md_gto_iso_field_t* rho = md_gto_iso_field_create_dmat(&s.basis, s.xyz, 0, &tiles, true, heap);
            ASSERT_TRUE(rho != NULL);
            md_gto_iso_field_set_gpu_dmat(rho, up);
            md_gto_iso_field_t* f = e ? md_gto_iso_field_create_elf(rho, NULL, NULL, NULL, 1e-6, MD_QM_ELF_D_MIN, heap)
                                      : md_gto_iso_field_create_lol(rho, NULL, NULL, NULL, 1e-6, heap);
            char what[64];
            snprintf(what, sizeof(what), "%s %s", files[fi], e ? "ELF" : "LOL");
            iso_gpu_comp_flood_check(utest_result, &g, what, f, e ? elf : lol, e ? (int)(sizeof(elf) / sizeof(elf[0])) : (int)(sizeof(lol) / sizeof(lol[0])));
            md_gto_iso_field_destroy(f);
        }
        md_gto_gpu_dmat_destroy(g.s, up);
        md_gto_dmat_free(&tiles);
        md_free(heap, rr, sizeof(double) * rn * rna);
        md_free(heap, rw, sizeof(double) * rn);
        iso_dens_src_free(&s);
    }
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// What the shells left out of a box can add to an orbital there, by their blocks' distance (isog_set_boxes): never less than
// what they do add, at points near and far, and no more for many copies of a molecule than for one, so that the octree of
// many keeps as many bricks for each (with a bound that grows with the AOs it kept nearly all there are).
UTEST(gto_iso_gpu_lib, shells_left_out_are_bounded) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    md_allocator_i* heap = md_get_heap_allocator();
    iso_dens_src_t s;
    ASSERT_TRUE(iso_dens_src_load_ex(&s, "amide.h5", false));
    const size_t lumo = vlx_test_lumo_idx(&s.t, MD_STR_LIT("orbital/alpha/occupation"));
    const size_t na = md_gto_basis_num_atoms(&s.basis);
    enum { SIDE = 3, N = SIDE * SIDE * SIDE };
    md_gto_shell_t* sh = (md_gto_shell_t*)malloc(sizeof(md_gto_shell_t) * N * s.basis.num_shells);
    float*  xyz = (float*) malloc(sizeof(float) * 3 * N * na);
    double* C   = (double*)malloc(sizeof(double) * N * s.num_ao);
    for (int c = 0; c < N; ++c) {
        const float at[3] = {40.0f * (c % SIDE), 40.0f * (c / SIDE % SIDE), 40.0f * (c / SIDE / SIDE)};
        for (size_t i = 0; i < 3 * na; ++i) xyz[3 * c * na + i] = s.xyz[i] + at[i % 3];
        for (uint32_t i = 0; i < s.basis.num_shells; ++i) {
            sh[c * s.basis.num_shells + i] = s.basis.shells[i];
            sh[c * s.basis.num_shells + i].atom_idx += (uint32_t)(c * na);
        }
        for (size_t i = 0; i < s.num_ao; ++i) C[c * s.num_ao + i] = s.C[(lumo - 1) * s.num_ao + i];
    }
    md_gto_basis_t many = s.basis;
    many.num_shells = N * s.basis.num_shells;
    many.shells = sh;

    uint32_t bricks[2], vertices[2];
    for (int k = 0; k < 2; ++k) {
        const md_gto_basis_t* basis = k ? &many : &s.basis;
        md_gto_iso_field_t* f = md_gto_iso_field_create(basis, xyz, 0, C, heap);
        md_gto_iso_gpu_set_t* set = f ? md_gto_iso_gpu_set_create(g.s, basis, xyz, 0, (const md_gto_iso_field_t* const*)&f, 1, heap) : NULL;
        ASSERT_TRUE(set != NULL);
        md_gto_iso_gpu_mesh_t gm;
        ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &(md_gto_iso_gpu_desc_t){.cell_size = 0.2, .iso = {0.005}}, &gm));
        bricks[k] = gm.num_bricks;
        vertices[k] = gm.vertex_count;
        md_gto_iso_gpu_mesh_free(g.s, &gm);
        md_gto_iso_gpu_set_destroy(g.s, set);
        md_gto_iso_field_destroy(f);
    }
    printf("  one molecule: %u bricks, %u vertices; %d of them, %zu AOs: %u bricks, %u vertices\n", bricks[0], vertices[0], (int)N, N * s.num_ao, bricks[1], vertices[1]);
    EXPECT_GT(2.0e-6 * (double)(N * s.num_ao), 0.005);      // a bound by the AOs' number would keep everything
    EXPECT_NEAR((double)vertices[1] / vertices[0], (double)N, 0.02 * N);
    EXPECT_LT(bricks[1], 1.25 * N * bricks[0]);

    // the bound against the shells: each copy's coefficients at a scale of its own, from 1 down to 1e-13
    for (int c = 0; c < N; ++c) for (size_t i = 0; i < s.num_ao; ++i) C[c * s.num_ao + i] *= pow(10.0, -0.5 * c);
    md_gto_iso_field_t* f = md_gto_iso_field_create(&many, xyz, 0, C, heap);
    md_gto_iso_gpu_set_t* set = f ? md_gto_iso_gpu_set_create(g.s, &many, xyz, 0, (const md_gto_iso_field_t* const*)&f, 1, heap) : NULL;
    ASSERT_TRUE(set != NULL);
    const uint32_t ns = set->num_shells, nb = MD_DIV_UP(ns, ISOG_SHELL_BLOCK);
    md_gpu_float4* box = (md_gpu_float4*)malloc(sizeof(md_gpu_float4) * 2 * nb);
    double* at_radius = (double*)malloc(sizeof(double) * ns);
    float*  r2 = (float*)malloc(sizeof(float) * ns);
    ASSERT_TRUE(isog_shell_radii(r2, sizeof(float), at_radius, set, set->sh_cmax, 1.0e-6));
    isog_set_boxes(box, set, at_radius);
    uint32_t seed = 4711, below = 0;
    double tightest = DBL_MAX;
    for (int i = 0; i < 4000; ++i) {
        double p[3];
        for (int k = 0; k < 3; ++k) {
            seed = seed * 1664525u + 1013904223u;
            p[k] = -20.0 + 125.0 * (seed >> 8) / 16777216.0;
        }
        for (uint32_t b = 0; b < nb; ++b) {
            double sum = 0.0, g2 = 0.0;
            const double lo[3] = {box[2 * b].x, box[2 * b].y, box[2 * b].z}, hi[3] = {box[2 * b + 1].x, box[2 * b + 1].y, box[2 * b + 1].z};
            for (int k = 0; k < 3; ++k) { const double gap = MD_MAX(MD_MAX(p[k] - hi[k], lo[k] - p[k]), 0.0); g2 += gap * gap; }
            for (uint32_t j = b * ISOG_SHELL_BLOCK; j < MD_MIN(ns, (b + 1) * ISOG_SHELL_BLOCK); ++j) {
                const isog_shell_t* a = &set->prof_shells[j];
                const isog_radial_t* rad = &set->radial[set->sh_radial[j]];
                const double d2 = (p[0] - a->c.x) * (p[0] - a->c.x) + (p[1] - a->c.y) * (p[1] - a->c.y) + (p[2] - a->c.z) * (p[2] - a->c.z);
                if (r2[j] < 0.0f || d2 <= r2[j]) continue;
                double v = 0.0;
                for (uint32_t q = 0; q < rad->nprim; ++q) v += fabs(set->host_prims[rad->prim + q].y) * exp(-set->host_prims[rad->prim + q].x * d2);
                sum += a->info.y * set->sh_cmax[j] * rad->nmax * pow(d2, 0.5 * rad->l) * v;
            }
            const double bound = box[2 * b].w * exp(-box[2 * b + 1].w * sqrt(g2));
            below += bound < sum;
            if (sum > 0.0) tightest = MD_MIN(tightest, bound / sum);
        }
    }
    printf("  a block's bound at least %.2f times what its shells left out add\n", tightest);
    EXPECT_EQ(below, 0u);

    // and the shells the set does not have at all, which never reach the cutoff: what they add is in its left_out
    EXPECT_LT(ns, many.num_shells);
    EXPECT_GT(ns, 0u);
    md_temp_scope_t temp = md_temp_begin();
    iso_ao_pick_t pick = { .weight = isog_shell_weights(temp, &many, (const md_gto_iso_field_t* const*)&f, 1), .eps = 1.0e-6 };
    iso_density_t B = {0};
    md_array_push_array(B.ao_radial, f->f.of->ao_radial, md_array_size(f->f.of->ao_radial), md_get_heap_allocator());
    iso_density_ao_shells(&B, &many, xyz, f->f.of->radial, &pick);
    EXPECT_EQ((uint32_t)B.num_ao_shells, ns);
    uint8_t* has = (uint8_t*)calloc(N * s.num_ao, 1);
    for (int j = 0; j < B.num_ao_shells; ++j) has[B.ao_shells[j].src] = 1;
    double most = 0.0, reach = 0.0;
    for (int i = 0; i < 4000; ++i) {
        double p[3], sum = 0.0;
        const size_t atom = (size_t)i % (N * na);           // about the atoms: farther off there is less
        for (int k = 0; k < 3; ++k) {
            seed = seed * 1664525u + 1013904223u;
            p[k] = xyz[3 * atom + k] + 6.0 * ((seed >> 8) / 16777216.0 - 0.5);
        }
        size_t ao = 0;
        for (uint32_t j = 0; j < many.num_shells; ++j) {
            const md_gto_shell_t* a = &many.shells[j];
            const uint32_t nc = md_gto_num_cart_ao(a->l);
            const float* c = xyz + 3 * (size_t)a->atom_idx;
            const double d2 = (p[0] - c[0]) * (p[0] - c[0]) + (p[1] - c[1]) * (p[1] - c[1]) + (p[2] - c[2]) * (p[2] - c[2]);
            double v = 0.0;
            for (uint32_t q = 0; q < a->num_primitives; ++q) v += fabs(many.coeff[a->primitive_offset + q]) * exp(-many.alpha[a->primitive_offset + q] * d2);
            for (uint32_t n = 0; n < nc && !has[ao]; ++n) {
                int x, y, z;
                md_gto_cart_ijk(&x, &y, &z, a->l, n);
                const double one = fabs(C[ao + n]) * fabs(md_gto_cart_norm_factor(x, y, z)) * pow(d2, 0.5 * a->l) * v;
                sum += one;
                reach = MD_MAX(reach, one);
            }
            ao += nc;
        }
        most = MD_MAX(most, sum);
    }
    printf("  %u of %u shells; the others add up to %.2e at most, bound %.2e\n", ns, many.num_shells, most, set->left_out);
    EXPECT_GT(most, 0.0);
    EXPECT_LE(most, set->left_out);
    EXPECT_LT(reach, 1.0e-6);
    free(has);
    isog_basis_free(&B);
    md_array_free(pick.left_out, md_get_heap_allocator());
    md_temp_end(temp);

    // a finer cutoff: the set takes the shells it needs for it, and is then as one made for it
    enum { NP = 512 };
    float pts[3 * NP], val[2][NP];
    for (int i = 0; i < 3 * NP; ++i) {
        seed = seed * 1664525u + 1013904223u;
        pts[i] = xyz[3 * (7 * i / 3 % (int)(N * na)) + i % 3] + 4.0f * ((seed >> 8) / 16777216.0f - 0.5f);
    }
    const uint32_t which = 0;
    ASSERT_TRUE(md_gto_iso_gpu_set_cutoff(g.s, set, 11));
    EXPECT_GT(set->num_shells, ns);
    ASSERT_TRUE(md_gto_iso_gpu_evaluate(g.s, set, &which, 1, pts, 0, NP, val[0], NULL));
    md_gto_iso_gpu_switches_t sw0, sw;
    md_gto_iso_gpu_switches(&sw0);
    sw = sw0;
    sw.eval_eps_exp = 11;
    md_gto_iso_gpu_switches_set(&sw);
    md_gto_iso_gpu_set_t* fine = md_gto_iso_gpu_set_create(g.s, &many, xyz, 0, (const md_gto_iso_field_t* const*)&f, 1, heap);
    ASSERT_TRUE(fine != NULL);
    EXPECT_EQ(fine->num_shells, set->num_shells);
    ASSERT_TRUE(md_gto_iso_gpu_evaluate(g.s, fine, &which, 1, pts, 0, NP, val[1], NULL));
    md_gto_iso_gpu_switches_set(&sw0);
    int differ = 0;
    for (int i = 0; i < NP; ++i) differ += val[0][i] != val[1][i];
    EXPECT_EQ(differ, 0);
    md_gto_iso_gpu_set_destroy(g.s, fine);

    // an orbital of which nothing reaches the cutoff: a set without shells, and no surface
    for (size_t i = 0; i < N * s.num_ao; ++i) C[i] *= 1.0e-9;
    md_gto_iso_field_t* faint = md_gto_iso_field_create(&many, xyz, 0, C, heap);
    md_gto_iso_gpu_set_t* none = faint ? md_gto_iso_gpu_set_create(g.s, &many, xyz, 0, (const md_gto_iso_field_t* const*)&faint, 1, heap) : NULL;
    ASSERT_TRUE(none != NULL);
    EXPECT_EQ(none->num_shells, 0u);
    md_gto_iso_gpu_mesh_t nm;
    ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, none, &(md_gto_iso_gpu_desc_t){.cell_size = 0.2, .iso = {0.05}}, &nm));
    EXPECT_EQ(nm.vertex_count, 0u);
    md_gto_iso_gpu_mesh_free(g.s, &nm);
    md_gto_iso_gpu_set_destroy(g.s, none);
    md_gto_iso_field_destroy(faint);
    free(box); free(at_radius); free(r2);
    md_gto_iso_gpu_set_destroy(g.s, set);
    md_gto_iso_field_destroy(f);
    free(sh); free(xyz); free(C);
    iso_dens_src_free(&s);
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// One orbital's extraction in one submission, with room by the counts of earlier ones (isog_guess_get), gives the
// triangles the one which waits for its counts gives, to the bit: with the room it needs, with too little (made again
// then), and where the last orbital of the same shape left too little for the next.
UTEST(gto_iso_gpu_lib, guessed_counts_like_waited) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    iso_dens_src_t s;
    ASSERT_TRUE(iso_dens_src_load_ex(&s, "amide.h5", false));
    md_allocator_i* heap = md_get_heap_allocator();
    const size_t lumo = vlx_test_lumo_idx(&s.t, MD_STR_LIT("orbital/alpha/occupation"));
    const size_t of[] = {0, lumo - 1, lumo + 3, lumo};     // a core orbital first: the next needs far more room than it
    static const int guesses[] = {0, 1, 1, 2, 2};
    enum { NG = (int)(sizeof(guesses) / sizeof(guesses[0])) };
    const int saved = isog_guess, chunks = isog_chunks;
    isog_chunks = 1;        // an octree that takes long, as on a GPU others use too, else makes chunks, which leave no guess
    memset(isog_guesses, 0, sizeof(isog_guesses));
    uint32_t again = 0;
    for (int v = 0; v < 3; ++v) {               // edges split or not; the mesh on the host too
        for (int k = 0; k < (int)(sizeof(of) / sizeof(of[0])); ++k) {
            md_gto_iso_field_t* f = md_gto_iso_field_create(&s.basis, s.xyz, 0, s.C + of[k] * s.num_ao, heap);
            ASSERT_TRUE(f != NULL);
            const md_gto_iso_field_t* one[1] = {f};
            md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, one, 1, heap);
            ASSERT_TRUE(set != NULL);
            md_gto_iso_gpu_desc_t gd = {.cell_size = 0.2, .project_iterations = 8, .relax_iterations = 3, .split_tol = v ? 0.01 : 0.0, .read_back = v == 2};
            gd.iso[0] = 0.05;
            iso_tri9_t* want = NULL;
            md_gto_iso_gpu_mesh_t ref = {0};
            // guessed first, by what the orbital before left; then the reference, and guessed by its own
            for (int i = -1; i < NG; ++i) {
                isog_guess = i < 0 ? 1 : guesses[i];
                if (i == 0) memset(isog_guesses, 0, sizeof(isog_guesses));
                md_gto_iso_gpu_job_t* job = md_gto_iso_gpu_job_begin(g.s, set, &gd);
                ASSERT_TRUE(job != NULL);
                const bool guessed = job->guessed;
                EXPECT_EQ(guessed, isog_guess != 0 && (i >= 0 || k || v == 2));     // another split_tol is another shape
                ASSERT_EQ((int)md_gto_iso_gpu_job_poll(job, -1.0), (int)MD_GTO_ISO_GPU_JOB_DONE);
                const bool more = guessed && !job->guessed;
                again += more;
                EXPECT_TRUE(isog_guess != 2 || more);
                md_gto_iso_gpu_mesh_t m;
                ASSERT_TRUE(md_gto_iso_gpu_job_end(job, &m));
                float*    pos = (float*)malloc(sizeof(float) * 4 * (m.vertex_count + 1));
                uint32_t* idx = (uint32_t*)malloc(sizeof(uint32_t) * (m.index_count + 1));
                ASSERT_TRUE(md_gto_iso_gpu_mesh_read_all(g.s, &m, pos, NULL, idx));
                if (v == 2) {
                    ASSERT_TRUE(m.host_position != NULL && m.host_index != NULL);
                    EXPECT_EQ(memcmp(m.host_position, pos, sizeof(float) * 4 * m.vertex_count), 0);
                    EXPECT_EQ(memcmp(m.host_index, idx, sizeof(uint32_t) * m.index_count), 0);
                }
                iso_tri9_t* tris = iso_canon_tris(pos, idx, m.index_count);
                free(pos); free(idx);
                EXPECT_GT(m.index_count, 0u);
                if (!want) {
                    want = tris;
                    ref = m;
                } else {
                    EXPECT_EQ(m.vertex_count, ref.vertex_count);
                    ASSERT_EQ(m.index_count, ref.index_count);
                    EXPECT_EQ(m.num_bricks, ref.num_bricks);
                    EXPECT_EQ(m.num_corner_slots, ref.num_corner_slots);
                    EXPECT_EQ(m.open_edges, ref.open_edges);
                    EXPECT_EQ(memcmp(m.vertex_count_of, ref.vertex_count_of, sizeof(ref.vertex_count_of)), 0);
                    EXPECT_EQ(memcmp(m.index_offset, ref.index_offset, sizeof(ref.index_offset)), 0);
                    uint32_t diff = 0;
                    for (uint32_t t = 0; t < m.index_count / 3; ++t) diff += iso_tri9_cmp(&tris[t], &want[t]) != 0;
                    EXPECT_EQ(diff, 0u);
                    free(tris);
                }
                md_gto_iso_gpu_mesh_free(g.s, &m);
            }
            printf("  orbital %3d%s%s: %6u vertices, %6u triangles\n", (int)of[k], v ? ", split" : "", v == 2 ? ", read back" : "", ref.vertex_count, ref.index_count / 3);
            free(want);
            md_gto_iso_gpu_set_destroy(g.s, set);
            md_gto_iso_field_destroy(f);
        }
    }
    printf("  made again: %u\n", again);
    EXPECT_GT(again, 24u);                      // those of too small a guess, and one of the core orbital's
    isog_guess = saved;
    isog_chunks = chunks;
    iso_dens_src_free(&s);
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// The extraction as a job (md_gto_iso_gpu_job_*): polled without waiting, with other work on the stream
// between the polls (a temp scope, a fill), it gives the mesh md_gto_iso_gpu_extract gives, to the bit;
// its host copy (desc.read_back) is that mesh; a job ended before it is done keeps no device memory.
UTEST(gto_iso_gpu_lib, job_matches_extract) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    iso_dens_src_t s;
    ASSERT_TRUE(iso_dens_src_load(&s, "amide.h5"));
    static const iso_gl_case_t cases[] = {
        {-1,          "amide_homo",  0.05},
        {ISO_D_SCF,   "amide_scf",   0.02},     // flooded (marked below): a readback per round
        {ISO_D_DIFF,  "amide_diff",  0.004},
    };
    for (int k = 0; k < 6; ++k) {
        const int ci = k / 2;
        const bool split = k & 1;               // a readback more
        iso_dens_prod_t p;
        md_gto_iso_field_t* field = iso_gl_field(&s, cases[ci].kind, &p);
        ASSERT_TRUE(field != NULL);
        md_gto_iso_field_set_maxima_at_atoms(field, cases[ci].kind == ISO_D_SCF);
        const md_gto_iso_field_t* fl[1] = {field};
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, fl, 1, md_get_heap_allocator());
        ASSERT_TRUE(set != NULL);
        md_gto_iso_gpu_desc_t gd = {.cell_size = 0.2, .project_iterations = 8, .relax_iterations = 3, .split_tol = split ? 0.01 : 0.0};
        gd.iso[0] = cases[ci].iso;

        md_gto_iso_gpu_mesh_t ref;
        ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &ref));
        const uint32_t nv = ref.vertex_count, ni = ref.index_count;
        float* rp = (float*)malloc(sizeof(float) * 4 * (nv + 1));
        float* rn = (float*)malloc(sizeof(float) * 4 * (nv + 1));
        uint32_t* ri = (uint32_t*)malloc(sizeof(uint32_t) * (ni + 1));
        ASSERT_TRUE(md_gto_iso_gpu_mesh_read_all(g.s, &ref, rp, rn, ri));

        md_gpu_sync_t sync = md_gpu_stream_record(g.s);
        md_gpu_sync_wait(sync);
        md_gpu_memory_stats_t m0;
        md_gpu_memory_stats(g.dev, MD_GPU_MEM_DEVICE, &m0);

        md_gto_iso_gpu_desc_t jd = gd;
        jd.read_back = true;
        md_gto_iso_gpu_job_t* job = md_gto_iso_gpu_job_begin(g.s, set, &jd);
        ASSERT_TRUE(job != NULL);
        md_gpu_mem_t scratch = md_gpu_malloc(g.s, MD_GPU_MEM_DEVICE, 4096);
        uint32_t polls = 0;
        float prog = 0.0f;
        md_gto_iso_gpu_job_status_t st;
        while ((st = md_gto_iso_gpu_job_poll(job, 0.0)) == MD_GTO_ISO_GPU_JOB_RUNNING) {
            polls++;
            const float pr = md_gto_iso_gpu_job_progress(job);
            EXPECT_TRUE(pr >= prog);    // never goes back
            prog = pr;
            // other work on the stream between the polls
            md_gpu_temp_t t = md_gpu_temp_begin(g.s);
            md_gpu_mem_t tm = md_gpu_temp_alloc(t, MD_GPU_MEM_DEVICE, 1 << 16);
            if (tm.gpu) md_gpu_memset(g.s, tm.gpu, 0x5A, 1 << 16);
            md_gpu_temp_end(t);
            md_gpu_memset(g.s, scratch.gpu, 0, 4096);
            md_gpu_stream_flush(g.s);
        }
        ASSERT_EQ((int)st, (int)MD_GTO_ISO_GPU_JOB_DONE);
        EXPECT_EQ(md_gto_iso_gpu_job_progress(job), 1.0f);
        md_gto_iso_gpu_mesh_t jm;
        ASSERT_TRUE(md_gto_iso_gpu_job_end(job, &jm));
        printf("  %-12s%s %6u vertices: %u polls\n", cases[ci].name, split ? " split" : "", nv, polls);
        EXPECT_TRUE(polls > 0);
        ASSERT_EQ(jm.vertex_count, nv);
        ASSERT_EQ(jm.index_count, ni);
        EXPECT_EQ(memcmp(jm.vertex_offset, ref.vertex_offset, sizeof(ref.vertex_offset)), 0);
        EXPECT_EQ(memcmp(jm.index_count_of, ref.index_count_of, sizeof(ref.index_count_of)), 0);
        if (nv > 0) {
            ASSERT_TRUE(jm.host_position != NULL && jm.host_normal != NULL && jm.host_index != NULL);
            // as the device has it (the job's own copy), and the same triangles as the blocking extraction's
            float* dp = (float*)malloc(sizeof(float) * 4 * (nv + 1));
            uint32_t* di = (uint32_t*)malloc(sizeof(uint32_t) * (ni + 1));
            ASSERT_TRUE(md_gto_iso_gpu_mesh_read_all(g.s, &jm, dp, NULL, di));
            EXPECT_EQ(memcmp(jm.host_position, dp, sizeof(float) * 4 * nv), 0);
            EXPECT_EQ(memcmp(jm.host_index, di, sizeof(uint32_t) * ni), 0);
            iso_tri9_t* ta = iso_canon_tris(rp, ri, ni);
            iso_tri9_t* tb = iso_canon_tris(jm.host_position, jm.host_index, ni);
            uint32_t diff = 0;
            for (uint32_t i = 0; i < ni / 3; ++i) diff += iso_tri9_cmp(&ta[i], &tb[i]) != 0;
            EXPECT_EQ(diff, 0u);
            if (diff) printf("    %u of %u triangles differ\n", diff, ni / 3);
            free(ta); free(tb); free(dp); free(di);
        }
        md_gto_iso_gpu_mesh_free(g.s, &jm);

        // in chunks (a long job's launches, each chunk followed by a progress marker): the same triangles, the
        // progress in more steps
        {
            const int saved = isog_chunks;
            isog_chunks = 6;
            md_gto_iso_gpu_job_t* jc = md_gto_iso_gpu_job_begin(g.s, set, &jd);
            ASSERT_TRUE(jc != NULL);
            float seen[256];
            uint32_t nseen = 0;
            bool back = false;
            while (md_gto_iso_gpu_job_poll(jc, 0.0) == MD_GTO_ISO_GPU_JOB_RUNNING) {
                const float pr = md_gto_iso_gpu_job_progress(jc);
                if (nseen > 0 && pr < seen[nseen - 1]) back = true;
                if ((nseen == 0 || pr != seen[nseen - 1]) && nseen < 256) seen[nseen++] = pr;
            }
            isog_chunks = saved;
            // What the job recorded, not what the polls happened to see: markers that pass between two polls
            // show as one value, so the values seen depend on how the CPU keeps up with the GPU (under load on
            // llvmpipe, 8 of the 15 for amide_homo). A marker per chunk of the corner and the vertex launches.
            const uint32_t marks = jc->mark_tail;
            const float last = md_gto_iso_gpu_job_progress(jc);
            md_gto_iso_gpu_mesh_t cm;
            ASSERT_TRUE(md_gto_iso_gpu_job_end(jc, &cm));
            printf("    in 6 chunks: %u markers, %u progress values seen:", marks, nseen);
            for (uint32_t i = 0; i < nseen; ++i) printf(" %.2f", seen[i]);
            printf("\n");
            EXPECT_GE(marks, 12u);
            EXPECT_FALSE(back);
            EXPECT_EQ(last, 1.0f);
            ASSERT_EQ(cm.vertex_count, nv);
            ASSERT_EQ(cm.index_count, ni);
            if (nv > 0) {
                iso_tri9_t* ta = iso_canon_tris(rp, ri, ni);
                iso_tri9_t* tb = iso_canon_tris(cm.host_position, cm.host_index, ni);
                uint32_t diff = 0;
                for (uint32_t i = 0; i < ni / 3; ++i) diff += iso_tri9_cmp(&ta[i], &tb[i]) != 0;
                EXPECT_EQ(diff, 0u);
                free(ta); free(tb);
            }
            md_gto_iso_gpu_mesh_free(g.s, &cm);
        }

        // ended early, at each of its first few waits: nothing kept
        for (int stop = 0; stop < 6; ++stop) {
            md_gto_iso_gpu_job_t* jb = md_gto_iso_gpu_job_begin(g.s, set, &jd);
            ASSERT_TRUE(jb != NULL);
            for (int k = 0; k < stop; ++k) {
                md_gpu_sync_wait(md_gpu_stream_record(g.s));
                md_gto_iso_gpu_job_poll(jb, 0.0);
            }
            md_gto_iso_gpu_mesh_t none;
            const bool handed = md_gto_iso_gpu_job_end(jb, &none);
            if (handed) md_gto_iso_gpu_mesh_free(g.s, &none);
            else EXPECT_EQ(none.position, (md_gpu_addr_t)0);
        }
        md_gpu_free(g.s, scratch.gpu);
        md_gpu_sync_wait(md_gpu_stream_record(g.s));
        md_gpu_device_poll(g.dev);
        md_gpu_memory_stats_t m1;
        md_gpu_memory_stats(g.dev, MD_GPU_MEM_DEVICE, &m1);
        EXPECT_EQ(m1.allocations, m0.allocations);
        EXPECT_EQ(m1.bytes_in_use, m0.bytes_in_use);

        free(rp); free(rn); free(ri);
        md_gto_iso_gpu_mesh_free(g.s, &ref);
        md_gto_iso_gpu_set_destroy(g.s, set);
        md_gto_iso_field_destroy(field);
        iso_dens_prod_free(&p);
    }
    iso_dens_src_free(&s);
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// One field given twice at two iso values (a density at two thresholds): the copies share their functions
// and each gives what it gives in a set of its own on the same lattice
// Edges split (desc.split_tol) against the CPU's split (iso_mesh_split) of the mesh the GPU makes without: as many
// vertices and triangles per field and sheet, the pieces it had, closed, not folded where two sheets come close, and
// nearer to the surface, its new vertices as much on it as the others. Through every way the new vertices are projected: one orbital's, several fields' (at
// several iso values), a flooded density's, LOL's and ELF's parts as products, and as tiles.
UTEST(gto_iso_gpu_lib, split_matches_cpu) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    md_allocator_i* heap = md_get_heap_allocator();
    const double h = 0.2, tol = 0.05 * h;
    iso_lol_src_t l;
    ASSERT_TRUE(iso_lol_src_load(&l, "amide.h5", 1e-6));
    iso_dens_src_t* s = &l.s;
    const size_t lumo = vlx_test_lumo_idx(&s->t, MD_STR_LIT("orbital/alpha/occupation"));
    const double* homo = s->C + (lumo - 1) * s->num_ao;
    static const char* names[] = {"orbital", "several", "density", "lol", "elf", "elf, tiles"};
    for (int ci = 0; ci < (int)(sizeof(names) / sizeof(names[0])); ++ci) {

        // the fields extracted, and the ones their surfaces are measured by
        const md_gto_iso_field_t* fl[4] = {0};
        const md_gto_iso_field_t* by[4] = {0};
        md_gto_iso_field_t* own[4] = {0};
        md_gto_dmat_t tiles = {0};
        md_gto_gpu_dmat_t up = NULL;
        int nf = 1;
        md_gto_iso_gpu_desc_t gd = {.cell_size = h, .project_iterations = 8, .relax_iterations = 3};
        if (ci <= 1) {
            own[0] = md_gto_iso_field_create(&s->basis, s->xyz, 0, homo, heap);
            fl[0] = own[0];
            gd.iso[0] = 0.05;
            if (ci == 1) {
                own[1] = md_gto_iso_field_create(&s->basis, s->xyz, 0, homo + s->num_ao, heap);
                own[2] = md_gto_iso_field_create_products(&s->basis, s->xyz, 0, homo, homo + s->num_ao, &(double){1.0}, 1, heap);
                fl[1] = own[0]; gd.iso[1] = 0.02;
                fl[2] = own[1]; gd.iso[2] = 0.05;
                fl[3] = own[2]; gd.iso[3] = 0.002;
                nf = 4;
            }
        } else if (ci == 2) {
            fl[0] = l.rho;
            md_gto_iso_field_set_maxima_at_atoms(l.rho, true);      // flooded
            gd.iso[0] = 0.3;
        } else if (ci <= 4) {
            fl[0] = ci == 3 ? l.lol : l.elf;
            gd.iso[0] = ci == 3 ? 0.6 : 0.8;
        } else {
            double *rr = NULL, *rw = NULL;
            size_t rna = 0;
            const size_t rn = md_qm_density_orbitals(&rr, &rw, &rna, &s->t.sys, MD_STR_LIT("orbital/total/density"), heap);
            ASSERT_TRUE(md_gto_dmat_init(&tiles, &(md_gto_dmat_desc_t){ .basis = &s->basis, .atom_xyz = s->xyz, .cutoff = 1.0e-6, .margin = 1.0 }, heap));
            ASSERT_TRUE(md_gto_dmat_build(&tiles, rr, rna, 1, rw, rn, NULL));
            md_free(heap, rr, sizeof(double) * rn * rna);
            md_free(heap, rw, sizeof(double) * rn);
            up = md_gto_gpu_dmat_upload(g.s, &tiles);
            md_gpu_stream_sync(g.s);
            md_gto_iso_field_t* rho = md_gto_iso_field_create_dmat(&s->basis, s->xyz, 0, &tiles, true, heap);
            ASSERT_TRUE(rho != NULL);
            md_gto_iso_field_set_gpu_dmat(rho, up);
            own[0] = md_gto_iso_field_create_elf(rho, NULL, NULL, NULL, 1e-6, MD_QM_ELF_D_MIN, heap);
            fl[0] = own[0];
            by[0] = l.elf;
            gd.iso[0] = 0.8;
        }
        for (int k = 0; k < nf; ++k) {
            ASSERT_TRUE(fl[k] != NULL);
            if (!by[k]) by[k] = fl[k];
        }
        const bool comp = ci >= 3;
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, comp ? NULL : &s->basis, comp ? NULL : s->xyz, 0, fl, (uint32_t)nf, heap);
        ASSERT_TRUE(set != NULL);
        md_gto_iso_gpu_mesh_t gm[2];
        ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &gm[0]));
        gd.split_tol = tol;
        ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &gm[1]));
        printf("  %s: %u vertices, %u triangles; split %u and %u\n", names[ci], gm[0].vertex_count, gm[0].index_count / 3, gm[1].vertex_count, gm[1].index_count / 3);
        EXPECT_GT(gm[1].vertex_count, gm[0].vertex_count);
        EXPECT_EQ(gm[1].open_edges, 0u);
        uint32_t nv = 0, ni = 0;
        for (int k = 0; k < nf; ++k) {
            md_gto_iso_mesh_t hm[2];
            for (int i = 0; i < 2; ++i) ASSERT_TRUE(md_gto_iso_gpu_mesh_read(g.s, &gm[i], (uint32_t)k, &hm[i], heap));
            nv += hm[1].vertex_count;
            ni += hm[1].index_count;
            iso_field_t groups;
            const iso_field_t* f = iso_field_with_groups(&groups, &by[k]->f);
            ASSERT_TRUE(f != NULL);
            for (int sh = 0; sh < 2; ++sh) {
                if (!hm[0].sheet_vertex_count[sh]) { EXPECT_EQ(hm[1].sheet_vertex_count[sh], 0u); continue; }
                iso_mesh_t m[2];
                iso_metrics_t e[2];
                double off[2] = {0}, ang[2] = {0};      // the vertices: their distance from the surface, their normals' error
                for (int i = 0; i < 2; ++i) {
                    iso_api_sheet(&m[i], &hm[i], sh, gd.iso[k], h);
                    iso_mesh_metrics(&e[i], &m[i], f);
                    for (int v = 0; v < e[i].nv; ++v) {
                        double val, gr[3];
                        iso_eval(f, NULL, 0, m[i].pos + 3 * v, 1, &val, gr, NULL);
                        for (int a = 0; a < 3; ++a) gr[a] *= -m[i].sheet;
                        off[i] = fmax(off[i], fabs(m[i].sheet * val - m[i].iso) / fmax(sqrt(gr[0] * gr[0] + gr[1] * gr[1] + gr[2] * gr[2]), 1e-300));
                        ang[i] = fmax(ang[i], iso_angle_deg(m[i].nrm + 3 * v, gr));
                    }
                    printf("     field %d sheet %c %-6s", k, sh == 0 ? '+' : '-', i ? "split" : ""); iso_print_metrics("", &e[i]);
                    printf("       vertices off the surface by up to %.5f bohr, normals by %.2f deg\n", off[i], ang[i]);
                }
                EXPECT_EQ(e[1].boundary_edges, 0);
                EXPECT_EQ(e[1].euler, e[0].euler);
                EXPECT_EQ(e[1].components, e[0].components);
                EXPECT_LE((1.0 - e[1].orient_ok) * e[1].nt, 2.0 * (1.0 - e[0].orient_ok) * e[0].nt + 5.5);     // no folds
                EXPECT_LE(e[1].nonmanifold_edges, e[0].nonmanifold_edges);
                EXPECT_LT(e[1].dev_rms, e[0].dev_rms);
                EXPECT_LT(off[1], 1.5 * off[0] + 1.0e-2 * h);
                EXPECT_LT(ang[1], 1.5 * ang[0] + 0.5);
                // the CPU's from the mesh without: its quads are its triangles two by two
                for (int q = 0; q < e[0].nt / 2; ++q) {
                    const uint32_t* t0 = m[0].tri + 6 * q;
                    const uint32_t qv[4] = {t0[0], t0[1], t0[2], t0[5]};
                    EXPECT_TRUE(t0[3] == t0[0] && t0[4] == t0[2]);
                    md_array_push_array(m[0].quad, qv, 4, heap);
                }
                const int splits = iso_mesh_split(&m[0], f, tol, 8, NULL);
                printf("       split on the CPU: %d vertices, %d triangles\n", iso_mesh_nv(&m[0]), iso_mesh_nt(&m[0]));
                // edges within rounding of the tolerance may fall either way
                EXPECT_LE(fabs((double)iso_mesh_nv(&m[0]) - e[1].nv), 1.0 + 0.002 * splits);
                EXPECT_LE(fabs((double)iso_mesh_nt(&m[0]) - e[1].nt), 4.0 + 0.004 * splits);
                iso_mesh_free(&m[0]);
                iso_mesh_free(&m[1]);
            }
            iso_field_free(&groups);
            for (int i = 0; i < 2; ++i) md_gto_iso_mesh_free(&hm[i]);
        }
        EXPECT_EQ(nv, gm[1].vertex_count);
        EXPECT_EQ(ni, gm[1].index_count);
        for (int i = 0; i < 2; ++i) md_gto_iso_gpu_mesh_free(g.s, &gm[i]);
        md_gto_iso_gpu_set_destroy(g.s, set);
        for (int k = 0; k < 4; ++k) md_gto_iso_field_destroy(own[k]);
        if (up) {
            md_gto_gpu_dmat_destroy(g.s, up);
            md_gto_dmat_free(&tiles);
        }
        md_gto_iso_field_set_maxima_at_atoms(l.rho, false);
    }
    iso_lol_src_free(&l);
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// md_gto_iso_surfaces_extract with a stream: the set's meshes on the host, on the same surfaces as those of the CPU
UTEST(gto_iso_gpu_lib, surfaces_in_one_call) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    md_allocator_i* heap = md_get_heap_allocator();
    iso_dens_src_t s;
    ASSERT_TRUE(iso_dens_src_load(&s, "amide.h5"));
    iso_dens_prod_t p;
    md_gto_iso_field_t* density = iso_gl_field(&s, ISO_D_SCF, &p);
    iso_dens_prod_free(&p);
    md_gto_iso_field_t* orbital = iso_gl_field(&s, -1, &p);
    ASSERT_TRUE(orbital != NULL && density != NULL);
    const double h = 0.25;
    md_gto_iso_surface_t of[MD_GTO_ISO_GPU_MAX_FIELDS + 1] = {
        {.field = orbital, .iso = 0.05},
        {.field = density, .iso = 0.02, .sheets = MD_GTO_ISO_SHEET_POSITIVE},
        {.field = orbital, .iso = 0.02, .sheets = MD_GTO_ISO_SHEET_NEGATIVE},
    };
    enum { N = 3 };

    // By a set, as VIAMD does it: the copy of the mesh is the mesh
    const md_gto_iso_field_t* fl[N] = {orbital, density, orbital};
    md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, fl, N, heap);
    ASSERT_TRUE(set != NULL);
    md_gto_iso_gpu_desc_t gd;
    md_gto_iso_gpu_desc_init(&gd, of, N, h);
    md_gto_iso_gpu_mesh_t gm;
    ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &gm));
    md_gto_iso_surfaces_t by_set = {0};
    for (int twice = 0; twice < 2; ++twice) ASSERT_TRUE(md_gto_iso_surfaces_add_gpu_mesh(&by_set, &gm, heap));
    ASSERT_EQ(by_set.count, 2u * N);
    EXPECT_EQ(by_set.vertex_count, 2 * gm.vertex_count);
    for (uint32_t k = 0; k < 2 * N; ++k) {
        md_gto_iso_mesh_t m;
        ASSERT_TRUE(md_gto_iso_gpu_mesh_read(g.s, &gm, k % N, &m, heap));
        EXPECT_TRUE(iso_surface_is(&by_set, k, &m));
        md_gto_iso_mesh_free(&m);
    }
    md_gto_iso_gpu_mesh_free(g.s, &gm);
    // One that was not read back is refused
    gd.read_back = false;
    ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &gm));
    if (!gm.host_position) EXPECT_FALSE(md_gto_iso_surfaces_add_gpu_mesh(&by_set, &gm, heap));
    md_gto_iso_gpu_mesh_free(g.s, &gm);
    md_gto_iso_gpu_set_destroy(g.s, set);

    // In one call, and without a stream
    md_gto_iso_surfaces_desc_t desc = {.cell_size = h, .stream = g.s, .basis = &s.basis, .atom_xyz = s.xyz};
    md_gto_iso_surfaces_t gpu = {0}, cpu = {0};
    ASSERT_TRUE(md_gto_iso_surfaces_extract(&gpu, of, N, &desc, heap));
    test_executor_t ex = test_executor_threads(8);
    ASSERT_TRUE(md_gto_iso_surfaces_extract(&cpu, of, N, &(md_gto_iso_surfaces_desc_t){.cell_size = h, .executor = test_executor(&ex)}, heap));
    ASSERT_EQ(gpu.count, (uint32_t)N);
    for (uint32_t k = 0; k < N; ++k) {
        for (int sh = 0; sh < 2; ++sh) {
            const md_gto_iso_range_t a = gpu.range[k][sh], b = cpu.range[k][sh];
            const bool wanted = !of[k].sheets || (of[k].sheets & (1u << sh));
            double off = 0.0;       // from the surface, in bohr
            for (uint32_t v = 0; v < a.vertex_count; ++v) {
                double f, gr[3];
                md_gto_iso_field_evaluate(of[k].field, gpu.position + 3 * (size_t)(a.vertex_offset + v), 1, 0, &f, gr);
                off = fmax(off, fabs((sh ? -f : f) - of[k].iso) / fmax(sqrt(gr[0] * gr[0] + gr[1] * gr[1] + gr[2] * gr[2]), 1e-300));
            }
            bool inside = true;
            for (uint32_t i = 0; i < a.index_count; ++i) inside &= gpu.index[a.index_offset + i] - a.vertex_offset < a.vertex_count;
            EXPECT_TRUE(inside);
            EXPECT_EQ(by_set.range[k][sh].vertex_count, a.vertex_count);
            printf("  surface %u %c: vertices GPU %u CPU %u, off by up to %.1e bohr\n", k, sh ? '-' : '+', a.vertex_count, b.vertex_count, off);
            if (!wanted) { EXPECT_EQ(a.vertex_count, 0u); EXPECT_EQ(b.vertex_count, 0u); continue; }
            EXPECT_GT(a.vertex_count, 0u);
            // The cells give both as many. They are evened out in different ways, so that other edges are split
            EXPECT_LE(fabs((double)a.vertex_count - b.vertex_count), 0.05 * b.vertex_count);
            EXPECT_LT(off, 0.02 * h);
        }
    }
    // More than it takes: none, and the rest as it was
    for (int k = N; k < MD_GTO_ISO_GPU_MAX_FIELDS + 1; ++k) of[k] = of[0];
    const md_gto_iso_surfaces_t was = gpu;
    EXPECT_FALSE(md_gto_iso_surfaces_extract(&gpu, of, MD_COUNTOF(of), &desc, heap));
    EXPECT_EQ(memcmp(&was, &gpu, sizeof(was)), 0);

    md_gto_iso_surfaces_free(&by_set);
    md_gto_iso_surfaces_free(&gpu);
    md_gto_iso_surfaces_free(&cpu);
    md_gto_iso_field_destroy(orbital);
    md_gto_iso_field_destroy(density);
    iso_dens_src_free(&s);
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

UTEST(gto_iso_gpu_lib, repeated_field_shares_functions) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    iso_dens_src_t s;
    ASSERT_TRUE(iso_dens_src_load(&s, "amide.h5"));
    iso_dens_prod_t p;
    iso_dens_products(&p, &s, ISO_D_TRANS);
    md_gto_iso_field_t* f = iso_dens_field(&s, &p);
    ASSERT_TRUE(f != NULL);
    const double h = 0.25;
    // the smaller iso value decides the root box of both, so the single sets below see the same lattice
    const double iso[2] = {0.002, 0.004};
    const md_gto_iso_field_t* two[2] = {f, f};
    md_gto_iso_gpu_set_t* both = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, two, 2, md_get_heap_allocator());
    ASSERT_TRUE(both != NULL);
    md_gto_iso_gpu_desc_t gd = {.cell_size = h, .project_iterations = 4};
    gd.iso[0] = iso[0];
    gd.iso[1] = iso[1];
    md_gto_iso_gpu_mesh_t gm;
    ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, both, &gd, &gm));
    for (int k = 0; k < 2; ++k) {
        const md_gto_iso_field_t* one[2] = {f, f};
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, one, 2, md_get_heap_allocator());
        md_gto_iso_gpu_desc_t d1 = gd;
        d1.iso[1 - k] = iso[0];     // keeps the root of the pair
        d1.iso[k] = iso[k];
        md_gto_iso_gpu_mesh_t m1;
        ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &d1, &m1));
        EXPECT_EQ(m1.cells_per_axis, gm.cells_per_axis);
        EXPECT_EQ(m1.vertex_count_of[k][0], gm.vertex_count_of[k][0]);
        EXPECT_EQ(m1.vertex_count_of[k][1], gm.vertex_count_of[k][1]);
        EXPECT_EQ(m1.index_count_of[k][0], gm.index_count_of[k][0]);
        EXPECT_EQ(m1.index_count_of[k][1], gm.index_count_of[k][1]);
        md_gto_iso_gpu_mesh_free(g.s, &m1);
        md_gto_iso_gpu_set_destroy(g.s, set);
    }
    // and against a set holding the field once
    {
        const md_gto_iso_field_t* one[1] = {f};
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, one, 1, md_get_heap_allocator());
        md_gto_iso_gpu_desc_t d1 = {.cell_size = h, .project_iterations = 4};
        d1.iso[0] = iso[0];
        md_gto_iso_gpu_mesh_t m1;
        ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &d1, &m1));
        EXPECT_EQ(m1.vertex_count_of[0][0], gm.vertex_count_of[0][0]);
        EXPECT_EQ(m1.index_count_of[0][1], gm.index_count_of[0][1]);
        printf("  repeated field: %u + %u vertices at %g and %g\n", gm.vertex_count_of[0][0] + gm.vertex_count_of[0][1],
               gm.vertex_count_of[1][0] + gm.vertex_count_of[1][1], iso[0], iso[1]);
        md_gto_iso_gpu_mesh_free(g.s, &m1);
        md_gto_iso_gpu_set_destroy(g.s, set);
    }
    // the whole mesh in one read, against the per field read
    {
        float*    p4 = (float*)malloc(sizeof(float) * 4 * gm.vertex_count);
        float*    n4 = (float*)malloc(sizeof(float) * 4 * gm.vertex_count);
        uint32_t* ix = (uint32_t*)malloc(sizeof(uint32_t) * gm.index_count);
        ASSERT_TRUE(md_gto_iso_gpu_mesh_read_all(g.s, &gm, p4, n4, ix));
        md_gto_iso_mesh_t m1;
        ASSERT_TRUE(md_gto_iso_gpu_mesh_read(g.s, &gm, 1, &m1, md_get_heap_allocator()));
        const uint32_t v0 = gm.vertex_offset[1][0], i0 = gm.index_offset[1][0];
        int bad = 0;
        for (uint32_t i = 0; i < m1.vertex_count; ++i) {
            for (int k = 0; k < 3; ++k) bad += m1.position[3 * i + k] != p4[4 * (v0 + i) + k] || m1.normal[3 * i + k] != n4[4 * (v0 + i) + k];
        }
        for (uint32_t i = 0; i < m1.index_count; ++i) bad += m1.index[i] + v0 != ix[i0 + i];
        EXPECT_EQ(0, bad);
        md_gto_iso_mesh_free(&m1);
        free(p4); free(n4); free(ix);
    }
    md_gto_iso_gpu_mesh_free(g.s, &gm);
    md_gto_iso_gpu_set_destroy(g.s, both);
    md_gto_iso_field_destroy(f);
    iso_dens_prod_free(&p);
    iso_dens_src_free(&s);
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// GTO_ISO_BENCH=1: the GPU library path on whatever device md_gpu picks, against the production dense
// path at the same spacing (md_gto_gpu_density_launch / md_gto_gpu_orbital_launch into a volume over
// the tight surface box). The dense numbers are a volume only - no surface yet - so they are a lower
// bound for any volume-based isosurface. GTO_ISO_BENCH_H=0.2,0.15,... picks the spacings,
// GTO_ISO_BENCH_REPS the repetitions (median), GTO_ISO_BENCH_CPU=1 adds the CPU path (single thread).
typedef struct iso_bench_field_t {
    const char* file;
    const char* name;
    int         kind;       // -1 HOMO orbital, ISO_D_*, or -16: 16 orbitals around the gap (a grid of views)
    double      iso;
} iso_bench_field_t;

static double iso_bench_dense(iso_gpu_t* g, const iso_dens_src_t* s, const md_gto_iso_field_t* const* fields, const double* iso, int nfields,
                              const double* const* orb_rows, const double* D, double h, int reps, int out_dim[3]) {
    double lo[3] = {DBL_MAX, DBL_MAX, DBL_MAX}, hi[3] = {-DBL_MAX, -DBL_MAX, -DBL_MAX};
    for (int k = 0; k < nfields; ++k) {
        double bl[3], bh[3];
        iso_surface_box(&fields[k]->f, iso[k], bl, bh);
        for (int a = 0; a < 3; ++a) { lo[a] = fmin(lo[a], bl[a]); hi[a] = fmax(hi[a], bh[a]); }
    }
    int dd[3];
    for (int a = 0; a < 3; ++a) dd[a] = (int)ceil((hi[a] - lo[a]) / h) + 1;
    memcpy(out_dim, dd, sizeof(dd));
    if ((double)dd[0] * dd[1] * dd[2] > (double)(1u << 27)) return NAN;
    const size_t nao = s->num_ao;
    md_gto_gpu_basis_t gb = md_gto_gpu_basis_create(g->s, &(md_gto_gpu_basis_desc_t){ .basis = &s->basis, .cutoff = 1.0e-6 });
    md_gpu_mem_t atoms = md_gpu_malloc(g->s, MD_GPU_MEM_DEVICE, md_gto_gpu_atom_buffer_size(s->num_atoms));
    float* p = (float*)md_gpu_upload_begin(g->s, atoms.gpu, md_gto_gpu_atom_buffer_size(s->num_atoms));
    md_gto_gpu_atom_pack(p, s->xyz, 0, s->num_atoms);
    md_gpu_upload_end(g->s);
    // a density as viamd's volume takes it: its tiles at 1e-6, margin 1, uploaded
    md_gto_gpu_dmat_t dmat = D ? qm_test_gpu_dmat_from_matrix(g->s, &s->basis, s->xyz, 0, D, 1.0e-6, 1.0) : NULL;
    md_grid_t grid = {
        .orientation = md_float3x3_ident(),
        .origin  = md_float3_set((float)lo[0], (float)lo[1], (float)lo[2]),
        .spacing = md_float3_set((float)h, (float)h, (float)h),
        .dim     = {dd[0], dd[1], dd[2]},
    };
    const int ntex = D ? 1 : nfields;
    md_gpu_texture_t tex[16] = {0};
    bool ok = true;
    for (int k = 0; k < ntex; ++k) {
        tex[k] = md_gpu_texture_create(g->s, &(md_gpu_texture_desc_t){
            .type = MD_GPU_TEX_3D, .format = MD_GPU_FORMAT_R32_FLOAT, .usage = MD_GPU_TEX_STORAGE,
            .width = (uint32_t)dd[0], .height = (uint32_t)dd[1], .depth_or_layers = (uint32_t)dd[2],
        });
        ok &= tex[k] != NULL;
    }
    double med = NAN;
    if (ok) {
        double dt[64];
        for (int r = 0; r <= reps && r < 64; ++r) {
            md_tick_t t0 = md_tick_now();
            for (int k = 0; k < ntex; ++k) {
                if (D) {
                    md_gto_gpu_density_desc_t dd_ = {.basis = gb, .atom_xyz = atoms.gpu, .dmat = dmat, .out_tex = tex[k], .grid = &grid, .op = MD_GTO_OP_SET};
                    md_gto_gpu_density_launch(g->s, &dd_);
                } else {
                    // one orbital per volume
                    md_gto_gpu_orbital_desc_t od = {.basis = gb, .atom_xyz = s->xyz, .coeff = orb_rows[k], .out_tex = tex[k], .grid = &grid};
                    md_gto_gpu_orbital_launch(g->s, &od);
                }
            }
            md_gpu_stream_sync(g->s);
            if (r > 0) dt[r - 1] = iso_seconds_since(t0) * 1e3;   // the first is a warm-up
        }
        med = iso_median(dt, reps < 64 ? reps : 63);
    }
    for (int k = 0; k < ntex; ++k) if (tex[k]) md_gpu_texture_destroy(tex[k]);
    md_gpu_free(g->s, atoms.gpu);
    if (dmat) md_gto_gpu_dmat_destroy(g->s, dmat);
    md_gto_gpu_basis_destroy(g->s, gb);
    return med;
}

UTEST(gto_iso_gpu_lib, benchmark) {
    const char* on = getenv("GTO_ISO_BENCH");
    if (!on || on[0] != '1') UTEST_SKIP("set GTO_ISO_BENCH=1");
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gpu_device_info_t info;
    md_gpu_device_info(g.dev, &info);
    md_gto_gpu_initialize(g.dev);
    md_gto_iso_gpu_initialize(g.dev);
    double hs[16];
    int nh = iso_parse_list(getenv("GTO_ISO_BENCH_H"), hs, 16);
    if (nh == 0) { hs[0] = 0.2; hs[1] = 0.15; hs[2] = 0.1; nh = 3; }
    const int reps = getenv("GTO_ISO_BENCH_REPS") ? atoi(getenv("GTO_ISO_BENCH_REPS")) : 5;
    const bool with_cpu = getenv("GTO_ISO_BENCH_CPU") && getenv("GTO_ISO_BENCH_CPU")[0] == '1';
    // BENCHMARK (temporary): one extra run per case with the step by step profile; off with GTO_ISO_BENCH_PROFILE=0
    const bool with_profile = !(getenv("GTO_ISO_BENCH_PROFILE") && getenv("GTO_ISO_BENCH_PROFILE")[0] == '0');
    // only the cases whose name contains this (e.g. "scf", "mol ")
    const char* only = getenv("GTO_ISO_BENCH_ONLY");
    static md_gto_iso_gpu_profile_t prof;
    static char prof_text[32768];

    static const iso_bench_field_t cases[] = {
        {"amide.h5", "amide homo",   -1,          0.05},
        {"amide.h5", "amide scf",    ISO_D_SCF,   0.002},
        {"amide.h5", "amide diff",   ISO_D_DIFF,  0.002},
        {"amide.h5", "amide trans",  ISO_D_TRANS, 0.002},
        {"mol.h5",   "mol homo",     -1,          0.05},
        {"mol.h5",   "mol scf",      ISO_D_SCF,   0.002},
        {"mol.h5",   "mol diff",     ISO_D_DIFF,  0.002},
        {"mol.h5",   "mol trans",    ISO_D_TRANS, 0.002},
        {"mol.h5",   "mol 16 MOs",   -16,         0.05},
        {"tq.scf.results.h5",   "tq homo",    -1,        0.05},
        {"tq.scf.results.h5",   "tq scf",     ISO_D_SCF, 0.002},
        {"tq.scf.results.h5",   "tq 16 MOs",  -16,       0.05},
    };
    printf("\n  device: %s, %s | display meshes (project 8, relax 3) | median of %d\n", info.name, info.driver, reps);
    printf("  isosurface GEMMs: " MD_GTO_GPU_GEMM_CORE_REVISION "\n");
    printf("  %-12s %5s | %4s %6s %6s %7s | %8s %7s %7s %7s %7s %7s %7s | %9s %8s %13s", "field", "h", "fn", "bricks", "slots", "verts",
        "total ms", "octree", "corners", "nets", "project", "relax", "output", "dense ms", "dense/tot", "dense grid");
    if (with_cpu) printf(" | %8s", "CPU s");
    printf("\n");

    for (int ci = 0; ci < (int)(sizeof(cases) / sizeof(cases[0])); ++ci) {
        const iso_bench_field_t* bc = &cases[ci];
        if (only && !strstr(bc->name, only)) continue;
        iso_dens_src_t s;
        const bool need_nto = bc->kind >= 0 && bc->kind != ISO_D_SCF;
        if (!iso_dens_src_load_ex(&s, bc->file, need_nto)) { printf("  %-12s (could not load %s)\n", bc->name, bc->file); iso_dens_src_free(&s); continue; }
        if (ci == 0 || strcmp(cases[ci - 1].file, bc->file) != 0 || (only && !strstr(cases[ci - 1].name, only))) {
            printf("  -- %s: %zu atoms, %u shells, %zu AOs, %zu MOs, %zu NTO pairs\n", bc->file, s.num_atoms, s.basis.num_shells, s.num_ao, s.num_mo, s.num_nto);
        }
        const size_t lumo = vlx_test_lumo_idx(&s.t, MD_STR_LIT("orbital/alpha/occupation"));
        md_gto_iso_field_t* fields[16] = {0};
        const double* rows[16] = {0};
        double iso[16];
        int nf = 0;
        iso_dens_prod_t p = {0};
        double* D = NULL;
        if (bc->kind == -1 || bc->kind == -16) {
            nf = bc->kind == -1 ? 1 : 16;
            for (int k = 0; k < nf; ++k) {
                const size_t mo = bc->kind == -1 ? lumo - 1 : lumo - 8 + (size_t)k;
                rows[k] = s.C + mo * s.num_ao;
                fields[k] = md_gto_iso_field_create(&s.basis, s.xyz, 0, rows[k], md_get_heap_allocator());
                iso[k] = bc->iso;
            }
        } else {
            nf = 1;
            iso_dens_products(&p, &s, bc->kind);
            fields[0] = iso_dens_field(&s, &p);
            iso[0] = bc->iso;
            D = iso_dens_matrix(&p, s.num_ao);
            for (size_t i = 0; i < s.num_ao; ++i) for (size_t j = i + 1; j < s.num_ao; ++j) {
                const double v = 0.5 * (D[i * s.num_ao + j] + D[j * s.num_ao + i]);
                D[i * s.num_ao + j] = D[j * s.num_ao + i] = v;
            }
        }
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, (const md_gto_iso_field_t* const*)fields, (uint32_t)nf, md_get_heap_allocator());
        if (!set) { printf("  %-12s (set creation failed)\n", bc->name); continue; }
        uint32_t nfn = 0;
        for (int k = 0; k < nf; ++k) { md_gto_iso_field_info_t fi; md_gto_iso_field_info(&fi, fields[k]); nfn += fi.num_functions; }

        for (int hi = 0; hi < nh; ++hi) {
            const double h = hs[hi];
            md_gto_iso_gpu_desc_t gd = {.cell_size = h, .project_iterations = 8, .relax_iterations = 3};
            for (int k = 0; k < nf; ++k) gd.iso[k] = iso[k];
            md_gto_iso_gpu_mesh_t gm;
            if (!md_gto_iso_gpu_extract(g.s, set, &gd, &gm)) { printf("  %-12s %5.3f (failed)\n", bc->name, h); continue; }
            md_gto_iso_gpu_mesh_free(g.s, &gm);
            double tot[64], st[MD_GTO_ISO_GPU_STAGE_COUNT][64];
            const int nr = reps < 64 ? (reps > 0 ? reps : 1) : 64;
            for (int r = 0; r < nr; ++r) {
                md_gto_iso_gpu_extract(g.s, set, &gd, &gm);
                tot[r] = gm.seconds_total * 1e3;
                md_gto_iso_gpu_mesh_free(g.s, &gm);
            }
            gd.time_stages = true;
            for (int r = 0; r < nr; ++r) {
                md_gto_iso_gpu_extract(g.s, set, &gd, &gm);
                for (int k = 0; k < MD_GTO_ISO_GPU_STAGE_COUNT; ++k) st[k][r] = gm.seconds[k] * 1e3;
                if (r + 1 < nr) md_gto_iso_gpu_mesh_free(g.s, &gm);
            }
            int dd[3] = {0};
            const double dense = iso_bench_dense(&g, &s, (const md_gto_iso_field_t* const*)fields, iso, nf, rows, D, h, nr, dd);
            const double t = iso_median(tot, nr);
            printf("  %-12s %5.3f | %4u %6u %6u %7u | %8.2f", bc->name, h, nfn, gm.num_bricks, gm.num_corner_slots, gm.vertex_count, t);
            for (int k = 0; k < MD_GTO_ISO_GPU_STAGE_COUNT; ++k) printf(" %7.2f", iso_median(st[k], nr));
            if (isnan(dense)) printf(" | %9s %8s %13s", "-", "-", "-");
            else printf(" | %9.2f %7.2fx %4dx%3dx%3d", dense, dense / t, dd[0], dd[1], dd[2]);
            md_gto_iso_gpu_mesh_free(g.s, &gm);
            if (with_profile) {
                md_gto_iso_gpu_desc_t pd = gd;
                pd.time_stages = false;
                md_gto_iso_gpu_profile_set(&prof);
                const bool pok = md_gto_iso_gpu_extract(g.s, set, &pd, &gm);
                md_gto_iso_gpu_profile_set(NULL);
                if (pok) md_gto_iso_gpu_mesh_free(g.s, &gm);
                md_gto_iso_gpu_profile_print(&prof, prof_text, sizeof(prof_text));
            }
            if (with_cpu && nf == 1) {
                md_tick_t t0 = md_tick_now();
                md_gto_iso_cache_t* cache = md_gto_iso_cache_create(fields[0], &(md_gto_iso_cache_desc_t){.cell_size = h, .iso_min = iso[0]}, md_get_heap_allocator());
                md_gto_iso_mesh_t cm;
                md_gto_iso_mesh_extract(&cm, cache, &(md_gto_iso_mesh_desc_t){.iso = iso[0], .project_iterations = 8, .relax_iterations = 3}, md_get_heap_allocator());
                printf(" | %8.2f", iso_seconds_since(t0));
                md_gto_iso_mesh_free(&cm);
                md_gto_iso_cache_destroy(cache);
            }
            printf("\n");
            if (with_profile) printf("%s", prof_text);
        }
        md_gto_iso_gpu_set_destroy(g.s, set);
        for (int k = 0; k < nf; ++k) md_gto_iso_field_destroy(fields[k]);
        free(D);
        iso_dens_prod_free(&p);
        iso_dens_src_free(&s);
    }
    md_gto_iso_gpu_shutdown();
    md_gto_gpu_shutdown();
    iso_gpu_free(&g);
}

// ---------------------------------------------------------------------------------------------
// EXPERIMENT (GTO_ISO_TM=1): a Taylor model of rho per brick, as TOPO_ANALYTIC builds per cube
// (md_topo.c, cpg_box_eval / cpg_shell_rem): each AO expanded to order K-1 at the brick centre with a
// rigorous separable remainder E_K over the brick, rho's polynomial sum D T T exact (D multiplies exact
// centre data only), the remainder 2 sum |(D T)_mu| E_mu + sum |D| E E. Per lattice point of the brick
// the enclosure P(d) +- R; a brick whose 125 points all lie on one side of the iso value has no
// surface cell. Counts, over the bricks the GPU gave corners, which the model would drop, by what
// their corners show (surface: must never be dropped), in double on the CPU.
// ---------------------------------------------------------------------------------------------

#define TM_LMAX  4
#define TM_SEPA  7                     // 1D derivative orders 0..6
#define TM_EXTRA 2                     // exact 1D terms beyond the remainder's order

typedef struct tm_ctx_t {
    double kap[TM_LMAX + 1][TM_SEPA][TM_LMAX + TM_SEPA];   // d^a [x^i E] = sum_m kap[i][a][m] alpha^((m-i+a)/2) x^m E
    int    nmi;                                             // multi-indices of order <= K-1
    int    mi[20][3];
    double mi_fact[20];
} tm_ctx_t;

static void tm_init(tm_ctx_t* t, int K) {
    memset(t, 0, sizeof(*t));
    for (int i = 0; i <= TM_LMAX; ++i) {
        t->kap[i][0][i] = 1.0;
        for (int a = 0; a + 1 < TM_SEPA; ++a) {
            for (int m = 0; m <= i + a + 1 && m < TM_LMAX + TM_SEPA; ++m) {
                double v = (m + 1 <= i + a && m + 1 < TM_LMAX + TM_SEPA) ? (m + 1) * t->kap[i][a][m + 1] : 0.0;
                if (m >= 1) v -= 2.0 * t->kap[i][a][m - 1];
                t->kap[i][a + 1][m] = v;
            }
        }
    }
    static const double fact[4] = {1, 1, 2, 6};
    int n = 0;
    for (int o = 0; o < K; ++o)
        for (int i = o; i >= 0; --i)
            for (int j = o - i; j >= 0; --j) {
                const int k = o - i - j;
                t->mi[n][0] = i; t->mi[n][1] = j; t->mi[n][2] = k;
                t->mi_fact[n] = fact[i] * fact[j] * fact[k];
                n++;
            }
    t->nmi = n;
}

// 1D: centre derivatives val[i][a] (a <= TM_SEPA - 2) of x^i exp(-alpha x^2) at xc, and sups sup[i][a]
// over [xc - h, xc + h] for a >= 3 (as cpg_sep_1d)
static void tm_sep_1d(const tm_ctx_t* t, int l, double alpha, double xc, double h, double val[TM_LMAX + 1][TM_SEPA], double sup[TM_LMAX + 1][TM_SEPA]) {
    double g[TM_LMAX + TM_SEPA][TM_SEPA];
    const int imax = l + TM_SEPA - 2;
    const double E = exp(-alpha * xc * xc);
    double xp = 1.0;
    for (int i = 0; i <= imax; ++i) { g[i][0] = xp * E; xp *= xc; }
    for (int a = 0; a < TM_SEPA - 2; ++a)
        for (int i = 0; i < imax - a; ++i) {
            double v = -2.0 * alpha * g[i + 1][a];
            if (i >= 1) v += i * g[i - 1][a];
            g[i][a + 1] = v;
        }
    for (int i = 0; i <= l; ++i) for (int a = 0; a < TM_SEPA - 1; ++a) val[i][a] = g[i][a];
    const double x0 = xc - h, x1 = xc + h, ax0 = fabs(x0), ax1 = fabs(x1);
    const double tlo = (x0 <= 0.0 && x1 >= 0.0) ? 0.0 : fmin(ax0, ax1);
    const double thi = fmax(ax0, ax1);
    const double elo = exp(-alpha * tlo * tlo), ehi = exp(-alpha * thi * thi);
    const int mmax = l + TM_SEPA - 1;
    double Sm[TM_LMAX + TM_SEPA + 1], plo = 1.0, phi = 1.0;
    for (int m = 0; m <= mmax; ++m) {
        const double t2 = m / (2.0 * alpha);
        if (t2 <= tlo * tlo)      Sm[m] = plo * elo;
        else if (t2 >= thi * thi) Sm[m] = phi * ehi;
        else                      Sm[m] = pow(t2, 0.5 * m) * exp(-0.5 * m);
        plo *= tlo;
        phi *= thi;
    }
    for (int i = 0; i <= l; ++i)
        for (int a = 3; a < TM_SEPA; ++a) {
            double acc = 0.0;
            for (int m = (i + a) & 1; m <= i + a; m += 2) {
                const double k = t->kap[i][a][m];
                if (k != 0.0) acc += fabs(k) * pow(alpha, (m - i + a) / 2) * Sm[m];
            }
            sup[i][a] = acc;
        }
}

// The shell's AOs at the centre c: Taylor coefficients V[ci][mi] (derivatives of order <= K - 1) and the
// remainder bound E[ci] of |phi - T_{K-1} phi| over the cube c +- h (separable, as cpg_shell_rem)
static void tm_shell(const tm_ctx_t* t, const iso_ao_shell_t* s, const double c[3], double h, int K, double* V, double* E) {
    const int P = K - 1 + TM_EXTRA;
    static const double inv_fact[TM_SEPA] = {1.0, 1.0, 1.0 / 2, 1.0 / 6, 1.0 / 24, 1.0 / 120, 1.0 / 720};
    for (int ci = 0; ci < s->ncart; ++ci) { E[ci] = 0.0; for (int m = 0; m < t->nmi; ++m) V[ci * 20 + m] = 0.0; }
    double val[3][TM_LMAX + 1][TM_SEPA], sup[3][TM_LMAX + 1][TM_SEPA];
    for (int q = 0; q < s->nprim; ++q) {
        const double al = s->alpha[q], cf = s->coef[q];
        for (int k = 0; k < 3; ++k) tm_sep_1d(t, s->l, al, c[k] - s->c[k], h, val[k], sup[k]);
        for (int ci = 0; ci < s->ncart; ++ci) {
            const int ii[3] = {s->ijk[ci][0], s->ijk[ci][1], s->ijk[ci][2]};
            const double w = cf * s->nrm[ci];
            for (int m = 0; m < t->nmi; ++m)
                V[ci * 20 + m] += w * val[0][ii[0]][t->mi[m][0]] * val[1][ii[1]][t->mi[m][1]] * val[2][ii[2]][t->mi[m][2]];
            // u_k[m]: |degree-m term| of axis k, the remainder at degree P + 1; sum over m0 + m1 + m2 >= K
            double u[3][TM_SEPA + 1];
            for (int k = 0; k < 3; ++k) {
                for (int m = 0; m <= P; ++m) u[k][m] = fabs(val[k][ii[k]][m]) * pow(h, m) * inv_fact[m];
                u[k][P + 1] = sup[k][ii[k]][P + 1] * pow(h, P + 1) * inv_fact[P + 1];
            }
            double b = 0.0;
            for (int m0 = 0; m0 <= P + 1; ++m0) for (int m1 = 0; m1 <= P + 1; ++m1) for (int m2 = 0; m2 <= P + 1; ++m2)
                if (m0 + m1 + m2 >= K) b += u[0][m0] * u[1][m1] * u[2][m2];
            E[ci] += fabs(w) * b;
        }
    }
}

UTEST(gto_iso_gpu_lib, taylor_brick_experiment) {
    if (!getenv("GTO_ISO_TM")) UTEST_SKIP("set GTO_ISO_TM=1 (EXPERIMENT)");
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    const char* files[] = {"amide.h5", "mol.h5", "tq.scf.results.h5"};
    const double h = getenv("GTO_ISO_TM_H") ? atof(getenv("GTO_ISO_TM_H")) : 0.2;
    const double iso = getenv("GTO_ISO_TM_ISO") ? atof(getenv("GTO_ISO_TM_ISO")) : 0.0025;
    for (int fi = 0; fi < 3; ++fi) {
        iso_dens_src_t s;
        if (!iso_dens_src_load(&s, files[fi])) { printf("  %s: not loaded\n", files[fi]); continue; }
        iso_dens_prod_t p;
        md_gto_iso_field_t* field = iso_gl_field(&s, ISO_D_SCF, &p);
        ASSERT_TRUE(field != NULL);
        const iso_density_t* d = field->f.dens;
        const int nao = d->num_ao;
        // D without the AO normalizations (the AO values below carry them)
        double* D = (double*)calloc((size_t)nao * nao, sizeof(double));
        for (int tt = 0; tt < d->num_terms; ++tt) {
            const iso_term_t* tm = &d->terms[tt];
            if (tm->b < 0) continue;
            const double w = tm->a == tm->b ? tm->w : 0.5 * tm->w;
            for (int i = 0; i < nao; ++i) {
                const double ca = d->C[(size_t)i * d->num_fn + tm->a], cb = d->C[(size_t)i * d->num_fn + tm->b];
                for (int j = 0; j < nao; ++j) {
                    const double da = d->C[(size_t)j * d->num_fn + tm->a], db = d->C[(size_t)j * d->num_fn + tm->b];
                    D[(size_t)i * nao + j] += tm->a == tm->b ? w * ca * da : w * (ca * db + cb * da);
                }
            }
        }
        // the GPU's bricks and corners
        const md_gto_iso_field_t* fl[1] = {field};
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, fl, 1, md_get_heap_allocator());
        ASSERT_TRUE(set != NULL);
        md_gto_iso_gpu_desc_t gd = {.cell_size = h, .project_iterations = 8, .relax_iterations = 3};
        gd.iso[0] = iso;
        isog_debug_t dbg = {0};
        isog_debug = &dbg;
        md_gto_iso_gpu_mesh_t gm;
        ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &gm));
        isog_debug = NULL;
        md_gto_iso_gpu_mesh_free(g.s, &gm);

        for (int K = 3; K <= 4; ++K) {
            tm_ctx_t t;
            tm_init(&t, K);
            const int nm = t.nmi;
            double* V = (double*)malloc(sizeof(double) * (size_t)nao * 20);
            double* E = (double*)malloc(sizeof(double) * (size_t)nao);
            double* Dv = (double*)malloc(sizeof(double) * (size_t)nao * 20);
            long cnt[3][2] = {{0}};          // [surface, inside, outside][kept, dropped by the model (box W)]
            long cntp[3] = {0};              // dropped with the remainder per point
            long bad = 0, outside_enc = 0;
            double rel_w = 0.0; long nrel = 0;
            for (uint32_t b = 0; b < dbg.num_bricks; ++b) {
                const uint32_t m = dbg.bricks[4 * b + 3];
                if (!(m & 1u)) continue;     // the + sheet of field 0
                const float* cv = dbg.corners + 125 * (size_t)dbg.slots[b];
                bool above = false, below = false;
                for (int k = 0; k < 125; ++k) { if (cv[k] - iso > 0.0) above = true; else below = true; }
                // surface: a cell with a sign change (corners straddle: some cell crosses)
                const int cls = (above && below) ? 0 : above ? 1 : 2;
                const double c[3] = {dbg.origin[0] + (dbg.bricks[4 * b] * 4.0 + 2.0) * h, dbg.origin[1] + (dbg.bricks[4 * b + 1] * 4.0 + 2.0) * h, dbg.origin[2] + (dbg.bricks[4 * b + 2] * 4.0 + 2.0) * h};
                const double hb = 2.0 * h;
                for (int sh = 0; sh < d->num_ao_shells; ++sh) tm_shell(&t, &d->ao_shells[sh], c, hb, K, V + (size_t)d->ao_shells[sh].ao * 20, E + d->ao_shells[sh].ao);
                // Dv = D V; DOT = V^T D V
                double DOT[20][20] = {{0}};
                for (int i = 0; i < nao; ++i) {
                    double acc[20] = {0};
                    const double* row = D + (size_t)i * nao;
                    for (int j = 0; j < nao; ++j) { const double dd = row[j]; if (dd == 0.0) continue; for (int a = 0; a < nm; ++a) acc[a] += dd * V[(size_t)j * 20 + a]; }
                    for (int a = 0; a < nm; ++a) Dv[(size_t)i * 20 + a] = acc[a];
                    for (int a = 0; a < nm; ++a) for (int bb = 0; bb < nm; ++bb) DOT[a][bb] += V[(size_t)i * 20 + a] * acc[bb];
                }
                double REE = 0.0, RW = 0.0;  // sum |D| E E; box: 2 sum E_mu W_mu
                for (int i = 0; i < nao; ++i) {
                    const double* row = D + (size_t)i * nao;
                    double s1 = 0.0;
                    for (int j = 0; j < nao; ++j) s1 += fabs(row[j]) * E[j];
                    REE += E[i] * s1;
                    double W = 0.0;
                    for (int a = 0; a < nm; ++a) {
                        const int o = t.mi[a][0] + t.mi[a][1] + t.mi[a][2];
                        W += fabs(Dv[(size_t)i * 20 + a]) * pow(hb, o) / t.mi_fact[a];
                    }
                    RW += 2.0 * E[i] * W;
                }
                bool drop_box = true, drop_pt = true;
                int side_box = 0, side_pt = 0;
                for (int k = 0; k < 125; ++k) {
                    const double dd[3] = {((k % 5) - 2) * h, (((k / 5) % 5) - 2) * h, ((k / 25) - 2) * h};
                    double mo[20];
                    for (int a = 0; a < nm; ++a) mo[a] = pow(dd[0], t.mi[a][0]) * pow(dd[1], t.mi[a][1]) * pow(dd[2], t.mi[a][2]) / t.mi_fact[a];
                    double P = 0.0;
                    for (int a = 0; a < nm; ++a) { double r = 0.0; for (int bb = 0; bb < nm; ++bb) r += DOT[a][bb] * mo[bb]; P += mo[a] * r; }
                    double Rp = REE;
                    for (int i = 0; i < nao; ++i) {
                        if (E[i] == 0.0) continue;
                        double w = 0.0;
                        for (int a = 0; a < nm; ++a) w += Dv[(size_t)i * 20 + a] * mo[a];
                        Rp += 2.0 * E[i] * fabs(w);
                    }
                    const double Rb = RW + REE;
                    // rigour: the corner (float) inside the enclosure
                    if (cv[k] < P - Rp - 1e-5 * fabs(P) - 1e-9 || cv[k] > P + Rp + 1e-5 * fabs(P) + 1e-9) outside_enc++;
                    const int sb = P - Rb > iso ? 1 : P + Rb < iso ? -1 : 0;
                    const int sp = P - Rp > iso ? 1 : P + Rp < iso ? -1 : 0;
                    if (sb == 0 || (side_box != 0 && sb != side_box)) drop_box = false;
                    if (sp == 0 || (side_pt != 0 && sp != side_pt)) drop_pt = false;
                    side_box = sb; side_pt = sp;
                    if (k == 62) { rel_w += Rb / fmax(fabs(P), 1e-30); nrel++; }
                }
                cnt[cls][drop_box ? 1 : 0]++;
                cntp[cls] += drop_pt;
                // inside bricks: the remainder by the shells' smallest exponent, against rho at the centre
                if (cls == 1 && getenv("GTO_ISO_TM_V") && K == 4 && DOT[0][0] < 6.0 * iso) {
                    static double part[6];
                    static long nb = 0;
                    static double sumP = 0, sumR = 0, sumPmin = 0;
                    double Pc = DOT[0][0];
                    for (int sh = 0; sh < d->num_ao_shells; ++sh) {
                        const iso_ao_shell_t* a = &d->ao_shells[sh];
                        double amin = 1e30; for (int q = 0; q < a->nprim; ++q) amin = fmin(amin, a->alpha[q]);
                        const int bin = amin < 0.2 ? 0 : amin < 0.5 ? 1 : amin < 1.0 ? 2 : amin < 3.0 ? 3 : amin < 10.0 ? 4 : 5;
                        for (int ci = 0; ci < a->ncart; ++ci) {
                            const int i = a->ao + ci;
                            double W = 0.0;
                            for (int aa = 0; aa < nm; ++aa) { const int o = t.mi[aa][0] + t.mi[aa][1] + t.mi[aa][2]; W += fabs(Dv[(size_t)i * 20 + aa]) * pow(hb, o) / t.mi_fact[aa]; }
                            part[bin] += 2.0 * E[i] * W / iso;
                        }
                    }
                    nb++; sumP += Pc / iso; sumR += (RW + REE) / iso;
                    if (nb % 100 == 0) printf("    inside bricks %ld: mean rho_c/iso %.2f, R/iso %.2f; R/iso by smallest exponent <0.2 %.2f <0.5 %.2f <1 %.2f <3 %.2f <10 %.2f >=10 %.2f\n",
                        nb, sumP / nb, sumR / nb, part[0] / nb, part[1] / nb, part[2] / nb, part[3] / nb, part[4] / nb, part[5] / nb);
                    (void)sumPmin;
                }
                if (cls == 0 && (drop_box || drop_pt)) bad++;
            }
            printf("  %-20s h %.2f iso %.4f K %d: bricks surface %ld, inside %ld (dropped %ld box, %ld per point), outside %ld (dropped %ld, %ld) | surface dropped %ld (must be 0), corners outside the enclosure %ld | mean R/|P| at the centre %.3f\n",
                files[fi], h, iso, K, cnt[0][0] + cnt[0][1], cnt[1][0] + cnt[1][1], cnt[1][1], cntp[1], cnt[2][0] + cnt[2][1], cnt[2][1], cntp[2], bad, outside_enc, nrel ? rel_w / nrel : 0.0);
            free(V); free(E); free(Dv);
        }
        md_gto_iso_gpu_set_destroy(g.s, set);
        free(dbg.bricks); free(dbg.slots); free(dbg.corners);
        free(D);
        md_gto_iso_field_destroy(field);
        iso_dens_prod_free(&p);
        iso_dens_src_free(&s);
    }
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// ---------------------------------------------------------------------------------------------
// EXPERIMENT (GTO_ISO_TM_MO=1): the same Taylor model for an orbital, psi = sum c_mu phi_mu: the
// polynomial sum c T exact, the remainder sum |c| E (one number per brick). A brick whose 125 points
// all lie in one band (above +iso, between, below -iso) has no surface cell of either sheet. Over the
// bricks the GPU's octree kept (they passed its bound), how many the model would drop besides.
// GTO_ISO_TM_FILES=a.h5,b.h5 picks the systems, GTO_ISO_TM_ISO the iso value (0.05).
// ---------------------------------------------------------------------------------------------

UTEST(gto_iso_gpu_lib, taylor_brick_mo_experiment) {
    if (!getenv("GTO_ISO_TM_MO")) UTEST_SKIP("set GTO_ISO_TM_MO=1 (EXPERIMENT)");
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    char flist[512];
    snprintf(flist, sizeof(flist), "%s", getenv("GTO_ISO_TM_FILES") ? getenv("GTO_ISO_TM_FILES") : "amide.h5,mol.h5,tq.scf.results.h5");
    const double h = getenv("GTO_ISO_TM_H") ? atof(getenv("GTO_ISO_TM_H")) : 0.2;
    const double iso = getenv("GTO_ISO_TM_ISO") ? atof(getenv("GTO_ISO_TM_ISO")) : 0.05;
    for (char* fname = strtok(flist, ","); fname; fname = strtok(NULL, ",")) {
        iso_dens_src_t s;
        if (!iso_dens_src_load(&s, fname)) { printf("  %s: not loaded\n", fname); continue; }
        for (int which = -1; which >= -2; --which) {
            iso_dens_prod_t p;
            md_gto_iso_field_t* field = iso_gl_field(&s, which, &p);
            ASSERT_TRUE(field != NULL);
            const size_t lumo = vlx_test_lumo_idx(&s.t, MD_STR_LIT("orbital/alpha/occupation"));
            const double* cmo = s.C + (which == -1 ? lumo - 1 : lumo) * s.num_ao;
            // the orbital as a one-term product field: its AO shells and coefficients in the density's
            // convention (the Taylor coefficients below carry the normalizations)
            const double one = 1.0;
            md_gto_iso_field_t* aux = md_gto_iso_field_create_products(&s.basis, s.xyz, 0, cmo, NULL, &one, 1, md_get_heap_allocator());
            ASSERT_TRUE(aux != NULL);
            const iso_density_t* d = aux->f.dens;
            const int nao = d->num_ao;
            const md_gto_iso_field_t* fl[1] = {field};
            md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, fl, 1, md_get_heap_allocator());
            ASSERT_TRUE(set != NULL);
            md_gto_iso_gpu_desc_t gd = {.cell_size = h, .project_iterations = 8, .relax_iterations = 3};
            gd.iso[0] = iso;
            isog_debug_t dbg = {0};
            isog_debug = &dbg;
            md_gto_iso_gpu_mesh_t gm;
            ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &gm));
            isog_debug = NULL;
            md_gto_iso_gpu_mesh_free(g.s, &gm);

            const bool hybrid = getenv("GTO_ISO_TM_HYBRID") != NULL;
            for (int K = 2; K <= 4; ++K) {
                tm_ctx_t t, tk[5];
                tm_init(&t, K);
                for (int k = 1; k <= K; ++k) tm_init(&tk[k], k);
                const int nm = t.nmi;
                double* V = (double*)malloc(sizeof(double) * (size_t)nao * 20);
                double* E = (double*)malloc(sizeof(double) * (size_t)nao);
                double* Vk = (double*)malloc(sizeof(double) * (size_t)nao * 20);
                double* Ek = (double*)malloc(sizeof(double) * (size_t)nao);
                long n_surf = 0, n_empty = 0, drop = 0, bad = 0, outside_enc = 0, reach = 0;
                long keep_hist[6] = {0};     // undropped empty bricks by max |psi| / iso over their corners
                double* rr = (double*)malloc(sizeof(double) * (dbg.num_bricks + 1));
                long nrr = 0;
                double rsum = 0.0;
                for (uint32_t b = 0; b < dbg.num_bricks; ++b) {
                    const uint32_t m = dbg.bricks[4 * b + 3];
                    if (!(m & 3u)) continue;
                    const float* cv = dbg.corners + 125 * (size_t)dbg.slots[b];
                    int band0 = 2, surf = 0;
                    for (int k = 0; k < 125; ++k) {
                        const int bd = cv[k] > iso ? 1 : cv[k] < -iso ? -1 : 0;
                        if (band0 == 2) band0 = bd; else if (bd != band0) surf = 1;
                    }
                    const double c[3] = {dbg.origin[0] + (dbg.bricks[4 * b] * 4.0 + 2.0) * h, dbg.origin[1] + (dbg.bricks[4 * b + 1] * 4.0 + 2.0) * h, dbg.origin[2] + (dbg.bricks[4 * b + 2] * 4.0 + 2.0) * h};
                    const double hb = 2.0 * h;
                    double T[20] = {0}, R = 0.0;
                    for (int sh = 0; sh < d->num_ao_shells; ++sh) {
                        const iso_ao_shell_t* a = &d->ao_shells[sh];
                        double dx = 0.0;     // the box's distance from the shell
                        for (int k = 0; k < 3; ++k) { const double e = fabs(c[k] - a->c[k]) - hb; if (e > 0.0) dx += e * e; }
                        if (dx > a->r2_cut) continue;
                        tm_shell(&t, a, c, hb, K, V + (size_t)a->ao * 20, E + a->ao);
                        if (hybrid) {
                            // per AO the order whose remainder is smallest (lower orders: the higher
                            // coefficients dropped, their terms inside the remainder)
                            for (int k = 1; k < K; ++k) {
                                tm_shell(&tk[k], a, c, hb, k, Vk + (size_t)a->ao * 20, Ek + a->ao);
                                for (int ci = 0; ci < a->ncart; ++ci) {
                                    const int i = a->ao + ci;
                                    if (Ek[i] < E[i]) {
                                        E[i] = Ek[i];
                                        for (int q = 0; q < nm; ++q) V[(size_t)i * 20 + q] = q < tk[k].nmi ? Vk[(size_t)i * 20 + q] : 0.0;
                                    }
                                }
                            }
                        }
                        for (int ci = 0; ci < a->ncart; ++ci) {
                            const double cc = d->C[(size_t)(a->ao + ci) * d->num_fn];
                            if (cc == 0.0) continue;
                            reach++;
                            for (int q = 0; q < nm; ++q) T[q] += cc * V[(size_t)(a->ao + ci) * 20 + q];
                            R += fabs(cc) * E[a->ao + ci];
                        }
                    }
                    rsum += R / iso;
                    bool dr = true;
                    int band = 2;
                    for (int k = 0; k < 125; ++k) {
                        const double dd[3] = {((k % 5) - 2) * h, (((k / 5) % 5) - 2) * h, ((k / 25) - 2) * h};
                        double P = 0.0;
                        for (int q = 0; q < nm; ++q) P += T[q] * pow(dd[0], t.mi[q][0]) * pow(dd[1], t.mi[q][1]) * pow(dd[2], t.mi[q][2]) / t.mi_fact[q];
                        if (cv[k] < P - R - 1e-5 * fabs(P) - 1e-9 || cv[k] > P + R + 1e-5 * fabs(P) + 1e-9) outside_enc++;
                        const int bd = P - R > iso ? 1 : (P + R < iso && P - R > -iso) ? 0 : P + R < -iso ? -1 : 2;
                        if (bd == 2 || (band != 2 && bd != band)) dr = false;
                        band = bd;
                    }
                    if (surf) { n_surf++; if (dr) bad++; }
                    else {
                        n_empty++;
                        if (dr) drop++;
                        else {
                            double mx = 0.0;
                            for (int k = 0; k < 125; ++k) mx = fmax(mx, fabs(cv[k]));
                            const double r = mx / iso;
                            keep_hist[r < 0.25 ? 0 : r < 0.5 ? 1 : r < 0.75 ? 2 : r < 1.0 ? 3 : r < 2.0 ? 4 : 5]++;
                        }
                    }
                    if (!surf) rr[nrr++] = R / iso;
                }
                // median R/iso over the empty bricks
                for (long i = 1; i < nrr; ++i) { double v = rr[i]; long j = i; while (j > 0 && rr[j - 1] > v) { rr[j] = rr[j - 1]; --j; } rr[j] = v; }
                const long nb = n_surf + n_empty;
                printf("  %-20s %s h %.2f iso %.3f K %d%s: bricks %ld, surface %ld, empty %ld, dropped %ld (%.0f%% of empty) | surface dropped %ld (must be 0), outside the enclosure %ld | AOs/brick %.0f, R/iso median %.3f\n",
                    fname, which == -1 ? "HOMO" : "LUMO", h, iso, K, hybrid ? " hybrid" : "", nb, n_surf, n_empty, drop, n_empty ? 100.0 * drop / n_empty : 0.0, bad, outside_enc, nb ? (double)reach / nb : 0.0, nrr ? rr[nrr / 2] : 0.0);
                printf("      kept empty bricks by max|psi|/iso: <0.25 %ld, <0.5 %ld, <0.75 %ld, <1 %ld, <2 %ld, >=2 %ld\n", keep_hist[0], keep_hist[1], keep_hist[2], keep_hist[3], keep_hist[4], keep_hist[5]);
                (void)rsum;
                free(V); free(E); free(Vk); free(Ek); free(rr);
            }
            md_gto_iso_gpu_set_destroy(g.s, set);
            free(dbg.bricks); free(dbg.slots); free(dbg.corners);
            md_gto_iso_field_destroy(aux);
            md_gto_iso_field_destroy(field);
            iso_dens_prod_free(&p);
        }
        iso_dens_src_free(&s);
    }
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// ---------------------------------------------------------------------------------------------
// TEST: the flood against the exact corners, over iso values up to where the
// pieces are atoms' small blobs: the meshes' vertex and triangle counts. The default (flood 1: SCF
// densities, marked as having their maxima at the atoms) must match exactly. With GTO_ISO_FLOOD_SWEEP=1
// also the flood forced on the attachment and detachment densities (flood 2), and without the atoms'
// bricks as seeds, for what they miss (reported only: twice the extractions, nothing asserted).
// Amide by default; GTO_ISO_FLOOD_SWEEP_FILES=h2o.h5,amide.h5,mol.h5 for more systems.
// ---------------------------------------------------------------------------------------------

UTEST(gto_iso_gpu_lib, flood_sweep) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    md_gto_iso_gpu_switches_t sw0;
    md_gto_iso_gpu_switches(&sw0);
    char flist[512];
    snprintf(flist, sizeof(flist), "%s", getenv("GTO_ISO_FLOOD_SWEEP_FILES") ? getenv("GTO_ISO_FLOOD_SWEEP_FILES") : "amide.h5");
    const double isos[] = {0.0025, 0.02, 0.1, 0.3, 1.0, 3.0};
    const int kinds[] = {ISO_D_SCF, ISO_D_ATTACH, ISO_D_DETACH};
    const char* kname[] = {"scf", "attach", "detach"};
    const bool forced = getenv("GTO_ISO_FLOOD_SWEEP") && getenv("GTO_ISO_FLOOD_SWEEP")[0] == '1';
    const int num_modes = forced ? 4 : 2;
    long worse_atoms = 0, worse_forced = 0, worse_plain = 0;
    for (char* fname = strtok(flist, ","); fname; fname = strtok(NULL, ",")) {
        iso_dens_src_t s;
        if (!iso_dens_src_load(&s, fname)) { printf("  %s: not loaded\n", fname); continue; }
        for (int ki = 0; ki < 3; ++ki) {
            if (kinds[ki] != ISO_D_SCF && s.num_nto == 0) continue;
            iso_dens_prod_t p;
            md_gto_iso_field_t* field = iso_gl_field(&s, kinds[ki], &p);
            ASSERT_TRUE(field != NULL);
            md_gto_iso_field_set_maxima_at_atoms(field, kinds[ki] == ISO_D_SCF);
            const md_gto_iso_field_t* fl[1] = {field};
            md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, fl, 1, md_get_heap_allocator());
            ASSERT_TRUE(set != NULL);
            for (int ii = 0; ii < (int)(sizeof(isos) / sizeof(isos[0])); ++ii) {
                uint32_t nv[4] = {0}, nt[4] = {0};
                for (int mode = 0; mode < num_modes; ++mode) {      // exact, the default, flood forced, forced without the atoms
                    md_gto_iso_gpu_switches_t sw = sw0;
                    sw.flood = mode == 0 ? 0 : mode == 1 ? 1 : 2;
                    md_gto_iso_gpu_switches_set(&sw);
                    isog_flood_atoms = mode == 3 ? 0 : 1;
                    md_gto_iso_gpu_desc_t gd = {.cell_size = 0.2, .project_iterations = 8, .relax_iterations = 3};
                    gd.iso[0] = isos[ii];
                    md_gto_iso_gpu_mesh_t gm;
                    ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &gm));
                    nv[mode] = gm.vertex_count;
                    nt[mode] = gm.index_count / 3;
                    md_gto_iso_gpu_mesh_free(g.s, &gm);
                }
                isog_flood_atoms = 1;
                const bool ok1 = nv[1] == nv[0] && nt[1] == nt[0], ok2 = nv[2] == nv[0] && nt[2] == nt[0], ok3 = nv[3] == nv[0] && nt[3] == nt[0];
                worse_atoms += !ok1;
                if (forced) {
                    worse_forced += !ok2;
                    worse_plain += !ok3;
                    printf("  %-14s %-6s iso %-7g exact %6u v %6u t | default %6u v%s | forced %6u v%s | forced, no atom seeds %6u v%s\n", fname, kname[ki], isos[ii],
                           nv[0], nt[0], nv[1], ok1 ? "" : " DIFFERS", nv[2], ok2 ? "" : " MISSED", nv[3], ok3 ? "" : " MISSED");
                } else {
                    printf("  %-14s %-6s iso %-7g exact %6u v %6u t | default %6u v%s\n", fname, kname[ki], isos[ii], nv[0], nt[0], nv[1], ok1 ? "" : " DIFFERS");
                }
            }
            md_gto_iso_gpu_set_destroy(g.s, set);
            md_gto_iso_field_destroy(field);
            iso_dens_prod_free(&p);
        }
        iso_dens_src_free(&s);
    }
    md_gto_iso_gpu_switches_set(&sw0);
    if (forced) printf("  cases where the default differs from the exact mesh: %ld; the flood forced: %ld, and without the atom seeds: %ld\n", worse_atoms, worse_forced, worse_plain);
    else        printf("  cases where the default differs from the exact mesh: %ld (GTO_ISO_FLOOD_SWEEP=1: the flood forced too)\n", worse_atoms);
    EXPECT_EQ(worse_atoms, 0);
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// ---------------------------------------------------------------------------------------------
// EXPERIMENT (GTO_ISO_FLOOD=1): corners from seeds and a flood instead of every candidate brick. The
// candidates (bricks the octree keeps) are sampled on a coarse lattice (stride 4: the brick corners;
// stride 2: 27 points a brick); a candidate whose samples straddle the iso value is a seed and is
// evaluated in full; then, round by round, a candidate across a face of an evaluated brick whose 25
// face points hold a sign change on a face edge is evaluated too, until none is added. Surface bricks
// never evaluated are missed (their cells would be missing from the mesh). Simulated on the GPU's own
// candidates and corner values, per sheet.
// ---------------------------------------------------------------------------------------------

typedef struct flood_stats_t {
    long cand, surface, seeds, evaluated, missed, missed_cells, rounds, coarse_points, eval_points, cand_points;
} flood_stats_t;

// The bricks' face neighbour index (or -1) through a hash of the coordinates
static void flood_sim(const isog_debug_t* dbg, double iso, int sheet, int stride, flood_stats_t* st) {
    memset(st, 0, sizeof(*st));
    const uint32_t nb = dbg->num_bricks;
    iso_map_t map;
    iso_map_init(&map, nb + 1);
    int32_t* idx = (int32_t*)malloc(sizeof(int32_t) * (nb + 1));
    uint32_t nc = 0;
    for (uint32_t b = 0; b < nb; ++b) {
        idx[b] = -1;
        if (!((dbg->bricks[4 * b + 3] >> sheet) & 1u)) continue;
        iso_map_put(&map, iso_key3((int)dbg->bricks[4 * b], (int)dbg->bricks[4 * b + 1], (int)dbg->bricks[4 * b + 2]), b);
        idx[b] = (int32_t)nc++;
    }
    const double sg = sheet == 0 ? 1.0 : -1.0;
#define FL_V(b, x, y, z) (sg * dbg->corners[125 * (size_t)dbg->slots[b] + (x) + 5 * (y) + 25 * (z)] - iso > 0.0)
    uint8_t* state = (uint8_t*)calloc(nb + 1, 1);     // 1 evaluated
    uint32_t* queue = (uint32_t*)malloc(sizeof(uint32_t) * (nb + 1));
    uint32_t qn = 0;
    for (uint32_t b = 0; b < nb; ++b) {
        if (idx[b] < 0) continue;
        st->cand++;
        // a surface brick: a cell with a sign change
        long cells = 0;
        for (int c = 0; c < 64; ++c) {
            const int x = c & 3, y = (c >> 2) & 3, z = c >> 4;
            int pos = 0;
            for (int k = 0; k < 8; ++k) pos += FL_V(b, x + (k & 1), y + ((k >> 1) & 1), z + ((k >> 2) & 1));
            cells += pos != 0 && pos != 8;
        }
        if (cells) st->surface++;
        // seed: the coarse samples straddle
        int pos = 0, n = 0;
        for (int z = 0; z <= 4; z += stride) for (int y = 0; y <= 4; y += stride) for (int x = 0; x <= 4; x += stride) { pos += FL_V(b, x, y, z); n++; }
        if (pos != 0 && pos != n) { state[b] = 1; queue[qn++] = b; st->seeds++; }
    }
    // flood by rounds
    uint32_t head = 0;
    while (head < qn) {
        const uint32_t end = qn;
        st->rounds++;
        for (; head < end; ++head) {
            const uint32_t b = queue[head];
            const int bx = (int)dbg->bricks[4 * b], by = (int)dbg->bricks[4 * b + 1], bz = (int)dbg->bricks[4 * b + 2];
            for (int f = 0; f < 6; ++f) {
                const int ax = f >> 1, side = f & 1;      // the face at coordinate 0 or 4 along axis ax
                const int u = (ax + 1) % 3, v = (ax + 2) % 3;
                bool change = false;
                for (int i = 0; i <= 4 && !change; ++i) for (int j = 0; j <= 4 && !change; ++j) {
                    int p[3]; p[ax] = side ? 4 : 0; p[u] = i; p[v] = j;
                    const bool s0 = FL_V(b, p[0], p[1], p[2]);
                    if (i < 4) { int q[3] = {p[0], p[1], p[2]}; q[u]++; if (FL_V(b, q[0], q[1], q[2]) != s0) change = true; }
                    if (j < 4) { int q[3] = {p[0], p[1], p[2]}; q[v]++; if (FL_V(b, q[0], q[1], q[2]) != s0) change = true; }
                }
                if (!change) continue;
                int nbc[3] = {bx, by, bz};
                nbc[ax] += side ? 1 : -1;
                uint32_t nbi;
                if (nbc[0] < 0 || nbc[1] < 0 || nbc[2] < 0) continue;
                if (!iso_map_get(&map, iso_key3(nbc[0], nbc[1], nbc[2]), &nbi) || idx[nbi] < 0 || state[nbi]) continue;
                state[nbi] = 1;
                queue[qn++] = nbi;
            }
        }
    }
    st->evaluated = qn;
    // lattice points: every candidate's (today) against the evaluated bricks' plus the coarse samples
    {
        iso_map_t pm;
        iso_map_init(&pm, 64 * (size_t)(nc + 1));
        long all = 0, ev = 0, co = 0;
        for (int pass = 0; pass < 3; ++pass) {
            iso_map_free(&pm);
            iso_map_init(&pm, 64 * (size_t)(nc + 1));
            long n = 0;
            for (uint32_t b = 0; b < nb; ++b) {
                if (idx[b] < 0 || (pass == 1 && !state[b])) continue;
                const int st_ = pass == 2 ? stride : 1;
                for (int z = 0; z <= 4; z += st_) for (int y = 0; y <= 4; y += st_) for (int x = 0; x <= 4; x += st_) {
                    const int gx = (int)dbg->bricks[4 * b] * 4 + x, gy = (int)dbg->bricks[4 * b + 1] * 4 + y, gz = (int)dbg->bricks[4 * b + 2] * 4 + z;
                    uint32_t v;
                    const uint64_t key = iso_key3(gx, gy, gz);
                    if (!iso_map_get(&pm, key, &v)) { iso_map_put(&pm, key, 1); n++; }
                }
            }
            if (pass == 0) all = n; else if (pass == 1) ev = n; else co = n;
        }
        iso_map_free(&pm);
        st->coarse_points = co;
        st->eval_points = ev;
        st->cand_points = all;
    }
    for (uint32_t b = 0; b < nb; ++b) {
        if (idx[b] < 0 || state[b]) continue;
        long cells = 0;
        for (int c = 0; c < 64; ++c) {
            const int x = c & 3, y = (c >> 2) & 3, z = c >> 4;
            int pos = 0;
            for (int k = 0; k < 8; ++k) pos += FL_V(b, x + (k & 1), y + ((k >> 1) & 1), z + ((k >> 2) & 1));
            cells += pos != 0 && pos != 8;
        }
        if (cells) { st->missed++; st->missed_cells += cells; }
    }
#undef FL_V
    free(state); free(queue); free(idx);
    iso_map_free(&map);
}

UTEST(gto_iso_gpu_lib, flood_experiment) {
    if (!getenv("GTO_ISO_FLOOD_SURVEY")) UTEST_SKIP("set GTO_ISO_FLOOD_SURVEY=1 (what a flood would miss, simulated on the host)");
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    typedef struct { const char* file; bool nto; } fl_file_t;
    static const fl_file_t files[] = {{"amide.h5", true}, {"mol.h5", true}, {"h2o.h5", true}, {"tq.scf.results.h5", false},
                                      {"acro-xps.h5", false}, {"meth.scf.results.h5", false}, {"myjob.scf.h5", false}};
    typedef struct { int kind; const char* name; double iso; } fl_case_t;
    static const fl_case_t cases[] = {
        {ISO_D_SCF, "density", 0.0025}, {ISO_D_SCF, "density", 0.02}, {ISO_D_SCF, "density", 0.1},
        {-1, "HOMO", 0.05}, {-1, "HOMO", 0.02}, {-2, "LUMO", 0.05}, {-2, "LUMO", 0.02},
        {ISO_D_DIFF, "difference", 0.004}, {ISO_D_DIFF, "difference", 0.001}, {ISO_D_TRANS, "transition", 0.004}, {ISO_D_TRANS, "transition", 0.001},
    };
    const char* hs = getenv("GTO_ISO_FLOOD_H");
    double hl[8]; int nh = iso_parse_list(hs ? hs : "0.2,0.12", hl, 8);
    long tot_missed[2] = {0}, tot_cases = 0;
    for (size_t fi = 0; fi < sizeof(files) / sizeof(files[0]); ++fi) {
        iso_dens_src_t s;
        if (!iso_dens_src_load_ex(&s, files[fi].file, files[fi].nto)) { printf("  %s: not loaded\n", files[fi].file); continue; }
        printf("  %s: %zu atoms, %zu AOs\n", files[fi].file, s.num_atoms, s.num_ao);
        for (size_t ci = 0; ci < sizeof(cases) / sizeof(cases[0]); ++ci) {
            const fl_case_t* fc = &cases[ci];
            if ((fc->kind == ISO_D_DIFF || fc->kind == ISO_D_TRANS) && !files[fi].nto) continue;
            iso_dens_prod_t p;
            md_gto_iso_field_t* field = NULL;
            if (fc->kind == -2) {
                memset(&p, 0, sizeof(p));
                const size_t lumo = vlx_test_lumo_idx((vlx_test_t*)&s.t, MD_STR_LIT("orbital/alpha/occupation"));
                field = md_gto_iso_field_create(&s.basis, s.xyz, 0, s.C + lumo * s.num_ao, md_get_heap_allocator());
            } else {
                field = iso_gl_field(&s, fc->kind, &p);
            }
            if (!field) continue;
            const md_gto_iso_field_t* fl[1] = {field};
            md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, fl, 1, md_get_heap_allocator());
            for (int hi = 0; hi < nh && set; ++hi) {
                md_gto_iso_gpu_desc_t gd = {.cell_size = hl[hi], .project_iterations = 8, .relax_iterations = 3};
                gd.iso[0] = fc->iso;
                isog_debug_t dbg = {0};
                isog_debug = &dbg;
                md_gto_iso_gpu_mesh_t gm;
                const bool ok = md_gto_iso_gpu_extract(g.s, set, &gd, &gm);
                isog_debug = NULL;
                if (ok) md_gto_iso_gpu_mesh_free(g.s, &gm);
                for (int sheet = 0; sheet < 2 && ok; ++sheet) {
                    for (int stride = 4; stride >= 2; stride -= 2) {
                        flood_stats_t st;
                        flood_sim(&dbg, fc->iso, sheet, stride, &st);
                        if (st.surface == 0 && st.cand == 0) continue;
                        printf("    %-10s iso %c%-6g h %.2f stride %d: candidates %5ld, surface %5ld | seeds %5ld, evaluated %5ld (%4.1f%%) in %ld rounds | points %4.1f%% (coarse %4.1f%%) | MISSED %ld bricks, %ld cells\n",
                               fc->name, sheet ? '-' : '+', fc->iso, hl[hi], stride, st.cand, st.surface, st.seeds, st.evaluated,
                               st.cand ? 100.0 * st.evaluated / st.cand : 0.0, st.rounds,
                               st.cand_points ? 100.0 * (st.eval_points + st.coarse_points) / st.cand_points : 0.0,
                               st.cand_points ? 100.0 * st.coarse_points / st.cand_points : 0.0, st.missed, st.missed_cells);
                        tot_missed[stride == 2] += st.missed;
                    }
                }
                tot_cases++;
                free(dbg.bricks); free(dbg.slots); free(dbg.corners);
            }
            if (set) md_gto_iso_gpu_set_destroy(g.s, set);
            md_gto_iso_field_destroy(field);
            iso_dens_prod_free(&p);
        }
        iso_dens_src_free(&s);
    }
    printf("  missed surface bricks over all cases: stride 4 %ld, stride 2 %ld (%ld extractions)\n", tot_missed[0], tot_missed[1], tot_cases);
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}


// A large system's total density, as viamd extracts its mesh: the field from the occupied orbitals, the GPU set and
// the extraction, each timed. GTO_ISO_LARGE=<file in test_data/vlx>
// (a protein: 1152 atoms, 9072 AOs); GTO_ISO_LARGE_H (default 0.4), GTO_ISO_LARGE_ISO (default 0.0025);
// GTO_ISO_LARGE_PROFILE=1 the extraction's steps (the profile's host statistics take seconds on such a system: its
// wall time is not the extraction's); GTO_ISO_LARGE_STAGES=1 the extraction by stage, and two more without the profile;
// GTO_ISO_LARGE_ORBITALS=n the density of n of the orbitals only (not the D form: the wide GEMM on a large system).
#include <md_qm.h>
// md_gto_iso_gpu_evaluate: the fields of a set at arbitrary points against md_gto_iso_field_evaluate in double,
// through every vertex evaluator (orbitals, the tiled and the wide GEMM, the D form), from the host and on the
// device at a mesh's own vertices
typedef struct iso_ev_err_t { double val, grad, fmax, gmax; } iso_ev_err_t;

static iso_ev_err_t iso_ev_compare(const md_gto_iso_field_t* f, const float* xyz, size_t stride, size_t n, const float* val, const float* grad, size_t gstride) {
    double* rv = (double*)malloc(sizeof(double) * n);
    double* rg = (double*)malloc(sizeof(double) * 3 * n);
    md_gto_iso_field_evaluate(f, xyz, n, stride, rv, rg);
    iso_ev_err_t e = {0};
    for (size_t i = 0; i < n; ++i) {
        e.fmax = fmax(e.fmax, fabs(rv[i]));
        e.val = fmax(e.val, val[i] == val[i] ? fabs((double)val[i] - rv[i]) : INFINITY);
        for (int c = 0; c < 3; ++c) {
            e.gmax = fmax(e.gmax, fabs(rg[3 * i + c]));
            if (grad) { const float gc = grad[gstride * i + c]; e.grad = fmax(e.grad, gc == gc ? fabs((double)gc - rg[3 * i + c]) : INFINITY); }
        }
    }
    free(rv); free(rg);
    return e;
}

UTEST(gto_iso_gpu_lib, evaluate_matches_cpu) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    printf("  revision %s\n", ISOG_REVISION);
    static const char* files[] = {"amide.h5", "mol.h5"};
    for (int fi = 0; fi < 2; ++fi) {
        iso_dens_src_t s;
        ASSERT_TRUE(iso_dens_src_load_ex(&s, files[fi], fi == 0));
        const size_t lumo = vlx_test_lumo_idx(&s.t, MD_STR_LIT("orbital/alpha/occupation"));
        // 0, 1: HOMO, LUMO; 2: SCF density (products); 3: attachment - detachment of state 1 (signed; with NTOs)
        enum { NF = 4 };
        md_gto_iso_field_t* fields[NF];
        iso_dens_prod_t p[NF];
        memset(p, 0, sizeof(p));
        fields[0] = md_gto_iso_field_create(&s.basis, s.xyz, 0, s.C + (lumo - 1) * s.num_ao, md_get_heap_allocator());
        fields[1] = md_gto_iso_field_create(&s.basis, s.xyz, 0, s.C + lumo * s.num_ao, md_get_heap_allocator());
        iso_dens_products(&p[2], &s, ISO_D_SCF);
        fields[2] = iso_dens_field(&s, &p[2]);
        iso_dens_products(&p[3], &s, ISO_D_DIFF);
        fields[3] = p[3].count ? iso_dens_field(&s, &p[3]) : NULL;
        for (int k = 0; k < 3; ++k) ASSERT_TRUE(fields[k] != NULL);

        // random points, a third near the atoms, in no particular order
        enum { N = 4000 };
        iso_rng_t rng = {0x5eed + (uint64_t)fi};
        double* pd = (double*)malloc(sizeof(double) * 3 * N);
        float* pts = (float*)malloc(sizeof(float) * 3 * N);
        iso_dens_points(pd, N, &s, &rng);
        for (int i = 0; i < 3 * N; ++i) pts[i] = (float)pd[i];
        float* val = (float*)malloc(sizeof(float) * (NF + 1) * N);        // NF fields and a repeat
        float* grad = (float*)malloc(sizeof(float) * 3 * (NF + 1) * N);

        typedef struct { const char* name; int fields[NF]; int nf; int dform; } ev_case_t;
        const ev_case_t cases[] = {
            {"orbitals",          {0, 1},       2, 0},
            {"scf density",       {2},          1, 0},
            {"mixed",             {0, 2, 3, 1}, 4, 0},
            {"densities, D form", {2, 3},       2, 1},
        };
        for (int ci = 0; ci < (int)(sizeof(cases) / sizeof(cases[0])); ++ci) {
            const ev_case_t* c = &cases[ci];
            const md_gto_iso_field_t* fl[NF];
            int nf = 0;
            for (int k = 0; k < c->nf; ++k) if (fields[c->fields[k]]) fl[nf++] = fields[c->fields[k]];
            const int saved_dform = isog_dform;
            isog_dform = c->dform;
            md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, fl, (uint32_t)nf, md_get_heap_allocator());
            ASSERT_TRUE(set != NULL);
            isog_args_t a;
            memset(&a, 0, sizeof(a));
            isog_args_set(&a, set);
            const isog_vkernel_t vk = isog_vertex_kernel(set, a.dform != 0u, false);
            // every field of the set, the last one twice (repeats are allowed)
            uint32_t which[NF + 1];
            for (int k = 0; k < nf; ++k) which[k] = (uint32_t)k;
            which[nf] = (uint32_t)(nf - 1);
            md_tick_t t0 = md_tick_now();
            const bool ok = md_gto_iso_gpu_evaluate(g.s, set, which, (uint32_t)nf + 1, pts, 0, N, val, grad);
            const double secs = md_tick_to_seconds(md_tick_now() - t0);
            EXPECT_TRUE(ok);
            if (ok) {
                for (int k = 0; k <= nf; ++k) {
                    const md_gto_iso_field_t* f = fl[which[k]];
                    const iso_ev_err_t e = iso_ev_compare(f, pts, 0, N, val + (size_t)k * N, grad + 3 * (size_t)k * N, 3);
                    printf("  %-9s %-18s %-24s field %d: max |f| %.2e, |df| %.1e (%.1e rel), max |grad| %.2e, |dgrad| %.1e (%.1e rel) | %.3f s\n",
                           files[fi], c->name, isog_kdesc[vk.k]().label, k, e.fmax, e.val, e.val / e.fmax, e.gmax, e.grad, e.grad / e.gmax, secs);
                    // float, and the AOs below the evaluation cutoff (1e-6) left out: relative and absolute parts
                    EXPECT_LT(e.val, 1.0e-5 * e.fmax + 1.0e-5);
                    EXPECT_LT(e.grad, 1.0e-5 * e.gmax + 1.0e-5);
                }
                // the repeated field: the same values
                EXPECT_EQ(0, memcmp(val + (size_t)(nf - 1) * N, val + (size_t)nf * N, sizeof(float) * N));
            }
            md_gto_iso_gpu_set_destroy(g.s, set);
            isog_dform = saved_dform;
        }

        // on the device: the SCF density at the vertices of the HOMO's mesh (stride 16), values only, then
        // values and gradients
        {
            const md_gto_iso_field_t* fl[2] = {fields[0], fields[2]};
            md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, fl, 2, md_get_heap_allocator());
            ASSERT_TRUE(set != NULL);
            md_gto_iso_gpu_desc_t gd = {.cell_size = 0.25, .project_iterations = 4, .relax_iterations = 2};
            gd.iso[0] = 0.05;
            gd.iso[1] = 0.02;
            md_gto_iso_gpu_mesh_t gm;
            ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &gm));
            const uint32_t v0 = gm.vertex_offset[0][0];
            const uint32_t nv = gm.vertex_count_of[0][0] + gm.vertex_count_of[0][1];   // the HOMO's two sheets
            ASSERT_GT(nv, 0u);
            md_gpu_mem_t d = md_gpu_malloc(g.s, MD_GPU_MEM_DEVICE, (sizeof(float) + sizeof(md_gpu_float4)) * nv + 16);
            md_gpu_mem_t h = md_gpu_malloc(g.s, MD_GPU_MEM_HOST_READ, (sizeof(float) + sizeof(md_gpu_float4)) * nv + 16);
            ASSERT_TRUE(d.gpu && h.gpu);
            md_gto_iso_gpu_eval_desc_t ed = {0};
            ed.xyz = gm.position + (md_gpu_addr_t)v0 * sizeof(md_gpu_float4);
            ed.xyz_stride = sizeof(md_gpu_float4);
            ed.num_xyz = nv;
            ed.num_fields = 1;
            ed.fields[0] = 1;
            ed.out_value = d.gpu;
            ed.out_failed = d.gpu + (sizeof(float) + sizeof(md_gpu_float4)) * nv;
            ASSERT_TRUE(md_gto_iso_gpu_evaluate_launch(g.s, set, &ed));
            md_gpu_copy(g.s, h.gpu, d.gpu, sizeof(float) * nv);
            md_gpu_copy(g.s, h.gpu + (sizeof(float) + sizeof(md_gpu_float4)) * nv, ed.out_failed, sizeof(uint32_t));
            md_gpu_stream_sync(g.s);
            float* only = (float*)malloc(sizeof(float) * nv);
            memcpy(only, h.cpu, sizeof(float) * nv);
            EXPECT_EQ(0u, *(const uint32_t*)((const char*)h.cpu + (sizeof(float) + sizeof(md_gpu_float4)) * nv));
            ed.out_gradient = d.gpu + sizeof(float) * nv;
            ASSERT_TRUE(md_gto_iso_gpu_evaluate_launch(g.s, set, &ed));
            md_gpu_copy(g.s, h.gpu, d.gpu, (sizeof(float) + sizeof(md_gpu_float4)) * nv);
            md_gpu_stream_sync(g.s);
            const float* hv = (const float*)h.cpu;
            const float* hg = (const float*)((const char*)h.cpu + sizeof(float) * nv);
            EXPECT_EQ(0, memcmp(only, hv, sizeof(float) * nv));
            for (uint32_t i = 0; i < nv; ++i) EXPECT_EQ(hv[i], hg[4 * i + 3]);
            float* pos = (float*)malloc(sizeof(float) * 4 * gm.vertex_count);
            ASSERT_TRUE(md_gto_iso_gpu_mesh_read_all(g.s, &gm, pos, NULL, NULL));
            const iso_ev_err_t e = iso_ev_compare(fields[2], pos + 4 * (size_t)v0, 4 * sizeof(float), nv, hv, hg, 4);
            printf("  %-9s scf density at %u HOMO vertices (device): max |f| %.2e, |df| %.1e (%.1e rel), |dgrad| %.1e (%.1e rel)\n",
                   files[fi], nv, e.fmax, e.val, e.val / e.fmax, e.grad, e.grad / e.gmax);
            EXPECT_LT(e.val, 1.0e-5 * e.fmax + 1.0e-5);
            EXPECT_LT(e.grad, 1.0e-5 * e.gmax + 1.0e-5);
            free(pos); free(only);
            md_gpu_free(g.s, d.gpu);
            md_gpu_free(g.s, h.gpu);
            md_gto_iso_gpu_mesh_free(g.s, &gm);
            md_gto_iso_gpu_set_destroy(g.s, set);
        }

        free(val); free(grad); free(pts); free(pd);
        for (int k = 0; k < NF; ++k) { if (fields[k]) md_gto_iso_field_destroy(fields[k]); iso_dens_prod_free(&p[k]); }
        iso_dens_src_free(&s);
    }
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// The evaluation as a job (md_gto_iso_gpu_evaluate_job_*): pieces of a few points (a piece target far below what
// one takes, so there are many), polled until done, the values bitwise those of the launch; the progress from 0 to
// 1. Points shuffled, then in Morton order (md_gto_iso_gpu_morton_order): the same values point by point, to the
// evaluation cutoff.
// A density's tiles given with its field (md_gto_iso_field_set_gpu_dmat), as viamd gives the host's tiles uploaded
// (md_gto_gpu_dmat_upload): a set reads them where they are, alone or beside another density, which it builds into
// their pattern, that too read where it is (the set holds the built tiles alone); either evaluates as from tiles of its
// own. Tiles made for a looser cutoff than the set's are not taken
UTEST(gto_iso_gpu_lib, given_tiles_are_taken) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    iso_dens_src_t s;
    ASSERT_TRUE(iso_dens_src_load(&s, "amide.h5"));
    iso_dens_prod_t ps, pd;
    iso_dens_products(&ps, &s, ISO_D_SCF);
    iso_dens_products(&pd, &s, ISO_D_DIFF);
    ASSERT_GT(pd.count, 0u);
    md_gto_iso_field_t* scf = iso_dens_field(&s, &ps);
    md_gto_iso_field_t* diff = iso_dens_field(&s, &pd);
    ASSERT_TRUE(scf && diff);

    // the SCF density's tiles on the host at the set's cutoff, a tighter one and a looser one; uploaded
    enum { NC = 3 };
    md_gto_dmat_t ht[NC];
    md_gto_gpu_dmat_t up[NC];
    const double cut[NC] = {1.0e-6, 1.0e-8, 1.0e-5};
    const int cut_exp[NC] = {6, 8, 5};
    for (int k = 0; k < NC; ++k) {
        ASSERT_TRUE(md_gto_dmat_init(&ht[k], &(md_gto_dmat_desc_t){ .basis = &s.basis, .atom_xyz = s.xyz, .cutoff = cut[k], .margin = 1.0 },
                                     md_get_heap_allocator()));
        ASSERT_TRUE(md_gto_dmat_build(&ht[k], ps.left, s.num_ao, 1, ps.w, ps.count, NULL));
        up[k] = md_gto_gpu_dmat_upload(g.s, &ht[k]);
        ASSERT_TRUE(up[k] != NULL);
    }
    md_gpu_stream_sync(g.s);

    enum { N = 2000 };
    iso_rng_t rng = {0x7a11e5};
    double* pd3 = (double*)malloc(sizeof(double) * 3 * N);
    float* pts = (float*)malloc(sizeof(float) * 3 * N);
    float* val = (float*)malloc(sizeof(float) * 2 * N);
    float* grad = (float*)malloc(sizeof(float) * 6 * N);
    iso_dens_points(pd3, N, &s, &rng);
    for (int i = 0; i < 3 * N; ++i) pts[i] = (float)pd3[i];
    const int saved_dform = isog_dform;
    isog_dform = 1;     // the values from the tiles, not the functions

    // alone (twice, as at two iso values): read where they are, no copy
    for (int k = 0; k < NC; ++k) {
        md_gto_iso_field_set_gpu_dmat(scf, up[k]);
        const md_gto_iso_field_t* fl[2] = {scf, scf};
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, fl, 2, md_get_heap_allocator());
        ASSERT_TRUE(set != NULL);
        md_gto_gpu_dmat_view_t v;
        md_gto_gpu_dmat_view(&v, up[k]);
        const bool taken = cut_exp[k] >= 6;
        EXPECT_EQ(taken, set->dmat_u[0] == v.tiles);
        EXPECT_EQ(taken, set->dm_map == v.map);
        EXPECT_EQ(taken, set->dm_store.gpu == 0 && set->dm_own == NULL);     // nothing of the set's own
        EXPECT_EQ(taken ? cut_exp[k] : 6, set->dm_eps_exp);
        ASSERT_TRUE(md_gto_iso_gpu_evaluate(g.s, set, (const uint32_t[]){0}, 1, pts, 0, N, val, grad));
        const iso_ev_err_t e = iso_ev_compare(scf, pts, 0, N, val, grad, 3);
        printf("  amide, the SCF density alone, its tiles %s (1e-%d): |df| %.1e rel, |dgrad| %.1e rel\n", taken ? "read as given" : "not taken",
               cut_exp[k], e.val / e.fmax, e.grad / e.gmax);
        EXPECT_LT(e.val, 1.0e-5 * e.fmax + 1.0e-5);
        EXPECT_LT(e.grad, 1.0e-5 * e.gmax + 1.0e-5);
        // and its meshes at two iso values: those of a set that builds its own tiles, but for float rounding
        md_gto_iso_field_set_gpu_dmat(scf, NULL);
        md_gto_iso_gpu_set_t* own = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, fl, 2, md_get_heap_allocator());
        md_gto_iso_field_set_gpu_dmat(scf, up[k]);
        ASSERT_TRUE(own != NULL);
        md_gto_iso_gpu_desc_t gd = {.cell_size = 0.25, .project_iterations = 4};
        gd.iso[0] = 0.02;
        gd.iso[1] = 0.2;
        md_gto_iso_gpu_mesh_t m0, m1;
        ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &m0));
        ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, own, &gd, &m1));
        for (int f = 0; f < 2; ++f) {
            const double a0 = m0.vertex_count_of[f][0], a1 = m1.vertex_count_of[f][0];
            EXPECT_GT(a0, 100.0);
            EXPECT_LT(fabs(a0 - a1), 0.01 * a1 + 2.0);
        }
        md_gto_iso_gpu_mesh_free(g.s, &m0);
        md_gto_iso_gpu_mesh_free(g.s, &m1);
        md_gto_iso_gpu_set_destroy(g.s, own);
        md_gto_iso_gpu_set_destroy(g.s, set);
    }
    // beside another density: read where they are, the other built into their pattern, which is read where it is
    for (int k = 0; k < NC; ++k) {
        md_gto_iso_field_set_gpu_dmat(scf, up[k]);
        const md_gto_iso_field_t* fl[2] = {scf, diff};
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, fl, 2, md_get_heap_allocator());
        ASSERT_TRUE(set != NULL);
        ASSERT_EQ(2u, set->num_dmat);
        const bool taken = cut_exp[k] >= 6;
        // taken: the SCF density's tiles and pattern the given ones, the difference density built in the set's builder
        // (no store beside it: one matrix built); not taken (made for 1e-5): a pattern of the set's own for its cutoff
        EXPECT_EQ(taken ? cut_exp[k] : 6, set->dm_eps_exp);
        md_gto_gpu_dmat_view_t v, vo;
        md_gto_gpu_dmat_view(&v, up[k]);
        ASSERT_TRUE(set->dm_own != NULL);
        md_gto_gpu_dmat_view(&vo, set->dm_own);
        EXPECT_EQ(taken, set->dmat_u[0] == v.tiles);
        EXPECT_EQ(taken, set->dm_map == v.map);
        EXPECT_TRUE(set->dm_map == vo.map);                 // the builder made like the given tiles shares their pattern
        EXPECT_TRUE(set->dmat_u[1] == vo.tiles);
        EXPECT_EQ(taken ? 0u : 1u, set->dm_store.gpu != 0 ? 1u : 0u);  // not taken: both built, the first stored
        ASSERT_TRUE(md_gto_iso_gpu_evaluate(g.s, set, (const uint32_t[]){0, 1}, 2, pts, 0, N, val, grad));
        for (int f = 0; f < 2; ++f) {
            const iso_ev_err_t e = iso_ev_compare(fl[f], pts, 0, N, val + (size_t)f * N, grad + 3 * (size_t)f * N, 3);
            printf("  amide, the SCF density's tiles %s (1e-%d), %s: max |f| %.2e, |df| %.1e (%.1e rel), max |grad| %.2e, |dgrad| %.1e\n",
                   taken ? "given" : "not taken", cut_exp[k], f == 0 ? "SCF density " : "difference density", e.fmax, e.val, e.val / e.fmax, e.gmax, e.grad);
            EXPECT_LT(e.val, 1.0e-5 * e.fmax + 1.0e-5);
            EXPECT_LT(e.grad, 1.0e-5 * e.gmax + 1.0e-5);
        }
        md_gto_iso_gpu_set_destroy(g.s, set);
    }
    isog_dform = saved_dform;

    free(pd3); free(pts); free(val); free(grad);
    for (int k = 0; k < NC; ++k) {
        md_gto_gpu_dmat_destroy(g.s, up[k]);
        md_gto_dmat_free(&ht[k]);
    }
    md_gto_iso_field_destroy(scf);
    md_gto_iso_field_destroy(diff);
    iso_dens_prod_free(&ps);
    iso_dens_prod_free(&pd);
    iso_dens_src_free(&s);
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// A density given as its tiles alone (md_gto_iso_field_create_dmat): no functions, so neither the host nor the device
// holds its products. On the CPU it evaluates from the tiles (to their cutoff: at 1e-10 the products' field's values,
// at 1e-6 within what the GPU's evaluation cutoff costs); the CPU's cache declines it. On the GPU only in the D form,
// from its tiles on the device, which it needs: read where they are alone; beside a density of products, which is built
// into their pattern; beside another density given as tiles in the same pattern, both read where they are; one in another pattern
// declined. Its values those of the products' field, and its meshes theirs but for the lattice: its surface box is
// bounded from |D| rather than from the functions, so the root differs.
UTEST(gto_iso_gpu_lib, density_as_tiles) {
    iso_dens_src_t s;
    ASSERT_TRUE(iso_dens_src_load(&s, "amide.h5"));
    iso_dens_prod_t ps, pd;
    iso_dens_products(&ps, &s, ISO_D_SCF);
    iso_dens_products(&pd, &s, ISO_D_DIFF);
    ASSERT_GT(pd.count, 0u);
    ASSERT_TRUE(ps.right == NULL && pd.right == NULL);
    md_gto_iso_field_t* scf = iso_dens_field(&s, &ps);
    md_gto_iso_field_t* diff = iso_dens_field(&s, &pd);
    ASSERT_TRUE(scf && diff);

    // tiles: the SCF density at 1e-6 and 1e-10, the difference density in the first's pattern, the SCF density at 1e-8
    // (another pattern)
    md_gto_dmat_t t6, t10, d6, t8;
    const md_gto_dmat_desc_t desc6 = { .basis = &s.basis, .atom_xyz = s.xyz, .cutoff = 1.0e-6, .margin = 1.0 };
    ASSERT_TRUE(md_gto_dmat_init(&t6, &desc6, md_get_heap_allocator()));
    ASSERT_TRUE(md_gto_dmat_init(&t10, &(md_gto_dmat_desc_t){ .basis = &s.basis, .atom_xyz = s.xyz, .cutoff = 1.0e-10, .margin = 1.0 }, md_get_heap_allocator()));
    ASSERT_TRUE(md_gto_dmat_init(&t8, &(md_gto_dmat_desc_t){ .basis = &s.basis, .atom_xyz = s.xyz, .cutoff = 1.0e-8, .margin = 1.0 }, md_get_heap_allocator()));
    ASSERT_TRUE(md_gto_dmat_init_like(&d6, &t6, md_get_heap_allocator()));
    ASSERT_TRUE(md_gto_dmat_build(&t6, ps.left, s.num_ao, 1, ps.w, ps.count, NULL));
    ASSERT_TRUE(md_gto_dmat_build(&t10, ps.left, s.num_ao, 1, ps.w, ps.count, NULL));
    ASSERT_TRUE(md_gto_dmat_build(&t8, ps.left, s.num_ao, 1, ps.w, ps.count, NULL));
    ASSERT_TRUE(md_gto_dmat_build(&d6, pd.left, s.num_ao, 1, pd.w, pd.count, NULL));
    // patterns: of a like init the same, of the same cutoff made again the same, of another cutoff not
    EXPECT_TRUE(md_gto_dmat_same_pattern(&t6, &d6));
    EXPECT_FALSE(md_gto_dmat_same_pattern(&t6, &t8));
    {
        md_gto_dmat_t again;
        ASSERT_TRUE(md_gto_dmat_init(&again, &desc6, md_get_heap_allocator()));
        EXPECT_TRUE(md_gto_dmat_same_pattern(&t6, &again));
        md_gto_dmat_free(&again);
    }
    md_gto_iso_field_t* f6  = md_gto_iso_field_create_dmat(&s.basis, s.xyz, 0, &t6, true, md_get_heap_allocator());
    md_gto_iso_field_t* f10 = md_gto_iso_field_create_dmat(&s.basis, s.xyz, 0, &t10, true, md_get_heap_allocator());
    md_gto_iso_field_t* f8  = md_gto_iso_field_create_dmat(&s.basis, s.xyz, 0, &t8, true, md_get_heap_allocator());
    md_gto_iso_field_t* fd  = md_gto_iso_field_create_dmat(&s.basis, s.xyz, 0, &d6, false, md_get_heap_allocator());
    ASSERT_TRUE(f6 && f10 && f8 && fd);
    md_gto_iso_field_info_t fi;
    md_gto_iso_field_info(&fi, f6);
    EXPECT_EQ((uint32_t)MD_GTO_ISO_FIELD_DENSITY, fi.kind);
    EXPECT_EQ(0u, fi.num_functions);
    EXPECT_EQ(0u, fi.num_terms);
    // of another basis's tiles, or where their pattern does not hold: none
    float* far = (float*)malloc(sizeof(float) * 3 * s.num_atoms);
    for (size_t i = 0; i < 3 * s.num_atoms; ++i) far[i] = s.xyz[i] + (i == 0 ? 2.0f : 0.0f);
    EXPECT_TRUE(md_gto_iso_field_create_dmat(&s.basis, far, 0, &t6, true, md_get_heap_allocator()) == NULL);
    free(far);
    // not a part of LOL
    EXPECT_TRUE(md_gto_iso_field_create_lol(f6, f6, NULL, NULL, 1.0e-6, md_get_heap_allocator()) == NULL);

    enum { N = 2000 };
    iso_rng_t rng = {0x7d6a7};
    double* pd3 = (double*)malloc(sizeof(double) * 3 * N);
    float* pts = (float*)malloc(sizeof(float) * 3 * N);
    float* val = (float*)malloc(sizeof(float) * 2 * N);
    float* grad = (float*)malloc(sizeof(float) * 6 * N);
    double* rv = (double*)malloc(sizeof(double) * N);
    double* rg = (double*)malloc(sizeof(double) * 3 * N);
    iso_dens_points(pd3, N, &s, &rng);
    for (int i = 0; i < 3 * N; ++i) pts[i] = (float)pd3[i];

    // on the CPU: the products' values from the tiles, to their cutoff
    {
        const md_gto_iso_field_t* tf[3] = { f10, f6, fd };
        const md_gto_iso_field_t* pf[3] = { scf, scf, diff };
        const double tol[3] = { 1.0e-9, 1.0e-5, 1.0e-5 };
        for (int k = 0; k < 3; ++k) {
            md_gto_iso_field_evaluate(tf[k], pts, N, 0, rv, rg);
            for (int i = 0; i < N; ++i) { val[i] = (float)rv[i]; for (int c = 0; c < 3; ++c) grad[3 * i + c] = (float)rg[3 * i + c]; }
            // in double, against the products' field in double
            double vmax = 0.0, gmax = 0.0, dv = 0.0, dg = 0.0;
            double* pv = (double*)malloc(sizeof(double) * N);
            double* pg = (double*)malloc(sizeof(double) * 3 * N);
            md_gto_iso_field_evaluate(pf[k], pts, N, 0, pv, pg);
            for (int i = 0; i < N; ++i) {
                vmax = fmax(vmax, fabs(pv[i]));
                dv = fmax(dv, fabs(pv[i] - rv[i]));
                for (int c = 0; c < 3; ++c) { gmax = fmax(gmax, fabs(pg[3 * i + c])); dg = fmax(dg, fabs(pg[3 * i + c] - rg[3 * i + c])); }
            }
            printf("  amide, %s from its tiles (1e-%d) on the CPU: max |f| %.2e, |df| %.1e (%.1e rel), |dgrad| %.1e (%.1e rel)\n",
                   k == 2 ? "difference density" : "SCF density", k == 0 ? 10 : 6, vmax, dv, dv / vmax, dg, dg / gmax);
            EXPECT_LT(dv, tol[k] * vmax + tol[k]);
            EXPECT_LT(dg, tol[k] * gmax + tol[k]);
            free(pv); free(pg);
        }
    }

    iso_gpu_t g;
    if (!iso_gpu_init(&g)) {
        iso_gpu_free(&g);
    } else {
        md_gto_iso_gpu_initialize(g.dev);
        md_gto_gpu_dmat_t u6 = md_gto_gpu_dmat_upload(g.s, &t6);
        md_gto_gpu_dmat_t ud = md_gto_gpu_dmat_upload(g.s, &d6);
        md_gto_gpu_dmat_t u8 = md_gto_gpu_dmat_upload(g.s, &t8);
        ASSERT_TRUE(u6 && ud && u8);
        md_gpu_stream_sync(g.s);

        // without its tiles on the device: no set
        {
            const md_gto_iso_field_t* fl[1] = { f6 };
            EXPECT_TRUE(md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, fl, 1, md_get_heap_allocator()) == NULL);
        }
        md_gto_iso_field_set_gpu_dmat(f6, u6);
        md_gto_iso_field_set_gpu_dmat(fd, ud);
        md_gto_iso_field_set_gpu_dmat(f8, u8);
        md_gto_iso_field_set_gpu_dmat(scf, u6);     // the products' set reads the same tiles, so the two differ only in their root
        md_gto_iso_field_set_maxima_at_atoms(f6, true);
        md_gto_iso_field_set_maxima_at_atoms(scf, true);
        const int saved_dform = isog_dform;
        isog_dform = 1;     // the products' set in the D form too

        // alone, at two iso values: read where they are, no functions
        {
            const md_gto_iso_field_t* fl[2] = { f6, f6 };
            md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, fl, 2, md_get_heap_allocator());
            ASSERT_TRUE(set != NULL);
            md_gto_gpu_dmat_view_t v;
            md_gto_gpu_dmat_view(&v, u6);
            EXPECT_TRUE(set->factorless);
            EXPECT_EQ(0u, set->num_fn);
            EXPECT_TRUE(set->dmat_u[0] == v.tiles);
            EXPECT_TRUE(set->dm_map == v.map);
            EXPECT_TRUE(set->dm_own == NULL && set->dm_store.gpu == 0);
            ASSERT_TRUE(md_gto_iso_gpu_evaluate(g.s, set, (const uint32_t[]){0}, 1, pts, 0, N, val, grad));
            const iso_ev_err_t e = iso_ev_compare(scf, pts, 0, N, val, grad, 3);
            printf("  amide, the SCF density as its tiles alone (device): |df| %.1e rel, |dgrad| %.1e rel\n", e.val / e.fmax, e.grad / e.gmax);
            EXPECT_LT(e.val, 1.0e-5 * e.fmax + 1.0e-5);
            EXPECT_LT(e.grad, 1.0e-5 * e.gmax + 1.0e-5);
            // its meshes against the products' (the same tiles on the device): the same surfaces, on another lattice
            const md_gto_iso_field_t* pl[2] = { scf, scf };
            md_gto_iso_gpu_set_t* ps_set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, pl, 2, md_get_heap_allocator());
            ASSERT_TRUE(ps_set != NULL);
            md_gto_iso_gpu_desc_t gd = {.cell_size = 0.25, .project_iterations = 4};
            gd.iso[0] = 0.002;
            gd.iso[1] = 0.2;
            md_gto_iso_gpu_mesh_t m0, m1;
            ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &m0));
            ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, ps_set, &gd, &m1));
            for (int f = 0; f < 2; ++f) {
                const double a0 = m0.vertex_count_of[f][0], a1 = m1.vertex_count_of[f][0];
                printf("  amide, SCF density at %g: %.0f vertices from its tiles, %.0f from its products\n", gd.iso[f], a0, a1);
                EXPECT_GT(a0, 100.0);
                EXPECT_LT(fabs(a0 - a1), 0.01 * a1 + 2.0);
                EXPECT_EQ(0u, m0.vertex_count_of[f][1]);    // no negative sheet
            }
            // the vertices on the surface
            float* pos = (float*)malloc(sizeof(float) * 4 * m0.vertex_count);
            ASSERT_TRUE(md_gto_iso_gpu_mesh_read_all(g.s, &m0, pos, NULL, NULL));
            for (int f = 0; f < 2; ++f) {
                const uint32_t v0 = m0.vertex_offset[f][0], nv = m0.vertex_count_of[f][0];
                double worst = 0.0;
                for (uint32_t i = 0; i < nv; i += 7) {
                    double r;
                    md_gto_iso_field_evaluate(scf, pos + 4 * (size_t)(v0 + i), 1, 0, &r, NULL);
                    worst = fmax(worst, fabs(r - gd.iso[f]) / gd.iso[f]);
                }
                EXPECT_LT(worst, 1.0e-2);
            }
            free(pos);
            md_gto_iso_gpu_mesh_free(g.s, &m0);
            md_gto_iso_gpu_mesh_free(g.s, &m1);
            md_gto_iso_gpu_set_destroy(g.s, ps_set);
            md_gto_iso_gpu_set_destroy(g.s, set);
        }
        // beside a density of products: that one built into their pattern; beside another given as tiles in the same
        // pattern: both read where they are, the set holding none
        {
            const md_gto_iso_field_t* sets[2][2] = { { f6, diff }, { f6, fd } };
            for (int k = 0; k < 2; ++k) {
                md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, sets[k], 2, md_get_heap_allocator());
                ASSERT_TRUE(set != NULL);
                EXPECT_EQ(2u, set->num_dmat);
                EXPECT_EQ(0u, set->num_fn);
                md_gto_gpu_dmat_view_t v6, vk;
                md_gto_gpu_dmat_view(&v6, u6);
                EXPECT_TRUE(set->dmat_u[0] == v6.tiles);
                EXPECT_TRUE(set->dm_map == v6.map);
                if (k == 1) {
                    md_gto_gpu_dmat_view(&vk, ud);
                    EXPECT_TRUE(set->dmat_u[1] == vk.tiles);
                    EXPECT_TRUE(set->dm_own == NULL);
                } else {
                    ASSERT_TRUE(set->dm_own != NULL);
                    md_gto_gpu_dmat_view(&vk, set->dm_own);
                    EXPECT_TRUE(set->dmat_u[1] == vk.tiles);
                    EXPECT_TRUE(vk.map == v6.map);      // made like the given tiles: their pattern, not a copy
                }
                ASSERT_TRUE(md_gto_iso_gpu_evaluate(g.s, set, (const uint32_t[]){0, 1}, 2, pts, 0, N, val, grad));
                for (int f = 0; f < 2; ++f) {
                    const iso_ev_err_t e = iso_ev_compare(f == 0 ? scf : diff, pts, 0, N, val + (size_t)f * N, grad + 3 * (size_t)f * N, 3);
                    printf("  amide, the SCF density as tiles beside the difference density %s, field %d: |df| %.1e rel, |dgrad| %.1e rel\n",
                           k == 0 ? "of products" : "as tiles", f, e.val / e.fmax, e.grad / e.gmax);
                    EXPECT_LT(e.val, 1.0e-5 * e.fmax + 1.0e-5);
                    EXPECT_LT(e.grad, 1.0e-5 * e.gmax + 1.0e-5);
                }
                md_gto_iso_gpu_set_destroy(g.s, set);
            }
        }
        // beside one given as tiles in another pattern: no set
        {
            const md_gto_iso_field_t* fl[2] = { f6, f8 };
            EXPECT_TRUE(md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, fl, 2, md_get_heap_allocator()) == NULL);
        }
        isog_dform = saved_dform;
        md_gto_iso_field_set_gpu_dmat(scf, NULL);
        md_gto_gpu_dmat_destroy(g.s, u6);
        md_gto_gpu_dmat_destroy(g.s, ud);
        md_gto_gpu_dmat_destroy(g.s, u8);
        md_gto_iso_gpu_shutdown();
        iso_gpu_free(&g);
    }

    free(pd3); free(pts); free(val); free(grad); free(rv); free(rg);
    md_gto_iso_field_destroy(f6);
    md_gto_iso_field_destroy(f10);
    md_gto_iso_field_destroy(f8);
    md_gto_iso_field_destroy(fd);
    md_gto_iso_field_destroy(scf);
    md_gto_iso_field_destroy(diff);
    md_gto_dmat_free(&t6);
    md_gto_dmat_free(&t10);
    md_gto_dmat_free(&t8);
    md_gto_dmat_free(&d6);
    iso_dens_prod_free(&ps);
    iso_dens_prod_free(&pd);
    iso_dens_src_free(&s);
}

// The D form past 65535 AOs: amide's SCF density in N copies on a lattice 24 bohr apart (66k AOs, 30k shells), its
// tiles filled from amide's matrix, copy by copy (pairs across copies zero). The AO indices of the far copies take the
// local lists' and the tiles' map past 16 bits. On the GPU: a set of it (the D form only), its values at the last
// copy's points those of amide's density at the same points of amide; its mesh N times amide's alone (the copies one
// lattice step apart: the same cells around each).
// LOL and ELF of densities given as their tiles (md_gto_iso_field_create_lol, _elf with tau NULL): on the CPU their
// values those of the products' composites, to the tiles' cutoff; on the GPU in the D form (the parts by
// iso_dloc_corners and iso_dloc_vertices), meshes closed, of as many vertices as the products' composite's within
// what the cutoff moves, and on its surface. Closed shells (the total), and two spins (alpha twice, as
// composite_matches_cpu takes them).
UTEST(gto_iso_gpu_lib, composite_of_tiles) {
    typedef struct { const char* file; int elf; double h, iso; bool open; } ccase_t;
    static const ccase_t cases[] = {
        {"h2o.h5",   0, 0.2,  0.6, false},
        {"amide.h5", 0, 0.25, 0.6, false},
        {"h2o.h5",   1, 0.2,  0.8, false},
        {"amide.h5", 1, 0.25, 0.8, false},
        {"h2o.h5",   0, 0.2,  0.6, true},
        {"h2o.h5",   1, 0.2,  0.8, true},
    };
    iso_gpu_t g;
    const bool gpu = iso_gpu_init(&g);
    if (gpu) md_gto_iso_gpu_initialize(g.dev);
    md_allocator_i* heap = md_get_heap_allocator();
    for (int ci = 0; ci < (int)(sizeof(cases) / sizeof(cases[0])); ++ci) {
        const ccase_t* c = &cases[ci];
        iso_lol_src_t l;
        ASSERT_TRUE(iso_lol_src_load_ex(&l, c->file, 1e-6, c->open));
        md_gto_iso_field_t* ref = c->elf ? l.elf : l.lol;
        const md_str_t path = c->open ? MD_STR_LIT("orbital/alpha/density") : MD_STR_LIT("orbital/total/density");
        double *rr = NULL, *rw = NULL;
        size_t rna = 0;
        const size_t rn = md_qm_density_orbitals(&rr, &rw, &rna, &l.s.t.sys, path, heap);
        ASSERT_TRUE(rn > 0);
        const double cut[2] = { 1.0e-6, 1.0e-10 };
        for (int ki = 0; ki < 2; ++ki) {
            md_gto_dmat_t t[2];
            const int ns = c->open ? 2 : 1;
            md_gto_iso_field_t* rho[2] = {NULL, NULL};
            for (int sp = 0; sp < ns; ++sp) {
                ASSERT_TRUE(md_gto_dmat_init(&t[sp], &(md_gto_dmat_desc_t){ .basis = &l.s.basis, .atom_xyz = l.s.xyz, .cutoff = cut[ki], .margin = 1.0 }, heap));
                ASSERT_TRUE(md_gto_dmat_build(&t[sp], rr, rna, 1, rw, rn, NULL));
                rho[sp] = md_gto_iso_field_create_dmat(&l.s.basis, l.s.xyz, 0, &t[sp], true, heap);
                ASSERT_TRUE(rho[sp] != NULL);
            }
            md_gto_gpu_dmat_t up[2] = {NULL, NULL};
            if (gpu) {
                for (int sp = 0; sp < ns; ++sp) { up[sp] = md_gto_gpu_dmat_upload(g.s, &t[sp]); md_gto_iso_field_set_gpu_dmat(rho[sp], up[sp]); }
                md_gpu_stream_sync(g.s);
            }
            md_gto_iso_field_t* comp = c->elf ? md_gto_iso_field_create_elf(rho[0], NULL, rho[1], NULL, 1e-6, MD_QM_ELF_D_MIN, heap)
                                              : md_gto_iso_field_create_lol(rho[0], NULL, rho[1], NULL, 1e-6, heap);
            ASSERT_TRUE(comp != NULL);
            EXPECT_TRUE(md_gto_iso_cache_create(comp, &(md_gto_iso_cache_desc_t){.cell_size = c->h, .iso_min = c->iso}, heap) == NULL);

            // on the CPU, at points around the molecule
            enum { M = 400 };
            iso_rng_t rng = {0xe1f + (uint64_t)ci};
            double* pd3 = (double*)malloc(sizeof(double) * 3 * M);
            float* pts = (float*)malloc(sizeof(float) * 3 * M);
            iso_dens_points(pd3, M, &l.s, &rng);
            for (int i = 0; i < 3 * M; ++i) pts[i] = (float)pd3[i];
            double* va = (double*)malloc(sizeof(double) * M);
            double* vb = (double*)malloc(sizeof(double) * M);
            md_gto_iso_field_evaluate(comp, pts, M, 0, va, NULL);
            md_gto_iso_field_evaluate(ref, pts, M, 0, vb, NULL);
            double dmax = 0.0;
            for (int i = 0; i < M; ++i) dmax = fmax(dmax, fabs(va[i] - vb[i]));
            printf("  %-9s %s%s tiles 1e-%d: CPU max |tiles - products| %.1e\n", c->file, c->elf ? "ELF" : "LOL", c->open ? " (2 spins)" : "", ki ? 10 : 6, dmax);
            EXPECT_LT(dmax, ki ? 1.0e-5 : 2.0e-3);

            if (gpu) {
                const md_gto_iso_field_t* fl[1] = {comp};
                md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, NULL, NULL, 0, fl, 1, heap);
                ASSERT_TRUE(set != NULL);
                EXPECT_TRUE(set->factorless);
                EXPECT_EQ((uint32_t)ns, set->num_dmat);
                const md_gto_iso_field_t* rl[1] = {ref};
                md_gto_iso_gpu_set_t* rset = md_gto_iso_gpu_set_create(g.s, NULL, NULL, 0, rl, 1, heap);
                ASSERT_TRUE(rset != NULL);
                md_gto_iso_gpu_desc_t gd = {.cell_size = c->h, .project_iterations = 8, .relax_iterations = 3};
                gd.iso[0] = c->iso;
                md_gto_iso_gpu_mesh_t gm, rm;
                ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &gm));
                ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, rset, &gd, &rm));
                md_gto_iso_mesh_t hm;
                ASSERT_TRUE(md_gto_iso_gpu_mesh_read(g.s, &gm, 0, &hm, heap));
                // its vertices on the products' surface
                double worst = 0.0, mean = 0.0;
                const uint32_t nv = hm.sheet_vertex_count[0];
                double* fv = (double*)malloc(sizeof(double) * (nv + 1));
                md_gto_iso_field_evaluate(ref, hm.position + 3 * (size_t)hm.sheet_vertex_offset[0], nv, 0, fv, NULL);
                for (uint32_t i = 0; i < nv; ++i) { worst = fmax(worst, fabs(fv[i] - c->iso)); mean += fabs(fv[i] - c->iso); }
                mean /= nv ? nv : 1;
                // the products' own GPU mesh, as projected by their parts' analytic gradients
                md_gto_iso_mesh_t hr;
                ASSERT_TRUE(md_gto_iso_gpu_mesh_read(g.s, &rm, 0, &hr, heap));
                double rworst = 0.0, rmean = 0.0;
                const uint32_t rnv = hr.sheet_vertex_count[0];
                double* rv = (double*)malloc(sizeof(double) * (rnv + 1));
                md_gto_iso_field_evaluate(ref, hr.position + 3 * (size_t)hr.sheet_vertex_offset[0], rnv, 0, rv, NULL);
                for (uint32_t i = 0; i < rnv; ++i) { rworst = fmax(rworst, fabs(rv[i] - c->iso)); rmean += fabs(rv[i] - c->iso); }
                rmean /= rnv ? rnv : 1;
                free(rv);
                md_gto_iso_mesh_free(&hr);
                printf("     GPU: %u vertices (products %u), open edges %u, negative sheet %u | |f - iso| at them, by the products: mean %.1e, max %.1e "
                       "(the products' mesh: mean %.1e, max %.1e)\n", nv, rm.vertex_count_of[0][0], gm.open_edges, hm.sheet_vertex_count[1], mean, worst, rmean, rworst);
                EXPECT_EQ(0u, gm.open_edges);
                EXPECT_EQ(0u, hm.sheet_vertex_count[1]);
                EXPECT_GT(nv, 100u);
                EXPECT_LT(fabs((double)nv - (double)rm.vertex_count_of[0][0]), (ki ? 0.01 : 0.03) * rm.vertex_count_of[0][0] + 8.0);
                // as close to the surface as the products' mesh, but for what the cutoff moves the surface
                EXPECT_LT(mean, 1.5 * rmean + (ki ? 1.0e-5 : 5.0e-4));
                EXPECT_LT(worst, 1.5 * rworst + (ki ? 1.0e-4 : 5.0e-3));
                free(fv);
                md_gto_iso_mesh_free(&hm);
                md_gto_iso_gpu_mesh_free(g.s, &gm);
                md_gto_iso_gpu_mesh_free(g.s, &rm);
                md_gto_iso_gpu_set_destroy(g.s, set);
                md_gto_iso_gpu_set_destroy(g.s, rset);
            }
            free(pd3); free(pts); free(va); free(vb);
            md_gto_iso_field_destroy(comp);    // and its densities
            for (int sp = 0; sp < ns; ++sp) {
                if (up[sp]) md_gto_gpu_dmat_destroy(g.s, up[sp]);
                md_gto_dmat_free(&t[sp]);
            }
        }
        md_free(heap, rr, sizeof(double) * rn * rna);
        md_free(heap, rw, sizeof(double) * rn);
        iso_lol_src_free(&l);
    }
    if (gpu) md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// LOL and ELF of tiles with their corners decided by the model where it can (md_gto_iso_gpu_switches_t.corner_model)
// against every corner evaluated: each corner on the same side of the iso value (but for those the evaluation's own error
// of it decides), so the same cells; the meshes closed, with as many triangles, and as close to the surface. And that
// the model decides most of them.
UTEST(gto_iso_gpu_lib, corner_model_matches) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    md_allocator_i* heap = md_get_heap_allocator();
    md_gto_iso_gpu_switches_t sw0;
    md_gto_iso_gpu_switches(&sw0);
    typedef struct { const char* file; int elf; double h, iso; bool open; } ccase_t;
    static const ccase_t cases[] = {
        {"h2o.h5",   0, 0.2,  0.6, false}, {"h2o.h5",   1, 0.2,  0.8, false},
        {"h2o.h5",   0, 0.2,  0.6, true},  {"h2o.h5",   1, 0.2,  0.8, true},
        {"amide.h5", 0, 0.2,  0.5, false}, {"amide.h5", 1, 0.2,  0.8, false},
        {"amide.h5", 0, 0.3,  0.5, false}, {"amide.h5", 1, 0.3,  0.6, false},
    };
    for (size_t ci = 0; ci < sizeof(cases) / sizeof(cases[0]); ++ci) {
        const ccase_t* c = &cases[ci];
        iso_lol_src_t l;
        ASSERT_TRUE(iso_lol_src_load_ex(&l, c->file, 1e-6, c->open));
        const md_gto_iso_field_t* ref = c->elf ? l.elf : l.lol;
        const md_str_t path = c->open ? MD_STR_LIT("orbital/alpha/density") : MD_STR_LIT("orbital/total/density");
        double *rr = NULL, *rw = NULL;
        size_t rna = 0;
        const size_t rn = md_qm_density_orbitals(&rr, &rw, &rna, &l.s.t.sys, path, heap);
        const int ns = c->open ? 2 : 1;
        md_gto_dmat_t t[2];
        md_gto_gpu_dmat_t up[2] = {NULL, NULL};
        md_gto_iso_field_t* rho[2] = {NULL, NULL};
        for (int sp = 0; sp < ns; ++sp) {
            ASSERT_TRUE(md_gto_dmat_init(&t[sp], &(md_gto_dmat_desc_t){ .basis = &l.s.basis, .atom_xyz = l.s.xyz, .cutoff = 1.0e-6, .margin = 1.0 }, heap));
            ASSERT_TRUE(md_gto_dmat_build(&t[sp], rr, rna, 1, rw, rn, NULL));
            rho[sp] = md_gto_iso_field_create_dmat(&l.s.basis, l.s.xyz, 0, &t[sp], true, heap);
            up[sp] = md_gto_gpu_dmat_upload(g.s, &t[sp]);
            md_gto_iso_field_set_gpu_dmat(rho[sp], up[sp]);
        }
        md_gpu_stream_sync(g.s);
        md_gto_iso_field_t* comp = c->elf ? md_gto_iso_field_create_elf(rho[0], NULL, rho[1], NULL, 1e-6, MD_QM_ELF_D_MIN, heap)
                                          : md_gto_iso_field_create_lol(rho[0], NULL, rho[1], NULL, 1e-6, heap);
        ASSERT_TRUE(comp != NULL);
        const md_gto_iso_field_t* fl[1] = {comp};
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, NULL, NULL, 0, fl, 1, heap);
        ASSERT_TRUE(set != NULL);
        md_gto_iso_gpu_desc_t gd = {.cell_size = c->h, .project_iterations = 8, .relax_iterations = 3};
        gd.iso[0] = c->iso;
        isog_debug_t dbg[2] = {0};
        uint64_t points[2] = {0};
        uint32_t nv[2] = {0}, ni[2] = {0}, open_edges[2] = {0};
        double worst[2] = {0}, mean[2] = {0};
        for (int m = 0; m < 2; ++m) {
            md_gto_iso_gpu_switches_t sw = sw0;
            sw.corner_model = m == 1;
            md_gto_iso_gpu_switches_set(&sw);
            md_gto_iso_gpu_profile_t* prof = (md_gto_iso_gpu_profile_t*)calloc(1, sizeof(md_gto_iso_gpu_profile_t));
            md_gto_iso_gpu_profile_set(prof);
            isog_debug = &dbg[m];
            md_gto_iso_gpu_mesh_t gm;
            const bool ok = md_gto_iso_gpu_extract(g.s, set, &gd, &gm);
            isog_debug = NULL;
            md_gto_iso_gpu_profile_set(NULL);
            points[m] = prof->corner_points;
            free(prof);
            ASSERT_TRUE(ok);
            open_edges[m] = gm.open_edges;
            md_gto_iso_mesh_t hm;
            ASSERT_TRUE(md_gto_iso_gpu_mesh_read(g.s, &gm, 0, &hm, heap));
            nv[m] = hm.sheet_vertex_count[0];
            ni[m] = hm.sheet_index_count[0];
            double* fv = (double*)malloc(sizeof(double) * (nv[m] + 1));
            md_gto_iso_field_evaluate(ref, hm.position + 3 * (size_t)hm.sheet_vertex_offset[0], nv[m], 0, fv, NULL);
            for (uint32_t i = 0; i < nv[m]; ++i) { worst[m] = fmax(worst[m], fabs(fv[i] - c->iso)); mean[m] += fabs(fv[i] - c->iso) / nv[m]; }
            free(fv);
            md_gto_iso_mesh_free(&hm);
            md_gto_iso_gpu_mesh_free(g.s, &gm);
        }
        md_gto_iso_gpu_switches_set(&sw0);
        // the bricks are the octree's, in the same order
        long sides = 0, corners = 0;
        double near = 0.0, err = 0.0;
        ASSERT_EQ(dbg[0].num_bricks, dbg[1].num_bricks);
        for (uint32_t b = 0; b < dbg[0].num_bricks; ++b) {
            if (!(dbg[0].bricks[4 * b + 3] & 1u)) continue;
            const float* c0 = dbg[0].corners + 125 * (size_t)dbg[0].slots[b];
            const float* c1 = dbg[1].corners + 125 * (size_t)dbg[1].slots[b];
            for (int k = 0; k < 125; ++k) {
                corners++;
                if ((c0[k] > c->iso) != (c1[k] > c->iso)) { sides++; near = fmax(near, fabs(c0[k] - c->iso)); }
                if (fabs(c0[k] - c->iso) < 0.2) err = fmax(err, fabs((double)c1[k] - c0[k]));
            }
        }
        printf("  %-8s %s%s h %.2f iso %.1f: %u bricks, corners on another side %ld of %ld (at most %.1e from the iso value), model's error near it %.1e | evaluated %llu -> %llu (%.1f%%) | "
               "vertices %u %u, triangles %u %u, open edges %u %u | |f - iso| mean %.1e %.1e, max %.1e %.1e\n",
               c->file, c->elf ? "ELF" : "LOL", c->open ? " (2 spins)" : "", c->h, c->iso, dbg[0].num_bricks, sides, corners, near, err, (unsigned long long)points[0], (unsigned long long)points[1],
               100.0 * (double)points[1] / (double)points[0], nv[0], nv[1], ni[0] / 3, ni[1] / 3, open_edges[0], open_edges[1], mean[0], mean[1], worst[0], worst[1]);
        EXPECT_LT(near, 1.0e-3);
        EXPECT_EQ(open_edges[1], 0u);
        EXPECT_GT(nv[0], 0u);
        EXPECT_LE(fabs((double)nv[1] - nv[0]), 4.0 * sides);
        EXPECT_LT(mean[1], 1.2 * mean[0] + 1.0e-5);
        EXPECT_LT(points[1], points[0] / 2);
        for (int m = 0; m < 2; ++m) { free(dbg[m].bricks); free(dbg[m].slots); free(dbg[m].corners); }
        md_gto_iso_gpu_set_destroy(g.s, set);
        md_gto_iso_field_destroy(comp);    // and its densities
        for (int sp = 0; sp < ns; ++sp) { md_gto_gpu_dmat_destroy(g.s, up[sp]); md_gto_dmat_free(&t[sp]); }
        md_free(heap, rr, sizeof(double) * rn * rna);
        md_free(heap, rw, sizeof(double) * rn);
        iso_lol_src_free(&l);
    }
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}


// Slow (minutes on a software device: 1287 copies of amide, a mesh of 1.8M vertices): MD_UNITTEST_LARGE=1 runs it.
UTEST(gto_iso_gpu_lib, dform_past_65535_shells) {
    if (!getenv("MD_UNITTEST_LARGE")) UTEST_SKIP("set MD_UNITTEST_LARGE=1 (1287 copies of amide past 65535 shells, a mesh of 1.8M vertices)");
    iso_dens_src_t s;
    ASSERT_TRUE(iso_dens_src_load(&s, "amide.h5"));
    iso_dens_prod_t ps;
    iso_dens_products(&ps, &s, ISO_D_SCF);
    const size_t na = s.num_ao, nat = s.num_atoms, nsh = s.basis.num_shells, npr = s.basis.num_primitives;
    double* D = (double*)calloc(na * na, sizeof(double));
    for (size_t t = 0; t < ps.count; ++t) {
        const double* a = ps.left + t * na;
        for (size_t i = 0; i < na; ++i) for (size_t j = 0; j < na; ++j) D[i * na + j] += ps.w[t] * a[i] * a[j];
    }
    // past 65535 shells (and so AOs): the D form's local lists keep a shell in 18 bits
    const size_t N = 65536 / nsh + 2;
    const double S = 24.0;      // bohr: a multiple of the cell size below
    enum { G = 12 };            // copies a row: layers of G^2, the last copy at ~200 bohr
    md_gto_basis_t big = {0};
    big.num_shells = (uint32_t)(N * nsh);
    big.num_primitives = (uint32_t)(N * npr);
    big.shells = (md_gto_shell_t*)malloc(sizeof(md_gto_shell_t) * big.num_shells);
    big.alpha = (float*)malloc(sizeof(float) * big.num_primitives);
    big.coeff = (float*)malloc(sizeof(float) * big.num_primitives);
    float* xyz = (float*)malloc(sizeof(float) * 3 * N * nat);
    for (size_t c = 0; c < N; ++c) {
        const float sx = (float)(S * (double)(c % G)), sy = (float)(S * (double)((c / G) % G)), sz = (float)(S * (double)(c / (G * G)));
        for (size_t k = 0; k < nsh; ++k) {
            md_gto_shell_t sh = s.basis.shells[k];
            sh.atom_idx += (uint32_t)(c * nat);
            sh.primitive_offset += (uint32_t)(c * npr);
            big.shells[c * nsh + k] = sh;
        }
        memcpy(big.alpha + c * npr, s.basis.alpha, sizeof(float) * npr);
        memcpy(big.coeff + c * npr, s.basis.coeff, sizeof(float) * npr);
        for (size_t i = 0; i < nat; ++i) {
            xyz[3 * (c * nat + i) + 0] = s.xyz[3 * i + 0] + sx;
            xyz[3 * (c * nat + i) + 1] = s.xyz[3 * i + 1] + sy;
            xyz[3 * (c * nat + i) + 2] = s.xyz[3 * i + 2] + sz;
        }
    }
    const size_t nao = md_gto_basis_num_ao(&big);
    ASSERT_EQ(N * na, nao);
    ASSERT_GT(nao, (size_t)65535);
    ASSERT_GT(big.num_shells, 65535u);
    printf("  amide x %zu: %zu AOs, %u shells\n", N, nao, big.num_shells);

    // the tiles: amide's matrix within a copy, zero across
    md_gto_dmat_t T;
    ASSERT_TRUE(md_gto_dmat_init(&T, &(md_gto_dmat_desc_t){ .basis = &big, .atom_xyz = xyz, .cutoff = 1.0e-6, .margin = 1.0 }, md_get_heap_allocator()));
    ASSERT_TRUE(md_gto_dmat_clear(&T));
    for (uint32_t I = 0; I < T.nt; ++I) {
        for (uint64_t e = T.row_ptr[I]; e < T.row_ptr[I + 1]; ++e) {
            const uint32_t J = T.cols[e];
            for (uint32_t a = 0; a < 16; ++a) for (uint32_t b = 0; b < 16; ++b) {
                const int32_t i = T.perm[16 * I + a], j = T.perm[16 * J + b];
                T.tiles[256 * e + 16 * a + b] = (i >= 0 && j >= 0 && (size_t)i / na == (size_t)j / na) ? D[((size_t)i % na) * na + (size_t)j % na] : 0.0;
            }
        }
    }
    md_gto_iso_field_t* tf = md_gto_iso_field_create_dmat(&big, xyz, 0, &T, true, md_get_heap_allocator());
    md_gto_iso_field_t* scf = iso_dens_field(&s, &ps);
    ASSERT_TRUE(tf && scf);

    // points around amide, and the same around the last copy
    enum { M = 500 };
    iso_rng_t rng = {0x65536};
    double* pd3 = (double*)malloc(sizeof(double) * 3 * M);
    float* p0 = (float*)malloc(sizeof(float) * 3 * M);
    float* p1 = (float*)malloc(sizeof(float) * 3 * M);
    iso_dens_points(pd3, M, &s, &rng);
    const size_t cl = N - 1;
    const float shift[3] = { (float)(S * (double)(cl % G)), (float)(S * (double)((cl / G) % G)), (float)(S * (double)(cl / (G * G))) };
    for (int i = 0; i < M; ++i) for (int c = 0; c < 3; ++c) { p0[3 * i + c] = (float)pd3[3 * i + c]; p1[3 * i + c] = p0[3 * i + c] + shift[c]; }
    double* rv = (double*)malloc(sizeof(double) * M);
    double* rg = (double*)malloc(sizeof(double) * 3 * M);
    md_gto_iso_field_evaluate(tf, p1, M, 0, rv, rg);
    float* val = (float*)malloc(sizeof(float) * M);
    float* grad = (float*)malloc(sizeof(float) * 3 * M);
    for (int i = 0; i < M; ++i) { val[i] = (float)rv[i]; for (int c = 0; c < 3; ++c) grad[3 * i + c] = (float)rg[3 * i + c]; }
    {
        const iso_ev_err_t e = iso_ev_compare(scf, p0, 0, M, val, grad, 3);
        // the copy's atoms at up to 200 bohr in float: their positions within ~1e-5 bohr, which near a nucleus is this
        printf("  the last copy from its tiles on the CPU, against amide's products: |df| %.1e rel, |dgrad| %.1e rel\n", e.val / e.fmax, e.grad / e.gmax);
        EXPECT_LT(e.val, 1.0e-4 * e.fmax + 1.0e-5);
    }

    iso_gpu_t g;
    if (!iso_gpu_init(&g)) {
        iso_gpu_free(&g);
    } else {
        md_gto_iso_gpu_initialize(g.dev);
        md_gto_gpu_dmat_t up = md_gto_gpu_dmat_upload(g.s, &T);
        ASSERT_TRUE(up != NULL);
        md_gpu_stream_sync(g.s);
        md_gto_iso_field_set_gpu_dmat(tf, up);
        md_gto_iso_field_set_maxima_at_atoms(tf, true);
        const md_gto_iso_field_t* fl[1] = { tf };
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &big, xyz, 0, fl, 1, md_get_heap_allocator());
        ASSERT_TRUE(set != NULL);
        EXPECT_TRUE(set->factorless);
        ASSERT_TRUE(md_gto_iso_gpu_evaluate(g.s, set, (const uint32_t[]){0}, 1, p1, 0, M, val, grad));
        // against the same field on the CPU at the same points: what the device's shell and AO indices past 65535 read
        double dv = 0.0, dg = 0.0, fmx = 0.0, gmx = 0.0;
        for (int i = 0; i < M; ++i) {
            fmx = fmax(fmx, fabs(rv[i]));
            dv = fmax(dv, fabs(rv[i] - (double)val[i]));
            for (int c = 0; c < 3; ++c) { gmx = fmax(gmx, fabs(rg[3 * i + c])); dg = fmax(dg, fabs(rg[3 * i + c] - (double)grad[3 * i + c])); }
        }
        printf("  the last copy on the GPU, against the CPU's tiles: |df| %.1e rel, |dgrad| %.1e rel\n", dv / fmx, dg / gmx);
        EXPECT_LT(dv, 1.0e-5 * fmx + 1.0e-5);
        EXPECT_LT(dg, 1.0e-4 * gmx + 1.0e-5);

        // the mesh: N times amide's alone, from amide's tiles in its own set
        md_gto_dmat_t t1;
        ASSERT_TRUE(md_gto_dmat_init(&t1, &(md_gto_dmat_desc_t){ .basis = &s.basis, .atom_xyz = s.xyz, .cutoff = 1.0e-6, .margin = 1.0 }, md_get_heap_allocator()));
        ASSERT_TRUE(md_gto_dmat_build(&t1, ps.left, na, 1, ps.w, ps.count, NULL));
        md_gto_gpu_dmat_t u1 = md_gto_gpu_dmat_upload(g.s, &t1);
        md_gpu_stream_sync(g.s);
        md_gto_iso_field_t* f1 = md_gto_iso_field_create_dmat(&s.basis, s.xyz, 0, &t1, true, md_get_heap_allocator());
        ASSERT_TRUE(u1 && f1);
        md_gto_iso_field_set_gpu_dmat(f1, u1);
        md_gto_iso_field_set_maxima_at_atoms(f1, true);
        const md_gto_iso_field_t* fl1[1] = { f1 };
        md_gto_iso_gpu_set_t* set1 = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, fl1, 1, md_get_heap_allocator());
        ASSERT_TRUE(set1 != NULL);
        md_gto_iso_gpu_desc_t gd = {.cell_size = 0.4, .project_iterations = 4};
        gd.iso[0] = 0.1;
        md_gto_iso_gpu_mesh_t mb, m1;
        ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set, &gd, &mb));
        ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, set1, &gd, &m1));
        printf("  meshes at 0.1: %u vertices of %zu copies, %u of amide alone (x %zu = %zu)\n", mb.vertex_count_of[0][0], N, m1.vertex_count_of[0][0], N,
               N * m1.vertex_count_of[0][0]);
        EXPECT_GT(m1.vertex_count_of[0][0], 100u);
        EXPECT_LT(fabs((double)mb.vertex_count_of[0][0] - (double)(N * m1.vertex_count_of[0][0])), 0.01 * (double)(N * m1.vertex_count_of[0][0]));
        md_gto_iso_gpu_mesh_free(g.s, &mb);
        md_gto_iso_gpu_mesh_free(g.s, &m1);
        md_gto_iso_gpu_set_destroy(g.s, set1);
        md_gto_iso_gpu_set_destroy(g.s, set);
        md_gto_iso_field_destroy(f1);
        md_gto_gpu_dmat_destroy(g.s, u1);
        md_gto_gpu_dmat_destroy(g.s, up);
        md_gto_dmat_free(&t1);
        md_gto_iso_gpu_shutdown();
        iso_gpu_free(&g);
    }
    free(pd3); free(p0); free(p1); free(rv); free(rg); free(val); free(grad); free(D); free(xyz);
    free(big.shells); free(big.alpha); free(big.coeff);
    md_gto_iso_field_destroy(tf);
    md_gto_iso_field_destroy(scf);
    md_gto_dmat_free(&T);
    iso_dens_prod_free(&ps);
    iso_dens_src_free(&s);
}

UTEST(gto_iso_gpu_lib, evaluate_job_matches_launch) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    iso_dens_src_t s;
    ASSERT_TRUE(iso_dens_src_load_ex(&s, "amide.h5", true));
    const size_t lumo = vlx_test_lumo_idx(&s.t, MD_STR_LIT("orbital/alpha/occupation"));
    iso_dens_prod_t pd;
    memset(&pd, 0, sizeof(pd));
    iso_dens_products(&pd, &s, ISO_D_SCF);
    md_gto_iso_field_t* fields[2] = {
        md_gto_iso_field_create(&s.basis, s.xyz, 0, s.C + (lumo - 1) * s.num_ao, md_get_heap_allocator()),
        iso_dens_field(&s, &pd),
    };
    ASSERT_TRUE(fields[0] && fields[1]);

    enum { N = 20000 };
    iso_rng_t rng = {0x10b5};
    double* pdbl = (double*)malloc(sizeof(double) * 3 * N);
    float* pts = (float*)malloc(sizeof(float) * 3 * N);
    float* sorted = (float*)malloc(sizeof(float) * 3 * N);
    uint32_t* order = (uint32_t*)malloc(sizeof(uint32_t) * N);
    iso_dens_points(pdbl, N, &s, &rng);
    for (int i = 0; i < 3 * N; ++i) pts[i] = (float)pdbl[i];
    md_gto_iso_gpu_morton_order(order, pts, 0, N);
    // a permutation
    uint8_t* seen = (uint8_t*)calloc(N, 1);
    for (int r = 0; r < N; ++r) { ASSERT_LT(order[r], (uint32_t)N); seen[order[r]]++; }
    for (int i = 0; i < N; ++i) EXPECT_EQ(1, (int)seen[i]);
    for (int r = 0; r < N; ++r) memcpy(sorted + 3 * r, pts + 3 * (size_t)order[r], sizeof(float) * 3);
    float* shuffled = (float*)malloc(sizeof(float) * 2 * N);

    for (int dform = 0; dform < 2; ++dform) {
        const int saved_dform = isog_dform;
        isog_dform = dform;
        const md_gto_iso_field_t* fl[2] = {fields[0], fields[1]};
        // the D form takes densities only
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, dform ? fl + 1 : fl, dform ? 1 : 2, md_get_heap_allocator());
        ASSERT_TRUE(set != NULL);
        const uint32_t nf = dform ? 1 : 2;
        const size_t bytes = sizeof(float) * nf * N + 16;
        md_gpu_mem_t d_pts = md_gpu_malloc(g.s, MD_GPU_MEM_DEVICE, sizeof(float) * 3 * N);
        md_gpu_mem_t d_a = md_gpu_malloc(g.s, MD_GPU_MEM_DEVICE, bytes);
        md_gpu_mem_t d_b = md_gpu_malloc(g.s, MD_GPU_MEM_DEVICE, bytes);
        md_gpu_mem_t h = md_gpu_malloc(g.s, MD_GPU_MEM_HOST_READ, 2 * bytes);
        ASSERT_TRUE(d_pts.gpu && d_a.gpu && d_b.gpu && h.gpu);
        for (int ord = 0; ord < 2; ++ord) {
            const float* p = ord ? sorted : pts;
            ASSERT_TRUE(md_gpu_upload(g.s, d_pts.gpu, p, sizeof(float) * 3 * N));
            md_gto_iso_gpu_eval_desc_t ed = {0};
            ed.xyz = d_pts.gpu;
            ed.num_xyz = N;
            ed.num_fields = nf;
            for (uint32_t k = 0; k < nf; ++k) ed.fields[k] = k;
            ed.out_value = d_a.gpu;
            ed.out_failed = d_a.gpu + sizeof(float) * nf * N;
            md_tick_t t0 = md_tick_now();
            ASSERT_TRUE(md_gto_iso_gpu_evaluate_launch(g.s, set, &ed));
            md_gpu_stream_sync(g.s);
            const double t_launch = md_tick_to_seconds(md_tick_now() - t0);
            ed.out_value = d_b.gpu;
            ed.out_failed = d_b.gpu + sizeof(float) * nf * N;
            md_gpu_pieces_policy_t pol = {0};
            pol.piece_ms = 1.0e-3;      // pieces of the smallest size there is: many of them
            t0 = md_tick_now();
            md_gto_iso_gpu_eval_job_t* job = md_gto_iso_gpu_evaluate_job_begin(g.s, set, &ed, &pol);
            ASSERT_TRUE(job != NULL);
            float last = 0.0f;
            md_gto_iso_gpu_job_status_t st;
            int polls = 0;
            while ((st = md_gto_iso_gpu_evaluate_job_poll(job, 0.5)) == MD_GTO_ISO_GPU_JOB_RUNNING) {
                const float prog = md_gto_iso_gpu_evaluate_job_progress(job);
                EXPECT_GE(prog, last);
                last = prog;
                ++polls;
            }
            EXPECT_EQ((int)MD_GTO_ISO_GPU_JOB_DONE, (int)st);
            EXPECT_EQ(1.0f, md_gto_iso_gpu_evaluate_job_progress(job));
            EXPECT_TRUE(md_gto_iso_gpu_evaluate_job_end(job));
            const double t_job = md_tick_to_seconds(md_tick_now() - t0);
            md_gpu_copy(g.s, h.gpu, d_a.gpu, bytes);
            md_gpu_copy(g.s, h.gpu + bytes, d_b.gpu, bytes);
            md_gpu_stream_sync(g.s);
            {
                // the values and the count of failures after them (the rest of the 16 bytes is not written)
                const float* va = (const float*)h.cpu;
                const float* vb = (const float*)((const char*)h.cpu + bytes);
                EXPECT_EQ(0, memcmp(va, vb, sizeof(float) * nf * N + sizeof(uint32_t)));
                EXPECT_EQ(0u, *(const uint32_t*)(vb + nf * N));
            }
            printf("  %s, %s: launch %.3f s, job %.3f s over %d polls\n", dform ? "D form" : "orbital + products", ord ? "Morton order" : "shuffled", t_launch, t_job, polls);
            const float* v = (const float*)h.cpu;
            if (ord == 0) {
                memcpy(shuffled, v, sizeof(float) * nf * N);     // for the comparison with the sorted points
            } else {
                // point by point the same, to the evaluation cutoff: a group lists the AOs that reach its box,
                // which another order makes of other points
                float fmax = 0.0f, dmax = 0.0f;
                for (uint32_t k = 0; k < nf; ++k) {
                    for (int r = 0; r < N; ++r) {
                        const float a = shuffled[(size_t)k * N + order[r]], b = v[(size_t)k * N + r];
                        fmax = fmaxf(fmax, fabsf(a));
                        dmax = fmaxf(dmax, fabsf(a - b));
                    }
                }
                printf("  shuffled against Morton order: max |f| %.2e, |df| %.1e\n", fmax, dmax);
                EXPECT_LT(dmax, 1.0e-5f * fmax + 1.0e-5f);
            }
        }
        md_gpu_free(g.s, d_pts.gpu);
        md_gpu_free(g.s, d_a.gpu);
        md_gpu_free(g.s, d_b.gpu);
        md_gpu_free(g.s, h.gpu);
        md_gto_iso_gpu_set_destroy(g.s, set);
        isog_dform = saved_dform;
    }
    free(shuffled); free(seen); free(order); free(sorted); free(pts); free(pdbl);
    md_gto_iso_field_destroy(fields[0]);
    md_gto_iso_field_destroy(fields[1]);
    iso_dens_prod_free(&pd);
    iso_dens_src_free(&s);
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// The average local ionization energy at the vertices of the 0.001 isodensity surface, on the device: the
// density and the energy weighted density as two fields of one set, evaluated where the extraction left the
// vertices, against the CPU
UTEST(gto_iso_gpu_lib, alie_at_mesh_vertices) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    printf("  revision %s\n", ISOG_REVISION);
    static const char* files[] = {"h2o.h5", "amide.h5", "mol.h5"};
    for (int fi = 0; fi < 3; ++fi) {
        iso_dens_src_t s;
        ASSERT_TRUE(iso_dens_src_load_ex(&s, files[fi], false));
        iso_alie_t a;
        ASSERT_TRUE(iso_alie_make(&a, &s));
        md_gto_iso_field_set_maxima_at_atoms(a.rho, true);
        const md_gto_iso_field_t* fl[2] = {a.rho, a.num};
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, fl, 2, md_get_heap_allocator());
        ASSERT_TRUE(set != NULL);
        // the surface of field 0 only: one sheet of the density
        md_gto_iso_gpu_set_t* surf = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, fl, 1, md_get_heap_allocator());
        ASSERT_TRUE(surf != NULL);
        md_gto_iso_gpu_desc_t gd = {.cell_size = 0.3, .project_iterations = 8, .relax_iterations = 2};
        gd.iso[0] = 0.001;
        gd.sheets[0] = 1;
        md_gto_iso_gpu_mesh_t gm;
        ASSERT_TRUE(md_gto_iso_gpu_extract(g.s, surf, &gd, &gm));
        const uint32_t nv = gm.vertex_count;
        ASSERT_GT(nv, 0u);
        md_gpu_mem_t d = md_gpu_malloc(g.s, MD_GPU_MEM_DEVICE, sizeof(float) * 2 * nv + 16);
        md_gpu_mem_t h = md_gpu_malloc(g.s, MD_GPU_MEM_HOST_READ, sizeof(float) * 2 * nv + 16);
        ASSERT_TRUE(d.gpu && h.gpu);
        md_gto_iso_gpu_eval_desc_t ed = {0};
        ed.xyz = gm.position;
        ed.xyz_stride = sizeof(md_gpu_float4);
        ed.num_xyz = nv;
        ed.num_fields = 2;
        ed.fields[0] = 0;
        ed.fields[1] = 1;
        ed.out_value = d.gpu;
        ed.out_failed = d.gpu + sizeof(float) * 2 * nv;
        md_tick_t t0 = md_tick_now();
        ASSERT_TRUE(md_gto_iso_gpu_evaluate_launch(g.s, set, &ed));
        md_gpu_copy(g.s, h.gpu, d.gpu, sizeof(float) * 2 * nv + sizeof(uint32_t));
        md_gpu_stream_sync(g.s);
        const double secs = md_tick_to_seconds(md_tick_now() - t0);
        const float* hv = (const float*)h.cpu;
        EXPECT_EQ(0u, *(const uint32_t*)(hv + 2 * nv));
        float* pos = (float*)malloc(sizeof(float) * 4 * nv);
        ASSERT_TRUE(md_gto_iso_gpu_mesh_read_all(g.s, &gm, pos, NULL, NULL));
        double* rv = (double*)malloc(sizeof(double) * nv);
        double* qv = (double*)malloc(sizeof(double) * nv);
        md_gto_iso_field_evaluate(a.rho, pos, nv, 4 * sizeof(float), rv, NULL);
        md_gto_iso_field_evaluate(a.num, pos, nv, 4 * sizeof(float), qv, NULL);
        double err = 0.0, smin = DBL_MAX, smax = 0.0;
        for (uint32_t i = 0; i < nv; ++i) {
            const double Ic = qv[i] / rv[i];
            const double Ig = (double)hv[nv + i] / (double)hv[i];
            err = fmax(err, Ig == Ig ? fabs(Ig - Ic) : INFINITY);
            smin = fmin(smin, Ic);
            smax = fmax(smax, Ic);
        }
        printf("  %-9s %zu occupied: I(r) at %u vertices of rho = 0.001: %.4f .. %.4f Eh, GPU against CPU %.1e Eh | %.3f s\n",
               files[fi], a.count, nv, smin, smax, err, secs);
        EXPECT_LT(err, 1.0e-4);
        free(pos); free(rv); free(qv);
        md_gpu_free(g.s, d.gpu);
        md_gpu_free(g.s, h.gpu);
        md_gto_iso_gpu_mesh_free(g.s, &gm);
        md_gto_iso_gpu_set_destroy(g.s, surf);
        md_gto_iso_gpu_set_destroy(g.s, set);
        iso_alie_free(&a);
        iso_dens_src_free(&s);
    }
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

// ELF on the GPU, with nothing of its own there: rho (and its gradient) from a set of the density over the basis,
// tau from a set of md_qm_kinetic_orbitals over the derivative basis, both by md_gto_iso_gpu_evaluate at the same
// points, and the two put together on the host. Against md_qm_elf_evaluate in double, by density: float and the
// evaluation cutoff are what is left, and D = tau - |grad rho|^2 / (8 rho) is a difference, so the sets take 1e-8
// (md_gto_iso_gpu_set_cutoff) for the default 1e-6, which is off by up to 1.5e-2 where rho is 1e-4 to 1e-3.
UTEST(gto_iso_gpu_lib, elf_at_points) {
    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    printf("  revision %s\n", ISOG_REVISION);
    static const char* files[] = {"h2o.h5", "amide.h5", "mol.h5"};
    for (int fi = 0; fi < 3; ++fi) {
        iso_dens_src_t s;
        ASSERT_TRUE(iso_dens_src_load_ex(&s, files[fi], false));
        double *rr = NULL, *rw = NULL, *kr = NULL, *kw = NULL;
        size_t rna = 0, kna = 0;
        md_gto_basis_t db = {0};
        const size_t rn = md_qm_density_orbitals(&rr, &rw, &rna, &s.t.sys, MD_STR_LIT("orbital/total/density"), md_get_heap_allocator());
        const size_t kn = md_qm_kinetic_orbitals(&kr, &kw, &kna, &db, &s.t.sys, MD_STR_LIT("orbital/total/density"), md_get_heap_allocator());
        ASSERT_TRUE(rn > 0 && kn == 3 * rn);
        md_gto_iso_field_t* fr = md_gto_iso_field_create_products(&s.basis, s.xyz, 0, rr, NULL, rw, rn, md_get_heap_allocator());
        md_gto_iso_field_t* fk = md_gto_iso_field_create_products(&db, s.xyz, 0, kr, NULL, kw, kn, md_get_heap_allocator());
        ASSERT_TRUE(fr && fk);
        const md_gto_iso_field_t* f1[1] = {fr};
        const md_gto_iso_field_t* f2[1] = {fk};
        md_gto_iso_gpu_set_t* sr = md_gto_iso_gpu_set_create(g.s, &s.basis, s.xyz, 0, f1, 1, md_get_heap_allocator());
        md_gto_iso_gpu_set_t* sk = md_gto_iso_gpu_set_create(g.s, &db, s.xyz, 0, f2, 1, md_get_heap_allocator());
        ASSERT_TRUE(sr && sk);
        // ELF's sets at 1e-8, as md_gto_iso_gpu_set_cutoff says: the default 1e-6 is off by 1e-2 where rho is 1e-4
        ASSERT_TRUE(md_gto_iso_gpu_set_cutoff(g.s, sr, 8));
        ASSERT_TRUE(md_gto_iso_gpu_set_cutoff(g.s, sk, 8));
        EXPECT_FALSE(md_gto_iso_gpu_set_cutoff(g.s, sk, 3));

        enum { N = 6000 };
        iso_rng_t rng = {29};
        double* pd = (double*)malloc(sizeof(double) * 3 * N);
        float* pts = (float*)malloc(sizeof(float) * 3 * N);
        iso_dens_points(pd, N, &s, &rng);
        for (int i = 0; i < 3 * N; ++i) pts[i] = (float)pd[i];
        float* rg = (float*)malloc(sizeof(float) * 4 * N);
        float* rv = (float*)malloc(sizeof(float) * N);
        float* tv = (float*)malloc(sizeof(float) * N);
        const uint32_t f0 = 0;
        md_tick_t t0 = md_tick_now();
        ASSERT_TRUE(md_gto_iso_gpu_evaluate(g.s, sr, &f0, 1, pts, 0, N, rv, rg));
        ASSERT_TRUE(md_gto_iso_gpu_evaluate(g.s, sk, &f0, 1, pts, 0, N, tv, NULL));
        const double secs = md_tick_to_seconds(md_tick_now() - t0);
        double* ref = (double*)malloc(sizeof(double) * N);
        double* rho = (double*)malloc(sizeof(double) * N);
        ASSERT_EQ(md_qm_elf_evaluate(ref, NULL, pts, N, 0, &s.t.sys, s.xyz, 0, 0.0, 0.0), (size_t)N);
        md_gto_iso_field_evaluate(fr, pts, N, 0, rho, NULL);
        // by density: [1e-4, 1e-3), [1e-3, 1e-2), >= 1e-2
        double err[3] = {0, 0, 0};
        int cnt[3] = {0, 0, 0};
        for (int i = 0; i < N; ++i) {
            if (!(rho[i] >= 1e-4)) continue;
            const int b = rho[i] < 1e-3 ? 0 : rho[i] < 1e-2 ? 1 : 2;
            const double g2 = (double)rg[3 * i] * rg[3 * i] + (double)rg[3 * i + 1] * rg[3 * i + 1] + (double)rg[3 * i + 2] * rg[3 * i + 2];
            const double e = md_qm_elf_closed_shell(rv[i], g2, tv[i], 0.0, 0.0);
            err[b] = fmax(err[b], e == e ? fabs(e - ref[i]) : INFINITY);
            cnt[b]++;
        }
        printf("  %-9s %zu + %zu functions over %zu + %zu AOs: ELF from the GPU's rho and tau against double, rho in [1e-4,1e-3) %.1e (%d), [1e-3,1e-2) %.1e (%d), >= 1e-2 %.1e (%d) | %.3f s\n",
               files[fi], rn, kn, s.num_ao, kna, err[0], cnt[0], err[1], cnt[1], err[2], cnt[2], secs);
        EXPECT_LT(err[0], 5e-4);
        EXPECT_LT(err[1], 5e-5);
        EXPECT_LT(err[2], 1e-5);
        free(pd); free(pts); free(rg); free(rv); free(tv); free(ref); free(rho);
        md_gto_iso_gpu_set_destroy(g.s, sr);
        md_gto_iso_gpu_set_destroy(g.s, sk);
        md_gto_iso_field_destroy(fr);
        md_gto_iso_field_destroy(fk);
        md_free(md_get_heap_allocator(), rr, sizeof(double) * rn * rna);
        md_free(md_get_heap_allocator(), rw, sizeof(double) * rn);
        md_free(md_get_heap_allocator(), kr, sizeof(double) * kn * kna);
        md_free(md_get_heap_allocator(), kw, sizeof(double) * kn);
        md_gto_basis_free(&db, md_get_heap_allocator());
        iso_dens_src_free(&s);
    }
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
}

UTEST(gto_iso_gpu_lib, large_density) {
    const char* file = getenv("GTO_ISO_LARGE");
    if (!file || !file[0]) UTEST_SKIP("set GTO_ISO_LARGE=<file in test_data/vlx>");
    const double h = getenv("GTO_ISO_LARGE_H") ? atof(getenv("GTO_ISO_LARGE_H")) : 0.4;
    const double iso = getenv("GTO_ISO_LARGE_ISO") ? atof(getenv("GTO_ISO_LARGE_ISO")) : 0.0025;
    char path[512];
    snprintf(path, sizeof(path), MD_UNITTEST_DATA_DIR "/vlx/%s", file);
    md_tick_t t0 = md_tick_now();
    vlx_test_t t;
    ASSERT_TRUE(vlx_test_load(&t, md_str_from_cstr(path), MD_MEGABYTES(1024)));
    const size_t num_atoms = t.sys.atom.count;
    float* xyz = (float*)malloc(sizeof(float) * 3 * num_atoms);
    md_gto_basis_t basis;
    ASSERT_EQ(vlx_test_atom_xyz_bohr(xyz, 3 * num_atoms, &t), num_atoms);
    ASSERT_TRUE(qm_test_basis(&basis, &t));
    const size_t nao = md_gto_basis_num_ao(&basis);
    printf("  %s: %zu atoms, %zu AOs; loaded in %.2f s\n", file, num_atoms, nao, md_tick_to_seconds(md_tick_now() - t0));
    printf("  isosurface GEMMs: " MD_GTO_GPU_GEMM_CORE_REVISION "\n");

    // what viamd does: the field from the occupied orbitals (md_qm_density_orbitals)
    md_gto_iso_field_t* field = NULL;
    t0 = md_tick_now();
    {
        double *rows = NULL, *w = NULL;
        size_t na = 0;
        const size_t count = md_qm_density_orbitals(&rows, &w, &na, &t.sys, MD_STR_LIT("orbital/total/density"), md_get_heap_allocator());
        ASSERT_TRUE(count > 0);
        ASSERT_EQ(na, nao);
        // GTO_ISO_LARGE_ORBITALS=n: the density of the first n of them only (up to 1024: not the D form, the wide GEMM)
        const int lim = getenv("GTO_ISO_LARGE_ORBITALS") ? atoi(getenv("GTO_ISO_LARGE_ORBITALS")) : 0;
        const size_t use = (lim > 0 && (size_t)lim < count) ? (size_t)lim : count;
        printf("  orbitals: %zu%s, %.2f s\n", use, use < count ? " (of them, GTO_ISO_LARGE_ORBITALS)" : "", md_tick_to_seconds(md_tick_now() - t0));
        field = md_gto_iso_field_create_products(&basis, xyz, 3 * sizeof(float), rows, NULL, w, use, md_get_heap_allocator());
        md_free(md_get_heap_allocator(), rows, sizeof(double) * count * na);
        md_free(md_get_heap_allocator(), w, sizeof(double) * count);
    }
    ASSERT_TRUE(field != NULL);
    md_gto_iso_field_set_maxima_at_atoms(field, true);
    md_gto_iso_field_info_t fi;
    md_gto_iso_field_info(&fi, field);
    printf("  field (orbitals): %.2f s, %u functions\n", md_tick_to_seconds(md_tick_now() - t0), fi.num_functions);

    iso_gpu_t g;
    if (!iso_gpu_init(&g)) { iso_gpu_free(&g); UTEST_SKIP(iso_gpu_no_device()); }
    md_gto_iso_gpu_initialize(g.dev);
    t0 = md_tick_now();
    const md_gto_iso_field_t* fl[1] = {field};
    md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(g.s, &basis, xyz, 3 * sizeof(float), fl, 1, md_get_heap_allocator());
    md_gpu_stream_sync(g.s);
    printf("  GPU set: %.2f s%s\n", md_tick_to_seconds(md_tick_now() - t0), set ? "" : " FAILED");
    md_gpu_memory_stats_t ms;
    md_gpu_memory_stats(g.dev, MD_GPU_MEM_DEVICE, &ms);
    printf("  device memory: %.1f MB in use, %.1f MB peak, %.1f MB temp\n", ms.bytes_in_use / 1e6, ms.bytes_peak_in_use / 1e6, ms.bytes_temp / 1e6);
    if (set) {
        md_gto_iso_gpu_desc_t gd = {.cell_size = h, .project_iterations = 8, .relax_iterations = 3};
        gd.iso[0] = iso;
        static md_gto_iso_gpu_profile_t prof;
        static char text[1 << 16];
        // GTO_ISO_LARGE_STAGES=1: this extraction by stage too (desc.time_stages: a wait after each), and two more after it
        const bool stages = getenv("GTO_ISO_LARGE_STAGES") && atoi(getenv("GTO_ISO_LARGE_STAGES")) != 0;
        static const char* stn[MD_GTO_ISO_GPU_STAGE_COUNT] = {"octree", "corners", "nets", "project", "relax", "split", "output"};
        md_gto_iso_gpu_profile_set(getenv("GTO_ISO_LARGE_PROFILE") ? &prof : NULL);
        md_gto_iso_gpu_desc_t gd0 = gd;
        gd0.time_stages = stages;
        t0 = md_tick_now();
        md_gto_iso_gpu_mesh_t m;
        const bool ok = md_gto_iso_gpu_extract(g.s, set, &gd0, &m);
        // the wall time from the call, and the job's own from its start (after the host's set-up: the kernels, the
        // set's cutoff, the root box)
        printf("  extract (h %.2f, iso %g): %.2f s (the job %.2f s)%s, %s: %u vertices, %u triangles\n", h, iso, md_tick_to_seconds(md_tick_now() - t0),
               ok ? m.seconds_total : 0.0, getenv("GTO_ISO_LARGE_PROFILE") ? " PROFILED: with the profile's host statistics" : "",
               ok ? "ok" : "FAILED", ok ? m.vertex_count : 0, ok ? m.index_count / 3 : 0);
        if (ok && stages) {
            printf("  by stage (ms):");
            for (int k = 0; k < MD_GTO_ISO_GPU_STAGE_COUNT; ++k) printf(" %s %.1f", stn[k], m.seconds[k] * 1e3);
            printf("\n");
        }
        md_gto_iso_gpu_profile_set(NULL);
        if (getenv("GTO_ISO_LARGE_PROFILE")) { md_gto_iso_gpu_profile_print(&prof, text, sizeof(text)); printf("%s", text); }
        // two more without the profile: the wall time and the job's, then by stage
        if (ok && stages) {
            md_gto_iso_gpu_mesh_t sm;
            md_tick_t ts = md_tick_now();
            if (md_gto_iso_gpu_extract(g.s, set, &gd, &sm)) {
                printf("  again, no profile: %.1f ms (the job %.1f ms)\n", md_tick_to_seconds(md_tick_now() - ts) * 1e3, sm.seconds_total * 1e3);
                md_gto_iso_gpu_mesh_free(g.s, &sm);
            }
            md_gto_iso_gpu_desc_t sd = gd;
            sd.time_stages = true;
            if (md_gto_iso_gpu_extract(g.s, set, &sd, &sm)) {
                double sum = 0.0;
                printf("  again, by stage (ms):");
                for (int k = 0; k < MD_GTO_ISO_GPU_STAGE_COUNT; ++k) { printf(" %s %.1f", stn[k], sm.seconds[k] * 1e3); sum += sm.seconds[k] * 1e3; }
                printf("; their sum %.1f of %.1f\n", sum, sm.seconds_total * 1e3);
                md_gto_iso_gpu_mesh_free(g.s, &sm);
            }
        }
        md_gpu_memory_stats(g.dev, MD_GPU_MEM_DEVICE, &ms);
        printf("  device memory: %.1f MB in use, %.1f MB peak, %.1f MB temp\n", ms.bytes_in_use / 1e6, ms.bytes_peak_in_use / 1e6, ms.bytes_temp / 1e6);
        EXPECT_TRUE(ok);
        if (ok) md_gto_iso_gpu_mesh_free(g.s, &m);

        md_gto_iso_gpu_set_destroy(g.s, set);
    }
    md_gto_iso_field_destroy(field);
    md_gto_iso_gpu_shutdown();
    iso_gpu_free(&g);
    free(xyz);
    qm_test_free(&t);
}

#endif // MD_ENABLE_GPU
