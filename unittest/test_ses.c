#include "utest.h"
#include "test_executor.h"
#include "ses_line.h"

#include <md_ses.h>
#include <md_system.h>
#include <md_atom.h>
#include <md_gro.h>
#include <md_pdb.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_common.h>
#include <core/md_str.h>

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define RP 1.4

static double ses_rnd(uint32_t* s) {
    *s = *s * 1664525u + 1013904223u;
    return (*s >> 8) / 16777216.0;
}

static bool ses_run(md_ses_t* ses, const float* xyz, const float* rad, size_t n, double rp, const md_executor_t* ex) {
    return md_ses_extract(ses, &(md_ses_desc_t){ .xyz = xyz, .radius = rad, .count = n, .probe_radius = rp, .executor = ex }, md_get_heap_allocator());
}

// What holds for any surface: how many things are wrong with it. The jitter, and positions as float, allow for tol.
static size_t ses_count_wrong(const md_ses_t* ses, const float* xyz, const float* rad, size_t n) {
    const double tol = 5.0e-4;
    const double rp = ses->probe_radius;
    size_t wrong = 0;

    uint8_t* exposed = calloc(n, 1);
    uint8_t* corner  = calloc(ses->num_probes + 1, 1);
    for (size_t i = 0; i < ses->num_arcs; ++i) {
        const md_ses_arc_t* a = &ses->arc[i];
        exposed[a->atom[0]] = exposed[a->atom[1]] = 1;
        wrong += a->atom[0] == a->atom[1];
        wrong += (a->probe[0] == MD_SES_NONE) != (a->probe[1] == MD_SES_NONE);
        if (a->probe[0] == MD_SES_NONE) continue;
        for (int e = 0; e < 2; ++e) {
            // The arc leaves the first probe along the edge of its atoms, and comes in to the second against it
            const uint32_t from = a->atom[e], to = a->atom[1 - e];
            if (a->probe[e] >= ses->num_probes) { wrong += 1; continue; }
            const uint32_t* t = ses->probe[a->probe[e]].atom;
            int k = 0;
            while (k < 3 && !(t[k] == from && t[(k + 1) % 3] == to)) ++k;
            if (k == 3) { wrong += 1; continue; }
            wrong += (corner[a->probe[e]] >> k) & 1;
            corner[a->probe[e]] |= (uint8_t)(1 << k);
        }
    }
    // Closed: each edge of each probe has its arc
    for (size_t i = 0; i < ses->num_probes; ++i) wrong += corner[i] != 7;

    for (size_t i = 0; i < ses->num_probes; ++i) {
        const md_ses_probe_t* p = &ses->probe[i];
        double v[3][3];
        for (int k = 0; k < 3; ++k) {
            double d2 = 0;
            for (int c = 0; c < 3; ++c) {
                v[k][c] = (double)xyz[3 * p->atom[k] + c] - p->pos.elem[c];
                d2 += v[k][c] * v[k][c];
            }
            wrong += fabs(sqrt(d2) - rad[p->atom[k]] - rp) > tol;
        }
        // Counter clockwise as seen from the probe
        const double det = v[0][0] * (v[1][1] * v[2][2] - v[1][2] * v[2][1])
                         - v[0][1] * (v[1][0] * v[2][2] - v[1][2] * v[2][0])
                         + v[0][2] * (v[1][0] * v[2][1] - v[1][1] * v[2][0]);
        wrong += det > tol;
        for (size_t j = 0; j < n; ++j) {
            if (!(rad[j] > 0)) continue;
            double d2 = 0;
            for (int c = 0; c < 3; ++c) d2 += ((double)xyz[3 * j + c] - p->pos.elem[c]) * ((double)xyz[3 * j + c] - p->pos.elem[c]);
            wrong += sqrt(d2) < rad[j] + rp - tol;
        }
    }

    for (size_t i = 0; i < ses->num_atoms; ++i) {
        wrong += i > 0 && ses->atom[i] <= ses->atom[i - 1];
        exposed[ses->atom[i]] |= 2;
    }
    for (size_t i = 0; i < n; ++i) wrong += exposed[i] == 1;

    // The probes which reach into a patch: against all of them
    for (size_t i = 0; i < ses->num_probes; ++i) {
        const md_ses_probe_t* p = &ses->probe[i];
        for (uint32_t k = ses->near_off[i]; k < ses->near_off[i + 1]; ++k) {
            const uint32_t j = ses->near_probe[k];
            double d2 = 0;
            for (int c = 0; c < 3; ++c) d2 += pow((double)ses->probe[j].pos.elem[c] - p->pos.elem[c], 2);
            wrong += j == i || d2 > 4 * rp * rp + tol || (k > ses->near_off[i] && j <= ses->near_probe[k - 1]);
        }
    }
    free(corner);
    free(exposed);
    return wrong;
}

// Points spread over the patch of each probe: one which is inside of another probe has to be inside of one of those listed for it
static size_t ses_count_uncut(const md_ses_t* ses, const float* xyz, int num_points) {
    const double rp = ses->probe_radius;
    size_t uncut = 0;
    uint32_t seed = 1;
    for (size_t i = 0; i < ses->num_probes; ++i) {
        const md_ses_probe_t* p = &ses->probe[i];
        double v[3][3];
        for (int k = 0; k < 3; ++k) {
            double l = 0;
            for (int c = 0; c < 3; ++c) { v[k][c] = (double)xyz[3 * p->atom[k] + c] - p->pos.elem[c]; l += v[k][c] * v[k][c]; }
            for (int c = 0; c < 3; ++c) v[k][c] /= sqrt(l);
        }
        for (size_t j = 0; j < ses->num_probes; ++j) {
            double d[3], d2 = 0;
            for (int c = 0; c < 3; ++c) { d[c] = (double)ses->probe[j].pos.elem[c] - p->pos.elem[c]; d2 += d[c] * d[c]; }
            if (j == i || d2 >= 4 * rp * rp) continue;
            bool listed = false;
            for (uint32_t k = ses->near_off[i]; k < ses->near_off[i + 1]; ++k) listed |= ses->near_probe[k] == j;
            if (listed) continue;
            for (int s = 0; s < num_points; ++s) {
                const double w[3] = { ses_rnd(&seed), ses_rnd(&seed), ses_rnd(&seed) };
                double q[3], l = 0, dq = 0;
                for (int c = 0; c < 3; ++c) { q[c] = w[0] * v[0][c] + w[1] * v[1][c] + w[2] * v[2][c]; l += q[c] * q[c]; }
                for (int c = 0; c < 3; ++c) dq += d[c] * q[c] * rp / sqrt(l);
                if (dq > 0.5 * d2 + 1.0e-6) { uncut += 1; break; }
            }
        }
    }
    return uncut;
}

// Points spread over the accessible sphere of each atom: one which no other atom covers means that the atom is exposed
static size_t ses_count_missed(const md_ses_t* ses, const float* xyz, const float* rad, size_t n, int num_dirs) {
    size_t missed = 0;
    uint8_t* exposed = calloc(n, 1);
    for (size_t i = 0; i < ses->num_atoms; ++i) exposed[ses->atom[i]] = 1;
    for (size_t i = 0; i < n; ++i) {
        if (exposed[i] || !(rad[i] > 0)) continue;
        const double ri = rad[i] + ses->probe_radius;
        for (int d = 0; d < num_dirs; ++d) {
            const double z = 1 - (2 * d + 1.0) / num_dirs, r = sqrt(1 - z * z), a = 2.399963229728653 * d;
            const double p[3] = { xyz[3 * i] + ri * r * cos(a), xyz[3 * i + 1] + ri * r * sin(a), xyz[3 * i + 2] + ri * z };
            bool covered = false;
            for (size_t j = 0; j < n && !covered; ++j) {
                if (j == i || !(rad[j] > 0)) continue;
                double d2 = 0;
                for (int c = 0; c < 3; ++c) d2 += (xyz[3 * j + c] - p[c]) * (xyz[3 * j + c] - p[c]);
                covered = sqrt(d2) < rad[j] + ses->probe_radius + 5.0e-4;
            }
            missed += !covered;
        }
    }
    free(exposed);
    return missed;
}

static uint32_t ses_root(uint32_t* parent, uint32_t i) {
    while (parent[i] != i) i = parent[i] = parent[parent[i]];
    return i;
}

// The parts of the surface which arcs connect from probe to probe
static size_t ses_count_parts(const md_ses_t* ses) {
    uint32_t* parent = malloc((ses->num_probes + 1) * sizeof(uint32_t));
    for (uint32_t i = 0; i < ses->num_probes; ++i) parent[i] = i;
    size_t parts = ses->num_probes;
    for (size_t i = 0; i < ses->num_arcs; ++i) {
        if (ses->arc[i].probe[0] == MD_SES_NONE) continue;
        const uint32_t a = ses_root(parent, ses->arc[i].probe[0]), b = ses_root(parent, ses->arc[i].probe[1]);
        if (a != b) { parent[a] = b; --parts; }
    }
    free(parent);
    return parts;
}

UTEST(ses, few_atoms) {
    md_ses_t ses;
    const float xyz[] = { 0,0,0,  3,0,0,  1.5f,2.5f,0,  100,0,0 };
    const float rad[] = { 1.7f, 1.5f, 1.2f, 2.0f };

    ASSERT_TRUE(ses_run(&ses, xyz, rad, 0, RP, NULL));
    EXPECT_EQ(ses.num_atoms + ses.num_arcs + ses.num_probes, 0u);
    md_ses_free(&ses);

    // One atom: all of its sphere, which nothing bounds
    ASSERT_TRUE(ses_run(&ses, xyz, rad, 1, RP, NULL));
    ASSERT_EQ(ses.num_atoms, 1u);
    EXPECT_EQ(ses.atom[0], 0u);
    EXPECT_EQ(ses.num_arcs + ses.num_probes, 0u);
    md_ses_free(&ses);

    // Two: the probe rolls all the way around
    ASSERT_TRUE(ses_run(&ses, xyz, rad, 2, RP, NULL));
    EXPECT_EQ(ses.num_atoms, 2u);
    ASSERT_EQ(ses.num_arcs, 1u);
    EXPECT_EQ(ses.arc[0].atom[0], 0u);
    EXPECT_EQ(ses.arc[0].atom[1], 1u);
    EXPECT_EQ(ses.arc[0].probe[0], MD_SES_NONE);
    EXPECT_EQ(ses.arc[0].probe[1], MD_SES_NONE);
    EXPECT_EQ(ses.num_probes, 0u);
    md_ses_free(&ses);

    // Three, and one on its own: a probe on either side
    ASSERT_TRUE(ses_run(&ses, xyz, rad, 4, RP, NULL));
    EXPECT_EQ(ses.num_atoms, 4u);
    EXPECT_EQ(ses.num_arcs, 3u);
    EXPECT_EQ(ses.num_probes, 2u);
    EXPECT_EQ(ses_count_wrong(&ses, xyz, rad, 4), 0u);
    md_ses_free(&ses);
}

UTEST(ses, atoms_which_do_not_count) {
    md_ses_t ses;
    // Inside another, the same twice, and without a radius
    const float xyz[] = { 0,0,0,  0.1f,0,0,  5,0,0,  5,0,0,  2.5f,0,0 };
    const float rad[] = { 2.0f, 1.0f, 1.5f, 1.5f, 0.0f };
    ASSERT_TRUE(ses_run(&ses, xyz, rad, 5, RP, NULL));
    ASSERT_EQ(ses.num_atoms, 2u);
    EXPECT_EQ(ses.atom[0], 0u);
    EXPECT_TRUE(ses.atom[1] == 2u || ses.atom[1] == 3u);
    EXPECT_EQ(ses.num_arcs, 1u);
    EXPECT_EQ(ses.num_probes, 0u);
    md_ses_free(&ses);
}

UTEST(ses, subset_refers_to_the_atoms_given) {
    // Four floats per atom, of which every second atom is taken
    float xyzw[4 * 60], packed[3 * 30], rad[60], packed_rad[30];
    int32_t idx[30];
    uint32_t s = 7;
    for (int i = 0; i < 60; ++i) {
        for (int c = 0; c < 4; ++c) xyzw[4 * i + c] = (float)(9 * ses_rnd(&s));
        rad[i] = (float)(1.2 + 0.6 * ses_rnd(&s));
    }
    for (int k = 0; k < 30; ++k) {
        idx[k] = 2 * k + 1;
        memcpy(packed + 3 * k, xyzw + 4 * idx[k], 3 * sizeof(float));
        packed_rad[k] = rad[idx[k]];
    }
    md_ses_t a, b;
    ASSERT_TRUE(md_ses_extract(&a, &(md_ses_desc_t){ .xyz = xyzw, .stride = 16, .idx = idx, .count = 30, .radius = rad, .probe_radius = RP }, md_get_heap_allocator()));
    ASSERT_TRUE(ses_run(&b, packed, packed_rad, 30, RP, NULL));
    ASSERT_EQ(a.num_arcs, b.num_arcs);
    ASSERT_EQ(a.num_probes, b.num_probes);
    ASSERT_EQ(a.num_atoms, b.num_atoms);
    EXPECT_GT(a.num_probes, 0u);
    size_t differ = 0;
    for (size_t i = 0; i < a.num_atoms; ++i) differ += a.atom[i] != (uint32_t)idx[b.atom[i]];
    for (size_t i = 0; i < a.num_arcs; ++i) {
        for (int k = 0; k < 2; ++k) differ += a.arc[i].atom[k] != (uint32_t)idx[b.arc[i].atom[k]] || a.arc[i].probe[k] != b.arc[i].probe[k];
    }
    for (size_t i = 0; i < a.num_probes; ++i) {
        for (int k = 0; k < 3; ++k) differ += a.probe[i].atom[k] != (uint32_t)idx[b.probe[i].atom[k]];
    }
    EXPECT_EQ(differ, 0u);
    md_ses_free(&a);
    md_ses_free(&b);
}

static int ses_compare_triple(const void* a, const void* b) { return memcmp(a, b, 3 * sizeof(uint32_t)); }

// Every place where a probe touches three atoms, of all threes, and whether another atom is in the way
UTEST(ses, probes_match_brute_force) {
    enum { N = 48 };
    size_t total = 0;
    for (uint32_t seed = 1; seed <= 24; ++seed) {
        float xyz[3 * N], rad[N];
        uint32_t s = seed * 7919;
        const double box = 6.0 + 0.5 * seed, rp = seed % 3 == 0 ? 3.0 : (seed % 3 == 1 ? 1.4 : 0.5);
        for (int i = 0; i < N; ++i) {
            for (int c = 0; c < 3; ++c) xyz[3 * i + c] = (float)(box * ses_rnd(&s));
            rad[i] = (float)(1.0 + 1.0 * ses_rnd(&s));
        }
        md_ses_t ses;
        ASSERT_TRUE(ses_run(&ses, xyz, rad, N, rp, NULL));
        EXPECT_EQ(ses_count_wrong(&ses, xyz, rad, N), 0u);
        EXPECT_EQ(ses_count_missed(&ses, xyz, rad, N, 500), 0u);

        uint32_t (*ref)[3] = malloc(sizeof(uint32_t) * 3 * N * N * N);
        size_t num = 0, unsure = 0;
        for (uint32_t i = 0; i < N; ++i) for (uint32_t j = i + 1; j < N; ++j) for (uint32_t k = j + 1; k < N; ++k) {
            // Trilateration, in the frame of the three
            double ex[3], ey[3], ez[3], d = 0, ii = 0, jj = 0;
            const float *a = xyz + 3 * i, *b = xyz + 3 * j, *e = xyz + 3 * k;
            const double r1 = rad[i] + rp, r2 = rad[j] + rp, r3 = rad[k] + rp;
            for (int c = 0; c < 3; ++c) { ex[c] = (double)b[c] - a[c]; d += ex[c] * ex[c]; }
            d = sqrt(d);
            for (int c = 0; c < 3; ++c) { ex[c] /= d; ii += ex[c] * ((double)e[c] - a[c]); }
            for (int c = 0; c < 3; ++c) { ey[c] = (double)e[c] - a[c] - ii * ex[c]; jj += ey[c] * ey[c]; }
            jj = sqrt(jj);
            for (int c = 0; c < 3; ++c) ey[c] /= jj;
            ez[0] = ex[1] * ey[2] - ex[2] * ey[1]; ez[1] = ex[2] * ey[0] - ex[0] * ey[2]; ez[2] = ex[0] * ey[1] - ex[1] * ey[0];
            const double x = (r1 * r1 - r2 * r2 + d * d) / (2 * d);
            const double y = (r1 * r1 - r3 * r3 + ii * ii + jj * jj) / (2 * jj) - ii / jj * x;
            const double z2 = r1 * r1 - x * x - y * y;
            if (z2 <= -1.0e-2) continue;
            for (int side = 0; side < 2; ++side) {
                const double z = (side ? -1 : 1) * sqrt(MD_MAX(z2, 0));
                double least = 1.0e30;
                for (uint32_t m = 0; m < N; ++m) {
                    if (m == i || m == j || m == k) continue;
                    double d2 = 0;
                    for (int c = 0; c < 3; ++c) {
                        const double p = a[c] + x * ex[c] + y * ey[c] + z * ez[c] - xyz[3 * m + c];
                        d2 += p * p;
                    }
                    least = MD_MIN(least, sqrt(d2) - rad[m] - rp);
                }
                // The jitter may decide it either way: whether the three meet, or whether another is in the way
                unsure += fabs(least) < 1.0e-3 || (z2 < 1.0e-2 && least > -0.2);
                if (least < 0 || z2 <= 0) continue;
                ref[num][0] = i;
                ref[num][1] = side ? k : j;
                ref[num][2] = side ? j : k;
                ++num;
            }
        }
        // About a hundred probes, and a close call once in a while
        if (unsure == 0) {
            EXPECT_EQ(num, ses.num_probes);
            uint32_t (*got)[3] = malloc(sizeof(uint32_t) * 3 * (ses.num_probes + 1));
            for (size_t p = 0; p < ses.num_probes; ++p) memcpy(got[p], ses.probe[p].atom, sizeof(got[p]));
            qsort(ref, num, sizeof(*ref), ses_compare_triple);
            qsort(got, ses.num_probes, sizeof(*got), ses_compare_triple);
            if (num == ses.num_probes) {
                EXPECT_EQ(memcmp(ref, got, num * sizeof(*ref)), 0);
            }
            free(got);
            total += num;
        }
        free(ref);
        md_ses_free(&ses);
    }
    EXPECT_GT(total, 500u);
}

// Four atoms and more which one probe touches at once, all over
UTEST(ses, lattices_are_closed) {
    enum { D = 6, N = D * D * D };
    float xyz[3 * N], rad[N];
    const double spacing[] = { 1.5, 2.0, 2.8, 3.4, 4.0, 4.3 };
    for (size_t k = 0; k < MD_COUNTOF(spacing); ++k) {
        for (int i = 0; i < N; ++i) {
            xyz[3 * i + 0] = (float)(spacing[k] * (i % D));
            xyz[3 * i + 1] = (float)(spacing[k] * (i / D % D));
            xyz[3 * i + 2] = (float)(spacing[k] * (i / D / D));
            rad[i] = 1.7f;
        }
        md_ses_t ses;
        ASSERT_TRUE(ses_run(&ses, xyz, rad, N, RP, NULL));
        EXPECT_GT(ses.num_probes, 0u);
        EXPECT_EQ(ses_count_wrong(&ses, xyz, rad, N), 0u);
        EXPECT_EQ(ses_count_missed(&ses, xyz, rad, N, 200), 0u);
        md_ses_free(&ses);
    }
}

UTEST(ses, cavity_has_a_surface_of_its_own) {
    enum { N = 500 };
    float xyz[3 * N], rad[N];
    for (int i = 0; i < N; ++i) {
        const double z = 1 - (2 * i + 1.0) / N, r = sqrt(1 - z * z), a = 2.399963229728653 * i;
        xyz[3 * i + 0] = (float)(15 * r * cos(a));
        xyz[3 * i + 1] = (float)(15 * r * sin(a));
        xyz[3 * i + 2] = (float)(15 * z);
        rad[i] = 1.7f;
    }
    md_ses_t ses;
    ASSERT_TRUE(ses_run(&ses, xyz, rad, N, RP, NULL));
    EXPECT_EQ(ses_count_wrong(&ses, xyz, rad, N), 0u);
    EXPECT_EQ(ses_count_parts(&ses), 2u);
    // Each part is a sphere: V - E + F = 2, with the probes as triangles, the arcs as edges, and each atom in both parts
    EXPECT_EQ(ses.num_atoms, (size_t)N);
    EXPECT_EQ(2 * ses.num_atoms + ses.num_probes, ses.num_arcs + 4);
    md_ses_free(&ses);
}

static size_t ses_load(float** xyz, float** rad, md_system_t* sys, md_system_state_t* st, md_str_t path, bool gro) {
    const bool ok = gro ? md_gro_system_init_from_file(sys, st, path, NULL) : md_pdb_system_init_from_file(sys, st, path, NULL);
    if (!ok) return 0;
    const size_t n = sys->atom.count;
    *xyz = malloc(3 * n * sizeof(float));
    *rad = malloc(n * sizeof(float));
    memcpy(*xyz, st->xyz, 3 * n * sizeof(float));
    md_atom_extract_radii(*rad, 0, n, &sys->atom);
    return n;
}

UTEST(ses, protein) {
    md_allocator_i* arena = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = arena };
    md_system_state_t st = { .alloc = arena };
    float *xyz, *rad;
    size_t n = ses_load(&xyz, &rad, &sys, &st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/tubulin-A-B.pdb"), false);
    ASSERT_GT(n, 0u);

    md_ses_t ses;
    ASSERT_TRUE(ses_run(&ses, xyz, rad, n, RP, NULL));
    EXPECT_GT(ses.num_atoms, n / 10);
    EXPECT_LT(ses.num_atoms, n);
    EXPECT_EQ(ses_count_wrong(&ses, xyz, rad, n), 0u);
    EXPECT_EQ(ses_count_missed(&ses, xyz, rad, n, 50), 0u);
    EXPECT_EQ(ses_count_uncut(&ses, xyz, 30), 0u);
    // Most patches are out of the reach of other probes
    size_t with_near = 0;
    for (size_t i = 0; i < ses.num_probes; ++i) with_near += ses.near_off[i + 1] > ses.near_off[i];
    EXPECT_GT(with_near, 0u);
    EXPECT_LT(with_near, ses.num_probes / 3);

    // The same, byte for byte, however it is spread over threads
    test_executor_t shuffled = test_executor_shuffled(5);
    const md_executor_t* ex[] = { test_executor(&shuffled), test_executor_of_threads(4) };
    for (int k = 0; k < 2; ++k) {
        md_ses_t b;
        ASSERT_TRUE(ses_run(&b, xyz, rad, n, RP, ex[k]));
        ASSERT_EQ(b.num_atoms, ses.num_atoms);
        ASSERT_EQ(b.num_arcs, ses.num_arcs);
        ASSERT_EQ(b.num_probes, ses.num_probes);
        EXPECT_EQ(memcmp(b.atom, ses.atom, b.num_atoms * sizeof(*b.atom)), 0);
        EXPECT_EQ(memcmp(b.arc, ses.arc, b.num_arcs * sizeof(*b.arc)), 0);
        EXPECT_EQ(memcmp(b.probe, ses.probe, b.num_probes * sizeof(*b.probe)), 0);
        ASSERT_EQ(memcmp(b.near_off, ses.near_off, (b.num_probes + 1) * sizeof(*b.near_off)), 0);
        EXPECT_EQ(memcmp(b.near_probe, ses.near_probe, b.near_off[b.num_probes] * sizeof(*b.near_probe)), 0);
        md_ses_free(&b);
    }

    // Cancelled: nothing
    shuffled.cancel = 1;
    md_ses_t c;
    EXPECT_FALSE(ses_run(&c, xyz, rad, n, RP, test_executor(&shuffled)));
    EXPECT_EQ(c.num_atoms + c.num_arcs + c.num_probes, 0u);
    EXPECT_TRUE(c.arc == NULL);

    md_ses_free(&ses);
    free(xyz);
    free(rad);
    md_vm_arena_destroy(arena);
}

// ### AS PARTS OF SPHERES AND SADDLES ###

UTEST(ses, patches_enclose_what_is_inside) {
    enum { N = 40, LINES = 1500 };
    uint32_t seed = 7;
    size_t wrong = 0, met = 0, deep = 0, holes = 0;
    for (int round = 0; round < 4; ++round) {
        float xyz[3 * N], rad[N];
        // From next to each other to apart, where the probe passes between two of them and the saddles reach the axis
        const double side = 5.0 + 2.0 * round;
        for (int i = 0; i < N; ++i) {
            for (int k = 0; k < 3; ++k) xyz[3 * i + k] = (float)(side * ses_rnd(&seed));
            rad[i] = (float)(1.1 + 0.9 * ses_rnd(&seed));
        }
        const md_ses_desc_t desc = {.xyz = xyz, .radius = rad, .count = N, .probe_radius = RP};
        md_ses_patches_t p;
        md_ses_mesh_t mesh;
        ASSERT_TRUE(md_ses_patches_init(&p, &desc, md_get_heap_allocator()));
        md_ses_saddles_mesh(&mesh, &p, 1.0e-3, md_get_heap_allocator());
        ASSERT_GT(p.num_saddles, 0u);
        ASSERT_GT(mesh.num_triangles, p.num_saddles);
        EXPECT_EQ(p.spheres.index_count, (uint32_t)md_array_size(p.spheres.index));
        for (uint32_t i = 0; i < p.spheres.count; ++i) holes += p.spheres.sphere[i].w < 0.0f && p.spheres.cap_offset[i + 1] - p.spheres.cap_offset[i] > 3;

        // The corners of the triangles are on the surface: a probe there touches, and meets no atom. And their normals are out of it
        for (size_t v = 0; v < mesh.num_vertices; ++v) {
            const float *x = mesh.position + 3 * v, *n = mesh.normal + 3 * v;
            double least = 1.0e9;
            for (int i = 0; i < N; ++i) {
                const double c[3] = {x[0] + RP * n[0] - xyz[3 * i], x[1] + RP * n[1] - xyz[3 * i + 1], x[2] + RP * n[2] - xyz[3 * i + 2]};
                least = MD_MIN(least, sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]) - rad[i] - RP);
            }
            wrong += fabs(least) > 5.0e-4;
        }

        for (int k = 0; k < LINES; ++k) {
            double o[3], d[3], l = 0.0;
            do {
                l = 0.0;
                for (int c = 0; c < 3; ++c) { d[c] = 2.0 * ses_rnd(&seed) - 1.0; l += d[c] * d[c]; }
            } while (l > 1.0 || l < 0.01);
            for (int c = 0; c < 3; ++c) { d[c] /= sqrt(l); o[c] = side * ses_rnd(&seed) - 50.0 * d[c]; }
            ses_hit_t hit[256];
            const int count = ses_line(hit, 256, &p, &mesh, o, d);
            bool ok = count % 2 == 0;
            for (int i = 0; i < count; ++i) ok &= hit[i].way == (i % 2 ? -1 : 1);
            // In the middle of what is in the atoms it is inside
            for (int i = 0; i < N && ok; ++i) {
                const double c[3] = {xyz[3 * i] - o[0], xyz[3 * i + 1] - o[1], xyz[3 * i + 2] - o[2]};
                const double t = c[0] * d[0] + c[1] * d[1] + c[2] * d[2], r2 = c[0] * c[0] + c[1] * c[1] + c[2] * c[2] - t * t;
                if (r2 > 0.9 * rad[i] * rad[i]) continue;
                int inside = 0;
                for (int j = 0; j < count; ++j) inside += hit[j].t < t ? hit[j].way : 0;
                ok &= inside == 1;
            }
            wrong += !ok;
            met   += count > 0;
            deep  += count > 2;
        }
        md_ses_mesh_free(&mesh);
        md_ses_patches_free(&p);
    }
    // Next to an edge a line may slip past a chord of the saddles: by a thousandth of an Ångström
    EXPECT_LE(wrong, 8u);
    EXPECT_GT(met, 4000u);
    EXPECT_GT(deep, 500u);
    EXPECT_GT(holes, 5u);       // Some of the hollows are cut by others
}

UTEST(ses, patches_of_a_subset) {
    // The third is not in it, and the one after that has no radius. Two atoms leave a whole circle
    const float xyz[12] = {0, 0, 0, 3, 0, 0, 1.5f, 2, 0, 1.5f, -2, 0}, rad[4] = {1.7f, 1.5f, 1.6f, 0.0f};
    const int32_t idx[3] = {0, 1, 3};
    const md_ses_desc_t desc = {.xyz = xyz, .radius = rad, .idx = idx, .count = 3, .probe_radius = RP};
    md_ses_patches_t p;
    ASSERT_TRUE(md_ses_patches_init(&p, &desc, md_get_heap_allocator()));
    ASSERT_EQ(2u, p.spheres.count);
    EXPECT_EQ(0u, p.spheres.index[0]);
    EXPECT_EQ(1u, p.spheres.index[1]);
    ASSERT_EQ(1u, p.num_saddles);
    EXPECT_EQ(MD_SES_NONE, p.saddle[0].probe[0]);
    EXPECT_EQ(MD_SES_NONE, p.saddle[0].probe[1]);
    EXPECT_NEAR(-1.7f, p.spheres.bounds_min.x, 1.0e-6f);
    EXPECT_NEAR(4.5f, p.spheres.bounds_max.x, 1.0e-6f);
    md_ses_mesh_t mesh;
    md_ses_saddles_mesh(&mesh, &p, 0.01, md_get_heap_allocator());
    for (size_t i = 0; i < mesh.num_triangles; ++i) ASSERT_TRUE(mesh.saddle[i] == 0 && mesh.along[i] > 0.0f && mesh.along[i] < 1.0f);
    md_ses_mesh_free(&mesh);
    md_ses_patches_free(&p);

    // Nothing at all
    const md_ses_desc_t none = {.xyz = xyz, .radius = rad, .count = 0, .probe_radius = RP};
    ASSERT_TRUE(md_ses_patches_init(&p, &none, md_get_heap_allocator()));
    EXPECT_EQ(0u, p.spheres.count + p.num_saddles);
    md_ses_patches_free(&p);
}
