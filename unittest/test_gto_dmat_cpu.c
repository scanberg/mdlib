// md_gto_dmat: a density matrix in tiles of the AO pairs that meet, in double on the CPU (no GPU).
//
//   gto_dmat_cpu.matches_file_matrix   h2o, amide and mol: the tiles built from the orbitals against the density
//                                      matrix VeloxChem wrote (its D, read raw from the file), every kept entry
//   gto_dmat_cpu.pattern_keeps_what_meets  mol, a sparse pattern (cutoff 1e-2): every AO pair whose shells meet is
//                                      kept and equal to the matrix; any other pair is 0 or kept in a tile with one
//   gto_dmat_cpu.signed_weights        a set of orbitals and its negation: D - D is 0 to rounding; -w is -D exactly
//   gto_dmat_cpu.executor_bitwise      the build and the evaluation on threads and shuffled: bitwise the calling
//                                      thread's
//   gto_dmat_cpu.rows_of_a_matrix      the tiles of a matrix over the spherical AOs, not symmetric and in another order,
//                                      all at once and in blocks of rows, against the whole one over the Cartesian AOs
//   gto_dmat_cpu.words_and_back        tiles as words, and back for the same atoms, and for no others
//   gto_dmat_cpu.evaluate_matches_matrix  mol: rho, its gradient and tau at points from the tiles against the whole
//                                      matrix with every AO (qm_test_ao_at), and ELF / LOL against md_qm_elf_evaluate
//                                      (at a negligible cutoff within its rounding; at 1e-7 within what the cutoff
//                                      leaves out)

#include "utest.h"
#include "vlx_test_util.h"
#include "test_executor.h"

#include <md_gto.h>
#include <md_gto_dmat.h>
#include <md_qm.h>
#include <core/md_allocator.h>
#include <core/md_pack.h>

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct dc_src_t {
    vlx_test_t     t;
    md_gto_basis_t basis;
    float*         xyz;             // bohr, per atom
    size_t         num_atoms, num_ao, num_mo;
    double*        rows;            // the SCF density's orbitals: num_mo x num_ao, the basis order
    double*        w;
    double*        D;               // the same as a matrix, num_ao x num_ao
} dc_src_t;

static bool dc_load(dc_src_t* s, const char* file) {
    memset(s, 0, sizeof(*s));
    char path[512];
    snprintf(path, sizeof(path), MD_UNITTEST_DATA_DIR "/vlx/%s", file);
    if (!vlx_test_load(&s->t, md_str_from_cstr(path), MD_MEGABYTES(256))) return false;
    if (!qm_test_basis(&s->basis, &s->t)) return false;
    s->num_atoms = s->t.sys.atom.count;
    s->xyz = (float*)malloc(sizeof(float) * 3 * s->num_atoms);
    if (vlx_test_atom_xyz_bohr(s->xyz, 3 * s->num_atoms, &s->t) != s->num_atoms) return false;
    s->num_mo = md_qm_density_orbitals(&s->rows, &s->w, &s->num_ao, &s->t.sys, MD_STR_LIT("orbital/total/density"), md_get_heap_allocator());
    if (s->num_mo == 0 || s->num_ao != md_gto_basis_num_ao(&s->basis)) return false;
    s->D = (double*)malloc(sizeof(double) * s->num_ao * s->num_ao);
    return s->D && md_gto_density_from_orbitals(s->D, s->rows, s->num_ao, 1, s->w, s->num_mo, s->num_ao, NULL);
}

static void dc_free(dc_src_t* s) {
    if (s->rows) md_free(md_get_heap_allocator(), s->rows, sizeof(double) * s->num_mo * s->num_ao);
    if (s->w) md_free(md_get_heap_allocator(), s->w, sizeof(double) * s->num_mo);
    free(s->D);
    free(s->xyz);
    qm_test_free(&s->t);
}

static bool dc_init(md_gto_dmat_t* dm, const dc_src_t* s, double cutoff, double margin) {
    const md_gto_dmat_desc_t desc = { .basis = &s->basis, .atom_xyz = s->xyz, .cutoff = cutoff, .margin = margin };
    return md_gto_dmat_init(dm, &desc, md_get_heap_allocator());
}

UTEST(gto_dmat_cpu, matches_whole_matrix) {
    static const char* files[] = { "h2o.h5", "amide.h5", "mol.h5" };
    for (int fi = 0; fi < 3; ++fi) {
        dc_src_t s;
        ASSERT_TRUE(dc_load(&s, files[fi]));
        size_t n = 0;
        // The whole matrix of the same orbitals (VeloxChem's own D agrees with it to 1e-12: test_vlx's
        // file_density_is_the_orbitals)
        const double* F = qm_test_density(&s.t, MD_STR_LIT("orbital/total/density"), &n);
        ASSERT_TRUE(F != NULL);
        ASSERT_EQ(n, s.num_ao);
        md_gto_dmat_t dm;
        ASSERT_TRUE(dc_init(&dm, &s, 1.0e-7, 1.0));
        ASSERT_TRUE(md_gto_dmat_build(&dm, s.rows, s.num_ao, 1, s.w, s.num_mo, NULL));
        double d = 0.0, m = 0.0;
        size_t kept = 0;
        for (uint32_t i = 0; i < s.num_ao; ++i) {
            for (uint32_t j = 0; j < s.num_ao; ++j) {
                const double v = md_gto_dmat_at(&dm, i, j);
                m = fmax(m, fabs(F[(size_t)i * n + j]));
                if (v == 0.0) continue;
                ++kept;
                d = fmax(d, fabs(v - F[(size_t)i * n + j]));
            }
        }
        printf("  %s: %zu AOs, %llu tile pairs; the %zu entries kept against the whole D: max |diff| %.2e (max |D| %.3g)\n",
               files[fi], s.num_ao, (unsigned long long)dm.num_tiles, kept, d, m);
        EXPECT_LT(d, 1.0e-9 * m);
        md_gto_dmat_free(&dm);
        dc_free(&s);
    }
}

// The shells of AO i (by the basis' AO order) as an index, and whether shells meet as the pattern defines it
static void dc_ao_shells(uint32_t* ao_shell, const md_gto_basis_t* b) {
    uint32_t n = 0;
    for (uint32_t s = 0; s < b->num_shells; ++s) for (uint32_t c = 0; c < md_gto_num_cart_ao(b->shells[s].l); ++c) ao_shell[n++] = s;
}

UTEST(gto_dmat_cpu, pattern_keeps_what_meets) {
    dc_src_t s;
    ASSERT_TRUE(dc_load(&s, "mol.h5"));
    const double cutoff = 1.0e-2, margin = 0.0;
    md_gto_dmat_t dm;
    ASSERT_TRUE(dc_init(&dm, &s, cutoff, margin));
    ASSERT_TRUE(md_gto_dmat_build(&dm, s.rows, s.num_ao, 1, s.w, s.num_mo, NULL));
    const uint64_t total = (uint64_t)dm.nt * (dm.nt + 1) / 2;
    printf("  mol at %.0e: %llu of %llu tile pairs\n", cutoff, (unsigned long long)dm.num_tiles, (unsigned long long)total);
    EXPECT_LT(dm.num_tiles, total);     // sparse, or the test tests nothing
    uint32_t* ao_shell = (uint32_t*)malloc(sizeof(uint32_t) * s.num_ao);
    float* r = (float*)malloc(sizeof(float) * s.basis.num_shells);
    dc_ao_shells(ao_shell, &s.basis);
    md_gto_basis_shell_radii(r, &s.basis, cutoff);
    size_t meet = 0, wrong = 0;
    for (uint32_t i = 0; i < s.num_ao; ++i) {
        for (uint32_t j = 0; j < s.num_ao; ++j) {
            const uint32_t a = ao_shell[i], b = ao_shell[j];
            const float* p = s.xyz + 3 * s.basis.shells[a].atom_idx;
            const float* q = s.xyz + 3 * s.basis.shells[b].atom_idx;
            const double dx = p[0] - q[0], dy = p[1] - q[1], dz = p[2] - q[2];
            const double lim = (double)r[a] + (double)r[b] + margin;
            const bool meets = r[a] > 0.0f && r[b] > 0.0f && dx * dx + dy * dy + dz * dz <= lim * lim;
            const double v = md_gto_dmat_at(&dm, i, j), ref = s.D[(size_t)i * s.num_ao + j];
            meet += meets;
            // kept: the matrix to rounding (the tile holds its whole block); not kept: 0
            if (meets ? fabs(v - ref) > 1.0e-12 : (v != 0.0 && fabs(v - ref) > 1.0e-12)) ++wrong;
        }
    }
    printf("  %zu of %zu AO pairs meet; %zu wrong\n", meet, s.num_ao * s.num_ao, wrong);
    EXPECT_EQ(wrong, (size_t)0);
    free(ao_shell);
    free(r);
    md_gto_dmat_free(&dm);
    dc_free(&s);
}

UTEST(gto_dmat_cpu, signed_weights) {
    dc_src_t s;
    ASSERT_TRUE(dc_load(&s, "mol.h5"));
    md_gto_dmat_t a, b;
    ASSERT_TRUE(dc_init(&a, &s, 1.0e-7, 1.0));
    ASSERT_TRUE(dc_init(&b, &s, 1.0e-7, 1.0));
    // the orbitals twice, with w and -w: a difference of a density with itself
    double* rows2 = (double*)malloc(sizeof(double) * 2 * s.num_mo * s.num_ao);
    double* w2 = (double*)malloc(sizeof(double) * 2 * s.num_mo);
    memcpy(rows2, s.rows, sizeof(double) * s.num_mo * s.num_ao);
    memcpy(rows2 + s.num_mo * s.num_ao, s.rows, sizeof(double) * s.num_mo * s.num_ao);
    for (size_t k = 0; k < s.num_mo; ++k) { w2[k] = s.w[k]; w2[s.num_mo + k] = -s.w[k]; }
    ASSERT_TRUE(md_gto_dmat_build(&a, rows2, s.num_ao, 1, w2, 2 * s.num_mo, NULL));
    ASSERT_TRUE(md_gto_dmat_build(&b, s.rows, s.num_ao, 1, s.w, s.num_mo, NULL));
    double zero = 0.0, m = 0.0;
    for (uint64_t e = 0; e < 256 * a.num_tiles; ++e) { zero = fmax(zero, fabs(a.tiles[e])); m = fmax(m, fabs(b.tiles[e])); }
    printf("  D - D: max |entry| %.2e (max |D| %.3g)\n", zero, m);
    EXPECT_LT(zero, 1.0e-13 * m);
    for (size_t k = 0; k < s.num_mo; ++k) w2[k] = -s.w[k];
    ASSERT_TRUE(md_gto_dmat_build(&a, s.rows, s.num_ao, 1, w2, s.num_mo, NULL));
    bool neg = true;
    for (uint64_t e = 0; e < 256 * a.num_tiles; ++e) neg &= a.tiles[e] == -b.tiles[e];
    EXPECT_TRUE(neg);
    free(rows2);
    free(w2);
    md_gto_dmat_free(&a);
    md_gto_dmat_free(&b);
    dc_free(&s);
}

// Points around the molecule: around atoms taken in a stride, at a few distances, on a Fibonacci sphere each
static size_t dc_points(float* pts, size_t want, const dc_src_t* s) {
    static const float dist[] = { 0.3f, 0.9f, 1.6f, 2.5f, 4.0f };
    size_t n = 0;
    for (size_t k = 0; n < want; ++k) {
        const size_t a = (k * 7) % s->num_atoms;
        const float r = dist[k % 5];
        const double z = 1.0 - 2.0 * ((double)(k % 61) + 0.5) / 61.0, ph = 2.399963229728653 * (double)k;
        const double rr = sqrt(fmax(0.0, 1.0 - z * z));
        pts[3 * n + 0] = s->xyz[3 * a + 0] + r * (float)(rr * cos(ph));
        pts[3 * n + 1] = s->xyz[3 * a + 1] + r * (float)(rr * sin(ph));
        pts[3 * n + 2] = s->xyz[3 * a + 2] + r * (float)z;
        ++n;
    }
    return n;
}

UTEST(gto_dmat_cpu, rows_of_a_matrix) {
    static const char* files[] = { "amide.h5", "mol.h5" };
    for (int fi = 0; fi < 2; ++fi) {
        dc_src_t s;
        ASSERT_TRUE(dc_load(&s, files[fi]));
        const size_t n = md_gto_basis_num_sph_ao(&s.basis), nc = s.num_ao;
        double* M    = (double*)malloc(sizeof(double) * n * n);     // in the order of the basis
        double* P    = (double*)malloc(sizeof(double) * n * n);     // and in that of perm
        double* C    = (double*)malloc(sizeof(double) * nc * nc);
        int*    perm = (int*)malloc(sizeof(int) * n);
        uint32_t seed = 12345u;
        for (size_t i = 0; i < n * n; ++i) {
            seed = seed * 1664525u + 1013904223u;
            M[i] = (double)(seed >> 8) / 16777216.0 - 0.5;
        }
        for (size_t i = 0; i < n; ++i) perm[i] = (int)((i * 101 + 3) % n);
        ASSERT_TRUE(n % 101 != 0);
        for (size_t i = 0; i < n; ++i) for (size_t j = 0; j < n; ++j) P[(size_t)perm[i] * n + (size_t)perm[j]] = M[i * n + j];
        ASSERT_EQ(md_gto_sph_to_cart_matrix(C, M, &s.basis), nc);

        test_executor_t ex[2] = { test_executor_threads(4), test_executor_shuffled(3) };
        md_gto_dmat_t a, b;
        // Half of the tiles or so, and all of them
        for (int sparse = 0; sparse < 2; ++sparse) {
            ASSERT_TRUE(dc_init(&a, &s, sparse ? 1.0e-2 : 1.0e-300, sparse ? 0.0 : 1.0e6));
            ASSERT_TRUE(md_gto_dmat_init_like(&b, &a, md_get_heap_allocator()));
            ASSERT_TRUE(md_gto_dmat_clear(&a));
            ASSERT_TRUE(md_gto_dmat_add_sph_rows(&a, &s.basis, M, 0, n, NULL, NULL));
            double worst = 0.0;
            for (uint32_t i = 0; i < nc; ++i) for (uint32_t j = 0; j < nc; ++j) {
                if (md_gto_dmat_find(&a, MD_MIN(a.tao[i], a.tao[j]) / 16, MD_MAX(a.tao[i], a.tao[j]) / 16) < 0) continue;
                worst = MD_MAX(worst, fabs(md_gto_dmat_at(&a, i, j) - 0.5 * (C[i * nc + j] + C[j * nc + i])));
            }
            EXPECT_LT(worst, 1.0e-13);
            for (int x = 0; x < 2; ++x) {
                ASSERT_TRUE(md_gto_dmat_clear(&b));
                ASSERT_TRUE(md_gto_dmat_add_sph_rows(&b, &s.basis, M, 0, n, NULL, test_executor(&ex[x])));
                EXPECT_EQ(memcmp(a.tiles, b.tiles, sizeof(double) * 256 * a.num_tiles), 0);
            }
            // In blocks of rows, the last ones first
            for (size_t block = 1; block < n; block = block * 6 + 1) {
                ASSERT_TRUE(md_gto_dmat_clear(&b));
                for (size_t end = n; end > 0;) {
                    const size_t num = MD_MIN(block, end);
                    end -= num;
                    ASSERT_TRUE(md_gto_dmat_add_sph_rows(&b, &s.basis, P + end * n, end, num, perm, test_executor(&ex[0])));
                }
                worst = 0.0;
                for (size_t i = 0; i < 256 * a.num_tiles; ++i) worst = MD_MAX(worst, fabs(a.tiles[i] - b.tiles[i]));
                EXPECT_LT(worst, 1.0e-13);
            }
            // Past the end, and a row that there is not
            EXPECT_FALSE(md_gto_dmat_add_sph_rows(&b, &s.basis, M, 1, n, NULL, NULL));
            perm[n / 2] += (int)n;
            EXPECT_FALSE(md_gto_dmat_add_sph_rows(&b, &s.basis, M, 0, n, perm, NULL));
            perm[n / 2] -= (int)n;
            md_gto_dmat_free(&a);
            md_gto_dmat_free(&b);
        }
        free(M); free(P); free(C); free(perm);
        dc_free(&s);
    }
}

UTEST(gto_dmat_cpu, words_and_back) {
    md_allocator_i* alloc = md_get_heap_allocator();
    dc_src_t s, other;
    ASSERT_TRUE(dc_load(&s, "mol.h5"));
    ASSERT_TRUE(dc_load(&other, "amide.h5"));
    const double step = ldexp(1.0, -20);
    md_gto_dmat_t a, b;
    // Not all tiles, and with a margin at which one more is just kept, or not
    double lo = 0.25, hi = 1.25;
    ASSERT_TRUE(dc_init(&a, &s, 1.0e-2, lo));
    const uint64_t fewest = a.num_tiles;
    md_gto_dmat_free(&a);
    for (int i = 0; i < 16; ++i) {
        ASSERT_TRUE(dc_init(&a, &s, 1.0e-2, 0.5 * (lo + hi)));
        if (a.num_tiles > fewest) hi = 0.5 * (lo + hi); else lo = 0.5 * (lo + hi);
        md_gto_dmat_free(&a);
    }
    ASSERT_TRUE(dc_init(&a, &s, 1.0e-2, lo));
    EXPECT_EQ(md_gto_dmat_pack_size(&a, step), 0u);                 // none yet
    ASSERT_TRUE(md_gto_dmat_build(&a, s.rows, s.num_ao, 1, s.w, s.num_mo, NULL));
    ASSERT_LT(a.num_tiles, (uint64_t)a.nt * (a.nt + 1) / 2);
    const size_t size = md_gto_dmat_pack_size(&a, step);
    ASSERT_GT(size, 0u);
    EXPECT_LT(size * 4, 256 * a.num_tiles * 3);                     // less than three bytes an entry
    uint32_t* w = (uint32_t*)malloc(sizeof(uint32_t) * (size + 1));
    w[size] = 0xCAFEF00Du;
    md_gto_dmat_pack(w, &a, step);
    EXPECT_EQ(w[size], 0xCAFEF00Du);

    ASSERT_TRUE(md_gto_dmat_unpack(&b, &s.basis, s.xyz, 0, w, size, alloc));
    EXPECT_TRUE(md_gto_dmat_same_pattern(&a, &b));
    EXPECT_EQ(a.cutoff, b.cutoff);
    EXPECT_EQ(a.margin, b.margin);
    double worst = 0.0;
    for (size_t i = 0; i < 256 * a.num_tiles; ++i) worst = fmax(worst, fabs(a.tiles[i] - b.tiles[i]));
    EXPECT_LE(worst, 0.5 * step);
    EXPECT_GT(worst, 0.4 * step);
    md_gto_dmat_free(&b);

    // where they are to within how they were written somewhere, and some pairs of them no longer meet, or do now
    float* xyz = (float*)malloc(sizeof(float) * 3 * s.num_atoms);
    uint64_t changed = 0;
    for (int k = 0; k < 40; ++k) {
        for (size_t i = 0; i < 3 * s.num_atoms; ++i) xyz[i] = s.xyz[i] + 5.0e-4f * sinf((float)(7 * i + 31 * k));
        ASSERT_TRUE(md_gto_dmat_unpack(&b, &s.basis, xyz, 0, w, size, alloc));
        for (uint32_t i = 0; i < b.nt; ++i) for (uint64_t e = b.row_ptr[i]; e < b.row_ptr[i + 1]; ++e) {
            const int64_t was = md_gto_dmat_find(&a, i, b.cols[e]);
            double off = 0.0;
            for (int q = 0; q < 256; ++q) off = fmax(off, fabs(b.tiles[256 * e + q] - (was < 0 ? 0.0 : a.tiles[256 * was + q])));
            ASSERT_LE(off, 0.5 * step);
            changed += was < 0;
        }
        changed += !md_gto_dmat_same_pattern(&a, &b);
        md_gto_dmat_free(&b);
    }
    EXPECT_GT(changed, 0u);

    // nothing else is taken for them
    memcpy(xyz, s.xyz, sizeof(float) * 3 * s.num_atoms);
    xyz[5] += 2.0e-3f;
    EXPECT_FALSE(md_gto_dmat_unpack(&b, &s.basis, xyz, 0, w, size, alloc));
    EXPECT_TRUE(b.tiles == NULL && b.perm == NULL);
    EXPECT_FALSE(md_gto_dmat_unpack(&b, &other.basis, other.xyz, 0, w, size, alloc));
    EXPECT_FALSE(md_gto_dmat_unpack(&b, &s.basis, s.xyz, 0, w, size - 1, alloc));
    EXPECT_FALSE(md_gto_dmat_unpack(&b, &s.basis, s.xyz, 0, w, 5, alloc));
    EXPECT_FALSE(md_gto_dmat_unpack(&b, &s.basis, s.xyz, 0, NULL, 0, alloc));
    const size_t cols = size - md_pack_size(a.tiles, 256 * a.num_tiles, 256, step) - a.num_tiles;
    for (size_t at = 0; at < cols + 1; at += at < 12 ? 1 : cols - 12) {          // any of the head but the cutoff, the margin and the step's last digits, and a column
        if (at >= 6 && at < 11) continue;
        const uint32_t was = w[at];
        w[at] = 0xFFFFFFF0u;
        EXPECT_FALSE(md_gto_dmat_unpack(&b, &s.basis, s.xyz, 0, w, size, alloc));
        w[at] = was;
    }
    EXPECT_TRUE(md_gto_dmat_unpack(&b, &s.basis, s.xyz, 0, w, size, alloc));
    md_gto_dmat_free(&b);
    printf("  %zu tiles, %.1f kB and %.1f as floats\n", (size_t)a.num_tiles, size * 4e-3, 256 * a.num_tiles * 4e-3);
    md_gto_dmat_free(&a);
    free(xyz);
    free(w);
    dc_free(&s);
    dc_free(&other);
}

UTEST(gto_dmat_cpu, executor_bitwise) {
    dc_src_t s;
    ASSERT_TRUE(dc_load(&s, "mol.h5"));
    enum { NP = 512 };
    float* pts = (float*)malloc(sizeof(float) * 3 * NP);
    dc_points(pts, NP, &s);
    test_executor_t ex[2] = { test_executor_threads(4), test_executor_shuffled(3) };
    md_gto_dmat_t ref;
    ASSERT_TRUE(dc_init(&ref, &s, 1.0e-7, 1.0));
    ASSERT_TRUE(md_gto_dmat_build(&ref, s.rows, s.num_ao, 1, s.w, s.num_mo, NULL));
    double* out[2][3];
    for (int k = 0; k < 2; ++k) {
        out[k][0] = (double*)malloc(sizeof(double) * NP);
        out[k][1] = (double*)malloc(sizeof(double) * 3 * NP);
        out[k][2] = (double*)malloc(sizeof(double) * NP);
    }
    ASSERT_EQ(md_gto_dmat_evaluate(out[0][0], out[0][1], out[0][2], &ref, &s.basis, s.xyz, 0, pts, NP, 0, NULL), (size_t)NP);
    for (int x = 0; x < 2; ++x) {
        md_gto_dmat_t dm;
        ASSERT_TRUE(dc_init(&dm, &s, 1.0e-7, 1.0));
        const md_executor_t* exe = test_executor(&ex[x]);
        ASSERT_TRUE(md_gto_dmat_build(&dm, s.rows, s.num_ao, 1, s.w, s.num_mo, exe));
        EXPECT_EQ(memcmp(dm.tiles, ref.tiles, sizeof(double) * 256 * ref.num_tiles), 0);
        ASSERT_EQ(md_gto_dmat_evaluate(out[1][0], out[1][1], out[1][2], &dm, &s.basis, s.xyz, 0, pts, NP, 0, exe), (size_t)NP);
        EXPECT_EQ(memcmp(out[0][0], out[1][0], sizeof(double) * NP), 0);
        EXPECT_EQ(memcmp(out[0][1], out[1][1], sizeof(double) * 3 * NP), 0);
        EXPECT_EQ(memcmp(out[0][2], out[1][2], sizeof(double) * NP), 0);
        md_gto_dmat_free(&dm);
    }
    for (int k = 0; k < 2; ++k) for (int j = 0; j < 3; ++j) free(out[k][j]);
    free(pts);
    md_gto_dmat_free(&ref);
    dc_free(&s);
}

// The tiles of a density built from its orbitals read a block at a time (md_qm_density_dmat_build: blocks of 7 and 64
// orbitals, and the default, one) are those of md_gto_dmat_build over all of them at once, bit for bit, for the total
// and alpha densities; and of an excited state's factors (amide's first state, attachment). A zero density (a closed
// shell's difference) builds nothing.
UTEST(gto_dmat_cpu, density_build_in_blocks_is_the_whole_build) {
    static const char* files[] = { "h2o.h5", "amide.h5", "mol.h5" };
    test_executor_t ex = test_executor_threads(3);
    for (int fi = 0; fi < 3; ++fi) {
        dc_src_t s;
        ASSERT_TRUE(dc_load(&s, files[fi]));
        static const md_str_t paths[2] = { MD_STR_INIT("orbital/total/density"), MD_STR_INIT("orbital/alpha/density") };
        for (int p = 0; p < 2; ++p) {
            double *rows = NULL, *w = NULL;
            size_t na = 0;
            const size_t count = md_qm_density_orbitals(&rows, &w, &na, &s.t.sys, paths[p], md_get_heap_allocator());
            ASSERT_TRUE(count > 0);
            md_gto_dmat_t ref;
            ASSERT_TRUE(dc_init(&ref, &s, 1.0e-7, 1.0));
            ASSERT_TRUE(md_gto_dmat_build(&ref, rows, na, 1, w, count, NULL));
            static const size_t blocks[3] = { 7, 64, 0 };
            for (int b = 0; b < 3; ++b) {
                md_gto_dmat_t dm;
                ASSERT_TRUE(dc_init(&dm, &s, 1.0e-7, 1.0));
                EXPECT_EQ(count, md_qm_density_dmat_build(&dm, &s.t.sys, paths[p], NULL, blocks[b], b == 1 ? test_executor(&ex) : NULL));
                EXPECT_EQ(0, memcmp(dm.tiles, ref.tiles, sizeof(double) * 256 * ref.num_tiles));
                md_gto_dmat_free(&dm);
            }
            md_gto_dmat_free(&ref);
            md_free(md_get_heap_allocator(), rows, sizeof(double) * count * na);
            md_free(md_get_heap_allocator(), w, sizeof(double) * count);
        }
        // the difference of a restricted calculation: nothing
        md_gto_dmat_t dm;
        ASSERT_TRUE(dc_init(&dm, &s, 1.0e-7, 1.0));
        EXPECT_EQ(0u, md_qm_density_dmat_build(&dm, &s.t.sys, MD_STR_LIT("orbital/difference/density"), NULL, 0, NULL));
        md_gto_dmat_free(&dm);

        // an excited state's factors
        const md_str_t att = MD_STR_LIT("vlx/rsp/transition_density/attachment");
        if (md_qm_density_factors_available(&s.t.sys, att)) {
            const md_attribute_slice_t first = md_attribute_slice_1(0);
            double *rows = NULL, *w = NULL;
            size_t na = 0;
            const size_t count = md_qm_density_factors(&rows, &w, &na, &s.t.sys, att, &first, md_get_heap_allocator());
            ASSERT_TRUE(count > 0);
            md_gto_dmat_t ref, got;
            ASSERT_TRUE(dc_init(&ref, &s, 1.0e-7, 1.0));
            ASSERT_TRUE(dc_init(&got, &s, 1.0e-7, 1.0));
            ASSERT_TRUE(md_gto_dmat_build(&ref, rows, na, 1, w, count, NULL));
            EXPECT_EQ(count, md_qm_density_dmat_build(&got, &s.t.sys, att, &first, 0, NULL));
            EXPECT_EQ(0, memcmp(got.tiles, ref.tiles, sizeof(double) * 256 * ref.num_tiles));
            printf("  %s: the attachment density of state 1, %zu factors\n", files[fi], count);
            md_gto_dmat_free(&ref);
            md_gto_dmat_free(&got);
            md_free(md_get_heap_allocator(), rows, sizeof(double) * count * na);
            md_free(md_get_heap_allocator(), w, sizeof(double) * count);
        }
        dc_free(&s);
    }
}

// The average local ionization energy's numerator in tiles (md_qm_alie_dmat_build, blocks of 5 orbitals and the
// default) is md_gto_dmat_build of md_qm_alie_orbitals' rows at their energy weights, bit for bit; its floor the
// smallest ratio of those weights to the occupations (|e_HOMO|); its denominator's weights the total density's.
UTEST(gto_dmat_cpu, alie_numerator_in_blocks_is_the_whole_build) {
    static const char* files[] = { "h2o.h5", "mol.h5" };
    for (int fi = 0; fi < 2; ++fi) {
        dc_src_t s;
        ASSERT_TRUE(dc_load(&s, files[fi]));
        double *rows = NULL, *w = NULL, *we = NULL;
        size_t na = 0;
        const size_t count = md_qm_alie_orbitals(&rows, &w, &we, &na, &s.t.sys, md_get_heap_allocator());
        ASSERT_TRUE(count > 0);
        double lowest = 1.0e300;
        for (size_t k = 0; k < count; ++k) lowest = fmin(lowest, we[k] / w[k]);
        EXPECT_EQ(count, md_qm_density_factor_count(&s.t.sys, MD_STR_LIT("orbital/total/density"), NULL, NULL));
        md_gto_dmat_t ref;
        ASSERT_TRUE(dc_init(&ref, &s, 1.0e-7, 1.0));
        ASSERT_TRUE(md_gto_dmat_build(&ref, rows, na, 1, we, count, NULL));
        static const size_t blocks[2] = { 5, 0 };
        for (int b = 0; b < 2; ++b) {
            md_gto_dmat_t dm;
            ASSERT_TRUE(dc_init(&dm, &s, 1.0e-7, 1.0));
            double fl = 0.0;
            EXPECT_EQ(count, md_qm_alie_dmat_build(&dm, &fl, &s.t.sys, blocks[b], NULL));
            EXPECT_EQ(0, memcmp(dm.tiles, ref.tiles, sizeof(double) * 256 * ref.num_tiles));
            EXPECT_EQ(lowest, fl);
            md_gto_dmat_free(&dm);
        }
        printf("  %s: the ALIE numerator of %zu orbitals, |e_HOMO| %.4f Eh\n", files[fi], count, lowest);
        md_gto_dmat_free(&ref);
        md_free(md_get_heap_allocator(), rows, sizeof(double) * count * na);
        md_free(md_get_heap_allocator(), w, sizeof(double) * count);
        md_free(md_get_heap_allocator(), we, sizeof(double) * count);
        dc_free(&s);
    }
}

UTEST(gto_dmat_cpu, evaluate_matches_matrix) {
    dc_src_t s;
    ASSERT_TRUE(dc_load(&s, "mol.h5"));
    enum { NP = 400 };
    float* pts = (float*)malloc(sizeof(float) * 3 * NP);
    dc_points(pts, NP, &s);
    const size_t n = s.num_ao;
    double* ao = (double*)malloc(sizeof(double) * n);
    double* aog = (double*)malloc(sizeof(double) * 3 * n);
    double* rho = (double*)malloc(sizeof(double) * NP);
    double* grad = (double*)malloc(sizeof(double) * 3 * NP);
    double* tau = (double*)malloc(sizeof(double) * NP);
    // a cutoff far below what matters, so that the screening leaves out nothing measurable: the tiles' own error
    md_gto_dmat_t dm;
    ASSERT_TRUE(dc_init(&dm, &s, 1.0e-14, 0.0));
    ASSERT_TRUE(md_gto_dmat_build(&dm, s.rows, n, 1, s.w, s.num_mo, NULL));
    ASSERT_EQ(md_gto_dmat_evaluate(rho, grad, tau, &dm, &s.basis, s.xyz, 0, pts, NP, 0, NULL), (size_t)NP);
    double e_rho = 0.0, e_g = 0.0, e_tau = 0.0, m_rho = 0.0, m_g = 0.0, m_tau = 0.0;
    for (size_t p = 0; p < NP; ++p) {
        const double x[3] = { pts[3 * p], pts[3 * p + 1], pts[3 * p + 2] };
        qm_test_ao_at(ao, aog, &s.basis, s.xyz, x);
        double r = 0.0, g[3] = { 0, 0, 0 }, t = 0.0;
        for (size_t i = 0; i < n; ++i) {
            double u = 0.0, ug[3] = { 0, 0, 0 };
            for (size_t j = 0; j < n; ++j) {
                const double d = s.D[i * n + j];
                u += d * ao[j];
                for (int q = 0; q < 3; ++q) ug[q] += d * aog[3 * j + q];
            }
            r += ao[i] * u;
            for (int q = 0; q < 3; ++q) { g[q] += 2.0 * aog[3 * i + q] * u; t += 0.5 * aog[3 * i + q] * ug[q]; }
        }
        e_rho = fmax(e_rho, fabs(rho[p] - r));
        e_tau = fmax(e_tau, fabs(tau[p] - t));
        m_rho = fmax(m_rho, fabs(r));
        m_tau = fmax(m_tau, fabs(t));
        for (int q = 0; q < 3; ++q) { e_g = fmax(e_g, fabs(grad[3 * p + q] - g[q])); m_g = fmax(m_g, fabs(g[q])); }
    }
    printf("  mol, %d points, against the whole matrix: max |diff| rho %.2e (of %.3g), grad %.2e (of %.3g), tau %.2e (of %.3g)\n",
           NP, e_rho, m_rho, e_g, m_g, e_tau, m_tau);
    EXPECT_LT(e_rho, 1.0e-11 * m_rho);
    EXPECT_LT(e_g, 1.0e-11 * m_g);
    EXPECT_LT(e_tau, 1.0e-11 * m_tau);
    md_gto_dmat_free(&dm);

    // ELF and LOL from the tiles against the orbitals' (md_qm_elf_evaluate, every AO): at a negligible cutoff within
    // that reference's own rounding (its tau is over the derivative basis, whose coefficients a_p c_p are floats:
    // 6e-8 relative); at 1e-7, viamd's for ELF and LOL, within what that cutoff leaves out
    double* elf = (double*)malloc(sizeof(double) * NP);
    double* lol = (double*)malloc(sizeof(double) * NP);
    ASSERT_EQ(md_qm_elf_evaluate(elf, lol, pts, NP, 0, &s.t.sys, s.xyz, 0, 0.0, MD_QM_ELF_D_MIN), (size_t)NP);
    static const double cutoffs[2] = { 1.0e-14, 1.0e-7 }, tol_elf[2] = { 1.0e-6, 2.0e-5 }, tol_lol[2] = { 1.0e-7, 2.0e-6 };
    for (int c = 0; c < 2; ++c) {
        ASSERT_TRUE(dc_init(&dm, &s, cutoffs[c], 1.0));
        ASSERT_TRUE(md_gto_dmat_build(&dm, s.rows, n, 1, s.w, s.num_mo, NULL));
        ASSERT_EQ(md_gto_dmat_evaluate(rho, grad, tau, &dm, &s.basis, s.xyz, 0, pts, NP, 0, NULL), (size_t)NP);
        double e_elf = 0.0, e_lol = 0.0;
        size_t counted = 0;
        for (size_t p = 0; p < NP; ++p) {
            if (!(rho[p] > 1.0e-3)) continue;
            const double g2 = grad[3 * p] * grad[3 * p] + grad[3 * p + 1] * grad[3 * p + 1] + grad[3 * p + 2] * grad[3 * p + 2];
            e_elf = fmax(e_elf, fabs(md_qm_elf_closed_shell(rho[p], g2, tau[p], 0.0, MD_QM_ELF_D_MIN) - elf[p]));
            e_lol = fmax(e_lol, fabs(md_qm_lol_closed_shell(rho[p], tau[p], 0.0) - lol[p]));
            ++counted;
        }
        printf("  ELF and LOL at %.0e where rho > 1e-3 (%zu points): max |diff| %.2e, %.2e\n", cutoffs[c], counted, e_elf, e_lol);
        EXPECT_GT(counted, (size_t)NP / 4);
        EXPECT_LT(e_elf, tol_elf[c]);
        EXPECT_LT(e_lol, tol_lol[c]);
        md_gto_dmat_free(&dm);
    }
    free(elf);
    free(lol);
    free(ao); free(aog); free(rho); free(grad); free(tau); free(pts);
    dc_free(&s);
}
