// md_benchmark gto: densities, orbitals, ELF and LOL of a quantum chemistry file on a grid, on the GPU as viamd evaluates
// them and on the CPU.
//
//   density    Phi, then a symmetric GEMM on the shared GEMM core (gto_gemm_core.slang)
//   elf, lol   Phi with gradients, a symmetric GEMM of four rows a voxel per spin on the core, then the finish
//   orbitals   the sum of psi^2 of the --orbitals highest occupied: MD_GTO_GPU_ORBITAL_ALGO_SHELL (8 a pass), _GEMM
//              (Phi, then Phi x C on the core)
//   dmat       the density matrix's tiles built from the density's orbitals (md_gto_gpu_dmat_build, on the core): the GPU
//              time of the build's submission (the orbitals' upload and the kernel), and the wall time, packing included
//   (cpu)      16^3 voxels of the grid's middle, the densest part, in double: the density from its tiles
//              (md_gto_dmat_evaluate) and the highest occupied orbital (md_gto_iso_field_evaluate), on one thread each
//
// On the GPU through a dmat (md_gto_gpu_dmat, margin 1 bohr), ELF and LOL with rho_min 0 and MD_QM_ELF_D_MIN, the
// density's basis at 1e-6 and ELF's at 1e-7 (viamd's ES_LOCALIZATION_CUTOFF). Each configuration runs once untimed (the
// kernels' creation, the driver's compilation), then --reps times; the time is the launch to the stream's completion
// (the counting pass, its read back, every piece). Each output is checked against the CPU in double at CHECK_SAMPLES
// voxels spread over the grid (check_t), so that a wrong result on some GPU shows next to its time.
//
// MD_GTO_GEMM_PROFILE=1 (with --verbose) splits each GEMM run into its passes (count+plan, phi+dgather, gemm), each
// waited for: the totals are then not the normal ones.
//
//   md_benchmark gto [--h bohr] [--margin bohr] [--plane] [--spins 1|2] [--orbitals n] [--cutoff-density x]
//                    [--cutoff-elf x] [--only density,elf,lol,orbitals,dmat,cpu] [file ...]
//
//   --plane          also a grid of one layer through the centre (the 2D kernels, as viamd's slices)
//   --spins 2        ELF and LOL from two spins (D/2 each: the same values, the open-shell path's cost)

#include "bench.h"
#include "bench_qm.h"

#include <core/md_allocator.h>
#include <core/md_grid.h>
#include <core/md_os.h>
#include <core/md_unit.h>
#include <core/md_vec_math.h>
#include <md_gto.h>
#include <md_gto_dmat.h>
#include <md_gto_iso.h>
#include <md_qm.h>

#include "../unittest/qm_test_util.h"   // qm_test_ao_at: the AOs in double, the CPU reference

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct src_t {
    bench_qm_t q;
    double*    D;               // the density [num_ao][num_ao]
    double*    mo;              // the orbitals' run: num_mo rows of num_ao coefficients, the highest occupied (alpha)
    size_t     num_mo;
} src_t;

static bool src_load(bench_t* b, src_t* s, const bench_file_t* f, size_t want_mo) {
    md_memset(s, 0, sizeof(*s));
    if (!bench_qm_load(b, &s->q, f)) return false;
    size_t nd = 0;
    s->D = qm_test_total_density_of(&s->q.sys, s->q.arena, NULL, &nd, NULL);    // the whole matrix, made from the orbitals
    if (!s->D || nd != s->q.num_ao) {
        bench_error(b, "%s: no density of %zu AOs", f->name, s->q.num_ao);
        bench_qm_free(&s->q);
        return false;
    }
    const md_attributes_t* attr = &s->q.sys.attributes;
    const md_attribute_t* mo  = md_attributes_find(attr, MD_STR_LIT("orbital/alpha/coefficient"));
    const md_attribute_t* occ = md_attributes_find(attr, MD_STR_LIT("orbital/alpha/occupation"));
    if (mo && occ && want_mo > 0) {
        const size_t num = md_attribute_value_count(&occ->format);
        double* o = md_alloc(s->q.arena, sizeof(double) * num);
        md_attribute_extract_f64(o, num, attr, occ, md_attribute_slice_all(), md_unit_none());
        size_t homo = 0;
        for (size_t i = num; i-- > 0;) if (o[i] > 0.0) { homo = i; break; }
        s->num_mo = MD_MIN(want_mo, homo + 1);
        s->mo = md_alloc(s->q.arena, sizeof(double) * s->num_mo * s->q.num_ao);
        for (size_t k = 0; k < s->num_mo; ++k) {
            md_attribute_extract_f64(s->mo + k * s->q.num_ao, s->q.num_ao, attr, mo, md_attribute_slice_1((uint32_t)(homo + 1 - s->num_mo + k)), md_unit_none());
        }
    }
    return true;
}

static void run_cpu(bench_t* b, const src_t* s, const md_grid_t* grid, double cutoff) {
    enum { SLICE = 16 };
    float xyz[SLICE * SLICE * SLICE][3];
    size_t n = 0;
    int len[3], off[3];
    for (int k = 0; k < 3; ++k) {
        len[k] = MD_MIN(SLICE, grid->dim[k]);
        off[k] = (grid->dim[k] - len[k]) / 2;
    }
    for (int z = 0; z < len[2]; ++z) for (int y = 0; y < len[1]; ++y) for (int x = 0; x < len[0]; ++x, ++n) {
        xyz[n][0] = grid->origin.x + ((float)(off[0] + x) + 0.5f) * grid->spacing.x;
        xyz[n][1] = grid->origin.y + ((float)(off[1] + y) + 0.5f) * grid->spacing.y;
        xyz[n][2] = grid->origin.z + ((float)(off[2] + z) + 0.5f) * grid->spacing.z;
    }
    md_allocator_i* heap = md_get_heap_allocator();
    double* out = md_alloc(heap, sizeof(double) * n);
    if (bench_want(b, "density (cpu)")) {
        md_gto_dmat_t dm;
        const md_gto_dmat_desc_t desc = { .basis = &s->q.basis, .atom_xyz = s->q.xyz, .cutoff = cutoff, .margin = 1.0 };
        const bool ok = md_gto_dmat_init(&dm, &desc, heap) && md_gto_dmat_build(&dm, s->q.rows, s->q.num_ao, 1, s->q.weight, s->q.num_occ, NULL);
        while (bench_next(b, "density (cpu)", 0)) {
            bench_start(b);
            const size_t got = ok ? md_gto_dmat_evaluate(out, NULL, NULL, &dm, &s->q.basis, s->q.xyz, 0, xyz[0], n, 0, NULL) : 0;
            bench_stop(b);
            if (got != n) bench_error(b, "density (cpu): the evaluation failed");
        }
        md_gto_dmat_free(&dm);
    }
    if (s->num_mo && bench_want(b, "orbital (cpu)")) {
        md_gto_iso_field_t* field = md_gto_iso_field_create(&s->q.basis, s->q.xyz, 0, s->mo + (s->num_mo - 1) * s->q.num_ao, heap);
        while (bench_next(b, "orbital (cpu)", 0)) {
            if (!field) {
                bench_error(b, "orbital (cpu): no field");
                continue;
            }
            bench_start(b);
            md_gto_iso_field_evaluate(field, xyz[0], n, 0, out, NULL);
            bench_stop(b);
            bench_keep(out);
        }
        if (field) md_gto_iso_field_destroy(field);
    }
    md_free(heap, out, sizeof(double) * n);
}

#if MD_ENABLE_GPU

// What one evaluation needs on the device: a basis at a cutoff, the atoms, the dmats (one per spin), the volume
typedef struct gpu_t {
    md_gpu_stream_t    st;
    md_gto_gpu_basis_t basis;
    md_gpu_addr_t      atoms;
    md_gto_gpu_dmat_t  dmat[2];
    md_gpu_addr_t      coeff;       // the orbitals' run
    md_gpu_texture_t   tex;
    md_gpu_mem_t       rb;
    md_grid_t          grid;
    size_t             n;
} gpu_t;

static void gpu_free(gpu_t* g) {
    if (!g->st) return;
    for (int k = 0; k < 2; ++k) if (g->dmat[k]) md_gto_gpu_dmat_destroy(g->st, g->dmat[k]);
    if (g->coeff) md_gpu_free(g->st, g->coeff);
    if (g->tex) md_gpu_texture_destroy(g->tex);
    if (g->rb.gpu) md_gpu_free(g->st, g->rb.gpu);
    if (g->atoms) md_gpu_free(g->st, g->atoms);
    if (g->basis) md_gto_gpu_basis_destroy(g->st, g->basis);
    md_gpu_stream_sync(g->st);
    md_memset(g, 0, sizeof(*g));
}

static bool gpu_init(gpu_t* g, md_gpu_stream_t st, const src_t* s, const md_grid_t* grid, double cutoff, int spins, bool orbitals) {
    md_allocator_i* heap = md_get_heap_allocator();
    md_memset(g, 0, sizeof(*g));
    g->st = st;
    g->grid = *grid;
    g->n = (size_t)grid->dim[0] * grid->dim[1] * grid->dim[2];
    g->basis = md_gto_gpu_basis_create(st, &(md_gto_gpu_basis_desc_t){ .basis = &s->q.basis, .cutoff = cutoff });
    g->atoms = md_gpu_malloc(st, MD_GPU_MEM_DEVICE, md_gto_gpu_atom_buffer_size(s->q.num_atoms)).gpu;
    if (!g->basis || !g->atoms) return false;
    float* p = (float*)md_gpu_upload_begin(st, g->atoms, md_gto_gpu_atom_buffer_size(s->q.num_atoms));
    md_gto_gpu_atom_pack(p, s->q.xyz, 0, s->q.num_atoms);
    md_gpu_upload_end(st);
    if (orbitals) {
        const size_t nc = md_gto_gpu_basis_num_cgtos(g->basis);
        g->coeff = md_gpu_malloc(st, MD_GPU_MEM_DEVICE, md_gto_gpu_coeff_size_mo(s->num_mo, nc)).gpu;
        if (!g->coeff || !s->num_mo) return false;
        const double** rows = md_alloc(heap, sizeof(double*) * s->num_mo);
        for (size_t k = 0; k < s->num_mo; ++k) rows[k] = s->mo + k * s->q.num_ao;
        float* c = (float*)md_gpu_upload_begin(st, g->coeff, md_gto_gpu_coeff_size_mo(s->num_mo, nc));
        md_gto_gpu_coeff_pack_mo(c, rows, NULL, s->num_mo, nc);
        md_gpu_upload_end(st);
        md_free(heap, rows, sizeof(double*) * s->num_mo);
        spins = 0;      // no matrices
    }
    const size_t num_d = s->q.num_ao * s->q.num_ao;
    double* half = NULL;    // of two spins each has D / 2
    if (spins == 2) {
        half = md_alloc(heap, sizeof(double) * num_d);
        for (size_t i = 0; i < num_d; ++i) half[i] = 0.5 * s->D[i];
    }
    bool ok = true;
    for (int k = 0; k < spins; ++k) {
        g->dmat[k] = qm_test_gpu_dmat_from_matrix(st, &s->q.basis, s->q.xyz, 0, half ? half : s->D, cutoff, 1.0);
        ok &= g->dmat[k] != NULL;
    }
    if (half) md_free(heap, half, sizeof(double) * num_d);
    if (!ok) return false;
    g->tex = md_gpu_texture_create(st, &(md_gpu_texture_desc_t){
        .type = MD_GPU_TEX_3D, .format = MD_GPU_FORMAT_R32_FLOAT, .usage = MD_GPU_TEX_STORAGE,
        .width = (uint32_t)grid->dim[0], .height = (uint32_t)grid->dim[1], .depth_or_layers = (uint32_t)grid->dim[2],
    });
    g->rb = md_gpu_malloc(st, MD_GPU_MEM_HOST_READ, sizeof(float) * g->n);
    md_gpu_stream_sync(st);
    return g->tex && g->rb.cpu;
}

typedef enum { KIND_DENSITY, KIND_ELF, KIND_LOL, KIND_ORBITALS, KIND_DMAT, KIND_COUNT } kind_t;
static const char* kind_name[KIND_COUNT] = { "density", "elf", "lol", "orbitals", "dmat" };

// The CPU's values at CHECK_SAMPLES voxels spread over a grid (sample k at voxel (k + 1/2) n / CHECK_SAMPLES), in
// double from the AOs with no cutoff (qm_test_ao_at): the total density, ELF and LOL as the GPU's are launched (two
// equal spins, rho_min 0, MD_QM_ELF_D_MIN), and the orbitals' run. An AO whose value and gradient are all below
// 1e-12 there is left out of the sums (far below float). What every GPU output is checked against.
#define CHECK_SAMPLES 128
typedef struct check_t {
    int    num;
    size_t idx[CHECK_SAMPLES];
    double val[KIND_COUNT][CHECK_SAMPLES];
} check_t;

static void check_init(check_t* c, const src_t* s, const md_grid_t* grid) {
    md_memset(c, 0, sizeof(*c));
    const size_t n = (size_t)grid->dim[0] * grid->dim[1] * grid->dim[2], na = s->q.num_ao;
    c->num = n < CHECK_SAMPLES ? (int)n : CHECK_SAMPLES;
    md_allocator_i* heap = md_get_heap_allocator();
    double* ao = md_alloc(heap, sizeof(double) * 4 * na);
    double* aog = ao + na;
    size_t* sig = md_alloc(heap, sizeof(size_t) * na);
    for (int k = 0; k < c->num; ++k) {
        const size_t i = (size_t)(((double)k + 0.5) * (double)n / (double)c->num);
        c->idx[k] = i;
        const size_t x = i % (size_t)grid->dim[0], y = (i / (size_t)grid->dim[0]) % (size_t)grid->dim[1], z = i / ((size_t)grid->dim[0] * grid->dim[1]);
        const double p[3] = { grid->origin.x + ((double)x + 0.5) * grid->spacing.x, grid->origin.y + ((double)y + 0.5) * grid->spacing.y,
                              grid->origin.z + ((double)z + 0.5) * grid->spacing.z };
        qm_test_ao_at(ao, aog, &s->q.basis, s->q.xyz, p);
        size_t m = 0;
        for (size_t a = 0; a < na; ++a) {
            if (fabs(ao[a]) > 1.0e-12 || fabs(aog[3 * a]) > 1.0e-12 || fabs(aog[3 * a + 1]) > 1.0e-12 || fabs(aog[3 * a + 2]) > 1.0e-12) sig[m++] = a;
        }
        double r = 0.0, g[3] = {0, 0, 0}, t = 0.0;
        for (size_t ii = 0; ii < m; ++ii) {
            const size_t a = sig[ii];
            const double* Da = s->D + a * na;
            double u = 0.0, v[3] = {0, 0, 0};
            for (size_t jj = 0; jj < m; ++jj) {
                const size_t b = sig[jj];
                const double d = Da[b];
                u += d * ao[b];
                v[0] += d * aog[3 * b]; v[1] += d * aog[3 * b + 1]; v[2] += d * aog[3 * b + 2];
            }
            r += ao[a] * u;
            for (int q = 0; q < 3; ++q) g[q] += 2.0 * aog[3 * a + q] * u;
            t += 0.5 * (aog[3 * a] * v[0] + aog[3 * a + 1] * v[1] + aog[3 * a + 2] * v[2]);
        }
        // two equal spins: each half of rho, its gradient and tau
        const double g2 = 0.25 * (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        c->val[KIND_DENSITY][k] = r;
        c->val[KIND_ELF][k] = md_qm_elf(0.5 * r, g2, 0.5 * t, 0.5 * r, g2, 0.5 * t, 0.0, MD_QM_ELF_D_MIN);
        c->val[KIND_LOL][k] = md_qm_lol(0.5 * r, 0.5 * t, 0.5 * r, 0.5 * t, 0.0);
        double o = 0.0;
        for (size_t mo = 0; mo < s->num_mo; ++mo) {
            const double* cm = s->mo + mo * na;
            double psi = 0.0;
            for (size_t ii = 0; ii < m; ++ii) psi += cm[sig[ii]] * ao[sig[ii]];
            o += psi * psi;
        }
        c->val[KIND_ORBITALS][k] = o;
    }
    md_free(heap, sig, sizeof(size_t) * na);
    md_free(heap, ao, sizeof(double) * 4 * na);
}

// out (the whole grid) against the CPU at the samples: max |gpu - cpu| / max |cpu| for the density and the orbitals,
// max |gpu - cpu| for ELF and LOL; and the NaNs over the whole grid
static void check_print(char* buf, size_t cap, const check_t* c, kind_t kind, const float* out, size_t n) {
    size_t nan = 0;
    for (size_t i = 0; i < n; ++i) nan += !(out[i] == out[i]);
    double d = 0.0, m = 0.0;
    for (int k = 0; k < c->num; ++k) {
        d = fmax(d, fabs((double)out[c->idx[k]] - c->val[kind][k]));
        m = fmax(m, fabs(c->val[kind][k]));
    }
    if (kind == KIND_ELF || kind == KIND_LOL) snprintf(buf, cap, "cpu at %d voxels: max |diff| %.2e", c->num, d);
    else snprintf(buf, cap, "cpu at %d voxels: max |diff| / max %.2e", c->num, m > 0.0 ? d / m : d);
    if (nan) snprintf(buf + strlen(buf), cap - strlen(buf), ", %zu NaN", nan);
}
// One evaluation of kind with algorithm (density: md_gto_gpu_density_algo_t, orbitals: md_gto_gpu_orbital_algo_t, else
// md_gto_gpu_localization_algo_t)
static void launch(gpu_t* g, kind_t kind, int algo, int spins, size_t num_mo) {
    if (kind == KIND_ORBITALS) {
        md_gto_gpu_orbital_desc_t desc = {
            .basis = g->basis, .atom_xyz = g->atoms, .coeff = g->coeff, .out_tex = g->tex, .grid = &g->grid,
            .sample_offset = {0.5f, 0.5f, 0.5f}, .num_orbitals = num_mo, .eval_mode = MD_GTO_EVAL_MODE_PSI_SQUARED,
            .op = MD_GTO_OP_SET, .algorithm = (md_gto_gpu_orbital_algo_t)algo,
        };
        md_gto_gpu_orbital_launch(g->st, &desc);
    } else if (kind == KIND_DENSITY) {
        md_gto_gpu_density_desc_t desc = {
            .basis = g->basis, .atom_xyz = g->atoms, .dmat = g->dmat[0], .out_tex = g->tex, .grid = &g->grid,
            .sample_offset = {0.5f, 0.5f, 0.5f}, .op = MD_GTO_OP_SET, .algorithm = (md_gto_gpu_density_algo_t)algo,
        };
        md_gto_gpu_density_launch(g->st, &desc);
    } else {
        md_gto_gpu_localization_desc_t desc = {
            .basis = g->basis, .atom_xyz = g->atoms, .num_spins = (uint32_t)spins, .dmat = { g->dmat[0], spins == 2 ? g->dmat[1] : NULL },
            .kind = kind == KIND_LOL ? MD_GTO_GPU_LOL : MD_GTO_GPU_ELF, .rho_min = 0.0, .d_min = MD_QM_ELF_D_MIN,
            .out_tex = g->tex, .grid = &g->grid, .sample_offset = {0.5f, 0.5f, 0.5f},
            .algorithm = (md_gto_gpu_localization_algo_t)algo,
        };
        md_gto_gpu_localization_launch(g->st, &desc);
    }
}

typedef struct opts_t {
    double cutoff_density, cutoff_elf;
    int    spins;
} opts_t;

static void print_times(const char* kind, const char* what, const bench_times_t* t, double base_ms, size_t num_voxels, const char* note) {
    const double med = bench_median(t);
    printf("    %-8s %-13s %10.2f ms best %10.2f ms median", kind, what, bench_best(t), med);
    if (num_voxels) printf("  %6.2fx  %.1f Mvox/s", med > 0 ? base_ms / med : 1.0, (double)num_voxels / (med * 1.0e3));
    printf("  %s\n", note);
}

// The build of the tiles from the orbitals: the submission's GPU time, where the queue can time, and the wall time from
// the call to its completion
static void run_dmat(bench_t* b, gpu_t* g, const src_t* s) {
    md_gto_gpu_dmat_info_t di;
    md_gto_gpu_dmat_info(&di, g->dmat[0]);
    printf("    (dmat: %zu orbitals, %zu of %zu tile pairs, their index %.2f MB)\n", s->q.num_occ, di.num_tiles, di.num_tiles_total, (double)di.index_bytes / 1.0e6);
    bench_times_t gpu = {0}, wall = {0};
    for (int r = -1; r < b->reps; ++r) {
        md_gpu_stream_sync(g->st);
        const md_tick_t t0 = md_tick_now();
        md_gto_gpu_dmat_build(g->st, g->dmat[0], s->q.rows, s->q.weight, s->q.num_occ);
        const md_gpu_sync_t sync = md_gpu_stream_record(g->st);
        md_gpu_sync_wait(sync);
        const double ms = bench_ms_since(t0);
        double sec = -1.0;
        for (int i = 0; i < 50 && !md_gpu_sync_gpu_seconds(sync, &sec); ++i) md_thread_sleep(1);
        if (r < 0) continue;
        bench_add(b, &wall, ms);
        if (sec >= 0.0) bench_add(b, &gpu, sec * 1.0e3);
    }
    if (gpu.num) print_times("dmat", "build, GPU", &gpu, 0, 0, "");
    print_times("dmat", "build, wall", &wall, 0, 0, "");
}

// Every algorithm of each kind asked for, on grid, each checked against the CPU; the first of a kind is the one the
// others' speed is relative to
static void run_grid(bench_t* b, const src_t* s, const md_grid_t* grid, const char* label, const opts_t* o) {
    static const struct { kind_t kind; int algo; const char* name; } runs[] = {
        { KIND_DENSITY,  MD_GTO_GPU_DENSITY_ALGO_GEMM,      "gemm (core)" },
        { KIND_ELF,      MD_GTO_GPU_LOCALIZATION_ALGO_GEMM, "gemm (core)" },
        { KIND_LOL,      MD_GTO_GPU_LOCALIZATION_ALGO_GEMM, "gemm (core)" },
        { KIND_ORBITALS, MD_GTO_GPU_ORBITAL_ALGO_SHELL,     "shell" },
        { KIND_ORBITALS, MD_GTO_GPU_ORBITAL_ALGO_GEMM,      "gemm (core)" },
    };
    md_gpu_stream_t st = b->gpu;
    md_allocator_i* heap = md_get_heap_allocator();
    const size_t n = md_grid_num_points(grid);
    printf("  %s: %dx%dx%d = %zu voxels of %.3g bohr\n", label, grid->dim[0], grid->dim[1], grid->dim[2], n, grid->spacing.x);
    static check_t chk;
    const md_tick_t tc = md_tick_now();
    check_init(&chk, s, grid);
    printf("    (the CPU's values at %d voxels: %.1f s)\n", chk.num, bench_ms_since(tc) * 1.0e-3);
    float* out = md_alloc(heap, sizeof(float) * n);
    for (int kind = 0; kind < KIND_COUNT; ++kind) {
        if (!bench_want(b, kind_name[kind]) || (kind == KIND_ORBITALS && !s->num_mo)) continue;
        const int spins = kind == KIND_DENSITY ? 1 : o->spins;
        gpu_t g;
        if (!gpu_init(&g, st, s, grid, (kind == KIND_ELF || kind == KIND_LOL) ? o->cutoff_elf : o->cutoff_density, spins, kind == KIND_ORBITALS)) {
            bench_error(b, "%s: could not set up the evaluation", kind_name[kind]);
            gpu_free(&g);
            continue;
        }
        if (kind == KIND_DMAT) run_dmat(b, &g, s);
        if (kind == KIND_ORBITALS) printf("    (orbitals: the sum of psi^2 of the %zu highest occupied)\n", s->num_mo);
        double base_ms = 0.0;
        for (size_t i = 0; i < MD_COUNTOF(runs); ++i) {
            if ((int)runs[i].kind != kind) continue;
            bench_times_t t = {0};
            for (int r = -1; r < b->reps; ++r) {     // the first untimed: the kernels, the driver's compilation
                const md_tick_t t0 = md_tick_now();
                launch(&g, runs[i].kind, runs[i].algo, spins, s->num_mo);
                md_gpu_stream_sync(st);
                if (r >= 0) bench_add(b, &t, bench_ms_since(t0));
            }
            if (base_ms == 0.0) base_ms = bench_median(&t);
            md_gpu_copy_from_texture(st, g.rb.gpu, g.tex, NULL);
            md_gpu_stream_sync(st);
            md_memcpy(out, g.rb.cpu, sizeof(float) * n);
            char cmp[160] = "";
            check_print(cmp, sizeof(cmp), &chk, runs[i].kind, out, n);
            print_times(kind_name[kind], runs[i].name, &t, base_ms, n, cmp);
        }
        gpu_free(&g);
    }
    md_free(heap, out, sizeof(float) * n);
}

#endif

void bench_gto(bench_t* b) {
    static const char* defaults[] = { "mol.h5", "protein.h5" };
    const double h       = bench_opt_f64(b, "--h",        0.25, "the grid's spacing, bohr");
    const double margin  = bench_opt_f64(b, "--margin",   4.0,  "the grid's reach past the atoms, bohr");
    const int orbitals   = bench_opt_int(b, "--orbitals", 32,   "of the orbitals' run");
    const int spins      = bench_opt_int(b, "--spins",    1,    "2: ELF and LOL from two spins, D/2 each");
    const bool plane     = bench_opt_flag(b, "--plane",         "also one layer through the centre");
    const double cutoff_density = bench_opt_f64(b, "--cutoff-density", 1.0e-6, "of the density and the orbitals");
    const double cutoff_elf     = bench_opt_f64(b, "--cutoff-elf",     1.0e-7, "of ELF and LOL");
    if (spins != 1 && spins != 2) bench_error(b, "--spins %d: 1 or 2", spins);
    bench_opt_gpu(b);
    bench_opt_files(b, "vlx/", defaults, MD_COUNTOF(defaults));
    if (!bench_begin(b)) return;

#if MD_ENABLE_GPU
    const opts_t o = { .cutoff_density = cutoff_density, .cutoff_elf = cutoff_elf, .spins = spins };
    if (b->gpu) {
        md_gto_gpu_initialize(md_gpu_stream_device(b->gpu));
        md_gto_gpu_dmat_info_t ri;
        md_gto_gpu_dmat_info(&ri, NULL);    // the revision is the build's, with or without a dmat
        printf("%s\n%s\n%s\ntiles %s\n", MD_GTO_GPU_GEMM_CORE_REVISION, MD_GTO_GPU_GEMM_PIECES_REVISION, MD_GTO_GPU_PLANE_REVISION, ri.revision ? ri.revision : "?");
        if (md_os_env_get("MD_GTO_GEMM_PROFILE")) printf("MD_GTO_GEMM_PROFILE is set: every GEMM pass is waited for, so the GEMM totals are slower than normal\n");
    }
#else
    (void)plane;
    (void)cutoff_elf;
#endif
    printf("cutoffs: density and orbitals %.0e, ELF/LOL %.0e | ELF/LOL rho_min 0, d_min %.0e, %d spin%s | dmat, margin 1 bohr\n\n",
           cutoff_density, cutoff_elf, MD_QM_ELF_D_MIN, spins, spins == 2 ? "s (D/2 each)" : " (closed shell)");

    for (int i = 0; i < b->num_files; ++i) {
        src_t s;
        if (!src_load(b, &s, &b->files[i], (size_t)MD_MAX(orbitals, 0))) continue;
        printf("%s: %zu atoms, %zu AOs\n", b->files[i].name, s.q.num_atoms, s.q.num_ao);
        const md_grid_t volume = bench_qm_grid(&s.q, h, margin);
#if MD_ENABLE_GPU
        bool any = false;
        for (int k = 0; k < KIND_COUNT; ++k) any |= bench_want(b, kind_name[k]);
        if (b->gpu && any) {
            run_grid(b, &s, &volume, "volume", &o);
            if (plane) {
                md_grid_t pl = volume;
                pl.origin.z = 0.5f * ((s.q.lo[2] - (float)margin) + (s.q.hi[2] + (float)margin));
                pl.dim[2] = 1;
                run_grid(b, &s, &pl, "plane through the centre", &o);
            }
        }
#endif
        run_cpu(b, &s, &volume, cutoff_density);
        printf("\n");
        bench_qm_free(&s.q);
    }
#if MD_ENABLE_GPU
    if (b->gpu) md_gto_gpu_shutdown();
#endif
}
