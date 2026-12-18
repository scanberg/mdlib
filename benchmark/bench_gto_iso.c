// md_gto_iso_bench
//
// The GPU isosurfaces of a density given as its tiles (md_gto_iso_field_create_dmat), as viamd makes them for a large
// system: the tiles built on the host from the SCF density's orbitals (md_gto_dmat_build, cutoff 1e-6, margin 1 bohr)
// and uploaded (md_gto_gpu_dmat_upload), the field reading them in the D form. Per file:
//
//   tiles     their device memory: the tiles, and the index of the tile pairs (gto_dmat_common.slang), against what a
//             table of every tile pair would be (nt^2 words)
//   density   the set's creation, the meshes at --iso (two values, one set, as viamd's), and --points points evaluated
//   elf       ELF of the same tiles (md_gto_iso_field_create_elf with tau NULL): creation, a mesh at --elf-iso (no
//             points: a composite's set is for extraction only)
//   lol       LOL of the same tiles, at --lol-iso
//
// ELF and LOL run with every corner evaluated and with the corner model (md_gto_iso_gpu_switches_t.corner_model), the two
// in turn within each repetition, from one set: the meshes' time, then the corners' and the whole extraction's with the
// stages timed (each waited for: longer than without), and whether the two meshes have as many vertices and triangles.
//
// Each runs once untimed (the kernels' creation, the driver's compilation), then --reps times, min and median shown.
// The extraction settings are viamd's (iso_meshes.cpp: 8 projection and 3 relaxation iterations, cells of --cell).
//
//   md_gto_iso_bench [options] [file ...]
//
//   --cell <bohr>     the lattice's cell (default 0.20, viamd's Mid; Low 0.30, High 0.12)
//   --iso <a,b>       the density's two isovalues (default 0.002,0.05)
//   --elf-iso <v>     ELF's isovalue (default 0.8)
//   --lol-iso <v>     LOL's isovalue (default 0.5)
//   --points <n>      points evaluated (default 262144), uniform over the atoms' box and 3 bohr
//   --only <kind>     density, elf or lol (repeatable; default all)
//   --reps <n>        timed runs (default 3)
//   --device <sel>    GPU adapter: an index from --list-devices or part of its name; --list-devices
//   --data <dir>      test_data directory (default: the source tree's)
//   --verbose         keep mdlib's log
//
// GTO_DMAT_INDEX=levels (or table) in the environment forces the tile pairs' index's format, which is otherwise a table
// up to 65536 AOs and two levels past them: to time the two levels on a file small enough to compare.
//
// A file is a path relative to <data>/vlx or an existing file. Without any: mol.h5, then protein.h5 if present.

#include <md_vlx.h>
#include <md_system.h>
#include <md_gto.h>
#include <md_gto_dmat.h>
#include <md_gto_iso.h>
#include <md_qm.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_log.h>
#include <core/md_os.h>
#include <core/md_str.h>
#include <core/md_gpu.h>

#include "bench_rev.h"      // MD_BENCH_SOURCE_REV, generated at build time by bench_version.cmake

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Bumped with every change to this program's measurement or output
#define MD_GTO_ISO_BENCH_REV "iso-bench r3 (LOL; ELF and LOL with the corner model off and on, their corners' time)"

#define ANGSTROM_TO_BOHR 1.8897261246257702
#define MAX_REPS 32
#define PROJECT_ITERATIONS 8    // viamd's (iso_meshes.cpp)
#define RELAX_ITERATIONS   3

typedef struct src_t {
    md_allocator_i* arena;
    md_gto_basis_t  basis;
    float*          xyz;        // bohr
    size_t          num_atoms, num_ao;
    double*         rows;       // the SCF density's orbitals (md_qm_density_orbitals), heap
    double*         w;
    size_t          num_occ;
    float           lo[3], hi[3];
} src_t;

static void src_free(src_t* s) {
    if (s->rows) md_free(md_get_heap_allocator(), s->rows, sizeof(double) * s->num_occ * s->num_ao);
    if (s->w) md_free(md_get_heap_allocator(), s->w, sizeof(double) * s->num_occ);
    if (s->arena) md_arena_allocator_destroy(s->arena);
    memset(s, 0, sizeof(*s));
}

static bool src_load(src_t* s, const char* path) {
    memset(s, 0, sizeof(*s));
    s->arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(64));
    md_system_t sys = { .alloc = s->arena };
    md_system_state_t state = { .alloc = s->arena };
    if (!md_vlx_system_init_from_file(&sys, &state, md_str_from_cstr(path), NULL)) return false;
    const md_attribute_t* c = md_attributes_find(&sys.attributes, MD_STR_LIT("qm/atom/coordinate"));
    if (!c || !md_qm_density_available(&sys) || !md_gto_basis_extract_attributes(&s->basis, &sys.attributes, s->arena)) {
        fprintf(stderr, "%s: no basis, geometry or density\n", path);
        return false;
    }
    s->num_atoms = md_attribute_value_count(&c->format);
    double* xyz = md_arena_allocator_push(s->arena, sizeof(double) * 3 * s->num_atoms);
    md_attribute_extract_f64(xyz, 3 * s->num_atoms, &sys.attributes, c, md_attribute_slice_all(), md_unit_none());
    s->xyz = md_arena_allocator_push(s->arena, sizeof(float) * 3 * s->num_atoms);
    for (int k = 0; k < 3; ++k) { s->lo[k] = FLT_MAX; s->hi[k] = -FLT_MAX; }
    for (size_t i = 0; i < 3 * s->num_atoms; ++i) {
        s->xyz[i] = (float)(xyz[i] * ANGSTROM_TO_BOHR);
        s->lo[i % 3] = fminf(s->lo[i % 3], s->xyz[i]);
        s->hi[i % 3] = fmaxf(s->hi[i % 3], s->xyz[i]);
    }
    s->num_ao = md_gto_basis_num_ao(&s->basis);
    size_t nao = 0;
    s->num_occ = md_qm_density_orbitals(&s->rows, &s->w, &nao, &sys, MD_STR_LIT("orbital/total/density"), md_get_heap_allocator());
    if (!s->num_occ || nao != s->num_ao) {
        fprintf(stderr, "%s: no orbitals of the total density over %zu AOs\n", path, s->num_ao);
        return false;
    }
    return true;
}

static bool file_exists(const char* path) {
    FILE* f = fopen(path, "rb");
    if (f) fclose(f);
    return f != NULL;
}

static int dcmp(const void* a, const void* b) {
    const double x = *(const double*)a, y = *(const double*)b;
    return x < y ? -1 : x > y;
}

// min and median of n times
static void stats(double* t, int n, double* out_min, double* out_med) {
    qsort(t, (size_t)n, sizeof(double), dcmp);
    *out_min = t[0];
    *out_med = n % 2 ? t[n / 2] : 0.5 * (t[n / 2 - 1] + t[n / 2]);
}

static double ms_since(md_tick_t t0) {
    return md_tick_to_milliseconds(md_tick_now() - t0);
}

static void quiet_log(struct md_logger_o* inst, md_log_type_t type, const char* msg) {
    (void)inst;
    if (type == MD_LOG_TYPE_ERROR) fprintf(stderr, "%s\n", msg);
}
static md_logger_i quiet_logger = { NULL, quiet_log };

typedef struct opts_t {
    double cell, iso[2], elf_iso, lol_iso;
    size_t points;
    int    reps;
} opts_t;

// One set over fields (the same density's at two isovalues, or ELF): its creation, its meshes, num_pts points of field
// 0 evaluated (none: not timed); each untimed once, then reps times
static void bench_set(md_gpu_stream_t st, const src_t* s, const md_gto_iso_field_t* const* fields, uint32_t nf, const double* iso,
                      const float* pts, size_t num_pts, const opts_t* o, const char* label) {
    double t_set[MAX_REPS], t_mesh[MAX_REPS], t_pts[MAX_REPS];
    uint32_t verts[2] = {0}, tris = 0;
    float* val = (float*)malloc(sizeof(float) * MD_MAX(1, num_pts));
    float* grad = (float*)malloc(sizeof(float) * 3 * MD_MAX(1, num_pts));
    bool ok = val && grad;
    for (int r = -1; r < o->reps && ok; ++r) {
        md_tick_t t0 = md_tick_now();
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(st, &s->basis, s->xyz, 0, fields, nf, md_get_heap_allocator());
        md_gpu_stream_sync(st);
        const double ts = ms_since(t0);
        if (!set) { fprintf(stderr, "  %s: no set\n", label); ok = false; break; }
        md_gto_iso_gpu_desc_t gd = { .cell_size = o->cell, .project_iterations = PROJECT_ITERATIONS, .relax_iterations = RELAX_ITERATIONS };
        for (uint32_t f = 0; f < nf; ++f) gd.iso[f] = iso[f];
        md_gto_iso_gpu_mesh_t m;
        t0 = md_tick_now();
        ok = md_gto_iso_gpu_extract(st, set, &gd, &m);
        const double tm = ms_since(t0);
        if (ok) {
            for (uint32_t f = 0; f < nf && f < 2; ++f) verts[f] = m.vertex_count_of[f][0] + m.vertex_count_of[f][1];
            tris = m.index_count / 3;
            md_gto_iso_gpu_mesh_free(st, &m);
        }
        t0 = md_tick_now();
        if (num_pts) ok = ok && md_gto_iso_gpu_evaluate(st, set, (const uint32_t[]){0}, 1, pts, 0, num_pts, val, grad);
        const double tp = ms_since(t0);
        md_gto_iso_gpu_set_destroy(st, set);
        md_gpu_stream_sync(st);
        if (r >= 0) { t_set[r] = ts; t_mesh[r] = tm; t_pts[r] = tp; }
    }
    if (ok) {
        double a0, a1, b0, b1, c0, c1;
        stats(t_set, o->reps, &a0, &a1);
        stats(t_mesh, o->reps, &b0, &b1);
        stats(t_pts, o->reps, &c0, &c1);
        printf("  %-8s set %8.1f / %8.1f ms | meshes %8.1f / %8.1f ms (%u", label, a0, a1, b0, b1, verts[0]);
        for (uint32_t f = 1; f < nf && f < 2; ++f) printf(" + %u", verts[f]);
        printf(" vertices, %u triangles)", tris);
        if (num_pts) printf(" | %zu points %7.1f / %7.1f ms (%.1f ns a point)", num_pts, c0, c1, 1.0e6 * c1 / (double)num_pts);
        printf("\n");
    }
    free(val);
    free(grad);
}

// A composite of the tiles (ELF, LOL): its meshes with the corner model off and on, in turn
static void bench_composite(md_gpu_stream_t st, const src_t* s, const md_gto_dmat_t* ht, md_gto_gpu_dmat_t up, bool elf, double iso, const opts_t* o) {
    md_allocator_i* heap = md_get_heap_allocator();
    const char* label = elf ? "ELF" : "LOL";
    md_gto_iso_field_t* rho = md_gto_iso_field_create_dmat(&s->basis, s->xyz, 0, ht, true, heap);
    md_gto_iso_field_t* f = !rho ? NULL : elf ? md_gto_iso_field_create_elf(rho, NULL, NULL, NULL, 1.0e-6, MD_QM_ELF_D_MIN, heap)
                                              : md_gto_iso_field_create_lol(rho, NULL, NULL, NULL, 1.0e-6, heap);
    if (!f) {
        if (rho) md_gto_iso_field_destroy(rho);
        fprintf(stderr, "  %s: no field\n", label);
        return;
    }
    md_gto_iso_field_set_gpu_dmat(md_gto_iso_field_composite_density(f, 0), up);
    const md_gto_iso_field_t* fl[1] = { f };
    md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(st, NULL, NULL, 0, fl, 1, heap);
    md_gpu_stream_sync(st);
    md_gto_iso_gpu_switches_t sw0;
    md_gto_iso_gpu_switches(&sw0);
    double t_mesh[2][MAX_REPS], t_corn[2][MAX_REPS], t_stage[2][MAX_REPS];
    uint32_t nv[2] = {0}, nt[2] = {0}, open_edges[2] = {0};
    bool ok = set != NULL;
    for (int r = -1; r < o->reps && ok; ++r) {
        for (int k = 0; k < 2 && ok; ++k) {
            const int model = (k + (r & 1)) & 1;    // which goes first changes with the repetition
            md_gto_iso_gpu_switches_t sw = sw0;
            sw.corner_model = model == 1;
            md_gto_iso_gpu_switches_set(&sw);
            for (int staged = 0; staged < 2 && ok; ++staged) {
                md_gto_iso_gpu_desc_t gd = { .cell_size = o->cell, .project_iterations = PROJECT_ITERATIONS, .relax_iterations = RELAX_ITERATIONS, .time_stages = staged == 1 };
                gd.iso[0] = iso;
                md_gto_iso_gpu_mesh_t m;
                const md_tick_t t0 = md_tick_now();
                ok = md_gto_iso_gpu_extract(st, set, &gd, &m);
                const double t = ms_since(t0);
                if (!ok) break;
                nv[model] = m.vertex_count;
                nt[model] = m.index_count / 3;
                open_edges[model] = m.open_edges;
                if (r >= 0) {
                    if (staged) {
                        t_stage[model][r] = t;
                        t_corn[model][r] = 1.0e3 * m.seconds[MD_GTO_ISO_GPU_STAGE_CORNERS];
                    } else {
                        t_mesh[model][r] = t;
                    }
                }
                md_gto_iso_gpu_mesh_free(st, &m);
            }
        }
    }
    md_gto_iso_gpu_switches_set(&sw0);
    if (ok) {
        double med[2][2];
        for (int model = 0; model < 2; ++model) {
            double a0, a1, b0, b1, c0, c1;
            stats(t_mesh[model], o->reps, &a0, &a1);
            stats(t_corn[model], o->reps, &b0, &b1);
            stats(t_stage[model], o->reps, &c0, &c1);
            med[model][0] = a1;
            med[model][1] = b1;
            printf("  %-3s %.2f corner model %-3s mesh %8.1f / %8.1f ms | stages timed: corners %8.1f / %8.1f of %8.1f / %8.1f ms | %u vertices, %u triangles, %u open edges\n",
                   label, iso, model ? "on" : "off", a0, a1, b0, b1, c0, c1, nv[model], nt[model], open_edges[model]);
        }
        printf("           on / off: mesh %.2f, corners %.2f | the meshes %s\n", med[1][0] / med[0][0], med[1][1] / med[0][1],
               nv[0] == nv[1] && nt[0] == nt[1] ? "alike" : "DIFFER in their counts");
    } else {
        fprintf(stderr, "  %s: %s\n", label, set ? "the extraction failed" : "no set");
    }
    if (set) md_gto_iso_gpu_set_destroy(st, set);
    md_gto_iso_field_destroy(f);
    md_gpu_stream_sync(st);
}

int main(int argc, char** argv) {
    opts_t o = { .cell = 0.20, .iso = {0.002, 0.05}, .elf_iso = 0.8, .lol_iso = 0.5, .points = 262144, .reps = 3 };
    bool run_density = false, run_elf = false, run_lol = false, any_kind = false, verbose = false, list_devices = false;
    const char* device_sel = NULL;
    const char* data_dir = MD_BENCHMARK_DATA_DIR;
    const char* names[64];
    int num_names = 0;
    for (int i = 1; i < argc; ++i) {
        const char* a = argv[i];
        if      (!strcmp(a, "--cell") && i + 1 < argc) o.cell = atof(argv[++i]);
        else if (!strcmp(a, "--iso") && i + 1 < argc) {
            if (sscanf(argv[++i], "%lf,%lf", &o.iso[0], &o.iso[1]) != 2) { fprintf(stderr, "--iso a,b\n"); return 1; }
        }
        else if (!strcmp(a, "--elf-iso") && i + 1 < argc) o.elf_iso = atof(argv[++i]);
        else if (!strcmp(a, "--lol-iso") && i + 1 < argc) o.lol_iso = atof(argv[++i]);
        else if (!strcmp(a, "--points") && i + 1 < argc) o.points = (size_t)atof(argv[++i]);
        else if (!strcmp(a, "--reps") && i + 1 < argc) o.reps = atoi(argv[++i]);
        else if (!strcmp(a, "--only") && i + 1 < argc) {
            const char* k = argv[++i];
            if      (!strcmp(k, "density")) run_density = true;
            else if (!strcmp(k, "elf"))     run_elf = true;
            else if (!strcmp(k, "lol"))     run_lol = true;
            else { fprintf(stderr, "--only %s: density, elf or lol\n", k); return 1; }
            any_kind = true;
        }
        else if (!strcmp(a, "--device") && i + 1 < argc) device_sel = argv[++i];
        else if (!strcmp(a, "--list-devices")) list_devices = true;
        else if (!strcmp(a, "--data") && i + 1 < argc) data_dir = argv[++i];
        else if (!strcmp(a, "--verbose")) verbose = true;
        else if (!strcmp(a, "-h") || !strcmp(a, "--help")) {
            printf("usage: %s [--cell bohr] [--iso a,b] [--elf-iso v] [--lol-iso v] [--points n] [--only density|elf|lol]... [--reps n] "
                   "[--device sel] [--list-devices] [--data dir] [--verbose] [file ...]\n", argv[0]);
            return 0;
        }
        else if (a[0] == '-') { fprintf(stderr, "unknown option %s (see --help)\n", a); return 1; }
        else if (num_names < 64) names[num_names++] = a;
    }
    if (!any_kind) run_density = run_elf = run_lol = true;
    if (o.reps < 1) o.reps = 1;
    if (o.reps > MAX_REPS) o.reps = MAX_REPS;
    if (o.points < 1) o.points = 1;
    if (!verbose && default_logger) {
        md_log_unregister(default_logger);
        md_log_register(&quiet_logger);
    }

    if (list_devices) {
        md_gpu_adapter_info_t adapters[16];
        const uint32_t na = md_gpu_enumerate_adapters(adapters, 16);
        for (uint32_t i = 0; i < na && i < 16; ++i) printf("%u: %s%s%s\n", i, adapters[i].name, adapters[i].usable ? "" : ", not usable: ", adapters[i].usable ? "" : adapters[i].missing);
        return 0;
    }
    md_gpu_device_t dev = md_gpu_device_create(&(md_gpu_device_desc_t){ .adapter = device_sel, .label = "md_gto_iso_bench" });
    if (!dev) {
        fprintf(stderr, "no GPU device: %s\n", md_gpu_last_error());
        return 1;
    }
    md_gpu_device_info_t di = {0};
    md_gpu_device_info(dev, &di);
    md_gpu_stream_t st = md_gpu_stream_default(dev, MD_GPU_STREAM_COMPUTE);
    md_gto_gpu_initialize(dev);
    md_gto_iso_gpu_initialize(dev);
#if defined(NDEBUG)
    const char* build = "release";
#else
    const char* build = "DEBUG (timings not representative)";
#endif
    printf("md_gto_iso_bench %s, mdlib %s\n", MD_GTO_ISO_BENCH_REV, MD_BENCH_SOURCE_REV);
    printf("  isosurfaces %s\n", md_gto_iso_gpu_revision());
    printf("build %s | GPU %s%s (driver %s)%s\n", build, di.name, di.is_discrete ? "" : " (integrated)", di.driver,
           di.type == MD_GPU_DEVICE_TYPE_CPU ? " -- a CPU emulation: correctness only, these times mean nothing" : "");
    printf("tiles: cutoff 1e-6, margin 1 bohr | cells of %.2f bohr, %d projection and %d relaxation iterations | %d timed runs after one untimed, min / median\n\n",
           o.cell, PROJECT_ITERATIONS, RELAX_ITERATIONS, o.reps);

    static const char* defaults[] = { "mol.h5", "protein.h5" };
    const bool given = num_names > 0;
    if (!given) { names[0] = defaults[0]; names[1] = defaults[1]; num_names = 2; }
    for (int fi = 0; fi < num_names; ++fi) {
        char path[1024];
        snprintf(path, sizeof(path), "%s", names[fi]);
        if (!file_exists(path)) snprintf(path, sizeof(path), "%s/vlx/%s", data_dir, names[fi]);
        if (!file_exists(path)) {
            if (given) fprintf(stderr, "%s: not found\n", names[fi]);
            continue;
        }
        src_t s;
        if (!src_load(&s, path)) { src_free(&s); continue; }

        // the tiles, on the host and uploaded, as viamd's density cache makes them
        md_tick_t t0 = md_tick_now();
        md_gto_dmat_t ht;
        bool ok = md_gto_dmat_init(&ht, &(md_gto_dmat_desc_t){ .basis = &s.basis, .atom_xyz = s.xyz, .cutoff = 1.0e-6, .margin = 1.0 }, md_get_heap_allocator())
               && md_gto_dmat_build(&ht, s.rows, s.num_ao, 1, s.w, s.num_occ, NULL);
        const double t_host = ms_since(t0);
        t0 = md_tick_now();
        md_gto_gpu_dmat_t up = ok ? md_gto_gpu_dmat_upload(st, &ht) : NULL;
        md_gpu_stream_sync(st);
        const double t_up = ms_since(t0);
        if (!up) {
            fprintf(stderr, "%s: the tiles could not be made\n", names[fi]);
            if (ok) md_gto_dmat_free(&ht);
            src_free(&s);
            continue;
        }
        md_gto_gpu_dmat_info_t ti;
        md_gto_gpu_dmat_info(&ti, up);
        const double nt = (double)((s.num_ao + 15) / 16);
        printf("%s: %zu atoms, %zu AOs, %zu orbitals\n", names[fi], s.num_atoms, s.num_ao, s.num_occ);
        printf("  tiles    %zu of %zu tile pairs: %.1f MB; their index %.2f MB, %s (a table of every pair: %.1f MB); device %.1f MB in all | built on the host in %.0f ms, uploaded in %.0f ms\n",
               ti.num_tiles, ti.num_tiles_total, 1024.0 * (double)ti.num_tiles / 1.0e6, (double)ti.index_bytes / 1.0e6,
               ti.index_format == 0 ? "a table" : "two levels", 4.0 * nt * nt / 1.0e6, (double)ti.bytes / 1.0e6, t_host, t_up);
        printf("           %s\n", ti.revision);

        // points: uniform over the atoms' box and 3 bohr (a fixed sequence)
        float* pts = (float*)malloc(sizeof(float) * 3 * o.points);
        uint64_t rng = 0x9e3779b97f4a7c15ull;
        for (size_t i = 0; i < 3 * o.points; ++i) {
            rng = rng * 6364136223846793005ull + 1442695040888963407ull;
            const float u = (float)((rng >> 40) * (1.0 / 16777216.0));
            const int k = (int)(i % 3);
            pts[i] = s.lo[k] - 3.0f + u * (s.hi[k] - s.lo[k] + 6.0f);
        }

        if (run_density) {
            md_gto_iso_field_t* f = md_gto_iso_field_create_dmat(&s.basis, s.xyz, 0, &ht, true, md_get_heap_allocator());
            if (f) {
                md_gto_iso_field_set_gpu_dmat(f, up);
                md_gto_iso_field_set_maxima_at_atoms(f, true);
                const md_gto_iso_field_t* fl[2] = { f, f };
                bench_set(st, &s, fl, 2, o.iso, pts, o.points, &o, "density");
                md_gto_iso_field_destroy(f);
            } else fprintf(stderr, "  density: no field\n");
        }
        if (run_elf) bench_composite(st, &s, &ht, up, true, o.elf_iso, &o);
        if (run_lol) bench_composite(st, &s, &ht, up, false, o.lol_iso, &o);
        printf("\n");
        free(pts);
        md_gto_gpu_dmat_destroy(st, up);
        md_gpu_stream_sync(st);
        md_gto_dmat_free(&ht);
        src_free(&s);
    }
    md_gto_iso_gpu_shutdown();
    md_gto_gpu_shutdown();
    md_gpu_device_destroy(dev);
    return 0;
}
