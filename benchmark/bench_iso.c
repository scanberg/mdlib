// md_benchmark iso: the GPU isosurfaces of a density given as its tiles (md_gto_iso_field_create_dmat), as viamd makes
// them for a large system: the tiles built on the host from the density's orbitals (md_gto_dmat_build, cutoff 1e-6,
// margin 1 bohr) and uploaded (md_gto_gpu_dmat_upload), the field reading them in the D form. Per file:
//
//   tiles     their device memory: the tiles, and the index of the tile pairs (gto_dmat_common.slang), against what a
//             table of every tile pair would be (nt^2 words)
//   density   the set's creation, the meshes at --iso (two values, one set, as viamd's), and --points points evaluated
//   elf       ELF of the same tiles (md_gto_iso_field_create_elf with tau NULL): a mesh at --elf-iso (no points: a
//             composite's set is for extraction only)
//   lol       LOL of the same tiles, at --lol-iso
//   orbital   the highest occupied orbital at --orbital-iso, both signs (md_gto_iso_field_create)
//   panels    the 16 orbitals about the gap, as viamd's Orbital Grid shows them: all in one set, and in a set each, one
//             after the other
//
// The orbitals by the evaluation before too (md_gto_iso_gpu_switches_t.orbital_old), old and new in turn within each
// repetition: the set's creation, the meshes' time, and of a second extraction with the stages timed the corners' and
// the projection's; and whether the meshes have as many vertices and triangles.
//
// ELF and LOL run with every corner evaluated and with the corner model (md_gto_iso_gpu_switches_t.corner_model), the two
// in turn within each repetition, from one set: the meshes' time, then the corners' and the whole extraction's with the
// stages timed (each waited for: longer than without), and whether the two meshes have as many vertices and triangles.
//
// Each runs once untimed (the kernels' creation, the driver's compilation), then --reps times, best and median shown.
// The extraction settings are viamd's (iso_meshes.cpp: 8 projection and 3 relaxation iterations, edges split where
// the surface is 0.05 cells off, cells of --cell).
//
//   md_benchmark iso [--cell bohr] [--iso a,b] [--elf-iso v] [--lol-iso v] [--orbital-iso v] [--points n]
//                    [--only density,elf,lol,orbital,panels] [file ...]
//
// GTO_DMAT_INDEX=levels (or table) in the environment forces the tile pairs' index's format, which is otherwise a table
// up to 65536 AOs and two levels past them: to time the two levels on a file small enough to compare.

#include "bench.h"

#if MD_ENABLE_GPU
#include "bench_qm.h"

#include <core/md_allocator.h>
#include <core/md_os.h>
#include <md_gto.h>
#include <md_gto_dmat.h>
#include <md_gto_iso.h>
#include <md_qm.h>

#include <stdio.h>

#define PROJECT_ITERATIONS 8    // viamd's (iso_meshes.cpp)
#define RELAX_ITERATIONS   3
#define SPLIT_CELLS        0.05

typedef struct opts_t {
    double cell, iso[2], elf_iso, lol_iso, orbital_iso;
    size_t num_points;
} opts_t;

// One set over fields (the same density's at two isovalues, or ELF): its creation, its meshes, num_pts points of field
// 0 evaluated (none: not timed); each untimed once, then reps times
static void run_set(bench_t* b, const bench_qm_t* q, const md_gto_iso_field_t* const* fields, uint32_t nf, const double* iso,
                      const float* pts, size_t num_pts, const opts_t* o, const char* label) {
    md_gpu_stream_t st = b->gpu;
    md_allocator_i* heap = md_get_heap_allocator();
    bench_times_t t_set = {0}, t_mesh = {0}, t_pts = {0};
    uint32_t verts[2] = {0}, tris = 0;
    float* val  = md_alloc(heap, sizeof(float) * MD_MAX(1, num_pts));
    float* grad = md_alloc(heap, sizeof(float) * 3 * MD_MAX(1, num_pts));
    bool ok = true;
    for (int r = -1; r < b->reps && ok; ++r) {
        md_tick_t t0 = md_tick_now();
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(st, &q->basis, q->xyz, 0, fields, nf, heap);
        md_gpu_stream_sync(st);
        const double ts = bench_ms_since(t0);
        if (!set) { ok = false; break; }
        md_gto_iso_gpu_desc_t gd = { .cell_size = o->cell, .project_iterations = PROJECT_ITERATIONS, .relax_iterations = RELAX_ITERATIONS, .split_tol = SPLIT_CELLS * o->cell };
        for (uint32_t f = 0; f < nf; ++f) gd.iso[f] = iso[f];
        md_gto_iso_gpu_mesh_t m;
        t0 = md_tick_now();
        ok = md_gto_iso_gpu_extract(st, set, &gd, &m);
        const double tm = bench_ms_since(t0);
        if (ok) {
            for (uint32_t f = 0; f < nf && f < 2; ++f) verts[f] = m.vertex_count_of[f][0] + m.vertex_count_of[f][1];
            tris = m.index_count / 3;
            md_gto_iso_gpu_mesh_free(st, &m);
        }
        t0 = md_tick_now();
        if (num_pts) ok = ok && md_gto_iso_gpu_evaluate(st, set, (const uint32_t[]){0}, 1, pts, 0, num_pts, val, grad);
        const double tp = bench_ms_since(t0);
        md_gto_iso_gpu_set_destroy(st, set);
        md_gpu_stream_sync(st);
        if (r < 0 || !ok) continue;
        bench_add(b, &t_set, ts);
        bench_add(b, &t_mesh, tm);
        if (num_pts) bench_add(b, &t_pts, tp);
    }
    if (ok) {
        printf("  %-8s set %8.1f / %8.1f ms | meshes %8.1f / %8.1f ms (%u", label, bench_best(&t_set), bench_median(&t_set), bench_best(&t_mesh), bench_median(&t_mesh), verts[0]);
        for (uint32_t f = 1; f < nf && f < 2; ++f) printf(" + %u", verts[f]);
        printf(" vertices, %u triangles)", tris);
        if (num_pts) printf(" | %zu points %7.1f / %7.1f ms (%.1f ns a point)", num_pts, bench_best(&t_pts), bench_median(&t_pts), 1.0e6 * bench_median(&t_pts) / (double)num_pts);
        printf("\n");
    } else {
        bench_error(b, "%s: the set, its meshes or its points failed", label);
    }
    md_free(heap, val, sizeof(float) * MD_MAX(1, num_pts));
    md_free(heap, grad, sizeof(float) * 3 * MD_MAX(1, num_pts));
}

// A composite of the tiles (ELF, LOL): its meshes with the corner model off and on, in turn
static void run_composite(bench_t* b, const bench_qm_t* q, const md_gto_dmat_t* ht, md_gto_gpu_dmat_t up, bool elf, double iso, const opts_t* o) {
    md_allocator_i* heap = md_get_heap_allocator();
    md_gpu_stream_t st = b->gpu;
    const char* label = elf ? "elf" : "lol";
    md_gto_iso_field_t* rho = md_gto_iso_field_create_dmat(&q->basis, q->xyz, 0, ht, true, heap);
    md_gto_iso_field_t* f = !rho ? NULL : elf ? md_gto_iso_field_create_elf(rho, NULL, NULL, NULL, 1.0e-6, MD_QM_ELF_D_MIN, heap)
                                              : md_gto_iso_field_create_lol(rho, NULL, NULL, NULL, 1.0e-6, heap);
    if (!f) {
        if (rho) md_gto_iso_field_destroy(rho);
        bench_error(b, "%s: no field", label);
        return;
    }
    md_gto_iso_field_set_gpu_dmat(md_gto_iso_field_composite_density(f, 0), up);
    const md_gto_iso_field_t* fl[1] = { f };
    md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(st, NULL, NULL, 0, fl, 1, heap);
    md_gpu_stream_sync(st);
    md_gto_iso_gpu_switches_t sw0;
    md_gto_iso_gpu_switches(&sw0);
    // [the corner model off, on]
    bench_times_t t_mesh[2] = {0}, t_corners[2] = {0}, t_staged[2] = {0};
    uint32_t nv[2] = {0}, nt[2] = {0}, open_edges[2] = {0};
    bool ok = set != NULL;
    for (int r = -1; r < b->reps && ok; ++r) {
        for (int k = 0; k < 2 && ok; ++k) {
            const int model = (k + (r & 1)) & 1;    // which goes first changes with the repetition
            md_gto_iso_gpu_switches_t sw = sw0;
            sw.corner_model = model == 1;
            md_gto_iso_gpu_switches_set(&sw);
            for (int staged = 0; staged < 2 && ok; ++staged) {
                md_gto_iso_gpu_desc_t gd = { .cell_size = o->cell, .project_iterations = PROJECT_ITERATIONS, .relax_iterations = RELAX_ITERATIONS, .split_tol = SPLIT_CELLS * o->cell, .time_stages = staged == 1 };
                gd.iso[0] = iso;
                md_gto_iso_gpu_mesh_t m;
                const md_tick_t t0 = md_tick_now();
                ok = md_gto_iso_gpu_extract(st, set, &gd, &m);
                const double t = bench_ms_since(t0);
                if (!ok) break;
                nv[model] = m.vertex_count;
                nt[model] = m.index_count / 3;
                open_edges[model] = m.open_edges;
                if (r >= 0 && staged) {
                    bench_add(b, &t_staged[model], t);
                    bench_add(b, &t_corners[model], 1.0e3 * m.seconds[MD_GTO_ISO_GPU_STAGE_CORNERS]);
                } else if (r >= 0) {
                    bench_add(b, &t_mesh[model], t);
                }
                md_gto_iso_gpu_mesh_free(st, &m);
            }
        }
    }
    md_gto_iso_gpu_switches_set(&sw0);
    if (ok) {
        for (int model = 0; model < 2; ++model) {
            printf("  %-3s %.2f corner model %-3s mesh %8.1f / %8.1f ms | stages timed: corners %8.1f / %8.1f of %8.1f / %8.1f ms | %u vertices, %u triangles, %u open edges\n",
                   label, iso, model ? "on" : "off", bench_best(&t_mesh[model]), bench_median(&t_mesh[model]), bench_best(&t_corners[model]), bench_median(&t_corners[model]),
                   bench_best(&t_staged[model]), bench_median(&t_staged[model]), nv[model], nt[model], open_edges[model]);
        }
        printf("           on / off: mesh %.2f, corners %.2f | the meshes %s\n", bench_median(&t_mesh[1]) / bench_median(&t_mesh[0]),
               bench_median(&t_corners[1]) / bench_median(&t_corners[0]), nv[0] == nv[1] && nt[0] == nt[1] ? "alike" : "DIFFER in their counts");
    } else {
        bench_error(b, "%s: %s", label, set ? "the extraction failed" : "no set");
    }
    if (set) md_gto_iso_gpu_set_destroy(st, set);
    md_gto_iso_field_destroy(f);
    md_gpu_stream_sync(st);
}

// num orbitals of rows in sets of per_set each, one set after the other: made, extracted, and extracted again with the
// stages timed; as orbitals were evaluated before r65 and now, in turn
static void run_orbitals(bench_t* b, const bench_qm_t* q, const double* rows, uint32_t num, uint32_t per_set, const opts_t* o, const char* label) {
    enum { MAX = MD_GTO_ISO_GPU_MAX_FIELDS };
    md_allocator_i* heap = md_get_heap_allocator();
    md_gpu_stream_t st = b->gpu;
    md_gto_iso_field_t* field[MAX] = {0};
    bool ok = num <= MAX;
    for (uint32_t k = 0; k < num && ok; ++k) {
        field[k] = md_gto_iso_field_create(&q->basis, q->xyz, 0, rows + k * q->num_ao, heap);
        ok = field[k] != NULL;
    }
    md_gto_iso_gpu_switches_t sw0;
    md_gto_iso_gpu_switches(&sw0);
    // [new, old]
    bench_times_t t_set[2] = {0}, t_mesh[2] = {0}, t_corners[2] = {0}, t_project[2] = {0};
    uint32_t nv[2] = {0}, nt[2] = {0};
    for (int r = -1; r < b->reps && ok; ++r) {
        for (int k = 0; k < 2 && ok; ++k) {
            const int old = (k + (r & 1)) & 1;      // which goes first changes with the repetition
            md_gto_iso_gpu_switches_t sw = sw0;
            sw.orbital_old = old == 1;
            md_gto_iso_gpu_switches_set(&sw);
            double ms_set = 0.0, ms_mesh = 0.0, ms_corners = 0.0, ms_project = 0.0;
            nv[old] = nt[old] = 0;
            for (uint32_t f0 = 0; f0 < num && ok; f0 += per_set) {
                const uint32_t nf = MD_MIN(per_set, num - f0);
                md_tick_t t0 = md_tick_now();
                md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(st, &q->basis, q->xyz, 0, (const md_gto_iso_field_t* const*)field + f0, nf, heap);
                md_gpu_stream_sync(st);
                ms_set += bench_ms_since(t0);
                ok = set != NULL;
                for (int staged = 0; staged < 2 && ok; ++staged) {
                    md_gto_iso_gpu_desc_t gd = { .cell_size = o->cell, .project_iterations = PROJECT_ITERATIONS, .relax_iterations = RELAX_ITERATIONS, .split_tol = SPLIT_CELLS * o->cell, .time_stages = staged == 1 };
                    for (uint32_t f = 0; f < nf; ++f) gd.iso[f] = o->orbital_iso;
                    md_gto_iso_gpu_mesh_t m;
                    t0 = md_tick_now();
                    ok = md_gto_iso_gpu_extract(st, set, &gd, &m);
                    if (!ok) break;
                    if (staged) {
                        ms_corners += 1.0e3 * m.seconds[MD_GTO_ISO_GPU_STAGE_CORNERS];
                        ms_project += 1.0e3 * m.seconds[MD_GTO_ISO_GPU_STAGE_PROJECT];
                    } else {
                        ms_mesh += bench_ms_since(t0);
                        nv[old] += m.vertex_count;
                        nt[old] += m.index_count / 3;
                    }
                    md_gto_iso_gpu_mesh_free(st, &m);
                }
                if (set) md_gto_iso_gpu_set_destroy(st, set);
            }
            if (r < 0 || !ok) continue;
            bench_add(b, &t_set[old], ms_set);
            bench_add(b, &t_mesh[old], ms_mesh);
            bench_add(b, &t_corners[old], ms_corners);
            bench_add(b, &t_project[old], ms_project);
        }
    }
    md_gto_iso_gpu_switches_set(&sw0);
    if (ok) {
        for (int old = 1; old >= 0; --old) {
            printf("  %-22s %s: set %7.2f / %7.2f ms | meshes %8.2f / %8.2f ms | stages timed: corners %7.2f / %7.2f, projection %7.2f / %7.2f ms | %u vertices, %u triangles\n",
                   label, old ? "old" : "new", bench_best(&t_set[old]), bench_median(&t_set[old]), bench_best(&t_mesh[old]), bench_median(&t_mesh[old]),
                   bench_best(&t_corners[old]), bench_median(&t_corners[old]), bench_best(&t_project[old]), bench_median(&t_project[old]), nv[old], nt[old]);
        }
        printf("  %-22s new / old: meshes %.2f, corners %.2f, projection %.2f | the meshes %s\n", "", bench_median(&t_mesh[0]) / bench_median(&t_mesh[1]),
               bench_median(&t_corners[0]) / bench_median(&t_corners[1]), bench_median(&t_project[0]) / bench_median(&t_project[1]),
               nv[0] == nv[1] && nt[0] == nt[1] ? "alike" : "differ in their counts");
    } else {
        bench_error(b, "%s: a field, a set or its meshes failed", label);
    }
    for (uint32_t k = 0; k < num && k < MAX; ++k) if (field[k]) md_gto_iso_field_destroy(field[k]);
}

static void run_file(bench_t* b, const bench_file_t* f, const opts_t* o) {
    bench_qm_t q;
    if (!bench_qm_load(b, &q, f)) return;
    md_gpu_stream_t st = b->gpu;
    printf("%s: %zu atoms, %zu AOs, %zu orbitals\n", f->name, q.num_atoms, q.num_ao, q.num_occ);

    double* rows = NULL;
    if (bench_want(b, "orbital")) {
        if (bench_qm_orbitals(&rows, &q, 0, 1)) run_orbitals(b, &q, rows, 1, 1, o, "orbital");
        else bench_error(b, "orbital: the file has none");
    }
    if (bench_want(b, "panels")) {
        const uint32_t num = (uint32_t)bench_qm_orbitals(&rows, &q, 7, MD_GTO_ISO_GPU_MAX_FIELDS);
        if (num) {
            run_orbitals(b, &q, rows, num, num, o, "panels, one set");
            run_orbitals(b, &q, rows, num, 1, o, "panels, a set each");
        } else {
            bench_error(b, "panels: the file has no orbitals");
        }
    }
    if (!bench_want(b, "density") && !bench_want(b, "elf") && !bench_want(b, "lol")) {
        printf("\n");
        bench_qm_free(&q);
        return;
    }

    // the tiles, on the host and uploaded, as viamd's density cache makes them
    md_tick_t t0 = md_tick_now();
    md_gto_dmat_t ht;
    bool ok = md_gto_dmat_init(&ht, &(md_gto_dmat_desc_t){ .basis = &q.basis, .atom_xyz = q.xyz, .cutoff = 1.0e-6, .margin = 1.0 }, md_get_heap_allocator())
           && md_gto_dmat_build(&ht, q.rows, q.num_ao, 1, q.weight, q.num_occ, NULL);
    const double t_host = bench_ms_since(t0);
    t0 = md_tick_now();
    md_gto_gpu_dmat_t up = ok ? md_gto_gpu_dmat_upload(st, &ht) : NULL;
    md_gpu_stream_sync(st);
    const double t_up = bench_ms_since(t0);
    if (!up) {
        bench_error(b, "%s: the tiles could not be made", f->name);
        if (ok) md_gto_dmat_free(&ht);
        bench_qm_free(&q);
        return;
    }
    md_gto_gpu_dmat_info_t ti;
    md_gto_gpu_dmat_info(&ti, up);
    const double nt = (double)((q.num_ao + 15) / 16);
    printf("  tiles    %zu of %zu tile pairs: %.1f MB; their index %.2f MB, %s (a table of every pair: %.1f MB); device %.1f MB in all | built on the host in %.0f ms, uploaded in %.0f ms\n",
           ti.num_tiles, ti.num_tiles_total, 1024.0 * (double)ti.num_tiles / 1.0e6, (double)ti.index_bytes / 1.0e6,
           ti.index_format == 0 ? "a table" : "two levels", 4.0 * nt * nt / 1.0e6, (double)ti.bytes / 1.0e6, t_host, t_up);
    printf("           %s\n", ti.revision);

    // points: uniform over the atoms' box and 3 bohr (a fixed sequence)
    float* pts = md_alloc(q.arena, sizeof(float) * 3 * o->num_points);
    uint64_t rng = 0x9e3779b97f4a7c15ull;
    for (size_t i = 0; i < 3 * o->num_points; ++i) {
        rng = rng * 6364136223846793005ull + 1442695040888963407ull;
        const float u = (float)((rng >> 40) * (1.0 / 16777216.0));
        const int k = (int)(i % 3);
        pts[i] = q.lo[k] - 3.0f + u * (q.hi[k] - q.lo[k] + 6.0f);
    }

    if (bench_want(b, "density")) {
        md_gto_iso_field_t* rho = md_gto_iso_field_create_dmat(&q.basis, q.xyz, 0, &ht, true, md_get_heap_allocator());
        if (rho) {
            md_gto_iso_field_set_gpu_dmat(rho, up);
            md_gto_iso_field_set_maxima_at_atoms(rho, true);
            const md_gto_iso_field_t* fl[2] = { rho, rho };
            run_set(b, &q, fl, 2, o->iso, pts, o->num_points, o, "density");
            md_gto_iso_field_destroy(rho);
        } else {
            bench_error(b, "density: no field");
        }
    }
    if (bench_want(b, "elf")) run_composite(b, &q, &ht, up, true, o->elf_iso, o);
    if (bench_want(b, "lol")) run_composite(b, &q, &ht, up, false, o->lol_iso, o);
    printf("\n");
    md_gto_gpu_dmat_destroy(st, up);
    md_gpu_stream_sync(st);
    md_gto_dmat_free(&ht);
    bench_qm_free(&q);
}

void bench_iso(bench_t* b) {
    static const char* defaults[] = { "mol.h5", "protein.h5" };
    opts_t o = { .iso = { 0.002, 0.05 } };
    o.cell    = bench_opt_f64 (b, "--cell",    0.20,         "of the lattice, bohr (viamd's Mid; Low 0.30, High 0.12)");
    const int num_iso = bench_opt_list(b, "--iso", o.iso, 2, 2, "the density's two isovalues");
    o.elf_iso = bench_opt_f64 (b, "--elf-iso", 0.8,          "ELF's isovalue");
    o.lol_iso = bench_opt_f64 (b, "--lol-iso", 0.5,          "LOL's isovalue");
    o.orbital_iso = bench_opt_f64(b, "--orbital-iso", 0.05,  "the orbitals'");
    const int num_points = bench_opt_int(b, "--points", 262144, "evaluated, uniform over the atoms' box and 3 bohr");
    o.num_points = (size_t)MD_MAX(num_points, 1);
    if (num_iso != 2) bench_error(b, "--iso: two values");
    bench_opt_gpu(b);
    bench_opt_files(b, "vlx/", defaults, MD_COUNTOF(defaults));
    if (!bench_begin(b)) return;
    if (!b->gpu) {
        bench_error(b, "no GPU: %s", md_gpu_last_error() ? md_gpu_last_error() : "no adapter");
        return;
    }
    md_gto_gpu_initialize(md_gpu_stream_device(b->gpu));
    md_gto_iso_gpu_initialize(md_gpu_stream_device(b->gpu));
    printf("isosurfaces %s\n", md_gto_iso_gpu_revision());
    printf("tiles: cutoff 1e-6, margin 1 bohr | cells of %.2f bohr, %d projection and %d relaxation iterations | %d timed runs after one untimed, best / median\n\n",
           o.cell, PROJECT_ITERATIONS, RELAX_ITERATIONS, b->reps);
    for (int i = 0; i < b->num_files; ++i) run_file(b, &b->files[i], &o);
    md_gto_iso_gpu_shutdown();
    md_gto_gpu_shutdown();
}

#endif
