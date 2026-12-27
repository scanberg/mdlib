// md_benchmark topo: timings of the critical point searches on a GTO density (md_topo_compute_extremum_graph_gto, on the
// CPU and with the GPU), per phase, on quantum chemistry files: the certified search and the grid search.
//
//   md_benchmark topo [--search certified | grid | both] [--spacing s] [--rho v] [--threads n] [--cpu | --gpu]
//                     [--no-warmup] [--dump prefix] [--compare file] [--tiles c[,m]] [--profile] [file ...]
//
//   --search <s>    the one, the other or (the default) both: the grid search's critical points and edges are then compared
//                   with the certified ones. A large system takes the certified search minutes: --search grid
//   --spacing <s>   the grid search's lattice (default 0.4 Bohr)
//   --rho <v>       rho_min (default 1e-4, viamd's default)
//   --threads <n>   CPU worker threads (default: every logical core)
//   --cpu / --gpu   only that path (default: both, GPU when there is a device)
//   --no-warmup     no GPU warm-up run before the timed ones (for inputs too large to run twice; the first run then
//                   includes the driver's kernel compilation)
//   --dump <prefix> write each run's critical points to <prefix>.cpu.txt / <prefix>.gpu.txt ("type x y z rho")
//   --compare <f>   list the critical points that differ from a --dump file (another run, build or machine)
//   --tiles c[,m]   also search D in the tiles of md_gto_dmat_t at cutoff c and margin m (default 1 Bohr), as the one
//                   tile representation of a density matrix holds it (the runs above: every pair kept). One more run on
//                   the last path, compared with the whole D's: the critical points (count per type, those matched within
//                   1e-3 Bohr, their largest shift in position and relative rho, and those only one of the two has)
//   --profile       also a GPU run that waits for every kernel to time it (per-kernel times, GEMM FLOP/s), and the
//                   kernels' driver statistics (registers, shared memory) where the driver gives them
//
// The GPU path runs once untimed first (driver-side compilation, allocations). The GPU result is compared with the CPU
// one: same critical points (type, position within 1e-5 Bohr), and the edges both have (with the separatrices traced in
// fp32 on the GPU a few can differ, where a path runs close to the boundary between two basins). Each run prints hashes
// of its critical points and edges, and each input a fingerprint of the geometry, basis and density matrix, so runs on
// other machines or builds compare too. The critical points hash twice: exactly (the float positions and densities, bit
// for bit) and rounded (to 1e-9 Bohr and 1e-9 in rho). The exact hash differs in the last bits between compilers and math
// libraries, and between the CPU and GPU paths where they polish a CP from different cubes; on a symmetric molecule a
// coordinate that is 0 by symmetry comes out as 1e-17 or so, which float keeps. The rounded hash compares across all of
// these. More inputs, each molecule randomly rotated: topo_gto_inputs.py.

#include "bench.h"
#include "bench_qm.h"

#include <core/md_allocator.h>
#include <core/md_os.h>
#include <md_gto.h>
#include <md_gto_dmat.h>
#include <md_topo.h>

#include "../unittest/qm_test_util.h"    // qm_test_dmat_from_matrix(_at): the file's matrix as tiles

#include <math.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct input_t {
    bench_qm_t      q;
    double*         density;        // the file's matrix: tiled whole into dm (every pair kept), and for the fingerprint
    md_gto_dmat_t   dm;
    md_gto_dmat_t   dm_cut;         // --tiles: the tiles at its cutoff and margin, filled from the same matrix
    bool            have_cut;
} input_t;

#define NUM_PROGRESS_MARKS 5
static const double progress_marks[NUM_PROGRESS_MARKS] = { 0.1, 0.25, 0.5, 0.75, 0.9 };

typedef struct run_t {
    double ms_total;
    md_topo_gto_info_t info;
    md_topo_extremum_graph_t graph;
    float progress[NUM_PROGRESS_MARKS];  // desc.progress as reported at progress_marks of the wall time
} run_t;

// Samples desc.progress every few milliseconds while a run goes on, on a thread of its own.
#define PROGRESS_SAMPLES (1 << 17)
typedef struct progress_watch_t {
    volatile float* value;
    volatile int    stop;
    md_tick_t       t0;
    float*          t;                  // ms
    float*          v;
    int             n;
} progress_watch_t;

static void progress_watch(void* data) {
    progress_watch_t* w = (progress_watch_t*)data;
    while (!w->stop) {
        if (w->n < PROGRESS_SAMPLES) {
            w->t[w->n] = (float)md_tick_to_milliseconds(md_tick_now() - w->t0);
            w->v[w->n] = *w->value;
            w->n++;
        }
        md_thread_sleep(5);
    }
}

static bool input_load(bench_t* b, input_t* in, const bench_file_t* f) {
    md_memset(in, 0, sizeof(*in));
    if (!bench_qm_load(b, &in->q, f)) return false;
    // QTAIM is defined on the total density; a file with one spin channel publishes only alpha, which is then the total
    size_t nd = 0;
    in->density = qm_test_total_density_of(&in->q.sys, in->q.arena, NULL, &nd, NULL);    // the whole matrix, made from the orbitals
    if (!in->density || nd != in->q.num_ao || !qm_test_dmat_from_matrix(&in->dm, &in->q.basis, in->q.xyz, 0, in->density, in->q.arena)) {
        bench_error(b, "%s: no density over its %zu AOs, or it could not be tiled", f->name, in->q.num_ao);
        bench_qm_free(&in->q);
        return false;
    }
    return true;
}

// One run; the graph is kept for the comparisons.
static bool run_once(run_t* r, const md_topo_gto_desc_t* desc_in, md_gpu_stream_t stream) {
    memset(r, 0, sizeof(*r));
    r->graph.alloc = md_get_heap_allocator();
    volatile float progress = 0.0f;
    md_topo_gto_desc_t desc = *desc_in;
    desc.progress = &progress;
    progress_watch_t w = { .value = &progress, .t = (float*)malloc(sizeof(float) * PROGRESS_SAMPLES),
                           .v = (float*)malloc(sizeof(float) * PROGRESS_SAMPLES) };
    const md_tick_t t0 = md_tick_now();
    w.t0 = t0;
    md_thread_t* th = md_thread_create(progress_watch, &w);
    bool ok;
#if MD_ENABLE_GPU
    if (stream) ok = md_topo_compute_extremum_graph_gto_gpu(&r->graph, &r->info, &desc, stream);
    else
#endif
    ok = md_topo_compute_extremum_graph_gto(&r->graph, &r->info, &desc);
    (void)stream;
    r->ms_total = bench_ms_since(t0);
    w.stop = 1;
    if (th) md_thread_join(th);
    for (int m = 0, i = 0; m < NUM_PROGRESS_MARKS; ++m) {
        while (i + 1 < w.n && w.t[i + 1] <= progress_marks[m] * r->ms_total) i++;
        r->progress[m] = w.n ? w.v[i] : -1.0f;
    }
    free(w.t);
    free(w.v);
    return ok;
}

// Median over the runs of the double at byte offset 'off' in run_t ('info' members included).
static double median_at(const run_t* runs, int n, size_t off) {
    static bench_times_t t;
    t.num = n;
    for (int i = 0; i < n; ++i) t.ms[i] = *(const double*)((const char*)&runs[i] + off);
    return bench_median(&t);
}
#define MED(field) median_at(runs, nrep, offsetof(run_t, field))

static bool same_bytes(const md_topo_extremum_graph_t* a, const md_topo_extremum_graph_t* b) {
    if (a->num_vertices != b->num_vertices || a->num_edges != b->num_edges) return false;
    if (a->num_vertices && (memcmp(a->vertices, b->vertices, sizeof(md_topo_vert_t) * a->num_vertices) ||
                            memcmp(a->types, b->types, sizeof(*a->types) * a->num_vertices))) return false;
    return !a->num_edges || !memcmp(a->edges, b->edges, sizeof(md_topo_edge_t) * a->num_edges);
}

// The critical points with positions and densities rounded to 1e-9 (from the double vertices where the graph
// has them): a hash that does not see the last bits.
static uint64_t cp_hash_rounded(const md_topo_extremum_graph_t* g) {
    uint64_t h = BENCH_HASH;
    for (uint32_t i = 0; i < g->num_vertices; ++i) {
        double v[4];
        if (g->vertices_f64) {
            const md_topo_vert_f64_t* d = &g->vertices_f64[i];
            v[0] = d->x; v[1] = d->y; v[2] = d->z; v[3] = d->value;
        } else {
            const md_topo_vert_t* f = &g->vertices[i];
            v[0] = f->x; v[1] = f->y; v[2] = f->z; v[3] = f->value;
        }
        const int64_t q[5] = { (int64_t)g->types[i], llround(v[0] * 1e9), llround(v[1] * 1e9), llround(v[2] * 1e9), llround(v[3] * 1e9) };
        h = bench_hash(h, q, sizeof(q));
    }
    return h;
}

// Same critical points (type, position within tol); map[i]: a's vertex i in b.
static bool same_cps(const md_topo_extremum_graph_t* a, const md_topo_extremum_graph_t* b, double tol, double* out_max_d, uint32_t* map) {
    *out_max_d = 0.0;
    if (a->num_vertices != b->num_vertices) return false;
    bool* used = (bool*)calloc(MD_MAX(b->num_vertices, 1), 1);
    bool ok = true;
    for (uint32_t i = 0; i < a->num_vertices && ok; ++i) {
        double best = HUGE_VAL; uint32_t bj = 0;
        for (uint32_t j = 0; j < b->num_vertices; ++j) {
            if (used[j] || a->types[i] != b->types[j]) continue;
            const double dx = a->vertices[i].x - b->vertices[j].x, dy = a->vertices[i].y - b->vertices[j].y, dz = a->vertices[i].z - b->vertices[j].z;
            const double dd = sqrt(dx * dx + dy * dy + dz * dz);
            if (dd < best) { best = dd; bj = j; }
        }
        if (best > tol) ok = false;
        else { used[bj] = true; map[i] = bj; if (best > *out_max_d) *out_max_d = best; }
    }
    free(used);
    return ok;
}

static const char* cp_type_name(int t) {
    return t == MD_TOPO_MAXIMUM ? "max" : t == MD_TOPO_SPLIT_SADDLE ? "bcp" : t == MD_TOPO_JOIN_SADDLE ? "rcp" : t == MD_TOPO_MINIMUM ? "ccp" : "?";
}

// Prints the critical points of a that have no partner in b (same type, within tol Bohr; one to one),
// at most 'limit' of them. Returns how many there are.
static uint32_t list_unmatched(const char* label, const md_topo_extremum_graph_t* a, const md_topo_extremum_graph_t* b, double tol, uint32_t limit) {
    bool* used = (bool*)calloc(MD_MAX(b->num_vertices, 1), 1);
    uint32_t n = 0;
    for (uint32_t i = 0; i < a->num_vertices; ++i) {
        double best = HUGE_VAL; uint32_t bj = 0;
        for (uint32_t j = 0; j < b->num_vertices; ++j) {
            if (used[j] || a->types[i] != b->types[j]) continue;
            const double dx = a->vertices[i].x - b->vertices[j].x, dy = a->vertices[i].y - b->vertices[j].y, dz = a->vertices[i].z - b->vertices[j].z;
            const double dd = sqrt(dx * dx + dy * dy + dz * dz);
            if (dd < best) { best = dd; bj = j; }
        }
        if (best <= tol) { used[bj] = true; continue; }
        if (n++ < limit) printf("         %s only: %s at (%.6f, %.6f, %.6f) Bohr, rho %.6g, nearest of its type %.3g Bohr away\n", label,
                                cp_type_name(a->types[i]), a->vertices[i].x, a->vertices[i].y, a->vertices[i].z, a->vertices[i].value, best);
    }
    free(used);
    return n;
}

// --dump / --compare: one critical point per line, "type x y z rho".
static void dump_cps(const char* path, const md_topo_extremum_graph_t* g) {
    FILE* f = fopen(path, "w");
    if (!f) { fprintf(stderr, "--dump: cannot write %s\n", path); return; }
    for (uint32_t i = 0; i < g->num_vertices; ++i)
        fprintf(f, "%d %.9g %.9g %.9g %.9g\n", (int)g->types[i], g->vertices[i].x, g->vertices[i].y, g->vertices[i].z, g->vertices[i].value);
    fclose(f);
}

static bool load_cps(const char* path, md_topo_extremum_graph_t* g) {
    FILE* f = fopen(path, "r");
    if (!f) return false;
    uint32_t cap = 1024, n = 0;
    md_topo_vert_t* v = (md_topo_vert_t*)malloc(sizeof(md_topo_vert_t) * cap);
    md_topo_critical_point_type_t* t = (md_topo_critical_point_type_t*)malloc(sizeof(*t) * cap);
    int ty; float x, y, z, r;
    while (fscanf(f, "%d %f %f %f %f", &ty, &x, &y, &z, &r) == 5) {
        if (n == cap) { cap *= 2; v = (md_topo_vert_t*)realloc(v, sizeof(*v) * cap); t = (md_topo_critical_point_type_t*)realloc(t, sizeof(*t) * cap); }
        v[n] = (md_topo_vert_t){ x, y, z, r };
        t[n] = (md_topo_critical_point_type_t)ty;
        n++;
    }
    fclose(f);
    memset(g, 0, sizeof(*g));
    g->num_vertices = n;
    g->vertices = v;
    g->types = t;
    return true;
}

static int u64_cmp(const void* pa, const void* pb) {
    const uint64_t x = *(const uint64_t*)pa, y = *(const uint64_t*)pb;
    return x < y ? -1 : (x > y ? 1 : 0);
}

// Edges of a (its vertices mapped into b's numbering) that b has too.
static uint32_t common_edges(const md_topo_extremum_graph_t* a, const md_topo_extremum_graph_t* b, const uint32_t* map) {
    uint64_t* ka = (uint64_t*)malloc(sizeof(uint64_t) * MD_MAX(a->num_edges, 1));
    uint64_t* kb = (uint64_t*)malloc(sizeof(uint64_t) * MD_MAX(b->num_edges, 1));
    for (uint32_t i = 0; i < a->num_edges; ++i) ka[i] = ((uint64_t)map[a->edges[i].from] << 32) | map[a->edges[i].to];
    for (uint32_t i = 0; i < b->num_edges; ++i) kb[i] = ((uint64_t)b->edges[i].from << 32) | b->edges[i].to;
    qsort(ka, a->num_edges, sizeof(uint64_t), u64_cmp);
    qsort(kb, b->num_edges, sizeof(uint64_t), u64_cmp);
    uint32_t n = 0;
    for (uint32_t i = 0, j = 0; i < a->num_edges && j < b->num_edges; ) {
        if (ka[i] == kb[j]) { n++; i++; j++; }
        else if (ka[i] < kb[j]) i++;
        else j++;
    }
    free(ka);
    free(kb);
    return n;
}

// --tiles: the critical points of the cut D (b) against the whole D's (a), one to one, nearest of the same type
static void compare_cut(const md_topo_extremum_graph_t* a, const md_topo_extremum_graph_t* b, double tol) {
    uint32_t ca[MD_TOPO_NUM_TYPES] = {0}, cb[MD_TOPO_NUM_TYPES] = {0};
    md_topo_count_vertex_types(ca, a);
    md_topo_count_vertex_types(cb, b);
    bool* used = (bool*)calloc(MD_MAX(b->num_vertices, 1), 1);
    uint32_t matched = 0;
    double dpos = 0.0, drho = 0.0;
    for (uint32_t i = 0; i < a->num_vertices; ++i) {
        double best = HUGE_VAL; uint32_t bj = 0;
        for (uint32_t j = 0; j < b->num_vertices; ++j) {
            if (used[j] || a->types[i] != b->types[j]) continue;
            const double dx = a->vertices[i].x - b->vertices[j].x, dy = a->vertices[i].y - b->vertices[j].y, dz = a->vertices[i].z - b->vertices[j].z;
            const double dd = sqrt(dx * dx + dy * dy + dz * dz);
            if (dd < best) { best = dd; bj = j; }
        }
        if (best > tol) continue;
        used[bj] = true;
        ++matched;
        // the double vertices where both have them (the float ones are rounded)
        if (a->vertices_f64 && b->vertices_f64) {
            const md_topo_vert_f64_t *p = &a->vertices_f64[i], *q = &b->vertices_f64[bj];
            const double dx = p->x - q->x, dy = p->y - q->y, dz = p->z - q->z;
            dpos = fmax(dpos, sqrt(dx * dx + dy * dy + dz * dz));
            drho = fmax(drho, fabs(p->value - q->value) / fmax(fabs(p->value), 1e-300));
        } else {
            dpos = fmax(dpos, best);
            drho = fmax(drho, fabs((double)a->vertices[i].value - b->vertices[bj].value) / fmax(fabs((double)a->vertices[i].value), 1e-30));
        }
    }
    free(used);
    printf("       whole D %u/%u/%u/%u, cut %u/%u/%u/%u (max/bcp/rcp/ccp); %u matched within %.0e Bohr: position at most %.2g Bohr apart, rho %.2g relative\n",
           ca[MD_TOPO_MAXIMUM], ca[MD_TOPO_SPLIT_SADDLE], ca[MD_TOPO_JOIN_SADDLE], ca[MD_TOPO_MINIMUM],
           cb[MD_TOPO_MAXIMUM], cb[MD_TOPO_SPLIT_SADDLE], cb[MD_TOPO_JOIN_SADDLE], cb[MD_TOPO_MINIMUM], matched, tol, dpos, drho);
    const uint32_t na = list_unmatched("whole D", a, b, tol, 40);
    const uint32_t nb = list_unmatched("cut D", b, a, tol, 40);
    printf("       %u only with the whole D, %u only with the cut D\n", na, nb);
}

typedef struct result_t {
    const char* name;
    double cpu_ms, gpu_ms, grid_cpu_ms, grid_gpu_ms;
} result_t;

static void print_row(const char* mode, const run_t* runs, int nrep, bool gpu) {
    const md_topo_gto_info_t* i0 = &runs[0].info;
    uint32_t cnt[MD_TOPO_NUM_TYPES] = {0};
    md_topo_count_vertex_types(cnt, &runs[0].graph);
    const double sweep = MED(info.ms_sweep);
    const double wait = gpu ? MED(info.ms_sweep_gpu_wait) : 0.0, polish = gpu ? MED(info.ms_sweep_polish) : 0.0;
    const double cpu_levels = MED(info.ms_sweep_cpu);
    const double host = gpu ? sweep - wait - polish - cpu_levels : 0.0;
    printf("  %-4s %10.1f %8.1f %10.1f", mode, MED(ms_total), MED(info.ms_setup), sweep);
    if (gpu) printf(" %10.1f %8.1f %9.1f %8.1f", wait, polish, cpu_levels, host > 0 ? host : 0.0);
    else     printf(" %10s %8s %9.1f %8s", "-", "-", cpu_levels, "-");
    printf(" %8.1f %7.1f | %9llu %6u %5u | %u/%u/%u/%u %s\n", MED(info.ms_separatrices), MED(info.ms_clusters),
        (unsigned long long)i0->num_box_evals, gpu ? i0->num_escalated_boxes : 0u, gpu ? i0->num_gpu_dispatches : 0u,
        cnt[MD_TOPO_MAXIMUM], cnt[MD_TOPO_SPLIT_SADDLE], cnt[MD_TOPO_JOIN_SADDLE], cnt[MD_TOPO_MINIMUM],
        i0->complete ? "complete" : (i0->cancelled ? "cancelled" : "INCOMPLETE"));
}

typedef struct opts_t {
    double      rho_min;
    double      spacing;            // of the grid search's lattice, 0: its default
    bool        certified, grid;    // the searches
    double      tiles[2];           // --tiles: cutoff (0: not asked for) and margin
    int         threads;
    bool        gpu_only, no_warmup, profile;
    const char* dump;               // --dump <prefix>: <prefix>.cpu.txt / .gpu.txt
    const char* compare;            // --compare <file>: a --dump file from another run
} opts_t;

// The grid search on one path, its stages, and its critical points and edges against the certified ones (ref, or NULL)
static void run_grid(bench_t* b, const bench_file_t* file, const opts_t* o, md_topo_gto_desc_t desc, md_gpu_stream_t s, const md_topo_extremum_graph_t* ref, double* out_ms) {
    const char* path = s ? "GPU" : "CPU";
    desc.search = MD_TOPO_GTO_SEARCH_GRID;
    desc.grid_spacing = o->spacing;
    const int nrep = b->reps;
    run_t* runs = (run_t*)calloc(nrep, sizeof(run_t));
#if MD_ENABLE_GPU
    // the density on the device beforehand, as a viewer has it
    if (s) desc.gpu_dmat = md_gto_gpu_dmat_upload(s, desc.dmat);
    if (s && !o->no_warmup) {
        run_t warm;
        run_once(&warm, &desc, s);
        md_topo_extremum_graph_free(&warm.graph);
    }
#endif
    static bench_times_t times;
    times.num = 0;
    bool ok = true, deterministic = true;
    for (int r = 0; r < nrep; ++r) {
        ok &= run_once(&runs[r], &desc, s);
        bench_add(b, &times, runs[r].ms_total);
        if (r > 0 && !same_bytes(&runs[0].graph, &runs[r].graph)) deterministic = false;
    }
    const md_topo_gto_info_t* i0 = &runs[0].info;
    const md_topo_extremum_graph_t* g = &runs[0].graph;
    uint32_t c[MD_TOPO_NUM_TYPES] = {0};
    md_topo_count_vertex_types(c, g);
    printf("  grid %s %9.1f ms: setup %.1f, lattice %.1f (%.2f Bohr, %.0f k points), interpolant %.1f (%llu starts), Newton %.1f (%llu starts, %llu evaluations), edges %.1f (%u paths, %llu evaluations)\n",
           path, MED(ms_total), MED(info.ms_setup), MED(info.ms_grid), i0->grid_spacing, (double)i0->num_grid_points * 1e-3, MED(info.ms_grid_candidates),
           (unsigned long long)i0->num_grid_seeds, MED(info.ms_grid_polish), (unsigned long long)i0->num_grid_starts, (unsigned long long)i0->num_grid_point_evals,
           MED(info.ms_separatrices), i0->num_separatrix_paths, (unsigned long long)i0->num_separatrix_evals);
    printf("       max/bcp/rcp/ccp %u/%u/%u/%u, max - bcp + rcp - ccp = %d, %u edges; %u places searched again on the finer lattice, %u still open%s\n",
           c[MD_TOPO_MAXIMUM], c[MD_TOPO_SPLIT_SADDLE], c[MD_TOPO_JOIN_SADDLE], c[MD_TOPO_MINIMUM], i0->poincare_hopf, g->num_edges,
           i0->num_grid_refined, i0->num_grid_open, i0->consistent ? "" : " (NOT CONSISTENT)");
    printf("       critical points rounded to 1e-9: hash %016llx\n", (unsigned long long)cp_hash_rounded(g));
    if (!ok) bench_error(b, "%s: the grid search reported failure", file->name);
    if (!deterministic) bench_error(b, "%s: the grid search is not deterministic, the runs differ", file->name);
    if (s && !i0->used_gpu) printf("       the GPU was not used (fell back to the CPU)\n");
    if (o->dump) {
        char fn[1100];
        snprintf(fn, sizeof(fn), "%s.grid.%s.txt", o->dump, s ? "gpu" : "cpu");
        dump_cps(fn, g);
        printf("       critical points written to %s\n", fn);
    }
    if (ref) {
        double dmax = 0.0;
        uint32_t* map = (uint32_t*)calloc(MD_MAX(ref->num_vertices, 1), sizeof(uint32_t));
        if (same_cps(ref, g, 1.0e-5, &dmax, map)) {
            const uint32_t nc = common_edges(ref, g, map);
            printf("       against the certified: the same critical points (max position difference %.2g Bohr); %u common edges, %u only there, %u only here\n",
                   dmax, nc, ref->num_edges - nc, g->num_edges - nc);
        } else {
            printf("       against the certified: OTHER critical points (%u; certified %u)\n", g->num_vertices, ref->num_vertices);
            list_unmatched("certified", ref, g, 1.0e-5, 40);
            list_unmatched("grid", g, ref, 1.0e-5, 40);
        }
        free(map);
    }
    *out_ms = MED(ms_total);
    for (int r = 0; r < nrep; ++r) md_topo_extremum_graph_free(&runs[r].graph);
    free(runs);
#if MD_ENABLE_GPU
    if (s) md_gto_gpu_dmat_destroy(s, desc.gpu_dmat);
#endif
}

static bool run_file(bench_t* b, const bench_file_t* file, const opts_t* o, result_t* res) {
    input_t in;
    if (!input_load(b, &in, file)) return false;
    const bench_qm_t* q = &in.q;
    printf("%s: %zu atoms, %zu shells, %zu primitives, %zu Cartesian AOs\n", file->name, q->num_atoms,
           (size_t)q->basis.num_shells, (size_t)q->basis.num_primitives, q->num_ao);
    {
        // the input as the search sees it (geometry, basis, D): equal fingerprints, equal inputs, whatever the file
        uint64_t h = bench_hash(BENCH_HASH, q->xyz, sizeof(float) * 3 * q->num_atoms);
        h = bench_hash(h, q->basis.shells, sizeof(*q->basis.shells) * q->basis.num_shells);
        h = bench_hash(h, q->basis.alpha, sizeof(*q->basis.alpha) * q->basis.num_primitives);
        h = bench_hash(h, q->basis.coeff, sizeof(*q->basis.coeff) * q->basis.num_primitives);
        h = bench_hash(h, in.density, sizeof(double) * q->num_ao * q->num_ao);
        printf("  input fingerprint %016llx (geometry, basis, density matrix)\n", (unsigned long long)h);
    }
    if (o->tiles[0] > 0.0) {
        in.have_cut = qm_test_dmat_from_matrix_at(&in.dm_cut, &q->basis, q->xyz, 0, in.density, o->tiles[0], o->tiles[1], q->arena);
        if (!in.have_cut) bench_error(b, "--tiles: the pattern could not be made");
    }
    if (in.have_cut) {
        const uint64_t total = (uint64_t)in.dm_cut.nt * (in.dm_cut.nt + 1) / 2;
        printf("  --tiles: D cut to the tiles of md_gto_dmat_t at %.1e, margin %.3g Bohr: %llu of %llu tile pairs (%.1f%%)\n", o->tiles[0], o->tiles[1],
               (unsigned long long)in.dm_cut.num_tiles, (unsigned long long)total, 100.0 * (double)in.dm_cut.num_tiles / (double)MD_MAX(total, 1));
    }
    if (o->certified) printf("  %-4s %10s %8s %10s %10s %8s %9s %8s %8s %7s | %9s %6s %5s | %s\n", "path", "total ms", "setup", "sweep",
           "gpu", "polish", "cpu lvls", "host", "separ.", "clust.", "cubes", "escal.", "disp.", "max/bcp/rcp/ccp");

    md_topo_gto_desc_t desc = {
        .basis = &q->basis,
        .atom_xyz = q->xyz,
        .dmat = &in.dm,
        .rho_min = o->rho_min,
        .h_min = 1.0e-4,
        .trace_separatrices = true,
        .executor = bench_executor(b, o->threads),
    };

    *res = (result_t){ .name = file->name, .cpu_ms = -1.0, .gpu_ms = -1.0, .grid_cpu_ms = -1.0, .grid_gpu_ms = -1.0 };
    md_topo_extremum_graph_t ref = { .alloc = md_get_heap_allocator() };        // the certified critical points
    bool have_ref = false;
    const int reps = b->reps;
    const bool want_cpu = !o->gpu_only, want_gpu = b->gpu != NULL;
    run_t cpu_ref;  memset(&cpu_ref, 0, sizeof(cpu_ref));
    bool have_cpu = false;
    run_t* runs = (run_t*)calloc(reps, sizeof(run_t));

    for (int pass = 0; pass < 2 && o->certified; ++pass) {
        const bool gpu = pass == 1;
        if (gpu ? !want_gpu : !want_cpu) continue;
        md_gpu_stream_t s = gpu ? b->gpu : NULL;
        if (gpu && !o->no_warmup) {
            // first use of the kernels on this input: driver-side compilation, allocations
            run_t warm;
            run_once(&warm, &desc, s);
            md_topo_extremum_graph_free(&warm.graph);
        }
        bool ok = true, deterministic = true;
        static bench_times_t times;     // what counts as timed: the rows are of the runs
        times.num = 0;
        for (int r = 0; r < reps; ++r) {
            ok &= run_once(&runs[r], &desc, s);
            bench_add(b, &times, runs[r].ms_total);
            if (r > 0 && !same_bytes(&runs[0].graph, &runs[r].graph)) deterministic = false;
        }
        const int nrep = reps;
        print_row(gpu ? "GPU" : "CPU", runs, nrep, gpu);
        if (!ok) bench_error(b, "%s: the search reported failure", file->name);
        if (!deterministic) bench_error(b, "%s: not deterministic, the runs differ", file->name);
        if (gpu && !runs[0].info.used_gpu) printf("       the GPU was not used (fell back to the CPU)\n");
        {
            const md_topo_gto_info_t* i0 = &runs[0].info;
            const uint64_t ev = i0->num_box_evals, sk = i0->num_children_skipped;
            printf("       %llu children excluded by their parent's expansion (%.0f%% of %llu)",
                   (unsigned long long)sk, ev + sk ? 100.0 * (double)sk / (double)(ev + sk) : 0.0, (unsigned long long)(ev + sk));
            if (gpu && i0->num_gpu_batches) printf(", %llu GPU batches, %.0f local AOs on average", (unsigned long long)i0->num_gpu_batches,
                                                   (double)i0->num_gpu_rows / (double)i0->num_gpu_batches);
            if (gpu) printf(", %llu cubes on the CPU (escalated subtrees)", (unsigned long long)(i0->num_box_evals - i0->num_gpu_box_evals));
            printf(", local AOs <= %u", i0->local_ao_bound);
            if (gpu && i0->gpu_density_bytes) {
                const double dense = 4.0 * (double)q->num_ao * (double)q->num_ao;
                printf(", D on the GPU %s %.3f MB (dense %.3f)", (double)i0->gpu_density_bytes == dense ? "dense" : "as tiles",
                       i0->gpu_density_bytes / 1e6, dense / 1e6);
            }
            printf("\n");
            {
                const md_topo_extremum_graph_t* g0 = &runs[0].graph;
                uint64_t hv = bench_hash(BENCH_HASH, g0->vertices, sizeof(md_topo_vert_t) * g0->num_vertices);
                hv = bench_hash(hv, g0->types, sizeof(*g0->types) * g0->num_vertices);
                const uint64_t he = bench_hash(BENCH_HASH, g0->edges, sizeof(md_topo_edge_t) * g0->num_edges);
                printf("       result hashes (to compare runs and builds): critical points %016llx, edges %016llx; critical points rounded to 1e-9 %016llx\n",
                       (unsigned long long)hv, (unsigned long long)he, (unsigned long long)cp_hash_rounded(g0));
                if (o->dump) {
                    char fn[1100];
                    snprintf(fn, sizeof(fn), "%s.%s.txt", o->dump, gpu ? "gpu" : "cpu");
                    dump_cps(fn, g0);
                    printf("       critical points written to %s\n", fn);
                }
                if (o->compare) {
                    md_topo_extremum_graph_t ref;
                    if (!load_cps(o->compare, &ref)) {
                        bench_error(b, "--compare: %s could not be read", o->compare);
                    } else {
                        printf("       against %s (%u critical points; position tolerance 1e-4 Bohr, as written):\n", o->compare, ref.num_vertices);
                        const uint32_t num_there = list_unmatched("there", &ref, g0, 1.0e-4, 40);
                        const uint32_t num_here  = list_unmatched("here", g0, &ref, 1.0e-4, 40);
                        printf("         %u only there, %u only here\n", num_there, num_here);
                        free(ref.vertices);
                        free(ref.types);
                    }
                }
            }
            printf("       screening: local radius %.2f Bohr (far %.2f, rung %u), at an atom %.0f local AOs (far %.0f), Hessian tail sampled %.2g",
                   i0->screening_radius_local, i0->screening_radius_far, i0->screening_rung, i0->screening_aos_local, i0->screening_aos_far,
                   i0->screening_tail_sampled);
            if (gpu) printf(", charged to a GPU batch at most %.2g", i0->screening_tail_max);
            printf("\n");
            if (i0->num_separatrix_paths) {
                printf("       separatrices: %u paths (%u reached no CP), %llu point evaluations (the longest path %u)",
                       i0->num_separatrix_paths, i0->num_separatrix_open, (unsigned long long)i0->num_separatrix_evals, i0->max_separatrix_evals);
                if (i0->separatrices_on_gpu) {
                    printf(", on the GPU in %u dispatches (half of the paths ended after %.1f s, 90%% after %.1f s, 99%% after %.1f s)",
                           i0->num_separatrix_dispatches, i0->ms_separatrix_gpu_ended[0] * 1e-3, i0->ms_separatrix_gpu_ended[1] * 1e-3,
                           i0->ms_separatrix_gpu_ended[2] * 1e-3);
                    if (i0->num_separatrix_cpu_paths) printf(", %u paths on the CPU (%.0f local AOs per evaluation)", i0->num_separatrix_cpu_paths, i0->separatrix_mean_local_aos);
                    printf("\n");
                } else {
                    printf(", %.0f local AOs per evaluation (block %.0f)\n", i0->separatrix_mean_local_aos, i0->separatrix_mean_block_aos);
                }
            }
            printf("       progress reported (desc.progress, an estimate) at");
            for (int m = 0; m < NUM_PROGRESS_MARKS; ++m) printf("%s %.0f%%", m ? "," : "", 100.0 * progress_marks[m]);
            printf(" of the wall time:");
            for (int m = 0; m < NUM_PROGRESS_MARKS; ++m) printf(" %.0f%%", 100.0 * runs[0].progress[m]);
            printf("\n");
        }
        // --tiles: once more with the cut D, on the last path asked for, against this path's whole D
        if (in.have_cut && pass == (want_gpu ? 1 : 0)) {
            md_topo_gto_desc_t cut_desc = desc;
            cut_desc.dmat = &in.dm_cut;
            run_t cut;
            const bool cut_ok = run_once(&cut, &cut_desc, s);
            printf("       D cut to the tiles (%s, %.0f ms%s):\n", gpu ? "GPU" : "CPU", cut.ms_total,
                   cut_ok ? (cut.info.complete ? ", complete" : ", INCOMPLETE") : ", the run reported failure");
            compare_cut(&runs[0].graph, &cut.graph, 1.0e-3);
            md_topo_extremum_graph_free(&cut.graph);
        }
        if (gpu) res->gpu_ms = MED(ms_total); else res->cpu_ms = MED(ms_total);
        if (!have_ref) {
            md_topo_extremum_graph_copy(&ref, &runs[0].graph);
            have_ref = true;
        }
        if (!gpu) {
            cpu_ref = runs[0];
            runs[0].graph = (md_topo_extremum_graph_t){0};
            have_cpu = true;
        } else if (have_cpu) {
            double dmax = 0.0;
            uint32_t* map = (uint32_t*)calloc(MD_MAX(cpu_ref.graph.num_vertices, 1), sizeof(uint32_t));
            const bool same = same_cps(&cpu_ref.graph, &runs[0].graph, 1.0e-5, &dmax, map);
            if (!same) {
                bench_error(b, "%s: the GPU and the CPU find other critical points (%u and %u)", file->name, runs[0].graph.num_vertices, cpu_ref.graph.num_vertices);
                list_unmatched("CPU", &cpu_ref.graph, &runs[0].graph, 1.0e-5, 40);
                list_unmatched("GPU", &runs[0].graph, &cpu_ref.graph, 1.0e-5, 40);
            } else {
                const uint32_t ne_c = cpu_ref.graph.num_edges, ne_g = runs[0].graph.num_edges;
                const uint32_t nc = common_edges(&cpu_ref.graph, &runs[0].graph, map);
                printf("       GPU vs CPU: same critical points (max position difference %.2g Bohr); ", dmax);
                if (nc == ne_c && nc == ne_g) printf("same edges (%u)\n", nc);
                else printf("edges differ: %u common, %u only on the CPU, %u only on the GPU%s\n", nc, ne_c - nc, ne_g - nc,
                            runs[0].info.separatrices_on_gpu ? " (separatrices traced in fp32 on the GPU)" : " (MISMATCH)");
            }
            free(map);
        }
        for (int r = 0; r < reps; ++r) md_topo_extremum_graph_free(&runs[r].graph);
    }

#if MD_ENABLE_GPU
    if (o->profile && want_gpu && o->certified) {
        desc.profile_gpu_kernels = true;
        run_t warm;
        run_once(&warm, &desc, b->gpu);
        md_topo_extremum_graph_free(&warm.graph);
        for (int r = 0; r < reps; ++r) run_once(&runs[r], &desc, b->gpu);
        const int nrep = reps;
        const double ao = MED(info.ms_gpu_ao), gemm = MED(info.ms_gpu_gemm), epi = MED(info.ms_gpu_epilogue), dec = MED(info.ms_gpu_decide);
        const double wait = MED(info.ms_sweep_gpu_wait);
        const double k = ao + gemm + epi + dec;
        const double gflop = runs[0].info.gpu_gemm_flop * 1.0e-9;
        printf("  GPU kernels, each waited for (sweep %.1f ms in this mode):\n", MED(info.ms_sweep));
        printf("       ao %.1f ms (%.0f%%) | gemm %.1f ms (%.0f%%, %.0f GFLOP/s) | epilogue %.1f ms (%.0f%%) | decide %.1f ms (%.0f%%) | uploads, readbacks, waits %.1f ms\n",
               ao, 100.0 * ao / (k > 0 ? k : 1), gemm, 100.0 * gemm / (k > 0 ? k : 1), gemm > 0 ? gflop / (gemm * 1.0e-3) : 0.0,
               epi, 100.0 * epi / (k > 0 ? k : 1), dec, 100.0 * dec / (k > 0 ? k : 1), wait - k > 0 ? wait - k : 0.0);
        printf("       host: forming and launching chunks %.1f ms | outcomes and child batches %.1f ms\n",
               MED(info.ms_sweep_host_launch), MED(info.ms_sweep_host_outcomes));
        static bool kernel_stats_printed = false;
        if (!kernel_stats_printed) {    // the same for every input: once
            kernel_stats_printed = true;
            bool any = false;
            for (uint32_t i = 0; i < md_topo_gto_gpu_kernel_count(); ++i) {
                const char* name = NULL;
                md_gpu_kernel_info_t ki;
                if (!md_topo_gto_gpu_kernel_info(md_gpu_stream_device(b->gpu), i, &name, &ki)) continue;
                if (!ki.stats[0]) continue;
                if (!any) printf("  GPU kernels as the driver compiled them (registers and shared memory decide the groups per SM):\n");
                any = true;
                printf("       %-11s %4u threads: %s\n", name, ki.group_size[0] * ki.group_size[1] * ki.group_size[2], ki.stats);
            }
            if (!any) printf("  GPU kernels as the driver compiled them: the driver reports no statistics\n");
        }
        for (int r = 0; r < reps; ++r) md_topo_extremum_graph_free(&runs[r].graph);
        desc.profile_gpu_kernels = false;
    }
#endif
    if (have_cpu) md_topo_extremum_graph_free(&cpu_ref.graph);
    free(runs);
    if (o->grid && want_cpu) run_grid(b, file, o, desc, NULL, have_ref ? &ref : NULL, &res->grid_cpu_ms);
    if (o->grid && want_gpu) run_grid(b, file, o, desc, b->gpu, have_ref ? &ref : NULL, &res->grid_gpu_ms);
    md_topo_extremum_graph_free(&ref);
    bench_qm_free(&in.q);
    printf("\n");
    return true;
}

void bench_topo(bench_t* b) {
    static const char* defaults[] = { "molden/h2o_ccpvdz.molden", "vlx/h2o.h5", "vlx/acro-xps.h5", "vlx/amide.h5", "vlx/mol.h5" };
    opts_t o = { .tiles = { 0.0, 1.0 } };
    const char* search = bench_opt_str(b, "--search", "both", "certified, grid or both");
    o.certified = strcmp(search, "grid") != 0;
    o.grid      = strcmp(search, "certified") != 0;
    if (o.certified && o.grid && strcmp(search, "both") != 0) bench_error(b, "--search: certified, grid or both");
    o.spacing   = bench_opt_f64 (b, "--spacing", 0.0, "the grid search's lattice, Bohr; 0: its default");
    o.rho_min   = bench_opt_f64 (b, "--rho",     1.0e-4, "rho_min");
    o.threads   = bench_opt_int (b, "--threads", b->num_cores, "CPU worker threads");
    const bool cpu_only = bench_opt_flag(b, "--cpu", "only the CPU's path");
    o.gpu_only  = bench_opt_flag(b, "--gpu",       "only the GPU's path");
    o.no_warmup = bench_opt_flag(b, "--no-warmup", "no untimed GPU run first");
    o.profile   = bench_opt_flag(b, "--profile",   "also a GPU run with every kernel timed");
    o.dump      = bench_opt_str (b, "--dump",    NULL, "write the critical points to <s>.cpu.txt and <s>.gpu.txt");
    o.compare   = bench_opt_str (b, "--compare", NULL, "list the critical points that differ from a --dump file");
    bench_opt_list(b, "--tiles", o.tiles, 2, 2, "also D in tiles at this cutoff and margin; 0: not");
    if (cpu_only && o.gpu_only) bench_error(b, "--cpu and --gpu: one of them");
    if (o.tiles[0] < 0.0 || o.tiles[1] < 0.0) bench_error(b, "--tiles: a cutoff > 0 and a margin >= 0");
    if (!cpu_only) bench_opt_gpu(b);
    bench_opt_files(b, "vlx/", defaults, MD_COUNTOF(defaults));
    if (!bench_begin(b)) return;
    if (o.gpu_only && !b->gpu) {
        bench_error(b, "--gpu: there is none");
        return;
    }
#if MD_ENABLE_GPU
    if (b->gpu) {
        md_topo_gpu_initialize(md_gpu_stream_device(b->gpu));   // kernel creation is not part of any run
        md_gto_gpu_initialize(md_gpu_stream_device(b->gpu));    // the grid search's lattice
        printf("GEMM %s\n", MD_GTO_GPU_GEMM_CORE_REVISION);     // the sweep's GEMM, on the shared GEMM core
    }
#endif
    if (o.grid) printf("%s\n", MD_TOPO_GTO_GRID_REVISION);
    printf("rho_min %.3g | h_min 1e-4 | separatrices traced | %d CPU threads | %d timed runs (GPU %s), median shown\n\n",
           o.rho_min, o.threads, b->reps, o.no_warmup ? "without a warm-up" : "after one warm-up");

    result_t* results = md_alloc(b->arena, sizeof(result_t) * (size_t)MD_MAX(b->num_files, 1));
    int num_results = 0;
    for (int i = 0; i < b->num_files; ++i) {
        if (bench_want(b, b->files[i].name) && run_file(b, &b->files[i], &o, &results[num_results])) num_results += 1;
    }

    printf("summary (total wall time per search, median)\n");
    printf("  %-28s %12s %12s %9s %12s %12s\n", "dataset", "CPU ms", "GPU ms", "CPU/GPU", "grid CPU ms", "grid GPU ms");
    for (int i = 0; i < num_results; ++i) {
        const result_t* r = &results[i];
        char c[32] = "-", g[32] = "-", x[32] = "-", gc[32] = "-", gg[32] = "-";
        if (r->cpu_ms >= 0) snprintf(c, sizeof(c), "%.1f", r->cpu_ms);
        if (r->gpu_ms >= 0) snprintf(g, sizeof(g), "%.1f", r->gpu_ms);
        if (r->cpu_ms > 0 && r->gpu_ms > 0) snprintf(x, sizeof(x), "%.2fx", r->cpu_ms / r->gpu_ms);
        if (r->grid_cpu_ms >= 0) snprintf(gc, sizeof(gc), "%.1f", r->grid_cpu_ms);
        if (r->grid_gpu_ms >= 0) snprintf(gg, sizeof(gg), "%.1f", r->grid_gpu_ms);
        printf("  %-28s %12s %12s %9s %12s %12s\n", r->name, c, g, x, gc, gg);
    }
#if MD_ENABLE_GPU
    if (b->gpu) {
        md_topo_gpu_shutdown();
        md_gto_gpu_shutdown();
    }
#endif
}
