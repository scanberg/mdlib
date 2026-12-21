/* md_benchmark point_cloud: what depositing a point cloud (md_point_cloud.h) costs on the GPU, in 32-bit fixed point, and
   smoothing it (shaders/bench_point_cloud.slang): the density window's shared grid would be made so, a channel per
   dataset, again when a dataset is placed elsewhere, its frames change, or (the smoothing alone) its sigma does.

   The kernels are this benchmark's own, where such a deposit was first measured. The library's (md_point_cloud_gpu.h,
   src/shaders/analysis/md_point_cloud.slang) were made after them: a change there does not show here.

   md_benchmark point_cloud [source] [--dims n] [--sigma A] [--frames a,b] [--check] [--only "as they come",code,morton]
     source, one of:
       --synthetic N,F        N points over F frames, clustered as an sdf's are (default 93500000 over 2345: the
                              amyloid benchmark's count), in a box of 50 A; --groups G spreads them over G groups of
                              differing weights (the last 0), --periodic makes the box a periodic cell
       --top file --traj file an sdf evaluated over a trajectory (centered.gro and amyloid-pftaa.xtc), by the script
                              of --script (default: the amyloid benchmark's), on --threads threads
       --points file          points saved before with --save file (so an evaluation is made once)
     --dims n                 the grid, n^3 (default: the cloud's own for --traj and --points, 400 for --synthetic)
     --voxel A                the grid's voxels, Angstrom: as many as span the box (in place of --dims)
     --voxel-sigma f          the same, f x sigma (a third, 0.33, is plenty for a Gaussian of sigma)
     --sigma A                the smoothing, Angstrom (default: the cloud's; of a cloud whose groups each have their own,
                              the narrowest of them, all groups deposited together here; else 1). The deposit itself blurs by a voxel
                              (a variance of h^2 / 6 an axis): the Gaussian smoothed with is that much narrower
     --frames a,b             the frames deposited, [a, b) (default: all)
     --check                  the GPU's deposit and smoothing against md_point_cloud_deposit and md_volume_smooth, on
                              the first frames (up to 2 M points) on a grid of at most 128^3

   Times are GPU milliseconds per pass, from md_gpu_stream_profile, and the wall time of the whole (submission to
   completion) per repetition. The deposit is timed with each frame's points as they come, sorted by their codes, and
   sorted in Morton order: only the order of the frames matters, so VIAL could publish them sorted within each, which
   makes the atomics hit memory far more coherently (and the sums, integers, are the same whatever the order: --check
   compares the three bit for bit). The smoothing is tiled (pc_smooth_z, pc_smooth_xy: groupshared memory) up to a radius of
   32 voxels, above it as at first (pc_smooth: each input read 2 radius + 1 times). The grid is the cloud's own here
   (identity placement); a shared grid's transform costs the same, a matrix per point. */

#include "bench.h"

#if MD_ENABLE_GPU
#include <core/md_gpu.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_common.h>
#include <core/md_os.h>
#include <core/md_str.h>
#include <core/md_sort.h>
#include <md_point_cloud.h>
#include <md_attributes.h>
#include <md_infer.h>
#include <md_io.h>
#include <md_system.h>
#include <md_vial.h>

#include "bench_point_cloud_shaders.inl"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DEFAULT_SCRIPT "s = sdf(polymer(), particle(resname='PFT'), 25.0, samples=8)"

/* Mirror of Args (bench_point_cloud.slang) */
typedef struct pc_args_t {
    md_gpu_float4 g0, g1, g2;
    md_gpu_uint4  dims;
    md_gpu_uint4  bits;
    md_gpu_float4 pad;
    md_gpu_addr_t codes, weights, group_weights, sum, field, src, dst, kern, meta;
    uint32_t beg, end, width;
    float    wmax;
    uint32_t axis;
    int32_t  radius;
    float    norm;
    uint32_t rows;
} pc_args_t;

/* The points, owned here or viewing an evaluation's */
typedef struct cloud_t {
    md_point_cloud_t pc;
    uint32_t*  codes;           /* owned (synthetic, loaded), else NULL */
    uint64_t*  offsets;
    double*    group_weights;
    double*    group_sigmas;    /* NULL: none */
} cloud_t;

static void cloud_free(cloud_t* c) {
    free(c->codes);
    free(c->offsets);
    free(c->group_weights);
    free(c->group_sigmas);
    memset(c, 0, sizeof(*c));
}

/* ------------------------------------------------------------------------------------------------------------------
   Sources */

static uint64_t rng_state = 0x9E3779B97F4A7C15ull;
static inline uint64_t rng_u64(void) {
    uint64_t x = rng_state;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    rng_state = x;
    return x * 0x2545F4914F6CDD1Dull;
}
static inline double rng_unit(void) { return (double)(rng_u64() >> 11) * (1.0 / 9007199254740992.0); }
static inline double rng_normal(void) {
    const double u = rng_unit() + 1e-300, v = rng_unit();
    return sqrt(-2.0 * log(u)) * cos(6.283185307179586 * v);
}

/* N points over F frames in a box of 50 A about 0: as an sdf's, mostly about a few hundred sites of differing width
   and weight, a fifth about five tight ones (where the atomics contend most), a tenth anywhere */
static bool cloud_synthetic(cloud_t* c, uint64_t n, uint32_t frames, uint32_t dims, uint32_t groups, bool periodic) {
    md_point_cloud_t* pc = &c->pc;
    memset(c, 0, sizeof(*c));
    const double len[3] = {50.0, 50.0, 50.0};
    for (int a = 0; a < 3; ++a) {
        pc->box.origin[a] = -25.0;
        pc->box.axes[a][a] = len[a];
        pc->box.pad[a] = periodic ? 0.0 : 0.5 / dims;
    }
    pc->box.periodic = periodic;
    groups = MD_MAX(groups, 1u);
    md_point_cloud_layout(pc->box.bits, groups, len);
    pc->dims[0] = pc->dims[1] = pc->dims[2] = dims;
    pc->sigma = 1.0;
    pc->num_frames = frames;
    c->codes = (uint32_t*)malloc(n * sizeof(uint32_t));
    c->offsets = (uint64_t*)malloc((frames + 1) * sizeof(uint64_t));
    if (!c->codes || !c->offsets) return false;

    enum { SITES = 300, HOT = 5 };
    double site[SITES][3], width[SITES], cum[SITES];
    double tot = 0.0;
    for (int s = 0; s < SITES; ++s) {
        for (int a = 0; a < 3; ++a) site[s][a] = (rng_unit() - 0.5) * 35.0;
        width[s] = 0.3 + 1.7 * rng_unit();
        tot += pow(rng_unit() + 1e-3, -1.5);   /* a few sites far heavier than the rest */
        cum[s] = tot;
    }
    for (uint32_t f = 0; f <= frames; ++f) c->offsets[f] = n * f / frames;
    for (uint64_t i = 0; i < n; ++i) {
        const double r = rng_unit();
        double p[3];
        if (r < 0.1) {
            for (int a = 0; a < 3; ++a) p[a] = (rng_unit() - 0.5) * 50.0;
        } else if (r < 0.3) {
            const int s = (int)(rng_u64() % HOT);
            for (int a = 0; a < 3; ++a) p[a] = site[s][a] + 0.2 * rng_normal();
        } else {
            const double t = rng_unit() * tot;
            int lo = 0, hi = SITES - 1;
            while (lo < hi) { const int mid = (lo + hi) / 2; if (cum[mid] < t) lo = mid + 1; else hi = mid; }
            for (int a = 0; a < 3; ++a) p[a] = site[lo][a] + width[lo] * rng_normal();
        }
        double u[3];
        for (int a = 0; a < 3; ++a) u[a] = (p[a] - pc->box.origin[a]) / len[a];
        if (!md_point_cloud_within(&pc->box, u)) { --i; continue; }
        c->codes[i] = md_point_cloud_encode(&pc->box, u, (uint32_t)(rng_u64() % groups));
    }
    pc->codes = c->codes;
    pc->offsets = c->offsets;
    pc->num_groups = groups;
    /* Groups weigh differently, the last of several nothing */
    c->group_weights = (double*)malloc(groups * sizeof(double));
    for (uint32_t g = 0; g < groups; ++g) c->group_weights[g] = groups == 1 ? 1.0 : (g + 1 == groups ? 0.0 : 0.5 + 1.5 * rng_unit());
    pc->group_weights = c->group_weights;
    return true;
}

/* An sdf evaluated over a trajectory; its points copied out, so that nothing of the evaluation is kept */
static bool cloud_vial(bench_t* b, cloud_t* c, const char* top, const char* traj, const char* script, int threads) {
    memset(c, 0, sizeof(*c));
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(64));
    md_system_t sys = {.alloc = arena};
    md_system_state_t st = {.alloc = arena};
    const md_executor_t* ex = bench_executor(b, threads);
    const md_str_t traj_path = md_str_from_cstr(traj);
    const md_io_format_info_t* format = md_io_format_info(md_io_format_from_file(traj_path));
    md_tick_t t0 = md_tick_now();
    if (!bench_load_system(&sys, &st, md_str_from_cstr(top), NULL) || !md_system_infer(&sys, &st, ex) ||
        !format->publish_run || !format->publish_run(&sys, traj_path, MD_STR_LIT("run/md"), 0)) {
        bench_error(b, "%s with %s: could not be loaded", top, traj);
        md_system_free(&sys);
        md_arena_allocator_destroy(arena);
        return false;
    }
    const double load_s = bench_ms_since(t0) * 1e-3;
    t0 = md_tick_now();
    md_vial_compile_desc_t cd = {.sys = &sys, .run = MD_STR_LIT("run/md")};
    md_vial_program_t* prog = md_vial_compile(md_str_from_cstr(script), &cd, md_get_heap_allocator());
    const md_vial_diagnostic_t* diag = NULL;
    const size_t nd = prog ? md_vial_diagnostics(prog, &diag) : 0;
    for (size_t i = 0; i < nd; ++i) fprintf(stderr, "%s: " MD_STR_FMT "\n", diag[i].code, MD_STR_ARG(diag[i].message));
    md_vial_eval_desc_t ed = {.sys = &sys, .run = MD_STR_LIT("run/md"), .executor = ex};
    md_vial_eval_t* ev = prog ? md_vial_eval_create(prog, &ed, md_get_heap_allocator()) : NULL;
    bool ok = ev && md_vial_eval_run(ev);
    const double eval_s = bench_ms_since(t0) * 1e-3;
    md_point_cloud_t view;
    ok = ok && md_point_cloud_from_attributes(&view, md_vial_eval_attributes(ev), "script/s");
    if (!ok) {
        bench_error(b, "the script gave no point cloud named s (its output must be a sdf() or density(), named s)");
    } else {
        printf("loaded in %.1f s, evaluated in %.1f s on %u threads\n", load_s, eval_s, md_executor_num_threads(ex));
        const uint64_t n = view.offsets[view.num_frames];
        c->pc = view;
        c->codes = (uint32_t*)malloc(n * sizeof(uint32_t));
        c->offsets = (uint64_t*)malloc((view.num_frames + 1) * sizeof(uint64_t));
        c->group_weights = (double*)malloc(view.num_groups * sizeof(double));
        if (view.group_sigmas) {
            c->group_sigmas = (double*)malloc(view.num_groups * sizeof(double));
            memcpy(c->group_sigmas, view.group_sigmas, view.num_groups * sizeof(double));
        }
        memcpy(c->codes, view.codes, n * sizeof(uint32_t));
        memcpy(c->offsets, view.offsets, (view.num_frames + 1) * sizeof(uint64_t));
        memcpy(c->group_weights, view.group_weights, view.num_groups * sizeof(double));
        c->pc.codes = c->codes;
        c->pc.offsets = c->offsets;
        c->pc.group_weights = c->group_weights;
        c->pc.group_sigmas = c->group_sigmas;
        /* Not kept: what a deposit here does not read */
        c->pc.weights = NULL;
        c->pc.added = NULL;
        c->pc.bulk = NULL;
        c->pc.cells = NULL;
        if (view.weights) printf("(its per-point weights are not deposited here: every point weighs 1)\n");
    }
    if (ev) md_vial_eval_free(ev);
    if (prog) md_vial_program_free(prog);
    md_system_free(&sys);
    md_arena_allocator_destroy(arena);
    return ok;
}

/* --save and --points: the box, the layout, the frames and the codes, as they are in memory */
typedef struct file_header_t {
    char     magic[8];          /* "MDPCLD1"; "MDPCLD2" with each group's sigma after its weights */
    double   origin[3], axes[3][3], pad[3], sigma;
    uint32_t bits[4], dims[3], periodic, num_groups;
    uint64_t num_frames;
} file_header_t;

static bool cloud_save(const cloud_t* c, const char* path) {
    FILE* f = fopen(path, "wb");
    if (!f) return false;
    const md_point_cloud_t* pc = &c->pc;
    file_header_t h = {0};
    memcpy(h.magic, pc->group_sigmas ? "MDPCLD2" : "MDPCLD1", 8);
    memcpy(h.origin, pc->box.origin, sizeof(h.origin));
    memcpy(h.axes, pc->box.axes, sizeof(h.axes));
    memcpy(h.pad, pc->box.pad, sizeof(h.pad));
    memcpy(h.bits, pc->box.bits, sizeof(h.bits));
    memcpy(h.dims, pc->dims, sizeof(h.dims));
    h.sigma = pc->sigma;
    h.periodic = pc->box.periodic;
    h.num_groups = pc->num_groups;
    h.num_frames = (uint64_t)pc->num_frames;
    const uint64_t n = pc->offsets[pc->num_frames];
    bool ok = fwrite(&h, sizeof(h), 1, f) == 1 &&
              (pc->group_weights ? fwrite(pc->group_weights, sizeof(double), pc->num_groups, f) == pc->num_groups
                                 : fwrite((double[]){1.0}, sizeof(double), 1, f) == 1 && pc->num_groups == 1) &&
              (!pc->group_sigmas || fwrite(pc->group_sigmas, sizeof(double), pc->num_groups, f) == pc->num_groups) &&
              fwrite(pc->offsets, sizeof(uint64_t), h.num_frames + 1, f) == h.num_frames + 1 &&
              fwrite(pc->codes, sizeof(uint32_t), n, f) == n;
    fclose(f);
    return ok;
}

static bool cloud_load(cloud_t* c, const char* path) {
    memset(c, 0, sizeof(*c));
    FILE* f = fopen(path, "rb");
    if (!f) return false;
    file_header_t h;
    bool ok = fread(&h, sizeof(h), 1, f) == 1 && (memcmp(h.magic, "MDPCLD1", 8) == 0 || memcmp(h.magic, "MDPCLD2", 8) == 0);
    const bool has_sigmas = ok && memcmp(h.magic, "MDPCLD2", 8) == 0;
    md_point_cloud_t* pc = &c->pc;
    if (ok) {
        memcpy(pc->box.origin, h.origin, sizeof(h.origin));
        memcpy(pc->box.axes, h.axes, sizeof(h.axes));
        memcpy(pc->box.pad, h.pad, sizeof(h.pad));
        memcpy(pc->box.bits, h.bits, sizeof(h.bits));
        memcpy(pc->dims, h.dims, sizeof(h.dims));
        pc->sigma = h.sigma;
        pc->box.periodic = h.periodic != 0;
        pc->num_groups = h.num_groups;
        pc->num_frames = (int64_t)h.num_frames;
        c->group_weights = (double*)malloc(h.num_groups * sizeof(double));
        c->offsets = (uint64_t*)malloc((h.num_frames + 1) * sizeof(uint64_t));
        if (has_sigmas) c->group_sigmas = (double*)malloc(h.num_groups * sizeof(double));
        ok = fread(c->group_weights, sizeof(double), h.num_groups, f) == h.num_groups &&
             (!has_sigmas || fread(c->group_sigmas, sizeof(double), h.num_groups, f) == h.num_groups) &&
             fread(c->offsets, sizeof(uint64_t), h.num_frames + 1, f) == h.num_frames + 1;
    }
    if (ok) {
        const uint64_t n = c->offsets[h.num_frames];
        c->codes = (uint32_t*)malloc(n * sizeof(uint32_t));
        ok = c->codes && fread(c->codes, sizeof(uint32_t), n, f) == n;
        pc->codes = c->codes;
        pc->offsets = c->offsets;
        pc->group_weights = c->group_weights;
        pc->group_sigmas = c->group_sigmas;
    }
    fclose(f);
    return ok;
}

/* ------------------------------------------------------------------------------------------------------------------
   Orders within each frame */

enum { ORDER_AS_IS, ORDER_CODE, ORDER_MORTON, NUM_ORDERS };
static const char* order_names[NUM_ORDERS] = {"as they come", "by code", "morton"};

/* Every 3rd bit from v's low 21 */
static inline uint64_t spread3(uint64_t v) {
    v &= 0x1FFFFFull;
    v = (v | (v << 32)) & 0x1F00000000FFFFull;
    v = (v | (v << 16)) & 0x1F0000FF0000FFull;
    v = (v | (v << 8))  & 0x100F00F00F00F00Full;
    v = (v | (v << 4))  & 0x10C30C30C30C30C3ull;
    v = (v | (v << 2))  & 0x1249249249249249ull;
    return v;
}

/* The codes with each frame's sorted: by the code itself (its group, then z, y, x: rows), or by the Morton order of
   its cell (and its group last) */
static uint32_t* sorted_codes(const md_point_cloud_t* pc, int order) {
    const uint64_t n = pc->offsets[pc->num_frames];
    uint32_t* out = (uint32_t*)malloc(MD_MAX(n, 1) * sizeof(uint32_t));
    memcpy(out, pc->codes, n * sizeof(uint32_t));
    uint64_t* keys = NULL;
    uint32_t* idx = NULL;
    size_t cap = 0;
    const uint32_t bx = pc->box.bits[0], by = pc->box.bits[1], bz = pc->box.bits[2];
    for (int64_t f = 0; f < pc->num_frames; ++f) {
        const uint64_t beg = pc->offsets[f], len = pc->offsets[f + 1] - beg;
        if (len < 2) continue;
        if (order == ORDER_CODE) {
            md_sort_radix_u32(out + beg, len);
            continue;
        }
        if (len > cap) {
            cap = len;
            keys = (uint64_t*)realloc(keys, cap * sizeof(uint64_t));
            idx = (uint32_t*)realloc(idx, cap * sizeof(uint32_t));
        }
        for (uint64_t i = 0; i < len; ++i) {
            const uint32_t c = pc->codes[beg + i];
            const uint64_t qx = c & ((1u << bx) - 1), qy = (c >> bx) & ((1u << by) - 1), qz = (c >> (bx + by)) & ((1u << bz) - 1);
            const uint64_t grp = (bx + by + bz) < 32 ? (uint64_t)(c >> (bx + by + bz)) : 0;
            keys[i] = (spread3(qz) << 2 | spread3(qy) << 1 | spread3(qx)) << 8 | grp;
        }
        md_argsort_radix_u64(idx, keys, len);
        for (uint64_t i = 0; i < len; ++i) out[beg + i] = pc->codes[beg + idx[i]];
    }
    free(keys);
    free(idx);
    return out;
}

/* ------------------------------------------------------------------------------------------------------------------
   The GPU passes */

typedef struct gpu_t {
    md_gpu_stream_t s;
    md_gpu_kernel_t k_count, k_max, k_scale, k_deposit, k_convert, k_smooth, k_smooth_z, k_smooth_xy;
} gpu_t;

typedef struct run_t {
    md_gpu_addr_t codes;        /* the order deposited: one of by_order */
    md_gpu_addr_t by_order[NUM_ORDERS];
    md_gpu_addr_t group_weights, sum, tmp, kern, meta;
    uint64_t beg, end;          /* the points deposited */
    uint32_t dims[3];
    float    sigma_vox[3];      /* the smoothing in voxels along each axis, less the deposit's own blur */
    float    voxel[3];          /* Angstrom */
    int      radius[3];
    double   scale;             /* read back after a run */
    uint32_t max_cell;
} run_t;

static void kernel_weights(float* out, int r, double s) {
    double tot = 0.0;
    for (int i = -r; i <= r; ++i) tot += exp(-0.5 * (double)i * i / (s * s));
    for (int i = -r; i <= r; ++i) out[i + r] = (float)(exp(-0.5 * (double)i * i / (s * s)) / tot);
}

static pc_args_t base_args(const cloud_t* c, const run_t* r) {
    pc_args_t a;
    memset(&a, 0, sizeof(a));
    /* The cloud's own grid: g = u dims - 0.5 */
    a.g0 = (md_gpu_float4){(float)r->dims[0], 0, 0, -0.5f};
    a.g1 = (md_gpu_float4){0, (float)r->dims[1], 0, -0.5f};
    a.g2 = (md_gpu_float4){0, 0, (float)r->dims[2], -0.5f};
    a.dims = (md_gpu_uint4){r->dims[0], r->dims[1], r->dims[2], c->pc.box.periodic ? 1u : 0u};
    a.bits = (md_gpu_uint4){c->pc.box.bits[0], c->pc.box.bits[1], c->pc.box.bits[2], c->pc.box.bits[3]};
    a.pad = (md_gpu_float4){(float)c->pc.box.pad[0], (float)c->pc.box.pad[1], (float)c->pc.box.pad[2], 0};
    a.codes = r->codes;
    a.group_weights = r->group_weights;
    a.sum = r->sum;
    a.field = r->sum;
    a.meta = r->meta;
    a.beg = (uint32_t)r->beg;
    a.end = (uint32_t)r->end;
    a.norm = 1.0f;
    double wmax = 0.0;
    for (uint32_t g = 0; g < c->pc.num_groups; ++g) wmax = MD_MAX(wmax, c->pc.group_weights ? c->pc.group_weights[g] : 1.0);
    a.wmax = (float)(c->pc.group_weights ? wmax : 1.0);
    return a;
}

/* The launch of n threads, a row at most 65535 groups of 256 of them: the least a device may allow (Vulkan's
   maxComputeWorkGroupCount; Metal allows more) */
static md_gpu_grid_t rows_for(md_gpu_kernel_t k, uint64_t n, uint32_t* width, uint32_t* rows) {
    *width = (uint32_t)MD_MIN(n, (uint64_t)65535 * 256);
    if (*width == 0) *width = 1;
    *rows = (uint32_t)((n + *width - 1) / *width);
    if (*rows == 0) *rows = 1;
    return md_gpu_grid_for(k, *width, *rows, 1);
}

/* One deposit and smoothing, recorded on the stream; field in r->sum (or r->tmp after an odd number of smoothing passes:
   the result's address is returned) */
enum { SMOOTH_NONE, SMOOTH_TILED, SMOOTH_NAIVE };
enum { SMOOTH_RMAX = 32 };      /* bench_point_cloud.slang's */

static md_gpu_addr_t record(gpu_t* g, const cloud_t* c, run_t* r, int smooth) {
    const uint64_t nvox = (uint64_t)r->dims[0] * r->dims[1] * r->dims[2];
    const uint64_t npts = r->end - r->beg;
    pc_args_t a = base_args(c, r);

    md_gpu_memset(g->s, r->sum, 0, nvox * 4);
    md_gpu_memset(g->s, r->meta, 0, 16);
    md_gpu_grid_t grid = rows_for(g->k_count, npts, &a.width, &a.rows);
    md_gpu_launch(g->s, g->k_count, grid, &a, sizeof(a));
    {
        /* As many threads as fill the GPU a few times over, each striding over the voxels */
        pc_args_t m = a;
        const uint64_t threads = MD_MIN(nvox, (uint64_t)1 << 20);
        md_gpu_grid_t gm = rows_for(g->k_max, threads, &m.width, &m.rows);
        md_gpu_launch(g->s, g->k_max, gm, &m, sizeof(m));
    }
    md_gpu_launch(g->s, g->k_scale, md_gpu_grid(1, 1, 1), &a, sizeof(a));
    md_gpu_memset(g->s, r->sum, 0, nvox * 4);
    md_gpu_launch(g->s, g->k_deposit, grid, &a, sizeof(a));
    {
        pc_args_t v = a;
        md_gpu_grid_t gv = rows_for(g->k_convert, nvox, &v.width, &v.rows);
        md_gpu_launch(g->s, g->k_convert, gv, &v, sizeof(v));
    }
    md_gpu_addr_t cur = r->sum, other = r->tmp;
    if (smooth != SMOOTH_NONE) {
        for (uint32_t ax = 0; ax < 3; ++ax) {
            if (r->radius[ax] < 1) continue;
            pc_args_t sm = a;
            sm.axis = ax;
            sm.radius = r->radius[ax];
            sm.kern = r->kern + (md_gpu_addr_t)ax * 1024 * sizeof(float);
            sm.src = cur;
            sm.dst = other;
            if (smooth == SMOOTH_TILED && r->radius[ax] <= SMOOTH_RMAX) {
                if (ax == 2) {
                    md_gpu_launch(g->s, g->k_smooth_z, md_gpu_grid_for(g->k_smooth_z, r->dims[2], r->dims[1], r->dims[0]), &sm, sizeof(sm));
                } else {
                    /* Groups of 32 z lines x 64 outputs along the axis, 8 rows of threads; one group per line of the other axis */
                    const uint32_t n = r->dims[ax], other = ax == 0 ? r->dims[1] : r->dims[0];
                    const uint32_t gz = (r->dims[2] + 31) / 32, gs = (n + 63) / 64;
                    md_gpu_launch(g->s, g->k_smooth_xy, md_gpu_grid_for(g->k_smooth_xy, gz * 32, gs * 8, other), &sm, sizeof(sm));
                }
            } else {
                md_gpu_launch(g->s, g->k_smooth, md_gpu_grid_for(g->k_smooth, r->dims[2], r->dims[1], r->dims[0]), &sm, sizeof(sm));
            }
            md_gpu_addr_t t = cur; cur = other; other = t;
        }
    }
    return cur;
}

/* The codes of an order that is NULL are not uploaded: it is not to be deposited */
static bool run_setup(bench_t* b, gpu_t* g, const cloud_t* c, uint32_t* const order_codes[NUM_ORDERS], run_t* r, uint64_t beg, uint64_t end,
                      const uint32_t dims[3], double sigma) {
    memset(r, 0, sizeof(*r));
    r->beg = beg;
    r->end = end;
    memcpy(r->dims, dims, sizeof(r->dims));
    const uint64_t nvox = (uint64_t)dims[0] * dims[1] * dims[2];
    bool codes_ok = true;
    for (int o = 0; o < NUM_ORDERS; ++o) {
        if (!order_codes[o]) continue;
        r->by_order[o] = md_gpu_malloc(g->s, MD_GPU_MEM_DEVICE, MD_MAX(end, 1) * sizeof(uint32_t)).gpu;
        codes_ok &= r->by_order[o] != 0;
    }
    r->codes = r->by_order[ORDER_AS_IS];
    r->group_weights = md_gpu_malloc(g->s, MD_GPU_MEM_DEVICE, MD_MAX(c->pc.num_groups, 1u) * sizeof(float)).gpu;
    r->sum = md_gpu_malloc(g->s, MD_GPU_MEM_DEVICE, nvox * 4).gpu;
    r->tmp = md_gpu_malloc(g->s, MD_GPU_MEM_DEVICE, nvox * 4).gpu;
    r->kern = md_gpu_malloc(g->s, MD_GPU_MEM_DEVICE, 3 * 1024 * sizeof(float)).gpu;
    r->meta = md_gpu_malloc(g->s, MD_GPU_MEM_DEVICE, 256).gpu;
    if (!codes_ok || !r->group_weights || !r->sum || !r->tmp || !r->kern || !r->meta) {
        bench_error(b, "GPU memory: %s", md_gpu_last_error());
        return false;
    }
    /* The codes up to end (the indices are absolute) */
    for (int o = 0; o < NUM_ORDERS; ++o) {
        if (order_codes[o]) md_gpu_upload(g->s, r->by_order[o], order_codes[o], end * sizeof(uint32_t));
    }
    float gw[MD_POINT_CLOUD_MAX_GROUPS];
    for (uint32_t i = 0; i < MD_MAX(c->pc.num_groups, 1u); ++i) gw[i] = c->pc.group_weights ? (float)c->pc.group_weights[i] : 1.0f;
    md_gpu_upload(g->s, r->group_weights, gw, MD_MAX(c->pc.num_groups, 1u) * sizeof(float));
    float kern[3][1024];
    memset(kern, 0, sizeof(kern));
    for (int a = 0; a < 3; ++a) {
        double len = 0.0;
        for (int k = 0; k < 3; ++k) len += c->pc.box.axes[a][k] * c->pc.box.axes[a][k];
        const double voxel = sqrt(len) / dims[a];
        r->voxel[a] = (float)voxel;
        /* The deposit spreads a point over a voxel (cloud in cell: a variance of h^2 / 6): so much less to smooth */
        const double s2 = sigma * sigma - voxel * voxel / 6.0;
        const double s = (voxel > 0.0 && s2 > 0.0) ? sqrt(s2) / voxel : 0.0;
        r->sigma_vox[a] = (float)s;
        const int rad = (int)ceil(3.0 * s);
        r->radius[a] = (s > 0.0 && rad >= 1) ? MD_MIN(rad, 511) : 0;
        if (r->radius[a]) kernel_weights(kern[a], r->radius[a], s);
    }
    md_gpu_upload(g->s, r->kern, kern, sizeof(kern));
    md_gpu_stream_sync(g->s);
    return true;
}

static void run_free(gpu_t* g, run_t* r) {
    for (int o = 0; o < NUM_ORDERS; ++o) md_gpu_free(g->s, r->by_order[o]);
    md_gpu_free(g->s, r->group_weights);
    md_gpu_free(g->s, r->sum);
    md_gpu_free(g->s, r->tmp);
    md_gpu_free(g->s, r->kern);
    md_gpu_free(g->s, r->meta);
}

static bool download(gpu_t* g, void* dst, md_gpu_addr_t src, size_t size) {
    md_gpu_mem_t m = md_gpu_malloc(g->s, MD_GPU_MEM_HOST_READ, size);
    if (!m.gpu) return false;
    md_gpu_copy(g->s, m.gpu, src, size);
    md_gpu_stream_sync(g->s);
    memcpy(dst, m.cpu, size);
    md_gpu_free(g->s, m.gpu);
    return true;
}

static void read_meta(gpu_t* g, run_t* r) {
    uint32_t meta[4];
    download(g, meta, r->meta, sizeof(meta));
    r->max_cell = meta[0];
    float s;
    memcpy(&s, &meta[1], sizeof(s));
    r->scale = s;
}

/* ------------------------------------------------------------------------------------------------------------------
   The check against the CPU */

static void check(bench_t* b, gpu_t* g, const cloud_t* c, uint32_t* const order_codes[NUM_ORDERS], const uint32_t grid[3], double sigma) {
    const md_point_cloud_t* pc = &c->pc;
    /* The first frames, up to 2 M points */
    int64_t f1 = 0;
    while (f1 < pc->num_frames && pc->offsets[f1 + 1] <= 2000000) ++f1;
    if (f1 == 0) f1 = 1;
    const uint64_t end = pc->offsets[f1];
    uint32_t dims[3];
    for (int a = 0; a < 3; ++a) dims[a] = MD_MIN(grid[a], 128u);
    const uint64_t nvox = (uint64_t)dims[0] * dims[1] * dims[2];
    printf("check: %lld frames, %llu points, %u x %u x %u voxels, sigma %.2f A\n", (long long)f1, (unsigned long long)end, dims[0], dims[1], dims[2], sigma);

    run_t r;
    if (!run_setup(b, g, c, order_codes, &r, 0, end, dims, sigma)) return;
    /* The sums of every order, bit for bit: integers, whatever order they are added in */
    uint32_t* sums[NUM_ORDERS];
    bool same = true;
    for (int o = 0; o < NUM_ORDERS; ++o) {
        r.codes = r.by_order[o];
        record(g, c, &r, SMOOTH_NONE);
        sums[o] = (uint32_t*)malloc(nvox * sizeof(uint32_t));
        download(g, sums[o], r.sum, nvox * 4);
        if (o > 0) same &= memcmp(sums[o], sums[0], nvox * 4) == 0;
    }
    for (int o = 0; o < NUM_ORDERS; ++o) free(sums[o]);
    r.codes = r.by_order[ORDER_AS_IS];
    printf("  the deposit in each order (as they come, by code, Morton): %s\n", same ? "bit for bit the same" : "DIFFERENT");
    float* gpu_dep = (float*)malloc(nvox * sizeof(float));
    float* gpu_smo = (float*)malloc(nvox * sizeof(float));
    record(g, c, &r, SMOOTH_NONE);
    download(g, gpu_dep, r.sum, nvox * 4);
    const md_gpu_addr_t res = record(g, c, &r, SMOOTH_TILED);
    download(g, gpu_smo, res, nvox * 4);
    float* gpu_naive = (float*)malloc(nvox * sizeof(float));
    const md_gpu_addr_t res_n = record(g, c, &r, SMOOTH_NAIVE);
    download(g, gpu_naive, res_n, nvox * 4);
    read_meta(g, &r);
    run_free(g, &r);

    int64_t* sum = (int64_t*)calloc(nvox, sizeof(int64_t));
    md_point_cloud_deposit(sum, dims, &pc->box, pc->codes, NULL, end, pc->group_weights, NULL, 1.0);
    float* cpu = (float*)malloc(nvox * sizeof(float));
    for (uint64_t i = 0; i < nvox; ++i) cpu[i] = (float)((double)sum[i] / MD_POINT_CLOUD_ONE);

    double emax = 0.0, vmax = 0.0, tg = 0.0, tc = 0.0;
    for (uint64_t i = 0; i < nvox; ++i) {
        emax = MD_MAX(emax, fabs((double)gpu_dep[i] - cpu[i]));
        vmax = MD_MAX(vmax, fabs((double)cpu[i]));
        tg += gpu_dep[i];
        tc += cpu[i];
    }
    const double dep_rel = vmax > 0.0 ? emax / vmax : 0.0;
    printf("  deposit: scale %.0f (the most points of a cell %u), max |gpu - cpu| %.3g of a max of %.6g (%.2g relative), sums %.6f and %.6f\n",
           r.scale, r.max_cell, emax, vmax, dep_rel, tg, tc);

    const double sv[3] = {r.sigma_vox[0], r.sigma_vox[1], r.sigma_vox[2]};
    md_volume_smooth(cpu, dims, sv, pc->box.periodic);
    emax = 0.0; vmax = 0.0;
    for (uint64_t i = 0; i < nvox; ++i) {
        emax = MD_MAX(emax, fabs((double)gpu_smo[i] - cpu[i]));
        vmax = MD_MAX(vmax, fabs((double)cpu[i]));
    }
    const double smo_rel = vmax > 0.0 ? emax / vmax : 0.0;
    printf("  smoothed, tiled: max |gpu - cpu| %.3g of a max of %.6g (%.2g relative; sigma %.2f voxels, radius %d)\n", emax, vmax, smo_rel,
           r.sigma_vox[0], r.radius[0]);
    double nmax = 0.0;
    for (uint64_t i = 0; i < nvox; ++i) nmax = MD_MAX(nmax, fabs((double)gpu_naive[i] - cpu[i]));
    const double naive_rel = vmax > 0.0 ? nmax / vmax : 0.0;
    printf("  smoothed, untiled: max |gpu - cpu| %.3g (%.2g relative)\n", nmax, naive_rel);
    free(sum); free(cpu); free(gpu_dep); free(gpu_smo); free(gpu_naive);
    if (same && dep_rel < 1e-3 && smo_rel < 1e-3 && naive_rel < 1e-3) printf("  PASS\n");
    else bench_error(b, "--check: the GPU's deposit or smoothing is not the CPU's");
}

static const char* pass_names[] = {"pc_count", "pc_max", "pc_scale", "pc_deposit", "pc_convert", "pc_smooth_xy", "pc_smooth_z", "pc_smooth"};
enum { NUM_PASSES = 8, NUM_DEPOSIT_PASSES = 5 };

/* The GPU's time of each pass the stream has recorded since, added to ms */
static void take_passes(double ms[NUM_PASSES], md_gpu_stream_t s) {
    static md_gpu_timing_t t[4096];
    size_t m;
    while ((m = md_gpu_stream_profile_take(s, t, MD_COUNTOF(t))) > 0) {
        for (size_t k = 0; k < m; ++k) {
            if (t[k].seconds < 0.0) continue;
            /* The first name it holds: the longer before the shorter they begin */
            for (int p = 0; p < NUM_PASSES; ++p) {
                if (!strstr(t[k].name, pass_names[p])) continue;
                ms[p] += t[k].seconds * 1e3;
                break;
            }
        }
    }
}

/* The deposit in each order that has codes, then the smoothing (the same whatever the order) */
static void run_passes(bench_t* b, gpu_t* g, const cloud_t* c, run_t* r, uint64_t num_points) {
    static bench_times_t passes[NUM_ORDERS][NUM_PASSES], wall[NUM_ORDERS];
    md_gpu_stream_profile(g->s, true);
    for (int o = 0; o < NUM_ORDERS; ++o) {
        if (!r->by_order[o]) continue;
        r->codes = r->by_order[o];
        for (int i = -1; i < b->reps; ++i) {    /* the first untimed */
            double ms[NUM_PASSES] = {0};
            const md_tick_t t0 = md_tick_now();
            record(g, c, r, SMOOTH_TILED);
            md_gpu_stream_sync(g->s);
            const double total = bench_ms_since(t0);
            take_passes(ms, g->s);
            if (i < 0) continue;
            bench_add(b, &wall[o], total);
            for (int p = 0; p < NUM_PASSES; ++p) bench_add(b, &passes[o][p], ms[p]);
        }
    }
    md_gpu_stream_profile(g->s, false);
    read_meta(g, r);
    printf("the most points of a cell %u, scale %.0f (a point's weight in %.0f parts)\n", r->max_cell, r->scale, r->scale);
    printf("GPU ms per pass, median (best) of %d, each frame's points:\n", b->reps);
    printf("  %-13s", "");
    for (int o = 0; o < NUM_ORDERS; ++o) if (r->by_order[o]) printf("  %20s", order_names[o]);
    printf("\n");
    double deposit[NUM_ORDERS] = {0}, smoothing = 0.0;
    for (int p = 0; p < NUM_PASSES; ++p) {
        double first = -1.0;    /* the smoothing is the same whatever the order: the first one's */
        printf("  %-13s", pass_names[p]);
        for (int o = 0; o < NUM_ORDERS; ++o) {
            if (!r->by_order[o]) continue;
            const double med = bench_median(&passes[o][p]);
            printf("  %9.3f (%8.3f)", med, bench_best(&passes[o][p]));
            if (p < NUM_DEPOSIT_PASSES) deposit[o] += med;
            if (first < 0.0) first = med;
        }
        if (p >= NUM_DEPOSIT_PASSES) smoothing += first;
        printf("%s\n", p == 5 ? "  x and y" : p == 6 ? "  z" : p == 7 ? "  axes too wide to tile" : "");
    }
    printf("  %-13s", "deposit");
    for (int o = 0; o < NUM_ORDERS; ++o) if (r->by_order[o]) printf("  %9.3f %10s", deposit[o], "");
    printf("  count to convert\n  %-13s", "M points/ms");
    for (int o = 0; o < NUM_ORDERS; ++o) if (r->by_order[o]) printf("  %9.2f %10s", deposit[o] > 0.0 ? (double)num_points / deposit[o] / 1e6 : 0.0, "");
    const double bytes = 3.0 * 2.0 * (double)r->dims[0] * r->dims[1] * r->dims[2] * 4.0;
    printf("\n  smoothing %.3f (%.0f GB/s of a read and a write a pass)\n", smoothing, smoothing > 0.0 ? bytes / (smoothing * 1e-3) / 1e9 : 0.0);
    printf("wall ms per repetition, memsets and submission included, median (best):");
    for (int o = 0; o < NUM_ORDERS; ++o) if (r->by_order[o]) printf("  %s %.3f (%.3f)", order_names[o], bench_median(&wall[o]), bench_best(&wall[o]));
    printf("\n");
}

void bench_point_cloud(bench_t* b) {
    double synthetic[2] = {93500000, 2345}, frames[2] = {0, -1};
    const int num_synthetic = bench_opt_list(b, "--synthetic", synthetic, 2, 2, "points and frames made up, clustered as an sdf's");
    const int  groups   = bench_opt_int (b, "--groups",   1,     "of --synthetic's points, of differing weights");
    const bool periodic = bench_opt_flag(b, "--periodic",        "--synthetic's box is a periodic cell");
    const char* top     = bench_opt_str (b, "--top",      NULL,  "in place of made up points: a structure, and");
    const char* traj    = bench_opt_str (b, "--traj",     NULL,  "its trajectory, for the points of --script");
    const char* script  = bench_opt_str (b, "--script",   DEFAULT_SCRIPT, "VIAL: an sdf() or density() named s");
    const int  threads  = bench_opt_int (b, "--threads",  b->num_cores,   "of the script's evaluation");
    const char* points  = bench_opt_str (b, "--points",   NULL,  "in place of made up points: those of a --save file");
    const char* save    = bench_opt_str (b, "--save",     NULL,  "write the points to this file");
    const int  dims_opt = bench_opt_int (b, "--dims",     0,     "the grid, n^3; 0: the cloud's, 400 of made up points");
    const double voxel_opt   = bench_opt_f64(b, "--voxel",       0.0, "the grid's voxels in A, in place of --dims");
    const double voxel_sigma = bench_opt_f64(b, "--voxel-sigma", 0.0, "the same, in sigmas");
    const double sigma_opt   = bench_opt_f64(b, "--sigma",      -1.0, "the smoothing in A; -1: the cloud's");
    const int num_frames = bench_opt_list(b, "--frames", frames, 2, 2, "[a,b) deposited; b -1: to the last");
    const bool do_check  = bench_opt_flag(b, "--check",          "compare the GPU's with the CPU's");
    if (num_synthetic != 2 || synthetic[0] < 1.0 || synthetic[1] < 1.0) bench_error(b, "--synthetic: a number of points and one of frames");
    if (num_frames != 2) bench_error(b, "--frames: the first, and the one after the last");
    if (!top != !traj) bench_error(b, "--top and --traj: one needs the other");
    if (traj && points) bench_error(b, "--traj and --points: one of them");
    bench_opt_gpu(b);
    if (!bench_begin(b)) return;
    if (!b->gpu) {
        bench_error(b, "no GPU: %s", md_gpu_last_error() ? md_gpu_last_error() : "no adapter");
        return;
    }

    cloud_t c = {0};
    bool ok = false;
    if (traj) {
        printf("source: %s with %s, script: %s\n", top, traj, script);
        ok = cloud_vial(b, &c, top, traj, script, threads);
    } else if (points) {
        printf("source: %s\n", points);
        ok = cloud_load(&c, points);
    } else {
        printf("source: synthetic, %.0f points over %.0f frames, %d group%s%s\n", synthetic[0], synthetic[1], MD_MAX(groups, 1), groups > 1 ? "s" : "", periodic ? ", periodic" : "");
        ok = cloud_synthetic(&c, (uint64_t)synthetic[0], (uint32_t)synthetic[1], dims_opt > 0 ? (uint32_t)dims_opt : 400, (uint32_t)MD_MAX(groups, 1), periodic);
    }
    if (!ok) {
        bench_error(b, "no points");
        cloud_free(&c);
        return;
    }
    if (save) {
        if (cloud_save(&c, save)) printf("saved to %s\n", save);
        else bench_error(b, "--save: could not write %s", save);
    }

    const md_point_cloud_t* pc = &c.pc;
    const uint64_t total = pc->offsets[pc->num_frames];
    uint32_t* order_codes[NUM_ORDERS] = {0};    /* of --check every one, else those asked for */
    for (int o = 0; o < NUM_ORDERS; ++o) {
        if (!bench_want(b, order_names[o]) && !do_check) continue;
        const md_tick_t t0 = md_tick_now();
        order_codes[o] = o == ORDER_AS_IS ? c.codes : sorted_codes(pc, o);
        if (o != ORDER_AS_IS) printf("sorted within each frame, %s, on the CPU in %.0f ms\n", order_names[o], bench_ms_since(t0));
    }
    const int64_t fb = frames[1] < 0.0 ? pc->num_frames : MD_MIN((int64_t)frames[1], pc->num_frames);
    const int64_t fa = MD_CLAMP((int64_t)frames[0], 0, fb);
    const uint64_t beg = pc->offsets[fa], end = pc->offsets[fb];
    /* The cloud's, or of groups each of their own the narrowest (one field here: the API deposits each sigma apart) */
    double sigma = pc->sigma > 0.0 ? pc->sigma : 0.0;
    if (isnan(pc->sigma) && pc->group_sigmas) {
        for (uint32_t k = 0; k < pc->num_groups; ++k) {
            if (pc->group_sigmas[k] > 0.0 && (sigma == 0.0 || pc->group_sigmas[k] < sigma)) sigma = pc->group_sigmas[k];
        }
    }
    if (sigma_opt >= 0.0) sigma = sigma_opt;
    else if (!(sigma > 0.0)) sigma = 1.0;
    uint32_t dims[3];
    const double voxel = voxel_opt > 0.0 ? voxel_opt : voxel_sigma * sigma;
    for (int a = 0; a < 3; ++a) {
        double len = 0.0;
        for (int k = 0; k < 3; ++k) len += pc->box.axes[a][k] * pc->box.axes[a][k];
        dims[a] = voxel > 0.0 ? (uint32_t)MD_MAX(ceil(sqrt(len) / voxel), 1.0) : dims_opt > 0 ? (uint32_t)dims_opt : pc->dims[a];
    }
    printf("cloud: %llu points over %lld frames, layout %u:%u:%u:%u, its grid %u x %u x %u, sigma %.2f A%s\n",
           (unsigned long long)total, (long long)pc->num_frames, pc->box.bits[0], pc->box.bits[1], pc->box.bits[2], pc->box.bits[3],
           pc->dims[0], pc->dims[1], pc->dims[2], pc->sigma, pc->box.periodic ? ", periodic" : "");
    if (isnan(pc->sigma) && pc->group_sigmas) {
        printf("its groups' own sigmas, A:");
        for (uint32_t k = 0; k < pc->num_groups; ++k) printf(" %.3f", pc->group_sigmas[k]);
        printf("\n");
    }

    gpu_t g = {.s = b->gpu};
    md_gpu_device_t dev = md_gpu_stream_device(b->gpu);
    const struct { md_gpu_kernel_t* kernel; md_gpu_kernel_desc_t desc; } kernels[] = {
        { &g.k_count,     md_shader_bench_point_cloud_pc_count_kernel() },
        { &g.k_max,       md_shader_bench_point_cloud_pc_max_kernel() },
        { &g.k_scale,     md_shader_bench_point_cloud_pc_scale_kernel() },
        { &g.k_deposit,   md_shader_bench_point_cloud_pc_deposit_kernel() },
        { &g.k_convert,   md_shader_bench_point_cloud_pc_convert_kernel() },
        { &g.k_smooth,    md_shader_bench_point_cloud_pc_smooth_kernel() },
        { &g.k_smooth_z,  md_shader_bench_point_cloud_pc_smooth_z_kernel() },
        { &g.k_smooth_xy, md_shader_bench_point_cloud_pc_smooth_xy_kernel() },
    };
    ok = true;
    for (size_t i = 0; i < MD_COUNTOF(kernels); ++i) {
        *kernels[i].kernel = md_gpu_kernel_create(dev, &kernels[i].desc);
        ok &= *kernels[i].kernel != NULL;
    }
    if (!ok) bench_error(b, "kernels: %s", md_gpu_last_error());

    if (ok && do_check) check(b, &g, &c, order_codes, dims, sigma);

    /* What --check alone needed is not timed */
    for (int o = 0; o < NUM_ORDERS; ++o) {
        if (bench_want(b, order_names[o]) || !order_codes[o]) continue;
        if (o != ORDER_AS_IS) free(order_codes[o]);
        order_codes[o] = NULL;
    }
    run_t r = {0};
    if (ok && run_setup(b, &g, &c, order_codes, &r, beg, end, dims, sigma)) {
        printf("deposit: frames [%lld, %lld), %llu points, onto %u x %u x %u voxels of %.3f A (%.0f MiB a buffer)\n",
               (long long)fa, (long long)fb, (unsigned long long)(end - beg), dims[0], dims[1], dims[2], r.voxel[0], (double)dims[0] * dims[1] * dims[2] * 4 / (1 << 20));
        printf("smoothing: sigma %.2f A, %.2f voxels after the deposit's own blur (radius %d)%s\n", sigma, r.sigma_vox[0], r.radius[0],
               r.radius[0] > SMOOTH_RMAX ? ": too wide for the tiled kernels, the untiled one used" : "");
        run_passes(b, &g, &c, &r, end - beg);
    }
    run_free(&g, &r);
    md_gpu_stream_sync(b->gpu);
    for (size_t i = 0; i < MD_COUNTOF(kernels); ++i) if (*kernels[i].kernel) md_gpu_kernel_destroy(*kernels[i].kernel);
    for (int o = 1; o < NUM_ORDERS; ++o) free(order_codes[o]);
    cloud_free(&c);
}

#endif
