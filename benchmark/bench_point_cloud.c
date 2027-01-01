// md_benchmark point_cloud: what a point cloud (md_point_cloud.h) costs to deposit into a field on the GPU, with the
// library's md_point_cloud_field_deposit (md_point_cloud_gpu.h): what the density window does for a dataset when it is
// placed elsewhere, its frames change, or its smoothing does.
//
//   md_benchmark point_cloud [source] [--dims n | --voxel A | --voxel-sigma f] [--sigma A] [--frames a,b] [--half] [--check]
//                            [--only "as they come",code,morton]
//
//   the source of the points, one of:
//     --synthetic N,F        N points over F frames, clustered as an sdf's are, in a box of 50 A (default 93500000 over
//                            2345: the amyloid benchmark's count). --groups G spreads them over G groups of differing
//                            weights, the last 0, each smoothed by a sigma of its own, one of five as atoms' radii are
//     --top file --traj file those of an sdf() or density() evaluated over a trajectory (centered.gro and
//                            amyloid-pftaa.xtc), by the script of --script (default: the amyloid benchmark's)
//     --points file          points saved before with --save file, so that an evaluation is made once
//   --dims n                 voxels along the longest side of the points' box (default: as many as the cloud was made
//                            for, 400 for --synthetic)
//   --voxel A                the field's voxels instead
//   --voxel-sigma f          the same, f x the narrowest sigma: a third, 0.33, is plenty for a Gaussian
//   --sigma A                one smoothing for every group, in place of the cloud's
//   --frames a,b             the frames deposited, [a, b)
//   --half                   the field's texture RGBA16F, not RGBA32F
//   --check                  the field against the volume the CPU makes (md_point_cloud_volume), on the first frames (up to
//                            2 M points) and at most 128 voxels a side; and the orders' fields against each other
//
// The times are the GPU's, of each operation a deposit records, summed by name (md_gpu_stream_profile): the library's
// kernels, whichever they are, and its clears and uploads. Wall is from the call to the stream's completion. The deposit is
// timed with each frame's points as they come, sorted by their codes, and sorted in Morton order: only the order of the
// frames matters, so VIAL could publish them sorted within each, which makes the atomics hit memory more coherently.

#include "bench.h"

#if MD_ENABLE_GPU
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_os.h>
#include <core/md_sort.h>
#include <md_attributes.h>
#include <md_infer.h>
#include <md_io.h>
#include <md_point_cloud.h>
#include <md_point_cloud_gpu.h>
#include <md_system.h>
#include <md_vial.h>

#include <math.h>
#include <stdio.h>
#include <string.h>

#define DEFAULT_SCRIPT "s = sdf(polymer(), particle(resname='PFT'), 25.0, samples=8)"

// ---------------------------------------------------------------------------
// The points: a cloud whose arrays are all in one arena
// ---------------------------------------------------------------------------

static uint64_t num_points(const md_point_cloud_t* pc) {
    return pc->offsets[pc->num_frames];
}

static uint64_t rng_state = 0x9E3779B97F4A7C15ull;
static uint64_t rng_u64(void) {
    uint64_t x = rng_state;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    rng_state = x;
    return x * 0x2545F4914F6CDD1Dull;
}
static double rng_unit(void) { return (double)(rng_u64() >> 11) * (1.0 / 9007199254740992.0); }
static double rng_normal(void) {
    const double u = rng_unit() + 1e-300, v = rng_unit();
    return sqrt(-2.0 * log(u)) * cos(MD_TWO_PI * v);
}

// N points over F frames in a box of 50 A about 0: as an sdf's, mostly about a few hundred sites of differing width and
// weight, a fifth about five tight ones (where the atomics contend most), a tenth anywhere
static void cloud_synthetic(md_point_cloud_t* pc, uint64_t n, uint32_t num_frames, uint32_t dims, uint32_t num_groups, md_allocator_i* arena) {
    md_memset(pc, 0, sizeof(*pc));
    const double len[3] = {50.0, 50.0, 50.0};
    for (int a = 0; a < 3; ++a) {
        pc->box.origin[a] = -0.5 * len[a];
        pc->box.axes[a][a] = len[a];
        pc->box.pad[a] = 0.5 / dims;
        pc->dims[a] = dims;
    }
    md_point_cloud_layout(pc->box.bits, num_groups, len);

    enum { SITES = 300, HOT = 5 };
    double site[SITES][3], width[SITES], cum[SITES];
    double tot = 0.0;
    for (int s = 0; s < SITES; ++s) {
        for (int a = 0; a < 3; ++a) site[s][a] = (rng_unit() - 0.5) * 35.0;
        width[s] = 0.3 + 1.7 * rng_unit();
        tot += pow(rng_unit() + 1e-3, -1.5);    // a few sites far heavier than the rest
        cum[s] = tot;
    }
    uint32_t* codes   = md_alloc(arena, n * sizeof(uint32_t));
    uint64_t* offsets = md_alloc(arena, ((size_t)num_frames + 1) * sizeof(uint64_t));
    uint32_t* added   = md_alloc(arena, num_frames * sizeof(uint32_t));
    double*   bulk    = md_alloc(arena, num_frames * sizeof(double));
    double*   weights = md_alloc(arena, num_groups * sizeof(double));
    double*   sigmas  = md_alloc(arena, num_groups * sizeof(double));
    for (uint32_t f = 0; f <= num_frames; ++f) offsets[f] = n * f / num_frames;
    for (uint32_t f = 0; f < num_frames; ++f) { added[f] = 1; bulk[f] = NAN; }
    for (uint64_t i = 0; i < n; ++i) {
        const double r = rng_unit();
        double p[3];
        if (r < 0.1) {
            for (int a = 0; a < 3; ++a) p[a] = (rng_unit() - 0.5) * len[a];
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
        codes[i] = md_point_cloud_encode(&pc->box, u, (uint32_t)(rng_u64() % num_groups));
    }
    static const double radii[] = {1.20, 1.70, 1.55, 1.52, 1.80};
    for (uint32_t g = 0; g < num_groups; ++g) {
        weights[g] = num_groups == 1 ? 1.0 : g + 1 == num_groups ? 0.0 : 0.5 + 1.5 * rng_unit();
        sigmas[g]  = radii[g % MD_COUNTOF(radii)];
    }
    pc->sigma = num_groups == 1 ? 1.0 : NAN;
    pc->num_frames = num_frames;
    pc->offsets = offsets;
    pc->codes = codes;
    pc->added = added;
    pc->bulk = bulk;
    pc->num_groups = num_groups;
    pc->group_weights = weights;
    pc->group_sigmas = sigmas;
}

static const void* copy(const void* src, size_t size, md_allocator_i* arena) {
    return src ? md_memcpy(md_alloc(arena, size), src, size) : NULL;
}

// The cloud s of the script's evaluation over a trajectory, copied out, so that nothing of the evaluation is kept
static bool cloud_vial(bench_t* b, md_point_cloud_t* pc, const char* top, const char* traj, const char* script, int threads, md_allocator_i* arena) {
    const md_executor_t* ex = bench_executor(b, threads);
    const md_str_t traj_path = md_str_from_cstr(traj), run = MD_STR_LIT("run/md");
    const md_io_format_info_t* format = md_io_format_info(md_io_format_from_file(traj_path));
    md_allocator_i* temp = md_vm_arena_create(MD_GIGABYTES(64));
    md_system_t sys = {.alloc = temp};
    md_system_state_t st = {.alloc = temp};
    md_vial_program_t* prog = NULL;
    md_vial_eval_t* eval = NULL;
    bool ok = false;
    md_tick_t t0 = md_tick_now();
    if (!bench_load_system(&sys, &st, md_str_from_cstr(top), NULL) || !md_system_infer(&sys, &st, ex) ||
        !format->publish_run || !format->publish_run(&sys, traj_path, run, NULL)) {
        bench_error(b, "%s with %s: could not be loaded", top, traj);
    } else {
        const double load_s = bench_ms_since(t0) * 1e-3;
        t0 = md_tick_now();
        prog = md_vial_compile(md_str_from_cstr(script), &(md_vial_compile_desc_t){.sys = &sys, .run = run}, md_get_heap_allocator());
        const md_vial_diagnostic_t* diag = NULL;
        const size_t num_diag = prog ? md_vial_diagnostics(prog, &diag) : 0;
        for (size_t i = 0; i < num_diag; ++i) fprintf(stderr, "%s: " MD_STR_FMT "\n", diag[i].code, MD_STR_ARG(diag[i].message));
        eval = prog ? md_vial_eval_create(prog, &(md_vial_eval_desc_t){.sys = &sys, .run = run, .executor = ex}, md_get_heap_allocator()) : NULL;
        ok = eval && md_vial_eval_run(eval) && md_point_cloud_from_attributes(pc, md_vial_eval_attributes(eval), "script/s");
        if (ok) {
            printf("loaded in %.1f s, evaluated in %.1f s on %u threads\n", load_s, bench_ms_since(t0) * 1e-3, md_executor_num_threads(ex));
            const size_t n = num_points(pc), nf = (size_t)pc->num_frames, ng = pc->num_groups;
            pc->codes         = copy(pc->codes,         n * sizeof(uint32_t), arena);
            pc->weights       = copy(pc->weights,       n * sizeof(float), arena);
            pc->offsets       = copy(pc->offsets,       (nf + 1) * sizeof(uint64_t), arena);
            pc->added         = copy(pc->added,         nf * sizeof(uint32_t), arena);
            pc->bulk          = copy(pc->bulk,          nf * sizeof(double), arena);
            pc->cells         = copy(pc->cells,         nf * 9 * sizeof(double), arena);
            pc->group_weights = copy(pc->group_weights, ng * sizeof(double), arena);
            pc->group_sigmas  = copy(pc->group_sigmas,  ng * sizeof(double), arena);
        } else {
            bench_error(b, "the script gave no point cloud named s (its output must be a sdf() or density(), named s)");
        }
    }
    if (eval) md_vial_eval_free(eval);
    if (prog) md_vial_program_free(prog);
    md_vm_arena_destroy(temp);
    return ok;
}

// --save and --points: this, then the arrays, those the cloud has: the groups' weights and sigmas, the offsets, the codes,
// what the frames added and the points' weights
typedef struct file_header_t {
    char     magic[8];          // "MDPCLD3"; "MDPCLD1" and "MDPCLD2" ended before has
    double   origin[3], axes[3][3], pad[3], sigma;
    uint32_t bits[4], dims[3], periodic, num_groups;
    uint64_t num_frames;
    uint64_t has;               // HAS_*
} file_header_t;

enum { HAS_SIGMAS = 1, HAS_ADDED = 2, HAS_WEIGHTS = 4 };

static bool cloud_save(const md_point_cloud_t* pc, const char* path) {
    FILE* f = fopen(path, "wb");
    if (!f) return false;
    file_header_t h = {
        .magic = "MDPCLD3", .sigma = pc->sigma, .periodic = pc->box.periodic, .num_groups = pc->num_groups, .num_frames = (uint64_t)pc->num_frames,
        .has = (pc->group_sigmas ? HAS_SIGMAS : 0) | (pc->added ? HAS_ADDED : 0) | (pc->weights ? HAS_WEIGHTS : 0),
    };
    md_memcpy(h.origin, pc->box.origin, sizeof(h.origin));
    md_memcpy(h.axes, pc->box.axes, sizeof(h.axes));
    md_memcpy(h.pad, pc->box.pad, sizeof(h.pad));
    md_memcpy(h.bits, pc->box.bits, sizeof(h.bits));
    md_memcpy(h.dims, pc->dims, sizeof(h.dims));
    const size_t n = num_points(pc), nf = (size_t)pc->num_frames, ng = pc->num_groups;
    const bool ok = fwrite(&h, sizeof(h), 1, f) == 1 &&
                    fwrite(pc->group_weights, sizeof(double), ng, f) == ng &&
                    (!pc->group_sigmas || fwrite(pc->group_sigmas, sizeof(double), ng, f) == ng) &&
                    fwrite(pc->offsets, sizeof(uint64_t), nf + 1, f) == nf + 1 &&
                    fwrite(pc->codes, sizeof(uint32_t), n, f) == n &&
                    (!pc->added || fwrite(pc->added, sizeof(uint32_t), nf, f) == nf) &&
                    (!pc->weights || fwrite(pc->weights, sizeof(float), n, f) == n);
    return fclose(f) == 0 && ok;
}

// count values of size from f, in arena; NULL when it has not as many
static void* read_array(FILE* f, size_t size, size_t count, md_allocator_i* arena) {
    void* p = md_alloc(arena, MD_MAX(size * count, 1));
    return fread(p, size, count, f) == count ? p : NULL;
}

static bool cloud_load(md_point_cloud_t* pc, const char* path, md_allocator_i* arena) {
    md_memset(pc, 0, sizeof(*pc));
    FILE* f = fopen(path, "rb");
    if (!f) return false;
    file_header_t h = {0};
    bool ok = fread(&h, offsetof(file_header_t, has), 1, f) == 1 && !memcmp(h.magic, "MDPCLD", 6) && h.magic[6] >= '1' && h.magic[6] <= '3';
    if (ok && h.magic[6] == '2') h.has = HAS_SIGMAS;
    if (ok && h.magic[6] == '3') ok = fread(&h.has, sizeof(h.has), 1, f) == 1;
    if (ok) {
        md_memcpy(pc->box.origin, h.origin, sizeof(h.origin));
        md_memcpy(pc->box.axes, h.axes, sizeof(h.axes));
        md_memcpy(pc->box.pad, h.pad, sizeof(h.pad));
        md_memcpy(pc->box.bits, h.bits, sizeof(h.bits));
        md_memcpy(pc->dims, h.dims, sizeof(h.dims));
        pc->box.periodic = h.periodic != 0;
        pc->sigma = h.sigma;
        pc->num_groups = h.num_groups;
        pc->num_frames = (int64_t)h.num_frames;
        const size_t nf = h.num_frames, ng = h.num_groups;
        pc->group_weights = read_array(f, sizeof(double), ng, arena);
        if (h.has & HAS_SIGMAS) pc->group_sigmas = read_array(f, sizeof(double), ng, arena);
        pc->offsets = read_array(f, sizeof(uint64_t), nf + 1, arena);
        ok = pc->group_weights && (pc->group_sigmas || !(h.has & HAS_SIGMAS)) && pc->offsets;
        if (ok) {
            pc->codes = read_array(f, sizeof(uint32_t), num_points(pc), arena);
            if (h.has & HAS_ADDED) pc->added = read_array(f, sizeof(uint32_t), nf, arena);
            if (h.has & HAS_WEIGHTS) pc->weights = read_array(f, sizeof(float), num_points(pc), arena);
            ok = pc->codes && (pc->added || !(h.has & HAS_ADDED)) && (pc->weights || !(h.has & HAS_WEIGHTS));
        }
        if (ok) {
            // The bulk is not in a file, nor, before version 3, what the frames added
            uint32_t* added = pc->added ? NULL : md_alloc(arena, nf * sizeof(uint32_t));
            double* bulk = md_alloc(arena, nf * sizeof(double));
            for (size_t i = 0; i < nf; ++i) {
                if (added) added[i] = 1;
                bulk[i] = NAN;
            }
            if (added) pc->added = added;
            pc->bulk = bulk;
        }
    }
    fclose(f);
    return ok;
}

// ---------------------------------------------------------------------------
// Orders within each frame
// ---------------------------------------------------------------------------

enum { ORDER_AS_IS, ORDER_CODE, ORDER_MORTON, NUM_ORDERS };
static const char* order_names[NUM_ORDERS] = {"as they come", "by code", "morton"};

// Every 3rd bit from v's low 21
static uint64_t spread3(uint64_t v) {
    v &= 0x1FFFFFull;
    v = (v | (v << 32)) & 0x1F00000000FFFFull;
    v = (v | (v << 16)) & 0x1F0000FF0000FFull;
    v = (v | (v << 8))  & 0x100F00F00F00F00Full;
    v = (v | (v << 4))  & 0x10C30C30C30C30C3ull;
    v = (v | (v << 2))  & 0x1249249249249249ull;
    return v;
}

// pc with each frame's points sorted: by the code itself (its group, then z, y, x: rows), or by the Morton order of its
// cell (and its group last)
static md_point_cloud_t ordered(const md_point_cloud_t* pc, int order, md_allocator_i* arena) {
    if (order == ORDER_AS_IS) return *pc;
    size_t most = 1;
    for (int64_t f = 0; f < pc->num_frames; ++f) most = MD_MAX(most, (size_t)(pc->offsets[f + 1] - pc->offsets[f]));
    uint32_t* codes   = md_alloc(arena, num_points(pc) * sizeof(uint32_t));
    float*    weights = pc->weights ? md_alloc(arena, num_points(pc) * sizeof(float)) : NULL;
    uint64_t* keys    = md_alloc(arena, most * sizeof(uint64_t));
    uint32_t* idx     = md_alloc(arena, most * sizeof(uint32_t));
    const uint32_t bx = pc->box.bits[0], by = pc->box.bits[1], bz = pc->box.bits[2];
    for (int64_t f = 0; f < pc->num_frames; ++f) {
        const uint64_t beg = pc->offsets[f], len = pc->offsets[f + 1] - beg;
        if (!len) continue;
        for (uint64_t i = 0; i < len; ++i) {
            const uint32_t c = pc->codes[beg + i];
            const uint64_t qx = c & ((1u << bx) - 1), qy = (c >> bx) & ((1u << by) - 1), qz = (c >> (bx + by)) & ((1u << bz) - 1);
            const uint64_t group = pc->box.bits[3] ? c >> (bx + by + bz) : 0;
            keys[i] = order == ORDER_CODE ? c : (spread3(qz) << 2 | spread3(qy) << 1 | spread3(qx)) << 8 | group;
        }
        md_argsort_radix_u64(idx, keys, len);
        for (uint64_t i = 0; i < len; ++i) {
            codes[beg + i] = pc->codes[beg + idx[i]];
            if (weights) weights[beg + i] = pc->weights[beg + idx[i]];
        }
    }
    md_point_cloud_t out = *pc;
    out.codes = codes;
    out.weights = weights;
    return out;
}

// ---------------------------------------------------------------------------
// The field
// ---------------------------------------------------------------------------

typedef struct opts_t {
    double  dims, voxel, voxel_sigma;   // 0: not given
    double  sigma;                      // < 0: the cloud's
    bool    half;
} opts_t;

// A field of cubic voxels over the bounds of the cloud's box
static md_point_cloud_field_desc_t field_over(const md_point_cloud_t* pc, double voxel, bool half) {
    md_point_cloud_field_desc_t d = {.voxel = (float)voxel, .format = half ? MD_GPU_FORMAT_RGBA16_FLOAT : MD_GPU_FORMAT_RGBA32_FLOAT};
    for (int k = 0; k < 3; ++k) {
        double lo = pc->box.origin[k], hi = lo;
        for (int a = 0; a < 3; ++a) {
            lo += MD_MIN(pc->box.axes[a][k], 0.0);
            hi += MD_MAX(pc->box.axes[a][k], 0.0);
        }
        d.origin.elem[k] = (float)lo;
        d.dims[k] = (uint32_t)MD_MAX(ceil((hi - lo) / voxel - 1e-4), 1.0);
    }
    return d;
}

static double axis_length(const md_point_cloud_t* pc, int a) {
    const double* v = pc->box.axes[a];
    return sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
}

static double field_voxel(const md_point_cloud_t* pc, const opts_t* o, double narrowest) {
    if (o->voxel > 0.0) return o->voxel;
    if (o->voxel_sigma > 0.0 && narrowest > 0.0) return o->voxel_sigma * narrowest;
    double longest = 0.0, own = HUGE_VAL;
    for (int a = 0; a < 3; ++a) {
        longest = MD_MAX(longest, axis_length(pc, a));
        own = MD_MIN(own, axis_length(pc, a) / pc->dims[a]);
    }
    return o->dims > 0.0 ? longest / o->dims : own;
}

static md_point_cloud_deposit_desc_t deposit_desc(const md_point_cloud_gpu_t* points, int64_t beg, int64_t end, const opts_t* o) {
    return (md_point_cloud_deposit_desc_t){.points = points, .frame_beg = beg, .frame_end = end, .sigma_given = o->sigma >= 0.0, .sigma = MD_MAX(o->sigma, 0.0)};
}

// The first frames deposited in every order on a field of at most 128 voxels a side, against the CPU's volume of them
static void check(bench_t* b, const md_point_cloud_t clouds[NUM_ORDERS], double voxel, const opts_t* o) {
    const md_point_cloud_t* pc = &clouds[ORDER_AS_IS];
    int64_t nf = 0;
    while (nf < pc->num_frames && pc->offsets[nf + 1] <= 2000000) ++nf;
    nf = MD_MAX(nf, 1);
    double longest = 0.0;
    for (int a = 0; a < 3; ++a) longest = MD_MAX(longest, axis_length(pc, a));
    voxel = MD_MAX(voxel, longest / 128.0);
    const md_point_cloud_field_desc_t fd = field_over(pc, voxel, false);
    // The CPU's volume divides the box: the same voxels only where the box is axis aligned and a whole number of them a side
    bool same_grid = !pc->box.periodic;
    for (int a = 0; a < 3; ++a) {
        for (int k = 0; k < 3; ++k) same_grid &= a == k || pc->box.axes[a][k] == 0.0;
        same_grid &= fabs(fd.dims[a] * voxel - pc->box.axes[a][a]) <= 1e-3 * voxel;
    }
    if (!same_grid) {
        bench_error(b, "--check: the points' box is a cell, or not a whole number of voxels a side (--dims makes it so)");
        return;
    }
    md_allocator_i* temp = md_vm_arena_create(MD_GIGABYTES(16));
    const size_t nv = (size_t)fd.dims[0] * fd.dims[1] * fd.dims[2];
    uint8_t* frames = md_alloc(temp, (size_t)pc->num_frames);
    for (int64_t f = 0; f < pc->num_frames; ++f) frames[f] = f < nf;
    float* cpu = md_alloc(temp, nv * sizeof(float));
    float* first = md_alloc(temp, nv * 4 * sizeof(float));
    float* other = md_alloc(temp, nv * 4 * sizeof(float));
    const md_point_cloud_volume_desc_t vd = {.frames = frames, .dims = {fd.dims[0], fd.dims[1], fd.dims[2]}, .sigma_given = o->sigma >= 0.0, .sigma = MD_MAX(o->sigma, 0.0)};
    bool ok = md_point_cloud_volume(cpu, nv, NULL, pc, &vd) == nv, same = true;
    md_point_cloud_field_t* field = md_point_cloud_field_create(b->gpu, &fd);
    for (int k = 0; k < NUM_ORDERS && ok; ++k) {
        md_point_cloud_gpu_t* points = md_point_cloud_gpu_create(b->gpu, &clouds[k]);
        const md_point_cloud_deposit_desc_t dd = deposit_desc(points, 0, nf, o);
        ok = field && points && md_point_cloud_field_deposit(field, b->gpu, &dd) && md_point_cloud_field_read(field, b->gpu, k ? other : first);
        if (k) same &= !memcmp(first, other, nv * 4 * sizeof(float));
        md_point_cloud_gpu_destroy(points);
    }
    md_point_cloud_field_destroy(field);
    if (ok) {
        double worst = 0.0, most = 0.0;
        for (uint32_t x = 0; x < fd.dims[0]; ++x) for (uint32_t y = 0; y < fd.dims[1]; ++y) for (uint32_t z = 0; z < fd.dims[2]; ++z) {
            const double c = cpu[((size_t)x * fd.dims[1] + y) * fd.dims[2] + z];                // z fastest
            const double g = first[(((size_t)z * fd.dims[1] + y) * fd.dims[0] + x) * 4];        // x fastest, RGBA
            worst = MD_MAX(worst, fabs(g - c));
            most  = MD_MAX(most, fabs(c));
        }
        printf("check: %lld frames, %llu points, %u x %u x %u voxels: off the CPU's volume by %.2g of its largest value; the orders' fields %s\n\n",
               (long long)nf, (unsigned long long)pc->offsets[nf], fd.dims[0], fd.dims[1], fd.dims[2], most > 0.0 ? worst / most : worst,
               same ? "the same bit for bit" : "DIFFER");
        if (!same || !(worst <= 1e-3 * most)) bench_error(b, "--check: the GPU's field is not the CPU's volume, or depends on the order of the points");
    } else {
        bench_error(b, "--check: the CPU's volume or the GPU's field could not be made (%s)", md_gpu_last_error() ? md_gpu_last_error() : "");
    }
    md_vm_arena_destroy(temp);
}

// The operations of a deposit by name, in the order they first come
enum { MAX_OPS = 32 };
typedef struct ops_t {
    int           num;
    char          name[MAX_OPS][48];
    int           count[MAX_OPS];           // in a deposit
    bench_times_t times[NUM_ORDERS][MAX_OPS];
} ops_t;

// What the stream has timed since, summed by name into ms; count of each
static void take_ops(ops_t* ops, double ms[MAX_OPS], md_gpu_stream_t s) {
    static md_gpu_timing_t t[4096];
    size_t n;
    md_memset(ops->count, 0, sizeof(ops->count));
    while ((n = md_gpu_stream_profile_take(s, t, MD_COUNTOF(t))) > 0) {
        for (size_t i = 0; i < n; ++i) {
            int k = 0;
            while (k < ops->num && strcmp(ops->name[k], t[i].name) != 0) ++k;
            if (k == MAX_OPS || t[i].seconds < 0.0) continue;
            if (k == ops->num) {
                md_memcpy(ops->name[k], t[i].name, sizeof(ops->name[k]));
                ops->num += 1;
            }
            ms[k] += t[i].seconds * 1e3;
            ops->count[k] += 1;
        }
    }
}

static void run_deposits(bench_t* b, const md_point_cloud_t clouds[NUM_ORDERS], md_point_cloud_field_t* field, int64_t beg, int64_t end, const opts_t* o) {
    static ops_t ops;
    static bench_times_t gpu[NUM_ORDERS], wall[NUM_ORDERS];
    md_gpu_stream_t s = b->gpu;
    bool ran[NUM_ORDERS] = {0}, any = false;
    for (int k = 0; k < NUM_ORDERS; ++k) {
        if (!bench_want(b, order_names[k])) continue;
        const md_tick_t t0 = md_tick_now();
        md_point_cloud_gpu_t* points = md_point_cloud_gpu_create(s, &clouds[k]);
        md_gpu_stream_sync(s);
        if (!points) {
            bench_error(b, "%s: the points do not fit on the GPU", order_names[k]);
            return;
        }
        if (!any) printf("the points uploaded in %.1f ms\n", bench_ms_since(t0));
        const md_point_cloud_deposit_desc_t dd = deposit_desc(points, beg, end, o);
        md_gpu_stream_profile(s, true);
        for (int r = -1; r < b->reps; ++r) {
            double ms[MAX_OPS] = {0}, sum = 0.0;
            const md_tick_t t1 = md_tick_now();
            if (!md_point_cloud_field_deposit(field, s, &dd)) bench_error(b, "%s: the deposit failed", order_names[k]);
            md_gpu_stream_sync(s);
            const double total = bench_ms_since(t1);
            take_ops(&ops, ms, s);
            if (r < 0) continue;
            for (int i = 0; i < ops.num; ++i) {
                bench_add(b, &ops.times[k][i], ms[i]);
                sum += ms[i];
            }
            if (ops.num) bench_add(b, &gpu[k], sum);
            bench_add(b, &wall[k], total);
        }
        md_gpu_stream_profile(s, false);
        md_point_cloud_gpu_destroy(points);
        ran[k] = any = true;
    }

    const double num = (double)(clouds[ORDER_AS_IS].offsets[end] - clouds[ORDER_AS_IS].offsets[beg]);
    printf("GPU ms of a deposit, median (best) of %d, each frame's points:\n  %-32s", b->reps, "");
    for (int k = 0; k < NUM_ORDERS; ++k) if (ran[k]) printf("  %20s", order_names[k]);
    printf("\n");
    for (int i = 0; i < ops.num; ++i) {
        printf("  %-28s %2dx", ops.name[i], ops.count[i]);
        for (int k = 0; k < NUM_ORDERS; ++k) if (ran[k]) printf("  %9.3f (%8.3f)", bench_median(&ops.times[k][i]), bench_best(&ops.times[k][i]));
        printf("\n");
    }
    if (ops.num) {
        printf("  %-32s", "all of it");
        for (int k = 0; k < NUM_ORDERS; ++k) if (ran[k]) printf("  %9.3f (%8.3f)", bench_median(&gpu[k]), bench_best(&gpu[k]));
        printf("\n  %-32s", "M points a ms");
        for (int k = 0; k < NUM_ORDERS; ++k) if (ran[k]) printf("  %9.3f %10s", num / bench_median(&gpu[k]) * 1e-6, "");
        printf("\n");
    } else {
        printf("  (this GPU's queue does not time)\n");
    }
    printf("  %-32s", "wall");
    for (int k = 0; k < NUM_ORDERS; ++k) if (ran[k]) printf("  %9.3f (%8.3f)", bench_median(&wall[k]), bench_best(&wall[k]));
    printf("\n");
}

void bench_point_cloud(bench_t* b) {
    double synthetic[2] = {93500000, 2345}, frames[2] = {0, -1};
    const int num_synthetic = bench_opt_list(b, "--synthetic", synthetic, 2, 2, "points and frames made up, clustered as an sdf's");
    const int   groups  = bench_opt_int(b, "--groups",  1,    "of --synthetic's points");
    const char* top     = bench_opt_str(b, "--top",     NULL, "in place of made up points: a structure, and");
    const char* traj    = bench_opt_str(b, "--traj",    NULL, "its trajectory, for the points of --script");
    const char* script  = bench_opt_str(b, "--script",  DEFAULT_SCRIPT, "VIAL: an sdf() or density() named s");
    const int   threads = bench_opt_int(b, "--threads", b->num_cores,   "of the script's evaluation");
    const char* points  = bench_opt_str(b, "--points",  NULL, "in place of made up points: those of a --save file");
    const char* save    = bench_opt_str(b, "--save",    NULL, "write the points to this file");
    opts_t o;
    o.dims        = bench_opt_int (b, "--dims",        0,    "voxels along the longest side; 0: the cloud's, 400 of made up points");
    o.voxel       = bench_opt_f64 (b, "--voxel",       0.0,  "the voxels in A, in place of --dims");
    o.voxel_sigma = bench_opt_f64 (b, "--voxel-sigma", 0.0,  "the same, in narrowest sigmas");
    o.sigma       = bench_opt_f64 (b, "--sigma",       -1.0, "every group's smoothing in A; -1: the cloud's");
    o.half        = bench_opt_flag(b, "--half",              "the field's texture RGBA16F");
    const int  num_frames = bench_opt_list(b, "--frames", frames, 2, 2, "[a,b) deposited; b -1: to the last");
    const bool do_check   = bench_opt_flag(b, "--check", "the field against the CPU's volume");
    if (num_synthetic != 2 || synthetic[0] < 1.0 || synthetic[1] < 1.0) bench_error(b, "--synthetic: a number of points and one of frames");
    if (groups < 1 || groups > MD_POINT_CLOUD_MAX_GROUPS) bench_error(b, "--groups %d: 1 to %d", groups, MD_POINT_CLOUD_MAX_GROUPS);
    if (num_frames != 2) bench_error(b, "--frames: the first, and the one after the last");
    if (!top != !traj) bench_error(b, "--top and --traj: one needs the other");
    if (traj && points) bench_error(b, "--traj and --points: one of them");
    bench_opt_gpu(b);
    if (!bench_begin(b)) return;
    if (!b->gpu) {
        bench_error(b, "no GPU: %s", md_gpu_last_error() ? md_gpu_last_error() : "no adapter");
        return;
    }

    md_allocator_i* arena = md_vm_arena_create(MD_GIGABYTES(256));
    md_point_cloud_t clouds[NUM_ORDERS] = {0};
    md_point_cloud_t* pc = &clouds[ORDER_AS_IS];
    bool ok = true;
    if (traj) {
        printf("source: %s with %s, script: %s\n", top, traj, script);
        ok = cloud_vial(b, pc, top, traj, script, threads, arena);
    } else if (points) {
        printf("source: %s\n", points);
        ok = cloud_load(pc, points, arena);
        if (!ok) bench_error(b, "--points %s: not a file of --save", points);
    } else {
        printf("source: synthetic\n");
        cloud_synthetic(pc, (uint64_t)synthetic[0], (uint32_t)synthetic[1], o.dims > 0.0 ? (uint32_t)o.dims : 400, (uint32_t)groups, arena);
    }
    if (ok && !num_points(pc)) {
        bench_error(b, "the source has no points");
        ok = false;
    }
    if (ok && save) {
        if (cloud_save(pc, save)) printf("saved to %s\n", save);
        else bench_error(b, "--save: could not write %s", save);
    }
    if (ok) {
        // The sigmas of the groups that weigh something: a pass for each
        double narrowest = o.sigma >= 0.0 ? o.sigma : 0.0, widest = narrowest;
        for (uint32_t g = 0; g < pc->num_groups && o.sigma < 0.0; ++g) {
            const double sigma = !isnan(pc->sigma) ? pc->sigma : pc->group_sigmas ? pc->group_sigmas[g] : 0.0;
            if (!(sigma > 0.0) || (pc->group_weights && !(pc->group_weights[g] > 0.0))) continue;
            narrowest = narrowest > 0.0 ? MD_MIN(narrowest, sigma) : sigma;
            widest = MD_MAX(widest, sigma);
        }
        const double voxel = field_voxel(pc, &o, narrowest);
        printf("cloud: %llu points over %lld frames, %u group%s%s, layout %u:%u:%u:%u, sigmas %.2f to %.2f A%s\n",
               (unsigned long long)num_points(pc), (long long)pc->num_frames, pc->num_groups, pc->num_groups == 1 ? "" : "s", pc->weights ? ", each point its own weight" : "",
               pc->box.bits[0], pc->box.bits[1], pc->box.bits[2], pc->box.bits[3], narrowest, widest, pc->box.periodic ? ", over a cell" : "");

        for (int k = 1; k < NUM_ORDERS; ++k) {
            if (!bench_want(b, order_names[k]) && !do_check) continue;
            const md_tick_t t0 = md_tick_now();
            clouds[k] = ordered(pc, k, arena);
            printf("sorted within each frame, %s, on the CPU in %.0f ms\n", order_names[k], bench_ms_since(t0));
        }
        if (do_check) check(b, clouds, voxel, &o);

        const int64_t end = frames[1] < 0.0 ? pc->num_frames : MD_CLAMP((int64_t)frames[1], 0, pc->num_frames);
        const int64_t beg = MD_CLAMP((int64_t)frames[0], 0, end);
        const md_point_cloud_field_desc_t fd = field_over(pc, voxel, o.half);
        const double nv = (double)fd.dims[0] * fd.dims[1] * fd.dims[2];
        printf("deposit: frames [%lld, %lld), %llu points, into %u x %u x %u voxels of %.3f A, texture %s; sigmas of %.2f to %.2f voxels\n",
               (long long)beg, (long long)end, (unsigned long long)(pc->offsets[end] - pc->offsets[beg]), fd.dims[0], fd.dims[1], fd.dims[2], fd.voxel,
               o.half ? "RGBA16F" : "RGBA32F", narrowest / voxel, widest / voxel);
        md_point_cloud_field_t* field = NULL;
        if (beg == end)                 bench_error(b, "--frames: there are none");
        else if (nv >= (double)(1ull << 32)) bench_error(b, "%.3g voxels: more than a 32-bit index reaches", nv);
        else if (!(field = md_point_cloud_field_create(b->gpu, &fd))) bench_error(b, "the field could not be made: %s", md_gpu_last_error());
        if (field) run_deposits(b, clouds, field, beg, end, &o);
        md_point_cloud_field_destroy(field);
        md_gpu_stream_sync(b->gpu);
    }
    md_vm_arena_destroy(arena);
}

#endif
