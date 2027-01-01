// md_point_cloud_gpu: a field deposited on the GPU is the volume md_point_cloud_volume makes on the CPU, placed
#include "utest.h"

#include <core/md_allocator.h>
#include <core/md_common.h>
#include <core/md_gpu.h>
#include <md_point_cloud.h>
#include <md_point_cloud_gpu.h>

#include <math.h>
#include <string.h>

enum { N = 40, NF = 3, NP_PER = 6000 };

typedef struct pcg_cloud_t {
    md_point_cloud_t pc;
    uint32_t codes[NF * NP_PER];
    uint64_t offsets[NF + 1];
    uint32_t added[NF];
    double   bulk[NF];
    double   gw[2], gs[2];
} pcg_cloud_t;

static uint64_t pcg_rng = 0x2545F4914F6CDD1Dull;
static double pcg_unit(void) {
    pcg_rng ^= pcg_rng >> 12; pcg_rng ^= pcg_rng << 25; pcg_rng ^= pcg_rng >> 27;
    return (double)((pcg_rng * 0x2545F4914F6CDD1Dull) >> 11) * (1.0 / 9007199254740992.0);
}
static double pcg_normal(void) {
    const double u = pcg_unit() + 1e-300, v = pcg_unit();
    return sqrt(-2.0 * log(u)) * cos(6.283185307179586 * v);
}

// A box of 20 Å about 0, gridded 40 a side; two groups, the second weighing 2 and smoothed wider; three frames that
// added 2, 1 and 3
static void pcg_make(pcg_cloud_t* c) {
    memset(c, 0, sizeof(*c));
    md_point_cloud_t* pc = &c->pc;
    const double len[3] = {20.0, 20.0, 20.0};
    for (int a = 0; a < 3; ++a) {
        pc->box.origin[a] = -10.0;
        pc->box.axes[a][a] = len[a];
        pc->box.pad[a] = 0.5 / N;
        pc->dims[a] = N;
    }
    md_point_cloud_layout(pc->box.bits, 2, len);
    const double sites[3][3] = {{-3.0, 1.0, 2.0}, {4.0, -2.5, -1.0}, {0.5, 3.5, -4.0}};
    for (int f = 0; f < NF; ++f) {
        c->offsets[f] = (uint64_t)f * NP_PER;
        for (int i = 0; i < NP_PER; ++i) {
            const int s = (int)(pcg_unit() * 3) % 3;
            double u[3];
            for (int a = 0; a < 3; ++a) u[a] = (sites[s][a] + 1.5 * pcg_normal() + 10.0) / 20.0;
            if (!md_point_cloud_within(&pc->box, u)) { --i; continue; }
            c->codes[f * NP_PER + i] = md_point_cloud_encode(&pc->box, u, (uint32_t)(pcg_unit() * 2) & 1);
        }
    }
    c->offsets[NF] = (uint64_t)NF * NP_PER;
    c->added[0] = 2; c->added[1] = 1; c->added[2] = 3;
    for (int f = 0; f < NF; ++f) c->bulk[f] = NAN;      // no cell
    c->gw[0] = 1.0; c->gw[1] = 2.0;
    c->gs[0] = 0.6; c->gs[1] = 1.1;
    pc->sigma = NAN;
    pc->num_frames = NF;
    pc->offsets = c->offsets;
    pc->codes = c->codes;
    pc->added = c->added;
    pc->bulk = c->bulk;
    pc->num_groups = 2;
    pc->group_weights = c->gw;
    pc->group_sigmas = c->gs;
}

// The field's texture, its channels: RGBA, x fastest
static bool pcg_read(md_gpu_stream_t s, md_point_cloud_field_t* f, float* out) {
    const size_t bytes = (size_t)N * N * N * 4 * sizeof(float);
    md_gpu_mem_t m = md_gpu_malloc(s, MD_GPU_MEM_HOST_READ, bytes);
    if (!m.gpu) return false;
    md_gpu_copy_from_texture(s, m.gpu, md_point_cloud_field_texture(f), NULL);
    md_gpu_stream_sync(s);
    memcpy(out, m.cpu, bytes);
    md_gpu_free(s, m.gpu);
    return true;
}

// The largest difference of channel ch of the field at texel (X, Y, Z) from the CPU's volume at (x, y, z) =
// map(X, Y, Z), over the largest value
static double pcg_rel(const float* tex, int ch, const float* cpu, int map) {
    double emax = 0.0, vmax = 0.0;
    for (int Z = 0; Z < N; ++Z) for (int Y = 0; Y < N; ++Y) for (int X = 0; X < N; ++X) {
        int x = X, y = Y;
        if (map == 1) { x = Y; y = N - 1 - X; }        // turned a quarter about z: X = -y, Y = x
        const double g = tex[(((size_t)Z * N + Y) * N + X) * 4 + ch];
        const double c = cpu[((size_t)x * N + y) * N + Z];
        emax = MD_MAX(emax, fabs(g - c));
        vmax = MD_MAX(vmax, fabs(c));
    }
    return vmax > 0.0 ? emax / vmax : (emax > 0.0 ? 1.0 : 0.0);
}

UTEST(point_cloud_gpu, field_is_the_volume) {
    md_gpu_device_t dev = md_gpu_device_create(&(md_gpu_device_desc_t){.label = "md_point_cloud_gpu unittest"});
    if (!dev) UTEST_SKIP("no GPU device");
    md_gpu_stream_t s = md_gpu_stream_default(dev, MD_GPU_STREAM_COMPUTE);
    md_allocator_i* heap = md_get_heap_allocator();
    pcg_cloud_t* c = md_alloc(heap, sizeof(*c));
    pcg_make(c);
    const size_t nv = (size_t)N * N * N;
    float* cpu = md_alloc(heap, nv * sizeof(float));
    float* tex = md_alloc(heap, nv * 4 * sizeof(float));
    ASSERT_EQ(nv, md_point_cloud_volume(cpu, nv, NULL, &c->pc, NULL));

    md_point_cloud_gpu_t* g = md_point_cloud_gpu_create(s, &c->pc);
    ASSERT_TRUE(g != NULL);
    const md_point_cloud_field_desc_t fd = {.dims = {N, N, N}, .origin = {{-10.0f, -10.0f, -10.0f}}, .voxel = 20.0f / N};
    md_point_cloud_field_t* f = md_point_cloud_field_create(s, &fd);
    ASSERT_TRUE(f != NULL);

    // Placed as it is: the CPU's volume, each group smoothed by its own
    ASSERT_TRUE(md_point_cloud_field_deposit(f, s, &(md_point_cloud_deposit_desc_t){.points = g, .channel = 0}));
    ASSERT_TRUE(pcg_read(s, f, tex));
    const double rel0 = pcg_rel(tex, 0, cpu, 0);
    printf("as it is: %.2g of the largest value apart\n", rel0);
    EXPECT_LT(rel0, 1e-4);
    for (size_t i = 0; i < nv; ++i) ASSERT_EQ(0.0f, tex[i * 4 + 1]);         // touches no other channel

    // Turned a quarter about z (into channel 1): the volume turned, voxel centres onto voxel centres
    const md_float4x4_t R = {.elem = {{0, 1, 0, 0}, {-1, 0, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}}};
    ASSERT_TRUE(md_point_cloud_field_deposit(f, s, &(md_point_cloud_deposit_desc_t){.points = g, .channel = 1, .transform = &R}));
    ASSERT_TRUE(pcg_read(s, f, tex));
    const double rel1 = pcg_rel(tex, 1, cpu, 1);
    printf("turned: %.2g of the largest value apart\n", rel1);
    EXPECT_LT(rel1, 1e-4);
    EXPECT_LT(pcg_rel(tex, 0, cpu, 0), 1e-4);                    // channel 0 as it was

    // Frame 1 alone, half of it, one sigma for both groups (into channel 2)
    uint8_t one[NF] = {0, 1, 0};
    float* cpu1 = md_alloc(heap, nv * sizeof(float));
    ASSERT_EQ(nv, md_point_cloud_volume(cpu1, nv, NULL, &c->pc, &(md_point_cloud_volume_desc_t){.frames = one, .sigma_given = true, .sigma = 0.8}));
    for (size_t i = 0; i < nv; ++i) cpu1[i] *= 0.5f;
    ASSERT_TRUE(md_point_cloud_field_deposit(f, s, &(md_point_cloud_deposit_desc_t){.points = g, .channel = 2, .frame_beg = 1, .frame_end = 2,
                                                                                    .sigma_given = true, .sigma = 0.8, .scale = 0.5}));
    ASSERT_TRUE(pcg_read(s, f, tex));
    const double rel2 = pcg_rel(tex, 2, cpu1, 0);
    printf("frame 1, half, one sigma: %.2g of the largest value apart\n", rel2);
    EXPECT_LT(rel2, 1e-4);

    // Cleared
    md_point_cloud_field_clear(f, s, 2);
    ASSERT_TRUE(pcg_read(s, f, tex));
    for (size_t i = 0; i < nv; ++i) ASSERT_EQ(0.0f, tex[i * 4 + 2]);

    md_point_cloud_field_destroy(f);
    md_point_cloud_gpu_destroy(g);
    md_gpu_stream_sync(s);
    md_free(heap, cpu1, nv * sizeof(float));
    md_free(heap, tex, nv * 4 * sizeof(float));
    md_free(heap, cpu, nv * sizeof(float));
    md_free(heap, c, sizeof(*c));
    md_gpu_device_destroy(dev);
}

static float pcg_half(uint16_t h) {
    const uint32_t e = (h >> 10) & 0x1Fu, m = h & 0x3FFu;
    float v = e == 0 ? ldexpf((float)m, -24) : e == 31 ? (m ? NAN : INFINITY) : ldexpf((float)(m | 0x400u), (int)e - 25);
    return (h & 0x8000u) ? -v : v;
}

// A field whose texture is RGBA16F: its channels (md_point_cloud_field_read) those of one of RGBA32F exactly, its texture
// them to half precision; and the 32-bit field's read the same as its texture
UTEST(point_cloud_gpu, half_field) {
    md_gpu_device_t dev = md_gpu_device_create(&(md_gpu_device_desc_t){.label = "md_point_cloud_gpu unittest"});
    if (!dev) UTEST_SKIP("no GPU device");
    md_gpu_stream_t s = md_gpu_stream_default(dev, MD_GPU_STREAM_COMPUTE);
    md_allocator_i* heap = md_get_heap_allocator();
    pcg_cloud_t* c = md_alloc(heap, sizeof(*c));
    pcg_make(c);
    const size_t nv = (size_t)N * N * N;
    float* r32 = md_alloc(heap, nv * 4 * sizeof(float));
    float* r16 = md_alloc(heap, nv * 4 * sizeof(float));
    float* t32 = md_alloc(heap, nv * 4 * sizeof(float));
    uint16_t* t16 = md_alloc(heap, nv * 4 * sizeof(uint16_t));
    md_point_cloud_gpu_t* g = md_point_cloud_gpu_create(s, &c->pc);
    ASSERT_TRUE(g != NULL);
    md_point_cloud_field_desc_t fd = {.dims = {N, N, N}, .origin = {{-10.0f, -10.0f, -10.0f}}, .voxel = 20.0f / N};
    md_point_cloud_field_t* f32 = md_point_cloud_field_create(s, &fd);
    fd.format = MD_GPU_FORMAT_RGBA16_FLOAT;
    md_point_cloud_field_t* f16 = md_point_cloud_field_create(s, &fd);
    ASSERT_TRUE(f32 && f16);
    const md_float4x4_t R = {.elem = {{0, 1, 0, 0}, {-1, 0, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}}};
    for (int k = 0; k < 2; ++k) {
        md_point_cloud_field_t* f = k ? f16 : f32;
        ASSERT_TRUE(md_point_cloud_field_deposit(f, s, &(md_point_cloud_deposit_desc_t){.points = g, .channel = 0}));
        ASSERT_TRUE(md_point_cloud_field_deposit(f, s, &(md_point_cloud_deposit_desc_t){.points = g, .channel = 3, .transform = &R}));
    }
    ASSERT_TRUE(md_point_cloud_field_read(f32, s, r32));
    ASSERT_TRUE(md_point_cloud_field_read(f16, s, r16));
    ASSERT_TRUE(pcg_read(s, f32, t32));
    md_gpu_texture_t tex16 = md_point_cloud_field_texture(f16);
    md_gpu_mem_t rb = md_gpu_malloc(s, MD_GPU_MEM_HOST_READ, nv * 4 * sizeof(uint16_t));
    ASSERT_TRUE(md_gpu_copy_from_texture(s, rb.gpu, tex16, NULL));
    md_gpu_stream_sync(s);
    md_memcpy(t16, rb.cpu, nv * 4 * sizeof(uint16_t));
    md_gpu_free(s, rb.gpu);
    float most = 0.0f, worst16 = 0.0f;
    size_t differ = 0, differ_tex = 0;
    for (size_t i = 0; i < nv * 4; ++i) {
        most = fmaxf(most, fabsf(r32[i]));
        differ += r32[i] != r16[i];
        differ_tex += r32[i] != t32[i];
        worst16 = fmaxf(worst16, fabsf(pcg_half(t16[i]) - r16[i]));
    }
    printf("    the channels of the two: %zu values differ; the RGBA16F texture off them by %.2g of the largest at most\n", differ, worst16 / most);
    EXPECT_GT(most, 0.0f);
    EXPECT_EQ((size_t)0, differ);
    EXPECT_EQ((size_t)0, differ_tex);
    EXPECT_LT(worst16 / most, 1e-3f);
    md_point_cloud_field_destroy(f32);
    md_point_cloud_field_destroy(f16);
    md_point_cloud_gpu_destroy(g);
    md_gpu_stream_sync(s);
    md_free(heap, r32, nv * 4 * sizeof(float));
    md_free(heap, r16, nv * 4 * sizeof(float));
    md_free(heap, t32, nv * 4 * sizeof(float));
    md_free(heap, t16, nv * 4 * sizeof(uint16_t));
    md_free(heap, c, sizeof(*c));
    md_gpu_device_destroy(dev);
}

// An sdf of the catalyst evaluated by VIAL, deposited as the Density Volume window lays its field (VIAMD): cubic voxels
// of a third of the smoothing in steps of an eighth of an octave, the box laid on 16 voxels about the cloud's grid, the
// cloud placed by a base transform (here moved by (3, -2, 1) Å), on the stream a view draws with. What it holds is the
// CPU's volume moved with it.
#include <md_gro.h>
#include <md_xtc.h>
#include <md_system.h>
#include <md_infer.h>
#include <md_vial.h>
#include <core/md_arena_allocator.h>

UTEST(point_cloud_gpu, vial_sdf_field_as_viamd_lays_it) {
    md_gpu_device_t dev = md_gpu_device_create(&(md_gpu_device_desc_t){0});
    if (!dev) UTEST_SKIP("no GPU");
    md_gpu_stream_t s = md_gpu_stream_default(dev, MD_GPU_STREAM_GRAPHICS);
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(64));
    md_system_t sys = {.alloc = arena};
    md_system_state_t st = {.alloc = arena};
    if (!md_gro_system_init_from_file(&sys, &st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/catalyst.gro"), NULL)) {
        md_arena_allocator_destroy(arena);
        md_gpu_device_destroy(dev);
        UTEST_SKIP("no catalyst.gro");
    }
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    ASSERT_TRUE(md_xtc_system_publish_run(&sys, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/catalyst.xtc"), MD_STR_LIT("run/md"), NULL));
    md_vial_program_t* prog = md_vial_compile(MD_STR_LIT("s = sdf(residue(name='R2M'), particle(resname='CNT'), 10.0)"),
                                              &(md_vial_compile_desc_t){.sys = &sys, .run = MD_STR_LIT("run/md")}, md_get_heap_allocator());
    ASSERT_TRUE(prog != NULL);
    md_vial_eval_t* ev = md_vial_eval_create(prog, &(md_vial_eval_desc_t){.sys = &sys, .run = MD_STR_LIT("run/md")}, md_get_heap_allocator());
    ASSERT_TRUE(ev && md_vial_eval_run(ev));
    md_point_cloud_t pc;
    ASSERT_TRUE(md_point_cloud_from_attributes(&pc, md_vial_eval_attributes(ev), "script/s"));
    ASSERT_GT(pc.offsets[pc.num_frames], 1000u);

    // The CPU's volume, as the window reads the cloud's grid (resolve_cloud)
    md_point_cloud_grid_t g;
    ASSERT_TRUE(md_point_cloud_grid(&g, &pc, NULL));
    const size_t ncpu = (size_t)g.dims[0] * g.dims[1] * g.dims[2];
    float* cpu = (float*)malloc(ncpu * sizeof(float));
    ASSERT_EQ(ncpu, md_point_cloud_volume(cpu, ncpu, NULL, &pc, NULL));

    // The base and the box it puts the grid at (world_bounds): texture u along the innermost axis (basis[2])
    md_float4x4_t base = {0};
    for (int k = 0; k < 4; ++k) base.elem[k][k] = 1.0f;
    base.elem[3][0] = 3.0f; base.elem[3][1] = -2.0f; base.elem[3][2] = 1.0f;
    float lo[3], hi[3];
    for (int c = 0; c < 8; ++c) {
        double p[3];
        for (int a = 0; a < 3; ++a) {
            p[a] = g.origin[a] + base.elem[3][a];
            if (c & 1) p[a] += g.basis[2][a] * g.dims[2];
            if (c & 2) p[a] += g.basis[1][a] * g.dims[1];
            if (c & 4) p[a] += g.basis[0][a] * g.dims[0];
            lo[a] = c ? fminf(lo[a], (float)p[a]) : (float)p[a];
            hi[a] = c ? fmaxf(hi[a], (float)p[a]) : (float)p[a];
        }
    }
    // The field (update_field)
    double sg = !isnan(pc.sigma) ? pc.sigma : 0.0;
    for (uint32_t k = 0; isnan(pc.sigma) && pc.group_sigmas && k < pc.num_groups; ++k) {
        if (pc.group_sigmas[k] > 0.0 && (sg == 0.0 || pc.group_sigmas[k] < sg)) sg = pc.group_sigmas[k];
    }
    ASSERT_GT(sg, 0.0);
    double voxel = exp2(ceil(log2(sg / 3.0) * 8.0) / 8.0);
    const float vx = (float)voxel, step = 16.0f * vx;
    md_point_cloud_field_desc_t fd = {.voxel = vx};
    for (int k = 0; k < 3; ++k) {
        fd.origin.elem[k] = floorf(lo[k] / step) * step;
        const float top = ceilf(hi[k] / step) * step;
        fd.dims[k] = (uint32_t)MD_MAX(lroundf((top - fd.origin.elem[k]) / vx), 16l);
    }
    printf("    %llu points, sigma %.3f A; the cloud's grid %u x %u x %u, the field %u x %u x %u of %.3f A\n",
           (unsigned long long)pc.offsets[pc.num_frames], sg, g.dims[2], g.dims[1], g.dims[0], fd.dims[0], fd.dims[1], fd.dims[2], vx);
    md_point_cloud_gpu_t* pg = md_point_cloud_gpu_create(s, &pc);
    ASSERT_TRUE(pg != NULL);
    md_point_cloud_field_t* f = md_point_cloud_field_create(s, &fd);
    ASSERT_TRUE(f != NULL);
    ASSERT_TRUE(md_point_cloud_field_deposit(f, s, &(md_point_cloud_deposit_desc_t){.points = pg, .channel = 0,
                                                                                    .frame_beg = 0, .frame_end = pc.num_frames, .transform = &base}));
    md_gpu_texture_t tex = md_point_cloud_field_texture(f);
    const size_t nf = (size_t)fd.dims[0] * fd.dims[1] * fd.dims[2];
    md_gpu_mem_t rb = md_gpu_malloc(s, MD_GPU_MEM_HOST_READ, nf * 16);
    ASSERT_TRUE(md_gpu_copy_from_texture(s, rb.gpu, tex, NULL));
    md_gpu_stream_sync(s);
    const float* rgba = (const float*)rb.cpu;

    // The mass of each, and the field at the centres of the CPU's voxels (trilinear)
    const double vcpu = fabs(g.basis[0][0] * (g.basis[1][1] * g.basis[2][2] - g.basis[1][2] * g.basis[2][1]) -
                             g.basis[0][1] * (g.basis[1][0] * g.basis[2][2] - g.basis[1][2] * g.basis[2][0]) +
                             g.basis[0][2] * (g.basis[1][0] * g.basis[2][1] - g.basis[1][1] * g.basis[2][0]));
    double mcpu = 0.0, mgpu = 0.0, cmax = 0.0, worst = 0.0;
    for (size_t i = 0; i < ncpu; ++i) { mcpu += cpu[i] * vcpu; cmax = fmax(cmax, cpu[i]); }
    for (size_t i = 0; i < nf; ++i) mgpu += rgba[4 * i] * (double)vx * vx * vx;
    for (uint32_t i = 0; i < g.dims[0]; ++i) for (uint32_t j = 0; j < g.dims[1]; ++j) for (uint32_t k = 0; k < g.dims[2]; ++k) {
        double p[3];
        for (int a = 0; a < 3; ++a) p[a] = g.origin[a] + base.elem[3][a] + (i + 0.5) * g.basis[0][a] + (j + 0.5) * g.basis[1][a] + (k + 0.5) * g.basis[2][a];
        double t[3]; int i0[3];
        for (int a = 0; a < 3; ++a) { t[a] = (p[a] - fd.origin.elem[a]) / vx - 0.5; i0[a] = (int)floor(t[a]); t[a] -= i0[a]; }
        double v = 0.0;
        for (int c = 0; c < 8; ++c) {
            int x[3]; double w = 1.0;
            for (int a = 0; a < 3; ++a) { const int b = (c >> a) & 1; x[a] = MD_CLAMP(i0[a] + b, 0, (int)fd.dims[a] - 1); w *= b ? t[a] : 1.0 - t[a]; }
            v += w * rgba[4 * (((size_t)x[2] * fd.dims[1] + x[1]) * fd.dims[0] + x[0])];
        }
        worst = fmax(worst, fabs(v - cpu[((size_t)i * g.dims[1] + j) * g.dims[2] + k]));
    }
    printf("    mass: CPU %.4f, field %.4f; the most of the CPU's %.4g, the field off it by %.4g at most\n", mcpu, mgpu, cmax, worst);
    // The field's box is wider than the cloud's grid, which cuts the smoothing's tails off at its faces: it holds more
    EXPECT_GT(mcpu, 0.0);
    EXPECT_GE(mgpu, 0.99 * mcpu);
    EXPECT_LT(mgpu, 1.15 * mcpu);
    EXPECT_LT(worst, 0.1 * cmax);

    md_gpu_free(s, rb.gpu);
    md_point_cloud_field_destroy(f);
    md_point_cloud_gpu_destroy(pg);
    free(cpu);
    md_vial_eval_free(ev);
    md_vial_program_free(prog);
    md_arena_allocator_destroy(arena);
    md_gpu_device_destroy(dev);
}
