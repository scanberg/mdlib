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
