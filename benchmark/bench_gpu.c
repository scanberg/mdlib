/* md_gpu_bench: what md_gpu's ways of reaching data cost on this GPU, kernel against kernel (shaders/bench_gpu.slang).

   md_gpu_bench consts [--res WxH] [--reps N]
     A full screen of kernels reading a matrix through a pointer (as md_render's ViewData), from the argument struct
     (md_compose's Args) or from push constants, and depths from a buffer or a texture: GPU ms per launch (each
     launch timed by md_gpu_stream_profile), median of N. The push constants need a hack of md_gpu_vulkan.c (a range of
     256 bytes, the matrices pushed after the root: md_vk_bench_push) and MD_GPU_BENCH_PUSH defined; md_gpu pushes the
     root alone, and without them the *_push kernels read zeros.

   md_gpu_bench images [--res WxH] [--reps N]
     A full screen stored, loaded and copied from compute, by format and usage: what md_gpu's image flags (concurrent
     sharing, STORAGE with RENDER_TARGET, the GENERAL layout) cost compute's access. MD_VK_BENCH_EXCLUSIVE set: with
     exclusive sharing, where md_gpu_vulkan.c's md_vk_set_sharing is made to read it. */

#include <core/md_gpu.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "bench_gpu_shaders.inl"

#ifdef MD_GPU_BENCH_PUSH
extern uint8_t  md_vk_bench_push[256];
extern uint32_t md_vk_bench_push_size;
#endif

typedef struct { float m[4][4]; } mat4_t;

typedef struct args_t {
    float    m[4][4];
    uint64_t mats;
    uint64_t depth;
    uint64_t out;
    md_gpu_sampled_tex_t tex;
    uint32_t width, height, steps, _pad;
} args_t;

static int cmp_f(const void* a, const void* b) {
    const double x = *(const double*)a, y = *(const double*)b;
    return x < y ? -1 : x > y;
}

static int run_consts(int argc, char** argv) {
    uint32_t W = 2248, H = 1152, reps = 50, steps = 32;
    for (int i = 0; i < argc; ++i) {
        if (!strcmp(argv[i], "--res") && i + 1 < argc) sscanf(argv[++i], "%ux%u", &W, &H);
        else if (!strcmp(argv[i], "--reps") && i + 1 < argc) reps = (uint32_t)atoi(argv[++i]);
    }
    md_gpu_device_desc_t dd = {0};
    dd.label = "md_gpu_bench";
    md_gpu_device_t dev = md_gpu_device_create(&dd);
    if (!dev) { fprintf(stderr, "no GPU device: %s\n", md_gpu_last_error()); return 1; }
    md_gpu_device_info_t info;
    md_gpu_device_info(dev, &info);
    md_gpu_stream_t s = md_gpu_stream_default(dev, MD_GPU_STREAM_COMPUTE);

    const size_t n = (size_t)W * H;
    float* host = (float*)malloc(n * sizeof(float));
    for (size_t i = 0; i < n; ++i) host[i] = 0.1f + 0.8f * (float)((i * 2654435761u) % 1000u) / 1000.0f;
    md_gpu_addr_t depth = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, n * 4).gpu;
    md_gpu_addr_t out   = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, n * 4).gpu;
    md_gpu_addr_t mats  = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, 8 * 16).gpu;
    md_gpu_upload(s, depth, host, n * 4);
    md_gpu_texture_desc_t td = { .type = MD_GPU_TEX_2D, .format = MD_GPU_FORMAT_R32_FLOAT, .usage = MD_GPU_TEX_SAMPLED,
                                 .width = W, .height = H, .label = "bench depth" };
    md_gpu_texture_t tex = md_gpu_texture_create(s, &td);
    md_gpu_tex_region_t rg = { .extent = { W, H, 1 } };
    if (!depth || !out || !mats || !tex || !md_gpu_upload_texture(s, tex, &rg, host, n * 4)) {
        fprintf(stderr, "setup failed: %s\n", md_gpu_last_error());
        return 1;
    }
    mat4_t m2[2];
    for (int k = 0; k < 2; ++k)
        for (int c = 0; c < 4; ++c)
            for (int r = 0; r < 4; ++r) m2[k].m[c][r] = (c == r ? 1.0f + 0.1f * (float)k : 0.0f) + 0.01f * (float)(c * 4 + r);
    md_gpu_upload(s, mats, m2, sizeof(m2));

    args_t a = {0};
    memcpy(a.m, m2[0].m, sizeof(a.m));
    a.mats = mats; a.depth = depth; a.out = out; a.tex = md_gpu_texture_sampled(tex);
    a.width = W; a.height = H; a.steps = steps;
#ifdef MD_GPU_BENCH_PUSH
    memcpy(md_vk_bench_push + 16, m2, sizeof(m2));
    md_vk_bench_push_size = sizeof(m2);
#endif

#define K(entry) { #entry, md_shader_bench_gpu_##entry##_kernel() }
    struct { const char* name; md_gpu_kernel_desc_t d; } ks[] = {
        K(heavy_ptr_buf), K(heavy_args_buf), K(heavy_push_buf), K(heavy_ptr_tex), K(heavy_push_tex),
        K(light_ptr), K(light_args), K(light_push), K(light_none),
    };
#undef K
    const int nk = (int)(sizeof(ks) / sizeof(ks[0]));
    printf("device: %s (%s)\n%ux%u, %u steps in heavy_*, GPU ms per launch (median of %u; min)\n", info.name, info.driver, W, H, steps, reps);
    md_gpu_stream_profile(s, true);
    md_gpu_timing_t* t = (md_gpu_timing_t*)malloc(sizeof(md_gpu_timing_t) * 4096);
    double* ms = (double*)malloc(sizeof(double) * reps);
    for (int k = 0; k < nk; ++k) {
        md_gpu_kernel_t kern = md_gpu_kernel_create(dev, &ks[k].d);
        if (!kern) { fprintf(stderr, "%s: %s\n", ks[k].name, md_gpu_last_error()); continue; }
        md_gpu_kernel_info_t ki;
        md_gpu_kernel_info(kern, &ki);
        const md_gpu_grid_t g = md_gpu_grid_for(kern, W, H, 1);
        for (uint32_t w = 0; w < 5; ++w) md_gpu_launch(s, kern, g, &a, sizeof(a));      /* warm */
        md_gpu_stream_sync(s);
        while (md_gpu_stream_profile_take(s, t, 4096)) {}
        for (uint32_t r = 0; r < reps; ++r) md_gpu_launch(s, kern, g, &a, sizeof(a));
        md_gpu_stream_sync(s);
        uint32_t got = 0;
        size_t m;
        while ((m = md_gpu_stream_profile_take(s, t, 4096)) > 0) {
            for (size_t i = 0; i < m; ++i) {
                if (strstr(t[i].name, ks[k].name) && got < reps) ms[got++] = t[i].seconds * 1e3;
            }
        }
        qsort(ms, got, sizeof(double), cmp_f);
        if (got) printf("  %-16s %7.3f  %7.3f\n", ks[k].name, ms[got / 2], ms[0]);
        else     printf("  %-16s (no timings)\n", ks[k].name);
        md_gpu_kernel_destroy(kern);
    }
    free(t); free(ms); free(host);
    md_gpu_texture_destroy(tex);
    md_gpu_device_destroy(dev);
    return 0;
}

typedef struct img_args_t {
    md_gpu_storage_tex_t dst;
    md_gpu_sampled_tex_t src;
    uint64_t out;
    uint32_t width, height, _p0, _p1;
} img_args_t;

/* The GPU ms of `reps` launches of k (median), each timed by the stream's profile */
static double time_kernel(md_gpu_stream_t s, md_gpu_kernel_t k, const char* name, md_gpu_grid_t g, const void* a, size_t size,
                          uint32_t reps, md_gpu_timing_t* t, double* ms) {
    for (uint32_t w = 0; w < 3; ++w) md_gpu_launch(s, k, g, a, size);
    md_gpu_stream_sync(s);
    while (md_gpu_stream_profile_take(s, t, 4096)) {}
    for (uint32_t r = 0; r < reps; ++r) md_gpu_launch(s, k, g, a, size);
    md_gpu_stream_sync(s);
    uint32_t got = 0;
    size_t m;
    while ((m = md_gpu_stream_profile_take(s, t, 4096)) > 0)
        for (size_t i = 0; i < m; ++i) if (strstr(t[i].name, name) && got < reps) ms[got++] = t[i].seconds * 1e3;
    qsort(ms, got, sizeof(double), cmp_f);
    return got ? ms[got / 2] : -1.0;
}

static int run_images(int argc, char** argv) {
    uint32_t W = 2248, H = 1152, reps = 50;
    for (int i = 0; i < argc; ++i) {
        if (!strcmp(argv[i], "--res") && i + 1 < argc) sscanf(argv[++i], "%ux%u", &W, &H);
        else if (!strcmp(argv[i], "--reps") && i + 1 < argc) reps = (uint32_t)atoi(argv[++i]);
    }
    md_gpu_device_desc_t dd = {0};
    dd.label = "md_gpu_bench";
    md_gpu_device_t dev = md_gpu_device_create(&dd);
    if (!dev) { fprintf(stderr, "no GPU device: %s\n", md_gpu_last_error()); return 1; }
    md_gpu_device_info_t info;
    md_gpu_device_info(dev, &info);
    md_gpu_stream_t s = md_gpu_stream_default(dev, MD_GPU_STREAM_GRAPHICS);
    md_gpu_kernel_desc_t d;
    d = md_shader_bench_gpu_img_store_kernel(); md_gpu_kernel_t ks = md_gpu_kernel_create(dev, &d);
    d = md_shader_bench_gpu_img_load_kernel();  md_gpu_kernel_t kl = md_gpu_kernel_create(dev, &d);
    d = md_shader_bench_gpu_img_copy_kernel();  md_gpu_kernel_t kc = md_gpu_kernel_create(dev, &d);
    md_gpu_addr_t out = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, 256).gpu;
    if (!ks || !kl || !kc || !out) { fprintf(stderr, "setup failed: %s\n", md_gpu_last_error()); return 1; }
    printf("device: %s (%s), sharing %s\n%ux%u, GPU ms per launch (median of %u): store, load, copy (load one, store another)\n",
           info.name, info.driver, getenv("MD_VK_BENCH_EXCLUSIVE") ? "EXCLUSIVE (MD_VK_BENCH_EXCLUSIVE)" : "as md_gpu makes it", W, H, reps);
    md_gpu_stream_profile(s, true);
    md_gpu_timing_t* t = (md_gpu_timing_t*)malloc(sizeof(md_gpu_timing_t) * 4096);
    double* ms = (double*)malloc(sizeof(double) * reps);
    const struct { md_gpu_format_t f; const char* n; } fmts[] = { { MD_GPU_FORMAT_RGBA8_UNORM, "RGBA8_UNORM" }, { MD_GPU_FORMAT_RGBA16_FLOAT, "RGBA16_FLOAT" } };
    const struct { md_gpu_tex_usage_t u; const char* n; } uses[] = {
        { MD_GPU_TEX_STORAGE | MD_GPU_TEX_SAMPLED, "STORAGE|SAMPLED" },
        { MD_GPU_TEX_STORAGE | MD_GPU_TEX_SAMPLED | MD_GPU_TEX_RENDER_TARGET, "STORAGE|SAMPLED|RT" },
    };
    for (size_t fi = 0; fi < sizeof(fmts) / sizeof(fmts[0]); ++fi) {
        for (size_t ui = 0; ui < sizeof(uses) / sizeof(uses[0]); ++ui) {
            md_gpu_texture_desc_t td = { .type = MD_GPU_TEX_2D, .format = fmts[fi].f, .usage = uses[ui].u, .width = W, .height = H, .label = "bench image" };
            md_gpu_texture_t a = md_gpu_texture_create(s, &td), b = md_gpu_texture_create(s, &td);
            if (!a || !b) { printf("  %-12s %-20s (cannot: %s)\n", fmts[fi].n, uses[ui].n, md_gpu_last_error()); continue; }
            img_args_t ia = { md_gpu_texture_storage(a, 0), md_gpu_texture_sampled(b), out, W, H, 0, 0 };
            const md_gpu_grid_t g = md_gpu_grid_for(ks, W, H, 1);
            const double t_store = time_kernel(s, ks, "img_store", g, &ia, sizeof(ia), reps, t, ms);
            img_args_t fill = { md_gpu_texture_storage(b, 0), md_gpu_texture_sampled(a), out, W, H, 0, 0 };
            md_gpu_launch(s, ks, g, &fill, sizeof(fill));
            const double t_load = time_kernel(s, kl, "img_load", g, &ia, sizeof(ia), reps, t, ms);
            const double t_copy = time_kernel(s, kc, "img_copy", g, &ia, sizeof(ia), reps, t, ms);
            printf("  %-12s %-20s %7.3f %7.3f %7.3f\n", fmts[fi].n, uses[ui].n, t_store, t_load, t_copy);
            md_gpu_texture_destroy(a);
            md_gpu_texture_destroy(b);
        }
    }
    free(t); free(ms);
    md_gpu_device_destroy(dev);
    return 0;
}

int main(int argc, char** argv) {
    if (argc >= 2 && !strcmp(argv[1], "consts")) return run_consts(argc - 2, argv + 2);
    if (argc >= 2 && !strcmp(argv[1], "images")) return run_images(argc - 2, argv + 2);
    fprintf(stderr, "usage:\n  md_gpu_bench consts [--res WxH] [--reps N]\n");
    return 1;
}
