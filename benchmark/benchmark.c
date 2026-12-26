// md_benchmark <name> [options] [file ...]     runs a benchmark
// md_benchmark <name> --help                   its options
// md_benchmark                                 the benchmarks
// md_benchmark devices                         the GPUs --device chooses from
//
// How to write one: bench.h.

#include "bench.h"

#include <stdio.h>
#include <string.h>

#if MD_ENABLE_GPU
#define GPU_ONLY(fn) fn
#else
#define GPU_ONLY(fn) NULL
#endif

void bench_allocator(bench_t* b);
void bench_coords(bench_t* b);
void bench_esp(bench_t* b);
void bench_gto(bench_t* b);
void bench_infer(bench_t* b);
void bench_iso(bench_t* b);
void bench_load(bench_t* b);
void bench_parse(bench_t* b);
void bench_point_cloud(bench_t* b);
void bench_spatial(bench_t* b);
void bench_topo(bench_t* b);
void bench_vial(bench_t* b);
void bench_xtc(bench_t* b);

static const struct {
    const char* name;
    const char* what;
    void      (*fn)(bench_t*);  // NULL: not in this build
} benchmarks[] = {
    { "load",        "structure files into a system, over threads",                        bench_load },
    { "infer",       "the topology of a system (md_system_infer), over threads",           bench_infer },
    { "parse",       "numbers and lines of text",                                          bench_parse },
    { "xtc",         "decoding XTC trajectories, against xdrfile",                         bench_xtc },
    { "coords",      "what reads or writes the coordinates of a state, on a large system", bench_coords },
    { "spatial",     "md_spatial_acc: building it, and its queries",                       bench_spatial },
    { "point_cloud", "a point cloud deposited and smoothed on the GPU",                    GPU_ONLY(bench_point_cloud) },
    { "vial",        "VIAL scripts, against the same in v1",                               bench_vial },
    { "allocator",   "the heap allocator",                                                 bench_allocator },
    { "gto",         "densities, an orbital, ELF and LOL on a grid, on the GPU and the CPU", bench_gto },
    { "esp",         "the electrostatic potential of a density (md_gto_int)",              bench_esp },
    { "iso",         "isosurfaces of a density, ELF, LOL and orbitals on the GPU",         GPU_ONLY(bench_iso) },
    { "topo",        "critical points of a density (md_topo), on the CPU and the GPU",     bench_topo },
};

static int print_devices(void) {
#if MD_ENABLE_GPU
    static const char* type_name[] = { "other", "discrete", "integrated", "virtual", "cpu" };
    static md_gpu_adapter_info_t adapters[16];
    const uint32_t n = md_gpu_enumerate_adapters(adapters, MD_COUNTOF(adapters));
    if (n == 0) printf("no GPU adapters (%s)\n", md_gpu_last_error() ? md_gpu_last_error() : "none found");
    for (uint32_t i = 0; i < n && i < MD_COUNTOF(adapters); ++i) {
        const md_gpu_adapter_info_t* a = &adapters[i];
        printf("%u: %s (0x%04X:0x%04X, %s)%s%s\n", i, a->name, a->vendor_id, a->device_id,
               (size_t)a->type < MD_COUNTOF(type_name) ? type_name[a->type] : "?", a->usable ? "" : ", not usable: ", a->usable ? "" : a->missing);
    }
    return n ? 0 : 1;
#else
    printf("no GPU support in this build (MD_ENABLE_GPU=OFF)\n");
    return 1;
#endif
}

int main(int argc, char** argv) {
    if (argc > 1 && !strcmp(argv[1], "devices")) return print_devices();
    for (size_t i = 0; argc > 1 && i < MD_COUNTOF(benchmarks); ++i) {
        if (strcmp(argv[1], benchmarks[i].name) != 0) continue;
        if (!benchmarks[i].fn) {
            fprintf(stderr, "error: %s needs a build with MD_ENABLE_GPU=ON\n", argv[1]);
            return 1;
        }
        return bench_run(benchmarks[i].name, benchmarks[i].fn, argc - 1, argv + 1);
    }
    const bool asked = argc == 1 || !strcmp(argv[1], "--help") || !strcmp(argv[1], "-h");
    FILE* out = asked ? stdout : stderr;
    if (!asked) fprintf(out, "error: %s: no such benchmark\n\n", argv[1]);
    fprintf(out, "md_benchmark <name> [options] [file ...]      (<name> --help: its options)\n\n");
    for (size_t i = 0; i < MD_COUNTOF(benchmarks); ++i) {
        fprintf(out, "  %-12s %s%s\n", benchmarks[i].name, benchmarks[i].what, benchmarks[i].fn ? "" : " (needs MD_ENABLE_GPU=ON)");
    }
    fprintf(out, "\n  %-12s the GPUs --device chooses from\n", "devices");
    return asked ? 0 : 1;
}
