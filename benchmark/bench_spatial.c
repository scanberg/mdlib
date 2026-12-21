// md_benchmark spatial: md_spatial_acc, on structures and on uniform random points.
//
//   md_benchmark spatial [--only catalyst,uniform,..] [file ...]
//
// The table, per system and cutoff: building with the cell extent estimated from the occupancy and with the cutoff as
// the cell extent, and an internal and an external (within-like, 50 points) query on each; best times. Both must find
// the same pairs. Then, on each structure, what a query of every atom against every other costs as an external one, and
// as the internal one it should be, building included.

#include "bench.h"

#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_os.h>
#include <core/md_spatial_acc.h>
#include <md_system.h>

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static void count_pairs(const uint32_t* i, const uint32_t* j, const float* d2, size_t n, void* user) {
    (void)i; (void)j; (void)d2;
    *(size_t*)user += n;
}

static void print_heading(void) {
    printf("%-22s %7s %6s | %-39s | %s\n", "", "", "", "cells by the occupancy (ms)", "cells of the cutoff (ms)");
    printf("%-22s %7s %6s | %6s %10s %10s %10s | %6s %10s %10s %10s\n", "system", "points", "cutoff",
           "cell", "build", "internal", "external", "cell", "build", "internal", "external");
}

static void run_table(bench_t* b, const char* name, const md_float3_t* xyz, size_t n, const md_unitcell_t* cell, double cutoff) {
    const size_t ne = MD_MIN(n, 50);
    double cell_ext[2] = {0, 0};
    size_t pairs[2] = {0, 0};
    printf("%-22s %7zu %6.1f", name, n, cutoff);
    for (int mode = 0; mode < 2; ++mode) {
        bench_times_t build = {0}, internal = {0}, external = {0};
        for (int r = -1; r < b->reps; ++r) {
            md_spatial_acc_t acc = { .alloc = md_get_heap_allocator() };
            size_t np = 0, nx = 0;
            const md_tick_t t0 = md_tick_now();
            md_spatial_acc_init(&acc, &(md_spatial_acc_desc_t){ .xyz = (const float*)xyz, .stride = sizeof(md_float3_t), .count = n, .cutoff = cutoff, .unitcell = cell, .cell_ext = mode ? cutoff : 0.0 });
            const md_tick_t t1 = md_tick_now();
            md_spatial_acc_for_each_internal_pair_within_cutoff(&acc, cutoff, count_pairs, &np);
            const md_tick_t t2 = md_tick_now();
            md_spatial_acc_for_each_external_vs_internal_pair_within_cutoff(&acc, (const float*)(xyz + n / 2 - ne / 2), sizeof(md_float3_t), NULL, ne, cutoff, count_pairs, &nx, 0);
            const md_tick_t t3 = md_tick_now();
            bench_keep(&nx);
            if (r >= 0) {
                bench_add(b, &build,    md_tick_to_milliseconds(t1 - t0));
                bench_add(b, &internal, md_tick_to_milliseconds(t2 - t1));
                bench_add(b, &external, md_tick_to_milliseconds(t3 - t2));
            }
            cell_ext[mode] = md_spatial_acc_cell_ext(&acc);
            pairs[mode] = np;
            md_spatial_acc_free(&acc);
        }
        printf(" | %6.2f %10.3f %10.3f %10.3f", cell_ext[mode], bench_best(&build), bench_best(&internal), bench_best(&external));
    }
    printf("\n");
    if (pairs[0] != pairs[1]) bench_error(b, "%s: the two find %zu and %zu pairs", name, pairs[0], pairs[1]);
}

static bool load(bench_t* b, const bench_file_t* f, md_system_t* sys, md_system_state_t* st, md_allocator_i* arena) {
    *sys = (md_system_t){ .alloc = arena };
    *st  = (md_system_state_t){ .alloc = arena };
    if (bench_load_system(sys, st, f->path, NULL)) return true;
    bench_error(b, "%s: could not be loaded", f->name);
    return false;
}

void bench_spatial(bench_t* b) {
    static const char* defaults[] = { "catalyst.gro", "tryptophan-md.gro", "water.gro", "nucl-dna.gro", "inside-md-pullout.gro", "centered.gro" };
    bench_opt_files(b, "", defaults, MD_COUNTOF(defaults));
    if (!bench_begin(b)) return;

    print_heading();
    for (int f = 0; f < b->num_files; ++f) {
        if (!bench_want(b, b->files[f].name)) continue;
        md_allocator_i* arena = md_vm_arena_create(MD_GIGABYTES(4));
        md_system_t sys;
        md_system_state_t st;
        if (load(b, &b->files[f], &sys, &st, arena)) {
            // The box as its extent (its diagonal, in Angstrom)
            float A[3][3];
            md_unitcell_A_extract_float(A, &st.unitcell);
            const md_unitcell_t cell = md_unitcell_from_extent(A[0][0], A[1][1], A[2][2]);
            run_table(b, b->files[f].name, st.xyz, sys.atom.count, &cell, 5.0);
            run_table(b, b->files[f].name, st.xyz, sys.atom.count, &cell, 10.0);
        }
        md_vm_arena_destroy(arena);
    }
    // Uniform random, dense and sparse
    static const size_t sizes[] = {1000, 4000, 16000, 64000};
    static const struct { const char* name; double density; } uniform[] = { {"uniform 0.1/A3", 0.1}, {"uniform 0.001/A3", 0.001} };
    srand(1);
    for (size_t d = 0; d < MD_COUNTOF(uniform); ++d) {
        if (!bench_want(b, uniform[d].name)) continue;
        for (size_t s = 0; s < MD_COUNTOF(sizes); ++s) {
            const size_t n = sizes[s];
            const double L = cbrt((double)n / uniform[d].density);
            md_float3_t* xyz = md_alloc(md_get_heap_allocator(), n * sizeof(md_float3_t));
            for (size_t i = 0; i < n; ++i) for (int k = 0; k < 3; ++k) xyz[i].elem[k] = (float)(L * rand() / RAND_MAX);
            const md_unitcell_t cell = md_unitcell_from_extent(L, L, L);
            run_table(b, uniform[d].name, xyz, n, &cell, 5.0);
            if (L > 25.0) run_table(b, uniform[d].name, xyz, n, &cell, 10.0);
            md_free(md_get_heap_allocator(), xyz, n * sizeof(md_float3_t));
        }
    }

    for (int f = 0; f < b->num_files; ++f) {
        const bool external = bench_want(b, "external, every atom, 10 A"), internal = bench_want(b, "build and internal, 3 A");
        if (!external && !internal) break;
        md_allocator_i* arena = md_vm_arena_create(MD_GIGABYTES(4));
        md_system_t sys;
        md_system_state_t st;
        if (load(b, &b->files[f], &sys, &st, arena)) {
            printf("\n%s: %zu atoms\n", b->files[f].name, sys.atom.count);
            md_spatial_acc_desc_t desc = { .xyz = (const float*)st.xyz, .stride = sizeof(md_float3_t), .count = sys.atom.count, .cutoff = 10.0, .unitcell = &st.unitcell };
            md_spatial_acc_t acc = { .alloc = arena };
            md_spatial_acc_init(&acc, &desc);
            size_t count = 0;
            while (bench_next(b, "external, every atom, 10 A", 0)) {
                bench_start(b);
                md_spatial_acc_for_each_external_vs_internal_pair_within_cutoff(&acc, desc.xyz, sizeof(md_float3_t), NULL, sys.atom.count, 10.0, count_pairs, &count, 0);
                bench_stop(b);
                bench_keep(&count);
            }
            desc.cutoff = 3.0;
            while (bench_next(b, "build and internal, 3 A", 0)) {
                md_spatial_acc_t tmp = { .alloc = md_get_heap_allocator() };
                bench_start(b);
                md_spatial_acc_init(&tmp, &desc);
                md_spatial_acc_for_each_internal_pair_within_cutoff(&tmp, 3.0, count_pairs, &count);
                bench_stop(b);
                bench_keep(&count);
                md_spatial_acc_free(&tmp);
            }
        }
        md_vm_arena_destroy(arena);
    }
}
