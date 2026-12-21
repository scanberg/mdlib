// md_benchmark esp: the electrostatic potential of a file's total density and nuclei (md_gto_int.h).
//
//   md_benchmark esp [--h bohr] [--margin bohr] [--threshold x] [--only charges,cpu,gpu] [file ...]
//
// charges          the charge distribution built from the density's tiles, as viamd makes them (cutoff 1e-6, margin 1 bohr)
// potential (cpu)  1024 voxels of the grid's middle: a slice of what a worker thread gets when a surface band is
//                  evaluated on the CPU. Per voxel it is one evaluation of every gaussian.
// potential (gpu)  the whole grid. The default spacing, 0.4 bohr, is what an isodensity surface needs for its colouring
//                  (trilinear error ~1% of the colour range).

#include "bench.h"
#include "bench_qm.h"

#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_grid.h>
#include <core/md_unit.h>
#include <md_gto.h>
#include <md_gto_dmat.h>
#include <md_gto_int.h>

#include <stdio.h>

static void run_file(bench_t* b, const bench_file_t* f, double h, double margin, double threshold) {
    bench_qm_t q;
    if (!bench_qm_load(b, &q, f)) return;
    const md_attribute_t* a = md_attributes_find(&q.sys.attributes, MD_STR_LIT("qm/atom/nuclear_charge"));
    double* z = md_alloc(q.arena, sizeof(double) * q.num_atoms);
    md_gto_dmat_t dm;
    const md_gto_dmat_desc_t dd = { .basis = &q.basis, .atom_xyz = q.xyz, .cutoff = 1.0e-6, .margin = 1.0 };
    const md_gto_int_charges_desc_t desc = {
        .basis = &q.basis, .atom_xyz = q.xyz, .dmat = &dm, .density_scale = -1.0,
        .point_xyz = q.xyz, .point_charge = z, .num_points = q.num_atoms,
        .threshold = threshold,
    };
    md_gto_int_charges_t charges = {0};
    if (!a || md_attribute_extract_f64(z, q.num_atoms, &q.sys.attributes, a, md_attribute_slice_all(), md_unit_none()) != q.num_atoms ||
        !md_gto_dmat_init(&dm, &dd, q.arena) || !md_gto_dmat_build(&dm, q.rows, q.num_ao, 1, q.weight, q.num_occ, NULL) ||
        !md_gto_int_charges_init(&charges, &desc, q.arena)) {
        bench_error(b, "%s: the charge distribution could not be made", f->name);
        bench_qm_free(&q);
        return;
    }

    const md_grid_t grid = bench_qm_grid(&q, h, margin);
    const size_t num_voxels = md_grid_num_points(&grid);
    uint64_t per_voxel = 0;
    printf("%s: %zu atoms, %zu AOs, %u gaussians (", f->name, q.num_atoms, q.num_ao, charges.num_gaussians);
    for (uint32_t L = 0; L <= charges.max_order; ++L) {
        const uint64_t n = charges.order_offset[L + 1] - charges.order_offset[L];
        per_voxel += n * (((L + 1) * (L + 2) * (L + 3) * (L + 4)) / 24 + md_gto_int_num_hermite(L));
        printf("%sL%u: %llu", L ? ", " : "", L, (unsigned long long)n);
    }
    printf(")\n  grid %dx%dx%d (%zu voxels), %.2e recursion steps\n", grid.dim[0], grid.dim[1], grid.dim[2], num_voxels, (double)per_voxel * (double)num_voxels);

    while (bench_next(b, "charges", 0)) {
        md_gto_int_charges_t tmp = {0};
        bench_start(b);
        const bool ok = md_gto_int_charges_init(&tmp, &desc, md_get_heap_allocator());
        bench_stop(b);
        if (!ok) bench_error(b, "charges: the build failed");
        md_gto_int_charges_free(&tmp, md_get_heap_allocator());
    }

    {
        const int len[3] = { MD_MIN(16, grid.dim[0]), MD_MIN(16, grid.dim[1]), MD_MIN(4, grid.dim[2]) };
        const int off[3] = { (grid.dim[0] - len[0]) / 2, (grid.dim[1] - len[1]) / 2, (grid.dim[2] - len[2]) / 2 };
        const float so[3] = { 0.5f, 0.5f, 0.5f };
        float* out = md_alloc(q.arena, sizeof(float) * num_voxels);
        while (bench_next(b, "potential (cpu)", 0)) {
            bench_start(b);
            md_gto_int_potential_grid_sub(out, &grid, so, off, len, &charges);
            bench_stop(b);
            bench_keep(out);
        }
    }

#if MD_ENABLE_GPU
    if (b->gpu && bench_want(b, "potential (gpu)")) {
        md_gto_int_gpu_charges_t gpu_charges = md_gto_int_gpu_charges_create(b->gpu, &charges);
        md_gpu_texture_t tex = md_gpu_texture_create(b->gpu, &(md_gpu_texture_desc_t){
            .type = MD_GPU_TEX_3D, .format = MD_GPU_FORMAT_R32_FLOAT, .usage = MD_GPU_TEX_STORAGE,
            .width = (uint32_t)grid.dim[0], .height = (uint32_t)grid.dim[1], .depth_or_layers = (uint32_t)grid.dim[2],
        });
        const md_gto_int_gpu_potential_desc_t gd = {
            .charges = gpu_charges, .out_tex = tex, .grid = &grid, .sample_offset = {0.5f, 0.5f, 0.5f}, .op = MD_GTO_OP_SET,
        };
        while (bench_next(b, "potential (gpu)", 0)) {
            if (!gpu_charges || !tex) {
                bench_error(b, "potential (gpu): could not be set up");
                continue;
            }
            bench_start(b);
            md_gto_int_gpu_potential_launch(b->gpu, &gd);
            md_gpu_stream_sync(b->gpu);
            bench_stop(b);
        }
        if (tex) md_gpu_texture_destroy(tex);
        if (gpu_charges) md_gto_int_gpu_charges_destroy(b->gpu, gpu_charges);
        md_gpu_stream_sync(b->gpu);
    }
#endif
    printf("\n");
    bench_qm_free(&q);
}

void bench_esp(bench_t* b) {
    static const char* defaults[] = { "mol.h5" };
    const double h         = bench_opt_f64(b, "--h",         0.4,  "the grid's spacing, bohr");
    const double margin    = bench_opt_f64(b, "--margin",    6.0,  "the grid's reach past the atoms, bohr");
    const double threshold = bench_opt_f64(b, "--threshold", 1e-8, "of the charge distribution");
    bench_opt_gpu(b);
    bench_opt_files(b, "vlx/", defaults, MD_COUNTOF(defaults));
    if (!bench_begin(b)) return;
#if MD_ENABLE_GPU
    if (b->gpu) md_gto_int_gpu_initialize(md_gpu_stream_device(b->gpu));
#endif
    for (int i = 0; i < b->num_files; ++i) run_file(b, &b->files[i], h, margin, threshold);
#if MD_ENABLE_GPU
    if (b->gpu) md_gto_int_gpu_shutdown();
#endif
}
