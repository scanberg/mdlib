// md_benchmark coords: the kernels that read or write a state's coordinates, on a large system: what the coordinate
// layout of md_system_state_t costs or saves. MB/s is of the coordinates read and written.
//
//   md_benchmark coords [--only com,hbonds,..]

#include "bench.h"

#include <md_gro.h>
#include <md_io.h>
#include <md_pdb.h>
#include <md_trr.h>
#include <md_system.h>
#include <md_run.h>
#include <md_infer.h>
#include <core/md_geom.h>
#include <core/md_sort.h>
#include <md_dssp.h>
#include <md_hbond.h>
#include <md_script.h>
#include <core/md_arena_allocator.h>
#include <core/md_bitset.h>
#include <core/md_vec_math.h>

#include <stdio.h>

// A second state, every atom moved a little, some across the cell boundary
static void jitter(md_system_state_t* dst, const md_system_state_t* src, float amount) {
    md_system_state_copy(dst, src);
    for (size_t i = 0; i < src->num_atoms; ++i) {
        const float s = (float)((i * 2654435761u) % 1000) / 1000.0f - 0.5f;
        dst->xyz[i].x += amount * s;
        dst->xyz[i].y -= amount * s;
        dst->xyz[i].z += amount * 0.5f * s;
    }
}

static void run_kernels(bench_t* b, const md_system_state_t* st, md_allocator_i* arena) {
    const size_t n = st->num_atoms;
    const float* xyz = (const float*)st->xyz;
    const size_t bytes = n * sizeof(md_float3_t);

    // Every other atom, weighted: the kernels of an index and weights (a selection's center of mass)
    const size_t num_sel = n / 2;
    int32_t* sel = md_alloc(arena, num_sel * sizeof(int32_t));
    float*   w   = md_alloc(arena, n * sizeof(float));
    for (size_t i = 0; i < num_sel; ++i) sel[i] = (int32_t)(2 * i);
    for (size_t i = 0; i < n; ++i) w[i] = 1.0f + (float)(i % 3);

    const struct { const char* name; const int32_t* idx; const float* w; size_t count, bytes; const md_unitcell_t* cell; } coms[] = {
        { "com_pbc",             NULL, NULL, n,       bytes,        &st->unitcell },
        { "com_nopbc",           NULL, NULL, n,       bytes,        NULL },
        { "com_pbc_selection",   sel,  w,    num_sel, num_sel * 16, &st->unitcell },
        { "com_nopbc_selection", sel,  w,    num_sel, num_sel * 16, NULL },
    };
    for (size_t i = 0; i < MD_COUNTOF(coms); ++i) {
        while (bench_next(b, coms[i].name, coms[i].bytes)) {
            bench_start(b);
            const md_float3_t com = md_geom_com(xyz, 0, coms[i].w, 0, coms[i].idx, coms[i].count, coms[i].cell);
            bench_stop(b);
            bench_keep(&com);
        }
    }

    while (bench_next(b, "aabb", bytes)) {
        float mn[3], mx[3];
        bench_start(b);
        md_geom_aabb(mn, mx, xyz, 0, NULL, n);
        bench_stop(b);
        bench_keep(mn);
        bench_keep(mx);
    }

    // Moved anew before every run: a wrapped state has nothing left to wrap
    md_system_state_t moved = { .alloc = arena }, wrapped = { .alloc = arena };
    jitter(&moved, st, 30.0f);
    md_system_state_copy(&wrapped, &moved);
    while (bench_next(b, "pbc_wrap", bytes)) {
        md_memcpy(wrapped.xyz, moved.xyz, bytes);
        bench_start(b);
        md_geom_pbc((float*)wrapped.xyz, 0, NULL, n, &st->unitcell);
        bench_stop(b);
        bench_keep(wrapped.xyz);
    }

    md_system_state_t s[3] = { { .alloc = arena }, { .alloc = arena }, { .alloc = arena } }, out = { .alloc = arena };
    for (int i = 0; i < 3; ++i) jitter(&s[i], st, 1.0f + (float)i);
    md_system_state_init(&out, n);
    const md_float3_t* frames[4] = { st->xyz, s[0].xyz, s[1].xyz, s[2].xyz };
    while (bench_next(b, "interpolate_linear", bytes * 3)) {
        bench_start(b);
        md_geom_interpolate_linear(out.xyz, frames, n, &st->unitcell, 0.3f);
        bench_stop(b);
        bench_keep(out.xyz);
    }
    float weights[4];
    md_geom_cubic_spline_weights(weights, 0.3f, 1.0f);
    while (bench_next(b, "interpolate_cubic", bytes * 5)) {
        bench_start(b);
        md_geom_interpolate_cubic_weighted(out.xyz, frames, n, &st->unitcell, weights);
        bench_stop(b);
        bench_keep(out.xyz);
    }

    md_float4_t* xyzw[2] = { md_alloc(arena, n * sizeof(md_float4_t)), md_alloc(arena, n * sizeof(md_float4_t)) };
    for (size_t i = 0; i < n; ++i) {
        xyzw[0][i] = md_float4_from_float3(st->xyz[i], 1.0f);
        xyzw[1][i] = md_float4_from_float3(s[0].xyz[i], 1.0f);
    }
    const md_float4_t* const cxyzw[2] = { xyzw[0], xyzw[1] };
    while (bench_next(b, "rmsd", n * 16 * 2)) {
        bench_start(b);
        const md_float3_t com[2] = {
            md_geom_com(xyz, 0, NULL, 0, NULL, n, NULL),
            md_geom_com((const float*)s[0].xyz, 0, NULL, 0, NULL, n, NULL),
        };
        const double r = md_geom_rmsd(cxyzw, NULL, n, com);
        bench_stop(b);
        bench_keep(&r);
    }

    uint32_t* order = md_alloc(arena, n * sizeof(uint32_t));
    while (bench_next(b, "sort_spatial", 0)) {
        bench_start(b);
        md_sort_spatial(order, xyz, sizeof(md_float3_t), n);
        bench_stop(b);
        bench_keep(order);
    }
}

// Hydrogen bonds of one frame: the query is prepared once, the evaluation is what a frame costs. A selection is the
// bonds within the first 40 residues, a small part of the system.
static void run_hbonds(bench_t* b, const char* name, const md_system_t* sys, const md_system_state_t* st, md_hbond_preset_t preset, bool selection, md_allocator_i* arena) {
    if (!bench_want(b, name)) return;
    md_hbond_params_t params = md_hbond_params_preset(preset);
    md_bitmask_t few_mask = md_bitmask_create(0, (uint32_t)sys->atom.count, arena);
    for (size_t c = 0; c < MD_MIN(sys->residue.count, 40); ++c) {
        const md_urange_t r = md_system_residue_atom_range(sys, c);
        md_bitmask_set_range(&few_mask, r.beg, r.end);
    }
    const md_bitset_t few = md_bitmask_view(&few_mask);
    md_hbond_desc_t desc = { .params = &params, .set_a = selection ? &few : NULL };
    md_hbond_query_t q;
    if (!md_hbond_query_init(&q, &desc, sys, arena)) {
        bench_error(b, "%s: the query could not be made", name);
        return;
    }
    md_allocator_i* out = md_vm_arena_create(MD_GIGABYTES(1));
    while (bench_next(b, name, 0)) {
        md_hbond_set_t set;
        md_vm_arena_reset(out);
        bench_start(b);
        md_hbond_query_eval(&set, &q, st, out);
        bench_stop(b);
        bench_keep(&set);
    }
    md_vm_arena_destroy(out);
}

static void run_backbone(bench_t* b, md_allocator_i* arena) {
    if (!bench_want(b, "protein_backbone")) return;
    md_system_t sys = { .alloc = arena };
    md_system_state_t st = { .alloc = arena };
    if (!md_pdb_system_init_from_file(&sys, &st, bench_data(b, "tubulin-A-B.pdb"), NULL) || !md_system_infer(&sys, &st, NULL)) {
        bench_error(b, "protein_backbone: tubulin-A-B.pdb could not be loaded");
        return;
    }
    const size_t n = sys.protein_backbone.segment.count;
    md_secondary_structure_t* ss = md_alloc(arena, n * sizeof(md_secondary_structure_t));
    md_backbone_angles_t* angles = md_alloc(arena, n * sizeof(md_backbone_angles_t));
    while (bench_next(b, "protein_backbone", 0)) {
        bench_start(b);
        md_dssp_compute(ss, n, st.xyz, &st.unitcell, &sys.protein_backbone);
        md_backbone_angles_compute(angles, n, st.xyz, &st.unitcell, &sys.protein_backbone);
        bench_stop(b);
        bench_keep(ss);
        bench_keep(angles);
    }
}

// A run (TRR, uncompressed, so decoding is a small part of it): its frames extracted one after another, and a script
// evaluated over them, which is the extraction and the kernels behind the properties
static void run_trajectory(bench_t* b, md_allocator_i* arena) {
    if (!bench_want(b, "extract_trr") && !bench_want(b, "script_eval_trr")) return;
    md_system_t sys = { .alloc = arena };
    md_system_state_t st = { .alloc = arena };
    const md_str_t run = MD_STR_LIT("run/t");
    if (!md_gro_system_init_from_file(&sys, &st, bench_data(b, "tryptophan-md.gro"), NULL) || !md_system_infer(&sys, &st, NULL) ||
        !md_trr_system_publish_run(&sys, bench_data(b, "tryptophan-md.trr"), run, &(md_load_desc_t){ .flags = MD_LOAD_FLAG_DISABLE_CACHE_WRITE })) {
        bench_error(b, "tryptophan-md.gro and .trr could not be loaded");
        return;
    }
    const md_attribute_t* time = md_attributes_find(&sys.attributes, MD_STR_LIT("run/t/time"));
    const uint32_t num_frames = time ? (uint32_t)time->format.shape[0] : 0;

    const md_str_t paths[] = { MD_STR_INIT("atom/position"), MD_STR_INIT("unitcell") };
    md_system_extract_t* ex = md_system_extract_begin(&sys, run, paths, 2, md_get_heap_allocator());
    while (bench_next(b, "extract_trr", 0)) {
        bench_start(b);
        for (uint32_t f = 0; f < num_frames; ++f) md_system_extract_frame(ex, f, &st);
        bench_stop(b);
        bench_keep(st.xyz);
    }
    md_system_extract_end(ex);

    md_script_ir_t* ir = md_script_ir_create(arena);
    const md_str_t src = MD_STR_LIT(
        "c = com(all);\n"
        "d = distance(com(residue(1)), com(all));\n"
        "g = rdf(element('C'), element('O'), 8.0);\n"
        "r = rmsd(all);\n");
    if (!md_script_ir_compile_from_source(ir, src, &sys, NULL)) {
        bench_error(b, "script_eval_trr: the script did not compile");
        return;
    }
    md_script_eval_t* eval = md_script_eval_create(num_frames, ir, arena);
    while (bench_next(b, "script_eval_trr", 0)) {
        md_script_eval_clear_data(eval);    // the frames it holds are not evaluated again
        bench_start(b);
        const bool ok = md_script_eval_frame_range(eval, ir, &sys, run, 0, num_frames);
        bench_stop(b);
        if (!ok) bench_error(b, "script_eval_trr: the evaluation failed");
    }
    md_script_eval_free(eval);
}

void bench_coords(bench_t* b) {
    if (!bench_begin(b)) return;
    md_allocator_i* arena = md_vm_arena_create(MD_GIGABYTES(8));
    md_system_t sys = { .alloc = arena };
    md_system_state_t st = { .alloc = arena };
    if (!md_gro_system_init_from_file(&sys, &st, bench_data(b, "centered.gro"), NULL) || !md_system_infer(&sys, &st, NULL)) {
        bench_error(b, "centered.gro could not be loaded");
    } else {
        printf("centered.gro: %zu atoms\n", sys.atom.count);
        run_kernels(b, &st, arena);
        run_hbonds(b, "hbonds_realistic",           &sys, &st, MD_HBOND_PRESET_REALISTIC, false, arena);
        run_hbonds(b, "hbonds_gromacs",             &sys, &st, MD_HBOND_PRESET_GROMACS,   false, arena);
        run_hbonds(b, "hbonds_realistic_selection", &sys, &st, MD_HBOND_PRESET_REALISTIC, true,  arena);
        run_backbone(b, arena);
        run_trajectory(b, arena);
    }
    md_vm_arena_destroy(arena);
}
