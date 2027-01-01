// md_benchmark vial: VIAL scripts against the same in the v1 language (md_script), on a trajectory.
//
//   md_benchmark vial [--top file] [--traj file] [--threads n] [--pair i] [--only pairs,compile,at]
//
// pairs     per pair of scripts: v1's and v2's compile time and evaluation time over every frame, the fastest of --reps
// compile   what a cache across compiles would save: 100 lines of selections, compiled as on every keystroke
// at        at()'s pre-step, computed at every evaluation since it is not cached: the rmsd of every particle against
//           the first frame, and without at() against itself

#include "bench.h"

#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_os.h>
#include <core/md_str.h>
#include <md_attributes.h>
#include <md_infer.h>
#include <md_io.h>
#include <md_run.h>
#include <md_script.h>
#include <md_system.h>
#include <md_vial.h>

#include <stdio.h>

typedef struct script_pair_t {
    const char* v1;
    const char* v2;
} script_pair_t;

static const script_pair_t script_pairs[] = {
    {"p = distance(1, 2);",                                   "p = distance(particle[0], particle[1])"},
    {"p = distance(com(atom(1:50)), com(atom(51:100)));",     "p = distance(particle[0:50].com, particle[50:100].com)"},
    {"p = angle(1, 2, 3);",                                   "p = angle(particle[0], particle[1], particle[2])"},
    {"p = distance_min(atom(1:50), atom(51:100));",           "p = distance(particle[0:50], particle[50:100], between='closest')"},
    {"p = count(within(5.0, atom(1:50)));",                   "p = count(within(5.0, of=particle[0:50]) and not particle[0:50])"},
    {"p = distance(residue(1), residue(2));",                 "p = distance(residue[0].com, residue[1].com)"},
    // The rest of the comparison corpus (test_vial_compare.c), on what the catalyst has
    {"p = distance(1, 300);",                                 "p = distance(particle[0], particle[299])"},
    {"p = dihedral(5, 7, 9, 15);",                            "p = dihedral(particle[4], particle[6], particle[8], particle[14])"},
    {"p = angle(1, 50, 120);",                                "p = angle(particle[0], particle[49], particle[119])"},
    {"p = distance_max(atom(1:50), atom(51:100));",           "p = distance(particle[0:50], particle[50:100], between='farthest')"},
    {"p = distance_min(atom(1:20), atom(100:130));",          "p = distance(particle[0:20], particle[99:130], between='closest')"},
    {"p = count(within(8.0, atom(1:10)));",                   "p = count(within(8.0, of=particle[0:10]) and not particle[0:10])"},
    {"p = coord_x(atom(10));",                                "p = particle[9].x"},
    {"p = coord_z(com(residue(2)));",                         "p = residue[1].com.z"},
    {"p = angle(residue(1), residue(2), residue(3));",        "p = angle(residue[0].com, residue[1].com, residue[2].com)"},
    {"p = rmsd(atom(1:40));",                                 "x = particle[0:40]\np = rmsd(x, at(x.xyz, frame=0), weights='mass')"},
    {"p = distance_min(atom(1:400), atom(401:1336));",        "p = distance(particle[0:400], particle[400:1336], between='closest')"},
    // The same reductions written as a matrix of every pair, which the compiler computes by a search
    {"p = distance_min(atom(1:400), atom(401:1336));",        "p = min(distance(particle[0:400].xyz[:, None], particle[400:1336].xyz))"},
    {"p = distance_max(atom(1:50), atom(51:100));",           "p = max(distance(particle[0:50].xyz[:, None], particle[50:100].xyz))"},
};

static bool load(md_system_t* sys, md_system_state_t* state, md_str_t top, md_str_t traj) {
    if (!bench_load_system(sys, state, top, NULL)) return false;
    md_system_infer(sys, state, NULL);
    const md_io_format_info_t* f = md_io_format_info(md_io_format_from_file(traj));
    return f->publish_run && f->publish_run(sys, traj, MD_STR_LIT("run"), &(md_load_desc_t){ .flags = MD_LOAD_FLAG_DISABLE_CACHE_WRITE });
}

static bool run_v1(const char* src, const md_system_t* sys, uint32_t num_frames, md_allocator_i* alloc, double* compile_ms, double* eval_ms) {
    md_tick_t t0 = md_tick_now();
    md_script_ir_t* ir = md_script_ir_create(alloc);
    if (!md_script_ir_compile_from_source(ir, md_str_from_cstr(src), sys, NULL)) return false;
    *compile_ms = bench_ms_since(t0);
    t0 = md_tick_now();
    md_script_eval_t* eval = md_script_eval_create(num_frames, ir, alloc);
    const bool ok = eval && md_script_eval_frame_range(eval, ir, sys, MD_STR_LIT("run"), 0, num_frames);
    *eval_ms = bench_ms_since(t0);
    if (eval) md_script_eval_free(eval);
    md_script_ir_free(ir);
    return ok;
}

static bool run_v2(const char* src, const md_system_t* sys, const md_executor_t* ex, md_allocator_i* alloc, double* compile_ms, double* eval_ms) {
    md_tick_t t0 = md_tick_now();
    const md_vial_compile_desc_t desc = {.sys = sys, .run = MD_STR_LIT("run")};
    md_vial_program_t* prog = md_vial_compile(md_str_from_cstr(src), &desc, alloc);
    *compile_ms = bench_ms_since(t0);
    t0 = md_tick_now();
    md_vial_eval_t* eval = md_vial_eval_create(prog, &(md_vial_eval_desc_t){.sys = sys, .run = MD_STR_LIT("run"), .executor = ex}, alloc);
    const bool ok = eval && md_vial_eval_run(eval);
    *eval_ms = bench_ms_since(t0);
    if (eval) md_vial_eval_free(eval);
    md_vial_program_free(prog);
    return ok;
}

static void run_pairs(bench_t* b, const md_system_t* sys, uint32_t num_frames, const md_executor_t* ex, int only) {
    printf("%2s %-72s %11s %11s %11s %11s\n", "", "v2 script", "v1 compile", "v2 compile", "v1 eval", "v2 eval");
    double sum_v1 = 0.0, sum_v2 = 0.0;
    for (int i = 0; i < (int)MD_COUNTOF(script_pairs); ++i) {
        if (only >= 0 && only != i) continue;
        const script_pair_t* p = &script_pairs[i];
        // The script on one line, its lines joined by "; "
        char shown[256];
        size_t w = 0;
        for (const char* c = p->v2; *c && w + 3 < sizeof(shown); ++c) {
            if (*c == '\n') { shown[w++] = ';'; shown[w++] = ' '; }
            else shown[w++] = *c;
        }
        shown[w] = '\0';

        bench_times_t c1 = {0}, c2 = {0}, e1 = {0}, e2 = {0};
        bool ok = true;
        for (int r = 0; r < b->reps && ok; ++r) {
            md_allocator_i* a = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
            double mc1 = 0.0, me1 = 0.0, mc2 = 0.0, me2 = 0.0;
            // Every other rep runs v2 first, so neither gains from running second, in a warm cache
            ok = r % 2 ? run_v2(p->v2, sys, ex, a, &mc2, &me2) && run_v1(p->v1, sys, num_frames, a, &mc1, &me1)
                       : run_v1(p->v1, sys, num_frames, a, &mc1, &me1) && run_v2(p->v2, sys, ex, a, &mc2, &me2);
            if (ok) {
                bench_add(b, &c1, mc1);
                bench_add(b, &c2, mc2);
                bench_add(b, &e1, me1);
                bench_add(b, &e2, me2);
            }
            md_arena_allocator_destroy(a);
        }
        if (!ok) {
            bench_error(b, "pair %d, %s: failed", i, shown);
            continue;
        }
        const double v1 = bench_best(&e1), v2 = bench_best(&e2);
        printf("%2d %-72s %8.3f ms %8.3f ms %8.2f ms %8.2f ms  %5.2fx\n", i, shown, bench_best(&c1), bench_best(&c2), v1, v2, v2 / v1);
        sum_v1 += v1;
        sum_v2 += v2;
    }
    if (only < 0) printf("%2s %-72s %11s %11s %8.2f ms %8.2f ms  %5.2fx\n", "", "every pair", "", "", sum_v1, sum_v2, sum_v2 / sum_v1);
    printf("\n");
}

static void run_compile(bench_t* b, const md_system_t* sys) {
    md_allocator_i* a = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    md_array(char) src = 0;
    const uint32_t num_res = (uint32_t)md_system_residue_count(sys);
    for (uint32_t k = 0; k < 100; ++k) {
        char line[160];
        const uint32_t lo = num_res ? (k * 7) % num_res : 0;
        const int len = k % 2 ? snprintf(line, sizeof(line), "s%u = residue[%u:%u]\n", k, lo, lo + 5)
                              : snprintf(line, sizeof(line), "s%u = particle(element='C') and not particle[%u:%u]\n", k, lo, lo + 20);
        md_array_push_array(src, line, (size_t)len, a);
    }
    const struct { const char* name; md_str_t src; } scripts[] = {
        { "compile 100 selections", { src, md_array_size(src) } },
        { "compile an empty script", MD_STR_INIT("") },
    };
    for (size_t i = 0; i < MD_COUNTOF(scripts); ++i) {
        while (bench_next(b, scripts[i].name, 0)) {
            bench_start(b);
            md_vial_program_t* prog = md_vial_compile(scripts[i].src, &(md_vial_compile_desc_t){.sys = sys}, a);
            bench_stop(b);
            md_vial_program_free(prog);
        }
    }
    md_arena_allocator_destroy(a);
}

static void run_at(bench_t* b, const md_system_t* sys, const md_executor_t* ex) {
    static const struct { const char* name; const char* src; } scripts[] = {
        { "at(frame=0)", "ref = at(particle.xyz, frame=0)\np = rmsd(particle, ref)" },
        { "no at", "p = rmsd(particle, particle.xyz)" },
    };
    for (size_t i = 0; i < MD_COUNTOF(scripts); ++i) {
        while (bench_next(b, scripts[i].name, 0)) {
            md_allocator_i* a = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
            md_vial_program_t* prog = md_vial_compile(md_str_from_cstr(scripts[i].src), &(md_vial_compile_desc_t){.sys = sys, .run = MD_STR_LIT("run")}, a);
            bench_start(b);
            md_vial_eval_t* eval = md_vial_eval_create(prog, &(md_vial_eval_desc_t){.sys = sys, .run = MD_STR_LIT("run"), .executor = ex}, a);
            const bool ok = eval && md_vial_eval_run(eval);
            bench_stop(b);
            if (!ok) bench_error(b, "%s: the evaluation failed", scripts[i].name);
            if (eval) md_vial_eval_free(eval);
            md_vial_program_free(prog);
            md_arena_allocator_destroy(a);
        }
    }
}

void bench_vial(bench_t* b) {
    const char* top   = bench_opt_str(b, "--top",     NULL, "the structure (test_data's catalyst.gro)");
    const char* traj  = bench_opt_str(b, "--traj",    NULL, "its trajectory (test_data's catalyst.xtc)");
    const int threads = bench_opt_int(b, "--threads", 1,    "of v2's evaluation, over the frames; v1 runs on one either way");
    const int pair    = bench_opt_int(b, "--pair",    -1,   "this pair of scripts alone, for a profiler; -1: all");
    if (!bench_begin(b)) return;
    if (pair >= (int)MD_COUNTOF(script_pairs)) {
        bench_error(b, "--pair %d: there are %d", pair, (int)MD_COUNTOF(script_pairs));
        return;
    }

    const md_str_t top_path  = top  ? md_str_from_cstr(top)  : bench_data(b, "catalyst.gro");
    const md_str_t traj_path = traj ? md_str_from_cstr(traj) : bench_data(b, "catalyst.xtc");
    md_allocator_i* arena = md_vm_arena_create(MD_GIGABYTES(4));
    md_system_t sys = {.alloc = arena};
    md_system_state_t state = {.alloc = arena};
    const md_attribute_t* time = load(&sys, &state, top_path, traj_path) ? md_attributes_find(&sys.attributes, MD_STR_LIT("run/time")) : NULL;
    if (time) {
        const uint32_t num_frames = time->format.shape[0];
        const md_executor_t* ex = bench_executor(b, threads);
        printf(MD_STR_FMT ", %zu particles, %zu residues; " MD_STR_FMT ", %u frames; v2 on %u threads\n\n", MD_STR_ARG(top_path),
            sys.atom.count, md_system_residue_count(&sys), MD_STR_ARG(traj_path), num_frames, md_executor_num_threads(ex));
        if (bench_want(b, "pairs")) run_pairs(b, &sys, num_frames, ex, pair);
        if (pair < 0) {
            run_compile(b, &sys);
            run_at(b, &sys, ex);
        }
    } else {
        bench_error(b, MD_STR_FMT " and " MD_STR_FMT " could not be loaded", MD_STR_ARG(top_path), MD_STR_ARG(traj_path));
    }
    md_vm_arena_destroy(arena);
}
