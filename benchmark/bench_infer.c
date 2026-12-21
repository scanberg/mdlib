// md_benchmark infer: how the topology of a system is inferred, and over threads.
//
//   md_benchmark infer [--threads a,b,c] [--reuse-memory] [--bonds] [--stages] [file ...]
//
//   --reuse-memory   every run into the same memory, reset between runs, so that only the first has pages to fault in:
//                    against a run without it, what the page faults of a run cost
//   --bonds          md_bond_infer alone, not md_system_infer
//   --stages         the time of each step of md_system_infer, the median over the timed runs, per thread count
//                    (mdi_infer_profile). An indented step is a part of the step after it (those of the bonds), or one
//                    of "branches", which run side by side: the sum of the steps is of those not indented.
//
// Any structure file mdlib reads (md_io.h) is loaded once, then each run infers into a copy of the system as loaded
// (md_system_infer; the copy is not timed), or its bonds alone (--bonds). Each line is a thread count: the best and median
// wall time of a run, the speedup over the first count and the page faults of the best run. What a run infers is
// summarized by a hash of the bonds, the chemistry, the molecules and their structures, the rings and the fragments (of
// the bonds alone with --bonds), which every count must agree on.

#include "bench.h"

#include <core/md_arena_allocator.h>
#include <core/md_os.h>
#include <md_bond.h>
#include <md_fragment.h>
#include <md_infer.h>
#include <md_infer_profile.h>             // The time of each step of md_system_infer (--stages)
#include <md_ring.h>
#include <md_system.h>

#include <stdio.h>
#include <string.h>

// The steps of md_system_infer over the thread counts (--stages): the median time of each, per count
typedef struct stages_t {
    int         num_steps;
    const char* name[MDI_INFER_PROFILE_MAX_STEPS];
    double      sum[MDI_INFER_PROFILE_MAX_STEPS];               // Of the current run
    bench_times_t times[MDI_INFER_PROFILE_MAX_STEPS];           // Of each timed run of the current count
    double      median[MDI_INFER_PROFILE_MAX_STEPS][BENCH_MAX_THREADS];
    bool        seen[MDI_INFER_PROFILE_MAX_STEPS][BENCH_MAX_THREADS];
} stages_t;

static int stage_index(stages_t* st, const char* name) {
    for (int i = 0; i < st->num_steps; ++i) if (!strcmp(st->name[i], name)) return i;
    if (st->num_steps == MDI_INFER_PROFILE_MAX_STEPS) return -1;
    st->name[st->num_steps] = name;
    return st->num_steps++;
}

// A count begins: none of its runs have any steps yet
static void stages_begin_count(stages_t* st) {
    for (int i = 0; i < MDI_INFER_PROFILE_MAX_STEPS; ++i) st->times[i].num = 0;
}

// A run's steps, those of the same name (written in two parts) summed
static void stages_add_run(bench_t* b, stages_t* st, const mdi_infer_profile_t* p) {
    bool in_run[MDI_INFER_PROFILE_MAX_STEPS] = {0};
    for (int i = 0; i < p->count; ++i) {
        const int s = stage_index(st, p->name[i]);
        if (s < 0) continue;
        st->sum[s] = (in_run[s] ? st->sum[s] : 0.0) + p->ms[i];
        in_run[s] = true;
    }
    for (int s = 0; s < st->num_steps; ++s) if (in_run[s]) bench_add(b, &st->times[s], st->sum[s]);
}

static void stages_end_count(stages_t* st, int count_idx) {
    for (int i = 0; i < st->num_steps; ++i) {
        if (!st->times[i].num) continue;
        st->median[i][count_idx] = bench_median(&st->times[i]);
        st->seen[i][count_idx] = true;
    }
}

static void stages_print(const stages_t* st, const int counts[], int num_counts) {
    printf("  %-24s", "step (median ms)");
    for (int c = 0; c < num_counts; ++c) printf(" %8d", counts[c]);
    printf("\n");
    double total[BENCH_MAX_THREADS] = {0};
    for (int i = 0; i < st->num_steps; ++i) {
        printf("  %-24s", st->name[i]);
        for (int c = 0; c < num_counts; ++c) {
            if (st->seen[i][c]) printf(" %8.1f", st->median[i][c]);
            else                printf(" %8s", "-");
            if (st->name[i][0] != ' ') total[c] += st->median[i][c];
        }
        printf("\n");
    }
    printf("  %-24s", "sum of steps");
    for (int c = 0; c < num_counts; ++c) printf(" %8.1f", total[c]);
    printf("\n");
}

// The pairs of the first range, then their flags, of either form (md_bond_data_t, COMPACT): the bytes of the arrays
static uint64_t bonds_hash(uint64_t h, const md_bond_data_t* b) {
    h = bench_hash(h, &b->count, sizeof(b->count));
    enum { CHUNK = 4096 };
    md_atom_pair_t  pairs[CHUNK];
    md_bond_flags_t flags[CHUNK];
    for (size_t i = 0; i < b->count; i += CHUNK) {
        const size_t n = b->count - i < CHUNK ? b->count - i : CHUNK;
        md_bond_get(pairs, NULL, b, i, i + n);
        h = bench_hash(h, pairs, n * sizeof(md_atom_pair_t));
    }
    for (size_t i = 0; i < b->count; i += CHUNK) {
        const size_t n = b->count - i < CHUNK ? b->count - i : CHUNK;
        md_bond_get(NULL, flags, b, i, i + n);
        h = bench_hash(h, flags, n * sizeof(md_bond_flags_t));
    }
    return h;
}

// What md_bond_infer gives: the same bytes as bonds_hash of the bonds of one range, so the hash is as it was
static uint64_t bond_list_hash(uint64_t h, const md_bond_list_t* b) {
    const size_t count = md_bond_list_count(b);
    h = bench_hash(h, &count, sizeof(count));
    if (count) {
        h = bench_hash(h, b->pairs, count * sizeof(md_atom_pair_t));
        h = bench_hash(h, b->flags, count * sizeof(md_bond_flags_t));
    }
    return h;
}

// What md_system_infer gave the system
static uint64_t inferred_hash(const md_system_t* sys) {
    uint64_t h = bonds_hash(BENCH_HASH, &sys->bond);
    const size_t na = sys->atom.count;
    if (sys->atom.flags)          h = bench_hash(h, sys->atom.flags, na * sizeof(md_atom_flags_t));
    if (sys->atom.formal_charge)  h = bench_hash(h, sys->atom.formal_charge, na);
    if (sys->atom.hydrogen_count) h = bench_hash(h, sys->atom.hydrogen_count, na);
    const md_molecule_data_t* m = &sys->molecule;
    h = bench_hash(h, &m->count, sizeof(m->count));
    if (m->count) h = bench_hash(h, m->offset, (m->count + 1) * sizeof(uint32_t));
    if (m->count && (m->atom_idx || md_molecule_data_compact(m))) { for (size_t k = 0; k < na; ++k) { const int32_t x = md_system_molecule_slot_atom(sys, k); h = bench_hash(h, &x, sizeof(x)); } }
    h = bench_hash(h, &m->structure_count, sizeof(m->structure_count));
    if (m->structure_idx) h = bench_hash(h, m->structure_idx, m->count * sizeof(int32_t));
    const size_t nr = md_ring_data_count(&sys->ring);
    for (size_t r = 0; r < nr; ++r) h = bench_hash(h, md_ring_atoms(&sys->ring, r), md_ring_size(&sys->ring, r) * sizeof(int32_t));
    h = bench_hash(h, &sys->fragment.count, sizeof(sys->fragment.count));
    return h;
}

static void run_file(bench_t* b, const bench_file_t* f, const int counts[], int num_counts, bool reuse, bool bonds_only, bool stages) {
    // The system as loaded, which every run starts from
    md_allocator_i* base_alloc = md_vm_arena_create(MD_GIGABYTES(64));
    md_system_t base = { .alloc = base_alloc };
    md_system_state_t st = { .alloc = base_alloc };
    if (!bench_load_system(&base, &st, f->path, NULL)) {
        bench_error(b, "%s: could not be loaded", f->name);
        md_vm_arena_destroy(base_alloc);
        return;
    }

    printf("%s (%zu atoms)\n", f->name, base.atom.count);
    printf("  threads      best    median   speedup    faults   result\n");
    double base_ms = 0;
    uint64_t first_hash = 0;
    static stages_t stage;
    md_memset(&stage, 0, sizeof(stage));
    for (int c = 0; c < num_counts; ++c) {
        const md_executor_t* ex = bench_executor(b, counts[c]);
        bench_times_t times = {0};
        uint64_t hash = 0, best_faults = 0;
        size_t num_bonds = 0;
        bool ok = true;
        if (stages) stages_begin_count(&stage);
        md_allocator_i* shared = reuse ? md_vm_arena_create(MD_GIGABYTES(64)) : NULL;
        // One untimed run first: the allocators and the caches as a run after another finds them
        for (int r = -1; r < b->reps && ok; ++r) {
            md_allocator_i* alloc = shared ? shared : md_vm_arena_create(MD_GIGABYTES(64));
            if (shared) md_vm_arena_reset(shared);
            md_system_t sys = { .alloc = alloc };
            md_bond_list_t bonds = {0};
            if (!bonds_only) ok = md_system_copy(&sys, &base);
            mdi_infer_profile_t prof = {0};
            if (stages) mdi_infer_profile = &prof;
            const uint64_t f0 = bench_page_faults();
            const md_tick_t t0 = md_tick_now();
            if (ok) ok = bonds_only ? md_bond_infer(&bonds, &base, &st, alloc, ex) : md_system_infer(&sys, &st, ex);
            const double ms = bench_ms_since(t0);
            const uint64_t f1 = bench_page_faults();
            mdi_infer_profile = NULL;
            if (ok && r < 0) {
                hash = bonds_only ? bond_list_hash(BENCH_HASH, &bonds) : inferred_hash(&sys);
                num_bonds = bonds_only ? md_bond_list_count(&bonds) : sys.bond.count;
            } else if (ok) {
                bench_add(b, &times, ms);
                if (ms == bench_best(&times)) best_faults = f1 - f0;
                if (stages) stages_add_run(b, &stage, &prof);
            }
            if (!shared) md_vm_arena_destroy(alloc);
        }
        if (shared) md_vm_arena_destroy(shared);
        if (!ok) {
            bench_error(b, "%s: the inference failed with %d threads", f->name, counts[c]);
            break;
        }
        if (stages) stages_end_count(&stage, c);
        const double best = bench_best(&times);
        if (c == 0) {
            base_ms = best;
            first_hash = hash;
        }
        printf("  %7d %9.1f %9.1f %8.2fx %9llu   %zu bonds %016llx\n", counts[c], best, bench_median(&times), base_ms / best,
            (unsigned long long)best_faults, num_bonds, (unsigned long long)hash);
        if (hash != first_hash) bench_error(b, "%s: %d threads infer something else than %d", f->name, counts[c], counts[0]);
    }
    if (stages) {
        printf("\n");
        stages_print(&stage, counts, num_counts);
    }
    printf("\n");
    md_vm_arena_destroy(base_alloc);
}

void bench_infer(bench_t* b) {
    // A spread of sizes, formats and chemistry: solvated systems, protein, DNA, lipids, coarse grained
    static const char* defaults[] = {
        "nvt_prod.gro",
        "centered.gro",
        "inside-md-pullout.gro",
        "nucl-dna.gro",
        "tryptophan-md.gro",
        "dppc64.pdb",
        "tubulin-A-B.pdb",
        "8g7u.cif",
        "1fez.cif",
        "tpr/peptide_tip3p.tpr",
        "martini/martini3_membrane.tpr",
    };
    int counts[BENCH_MAX_THREADS];
    const int num_counts = bench_opt_threads(b, counts);
    const bool reuse  = bench_opt_flag(b, "--reuse-memory", "every run into the same memory");
    const bool bonds  = bench_opt_flag(b, "--bonds",        "md_bond_infer alone");
    const bool stages = bench_opt_flag(b, "--stages",       "the time of each step");
    bench_opt_files(b, "", defaults, MD_COUNTOF(defaults));
    if (bonds && stages) bench_error(b, "--bonds and --stages: the steps are md_system_infer's");
    if (!bench_begin(b)) return;

    printf("%s | %d timed runs per count | %s\n\n", bonds ? "md_bond_infer" : "md_system_infer", b->reps,
        reuse ? "into the same memory (faulted in once)" : "into fresh memory each run");
    for (int f = 0; f < b->num_files; ++f) {
        if (bench_want(b, b->files[f].name)) run_file(b, &b->files[f], counts, num_counts, reuse, bonds, stages);
    }
}
