// md_sys_census: where the bytes of an md_system_t go, per array, and how much of the system is repeated molecules.
//
//   md_sys_census [--no-infer] [--trim] [--heap] [--profile] [--threads n] [--max-atoms n] file [supplement.psf|.top|.itp]
//
// Loads the file (.gro, .pdb, .cif, .tpr; a .psf after a .pdb supplements it), infers (md_system_infer), and prints
// every array of the system (md_system_fields.h) with its element size, length, bytes and bytes an atom, CORE and
// DERIVED apart; the state's coordinates; the process footprint after each step and its peak; and the molecules:
// their count, types, structures, and the atoms of one molecule of each structure (what a system of templates holds).
// Refuses a system past --max-atoms (default 20M) before inferring: the machine has 24 GB.

#include <md_system.h>
#include <md_system_fields.h>
#include <md_infer.h>
#include <md_gro.h>
#include <md_pdb.h>
#include <md_mmcif.h>
#include <md_tpr.h>
#include <md_psf.h>
#include <md_itp.h>
#include "md_infer_profile.h"
#include <core/md_arena_allocator.h>
#include <core/md_allocator.h>
#include <core/md_array.h>
#include <core/md_log.h>
#include <core/md_os.h>
#include <core/md_str.h>
#include "bench_common.h"
#include <md_render_mol.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <mach/mach.h>
#include <sys/resource.h>
#include <malloc/malloc.h>
#include <unistd.h>

// The heap's bytes in use (every zone)
static double heap_mb(void) {
    malloc_statistics_t st = {0};
    malloc_zone_statistics(NULL, &st);
    return st.size_in_use / 1048576.0;
}

// Beneath the system's arena: its pages, live and at most
static size_t g_arena_live = 0, g_arena_peak = 0;
static md_allocator_i* g_backing = NULL;
static void* counting_realloc(struct md_allocator_o* inst, void* ptr, size_t old_size, size_t new_size, const char* file, size_t line) {
    (void)inst; (void)file; (void)line;
    g_arena_live = g_arena_live - (ptr ? old_size : 0) + new_size;
    if (g_arena_live > g_arena_peak) g_arena_peak = g_arena_live;
    md_allocator_i* b = g_backing;
    return b->realloc(b->inst, ptr, old_size, new_size, file, line);
}
static double footprint_mb(void);
static md_allocator_i g_counting = { .inst = NULL, .realloc = counting_realloc };

static md_allocator_i* g_core_arena;
static md_system_t*    g_sys;

// What the system's two arenas hold, and of their pages what is in use
static void arenas_line(void) {
    size_t used = 0;
    const size_t core = g_core_arena ? md_arena_allocator_held(g_core_arena, &used) : 0;
    printf("    core arena %.1f MB (pages in use %.1f)", core / 1048576.0, used / 1048576.0);
    if (g_sys && g_sys->derived_arena) {
        const size_t derived = md_arena_allocator_held(g_sys->derived_arena, &used);
        printf(" | derived arena %.1f MB (pages in use %.1f)", derived / 1048576.0, used / 1048576.0);
    }
    printf("\n");
}

static void mem_line(const char* what) {
    printf("  [%s] footprint %.1f MB | heap in use %.1f MB | system arena pages %.1f MB (most %.1f)\n", what, footprint_mb(), heap_mb(),
           g_arena_live / 1048576.0, g_arena_peak / 1048576.0);
    arenas_line();
}

static double footprint_mb(void) {
    task_vm_info_data_t info;
    mach_msg_type_number_t n = TASK_VM_INFO_COUNT;
    if (task_info(mach_task_self(), TASK_VM_INFO, (task_info_t)&info, &n) != KERN_SUCCESS) return -1;
    return info.phys_footprint / 1048576.0;
}

static double peak_mb(void) {
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    return ru.ru_maxrss / 1048576.0;   // bytes on macOS
}

typedef struct row_t { const char* name; size_t esize, len, cap; } row_t;

static int cmp_row(const void* a, const void* b) {
    const row_t* x = a; const row_t* y = b;
    const size_t bx = x->esize * x->len, by = y->esize * y->len;
    return bx < by ? 1 : bx > by ? -1 : 0;
}

static void print_rows(const char* title, row_t* rows, int n, size_t atoms) {
    qsort(rows, n, sizeof(row_t), cmp_row);
    size_t total = 0, total_cap = 0;
    for (int i = 0; i < n; ++i) { total += rows[i].esize * rows[i].len; total_cap += rows[i].esize * rows[i].cap; }
    printf("\n%s: %.1f MB (capacity %.1f MB), %.2f B/atom\n", title, total / 1048576.0, total_cap / 1048576.0, atoms ? (double)total / atoms : 0);
    printf("  %-40s %5s %12s %10s %8s %9s\n", "array", "esize", "length", "MB", "B/atom", "spare MB");
    for (int i = 0; i < n; ++i) {
        const size_t b = rows[i].esize * rows[i].len;
        if (!b) continue;
        printf("  %-40s %5zu %12zu %10.1f %8.2f %9.1f\n", rows[i].name, rows[i].esize, rows[i].len, b / 1048576.0, atoms ? (double)b / atoms : 0,
               rows[i].esize * (rows[i].cap - rows[i].len) / 1048576.0);
    }
}

static void derived_blocks(const md_system_t* sys);
#define ROW(f) rows[n++] = (row_t){ #f, sizeof(*sys->f), md_array_size(sys->f), md_array_capacity(sys->f) };

static void census(const md_system_t* sys) {
    const size_t atoms = sys->atom.count;
    row_t rows[256]; int n = 0;
    MD_SYSTEM_CORE_ARRAYS(ROW)
    print_rows("CORE", rows, n, atoms);
    n = 0;
    MD_SYSTEM_DERIVED_ARRAYS(ROW)
    print_rows("DERIVED", rows, n, atoms);
    derived_blocks(sys);
    {   // How much of the per-atom annotations is not the default
        size_t nf = 0, nh = 0, nq = 0, nfv = 0; uint32_t seen[64] = {0}; int ns = 0;
        for (size_t i = 0; i < sys->atom.count; ++i) {
            const uint32_t f = sys->atom.flags ? (uint32_t)sys->atom.flags[i] : 0;
            nf += f != 0;
            if (f) { bool found = false; for (int k = 0; k < ns; ++k) found |= seen[k] == f; if (!found && ns < 64) seen[ns++] = f; }
            nh += sys->atom.hydrogen_count && sys->atom.hydrogen_count[i] != 0 && sys->atom.hydrogen_count[i] != (uint8_t)-1;
            nq += sys->atom.formal_charge && sys->atom.formal_charge[i] != 0;
        }
        nfv = (size_t)ns;
        printf("atom annotations: flags set on %zu atoms (%zu distinct values), hydrogen counts on %zu, formal charges on %zu\n", nf, nfv, nh, nq);
        // DIAGNOSTIC: the large residues, how many molecules each holds and of how many atoms
        for (size_t r = 0; r < sys->residue.count; ++r) {
            const md_urange_t rr = md_system_residue_atom_range(sys, r);
            if (rr.end - rr.beg < 1024) continue;
            const md_molecule_idx_t m0 = md_system_molecule_find_by_atom_idx(sys, rr.beg), m1 = md_system_molecule_find_by_atom_idx(sys, rr.end - 1);
            const md_str_t rn = md_system_residue_name(sys, r);
            const int32_t a0 = rr.beg;
            printf("  residue %zu '%.*s' seq %d: %u atoms, molecules %d .. %d (%d), first molecule %zu atoms; first atoms:", r, (int)rn.len, rn.ptr,
                   sys->residue.seq_id ? sys->residue.seq_id[r] : -1, rr.end - rr.beg, m0, m1, m1 - m0 + 1, md_system_molecule_atom_count(sys, (size_t)m0));
            for (int k = 0; k < 8; ++k) { const md_str_t an = md_atom_name(&sys->atom, (size_t)(a0 + k)); printf(" %.*s", (int)an.len, an.ptr); }
            printf("\n");
        }
        for (size_t i = 0, shown = 0; i < sys->atom.count && shown < 6; ++i) {
            if (!(sys->atom.hydrogen_count && sys->atom.hydrogen_count[i] && sys->atom.hydrogen_count[i] != (uint8_t)-1)) continue;
            const md_residue_idx_t r = md_system_residue_find_by_atom_idx(sys, i);
            const md_str_t rn = r >= 0 ? md_system_residue_name(sys, (size_t)r) : (md_str_t){0}, an = md_atom_name(&sys->atom, i);
            printf("  atom %zu '%.*s' of '%.*s': z %d, H %d, charge %d, flags 0x%x, bonds %zu\n", i, (int)an.len, an.ptr, (int)rn.len, rn.ptr,
                   (int)md_atom_atomic_number(&sys->atom, i), sys->atom.hydrogen_count[i], sys->atom.formal_charge ? sys->atom.formal_charge[i] : 0,
                   sys->atom.flags ? (unsigned)sys->atom.flags[i] : 0u, md_bond_conn_count(&sys->bond, i));
            shown++;
        }
    }
}

// The derived arena's large blocks which hold no array of the system: what it keeps that nothing uses
typedef struct blk_t { const void* p; size_t size; } blk_t;
static void blk_push(const void* p, size_t size, void* user) { md_array(blk_t)* a = user; md_array_push(*a, ((blk_t){p, size}), md_get_heap_allocator()); }
#define FIELD_PTR(f) ptrs[np++] = (const void*)sys->f;
static void derived_blocks(const md_system_t* sys) {
    if (!sys->derived_arena) return;
    md_array(blk_t) blk = 0;
    md_arena_allocator_each_block(sys->derived_arena, blk_push, &blk);
    const void* ptrs[256]; int np = 0;
    MD_SYSTEM_DERIVED_ARRAYS(FIELD_PTR)
    size_t used = 0, unused = 0, nu = 0;
    md_array(size_t) sizes = 0;
    for (size_t i = 0; i < md_array_size(blk); ++i) {
        const char* lo = blk[i].p, *hi = lo + blk[i].size;
        bool hit = false;
        for (int k = 0; k < np && !hit; ++k) hit = ptrs[k] && (const char*)ptrs[k] >= lo && (const char*)ptrs[k] < hi;
        if (hit) used += blk[i].size; else { unused += blk[i].size; nu++; md_array_push(sizes, blk[i].size, md_get_heap_allocator()); }
    }
    printf("derived arena blocks: %zu, holding arrays of the system %.1f MB, holding none %.1f MB (%zu blocks)\n",
           md_array_size(blk), used / 1048576.0, unused / 1048576.0, nu);
    for (size_t i = 0; i < md_array_size(sizes); ++i) for (size_t j = i + 1; j < md_array_size(sizes); ++j) if (sizes[j] > sizes[i]) { size_t t = sizes[i]; sizes[i] = sizes[j]; sizes[j] = t; }
    printf("  largest unreferenced:");
    for (size_t i = 0; i < md_array_size(sizes) && i < 24; ++i) printf(" %.1f", sizes[i] / 1048576.0);
    printf(" MB\n");
}

static void molecules(const md_system_t* sys) {
    const md_molecule_data_t* m = &sys->molecule;
    printf("\nresidues %zu, instances %zu, chains %zu, parts %zu, bonds %zu (+%zu interactions), rings %zu\n",
           sys->residue.count, sys->instance.count, sys->chain.count, sys->part.count, sys->bond.count, sys->bond.interaction_count,
           md_ring_data_count(&sys->ring));
    printf("molecules %zu, molecule types %zu, structures %zu\n", m->count, m->type.count, m->structure_count);
    if (!m->count || !m->structure_idx || !m->structure_count) return;
    // Per structure: how many molecules, atoms each
    size_t S = m->structure_count;
    size_t* mols = calloc(S, sizeof(size_t));
    size_t* size = calloc(S, sizeof(size_t));
    for (size_t i = 0; i < m->count; ++i) {
        const int32_t s = m->structure_idx[i];
        if (s < 0 || (size_t)s >= S) continue;
        mols[s]++;
        size[s] = m->offset[i + 1] - m->offset[i];
    }
    size_t template_atoms = 0, single_atoms = 0, repeated_atoms = 0, singles = 0;
    for (size_t s = 0; s < S; ++s) {
        template_atoms += size[s];
        if (mols[s] == 1) { single_atoms += size[s]; singles++; }
        else repeated_atoms += mols[s] * size[s];
    }
    printf("atoms of one molecule of each structure (template atoms): %zu (%.2f%% of %zu)\n", template_atoms, 100.0 * template_atoms / sys->atom.count, sys->atom.count);
    printf("structures seen once: %zu (%zu atoms); atoms in repeated structures: %zu (%.1f%%)\n", singles, single_atoms, repeated_atoms,
           100.0 * repeated_atoms / sys->atom.count);
    // The largest structures by atoms covered
    printf("  top structures by atoms covered:\n  %8s %10s %8s %12s\n", "struct", "molecules", "atoms", "covered");
    for (int k = 0; k < 12; ++k) {
        size_t best = S, bv = 0;
        for (size_t s = 0; s < S; ++s) if (mols[s] * size[s] > bv) { bv = mols[s] * size[s]; best = s; }
        if (best == S) break;
        printf("  %8zu %10zu %8zu %12zu\n", best, mols[best], size[best], bv);
        mols[best] = 0;
    }
    free(mols); free(size);

    // Can an atom be found in its template by offset (atom - the molecule's first atom)? A molecule contiguous in the
    // atom order, and its slots at the same offsets as its reference's
    size_t contiguous = 0, contiguous_atoms = 0, same_order = 0, same_order_atoms = 0;
    for (size_t i = 0; i < m->count; ++i) {
        const uint32_t beg = m->offset[i], n = m->offset[i + 1] - beg;
        int32_t lo = INT32_MAX, hi = -1;
        for (uint32_t k = 0; k < n; ++k) { const int32_t a = md_system_molecule_slot_atom(sys, beg + k); lo = a < lo ? a : lo; hi = a > hi ? a : hi; }
        if ((uint32_t)(hi - lo + 1) != n) {
            // Not a run of atoms: what it is (the first few)
            static int shown = 0;
            if (shown++ < 16) {
                const md_residue_idx_t r0 = md_system_residue_find_by_atom_idx(sys, (size_t)lo), r1 = md_system_residue_find_by_atom_idx(sys, (size_t)hi);
                const md_str_t n0 = r0 >= 0 ? md_system_residue_name(sys, (size_t)r0) : (md_str_t){0}, n1 = r1 >= 0 ? md_system_residue_name(sys, (size_t)r1) : (md_str_t){0};
                size_t gaps = 0;   // runs it is made of
                {
                    int32_t* at = malloc(n * sizeof(int32_t));
                    for (uint32_t k = 0; k < n; ++k) at[k] = md_system_molecule_slot_atom(sys, beg + k);
                    for (uint32_t x = 1; x < n; ++x) { int32_t v = at[x]; uint32_t y = x; while (y > 0 && at[y - 1] > v) { at[y] = at[y - 1]; --y; } at[y] = v; if (x > 200000) break; }
                    for (uint32_t k = 1; k < n; ++k) gaps += at[k] != at[k - 1] + 1;
                    free(at);
                }
                printf("  not a run: molecule %zu, %u atoms over [%d, %d] (span %d), %zu breaks; residues %d '%.*s' .. %d '%.*s' (%d residues spanned)\n",
                       i, n, lo, hi, hi - lo + 1, gaps, (int)r0, (int)n0.len, n0.ptr, (int)r1, (int)n1.len, n1.ptr, (int)(r1 - r0 + 1));
            }
            continue;
        }
        contiguous++; contiguous_atoms += n;
        const int32_t s = m->structure_idx[i];
        if (s < 0) continue;
        const size_t r = (size_t)m->structure_ref[s];
        const uint32_t rbeg = m->offset[r];
        int32_t rlo = INT32_MAX;
        for (uint32_t k = 0; k < n; ++k) { const int32_t a = md_system_molecule_slot_atom(sys, rbeg + k); rlo = a < rlo ? a : rlo; }
        bool same = true;
        for (uint32_t k = 0; k < n && same; ++k) same = (md_system_molecule_slot_atom(sys, beg + k) - lo) == (md_system_molecule_slot_atom(sys, rbeg + k) - rlo);
        if (same) { same_order++; same_order_atoms += n; }
    }
    printf("molecules contiguous in atom order: %zu of %zu (%.2f%% of atoms); of them in their reference's order: %zu (%.2f%% of atoms)\n",
           contiguous, m->count, 100.0 * contiguous_atoms / sys->atom.count, same_order, 100.0 * same_order_atoms / sys->atom.count);
}

static bool load(md_system_t* sys, md_system_state_t* st, md_str_t path) {
    if (md_str_ends_with(path, MD_STR_LIT(".gro"))) return md_gro_system_init_from_file(sys, st, path, NULL);
    if (md_str_ends_with(path, MD_STR_LIT(".pdb"))) return md_pdb_system_init_from_file(sys, st, path, NULL);
    if (md_str_ends_with(path, MD_STR_LIT(".cif"))) return md_mmcif_system_init_from_file(sys, st, path, NULL);
    if (md_str_ends_with(path, MD_STR_LIT(".tpr"))) return md_tpr_system_init_from_file(sys, st, path, NULL);
    return false;
}

int main(int argc, char** argv) {
    bool infer = true, trim = false, heap = false, profile = false, plan = false, kinds = false;
    int threads = 8;
    size_t max_atoms = 20000000;
    const char* files[2] = {0};
    int nf = 0;
    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--no-infer")) infer = false;
        else if (!strcmp(argv[i], "--trim")) trim = true;
        else if (!strcmp(argv[i], "--heap")) heap = true;
        else if (!strcmp(argv[i], "--profile")) profile = true;
        else if (!strcmp(argv[i], "--plan")) plan = true;
        else if (!strcmp(argv[i], "--kinds")) kinds = true;
        else if (!strcmp(argv[i], "--threads") && i + 1 < argc) threads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--max-atoms") && i + 1 < argc) max_atoms = strtoull(argv[++i], NULL, 10);
        else if (nf < 2) files[nf++] = argv[i];
    }
    if (!nf) { fprintf(stderr, "usage: md_sys_census [--no-infer] [--trim] [--heap] [--profile] [--plan] [--threads n] [--max-atoms n] file [supplement.psf|.top|.itp]\n"); return 1; }

    printf("footprint at start %.1f MB\n", footprint_mb());
    g_backing = heap ? md_get_heap_allocator() : md_get_page_allocator();
    printf("system arena pages from %s\n", heap ? "the heap (malloc)" : "the OS (md_get_page_allocator)");
    md_allocator_i* alloc = md_arena_allocator_create(&g_counting, MD_MEGABYTES(1));   // as viamd (main.cpp)
    md_system_t sys = { .alloc = alloc };
    g_core_arena = alloc;
    g_sys = &sys;
    md_system_state_t st = { .alloc = alloc };
    double t0 = md_tick_to_milliseconds(md_tick_now());
    if (!load(&sys, &st, md_str_from_cstr(files[0]))) { fprintf(stderr, "%s: cannot be loaded\n", files[0]); return 1; }
    if (nf > 1) {
        md_str_t sup = md_str_from_cstr(files[1]);
        const bool itp = md_str_ends_with(sup, MD_STR_LIT(".top")) || md_str_ends_with(sup, MD_STR_LIT(".itp"));
        if (!(itp ? md_itp_system_supplement_from_file(&sys, sup, NULL) : md_psf_system_supplement_from_file(&sys, sup, NULL))) { fprintf(stderr, "%s: supplement failed\n", files[1]); return 1; }
    }
    if (trim) md_temp_trim_all();
    double t1 = md_tick_to_milliseconds(md_tick_now());
    printf("%s%s%s: %zu atoms, loaded in %.0f ms; footprint %.1f MB, peak %.1f MB; coordinates %.1f MB\n", files[0], nf > 1 ? " + " : "", nf > 1 ? files[1] : "",
           sys.atom.count, t1 - t0, footprint_mb(), peak_mb(), md_array_capacity(st.xyz) * sizeof(*st.xyz) / 1048576.0);
    mem_line("loaded");
    if (sys.atom.count > max_atoms) { fprintf(stderr, "%zu atoms past --max-atoms %zu: not inferred\n", sys.atom.count, max_atoms); infer = false; }

    if (infer) {
        static bench_pool_t pool;
        bench_pool_init(&pool, (uint32_t)threads);
        t0 = md_tick_to_milliseconds(md_tick_now());
        mdi_infer_profile_t prof = {0};
        if (profile) mdi_infer_profile = &prof;
        if (!md_system_infer(&sys, &st, threads > 1 ? &pool.ex : NULL)) fprintf(stderr, "inference failed\n");
        mdi_infer_profile = NULL;
        for (int k = 0; k < prof.count; ++k) printf("  step %-24s %8.1f ms\n", prof.name[k], prof.ms[k]);
        if (trim) md_temp_trim_all();
        t1 = md_tick_to_milliseconds(md_tick_now());
        printf("inferred in %.0f ms (%d threads); footprint %.1f MB, peak %.1f MB\n", t1 - t0, threads, footprint_mb(), peak_mb());
        bench_pool_free(&pool);
        mem_line("inferred");
        const size_t relieved = malloc_zone_pressure_relief(NULL, 0);
        printf("  malloc_zone_pressure_relief gave back %.1f MB\n", relieved / 1048576.0);
        mem_line("relieved");
        if (getenv("CENSUS_VMMAP")) { char cmd[128]; snprintf(cmd, sizeof(cmd), "vmmap -summary %d 1>&2", getpid()); system(cmd); }
    }
    if (kinds) {     // each (residue type, atom type): its particles, kind, element, residue kind; atoms (not beads) first
        const size_t CAP = (size_t)1 << 20;
        uint64_t* key = calloc(CAP, 8); uint64_t* cnt = calloc(CAP, 8); uint32_t* res1 = calloc(CAP, 4);
        size_t used = 0;
        for (size_t r = 0; r < sys.residue.count; ++r) {
            const md_urange_t rr = md_system_residue_atom_range(&sys, r);
            const uint64_t rt = (uint64_t)(uint32_t)md_system_residue_type_idx(&sys, r);
            for (uint32_t i = rr.beg; i < rr.end; ++i) {
                const uint64_t k = (rt << 32 | (uint32_t)sys.atom.type_idx[i]) + 1;
                size_t h = (size_t)((k * 0x9E3779B97F4A7C15ull) >> 44);
                while (key[h] && key[h] != k) h = (h + 1) & (CAP - 1);
                if (!key[h]) { key[h] = k; res1[h] = (uint32_t)r; ++used; }
                ++cnt[h];
            }
        }
        printf("\n(residue, atom) kinds: %zu\n  %-8s %-6s %-8s %3s %-8s %12s\n", used, "resname", "atom", "particle", "Z", "res kind", "count");
        for (int pass = 0; pass < 2; ++pass) {
            for (size_t h = 0; h < CAP; ++h) {
                if (!key[h]) continue;
                const size_t r = res1[h];
                const md_urange_t rr = md_system_residue_atom_range(&sys, r);
                size_t i = rr.beg;
                const uint32_t at = (uint32_t)(key[h] - 1);
                while (i < rr.end && (uint32_t)sys.atom.type_idx[i] != at) ++i;
                const md_particle_kind_t pk = md_atom_particle_kind(&sys.atom, i);
                const int z = md_atom_atomic_number(&sys.atom, i);
                const bool bead = pk != MD_PARTICLE_ATOM && z == 0;
                if (bead != (pass == 1)) continue;
                const md_str_t rn = md_system_residue_name(&sys, r), an = md_atom_name(&sys.atom, i);
                printf("  %-8.*s %-6.*s %-8s %3d %-8d %12llu%s\n", (int)rn.len, rn.ptr, (int)an.len, an.ptr,
                       pk == MD_PARTICLE_ATOM ? "atom" : pk == MD_PARTICLE_BEAD ? "bead" : "virtual", z, (int)md_system_residue_kind(&sys, r),
                       (unsigned long long)cnt[h], bead ? "" : "   <- not a bead");
            }
        }
        free(key); free(cnt); free(res1);
    }
    if (plan) {      // md_render_mol's plan: its counts and the topology's size
        md_temp_scope_t temp = md_temp_begin();
        md_render_mol_plan_t pl;
        t0 = md_tick_to_milliseconds(md_tick_now());
        if (!md_render_mol_plan(&pl, &sys, NULL, temp)) { printf("plan failed\n"); return 1; }
        const md_render_mol_topo_t* T = &pl.layout;
        printf("plan in %.0f ms: topology %.1f MB; %u points (%u small), %u derived (%u runs, %u templates), %u lod points\n",
               md_tick_to_milliseconds(md_tick_now()) - t0, pl.size / 1048576.0, T->point_count, T->small_atom_count, T->derived_count,
               T->derived_run_count, T->derived_template_count, T->lod_point_count);
        printf("  per-frame block %.1f MB (%.1f MB with velocities), points %s\n", T->dynamic_size / 1048576.0, T->dynamic_size_velocity / 1048576.0,
               T->packed_points ? "packed" : "float4");
        for (int j = 0; j < MD_RENDER_MOL_LOD_LEVELS; ++j)
            printf("  lod level %d: first %u, %u points (%u keyed), %u clusters\n", j, T->lod_first[j], T->lod_count[j], T->lod_keyed[j], T->lod_cluster_count[j]);
        md_temp_end(temp);
        return 0;
    }
    census(&sys);
    molecules(&sys);
    return 0;
}
