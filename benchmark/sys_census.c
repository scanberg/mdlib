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
#include <core/md_vec_math.h>
#include <math.h>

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

// The repeated large molecules (past MD_RENDER_MOL_SMALL atoms, contiguous and in their reference's order) in chunks as
// md_render_mol makes them (consecutive residues up to 64 atoms; a larger residue in pieces of 64), each chunk fitted
// rigidly (Kabsch) to the same atoms of its structure's reference molecule: how far a copy is from template x transform.
// Each chunk unwrapped about its first atom (orthorhombic minimum image). Also each whole molecule as one rigid body.
static double fit_rmsd(const md_float3_t* ref, const md_float3_t* cur, uint32_t n, const double cell[3], double* out_max) {
    md_float3_t* r = malloc(n * sizeof(md_float3_t));
    md_float3_t* c = malloc(n * sizeof(md_float3_t));
    double cr[3] = { 0, 0, 0 }, cc[3] = { 0, 0, 0 };
    for (uint32_t k = 0; k < n; ++k) {
        const float* pr = &ref[k].x; const float* pc = &cur[k].x;
        float* qr = &r[k].x; float* qc = &c[k].x;
        for (int d = 0; d < 3; ++d) {
            double vr = pr[d], vc = pc[d];
            if (cell[d] > 0 && k) {
                vr -= cell[d] * round((vr - (&r[0].x)[d]) / cell[d]);
                vc -= cell[d] * round((vc - (&c[0].x)[d]) / cell[d]);
            }
            qr[d] = (float)vr; qc[d] = (float)vc;
            cr[d] += vr; cc[d] += vc;
        }
    }
    for (int d = 0; d < 3; ++d) { cr[d] /= n; cc[d] /= n; }
    const md_float3_t com[2] = { { (float)cr[0], (float)cr[1], (float)cr[2] }, { (float)cc[0], (float)cc[1], (float)cc[2] } };
    const md_float3_t* xyz[2] = { r, c };
    const md_float3x3_t R = md_float3x3_optimal_rotation(xyz, NULL, NULL, n, com);
    double best = 1e30, best_max = 0;
    for (int tr = 0; tr < 2; ++tr) {         // R or its transpose: whichever way the helper maps
        double ss = 0, mx = 0;
        for (uint32_t k = 0; k < n; ++k) {
            const double v[3] = { (&r[k].x)[0] - cr[0], (&r[k].x)[1] - cr[1], (&r[k].x)[2] - cr[2] };
            double d2 = 0;
            for (int i = 0; i < 3; ++i) {
                double w = cc[i];
                for (int j = 0; j < 3; ++j) w += (tr ? R.elem[i][j] : R.elem[j][i]) * v[j];
                const double e = w - (&c[k].x)[i];
                d2 += e * e;
            }
            ss += d2; mx = d2 > mx ? d2 : mx;
        }
        if (ss < best) { best = ss; best_max = sqrt(mx); }
    }
    free(r); free(c);
    *out_max = best_max;
    return sqrt(best / n);
}

static void fit_report(const md_system_t* sys, const md_system_state_t* st) {
    const md_molecule_data_t* m = &sys->molecule;
    if (!m->count || !m->structure_idx) { printf("fit: no structures\n"); return; }
    double cell[3] = { 0, 0, 0 };
    if (st->unitcell.flags & MD_UNITCELL_ORTHO) { cell[0] = st->unitcell.x; cell[1] = st->unitcell.y; cell[2] = st->unitcell.z; }
    size_t* mols = calloc(m->structure_count, sizeof(size_t));
    for (size_t i = 0; i < m->count; ++i) if (m->structure_idx[i] >= 0) mols[m->structure_idx[i]]++;
    static const double edge[] = { 0.25, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0, 1e30 };
    enum { NB = 8 };
    uint64_t ch_rms[NB] = {0}, ch_max[NB] = {0}, at_max[NB] = {0}, mol_rms[NB] = {0}, mat_rms[NB] = {0};
    uint64_t chunks = 0, atoms = 0, skipped = 0, refs = 0;
    double sum_rms = 0;
    for (size_t i = 0; i < m->count; ++i) {
        const int32_t s = m->structure_idx[i];
        const uint32_t beg = m->offset[i], n = m->offset[i + 1] - beg;
        if (s < 0 || mols[s] < 2 || n <= MD_RENDER_MOL_SMALL) continue;
        const size_t ri = (size_t)m->structure_ref[s];
        if (ri == i) { refs++; continue; }
        int32_t lo = INT32_MAX, hi = -1, rlo = INT32_MAX;
        for (uint32_t k = 0; k < n; ++k) { const int32_t a = md_system_molecule_slot_atom(sys, beg + k); lo = a < lo ? a : lo; hi = a > hi ? a : hi; }
        for (uint32_t k = 0; k < n; ++k) { const int32_t a = md_system_molecule_slot_atom(sys, m->offset[ri] + k); rlo = a < rlo ? a : rlo; }
        if ((uint32_t)(hi - lo + 1) != n) { skipped++; continue; }
        // the chunks: residue runs up to 64 atoms
        uint32_t o = 0;
        while (o < n) {
            uint32_t e = o;
            while (e < n) {
                const md_residue_idx_t r = md_system_residue_find_by_atom_idx(sys, (size_t)(lo + e));
                const md_urange_t rr = r >= 0 ? md_system_residue_atom_range(sys, (size_t)r) : (md_urange_t){ (uint32_t)(lo + e), (uint32_t)(lo + e + 1) };
                uint32_t re = MD_MIN(rr.end, (uint32_t)hi + 1) - (uint32_t)lo;
                if (re - o > 64) {
                    if (e > o) break;            // the run so far; this residue next
                    re = MD_MIN(o + 64, re);     // a residue larger than a chunk: in pieces
                }
                e = re;
                if (e - o >= 64) break;
            }
            if (e - o >= 3) {
                double mx;
                const double rms = fit_rmsd(st->xyz + rlo + o, st->xyz + lo + o, e - o, cell, &mx);
                int b = 0; while (rms > edge[b]) ++b; ch_rms[b]++;
                int c = 0; while (mx > edge[c]) ++c; ch_max[c]++; at_max[c] += e - o;
                chunks++; atoms += e - o; sum_rms += rms;
            }
            o = e;
        }
        double mx;
        const double rms = fit_rmsd(st->xyz + rlo, st->xyz + lo, n, cell, &mx);
        int b = 0; while (rms > edge[b]) ++b; mol_rms[b]++; mat_rms[b] += n;
    }
    printf("\nfit of repeated large molecules (> %d atoms) to their reference: %llu chunks, %llu atoms (references %llu, not runs %llu); mean chunk rmsd %.3f A\n",
           MD_RENDER_MOL_SMALL, (unsigned long long)chunks, (unsigned long long)atoms, (unsigned long long)refs, (unsigned long long)skipped, chunks ? sum_rms / chunks : 0.0);
    printf("  %10s %12s %12s %14s %14s\n", "up to A", "chunk rmsd", "chunk max", "atoms by max", "molecule rmsd (atoms)");
    for (int b = 0; b < NB; ++b) {
        char lab[16]; if (edge[b] > 1e29) snprintf(lab, sizeof lab, "more"); else snprintf(lab, sizeof lab, "%.2f", edge[b]);
        printf("  %10s %11.1f%% %11.1f%% %13.1f%% %13.1f%%\n", lab, chunks ? 100.0 * ch_rms[b] / chunks : 0.0, chunks ? 100.0 * ch_max[b] / chunks : 0.0,
               atoms ? 100.0 * at_max[b] / atoms : 0.0, atoms ? 100.0 * mat_rms[b] / atoms : 0.0);
    }
    (void)mol_rms;
    free(mols);
}

static bool load(md_system_t* sys, md_system_state_t* st, md_str_t path) {
    if (md_str_ends_with(path, MD_STR_LIT(".gro"))) return md_gro_system_init_from_file(sys, st, path, NULL);
    if (md_str_ends_with(path, MD_STR_LIT(".pdb"))) return md_pdb_system_init_from_file(sys, st, path, NULL);
    if (md_str_ends_with(path, MD_STR_LIT(".cif"))) return md_mmcif_system_init_from_file(sys, st, path, NULL);
    if (md_str_ends_with(path, MD_STR_LIT(".tpr"))) return md_tpr_system_init_from_file(sys, st, path, NULL);
    return false;
}

// Replicas (--replica): each structure's reference molecule as a system of its own (a template), planned alone;
// every molecule as (template, transform). What the templates hold against the full plan, the instance records, and
// how far a rigid copy is from each molecule (the whole molecule fitted onto its reference: up to 2000 sampled a
// structure).
static int cmp_f64(const void* a, const void* b) { const double x = *(const double*)a, y = *(const double*)b; return x < y ? -1 : x > y; }
static void replica_report(const md_system_t* sys, const md_system_state_t* st) {
    const md_molecule_data_t* m = &sys->molecule;
    if (!m->count || !m->structure_idx) { printf("replica: no structures\n"); return; }
    double cell[3] = { 0, 0, 0 };
    if (st->unitcell.flags & MD_UNITCELL_ORTHO) { cell[0] = st->unitcell.x; cell[1] = st->unitcell.y; cell[2] = st->unitcell.z; }
    const size_t S = m->structure_count;
    size_t* mols = calloc(S, sizeof(size_t));
    for (size_t i = 0; i < m->count; ++i) if (m->structure_idx[i] >= 0) mols[m->structure_idx[i]]++;
    uint64_t topo_sum = 0, dyn_sum = 0, tatoms = 0, units = 0;
    printf("replica: per structure (template: its reference molecule planned alone; fit: rigid, whole molecule, A)\n");
    printf("  %6s %9s %7s %10s %10s %8s %8s %8s %8s\n", "struct", "molecules", "atoms", "topo KB", "frame KB", "rms med", "rms p95", "rms max", "atom max");
    for (size_t s = 0; s < S; ++s) {
        const size_t ri = (size_t)m->structure_ref[s];
        const uint32_t rbeg = m->offset[ri], n = m->offset[ri + 1] - rbeg;
        int32_t* at = malloc((size_t)n * 4);
        int32_t rlo = INT32_MAX;     /* the molecules contiguous, in their reference's order: by atom */
        for (uint32_t k = 0; k < n; ++k) { const int32_t a = md_system_molecule_slot_atom(sys, rbeg + k); rlo = a < rlo ? a : rlo; }
        for (uint32_t k = 0; k < n; ++k) at[k] = rlo + (int32_t)k;
        md_allocator_i* ta = md_vm_arena_create(MD_GIGABYTES(1));
        md_system_t ts = { .alloc = ta };
        uint64_t tb = 0, db = 0;
        const bool ex = md_system_extract(&ts, sys, at, n);
        if (!ex) printf("  replica: structure %zu: its reference could not be extracted\n", s);
        if (ex) {
            md_system_state_t tst = { .alloc = ta };
            md_system_state_init(&tst, n);
            for (uint32_t k = 0; k < n; ++k) tst.xyz[k] = st->xyz[at[k]];
            tst.unitcell = st->unitcell;
            md_system_infer(&ts, &tst, NULL);
            md_temp_scope_t temp = md_temp_begin();
            md_render_mol_plan_t pl;
            if (md_render_mol_plan(&pl, &ts, NULL, temp)) { tb = pl.size; db = pl.layout.dynamic_size; }
            md_temp_end(temp);
        }
        md_vm_arena_destroy(ta);
        topo_sum += tb; dyn_sum += db; tatoms += n; units += mols[s];
        // the fit: molecules of this structure, every k-th
        const size_t step = mols[s] > 2000 ? mols[s] / 2000 : 1;
        double* rms = malloc((mols[s] / step + 2) * sizeof(double));
        size_t nr = 0, seen = 0;
        double atom_max = 0;
        md_float3_t* ref = malloc((size_t)n * 12); md_float3_t* cur = malloc((size_t)n * 12);
        for (uint32_t k = 0; k < n; ++k) ref[k] = st->xyz[at[k]];
        for (uint32_t k = 1; k < n; ++k) for (int d = 0; d < 3; ++d) if (cell[d] > 0) {
            float* r = &ref[k].x + d; const float r0 = (&ref[0].x)[d];
            *r -= (float)(cell[d] * round((*r - r0) / cell[d]));
        }
        md_float3_t c0 = {0,0,0};
        for (uint32_t k = 0; k < n; ++k) { c0.x += ref[k].x; c0.y += ref[k].y; c0.z += ref[k].z; }
        c0.x /= n; c0.y /= n; c0.z /= n;
        for (size_t i = 0; i < m->count && n > 1; ++i) {
            if (m->structure_idx[i] != (int32_t)s || i == ri) continue;
            if ((seen++ % step) != 0) continue;
            const uint32_t beg = m->offset[i];
            if (m->offset[i + 1] - beg != n) continue;
            int32_t lo = INT32_MAX;
            for (uint32_t k = 0; k < n; ++k) { const int32_t a = md_system_molecule_slot_atom(sys, beg + k); lo = a < lo ? a : lo; }
            for (uint32_t k = 0; k < n; ++k) cur[k] = st->xyz[lo + (int32_t)k];
            for (uint32_t k = 1; k < n; ++k) for (int d = 0; d < 3; ++d) if (cell[d] > 0) {
                float* r = &cur[k].x + d; const float r0 = (&cur[0].x)[d];
                *r -= (float)(cell[d] * round((*r - r0) / cell[d]));
            }
            md_float3_t c1 = {0,0,0};
            for (uint32_t k = 0; k < n; ++k) { c1.x += cur[k].x; c1.y += cur[k].y; c1.z += cur[k].z; }
            c1.x /= n; c1.y /= n; c1.z /= n;
            const md_float3_t* xyz[2] = { ref, cur };
            const md_float3_t com[2] = { c0, c1 };
            md_float3x3_t R = md_float3x3_optimal_rotation(xyz, NULL, NULL, n, com);
            double best = 1e30, bmax = 0;
            for (int tr = 0; tr < 2; ++tr) {
                const md_float3x3_t A = tr ? md_float3x3_transpose(R) : R;
                double s2 = 0, mx = 0;
                for (uint32_t k = 0; k < n; ++k) {
                    const md_float3_t d = { ref[k].x - c0.x, ref[k].y - c0.y, ref[k].z - c0.z };
                    const md_float3_t r = md_float3x3_mul_float3(A, d);
                    const double dx = r.x + c1.x - cur[k].x, dy = r.y + c1.y - cur[k].y, dz = r.z + c1.z - cur[k].z;
                    const double e2 = dx * dx + dy * dy + dz * dz;
                    s2 += e2; mx = e2 > mx ? e2 : mx;
                }
                if (s2 < best) { best = s2; bmax = mx; }
            }
            rms[nr++] = sqrt(best / n);
            atom_max = fmax(atom_max, sqrt(bmax));
        }
        qsort(rms, nr, sizeof(double), cmp_f64);
        if (mols[s] * (uint64_t)n >= 500000 || s < 1)
            printf("  %6zu %9zu %7u %10.1f %10.1f %8.2f %8.2f %8.2f %8.2f\n", s, mols[s], n, tb / 1024.0, db / 1024.0,
                   nr ? rms[nr / 2] : 0.0, nr ? rms[(size_t)(nr * 0.95)] : 0.0, nr ? rms[nr - 1] : 0.0, atom_max);
        free(rms); free(ref); free(cur); free(at);
    }
    printf("  (structures covering under 500k atoms not listed)\n");
    printf("replica: %zu templates of %llu atoms: topologies %.1f MB, per-frame blocks %.1f MB; %llu units: instance records %.1f MB at 28 B (%.1f MB at 64 B)\n",
           S, (unsigned long long)tatoms, topo_sum / 1048576.0, dyn_sum / 1048576.0, (unsigned long long)units, units * 28.0 / 1048576.0, units * 64.0 / 1048576.0);
    free(mols);
}

int main(int argc, char** argv) {
    bool infer = true, trim = false, heap = false, profile = false, plan = false, kinds = false, fit = false, topo = false, replica = false;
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
        else if (!strcmp(argv[i], "--fit")) fit = true;
        else if (!strcmp(argv[i], "--replica")) replica = true;
        else if (!strcmp(argv[i], "--topo")) { topo = true; plan = true; }
        else if (!strcmp(argv[i], "--threads") && i + 1 < argc) threads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--max-atoms") && i + 1 < argc) max_atoms = strtoull(argv[++i], NULL, 10);
        else if (nf < 2) files[nf++] = argv[i];
    }
    if (!nf) { fprintf(stderr, "usage: md_sys_census [--no-infer] [--trim] [--heap] [--profile] [--plan] [--topo] [--fit] [--replica] [--threads n] [--max-atoms n] file [supplement.psf|.top|.itp]\n"); return 1; }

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
    if (fit) fit_report(&sys, &st);
    if (replica) replica_report(&sys, &st);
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
        if (topo) {      // the topology block's arrays by size: each from its offset to the next one's
            struct { char n[48]; uint64_t off, sz; } es[256];
            int ne = 0;
            #define ADD(NAME, ADDR) do { if (ne < 256) { es[ne].off = (uint64_t)(ADDR); snprintf(es[ne].n, sizeof es[ne].n, "%s", NAME); ne++; } } while (0)
            #define ADDK(NAME, ARR, K) for (int k_ = 0; k_ < (K); ++k_) { char nm_[48]; snprintf(nm_, sizeof nm_, "%s[%d]", NAME, k_); ADD(nm_, (ARR)[k_]); }
            ADD("resident", T->resident); ADD("regroups", T->regroups); ADD("atom_type", T->atom_type); ADD("type_radius", T->type_radius);
            ADD("atom_order", T->atom_order); ADD("static_runs", T->static_runs); ADD("atom_cluster_offset", T->atom_cluster_offset);
            ADD("bond_pairs", T->bond_pairs); ADD("bond_ids", T->bond_ids); ADDK("bond_cluster_offset", T->bond_cluster_offset, MD_RENDER_MOL_BOND_KIND_COUNT);
            ADD("backbone_index", T->backbone_index); ADD("backbone_segment", T->backbone_segment); ADD("backbone_carbonyl", T->backbone_carbonyl);
            ADD("backbone_chain", T->backbone_chain); ADD("nucleic_index", T->nucleic_index); ADD("nucleic_segment", T->nucleic_segment);
            ADD("nucleic_face", T->nucleic_face); ADDK("ring_points", T->ring_points, MD_RENDER_MOL_RING_SIZES);
            ADDK("ring_segment", T->ring_segment, MD_RENDER_MOL_RING_SIZES); ADD("stick_points", T->stick_points); ADD("stick_segment", T->stick_segment);
            ADD("gap_points", T->gap_points); ADD("gap_residue", T->gap_residue); ADD("single_bonds", T->single_bonds);
            ADD("lipid_spheres", T->lipid_spheres); ADD("lipid_tubes", T->lipid_tubes); ADD("lipid_slab_profile", T->lipid_slab_profile);
            ADD("lipid_slab_side", T->lipid_slab_side); ADD("derived_run_start", T->derived_run_start); ADD("derived_run_info", T->derived_run_info);
            ADD("derived_run_hint", T->derived_run_hint); ADD("derived_template", T->derived_template); ADD("derived_attr", T->derived_attr);
            ADD("derived_offset", T->derived_offset); ADD("derived_member", T->derived_member); ADD("derived_weight", T->derived_weight);
            ADD("derived_radius", T->derived_radius); ADDK("lod_cluster_offset", T->lod_cluster_offset, MD_RENDER_MOL_LOD_LEVELS);
            ADDK("lod_key", T->lod_key, MD_RENDER_MOL_LOD_LEVELS); ADD("lod_range", T->lod_range); ADD("lod_residue", T->lod_residue);
            ADD("small_tables", T->small_tables); ADD("mixed_point", T->mixed_point);
            ADD("orders.order_atoms", T->orders.order_atoms); ADD("orders.order_id", T->orders.order_id); ADD("orders.order_ref", T->orders.order_ref);
            ADD("orders.order_points", T->orders.order_points); ADDK("orders.aromatic_atoms", T->orders.aromatic_atoms, MD_RENDER_MOL_RING_SIZES);
            ADDK("orders.aromatic_points", T->orders.aromatic_points, MD_RENDER_MOL_RING_SIZES);
            ADDK("orders.aromatic_id", T->orders.aromatic_id, MD_RENDER_MOL_RING_SIZES); ADD("orders.partner_atoms", T->orders.partner_atoms);
            ADD("orders.partner_points", T->orders.partner_points); ADD("orders.partner_id", T->orders.partner_id); ADD("orders.partner_ref", T->orders.partner_ref);
            ADD("orders.side", T->orders.side);
            #undef ADDK
            #undef ADD
            for (int i = 1; i < ne; ++i) for (int j = i; j > 0 && es[j].off < es[j - 1].off; --j) { __typeof__(es[0]) t = es[j]; es[j] = es[j - 1]; es[j - 1] = t; }
            for (int i = 0; i < ne; ++i) {
                uint64_t next = pl.size;
                for (int j = i + 1; j < ne; ++j) if (es[j].off > es[i].off) { next = es[j].off; break; }
                es[i].sz = next - es[i].off;
                if (i + 1 < ne && es[i + 1].off == es[i].off) es[i].sz = 0;    // absent ones share an offset: the last takes it
            }
            for (int i = 1; i < ne; ++i) for (int j = i; j > 0 && es[j].sz > es[j - 1].sz; --j) { __typeof__(es[0]) t = es[j]; es[j] = es[j - 1]; es[j - 1] = t; }
            printf("  topology by array:\n");
            for (int i = 0; i < ne && es[i].sz; ++i)
                printf("    %-30s %9.1f MB %6.2f B an atom\n", es[i].n, es[i].sz / 1048576.0, (double)es[i].sz / (double)sys.atom.count);
        }
        md_temp_end(temp);
        return 0;
    }
    census(&sys);
    molecules(&sys);
    return 0;
}
