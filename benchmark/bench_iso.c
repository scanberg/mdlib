// md_benchmark iso: the GPU isosurfaces of a density given as its tiles (md_gto_iso_field_create_dmat), as viamd makes
// them for a large system: the tiles built on the host from the density's orbitals (md_gto_dmat_build, cutoff 1e-6,
// margin 1 bohr) and uploaded (md_gto_gpu_dmat_upload), the field reading them in the D form. Per file:
//
//   tiles     their device memory: the tiles, and the index of the tile pairs (gto_dmat_common.slang), against what a
//             table of every tile pair would be (nt^2 words)
//   density   the set's creation, the meshes at --iso (two values, one set, as viamd's), and --points points evaluated
//   elf       ELF of the same tiles (md_gto_iso_field_create_elf with tau NULL): a mesh at --elf-iso (no points: a
//             composite's set is for extraction only)
//   lol       LOL of the same tiles, at --lol-iso
//   orbital   the highest occupied orbital at --orbital-iso, both signs (md_gto_iso_field_create)
//   panels    the 16 orbitals about the gap, as viamd's Orbital Grid shows them: all in one set, and in a set each, one
//             after the other
//   frame     the highest occupied orbital as a frame of a trajectory makes it: the field, the set and the mesh from
//             positions and coefficients on the host, and all of it destroyed, under one clock with no sync in between. The
//             atoms move by up to 0.02 bohr from run to run (a fixed sequence)
//
// --copies n: the frame of a larger system too, n copies of the file's side by side in a cube: the orbital in the first
// copy alone (what the size of the system costs a mesh that stays as it is), and in every one (n meshes in one).
//
// --profile: the frame's GPU time by kernel (md_gpu_stream_profile: timestamps, no waits added), and the frame split into
// the host's time before the first submission, the time the GPU was busy, and the rest (round trips, idle).
//
// --save folder writes the meshes of every case that runs (the frame's at the atoms' own places), --check folder compares
// with those: not by the order of the vertices and triangles, which atomics may change from run to run. The frame's mesh is
// made and compared --reps times, the others' once.
//
// The orbitals: their fields' creation (each at a new geometry too: what a frame of a trajectory costs with the set's), the
// set's, the meshes' time, and the stages' of a second extraction (each waited for: longer than without).
//
// ELF and LOL run with every corner evaluated and with the corner model (md_gto_iso_gpu_switches_t.corner_model), the two
// in turn within each repetition, from one set: the meshes' time, then the corners' and the whole extraction's with the
// stages timed (each waited for: longer than without), and whether the two meshes have as many vertices and triangles.
//
// Each runs once untimed (the kernels' creation, the driver's compilation), then --reps times, best and median shown.
// The extraction settings are viamd's (iso_meshes.cpp: 8 projection and 3 relaxation iterations, edges split where
// the surface is 0.05 cells off, cells of --cell).
//
//   md_benchmark iso [--cell bohr] [--iso a,b] [--elf-iso v] [--lol-iso v] [--orbital-iso v] [--points n]
//                    [--only density,elf,lol,orbital,panels,frame] [--copies n] [--profile] [--save folder] [--check folder] [file ...]
//
// GTO_DMAT_INDEX=levels (or table) in the environment forces the tile pairs' index's format, which is otherwise a table
// up to 65536 AOs and two levels past them: to time the two levels on a file small enough to compare.

#include "bench.h"

#if MD_ENABLE_GPU
#include "bench_qm.h"

#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_common.h>
#include <core/md_file.h>
#include <core/md_os.h>
#include <core/md_sort.h>
#include <md_gto.h>
#include <md_gto_dmat.h>
#include <md_gto_iso.h>
#include <md_qm.h>

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PROJECT_ITERATIONS 8    // viamd's (iso_meshes.cpp)
#define RELAX_ITERATIONS   3
#define SPLIT_CELLS        0.05

typedef struct opts_t {
    double cell, iso[2], elf_iso, lol_iso, orbital_iso;
    size_t num_points;
    int copies;
    bool profile;
    const char *save, *check;       // folders of meshes, or NULL
    const char* file;               // the current one's name
} opts_t;

// ---------------------------------------------------------------------------
// Meshes compared with saved ones
// ---------------------------------------------------------------------------

// A mesh on the host
typedef struct mesh_t {
    uint32_t num_vert, num_idx;
    float *pos, *nrm;           // float4 per vertex
    uint32_t* idx;
} mesh_t;

static void mesh_alloc(mesh_t* m, uint32_t num_vert, uint32_t num_idx, md_allocator_i* alloc) {
    m->num_vert = num_vert;
    m->num_idx  = num_idx;
    m->pos = md_alloc(alloc, sizeof(float) * 4 * ((size_t)num_vert + 1));
    m->nrm = md_alloc(alloc, sizeof(float) * 4 * ((size_t)num_vert + 1));
    m->idx = md_alloc(alloc, sizeof(uint32_t) * ((size_t)num_idx + 1));
}

// Saved as: vertices, indices, then the three arrays
static bool mesh_save(const mesh_t* m, md_str_t path) {
    md_file_t file = {0};
    if (!md_file_open(&file, path, MD_FILE_WRITE | MD_FILE_CREATE | MD_FILE_TRUNCATE)) return false;
    const uint32_t head[2] = { m->num_vert, m->num_idx };
    const size_t bv = sizeof(float) * 4 * m->num_vert, bi = sizeof(uint32_t) * m->num_idx;
    const bool ok = md_file_write(file, head, sizeof(head)) == sizeof(head) && md_file_write(file, m->pos, bv) == bv
                 && md_file_write(file, m->nrm, bv) == bv && md_file_write(file, m->idx, bi) == bi;
    md_file_close(&file);
    return ok;
}

static bool mesh_load(mesh_t* m, md_str_t path, md_allocator_i* alloc) {
    md_file_t file = {0};
    if (!md_file_open(&file, path, MD_FILE_READ)) return false;
    uint32_t head[2];
    bool ok = md_file_read(file, head, sizeof(head)) == sizeof(head);
    if (ok) {
        mesh_alloc(m, head[0], head[1], alloc);
        const size_t bv = sizeof(float) * 4 * m->num_vert, bi = sizeof(uint32_t) * m->num_idx;
        ok = md_file_read(file, m->pos, bv) == bv && md_file_read(file, m->nrm, bv) == bv && md_file_read(file, m->idx, bi) == bi;
    }
    md_file_close(&file);
    return ok;
}

// What two meshes differ in, the worst over the comparisons made
typedef struct diff_t {
    int      num;               // comparisons
    uint32_t counts;            // of them, those of other vertex or triangle counts
    uint32_t open_edges;        // the most
    uint32_t verts, tris;       // the most without a counterpart, in either mesh
    double   match;             // cells: the furthest vertex from its counterpart
    double   surface;           // cells: the furthest vertex from the other's surface (within a cell of it)
    double   angle;             // rad: the normals, at the counterparts (else against the other's surface)
    uint32_t turned[2];         // the most vertices whose normals are further off than 0.01 and 0.1 rad
} diff_t;

#define MATCH_CELLS 0.02        // a vertex's counterpart is the nearest within this

static float dot3(const float* a, const float* b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

// The point of triangle abc nearest p, as weights of its corners (Ericson, Real-Time Collision Detection 5.1.5)
static void nearest_on_triangle(float w[3], const float* p, const float* a, const float* b, const float* c) {
    float ab[3], ac[3], ap[3], bp[3], cp[3];
    for (int k = 0; k < 3; ++k) { ab[k] = b[k] - a[k]; ac[k] = c[k] - a[k]; ap[k] = p[k] - a[k]; bp[k] = p[k] - b[k]; cp[k] = p[k] - c[k]; }
    const float d1 = dot3(ab, ap), d2 = dot3(ac, ap), d3 = dot3(ab, bp), d4 = dot3(ac, bp), d5 = dot3(ab, cp), d6 = dot3(ac, cp);
    const float va = d3 * d6 - d5 * d4, vb = d5 * d2 - d1 * d6, vc = d1 * d4 - d3 * d2;
    float v, u;     // of b, of c
    if (d1 <= 0 && d2 <= 0) { v = 0; u = 0; }
    else if (d3 >= 0 && d4 <= d3) { v = 1; u = 0; }
    else if (vc <= 0 && d1 >= 0 && d3 <= 0) { v = d1 / (d1 - d3); u = 0; }
    else if (d6 >= 0 && d5 <= d6) { v = 0; u = 1; }
    else if (vb <= 0 && d2 >= 0 && d6 <= 0) { v = 0; u = d2 / (d2 - d6); }
    else if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) { u = (d4 - d3) / ((d4 - d3) + (d5 - d6)); v = 1 - u; }
    else { const float s = va + vb + vc; v = s > 0 ? vb / s : 0; u = s > 0 ? vc / s : 0; }
    w[0] = 1 - v - u; w[1] = v; w[2] = u;
}

// A triangle's corners in one number, the smallest first (the winding kept)
static uint64_t triangle_key(uint32_t a, uint32_t b, uint32_t c) {
    while (a > b || a > c) { const uint32_t t = a; a = b; b = c; c = t; }
    return (uint64_t)a << 42 | (uint64_t)b << 21 | c;
}

// Compares m with ref: every vertex of m against the triangles of ref about it (a hash of cells of size h, each triangle in
// those its box touches), its counterpart the nearest of their corners; then the triangles, by their counterparts
static bool mesh_compare(diff_t* d, const mesh_t* m, const mesh_t* ref, uint32_t open_edges, double cell) {
    const uint32_t nv = m->num_vert, rv = ref->num_vert, nt = m->num_idx / 3, rt = ref->num_idx / 3;
    if (nv >= 1u << 21 || rv >= 1u << 21) return false;     // triangle_key
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    const float h = (float)cell, inv = 1.0f / h;
    uint32_t mask = 1024;
    while (mask < 4 * rt) mask <<= 1;
    mask -= 1;
#define CELL_HASH(x, y, z) (((uint32_t)(x) * 73856093u ^ (uint32_t)(y) * 19349663u ^ (uint32_t)(z) * 83492791u) & mask)
    uint32_t* beg = md_alloc(arena, sizeof(uint32_t) * ((size_t)mask + 2));
    uint32_t* item = NULL;
    md_memset(beg, 0, sizeof(uint32_t) * ((size_t)mask + 2));
    for (int fill = 0; fill < 2; ++fill) {      // counted, then listed
        for (uint32_t t = rt; t-- > 0;) {
            int lo[3], hi[3];
            for (int k = 0; k < 3; ++k) {
                const float a = ref->pos[4 * ref->idx[3 * t] + k], b = ref->pos[4 * ref->idx[3 * t + 1] + k], c = ref->pos[4 * ref->idx[3 * t + 2] + k];
                lo[k] = (int)floorf(MD_MIN(a, MD_MIN(b, c)) * inv);
                hi[k] = (int)floorf(MD_MAX(a, MD_MAX(b, c)) * inv);
            }
            for (int z = lo[2]; z <= hi[2]; ++z) for (int y = lo[1]; y <= hi[1]; ++y) for (int x = lo[0]; x <= hi[0]; ++x) {
                const uint32_t c = CELL_HASH(x, y, z);
                if (fill) item[--beg[c]] = t; else beg[c] += 1;
            }
        }
        if (fill) break;
        uint32_t sum = 0;
        for (uint32_t c = 0; c <= mask; ++c) { sum += beg[c]; beg[c] = sum; }
        beg[mask + 1] = sum;
        item = md_alloc(arena, sizeof(uint32_t) * ((size_t)sum + 1));
    }
    uint32_t* to = md_alloc(arena, sizeof(uint32_t) * ((size_t)nv + 1));        // the counterparts
    uint32_t* hit = md_alloc(arena, sizeof(uint32_t) * ((size_t)rv + 1));       // ref's, how often
    md_memset(hit, 0, sizeof(uint32_t) * ((size_t)rv + 1));
    uint32_t lone = 0, ref_lone = 0, turned[2] = {0};
    for (uint32_t v = 0; v < nv; ++v) {
        const float *p = m->pos + 4 * v, *n = m->nrm + 4 * v;
        const int c[3] = { (int)floorf(p[0] * inv), (int)floorf(p[1] * inv), (int)floorf(p[2] * inv) };
        float best = h * h, best_v = (float)(MATCH_CELLS * MATCH_CELLS) * h * h, bn[3] = {0};
        to[v] = UINT32_MAX;
        for (int dz = -1; dz <= 1; ++dz) for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
            const uint32_t s = CELL_HASH(c[0] + dx, c[1] + dy, c[2] + dz);
            for (uint32_t i = beg[s]; i < beg[s + 1]; ++i) {
                const uint32_t* id = ref->idx + 3 * item[i];
                const float* q[3] = { ref->pos + 4 * id[0], ref->pos + 4 * id[1], ref->pos + 4 * id[2] };
                float w[3], e[3];
                nearest_on_triangle(w, p, q[0], q[1], q[2]);
                for (int k = 0; k < 3; ++k) e[k] = w[0] * q[0][k] + w[1] * q[1][k] + w[2] * q[2][k] - p[k];
                if (dot3(e, e) < best) {
                    best = dot3(e, e);
                    for (int k = 0; k < 3; ++k) bn[k] = w[0] * ref->nrm[4 * id[0] + k] + w[1] * ref->nrm[4 * id[1] + k] + w[2] * ref->nrm[4 * id[2] + k];
                }
                for (int j = 0; j < 3; ++j) {
                    for (int k = 0; k < 3; ++k) e[k] = q[j][k] - p[k];
                    if (dot3(e, e) < best_v) { best_v = dot3(e, e); to[v] = id[j]; }
                }
            }
        }
        if (to[v] != UINT32_MAX) {
            hit[to[v]] += 1;
            md_memcpy(bn, ref->nrm + 4 * to[v], sizeof(bn));
            d->match = MD_MAX(d->match, sqrt(best_v) / h);
        } else {
            lone += 1;
        }
        d->surface = MD_MAX(d->surface, sqrt(best) / h);
        const float x[3] = { n[1] * bn[2] - n[2] * bn[1], n[2] * bn[0] - n[0] * bn[2], n[0] * bn[1] - n[1] * bn[0] };
        const double angle = atan2(sqrt(dot3(x, x)), dot3(n, bn));
        d->angle = MD_MAX(d->angle, angle);
        turned[0] += angle > 0.01;
        turned[1] += angle > 0.1;
    }
    for (int k = 0; k < 2; ++k) d->turned[k] = MD_MAX(d->turned[k], turned[k]);
    for (uint32_t v = 0; v < rv; ++v) ref_lone += hit[v] != 1;
    // the triangles of each mesh, those with a corner without a counterpart left out, sorted: how many the other has not
    uint64_t* key[2] = { md_alloc(arena, sizeof(uint64_t) * ((size_t)nt + 1)), md_alloc(arena, sizeof(uint64_t) * ((size_t)rt + 1)) };
    uint32_t num = 0, same = 0;
    for (uint32_t t = 0; t < nt; ++t) {
        const uint32_t i0 = to[m->idx[3 * t]], i1 = to[m->idx[3 * t + 1]], i2 = to[m->idx[3 * t + 2]];
        if (i0 != UINT32_MAX && i1 != UINT32_MAX && i2 != UINT32_MAX) key[0][num++] = triangle_key(i0, i1, i2);
    }
    for (uint32_t t = 0; t < rt; ++t) key[1][t] = triangle_key(ref->idx[3 * t], ref->idx[3 * t + 1], ref->idx[3 * t + 2]);
    md_sort_radix_u64(key[0], num);
    md_sort_radix_u64(key[1], rt);
    for (uint32_t i = 0, k = 0; i < num && k < rt;) {
        if (key[0][i] == key[1][k]) { ++same; ++i; ++k; }
        else if (key[0][i] < key[1][k]) ++i;
        else ++k;
    }
    d->num += 1;
    d->counts += nv != rv || nt != rt;
    d->open_edges = MD_MAX(d->open_edges, open_edges);
    d->verts = MD_MAX(d->verts, MD_MAX(lone, ref_lone));
    d->tris = MD_MAX(d->tris, MD_MAX(nt, rt) - same);
    md_arena_allocator_destroy(arena);
    return true;
#undef CELL_HASH
}

// --save, --check: writes the mesh to the folder, or compares it with the one there. label: the case's name in the file's.
// diff: collects over several (printed with diff_print), or NULL to print this one
static void diff_print(const char* label, const diff_t* d) {
    printf("  %-18s check: %d compared, %u of other counts, %u open edges | without a counterpart: %u vertices, %u triangles | furthest: vertex %.2g cells, surface %.2g cells, normal %.2g rad (%u over 0.01, %u over 0.1)\n",
           label, d->num, d->counts, d->open_edges, d->verts, d->tris, d->match, d->surface, d->angle, d->turned[0], d->turned[1]);
}

static void mesh_check(bench_t* b, const char* label, const md_gto_iso_gpu_mesh_t* gm, const opts_t* o, diff_t* diff) {
    if (!o->save && !o->check) return;
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    const char* folder = o->check ? o->check : o->save;
    const md_str_t path = md_alloc_printf(arena, "%s/%s %s.mesh", folder, o->file, label);
    mesh_t m, ref = {0};
    mesh_alloc(&m, gm->vertex_count, gm->index_count, arena);
    diff_t one = {0};
    if (!md_gto_iso_gpu_mesh_read_all(b->gpu, gm, m.pos, m.nrm, m.idx)) {
        bench_error(b, "%s: the mesh could not be read back", label);
    } else if (!o->check) {
        if (!mesh_save(&m, path)) bench_error(b, "%s: could not be written", path.ptr);
        else printf("  %-18s saved: %u vertices, %u triangles, %u open edges\n", label, m.num_vert, m.num_idx / 3, gm->open_edges);
    } else if (!mesh_load(&ref, path, arena)) {
        bench_error(b, "%s: no such mesh (--save makes it)", path.ptr);
    } else if (!mesh_compare(diff ? diff : &one, &m, &ref, gm->open_edges, o->cell)) {
        bench_error(b, "%s: more vertices than can be compared", label);
    } else if (!diff) {
        diff_print(label, &one);
    }
    md_arena_allocator_destroy(arena);
}

// ---------------------------------------------------------------------------
// The cases
// ---------------------------------------------------------------------------

static md_gto_iso_gpu_desc_t extract_desc(const opts_t* o) {
    return (md_gto_iso_gpu_desc_t){ .cell_size = o->cell, .project_iterations = PROJECT_ITERATIONS, .relax_iterations = RELAX_ITERATIONS, .split_tol = SPLIT_CELLS * o->cell };
}

// What an extraction's GPU time went to, by kernel: one more of it, timed operation by operation
static void profile_extract(bench_t* b, const md_gto_iso_gpu_set_t* set, const md_gto_iso_gpu_desc_t* gd) {
    enum { MAX_KERNELS = 96, MAX_OPS = 1 << 15 };
    typedef struct { const char* name; double ms; int num; } sum_t;
    md_allocator_i* heap = md_get_heap_allocator();
    md_gpu_timing_t* op = md_alloc(heap, sizeof(md_gpu_timing_t) * MAX_OPS);
    sum_t k[MAX_KERNELS];
    int num = 0;
    double all = 0.0;
    md_gto_iso_gpu_mesh_t m;
    md_gpu_stream_sync(b->gpu);
    md_gpu_stream_profile(b->gpu, true);
    md_gpu_stream_profile_take(b->gpu, op, MAX_OPS);
    const md_tick_t t0 = md_tick_now();
    const bool ok = md_gto_iso_gpu_extract(b->gpu, set, gd, &m);
    const double ms = bench_ms_since(t0);
    const size_t n = md_gpu_stream_profile_take(b->gpu, op, MAX_OPS);
    md_gpu_stream_profile(b->gpu, false);
    for (size_t i = 0; i < n && b->verbose; ++i) printf("    op %zu %s %.3f\n", i, op[i].name, 1.0e3 * op[i].seconds);
    for (size_t i = 0; i < n; ++i) {
        int j = 0;
        while (j < num && strcmp(k[j].name, op[i].name)) ++j;
        if (j == MAX_KERNELS) break;
        if (j == num) k[num++] = (sum_t){ .name = op[i].name };
        k[j].ms += 1.0e3 * op[i].seconds;
        k[j].num += 1;
        all += 1.0e3 * op[i].seconds;
    }
    if (ok) {
        printf("    profiled: %.1f ms, %.1f of it in %zu operations; %u bricks, %u (brick, field) pairs of corners\n", ms, all, n, m.num_bricks, m.num_corner_slots);
        for (int shown = 0; shown < 12 && num; ++shown) {
            int j = 0;
            for (int i = 1; i < num; ++i) if (k[i].ms > k[j].ms) j = i;
            printf("    %-32s %9.3f ms %5.1f %%  %4d operations\n", k[j].name, k[j].ms, 100.0 * k[j].ms / ms, k[j].num);
            k[j] = k[--num];
        }
        md_gto_iso_gpu_mesh_free(b->gpu, &m);
    }
    // and its counts, by another that waits after every step
    static md_gto_iso_gpu_profile_t prof;
    md_gto_iso_gpu_profile_set(&prof);
    if (md_gto_iso_gpu_extract(b->gpu, set, gd, &m)) {
        const char* flood = "flood: finish";
        printf("    %u lattice points evaluated", prof.corner_points);
        for (uint32_t i = 0; i < prof.num_steps; ++i) {
            const md_gto_iso_gpu_profile_step_t* st = &prof.step[i];
            if (!strcmp(st->name, flood)) printf(" in %u bricks of %u rounds", st->items, st->aux);
        }
        if (prof.vgroup_count) printf("; a group of %u vertices lists %.0f AOs", prof.vgroup_size, (double)prof.vgroup_ao_sum / prof.vgroup_count);
        if (prof.cgroup_count) printf(", of %u corners %.0f", prof.cgroup_size, (double)prof.cgroup_ao_sum / prof.cgroup_count);
        printf("; vertices, groups evaluated:");
        for (uint32_t i = 0; i < prof.num_steps; ++i) {
            const md_gto_iso_gpu_profile_step_t* st = &prof.step[i];
            if (!strcmp(st->name, "vertex eval")) printf(" %u (%u)", st->items, st->aux);
        }
        printf("\n");
        md_gto_iso_gpu_mesh_free(b->gpu, &m);
    }
    md_gto_iso_gpu_profile_set(NULL);
    md_free(heap, op, sizeof(md_gpu_timing_t) * MAX_OPS);
}

// One set over fields (the same density's at two isovalues, or ELF): its creation, its meshes, num_pts points of field
// 0 evaluated (none: not timed); each untimed once, then reps times
static void run_set(bench_t* b, const bench_qm_t* q, const md_gto_iso_field_t* const* fields, uint32_t nf, const double* iso,
                      const float* pts, size_t num_pts, const opts_t* o, const char* label) {
    md_gpu_stream_t st = b->gpu;
    md_allocator_i* heap = md_get_heap_allocator();
    bench_times_t t_set = {0}, t_mesh = {0}, t_pts = {0};
    uint32_t verts[2] = {0}, tris = 0;
    float* val  = md_alloc(heap, sizeof(float) * MD_MAX(1, num_pts));
    float* grad = md_alloc(heap, sizeof(float) * 3 * MD_MAX(1, num_pts));
    bool ok = true;
    for (int r = -1; r < b->reps && ok; ++r) {
        md_tick_t t0 = md_tick_now();
        md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(st, &q->basis, q->xyz, 0, fields, nf, heap);
        md_gpu_stream_sync(st);
        const double ts = bench_ms_since(t0);
        if (!set) { ok = false; break; }
        md_gto_iso_gpu_desc_t gd = extract_desc(o);
        for (uint32_t f = 0; f < nf; ++f) gd.iso[f] = iso[f];
        md_gto_iso_gpu_mesh_t m;
        t0 = md_tick_now();
        ok = md_gto_iso_gpu_extract(st, set, &gd, &m);
        const double tm = bench_ms_since(t0);
        if (ok) {
            for (uint32_t f = 0; f < nf && f < 2; ++f) verts[f] = m.vertex_count_of[f][0] + m.vertex_count_of[f][1];
            tris = m.index_count / 3;
            if (r < 0) mesh_check(b, label, &m, o, NULL);
            md_gto_iso_gpu_mesh_free(st, &m);
        }
        t0 = md_tick_now();
        if (num_pts) ok = ok && md_gto_iso_gpu_evaluate(st, set, (const uint32_t[]){0}, 1, pts, 0, num_pts, val, grad);
        const double tp = bench_ms_since(t0);
        if (ok && o->profile && r == b->reps - 1) profile_extract(b, set, &gd);
        md_gto_iso_gpu_set_destroy(st, set);
        md_gpu_stream_sync(st);
        if (r < 0 || !ok) continue;
        bench_add(b, &t_set, ts);
        bench_add(b, &t_mesh, tm);
        if (num_pts) bench_add(b, &t_pts, tp);
    }
    if (ok) {
        printf("  %-8s set %8.1f / %8.1f ms | meshes %8.1f / %8.1f ms (%u", label, bench_best(&t_set), bench_median(&t_set), bench_best(&t_mesh), bench_median(&t_mesh), verts[0]);
        for (uint32_t f = 1; f < nf && f < 2; ++f) printf(" + %u", verts[f]);
        printf(" vertices, %u triangles)", tris);
        if (num_pts) printf(" | %zu points %7.1f / %7.1f ms (%.1f ns a point)", num_pts, bench_best(&t_pts), bench_median(&t_pts), 1.0e6 * bench_median(&t_pts) / (double)num_pts);
        printf("\n");
    } else {
        bench_error(b, "%s: the set, its meshes or its points failed", label);
    }
    md_free(heap, val, sizeof(float) * MD_MAX(1, num_pts));
    md_free(heap, grad, sizeof(float) * 3 * MD_MAX(1, num_pts));
}

// A composite of the tiles (ELF, LOL): its meshes with the corner model off and on, in turn
static void run_composite(bench_t* b, const bench_qm_t* q, const md_gto_dmat_t* ht, md_gto_gpu_dmat_t up, bool elf, double iso, const opts_t* o) {
    md_allocator_i* heap = md_get_heap_allocator();
    md_gpu_stream_t st = b->gpu;
    const char* label = elf ? "elf" : "lol";
    md_gto_iso_field_t* rho = md_gto_iso_field_create_dmat(&q->basis, q->xyz, 0, ht, true, heap);
    md_gto_iso_field_t* f = !rho ? NULL : elf ? md_gto_iso_field_create_elf(rho, NULL, NULL, NULL, 1.0e-6, MD_QM_ELF_D_MIN, heap)
                                              : md_gto_iso_field_create_lol(rho, NULL, NULL, NULL, 1.0e-6, heap);
    if (!f) {
        if (rho) md_gto_iso_field_destroy(rho);
        bench_error(b, "%s: no field", label);
        return;
    }
    md_gto_iso_field_set_gpu_dmat(md_gto_iso_field_composite_density(f, 0), up);
    const md_gto_iso_field_t* fl[1] = { f };
    md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(st, NULL, NULL, 0, fl, 1, heap);
    md_gpu_stream_sync(st);
    md_gto_iso_gpu_switches_t sw0;
    md_gto_iso_gpu_switches(&sw0);
    // [the corner model off, on]
    bench_times_t t_mesh[2] = {0}, t_corners[2] = {0}, t_staged[2] = {0};
    uint32_t nv[2] = {0}, nt[2] = {0}, open_edges[2] = {0};
    bool ok = set != NULL;
    for (int r = -1; r < b->reps && ok; ++r) {
        for (int k = 0; k < 2 && ok; ++k) {
            const int model = (k + (r & 1)) & 1;    // which goes first changes with the repetition
            md_gto_iso_gpu_switches_t sw = sw0;
            sw.corner_model = model == 1;
            md_gto_iso_gpu_switches_set(&sw);
            for (int staged = 0; staged < 2 && ok; ++staged) {
                md_gto_iso_gpu_desc_t gd = extract_desc(o);
                gd.time_stages = staged == 1;
                gd.iso[0] = iso;
                md_gto_iso_gpu_mesh_t m;
                const md_tick_t t0 = md_tick_now();
                ok = md_gto_iso_gpu_extract(st, set, &gd, &m);
                const double t = bench_ms_since(t0);
                if (!ok) break;
                nv[model] = m.vertex_count;
                nt[model] = m.index_count / 3;
                open_edges[model] = m.open_edges;
                if (r >= 0 && staged) {
                    bench_add(b, &t_staged[model], t);
                    bench_add(b, &t_corners[model], 1.0e3 * m.seconds[MD_GTO_ISO_GPU_STAGE_CORNERS]);
                } else if (r >= 0) {
                    bench_add(b, &t_mesh[model], t);
                }
                if (r < 0 && !staged) mesh_check(b, model ? (elf ? "elf model" : "lol model") : label, &m, o, NULL);
                md_gto_iso_gpu_mesh_free(st, &m);
            }
        }
    }
    md_gto_iso_gpu_switches_set(&sw0);
    if (ok) {
        for (int model = 0; model < 2; ++model) {
            printf("  %-3s %.2f corner model %-3s mesh %8.1f / %8.1f ms | stages timed: corners %8.1f / %8.1f of %8.1f / %8.1f ms | %u vertices, %u triangles, %u open edges\n",
                   label, iso, model ? "on" : "off", bench_best(&t_mesh[model]), bench_median(&t_mesh[model]), bench_best(&t_corners[model]), bench_median(&t_corners[model]),
                   bench_best(&t_staged[model]), bench_median(&t_staged[model]), nv[model], nt[model], open_edges[model]);
        }
        printf("           on / off: mesh %.2f, corners %.2f | the meshes %s\n", bench_median(&t_mesh[1]) / bench_median(&t_mesh[0]),
               bench_median(&t_corners[1]) / bench_median(&t_corners[0]), nv[0] == nv[1] && nt[0] == nt[1] ? "alike" : "DIFFER in their counts");
        if (o->profile) {
            md_gto_iso_gpu_desc_t gd = extract_desc(o);
            gd.iso[0] = iso;
            profile_extract(b, set, &gd);
        }
    } else {
        bench_error(b, "%s: %s", label, set ? "the extraction failed" : "no set");
    }
    if (set) md_gto_iso_gpu_set_destroy(st, set);
    md_gto_iso_field_destroy(f);
    md_gpu_stream_sync(st);
}

// num orbitals of rows in sets of per_set each, one set after the other: made, extracted, and extracted again with the
// stages timed
static void run_orbitals(bench_t* b, const bench_qm_t* q, const double* rows, uint32_t num, uint32_t per_set, const opts_t* o, const char* label) {
    enum { MAX = MD_GTO_ISO_GPU_MAX_FIELDS };
    md_allocator_i* heap = md_get_heap_allocator();
    md_gpu_stream_t st = b->gpu;
    static const char* stage_name[MD_GTO_ISO_GPU_STAGE_COUNT] = { "octree", "corners", "nets", "project", "relax", "split", "output" };
    md_gto_iso_field_t* field[MAX] = {0};
    bool ok = num <= MAX;
    bench_times_t t_field = {0}, t_set = {0}, t_mesh = {0}, t_stage[MD_GTO_ISO_GPU_STAGE_COUNT] = {0};
    uint32_t nv = 0, nt = 0;
    for (int r = -1; r < b->reps && ok; ++r) {
        double ms_set = 0.0, ms_mesh = 0.0, ms_stage[MD_GTO_ISO_GPU_STAGE_COUNT] = {0};
        md_tick_t t0 = md_tick_now();
        for (uint32_t k = 0; k < num && ok; ++k) {
            md_gto_iso_field_destroy(field[k]);
            field[k] = md_gto_iso_field_create(&q->basis, q->xyz, 0, rows + k * q->num_ao, heap);
            ok = field[k] != NULL;
        }
        const double ms_field = bench_ms_since(t0);
        nv = nt = 0;
        for (uint32_t f0 = 0; f0 < num && ok; f0 += per_set) {
            const uint32_t nf = MD_MIN(per_set, num - f0);
            t0 = md_tick_now();
            md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(st, &q->basis, q->xyz, 0, (const md_gto_iso_field_t* const*)field + f0, nf, heap);
            md_gpu_stream_sync(st);
            ms_set += bench_ms_since(t0);
            ok = set != NULL;
            for (int staged = 0; staged < 2 && ok; ++staged) {
                md_gto_iso_gpu_desc_t gd = extract_desc(o);
                gd.time_stages = staged == 1;
                for (uint32_t f = 0; f < nf; ++f) gd.iso[f] = o->orbital_iso;
                md_gto_iso_gpu_mesh_t m;
                t0 = md_tick_now();
                ok = md_gto_iso_gpu_extract(st, set, &gd, &m);
                if (!ok) break;
                if (staged) {
                    for (int k = 0; k < MD_GTO_ISO_GPU_STAGE_COUNT; ++k) ms_stage[k] += 1.0e3 * m.seconds[k];
                } else {
                    ms_mesh += bench_ms_since(t0);
                    nv += m.vertex_count;
                    nt += m.index_count / 3;
                    if (r < 0 && f0 == 0) mesh_check(b, label, &m, o, NULL);
                }
                md_gto_iso_gpu_mesh_free(st, &m);
            }
            if (set) md_gto_iso_gpu_set_destroy(st, set);
        }
        if (r < 0 || !ok) continue;
        bench_add(b, &t_field, ms_field);
        bench_add(b, &t_set, ms_set);
        bench_add(b, &t_mesh, ms_mesh);
        for (int k = 0; k < MD_GTO_ISO_GPU_STAGE_COUNT; ++k) bench_add(b, &t_stage[k], ms_stage[k]);
    }
    if (ok) {
        printf("  %-18s fields %7.2f / %7.2f ms | set %7.2f / %7.2f ms | meshes %8.2f / %8.2f ms | %u vertices, %u triangles\n",
               label, bench_best(&t_field), bench_median(&t_field), bench_best(&t_set), bench_median(&t_set), bench_best(&t_mesh), bench_median(&t_mesh), nv, nt);
        printf("  %-18s stages, median ms:", "");
        for (int k = 0; k < MD_GTO_ISO_GPU_STAGE_COUNT; ++k) printf(" %s %.2f", stage_name[k], bench_median(&t_stage[k]));
        printf("\n");
    } else {
        bench_error(b, "%s: a field, a set or its meshes failed", label);
    }
    for (uint32_t k = 0; k < num && k < MAX; ++k) if (field[k]) md_gto_iso_field_destroy(field[k]);
}

// One frame of a trajectory, in ms: total is one clock around all of it, the others the host's time in its parts
typedef struct frame_ms_t {
    double total, field, set, mesh, end;
    double first;       // to the first submission (profiled frames)
} frame_ms_t;

// The orbital's field, set and mesh made of the atoms at xyz, and destroyed. No sync in it. With job the extraction by the
// calls md_gto_iso_gpu_extract makes, to know when it first submits. diff: the mesh compared or saved before the end
static bool run_frame(bench_t* b, const bench_qm_t* q, const float* xyz, const double* row, const opts_t* o, bool job, frame_ms_t* ms, md_gto_iso_gpu_mesh_t* counts, diff_t* diff) {
    md_allocator_i* heap = md_get_heap_allocator();
    md_gpu_stream_t st = b->gpu;
    md_gto_iso_gpu_desc_t gd = extract_desc(o);
    gd.iso[0] = o->orbital_iso;
    md_gto_iso_gpu_mesh_t m = {0};
    bool ok = false;
    md_memset(ms, 0, sizeof(*ms));
    const md_tick_t t0 = md_tick_now();
    md_gto_iso_field_t* field = md_gto_iso_field_create(&q->basis, xyz, 0, row, heap);
    ms->field = bench_ms_since(t0);
    md_tick_t t = md_tick_now();
    md_gto_iso_gpu_set_t* set = field ? md_gto_iso_gpu_set_create(st, &q->basis, xyz, 0, (const md_gto_iso_field_t* const*)&field, 1, heap) : NULL;
    ms->set = bench_ms_since(t);
    t = md_tick_now();
    if (set && job) {
        md_gto_iso_gpu_job_t* j = md_gto_iso_gpu_job_begin(st, set, &gd);
        ms->first = bench_ms_since(t0);
        if (j) {
            md_gto_iso_gpu_job_poll(j, -1.0);
            ok = md_gto_iso_gpu_job_end(j, &m);
        }
    } else if (set) {
        ok = md_gto_iso_gpu_extract(st, set, &gd, &m);
    }
    ms->mesh = bench_ms_since(t);
    if (ok && diff) mesh_check(b, "frame", &m, o, diff);
    *counts = m;        // of it only the counts are read
    t = md_tick_now();
    md_gto_iso_gpu_mesh_free(st, &m);
    if (set) md_gto_iso_gpu_set_destroy(st, set);
    if (field) md_gto_iso_field_destroy(field);
    ms->end   = bench_ms_since(t);
    ms->total = bench_ms_since(t0);
    md_gpu_stream_sync(st);
    return ok;
}

// The atoms, each moved by up to 0.02 bohr
static void move_atoms(float* out, const bench_qm_t* q, uint64_t* rng) {
    for (size_t i = 0; i < 3 * q->num_atoms; ++i) {
        *rng = *rng * 6364136223846793005ull + 1442695040888963407ull;
        const float u = (float)((*rng >> 40) * (1.0 / 16777216.0));
        out[i] = q->xyz[i] + (2.0f * u - 1.0f) * 0.0115f;       // 0.02 / sqrt(3) an axis
    }
}

// The time of each operation of the frames' profiles
typedef struct kernel_t {
    char   name[48];
    int    num;             // in the last frame that had it
    bench_times_t t;        // a frame's
} kernel_t;

static int kernel_by_time(const void* pa, const void* pb) {
    const double a = bench_median(&(*(const kernel_t* const*)pa)->t), b = bench_median(&(*(const kernel_t* const*)pb)->t);
    return (a < b) - (a > b);
}

static void run_profile(bench_t* b, const bench_qm_t* q, const double* row, float* xyz, const opts_t* o) {
    enum { MAX_KERNELS = 96, MAX_OPS = 4096 };
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    md_gpu_stream_t st = b->gpu;
    md_gpu_timing_t* op = md_alloc(arena, sizeof(md_gpu_timing_t) * MAX_OPS);
    kernel_t** kern = md_alloc(arena, sizeof(kernel_t*) * MAX_KERNELS);
    double** seq = md_alloc(arena, sizeof(double*) * MAX_OPS);       // [operation][frame], where every frame has as many
    int num_kern = 0;
    size_t num_ops = 0;
    uint64_t num_subs = 0;
    bool alike = true, ok = true;
    bench_times_t t_total = {0}, t_first = {0}, t_busy = {0}, t_rest = {0}, t_ops = {0};
    uint64_t rng = 0x9e3779b97f4a7c15ull;
    md_gpu_stream_sync(st);
    md_gpu_stream_profile(st, true);
    for (int r = -1; r < b->reps && ok; ++r) {
        frame_ms_t ms;
        md_gto_iso_gpu_mesh_t m;
        move_atoms(xyz, q, &rng);
        md_gpu_stream_profile_take(st, op, MAX_OPS);
        const uint64_t v0 = md_gpu_stream_record(st).value;
        ok = run_frame(b, q, xyz, row, o, true, &ms, &m, NULL);
        const uint64_t v1 = md_gpu_stream_record(st).value;
        const size_t n = md_gpu_stream_profile_take(st, op, MAX_OPS);
        if (r < 0 || !ok) continue;
        double busy = 0.0, sum = 0.0;
        for (uint64_t v = v0 + 1; v <= v1; ++v) {
            double sec = 0.0;
            md_gpu_sync_gpu_seconds((md_gpu_sync_t){ .stream = st, .value = v }, &sec);
            busy += 1.0e3 * sec;
        }
        double k_ms[MAX_KERNELS] = {0};
        int k_num[MAX_KERNELS] = {0};
        for (size_t i = 0; i < n; ++i) {
            int k = 0;
            while (k < num_kern && strcmp(kern[k]->name, op[i].name)) ++k;
            if (k == MAX_KERNELS) { bench_error(b, "--profile: more than %d kernels", MAX_KERNELS); ok = false; break; }
            if (k == num_kern) {
                kern[num_kern++] = md_alloc(arena, sizeof(kernel_t));
                md_memset(kern[k], 0, sizeof(kernel_t));
                md_memcpy(kern[k]->name, op[i].name, sizeof(op[i].name));
                while (kern[k]->t.num < r) bench_add(b, &kern[k]->t, 0.0);      // the frames without it
            }
            k_ms[k] += 1.0e3 * op[i].seconds;
            k_num[k] += 1;
            sum += 1.0e3 * op[i].seconds;
        }
        for (int k = 0; k < num_kern; ++k) {
            bench_add(b, &kern[k]->t, k_ms[k]);
            if (k_num[k]) kern[k]->num = k_num[k];
        }
        alike = alike && (r == 0 || n == num_ops);
        num_ops  = n;
        num_subs = v1 - v0;
        for (size_t i = 0; i < n && alike; ++i) {
            if (r == 0) seq[i] = md_alloc(arena, sizeof(double) * (size_t)b->reps);
            seq[i][r] = 1.0e3 * op[i].seconds;
        }
        bench_add(b, &t_total, ms.total);
        bench_add(b, &t_first, ms.first);
        bench_add(b, &t_busy, busy);
        bench_add(b, &t_rest, ms.total - ms.first - busy);
        bench_add(b, &t_ops, sum);
    }
    md_gpu_stream_profile(st, false);
    if (ok) {
        printf("  %-18s %.3f ms = %.3f host before the first submission + %.3f GPU busy + %.3f the rest | %zu operations (%.3f ms) in %llu submissions\n",
               "frame, profiled", bench_median(&t_total), bench_median(&t_first), bench_median(&t_busy), bench_median(&t_rest), num_ops, bench_median(&t_ops), (unsigned long long)num_subs);
        if (b->verbose && alike) {
            for (size_t i = 0; i < num_ops; ++i) {
                bench_times_t t = { .num = b->reps };
                md_memcpy(t.ms, seq[i], sizeof(double) * (size_t)b->reps);
                printf("    %3zu  %8.4f ms  %s\n", i, bench_median(&t), op[i].name);
            }
        }
        qsort(kern, (size_t)num_kern, sizeof(kern[0]), kernel_by_time);
        for (int k = 0; k < num_kern; ++k) {
            const double t = bench_median(&kern[k]->t);
            printf("    %-32s %8.4f ms %5.1f %%  %3d operations\n", kern[k]->name, t, 100.0 * t / bench_median(&t_total), kern[k]->num);
        }
    } else {
        bench_error(b, "--profile: a frame failed");
    }
    md_arena_allocator_destroy(arena);
}

static void run_frames(bench_t* b, const bench_qm_t* q, const double* row, const opts_t* o, const char* label) {
    float* xyz = md_alloc(q->arena, sizeof(float) * 3 * q->num_atoms);
    frame_ms_t ms;
    md_gto_iso_gpu_mesh_t m = {0};
    if (o->save || o->check) {
        diff_t diff = {0};
        for (int r = 0; r < (o->check ? b->reps : 1); ++r) {
            if (!run_frame(b, q, q->xyz, row, o, false, &ms, &m, &diff)) { bench_error(b, "frame: the field, the set or the mesh failed"); return; }
        }
        if (o->check) diff_print("frame", &diff);
    }
    bench_times_t t[5] = {0};       // the total and its parts, as frame_ms_t has them
    uint64_t rng = 0x9e3779b97f4a7c15ull;
    for (int r = -1; r < b->reps; ++r) {
        move_atoms(xyz, q, &rng);
        if (!run_frame(b, q, xyz, row, o, false, &ms, &m, NULL)) { bench_error(b, "frame: the field, the set or the mesh failed"); return; }
        if (r < 0) continue;
        bench_add(b, &t[0], ms.total);
        bench_add(b, &t[1], ms.field);
        bench_add(b, &t[2], ms.set);
        bench_add(b, &t[3], ms.mesh);
        bench_add(b, &t[4], ms.end);
    }
    printf("  %-18s %7.3f / %7.3f ms, 95 %% under %7.3f | medians: field %.3f, set %.3f, mesh %.3f, destroyed in %.3f ms | %u vertices, %u triangles of %u bricks\n",
           label, bench_best(&t[0]), bench_median(&t[0]), bench_quantile(&t[0], 0.95), bench_median(&t[1]), bench_median(&t[2]), bench_median(&t[3]), bench_median(&t[4]),
           m.vertex_count, m.index_count / 3, m.num_bricks);
    if (o->profile) run_profile(b, q, row, xyz, o);
}

// The frame of copies of q, 8 bohr between their boxes
static void run_copies(bench_t* b, const bench_qm_t* q, const double* row, const opts_t* o) {
    const size_t n = (size_t)o->copies;
    int side = 1;
    while ((size_t)side * side * side < n) ++side;
    bench_qm_t big = { .arena = q->arena, .basis = q->basis, .num_atoms = n * q->num_atoms, .num_ao = n * q->num_ao };
    big.basis.num_shells = (uint32_t)(n * q->basis.num_shells);
    md_gto_shell_t* shells = md_alloc(q->arena, sizeof(md_gto_shell_t) * big.basis.num_shells);
    big.basis.shells = shells;
    big.xyz = md_alloc(q->arena, sizeof(float) * 3 * big.num_atoms);
    double* rows = md_alloc(q->arena, sizeof(double) * big.num_ao);
    for (size_t c = 0; c < n; ++c) {
        const size_t at[3] = { c % side, c / side % side, c / side / side };
        for (size_t i = 0; i < 3 * q->num_atoms; ++i) {
            big.xyz[3 * c * q->num_atoms + i] = q->xyz[i] + (float)at[i % 3] * (q->hi[i % 3] - q->lo[i % 3] + 8.0f);
        }
        for (uint32_t s = 0; s < q->basis.num_shells; ++s) {
            md_gto_shell_t sh = q->basis.shells[s];        // the primitives are the same
            sh.atom_idx += (uint32_t)(c * q->num_atoms);
            shells[c * q->basis.num_shells + s] = sh;
        }
    }
    opts_t oc = *o;
    oc.save = oc.check = NULL;
    for (int all = 0; all < 2; ++all) {
        for (size_t c = 0; c < n; ++c) for (size_t i = 0; i < q->num_ao; ++i) rows[c * q->num_ao + i] = c == 0 || all ? row[i] : 0.0;
        char label[64];
        snprintf(label, sizeof(label), "%zu copies, %s", n, all ? "in all" : "in one");
        run_frames(b, &big, rows, &oc, label);
    }
}

static void run_file(bench_t* b, const bench_file_t* f, opts_t* o) {
    o->file = f->name;
    bench_qm_t q;
    if (!bench_qm_load(b, &q, f)) return;
    md_gpu_stream_t st = b->gpu;
    printf("%s: %zu atoms, %zu AOs, %zu orbitals\n", f->name, q.num_atoms, q.num_ao, q.num_occ);

    double* rows = NULL;
    if (bench_want(b, "frame")) {
        if (bench_qm_orbitals(&rows, &q, 0, 1)) {
            run_frames(b, &q, rows, o, "frame");
            if (o->copies > 1) run_copies(b, &q, rows, o);
        } else {
            bench_error(b, "frame: the file has no orbitals");
        }
    }
    if (bench_want(b, "orbital")) {
        if (bench_qm_orbitals(&rows, &q, 0, 1)) run_orbitals(b, &q, rows, 1, 1, o, "orbital");
        else bench_error(b, "orbital: the file has none");
    }
    if (bench_want(b, "panels")) {
        const uint32_t num = (uint32_t)bench_qm_orbitals(&rows, &q, 7, MD_GTO_ISO_GPU_MAX_FIELDS);
        if (num) {
            run_orbitals(b, &q, rows, num, num, o, "panels, one set");
            run_orbitals(b, &q, rows, num, 1, o, "panels, a set each");
        } else {
            bench_error(b, "panels: the file has no orbitals");
        }
    }
    if (!bench_want(b, "density") && !bench_want(b, "elf") && !bench_want(b, "lol")) {
        printf("\n");
        bench_qm_free(&q);
        return;
    }

    // the tiles, on the host and uploaded, as viamd's density cache makes them
    md_tick_t t0 = md_tick_now();
    md_gto_dmat_t ht;
    bool ok = md_gto_dmat_init(&ht, &(md_gto_dmat_desc_t){ .basis = &q.basis, .atom_xyz = q.xyz, .cutoff = 1.0e-6, .margin = 1.0 }, md_get_heap_allocator())
           && md_gto_dmat_build(&ht, q.rows, q.num_ao, 1, q.weight, q.num_occ, NULL);
    const double t_host = bench_ms_since(t0);
    t0 = md_tick_now();
    md_gto_gpu_dmat_t up = ok ? md_gto_gpu_dmat_upload(st, &ht) : NULL;
    md_gpu_stream_sync(st);
    const double t_up = bench_ms_since(t0);
    if (!up) {
        bench_error(b, "%s: the tiles could not be made", f->name);
        if (ok) md_gto_dmat_free(&ht);
        bench_qm_free(&q);
        return;
    }
    md_gto_gpu_dmat_info_t ti;
    md_gto_gpu_dmat_info(&ti, up);
    const double nt = (double)((q.num_ao + 15) / 16);
    printf("  tiles    %zu of %zu tile pairs: %.1f MB; their index %.2f MB, %s (a table of every pair: %.1f MB); device %.1f MB in all | built on the host in %.0f ms, uploaded in %.0f ms\n",
           ti.num_tiles, ti.num_tiles_total, 1024.0 * (double)ti.num_tiles / 1.0e6, (double)ti.index_bytes / 1.0e6,
           ti.index_format == 0 ? "a table" : "two levels", 4.0 * nt * nt / 1.0e6, (double)ti.bytes / 1.0e6, t_host, t_up);
    printf("           %s\n", ti.revision);

    // points: uniform over the atoms' box and 3 bohr (a fixed sequence)
    float* pts = md_alloc(q.arena, sizeof(float) * 3 * o->num_points);
    uint64_t rng = 0x9e3779b97f4a7c15ull;
    for (size_t i = 0; i < 3 * o->num_points; ++i) {
        rng = rng * 6364136223846793005ull + 1442695040888963407ull;
        const float u = (float)((rng >> 40) * (1.0 / 16777216.0));
        const int k = (int)(i % 3);
        pts[i] = q.lo[k] - 3.0f + u * (q.hi[k] - q.lo[k] + 6.0f);
    }

    if (bench_want(b, "density")) {
        md_gto_iso_field_t* rho = md_gto_iso_field_create_dmat(&q.basis, q.xyz, 0, &ht, true, md_get_heap_allocator());
        if (rho) {
            md_gto_iso_field_set_gpu_dmat(rho, up);
            md_gto_iso_field_set_maxima_at_atoms(rho, true);
            const md_gto_iso_field_t* fl[2] = { rho, rho };
            run_set(b, &q, fl, 2, o->iso, pts, o->num_points, o, "density");
            md_gto_iso_field_destroy(rho);
        } else {
            bench_error(b, "density: no field");
        }
        // and as its orbitals, where the functions are few enough
        rho = q.num_occ <= 1024 ? md_gto_iso_field_create_products(&q.basis, q.xyz, 0, q.rows, NULL, q.weight, q.num_occ, md_get_heap_allocator()) : NULL;
        if (rho) {
            md_gto_iso_field_set_maxima_at_atoms(rho, true);
            const md_gto_iso_field_t* fl[2] = { rho, rho };
            run_set(b, &q, fl, 2, o->iso, pts, o->num_points, o, "density of orbitals");
            md_gto_iso_field_destroy(rho);
        }
    }
    if (bench_want(b, "elf")) run_composite(b, &q, &ht, up, true, o->elf_iso, o);
    if (bench_want(b, "lol")) run_composite(b, &q, &ht, up, false, o->lol_iso, o);
    printf("\n");
    md_gto_gpu_dmat_destroy(st, up);
    md_gpu_stream_sync(st);
    md_gto_dmat_free(&ht);
    bench_qm_free(&q);
}

void bench_iso(bench_t* b) {
    static const char* defaults[] = { "mol.h5", "protein.h5" };
    opts_t o = { .iso = { 0.002, 0.05 } };
    o.cell    = bench_opt_f64 (b, "--cell",    0.20,         "of the lattice, bohr (viamd's Mid; Low 0.30, High 0.12)");
    const int num_iso = bench_opt_list(b, "--iso", o.iso, 2, 2, "the density's two isovalues");
    o.elf_iso = bench_opt_f64 (b, "--elf-iso", 0.8,          "ELF's isovalue");
    o.lol_iso = bench_opt_f64 (b, "--lol-iso", 0.5,          "LOL's isovalue");
    o.orbital_iso = bench_opt_f64(b, "--orbital-iso", 0.05,  "the orbitals'");
    const int num_points = bench_opt_int(b, "--points", 262144, "evaluated, uniform over the atoms' box and 3 bohr");
    o.num_points = (size_t)MD_MAX(num_points, 1);
    o.copies  = bench_opt_int (b, "--copies", 1,             "of the file's system side by side, for the frame of a larger one");
    o.profile = bench_opt_flag(b, "--profile", "the frame's, the density's, ELF's and LOL's GPU time by kernel (--verbose: by operation too)");
    o.save    = bench_opt_str (b, "--save",  NULL,           "folder to write the meshes to");
    o.check   = bench_opt_str (b, "--check", NULL,           "folder of saved meshes to compare with");
    if (num_iso != 2) bench_error(b, "--iso: two values");
    bench_opt_gpu(b);
    bench_opt_files(b, "vlx/", defaults, MD_COUNTOF(defaults));
    if (!bench_begin(b)) return;
    if (!b->gpu) {
        bench_error(b, "no GPU: %s", md_gpu_last_error() ? md_gpu_last_error() : "no adapter");
        return;
    }
    md_gto_gpu_initialize(md_gpu_stream_device(b->gpu));
    md_gto_iso_gpu_initialize(md_gpu_stream_device(b->gpu));
    printf("isosurfaces %s\n", md_gto_iso_gpu_revision());
    printf("tiles: cutoff 1e-6, margin 1 bohr | cells of %.2f bohr, %d projection and %d relaxation iterations | %d timed runs after one untimed, best / median\n\n",
           o.cell, PROJECT_ITERATIONS, RELAX_ITERATIONS, b->reps);
    for (int i = 0; i < b->num_files; ++i) run_file(b, &b->files[i], &o);
    md_gto_iso_gpu_shutdown();
    md_gto_gpu_shutdown();
}

#endif
