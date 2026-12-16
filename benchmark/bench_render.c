/*
md_render_bench: what clusters to cull by, and what md_render costs.

  md_render_bench clusters <structure> [<trajectory>] [--frames N] [--size N]
      CPU only. Loads a system (and a run of it), groups its atoms into
      clusters by several strategies, and reports how tightly each bounds its
      atoms, frame by frame. The measure is what culling pays for: the summed
      surface of the cluster bounding spheres per atom (a bounds test passes
      in proportion to it), and the largest radius (one huge cluster ruins
      occlusion around it).

  md_render_bench gpu [--atoms N[,N...]] [--res WxH] [--reps N] [--small P[,P...]] [--host-grid | --implicit] [--look NAME]
                     [--resident F | --resident-random F] [--mol-order cells [--jitter A]]
      Renders generated scenes (water-like boxes of three-atom molecules, in
      spacefill and licorice, near and far) through md_render, with each of
      the culling and raster options, and times full rasters, resolves and
      masks on the GPU stream, with the cull statistics beside them. By
      default the scene goes through md_render_mol (molecules in random
      order, clustered by md_render_mol_update, which is timed too, and
      the frame pipeline: a frame quantized on the host into GPU-visible
      memory, its upload into a slot of four with and without the regroup
      (and from host memory, for comparison), and the copy from 1, 2 or 4
      resident frames in a periodic box);
      --host-grid sorts and clusters by grid cell on the host instead, and
      --implicit sorts on the host and leaves md_render its runs of 64.
      --look keeps the looks whose name contains NAME ("licorice", "far").
      --resident F plans md_render_mol over that fraction of the molecules,
      one block in file order (as a structure is): what a view costs when the
      rest is not shown. --resident-random F spreads them at random instead,
      the worst case for the host's quantize (a set no representation makes).
      --mol-order cells generates the molecules in md_render_mol's grid-cell
      order instead of at random: the regroup's writes land in order.
      --jitter A then moves each molecule by up to A along each axis: the
      order of the last grouping, regrouped after the molecules moved.
      After each look's first row, one camera raster is profiled pass by
      pass (each pass synced, so each number carries a sync), with the cull
      by phase. MD_BENCH_SEQ=1 adds a sequence of rasters (a camera c0
      twice, c1 = c0 moved by MD_BENCH_SHIFT box widths (0.001), c1 again,
      back to c0) with the cull by phase for each: what a camera move costs
      phase 2.

  md_render_bench compose [--res WxH] [--vol N[,N...]] [--reps N] [--dump PREFIX]
      md_compose over a small molecule inside a volume of N^3 voxels (an
      orbital: two lobes of opposite sign, filling most of the view), timed
      on the GPU (the compose's own submission, md_gpu_sync_gpu_seconds):
      without the volume (then with the key light's shadows too; the ambient
      occlusion is on throughout), with its two isosurfaces (opaque, then
      translucent), its emission (DVR) through a transfer function, and
      both. Default sizes 48 and 96, 1920x1080. --dump writes each case's
      image, PREFIX_<N>_<case>.ppm (tone mapped, sRGB): what was timed.

  md_render_bench mesh [<structure.pdb>] [--atoms N] [--h BOHR] [--px P] [--once PX_PER_A] [--res WxH] [--reps N] [--look NAME] [--prof] [--dump PREFIX]
      What a large triangle mesh costs: the surface of a protein's atoms, the
      first N with --atoms (a Gaussian each, md_gto_iso's isosurface of their
      sum; 1a64 by default, 1486 atoms, 1.8M triangles at the default 0.3 bohr,
      4.0M at 0.2 and 11M at 0.12: viamd's low, mid and high) with a potential
      of its atoms on it, mapped with isolines. The surface is extracted on
      the GPU (md_gto_iso_gpu_extract); --cpu-mesh on the CPU (the double
      precision reference), --gpu-density on the GPU as a density (psi^2,
      the same mesh). Opaque and translucent, whole
      in view and at 50 and 150 pixels per Angstrom at its front, drawn: as it
      is, three vertices a triangle (what md_render did) and sharing them; the
      levels' finest alone, the mesh in compact clusters; the mesh simplified
      once, to a pixel of error at PX_PER_A (50); and its levels of detail
      (md_mesh_lod) at P pixels of error (1), both ways. Per way: the triangles
      drawn and their vertices, the GPU's time of a draw by its own clock
      (md_gpu_stream_profile: median, 10th and 90th percentile) and the host's
      with the sync, the view still (every raster the same) and turning half a
      degree a draw. --prof: each kernel's and pass's GPU time too. --dump
      writes each image, composed. The surface is made on the CPU, first:
      under a minute at 0.3 bohr, minutes at 0.12.

Every run prints the mdlib revision it was built from, first.
*/

#include <md_system.h>
#include <md_system_state.h>
#include <md_hierarchy.h>
#include <md_infer.h>
#include <md_gro.h>
#include <md_pdb.h>
#include <md_xtc.h>
#include <md_trr.h>
#include <md_run.h>
#include <md_io.h>
#include <md_attributes.h>
#include <md_element.h>
#include <md_backbone.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_os.h>
#include <core/md_str.h>

#if MD_ENABLE_GPU
#include <md_render.h>
#include <md_render_mol.h>
#include <md_render_debug.h>
#include <md_compose.h>
#include <core/md_gpu.h>
#include <core/md_mesh_lod.h>
#include <md_gto_iso.h>
#include <md_gto.h>
#include <meshoptimizer.h>
#endif

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "bench_rev.h"                    // MD_BENCH_SOURCE_REV, generated at build time by bench_version.cmake

#define ATOM_RADIUS 1.5                   // added to every cluster radius: a spacefill atom

/* =========================================================================
   Clusters
   ========================================================================= */

typedef struct clusters_t {
    uint32_t  count;
    uint32_t* offset;                     // [count + 1]
    uint32_t* atom;                       // [atoms]
} clusters_t;

typedef struct sys_info_t {
    const md_system_t* sys;
    size_t    n;
    int32_t*  mol_of_atom;                // molecule index, -1 none
    uint32_t* mol_size;                   // atoms per molecule
    uint32_t  small_max;                  // molecules of at most this many atoms diffuse
} sys_info_t;

static void clusters_alloc(clusters_t* c, size_t n) {
    c->count  = 0;
    c->offset = calloc(n + 1, sizeof(uint32_t));
    c->atom   = calloc(n, sizeof(uint32_t));
}

static void clusters_free(clusters_t* c) { free(c->offset); free(c->atom); memset(c, 0, sizeof(*c)); }

/* Greedy packing of units (runs of atoms) into clusters of at most S atoms; a
   unit larger than S is split into chunks of S. */
typedef struct packer_t {
    clusters_t* c;
    uint32_t    S;
    uint32_t    fill;      // atoms in the open cluster
    uint32_t    pos;       // atoms written
} packer_t;

static void pack_close(packer_t* p) {
    if (p->fill) { p->c->count++; p->c->offset[p->c->count] = p->pos; p->fill = 0; }
}

static void pack_unit(packer_t* p, const uint32_t* atoms, uint32_t n) {
    if (n > p->S) {
        pack_close(p);
        for (uint32_t i = 0; i < n; i += p->S) {
            uint32_t m = n - i < p->S ? n - i : p->S;
            memcpy(p->c->atom + p->pos, atoms + i, m * 4); p->pos += m; p->fill = m;
            pack_close(p);
        }
        return;
    }
    if (p->fill + n > p->S) pack_close(p);
    memcpy(p->c->atom + p->pos, atoms, n * 4);
    p->pos += n; p->fill += n;
}

/* A: chunks of S consecutive atoms */
static void build_chunks(clusters_t* c, const sys_info_t* si, uint32_t S) {
    clusters_alloc(c, si->n);
    for (size_t i = 0; i < si->n; ++i) c->atom[i] = (uint32_t)i;
    for (size_t i = 0; i < si->n; i += S) { c->count++; c->offset[c->count] = (uint32_t)(i + S < si->n ? i + S : si->n); }
}

/* B: whole residues, in file order, packed up to S, never across molecules */
static void build_residues(clusters_t* c, const sys_info_t* si, uint32_t S) {
    clusters_alloc(c, si->n);
    packer_t p = { c, S, 0, 0 };
    const md_residue_data_t* r = &si->sys->residue;
    uint32_t* tmp = malloc(si->n * 4);
    int32_t prev_mol = -2;
    if (r->count == 0) { build_chunks(c, si, S); free(tmp); return; }
    for (size_t k = 0; k < r->count; ++k) {
        uint32_t b = r->atom_offset[k], e = r->atom_offset[k + 1];
        int32_t mol = si->mol_of_atom[b];
        if (mol != prev_mol) pack_close(&p);
        prev_mol = mol;
        for (uint32_t i = b; i < e; ++i) tmp[i - b] = i;
        pack_unit(&p, tmp, e - b);
    }
    pack_close(&p);
    free(tmp);
}

/* Periodic helpers: the minimum image of d in a (possibly triclinic) cell */
typedef struct cell_t { bool on; double x, xy, xz, y, yz, z; } cell_t;

static cell_t cell_of(const md_unitcell_t* u) {
    cell_t c = {0};
    if (u && u->x > 0 && u->y > 0 && u->z > 0) {
        c.on = true; c.x = u->x; c.xy = u->xy; c.xz = u->xz; c.y = u->y; c.yz = u->yz; c.z = u->z;
    }
    return c;
}

static void min_image(double d[3], const cell_t* c) {
    if (!c->on) return;
    double fz = round(d[2] / c->z);
    d[0] -= fz * c->xz; d[1] -= fz * c->yz; d[2] -= fz * c->z;
    double fy = round(d[1] / c->y);
    d[0] -= fy * c->xy; d[1] -= fy * c->y;
    double fx = round(d[0] / c->x);
    d[0] -= fx * c->x;
}

static void unit_centroid(double out[3], const md_float3_t* xyz, const uint32_t* atoms, uint32_t n, const cell_t* cell) {
    double r[3] = { xyz[atoms[0]].x, xyz[atoms[0]].y, xyz[atoms[0]].z }, s[3] = {0};
    for (uint32_t i = 0; i < n; ++i) {
        double d[3] = { xyz[atoms[i]].x - r[0], xyz[atoms[i]].y - r[1], xyz[atoms[i]].z - r[2] };
        min_image(d, cell);
        s[0] += d[0]; s[1] += d[1]; s[2] += d[2];
    }
    out[0] = r[0] + s[0] / n; out[1] = r[1] + s[1] / n; out[2] = r[2] + s[2] / n;
    if (cell->on) {     /* into the box, so that Morton codes are of one image */
        double d[3] = { out[0] - 0.5 * cell->x, out[1] - 0.5 * cell->y, out[2] - 0.5 * cell->z };
        min_image(d, cell);
        out[0] = d[0] + 0.5 * cell->x; out[1] = d[1] + 0.5 * cell->y; out[2] = d[2] + 0.5 * cell->z;
    }
}

static uint32_t spread10(uint32_t x) {
    x &= 0x3FF;
    x = (x | (x << 16)) & 0x030000FF;
    x = (x | (x << 8))  & 0x0300F00F;
    x = (x | (x << 4))  & 0x030C30C3;
    x = (x | (x << 2))  & 0x09249249;
    return x;
}

typedef struct unit_t { uint32_t code; uint32_t begin, count; } unit_t;   // atoms in units_atoms[begin..)

static int unit_cmp(const void* a, const void* b) {
    uint32_t x = ((const unit_t*)a)->code, y = ((const unit_t*)b)->code;
    return x < y ? -1 : x > y;
}

/* Morton order of unit centroids, packed up to S. Units: the small molecules
   (only_small), or every residue of a large molecule and every small molecule. */
static void pack_morton(packer_t* p, const sys_info_t* si, const md_float3_t* xyz, const cell_t* cell, bool only_small) {
    const md_system_t* sys = si->sys;
    const md_molecule_data_t* m = &sys->molecule;
    uint32_t* ua = malloc(si->n * 4);
    unit_t* units = malloc((m->count + sys->residue.count + 1) * sizeof(unit_t));
    uint32_t nu = 0, na = 0;
    for (size_t k = 0; k < m->count; ++k) {
        uint32_t b = m->offset[k], e = m->offset[k + 1];
        if (e - b <= si->small_max) {
            units[nu].begin = na; units[nu].count = e - b;
            for (uint32_t s = b; s < e; ++s) ua[na++] = (uint32_t)md_system_molecule_slot_atom(sys, s);
            nu++;
        }
    }
    if (!only_small) {
        const md_residue_data_t* r = &sys->residue;
        for (size_t k = 0; k < r->count; ++k) {
            uint32_t b = r->atom_offset[k], e = r->atom_offset[k + 1];
            int32_t mol = si->mol_of_atom[b];
            if (mol >= 0 && si->mol_size[mol] <= si->small_max) continue;
            units[nu].begin = na; units[nu].count = e - b;
            for (uint32_t i = b; i < e; ++i) ua[na++] = i;
            nu++;
        }
    }
    double lo[3] = { 1e30, 1e30, 1e30 }, hi[3] = { -1e30, -1e30, -1e30 };
    double* cen = malloc((nu + 1) * 3 * sizeof(double));
    for (uint32_t u = 0; u < nu; ++u) {
        unit_centroid(cen + 3 * u, xyz, ua + units[u].begin, units[u].count, cell);
        for (int k = 0; k < 3; ++k) { if (cen[3 * u + k] < lo[k]) lo[k] = cen[3 * u + k]; if (cen[3 * u + k] > hi[k]) hi[k] = cen[3 * u + k]; }
    }
    double ext = fmax(hi[0] - lo[0], fmax(hi[1] - lo[1], hi[2] - lo[2])) + 1e-6;
    for (uint32_t u = 0; u < nu; ++u) {
        uint32_t q[3];
        for (int k = 0; k < 3; ++k) q[k] = (uint32_t)((cen[3 * u + k] - lo[k]) / ext * 1023.0);
        units[u].code = spread10(q[0]) | (spread10(q[1]) << 1) | (spread10(q[2]) << 2);
    }
    qsort(units, nu, sizeof(unit_t), unit_cmp);
    for (uint32_t u = 0; u < nu; ++u) pack_unit(p, ua + units[u].begin, units[u].count);
    pack_close(p);
    free(cen); free(units); free(ua);
}

/* C: hybrid. Large molecules by residues in file order (as B, which stays
   valid over a trajectory: bonds keep it compact); small molecules by Morton
   order of their centroids, at the frame given (rebuilt per frame or not). */
static void build_hybrid(clusters_t* c, const sys_info_t* si, uint32_t S, const md_float3_t* xyz, const cell_t* cell) {
    clusters_alloc(c, si->n);
    packer_t p = { c, S, 0, 0 };
    const md_residue_data_t* r = &si->sys->residue;
    uint32_t* tmp = malloc(si->n * 4);
    int32_t prev_mol = -2;
    for (size_t k = 0; k < r->count; ++k) {
        uint32_t b = r->atom_offset[k], e = r->atom_offset[k + 1];
        int32_t mol = si->mol_of_atom[b];
        if (mol >= 0 && si->mol_size[mol] <= si->small_max) continue;
        if (mol != prev_mol) pack_close(&p);
        prev_mol = mol;
        for (uint32_t i = b; i < e; ++i) tmp[i - b] = i;
        pack_unit(&p, tmp, e - b);
    }
    pack_close(&p);
    free(tmp);
    pack_morton(&p, si, xyz, cell, true);
    /* atoms in no molecule and no residue would be lost: none in practice; checked by the caller */
}

/* E: hybrid with a uniform grid for the small molecules: cells sized for
   about 3/4 of S atoms at the system's density, one cluster per cell (packed
   up to S, so a full cell spills into a second). What a GPU counting sort
   builds in O(n). */
static void build_grid(clusters_t* c, const sys_info_t* si, uint32_t S, const md_float3_t* xyz, const cell_t* cell) {
    clusters_alloc(c, si->n);
    packer_t p = { c, S, 0, 0 };
    const md_system_t* sys = si->sys;
    /* large molecules as in hybrid */
    const md_residue_data_t* r = &sys->residue;
    uint32_t* tmp = malloc(si->n * 4);
    int32_t prev_mol = -2;
    for (size_t k = 0; k < r->count; ++k) {
        uint32_t b = r->atom_offset[k], e = r->atom_offset[k + 1];
        int32_t mol = si->mol_of_atom[b];
        if (mol >= 0 && si->mol_size[mol] <= si->small_max) continue;
        if (mol != prev_mol) pack_close(&p);
        prev_mol = mol;
        for (uint32_t i = b; i < e; ++i) tmp[i - b] = i;
        pack_unit(&p, tmp, e - b);
    }
    pack_close(&p);
    free(tmp);
    /* small molecules: centroids, bounds, cells */
    const md_molecule_data_t* m = &sys->molecule;
    uint32_t nu = 0, small_atoms = 0;
    for (size_t k = 0; k < m->count; ++k) if (m->offset[k + 1] - m->offset[k] <= si->small_max) { nu++; small_atoms += m->offset[k + 1] - m->offset[k]; }
    if (!nu) return;
    uint32_t* mol = malloc(nu * 4);
    double* cen = malloc(nu * 3 * sizeof(double));
    uint32_t* ua = malloc(si->n * 4);
    double lo[3] = { 1e30, 1e30, 1e30 }, hi[3] = { -1e30, -1e30, -1e30 };
    for (size_t k = 0, u = 0; k < m->count; ++k) {
        uint32_t b = m->offset[k], e = m->offset[k + 1];
        if (e - b > si->small_max) continue;
        for (uint32_t s2 = b; s2 < e; ++s2) ua[s2 - b] = (uint32_t)md_system_molecule_slot_atom(sys, s2);
        unit_centroid(cen + 3 * u, xyz, ua, e - b, cell);
        for (int j = 0; j < 3; ++j) { if (cen[3 * u + j] < lo[j]) lo[j] = cen[3 * u + j]; if (cen[3 * u + j] > hi[j]) hi[j] = cen[3 * u + j]; }
        mol[u++] = (uint32_t)k;
    }
    double vol = (hi[0] - lo[0] + 1e-3) * (hi[1] - lo[1] + 1e-3) * (hi[2] - lo[2] + 1e-3);
    double edge = cbrt(0.75 * S * vol / small_atoms);
    uint32_t dim[3];
    for (int j = 0; j < 3; ++j) { dim[j] = (uint32_t)((hi[j] - lo[j]) / edge) + 1; }
    size_t ncell = (size_t)dim[0] * dim[1] * dim[2];
    uint32_t* cnt = calloc(ncell + 1, 4);
    uint32_t* cell_of_u = malloc(nu * 4);
    for (uint32_t u = 0; u < nu; ++u) {
        uint32_t q[3];
        for (int j = 0; j < 3; ++j) { q[j] = (uint32_t)((cen[3 * u + j] - lo[j]) / edge); if (q[j] >= dim[j]) q[j] = dim[j] - 1; }
        cell_of_u[u] = (q[2] * dim[1] + q[1]) * dim[0] + q[0];
        cnt[cell_of_u[u] + 1]++;
    }
    for (size_t i = 0; i < ncell; ++i) cnt[i + 1] += cnt[i];
    uint32_t* order = malloc(nu * 4);
    uint32_t* fill = calloc(ncell, 4);
    for (uint32_t u = 0; u < nu; ++u) order[cnt[cell_of_u[u]] + fill[cell_of_u[u]]++] = u;
    for (size_t ci = 0; ci < ncell; ++ci) {
        for (uint32_t j = cnt[ci]; j < cnt[ci + 1]; ++j) {
            uint32_t k = mol[order[j]], b = m->offset[k], e = m->offset[k + 1];
            for (uint32_t s2 = b; s2 < e; ++s2) ua[s2 - b] = (uint32_t)md_system_molecule_slot_atom(sys, s2);
            pack_unit(&p, ua, e - b);
        }
        pack_close(&p);
    }
    free(mol); free(cen); free(ua); free(cnt); free(cell_of_u); free(order); free(fill);
}

/* D: everything spatial (residues of large molecules and small molecules, Morton order) */
static void build_morton(clusters_t* c, const sys_info_t* si, uint32_t S, const md_float3_t* xyz, const cell_t* cell) {
    clusters_alloc(c, si->n);
    packer_t p = { c, S, 0, 0 };
    pack_morton(&p, si, xyz, cell, false);
}

typedef struct quality_t {
    double area_per_atom;    // sum of 4 pi r^2 over clusters / atoms
    double mean_r, p95_r, max_r;
    uint32_t clusters;
    uint32_t atoms;
} quality_t;

static int dcmp(const void* a, const void* b) { double x = *(const double*)a, y = *(const double*)b; return x < y ? -1 : x > y; }

static quality_t evaluate(const clusters_t* c, const md_float3_t* xyz, const cell_t* cell) {
    quality_t q = {0};
    double* rad = malloc((c->count + 1) * sizeof(double));
    double area = 0, sum = 0;
    for (uint32_t k = 0; k < c->count; ++k) {
        uint32_t b = c->offset[k], e = c->offset[k + 1];
        double cen[3];
        /* the centroid of the cluster's atoms, each at its image nearest the first */
        double r0[3] = { xyz[c->atom[b]].x, xyz[c->atom[b]].y, xyz[c->atom[b]].z }, s[3] = {0};
        for (uint32_t i = b; i < e; ++i) {
            double d[3] = { xyz[c->atom[i]].x - r0[0], xyz[c->atom[i]].y - r0[1], xyz[c->atom[i]].z - r0[2] };
            min_image(d, cell);
            s[0] += d[0]; s[1] += d[1]; s[2] += d[2];
        }
        for (int j = 0; j < 3; ++j) cen[j] = r0[j] + s[j] / (e - b);
        double r = 0;
        for (uint32_t i = b; i < e; ++i) {
            double d[3] = { xyz[c->atom[i]].x - cen[0], xyz[c->atom[i]].y - cen[1], xyz[c->atom[i]].z - cen[2] };
            min_image(d, cell);
            double l = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
            if (l > r) r = l;
        }
        r += ATOM_RADIUS;
        rad[k] = r;
        area += 4.0 * MD_PI * r * r;
        sum += r;
        q.atoms += e - b;
    }
    qsort(rad, c->count, sizeof(double), dcmp);
    q.clusters = c->count;
    q.area_per_atom = q.atoms ? area / q.atoms : 0;
    q.mean_r = c->count ? sum / c->count : 0;
    q.p95_r  = c->count ? rad[(size_t)(0.95 * (c->count - 1))] : 0;
    q.max_r  = c->count ? rad[c->count - 1] : 0;
    free(rad);
    return q;
}

static bool has_ext(const char* path, const char* ext) {
    size_t n = strlen(path), m = strlen(ext);
    return n >= m && strcmp(path + n - m, ext) == 0;
}

static int run_clusters(int argc, char** argv) {
    const char* structure = NULL;
    const char* traj = NULL;
    uint32_t max_frames = 40;
    uint32_t sizes[3] = { 32, 64, 128 };
    uint32_t nsizes = 3;
    for (int i = 0; i < argc; ++i) {
        if (!strcmp(argv[i], "--frames") && i + 1 < argc) max_frames = (uint32_t)atoi(argv[++i]);
        else if (!strcmp(argv[i], "--size") && i + 1 < argc) { sizes[0] = (uint32_t)atoi(argv[++i]); nsizes = 1; }
        else if (!structure) structure = argv[i];
        else traj = argv[i];
    }
    if (!structure) { fprintf(stderr, "usage: md_render_bench clusters <structure> [<trajectory>] [--frames N] [--size N]\n"); return 1; }

    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(4));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    bool ok = false;
    md_str_t path = md_str_from_cstr(structure);
    if (has_ext(structure, ".gro"))      ok = md_gro_system_init_from_file(&sys, &state, path, NULL);
    else if (has_ext(structure, ".pdb")) ok = md_pdb_system_init_from_file(&sys, &state, path, NULL);
    if (!ok) { fprintf(stderr, "could not load %s (gro or pdb)\n", structure); return 1; }
    md_system_infer(&sys, &state, NULL);

    const md_str_t run = MD_STR_LIT("bench");
    size_t num_frames = 1;
    md_system_extract_t* ex = NULL;
    if (traj) {
        md_str_t tp = md_str_from_cstr(traj);
        bool pub = has_ext(traj, ".xtc") ? md_xtc_system_publish_run(&sys, tp, run, MD_RUN_FLAG_DISABLE_CACHE_WRITE)
                 : has_ext(traj, ".trr") ? md_trr_system_publish_run(&sys, tp, run, MD_RUN_FLAG_DISABLE_CACHE_WRITE)
                 : has_ext(traj, ".pdb") ? md_pdb_system_publish_run(&sys, tp, run, MD_RUN_FLAG_DISABLE_CACHE_WRITE) : false;
        if (!pub) { fprintf(stderr, "could not open the run %s\n", traj); return 1; }
        char buf[256];
        const md_attribute_t* t = md_attributes_find(&sys.attributes, md_run_path(buf, sizeof(buf), run, MD_STR_LIT("time")));
        num_frames = t ? t->format.shape[0] : 0;
        const md_str_t paths[] = { MD_STR_LIT("atom/position"), MD_STR_LIT("unitcell") };
        ex = md_system_extract_begin(&sys, run, paths, 2, md_get_heap_allocator());
        if (!ex || !num_frames) { fprintf(stderr, "no frames in %s\n", traj); return 1; }
    }

    sys_info_t si = { .sys = &sys, .n = sys.atom.count, .small_max = 16 };
    si.mol_of_atom = malloc(si.n * sizeof(int32_t));
    si.mol_size    = calloc(sys.molecule.count + 1, sizeof(uint32_t));
    for (size_t i = 0; i < si.n; ++i) si.mol_of_atom[i] = -1;
    size_t small_atoms = 0;
    for (size_t k = 0; k < sys.molecule.count; ++k) {
        uint32_t b = sys.molecule.offset[k], e = sys.molecule.offset[k + 1];
        si.mol_size[k] = e - b;
        for (uint32_t s = b; s < e; ++s) si.mol_of_atom[md_system_molecule_slot_atom(&sys, s)] = (int32_t)k;
        if (e - b <= si.small_max) small_atoms += e - b;
    }

    printf("mdlib %s\n", MD_BENCH_SOURCE_REV);
    printf("%s%s%s: %zu atoms, %zu residues, %zu molecules (%zu atoms in molecules of <= %u atoms), %zu frames%s\n",
           structure, traj ? " + " : "", traj ? traj : "", si.n, sys.residue.count, sys.molecule.count, small_atoms, si.small_max,
           num_frames, num_frames > max_frames ? " (sampled)" : "");
    printf("measure: area = sum over clusters of 4 pi r^2 per atom (A^2), r = bounding sphere + %.1f A; lower is better\n\n", ATOM_RADIUS);

    enum { A_CHUNKS, B_RESIDUES, C_HYBRID_STATIC, C_HYBRID, E_GRID, D_MORTON, NSTRAT };
    const char* names[NSTRAT] = { "chunks (static)", "residues (static)", "hybrid, built once", "hybrid, per frame", "grid, per frame", "morton, per frame" };

    uint32_t nf = num_frames < max_frames ? (uint32_t)num_frames : max_frames;
    for (uint32_t si_ = 0; si_ < nsizes; ++si_) {
        const uint32_t S = sizes[si_];
        printf("cluster size <= %u\n", S);
        printf("  %-20s %9s | %8s %8s %8s %8s | %8s %8s %8s | %9s\n", "strategy", "clusters", "area f0", "mean r", "p95 r", "max r",
               "area end", "p95 end", "max end", "worst area");
        clusters_t st[NSTRAT] = {0};
        quality_t first[NSTRAT], last[NSTRAT];
        double worst[NSTRAT] = {0};
        for (uint32_t fi = 0; fi < nf; ++fi) {
            int64_t frame = nf > 1 ? (int64_t)((double)fi * (num_frames - 1) / (nf - 1)) : 0;
            if (ex && !md_system_extract_frame(ex, frame, &state)) { fprintf(stderr, "frame %lld failed\n", (long long)frame); return 1; }
            cell_t cell = cell_of(&state.unitcell);
            for (int s = 0; s < NSTRAT; ++s) {
                bool rebuild = fi == 0 || s == C_HYBRID || s == D_MORTON || s == E_GRID;
                if (rebuild) {
                    clusters_free(&st[s]);
                    switch (s) {
                    case A_CHUNKS:        build_chunks(&st[s], &si, S); break;
                    case B_RESIDUES:      build_residues(&st[s], &si, S); break;
                    case C_HYBRID_STATIC:
                    case C_HYBRID:        build_hybrid(&st[s], &si, S, state.xyz, &cell); break;
                    case D_MORTON:        build_morton(&st[s], &si, S, state.xyz, &cell); break;
                    case E_GRID:          build_grid(&st[s], &si, S, state.xyz, &cell); break;
                    }
                }
                quality_t q = evaluate(&st[s], state.xyz, &cell);
                if (q.atoms != si.n && fi == 0) printf("  (%s covers %u of %zu atoms)\n", names[s], q.atoms, si.n);
                if (fi == 0) first[s] = q;
                last[s] = q;
                if (q.area_per_atom > worst[s]) worst[s] = q.area_per_atom;
            }
        }
        for (int s = 0; s < NSTRAT; ++s) {
            printf("  %-20s %9u | %8.1f %8.2f %8.2f %8.2f | %8.1f %8.2f %8.2f | %9.1f\n", names[s], first[s].clusters,
                   first[s].area_per_atom, first[s].mean_r, first[s].p95_r, first[s].max_r,
                   last[s].area_per_atom, last[s].p95_r, last[s].max_r, worst[s]);
            clusters_free(&st[s]);
        }
        printf("\n");
    }
    if (ex) md_system_extract_end(ex);
    free(si.mol_of_atom); free(si.mol_size);
    md_system_free(&sys);
    return 0;
}

/* =========================================================================
   GPU timings
   ========================================================================= */

#if MD_ENABLE_GPU

typedef enum cluster_src_t {
    SRC_MOL,          /* md_render_mol: the molecules in random order, regrouped by md_render_mol_update */
    SRC_HOST_GRID,    /* sorted by grid cell on the host, a cluster per cell */
    SRC_IMPLICIT,     /* sorted by grid cell on the host, runs of 64 */
} cluster_src_t;

typedef struct scene_t {
    uint32_t      atoms, bonds;
    md_gpu_addr_t pos, rad, bond_idx, color, sel;
    uint32_t      clusters;          /* SRC_HOST_GRID: grid cells */
    md_gpu_addr_t atom_clusters, bond_clusters;
    float         box;            // edge, A
    /* SRC_MOL */
    md_render_mol_topo_t topo;
    md_gpu_addr_t        dyn;            /* with room for velocities */
    float*               host_pos;       /* the positions, for the frames */
    md_bitmask_t         resident;       /* --resident F < 1: the resident atoms */
    bool                 partial;
    double               plan_ms, write_ms;  /* what a new plan costs (a change of the resident set) */
    md_render_mol_plan_t plan;           /* a copy of the plan: written again, the first regroup is again the first */
} scene_t;

typedef struct mol_cell_t { uint32_t cell, m; } mol_cell_t;
static int mol_cell_cmp(const void* a, const void* b) {
    uint32_t x = ((const mol_cell_t*)a)->cell, y = ((const mol_cell_t*)b)->cell;
    return x < y ? -1 : x > y;
}

/* A box of three-atom molecules at the density of water (0.1 atoms / A^3):
   O anywhere, two H at 1 A from it. The molecules are ordered by the grid
   cell of their O, cells sized for about 64 atoms, and each cell is a
   cluster: what md_render_mol builds for solvent. */
/* --mol-order cells: the molecules sorted by the cell of their first atom,
   z, then y, then x (md_render_mol's grid numbering), at about its cell size */
typedef struct mol_key_t { uint64_t key; uint32_t m; } mol_key_t;
static int cmp_mol_key(const void* a, const void* b) {
    const mol_key_t* x = a; const mol_key_t* y = b;
    return x->key < y->key ? -1 : x->key > y->key ? 1 : (x->m < y->m ? -1 : x->m > y->m);
}

static bool scene_make(md_gpu_stream_t s, scene_t* sc, uint32_t molecules, cluster_src_t src, float resident, bool scattered, bool cell_order, float jitter) {
    memset(sc, 0, sizeof(*sc));
    sc->atoms = molecules * 3;
    sc->bonds = molecules * 2;
    sc->box   = (float)cbrt(sc->atoms / 0.1);
    float* pos = malloc((size_t)sc->atoms * 12);
    float* rad = malloc((size_t)sc->atoms * 4);
    uint32_t* idx = malloc((size_t)sc->bonds * 8);
    uint32_t* col = malloc((size_t)sc->atoms * 4);
    uint32_t seed = 7;
    #define RND() (((seed = seed * 1664525u + 1013904223u) >> 8) / 16777216.0f)
    for (uint32_t m = 0; m < molecules; ++m) {
        float o[3] = { RND() * sc->box, RND() * sc->box, RND() * sc->box };
        for (int a = 0; a < 3; ++a) {
            uint32_t i = 3 * m + a;
            float d[3] = { 0, 0, 0 };
            if (a) { d[0] = RND() - 0.5f; d[1] = RND() - 0.5f; d[2] = RND() - 0.5f;
                     float l = sqrtf(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) + 1e-6f; d[0] /= l; d[1] /= l; d[2] /= l; }
            for (int k = 0; k < 3; ++k) pos[3 * i + k] = o[k] + d[k];
            rad[i] = a ? 1.1f : 1.52f;
            col[i] = a ? 0xFFFFFFFFu : 0xFF0000FFu;
        }
        idx[4 * m + 0] = 3 * m; idx[4 * m + 1] = 3 * m + 1;
        idx[4 * m + 2] = 3 * m; idx[4 * m + 3] = 3 * m + 2;
    }
    #undef RND
    if (cell_order) {
        const float e = (float)cbrt(64.0 / 0.1);           /* CELL_TARGET atoms at 0.1 per A^3 */
        const uint64_t d = (uint64_t)(sc->box / e) + 1;
        mol_key_t* k = malloc((size_t)molecules * sizeof(mol_key_t));
        for (uint32_t m = 0; m < molecules; ++m) {
            const float* o = pos + 9 * (size_t)m;          /* atom 0 sits at the origin */
            uint64_t c[3];
            for (int j = 0; j < 3; ++j) { float q = floorf(o[j] / e); c[j] = q < 0 ? 0 : (uint64_t)q; }
            k[m].key = (c[2] * d + c[1]) * d + c[0];
            k[m].m = m;
        }
        qsort(k, molecules, sizeof(mol_key_t), cmp_mol_key);
        float* p2 = malloc((size_t)sc->atoms * 12);
        float* r2 = malloc((size_t)sc->atoms * 4);
        uint32_t* c2 = malloc((size_t)sc->atoms * 4);
        for (uint32_t m = 0; m < molecules; ++m) {
            const uint32_t f = k[m].m;
            memcpy(p2 + 9 * (size_t)m, pos + 9 * (size_t)f, 36);
            memcpy(r2 + 3 * (size_t)m, rad + 3 * (size_t)f, 12);
            memcpy(c2 + 3 * (size_t)m, col + 3 * (size_t)f, 12);
        }
        free(pos); free(rad); free(col); free(k);
        pos = p2; rad = r2; col = c2;
        if (jitter > 0.0f) {
            /* --jitter A: then each molecule moved by up to A along each axis,
               after the sort: the order of a grouping, molecules since moved
               (what a regroup sees at the next) */
            uint32_t js = 12345;
            #define JRND() (((js = js * 1664525u + 1013904223u) >> 8) / 16777216.0f)
            for (uint32_t m = 0; m < molecules; ++m) {
                const float d[3] = { (2.0f * JRND() - 1.0f) * jitter, (2.0f * JRND() - 1.0f) * jitter, (2.0f * JRND() - 1.0f) * jitter };
                for (int a = 0; a < 3; ++a) for (int j = 0; j < 3; ++j) pos[9 * (size_t)m + 3 * a + j] += d[j];
            }
            #undef JRND
        }
    }
    if (src == SRC_MOL) {
        /* A system of waters for md_render_mol: molecules and bonds, nothing else */
        md_system_t sys;
        memset(&sys, 0, sizeof(sys));
        sys.topology_version = 1;
        sys.atom.count = sc->atoms;
        uint32_t* moff = malloc(((size_t)molecules + 1) * 4);
        int32_t*  mats = malloc((size_t)sc->atoms * 4);
        md_atom_pair_t* pairs = malloc((size_t)sc->bonds * sizeof(md_atom_pair_t));
        for (uint32_t m = 0; m <= molecules; ++m) moff[m] = 3 * m;
        for (uint32_t i = 0; i < sc->atoms; ++i) mats[i] = (int32_t)i;
        for (uint32_t b = 0; b < sc->bonds; ++b) { pairs[b].idx[0] = (md_atom_idx_t)idx[2 * b]; pairs[b].idx[1] = (md_atom_idx_t)idx[2 * b + 1]; }
        sys.molecule.count = molecules; sys.molecule.offset = moff; sys.molecule.atom_idx = mats;
        /* two particle types, O and H: the radii come from their table */
        md_particle_type_idx_t* types = malloc((size_t)sc->atoms * sizeof(md_particle_type_idx_t));
        for (uint32_t i = 0; i < sc->atoms; ++i) types[i] = (i % 3) ? 2 : 1;
        float type_radius[3] = { 0.0f, 1.52f, 1.1f };
        sys.atom.type_idx = types;
        sys.atom.type.count = 3; sys.atom.type.radius = type_radius;
        sys.bond.count = sc->bonds; sys.bond.explicit_pairs = pairs;
        /* --resident: that fraction of the molecules, one block in file order
           (as a structure is); --resident-random: spread at random (the worst
           case, a set no representation makes) */
        md_bitset_t rset;
        if (resident < 1.0f) {
            sc->partial  = true;
            sc->resident = md_bitmask_create(0, sc->atoms, md_get_heap_allocator());
            if (scattered) {
                const uint32_t cut = (uint32_t)(resident * 16777216.0f);
                for (uint32_t m = 0; m < molecules; ++m) {
                    if (((m * 2654435761u) >> 8) >= cut) continue;
                    md_bitmask_set_range(&sc->resident, 3 * m, 3 * m + 3);
                }
            } else {
                const uint32_t mb = (uint32_t)(molecules * (1.0f - resident) * 0.5f);
                md_bitmask_set_range(&sc->resident, 3 * mb, 3 * (mb + (uint32_t)(molecules * resident)));
            }
            rset = md_bitmask_view(&sc->resident);
        }
        md_temp_scope_t temp = md_temp_begin();
        md_render_mol_plan_t plan;
        md_tick_t t0 = md_tick_now();
        bool ok = md_render_mol_plan(&plan, &sys, sc->partial ? &rset : NULL, temp);
        md_tick_t t1 = md_tick_now();
        md_gpu_addr_t base = ok ? md_gpu_malloc(s, MD_GPU_MEM_DEVICE, plan.size).gpu : 0;
        ok = ok && base && md_render_mol_write(s, &sc->topo, &plan, base, NULL);
        md_gpu_stream_sync(s);
        sc->plan_ms  = md_tick_to_milliseconds(t1 - t0);
        sc->write_ms = md_tick_to_milliseconds(md_tick_now() - t1);
        if (ok) {
            void* keep = malloc(plan.size);
            if (keep) { memcpy(keep, plan.data, plan.size); sc->plan = plan; sc->plan.data = keep; }
        }
        md_temp_end(temp);
        sc->dyn = ok ? md_gpu_malloc(s, MD_GPU_MEM_DEVICE, sc->topo.dynamic_size_velocity).gpu : 0;
        free(moff); free(mats); free(pairs); free(types);
        if (!ok || !sc->dyn) { free(pos); free(rad); free(idx); free(col); return false; }
    } else {
    /* order by cell (Morton order of the cells), and the clusters */
        const float edge = cbrtf(64.0f / 0.1f);
        uint32_t dim = (uint32_t)(sc->box / edge) + 1;
        mol_cell_t* mc = malloc((size_t)molecules * sizeof(mol_cell_t));
        for (uint32_t m = 0; m < molecules; ++m) {
            uint32_t q[3];
            for (int k = 0; k < 3; ++k) { q[k] = (uint32_t)(pos[9 * m + k] / edge); if (q[k] >= dim) q[k] = dim - 1; }
            uint32_t code = 0;
            for (int bit = 0; bit < 10; ++bit) for (int k = 0; k < 3; ++k) code |= ((q[k] >> bit) & 1u) << (3 * bit + k);
            mc[m].cell = code; mc[m].m = m;
        }
        qsort(mc, molecules, sizeof(mol_cell_t), mol_cell_cmp);
        float* p2 = malloc((size_t)sc->atoms * 12);
        float* r2 = malloc((size_t)sc->atoms * 4);
        uint32_t* c2 = malloc((size_t)sc->atoms * 4);
        uint32_t* aoff = malloc(((size_t)molecules + 1) * 4);
        uint32_t* boff = malloc(((size_t)molecules + 1) * 4);
        uint32_t nc = 0;
        for (uint32_t j = 0; j < molecules; ++j) {
            uint32_t m = mc[j].m;
            if (j == 0 || mc[j].cell != mc[j - 1].cell) { aoff[nc] = 3 * j; boff[nc] = 2 * j; nc++; }
            memcpy(p2 + 9 * j, pos + 9 * m, 36);
            memcpy(r2 + 3 * j, rad + 3 * m, 12);
            memcpy(c2 + 3 * j, col + 3 * m, 12);
        }
        aoff[nc] = sc->atoms; boff[nc] = sc->bonds;
        memcpy(pos, p2, (size_t)sc->atoms * 12); memcpy(rad, r2, (size_t)sc->atoms * 4); memcpy(col, c2, (size_t)sc->atoms * 4);
        sc->clusters = nc;
        sc->atom_clusters = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, ((size_t)nc + 1) * 4).gpu;
        sc->bond_clusters = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, ((size_t)nc + 1) * 4).gpu;
        md_gpu_upload(s, sc->atom_clusters, aoff, ((size_t)nc + 1) * 4);
        md_gpu_upload(s, sc->bond_clusters, boff, ((size_t)nc + 1) * 4);
        free(mc); free(p2); free(r2); free(c2); free(aoff); free(boff);
    }
    uint8_t* sel = calloc(sc->atoms ? sc->atoms : 1, 1);                              // the marks
    for (uint32_t i = 0; i < sc->atoms; i += 97) sel[i] = MD_RENDER_MARK_STATE0;     // about 1 % selected
    sc->pos      = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, (size_t)sc->atoms * 12).gpu;
    /* md_render_mol reads radii from its types and bonds from its topology:
       the scene's own arrays only for the plain batches */
    const bool plain = src != SRC_MOL;
    sc->rad      = plain ? md_gpu_malloc(s, MD_GPU_MEM_DEVICE, (size_t)sc->atoms * 4).gpu : 0;
    sc->bond_idx = plain ? md_gpu_malloc(s, MD_GPU_MEM_DEVICE, (size_t)sc->bonds * 8).gpu : 0;
    sc->color    = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, (size_t)sc->atoms * 4).gpu;
    sc->sel      = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, sc->atoms ? sc->atoms : 1).gpu;
    bool ok = sc->pos && (!plain || (sc->rad && sc->bond_idx)) && sc->color && sc->sel &&
              md_gpu_upload(s, sc->pos, pos, (size_t)sc->atoms * 12) &&
              (!plain || (md_gpu_upload(s, sc->rad, rad, (size_t)sc->atoms * 4) && md_gpu_upload(s, sc->bond_idx, idx, (size_t)sc->bonds * 8))) &&
              md_gpu_upload(s, sc->color, col, (size_t)sc->atoms * 4) && md_gpu_upload(s, sc->sel, sel, sc->atoms ? sc->atoms : 1);
    md_gpu_stream_sync(s);
    if (src == SRC_MOL) sc->host_pos = pos; else free(pos);
    free(rad); free(idx); free(col); free(sel);
    return ok;
}

static void scene_free(md_gpu_stream_t s, scene_t* sc) {
    if (sc->atom_clusters) md_gpu_free(s, sc->atom_clusters);
    if (sc->bond_clusters) md_gpu_free(s, sc->bond_clusters);
    if (sc->topo.base) md_gpu_free(s, sc->topo.base);
    if (sc->dyn) md_gpu_free(s, sc->dyn);
    md_gpu_free(s, sc->pos); md_gpu_free(s, sc->color); md_gpu_free(s, sc->sel);
    if (sc->rad) md_gpu_free(s, sc->rad);
    if (sc->bond_idx) md_gpu_free(s, sc->bond_idx);
    free(sc->host_pos);
    free((void*)sc->plan.data);
    if (sc->partial) md_bitmask_free(&sc->resident);
}

static md_render_camera_t camera_at(const scene_t* sc, float distance_in_boxes, float aspect) {
    md_render_camera_t c;
    memset(&c, 0, sizeof(c));
    const float tan_half = 0.4142f;    /* 45 degrees */
    /* look down -Z at the box centre from in front of its +Z face */
    float cx = 0.5f * sc->box, cy = 0.5f * sc->box, cz = sc->box + distance_in_boxes * sc->box;
    c.view[0] = c.view[5] = c.view[10] = c.view[15] = 1.0f;
    c.view[12] = -cx; c.view[13] = -cy; c.view[14] = -cz;
    c.proj[0] = 1.0f / (tan_half * aspect);
    c.proj[5] = 1.0f / tan_half;
    c.proj[11] = -1.0f;
    c.proj[14] = 0.1f;
    return c;
}

static int cmp_d(const void* a, const void* b) { double x = *(const double*)a, y = *(const double*)b; return x < y ? -1 : x > y; }

/* md_render_mol_update with a hook after each launch: in md_render_mol.c,
   not in its header (it is for this profile only) */
bool md_render_mol_update_hooked(md_render_mol_ctx_t kernels, md_gpu_stream_t stream, const md_render_mol_topo_t* topo,
                                 md_gpu_addr_t dynamic, const md_render_mol_atoms_t* atoms,
                                 md_render_mol_update_flags_t flags, void (*hook)(void* user, const char* pass), void* user);

bool md_render_mol_frame_upload_hooked(md_render_mol_ctx_t kernels, md_gpu_stream_t stream, const md_render_mol_topo_t* topo, md_gpu_addr_t dynamic,
                                       md_render_mol_frames_t* frames, uint32_t slot, const md_render_mol_frame_t* frame,
                                       md_render_mol_update_flags_t flags, void (*hook)(void* user, const char* pass), void* user);

typedef struct pass_prof_t {
    md_gpu_stream_t s;
    md_tick_t       t;
    uint32_t        n;
    const char*     name[32];
    double          ms[32];
} pass_prof_t;

/* Each pass synced and timed on the host: the sync's own cost is in every number */
static void pass_hook(void* user, const char* pass) {
    pass_prof_t* p = user;
    md_gpu_stream_sync(p->s);
    md_tick_t now = md_tick_now();
    if (p->n < 32) { p->name[p->n] = pass; p->ms[p->n] = md_tick_to_milliseconds(now - p->t); p->n++; }
    p->t = now;
}

typedef struct timing_t { double best, median; } timing_t;

/* reps draws of the frame, each after `bump` (a content counter index, or -1 for none), each synced */
static timing_t time_draws(md_gpu_stream_t s, md_render_view_t v, md_render_frame_t* f, int bump, uint32_t reps, md_render_work_t* work) {
    double* t = malloc(reps * sizeof(double));
    md_render_status_t st = {0};
    for (uint32_t r = 0; r < reps; ++r) {
        if (bump >= 0) f->content[bump]++;
        md_tick_t t0 = md_tick_now();
        md_render_view_draw(s, v, f, &st);
        md_gpu_stream_sync(s);
        t[r] = md_tick_to_milliseconds(md_tick_now() - t0);
    }
    if (work) *work = st.work;
    qsort(t, reps, sizeof(double), cmp_d);
    timing_t out = { t[0], t[reps / 2] };
    free(t);
    return out;
}

/* Once a process, before its first measurement: draws for half a second.
   The HD 530 drew the first row 5 to 7 ms slower than the same frame drawn
   later (its clocks coming up), whatever the pipelines' warm-up draws. */
static void warm_up_once(md_gpu_stream_t s, md_render_view_t v, md_render_frame_t* f) {
    static bool warm = false;
    if (warm) return;
    warm = true;
    md_tick_t t0 = md_tick_now();
    while (md_tick_to_milliseconds(md_tick_now() - t0) < 500.0) {
        f->content[MD_RENDER_CONTENT_GEOMETRY]++;
        md_render_view_draw(s, v, f, NULL);
        md_gpu_stream_sync(s);
    }
}

static void print_times(const char* name, double* t, uint32_t reps) {
    qsort(t, reps, sizeof(double), cmp_d);
    printf("%s: %6.2f / %6.2f ms\n", name, t[0], t[reps / 2]);
}

/* The frame pipeline: a frame quantized on the host, uploaded into a slot of
   four (with and without the regroup, which reorders the three others), and
   the copy interpolated from 1, 2 or 4 resident frames. The box is periodic,
   so the minimum image is part of every interpolation. The frame is
   quantized straight into GPU-visible memory and read from there (on
   unified memory, nothing is copied); the upload from host memory, through
   the stream, is timed beside it. */
/* The best of `reps` frame updates from the given slots (velocities when dt) */
static double time_frames(md_gpu_stream_t s, md_render_mol_ctx_t kernels, scene_t* sc, md_render_mol_atoms_t* atoms,
                          uint32_t count, const uint32_t slot[4], float dt, double* t, uint32_t reps) {
    atoms->frame_count = count;
    for (uint32_t k = 0; k < 4; ++k) atoms->frame_slot[k] = slot[k];
    for (uint32_t rr = 0; rr < reps + 2; ++rr) {
        md_render_mol_frame_weights(atoms->frame_w, atoms->frame_dw, count, (rr % 8) / 8.0f, dt, 0.5f);
        md_tick_t t0 = md_tick_now();
        md_render_mol_update(kernels, s, &sc->topo, sc->dyn, atoms, 0, NULL);
        md_gpu_stream_sync(s);
        if (rr >= 2) t[rr - 2] = md_tick_to_milliseconds(md_tick_now() - t0);
    }
    qsort(t, reps, sizeof(double), cmp_d);
    return t[0];
}

static void bench_frames(md_gpu_stream_t s, md_render_mol_ctx_t kernels, scene_t* sc, uint32_t reps) {
    const uint32_t n = sc->atoms;
    float cell[9] = { sc->box, 0, 0, 0, sc->box, 0, 0, 0, sc->box };
    md_gpu_mem_t up = md_gpu_malloc(s, MD_GPU_MEM_HOST_WRITE, md_render_mol_frame_size(&sc->topo));
    uint16_t* host_q = malloc((size_t)n * 6);
    const uint64_t size = md_render_mol_frames_size(&sc->topo, 4);
    md_gpu_addr_t base = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, size).gpu;
    md_render_mol_frames_t fr;
    double* t = malloc((reps + 2) * sizeof(double));
    if (!up.cpu || !base || !host_q || !md_render_mol_frames_init(&fr, &sc->topo, base, 4)) {
        printf("  frames: no memory for %.1f MB\n", size / 1048576.0);
        if (up.gpu) md_gpu_free(s, up.gpu);
        if (base) md_gpu_free(s, base);
        free(host_q); free(t);
        return;
    }
    md_render_mol_frame_t f, fh;
    md_bitset_t rset = sc->partial ? md_bitmask_view(&sc->resident) : md_bitset_range(0, n);
    const md_bitset_t* res = sc->partial ? &rset : NULL;
    for (uint32_t rr = 0; rr < reps; ++rr) {
        md_tick_t t0 = md_tick_now();
        md_render_mol_frame_quantize(&f, up.cpu, sc->host_pos, 0, n, cell, res);
        t[rr] = md_tick_to_milliseconds(md_tick_now() - t0);
    }
    f.q_gpu = up.gpu;
    print_times("frame quantize (host, one thread)   ", t, reps);
    if (sc->partial) {
        /* the read-ahead of a resident set's quantize, by its distance in
           windows of 64 atoms (0: none); the default is 16 */
        const uint32_t ahead[] = { 0, 2, 4, 8, 16, 32, 64 };
        printf("  quantize by read-ahead (windows of 64 atoms):");
        for (size_t ai = 0; ai < sizeof(ahead) / sizeof(ahead[0]); ++ai) {
            md_render_mol_debug_prefetch(ahead[ai]);
            for (uint32_t rr = 0; rr < reps; ++rr) {
                md_tick_t t0 = md_tick_now();
                md_render_mol_frame_quantize(&f, up.cpu, sc->host_pos, 0, n, cell, res);
                t[rr] = md_tick_to_milliseconds(md_tick_now() - t0);
            }
            qsort(t, reps, sizeof(double), cmp_d);
            printf(" %u: %.2f", ahead[ai], t[0]);
        }
        printf(" ms\n");
        md_render_mol_debug_prefetch(16);
        f.q_gpu = up.gpu;
    }
    md_render_mol_frame_quantize(&fh, host_q, sc->host_pos, 0, n, cell, res);

    for (uint32_t k = 0; k < 4; ++k) md_render_mol_frame_upload(kernels, s, &sc->topo, 0, &fr, k, &f, 0);
    md_gpu_stream_sync(s);
    const struct { const char* name; const md_render_mol_frame_t* f; md_render_mol_update_flags_t flags; } ups[] = {
        { "frame upload (reorder)               ", &f,  0 },
        { "frame upload from host (copy, reorder)", &fh, 0 },
        { "frame upload (regroup, 3 permutes)   ", &f,  MD_RENDER_MOL_UPDATE_REGROUP },
    };
    for (int ui = 0; ui < 3; ++ui) {
        for (uint32_t rr = 0; rr < reps + 2; ++rr) {
            md_tick_t t0 = md_tick_now();
            md_render_mol_frame_upload(kernels, s, &sc->topo, sc->dyn, &fr, rr % 4, ups[ui].f, ups[ui].flags);
            md_gpu_stream_sync(s);
            if (rr >= 2) t[rr - 2] = md_tick_to_milliseconds(md_tick_now() - t0);
        }
        print_times(ups[ui].name, t, reps);
    }
    pass_prof_t prof = { .s = s };
    md_gpu_stream_sync(s);
    prof.t = md_tick_now();
    md_render_mol_frame_upload_hooked(kernels, s, &sc->topo, sc->dyn, &fr, 0, &f, MD_RENDER_MOL_UPDATE_REGROUP, pass_hook, &prof);
    printf("  passes, each synced (the first: the parameters and the clear):");
    for (uint32_t k = 0; k < prof.n; ++k) printf(" %s %.2f", prof.name[k], prof.ms[k]);
    printf("\n");

    const struct { const char* name; uint32_t count; float dt; } ints[] = {
        { "update from frames: nearest          ", 1, 0.0f },
        { "update from frames: linear           ", 2, 0.0f },
        { "update from frames: linear + velocity", 2, 1.0f },
        { "update from frames: cubic + velocity ", 4, 1.0f },
        { "update from frames: linear, again    ", 2, 0.0f },      /* the order is not the cause */
    };
    md_render_mol_atoms_t atoms = {0};
    atoms.frames = &fr;
    for (size_t ii = 0; ii < sizeof(ints) / sizeof(ints[0]); ++ii) {
        atoms.frame_count = ints[ii].count;
        for (uint32_t k = 0; k < 4; ++k) atoms.frame_slot[k] = k;
        for (uint32_t rr = 0; rr < reps + 2; ++rr) {
            md_render_mol_frame_weights(atoms.frame_w, atoms.frame_dw, ints[ii].count, (rr % 8) / 8.0f, ints[ii].dt, 0.5f);
            md_tick_t t0 = md_tick_now();
            md_render_mol_update(kernels, s, &sc->topo, sc->dyn, &atoms, 0, NULL);
            md_gpu_stream_sync(s);
            if (rr >= 2) t[rr - 2] = md_tick_to_milliseconds(md_tick_now() - t0);
        }
        print_times(ints[ii].name, t, reps);
    }
    {
        /* the gather from fewer groups, more points a thread: whatever a
           thread does once (its arguments and the frames' parameters, read
           through pointers) spread over more points */
        const uint32_t s0123[4] = { 0, 1, 2, 3 };
        const uint32_t groups[] = { 65535, 8192, 2048, 640 };
        printf("  by groups (points a thread):    nearest  linear  cubic+vel\n");
        for (size_t gi = 0; gi < sizeof(groups) / sizeof(groups[0]); ++gi) {
            const uint32_t np = sc->topo.point_count;
            uint32_t g = groups[gi], full = (np + 63) / 64;
            if (g > full) g = full;
            md_render_mol_debug_frame_groups(g);
            const double a1 = time_frames(s, kernels, sc, &atoms, 1, s0123, 0.0f, t, reps);
            const double a2 = time_frames(s, kernels, sc, &atoms, 2, s0123, 0.0f, t, reps);
            const double a4 = time_frames(s, kernels, sc, &atoms, 4, s0123, 1.0f, t, reps);
            printf("    %5u (%6.1f)               %6.2f  %6.2f  %6.2f\n", g, (double)np / (64.0 * g), a1, a2, a4);
        }
        md_render_mol_debug_frame_groups(0);
    }
    {
        /* the copy from positions again, beside the frames' (the same state of the GPU's clocks) */
        md_render_mol_atoms_t ap = {0};
        ap.position = sc->pos;
        for (uint32_t rr = 0; rr < reps + 2; ++rr) {
            md_tick_t t0 = md_tick_now();
            md_render_mol_update(kernels, s, &sc->topo, sc->dyn, &ap, 0, NULL);
            md_gpu_stream_sync(s);
            if (rr >= 2) t[rr - 2] = md_tick_to_milliseconds(md_tick_now() - t0);
        }
        print_times("update from positions (the copy)     ", t, reps);
        /* the same through pages of 4096 atoms (md_render_mol_atoms_t.page_table), their slots in random order */
        const uint32_t shift = 12, page = 1u << shift, n = sc->topo.atom_count, pages = (n + page - 1) / page;
        uint32_t* table = malloc((size_t)pages * 4);
        md_gpu_mem_t tb = md_gpu_malloc(s, MD_GPU_MEM_HOST_WRITE, (size_t)pages * 4);
        const md_gpu_addr_t pool = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, (size_t)pages * page * 12).gpu;
        if (table && tb.cpu && pool) {
            for (uint32_t p = 0; p < pages; ++p) table[p] = p;
            uint64_t rs = 0x9E3779B97F4A7C15ull;
            for (uint32_t p = pages; p > 1; --p) {
                rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17;
                const uint32_t q = (uint32_t)(rs % p), x = table[p - 1]; table[p - 1] = table[q]; table[q] = x;
            }
            for (uint32_t p = 0; p < pages; ++p) {
                const uint32_t cnt = MD_MIN(page, n - p * page);
                md_gpu_copy(s, pool + (uint64_t)table[p] * page * 12, sc->pos + (uint64_t)p * page * 12, (size_t)cnt * 12);
            }
            memcpy(tb.cpu, table, (size_t)pages * 4);
            ap.position   = pool;
            ap.page_table = tb.gpu;
            ap.page_shift = shift;
            for (uint32_t rr = 0; rr < reps + 2; ++rr) {
                md_tick_t t0 = md_tick_now();
                md_render_mol_update(kernels, s, &sc->topo, sc->dyn, &ap, 0, NULL);
                md_gpu_stream_sync(s);
                if (rr >= 2) t[rr - 2] = md_tick_to_milliseconds(md_tick_now() - t0);
            }
            print_times("update from pages of 4096 (the copy) ", t, reps);
            for (uint32_t rr = 0; rr < reps + 2; ++rr) {
                md_tick_t t0 = md_tick_now();
                md_render_mol_update(kernels, s, &sc->topo, sc->dyn, &ap, MD_RENDER_MOL_UPDATE_REGROUP, NULL);
                md_gpu_stream_sync(s);
                if (rr >= 2) t[rr - 2] = md_tick_to_milliseconds(md_tick_now() - t0);
            }
            print_times("update from pages (regroup + copy)   ", t, reps);
            ap.position = sc->pos; ap.page_table = 0; ap.page_shift = 0;
            md_render_mol_update(kernels, s, &sc->topo, sc->dyn, &ap, MD_RENDER_MOL_UPDATE_REGROUP, NULL);
            md_gpu_stream_sync(s);
        }
        if (pool) md_gpu_free(s, pool);
        if (tb.gpu) md_gpu_free(s, tb.gpu);
        free(table);
    }
    printf("  frames block: %.1f MB for 4 slots (%.1f bytes per resident atom), the upload buffer %.1f MB\n",
           size / 1048576.0, (double)size / (sc->topo.point_count ? sc->topo.point_count : 1), md_render_mol_frame_size(&sc->topo) / 1048576.0);
    md_gpu_free(s, base);
    md_gpu_free(s, up.gpu);
    free(host_q); free(t);
}

/* What reading the radii from the types' table costs, spacefill near and
   far, all options: the table, and a float radius per atom in the points
   instead (md_render_mol's override; the copy writes it). Three rounds of
   the two, their draws pooled: a GPU clock that drifts during the run moves
   both. */
static void bench_radii(md_gpu_stream_t s, md_render_ctx_t r, md_render_mol_ctx_t kernels, scene_t* sc, const md_render_mol_atoms_t* atoms, uint32_t W, uint32_t H, uint32_t reps) {
    float* hr = malloc((size_t)sc->atoms * 4);
    md_gpu_addr_t arad = hr ? md_gpu_malloc(s, MD_GPU_MEM_DEVICE, (size_t)sc->atoms * 4).gpu : 0;
    if (!arad) { free(hr); return; }
    for (uint32_t i = 0; i < sc->atoms; ++i) hr[i] = (i % 3) ? 1.1f : 1.52f;   /* the scene's types' radii */
    md_gpu_upload(s, arad, hr, (size_t)sc->atoms * 4);
    md_gpu_stream_sync(s);
    free(hr);
    enum { ROUNDS = 3, VARS = 2, MEAS = 4 };
    const char* var[VARS] = { "table by type", "radius per atom" };
    const char* meas[MEAS] = { "raster (refit)", "raster (camera)", "state change", "refit pass" };
    const struct { const char* name; float dist; } looks[] = { { "near", 0.6f }, { "far", 6.0f } };
    double* t = malloc((size_t)VARS * MEAS * ROUNDS * reps * sizeof(double));
    printf("-- radii, spacefill (all options), %u rounds of %u draws: ms (best / median)\n", (unsigned)ROUNDS, reps);
    printf("  %-5s %-23s |", "", "");
    for (int m = 0; m < MEAS; ++m) printf(" %17s", meas[m]);
    printf("\n");
    for (size_t li = 0; li < sizeof(looks) / sizeof(looks[0]) && t; ++li) {
        md_render_view_t views[VARS];
        for (int vi = 0; vi < VARS; ++vi) views[vi] = md_render_view_create(r, "radii");
        for (uint32_t round = 0; round < ROUNDS; ++round) {
            for (int vi = 0; vi < VARS; ++vi) {
                md_render_mol_atoms_t at = *atoms;
                if (vi == 1) at.radius = arad;
                md_render_mol_update(kernels, s, &sc->topo, sc->dyn, &at, 0, NULL);     /* the copy: w a type, or a radius */
                md_render_mol_rep_t rep = {0};
                rep.key = 1;
                rep.type = MD_RENDER_MOL_REP_SPACEFILL;
                rep.params.spacefill.radius_scale = 1.0f;
                rep.color.mode = MD_RENDER_COLOR_POINTS;
                rep.atom_color.data = sc->color;
                md_render_batch_t b[8];
                uint32_t nb = md_render_mol_emit(&sc->topo, sc->dyn, &at, &rep, b, 8);
                md_render_frame_t f;
                memset(&f, 0, sizeof(f));
                f.width = W; f.height = H;
                f.camera = camera_at(sc, looks[li].dist, (float)W / H);
                f.batches = b; f.batch_count = nb;
                f.jitter = MD_RENDER_JITTER_NONE; f.samples = 1;
                md_render_view_t v = views[vi];
                time_draws(s, v, &f, MD_RENDER_CONTENT_GEOMETRY, 2, NULL);          /* the new copy: a refit */
                double* o = t + ((size_t)vi * MEAS) * ROUNDS * reps + (size_t)round * reps;
                const size_t stride = (size_t)ROUNDS * reps;
                for (uint32_t k = 0; k < reps; ++k) {
                    f.content[MD_RENDER_CONTENT_GEOMETRY]++;
                    md_tick_t t0 = md_tick_now();
                    md_render_view_draw(s, v, &f, NULL);
                    md_gpu_stream_sync(s);
                    o[k] = md_tick_to_milliseconds(md_tick_now() - t0);
                }
                for (uint32_t k = 0; k < reps; ++k) {
                    f.camera.view[12] += 0.01f * sc->box / (float)reps * ((k & 1) ? -1.0f : 1.0f);
                    md_tick_t t0 = md_tick_now();
                    md_render_view_draw(s, v, &f, NULL);
                    md_gpu_stream_sync(s);
                    o[stride + k] = md_tick_to_milliseconds(md_tick_now() - t0);
                }
                for (uint32_t k = 0; k < reps; ++k) {
                    f.content[MD_RENDER_CONTENT_STATE]++;
                    md_tick_t t0 = md_tick_now();
                    md_render_view_draw(s, v, &f, NULL);
                    md_gpu_stream_sync(s);
                    o[2 * stride + k] = md_tick_to_milliseconds(md_tick_now() - t0);
                }
                for (uint32_t k = 0; k < reps; ++k) {
                    pass_prof_t prof = { .s = s };
                    f.content[MD_RENDER_CONTENT_GEOMETRY]++;
                    md_gpu_stream_sync(s);
                    prof.t = md_tick_now();
                    md_render_debug_pass_hook(pass_hook, &prof);
                    md_render_view_draw(s, v, &f, NULL);
                    md_render_debug_pass_hook(NULL, NULL);
                    md_gpu_stream_sync(s);
                    o[3 * stride + k] = 0.0;
                    for (uint32_t q = 0; q < prof.n; ++q) if (!strcmp(prof.name[q], "refit")) o[3 * stride + k] = prof.ms[q];
                }
            }
        }
        for (int vi = 0; vi < VARS; ++vi) {
            printf("  %-5s %-23s |", vi == 0 ? looks[li].name : "", var[vi]);
            for (int m = 0; m < MEAS; ++m) {
                double* o = t + ((size_t)vi * MEAS + m) * ROUNDS * reps;
                const size_t n = (size_t)ROUNDS * reps;
                qsort(o, n, sizeof(double), cmp_d);
                printf("   %6.2f / %6.2f", o[0], o[n / 2]);
            }
            printf("\n");
        }
        for (int vi = 0; vi < VARS; ++vi) md_render_view_destroy(s, views[vi]);
    }
    free(t);
    md_render_mol_update(kernels, s, &sc->topo, sc->dyn, atoms, 0, NULL);
    md_gpu_stream_sync(s);
    md_gpu_free(s, arad);
}

static int run_gpu(int argc, char** argv) {
    uint32_t atoms_list[8] = { 100000, 1000000, 10000000 };
    uint32_t n_atoms = 3;
    uint32_t W = 1920, H = 1080, reps = 10;
    float smalls[8] = { 6 };
    uint32_t n_small = 1;
    cluster_src_t src = SRC_MOL;
    const char* only_look = NULL;     /* --look NAME: the looks whose name contains NAME */
    float resident = 1.0f;            /* --resident F: md_render_mol plans that fraction of the molecules */
    bool  resident_scattered = false; /* --resident-random F: ... spread at random */
    bool  cell_order = false;         /* --mol-order cells: the molecules in grid-cell order, not at random */
    float jitter = 0.0f;              /* --jitter A: with --mol-order cells, then moved by up to A along each axis */
    for (int i = 0; i < argc; ++i) {
        if (!strcmp(argv[i], "--atoms") && i + 1 < argc) {
            n_atoms = 0;
            for (char* p = argv[++i]; *p && n_atoms < 8; ) { atoms_list[n_atoms++] = (uint32_t)strtoul(p, &p, 10); if (*p == ',') ++p; }
        } else if (!strcmp(argv[i], "--res") && i + 1 < argc) {
            sscanf(argv[++i], "%ux%u", &W, &H);
        } else if (!strcmp(argv[i], "--reps") && i + 1 < argc) {
            reps = (uint32_t)atoi(argv[++i]);
        } else if (!strcmp(argv[i], "--implicit")) {
            src = SRC_IMPLICIT;
        } else if (!strcmp(argv[i], "--host-grid")) {
            src = SRC_HOST_GRID;
        } else if (!strcmp(argv[i], "--look") && i + 1 < argc) {
            only_look = argv[++i];
        } else if (!strcmp(argv[i], "--resident") && i + 1 < argc) {
            resident = strtof(argv[++i], NULL);
        } else if (!strcmp(argv[i], "--jitter") && i + 1 < argc) {
            jitter = (float)atof(argv[++i]);
        } else if (!strcmp(argv[i], "--mol-order") && i + 1 < argc) {
            cell_order = !strcmp(argv[++i], "cells");
        } else if (!strcmp(argv[i], "--resident-random") && i + 1 < argc) {
            resident = strtof(argv[++i], NULL);
            resident_scattered = true;
        } else if (!strcmp(argv[i], "--small") && i + 1 < argc) {
            n_small = 0;
            for (char* p = argv[++i]; *p && n_small < 8; ) { smalls[n_small++] = strtof(p, &p); if (*p == ',') ++p; }
        }
    }
    if (reps < 1) reps = 1;

    md_gpu_device_desc_t dd = {0};
    dd.label = "md_render_bench";
    md_gpu_device_t dev = md_gpu_device_create(&dd);
    if (!dev) { fprintf(stderr, "no GPU device: %s\n", md_gpu_last_error()); return 1; }
    md_gpu_device_info_t info;
    md_gpu_device_info(dev, &info);
    md_gpu_stream_t s = md_gpu_stream_default(dev, MD_GPU_STREAM_GRAPHICS);
    md_render_ctx_t r = md_render_create(dev, NULL);
    md_render_mol_ctx_t kernels = md_render_mol_create(dev, NULL);
    if (!s || !r || !kernels) { fprintf(stderr, "md_render could not start\n"); return 1; }

    printf("mdlib %s\n", MD_BENCH_SOURCE_REV);
    printf("device: %s (%s), 64-bit atomics: %s\n", info.name, info.driver, info.atomic_int64_min_max ? "yes" : "no (no compute raster)");
    printf("target %ux%u, %u draws per measurement, wall time per draw including the sync, ms (best / median)\n", W, H, reps);
    /* what the driver made of the kernels (registers, ...), where it says */
    {
        const char* kn; md_gpu_kernel_info_t ki;
        for (uint32_t i = 0; md_render_debug_kernel_info(r, i, &kn, &ki); ++i)
            if (ki.stats[0]) printf("  kernel md_render %-15s %s\n", kn, ki.stats);
        for (uint32_t i = 0; md_render_mol_debug_kernel_info(kernels, i, &kn, &ki); ++i)
            if (ki.stats[0]) printf("  kernel md_render_mol %-10s %s\n", kn, ki.stats);
    }
    printf("\n");

    /* fade (md_render_mol only): licorice fading across 2.5 -> 1.25 px/A (a
       0.2 A stick a pixel wide, then half), thinning out, shrinking out, or
       thinning out while spacefill at full radii thins in across the same
       band (each atom drawn by one of the two) */
    enum { FADE_NONE, FADE_THIN, FADE_SHRINK, FADE_TO_SPACEFILL };
    const struct { const char* name; bool licorice; float dist; int fade; } looks[] = {
        { "spacefill, near", false, 0.6f, FADE_NONE },
        { "spacefill, far",  false, 6.0f, FADE_NONE },
        { "licorice, near",  true,  0.6f, FADE_NONE },
        { "licorice thinning out over 2.5 to 1.25 px/A, near",        true, 0.6f, FADE_THIN },
        { "licorice shrinking out over 2.5 to 1.25 px/A, near",       true, 0.6f, FADE_SHRINK },
        { "licorice thinning into spacefill over 2.5 to 1.25 px/A, near", true, 0.6f, FADE_TO_SPACEFILL },
        { "licorice thinning into spacefill over 2.5 to 1.25 px/A, far",  true, 6.0f, FADE_TO_SPACEFILL },   /* licorice gone by its clusters */
    };
    /* md_render's occlusion default: elements up to 2 px untested */
    const struct { const char* name; uint32_t options; float min_px; } opts[] = {
        { "all",                     0, 2.0f },
        { "no occlusion",            MD_RENDER_DEBUG_NO_OCCLUSION, 2.0f },
        { "no compute raster",       MD_RENDER_DEBUG_NO_COMPUTE_RASTER, 2.0f },
        { "neither (plain raster)",  MD_RENDER_DEBUG_NO_OCCLUSION | MD_RENDER_DEBUG_NO_COMPUTE_RASTER, 2.0f },
    };

    for (uint32_t ai = 0; ai < n_atoms; ++ai) {
        scene_t sc;
        if (!scene_make(s, &sc, atoms_list[ai] / 3, src, resident, resident_scattered, cell_order, jitter)) { fprintf(stderr, "scene of %u atoms failed (memory?)\n", atoms_list[ai]); continue; }
        printf("== %u atoms, %u bonds, box %.0f A, %s\n", sc.atoms, sc.bonds, sc.box,
               src == SRC_IMPLICIT ? "implicit clusters (runs of 64 in grid-cell order)" :
               src == SRC_HOST_GRID ? "clusters by grid cell, built on the host" : (cell_order ? "md_render_mol (molecules in grid-cell order, GPU grid)" : "md_render_mol (molecules in random order, GPU grid)"));
        if (cell_order && jitter > 0.0f) printf("   then each molecule moved by up to %.1f A along each axis\n", jitter);
        if (src == SRC_MOL) printf("   %u atoms resident (%.1f %%%s), %u bonds; md_render_mol_plan %.1f ms (host, one thread), write %.1f ms\n",
                                   sc.topo.point_count, 100.0 * sc.topo.point_count / sc.atoms,
                                   !sc.partial ? "" : resident_scattered ? ", molecules at random" : ", one block of molecules",
                                   sc.topo.bond_count, sc.plan_ms, sc.write_ms);
        md_render_mol_atoms_t atoms = {0};
        atoms.position = sc.pos; atoms.marks.data = sc.sel;
        if (src == SRC_MOL) {
            /* what a position change costs on top of the raster: the copy, and the copy after a regroup */
            const struct { const char* name; md_render_mol_update_flags_t flags; } ups[] = {
                { "md_render_mol_update (copy)          ", 0 },
                { "md_render_mol_update (regroup + copy)", MD_RENDER_MOL_UPDATE_REGROUP },
            };
            double* tu = malloc(reps * sizeof(double));
            for (int ui = 1; ui >= 0; --ui) {          /* the regroup first: the copy then times the grouping it leaves */
                for (uint32_t rr = 0; rr < reps + 2; ++rr) {
                    md_tick_t t0 = md_tick_now();
                    md_render_mol_update(kernels, s, &sc.topo, sc.dyn, &atoms, ups[ui].flags, NULL);
                    md_gpu_stream_sync(s);
                    if (rr >= 2) tu[rr - 2] = md_tick_to_milliseconds(md_tick_now() - t0);
                }
                qsort(tu, reps, sizeof(double), cmp_d);
                printf("%s: %6.2f / %6.2f ms\n", ups[ui].name, tu[0], tu[reps / 2]);
            }
            if (sc.host_pos && sc.plan.data) {
                /* the regroup's other cases: after the molecules moved (by up to
                   12 A along each axis since the last grouping: positions that
                   alternate between the scene's and a copy so moved), and the
                   first after the plan (from molecule order: scattered once;
                   the topology written again before each) */
                const float J = 12.0f;
                float* hj = malloc((size_t)sc.atoms * 12);
                uint32_t js = 4242;
                #define JRND() (((js = js * 1664525u + 1013904223u) >> 8) / 16777216.0f)
                for (uint32_t m = 0; m < sc.atoms / 3; ++m) {
                    const float d[3] = { (2.0f * JRND() - 1.0f) * J, (2.0f * JRND() - 1.0f) * J, (2.0f * JRND() - 1.0f) * J };
                    for (int k = 0; k < 9; ++k) hj[9 * (size_t)m + k] = sc.host_pos[9 * (size_t)m + k] + d[k % 3];
                }
                #undef JRND
                md_gpu_addr_t pj = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, (size_t)sc.atoms * 12).gpu;
                md_gpu_upload(s, pj, hj, (size_t)sc.atoms * 12);
                free(hj);
                md_render_mol_atoms_t aj = atoms;
                aj.position = pj;
                for (uint32_t rr = 0; rr < reps + 2; ++rr) {
                    md_tick_t t0 = md_tick_now();
                    md_render_mol_update(kernels, s, &sc.topo, sc.dyn, (rr & 1) ? &aj : &atoms, MD_RENDER_MOL_UPDATE_REGROUP, NULL);
                    md_gpu_stream_sync(s);
                    if (rr >= 2) tu[rr - 2] = md_tick_to_milliseconds(md_tick_now() - t0);
                }
                qsort(tu, reps, sizeof(double), cmp_d);
                printf("md_render_mol_update (regroup + copy, molecules moved up to %.0f A): %6.2f / %6.2f ms\n", J, tu[0], tu[reps / 2]);
                const uint32_t nf = reps < 3 ? reps : 3;
                for (uint32_t rr = 0; rr < nf; ++rr) {
                    md_render_mol_write(s, &sc.topo, &sc.plan, sc.topo.base, NULL);
                    md_gpu_stream_sync(s);
                    md_tick_t t0 = md_tick_now();
                    md_render_mol_update(kernels, s, &sc.topo, sc.dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, NULL);
                    md_gpu_stream_sync(s);
                    tu[rr] = md_tick_to_milliseconds(md_tick_now() - t0);
                }
                qsort(tu, nf, sizeof(double), cmp_d);
                printf("md_render_mol_update (the first regroup after the plan + copy): %6.2f / %6.2f ms\n", tu[0], tu[nf / 2]);
                md_render_mol_update(kernels, s, &sc.topo, sc.dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, NULL);
                md_gpu_stream_sync(s);
                md_gpu_free(s, pj);
            }
            free(tu);
            /* where the regroup's time goes: each pass synced (so each carries a sync) */
            pass_prof_t prof = { .s = s };
            md_gpu_stream_sync(s);
            prof.t = md_tick_now();
            md_render_mol_update_hooked(kernels, s, &sc.topo, sc.dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, pass_hook, &prof);
            printf("  passes, each synced:");
            for (uint32_t k = 0; k < prof.n; ++k) printf(" %s %.2f", prof.name[k], prof.ms[k]);
            {
                /* the write pass leaving out the atoms' order, the bonds, then
                   both (the records it always writes: the next regroup reads
                   them); best of 3 each. The topology is wrong meanwhile: a full
                   regroup restores it. */
                const struct { uint32_t mask; const char* name; } wp[] = {
                    { 0, "all" }, { 1, "no atom_order" }, { 4, "no bonds" }, { 5, "records only" },
                };
                printf("\n  the write pass by what it writes (ms):");
                for (size_t wi = 0; wi < sizeof(wp) / sizeof(wp[0]); ++wi) {
                    md_render_mol_debug_write(wp[wi].mask);
                    double best = 1e30;
                    for (int rep = 0; rep < 3; ++rep) {
                        pass_prof_t pw = { .s = s };
                        md_gpu_stream_sync(s);
                        pw.t = md_tick_now();
                        md_render_mol_update_hooked(kernels, s, &sc.topo, sc.dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, pass_hook, &pw);
                        for (uint32_t k = 0; k < pw.n; ++k) if (!strcmp(pw.name[k], "write") && pw.ms[k] < best) best = pw.ms[k];
                    }
                    printf("%s %s %.2f", wi ? "," : "", wp[wi].name, best);
                }
                md_render_mol_debug_write(0);
                md_render_mol_update(kernels, s, &sc.topo, sc.dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, NULL);
                md_gpu_stream_sync(s);
            }
            printf("\n  %u grid cells (capacity), %.1f MB topology, %.1f MB per-frame block (%.1f MB with velocities)\n",
                   sc.topo.grid_cells, sc.topo.size / 1048576.0, sc.topo.dynamic_size / 1048576.0, sc.topo.dynamic_size_velocity / 1048576.0);
            bench_frames(s, kernels, &sc, reps);
            /* the copy drawn below: from the positions, as before */
            md_render_mol_update(kernels, s, &sc.topo, sc.dyn, &atoms, 0, NULL);
            md_gpu_stream_sync(s);
        }
        for (size_t li = 0; li < sizeof(looks) / sizeof(looks[0]); ++li) {
            if (only_look && !strstr(looks[li].name, only_look)) continue;
            if (looks[li].fade != FADE_NONE && src != SRC_MOL) continue;
            md_render_batch_t b[8];
            memset(b, 0, sizeof(b));
            uint32_t nb = 0;
            if (src == SRC_MOL) {
                md_render_mol_rep_t rep = {0};
                rep.key = 1;
                rep.color.mode = MD_RENDER_COLOR_POINTS;
                rep.atom_color.data = sc.color;
                if (looks[li].licorice) { rep.type = MD_RENDER_MOL_REP_LICORICE; rep.params.licorice.radius = 0.2f; }
                else                    { rep.type = MD_RENDER_MOL_REP_SPACEFILL; rep.params.spacefill.radius_scale = 1.0f; }
                const float band[2] = { 2.5f, 1.25f };
                if (looks[li].fade != FADE_NONE) {
                    rep.fade.mode = looks[li].fade == FADE_SHRINK ? MD_RENDER_FADE_SHRINK : MD_RENDER_FADE_THIN;
                    memcpy(rep.fade.out, band, sizeof(band));
                }
                nb = md_render_mol_emit(&sc.topo, sc.dyn, &atoms, &rep, b, 8);
                if (looks[li].fade == FADE_TO_SPACEFILL) {
                    md_render_mol_rep_t far = rep;
                    far.key = 2;
                    far.type = MD_RENDER_MOL_REP_SPACEFILL;
                    far.params.spacefill.radius_scale = 1.0f;
                    memset(&far.fade, 0, sizeof(far.fade));
                    far.fade.mode = MD_RENDER_FADE_THIN;
                    memcpy(far.fade.in, band, sizeof(band));
                    nb += md_render_mol_emit(&sc.topo, sc.dyn, &atoms, &far, b + nb, 8 - nb);
                }
            }
            md_render_points_t pts = {0};
            pts.count = sc.atoms; pts.position = sc.pos; pts.radius = sc.rad; pts.color.data = sc.color; pts.marks.data = sc.sel;
            if (src != SRC_MOL) {
                b[nb].key = 1; b[nb].kind = MD_RENDER_SPHERES; b[nb].count = sc.atoms; b[nb].points = pts;
                if (src == SRC_HOST_GRID) { b[nb].cluster_offset = sc.atom_clusters; b[nb].cluster_count = sc.clusters; }
                if (looks[li].licorice) b[nb].style.spheres.radius_add = 0.2f; else b[nb].style.spheres.radius_scale = 1.0f;
                nb++;
                if (looks[li].licorice) {
                    b[nb].key = 2; b[nb].kind = MD_RENDER_CAPSULES; b[nb].count = sc.bonds; b[nb].points = pts;
                    b[nb].index = sc.bond_idx; b[nb].style.capsules.radius = 0.2f;
                    if (src == SRC_HOST_GRID) { b[nb].cluster_offset = sc.bond_clusters; b[nb].cluster_count = sc.clusters; }
                    nb++;
                }
            }
            printf("-- %s\n", looks[li].name);
            printf("  %-24s %6s | %17s %17s %17s %17s | %9s %9s %9s %9s %9s %9s | %8s %8s %8s\n", "options", "small", "raster (refit)", "raster (camera)", "resolve", "mask",
                   "outside", "faded", "occluded", "hw", "compute", "set", "clusters", "expanded", "c.occl");
            for (size_t oi = 0; oi < sizeof(opts) / sizeof(opts[0]); ++oi) {
                for (uint32_t pi = 0; pi < (opts[oi].options & MD_RENDER_DEBUG_NO_COMPUTE_RASTER ? 1u : n_small); ++pi) {
                    md_render_debug_occlusion(opts[oi].min_px);
                    md_render_view_t v = md_render_view_create(r, "bench");
                    md_render_frame_t f;
                    memset(&f, 0, sizeof(f));
                    f.width = W; f.height = H;
                    f.camera = camera_at(&sc, looks[li].dist, (float)W / H);
                    f.batches = b; f.batch_count = nb;
                    f.jitter = MD_RENDER_JITTER_NONE; f.samples = 1;
                    md_render_debug_view(v, opts[oi].options, smalls[pi]);
                    warm_up_once(s, v, &f);
                    /* warm up: the first raster has no pyramid */
                    time_draws(s, v, &f, MD_RENDER_CONTENT_GEOMETRY, 2, NULL);
                    timing_t tr = time_draws(s, v, &f, MD_RENDER_CONTENT_GEOMETRY, reps, NULL);
                    md_render_stats_t st = {0};
                    md_render_view_stats(v, &st);
                    /* the camera moving: a raster without a refit (one camera step per draw) */
                    double* tc = malloc(reps * sizeof(double));
                    for (uint32_t rr = 0; rr < reps; ++rr) {
                        f.camera.view[12] += 0.01f * sc.box / (float)reps * ((rr & 1) ? -1.0f : 1.0f);
                        md_tick_t t0 = md_tick_now();
                        md_render_view_draw(s, v, &f, NULL);
                        md_gpu_stream_sync(s);
                        tc[rr] = md_tick_to_milliseconds(md_tick_now() - t0);
                    }
                    qsort(tc, reps, sizeof(double), cmp_d);
                    timing_t tcam = { tc[0], tc[reps / 2] };
                    free(tc);
                    timing_t tv = time_draws(s, v, &f, MD_RENDER_CONTENT_APPEARANCE, reps, NULL);
                    timing_t tm = time_draws(s, v, &f, MD_RENDER_CONTENT_STATE, reps, NULL);
                    char small_s[16];
                    if (opts[oi].options & MD_RENDER_DEBUG_NO_COMPUTE_RASTER) snprintf(small_s, sizeof(small_s), "-");
                    else snprintf(small_s, sizeof(small_s), "%.0f", smalls[pi]);
                    printf("  %-24s %6s | %7.2f / %7.2f %7.2f / %7.2f %7.2f / %7.2f %7.2f / %7.2f | %9u %9u %9u %9u %9u %9u | %8u %8u %8u\n", opts[oi].name, small_s,
                           tr.best, tr.median, tcam.best, tcam.median, tv.best, tv.median, tm.best, tm.median,
                           st.outside, st.faded, st.occluded, st.hardware[0] + st.hardware[1], st.compute[0] + st.compute[1], st.visible_set,
                           st.clusters, st.clusters_expanded[0] + st.clusters_expanded[1], st.clusters_occluded);
                    if (oi == 0 && pi == 0) {
                        /* where a camera raster's time goes, pass by pass (each synced) */
                        pass_prof_t prof = { .s = s };
                        f.camera.view[12] += 0.001f * sc.box;
                        md_gpu_stream_sync(s);
                        prof.t = md_tick_now();
                        md_render_debug_pass_hook(pass_hook, &prof);
                        md_render_view_draw(s, v, &f, NULL);
                        md_render_debug_pass_hook(NULL, NULL);
                        md_gpu_stream_sync(s);
                        printf("    camera raster, passes each synced:");
                        for (uint32_t k = 0; k < prof.n; ++k) printf(" %s %.2f", prof.name[k], prof.ms[k]);
                        md_render_stats_t ps = {0};
                        md_render_view_stats(v, &ps);
                        printf("\n    by phase: clusters expanded %u + %u, hardware %u + %u, compute %u + %u, occluded %u (set %u clusters)\n",
                               ps.clusters_expanded[0], ps.clusters_expanded[1], ps.hardware[0], ps.hardware[1], ps.compute[0], ps.compute[1],
                               ps.occluded, ps.visible_set);
                        /* the same for a raster after a change of positions (the refit
                           and the state lists on top), and for a change of the state
                           bits alone (the selection: their refit, lists and the mask) */
                        const struct { const char* name; int bump; } more[] = {
                            { "refit raster", MD_RENDER_CONTENT_GEOMETRY },
                            { "state change", MD_RENDER_CONTENT_STATE },
                        };
                        for (int mi = 0; mi < 2; ++mi) {
                            prof.n = 0;
                            f.content[more[mi].bump]++;
                            md_gpu_stream_sync(s);
                            prof.t = md_tick_now();
                            md_render_debug_pass_hook(pass_hook, &prof);
                            md_render_view_draw(s, v, &f, NULL);
                            md_render_debug_pass_hook(NULL, NULL);
                            md_gpu_stream_sync(s);
                            printf("    %s, passes each synced:", more[mi].name);
                            for (uint32_t k = 0; k < prof.n; ++k) printf(" %s %.2f", prof.name[k], prof.ms[k]);
                            printf("\n");
                        }
                        if (getenv("MD_BENCH_SEQ")) {
                            float base12 = f.camera.view[12];
                            const char* step[] = { "c0 (geometry)", "c0 again (geometry)", "c1 = c0 + shift", "c1 again (geometry)", "c0 (back)", "c0 again (geometry)" };
                            const float sh[] = { 0, 0, 1, 1, 0, 0 };
                            const int  geo[] = { 1, 1, 0, 1, 0, 1 };
                            for (int q = 0; q < 6; ++q) {
                                f.camera.view[12] = base12 + sh[q] * (getenv("MD_BENCH_SHIFT") ? (float)atof(getenv("MD_BENCH_SHIFT")) : 0.001f) * sc.box;
                                if (geo[q]) f.content[MD_RENDER_CONTENT_GEOMETRY]++;
                                md_render_view_draw(s, v, &f, NULL);
                                md_gpu_stream_sync(s);
                                md_render_view_stats(v, &ps);
                                printf("    %-22s: clusters %u + %u, hw %u + %u, compute %u + %u, occluded %u (set %u clusters)\n", step[q],
                                       ps.clusters_expanded[0], ps.clusters_expanded[1], ps.hardware[0], ps.hardware[1], ps.compute[0], ps.compute[1],
                                       ps.occluded, ps.visible_set);
                            }
                        }
                    }
                    md_render_view_destroy(s, v);
                    md_render_debug_occlusion(2.0f);
                }
            }
        }
        if (src == SRC_MOL && (!only_look || strstr("radii", only_look))) bench_radii(s, r, kernels, &sc, &atoms, W, H, reps);
        md_gpu_memory_stats_t ms;
        md_gpu_stream_sync(s);   /* releases the last view's targets: "held now" is what stays */
        if (md_gpu_memory_stats(dev, MD_GPU_MEM_DEVICE, &ms))
            printf("device memory peak: %.0f MB (held now: %.0f MB of buffers, %.0f MB of textures)\n",
                   ms.bytes_peak_in_use / 1048576.0, ms.bytes_in_use / 1048576.0, ms.bytes_textures / 1048576.0);
        printf("\n");
        scene_free(s, &sc);
        md_gpu_stream_sync(s);
    }
    md_render_mol_destroy(kernels);
    md_render_destroy(r);
    md_gpu_device_destroy(dev);
    return 0;
}

/* =========================================================================
   The heavy path: md_render's splines and polygons (refit_heavy, cull_heavy,
   resolve_heavy) and the md_render_mol representations built on them, on
   real structures from test_data, drawn as copies on a grid of their cell
   (batch transforms: how assemblies and periodic images are drawn; per
   element and per pixel the same work as one system that large)
   ========================================================================= */

enum { HV_CARTOON, HV_RIBBONS, HV_LICORICE, HV_LICORICE_ORDERS, HV_SPACEFILL, HV_SPACEFILL_RESIDUES };

/* Looking down -z at (ctr x, ctr y) from `dist` in front of z = z_front */
static md_render_camera_t camera_front(const double ctr[3], double z_front, double dist, float aspect) {
    md_render_camera_t c;
    memset(&c, 0, sizeof(c));
    const float tan_half = 0.4142f;    /* 45 degrees */
    c.view[0] = c.view[5] = c.view[10] = c.view[15] = 1.0f;
    c.view[12] = (float)-ctr[0]; c.view[13] = (float)-ctr[1]; c.view[14] = (float)-(z_front + dist);
    c.proj[0] = 1.0f / (tan_half * aspect);
    c.proj[5] = 1.0f / tan_half;
    c.proj[11] = -1.0f;
    c.proj[14] = 0.1f;
    return c;
}

static void print_prof(const char* what, const pass_prof_t* p) {
    printf("    %s, passes each synced:", what);
    for (uint32_t k = 0; k < p->n; ++k) printf(" %s %.2f", p->name[k], p->ms[k]);
    printf("\n");
}

static int run_heavy(int argc, char** argv) {
    uint32_t W = 1920, H = 1080, reps = 10;
    uint32_t grid[8] = { 1, 4, 8 }, n_grid = 3;
    const char* only = NULL;
    const char* data = MD_BENCHMARK_DATA_DIR;
    for (int i = 0; i < argc; ++i) {
        if (!strcmp(argv[i], "--no-roots")) {
            md_render_debug_root_cull(false);       /* every cluster tested itself (the roots' cull off) */
        } else if (!strcmp(argv[i], "--grid") && i + 1 < argc) {
            n_grid = 0;
            for (char* p = argv[++i]; *p && n_grid < 8; ) { grid[n_grid++] = (uint32_t)strtoul(p, &p, 10); if (*p == ',') ++p; }
        } else if (!strcmp(argv[i], "--res") && i + 1 < argc) {
            if (sscanf(argv[++i], "%ux%u", &W, &H) != 2) return 2;
        } else if (!strcmp(argv[i], "--reps") && i + 1 < argc) {
            reps = (uint32_t)atoi(argv[++i]);
        } else if (!strcmp(argv[i], "--look") && i + 1 < argc) {
            only = argv[++i];
        } else if (!strcmp(argv[i], "--data") && i + 1 < argc) {
            data = argv[++i];
        } else {
            fprintf(stderr, "unknown option '%s'\n", argv[i]);
            return 2;
        }
    }
    if (reps < 1) reps = 1;

    const struct { const char* name; const char* file; } scenes[] = {
        { "protein",    "8g7u.cif" },        /* 12 chains, 1634 residues: aromatic, carbonyl, guanidinium */
        { "nucleosome", "nucl-dna.gro" },    /* DNA wound on histones: nucleic band and rings, and splines */
        { "membrane",   "dppc64.pdb" },      /* 64 DPPC in water: lipid heads and tails */
    };
    const struct { const char* name; int scene; int kind; } looks[] = {
        { "protein cartoon",                0, HV_CARTOON },
        { "protein ribbons",                0, HV_RIBBONS },
        { "protein licorice",               0, HV_LICORICE },
        { "protein licorice + bond orders", 0, HV_LICORICE_ORDERS },
        { "protein spacefill",              0, HV_SPACEFILL },
        { "protein spacefill, residues over 1.5 to 0.75 px/A", 0, HV_SPACEFILL_RESIDUES },
        { "nucleosome cartoon",             1, HV_CARTOON },
        { "membrane cartoon",               2, HV_CARTOON },
    };
    const size_t n_looks = sizeof(looks) / sizeof(looks[0]);
    /* the scale at the front of the block, px/A; 0: the whole block in view */
    const struct { const char* name; float px_per_a; } views[] = { { "near", 4.0f }, { "mid", 1.0f }, { "fit", 0.0f } };
    const struct { const char* name; uint32_t options; } opts[] = {
        { "all", 0 }, { "no occlusion", MD_RENDER_DEBUG_NO_OCCLUSION },
    };

    md_gpu_device_desc_t dd = {0};
    dd.label = "md_render_bench";
    md_gpu_device_t dev = md_gpu_device_create(&dd);
    if (!dev) { fprintf(stderr, "no GPU device: %s\n", md_gpu_last_error()); return 1; }
    md_gpu_device_info_t info;
    md_gpu_device_info(dev, &info);
    md_gpu_stream_t s = md_gpu_stream_default(dev, MD_GPU_STREAM_GRAPHICS);
    md_render_ctx_t r = md_render_create(dev, NULL);
    md_render_mol_ctx_t kernels = md_render_mol_create(dev, NULL);
    if (!s || !r || !kernels) { fprintf(stderr, "md_render could not start\n"); return 1; }

    printf("mdlib %s\n", MD_BENCH_SOURCE_REV);
    printf("device: %s (%s), 64-bit atomics: %s\n", info.name, info.driver, info.atomic_int64_min_max ? "yes" : "no (no compute raster)");
    printf("target %ux%u, %u draws per measurement, wall time per draw including the sync, ms (best / median)\n", W, H, reps);
    {
        const char* kn; md_gpu_kernel_info_t ki;
        for (uint32_t i = 0; md_render_debug_kernel_info(r, i, &kn, &ki); ++i)
            if (ki.stats[0]) printf("  kernel md_render %-15s %s\n", kn, ki.stats);
        md_gpu_pipeline_info_t pi;
        for (uint32_t i = 0; md_render_debug_pipeline_info(r, i, &kn, &pi); ++i) {
            if (pi.vertex_stats[0])   printf("  raster %-12s vertex   %s\n", kn, pi.vertex_stats);
            if (pi.fragment_stats[0]) printf("  raster %-12s fragment %s\n", kn, pi.fragment_stats);
        }
    }
    printf("views: near and mid at 4 and 1 px/A at the front of the block of copies, fit with all of it in view\n\n");

    const float aspect = (float)W / (float)H;
    const double tan_half = 0.4142;
    for (size_t si = 0; si < sizeof(scenes) / sizeof(scenes[0]); ++si) {
        bool any = false;
        for (size_t li = 0; li < n_looks; ++li) any |= looks[li].scene == (int)si && (!only || strstr(looks[li].name, only));
        if (!any) continue;

        /* The system, as md_render_snap loads it */
        char path_buf[1024];
        snprintf(path_buf, sizeof(path_buf), "%s/%s", data, scenes[si].file);
        md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(4));
        md_system_t sys = { .alloc = alloc };
        md_system_state_t state = { .alloc = alloc };
        md_str_t path = md_str_from_cstr(path_buf);
        const md_io_format_info_t* fmt = md_io_format_info(md_io_format_from_file(path));
        if (!fmt || !fmt->system_init || !fmt->system_init(&sys, &state, path, NULL) ||
            !md_system_infer(&sys, &state, NULL)) {
            fprintf(stderr, "could not load '%s' (--data DIR: the folder of the test structures)\n", path_buf);
            md_vm_arena_destroy(alloc);
            continue;
        }
        const uint32_t n = (uint32_t)sys.atom.count;

        md_temp_scope_t temp = md_temp_begin();
        md_render_mol_plan_t plan;
        md_render_mol_topo_t topo;
        uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};
        bool ok = md_render_mol_plan(&plan, &sys, NULL, temp);
        md_gpu_addr_t topo_mem = ok ? md_gpu_malloc(s, MD_GPU_MEM_DEVICE, plan.size).gpu : 0;
        ok = ok && topo_mem && md_render_mol_write(s, &topo, &plan, topo_mem, content);
        md_temp_end(temp);
        if (!ok) { fprintf(stderr, "%s: md_render_mol_plan or _write failed\n", scenes[si].name); return 1; }

        /* Colours: by element; the cartoon's by secondary structure and base,
           as md_render_snap's (for the pictures; the cost is the same) */
        uint32_t* colors = malloc((size_t)n * 4);
        for (uint32_t i = 0; i < n; ++i) {
            uint32_t c = 0;
            if (sys.atom.type_idx && sys.atom.type.color && (size_t)sys.atom.type_idx[i] < sys.atom.type.count) c = sys.atom.type.color[sys.atom.type_idx[i]];
            if (!c) c = md_atomic_number_cpk_color(md_atom_atomic_number(&sys.atom, i));
            colors[i] = c | 0xFF000000u;
        }
        uint32_t* cc = malloc((size_t)n * 4);
        memcpy(cc, colors, (size_t)n * 4);
        md_gpu_addr_t SSB = 0;
        if (topo.backbone_count) {
            const md_secondary_structure_t* ss = md_system_state_secondary_structure(&state, &sys);
            if (!ss && md_system_state_backbone_compute(&state, &sys)) ss = md_system_state_secondary_structure(&state, &sys);
            const size_t nseg = sys.protein_backbone.segment.count;
            if (ss) {
                SSB = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, nseg * 4).gpu;
                md_gpu_upload(s, SSB, ss, nseg * 4);
            }
            for (size_t g = 0; g < nseg; ++g) {
                int32_t ca = sys.protein_backbone.segment.atoms[g].ca;
                if (ca < 0 || (uint32_t)ca >= n) continue;
                int t = ss ? (int)ss[g] : 0;
                cc[ca] = (t >= MD_SECONDARY_STRUCTURE_HELIX_310 && t <= MD_SECONDARY_STRUCTURE_HELIX_PI) ? 0xFF4040E0u
                       : (t == MD_SECONDARY_STRUCTURE_BETA_SHEET || t == MD_SECONDARY_STRUCTURE_BETA_BRIDGE) ? 0xFF30C8F0u : 0xFFC8C8C8u;
            }
        }
        /* about 1 % of the atoms selected: the mask has something to draw */
        uint8_t* sel = calloc(n ? n : 1, 1);                                          /* the marks */
        for (uint32_t i = 0; i < n; i += 97) sel[i] = MD_RENDER_MARK_STATE0;

        md_gpu_addr_t P   = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, (size_t)n * 12).gpu;
        md_gpu_addr_t C   = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, (size_t)n * 4).gpu;
        md_gpu_addr_t CC  = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, (size_t)n * 4).gpu;
        md_gpu_addr_t S   = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, n ? n : 1).gpu;
        md_gpu_addr_t dyn = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
        const uint64_t prof_size = md_render_mol_cartoon_size(&topo) ? md_render_mol_cartoon_size(&topo) : 256;
        md_gpu_addr_t PROF = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, prof_size).gpu;
        if (!P || !C || !CC || !S || !dyn || !PROF) { fprintf(stderr, "out of GPU memory\n"); return 1; }
        md_gpu_upload(s, P, state.xyz, (size_t)n * 12);
        md_gpu_upload(s, C, colors, (size_t)n * 4);
        md_gpu_upload(s, CC, cc, (size_t)n * 4);
        md_gpu_upload(s, S, sel, n ? n : 1);
        md_render_mol_atoms_t atoms = {0};
        atoms.position  = P;
        atoms.marks.data = S;
        md_render_mol_frame_cell(atoms.cell, md_unitcell_flags(&state.unitcell) ? &state.unitcell : NULL);
        if (!md_render_mol_update(kernels, s, &topo, dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, content)) { fprintf(stderr, "md_render_mol_update failed\n"); return 1; }
        const float unit[3] = { 1.0f, 1.0f, 1.0f };
        if (topo.backbone_count && !md_render_mol_cartoon_profile(kernels, s, &topo, PROF, SSB, unit, content)) { fprintf(stderr, "md_render_mol_cartoon_profile failed\n"); return 1; }
        md_gpu_stream_sync(s);

        /* lipid spheres: [0] whole heads, [1] split heads as one, [2] their
           parts (the representation draws [1] or [2]); tubes: control points */
        uint32_t aromatic = 0, lip_tubes = 0;
        const uint32_t lipids = topo.lipid_sphere_count[0] + topo.lipid_sphere_count[1];
        for (int k = 0; k < MD_RENDER_MOL_RING_SIZES; ++k) aromatic += topo.orders.aromatic_count[k];
        for (int k = 0; k < 3; ++k) lip_tubes += topo.lipid_tube_count[k];
        printf("=== %s (%s): %u atoms, %zu bonds; cartoon: %u residues in %u pieces, %u nucleotides, %u lipids (%u tail control points); "
               "bond orders: %u double, %u triple, %u ring circles, %u partners\n",
               scenes[si].name, scenes[si].file, n, (size_t)(sys.bond.count + sys.bond.interaction_count), topo.backbone_count, topo.backbone_chain_count,
               topo.nucleic_count, lipids, lip_tubes, topo.orders.order_count[0], topo.orders.order_count[1], aromatic, topo.orders.partner_count);
        printf("    spacefill's level of detail: %u levels (", topo.lod_levels);
        for (uint32_t j = 0; j < topo.lod_levels; ++j) printf("%s%u", j ? ", " : "", topo.lod_count[j]);
        printf(" points) for %u atoms not of small molecules (%u of small molecules)\n", topo.point_count - topo.small_atom_count, topo.small_atom_count);
        /* The per-frame update of this one copy (the copies share it) */
        {
            double* tu = malloc(reps * sizeof(double));
            for (uint32_t k = 0; k < reps; ++k) {
                md_tick_t t0 = md_tick_now();
                md_render_mol_update(kernels, s, &topo, dyn, &atoms, 0, NULL);
                md_gpu_stream_sync(s);
                tu[k] = md_tick_to_milliseconds(md_tick_now() - t0);
            }
            print_times("md_render_mol_update of one copy (the copy, and what it derives)", tu, reps);
            free(tu);
            pass_prof_t prof = { .s = s };
            md_gpu_stream_sync(s);
            prof.t = md_tick_now();
            md_render_mol_update_hooked(kernels, s, &topo, dyn, &atoms, 0, pass_hook, &prof);
            print_prof("the update", &prof);
        }

        /* The block of copies: along the cell, or the bounds without one */
        double lo[3] = { 1e30, 1e30, 1e30 }, hi[3] = { -1e30, -1e30, -1e30 };
        for (uint32_t i = 0; i < n; ++i) {
            const float* p = (const float*)&state.xyz[i];
            for (int k = 0; k < 3; ++k) { if (p[k] < lo[k]) lo[k] = p[k]; if (p[k] > hi[k]) hi[k] = p[k]; }
        }
        double A[3][3] = { { hi[0] - lo[0], 0, 0 }, { 0, hi[1] - lo[1], 0 }, { 0, 0, hi[2] - lo[2] } };
        if (md_unitcell_flags(&state.unitcell) & (MD_UNITCELL_ORTHO | MD_UNITCELL_TRICLINIC)) md_unitcell_A_extract_double(A, &state.unitcell);

        for (uint32_t gi = 0; gi < n_grid; ++gi) {
            const uint32_t g = grid[gi] ? grid[gi] : 1, n_inst = g * g * g;
            float* xf = malloc((size_t)n_inst * 64);
            for (uint32_t ix = 0, k = 0; ix < g; ++ix) for (uint32_t iy = 0; iy < g; ++iy) for (uint32_t iz = 0; iz < g; ++iz, ++k) {
                float* m = xf + 16 * k;
                memset(m, 0, 64);
                m[0] = m[5] = m[10] = m[15] = 1.0f;
                for (int d = 0; d < 3; ++d) m[12 + d] = (float)(ix * A[0][d] + iy * A[1][d] + iz * A[2][d]);
            }
            double ctr[3], half[3], rad = 0;
            for (int d = 0; d < 3; ++d) {
                const double ext = (g - 1) * (A[0][d] + A[1][d] + A[2][d]);
                ctr[d]  = 0.5 * (lo[d] + hi[d] + ext);
                half[d] = 0.5 * (hi[d] - lo[d] + fabs(ext));
                rad += half[d] * half[d];
            }
            rad = sqrt(rad);
            const double z_front = ctr[2] + half[2];
            printf("\n== %s, %u x %u x %u copies: %llu atoms; block %.0f x %.0f x %.0f A\n", scenes[si].name, g, g, g,
                   (unsigned long long)n * n_inst, 2 * half[0], 2 * half[1], 2 * half[2]);

            for (size_t li = 0; li < n_looks; ++li) {
                if (looks[li].scene != (int)si || (only && !strstr(looks[li].name, only))) continue;
                md_render_mol_rep_t rep;
                memset(&rep, 0, sizeof(rep));
                rep.key = 1;
                rep.color.mode = MD_RENDER_COLOR_POINTS;
                rep.atom_color.data = C;
                switch (looks[li].kind) {
                case HV_CARTOON:
                    rep.type = MD_RENDER_MOL_REP_CARTOON;
                    rep.params.cartoon.profile = PROF;
                    rep.atom_color.data = CC;
                    break;
                case HV_RIBBONS:
                    rep.type = MD_RENDER_MOL_REP_RIBBONS;
                    rep.params.ribbons.half_width = 1.0f;
                    rep.atom_color.data = CC;
                    break;
                case HV_SPACEFILL_RESIDUES:
                    rep.params.spacefill.lod[0] = 1.5f;
                    rep.params.spacefill.lod[1] = 0.75f;
                    /* fall through */
                case HV_SPACEFILL:
                    rep.type = MD_RENDER_MOL_REP_SPACEFILL;
                    rep.params.spacefill.radius_scale = 1.0f;
                    break;
                case HV_LICORICE_ORDERS:
                    rep.bond_orders = true;
                    /* fall through */
                default:
                    rep.type = MD_RENDER_MOL_REP_LICORICE;
                    rep.params.licorice.radius = 0.2f;
                    break;
                }
                if (n_inst > 1) { rep.transform = xf; rep.transform_count = n_inst; }
                md_render_batch_t b[64];
                const uint32_t nb = md_render_mol_emit(&topo, dyn, &atoms, &rep, b, 64);
                printf("-- %s (%u batches)\n", looks[li].name, nb);
                printf("  %-4s %-16s %7s | %17s %17s %17s %17s | %10s %9s %9s %9s %9s %9s | %8s %8s %8s\n", "view", "options", "px/A",
                       "raster (refit)", "raster (camera)", "resolve", "mask", "elements", "outside", "faded", "occluded", "hw", "compute",
                       "clusters", "expanded", "c.occl");
                for (size_t vi = 0; vi < sizeof(views) / sizeof(views[0]); ++vi) {
                    double dist;
                    if (views[vi].px_per_a > 0.0f) dist = 0.5 * H / (tan_half * views[vi].px_per_a);
                    else dist = rad / sin(atan(tan_half * (aspect < 1 ? aspect : 1.0))) - half[2];
                    if (dist < 1.0) dist = 1.0;
                    const double scale = 0.5 * H / (tan_half * dist);
                    for (size_t oi = 0; oi < sizeof(opts) / sizeof(opts[0]); ++oi) {
                        md_render_view_t v = md_render_view_create(r, "heavy");
                        md_render_frame_t f;
                        memset(&f, 0, sizeof(f));
                        f.width = W; f.height = H;
                        f.camera = camera_front(ctr, z_front, dist, aspect);
                        f.batches = b; f.batch_count = nb;
                        f.jitter = MD_RENDER_JITTER_NONE; f.samples = 1;
                        md_render_debug_view(v, opts[oi].options, 6.0f);
                        memcpy(f.content, content, sizeof(content));
                        warm_up_once(s, v, &f);
                        time_draws(s, v, &f, MD_RENDER_CONTENT_GEOMETRY, 2, NULL);     /* the first raster has no pyramid */
                        timing_t tr = time_draws(s, v, &f, MD_RENDER_CONTENT_GEOMETRY, reps, NULL);
                        md_render_stats_t st = {0};
                        md_render_view_stats(v, &st);
                        double* tc = malloc(reps * sizeof(double));
                        for (uint32_t rr = 0; rr < reps; ++rr) {
                            f.camera.view[12] += (float)(0.002 * dist * ((rr & 1) ? -1.0 : 1.0));
                            md_tick_t t0 = md_tick_now();
                            md_render_view_draw(s, v, &f, NULL);
                            md_gpu_stream_sync(s);
                            tc[rr] = md_tick_to_milliseconds(md_tick_now() - t0);
                        }
                        qsort(tc, reps, sizeof(double), cmp_d);
                        timing_t tcam = { tc[0], tc[reps / 2] };
                        free(tc);
                        timing_t tv = time_draws(s, v, &f, MD_RENDER_CONTENT_APPEARANCE, reps, NULL);
                        timing_t tm = time_draws(s, v, &f, MD_RENDER_CONTENT_STATE, reps, NULL);
                        printf("  %-4s %-16s %7.2f | %7.2f / %7.2f %7.2f / %7.2f %7.2f / %7.2f %7.2f / %7.2f | %10llu %9u %9u %9u %9u %9u | %8u %8u %8u\n",
                               views[vi].name, opts[oi].name, scale, tr.best, tr.median, tcam.best, tcam.median, tv.best, tv.median, tm.best, tm.median,
                               (unsigned long long)st.elements, st.outside, st.faded, st.occluded, st.hardware[0] + st.hardware[1], st.compute[0] + st.compute[1],
                               st.clusters, st.clusters_expanded[0] + st.clusters_expanded[1], st.clusters_occluded);
                        if (oi == 0) {
                            /* where the time goes, pass by pass: a camera raster, a
                               raster after the geometry changed, a change of state */
                            const struct { const char* name; int bump; } prof_of[] = {
                                { "camera raster", -1 }, { "refit raster", MD_RENDER_CONTENT_GEOMETRY }, { "state change", MD_RENDER_CONTENT_STATE },
                            };
                            for (int pk = 0; pk < 3; ++pk) {
                                pass_prof_t prof = { .s = s };
                                if (prof_of[pk].bump < 0) f.camera.view[12] += (float)(0.001 * dist);
                                else f.content[prof_of[pk].bump]++;
                                md_gpu_stream_sync(s);
                                prof.t = md_tick_now();
                                md_render_debug_pass_hook(pass_hook, &prof);
                                md_render_view_draw(s, v, &f, NULL);
                                md_render_debug_pass_hook(NULL, NULL);
                                md_gpu_stream_sync(s);
                                print_prof(prof_of[pk].name, &prof);
                            }
                            if (looks[li].kind == HV_CARTOON || looks[li].kind == HV_RIBBONS || looks[li].kind == HV_LICORICE_ORDERS) {
                                /* the probe: spline and polygon fragments keep their proxy's
                                   depth, no hit (the vertex stage and the fill alone), timed
                                   unsynced as the rows, and against the same draws without it */
                                for (int pr = 1; pr >= 0; --pr) {
                                    md_render_debug_raster_probe((uint32_t)pr);
                                    timing_t tp = time_draws(s, v, &f, MD_RENDER_CONTENT_GEOMETRY, reps, NULL);
                                    printf("    refit raster %s: %.2f / %.2f ms\n", pr ? "with the probe (spline and polygon fragments keep their proxy, no hit)" : "without the probe, again", tp.best, tp.median);
                                }
                            }
                            if (looks[li].kind == HV_CARTOON || looks[li].kind == HV_RIBBONS) {
                                /* a spline part's boxes in the hardware raster (one per
                                   group of so many pieces, or one the part: 0), in the
                                   cull's order or nearest first (256 buckets of view
                                   depth, the default) */
                                static const uint32_t groups[] = { 0, 1, 2, 4 };
                                for (int oi = 0; oi < 2; ++oi) {
                                    md_render_debug_spline_order(oi == 0 ? 0u : 256u);
                                    printf("    refit raster, spline boxes %s, of", oi == 0 ? "in the cull's order" : "nearest first");
                                    for (int gi = 0; gi < 4; ++gi) {
                                        md_render_debug_spline_group(groups[gi]);
                                        timing_t tg = time_draws(s, v, &f, MD_RENDER_CONTENT_GEOMETRY, reps, NULL);
                                        if (groups[gi]) printf("%s %u piece%s: %.2f / %.2f", gi ? "," : "", groups[gi], groups[gi] > 1 ? "s" : "", tg.best, tg.median);
                                        else            printf(" the whole part: %.2f / %.2f", tg.best, tg.median);
                                    }
                                    printf(" ms\n");
                                }
                                md_render_debug_spline_group(~0u);         /* the defaults: the device's, */
                                md_render_debug_spline_order(256);         /* 256 buckets */
                            }
                        }
                        md_render_view_destroy(s, v);
                    }
                }
            }
            free(xf);
        }

        md_gpu_stream_sync(s);
        md_gpu_memory_stats_t ms;
        if (md_gpu_memory_stats(dev, MD_GPU_MEM_DEVICE, &ms))
            printf("device memory peak: %.0f MB (held now: %.0f MB of buffers, %.0f MB of textures)\n\n",
                   ms.bytes_peak_in_use / 1048576.0, ms.bytes_in_use / 1048576.0, ms.bytes_textures / 1048576.0);
        md_gpu_free(s, P); md_gpu_free(s, C); md_gpu_free(s, CC); md_gpu_free(s, S); md_gpu_free(s, dyn); md_gpu_free(s, PROF); md_gpu_free(s, topo_mem);
        if (SSB) md_gpu_free(s, SSB);
        md_gpu_stream_sync(s);
        free(colors); free(cc); free(sel);
        md_system_free(&sys);
        md_vm_arena_destroy(alloc);
    }
    md_render_mol_destroy(kernels);
    md_render_destroy(r);
    md_gpu_device_destroy(dev);
    return 0;
}
#endif

#if MD_ENABLE_GPU
/* ==========================================================================
   md_compose: volumes
   ========================================================================= */

bool md_compose_debug_kernel_info(md_compose_ctx_t c, uint32_t i, const char** name, md_gpu_kernel_info_t* info);

static md_gpu_addr_t gpu_copy(md_gpu_stream_t s, const void* src, size_t size) {
    md_gpu_addr_t a = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, size).gpu;
    if (a && !md_gpu_upload(s, a, src, size)) return 0;
    return a;
}

static md_gpu_texture_t tex_make(md_gpu_stream_t s, md_gpu_tex_type_t type, md_gpu_format_t format, md_gpu_tex_usage_t usage,
                                 uint32_t w, uint32_t h, uint32_t d, const void* src, size_t size, const char* label) {
    md_gpu_texture_desc_t td;
    memset(&td, 0, sizeof(td));
    td.type = type; td.format = format; td.usage = usage; td.width = w; td.height = h; td.depth_or_layers = d; td.label = label;
    md_gpu_texture_t t = md_gpu_texture_create(s, &td);
    if (t && src) {
        md_gpu_tex_region_t r;
        memset(&r, 0, sizeof(r));
        if (type != MD_GPU_TEX_3D) r.extent[2] = 1;
        if (!md_gpu_upload_texture(s, t, &r, src, size)) { md_gpu_texture_destroy(t); return NULL; }
    }
    return t;
}

static float half_bits(uint16_t h) {
    const uint32_t e = (h >> 10) & 31u, m = h & 1023u;
    const float v = e == 0 ? m / 16777216.0f : e == 31 ? 65504.0f : ldexpf(1.0f + m / 1024.0f, (int)e - 15);
    return (h & 0x8000u) ? -v : v;
}

/* The compose's target as a PPM: radiance over black, Reinhard, sRGB */
static void dump_compose(md_gpu_stream_t s, md_gpu_texture_t t, uint32_t w, uint32_t h, const char* path) {
    const size_t size = (size_t)w * h * 8;
    md_gpu_tex_region_t r;
    memset(&r, 0, sizeof(r));
    r.extent[2] = 1;
    md_gpu_mem_t rb = md_gpu_malloc(s, MD_GPU_MEM_HOST_READ, size);
    if (!rb.cpu || !md_gpu_copy_from_texture(s, rb.gpu, t, &r)) { if (rb.gpu) md_gpu_free(s, rb.gpu); return; }
    md_gpu_stream_sync(s);
    FILE* f = fopen(path, "wb");
    if (f) {
        fprintf(f, "P6\n%u %u\n255\n", w, h);
        const uint16_t* px = (const uint16_t*)rb.cpu;
        for (size_t i = 0; i < (size_t)w * h; ++i) {
            for (int k = 0; k < 3; ++k) {
                float c = half_bits(px[4 * i + k]);
                c = c > 0.0f ? c / (1.0f + c) : 0.0f;
                c = c <= 0.0031308f ? 12.92f * c : 1.055f * powf(c, 1.0f / 2.4f) - 0.055f;
                fputc((int)(c * 255.0f + 0.5f), f);
            }
        }
        fclose(f);
    }
    md_gpu_free(s, rb.gpu);
}

/* The GPU's time of one compose, its own submission: the best and the median of reps, ms */
static bool time_compose(md_gpu_stream_t s, md_compose_ctx_t cx, md_render_view_t view, md_compose_desc_t* d,
                         uint32_t reps, double* best, double* median) {
    double* t = malloc((reps + 2) * sizeof(double));
    uint32_t n = 0;
    for (uint32_t rr = 0; rr < reps + 2; ++rr) {
        d->frame = rr;
        md_gpu_stream_record(s);                         /* what came before: a submission of its own */
        if (!md_compose(s, cx, view, d)) { free(t); return false; }
        md_gpu_sync_t sy = md_gpu_stream_record(s);
        md_gpu_sync_wait(sy);
        double sec = -1.0;
        for (int i = 0; i < 1000 && !md_gpu_sync_gpu_seconds(sy, &sec); ++i) md_thread_sleep(1);
        if (rr >= 2 && sec >= 0.0) t[n++] = sec * 1.0e3;  /* the first two warm up */
    }
    if (!n) { free(t); return false; }
    qsort(t, n, sizeof(double), cmp_d);
    *best = t[0]; *median = t[n / 2];
    free(t);
    return true;
}

static int run_compose(int argc, char** argv) {
    uint32_t W = 1920, H = 1080, reps = 20;
    uint32_t sizes[8] = { 48, 96 }, n_sizes = 2;
    const char* dump = NULL;
    for (int i = 0; i < argc; ++i) {
        if (!strcmp(argv[i], "--res") && i + 1 < argc) {
            if (sscanf(argv[++i], "%ux%u", &W, &H) != 2) return 2;
        } else if (!strcmp(argv[i], "--reps") && i + 1 < argc) {
            reps = (uint32_t)atoi(argv[++i]);
        } else if (!strcmp(argv[i], "--vol") && i + 1 < argc) {
            n_sizes = 0;
            for (char* p = argv[++i]; *p && n_sizes < 8; ) { sizes[n_sizes++] = (uint32_t)strtoul(p, &p, 10); if (*p == ',') ++p; }
        } else if (!strcmp(argv[i], "--dump") && i + 1 < argc) {
            dump = argv[++i];
        }
    }
    if (reps < 1) reps = 1;

    md_gpu_device_desc_t dd = {0};
    dd.label = "md_render_bench";
    md_gpu_device_t dev = md_gpu_device_create(&dd);
    if (!dev) { fprintf(stderr, "no GPU device: %s\n", md_gpu_last_error()); return 1; }
    md_gpu_device_info_t info;
    md_gpu_device_info(dev, &info);
    md_gpu_stream_t s = md_gpu_stream_default(dev, MD_GPU_STREAM_GRAPHICS);
    md_render_ctx_t r = md_render_create(dev, NULL);
    md_compose_ctx_t cx = md_compose_create(dev);
    md_render_view_t view = r ? md_render_view_create(r, "compose") : NULL;
    if (!s || !r || !cx || !view) { fprintf(stderr, "md_render or md_compose could not start\n"); return 1; }

    printf("mdlib %s\n", MD_BENCH_SOURCE_REV);
    printf("device: %s (%s)\n", info.name, info.driver);
    {
        const char* kn; md_gpu_kernel_info_t ki;
        for (uint32_t i = 0; md_compose_debug_kernel_info(cx, i, &kn, &ki); ++i)
            if (ki.stats[0]) printf("  kernel md_compose %-12s %s\n", kn, ki.stats);
    }
    printf("target %ux%u, GPU time of one compose, ms (best / median of %u)\n\n", W, H, reps);

    /* the molecule: 40 atoms within 3 A of the box's centre, the origin */
    enum { NA = 40 };
    float pos[3 * NA], rad[NA];
    uint32_t seed = 12345u;
    for (int i = 0; i < NA; ++i) {
        for (int k = 0; k < 3; ++k) { seed = seed * 1664525u + 1013904223u; pos[3 * i + k] = ((seed >> 8) / 16777216.0f * 2.0f - 1.0f) * 3.0f; }
        rad[i] = 0.6f + 0.1f * (float)(i % 5);
    }
    md_render_batch_t b;
    memset(&b, 0, sizeof(b));
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = NA; b.points.count = NA;
    b.points.position = gpu_copy(s, pos, sizeof(pos));
    b.points.radius   = gpu_copy(s, rad, sizeof(rad));
    b.style.spheres.radius_scale = 1.0f;
    b.color.mode = MD_RENDER_COLOR_UNIFORM; b.color.uniform = 0xFFC0C0C0u;

    /* the box [-6, 6]^3, filling 70 % of the view's height at its centre */
    const double ctr[3] = { 0, 0, 0 };
    md_render_camera_t cam = camera_front(ctr, 6.0, 14.7, (float)W / (float)H);
    md_render_frame_t f;
    memset(&f, 0, sizeof(f));
    f.width = W; f.height = H; f.camera = cam; f.batches = &b; f.batch_count = 1;
    f.jitter = MD_RENDER_JITTER_NONE; f.samples = 1;
    if (!md_render_view_draw(s, view, &f, NULL)) { fprintf(stderr, "the scene could not be drawn\n"); return 1; }
    md_gpu_texture_t out = tex_make(s, MD_GPU_TEX_2D, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_STORAGE, W, H, 1, NULL, 0, "compose");

    /* the transfer function over [-1, 1]: transparent about 0, the lobes' colours toward either end */
    uint32_t tf[64];
    for (int i = 0; i < 64; ++i) {
        const float v = (i + 0.5f) / 64.0f * 2.0f - 1.0f, m = fabsf(v);
        const float al = m < 0.05f ? 0.0f : fminf((m - 0.05f) / 0.5f, 1.0f) * 0.5f;
        const uint32_t cr = v < 0 ? 220 : 60, cg = 90, cb = v < 0 ? 60 : 220;
        tf[i] = cr | (cg << 8) | (cb << 16) | ((uint32_t)(al * 255.0f + 0.5f) << 24);
    }
    md_gpu_texture_t tft = tex_make(s, MD_GPU_TEX_2D, MD_GPU_FORMAT_RGBA8_UNORM, MD_GPU_TEX_SAMPLED, 64, 1, 1, tf, sizeof(tf), "transfer");

    md_compose_desc_t d;
    memset(&d, 0, sizeof(d));
    d.camera = cam; d.target = out; d.ao = 5.0f;
    d.shading.mode = MD_COMPOSE_SHADING_PBR;
    d.shading.light_dir[0] = 0.3f; d.shading.light_dir[1] = 0.6f; d.shading.light_dir[2] = 0.75f;
    d.shading.light_strength = 1.0f;
    for (int k = 0; k < 3; ++k) { d.shading.dir_radiance[k] = 2.0f; d.shading.sky_radiance[k] = 0.4f; d.shading.ground_radiance[k] = 0.2f; }
    d.shading.roughness = 0.4f; d.shading.f0 = 0.04f;

    double best, med;
    if (time_compose(s, cx, view, &d, reps, &best, &med)) printf("no volume                        %8.3f %8.3f\n", best, med);
    if (dump) {
        char path[512];
        snprintf(path, sizeof(path), "%s_none.ppm", dump);
        dump_compose(s, out, W, H, path);
    }
    d.shadows = true; d.light_radius = 0.0873f;    /* 5 degrees */
    if (time_compose(s, cx, view, &d, reps, &best, &med)) printf("no volume, shadows               %8.3f %8.3f\n", best, med);
    if (dump) {
        char path[512];
        snprintf(path, sizeof(path), "%s_shadows.ppm", dump);
        dump_compose(s, out, W, H, path);
    }
    d.shadows = false;

    for (uint32_t si = 0; si < n_sizes; ++si) {
        const uint32_t N = sizes[si];
        if (N < 2) continue;
        /* an orbital: x exp(-|p|^2 / (2 0.3^2)) over p in [-1, 1]^3, its largest 1 */
        float* fv = malloc((size_t)N * N * N * 4);
        const double peak = 0.3 * exp(-0.5);
        for (uint32_t z = 0; z < N; ++z) for (uint32_t y = 0; y < N; ++y) for (uint32_t x = 0; x < N; ++x) {
            const double px = (x + 0.5) / N * 2 - 1, py = (y + 0.5) / N * 2 - 1, pz = (z + 0.5) / N * 2 - 1;
            const double r2 = px * px + py * py + pz * pz;
            fv[((size_t)z * N + y) * N + x] = (float)(px * exp(-r2 / (2 * 0.09)) / peak);
        }
        md_gpu_texture_t ft = tex_make(s, MD_GPU_TEX_3D, MD_GPU_FORMAT_R32_FLOAT, MD_GPU_TEX_SAMPLED, N, N, N, fv, (size_t)N * N * N * 4, "field");
        free(fv);
        if (!ft || !tft) { fprintf(stderr, "the volume could not be made\n"); return 1; }

        md_compose_volume_t v;
        memset(&v, 0, sizeof(v));
        v.field = ft;
        v.model[0] = v.model[5] = v.model[10] = 12.0f;
        v.model[12] = v.model[13] = v.model[14] = -6.0f; v.model[15] = 1.0f;
        v.clip_max[0] = v.clip_max[1] = v.clip_max[2] = 1.0f;
        v.transfer_range[0] = -1.0f; v.transfer_range[1] = 1.0f;
        v.iso_values[0] = 0.1f;  v.iso_colors[0][0] = 0.2f; v.iso_colors[0][1] = 0.4f; v.iso_colors[0][2] = 0.9f;
        v.iso_values[1] = -0.1f; v.iso_colors[1][0] = 0.9f; v.iso_colors[1][1] = 0.3f; v.iso_colors[1][2] = 0.2f;
        d.volumes = &v; d.volume_count = 1;

        const struct { const char* name; const char* file; uint32_t isos; float alpha; bool dvr; } cases[] = {
            { "isosurfaces",                "iso",       0, 1.0f, false },
            { "isosurfaces, translucent",   "iso_half",  0, 0.5f, false },
            { "emission (DVR)",             "dvr",       1, 1.0f, true  },
            { "isosurfaces + emission",     "iso_dvr",   0, 1.0f, true  },
            { "translucent + emission",     "half_dvr",  0, 0.5f, true  },
        };
        printf("volume %u^3\n", N);
        for (size_t ci = 0; ci < sizeof(cases) / sizeof(cases[0]); ++ci) {
            v.iso_count = cases[ci].isos ? 0 : 2;
            v.iso_colors[0][3] = v.iso_colors[1][3] = cases[ci].alpha;
            v.transfer = cases[ci].dvr ? tft : NULL;
            if (time_compose(s, cx, view, &d, reps, &best, &med)) printf("  %-30s %8.3f %8.3f\n", cases[ci].name, best, med);
            else printf("  %-30s failed: %s\n", cases[ci].name, md_gpu_last_error());
            if (dump) {
                char path[512];
                snprintf(path, sizeof(path), "%s_%u_%s.ppm", dump, N, cases[ci].file);
                dump_compose(s, out, W, H, path);
            }
        }
        md_gpu_texture_destroy(ft);
    }

    md_gpu_stream_sync(s);
    md_gpu_texture_destroy(out);
    md_gpu_texture_destroy(tft);
    md_gpu_free(s, b.points.position);
    md_gpu_free(s, b.points.radius);
    md_render_view_destroy(s, view);
    md_compose_destroy(cx);
    md_render_destroy(r);
    md_gpu_device_destroy(dev);
    return 0;
}
/* =========================================================================
   mesh: a large triangle mesh, its vertices shared, its levels of detail
   ========================================================================= */

typedef struct surf_t {
    uint32_t  atoms, nv, ni;
    float*    pos;      /* 3 per vertex, Angstrom */
    float*    nrm;
    float*    val;
    uint32_t* idx;
    float     lo, hi;   /* the values' 2nd and 98th percentile */
    double    ctr[3], radius;
    double    seconds;
    bool      on_gpu;   /* the mesh extracted on the GPU (md_gto_iso_gpu_extract), else the CPU's reference */
    uint32_t  open_edges;   /* the GPU's: crossing edges whose four cells were not all there (0) */
} surf_t;

static int cmp_f(const void* a, const void* b) { const float x = *(const float*)a, y = *(const float*)b; return x < y ? -1 : x > y; }

#define BOHR 0.529177210903

/* The (first max_atoms, unless 0) atoms of a PDB file's ATOM records as Gaussians exp(-0.2 r^2) (bohr), the surface where they add up to 0.3: about
   a solvent excluded one. On it a screened potential of partial charges by element, so that polar groups show.
   With a device the surface is extracted on the GPU as the orbital it is: the CPU's mesh, in float (1486 atoms at 0.12 bohr: 11 s, against
   223 s on the CPU, and 8 of 11 M triangles otherwise, near ties). Without one, or should the GPU fail, the CPU's double precision reference
   extracts it. gpu_density: on the GPU as a density, psi^2 = 0.09, the same surface (psi is positive everywhere: s functions, positive
   coefficients): the same mesh, through the GPU's corner kernel of one function (iso_corners_list_f1v4, which wrote psi for a
   density's psi^2 before 2026-12-16: 8 % of the triangles lost at 5 atoms, 75 % at 1486). */
static bool surface_make(surf_t* s, const char* path, double h, uint32_t max_atoms, md_gpu_device_t dev, bool gpu_density) {
    memset(s, 0, sizeof(*s));
    md_tick_t t0 = md_tick_now();
    FILE* f = fopen(path, "rb");
    if (!f) { fprintf(stderr, "could not open '%s'\n", path); return false; }
    float *xyz = NULL, *q = NULL;
    uint32_t n = 0, cap = 0;
    char l[256];
    while (fgets(l, sizeof(l), f)) {
        if (strncmp(l, "ATOM", 4) || strlen(l) < 54) continue;
        if (max_atoms && n == max_atoms) break;
        if (n == cap) { cap = cap ? 2 * cap : 4096; xyz = realloc(xyz, (size_t)cap * 12); q = realloc(q, (size_t)cap * 4); }
        for (int k = 0; k < 3; ++k) { char t[9] = {0}; memcpy(t, l + 30 + 8 * k, 8); xyz[3 * n + k] = (float)(atof(t) / BOHR); }
        const char e = l[13];
        q[n++] = !strncmp(l + 13, "OD", 2) || !strncmp(l + 13, "OE", 2) ? -0.8f : !strncmp(l + 13, "NZ", 2) || !strncmp(l + 13, "NH", 2) ? 0.6f :
                 e == 'O' ? -0.55f : e == 'N' ? -0.35f : e == 'C' ? 0.22f : 0.1f;
    }
    fclose(f);
    if (!n) { fprintf(stderr, "no atoms in '%s'\n", path); free(xyz); free(q); return false; }
    s->atoms = n;

    md_allocator_i* alloc = md_get_heap_allocator();
    md_gto_shell_t* sh = malloc(n * sizeof(md_gto_shell_t));
    float* alpha = malloc((size_t)n * 4); float* coeff = malloc((size_t)n * 4); double* c = malloc((size_t)n * 8);
    for (uint32_t i = 0; i < n; ++i) { sh[i] = (md_gto_shell_t){ i, i, 1, 0 }; alpha[i] = 0.2f; coeff[i] = 1.0f; c[i] = 1.0; }
    const md_gto_basis_t basis = { n, n, sh, alpha, coeff };
    md_gto_iso_field_t* field = NULL;
    md_gto_iso_cache_t* cache = NULL;
    md_gto_iso_mesh_t m;
    memset(&m, 0, sizeof(m));
    bool ok = false;
#if MD_ENABLE_GPU
    if (dev) {
        md_gpu_stream_t gs = md_gpu_stream_default(dev, MD_GPU_STREAM_COMPUTE);
        if (gpu_density) md_gto_gpu_initialize(dev);    /* the density's tiles, built on the device */
        md_gto_iso_gpu_initialize(dev);
        const double one = 1.0;
        md_gto_iso_field_t* gf = gpu_density ? md_gto_iso_field_create_products(&basis, xyz, 0, c, NULL, &one, 1, alloc) : md_gto_iso_field_create(&basis, xyz, 0, c, alloc);
        const md_gto_iso_field_t* fl[1] = { gf };
        md_gto_iso_gpu_set_t* set = gf && gs ? md_gto_iso_gpu_set_create(gs, &basis, xyz, 0, fl, 1, alloc) : NULL;
        md_gto_iso_gpu_desc_t gd = { .cell_size = h, .project_iterations = 8, .relax_iterations = 3 };
        gd.iso[0] = gpu_density ? 0.09 : 0.3; gd.sheets[0] = MD_GTO_ISO_SHEET_POSITIVE;
        md_gto_iso_gpu_mesh_t gm;
        if (set && md_gto_iso_gpu_extract(gs, set, &gd, &gm)) {
            s->open_edges = gm.open_edges;
            ok = md_gto_iso_gpu_mesh_read(gs, &gm, 0, &m, alloc) && m.index_count;
            md_gto_iso_gpu_mesh_free(gs, &gm);
        }
        if (set) md_gto_iso_gpu_set_destroy(gs, set);
        if (gf) md_gto_iso_field_destroy(gf);
        md_gto_iso_gpu_shutdown();
        if (gpu_density) md_gto_gpu_shutdown();
        if (!ok) {
            if (m.index) md_gto_iso_mesh_free(&m);
            memset(&m, 0, sizeof(m));
            fprintf(stderr, "%s: the CPU extracts the surface\n", set ? "the GPU could not extract the surface" : "no GPU set of the field");
        }
        s->on_gpu = ok;
    }
#else
    (void)dev;
#endif
    if (!ok) {
        field = md_gto_iso_field_create(&basis, xyz, 0, c, alloc);
        cache = field ? md_gto_iso_cache_create(field, &(md_gto_iso_cache_desc_t){ .cell_size = h, .iso_min = 0.3 }, alloc) : NULL;
        ok = cache && md_gto_iso_mesh_extract(&m, cache, &(md_gto_iso_mesh_desc_t){ .iso = 0.3, .sheets = MD_GTO_ISO_SHEET_POSITIVE,
                                                                                    .project_iterations = 8, .relax_iterations = 3 }, alloc) && m.index_count;
    }
    if (ok) {
        s->nv = m.vertex_count; s->ni = m.index_count;
        s->pos = malloc((size_t)s->nv * 12); s->nrm = malloc((size_t)s->nv * 12); s->val = malloc((size_t)s->nv * 4); s->idx = malloc((size_t)s->ni * 4);
        memcpy(s->nrm, m.normal, (size_t)s->nv * 12);
        memcpy(s->idx, m.index, (size_t)s->ni * 4);
        /* the atoms in cells of 10 bohr, for the potential's sum within its reach (20 bohr) at each vertex */
        const float cs = 10.0f;
        float alo[3] = { FLT_MAX, FLT_MAX, FLT_MAX }, ahi[3] = { -FLT_MAX, -FLT_MAX, -FLT_MAX };
        for (uint32_t a = 0; a < n; ++a) for (int k = 0; k < 3; ++k) { alo[k] = fminf(alo[k], xyz[3 * a + k]); ahi[k] = fmaxf(ahi[k], xyz[3 * a + k]); }
        int gd3[3];
        for (int k = 0; k < 3; ++k) gd3[k] = (int)((ahi[k] - alo[k]) / cs) + 1;
        const size_t ncell = (size_t)gd3[0] * gd3[1] * gd3[2];
        uint32_t* cstart = calloc(ncell + 1, 4);
        uint32_t* corder = malloc((size_t)n * 4);
        uint32_t* acell = malloc((size_t)n * 4);
        for (uint32_t a = 0; a < n; ++a) {
            int g[3];
            for (int k = 0; k < 3; ++k) { g[k] = (int)((xyz[3 * a + k] - alo[k]) / cs); g[k] = g[k] < 0 ? 0 : g[k] >= gd3[k] ? gd3[k] - 1 : g[k]; }
            acell[a] = (uint32_t)((g[2] * gd3[1] + g[1]) * gd3[0] + g[0]);
            ++cstart[acell[a] + 1];
        }
        for (size_t k = 0; k < ncell; ++k) cstart[k + 1] += cstart[k];
        {
            uint32_t* fill = malloc(ncell * 4);
            memcpy(fill, cstart, ncell * 4);
            for (uint32_t a = 0; a < n; ++a) corder[fill[acell[a]]++] = a;
            free(fill);
        }
        for (uint32_t i = 0; i < s->nv; ++i) {
            const float* p = m.position + 3 * (size_t)i;
            int g0[3], g1[3];
            for (int k = 0; k < 3; ++k) {
                g0[k] = (int)floorf((p[k] - 20.0f - alo[k]) / cs); g1[k] = (int)floorf((p[k] + 20.0f - alo[k]) / cs);
                g0[k] = g0[k] < 0 ? 0 : g0[k]; g1[k] = g1[k] >= gd3[k] ? gd3[k] - 1 : g1[k];
            }
            double v = 0;
            for (int gz = g0[2]; gz <= g1[2]; ++gz) for (int gy = g0[1]; gy <= g1[1]; ++gy) for (int gx = g0[0]; gx <= g1[0]; ++gx) {
                const size_t cell = ((size_t)gz * gd3[1] + gy) * gd3[0] + gx;
                for (uint32_t j = cstart[cell]; j < cstart[cell + 1]; ++j) {
                    const uint32_t a = corder[j];
                    const float x = p[0] - xyz[3 * a], y = p[1] - xyz[3 * a + 1], z = p[2] - xyz[3 * a + 2], d2 = x * x + y * y + z * z;
                    if (d2 < 400.0f) { const float d = sqrtf(d2); v += q[a] / d * expf(-d * 0.125f); }
                }
            }
            s->val[i] = (float)v;
            for (int k = 0; k < 3; ++k) { s->pos[3 * (size_t)i + k] = (float)(p[k] * BOHR); s->ctr[k] += p[k] * BOHR / s->nv; }
        }
        for (uint32_t i = 0; i < s->nv; ++i) {
            double d = 0;
            for (int k = 0; k < 3; ++k) { const double e = s->pos[3 * (size_t)i + k] - s->ctr[k]; d += e * e; }
            s->radius = fmax(s->radius, sqrt(d));
        }
        free(cstart); free(corder); free(acell);
        float* o = malloc((size_t)s->nv * 4);
        memcpy(o, s->val, (size_t)s->nv * 4);
        qsort(o, s->nv, 4, cmp_f);
        s->lo = o[s->nv / 50]; s->hi = o[s->nv - 1 - s->nv / 50];
        free(o);
        md_gto_iso_mesh_free(&m);
    } else {
        fprintf(stderr, "no surface of '%s' at %.2f bohr\n", path, h);
    }
    if (cache) md_gto_iso_cache_destroy(cache);
    if (field) md_gto_iso_field_destroy(field);
    free(sh); free(alpha); free(coeff); free(c); free(xyz); free(q);
    s->seconds = md_tick_to_milliseconds(md_tick_now() - t0) * 1.0e-3;
    return ok;
}

/* What draws cost on the GPU by its own clock (md_gpu_stream_profile), the operations of a name in one sum */
#define MESH_MAX_OPS 48
typedef struct gpu_ops_t {
    uint32_t n;
    char     name[MESH_MAX_OPS][48];
    double   ms[MESH_MAX_OPS];          /* of all draws */
} gpu_ops_t;

typedef struct raster_timing_t { double gpu, gpu_lo, gpu_hi, wall; } raster_timing_t;     /* ms: the median, the 10th and 90th percentile; the median on the host */

/* The time of what the stream has run since the last call (it is synced), by name into ops when given */
static double take_gpu_ms(md_gpu_stream_t s, gpu_ops_t* ops) {
    md_gpu_timing_t t[256];
    double sum = 0;
    for (size_t n; (n = md_gpu_stream_profile_take(s, t, 256)) > 0;) {
        for (size_t i = 0; i < n; ++i) {
            if (t[i].seconds < 0) continue;
            const double ms = t[i].seconds * 1.0e3;
            sum += ms;
            if (!ops) continue;
            uint32_t k = 0;
            while (k < ops->n && strcmp(ops->name[k], t[i].name)) ++k;
            if (k == ops->n) {
                if (k == MESH_MAX_OPS) continue;
                memcpy(ops->name[k], t[i].name, sizeof(t[i].name));
                ops->n++;
            }
            ops->ms[k] += ms;
        }
    }
    return sum;
}

/* reps rasters, each synced, the camera turned by `deg` a draw about the centre (0: still), after at least two, and
   200 ms of them, to settle the visible set, the lists and the GPU's clocks */
static raster_timing_t time_rasters(md_gpu_stream_t s, md_render_view_t v, md_render_frame_t* f, const double ctr[3], double deg, uint32_t reps, gpu_ops_t* ops) {
    double* g = malloc(reps * sizeof(double));
    double* t = malloc(reps * sizeof(double));
    const md_render_camera_t cam0 = f->camera;
    const md_tick_t begin = md_tick_now();
    uint32_t skip = 0;                  /* draws before the first one kept */
    bool settled = false;
    f->redraw = true;
    for (uint32_t r = 0; r < reps + skip || !settled; ++r) {
        if (!settled && r >= 2 && md_tick_to_milliseconds(md_tick_now() - begin) >= 200.0) { settled = true; skip = r; }
        const double a = deg * r * 3.14159265358979 / 180.0, ca = cos(a), sa = sin(a);
        /* V T(c) Ry(a) T(-c) */
        float m[16] = { (float)ca, 0, (float)-sa, 0,  0, 1, 0, 0,  (float)sa, 0, (float)ca, 0,  0, 0, 0, 1 };
        m[12] = (float)(ctr[0] - ca * ctr[0] - sa * ctr[2]); m[14] = (float)(ctr[2] + sa * ctr[0] - ca * ctr[2]);
        for (int c = 0; c < 4; ++c) for (int i = 0; i < 4; ++i) {
            double e = 0;
            for (int k = 0; k < 4; ++k) e += (double)cam0.view[4 * k + i] * m[4 * c + k];
            f->camera.view[4 * c + i] = (float)e;
        }
        md_tick_t t0 = md_tick_now();
        md_render_view_draw(s, v, f, NULL);
        md_gpu_stream_sync(s);
        const double wall = md_tick_to_milliseconds(md_tick_now() - t0), gpu = take_gpu_ms(s, settled ? ops : NULL);
        if (settled) { t[r - skip] = wall; g[r - skip] = gpu; }
    }
    f->camera = cam0;
    qsort(t, reps, sizeof(double), cmp_d);
    qsort(g, reps, sizeof(double), cmp_d);
    raster_timing_t out = { g[reps / 2], g[reps / 10], g[reps - 1 - reps / 10], t[reps / 2] };
    free(t);
    free(g);
    return out;
}

/* The mesh simplified once, to an error of 1 px where an Angstrom is px_per_a of them, by what md_mesh_lod counts
   as one (its defaults), on the mesh's own vertices: what the levels of detail are to be measured against. Its
   triangles are put in an order of space again. */
static uint32_t* simplify_once(const surf_t* m, double px_per_a, uint32_t* out_count) {
    float* at = malloc((size_t)m->nv * 16);
    uint32_t* o = malloc((size_t)m->ni * 4);
    for (uint32_t i = 0; i < m->nv; ++i) {
        const float x = (m->val[i] - m->lo) / (m->hi - m->lo);
        memcpy(at + 4 * (size_t)i, m->nrm + 3 * (size_t)i, 12);
        at[4 * (size_t)i + 3] = x < 0 ? 0 : x > 1 ? 1 : x;
    }
    const float weight[4] = { 0.5f, 0.5f, 0.5f, 2.0f };
    const size_t n = meshopt_simplifyWithAttributes(o, m->idx, m->ni, m->pos, m->nv, 12, at, 16, weight, 4, NULL, 0, (float)(1.0 / px_per_a),
                                                    meshopt_SimplifyErrorAbsolute | meshopt_SimplifyPermissive, NULL);
    meshopt_spatialSortTriangles(o, o, n, m->pos, m->nv, 12);
    free(at);
    *out_count = (uint32_t)n;
    return o;
}

/* Whether name is one of a comma-separated list, or the list (no comma) a part of it */
static bool way_listed(const char* list, const char* name) {
    if (!strchr(list, ',')) return strstr(name, list) != NULL;
    const size_t n = strlen(name);
    for (const char* p = list; *p; ) {
        const char* e = strchr(p, ',');
        const size_t l = e ? (size_t)(e - p) : strlen(p);
        if (l == n && !strncmp(p, name, n)) return true;
        if (!e) break;
        p = e + 1;
    }
    return false;
}

static int run_mesh(int argc, char** argv) {
    uint32_t W = 1920, H = 1080, reps = 100, atoms = 0;
    double h = 0.3, once = 50.0;
    float px = 1.0f;
    const char *path = MD_BENCHMARK_DATA_DIR "/1a64.pdb", *only = NULL, *dump = NULL, *only_way = NULL;
    bool prof = false, cpu_mesh = false, gpu_density = false;
    for (int i = 0; i < argc; ++i) {
        if (!strcmp(argv[i], "--res") && i + 1 < argc) { if (sscanf(argv[++i], "%ux%u", &W, &H) != 2) return 2; }
        else if (!strcmp(argv[i], "--reps") && i + 1 < argc) reps = (uint32_t)atoi(argv[++i]);
        else if (!strcmp(argv[i], "--cpu-mesh")) cpu_mesh = true;
        else if (!strcmp(argv[i], "--gpu-density")) gpu_density = true;
        else if (!strcmp(argv[i], "--h") && i + 1 < argc) h = atof(argv[++i]);
        else if (!strcmp(argv[i], "--px") && i + 1 < argc) px = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--once") && i + 1 < argc) once = atof(argv[++i]);
        else if (!strcmp(argv[i], "--atoms") && i + 1 < argc) atoms = (uint32_t)atoi(argv[++i]);
        else if (!strcmp(argv[i], "--look") && i + 1 < argc) only = argv[++i];
        else if (!strcmp(argv[i], "--way") && i + 1 < argc) only_way = argv[++i];
        else if (!strcmp(argv[i], "--dump") && i + 1 < argc) dump = argv[++i];
        else if (!strcmp(argv[i], "--prof")) prof = true;
        else if (argv[i][0] != '-') path = argv[i];
        else { fprintf(stderr, "unknown option '%s'\n", argv[i]); return 2; }
    }
    if (reps < 1) reps = 1;
    if (!(once > 0)) { fprintf(stderr, "--once: pixels per Angstrom, above 0\n"); return 2; }

    md_gpu_device_t dev = md_gpu_device_create(&(md_gpu_device_desc_t){ .label = "md_render_bench" });
    if (!dev) { fprintf(stderr, "no GPU device: %s\n", md_gpu_last_error()); return 1; }
    md_gpu_device_info_t info;
    md_gpu_device_info(dev, &info);
    md_gpu_stream_t s = md_gpu_stream_default(dev, MD_GPU_STREAM_GRAPHICS);
    md_render_ctx_t r = md_render_create(dev, NULL);
    md_compose_ctx_t cx = dump ? md_compose_create(dev) : NULL;
    if (!s || !r || (dump && !cx)) { fprintf(stderr, "md_render could not start\n"); return 1; }
    printf("mdlib %s\n", MD_BENCH_SOURCE_REV);
    printf("device: %s (%s), SV_PrimitiveID in fragments: %s, GPU clock: %s\n", info.name, info.driver, info.fragment_primitive_id ? "yes" : "no (vertices not shared)", info.timestamps ? "yes" : "no (the GPU's times are 0)");
    fflush(stdout);

    surf_t m;
    if (!surface_make(&m, path, h, atoms, cpu_mesh ? NULL : dev, gpu_density)) return 1;
    printf("surface of %s: %u atoms at %.2f bohr, %u vertices, %u triangles, %.0f A across, made in %.1f s on the %s", path, m.atoms, h, m.nv, m.ni / 3,
           2 * m.radius, m.seconds, m.on_gpu ? (gpu_density ? "GPU, as a density" : "GPU") : "CPU");
    if (m.on_gpu && m.open_edges) printf(" (%u open edges: cells dropped)", m.open_edges);
    printf("\n");
    fflush(stdout);
    md_mesh_lod_t lod;
    md_tick_t t0 = md_tick_now();
    if (!md_mesh_lod_build(&lod, &(md_mesh_lod_desc_t){ .position = m.pos, .vertex_count = m.nv, .index = m.idx, .index_count = m.ni, .normal = m.nrm,
                                                        .value = m.val, .value_beg = m.lo, .value_end = m.hi }, md_get_heap_allocator())) return 1;
    const double lod_s = md_tick_to_milliseconds(md_tick_now() - t0) * 1.0e-3;
    uint32_t fine_c = 0;
    while (fine_c < lod.cluster_count && lod.cut[fine_c].level == 0) ++fine_c;
    printf("levels of detail: %u levels, %u clusters, %u triangles in all, built in %.2f s on a thread (%.2f M triangles/s)\n",
           lod.level_count, lod.cluster_count, lod.triangle_count, lod_s, m.ni / 3 / lod_s * 1.0e-6);
    uint32_t once_n = 0;
    t0 = md_tick_now();
    uint32_t* once_idx = simplify_once(&m, once, &once_n);
    printf("simplified once: %u triangles, 1 px of error at %.0f px/A, in %.2f s on a thread\n", once_n / 3, once, md_tick_to_milliseconds(md_tick_now() - t0) * 1.0e-3);
    /* meshlets: 48-bit positions (mb), packed in 32 (mb32); and 30 and 28 bits for their grids alone */
    md_render_meshlets_build_t mb = {0}, mb32 = {0};
    for (uint32_t pb = 48; pb >= 28; pb = pb == 48 ? 32 : pb - 2) {
        md_render_meshlets_build_t x;
        md_render_meshlets_input_t in = { .position = m.pos, .point_count = m.nv, .index = m.idx, .index_count = m.ni, .position_bits = pb };
        t0 = md_tick_now();
        if (!md_render_meshlets_build(&x, &in, md_get_heap_allocator())) { fprintf(stderr, "meshlets could not be built\n"); return 1; }
        const double msh_s = md_tick_to_milliseconds(md_tick_now() - t0) * 1.0e-3;
        printf("meshlets, %u-bit positions: %u (%u triangles, %u vertices, %.2f triangles a meshlet), %.1f MB (%.1f B a triangle; the index and positions as they are: %.1f), "
               "grid %.3g A (%.3g A at most off), built in %.2f s on a thread (%.2f M triangles/s)\n", pb,
               x.desc.meshlet_count, x.triangle_count, x.vertex_count, (double)x.triangle_count / x.desc.meshlet_count, x.bytes * 1.0e-6,
               (double)x.bytes / x.triangle_count, (double)(m.ni * 4ull + m.nv * 12ull) / (m.ni / 3), x.desc.step, x.max_error, msh_s, m.ni / 3 / msh_s * 1.0e-6);
        if (pb == 48) mb = x; else if (pb == 32) mb32 = x; else md_render_meshlets_free(&x, md_get_heap_allocator());
    }
    printf("target %ux%u, %.2f px of error in the levels, %u draws per measurement, ms per draw: on the GPU the median (10th .. 90th percentile), and the median on the host with the sync\n", W, H, px, reps);

    const uint32_t map[5] = { 0xFF2020C0u, 0xFF80A0F0u, 0xFFF4F4F4u, 0xFFF0A080u, 0xFFC03020u };
    md_render_batch_t b;
    memset(&b, 0, sizeof(b));
    b.kind = MD_RENDER_TRIANGLES;
    b.points.count = m.nv;
    b.points.position = gpu_copy(s, m.pos, (size_t)m.nv * 12);
    b.style.triangles.normal = gpu_copy(s, m.nrm, (size_t)m.nv * 12);
    b.color.mode = MD_RENDER_COLOR_VALUES;
    b.color.values.value = gpu_copy(s, m.val, (size_t)m.nv * 4);
    b.color.values.map = gpu_copy(s, map, sizeof(map));
    b.color.values.map_count = 5;
    const float ext = fmaxf(fabsf(m.lo), fabsf(m.hi));
    b.color.values.range[0] = -ext; b.color.values.range[1] = ext;
    b.color.values.isoline_count = 4;
    for (int k = 0; k < 4; ++k) b.color.values.isoline_values[k] = ext * (0.4f * (float)k - 0.6f);
    const md_gpu_addr_t idx = gpu_copy(s, m.idx, (size_t)m.ni * 4), oidx = gpu_copy(s, once_idx, (size_t)once_n * 4), lidx = gpu_copy(s, lod.index, (size_t)lod.triangle_count * 12);
    const md_gpu_addr_t off = gpu_copy(s, lod.cluster_offset, ((size_t)lod.cluster_count + 1) * 4), cut = gpu_copy(s, lod.cut, lod.cluster_count * sizeof(md_mesh_lod_cut_t));
    const md_gpu_addr_t mshd = gpu_copy(s, mb.data, mb.bytes), mshd32 = gpu_copy(s, mb32.data, mb32.bytes);
    /* the points on the meshlets' grids, as they decode them: the old path drawing what the meshlets draw (meshq, meshq32) */
    md_gpu_addr_t qposd[2];
    float* qpos = (float*)malloc((size_t)m.nv * 12);
    for (int g = 0; g < 2; ++g) {
        const md_render_meshlets_build_t* B = g ? &mb32 : &mb;
        for (uint32_t i = 0; i < 3 * m.nv; ++i) {
            const float lo = B->desc.origin[i % 3], st = B->desc.step;
            double q = floor(((double)m.pos[i] - lo) / (double)st + 0.5);     /* as md_render_meshlets_build */
            q = q < 0.0 ? 0.0 : q > 16777215.0 ? 16777215.0 : q;
            qpos[i] = fmaf(st, (float)q, lo);
        }
        qposd[g] = gpu_copy(s, qpos, (size_t)m.nv * 12);
    }
    free(qpos);
    /* the normals octahedral, 4 bytes a point (normal_oct) */
    uint32_t* onrm = (uint32_t*)malloc((size_t)m.nv * 4);
    for (uint32_t i = 0; i < m.nv; ++i) onrm[i] = md_render_pack_normal(m.nrm + 3 * i);
    const md_gpu_addr_t onrmd = gpu_copy(s, onrm, (size_t)m.nv * 4);
    free(onrm);
    if (!b.points.position || !b.style.triangles.normal || !b.color.values.value || !idx || !oidx || !lidx || !off || !cut || !mshd || !mshd32 ||
        !qposd[0] || !qposd[1] || !onrmd) { fprintf(stderr, "out of GPU memory\n"); return 1; }

    /* mesh: 0 as it is, 1 its levels, 2 their finest, 3 simplified once, 4 meshlets (msh_px: compute raster up to), 5 as it is on
       the meshlets' grid; pack: 1 32-bit positions (the meshlets', or their grid's), 2 octahedral normals */
    const struct { const char* name; const char* file; int mesh; uint32_t options; float msh_px; int pack; } ways[] = {
        { "as it is, 3 vertices each",    "mesh3",    0, MD_RENDER_DEBUG_TRIANGLES_UNSHARED, 0 },
        { "as it is, vertices shared",    "mesh",     0, 0, 0 },
        { "compact clusters, shared",     "clusters", 2, 0, 0 },
        { "simplified once, shared",      "once",     3, 0, 0 },
        { "levels, 3 vertices each",      "levels3",  1, MD_RENDER_DEBUG_TRIANGLES_UNSHARED, 0 },
        { "levels, vertices shared",      "levels",   1, 0, 0 },
        { "as it is, on meshlets' grid",  "meshq",    5, 0, 0 },
        { "meshlets, all hardware",       "msh_hw",   4, 0, 0 },
        { "meshlets, compute <= 16 px",   "msh16",    4, 0, 16 },
        { "meshlets, compute <= 32 px",   "msh32",    4, 0, 32 },
        { "meshlets, compute <= 64 px",   "msh64",    4, 0, 64 },
        { "as it is, octahedral normals", "mesh_oct", 0, 0, 0, 2 },
        { "as it is, on 32-bit grid",     "meshq32",  5, 0, 0, 1 },
        { "meshlets, hw, 32-bit pos.",    "msh_hw_p32", 4, 0, 0, 1 },
        { "meshlets, hw, oct normals",    "msh_hw_oct", 4, 0, 0, 2 },
        { "meshlets, hw, 32-bit + oct",   "msh_hw_pk", 4, 0, 0, 3 },
        { "meshlets, <= 32 px, 32 + oct", "msh32_pk", 4, 0, 32, 3 },
    };
    const struct { const char* name; const char* file; float transparency; } looks[] = { { "opaque", "opaque", 0.0f }, { "translucent", "translucent", 0.5f } };
    const struct { const char* name; const char* file; double px_per_a; } views[] = { { "whole", "whole", 0 }, { "50 px/A", "50", 50 }, { "150 px/A", "150", 150 } };
    md_gpu_texture_t out = dump ? tex_make(s, MD_GPU_TEX_2D, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_STORAGE, W, H, 1, NULL, 0, "compose") : NULL;

    md_gpu_stream_profile(s, true);
    for (size_t li = 0; li < 2; ++li) {
        if (only && !strstr(looks[li].name, only)) continue;
        for (size_t vi = 0; vi < 3; ++vi) {
            /* the mesh's front at the scale asked for, or all of it in view */
            const double tan_half = 0.4142, front = views[vi].px_per_a > 0 ? H / (2 * tan_half * views[vi].px_per_a) : m.radius * (sqrt(1 + 1 / (tan_half * tan_half)) - 1);
            const md_render_camera_t cam = camera_front(m.ctr, m.ctr[2] + m.radius, front, (float)W / (float)H);
            printf("\n%s, %s: %.0f px/A at its front, %.0f at its back\n", looks[li].name, views[vi].name, H / (2 * tan_half * front), H / (2 * tan_half * (front + 2 * m.radius)));
            printf("  %-28s %10s %10s %8s | %-35s | %-35s\n", "", "triangles", "vertices", "per tri", "still: GPU, host", "turning: GPU, host");
            for (size_t w = 0; w < sizeof(ways) / sizeof(ways[0]); ++w) {
                if (only_way && !way_listed(only_way, ways[w].file)) continue;
                md_render_batch_t x = b;
                x.key   = 1 + w;
                x.color.transparency = looks[li].transparency;
                const bool clustered = ways[w].mesh == 1 || ways[w].mesh == 2;
                x.index = clustered ? lidx : ways[w].mesh == 3 ? oidx : idx;
                x.count = ways[w].mesh == 1 ? lod.triangle_count : ways[w].mesh == 3 ? once_n / 3 : m.ni / 3;
                if (clustered) {
                    x.cluster_offset = off;
                    x.cluster_count  = ways[w].mesh == 1 ? lod.cluster_count : fine_c;
                }
                if (ways[w].mesh == 1) { x.style.triangles.lod = cut; x.style.triangles.lod_px = px; }
                if (ways[w].mesh == 5) x.points.position = qposd[ways[w].pack & 1];
                if (ways[w].mesh == 4) {
                    const bool p32 = (ways[w].pack & 1) != 0;
                    x.index = 0;
                    x.points.position = 0;
                    x.count = (p32 ? &mb32 : &mb)->element_count;
                    x.style.triangles.meshlets = (p32 ? &mb32 : &mb)->desc;
                    x.style.triangles.meshlets.data = p32 ? mshd32 : mshd;
                }
                if (ways[w].pack & 2) { x.style.triangles.normal = onrmd; x.style.triangles.normal_oct = true; }
                md_render_debug_meshlet_px(ways[w].msh_px);
                md_render_view_t view = md_render_view_create(r, "mesh");
                md_render_debug_view(view, ways[w].options, 0.0f);
                md_render_frame_t f;
                memset(&f, 0, sizeof(f));
                f.width = W; f.height = H; f.camera = cam; f.batches = &x; f.batch_count = 1;
                f.jitter = MD_RENDER_JITTER_NONE; f.samples = 1;
                warm_up_once(s, view, &f);
                gpu_ops_t ops = {0};
                take_gpu_ms(s, NULL);
                const raster_timing_t still = time_rasters(s, view, &f, m.ctr, 0.0, reps, &ops);
                md_render_stats_t st = {0};
                md_render_view_stats(view, &st);
                /* the transparent ones are in no count of their own: what is left of those submitted */
                const uint64_t tris = ways[w].mesh == 4 ? 64ull * (st.meshlets[0] + st.meshlets[1] + st.meshlets[2]) :
                                      looks[li].transparency > 0 ? st.elements - st.hidden - st.outside - st.faded - st.occluded : (uint64_t)st.hardware[0] + st.hardware[1];
                const raster_timing_t turn = time_rasters(s, view, &f, m.ctr, 0.5, reps, NULL);
                printf("  %-28s %10llu %10llu %8.2f | %8.3f (%7.3f ..%8.3f) %8.3f | %8.3f (%7.3f ..%8.3f) %8.3f%s\n", ways[w].name, (unsigned long long)tris,
                       (unsigned long long)(st.triangle_vertices ? st.triangle_vertices : 3 * tris), st.triangle_vertices ? (double)st.triangle_vertices / (double)(tris ? tris : 1) : 3.0,
                       still.gpu, still.gpu_lo, still.gpu_hi, still.wall, turn.gpu, turn.gpu_lo, turn.gpu_hi, turn.wall, st.dropped ? "  (lists short)" : "");
                if (ways[w].mesh == 4) printf("      meshlets drawn: %u compute, %u hardware, %u transparent (triangles: their slots, 64 each)\n", st.meshlets[0], st.meshlets[1], st.meshlets[2]);
                if (prof) {
                    printf("      still, GPU, mean:");
                    for (uint32_t k = 0; k < ops.n; ++k) if (ops.ms[k] / reps >= 0.0005) printf("  %s %.3f", ops.name[k], ops.ms[k] / reps);
                    printf("\n");
                }
                if (dump) {
                    f.redraw = true;
                    md_render_view_draw(s, view, &f, NULL);
                    md_compose_desc_t d;
                    memset(&d, 0, sizeof(d));
                    d.camera = cam; d.target = out; d.ao = 5.0f;
                    d.shading.mode = MD_COMPOSE_SHADING_PBR;
                    d.shading.light_dir[0] = 0.3f; d.shading.light_dir[1] = 0.6f; d.shading.light_dir[2] = 0.75f;
                    d.shading.light_strength = 1.0f;
                    for (int k = 0; k < 3; ++k) { d.shading.dir_radiance[k] = 2.0f; d.shading.sky_radiance[k] = 0.4f; d.shading.ground_radiance[k] = 0.2f; }
                    d.shading.roughness = 0.4f; d.shading.f0 = 0.04f;
                    char file[512];
                    snprintf(file, sizeof(file), "%s_%s_%s_%s.ppm", dump, looks[li].file, views[vi].file, ways[w].file);
                    if (md_compose(s, cx, view, &d)) dump_compose(s, out, W, H, file);
                }
                md_render_view_destroy(s, view);
                fflush(stdout);
            }
        }
    }

    md_gpu_stream_sync(s);
    if (out) md_gpu_texture_destroy(out);
    const md_gpu_addr_t mem[] = { b.points.position, b.style.triangles.normal, b.color.values.value, b.color.values.map, idx, oidx, lidx, off, cut, mshd, mshd32, qposd[0], qposd[1], onrmd };
    for (size_t i = 0; i < sizeof(mem) / sizeof(mem[0]); ++i) md_gpu_free(s, mem[i]);
    md_mesh_lod_free(&lod);
    md_render_meshlets_free(&mb, md_get_heap_allocator());
    md_render_meshlets_free(&mb32, md_get_heap_allocator());
    free(m.pos); free(m.nrm); free(m.val); free(m.idx); free(once_idx);
    if (cx) md_compose_destroy(cx);
    md_render_destroy(r);
    md_gpu_device_destroy(dev);
    return 0;
}
#endif

int main(int argc, char** argv) {
    if (argc >= 2 && !strcmp(argv[1], "clusters")) return run_clusters(argc - 2, argv + 2);
#if MD_ENABLE_GPU
    if (argc >= 2 && !strcmp(argv[1], "gpu")) return run_gpu(argc - 2, argv + 2);
    if (argc >= 2 && !strcmp(argv[1], "heavy")) return run_heavy(argc - 2, argv + 2);
    if (argc >= 2 && !strcmp(argv[1], "compose")) return run_compose(argc - 2, argv + 2);
    if (argc >= 2 && !strcmp(argv[1], "mesh")) return run_mesh(argc - 2, argv + 2);
#endif
    fprintf(stderr, "usage:\n  md_render_bench clusters <structure> [<trajectory>] [--frames N] [--size N]\n"
#if MD_ENABLE_GPU
                    "  md_render_bench gpu [--atoms N[,N...]] [--res WxH] [--reps N] [--small P[,P...]] [--host-grid | --implicit] [--look NAME] [--resident F | --resident-random F] [--mol-order cells [--jitter A]]\n"
                    "  md_render_bench heavy [--grid N[,N...]] [--res WxH] [--reps N] [--look NAME] [--data DIR] [--no-roots]   (N x N x N copies; default 1,4,8)\n"
                    "  md_render_bench compose [--res WxH] [--vol N[,N...]] [--reps N] [--dump PREFIX]   (volumes of N^3; default 48,96)\n"
                    "  md_render_bench mesh [<structure.pdb>] [--atoms N] [--h BOHR] [--px P] [--once PX_PER_A] [--res WxH] [--reps N] [--look NAME] [--way FILE] [--prof] [--dump PREFIX] [--cpu-mesh | --gpu-density]\n"
#endif
           );
    return 1;
}
