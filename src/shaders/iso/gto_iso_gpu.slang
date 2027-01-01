// gto_iso_gpu.slang - gridless isosurface meshes of GTO fields on md_gpu (see md_gto_iso.h, md_gto_iso_gpu.inl)
//
// A FIELD SET is one basis, a coefficient matrix C (AOs x functions) and up to 16 output fields, each
// a short list of terms over the functions:
//     f_k(r) = sum_t w_t a_t(r) b_t(r)    (b_t = 1 for a linear term: an orbital)
//     a(r)   = sum_i C[i][a] phi_i(r)
// One run extracts every field: the octree and the corner values are shared, so the AOs at a point
// are evaluated once however many fields there are (the 16 orbitals of a grid, or one density).
//
// The pipeline (md_gto_iso_gpu.inl issues it):
//   iso_octree      one group per node: AO ranges and centre values of every shell over the node,
//                   the functions as products with C (interval extension and centred form,
//                   intersected), the terms per field. Keeps the node when some field may cross its
//                   iso value; 2 bits per field (positive, negative sheet). Rigorous in float: every
//                   rounding step is bounded and added. iso_octree_small: up to 4 functions;
//                   iso_octree_dform: densities as phi^T D phi; one orbital: iso_octree_size, and
//                   iso_octree_model on the last levels
//   iso_octree_emit the kept nodes' children in Morton order; of the last level, the bricks, also their
//                   corner slots (one per field with a sheet bit)
//   iso_hash        brick coordinate -> brick index
//   iso_owners      the neighbours that share a brick's high faces
//   iso_points      the lattice points to evaluate, brick by brick (shared corners: a point on a brick's
//                   high face is evaluated by the neighbour that owns it, iso_corners_fill copies it)
//   corners         the field values at the listed points, consecutive points per group:
//                   iso_corners_list_f1v4 (one function), iso_gcorners_f* (a register-tiled GEMM, AO
//                   values x C, the terms in the epilogue), iso_gcorners_w*/y256 (canonical sets of more
//                   than 64 functions), iso_dcorners (densities as phi^T D phi)
//   iso_comp_model  LOL and ELF of tiles: the corners' sides of the iso value from a model of the AOs over the brick,
//                   the few it cannot decide left to the corners' kernel
//   iso_flood_*     APPROXIMATE (densities with maxima at the atoms): seed and flood, so only the bricks a
//                   surface reaches from a seed are evaluated in full
//   iso_cells       Surface Nets vertex per cell, field and sheet; a brick's vertices are contiguous
//   iso_quads       one quad per crossing lattice edge
//   iso_relax       tangential Laplacian toward the face-connected neighbours
//   vertices        value and gradient (iso_geval_*, iso_deval, iso_eval_orbital) and one Newton step
//                   (iso_newton) per iteration; converged vertices are flagged and skipped until they
//                   move again. One orbital: the whole projection in one launch (iso_project_list_f1)
//   iso_bucket_*    vertices and triangles regrouped per field and sheet
//   iso_grid        indirect grids from device-side counts
//   iso_scan        exclusive prefix sums (the ordered lists)
// A composite set (LOL, ELF; "Composite fields" below): field 0 a function of the others, bounded in octree_finish
// from their ranges, its corners (iso_comp_corners) and vertex values (iso_comp_vertices) from theirs.
// Outside the extraction, the vertex evaluators serve the caller's points (md_gto_iso_gpu_evaluate_launch):
//   iso_points_load the points as vertices of one field; iso_points_store their values from vval

#include "../md_gpu.slang"
#include "../gto/gto_dmat_common.slang"
#include "../gto/gto_shell_poly.slang"

struct IsoShell {
    float4 c;       // xyz centre, w: r^2 beyond which every AO of the shell is below the evaluation epsilon
    uint4  info;    // l, ncart, nprim, prim offset
    uint4  info2;   // first AO, crit offset, crit count, a set of one orbital: M with |P(d)| <= M |d|^l (iso_octree_model; a float)
};

// A shell of a set of one orbital, all that evaluating it takes in one load, but for its ball (IsoShell.c): what else there
// is of a shell with more than one primitive is in prims, of one with l > 1 in orb_c.
struct IsoOrbShell {
    float4 k;       // l < 2: P(d) = k.x + k.yzw . d; else the first four coefficients (normalizations in them)
    uint   info;    // l | nprim << 4 | prim offset << 12
    uint   rest;    // l > 1: the other coefficients, in fours, from orb_c[rest] on
    float2 pr;      // the first primitive
};

struct IsoField {
    float iso;      // > 0; the sheets are f = +iso and f = -iso
    float _pad;
    uint  term_off;
    uint  term_count;
};

struct IsoTerm {
    float w;
    uint  a;
    uint  b;        // INVALID: linear term (w a)
    uint  _pad;
};

struct IsoArgs {
    float4    origin_h;       // lattice origin xyz, cell edge h
    uint      num_shells;
    uint      num_ao;
    uint      num_fn;
    uint      fn_stride;      // row stride of C (a multiple of 64)
    uint      num_fields;
    uint      level;          // iso_octree: level of the input nodes (root = 0)
    uint      brick_level;    // the level whose nodes are bricks (edge 4h)
    uint      cap;            // capacity of the list being appended to
    uint      hash_mask;
    uint      mode;           // iso_cells: 0 count, 1 emit. iso_newton: 0 step, 1 normals only. iso_points,
                              // iso_corners_fill: flags (see there)
    uint      count;          // the items launched over (bricks, vertices, quads): how many there are, or room for
    uint      grid_mul;       // iso_grid: groups (or threads) per counted item
    uint      grid_div;       // iso_grid: items per group
    float     step_max;       // Newton step clamp
    float     lambda;         // relaxation step
    float     tol;            // Newton: converged below this distance
    uint      canon;          // every field's terms in the canonical form: wts (the register-form epilogues)
    uint      split_cap;      // the room for the vertices of split edges; 0: nothing is split
    uint      dform;          // the density fields as phi^T D phi: dmat, fdmat (corners from the list, vertices)
    uint      num_dmat;
    MdPtr<IsoShell>  shells;
    MdPtr<float2>    prims;       // alpha, contraction coefficient (normalized primitives)
    MdPtr<float4>    crit;        // per shell radial function: rho_lo, rho_hi, R_lo, R_hi
    MdPtr<float>     ao_nrm;      // per AO: Cartesian normalization
    MdPtr<uint>      ao_ijk;      // per AO: i | j << 4 | k << 8
    MdPtr<float>     C;           // [num_ao][fn_stride]
    MdPtr<IsoTerm>   terms;
    MdPtr<IsoField>  fields;
    MdPtr<uint4>     nodes_in;    // x, y, z, sheet mask (2 bits per field)
    MdPtr<uint4>     nodes_out;
    MdPtr<uint>      count_in;
    MdPtr<uint>      count_out;
    MdPtr<uint>      grid_out;
    MdPtr<uint4>     bricks;      // x, y, z, sheet mask
    MdPtr<uint>      brick_slot;  // per brick: its first field slot (one slot per field with a sheet bit)
    MdAtomicPtr      hash_keys;
    MdPtr<uint>      hash_vals;
    MdPtr<float>     corners;     // [slot][125]
    MdPtr<uint>      cell_vert;   // [slot][2][64]: vertex index or INVALID
    MdPtr<float4>    vpos;        // xyz, w: sheet sign
    MdPtr<float4>    vpos_out;
    MdPtr<float4>    vnrm;        // outward unit normal, w: |f| / |grad f|
    MdPtr<float4>    vval;        // the vertex evaluators: gradient xyz, value w
    MdPtr<uint4>     vinfo;       // brick, cell, field, sheet
    MdPtr<uint4>     quads;
    MdAtomicPtr      counters;    // 0 vertices, 1 quads, 2 open edges, 3 overflow, 4 corner slots, 5 corner points evaluated,
                                  // 6 flood: bricks of the next round, 7 dform list overflow, 8 bricks with a sheet bit,
                                  // 9, 10 the dform list's, 11 vertices of split edges
    MdAtomicPtr      bucket;      // [0, 32) vertex counts, [32, 64) triangle counts, [64, 96) vertex offsets,
                                  // [96, 128) triangle offsets, [128, 160) vertex cursors, [160, 192) triangle cursors
    MdPtr<uint>      remap;       // old vertex -> bucketed vertex
    MdPtr<uint>      vdone;       // per vertex: converged, no more evaluations until it moves
    MdPtr<float4>    out_pos;
    MdPtr<float4>    out_nrm;
    MdPtr<uint>      out_idx;
    MdPtr<float>     fn_tail;     // per function: bound of what the shells dropped from a box can add
    MdPtr<uint>      plist;       // corners: the lattice points to evaluate, brick << 7 | point
    MdPtr<float>     wts;         // canon: per field 3 x fn_stride weights: w a, w a^2, w a b (a even, b = a + 1)
    MdPtr<MD_ADDRESS> dmat_at;    // dform: per matrix the address of its tiles (256 floats per entry of dm_map): dmat_of
    MdPtr<uint>      fdmat;       // dform: per field, its matrix
    MdPtr<float>     drs;         // dform: per matrix and AO mu, sum over nu of |D_mu nu| / |nrm_nu| (the octree's tails)
    MdPtr<float4>    dprop;       // dform: per matrix: (2 eps)^2 sum |D raw|, 4 eps, positive semidefinite (1), -
    MdPtr<uint>      scan;        // ordered lists: per brick, its count (iso_points, iso_cells), then its offset (iso_scan)
    MdAtomicPtr      bstate;      // flood: per brick, the round it was evaluated in (1, 2, ...), FLOOD_NONE not (yet)
    uint      group_base;     // a launch in chunks: the first group of this one (node_index adds it)
    uint      grid_max;       // iso_grid: at most this many groups from group_base on (0: no chunks)
    // dform: the matrices in tiles (md_gto_gpu_dmat): matrix u's at dmat_at[u] (read with dmat_of), one pattern for all
    // (dm_tao, dm_map, tiles of 16 per edge, dm_nt per edge), without the AO normalizations (dform_at applies them)
    uint      dm_fmt;         // dform: the index's format (gto_dmat_common.slang)
    uint      dm_nt;
    MdPtr<uint>      count_at;    // how many of the count items there are, where the device counts them (item_count)
    MdPtr<uint>      dm_tao;      // per AO: its tiled index
    MdPtr<uint>      dm_map;      // the tile pairs' pool entries, I <= J (gto_dmat_entry, dm_fmt)
    MdPtr<float>     dm_rows;     // iso_dmat_rows: per matrix and AO, sum over nu of |D_mu nu|
    // iso_points_load, iso_points_store (md_gto_iso_gpu_evaluate_launch): the caller's points and values
    MdPtr<float>     pts;         // point i at pts[i * pts_stride], float xyz
    MdPtr<float>     pval;        // iso_points_store: the value at point i to pval[i]
    uint      pts_stride;     // floats from one point to the next
    uint      pts_field;      // iso_points_load: the field the points are evaluated for
    MdPtr<uint>      owner;       // 8 a brick: the neighbours that have its high faces' points (iso_owners)
    // A composite set (comp_kind != 0, see "Composite fields"): field 0 a function of fields 1 .. num_fields - 1
    MdPtr<float4>    vsub;        // the vertex values of field f >= 1 at vsub[(f - 1) * comp_stride + v] (gradient xyz, value w)
    uint      comp_kind;      // 0 none, 1 LOL, 2 ELF
    uint      comp_spins;     // 1: a closed shell's totals; 2: alpha and beta
    float     comp_rho_min;
    float     comp_d_min;
    uint      comp_stride;
    uint      vfield;         // the vertex evaluators: 0 each vertex's own field (vinfo.z), else field vfield - 1 for all
    float     split_tol;      // an edge is split where the surface lies further than this from its middle
    uint      split_nv;       // the room for the vertices before splitting, six edge slots each (quad_slots); those of split edges follow
    MdAtomicPtr      eslot;       // per vertex: which of its edge slots are split (6 bits), then (iso_scan) above them how many before its are
    MdPtr<uint2>     eends;       // per edge slot that is split: its vertices
    MdPtr<float4>    shell_box;   // per SHELL_BLOCK shells: a box which holds their balls (c), its least corner (w: what they add
                                  // at most where they are left out) and its greatest (w: how that falls off): block_left_out
    MdPtr<IsoOrbShell> orb;       // a set of one orbital: its shells, in the order of shells, for evaluating it
    MdPtr<float4>    orb_c;
    MdPtr<uint>      batom;       // flood: per brick, whether an atom is within BETWEEN_ATOM of it (iso_flood_atoms)
    float     pass_reach;     // the D form: how far from a pass's first row its others are, along an axis
    float     pad0;
};
MD_SHADER_ARGS(IsoArgs);

// How many of the items a launch is over there are: the host may only know room for them
uint item_count() { IsoArgs a = MD_ARGS; return min(a.count_at[0], a.count); }

// Matrix u's tiles (a table of addresses: the matrices are where their owners keep them, isog_dmat_tiles)
MdPtr<float> dmat_of(uint u) { return MD_PTR(float, MD_ARGS.dmat_at[u]); }

// Element (i, j) of a D-form matrix, with the AO normalizations: D the matrix's pool of tiles, as IsoArgs describes it
float dform_at(MdPtr<float> D, MdPtr<uint> tao, MdPtr<uint> map, uint nt, uint fmt, MdPtr<float> nrm, uint i, uint j) {
    uint ti = tao[i], tj = tao[j];
    uint lo = min(ti, tj), hi = max(ti, tj);
    uint e = gto_dmat_entry(map, nt, fmt, lo >> 4, hi >> 4);
    return e == GTO_DMAT_NONE ? 0.0 : D[e * 256u + (lo & 15u) * 16u + (hi & 15u)] * nrm[i] * nrm[j];
}

static const uint  INVALID = 0xFFFFFFFFu;
static const float U = 1.0 / 4194304.0;     // 2^-22: four float ulps, generous for fast-math backends
static const float EXP_REL = 4.0e-6;        // relative error allowed for exp() on any backend

uint  node_index(uint3 gid) { IsoArgs a = MD_ARGS; return gid.y * 65535u + gid.x + a.group_base; }
uint  field_bits(uint mask) { return (mask | (mask >> 1)) & 0x55555555u; }     // bit 2f: field f active
uint  field_slot(uint mask, uint f) { return countbits(field_bits(mask) & ((1u << (2u * f)) - 1u)); }
// The field the vertex evaluators evaluate at vertex v: its own, or every vertex's (vfield, a composite's parts)
uint  vertex_field(uint v) { IsoArgs a = MD_ARGS; return a.vfield != 0u ? a.vfield - 1u : min(a.vinfo[v].z, 15u); }

// ------------------------------------------------------------------------------------------
// Intervals
// ------------------------------------------------------------------------------------------

float2 iv_mul(float2 a, float2 b) {
    float p0 = a.x * b.x, p1 = a.x * b.y, p2 = a.y * b.x, p3 = a.y * b.y;
    return float2(min(min(p0, p1), min(p2, p3)), max(max(p0, p1), max(p2, p3)));
}

float iv_mag(float2 a) { return max(abs(a.x), abs(a.y)); }

float2 iv_sq(float2 a) {
    float l = a.x * a.x, h = a.y * a.y;
    if (a.x >= 0.0) return float2(l, h);
    if (a.y <= 0.0) return float2(h, l);
    return float2(0.0, max(l, h));
}

float2 iv_pow(float2 a, uint n) {
    if (n == 0u) return float2(1.0, 1.0);
    if (n == 1u) return a;
    float pl = a.x, ph = a.y;
    for (uint i = 1u; i < n; ++i) { pl *= a.x; ph *= a.y; }
    if ((n & 1u) != 0u || a.x >= 0.0) return float2(min(pl, ph), max(pl, ph));
    if (a.y <= 0.0) return float2(ph, pl);
    return float2(0.0, max(pl, ph));
}

float ipow(float x, uint n) {
    float r = 1.0;
    for (uint i = 0u; i < n; ++i) r *= x;
    return r;
}

float box_dist2(float3 c, float3 lo, float3 hi) {
    float3 d = max(max(lo - c, c - hi), float3(0.0));
    return dot(d, d);
}

// Whether any of the n shells from s0 on (a multiple of SHELL_BLOCK) may reach the box: false for none, by their
// blocks' boxes, so that a group passes over them without a test of each. The shells of a set of orbitals are in the
// order of a curve through space (isog_set_build), so in a large system most blocks are far from any one box.
#define SHELL_BLOCK 64      // ISOG_SHELL_BLOCK in md_gto_iso_gpu.inl
bool shells_reach(uint s0, uint n, float3 lo, float3 hi) {
    IsoArgs a = MD_ARGS;
    uint end = min(s0 + n, a.num_shells);
    for (uint b = s0 / SHELL_BLOCK; b * SHELL_BLOCK < end; ++b) {
        if (all(a.shell_box[2u * b].xyz <= hi) && all(a.shell_box[2u * b + 1u].xyz >= lo)) return true;
    }
    return false;
}

// Orbitals: at most what the shells of block b add to one anywhere in the box [lo, hi] where they are left out, for the box
// as a whole or for a corner in it: by how far their box is, so that it does not grow with the system (isog_set_boxes).
// reach: whether any of them may reach the box
float block_left_out(uint b, float3 lo, float3 hi, out bool reach) {
    IsoArgs a = MD_ARGS;
    float4 bl = a.shell_box[2u * b], bh = a.shell_box[2u * b + 1u];
    float3 gap = max(max(bl.xyz - hi, lo - bh.xyz), float3(0.0));
    float g2 = dot(gap, gap);
    reach = !(g2 > 0.0);
    return bl.w * exp(-bh.w * sqrt(g2));
}

// ------------------------------------------------------------------------------------------
// Group-wide compaction: the exclusive prefix count of a flag over the group (as gto_common's
// scan: SubgroupId, not tid / lanes, since a subgroup may be partly populated on Vulkan)
// ------------------------------------------------------------------------------------------

// The most subgroups that a group of up to 128 threads has: they are of 4 or more, or of one thread each in WGSL
#ifndef MD_GPU_WGSL
#define ISO_WAVES 32
#else
#define ISO_WAVES 128
#endif

groupshared uint g_scan_wave[4 * ISO_WAVES];        // the largest groups are of 512
groupshared uint g_scan_total;

uint iso_wave_index(uint tid, uint lanes) {
    __target_switch {
    case spirv: return spirv_asm { result:$$uint = OpLoad builtin(SubgroupId:uint); };
    default:    return tid / lanes;
    }
}

uint iso_num_waves(uint group_size, uint lanes) {
    __target_switch {
    case spirv: return spirv_asm { result:$$uint = OpLoad builtin(NumSubgroups:uint); };
    default:    return (group_size + lanes - 1u) / lanes;
    }
}

// The exclusive prefix sum of v over the group, and the total. Every thread of the group calls it
// (barriers inside, the first after every thread has passed its earlier groupshared reads).
uint iso_group_prefix_sum(uint v, uint tid, uint group_size, out uint total) {
    uint lanes = WaveGetLaneCount();
    uint w = iso_wave_index(tid, lanes);
    uint pre = WavePrefixSum(v);
    uint cnt = WaveActiveSum(v);
    if (WaveIsFirstLane()) g_scan_wave[w] = cnt;
    GroupMemoryBarrierWithGroupSync();
    if (tid == 0u) {
        uint nw = iso_num_waves(group_size, lanes);
        uint run = 0u;
        for (uint k = 0u; k < nw; ++k) { uint c = g_scan_wave[k]; g_scan_wave[k] = run; run += c; }
        g_scan_total = run;
    }
    GroupMemoryBarrierWithGroupSync();
    uint r = g_scan_wave[w] + pre;
    total = g_scan_total;
    GroupMemoryBarrierWithGroupSync();
    return r;
}

uint iso_group_prefix(bool flag, uint tid, uint group_size, out uint total) {
    return iso_group_prefix_sum(flag ? 1u : 0u, tid, group_size, total);
}

// ------------------------------------------------------------------------------------------
// Indirect grids: grid_mul groups per counted item, or one group per grid_div items, split over y
// beyond 65535 groups (node_index undoes it)
// ------------------------------------------------------------------------------------------

// The item of a thread of a 64-wide kernel launched over isog_items (md_gto_iso_gpu.inl): its groups in
// rows of 65535 (a grid's x is at most that), so that past 4194240 items (vertices, quads) it still runs
uint item_1d(uint3 tid) { return tid.x + tid.y * (65535u * 64u); }

void grid_store(uint groups) {
    IsoArgs a = MD_ARGS;
    a.grid_out[0] = min(groups, 65535u);
    a.grid_out[1] = (groups + 65534u) / 65535u;
    a.grid_out[2] = 1u;
}

[shader("compute")]
[numthreads(1, 1, 1)]
void iso_grid(uint3 tid : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint n = a.count_in[0];
    if (a.cap != 0u) n = min(n, a.cap);
    uint groups = a.grid_div > 1u ? (n + a.grid_div - 1u) / a.grid_div : n * a.grid_mul;
    if (a.grid_max != 0u) groups = groups > a.group_base ? min(groups - a.group_base, a.grid_max) : 0u;   // a chunk
    grid_store(groups);
}

// ------------------------------------------------------------------------------------------
// Octree: one group of 64 threads per node
// ------------------------------------------------------------------------------------------

#define O_BLOCK 64          // shells per pass (one per thread)
#define O_AO_CAP 960        // AOs of 64 shells (l <= 4: 15 components)
#define O_FN_CAP 1024       // functions
#define O_QMAX   4          // tiles of 64 functions per pass over the shells

groupshared float  o_mid[O_AO_CAP];
groupshared float  o_rad[O_AO_CAP];
groupshared float  o_pc[O_AO_CAP];
groupshared float  o_dev[O_AO_CAP];
groupshared uint   o_ao[O_AO_CAP];
groupshared float  o_acc[5 * 64];
groupshared float2 o_A[O_FN_CAP];
groupshared uint   o_mask;

// One shell over a box: its radial range R (rounding and the exponentials' error covered), its radial
// value at the box centre, and what its AOs' ranges are made of
struct OShell {
    float2 R;
    float  Rc;
    float3 dlo, dhi, dc;
    uint   ao0, ncart;
};

OShell octree_shell_setup(uint s, float3 lo, float3 hi, float3 cen) {
    IsoArgs a = MD_ARGS;
    IsoShell sh = a.shells[s];
    uint nprim = sh.info.z, poff = sh.info.w;
    OShell o;
    o.dlo = lo - sh.c.xyz;
    o.dhi = hi - sh.c.xyz;
    float3 nearest = max(max(o.dlo, -o.dhi), float3(0.0));
    float3 farthest = max(abs(o.dlo), abs(o.dhi));
    // rho range widened for the rounding of the distances (the exponentials are monotone in rho)
    float rlo = dot(nearest, nearest) * (1.0 - 8.0 * U);
    float rhi = dot(farthest, farthest) * (1.0 + 8.0 * U) + 1.0e-30;
    o.dc = cen - sh.c.xyz;
    float rc = dot(o.dc, o.dc);
    float gu = 0.0, gv = 0.0, au = 0.0, Rc = 0.0;
    for (uint q = 0u; q < nprim; ++q) {
        float2 pr = a.prims[poff + q];
        float eu = exp(-pr.x * rlo), ev = exp(-pr.x * rhi), ec = exp(-pr.x * rc);
        gu += pr.y * eu;
        gv += pr.y * ev;
        au += abs(pr.y) * eu;
        Rc += pr.y * ec;
    }
    float2 R = float2(min(gu, gv), max(gu, gv));
    for (uint k = 0u; k < sh.info2.z; ++k) {
        float4 c = a.crit[sh.info2.y + k];
        if (c.y >= rlo && c.x <= rhi) R = float2(min(R.x, c.z), max(R.y, c.w));
    }
    float eR = au * (EXP_REL + float(nprim + 4u) * U) + 1.0e-35;
    o.R = R + float2(-eR, eR);
    o.Rc = Rc;
    o.ao0 = sh.info2.x;
    o.ncart = sh.info.y;
    return o;
}

// AO n of the shell over the box: its range (mid, rad), its value at the centre and the largest
// deviation from it; the powers taken directly (an array of them indexed by the AO's exponents is
// spilled to local memory)
void octree_ao(OShell o, uint n, out float mid, out float rad, out float pc, out float dev, out uint ao, bool raw) {
    IsoArgs a = MD_ARGS;
    ao = o.ao0 + n;
    uint ijk = a.ao_ijk[ao];
    uint i = ijk & 0xFu, j = (ijk >> 4) & 0xFu, kk = (ijk >> 8) & 0xFu;
    float nrm = raw ? 1.0 : a.ao_nrm[ao];               // raw: without the normalization (dform's D carries it)
    float2 M = iv_mul(iv_mul(iv_pow(float2(o.dlo.x, o.dhi.x), i), iv_pow(float2(o.dlo.y, o.dhi.y), j)), iv_pow(float2(o.dlo.z, o.dhi.z), kk));
    float2 P = iv_mul(M, o.R) * nrm;
    if (nrm < 0.0) P = P.yx;
    float pm = iv_mag(P);
    P += float2(-8.0 * U * pm, 8.0 * U * pm);
    pc = nrm * ipow(o.dc.x, i) * ipow(o.dc.y, j) * ipow(o.dc.z, kk) * o.Rc;
    mid = 0.5 * (P.x + P.y);
    rad = 0.5 * (P.y - P.x) * (1.0 + 4.0 * U) + U * abs(P.x + P.y);
    dev = max(max(P.y - pc, pc - P.x), 0.0) * (1.0 + 4.0 * U);
}

// AO data of one shell over the box, written at slot 'off'
void octree_shell(uint s, float3 lo, float3 hi, float3 cen, uint off) {
    OShell o = octree_shell_setup(s, lo, hi, cen);
    for (uint n = 0u; n < o.ncart; ++n) {
        float mid, rad, pc, dev;
        uint ao;
        octree_ao(o, n, mid, rad, pc, dev, ao, false);
        uint slot = off + n;
        o_mid[slot] = mid;
        o_rad[slot] = rad;
        o_pc[slot]  = pc;
        o_dev[slot] = dev;
        o_ao[slot]  = ao;
    }
}

// The node's box (the rounding of its lattice points covered) and centre
void octree_box(uint4 node, out float3 lo, out float3 hi, out float3 cen) {
    IsoArgs a = MD_ARGS;
    float h = a.origin_h.w;
    float edge = 4.0 * h * float(1u << (a.brick_level - a.level));
    lo = a.origin_h.xyz + float3(node.xyz) * edge;
    hi = lo + edge;
    // the lattice points inside are computed as origin + index * h in float: cover their rounding
    float slop = 1.0e-5 * edge + 4.0 * U * (abs(a.origin_h.x) + abs(a.origin_h.y) + abs(a.origin_h.z) + 3.0 * edge * float(node.x + node.y + node.z + 1u));
    lo -= slop;
    hi += slop;
    cen = 0.5 * (lo + hi);
}

// A function's range over the node from its five sums (centered form and natural form, intersected) and what the
// blocks' shells left out add (block_left_out)
float2 octree_range(float sm[5], uint col, float left_out) {
    IsoArgs a = MD_ARGS;
    float e = float(a.num_ao + 8u) * 2.0 * U * sm[4] + a.fn_tail[col] + left_out * (1.0 + 1.0e-3) + 1.0e-35;
    float2 i1 = float2(sm[0] - sm[1] - e, sm[0] + sm[1] + e);
    float2 i2 = float2(sm[2] - sm[3] - e, sm[2] + sm[3] + e);
    float2 A = float2(max(i1.x, i2.x), min(i1.y, i2.y));
    if (A.x > A.y) A = float2(min(i1.x, i2.x), max(i1.y, i2.y));   // only by rounding; keep the hull
    return A;
}

// ------------------------------------------------------------------------------------------
// Composite fields (comp_kind != 0, md_gto_iso_field_create_lol, _elf): field 0 is a function of the others,
// which are density fields like any: per spin s (comp_spins; 1 a closed shell's totals, taken as two equal
// spins of half of them) fields 1 + s K: rho, tau (K = 2), and for ELF the components of grad rho (K = 5;
// products of the density's functions and tau's, the derivatives). The octree bounds field 0 from the others'
// ranges (octree_finish), its corners and vertex values come from theirs (iso_comp_corners, iso_comp_vertices).
//     LOL = t / (1 + t),  t = D0 / tau,   D0 = c_F sum_s rho_s^(5/3)
//     ELF = 1 / (1 + chi^2),  chi = (d_min + sum_s D_s) / D0,  D_s = max(0, tau_s - |grad rho_s|^2 / (8 rho_s))
// both 0 where the density is below rho_min (md_gto_iso.c's iso_lol, iso_elf_eval, in float).
// ------------------------------------------------------------------------------------------

#define COMP_MAX 10                                  // parts: two spins of ELF's five
static const float COMP_CF = 4.557799872345596;     // 3/10 (6 pi^2)^(2/3)
static const float COMP_MARGIN = 1.0e-5;            // the float evaluation's error in a bound of LOL or ELF (in [0, 1])

uint comp_parts(IsoArgs a) { return a.comp_kind == 2u ? 5u : 2u; }

groupshared float2 o_frng[16];                       // the octree: the parts' ranges over the node

// Field 0's range over the node from its parts' (o_frng): LOL non-decreasing in every rho_s and decreasing in
// every tau_s; ELF by intervals over its formula (rho counted independently where it appears twice)
float2 comp_range(IsoArgs a) {
    uint K = comp_parts(a);
    float rlo[2], rhi[2], tlo[2], thi[2], glo[2], ghi[2];
    [ForceUnroll] for (int s = 0; s < 2; ++s) { rlo[s] = 0.0; rhi[s] = 0.0; tlo[s] = 0.0; thi[s] = 0.0; glo[s] = 0.0; ghi[s] = 0.0; }
    uint ns = min(a.comp_spins, 2u);
    for (uint s = 0u; s < ns; ++s) {
        float2 r = o_frng[1u + s * K], t = o_frng[2u + s * K];
        rlo[s] = max(r.x, 0.0); rhi[s] = max(r.y, 0.0);
        tlo[s] = max(t.x, 0.0); thi[s] = max(t.y, 0.0);
        if (K == 5u) {
            float2 g = float2(0.0, 0.0);
            for (uint x = 0u; x < 3u; ++x) g += iv_sq(o_frng[3u + s * K + x]);
            glo[s] = g.x; ghi[s] = g.y;
        }
    }
    if (ns == 1u) {
        rlo[0] *= 0.5; rhi[0] *= 0.5; tlo[0] *= 0.5; thi[0] *= 0.5; glo[0] *= 0.25; ghi[0] *= 0.25;
        rlo[1] = rlo[0]; rhi[1] = rhi[0]; tlo[1] = tlo[0]; thi[1] = thi[0]; glo[1] = glo[0]; ghi[1] = ghi[0];
    }
    float rs_lo = rlo[0] + rlo[1], rs_hi = rhi[0] + rhi[1];
    float D0_lo = COMP_CF * (pow(rlo[0], 5.0 / 3.0) + pow(rlo[1], 5.0 / 3.0));
    float D0_hi = COMP_CF * (pow(rhi[0], 5.0 / 3.0) + pow(rhi[1], 5.0 / 3.0));
    if (!(rs_hi >= a.comp_rho_min) || !(D0_hi > 0.0)) return float2(0.0, COMP_MARGIN);
    float f_lo, f_hi;
    if (K == 5u) {
        float dmin = max(a.comp_d_min, 0.0);
        float D_lo = dmin, D_hi = dmin;
        [ForceUnroll] for (int s = 0; s < 2; ++s) {
            if (rlo[s] > 0.0) D_lo += max(0.0, tlo[s] - ghi[s] / (8.0 * rlo[s]));
            if (rhi[s] > 0.0) D_hi += max(0.0, thi[s] - glo[s] / (8.0 * rhi[s]));
        }
        float chi_lo = D_lo / D0_hi;
        f_hi = 1.0 / (1.0 + chi_lo * chi_lo);
        f_lo = 0.0;
        if (rs_lo >= a.comp_rho_min && D0_lo > 0.0) { float chi_hi = D_hi / D0_lo; f_lo = 1.0 / (1.0 + chi_hi * chi_hi); }
    } else {
        float ts_lo = tlo[0] + tlo[1], ts_hi = thi[0] + thi[1];
        f_hi = ts_lo > 0.0 ? D0_hi / (ts_lo + D0_hi) : 1.0;            // t / (1 + t) = D0 / (tau + D0)
        f_lo = 0.0;
        if (rs_lo >= a.comp_rho_min) f_lo = ts_hi > 0.0 ? D0_lo / (ts_hi + D0_lo) : 1.0;
    }
    return float2(f_lo - COMP_MARGIN, f_hi + COMP_MARGIN);
}

// Field 0's value and gradient (xyz, w the value) at a point from its parts' (p[i]: field 1 + i, gradient xyz
// and value w; the gradients of ELF's grad rho components are the rows of the density's Hessian)
float4 comp_eval(IsoArgs a, float4 p[COMP_MAX]) {
    uint K = comp_parts(a);
    uint ns = min(a.comp_spins, 2u);
    float rho[2], tau[2];
    float3 gr[2], gt[2], h0[2], h1[2], h2[2];       // ELF: grad rho, grad tau, the Hessian's rows
    [ForceUnroll] for (int s = 0; s < 2; ++s) {
        uint b = uint(s) * K;
        bool on = uint(s) < ns;
        rho[s] = on ? p[b].w : 0.0;      gr[s] = on ? p[b].xyz : float3(0.0);
        tau[s] = on ? p[b + 1u].w : 0.0; gt[s] = on ? p[b + 1u].xyz : float3(0.0);
        if (K == 5u) {
            gr[s] = on ? float3(p[b + 2u].w, p[b + 3u].w, p[b + 4u].w) : float3(0.0);
            h0[s] = on ? p[b + 2u].xyz : float3(0.0);
            h1[s] = on ? p[b + 3u].xyz : float3(0.0);
            h2[s] = on ? p[b + 4u].xyz : float3(0.0);
        } else {
            h0[s] = float3(0.0); h1[s] = float3(0.0); h2[s] = float3(0.0);
        }
    }
    if (ns == 1u) {
        rho[0] *= 0.5; tau[0] *= 0.5; gr[0] *= 0.5; gt[0] *= 0.5; h0[0] *= 0.5; h1[0] *= 0.5; h2[0] *= 0.5;
        rho[1] = rho[0]; tau[1] = tau[0]; gr[1] = gr[0]; gt[1] = gt[0]; h0[1] = h0[0]; h1[1] = h1[0]; h2[1] = h2[0];
    }
    float rho_sum = max(rho[0], 0.0) + max(rho[1], 0.0);
    float D0 = 0.0;
    float3 gD0 = float3(0.0);
    [ForceUnroll] for (int s = 0; s < 2; ++s) {
        if (!(rho[s] > 0.0)) continue;
        D0 += COMP_CF * pow(rho[s], 5.0 / 3.0);
        gD0 += 5.0 / 3.0 * COMP_CF * pow(rho[s], 2.0 / 3.0) * gr[s];
    }
    if (!(rho_sum >= a.comp_rho_min) || !(D0 > 0.0)) return float4(0.0);
    if (K == 5u) {
        float D = max(a.comp_d_min, 0.0);
        float3 gD = float3(0.0);
        [ForceUnroll] for (int s = 0; s < 2; ++s) {
            if (!(rho[s] > 0.0)) continue;
            float g2 = dot(gr[s], gr[s]);
            float Ds = tau[s] - g2 / (8.0 * rho[s]);
            if (Ds <= 0.0) continue;
            D += Ds;
            // d_x |grad rho|^2 = 2 sum_y grad_y rho H[y][x]
            float3 dg2 = 2.0 * (gr[s].x * h0[s] + gr[s].y * h1[s] + gr[s].z * h2[s]);
            gD += gt[s] - dg2 / (8.0 * rho[s]) + g2 * gr[s] / (8.0 * rho[s] * rho[s]);
        }
        float chi = D / D0;
        float q = 1.0 + chi * chi;
        return float4(-2.0 * chi / (q * q) * (gD - chi * gD0) / D0, 1.0 / q);
    }
    float tau_sum = max(tau[0], 0.0) + max(tau[1], 0.0);
    if (!(tau_sum > 0.0)) return float4(0.0, 0.0, 0.0, 1.0);
    // LOL = D0 / (tau + D0): d LOL = (tau dD0 - D0 dtau) / (tau + D0)^2
    float3 gtau = (tau[0] > 0.0 ? gt[0] : float3(0.0)) + (tau[1] > 0.0 ? gt[1] : float3(0.0));
    float den = tau_sum + D0;
    return float4((tau_sum * gD0 - D0 * gtau) / (den * den), D0 / den);
}

// With the functions' ranges in o_A: the fields' ranges, the node's sheet bits and its children (or
// itself as a brick). Every thread of the group calls it (barriers inside). A composite set: field 0's
// bits from its parts' ranges, and wherever it is kept every part's (positive) bit too, so that the bricks
// get their corners (iso_comp_corners clears them again).
void octree_finish(uint4 node, uint ni, uint tid) {
    IsoArgs a = MD_ARGS;
    GroupMemoryBarrierWithGroupSync();
    bool comp = a.comp_kind != 0u;
    if (tid < a.num_fields) {
        uint fbits = (node.w >> (2u * tid)) & 3u;
        if (fbits != 0u || (comp && tid > 0u)) {
            IsoField fd = a.fields[min(tid, 15u)];
            float2 rho = float2(0.0, 0.0);
            float rmag = 0.0;
            for (uint t = 0u; t < fd.term_count; ++t) {
                IsoTerm tm = a.terms[fd.term_off + t];
                float2 q;
                if (tm.b == INVALID)  q = o_A[tm.a];
                else if (tm.a == tm.b) q = iv_sq(o_A[tm.a]);
                else                  q = iv_mul(o_A[tm.a], o_A[tm.b]);
                float2 wq = q * tm.w;
                if (tm.w < 0.0) wq = wq.yx;
                rho += wq;
                rmag += abs(tm.w) * iv_mag(q);
            }
            float e = float(fd.term_count + 8u) * 2.0 * U * rmag + 1.0e-35;
            rho += float2(-e, e);
            if (comp) {
                o_frng[min(tid, 15u)] = rho;
            } else {
                uint bits = 0u;
                if (rho.x <= fd.iso && rho.y >= fd.iso)   bits |= 1u;
                if (rho.x <= -fd.iso && rho.y >= -fd.iso) bits |= 2u;
                bits &= fbits;
                if (bits != 0u) InterlockedOr(o_mask, bits << (2u * tid));
            }
        }
    }
    if (comp) {     // uniform
        GroupMemoryBarrierWithGroupSync();
        if (tid == 0u && (node.w & 1u) != 0u) {
            float2 r = comp_range(a);
            float iso = a.fields[0].iso;
            if (r.x <= iso && r.y >= iso) o_mask = 1u | (0x55555554u & ((1u << (2u * min(a.num_fields, 15u))) - 1u));
        }
    }
    octree_keep_mask(ni, tid);
}

// A node's sheet bits, in its place: 0, none, drops it (iso_octree_emit)
void octree_keep(uint ni, uint mask) { MD_ARGS.nodes_in[ni].w = mask; }

// The node's sheet bits from o_mask
void octree_keep_mask(uint ni, uint tid) {
    GroupMemoryBarrierWithGroupSync();
    if (tid == 0u) octree_keep(ni, o_mask);
}

[shader("compute")]
[numthreads(64, 1, 1)]
void iso_octree(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) {
    IsoArgs a = MD_ARGS;
    uint ni = node_index(gid);
    if (ni >= min(a.count_in[0], a.cap)) return;          // uniform per group
    uint4 node = a.nodes_in[ni];
    float3 lo, hi, cen;
    octree_box(node, lo, hi, cen);

    if (tid == 0u) o_mask = 0u;
    // Threads over the functions: below 64 functions, tn2 lanes per function share its AOs out in
    // slices; from 64 on, a lane per function of each tile of 64. Up to O_QMAX tiles are accumulated
    // in one pass over the shells, so the shells' ranges over the node are made once per pass.
    uint nf = a.num_fn;
    uint ntile = (nf + 63u) / 64u;
    uint tn2 = 1u;
    while (tn2 < min(64u, nf)) tn2 <<= 1u;
    uint fl = tid % tn2, slice = tid / tn2, nslice = 64u / tn2;
    for (uint q0 = 0u; q0 < ntile; q0 += O_QMAX) {
        float m1[O_QMAX], r1[O_QMAX], m2[O_QMAX], r2[O_QMAX], mg[O_QMAX];
        [ForceUnroll] for (int q = 0; q < O_QMAX; ++q) { m1[q] = 0.0; r1[q] = 0.0; m2[q] = 0.0; r2[q] = 0.0; mg[q] = 0.0; }
        float left_out = 0.0;
        for (uint s0 = 0u; s0 < a.num_shells; s0 += O_BLOCK) {
            bool reach;
            left_out += block_left_out(s0 / SHELL_BLOCK, lo, hi, reach);
            if (!reach) continue;                                 // uniform
            // the block's shells that reach the node; the others are below the evaluation epsilon
            // over all of it, which the bound covers with fn_tail or left_out
            uint s = min(s0 + tid, a.num_shells - 1u);       // clamped: llvmpipe loads for inactive lanes
            float4 sc = a.shells[s].c;
            uint snc = a.shells[s].info.y;
            bool keep = s0 + tid < a.num_shells && box_dist2(sc.xyz, lo, hi) <= sc.w * (1.0 + 16.0 * U);
            uint nao;
            uint off = iso_group_prefix_sum(keep ? snc : 0u, tid, 64u, nao);   // barriers inside: the previous block is consumed
            if (keep) octree_shell(s, lo, hi, cen, off);
            GroupMemoryBarrierWithGroupSync();
            for (uint k = slice; k < nao; k += nslice) {
                uint row = min(o_ao[k], a.num_ao - 1u) * a.fn_stride;
                float mid = o_mid[k], rad = o_rad[k], pc = o_pc[k], dev = o_dev[k];
                float gm = abs(mid) + rad + abs(pc) + dev;
                [ForceUnroll] for (int q = 0; q < O_QMAX; ++q) {
                    if (q0 + uint(q) < ntile) {                  // uniform
                        float c = a.C[row + (q0 + uint(q)) * 64u + fl];   // padded columns are zero
                        float ca = abs(c);
                        m1[q] += c * mid;
                        r1[q] += ca * rad;
                        m2[q] += c * pc;
                        r2[q] += ca * dev;
                        mg[q] += ca * gm;
                    }
                }
            }
        }
        [ForceUnroll] for (int q = 0; q < O_QMAX; ++q) {
            uint t0 = (q0 + uint(q)) * 64u;
            if (t0 < nf) {                                       // uniform
                float sm[5] = {m1[q], r1[q], m2[q], r2[q], mg[q]};
                if (nslice > 1u) {                               // one tile: sum the slices
                    GroupMemoryBarrierWithGroupSync();
                    [ForceUnroll] for (int c = 0; c < 5; ++c) o_acc[c * 64 + int(tid)] = sm[c];
                    GroupMemoryBarrierWithGroupSync();
                    if (slice == 0u) {
                        for (uint sl = 1u; sl < nslice; ++sl) {
                            [ForceUnroll] for (int c = 0; c < 5; ++c) sm[c] += o_acc[uint(c) * 64u + sl * tn2 + fl];
                        }
                    }
                }
                uint col = t0 + fl;
                if (slice == 0u && col < nf) o_A[col] = octree_range(sm, col, left_out);
            }
        }
    }
    octree_finish(node, ni, tid);
}

// The octree for sets of at most O_SMALL functions (orbitals): a thread per shell, its AOs' ranges
// accumulated straight into registers per function, the sums reduced over the group at the end. No
// per-AO arrays in groupshared memory and no barriers per block of shells, so many more groups fit.
#define O_SMALL 4

[shader("compute")]
[numthreads(64, 1, 1)]
void iso_octree_small(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) {
    IsoArgs a = MD_ARGS;
    uint ni = node_index(gid);
    if (ni >= MD_SAME(min(a.count_in[0], a.cap), tid)) return;          // uniform per group
    uint4 node = a.nodes_in[ni];
    float3 lo, hi, cen;
    octree_box(node, lo, hi, cen);
    if (tid == 0u) o_mask = 0u;
    uint nf = min(a.num_fn, uint(O_SMALL));
    float acc[5 * O_SMALL];
    [ForceUnroll] for (int k = 0; k < 5 * O_SMALL; ++k) acc[k] = 0.0;
    float left_out = 0.0;
    for (uint s0 = 0u; s0 < a.num_shells; s0 += 64u) {
        bool reach;
        left_out += block_left_out(s0 / SHELL_BLOCK, lo, hi, reach);
        if (!reach) continue;                                     // uniform
        uint s = min(s0 + tid, a.num_shells - 1u);
        float4 sc = a.shells[s].c;
        if (s0 + tid >= a.num_shells || box_dist2(sc.xyz, lo, hi) > sc.w * (1.0 + 16.0 * U)) continue;
        OShell o = octree_shell_setup(s, lo, hi, cen);
        for (uint n = 0u; n < o.ncart; ++n) {
            float mid, rad, pc, dev;
            uint ao;
            octree_ao(o, n, mid, rad, pc, dev, ao, false);
            float gm = abs(mid) + rad + abs(pc) + dev;
            uint row = min(ao, a.num_ao - 1u) * a.fn_stride;
            [ForceUnroll] for (int f = 0; f < O_SMALL; ++f) {
                if (uint(f) < nf) {
                    float c = a.C[row + uint(f)];
                    float ca = abs(c);
                    acc[5 * f + 0] += c * mid;
                    acc[5 * f + 1] += ca * rad;
                    acc[5 * f + 2] += c * pc;
                    acc[5 * f + 3] += ca * dev;
                    acc[5 * f + 4] += ca * gm;
                }
            }
        }
    }
    // the sums over the group: per wave, then over the waves (o_acc as a table of at most 16 waves of
    // at least 4 lanes; a sum in any order is within the bound's rounding allowance)
    uint lanes = WaveGetLaneCount();
    uint w = iso_wave_index(tid, lanes);
    uint nw = min(iso_num_waves(64u, lanes), 16u);
    [ForceUnroll] for (int k = 0; k < 5 * O_SMALL; ++k) {
        float t = WaveActiveSum(acc[k]);
        if (WaveIsFirstLane() && w < 16u) o_acc[w * uint(5 * O_SMALL) + uint(k)] = t;
    }
    GroupMemoryBarrierWithGroupSync();
    if (tid < nf) {
        float sm[5];
        [ForceUnroll] for (int c = 0; c < 5; ++c) {
            float t = 0.0;
            for (uint k = 0u; k < nw; ++k) t += o_acc[k * uint(5 * O_SMALL) + tid * 5u + uint(c)];
            sm[c] = t;
        }
        o_A[tid] = octree_range(sm, tid, left_out);
    }
    octree_finish(node, ni, tid);
}

// The octree for densities as phi^T D phi (dform): over the AOs the node's box reaches (the local
// list), with pc the AOs' values at the centre and dev bounds of their deviation from them over the
// box, rho = pc^T D pc + 2 g . delta + delta^T D delta (g = D pc, |delta| <= dev): its range
// rho_c +- (2 sum |g| dev + sum dev |D| dev), intersected with |rho| <= m^T |D| m (m: the AOs' bounds;
// rho >= 0 for a positive semidefinite D), plus what the dropped AOs (each below eps
// over the box) can add. No factors, so no limit on the rank. A list that overflows keeps the node.
// Defined after the dform section (it shares the local list): see iso_octree_dform below.

// ------------------------------------------------------------------------------------------
// Bricks: hash and lookups
// ------------------------------------------------------------------------------------------

uint brick_key(uint3 b) { return (b.x | (b.y << 10) | (b.z << 20)) + 1u; }

uint hash_u32(uint x) {
    x ^= x >> 16; x *= 0x7feb352du; x ^= x >> 15; x *= 0x846ca68bu; x ^= x >> 16;
    return x;
}

[shader("compute")]
[numthreads(64, 1, 1)]
void iso_hash(uint3 tid : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint b = item_1d(tid);
    if (b >= item_count() || a.bricks[b].w == 0u) return; // a rejected sibling
    uint key = brick_key(a.bricks[b].xyz);
    uint slot = hash_u32(key) & a.hash_mask;
    for (uint probe = 0u; probe <= a.hash_mask; ++probe) {
        uint prev;
        for (uint attempt = 0u; attempt < 64u; ++attempt) {
            MD_ATOMIC_CAS_WAS(MD_AT(a.hash_keys, slot), 0u, key, prev);
            if (prev != 0u) break;
            // Metal's compare-exchange is the weak form and may fail spuriously: the key is in only if
            // the slot holds it now
            uint now;
            MD_ATOMIC_OR_WAS(MD_AT(a.hash_keys, slot), 0u, now);
            if (now != 0u) { prev = now == key ? 0u : now; break; }
        }
        if (prev == 0u || prev == key) { a.hash_vals[slot] = b; return; }
        slot = (slot + 1u) & a.hash_mask;
    }
    MD_ATOMIC_ADD(MD_AT(a.counters, 3), 1u);
}

uint brick_lookup(int3 b) {
    IsoArgs a = MD_ARGS;
    if (any(b < int3(0)) || any(b >= int3(1024))) return INVALID;
    uint key = brick_key(uint3(b));
    uint slot = hash_u32(key) & a.hash_mask;
    for (uint probe = 0u; probe <= a.hash_mask; ++probe) {
        uint k = a.hash_keys[slot];
        if (k == key) return a.hash_vals[slot];
        if (k == 0u) return INVALID;
        slot = (slot + 1u) & a.hash_mask;
    }
    return INVALID;
}

// The vertex of global cell c for field f and sheet s, or INVALID.
uint cell_vertex(int3 c, uint f, uint s) {
    IsoArgs a = MD_ARGS;
    if (any(c < int3(0))) return INVALID;
    uint b = brick_lookup(c >> 2);
    // loads from brick 0 when there is none: llvmpipe also loads for inactive lanes
    uint bs = b == INVALID ? 0u : b;
    uint mask = a.bricks[bs].w;
    if (b == INVALID || ((mask >> (2u * f + s)) & 1u) == 0u) return INVALID;
    uint slot = a.brick_slot[bs] + field_slot(mask, f);
    int3 lc = c & 3;
    return a.cell_vert[slot * 128u + s * 64u + uint(lc.x + lc.y * 4 + lc.z * 16)];
}

float corner_value(uint slot, int3 lc) {   // lc in [0, 4]^3
    return MD_ARGS.corners[slot * 125u + uint(lc.x + lc.y * 5 + lc.z * 25)];
}

// Shared corners: a lattice point on a brick's high face (a local coordinate 4) is the low-face point
// of the neighbour across it. When that neighbour is present with every field of this brick, the value is
// taken from it (iso_corners_fill) instead of evaluated twice. Here these neighbours of every brick, by the
// axes across which they lie (1 x, 2 y, 4 z), and, mode 0, how many points are left to the brick: into scan,
// their sum to counters[5]. A thread per brick.
[shader("compute")]
[numthreads(64, 1, 1)]
void iso_owners(uint3 tid : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint b = item_1d(tid), own = 0u;
    if (b >= item_count()) return;
    uint4 brick = a.bricks[b];
    if (brick.w != 0u) {                                   // else a rejected sibling
        uint need = field_bits(brick.w);
        own = 125u;
        for (uint k = 1u; k < 8u; ++k) {
            uint nb = brick_lookup(int3(brick.xyz + uint3(k & 1u, (k >> 1u) & 1u, k >> 2u)));
            uint nmask = a.bricks[nb == INVALID ? 0u : nb].w;      // brick 0 when absent: llvmpipe loads anyway
            bool has = nb != INVALID && (field_bits(nmask) & need) == need;
            a.owner[8u * b + k] = has ? nb : INVALID;
            if (has) own -= 64u >> (2u * countbits(k));            // of the face, edge or corner between them
        }
    }
    if (a.mode != 0u) return;
    a.scan[b] = own;
    MD_ATOMIC_ADD(MD_AT(a.counters, 5), own);
}

// The neighbour that has point p of brick b (in a flood: and was evaluated by round upto; 0: any), or INVALID
// when it is the brick's own to evaluate; *owner_p: the point's index there.
uint corner_owner_upto(uint b, uint p, out uint owner_p, uint upto) {
    IsoArgs a = MD_ARGS;
    uint k = min(p, 124u);
    uint3 lc = uint3(k % 5u, (k / 5u) % 5u, k / 25u);
    uint3 dd = uint3(lc.x == 4u ? 1u : 0u, lc.y == 4u ? 1u : 0u, lc.z == 4u ? 1u : 0u);
    uint3 ol = lc - 4u * dd;
    owner_p = ol.x + ol.y * 5u + ol.z * 25u;
    if (all(dd == uint3(0u))) return INVALID;
    uint nb = a.owner[8u * b + (dd.x | (dd.y << 1u) | (dd.z << 2u))];
    if (upto != 0u && nb != INVALID && a.bstate[nb] > upto) return INVALID;       // FLOOD_NONE is above any round
    return nb;
}

// ------------------------------------------------------------------------------------------
// The lattice point p (0 .. 124) of a brick
float3 corner_point(uint4 brick, uint p) {
    IsoArgs a = MD_ARGS;
    uint k = min(p, 124u);
    uint3 lc = uint3(k % 5u, (k / 5u) % 5u, k / 25u);
    uint3 gc = brick.xyz * 4u + lc;     // integer first: shared corners agree bit for bit
    return a.origin_h.xyz + float3(gc) * a.origin_h.w;
}

// ------------------------------------------------------------------------------------------
// Values at a group of points (corners: consecutive points of the list; vertices: consecutive
// vertices): the shells that reach the group's box are listed (K_LIST at a time) and packed into
// chunks of whole shells, and each chunk's shells, primitives and rows of C (times the AO
// normalization) are staged in groupshared memory, read by every thread at once (broadcast).
// ------------------------------------------------------------------------------------------

#define K_LIST  128                      // shells listed at once (larger groups list K_LIST per pass)
#define K_CK    32                       // AOs per chunk (whole shells)
#define K_PR    256                      // primitives per chunk
groupshared uint  k_sh[K_LIST];          // listed shells
groupshared uint  k_nc[K_LIST];          // their AO counts
groupshared uint  k_np[K_LIST];          // their primitive counts
groupshared uint  k_row[K_LIST];         // their first row within their chunk
groupshared uint  k_poff[K_LIST];        // their first primitive within their chunk
groupshared uint  k_chunk[K_LIST + 1];   // chunk c: listed shells [k_chunk[c], k_chunk[c + 1])
groupshared uint  k_nchunk;
groupshared uint  k_nrows[K_LIST];       // rows per chunk
groupshared uint  k_row_ao[K_CK];        // the current chunk: global AO of each row
groupshared float4 k_cs[K_CK];           // the current chunk's shells: centre, cutoff r^2
groupshared uint  k_ci[K_CK];            // l | ncart << 4 | nprim << 8 | first primitive << 16
groupshared float2 k_pr[K_PR];           // the current chunk's primitives: alpha, coefficient

// A chunk's rows of C (times the AO normalization) [row][F], and the epilogues' staging: one buffer per
// kernel shape, sized for its F so that a narrow kernel keeps its occupancy (a type parameter, so a
// kernel names only its own: the driver allocates every groupshared array a kernel's code names).
// Read as float4 where F allows.
interface IKBuf {
    static float  ld(uint i);
    static float4 ld4(uint i4);
    static void   st(uint i, float v);
}
// Groupshared buffers that threads write a float at a time and read as float4. SPIR-V: float4
// elements (one 16-byte load per float4); Metal: plain floats, since Metal may write one component
// of a threadgroup vector as a read-modify-write of the whole vector, and two threads writing
// different components of the same float4 then lose one of the writes.
#define K_BUF(NAME, FLOATS)                                                         \
    groupshared float4 NAME##_d4[(FLOATS) / 4];                                     \
    groupshared float  NAME##_d1[(FLOATS)];                                         \
    struct NAME : IKBuf {                                                           \
        static float ld(uint i) {                                                   \
            __target_switch { case spirv: return NAME##_d4[i >> 2][i & 3u];         \
                              default:    return NAME##_d1[i]; }                    \
        }                                                                           \
        static float4 ld4(uint i4) {                                                \
            __target_switch { case spirv: return NAME##_d4[i4];                     \
                              default:    return float4(NAME##_d1[4u * i4], NAME##_d1[4u * i4 + 1u], \
                                                        NAME##_d1[4u * i4 + 2u], NAME##_d1[4u * i4 + 3u]); } \
        }                                                                           \
        static void st(uint i, float v) {                                           \
            __target_switch { case spirv: NAME##_d4[i >> 2][i & 3u] = v;            \
                              default:    NAME##_d1[i] = v; }                       \
        }                                                                           \
    };

// The Cartesian monomials of degree l at d, in md_gto's order (gto_*_lmn in md_gto.c)
void cart_monomials(uint l, float3 d, out float m[15]) {
    [ForceUnroll] for (int n = 0; n < 15; ++n) m[n] = 0.0;
    float x = d.x, y = d.y, z = d.z;
    if (l == 0u) {
        m[0] = 1.0;
    } else if (l == 1u) {
        m[0] = x; m[1] = y; m[2] = z;
    } else if (l == 2u) {
        m[0] = x * x; m[1] = x * y; m[2] = x * z; m[3] = y * y; m[4] = y * z; m[5] = z * z;
    } else if (l == 3u) {
        float xx = x * x, yy = y * y, zz = z * z;
        m[0] = xx * x; m[1] = xx * y; m[2] = xx * z; m[3] = x * yy; m[4] = x * y * z;
        m[5] = x * zz; m[6] = yy * y; m[7] = yy * z; m[8] = y * zz; m[9] = zz * z;
    } else {
        float xx = x * x, yy = y * y, zz = z * z;
        m[0] = xx * xx; m[1] = xx * x * y; m[2] = xx * x * z; m[3] = xx * yy; m[4] = xx * y * z;
        m[5] = xx * zz; m[6] = x * yy * y; m[7] = x * yy * z; m[8] = x * y * zz; m[9] = x * zz * z;
        m[10] = yy * yy; m[11] = yy * y * z; m[12] = yy * zz; m[13] = y * zz * z; m[14] = zz * zz;
    }
}

// Lists the shells of block [s0, s0 + gs) that reach [lo, hi] and packs them into chunks (all gs
// threads of the group).
void k_list(uint s0, float3 lo, float3 hi, uint tid, uint gs, uint ck) {
    IsoArgs a = MD_ARGS;
    // indices clamped into range: some implementations (llvmpipe) load for inactive lanes too
    uint s = min(s0 + tid, a.num_shells - 1u);
    IsoShell sh = a.shells[s];
    bool reach = tid < min(gs, uint(K_LIST)) && s0 + tid < a.num_shells && box_dist2(sh.c.xyz, lo, hi) <= sh.c.w;
    uint nc = sh.info.y;
    uint total;
    uint at = iso_group_prefix(reach, tid, gs, total);
    if (reach) { k_sh[at] = s; k_nc[at] = nc; k_np[at] = sh.info.z; }
    GroupMemoryBarrierWithGroupSync();
    if (tid == 0u) {        // greedy packing over groupshared memory: at most gs steps
        uint c = 0u, rows = 0u, prims = 0u;
        k_chunk[0] = 0u;
        for (uint i = 0u; i < total; ++i) {
            uint n = k_nc[i], np = k_np[i];
            if (rows > 0u && (rows + n > ck || prims + np > K_PR)) { k_nrows[c] = rows; c++; k_chunk[c] = i; rows = 0u; prims = 0u; }
            k_row[i] = rows;
            k_poff[i] = prims;
            rows += n;
            prims += np;
        }
        if (total > 0u) { k_nrows[c] = rows; c++; }
        k_chunk[c] = total;
        k_nchunk = c;
    }
    GroupMemoryBarrierWithGroupSync();
}

// Stages chunk c: its shells (k_cs, k_ci), their primitives (k_pr) and its rows of C times the AO
// normalization, columns [f0, f0 + F) (all threads; ends with a barrier). The evaluation then reads
// groupshared memory only.
void k_load_chunk<let F : int, B : IKBuf>(uint c, uint f0, uint tid, uint gs) {
    IsoArgs a = MD_ARGS;
    uint i0 = k_chunk[c], i1 = k_chunk[c + 1];
    uint i = min(i0 + tid, i1 - 1u);       // clamped: see k_list
    IsoShell sh = a.shells[min(k_sh[i], a.num_shells - 1u)];
    uint ao0 = sh.info2.x;
    if (tid < i1 - i0) {
        uint np = sh.info.z, po = k_poff[i];
        for (uint n = 0u; n < k_nc[i]; ++n) k_row_ao[k_row[i] + n] = ao0 + n;
        k_cs[tid] = sh.c;
        k_ci[tid] = sh.info.x | (sh.info.y << 4) | (np << 8) | (po << 16);
        for (uint q = 0u; q < np; ++q) k_pr[min(po + q, uint(K_PR) - 1u)] = a.prims[sh.info.w + q];
    }
    GroupMemoryBarrierWithGroupSync();
    uint nrows = k_nrows[c];
    for (uint e = tid; e < nrows * uint(F); e += gs) {
        uint row = e / uint(F), col = e % uint(F);
        uint ao = min(k_row_ao[min(row, uint(K_CK) - 1u)], a.num_ao - 1u);
        float v = a.C[ao * a.fn_stride + min(f0 + col, a.fn_stride - 1u)] * a.ao_nrm[ao];
        B::st(e, f0 + col < a.num_fn ? v : 0.0);
    }
    GroupMemoryBarrierWithGroupSync();
}

// Chunk shell li (k_load_chunk) at p: d = p - centre, the radial part R (and R1 = dR/d(r^2)), l and
// the AO count. False, with R = 0, beyond the shell's cutoff (every AO below the evaluation epsilon).
bool k_shell(uint li, float3 p, out float3 d, out float R, out uint l, out uint nc) {
    float4 cs = k_cs[li];
    uint ci = k_ci[li];
    d = p - cs.xyz;
    float r2 = dot(d, d);
    l = ci & 15u;
    nc = (ci >> 4) & 15u;
    R = 0.0;
    if (r2 > cs.w) return false;
    uint np = (ci >> 8) & 255u, po = ci >> 16;
    for (uint q = 0u; q < np; ++q) {
        float2 pr = k_pr[po + q];
        R += pr.y * exp(-pr.x * r2);
    }
    return true;
}

bool k_shell_d(uint li, float3 p, out float3 d, out float R, out float R1, out uint l, out uint nc) {
    float4 cs = k_cs[li];
    uint ci = k_ci[li];
    d = p - cs.xyz;
    float r2 = dot(d, d);
    l = ci & 15u;
    nc = (ci >> 4) & 15u;
    R = 0.0;
    R1 = 0.0;
    if (r2 > cs.w) return false;
    uint np = (ci >> 8) & 255u, po = ci >> 16;
    for (uint q = 0u; q < np; ++q) {
        float2 pr = k_pr[po + q];
        float t = pr.y * exp(-pr.x * r2);
        R += t;
        R1 -= pr.x * t;
    }
    return true;
}

// Shared corners: the points a brick took from its neighbours, copied from their slots
[shader("compute")]
[numthreads(128, 1, 1)]
void iso_corners_fill(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) {
    IsoArgs a = MD_ARGS;
    uint b = node_index(gid);
    if (b >= MD_SAME(item_count(), tid)) return;                         // uniform per group
    // flood (mode bit 8): only the round's bricks, from neighbours evaluated by then; coarse (bit 16): the
    // brick corners only
    uint upto = 0u;
    if ((a.mode & 8u) != 0u) { if (a.bstate[b] != a.level) return; upto = a.level; }
    uint4 brick = a.bricks[b];
    if (tid >= 125u) return;
    if ((a.mode & 256u) != 0u) { if (iso_even_point(tid) != ((a.mode & 16u) != 0u)) return; }      // as iso_points
    else if ((a.mode & 16u) != 0u && !iso_brick_corner(tid)) return;
    uint op;
    uint nb = corner_owner_upto(b, tid, op, upto);
    if (nb == INVALID) return;
    uint nmask = a.bricks[nb].w;
    uint slot = a.brick_slot[b], nslot0 = a.brick_slot[nb];
    for (uint f = 0u; f < a.num_fields; ++f) {
        if (((field_bits(brick.w) >> (2u * f)) & 1u) == 0u) continue;
        a.corners[slot * 125u + tid] = a.corners[(nslot0 + field_slot(nmask, f)) * 125u + op];
        slot++;
    }
}

// A composite set, after iso_corners_fill: field 0's corners from its parts', then the parts' bits cleared
// (their slots stay, unused), so that the cells, quads and vertices are field 0's only. A group per brick.
// mode bit 32 (before iso_corners_fill, which then copies field 0's): only those iso_comp_model left undecided.
[shader("compute")]
[numthreads(128, 1, 1)]
void iso_comp_corners(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) {
    IsoArgs a = MD_ARGS;
    uint b = node_index(gid);
    if (b >= a.count) return;                              // uniform per group
    // flood (mode bits 8, 16): the round's bricks; the parts' bits stay until its end (iso_flood_finish)
    if ((a.mode & 8u) != 0u && a.bstate[b] != a.level) return;     // uniform per group
    uint mask = a.bricks[b].w;
    bool want = (mask & 3u) != 0u && tid < 125u;
    if ((a.mode & 32u) != 0u && want) want = a.corners[a.brick_slot[b] * 125u + tid] > 1.0e30;
    if (want) {
        uint s0 = a.brick_slot[b];
        float4 p[COMP_MAX];
        [ForceUnroll] for (int i = 0; i < COMP_MAX; ++i) {
            uint f = uint(i) + 1u;
            bool on = f < a.num_fields && ((field_bits(mask) >> (2u * f)) & 1u) != 0u;
            float c = a.corners[(s0 + field_slot(mask, min(f, a.num_fields - 1u))) * 125u + tid];   // clamped: llvmpipe loads anyway
            p[i] = float4(0.0, 0.0, 0.0, on ? c : 0.0);
        }
        a.corners[(s0 + field_slot(mask, 0u)) * 125u + tid] = comp_eval(a, p).w;
    }
    GroupMemoryBarrierWithGroupSync();                     // every thread has its mask
    if (tid == 0u && (a.mode & 24u) == 0u) a.bricks[b].w = mask & 3u;
}

// A composite set's vertices: field 0's value and gradient (vval) from its parts' (vsub), where the vertex is
// still moving (as the evaluators: a converged one keeps its values)
[shader("compute")]
[numthreads(64, 1, 1)]
void iso_comp_vertices(uint3 tid : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint v = item_1d(tid);
    if (v >= a.count || a.vdone[v] != 0u) return;
    float4 p[COMP_MAX];
    [ForceUnroll] for (int i = 0; i < COMP_MAX; ++i) {
        bool on = uint(i) + 1u < a.num_fields;
        float4 q = a.vsub[min(uint(i), a.num_fields - 2u) * a.comp_stride + v];   // clamped: llvmpipe loads anyway
        p[i] = on ? q : float4(0.0);
    }
    a.vval[v] = comp_eval(a, p);
}

// ------------------------------------------------------------------------------------------
// Corners from a point list: the lattice points to evaluate, brick by brick (all 125 of a brick with
// sheets, or with shared corners those not taken from a neighbour), and groups of 256 consecutive
// points - 2 to 4 neighbouring bricks - evaluated together: every thread busy, and the setup of each
// shell shared by 256 points instead of one brick's
// ------------------------------------------------------------------------------------------

// Point p of a brick (0 .. 124) is one of its 8 corners
bool iso_brick_corner(uint p) {
    uint k = min(p, 124u);
    uint3 lc = uint3(k % 5u, (k / 5u) % 5u, k / 25u);
    return all(lc == uint3(0u) || lc == uint3(4u));
}

// Its coordinates are all even
bool iso_even_point(uint p) {
    uint k = min(p, 124u);
    return ((k % 5u) & 1u) == 0u && (((k / 5u) % 5u) & 1u) == 0u && ((k / 25u) & 1u) == 0u;
}

// ------------------------------------------------------------------------------------------
// The points between, for a density: every second point of a brick evaluated, its logarithm at the others by the
// quadratic through three points along each axis. A density falls off as an exponential from each atom, so its
// logarithm is near a line. A point further from every isovalue than the margin (what the quadratic adds to the line, and
// BETWEEN_LEAST, both of the logarithm) is given the interpolated value; the others are left undecided, for iso_points to
// list (mode bit 32). At a nucleus the density has a cusp which the evaluated points may lie about: in a brick near one
// (batom) a point is interpolated only where all of those are above the isovalue. A group per brick of the round, the
// points the brick owns. APPROXIMATE: the margin is no bound of the error (half of what the quadratic adds and 0.02 moved
// up to 1458 vertices of a mesh, this at most 118)
// ------------------------------------------------------------------------------------------

#define BETWEEN_LEAST 0.1
#define BETWEEN_ATOM  1.0       // bricks: four cells (two left 6 points of 27 surfaces on the wrong side, three none)

groupshared float in_l[27];

[shader("compute")]
[numthreads(128, 1, 1)]
void iso_corners_between(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) {
    IsoArgs a = MD_ARGS;
    uint b = node_index(gid);
    if (b >= item_count()) return;                         // uniform per group
    if (a.bstate[b] != a.level) return;                    // uniform per group
    uint4 brick = a.bricks[b];
    const uint slot = a.brick_slot[b], slots = countbits(field_bits(brick.w));
    uint op;
    const uint k = min(tid, 124u);
    bool mine = tid < 125u && !iso_even_point(k);
    if (mine) mine = corner_owner_upto(b, k, op, a.level) == INVALID;
    const uint3 lc = uint3(k % 5u, (k / 5u) % 5u, k / 25u);
    // per axis: the weights of the points 0, 2, 4 in the quadratic, and in the line between the two about it
    float3 wq[3], wl[3];
    [ForceUnroll] for (int x = 0; x < 3; ++x) {
        uint c = lc[x];
        wq[x] = c == 0u ? float3(1.0, 0.0, 0.0) : c == 1u ? float3(0.375, 0.75, -0.125) : c == 2u ? float3(0.0, 1.0, 0.0)
              : c == 3u ? float3(-0.125, 0.75, 0.375) : float3(0.0, 0.0, 1.0);
        wl[x] = c == 1u ? float3(0.5, 0.5, 0.0) : c == 3u ? float3(0.0, 0.5, 0.5) : wq[x];
    }
    float val[16];
    bool sure = true;
    uint f = 0u;
    for (uint s = 0u; s < slots; ++s) {
        for (; f < a.num_fields; ++f) if (((field_bits(brick.w) >> (2u * f)) & 1u) != 0u) break;      // the slot's field
        GroupMemoryBarrierWithGroupSync();
        if (tid < 27u) {
            uint3 e = 2u * uint3(tid % 3u, (tid / 3u) % 3u, tid / 9u);
            in_l[tid] = log(max(a.corners[(slot + s) * 125u + e.x + 5u * e.y + 25u * e.z], 1.0e-30));
        }
        GroupMemoryBarrierWithGroupSync();
        float q = 0.0, l = 0.0, least = in_l[0];
        [ForceUnroll] for (int i = 0; i < 27; ++i) {
            const uint3 e = uint3(uint(i) % 3u, (uint(i) / 3u) % 3u, uint(i) / 9u);
            const float v = in_l[i];
            least = min(least, v);
            q += wq[0][e.x] * wq[1][e.y] * wq[2][e.z] * v;
            l += wl[0][e.x] * wl[1][e.y] * wl[2][e.z] * v;
        }
        const float iso = a.fields[min(f, 15u)].iso, li = log(max(iso, 1.0e-30));
        if (!(iso > 0.0) || !(abs(q - li) > abs(q - l) + BETWEEN_LEAST)) sure = false;
        if (a.batom[b] != 0u && !(least > li + BETWEEN_LEAST)) sure = false;
        val[min(s, 15u)] = exp(q);
        ++f;
    }
    if (mine) for (uint s = 0u; s < slots; ++s) a.corners[(slot + s) * 125u + k] = sure ? val[min(s, 15u)] : 3.0e38;
}

// ------------------------------------------------------------------------------------------
// Seed and flood (approximate: a surface piece no seed reaches is missed). The candidate bricks'
// corners are evaluated first; a brick whose corners straddle an iso value is a seed (round 1). Each
// round's bricks are evaluated in full, and a candidate across a face of one whose 25 face points
// hold a sign change on a face edge joins the next round. A flooded brick has surface cells.
// ------------------------------------------------------------------------------------------

// A brick's state before a round reaches it. The rounds claim bricks with InterlockedMin (the state only
// falls), not a compare-exchange: Metal's is the weak form, which may fail spuriously.
#define FLOOD_NONE 0xFFFFFFFFu

// LOL's and ELF's seeds: the bricks whose every second point come within this share of their range of the isovalue, or lie
// on both sides of it. By 0 bricks with a surface were missed on amide, mol, tq and C60 (LOL's at the nuclei, which the
// atoms' bricks find; ELF's two to five cells from one, which nothing did); by 0.25 none, this is twice that. Their values
// are not interpolated, as a density's are: too sharp, bricks were missed by every margin tried.
static const float COMP_BEYOND = 0.5;

// Sign of the brick's point (x, y, z) for field f, sheet s against the iso value: above
bool flood_above(uint slot, uint x, uint y, uint z, float sg, float iso) {
    IsoArgs a = MD_ARGS;
    return sg * a.corners[slot * 125u + x + 5u * y + 25u * z] - iso > 0.0;
}

// Thread per brick: the seeds (counted in counters[6])
[shader("compute")]
[numthreads(64, 1, 1)]
void iso_flood_seed(uint3 tid3 : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint b = tid3.x;
    if (b >= a.count) return;
    uint4 brick = a.bricks[b];
    uint seed = 0u;
    uint slot = a.brick_slot[b];
    const bool comp = a.comp_kind != 0u;                   // field 0 alone, by the range of every second point
    for (uint f = 0u; f < (comp ? 1u : a.num_fields); ++f) {
        uint fb = (brick.w >> (2u * f)) & 3u;
        if (fb == 0u) continue;
        float iso = a.fields[f].iso;
        for (uint sh = 0u; sh < 2u; ++sh) {
            if ((fb & (1u << sh)) == 0u) continue;
            float sg = sh == 0u ? 1.0 : -1.0;
            uint pos = 0u;
            if (comp) {
                float lo = sg * a.corners[slot * 125u], hi = lo;
                for (uint k = 1u; k < 27u; ++k) {
                    float v = sg * a.corners[slot * 125u + (k % 3u) * 2u + 10u * ((k / 3u) % 3u) + 50u * (k / 9u)];
                    lo = min(lo, v); hi = max(hi, v);
                }
                const float beyond = COMP_BEYOND * (hi - lo);
                if (lo - beyond <= iso && hi + beyond >= iso) seed = 1u;
                continue;
            }
            for (uint k = 0u; k < 8u; ++k) pos += flood_above(slot, (k & 1u) * 4u, ((k >> 1) & 1u) * 4u, (k >> 2) * 4u, sg, iso) ? 1u : 0u;
            if (pos != 0u && pos != 8u) seed = 1u;
        }
        slot++;
    }
    a.bstate[b] = seed != 0u ? 1u : FLOOD_NONE;
    if (seed != 0u) MD_ATOMIC_ADD(MD_AT(a.counters, 6), 1u);
}

// Thread per shell: the candidate brick holding the shell's centre (an atom) is a seed too (after
// iso_flood_seed; counted in counters[6]). A total density's pieces hold an atom each (its maxima are
// at the nuclei), so a piece too small for the brick corners to straddle is still reached.
[shader("compute")]
[numthreads(64, 1, 1)]
void iso_flood_atoms(uint3 tid3 : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint s = tid3.x;
    if (s >= a.num_shells) return;
    s = min(s, a.num_shells - 1u);                         // llvmpipe loads for inactive lanes too
    float3 q = (a.shells[s].c.xyz - a.origin_h.xyz) / (4.0 * a.origin_h.w);
    for (uint k = 0u; k < 27u; ++k) {                      // the bricks within BETWEEN_ATOM of it
        uint near = brick_lookup(int3(floor(q + BETWEEN_ATOM * (float3(k % 3u, (k / 3u) % 3u, k / 9u) - 1.0))));
        if (near != INVALID) a.batom[near] = 1u;
    }
    if (any(q < float3(0.0)) || any(q >= float3(1024.0))) return;
    uint nb = brick_lookup(int3(floor(q)));
    if (nb == INVALID || a.bricks[nb].w == 0u) return;
    uint orig;
    MD_ATOMIC_MIN_WAS(MD_AT(a.bstate, nb), 1u, orig);
    if (orig == FLOOD_NONE) MD_ATOMIC_ADD(MD_AT(a.counters, 6), 1u);
}

groupshared uint fl_face;

// Group per brick of round a.level: its faces with a sign change on a face edge; the candidates across
// them not yet flooded join round a.level + 1 (counted in counters[6])
[shader("compute")]
[numthreads(64, 1, 1)]
void iso_flood_face(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) {
    IsoArgs a = MD_ARGS;
    uint b = node_index(gid);
    if (b >= a.count) return;                              // uniform per group
    if (a.bstate[b] != a.level) return;                    // uniform per group
    uint4 brick = a.bricks[b];
    if (tid == 0u) fl_face = 0u;
    GroupMemoryBarrierWithGroupSync();
    // thread: face tid / 10 (6 faces), its rows of 25 points
    uint face = tid / 10u, part = tid % 10u;
    if (face < 6u) {
        uint ax = face >> 1, side = face & 1u;
        uint u = (ax + 1u) % 3u, v = (ax + 2u) % 3u;
        bool change = false;
        uint slot = a.brick_slot[b];
        for (uint f = 0u; f < (a.comp_kind != 0u ? 1u : a.num_fields); ++f) {
            uint fb = (brick.w >> (2u * f)) & 3u;
            if (fb == 0u) continue;
            float iso = a.fields[f].iso;
            for (uint sh = 0u; sh < 2u; ++sh) {
                if ((fb & (1u << sh)) == 0u) continue;
                float sg = sh == 0u ? 1.0 : -1.0;
                for (uint e = part; e < 25u; e += 10u) {
                    uint i = e % 5u, j = e / 5u;
                    uint3 p = uint3(0u); p[ax] = side * 4u; p[u] = i; p[v] = j;
                    bool s0 = flood_above(slot, p.x, p.y, p.z, sg, iso);
                    if (i < 4u) { uint3 q = p; q[u] += 1u; change = change || flood_above(slot, q.x, q.y, q.z, sg, iso) != s0; }
                    if (j < 4u) { uint3 q = p; q[v] += 1u; change = change || flood_above(slot, q.x, q.y, q.z, sg, iso) != s0; }
                }
            }
            slot++;
        }
        if (change) InterlockedOr(fl_face, 1u << face);
    }
    GroupMemoryBarrierWithGroupSync();
    if (tid < 6u && ((fl_face >> tid) & 1u) != 0u) {
        uint ax = tid >> 1, side = tid & 1u;
        int3 nbc = int3(brick.xyz);
        nbc[ax] += side != 0u ? 1 : -1;
        uint nb = brick_lookup(nbc);
        if (nb != INVALID && a.bricks[nb].w != 0u) {
            uint orig;
            MD_ATOMIC_MIN_WAS(MD_AT(a.bstate, nb), a.level + 1u, orig);   // a brick already reached keeps its round
            if (orig == FLOOD_NONE) MD_ATOMIC_ADD(MD_AT(a.counters, 6), 1u);
        }
    }
}

// Thread per brick: the bricks the flood never reached lose their sheet bits (no cells)
[shader("compute")]
[numthreads(64, 1, 1)]
void iso_flood_finish(uint3 tid3 : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint b = tid3.x;
    if (b >= a.count) return;
    if (a.bstate[b] == FLOOD_NONE) a.bricks[b].w = 0u;
    else if (a.comp_kind != 0u) a.bricks[b].w &= 3u;       // field 0's (iso_comp_corners)
}


// One group per brick: its points into plist, in the order of the bricks. mode bit 2: the count, per
// brick into scan (and the total into counters[5]), where iso_owners could not tell (flood, model); else the points at the brick's offset in scan
// (iso_scan of the counts). mode bit 1: shared corners.
[shader("compute")]
[numthreads(128, 1, 1)]
void iso_points(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) {
    IsoArgs a = MD_ARGS;
    uint b = node_index(gid);
    if (b >= MD_SAME(item_count(), tid)) return;           // uniform per group
    uint4 brick = a.bricks[b];
    bool mine = tid < 125u && brick.w != 0u;
    // flood (mode bit 8): the round's bricks, sharing with neighbours evaluated by then; coarse (bit 16):
    // the brick corners of every brick
    uint upto = 0u;
    if ((a.mode & 8u) != 0u) { mine = mine && a.bstate[b] == a.level; upto = a.level; }
    if ((a.mode & 16u) != 0u) mine = mine && ((a.mode & 256u) != 0u ? iso_even_point(tid) : iso_brick_corner(tid));
    // mode bit 256, a composite's flood: every second point along each axis first, and the others in the rounds
    else if ((a.mode & 256u) != 0u) mine = mine && !iso_even_point(tid);
    // mode bit 128: every second point along each axis, but the brick corners, evaluated first
    if ((a.mode & 128u) != 0u) mine = mine && iso_even_point(tid) && !iso_brick_corner(tid);
    if ((a.mode & 1u) != 0u) {
        uint op;
        mine = mine && corner_owner_upto(b, tid, op, upto) == INVALID;
    }
    // mode bit 32: of a composite set, those iso_comp_model left undecided
    if ((a.mode & 32u) != 0u && mine) mine = a.corners[a.brick_slot[b] * 125u + tid] > 1.0e30;
    uint n;
    uint at = iso_group_prefix(mine, tid, 128u, n);
    if ((a.mode & 2u) != 0u) {
        if (tid == 0u) {
            a.scan[b] = n;
            if (n > 0u) MD_ATOMIC_ADD(MD_AT(a.counters, 5), n);
        }
        return;
    }
    if (mine) a.plist[a.scan[b] + at] = (b << 7) | tid;
}

// ------------------------------------------------------------------------------------------
// Exclusive prefix sum over scan[0, count) in place, the total in scan[count]: one group of
// SC_GROUP threads, SC_PER consecutive entries each per pass. mode bit 64: the entries are masks of 6
// bits, the sum that of their bits, and goes above them (eslot). The total also to count_out, if given,
// and with grid_div the grid of a launch over that many of it a group to grid_out
// ------------------------------------------------------------------------------------------

#ifndef MD_GPU_WGSL
#define SC_GROUP 512
#else
#define SC_GROUP 256        // as many as every browser has
#endif
#define SC_PER   4

[shader("compute")]
[numthreads(SC_GROUP, 1, 1)]
void iso_scan(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) {
    IsoArgs a = MD_ARGS;
    uint n = MD_SAME(item_count(), tid);
    bool masks = (a.mode & 64u) != 0u;
    uint run = 0u;
    for (uint base = 0u; base < n; base += uint(SC_GROUP * SC_PER)) {
        uint i0 = base + tid * uint(SC_PER);
        uint v[SC_PER];
        uint sum = 0u;
        [ForceUnroll] for (int k = 0; k < SC_PER; ++k) {
            v[k] = i0 + uint(k) < n ? a.scan[i0 + uint(k)] : 0u;
            sum += masks ? countbits(v[k]) : v[k];
        }
        uint tot;
        uint pre = iso_group_prefix_sum(sum, tid, uint(SC_GROUP), tot);   // barriers inside: earlier reads done
        uint at = run + pre;
        [ForceUnroll] for (int k = 0; k < SC_PER; ++k) {
            if (i0 + uint(k) < n) a.scan[i0 + uint(k)] = masks ? at << 6 | v[k] : at;
            at += masks ? countbits(v[k]) : v[k];
        }
        run += tot;
    }
    if (tid == 0u) {
        a.scan[n] = run;
        if (MD_IS_SET(a.count_out)) a.count_out[0] = run;
        if (a.grid_div != 0u) grid_store((run + a.grid_div - 1u) / a.grid_div);
    }
}

// The octree's next level: the children of the nodes that kept a sheet bit, or at the brick level these nodes themselves,
// in their order. The first level's nodes come in Morton order, and a node's children in Morton order, so every level, the
// bricks too, is in Morton order: bricks close in the list are close in space, which the point list of the corners relies
// on to keep its groups compact. mode 1: what they make are bricks, whose first corner slots go to brick_slot (a slot per
// field with a sheet bit), and how many slots and bricks to counters[4] and [8]. How many nodes to count_out, and the grid
// of the next launch over them. Past cap an overflow (counters[3]: the octree is made again with more room).
[shader("compute")]
[numthreads(SC_GROUP, 1, 1)]
void iso_octree_emit(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) {
    IsoArgs a = MD_ARGS;
    uint n = MD_SAME(min(a.count_in[0], a.cap), tid);
    bool inner = a.level < a.brick_level;
    uint each = inner ? 8u : 1u;
    uint kept = 0u, slots = 0u;
    for (uint base = 0u; base < n; base += uint(SC_GROUP * SC_PER)) {
        uint i0 = base + tid * uint(SC_PER);
        // per node 1 and, from bit 12 on, its slots: at most 2048 nodes, 16 slots each, a pass
        uint4 node[SC_PER];
        uint  v[SC_PER];
        uint  sum = 0u;
        [ForceUnroll] for (int k = 0; k < SC_PER; ++k) {
            node[k] = a.nodes_in[min(i0 + uint(k), n - 1u)];
            v[k] = i0 + uint(k) < n && node[k].w != 0u ? 1u | countbits(field_bits(node[k].w)) << 12 : 0u;
            sum += v[k];
        }
        uint tot;
        uint pre = iso_group_prefix_sum(sum, tid, uint(SC_GROUP), tot);
        [ForceUnroll] for (int k = 0; k < SC_PER; ++k) {
            if (v[k] == 0u) continue;
            uint idx = (kept + (pre & 0xFFFu)) * each, slot = (slots + (pre >> 12)) * each;
            pre += v[k];
            if (idx + each > a.cap) { MD_ATOMIC_ADD(MD_AT(a.counters, 3), 1u); continue; }
            for (uint c = 0u; c < each; ++c) {
                a.nodes_out[idx + c] = inner ? uint4(node[k].xyz * 2u + uint3(c & 1u, (c >> 1) & 1u, (c >> 2) & 1u), node[k].w) : node[k];
                if (a.mode == 1u) a.brick_slot[idx + c] = slot + c * (v[k] >> 12);
            }
        }
        kept  += tot & 0xFFFu;
        slots += tot >> 12;
    }
    if (tid == 0u) {
        a.count_out[0] = kept * each;
        if (a.mode == 1u) { a.counters[4] = slots * each; a.counters[8] = kept * each; }
        grid_store((min(kept * each, a.cap) + a.grid_div - 1u) / a.grid_div);
    }
}

// One function, four points per thread: 64 threads take 256 consecutive points of the list (four
// consecutive per thread), so a shell's data, primitives and coefficients are read once for four points,
// where they are and in turn by the whole group, as the volume path's kernel does (eval_gto_orbital).
// What a kernel of one orbital takes most of its time for is waiting for these loads, one after another:
// a shell is one record (IsoOrbShell), of which most, s and p of one primitive, need nothing more.
#define L4_GROUP 64
#define L4_VPT   4
groupshared float4 l_lohi[2 * ISO_WAVES];     // per wave: the points' box

// A shell's coefficients in the column of C of one orbital
struct IsoColumnCoeffs : IGtoShellCoeffs {
    MdPtr<float> C;           // of the shell's first AO
    MdPtr<float> nrm;
    uint   stride;
    __init(IsoArgs a, uint ao0, uint fn) { C = a.C + (ao0 * a.fn_stride + fn); nrm = a.ao_nrm + ao0; stride = a.fn_stride; }
    float at(uint c) { return C[c * stride] * nrm[c]; }
};

// Which of the WB_BLOCKS blocks of shells from shell w0 on reach [lo, hi], by their boxes, as bits, for the group (at least
// 32 threads): tested by its threads at once. In turn, each would wait for its box from memory: in a large system a third of
// the time of the kernels which go through them.
#define WB_BLOCKS 32
#define WB_SHELLS (WB_BLOCKS * SHELL_BLOCK)
// left_out gains what block_left_out says of those the thread tested.
groupshared MD_ATOMIC_UINT wb_bits;
uint block_mask(uint w0, float3 lo, float3 hi, uint tid, inout float left_out) {
    IsoArgs a = MD_ARGS;
    GroupMemoryBarrierWithGroupSync();                     // the previous ones' bits consumed
    if (tid == 0u) MD_STORE(wb_bits, 0u);
    GroupMemoryBarrierWithGroupSync();
    if (tid < uint(WB_BLOCKS) && w0 + tid * SHELL_BLOCK < a.num_shells) {
        bool reach;
        left_out += block_left_out(w0 / SHELL_BLOCK + tid, lo, hi, reach);
        if (reach) MD_ATOMIC_OR(wb_bits, 1u << tid);
    }
    GroupMemoryBarrierWithGroupSync();
    return MD_SAME(WaveReadLaneFirst(MD_LOAD(wb_bits)), tid);
}
uint block_mask(uint w0, float3 lo, float3 hi, uint tid) {
    float unused = 0.0;
    return block_mask(w0, lo, hi, tid, unused);
}

// The sum of x over the group's threads (gs of them), once in a kernel
groupshared float gsum_wave[ISO_WAVES];
float group_sum(float x, uint tid, uint gs) {
    uint lanes = WaveGetLaneCount(), w = min(iso_wave_index(tid, lanes), uint(ISO_WAVES - 1));
    float t = WaveActiveSum(x);
    if (WaveIsFirstLane()) gsum_wave[w] = t;
    GroupMemoryBarrierWithGroupSync();
    float sum = 0.0;
    for (uint k = 0u; k < min(iso_num_waves(gs, lanes), uint(ISO_WAVES)); ++k) sum += gsum_wave[k];
    return sum;
}

// The shells of block [s0, s0 + gs) that reach [lo, hi] as bits, for the group (gs threads, 32 bits a word).
#define K_WORDS 4
groupshared MD_ATOMIC_UINT k_bits[K_WORDS];
void k_mask(uint s0, float3 lo, float3 hi, uint tid, uint gs) {
    IsoArgs a = MD_ARGS;
    GroupMemoryBarrierWithGroupSync();                     // the previous block's bits consumed
    if (tid < uint(K_WORDS)) MD_STORE(k_bits[tid], 0u);
    GroupMemoryBarrierWithGroupSync();
    float4 c = a.shells[min(s0 + tid, a.num_shells - 1u)].c;
    if (s0 + tid < a.num_shells && box_dist2(c.xyz, lo, hi) <= c.w) MD_ATOMIC_OR(k_bits[tid >> 5u], 1u << (tid & 31u));
    GroupMemoryBarrierWithGroupSync();
}

struct IsoOrbCoeffs : IGtoShellCoeffs {
    float4  k;
    MdPtr<float4> rest;
    __init(IsoOrbShell sh) { k = sh.k; rest = MD_ARGS.orb_c + sh.rest; }
    float at(uint c) { return c < 4u ? k[c] : rest[(c >> 2u) - 1u][c & 3u]; }
};

[shader("compute")]
[numthreads(L4_GROUP, 1, 1)]
void iso_corners_list_f1v4(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) {
    IsoArgs a = MD_ARGS;
    uint total = MD_SAME(a.count_in[0], tid);
    uint e0 = node_index(gid) * uint(L4_GROUP * L4_VPT);
    if (e0 >= total) return;                               // uniform per group
    float3 p[L4_VPT];
    uint pt[L4_VPT], b[L4_VPT];
    bool act[L4_VPT];
    float3 lo = float3(3.0e38), hi = float3(-3.0e38);
    [ForceUnroll] for (int v = 0; v < L4_VPT; ++v) {
        uint e = e0 + tid * uint(L4_VPT) + uint(v);
        act[v] = e < total;
        uint ent = a.plist[min(e, total - 1u)];
        b[v] = ent >> 7;
        pt[v] = ent & 127u;
        p[v] = corner_point(a.bricks[b[v]], pt[v]);
        if (act[v]) { lo = min(lo, p[v]); hi = max(hi, p[v]); }
    }
    {
        uint lanes = WaveGetLaneCount();
        uint w = min(iso_wave_index(tid, lanes), uint(ISO_WAVES - 1));
        float3 wlo = WaveActiveMin(lo), whi = WaveActiveMax(hi);
        if (WaveIsFirstLane()) { l_lohi[2u * w] = float4(wlo, 0.0); l_lohi[2u * w + 1u] = float4(whi, 0.0); }
        GroupMemoryBarrierWithGroupSync();
        if (tid == 0u) {
            uint nw = min(iso_num_waves(L4_GROUP, lanes), uint(ISO_WAVES));
            float3 glo = l_lohi[0].xyz, ghi = l_lohi[1].xyz;
            for (uint k = 1u; k < nw; ++k) { glo = min(glo, l_lohi[2u * k].xyz); ghi = max(ghi, l_lohi[2u * k + 1u].xyz); }
            l_lohi[0] = float4(glo, 0.0); l_lohi[1] = float4(ghi, 0.0);
        }
        GroupMemoryBarrierWithGroupSync();
    }
    float3 glo = l_lohi[0].xyz, ghi = l_lohi[1].xyz;
    float acc[L4_VPT];
    [ForceUnroll] for (int v = 0; v < L4_VPT; ++v) acc[v] = 0.0;
    for (uint w0 = 0u; w0 < a.num_shells; w0 += WB_SHELLS) for (uint bl = block_mask(w0, glo, ghi, tid); bl != 0u; bl &= bl - 1u) {
        uint s0 = w0 + firstbitlow(bl) * SHELL_BLOCK;
        k_mask(s0, glo, ghi, tid, L4_GROUP);
        for (uint word = 0u; word < uint(L4_GROUP) / 32u; ++word) {
            for (uint left = WaveReadLaneFirst(MD_LOAD(k_bits[word])); left != 0u; left &= left - 1u) {
                uint si = min(s0 + 32u * word + firstbitlow(left), a.num_shells - 1u);
                float4 sc = a.shells[si].c;
                IsoOrbShell sh = a.orb[si];
                float3 d[L4_VPT];
                float r2[L4_VPT], R[L4_VPT];
                bool any = false;
                [ForceUnroll] for (int v = 0; v < L4_VPT; ++v) {
                    d[v] = p[v] - sc.xyz;
                    r2[v] = dot(d[v], d[v]);
                    any = any || r2[v] <= sc.w;
                }
                if (!any) continue;                         // none of the thread's points in reach
                [ForceUnroll] for (int v = 0; v < L4_VPT; ++v) R[v] = sh.pr.y * exp(-sh.pr.x * r2[v]);
                for (uint q = 1u; q < ((sh.info >> 4u) & 255u); ++q) {
                    float2 pr = a.prims[(sh.info >> 12u) + q];
                    [ForceUnroll] for (int v = 0; v < L4_VPT; ++v) R[v] += pr.y * exp(-pr.x * r2[v]);
                }
                float P[L4_VPT];
                if ((sh.info & 15u) < 2u) {
                    [ForceUnroll] for (int v = 0; v < L4_VPT; ++v) P[v] = sh.k.x + dot(sh.k.yzw, d[v]);
                } else {
                    gto_shell_poly_value<IsoOrbCoeffs, L4_VPT>(sh.info & 15u, IsoOrbCoeffs(sh), d, P);
                }
                [ForceUnroll] for (int v = 0; v < L4_VPT; ++v) {
                    if (r2[v] <= sc.w) acc[v] += P[v] * R[v];   // beyond the cutoff: dropped, as for one point a thread
                }
            }
        }
    }
    [ForceUnroll] for (int v = 0; v < L4_VPT; ++v) {
        if (!act[v]) continue;
        uint4 brick = a.bricks[b[v]];
        uint fbits = field_bits(brick.w);
        uint s = a.brick_slot[b[v]];
        for (uint f = 0u; f < a.num_fields; ++f) {
            if (((fbits >> (2u * f)) & 1u) == 0u) continue;
            IsoTerm tm = a.terms[a.fields[f].term_off];
            a.corners[s * 125u + pt[v]] = tm.w * acc[v];
            s++;
        }
    }
}

// The derivatives of the Cartesian monomials of degree l at d along axis ax (0 x, 1 y, 2 z), in
// md_gto's order: d/dx x^i y^j z^k = i x^(i-1) y^j z^k
void cart_monomials_d(uint l, float3 d, uint ax, out float g[15]) {
    [ForceUnroll] for (int n = 0; n < 15; ++n) g[n] = 0.0;
    float x = d.x, y = d.y, z = d.z;
    if (l == 1u) {
        g[ax] = 1.0;
    } else if (l == 2u) {
        if (ax == 0u)      { g[0] = 2.0 * x; g[1] = y; g[2] = z; }
        else if (ax == 1u) { g[1] = x; g[3] = 2.0 * y; g[4] = z; }
        else               { g[2] = x; g[4] = y; g[5] = 2.0 * z; }
    } else if (l == 3u) {
        if (ax == 0u)      { g[0] = 3.0 * x * x; g[1] = 2.0 * x * y; g[2] = 2.0 * x * z; g[3] = y * y; g[4] = y * z; g[5] = z * z; }
        else if (ax == 1u) { g[1] = x * x; g[3] = 2.0 * x * y; g[4] = x * z; g[6] = 3.0 * y * y; g[7] = 2.0 * y * z; g[8] = z * z; }
        else               { g[2] = x * x; g[4] = x * y; g[5] = 2.0 * x * z; g[7] = y * y; g[8] = 2.0 * y * z; g[9] = 3.0 * z * z; }
    } else if (l == 4u) {
        float xx = x * x, yy = y * y, zz = z * z;
        if (ax == 0u) {
            g[0] = 4.0 * xx * x; g[1] = 3.0 * xx * y; g[2] = 3.0 * xx * z; g[3] = 2.0 * x * yy; g[4] = 2.0 * x * y * z;
            g[5] = 2.0 * x * zz; g[6] = yy * y; g[7] = yy * z; g[8] = y * zz; g[9] = zz * z;
        } else if (ax == 1u) {
            g[1] = xx * x; g[3] = 2.0 * xx * y; g[4] = xx * z; g[6] = 3.0 * x * yy; g[7] = 2.0 * x * y * z;
            g[8] = x * zz; g[10] = 4.0 * yy * y; g[11] = 3.0 * yy * z; g[12] = 2.0 * y * zz; g[13] = zz * z;
        } else {
            g[2] = xx * x; g[4] = xx * y; g[5] = 2.0 * xx * z; g[7] = x * yy; g[8] = 2.0 * x * y * z;
            g[9] = 3.0 * x * zz; g[11] = yy * y; g[12] = 2.0 * yy * z; g[13] = 3.0 * y * zz; g[14] = 4.0 * zz * z;
        }
    }
}

// ------------------------------------------------------------------------------------------
// Corners and vertices as a tiled GEMM on the GEMM core (gto_gemm_core.slang, staged): 128 evaluation rows per group
// (corners: 128 consecutive points of the list; vertices: 32 vertices x 4 channels, value and gradient), F function
// columns per tile. Per chunk of at most G_CK AOs (whole shells) every thread puts its row's AO values in the core's
// A chunk ([kk][r], r = tid) and the chunk's rows of C times the AO normalization in its B chunk ([kk][F]); thread
// (pg, cg) = (tid >> 2, tid & 3), the core's (ty, tx), multiplies rows 4 pg .. 4 pg + 3 by the F / 4 columns cg F / 4
// .. (R = 4, M = F / 4). The epilogues reduce the four column groups' partial sums per row.
// ------------------------------------------------------------------------------------------

#define G_GROUP 128
#define G_CK    16
groupshared float  g_red[4 * G_GROUP];   // epilogues: per column group and row
groupshared float4 g_lohi[2 * 32];       // per wave: the rows' box
groupshared uint   g_done;

#include "../gto/gto_gemm_core.slang"
GC_MEM4(IsoGc16, 128, 16)
GC_MEM4(IsoGc32, 128, 32)
GC_MEM4(IsoGc64, 128, 64)

// k_load_chunk with the rows of C into the core's B chunk
void k_load_chunk_gc<let F : int, Mem : IGcMem>(uint c, uint f0, uint tid, uint gs) {
    IsoArgs a = MD_ARGS;
    uint i0 = k_chunk[c], i1 = k_chunk[c + 1];
    uint i = min(i0 + tid, i1 - 1u);       // clamped: see k_list
    IsoShell sh = a.shells[min(k_sh[i], a.num_shells - 1u)];
    uint ao0 = sh.info2.x;
    if (tid < i1 - i0) {
        uint np = sh.info.z, po = k_poff[i];
        for (uint n = 0u; n < k_nc[i]; ++n) k_row_ao[k_row[i] + n] = ao0 + n;
        k_cs[tid] = sh.c;
        k_ci[tid] = sh.info.x | (sh.info.y << 4) | (np << 8) | (po << 16);
        for (uint q = 0u; q < np; ++q) k_pr[min(po + q, uint(K_PR) - 1u)] = a.prims[sh.info.w + q];
    }
    GroupMemoryBarrierWithGroupSync();
    uint nrows = k_nrows[c];
    for (uint e = tid; e < nrows * uint(F); e += gs) {
        uint row = e / uint(F), col = e % uint(F);
        uint ao = min(k_row_ao[min(row, uint(K_CK) - 1u)], a.num_ao - 1u);
        float v = a.C[ao * a.fn_stride + min(f0 + col, a.fn_stride - 1u)] * a.ao_nrm[ao];
        Mem::st4c(uint(GK * G_GROUP / 4) + (e >> 2), e & 3u, f0 + col < a.num_fn ? v : 0.0);
    }
    GroupMemoryBarrierWithGroupSync();
}

// The chunks: the shells that reach the group's box, K_LIST listed at a time, packed into chunks of whole shells of at
// most G_CK rows; each staged and its AO values made at the thread's row
struct IsoGemmStager<let F : int, Mem : IGcMem, let VERT : int> : IGemmStager {
    static const int kFull = 0;
    IsoArgs a;                                             // the kernel's (not read from MD_ARGS again per chunk)
    float3 glo, ghi, p;
    uint   ch, ax;
    uint   s0, c, nchunk;
    bool   listed;
    [mutating] void begin(uint m0, uint tid) { s0 = 0u; c = 0u; nchunk = 0u; listed = false; }
    [mutating] uint stage(uint m0, uint tid) {
        while (c >= nchunk) {                              // uniform
            if (listed) s0 += uint(K_LIST);
            while (s0 < a.num_shells && !shells_reach(s0, uint(K_LIST), glo, ghi)) s0 += uint(K_LIST);
            if (s0 >= a.num_shells) return GC_END;
            k_list(s0, glo, ghi, tid, G_GROUP, G_CK);      // barriers inside
            listed = true;
            nchunk = k_nchunk;
            c = 0u;
        }
        k_load_chunk_gc<F, Mem>(c, m0, tid, G_GROUP);
        uint i0 = k_chunk[c], i1 = k_chunk[c + 1];
        // this row's AO values of the chunk's shells (zero beyond a shell's cutoff)
        for (uint i = i0; i < i1; ++i) {
            float3 d;
            float R, R1 = 0.0;
            uint l, nc;
            if (VERT == 0) k_shell(i - i0, p, d, R, l, nc);
            else           k_shell_d(i - i0, p, d, R, R1, l, nc);
            float m[15];
            cart_monomials(l, d, m);
            float A = R, Bg = 0.0;
            float g[15] = {};
            if (VERT != 0) {
                cart_monomials_d(l, d, ax, g);
                // channel 0: m R; channel 1 + ax: g R + m 2 d[ax] R1
                float da = ax == 0u ? d.x : (ax == 1u ? d.y : d.z);
                A = ch == 0u ? R : 2.0 * da * R1;
                Bg = ch == 0u ? 0.0 : R;
            }
            uint rb = k_row[i] * uint(G_GROUP / 4) + (tid >> 2);   // row k_row[i] at float4 rb, component tid & 3
            [ForceUnroll] for (int n = 0; n < 15; ++n) {
                if (uint(n) < nc) {                         // uniform
                    float phi = m[n] * A;
                    if (VERT != 0) phi += g[n] * Bg;
                    Mem::st4c(rb + uint(n) * uint(G_GROUP / 4), tid & 3u, phi);
                }
            }
        }
        const uint nrows = k_nrows[c];
        c += 1u;
        return nrows;
    }
};

// The tiled GEMM's epilogues: X[v][c] the rows 4 pg + v, columns m0 + cg FC + c
struct IsoGemmEpilogue<let F : int, Mem : IGcMem, let VERT : int> : IGemmEpilogue {
    uint   pg, cg, pt, slot0, mask, v0, vl, ch, stride;
    bool   active;
    float  res;
    float4 res4;
    [mutating] void take<let R : int, let M : int>(uint f0, uint ncols, uint tx, uint ty, float X[R][M]) {
        IsoArgs a = MD_ARGS;
        const int FC = M;
        const uint tid = pg * 4u + cg;
        uint col0 = f0 + cg * uint(FC);
        if (a.canon != 0u) {
            for (uint f = 0u; f < (VERT == 0 ? a.num_fields : 1u); ++f) {
                uint fw = f;
                if (VERT != 0) fw = vertex_field(min(v0 + pg, a.count - 1u));   // the vertex's field
                uint wb = fw * 3u * stride + col0;
                float part[4] = {0.0, 0.0, 0.0, 0.0};
                [ForceUnroll] for (int c = 0; c < FC; ++c) {
                    float wl = a.wts[wb + uint(c)], wd = a.wts[wb + stride + uint(c)];
                    float wp = (c & 1) == 0 ? a.wts[wb + 2u * stride + uint(c)] : 0.0;
                    if (VERT == 0) {
                        [ForceUnroll] for (int v = 0; v < 4; ++v) {
                            float x = X[v][c];
                            part[v] += x * (wl + wd * x);
                            if ((c & 1) == 0) part[v] += wp * x * X[v][c + 1];
                        }
                    } else {
                        float x = X[0][c];
                        part[0] += x * (wl + wd * x);
                        [ForceUnroll] for (int k = 1; k < 4; ++k) part[k] += X[k][c] * (wl + 2.0 * wd * x);
                        if ((c & 1) == 0) {
                            float x1 = X[0][c + 1];
                            part[0] += wp * x * x1;
                            [ForceUnroll] for (int k = 1; k < 4; ++k) part[k] += wp * (x * X[k][c + 1] + x1 * X[k][c]);
                        }
                    }
                }
                GroupMemoryBarrierWithGroupSync();         // g_red free
                [ForceUnroll] for (int v = 0; v < 4; ++v) g_red[cg * uint(G_GROUP) + pg * 4u + uint(v)] = part[v];
                GroupMemoryBarrierWithGroupSync();
                float sum = g_red[tid] + g_red[uint(G_GROUP) + tid] + g_red[2u * uint(G_GROUP) + tid] + g_red[3u * uint(G_GROUP) + tid];
                if (VERT == 0) {
                    if (active && ((field_bits(mask) >> (2u * f)) & 1u) != 0u) {
                        uint ci = (slot0 + field_slot(mask, f)) * 125u + pt;
                        a.corners[ci] = f0 == 0u ? sum : a.corners[ci] + sum;
                    }
                } else {
                    res += sum;
                }
            }
        } else {
            // other terms: the rows staged RR at a time (in the A chunk's memory), then the terms of each row's field(s)
            const uint RR = uint(4 * G_CK * 32) / uint(F);
            for (uint r0 = 0u; r0 < uint(G_GROUP); r0 += RR) {
                GroupMemoryBarrierWithGroupSync();
                [ForceUnroll] for (int v = 0; v < 4; ++v) {
                    uint rr = pg * 4u + uint(v) - r0;
                    if (rr < RR) {
                        [ForceUnroll] for (int c = 0; c < FC; ++c) Mem::st4c(rr * uint(F / 4) + cg * uint(FC / 4) + uint(c / 4), uint(c % 4), X[v][c]);
                    }
                }
                GroupMemoryBarrierWithGroupSync();
                uint rr = tid - r0;
                if (rr >= RR || !active) continue;
                if (VERT == 0) {
                    uint rb = rr * uint(F);
                    for (uint f = 0u; f < a.num_fields; ++f) {
                        if (((field_bits(mask) >> (2u * f)) & 1u) == 0u) continue;
                        IsoField fd = a.fields[f];
                        float v = 0.0;
                        for (uint t = 0u; t < fd.term_count; ++t) {
                            IsoTerm tm = a.terms[fd.term_off + t];
                            if (tm.a < f0 || tm.a >= f0 + uint(F)) continue;
                            float xa = Mem::ld(rb + tm.a - f0);
                            if (tm.b == INVALID) { v += tm.w * xa; continue; }
                            v += tm.w * xa * Mem::ld(rb + tm.b - f0);
                        }
                        uint ci = (slot0 + field_slot(mask, f)) * 125u + pt;
                        a.corners[ci] = f0 == 0u ? v : a.corners[ci] + v;
                    }
                } else if (ch == 0u) {
                    uint rb = rr * uint(F);                // rows rr .. rr + 3: value, d/dx, d/dy, d/dz
                    IsoField fd = a.fields[vertex_field(v0 + vl)];
                    float4 r = float4(0.0);
                    for (uint t = 0u; t < fd.term_count; ++t) {
                        IsoTerm tm = a.terms[fd.term_off + t];
                        if (tm.a < f0 || tm.a >= f0 + uint(F)) continue;
                        uint ia = tm.a - f0;
                        float xa = Mem::ld(rb + ia);
                        float3 ga = float3(Mem::ld(rb + uint(F) + ia), Mem::ld(rb + 2u * uint(F) + ia), Mem::ld(rb + 3u * uint(F) + ia));
                        if (tm.b == INVALID) { r += tm.w * float4(ga, xa); continue; }
                        uint ib = tm.b - f0;
                        float xb = Mem::ld(rb + ib);
                        float3 gb = float3(Mem::ld(rb + uint(F) + ib), Mem::ld(rb + 2u * uint(F) + ib), Mem::ld(rb + 3u * uint(F) + ib));
                        r += tm.w * float4(xa * gb + xb * ga, xa * xb);
                    }
                    res4 += r;
                }
            }
        }
    }
};

void gemm_eval<let F : int, Mem : IGcMem, let VERT : int>(uint3 gid, uint tid) {
    IsoArgs a = MD_ARGS;
    uint pg = tid >> 2, cg = tid & 3u;
    uint b = 0u, pt = 0u, slot0 = 0u, mask = 0u, v0 = 0u;
    uint vl = tid >> 2, ch = tid & 3u;
    bool active;
    float3 p;
    if (VERT == 0) {
        uint total = a.count_in[0];
        uint e0 = node_index(gid) * uint(G_GROUP);
        if (e0 >= total) return;                           // uniform per group
        uint e = e0 + tid;
        active = e < total;
        uint ent = a.plist[min(e, total - 1u)];
        b = ent >> 7;
        pt = ent & 127u;
        uint4 brick = a.bricks[b];
        mask = brick.w;
        slot0 = a.brick_slot[b];
        p = corner_point(brick, pt);
    } else {
        v0 = node_index(gid) * 32u;
        if (v0 >= a.count) return;                         // uniform per group
        active = v0 + vl < a.count;
        if (tid == 0u) {
            uint done = 1u;
            for (uint k = 0u; k < 32u && v0 + k < a.count; ++k) done &= a.vdone[v0 + k] != 0u ? 1u : 0u;   // 1 converged, 2 predicted
            g_done = done;
        }
        GroupMemoryBarrierWithGroupSync();
        if (g_done != 0u) return;                          // uniform: every vertex here has converged
        p = a.vpos[min(v0 + vl, a.count - 1u)].xyz;
    }
    // the group's box: its rows' points
    {
        uint lanes = WaveGetLaneCount();
        uint w = min(iso_wave_index(tid, lanes), 31u);
        float3 lo = WaveActiveMin(active ? p : float3(3.0e38));
        float3 hi = WaveActiveMax(active ? p : float3(-3.0e38));
        if (WaveIsFirstLane()) { g_lohi[2u * w] = float4(lo, 0.0); g_lohi[2u * w + 1u] = float4(hi, 0.0); }
        GroupMemoryBarrierWithGroupSync();
        if (tid == 0u) {
            uint nw = min(iso_num_waves(G_GROUP, lanes), 32u);
            float3 glo = g_lohi[0].xyz, ghi = g_lohi[1].xyz;
            for (uint k = 1u; k < nw; ++k) { glo = min(glo, g_lohi[2u * k].xyz); ghi = max(ghi, g_lohi[2u * k + 1u].xyz); }
            g_lohi[0] = float4(glo, 0.0);
            g_lohi[1] = float4(ghi, 0.0);
        }
        GroupMemoryBarrierWithGroupSync();
    }
    IsoGemmStager<F, Mem, VERT> st;
    st.a = a;
    st.glo = g_lohi[0].xyz;
    st.ghi = g_lohi[1].xyz;
    st.p   = p;
    st.ch  = ch;
    st.ax  = ch > 0u ? ch - 1u : 0u;
    st.s0 = 0u; st.c = 0u; st.nchunk = 0u; st.listed = false;
    IsoGemmEpilogue<F, Mem, VERT> epi;
    epi.pg = pg; epi.cg = cg; epi.pt = pt; epi.slot0 = slot0; epi.mask = mask; epi.v0 = v0; epi.vl = vl; epi.ch = ch;
    epi.stride = a.fn_stride;
    epi.active = active;
    epi.res = 0.0;
    epi.res4 = float4(0.0);

    gemm_core_staged<G_GROUP, F, 4, 32, Mem, IsoGemmStager<F, Mem, VERT>, IsoGemmEpilogue<F, Mem, VERT> >(st, epi, a.num_fn, tid, cg, pg);

    if (VERT != 0) {
        if (a.canon != 0u) {
            GroupMemoryBarrierWithGroupSync();
            g_red[tid] = epi.res;
            GroupMemoryBarrierWithGroupSync();
            if (tid < 32u && v0 + tid < a.count) a.vval[v0 + tid] = float4(g_red[4u * tid + 1u], g_red[4u * tid + 2u], g_red[4u * tid + 3u], g_red[4u * tid]);
        } else if (ch == 0u && active) {
            a.vval[v0 + vl] = epi.res4;
        }
    }
}

[shader("compute")] [numthreads(G_GROUP, 1, 1)] void iso_gcorners_f16(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) { gemm_eval<16, IsoGc16, 0>(gid, tid); }
[shader("compute")] [numthreads(G_GROUP, 1, 1)] void iso_gcorners_f32(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) { gemm_eval<32, IsoGc32, 0>(gid, tid); }
[shader("compute")] [numthreads(G_GROUP, 1, 1)] void iso_gcorners_f64(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) { gemm_eval<64, IsoGc64, 0>(gid, tid); }
[shader("compute")] [numthreads(G_GROUP, 1, 1)] void iso_geval_f16(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) { gemm_eval<16, IsoGc16, 1>(gid, tid); }
[shader("compute")] [numthreads(G_GROUP, 1, 1)] void iso_geval_f32(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) { gemm_eval<32, IsoGc32, 1>(gid, tid); }
[shader("compute")] [numthreads(G_GROUP, 1, 1)] void iso_geval_f64(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) { gemm_eval<64, IsoGc64, 1>(gid, tid); }

// ------------------------------------------------------------------------------------------
// The wide GEMM (canonical terms only), on the GEMM core: 64 rows per group of 256 threads and F = 128, 192 or 256
// function columns per pass, so a set of up to 256 functions lists its shells, stages its chunks and makes its AO
// values once (the tiled GEMM: once per tile of 64). Thread (pg, cg), pg = tid % 16, cg = tid / 16, the core's
// (ty, tx), multiplies rows 4 pg .. 4 pg + 3 by the F / 16 columns cg F / 16 .. (R = 4, M = F / 16); the AO values of
// row 4 pg + cg % 4 are made by the four threads cg / 4 = 0 .. 3, each for every fourth shell of the chunk (the
// shells cover the chunk's rows once each). Rows: corners, 64 consecutive points of the list; vertices, 16 vertices
// x 4 channels. Results: rows 0 .. 63 by threads 0 .. 63.
// ------------------------------------------------------------------------------------------

#define W_GROUP 256
#define W_ROWS  64

// ------------------------------------------------------------------------------------------
// The wide GEMM's second staging (IsoWide2Stager): the group's shells listed once, all of them in rounds of the
// group's threads (up to KW_LIST shells and KW_ROWS AOs a pass), and staged as they are listed: centres, primitives
// (up to KW_PR in groupshared memory, the rest read globally) and each AO's global index. The first (IsoWideStager)
// lists 128 shells of the set a pass and stages each chunk's shells after a barrier, the loads' latency exposed per
// chunk. Chunks are 16 consecutive AOs of the list, a shell across a chunk's edge made in both (each its own rows),
// so every chunk is full but the last; a chunk stages only its rows of C, loaded into registers during the previous
// chunk's AO values and products and stored after them. The products and the epilogue are the first's, the sums in
// the same order. Used for sets of more than 192 functions (iso_gcorners_y256, iso_geval_y256); below, the first
// measured as fast.
// ------------------------------------------------------------------------------------------

#define KW_LIST 128
#define KW_ROWS 512
#define KW_PR   512
#define KW_PMAX 7                           // primitives of a shell kept in groupshared memory (more: read globally)
groupshared float4 kw_cs[KW_LIST];          // listed shell: centre, cutoff r^2
groupshared uint   kw_ci[KW_LIST];          // l | ncart << 4 | nprim << 8
groupshared uint   kw_po[KW_LIST];          // its first primitive in kw_pr, or 1 << 31 | its first in a.prims
groupshared uint   kw_la[KW_LIST + 1];      // its first AO in the list (kw_la[kw_n] = kw_a)
groupshared uint   kw_cf[KW_ROWS / 16 + 1]; // chunk c: the shell holding the list's AO 16 c (then kw_n)
groupshared uint   kw_rowao[KW_ROWS];       // the list's AOs: global index
groupshared float2 kw_pr[KW_PR];
groupshared uint   kw_n, kw_a, kw_p, kw_next;  // shells, AOs and primitives listed; where the next pass starts

// Lists the shells from s_begin on that reach the box, until KW_LIST shells or KW_ROWS AOs (all
// threads; barriers inside). kw_next: the first shell not taken (num_shells: all taken).
void kw_list(uint s_begin, float3 lo, float3 hi, uint tid, uint gs) {
    IsoArgs a = MD_ARGS;
    if (tid == 0u) { kw_n = 0u; kw_a = 0u; kw_p = 0u; kw_next = a.num_shells; }
    GroupMemoryBarrierWithGroupSync();
    for (uint s0 = s_begin; s0 < a.num_shells; s0 += gs) {
        uint n0 = kw_n, a0 = kw_a, p0 = kw_p;
        uint s = min(s0 + tid, a.num_shells - 1u);        // clamped: see k_list
        IsoShell sh = a.shells[s];
        bool in = s0 + tid < a.num_shells && box_dist2(sh.c.xyz, lo, hi) <= sh.c.w;
        uint nc = sh.info.y, np = sh.info.z;
        uint npl = np <= uint(KW_PMAX) ? np : 0u;
        uint tot;
        // count < 512, AOs < 4096, primitives < 2048 per round of up to 256 shells
        uint pre = iso_group_prefix_sum(in ? (1u | (nc << 9) | (npl << 21)) : 0u, tid, gs, tot);
        uint at = n0 + (pre & 511u), la = a0 + ((pre >> 9) & 4095u), po = p0 + (pre >> 21);
        // taken: a prefix of the round's shells (at and la + nc grow with the shell)
        bool take = in && at < uint(KW_LIST) && la + nc <= uint(KW_ROWS);
        if (in && !take) InterlockedMin(kw_next, s0 + tid);
        if (take) {
            bool loc = npl != 0u && po + np <= uint(KW_PR);
            kw_cs[at] = sh.c;
            kw_ci[at] = sh.info.x | (nc << 4) | (np << 8);
            kw_po[at] = loc ? po : (0x80000000u | sh.info.w);
            kw_la[at] = la;
            for (uint k = 0u; k < nc; ++k) kw_rowao[la + k] = sh.info2.x + k;
            if (loc) for (uint q = 0u; q < np; ++q) kw_pr[po + q] = a.prims[sh.info.w + q];
            for (uint c = (la + 15u) >> 4; 16u * c < la + nc; ++c) kw_cf[c] = at;
            InterlockedMax(kw_n, at + 1u);
            InterlockedMax(kw_a, la + nc);
            if (loc) InterlockedMax(kw_p, po + np);
        }
        GroupMemoryBarrierWithGroupSync();
        if (kw_next < a.num_shells) break;                 // uniform: the list is full
    }
    if (tid == 0u) { kw_la[kw_n] = kw_a; kw_cf[(kw_a + 15u) >> 4] = kw_n; }
    GroupMemoryBarrierWithGroupSync();
}

// Listed shell i at p: d = p - centre, the radial part R (and R1 = dR/d(r^2) with GRAD), l, the AO count
void kw_shell<let GRAD : int>(uint i, float3 p, out float3 d, out float R, out float R1, out uint l, out uint nc) {
    IsoArgs a = MD_ARGS;
    float4 cs = kw_cs[i];
    uint ci = kw_ci[i];
    d = p - cs.xyz;
    float r2 = dot(d, d);
    l = ci & 15u;
    nc = (ci >> 4) & 15u;
    R = 0.0;
    R1 = 0.0;
    if (r2 > cs.w) return;
    uint np = (ci >> 8) & 255u, po = kw_po[i];
    bool glob = (po & 0x80000000u) != 0u;
    po &= 0x7FFFFFFFu;
    for (uint q = 0u; q < np; ++q) {
        float2 pr;     // one or the other read (llvmpipe reads both sides of a select: each index kept in range)
        if (glob) pr = a.prims[po + q];
        else      pr = kw_pr[min(po + q, uint(KW_PR) - 1u)];
        float t = pr.y * exp(-pr.x * r2);
        R += t;
        if (GRAD != 0) R1 -= pr.x * t;
    }
}

GC_MEM4(IsoGw128, 64, 128)
GC_MEM4(IsoGw192, 64, 192)
GC_MEM4(IsoGw256, 64, 256)

// The rows of a wide group: false when the group has nothing to do (uniform)
struct IsoWideRows {
    float3 p, glo, ghi;
    uint   pg, cg, ce, js, b, pt, slot0, mask, v0;
    bool   active, out_active;
};
bool iso_wide_rows<let VERT : int>(uint3 gid, uint tid, out IsoWideRows w) {
    IsoArgs a = MD_ARGS;
    w.pg = tid & 15u; w.cg = tid >> 4;
    w.ce = w.cg & 3u; w.js = w.cg >> 2;
    w.b = 0u; w.pt = 0u; w.slot0 = 0u; w.mask = 0u; w.v0 = 0u;
    w.active = false; w.out_active = false;
    w.p = float3(0.0); w.glo = float3(0.0); w.ghi = float3(0.0);
    if (VERT == 0) {
        uint total = a.count_in[0];
        uint e0 = node_index(gid) * uint(W_ROWS);
        if (e0 >= total) return false;                     // uniform per group
        w.active = e0 + 4u * w.pg + w.ce < total;
        uint ee = a.plist[min(e0 + 4u * w.pg + w.ce, total - 1u)];
        w.p = corner_point(a.bricks[ee >> 7], ee & 127u);
        w.out_active = tid < uint(W_ROWS) && e0 + tid < total;
        uint ent = a.plist[min(e0 + min(tid, uint(W_ROWS) - 1u), total - 1u)];
        w.b = ent >> 7;
        w.pt = ent & 127u;
        w.mask = a.bricks[w.b].w;
        w.slot0 = a.brick_slot[w.b];
    } else {
        w.v0 = node_index(gid) * 16u;
        if (w.v0 >= a.count) return false;                 // uniform per group
        if (tid == 0u) {
            uint done = 1u;
            for (uint k = 0u; k < 16u && w.v0 + k < a.count; ++k) done &= a.vdone[w.v0 + k] != 0u ? 1u : 0u;
            g_done = done;
        }
        GroupMemoryBarrierWithGroupSync();
        if (g_done != 0u) return false;                    // uniform: every vertex here has converged
        w.active = w.v0 + w.pg < a.count;
        w.out_active = tid < uint(W_ROWS) && w.v0 + (tid >> 2) < a.count;
        w.p = a.vpos[min(w.v0 + w.pg, a.count - 1u)].xyz;
    }
    {
        uint lanes = WaveGetLaneCount();
        uint wi = min(iso_wave_index(tid, lanes), 31u);
        float3 lo = WaveActiveMin(w.active ? w.p : float3(3.0e38));
        float3 hi = WaveActiveMax(w.active ? w.p : float3(-3.0e38));
        if (WaveIsFirstLane()) { g_lohi[2u * wi] = float4(lo, 0.0); g_lohi[2u * wi + 1u] = float4(hi, 0.0); }
        GroupMemoryBarrierWithGroupSync();
        if (tid == 0u) {
            uint nw = min(iso_num_waves(W_GROUP, lanes), 32u);
            float3 glo = g_lohi[0].xyz, ghi = g_lohi[1].xyz;
            for (uint k = 1u; k < nw; ++k) { glo = min(glo, g_lohi[2u * k].xyz); ghi = max(ghi, g_lohi[2u * k + 1u].xyz); }
            g_lohi[0] = float4(glo, 0.0);
            g_lohi[1] = float4(ghi, 0.0);
        }
        GroupMemoryBarrierWithGroupSync();
    }
    w.glo = g_lohi[0].xyz;
    w.ghi = g_lohi[1].xyz;
    return true;
}

// A shell's AO values at the thread's point into rows [rb, rb + nc) of the chunk (those in [0, 16)), row r at
// r * 64 + 4 pg + ce of the A chunk; VERT: channel ce (0 the value, 1 + ax the derivative along ax)
void iso_wide_ao<let VERT : int, Mem : IGcMem, let CLIP : int>(int rb, uint l, uint nc, float3 d, float R, float R1, uint pg, uint ce) {
    uint ax = ce > 0u ? ce - 1u : 0u;
    float m[15];
    cart_monomials(l, d, m);
    float Av = R, Bg = 0.0;
    float g[15] = {};
    if (VERT != 0) {
        cart_monomials_d(l, d, ax, g);
        float da = ax == 0u ? d.x : (ax == 1u ? d.y : d.z);
        Av = ce == 0u ? R : 2.0 * da * R1;
        Bg = ce == 0u ? 0.0 : R;
    }
    [ForceUnroll] for (int n = 0; n < 15; ++n) {
        int r = rb + n;
        if (uint(n) < nc && (CLIP == 0 || (r >= 0 && r < 16))) {   // CLIP: a shell may straddle the chunk's edges
            float phi = m[n] * Av;
            if (VERT != 0) phi += g[n] * Bg;
            Mem::st4c(uint(r) * uint(W_ROWS / 4) + pg, ce, phi);
        }
    }
}

// The wide GEMM's first staging: k_list's (K_LIST shells listed at a time, chunks of whole shells of at most G_CK rows)
struct IsoWideStager<let F : int, Mem : IGcMem, let VERT : int> : IGemmStager {
    static const int kFull = 0;
    IsoArgs a;                                             // the kernel's (not read from MD_ARGS again per chunk)
    IsoWideRows w;
    uint s0, c, nchunk;
    bool listed;
    [mutating] void begin(uint m0, uint tid) { s0 = 0u; c = 0u; nchunk = 0u; listed = false; }
    [mutating] uint stage(uint m0, uint tid) {
        while (c >= nchunk) {                              // uniform
            if (listed) s0 += uint(K_LIST);
            if (s0 >= a.num_shells) return GC_END;
            k_list(s0, w.glo, w.ghi, tid, W_GROUP, G_CK);  // barriers inside
            listed = true;
            nchunk = k_nchunk;
            c = 0u;
        }
        k_load_chunk_gcw<F, Mem>(c, m0, tid, W_GROUP);
        uint i0 = k_chunk[c], i1 = k_chunk[c + 1];
        for (uint i = i0 + w.js; i < i1; i += 4u) {
            float3 d;
            float R, R1 = 0.0;
            uint l, nc;
            if (VERT == 0) k_shell(i - i0, w.p, d, R, l, nc);
            else           k_shell_d(i - i0, w.p, d, R, R1, l, nc);
            iso_wide_ao<VERT, Mem, 0>(int(k_row[i]), l, nc, d, R, R1, w.pg, w.ce);
        }
        const uint nrows = k_nrows[c];
        c += 1u;
        return nrows;
    }
};

// The wide GEMM's second staging: the shells listed once a pass (kw_list), chunks of 16 consecutive AOs of the list (a shell across
// a chunk's edge made in both), the next chunk's rows of C loaded into registers while the current one is used
struct IsoWide2Stager<let F : int, Mem : IGcMem, let VERT : int> : IGemmStager {
    static const int kFull = 0;
    IsoArgs a;                                             // the kernel's (not read from MD_ARGS again per chunk)
    IsoWideRows w;
    uint s_begin, A, nsh, nchunk, c;
    bool done;
    float cr[F / 16];                                      // the next chunk's rows of C: e = tid + W_GROUP k
    [mutating] void load_rows(uint ln, uint f0, uint tid) {
        [ForceUnroll] for (int k = 0; k < F / 16; ++k) {
            uint e = tid + uint(W_GROUP * k), row = e / uint(F), col = e % uint(F);
            uint ao = kw_rowao[min(ln + row, max(A, 1u) - 1u)];
            cr[k] = (ln + row < A && f0 + col < a.num_fn) ? a.C[ao * a.fn_stride + min(f0 + col, a.fn_stride - 1u)] * a.ao_nrm[ao] : 0.0;
        }
    }
    [mutating] void begin(uint m0, uint tid) {
        s_begin = 0u; A = 0u; nsh = 0u; nchunk = 0u; c = 0u;
        done = a.num_shells == 0u;
    }
    [mutating] uint stage(uint m0, uint tid) {
        while (c >= nchunk) {                              // uniform
            if (done) return GC_END;
            kw_list(s_begin, w.glo, w.ghi, tid, W_GROUP);  // barriers inside
            s_begin = kw_next;
            done = s_begin >= a.num_shells;
            A = kw_a;
            nsh = kw_n;
            nchunk = (A + 15u) >> 4;
            c = 0u;
            if (nchunk > 0u) load_rows(0u, m0, tid);
        }
        uint la0 = 16u * c;
        uint nrows = min(16u, A - la0);
        // the prefetched rows of chunk c into B, then chunk c + 1's
        [ForceUnroll] for (int k = 0; k < F / 16; ++k) Mem::st4c(uint(GK * W_ROWS / 4) + (tid >> 2) + uint(W_GROUP / 4 * k), tid & 3u, cr[k]);
        load_rows(la0 + 16u, m0, tid);
        // the chunk's AO values: shells [i0, i1), each its rows within the chunk
        uint sn = kw_cf[c + 1u];
        uint i0 = kw_cf[c], i1 = (sn < nsh && kw_la[min(sn, uint(KW_LIST))] < la0 + 16u) ? sn + 1u : sn;
        for (uint i = i0 + w.js; i < i1; i += 4u) {
            float3 d;
            float R, R1;
            uint l, nc;
            kw_shell<VERT>(i, w.p, d, R, R1, l, nc);
            iso_wide_ao<VERT, Mem, 1>(int(kw_la[i]) - int(la0), l, nc, d, R, R1, w.pg, w.ce);
        }
        c += 1u;
        return nrows;
    }
};

// k_load_chunk with the rows of C into the wide core's B chunk
void k_load_chunk_gcw<let F : int, Mem : IGcMem>(uint c, uint f0, uint tid, uint gs) {
    IsoArgs a = MD_ARGS;
    uint i0 = k_chunk[c], i1 = k_chunk[c + 1];
    uint i = min(i0 + tid, i1 - 1u);       // clamped: see k_list
    IsoShell sh = a.shells[min(k_sh[i], a.num_shells - 1u)];
    uint ao0 = sh.info2.x;
    if (tid < i1 - i0) {
        uint np = sh.info.z, po = k_poff[i];
        for (uint n = 0u; n < k_nc[i]; ++n) k_row_ao[k_row[i] + n] = ao0 + n;
        k_cs[tid] = sh.c;
        k_ci[tid] = sh.info.x | (sh.info.y << 4) | (np << 8) | (po << 16);
        for (uint q = 0u; q < np; ++q) k_pr[min(po + q, uint(K_PR) - 1u)] = a.prims[sh.info.w + q];
    }
    GroupMemoryBarrierWithGroupSync();
    uint nrows = k_nrows[c];
    for (uint e = tid; e < nrows * uint(F); e += gs) {
        uint row = e / uint(F), col = e % uint(F);
        uint ao = min(k_row_ao[min(row, uint(K_CK) - 1u)], a.num_ao - 1u);
        float v = a.C[ao * a.fn_stride + min(f0 + col, a.fn_stride - 1u)] * a.ao_nrm[ao];
        Mem::st4c(uint(GK * W_ROWS / 4) + (e >> 2), e & 3u, f0 + col < a.num_fn ? v : 0.0);
    }
    GroupMemoryBarrierWithGroupSync();
}

// The wide GEMM's epilogue (canonical terms): per row the partial sums of the thread's columns, reduced over the 16 column
// groups through the memory's first GK GP floats
struct IsoWideEpilogue<let F : int, Mem : IGcMem, let VERT : int> : IGemmEpilogue {
    IsoWideRows w;
    uint  tid;
    float res;
    [mutating] void take<let R : int, let M : int>(uint f0, uint ncols, uint tx, uint ty, float X[R][M]) {
        IsoArgs a = MD_ARGS;
        const int FC = M;
        uint stride = a.fn_stride;
        uint col0 = f0 + w.cg * uint(FC);
        for (uint f = 0u; f < (VERT == 0 ? a.num_fields : 1u); ++f) {
            uint fw = f;
            if (VERT != 0) fw = vertex_field(min(w.v0 + w.pg, a.count - 1u));   // the vertex's field
            uint wb = fw * 3u * stride;
            float part[4] = {0.0, 0.0, 0.0, 0.0};
            [ForceUnroll] for (int c = 0; c < FC; ++c) {
                // columns past the row of weights (a pass of 256 over a stride of 320, say): zero (their C is zero
                // too), and not read
                uint cc = col0 + uint(c);
                bool in = cc < stride;
                uint wi = wb + min(cc, stride - 1u);
                float wl = in ? a.wts[wi] : 0.0, wd = in ? a.wts[wi + stride] : 0.0;
                float wp = ((c & 1) == 0 && in) ? a.wts[wi + 2u * stride] : 0.0;
                if (VERT == 0) {
                    [ForceUnroll] for (int v = 0; v < 4; ++v) {
                        float x = X[v][c];
                        part[v] += x * (wl + wd * x);
                        if ((c & 1) == 0) part[v] += wp * x * X[v][c + 1];
                    }
                } else {
                    float x = X[0][c];
                    part[0] += x * (wl + wd * x);
                    [ForceUnroll] for (int k = 1; k < 4; ++k) part[k] += X[k][c] * (wl + 2.0 * wd * x);
                    if ((c & 1) == 0) {
                        float x1 = X[0][c + 1];
                        part[0] += wp * x * x1;
                        [ForceUnroll] for (int k = 1; k < 4; ++k) part[k] += wp * (x * X[k][c + 1] + x1 * X[k][c]);
                    }
                }
            }
            GroupMemoryBarrierWithGroupSync();             // the memory free
            [ForceUnroll] for (int v = 0; v < 4; ++v) Mem::st4c(w.cg * uint(W_ROWS / 4) + w.pg, uint(v), part[v]);
            GroupMemoryBarrierWithGroupSync();
            if (tid < uint(W_ROWS)) {
                float sum = 0.0;
                [ForceUnroll] for (int k = 0; k < 16; ++k) sum += Mem::ld(uint(k) * uint(W_ROWS) + tid);
                if (VERT == 0) {
                    if (w.out_active && ((field_bits(w.mask) >> (2u * f)) & 1u) != 0u) {
                        uint ci = (w.slot0 + field_slot(w.mask, f)) * 125u + w.pt;
                        a.corners[ci] = f0 == 0u ? sum : a.corners[ci] + sum;
                    }
                } else {
                    res += sum;
                }
            }
        }
    }
};

void gemm_wide<let F : int, Mem : IGcMem, let VERT : int, let V2 : int>(uint3 gid, uint tid) {
    IsoArgs a = MD_ARGS;
    IsoWideRows w;
    if (!iso_wide_rows<VERT>(gid, tid, w)) return;
    IsoWideEpilogue<F, Mem, VERT> epi;
    epi.w = w;
    epi.tid = tid;
    epi.res = 0.0;
    if (V2 != 0) {
        IsoWide2Stager<F, Mem, VERT> st;
        st.a = a;
        st.w = w;
        st.s_begin = 0u; st.A = 0u; st.nsh = 0u; st.nchunk = 0u; st.c = 0u; st.done = true;
        [ForceUnroll] for (int k = 0; k < F / 16; ++k) st.cr[k] = 0.0;
        gemm_core_staged<W_ROWS, F, 16, 16, Mem, IsoWide2Stager<F, Mem, VERT>, IsoWideEpilogue<F, Mem, VERT> >(st, epi, a.num_fn, tid, w.cg, w.pg);
    } else {
        IsoWideStager<F, Mem, VERT> st;
        st.a = a;
        st.w = w;
        st.s0 = 0u; st.c = 0u; st.nchunk = 0u; st.listed = false;
        gemm_core_staged<W_ROWS, F, 16, 16, Mem, IsoWideStager<F, Mem, VERT>, IsoWideEpilogue<F, Mem, VERT> >(st, epi, a.num_fn, tid, w.cg, w.pg);
    }
    if (VERT != 0) {
        GroupMemoryBarrierWithGroupSync();
        if (tid < uint(W_ROWS)) Mem::st(tid, epi.res);
        GroupMemoryBarrierWithGroupSync();
        if (tid < 16u && w.v0 + tid < a.count) a.vval[w.v0 + tid] = float4(Mem::ld(4u * tid + 1u), Mem::ld(4u * tid + 2u), Mem::ld(4u * tid + 3u), Mem::ld(4u * tid));
    }
}

[shader("compute")] [numthreads(W_GROUP, 1, 1)] void iso_gcorners_w128(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) { gemm_wide<128, IsoGw128, 0, 0>(gid, tid); }
[shader("compute")] [numthreads(W_GROUP, 1, 1)] void iso_gcorners_w192(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) { gemm_wide<192, IsoGw192, 0, 0>(gid, tid); }
[shader("compute")] [numthreads(W_GROUP, 1, 1)] void iso_gcorners_y256(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) { gemm_wide<256, IsoGw256, 0, 1>(gid, tid); }
[shader("compute")] [numthreads(W_GROUP, 1, 1)] void iso_geval_w128(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) { gemm_wide<128, IsoGw128, 1, 0>(gid, tid); }
[shader("compute")] [numthreads(W_GROUP, 1, 1)] void iso_geval_w192(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) { gemm_wide<192, IsoGw192, 1, 0>(gid, tid); }
[shader("compute")] [numthreads(W_GROUP, 1, 1)] void iso_geval_y256(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) { gemm_wide<256, IsoGw256, 1, 1>(gid, tid); }

// ------------------------------------------------------------------------------------------
// Densities as phi^T D phi (dform): the local list, the shells that reach a box in shell order with
// their first local AO (the D form's corners, vertices and octree work over the A local AOs)
// ------------------------------------------------------------------------------------------

#define D_LS 1984                        // shells in the local list (more: corners and vertices split the group, the octree keeps the node)
#define D_CH 16                          // AOs per chunk
#define D_SHB 18                         // bits of a d_ent for its shell: up to 262143 shells; the first local AO above
#define D_LAO ((1u << (32 - D_SHB)) - 1u)  // the most local AOs a list may have (16383; more: as an overflow)
#define D_BL 64                          // blocks of shells looked at in one go
groupshared uint  d_ent[D_LS + D_BL];    // the local list: shells reaching the box, in order: shell | first local AO << D_SHB; then, while it is made, the blocks that may reach it
groupshared uint  d_nsh;                 // shells listed
groupshared uint  d_atot;                // A, the local AOs
groupshared uint  d_ovf;                 // the list overflowed
groupshared uint  d_any;
groupshared MD_ATOMIC_UINT d_first;       // the D form's passes: the first row still to do
groupshared float3 d_ref;                 // where it is
groupshared MD_ATOMIC_UINT d_in[4];       // the rows of the pass, a bit each

uint d_sh(uint i)  { return d_ent[i] & ((1u << D_SHB) - 1u); }
uint d_loc(uint i) { return d_ent[i] >> D_SHB; }
uint d_off(uint i) { return i < d_nsh ? d_loc(i) : d_atot; }

// The local shell holding local AO la (first AOs ascending)
uint d_find(uint la) {
    uint lo = 0u, hi = d_nsh;                           // d_off(lo) <= la < d_off(hi)
    while (hi - lo > 1u) {
        uint mid = (lo + hi) >> 1;
        if (d_loc(mid) <= la) lo = mid; else hi = mid;
    }
    return lo;
}

// The local list for the box, the shells reaching it within r^2 cutoff * reach (all threads of a
// group of G_GROUP, or gs; barriers inside). More than D_LS shells, or more than D_LAO local AOs, is
// an overflow: d_ovf set, and the list (d_ent, d_atot) not to be read.
void d_list(float3 lo, float3 hi, uint tid, float reach) { d_list_gs(lo, hi, tid, reach, uint(G_GROUP)); }

void d_list_gs(float3 lo, float3 hi, uint tid, float reach, uint gs) {
    IsoArgs a = MD_ARGS;
    uint nsh = 0u, nao = 0u;
    // the blocks of shells whose boxes meet it, D_BL at most a time, then their shells
    const uint nblk = (a.num_shells + SHELL_BLOCK - 1u) / SHELL_BLOCK;
    for (uint b0 = 0u; b0 < nblk; b0 += uint(D_BL)) {
        uint found = 0u;
        for (uint b = b0; b < min(b0 + uint(D_BL), nblk); b += gs) {
            uint bi = min(b + tid, nblk - 1u), tot;
            bool in = b + tid < min(b0 + uint(D_BL), nblk) && all(a.shell_box[2u * bi].xyz <= hi) && all(a.shell_box[2u * bi + 1u].xyz >= lo);
            uint at = iso_group_prefix_sum(in ? 1u : 0u, tid, gs, tot);
            if (in) d_ent[uint(D_LS) + found + at] = bi;
            found += MD_SAME(tot, tid);
        }
        GroupMemoryBarrierWithGroupSync();
        for (uint k = 0u; k < found; k += gs / SHELL_BLOCK) {
            uint bk = k + tid / SHELL_BLOCK;
            uint s = bk < found ? d_ent[uint(D_LS) + bk] * SHELL_BLOCK + tid % SHELL_BLOCK : INVALID;
            IsoShell sh = a.shells[min(s, a.num_shells - 1u)];
            bool in = s < a.num_shells && box_dist2(sh.c.xyz, lo, hi) <= sh.c.w * reach;
            uint tot;
            uint pre = iso_group_prefix_sum(in ? (1u | (sh.info.y << 16)) : 0u, tid, gs, tot);
            if (in) {
                uint at = nsh + (pre & 0xFFFFu);
                if (at < uint(D_LS)) d_ent[at] = s | (min(nao + (pre >> 16), D_LAO) << D_SHB);
            }
            nsh += tot & 0xFFFFu;
            nao += tot >> 16;
        }
    }
    if (tid == 0u) {
        d_nsh = min(nsh, uint(D_LS));
        d_ovf = nsh > uint(D_LS) || nao > D_LAO ? 1u : 0u;
        d_atot = nao;
    }
    GroupMemoryBarrierWithGroupSync();
}

// ------------------------------------------------------------------------------------------
// The D form (iso_dcorners, iso_deval), on the GEMM core: 128 rows per group (consecutive points of the list, or
// vertices), in passes over rows near each other (a.pass_reach: gemm_dform), the local list in chunks of 16 AOs, tiles of
// 16 NW columns (NW = 8 waves of 32 threads).
// The corners (gemm_core_tri: staged, triangular by chunks): per tile T = Phi D' and rho += Phi . T, with
//  - D' upper triangular by chunks of 16 AOs (2 D before the column's chunk, D on its diagonal block,
//    0 after), so the T of a column chunk is complete at its own row chunk, and Phi . T is taken then
//    (the epilogue's diag) from the AO values still in the A chunk: a tile's AO values are not made a second time;
//  - the column chunks as waves (cg = tid / 32): a wave skips the row chunks after its own (zero in
//    D'). The tiles are filled from the list's end (pad): the one that is not full is the first, of the fewest row chunks;
//  - each chunk's first shell from a table made once per group (no searches per chunk), and the next
//    chunk's shells staged while the current one is evaluated (two buffers): two barriers per chunk;
//  - the tile's D' elements read and stored before the AO values are made (the rows' places in the tiles and
//    normalizations staged with the chunk, the column's read once a tile);
//  - Phi . T summed over the tiles in registers and reduced once per matrix.
// The vertices (gemm_core_staged): Y = Phi D by the whole of D, once per tile and complete at its last row chunk; the
// tile's columns' AOs are then evaluated once more, with their gradients: rho = phi . y, grad rho = 2 grad phi . y (D
// symmetric). A row per vertex where the triangle needs four, its value and its three derivatives.
// Thread (pg, cg) makes the AO values of row 4 pg + cg % 4, for the chunk's shells j with j % (NW / 4) == cg / 4, and
// threads 0 .. 127 write the results of rows 0 .. 127. The cost per row is about A^2 / 2 for A local
// AOs (a vertex: A^2), whatever the density's rank. Thread (pg, cg) = (tid & 31, tid >> 5) is the core's (ty, tx): rows 4 pg ..
// 4 pg + 3, the 16 columns of wave cg's chunk of a tile of 128 (R = 4, M = 16). A chunk: A [kk][r] the rows' AO
// values, B [kk][128] the chunk's rows of D'.
// ------------------------------------------------------------------------------------------

// (sizes kept so every kernel stays within 32 KB of groupshared memory, the Apple GPUs' limit)
#define DQ_PMAX 8                        // primitives per staged shell in groupshared memory (more: global memory)
#define DQ_CAP  512                      // chunks in the table: at most 8192 local AOs (more: as for D_LS)

groupshared MD_ATOMIC_UINT dq_tab[DQ_CAP / 2];   // per chunk q, 16 bits: the local shell holding local AO 16 q
groupshared float4 dq_cs[2 * D_CH];      // [buffer][staged shell]: centre, r^2 cutoff
groupshared uint   dq_ci[2 * D_CH];      // l | ncart << 4 | nprim << 8 | 1 << 31 when its primitives are read globally
groupshared int    dq_rb[2 * D_CH];      // chunk row of its first AO (negative: it began in the chunk before)
groupshared uint   dq_pg[2 * D_CH];      // its first primitive (global)
groupshared float2 dq_pr[2 * D_CH * DQ_PMAX];
groupshared uint   dq_rao[2 * D_CH];     // [buffer][chunk row]: global AO (INVALID past A)
groupshared uint   dq_jao[2 * 128];      // [tile parity][column]: global AO (INVALID past A)
groupshared uint   dq_rtao[2 * D_CH];    // [buffer][chunk row]: its place in the tiles' AO order (dm_tao)
groupshared float  dq_rnrm[2 * D_CH];    //                      and its normalization

uint dq_first(uint q) { return (MD_LOAD(dq_tab[q >> 1]) >> ((q & 1u) * 16u)) & 0xFFFFu; }

// Chunk q's shells: the first local shell and how many (at most 16)
uint2 dq_span(uint q, uint nq) {
    uint i0 = dq_first(q);
    uint last = d_nsh - 1u;
    if (q + 1u < nq) {
        uint i1 = dq_first(q + 1u);
        last = d_loc(i1) == (q + 1u) * uint(D_CH) ? i1 - 1u : i1;
    }
    return uint2(i0, last - i0 + 1u);
}

// The chunk table from the local list (all gs threads; barriers inside)
void dq_table(uint tid, uint gs, uint nq) {
    for (uint k = tid; k < (nq + 1u) / 2u; k += gs) MD_STORE(dq_tab[k], 0u);
    GroupMemoryBarrierWithGroupSync();
    for (uint i = tid; i < d_nsh; i += gs) {
        uint off = d_loc(i), end = d_off(i + 1u);
        uint q = (off + uint(D_CH) - 1u) / uint(D_CH);    // a shell holds at most 15 AOs: one multiple of 16 at most
        if (q * uint(D_CH) < end) MD_ATOMIC_OR(dq_tab[q >> 1], i << ((q & 1u) * 16u));
    }
    GroupMemoryBarrierWithGroupSync();
}

// Stages chunk q's shells into buffer buf, with each row's place in the tiles' AO order and its normalization (threads
// 0 .. 31; no barriers)
void dq_stage(uint q, uint nq, uint buf, uint tid) {
    IsoArgs a = MD_ARGS;
    uint la0 = q * uint(D_CH);
    if (tid < uint(D_CH)) {
        uint2 sp = dq_span(q, nq);
        if (tid < sp.y) {
            uint li = sp.x + tid;
            IsoShell sh = a.shells[d_sh(li)];
            int rb = int(d_loc(li)) - int(la0);
            uint np = sh.info.z, nc = sh.info.y;
            bool fits = np <= uint(DQ_PMAX);
            uint s = buf * uint(D_CH) + tid;
            dq_cs[s] = sh.c;
            dq_ci[s] = sh.info.x | (nc << 4) | (np << 8) | (fits ? 0u : 0x80000000u);
            dq_rb[s] = rb;
            dq_pg[s] = sh.info.w;
            for (uint k = 0u; k < nc; ++k) {
                int row = rb + int(k);
                if (row >= 0 && row < D_CH) {
                    dq_rao[buf * uint(D_CH) + uint(row)] = sh.info2.x + k;
                    dq_rtao[buf * uint(D_CH) + uint(row)] = a.dm_tao[sh.info2.x + k];
                    dq_rnrm[buf * uint(D_CH) + uint(row)] = a.ao_nrm[sh.info2.x + k];
                }
            }
            if (fits) for (uint k = 0u; k < np; ++k) dq_pr[s * uint(DQ_PMAX) + k] = a.prims[sh.info.w + k];
        }
    } else if (tid < 2u * uint(D_CH)) {                    // the rows past the list's end
        uint r = tid - uint(D_CH);
        if (la0 + r >= d_atot) dq_rao[buf * uint(D_CH) + r] = INVALID;
    }
}

// Tile J's nc columns into dq_jao[par] (threads nc .. 2 nc - 1; no barriers), the list's first pad columns after its start
void dq_cols(uint J, uint par, uint tid, uint nc, uint pad) {
    if (tid < nc || tid >= 2u * nc) return;
    IsoArgs a = MD_ARGS;
    uint t = tid - nc;
    uint la = J * nc + t - pad;                            // in the padding: wraps, past the end
    uint ao = INVALID;
    if (la < d_atot) {
        uint i = dq_first(la / uint(D_CH));
        while (i + 1u < d_nsh && d_loc(i + 1u) <= la) ++i;
        ao = a.shells[d_sh(i)].info2.x + (la - d_loc(i));
    }
    dq_jao[par * 128u + t] = ao;
}

#define NW 8                             // waves per group

GC_MEM4(IsoGd, 128, 128)

// Row row of the chunk, where it is one (a shell may begin in the chunk before, or end in the next)
void dq_put<Mem : IGcMem>(int row, uint pg, uint ce, float v) {
    if (uint(row) < uint(D_CH)) Mem::st4c(uint(row) * 32u + pg, ce, v);
}

// This row's values of the chunk in buffer buf (or channel ch of their gradient) into the core's A chunk (row r at
// float4 r * 32 + pg, component ce): the chunk's shells j0, j0 + js, ..., zero where beyond their cutoff; the rows
// past the list's end zero when j0 == 0. The chunk's shells cover its rows below A once each.
void dq_phi<Mem : IGcMem>(uint buf, uint ns, uint j0, uint js, uint nvalid, float3 p, uint pg, uint ce, bool deriv, uint ch) {
    IsoArgs a = MD_ARGS;
    if (j0 == 0u) for (uint k = nvalid; k < uint(D_CH); ++k) Mem::st4c(k * 32u + pg, ce, 0.0);
    uint ax = ch > 0u ? ch - 1u : 0u;
    for (uint j = j0; j < ns; j += js) {
        uint s = buf * uint(D_CH) + j;
        float4 cs = dq_cs[s];
        uint ci = dq_ci[s];
        int rb = dq_rb[s];
        uint l = ci & 15u, nc = (ci >> 4) & 15u, np = (ci >> 8) & 255u;
        float3 d = p - cs.xyz;
        float r2 = dot(d, d);
        float A = 0.0, Bg = 0.0;                           // beyond the cutoff: its rows zero
        if (r2 <= cs.w) {
            float R = 0.0, R1 = 0.0;
            if ((ci >> 31) != 0u) {                        // uniform: the same shell for every thread
                uint po = dq_pg[s];
                for (uint q = 0u; q < np; ++q) {
                    float2 pr = a.prims[po + q];
                    float t = pr.y * exp(-pr.x * r2);
                    R += t;
                    if (deriv) R1 -= pr.x * t;
                }
            } else {
                uint po = s * uint(DQ_PMAX);
                for (uint q = 0u; q < np; ++q) {
                    float2 pr = dq_pr[po + q];
                    float t = pr.y * exp(-pr.x * r2);
                    R += t;
                    if (deriv) R1 -= pr.x * t;
                }
            }
            A = R;
            if (deriv) {
                float da = ax == 0u ? d.x : (ax == 1u ? d.y : d.z);
                A = ch == 0u ? R : 2.0 * da * R1;
                Bg = ch == 0u ? 0.0 : R;
            }
        }
        // its components times A (and, for a derivative along ax, theirs times Bg): l is the wave's
        const float3 e = !deriv ? float3(0.0) : ax == 0u ? float3(Bg, 0.0, 0.0) : (ax == 1u ? float3(0.0, Bg, 0.0) : float3(0.0, 0.0, Bg));
        if (l == 0u) {
            dq_put<Mem>(rb, pg, ce, A);
        } else if (l == 1u) {
            const float3 v = d * A + e;
            [ForceUnroll] for (int n = 0; n < 3; ++n) dq_put<Mem>(rb + n, pg, ce, v[n]);
        } else if (l == 2u) {
            const float3 q = d * A + e;                    // d (x_i x_j) = x_i d x_j + x_j d x_i
            dq_put<Mem>(rb,     pg, ce, d.x * q.x + d.x * e.x);
            dq_put<Mem>(rb + 1, pg, ce, d.x * q.y + d.y * e.x);
            dq_put<Mem>(rb + 2, pg, ce, d.x * q.z + d.z * e.x);
            dq_put<Mem>(rb + 3, pg, ce, d.y * q.y + d.y * e.y);
            dq_put<Mem>(rb + 4, pg, ce, d.y * q.z + d.z * e.y);
            dq_put<Mem>(rb + 5, pg, ce, d.z * q.z + d.z * e.z);
        } else {
            float m[15], g[15];
            cart_monomials(l, d, m);
            if (deriv) cart_monomials_d(l, d, ax, g);
            [ForceUnroll] for (int n = 0; n < 15; ++n)
                if (uint(n) < nc) dq_put<Mem>(rb + n, pg, ce, deriv ? m[n] * A + g[n] * Bg : m[n] * A);
        }
    }
}

// The chunks of a tile J (m0 = 128 J): q = 0 .. qe - 1, qe = min(NW (J + 1), nq) (the chunks after the tile's last
// column are zero in D'). Each: this thread's D' elements (rows tid / 128 + 2 i, column tid % 128) read and stored,
// the next chunk's shells (or the next tile's first and its columns) staged into the other buffers, the AO values made.
// An element: the rows' places in the tiles' AO order and normalizations staged with the chunk (dq_rtao, dq_rnrm), the
// column's read once a tile (cta, cnrm); then the tile pair's map entry and the tile's float, stored as soon as read,
// the matrix and the map read from MD_ARGS a chunk at a time (fewer registers than holding the lookups' arguments)
struct IsoDformStager<let VERT : int, Mem : IGcMem> : IGemmStager {
    static const int kFull = VERT == 1 ? 1 : 0;
    uint   A, nq;
    uint   u;                                              // the matrix
    float3 p;
    uint   pg, cg, ce, col;
    uint   pad;                                            // the empty chunks of columns before the list's first
    uint   J, q, qe, jb, ca;
    uint   b;                                              // the buffer of the next chunk
    uint   cta;                                            // the column's place in the tiles' AO order
    float  cnrm;                                           // and its normalization
    [mutating] void begin(uint m0, uint tid) {
        J  = m0 / (16u * uint(NW));
        q  = 0u;
        qe = VERT == 1 ? nq : uint(NW) * (J + 1u) - pad;
        jb = (J & 1u) * 128u;
        if (J == 0u) {                                     // the first tile's first chunk and columns (later: staged ahead)
            b = 0u;
            dq_stage(0u, nq, 0u, tid);
            dq_cols(0u, 0u, tid, 16u * uint(NW), uint(D_CH) * pad);
        }
    }
    [mutating] uint stage(uint m0, uint tid) {
        if (q >= qe) return GC_END;
        const uint TC = 16u * uint(NW);
        uint buf = b;
        b ^= 1u;
        int  ccol = int(uint(NW) * J + col / uint(D_CH)) - int(pad);
        float fac = VERT == 1 ? 1.0 : int(q) < ccol ? 2.0 : (int(q) == ccol ? 1.0 : 0.0);
        IsoArgs a = MD_ARGS;
        if (q == 0u) {                                     // after the barrier: the tile's columns staged
            ca = dq_jao[jb + col];
            cta = ca != INVALID ? a.dm_tao[ca] : 0u;
            cnrm = ca != INVALID ? a.ao_nrm[ca] : 0.0;
        }
        MdPtr<float> Du = dmat_of(u);
        uint  ti[8], e[8];
        float v[8];
        [ForceUnroll] for (int i = 0; i < 8; ++i) {
            uint r = buf * uint(D_CH) + tid / TC + 2u * uint(i);
            bool ok = fac != 0.0 && dq_rao[r] != INVALID && ca != INVALID;
            ti[i] = dq_rtao[r];
            e[i] = ok ? gto_dmat_entry(a.dm_map, a.dm_nt, a.dm_fmt, min(ti[i], cta) >> 4, max(ti[i], cta) >> 4) : GTO_DMAT_NONE;
        }
        [ForceUnroll] for (int i = 0; i < 8; ++i)          // no AO there, or no tile: zero, whatever its place holds
            v[i] = e[i] != GTO_DMAT_NONE ? Du[e[i] * 256u + (min(ti[i], cta) & 15u) * 16u + (max(ti[i], cta) & 15u)] : 0.0;
        [ForceUnroll] for (int i = 0; i < 8; ++i) {
            uint r = buf * uint(D_CH) + tid / TC + 2u * uint(i);
            Mem::st4c(uint(GK * 32) + (tid >> 2) + (TC / 2u) * uint(i), tid & 3u, e[i] != GTO_DMAT_NONE ? v[i] * fac * dq_rnrm[r] * cnrm : 0.0);
        }
        if (q + 1u < qe) {
            dq_stage(q + 1u, nq, b, tid);
        } else if ((J + 1u) * uint(NW) < nq + pad) {
            dq_stage(0u, nq, b, tid);
            dq_cols(J + 1u, (J + 1u) & 1u, tid, TC, uint(D_CH) * pad);
        }
        uint la0 = q * uint(D_CH);
        dq_phi<Mem>(buf, dq_span(q, nq).y, cg >> 2, uint(NW) / 4u, min(A - la0, uint(D_CH)), p, pg, ce, VERT >= 2, ce);
        q += 1u;
        return uint(GK);
    }
};

// Phi . T at the diagonal chunk: the rows' AO values of the chunk (read again from the A chunk) times the column chunk
struct IsoDformEpilogue<let VERT : int, Mem : IGcMem> : IGemmTriEpilogue {
    uint  pg;
    float part[4];
    float tau2;                                            // VERT >= 2: sum_c>0 G_c . T_c, twice tau
    [mutating] void take<let R : int, let M : int>(uint m0, uint ncols, uint tx, uint ty, float X[R][M]) {}
    [mutating] void diag<let R : int, let M : int>(uint k0, uint tx, uint ty, float X[R][M]) {
        [ForceUnroll] for (int k = 0; k < GK; ++k) {
            float4 ph = Mem::ld4(uint(k) * 32u + pg);      // rows 4 pg .. 4 pg + 3 of row k of the A chunk
            if (VERT == 0) {
                [ForceUnroll] for (int v = 0; v < 4; ++v) part[v] += ph[v] * X[v][k];
            } else {
                float t0 = X[0][k];
                part[0] += ph.x * t0;
                [ForceUnroll] for (int c = 1; c < 4; ++c) part[c] += ph[c] * t0 + ph.x * X[c][k];
                if (VERT >= 2) [ForceUnroll] for (int c = 1; c < 4; ++c) tau2 += ph[c] * X[c][k];
            }
        }
    }
};

// Vertices: with y = D phi of a tile's columns done, their part of the density, phi . y, and of its gradient,
// 2 grad phi . y: the columns' shells as an orbital's whose coefficients are y. A thread has 4 vertices by the 16
// columns of its wave's chunk; y goes through the core's memory a vertex at a time, as a shell's place in the chunk
// is no constant (a thread reads only what it wrote).
struct IsoDvertCoeffs<Mem : IGcMem> : IGtoShellCoeffs {
    int  rb;
    uint tid;
    float at(uint c) {
        int k = rb + int(c);
        return uint(k) < uint(D_CH) ? Mem::ld(uint(k) * 32u * uint(NW) + tid) : 0.0;
    }
};

struct IsoDvertEpilogue<Mem : IGcMem> : IGemmEpilogue {
    uint   nq, pad, tid;
    uint   v0;
    float4 sum[4];                                         // per vertex: the gradient, the value
    [mutating] void take<let R : int, let M : int>(uint m0, uint ncols, uint tx, uint ty, float X[R][M]) {
        IsoArgs a = MD_ARGS;
        uint c = m0 / uint(D_CH) + tx - pad;               // the wave's chunk of columns (in the padding: wraps, past the end)
        uint2 sp = c < nq ? dq_span(c, nq) : uint2(0u, 0u);
        GC_UNROLL for (int v = 0; v < R; ++v) {
            GroupMemoryBarrierWithGroupSync();
            [ForceUnroll] for (int k = 0; k < M; ++k) Mem::st(uint(k) * 32u * uint(NW) + tid, X[v][k]);
            gc_fence();
            float3 p = a.vpos[min(v0 + 4u * ty + uint(v), a.count - 1u)].xyz;
            float4 s = float4(0.0);
            for (uint j = 0u; j < sp.y; ++j) {
                uint li = sp.x + j;
                IsoShell sh = a.shells[d_sh(li)];
                float3 d[1] = { p - sh.c.xyz };
                float r2 = dot(d[0], d[0]);
                float A = 0.0, B = 0.0;                    // the radial function, and its derivative by r^2
                for (uint q = 0u; q < sh.info.z; ++q) {
                    float2 pr = a.prims[sh.info.w + q];
                    float t = pr.y * exp(-pr.x * r2);
                    A += t;
                    B -= pr.x * t;
                }
                IsoDvertCoeffs<Mem> cf;
                cf.rb = int(d_loc(li)) - int(c * uint(D_CH));
                cf.tid = tid;
                float P[1];
                float3 G[1];
                gto_shell_poly<IsoDvertCoeffs<Mem>, 1>(sh.info.x, cf, d, P, G);
                if (r2 <= sh.c.w) s += float4(2.0 * (G[0] * A + 2.0 * B * P[0] * d[0]), P[0] * A);
            }
            sum[v] += s;
        }
    }
};

// The forward differences' step at a vertex (bohr): above the rounding of its coordinates in float
float dloc_step(float3 q) {
    float m = max(abs(q.x), max(abs(q.y), abs(q.z)));
    return max(2.5e-4, 2.0e-5 * m);
}

// The composite parts of spin u (the fields f >= 1 of matrix u: K = comp_parts per spin, rho, tau and the
// components of grad rho) from this thread's sums over its wave's columns (part: rho and its derivatives of unit
// pg; tau2: twice tau), summed over the waves: VERT 2 into the brick's corner slots of the parts, VERT 3 into vsub
// with their gradients (rho's its own derivatives; tau's and grad rho's by forward differences over the vertex's 4
// points). All threads (barriers inside).
void dloc_out<let VERT : int>(float part[4], float tau2, uint u, uint tid, uint pg, uint cg, bool out_in, uint mask, uint slot0, uint pt, uint v0) {
    IsoArgs a = MD_ARGS;
    const uint R0 = uint(NW) * 32u * 4u;                  // tau's sums after the parts'
    const uint U0 = R0 + uint(NW) * 32u;                   // the units' totals (5 each)
    GroupMemoryBarrierWithGroupSync();                     // the memory free
    [ForceUnroll] for (int v = 0; v < 4; ++v) IsoGd::st4c(cg * 32u + pg, uint(v), part[v]);
    IsoGd::st(R0 + cg * 32u + pg, tau2);
    GroupMemoryBarrierWithGroupSync();
    float t[5] = {0.0, 0.0, 0.0, 0.0, 0.0};                // unit tid: rho, tau, d rho / dx, dy, dz
    if (tid < 32u) {
        float s[4] = {0.0, 0.0, 0.0, 0.0};
        float tt = 0.0;
        [ForceUnroll] for (int c = 0; c < NW; ++c) {
            [ForceUnroll] for (int v = 0; v < 4; ++v) s[v] += IsoGd::ld((uint(c) * 32u + tid) * 4u + uint(v));
            tt += IsoGd::ld(R0 + uint(c) * 32u + tid);
        }
        t[0] = s[0]; t[1] = 0.5 * tt; t[2] = s[1]; t[3] = s[2]; t[4] = s[3];
    }
    const uint K = comp_parts(a);
    if (VERT == 2) {
        if (out_in) {
            for (uint f = 1u; f < a.num_fields; ++f) {
                if (((field_bits(mask) >> (2u * f)) & 1u) == 0u || a.fdmat[f] != u) continue;
                a.corners[(slot0 + field_slot(mask, f)) * 125u + pt] = t[(f - 1u) % K];
            }
        }
        GroupMemoryBarrierWithGroupSync();
        return;
    }
    // VERT 3: the 4 points of vertex i are units 4 i .. 4 i + 3
    if (tid < 32u) [ForceUnroll] for (int k = 0; k < 5; ++k) IsoGd::st(U0 + tid * 5u + uint(k), t[k]);
    GroupMemoryBarrierWithGroupSync();
    if (tid < 32u && (tid & 3u) == 0u && out_in) {
        uint v = v0 + (tid >> 2);
        float dl = dloc_step(a.vpos[v].xyz);
        for (uint f = 1u; f < a.num_fields; ++f) {
            if (a.fdmat[f] != u) continue;
            uint k = (f - 1u) % K;                         // the part, t's index: rho, tau, d rho / dx, dy, dz
            float v0f = IsoGd::ld(U0 + tid * 5u + k);
            float3 g;
            if (k == 0u) {
                g = float3(IsoGd::ld(U0 + tid * 5u + 2u), IsoGd::ld(U0 + tid * 5u + 3u), IsoGd::ld(U0 + tid * 5u + 4u));
            } else {
                g = float3(IsoGd::ld(U0 + (tid + 1u) * 5u + k) - v0f, IsoGd::ld(U0 + (tid + 2u) * 5u + k) - v0f,
                           IsoGd::ld(U0 + (tid + 3u) * 5u + k) - v0f) / dl;
            }
            a.vsub[(f - 1u) * a.comp_stride + v] = float4(g, v0f);
        }
    }
    GroupMemoryBarrierWithGroupSync();
}

// VERT: 0 corners, a value per point (iso_dcorners); 1 vertices, value and gradient (iso_deval); the parts of a
// composite set (LOL, ELF: "Composite fields") per spin, rho, tau and grad rho, from the 4 channels: 2 at corners
// (iso_dloc_corners), 3 at vertices (iso_dloc_vertices) with the parts' gradients, rho's its own, the others' by
// forward differences over 4 points a vertex (dloc_step)
void gemm_dform<let VERT : int>(uint3 gid, uint tid) {
    IsoArgs a = MD_ARGS;
    const uint GS = 32u * uint(NW);                        // threads
    const uint TC = 16u * uint(NW);                        // columns per tile
    const uint SP = uint(NW) / 4u;                         // threads per row making AO values
    uint pg = tid & 31u, cg = tid >> 5;
    uint ce = cg & 3u;                                     // the row this thread's AO values are for: 4 pg + ce
    uint b = 0u, pt = 0u, slot0 = 0u, mask = 0u, v0 = 0u, vf = 0u;
    bool todo, out_active;
    float3 p, at;                                          // the row's point, and where the row counts as being
    if (VERT == 0) {
        uint total = MD_SAME(a.count_in[0], tid);
        uint e0 = node_index(gid) * uint(G_GROUP);
        if (e0 >= total) return;                           // uniform per group
        todo = e0 + 4u * pg + ce < total;
        uint ee = a.plist[min(e0 + 4u * pg + ce, total - 1u)];
        p = at = corner_point(a.bricks[ee >> 7], ee & 127u);
        out_active = tid < uint(G_GROUP) && e0 + tid < total;
        uint ent = a.plist[min(e0 + min(tid, uint(G_GROUP) - 1u), total - 1u)];
        b = ent >> 7;
        pt = ent & 127u;
        mask = a.bricks[b].w;
        slot0 = a.brick_slot[b];
    } else if (VERT == 2) {                                // 32 points of the list, 4 channels each
        uint total = a.count_in[0];
        uint e0 = node_index(gid) * 32u;
        if (e0 >= total) return;                           // uniform per group
        todo = e0 + pg < total;
        uint ee = a.plist[min(e0 + pg, total - 1u)];
        p = at = corner_point(a.bricks[ee >> 7], ee & 127u);
        out_active = tid < 32u && e0 + tid < total;
        uint ent = a.plist[min(e0 + min(tid, 31u), total - 1u)];
        b = ent >> 7;
        pt = ent & 127u;
        mask = a.bricks[b].w;
        slot0 = a.brick_slot[b];
    } else if (VERT == 3) {                                // 8 vertices, 4 points each (the vertex, then a step along x, y, z)
        v0 = node_index(gid) * 8u;
        if (v0 >= a.count) return;                         // uniform per group
        uint vi = v0 + (pg >> 2), o = pg & 3u;
        todo = vi < a.count;
        vi = min(vi, a.count - 1u);
        if (a.vdone[vi] != 0u) todo = false;               // converged
        at = a.vpos[vi].xyz;
        float dl = dloc_step(at);
        p = at + float3(o == 1u ? dl : 0.0, o == 2u ? dl : 0.0, o == 3u ? dl : 0.0);
        out_active = tid < 32u && v0 + (tid >> 2) < a.count;
    } else {
        v0 = node_index(gid) * uint(G_GROUP);
        if (v0 >= a.count) return;                         // uniform per group
        uint vi = v0 + 4u * pg + ce;
        todo = vi < a.count;
        vi = min(vi, a.count - 1u);
        if (a.vdone[vi] != 0u) todo = false;               // converged
        p = at = a.vpos[vi].xyz;
        out_active = tid < uint(G_GROUP) && v0 + tid < a.count;
        vf = vertex_field(min(v0 + min(tid, uint(G_GROUP) - 1u), a.count - 1u));
    }
    // The group's rows in passes, each with the local list of its own rows' box: those near the first row still to do. Rows
    // are consecutive points of the list (corners) or vertices, mostly one pass; a group that straddles a jump of the Morton
    // order, or of the few vertices of a surface that are new or still moving, has a box across the molecule, and D's part of
    // it grows as its square. The reach is halved when the list is too long (D_LS shells, DQ_CAP chunks). Every row is
    // evaluated in every pass, which writes only its own.
    const uint unit = VERT <= 1 ? 4u * pg + ce : pg;       // the row this thread makes AO values for (the parts: a point's 4)
    float reach = a.pass_reach;
    for (;;) {
        if (tid == 0u) { MD_STORE(d_first, INVALID); [ForceUnroll] for (int k = 0; k < 4; ++k) MD_STORE(d_in[k], 0u); }
        GroupMemoryBarrierWithGroupSync();
        if (todo) MD_ATOMIC_MIN(d_first, unit);
        GroupMemoryBarrierWithGroupSync();
        uint first = MD_SAME(MD_LOAD(d_first), tid);       // uniform
        if (first == INVALID) break;
        if (unit == first) d_ref = at;
        GroupMemoryBarrierWithGroupSync();
        const bool in = todo && (unit == first || all(abs(at - d_ref) <= reach));     // the first whatever it is: every pass ends a row
        if (in) MD_ATOMIC_OR(d_in[unit >> 5], 1u << (unit & 31u));
#ifndef MD_GPU_WGSL
        {
            uint lanes = WaveGetLaneCount();
            uint w = min(iso_wave_index(tid, lanes), 31u);
            float3 lo = WaveActiveMin(in ? p : float3(3.0e38));
            float3 hi = WaveActiveMax(in ? p : float3(-3.0e38));
            if (WaveIsFirstLane()) { g_lohi[2u * w] = float4(lo, 0.0); g_lohi[2u * w + 1u] = float4(hi, 0.0); }
            GroupMemoryBarrierWithGroupSync();
            if (tid == 0u) {
                uint nw = min(iso_num_waves(GS, lanes), 32u);
                float3 glo = g_lohi[0].xyz, ghi = g_lohi[1].xyz;
                for (uint k = 1u; k < nw; ++k) { glo = min(glo, g_lohi[2u * k].xyz); ghi = max(ghi, g_lohi[2u * k + 1u].xyz); }
                g_lohi[0] = float4(glo, 0.0);
                g_lohi[1] = float4(ghi, 0.0);
            }
            GroupMemoryBarrierWithGroupSync();
        }
        float3 glo = g_lohi[0].xyz, ghi = g_lohi[1].xyz;
#else
        // by the threads themselves, in the core's memory, which is free here
        [ForceUnroll] for (int k = 0; k < 3; ++k) {
            IsoGd::st(6u * tid + uint(k), in ? p[k] : 3.0e38);
            IsoGd::st(6u * tid + 3u + uint(k), in ? p[k] : -3.0e38);
        }
        GroupMemoryBarrierWithGroupSync();
        if (tid < 6u) {
            float x = IsoGd::ld(tid);
            for (uint k = 1u; k < GS; ++k) x = tid < 3u ? min(x, IsoGd::ld(6u * k + tid)) : max(x, IsoGd::ld(6u * k + tid));
            IsoGd::st(6u * GS + tid, x);
        }
        GroupMemoryBarrierWithGroupSync();
        float3 glo = float3(IsoGd::ld(6u * GS), IsoGd::ld(6u * GS + 1u), IsoGd::ld(6u * GS + 2u));
        float3 ghi = float3(IsoGd::ld(6u * GS + 3u), IsoGd::ld(6u * GS + 4u), IsoGd::ld(6u * GS + 5u));
#endif
        const bool out_in = out_active && ((MD_LOAD(d_in[(tid >> 5) & 3u]) >> (tid & 31u)) & 1u) != 0u;
        d_list_gs(glo, ghi, tid, 1.0, GS);
        uint A = MD_SAME(d_atot, tid);
        uint nq = (A + uint(D_CH) - 1u) / uint(D_CH);
        if (MD_SAME_IF(d_ovf != 0u || nq > uint(DQ_CAP), tid)) {     // uniform: too many shells reach the pass's box
            if (MD_SAME_IF(any(ghi > glo), tid) && reach > 1.0e-3) { reach *= 0.5; continue; }      // fewer rows (one point: no fewer)
            if (tid == 0u) {
                MD_ATOMIC_ADD(MD_AT(a.counters, 7), 1u);         // one point that many shells reach: the values would be wrong
                // for the report: the largest such box's extent (a float's bits order as the float for
                // positive values; NaN's above infinity's) and the most local AOs
                float3 ext = ghi - glo;
                MD_ATOMIC_MAX(MD_AT(a.counters, 9), asuint(max(ext.x, max(ext.y, ext.z))));
                MD_ATOMIC_MAX(MD_AT(a.counters, 10), d_ovf != 0u ? 0xFFFFFFFFu : A);
            }
            todo = todo && !in;
            GroupMemoryBarrierWithGroupSync();
            continue;
        }
        if (A == 0u) {                                     // uniform: nothing reaches the box
            if (VERT == 0 || VERT == 2) {
                if (out_in) {
                    for (uint f = (VERT == 2 ? 1u : 0u); f < a.num_fields; ++f)
                        if (((field_bits(mask) >> (2u * f)) & 1u) != 0u) a.corners[(slot0 + field_slot(mask, f)) * 125u + pt] = 0.0;
                }
            } else if (VERT == 3) {
                if (out_in && (tid & 3u) == 0u) {
                    for (uint f = 1u; f < a.num_fields; ++f) a.vsub[(f - 1u) * a.comp_stride + v0 + (tid >> 2)] = float4(0.0);
                }
            } else if (out_in) {
                a.vval[v0 + tid] = float4(0.0);
            }
            todo = todo && !in;
            GroupMemoryBarrierWithGroupSync();
            continue;
        }
        dq_table(tid, GS, nq);
        // the tiles of columns filled from the end: the one that is not full is the first, which has the fewest rows
        const uint pad = (0u - nq) & (uint(NW) - 1u), cols = (nq + pad) * uint(D_CH);
        float4 res = float4(0.0);                          // vertices: vertex tid's gradient and value

        for (uint u = 0u; u < a.num_dmat; ++u) {
            // skipped where no row of the pass needs this matrix
            bool need = false;
            if (out_in) {
                if (VERT == 0 || VERT == 2) {
                    for (uint f = (VERT == 2 ? 1u : 0u); f < a.num_fields; ++f) need = need || (((field_bits(mask) >> (2u * f)) & 1u) != 0u && a.fdmat[f] == u);
                } else if (VERT == 3) {
                    for (uint f = 1u; f < a.num_fields; ++f) need = need || a.fdmat[f] == u;
                } else {
                    need = a.fdmat[vf] == u;
                }
            }
            GroupMemoryBarrierWithGroupSync();
            if (tid == 0u) d_any = 0u;
            GroupMemoryBarrierWithGroupSync();
            if (need) d_any = 1u;
            GroupMemoryBarrierWithGroupSync();
            if (MD_SAME(d_any, tid) == 0u) continue;
            float part[4] = {0.0, 0.0, 0.0, 0.0};          // rows 4 pg + v: Phi . T over this wave's column chunks

            IsoDformStager<VERT, IsoGd> st;
            st.A = A; st.nq = nq; st.u = u; st.p = p; st.pg = pg; st.cg = cg; st.ce = ce; st.col = tid % TC;
            st.J = 0u; st.q = 0u; st.qe = 0u; st.jb = 0u; st.b = 0u; st.ca = INVALID; st.pad = pad;
            if (VERT == 1) {
                IsoDvertEpilogue<IsoGd> ev;
                ev.nq = nq; ev.pad = pad; ev.tid = tid; ev.v0 = v0;
                [ForceUnroll] for (int v = 0; v < 4; ++v) ev.sum[v] = float4(0.0);
                gemm_core_staged<128, 16 * NW, NW, 32, IsoGd, IsoDformStager<VERT, IsoGd>, IsoDvertEpilogue<IsoGd> >(st, ev, cols, tid, cg, pg);
                // over the waves: vertex 4 pg + v at float4 cg * 128 + 4 pg + v
                GroupMemoryBarrierWithGroupSync();         // the memory free
                [ForceUnroll] for (int v = 0; v < 4; ++v)
                    [ForceUnroll] for (int k = 0; k < 4; ++k) IsoGd::st4c(cg * 128u + 4u * pg + uint(v), uint(k), ev.sum[v][k]);
                GroupMemoryBarrierWithGroupSync();
                if (tid < uint(G_GROUP) && a.fdmat[vf] == u) {
                    res = float4(0.0);
                    [ForceUnroll] for (int c = 0; c < NW; ++c) res += IsoGd::ld4(uint(c) * 128u + tid);
                }
                continue;
            }
            IsoDformEpilogue<VERT, IsoGd> epi;
            epi.pg = pg;
            epi.tau2 = 0.0;
            [ForceUnroll] for (int v = 0; v < 4; ++v) epi.part[v] = 0.0;
            gemm_core_tri<128, 16 * NW, NW, 32, IsoGd, IsoDformStager<VERT, IsoGd>, IsoDformEpilogue<VERT, IsoGd> >(st, epi, cols, pad * uint(D_CH), tid, cg, pg);
            [ForceUnroll] for (int v = 0; v < 4; ++v) part[v] = epi.part[v];
            if (VERT >= 2) {
                dloc_out<VERT>(part, epi.tau2, u, tid, pg, cg, out_in, mask, slot0, pt, v0);
                continue;
            }
            // rows 4 pg + v summed over the waves; row tid's sum
            GroupMemoryBarrierWithGroupSync();             // the memory free
            [ForceUnroll] for (int v = 0; v < 4; ++v) IsoGd::st4c(cg * 32u + pg, uint(v), part[v]);
            GroupMemoryBarrierWithGroupSync();
            float r = 0.0;
            if (tid < uint(G_GROUP)) {
                [ForceUnroll] for (int c = 0; c < NW; ++c) r += IsoGd::ld((uint(c) * 32u + (tid >> 2)) * 4u + (tid & 3u));
            }
            if (VERT == 0) {
                if (out_in) {
                    for (uint f = 0u; f < a.num_fields; ++f) {
                        if (((field_bits(mask) >> (2u * f)) & 1u) == 0u || a.fdmat[f] != u) continue;
                        a.corners[(slot0 + field_slot(mask, f)) * 125u + pt] = r;
                    }
                }
            }
        }
        if (VERT == 1) {
            if (out_in) a.vval[v0 + tid] = res;
        }
        todo = todo && !in;
        GroupMemoryBarrierWithGroupSync();
    }
}

[shader("compute")] [numthreads(256, 1, 1)] void iso_dcorners(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) { gemm_dform<0>(gid, tid); }
[shader("compute")] [numthreads(256, 1, 1)] void iso_deval(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) { gemm_dform<1>(gid, tid); }
[shader("compute")] [numthreads(256, 1, 1)] void iso_dloc_corners(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) { gemm_dform<2>(gid, tid); }
[shader("compute")] [numthreads(256, 1, 1)] void iso_dloc_vertices(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) { gemm_dform<3>(gid, tid); }
#undef NW

// The octree's test of a density: a group for the eight children of a node, which the same shells reach, but for some at
// the edges, so an element of D is looked up once for the eight of them. For a child, with phi_i its AOs' values at the
// centre p_i, their deviations from it e_i and magnitudes m_i over the box,
//     | phi^T D phi - p^T D p |  <=  2 sum_i |(D p)_i| e_i + e^T |D| e,    and    |phi^T D phi| <= m^T |D| m.
// Launch grid_max of grid_mul takes every grid_mul-th family.
#define OD_BLK  128                      // local AOs per block of columns (one per thread)
#define OD_ROWS 2                        // rows per thread
#define OD_FAM  8                        // the nodes of a group
#define OD_SUMS 6                        // a child's sums
#ifndef MD_GPU_WGSL
#define OD_UNROLL [ForceUnroll]
#else
#define OD_UNROLL                        // a browser has to compile it while the user waits: unrolled, 20 s
#endif
groupshared float  od_q[OD_BLK * 3 * OD_FAM];   // a block of local AOs, per child: p, e, m, with the AO's normalization
groupshared uint   od_t[OD_BLK];                // where its row of D is
groupshared float  od_sum[32 * OD_SUMS * OD_FAM];   // per wave
groupshared float2 od_rho[2 * OD_FAM];          // the density of spin u over child c
groupshared uint   od_keep[OD_FAM];             // the sheet bits kept

// The box of child c of the family whose first node is n0
void od_box(uint3 n0, uint c, out float3 lo, out float3 hi, out float3 cen) {
    octree_box(uint4(n0 + uint3(c & 1u, (c >> 1) & 1u, (c >> 2) & 1u), 0u), lo, hi, cen);
}

#ifdef MD_GPU_WGSL
// The threads' sums into od_sum, through the block's memory: half of them at a time, which is what it has room for (barriers inside)
void od_gather(float own[OD_FAM * OD_SUMS], uint tid) {
    static const int HALF = OD_FAM * OD_SUMS / 2;         // OD_BLK of each fit od_q
    OD_UNROLL for (int h = 0; h < 2; ++h) {
        GroupMemoryBarrierWithGroupSync();
        OD_UNROLL for (int i = 0; i < HALF; ++i) od_q[uint(i * OD_BLK) + tid] = own[h * HALF + i];
        GroupMemoryBarrierWithGroupSync();
        if (tid < uint(HALF)) {
            float s = 0.0;
            for (uint k = 0u; k < uint(OD_BLK); ++k) s += od_q[tid * uint(OD_BLK) + k];
            od_sum[uint(h * HALF) + tid] = s;
        }
    }
}
#endif

[shader("compute")]
[numthreads(G_GROUP, 1, 1)]
void iso_octree_dform(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) {
    IsoArgs a = MD_ARGS;
    const uint n0 = (node_index(gid) * a.grid_mul + a.grid_max) * uint(OD_FAM), nn = MD_SAME(min(a.count_in[0], a.cap), tid);
    if (n0 >= nn) return;                                 // uniform per group
    const uint4 node = a.nodes_in[n0];                    // the first of them; all have their parent's sheet bits
    const uint fam = min(nn - n0, uint(OD_FAM));          // 1: the root alone
    float3 lo, hi, cen, flo, fhi;
    od_box(node.xyz, 0u, flo, hi, cen);
    od_box(node.xyz, fam - 1u, lo, fhi, cen);
    if (tid < uint(OD_FAM)) od_keep[tid] = 0u;
    d_list(flo, fhi, tid, 1.0 + 16.0 * U);
    const bool ovf = MD_SAME_IF(d_ovf != 0u, tid);
    const uint A = MD_SAME(d_atot, tid);
    const uint n = a.num_ao, nt16 = a.dm_nt * 16u;
#ifndef MD_GPU_WGSL
    const uint lanes = WaveGetLaneCount();
    const uint w = min(iso_wave_index(tid, lanes), 31u);
    const uint nw = min(iso_num_waves(G_GROUP, lanes), 32u);
#else
    const uint nw = 1u;                                   // the threads' sums go into the first wave's: od_gather
#endif

    // a composite set (LOL, ELF): matrix u the density of spin u, bounded for field 0 (node bit 0)
    const bool comp = a.comp_kind != 0u;
    for (uint u = 0u; u < a.num_dmat; ++u) {
        bool any = comp && (node.w & 1u) != 0u;
        for (uint f = 0u; f < a.num_fields && !comp; ++f) any = any || (((node.w >> (2u * f)) & 3u) != 0u && a.fdmat[f] == u);
        if (MD_SAME_IF(!any, tid)) {                       // uniform
            if (comp && tid < uint(OD_FAM)) od_rho[min(u, 1u) * uint(OD_FAM) + tid] = float2(0.0, 0.0);
            continue;
        }
        MdPtr<float> D = dmat_of(u);
        if (tid == 0u) for (uint i = 0u; i < nw * uint(OD_SUMS * OD_FAM); ++i) od_sum[i] = 0.0;
#ifdef MD_GPU_WGSL
        float own[OD_FAM * OD_SUMS] = {};
#endif
        for (uint pb = 0u; pb < A && !ovf; pb += uint(OD_BLK * OD_ROWS)) {
            uint tr[OD_ROWS];
            OD_UNROLL for (int r = 0; r < OD_ROWS; ++r) {
                const uint la = pb + uint(r * OD_BLK) + tid;
                const uint ls = d_find(min(la, A - 1u));
                tr[r] = a.dm_tao[a.shells[d_sh(ls)].info2.x + min(la, A - 1u) - d_off(ls)];
            }
            float g[OD_ROWS][OD_FAM], h[OD_ROWS][OD_FAM], k[OD_ROWS][OD_FAM];      // D p, |D| e, |D| m
            OD_UNROLL for (int r = 0; r < OD_ROWS; ++r) OD_UNROLL for (int c = 0; c < OD_FAM; ++c) { g[r][c] = 0.0; h[r][c] = 0.0; k[r][c] = 0.0; }
            for (uint qb = 0u; qb < A; qb += uint(OD_BLK)) {
                GroupMemoryBarrierWithGroupSync();
                {
                    const uint la = qb + tid;
                    const uint ls = d_find(min(la, A - 1u)), ln = min(la, A - 1u) - d_off(ls);
                    uint ao = 0u;
                    OD_UNROLL for (int c = 0; c < OD_FAM; ++c) {
                        float mid = 0.0, rad = 0.0, pc = 0.0, dev = 0.0;
                        if (la < A) {
                            od_box(node.xyz, uint(c), lo, hi, cen);
                            octree_ao(octree_shell_setup(d_sh(ls), lo, hi, cen), ln, mid, rad, pc, dev, ao, true);
                            const float nrm = a.ao_nrm[ao];
                            mid = max(abs(mid) + rad, abs(pc)) * abs(nrm); pc *= nrm; dev *= abs(nrm);
                        }
                        const uint o = tid * uint(3 * OD_FAM) + uint(3 * c);
                        od_q[o] = pc; od_q[o + 1u] = dev; od_q[o + 2u] = mid;
                    }
                    od_t[tid] = a.dm_tao[ao];
                }
                GroupMemoryBarrierWithGroupSync();
                // four columns' elements loaded before any is used: the loop waits for memory otherwise. Past A the
                // values are 0. A row of D clamped into range: llvmpipe runs a loop's body once with no lane active
                const uint qn = min(uint(OD_BLK), A - qb);
                for (uint v = 0u; v < qn; v += 4u) {
                    float d[4][OD_ROWS];
                    OD_UNROLL for (int j = 0; j < 4; ++j) {
                        const uint ti = min(od_t[v + uint(j)], nt16 - 1u);
                        OD_UNROLL for (int r = 0; r < OD_ROWS; ++r) {
                            const uint tl = min(ti, tr[r]), th = max(ti, tr[r]);
                            const uint e = gto_dmat_entry(a.dm_map, a.dm_nt, a.dm_fmt, tl >> 4, th >> 4);
                            d[j][r] = e == GTO_DMAT_NONE ? 0.0 : D[e * 256u + (tl & 15u) * 16u + (th & 15u)];
                        }
                    }
                    OD_UNROLL for (int j = 0; j < 4; ++j) {
                        OD_UNROLL for (int c = 0; c < OD_FAM; ++c) {
                            const uint o = (v + uint(j)) * uint(3 * OD_FAM) + uint(3 * c);
                            const float pc = od_q[o], dev = od_q[o + 1u], mag = od_q[o + 2u];
                            OD_UNROLL for (int r = 0; r < OD_ROWS; ++r) {
                                g[r][c] += d[j][r] * pc; h[r][c] += abs(d[j][r]) * dev; k[r][c] += abs(d[j][r]) * mag;
                            }
                        }
                    }
                }
            }
            // the rows' part of the children's sums (in any order: the allowances below cover it)
            OD_UNROLL for (int c = 0; c < OD_FAM; ++c) {
                float sm[OD_SUMS] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};   // p D p, sum |g| e, sum e k, sum e h, m |D| m, sum m rs
                od_box(node.xyz, uint(c), lo, hi, cen);
                OD_UNROLL for (int r = 0; r < OD_ROWS; ++r) {
                    const uint la = pb + uint(r * OD_BLK) + tid;
                    if (la >= A) continue;
                    const uint ls = d_find(la);
                    float mid, rad, pc, dev;
                    uint ao;
                    octree_ao(octree_shell_setup(d_sh(ls), lo, hi, cen), la - d_off(ls), mid, rad, pc, dev, ao, true);
                    const float nrm = a.ao_nrm[ao], mag = max(abs(mid) + rad, abs(pc));
                    const float gn = g[r][c] * nrm, hn = h[r][c] * abs(nrm), kn = k[r][c] * abs(nrm);
                    sm[0] += pc * gn; sm[1] += abs(gn) * dev; sm[2] += dev * kn; sm[3] += dev * hn; sm[4] += mag * kn;
                    sm[5] += mag * a.drs[u * n + ao];
                }
                OD_UNROLL for (int x = 0; x < OD_SUMS; ++x) {
#ifndef MD_GPU_WGSL
                    const float t = WaveActiveSum(sm[x]);
                    if (WaveIsFirstLane()) od_sum[(w * uint(OD_FAM) + uint(c)) * uint(OD_SUMS) + uint(x)] += t;
#else
                    own[c * OD_SUMS + x] += sm[x];
#endif
                }
            }
        }
#ifdef MD_GPU_WGSL
        od_gather(own, tid);
#endif
        GroupMemoryBarrierWithGroupSync();
        if (tid < uint(OD_FAM)) {                          // a thread per child
            float2 rho = float2(-3.0e38, 3.0e38);
            if (!ovf) {
                float t[OD_SUMS] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
                for (uint i = 0u; i < nw; ++i) OD_UNROLL for (int x = 0; x < OD_SUMS; ++x) t[x] += od_sum[(i * uint(OD_FAM) + tid) * uint(OD_SUMS) + uint(x)];
                const float4 pr = a.dprop[u];
                const float gam = float(A + 8u) * 2.0 * U;
                const float tail = pr.x + pr.y * t[5] * (1.0 + gam);
                // what rounding does to p D p at most gam m |D| m, m being no less than |p|
                const float W = (2.0 * t[1] + 2.0 * gam * t[2] + t[3]) * (1.0 + gam) + 2.0 * gam * t[4] + tail + 1.0e-35;
                const float2 c = float2(t[0] - W, t[0] + W);
                const float nh = t[4] * (1.0 + gam) + tail + 1.0e-35;
                const float2 nat = float2(pr.z != 0.0 ? 0.0 : -nh, nh);
                rho = float2(max(c.x, nat.x), min(c.y, nat.y));
                if (rho.x > rho.y) rho = float2(min(c.x, nat.x), max(c.y, nat.y));   // only by rounding; keep the hull
            }
            if (comp) od_rho[min(u, 1u) * uint(OD_FAM) + tid] = rho;
            for (uint f = 0u; f < a.num_fields && !comp; ++f) {
                const uint fbits = (node.w >> (2u * f)) & 3u;
                if (fbits == 0u || a.fdmat[f] != u) continue;
                const float iso = a.fields[f].iso;
                uint bits = 0u;
                if (rho.x <= iso && rho.y >= iso)   bits |= 1u;
                if (rho.x <= -iso && rho.y >= -iso) bits |= 2u;
                od_keep[tid] |= (bits & fbits) << (2u * f);
            }
        }
    }
    GroupMemoryBarrierWithGroupSync();
    if (tid != 0u) return;
    for (uint c = 0u; c < fam; ++c) {
        uint keep = od_keep[c];
        if (comp && (node.w & 1u) != 0u) {    // field 0 from the densities alone (tau and grad rho unbounded: kept where rho reaches rho_min)
            const uint K = comp_parts(a);
            for (uint s = 0u; s < min(a.comp_spins, 2u); ++s) {
                o_frng[1u + s * K] = od_rho[s * uint(OD_FAM) + c];
                o_frng[2u + s * K] = float2(0.0, 3.0e38);
                for (uint x = 2u; x < K; ++x) o_frng[1u + s * K + x] = float2(-1.0e18, 1.0e18);
            }
            const float2 r = comp_range(a);
            const float iso = a.fields[0].iso;
            if (r.x <= iso && r.y >= iso) keep = 1u | (0x55555554u & ((1u << (2u * min(a.num_fields, 15u))) - 1u));
        }
        octree_keep(n0 + c, keep);
    }
}

// ------------------------------------------------------------------------------------------
// The corner model (iso_comp_model): LOL and ELF of densities given as their tiles, the sides of the iso value that the
// corners of a brick lie on, decided without evaluating them. Where the AOs are expanded about the brick's centre,
//     phi_mu(c + d) = sum_k V_mu,k d^k + delta_mu,    |delta_mu| <= e_mu over the brick,    k to order 3 (20 terms),
// rho, d rho / dx and tau at every corner are quadratic forms of one matrix M = V^T D V. D is positive semidefinite, so
// sqrt(rho) is the length of phi in the norm of D, and 2 tau the squared length of its three derivatives: what the
// remainders do to either is at most their own length (the triangle inequality),
//     | sqrt(rho) - |V d^k|_D |  <=  sqrt(e^T |D| e),
// and ELF's 2 (tau - |grad rho|^2 / (8 rho)) the squared length of the derivatives less their part along phi, bounded
// the same way. A corner whose range lies on one side of the iso value is given the model's value there; the others
// CM_UNDECIDED, which iso_points (mode bit 32) lists for iso_dloc_corners and iso_comp_corners evaluates.
//
// A primitive too steep for the expansion (its remainder above a threshold) is left out of V and evaluated at every
// corner instead, its AO a row of M of its own: at most CM_S of them, the threshold raised until they fit. A brick that
// more AOs reach than the kernel holds, or whose steep ones do not fit, is left undecided.
//
// A corner is decided by the one brick that owns it (iso_owners), so the bricks that share it agree.
// One group per brick, 64 threads: an AO a thread, the AOs in blocks of 64, the pairs of blocks once.
// ------------------------------------------------------------------------------------------

#define CM_G  64
#define CM_P  20                         // terms of the expansion
#define CM_S  44                         // steep AOs
#define CM_N  (CM_P + CM_S)
#define CM_LS 640                        // shells reaching a brick
#define CM_AO 832                        // and AOs (their masks in the pool, 4 floats each)
#define CM_PB 8                          // corners a pass
static const float CM_UNDECIDED = 3.0e38;
static const float4 CM_THR = float4(5.0e-3, 1.0e-2, 2.0e-2, 4.0e-2);     // remainder above which a primitive is steep

static const uint3 CM_MI[CM_P] = {
    uint3(0, 0, 0), uint3(1, 0, 0), uint3(0, 1, 0), uint3(0, 0, 1), uint3(2, 0, 0), uint3(1, 1, 0), uint3(1, 0, 1), uint3(0, 2, 0), uint3(0, 1, 1), uint3(0, 0, 2),
    uint3(3, 0, 0), uint3(2, 1, 0), uint3(2, 0, 1), uint3(1, 2, 0), uint3(1, 1, 1), uint3(1, 0, 2), uint3(0, 3, 0), uint3(0, 2, 1), uint3(0, 1, 2), uint3(0, 0, 3) };
static const uint CM_OFF[5] = { 0u, 1u, 4u, 10u, 20u };                  // the first term of each order

GC_MEM4(CmPool, 128, 80)                                                 // 3328 floats
groupshared float cm_M[CM_N * (CM_N + 1) / 2];                           // M, its upper triangle by columns, the diagonal halved
groupshared uint  cm_ent[CM_LS];                                         // the shells reaching the brick, as d_ent
groupshared uint  cm_nsh, cm_A, cm_ovf;
groupshared uint  cm_ns[4];                                              // steep AOs by threshold
groupshared uint4 cm_st[CM_S];                                           // steep AO: shell, component, its steep primitives, global AO
groupshared uint  cm_own[125];
groupshared float cm_pt[3 * 125];                                        // per own corner: rho, 2 tau, |grad rho|^2 of the first spin
groupshared float cm_Ew[4 * 32];                                         // per wave: the remainders' sums
groupshared float cm_E[2 * 4];                                           // per spin

uint cm_tri(uint p, uint q) { return q * (q + 1u) / 2u + p; }            // p <= q
uint cm_sh(uint i)  { return cm_ent[i] & ((1u << D_SHB) - 1u); }

uint cm_find(uint la) {
    uint lo = 0u, hi = min(cm_nsh, uint(CM_LS));
    while (hi - lo > 1u) {
        uint mid = (lo + hi) >> 1;
        if ((cm_ent[mid] >> D_SHB) <= la) lo = mid; else hi = mid;
    }
    return lo;
}

void cm_list(float3 lo, float3 hi, uint tid) {
    IsoArgs a = MD_ARGS;
    uint nsh = 0u, nao = 0u;
    for (uint s0 = 0u; s0 < a.num_shells; s0 += uint(CM_G)) {
        IsoShell sh = a.shells[min(s0 + tid, a.num_shells - 1u)];
        bool in = s0 + tid < a.num_shells && box_dist2(sh.c.xyz, lo, hi) <= sh.c.w;
        uint tot;
        uint pre = iso_group_prefix_sum(in ? (1u | (sh.info.y << 16)) : 0u, tid, uint(CM_G), tot);
        if (in) {
            uint at = nsh + (pre & 0xFFFFu);
            if (at < uint(CM_LS)) cm_ent[at] = (s0 + tid) | (min(nao + (pre >> 16), D_LAO) << D_SHB);
        }
        nsh += tot & 0xFFFFu;
        nao += tot >> 16;
    }
    if (tid == 0u) {
        cm_nsh = nsh;
        cm_A = nao;
        cm_ovf = nsh > uint(CM_LS) || nao > uint(CM_AO) ? 1u : 0u;
    }
    GroupMemoryBarrierWithGroupSync();
}

// t^i exp(-al t^2) about x: its Taylor terms at the distance h (u[n] = f^(n)(x) h^n / n!), their magnitudes with the
// bound of the degree 5 remainder over [x - h, x + h] last (Cramer's bound of the Hermite functions), and bounds of |f|
// and h |f'| over it
void cm_axis(uint i, float al, float x, float h, out float u[5], out float b[6], out float2 sup) {
    u[0] = exp(-al * x * x);
    float um = 0.0;
    [ForceUnroll] for (int n = 0; n < 4; ++n) {
        u[n + 1] = -2.0 * al * h * (x * u[n] + h * um) / float(n + 1);
        um = u[n];
    }
    static const float isf[6] = { 1.0, 1.0865, 0.768272, 0.443562, 0.221781, 0.0991835 };     // 1.0865 / sqrt(n!) (n > 0)
    float lo = max(abs(x) - h, 0.0), hi = abs(x) + h;
    float e = exp(-0.5 * al * lo * lo), z = sqrt(2.0 * al) * h;
    float S[6];
    S[0] = e * e;
    float zp = z;
    [ForceUnroll] for (int n = 1; n < 6; ++n) { S[n] = isf[n] * zp * e; zp *= z; }
    for (uint k = 0u; k < i; ++k) {
        [ForceUnroll] for (int n = 4; n > 0; --n) u[n] = x * u[n] + h * u[n - 1];
        u[0] *= x;
        [ForceUnroll] for (int n = 5; n > 0; --n) S[n] = hi * S[n] + h * S[n - 1];
        S[0] *= hi;
    }
    [ForceUnroll] for (int n = 0; n < 5; ++n) b[n] = abs(u[n]);
    b[5] = S[5];
    sup = float2(S[0], S[1]);
}

// The product of two axes' terms: the sums of degree 0 .. 3 (xyzw), and of all
float4 cm_pair(float p[6], float q[6], out float all) {
    float a = 0.0, b = 0.0;
    [ForceUnroll] for (int k = 0; k < 6; ++k) { a += p[k]; b += q[k]; }
    all = a * b;
    return float4(p[0] * q[0], p[0] * q[1] + p[1] * q[0], p[0] * q[2] + p[1] * q[1] + p[2] * q[0], p[0] * q[3] + p[1] * q[2] + p[2] * q[1] + p[3] * q[0]);
}

// With the third axis' terms (their sum s): the sum of the degrees past 0, 1, 2, 3 (xyzw), and of all
float4 cm_past(float p0, float p1, float p2, float p3, float s, float4 q, float qall, out float all) {
    all = s * qall * 1.000002;           // the rounding of the differences
    float4 c = float4(p0 * q.x, p0 * q.y + p1 * q.x, p0 * q.z + p1 * q.y + p2 * q.x, p0 * q.w + p1 * q.z + p2 * q.y + p3 * q.x);
    return float4(all - c.x, all - c.x - c.y, all - c.x - c.y - c.z, all - c.x - c.y - c.z - c.w);
}

// An AO over the brick (centre cen, half edge hb, normalized): the expansion's terms at distance hb, V; the bounds of its
// remainder and of its derivatives', e.x and e.y (the length of the three), and of the magnitudes of both, e.z and e.w. Without
// its primitives in 'steep'. MASKS: only the steep ones at each threshold of CM_THR.
void cm_ao<let MASKS : int>(uint s, uint n, float3 cen, float hb, uint steep, out float V[CM_P], out float4 e, out uint4 masks) {
    IsoArgs a = MD_ARGS;
    IsoShell sh = a.shells[s];
    uint ao = sh.info2.x + n;
    uint ijk = a.ao_ijk[ao];
    uint3 ii = uint3(ijk & 0xFu, (ijk >> 4) & 0xFu, (ijk >> 8) & 0xFu);
    float3 x = cen - sh.c.xyz;
    float nrm = a.ao_nrm[ao];
    [ForceUnroll] for (int k = 0; k < CM_P; ++k) V[k] = 0.0;
    float e0 = 0.0, m0 = 0.0;
    float3 e1 = float3(0.0), m1 = float3(0.0);
    masks = uint4(0u);
    for (uint q = 0u; q < sh.info.z; ++q) {
        float2 pr = a.prims[sh.info.w + q];
        float w = pr.y * nrm, aw = abs(w);
        float ux[5], uy[5], uz[5], bx[6], by[6], bz[6];
        float2 sx, sy, sz;
        cm_axis(ii.x, pr.x, x.x, hb, ux, bx, sx);
        cm_axis(ii.y, pr.x, x.y, hb, uy, by, sy);
        cm_axis(ii.z, pr.x, x.z, hb, uz, bz, sz);
        // the remainders by the order kept: r0 of the AO, r1 of its derivatives (a derivative's terms: (n + 1) b[n + 1])
        float yz, xz, xy, t;
        float4 pyz = cm_pair(by, bz, yz), pxz = cm_pair(bx, bz, xz), pxy = cm_pair(bx, by, xy);
        float3 dsum = float3(bx[1] + 2.0 * bx[2] + 3.0 * bx[3] + 4.0 * bx[4] + 5.0 * bx[5],
                             by[1] + 2.0 * by[2] + 3.0 * by[3] + 4.0 * by[4] + 5.0 * by[5],
                             bz[1] + 2.0 * bz[2] + 3.0 * bz[3] + 4.0 * bz[4] + 5.0 * bz[5]);
        float t0;
        float4 r0 = cm_past(bx[0], bx[1], bx[2], bx[3], bx[0] + bx[1] + bx[2] + bx[3] + bx[4] + bx[5], pyz, yz, t0);
        float3 t1;
        float4 rx = cm_past(bx[1], 2.0 * bx[2], 3.0 * bx[3], 4.0 * bx[4], dsum.x, pyz, yz, t); t1.x = t;
        float4 ry = cm_past(by[1], 2.0 * by[2], 3.0 * by[3], 4.0 * by[4], dsum.y, pxz, xz, t); t1.y = t;
        float4 rz = cm_past(bz[1], 2.0 * bz[2], 3.0 * bz[3], 4.0 * bz[4], dsum.z, pxy, xy, t); t1.z = t;
        float ih = 1.0 / hb;
        // kept to order o (-1: not at all): the AO's remainder past o, its derivatives' past o - 1
        float best = t0 + ih * (t1.x + t1.y + t1.z), b0 = t0;
        float3 b1 = t1;
        int o = -1;
        float4 c = r0 + ih * float4(t1.x + t1.y + t1.z, rx.x + ry.x + rz.x, rx.y + ry.y + rz.y, rx.z + ry.z + rz.z);
        if (c.x < best) { best = c.x; o = 0; b0 = r0.x; b1 = t1; }
        if (c.y < best) { best = c.y; o = 1; b0 = r0.y; b1 = float3(rx.x, ry.x, rz.x); }
        if (c.z < best) { best = c.z; o = 2; b0 = r0.z; b1 = float3(rx.y, ry.y, rz.y); }
        if (c.w < best) { best = c.w; o = 3; b0 = r0.w; b1 = float3(rx.z, ry.z, rz.z); }
        if (MASKS != 0) {
            masks |= uint4(aw * best > CM_THR.x ? 1u : 0u, aw * best > CM_THR.y ? 1u : 0u, aw * best > CM_THR.z ? 1u : 0u, aw * best > CM_THR.w ? 1u : 0u) << q;
            continue;
        }
        m0 += aw * sx.x * sy.x * sz.x;
        m1 += aw * ih * float3(sx.y * sy.x * sz.x, sx.x * sy.y * sz.x, sx.x * sy.x * sz.y);
        if (((steep >> q) & 1u) != 0u) continue;
        e0 += aw * max(b0, 0.0);
        e1 += aw * ih * max(b1, float3(0.0));
        uint nt = CM_OFF[uint(o + 1)];
        [ForceUnroll] for (int k = 0; k < CM_P; ++k) if (uint(k) < nt) V[k] += w * ux[CM_MI[k].x] * uy[CM_MI[k].y] * uz[CM_MI[k].z];
    }
    // the AO's own rounding: its exponentials' and the sums'
    e = float4(e0 + 1.0e-5 * m0, length(e1) + 1.0e-5 * length(m1), m0, length(m1));
}

// Local AO la's steep primitives (cm_st)
uint cm_steep_of(uint ao, uint ns) {
    uint m = 0u;
    for (uint k = 0u; k < ns; ++k) if (cm_st[k].w == ao) m = cm_st[k].z;
    return m;
}

// Element (i, j) of a tile pool by the AOs' tiled indices
float cm_d(MdPtr<float> D, MdPtr<uint> map, uint nt, uint fmt, uint ti, uint tj) {
    uint lo = min(ti, tj), hi = max(ti, tj);
    uint e = gto_dmat_entry(map, nt, fmt, lo >> 4, hi >> 4);
    return e == GTO_DMAT_NONE ? 0.0 : D[e * 256u + (lo & 15u) * 16u + (hi & 15u)];
}

// The composite's range at a corner from each spin's rho, 2 tau and |grad rho|^2 of the model (v) and the remainders'
// sums (E: e0 |D| e0, e1 |D| e1, and those of the magnitudes, whose share gam covers the sums' rounding); mid: its value
float2 cm_range(IsoArgs a, float3 v[2], float4 E[2], float gam, out float mid) {
    uint ns = min(a.comp_spins, 2u);
    float f = ns == 1u ? 0.5 : 1.0, m = ns == 1u ? 2.0 : 1.0;             // a closed shell's totals: two spins of half of them
    float rlo = 0.0, rhi = 0.0, rc = 0.0, D0lo = 0.0, D0hi = 0.0, D0c = 0.0, Tlo = 0.0, Thi = 0.0, Tc = 0.0;
    const bool elf = a.comp_kind == 2u;
    [ForceUnroll] for (int s = 0; s < 2; ++s) {
        if (uint(s) >= ns) continue;
        float rho = max(v[s].x, 0.0), t2 = max(v[s].y, 0.0), g2 = v[s].z;
        float ea = sqrt(max(E[s].x, 0.0)) + 1.0e-6, eb = sqrt(max(E[s].y, 0.0)) + 1.0e-6;
        float j0 = gam * E[s].z, j1 = gam * E[s].w;
        float alo = max(sqrt(max(rho - j0, 0.0)) - ea, 0.0), ahi = sqrt(rho + j0) + ea;
        float blo = max(sqrt(max(t2 - j1, 0.0)) - eb, 0.0), bhi = sqrt(t2 + j1) + eb;
        rlo += alo * alo; rhi += ahi * ahi; rc += rho;
        D0lo += m * COMP_CF * pow(f * alo * alo, 5.0 / 3.0);
        D0hi += m * COMP_CF * pow(f * ahi * ahi, 5.0 / 3.0);
        D0c  += m * COMP_CF * pow(f * rho, 5.0 / 3.0);
        if (elf) {
            float ex = 0.0, up = bhi, dn = 0.0;
            if (rho > 1.0e-12) {
                float c0 = sqrt(g2) / (2.0 * rho);
                ex = max(t2 - g2 / (4.0 * rho), 0.0);
                float jr = sqrt(j1) + c0 * sqrt(j0);                        // the rounding's share of ex, squared
                up = min(sqrt(ex + jr * jr) + eb + c0 * ea, bhi);
                if (alo > 0.0) dn = max(sqrt(max(ex - jr * jr, 0.0)) - eb - bhi / alo * ea, 0.0);
            }
            Tlo += 0.5 * dn * dn; Thi += 0.5 * up * up; Tc += 0.5 * ex;
        } else {
            Tlo += 0.5 * blo * blo; Thi += 0.5 * bhi * bhi; Tc += 0.5 * t2;
        }
    }
    mid = 0.0;
    if (rhi < a.comp_rho_min || !(D0hi > 0.0)) return float2(0.0, COMP_MARGIN);
    const bool sure = rlo >= a.comp_rho_min && D0lo > 0.0;
    float lo, hi;
    if (elf) {
        float dm = max(a.comp_d_min, 0.0);
        float cl = (dm + Tlo) / D0hi, ch = sure ? (dm + Thi) / D0lo : 0.0, cc = D0c > 0.0 ? (dm + Tc) / D0c : 1.0e18;
        hi = 1.0 / (1.0 + cl * cl);
        lo = sure ? 1.0 / (1.0 + ch * ch) : 0.0;
        mid = 1.0 / (1.0 + cc * cc);
    } else {
        hi = D0hi / (D0hi + Tlo);
        lo = sure ? D0lo / (D0lo + Thi) : 0.0;
        mid = D0c + Tc > 0.0 ? D0c / (D0c + Tc) : 0.0;
    }
    return float2(lo - COMP_MARGIN, hi + COMP_MARGIN);
}

[shader("compute")]
[numthreads(CM_G, 1, 1)]
void iso_comp_model(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) {
    IsoArgs a = MD_ARGS;
    uint bi = node_index(gid);
    if (bi >= a.count) return;                             // uniform per group
    uint4 brick = a.bricks[bi];
    if ((brick.w & 1u) == 0u) return;                      // uniform
    const uint slot = a.brick_slot[bi];                    // field 0's, the first

    // the corners the brick owns; what it does not is copied later (iso_corners_fill), zero until then
    uint own = 0u;
    for (uint p0 = 0u; p0 < 125u; p0 += uint(CM_G)) {
        uint p = p0 + tid, op;
        bool mine = p < 125u;
        if (mine) mine = corner_owner_upto(bi, p, op, 0u) == INVALID;
        uint n;
        uint at = iso_group_prefix(mine, tid, uint(CM_G), n);
        if (mine) cm_own[min(own + at, 124u)] = p;
        if (p < 125u) a.corners[slot * 125u + p] = mine ? CM_UNDECIDED : 0.0;
        own += n;
    }

    const float h = a.origin_h.w, hb = 2.0 * h;
    const float3 blo = corner_point(brick, 0u), bhi = corner_point(brick, 124u);
    const float3 cen = 0.5 * (blo + bhi);
    cm_list(blo, bhi, tid);
    if (cm_ovf != 0u || own == 0u) return;                 // uniform: undecided
    const uint A = cm_A, n = a.num_ao;
    const uint nb = (A + uint(CM_G) - 1u) / uint(CM_G);

    // the steep primitives of every AO at each threshold, then the lowest threshold whose steep AOs fit
    float V[CM_P];
    float4 e;
    uint4 masks;
    uint4 cnt = uint4(0u);
    for (uint b = 0u; b < nb; ++b) {
        uint la = b * uint(CM_G) + tid;
        if (la >= A) continue;
        uint ls = cm_find(la);
        uint s = min(cm_sh(ls), a.num_shells - 1u);
        cm_ao<1>(s, la - (cm_ent[ls] >> D_SHB), cen, hb, 0u, V, e, masks);
        [ForceUnroll] for (int k = 0; k < 4; ++k) CmPool::st4c(la, uint(k), float(masks[k]));      // below 2^24: nprim <= 24
        cnt += uint4(masks != uint4(0u));
        if (a.shells[s].info.z > 24u) cnt += uint4(1000u);
    }
    if (tid == 0u) [ForceUnroll] for (int k = 0; k < 4; ++k) cm_ns[k] = 0u;
    GroupMemoryBarrierWithGroupSync();
    [ForceUnroll] for (int k = 0; k < 4; ++k) if (cnt[k] != 0u) InterlockedAdd(cm_ns[k], cnt[k]);
    GroupMemoryBarrierWithGroupSync();
    uint ti = 4u;
    for (uint k = 4u; k-- > 0u;) if (cm_ns[k] <= uint(CM_S)) ti = k;
    if (ti == 4u) return;                                  // uniform: undecided
    uint S = 0u;
    for (uint b = 0u; b < nb; ++b) {
        uint la = b * uint(CM_G) + tid;
        uint m = la < A ? uint(CmPool::ld(4u * min(la, uint(CM_AO) - 1u) + ti)) : 0u;
        uint tot;
        uint at = iso_group_prefix(m != 0u, tid, uint(CM_G), tot);
        if (m != 0u) {
            uint ls = cm_find(la);
            uint s = min(cm_sh(ls), a.num_shells - 1u), c = la - (cm_ent[ls] >> D_SHB);
            cm_st[min(S + at, uint(CM_S) - 1u)] = uint4(s, c, m, a.shells[s].info2.x + c);
        }
        S += tot;
    }
    GroupMemoryBarrierWithGroupSync();
    const uint N = uint(CM_P) + S, NT = N * (N + 1u) / 2u;
    const uint lanes = WaveGetLaneCount();
    const uint wv = min(iso_wave_index(tid, lanes), 31u), nw = min(iso_num_waves(uint(CM_G), lanes), 32u);
    const float gam = float(A + 64u) * 1.2e-7;
    const uint ns = min(min(a.comp_spins, a.num_dmat), 2u);

    for (uint u = 0u; u < ns; ++u) {
        MdPtr<float> D = dmat_of(u);
        for (uint i = tid; i < NT; i += uint(CM_G)) cm_M[i] = 0.0;
        float4 Es = float4(0.0);
        for (uint pb = 0u; pb < nb; ++pb) {
            uint la = pb * uint(CM_G) + tid;
            const bool on = la < A;
            uint tm = 0u;
            [ForceUnroll] for (int k = 0; k < CM_P; ++k) V[k] = 0.0;
            e = float4(0.0);
            if (on) {
                uint ls = cm_find(la);
                uint s = min(cm_sh(ls), a.num_shells - 1u), c = la - (cm_ent[ls] >> D_SHB);
                uint ao = min(a.shells[s].info2.x + c, n - 1u);
                tm = a.dm_tao[ao];
                cm_ao<0>(s, c, cen, hb, cm_steep_of(ao, S), V, e, masks);
            }
            // T = D V over the pairs of AOs of this block and those after it, each pair once: M = V^T T + T^T V
            float T[CM_P];
            [ForceUnroll] for (int k = 0; k < CM_P; ++k) T[k] = 0.0;
            float4 H = float4(0.0);
            for (uint qb = pb; qb < nb; ++qb) {
                float Vq[CM_P];
                float4 eq = e;
                uint tq = tm;
                [ForceUnroll] for (int k = 0; k < CM_P; ++k) Vq[k] = V[k];
                uint lq = qb * uint(CM_G) + tid;
                if (qb != pb && lq < A) {
                    uint ls = cm_find(lq);
                    uint s = min(cm_sh(ls), a.num_shells - 1u), c = lq - (cm_ent[ls] >> D_SHB);
                    uint ao = min(a.shells[s].info2.x + c, n - 1u);
                    tq = a.dm_tao[ao];
                    cm_ao<0>(s, c, cen, hb, cm_steep_of(ao, S), Vq, eq, masks);
                }
                GroupMemoryBarrierWithGroupSync();
                if (lq < A) {
                    [ForceUnroll] for (int k = 0; k < CM_P; ++k) CmPool::st4c(tid * 7u + uint(k >> 2), uint(k & 3), Vq[k]);
                    [ForceUnroll] for (int k = 0; k < 4; ++k) CmPool::st4c(tid * 7u + 5u, uint(k), eq[k]);
                    CmPool::st4c(tid * 7u + 6u, 0u, float(tq));            // a tiled index: below 2^24
                }
                GroupMemoryBarrierWithGroupSync();
                // the pairs of AOs once each: of two blocks every one; within a block an AO with itself (half) and the half
                // of the block after it, cyclically (the one opposite, met from both ends, half)
                const uint qn = min(uint(CM_G), A - qb * uint(CM_G));
                const bool dg = qb == pb;
                const uint vn = dg ? qn / 2u + 1u : qn;
                // four loads of D issued before any is used, as the octree's
                for (uint v = 0u; v < vn; v += 4u) {
                    float d[4];
                    uint vv[4];
                    [ForceUnroll] for (int j = 0; j < 4; ++j) {
                        uint o = v + uint(j);
                        vv[j] = dg ? (tid + min(o, vn - 1u)) % qn : min(o, qn - 1u);
                        float x = cm_d(D, a.dm_map, a.dm_nt, a.dm_fmt, tm, uint(CmPool::ld(28u * vv[j] + 24u)));
                        d[j] = !on || o >= vn ? 0.0 : dg && (o == 0u || 2u * o == qn) ? 0.5 * x : x;
                    }
                    [ForceUnroll] for (int j = 0; j < 4; ++j) {
                        [ForceUnroll] for (int k = 0; k < CM_P / 4; ++k) {
                            float4 q = CmPool::ld4(vv[j] * 7u + uint(k));
                            [ForceUnroll] for (int c = 0; c < 4; ++c) T[4 * k + c] += d[j] * q[c];
                        }
                        H += abs(d[j]) * CmPool::ld4(vv[j] * 7u + 5u);
                    }
                }
            }
            Es += 2.0 * e * H;
            // M's terms: the block's V and T a row per AO
            GroupMemoryBarrierWithGroupSync();
            [ForceUnroll] for (int k = 0; k < CM_P; ++k) {
                CmPool::st4c(tid * 10u + uint(k >> 2), uint(k & 3), V[k]);
                CmPool::st4c(tid * 10u + 5u + uint(k >> 2), uint(k & 3), T[k]);
            }
            GroupMemoryBarrierWithGroupSync();
            const uint pn = min(uint(CM_G), A - pb * uint(CM_G));
            for (uint i = tid; i < uint(CM_P * (CM_P + 1) / 2); i += uint(CM_G)) {
                uint q = uint((sqrt(8.0 * float(i) + 1.0) - 1.0) * 0.5);
                if (q * (q + 1u) / 2u > i) --q;
                else if ((q + 1u) * (q + 2u) / 2u <= i) ++q;
                uint p = i - q * (q + 1u) / 2u;
                float x = 0.0;
                for (uint v = 0u; v < pn; ++v) x += CmPool::ld(40u * v + p) * CmPool::ld(40u * v + 20u + q) + CmPool::ld(40u * v + q) * CmPool::ld(40u * v + 20u + p);
                cm_M[i] += p == q ? 0.5 * x : x;
            }
            // the expansion against the steep AOs: T's rows the columns of D of CM_P of them at a time
            for (uint s0 = 0u; s0 < S; s0 += uint(CM_P)) {
                GroupMemoryBarrierWithGroupSync();
                [ForceUnroll] for (int k = 0; k < CM_P; ++k) {
                    uint q = min(s0 + uint(k), S - 1u);
                    float x = cm_d(D, a.dm_map, a.dm_nt, a.dm_fmt, tm, a.dm_tao[min(cm_st[q].w, n - 1u)]);
                    CmPool::st4c(tid * 10u + 5u + uint(k >> 2), uint(k & 3), on && s0 + uint(k) < S ? x : 0.0);
                }
                GroupMemoryBarrierWithGroupSync();
                for (uint i = tid; i < uint(CM_P * CM_P); i += uint(CM_G)) {
                    uint p = i % uint(CM_P), k = i / uint(CM_P);
                    if (s0 + k >= S) break;
                    float x = 0.0;
                    for (uint v = 0u; v < pn; ++v) x += CmPool::ld(40u * v + p) * CmPool::ld(40u * v + 20u + k);
                    cm_M[cm_tri(p, uint(CM_P) + s0 + k)] += x;
                }
            }
        }
        // the steep AOs against each other: D itself
        for (uint i = tid; i < S * S; i += uint(CM_G)) {
            uint p = i % S, q = i / S;
            if (p > q) continue;
            float x = cm_d(D, a.dm_map, a.dm_nt, a.dm_fmt, a.dm_tao[min(cm_st[p].w, n - 1u)], a.dm_tao[min(cm_st[q].w, n - 1u)]);
            cm_M[cm_tri(uint(CM_P) + p, uint(CM_P) + q)] = p == q ? 0.5 * x : x;
        }
        float4 Ew = WaveActiveSum(Es);
        if (WaveIsFirstLane()) [ForceUnroll] for (int k = 0; k < 4; ++k) cm_Ew[4u * wv + uint(k)] = Ew[k];
        GroupMemoryBarrierWithGroupSync();
        if (tid < 4u) {
            float x = 0.0;
            for (uint k = 0u; k < nw; ++k) x += cm_Ew[4u * k + tid];
            cm_E[4u * u + tid] = x;
        }

        // the corners, CM_PB a pass, 8 threads each: W the terms (w: the AO's, xyz: its derivatives'), then W^T M W by rows
        for (uint o0 = 0u; o0 < own; o0 += uint(CM_PB)) {
            const uint j = tid / 8u, ln = tid % 8u, oj = min(o0 + j, own - 1u);
            GroupMemoryBarrierWithGroupSync();
            const uint pt = cm_own[min(oj, 124u)];
            const float3 pos = corner_point(brick, pt);
            const float3 t = (float3(uint3(pt % 5u, (pt / 5u) % 5u, pt / 25u)) - 2.0) * 0.5;       // in half edges: -1 .. 1
            for (uint k = ln; k < N; k += 8u) {
                float4 w;
                if (k < uint(CM_P)) {
                    uint3 m = CM_MI[k];
                    float3 p = float3(ipow(t.x, m.x), ipow(t.y, m.y), ipow(t.z, m.z));
                    float3 g = float3(m.x > 0u ? float(m.x) * ipow(t.x, m.x - 1u) : 0.0, m.y > 0u ? float(m.y) * ipow(t.y, m.y - 1u) : 0.0, m.z > 0u ? float(m.z) * ipow(t.z, m.z - 1u) : 0.0);
                    w = float4(float3(g.x * p.y * p.z, p.x * g.y * p.z, p.x * p.y * g.z) / hb, p.x * p.y * p.z);
                } else {
                    uint4 st = cm_st[min(k - uint(CM_P), uint(CM_S) - 1u)];
                    IsoShell sh = a.shells[min(st.x, a.num_shells - 1u)];
                    uint ao = min(st.w, n - 1u), ijk = a.ao_ijk[ao];
                    uint3 m = uint3(ijk & 0xFu, (ijk >> 4) & 0xFu, (ijk >> 8) & 0xFu);
                    float3 d = pos - sh.c.xyz;
                    float r2 = dot(d, d), R = 0.0, R1 = 0.0;
                    for (uint q = 0u; q < sh.info.z; ++q) {
                        if (((st.z >> q) & 1u) == 0u) continue;
                        float2 pr = a.prims[sh.info.w + q];
                        float x = pr.y * exp(-pr.x * r2);
                        R += x;
                        R1 -= 2.0 * pr.x * x;
                    }
                    float3 p = float3(ipow(d.x, m.x), ipow(d.y, m.y), ipow(d.z, m.z));
                    float3 g = float3(m.x > 0u ? float(m.x) * ipow(d.x, m.x - 1u) : 0.0, m.y > 0u ? float(m.y) * ipow(d.y, m.y - 1u) : 0.0, m.z > 0u ? float(m.z) * ipow(d.z, m.z - 1u) : 0.0);
                    float mo = p.x * p.y * p.z;
                    w = a.ao_nrm[ao] * float4(float3(g.x * p.y * p.z, p.x * g.y * p.z, p.x * p.y * g.z) * R + mo * R1 * d, mo * R);
                }
                [ForceUnroll] for (int c = 0; c < 4; ++c) CmPool::st4c(j * uint(CM_N) + k, uint(c), w[c]);
            }
            GroupMemoryBarrierWithGroupSync();
            float rho = 0.0, t2 = 0.0;
            float3 g = float3(0.0);
            for (uint p = ln; p < N; p += 8u) {
                float4 wp = CmPool::ld4(j * uint(CM_N) + p), x = float4(0.0);
                for (uint q = p; q < N; ++q) x += cm_M[cm_tri(p, q)] * CmPool::ld4(j * uint(CM_N) + q);
                rho += 2.0 * wp.w * x.w;
                t2  += 2.0 * dot(wp.xyz, x.xyz);
                g   += 2.0 * (wp.w * x.xyz + wp.xyz * x.w);
            }
            GroupMemoryBarrierWithGroupSync();
            CmPool::st(8u * tid, rho);
            CmPool::st(8u * tid + 1u, t2);
            [ForceUnroll] for (int c = 0; c < 3; ++c) CmPool::st(8u * tid + 2u + uint(c), g[c]);
            GroupMemoryBarrierWithGroupSync();
            if (ln == 0u && o0 + j < own) {
                float r[5];
                [ForceUnroll] for (int c = 0; c < 5; ++c) {
                    r[c] = 0.0;
                    [ForceUnroll] for (int l = 0; l < 8; ++l) r[c] += CmPool::ld(8u * (tid + uint(l)) + uint(c));
                }
                float3 v[2];
                v[0] = float3(r[0], r[1], r[2] * r[2] + r[3] * r[3] + r[4] * r[4]);
                v[1] = float3(0.0);
                if (u + 1u < ns) {
                    [ForceUnroll] for (int c = 0; c < 3; ++c) cm_pt[3u * oj + uint(c)] = v[0][c];
                } else {
                    float4 E[2];
                    [ForceUnroll] for (int sp = 0; sp < 2; ++sp) E[sp] = float4(cm_E[4 * sp], cm_E[4 * sp + 1], cm_E[4 * sp + 2], cm_E[4 * sp + 3]);
                    if (ns == 2u) { v[1] = v[0]; v[0] = float3(cm_pt[3u * oj], cm_pt[3u * oj + 1u], cm_pt[3u * oj + 2u]); }
                    float mid;
                    float2 rg = cm_range(a, v, E, gam, mid);
                    float iso = a.fields[0].iso;
                    // the model's value, on its side
                    if (rg.x > iso)      a.corners[slot * 125u + pt] = max(mid, iso + 1.0e-6);
                    else if (rg.y < iso) a.corners[slot * 125u + pt] = min(mid, iso - 1.0e-6);
                }
            }
        }
        GroupMemoryBarrierWithGroupSync();
    }
}

#define EL_GROUP 128
groupshared float4 el_lohi[2 * ISO_WAVES];

// The error after a Newton step of length s from where the field is f with a gradient of length gl, predicted instead of
// checked by another evaluation: about |f''| / (2 |f'|) s^2 along the gradient, with |f''| / |f'| ~ |f'| / |f| for the
// exponentially decaying fields here. Predicted well below the tolerance: done (its normal and values then those of the
// evaluation before the step). Where the gradient is small for the value (a saddle near the surface) f'' does not fall
// with it: |f''| ~ 4 |f| / bohr^2, a decay of 2 per bohr. And K s is about what the gradient turns by over the step: it
// is evaluated again where that is much for a normal
bool step_is_last(float f, float gl, float s) {
    IsoArgs a = MD_ARGS;
    f = max(abs(f), 1.0e-30);
    float K = max(gl / f, 4.0 * f / gl);
    return 0.5 * K * s * s < 0.1 * a.tol && K * s < 0.03;
}

// One orbital (one function, one field): the whole Newton projection of 128 consecutive vertices per
// group (a brick's vertices are contiguous) in one launch, instead of an evaluation and a step
// (iso_newton) per iteration, each a launch over every vertex and a barrier however few vertices still
// move. Per iteration the group finds the shells that reach its vertices' box, as for the corners, and
// evaluates every vertex; then the vertices still moving take their step (as iso_newton); after a.level
// steps, or once all of the group's vertices have converged, the normals (iso_newton, mode 1).
#define EP_VPT   2                       // vertices a thread, consecutive: they share a shell's loads
#define EP_GROUP (EL_GROUP / EP_VPT)
groupshared uint ep_any;

[shader("compute")]
[numthreads(EP_GROUP, 1, 1)]
void iso_project_list_f1(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) {
    IsoArgs a = MD_ARGS;
    uint v0 = node_index(gid) * uint(EL_GROUP);
    uint count = MD_SAME(item_count(), tid);
    if (v0 >= count) return;                               // uniform per group
    IsoTerm tm = a.terms[a.fields[0].term_off];
    bool   active[EP_VPT];
    uint   vi[EP_VPT], done[EP_VPT];
    float3 p[EP_VPT];
    float  sg[EP_VPT], iso[EP_VPT];
    float4 gv[EP_VPT];
    [ForceUnroll] for (int v = 0; v < EP_VPT; ++v) {
        uint i = v0 + tid * uint(EP_VPT) + uint(v);
        active[v] = i < count;
        vi[v] = min(i, count - 1u);
        float4 pv = a.vpos[vi[v]];
        p[v] = pv.xyz;
        sg[v] = pv.w;
        iso[v] = a.fields[a.vinfo[vi[v]].z].iso;
        done[v] = active[v] ? 0u : 1u;
        gv[v] = float4(0.0);
    }
    uint iters = a.level;
    for (uint it = 0u; it <= iters; ++it) {
        // any of the group's vertices still moving? (uniform)
        GroupMemoryBarrierWithGroupSync();
        if (tid == 0u) ep_any = 0u;
        GroupMemoryBarrierWithGroupSync();
        [ForceUnroll] for (int v = 0; v < EP_VPT; ++v) if (done[v] == 0u) ep_any = 1u;
        GroupMemoryBarrierWithGroupSync();
        if (MD_SAME(ep_any, tid) == 0u) break;
        // the evaluation: the vertices' box, and the shells that reach it by blocks
        {
            uint lanes = WaveGetLaneCount();
            uint w = min(iso_wave_index(tid, lanes), uint(ISO_WAVES - 1));
            float3 lo = float3(3.0e38), hi = float3(-3.0e38);
            [ForceUnroll] for (int v = 0; v < EP_VPT; ++v) if (active[v]) { lo = min(lo, p[v]); hi = max(hi, p[v]); }
            lo = WaveActiveMin(lo);
            hi = WaveActiveMax(hi);
            if (WaveIsFirstLane()) { el_lohi[2u * w] = float4(lo, 0.0); el_lohi[2u * w + 1u] = float4(hi, 0.0); }
            GroupMemoryBarrierWithGroupSync();
            if (tid == 0u) {
                uint nw = min(iso_num_waves(EP_GROUP, lanes), uint(ISO_WAVES));
                float3 glo = el_lohi[0].xyz, ghi = el_lohi[1].xyz;
                for (uint k = 1u; k < nw; ++k) { glo = min(glo, el_lohi[2u * k].xyz); ghi = max(ghi, el_lohi[2u * k + 1u].xyz); }
                el_lohi[0] = float4(glo, 0.0);
                el_lohi[1] = float4(ghi, 0.0);
            }
            GroupMemoryBarrierWithGroupSync();
        }
        float3 glo = el_lohi[0].xyz, ghi = el_lohi[1].xyz;
        float  val[EP_VPT];
        float3 grad[EP_VPT];
        [ForceUnroll] for (int v = 0; v < EP_VPT; ++v) { val[v] = 0.0; grad[v] = float3(0.0); }
        for (uint w0 = 0u; w0 < a.num_shells; w0 += WB_SHELLS) for (uint bl = block_mask(w0, glo, ghi, tid); bl != 0u; bl &= bl - 1u) {
            uint s0 = w0 + firstbitlow(bl) * SHELL_BLOCK;
            k_mask(s0, glo, ghi, tid, EP_GROUP);
            for (uint word = 0u; word < uint(EP_GROUP) / 32u; ++word) {
                for (uint left = WaveReadLaneFirst(MD_LOAD(k_bits[word])); left != 0u; left &= left - 1u) {
                    uint si = min(s0 + 32u * word + firstbitlow(left), a.num_shells - 1u);
                    float4 sc = a.shells[si].c;
                    IsoOrbShell sh = a.orb[si];
                    float3 d[EP_VPT];
                    float  r2[EP_VPT], R[EP_VPT], R1[EP_VPT];
                    bool   any = false;
                    [ForceUnroll] for (int v = 0; v < EP_VPT; ++v) {
                        d[v] = p[v] - sc.xyz;
                        r2[v] = dot(d[v], d[v]);
                        R[v] = R1[v] = 0.0;
                        any = any || r2[v] <= sc.w;
                    }
                    if (!any) continue;                    // every AO of it below the evaluation epsilon
                    for (uint q = 0u; q < ((sh.info >> 4u) & 255u); ++q) {
                        float2 pr = sh.pr;
                        if (q > 0u) pr = a.prims[(sh.info >> 12u) + q];
                        [ForceUnroll] for (int v = 0; v < EP_VPT; ++v) {
                            float t = pr.y * exp(-pr.x * r2[v]);
                            R[v] += t;
                            R1[v] -= pr.x * t;
                        }
                    }
                    float  P[EP_VPT];
                    float3 G[EP_VPT];
                    if ((sh.info & 15u) < 2u) {
                        [ForceUnroll] for (int v = 0; v < EP_VPT; ++v) { G[v] = sh.k.yzw; P[v] = sh.k.x + dot(sh.k.yzw, d[v]); }
                    } else {
                        gto_shell_poly<IsoOrbCoeffs, EP_VPT>(sh.info & 15u, IsoOrbCoeffs(sh), d, P, G);
                    }
                    [ForceUnroll] for (int v = 0; v < EP_VPT; ++v) {
                        if (r2[v] > sc.w) continue;      // dropped, as for one vertex a thread
                        val[v] += P[v] * R[v];
                        grad[v] += G[v] * R[v] + (2.0 * P[v] * R1[v]) * d[v];
                    }
                }
            }
        }
        [ForceUnroll] for (int v = 0; v < EP_VPT; ++v) {
            if (active[v]) gv[v] = tm.w * float4(grad[v], val[v]);
            // the step of a vertex still moving (iso_newton); the last evaluation is for the normals
            if (it == iters || done[v] != 0u) continue;
            float f = sg[v] * gv[v].w - iso[v];
            float3 g = sg[v] * gv[v].xyz;
            float g2 = dot(g, g);
            if (g2 > 1.0e-30) {
                float gl = sqrt(g2);
                float sd = abs(f) / gl;
                if (sd < a.tol) {
                    done[v] = 1u;                          // converged: stays put, its values stay valid
                } else {
                    float step = f / g2;
                    float len = abs(step) * gl;
                    if (len > a.step_max) step *= a.step_max / len;
                    p[v] = p[v] - step * g;
                    if (len <= a.step_max && step_is_last(gv[v].w, gl, sd)) done[v] = 2u;
                }
            }
        }
    }
    // the normals from the last evaluation (iso_newton, mode 1)
    [ForceUnroll] for (int v = 0; v < EP_VPT; ++v) {
        if (!active[v]) continue;
        float f = sg[v] * gv[v].w - iso[v];
        float3 g = sg[v] * gv[v].xyz;
        float g2 = dot(g, g);
        float4 nrm = float4(0.0, 0.0, 0.0, 1.0e30);
        if (g2 > 1.0e-30) {
            float gl = sqrt(g2);
            nrm = float4(-g / gl, abs(f) / gl);            // f > 0 inside: outward is -grad f
        }
        a.vpos[vi[v]] = float4(p[v], sg[v]);
        a.vval[vi[v]] = gv[v];
        a.vnrm[vi[v]] = nrm;
        a.vdone[vi[v]] = done[v];
    }
}

// ------------------------------------------------------------------------------------------
// The octree's last levels, down to the bricks, for a set of one orbital: its second order Taylor model over each node,
//     psi(c + v) = psi(c) + grad psi(c) . v + 1/2 v . H(c) v + r(v),   |v_a| <= hb,
// for about what four of a brick's 72 points cost. TM_GROUP consecutive nodes (Morton order: neighbours) a group, a thread
// each, the shells found for all of them together, as for the vertices (iso_project_list_f1).
//   The remainder: a shell is P(d) sum_q c_q exp(-a_q d^2), P homogeneous of degree l with |P(d)| <= M |d|^l (M:
// IsoShell.info2.w), so its k-th derivative along v is at most l! / (l - k)! M |d|^(l - k) |v|^k (Banach); of an l of 1 they
// are P itself and P(v), which in the plane of a pi orbital are nearly nothing where M |d| is not. The exponential's are
// Hermite polynomials times it: with u = 2 a d . v and t = 2 a |v|^2, the first is -u, the second u^2 - t, the third
// 3 t u - u^3, at most u, max(t, u^2 - t), max(2 t^(3/2), u^3 - 3 t u) for the most |u| is. By Leibniz' rule the primitive's
// third is at most exp(-a d^2) D, D convex and growing in what it is made of (tm_third). On the way d + s v from the centre
// to a point of the node, |d . v| <= b / 2 a and
//     exp(-a |d + s v|^2) <= exp(-a d^2) exp(b s),  b = 2 a hb |d|_1,    D(s) <= (1 - s) D(0) + s D(1),
// and the remainder is the integral of (1 - s)^2 / 2 times both (tm_weights).
//   A primitive too steep for it is bounded by its size over the node instead (M r^l exp(-a r^2) at the r in the node where
// that is largest, as iso_octree_size's), and left out of the model; a shell of
// l > 3 has no H here, but the second derivative's remainder. Rounding is added (mag: the terms' sizes anywhere in the
// node, which covers the corners' own evaluation too), and the shells left out (block_left_out).
// ------------------------------------------------------------------------------------------

// One orbital, the levels above the model's: a shell is P(d) sum_q c_q exp(-a_q d^2) with |P(d)| <= M |d|^l, so over a node
// at most M sum_q |c_q| r^l exp(-a_q r^2) at the r where that is largest: sqrt(l / (2 a_q)), or the node's nearest or
// farthest distance if that is nearer or farther. A node as wide as the AOs vary holds both signs of nearly every AO, so
// their ranges (iso_octree_small) say little more.
[shader("compute")]
[numthreads(64, 1, 1)]
void iso_octree_size(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) {
    IsoArgs a = MD_ARGS;
    uint ni = node_index(gid);
    if (ni >= MD_SAME(min(a.count_in[0], a.cap), tid)) return;           // uniform per group
    uint4 node = a.nodes_in[ni];
    float3 lo, hi, cen;
    octree_box(node, lo, hi, cen);
    float3 hb = 0.5 * (hi - lo) * (1.0 + 8.0 * U);
    float acc = 0.0, left_out = 0.0;
    for (uint w0 = 0u; w0 < a.num_shells; w0 += WB_SHELLS) for (uint bl = block_mask(w0, lo, hi, tid, left_out); bl != 0u; bl &= bl - 1u) {
        uint s0 = w0 + firstbitlow(bl) * SHELL_BLOCK;
        uint si = min(s0 + tid, a.num_shells - 1u);
        float4 sc = a.shells[si].c;
        float3 ad = abs(cen - sc.xyz), near = max(ad - hb, float3(0.0)), far = ad + hb;
        float rlo = dot(near, near) * (1.0 - 8.0 * U), rhi = dot(far, far) * (1.0 + 8.0 * U);
        if (s0 + tid >= a.num_shells || rlo > sc.w) continue;
        IsoOrbShell sh = a.orb[si];
        uint l = sh.info & 15u;
        float sum = 0.0;
        for (uint q = 0u; q < ((sh.info >> 4u) & 255u); ++q) {
            float2 pr = sh.pr;
            if (q > 0u) pr = a.prims[(sh.info >> 12u) + q];
            float x = clamp(0.5 * float(l) / pr.x, rlo, rhi);
            float t = abs(pr.y) * exp(-pr.x * x), r = sqrt(x);
            sum += l == 0u ? t : l == 1u ? t * r : l == 2u ? t * x : l == 3u ? t * x * r : t * x * x;
        }
        acc += sum * (l == 0u ? abs(sh.k.x) : l == 1u ? sqrt(dot(sh.k.yzw, sh.k.yzw)) : asfloat(a.shells[si].info2.w));
    }
    float w = abs(a.terms[a.fields[0].term_off].w);
    float sum = group_sum(w * (acc + left_out), tid, 64u);
    if (tid != 0u) return;
    float most = sum * (1.0 + 2.0 * EXP_REL + (float(a.num_shells) + 64.0) * 2.0 * U) + a.fn_tail[0] + 1.0e-35;
    octree_keep(ni, most >= a.fields[0].iso ? node.w : 0u);
}

#define TM_GROUP 64

// D for a primitive's third derivative along v: p what P and its first three derivatives are at most, |u| and t as above,
// t3 = 2 t^(3/2)
float tm_third(float4 p, float u, float t, float t3) {
    return p.w + 3.0 * (p.z * u + p.y * max(t, u * u - t)) + p.x * max(t3, u * (u * u - 3.0 * t));
}

// What M |d|^l and its derivatives along a |v| of rho are at most, at |d| = r (M 1)
float4 tm_powers(uint l, float r, float rho) {
    float r2 = r * r, v2 = rho * rho;
    if (l < 2u) return l == 0u ? float4(1.0, 0.0, 0.0, 0.0) : float4(r, rho, 0.0, 0.0);
    if (l == 2u) return float4(r2, 2.0 * rho * r, 2.0 * v2, 0.0);
    if (l == 3u) return float4(r2 * r, 3.0 * rho * r2, 6.0 * v2 * r, 6.0 * v2 * rho);
    return float4(r2 * r2, 4.0 * rho * r2 * r, 12.0 * v2 * r2, 24.0 * v2 * rho * r);
}

// At least the integrals over s in [0, 1] of (1 - s)^3 / 2 exp(b s) and s (1 - s)^2 / 2 exp(b s), e = exp(b): for small b with
// exp(b s) <= 1 + s (e - 1), where the closed forms cancel
float2 tm_weights(float b, float e) {
    if (b < 1.0) return float2(1.0 / 8.0 + (e - 1.0) / 40.0, 1.0 / 24.0 + (e - 1.0) / 60.0);
    float j2 = (e - 1.0 - b - 0.5 * b * b) / (b * b * b);
    float j3 = 3.0 * (j2 - 1.0 / 6.0) / b;
    return float2(j3, j2 - j3);
}

[shader("compute")]
[numthreads(TM_GROUP, 1, 1)]
void iso_octree_model(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) {
    IsoArgs a = MD_ARGS;
    uint n = MD_SAME(min(a.count_in[0], a.cap), tid);
    uint i0 = node_index(gid) * uint(TM_GROUP);
    if (i0 >= n) return;                                   // uniform per group
    bool active = i0 + tid < n;
    uint ni = min(i0 + tid, n - 1u);
    uint4 node = a.nodes_in[ni];
    float3 lo, hi, cen;
    octree_box(node, lo, hi, cen);
    {
        uint lanes = WaveGetLaneCount();
        uint w = min(iso_wave_index(tid, lanes), uint(ISO_WAVES - 1));
        float3 wlo = WaveActiveMin(lo), whi = WaveActiveMax(hi);
        if (WaveIsFirstLane()) { el_lohi[2u * w] = float4(wlo, 0.0); el_lohi[2u * w + 1u] = float4(whi, 0.0); }
        GroupMemoryBarrierWithGroupSync();
        if (tid == 0u) {
            uint nw = min(iso_num_waves(TM_GROUP, lanes), uint(ISO_WAVES));
            float3 glo = el_lohi[0].xyz, ghi = el_lohi[1].xyz;
            for (uint k = 1u; k < nw; ++k) { glo = min(glo, el_lohi[2u * k].xyz); ghi = max(ghi, el_lohi[2u * k + 1u].xyz); }
            el_lohi[0] = float4(glo, 0.0);
            el_lohi[1] = float4(ghi, 0.0);
        }
        GroupMemoryBarrierWithGroupSync();
    }
    float3 glo = el_lohi[0].xyz, ghi = el_lohi[1].xyz;
    float3 hb = 0.5 * (hi - lo) * (1.0 + 8.0 * U);
    float rho2 = dot(hb, hb) * (1.0 + 4.0 * U), rho = sqrt(rho2);
    float val = 0.0, rem = 0.0, mag = 0.0, num = 0.0, left_out = 0.0;
    float3 grad = float3(0.0), hd = float3(0.0), ho = float3(0.0);      // H: xx, yy, zz and xy, xz, yz
    for (uint w0 = 0u; w0 < a.num_shells; w0 += WB_SHELLS) for (uint bl = block_mask(w0, glo, ghi, tid, left_out); bl != 0u; bl &= bl - 1u) {
        uint s0 = w0 + firstbitlow(bl) * SHELL_BLOCK;
        k_mask(s0, glo, ghi, tid, TM_GROUP);
        for (uint word = 0u; word < uint(TM_GROUP) / 32u; ++word) {
            for (uint left = WaveReadLaneFirst(MD_LOAD(k_bits[word])); left != 0u; left &= left - 1u) {
                uint si = min(s0 + 32u * word + firstbitlow(left), a.num_shells - 1u);
                float4 sc = a.shells[si].c;
                IsoOrbShell sh = a.orb[si];
                float3 d[1] = { cen - sc.xyz };
                float3 ad = abs(d[0]), near = max(ad - hb, float3(0.0)), far = ad + hb;
                float rlo = dot(near, near) * (1.0 - 8.0 * U);
                if (rlo > sc.w) continue;
                uint l = sh.info & 15u;
                float r2 = dot(d[0], d[0]), rhi = dot(far, far) * (1.0 + 8.0 * U), rf = sqrt(rhi);
                float M = l == 0u ? abs(sh.k.x) : l == 1u ? sqrt(dot(sh.k.yzw, sh.k.yzw)) * (1.0 + 8.0 * U) : asfloat(a.shells[si].info2.w);
                IsoOrbCoeffs C = IsoOrbCoeffs(sh);
                float P[1];
                float3 G[1];
                if (l < 2u) { G[0] = sh.k.yzw; P[0] = sh.k.x + dot(sh.k.yzw, d[0]); }
                else gto_shell_poly<IsoOrbCoeffs, 1>(l, C, d, P, G);
                float4 pc = M * tm_powers(l, sqrt(r2), rho), pf = M * tm_powers(l, rf, rho);    // at the centre, at the farthest
                float Mf = pf.x;
                if (l == 1u) {
                    pc.xy = float2(abs(P[0]), dot(abs(sh.k.yzw), hb));
                    pf.xy = float2(pc.x + pc.y, pc.y);
                }
                float q1 = 2.0 * dot(ad, hb) * (1.0 + 8.0 * U);
                float R = 0.0, R1 = 0.0, R2 = 0.0;
                for (uint q = 0u; q < ((sh.info >> 4u) & 255u); ++q) {
                    float2 pr = sh.pr;
                    if (q > 0u) pr = a.prims[(sh.info >> 12u) + q];
                    float t = pr.y * exp(-pr.x * r2), at = abs(t), b = pr.x * q1, t2 = 2.0 * pr.x * rho2, uf = b + t2;
                    float x = clamp(0.5 * float(l) / pr.x, rlo, rhi), rx = sqrt(x);
                    float size = M * abs(pr.y) * exp(-pr.x * x) * (l == 0u ? 1.0 : l == 1u ? rx : l == 2u ? x : l == 3u ? x * rx : x * x);
                    float eb = exp(min(b, 20.0)), rq;
                    if (l <= 3u) {
                        float2 w = tm_weights(b, eb);
                        float  t3 = 2.0 * t2 * sqrt(t2);
                        rq = at * (w.x * tm_third(pc, b, t2, t3) + w.y * tm_third(pf, uf, t2, t3));
                    } else {
                        // the integral of (1 - s) exp(b s) and the second derivative's D at the farthest point
                        float w = b < 1.0 ? 0.5 + (eb - 1.0) / 6.0 : (eb - 1.0 - b) / (b * b);
                        rq = at * w * (pf.z + 2.0 * pf.y * uf + pf.x * max(t2, uf * uf - t2));
                    }
                    if (b > 20.0 || !(rq < size)) { rq = size; t = 0.0; at = 0.0; }
                    rem += rq;
                    float g = 1.0 + float(l) + 2.0 * pr.x * rho * rf;
                    mag += size + at * Mf * g * g;
                    R  += t;
                    R1 -= pr.x * t;
                    R2 += pr.x * pr.x * t;
                }
                num += 1.0;
                val  += P[0] * R;
                grad += G[0] * R + (2.0 * P[0] * R1) * d[0];
                if (l <= 3u) {
                    float3 hp = float3(0.0), hq = float3(0.0);
                    if (l == 2u) {
                        hp = 2.0 * float3(C.at(0u), C.at(3u), C.at(5u));
                        hq = float3(C.at(1u), C.at(2u), C.at(4u));
                    } else if (l == 3u) {
                        float3 v = d[0];
                        hp = float3(dot(float3(6.0 * C.at(0u), 2.0 * C.at(1u), 2.0 * C.at(2u)), v),
                                    dot(float3(2.0 * C.at(3u), 6.0 * C.at(6u), 2.0 * C.at(7u)), v),
                                    dot(float3(2.0 * C.at(5u), 2.0 * C.at(8u), 6.0 * C.at(9u)), v));
                        hq = float3(dot(float3(2.0 * C.at(1u), 2.0 * C.at(3u), C.at(4u)), v),
                                    dot(float3(2.0 * C.at(2u), C.at(4u), 2.0 * C.at(5u)), v),
                                    dot(float3(C.at(4u), 2.0 * C.at(7u), 2.0 * C.at(8u)), v));
                    }
                    hd += hp * R + (4.0 * R1) * G[0] * d[0] + P[0] * (4.0 * R2 * d[0] * d[0] + 2.0 * R1);
                    ho += hq * R + (2.0 * R1) * (G[0].xxy * d[0].yzz + G[0].yzz * d[0].xxy) + (4.0 * P[0] * R2) * d[0].xxy * d[0].yzz;
                }
            }
        }
    }
    left_out = group_sum(left_out, tid, TM_GROUP);
    if (!active) return;
    IsoTerm tm = a.terms[a.fields[0].term_off];
    // along each axis g x + h x^2, |x| <= 1, together: its largest is at an end or, where h < 0, at its top
    hd *= 0.5 * hb * hb * tm.w;
    float3 g1 = abs(tm.w * grad) * hb, top = g1 * g1 / max(4.0 * abs(hd), float3(1.0e-35));
    float3 up = select(hd < 0.0 && g1 < -2.0 * hd, top, g1 + hd), down = select(hd > 0.0 && g1 < 2.0 * hd, top, g1 - hd);
    float w = abs(tm.w) * (dot(abs(ho), hb.xxy * hb.yzz) + rem * 1.002
            + (2.0 * EXP_REL + (num + 64.0) * 2.0 * U) * mag + left_out * (1.0 + 1.0e-3) + a.fn_tail[0] + 1.0e-35);
    float f = tm.w * val, iso = a.fields[0].iso;
    float flo = f - w - dot(down, float3(1.0)), fhi = f + w + dot(up, float3(1.0));
    uint mask = (flo <= iso && fhi >= iso ? 1u : 0u) | (flo <= -iso && fhi >= -iso ? 2u : 0u);
    octree_keep(ni, mask & node.w);
}

// ------------------------------------------------------------------------------------------
// Points: the vertex evaluators (iso_geval_*, iso_deval, iso_eval_orbital) at the caller's points
// (md_gto_iso_gpu_evaluate_launch). A point is a vertex of field pts_field that has not converged.
// ------------------------------------------------------------------------------------------

// The count points from pts as vertices: mode 1 their positions (and vdone cleared), always the field
[shader("compute")]
[numthreads(64, 1, 1)]
void iso_points_load(uint3 tid : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint i = item_1d(tid);
    if (i >= a.count) return;
    if ((a.mode & 1u) != 0u) {
        uint o = i * a.pts_stride;
        a.vpos[i] = float4(a.pts[o], a.pts[o + 1u], a.pts[o + 2u], 1.0);
        a.vdone[i] = 0u;
    }
    a.vinfo[i] = uint4(0u, 0u, a.pts_field, 0u);
}

// The values of the count points evaluated (vval: gradient xyz, value w) to pval
[shader("compute")]
[numthreads(64, 1, 1)]
void iso_points_store(uint3 tid : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint i = item_1d(tid);
    if (i >= a.count) return;
    a.pval[i] = a.vval[i].w;
}

// Sets of single-function fields (orbitals): one thread per vertex, its field's one column of C.
// The tiled GEMM above would compute every field's function at every vertex.
[shader("compute")]
[numthreads(64, 1, 1)]
void iso_eval_orbital(uint3 tid : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint v = item_1d(tid);
    if (v >= a.count || a.vdone[v] != 0u) return;
    float3 p = a.vpos[v].xyz;
    IsoField fd = a.fields[a.vinfo[v].z];
    IsoTerm tm = a.terms[fd.term_off];
    float val = 0.0;
    float3 grad = float3(0.0);
    for (uint s0 = 0u; s0 < a.num_shells; s0 += SHELL_BLOCK) {
        if (!shells_reach(s0, SHELL_BLOCK, p, p)) continue;
        uint s1 = min(s0 + SHELL_BLOCK, a.num_shells);
        for (uint s = s0; s < s1; ++s) {
            float4 c = a.shells[s].c;
            float3 d[1] = { p - c.xyz };
            float r2 = dot(d[0], d[0]);
            if (r2 > c.w) continue;
            uint4 info = a.shells[s].info;
            float R = 0.0, R1 = 0.0;
            for (uint q = 0u; q < info.z; ++q) {
                float2 pr = a.prims[info.w + q];
                float t = pr.y * exp(-pr.x * r2);
                R += t;
                R1 -= pr.x * t;
            }
            float P[1];
            float3 G[1];
            gto_shell_poly<IsoColumnCoeffs, 1>(info.x, IsoColumnCoeffs(a, a.shells[s].info2.x, tm.a), d, P, G);
            val  += P[0] * R;
            grad += G[0] * R + (2.0 * P[0] * R1) * d[0];
        }
    }
    a.vval[v] = tm.w * float4(grad, val);
}

// ------------------------------------------------------------------------------------------
// Surface Nets
// ------------------------------------------------------------------------------------------

static const int3 CUBE_CORNER[8] = { int3(0,0,0), int3(1,0,0), int3(0,1,0), int3(1,1,0),
                                     int3(0,0,1), int3(1,0,1), int3(0,1,1), int3(1,1,1) };
static const uint2 CUBE_EDGE[12] = { uint2(0,1), uint2(2,3), uint2(4,5), uint2(6,7),
                                     uint2(0,2), uint2(1,3), uint2(4,6), uint2(5,7),
                                     uint2(0,4), uint2(1,5), uint2(2,6), uint2(3,7) };

float sheet_sign(uint s) { return s == 0u ? 1.0 : -1.0; }

// Which of a brick's corners are inside each field's surface, for the group (64 threads, two corners each): 8 words a field,
// bits by point, the positive sheet's in the first four
groupshared MD_ATOMIC_UINT c_in[16 * 8];
void corners_inside(uint4 brick, uint slot, uint tid) {
    IsoArgs a = MD_ARGS;
    MD_STORE(c_in[tid], 0u);
    MD_STORE(c_in[tid + 64u], 0u);
    GroupMemoryBarrierWithGroupSync();
    for (uint f = 0u; f < a.num_fields; ++f) {
        if (((brick.w >> (2u * f)) & 3u) == 0u) continue;
        float iso = a.fields[f].iso;
        for (uint p = tid; p < 125u; p += 64u) {
            float v = a.corners[slot * 125u + p];
            uint w = min(f, 15u) * 8u + (p >> 5u);
            if (v - iso > 0.0)  MD_ATOMIC_OR(c_in[w], 1u << (p & 31u));
            if (-v - iso > 0.0) MD_ATOMIC_OR(c_in[w + 4u], 1u << (p & 31u));
        }
        slot++;
    }
    GroupMemoryBarrierWithGroupSync();
}

// Of those, a cell's for a field and sheet, in CUBE_CORNER's order: they are at 0, 1, 5, 6, 25, 26, 30, 31 from its first.
// 0 where the cell has no vertex: all of them inside or none, or not a sheet of the brick's.
uint cell_inside(uint4 brick, int3 lc, uint f, uint s) {
    if (((brick.w >> (2u * f + s)) & 1u) == 0u) return 0u;
    uint p = uint(lc.x + lc.y * 5 + lc.z * 25), w = min(f, 15u) * 8u + 4u * s + (p >> 5u), k = p & 31u;
    uint x = MD_LOAD(c_in[w]) >> k;
    if (k != 0u) x |= MD_LOAD(c_in[min(w + 1u, 127u)]) << (32u - k);
    x = (x & 3u) | ((x >> 5u) & 3u) << 2u | ((x >> 25u) & 3u) << 4u | (x >> 30u) << 6u;
    return x == 0xFFu ? 0u : x;
}

// A set of densities in the D form: positive, and falling off as exponentials
bool field_decays() { IsoArgs a = MD_ARGS; return a.num_dmat != 0u && a.comp_kind == 0u; }

// One group per brick, one thread per cell. mode 0 counts the vertices (per brick into scan, the total
// into counters[0]), mode 1 writes them at the brick's offset in scan (iso_scan of the counts): a brick's
// vertices contiguous, in the order of the bricks. cell_vert is INVALID before.
[shader("compute")]
[numthreads(64, 1, 1)]
void iso_cells(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) {
    IsoArgs a = MD_ARGS;
    uint b = node_index(gid);
    if (b >= MD_SAME(item_count(), tid)) return;                         // uniform per group
    if (MD_SAME_IF((a.mode & 1u) != 0u && a.scan[b] == a.scan[b + 1u], tid)) return;        // none: uniform
    uint4 brick = a.bricks[b];
    uint cell = tid;
    int3 lc = int3(cell & 3u, (cell >> 2) & 3u, cell >> 4);
    uint slot = a.brick_slot[b];
    corners_inside(brick, slot, tid);
    uint mine = 0u, n;
    for (uint f = 0u; f < a.num_fields; ++f) for (uint s = 0u; s < 2u; ++s) mine += cell_inside(brick, lc, f, s) != 0u ? 1u : 0u;
    uint at = iso_group_prefix_sum(mine, tid, 64u, n);
    if ((a.mode & 1u) == 0u) {
        if (tid == 0u) {
            a.scan[b] = n;
            if (n > 0u) MD_ATOMIC_ADD(MD_AT(a.counters, 0), n);
        }
        return;
    }
    if (mine == 0u) return;
    const bool decays = field_decays();
    uint vi = a.scan[b] + at;
    for (uint f = 0u; f < a.num_fields; ++f) {
        if (((brick.w >> (2u * f)) & 3u) == 0u) continue;
        float iso = a.fields[f].iso;
        uint mask[2] = { cell_inside(brick, lc, f, 0u), cell_inside(brick, lc, f, 1u) };
        if ((mask[0] | mask[1]) != 0u) {
            float cv[8];
            for (uint k = 0u; k < 8u; ++k) cv[k] = corner_value(slot, lc + CUBE_CORNER[k]);
            for (uint s = 0u; s < 2u; ++s) {
                if (mask[s] == 0u) continue;
                float sg = sheet_sign(s);
                float fv[8];
                for (uint k = 0u; k < 8u; ++k) fv[k] = sg * cv[k] - iso;
                float3 acc = float3(0.0);
                float cnt = 0.0;
                for (uint e = 0u; e < 12u; ++e) {
                    uint e0 = CUBE_EDGE[e].x, e1 = CUBE_EDGE[e].y;
                    if (((mask[s] >> e0) & 1u) == ((mask[s] >> e1) & 1u)) continue;
                    float t = fv[e0] / (fv[e0] - fv[e1]);
                    // a density falls off as an exponential: its logarithm is what is linear along the edge
                    float v0 = sg * cv[e0], v1 = sg * cv[e1];
                    if (decays && v0 > 0.0 && v1 > 0.0) {
                        float r = log(v1 / v0);
                        if (abs(r) > 1.0e-5) t = saturate(log(iso / v0) / r);
                    }
                    acc += lerp(float3(CUBE_CORNER[e0]), float3(CUBE_CORNER[e1]), t);
                    cnt += 1.0;
                }
                float3 t = acc / cnt;
                float3 gcell = float3(brick.xyz * 4u + uint3(lc));
                float3 p = a.origin_h.xyz + (gcell + t) * a.origin_h.w;
                // the trilinear interpolant's gradient there: the normal the relaxation keeps
                // the vertices tangential to before they are projected
                float3 g = float3(0.0);
                for (uint k = 0u; k < 8u; ++k) {
                    float3 c = float3(CUBE_CORNER[k]);
                    float3 w = lerp(1.0 - t, t, c);         // per axis weight of corner k
                    float3 sgn = 2.0 * c - 1.0;
                    g += fv[k] * sgn * float3(w.y * w.z, w.x * w.z, w.x * w.y);
                }
                float gl = length(g);
                if (vi < a.cap) {
                    a.vpos[vi]  = float4(p, sg);
                    a.vnrm[vi]  = float4(gl > 0.0 ? -g / gl : float3(0.0), 0.0);
                    a.vinfo[vi] = uint4(b, cell, f, s);
                    a.cell_vert[slot * 128u + s * 64u + cell] = vi;
                } else {
                    MD_ATOMIC_ADD(MD_AT(a.counters, 3), 1u);
                }
                vi++;
            }
        }
        slot++;
    }
}

// One quad per crossing lattice edge, from the four cells around it: a thread per vertex, its cell the last of the four.
[shader("compute")]
[numthreads(64, 1, 1)]
void iso_quads(uint3 tid : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint v0 = item_1d(tid);
    if (v0 >= item_count()) return;
    uint4 vi = a.vinfo[v0];
    uint b = vi.x, f = vi.z, s = vi.w;
    uint4 brick = a.bricks[b];
    uint slot = a.brick_slot[b] + field_slot(brick.w, f);
    int3 lc = int3(vi.y & 3u, (vi.y >> 2) & 3u, vi.y >> 4);
    int3 gc = int3(brick.xyz * 4u) + lc;
    float sg = sheet_sign(s), iso = a.fields[f].iso;
    float f0 = sg * corner_value(slot, lc) - iso;
    for (uint ax = 0u; ax < 3u; ++ax) {
        int3 o = int3(ax == 0u ? 1 : 0, ax == 1u ? 1 : 0, ax == 2u ? 1 : 0);
        float f1 = sg * corner_value(slot, lc + o) - iso;
        if ((f0 > 0.0) == (f1 > 0.0)) continue;
        int3 eu = o.zxy, ew = o.yzx;                       // the axes after it, in turn
        uint v1 = cell_vertex(gc - eu, f, s);
        uint v2 = cell_vertex(gc - eu - ew, f, s);
        uint v3 = cell_vertex(gc - ew, f, s);
        if (v1 == INVALID || v2 == INVALID || v3 == INVALID) { MD_ATOMIC_ADD(MD_AT(a.counters, 2), 1u); continue; }
        uint4 q = (f0 <= 0.0) ? uint4(v0, v3, v2, v1) : uint4(v0, v1, v2, v3);
        uint qi;
        MD_ATOMIC_ADD_WAS(MD_AT(a.counters, 1), 1u, qi);
        if (qi < a.cap) a.quads[qi] = q;
        else MD_ATOMIC_ADD(MD_AT(a.counters, 3), 1u);
    }
}

// ------------------------------------------------------------------------------------------
// Vertices: Newton steps from the evaluated values (vval), relaxation
// ------------------------------------------------------------------------------------------

[shader("compute")]
[numthreads(64, 1, 1)]
void iso_newton(uint3 tid : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint v = item_1d(tid);
    if (v >= a.count) return;
    bool normals = a.mode == 1u;
    if (!normals && a.vdone[v] != 0u) return;
    float4 pv = a.vpos[v];
    float4 gv = a.vval[v];
    float sg = pv.w;
    float iso = a.fields[a.vinfo[v].z].iso;
    float f = sg * gv.w - iso;
    float3 g = sg * gv.xyz;
    float g2 = dot(g, g);
    if (g2 <= 1.0e-30) {
        if (normals) a.vnrm[v] = float4(0.0, 0.0, 0.0, 1.0e30);
        return;
    }
    float gl = sqrt(g2);
    if (normals) {
        a.vnrm[v] = float4(-g / gl, abs(f) / gl);    // f > 0 inside: outward is -grad f
        return;
    }
    float s = abs(f) / gl;
    if (s < a.tol) { a.vdone[v] = 1u; return; }      // converged: stays put, its values stay valid
    float step = f / g2;
    float len = abs(step) * gl;
    if (len > a.step_max) step *= a.step_max / len;
    a.vpos[v] = float4(pv.xyz - step * g, sg);
    if (len <= a.step_max) {
        if (a.comp_kind == 0u) {
            if (step_is_last(gv.w, gl, s)) a.vdone[v] = 2u;
        } else if (0.5 * gl / max(abs(gv.w), 1.0e-30) * s * s < 0.1 * a.tol) {
            a.vdone[v] = 2u;
        }
    }
}

[shader("compute")]
[numthreads(64, 1, 1)]
void iso_relax(uint3 tid : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint v = item_1d(tid), count = item_count();
    if (v >= count) return;
    uint4 vi = a.vinfo[v];
    uint b = vi.x, f = vi.z, s = vi.w;
    uint4 brick = a.bricks[b];
    uint slot = a.brick_slot[b] + field_slot(brick.w, f);
    int3 lc = int3(vi.y & 3u, (vi.y >> 2) & 3u, vi.y >> 4);
    int3 gc = int3(brick.xyz * 4u) + lc;
    float sg = sheet_sign(s);
    float iso = a.fields[f].iso;
    float4 pv = a.vpos[v];
    float3 acc = float3(0.0);
    float cnt = 0.0;
    // face neighbours that share a mesh edge: the shared face has a crossing lattice edge
    for (uint d = 0u; d < 6u; ++d) {
        uint ax = d >> 1;
        int side = (d & 1u) != 0u ? 1 : 0;
        int3 o = int3(ax == 0u ? 1 : 0, ax == 1u ? 1 : 0, ax == 2u ? 1 : 0);
        int3 u = int3(o.y, o.z, o.x), w = int3(o.z, o.x, o.y);
        int3 base = lc + o * side;
        float f00 = sg * corner_value(slot, base) - iso;
        float f10 = sg * corner_value(slot, base + u) - iso;
        float f01 = sg * corner_value(slot, base + w) - iso;
        float f11 = sg * corner_value(slot, base + u + w) - iso;
        bool cross = ((f00 > 0.0) != (f10 > 0.0)) || ((f00 > 0.0) != (f01 > 0.0)) ||
                     ((f11 > 0.0) != (f10 > 0.0)) || ((f11 > 0.0) != (f01 > 0.0));
        if (!cross) continue;
        uint vn = cell_vertex(gc + o * (side * 2 - 1), f, s);
        float3 pn = a.vpos[min(vn, count - 1u)].xyz;        // clamped: see cell_vertex
        if (vn == INVALID || vn >= count) continue;
        acc += pn;
        cnt += 1.0;
    }
    float3 p = pv.xyz;
    if (cnt > 0.0) {
        float3 n = a.vnrm[v].xyz;
        float3 dlt = acc / cnt - p;
        p += a.lambda * (dlt - dot(dlt, n) * n);
    }
    a.vpos_out[v] = float4(p, pv.w);
}

// ------------------------------------------------------------------------------------------
// Splitting the edges the surface strays from, once: an edge is split for all its triangles or for none, so the mesh
// stays closed. An edge's id is its slot, no search: the vertices of a quad's side are in cells that share a face, and
// the higher cell's vertex owns the slot of that axis (0 - 2); a diagonal's is one of the quad's highest cell (3 - 5, by
// the axis of the lattice edge the quad is around)
// ------------------------------------------------------------------------------------------

int3 vertex_cell(uint v) {
    IsoArgs a = MD_ARGS;
    uint4 vi = a.vinfo[v];
    return int3(a.bricks[vi.x].xyz * 4u) + int3(vi.y & 3u, (vi.y >> 2) & 3u, vi.y >> 4);
}

// How far the surface lies outside the middle of an edge, from the normals at its ends (exact for a circle)
float edge_sag(uint p, uint q) {
    IsoArgs a = MD_ARGS;
    return dot(a.vpos[q].xyz - a.vpos[p].xyz, a.vnrm[q].xyz - a.vnrm[p].xyz) * 0.125;
}

// The slots of quad q's edges: xy, yz, zw, wx, and the diagonal xz
void quad_slots(uint4 q, out uint e[5]) {
    int3 c[4] = { vertex_cell(q.x), vertex_cell(q.y), vertex_cell(q.z), vertex_cell(q.w) };
    uint v[4] = { q.x, q.y, q.z, q.w };
    int3 top = max(c[0], c[2]);                 // the quad's highest cell: one of its corners
    e[4] = 0u;
    [ForceUnroll] for (int k = 0; k < 4; ++k) {
        int n = (k + 1) & 3;
        int3 d = c[n] - c[k];
        e[k] = 6u * (d.x + d.y + d.z > 0 ? v[n] : v[k]) + (d.x != 0 ? 0u : d.y != 0 ? 1u : 2u);
        if (all(c[k] == top)) e[4] = 6u * v[k];
    }
    int3 d = c[2] - c[0];
    e[4] += 3u + (d.x == 0 ? 0u : d.y == 0 ? 1u : 2u);
}

// Normals more than 120 degrees apart are of two sheets that face each other over a gap, not of one that bends: split,
// such an edge folds
void split_test(uint e, uint p, uint q) {
    IsoArgs a = MD_ARGS;
    if (!(abs(edge_sag(p, q)) > a.split_tol) || dot(a.vnrm[p].xyz, a.vnrm[q].xyz) < -0.5) return;
    MD_ATOMIC_OR(MD_AT(a.eslot, e / 6u), 1u << (e % 6u));
    a.eends[e] = uint2(min(p, q), max(p, q));   // the same from every quad of the edge
}

// Per quad: turned so that xz is the diagonal the surface strays least from, then its edges tested
[shader("compute")]
[numthreads(64, 1, 1)]
void iso_split_edges(uint3 tid : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint i = item_1d(tid);
    if (i >= min(a.counters[1], a.cap)) return;
    uint4 q = a.quads[i];
    if (abs(edge_sag(q.y, q.w)) < abs(edge_sag(q.x, q.z))) { q = q.yzwx; a.quads[i] = q; }
    uint e[5];
    quad_slots(q, e);
    split_test(e[0], q.x, q.y);
    split_test(e[1], q.y, q.z);
    split_test(e[2], q.z, q.w);
    split_test(e[3], q.w, q.x);
    split_test(e[4], q.x, q.z);
}

// The new vertex of an edge slot, INVALID where it is not split (or there is no room: the mesh is then made again)
uint split_vertex(uint e) {
    IsoArgs a = MD_ARGS;
    uint s = a.eslot[e / 6u], bit = 1u << (e % 6u);
    uint n = (s >> 6) + countbits(s & (bit - 1u));
    return (s & bit) != 0u && n < a.split_cap ? a.split_nv + n : INVALID;
}

// Per vertex: the new ones of its edge slots, each where a circle through the edge's ends has its middle. Their normals come
// with their projection
[shader("compute")]
[numthreads(64, 1, 1)]
void iso_split_vertices(uint3 tid : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint o = item_1d(tid);
    if (o >= item_count()) return;
    for (uint bits = a.eslot[o] & 63u; bits != 0u; bits &= bits - 1u) {
        uint slot = 6u * o + firstbitlow(bits), v = split_vertex(slot);
        if (v == INVALID) return;
        uint2 e = a.eends[slot];
        uint p = e.x, q = e.y;
        float3 n = normalize(a.vnrm[p].xyz + a.vnrm[q].xyz);
        a.vpos[v] = float4(0.5 * (a.vpos[p].xyz + a.vpos[q].xyz) + edge_sag(p, q) * n, a.vpos[p].w);
        a.vinfo[v] = a.vinfo[p];
    }
}

// ------------------------------------------------------------------------------------------
// Output: vertices and triangles regrouped per (field, sheet) bucket
// ------------------------------------------------------------------------------------------

// Vertex v is one: the cells' come first, those of split edges from split_nv on
bool vertex_is(uint v) {
    IsoArgs a = MD_ARGS;
    return v < min(a.counters[0], a.split_nv) || (v >= a.split_nv && v - a.split_nv < min(a.counters[11], a.split_cap));
}

uint vertex_bucket(uint v) { uint4 vi = MD_ARGS.vinfo[v]; return vi.z * 2u + vi.w; }

// The new vertices of quad q's edges (quad_slots' order), all INVALID where nothing is split; returns its triangles
uint quad_split(uint4 q, out uint m[5]) {
    [ForceUnroll] for (int k = 0; k < 5; ++k) m[k] = INVALID;
    if (MD_ARGS.split_cap == 0u) return 2u;
    uint e[5];
    quad_slots(q, e);
    uint n = 2u;
    [ForceUnroll] for (int k = 0; k < 5; ++k) {
        m[k] = split_vertex(e[k]);
        if (m[k] != INVALID) n += k == 4 ? 2u : 1u;      // the diagonal's are two triangles
    }
    return n;
}

[shader("compute")]
[numthreads(64, 1, 1)]
void iso_bucket_count(uint3 tid : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint i = item_1d(tid);
    if (vertex_is(i)) MD_ATOMIC_ADD(MD_AT(a.bucket, vertex_bucket(i)), 1u);
    if (i >= min(a.counters[1], a.cap)) return;      // the quads made (cap: their room)
    uint4 q = a.quads[i];
    uint m[5];
    MD_ATOMIC_ADD(MD_AT(a.bucket, 32u + vertex_bucket(q.x)), quad_split(q, m));
}

[shader("compute")]
[numthreads(1, 1, 1)]
void iso_bucket_scan(uint3 tid : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint ov = 0u, ot = 0u;
    for (uint k = 0u; k < 32u; ++k) {
        a.bucket[64u + k] = ov;  a.bucket[128u + k] = ov;  ov += a.bucket[k];
        a.bucket[96u + k] = ot;  a.bucket[160u + k] = ot;  ot += a.bucket[32u + k];
    }
}

[shader("compute")]
[numthreads(64, 1, 1)]
void iso_bucket_vertices(uint3 tid : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint v = item_1d(tid);
    if (!vertex_is(v)) return;
    uint nv;
    MD_ATOMIC_ADD_WAS(MD_AT(a.bucket, 128u + vertex_bucket(v)), 1u, nv);
    a.remap[v] = nv;
    a.out_pos[nv] = float4(a.vpos[v].xyz, 1.0);
    a.out_nrm[nv] = a.vnrm[v];
}

float edge_length2(uint p, uint q) {
    IsoArgs a = MD_ARGS;
    float3 d = a.vpos[p].xyz - a.vpos[q].xyz;
    return dot(d, d);
}

void triangle_out(inout uint t, uint x, uint y, uint z) {
    IsoArgs a = MD_ARGS;
    a.out_idx[3u * t] = a.remap[x];  a.out_idx[3u * t + 1u] = a.remap[y];  a.out_idx[3u * t + 2u] = a.remap[z];
    t++;
}

// Triangle v from t on, m the new vertices of its edges xy, yz, zx: one, two, three or four triangles
void triangle_split_out(inout uint t, uint3 v, uint3 m) {
    bool3 s = m != uint3(INVALID);
    uint n = uint(s.x) + uint(s.y) + uint(s.z);
    if (n == 0u) {
        triangle_out(t, v.x, v.y, v.z);
    } else if (n == 1u) {                       // turned to the split edge first
        if (s.y) { v = v.yzx; m = m.yzx; } else if (s.z) { v = v.zxy; m = m.zxy; }
        triangle_out(t, v.x, m.x, v.z);
        triangle_out(t, m.x, v.y, v.z);
    } else if (n == 2u) {                       // turned to the whole edge first: the far corner, and a quad along its shorter diagonal
        if (!s.y) { v = v.yzx; m = m.yzx; } else if (!s.z) { v = v.zxy; m = m.zxy; }
        triangle_out(t, v.z, m.z, m.y);
        bool d = edge_length2(v.x, m.y) <= edge_length2(v.y, m.z);
        triangle_out(t, v.x, v.y, d ? m.y : m.z);
        triangle_out(t, d ? v.x : v.y, m.y, m.z);
    } else {
        triangle_out(t, v.x, m.x, m.z);
        triangle_out(t, v.y, m.y, m.x);
        triangle_out(t, v.z, m.z, m.y);
        triangle_out(t, m.x, m.y, m.z);
    }
}

// Quads to triangles, written into their bucket with bucketed indices: along the diagonal iso_split_edges turned them to,
// else the shorter one
[shader("compute")]
[numthreads(64, 1, 1)]
void iso_bucket_triangles(uint3 tid : SV_DispatchThreadID) {
    IsoArgs a = MD_ARGS;
    uint i = item_1d(tid);
    if (i >= min(a.counters[1], a.cap)) return;
    uint4 q = a.quads[i];
    if (a.split_cap == 0u && edge_length2(q.y, q.w) < edge_length2(q.x, q.z)) q = q.yzwx;
    uint m[5], t;
    uint n = quad_split(q, m);
    MD_ATOMIC_ADD_WAS(MD_AT(a.bucket, 160u + vertex_bucket(q.x)), n, t);
    triangle_split_out(t, q.xyz, uint3(m[0], m[1], m[4]));
    triangle_split_out(t, q.xzw, uint3(m[4], m[2], m[3]));
}

// The D form's matrices in tiles: per matrix (gid.y) and AO mu, sum over nu of |D_mu nu| (dm_rows), and the octree's
// tails drs = |nrm_mu| times that (as the dense form's: sum over nu of |D_mu nu nrm_mu nrm_nu| / |nrm_nu|), raised
// by 1e-3 for the float sum's rounding. A tile pair (I, J), I <= J, holds rows of I, columns of J; a diagonal one
// its upper triangle. The tiles J of row and column I: every one in the table (GTO_DMAT_TABLE), the kept block pairs'
// in two levels.
[shader("compute")] [numthreads(64, 1, 1)]
void iso_dmat_rows(uint3 gid : SV_GroupID, uint tid : SV_GroupIndex) {
    IsoArgs a = MD_ARGS;
    uint i = gid.x * 64u + tid;
    uint u = gid.y;
    if (i >= a.num_ao) return;
    uint nt = a.dm_nt;
    uint ti = a.dm_tao[i];
    uint I = ti >> 4, r = ti & 15u;
    MdPtr<float> T = dmat_of(u);
    float sum = 0.0;
    const bool levels = a.dm_fmt != GTO_DMAT_TABLE;
    uint nb = levels ? (nt + 15u) >> 4 : 1u, bI = I >> 4;
    for (uint bJ = 0u; bJ < nb; ++bJ) {
      uint top = levels ? a.dm_map[min(bI, bJ) * nb + max(bI, bJ)] : 0u;
      if (top == GTO_DMAT_NONE) continue;
      for (uint J = levels ? bJ * 16u : 0u; J < (levels ? min(bJ * 16u + 16u, nt) : nt); ++J) {
        uint e = levels ? a.dm_map[top + (min(I, J) & 15u) * 16u + (max(I, J) & 15u)] : a.dm_map[min(I, J) * nt + max(I, J)];
        if (e == GTO_DMAT_NONE) continue;
        MdPtr<float> t = T + e * 256u;
        if (J > I) {
            for (uint c = 0u; c < 16u; ++c) sum += abs(t[r * 16u + c]);
        } else if (J < I) {
            for (uint c = 0u; c < 16u; ++c) sum += abs(t[c * 16u + r]);
        } else {
            for (uint c = 0u; c < 16u; ++c) sum += abs(c >= r ? t[r * 16u + c] : t[c * 16u + r]);
        }
      }
    }
    a.dm_rows[u * a.num_ao + i] = sum;
    a.drs[u * a.num_ao + i] = abs(a.ao_nrm[i]) * sum * 1.001;
}
