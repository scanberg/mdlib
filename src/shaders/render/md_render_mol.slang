// md_render_mol.slang -- kernels of md_render_mol_update (md_render_mol.c).
//
// Small molecules (solvent, ions) diffuse: clusters made of them once fall
// apart over a trajectory. So their part of the cluster order is rebuilt from
// a uniform grid when the caller asks (MD_RENDER_MOL_UPDATE_REGROUP), in O(n):
//
//     clear    the bounds and the per-cell counts
//     bounds   of the molecules' first atoms (one atomic per wave and axis),
//              each staged in mol_slot for the count
//     dims     the cell edge: about CELL_TARGET atoms per cell at the bounds'
//              mean density, at most `cells` cells (the capacity the plan
//              allocated, so the host never reads back how many there are)
//     count    each molecule's cell, and its place in it: the atomics return
//              the atoms, bonds and molecules counted before it; a group adds
//              a run of molecules with the same cell in one atomic
//     scan     exclusive, of the per-cell counts (blocks, sums, add)
//     write    each molecule's atoms, their types and its bonds into the
//              tails of the topology's arrays, at its cell's offset plus its
//              place (the bonds between the points its atoms now are), and
//              its record into the next grouping's order
//     offsets  the cells' cluster offsets; the regroups counted
//     mixed    the points of the other bonds touching small molecules
//
// And on every update, whatever else it does:
//
//     gather   the copy that is drawn: per point (cluster order), its atom's
//              position and a word (x, y, z, w), and its velocity. w is the
//              point's type, its atom's from the
//              topology's atom_type: md_render takes the radius
//              from the types' table (the topology's type_radius), so a
//              change of radii is a change of that table and nothing else.
//              With the caller's per-atom radii instead, w is the radius,
//              fetched (scattered, as the position) on every update.
//
// The small molecules are records (first atom, its bonds' place among the
// small bonds, kind, first point)
// in the last grouping's order, and every regroup pass goes over them in that
// order: after a short move the molecules of neighbouring slots are still in
// the same or neighbouring cells, so the count's atomics come in runs and the
// write's stores land near each other. Only the bounds read scattered (the
// positions are in file order). The first regroup after the plan starts from
// molecule order and scatters once. The order within a cell is the atomics',
// not reproducible.
//
// A cell is one cluster. The grid spans the bounds, so a far outlier makes
// the cells larger everywhere (still correct, only looser clusters).
//
// Layout rules of md_gpu.slang apply to Args: no 3-vectors, pointers at 8.

#include "../md_gpu.slang"

static const float CELL_TARGET = 64.0;

struct Args {
    uint* position;             // float3 per atom, `stride` bytes apart
    uint* velocity;             // packed half3 per atom, `vel_stride` bytes apart
    uint* radius_override;      // float per atom
    uint* points;               // float4 per point (x, y, z, w: the type, or a radius): the copy, unless packed
    uint* vel_out;              // uint2 per point
    uint* params;               // 16 words: ordered bounds, then the grid
    uint* mol_slot;             // uint4 per slot (a molecule, the last grouping's order): its first
                                // atom's position (bounds), then its cell and its atoms', bonds' and
                                // molecules' place in it (count)
    uint* cnt;                  // uint4 per cell, [cells + 1]: atoms, bonds, molecules
    uint* sums;                 // uint4 per scan block
    uint* types;                // uint16 per static point: its atom's particle type
    uint* type_radius;          // float per particle type (the topology's)
    uint* kinds;                // uint4 per kind of small molecule: atoms, bonds, first of each below
    uint* kind_atom;            // per atom of a kind: its atom less the molecule's first
    uint* kind_type;            // and its particle type
    uint* kind_bond_local;      // per bond of a kind: its atoms' places in the molecule, k0 | k1 << 16
    uint* run_start;            // per small molecule + 1, in cluster order: its first bond among the small bonds
    uint* recs0;                // uint4 per small molecule, in cluster order: first atom, its bonds' least
                                // id, kind (bit 31: has mixed bonds), its first point (the runs' records);
    uint* recs1;                // the regroup's output, copied back over recs0
    uint* mixed_pos;            // per mixed bond: its pair's first word in bond_pairs (an escape run's)
    uint* mixed_atoms;          // uint2 per mixed bond
    uint* atom_order;           // the topology's: the static points' atoms (the small ones' through point_atom)
    uint* mixed_point;          // per mixed molecule (a small one with mixed bonds or derived points' atoms): its first point now
    uint* atom_cluster_offset;  // the topology's: from static_atom_clusters on
    uint* bond_pairs;           // the topology's (the covalent bonds first): from static_bonds on
    uint* run_hint;             // per 64 small bonds + 1: the run of the first (md_render_runs_t)
    uint* bond_cluster_offset;  // the covalent bonds': from static_bond_clusters on
    uint* frame0;               // frames: the slots combined
    uint* frame1;
    uint* frame2;
    uint* frame3;
    uint* fpar0;                // and their parameters (see FP_*)
    uint* fpar1;
    uint* fpar2;
    uint* fpar3;
    uint* qsrc;                 // reorder, permute: the frame from; regroup: the uploaded frame
    uint* qdst;                 // the frame to
    uint* qpar;                 // regroup: the uploaded frame's parameters
    uint* src_point;            // regroup with resident frames: each small point's old point
    uint* resident;             // the resident atoms: bits, then each word's rank (has_resident)
    uint* regroups;             // the topology's: word 0 counts the regroups
    uint* bb_index;             // the backbone (the cartoon): per control point its CA's point | flags
    uint* bb_segment;           // its segment of sys->protein_backbone
    uint* bb_carbonyl;          // uint2: its C's and O's points
    uint* bb_chain;             // each piece's first control point, [bb_chains + 1]
    uint* bb_axis;              // float4 per control point: the ribbon's axis (md_render's)
    uint* bb_flip;              // per control point: the next one's axis turned against it (bit 0);
                                // then the stamp of the update that wrote them
    uint* bb_ss;                // int32 per segment: md_secondary_structure_t (has_ss)
    uint* bb_out;               // float4 per control point: the profile (md_render's)
    uint* na_index;             // the nucleic band: per control point its C4''s point | flags
    uint* na_face;              // the point it faces (UINT32_MAX for none)
    uint* na_axis;              // float4 per control point: the band's axis (md_render's)
    uint* der_offset;           // the derived points: each one's members, [der_count + 1]
    uint* der_member;           // per member its atom
    uint* der_weight;           // float per member
    uint* der_radius;           // float per derived point: its w
    uint* ord_points;           // the multiple bonds: uint2 per bond, its atoms (the doubles first; atom_point_of: their points)
    uint* ord_ref;              // uint4 per double: the atoms by its ends that give its plane
    uint* ord_side;             // float4 per double: its side (md_render's capsule side)
    uint* prt_points;           // the partners: uint2 per partner, its bond's atoms
    uint* prt_ref;              // uint2: the atoms by its ends that give its side
    uint* prt_side;             // float4: its side, w its miters (md_render's)
    uint* lip_tubes;            // the sterols' slabs: per control point its point | flags
    uint* lip_side;             // the point its axis points at (UINT32_MAX: none)
    uint* lip_axis;             // float4: its axis (md_render's)
    uint* lod_range;            // the level of detail's points: uint2 each, its static points [begin, end)
    uint  stride;
    uint  n_mol;
    uint  cells;
    uint  n_atoms;              // atoms in small molecules
    uint  static_atoms;
    uint  static_atom_clusters;
    uint  static_bonds;
    uint  static_bond_clusters;
    uint  has_bonds;
    uint  mode;                 // scan: 0 blocks, 1 the block sums, 2 add
    uint  n;                    // scan: elements
    uint  atom_count;           // the points (gather)
    uint  type_count;
    uint  vel_stride;
    uint  has_velocity;
    uint  has_radius;           // radius_override given
    uint  mixed_count;
    uint  fr_threads;           // fr_gather: the threads launched (its stride)
    uint  frame_count;          // fr_gather: 1, 2 or 4
    uint  quantized;            // regroup: positions from qsrc, not `position`
    uint  has_src;              // sol_write: record src_point
    uint  has_fvel;             // fr_gather: velocities from dw
    uint  has_resident;         // 0: every atom is resident, its place in a frame is itself
    uint  resident_words;       // words of the bits (the ranks follow them)
    float w0, w1, w2, w3;       // fr_gather: weights of the frames
    float dw0, dw1, dw2, dw3;   // and of their derivative
    uint  bb_count;             // control points
    uint  bb_chains;            // pieces
    uint  bb_history;           // bb_orient: the stamp the memory must carry to be used (0: none)
    uint  has_ss;
    float bb_coil;              // bb_profile: the scales of the shapes
    float bb_helix;
    float bb_sheet;
    uint  dbg;                  // the bench's probes: sol_write leaves out (1) atom_order, (4) the bonds
    uint  na_count;             // control points of the nucleic band
    uint  der_count;            // derived points
    uint  der_cell;             // the cell of their images: 0 none, 1 fpar0's, 2 fpar1's
    uint  ord_count;            // double bonds
    uint  prt_count;            // partners
    uint  lip_count;            // control points of the sterols' slabs
    uint  lod_count;            // the level of detail's points
    uint  vel_derive;           // sol_velocity: the velocities from the positions (velocity_dt)
    float vel_inv_dt;           // 1 / velocity_dt
    uint  vel_instance;         // the topology's instance: the stamp a last update's copy carries
    uint  packed;               // the copy packed: pk_words, pk_w, pk_box (md_render_points_t.packed), not points
    uint  static_run_count;     // static_runs
    uint  page_shift;           // the caller's arrays in pages of 1 << page_shift atoms (page_table)
    uint* static_runs;          // uint2 per run of the static points in atom order: its first atom, its first point (by atom)
    uint* page_table;           // per page: its slot in position's and velocity's pools (has_pages)
    uint  page_base;            // the page table's index of the topology's atom 0
    uint  has_pages;
    uint* pt_start;             // per small molecule + 1, in cluster order: its first point among the small ones
    uint* pt_hint;              // per 64 small points + 1: the run of the first (md_render_point_runs_t)
    uint* mix0;                 // per slot: its mixed molecule (mixed_point's index) or ~0, in the records' order
    uint* mix1;                 // ... in the regroup's (copied back with the records)
    uint* der_run_start;        // the derived points' runs (md_render_mol_topo_t): per run + 1, its first
    uint* der_run_info;         // uint4 per run: its atoms' base, the molecule, its template (bit 31: places in a mixed molecule)
    uint* der_run_hint;         // per 64 derived points + 1: the run of the first
    uint* der_template;         // uint4 per template: z its first entry (der_offset's, der_radius's)
    uint* pk_words;             // packed: per point, 10 bits an axis in its block's box (x low)
    uint* pk_w;                 // packed: per point, its w (the type, or a radius)
    uint* pk_box;               // packed: float4 per block (min corner, step); blocks of 64 of each region (pk_block)
    uint* pk_vbox;              // packed, with velocities: float4 per block, the velocities' box (vel_out: a word per point)
    uint* mol_first;            // per small molecule, ascending: its record's atom (x; not always its lowest)
    uint* slot_of_mol;          // per small molecule: its slot, its record's (sol_write moves it with the record)
    uint* pts_src;              // points_of: atoms
    uint* pts_dst;              // ... their points
    uint  mol_count;            // small molecules
    uint  pts_count;
    uint  mol_back;             // an atom's molecule: within mol_back before, mol_ahead after the last whose first is at most it
    uint  mol_ahead;
    float loc0, loc1, loc2, loc3, loc4, loc5, loc6, loc7, loc8, loc9, loc10, loc11;   // to_local: rows of M | t (has_local)
    uint  has_local;
    uint  lod_wide_first;       // the level of detail's points from it on: summed a group each (lod_points_wide) into lod_wide
    uint* lod_wide;             // float4 x, w (the radius) and float4 velocity per such point
    uint* lod_bond;             // lod_colors: per static point, half of each of its bonds summed (A)
    uint  lod_weigh;            // lod_colors: each atom's weight as what it draws: 0 alike, 1 spacefill, 2 licorice, 3 ball and stick
    float lod_stick;            // the sticks' radius
    float lod_ball;             // the balls' scale of the atoms' radii
    float _lwpad;
};
MD_SHADER_ARGS(Args);

// The caller's position and velocity in the frame they are read in (md_render_mol_atoms_t.to_local): M x + t, M v
float3 to_local_p(Args a, float3 x) {
    if (a.has_local == 0u) return x;
    return float3(a.loc0 * x.x + a.loc1 * x.y + a.loc2 * x.z + a.loc3, a.loc4 * x.x + a.loc5 * x.y + a.loc6 * x.z + a.loc7,
                  a.loc8 * x.x + a.loc9 * x.y + a.loc10 * x.z + a.loc11);
}
float3 to_local_v(Args a, float3 v) {
    if (a.has_local == 0u) return v;
    return float3(a.loc0 * v.x + a.loc1 * v.y + a.loc2 * v.z, a.loc4 * v.x + a.loc5 * v.y + a.loc6 * v.z, a.loc8 * v.x + a.loc9 * v.y + a.loc10 * v.z);
}

// params
static const uint P_MIN   = 0u;    // 3 ordered words
static const uint P_MAX   = 3u;    // 3 ordered words
static const uint P_LO    = 6u;    // 3 floats
static const uint P_INV   = 9u;    // 1 / edge
static const uint P_DIM   = 10u;   // 3 uints
static const uint P_EDGE  = 13u;
static const uint P_STAMP = 16u;   // the topology instance of the update that gathered the copy

uint grid_threads(uint n) { return 64u * min((n + 63u) / 64u, 65535u); }
uint group_start(uint3 tid, uint gi) { return tid.x - gi; }

// Floats as uints in the same order, for atomic min and max
uint  ordered(float f)  { uint b = asuint(f); return (b & 0x80000000u) != 0u ? ~b : (b | 0x80000000u); }
float unordered(uint u) { return asfloat((u & 0x80000000u) != 0u ? (u & 0x7FFFFFFFu) : ~u); }

// ---- Frames: x, y, z per point in 16 bits each, three words to two points -------
// Parameters of a frame, 32 words: origin, scale, the cell (a along x, b in
// the xy plane: ax, bx, by, cx, cy, cz) and the reciprocals of its diagonal
// (zero for an axis that is not periodic).

static const uint FP_ORIGIN   = 0u;
static const uint FP_SCALE    = 3u;
static const uint FP_CELL     = 6u;
static const uint FP_RCELL    = 12u;

float3 ld3(uint* p, uint o) { return float3(asfloat(p[o]), asfloat(p[o + 1u]), asfloat(p[o + 2u])); }

// Point i's three values: halves 3i .. 3i+2, in two words. Selects, not a
// branch: even and odd points are neighbours, so a branch split every wave
// in two (and a compiler need not turn it back into selects).
uint3 load_q(uint* q, uint i) {
    uint w = (3u * i) >> 1u;
    uint a = q[w], b = q[w + 1u];
    bool odd = (i & 1u) != 0u;
    return uint3(select(odd, a >> 16u, a & 0xFFFFu), select(odd, b & 0xFFFFu, a >> 16u), select(odd, b >> 16u, b & 0xFFFFu));
}

float3 dequant(uint* q, uint* par, uint i) {
    return ld3(par, FP_ORIGIN) + float3(load_q(q, i)) * ld3(par, FP_SCALE);
}

// Points 2j and 2j+1 (if it is one of n) as words 3j .. 3j+2
void store_pair(uint* q, uint j, uint3 a, uint3 b, bool has_b) {
    q[3u * j]      = a.x | (a.y << 16u);
    q[3u * j + 1u] = a.z | (b.x << 16u);
    if (has_b) q[3u * j + 2u] = b.y | (b.z << 16u);
}


// An atom's place in an uploaded frame: its rank among the resident atoms
uint upload_index(Args a, uint atom) {
    if (a.has_resident == 0u) return atom;
    uint w = atom >> 5u;
    return a.resident[a.resident_words + w] + countbits(a.resident[w] & ((1u << (atom & 31u)) - 1u));
}

// Atom i's place in the caller's arrays (position, velocity): i, or with pages, its page's slot's (page_base + i
// of the table's atoms). A page not present is the caller's error: slot 0's
uint atom_at(Args a, uint i) {
    if (a.has_pages == 0u) return i;
    uint g = a.page_base + i;
    uint slot = a.page_table[g >> a.page_shift];
    return slot == 0xFFFFFFFFu ? 0u : (slot << a.page_shift) | (g & ((1u << a.page_shift) - 1u));
}

// Atom i's position: from the uploaded frame (a frame's regroup), or the caller's
float3 atom_pos(Args a, uint i) {
    if (a.quantized != 0u) return dequant(a.qsrc, a.qpar, upload_index(a, i));
    uint* p = a.position + atom_at(a, i) * (a.stride >> 2);
    return to_local_p(a, float3(asfloat(p[0]), asfloat(p[1]), asfloat(p[2])));
}

// The small molecules' records: those of the last grouping (by the parity of
// the regroups so far: sol_offsets counts this one after the write), and
// those this regroup writes
uint4* recs_cur(Args a)  { return (uint4*)a.recs0; }
uint4* recs_next(Args a) { return (uint4*)a.recs1; }
static const uint REC_MIXED = 0x80000000u;

[shader("compute")]
[numthreads(64, 1, 1)]
void sol_clear(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint n = max(4u * (a.cells + 1u), 16u);
    for (uint i = tid.x; i < n; i += grid_threads(n)) {
        if (i < 4u * (a.cells + 1u)) a.cnt[i] = 0u;
        if (i < 16u) a.params[i] = i < P_MAX ? 0xFFFFFFFFu : 0u;
    }
}

// Every lane takes part in the wave operations (idle ones with the identity)
[shader("compute")]
[numthreads(64, 1, 1)]
void sol_bounds(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) {
    Args a = MD_ARGS;
    uint n = a.n_mol;
    for (uint i0 = group_start(tid, gi); i0 < n; i0 += grid_threads(n)) {
        uint j = i0 + gi;
        bool valid = j < n;
        uint3 lo = uint3(0xFFFFFFFFu), hi = uint3(0u);
        if (valid) {
            // the one read that is scattered: atoms are in file order, slots in
            // the last grouping's; the count reads it back in order
            float3 p = atom_pos(a, loadAligned<16>(recs_cur(a) + j).x);
            storeAligned<16>((uint4*)a.mol_slot + j, uint4(asuint(p), 0u));
            lo = uint3(ordered(p.x), ordered(p.y), ordered(p.z));
            hi = lo;
        }
        uint3 wlo = uint3(WaveActiveMin(lo.x), WaveActiveMin(lo.y), WaveActiveMin(lo.z));
        uint3 whi = uint3(WaveActiveMax(hi.x), WaveActiveMax(hi.y), WaveActiveMax(hi.z));
        if (WaveIsFirstLane()) {
            ((Atomic<uint>*)(a.params + P_MIN + 0u))->min(wlo.x);
            ((Atomic<uint>*)(a.params + P_MIN + 1u))->min(wlo.y);
            ((Atomic<uint>*)(a.params + P_MIN + 2u))->min(wlo.z);
            ((Atomic<uint>*)(a.params + P_MAX + 0u))->max(whi.x);
            ((Atomic<uint>*)(a.params + P_MAX + 1u))->max(whi.y);
            ((Atomic<uint>*)(a.params + P_MAX + 2u))->max(whi.z);
        }
    }
}

[shader("compute")]
[numthreads(1, 1, 1)]
void sol_dims(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    float3 lo  = float3(unordered(a.params[P_MIN]), unordered(a.params[P_MIN + 1u]), unordered(a.params[P_MIN + 2u]));
    float3 hi  = float3(unordered(a.params[P_MAX]), unordered(a.params[P_MAX + 1u]), unordered(a.params[P_MAX + 2u]));
    float3 ext = max(hi - lo, float3(1.0e-3));
    float  edge = pow(CELL_TARGET * ext.x * ext.y * ext.z / float(max(a.n_atoms, 1u)), 1.0 / 3.0);
    edge = max(edge, 1.0e-3);
    uint3 d = uint3(1u);
    for (uint it = 0u; it < 256u; ++it) {
        d = uint3(min(floor(ext / edge), float3(1.0e6))) + 1u;
        if (float(d.x) * float(d.y) * float(d.z) <= float(a.cells) && d.x * d.y * d.z <= a.cells) break;
        edge *= 1.1;
        d = uint3(1u);
    }
    a.params[P_LO + 0u] = asuint(lo.x);
    a.params[P_LO + 1u] = asuint(lo.y);
    a.params[P_LO + 2u] = asuint(lo.z);
    a.params[P_INV]     = asuint(1.0 / edge);
    a.params[P_DIM + 0u] = d.x;
    a.params[P_DIM + 1u] = d.y;
    a.params[P_DIM + 2u] = d.z;
    a.params[P_EDGE]    = asuint(edge);
}

uint cell_of(Args a, float3 p) {
    float3 lo  = float3(asfloat(a.params[P_LO]), asfloat(a.params[P_LO + 1u]), asfloat(a.params[P_LO + 2u]));
    float  inv = asfloat(a.params[P_INV]);
    uint3  d   = uint3(a.params[P_DIM], a.params[P_DIM + 1u], a.params[P_DIM + 2u]);
    float3 q   = clamp(floor((p - lo) * inv), float3(0.0), float3(d - 1u));   // NaN: max() takes the 0
    uint3  c   = uint3(q);
    return min((c.z * d.y + c.y) * d.x + c.x, a.cells - 1u);
}

// One group adds a run of equal cells with one atomic: each lane's place is
// the run's base plus its exclusive prefix within the run. Groupshared, not
// wave operations: the same on every wave size.
groupshared uint  g_key[64];
groupshared uint3 g_inc[64];
groupshared uint3 g_exc[64];
groupshared uint3 g_base[64];

// By slot, in the last grouping's order: after a short move most of a run of
// slots is still in one cell, and its molecules count with one atomic.
[shader("compute")]
[numthreads(64, 1, 1)]
void sol_count(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) {
    Args a = MD_ARGS;
    uint n = a.n_mol;
    for (uint i0 = group_start(tid, gi); i0 < n; i0 += grid_threads(n)) {
        uint j = i0 + gi;
        bool valid = j < n;
        uint key = 0xFFFFFFFFu;
        uint3 v = uint3(0u);
        if (valid) {
            uint4 st = loadAligned<16>((uint4*)a.mol_slot + j);
            key = cell_of(a, asfloat(st.xyz));
            uint4 k = loadAligned<16>((uint4*)a.kinds + (loadAligned<16>(recs_cur(a) + j).z & ~REC_MIXED));
            v = uint3(k.x, a.has_bonds != 0u ? k.y : 0u, 1u);
        }
        g_key[gi] = key;
        g_inc[gi] = v;
        GroupMemoryBarrierWithGroupSync();
        for (uint off = 1u; off < 64u; off <<= 1u) {
            uint3 x = gi >= off ? g_inc[gi - off] : uint3(0u);
            GroupMemoryBarrierWithGroupSync();
            g_inc[gi] += x;
            GroupMemoryBarrierWithGroupSync();
        }
        uint3 exc = g_inc[gi] - v;
        g_exc[gi] = exc;
        GroupMemoryBarrierWithGroupSync();
        uint h = gi;                                    // the run's first lane
        while (h > 0u && g_key[h - 1u] == key) h -= 1u;
        if (valid && h == gi) {
            uint e = gi;                                // its last
            while (e + 1u < 64u && g_key[e + 1u] == key) e += 1u;
            uint3 total = g_inc[e] - exc;
            uint3 base;
            base.x = ((Atomic<uint>*)(a.cnt + 4u * key + 0u))->add(total.x);
            base.y = total.y > 0u ? ((Atomic<uint>*)(a.cnt + 4u * key + 1u))->add(total.y) : 0u;
            base.z = ((Atomic<uint>*)(a.cnt + 4u * key + 2u))->add(total.z);
            g_base[gi] = base;
        }
        GroupMemoryBarrierWithGroupSync();
        if (valid) {
            uint3 place = g_base[h] + (exc - g_exc[h]);
            storeAligned<16>((uint4*)a.mol_slot + j, uint4(key, place));
        }
        GroupMemoryBarrierWithGroupSync();              // the arrays are free for the next run
    }
}

// ---- Exclusive scan of uint4 elements (xyz; w is left 0) ----------------------
// A block is 1024 elements: 256 threads, 4 each.

static const uint SCAN_THREADS = 256u;
static const uint SCAN_BLOCK   = 1024u;

groupshared uint4 sh_scan[256];

uint4 load4(uint* p, uint e, uint n) {
    if (e >= n) return uint4(0u);
    return uint4(p[4u * e], p[4u * e + 1u], p[4u * e + 2u], 0u);
}

void store4(uint* p, uint e, uint n, uint4 v) {
    if (e >= n) return;
    p[4u * e] = v.x; p[4u * e + 1u] = v.y; p[4u * e + 2u] = v.z; p[4u * e + 3u] = 0u;
}

// Elements [first, first + SCAN_BLOCK) of p (those below n) replaced by carry
// plus their exclusive prefix; returns the block's total. All threads call it.
uint4 scan_block(uint* p, uint first, uint n, uint t, uint4 carry) {
    uint e = first + 4u * t;
    uint4 v0 = load4(p, e, n), v1 = load4(p, e + 1u, n), v2 = load4(p, e + 2u, n), v3 = load4(p, e + 3u, n);
    uint4 s = v0 + v1 + v2 + v3;
    sh_scan[t] = s;
    GroupMemoryBarrierWithGroupSync();
    for (uint off = 1u; off < SCAN_THREADS; off <<= 1u) {
        uint4 x = t >= off ? sh_scan[t - off] : uint4(0u);
        GroupMemoryBarrierWithGroupSync();
        sh_scan[t] += x;
        GroupMemoryBarrierWithGroupSync();
    }
    uint4 excl  = carry + sh_scan[t] - s;
    uint4 total = sh_scan[SCAN_THREADS - 1u];
    GroupMemoryBarrierWithGroupSync();      // sh_scan is free for the next block
    store4(p, e, n, excl);
    store4(p, e + 1u, n, excl + v0);
    store4(p, e + 2u, n, excl + v0 + v1);
    store4(p, e + 3u, n, excl + v0 + v1 + v2);
    return total;
}

[shader("compute")]
[numthreads(256, 1, 1)]
void sol_scan(uint3 gid : SV_GroupID, uint gi : SV_GroupIndex) {
    Args a = MD_ARGS;
    if (a.mode == 0u) {             // each block on its own; its total to sums
        uint4 total = scan_block(a.cnt, gid.x * SCAN_BLOCK, a.n, gi, uint4(0u));
        if (gi == 0u) { uint* s = a.sums + 4u * gid.x; s[0] = total.x; s[1] = total.y; s[2] = total.z; s[3] = 0u; }
    } else if (a.mode == 1u) {      // one group: the block sums, block after block
        uint nb = (a.n + SCAN_BLOCK - 1u) / SCAN_BLOCK;
        uint4 carry = uint4(0u);
        for (uint first = 0u; first < nb; first += SCAN_BLOCK) carry += scan_block(a.sums, first, nb, gi, carry);
    } else {                        // the block's offset into each of its elements
        uint b = gid.x;
        if (b == 0u) return;
        uint4 off = load4(a.sums, b, b + 1u);
        for (uint k = 0u; k < 4u; ++k) {
            uint e = b * SCAN_BLOCK + 4u * gi + k;
            if (e < a.n) store4(a.cnt, e, a.n, load4(a.cnt, e, a.n) + off);
        }
    }
}

// ---- Write, offsets ---------------------------------------------------------------

// By slot, in the last grouping's order: each molecule's atoms and bonds
// at its cell's offset plus its place, and its record at its new slot. In
// the order of the last grouping the places of neighbouring slots are near
// each other (most molecules stay in or next to their cell), so the writes
// land near each other too; in file order they were scattered over the
// whole arrays (GTX 1060, 10M atoms: 29 ms; 4.2 when the order is the last
// grouping's and the molecules moved up to 12 A since).
[shader("compute")]
[numthreads(64, 1, 1)]
void sol_write(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint n = a.n_mol;
    uint4* cur = recs_cur(a);
    uint4* nxt = recs_next(a);
    for (uint j = tid.x; j < n; j += grid_threads(n)) {
        uint4 r = loadAligned<16>(cur + j);
        uint4 st = loadAligned<16>((uint4*)a.mol_slot + j);
        uint c = st.x;
        uint4 k = loadAligned<16>((uint4*)a.kinds + (r.z & ~REC_MIXED));
        uint slot = a.cnt[4u * c + 2u] + st.w;                   // its record's, its run's
        // its points and bonds at its slot (sol_run_scan makes its run's starts of them); its record with its last
        // grouping's first point, until sol_place places it
        a.pt_start[slot] = k.x;
        if (a.mix0 != nullptr) a.mix1[slot] = a.mix0[j];
        if (a.has_bonds != 0u && (a.dbg & 4u) == 0u) a.run_start[slot] = k.y;
        storeAligned<16>(nxt + slot, r);
        if (a.mol_count != 0u) {    // molecule j's slot (atom_point_of): its last slot's destination, as its record's above
            uint4 sm = loadAligned<16>((uint4*)a.mol_slot + a.slot_of_mol[j]);
            a.slot_of_mol[j] = a.cnt[4u * sm.x + 2u] + sm.w;
        }
    }
}

// ---- The runs' starts (md_render_runs_t) ------------------------------------
// The molecules' bonds in slot order (sol_write's) made their exclusive
// prefix: each run's first bond among the small bonds, in the order of its
// molecule. The cells' bond counts (sol_count's) are the same sums, so the
// bonds' clusters follow. A scan of uint elements, as sol_scan's of uint4.

groupshared uint sh_scan1[256];

uint load1(uint* p, uint e, uint n) { return e < n ? p[e] : 0u; }
void store1(uint* p, uint e, uint n, uint v) { if (e < n) p[e] = v; }

uint scan1_block(uint* p, uint first, uint n, uint t, uint carry) {
    uint e = first + 4u * t;
    uint v0 = load1(p, e, n), v1 = load1(p, e + 1u, n), v2 = load1(p, e + 2u, n), v3 = load1(p, e + 3u, n);
    uint s = v0 + v1 + v2 + v3;
    sh_scan1[t] = s;
    GroupMemoryBarrierWithGroupSync();
    for (uint off = 1u; off < SCAN_THREADS; off <<= 1u) {
        uint x = t >= off ? sh_scan1[t - off] : 0u;
        GroupMemoryBarrierWithGroupSync();
        sh_scan1[t] += x;
        GroupMemoryBarrierWithGroupSync();
    }
    uint excl  = carry + sh_scan1[t] - s;
    uint total = sh_scan1[SCAN_THREADS - 1u];
    GroupMemoryBarrierWithGroupSync();
    store1(p, e, n, excl);
    store1(p, e + 1u, n, excl + v0);
    store1(p, e + 2u, n, excl + v0 + v1);
    store1(p, e + 3u, n, excl + v0 + v1 + v2);
    return total;
}

[shader("compute")]
[numthreads(256, 1, 1)]
void sol_run_scan(uint3 gid : SV_GroupID, uint gi : SV_GroupIndex) {
    Args a = MD_ARGS;
    if (a.mode == 0u) {
        uint total = scan1_block(a.run_start, gid.x * SCAN_BLOCK, a.n, gi, 0u);
        if (gi == 0u) a.sums[gid.x] = total;
    } else if (a.mode == 1u) {
        uint nb = (a.n + SCAN_BLOCK - 1u) / SCAN_BLOCK;
        uint carry = 0u;
        for (uint first = 0u; first < nb; first += SCAN_BLOCK) carry += scan1_block(a.sums, first, nb, gi, carry);
    } else {
        uint b = gid.x;
        if (b == 0u) return;
        uint off = a.sums[b];
        for (uint k = 0u; k < 4u; ++k) {
            uint e = b * SCAN_BLOCK + 4u * gi + k;
            if (e < a.n) a.run_start[e] += off;
        }
    }
}

// Each molecule at its first point, in slot order (the records copied back,
// the starts scanned): its atoms' points, its point in the last grouping for
// each (src_point), the map of those with mixed bonds; its record's first
// point; the hints of the 64s of the small points and bonds whose first is its
[shader("compute")]
[numthreads(64, 1, 1)]
void sol_place(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint n = a.n;
    uint4* recs = recs_cur(a);
    for (uint slot = tid.x; slot < n; slot += grid_threads(n)) {
        uint4 r = loadAligned<16>(recs + slot);
        uint4 k = loadAligned<16>((uint4*)a.kinds + (r.z & ~REC_MIXED));
        uint pt = a.pt_start[slot];
        uint p0 = a.static_atoms + pt;
        if (a.has_src != 0u) {
            for (uint i = 0u; i < k.x; ++i) a.src_point[pt + i] = r.w + i;   // its point in the last grouping
        }
        recs[slot].w = p0;
        if ((r.z & REC_MIXED) != 0u) a.mixed_point[a.mix0[slot]] = p0;
        for (uint q = (pt + 63u) >> 6u; (q << 6u) < pt + k.x; ++q) a.pt_hint[q] = slot;
        if (a.has_bonds != 0u && (a.dbg & 4u) == 0u) {
            uint bt = a.run_start[slot], be = a.run_start[slot + 1u];
            for (uint q = (bt + 63u) >> 6u; (q << 6u) < be; ++q) a.run_hint[q] = slot;
        }
    }
}

// cells + 1 entries: the last is the totals (the exclusive scan's end)
[shader("compute")]
[numthreads(64, 1, 1)]
void sol_offsets(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint n = a.cells + 1u;
    for (uint c = tid.x; c < n; c += grid_threads(n)) {
        a.atom_cluster_offset[a.static_atom_clusters + c] = a.static_atoms + a.cnt[4u * c];
        if (a.has_bonds != 0u) a.bond_cluster_offset[a.static_bond_clusters + c] = a.static_bonds + a.cnt[4u * c + 1u];
    }
    if (tid.x == 0u) a.regroups[0] = a.regroups[0] + 1u;  // the records' buffers swap
}


// After a regroup: the other bonds touching small molecules, between the
// points their atoms now are
[shader("compute")]
[numthreads(64, 1, 1)]
void sol_mixed(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint n = a.mixed_count;
    for (uint i = tid.x; i < n; i += grid_threads(n)) {
        uint w = a.mixed_pos[i];                                   // its pair's first word (an escape's)
        a.bond_pairs[w]      = ref_point(a, a.mixed_atoms[2u * i]);
        a.bond_pairs[w + 1u] = ref_point(a, a.mixed_atoms[2u * i + 1u]);
    }
}


// A reference to a point that survives regroups (MIX_REF in md_render_mol.c):
// a static point, or bit 31, a mixed molecule (bits 4..30) and its place (0..3)
uint ref_point(Args a, uint r) {
    return (r & 0x80000000u) != 0u ? a.mixed_point[(r & 0x7FFFFFFFu) >> 4u] + (r & 15u) : r;
}

// Point p's atom: a static point's from atom_order; a small molecule's
// through its run (md_render_point_runs_t: its record's first atom and its
// kind's atom at its place). Not atom_order's tail: held once per kind.
uint point_atom(Args a, uint p) { uint t; return point_atom_type(a, p, t); }

// ... and its type: a static point's from atom_type (per point), a small molecule's from its kind
uint point_atom_type(Args a, uint p, out uint type) {
    if (p < a.static_atoms) {
        type = (a.types[p >> 1u] >> ((p & 1u) * 16u)) & 0xFFFFu;
        return a.atom_order[p];
    }
    uint x = p - a.static_atoms;
    uint q = x >> 6u;
    uint lo = a.pt_hint[q], hi = a.pt_hint[q + 1u];
    while (lo < hi) {
        uint mid = (lo + hi + 1u) >> 1u;
        if (a.pt_start[mid] <= x) lo = mid; else hi = mid - 1u;
    }
    uint4 r = loadAligned<16>(recs_cur(a) + lo);
    uint kz = loadAligned<16>((uint4*)a.kinds + (r.z & ~REC_MIXED)).z;
    uint e = kz + x - a.pt_start[lo];
    type = a.kind_type[e];
    return r.x + a.kind_atom[e];
}

// A point's w: its atom's type (the topology's atom_type, 16 bits an atom), or the caller's radius for its atom
uint point_w(Args a, uint atom, uint type) {
    return a.has_radius != 0u ? a.radius_override[atom] : type;
}

// A point into the copy: one aligned 16-byte store, whole, so a wave writes
// whole lines (the copy's block is 16-byte aligned). Not the store `*p`
// makes: Slang marks it Aligned 4 and NVIDIA splits it in four (with the
// radius read back from the copy to complete it, the two-frame gather was
// 6.3 ms on a GTX 1060). Not 12 bytes of 16 either: 0.7 ms slower than the
// whole store on the M4. w: the point's type (or a radius).
[ForceInline]
void store_point(uint* points, uint p, uint3 v, uint r) {
    storeAligned<16>((uint4*)points + p, uint4(v, r));
}

// ---- The copy packed (Args.packed; md_render_points_t.packed) ----------------
// A point in 32 bits, 10 an axis, in its block's box: the min corner and one
// step for the three axes, (largest extent) / 1023. The blocks: 64 points of
// one region from its start, the regions being what one pass writes: the
// atoms' points (the gathers), the derived points, the level of detail's.
// Each writer packs a block in a group of 64 lanes (put_point), its box from
// the group's min and max: nothing of the float copy is kept.

// Point p's block
uint pk_block(Args a, uint p) {
    uint s0 = a.atom_count, s1 = a.atom_count + a.der_count;
    if (p < s0) return p >> 6u;
    if (p < s1) return ((s0 + 63u) >> 6u) + ((p - s0) >> 6u);
    return ((s0 + 63u) >> 6u) + ((s1 - s0 + 63u) >> 6u) + ((p - s1) >> 6u);
}

// Point p of the copy, as last written
float3 pos(Args a, uint p) {
    if (a.packed != 0u) {
        uint   w  = a.pk_words[p];
        float4 bx = loadAligned<16>((float4*)a.pk_box + pk_block(a, p));
        return bx.xyz + float3(float(w & 1023u), float((w >> 10u) & 1023u), float((w >> 20u) & 1023u)) * bx.w;
    }
    return ld3(a.points, 4u * p);
}

// Point p's w: its type, or a radius. Packed, the level of detail's alone are
// held; an atom's from the topology (the derived points': not read)
uint pt_w(Args a, uint p) {
    if (a.packed == 0u) return a.points[4u * p + 3u];
    uint s1 = a.atom_count + a.der_count;
    if (p >= s1) return a.pk_w[p - s1];
    if (p >= a.atom_count) return 0u;
    uint type;
    uint atom = point_atom_type(a, p, type);
    return point_w(a, atom, type);
}

groupshared uint g_pk[6];

// Point p at x with w, by lane gi of a group whose 64 lanes write block blk
// of a region together (valid: the lane has a point; the group's lanes all
// call it, at least one valid). Packed: the box from the group's points, then
// each its word; else the float4 as it is.
// The box of the group's valid lanes' x (min corner, step of 10 bits over
// its largest extent), by all 64 lanes of the group together
float4 group_box(uint gi, bool valid, float3 x) {
    if (gi == 0u) { g_pk[0] = 0xFFFFFFFFu; g_pk[1] = 0xFFFFFFFFu; g_pk[2] = 0xFFFFFFFFu; g_pk[3] = 0u; g_pk[4] = 0u; g_pk[5] = 0u; }
    GroupMemoryBarrierWithGroupSync();
    uint3 lo = valid ? uint3(ordered(x.x), ordered(x.y), ordered(x.z)) : uint3(0xFFFFFFFFu);
    uint3 hi = valid ? uint3(ordered(x.x), ordered(x.y), ordered(x.z)) : uint3(0u);
    lo = uint3(WaveActiveMin(lo.x), WaveActiveMin(lo.y), WaveActiveMin(lo.z));
    hi = uint3(WaveActiveMax(hi.x), WaveActiveMax(hi.y), WaveActiveMax(hi.z));
    if (WaveIsFirstLane()) {
        uint o;
        InterlockedMin(g_pk[0], lo.x, o); InterlockedMin(g_pk[1], lo.y, o); InterlockedMin(g_pk[2], lo.z, o);
        InterlockedMax(g_pk[3], hi.x, o); InterlockedMax(g_pk[4], hi.y, o); InterlockedMax(g_pk[5], hi.z, o);
    }
    GroupMemoryBarrierWithGroupSync();
    float3 l = float3(unordered(g_pk[0]), unordered(g_pk[1]), unordered(g_pk[2]));
    float3 h = float3(unordered(g_pk[3]), unordered(g_pk[4]), unordered(g_pk[5]));
    float3 e = h - l;
    float  st = max(max(e.x, e.y), max(e.z, 1.0e-6)) / 1023.0;
    GroupMemoryBarrierWithGroupSync();               // read: the next box may reuse g_pk
    return float4(l, st);
}

uint box_word(float3 x, float4 bx) {
    uint3 q = uint3(clamp(round((x - bx.xyz) / bx.w), float3(0.0), float3(1023.0)));
    return q.x | (q.y << 10u) | (q.z << 20u);
}

float3 box_decode(uint w, float4 bx) {
    return bx.xyz + float3(float(w & 1023u), float((w >> 10u) & 1023u), float((w >> 20u) & 1023u)) * bx.w;
}

void put_point(Args a, uint gi, bool valid, uint p, float3 x, uint w, uint blk) {
    if (a.packed == 0u) {
        if (valid) store_point(a.points, p, asuint(x), w);
        return;
    }
    float4 bx = group_box(gi, valid, x);
    if (gi == 0u) storeAligned<16>((float4*)a.pk_box + blk, bx);
    if (valid) {
        a.pk_words[p] = box_word(x, bx);
        uint s1 = a.atom_count + a.der_count;
        if (p >= s1) a.pk_w[p - s1] = w;              // the level of detail's: the others' are the topology's
    }
}

uint2 half3_of(float3 v) { return uint2(md_float_to_half(v.x) | (md_float_to_half(v.y) << 16u), md_float_to_half(v.z)); }
float3 half3_to(uint2 h) { return float3(md_half_to_float(h.x & 0xFFFFu), md_half_to_float(h.x >> 16u), md_half_to_float(h.y & 0xFFFFu)); }

// Point p's velocity v, as put_point (all the group's lanes; blk its block): packed 10 bits an axis in its block's
// velocity box, else half3
void put_vel(Args a, uint gi, bool valid, uint p, float3 v, uint blk) {
    if (a.packed == 0u) {
        if (valid) storeAligned<8>((uint2*)a.vel_out + p, half3_of(v));
        return;
    }
    float4 bx = group_box(gi, valid, v);
    if (gi == 0u) storeAligned<16>((float4*)a.pk_vbox + blk, bx);
    if (valid) a.vel_out[p] = box_word(v, bx);
}

// Point p's velocity in the copy
float3 vel(Args a, uint p) {
    if (a.packed == 0u) return half3_to(loadAligned<8>((uint2*)a.vel_out + p));
    return box_decode(a.vel_out[p], loadAligned<16>((float4*)a.pk_vbox + pk_block(a, p)));
}

// The copy that is drawn: point p is atom point_atom(p). Writes in order,
// reads where the atoms are (in runs: the atoms of a residue or a molecule
// are neighbours in both orders).
[shader("compute")]
[numthreads(64, 1, 1)]
void sol_gather(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) {
    Args a = MD_ARGS;
    uint n = a.atom_count;
    for (uint i0 = group_start(tid, gi); i0 < n; i0 += grid_threads(n)) {
        uint p = i0 + gi;
        bool valid = p < n;
        float3 x = float3(0.0), v = float3(0.0);
        uint   r = 0u;
        if (valid) {
            uint type;
            uint atom = point_atom_type(a, p, type);
            uint at = atom_at(a, atom);
            uint* q = a.position + at * (a.stride >> 2u);
            x = to_local_p(a, asfloat(uint3(q[0], q[1], q[2])));
            r = point_w(a, atom, type);
            if (a.has_velocity != 0u) {
                uint* w = a.velocity + at * (a.vel_stride >> 2u);
                v = to_local_v(a, half3_to(uint2(w[0], w[1])));
            }
        }
        put_point(a, gi, valid, p, x, r, i0 >> 6u);
        if (a.has_velocity != 0u) put_vel(a, gi, valid, p, v, i0 >> 6u);
    }
}


// ---- Frames --------------------------------------------------------------------

// A frame's origin and scale, and the reference cell, in registers: read
// through pointers inside the loop they were reloaded at every point (the
// stores to the copy may alias them, as far as the compiler knows)
struct FrameP { float3 o; float3 s; };
struct CellP  { float ax; float bx; float by; float cx; float cy; float cz; float3 r; };

FrameP frame_p(uint* par) { FrameP f; f.o = ld3(par, FP_ORIGIN); f.s = ld3(par, FP_SCALE); return f; }

CellP cell_p(uint* par) {
    CellP c;
    c.ax = asfloat(par[FP_CELL]);      c.bx = asfloat(par[FP_CELL + 1u]); c.by = asfloat(par[FP_CELL + 2u]);
    c.cx = asfloat(par[FP_CELL + 3u]); c.cy = asfloat(par[FP_CELL + 4u]); c.cz = asfloat(par[FP_CELL + 5u]);
    c.r  = ld3(par, FP_RCELL);
    return c;
}

float3 deq(uint* q, FrameP f, uint i) { return f.o + float3(load_q(q, i)) * f.s; }

// d at its minimum image: c, then b, then a taken off as often as they fit
// (as GROMACS does for a triclinic cell), right while the true displacement
// is well inside the cell (between frames it is). No branch: a reciprocal is
// zero where an axis is not periodic, so its step is too. Nine values, not
// the eighteen of a cell and its inverse: on Pascal those registers pushed
// the two-frame kernel past a tier.
float3 mi(CellP c, float3 d) {
    float n2 = round(d.z * c.r.z);
    d -= n2 * float3(c.cx, c.cy, c.cz);
    float n1 = round(d.y * c.r.y);
    d.xy -= n1 * float2(c.bx, c.by);
    d.x  -= round(d.x * c.r.x) * c.ax;
    return d;
}

// An atom's point, from the topology (no map of every atom): a static atom's
// by the run of static points it is in (its point verified by atom_order), a
// small molecule's atom by its molecule (the last whose first atom is at most
// it), the molecule's record (its slot, its first point, its kind) and its
// place among the kind's atoms. 0 for an atom without a point (as md_render's
// index maps had it)
uint atom_point_of(Args a, uint atom) {
    if (a.static_run_count != 0u) {
        uint lo = 0u, hi = a.static_run_count - 1u;
        while (lo < hi) {
            uint mid = (lo + hi + 1u) >> 1u;
            if (a.static_runs[2u * mid] <= atom) lo = mid; else hi = mid - 1u;
        }
        uint a0 = a.static_runs[2u * lo];
        if (a0 <= atom) {
            uint p = a.static_runs[2u * lo + 1u] + (atom - a0);
            if (p < a.static_atoms && a.atom_order[p] == atom) return p;
        }
    }
    if (a.mol_count != 0u) {
        uint lo = 0u, hi = a.mol_count;                 // the molecules whose atom is at most it: [0, lo)
        while (lo < hi) {
            uint mid = (lo + hi) >> 1u;
            if (a.mol_first[mid] <= atom) lo = mid + 1u; else hi = mid;
        }
        int c  = int(lo) - 1;                           // the last of them (-1: none), and about it
        int m0 = max(c - int(a.mol_back), 0), m1 = min(c + int(a.mol_ahead), int(a.mol_count) - 1);
        for (int m = m0; m <= m1; ++m) {
            uint4 r = loadAligned<16>(recs_cur(a) + a.slot_of_mol[m]);
            uint4 k = loadAligned<16>((uint4*)a.kinds + (r.z & ~REC_MIXED));
            uint off = atom - r.x;                      // (wrapping, as the kinds' offsets)
            for (uint e = 0u; e < k.x; ++e)
                if (a.kind_atom[k.z + e] == off) return r.w + e;
        }
    }
    return 0u;
}

// Atoms to their points (atom_point_of): the lists md_render reads as points
[shader("compute")]
[numthreads(64, 1, 1)]
void points_of(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint n = a.pts_count;
    for (uint i = tid.x; i < n; i += grid_threads(n)) a.pts_dst[i] = atom_point_of(a, a.pts_src[i]);
}

// The velocities from the positions (md_render_mol_atoms_t.velocity_dt): each
// point's displacement since the copy the last update of this per-frame block
// gathered, at the minimum image of the cell (fpar0's words), over the time
// between; before the gather writes the copy again. A small atom this update
// regrouped finds its last point in src_point (has_src). Without a last update
// of this topology (its stamp, params[P_STAMP]): at rest.
[shader("compute")]
[numthreads(64, 1, 1)]
void sol_velocity(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) {
    Args a = MD_ARGS;
    uint n = a.atom_count;
    bool last = a.params[P_STAMP] == a.vel_instance;
    CellP c = cell_p(a.fpar0);
    for (uint i0 = group_start(tid, gi); i0 < n; i0 += grid_threads(n)) {
        uint p = i0 + gi;
        bool valid = p < n;
        float3 v = float3(0.0);
        if (last && valid) {
            uint q    = (a.has_src != 0u && p >= a.static_atoms) ? a.src_point[p - a.static_atoms] : p;
            uint atom = point_atom(a, p);
            uint* x   = a.position + atom_at(a, atom) * (a.stride >> 2u);
            float3 old = pos(a, q);
            v = mi(c, to_local_p(a, float3(asfloat(x[0]), asfloat(x[1]), asfloat(x[2]))) - old) * a.vel_inv_dt;
        }
        put_vel(a, gi, valid, p, v, i0 >> 6u);
    }
}


// The copy that is drawn, from resident frames in point order: every read in
// order, every write too (w: its atom's type, atom_type; the caller's radius instead is
// fetched by atom). A
// kernel per number of frames (COUNT a constant): each frame's parameters
// and the cell in registers for only the frames it combines.
[ForceInline]
void fr_gather_body(uint3 tid, uint gi, const uint COUNT) {
    Args a = MD_ARGS;
    uint n = a.atom_count;
    uint step = a.fr_threads;
    const bool vel_out = COUNT > 1u && a.has_fvel != 0u;
    const FrameP f0 = frame_p(a.fpar0);
    FrameP f1 = f0, f2 = f0, f3 = f0;
    CellP  cell;
    if (COUNT >= 2u) { f1 = frame_p(a.fpar1); cell = cell_p(COUNT == 4u ? a.fpar1 : a.fpar0); }
    if (COUNT == 4u) { f2 = frame_p(a.fpar2); f3 = frame_p(a.fpar3); }
    for (uint i0 = tid.x - gi; i0 < n; i0 += step) {
        uint p = i0 + gi;
        bool valid = p < n;
        uint pq = valid ? p : n - 1u;                // a lane past the end reads the last, writes nothing
        float3 xp, vel = float3(0.0);
        float3 x0 = deq(a.frame0, f0, pq);
        if (COUNT == 1u) {
            xp = x0;
        } else if (COUNT == 2u) {
            float3 x1 = x0 + mi(cell, deq(a.frame1, f1, pq) - x0);
            xp = a.w0 * x0 + a.w1 * x1;
            vel = a.dw0 * x0 + a.dw1 * x1;
        } else {
            float3 x1 = deq(a.frame1, f1, pq);
            x0 = x1 + mi(cell, x0 - x1);
            float3 x2 = x1 + mi(cell, deq(a.frame2, f2, pq) - x1);
            float3 x3 = x2 + mi(cell, deq(a.frame3, f3, pq) - x2);
            xp = a.w0 * x0 + a.w1 * x1 + a.w2 * x2 + a.w3 * x3;
            vel = a.dw0 * x0 + a.dw1 * x1 + a.dw2 * x2 + a.dw3 * x3;
        }
        uint type;
        uint atom = point_atom_type(a, pq, type);
        put_point(a, gi, valid, p, xp, point_w(a, atom, type), i0 >> 6u);
        if (vel_out) put_vel(a, gi, valid, p, vel, i0 >> 6u);
    }
}

[shader("compute")]
[numthreads(64, 1, 1)]
void fr_gather1(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) { fr_gather_body(tid, gi, 1u); }

[shader("compute")]
[numthreads(64, 1, 1)]
void fr_gather2(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) { fr_gather_body(tid, gi, 2u); }

[shader("compute")]
[numthreads(64, 1, 1)]
void fr_gather4(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) { fr_gather_body(tid, gi, 4u); }


// An uploaded frame (qsrc: the resident atoms in atom order) into its slot
// (qdst, point order).
// A thread per two points of the destination, each read from its atom: one
// gather of two words per point.
[shader("compute")]
[numthreads(64, 1, 1)]
void fr_reorder(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint n = a.atom_count, pairs = (n + 1u) >> 1u;
    for (uint j = tid.x; j < pairs; j += grid_threads(pairs)) {
        bool has_b = 2u * j + 1u < n;
        uint3 qa = load_q(a.qsrc, upload_index(a, point_atom(a, 2u * j)));
        uint3 qb = has_b ? load_q(a.qsrc, upload_index(a, point_atom(a, 2u * j + 1u))) : uint3(0u);
        store_pair(a.qdst, j, qa, qb, has_b);
    }
}

// After a regroup: a resident frame (qsrc, the old point order) into the new
// one (qdst). The static points stay; a small one was src_point[p - static].
[shader("compute")]
[numthreads(64, 1, 1)]
void fr_permute(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint n = a.atom_count, pairs = (n + 1u) >> 1u, st = a.static_atoms;
    for (uint j = tid.x; j < pairs; j += grid_threads(pairs)) {
        uint p0 = 2u * j, p1 = p0 + 1u;
        bool has_b = p1 < n;
        uint3 qa = load_q(a.qsrc, p0 < st ? p0 : a.src_point[p0 - st]);
        uint3 qb = has_b ? load_q(a.qsrc, p1 < st ? p1 : a.src_point[p1 - st]) : uint3(0u);
        store_pair(a.qdst, j, qa, qb, has_b);
    }
}


// ---- The protein backbone (the cartoon) ------------------------------------------
//
// As md_gl's cartoon (compute_spline_orient.vert, backbone.vert):
//
//     bb_support  per control point, the ribbon's axis: the binormal of the
//                 CA trace there, B = N x T with T = CA[i+1] - CA[i-1] and N =
//                 CA[i-1] - 2 CA[i] + CA[i+1] (the B-spline's first and second
//                 derivatives at the point; the ends borrow their neighbour's
//                 curvature). The CA virtual bond angle stays well below 180
//                 degrees, so N does not vanish; where B is short (|B| < 0.75
//                 A, a straight stretch) the carbonyl (O - C) across T takes
//                 over, blended in from 0.75 down to 0.25.
//     bb_orient   per piece (a thread walks it): whether each axis is turned
//                 against the one before, with hysteresis: the last update's
//                 decision stands until the angle under it passes 90 degrees
//                 by 40 (md_gl's u_flip_threshold). Then the axes written with
//                 their signs, which md_render takes as given.
//     bb_profile  per control point, (a0, a1, r0, r1) from the secondary
//                 structure (see md_render_mol_cartoon_profile).

static const uint  BB_FIRST = 0x80000000u;
static const uint  BB_LAST  = 0x40000000u;
static const uint  BB_POINT = 0x3FFFFFFFu;
static const float BB_FLIP_THRESHOLD = -0.64278760968;   // -sin(40 degrees)

float3 bb_pos(Args a, uint cp) {
    uint p = a.bb_index[cp] & BB_POINT;
    return pos(a, p);
}

float3 bb_any_perpendicular(float3 t) {
    float3 v = abs(t.x) < 0.9 ? float3(1.0, 0.0, 0.0) : float3(0.0, 1.0, 0.0);
    return normalize(cross(t, v));
}

[shader("compute")]
[numthreads(64, 1, 1)]
void bb_support(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint n = a.bb_count;
    for (uint j = tid.x; j < n; j += grid_threads(n)) {
        uint ie = a.bb_index[j];
        bool hp = (ie & BB_FIRST) == 0u, hn = (ie & BB_LAST) == 0u;
        uint jp = j, jn = j;
        if (hp) jp = j - 1u;
        if (hn) jn = j + 1u;
        // the curvature's three points: the ends borrow their neighbour's
        uint i0 = jp, i1 = j, i2 = jn;
        if (!hp) {
            i0 = j; i1 = jn; i2 = jn;
            if ((a.bb_index[jn] & BB_LAST) == 0u) i2 = jn + 1u;
        } else if (!hn) {
            i0 = jp; i1 = jp; i2 = j;
            if ((a.bb_index[jp] & BB_FIRST) == 0u) i0 = jp - 1u;
        }
        float3 T  = bb_pos(a, jn) - bb_pos(a, jp);
        float3 N  = bb_pos(a, i0) - 2.0 * bb_pos(a, i1) + bb_pos(a, i2);
        float  tt = dot(T, T);
        float3 tg = tt > 0.0 ? T * rsqrt(tt) : float3(0.0, 0.0, 1.0);
        float3 B  = cross(N, tg);
        float  lb = length(B);
        float3 s;
        if (lb >= 0.75) {
            s = B / lb;
        } else {
            uint2  co = uint2(a.bb_carbonyl[2u * j], a.bb_carbonyl[2u * j + 1u]);
            float3 oc = pos(a, co.y) - pos(a, co.x);
            oc -= tg * dot(oc, tg);
            float  o2 = dot(oc, oc);
            float3 fb = o2 > 1.0e-6 ? oc * rsqrt(o2) : bb_any_perpendicular(tg);
            if (lb <= 0.25) {
                s = fb;
            } else {
                float3 sb = B / lb;
                if (dot(fb, sb) < 0.0) fb = -fb;
                float3 m = lerp(fb, sb, smoothstep(0.25, 0.75, lb));
                s = normalize(m - tg * dot(m, tg));
            }
        }
        uint* o = a.bb_axis + 4u * j;
        o[0] = asuint(s.x); o[1] = asuint(s.y); o[2] = asuint(s.z); o[3] = 0u;
    }
}

[shader("compute")]
[numthreads(64, 1, 1)]
void bb_orient(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint n = a.bb_chains;
    // the memory is the last update's when its stamp is the one asked for
    bool history = a.bb_history != 0u && a.bb_flip[a.bb_count] == a.bb_history;
    for (uint c = tid.x; c < n; c += grid_threads(n)) {
        uint   b = a.bb_chain[c], e = a.bb_chain[c + 1u];
        float  sg = 1.0;
        float3 s  = ld3(a.bb_axis, 4u * b);
        for (uint j = b; j < e; ++j) {
            float3 sn = float3(0.0);
            bool   last = j + 1u >= e;
            if (!last) sn = ld3(a.bb_axis, 4u * (j + 1u));
            uint* o = a.bb_axis + 4u * j;
            o[0] = asuint(s.x * sg); o[1] = asuint(s.y * sg); o[2] = asuint(s.z * sg);
            if (last) break;
            float d = dot(s, sn);
            bool flip = d < 0.0;
            if (history) {
                bool  prev  = (a.bb_flip[j] & 1u) != 0u;
                float sigma = prev ? -1.0 : 1.0;
                flip = (sigma * d < BB_FLIP_THRESHOLD) ? !prev : prev;
            }
            a.bb_flip[j] = flip ? 1u : 0u;
            if (flip) sg = -sg;
            s = sn;
        }
    }
}

// A control point's structure as fractions (helix, sheet), as md_gl's
// md_gl_secondary_structure_convert: 3-10, alpha and pi helices are helix,
// sheet and bridge are sheet, the rest coil
float2 bb_fractions(Args a, uint cp) {
    if (a.has_ss == 0u) return float2(0.0);
    int ss = int(a.bb_ss[a.bb_segment[cp]]);
    if (ss >= 4 && ss <= 6) return float2(1.0, 0.0);
    if (ss == 7 || ss == 8) return float2(0.0, 1.0);
    return float2(0.0);
}

// The fractions where the parts of control points l and l + 1 meet: the
// Catmull-Rom spline of the fractions (md_gl's blend) halfway, over l - 1 ..
// l + 2 clamped to the piece. Both parts compute it alike: they meet
// without a step (and so without caps).
float2 bb_joint(Args a, uint l) {
    uint r  = l + 1u;
    uint lp = l, rn = r;
    if ((a.bb_index[l] & BB_FIRST) == 0u) lp = l - 1u;
    if ((a.bb_index[r] & BB_LAST)  == 0u) rn = r + 1u;
    float2 f = (-bb_fractions(a, lp) + 9.0 * bb_fractions(a, l) + 9.0 * bb_fractions(a, r) - bb_fractions(a, rn)) * (1.0 / 16.0);
    return saturate(f);
}

// (half width, radius) of the profile at fractions f: md_gl's stadiums,
// coil (0, 0.2), helix (1.0, 0.2), sheet (1.4, 0.1), each times its scale
float2 bb_shape(Args a, float2 f) {
    float coil = max(1.0 - f.x - f.y, 0.0);
    return coil * float2(0.0, 0.2) * a.bb_coil + f.x * float2(1.0, 0.2) * a.bb_helix + f.y * float2(1.4, 0.1) * a.bb_sheet;
}

[shader("compute")]
[numthreads(64, 1, 1)]
void bb_profile(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint n = a.bb_count;
    for (uint j = tid.x; j < n; j += grid_threads(n)) {
        uint   ie = a.bb_index[j];
        float2 f0 = bb_fractions(a, j), f1 = f0;      // the ends: the control point's own
        if ((ie & BB_FIRST) == 0u) f0 = bb_joint(a, j - 1u);
        if ((ie & BB_LAST)  == 0u) f1 = bb_joint(a, j);
        float2 s0 = bb_shape(a, f0), s1 = bb_shape(a, f1);
        uint* o = a.bb_out + 4u * j;
        o[0] = asuint(s0.x); o[1] = asuint(s1.x); o[2] = asuint(s0.y); o[3] = asuint(s1.y);
    }
}

// The nucleic band (viamd's cartoon_glyphs, after Lindow et al.): per
// control point (a C4'), the long axis of its profile across the curve and
// the way to the base, cross(T, F), F from the C4' to the point it faces (the
// glycosidic N, else the C1'). Its flat faces then face the base. F is on the
// same side all along a strand: the signs need no deciding, no memory. T: the
// chord over its neighbours (one-sided at an end), as the curve's direction
// through it (md_render makes the axis orthogonal to the curve itself).
[shader("compute")]
[numthreads(64, 1, 1)]
void na_axis(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint n = a.na_count;
    for (uint j = tid.x; j < n; j += grid_threads(n)) {
        uint ie = a.na_index[j];
        uint jp = j, jn = j;
        if ((ie & BB_FIRST) == 0u) jp = j - 1u;
        if ((ie & BB_LAST)  == 0u) jn = j + 1u;
        float3 c  = pos(a, (ie & BB_POINT));
        float3 T  = pos(a, (a.na_index[jn] & BB_POINT)) - pos(a, (a.na_index[jp] & BB_POINT));
        float  tt = dot(T, T);
        float3 tg = tt > 0.0 ? T * rsqrt(tt) : float3(0.0, 0.0, 1.0);
        uint   f  = a.na_face[j];
        float3 F  = pos(a, (f != 0xFFFFFFFFu ? f : (ie & BB_POINT))) - c;   // no face: none
        float3 s  = cross(tg, F - tg * dot(F, tg));
        float  ls = length(s);
        s = ls > 1.0e-4 ? s / ls : bb_any_perpendicular(tg);
        uint* o = a.na_axis + 4u * j;
        o[0] = asuint(s.x); o[1] = asuint(s.y); o[2] = asuint(s.z); o[3] = 0u;
    }
}

// The derived points (md_render_mol_topo_t): each the weighted sum of its
// members' points, found where they are now (ref_point: the atoms of a
// small molecule move among the points with every regroup), each at its
// image nearest the first's where the update has a cell (the reference
// frame's, der_cell). Written after the atoms' points, with the radius it
// stands for as its w; its velocity the same sum of theirs.
[shader("compute")]
[numthreads(64, 1, 1)]
void derive(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) {
    Args a = MD_ARGS;
    uint n = a.der_count;
    uint nb0 = (a.atom_count + 63u) >> 6u;          // the atoms' blocks before the derived points'
    bool hv = a.has_velocity != 0u || a.has_fvel != 0u;
    CellP cell;
    cell.ax = cell.bx = cell.by = cell.cx = cell.cy = cell.cz = 0.0;
    cell.r  = float3(0.0);                          // no cell: mi leaves d as it is
    if (a.der_cell != 0u) cell = cell_p(a.der_cell == 1u ? a.fpar0 : a.fpar1);
    for (uint i0 = group_start(tid, gi); i0 < n; i0 += grid_threads(n)) {
      uint d = i0 + gi;
      bool valid = d < n;
      float3 x = float3(0.0), dv = float3(0.0);
      uint   rad = 0u;
      if (valid) {
        // its run and its entry in the run's template
        uint lo = a.der_run_hint[d >> 6u], hi = a.der_run_hint[(d >> 6u) + 1u];
        while (lo < hi) {
            uint mid = (lo + hi + 1u) >> 1u;
            if (a.der_run_start[mid] <= d) lo = mid; else hi = mid - 1u;
        }
        uint4 info = loadAligned<16>((uint4*)a.der_run_info + lo);
        uint  e    = loadAligned<16>((uint4*)a.der_template + (info.z & 0x7FFFFFFFu)).z + d - a.der_run_start[lo];
        bool  loc  = (info.z & 0x80000000u) != 0u;      // members places in the run's molecule, else references
        uint  base = loc ? a.mixed_point[info.y] : 0u;
        uint   o0  = a.der_offset[e], o1 = a.der_offset[e + 1u];
        float3 ref = pos(a, (loc ? base + a.der_member[o0] : ref_point(a, a.der_member[o0])));
        float3 v = float3(0.0);
        for (uint o = o0; o < o1; ++o) {
            uint  p = loc ? base + a.der_member[o] : ref_point(a, a.der_member[o]);
            float w = asfloat(a.der_weight[o]);
            x += w * (ref + mi(cell, pos(a, p) - ref));
            if (hv) v += w * vel(a, p);
        }
        rad = a.der_radius[e];
        dv = v;
      }
      put_point(a, gi, valid, a.atom_count + d, x, rad, nb0 + (i0 >> 6u));
      if (hv) put_vel(a, gi, valid, a.atom_count + d, dv, nb0 + (i0 >> 6u));
    }
}

// The level of detail's points (md_render_mol_topo_t: lod_*): each the
// centroid of its run of static points, at their images nearest the first's
// where the update has a cell (as derive), with the radius of the sphere of
// their projected area as its w (below; a ball's sqrt(5/3 Rg^2 + mean r^2), r
// the points' radii, the caller's or their types'); its velocity their mean.
// Written after the derived points, every level's. A thread a point.
//
// A sphere more than RES_SPREAD times that of n points packed (their rms
// radius times the cube root of n) stands for nothing: what a file calls one
// residue or molecule is atoms far apart (two lipids of two segments made one
// by a PDB reader that ignored the segment id were a sphere of 297 A). Its w
// is 0, so it is not drawn: where its atoms hand over, a hole, not a sphere
// over what is there. The projected area's radius grows as the root of a
// rod's length, not as its length: a chain stretched out stays well inside.
static const float RES_SPREAD = 4.0;

// A point's sums over its static points (at their images nearest ref): of the offsets, their squares, their cross
// products (xy, xz, yz), the radii squared, the velocities
struct LodSums { float3 s; float3 sd; float3 so; float r2; float3 v; };

LodSums lod_sums_none() { LodSums z; z.s = z.sd = z.so = z.v = float3(0.0); z.r2 = 0.0; return z; }

void lod_add(Args a, CellP cell, bool hv, float3 ref, uint p, inout LodSums z) {
    float3 d = mi(cell, pos(a, p) - ref);
    z.s  += d;
    z.sd += d * d;
    z.so += d.xxy * d.yzz;
    uint  w = pt_w(a, p);
    float r = a.has_radius != 0u ? asfloat(w) : (w < a.type_count ? asfloat(a.type_radius[w]) : 0.0);
    z.r2 += r * r;
    if (hv) z.v += vel(a, p);
}

// Its point (xyz) and radius (w), and its velocity, from the sums over n points
float4 lod_finish(LodSums z, uint n, float3 ref, out float3 vo) {
    float  inv = 1.0 / float(max(n, 1u));
    float3 m   = z.s * inv;
    // The sphere of the projected area of the atoms' ellipsoid, the
    // atoms' radius in each axis: the ellipsoid of a uniform density with
    // the covariance C + r^2/5 has the semi-axes a_i^2 = 5 l_i, its mean
    // projection about pi sqrt((a^2b^2 + b^2c^2 + c^2a^2) / 3), from the
    // second invariant of the covariance. A ball's is 5/3 tr(C) + r^2,
    // an elongated piece's less than that, its area's.
    float3 cd  = max(z.sd * inv - m * m, float3(0.0)) + z.r2 * inv / 5.0;
    float3 co  = z.so * inv - m.xxy * m.yzz;
    float  i2  = cd.x * cd.y + cd.x * cd.z + cd.y * cd.z - dot(co, co);
    float  rad = sqrt(5.0 * sqrt(max(i2, 0.0) / 3.0));
    if (rad > RES_SPREAD * sqrt(z.r2 * inv) * pow(float(max(n, 1u)), 1.0 / 3.0)) rad = 0.0;
    vo = z.v * inv;
    return float4(ref + m, rad);
}

CellP lod_cell(Args a) {
    CellP cell;
    cell.ax = cell.bx = cell.by = cell.cx = cell.cy = cell.cz = 0.0;
    cell.r  = float3(0.0);
    if (a.der_cell != 0u) cell = cell_p(a.der_cell == 1u ? a.fpar0 : a.fpar1);
    return cell;
}

// The coarse levels' points (lod_wide_first on), whose runs are long (a level's point stands for up to 4 of the one
// before: the third level's about 300 atoms, the sixth's 20 thousand): a group each, its lanes striding over the run,
// their sums reduced, into lod_wide for lod_points to pack. A thread each, one lane walked ten thousand atoms while
// the others idled: 1.9 ms of a trajectory's frame of 6CR4 (100K atoms, M4), each template's its own serial tail.
groupshared float g_lod[64 * 13];

[shader("compute")]
[numthreads(64, 1, 1)]
void lod_points_wide(uint3 gid : SV_GroupID, uint gi : SV_GroupIndex) {
    Args a = MD_ARGS;
    uint first = a.lod_wide_first, n = a.lod_count > first ? a.lod_count - first : 0u;
    bool hv = a.has_velocity != 0u || a.has_fvel != 0u;
    CellP cell = lod_cell(a);
    for (uint j = gid.x; j < n; j += 65535u) {          // uniform over the group
        uint   k  = first + j;
        uint   p0 = a.lod_range[2u * k], p1 = a.lod_range[2u * k + 1u];
        float3 ref = pos(a, p0);
        LodSums z = lod_sums_none();
        for (uint p = p0 + gi; p < p1; p += 64u) lod_add(a, cell, hv, ref, p, z);
        uint g = 13u * gi;
        g_lod[g + 0u] = z.s.x;  g_lod[g + 1u] = z.s.y;  g_lod[g + 2u]  = z.s.z;  g_lod[g + 3u]  = z.sd.x; g_lod[g + 4u]  = z.sd.y; g_lod[g + 5u]  = z.sd.z;
        g_lod[g + 6u] = z.so.x; g_lod[g + 7u] = z.so.y; g_lod[g + 8u]  = z.so.z; g_lod[g + 9u]  = z.r2;   g_lod[g + 10u] = z.v.x;  g_lod[g + 11u] = z.v.y;
        g_lod[g + 12u] = z.v.z;
        GroupMemoryBarrierWithGroupSync();
        for (uint off = 32u; off > 0u; off >>= 1u) {
            if (gi < off) for (uint c = 0u; c < 13u; ++c) g_lod[13u * gi + c] += g_lod[13u * (gi + off) + c];
            GroupMemoryBarrierWithGroupSync();
        }
        if (gi == 0u) {
            LodSums t;
            t.s  = float3(g_lod[0], g_lod[1], g_lod[2]);  t.sd = float3(g_lod[3], g_lod[4], g_lod[5]);
            t.so = float3(g_lod[6], g_lod[7], g_lod[8]);  t.r2 = g_lod[9];  t.v = float3(g_lod[10], g_lod[11], g_lod[12]);
            float3 vo;
            float4 xr = lod_finish(t, p1 - p0, ref, vo);
            storeAligned<16>((float4*)a.lod_wide + 2u * j, xr);
            storeAligned<16>((float4*)a.lod_wide + 2u * j + 1u, float4(vo, 0.0));
        }
        GroupMemoryBarrierWithGroupSync();               // (g_lod reused by the next point)
    }
}

[shader("compute")]
[numthreads(64, 1, 1)]
void lod_points(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) {
    Args a = MD_ARGS;
    uint n = a.lod_count;
    uint nb = ((a.atom_count + 63u) >> 6u) + ((a.der_count + 63u) >> 6u);    // the blocks before the level of detail's
    bool hv = a.has_velocity != 0u || a.has_fvel != 0u;
    CellP cell = lod_cell(a);
    for (uint i0 = group_start(tid, gi); i0 < n; i0 += grid_threads(n)) {
      uint k = i0 + gi;
      bool valid = k < n;
      float3 xo = float3(0.0), vo = float3(0.0);
      uint   ro = 0u;
      if (valid && k >= a.lod_wide_first) {             // summed already, a group each (lod_points_wide)
        uint   j  = k - a.lod_wide_first;
        float4 xr = loadAligned<16>((float4*)a.lod_wide + 2u * j);
        xo = xr.xyz;
        ro = asuint(xr.w);
        vo = loadAligned<16>((float4*)a.lod_wide + 2u * j + 1u).xyz;
      } else if (valid) {
        uint   p0  = a.lod_range[2u * k], p1 = a.lod_range[2u * k + 1u];
        float3 ref = pos(a, p0);
        LodSums z = lod_sums_none();
        for (uint p = p0; p < p1; ++p) lod_add(a, cell, hv, ref, p, z);
        float4 xr = lod_finish(z, p1 - p0, ref, vo);
        xo = xr.xyz;
        ro = asuint(xr.w);
      }
      put_point(a, gi, valid, a.atom_count + a.der_count + k, xo, ro, nb + (i0 >> 6u));
      if (hv) put_vel(a, gi, valid, a.atom_count + a.der_count + k, vo, nb + (i0 >> 6u));
    }
}

// A static point's weight in its level of detail point's colour: what the representation draws of its atom, seen
// from afar (lod_weigh): spacefill its disc (r^2), licorice its half of each bond (2 R a length) and its joint, ball
// and stick its ball and its sticks' halves; all alike else (and past the static points)
float lod_weight(Args a, uint p) {
    if (a.lod_weigh == 0u || p >= a.static_atoms) return 1.0;
    uint  t  = (a.types[p >> 1u] >> ((p & 1u) * 16u)) & 0xFFFFu;
    float r  = t < a.type_count ? asfloat(a.type_radius[t]) : 0.0;
    float lb = asfloat(a.lod_bond[p]);
    const float PI = 3.14159265;
    if (a.lod_weigh == 1u) return max(r * r, 1.0e-4);
    if (a.lod_weigh == 2u) return 2.0 * a.lod_stick * lb + PI * a.lod_stick * a.lod_stick;
    float rb = max(a.lod_ball * r, a.lod_stick);
    return PI * rb * rb + 2.0 * a.lod_stick * lb;
}

// The level of detail's colours (md_render_mol_lod_colors): per point the mean of its static points' atoms'
// colours (rgb as squares, about linear light; alpha as it is) weighted as lod_weight, an RGBA8 at qdst[k], atom a's colour that of a + n
// (a template's molecule's attribute offset). The colours' array is qsrc,
// in pages when qpar is given (page_shift mode's bits; md_render_paged_t). Over lod_count points
[shader("compute")]
[numthreads(64, 1, 1)]
void lod_colors(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) {
    Args a = MD_ARGS;
    uint n = a.lod_count;
    for (uint i0 = group_start(tid, gi); i0 < n; i0 += grid_threads(n)) {
        uint k = i0 + gi;
        if (k >= n) continue;
        uint p0 = a.lod_range[2u * k], p1 = a.lod_range[2u * k + 1u];
        float4 s = float4(0.0);
        float  sw = 0.0;
        for (uint p = p0; p < p1; ++p) {
            uint at = a.atom_order[p] + a.n;
            uint ci = a.qpar != nullptr ? (a.qpar[at >> a.mode] << a.mode) | (at & ((1u << a.mode) - 1u)) : at;
            uint c  = a.qsrc[ci];
            float4 f = float4(float(c & 255u), float((c >> 8) & 255u), float((c >> 16) & 255u), float(c >> 24)) / 255.0;
            float  w = lod_weight(a, p);
            s  += w * float4(f.rgb * f.rgb, f.a);
            sw += w;
        }
        s /= max(sw, 1.0e-12);
        float4 m = float4(sqrt(s.rgb), s.a);
        uint4  q = uint4(round(saturate(m) * 255.0));
        a.qdst[k] = q.x | (q.y << 8) | (q.z << 16) | (q.w << 24);
    }
}

// The sides of the double bonds (md_render's capsule side), md_gl's
// bond_side but for the view, which md_render adds: each atom by an end
// (two by each at most) gives a line about the axis, the plane of the bond
// and the atom; the lines are averaged as lines (their doubled angles),
// weighted by sin^2 of the angle to the axis, so cis and trans substituents
// agree, an end twisted against the other moves the side smoothly, and an
// atom near the axis fades out. Two by an end count as much as the end is
// planar in this frame: fully while the bond is within 10 degrees of their
// plane, not at all past 30 (a pyramidal end gives no plane, whatever the
// order says). The side: the line of the sum, as long as the sum.
static const float ORD_MAX_D2 = 16.0;   // a surrounding atom farther than 4 A is across the cell: none

float2 ord_doubled(float3 c, float3 u, float3 v) {
    float x = dot(c, u), y = dot(c, v);
    return float2(x * x - y * y, 2.0 * x * y) / dot(c, c);
}

// An atom's position, at its point of the order just gathered
float3 atom_point_pos(Args a, uint atom) { return pos(a, atom_point_of(a, atom)); }

float2 ord_end_lines(Args a, float3 ax, float3 p, uint r0, uint r1, float3 u, float3 v) {
    float3 c0 = float3(0.0), c1 = float3(0.0);
    bool h0 = false, h1 = false;
    if (r0 != 0xFFFFFFFFu) { c0 = atom_point_pos(a, r0) - p; h0 = dot(c0, c0) < ORD_MAX_D2 && dot(c0, c0) > 0.0; }
    if (r1 != 0xFFFFFFFFu) { c1 = atom_point_pos(a, r1) - p; h1 = dot(c1, c1) < ORD_MAX_D2 && dot(c1, c1) > 0.0; }
    float2 s = float2(0.0);
    if (h0) s += ord_doubled(c0, u, v);
    if (h1) s += ord_doubled(c1, u, v);
    if (h0 && h1) {
        float3 m = cross(c0, c1);
        float  sin_out = abs(dot(ax, m)) * rsqrt(max(dot(m, m), 1.0e-20));
        s *= 1.0 - smoothstep(0.17, 0.5, sin_out);
    }
    return s;
}

[shader("compute")]
[numthreads(64, 1, 1)]
void bond_sides(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint n = a.ord_count;
    for (uint j = tid.x; j < n; j += grid_threads(n)) {
        float3 pa = atom_point_pos(a, a.ord_points[2u * j]);
        float3 pb = atom_point_pos(a, a.ord_points[2u * j + 1u]);
        float3 d  = pb - pa;
        float  dd = dot(d, d);
        float3 side = float3(0.0);
        if (dd > 0.0) {
            float3 ax = d * rsqrt(dd);
            float3 u  = bb_any_perpendicular(ax);
            float3 v  = cross(ax, u);
            uint4  r  = uint4(a.ord_ref[4u * j], a.ord_ref[4u * j + 1u], a.ord_ref[4u * j + 2u], a.ord_ref[4u * j + 3u]);
            float2 s  = ord_end_lines(a, ax, pa, r.x, r.y, u, v) + ord_end_lines(a, ax, pb, r.z, r.w, u, v);
            float  l  = length(s);
            if (l > 0.0) {      // half the angle of s, as md_render's capsule_side
                float2 h  = s.x >= 0.0 ? float2(l + s.x, s.y) : float2(s.y, l - s.x);
                float  hh = dot(h, h);
                if (hh > 0.0) side = (h.x * u + h.y * v) * (rsqrt(hh) * l);
            }
        }
        uint* o = a.ord_side + 4u * j;
        o[0] = asuint(side.x); o[1] = asuint(side.y); o[2] = asuint(side.z); o[3] = 0u;
    }
}

// The partners' sides (md_render's capsule side): md_gl's plane_side and
// inset_factor. The side in the plane of the bond and its surroundings,
// perpendicular to the bond, towards them (the normals they give summed,
// aligned; one within 6 degrees of the axis gives none; none: 0, the view's
// in md_render); w the miters of the ends, two halves: 1 / tan of half the
// angle between the bond and the surrounding atom there (where the
// partners of the neighbouring bonds at the same offset meet), 1 / tan 60
// without one.
float prt_miter(float3 u, float3 c, bool has) {
    if (!has) return 0.57735;
    float cs = clamp(dot(u, c) * rsqrt(dot(c, c)), -0.999, 0.999);
    return sqrt((1.0 + cs) / (1.0 - cs));
}

[shader("compute")]
[numthreads(64, 1, 1)]
void bond_partners(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint n = a.prt_count;
    for (uint j = tid.x; j < n; j += grid_threads(n)) {
        float3 pa = atom_point_pos(a, a.prt_points[2u * j]);
        float3 pb = atom_point_pos(a, a.prt_points[2u * j + 1u]);
        float3 d  = pb - pa;
        float  dd = dot(d, d);
        float3 side = float3(0.0);
        float2 mt = float2(0.57735);
        if (dd > 0.0) {
            float3 ax = d * rsqrt(dd);
            uint   ra = a.prt_ref[2u * j], rb = a.prt_ref[2u * j + 1u];
            float3 ca = float3(0.0), cb = float3(0.0);
            bool   ha = false, hb = false;
            if (ra != 0xFFFFFFFFu) { ca = atom_point_pos(a, ra) - pa; ha = dot(ca, ca) > 0.0 && dot(ca, ca) < ORD_MAX_D2; }
            if (rb != 0xFFFFFFFFu) { cb = atom_point_pos(a, rb) - pb; hb = dot(cb, cb) > 0.0 && dot(cb, cb) < ORD_MAX_D2; }
            float3 nv = float3(0.0);
            float  c2 = 0.0;
            if (ha) { nv = cross(ax, ca); c2 = dot(ca, ca); }
            if (hb) { float3 nb = cross(ax, cb); nv += dot(nv, nb) < 0.0 ? -nb : nb; c2 = max(c2, dot(cb, cb)); }
            if (c2 > 0.0 && dot(nv, nv) > 0.01 * c2) {
                side = normalize(cross(nv, ax));
                if ((ha && dot(side, ca) < 0.0) || (!ha && hb && dot(side, cb) < 0.0)) side = -side;
            }
            mt = float2(prt_miter(ax, ca, ha), prt_miter(-ax, cb, hb));
        }
        uint* o = a.prt_side + 4u * j;
        o[0] = asuint(side.x); o[1] = asuint(side.y); o[2] = asuint(side.z);
        o[3] = md_float_to_half(mt.x) | (md_float_to_half(mt.y) << 16u);
    }
}

// The axes of the sterols' slabs (md_render's spline axis): from each control
// point to the point its axis points at (the ring atoms on one side of its
// section), md_render making it orthogonal to the curve
[shader("compute")]
[numthreads(64, 1, 1)]
void slab_axes(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint n = a.lip_count;
    for (uint j = tid.x; j < n; j += grid_threads(n)) {
        uint   sd = a.lip_side[j];
        float3 ax = float3(0.0);
        if (sd != 0xFFFFFFFFu) ax = pos(a, sd) - pos(a, (a.lip_tubes[j] & BB_POINT));
        uint* o = a.lip_axis + 4u * j;
        o[0] = asuint(ax.x); o[1] = asuint(ax.y); o[2] = asuint(ax.z); o[3] = 0u;
    }
}
