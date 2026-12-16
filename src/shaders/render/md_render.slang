// md_render.slang -- raster stages and kernels of md_render.c.
//
// Raster writes depth and a 64-bit id per pixel; the resolve, mask and pick
// kernels intersect the winning primitive again with the very same functions
// the fragment stages used. That shared code is what a visibility buffer rests
// on: raster and resolve must agree on which primitive and where.
//
// Every struct here is mirrored in md_render.c. Layout rules of md_gpu.slang
// apply: no 3-vectors, 4-vectors at 16-byte offsets, pointers at 8.

#include "../md_gpu.slang"

// ---------------------------------------------------------------------------
// Shared data
// ---------------------------------------------------------------------------

struct Mat {                    // column-major 4x4
    float4 c0;
    float4 c1;
    float4 c2;
    float4 c3;
};

float4 mul4(Mat m, float4 v) { return m.c0 * v.x + m.c1 * v.y + m.c2 * v.z + m.c3 * v.w; }
float3 mulp(Mat m, float3 p) { return (m.c0.xyz * p.x + m.c1.xyz * p.y + m.c2.xyz * p.z + m.c3.xyz); }
float3 mulv(Mat m, float3 v) { return (m.c0.xyz * v.x + m.c1.xyz * v.y + m.c2.xyz * v.z); }

// Matrices as their four columns: the argument-layout check models vectors,
// not nested structs. M(v, name) rebuilds one.
struct ViewData {
    float4 view0, view1, view2, view3;                  // world -> view
    float4 proj0, proj1, proj2, proj3;                  // view -> clip, as rasterised (jittered)
    float4 inv_proj0, inv_proj1, inv_proj2, inv_proj3;  // of proj
    float4 inv_view0, inv_view1, inv_view2, inv_view3;  // view -> world
    float4 view_prev0, view_prev1, view_prev2, view_prev3;// of the previous raster
    float4 proj_prev0, proj_prev1, proj_prev2, proj_prev3;// of the previous raster, unjittered
    float4 proj_cur0, proj_cur1, proj_cur2, proj_cur3;  // unjittered
    float4 cv_prev0, cv_prev1, cv_prev2, cv_prev3;      // this view -> the previous raster's clip (proj_prev view_prev inv_view)
    float4 viewport;            // w, h, 1/w, 1/h
    float  dt;                  // time since the previous raster
    uint   ortho;
    uint   batch_count;
    float  near_z;              // view-space z of the near plane (negative)
    uint   hiz_w;               // its level 0 (half the target, rounded up)
    uint   hiz_h;
    uint   hiz_levels;
    uint   occlusion;           // cull against the pyramid (phase 1 of this raster built it: phase 2's tests)
    uint   compute_raster;      // rasterise small primitives in compute
    float  small_px;            // up to this many pixels across counts as small
    uint   total_clusters;      // clusters over all batches (refit)
    uint   total_cluster_work;  // clusters times instances (cluster cull)
    uint   refit_mode;          // 0 bounds and state, 1 state only
    float  jitter_px;           // how far this raster's jitter moves the image (pixels)
    uint   vis_keep;            // the visible set's hysteresis: rasters a cluster occluded stays (cull_clusters)
    float  occl_min_px;         // elements no wider are not tested for occlusion
    uint   dbg_probe;           // md_render_debug_raster_probe (1: spline and polygon fragments skip their hit; 2, 4, 8: the compute raster's)
    uint   spl_group;           // pieces per box of a spline part in the hardware raster; 0: one box the part (md_render_debug_spline_group)
    uint   spl_order;           // phase 1's spline boxes drawn nearest first in so many depth buckets (spline_bucket); 0: the cull's order
    float  spl_stride_px;       // splines subsampled where their control points are under this many pixels apart (0: off; spl_kept)
    float  jitter_x, jitter_y;  // the jitter itself: pixels move by (jitter_x, jitter_y), y down (small_prepare)
    uint   total_roots;         // the batches' roots, one per set (refit_roots)
    uint   total_inst_work;     // the batches' instances, each a root's (cull_roots)
    uint   root_cull;           // phase 2's clusters those of the instances seen (cull_roots' records)
    uint   root_rec_cap;        // the records' room
    uint*  root_mem;            // per instance its root's word (fate bits 0..1, age 4..7); cull_roots' slots' prefixes and
                                // instances; the clusters' records; per copy its word, prefixes, records (root_parts)
    uint   inst_words;          // instances rounded up to 4
    uint   slot_cap;            // cull_roots' slots: 64 a record of cull_copies'
    uint   copy_off;            // where the copies' words start
    uint   copy_rec_cap;        // cull_copies' records' room
    uint   total_copy_work;     // the batches' copies (one without), each tested whole first (cull_copies)
    uint   total_mol_work;      // the batches' instances of a copy, 64 a group of a batch's (bound_copies)
    uint*  igrid;               // the instances' grid (inst_grid): counts then offsets, scan sums, keys, ranks, the order,
                                // each instance's group, the batches' bounds (ig_*)
    uint   igrid_cells;         // the grouped batches' cells, all
    uint   igrid_blocks;        // ... in scan blocks of 1024
    float  msh_px;              // meshlets up to this many pixels across go to the compute raster (raster_meshlets); 0: none
    uint   msh_pad0, msh_pad1, msh_pad2;
};

Mat mat_of(float4 a, float4 b, float4 c, float4 d) { Mat m; m.c0 = a; m.c1 = b; m.c2 = c; m.c3 = d; return m; }
#define M(v, n) mat_of(v.n##0, v.n##1, v.n##2, v.n##3)

// Batch.flags
static const uint F_INDEX        = 1u << 0;
static const uint F_VELOCITY     = 1u << 1;
static const uint F_RADIUS       = 1u << 2;
static const uint F_ATTR_INDEX   = 1u << 3;
static const uint KIND_ATTR_OFFSET = 0x80000000u;   // in the record's kind word: the instances have attribute offsets
static const uint KIND_COORD_SETS  = 0x40000000u;   // ... the instances read coordinate sets of their own (coord_set)
static const uint KIND_ATTR_PAGES  = 0x20000000u;   // ... the attributes are in pages (attr_pages; Batch.ao_ bit 0)
static const uint KIND_COPIES      = 0x10000000u;   // ... drawn in copies (copies; Batch.ao_ bit 1)
static const uint KIND_FLAGS       = 0xF0000000u;

// Specialization constants (md_render.c, spec_t: one word each, in this order)
// Batches with per instance attributes (attr_offset) are drawn: their path in. md_render makes a set of its programs
// with and one without, and draws a frame of none with the one without (programs_use): there the path, never taken,
// cost licorice on H1N1 1.2 to 1.7%
[SpecializationConstant] const uint ATTR_OFFSETS = 0;     // bit 0: attribute offsets and coordinate sets; bit 1: copies
static const uint F_VISIBLE0     = 1u << 4;
static const uint F_VISIBLE1     = 1u << 5;
static const uint F_MARKS        = 1u << 6;
static const uint F_INDEX_MAP    = 1u << 7;
static const uint F_ID           = 1u << 8;
static const uint F_RADIUS_SCALE = 1u << 9;
static const uint F_COLOR        = 1u << 10;
static const uint F_PALETTE_IDX  = 1u << 11;
static const uint F_CLUSTERS     = 1u << 12;  // explicit cluster offsets
static const uint F_SHARED       = 1u << 13;  // bounds shared with an earlier batch: no refit
static const uint F_RADIUS_TABLE = 1u << 14;  // `radius` holds a type per point (low 16 bits; high: flags)
static const uint F_FADE_OUT     = 1u << 15;  // fades out across a far band: fade_out_a, fade_out_b
static const uint F_FADE_IN      = 1u << 16;  // fades in across a near band: fade_in_a, fade_in_b
static const uint F_FADE_SHRINK  = 1u << 17;  // ... its sizes scaled
static const uint F_FADE_THIN    = 1u << 18;  // ... its elements dropped one by one
static const uint F_FADE         = F_FADE_OUT | F_FADE_IN;
static const uint F_SPL_AXIS     = 1u << 19;  // SPLINES: spl_axis
static const uint F_TRI_NORMAL   = 1u << 19;  // TRIANGLES: tri_normal (the spline bit, of another kind)
static const uint F_SPL_INDEX    = 1u << 19;  // SPHERES: index a SPLINES batch's, its flags masked (the spline bit, of another kind)
static const uint F_SPL_PROFILE  = 1u << 20;  // SPLINES: spl_profile
static const uint F_INDEX16      = 1u << 20;  // CAPSULES: a compact index (index_base; the spline bit, of another kind)
static const uint F_MESHLETS     = 1u << 20;  // TRIANGLES: meshlets (msh*; the spline bit, of another kind)
static const uint F_SPL_THROUGH  = 1u << 21;  // SPLINES: through their control points (spline_controls)
static const uint F_TRI_OCT      = 1u << 21;  // TRIANGLES: normals octahedral, a uint each (md_render_pack_normal)
static const uint F_DASHED       = 1u << 22;  // CAPSULES: dashed (dash_hit)
static const uint F_DISPLACED    = 1u << 23;  // CAPSULES: moved off their points (capsule_side)
static const uint F_SIDE         = 1u << 24;  // ... along cap_side
static const uint F_PT_COLOR     = 1u << 24;  // SPHERES: a colour per point, cap_side's words (points.point_color)
static const uint F_CIRCLE       = 1u << 25;  // POLYGONS: the circle inside each (poly_inset, poly_dashes)
static const uint F_PERIODIC     = 1u << 25;  // CAPSULES: in a periodic cell (cap_cell), half cap_half drawn (the circle bit, of another kind)
static const uint F_FADE_KEY     = 1u << 26;  // SPHERES, CAPSULES: each point's fade by the point fade_key gives
static const uint F_ID_VISIBLE0  = 1u << 27;  // SPHERES, CAPSULES, POLYGONS: visible by their ids (id_visible0, 1)
static const uint F_ID_VISIBLE1  = 1u << 28;
static const uint F_SHAPED       = 1u << 29;  // CAPSULES: flat, tapered or in pixels (capsule_shape)
static const uint F_FLAT         = 1u << 30;  // ... flat ends (capped_cone_hit)
static const uint F_RADIUS_PX    = 1u << 31;  // ... radius cap_px pixels at each end

// md_render_kind_t
static const uint KIND_SPHERES  = 1u;
static const uint KIND_CAPSULES = 2u;
static const uint KIND_POLYGONS = 3u;
static const uint KIND_SPLINES  = 4u;
static const uint KIND_EXTERNAL = 5u;
static const uint KIND_TRIANGLES = 6u;

// md_render_color_mode_t
static const uint COLOR_POINTS  = 0u;
static const uint COLOR_UNIFORM = 1u;
static const uint COLOR_PALETTE = 2u;
static const uint COLOR_VALUES  = 3u;  // TRIANGLES: a value per point through a map (tri_value, tri_vmap)

// A set of point runs (md_render_point_runs_t)
struct PointRuns {
    uint    first;              // points from this one on, to end, are of runs
    uint    count;              // ... of this many; 0: none
    uint*   record;             // uint4 per run: x its first attribute, z its template (bits 0..30)
    uint*   start;              // per run + 1: its first point less first
    uint*   hint;               // per 64 points + 1: the run of point 64 q
    uint*   templates;          // uint4 per template: z its first entry
    uint*   attrs;              // per entry: its attribute less the run's first
    uint*   types;              // per entry: its type (has_types)
    uint    has_types;
    uint    end;
};

struct BatchData {
    uint    kind;
    uint    count;
    uint    instance_count;
    uint    flags;

    uint    stride;             // in bytes
    uint    vel_stride;
    uint    attr_count;
    uint    color_mode;

    uint*   position;
    uint*   velocity;
    float*  radius;
    uint*   attr_index;
    uint*   color;
    uint*   palette_index;      // uint16 per attribute, two per word
    uint*   palette;
    uint*   visible0;
    uint*   visible1;
    uint*   marks;              // uint8 per attribute: states (bits 0, 1), tag (2..4)
    uint*   index_map;          // F_INDEX_MAP: per value of the index, the point it stands for
    uint*   index;
    uint*   id;
    float*  radius_scale;
    float4* transforms;         // 4 columns per instance
    float4* transforms_prev;

    float   s0;                 // SPHERES: radius_scale  CAPSULES: radius
    float   s1;                 // SPHERES: radius_add
    uint    uniform_color;
    uint    palette_count;

    float4  tint;

    float   sharpness;
    float   desaturate;
    uint    work_offset;        // first work item (element x instance) of the state cull
    uint    rad_stride;         // in bytes

    // Clusters: the unit of the first level of the cull. Cluster c holds the
    // elements cluster_offset[c] .. cluster_offset[c + 1], or 64c .. 64c + 64
    // without explicit offsets. Bounds are in the batch's own space, of the
    // element centres (spheres) or ends (capsules); each batch pads them by
    // its own style at cull time, so batches over the same points share them.
    uint*   cluster_offset;
    float4* bounds;             // [2 per cluster]: min.xyz, max radius factor; max.xyz, unused
    uint*   cstate;             // [2 per cluster]: OR of the state bits of its elements, visible elements
    float*  radius_table;       // F_RADIUS_TABLE: float per type
    uint    cluster_count;
    uint    cluster_work_offset;// first cluster work item (cluster x instance)
    uint    cluster_base;       // first cluster over all batches (refit)
    uint    radius_table_count;

    // The fade bands for this camera (md_render.c, fade_bands): how far
    // through a band an element at view-space depth d is, saturate(a d + b)
    float   fade_out_a;
    float   fade_out_b;
    float   fade_in_a;
    float   fade_in_b;

    float4* spl_axis;           // SPLINES: per control point, the profile's long axis (xyz)
    float4* spl_profile;        // SPLINES: per control point, its part's half widths and radii at its start and end
    uint    poly_n;             // POLYGONS: corners of each
    float   dash;               // CAPSULES dashed (F_DASHED): dash and gap lengths,
    float   gap;
    float   end_scale;          // the spheres at the ends they run between
    float   end_add;
    float   cap_offset;         // CAPSULES displaced (F_DISPLACED): by this many radii
    float4* cap_side;           // along this side (F_SIDE), float4 per capsule
    float   poly_inset;         // POLYGONS circles (F_CIRCLE): the centre line's inset from the edges
    uint    poly_dashes;        // the dashes over each edge (0: solid)
    float   cap_trim;           // CAPSULES displaced: their ends pulled in by this of their length
    float   spl_scale;          // SPLINES: the profile's a and r times this
    uint*   fade_key;           // F_FADE_KEY: per point, the point that stands for it in the fade
    uint*   id_visible0;        // F_ID_VISIBLE0, 1: bitsets over the elements' ids, ANDed
    uint*   id_visible1;
    float   cap_end;            // CAPSULES shaped (F_SHAPED): the radius at the second point (as s0 at the first)
    float   cap_px;             // ... F_RADIUS_PX: the radius in pixels at either
    uint*   tri_normal;         // TRIANGLES (F_TRI_NORMAL): float3 per point,
    uint    tri_nstride;        // that many bytes apart
    uint    group;              // transparent: the first batch of its group (resolve_layers); ~0: none
    float   opacity;            // 1: opaque; below, transparent (the K-buffer); 0: not drawn
    float   desat_unmarked;     // F_MARKS: more desaturation of the elements without state 0
    uint    unlit;              // 1: the colour's alpha 1/255 (md_render_color_t's unlit)
    uint    cap_half;           // CAPSULES periodic (F_PERIODIC): the half drawn (capsule_images)
    float*  cap_cell;           // ... the cell: ax, bx, by, cx, cy, cz, 1/ax, 1/by, 1/cz
    uint*   index_base;         // CAPSULES compact (F_INDEX16): per 64 capsules their base point, or (top bit) where their pairs are
    uint*   joint_bits;         // SPHERES joints: a bit per sphere x instance, a capsule's round end drawn there (joints)
    uint    joint_slot;         // CAPSULES: their joints' batch + 1 (0: none); SPHERES: 1, joints
    uint    spl_base;           // SPLINES: its parts' first entry in Lists.smap
    uint*   attr_offset;        // uint per instance, added to its attribute indices (KIND_ATTR_OFFSET)
    // Coordinate sets (KIND_COORD_SETS): instance i reads the fields of set_mask (SM_*) set_delta[coord_set[i]]
    // 16-byte units past their address, and its clusters' bounds and states are its set's (set_count arrays of
    // cluster_count each, refitted apart)
    uint    set_count;
    uint    set_mask;
    uint*   coord_set;          // uint per instance
    int*    set_delta;          // per set, in 16 bytes (0 for set 0)
    uint*   page_visible0;      // arrays in pages (md_render_paged_t): visible0's table, visible1's, marks',
    uint*   page_visible1;      // id_visible0's, id_visible1's
    uint*   page_marks;
    uint*   page_id_visible0;
    uint*   page_id_visible1;
    uint*   page_color;         // the colours', palette indices'
    uint*   page_palette_index;
    uint    attr_pages;         // their shifts, 5 bits each in that order (0: flat)
    uint    attr_pages2;        // the colours' and palette indices'; bits 10 + 2k: array k's constant slots (k < 5:
                                // bit 0 slot 0 zeros, bit 1 slot 1 ones)
    float4* roots;              // per set: its clusters' bounds' union, as a cluster's two (refit_roots)
    uint*   fate;               // instanced: per instance, its root's fate this raster (cull_roots; FATE_*)
    uint    root_base;          // its first root (refit_roots' work)
    uint    inst_work_offset;   // its first instance in the roots' cull's work
    uint    mol_count;          // with copies: the instances per copy
    uint    ig_cell_base;       // COPY_GROUPS: its first cell of the instances' grid (inst_grid)
    float4* copies;             // 4 columns per copy, after the instances' transforms; null without
    float4* copies_prev;
    uint*   bbox;               // 16: its instances' bound in a copy's space (bound_copies; ordered floats, counts)
    uint    copy_work_offset;   // its first copy in cull_copies' work
    uint    copy_items;         // its copies (1 without)
    uint    mols_per_copy;      // its instances in each
    uint    mol_work_offset;    // its first in bound_copies' work (a multiple of 64)
    uint    copy_mode;          // a copy's transform: COPY_NONE, COPY_COPIES, COPY_TRANSFORMS (its transforms are its copies)
    uint    ig_bits;            // COPY_GROUPS: its grid's cells per axis, log2 (8^bits cells, at most its instances)
    uint    run_first;          // CAPSULES runs (md_render_runs_t): elements from this one on are copies of templates,
    uint    run_count;          // ... of this many runs; 0: none
    uint*   run_record;         // uint4 per run: y its first id, z its template (bits 0..30), w its base point
    uint*   run_start;          // per run + 1: its first element less run_first
    uint*   run_hint;           // per 64 elements + 1: the run of element 64 q
    uint*   run_templates;      // uint4 per template: w its first entry
    uint*   run_pairs;          // per entry: its points less the base, k0 | k1 << 16
    uint*   run_ids;            // per entry: its id less the run's first (run_has_ids)
    uint    run_has_ids;        // 1: run_ids given; 0: an entry's id is its place
    uint    attr_first;         // with attr_offset: instance i's attributes from attr_first + attr_offset[i] (attr_span of them)
    PointRuns pr0;              // point runs (md_render_point_runs_t), two sets, the second's after the first's
    PointRuns pr1;
    uint*   pk_words;           // packed positions (md_render_points_t.packed)
    uint*   pk_box;
    uint    pk_base;
    uint    pk_on;              // bit 0 positions packed, bit 1 velocities
    uint    pk_split0;
    uint    pk_split1;
    uint*   pk_vbox;            // packed velocities: their blocks' boxes (packed.vel_box), 0: half3
    uint*   agg_data;           // COPY_GROUPS with agg_px: its groups' aggregates (agg_*; agg_stats), null: none
    float   agg_px;             // a group under so many pixels across drawn as its aggregate (cull_copies)
    uint    agg_lead;           // a follower (the same instances as an earlier aggregating batch): that batch's slot + 1,
                                // whose instances' order (inst_grid), groups' decisions (agg_data's bits) it takes
    float   res_px;             // its instances so many pixels across residency candidates (cull_roots), 0 none
    uint    attr_span;          // with attr_offset: an instance's attributes past its offset, at most (0: not known)
    uint    agg_color;          // a lead: the batch whose colours its field deposit takes, slot + 1 (what is drawn where
                                // the field takes over: a level of detail's coarsest); 0 its own
    float   tri_lod_px;         // TRIANGLES: the pixels an error may be (tri_lod), 0: no levels of detail
    // TRIANGLES coloured by values (COLOR_VALUES, md_render_values_t): tri_vmap_count 0 for none
    float*  tri_value;          // float per point, tri_vstride bytes apart
    uint*   tri_vmap;           // RGBA8 [tri_vmap_count]: entry 0 at tri_vbeg, the last at the range's end
    uint    tri_vstride;
    uint    tri_vmap_count;
    float   tri_vbeg;
    float   tri_vinv_ext;       // 1 / the range's extent, 0 for none
    uint    tri_viso_count;     // isolines at tri_viso[0 .. count)
    uint    tri_viso_hover;     // 1: the transient one, at tri_viso_hover_value
    float   tri_viso_hover_value;
    float   tri_viso_width;     // pixels
    float4* tri_lod;            // TRIANGLES: 3 per cluster (md_mesh_lod_cut_t): fine's sphere, coarse's, their two errors;
                                // tri_viso0 then on a 16-byte boundary (928) in SPIR-V as in MSL
    float4  tri_viso0;          // the isolines' values, 0..3 and 4..7 (the C mirror's float[8]); the record ends at
    float4  tri_viso1;          // 960, a multiple of 16 bytes, as C and Metal round it
    // TRIANGLES as meshlets (F_MESHLETS, md_render_meshlets_t): the meshlets (2 uint4 each), their triangles, their
    // vertices' points and positions on the grid; the grid (xyz its origin, w its step). The record ends at 1008.
    uint4*  msh;
    uint*   msh_tri;
    uint*   msh_ref;
    uint2*  msh_pos;
    float4  msh_grid;
};
static const uint COPY_NONE = 0u, COPY_COPIES = 1u, COPY_TRANSFORMS = 2u;
// COPY_GROUPS: no copies, its instances in groups of mols_per_copy (64) each culled whole as a copy, by a bound of its
// own (bbox + 16 each): copy c its instances [64 c, 64 c + 64)
static const uint COPY_GROUPS = 3u;
static const uint SM_POSITION = 1u, SM_VELOCITY = 2u, SM_RADIUS = 4u, SM_SPL_AXIS = 8u, SM_CAP_SIDE = 16u, SM_TRI_NORMAL = 32u;

// A field moved by a coordinate set's delta, in 16-byte units, negative where the set lies before set 0. On the address
// as an integer, not as an index on the pointer (p + d * 4): NVIDIA's compiler (610.60, RTX 3080) takes a pointer's
// index for an unsigned 32-bit offset, whatever its type, and read 4 GB past the set: the device lost
uint*   set_moved(uint* p, int d)   { return (uint*)((uint64_t)p + uint64_t(int64_t(d) * 16)); }
float*  set_moved(float* p, int d)  { return (float*)((uint64_t)p + uint64_t(int64_t(d) * 16)); }
float4* set_moved(float4* p, int d) { return (float4*)((uint64_t)p + uint64_t(int64_t(d) * 16)); }

// A batch as the kernels and stages take it: its record's address, each field
// read where it is used. Taken by value (`Batch b = batch_at(batches, slot)`), the
// record (448 bytes) was a load of every field used anywhere in the function,
// at its top, kept in registers, through the pointer, as the view was
// (gpu_args_t.vd). batch_at(table, i): record i.
struct Batch {
    BatchData* p;
    uint       kind_, count_, flags_;      // read by nearly every helper: loaded once (batch_at)
    // ATTR_OFFSETS: bit 4 the batch has per instance attributes (attr_offset); bit 5 with_inst gave it its instance,
    // in bits 7..31; bit 6 its instances have coordinate sets (KIND_COORD_SETS). Bit 4 without 5: its attributes are of no instance (every element visible and possibly marked,
    // as the clusters' bounds and states shared by the instances take them). Without ATTR_OFFSETS 0 and dead.
    // Bit 0, of every program: the attributes are in pages (KIND_ATTR_PAGES); bit 1: drawn in copies (KIND_COPIES)
    uint       ao_;
    // ATTR_OFFSETS and KIND_COORD_SETS: the instance's coordinate set (with_inst, with_set), its delta (16-byte units)
    // and the fields it moves (SM_*); 0 without
    uint       si_;
    int        sd_;
    uint       sm_;
    property uint kind { get { return kind_; } }
    property bool attr_unknown { get { return (ATTR_OFFSETS & 1u) != 0u && (ao_ & 0x30u) == 0x10u; } }
    property uint count { get { return count_; } }
    property uint instance_count { get { return p->instance_count; } }
    property uint flags { get { return flags_; } }
    property uint stride { get { return p->stride; } }
    property uint vel_stride { get { return p->vel_stride; } }
    property uint attr_count { get { return p->attr_count; } }
    property uint color_mode { get { return p->color_mode; } }
    property uint* position { get { return (ATTR_OFFSETS & 1u) != 0u && (sm_ & SM_POSITION) != 0u ? set_moved(p->position, sd_) : p->position; } }
    property uint* velocity { get { return (ATTR_OFFSETS & 1u) != 0u && (sm_ & SM_VELOCITY) != 0u ? set_moved(p->velocity, sd_) : p->velocity; } }
    property float* radius { get { return (ATTR_OFFSETS & 1u) != 0u && (sm_ & SM_RADIUS) != 0u ? set_moved(p->radius, sd_) : p->radius; } }
    property uint* attr_index { get { return p->attr_index; } }
    property uint* color { get { return p->color; } }
    property uint* palette_index { get { return p->palette_index; } }
    property uint* palette { get { return p->palette; } }
    property uint* visible0 { get { return p->visible0; } }
    property uint* visible1 { get { return p->visible1; } }
    property uint* marks { get { return p->marks; } }
    property uint* index_map { get { return p->index_map; } }
    property uint* index { get { return p->index; } }
    property uint* id { get { return p->id; } }
    property float* radius_scale { get { return p->radius_scale; } }
    property float4* transforms { get { return p->transforms; } }
    property float4* transforms_prev { get { return p->transforms_prev; } }
    property float s0 { get { return p->s0; } }
    property float s1 { get { return p->s1; } }
    property uint uniform_color { get { return p->uniform_color; } }
    property uint palette_count { get { return p->palette_count; } }
    property float4 tint { get { return p->tint; } }
    property float sharpness { get { return p->sharpness; } }
    property float desaturate { get { return p->desaturate; } }
    property uint work_offset { get { return p->work_offset; } }
    property uint rad_stride { get { return p->rad_stride; } }
    property uint* cluster_offset { get { return p->cluster_offset; } }
    property float4* bounds { get { return (ATTR_OFFSETS & 1u) != 0u ? p->bounds + si_ * p->cluster_count * 2u : p->bounds; } }
    property uint* cstate { get { return (ATTR_OFFSETS & 1u) != 0u ? p->cstate + si_ * p->cluster_count * 2u : p->cstate; } }
    property float* radius_table { get { return p->radius_table; } }
    property uint cluster_count { get { return p->cluster_count; } }
    property uint cluster_work_offset { get { return p->cluster_work_offset; } }
    property uint cluster_base { get { return p->cluster_base; } }
    property uint radius_table_count { get { return p->radius_table_count; } }
    property float fade_out_a { get { return p->fade_out_a; } }
    property float fade_out_b { get { return p->fade_out_b; } }
    property float fade_in_a { get { return p->fade_in_a; } }
    property float fade_in_b { get { return p->fade_in_b; } }
    property float4* spl_axis { get { return (ATTR_OFFSETS & 1u) != 0u && (sm_ & SM_SPL_AXIS) != 0u ? set_moved(p->spl_axis, sd_) : p->spl_axis; } }
    property float4* spl_profile { get { return p->spl_profile; } }
    property uint poly_n { get { return p->poly_n; } }
    property float dash { get { return p->dash; } }
    property float gap { get { return p->gap; } }
    property float end_scale { get { return p->end_scale; } }
    property float end_add { get { return p->end_add; } }
    property float cap_offset { get { return p->cap_offset; } }
    property float4* cap_side { get { return (ATTR_OFFSETS & 1u) != 0u && (sm_ & SM_CAP_SIDE) != 0u ? set_moved(p->cap_side, sd_) : p->cap_side; } }
    property float poly_inset { get { return p->poly_inset; } }
    property uint poly_dashes { get { return p->poly_dashes; } }
    property float cap_trim { get { return p->cap_trim; } }
    property float spl_scale { get { return p->spl_scale; } }
    property uint* fade_key { get { return p->fade_key; } }
    property uint* id_visible0 { get { return p->id_visible0; } }
    property uint* id_visible1 { get { return p->id_visible1; } }
    property float cap_end { get { return p->cap_end; } }
    property float cap_px { get { return p->cap_px; } }
    property uint* tri_normal { get { return (ATTR_OFFSETS & 1u) != 0u && (sm_ & SM_TRI_NORMAL) != 0u ? set_moved(p->tri_normal, sd_) : p->tri_normal; } }
    property uint tri_nstride { get { return p->tri_nstride; } }
    property uint group { get { return p->group; } }
    property float opacity { get { return p->opacity; } }
    property float desat_unmarked { get { return p->desat_unmarked; } }
    property uint unlit { get { return p->unlit; } }
    property uint cap_half { get { return p->cap_half; } }
    property float* cap_cell { get { return p->cap_cell; } }
    property uint* index_base { get { return p->index_base; } }
    property uint* joint_bits { get { return p->joint_bits; } }
    property uint joint_slot { get { return p->joint_slot; } }
    property uint spl_base { get { return p->spl_base; } }
};
Batch batch_at(BatchData* t, uint i) {
    Batch b; b.p = t + i; uint k = b.p->kind; b.kind_ = k & 0xFu; b.ao_ = ((ATTR_OFFSETS & 1u) != 0u ? ((k >> 31) << 4) | (((k >> 30) & 1u) << 6) : 0u) | ((k & KIND_ATTR_PAGES) != 0u ? 1u : 0u) | ((ATTR_OFFSETS & 2u) != 0u && (k & KIND_COPIES) != 0u ? 2u : 0u); b.count_ = b.p->count; b.flags_ = b.p->flags;
    b.si_ = 0u; b.sd_ = 0; b.sm_ = 0u;
    return b;
}

// Instance inst's own (of its copy): its transform's, attribute offset's and coordinate set's index
uint inst_mol(Batch b, uint inst) {
    return (ATTR_OFFSETS & 2u) != 0u && (b.ao_ & 2u) != 0u ? inst % b.p->mol_count : inst;
}

// a * b, column-major
Mat mat_mul(Mat a, Mat b) {
    Mat m;
    m.c0 = a.c0 * b.c0.x + a.c1 * b.c0.y + a.c2 * b.c0.z + a.c3 * b.c0.w;
    m.c1 = a.c0 * b.c1.x + a.c1 * b.c1.y + a.c2 * b.c1.z + a.c3 * b.c1.w;
    m.c2 = a.c0 * b.c2.x + a.c1 * b.c2.y + a.c2 * b.c2.z + a.c3 * b.c2.w;
    m.c3 = a.c0 * b.c3.x + a.c1 * b.c3.y + a.c2 * b.c3.z + a.c3 * b.c3.w;
    return m;
}

// Instance inst's transform: with copies, its copy's times its own (instance c * mol_count + m)
Mat inst_transform(Batch b, uint inst) {
    if ((ATTR_OFFSETS & 2u) == 0u || (b.ao_ & 2u) == 0u) return load_transform(b.p->transforms, inst);
    uint mc = b.p->mol_count, c = inst / mc;
    return mat_mul(load_transform(b.p->copies, c), load_transform(b.p->transforms, inst - c * mc));
}
Mat inst_transform_prev(Batch b, uint inst) {
    if ((ATTR_OFFSETS & 2u) == 0u || (b.ao_ & 2u) == 0u) return load_transform(b.p->transforms_prev, inst);
    uint mc = b.p->mol_count, c = inst / mc;
    return mat_mul(load_transform(b.p->copies_prev, c), load_transform(b.p->transforms_prev, inst - c * mc));
}

// The batch as coordinate set s reads its fields and bounds (KIND_COORD_SETS)
Batch with_set(Batch b, uint s) {
    if ((ATTR_OFFSETS & 1u) != 0u && (b.ao_ & 0x40u) != 0u) { b.si_ = s; b.sd_ = b.p->set_delta[s]; b.sm_ = b.p->set_mask; }
    return b;
}

// The batch as instance inst's coordinate set reads its fields and bounds (its attributes still of no instance)
Batch with_inst_set(Batch b, uint inst) {
    if ((ATTR_OFFSETS & 1u) != 0u && (b.ao_ & 0x40u) != 0u) b = with_set(b, b.p->coord_set[inst_mol(b, inst)]);
    return b;
}

// The batch as instance inst reads its attributes (attr_offset)
Batch with_inst(Batch b, uint inst) {
    uint m = (ATTR_OFFSETS & 1u) != 0u && (b.ao_ & 0x50u) != 0u ? inst_mol(b, inst) : inst;
    if ((ATTR_OFFSETS & 1u) != 0u && (b.ao_ & 0x10u) != 0u) b.ao_ = (b.ao_ & 0x43u) | 0x30u | (m << 7);
    if ((ATTR_OFFSETS & 1u) != 0u && (b.ao_ & 0x40u) != 0u) b = with_set(b, b.p->coord_set[m]);
    return b;
}
Batch batch_inst(BatchData* t, uint i, uint inst) { return with_inst(batch_at(t, i), inst); }

// The per-view lists the cull writes and everything after it reads. Cull
// entries (cvis, cst, cr): a block of up to 64 elements of a cluster times an
// instance,
//   x  the batch's local cluster work index (instance * cluster_count + c)
//   y  (slot + 1) << 20 | block << 2 | E_RETEST | E_PLAIN
//   z  the set entry (Lists.vout) its elements visible now go to; ~0: none
//   w  the set entry (Lists.vin) it was drawn from in phase 1, whose ages
//      say which of its elements phase 1 drew; ~0: all
// Set entries (vin, vout): three uint4 each, the cluster work item, the
// block and the cluster's blocks when it entered, then an age of 4 bits per element (8 a word): rasters since it was
// last visible, 15 for out (elem_role). Element entries: the
// element's global work index (its batch's work_offset plus instance *
// count + element; decode_work), half the size of an id.
static const uint E_PLAIN  = 1u;    // untouched by its batch's fade
static const uint E_RETEST = 2u;    // phase 2, a block of the set: its elements phase 1 drew are tested, not drawn
uint entry_block(uint4 ent) { return (ent.y >> 2) & 0x3FFFFu; }
struct ListsData {
    uint4*    cvis;             // blocks to expand (cull entries): phase 1, then phase 2 after them
    uint4*    cst;              // blocks of clusters with a state bit
    uint*     hw0;              // spheres for the hardware raster
    uint*     hw1;              // capsules
    uint*     st0;              // spheres with a state bit, for the masks
    uint*     st1;              // capsules with a state bit
    uint*     small;            // primitives for the compute raster
    uint*     counters;         // see C_* below
    uint64_t* vis64;            // compute raster: depth << 32 | what it names (SMALL_BLOCK; 30 bits) | a joint's end + 1 << 30
    uint*     hw2;              // spline parts for the hardware raster (they have no compute raster)
    uint*     st2;              // spline parts with a state bit
    uint*     hw3;              // polygons for the hardware raster (nor have they)
    uint*     st3;              // polygons with a state bit
    float4*   hw2b;             // per hw2 entry, its part's record (spline_record_write): SPLINE_RECORD float4
    uint*     hw2g;             // the boxes of the spline parts' pieces: record (hw2 entry) << 4 | group of pieces
    uint*     tiles;            // the resolve's 8 x 8 tiles with spline pixels, then (at tiles_cap) those with polygons: x | y << 16
    uint*     hw4;              // triangles for the hardware raster (theirs alone: no compute raster)
    uint*     st4;              // triangles with a state bit
    uint*     tr0;              // transparent spheres, for the K-buffer's raster (both phases')
    uint*     tr1;              // transparent capsules
    uint*     tr4;              // transparent triangles
    uint64_t* kbuf;             // the K-buffer: kbuf_k slots a pixel (kb_slots)
    uint*     layers;           // the transparent layers: colour, normal, depth planes (resolve_layers)
    uint      tiles_cap;        // tiles of the target
    uint      kbuf_k;           // K; 0: no transparency this frame
    uint*     kbuf32;           // the K-buffer as 32-bit words (kbuf_split)
    uint      kbuf_split;       // the two-pass fallback's: per pixel K depths, then K payloads
    uint      _lpad;
    uint*     ctiles;           // the compute raster's 8 x 8 tiles: a bit each, then those set listed (resolve_small)
    float4*   hw2s;             // the spline parts' sections (spline_records): SPLINE_SECTION float4 each, sect_cap of them
    uint      sect_cap;
    uint      _spad;
    uint*     hw2f;             // the boxes of the parts whose sections hw2s did not hold, as hw2g (spline_full_fs)
    uint4*    cr;               // blocks of clusters of spheres small on screen, for the compute raster whole (raster_clusters_spheres)
    uint4*    crc;              // and of capsules (raster_clusters_capsules)
    // The visible set (kept from raster to raster, beside the lists): an age per cluster work item (vis_keep), and
    // the set as a list of its blocks with their elements' visibility (set entries), the last raster's (vin,
    // phase 1 draws from it) and this one's (vout, phase 2 writes it); each count followed by a grid of a thread
    // per entry (uint4)
    uint*     vbits;
    uint4*    vin;
    uint4*    vout;
    uint*     vin_n;
    uint*     vout_n;
    uint      vis_cap;          // entries vin and vout each hold
    uint      _vpad;
    uint*     sbits;            // a spline cluster work item's stride this raster (spl_kept; cull_clusters writes it)
    uint2*    smap;             // a spline part's record + 1 this raster and its kept neighbours (spline_records; the resolve)
    uint*     hw2x;             // the spline parts past hw2's (and so its records') entries: drawn without records (list 16)
    uint4*    crt;              // cr's blocks of clusters of at most 8 spheres (a template's small molecule, a level of detail's
                                // coarse levels): 8 to a group (raster_clusters_tiny)
    uint*     caps;             // entries each list holds (L_*): an append past it goes to its spare entry at caps[i]
                                // (every list has one) and is lost, its count kept (md_render.c sizes the next from it)
    uint*     splat;            // the aggregates' splats (splat_*): header, records, counts and their blocks' sums, entries
    uint*     splat_img;        // their layer a pixel: colour, normal, depth planes (null: none this raster)
    uint      splat_cap;        // records splat holds (the leads' groups)
    uint      splat_ecap;       // entries (a splat in a tile)
    uint      splat_tx;         // tiles (SPLAT_TILE) across
    uint      splat_ty;         // and down
    uint      splat_span;       // a splat's tiles each way at most
    uint      layer_n;          // the layer planes (md_render_targets_t.layers): kbuf_k, and the splats' one
    uint      res_cap;          // the residency's candidates held (res_*)
    uint      res_budget;       // its budget: elements (an instance its batch's count)
    uint*     res;              // its header, histogram, candidates, chosen (null: none)
    uint*     field;            // PROTOTYPE: the aggregates' density field (field_*), in place of their splats (null: none)
    uint*     tri_index;        // hw4's triangles as an index buffer (triangles_index), 3 each, then past its spare entry tr4's
    uint2*    tri_id;           // and their visibility ids, what SV_PrimitiveID looks up
    uint2*    msw;              // meshlets (cluster work less the batch's, slot + 1 << 20): the compute raster's, phase 1 then 2
    uint2*    mhw;              // the hardware raster's, phase 1 then 2
    uint2*    mtr;              // the transparent ones, both phases
};

// The lists as the kernels take them: their record's address, each field read
// where it is used, as Batch (taken by value, `Lists L = lists_at(a.lists)` loaded
// every pointer at the function's top and kept it in registers). counters,
// which every append reads, is loaded with the address (lists_at).
struct Lists {
    ListsData* p;
    uint*      counters_;
    property uint4* cvis { get { return p->cvis; } }
    property uint4* cst { get { return p->cst; } }
    property uint* hw0 { get { return p->hw0; } }
    property uint* hw1 { get { return p->hw1; } }
    property uint* st0 { get { return p->st0; } }
    property uint* st1 { get { return p->st1; } }
    property uint* small { get { return p->small; } }
    property uint* counters { get { return counters_; } }
    property uint64_t* vis64 { get { return p->vis64; } }
    property uint* hw2 { get { return p->hw2; } }
    property uint* st2 { get { return p->st2; } }
    property uint* hw3 { get { return p->hw3; } }
    property uint* st3 { get { return p->st3; } }
    property float4* hw2b { get { return p->hw2b; } }
    property uint* hw2g { get { return p->hw2g; } }
    property uint* tiles { get { return p->tiles; } }
    property uint* hw4 { get { return p->hw4; } }
    property uint* st4 { get { return p->st4; } }
    property uint* tr0 { get { return p->tr0; } }
    property uint* tr1 { get { return p->tr1; } }
    property uint* tr4 { get { return p->tr4; } }
    property uint64_t* kbuf { get { return p->kbuf; } }
    property uint* layers { get { return p->layers; } }
    property uint tiles_cap { get { return p->tiles_cap; } }
    property uint kbuf_k { get { return p->kbuf_k; } }
    property uint* kbuf32 { get { return p->kbuf32; } }
    property uint kbuf_split { get { return p->kbuf_split; } }
    property uint _lpad { get { return p->_lpad; } }
    property uint* ctiles { get { return p->ctiles; } }
    property float4* hw2s { get { return p->hw2s; } }
    property uint sect_cap { get { return p->sect_cap; } }
    property uint* hw2f { get { return p->hw2f; } }
    property uint4* cr { get { return p->cr; } }
    property uint4* crc { get { return p->crc; } }
    property uint* vbits { get { return p->vbits; } }
    property uint4* vin { get { return p->vin; } }
    property uint4* vout { get { return p->vout; } }
    property uint* vin_n { get { return p->vin_n; } }
    property uint* vout_n { get { return p->vout_n; } }
    property uint vis_cap { get { return p->vis_cap; } }
    property uint* sbits { get { return p->sbits; } }
    property uint2* smap { get { return p->smap; } }
    property uint* hw2x { get { return p->hw2x; } }
    property uint4* crt { get { return p->crt; } }
    property uint*  splat { get { return p->splat; } }
    property uint*  splat_img { get { return p->splat_img; } }
    property uint   splat_cap { get { return p->splat_cap; } }
    property uint   splat_ecap { get { return p->splat_ecap; } }
    property uint   splat_tx { get { return p->splat_tx; } }
    property uint   splat_ty { get { return p->splat_ty; } }
    property uint   splat_span { get { return p->splat_span; } }
    property uint   layer_n { get { return p->layer_n; } }
    property uint   res_cap { get { return p->res_cap; } }
    property uint   res_budget { get { return p->res_budget; } }
    property uint*  field { get { return p->field; } }
    property uint*  res { get { return p->res; } }
    property uint*  tri_index { get { return p->tri_index; } }
    property uint2* tri_id { get { return p->tri_id; } }
    property uint2* msw { get { return p->msw; } }
    property uint2* mhw { get { return p->mhw; } }
    property uint2* mtr { get { return p->mtr; } }
    uint cap(uint i) { return p->caps[i]; }
    // the index an append writes at: its own, or past the list's end its spare entry
    uint at(uint i, uint k) { return min(k, p->caps[i]); }
};
Lists lists_at(ListsData* t) { Lists l; l.p = t; l.counters_ = t->counters; return l; }

// The lists' capacities (ListsData.caps), md_render.c's order
static const uint L_CVIS = 0u, L_CST = 1u, L_HW0 = 2u, L_HW1 = 3u, L_ST0 = 4u, L_ST1 = 5u, L_SMALL = 6u;
static const uint L_HW2 = 7u, L_ST2 = 8u, L_HW3 = 9u, L_ST3 = 10u, L_HW2B = 11u, L_HW2G = 12u, L_TILES = 13u, L_HW4 = 14u, L_ST4 = 15u;
static const uint L_TR0 = 16u, L_TR1 = 17u, L_TR4 = 18u, L_HW2F = 19u, L_CR = 20u, L_CRC = 21u, L_HW2X = 22u, L_CRT = 23u;
static const uint L_MSW = 26u, L_MHW = 27u, L_MTR = 28u;

// What of a list's two phases' counts it holds: phase 1's [0, min(c1, cap)),
// phase 2's after them up to the cap. x: the count, y: the first.
uint2 held(uint c1, uint c2, uint cap, uint phase) {
    uint f = min(c1, cap);
    return phase == 1u ? uint2(f, 0u) : uint2(min(c1 + c2, cap) - f, f);
}

// counters[]: counts, then the indirect commands made of them
static const uint C_HW1        = 0;    // + kind index (0 spheres, 1 capsules)
static const uint C_HW2        = 2;
static const uint C_ST         = 4;
static const uint C_SMALL1     = 6;
static const uint C_SMALL2     = 7;
static const uint C_HIDDEN     = 9;
static const uint C_OUTSIDE    = 10;
static const uint C_OCCLUDED   = 11;
static const uint C_CVIS1      = 12;
static const uint C_CVIS2      = 13;
static const uint C_CST        = 15;
static const uint C_GRID_CVIS  = 52;   // [phase - 1], 4 words apart: 52, 56
static const uint C_GRID_CST   = 64;
static const uint C_GRID_STATE = 68;   // unused
static const uint C_CL_VIS     = 72;   // clusters drawn from, phase 1 and 2: 72, 73
static const uint C_CL_OCC     = 74;   // clusters occluded after both phases
static const uint C_CMD        = 16;   // md_gpu_draw_cmd_t [phase - 1][kind]: 16..31
static const uint C_STCMD      = 32;   // [kind]: 32..39
static const uint C_GRID_SMALL = 40;   // md_gpu_grid_t [phase - 1], 4 words apart: 40, 44
static const uint C_ICMD       = 80;   // md_gpu_draw_indexed_cmd_t, capsules [phase - 1]: 80..89
static const uint C_STICMD     = 90;   // the state list's capsules: 90..94
static const uint C_LOD        = 95;   // elements dropped by their batch's fade
static const uint C_HWS1       = 96;   // spline parts for the hardware raster, phase 1
static const uint C_HWS2       = 97;   // and phase 2
static const uint C_STS        = 98;   // spline parts with a state bit
static const uint C_ICMDS      = 100;  // md_gpu_draw_indexed_cmd_t, spline parts [phase - 1]: 100..109
static const uint C_STICMDS    = 110;  // the state list's spline parts: 110..114
static const uint C_HWP1       = 116;  // polygons for the hardware raster, phase 1
static const uint C_HWP2       = 117;  // and phase 2
static const uint C_STP        = 118;  // polygons with a state bit
static const uint C_ICMDP      = 120;  // md_gpu_draw_indexed_cmd_t, polygons [phase - 1]: 120..129
static const uint C_STICMDP    = 130;  // the state list's polygons: 130..134
static const uint C_HWSG1      = 136;  // the boxes of the hardware spline parts' pieces (hw2g), phase 1
static const uint C_HWSG2      = 137;  // and phase 2
static const uint C_GRID_ORD   = 140;  // spline_order's grid: 140..142
static const uint C_CMDM       = 144;  // md_gpu_draw_cmd_t, the compute raster's merge [phase - 1]: 144..151
static const uint C_SECT       = 153;  // the spline parts' sections asked for (spline_records), held or not
static const uint C_HWSF1      = 154;  // the boxes of the parts without sections (hw2f), phase 1
static const uint C_HWSF2      = 155;  // and phase 2
static const uint C_ICMDSF     = 156;  // md_gpu_draw_indexed_cmd_t of hw2f [phase - 1]: 156..165
static const uint C_SECT_P1    = 166;  // C_SECT after phase 1's records (finalize): spline_sections' ranges
static const uint C_HWSX1      = 168;  // spline parts past hw2's entries (Lists.hw2x), phase 1
static const uint C_HWSX2      = 169;  // and phase 2
static const uint C_ICMDSX     = 170;  // md_gpu_draw_indexed_cmd_t of hw2x [phase - 1]: 170..179
static const uint C_ROOTREC    = 180;  // cull_roots' records of the instances seen (phase 2)
static const uint C_GRID_ROOT  = 184;  // the cluster cull's grid over them: 184..186
static const uint C_COPYREC    = 188;  // cull_copies' records of the instances of the copies seen (phase 2)
static const uint C_GRID_COPY  = 192;  // cull_roots' grid over them: 192..194
static const uint C_CTILES     = 152;  // the compute raster's tiles listed (Lists.ctiles)
static const uint C_ZRANGE     = 316;  // phase 1's visible clusters' view depths (spl_order): ~nearest (max), farthest (max)
static const uint SPLINE_BUCKETS = 256u;   // at most (spl_order)
static const uint C_BKT        = 320;  // phase 1's spline boxes by depth (spline_bucket): counts, 320..575
static const uint C_BKO        = 576;  // and where each bucket's go next, 576..831
static const uint C_TILES      = 832;  // the resolve's tiles with spline pixels, with polygon pixels (Lists.tiles): 832, 833
static const uint C_HWT1       = 836;  // triangles: hardware raster, phase 1
static const uint C_HWT2       = 837;  // and phase 2
static const uint C_STT        = 838;  // triangles with a state bit
static const uint C_CMDT       = 840;  // md_gpu_draw_cmd_t, triangles [phase - 1]: 840..847
static const uint C_STCMDT     = 848;  // the state list's triangles: 848..851
static const uint C_TR         = 852;  // transparent elements: spheres, capsules, triangles (852..854)
static const uint C_TRCMD      = 856;  // their draws: spheres 856..859, capsules (indexed) 860..864, triangles 868..871
static const uint C_CR1        = 872;  // blocks of clusters small on screen (Lists.cr), phase 1
static const uint C_CR2        = 873;  // and phase 2
static const uint C_CRE1       = 874;  // their elements drawn: phase 1
static const uint C_CRE2       = 875;  // and phase 2
static const uint C_GRID_CR    = 876;  // raster_clusters' grid [phase - 1], 4 words apart: 876, 880
static const uint C_VNEW       = 884;  // this raster's visible set (Lists.vout), as asked for
static const uint C_VSET       = 885;  // the last raster's, phase 1 drew from
static const uint C_CRC1       = 886;  // blocks of clusters of capsules small on screen (Lists.crc), phase 1
static const uint C_CRC2       = 887;  // and phase 2
static const uint C_CRT1       = 896;  // blocks of clusters of at most 8 spheres (Lists.crt), phase 1
static const uint C_CRT2       = 897;  // and phase 2
static const uint C_GRID_CRT   = 900;  // raster_clusters_tiny's grid [phase - 1], 4 words apart: 900, 904
static const uint C_TRIV       = 908;  // the vertices triangles_index left of the triangles' corners
static const uint C_ICMDT      = 912;  // md_gpu_draw_indexed_cmd_t over tri_index: phase 1, phase 2, the transparent ones: 912..926
static const uint C_GRID_TRI   = 928;  // triangles_index' grids, likewise, 4 words apart: 928, 932, 936
static const uint C_MSW1       = 940;  // meshlets for the compute raster (Lists.msw): phase 1
static const uint C_MSW2       = 941;  // and phase 2
static const uint C_MHW1       = 942;  // meshlets for the hardware raster (Lists.mhw): phase 1
static const uint C_MHW2       = 943;  // and phase 2
static const uint C_MTR        = 944;  // transparent meshlets (Lists.mtr), both phases
static const uint C_GRID_MSW   = 948;  // raster_meshlets' grid [phase - 1]: 948, 952
static const uint C_CMDMV      = 956;  // md_gpu_draw_cmd_t, a meshlet an instance of 192 vertices (meshlet_vs): phase 1, 2, transparent: 956, 960, 964
static const uint C_GRID_CRC   = 888;  // raster_clusters_capsules' grid [phase - 1], 4 words apart: 888, 892

// One argument struct for every entry point (md_gpu shares one root between a
// draw's two stages, and keeping kernels on it too means one C mirror).
//   raster:      view, batches, lists, mode (0 visibility, 1 mask), list (0..7:
//                hw0, hw1, st0, st1, hw2, st2, hw3, st3)
//   cull, finalize, raster_small: view, batches, lists, mode = phase (1, 2)
//   resolve, mask_visible, pick: view, batches, the targets, size, px, py, pick_out
//   hiz_reduce:  src (mip src_mip, src_w x src_h), dst (dst_w x dst_h)
//   export_targets: the targets, src (depth), size, mode (bit 0 dst, 1 out_color,
//                2 out_surface: which are written)
struct Args {
    BatchData*    batches;
    uint      mode;
    uint      list;
    DescriptorHandle<Texture2D<uint2>>     id;
    DescriptorHandle<RWTexture2D<float4>>  color;
    DescriptorHandle<RWTexture2D<float2>>  normal;
    DescriptorHandle<RWTexture2D<float2>>  motion;
    DescriptorHandle<RWTexture2D<float4>>  mask;
    uint      width;
    uint      height;
    uint      px;
    uint      py;
    uint*     pick_out;
    ListsData*    lists;
    DescriptorHandle<Texture2D<float>>     src;
    DescriptorHandle<Texture2D<float>>     hiz;
    DescriptorHandle<RWTexture2D<float>>   dst;
    uint      src_mip;
    uint      src_w;
    uint      src_h;
    uint      dst_w;
    uint      dst_h;
    uint      _pad0;
    DescriptorHandle<RWTexture2D<float4>>  out_color;
    DescriptorHandle<RWTexture2D<float4>>  out_surface;
    DescriptorHandle<Texture2D<float4>>    shaded;      // the resolve: the colour target as the raster left it (alpha 0: to resolve)
    // The view, read with the arguments (their uniform buffer, md_gpu.slang) rather than through a pointer: copied
    // whole into registers, it took the cull a 1.5 KB stack on the GTX 1060
    ViewData vd;
};
MD_SHADER_ARGS(Args);

// ---------------------------------------------------------------------------
// Fetch
// ---------------------------------------------------------------------------

// No pointer of a batch is null (md_render.c, no_null): an absent array
// points at a block of zeros, and its index is gated by its flag to 0. A load
// executed in a branch not taken reads that block. (lavapipe executes such
// loads at its first lane's address whatever the mask; a driver that
// speculates loads out of branches would too.)
uint gated(Batch b, uint flag, uint i) { return (b.flags & flag) != 0u ? i : 0u; }

// Point i's block of the packed copy (md_render_points_t.packed)
uint pk_block_of(BatchData* d, uint i) {
    uint g = i + d->pk_base, s0 = d->pk_split0, s1 = d->pk_split1;
    return g < s0 ? g >> 6u : (g < s1 ? ((s0 + 63u) >> 6u) + ((g - s0) >> 6u) : ((s0 + 63u) >> 6u) + ((s1 - s0 + 63u) >> 6u) + ((g - s1) >> 6u));
}

float3 load_pos(Batch b, uint i) {
    if (b.p->pk_on != 0u) {                         // 10 bits an axis in its block's box (md_render_points_t.packed)
        BatchData* d = b.p;
        uint w = d->pk_words[i];
        float4 bx = loadAligned<16>((float4*)d->pk_box + pk_block_of(d, i));
        return bx.xyz + float3(float(w & 1023u), float((w >> 10u) & 1023u), float((w >> 20u) & 1023u)) * bx.w;
    }
    uint* p = b.position + i * (b.stride >> 2);
    return float3(asfloat(p[0]), asfloat(p[1]), asfloat(p[2]));
}

float3 load_vel(Batch b, uint i) {
    if ((b.flags & F_VELOCITY) == 0u) return float3(0.0);
    uint* p = b.velocity + gated(b, F_VELOCITY, i) * (b.vel_stride >> 2);
    if ((b.p->pk_on & 2u) != 0u) {                  // packed (md_render_points_t.packed.vel_box)
        uint w = p[0];
        float4 bx = loadAligned<16>((float4*)b.p->pk_vbox + pk_block_of(b.p, i));
        return bx.xyz + float3(float(w & 1023u), float((w >> 10u) & 1023u), float((w >> 20u) & 1023u)) * bx.w;
    }
    uint w0 = p[0];
    uint w1 = p[1];
    return float3(md_half_to_float(w0 & 0xFFFFu), md_half_to_float(w0 >> 16), md_half_to_float(w1 & 0xFFFFu));
}

// ---- Point runs (md_render_point_runs_t): points of copies of templates ----
// The set point pi is of (0, 1), or 2 for none
PointRuns point_runs(Batch b, uint s) { return s == 0u ? b.p->pr0 : b.p->pr1; }
uint point_runs_set(Batch b, uint pi) {
    BatchData* p = b.p;
    if (p->pr0.count != 0u && pi >= p->pr0.first && pi < p->pr0.end) return 0u;
    if (p->pr1.count != 0u && pi >= p->pr1.first && pi < p->pr1.end) return 1u;
    return 2u;
}

// Point pi's run's record (of set s) and its entry in the run's template
uint2 point_run_entry(Batch b, uint s, uint pi, out uint4 rec) {
    PointRuns r = point_runs(b, s);
    uint x = pi - r.first;
    uint q = x >> 6u;
    uint lo = r.hint[q], hi = r.hint[q + 1u];
    while (lo < hi) {
        uint mid = (lo + hi + 1u) >> 1u;
        if (r.start[mid] <= x) lo = mid; else hi = mid - 1u;
    }
    rec = loadAligned<16>((uint4*)r.record + lo);
    uint place = x - r.start[lo];
    uint entry = loadAligned<16>((uint4*)r.templates + (rec.z & 0x7FFFFFFFu)).z + place;
    return uint2(lo, entry);
}

uint attr_of(Batch b, uint pi) {
    uint ai;
    uint rs = point_runs_set(b, pi);
    if (rs < 2u) {
        uint4 rec;
        uint2 re = point_run_entry(b, rs, pi, rec);
        ai = rec.x + point_runs(b, rs).attrs[re.y];
    } else {
        uint k = pi;                                    // the runs' points not held
        if (b.p->pr0.count != 0u && pi >= b.p->pr0.end) k -= b.p->pr0.end - b.p->pr0.first;
        if (b.p->pr1.count != 0u && pi >= b.p->pr1.end) k -= b.p->pr1.end - b.p->pr1.first;
        ai = ((b.flags & F_ATTR_INDEX) != 0u) ? b.attr_index[gated(b, F_ATTR_INDEX, k)] : pi;
    }
    if ((ATTR_OFFSETS & 1u) != 0u && (b.ao_ & 0x20u) != 0u) ai += b.p->attr_offset[b.ao_ >> 7];    // the instance's (with_inst)
    return ai;
}

bool test_bit(uint* set, uint i) {
    return ((set[i >> 5] >> (i & 31u)) & 1u) != 0u;
}

// Element a's place in an array (md_render_paged_t): a flat; in pages (its shift, at bit `at` of the record's
// attr_pages, not 0), by its table, its page's slot's. pages: attr_pages, 0 without (KIND_ATTR_PAGES)
uint attr_paged(uint* table, uint pages, uint at, uint a) {
    uint sh = (pages >> at) & 31u;
    if (sh == 0u) return a;
    return (table[a >> sh] << sh) | (a & ((1u << sh) - 1u));
}
uint batch_pages(Batch b) { return (b.ao_ & 1u) != 0u ? b.p->attr_pages : 0u; }

// Bit a of a set (array k, its shift at bit `at` of pg): on a page of a constant slot (0 zeros, 1 ones) by the table
// alone, without the bits
bool paged_bit(Batch b, uint flag, uint* bits, uint* table, uint pg, uint at, uint k, uint a) {
    uint sh = (pg >> at) & 31u;
    uint i = a;
    if (sh != 0u) {
        uint slot = table[a >> sh];
        uint c = (b.p->attr_pages2 >> (10u + 2u * k)) & 3u;
        if (slot == 0u && (c & 1u) != 0u) return false;
        if (slot == 1u && (c & 2u) != 0u) return true;
        i = (slot << sh) | (a & ((1u << sh) - 1u));
    }
    return test_bit(bits, gated(b, flag, i));
}

bool attr_visible(Batch b, uint a) {
    if (b.attr_unknown) return true;
    uint pg = batch_pages(b);
    if ((b.flags & F_VISIBLE0) != 0u && !paged_bit(b, F_VISIBLE0, b.visible0, b.p->page_visible0, pg, 0u, 0u, a)) return false;
    if ((b.flags & F_VISIBLE1) != 0u && !paged_bit(b, F_VISIBLE1, b.visible1, b.p->page_visible1, pg, 5u, 1u, a)) return false;
    return true;
}

// Element e by its id (F_ID_VISIBLE0, 1): what it stands for shown
bool id_visible(Batch b, uint e) {
    if ((b.flags & (F_ID_VISIBLE0 | F_ID_VISIBLE1)) == 0u) return true;
    uint id = elem_id(b, e);
    uint pg = batch_pages(b);
    if ((b.flags & F_ID_VISIBLE0) != 0u && !paged_bit(b, F_ID_VISIBLE0, b.id_visible0, b.p->page_id_visible0, pg, 15u, 3u, id)) return false;
    if ((b.flags & F_ID_VISIBLE1) != 0u && !paged_bit(b, F_ID_VISIBLE1, b.id_visible1, b.p->page_id_visible1, pg, 20u, 4u, id)) return false;
    return true;
}

// The marks of attribute a: the state bits (0, 1) and the tag (2..4); 0 with
// neither state (a tag is of a state)
uint attr_state(Batch b, uint a) {
    if ((b.flags & F_MARKS) == 0u) return 0u;
    if (b.attr_unknown) return 3u;
    uint pg = batch_pages(b);
    uint sh = (pg >> 10u) & 31u;
    if (sh != 0u && (b.p->attr_pages2 & (1u << 14u)) != 0u && b.p->page_marks[a >> sh] == 0u) return 0u;   // a page of none
    uint i = gated(b, F_MARKS, attr_paged(b.p->page_marks, pg, 10u, a));
    uint m = (b.marks[i >> 2u] >> ((i & 3u) * 8u)) & 0x1Fu;
    return (m & 3u) != 0u ? m : 0u;
}

// Whether instance inst of a batch read without its instance (attr_unknown: a template's) may have a marked attribute:
// any of its span's pages not the page of none (slot 0 of zeros); true unknown
bool inst_maybe_marked(Batch b, uint inst) {
    if ((b.flags & F_MARKS) == 0u) return false;
    if (!b.attr_unknown || b.p->attr_span == 0u) return true;
    uint sh = (batch_pages(b) >> 10u) & 31u;
    if (sh == 0u || (b.p->attr_pages2 & (1u << 14u)) == 0u) return true;
    uint a0 = b.p->attr_first + b.p->attr_offset[inst_mol(b, inst)];
    uint q1 = (a0 + b.p->attr_span - 1u) >> sh;
    for (uint q = a0 >> sh; q <= q1; ++q) if (b.p->page_marks[q] != 0u) return true;
    return false;
}

// Of a primitive of several points: the states all have, the largest tag
static const uint ST_ALL = 3u;
uint st_meet(uint s, uint t) {
    uint m = s & t & 3u;
    return m != 0u ? m | max(s & 0x1Cu, t & 0x1Cu) : 0u;
}

// A mask channel of a state: 0 where not, else (8 + tag) / 15 (exact in unorm8,
// over a half, and the largest tag wins the max blend)
float mark_value(uint st, uint bit) {
    return (st & bit) != 0u ? float(8u + ((st >> 2u) & 7u)) / 15.0 : 0.0;
}

// Point k (0 or 1) of capsule e of a compact index (md_render_batch_t.index_base):
// its run's base and its word's offsets, or its run's whole pairs
uint compact_point(Batch b, uint e, uint k) {
    uint base = b.index_base[gated(b, F_INDEX16, e >> 6u)];
    if ((base & 0x80000000u) != 0u) return b.index[gated(b, F_INDEX16, (base & 0x7FFFFFFFu) + 2u * (e & 63u) + k)];
    uint w = b.index[gated(b, F_INDEX16, e)];
    uint a = base + (w & 0xFFFFu);
    return k == 0u ? a : a + uint(int(w) >> 16);
}

// ---- Runs (md_render_runs_t): copies of templates ----
// Whether element e is of a run
bool in_runs(Batch b, uint e) { return b.p->run_count != 0u && e >= b.p->run_first; }
uint run_gate(Batch b, uint i) { return b.p->run_count != 0u ? i : 0u; }

// The run of element e (in_runs) and e's place in it: from the hint of its 64,
// the last run starting at or before it (runs of no elements share their
// start with the next; the search lands past them)
uint2 run_of(Batch b, uint e) {
    BatchData* p = b.p;
    uint x = e - p->run_first;
    uint q = x >> 6u;
    uint lo = p->run_hint[run_gate(b, q)], hi = p->run_hint[run_gate(b, q + 1u)];
    while (lo < hi) {
        uint mid = (lo + hi + 1u) >> 1u;
        if (p->run_start[run_gate(b, mid)] <= x) lo = mid; else hi = mid - 1u;
    }
    return uint2(lo, x - p->run_start[run_gate(b, lo)]);
}

// A run's record, and the entry of a place in its template
uint4 run_record(Batch b, uint r) { return loadAligned<16>((uint4*)b.p->run_record + run_gate(b, r)); }
uint run_entry(Batch b, uint4 rec, uint place) {
    return loadAligned<16>((uint4*)b.p->run_templates + run_gate(b, rec.z & 0x7FFFFFFFu)).w + place;
}

// Both points of element e of a run
uint2 run_pair(Batch b, uint e) {
    uint2 rl = run_of(b, e);
    uint4 rec = run_record(b, rl.x);
    uint w = b.p->run_pairs[run_gate(b, run_entry(b, rec, rl.y))];
    return uint2(rec.w + (w & 0xFFFFu), rec.w + (w >> 16u));
}

// The id of element e of a run: its run's first plus its entry's (or its place)
uint run_id(Batch b, uint e) {
    uint2 rl = run_of(b, e);
    uint4 rec = run_record(b, rl.x);
    uint has = b.p->run_has_ids;
    return rec.y + (has != 0u ? b.p->run_ids[has != 0u ? run_gate(b, run_entry(b, rec, rl.y)) : 0u] : rl.y);
}

// The id of element e: of its run, else its batch's (`id`), else e
uint elem_id(Batch b, uint e) {
    if (in_runs(b, e)) return run_id(b, e);
    return ((b.flags & F_ID) != 0u) ? b.id[gated(b, F_ID, e)] : e;
}

// Both points of capsule e: of a compact index one base and one word (or its
// run's pair), where point_of(b, e, 0u, 2u) and point_of(b, e, 1u, 2u) would read
// them twice
uint2 capsule_pair(Batch b, uint e) {
    uint2 v;
    if (in_runs(b, e)) v = run_pair(b, e);
    else if ((b.flags & F_INDEX) == 0u) v = uint2(2u * e, 2u * e + 1u);
    else if ((b.flags & F_INDEX16) != 0u) {
        uint base = b.index_base[gated(b, F_INDEX16, e >> 6u)];
        if ((base & 0x80000000u) != 0u) {
            uint o = (base & 0x7FFFFFFFu) + 2u * (e & 63u);
            v = uint2(b.index[gated(b, F_INDEX16, o)], b.index[gated(b, F_INDEX16, o + 1u)]);
        } else {
            uint w = b.index[gated(b, F_INDEX16, e)];
            v.x = base + (w & 0xFFFFu);
            v.y = v.x + uint(int(w) >> 16);
        }
    } else v = uint2(b.index[gated(b, F_INDEX, 2u * e)], b.index[gated(b, F_INDEX, 2u * e + 1u)]);
    if ((b.flags & F_INDEX_MAP) != 0u) v = uint2(b.index_map[gated(b, F_INDEX_MAP, v.x)], b.index_map[gated(b, F_INDEX_MAP, v.y)]);
    return v;
}

// Point k (0 or 1) of element e with `per` points per element
uint point_of(Batch b, uint e, uint k, uint per) {
    uint i = e * per + k;
    if (b.kind == KIND_CAPSULES && in_runs(b, e)) {
        uint2 pr = run_pair(b, e);
        uint w = k == 0u ? pr.x : pr.y;
        return ((b.flags & F_INDEX_MAP) != 0u) ? b.index_map[gated(b, F_INDEX_MAP, w)] : w;
    }
    uint v = ((b.flags & F_INDEX) == 0u) ? i
           : (b.kind == KIND_CAPSULES && (b.flags & F_INDEX16) != 0u) ? compact_point(b, e, k)
           : b.index[gated(b, F_INDEX, i)];
    if (b.kind == KIND_SPHERES && (b.flags & F_SPL_INDEX) != 0u) v &= 0x3FFFFFFFu;    // (SPLINE_POINT)
    return ((b.flags & F_INDEX_MAP) != 0u) ? b.index_map[gated(b, F_INDEX_MAP, v)] : v;
}

Mat load_transform(float4* t, uint inst) {
    Mat m;
    m.c0 = t[inst * 4u + 0u];
    m.c1 = t[inst * 4u + 1u];
    m.c2 = t[inst * 4u + 2u];
    m.c3 = t[inst * 4u + 3u];
    return m;
}

// A point's radius: its own, or its type's (F_RADIUS_TABLE; the type comes in
// the same load as the position when the points are float4). The lookup read
// from memory costs the GTX 1060's refit at 10M atoms 0.04 ms over a float
// radius (md_render_bench, "-- radii"). Copied into group memory first it
// cost 0.1 ms more (the copy and a barrier per group), and the kernels that
// did it took more registers (the refit 56 -> 64, the cull and the compute
// raster 80 -> 96).
float point_radius(Batch b, uint pi) {
    if ((b.flags & F_RADIUS) == 0u) return 0.0;
    uint t;
    uint rs = (b.p->pr0.has_types | b.p->pr1.has_types) != 0u ? point_runs_set(b, pi) : 2u;
    uint rst = b.rad_stride;                          // bit 16: uint16 at an odd half word; bit 17: per attribute
    if (rs < 2u && point_runs(b, rs).has_types != 0u) {
        uint4 rec;
        uint2 re = point_run_entry(b, rs, pi, rec);
        t = point_runs(b, rs).types[re.y];            // its template's
        if (point_runs(b, rs).has_types == 2u) return asfloat(t);   // a radius
    } else if ((rst & 0xFFFFu) == 2u) {               // uint16 types
        uint i = ((rst & (1u << 17)) != 0u ? attr_of(b, pi) : pi) + ((rst >> 16) & 1u);
        t = (asuint(b.radius[i >> 1u]) >> ((i & 1u) * 16u)) & 0xFFFFu;
        if ((b.flags & F_RADIUS_TABLE) == 0u) return 0.0;
    } else {
        uint i = (rst & (1u << 17)) != 0u ? attr_of(b, pi) : gated(b, F_RADIUS, pi);
        float v = b.radius[i * ((rst & 0xFFFFu) >> 2)];
        if ((b.flags & F_RADIUS_TABLE) == 0u) return v;
        t = asuint(v);
    }
    return t < b.radius_table_count ? b.radius_table[t < b.radius_table_count ? t : 0u] : 0.0;
}

float sphere_radius(Batch b, uint pi) {
    float r = point_radius(b, pi);
    return r * b.s0 + b.s1;
}

// A capsule's own factor on its radius (radius_scale)
float capsule_scale(Batch b, uint e) {
    return (b.flags & F_RADIUS_SCALE) != 0u ? b.radius_scale[gated(b, F_RADIUS_SCALE, e)] : 1.0;
}

float capsule_radius(Batch b, uint e) {
    return b.s0 * capsule_scale(b, e);
}

// Clip-space w of view-space point p, and the world size of a pixel there
float w_clip(ViewData v, float3 p) {
    return v.proj0.w * p.x + v.proj1.w * p.y + v.proj2.w * p.z + v.proj3.w;
}

float pixel_size(ViewData v, float w) {
    return 2.0 * v.viewport.w * w / abs(v.proj1.y);
}

// A shaped capsule's radii at its two ends (F_SHAPED), view space: the
// batch's radius at a and cap_end at c, times k (its scale, the instance's,
// a fade's); with F_RADIUS_PX, cap_px pixels times k at each, the capsule
// first cut short at the near plane (false: wholly in front of it).
bool capsule_shape(ViewData v, Batch b, float k, inout float3 a, inout float3 c, out float2 rr) {
    rr = float2(b.s0, b.cap_end) * k;
    if ((b.flags & F_RADIUS_PX) == 0u) return true;
    bool fa = a.z > v.near_z, fc = c.z > v.near_z;
    if (fa && fc) return false;
    if (fa) a = lerp(c, a, (v.near_z - c.z) / (a.z - c.z));
    if (fc) c = lerp(a, c, (v.near_z - a.z) / (c.z - a.z));
    float px = b.cap_px * k;
    rr = float2(pixel_size(v, w_clip(v, a)), pixel_size(v, w_clip(v, c))) * px;
    return true;
}

// ---------------------------------------------------------------------------
// Meshlets (F_MESHLETS, md_render_meshlets_t)
// ---------------------------------------------------------------------------
// Up to 64 triangles over up to 64 vertices of their own: element 64 m + t is triangle t of meshlet m (none past its
// count). A vertex is a point (its attributes, colours, values, normal, velocity) and a position on the mesh's grid,
// 16 bits an axis past its meshlet's base: decoded alike by every stage, by fma (one rounding), so a point two
// meshlets share is the same position in both, whichever raster draws them.
static const uint MESHLET_TRIS = 64u;
struct Meshlet {
    uint  vo;           // its first vertex (msh_ref, msh_pos)
    uint  to;           // its first triangle (msh_tri)
    uint  vc;
    uint  tc;
    uint3 base;         // on the grid
    uint  pack;         // its positions' packing: 0 16 bits an axis (uint2), else 1 << 31 | bx | by << 8 | bz << 16 (uint)
};
Meshlet meshlet_at(Batch b, uint m) {
    uint4 h0 = b.p->msh[2u * m], h1 = b.p->msh[2u * m + 1u];
    Meshlet ml;
    ml.vo = h0.x; ml.to = h0.y; ml.vc = h0.z & 0xFFu; ml.tc = (h0.z >> 8) & 0xFFu;
    ml.base = h1.xyz;
    ml.pack = h1.w;
    return ml;
}
// Triangle t's corners, its meshlet's vertices
uint3 meshlet_tri(Batch b, Meshlet ml, uint t) {
    uint w = b.p->msh_tri[ml.to + t];
    return uint3(w & 0xFFu, (w >> 8) & 0xFFu, (w >> 16) & 0xFFu);
}
uint meshlet_ref(Batch b, Meshlet ml, uint k) { return b.p->msh_ref[ml.vo + k]; }
// n bits of w from bit `at` (at + n <= 32; no shift of 32)
uint bits_at(uint w, uint at, uint n) { return n == 0u ? 0u : (w >> at) & (0xFFFFFFFFu >> (32u - n)); }
// Vertex k's position, batch space
float3 meshlet_pos(Batch b, Meshlet ml, uint k) {
    uint3 q;
    if ((ml.pack & 0x80000000u) != 0u) {        // 32 bits, split by the meshlet's extent
        uint w  = ((uint*)b.p->msh_pos)[ml.vo + k];
        uint bx = ml.pack & 0xFFu, by = (ml.pack >> 8) & 0xFFu, bz = (ml.pack >> 16) & 0xFFu;
        q = ml.base + uint3(bits_at(w, 0u, bx), bits_at(w, bx, by), bits_at(w, bx + by, bz));
    } else {
        uint2 w = b.p->msh_pos[ml.vo + k];
        q = ml.base + uint3(w.x & 0xFFFFu, w.x >> 16, w.y & 0xFFFFu);
    }
    float4 g = b.p->msh_grid;
    return float3(fma(g.w, float(q.x), g.x), fma(g.w, float(q.y), g.y), fma(g.w, float(q.z), g.z));
}
// A meshlet list entry (Lists.msw, mhw, mtr: its cluster work less its batch's, its slot + 1 << 20): its batch, its
// instance, the meshlet
struct MeshletEnt {
    uint slot;
    uint inst;
    uint m;
};
MeshletEnt meshlet_ent(BatchData* batches, uint2 en) {
    MeshletEnt r;
    r.slot = (en.y >> 20) - 1u;
    uint cc = max(batches[r.slot].cluster_count, 1u);
    r.inst = en.x / cc;
    r.m    = en.x - r.inst * cc;
    return r;
}
// The meshlet of hardware slot s (meshlet_vs' instance): mhw's, or past its spare entry mtr's
uint2 meshlet_slot_entry(Lists L, uint s) {
    uint ch = L.cap(L_MHW);
    return s <= ch ? L.mhw[s] : L.mtr[s - ch - 1u];
}
// Whether a meshlet's triangle is drawn: its corners' attributes visible (tri_state's test, without the states)
bool meshlet_tri_visible(Batch b, Meshlet ml, uint3 c) {
    if ((b.flags & (F_VISIBLE0 | F_VISIBLE1)) == 0u) return true;
    return attr_visible(b, attr_of(b, meshlet_ref(b, ml, c.x))) && attr_visible(b, attr_of(b, meshlet_ref(b, ml, c.y))) &&
           attr_visible(b, attr_of(b, meshlet_ref(b, ml, c.z)));
}

// A triangle's points, its corners in order
uint3 tri_points(Batch b, uint e) {
    if ((b.flags & F_MESHLETS) != 0u) {
        Meshlet ml = meshlet_at(b, e >> 6);
        uint3   c  = meshlet_tri(b, ml, min(e & 63u, max(ml.tc, 1u) - 1u));
        return uint3(meshlet_ref(b, ml, c.x), meshlet_ref(b, ml, c.y), meshlet_ref(b, ml, c.z));
    }
    return uint3(point_of(b, e, 0u, 3u), point_of(b, e, 1u, 3u), point_of(b, e, 2u, 3u));
}

// A triangle: its points and, with `geo`, its corners' positions (batch space). ok false for a meshlet's slot past
// its count, which is no triangle
struct Tri {
    bool   ok;
    uint3  p;
    float3 l0;
    float3 l1;
    float3 l2;
};
Tri tri_of(Batch b, uint e, bool geo) {
    Tri r;
    r.ok = true;
    r.l0 = float3(0.0); r.l1 = float3(0.0); r.l2 = float3(0.0);
    if ((b.flags & F_MESHLETS) != 0u) {
        Meshlet ml = meshlet_at(b, e >> 6);
        uint    t  = e & 63u;
        r.ok = t < ml.tc;
        uint3 c = meshlet_tri(b, ml, min(t, max(ml.tc, 1u) - 1u));
        r.p = uint3(meshlet_ref(b, ml, c.x), meshlet_ref(b, ml, c.y), meshlet_ref(b, ml, c.z));
        if (geo) { r.l0 = meshlet_pos(b, ml, c.x); r.l1 = meshlet_pos(b, ml, c.y); r.l2 = meshlet_pos(b, ml, c.z); }
        return r;
    }
    r.p = uint3(point_of(b, e, 0u, 3u), point_of(b, e, 1u, 3u), point_of(b, e, 2u, 3u));
    if (geo) { r.l0 = load_pos(b, r.p.x); r.l1 = load_pos(b, r.p.y); r.l2 = load_pos(b, r.p.z); }
    return r;
}

// A triangle's state bits (all its corners'), and whether all its corners are visible
uint tri_state(Batch b, uint3 p, out bool vis) {
    uint a0 = attr_of(b, p.x), a1 = attr_of(b, p.y), a2 = attr_of(b, p.z);
    vis = attr_visible(b, a0) && attr_visible(b, a1) && attr_visible(b, a2);
    return st_meet(st_meet(attr_state(b, a0), attr_state(b, a1)), attr_state(b, a2));
}

// A point's normal (F_TRI_NORMAL), batch space
float3 load_normal(Batch b, uint i) {
    uint* p = b.tri_normal + i * (b.tri_nstride >> 2);
    if ((b.flags & F_TRI_OCT) != 0u) {          // octahedral, 16-bit snorm an axis (md_render_pack_normal)
        uint   w = p[0];
        float2 e = max(float2(float(int(w << 16) >> 16), float(int(w) >> 16)) * (1.0 / 32767.0), float2(-1.0));
        float3 n = float3(e, 1.0 - abs(e.x) - abs(e.y));
        if (n.z < 0.0) n.xy = (1.0 - abs(n.yx)) * select(n.xy >= 0.0, float2(1.0), float2(-1.0));
        return normalize(n);
    }
    return float3(asfloat(p[0]), asfloat(p[1]), asfloat(p[2]));
}

// The larger of a capsule's radii per unit of its factor (capsule_scale):
// in pixels, any (the cluster's pad is the view's, cluster_sphere)
float capsule_reach(Batch b) {
    if ((b.flags & F_RADIUS_PX) != 0u) return b.cap_px;
    return (b.flags & F_SHAPED) != 0u ? max(b.s0, b.cap_end) : b.s0;
}

// The instance's (coordinate set's: with_inst_set) root: its box, largest factor in lo.w (refit_roots), and its
// counts of visible elements and clusters with any
float4 root_lo(Batch b) { return b.p->roots[3u * b.si_ + 0u]; }
float4 root_hi(Batch b) { return b.p->roots[3u * b.si_ + 1u]; }
uint2  root_n(Batch b)  { return asuint(b.p->roots[3u * b.si_ + 2u].xy); }

// How far an element reaches past its points, of a box whose largest factor (radius) is w: a box's lo.w
float elem_pad(Batch b, float w) {
    return b.kind == KIND_SPHERES ? w * b.s0 + b.s1 : b.kind == KIND_SPLINES ? w : b.kind == KIND_TRIANGLES ? 0.0 : w * capsule_reach(b);
}

// A batch whose instances are drawn in groups of copies with aggregates, their lead (its own groups, not another's)
bool agg_lead_batch(Batch b) {
    return b.p->copy_mode == COPY_GROUPS && b.p->agg_data != nullptr && b.p->agg_lead == 0u;
}

// ---------------------------------------------------------------------------
// Rays and intersections (view space)
// ---------------------------------------------------------------------------

struct Ray { float3 o; float3 d; };

// Every multiply-add explicit: the compute raster and the fragment shaders
// must make the same ray to the bit, and under fast math a compiler may fuse
// a * b + c in one stage and not in another (a jittered projection's inverse
// has terms that make the two differ)
float3 unproject(Mat inv_proj, float2 ndc, float z) {
    float4 p = fma(inv_proj.c0, float4(ndc.x), fma(inv_proj.c1, float4(ndc.y), fma(inv_proj.c2, float4(z), inv_proj.c3)));
    return p.xyz / p.w;
}

// The ray of pixel position `pix` (pixel units, top-left origin; a pixel's
// centre is at +0.5), through the projection as it was rasterised.
float2 pixel_ndc(ViewData v, float2 pix) {
    return float2(fma(pix.x, v.viewport.z * 2.0, -1.0), fma(-pix.y, v.viewport.w * 2.0, 1.0));
}

Ray pixel_ray(ViewData v, float2 pix) {
    float2 ndc = pixel_ndc(v, pix);
    Ray r;
    r.o = unproject(M(v, inv_proj), ndc, 1.0);          // near plane under reverse Z
    float3 f = unproject(M(v, inv_proj), ndc, 0.5);
    r.d = normalize(f - r.o);
    return r;
}

// The ray moved along itself to its point nearest p, and tc, how far: a t of
// the moved ray plus tc is one of the ray. The intersections whose t is a
// root of a quadratic or a quartic are solved from there, near their
// primitive (a plane's is linear in its distance: from the origin). From the
// ray's origin the primitive's distance enters squared, and a float rounds
// that square by more than the primitive's own squares far away (some A^2 at
// 8000 A): hits lost and normals turned, in rings about the view's centre,
// where the rounding of r.d (which grows with the distance from it) adds its
// share. From near the primitive the squares are of its size; of the
// distance only the moved origin's rounding is left, an ulp of it, far below
// a pixel.
Ray ray_near(Ray r, float3 p, out float tc) {
    tc = dot(p - r.o, r.d);
    Ray n;
    n.o = fma(r.d, float3(tc), r.o);
    n.d = r.d;
    return n;
}

// ray_near the point of the segment pa-pb nearest the ray: a long one (a line
// through the near plane, a cell's edge) is hit far from its middle.
Ray ray_near_segment(Ray r, float3 pa, float3 pb, out float tc) {
    float3 ba  = pb - pa, ao = pa - r.o;
    float3 bx  = cross(ba, r.d);
    float  den = dot(bx, bx);
    float  s   = den > 0.0 ? saturate((dot(ao, r.d) * dot(ba, r.d) - dot(ba, ao)) / den) : 0.5;
    return ray_near(r, fma(ba, float3(s), pa), tc);
}

// The nearer root's t, or -1 for a miss. `h_clamped`: return the closest
// approach for a miss (resolve must not lose a pixel the raster kept to a
// rounding difference).
float sphere_hit(Ray r, float3 c, float rad, bool h_clamped) {
    float  tc;
    Ray    l  = ray_near(r, c, tc);
    float3 oc = l.o - c;
    float  b  = dot(oc, l.d);
    float  cc = dot(oc, oc) - rad * rad;
    float  h  = b * b - cc;
    if (h < 0.0) {
        if (!h_clamped) return -1.0;
        h = 0.0;
    }
    return tc - b - sqrt(h);
}

// ---- An aggregate's shape (agg_stats; the splats'): its centre and bound (the longest semi-axis), and a float4: its
// axes' rotation, a unit quaternion's x, y, z (w >= 0, from them), and in w, -(1 + k) for the semi-axes of the
// ellipsoid of uniform density of its covariance (a = sqrt(5 variance)) as 6 bits each of the bound (k = fx | fy << 6 |
// fz << 12, f / 63; at least 1) and its surface's roughness in 6 more (fs << 18, ell_rough: 0 smooth). In the
// batch's space (the instances' transforms applied).
void ell_axes_b(float4 sh, float r, out float3 c0, out float3 c1, out float3 c2, out float3 sa) {     // (the batch's space)
    float3 q = sh.xyz;
    float  w = sqrt(max(1.0 - dot(q, q), 0.0));
    c0 = float3(1.0 - 2.0 * (q.y * q.y + q.z * q.z), 2.0 * (q.x * q.y + w * q.z), 2.0 * (q.x * q.z - w * q.y));
    c1 = float3(2.0 * (q.x * q.y - w * q.z), 1.0 - 2.0 * (q.x * q.x + q.z * q.z), 2.0 * (q.y * q.z + w * q.x));
    c2 = float3(2.0 * (q.x * q.z + w * q.y), 2.0 * (q.y * q.z - w * q.x), 1.0 - 2.0 * (q.x * q.x + q.y * q.y));
    uint k = uint(-sh.w - 1.0);
    sa = r * max(float3(float(k & 63u), float((k >> 6) & 63u), float((k >> 12) & 63u)), float3(1.0)) / 63.0;
}
void ell_axes(ViewData v, float4 sh, float r, out float3 u0, out float3 u1, out float3 u2, out float3 sa) {
    float3 c0, c1, c2;
    ell_axes_b(sh, r, c0, c1, c2, sa);
    u0 = mulv(M(v, view), c0);
    u1 = mulv(M(v, view), c1);
    u2 = mulv(M(v, view), c2);
}

// An ellipsoid's roughness s (0..1): of the aggregates, 1 - cos of the half-angle of the caps its instances' spheres
// show (agg_stats: their spacing to their radius). Its shading's normal: the visible normals' mean, the ellipsoid's
// pulled toward the eye: the caps face it where the ellipsoid is seen edge-on (spheres touching, s 1, seen at a
// grazing angle: the mean of the quarter of each facing the eye and up, 32 degrees from the eye, normal weight
// 0.39 to the eye's 0.61). Its darkening is in its colour (agg_stats).
float ell_rough(float4 sh) { return float((uint(-sh.w - 1.0) >> 18) & 63u) / 63.0; }
float3 ell_shading_normal(float3 n, float3 to_eye, float rough) {
    return normalize(n * (1.0 - 0.61 * rough) + to_eye * (0.61 * rough));
}

// Ray against the capsule pa-pb of radius rad (Quilez). t, or -1.
float capsule_hit(Ray r, float3 pa, float3 pb, float rad) {
    float  tc;
    Ray    l    = ray_near_segment(r, pa, pb, tc);
    float3 ba   = pb - pa;
    float3 oa   = l.o - pa;
    float  baba = dot(ba, ba);
    float  bard = dot(ba, l.d);
    float  baoa = dot(ba, oa);
    float  rdoa = dot(l.d, oa);
    float  oaoa = dot(oa, oa);
    float  a    = baba - bard * bard;
    float  b    = baba * rdoa - baoa * bard;
    float  c    = baba * oaoa - baoa * baoa - rad * rad * baba;
    float  h    = b * b - a * c;
    if (h >= 0.0 && a > 1e-12 * baba) {
        float t = (-b - sqrt(h)) / a;
        float y = baoa + t * bard;
        if (y > 0.0 && y < baba) return tc + t;
    }
    // the caps
    float best = -1.0;
    float t0 = sphere_hit(r, pa, rad, false);
    if (t0 >= 0.0) best = t0;
    float t1 = sphere_hit(r, pb, rad, false);
    if (t1 >= 0.0 && (best < 0.0 || t1 < best)) best = t1;
    return best;
}

// Dashed capsules (F_DASHED): the segment between the spheres at the ends
// (element_geo trims it), dashes along it. The pattern of one of length len:
// as many as come closest to the batch's lengths, at least two, stretched
// alike so that the first starts at its start and the last ends at its end.
// (dash, period).
float2 dash_pattern(Batch b, float len, float s) {
    float D = b.dash * s, G = b.gap * s;
    float n = max(2.0, round((len + G) / (D + G)));
    float k = len / (n * D + (n - 1.0) * G);
    return float2(D * k, (D + G) * k);
}

// The trimmed ends of capsule pa-pb of radius rad: where the dashes' rim
// meets the sphere at each point (of the point's radius times the batch's
// end_scale plus end_add, times the instance's scale s), as md_gl's. False
// where too little is left between them, not half a dash: the spheres all
// but touch.
float dash_inset(float re, float rad) { return sqrt(max(re * re - rad * rad, 0.0)); }

bool dash_trim(Batch b, uint p0, uint p1, float s, float rad, inout float3 pa, inout float3 pb) {
    float3 ax  = pb - pa;
    float  len = length(ax);
    float  ia  = dash_inset((point_radius(b, p0) * b.end_scale + b.end_add) * s, rad);
    float  ib  = dash_inset((point_radius(b, p1) * b.end_scale + b.end_add) * s, rad);
    float  span = len - ia - ib;
    if (!(span > 0.0) || (ia + ib > 0.0 && span <= 0.5 * b.dash * s)) return false;
    float3 u = ax / len;
    pa += u * ia;
    pb -= u * ib;
    return true;
}

// Ray against a dashed capsule (the trimmed pa-pb): flat-ended cylinders of
// radius rad, the first from pa, `dash` long and `period` apart, the last
// ending at pb. The ray's place along the axis, y, is linear in t: within
// the infinite cylinder (t0 .. t1) it hits where it enters, through the
// side, if y is in a dash there; else where y next reaches a dash's end in
// its direction, through that flat end, if still within. t (-1: none) and
// the normal.
float dash_hit(Ray r, float3 pa, float3 pb, float rad, float dash, float period, out float3 n) {
    n = -r.d;
    float3 ba  = pb - pa;
    float  len = length(ba);
    if (!(len > 0.0) || !(period > 0.0)) return -1.0;
    float3 u  = ba / len;
    float  tc;
    Ray    l  = ray_near_segment(r, pa, pb, tc);    // the t below are of l
    float3 oa = l.o - pa;
    float  du = dot(l.d, u), ou = dot(oa, u);
    float3 dp = l.d - u * du, op = oa - u * ou;      // across the axis
    float  A = dot(dp, dp), B = dot(dp, op), C = dot(op, op) - rad * rad;
    float  t0 = -3.0e38, t1 = 3.0e38;
    if (A > 1e-12) {
        float h = B * B - A * C;
        if (h < 0.0) return -1.0;
        h  = sqrt(h);
        t0 = (-B - h) / A;
        t1 = (-B + h) / A;
    } else if (C > 0.0) {
        return -1.0;                                 // along the axis, outside it
    }
    float ts = max(t0, -tc);                         // from r's origin on
    if (ts > t1) return -1.0;
    float y  = ou + ts * du;
    float kf = floor(y / period);
    if (y >= 0.0 && y <= len && y - kf * period <= dash) {
        if (ts == t0) n = (op + dp * ts) / rad;       // the side
        return tc + ts;
    }
    float yb;                                        // the end it reaches next
    if (du > 0.0) {
        if (y > len) return -1.0;
        yb = y < 0.0 ? 0.0 : (kf + 1.0) * period;    // the next dash's start
        if (yb > len - dash + 1e-6 * len) return -1.0;
    } else if (du < 0.0) {
        if (y < 0.0) return -1.0;
        yb = y > len ? len : kf * period + dash;     // the last dash's end
    } else {
        return -1.0;
    }
    float tb = ts + (yb - y) / du;
    if (tb > t1) return -1.0;
    n = du > 0.0 ? -u : u;
    return tc + tb;
}

// The unit direction a displaced capsule pa-pb (view space) of element e is
// moved along (md_render.h): the line of its side (in the points' space, by
// T, of scale s), its length its weight, and the line perpendicular to the
// capsule and the view, of weight 1/50, averaged as lines: by their doubled
// angles about the axis in the basis (u, v), u the view's. Then towards the
// side.
float3 capsule_side(ViewData v, Mat T, float s, Batch b, uint e, float3 pa, float3 pb) {
    float3 ax = pb - pa;
    float  l2 = dot(ax, ax);
    float3 z  = l2 > 1e-30 ? ax * rsqrt(l2) : float3(0.0, 0.0, 1.0);
    float3 w  = v.ortho != 0u ? float3(0.0, 0.0, 1.0) : -0.5 * (pa + pb);
    float3 u  = cross(z, w);
    if (dot(u, u) <= 1e-12 * dot(w, w)) u = cross(z, abs(z.x) < 0.9 ? float3(1.0, 0.0, 0.0) : float3(0.0, 1.0, 0.0));
    u = normalize(u);
    if ((b.flags & F_SIDE) == 0u) return u;
    float3 sv = mulv(M(v, view), mulv(T, b.cap_side[gated(b, F_SIDE, e)].xyz)) / max(s, 1e-30);
    float3 vv = cross(z, u);
    float  x  = dot(sv, u), y = dot(sv, vv), m2 = x * x + y * y;
    float2 q  = float2(0.02, 0.0);
    if (m2 > 0.0) q += float2(x * x - y * y, 2.0 * x * y) * rsqrt(m2);
    // half the angle of q: (cos, sin) along (|q| + q.x, q.y) and along (q.y, |q| - q.x), the larger
    float  ql = length(q);
    float2 h  = q.x >= 0.0 ? float2(ql + q.x, q.y) : float2(q.y, ql - q.x);
    float  hh = dot(h, h);
    if (!(hh > 0.0)) return u;
    h *= rsqrt(hh);
    float3 d = h.x * u + h.y * vv;
    return dot(d, sv) < 0.0 ? -d : d;
}

// A displaced capsule's ends pulled in (md_render.h): by its displacement d
// times each end's miter (side.w, two halves) and by trim of its length,
// together at most four fifths of it
float2 capsule_pull(Batch b, uint e, float len, float d) {
    float2 m = float2(0.0);
    if ((b.flags & F_SIDE) != 0u) {
        uint w = asuint(b.cap_side[gated(b, F_SIDE, e)].w);
        m = float2(md_half_to_float(w & 0xFFFFu), md_half_to_float(w >> 16u));
    }
    float2 p = m * d + b.cap_trim * len;
    float  s = p.x + p.y;
    return s > 0.8 * len ? p * (0.8 * len / s) : p;
}

void capsule_displace(Batch b, uint e, float3 side, float rad, inout float3 pa, inout float3 pb) {
    float  d   = abs(b.cap_offset) * rad;
    float3 dsp = side * (b.cap_offset * rad);
    float3 ax  = pb - pa;
    float  len = length(ax);
    float2 pl  = len > 0.0 ? capsule_pull(b, e, len, d) : float2(0.0);
    float3 u   = len > 0.0 ? ax / len : float3(0.0);
    pa += dsp + u * pl.x;
    pb += dsp - u * pl.y;
}

float capsule_param(float3 p, float3 pa, float3 pb) {
    float3 ba = pb - pa;
    return saturate(dot(p - pa, ba) / max(dot(ba, ba), 1e-20));
}

float clip_depth(ViewData v, float3 p) {
    float4 c = mul4(M(v, proj), float4(p, 1.0));
    return c.z / c.w;
}

// Periodic capsules (F_PERIODIC, md_render.h): the lattice translation that
// takes the second point to its image nearest the first, as md_render_mol's
// minimum image (c, then b, then a taken off the difference as often as they
// fit; a reciprocal of 0 takes nothing along its axis). split: it moves.
float3 capsule_shift(Batch b, float3 l0, float3 l1, out bool split) {
    float* c = b.cap_cell;
    float3 ca = float3(c[0], 0.0, 0.0), cb = float3(c[1], c[2], 0.0), cc = float3(c[3], c[4], c[5]);
    float3 d  = l1 - l0;
    float  n2 = round(d.z * c[8]);
    d -= n2 * cc;
    float  n1 = round(d.y * c[7]);
    d -= n1 * cb;
    float  n0 = round(d.x * c[6]);
    split = n0 != 0.0 || n1 != 0.0 || n2 != 0.0;
    return -(n0 * ca + n1 * cb + n2 * cc);
}

// A capsule's points as its batch draws it, in the points' space: periodic,
// the other point of a split capsule at its image nearest the half's own
// (half 0: the second moved, half 1: the first), else as they are. False:
// nothing of it is drawn (whole, by half 0 alone).
bool capsule_images(Batch b, inout float3 l0, inout float3 l1, out bool split) {
    split = false;
    if ((b.flags & F_PERIODIC) == 0u) return true;
    float3 sh = capsule_shift(b, l0, l1, split);
    if (!split) return b.cap_half == 0u;
    if (b.cap_half == 0u) l1 += sh;
    else                  l0 -= sh;
    return true;
}

// Which of a joint capsule's drawn ends lie at its points (bit 0: the first,
// pa; bit 1: the second, pb), of a capsule capsule_images left drawn: a whole
// one both, a split one's half its own point's (the other end is the cut).
uint joint_ends(Batch b, bool split) {
    if ((b.flags & F_PERIODIC) == 0u || !split) return 3u;
    return b.cap_half == 0u ? 1u : 2u;
}

// Joints (md_render_capsule_style_t.joint_key): the spheres where a shown
// capsule of batch a.mode has a round end, marked in their batch's bits
[shader("compute")]
[numthreads(64, 1, 1)]
void joints(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) {
    Args  a = MD_ARGS;
    Batch b = batch_at(a.batches, a.mode);
    Batch s = batch_at(a.batches, b.joint_slot - 1u);
    uint  n = b.count * b.instance_count;
    for (uint w = tid.x; w < n; w += 65535u * 64u) {
        uint inst = w / b.count, e = w - inst * b.count;
        LocalElem l = element_local(with_inst(b, inst), e, true);
        if (!l.ok) continue;
        uint2  pp = capsule_pair(b, e);
        uint   p0 = pp.x, p1 = pp.y;
        float3 l0 = load_pos(b, p0), l1 = load_pos(b, p1);
        bool   split;
        if (!capsule_images(b, l0, l1, split)) continue;
        uint ends = joint_ends(b, split);
        if ((ends & 1u) != 0u) { uint i = inst * s.count + p0; ((Atomic<uint>*)(s.joint_bits + (i >> 5)))->or(1u << (i & 31u)); }
        if ((ends & 2u) != 0u) { uint i = inst * s.count + p1; ((Atomic<uint>*)(s.joint_bits + (i >> 5)))->or(1u << (i & 31u)); }
    }
}

// A split capsule's half of the segment pa-pb (as drawn: trimmed, displaced,
// the whole between the nearest images): to where it crosses the plane
// across it through m, the middle of the whole before those. False: nothing
// of it is left on its half's side.
bool capsule_cut(Batch b, float3 m, inout float3 pa, inout float3 pb) {
    float3 ab = pb - pa;
    float  ll = dot(ab, ab);
    if (!(ll > 0.0)) return false;
    float  t = dot(m - pa, ab) / ll;
    if (b.cap_half == 0u) {
        if (t <= 0.0) return false;
        if (t < 1.0) pb = pa + ab * t;
    } else {
        if (t >= 1.0) return false;
        if (t > 0.0) pa = pa + ab * t;
    }
    return true;
}

// Where a sphere and a capsule are the same surface (the joints of licorice,
// whose spheres have the sticks' radius), the sphere must win whatever path
// rasterised each and in whatever order. Capsule depths are one ulp farther
// (reverse Z: smaller), which breaks exactly those ties and nothing visible.
float capsule_depth(float d) {
    return d > 0.0 ? asfloat(asuint(d) - 1u) : d;
}

// ---------------------------------------------------------------------------
// Ids
// ---------------------------------------------------------------------------

uint2 encode_id(uint slot, uint64_t linear) {
    uint hi = uint(linear >> 32) & 0xFFFFFu;
    return uint2(uint(linear & 0xFFFFFFFFull), ((slot + 1u) << 20) | hi);
}

// ---------------------------------------------------------------------------
// Elements
// ---------------------------------------------------------------------------

struct Elem {
    uint slot;
    uint inst;
    uint e;
};

// An id's linear index (instance x count + element) as (instance, element):
// in 32 bits where it fits, as it nearly always does. A 64-bit division is
// emulated on GPUs: on the HD 530 mask_visible's per pixel cost 17 ms of a
// 2248 x 1152 frame (the GTX 1060 did not notice)
uint2 split_linear(uint2 idv, uint cnt) {
    uint hi = idv.y & 0xFFFFFu;
    if (hi == 0u) { uint q = idv.x / cnt; return uint2(q, idv.x - q * cnt); }
    uint64_t linear = (uint64_t(hi) << 32) | uint64_t(idv.x);
    uint q = uint(linear / uint64_t(cnt));
    return uint2(q, uint(linear - uint64_t(q) * uint64_t(cnt)));
}

Elem decode(BatchData* batches, uint2 ent) {
    Elem el;
    el.slot = (ent.y >> 20) - 1u;
    uint2 ie = split_linear(ent, max(batches[el.slot].count, 1u));
    el.inst = ie.x;
    el.e    = ie.y;
    return el;
}

// An element in view space: spheres a = b = centre; capsules a, b the ends.
// Splines and polygons are heavy code: in a kernel that also takes spheres
// and capsules they would set its registers, and so its occupancy, for all
// of them (splines took resolve from 168 to 242 on Pascal, the compute
// raster from 80 to 168). So the kernels that run per element or per pixel
// come in twins: the main one takes spheres and capsules, its twin (SPL 1)
// splines and polygons, and the twin is dispatched only for frames that
// have those. Both walk the same work; each passes over what is the other's.
bool heavy_kind(uint kind) { return kind == KIND_SPLINES || kind == KIND_POLYGONS; }
bool kind_taken<let SPL : int>(uint kind) {
    return SPL != 0 ? heavy_kind(kind) : !heavy_kind(kind);
}

struct Geo {
    bool   ok;                  // visible, of positive radius, not faded
    bool   faded;               // would be drawn but for its batch's fade
    uint   kind;                // the hardware raster's: 0 spheres, 1 capsules, 2 spline parts, 3 polygons, 4 triangles
    uint   st;                  // state bits
    float3 a;
    float3 b;
    float  r;                   // capsules: the larger of rr
    float2 rr;                  // capsules: the radii at a and b (shaped: capsule_shape)
    float3 fa;                  // capsules: the whole's ends, displaced, before a periodic cut and a dash's trim
    float3 fb;                  // (what colours and moves the part drawn: eval_hit's fa, fb)
};

// Fading with distance (md_render_batch_t.fade). A band is a ramp in
// view-space depth: t = saturate(a d + b), 0 where it begins (nearer), 1
// where it ends. Across the far band a batch fades out, across the near one
// in. The host gives the two sides of a handover the same a and b, and each
// side computes t by the same expression: they see the same t to the bit.
float fade_t(float a, float b, float d) { return saturate(fma(a, d, b)); }

// How far through its far band (0 without one) and its near band (1 without
// one) an element at depth d is
float2 fade_ts(Batch b, float d) {
    float to = (b.flags & F_FADE_OUT) != 0u ? fade_t(b.fade_out_a, b.fade_out_b, d) : 0.0;
    float ti = (b.flags & F_FADE_IN)  != 0u ? fade_t(b.fade_in_a,  b.fade_in_b,  d) : 1.0;
    return float2(to, ti);
}

// SHRINK: the size factor
float fade_size(float2 t) { return (1.0 - t.x) * t.y; }

// THIN: an attribute is kept while its hash h (in [0, 1), 24 bits) is at
// least how far through the far band and below how far through the near one.
// Across a shared band the side fading out keeps h >= t and the side fading
// in h < t: each attribute on exactly one side.
uint fade_hash(uint x) {
    x ^= x >> 16; x *= 0x7FEB352Du;
    x ^= x >> 15; x *= 0x846CA68Bu;
    x ^= x >> 16;
    return x;
}
bool fade_keeps(float2 t, uint attr) {
    float h = float(fade_hash(attr) >> 8) * (1.0 / 16777216.0);
    return h >= t.x && h < t.y;
}
// ... the far band by one attribute, the near band by another (keyed: the key point's, the point's own)
bool fade_keeps2(float2 t, uint attr_out, uint attr_in) {
    float ho = float(fade_hash(attr_out) >> 8) * (1.0 / 16777216.0);
    float hi = float(fade_hash(attr_in) >> 8) * (1.0 / 16777216.0);
    return ho >= t.x && hi < t.y;
}

// Keyed (md_render_fade_t.key): the point that stands for point pi in the
// far band, whose depth decides how far through it pi is and whose attribute
// THIN hashes there; unkeyed, pi itself. The near band is pi's own. Spheres
// take their depths here whether keyed or not, so a keyed batch and one of
// the stand-ins themselves compute them with the same instructions from the
// same positions: the same t to the bit. (A level between two: in by its
// own, out by its stand-in's.)
// Whether a stage after the cull applies the fade again: for the state lists
// (listed without it: the mask's raster drops the faded) always; for the
// visibility lists only where it scales (SHRINK), as THIN only drops and the
// cull has dropped those (a keyed fade's two dependent loads would be paid
// per corner in a vertex stage).
bool fade_again(Batch b, uint list) {
    return list == 2u || list == 3u || list == 5u || list == 7u || (b.flags & F_FADE_SHRINK) != 0u;
}

uint fade_point(Batch b, uint pi) {
    return (b.flags & F_FADE_KEY) != 0u ? b.fade_key[gated(b, F_FADE_KEY, pi)] : pi;
}
float fade_depth(ViewData v, Batch b, Mat T, uint kp) {
    return -mulp(M(v, view), mulp(T, load_pos(b, kp))).z;
}
// How far through its far band (by its key point kp) and its near band (by itself) point pi is
float2 fade_ts_keyed(ViewData v, Batch b, Mat T, uint pi, uint kp) {
    float2 tk = fade_ts(b, fade_depth(v, b, T, kp));
    if (kp == pi || (b.flags & F_FADE_IN) == 0u) return tk;
    return float2(tk.x, fade_ts(b, fade_depth(v, b, T, pi)).y);
}

// ---------------------------------------------------------------------------
// Splines (md_render_spline_style_t): a stadium swept along a uniform cubic
// B-spline. Element e is control point e and draws its part: the curve
// parameter u in [-0.5, 0.5] around it (u = 0 at e), [0, 0.5] for the first
// of a spline and [-0.5, 0] for the last. The part is cut into K pieces
// (more the more it bends on screen); a piece is the ball of the radius
// around the segments between its two cross sections: the rims, two
// capsules along the ends of the cross sections, and the faces, two
// bilinear patches at the radius on either side. Neighbouring parts compute their shared
// cross section from the same control points with the same expressions:
// they meet exactly. Every stage (cull, both rasters, resolve, pick, mask)
// builds the part with spline_part and cuts it with spline_pieces, so they
// agree to the bit.
// ---------------------------------------------------------------------------

static const uint SPLINE_FIRST = 0x80000000u;
static const uint SPLINE_LAST  = 0x40000000u;
static const uint SPLINE_POINT = 0x3FFFFFFFu;

struct SplinePart {
    bool   ok;
    float3 p0, p1, p2, p3, p4;  // control points e-2 .. e+2 in view space, mirrored past the ends
    float3 w0, w1, w2, w3, w4;  // their axes, unit, the sign the caller gave
    float  u0, u1;              // the part's range of u
    float  a0, a1;              // half widths at u0 and u1 (scaled, shrunk)
    float  r0, r1;              // radii at u0 and u1 (scaled, shrunk)
    float  ru0, ru1;            // the radius's rate along u at u0 and u1: at
                                // a joint without a cap the mean of the two
                                // parts' (spline_frame's tilt, continuous)
    uint   caps;                // 1: a cap at u0, 2: at u1
    uint   nb;                  // its neighbours' elements (spl_pack_nb; not in its record)
};

float3 spline_axis_of(Batch b, uint e) {
    return (b.flags & F_SPL_AXIS) != 0u ? b.spl_axis[gated(b, F_SPL_AXIS, e)].xyz : float3(0.0);
}

// e's axis in view space, of unit length (0 stays 0): the blend weighs every
// control point alike, whatever the length the caller gave
float3 spline_axis_view(Mat V, Mat T, Batch b, uint e) {
    float3 w  = mulv(V, mulv(T, spline_axis_of(b, e)));
    float  ww = dot(w, w);
    return ww > 1e-30 ? w * rsqrt(ww) : float3(0.0);
}

// e's part's profile: half width at its start and end, radius at its start
// and end; without a profile the batch's flat (s1) and radius (s0)
float4 spline_profile_of(Batch b, uint e) {
    return (b.flags & F_SPL_PROFILE) != 0u ? b.spl_profile[gated(b, F_SPL_PROFILE, e)] * b.spl_scale : float4(b.s1, b.s1, b.s0, b.s0);
}

bool spline_visible(Batch b, uint ie) {
    return attr_visible(b, attr_of(b, ie & SPLINE_POINT));
}

// The control points of e's part, batch space: e - 2 .. e + 2, mirrored past
// the spline's ends (where the B-spline then ends at its end point). Through
// its control points (F_SPL_THROUGH) each is moved by one step of the
// inverse of the B-spline's smoothing, (q- + 4 q + q+) / 6: c = (8 q - q- -
// q+) / 6, which leaves an offset of the fourth difference over 36 instead
// of the second over 6 (md_gl's tubes.through). An end
// stays where it is (its mirrored neighbour makes the step nothing). Every
// load past an end behind an if and its index gated (no_null in md_render.c).
// The caller has checked that e is not alone.
struct SplineCtl {
    float3 p0, p1, p2, p3, p4;
    bool   hp, hn, hpp, hnn;            // e - 1, e + 1, e - 2, e + 2 are of the spline
    uint   im, ip;                      // the index entries of e - 1, e + 1 (0 past an end)
    uint   em, ep, emm, epp;            // the neighbours' elements: e - 1, e + 1, e - 2, e + 2, or the kept ones (spl_kept)
    uint   nb;                          // those and the third on either side, packed (spl_pack_nb)
};

// A part's neighbours (their elements, the third ones for F_SPL_THROUGH), 5 bits each as their distance from e:
// before 0..14, after 15..29. With its cluster's ends kept a kept neighbour is at most 8 points on, the third 24.
uint spl_pack_nb(uint e, uint em, uint emm, uint em3, uint ep, uint epp, uint ep3) {
    return min(e - em, 31u) | (min(e - emm, 31u) << 5) | (min(e - em3, 31u) << 10) |
           (min(ep - e, 31u) << 15) | (min(epp - e, 31u) << 20) | (min(ep3 - e, 31u) << 25);
}

// Splines subsampled (ViewData.spl_stride_px > 0, md_render_debug_spline_stride): each cluster of a spline
// batch has a stride this raster, 1, 2, 4 or 8, the largest that keeps its control points at most spl_stride_px
// pixels apart times the stride (cull_clusters decides it once and writes it, Lists.sbits; spl_cluster_level). A
// control point is kept where it is its spline's first or last, its cluster's first or last, or a multiple of its
// cluster's stride from its cluster's first; a kept point's part reaches the kept points before and after it
// (spl_prev, spl_next). Whether a point is kept is of the buffer and integers alone: every kernel, raster, records
// and resolve, finds the same points, and two neighbouring parts the same curve where their clusters' strides
// differ. A cluster's parts reach past its ends at most 9 points (17 through the points): its refit's bounds hold
// those (refit_body). The others are dropped by the cull (OUT_LOD) before anything of them is made.
bool spl_strided(ViewData v, Batch b) { return v.spl_stride_px > 0.0 && b.kind == KIND_SPLINES; }
// The cluster of element e (cluster_range's inverse)
uint cluster_of(Batch b, uint e) {
    if ((b.flags & F_CLUSTERS) == 0u) return e / implicit_cluster(b);
    uint o = b.cluster_offset[0];
    uint lo = 0u, hi = max(b.cluster_count, 1u) - 1u;      // the last c with cluster_offset[c] - o <= e
    while (lo < hi) { uint mid = (lo + hi + 1u) >> 1; if (b.cluster_offset[mid] - o <= e) lo = mid; else hi = mid - 1u; }
    return lo;
}
// A cluster work item's level this raster, as cull_clusters wrote it (Lists.sbits, a float's bits): its stride
// 2^floor(level), 1 to 8, and toward the next the blend frac(level) (spl_ctl_pos). 0 where none was written.
float spl_level_at(uint i) { float l = asfloat(lists_at(MD_ARGS.lists).sbits[i]); return l > 0.0 ? min(l, 3.0) : 0.0; }
uint  spl_stride_of(float l) { return 1u << uint(floor(l)); }
float spl_blend_of(float l) { return l < 3.0 && (MD_ARGS.vd.dbg_probe & 16u) == 0u ? l - floor(l) : 0.0; }   // probe 16: no blend
// The level of a cluster of the view's sphere cs: its parts' control points about a quarter of its longest
// part's box apart (spline_local's: the hull of five points), at its nearest depth; the stride the largest that
// keeps them within spl_stride_px pixels (log2 of their ratio, 0 to 3)
float spl_cluster_level(ViewData v, ClusterSphere cs) {
    float f = M(v, proj).c1.y * 0.5 * v.viewport.y;
    if (v.ortho == 0u) f /= max(-(cs.c.z + cs.r), 1e-3);
    float px = 0.25 * cs.len * f, t = v.spl_stride_px;
    return px > 0.0 ? clamp(log2(t / px), 0.0, 3.0) : 3.0;
}
// A walk along a spline's control points, with the cluster of the point it is at
struct SplWalk { uint q; uint2 rng; uint s; uint c; float beta; };
SplWalk spl_walk_at(Batch b, uint inst, uint q) {
    SplWalk w;
    w.q = q;
    w.c = cluster_of(b, q);
    w.rng = cluster_range(b, w.c);
    float l = spl_level_at(b.cluster_work_offset + inst * b.cluster_count + w.c);
    w.s = spl_stride_of(l);
    w.beta = spl_blend_of(l);
    return w;
}
bool spl_walk_kept(Batch b, SplWalk w) {
    uint iq = b.index[w.q];
    if ((iq & (SPLINE_FIRST | SPLINE_LAST)) != 0u) return true;
    if (w.q == w.rng.x || w.q + 1u == w.rng.y) return true;
    return ((w.q - w.rng.x) % w.s) == 0u;
}
bool spl_kept(ViewData v, Batch b, uint inst, uint q) { return spl_walk_kept(b, spl_walk_at(b, inst, q)); }
SplWalk spl_walk_move(Batch b, uint inst, SplWalk w, bool fwd) {
    w.q = fwd ? w.q + 1u : w.q - 1u;
    if (w.q < w.rng.x || w.q >= w.rng.y) {                  // into the next or previous cluster
        w.c = fwd ? w.c + 1u : w.c - 1u;
        w.rng = cluster_range(b, w.c);
        float l = spl_level_at(b.cluster_work_offset + inst * b.cluster_count + w.c);
        w.s = spl_stride_of(l);
        w.beta = spl_blend_of(l);
    }
    return w;
}
// The kept point before or after q (q not its spline's first or last): within 8, its cluster's ends being kept
uint spl_walk_next(Batch b, uint inst, uint q, bool fwd) {
    SplWalk w = spl_walk_move(b, inst, spl_walk_at(b, inst, q), fwd);
    for (uint i = 0u; i < 8u && !spl_walk_kept(b, w); ++i) w = spl_walk_move(b, inst, w, fwd);
    return w.q;
}
// Control point q's position, blended toward where the next stride's curve would have it: a uniform cubic
// B-spline over the points at stride s is the one over those at 2s where its points lie at the 2s polygon's
// subdivision (those dropped at 2s on the midpoints of their neighbours, those kept at (prev + 6 q + next) / 8).
// At blend 1 the curve is the next stride's, and the next stride takes over without a step. Its spline's and its
// cluster's ends stay where they are. Its neighbours at 2s within its cluster and spline, at most 7 points on.
float3 spl_ctl_pos(uint inst, bool st, Batch b, uint q, float vdt) {
    uint   iq = b.index[q];
    float3 p  = spline_ctl_pos(b, iq & SPLINE_POINT, vdt);
    if (!st) return p;
    SplWalk w = spl_walk_at(b, inst, q);
    if (w.beta <= 0.0 || (iq & (SPLINE_FIRST | SPLINE_LAST)) != 0u || q == w.rng.x || q + 1u == w.rng.y) return p;
    uint s2 = 2u * w.s;
    uint a = q, c = q;
    for (uint k = 0u; k < 8u; ++k) {                    // back to a point kept at 2s: its spline's first, its cluster's, a multiple
        a -= 1u;
        if ((b.index[a] & SPLINE_FIRST) != 0u || a == w.rng.x || ((a - w.rng.x) % s2) == 0u) break;
    }
    for (uint k = 0u; k < 8u; ++k) {
        c += 1u;
        if ((b.index[c] & SPLINE_LAST) != 0u || c + 1u == w.rng.y || ((c - w.rng.x) % s2) == 0u) break;
    }
    float3 pa = spline_ctl_pos(b, b.index[a] & SPLINE_POINT, vdt);
    float3 pc = spline_ctl_pos(b, b.index[c] & SPLINE_POINT, vdt);
    float3 t  = ((q - w.rng.x) % s2) == 0u ? (pa + 6.0 * p + pc) * 0.125 : 0.5 * (pa + pc);
    return lerp(p, t, w.beta);
}
// Element e's profile (spline_profile_of: half widths and radii at its part's ends), blended as its control
// points (spl_ctl_pos) toward the next stride's: a width runs linearly along a part, and a part at stride s covers
// half of one at 2s. One kept at 2s takes the middle half of its own part there (its widths a quarter of the way in
// from either end); one dropped at 2s the last quarter of the part before and the first of the part after. Two
// neighbouring parts' shared end comes of the same part at 2s, alike in both: the caps (spline_part's, where the
// profile steps) stay where the profile steps and fade with it. Its spline's and its cluster's ends stay.
float4 spl_profile(uint inst, bool st, Batch b, uint e) {
    float4 pf = spline_profile_of(b, e);
    if (!st) return pf;
    SplWalk w = spl_walk_at(b, inst, e);
    uint ie = b.index[e];
    if (w.beta <= 0.0 || (ie & (SPLINE_FIRST | SPLINE_LAST)) != 0u || e == w.rng.x || e + 1u == w.rng.y) return pf;
    uint s2 = 2u * w.s;
    float4 t;
    if (((e - w.rng.x) % s2) == 0u) {
        t = float4(lerp(pf.x, pf.y, 0.25), lerp(pf.x, pf.y, 0.75), lerp(pf.z, pf.w, 0.25), lerp(pf.z, pf.w, 0.75));
    } else {
        uint a = e, c = e;                              // the points kept at 2s before and after (spl_ctl_pos')
        for (uint k = 0u; k < 8u; ++k) {
            a -= 1u;
            if ((b.index[a] & SPLINE_FIRST) != 0u || a == w.rng.x || ((a - w.rng.x) % s2) == 0u) break;
        }
        for (uint k = 0u; k < 8u; ++k) {
            c += 1u;
            if ((b.index[c] & SPLINE_LAST) != 0u || c + 1u == w.rng.y || ((c - w.rng.x) % s2) == 0u) break;
        }
        float4 pa = spline_profile_of(b, a), pc = spline_profile_of(b, c);
        t = float4(lerp(pa.x, pa.y, 0.75), lerp(pc.x, pc.y, 0.25), lerp(pa.z, pa.w, 0.75), lerp(pc.z, pc.w, 0.25));
    }
    return lerp(pf, t, w.beta);
}
uint spl_step(Batch b, uint inst, bool st, uint q, bool fwd) {
    if (!st) return fwd ? q + 1u : q - 1u;
    return spl_walk_next(b, inst, q, fwd);
}

// A control point where it was vdt ago (its velocity's): 0, where it is
float3 spline_ctl_pos(Batch b, uint i, float vdt) {
    return vdt != 0.0 ? load_pos(b, i) - load_vel(b, i) * vdt : load_pos(b, i);
}

SplineCtl spline_controls(Batch b, uint e, uint ie) { return spline_controls_at(0u, false, b, e, ie, 0.0); }

// The control points of e's part, as they were vdt ago (spline_ctl_pos)
// The part's neighbours: e +- 1, 2 (and 3, F_SPL_THROUGH), or the kept ones (spl_step, st), packed (spl_pack_nb)
uint spline_neighbours(uint inst, bool st, Batch b, uint e, uint ie) {
    bool hp = (ie & SPLINE_FIRST) == 0u, hn = (ie & SPLINE_LAST) == 0u;
    uint em  = hp ? spl_step(b, inst, st, e, false) : e;
    uint ep  = hn ? spl_step(b, inst, st, e, true) : e;
    bool hpp = hp && (b.index[em] & SPLINE_FIRST) == 0u;
    bool hnn = hn && (b.index[ep] & SPLINE_LAST) == 0u;
    uint emm = hpp ? spl_step(b, inst, st, em, false) : em;
    uint epp = hnn ? spl_step(b, inst, st, ep, true) : ep;
    bool thr = (b.flags & F_SPL_THROUGH) != 0u;
    uint em3 = thr && hpp && (b.index[emm] & SPLINE_FIRST) == 0u ? spl_step(b, inst, st, emm, false) : emm;
    uint ep3 = thr && hnn && (b.index[epp] & SPLINE_LAST) == 0u ? spl_step(b, inst, st, epp, true) : epp;
    return spl_pack_nb(e, em, emm, em3, ep, epp, ep3);
}
SplineCtl spline_controls_at(uint inst, bool st, Batch b, uint e, uint ie, float vdt) {
    return spline_controls_nb(inst, st, b, e, ie, vdt, spline_neighbours(inst, st, b, e, ie));
}
// The controls of the part of e from its neighbours as spline_neighbours gives them (or as a record of it kept them)
SplineCtl spline_controls_nb(uint inst, bool st, Batch b, uint e, uint ie, float vdt, uint nb) {
    SplineCtl k;
    k.nb = nb;
    k.hp = (ie & SPLINE_FIRST) == 0u;
    k.hn = (ie & SPLINE_LAST) == 0u;
    k.im = 0u; k.ip = 0u;
    k.em  = e - (nb & 31u);
    k.emm = e - ((nb >> 5) & 31u);
    k.ep  = e + ((nb >> 15) & 31u);
    k.epp = e + ((nb >> 20) & 31u);
    uint em3 = e - ((nb >> 10) & 31u), ep3 = e + ((nb >> 25) & 31u);
    if (k.hp) k.im = b.index[k.em];
    if (k.hn) k.ip = b.index[k.ep];
    k.hpp = k.hp && (k.im & SPLINE_FIRST) == 0u;
    k.hnn = k.hn && (k.ip & SPLINE_LAST) == 0u;
    uint imm = 0u, ipp = 0u;
    if (k.hpp) imm = b.index[k.emm];
    if (k.hnn) ipp = b.index[k.epp];
    k.p2 = spl_ctl_pos(inst, st, b, e, vdt);
    k.p0 = k.p1 = k.p3 = k.p4 = float3(0.0);
    if (k.hp) k.p1 = spl_ctl_pos(inst, st, b, k.em, vdt);
    if (k.hn) k.p3 = spl_ctl_pos(inst, st, b, k.ep, vdt);
    if (!k.hp) k.p1 = 2.0 * k.p2 - k.p3;
    if (!k.hn) k.p3 = 2.0 * k.p2 - k.p1;
    if (k.hpp) k.p0 = spl_ctl_pos(inst, st, b, k.emm, vdt);
    else       k.p0 = 2.0 * k.p1 - k.p2;
    if (k.hnn) k.p4 = spl_ctl_pos(inst, st, b, k.epp, vdt);
    else       k.p4 = 2.0 * k.p3 - k.p2;
    if ((b.flags & F_SPL_THROUGH) != 0u) {
        bool   hppp = k.hpp && (imm & SPLINE_FIRST) == 0u;
        bool   hnnn = k.hnn && (ipp & SPLINE_LAST) == 0u;
        float3 m3 = float3(0.0), n3 = float3(0.0);
        if (hppp) m3 = spl_ctl_pos(inst, st, b, em3, vdt);
        if (hnnn) n3 = spl_ctl_pos(inst, st, b, ep3, vdt);
        float3 c2 = (k.hp && k.hn)  ? (8.0 * k.p2 - k.p1 - k.p3) / 6.0 : k.p2;
        float3 c1 = (k.hp && k.hpp) ? (8.0 * k.p1 - k.p0 - k.p2) / 6.0 : k.p1;
        float3 c3 = (k.hn && k.hnn) ? (8.0 * k.p3 - k.p2 - k.p4) / 6.0 : k.p3;
        float3 c0 = (k.hpp && hppp) ? (8.0 * k.p0 - m3 - k.p1) / 6.0 : k.p0;
        float3 c4 = (k.hnn && hnnn) ? (8.0 * k.p4 - k.p3 - n3) / 6.0 : k.p4;
        if (!k.hp)  c1 = 2.0 * c2 - c3;     // mirrored again, of the moved ones
        if (!k.hn)  c3 = 2.0 * c2 - c1;
        if (!k.hpp) c0 = 2.0 * c1 - c2;
        if (!k.hnn) c4 = 2.0 * c3 - c2;
        k.p0 = c0; k.p1 = c1; k.p2 = c2; k.p3 = c3; k.p4 = c4;
    }
    return k;
}

// Control point e's part, in view space. fade: the batch's SHRINK applies
// (by e's depth, as element_geo's test).
SplinePart spline_part(ViewData v, Batch b, uint inst, uint e, bool fade) {
    SplinePart sp;
    sp.ok = false;
    sp.p0 = sp.p1 = sp.p2 = sp.p3 = sp.p4 = float3(0.0);
    sp.w0 = sp.w1 = sp.w2 = sp.w3 = sp.w4 = float3(0.0);
    sp.u0 = sp.u1 = 0.0; sp.a0 = sp.a1 = 0.0; sp.r0 = sp.r1 = 0.0; sp.ru0 = sp.ru1 = 0.0; sp.caps = 0u; sp.nb = 0u;
    uint ie = b.index[e];
    bool hp = (ie & SPLINE_FIRST) == 0u;
    bool hn = (ie & SPLINE_LAST) == 0u;
    if (!hp && !hn) return sp;                          // alone: no curve
    Mat  T = inst_transform(b, inst);
    Mat  V = M(v, view);
    SplineCtl k = spline_controls_at(inst, spl_strided(v, b), b, e, ie, 0.0);
    sp.nb = k.nb;
    uint im = k.im, ip = k.ip;
    bool hpp = k.hpp, hnn = k.hnn;
    float s = length(T.c0.xyz);
    sp.p0 = mulp(V, mulp(T, k.p0));
    sp.p1 = mulp(V, mulp(T, k.p1));
    sp.p2 = mulp(V, mulp(T, k.p2));
    sp.p3 = mulp(V, mulp(T, k.p3));
    sp.p4 = mulp(V, mulp(T, k.p4));

    sp.w2 = spline_axis_view(V, T, b, e);
    sp.w1 = sp.w2; sp.w3 = sp.w2;
    if (hp) sp.w1 = spline_axis_view(V, T, b, k.em);
    if (hn) sp.w3 = spline_axis_view(V, T, b, k.ep);
    sp.w0 = sp.w1; sp.w4 = sp.w3;
    if (hpp) sp.w0 = spline_axis_view(V, T, b, k.emm);
    if (hnn) sp.w4 = spline_axis_view(V, T, b, k.epp);

    float4 pf = spl_profile(inst, spl_strided(v, b), b, e);
    float  f  = 1.0;
    if (fade && (b.flags & F_FADE) != 0u && (b.flags & F_FADE_SHRINK) != 0u) f = fade_size(fade_ts(b, -sp.p2.z));
    sp.u0 = hp ? -0.5 : 0.0;
    sp.u1 = hn ?  0.5 : 0.0;
    sp.a0 = max(pf.x, 0.0) * s * f;
    sp.a1 = max(pf.y, 0.0) * s * f;
    sp.r0 = max(pf.z, 0.0) * s * f;
    sp.r1 = max(pf.w, 0.0) * s * f;
    // caps: at the ends of the spline, next to a hidden part, at a step of
    // the profile. Where the joint is smooth, the radius's rate there is the
    // mean of the two parts' (a part's u spans 1, or 0.5 at a spline's end):
    // each part tilts its faces by it (spline_frame), and with a rate of its
    // own each would end its faces at its own tangent point on the joint's
    // balls, a sliver apart
    float rr = (pf.w - pf.z) / (sp.u1 - sp.u0);
    sp.ru0 = rr;
    sp.ru1 = rr;
    if (!hp) sp.caps |= 1u;
    else {
        float4 pm = spl_profile(inst, spl_strided(v, b), b, k.em);
        if (!spline_visible(b, im) || any(pm.yw != pf.xz)) sp.caps |= 1u;
        else sp.ru0 = 0.5 * (rr + (pm.w - pm.z) / ((im & SPLINE_FIRST) != 0u ? 0.5 : 1.0));
    }
    if (!hn) sp.caps |= 2u;
    else {
        float4 pn = spl_profile(inst, spl_strided(v, b), b, k.ep);
        if (!spline_visible(b, ip) || any(pn.xz != pf.yw)) sp.caps |= 2u;
        else sp.ru1 = 0.5 * (rr + (pn.w - pn.z) / ((ip & SPLINE_LAST) != 0u ? 0.5 : 1.0));
    }
    sp.ru0 *= s * f;
    sp.ru1 *= s * f;
    sp.ok = max(sp.r0, sp.r1) > 0.0;
    return sp;
}

// The cross section at u: centre, tangent (unnormalised) and unit axis
// orthogonal to the tangent
struct SplineSection {
    float3 c;
    float3 t;
    float3 w;
};

// The B-spline's weights at u, and of its derivative: on control points
// p0..p3 (x = u + 1) before e, p1..p4 (x = u) from e on
struct SplineWeights {
    bool  lo;
    float b0, b1, b2, b3;
    float d0, d1, d2, d3;
    float e0, e1, e2, e3;       // of its second derivative
};

SplineWeights spline_weights(float u) {
    SplineWeights k;
    k.lo = u < 0.0;
    float x  = k.lo ? u + 1.0 : u;
    float x2 = x * x, x3 = x2 * x, ix = 1.0 - x;
    k.b0 = ix * ix * ix * (1.0 / 6.0);
    k.b1 = (3.0 * x3 - 6.0 * x2 + 4.0) * (1.0 / 6.0);
    k.b2 = (-3.0 * x3 + 3.0 * x2 + 3.0 * x + 1.0) * (1.0 / 6.0);
    k.b3 = x3 * (1.0 / 6.0);
    k.d0 = -0.5 * ix * ix;
    k.d1 = 1.5 * x2 - 2.0 * x;
    k.d2 = -1.5 * x2 + x + 0.5;
    k.d3 = 0.5 * x2;
    k.e0 = ix;
    k.e1 = 3.0 * x - 2.0;
    k.e2 = 1.0 - 3.0 * x;
    k.e3 = x;
    return k;
}

// The curve at u: the cross section's centre. spline_section's centre is
// this, so pieces tested by their centres alone meet the sections they get.
float3 spline_centre(SplinePart sp, float u) {
    SplineWeights k = spline_weights(u);
    float3 q0 = k.lo ? sp.p0 : sp.p1, q1 = k.lo ? sp.p1 : sp.p2, q2 = k.lo ? sp.p2 : sp.p3, q3 = k.lo ? sp.p3 : sp.p4;
    return q0 * k.b0 + q1 * k.b1 + q2 * k.b2 + q3 * k.b3;
}

// The u of the curve's point nearest p within the part's range: the nearest
// of a few samples, refined by Newton steps on the squared distance
float spline_nearest_u(SplinePart sp, float3 p) {
    float bu = sp.u0, bd = 3.0e38;
    for (uint i = 0u; i <= 8u; ++i) {
        float  u = lerp(sp.u0, sp.u1, float(i) / 8.0);
        float3 d = spline_centre(sp, u) - p;
        float  dd = dot(d, d);
        if (dd < bd) { bd = dd; bu = u; }
    }
    float h = (sp.u1 - sp.u0) / 64.0;
    for (uint it = 0u; it < 3u; ++it) {
        float3 c  = spline_centre(sp, bu);
        float3 t  = (spline_centre(sp, bu + h) - spline_centre(sp, bu - h)) / (2.0 * h);
        float3 cc = (spline_centre(sp, bu + h) - 2.0 * c + spline_centre(sp, bu - h)) / (h * h);
        float  g  = dot(c - p, t), gg = dot(t, t) + dot(c - p, cc);
        if (gg > 1e-12) bu = clamp(bu - g / gg, sp.u0, sp.u1);
    }
    return bu;
}

SplineSection spline_section(SplinePart sp, float u) {
    SplineWeights k = spline_weights(u);
    float3 q0 = k.lo ? sp.p0 : sp.p1, q1 = k.lo ? sp.p1 : sp.p2, q2 = k.lo ? sp.p2 : sp.p3, q3 = k.lo ? sp.p3 : sp.p4;
    float3 v0 = k.lo ? sp.w0 : sp.w1, v1 = k.lo ? sp.w1 : sp.w2, v2 = k.lo ? sp.w2 : sp.w3, v3 = k.lo ? sp.w3 : sp.w4;
    SplineSection cs;
    cs.c = spline_centre(sp, u);
    cs.t = q0 * k.d0 + q1 * k.d1 + q2 * k.d2 + q3 * k.d3;
    float3 w  = v0 * k.b0 + v1 * k.b1 + v2 * k.b2 + v3 * k.b3;
    float  tt = dot(cs.t, cs.t);
    if (tt > 0.0) w -= cs.t * (dot(w, cs.t) / tt);
    float  ww = dot(w, w);
    if (!(ww > 1e-24)) {                                // no axis (tubes): any normal of the tangent
        float3 tn = tt > 0.0 ? cs.t / sqrt(tt) : float3(0.0, 0.0, 1.0);
        w = abs(tn.x) < 0.9 ? float3(1.0, 0.0, 0.0) : float3(0.0, 1.0, 0.0);
        w -= tn * dot(w, tn);
        ww = dot(w, w);
    }
    cs.w = w * rsqrt(ww);
    return cs;
}

// u at the end of piece k of n (k = 0: the part's start, n: its end); one
// expression wherever a piece's ends are needed
float spline_piece_u(SplinePart sp, uint k, uint n) {
    return lerp(sp.u0, sp.u1, float(k) / float(n));
}

// Pieces of a part (g: its bounds): as many as keep the straight pieces
// within about a fifth of a pixel of the curve. A piece of 1/K of the part
// strays about e / K^2 from it, e the part's own bend away from straight at
// its middle: the centre's, the rims' (the turn of the axis bends them
// further) and, on a ribbon, the faces' (the turn of the normal). Radii and
// widths are linear along the part, as along its pieces: no error. Straight
// parts are one piece, and exact.
uint spline_pieces(ViewData v, SplinePart sp, Geo g) {
    float px = M(v, proj).c1.y * 0.5 * v.viewport.y;
    if (v.ortho == 0u) px /= max(-0.5 * (g.a.z + g.b.z) - g.r, 1e-3);
    float  au = spline_width_rate(sp), am = 0.5 * (sp.a0 + sp.a1), rm = 0.5 * (sp.r0 + sp.r1);
    SplineFrame s0 = spline_frame(sp, sp.u0, sp.a0, au, sp.ru0);
    SplineFrame sm = spline_frame(sp, 0.5 * (sp.u0 + sp.u1), am, au, 0.5 * (sp.ru0 + sp.ru1));
    SplineFrame s1 = spline_frame(sp, sp.u1, sp.a1, au, sp.ru1);
    float3 dc = sm.c - 0.5 * (s0.c + s1.c);
    float3 dw = am * sm.w - 0.5 * (sp.a0 * s0.w + sp.a1 * s1.w);
    float  e  = max(length(dc + dw), length(dc - dw));
    if (sp.a0 > 0.0 || sp.a1 > 0.0) {                   // a tube's normal is arbitrary, and it has no faces
        float3 dfp = rm * normalize(sm.fp) - 0.5 * (sp.r0 * normalize(s0.fp) + sp.r1 * normalize(s1.fp));   // the faces' corners
        float3 dfm = rm * normalize(sm.fm) - 0.5 * (sp.r0 * normalize(s0.fm) + sp.r1 * normalize(s1.fm));
        float3 dbp = rm * normalize(sm.bp) - 0.5 * (sp.r0 * normalize(s0.bp) + sp.r1 * normalize(s1.bp));
        float3 dbm = rm * normalize(sm.bm) - 0.5 * (sp.r0 * normalize(s0.bm) + sp.r1 * normalize(s1.bm));
        e = max(e, max(max(length(dc + dw + dfp), length(dc + dw + dbp)), max(length(dc - dw + dfm), length(dc - dw + dbm))));
    }
    return uint(clamp(ceil(sqrt(e * px * 5.0)), 1.0, 16.0));
}

// The pieces of element e's part, element_geo's g: the rasters' count, as
// eval_hit counts them
uint spline_element_pieces(ViewData v, Batch b, uint inst, uint e, Geo g) {
    return spline_pieces(v, spline_part(v, b, inst, e, true), g);
}

// The ray against the bilinear patch q00 q10 q11 q01: u along q00 -> q10,
// v along q00 -> q01 (Reshetov, "Cool Patches", Ray Tracing Gems ch. 8).
// A piece's face is one: two triangles would stand off a twisting face by
// half its turn times its width, a patch by an eighth of the turn squared.
// l: the ray moved by tc (ray_near); t: of the ray, -1 none yet.
void patch_root(Ray l, float tc, float3 a0, float3 b0, float3 e00, float3 e11, float u, inout float t, inout float hu, inout float hv) {
    if (!(u >= 0.0 && u <= 1.0)) return;
    float3 pa = lerp(a0, b0, u);
    float3 pb = lerp(e00, e11, u);
    float3 n  = cross(l.d, pb);
    float  dd = dot(n, n);
    n = cross(n, pa);
    float tt = dot(n, pb) / dd;
    float vv = dot(n, l.d);
    if (tt > -tc && vv >= 0.0 && vv <= dd && (t < 0.0 || tc + tt < t)) { t = tc + tt; hu = u; hv = vv / dd; }
}

float patch_hit(Ray r, float3 q00, float3 q10, float3 q11, float3 q01, out float hu, out float hv) {
    hu = 0.0;
    hv = 0.0;
    float  tc;
    Ray    l   = ray_near(r, 0.25 * (q00 + q10 + q11 + q01), tc);
    float3 e10 = q10 - q00, e11 = q11 - q10, e00 = q01 - q00;
    float3 qn  = cross(e10, q01 - q11);
    float3 a0  = q00 - l.o, b0 = q10 - l.o;
    float  a   = dot(cross(a0, l.d), e00);              // a + b u + c u^2 = 0
    float  c   = dot(qn, l.d);
    float  b   = dot(cross(b0, l.d), e11) - (a + c);
    float  det = b * b - 4.0 * a * c;
    if (det < 0.0) return -1.0;
    det = sqrt(det);
    float u1, u2;
    if (c == 0.0) { u1 = -a / b; u2 = -1.0; }          // planar: one root (a NaN or inf misses)
    else          { u1 = 0.5 * (-b - (b >= 0.0 ? det : -det)); u2 = a / u1; u1 /= c; }
    float t = -1.0;
    patch_root(l, tc, a0, b0, e00, e11, u1, t, hu, hv);
    patch_root(l, tc, a0, b0, e00, e11, u2, t, hu, hv);
    return t;
}

// The normal of a capsule's surface at p
float3 capsule_normal(float3 p, float3 pa, float3 pb) {
    float3 n = p - lerp(pa, pb, capsule_param(p, pa, pb));
    float  l = length(n);
    return l > 0.0 ? n / l : float3(0.0, 0.0, 1.0);
}

struct SplineHit {
    float  t;                   // < 0: none
    float3 n;                   // view space, unit
};

void spline_take_capsule(Ray r, inout SplineHit h, float3 pa, float3 pb, float rad) {
    float t = capsule_hit(r, pa, pb, rad);
    if (t >= 0.0 && (h.t < 0.0 || t < h.t)) { h.t = t; h.n = capsule_normal(r.o + r.d * t, pa, pb); }
}

// A round cone: the balls of radius ra at pa to rb at pb, the radius linear
// between (their hull). Quilez's intersector, the body's root taken whatever
// the sign of its leading term (steep rays along a tapering cone); with one
// ball inside the other, the balls alone. Unit r.d. From near the cone
// (ray_near). His products of dot products that are a cross product's square
// (|ba|^2 |oa|^2 - (ba.oa)^2, and the like) are taken as that square: a
// difference of two squares of its length loses a long thin cone to rounding
// (a cell's edges in pixels).
struct ConeHit {
    float  t;                   // < 0: none
    float3 n;
};

ConeHit round_cone_hit(Ray r, float3 pa, float3 pb, float ra, float rb) {
    ConeHit h;
    h.t = -1.0;
    h.n = float3(0.0, 0.0, 1.0);
    float  tc;
    Ray    l  = ray_near_segment(r, pa, pb, tc);      // the t below are of l
    float3 ba = pb - pa, oa = l.o - pa, ob = l.o - pb;
    float  rr = ra - rb;
    float  m0 = dot(ba, ba), m1 = dot(ba, oa), m2 = dot(ba, l.d), m3 = dot(l.d, oa);
    float  m6 = dot(ob, l.d);
    float  d2 = m0 - rr * rr;
    if (d2 > 0.0) {
        float3 cd = cross(ba, l.d), co = cross(ba, oa);
        float3 q  = oa * rr - ba * ra;
        float k2 = dot(cd, cd) - rr * rr;                       // d2 - m2^2
        float k1 = dot(cd, co) - rr * rr * m3 + m2 * rr * ra;   // d2 m3 - m1 m2 + m2 rr ra
        float k0 = dot(co, co) - dot(q, q);                     // d2 m5 - m1^2 + 2 m1 rr ra - m0 ra^2
        float hh = k1 * k1 - k0 * k2;
        if (hh >= 0.0 && abs(k2) > 1e-12 * m0) {
            float t = (-sqrt(hh) - k1) / k2;
            float y = m1 - ra * rr + t * m2;
            if (y > 0.0 && y < d2 && t >= -tc) { h.t = tc + t; h.n = normalize(d2 * (oa + t * l.d) - ba * y); return h; }
        }
    }
    float3 ca = cross(l.d, oa), cb = cross(l.d, ob);
    float h1 = ra * ra - dot(ca, ca);                           // m3^2 - m5 + ra^2
    float h2 = rb * rb - dot(cb, cb);
    if (h1 > 0.0) {
        float t = -m3 - sqrt(h1);
        if (t >= -tc) { h.t = tc + t; h.n = (oa + t * l.d) / ra; }
    }
    if (h2 > 0.0) {
        float t = -m6 - sqrt(h2);
        if (t >= -tc && (h.t < 0.0 || tc + t < h.t)) { h.t = tc + t; h.n = (ob + t * l.d) / rb; }
    }
    return h;
}

// A capped cone: radius ra at pa to rb at pb, linear between, flat ends (a
// cylinder, a truncated cone, a cone). From near it (ray_near), in the
// axis' frame (u along it): the ray's parts across it (wp, dp) apart from
// those along it. Unit r.d.
ConeHit capped_cone_hit(Ray r, float3 pa, float3 pb, float ra, float rb) {
    ConeHit h;
    h.t = -1.0;
    h.n = float3(0.0, 0.0, 1.0);
    float3 ba = pb - pa;
    float  L  = length(ba);
    if (!(L > 0.0)) return h;
    float3 u  = ba / L;
    float  tc;
    Ray    l  = ray_near_segment(r, pa, pb, tc);    // the t below are of l
    float3 w  = l.o - pa;
    float  wy = dot(w, u), dy = dot(l.d, u);
    float3 wp = w - u * wy, dp = l.d - u * dy;
    float  wo = wy - tc * dy;                        // r's origin's place along the axis
    // An end, with r's origin outside its plane: the first hit if within its
    // disc (the side lies beyond the plane)
    if (wo < 0.0 && dy > 0.0) {
        float  t = -wy / dy;
        float3 q = wp + dp * t;
        if (dot(q, q) <= ra * ra) { h.t = tc + t; h.n = -u; return h; }
    } else if (wo > L && dy < 0.0) {
        float  t = (L - wy) / dy;
        float3 q = wp + dp * t;
        if (dot(q, q) <= rb * rb) { h.t = tc + t; h.n = u; return h; }
    }
    // The side: |wp + t dp| = e - sl dy t, e the radius at the origin's
    // place along the axis; both roots (a steep ray along a cone, or from
    // inside it), the nearest ahead between the ends. The ends a little
    // beyond them (ye): a ray through a cone's tip meets the side there
    // alone, a double root whose y rounds to either side of the end.
    float sl = (ra - rb) / L;
    float e  = ra - sl * wy;
    float A  = dot(dp, dp) - sl * sl * dy * dy;
    float B  = dot(wp, dp) + sl * dy * e;
    float C  = dot(wp, wp) - e * e;
    float D  = B * B - A * C;
    if (D < 0.0) return h;
    float q  = -(B + (B >= 0.0 ? sqrt(D) : -sqrt(D)));
    float t0 = q / A, t1 = C / q;                       // a 0 / 0 or x / 0 misses below
    float y0 = wy + t0 * dy, y1 = wy + t1 * dy;
    float ye = 1e-5 * (abs(wy) + L);
    bool  k0 = t0 >= -tc && y0 >= -ye && y0 <= L + ye;
    bool  k1 = t1 >= -tc && y1 >= -ye && y1 <= L + ye;
    if (k1 && (!k0 || t1 < t0)) { t0 = t1; k0 = true; }
    if (!k0) return h;
    float3 m  = wp + dp * t0;                           // across the axis, its radius long
    float  ml = length(m);
    h.t = tc + t0;
    h.n = ml > 0.0 ? normalize(m / ml + u * sl) : u * sign(sl);
    return h;
}

// A shaped capsule (capsule_shape): flat ends or round
ConeHit shaped_hit(Ray r, float3 pa, float3 pb, float2 rr, bool flat) {
    return flat ? capped_cone_hit(r, pa, pb, rr.x, rr.y) : round_cone_hit(r, pa, pb, rr.x, rr.y);
}

// A rim: the round cone along a piece's edge, between the rim's points pa
// and pb, whose tangents (per u) are ta and tb; du: the piece's length in
// u. The cone is the chord of the rim; its normal is taken from the rim
// itself, a cubic (Hermite) through the ends with their tangents: the
// direction from the rim's point at the hit's place along the piece,
// across its tangent there, tilted by the cone's slope. So shading follows
// the curve, not the chord: no facets at the joints, and no wobble along a
// thin rim, whose chord's sag would turn the normal by sag / radius (6 to
// 12 degrees on the test's tight bends, at a fifth of a pixel of sag).
//
// ends: 1 if pa, 2 if pb is a capped end of the part. There the rim's ball
// is the cap's and keeps its own normal (it and the cap are one sphere,
// which either may win by an ulp).
void spline_take_rim(Ray r, inout SplineHit h, float3 pa, float3 pb, float ra, float rb, float3 ta, float3 tb, float du, uint ends) {
    ConeHit c = round_cone_hit(r, pa, pb, ra, rb);
    if (c.t >= 0.0 && (h.t < 0.0 || c.t < h.t)) {
        float3 p  = r.o + r.d * c.t;
        float  k  = capsule_param(p, pa, pb);
        h.t = c.t;
        if ((k <= 0.0 && (ends & 1u) != 0u) || (k >= 1.0 && (ends & 2u) != 0u)) { h.n = c.n; return; }
        float  k2 = k * k, k3 = k2 * k;
        float3 ma = ta * du, mb = tb * du;
        float3 q  = pa * (2.0 * k3 - 3.0 * k2 + 1.0) + ma * (k3 - 2.0 * k2 + k) + pb * (3.0 * k2 - 2.0 * k3) + mb * (k3 - k2);
        float3 qd = (pa - pb) * (6.0 * k2 - 6.0 * k) + ma * (3.0 * k2 - 4.0 * k + 1.0) + mb * (3.0 * k2 - 2.0 * k);
        float  qq = dot(qd, qd);
        float3 tg = qq > 0.0 ? qd * rsqrt(qq) : float3(0.0);
        float3 m  = p - q;
        m -= tg * dot(m, tg);                           // across the rim
        float  mm = dot(m, m);
        float3 ba = pb - pa;
        float  bb = dot(ba, ba);
        float  sa = bb > 0.0 ? clamp((ra - rb) * rsqrt(bb), -1.0, 1.0) : 0.0;
        if (mm > 1e-30) h.n = m * (rsqrt(mm) * sqrt(1.0 - sa * sa)) + tg * sa;
        else            h.n = c.n;
    }
}

// A face: from the section at the piece's start (q00 on the +axis rim,
// q01 on the -axis one) to its end (q10, q11). Its normal is bilinear in
// the corners' unnormalised ones (SplineFrame mp, mm): the swept surface's
// is linear across the face before normalising, and normalised corners
// would weigh a bent face's edges alike (11 degrees off at the middle of
// an arrow's base)
void spline_take_face(Ray r, inout SplineHit h, float3 q00, float3 q01, float3 q10, float3 q11,
                      float3 n00, float3 n01, float3 n10, float3 n11) {
    float u, v;
    float t = patch_hit(r, q00, q10, q11, q01, u, v);
    if (t >= 0.0 && (h.t < 0.0 || t < h.t)) { h.t = t; h.n = normalize(lerp(lerp(n00, n01, v), lerp(n10, n11, v), u)); }
}

// The swept face's unit normal at an edge: m (across the rim's tangent tg
// and the axis w), tilted along the rim's direction by the radius's rate
float3 spline_edge_normal(float3 m, float3 tg, float3 w, float ru) {
    float3 n  = normalize(m);
    float3 e  = tg - w * dot(tg, w);                    // along the surface, across w
    float  el = length(e);
    if (ru == 0.0 || !(el > 0.0)) return n;
    float  mu = clamp(-ru / el, -0.99, 0.99);
    return n * sqrt(1.0 - mu * mu) + e * (mu / el);
}

// The full cross section, what a piece's rims and faces are built from: its
// centre and axis, and at its two edges (s = +1 and -1, the rims) the swept
// surface's normal and the rim's tangent.
//
// The face is the swept segment S(u, s) = c + s a w moved out by the radius
// along its own normal, cross(dS/du, w) = |t| n + s a cross(w', w), with
// w' = alpha t^ + beta n: the axis turning about the tangent (beta, the
// twist) tilts the normal across the face, by atan(a beta / |t|) at the
// edges (13 degrees on a helix ribbon). That normal is the rim tube's there
// (it is across the rim's tangent t +- (a' w + a w')): a face built on the
// edge normals meets the rims flush, in position and in shading. Built on
// the centre's normal it met them at a crease of that angle, which SSAO
// draws as a groove along every twisting rim.
struct SplineFrame {
    float3 c, w;
    float3 n;                   // the centre's normal, cross(t, w), unit
    float3 fp, fc, fm;          // the front face's normal at the + edge, the
    float3 bp, bc, bm;          // middle and the - edge, and the back face's,
                                // each of the length that weighs it in the
                                // face's bilinear blend
    float3 tp, tm;              // the + and - rim's tangent (not unit)
};

// a: the half width at u; au, ru: the half width's and the radius's rate
// along u. A radius that changes along the part tilts the normal along the
// surface by asin(-ru / speed): balls of a shrinking radius face forward.
// (The rims' cones carry the same tilt.)
SplineFrame spline_frame(SplinePart sp, float u, float a, float au, float ru) {
    SplineSection cs = spline_section(sp, u);
    SplineWeights k  = spline_weights(u);
    float3 q0 = k.lo ? sp.p0 : sp.p1, q1 = k.lo ? sp.p1 : sp.p2, q2 = k.lo ? sp.p2 : sp.p3, q3 = k.lo ? sp.p3 : sp.p4;
    float3 v0 = k.lo ? sp.w0 : sp.w1, v1 = k.lo ? sp.w1 : sp.w2, v2 = k.lo ? sp.w2 : sp.w3, v3 = k.lo ? sp.w3 : sp.w4;
    float3 t2 = q0 * k.e0 + q1 * k.e1 + q2 * k.e2 + q3 * k.e3;      // t'
    float3 vb = v0 * k.b0 + v1 * k.b1 + v2 * k.b2 + v3 * k.b3;      // the axes' blend
    float3 vd = v0 * k.d0 + v1 * k.d1 + v2 * k.d2 + v3 * k.d3;      // and its rate
    float  tt = dot(cs.t, cs.t);
    float  tl = sqrt(tt);
    float3 tn = tl > 0.0 ? cs.t / tl : float3(0.0, 0.0, 1.0);
    SplineFrame fr;
    fr.c = cs.c;
    fr.w = cs.w;
    fr.n = normalize(cross(tn, cs.w));
    // w = (vb - t (vb.t)/(t.t)) / |...|: alpha = w'.t^ = -(w.t')/|t| (w.t = 0
    // throughout), beta = w'.n = (vb'.n - (vb.t)/(t.t) t'.n) / |...|
    float  kv = tt > 0.0 ? dot(vb, cs.t) / tt : 0.0;
    float  wl = length(vb - cs.t * kv);
    float  alpha = 0.0, beta = 0.0;
    if (wl > 1e-12 && tl > 0.0) {                       // no axis (tubes): no turn
        alpha = -dot(cs.w, t2) / tl;
        beta  = (dot(vd, fr.n) - kv * dot(t2, fr.n)) / wl;
    }
    // where the bend folds the face (|t| - a alpha <= 0, a curve tighter
    // than the half width) its normal is held on the centre's side
    float3 mp = max(tl + a * alpha, 0.1 * tl) * fr.n - (a * beta) * tn;
    float3 mm = max(tl - a * alpha, 0.1 * tl) * fr.n + (a * beta) * tn;
    float3 wd = alpha * tn + beta * fr.n;               // w'
    fr.tp = cs.t + au * cs.w + a * wd;
    fr.tm = cs.t - au * cs.w - a * wd;
    // the tilt along u is the same on both sides: the back face's normal is
    // not the front's negated
    float lp = length(mp), lm = length(mm);
    fr.fp = spline_edge_normal( mp, fr.tp, cs.w, ru) * lp;
    fr.fm = spline_edge_normal( mm, fr.tm, cs.w, ru) * lm;
    fr.bp = spline_edge_normal(-mp, fr.tp, cs.w, ru) * lp;
    fr.bm = spline_edge_normal(-mm, fr.tm, cs.w, ru) * lm;
    fr.fc = spline_edge_normal( fr.n, cs.t, cs.w, ru) * tl;     // s = 0: |t| n
    fr.bc = spline_edge_normal(-fr.n, cs.t, cs.w, ru) * tl;
    return fr;
}

// The half width's rate along u: linear over the part
float spline_width_rate(SplinePart sp) {
    return sp.u1 > sp.u0 ? (sp.a1 - sp.a0) / (sp.u1 - sp.u0) : 0.0;
}

// The ray against the part's pieces k0 + 1 .. k1 (1-based; the caps with the
// first and the last). Two phases per piece: the centres of its ends (cheap)
// give its bounding sphere; only a piece the ray may hit gets its full
// sections, and the next piece reuses the one they share. A piece's hit is
// the same in any range that holds it: the raster's boxes (a group of
// pieces each) and the resolve (all of them) agree.
// No writes to memory here, ever, not even behind a run-time switch: a
// fragment stage that can write memory at all loses its early depth test
// (Metal, and the APIs' rules), whether or not the write ever runs.
// A part's frame at the end of piece k (spline_hit_range's, the cap's aside),
// as spline_records keeps it (Lists.hw2s): what a fragment's ray does not
// change, made once a part rather than twice a piece a fragment (9 of the
// 1060's 20.7 ms of 6NCL's cartoon close up)
static const uint SPLINE_SECTION = 10u;
SplineFrame spline_piece_frame(SplinePart sp, uint k, uint pieces, float au) {
    float f = float(k) / float(pieces);
    return spline_frame(sp, spline_piece_u(sp, k, pieces), k == 0u ? sp.a0 : lerp(sp.a0, sp.a1, f), au, lerp(sp.ru0, sp.ru1, f));
}
void spline_section_write(float4* q, SplineFrame f) {
    q[0] = float4(f.c, 0.0);  q[1] = float4(f.w, 0.0);  q[2] = float4(f.tp, 0.0); q[3] = float4(f.tm, 0.0);
    q[4] = float4(f.fp, 0.0); q[5] = float4(f.fc, 0.0); q[6] = float4(f.fm, 0.0);
    q[7] = float4(f.bp, 0.0); q[8] = float4(f.bc, 0.0); q[9] = float4(f.bm, 0.0);
}
SplineFrame spline_section_read(float4* q) {
    SplineFrame f;
    f.c  = q[0].xyz; f.w  = q[1].xyz; f.tp = q[2].xyz; f.tm = q[3].xyz;
    f.fp = q[4].xyz; f.fc = q[5].xyz; f.fm = q[6].xyz;
    f.bp = q[7].xyz; f.bc = q[8].xyz; f.bm = q[9].xyz;
    f.n  = float3(0.0);
    return f;
}

// A piece from its two sections (spline_hit_range<1>'s): each test loads
// what it reads when it runs, rather than both ends' frames held whole
// across the six tests (128 registers in spline_fs: 72 without the faces).
// The same expressions as the frames' path, to the bit.
float3 spline_sec_corner(float4* s, int side, uint ni, float a, float rr) {
    float3 c = s[0].xyz;
    float3 e = side == 0 ? c : side > 0 ? c + s[1].xyz * a : c - s[1].xyz * a;
    return e + normalize(s[ni].xyz) * rr;
}
void spline_sec_face(Ray r, inout SplineHit h, float4* s0, float4* s1, int sa, uint na, int sb, uint nb, float a0, float a1, float r0, float r1) {
    spline_take_face(r, h, spline_sec_corner(s0, sa, na, a0, r0), spline_sec_corner(s0, sb, nb, a0, r0),
                     spline_sec_corner(s1, sa, na, a1, r1), spline_sec_corner(s1, sb, nb, a1, r1),
                     s0[na].xyz, s0[nb].xyz, s1[na].xyz, s1[nb].xyz);
}
void spline_sec_piece(Ray r, inout SplineHit h, float4* s0, float4* s1, float a0, float a1, float r0, float r1, float du, uint ends) {
    spline_take_rim(r, h, s0[0].xyz + s0[1].xyz * a0, s1[0].xyz + s1[1].xyz * a1, r0, r1, s0[2].xyz, s1[2].xyz, du, ends);
    if (a0 > 0.0 || a1 > 0.0) {
        spline_take_rim(r, h, s0[0].xyz - s0[1].xyz * a0, s1[0].xyz - s1[1].xyz * a1, r0, r1, s0[3].xyz, s1[3].xyz, du, ends);
        spline_sec_face(r, h, s0, s1,  1, 4u, 0, 5u, a0, a1, r0, r1);     // fp, fc
        spline_sec_face(r, h, s0, s1,  0, 5u, -1, 6u, a0, a1, r0, r1);    // fc, fm
        spline_sec_face(r, h, s0, s1,  1, 7u, 0, 8u, a0, a1, r0, r1);     // bp, bc
        spline_sec_face(r, h, s0, s1,  0, 8u, -1, 9u, a0, a1, r0, r1);    // bc, bm
    }
}

// SEC: the frames at the pieces' ends from the part's sections (sec:
// SPLINE_SECTION float4 a piece's end, 0 .. pieces) rather than made here.
// Generic, so that a shader holds one of the two: with both, spline_fs kept
// the frames' 167 registers (151 with the sections alone)
SplineHit spline_hit_range<let SEC : int>(Ray r, SplinePart sp, uint pieces, uint k0, uint k1, float4* sec) {
    SplineHit h;
    h.t = -1.0;
    h.n = float3(0.0, 0.0, 1.0);
    float       fs = float(k0) / float(pieces);
    // with the sections, the centres too (spline_section's centre is spline_centre's): the fragment then reads
    // the part's scalars alone, not its five points and axes
    float3      c0 = SEC != 0 ? sec[SPLINE_SECTION * k0].xyz : spline_centre(sp, k0 == 0u ? sp.u0 : spline_piece_u(sp, k0, pieces));
    float       a0 = k0 == 0u ? sp.a0 : lerp(sp.a0, sp.a1, fs);
    float       r0 = k0 == 0u ? sp.r0 : lerp(sp.r0, sp.r1, fs);
    float       au = spline_width_rate(sp);
    float       du = (sp.u1 - sp.u0) / float(pieces);
    SplineFrame f0;
    f0.c = f0.w = f0.n = f0.fp = f0.fc = f0.fm = f0.bp = f0.bc = f0.bm = f0.tp = f0.tm = float3(0.0);
    bool        have0 = false;
    if (k0 == 0u && (sp.caps & 1u) != 0u) {
        f0 = SEC != 0 ? spline_section_read(sec) : spline_frame(sp, sp.u0, a0, au, sp.ru0); have0 = true;
        spline_take_capsule(r, h, f0.c - f0.w * a0, f0.c + f0.w * a0, r0);
    }
    for (uint k = k0 + 1u; k <= k1; ++k) {
        float  u1 = spline_piece_u(sp, k, pieces);
        float3 c1 = SEC != 0 ? sec[SPLINE_SECTION * k].xyz : spline_centre(sp, u1);
        float  a1 = lerp(sp.a0, sp.a1, float(k) / float(pieces));
        float  r1 = lerp(sp.r0, sp.r1, float(k) / float(pieces));
        // the piece's bounding sphere: its chord, widened by the profile
        float3 ctr = 0.5 * (c0 + c1);
        float  br  = 0.5 * length(c1 - c0) + max(a0, a1) + max(r0, r1);
        float  tc;
        Ray    lb  = ray_near(r, ctr, tc);
        float3 oc  = lb.o - ctr;
        float  bb  = dot(oc, lb.d);
        float  hh  = bb * bb - (dot(oc, oc) - br * br);
        bool   have1 = false;
        SplineFrame f1;
        f1.c = f1.w = f1.n = f1.fp = f1.fc = f1.fm = f1.bp = f1.bc = f1.bm = f1.tp = f1.tm = float3(0.0);
        if (SEC != 0 && hh >= 0.0 && (h.t < 0.0 || tc - bb - sqrt(hh) < h.t)) {
            uint ends = (k == 1u ? sp.caps & 1u : 0u) | (k == pieces ? sp.caps & 2u : 0u);
            spline_sec_piece(r, h, sec + SPLINE_SECTION * (k - 1u), sec + SPLINE_SECTION * k, a0, a1, r0, r1, du, ends);
        } else if (SEC == 0 && hh >= 0.0 && (h.t < 0.0 || tc - bb - sqrt(hh) < h.t)) {
            if (!have0) {
                f0 = SEC != 0 ? spline_section_read(sec + SPLINE_SECTION * (k - 1u))
                             : spline_frame(sp, spline_piece_u(sp, k - 1u, pieces), a0, au, lerp(sp.ru0, sp.ru1, float(k - 1u) / float(pieces)));
                have0 = true;
            }
            f1 = SEC != 0 ? spline_section_read(sec + SPLINE_SECTION * k)
                         : spline_frame(sp, u1, a1, au, lerp(sp.ru0, sp.ru1, float(k) / float(pieces)));
            have1 = true;
            float3 p0 = f0.c + f0.w * a0, m0 = f0.c - f0.w * a0;      // the rims' ends
            float3 p1 = f1.c + f1.w * a1, m1 = f1.c - f1.w * a1;
            uint   ends = (k == 1u ? sp.caps & 1u : 0u) | (k == pieces ? sp.caps & 2u : 0u);
            spline_take_rim(r, h, p0, p1, r0, r1, f0.tp, f1.tp, du, ends);
            if (a0 > 0.0 || a1 > 0.0) {
                spline_take_rim(r, h, m0, m1, r0, r1, f0.tm, f1.tm, du, ends);
                // each face in two halves across, at its middle line: the
                // normal turns across the face (by the twist and the bend),
                // so its offset points lie on an arc of the radius, whose
                // chord in one patch stood in by r (1 - cos(turn / 2))
                float3 fq0 = f0.c + normalize(f0.fc) * r0, fq1 = f1.c + normalize(f1.fc) * r1;
                float3 bq0 = f0.c + normalize(f0.bc) * r0, bq1 = f1.c + normalize(f1.bc) * r1;
                float3 fp0 = p0 + normalize(f0.fp) * r0, fp1 = p1 + normalize(f1.fp) * r1;
                float3 fm0 = m0 + normalize(f0.fm) * r0, fm1 = m1 + normalize(f1.fm) * r1;
                float3 bp0 = p0 + normalize(f0.bp) * r0, bp1 = p1 + normalize(f1.bp) * r1;
                float3 bm0 = m0 + normalize(f0.bm) * r0, bm1 = m1 + normalize(f1.bm) * r1;
                spline_take_face(r, h, fp0, fq0, fp1, fq1, f0.fp, f0.fc, f1.fp, f1.fc);
                spline_take_face(r, h, fq0, fm0, fq1, fm1, f0.fc, f0.fm, f1.fc, f1.fm);
                spline_take_face(r, h, bp0, bq0, bp1, bq1, f0.bp, f0.bc, f1.bp, f1.bc);
                spline_take_face(r, h, bq0, bm0, bq1, bm1, f0.bc, f0.bm, f1.bc, f1.bm);
            }
        }
        c0 = c1; a0 = a1; r0 = r1; f0 = f1; have0 = have1;
    }
    if (k1 == pieces && (sp.caps & 2u) != 0u) {
        if (!have0) f0 = SEC != 0 ? spline_section_read(sec + SPLINE_SECTION * pieces) : spline_frame(sp, spline_piece_u(sp, pieces, pieces), a0, au, sp.ru1);
        spline_take_capsule(r, h, f0.c - f0.w * a0, f0.c + f0.w * a0, r0);
    }
    return h;
}

SplineHit spline_hit(Ray r, SplinePart sp, uint pieces) { return spline_hit_range<0>(r, sp, pieces, 0u, pieces, nullptr); }

float seg_dist(float3 p, float3 a, float3 ab, float ll) {
    float3 pq = p - a;
    return length(pq - ab * saturate(dot(pq, ab) / ll));
}

// The part's curve lies in the hull of each of its halves' Bezier control
// points: the ends (the curve at u0, 0 and u1) and two inner points each.
// Far tighter than the B-spline's own control points, which on a helix
// swing out two turns' worth (4.2 A off the chord where the curve is 0.5).
struct SplineHull {
    float3 ca, cb;              // the curve at u0 and u1: the chord
    float3 m;                   // the curve at u = 0 (the control point's own)
    float3 l1, l2;              // before e, u in [-0.5, 0]
    float3 h1, h2;              // from e on, u in [0, 0.5]
    bool   lo, hi;              // which halves the part has
};

SplineHull spline_hull(float3 p0, float3 p1, float3 p2, float3 p3, float3 p4, bool lo, bool hi) {
    SplineHull k;
    k.lo = lo; k.hi = hi;
    k.m  = (p1 + 4.0 * p2 + p3) * (1.0 / 6.0);
    k.l1 = (9.0 * p1 + 14.0 * p2 + p3) * (1.0 / 24.0);
    k.l2 = (3.0 * p1 + 8.0 * p2 + p3) * (1.0 / 12.0);
    k.h1 = (p1 + 8.0 * p2 + 3.0 * p3) * (1.0 / 12.0);
    k.h2 = (p1 + 14.0 * p2 + 9.0 * p3) * (1.0 / 24.0);
    k.ca = lo ? (p0 + 23.0 * p1 + 23.0 * p2 + p3) * (1.0 / 48.0) : k.m;
    k.cb = hi ? (p1 + 23.0 * p2 + 23.0 * p3 + p4) * (1.0 / 48.0) : k.m;
    return k;
}

// A bounding capsule of the part, in view space: its curve's ends (as the
// pieces have them), widened by the farthest of its hull and the profile
void spline_bounds(SplinePart sp, out float3 a, out float3 bnd_b, out float rad) {
    a = spline_centre(sp, sp.u0);
    bnd_b = spline_centre(sp, sp.u1);
    SplineHull k = spline_hull(sp.p0, sp.p1, sp.p2, sp.p3, sp.p4, sp.u0 < 0.0, sp.u1 > 0.0);
    float3 ab = bnd_b - a;
    float  ll = max(dot(ab, ab), 1e-30);
    float  d = seg_dist(k.m, a, ab, ll);
    if (k.lo) d = max(d, max(seg_dist(k.l1, a, ab, ll), seg_dist(k.l2, a, ab, ll)));
    if (k.hi) d = max(d, max(seg_dist(k.h1, a, ab, ll), seg_dist(k.h2, a, ab, ll)));
    rad = d + max(sp.a0, sp.a1) + max(sp.r0, sp.r1);
}

// Spheres and capsules (spline parts: spline_geo). With `fade` false (the
// state lists, which do not depend on the camera) the batch's fade is not
// applied.
// K: the kind the caller knows the batch is (K_ANY, K_SPHERES, K_CAPSULES),
// the others' code left out where it is known: a kernel's registers are its
// largest part's (raster_clusters_k)
static const int K_ANY = 0, K_SPHERES = 1, K_CAPSULES = 2;

Geo element_geo(ViewData v, Batch b, uint inst, uint e, bool fade) { return element_geo_k<K_ANY>(v, b, inst, e, fade); }

Geo element_geo_k<let K : int>(ViewData v, Batch b, uint inst, uint e, bool fade) {
    Geo g;
    g.ok   = false;
    g.faded = false;
    g.kind = K == K_SPHERES ? 0u : K == K_CAPSULES ? 1u : b.kind == KIND_SPHERES ? 0u : b.kind == KIND_TRIANGLES ? 4u : 1u;
    g.st   = 0u;
    g.a    = float3(0.0);
    g.b    = float3(0.0);
    g.fa   = float3(0.0);
    g.fb   = float3(0.0);
    g.r    = 0.0;
    g.rr   = float2(0.0);
    if (!id_visible(b, e)) return g;
    Mat   T = inst_transform(b, inst);
    float s = length(T.c0.xyz);
    if (K == K_SPHERES || (K == K_ANY && b.kind == KIND_SPHERES)) {
        uint pi = point_of(b, e, 0u, 1u);
        uint ai = attr_of(b, pi);
        if (!attr_visible(b, ai)) return g;
        g.st = attr_state(b, ai);
        g.r  = sphere_radius(b, pi) * s;
        g.a  = mulp(M(v, view), mulp(T, load_pos(b, pi)));
        g.b  = g.a;
        if (fade && (b.flags & F_FADE) != 0u && g.r > 0.0) {
            uint   kp = fade_point(b, pi);
            float2 t  = fade_ts_keyed(v, b, T, pi, kp);
            if ((b.flags & F_FADE_SHRINK) != 0u) g.r *= fade_size(t);
            g.faded = g.r <= 0.0 || ((b.flags & F_FADE_THIN) != 0u && !fade_keeps2(t, attr_of(b, kp), ai));
        }
    } else if (K == K_CAPSULES || (K == K_ANY && b.kind == KIND_CAPSULES)) {
        uint2 pp = capsule_pair(b, e);
        uint p0 = pp.x;
        uint p1 = pp.y;
        uint a0 = attr_of(b, p0);
        uint a1 = attr_of(b, p1);
        if (!attr_visible(b, a0) || !attr_visible(b, a1)) return g;
        g.st = st_meet(attr_state(b, a0), attr_state(b, a1));
        bool shaped = (b.flags & F_SHAPED) != 0u;
        g.r  = shaped ? capsule_scale(b, e) * s : capsule_radius(b, e) * s;   // shaped: the factor, the radii from it below
        float3 l0 = load_pos(b, p0), l1 = load_pos(b, p1);
        bool   split;
        if (!capsule_images(b, l0, l1, split)) { g.st = 0u; return g; }
        g.a  = mulp(M(v, view), mulp(T, l0));
        g.b  = mulp(M(v, view), mulp(T, l1));
        float3 mid  = 0.5 * (g.a + g.b);
        float3 side = (b.flags & F_DISPLACED) != 0u ? capsule_side(v, T, s, b, e, g.a, g.b) : float3(0.0);
        g.fa = g.a;                                             // a dash's whole: untrimmed
        g.fb = g.b;
        if ((b.flags & F_DASHED) != 0u && !dash_trim(b, p0, p1, s, g.r, g.a, g.b)) return g;   // the spheres meet
        if (fade && (b.flags & F_FADE) != 0u && g.r > 0.0) {
            if ((b.flags & F_FADE_KEY) != 0u) {                  // each end by its own key
                uint   k0 = fade_point(b, p0), k1 = fade_point(b, p1);
                float2 t0 = fade_ts_keyed(v, b, T, p0, k0);
                float2 t1 = fade_ts_keyed(v, b, T, p1, k1);
                if ((b.flags & F_FADE_SHRINK) != 0u) g.r *= min(fade_size(t0), fade_size(t1));
                g.faded = g.r <= 0.0 || ((b.flags & F_FADE_THIN) != 0u && !(fade_keeps2(t0, attr_of(b, k0), a0) && fade_keeps2(t1, attr_of(b, k1), a1)));
            } else {
                float2 t = fade_ts(b, -0.5 * (g.a.z + g.b.z));  // the midpoint
                if ((b.flags & F_FADE_SHRINK) != 0u) g.r *= fade_size(t);
                g.faded = g.r <= 0.0 || ((b.flags & F_FADE_THIN) != 0u && !(fade_keeps(t, a0) && fade_keeps(t, a1)));
            }
        }
        if ((b.flags & F_DISPLACED) != 0u) capsule_displace(b, e, side, g.r, g.a, g.b);   // by its radius as drawn
        if ((b.flags & F_DASHED) == 0u) {                       // the whole: as drawn, but for the cut below
            g.fa = g.a;
            g.fb = g.b;
        } else if ((b.flags & F_DISPLACED) != 0u) {             // a dash's: moved aside, not pulled in (eval_hit's)
            float3 dsp = side * (b.cap_offset * g.r);
            g.fa += dsp;
            g.fb += dsp;
        }
        if (split && !capsule_cut(b, mid, g.a, g.b)) return g;
        g.rr = float2(g.r);
        if (shaped && g.r > 0.0 && !g.faded) {
            if (!capsule_shape(v, b, g.r, g.a, g.b, g.rr)) return g;
            g.r = max(g.rr.x, g.rr.y);
        }
    } else if (K == K_ANY && b.kind == KIND_TRIANGLES) {
        // the sphere about its centroid through its farthest corner (no fade)
        Tri  tr = tri_of(b, e, true);
        if (!tr.ok) return g;
        bool vis;
        g.st = tri_state(b, tr.p, vis);
        if (!vis) return g;
        float3 q0 = mulp(M(v, view), mulp(T, tr.l0));
        float3 q1 = mulp(M(v, view), mulp(T, tr.l1));
        float3 q2 = mulp(M(v, view), mulp(T, tr.l2));
        g.a  = (q0 + q1 + q2) / 3.0;
        g.b  = g.a;
        g.r  = sqrt(max(max(dot(q0 - g.a, q0 - g.a), dot(q1 - g.a, q1 - g.a)), dot(q2 - g.a, q2 - g.a)));
        g.rr = float2(g.r);
    } else {
        return g;
    }
    g.ok = g.r > 0.0 && !g.faded;
    return g;
}

// A spline part's bounds: a capsule around it (the box proxy's), as
// element_geo's for capsules
Geo spline_geo(ViewData v, Batch b, uint inst, uint e, bool fade) {
    Geo g;
    g.ok    = false;
    g.faded = false;
    g.kind  = 2u;
    g.st    = 0u;
    g.a     = float3(0.0);
    g.b     = float3(0.0);
    g.fa    = float3(0.0);
    g.fb    = float3(0.0);
    g.r     = 0.0;
    g.rr    = float2(0.0);
    uint ie = b.index[e];
    uint ai = attr_of(b, ie & SPLINE_POINT);
    if (!attr_visible(b, ai)) return g;
    g.st = attr_state(b, ai);
    if ((ie & (SPLINE_FIRST | SPLINE_LAST)) == (SPLINE_FIRST | SPLINE_LAST)) return g;   // alone
    SplinePart sp = spline_part(v, b, inst, e, fade);
    if (fade && (b.flags & F_FADE) != 0u) {
        float2 t = fade_ts(b, -sp.p2.z);
        g.faded = ((b.flags & F_FADE_SHRINK) != 0u && fade_size(t) <= 0.0) || ((b.flags & F_FADE_THIN) != 0u && !fade_keeps(t, ai));
    }
    if (!sp.ok || g.faded) return g;
    spline_bounds(sp, g.a, g.b, g.r);
    g.ok = g.r > 0.0 && !g.faded;
    return g;
}

// The box the hardware raster draws for a part, in view space: oriented
// along its chord (z), across its axis at the middle (x) and through it (y),
// right-handed. What the raster tests is not the swept surface but its
// pieces (spline_hit): rims, round cones between the rim points of the
// sections at the pieces' ends, faces, bilinear patches between points within
// the radius of those, caps, capsules between them. All of it lies in the
// convex hull of the balls of the radius at those rim points, so the box
// bounding those balls bounds it: exact, and for a ribbon as thin as it is
// (the box around the part's bounding capsule was as thick as it was wide).
// The cull writes it once per part (element_pass); the vertex stage reads it
// instead of rebuilding the part at each of the box's corners.
struct SplineBox {
    float3 c;                   // centre
    float3 x, y, z;             // half axes
};

// With it, each piece's extent in the box, a low and a high byte along each
// of its axes (fractions of the box's, rounded outward): along z (sl, piece
// k in bits 16 (k & 1) of word k / 2) and across, x and y (sxy, word k:
// x low, x high, y low, y high). The box they cut bounds the piece (the
// balls at its two sections' rim points), which is what the raster draws
// for it (spline_vs). The sections are this loop's already. Across matters:
// the part's box spans the ribbon as it turns over the part (a helix's
// twists by a right angle), a piece's only as it is there; with z alone the
// pieces' boxes took 1.7 to 1.9 times the whole part's fragments (lavapipe,
// one protein copy).
SplineBox spline_box(SplinePart sp, uint pieces, out uint sl[8], out uint sxy[16]) {
    SplineBox bx;
    float3 ca = spline_centre(sp, sp.u0), cb = spline_centre(sp, sp.u1);
    SplineSection sm = spline_section(sp, 0.5 * (sp.u0 + sp.u1));
    float3 z  = cb - ca;
    float  zl = length(z);
    z = zl > 1e-20 ? z / zl : (dot(sm.t, sm.t) > 0.0 ? normalize(sm.t) : float3(0.0, 0.0, 1.0));
    float3 x  = sm.w - z * dot(sm.w, z);
    float  xl = length(x);
    if (!(xl > 1e-6)) {                                 // no axis (tubes): any normal of the chord
        x  = abs(z.x) < 0.9 ? float3(1.0, 0.0, 0.0) : float3(0.0, 1.0, 0.0);
        x -= z * dot(x, z);
        xl = length(x);
    }
    x /= xl;
    float3 y  = cross(z, x);                            // (x, y, z) right-handed
    float3 lo = float3(1e30), hi = float3(-1e30);
    float  n  = float(max(pieces, 1u));
    float3 plo[16], phi[16];                            // each piece's extent
    float3 pl = float3(0.0), ph = float3(0.0);          // the previous section's
    for (uint k = 0u; k <= pieces; ++k) {
        float  f = float(k) / n;
        SplineSection s = spline_section(sp, spline_piece_u(sp, k, pieces));
        float  a = lerp(sp.a0, sp.a1, f), r = lerp(sp.r0, sp.r1, f);
        float3 p = s.c + s.w * a, m = s.c - s.w * a;     // the rim points (spline_hit's)
        float3 qp = float3(dot(p, x), dot(p, y), dot(p, z)), qm = float3(dot(m, x), dot(m, y), dot(m, z));
        float3 sl0 = min(qp, qm) - r, sh0 = max(qp, qm) + r;
        lo = min(lo, sl0);
        hi = max(hi, sh0);
        if (k > 0u) { plo[k - 1u] = min(pl, sl0); phi[k - 1u] = max(ph, sh0); }
        pl = sl0; ph = sh0;
    }
    float3 h = 0.5 * (hi - lo);
    h += 0.002 * max(h.x, max(h.y, h.z)) + 1e-6;        // see sphere_vs: not just touching
    float3 q = 0.5 * (hi + lo);
    bx.c = x * q.x + y * q.y + z * q.z;
    bx.x = x * h.x;
    bx.y = y * h.y;
    bx.z = z * h.z;
    float3 qb = q - h, qs = 255.0 / (2.0 * h);
    for (uint i = 0u; i < 8u; ++i) sl[i] = 0u;
    for (uint i = 0u; i < 16u; ++i) sxy[i] = 0u;
    for (uint k = 0u; k < pieces; ++k) {
        uint3 l = uint3(clamp(floor((plo[k] - qb) * qs - 0.01), 0.0, 255.0));
        uint3 u = uint3(clamp(ceil((phi[k] - qb) * qs + 0.01), 0.0, 255.0));
        sl[k >> 1] |= (l.z | (u.z << 8)) << ((k & 1u) * 16u);
        sxy[k] = l.x | (u.x << 8) | (l.y << 16) | (u.y << 24);
    }
    return bx;
}

// Phase 1 draws the spline parts' boxes nearest first (v.spl_order), so the
// depth test turns away the fragments of much of what is behind before their
// hit: the parts' fragments are the frame's cost, and in a sparse cartoon the
// copies behind show through it, which the pyramid's coarse farthest depths
// cannot cull. Within one pass: the M4 turns away a stage's fragments that
// write depth (depth(less)) against what the pass drew before them, nearest
// first 18 to 21% of the raster at 64 protein copies; render passes of their
// own, nearest first, bought nothing more. A coarse order: spl_order even
// steps of the view depth (d, positive) over phase 1's visible clusters'
// (C_ZRANGE, cull_clusters), each part's boxes by its box's centre. On the
// M4 256 steps beat 64 by 2 to 5% at 64 copies, 64 beat 16 more; ordering
// each box by its own centre or near face instead bought nothing. (Steps of
// the depth's octaves from the near plane, the first take, put a whole scene
// in two buckets: from a camera 1000 A away its 100 A of depth is a seventh
// of an octave.)
uint spline_bucket(ViewData v, Lists L, float d) {
    uint  qn = L.counters[C_ZRANGE], qf = L.counters[C_ZRANGE + 1u];
    float zn = qn != 0u ? asfloat(~qn) : 0.0, zf = asfloat(qf);
    float t  = (d - zn) / max(zf - zn, 1e-6);
    float nb = float(min(v.spl_order, SPLINE_BUCKETS));
    return uint(clamp(floor(t * nb), 0.0, nb - 1.0));
}

// The boxes of a part of n pieces in the hardware raster: one per group of
// spl_group pieces (0: one), the cut of the part's box that bounds the
// group (spline_box's sl and sxy). A fragment of a box tests its group's pieces
// alone (spline_hit_range): of a whole part's box it tested every piece whose
// bounding sphere its ray met, and on a ribbon those spheres are as wide as
// the ribbon, which put most of a part's pieces under every fragment.
uint spline_groups(ViewData v, uint n) {
    return v.spl_group == 0u ? 1u : (n + v.spl_group - 1u) / v.spl_group;
}

// The hardware raster's record of a part (Lists.hw2b, SPLINE_RECORD float4
// at SPLINE_RECORD i): its box, pieces, state bits and pieces' slices for the
// vertex stage, and the part itself for the fragments, which read it instead of rebuilding
// it from its control points (the index walk, five points, five axes, three
// profiles and a transform, dependent loads all, for every fragment). The
// part as spline_part made it, to the bit: the resolve and the pick rebuild
// it with spline_part, as the raster did.
// With the order (spl_order), r[2].w: the part's depth bucket (spline_bucket).
static const uint SPLINE_RECORD = 20u;

void spline_record_write(Lists L, uint i, SplineBox bx, uint sl[8], uint sxy[16], uint pieces, uint st, SplinePart sp) {
    float4* r = L.hw2b + SPLINE_RECORD * i;
    r[0]  = float4(bx.c, asfloat(pieces));
    r[1]  = float4(bx.x, asfloat(st));
    r[2]  = float4(bx.y, 0.0);
    r[3]  = float4(bx.z, 0.0);
    r[4]  = float4(sp.p0, sp.u0);
    r[5]  = float4(sp.p1, sp.u1);
    r[6]  = float4(sp.p2, sp.a0);
    r[7]  = float4(sp.p3, sp.a1);
    r[8]  = float4(sp.p4, sp.r0);
    r[9]  = float4(sp.w0, sp.r1);
    r[10] = float4(sp.w1, sp.ru0);
    r[11] = float4(sp.w2, sp.ru1);
    r[12] = float4(sp.w3, asfloat(sp.caps));
    r[13] = float4(sp.w4, asfloat(sp.ok ? 1u : 0u));
    r[14] = asfloat(uint4(sl[0], sl[1], sl[2], sl[3]));
    r[15] = asfloat(uint4(sl[4], sl[5], sl[6], sl[7]));
    for (uint j = 0u; j < 4u; ++j) r[16u + j] = asfloat(uint4(sxy[4u * j], sxy[4u * j + 1u], sxy[4u * j + 2u], sxy[4u * j + 3u]));
}

uint record_word(float4* r, uint w) {
    uint4 q = asuint(r[w >> 2]);
    uint  j = w & 3u;
    return j == 0u ? q.x : j == 1u ? q.y : j == 2u ? q.z : q.w;
}

// Piece k's cut of its part's box (spline_box's sl and sxy): the low bytes
// along x, y, z, then the high ones
void spline_record_cut(float4* r, uint k, out uint3 lo, out uint3 hi) {
    uint z  = record_word(r, 56u + (k >> 1)) >> ((k & 1u) * 16u);
    uint xy = record_word(r, 64u + k);
    lo = uint3(xy & 255u, (xy >> 16) & 255u, z & 255u);
    hi = uint3((xy >> 8) & 255u, xy >> 24, (z >> 8) & 255u);
}

// The box of pieces k0 + 1 .. k1 of the part of record r: the cut of the
// part's box that bounds their cuts (the whole box for all of them)
SplineBox spline_record_group_box(float4* r, uint n, uint k0, uint k1) {
    SplineBox b;
    b.c = r[0].xyz; b.x = r[1].xyz; b.y = r[2].xyz; b.z = r[3].xyz;
    if (k0 == 0u && k1 == n) return b;
    uint3 lo = uint3(255u), hi = uint3(0u);
    for (uint k = k0; k < k1; ++k) {
        uint3 l, u;
        spline_record_cut(r, k, l, u);
        lo = min(lo, l); hi = max(hi, u);
    }
    float3 fl = float3(lo) * (1.0 / 255.0), fh = float3(hi) * (1.0 / 255.0);
    b.c += b.x * (fl.x + fh.x - 1.0) + b.y * (fl.y + fh.y - 1.0) + b.z * (fl.z + fh.z - 1.0);
    b.x *= fh.x - fl.x;
    b.y *= fh.y - fl.y;
    b.z *= fh.z - fl.z;
    return b;
}

// The pieces of the part's box j (spl_group of them; 0: all)
void spline_group_range(ViewData v, uint n, uint j, out uint k0, out uint k1) {
    k0 = v.spl_group == 0u ? 0u : j * v.spl_group;
    k1 = v.spl_group == 0u ? n : min(k0 + v.spl_group, n);
}

SplinePart spline_record_part(Lists L, uint i) {
    float4* r = L.hw2b + SPLINE_RECORD * i;
    SplinePart sp;
    float4 q;
    q = r[4];  sp.p0 = q.xyz; sp.u0  = q.w;
    q = r[5];  sp.p1 = q.xyz; sp.u1  = q.w;
    q = r[6];  sp.p2 = q.xyz; sp.a0  = q.w;
    q = r[7];  sp.p3 = q.xyz; sp.a1  = q.w;
    q = r[8];  sp.p4 = q.xyz; sp.r0  = q.w;
    q = r[9];  sp.w0 = q.xyz; sp.r1  = q.w;
    q = r[10]; sp.w1 = q.xyz; sp.ru0 = q.w;
    q = r[11]; sp.w2 = q.xyz; sp.ru1 = q.w;
    q = r[12]; sp.w3 = q.xyz; sp.caps = asuint(q.w);
    q = r[13]; sp.w4 = q.xyz; sp.ok   = asuint(q.w) != 0u;
    sp.nb = 0u;                         // in Lists.smap, not here
    return sp;
}

// ---------------------------------------------------------------------------
// Polygons (md_render_polygon_style_t): a flat convex polygon of n corners
// (3 .. 8, the same for a whole batch), made solid by a ball of the radius.
// Its plane: Newell's normal of the corners about their centroid (the fit of
// a polygon given in order, oriented by its winding); the corners projected
// onto it. The solid is the plate, the polygon moved out by the radius to
// either side, and a capsule along each edge: the Minkowski sum, for a
// convex polygon. Every stage builds the polygon with poly_part, so they
// agree to the bit. The corners live in registers: every index into q is a
// constant of a loop Slang unrolls ([unroll] is only a hint to the driver:
// lavapipe's pick kernel crashed on the array indexed at run time, and
// elsewhere it would have been local memory).
// ---------------------------------------------------------------------------

static const uint POLY_MAX = 8u;
static const float PI = 3.14159265358979;

struct PolyPart {
    bool   ok;
    bool   planar;              // a plane: corners not on a line
    uint   n;
    float3 q[POLY_MAX];         // projected onto the plane, scaled about c (shrink)
    float3 c;                   // centroid
    float3 nrm;                 // unit normal, by the winding
    float  r;
    float  h;                   // the plate's half thickness: r (flat), less (a dish; s1, the fraction)
    bool   circle;              // F_CIRCLE: the circle inside it, a torus of tube r
    float  R;                   // its major radius
    float3 tng;                 // unit, in the plane towards the first corner: the torus' x
    float  ang[POLY_MAX];       // each corner's angle about nrm from tng, increasing from 0
    uint   dashes;              // over each edge, 0: solid
};

uint poly_n(Batch b) { return clamp(b.poly_n, 3u, POLY_MAX); }

// The corner after k (constant k)
float3 poly_next(PolyPart pp, uint k) {
    return k + 1u < pp.n ? pp.q[min(k + 1u, POLY_MAX - 1u)] : pp.q[0];
}

float3 poly_any_perpendicular(float3 t) {
    float3 v = abs(t.x) < 0.9 ? float3(1.0, 0.0, 0.0) : float3(0.0, 1.0, 0.0);
    return normalize(cross(t, v));
}

// Centroid, plane, projection: of corners q[0 .. n) in any space (a
// similarity maps the plane of one space to the plane of the other)
void poly_plane(inout PolyPart pp) {
    float3 c = float3(0.0);
    [ForceUnroll] for (uint k = 0u; k < POLY_MAX; ++k) if (k < pp.n) c += pp.q[k];
    c /= float(pp.n);
    float3 nv = float3(0.0);
    float  sz = 0.0;
    [ForceUnroll] for (uint k = 0u; k < POLY_MAX; ++k) {
        if (k < pp.n) {
            nv += cross(pp.q[k] - c, poly_next(pp, k) - c);
            sz = max(sz, length(pp.q[k] - c));
        }
    }
    float nl = length(nv);
    pp.planar = nl > 1e-6 * sz * sz;
    if (pp.planar) {
        pp.nrm = nv / nl;
        [ForceUnroll] for (uint k = 0u; k < POLY_MAX; ++k) if (k < pp.n) pp.q[k] -= pp.nrm * dot(pp.q[k] - c, pp.nrm);
    } else {
        // on a line (or a point): the capsules of its edges alone
        float3 d = pp.q[0] - c;
        pp.nrm = poly_any_perpendicular(dot(d, d) > 0.0 ? normalize(d) : float3(0.0, 0.0, 1.0));
    }
    pp.c = c;
}

PolyPart poly_part(ViewData v, Batch b, uint inst, uint e, bool fade) {
    PolyPart pp;
    pp.ok = false; pp.planar = false; pp.r = 0.0; pp.h = 0.0;
    pp.n  = poly_n(b);
    Mat T = inst_transform(b, inst);
    Mat V = M(v, view);
    [ForceUnroll] for (uint k = 0u; k < POLY_MAX; ++k) {
        pp.q[k] = float3(0.0);
        if (k < pp.n) pp.q[k] = mulp(V, mulp(T, load_pos(b, point_of(b, e, k, pp.n))));
    }
    poly_plane(pp);
    float f = 1.0;
    if (fade && (b.flags & F_FADE) != 0u && (b.flags & F_FADE_SHRINK) != 0u) f = fade_size(fade_ts(b, -pp.c.z));
    if (f != 1.0) {
        [ForceUnroll] for (uint k = 0u; k < POLY_MAX; ++k) if (k < pp.n) pp.q[k] = pp.c + (pp.q[k] - pp.c) * f;
    }
    pp.r  = b.s0 * length(T.c0.xyz) * f;
    pp.h  = pp.r * clamp(b.s1, 0.0, 1.0);
    pp.ok = pp.r > 0.0;
    pp.circle = (b.flags & F_CIRCLE) != 0u;
    pp.R = 0.0; pp.tng = float3(1.0, 0.0, 0.0); pp.dashes = 0u;
    [ForceUnroll] for (uint k = 0u; k < POLY_MAX; ++k) pp.ang[k] = 0.0;
    if (pp.circle) {
        // the apothem: the least distance in the plane from the centroid to an edge's line
        float ap = 3.4e38;
        [ForceUnroll] for (uint k = 0u; k < POLY_MAX; ++k) {
            if (k < pp.n) {
                float3 a = pp.q[k] - pp.c, d = poly_next(pp, k) - pp.q[k];
                float  dd = dot(d, d);
                if (dd > 0.0) ap = min(ap, abs(dot(cross(a, d), pp.nrm)) * rsqrt(dd));
            }
        }
        pp.R  = ap - b.poly_inset * length(T.c0.xyz) * f;
        pp.ok = pp.ok && pp.planar && pp.R > 2.0 * pp.r;
        float3 q0 = pp.q[0] - pp.c;
        pp.tng = dot(q0, q0) > 0.0 ? normalize(q0) : poly_any_perpendicular(pp.nrm);
        float3 bit = cross(pp.nrm, pp.tng);
        [ForceUnroll] for (uint k = 1u; k < POLY_MAX; ++k) {
            if (k < pp.n) {
                float3 q = pp.q[k] - pp.c;
                float  a = atan2(dot(q, bit), dot(q, pp.tng));
                pp.ang[k] = a < 0.0 ? a + 2.0 * PI : a;
            }
        }
        pp.dashes = b.poly_dashes;
    }
    return pp;
}

// Visible when all its corners are, its state bits all theirs
bool poly_visible(Batch b, uint e, out uint st) {
    uint n = poly_n(b);
    bool vis = id_visible(b, e);
    st = ST_ALL;
    for (uint k = 0u; k < n; ++k) {
        uint ai = attr_of(b, point_of(b, e, k, n));
        vis = vis && attr_visible(b, ai);
        st = st_meet(st, attr_state(b, ai));
    }
    return vis;
}

// ---- The circles (F_CIRCLE): md_gl's ring.frag, a torus in the polygon's
// plane. The ray is intersected analytically (the quartic of Inigo Quilez,
// torIntersect), accurate in float only with coefficients of order one: so
// in the torus' frame scaled by 1 / R (the torus is (1, r / R)), from where
// the ray enters a sphere about it a tube radius clear of it (an origin on
// the torus' bounding sphere makes the constant term vanish and the
// inversion overflow); the inversion below 0.001 rather than 0.01 (the
// inverted quartic's discriminant cancels in float); two steps along the ray
// by the distance to the torus polish the root. md_gl measured one ray in
// 10^4 off at r / R ~ 0.1, almost all grazing a ring seen edge on.

// The crossings of the ray (ro, rd unit) with the torus (tor.x about z, tube
// tor.y), ascending in t[] (1e20 past them): 0, 2 or 4
int tor_roots(float3 ro, float3 rd, float2 tor, out float t[4]) {
    t[0] = 1e20; t[1] = 1e20; t[2] = 1e20; t[3] = 1e20;
    float po = 1.0;
    float Ra2 = tor.x * tor.x, ra2 = tor.y * tor.y;
    float m = dot(ro, ro), n = dot(ro, rd);
    float k  = (m + Ra2 - ra2) / 2.0;
    float k3 = n;
    float k2 = n * n - Ra2 * dot(rd.xy, rd.xy) + k;
    float k1 = n * k - Ra2 * dot(rd.xy, ro.xy);
    float k0 = k * k - Ra2 * dot(ro.xy, ro.xy);
    if (abs(k3 * (k3 * k3 - k2) + k1) < 0.001) {
        po = -1.0;
        float tmp = k1; k1 = k3; k3 = tmp;
        k0 = 1.0 / k0;
        k1 = k1 * k0; k2 = k2 * k0; k3 = k3 * k0;
    }
    float c2 = k2 * 2.0 - 3.0 * k3 * k3;
    float c1 = k3 * (k3 * k3 - k2) + k1;
    float c0 = k3 * (k3 * (c2 + 2.0 * k2) - 8.0 * k1) + 4.0 * k0;
    c2 /= 3.0; c1 *= 2.0; c0 /= 3.0;
    float Q = c2 * c2 + c0;
    float R = c2 * c2 * c2 - 3.0 * c2 * c0 + c1 * c1;
    float h = R * R - Q * Q * Q;
    int count = 0;
    if (h >= 0.0) {
        h = sqrt(h);
        float v = sign(R + h) * pow(abs(R + h), 1.0 / 3.0);
        float u = sign(R - h) * pow(abs(R - h), 1.0 / 3.0);
        float2 s = float2((v + u) + 4.0 * c2, (v - u) * sqrt(3.0));
        float y = sqrt(0.5 * (length(s) + s.x));
        float x = 0.5 * s.y / y;
        float r = 2.0 * c1 / (x * x + y * y);
        float t1 =  x - r - k3; t1 = (po < 0.0) ? 2.0 / t1 : t1;
        float t2 = -x - r - k3; t2 = (po < 0.0) ? 2.0 / t2 : t2;
        t[0] = t1; t[1] = t2;
        count = 2;
    } else {
        float sQ = sqrt(Q);
        float w  = sQ * cos(acos(clamp(-R / (sQ * Q), -1.0, 1.0)) / 3.0);
        float d2 = -(w + c2);
        if (d2 < 0.0) return 0;
        float d1 = sqrt(d2);
        float e1 = w - 2.0 * c2 + c1 / d1;
        float e2 = w - 2.0 * c2 - c1 / d1;
        if (e1 >= 0.0) {
            float h1 = sqrt(e1);
            float t1 = -d1 - h1 - k3; t1 = (po < 0.0) ? 2.0 / t1 : t1;
            float t2 = -d1 + h1 - k3; t2 = (po < 0.0) ? 2.0 / t2 : t2;
            t[0] = t1; t[1] = t2;
            count = 2;
        }
        if (e2 >= 0.0) {
            float h2 = sqrt(e2);
            float t3 = d1 - h2 - k3; t3 = (po < 0.0) ? 2.0 / t3 : t3;
            float t4 = d1 + h2 - k3; t4 = (po < 0.0) ? 2.0 / t4 : t4;
            if (count == 0) { t[0] = t3; t[1] = t4; } else { t[2] = t3; t[3] = t4; }
            count += 2;
        }
    }
    // ascending: a sorting network of four
    float a0 = min(t[0], t[1]), a1 = max(t[0], t[1]), a2 = min(t[2], t[3]), a3 = max(t[2], t[3]);
    float b0 = min(a0, a2), b2 = max(a0, a2), b1 = min(a1, a3), b3 = max(a1, a3);
    t[0] = b0; t[1] = min(b1, b2); t[2] = max(b1, b2); t[3] = b3;
    return count;
}

float3 tor_normal(float3 p, float2 tor) {
    return normalize(p * (dot(p, p) - tor.y * tor.y - tor.x * tor.x * float3(1.0, 1.0, -1.0)));
}

// The angle of a point of the torus' frame about its axis, in [0, 2 pi)
float circle_angle(float2 p) {
    float a = atan2(p.y, p.x);
    return a < 0.0 ? a + 2.0 * PI : a;
}

// Between corners k and k + 1 (edge k) at angle a: at u along it, linear in the angle
void circle_segment(PolyPart pp, float a, out uint k, out float u) {
    k = 0u;
    [ForceUnroll] for (uint i = 1u; i < POLY_MAX; ++i) if (i < pp.n && pp.ang[i] <= a) k = i;
    float a0 = 0.0, a1 = 2.0 * PI;
    [ForceUnroll] for (uint i = 0u; i < POLY_MAX; ++i) {
        if (i == k) a0 = pp.ang[i];
        if (i == k + 1u && i < pp.n) a1 = pp.ang[i];
    }
    u = a1 > a0 ? saturate((a - a0) / (a1 - a0)) : 0.0;
}

// DASHED: m dashes over each edge, each in the middle half of its m-th of the
// edge, so the gaps are centred on the corners
static const float CIRCLE_DASH_FILL = 0.5;

bool circle_in_dash(float u, float m) {
    float g = 0.5 * (1.0 - CIRCLE_DASH_FILL), w = frac(u * m);
    return g <= w && w <= 1.0 - g;
}

// The angle where the dash after the gap at u along edge k begins, going
// around in the direction of s (increasing angle where s > 0): its flat end
float circle_next_dash(PolyPart pp, uint k, float u, float m, float s) {
    float g = 0.5 * (1.0 - CIRCLE_DASH_FILL);
    float c = floor(u * m), w = u * m - c, e;
    uint  kk = k;
    if (s > 0.0) {
        e = (w < g ? c + g : c + 1.0 + g) / m;
        if (e > 1.0) { kk = k + 1u < pp.n ? k + 1u : 0u; e = g / m; }
    } else {
        e = (w > 1.0 - g ? c + 1.0 - g : c - g) / m;
        if (e < 0.0) { kk = k > 0u ? k - 1u : pp.n - 1u; e = 1.0 - g / m; }
    }
    float a0 = 0.0, a1 = 2.0 * PI;
    [ForceUnroll] for (uint i = 0u; i < POLY_MAX; ++i) {
        if (i == kk) a0 = pp.ang[i];
        if (i == kk + 1u && i < pp.n) a1 = pp.ang[i];
    }
    return a0 + (a1 - a0) * e;
}

// The ray (lo, ld) within the tube from t_in to t_out against the dashes (the
// torus' frame): entering within a dash it hits the tube there (side);
// entering in a gap, the flat end of the next dash the way it goes around,
// if it reaches that before it leaves the tube (the end: a disc of the tube
// in a plane through the axis). The angle along a line only ever increases
// or decreases, so no other dash comes first.
bool circle_dash_hit(PolyPart pp, float3 lo, float3 ld, float2 tor, float t_in, float t_out, float m,
                     out float t_hit, out float3 nrm, out bool side) {
    t_hit = -1.0; nrm = float3(0.0); side = true;
    uint  k;
    float u;
    if (t_in <= 0.0) {                      // from within the tube: where it leaves, in a dash
        float3 p = lo + ld * t_out;
        circle_segment(pp, circle_angle(p.xy), k, u);
        if (t_out <= 0.0 || !circle_in_dash(u, m)) return false;
        t_hit = t_out;
        return true;
    }
    float3 p = lo + ld * t_in;
    circle_segment(pp, circle_angle(p.xy), k, u);
    if (circle_in_dash(u, m)) { t_hit = t_in; return true; }
    float s = p.x * ld.y - p.y * ld.x;      // the rate of the angle along the ray, up to a positive factor
    if (s == 0.0) return false;
    float  a   = circle_next_dash(pp, k, u, m, s);
    float2 dir = float2(cos(a), sin(a));
    float3 nb  = float3(-dir.y, dir.x, 0.0);
    float  den = dot(ld, nb);
    if (den == 0.0) return false;
    float  tb  = -dot(lo, nb) / den;
    float3 q   = lo + ld * tb;
    float  rho = dot(q.xy, dir), dr = rho - tor.x;
    if (tb < t_in - 1.0e-4 || rho <= 0.0 || dr * dr + q.z * q.z > tor.y * tor.y) return false;
    t_hit = max(tb, t_in);
    nrm   = s > 0.0 ? -nb : nb;
    side  = false;
    return true;
}

SplineHit circle_hit(Ray r, PolyPart pp) {
    SplineHit h;
    h.t = -1.0;
    h.n = pp.nrm;
    float3 bit  = cross(pp.nrm, pp.tng);
    float  invR = 1.0 / pp.R;
    float2 tor  = float2(1.0, pp.r * invR);
    float  tc;
    Ray    l    = ray_near(r, pp.c, tc);
    float3 o    = l.o - pp.c;
    float3 lo   = float3(dot(o, pp.tng), dot(o, bit), dot(o, pp.nrm)) * invR;
    float3 ld   = float3(dot(l.d, pp.tng), dot(l.d, bit), dot(l.d, pp.nrm));
    float  to   = -tc * invR;                   // r's origin, a t of (lo, ld)
    float  rb   = 1.0 + 2.0 * tor.y;            // re-origin, a tube radius clear of the torus
    float  bb   = dot(lo, ld);
    float  hh   = bb * bb - (dot(lo, lo) - rb * rb);
    if (hh < 0.0) return h;
    hh = sqrt(hh);
    if (-bb + hh < to) return h;
    float t0 = max(-bb - hh, to);
    lo += ld * t0;
    float roots[4];
    int   count = tor_roots(lo, ld, tor, roots);
    float t = -1.0;
    bool  side = true;
    float3 en = float3(0.0);
    if (pp.dashes == 0u) {
        [ForceUnroll] for (int i = 0; i < 4; ++i) if (t < 0.0 && i < count && roots[i] > 0.0) t = roots[i];
    } else {
        float m = float(pp.dashes);
        [ForceUnroll] for (int i = 0; i < 4; i += 2) {
            if (t < 0.0 && i + 1 < count) {
                float th; float3 nn; bool sd;
                if (circle_dash_hit(pp, lo, ld, tor, roots[i], roots[i + 1], m, th, nn, sd)) { t = th; en = nn; side = sd; }
            }
        }
    }
    if (!(t > 0.0) || t >= 1e19) return h;
    float3 ln;
    if (side) {
        [ForceUnroll] for (int i = 0; i < 2; ++i) {     // polish: by the distance to the torus
            float3 p = lo + ld * t;
            t += length(float2(length(p.xy) - tor.x, p.z)) - tor.y;
        }
        ln = tor_normal(lo + ld * t, tor);
    } else {
        ln = en;
    }
    h.t = tc + (t0 + t) * pp.R;
    h.n = normalize(pp.tng * ln.x + bit * ln.y + pp.nrm * ln.z);
    return h;
}

// The ray against the polygon: the plate's face towards it, then a capsule
// per edge. A flat plate (h = r) makes the solid convex: where the face is
// hit it is the nearest. A dished one (h < r) lies below the rims, which
// stand above it near the edges: the nearest of all.
SplineHit poly_hit(Ray r, PolyPart pp) {
    if (pp.circle) return circle_hit(r, pp);
    SplineHit h;
    h.t = -1.0;
    h.n = float3(0.0, 0.0, 1.0);
    float dn = dot(r.d, pp.nrm);
    if (pp.planar && abs(dn) > 1e-12) {
        float sg = dn < 0.0 ? 1.0 : -1.0;           // the face towards the ray
        float t  = dot(pp.c + pp.nrm * (pp.h * sg) - r.o, pp.nrm) / dn;
        if (t >= 0.0) {
            float3 p = r.o + r.d * t - pp.nrm * (pp.h * sg);     // onto the polygon's plane
            bool inside = true;
            [ForceUnroll] for (uint k = 0u; k < POLY_MAX; ++k) {
                if (k < pp.n) inside = inside && dot(cross(poly_next(pp, k) - pp.q[k], p - pp.q[k]), pp.nrm) >= 0.0;
            }
            if (inside) { h.t = t; h.n = pp.nrm * sg; }
        }
    }
    if (h.t >= 0.0 && pp.h >= pp.r) return h;      // flat: a face, where it is, is nearer than any rim
    [ForceUnroll] for (uint k = 0u; k < POLY_MAX; ++k) {
        if (k < pp.n) spline_take_capsule(r, h, pp.q[k], poly_next(pp, k), pp.r);
    }
    return h;
}

// Its bounding sphere: as a capsule of length 0
Geo poly_geo_part(ViewData v, Batch b, uint inst, uint e, bool fade, out PolyPart pp) {
    Geo g;
    g.ok = false; g.faded = false; g.kind = 3u; g.st = 0u; g.a = float3(0.0); g.b = float3(0.0); g.r = 0.0; g.rr = float2(0.0);
    pp = poly_part(v, b, inst, e, fade);
    uint st;
    if (!poly_visible(b, e, st)) return g;
    g.st = st;
    if (fade && (b.flags & F_FADE) != 0u) {
        float2 t = fade_ts(b, -pp.c.z);
        bool keep = true;
        if ((b.flags & F_FADE_THIN) != 0u) {
            for (uint k = 0u; k < pp.n; ++k) keep = keep && fade_keeps(t, attr_of(b, point_of(b, e, k, pp.n)));
        }
        g.faded = ((b.flags & F_FADE_SHRINK) != 0u && fade_size(t) <= 0.0) || !keep;
    }
    if (!pp.ok || g.faded) return g;
    float d = 0.0;
    [ForceUnroll] for (uint k = 0u; k < POLY_MAX; ++k) if (k < pp.n) d = max(d, length(pp.q[k] - pp.c));
    g.a  = pp.c;
    g.b  = pp.c;
    g.r  = d + pp.r;
    g.ok = true;
    return g;
}

Geo poly_geo(ViewData v, Batch b, uint inst, uint e, bool fade) {
    PolyPart pp;
    return poly_geo_part(v, b, inst, e, fade, pp);
}

// Corner c of the box around the polygon, in clip space: in its plane the
// rectangle of its corners along u (towards the first) and w = n x u,
// widened by the radius; across it, the radius. (u, w, n) is right-handed,
// as the capsules' box frame: the same indices face out.
float4 poly_box_corner(ViewData v, PolyPart pp, uint c) {
    float3 u  = pp.q[0] - pp.c;
    u -= pp.nrm * dot(u, pp.nrm);
    float  ul = length(u);
    u = ul > 1e-20 ? u / ul : poly_any_perpendicular(pp.nrm);
    float3 w  = cross(pp.nrm, u);
    float2 lo = float2(0.0), hi = float2(0.0);     // the centroid is inside
    [ForceUnroll] for (uint k = 0u; k < POLY_MAX; ++k) {
        if (k < pp.n) {
            float2 x = float2(dot(pp.q[k] - pp.c, u), dot(pp.q[k] - pp.c, w));
            lo = min(lo, x); hi = max(hi, x);
        }
    }
    float  br = pp.r * 1.002;               // see sphere_vs: not just touching
    float3 p  = pp.c
              + u * (((c & 1u) != 0u) ? hi.x + br : lo.x - br)
              + w * (((c & 2u) != 0u) ? hi.y + br : lo.y - br)
              + pp.nrm * (((c & 4u) != 0u) ? br : -br);
    return mul4(M(v, proj), float4(p, 1.0));
}

// Screen bounds of a view-space sphere (the bounding sphere of an element),
// from the unjittered projection, padded by a pixel for the jitter.
struct Bounds {
    bool   outside;             // wholly outside the frustum
    bool   near_clip;           // crosses the near plane: no bounds, no occlusion test
    float2 pmin;                // pixels, top-left origin
    float2 pmax;
    float  dnear;               // depth of its nearest point
};

Bounds sphere_bounds(ViewData v, float3 c, float r) {
    Bounds bd;
    bd.outside   = false;
    bd.near_clip = false;
    bd.pmin      = float2(0.0);
    bd.pmax      = v.viewport.xy;
    bd.dnear     = 1.0;
    if (c.z - r > v.near_z) { bd.outside = true; return bd; }
    if (c.z + r > v.near_z) { bd.near_clip = true; return bd; }
    Mat P = M(v, proj_cur);
    float2 lo, hi;
    if (v.ortho != 0u) {
        float2 nc = float2(P.c0.x * c.x, P.c1.y * c.y) + P.c3.xy;
        float2 nr = abs(float2(P.c0.x, P.c1.y)) * r;
        lo = nc - nr;
        hi = nc + nr;
    } else {
        // The tangents from the eye in the xz and yz planes: x / -z of the two
        // tangent points, exact for a sphere in front of the near plane.
        float zf = -c.z;
        float2 cc = c.xy;
        float2 d2 = cc * cc + zf * zf;
        float2 t  = sqrt(max(d2 - r * r, 0.0));
        float2 s0 = (t * cc - r * zf) / (t * zf + r * cc);
        float2 s1 = (t * cc + r * zf) / (t * zf - r * cc);
        float2 smin = min(s0, s1);
        float2 smax = max(s0, s1);
        float2 sc = float2(P.c0.x, P.c1.y);
        float2 off = -P.c2.xy;              // off-centre projections
        float2 a0 = smin * sc + off;
        float2 a1 = smax * sc + off;
        lo = min(a0, a1);
        hi = max(a0, a1);
    }
    // ndc -> pixels (y flips)
    float2 wh = v.viewport.xy;
    bd.pmin = float2((lo.x * 0.5 + 0.5) * wh.x, (0.5 - hi.y * 0.5) * wh.y) - 1.0;
    bd.pmax = float2((hi.x * 0.5 + 0.5) * wh.x, (0.5 - lo.y * 0.5) * wh.y) + 1.0;
    float4 cz = mul4(P, float4(c.x, c.y, c.z + r, 1.0));
    bd.dnear = cz.z / cz.w;
    if (bd.pmax.x <= 0.0 || bd.pmax.y <= 0.0 || bd.pmin.x >= wh.x || bd.pmin.y >= wh.y || bd.dnear < 0.0) bd.outside = true;
    return bd;
}

// A capsule is the convex hull of its two end spheres, so its rectangle is
// the union of theirs (not the bounding sphere's: for a stick that is up to
// (length + 2r)^2 against (length + 2r) x 2r)
Bounds geo_bounds(ViewData v, Geo g) {
    if (g.kind == 0u) return sphere_bounds(v, g.a, g.r);
    Bounds bd;
    bd.outside   = false;
    bd.near_clip = false;
    bd.pmin      = float2(0.0);
    bd.pmax      = v.viewport.xy;
    bd.dnear     = 1.0;
    if (min(g.a.z, g.b.z) - g.r > v.near_z) { bd.outside = true; return bd; }
    if (max(g.a.z, g.b.z) + g.r > v.near_z) { bd.near_clip = true; return bd; }
    Bounds b0 = sphere_bounds(v, g.a, g.r);
    Bounds b1 = sphere_bounds(v, g.b, g.r);
    bd.pmin  = min(b0.pmin, b1.pmin);
    bd.pmax  = max(b0.pmax, b1.pmax);
    bd.dnear   = max(b0.dnear, b1.dnear);
    float2 wh = v.viewport.xy;
    if (bd.pmax.x <= 0.0 || bd.pmax.y <= 0.0 || bd.pmin.x >= wh.x || bd.pmin.y >= wh.y || bd.dnear < 0.0) bd.outside = true;
    return bd;
}

// Occluded by phase 1's raster: nearer than nothing in its rectangle. The
// pyramid holds the farthest (min, under reverse Z) depth of each texel's
// pixels; level L texels are 2^(L+1) pixels across, and the level is the one
// at which the rectangle spans at most 2 x 2 texels.
bool hiz_occluded(ViewData v, DescriptorHandle<Texture2D<float>> hiz, Bounds bd) {
    if (v.occlusion == 0u || bd.near_clip) return false;
    float2 lo = max(bd.pmin, float2(0.0));
    float2 hi = min(bd.pmax, v.viewport.xy);
    float  w  = max(hi.x - lo.x, hi.y - lo.y);
    uint   L  = w <= 2.0 ? 0u : uint(ceil(log2(w))) - 1u;
    L = min(L, v.hiz_levels - 1u);
    uint dw = v.hiz_w, dh = v.hiz_h;
    for (uint j = 0u; j < L; ++j) { dw = max(1u, (dw + 1u) >> 1); dh = max(1u, (dh + 1u) >> 1); }
    float s  = float(1u << (L + 1u));
    int2  t0 = min(int2(floor(lo / s)), int2(int(dw) - 1, int(dh) - 1));
    int2  t1 = min(int2(floor((hi - 1e-3) / s)), int2(int(dw) - 1, int(dh) - 1));
    t1 = max(t0, t1);
    float m = hiz.Load(int3(t0.x, t0.y, int(L)));
    m = min(m, hiz.Load(int3(t1.x, t0.y, int(L))));
    m = min(m, hiz.Load(int3(t0.x, t1.y, int(L))));
    m = min(m, hiz.Load(int3(t1.x, t1.y, int(L))));
    return bd.dnear < m;
}

// The pixel centres an element can reach: its exact rectangle (the bounds
// without their pad) widened by the jitter this raster applies and a hair
// for rounding. x0, y0, x1, y1, inclusive; none when x1 < x0 or y1 < y0.
int4 reach_px(ViewData v, Bounds bd) {
    float  g  = v.jitter_px + 0.05;
    float2 lo = bd.pmin + (1.0 - g);
    float2 hi = bd.pmax - (1.0 - g);
    return int4(int2(ceil(lo - 0.5)), int2(floor(hi - 0.5)));
}

// The pixel centres this raster's rays can find it at: the exact rectangle
// moved by the jitter, which is a translation of the image (md_render.c),
// and a hair for rounding. reach_px widens it by the jitter's largest
// component on every side instead, as the cull's tests take any raster's: on
// H1N1 the boxes of the compute raster held some 2 pixels in 3 more.
int4 reach_px_jittered(ViewData v, Bounds bd) {
    float2 j  = float2(v.jitter_x, v.jitter_y);
    float2 lo = bd.pmin + 0.95 + j;
    float2 hi = bd.pmax - 0.95 + j;
    return int4(int2(ceil(lo - 0.5)), int2(floor(hi - 0.5)));
}

// ---------------------------------------------------------------------------
// Cull
//
// Two levels. Clusters are tested first (frustum, depth pyramid); the
// elements of the clusters that pass are tested one by one and sorted into
// the hardware and small-primitive lists, or, a cluster small on screen,
// its blocks of 64 into raster_clusters' (cluster_small). Occlusion keeps a
// visible set from raster to raster: an age per cluster (times instance),
// and the set's blocks as a list with an age per element (rasters since it
// was last visible; in the set below vis_keep).
//
//   phase 1   the set's blocks against the frustum alone, and of those, the
//             elements in the set, drawn untested. Then the pyramid of what
//             it drew.
//   phase 2   every cluster against that pyramid: the clusters' ages, and
//             the clusters visible and not in the set drawn, their elements
//             tested. Then the set's blocks again (retests): the elements
//             phase 1 drew tested, the others tested and drawn if visible.
//             The new set: the blocks of the clusters kept, with their
//             elements' ages.
//   state     clusters with a state bit, then their elements with one, into
//             the state lists for the masks: occluded or not, and not tested
//             against the frustum (the mask raster clips), so the lists hold
//             for any camera and are rebuilt only when the state bits or the
//             geometry change
//
// Phase 2 tests against what this raster drew, never against a raster
// before it: no jitter or camera motion between the two can have it cull
// what it should draw; they cost only what phase 2 draws. Without
// occlusion, phase 1 takes every cluster and there is no phase 2.
//
// Statistics count elements, each exactly once: elements of hidden clusters
// and hidden elements of visible ones at the cluster level, the rest where
// their fate is decided.
// ---------------------------------------------------------------------------

static const uint OUT_HIDDEN   = 0u;
static const uint OUT_OUTSIDE  = 1u;
static const uint OUT_OCCLUDED = 2u;
static const uint OUT_HW       = 3u;
static const uint OUT_SMALL    = 4u;
static const uint OUT_NONE     = 5u;   // a lane without an element
static const uint OUT_LOD      = 6u;   // dropped by its batch's fade


// Appends with one atomic per wave: the index for this lane (valid when it wants one)
// The lanes before this one that want: a ballot's count where the target has
// one (two instructions, where a prefix sum is a shuffle a step of log2 of the
// wave on the GTX 1060: the cull's dozen appends an element); WavePrefixSum on
// Metal, where WavePrefixCountBits has no lowering
uint wave_prefix_count(bool want) {
    __target_switch {
    case spirv: return WavePrefixCountBits(want);
    default:    return WavePrefixSum(want ? 1u : 0u);
    }
}

uint wave_append(uint* counter, bool want) {
    uint n    = WaveActiveCountBits(want);
    uint base = 0u;
    if (WaveIsFirstLane() && n > 0u) base = ((Atomic<uint>*)counter)->add(n);
    base = WaveReadLaneFirst(base);
    return base + wave_prefix_count(want);
}

// n entries of this lane's at the returned index; the wave's in one atomic
uint wave_reserve(uint* counter, uint n) {
    uint tot  = WaveActiveSum(n);
    uint base = 0u;
    if (WaveIsFirstLane() && tot > 0u) base = ((Atomic<uint>*)counter)->add(tot);
    base = WaveReadLaneFirst(base);
    return base + WavePrefixSum(n);
}

void wave_add(uint* counter, uint value) {
    uint n = WaveActiveSum(value);
    if (WaveIsFirstLane() && n > 0u) ((Atomic<uint>*)counter)->add(n);
}

void wave_count(uint* counter, bool want) { wave_add(counter, want ? 1u : 0u); }

uint grid_threads(uint n) { return 64u * min((n + 63u) / 64u, 65535u); }
uint grid_groups(uint n)  { return min(n, 65535u); }
// The element cull's clusters a group (cull_body): as many as keep about 256
// groups, from one to 64. 64 always, the first take, gave one protein
// copy's 31 visible clusters to one group, its 1850 parts in 29 rounds of
// 64 on one core (the heavy cull 0.7 ms on the M4, 1.25 at 64 copies), and
// 64 copies' 1968 clusters to 31 groups.
uint cluster_span(uint n)   { return clamp((n + 255u) / 256u, 1u, 64u); }
uint cluster_groups(uint n) { uint s = cluster_span(n); return min((n + s - 1u) / s, 65535u); }

// The batch of work item i: the last with offset <= i (batches without work
// share their offset with the next one, which wins)
#define FIND_BATCH(name, field) \
    uint name(BatchData* batches, uint count, uint i) { \
        uint lo = 0u, hi = count; \
        while (hi - lo > 1u) { uint mid = (lo + hi) >> 1; if (batches[mid].field <= i) lo = mid; else hi = mid; } \
        return lo; \
    }
// (and of the other offsets: the cluster work, the clusters, the roots, the instance, copy and molecule work)
FIND_BATCH(find_batch_work, work_offset)
FIND_BATCH(find_batch_cluster_work, cluster_work_offset)
FIND_BATCH(find_batch_cluster, cluster_base)
FIND_BATCH(find_batch_root, root_base)
FIND_BATCH(find_batch_inst_work, inst_work_offset)
FIND_BATCH(find_batch_copy_work, copy_work_offset)
FIND_BATCH(find_batch_mol_work, mol_work_offset)
// An element list entry (a global work index) as batch, instance, element
Elem decode_work(BatchData* batches, uint batch_count, uint w) {
    Elem el;
    el.slot = find_batch_work(batches, batch_count, w);
    uint local = w - batches[el.slot].work_offset;
    uint cnt   = max(batches[el.slot].count, 1u);
    el.inst = local / cnt;
    el.e    = local - el.inst * cnt;
    return el;
}

// The visibility id of an element
uint2 elem_id(BatchData* batches, Elem el) {
    return encode_id(el.slot, uint64_t(el.inst) * uint64_t(batches[el.slot].count) + uint64_t(el.e));
}


// Without clusters of its own: runs of 64 consecutive elements; a tube's stand-in spheres (F_SPL_INDEX) runs of 8
// (a template's few a tiny block each: md_render.c's batch_clusters)
uint implicit_cluster(Batch b) { return b.kind == KIND_SPHERES && (b.flags & F_SPL_INDEX) != 0u ? 8u : 64u; }
uint2 cluster_range(Batch b, uint c) {
    uint cg = gated(b, F_CLUSTERS, c);
    if ((b.flags & F_CLUSTERS) != 0u) {         // less the first: a tail of another batch's offsets
        uint o = b.cluster_offset[0];
        return uint2(b.cluster_offset[cg] - o, b.cluster_offset[cg + 1u] - o);
    }
    uint ic = implicit_cluster(b), beg = c * ic;
    return uint2(beg, min(beg + ic, b.count));
}

// An element in the batch's own space: the visibility test, the state bits and
// the radius factor its style multiplies (spheres: the point radius, capsules:
// the per-capsule scale)
struct LocalElem {
    bool   ok;
    uint   st;
    float3 a;
    float3 b;
    float  factor;
};

// Without `geo` (a refit of the state bits alone) the positions are not read:
// over all elements, that is most of the traffic.
LocalElem element_local(Batch b, uint e, bool geo) {
    LocalElem l;
    l.ok = false; l.st = 0u; l.a = float3(0.0); l.b = float3(0.0); l.factor = 0.0;
    if (!id_visible(b, e)) return l;
    if (b.kind == KIND_SPHERES) {
        uint pi = point_of(b, e, 0u, 1u);
        uint ai = attr_of(b, pi);
        if (!attr_visible(b, ai)) return l;
        l.st = attr_state(b, ai);
        l.factor = point_radius(b, pi);
        if (geo) { l.a = load_pos(b, pi); l.b = l.a; }
        // From the factor, not from a second point_radius: unless the
        // compiler merges the two, that is a second load and, with a table, a
        // second lookup. The GTX 1060's refit at 10M atoms, a table against a
        // float radius: 0.24 ms with the second call (1c494694), 0.04 without
        // (66782714, a build with other differences too)
        l.ok = l.factor * b.s0 + b.s1 > 0.0;
    } else if (b.kind == KIND_CAPSULES) {
        uint2 pp = capsule_pair(b, e);
        uint p0 = pp.x;
        uint p1 = pp.y;
        uint a0 = attr_of(b, p0);
        uint a1 = attr_of(b, p1);
        if (!attr_visible(b, a0) || !attr_visible(b, a1)) return l;
        l.st = st_meet(attr_state(b, a0), attr_state(b, a1));
        l.factor = ((b.flags & F_RADIUS_SCALE) != 0u) ? b.radius_scale[gated(b, F_RADIUS_SCALE, e)] : 1.0;
        if ((b.flags & F_DISPLACED) != 0u) l.factor *= 1.0 + abs(b.cap_offset);    // off its points in any direction
        if (geo) {
            // periodic: the half drawn, from its point to the middle
            l.a = load_pos(b, p0);
            l.b = load_pos(b, p1);
            bool split;
            if (!capsule_images(b, l.a, l.b, split)) return l;
            if (split) {
                float3 m = 0.5 * (l.a + l.b);
                if (b.cap_half == 0u) l.b = m; else l.a = m;
            }
        }
        l.ok = l.factor * capsule_reach(b) > 0.0;
    } else if (b.kind == KIND_TRIANGLES) {
        // the box of its corners (factor 0: no pad)
        Tri  tr = tri_of(b, e, geo);
        if (!tr.ok) return l;
        bool vis;
        l.st = tri_state(b, tr.p, vis);
        if (!vis) { l.st = 0u; return l; }
        if (geo) {
            l.a = min(min(tr.l0, tr.l1), tr.l2);
            l.b = max(max(tr.l0, tr.l1), tr.l2);
        }
        l.ok = true;
    }
    return l;
}

// A spline part's: the box of its curve's hull
LocalElem spline_local(Batch b, uint e, bool geo) {
    LocalElem l;
    l.ok = false; l.st = 0u; l.a = float3(0.0); l.b = float3(0.0); l.factor = 0.0;
    // a and b: the box of the part's curve, batch space; the factor its
    // widest half width and radius (the cluster's pad)
    uint ie = b.index[e];
    uint ai = attr_of(b, ie & SPLINE_POINT);
    if (!attr_visible(b, ai)) return l;
    bool hp = (ie & SPLINE_FIRST) == 0u, hn = (ie & SPLINE_LAST) == 0u;
    if (!hp && !hn) return l;
    l.st = attr_state(b, ai);
    float4 pf = spline_profile_of(b, e);
    float  pr = max(max(pf.z, pf.w), 0.0);
    l.factor = max(max(pf.x, pf.y), 0.0) + pr;
    if (geo) {
        SplineCtl c = spline_controls(b, e, ie);
        // the box of its hull (spline_hull): what the pieces stay in
        SplineHull k = spline_hull(c.p0, c.p1, c.p2, c.p3, c.p4, hp, hn);
        l.a = min(min(k.ca, k.cb), k.m);
        l.b = max(max(k.ca, k.cb), k.m);
        if (hp) { l.a = min(l.a, min(k.l1, k.l2)); l.b = max(l.b, max(k.l1, k.l2)); }
        if (hn) { l.a = min(l.a, min(k.h1, k.h2)); l.b = max(l.b, max(k.h1, k.h2)); }
    }
    l.ok = pr > 0.0;
    return l;
}

// A polygon's: the box of its corners on its plane (factor 1: the pad is
// the radius)
LocalElem poly_local(Batch b, uint e, bool geo) {
    LocalElem l;
    l.ok = false; l.st = 0u; l.a = float3(0.0); l.b = float3(0.0); l.factor = 1.0;
    uint st;
    if (!poly_visible(b, e, st)) return l;
    l.st = st;
    if (geo) {
        PolyPart pp;
        pp.ok = false; pp.planar = false; pp.r = 0.0; pp.h = 0.0;
        pp.n  = poly_n(b);
        [ForceUnroll] for (uint k = 0u; k < POLY_MAX; ++k) {
            pp.q[k] = float3(0.0);
            if (k < pp.n) pp.q[k] = load_pos(b, point_of(b, e, k, pp.n));
        }
        poly_plane(pp);
        l.a = pp.q[0];
        l.b = pp.q[0];
        [ForceUnroll] for (uint k = 1u; k < POLY_MAX; ++k) if (k < pp.n) { l.a = min(l.a, pp.q[k]); l.b = max(l.b, pp.q[k]); }
    }
    l.ok = b.s0 > 0.0;
    return l;
}

// Bounds of each cluster's visible elements, and its state bits. Eight
// threads per cluster, eight clusters per group: a thread takes every eighth
// element (several independent loads in flight), eight adjacent elements
// are one line, and the reduction's barriers serve eight clusters at once.
// (A thread per cluster made each load of a wave touch as many clusters, 1
// KB apart: on Pascal several times the bandwidth's time. A group per
// cluster left a load per thread between six barriers: latency.) Min, max,
// or and sum: the result does not depend on the order. Runs when the
// geometry changed (refit_mode 0), or when only the state bits did
// (refit_mode 1). Batches sharing bounds with an earlier one are skipped.
// Dispatched as refit_groups(clusters).
static const uint RF_LANES = 8u;
uint refit_groups(uint n) { return min((n + 7u) / 8u, 65535u); }

groupshared float4 rf_lo[64];       // xyz: min, w: the largest radius factor
groupshared float4 rf_hi[64];       // xyz: max, w: the longest element (from its point a to b)
groupshared uint2  rf_cs[64];       // state bits, visible elements

void refit_body<let SPL : int>(uint3 gid, uint gi) {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    uint n    = v.total_clusters;
    bool geo  = v.refit_mode == 0u;
    uint lane = gi & (RF_LANES - 1u);
    for (uint base = gid.x * 8u; base < n; base += refit_groups(n) * 8u) {   // uniform over the group
        uint   i     = base + gi / RF_LANES;
        bool   valid = i < n;
        uint   ic    = valid ? i : n - 1u;                 // a cluster to read either way
        uint   slot  = find_batch_cluster(a.batches, v.batch_count, ic);
        Batch  b     = batch_at(a.batches, slot);
        uint   c     = ic - b.cluster_base;
        if ((ATTR_OFFSETS & 1u) != 0u && c >= b.cluster_count && b.cluster_count != 0u) {     // another coordinate set's
            uint s = c / b.cluster_count;
            c -= s * b.cluster_count;
            b = with_set(b, s);
        }
        valid = valid && (b.flags & F_SHARED) == 0u && kind_taken<SPL>(b.kind);
        float3 lo = float3(3.0e38), hi = float3(-3.0e38);
        float  fmax = 0.0, lmax = 0.0;
        uint   count = 0u, st = 0u;
        if (valid) {
            uint2 rng = cluster_range(b, c);
            for (uint e = rng.x + lane; e < rng.y; e += RF_LANES) {
                LocalElem l;
                if (SPL != 0) l = b.kind == KIND_POLYGONS ? poly_local(b, e, geo) : spline_local(b, e, geo);
                else          l = element_local(b, e, geo);
                if (!l.ok) continue;
                st |= l.st;
                if (geo) {
                    lo = min(lo, min(l.a, l.b));
                    hi = max(hi, max(l.a, l.b));
                    // a spline cluster's first and last: the points a subsampled part of it reaches past them (spl_kept)
                    if (SPL != 0 && b.kind == KIND_SPLINES && (e == rng.x || e + 1u == rng.y)) {
                        uint reach = (b.flags & F_SPL_THROUGH) != 0u ? 17u : 9u;
                        bool fwd = e + 1u == rng.y;
                        for (uint side = 0u; side < 2u; ++side) {
                            bool f = side == 0u ? fwd : !fwd;
                            if (side == 1u && !(e == rng.x && e + 1u == rng.y)) break;     // both ends only for a cluster of one
                            uint q = e;
                            for (uint k = 0u; k < reach; ++k) {
                                uint iq = b.index[q];
                                if ((iq & (f ? SPLINE_LAST : SPLINE_FIRST)) != 0u) break;     // its spline's end
                                q = f ? q + 1u : q - 1u;
                                float3 pq = spline_ctl_pos(b, b.index[q] & SPLINE_POINT, 0.0);
                                lo = min(lo, pq);
                                hi = max(hi, pq);
                            }
                        }
                    }
                    fmax = max(fmax, l.factor);
                    lmax = max(lmax, length(l.b - l.a));
                    count += 1u;
                }
            }
        }
        rf_lo[gi] = float4(lo, fmax);
        rf_hi[gi] = float4(hi, lmax);
        rf_cs[gi] = uint2(st, count);
        GroupMemoryBarrierWithGroupSync();
        for (uint off = RF_LANES / 2u; off > 0u; off >>= 1u) {
            if (lane < off) {
                float4 l0 = rf_lo[gi], l1 = rf_lo[gi + off];
                float4 h0 = rf_hi[gi], h1 = rf_hi[gi + off];
                uint2  c0 = rf_cs[gi], c1 = rf_cs[gi + off];
                rf_lo[gi] = float4(min(l0.xyz, l1.xyz), max(l0.w, l1.w));
                rf_hi[gi] = float4(max(h0.xyz, h1.xyz), max(h0.w, h1.w));
                rf_cs[gi] = uint2(c0.x | c1.x, c0.y + c1.y);
            }
            GroupMemoryBarrierWithGroupSync();
        }
        if (valid && lane == 0u) {
            b.cstate[2u * c] = rf_cs[gi].x;
            if (geo) {
                // The count goes in an integer, not in a float's bits: as a float
                // it is a denormal, which fast math may flush to zero
                b.cstate[2u * c + 1u] = rf_cs[gi].y;
                b.bounds[2u * c + 0u] = rf_lo[gi];
                b.bounds[2u * c + 1u] = rf_hi[gi];
            }
        }
        GroupMemoryBarrierWithGroupSync();                  // the arrays are free for the next eight
    }
}

[shader("compute")]
[numthreads(64, 1, 1)]
void refit(uint3 gid : SV_GroupID, uint gi : SV_GroupIndex) { refit_body<0>(gid, gi); }

[shader("compute")]
[numthreads(64, 1, 1)]
void refit_heavy(uint3 gid : SV_GroupID, uint gi : SV_GroupIndex) { refit_body<1>(gid, gi); }

// The bounding sphere of cluster c of instance inst, in view space, padded by
// the batch's style (scaled with the instance)
struct ClusterSphere {
    float3 c;
    float  r;
    float  pad;                 // of r: the style's (scaled with the instance)
    float  len;                 // its longest element's length, from its point a to b (scaled with the instance)
    uint   count;               // visible elements
    Mat    T;                   // the instance's transform, and the box in the batch's space, padded (box_bounds)
    float3 blo;
    float3 bhi;
};

ClusterSphere cluster_sphere(ViewData v, Batch b, uint inst, uint c) {
    b = with_inst_set(b, inst);
    return box_sphere(v, b, inst, b.bounds[2u * c + 0u], b.bounds[2u * c + 1u], b.cstate[2u * c + 1u]);
}

// The sphere of a box of the batch's (a cluster's bounds, or a root's: lo xyz min, w the largest radius factor; hi xyz
// max, w the longest element) as instance inst places it
ClusterSphere box_sphere(ViewData v, Batch b, uint inst, float4 lo, float4 hi, uint count) {
    return box_sphere_t(v, b, inst_transform(b, inst), lo, hi, count);
}

// ... as transform T places it
ClusterSphere box_sphere_t(ViewData v, Batch b, Mat T, float4 lo, float4 hi, uint count) {
    ClusterSphere cs;
    cs.count = count;
    float s  = length(T.c0.xyz);
    float3 ctr = 0.5 * (lo.xyz + hi.xyz);
    float3 ext = 0.5 * (hi.xyz - lo.xyz);
    float pad = elem_pad(b, lo.w);
    cs.c   = mulp(M(v, view), mulp(T, ctr));
    if (b.kind == KIND_CAPSULES && (b.flags & F_RADIUS_PX) != 0u) {
        // in pixels: as wide as a pixel is where the sphere is deepest (w at
        // its centre and along w's gradient), the pad's own reach included
        float gw = length(float3(v.proj0.w, v.proj1.w, v.proj2.w));
        float pw = pixel_size(v, 1.0) * b.cap_px * lo.w;            // the pad per unit w, batch space
        float wm = w_clip(v, cs.c) + length(ext) * s * gw;
        pad = max(wm, 0.0) / max(1.0 - pw * s * gw, 0.5) * pw;
    }
    cs.r   = (length(ext) + max(pad, 0.0)) * s;
    cs.pad = max(pad, 0.0) * s;
    cs.len = hi.w * s;
    cs.T   = T;
    cs.blo = lo.xyz - max(pad, 0.0);
    cs.bhi = hi.xyz + max(pad, 0.0);
    return cs;
}

// A cluster's rectangle and nearest depth from its box's eight corners: for
// the pyramid, far tighter than its sphere's where it is long (a sphere about
// a row of atoms reaches half its length nearer than any of them)
Bounds box_bounds(ViewData v, ClusterSphere cs) {
    Bounds bd;
    bd.outside   = false;
    bd.near_clip = false;
    bd.pmin      = float2(0.0);
    bd.pmax      = v.viewport.xy;
    bd.dnear     = 1.0;
    Mat V = M(v, view), P = M(v, proj_cur);
    float2 nlo = float2(3.0e38), nhi = float2(-3.0e38);
    float  dn = -3.0e38, zlo = 3.0e38, zhi = -3.0e38;
    [ForceUnroll] for (uint k = 0u; k < 8u; ++k) {
        float3 q = float3((k & 1u) != 0u ? cs.bhi.x : cs.blo.x, (k & 2u) != 0u ? cs.bhi.y : cs.blo.y, (k & 4u) != 0u ? cs.bhi.z : cs.blo.z);
        float3 p = mulp(V, mulp(cs.T, q));
        zlo = min(zlo, p.z);
        zhi = max(zhi, p.z);
        float4 c = mul4(P, float4(p, 1.0));
        float2 n = c.xy / c.w;
        nlo = min(nlo, n);
        nhi = max(nhi, n);
        dn  = max(dn, c.z / c.w);
    }
    if (zlo > v.near_z) { bd.outside = true; return bd; }
    if (zhi > v.near_z) { bd.near_clip = true; return bd; }
    float2 wh = v.viewport.xy;
    bd.pmin  = float2((nlo.x * 0.5 + 0.5) * wh.x, (0.5 - nhi.y * 0.5) * wh.y) - 1.0;
    bd.pmax  = float2((nhi.x * 0.5 + 0.5) * wh.x, (0.5 - nlo.y * 0.5) * wh.y) + 1.0;
    bd.dnear = dn;
    if (bd.pmax.x <= 0.0 || bd.pmax.y <= 0.0 || bd.pmin.x >= wh.x || bd.pmin.y >= wh.y || bd.dnear < 0.0) bd.outside = true;
    return bd;
}

// A cluster whose every element the compute raster draws: no wider than
// small_px where it is nearest (its longest, its widest pad), of a kind and
// style the compute raster draws (spheres; capsules neither dashed nor
// shaped; opaque), wholly in front of the near plane. Its blocks of 64 go
// to raster_clusters whole, which tests their elements itself: they take no
// element list. (The element cull's rule is each element's exact rectangle;
// this one is coarser, and either raster draws the same pixels.)
bool cluster_small(ViewData v, Batch b, ClusterSphere cs, Bounds bd) {
    if (v.compute_raster == 0u || bd.near_clip || bd.outside) return false;
    if (b.kind != KIND_SPHERES && b.kind != KIND_CAPSULES) return false;
    if (b.opacity < 1.0 || (b.flags & (F_DASHED | F_SHAPED)) != 0u) return false;
    float gw = length(float3(v.proj0.w, v.proj1.w, v.proj2.w));
    float w  = w_clip(v, cs.c) - cs.r * gw;
    if (w <= 0.0) return false;
    return (cs.len + 2.0 * cs.pad) / pixel_size(v, w) <= v.small_px;
}

// An error's pixels at the nearest point of its sphere (md_mesh_lod.cpp's error_px): by the distance to the eye, not the
// depth, so that a turn of the camera alone changes no level
float lod_error_px(ViewData v, Mat T, float k, float4 s, float err) {
    float gw = length(float3(v.proj0.w, v.proj1.w, v.proj2.w));         // 1, and 0 orthographic
    float d  = length(mulp(M(v, view), mulp(T, s.xyz))) - s.w * k;
    return err * k / pixel_size(v, max(gw * d, 0.0) + v.proj3.w + 1.0e-6);
}

// Whether cluster c of a mesh of levels of detail is of this view's cut (md_mesh_lod.h): its own error within
// tri_lod_px, what would replace it not. The clusters of a group and those it was simplified to have the same sphere
// and error to the bit, on either side of the test: no crack, no overlap.
bool lod_in_cut(ViewData v, Batch b, uint inst, uint c) {
    float px = b.p->tri_lod_px;
    if (px == 0.0) return true;
    float4 fine = b.p->tri_lod[3u * c], coarse = b.p->tri_lod[3u * c + 1u];
    float2 err  = b.p->tri_lod[3u * c + 2u].xy;
    Mat    T    = inst_transform(b, inst);
    float  k    = max(length(T.c0.xyz), max(length(T.c1.xyz), length(T.c2.xyz)));
    return lod_error_px(v, T, k, fine, err.x) <= px && lod_error_px(v, T, k, coarse, err.y) > px;
}

uint cluster_blocks(uint2 rng) { return (rng.y - rng.x + 63u) / 64u; }

// A meshlet the compute raster draws (raster_meshlets): opaque, wholly in front of the near plane, its box no more
// than msh_px pixels across on the screen (and 64 at most: the kernel's edge functions are 32-bit integers of
// 1/256 pixel over a triangle, which that keeps within 2^29)
bool meshlet_small(ViewData v, Batch b, Bounds bd) {
    if (v.compute_raster == 0u || !(v.msh_px > 0.0) || bd.near_clip || bd.outside || b.opacity < 1.0) return false;
    float ext = max(bd.pmax.x - bd.pmin.x, bd.pmax.y - bd.pmin.y) - 2.0;      // without the pad
    return ext <= min(v.msh_px, 64.0);
}

// A cluster no element of which is tested for occlusion: none wider than
// occl_min_px where it is nearest (cluster_small's measure). Its elements
// are visible to any test against the pyramid, so a retest of a block of it
// that phase 1 drew whole tells nothing (cull_clusters, mode 5).
bool cluster_untested(ViewData v, ClusterSphere cs, Bounds bd) {
    if (bd.near_clip || bd.outside) return false;
    float gw = length(float3(v.proj0.w, v.proj1.w, v.proj2.w));
    float w  = w_clip(v, cs.c) - cs.r * gw;
    if (w <= 0.0) return false;
    return (cs.len + 2.0 * cs.pad) / pixel_size(v, w) <= v.occl_min_px;
}

// Every element of a set entry's block (cnt of them) in the set: phase 1 drew them all
bool set_block_whole(uint4 a0, uint4 a1, uint cnt, uint keep) {
    for (uint q = 0u; q < 8u; ++q) {
        uint4 a  = q < 4u ? a0 : a1;
        uint  r  = q & 3u;
        uint  wd = r == 0u ? a.x : r == 1u ? a.y : r == 2u ? a.z : a.w;
        for (uint j = 0u; j < 8u; ++j) if (q * 8u + j < cnt && ((wd >> (j * 4u)) & 15u) >= keep) return false;
    }
    return true;
}

// The roots: an instanced batch's instances culled whole before their clusters. A root is a batch's set's clusters'
// bounds' union (refit_roots, a group each); its instances' fates (cull_roots, mode 1 the frustum, mode 2 also phase
// 1's pyramid) are read by the cluster cull over all clusters (modes 1 without occlusion, and 2): a cluster of an
// instance outside or occluded is so without its own tests (a root's box holds its clusters' boxes, padded by the
// largest pad; a box occluded, any box within it is). Its age and counts as its own tests would give them, but for
// one of an occluded instance that is itself outside: occluded (in the set a few rasters longer, mode 5's frustum
// test dropping it).
static const uint FATE_SHOWN = 0u, FATE_OUTSIDE = 1u, FATE_OCCLUDED = 2u;
groupshared float4 rr_lo[64];
groupshared float4 rr_hi[64];
groupshared uint2  rr_n[64];        // refit_roots: visible elements, clusters with any; cull_roots: the prefix
groupshared uint   rr_base;

// The hierarchical culls' (cull_copies, cull_roots) items culled whole, a copy or an instance, their elements
// counted: hidden all but its visible ones (nv.x); when it was out of the set (counted) those outside or occluded, and
// its clusters with any visible (nv.y) occluded
struct Culled { uint hid, out, occ, clo; };
Culled culled_none() { Culled c; c.hid = 0u; c.out = 0u; c.occ = 0u; c.clo = 0u; return c; }
Culled culled_whole(uint all, uint2 nv, uint fate, bool counted) {
    Culled c;
    c.hid = all - min(nv.x, all);
    c.out = counted && fate == FATE_OUTSIDE ? nv.x : 0u;
    c.occ = counted && fate == FATE_OCCLUDED ? nv.x : 0u;
    c.clo = counted && fate == FATE_OCCLUDED ? nv.y : 0u;
    return c;
}
void culled_add(Lists L, Culled c) {
    wave_add(L.counters + C_HIDDEN, c.hid);
    wave_add(L.counters + C_OUTSIDE, c.out);
    wave_add(L.counters + C_OCCLUDED, c.occ);
    wave_add(L.counters + C_CL_OCC, c.clo);
}

// Their records of what the group's items hold to test next (cc each: instances, clusters): an inclusive prefix over
// the group's 64 lanes (rr_n), returned, and a record (first item i0, first of 64 entries, the group's total) per 64
// entries at counter's (records, at most cap). Every lane of the group, uniform.
uint records_emit(uint gi, uint cc, uint i0, uint* counter, uint4* rec, uint cap) {
    rr_n[gi].x = cc;
    GroupMemoryBarrierWithGroupSync();
    for (uint off = 1u; off < 64u; off <<= 1u) {
        uint add = gi >= off ? rr_n[gi - off].x : 0u;
        GroupMemoryBarrierWithGroupSync();
        rr_n[gi].x += add;
        GroupMemoryBarrierWithGroupSync();
    }
    uint pre = rr_n[gi].x, total = rr_n[63].x;
    uint nrec = (total + 63u) / 64u;
    if (gi == 0u) rr_base = nrec > 0u ? ((Atomic<uint>*)counter)->add(nrec) : 0u;
    GroupMemoryBarrierWithGroupSync();
    uint base = rr_base;
    for (uint q = gi; q < nrec; q += 64u) if (base + q < cap) rec[base + q] = uint4(i0, q * 64u, total, 0u);
    GroupMemoryBarrierWithGroupSync();
    return pre;
}


// root_mem's parts (md_render.c, upload_tables)
uint*  root_pre(ViewData v)   { return v.root_mem + v.inst_words; }                    // cull_roots' slots' prefixes
uint*  root_inst(ViewData v)  { return v.root_mem + v.inst_words + v.slot_cap; }       // ... their instances
uint4* root_rec(ViewData v)   { return (uint4*)(v.root_mem + v.inst_words + 2u * v.slot_cap); }
uint   copy_words(ViewData v) { return (v.total_copy_work + 4u) & ~3u; }
uint*  copy_word(ViewData v)  { return v.root_mem + v.copy_off; }                      // per copy: fate, age
uint*  copy_pre(ViewData v)   { return v.root_mem + v.copy_off + copy_words(v); }
uint4* copy_rec(ViewData v)   { return (uint4*)(v.root_mem + v.copy_off + 2u * copy_words(v)); }

// Floats ordered as uints (for atomic max): of_ord(ord(x)) == x
uint  ord_f(float x) { uint u = asuint(x); return (u & 0x80000000u) != 0u ? ~u : u | 0x80000000u; }
float of_ord(uint u) { return asfloat((u & 0x80000000u) != 0u ? u & 0x7FFFFFFFu : ~u); }

// Copy c of a batch: its transform (the instances' transforms are of its space)
Mat copy_xf(Batch b, uint c) {
    uint m = b.p->copy_mode;
    if (m == COPY_COPIES)     return load_transform(b.p->copies, c);
    if (m == COPY_TRANSFORMS) return load_transform(b.p->transforms, c);
    return mat_of(float4(1, 0, 0, 0), float4(0, 1, 0, 0), float4(0, 0, 1, 0), float4(0, 0, 0, 1));
}

// A batch's instances' bound in a copy's space (instance m of each copy, its root as its transform places it): a
// group 64 instances of one batch's (mol_work_offset a multiple of 64), their union, then the batch's by atomics.
// bbox: max of ord(-lo.xyz), ord(lo.w), ord(hi.xyz), ord(hi.w); sums of visible elements and clusters with any.
// Zeroed before (empty: no clusters with any). Its w's scaled by the instance's scale (rigid or uniformly scaled).
[shader("compute")]
[numthreads(64, 1, 1)]
void bound_copies(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    uint n = v.total_mol_work;
    for (uint i0 = group_start(tid, gi); i0 < n; i0 += grid_threads(n)) {      // uniform over the group
        uint  slot = find_batch_mol_work(a.batches, v.batch_count, i0);
        Batch b    = batch_at(a.batches, slot);
        uint  m    = i0 + gi - b.p->mol_work_offset;
        bool  grp  = b.p->copy_mode == COPY_GROUPS;     // the group's own bound (a group of the work its 64)
        float4 lo = float4(3.0e38, 3.0e38, 3.0e38, 0.0), hi = float4(-3.0e38, -3.0e38, -3.0e38, 0.0);
        uint2  nv = uint2(0u, 0u);
        if (b.p->bbox != nullptr && m < (grp ? b.p->instance_count : b.p->mols_per_copy)) {
            if (grp) m = ig_order(v)[i0 + gi];          // the group's place m: its instance in the grid's order
            Batch bs = b.p->copy_mode == COPY_TRANSFORMS ? b : with_inst_set(b, m);
            float4 l = root_lo(bs), h = root_hi(bs);
            if (l.x <= h.x) {
                nv = root_n(bs);
                // its own transform (none where the batch's transforms are its copies)
                Mat T = b.p->copy_mode == COPY_TRANSFORMS ? mat_of(float4(1, 0, 0, 0), float4(0, 1, 0, 0), float4(0, 0, 1, 0), float4(0, 0, 0, 1))
                                                          : load_transform(b.p->transforms, m);
                float sc = length(T.c0.xyz);
                [ForceUnroll] for (uint k = 0u; k < 8u; ++k) {
                    float3 q = mulp(T, float3((k & 1u) != 0u ? h.x : l.x, (k & 2u) != 0u ? h.y : l.y, (k & 4u) != 0u ? h.z : l.z));
                    lo.xyz = min(lo.xyz, q);
                    hi.xyz = max(hi.xyz, q);
                }
                lo.w = l.w * sc;
                hi.w = h.w * sc;
            }
        }
        rr_lo[gi] = lo;
        rr_hi[gi] = hi;
        rr_n[gi]  = nv;
        GroupMemoryBarrierWithGroupSync();
        for (uint off = 32u; off > 0u; off >>= 1u) {
            if (gi < off) {
                float4 l1 = rr_lo[gi + off], h1 = rr_hi[gi + off];
                rr_lo[gi] = float4(min(rr_lo[gi].xyz, l1.xyz), max(rr_lo[gi].w, l1.w));
                rr_hi[gi] = float4(max(rr_hi[gi].xyz, h1.xyz), max(rr_hi[gi].w, h1.w));
                rr_n[gi] += rr_n[gi + off];
            }
            GroupMemoryBarrierWithGroupSync();
        }
        if (gi == 0u && b.p->bbox != nullptr && rr_n[0].y > 0u) {
            uint* bb = b.p->bbox + (grp ? 16u * ((i0 - b.p->mol_work_offset) / 64u) : 0u);
            float4 l = rr_lo[0], h = rr_hi[0];
            InterlockedMax(bb[0], ord_f(-l.x)); InterlockedMax(bb[1], ord_f(-l.y)); InterlockedMax(bb[2], ord_f(-l.z));
            InterlockedMax(bb[3], ord_f(l.w));
            InterlockedMax(bb[4], ord_f(h.x)); InterlockedMax(bb[5], ord_f(h.y)); InterlockedMax(bb[6], ord_f(h.z));
            InterlockedMax(bb[7], ord_f(h.w));
            InterlockedAdd(bb[8], rr_n[0].x);
            InterlockedAdd(bb[9], rr_n[0].y);
        }
        GroupMemoryBarrierWithGroupSync();
    }
}

// The copies' cull, a thread a copy (one of a batch without copies), phase 2: against the frustum and phase 1's
// pyramid by its batch's instances' bound (bound_copies), and the copies' visible set, as the instances' (cull_roots):
// a copy's age bounds how long its instances' clusters stay in the cluster set (mode 5), and the instances of those
// seen alone are tested (cull_roots, from records: a group's 64 copies' instances, 64 items a record). A culled copy's
// elements are counted here: hidden always, outside or occluded when it was out of the set.
[shader("compute")]
[numthreads(64, 1, 1)]
void cull_copies(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    uint n = v.total_copy_work;
    Lists L = lists_at(a.lists);
    uint*  words = copy_word(v);
    uint*  pre   = copy_pre(v);
    uint4* rec   = copy_rec(v);
    for (uint i0 = group_start(tid, gi); i0 < n; i0 += grid_threads(n)) {      // uniform over the group
        uint i = i0 + gi;
        bool valid = i < n;
        uint cc = 0u;
        Culled cu = culled_none();
        if (valid) {
            uint  slot = find_batch_copy_work(a.batches, v.batch_count, i);
            Batch b    = batch_at(a.batches, slot);
            uint  c    = i - b.p->copy_work_offset;
            bool  grp  = b.p->copy_mode == COPY_GROUPS;
            uint* bb   = b.p->bbox + (grp ? 16u * c : 0u);
            uint  nm   = grp ? min(b.p->mols_per_copy, b.p->instance_count - c * b.p->mols_per_copy) : b.p->mols_per_copy;   // its instances
            uint2 nv   = uint2(bb[8], bb[9]);
            uint fate  = FATE_OUTSIDE;
            bool agg   = false;             // drawn as its aggregate (agg_stats), under agg_px pixels across
            if (nv.y > 0u) {
                float4 lo = float4(-of_ord(bb[0]), -of_ord(bb[1]), -of_ord(bb[2]), of_ord(bb[3]));
                float4 hi = float4(of_ord(bb[4]), of_ord(bb[5]), of_ord(bb[6]), of_ord(bb[7]));
                ClusterSphere cs = box_sphere_t(v, b, copy_xf(b, c), lo, hi, 1u);
                Bounds bd = box_bounds(v, cs);
                fate = bd.outside ? FATE_OUTSIDE : (!bd.near_clip && hiz_occluded(v, MD_ARGS.hiz, bd)) ? FATE_OCCLUDED : FATE_SHOWN;
                if (grp && b.p->agg_data != nullptr) {
                    // across, where it is nearest; a group drawn so last raster stays so up to a quarter more
                    // (no flicker at the threshold)
                    uint*  bits = agg_bits(b.p->agg_data, b.p->copy_items);
                    bool   was  = (bits[c >> 5] & (1u << (c & 31u))) != 0u;
                    float  gw   = length(float3(v.proj0.w, v.proj1.w, v.proj2.w));
                    float  wn   = w_clip(v, cs.c) - cs.r * gw;
                    float  px   = wn > 0.0 ? 2.0 * cs.r / pixel_size(v, wn) : 3.0e38;
                    bool   now  = fate == FATE_OUTSIDE || b.p->agg_lead != 0u ? was : !bd.near_clip && px <= b.p->agg_px * (was ? 1.25 : 1.0);
                    bool   field_far = true;        // (the field's: its molecules past its band)
                    {   // PROTOTYPE (field): by its resolution instead, whatever the group's extent: a voxel there under
                        // FIELD_PX pixels across (its header's word 14, a float; 0 the groups' threshold)
                        uint* F = lists_at(a.lists).field;
                        if (F != nullptr && F[7] != 0u && F[14] != 0u && fate != FATE_OUTSIDE) {
                            // in it once its farthest point is in the band (where it weighs nothing yet), its molecules
                            // hidden whole once its nearest is past it (where the band has dropped them): every change
                            // where it is not seen
                            // (by its class's h_c: its own distance, field_band's)
                            float hc = asfloat(F[28u + field_class(a.batches, b)]);
                            float vs = length(mulv(M(v, view), float3(1.0, 0.0, 0.0)));
                            float wc = w_clip(v, cs.c), rw = cs.r * gw;
                            float vf = wc + rw > 0.0 ? hc * vs / pixel_size(v, wc + rw) : 3.0e38;
                            float vn = wc - rw > 0.0 ? hc * vs / pixel_size(v, wc - rw) : 3.0e38;
                            float bf = max(asfloat(F[15]), 1.0001);
                            if (b.p->agg_lead == 0u) now = !bd.near_clip && vf <= bf * asfloat(F[14]) * (was ? 1.25 : 1.0);
                            field_far = vn <= asfloat(F[14]);       // (a follower's by its own bounds: they are thinned by theirs)
                        }
                    }
                    if (now != was) {        // (a follower's: its lead's decision, as it was, lead's or not this raster)
                        if (now) InterlockedOr(bits[c >> 5], 1u << (c & 31u));
                        else     InterlockedAnd(bits[c >> 5], ~(1u << (c & 31u)));
                        // PROTOTYPE (field): its instances into the field or out of it (agg_stats, mode 7)
                        uint* F = lists_at(a.lists).field;
                        if (F != nullptr && F[7] != 0u) {
                            uint* ch = field_chg(F);
                            uint  k;
                            InterlockedAdd(ch[0], 1u, k);
                            if (k < F[13]) { ch[2u + 2u * k] = slot; ch[3u + 2u * k] = c | (now ? 0u : 0x80000000u); }
                        }
                    }
                    // hidden only once it was before too: its splat is made before this cull (from the bits as
                    // they were, for the pyramid), so a group turning into one draws its instances a raster more
                    // and one turning back its splat: they overlap a raster, never a hole
                    agg = now && was && field_far && fate != FATE_OUTSIDE;
                }
            }
            uint w    = words[i];
            uint age  = (w >> 4) & 15u;
            uint nage = fate == FATE_SHOWN && !agg ? 0u : fate == FATE_OCCLUDED ? min(age + 1u, 15u) : 15u;
            words[i] = (agg ? FATE_OUTSIDE : fate) | (nage << 4);    // an aggregate's instances: out of the set
            if (fate == FATE_SHOWN && !agg) {
                cc = nm;
            } else if (agg) {
                uint all = b.count * nm;                    // its elements stand behind its aggregate: hidden
                bool counted = age >= v.vis_keep;           // (those phase 1 drew from the set not counted again)
                cu.hid = all - min(nv.x, all) + (counted ? min(nv.x, all) : 0u);
            } else {
                // its elements; out of the set (counted): none of its clusters phase 1's
                cu = culled_whole(b.count * nm, nv, fate, age >= v.vis_keep);
            }
        }
        culled_add(L, cu);
        // the group's instances to test: the seen copies' instance counts, their prefix and records
        uint pr = records_emit(gi, cc, i0, L.counters + C_COPYREC, rec, v.copy_rec_cap);
        if (valid) pre[i] = pr;
    }
}

// ---- Aggregates: a grouped batch (COPY_GROUPS) with agg_px draws each group under agg_px pixels across as one
// Gaussian of its instances' statistics in place of them (cull_copies decides; hysteresis by its bit), splatted into a
// layer of its own (splat). agg_data, in words, G groups: per group its centre and bound (float4) [G], its shape
// (float4, ell_*) [G], its colour (RGBA8; a: its opacity) [G]; then the groups drawn as aggregates, bits [G / 32].
// Made with the groups' bounds (agg_stats, with bound_copies), and anew when the colours change. The colour is the
// mean of four of each instance's points' (rgb as squares), darkened as its spheres' caps shade; the shape the
// instances' covariance (their centres' and each one's box's); the opacity the share of its footprint they cover.
uint   agg_wb(uint G)                    { return (9u * G + 3u) & ~3u; }
float4* agg_pos(uint* d, uint G)         { return (float4*)d; }
float4* agg_shape(uint* d, uint G)       { return (float4*)(d + 4u * G); }
uint*  agg_color(uint* d, uint G)        { return d + 8u * G; }
uint*  agg_bits(uint* d, uint G)         { return d + agg_wb(G); }
// The groups' hierarchy, for the far's splats (splat, mode 1): nodes of 8, 64, 512 consecutive groups (the instances'
// grid's Morton order: near in space), levels 1..AGG_LEVELS, each node 6 float4 (agg_stats, modes 2..4: of its 8
// children, the groups' or the level below's): its centre (the batch's space) and optical mass (tau0 sigma_a sigma_b:
// the optical depth's integral over 2 pi, which adds; its moments' weight); its second moment's xx, yy, zz and bound
// (from the centre: its children's farthest reach); xy, xz, yz and roughness; colour (linear); its normals' tensor
// (the mean of n n^T: no sign to agree, its principal axis the mean normal, the rest of its trace their spread) xx,
// yy, zz, xy; xz, yz. Mass 0: none.
static const uint AGG_LEVELS = 3u;
uint   agg_level_n(uint G, uint l)       { return (G + (1u << (3u * l)) - 1u) >> (3u * l); }
float4* agg_node(uint* d, uint G, uint l, uint k) {
    uint o = (agg_wb(G) + (G + 31u) / 32u + 3u) & ~3u;
    for (uint j = 1u; j < l; ++j) o += 24u * agg_level_n(G, j);
    return (float4*)(d + o) + 6u * k;
}
// A group's own: its mass, centre, second moment (batch space), colour (linear), roughness
struct AggMoments { float m; float3 c; float3 dg; float3 od; float3 lin; float rough; float r; float3 ndg; float3 nod; };
AggMoments agg_group_moments(uint* d, uint G, uint c) {
    AggMoments o;
    float4 pm = agg_pos(d, G)[c];
    float4 sm = agg_shape(d, G)[c];
    uint   cm = agg_color(d, G)[c];
    o.c = pm.xyz; o.r = pm.w;
    o.m = 0.0; o.dg = float3(0.0); o.od = float3(0.0); o.lin = float3(0.0); o.rough = 0.0; o.ndg = float3(0.0); o.nod = float3(0.0);
    if (!(pm.w > 0.0)) return o;
    float3 c0, c1, c2, sa;
    ell_axes_b(sm, pm.w, c0, c1, c2, sa);
    float3 v2 = sa * sa * 0.2;                          // sigma^2: a^2 / 5
    float  s1 = sa.x <= sa.y && sa.x <= sa.z ? sa.y * sa.z : sa.y <= sa.z ? sa.x * sa.z : sa.x * sa.y;
    o.m  = 16.0 * float(cm >> 24) / 255.0 * s1 * 0.2;   // tau0 sigma_a sigma_b
    o.dg = v2.x * c0 * c0 + v2.y * c1 * c1 + v2.z * c2 * c2;
    o.od = v2.x * c0.xxy * c0.yzz + v2.y * c1.xxy * c1.yzz + v2.z * c2.xxy * c2.yzz;
    o.lin = srgb_to_linear(float3(float(cm & 0xFFu), float((cm >> 8) & 0xFFu), float((cm >> 16) & 0xFFu)) / 255.0);
    o.rough = ell_rough(sm);
    float3 nn = sa.x <= sa.y && sa.x <= sa.z ? c0 : sa.y <= sa.z ? c1 : c2;     // the thin axis
    o.ndg = nn * nn;
    o.nod = nn.xxy * nn.yzz;
    return o;
}
AggMoments agg_node_moments(uint* d, uint G, uint l, uint k) {
    AggMoments o;
    float4* r = agg_node(d, G, l, k);
    float4 r0 = r[0], r1 = r[1], r2 = r[2], r3 = r[3], r4 = r[4], r5 = r[5];
    o.c = r0.xyz; o.m = r0.w; o.dg = r1.xyz; o.r = r1.w; o.od = r2.xyz; o.rough = r2.w; o.lin = r3.xyz;
    o.ndg = r4.xyz; o.nod = float3(r4.w, r5.xy);
    return o;
}

// Of a symmetric 3x3 (xx, yy, zz; xy, xz, yz): its eigenvalues and eigenvectors (columns), cyclic Jacobi
void sym3_eigen(float3 dg, float3 od, out float3 l, out float3 e0, out float3 e1, out float3 e2) {
    float a[3][3];
    a[0][0] = dg.x; a[1][1] = dg.y; a[2][2] = dg.z;
    a[0][1] = a[1][0] = od.x; a[0][2] = a[2][0] = od.y; a[1][2] = a[2][1] = od.z;
    float q[3][3];
    [ForceUnroll] for (int i = 0; i < 3; ++i) [ForceUnroll] for (int j = 0; j < 3; ++j) q[i][j] = i == j ? 1.0 : 0.0;
    for (int sweep = 0; sweep < 10; ++sweep) {
        [ForceUnroll] for (int pq = 0; pq < 3; ++pq) {
            int p = pq == 2 ? 1 : 0, r = pq == 0 ? 1 : 2;
            float apq = a[p][r];
            if (abs(apq) < 1e-30) continue;
            float th = 0.5 * (a[r][r] - a[p][p]) / apq;
            float t  = sign(th) / (abs(th) + sqrt(th * th + 1.0));
            if (th == 0.0) t = 1.0;
            float c = 1.0 / sqrt(t * t + 1.0), sn = t * c;
            [ForceUnroll] for (int k = 0; k < 3; ++k) {        // a = J^T a J
                float akp = a[k][p], akr = a[k][r];
                a[k][p] = c * akp - sn * akr;
                a[k][r] = sn * akp + c * akr;
            }
            [ForceUnroll] for (int k = 0; k < 3; ++k) {
                float apk = a[p][k], ark = a[r][k];
                a[p][k] = c * apk - sn * ark;
                a[r][k] = sn * apk + c * ark;
            }
            [ForceUnroll] for (int k = 0; k < 3; ++k) {        // q = q J
                float qkp = q[k][p], qkr = q[k][r];
                q[k][p] = c * qkp - sn * qkr;
                q[k][r] = sn * qkp + c * qkr;
            }
        }
    }
    l  = float3(a[0][0], a[1][1], a[2][2]);
    e0 = float3(q[0][0], q[1][0], q[2][0]);
    e1 = float3(q[0][1], q[1][1], q[2][1]);
    e2 = float3(q[0][2], q[1][2], q[2][2]);
}

// A rotation's columns (right-handed) as a unit quaternion's x, y, z (w >= 0)
float3 quat_xyz(float3 c0, float3 c1, float3 c2) {
    float tr = c0.x + c1.y + c2.z;
    float4 q;
    if (tr > 0.0) {
        float s = sqrt(tr + 1.0) * 2.0;
        q = float4((c1.z - c2.y) / s, (c2.x - c0.z) / s, (c0.y - c1.x) / s, 0.25 * s);
    } else if (c0.x > c1.y && c0.x > c2.z) {
        float s = sqrt(1.0 + c0.x - c1.y - c2.z) * 2.0;
        q = float4(0.25 * s, (c1.x + c0.y) / s, (c2.x + c0.z) / s, (c1.z - c2.y) / s);
    } else if (c1.y > c2.z) {
        float s = sqrt(1.0 + c1.y - c0.x - c2.z) * 2.0;
        q = float4((c1.x + c0.y) / s, 0.25 * s, (c2.y + c1.z) / s, (c2.x - c0.z) / s);
    } else {
        float s = sqrt(1.0 + c2.z - c0.x - c1.y) * 2.0;
        q = float4((c2.x + c0.z) / s, (c2.y + c1.z) / s, 0.25 * s, (c0.y - c1.x) / s);
    }
    q = normalize(q);
    return q.w < 0.0 ? -q.xyz : q.xyz;
}

// Element e's point whose attribute colours it (agg_stats' samples)
uint agg_point(Batch b, uint e) {
    return b.kind == KIND_CAPSULES ? capsule_pair(b, e).x : point_of(b, e, 0u, 1u);
}

groupshared float4 ag_a[64];        // sums: centre less the reference, count
groupshared float4 ag_b[64];        // xx, yy, zz
groupshared float4 ag_c[64];        // xy, xz, yz
groupshared float4 ag_d[64];        // colour: rgb squared, alpha; its samples
groupshared float3 ag_ref;
groupshared float4 ag_n;           // the thin axis (xyz), the Gaussian's footprint 2 pi sigma_a sigma_b (w)

// mode 1: a group each (gid): its aggregate (centre, bound, shape, colour, opacity)
// mode 2..4: the hierarchy's level mode - 1 (agg_node), a thread a node (at its first group's work): its children's
//            moments merged (the mass the weight; their centres' spread in the second moment), its bound their reach
[shader("compute")]
[numthreads(64, 1, 1)]
void agg_stats(uint3 tid : SV_DispatchThreadID, uint3 gid : SV_GroupID, uint gi : SV_GroupIndex) {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    uint n = v.total_copy_work;
    if (a.mode == 5u) {             // PROTOTYPE (field): its grid over the leads' instances' centres, a thread
        uint* F = lists_at(a.lists).field;
        if (tid.x != 0u || F == nullptr) return;
        float3 lo = float3(3.0e38), hi = float3(-3.0e38);
        float  pad = 0.0;
        for (uint slot = 0u; slot < v.batch_count; ++slot) {
            Batch b = batch_at(a.batches, slot);
            if (!agg_lead_batch(b)) continue;
            uint* gb = ig_bounds(v) + 8u * slot;
            lo = min(lo, float3(-of_ord(gb[0]), -of_ord(gb[1]), -of_ord(gb[2])));
            hi = max(hi, float3(of_ord(gb[4]), of_ord(gb[5]), of_ord(gb[6])));
            pad = max(pad, of_ord(b.p->bbox[3]));          // (the largest radius, a margin)
        }
        if (!(lo.x <= hi.x)) { F[7] = 0u; return; }
        float3 e = hi - lo;
        pad = max(pad, 0.01 * max(max(e.x, e.y), e.z)) + 1e-3;
        lo -= pad; e += 2.0 * pad;
        float  cap = float(F[16]);                           // the table's bricks
        float  h = pow(e.x * e.y * e.z / (512.0 * cap), 1.0 / 3.0);
        uint3  bn = uint3(ceil(e / (8.0 * h)));
        for (uint k = 0u; k < 64u && float(bn.x) * float(bn.y) * float(bn.z) > cap; ++k) { h *= 1.02; bn = uint3(ceil(e / (8.0 * h))); }
        bn = max(bn, uint3(1u));
        F[0] = asuint(lo.x); F[1] = asuint(lo.y); F[2] = asuint(lo.z); F[3] = asuint(h);
        F[4] = 8u * bn.x; F[5] = 8u * bn.y; F[6] = 8u * bn.z; F[7] = 1u;
        F[8] = bn.x; F[9] = bn.y; F[10] = bn.z;
        // each class's h_c: the voxel's (MDR_FIELD_MOL_PX, F[20], 0: off), else where its largest molecule is so many
        // pixels across, or a voxel MDR_FIELD_VMAX (F[21]) pixels at most, the later; 0: no lead of it
        float dm[4] = { 0.0, 0.0, 0.0, 0.0 };
        bool  any[4] = { false, false, false, false };
        for (uint slot = 0u; slot < v.batch_count; ++slot) {
            Batch b = batch_at(a.batches, slot);
            if (!agg_lead_batch(b)) continue;
            float d = field_inst_size(b);
            uint  c = field_class_of(d);
            dm[c] = max(dm[c], d); any[c] = true;
        }
        float mpx = asfloat(F[20]), fpx = asfloat(F[14]), vmx = asfloat(F[21]);
        [ForceUnroll] for (uint c = 0u; c < 4u; ++c) {
            float hc = mpx > 0.0 && fpx > 0.0 ? max(h * fpx / max(vmx, fpx), dm[c] * fpx / mpx) : h;
            F[28u + c] = any[c] ? asuint(hc) : 0u;
        }
        return;
    }
    if (a.mode == 8u) {             // PROTOTYPE (field): the bricks any lead's instance reaches marked, a thread an instance
        uint* F = lists_at(a.lists).field;
        if (F == nullptr || F[7] == 0u) return;
        float  h = asfloat(F[3]);
        int3   nn = int3(int(F[4]), int(F[5]), int(F[6]));
        uint   nm = v.total_mol_work;
        for (uint i = tid.x; i < nm; i += 65535u * 64u) {
            uint  slot = find_batch_mol_work(a.batches, v.batch_count, i);
            Batch b    = batch_at(a.batches, slot);
            if (!agg_lead_batch(b)) continue;
            uint m = i - b.p->mol_work_offset;
            if (m >= b.p->instance_count) continue;
            Batch  bs = with_inst_set(b, m);
            float4 l = root_lo(bs), hh = root_hi(bs);
            if (!(l.x <= hh.x)) continue;
            float3 g  = (mulp(load_transform(b.p->transforms, m), 0.5 * (l.xyz + hh.xyz)) - field_lo(F)) / h - 0.5;
            int3   i0 = int3(floor(g));
            for (uint k = 0u; k < 8u; ++k) {
                int3 c = i0 + int3(int(k & 1u), int((k >> 1) & 1u), int(k >> 2));
                if (any(c < int3(0)) || any(c >= nn)) continue;
                field_tab(F)[field_bi(F, uint3(c) >> 3u)] = 1u;
            }
        }
        return;
    }
    if (a.mode == 9u) {             // PROTOTYPE (field): the marked bricks their place in the pool, a thread a brick
        uint* F = lists_at(a.lists).field;
        if (F == nullptr || F[7] == 0u) return;
        uint nb = F[8] * F[9] * F[10];
        for (uint i = tid.x; i < nb; i += 65535u * 64u) {
            if (field_tab(F)[i] == 0u) continue;
            uint k;
            InterlockedAdd(F[17], 1u, k);
            if (k < F[11]) field_tab(F)[i] = k + 1u;
            else { field_tab(F)[i] = 0u; InterlockedAdd(F[18], 1u); }
        }
        return;
    }
    if (a.mode == 12u) {            // PROTOTYPE (field): its band into the batches it is for (FIELD_FADE_MARK), each raster
        uint* F = lists_at(a.lists).field;
        for (uint i = gid.x * 64u + gi; i < v.batch_count; i += 64u) {
            BatchData* p = a.batches + i;
            if (p->fade_out_a != FIELD_FADE_MARK) continue;
            float2 ab = F != nullptr && F[7] != 0u ? field_band(F, v, field_class(a.batches, batch_at(a.batches, i))) : float2(0.0);
            p->fade_out_a = ab.x;
            p->fade_out_b = ab.y;
        }
        return;
    }
    if (a.mode == 7u) {             // PROTOTYPE (field): the groups changed this raster (cull_copies), into it or out, a group each
        uint* F = lists_at(a.lists).field;
        if (F == nullptr || F[7] == 0u) return;
        uint* ch = field_chg(F);
        uint  nc = min(ch[0], F[13]);
        for (uint e = gid.x; e < nc; e += 4096u) {
            uint  slot = ch[2u + 2u * e], cw = ch[3u + 2u * e];
            uint  c = cw & 0x7FFFFFFFu;
            Batch b = batch_at(a.batches, slot);
            uint  p = c * 64u + gi;
            if (p < b.p->instance_count) field_inst_deposit(a, b, slot, ig_order(v)[b.p->mol_work_offset + p], (cw >> 31) != 0u);
        }
        return;
    }
    if (a.mode >= 2u) {
        uint l = a.mode - 1u, span = 1u << (3u * l), cs = span >> 3u;
        for (uint i = tid.x; i < n; i += 65535u * 64u) {
            uint  slot = find_batch_copy_work(a.batches, v.batch_count, i);
            Batch b    = batch_at(a.batches, slot);
            if (!agg_lead_batch(b)) continue;
            uint  c = i - b.p->copy_work_offset, G = b.p->copy_items;
            if ((c & (span - 1u)) != 0u) continue;
            uint* dd = b.p->agg_data;
            uint  k  = c >> (3u * l);
            AggMoments ch[8];
            float  m = 0.0;
            float3 mc = float3(0.0);
            [ForceUnroll] for (uint j = 0u; j < 8u; ++j) {
                uint q = k * 8u + j;
                bool in = q * cs < G;
                ch[j] = in ? (l == 1u ? agg_group_moments(dd, G, q) : agg_node_moments(dd, G, l - 1u, q)) : agg_group_moments(dd, G, 0u);
                if (!in) ch[j].m = 0.0;
                m  += ch[j].m;
                mc += ch[j].m * ch[j].c;
            }
            float4* r = agg_node(dd, G, l, k);
            if (!(m > 0.0)) { [ForceUnroll] for (uint j = 0u; j < 6u; ++j) r[j] = float4(0.0); continue; }
            float3 cc = mc / m, dg = float3(0.0), od = float3(0.0), lin = float3(0.0), ndg = float3(0.0), nod = float3(0.0);
            float  rough = 0.0, br = 0.0;
            [ForceUnroll] for (uint j = 0u; j < 8u; ++j) {
                if (!(ch[j].m > 0.0)) continue;
                float  w = ch[j].m / m;
                float3 dd3 = ch[j].c - cc;
                dg    += w * (ch[j].dg + dd3 * dd3);
                od    += w * (ch[j].od + dd3.xxy * dd3.yzz);
                lin   += w * ch[j].lin;
                rough += w * ch[j].rough;
                ndg   += w * ch[j].ndg;
                nod   += w * ch[j].nod;
                br     = max(br, length(dd3) + ch[j].r);
            }
            r[0] = float4(cc, m);
            r[1] = float4(dg, br);
            r[2] = float4(od, rough);
            r[3] = float4(lin, 0.0);
            r[4] = float4(ndg, nod.x);
            r[5] = float4(nod.yz, 0.0, 0.0);
        }
        return;
    }
    if (a.mode == 1u) {
        for (uint i = gid.x; i < n; i += min(n, 65535u)) {          // uniform over the group
            uint  slot = find_batch_copy_work(a.batches, v.batch_count, i);
            Batch b    = batch_at(a.batches, slot);
            if (!agg_lead_batch(b)) continue;
            uint  c = i - b.p->copy_work_offset, G = b.p->copy_items;
            uint  p = c * 64u + gi;
            bool  ok = p < b.p->instance_count;
            uint  m = ok ? ig_order(v)[b.p->mol_work_offset + p] : 0u;
            float3 ci = float3(0.0), hl = float3(0.0);
            float  cc = 0.0;                    // the cosine of its spheres' caps' half-angle (ell_rough)
            float  sph = 0.0;                   // its spheres' discs' area (their count, the largest's radius)
            Mat    T;
            if (ok) {
                Batch  bs = with_inst_set(b, m);
                float4 l = root_lo(bs), h = root_hi(bs);
                ok = l.x <= h.x;
                float pad = elem_pad(b, l.w);   // (the largest radius: lo.w, as box_bounds)
                T  = load_transform(b.p->transforms, m);
                ci = mulp(T, 0.5 * (l.xyz + h.xyz));
                hl = 0.5 * (h.xyz - l.xyz) + pad;
                // its spheres' spacing (the box of their centres, a diameter at least each way, over their count:
                // one sphere's 2r) to their diameter: a sphere's cap the neighbours leave, half-angle asin(d / 2r), in
                // the instance's scale (none: either the same)
                float3 bx = max(h.xyz - l.xyz, float3(max(2.0 * pad, 1e-6)));
                float  d  = pow(bx.x * bx.y * bx.z / float(max(b.count, 1u)), 1.0 / 3.0);
                float  x  = min(d / max(2.0 * pad, 1e-6), 1.0);
                cc = sqrt(1.0 - x * x);
                float  sc = length(T.c0.xyz);
                sph = float(max(b.count, 1u)) * 3.14159265 * pad * pad * sc * sc;
            }
            if (gi == 0u) ag_ref = ci;
            GroupMemoryBarrierWithGroupSync();
            float3 d  = ci - ag_ref;
            float3 a0 = ok ? T.c0.xyz * hl.x : float3(0.0), a1 = ok ? T.c1.xyz * hl.y : float3(0.0), a2 = ok ? T.c2.xyz * hl.z : float3(0.0);
            // its own box as a uniform density's covariance (half extents^2 / 3), and its centre's spread
            float3 dg = (a0 * a0 + a1 * a1 + a2 * a2) / 3.0 + d * d;
            float3 od = float3(a0.x * a0.y + a1.x * a1.y + a2.x * a2.y, a0.x * a0.z + a1.x * a1.z + a2.x * a2.z,
                               a0.y * a0.z + a1.y * a1.z + a2.y * a2.z) / 3.0 + d.xxy * d.yzz;
            float4 col = float4(0.0);
            if (ok) {
                Batch  bi = batch_inst(a.batches, slot, m);
                uint   cnt = max(b.count, 1u), step = cnt / 4u + 1u, h0 = (m * 2654435761u) % cnt;
                for (uint k = 0u; k < 4u; ++k) {
                    uint pi = agg_point(bi, (h0 + k * step) % cnt);
                    uint ai = attr_of(bi, pi);
                    float4 f = unpack_rgba8(b.kind == KIND_SPHERES ? sphere_color_packed(bi, pi, ai) : attr_color_packed(bi, ai));
                    col += float4(f.rgb * f.rgb, f.a);
                }
            }
            {   // PROTOTYPE (field): a group drawn as its aggregate, its instances in the field (the rest by mode 7)
                uint* F = lists_at(a.lists).field;
                if (ok && F != nullptr && F[7] != 0u && ((agg_bits(b.p->agg_data, G)[c >> 5] >> (c & 31u)) & 1u) != 0u)
                    field_inst_deposit(a, b, slot, m, false);
            }
            ag_a[gi] = ok ? float4(d, 1.0) : float4(0.0);
            ag_b[gi] = ok ? float4(dg, cc) : float4(0.0);
            ag_c[gi] = ok ? float4(od, 0.0) : float4(0.0);
            ag_d[gi] = col;
            GroupMemoryBarrierWithGroupSync();
            for (uint off = 32u; off > 0u; off >>= 1u) {
                if (gi < off) { ag_a[gi] += ag_a[gi + off]; ag_b[gi] += ag_b[gi + off]; ag_c[gi] += ag_c[gi + off]; ag_d[gi] += ag_d[gi + off]; }
                GroupMemoryBarrierWithGroupSync();
            }
            // the thin axis and the footprint (lane 0), then each instance's cover of it: the smaller of its box's
            // shadow along the axis and its spheres' discs. The group a Gaussian density of absorbers, its optical
            // depth integrating to the footprint F's (the ellipse, 5 pi sigma_a sigma_b) times -ln(1 - min(A / F,
            // 0.99)): molecules exclude each other, so they tile F as they crowd (A / F of it covered) and overlap at
            // random only as they thin out (the same, A / F, for few). Its peak tau0 = 2.5 that, in the alpha (of 16)
            float  cn0 = ag_a[0].w;
            float3 sa0 = float3(0.0), e00 = float3(0.0), e10 = float3(0.0), e20 = float3(0.0), md0 = float3(0.0);
            if (gi == 0u && cn0 > 0.0) {
                md0 = ag_a[0].xyz / cn0;
                float3 md = md0;
                float3 l0;
                sym3_eigen(ag_b[0].xyz / cn0 - md * md, ag_c[0].xyz / cn0 - md.xxy * md.yzz, l0, e00, e10, e20);
                if (dot(cross(e00, e10), e20) < 0.0) e20 = -e20;
                sa0 = sqrt(5.0 * max(l0, float3(0.0)));
                float3 nn = sa0.x <= sa0.y && sa0.x <= sa0.z ? e00 : sa0.y <= sa0.z ? e10 : e20;
                float  s1 = sa0.x <= sa0.y && sa0.x <= sa0.z ? sa0.y * sa0.z : sa0.y <= sa0.z ? sa0.x * sa0.z : sa0.x * sa0.y;
                ag_n = float4(nn, 2.0 * 3.14159265 * max(s1, 1e-12) / 5.0);
            }
            GroupMemoryBarrierWithGroupSync();
            float cover = 0.0;
            if (ok) {
                float3 nn = ag_n.xyz;
                float  box = 4.0 * (abs(dot(nn, cross(a1, a2))) + abs(dot(nn, cross(a0, a2))) + abs(dot(nn, cross(a0, a1))));
                cover = min(box, sph);
            }
            GroupMemoryBarrierWithGroupSync();
            ag_a[gi].x = cover;              // (the sums read above: lane 0's, before this barrier)
            GroupMemoryBarrierWithGroupSync();
            for (uint off = 32u; off > 0u; off >>= 1u) {
                if (gi < off) ag_a[gi].x += ag_a[gi + off].x;
                GroupMemoryBarrierWithGroupSync();
            }
            if (gi == 0u) {
                uint*  dd  = b.p->agg_data;
                float  cn  = cn0;
                if (cn > 0.0) {
                    float3 md = md0, e0 = e00, e1 = e10, e2 = e20;
                    float3 sa = sa0;                                  // a uniform ellipsoid's variance: a^2 / 5
                    float  r  = max(max(sa.x, sa.y), max(sa.z, 1e-3));
                    uint3  f  = uint3(clamp(round(sa / r * 63.0), float3(1.0), float3(63.0)));
                    // the caps' surface: its mean visible normal (projected area, cap of half-angle acos cc) of length
                    // 2 (1 + cc + cc^2) / (3 (1 + cc)): 2/3 for spheres apart, 1 smooth. The shading about linear in
                    // the normal, the colour (linear: as squares) by that length, the normal its direction
                    float  mc = ag_b[0].w / cn;
                    float  kd = 2.0 * (1.0 + mc + mc * mc) / (3.0 * (1.0 + mc));
                    // and the sky its caps see: a normal tilted theta from the surface they make sees (1 + cos) / 2 of
                    // it above that surface (cosine-weighted), on average 1/2 + kd / 2 (5/6 apart, toward 1 crowded):
                    // the occlusion the screen's (the caller's, of the opaque surface) cannot give a layer
                    float  ao = 0.5 + 0.5 * kd;
                    uint   fs = uint(round(saturate(1.0 - mc) * 63.0));
                    agg_pos(dd, G)[c]   = float4(ag_ref + md, r);
                    agg_shape(dd, G)[c] = float4(quat_xyz(e0, e1, e2), -(1.0 + float(f.x | (f.y << 6) | (f.z << 12) | (fs << 18))));
                    float4 m4 = ag_d[0] / (4.0 * cn);
                    m4.rgb *= kd * ao;
                    float  fc = ag_a[0].x / (2.5 * ag_n.w);                     // A / F (ag_n.w: 2 pi sigma_a sigma_b)
                    float  op = min(-2.5 * log(1.0 - min(fc, 0.99)), 16.0) / 16.0;   // tau0
                    uint4  q  = uint4(round(saturate(float4(sqrt(m4.rgb), op)) * 255.0));
                    agg_color(dd, G)[c] = q.x | (q.y << 8) | (q.z << 16) | (q.w << 24);
                } else {
                    agg_pos(dd, G)[c]   = float4(0.0);                    // none: radius 0, not drawn
                    agg_shape(dd, G)[c] = float4(0.0, 0.0, 0.0, -2.0);
                    agg_color(dd, G)[c] = 0u;
                }
            }
            GroupMemoryBarrierWithGroupSync();
        }
        return;
    }
}

// ---- Splats: the aggregated groups (agg_*: cull_copies' bits) as Gaussians, as in 3D Gaussian splatting (Kerbl et al.
// 2023): each projected to the screen (EWA: the covariance through the projection's Jacobian, a third of a pixel's
// low-pass), binned by SPLAT_TILE tile and depth (a counting sort: counted, scanned, scattered; SPLAT_BINS depth bins
// a tile over the splats' range of log distance, each chunk of 256 a tile loads sorted by depth again), blended front
// to back a tile a group, each pixel against the opaque depth, the tile done when its pixels are. Their layer: the
// blend's base colour, opacity and normal, and the depth where it passes half (md_render_targets_t.layers, merged
// in order by resolve_layers; the caller shades it as the others). A splat's opacity is its group's (agg_stats, of
// optical depth: a Gaussian density whose integral is its molecules' cross-section A (agg_stats), so neighbours' add
// up and a pixel's opacity is 1 - exp(-tau): its peak on the screen A over the projected Gaussian's 2 pi sqrt(det)
// (the slant's Beer-Lambert lengthening through it), its normal the thin axis pulled toward the eye by its roughness
// (ell_shading_normal).
//   mode 1  a thread a group: those drawn as aggregates and in view, their records; the range of log distance
//   mode 2  a thread a splat: its tiles' bins counted
//   mode 3  a group a block of 1024 counts: their sum; mode 4 the sums' exclusive scan (one group); mode 5 the counts'
//   mode 6  a thread a splat: its index in each of its tiles' bins (the counts' atomics: after, each bin's end)
//   mode 7  a group a tile: the blend into splat_img (after phase 2, against the opaque depth)
//   mode 8  as 7 after phase 1, against its depth: where the layer is half opaque (where it takes its depth: the
//           splats stand for a surface whole, their gaps the Gaussians' and not its), the depth it gets so, in
//           splat_img's fourth plane (else 0), for the pyramid's level 0 (hiz_reduce): what lies behind culled. (Any
//           pixel short of it leaves its texels of every level unoccluded: the pyramid keeps the farthest.)
// Header (words): 0 splats, 1 -, 2 the least log distance (as ~(its bits)), 3 the largest, 4 entries lost
static const uint SPLAT_TILE = 16u;
static const uint SPLAT_BINS = 32u;
static const float SPLAT_NODE_PX = 2.0;     // a node's splat (agg_node) up to this many times agg_px across (splat, mode 1)
static const float SPLAT_FLAT_PX = 1.0;     // ... and its spread out of its plane (2 sigma, its thinnest axis) up to this many pixels

// The least eigenvalue of a symmetric 3x3 (xx, yy, zz; xy, xz, yz), in closed form (trigonometric)
float sym3_min_eigen(float3 dg, float3 od) {
    float p1 = dot(od, od);
    float q  = (dg.x + dg.y + dg.z) / 3.0;
    float3 d = dg - q;
    float p2 = dot(d, d) + 2.0 * p1;
    if (!(p2 > 1e-30)) return q;
    float p  = sqrt(p2 / 6.0);
    float3 bd = d / p, bo = od / p;
    float det = bd.x * (bd.y * bd.z - bo.z * bo.z) - bo.x * (bo.x * bd.z - bo.z * bo.y) + bo.y * (bo.x * bo.z - bd.y * bo.y);
    float phi = acos(clamp(0.5 * det, -1.0, 1.0)) / 3.0;
    return q + 2.0 * p * cos(phi + 2.0943951024);
}
float4* splat_rec(Lists L)    { return (float4*)(L.splat + 16u); }     // 3 a splat
uint*   splat_cnt(Lists L)    { return L.splat + 16u + 12u * L.splat_cap; }
uint    splat_nc(Lists L)     { return L.splat_tx * L.splat_ty * SPLAT_BINS; }
uint*   splat_blk(Lists L)    { return splat_cnt(L) + splat_nc(L); }
uint*   splat_ent(Lists L)    { uint nc = splat_nc(L); return splat_cnt(L) + ((nc + (nc + 1023u) / 1024u + 3u) & ~3u); }

// The pixels the direction d (view space) at the point of clip makes (the projection's Jacobian times d)
float2 splat_dir(ViewData v, float4 clip, float3 d) {
    float4 dc = mul4(M(v, proj), float4(d, 0.0));
    float2 dn = (dc.xy * clip.w - clip.xy * dc.w) / (clip.w * clip.w);
    return float2(0.5 * v.viewport.x * dn.x, -0.5 * v.viewport.y * dn.y);
}

uint splat_bin(uint* hdr, float lz) {
    float lo = asfloat(~hdr[2]) - 128.0, hi = asfloat(hdr[3]) - 128.0;
    return min(uint(max((lz - lo) / max(hi - lo, 1e-6), 0.0) * float(SPLAT_BINS)), SPLAT_BINS - 1u);
}

// ---- PROTOTYPE: the aggregates as a density field. A grid over the leads' instances (world: a grouped batch's
// space), each instance's mean projected area (its box's, S/4, or its spheres' discs', the smaller) deposited at its
// centre trilinearly with its colour: per voxel the extinction coefficient (area per volume: optical depth per
// length) and its colour, a cell's statistics; marched along each pixel's ray to the opaque depth, the layer as the
// splats' (splat_img). Sparse: bricks of 8^3 voxels, a table of the grid's bricks (0: none; else its place in the pool
// + 1), allocated where any instance (any group's, in it or not) reaches; a pool brick FIELD_BW words: its voxels' area
// (in FIELD_FX, signed), then its 2^3 cells of 4^3 voxels' colour (area, r g b, the area's: its colour at a coarser
// grain, four words a cell where a voxel's would be four). field: header (32 words: lo xyz, h; n xyz, valid; bricks xyz,
// pool bricks; flags, changes held, FIELD_PX, (debug); table words, bricks allocated, bricks lost), the table, the pool,
// the changes
// PROTOTYPE (size classes): a voxel's density is four, a class each (16 bits, two words: classes 0 and 1 in the
// first, 2 and 3 in the second), of the leads' molecules by their size (field_class: under 12, 36, 108 A, larger),
// in FIELD_FQ per unit of optical depth across a voxel (area / h^2): each class handed over at its own distance
// (field_band's, by F[28 + class]: its h_c), the small ones nearer. Exact both ways: a class's sum under 64 a voxel
static const float FIELD_FX = 16.0;
static const float FIELD_FQ = 1024.0;
static const uint  FIELD_BW = 1024u + 32u;
float3 field_lo(uint* F)   { return float3(asfloat(F[0]), asfloat(F[1]), asfloat(F[2])); }
uint*  field_tab(uint* F)  { return F + 32u; }
uint*  field_cnt(uint* F)  { return F + 32u + ((F[16] + 3u) & ~3u); }        // a brick's instances in it now (none: skipped)
uint*  field_ccnt(uint* F) { return F + 32u + 2u * ((F[16] + 3u) & ~3u); }   // a coarse cell's (8^3 bricks) instances, summed over its bricks
uint*  field_pool(uint* F) { return F + 32u + 3u * ((F[16] + 3u) & ~3u); }
// The handover's band (the batches' far fade, fade_ts; the march's weight): t = saturate(a d + b) in view depth d,
// 0 where a voxel is MDR_FIELD_BAND (F[15]) times MDR_FIELD_PX (F[14]) pixels across, 1 where it is MDR_FIELD_PX. Across
// it the field fades in by t and the grouped batches' atoms drop out where their hash is under t (THIN): each atom at
// a depth of its own, the same at every raster (fade_bands' expression, md_render.c)
static const float FIELD_ALBEDO = 0.3;           // the field's colour against its instances' (field_inst_deposit)
static const float FIELD_FADE_MARK = -1.0e30;     // (fade_out_a of a batch the field's band is for: md_render.c)
// (of a class: by its h_c, F[28 + c], in place of the voxel's; 0: no class of it, no band)
float2 field_band(uint* F, ViewData v, uint c) {
    float h = asfloat(F[28u + c]), fpx = asfloat(F[14]), bf = max(asfloat(F[15]), 1.0001);
    float vs = length(mulv(M(v, view), float3(1.0, 0.0, 0.0)));
    if (!(h > 0.0) || !(fpx > 0.0)) return float2(0.0, 0.0);
    float px = 1.0 / pixel_size(v, 1.0);                 // pixels a view-space unit at depth 1
    float d0 = h * vs / (bf * fpx), d1 = h * vs / fpx;   // depths over px (fade_band's)
    float a  = 1.0 / (px * (d1 - d0));
    return float2(a, -px * d0 * a);
}
// A lead's molecule's size: its first instance's box's diagonal and its elements' reach; its class (FIELD_FQ's)
float field_inst_size(Batch b) {
    Batch  bs = with_inst_set(b, 0u);
    float4 l = root_lo(bs), h = root_hi(bs);
    if (!(l.x <= h.x)) return 0.0;
    float pad = elem_pad(b, l.w);
    return length(h.xyz - l.xyz) + 2.0 * pad;
}
uint field_class_of(float d) { return d < 12.0 ? 0u : d < 36.0 ? 1u : d < 108.0 ? 2u : 3u; }
uint field_class(BatchData* batches, Batch b) {
    return field_class_of(field_inst_size(b.p->agg_lead != 0u ? batch_at(batches, b.p->agg_lead - 1u) : b));
}
uint   field_ci3(uint* F, uint3 cb) { uint3 nc = (uint3(F[8], F[9], F[10]) + 7u) >> 3; return cb.x + nc.x * (cb.y + nc.y * cb.z); }
uint   field_bi(uint* F, uint3 bc) { return bc.x + F[8] * (bc.y + F[9] * bc.z); }
// a voxel's place in the pool + 1 (0: none, or outside)
uint field_vi(uint* F, int3 c) {
    if (any(c < int3(0)) || any(c >= int3(int(F[4]), int(F[5]), int(F[6])))) return 0u;
    uint t = field_tab(F)[field_bi(F, uint3(c) >> 3u)];
    if (t == 0u) return 0u;
    uint3 lc = uint3(c) & 7u;
    return (t - 1u) * FIELD_BW + 2u * (lc.x + 8u * (lc.y + 8u * lc.z)) + 1u;
}
// a colour cell's (4^3 voxels) first word in the pool + 1 (0: none)
uint field_ci(uint* F, int3 cc) {
    if (any(cc < int3(0)) || any(cc >= int3(int(2u * F[8]), int(2u * F[9]), int(2u * F[10])))) return 0u;
    uint t = field_tab(F)[field_bi(F, uint3(cc) >> 1u)];
    if (t == 0u) return 0u;
    uint3 lc = uint3(cc) & 1u;
    return (t - 1u) * FIELD_BW + 1024u + 4u * (lc.x + 2u * (lc.y + 2u * lc.z)) + 1u;
}
// its colour at g (voxels), trilinear over the cells' (their sums: the area's mean)
float3 field_color(uint* F, float3 g) {
    float3 gc = g / 4.0 - 0.5;
    int3   i0 = int3(floor(gc));
    float3 f  = gc - float3(i0);
    float4 sum = float4(0.0);
    [ForceUnroll] for (uint k = 0u; k < 8u; ++k) {
        uint ci = field_ci(F, i0 + int3(int(k & 1u), int((k >> 1) & 1u), int(k >> 2)));
        if (ci == 0u) continue;
        uint*  o = field_pool(F) + (ci - 1u);
        float  w = ((k & 1u) != 0u ? f.x : 1.0 - f.x) * ((k & 2u) != 0u ? f.y : 1.0 - f.y) * ((k & 4u) != 0u ? f.z : 1.0 - f.z);
        sum += w * max(float4(float(asint(o[0])), float(asint(o[1])), float(asint(o[2])), float(asint(o[3]))), float4(0.0));
    }
    return sum.x > 0.0 ? sum.yzw / sum.x : float3(0.5);
}
// An instance's mean projected area (its box's S/4, or its spheres' discs, the smaller) and colour (four of its points',
// as squares, darkened as its spheres' caps shade and see the sky: as agg_stats' for the aggregates) at its centre
void field_inst_deposit(Args a, Batch b, uint slot, uint m, bool sub) {
    uint* F = lists_at(a.lists).field;
    Batch  bs = with_inst_set(b, m);
    float4 l = root_lo(bs), h = root_hi(bs);
    // its colour and how much of it is shown (the representation's visibility, of its own atoms: a copy's are not its
    // template's), of four of its points, the same four each time (taken out as put in)
    float3 col = float3(0.0);
    uint   nvis = 0u;
    uint   cs = b.p->agg_color != 0u ? b.p->agg_color - 1u : slot;     // (the colours' batch: the same instances)
    Batch  bc = cs != slot ? batch_at(a.batches, cs) : b;
    Batch  bi = batch_inst(a.batches, cs, m);
    uint   cnt = max(bc.count, 1u), step = cnt / 4u + 1u, h0 = (m * 2654435761u) % cnt;
    if (l.x <= h.x) {
        for (uint k = 0u; k < 4u; ++k) {
            uint pi = agg_point(bi, (h0 + k * step) % cnt);
            uint ai = attr_of(bi, pi);
            if (!attr_visible(bi, ai)) continue;
            float4 f = unpack_rgba8(bc.kind == KIND_SPHERES ? sphere_color_packed(bi, pi, ai) : attr_color_packed(bi, ai));
            col += f.rgb * f.rgb;
            nvis += 1u;
        }
    }
    {   // the instances in it (F[19]): none, the march has nothing to do (sub uniform over the wave: a group's)
        uint c = WaveActiveCountBits(nvis != 0u);
        if (WaveIsFirstLane()) InterlockedAdd(F[19], sub ? 0u - c : c);
    }
    if (nvis == 0u) return;     // (none of it shown: not in it)
    float pad = elem_pad(b, l.w);
    Mat    T  = load_transform(b.p->transforms, m);
    float3 ci = mulp(T, 0.5 * (l.xyz + h.xyz));
    float3 hl = 0.5 * (h.xyz - l.xyz) + pad;
    float3 bx = max(h.xyz - l.xyz, float3(max(2.0 * pad, 1e-6)));
    float  d  = pow(bx.x * bx.y * bx.z / float(max(b.count, 1u)), 1.0 / 3.0);
    float  x  = min(d / max(2.0 * pad, 1e-6), 1.0);
    float  cc = sqrt(1.0 - x * x);
    float  sc = length(T.c0.xyz);
    float  sph = float(max(b.count, 1u)) * 3.14159265 * pad * pad * sc * sc;
    float3 a0 = T.c0.xyz * hl.x, a1 = T.c1.xyz * hl.y, a2 = T.c2.xyz * hl.z;
    float  A  = min(2.0 * (length(cross(a0, a1)) + length(cross(a1, a2)) + length(cross(a0, a2))), sph) * float(nvis) * 0.25;
    float kd = 2.0 * (1.0 + cc + cc * cc) / (3.0 * (1.0 + cc));
    // (the field's surface a smooth one: the geometry it stands for darker by its own gaps and occlusion: 0.77 of
    // the field's brightness on screen at the handover in the mitochondrion, spacefill and cartoon alike: matched
    // by FIELD_ALBEDO's 0.3)
    field_deposit(F, ci, A, col / float(nvis) * kd * (0.5 + 0.5 * kd) * FIELD_ALBEDO, sub, field_class(a.batches, b));
}
uint*  field_chg(uint* F)  { return field_pool(F) + F[11] * FIELD_BW; }     // the groups changed: count, (slot, group | out)
void field_deposit(uint* F, float3 p, float A, float3 col, bool sub, uint cls) {
    float  h = asfloat(F[3]);
    uint3  n = uint3(F[4], F[5], F[6]);
    float3 g = (p - field_lo(F)) / h - 0.5;
    int3   i0 = int3(floor(g));
    float3 f = g - float3(i0);
    for (uint k = 0u; k < 8u; ++k) {
        int3 c = i0 + int3(int(k & 1u), int((k >> 1) & 1u), int(k >> 2));
        uint vi = field_vi(F, c);
        if (vi == 0u) continue;
        float3 w3 = float3((k & 1u) != 0u ? f.x : 1.0 - f.x, (k & 2u) != 0u ? f.y : 1.0 - f.y, (k & 4u) != 0u ? f.z : 1.0 - f.z);
        uint   q  = uint(round(w3.x * w3.y * w3.z * A / (h * h) * FIELD_FQ));   // (the same both ways: taken out exactly as put in)
        if (q == 0u) continue;
        // its class's half (a carry or borrow between the halves undone as exactly: each sum of the present >= 0)
        InterlockedAdd(field_pool(F)[vi - 1u + (cls >> 1)], (sub ? 0u - q : q) << (16u * (cls & 1u)));
    }
    // the bricks counted (each once) where a sample reads its voxels: a sample at g reads floor(g - 0.5) and the voxel
    // after, its brick that of floor(g) (field_march's), so those of the voxels a voxel past its own either side
    {
        int3 b0 = (i0 - 1) >> 3, b1 = (i0 + 2) >> 3;
        int3 bn = int3(int(F[8]), int(F[9]), int(F[10]));
        for (int bz = b0.z; bz <= b1.z; ++bz) for (int by = b0.y; by <= b1.y; ++by) for (int bx = b0.x; bx <= b1.x; ++bx) {
            if (bx < 0 || by < 0 || bz < 0 || bx >= bn.x || by >= bn.y || bz >= bn.z) continue;
            InterlockedAdd(field_cnt(F)[field_bi(F, uint3(bx, by, bz))], sub ? 0xFFFFFFFFu : 1u);
            InterlockedAdd(field_ccnt(F)[field_ci3(F, uint3(bx, by, bz) >> 3)], sub ? 0xFFFFFFFFu : 1u);
        }
    }
    // its colour into its cell (the nearest: a cell four voxels across)
    uint ci = field_ci(F, int3(floor((p - field_lo(F)) / h)) >> 2);
    if (ci != 0u) {
        uint4 q = uint4(round(float4(1.0, col) * (A * FIELD_FX)));
        if (sub) q = uint4(0u) - q;
        uint* o = field_pool(F) + (ci - 1u);
        InterlockedAdd(o[0], q.x); InterlockedAdd(o[1], q.y); InterlockedAdd(o[2], q.z); InterlockedAdd(o[3], q.w);
    }
}
// its area, trilinear, at g (voxels: a voxel's centre at its index + 0.5)
// (cb, ct: a brick the caller has looked up, its table entry: not looked up again)
float4 field_unpack(uint w0, uint w1) { return float4(float(w0 & 0xFFFFu), float(w0 >> 16), float(w1 & 0xFFFFu), float(w1 >> 16)); }
float4 field_area_in(uint* F, uint3 n, float3 g, uint3 cb, uint ct) {
    float3 gg = g - 0.5;
    int3   i0 = int3(floor(gg));
    float3 f  = gg - float3(i0);
    float4 c[8];
    uint3  l0 = uint3(i0) & 7u;
    if (all(i0 >= int3(0)) && all(l0 < uint3(7u)) && all(i0 + 1 < int3(n))) {
        // its eight in one brick (two thirds of the samples): one look in the table, then the brick's own
        uint3 b = uint3(i0) >> 3u;
        uint  t = all(b == cb) ? ct : field_tab(F)[field_bi(F, b)];
        if (t == 0u) return float4(0.0);
        uint* pb = field_pool(F) + (t - 1u) * FIELD_BW + 2u * (l0.x + 8u * (l0.y + 8u * l0.z));
        [ForceUnroll] for (uint k = 0u; k < 8u; ++k) {
            uint o = 2u * ((k & 1u) + 8u * ((k >> 1) & 1u) + 64u * (k >> 2));
            c[k] = field_unpack(pb[o], pb[o + 1u]);
        }
    } else {
        [ForceUnroll] for (uint k = 0u; k < 8u; ++k) {
            uint vi = field_vi(F, i0 + int3(int(k & 1u), int((k >> 1) & 1u), int(k >> 2)));
            c[k] = vi == 0u ? float4(0.0) : field_unpack(field_pool(F)[vi - 1u], field_pool(F)[vi]);
        }
    }
    return lerp(lerp(lerp(c[0], c[1], f.x), lerp(c[2], c[3], f.x), f.y), lerp(lerp(c[4], c[5], f.x), lerp(c[6], c[7], f.x), f.y), f.z);
}
float4 field_area(uint* F, uint3 n, float3 g) { return field_area_in(F, n, g, uint3(0xFFFFFFFFu), 0u); }
void field_march(Args a, ViewData v, Lists L, uint gi, uint g0) {
    uint*  F  = L.field;
    uint   P  = a.width * a.height;
    float3 lo = field_lo(F);
    float  h  = asfloat(F[3]);
    uint3  n  = uint3(F[4], F[5], F[6]), nb = uint3(F[8], F[9], F[10]);
    float3 hi = lo + float3(n) * h;
    float  kmu = 1.0 / (FIELD_FQ * h);                      // a voxel's sum to its extinction coefficient
    float2 fb[4];
    [ForceUnroll] for (uint c = 0u; c < 4u; ++c) fb[c] = field_band(F, v, c);
    for (uint tl = g0; tl < L.splat_tx * L.splat_ty; tl += 65535u) {
        uint2 tc = uint2(tl % L.splat_tx, tl / L.splat_tx);
        uint2 px = tc * SPLAT_TILE + uint2(gi & 15u, gi >> 4);
        if (px.x >= a.width || px.y >= a.height) continue;
        uint   p   = px.y * a.width + px.x;
        if (F[19] == 0u) { L.splat_img[3u * P + p] = 0u; L.splat_img[4u * P + p] = 0u; L.splat_img[2u * P + p] = 0u; continue; }     // (nothing in it)
        float  dop = a.src.Load(int3(int2(px), 0));
        Ray    rr  = pixel_ray(v, float2(px) + 0.5);
        float3 ow  = mulp(M(v, inv_view), rr.o);
        float3 dw  = normalize(mulv(M(v, inv_view), rr.d));
        // the band's weight along the ray (field_band): view depth affine in t
        float  zd0 = -mulp(M(v, view), ow).z, zdd = -mulv(M(v, view), dw).z;
        float3 id  = float3(abs(dw.x) > 1e-12 ? 1.0 / dw.x : 1e30, abs(dw.y) > 1e-12 ? 1.0 / dw.y : 1e30, abs(dw.z) > 1e-12 ? 1.0 / dw.z : 1e30);
        float3 ta  = (lo - ow) * id, tb = (hi - ow) * id;
        float3 tn  = min(ta, tb), tf = max(ta, tb);
        float  t   = max(max(max(tn.x, tn.y), tn.z), 0.0), t1 = min(min(tf.x, tf.y), tf.z);
        if (dop > 0.0) {        // to the opaque surface at most (its blocks' holes, where groups are drawn as instances, not marched)
            float3 pw = mulp(M(v, inv_view), unproject(M(v, inv_proj), pixel_ndc(v, float2(px) + 0.5), dop));
            t1 = min(t1, dot(pw - ow, dw));
        }
        // across the band the field covers a pixel from where the band's weight reaches the pixel's threshold on, whole:
        // a fixed pattern (interleaved gradient noise, the same every frame), opaque where it is, as beyond the band
        // (not translucent all over: the march stops at the membrane, its depth an occluder)
        // (a class's own band: where each begins, the march from the nearest; a class of none (F[28 + c] 0) none)
        float4 ts = float4(-3.0e38);
        {
            float r = frac(52.9829189 * frac(dot(float2(px), float2(0.06711056, 0.00583715))));
            float tm = 3.0e38;
            [ForceUnroll] for (uint c = 0u; c < 4u; ++c) {
                if (F[28u + c] == 0u) { ts[c] = 3.0e38; continue; }
                if (fb[c].x > 0.0 && zdd > 0.0) ts[c] = ((r - fb[c].y) / fb[c].x - zd0) / zdd;
                tm = min(tm, ts[c]);
            }
            if (tm < 3.0e38) t = max(t, tm);
        }
        float  T = 1.0, dmid = 0.0, dfirst = 0.0, docc = 0.0;
        float3 C = float3(0.0), N = float3(0.0), gn = float3(0.0);
        // a voxel a step: the trilinear's samples a voxel apart, at any phase, sum to its integral (a membrane thinner
        // than a voxel, spread over two by its deposit, kept); half as many as at half a voxel, the march half as long
        float  st = h;
        // its steps' phase a pixel's own (no rings where the surface crosses them)
        uint   hs = (px.x * 73856093u) ^ (px.y * 19349663u);
        hs = (hs ^ (hs >> 13u)) * 1274126177u;
        t += (float((hs >> 8u) & 0xFFFFu) + 0.5) / 65536.0 * st;
        uint3 cb = uint3(0xFFFFFFFFu);      // the brick the ray is in (looked up once as it enters), its table entry
        uint  ct = 0u;
        for (uint it = 0u; it < 8192u && t < t1; ++it) {
            float3 q = ow + dw * t;
            float3 g = (q - lo) / h;
            uint3  bc = min(uint3(max(g, float3(0.0))) / 8u, nb - 1u);
            if (any(bc != cb)) {
            if (field_ccnt(F)[field_ci3(F, bc >> 3)] == 0u) {
                // past the coarse cell (64 voxels across), as past a brick
                float3 b0 = lo + float3((bc >> 3) * 64u) * h, b1 = b0 + 64.0 * h;
                float3 te = max((b0 - ow) * id, (b1 - ow) * id);
                float  tx = min(min(te.x, te.y), te.z);
                t += max(ceil((tx - t) / st), 1.0) * st;
                continue;
            }
            uint  bi = field_bi(F, bc);
            uint  tb = field_tab(F)[bi];
            if (field_cnt(F)[bi] == 0u) {      // (one not allocated next to one that is: its samples read that one's voxels)
                // past the brick (its far side along the ray), on the march's own steps
                float3 b0 = lo + float3(bc * 8u) * h, b1 = b0 + 8.0 * h;
                float3 te = max((b0 - ow) * id, (b1 - ow) * id);
                float  tx = min(min(te.x, te.y), te.z);
                t += max(ceil((tx - t) / st), 1.0) * st;
                continue;
            }
            cb = bc; ct = tb;
            }
            float4 on  = float4(t >= ts.x ? 1.0 : 0.0, t >= ts.y ? 1.0 : 0.0, t >= ts.z ? 1.0 : 0.0, t >= ts.w ? 1.0 : 0.0);
            float  mu  = dot(field_area_in(F, n, g, cb, ct), on) * kmu;
            if (mu > 0.0) {
                float al = 1.0 - exp(-mu * st);
                if (al >= 1.0 / 1024.0) {
                    // (in front of the opaque surface: the march ends at it, t1)
                    if (dfirst == 0.0) { dfirst = clip_depth(v, mulp(M(v, view), q)); gn = g; }
                    if (1.0 - T < 0.5 && 1.0 - T * (1.0 - al) >= 0.5) {
                        // where in the step it reached half (the step's opacity even along it)
                        float u = log(0.5 / T) / log(max(1.0 - al, 1e-6));          // its share of the step, 0..1
                        dmid = clip_depth(v, mulp(M(v, view), q + dw * ((u - 0.5) * st)));
                        docc = clip_depth(v, mulp(M(v, view), q + dw * ((u - 0.5) * st + h)));   // (a voxel behind: the pyramid's)
                        gn = g + dw * ((u - 0.5) * st / h);
                    }
                    T *= 1.0 - al;
                    if (T < 0.01) break;
                }
            }
            t += st;
        }
        float al = 1.0 - T;
        // (what lies behind its half opacity, a voxel on, culled: the pyramid's, hiz_reduce)
        L.splat_img[3u * P + p] = T <= 0.5 ? asuint(docc) : 0u;
        // opaque (half its light kept at most, in front of the opaque surface): a surface as the raster's, its depth in
        // the fifth plane for field_fs (the targets: shaded under the occlusion and shadows, casting them), not a layer
        bool solid = T <= 0.5 && dmid != 0.0;
        if (al >= 1.0 / 255.0) {
            // its normal once, where it is half opaque (else where it began): the area's gradient, against it, by
            // central differences a voxel apart of the trilinear (continuous across the voxels' faces, where the
            // trilinear's own derivative steps: blocks)
            // (the classes shown there: those begun by gn's t)
            float  tg = dot(gn * h + lo - ow, dw);
            float4 on = float4(tg >= ts.x ? 1.0 : 0.0, tg >= ts.y ? 1.0 : 0.0, tg >= ts.z ? 1.0 : 0.0, tg >= ts.w ? 1.0 : 0.0);
            float3 gr = float3(dot(field_area(F, n, gn + float3(1, 0, 0)) - field_area(F, n, gn - float3(1, 0, 0)), on),
                               dot(field_area(F, n, gn + float3(0, 1, 0)) - field_area(F, n, gn - float3(0, 1, 0)), on),
                               dot(field_area(F, n, gn + float3(0, 0, 1)) - field_area(F, n, gn - float3(0, 0, 1)), on));
            N = dot(gr, gr) > 0.0 ? normalize(mulv(M(v, view), -gr)) : -rr.d;
            C = field_color(F, gn) * al;                            // (its colour there, its cells')
        }
        L.splat_img[4u * P + p] = solid ? asuint(dmid) : 0u;
        if (WaveActiveAnyTrue(solid) && WaveIsFirstLane()) { F[24] = 3u; F[25] = 1u; }   // field_fs drawn (its indirect draw)
        if (al < 1.0 / 255.0) {
            L.splat_img[2u * P + p] = 0u;
        } else {
            uint4  c8 = uint4(round(saturate(float4(linear_to_srgb(saturate(C / al)), al)) * 255.0));
            float2 on = oct_encode(length(N) > 0.0 ? normalize(N) : float3(0.0, 0.0, 1.0));
            L.splat_img[p]          = c8.x | (c8.y << 8) | (c8.z << 16) | (c8.w << 24);
            L.splat_img[P + p]      = float_to_half(on.x) | (float_to_half(on.y) << 16);
            L.splat_img[2u * P + p] = solid ? 0u : asuint(dmid != 0.0 ? dmid : dfirst);
        }
    }
}

groupshared uint   sp_s[256];
groupshared float  sp_key[256];
groupshared uint   sp_idx[256];
groupshared float4 sp_a[256];       // centre (pixels), depth, colour (bits)
groupshared float4 sp_b[256];       // conic, opacity
groupshared float4 sp_c[256];       // colour (linear)
groupshared float4 sp_v[256];       // normal (view space)
groupshared uint   sp_done;

// PROTOTYPE (field): the march as its own kernel, apart from splat's threadgroup
// memory and registers: in it the dependent loads of a few steps a pixel had too few threads to hide behind (6 ms)
[shader("compute")]
[numthreads(256, 1, 1)]
void field_march_k(uint3 gid : SV_GroupID, uint gi : SV_GroupIndex) {
    Args a = MD_ARGS;
    field_march(a, a.vd, lists_at(a.lists), gi, gid.x);
}

[shader("compute")]
[numthreads(256, 1, 1)]
void splat(uint3 tid : SV_DispatchThreadID, uint3 gid : SV_GroupID, uint gi : SV_GroupIndex) {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    Lists    L = lists_at(a.lists);
    uint     mode = a.mode;
    uint*    hdr  = L.splat;
    uint*    cnt  = splat_cnt(L);
    uint     nc   = splat_nc(L);
    uint     nb   = (nc + 1023u) / 1024u;
    if (mode == 1u) {
        uint n = v.total_copy_work;
        for (uint i = tid.x; i < n; i += 65535u * 256u) {
            uint  slot = find_batch_copy_work(a.batches, v.batch_count, i);
            Batch b    = batch_at(a.batches, slot);
            if (!agg_lead_batch(b)) continue;
            uint  c = i - b.p->copy_work_offset, G = b.p->copy_items;
            uint* dd = b.p->agg_data;
            if (((agg_bits(dd, G)[c >> 5] >> (c & 31u)) & 1u) == 0u) continue;
            if (!(agg_pos(dd, G)[c].w > 0.0)) continue;
            // the far's splats a few, not a group's each and as many as the groups whatever the distance (a tile's
            // hundreds deep): the highest node of the hierarchy (agg_node) over it under agg_px across, as the groups
            // are at theirs, all of whose groups are splats (their bits, consecutive), drawn for all of them by its first
            // group. Each of its groups decides alike: all or none
            float  vs = length(mulv(M(v, view), float3(1.0, 0.0, 0.0)));        // the view's scale
            float  gw = length(float3(v.proj0.w, v.proj1.w, v.proj2.w));
            // (and its reach, to 1/255, in the tiles a splat may span: ensure_lists' bound, 1.5 its bound's of 1.25
            // agg_px; past it clipped)
            float  lim = min(SPLAT_NODE_PX * b.p->agg_px, float(SPLAT_TILE * (L.splat_span - 1u)) / 1.875);
            uint*  bits = agg_bits(dd, G);
            uint   lv = 0u;
            for (uint l = AGG_LEVELS; l >= 1u && lv == 0u; --l) {
                uint span = 1u << (3u * l), c0 = c & ~(span - 1u), cnt = min(span, G - c0);
                if (cnt < 2u) continue;
                float4 n0 = agg_node(dd, G, l, c >> (3u * l))[0], n1 = agg_node(dd, G, l, c >> (3u * l))[1];
                if (!(n0.w > 0.0)) continue;
                float3 bv = mulp(M(v, view), n0.xyz);
                float  wn = w_clip(v, bv) - n1.w * vs * gw;
                float  px = vs / pixel_size(v, wn);                              // pixels a unit across, nearest
                if (!(wn > 0.0) || 2.0 * n1.w * px > lim) continue;
                // (flat on the screen: a patch that curves, as the membrane at the profile, its sag as wide as its
                // thickness, as its parts rather than one blob standing out of it)
                float2 n2 = agg_node(dd, G, l, c >> (3u * l))[2].xy;
                float  n2z = agg_node(dd, G, l, c >> (3u * l))[2].z;
                if (2.0 * sqrt(max(sym3_min_eigen(n1.xyz, float3(n2, n2z)), 0.0)) * px > SPLAT_FLAT_PX) continue;
                bool all = true;
                for (uint w0 = c0; w0 < c0 + cnt && all; w0 += 32u) {          // (c0 a multiple of 8: within words)
                    uint nb   = min(32u - (w0 & 31u), c0 + cnt - w0);
                    uint want = nb >= 32u ? 0xFFFFFFFFu : ((1u << nb) - 1u) << (w0 & 31u);
                    all = (bits[w0 >> 5] & want) == want;
                    w0 -= w0 & 31u;
                }
                if (all) lv = l;
            }
            if (lv > 0u && (c & ((1u << (3u * lv)) - 1u)) != 0u) continue;
            AggMoments am = lv > 0u ? agg_node_moments(dd, G, lv, c >> (3u * lv)) : agg_group_moments(dd, G, c);
            if (!(am.m > 0.0)) continue;
            float3 cv   = mulp(M(v, view), am.c);
            float4 clip = mul4(M(v, proj), float4(cv, 1.0));
            if (clip.w <= 1e-6) continue;
            float3 to_eye = normalize(-cv);
            // its second moment on the screen (EWA, at its centre): the batch's axes' images, by the moment's terms
            float2 ax = splat_dir(v, clip, mulv(M(v, view), float3(1.0, 0.0, 0.0)));
            float2 ay = splat_dir(v, clip, mulv(M(v, view), float3(0.0, 1.0, 0.0)));
            float2 az = splat_dir(v, clip, mulv(M(v, view), float3(0.0, 0.0, 1.0)));
            float3 dg = am.dg, od = am.od;
            float3 cov;
            cov.x = dg.x * ax.x * ax.x + dg.y * ay.x * ay.x + dg.z * az.x * az.x + 2.0 * (od.x * ax.x * ay.x + od.y * ax.x * az.x + od.z * ay.x * az.x);
            cov.z = dg.x * ax.y * ax.y + dg.y * ay.y * ay.y + dg.z * az.y * az.y + 2.0 * (od.x * ax.y * ay.y + od.y * ax.y * az.y + od.z * ay.y * az.y);
            cov.y = dg.x * ax.x * ax.y + dg.y * ay.x * ay.y + dg.z * az.x * az.y
                  + od.x * (ax.x * ay.y + ay.x * ax.y) + od.y * (ax.x * az.y + az.x * ax.y) + od.z * (ay.x * az.y + az.x * ay.y);
            // its normal: its normals' tensor's principal axis (a group's: its thin axis), toward the eye; their spread
            // (the trace's rest: 0 alike, 2/3 every way) rough as its caps are
            float3 l3, e0, e1, e2;
            sym3_eigen(am.ndg, am.nod, l3, e0, e1, e2);
            float  lmx = max(l3.x, max(l3.y, l3.z));
            float3 nt = normalize(mulv(M(v, view), l3.x >= l3.y && l3.x >= l3.z ? e0 : l3.y >= l3.z ? e1 : e2));
            if (dot(nt, to_eye) < 0.0) nt = -nt;
            float  rough = max(am.rough, saturate(1.5 * (1.0 - lmx / max(l3.x + l3.y + l3.z, 1e-12))));
            float3 nsum = ell_shading_normal(nt, to_eye, rough);
            uint   col;
            if (lv == 0u) col = agg_color(dd, G)[c];
            else {
                uint3 q = uint3(round(saturate(linear_to_srgb(saturate(am.lin))) * 255.0));
                col = q.x | (q.y << 8) | (q.z << 16);
            }
            float  ms = am.m;
            cov.x += 0.3;
            cov.z += 0.3;
            float  det = cov.x * cov.z - cov.y * cov.y;
            if (!(det > 0.0)) continue;
            // the peak optical depth on the screen: the mass in pixels (the focal length over the distance, squared)
            // over the projected Gaussian's sqrt(det), the low-pass's included
            float  fpx = length(splat_dir(v, clip, float3(0.0, 1.0, 0.0)));      // pixels a unit across, there
            // (a flat-topped profile, e^-(q/4)^2: a patch's uniform slab, of variance R^2/4 an axis, ends at its edge,
            // q = 4, rather than in a Gaussian's long tail; its peak 1/sqrt(pi) of the Gaussian's, the mass the same)
            float  tau = 0.5641896 * ms * fpx * fpx / sqrt(det);
            if (tau < 1.0 / 255.0) continue;
            float  mid = 0.5 * (cov.x + cov.z);
            float  rad = 2.0 * sqrt(sqrt(log(max(255.0 * tau, 1.0)))) * sqrt(mid + sqrt(max(mid * mid - det, 0.0)));   // to 1/255
            float2 pxc = to_pixels(v, clip);
            int tx = int(L.splat_tx), ty = int(L.splat_ty), sp = int(L.splat_span);
            int x0 = max(int(floor((pxc.x - rad) / float(SPLAT_TILE))), 0), x1 = min(int(floor((pxc.x + rad) / float(SPLAT_TILE))), tx - 1);
            int y0 = max(int(floor((pxc.y - rad) / float(SPLAT_TILE))), 0), y1 = min(int(floor((pxc.y + rad) / float(SPLAT_TILE))), ty - 1);
            if (x0 > x1 || y0 > y1) continue;
            if (x1 - x0 >= sp) { int ct = clamp(int(floor(pxc.x / float(SPLAT_TILE))), x0, x1); x0 = max(x0, ct - sp / 2); x1 = min(x1, x0 + sp - 1); }
            if (y1 - y0 >= sp) { int ct = clamp(int(floor(pxc.y / float(SPLAT_TILE))), y0, y1); y0 = max(y0, ct - sp / 2); y1 = min(y1, y0 + sp - 1); }
            float  o  = tau;
            float2 on = oct_encode(nsum);
            float  lz = log2(clip.w);
            uint   j  = ((Atomic<uint>*)hdr)->add(1u);
            if (j >= L.splat_cap) continue;
            float4* r = splat_rec(L) + 3u * j;
            r[0] = float4(pxc, clip.z / clip.w, lz);
            r[1] = float4(float3(cov.z, -cov.y, cov.x) / det, o);
            r[2] = float4(asfloat(col), asfloat(float_to_half(on.x) | (float_to_half(on.y) << 16)),
                          asfloat(uint(x0) | (uint(x1) << 16)), asfloat(uint(y0) | (uint(y1) << 16)));
            uint lb = asuint(lz + 128.0);
            ((Atomic<uint>*)(hdr + 2u))->max(~lb);
            ((Atomic<uint>*)(hdr + 3u))->max(lb);
        }
        return;
    }
    if (mode == 2u || mode == 6u) {
        uint n = min(hdr[0], L.splat_cap);
        uint* ent = splat_ent(L);
        for (uint j = tid.x; j < n; j += 65535u * 256u) {
            float4* r = splat_rec(L) + 3u * j;
            uint bin = splat_bin(hdr, r[0].w);
            uint xr = asuint(r[2].z), yr = asuint(r[2].w);
            for (uint y = yr & 0xFFFFu; y <= (yr >> 16); ++y) {
                for (uint x = xr & 0xFFFFu; x <= (xr >> 16); ++x) {
                    uint k = (y * L.splat_tx + x) * SPLAT_BINS + bin;
                    uint at = ((Atomic<uint>*)(cnt + k))->add(1u);
                    if (mode == 6u) {
                        if (at < L.splat_ecap) ent[at] = j;
                        else ((Atomic<uint>*)(hdr + 4u))->add(1u);
                    }
                }
            }
        }
        return;
    }
    if (mode == 3u || mode == 5u) {         // a group a block of 1024 counts, 4 a thread
        for (uint blk = gid.x; blk < nb; blk += 65535u) {
            uint e0 = blk * 1024u + gi * 4u, t = 0u;
            uint c[4];
            [ForceUnroll] for (uint j = 0u; j < 4u; ++j) { c[j] = e0 + j < nc ? cnt[e0 + j] : 0u; t += c[j]; }
            sp_s[gi] = t;
            GroupMemoryBarrierWithGroupSync();
            for (uint off = 1u; off < 256u; off <<= 1u) {
                uint add = gi >= off ? sp_s[gi - off] : 0u;
                GroupMemoryBarrierWithGroupSync();
                sp_s[gi] += add;
                GroupMemoryBarrierWithGroupSync();
            }
            if (mode == 3u) {
                if (gi == 255u) splat_blk(L)[blk] = sp_s[255];
            } else {
                uint o = splat_blk(L)[blk] + sp_s[gi] - t;
                [ForceUnroll] for (uint j = 0u; j < 4u; ++j) { if (e0 + j < nc) cnt[e0 + j] = o; o += c[j]; }
            }
            GroupMemoryBarrierWithGroupSync();
        }
        return;
    }
    if (mode == 4u) {                       // the block sums' exclusive scan, one group
        uint carry = 0u;
        for (uint f = 0u; f < nb; f += 256u) {
            uint x = f + gi < nb ? splat_blk(L)[f + gi] : 0u;
            sp_s[gi] = x;
            GroupMemoryBarrierWithGroupSync();
            for (uint off = 1u; off < 256u; off <<= 1u) {
                uint add = gi >= off ? sp_s[gi - off] : 0u;
                GroupMemoryBarrierWithGroupSync();
                sp_s[gi] += add;
                GroupMemoryBarrierWithGroupSync();
            }
            if (f + gi < nb) splat_blk(L)[f + gi] = carry + sp_s[gi] - x;
            carry += sp_s[255];
            GroupMemoryBarrierWithGroupSync();
        }
        return;
    }
    // mode 7, 8: a group a tile, a thread a pixel
    bool  occ = mode == 8u;
    uint* ent = splat_ent(L);
    uint  P   = a.width * a.height;
    for (uint t = gid.x; t < L.splat_tx * L.splat_ty; t += 65535u) {       // uniform over the group
        uint2 tc = uint2(t % L.splat_tx, t / L.splat_tx);
        uint2 px = tc * SPLAT_TILE + uint2(gi & 15u, gi >> 4);
        bool  in = px.x < a.width && px.y < a.height;
        float dop = in ? a.src.Load(int3(int2(px), 0)) : 1.0;       // the opaque depth (reverse Z; 0 none)
        float2 pp = float2(px) + 0.5;
        uint  k0 = t * SPLAT_BINS;
        uint  beg = min(k0 == 0u ? 0u : cnt[k0 - 1u], L.splat_ecap), end = min(cnt[k0 + SPLAT_BINS - 1u], L.splat_ecap);
        float  T = 1.0, dmid = 0.0, dfirst = 0.0;
        float3 C = float3(0.0), N = float3(0.0);
        bool   done = !in;
        if (gi == 0u) sp_done = 0u;
        GroupMemoryBarrierWithGroupSync();
        if (!in) InterlockedAdd(sp_done, 1u);                   // (pixels off the image: done)
        for (uint base = beg; base < end; base += 256u) {
            uint cn = min(256u, end - base);
            GroupMemoryBarrierWithGroupSync();
            if (gi < cn) {
                float4* r = splat_rec(L) + 3u * ent[base + gi];
                float4 r0 = r[0], r2 = r[2];
                float4 r1 = r[1];
                // u = q/4 past which its alpha is under 1/255 (1 - e^-x < x; the profile e^-u^2): sqrt(ln(255 tau)),
                // the pixels there left before the exponentials (most of a tile's, its splats a few pixels wide); the
                // optical depth in base 2
                sp_a[gi] = float4(r0.xy, r0.z, sqrt(log(max(255.0 * r1.w, 1.0))));
                sp_b[gi] = float4(r1.xyz * 0.25, r1.w * 1.4426950409);
                if (!occ) {                         // once a splat, not a pixel
                    uint cb = asuint(r2.x), nb2 = asuint(r2.y);
                    sp_c[gi] = float4(srgb_to_linear(float3(float(cb & 0xFFu), float((cb >> 8) & 0xFFu), float((cb >> 16) & 0xFFu)) / 255.0), 0.0);
                    sp_v[gi] = float4(oct_decode(float2(half_to_float(nb2 & 0xFFFFu), half_to_float(nb2 >> 16))), 0.0);
                }
                sp_key[gi] = r0.z;
            } else {
                sp_key[gi] = -1.0;
            }
            sp_idx[gi] = gi;
            GroupMemoryBarrierWithGroupSync();
            // nearest first: the larger reverse-Z depth (bitonic, descending), over the chunk's next power of two (the
            // rest's keys -1: last; a tile's few in few steps)
            uint np2 = 2u;
            while (np2 < cn) np2 <<= 1u;
            for (uint kk = 2u; kk <= np2; kk <<= 1u) {
                for (uint jj = kk >> 1u; jj > 0u; jj >>= 1u) {
                    uint ix = gi ^ jj;
                    if (ix > gi && ix < np2) {
                        bool  desc = (gi & kk) == 0u;
                        float ka = sp_key[gi], kb = sp_key[ix];
                        if (desc ? ka < kb : ka > kb) {
                            sp_key[gi] = kb; sp_key[ix] = ka;
                            uint ti = sp_idx[gi]; sp_idx[gi] = sp_idx[ix]; sp_idx[ix] = ti;
                        }
                    }
                    GroupMemoryBarrierWithGroupSync();
                }
            }
            if (!done) {
                for (uint q = 0u; q < cn; ++q) {
                    uint   e  = sp_idx[q];
                    float4 sa = sp_a[e];
                    if (!(sa.z > dop)) continue;                // behind the opaque surface
                    float4 sb = sp_b[e];
                    float2 d  = pp - sa.xy;
                    float  u  = sb.x * d.x * d.x + 2.0 * sb.y * d.x * d.y + sb.z * d.y * d.y;      // q/4
                    if (u > sa.w) continue;
                    float  al = min(0.999, 1.0 - exp2(-sb.w * exp2(-1.4426950409 * u * u)));
                    if (al < 1.0 / 255.0) continue;
                    if (occ) {
                        T *= 1.0 - al;
                        if (T <= 0.5) { dmid = sa.z; done = true; break; }
                        continue;
                    }
                    float3 lin = sp_c[e].xyz, nn = sp_v[e].xyz;
                    float  w  = T * al;
                    C += w * lin;
                    N += w * nn;
                    if (dfirst == 0.0) dfirst = sa.z;
                    if (1.0 - T < 0.5 && 1.0 - T * (1.0 - al) >= 0.5) dmid = sa.z;
                    T *= 1.0 - al;
                    if (occ && T <= 0.5) { dmid = sa.z; done = true; break; }
                    if (T < 1e-3) { done = true; break; }
                }
                if (done) InterlockedAdd(sp_done, 1u);
            }
            GroupMemoryBarrierWithGroupSync();
            if (sp_done >= 256u) break;                         // (uniform: read after the barrier)
        }
        if (in && occ) {
            L.splat_img[3u * P + px.y * a.width + px.x] = T <= 0.5 ? asuint(dmid) : 0u;
        } else if (in) {
            uint  p  = px.y * a.width + px.x;
            float al = 1.0 - T;
            if (al < 1.0 / 255.0) {
                L.splat_img[2u * P + p] = 0u;
            } else {
                uint4  c8 = uint4(round(saturate(float4(linear_to_srgb(saturate(C / al)), al)) * 255.0));
                float2 on = oct_encode(length(N) > 0.0 ? normalize(N) : float3(0.0, 0.0, 1.0));
                L.splat_img[p]          = c8.x | (c8.y << 8) | (c8.z << 16) | (c8.w << 24);
                L.splat_img[P + p]      = float_to_half(on.x) | (float_to_half(on.y) << 16);
                L.splat_img[2u * P + p] = asuint(dmid != 0.0 ? dmid : dfirst);
            }
        }
        GroupMemoryBarrierWithGroupSync();
    }
}

// ---- The instances' grid: a grouped batch's instances (COPY_GROUPS) in the order of the cells of a grid over
// their centres along a Morton curve, its groups 64 consecutive ones of that order, so that each group is near in
// space however the instances came and moved (md_render_mol's small molecules' regroup, for instances). Made again
// with bound_copies' bounds (when the geometry or an instance transform changed); a counting sort, O(n):
//   mode 1  the batches' bounds of their instances' centres (one atomic per wave and axis); their groups' words all ones
//   mode 2  each instance's cell (ig_cell_base + its Morton code), its place in it (the count's atomic)
//   mode 3  the counts' sum per block of 1024; mode 4 their exclusive scan (one group); mode 5 the counts' in place
//   mode 6  each instance at its cell's offset plus its place, less its batch's first: ig_order (by bound_copies'
//           work: a group's places), ig_group (by instance: its group, for the cluster set's copy word); each
//           group's word anew, the youngest age of its instances' (mode 1 set them all ones)
uint*  ig_cnt(ViewData v)    { return v.igrid; }
uint*  ig_sums(ViewData v)   { return v.igrid + ((v.igrid_cells + 4u) & ~3u); }
uint*  ig_key(ViewData v)    { return ig_sums(v) + ((v.igrid_blocks + 4u) & ~3u); }
uint*  ig_rank(ViewData v)   { return ig_key(v) + v.total_mol_work; }
uint*  ig_order(ViewData v)  { return ig_rank(v) + v.total_mol_work; }
uint*  ig_group(ViewData v)  { return ig_order(v) + v.total_mol_work; }
uint*  ig_bounds(ViewData v) { return ig_group(v) + v.inst_words; }       // 8 per batch: max of ord(-lo.xyz), -, ord(hi.xyz), -

uint ig_spread(uint x) {        // 10 bits to every third
    x &= 0x3FFu;
    x = (x | (x << 16u)) & 0x030000FFu;
    x = (x | (x << 8u))  & 0x0300F00Fu;
    x = (x | (x << 4u))  & 0x030C30C3u;
    x = (x | (x << 2u))  & 0x09249249u;
    return x;
}

groupshared uint ig_s[64];

[shader("compute")]
[numthreads(64, 1, 1)]
void inst_grid(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    uint mode = a.mode;
    uint* cnt = ig_cnt(v);
    if (mode == 3u || mode == 5u) {         // a group a block of 1024 counts, 16 a thread
        uint n = 64u * v.igrid_blocks;
        for (uint i0 = group_start(tid, gi); i0 < n; i0 += grid_threads(n)) {     // uniform over the group
            uint blk = i0 / 64u, e0 = blk * 1024u + gi * 16u, t = 0u;
            uint c[16];
            [ForceUnroll] for (uint j = 0u; j < 16u; ++j) { c[j] = e0 + j < v.igrid_cells ? cnt[e0 + j] : 0u; t += c[j]; }
            ig_s[gi] = t;
            GroupMemoryBarrierWithGroupSync();
            for (uint off = 1u; off < 64u; off <<= 1u) {
                uint add = gi >= off ? ig_s[gi - off] : 0u;
                GroupMemoryBarrierWithGroupSync();
                ig_s[gi] += add;
                GroupMemoryBarrierWithGroupSync();
            }
            if (mode == 3u) {
                if (gi == 63u) ig_sums(v)[blk] = ig_s[63];
            } else {
                uint o = ig_sums(v)[blk] + ig_s[gi] - t;
                [ForceUnroll] for (uint j = 0u; j < 16u; ++j) { if (e0 + j < v.igrid_cells) cnt[e0 + j] = o; o += c[j]; }
            }
            GroupMemoryBarrierWithGroupSync();
        }
        return;
    }
    if (mode == 4u) {                       // the block sums' exclusive scan, one group
        if (tid.x >= 64u) return;
        uint carry = 0u;
        for (uint f = 0u; f < v.igrid_blocks; f += 64u) {
            uint x = f + gi < v.igrid_blocks ? ig_sums(v)[f + gi] : 0u;
            ig_s[gi] = x;
            GroupMemoryBarrierWithGroupSync();
            for (uint off = 1u; off < 64u; off <<= 1u) {
                uint add = gi >= off ? ig_s[gi - off] : 0u;
                GroupMemoryBarrierWithGroupSync();
                ig_s[gi] += add;
                GroupMemoryBarrierWithGroupSync();
            }
            if (f + gi < v.igrid_blocks) ig_sums(v)[f + gi] = carry + ig_s[gi] - x;
            carry += ig_s[63];
            GroupMemoryBarrierWithGroupSync();
        }
        return;
    }
    uint n = v.total_mol_work;
    for (uint i0 = group_start(tid, gi); i0 < n; i0 += grid_threads(n)) {      // uniform over the group
        uint  slot = find_batch_mol_work(a.batches, v.batch_count, i0);
        Batch b    = batch_at(a.batches, slot);
        if (b.p->copy_mode != COPY_GROUPS || b.p->bbox == nullptr) continue;
        uint p = i0 + gi, m = p - b.p->mol_work_offset;
        bool valid = m < b.p->instance_count;
        uint* gb = ig_bounds(v) + 8u * slot;
        if (mode == 6u) {
            if (valid) {
                uint lp = p, lb = b.p->ig_cell_base;             // a follower: by its lead's cells, its order
                if (b.p->agg_lead != 0u) { BatchData* ld = a.batches + (b.p->agg_lead - 1u); lp = ld->mol_work_offset + m; lb = ld->ig_cell_base; }
                uint pos = cnt[ig_key(v)[lp]] + ig_rank(v)[lp] - cnt[lb];
                ig_order(v)[b.p->mol_work_offset + pos] = m;
                ig_group(v)[b.p->inst_work_offset + m] = pos / 64u;
                // its group's age the youngest of its instances' (their roots' ages outlive the regroup): out of the
                // set only if none of them is in it (cull_copies counts a culled group's elements then alone)
                uint age = (v.root_mem[b.p->inst_work_offset + m] >> 4) & 15u;
                InterlockedMin(copy_word(v)[b.p->copy_work_offset + pos / 64u], (age << 4) | FATE_SHOWN);
            }
            continue;
        }
        float3 c = float3(0.0);
        bool has = false;
        if (valid) {
            Batch bs = with_inst_set(b, m);
            float4 l = root_lo(bs), h = root_hi(bs);
            has = l.x <= h.x;
            if (has) c = mulp(load_transform(b.p->transforms, m), 0.5 * (l.xyz + h.xyz));
        }
        if (mode == 1u) {
            if (valid && (m & 63u) == 0u) copy_word(v)[b.p->copy_work_offset + m / 64u] = ~0u;   // its group's word, for mode 6
            if (b.p->agg_lead != 0u) continue;                  // a follower: its lead's cells (uniform over the group)
            float3 lo = float3(WaveActiveMin(has ? c.x : 3.0e38), WaveActiveMin(has ? c.y : 3.0e38), WaveActiveMin(has ? c.z : 3.0e38));
            float3 hi = float3(WaveActiveMax(has ? c.x : -3.0e38), WaveActiveMax(has ? c.y : -3.0e38), WaveActiveMax(has ? c.z : -3.0e38));
            if (WaveIsFirstLane() && lo.x <= hi.x) {
                InterlockedMax(gb[0], ord_f(-lo.x)); InterlockedMax(gb[1], ord_f(-lo.y)); InterlockedMax(gb[2], ord_f(-lo.z));
                InterlockedMax(gb[4], ord_f(hi.x));  InterlockedMax(gb[5], ord_f(hi.y));  InterlockedMax(gb[6], ord_f(hi.z));
            }
            continue;
        }
        if (!valid || b.p->agg_lead != 0u) continue;
        float3 lo  = float3(-of_ord(gb[0]), -of_ord(gb[1]), -of_ord(gb[2]));
        float3 hi  = float3(of_ord(gb[4]), of_ord(gb[5]), of_ord(gb[6]));
        float  dim = float(1u << b.p->ig_bits);
        uint3  q   = has && lo.x <= hi.x ? uint3(clamp((c - lo) / max(hi - lo, float3(1.0e-6)) * dim, float3(0.0), float3(dim - 1.0))) : uint3(0u);
        uint key = b.p->ig_cell_base + (ig_spread(q.x) | (ig_spread(q.y) << 1u) | (ig_spread(q.z) << 2u));
        ig_key(v)[p]  = key;
        ig_rank(v)[p] = ((Atomic<uint>*)(cnt + key))->add(1u);
    }
}

[shader("compute")]
[numthreads(64, 1, 1)]
void refit_roots(uint3 gid : SV_GroupID, uint gi : SV_GroupIndex) {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    uint n = v.total_roots;
    for (uint i = gid.x; i < n; i += min(n, 65535u)) {      // uniform over the group
        uint  slot = find_batch_root(a.batches, v.batch_count, i);
        Batch b    = with_set(batch_at(a.batches, slot), i - a.batches[slot].root_base);
        float4 lo = float4(3.0e38, 3.0e38, 3.0e38, 0.0), hi = float4(-3.0e38, -3.0e38, -3.0e38, 0.0);
        uint vis = 0u, ne = 0u;                             // its visible elements, its clusters with any
        for (uint c = gi; c < b.cluster_count; c += 64u) {
            if (b.cstate[2u * c + 1u] == 0u) continue;      // none visible: its bounds empty
            vis += b.cstate[2u * c + 1u];
            ne  += 1u;
            float4 l = b.bounds[2u * c + 0u], h = b.bounds[2u * c + 1u];
            lo = float4(min(lo.xyz, l.xyz), max(lo.w, l.w));
            hi = float4(max(hi.xyz, h.xyz), max(hi.w, h.w));
        }
        rr_lo[gi] = lo;
        rr_hi[gi] = hi;
        rr_n[gi]  = uint2(vis, ne);
        GroupMemoryBarrierWithGroupSync();
        for (uint off = 32u; off > 0u; off >>= 1u) {
            if (gi < off) {
                float4 l1 = rr_lo[gi + off], h1 = rr_hi[gi + off];
                rr_lo[gi] = float4(min(rr_lo[gi].xyz, l1.xyz), max(rr_lo[gi].w, l1.w));
                rr_hi[gi] = float4(max(rr_hi[gi].xyz, h1.xyz), max(rr_hi[gi].w, h1.w));
                rr_n[gi] += rr_n[gi + off];
            }
            GroupMemoryBarrierWithGroupSync();
        }
        if (gi == 0u) {
            b.p->roots[3u * b.si_ + 0u] = rr_lo[0];
            b.p->roots[3u * b.si_ + 1u] = rr_hi[0];
            b.p->roots[3u * b.si_ + 2u] = float4(asfloat(rr_n[0].x), asfloat(rr_n[0].y), 0.0, 0.0);
        }
        GroupMemoryBarrierWithGroupSync();
    }
}

// The residency (md_render_view_residents): words 0 candidates kept, 1 chosen, 2 the cut (a bin), 3 the last raster's
// cut (kept across rasters); 4..67 a histogram of the candidates' elements by their size on screen (res_bin: log2 px,
// a sixth of an octave a bin, from 2 px), 68..131 of their count; the candidates kept (uint4: slot, instance, px):
// those of the bin under the last cut or larger (every one counted: not the first found of more than res_cap, the
// largest), the chosen (uint2: slot, instance). Mode 3 (one group): the cut, the least bin whose and the larger's
// elements fit the budget and count res_cap, and the candidates of it or larger chosen
static const uint RES_HEAD = 132u;
uint res_bin(float px) { return uint(clamp((log2(max(px, 1.0)) - 1.0) * 6.0, 0.0, 63.0)); }

// The roots' cull, a thread an instance. Mode 1 (phase 1 without occlusion): every instance, its fate against the
// frustum, read by the cluster cull over all clusters. Mode 2 (phase 2): the instances of the copies seen alone
// (cull_copies' records), against the frustum and phase 1's pyramid, and the instances' visible set: a root's age (0
// seen, one more a raster occluded, 15 outside; in the set under vis_keep) bounds how long its clusters stay in the
// cluster set (mode 5), and the clusters of those seen alone are tested, from records (a group's 64 slots' clusters, a
// prefix of their counts, 64 work items a record; a slot an item of the group, its instance in root_inst). A culled
// instance's elements are counted here: hidden always, outside or occluded when it was out of the set (else its
// set's clusters phase 1 counted, and the rest go uncounted while it leaves the set).
groupshared uint cp_n[64];          // cull_roots: the copies' prefix of its record
[shader("compute")]
[numthreads(64, 1, 1)]
void cull_roots(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    bool from_copies = a.mode == 2u;
    Lists L = lists_at(a.lists);
    if (a.mode == 3u) {             // the residency's choice: one group
        uint* rs = L.res;
        if (rs == nullptr) return;
        if (gi == 0u) {
            uint sum = 0u, num = 0u, cut = 64u;
            for (int k = 63; k >= 0; --k) {
                uint e = rs[4u + uint(k)], c = rs[68u + uint(k)];
                if (sum + e > L.res_budget || sum + e < sum || num + c > L.res_cap) break;
                sum += e;
                num += c;
                cut = uint(k);
            }
            rs[2] = cut;
            rs[3] = cut;
        }
        GroupMemoryBarrierWithGroupSync();
        uint cut = rs[2], nc = min(rs[0], L.res_cap);
        uint4* cand = (uint4*)(rs + RES_HEAD);
        uint2* chos = (uint2*)(rs + RES_HEAD + 4u * L.res_cap);
        for (uint j = gi; j < nc; j += 64u) {
            uint4 c = cand[j];
            if (res_bin(asfloat(c.z)) < cut) continue;
            uint at = ((Atomic<uint>*)(rs + 1u))->add(1u);
            chos[at] = c.xy;
        }
        return;
    }
    uint n = from_copies ? 64u * min(L.counters[C_COPYREC], v.copy_rec_cap) : v.total_inst_work;
    uint* words = v.root_mem;
    uint* pre   = root_pre(v);
    uint* sinst = root_inst(v);
    uint4* rec  = root_rec(v);
    for (uint i0 = group_start(tid, gi); i0 < n; i0 += grid_threads(n)) {      // uniform over the group
        uint i = i0 + gi;
        bool valid = i < n;
        if (from_copies) {
            // the group's record (a group starts at a multiple of 64): its 64 copies' prefix, the item's instance
            uint4 rc = copy_rec(v)[i0 >> 6];
            uint  j0 = rc.x;
            cp_n[gi] = j0 + gi < v.total_copy_work ? copy_pre(v)[j0 + gi] : rc.z;
            GroupMemoryBarrierWithGroupSync();
            uint item = rc.y + gi;
            valid = item < rc.z;
            uint lo = 0u, hi = 63u;                         // the first copy whose prefix passes the item
            while (lo < hi) { uint mid = (lo + hi) >> 1; if (cp_n[mid] > item) hi = mid; else lo = mid + 1u; }
            uint before = lo > 0u ? cp_n[lo - 1u] : 0u;
            GroupMemoryBarrierWithGroupSync();
            uint cw = min(j0 + lo, v.total_copy_work - 1u);
            BatchData* bp = a.batches + find_batch_copy_work(a.batches, v.batch_count, cw);
            uint pl = (cw - bp->copy_work_offset) * bp->mols_per_copy + (valid ? item - before : 0u);
            i = bp->inst_work_offset + (bp->copy_mode == COPY_GROUPS ? ig_order(v)[bp->mol_work_offset + pl] : pl);   // a group's: the grid's order
        }
        uint fate = FATE_OUTSIDE, cc = 0u;
        Culled cu = culled_none();     // counted after, by every lane together
        if (valid) {
            uint  slot = find_batch_inst_work(a.batches, v.batch_count, i);
            Batch b    = batch_at(a.batches, slot);
            uint  inst = i - b.p->inst_work_offset;
            b = with_inst_set(b, inst);
            float4 lo = root_lo(b), hi = root_hi(b);
            uint2  nv = root_n(b);    // visible elements, clusters with any
            if (lo.x <= hi.x) {
                ClusterSphere cs = box_sphere(v, b, inst, lo, hi, 1u);
                Bounds bd = box_bounds(v, cs);
                fate = bd.outside ? FATE_OUTSIDE : (a.mode == 2u && !bd.near_clip && hiz_occluded(v, MD_ARGS.hiz, bd)) ? FATE_OCCLUDED : FATE_SHOWN;
                // a residency candidate: seen, at least res_px across where nearest (a resident, of its own set,
                // favoured by 1.25: no flicker between the two), its elements into its size's bin
                if (a.mode == 2u && fate == FATE_SHOWN && b.p->res_px > 0.0 && L.res != nullptr) {
                    float gw = length(float3(v.proj0.w, v.proj1.w, v.proj2.w));
                    float wn = w_clip(v, cs.c) - cs.r * gw;
                    float px = wn > 0.0 ? 2.0 * cs.r / pixel_size(v, wn) : 1.0e6;
                    if (b.si_ != 0u) px *= 1.25;
                    if (px >= b.p->res_px) {
                        uint bin = res_bin(px);
                        ((Atomic<uint>*)(L.res + 4u + bin))->add(b.count);
                        ((Atomic<uint>*)(L.res + 68u + bin))->add(1u);
                        if (bin + 1u >= L.res[3]) {
                            uint j = ((Atomic<uint>*)L.res)->add(1u);
                            if (j < L.res_cap) ((uint4*)(L.res + RES_HEAD))[j] = uint4(slot, inst, asuint(px), 0u);
                        }
                    }
                }
            }
            // (a resident whose set is not bounded yet, new: a candidate still, chosen as it was, not dropped for the
            // raster its bounds are made in)
            if (a.mode == 2u && !(lo.x <= hi.x) && b.si_ != 0u && b.p->res_px > 0.0 && L.res != nullptr) {
                uint bin = 63u;
                ((Atomic<uint>*)(L.res + 4u + bin))->add(b.count);
                ((Atomic<uint>*)(L.res + 68u + bin))->add(1u);
                uint j = ((Atomic<uint>*)L.res)->add(1u);
                if (j < L.res_cap) ((uint4*)(L.res + RES_HEAD))[j] = uint4(slot, inst, asuint(1.0e6), 0u);
            }
            uint w = words[i];
            if (a.mode == 2u) {
                uint age  = (w >> 4) & 15u;
                uint nage = fate == FATE_SHOWN ? 0u : fate == FATE_OCCLUDED ? min(age + 1u, 15u) : 15u;
                words[i] = fate | (nage << 4);
                if (fate == FATE_SHOWN) {
                    cc = b.cluster_count;
                } else {
                    // its elements; out of the set (counted): none of its clusters phase 1's
                    cu = culled_whole(b.count, nv, fate, age >= v.vis_keep);
                }
            } else {
                words[i] = (w & ~3u) | fate;
            }
        }
        if (a.mode != 2u) continue;
        culled_add(L, cu);
        // the group's clusters to test: the seen instances' cluster counts, their prefix and records
        pre[i0 + gi]   = records_emit(gi, cc, i0, L.counters + C_ROOTREC, rec, v.root_rec_cap);   // every slot (its records read 64)
        sinst[i0 + gi] = i;
    }
}

// mode 1: phase 1, over the visible set's entries (Lists.vin): those in the
// frustum drawn, their elements in the set; without occlusion, over all
// cluster work, every cluster in the frustum drawn whole.
// mode 2: phase 2 over all cluster work: the set's clusters' ages (against
// phase 1's pyramid), and the clusters visible now and not in the set drawn
// and entered in the new one (their elements' ages from what is drawn).
// mode 5: phase 2 over the set's entries again, after mode 2: those in the
// frustum retested (E_RETEST: the elements phase 1 drew tested against its
// pyramid, the others drawn if visible), and, while kept (vis_keep), entered
// in the new set with their elements' ages.
// mode 3: the state pass (clusters with a state bit, occluded or not).
//
// Each element is counted once: of the set's clusters by phase 1 (those it
// drew; a cluster's fate at its first block) and the retests (the rest), of
// the others by mode 2 and its elements; without occlusion, all by phase 1.
// The hidden ones of every cluster by the pass over all of them.
groupshared uint gs_vbits[8];       // mode 2: the group's 64 ages, 4 bits each

// The visible set's hysteresis: a cluster stays in it until it has been
// occluded ViewData.vis_keep rasters in a row (its age, 4 bits: rasters
// since it was last visible; 15 for out of the set: outside, faded, hidden,
// or not held). A cluster at the edge of visibility that a jitter shows in
// one raster and hides in the next would otherwise leave the set and come
// back through phase 2, a cluster pass and its elements' tests, raster
// after raster.
uint vis_age(uint* ages, uint i) { return (ages[i >> 3] >> ((i & 7u) * 4u)) & 15u; }

[shader("compute")]
[numthreads(64, 1, 1)]
void cull_clusters(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    Lists    L = lists_at(a.lists);
    uint mode = a.mode;
    bool from_set = (mode == 1u && v.occlusion != 0u) || mode == 5u;    // the set's entries, not all cluster work
    bool from_rec = mode == 2u && v.root_cull != 0u;                    // the clusters of the instances seen (cull_roots)
    uint n = from_set ? min(L.vin_n[0], L.vis_cap) : from_rec ? 64u * min(L.counters[C_ROOTREC], v.root_rec_cap) : v.total_cluster_work;
    uint stride = grid_threads(n);
    for (uint i0 = group_start(tid, gi); i0 < n; i0 += stride) {
        bool valid = i0 + gi < n;
        uint k   = min(i0 + gi, n - 1u);
        uint i   = k, blk = 0u, sblocks = 0u;
        if (from_set) { uint4 se = L.vin[3u * k]; i = se.x; blk = se.y; sblocks = se.z; }
        if (from_rec) {
            // the group's record (uniform: a group starts at a multiple of 64): its 64 instances' prefix, the item's
            uint4 rc = root_rec(v)[i0 >> 6];
            uint  j0 = rc.x;
            rr_n[gi].x = root_pre(v)[j0 + gi];
            GroupMemoryBarrierWithGroupSync();
            uint item = rc.y + gi;
            valid = valid && item < rc.z;
            uint lo = 0u, hi = 63u;                         // the first instance whose prefix passes the item
            while (lo < hi) { uint mid = (lo + hi) >> 1; if (rr_n[mid].x > item) hi = mid; else lo = mid + 1u; }
            uint before = lo > 0u ? rr_n[lo - 1u].x : 0u;
            GroupMemoryBarrierWithGroupSync();
            uint iw   = root_inst(v)[j0 + lo];
            uint sl   = find_batch_inst_work(a.batches, v.batch_count, min(iw, v.total_inst_work - 1u));
            BatchData* bp = a.batches + sl;
            uint inst = iw - bp->inst_work_offset;
            i = bp->cluster_work_offset + inst * bp->cluster_count + min(item - before, max(bp->cluster_count, 1u) - 1u);
            if (!valid) i = bp->cluster_work_offset;        // a cluster to read either way
        }
        uint slot  = find_batch_cluster_work(a.batches, v.batch_count, i);
        Batch b    = batch_at(a.batches, slot);
        uint local = i - b.cluster_work_offset;
        uint inst  = local / max(b.cluster_count, 1u);
        uint c     = local - inst * b.cluster_count;
        b = with_inst_set(b, inst);         // its set's bounds and states
        // mode 3: a cluster with no state bit, nothing more (its bounds not even read: most of all of them); of a
        // template's, whose states its instances share (every one possibly marked), none if its instance's marks
        // are on pages of none alone (its attributes' span, the table: a page or two)
        if (mode == 3u) valid = valid && b.cstate[2u * c] != 0u && inst_maybe_marked(b, inst);
        uint ey    = (slot + 1u) << 20;
        // mode 2: in the set before, so drawn by phase 1 (the same tests, the same outcome) and retested by mode 5
        uint age = mode == 2u && valid ? vis_age(L.vbits, i) : 15u;
        bool was = age < v.vis_keep;
        uint2 rng = cluster_range(b, c);
        // its instance's root's fate, over all clusters (cull_roots before): outside or occluded, no tests of its own
        uint fate = valid && !from_rec && (mode == 2u || (mode == 1u && !from_set)) && b.p->fate != nullptr ? (b.p->fate[inst] & 3u) : FATE_SHOWN;
        ClusterSphere cs;
        if (fate == FATE_SHOWN && (mode != 3u || valid)) cs = cluster_sphere(v, b, inst, c);
        else { cs = (ClusterSphere)0; cs.count = b.cstate[2u * c + 1u]; }
        if (!valid) cs.count = 0u;
        // a spline cluster's stride this raster (spl_kept), the same in both phases: of the view and its sphere alone
        if (valid && mode != 3u && fate == FATE_SHOWN && spl_strided(v, b)) {
            L.sbits[i] = asuint(spl_cluster_level(v, cs));
            // phase 1 takes the set alone: its clusters' neighbours too, whose first points and strides their walks reach
            if (mode == 1u) {
                if (c > 0u)                   L.sbits[i - 1u] = asuint(spl_cluster_level(v, cluster_sphere(v, b, inst, c - 1u)));
                if (c + 1u < b.cluster_count) L.sbits[i + 1u] = asuint(spl_cluster_level(v, cluster_sphere(v, b, inst, c + 1u)));
            }
        }
        bool all = mode == 2u || mode == 3u || (mode == 1u && !from_set);
        uint hidden = (all && mode != 3u && valid) ? (rng.y - rng.x) - cs.count : 0u;
        uint out = valid ? OUT_HIDDEN : OUT_NONE;
        // The batch's fade first, over the depths of the cluster's bounding
        // sphere (t grows with depth): gone if its nearest point is past the
        // far band or its farthest short of the near band. Shrinking, its
        // pad shrinks by the largest factor it can have.
        // Wholly short of the far band and past the near one, no element of
        // it is touched by the fade: its entry says so (E_PLAIN), and the
        // element pass leaves the fade out (a keyed one's two dependent
        // loads an element).
        bool faded = false, plain = false;
        if (cs.count > 0u && mode != 3u && fate == FATE_SHOWN && (b.flags & F_FADE) != 0u) {
            float  d  = -cs.c.z;
            float2 tn = fade_ts(b, d - cs.r);
            float2 tf = fade_ts(b, d + cs.r);
            faded = tn.x >= 1.0 || tf.y <= 0.0;
            plain = tf.x <= 0.0 && tn.y >= 1.0;
            if ((b.flags & F_FADE_SHRINK) != 0u) cs.r -= cs.pad * (1.0 - (1.0 - tn.x) * tf.y) * 0.999;
        }
        if (plain) ey |= E_PLAIN;
        if (cs.count > 0u && fate == FATE_SHOWN && b.kind == KIND_TRIANGLES) faded = !lod_in_cut(v, b, inst, c);
        bool untested = false;
        bool msh    = b.kind == KIND_TRIANGLES && (b.flags & F_MESHLETS) != 0u;  // a meshlet: culled, then drawn whole (no element cull)
        bool msmall = false;                            // ... by the compute raster (raster_meshlets)
        if (cs.count > 0u && fate != FATE_SHOWN) {
            out = fate == FATE_OUTSIDE ? OUT_OUTSIDE : OUT_OCCLUDED;
        } else if (cs.count > 0u && faded) {
            out = OUT_LOD;
        } else if (cs.count > 0u) {
            Bounds bd = box_bounds(v, cs);
            untested = mode == 5u && v.occlusion != 0u && cluster_untested(v, cs, bd);
            if (bd.outside) out = OUT_OUTSIDE;
            else if (mode == 2u && hiz_occluded(v, MD_ARGS.hiz, bd)) out = OUT_OCCLUDED;
            else out = OUT_HW;      // visible: expand
            if (out == OUT_HW && mode != 3u && cluster_small(v, b, cs, bd)) out = OUT_SMALL;   // visible: whole, in compute
            if (out == OUT_HW && msh) msmall = meshlet_small(v, b, bd);
        }
        if (mode == 3u) {
            // its elements in the state lists if it has a state bit and is in the frustum (each element outside is
            // dropped by the element pass anyway: a cluster outside, all of them)
            uint nst = valid && cs.count > 0u && b.cstate[2u * c] != 0u && out != OUT_OUTSIDE ? cluster_blocks(rng) : 0u;
            uint ks  = wave_reserve(L.counters + C_CST, nst);
            for (uint j = 0u; j < nst; ++j) L.cst[L.at(L_CST, ks + j)] = uint4(local, ey | (j << 2), ~0u, ~0u);
            continue;
        }
        bool vis = out == OUT_HW || out == OUT_SMALL;
        uint nb  = 0u;          // entries to draw: blocks
        uint zb  = ~0u;         // the first of their set entries in vout
        uint w   = from_set ? k : ~0u;
        if (mode == 1u) {
            nb = vis ? (from_set ? 1u : cluster_blocks(rng)) : 0u;
        } else if (mode == 2u) {
            // The ages: visible 0, occluded one more, else out (15). Found against a pyramid of nothing (the set
            // was empty: cleared, or nothing visible), a cluster is visible only for want of anything drawn in
            // front: it enters on trial, out after one raster occluded. One not in the set and visible now is
            // drawn, its blocks entered in the new set where vout holds them all.
            uint na = 15u;
            if (was)      na = vis ? 0u : out == OUT_OCCLUDED ? min(age + 1u, 15u) : 15u;
            else if (vis) na = L.vin_n[0] != 0u ? 0u : v.vis_keep - 1u;
            nb = !was && vis ? cluster_blocks(rng) : 0u;
            uint vb = wave_reserve(L.counters + C_VNEW, nb);
            if (nb > 0u && vb + nb <= L.vis_cap) {
                zb = vb;
                // (a meshlet's elements all in: it is drawn whole, its elements never tested one by one)
                uint4 ag = msh ? uint4(0u) : uint4(~0u);
                for (uint j = 0u; j < nb; ++j) { L.vout[3u * (vb + j)] = uint4(i, j, nb, 0u); L.vout[3u * (vb + j) + 1u] = ag; L.vout[3u * (vb + j) + 2u] = ag; }
            } else if (!was) {
                na = 15u;
            }
            if (from_rec) {
                // clusters of any instances, words shared between groups: the age alone, atomically
                if (valid) {
                    uint sh = (i & 7u) * 4u;
                    InterlockedAnd(L.vbits[i >> 3], ~(15u << sh));
                    InterlockedOr(L.vbits[i >> 3], na << sh);
                }
            } else {
                if (gi < 8u) gs_vbits[gi] = 0u;
                GroupMemoryBarrierWithGroupSync();
                InterlockedOr(gs_vbits[gi >> 3], na << ((gi & 7u) * 4u));     // a lane past the end: 15
                GroupMemoryBarrierWithGroupSync();
                // the group's eight words, its own alone (a group starts at a multiple of 64): read above, written here
                if (gi < 8u && i0 + gi * 8u < n) L.vbits[(i0 >> 3) + gi] = gs_vbits[gi];
            }
            if (was) out = OUT_NONE;                // phase 1 drew it; mode 5 retests it
        } else {
            // mode 5: the age mode 2 gave its cluster. A block of a cluster whose elements are never tested,
            // phase 1 having drawn it whole, has nothing to retest: its elements stay in the set (age 0).
            uint first = rng.x + blk * 64u;
            bool whole = (msh && valid) || untested && valid && set_block_whole(L.vin[3u * k + 1u], L.vin[3u * k + 2u], first < rng.y ? min(rng.y - first, 64u) : 0u, v.vis_keep);
            nb = vis && !whole ? 1u : 0u;
            // with the roots' set: kept while its instance is in it; an instance not seen this raster (its clusters
            // not tested, their ages not written) whose cluster leaves the set marks it out, so that an age under
            // vis_keep is a cluster in the set
            // ... and its copy (cull_copies: tested every raster; an instance of a copy not seen not visited)
            bool rc_on = v.root_cull != 0u && b.p->fate != nullptr;
            uint rw = rc_on ? b.p->fate[inst] : 0u;
            uint cg  = b.p->copy_mode == COPY_GROUPS ? ig_group(v)[b.p->inst_work_offset + inst] : inst / max(b.p->mols_per_copy, 1u);
            uint cwd = rc_on ? copy_word(v)[b.p->copy_work_offset + cg] : 0u;
            bool root_in = ((rw >> 4) & 15u) < v.vis_keep && ((cwd >> 4) & 15u) < v.vis_keep;
            bool keep = vis && vis_age(L.vbits, i) < v.vis_keep && root_in;
            if (valid && !keep && rc_on && ((rw & 3u) != FATE_SHOWN || (cwd & 3u) != FATE_SHOWN) && blk == 0u)
                InterlockedOr(L.vbits[i >> 3], 15u << ((i & 7u) * 4u));
            uint vk   = wave_append(L.counters + C_VNEW, keep);
            if (keep && vk < L.vis_cap) {
                zb = vk;
                L.vout[3u * vk] = uint4(i, blk, cluster_blocks(rng), 0u);
                L.vout[3u * vk + 1u] = whole ? uint4(0u) : uint4(~0u);      // else every element out (age 15) until found visible
                L.vout[3u * vk + 2u] = whole ? uint4(0u) : uint4(~0u);
            } else if (keep) {
                InterlockedOr(L.vbits[i >> 3], 15u << ((i & 7u) * 4u));     // not held: out of the set
            }
            ey |= E_RETEST;
        }
        // a meshlet's entry: whole, to the compute raster (small), the hardware raster's list or the transparent one
        bool ph2 = mode != 1u;
        {
            bool mtr = b.opacity < 1.0;
            uint nm  = msh && out == OUT_HW && b.opacity > 0.0 ? nb : 0u;
            uint sb  = ph2 ? L.counters[C_MSW1] : 0u;
            uint hb  = ph2 ? L.counters[C_MHW1] : 0u;
            uint ims = wave_reserve(L.counters + (ph2 ? C_MSW2 : C_MSW1), !mtr && msmall ? nm : 0u);
            uint imh = wave_reserve(L.counters + (ph2 ? C_MHW2 : C_MHW1), !mtr && !msmall ? nm : 0u);
            uint imt = wave_reserve(L.counters + C_MTR, mtr ? nm : 0u);
            uint2 me = uint2(local, (slot + 1u) << 20);
            if (nm > 0u) {
                if (mtr)         L.mtr[L.at(L_MTR, imt)] = me;
                else if (msmall) L.msw[L.at(L_MSW, sb + ims)] = me;
                else             L.mhw[L.at(L_MHW, hb + imh)] = me;
            }
            if (msh) nb = 0u;           // nothing for the element cull
        }
        // the entries: a block each, to the element cull (HW) or the compute raster whole (SMALL)
        bool hw  = out == OUT_HW;
        uint vbase = ph2 ? L.counters[C_CVIS1] : 0u;
        uint iv    = wave_reserve(L.counters + (ph2 ? C_CVIS2 : C_CVIS1), hw ? nb : 0u);
        // the compute raster's: spheres' and capsules' apart, each kernel of its own kind alone (raster_clusters_k)
        bool sph   = b.kind == KIND_SPHERES;
        bool tiny  = sph && !hw && rng.y - rng.x <= 8u;          // a block of 8 or fewer: 8 to a group (Lists.crt)
        uint cbase = ph2 ? L.counters[C_CR1] : 0u;
        uint ib    = wave_reserve(L.counters + (ph2 ? C_CR2 : C_CR1), hw || !sph || tiny ? 0u : nb);
        uint tbase = ph2 ? L.counters[C_CRT1] : 0u;
        uint it    = wave_reserve(L.counters + (ph2 ? C_CRT2 : C_CRT1), tiny ? nb : 0u);
        uint kbase = ph2 ? L.counters[C_CRC1] : 0u;
        uint ik    = wave_reserve(L.counters + (ph2 ? C_CRC2 : C_CRC1), hw || sph ? 0u : nb);
        for (uint j = 0u; j < nb; ++j) {
            uint4 en = uint4(local, ey | ((from_set ? blk : j) << 2), zb == ~0u ? ~0u : zb + j, w);
            if (hw)        L.cvis[L.at(L_CVIS, vbase + iv + j)] = en;
            else if (tiny) L.crt[L.at(L_CRT, tbase + it + j)] = en;
            else if (sph)  L.cr[L.at(L_CR, cbase + ib + j)] = en;
            else          L.crc[L.at(L_CRC, kbase + ik + j)] = en;
        }
        if (mode == 5u) {
            // A cluster of the set with more blocks than when it entered (its elements regrouped: md_render_mol's
            // small molecules) has blocks no set entry holds: by its first, drawn and entered as new ones'
            uint nx = vis && blk == 0u ? cluster_blocks(rng) - min(sblocks, cluster_blocks(rng)) : 0u;
            bool keep = vis_age(L.vbits, i) < v.vis_keep;
            uint xb = wave_reserve(L.counters + C_VNEW, keep ? nx : 0u);
            bool held_x = keep && xb + nx <= L.vis_cap;
            uint xv = wave_reserve(L.counters + C_CVIS2, hw ? nx : 0u);
            uint xc = wave_reserve(L.counters + C_CR2, hw || !sph || tiny ? 0u : nx);
            uint xt = wave_reserve(L.counters + C_CRT2, tiny ? nx : 0u);
            uint xk = wave_reserve(L.counters + C_CRC2, hw || sph ? 0u : nx);
            for (uint j = 0u; j < nx; ++j) {
                uint bj = sblocks + j;
                if (held_x) { L.vout[3u * (xb + j)] = uint4(i, bj, cluster_blocks(rng), 0u); L.vout[3u * (xb + j) + 1u] = uint4(~0u); L.vout[3u * (xb + j) + 2u] = uint4(~0u); }
                uint4 en = uint4(local, (ey & ~E_RETEST) | (bj << 2), held_x ? xb + j : ~0u, ~0u);
                if (hw)        L.cvis[L.at(L_CVIS, vbase + xv + j)] = en;
                else if (tiny) L.crt[L.at(L_CRT, tbase + xt + j)] = en;
                else if (sph)  L.cr[L.at(L_CR, cbase + xc + j)] = en;
                else          L.crc[L.at(L_CRC, kbase + xk + j)] = en;
            }
        }
        if (mode == 1u && v.spl_order != 0u) {
            // the visible clusters' depths, for the spline boxes' order
            // (spline_bucket): the nearest as ~bits under max, floats >= 0
            float dn  = WaveActiveMin(hw ? max(-cs.c.z - cs.r, 0.0) : 3.0e38);
            float df  = WaveActiveMax(hw ? max(-cs.c.z + cs.r, 0.0) : 0.0);
            if (WaveIsFirstLane() && dn <= df) {
                ((Atomic<uint>*)(L.counters + C_ZRANGE))->max(~asuint(dn));
                ((Atomic<uint>*)(L.counters + C_ZRANGE + 1u))->max(asuint(df));
            }
        }

        // a cluster's fate counted once: not by the retests, not by mode 2 for the set's, at a set's first block
        bool count = mode != 5u && !(from_set && blk != 0u);
        wave_add(L.counters + C_HIDDEN, hidden);
        wave_add(L.counters + C_OUTSIDE, count && out == OUT_OUTSIDE ? cs.count : 0u);
        wave_add(L.counters + C_LOD, count && out == OUT_LOD ? cs.count : 0u);
        wave_add(L.counters + C_OCCLUDED, count && out == OUT_OCCLUDED ? cs.count : 0u);
        wave_count(L.counters + C_CL_OCC, count && out == OUT_OCCLUDED);
        wave_count(L.counters + C_CL_VIS + (ph2 ? 1u : 0u), count && hw);
    }
}

// The fate of one element, in phase 1 or 2 (tested against the pyramid in
// phase 2 alone: phase 1's are of clusters visible before, drawn whole).
// Every lane of a wave calls this together, those without an element with
// valid false: the wave operations inside run converged. (Divergent wave
// operations are legal, and are where drivers have bugs: lavapipe faulted.)
// Texture handles are read from the root where used (MD_ARGS.hiz), never from
// a copy of the argument struct: on Metal, element occlusion through a copied
// struct never fired (the M4 counted no element occluded where lavapipe did).
//
// Spline parts (SPL 1) are not tested for occlusion one by one (their
// clusters are) and have no compute raster.
// An element's part in its entry (elem_role): drawn as tested (phase 1 draws
// untested), skipped (phase 1, not in its set entry: the retest takes it),
// or tested only (a retest's element phase 1 drew: whether it is still
// visible, for its age). An element is in its set entry while its age is
// under vis_keep: the clusters' hysteresis, so that an element a jitter
// shows in one raster and hides in the next stays in phase 1's pyramid.
static const uint ROLE_DRAW = 0u, ROLE_SKIP = 1u, ROLE_TEST = 2u;
uint elem_age(Lists L, uint w, uint lane) {
    if (w == ~0u) return 15u;
    uint4 ag = L.vin[3u * w + 1u + (lane >> 5)];
    uint  q  = (lane >> 3) & 3u;
    uint  wd = q == 0u ? ag.x : q == 1u ? ag.y : q == 2u ? ag.z : ag.w;
    return (wd >> ((lane & 7u) * 4u)) & 15u;
}
uint elem_role(ViewData v, Lists L, uint4 ent, uint lane, uint phase) {
    bool in_set = ent.w == ~0u || elem_age(L, ent.w, lane) < v.vis_keep;
    if (phase == 1u) return in_set ? ROLE_DRAW : ROLE_SKIP;
    return (ent.y & E_RETEST) != 0u && in_set ? ROLE_TEST : ROLE_DRAW;
}

// An element's age in its new set entry (vout; ~0: none): 0 visible now, else
// one more than in the old (vin; 15 without one). Found against a pyramid of
// nothing (the set was empty), on trial as its cluster (cull_clusters): out
// after one raster not visible. The new entry's ages start at 15, so an AND
// writes it.
void elem_age_write(ViewData v, Lists L, uint4 ent, uint lane, bool visible) {
    if (ent.z == ~0u) return;
    uint na = visible ? (L.vin_n[0] != 0u ? 0u : v.vis_keep - 1u) : min(elem_age(L, ent.w, lane) + 1u, 15u);
    if (na == 15u) return;
    uint  sh = (lane & 7u) * 4u;
    uint* wd = (uint*)(L.vout + 3u * ent.z + 1u) + (lane >> 3);
    ((Atomic<uint>*)wd)->and(~(15u << sh) | (na << sh));
}

void element_pass<let SPL : int>(BatchData* batches, ViewData v, Lists L, uint phase, bool state_only, bool valid, uint slot, uint inst, uint e, bool plain,
                                 uint role, uint4 entry, uint lane) {
    if (role == ROLE_SKIP) valid = false;
    Geo   g;
    g.ok = false; g.faded = false; g.kind = 0u; g.st = 0u; g.a = float3(0.0); g.b = float3(0.0); g.r = 0.0; g.rr = float2(0.0);
    uint ent = 0u;                      // the list entry: global work index
    bool hw_only = false;               // triangles, dashed or shaped capsules: no compute raster
    bool tr = false;                    // transparent: the K-buffer's lists
    bool joined = false;                // a joint whose stick's round end is drawn (joints)
    if (valid) {
        Batch b = batch_inst(batches, slot, inst);
        ent = b.work_offset + inst * b.count + e;
        tr  = b.opacity < 1.0;
        hw_only = tr || b.kind == KIND_TRIANGLES || (b.flags & (F_DASHED | F_SHAPED)) != 0u;
        // the fade: not for the state lists, which do not depend on the
        // camera (the mask's raster applies it), nor in a cluster it does
        // not touch (plain)
        bool fade = !state_only && !plain;
        if (SPL != 0) g = b.kind == KIND_POLYGONS ? poly_geo(v, b, inst, e, fade) : spline_geo(v, b, inst, e, fade);
        else          g = element_geo(v, b, inst, e, fade);
        // a spline's control point subsampling drops (spl_kept): as its level of detail, before its part is made
        if (SPL != 0 && g.ok && !state_only && spl_strided(v, b) && !spl_kept(v, b, inst, e)) { g.ok = false; g.faded = true; }
        if (b.opacity <= 0.0) g.ok = false;            // wholly transparent: not drawn
        joined = SPL == 0 && !state_only && g.ok && b.kind == KIND_SPHERES && b.joint_slot != 0u && test_bit(b.joint_bits, inst * b.count + e);
    }
    uint  out = valid ? OUT_HIDDEN : OUT_NONE;
    bool  off = false;                  // outside the frustum (not between pixel centres)
    if (g.faded) {
        out = OUT_LOD;
    } else if (g.ok) {
        Bounds bd = geo_bounds(v, g);
        float ext = max(bd.pmax.x - bd.pmin.x, bd.pmax.y - bd.pmin.y) - 2.0;     // without the pad
        int4  rp  = reach_px(v, bd);
        off = bd.outside;
        if (bd.outside || (!bd.near_clip && ext <= v.small_px && (rp.z < rp.x || rp.w < rp.y))) {
            out = OUT_OUTSIDE;          // off screen, or between pixel centres: no pixel to draw
        } else if (SPL == 0 && !state_only && phase == 2u && v.occlusion != 0u && ext > v.occl_min_px && hiz_occluded(v, MD_ARGS.hiz, bd)) {
            out = OUT_OCCLUDED;
        } else {
            out = (SPL == 0 && v.compute_raster != 0u && !bd.near_clip && ext <= v.small_px && !hw_only) ? OUT_SMALL : OUT_HW;
        }
        // a joint drawn by its sticks' round ends is not drawn (the state lists keep it): its sticks' pixels there,
        // in either raster, take its id (capsule_fs, raster_small)
        if (joined && (out == OUT_HW || out == OUT_SMALL)) out = OUT_HIDDEN;
    }
    // its age in the new set (phase 2): seen unless occluded, faded or off screen (between pixel centres, a
    // jitter may put a centre in it; hidden, phase 1 finds it so at the cost of a test); a retest's element phase
    // 1 drew is no more than tested
    if (!state_only && phase == 2u && valid) elem_age_write(v, L, entry, lane, out != OUT_OCCLUDED && out != OUT_LOD && !off);
    if (role == ROLE_TEST) out = OUT_NONE;
    if (SPL != 0) {
        bool poly = g.kind == 3u;
        if (state_only) {
            bool want = g.ok && g.st != 0u;
            uint is2 = wave_append(L.counters + C_STS, want && !poly);
            uint is3 = wave_append(L.counters + C_STP, want && poly);
            if (want) { if (poly) L.st3[L.at(L_ST3, is3)] = ent; else L.st2[L.at(L_ST2, is2)] = ent; }
            return;
        }
        uint base2 = phase == 2u ? L.counters[C_HWS1] : 0u;
        uint base3 = phase == 2u ? L.counters[C_HWP1] : 0u;
        uint ih2 = wave_append(L.counters + (phase == 2u ? C_HWS2 : C_HWS1), out == OUT_HW && !poly);
        uint ih3 = wave_append(L.counters + (phase == 2u ? C_HWP2 : C_HWP1), out == OUT_HW && poly);
        // a spline part past hw2's entries (its records' list, the costly one, at its most): into hw2x, drawn
        // without a record, rather than lost
        bool over = out == OUT_HW && !poly && base2 + ih2 >= L.cap(L_HW2);
        uint basex = phase == 2u ? L.counters[C_HWSX1] : 0u;
        uint ihx = wave_append(L.counters + (phase == 2u ? C_HWSX2 : C_HWSX1), over);
        if (over) L.hw2x[L.at(L_HW2X, basex + ihx)] = ent;
        else if (out == OUT_HW) { if (poly) L.hw3[L.at(L_HW3, base3 + ih3)] = ent; else L.hw2[L.at(L_HW2, base2 + ih2)] = ent; }
        // a spline part's record and boxes: spline_records, after this pass
        wave_count(L.counters + C_OUTSIDE, out == OUT_OUTSIDE);
        wave_count(L.counters + C_LOD,     out == OUT_LOD);
        return;
    }
    uint k = g.kind;
    if (state_only) {
        bool want = g.ok && g.st != 0u && !tr;          // transparent surfaces are not marked
        uint is0 = wave_append(L.counters + C_ST + 0u, want && k == 0u);
        uint is1 = wave_append(L.counters + C_ST + 1u, want && k == 1u);
        uint is4 = wave_append(L.counters + C_STT, want && k == 4u);
        if (want) { if (k == 0u) L.st0[L.at(L_ST0, is0)] = ent; else if (k == 4u) L.st4[L.at(L_ST4, is4)] = ent; else L.st1[L.at(L_ST1, is1)] = ent; }
        return;
    }
    uint hw_base0 = phase == 2u ? L.counters[C_HW1 + 0u] : 0u;
    uint hw_base1 = phase == 2u ? L.counters[C_HW1 + 1u] : 0u;
    uint hw_base4 = phase == 2u ? L.counters[C_HWT1] : 0u;
    uint c_hw = phase == 2u ? C_HW2 : C_HW1;
    bool ohw = out == OUT_HW && !tr;
    uint ih0 = wave_append(L.counters + c_hw + 0u, ohw && k == 0u);
    uint ih1 = wave_append(L.counters + c_hw + 1u, ohw && k == 1u);
    uint ih4 = wave_append(L.counters + (phase == 2u ? C_HWT2 : C_HWT1), ohw && k == 4u);
    if (ohw) { if (k == 0u) L.hw0[L.at(L_HW0, hw_base0 + ih0)] = ent; else if (k == 4u) L.hw4[L.at(L_HW4, hw_base4 + ih4)] = ent; else L.hw1[L.at(L_HW1, hw_base1 + ih1)] = ent; }
    // the transparent ones: one list a kind over both phases, drawn after them
    bool thw = out == OUT_HW && tr;
    uint it0 = wave_append(L.counters + C_TR + 0u, thw && k == 0u);
    uint it1 = wave_append(L.counters + C_TR + 1u, thw && k == 1u);
    uint it4 = wave_append(L.counters + C_TR + 2u, thw && k == 4u);
    if (thw) { if (k == 0u) L.tr0[L.at(L_TR0, it0)] = ent; else if (k == 4u) L.tr4[L.at(L_TR4, it4)] = ent; else L.tr1[L.at(L_TR1, it1)] = ent; }

    uint sm_base = phase == 2u ? L.counters[C_SMALL1] : 0u;
    uint ism = wave_append(L.counters + (phase == 2u ? C_SMALL2 : C_SMALL1), out == OUT_SMALL);
    if (out == OUT_SMALL) L.small[L.at(L_SMALL, sm_base + ism)] = ent;

    // hidden elements were counted with their cluster
    wave_count(L.counters + C_OUTSIDE,  out == OUT_OUTSIDE);
    wave_count(L.counters + C_LOD,      out == OUT_LOD);
    wave_count(L.counters + C_OCCLUDED, out == OUT_OCCLUDED);
}

// Uniform grid-stride iteration: the group's first item advances for all its
// lanes together, so a lane past the end still takes part (valid false)
uint group_start(uint3 tid, uint gi) { return tid.x - gi; }

// Elements. mode 1: of the clusters phase 1 drew. mode 4: of those phase 2
// drew. mode 3: the state lists, from the clusters of the state pass.
//
// For the clusters, a group takes up to 64 of them (cluster_span) and its
// threads walk all their elements together (a prefix sum of the sizes, then a
// binary search per element): a cluster of 40 no longer leaves 24 lanes idle,
// nor one of 70 a second round of 58.
groupshared uint4 gc_cl[64];        // slot, instance, first element, plain
groupshared uint4 gc_en[64];        // the entry
groupshared uint  gc_inc[64];       // inclusive prefix of the sizes

void cull_body<let SPL : int>(uint3 tid, uint3 gid, uint gi) {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    Lists    L = lists_at(a.lists);
    uint mode = a.mode;
    uint4* src  = mode == 3u ? L.cst : L.cvis;
    uint   phase = mode == 4u ? 2u : 1u;
    uint2  hc   = mode == 3u ? uint2(min(L.counters[C_CST], L.cap(L_CST)), 0u)
                             : held(L.counters[C_CVIS1], L.counters[C_CVIS2], L.cap(L_CVIS), mode == 4u ? 2u : 1u);
    uint   base = hc.y;
    uint   n    = hc.x;
    uint   span   = cluster_span(n);
    uint   groups = cluster_groups(n);
    if (SPL != 0) {
        // The heavy kinds' clusters are a few runs in a list of every kind's,
        // so spans of it (below) gave a few groups all their parts, in rounds
        // of 64 on one core each, while the rest found none (on the GTX 1060
        // 6NCL's rings in licorice: 0.25 ms of which 0.01 the walk). Here a
        // group takes a cluster at a time, every lane the same (no shared
        // arrays, no barriers), the groups striding the list: a run of heavy
        // clusters goes to as many groups.
        // Their parts are not tested for occlusion one by one: phase 1 draws a
        // set entry's all, a retest none.
        for (uint ci = gid.x; ci < n; ci += groups) {
            uint4 ent  = src[base + ci];
            uint  slot = (ent.y >> 20) - 1u;
            Batch b    = batch_at(a.batches, slot);
            if (!kind_taken<SPL>(b.kind)) continue;
            if (phase == 2u && (ent.y & E_RETEST) != 0u) continue;
            uint  inst = ent.x / max(b.cluster_count, 1u);
            uint2 rng  = cluster_range(b, ent.x - inst * b.cluster_count);
            uint  e    = rng.x + entry_block(ent) * 64u + gi;   // uniform: element_pass has wave operations
            element_pass<SPL>(a.batches, v, L, phase, mode == 3u, e < rng.y, slot, inst, e, (ent.y & E_PLAIN) != 0u, ROLE_DRAW, ent, gi);
        }
        return;
    }
    for (uint c0 = gid.x * span; c0 < n; c0 += groups * span) {
        uint  ci  = c0 + gi;
        uint4 cl  = uint4(0u);
        uint4 en  = uint4(0u, 0u, ~0u, ~0u);
        uint  cnt = 0u;
        if (gi < span && ci < n) {
            en = src[base + ci];
            uint  slot  = (en.y >> 20) - 1u;
            Batch b     = batch_at(a.batches, slot);
            uint  inst  = en.x / max(b.cluster_count, 1u);
            uint  c     = en.x - inst * b.cluster_count;
            uint2 rng   = cluster_range(b, c);
            uint  first = rng.x + entry_block(en) * 64u;
            cl  = uint4(slot, inst, first, en.y & E_PLAIN);
            cnt = kind_taken<SPL>(b.kind) && first < rng.y ? min(rng.y - first, 64u) : 0u;     // the other kernel's: none here
        }
        gc_cl[gi]  = cl;
        gc_en[gi]  = en;
        gc_inc[gi] = cnt;
        GroupMemoryBarrierWithGroupSync();
        for (uint off = 1u; off < 64u; off <<= 1u) {
            uint x = gi >= off ? gc_inc[gi - off] : 0u;
            GroupMemoryBarrierWithGroupSync();
            gc_inc[gi] += x;
            GroupMemoryBarrierWithGroupSync();
        }
        uint total = gc_inc[63];
        for (uint k0 = 0u; k0 < total; k0 += 64u) {         // uniform: element_pass has wave operations
            uint k = k0 + gi;
            bool valid = k < total;
            uint lo = 0u, hi = 63u;                         // the first cluster with gc_inc > k
            while (lo < hi) { uint mid = (lo + hi) >> 1; if (gc_inc[mid] > k) hi = mid; else lo = mid + 1u; }
            uint4 c    = gc_cl[lo];
            uint4 en   = gc_en[lo];
            uint  lane = k - (lo > 0u ? gc_inc[lo - 1u] : 0u);
            uint  e    = c.z + lane;
            uint  role = valid && mode != 3u ? elem_role(v, L, en, lane, phase) : ROLE_DRAW;
            element_pass<SPL>(a.batches, v, L, phase, mode == 3u, valid, c.x, c.y, e, c.w != 0u, role, en, lane);
        }
        GroupMemoryBarrierWithGroupSync();                  // the arrays are free for the next 64
    }
}

[shader("compute")]
[numthreads(64, 1, 1)]
void cull(uint3 tid : SV_DispatchThreadID, uint3 gid : SV_GroupID, uint gi : SV_GroupIndex) { cull_body<0>(tid, gid, gi); }

// The records of the spline parts a cull_heavy pass listed (hw2, phase a.mode:
// [0, C_HWS1) or [C_HWS1, C_HWS1 + C_HWS2)), and a box per group of each one's
// pieces. In cull_heavy they took the kernel 128 registers and 600 bytes of
// local memory a thread (spline_box's arrays, the part's 41 values) for the
// few lanes that drew a part, and the part was made twice there (spline_geo's
// bounds, then the record's): here once, every lane a part. A fixed grid of
// SPLINE_RECORD_GROUPS, the count being the GPU's.
static const uint SPLINE_RECORD_GROUPS = 256u;     // md_render.c's

[shader("compute")]
[numthreads(64, 1, 1)]
void spline_records(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    Lists    L = lists_at(a.lists);
    uint* counters = L.counters;
    uint  phase = a.mode;
    uint2 hp    = held(counters[C_HWS1], counters[C_HWS2], L.cap(L_HW2), phase);
    uint  lo    = hp.y;
    uint  hi    = hp.y + hp.x;
    bool  order = phase == 1u && v.spl_order != 0u;
    for (uint i0 = lo + group_start(tid, gi); i0 < hi; i0 += 64u * SPLINE_RECORD_GROUPS) {
        uint i  = i0 + gi;
        uint ng = 0u;
        if (i < hi) {
            Elem       el = decode_work(a.batches, v.batch_count, L.hw2[i]);
            Batch      b  = batch_inst(a.batches, el.slot, el.inst);
            // the part as the cull took it (its fade: none in a cluster it does not touch)
            SplinePart sp = spline_part(v, b, el.inst, el.e, true);
            Geo        g;
            g.ok = true; g.faded = false; g.kind = 2u; g.fa = float3(0.0); g.fb = float3(0.0); g.rr = float2(0.0);
            g.st = attr_state(b, attr_of(b, b.index[el.e] & SPLINE_POINT));
            spline_bounds(sp, g.a, g.b, g.r);
            uint       n  = spline_pieces(v, sp, g);
            uint       sl[8], sxy[16];
            SplineBox  bx = spline_box(sp, n, sl, sxy);
            spline_record_write(L, i, bx, sl, sxy, n, g.st, sp);
            // the resolve finds it, and its neighbours, by its element (spl_resolve_part)
            if (spl_strided(v, b)) L.smap[b.spl_base + el.inst * b.count + el.e] = uint2(i + 1u, sp.nb);
            // the frames at its pieces' ends, where the buffer holds them (C_SECT counts the asked: md_render.c
            // grows the buffer to the count of a frame before); r[3].w: the first, ~0 for none
            // (spline_sections makes them, a thread each: here each slot's owner, in its first float4's w, ~0 for
            // the slots of a part that does not fit)
            uint base = ((Atomic<uint>*)(counters + C_SECT))->add(n + 1u);
            bool held = base + n + 1u <= L.sect_cap;
            for (uint k = 0u; k <= n && base + k < L.sect_cap; ++k) L.hw2s[SPLINE_SECTION * (base + k)].w = asfloat(held ? i : ~0u);
            if (!held) base = ~0u;
            L.hw2b[SPLINE_RECORD * i + 3u].w = asfloat(base);
            ng = spline_groups(v, n);
            if (base == ~0u) {
                // its boxes into the fallback's list, drawn after the others by spline_full_fs
                uint fbase = phase == 2u ? counters[C_HWSF1] : 0u;
                uint f     = ((Atomic<uint>*)(counters + (phase == 2u ? C_HWSF2 : C_HWSF1)))->add(ng);
                for (uint j = 0u; j < ng; ++j) L.hw2f[L.at(L_HW2F, fbase + f + j)] = (i << 4) | j;
                ng = 0u;
            } else if (order) {
                // its boxes go out by depth (spline_order); here, their count
                uint bk = spline_bucket(v, L, -bx.c.z);
                L.hw2b[SPLINE_RECORD * i + 2u].w = asfloat(bk);
                ((Atomic<uint>*)(counters + C_BKT + bk))->add(ng);
            }
        }
        // and a box per group of its pieces (converged: every lane reserves)
        if (!order) {
            uint gbase = phase == 2u ? counters[C_HWSG1] : 0u;
            uint ig    = wave_reserve(counters + (phase == 2u ? C_HWSG2 : C_HWSG1), ng);
            for (uint j = 0u; j < ng; ++j) L.hw2g[L.at(L_HW2G, gbase + ig + j)] = (i << 4) | j;
        }
    }
}

// The sections spline_records asked for, a thread each (a part's n + 1 in
// one lane, in turn, took it 1.6 ms of 6NCL's whole cartoon on the GTX 1060):
// phase a.mode's, [0, C_SECT_P1) or [C_SECT_P1, C_SECT), those the buffer
// holds. A slot's owner (its first float4's w) is its record; ~0: none.
[shader("compute")]
[numthreads(64, 1, 1)]
void spline_sections(uint3 tid : SV_DispatchThreadID) {
    Args  a = MD_ARGS;
    Lists L = lists_at(a.lists);
    uint* counters = L.counters;
    uint  cap = L.sect_cap;
    uint  lo  = a.mode == 2u ? min(counters[C_SECT_P1], cap) : 0u;
    uint  hi  = min(a.mode == 2u ? counters[C_SECT] : counters[C_SECT_P1], cap);
    for (uint q = lo + tid.x; q < hi; q += 64u * SPLINE_RECORD_GROUPS) {
        float4* sq = L.hw2s + SPLINE_SECTION * q;
        uint    i  = asuint(sq[0].w);
        if (i == ~0u) continue;
        float4* rc = L.hw2b + SPLINE_RECORD * i;
        uint    n  = asuint(rc[0].w);
        uint    k  = q - asuint(rc[3].w);
        SplinePart sp = spline_record_part(L, i);
        spline_section_write(sq, spline_piece_frame(sp, k, n, spline_width_rate(sp)));
    }
}

[shader("compute")]
[numthreads(64, 1, 1)]
void cull_heavy(uint3 tid : SV_DispatchThreadID, uint3 gid : SV_GroupID, uint gi : SV_GroupIndex) { cull_body<1>(tid, gid, gi); }

// finalize's indirect arguments: a draw (vertices, instances (n.x), first instance (n.y)), an indexed one (indices,
// instances, first instance), a grid of n groups (at most 65535)
void put_draw(uint* p, uint verts, uint2 n)  { p[0] = verts; p[1] = n.x; p[2] = 0u; p[3] = n.y; }
void put_idraw(uint* p, uint idx, uint2 n)   { p[0] = idx; p[1] = n.x; p[2] = 0u; p[3] = 0u; p[4] = n.y; }
void put_grid(uint* p, uint n)               { p[0] = min(n, 65535u); p[1] = 1u; p[2] = 1u; }
// ... n.x triangles of an index buffer, from triangle n.y on
void put_tris(uint* p, uint2 n)              { p[0] = 3u * n.x; p[1] = 1u; p[2] = 3u * n.y; p[3] = 0u; p[4] = 0u; }

// The indirect commands and grids made of the counts. One thread.
//   11: after the phase 1 cluster cull: element grid, the set's size (C_VSET)
//   12: after the phase 1 element cull: draws, small grid
//   21: after the phase 2 cluster cull: element grid, the new set's count and grid (vout_n)
//   22: after the phase 2 element culls: draws, small grid
//   31: after the state cluster pass: its element grid
//   32: after the state element pass: the state draws
[shader("compute")]
[numthreads(1, 1, 1)]
void finalize(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint* c = a.lists->counters;
    Lists L = lists_at(a.lists);
    uint mode = a.mode;
    if (mode == 41u) {      // after cull_roots, phase 2: a group a record of the clusters of the instances seen
        put_grid(c + C_GRID_ROOT, min(c[C_ROOTREC], a.vd.root_rec_cap));
        return;
    }
    if (mode == 42u) {      // after cull_copies, phase 2: a group a record of the instances of the copies seen
        put_grid(c + C_GRID_COPY, min(c[C_COPYREC], a.vd.copy_rec_cap));
        return;
    }
    if (mode == 11u || mode == 21u || mode == 31u) {
        uint n = mode == 31u ? min(c[C_CST], L.cap(L_CST)) : held(c[C_CVIS1], c[C_CVIS2], L.cap(L_CVIS), mode == 21u ? 2u : 1u).x;
        put_grid(c + (mode == 31u ? C_GRID_CST : C_GRID_CVIS + (mode == 21u ? 4u : 0u)), cluster_groups(n));
        if (mode == 11u && a.vd.occlusion != 0u) c[C_VSET] = min(L.vin_n[0], L.vis_cap);
        if (mode == 21u) {
            // the set phase 2 made, and a thread an entry, for the next raster's phase 1
            uint nv = min(c[C_VNEW], L.vis_cap);
            L.vout_n[0] = nv;
            put_grid(L.vout_n + 1u, (nv + 63u) / 64u);
        }
        return;
    }
    if (mode == 32u) {      // the state lists' draws
        put_draw (c + C_STCMD,    4u,  uint2(min(c[C_ST], L.cap(L_ST0)), 0u));        // spheres: a strip of 4
        put_idraw(c + C_STICMD,   6u,  uint2(min(c[C_ST + 1u], L.cap(L_ST1)), 0u));   // capsules: indexed, a quad
        put_idraw(c + C_STICMDS,  36u, uint2(min(c[C_STS], L.cap(L_ST2)), 0u));       // spline parts: boxes
        put_idraw(c + C_STICMDP,  36u, uint2(min(c[C_STP], L.cap(L_ST3)), 0u));       // polygons: boxes too
        put_draw (c + C_STCMDT,   3u,  uint2(min(c[C_STT], L.cap(L_ST4)), 0u));       // triangles: themselves
        return;
    }
    uint phase = mode == 12u ? 1u : 2u;
    if (phase == 1u) c[C_SECT_P1] = c[C_SECT];     // spline_sections' ranges
    if (phase == 1u && a.vd.spl_order != 0u) {
        // the spline boxes by depth: where each bucket starts, their count,
        // and a thread a part to put them there (spline_order)
        uint o = 0u, nb = min(a.vd.spl_order, SPLINE_BUCKETS);
        for (uint k = 0u; k < nb; ++k) { c[C_BKO + k] = o; o += c[C_BKT + k]; }
        c[C_HWSG1] = o;
        put_grid(c + C_GRID_ORD, (min(c[C_HWS1], L.cap(L_HW2)) + 63u) / 64u);
    }
    // each list's draw of this phase, of what it holds (held): its instances, its first
    uint p4 = (phase - 1u) * 4u, p5 = (phase - 1u) * 5u;
    put_draw (c + C_CMD + 2u * p4, 4u,  held(c[C_HW1],      c[C_HW2],      L.cap(L_HW0),  phase));  // spheres: a strip of 4 (sphere_vs)
    put_idraw(c + C_ICMD + p5,     6u,  held(c[C_HW1 + 1u], c[C_HW2 + 1u], L.cap(L_HW1),  phase));  // capsules: a quad (6 indices, 4 corners)
    put_idraw(c + C_ICMDS + p5,    36u, held(c[C_HWSG1],    c[C_HWSG2],    L.cap(L_HW2G), phase));  // spline parts: a box per group of pieces (hw2g)
    put_idraw(c + C_ICMDSF + p5,   36u, held(c[C_HWSF1],    c[C_HWSF2],    L.cap(L_HW2F), phase));  // ... without sections (hw2f)
    put_idraw(c + C_ICMDSX + p5,   36u, held(c[C_HWSX1],    c[C_HWSX2],    L.cap(L_HW2X), phase));  // ... without records (hw2x)
    put_idraw(c + C_ICMDP + p5,    36u, held(c[C_HWP1],     c[C_HWP2],     L.cap(L_HW3),  phase));  // polygons: boxes too
    put_draw (c + C_CMDT + p4,     3u,  held(c[C_HWT1],     c[C_HWT2],     L.cap(L_HW4),  phase));  // triangles: three corners each
    // the transparent ones, of both phases so far: the last phase's are drawn
    put_draw (c + C_TRCMD,       4u, uint2(min(c[C_TR], L.cap(L_TR0)), 0u));
    put_idraw(c + C_TRCMD + 4u,  6u, uint2(min(c[C_TR + 1u], L.cap(L_TR1)), 0u));
    put_draw (c + C_TRCMD + 12u, 3u, uint2(min(c[C_TR + 2u], L.cap(L_TR4)), 0u));
    // the triangles again, over tri_index
    uint2 ht = held(c[C_HWT1], c[C_HWT2], L.cap(L_HW4), phase);
    uint  tt = min(c[C_TR + 2u], L.cap(L_TR4));
    put_tris(c + C_ICMDT + p5,  ht);
    put_tris(c + C_ICMDT + 10u, uint2(tt, L.cap(L_HW4) + 1u));
    put_grid(c + C_GRID_TRI + p4, (ht.x + 63u) / 64u);
    put_grid(c + C_GRID_TRI + 8u, (tt + 63u) / 64u);
    // the compute raster's grids: the small elements a thread each, the small clusters' blocks a group each, the
    // tiny ones' 8 a group
    uint ns = held(c[C_SMALL1], c[C_SMALL2], L.cap(L_SMALL), phase).x;
    uint nb = held(c[C_CR1],    c[C_CR2],    L.cap(L_CR),    phase).x;
    uint nt = held(c[C_CRT1],   c[C_CRT2],   L.cap(L_CRT),   phase).x;
    uint nk = held(c[C_CRC1],   c[C_CRC2],   L.cap(L_CRC),   phase).x;
    put_grid(c + C_GRID_SMALL + p4, (ns + 63u) / 64u);
    put_grid(c + C_GRID_CR + p4,    nb);
    put_grid(c + C_GRID_CRT + p4,   (nt + 7u) / 8u);
    put_grid(c + C_GRID_CRC + p4,   nk);
    // the meshlets: the compute raster's a group each; the hardware's and the transparent ones an instance each of 64
    // triangles (meshlet_vs), drawn from their first
    uint2 hm = held(c[C_MSW1], c[C_MSW2], L.cap(L_MSW), phase);
    uint2 hh = held(c[C_MHW1], c[C_MHW2], L.cap(L_MHW), phase);
    uint  tm = min(c[C_MTR], L.cap(L_MTR));
    put_grid(c + C_GRID_MSW + p4, hm.x);
    put_draw(c + C_CMDMV + p4,  3u * MESHLET_TRIS, hh);
    put_draw(c + C_CMDMV + 8u,  3u * MESHLET_TRIS, uint2(tm, L.cap(L_MHW) + 1u));
    // and its merge, drawn when this phase has small elements
    put_draw(c + C_CMDM + p4, 3u, uint2(ns + nb + nk + nt + hm.x > 0u ? 1u : 0u, 0u));
}

// ---------------------------------------------------------------------------
// Compute raster of small primitives
// ---------------------------------------------------------------------------

// 64-bit atomic max without a return value: Metal has only that form for
// 64-bit integers (atomic_max_explicit on atomic_ulong, Apple8+), and Slang's
// Atomic<uint64_t>.max() lowers to the fetching one there.
void atomic_max_u64(uint64_t* p, uint64_t v) {
    __target_switch {
    case metal:
        __intrinsic_asm "atomic_max_explicit((device atomic_ulong*)($0), $1, memory_order_relaxed)";
    default:
        ((Atomic<uint64_t>*)p)->max(v);
    }
}

// Tried and reverted: the cull drawing the smallest itself, in the lane that
// held each (2e9685c8, rectangles up to 9 pixels): on the 1060 at 10M
// licorice near its pass took 32 ms where cull and this pass took 12 + 21,
// the frame 53 ms against 48; with the code there and unused the cull was
// slower still. Nor did the shapes by their projection in place of a ray a
// pixel buy anything there (tried and removed): this pass is bound by its
// elements and their atomics, not by its pixels' arithmetic.
//
// Every pixel a small primitive can cover is tested against the exact shape,
// with the same ray and intersection as the fragment stages, and the nearest
// wins by a 64-bit max of (depth, index into the small list). Depth bits
// compare as unsigned because depths are non-negative.
//
// A group takes 64 primitives and shares out all their pixels among its 64
// threads (a prefix sum of the pixel counts, then a binary search per pixel),
// so a lane with a large primitive does not hold up 63 with small ones. The
// pixels are those whose centre the jittered shape can reach (reach_px: the
// exact rectangle widened by this raster's jitter). A pixel already holding a
// nearer depth skips the atomic (the read is a plain one; a stale value only
// costs an atomic that changes nothing).
groupshared float4 gs_a[64];        // a, radius
groupshared float4 gs_b[64];        // b, kind
groupshared uint4  gs_box[64];      // x0, y0, width, what the pixels' entries name (small_name)
groupshared uint   gs_inc[64];      // inclusive prefix of the pixel counts
groupshared float  gs_dn[64];       // the depth of its nearest point (Bounds.dnear): a pixel holding a nearer one is skipped

// What a pixel's entry names (vis64's low 32 bits, but for a joint's end in
// the top two): an index into the small list, or (bit 29) a block of
// raster_clusters' list << 6 | the element's lane in it (merge_fs)
static const uint SMALL_BLOCK = 1u << 29;
uint small_name_block(uint block, uint lane) { return SMALL_BLOCK | (block << 6) | lane; }

// One primitive of the group, its pixels' share made ready: its shape in
// gs_a, gs_b, its rectangle of pixel centres in gs_box, and their count (the
// returned value, 0: none). Its 8 x 8 tiles are marked for the resolve by the
// group (small_tiles).
uint small_prepare(ViewData v, Batch b, Geo g, Bounds bd, uint e, uint name, int W, int H,
                   out float4 ga, out float4 gb, out uint4 box) {
    ga  = float4(0.0);
    gb  = float4(0.0);
    box = uint4(0u, 0u, 1u, name);
    int4 rp = reach_px_jittered(v, bd);
    int2 p0 = max(rp.xy, int2(0));
    int2 p1 = min(rp.zw, int2(W - 1, H - 1));
    if (p1.x < p0.x || p1.y < p0.y) return 0u;
    uint w = uint(p1.x - p0.x + 1), h = uint(p1.y - p0.y + 1);
    box = uint4(uint(p0.x), uint(p0.y), w, name);
    // a joint capsule's ends at its points (joint_ends): its pixels on their balls are the joints'
    uint jf = 0u;
    if (g.kind != 0u && b.joint_slot != 0u) {
        uint2  pp = capsule_pair(b, e);
        float3 l0 = load_pos(b, pp.x), l1 = load_pos(b, pp.y);
        bool   split;
        capsule_images(b, l0, l1, split);
        jf = joint_ends(b, split);
    }
    ga = float4(g.a, g.r);
    gb = float4(g.b, float(g.kind + 2u * jf));     // w: the kind (0 sphere, 1 capsule), twice the ends
    return w * h;
}

// An 8 x 8 tile of the compute raster's marked for the resolve (resolve_small), listed the first time
void small_mark(uint tx, uint ty, int W, int H, uint* ctiles, uint* counters) {
    uint tw = (uint(W) + 7u) / 8u, words = (tw * ((uint(H) + 7u) / 8u) + 31u) / 32u;
    uint t   = ty * tw + tx;
    uint old = ((Atomic<uint>*)(ctiles + (t >> 5)))->or(1u << (t & 31u));
    if ((old & (1u << (t & 31u))) == 0u) {
        uint k = ((Atomic<uint>*)(counters + C_CTILES))->add(1u);
        ctiles[words + k] = tx | (ty << 16);
    }
}

// The group's primitives' tiles (their rectangles in gs_box, this lane's
// count cnt) marked: where they lie within 16 x 16 tiles, as a mask in
// groupshared memory first and then each tile once; else each primitive's
// own. A primitive's tiles were each an atomic of its own on words its
// neighbours in the group shared. Whether the group has any pixels, the same
// in every lane. Every lane calls it; it ends with the arrays free.
groupshared uint gs_tbox[4];        // the tiles' union: x0, y0, x1, y1
groupshared uint gs_tmask[8];       // 16 x 16 tiles from (x0, y0)

bool small_tiles(uint gi, uint cnt, int W, int H, uint* ctiles, uint* counters) {
    if (gi == 0u) { gs_tbox[0] = 0xFFFFFFFFu; gs_tbox[1] = 0xFFFFFFFFu; gs_tbox[2] = 0u; gs_tbox[3] = 0u; }
    if (gi < 8u) gs_tmask[gi] = 0u;
    GroupMemoryBarrierWithGroupSync();
    uint4 bx  = gs_box[gi];
    uint  tx0 = bx.x >> 3, ty0 = bx.y >> 3;
    uint  tx1 = cnt > 0u ? (bx.x + bx.z - 1u) >> 3 : 0u, ty1 = cnt > 0u ? (bx.y + cnt / bx.z - 1u) >> 3 : 0u;
    if (cnt > 0u) {
        InterlockedMin(gs_tbox[0], tx0);
        InterlockedMin(gs_tbox[1], ty0);
        InterlockedMax(gs_tbox[2], tx1);
        InterlockedMax(gs_tbox[3], ty1);
    }
    GroupMemoryBarrierWithGroupSync();
    uint ux0 = gs_tbox[0], uy0 = gs_tbox[1];
    bool any   = ux0 != 0xFFFFFFFFu;
    bool local = any && gs_tbox[2] - ux0 < 16u && gs_tbox[3] - uy0 < 16u;
    if (cnt > 0u) {
        for (uint ty = ty0; ty <= ty1; ++ty) {
            for (uint tx = tx0; tx <= tx1; ++tx) {
                if (local) {
                    uint bit = (ty - uy0) * 16u + (tx - ux0);
                    InterlockedOr(gs_tmask[bit >> 5], 1u << (bit & 31u));
                } else {
                    small_mark(tx, ty, W, H, ctiles, counters);
                }
            }
        }
    }
    GroupMemoryBarrierWithGroupSync();
    if (local) {
        for (uint bit = gi; bit < 256u; bit += 64u)
            if (((gs_tmask[bit >> 5] >> (bit & 31u)) & 1u) != 0u) small_mark(ux0 + (bit & 15u), uy0 + (bit >> 4), W, H, ctiles, counters);
    }
    GroupMemoryBarrierWithGroupSync();                  // the arrays are free for the next 64
    return any;
}

// The group's primitives' pixels (small_prepare's, this lane's count cnt)
// shared out among its 64 threads: a prefix sum of the counts, then a binary
// search per pixel. Every lane calls it; it ends with the arrays free.
void small_pixels<let K : int>(ViewData v, uint gi, uint cnt, int W, uint64_t* vis64) {
    uint* depth_words = (uint*)vis64;
    gs_inc[gi] = cnt;
    GroupMemoryBarrierWithGroupSync();
    for (uint off = 1u; off < 64u; off <<= 1u) {
        uint x = gi >= off ? gs_inc[gi - off] : 0u;
        GroupMemoryBarrierWithGroupSync();
        gs_inc[gi] += x;
        GroupMemoryBarrierWithGroupSync();
    }
    uint total = gs_inc[63];
    for (uint k = gi; k < total; k += 64u) {
        uint lo = 0u, hi = 63u;                         // the first e with gs_inc[e] > k
        while (lo < hi) { uint mid = (lo + hi) >> 1; if (gs_inc[mid] > k) hi = mid; else lo = mid + 1u; }
        uint  e     = lo;
        uint  local = k - (e > 0u ? gs_inc[e - 1u] : 0u);
        uint4 bx    = gs_box[e];
        // its row by a float divide: integer division is a routine on the M4 (0.07 ms of
        // phase 1 on H1N1); exact but for at most one either way at these sizes, corrected
        uint  row   = uint(float(local) / float(bx.z));
        row        -= row * bx.z > local ? 1u : 0u;
        row        += local - row * bx.z >= bx.z ? 1u : 0u;
        uint  x     = bx.x + (local - row * bx.z);
        uint  y     = bx.y + row;
        uint  pix   = y * uint(W) + x;
        uint  held  = depth_words[2u * pix + 1u];      // a plain read: a stale value only costs work that changes nothing
        if (held > asuint(gs_dn[e])) continue;         // nearer than any of it already there: no hit to find
        float4 ea   = gs_a[e];
        float4 eb   = gs_b[e];
        Ray   r = pixel_ray(v, float2(float(x), float(y)) + 0.5);
        uint  ek = K == K_SPHERES ? 0u : K == K_CAPSULES ? 1u : uint(eb.w) & 1u, jf = uint(eb.w) >> 1;
        float t;
        if (ek == 0u) t = sphere_hit(r, ea.xyz, ea.w, false);
        else          t = capsule_hit(r, ea.xyz, eb.xyz, ea.w);
        if (t < 0.0) continue;
        float d = clip_depth(v, r.o + r.d * t);
        uint  tag = 0u;                 // a joint's: its end + 1, in the entry's top bits (merge_fs)
        if (ek != 0u) {
            d = capsule_depth(d);
            // a round end at a joint is its sphere where the sphere would take the pixel (capsule_fs' rule)
            float3 ph = r.o + r.d * t;
            float  jr = ea.w * 1.01;
            for (uint k = 0u; k < 2u && tag == 0u; ++k) {
                float3 jc = k == 0u ? ea.xyz : eb.xyz;
                if ((jf & (1u << k)) == 0u || dot(ph - jc, ph - jc) > jr * jr) continue;
                float ts = sphere_hit(r, jc, ea.w, false);
                float ds = clip_depth(v, r.o + r.d * ts);
                if (ts >= 0.0 && ds > d) { d = ds; tag = k + 1u; }
            }
        }
        if (held > asuint(d)) continue;                            // nearer already there
        if ((v.dbg_probe & 4u) != 0u) continue;                    // probe: no atomics
        atomic_max_u64(vis64 + pix, (uint64_t(asuint(d)) << 32) | uint64_t(bx.w | (tag << 30)));
    }
    GroupMemoryBarrierWithGroupSync();                  // the arrays are free for the next 64
}

[shader("compute")]
[numthreads(64, 1, 1)]
void raster_small(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    Lists    L = lists_at(a.lists);
    uint phase = a.mode;
    uint2 hs   = held(L.counters[C_SMALL1], L.counters[C_SMALL2], L.cap(L_SMALL), phase);
    uint n     = hs.x;
    uint base  = hs.y;
    uint stride = grid_threads(n);
    int  W = int(v.viewport.x), H = int(v.viewport.y);
    // the lists read in the loops, loaded once: their atomics would have them
    // reloaded through the record at every element and pixel
    uint64_t* vis64  = L.vis64;
    uint*     small  = L.small;
    uint*     ctiles = L.ctiles;
    uint*     counters = L.counters;
    for (uint i0 = group_start(tid, gi); i0 < n; i0 += stride) {
        uint i   = i0 + gi;
        uint cnt = 0u;
        uint idx = base + i;
        float4 ga = float4(0.0), gb = float4(0.0);
        uint4  box = uint4(0u, 0u, 1u, idx);
        float  dn  = 1.0;
        if (i < n) {
            Elem  el = decode_work(a.batches, v.batch_count, small[idx]);
            Batch b  = batch_inst(a.batches, el.slot, el.inst);
            Geo   g  = element_geo(v, b, el.inst, el.e, fade_again(b, 0u));   // the visibility list
            if (g.ok) {
                Bounds bd = geo_bounds(v, g);
                cnt = small_prepare(v, b, g, bd, el.e, idx, W, H, ga, gb, box);
                dn  = bd.near_clip ? 1.0 : bd.dnear;
            }
        }
        gs_a[gi]   = ga;
        gs_b[gi]   = gb;
        gs_box[gi] = box;
        gs_dn[gi]  = dn;
        if (small_tiles(gi, cnt, W, H, ctiles, counters) && (v.dbg_probe & 2u) == 0u) small_pixels<K_ANY>(v, gi, cnt, W, vis64);
    }
}

// Blocks of 64 elements of the clusters small on screen (cluster_small;
// Lists.cr, phase a.mode's), a group each: its lanes test their elements as
// the element cull would (element_pass: the fade, the frustum, between pixel
// centres), and draw those it would send to the compute raster, whose pixels
// the group shares out as raster_small's. They are in no element list. Each
// lane's part as element_pass's (elem_role): phase 1 draws those in the set
// entry, a retest tests those and draws the others; phase 2 writes their ages
// in the new set (elem_age_write).
// Phase 2 tests each element against the pyramid as element_pass does, and
// draws those not behind it, but the set keeps more than those seen: a wave
// of 32 elements with 4 seen or more is of a surface, and keeps them all.
// With only those seen kept (about 15 a block of 64 on H1N1's overview),
// phase 1 drew a surface full of holes, whose pyramid occluded half the
// clusters a whole one does (one empty pixel makes every coarser texel above
// it far). With every element of a kept cluster in the set, the overview
// gained 1.6 ms but a close-up lost 1.6 ms, phase 1 drawing 1.9M spheres the
// capsid's large ones hide. H1N1 (frame ms, overview / close-up at --zoom 2):
// each element as seen 13.48 / 18.56, all 11.98 / 20.32, by waves of 4 of
// 32: 12.11 / 18.65 (8: 12.48 / 18.65, 16: 13.07 / 18.58).
// Of one kind, K_SPHERES (Lists.cr) or K_CAPSULES (Lists.crc), the cull
// having put each block in its kind's list: the other kind's code and the
// general one's left out, the registers this kernel takes are those of its
// kind alone (an M4 gave the one kernel of every kind 192, and spilled 320
// bytes). A block of capsules is named past the spheres' list and its spare.
// T: the tiny blocks (Lists.crt: clusters of at most 8 spheres), 8 to a group, in a launch of their own
// (raster_clusters_tiny): taken by the spheres' launch after its own blocks, even each group's code compiled
// for its case, a tiny group cost 4x (the 20M-bead lipids' 1.8 ms -> 7.0 ms), the registers both's.
void raster_clusters_k<let K : int, let T : bool>(uint3 gid, uint gi) {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    Lists    L = lists_at(a.lists);
    uint  phase = a.mode;
    uint2 hc    = T ? held(L.counters[C_CRT1], L.counters[C_CRT2], L.cap(L_CRT), phase)
                : K == K_SPHERES ? held(L.counters[C_CR1], L.counters[C_CR2], L.cap(L_CR), phase)
                                 : held(L.counters[C_CRC1], L.counters[C_CRC2], L.cap(L_CRC), phase);
    // names (small_name_block): the capsules' blocks past the spheres' and its spare, the tiny ones' past both,
    // 8 entries to a block number (a lane: its entry's place in the 8 << 3 | its element)
    uint  nbase = T ? L.cap(L_CR) + L.cap(L_CRC) + 2u : K == K_SPHERES ? 0u : L.cap(L_CR) + 1u;
    uint  ng    = T ? (hc.x + 7u) / 8u : hc.x;
    uint  sub   = T ? (gi & 7u) : gi;           // the lane's element in its block
    int   W = int(v.viewport.x), H = int(v.viewport.y);
    // the lists where they are used, from the arguments (constant): held through the
    // block they were registers of their own (H1N1: the loop runs once a group)
    if (phase == 2u && (v.dbg_probe & 8u) != 0u) return;    // probe: no phase 2 here
    for (uint bi = gid.x; bi < ng; bi += 65535u) {   // uniform over the group
        uint  k      = T ? bi * 8u + (gi >> 3) : bi;     // tiny: 8 entries, a lane's its own
        bool  have   = k < hc.x;
        uint  ci     = hc.y + min(k, hc.x - 1u);
        uint4 ent    = (T ? lists_at(MD_ARGS.lists).crt : K == K_SPHERES ? lists_at(MD_ARGS.lists).cr : lists_at(MD_ARGS.lists).crc)[ci];
        uint  slot   = (ent.y >> 20) - 1u;
        Batch b      = batch_at(a.batches, slot);
        uint  inst   = ent.x / max(b.cluster_count, 1u);
        uint2 rng    = cluster_range(b, ent.x - inst * b.cluster_count);
        b = with_inst(b, inst);
        uint  e      = rng.x + entry_block(ent) * 64u + sub;
        bool  mine   = have && e < rng.y;
        uint  out    = OUT_NONE;
        uint  cnt    = 0u;
        float4 ga = float4(0.0), gb = float4(0.0);
        uint4  box = uint4(0u, 0u, 1u, 0u);
        float  dn  = 1.0;
        uint  role   = mine ? elem_role(v, L, ent, sub, phase) : ROLE_SKIP;
        bool  seen   = false;           // seen now, for its age in the set (element_pass)
        bool  occl   = false;           // found behind the pyramid
        if (role != ROLE_SKIP) {
            Geo g = element_geo_k<K>(v, b, inst, e, (ent.y & 1u) == 0u);
            if (b.opacity <= 0.0) g.ok = false;
            out  = OUT_HIDDEN;
            seen = !g.faded;
            if (g.faded) {
                out = OUT_LOD;
            } else if (g.ok) {
                Bounds bd  = geo_bounds(v, g);
                float  ext = max(bd.pmax.x - bd.pmin.x, bd.pmax.y - bd.pmin.y) - 2.0;     // without the pad
                int4   rp  = reach_px(v, bd);
                if (bd.outside || (!bd.near_clip && ext <= v.small_px && (rp.z < rp.x || rp.w < rp.y))) out = OUT_OUTSIDE;
                else if (phase == 2u && v.occlusion != 0u && ext > v.occl_min_px && hiz_occluded(v, MD_ARGS.hiz, bd)) { out = OUT_OCCLUDED; occl = true; }
                else out = OUT_SMALL;
                // a joint drawn by its sticks' round ends is not drawn (element_pass)
                if (out == OUT_SMALL && K == K_SPHERES && b.joint_slot != 0u && test_bit(b.joint_bits, inst * b.count + e)) out = OUT_HIDDEN;
                seen = !bd.outside && !occl;
                if (role == ROLE_TEST) out = OUT_NONE;      // phase 1 drew it
                if (out == OUT_SMALL) {
                    uint nm = T ? small_name_block(nbase + (ci >> 3), ((ci & 7u) << 3) | sub) : small_name_block(nbase + ci, gi);
                    cnt = small_prepare(v, b, g, bd, e, nm, W, H, ga, gb, box);
                    dn  = bd.near_clip ? 1.0 : bd.dnear;
                }
            }
            if (role == ROLE_TEST && out != OUT_NONE) out = OUT_NONE;
        }
        // A wave of a surface (4 of its 32 seen or more) keeps its occluded elements in the set
        // too, a wave of hidden ones only those seen (see above).
        if (WaveActiveCountBits(seen) >= 4u && occl) seen = true;
        if (phase == 2u && mine) elem_age_write(v, L, ent, sub, seen);
        {
            uint* counters = lists_at(MD_ARGS.lists).counters;
            wave_count(counters + C_OUTSIDE,  out == OUT_OUTSIDE);
            wave_count(counters + C_LOD,      out == OUT_LOD);
            wave_count(counters + C_OCCLUDED, out == OUT_OCCLUDED);
            wave_count(counters + (phase == 1u ? C_CRE1 : C_CRE2), out == OUT_SMALL);
        }
        gs_a[gi]   = ga;
        gs_b[gi]   = gb;
        gs_box[gi] = box;
        gs_dn[gi]  = dn;
        if (small_tiles(gi, cnt, W, H, lists_at(MD_ARGS.lists).ctiles, lists_at(MD_ARGS.lists).counters) && (v.dbg_probe & 2u) == 0u)
            small_pixels<K>(v, gi, cnt, W, lists_at(MD_ARGS.lists).vis64);    // a block tested alone: no pixels
    }
}

[shader("compute")]
[numthreads(64, 1, 1)]
void raster_clusters_spheres(uint3 gid : SV_GroupID, uint gi : SV_GroupIndex) { raster_clusters_k<K_SPHERES, false>(gid, gi); }

[shader("compute")]
[numthreads(64, 1, 1)]
void raster_clusters_tiny(uint3 gid : SV_GroupID, uint gi : SV_GroupIndex) { raster_clusters_k<K_SPHERES, true>(gid, gi); }

[shader("compute")]
[numthreads(64, 1, 1)]
void raster_clusters_capsules(uint3 gid : SV_GroupID, uint gi : SV_GroupIndex) { raster_clusters_k<K_CAPSULES, false>(gid, gi); }

// Meshlets small on screen (meshlet_small; Lists.msw, phase a.mode's), a group each: their triangles rasterised here,
// as the hardware would, into the compute raster's pixels (vis64), the nearest by a 64-bit max of (depth, name) as
// raster_small's. Its vertices first, a lane each: projected once, into fixed point, 1/256 of a pixel (the hardware's
// snap: subPixelPrecisionBits 8). Then its triangles, a lane each: every pixel centre in a triangle's box tested by its
// three edge functions, exact in integers, a centre on an edge the triangle's where the edge is a top or a left one
// (the hardware's rule, so that of two triangles that share an edge exactly one takes a pixel on it, whichever raster
// draws each), its depth the plane's at the centre (z / w, affine on the screen). A pixel holding a nearer depth
// already skips the atomic. Seen from either side: a triangle wound the other way is turned. Its name: a block past
// the small clusters' (meshlet_name_base) << 6 | the triangle (merge_fs).
groupshared int2  gm_xy[64];        // a vertex's pixel coordinates, 1/256ths
groupshared float gm_z[64];         // its depth

uint meshlet_name_base(Lists L) { return L.cap(L_CR) + L.cap(L_CRC) + 2u + (L.cap(L_CRT) + 7u) / 8u + 1u; }

// A triangle's edge function at o and its steps a pixel across and down, from a to b; its bias: 0 a top or left edge
// (a centre on it is the triangle's), else 1 (its function must be positive)
struct Edge {
    int f;
    int dx;
    int dy;
    int bias;
};
Edge edge_of(int2 a, int2 b, int2 o) {
    Edge e;
    int2 d = b - a;
    e.f    = d.x * (o.y - a.y) - d.y * (o.x - a.x);
    e.dx   = -d.y * 256;
    e.dy   = d.x * 256;
    e.bias = (d.y < 0 || (d.y == 0 && d.x > 0)) ? 0 : 1;
    return e;
}

void meshlet_tri_raster(int W, int H, uint64_t* vis64, int2 p0, int2 p1, int2 p2, float z0, float z1, float z2, uint name) {
    int2 mn = min(p0, min(p1, p2)), mx = max(p0, max(p1, p2));
    // the pixels whose centres (256 x + 128) the box holds
    int x0 = max((mn.x - 128 + 255) >> 8, 0), x1 = min((mx.x - 128) >> 8, W - 1);
    int y0 = max((mn.y - 128 + 255) >> 8, 0), y1 = min((mx.y - 128) >> 8, H - 1);
    if (x1 < x0 || y1 < y0) return;
    int area = (p1.x - p0.x) * (p2.y - p0.y) - (p1.y - p0.y) * (p2.x - p0.x);
    if (area == 0) return;
    if (area < 0) {                     // turned: the edges' functions positive inside
        int2  t  = p1; p1 = p2; p2 = t;
        float tz = z1; z1 = z2; z2 = tz;
        area = -area;
    }
    int2  o  = int2(x0 * 256 + 128, y0 * 256 + 128);
    Edge  e0 = edge_of(p1, p2, o), e1 = edge_of(p2, p0, o), e2 = edge_of(p0, p1, o);     // opposite corner 0, 1, 2
    float ia = 1.0 / float(area);
    uint* depth_words = (uint*)vis64;
    for (int y = y0; y <= y1; ++y) {
        int f0 = e0.f, f1 = e1.f, f2 = e2.f;
        for (int x = x0; x <= x1; ++x) {
            if (f0 >= e0.bias && f1 >= e1.bias && f2 >= e2.bias) {
                float z = (float(f0) * z0 + float(f1) * z1 + float(f2) * z2) * ia;
                uint  pix = uint(y) * uint(W) + uint(x);
                if (z >= 0.0 && z <= 1.0 && depth_words[2u * pix + 1u] <= asuint(z))     // (a plain read: as raster_small's)
                    atomic_max_u64(vis64 + pix, (uint64_t(asuint(z)) << 32) | uint64_t(name));
            }
            f0 += e0.dx; f1 += e1.dx; f2 += e2.dx;
        }
        e0.f += e0.dy; e1.f += e1.dy; e2.f += e2.dy;
    }
}

[shader("compute")]
[numthreads(64, 1, 1)]
void raster_meshlets(uint3 gid : SV_GroupID, uint gi : SV_GroupIndex) {
    Args     a  = MD_ARGS;
    ViewData v  = a.vd;
    Lists    L  = lists_at(a.lists);
    uint2    hs = held(L.counters[C_MSW1], L.counters[C_MSW2], L.cap(L_MSW), a.mode);
    int      W  = int(v.viewport.x), H = int(v.viewport.y);
    float    hw = 0.5 * v.viewport.x, hh = 0.5 * v.viewport.y;
    uint     nb = meshlet_name_base(L);
    uint64_t* vis64 = L.vis64;
    if ((v.dbg_probe & 2u) != 0u) return;               // probe: no pixels
    for (uint bi = gid.x; bi < hs.x; bi += 65535u) {    // uniform over the group
        uint       li = hs.y + bi;
        MeshletEnt me = meshlet_ent(a.batches, L.msw[li]);
        Batch      b  = batch_inst(a.batches, me.slot, me.inst);
        Meshlet    ml = meshlet_at(b, me.m);
        if (gi < ml.vc) {
            Mat    T  = inst_transform(b, me.inst);
            float4 c  = mul4(M(v, proj), float4(mulp(M(v, view), mulp(T, meshlet_pos(b, ml, gi))), 1.0));
            float2 nd = c.xy / c.w;
            float2 sp = float2(fma(nd.x, hw, hw), fma(nd.y, -hh, hh));       // as the viewport transform
            gm_xy[gi] = int2(floor(sp * 256.0 + 0.5));
            gm_z[gi]  = c.z / c.w;
        }
        GroupMemoryBarrierWithGroupSync();
        if (gi < ml.tc) {
            uint3 k = meshlet_tri(b, ml, gi);
            if (meshlet_tri_visible(b, ml, k))
                meshlet_tri_raster(W, H, vis64, gm_xy[k.x], gm_xy[k.y], gm_xy[k.z], gm_z[k.x], gm_z[k.y], gm_z[k.z],
                                   small_name_block(nb + li, gi));
        }
        GroupMemoryBarrierWithGroupSync();              // the arrays are free for the next
    }
}

// Whether a fragment's pixel is in the target. A quad at its right or bottom
// edge can run invocations past it (helpers, or a CPU rasteriser's whole
// block: llvmpipe's), whose writes go nowhere but whose loads are made: what
// a buffer of the target's pixels is read at, they read past its end, and
// what they make of it they must not read with (the merge's index into the
// small list, the K-buffer's slots)
bool in_target(Args a, uint2 px) { return px.x < a.width && px.y < a.height; }

// The compute raster's result into depth and ids, so that it occludes and is
// occluded like any other raster. A fullscreen triangle.
struct FullV {
    float4 pos : SV_Position;
};

[shader("vertex")]
FullV merge_vs(uint vid : SV_VertexID) {
    FullV o;
    float2 p = float2(float((vid << 1) & 2u), float(vid & 2u));
    o.pos = float4(p * 2.0 - 1.0, 0.0, 1.0);
    if (MD_ARGS.width == 0u) o.pos = float4(0.0, 0.0, -2.0, 1.0);  // reads the arguments: both stages must declare the same struct
    return o;
}

struct MergeOut {
    uint2  id     : SV_Target0;
    float2 n      : SV_Target1;  // the resolve's (VisOut)
    float4 color  : SV_Target2;  // alpha 0: the resolve's (ShadedOut)
    float2 motion : SV_Target3;
    float  depth  : SV_Depth;
};

[shader("fragment")]
MergeOut merge_fs(FullV i) {
    Args a = MD_ARGS;
    uint2 px = uint2(i.pos.xy);
    if (!in_target(a, px)) discard;
    uint64_t* pv = a.lists->vis64 + (px.y * a.width + px.x);
    uint64_t val = *pv;
    if (val == 0ull) discard;
    *pv = 0ull;     // taken: the buffer is zero for the next raster without a clear
    MergeOut o;
    o.n      = float2(0.0);
    o.color  = float4(0.0);
    o.motion = float2(0.0);
    o.depth  = asfloat(uint(val >> 32));
    // the small list's index or a block's and lane (small_name_block), and a joint's end + 1 in its top bits
    uint lo  = uint(val & 0xFFFFFFFFull);
    uint tag = lo >> 30;
    Elem el;
    uint  mnb = meshlet_name_base(lists_at(a.lists));
    if ((lo & SMALL_BLOCK) != 0u && ((lo >> 6) & 0x7FFFFFu) >= mnb) {      // a meshlet's triangle (raster_meshlets)
        MeshletEnt me = meshlet_ent(a.batches, a.lists->msw[((lo >> 6) & 0x7FFFFFu) - mnb]);
        el.slot = me.slot;
        el.inst = me.inst;
        el.e    = MESHLET_TRIS * me.m + (lo & 63u);
    } else if ((lo & SMALL_BLOCK) != 0u) {
        uint  bk   = (lo >> 6) & 0x7FFFFFu;         // a capsules' block past the spheres' list and its spare (small_name_block)
        uint  capS = a.lists->caps[L_CR];
        uint  tb   = capS + a.lists->caps[L_CRC] + 2u;       // the tiny blocks' names past both (raster_clusters_k)
        bool  tiny = bk >= tb;
        uint4 ent  = tiny ? a.lists->crt[(bk - tb) * 8u + ((lo >> 3) & 7u)] : bk <= capS ? a.lists->cr[bk] : a.lists->crc[bk - capS - 1u];
        el.slot   = (ent.y >> 20) - 1u;
        uint  cc  = max(a.batches[el.slot].cluster_count, 1u);
        el.inst   = ent.x / cc;
        Batch cb  = batch_inst(a.batches, el.slot, el.inst);
        el.e      = cluster_range(cb, ent.x - el.inst * cc).x + ((ent.y >> 2) & 0x3FFFFu) * 64u + (tiny ? (lo & 7u) : (lo & 63u));
    } else {
        el = decode_work(a.batches, a.vd.batch_count, a.lists->small[lo & 0x1FFFFFFFu]);
    }
    o.id     = elem_id(a.batches, el);
    if (tag != 0u) {
        Batch b  = batch_inst(a.batches, el.slot, el.inst);
        uint  js = b.joint_slot - 1u;
        o.id = encode_id(js, uint64_t(el.inst) * uint64_t(a.batches[js].count) + uint64_t(point_of(b, el.e, tag - 1u, 2u)));
    }
    return o;
}

// PROTOTYPE (field): the field where it is opaque (field_march: splat_img's fifth plane, its colour and normal in the
// first two) into the targets as a surface: its id FIELD_ID (no batch: picks nothing; the resolve keeps it)
static const uint FIELD_ID = 0xFFFFFFF0u;
[shader("fragment")]
MergeOut field_fs(FullV i) {
    Args a = MD_ARGS;
    uint2 px = uint2(i.pos.xy);
    if (!in_target(a, px)) discard;
    uint  P = a.width * a.height, p = px.y * a.width + px.x;
    float d = asfloat(a.lists->splat_img[4u * P + p]);
    if (!(d > 0.0)) discard;
    uint  c8 = a.lists->splat_img[p], nb = a.lists->splat_img[P + p];
    MergeOut o;
    o.id     = uint2(FIELD_ID, 0u);
    o.n      = float2(half_to_float(nb & 0xFFFFu), half_to_float(nb >> 16));
    o.color  = float4(float(c8 & 0xFFu), float((c8 >> 8) & 0xFFu), float((c8 >> 16) & 0xFFu), 255.0) / 255.0;
    o.motion = splat_motion(a.vd, px, d);
    o.depth  = d;
    return o;
}

// A depth-only frame's: the compute raster's depth alone. In a struct: a bare `float f(...) : SV_Depth` lowers to
// Metal as colour 0, which a pass without colour attachments drops (the sub-pixel elements were missing)
struct MergeDepthOut {
    float depth : SV_Depth;
};

[shader("fragment")]
MergeDepthOut merge_depth_fs(FullV i) {
    Args a = MD_ARGS;
    uint2 px = uint2(i.pos.xy);
    if (!in_target(a, px)) discard;
    uint64_t* pv = a.lists->vis64 + (px.y * a.width + px.x);
    uint64_t val = *pv;
    if (val == 0ull) discard;
    *pv = 0ull;     // as merge_fs
    MergeDepthOut o;
    o.depth = asfloat(uint(val >> 32));
    return o;
}

// ---------------------------------------------------------------------------
// Depth pyramid
// ---------------------------------------------------------------------------

// One level from the one before (or from the depth target): the farthest
// (min) depth of each 2 x 2, edges clamped, so every texel covers exactly its
// pixels.
[shader("compute")]
[numthreads(8, 8, 1)]
void hiz_reduce(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    if (tid.x >= a.dst_w || tid.y >= a.dst_h) return;
    int2 s  = int2(tid.xy) * 2;
    int2 mx = int2(int(a.src_w) - 1, int(a.src_h) - 1);
    float m = 1.0;
    [ForceUnroll] for (int k = 0; k < 4; ++k) {
        int2  q = min(s + int2(k & 1, k >> 1), mx);
        float d = a.src.Load(int3(q, int(a.src_mip)));
        // level 0 with splats (mode 1): the nearer of the opaque depth and where their layer is all but opaque
        // (splat, mode 8: the splat_img's fourth plane)
        if (a.mode == 1u) d = max(d, asfloat(lists_at(a.lists).splat_img[3u * a.src_w * a.src_h + uint(q.y) * a.src_w + uint(q.x)]));
        m = min(m, d);
    }
    a.dst[tid.xy] = m;
}

// ---------------------------------------------------------------------------
// Hardware raster, pulling from a list
// ---------------------------------------------------------------------------

static const float4 CULLED = float4(0.0, 0.0, -2.0, 1.0);   // outside the depth range: clipped

uint list_entry(Args a, uint i) {
    Lists L = lists_at(a.lists);
    switch (a.list) {
    case 0u: return L.hw0[i];
    case 1u: return L.hw1[i];
    case 2u: return L.st0[i];
    case 3u: return L.st1[i];
    case 4u: return L.hw2[i];
    case 5u: return L.st2[i];
    case 6u: return L.hw3[i];
    case 7u: return L.st3[i];
    case 8u: return L.hw4[i];
    case 9u: return L.st4[i];
    case 10u: return L.tr0[i];
    case 11u: return L.tr1[i];
    case 16u: return L.hw2x[i];
    case 17u: return L.hw4[i];          // phase 2's, over tri_index
    default: return L.tr4[i];
    }
}

struct SphereV {
    float4 pos : SV_Position;
    nointerpolation float4 sph   : SPH;     // view-space centre, radius
    nointerpolation uint2  idv   : IDV;
    nointerpolation uint   state : STATE;
    nointerpolation uint   color : COLOR;   // finished (finish_color), as the RGBA8 colour target takes it
    // Its motion (sphere_fs), from these rather than from the view's matrices: those are read through a pointer, and a
    // fragment's matrix multiplies by them cost the 1060 3.1 ms of a 5.7 ms spacefill close-up
    nointerpolation float4 pcen  : PCEN;    // the centre where it was: in the previous raster's clip space, its move taken off
    nointerpolation float2 jit   : JIT;     // the jitter (pixels): a pixel's point is at the pixel less it, unjittered
};

[shader("vertex")]
SphereV sphere_vs(uint vid : SV_VertexID, uint iid : SV_InstanceID,
                  uint base_vertex : SV_StartVertexLocation, uint base_instance : SV_StartInstanceLocation) {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    SphereV  o;
    o.pos   = CULLED;
    o.sph   = float4(0.0);
    o.idv   = uint2(0u);
    o.state = 0u;
    o.color = 0u;
    o.pcen = float4(0.0);
    o.jit = float2(0.0);

    uint  corner = md_draw_vertex(vid, base_vertex);
    Elem  el     = decode_work(a.batches, v.batch_count, list_entry(a, base_instance + md_draw_instance(iid, base_instance)));
    uint2 ent    = elem_id(a.batches, el);
    Geo   g      = element_geo(v, batch_inst(a.batches, el.slot, el.inst), el.inst, el.e, fade_again(batch_inst(a.batches, el.slot, el.inst), a.list));   // the state lists' fade here
    if (!g.ok) return o;
    float3 c   = g.a;
    float  rad = g.r;

    // A quad on the plane tangent to the sphere at its point nearest the eye,
    // just large enough to hold the sphere's silhouette as seen through it.
    // The sphere lies wholly behind that plane, so every depth the fragment
    // stage writes is farther than the quad's: SV_DepthLessEqual holds.
    float3 dir;
    float  qr;
    if (v.ortho != 0u) {
        dir = float3(0.0, 0.0, -1.0);
        qr  = rad;
    } else {
        float d = length(c);
        if (d <= rad * 1.0001) return o;            // eye inside: not drawn
        dir = c / d;
        qr  = rad * (d - rad) / sqrt(d * d - rad * rad);
    }
    // Proxies that only touch the silhouette lose pixels whose centres lie on
    // it to rounding (the compute raster, which tests every pixel of a padded
    // rectangle, showed it): a little larger, still in front of the surface.
    qr *= 1.002;
    float3 np = c - dir * rad;
    float3 up = abs(dir.y) < 0.99 ? float3(0.0, 1.0, 0.0) : float3(1.0, 0.0, 0.0);
    float3 u  = normalize(cross(up, dir));
    float3 w  = cross(dir, u);
    // a strip of 4 (its pipelines' topology, finalize's counts): the vertex stage runs 4 times a sphere, not 6
    float2 k = float2((corner & 1u) != 0u ? 1.0 : -1.0, (corner & 2u) != 0u ? 1.0 : -1.0);
    float3 p = np + (u * k.x + w * k.y) * qr;

    o.pos   = mul4(M(v, proj), float4(p, 1.0));
    o.sph   = float4(c, rad);
    o.idv   = ent;
    o.state = g.st;
    // what the fragments write besides (sphere_fs), as eval_hit and the resolve make them
    Batch b  = batch_inst(a.batches, el.slot, el.inst);
    uint  pi = point_of(b, el.e, 0u, 1u);
    float3 lc = load_pos(b, pi);
    float3 dw = mulp(inst_transform(b, el.inst), lc) - mulp(inst_transform_prev(b, el.inst), lc - load_vel(b, pi) * v.dt);
    o.color = pack_target_rgba8(finish_color(unpack_rgba8(sphere_color_packed(b, pi, attr_of(b, pi))).rgb, color_desat(b, el.e), b.tint, b.unlit != 0u));
    Mat cp = M(v, cv_prev);
    o.pcen = mul4(cp, float4(c, 1.0)) - prev_offset(v, dw);
    o.jit = to_pixels(v, mul4(M(v, proj), float4(c, 1.0))) - to_pixels(v, mul4(M(v, proj_cur), float4(c, 1.0)));
    return o;
}

// A world-space move since the previous raster, in that raster's clip space
// (w 0): what the point's previous position lacks (motion_of)
float4 prev_offset(ViewData v, float3 dw) {
    return mul4(M(v, proj_prev), mul4(M(v, view_prev), float4(dw, 0.0)));
}

// The motion of view-space point p (pixels, as the resolve's): where it is in
// this raster (unjittered), less where it was in the previous one, which is
// p carried into that raster's clip space less its move there (prev_offset)
float2 motion_of(ViewData v, float3 p, float4 dprev) {
    float4 cur  = mul4(M(v, proj_cur), float4(p, 1.0));
    float4 prev = mul4(M(v, cv_prev), float4(p, 1.0)) - dprev;
    return to_pixels(v, cur) - to_pixels(v, prev);
}

// n: the hit's view-space normal, octahedral (oct_encode), into the
// normal target, for splines and polygons: their hit is the expensive part
// of the frame, and the resolve took it again per pixel to find the normal
// (the 1060's 512 protein copies: 38 ms; the HD 530's 64: 92 ms). The
// resolve reads it, and the depth for the point. Spheres and capsules write
// 0: theirs is the resolve's, which costs it next to nothing.
struct VisOut {
    uint2  id    : SV_Target0;
    float2 n     : SV_Target1;
    float  depth : SV_DepthLessEqual;
};

struct MaskOut {
    float4 m    : SV_Target0;
    float depth : SV_DepthLessEqual;
};

// A depth-only frame's (md_render_frame_t's depth_only: a shadow map's view):
// the depth alone, into a pass with no colour attachment. Triangles' need no
// fragment stage.
struct DepthOut {
    float depth : SV_DepthLessEqual;
};

// Spheres and capsules shade in the raster (forward, as viamd's GL renderer
// did): the colour, the normal and the motion the resolve would make of the
// pixel, from what the vertex stage fetched once per element. The resolve
// leaves their pixels (the colour's alpha is never 0 here) but for the
// compute raster's (merge_fs) and frames it alone makes (an appearance's
// change: md_render.c).
struct ShadedOut {
    uint2  id     : SV_Target0;
    float2 n      : SV_Target1;
    float4 color  : SV_Target2;
    float2 motion : SV_Target3;
    float  depth  : SV_DepthLessEqual;
};

[shader("fragment")]
ShadedOut sphere_fs(SphereV i) {
    ViewData v = MD_ARGS.vd;
    Ray   r = pixel_ray(v, i.pos.xy);
    float t = sphere_hit(r, i.sph.xyz, i.sph.w, false);
    if (t < 0.0) discard;
    float3 p = r.o + r.d * t;
    ShadedOut o;
    o.id     = i.idv;
    o.n      = oct_encode(normalize(p - i.sph.xyz));
    o.color  = unpack_rgba8(i.color);
    float3 dp = p - i.sph.xyz;
    // cv_prev's columns from the arguments (constant), not through the vertex stage: 12 floats less a vertex
    float4 prev = i.pcen + v.cv_prev0 * dp.x + v.cv_prev1 * dp.y + v.cv_prev2 * dp.z;
    o.motion = (i.pos.xy - i.jit) - to_pixels(v, prev);
    o.depth  = clip_depth(v, p);
    return o;
}

[shader("fragment")]
DepthOut sphere_depth_fs(SphereV i) {
    ViewData v = MD_ARGS.vd;
    Ray   r = pixel_ray(v, i.pos.xy);
    float t = sphere_hit(r, i.sph.xyz, i.sph.w, false);
    if (t < 0.0) discard;
    DepthOut o;
    o.depth = clip_depth(v, r.o + r.d * t);
    return o;
}

[shader("fragment")]
MaskOut sphere_mask_fs(SphereV i) {
    ViewData v = MD_ARGS.vd;
    Ray   r = pixel_ray(v, i.pos.xy);
    float t = sphere_hit(r, i.sph.xyz, i.sph.w, false);
    if (t < 0.0) discard;
    MaskOut o;
    o.m     = float4(0.0, mark_value(i.state, 1u), 0.0, mark_value(i.state, 2u));
    o.depth = clip_depth(v, r.o + r.d * t);
    return o;
}

struct CapsuleV {
    float4 pos : SV_Position;
    nointerpolation float4 pa    : PA;      // view space, w: radius
    nointerpolation float4 pb    : PB;      // w: dashed, the dash (0: solid)
    nointerpolation float  per   : PER;     // dashed, the period
    nointerpolation float  rb    : RB;      // shaped: the radius at pb
    nointerpolation uint   shape : SHAPE;   // 0: round caps, one radius; 1: shaped, round; 2: shaped, flat
    nointerpolation uint2  idv   : IDV;
    nointerpolation uint   state : STATE;
    nointerpolation float4 fa    : FA;      // the whole's ends (Geo.fa, fb), w: the sharpness of its two colours' edge
    nointerpolation float4 fb    : FB;      // w: its desaturation (color_desat)
    nointerpolation uint   c0    : COLORA;  // the ends' colours, finished (finish_color), as the RGBA8 target takes them
    nointerpolation uint   c1    : COLORB;
    nointerpolation uint2  raw   : RAW;     // and as they are (packed), for the blend between them
    // Its motion (capsule_fs) as a sphere's (SphereV): a point p where it was is d0 + C3 (p - pa) - k d1, k along
    // the whole (capsule_param), without the view's matrices per fragment
    nointerpolation float4 d0    : DPREVA;  // pa where it was: in the previous raster's clip space, the first end's move taken off
    nointerpolation float4 d1    : DPREVB;  // the second end's move less the first's (prev_offset)
    nointerpolation float2 jit   : JIT;     // the jitter (pixels), as SphereV's
    // Joints (Batch.joint_slot): the ids its round ends pick as, the first's and the second's (its own where an end
    // is not a joint)
    nointerpolation uint4  jid   : JID;
};

// A capsule's quad in the image plane (capsule_quad_corner): drawn indexed
// (md_render.c's quad_idx, 6 indices over 4 corners), so each corner is
// shaded once.

[shader("vertex")]
CapsuleV capsule_vs(uint vid : SV_VertexID, uint iid : SV_InstanceID,
                    uint base_vertex : SV_StartVertexLocation, uint base_instance : SV_StartInstanceLocation) {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    CapsuleV o;
    o.pos   = CULLED;
    o.pa    = float4(0.0);
    o.pb    = float4(0.0);
    o.per   = 0.0;
    o.rb    = 0.0;
    o.shape = 0u;
    o.idv   = uint2(0u);
    o.state = 0u;
    o.fa    = float4(0.0);
    o.fb    = float4(0.0);
    o.c0    = 0u;
    o.c1    = 0u;
    o.raw   = uint2(0u);
    o.d0    = float4(0.0);
    o.d1    = float4(0.0);
    o.jit   = float2(0.0);
    o.jid   = uint4(0u);

    uint  vk  = md_draw_vertex(vid, base_vertex);
    Elem  el  = decode_work(a.batches, v.batch_count, list_entry(a, base_instance + md_draw_instance(iid, base_instance)));
    uint2 ent = elem_id(a.batches, el);
    Geo   g   = element_geo(v, batch_inst(a.batches, el.slot, el.inst), el.inst, el.e, fade_again(batch_inst(a.batches, el.slot, el.inst), a.list));   // the state lists' fade here
    if (!g.ok) return o;
    float4 corner = capsule_quad_corner(v, g, vk);
    Batch  b = batch_inst(a.batches, el.slot, el.inst);
    float2 dp = float2(0.0);
    if ((b.flags & F_DASHED) != 0u) dp = dash_pattern(b, length(g.b - g.a), length(inst_transform(b, el.inst).c0.xyz));
    o.pos   = corner;
    o.pa    = float4(g.a, g.rr.x);
    o.pb    = float4(g.b, dp.x);
    o.per   = dp.y;
    o.rb    = g.rr.y;
    o.shape = (b.flags & F_SHAPED) == 0u ? 0u : (b.flags & F_FLAT) != 0u ? 2u : 1u;
    o.idv   = ent;
    o.state = g.st;
    // what the fragments write besides (capsule_fs), as eval_hit and the resolve make them
    uint2  pp = capsule_pair(b, el.e);
    uint   p0 = pp.x;
    uint   p1 = pp.y;
    float3 l0 = load_pos(b, p0), l1 = load_pos(b, p1);
    bool   split;
    capsule_images(b, l0, l1, split);
    o.jid = uint4(ent, ent);
    if (b.joint_slot != 0u) {
        uint js = b.joint_slot - 1u, sc = a.batches[js].count, ends = joint_ends(b, split);
        if ((ends & 1u) != 0u) o.jid.xy = encode_id(js, uint64_t(el.inst) * uint64_t(sc) + uint64_t(p0));
        if ((ends & 2u) != 0u) o.jid.zw = encode_id(js, uint64_t(el.inst) * uint64_t(sc) + uint64_t(p1));
    }
    Mat    T  = inst_transform(b, el.inst);
    Mat    Tp = inst_transform_prev(b, el.inst);
    float  ds = color_desat(b, el.e);
    uint   r0 = attr_color_packed(b, attr_of(b, p0));
    uint   r1 = attr_color_packed(b, attr_of(b, p1));
    o.fa  = float4(g.fa, saturate(b.sharpness));
    o.fb  = float4(g.fb, ds);
    o.raw = uint2(r0, r1);
    o.c0  = pack_target_rgba8(finish_color(unpack_rgba8(r0).rgb, ds, b.tint, b.unlit != 0u));
    o.c1  = pack_target_rgba8(finish_color(unpack_rgba8(r1).rgb, ds, b.tint, b.unlit != 0u));
    float4 m0 = prev_offset(v, mulp(T, l0) - mulp(Tp, l0 - load_vel(b, p0) * v.dt));
    float4 m1 = prev_offset(v, mulp(T, l1) - mulp(Tp, l1 - load_vel(b, p1) * v.dt));
    Mat cp = M(v, cv_prev);
    o.d0  = mul4(cp, float4(g.a, 1.0)) - m0;
    o.d1  = m1 - m0;
    o.jit = to_pixels(v, mul4(M(v, proj), float4(g.a, 1.0))) - to_pixels(v, mul4(M(v, proj_cur), float4(g.a, 1.0)));
    return o;
}

// A capsule's proxy: one quad in the image plane bounding its image, as viamd
// master's bond.vert (md_gl), at the depth of its point nearest the image
// plane, so that every depth the fragments write is farther (SV_DepthLessEqual).
// The long sides are the two planes through the eye tangent to the capsule
// (parallel to its axis: the exact outline of its body), the short sides are
// perpendicular to their bisector and tangent to the end spheres' outlines; a
// rectangle where that trapezoid would be larger (the eye near the axis), or
// there are no tangent planes, and the box of the part behind the near plane
// for a capsule crossing it. Corner c: (c & 1: along, c & 2: across). A box
// around the capsule (capsule_box_corner, which splines keep) covers up to 40%
// more of the screen, in more triangles: on the GTX 1060 a licorice close-up of
// 6ncl rasterised its capsules in 3.75 ms, viamd master's in 2.15.

// The support of the image (plane z = -1) of the sphere (c, r) along the unit n
// of the image plane, as (min, max)
float2 sphere_support(float3 c, float r, float2 n) {
    float m = dot(n, c.xy);
    float k = c.z * c.z - r * r;
    float h = r * sqrt(max(k + m * m, 0.0));
    float s = -c.z * m;
    return float2(s - h, s + h) / k;
}

// The same of the part of the box [lo, hi] behind the near plane (at -near)
float2 box_support(float3 lo, float3 hi, float near, float2 n) {
    float m  = dot(n, 0.5 * (lo.xy + hi.xy));
    float e  = dot(abs(n), 0.5 * (hi.xy - lo.xy));
    float d0 = near;
    float d1 = max(-lo.z, near);
    return float2(min((m - e) / d0, (m - e) / d1), max((m + e) / d0, (m + e) / d1));
}

static const float QUAD_SUBPIXEL_MARGIN = 1.0 / 32.0;

float4 capsule_quad_corner(ViewData v, Geo g, uint corner) {
    float3 pa = g.a;
    float3 pb = g.b;
    float  r  = g.r * 1.002;                // see sphere_vs: not just touching
    float3 d  = pb - pa;
    float  d2 = dot(d, d);
    Mat    P  = M(v, proj);
    float  near = -v.near_z;

    float z_front = max(pa.z, pb.z) + r;
    float z_back  = min(pa.z, pb.z) - r;
    if (z_back >= -near) return CULLED;     // wholly in front of the near plane
    float z_quad = min(z_front, -near);

    // the sides moved out by a fraction of a pixel (of the image plane z = -1, or
    // of the view plane in orthographic projection) against rounding and snapping
    float2 px = 2.0 / (v.viewport.xy * float2(P.c0.x, P.c1.y));
    float  margin = QUAD_SUBPIXEL_MARGIN * max(abs(px.x), abs(px.y));

    bool hi = (corner & 1u) != 0u;
    bool up = (corner & 2u) != 0u;
    float2 gd, gp;
    float  s, t;
    float3 view_pos;

    if (v.ortho != 0u) {
        // the image is the stadium of the segment and the radius
        float2 ab  = pb.xy - pa.xy;
        float  len = length(ab);
        gd = len > 1.0e-6 * r ? ab / len : float2(1.0, 0.0);
        gp = float2(-gd.y, gd.x);
        float sa = dot(pa.xy, gd), sb = dot(pb.xy, gd);
        float ta = dot(pa.xy, gp), tb = dot(pb.xy, gp);
        s = hi ? max(sa, sb) + r + margin : min(sa, sb) - r - margin;
        t = up ? max(ta, tb) + r + margin : min(ta, tb) - r - margin;
        view_pos = float3(s * gd + t * gp, z_quad);
    } else {
        // a capsule crossing the near plane: the box of its part behind it
        bool crossing = z_front > -near;
        float3 box_lo = float3(0.0), box_hi = float3(0.0);
        if (crossing) {
            float  zc = -near + r;
            float3 ca = pa, cb = pb;
            if (ca.z > zc) ca = lerp(ca, cb, (ca.z - zc) / (ca.z - cb.z));
            if (cb.z > zc) cb = lerp(cb, ca, (cb.z - zc) / (cb.z - ca.z));
            box_lo = min(ca, cb) - r;
            box_hi = max(ca, cb) + r;
        }

        bool   trapezoid = false;
        float2 n_lo = float2(0.0), n_up = float2(0.0);
        float  c_lo = 0.0, c_up = 0.0;
        if (d2 > 1.0e-12 * r * r) {
            float3 ax = d * rsqrt(d2);
            float3 w  = pa - ax * dot(pa, ax);  // from the eye to the axis' nearest point
            float  h2 = dot(w, w);
            if (h2 > r * r * 1.0001) {
                // the planes through the eye at r from the axis and parallel to it
                float  h  = sqrt(h2);
                float3 e1 = w / h;
                float3 e2 = cross(ax, e1);
                float3 N0 = (r * e1 + sqrt(h2 - r * r) * e2) / h;
                float3 N1 = (r * e1 - sqrt(h2 - r * r) * e2) / h;
                float  l0 = length(N0.xy), l1 = length(N1.xy);
                if (l0 > 1.0e-4 && l1 > 1.0e-4) {
                    float2 n0 = N0.xy / l0, n1 = N1.xy / l1;
                    float2 bis = n0 + n1;           // the wedge opens along it, away from its apex
                    gd = dot(bis, bis) > 1.0e-8 ? normalize(bis) : float2(-n0.y, n0.x);
                    gp = float2(-gd.y, gd.x);
                    float g0 = dot(n0, gp), g1 = dot(n1, gp);
                    if (abs(g0) > 1.0e-4 && abs(g1) > 1.0e-4 && g0 * g1 < 0.0) {
                        trapezoid = true;
                        n_lo = g0 > 0.0 ? n0 : n1;
                        n_up = g0 > 0.0 ? n1 : n0;
                        c_lo = (g0 > 0.0 ? N0.z / l0 : N1.z / l1) - margin;
                        c_up = (g0 > 0.0 ? N1.z / l1 : N0.z / l0) - margin;
                    }
                }
            }
        }
        if (!trapezoid) {
            // a rectangle along the image of the axis (of the image plane for the box)
            float2 ab   = crossing ? float2(0.0) : pb.xy / -pb.z - pa.xy / -pa.z;
            float  len2 = dot(ab, ab);
            gd = len2 > 1.0e-12 ? ab * rsqrt(len2) : float2(1.0, 0.0);
            gp = float2(-gd.y, gd.x);
        }
        // the short sides tangent to the end spheres, or to the box
        float2 sg, st;
        if (crossing) {
            sg = box_support(box_lo, box_hi, near, gd);
            st = box_support(box_lo, box_hi, near, gp);
        } else {
            float2 sa = sphere_support(pa, r, gd), sb = sphere_support(pb, r, gd);
            float2 ta = sphere_support(pa, r, gp), tb = sphere_support(pb, r, gp);
            sg = float2(min(sa.x, sb.x), max(sa.y, sb.y));
            st = float2(min(ta.x, tb.x), max(ta.y, tb.y));
        }
        float s_lo = sg.x - margin, s_hi = sg.y + margin;
        float t_lo = st.x - margin, t_hi = st.y + margin;
        if (trapezoid) {
            // the long sides at the short ones: n.(s g + t gp) = c
            float lo0 = (c_lo - s_lo * dot(n_lo, gd)) / dot(n_lo, gp);
            float lo1 = (c_lo - s_hi * dot(n_lo, gd)) / dot(n_lo, gp);
            float up0 = (c_up - s_lo * dot(n_up, gd)) / dot(n_up, gp);
            float up1 = (c_up - s_hi * dot(n_up, gd)) / dot(n_up, gp);
            // the width grows along g; the box (and rounding) may reach past the apex, which is then the narrow end
            float w0 = up0 - lo0, w1 = up1 - lo1;
            if (w0 < 0.0 && w1 > 0.0) {
                float f = -w0 / (w1 - w0);
                s_lo = lerp(s_lo, s_hi, f);
                lo0  = lerp(lo0, lo1, f);
                up0  = lo0;
                w0   = 0.0;
            }
            if (w0 >= 0.0 && (w0 + w1) * (s_hi - s_lo) < 2.0 * (t_hi - t_lo) * (sg.y - sg.x + 2.0 * margin)) {
                t = up ? (hi ? up1 : up0) : (hi ? lo1 : lo0);
            } else {
                trapezoid = false;
                s_lo = sg.x - margin;
            }
        }
        if (!trapezoid) t = up ? t_hi : t_lo;
        s = hi ? s_hi : s_lo;
        view_pos = float3(s * gd + t * gp, -1.0) * -z_quad;
    }
    float4 clip = mul4(P, float4(view_pos, 1.0));
    clip.z = min(clip.z, clip.w * (1.0 - 1.0e-6));     // behind the near plane (reverse Z: 1 there)
    return clip;
}

// Corner c of the box around the capsule g, in clip space
float4 capsule_box_corner(ViewData v, Geo g, uint c) {
    float3 pa  = g.a;
    float3 pb  = g.b;
    float  rad = g.r;
    float3 ax  = pb - pa;
    float  len = length(ax);
    float3 z   = len > 1e-20 ? ax / len : float3(0.0, 0.0, 1.0);
    float3 hlp = abs(z.x) < 0.9 ? float3(1.0, 0.0, 0.0) : float3(0.0, 1.0, 0.0);
    float3 x   = normalize(cross(z, hlp));
    float3 y   = cross(z, x);               // (x, y, z) right-handed

    // Built in view space from the transformed ends, in a right-handed frame:
    // outward faces stay counter-clockwise whatever the transforms mirror.
    float  br = rad * 1.002;                // see sphere_vs: not just touching
    float3 p = pa
             + x * (((c & 1u) != 0u) ? br : -br)
             + y * (((c & 2u) != 0u) ? br : -br)
             + z * (((c & 4u) != 0u) ? len + br : -br);
    return mul4(M(v, proj), float4(p, 1.0));
}

// t, and the normal there (eval_hit's)
float capsule_fragment_hit(Ray r, CapsuleV i, out float3 n) {
    n = float3(0.0);
    if (i.shape != 0u) {
        ConeHit ch = shaped_hit(r, i.pa.xyz, i.pb.xyz, float2(i.pa.w, i.rb), i.shape == 2u);
        n = ch.n;
        return ch.t;
    }
    if (i.pb.w > 0.0) return dash_hit(r, i.pa.xyz, i.pb.xyz, i.pa.w, i.pb.w, i.per, n);
    float  t = capsule_hit(r, i.pa.xyz, i.pb.xyz, i.pa.w);
    float3 p = r.o + r.d * t;
    n = normalize(p - lerp(i.pa.xyz, i.pb.xyz, capsule_param(p, i.pa.xyz, i.pb.xyz)));
    return t;
}
float capsule_fragment_hit(Ray r, CapsuleV i) {
    float3 n;
    return capsule_fragment_hit(r, i, n);
}

[shader("fragment")]
ShadedOut capsule_fs(CapsuleV i) {
    ViewData v = MD_ARGS.vd;
    Ray    r = pixel_ray(v, i.pos.xy);
    float3 n;
    float  t = capsule_fragment_hit(r, i, n);
    if (t < 0.0) discard;
    float3 p  = r.o + r.d * t;
    // a round end at a joint is its sphere (Batch.joint_slot): picked and marked
    // as it, and hit as sphere_fs hits it, so that it is that sphere to the bit.
    // Where the sphere drawn with the stick took the pixel: its depth nearer
    // than the stick's (capsule_depth's tie), which near the seam with the body,
    // where the two are tangent, is a matter of rounding
    float  jr = i.pa.w * 1.01;
    bool   ja = any(i.jid.xy != i.idv) && dot(p - i.pa.xyz, p - i.pa.xyz) <= jr * jr;
    bool   jb = !ja && any(i.jid.zw != i.idv) && dot(p - i.pb.xyz, p - i.pb.xyz) <= jr * jr;
    if (ja || jb) {
        float3 jc = ja ? i.pa.xyz : i.pb.xyz;
        float  ts = sphere_hit(r, jc, i.pa.w, false);
        float3 ps = r.o + r.d * ts;
        if (ts >= 0.0 && clip_depth(v, ps) > capsule_depth(clip_depth(v, p))) {
            p = ps;
            n = normalize(p - jc);
        } else {
            ja = jb = false;
        }
    }
    // its two colours along the whole, with their edge sharpened; the blend
    // between them made as the resolve makes it, where there is one
    float  k  = capsule_param(p, i.fa.xyz, i.fb.xyz);
    float  kk = saturate((k - 0.5) / max(1.0 - i.fa.w, 1e-3) + 0.5);
    float4 c  = unpack_rgba8(kk <= 0.0 ? i.c0 : i.c1);
    if (kk > 0.0 && kk < 1.0) {
        Batch b = batch_at(MD_ARGS.batches, (i.idv.y >> 20) - 1u);
        b = with_inst(b, split_linear(i.idv, max(b.count, 1u)).x);
        c = finish_color(lerp(unpack_rgba8(i.raw.x), unpack_rgba8(i.raw.y), kk).rgb, i.fb.w, b.tint, b.unlit != 0u);
    }
    ShadedOut o;
    o.id     = ja ? i.jid.xy : jb ? i.jid.zw : i.idv;
    o.n      = oct_encode(n);
    o.color  = c;
    float3 dp   = p - i.pa.xyz;
    float4 prev = i.d0 + v.cv_prev0 * dp.x + v.cv_prev1 * dp.y + v.cv_prev2 * dp.z - i.d1 * k;     // cv_prev's columns: the arguments' (constant)
    o.motion = (i.pos.xy - i.jit) - to_pixels(v, prev);
    o.depth  = ja || jb ? clip_depth(v, p) : capsule_depth(clip_depth(v, p));
    return o;
}

[shader("fragment")]
DepthOut capsule_depth_fs(CapsuleV i) {
    ViewData v = MD_ARGS.vd;
    Ray   r = pixel_ray(v, i.pos.xy);
    float t = capsule_fragment_hit(r, i);
    if (t < 0.0) discard;
    DepthOut o;
    o.depth = capsule_depth(clip_depth(v, r.o + r.d * t));
    return o;
}

[shader("fragment")]
MaskOut capsule_mask_fs(CapsuleV i) {
    ViewData v = MD_ARGS.vd;
    Ray   r = pixel_ray(v, i.pos.xy);
    float t = capsule_fragment_hit(r, i);
    if (t < 0.0) discard;
    MaskOut o;
    o.m     = float4(0.0, mark_value(i.state, 1u), 0.0, mark_value(i.state, 2u));
    o.depth = capsule_depth(clip_depth(v, r.o + r.d * t));
    return o;
}

// Spline parts: the box around the part's bounding capsule (element_geo's
// for capsules, spline_geo's here), a fragment casting its ray against the
// part rebuilt from its control points, cut into the pieces the vertex
// stage counted (as eval_hit counts them)
struct SplineV {
    float4 pos : SV_Position;
    nointerpolation uint4  pe    : PE;      // pieces, instance, element, slot; with a record: pieces, the box's first and end piece
    nointerpolation uint2  idv   : IDV;
    nointerpolation uint   state : STATE;
    nointerpolation uint   rec   : REC;     // its record (Lists.hw2b) + 1, 0: none (rebuild the part)
    // Polygons: their motion (polygon_fs), as a capsule's (CapsuleV), from the vertex stage rather than from the
    // view's matrices per fragment: the centroid where it was (the corners' mean move taken off), cv_prev's first
    // three columns and the jitter
    nointerpolation float4 pcen  : PCEN;
    nointerpolation float2 jit   : JIT;
    nointerpolation uint4  col0  : COLA;    // its corners' colours (packed, as they are; POLY_MAX), and its desaturation
    nointerpolation uint4  col1  : COLB;
    nointerpolation float  desat : DESAT;
    // A circle's torus (PolyPart's, circle_hit's), rather than the part made again per fragment (poly_part: its
    // corners loaded, its plane and angles found), which cost the 1060's licorice close-up of 6ncl most of a ms
    nointerpolation float4 tc    : TORC;    // its centre, its major radius
    nointerpolation float4 tn    : TORN;    // its normal, its tube's radius
    nointerpolation float4 tt    : TORT;    // its x (towards the first corner), w unused
    nointerpolation float4 ta0   : TORA0;   // its corners' angles (PolyPart.ang)
    nointerpolation float4 ta1   : TORA1;
    nointerpolation uint   tinfo : TORI;    // corners | dashes << 8 | 1 << 16 for a circle (0: rebuild the part)
};

[shader("vertex")]
SplineV spline_vs(uint vid : SV_VertexID, uint iid : SV_InstanceID,
                  uint base_vertex : SV_StartVertexLocation, uint base_instance : SV_StartInstanceLocation) {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    SplineV  o;
    o.pos   = CULLED;
    o.pe    = uint4(0u);
    o.idv   = uint2(0u);
    o.state = 0u;
    o.rec   = 0u;
    o.pcen = float4(0.0);
    o.jit  = float2(0.0);
    o.col0 = o.col1 = uint4(0u);
    o.desat = 0.0;
    o.tc = o.tn = o.tt = o.ta0 = o.ta1 = float4(0.0);
    o.tinfo = 0u;
    uint  vk  = md_draw_vertex(vid, base_vertex);
    uint  li  = base_instance + md_draw_instance(iid, base_instance);
    if (a.list == 4u || a.list == 15u) {
        // the hardware list: a box per group of a part's pieces (hw2g; 15:
        // the fallback's, hw2f), the group's cut of the part's box in its
        // record (spline_box)
        Lists   L   = lists_at(a.lists);
        uint    ge  = a.list == 4u ? L.hw2g[li] : L.hw2f[li];
        uint    rec = ge >> 4u;
        Elem    el  = decode_work(a.batches, v.batch_count, L.hw2[rec]);
        float4* rc  = L.hw2b + SPLINE_RECORD * rec;
        float4  r0  = rc[0], r1 = rc[1];
        uint    n   = asuint(r0.w);
        uint    k0, k1;
        spline_group_range(v, n, ge & 15u, k0, k1);
        SplineBox bx = spline_record_group_box(rc, n, k0, k1);    // the group's cut of the part's box
        float3  p   = bx.c + bx.x * (((vk & 1u) != 0u) ? 1.0 : -1.0)
                           + bx.y * (((vk & 2u) != 0u) ? 1.0 : -1.0)
                           + bx.z * (((vk & 4u) != 0u) ? 1.0 : -1.0);
        o.rec   = rec + 1u;
        o.pos   = mul4(M(v, proj), float4(p, 1.0));
        o.pe    = uint4(n, k0, k1, 0u);
        o.idv   = elem_id(a.batches, el);
        o.state = asuint(r1.w);
        return o;
    }
    Elem  el  = decode_work(a.batches, v.batch_count, list_entry(a, li));
    Batch b   = batch_inst(a.batches, el.slot, el.inst);
    // the state lists hold every part, for any camera: the subsampling's dropped ones left out here (spl_kept)
    if (spl_strided(v, b) && !spl_kept(v, b, el.inst, el.e)) return o;
    Geo   g   = spline_geo(v, b, el.inst, el.e, fade_again(b, a.list));     // the state lists' fade here
    if (!g.ok) return o;
    o.pos   = capsule_box_corner(v, g, vk);
    o.pe    = uint4(spline_element_pieces(v, b, el.inst, el.e, g), el.inst, el.e, el.slot);
    o.idv   = elem_id(a.batches, el);
    o.state = g.st;
    return o;
}

// SEC: from its record's sections (the hardware list, list 4: spline_fs,
// spline_depth_fs); else its record's part alone (the fallback's list, 15),
// or the part made again (the state lists, the mask's)
SplineHit spline_fragment_hit<let SEC : int>(ViewData v, Ray r, SplineV i) {
    if (SEC != 0 || i.rec != 0u) {       // SEC: every fragment has its record
        Lists L = lists_at(MD_ARGS.lists);
        if (SEC != 0) {
            uint base = asuint(L.hw2b[SPLINE_RECORD * (i.rec - 1u) + 3u].w);
            return spline_hit_range<1>(r, spline_record_part(L, i.rec - 1u), i.pe.x, i.pe.y, i.pe.z, L.hw2s + SPLINE_SECTION * base);
        }
        return spline_hit_range<0>(r, spline_record_part(L, i.rec - 1u), i.pe.x, i.pe.y, i.pe.z, nullptr);
    }
    return spline_hit_range<0>(r, spline_part(v, batch_inst(MD_ARGS.batches, i.pe.w, i.pe.y), i.pe.y, i.pe.z, true), i.pe.x, 0u, i.pe.x, nullptr);
}

VisOut spline_vis_out<let SEC : int>(SplineV i) {
    ViewData v = MD_ARGS.vd;
    VisOut o;
    o.id = i.idv;
    o.n  = float2(0.0);
    if (v.dbg_probe == 1u) { o.depth = i.pos.z; return o; }     // the probe: the proxy as it is
    Ray       r = pixel_ray(v, i.pos.xy);
    SplineHit h = spline_fragment_hit<SEC>(v, r, i);
    if (h.t < 0.0) discard;
    o.n     = oct_encode(h.n);
    o.depth = capsule_depth(clip_depth(v, r.o + r.d * h.t));
    return o;
}

DepthOut spline_depth_out<let SEC : int>(SplineV i) {
    ViewData v = MD_ARGS.vd;
    DepthOut o;
    if (v.dbg_probe == 1u) { o.depth = i.pos.z; return o; }     // the probe: the proxy as it is
    Ray   r = pixel_ray(v, i.pos.xy);
    float t = spline_fragment_hit<SEC>(v, r, i).t;
    if (t < 0.0) discard;
    o.depth = capsule_depth(clip_depth(v, r.o + r.d * t));
    return o;
}

// The hardware list's (with sections) and the fallback's, for the parts whose
// sections the buffer did not hold (spline_records)
[shader("fragment")] VisOut   spline_fs(SplineV i)            { return spline_vis_out<1>(i); }
[shader("fragment")] DepthOut spline_depth_fs(SplineV i)      { return spline_depth_out<1>(i); }
[shader("fragment")] VisOut   spline_full_fs(SplineV i)       { return spline_vis_out<0>(i); }
[shader("fragment")] DepthOut spline_full_depth_fs(SplineV i) { return spline_depth_out<0>(i); }

[shader("fragment")]
MaskOut spline_mask_fs(SplineV i) {
    ViewData v = MD_ARGS.vd;
    Ray   r = pixel_ray(v, i.pos.xy);
    float t = spline_fragment_hit<0>(v, r, i).t;
    if (t < 0.0) discard;
    MaskOut o;
    o.m     = float4(0.0, mark_value(i.state, 1u), 0.0, mark_value(i.state, 2u));
    o.depth = capsule_depth(clip_depth(v, r.o + r.d * t));
    return o;
}

// Polygons: the box around the polygon (poly_box_corner), a fragment casting
// its ray against the polygon rebuilt from its corners. SplineV's layout,
// pe.x unused.
[shader("vertex")]
SplineV polygon_vs(uint vid : SV_VertexID, uint iid : SV_InstanceID,
                   uint base_vertex : SV_StartVertexLocation, uint base_instance : SV_StartInstanceLocation) {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    SplineV  o;
    o.pos   = CULLED;
    o.pe    = uint4(0u);
    o.idv   = uint2(0u);
    o.state = 0u;
    o.rec   = 0u;
    o.pcen = float4(0.0);
    o.jit  = float2(0.0);
    o.col0 = o.col1 = uint4(0u);
    o.desat = 0.0;
    o.tc = o.tn = o.tt = o.ta0 = o.ta1 = float4(0.0);
    o.tinfo = 0u;
    uint  vk  = md_draw_vertex(vid, base_vertex);
    Elem  el  = decode_work(a.batches, v.batch_count, list_entry(a, base_instance + md_draw_instance(iid, base_instance)));
    Batch b   = batch_inst(a.batches, el.slot, el.inst);
    PolyPart pp;
    Geo   g   = poly_geo_part(v, b, el.inst, el.e, fade_again(b, a.list), pp);     // the state lists' fade here
    if (!g.ok) return o;
    o.pos   = poly_box_corner(v, pp, vk);
    o.pe    = uint4(0u, el.inst, el.e, el.slot);
    o.idv   = elem_id(a.batches, el);
    o.state = g.st;
    Mat    T  = inst_transform(b, el.inst);
    Mat    Tp = inst_transform_prev(b, el.inst);
    float3 dm = float3(0.0);                            // the corners' mean move, as poly_eval's
    for (uint k = 0u; k < pp.n; ++k) {
        uint   pk = point_of(b, el.e, k, pp.n);
        float3 lk = load_pos(b, pk);
        dm += mulp(T, lk) - mulp(Tp, lk - load_vel(b, pk) * v.dt);
    }
    Mat cp = M(v, cv_prev);
    o.pcen = mul4(cp, float4(pp.c, 1.0)) - prev_offset(v, dm / float(max(pp.n, 1u)));
    o.jit = to_pixels(v, mul4(M(v, proj), float4(pp.c, 1.0))) - to_pixels(v, mul4(M(v, proj_cur), float4(pp.c, 1.0)));
    uint cc[POLY_MAX];
    [ForceUnroll] for (uint k = 0u; k < POLY_MAX; ++k) cc[k] = k < pp.n ? attr_color_packed(b, attr_of(b, point_of(b, el.e, k, pp.n))) : 0u;
    o.col0  = uint4(cc[0], cc[1], cc[2], cc[3]);
    o.col1  = uint4(cc[4], cc[5], cc[6], cc[7]);
    o.desat = color_desat(b, el.e);
    if (pp.circle) {
        o.tc  = float4(pp.c, pp.R);
        o.tn  = float4(pp.nrm, pp.r);
        o.tt  = float4(pp.tng, 0.0);
        o.ta0 = float4(pp.ang[0], pp.ang[1], pp.ang[2], pp.ang[3]);
        o.ta1 = float4(pp.ang[4], pp.ang[5], pp.ang[6], pp.ang[7]);
        o.tinfo = pp.n | (pp.dashes << 8) | (1u << 16);
    }
    return o;
}

SplineHit poly_fragment_hit(ViewData v, Ray r, SplineV i) {
    return poly_hit(r, poly_part(v, batch_inst(MD_ARGS.batches, i.pe.w, i.pe.y), i.pe.y, i.pe.z, true));
}

// Polygons shade in the raster, as spheres and capsules do (ShadedOut): the
// colour and the motion the resolve made of their pixels (poly_eval), from the
// part the fragment hit and what the vertex stage handed over, rather than the
// resolve's hit of it again per pixel (resolve_poly: 0.8 ms of the GTX 1060's
// licorice close-up of 6ncl, its aromatic circles)
[shader("fragment")]
ShadedOut polygon_fs(SplineV i) {
    ViewData v = MD_ARGS.vd;
    ShadedOut o;
    o.id     = i.idv;
    o.n      = float2(0.0);
    o.color  = float4(0.0);
    o.motion = float2(0.0);
    if (v.dbg_probe == 1u) { o.depth = i.pos.z; o.color = float4(1.0); return o; }     // the probe: the proxy as it is
    Batch     b  = batch_inst(MD_ARGS.batches, i.pe.w, i.pe.y);
    PolyPart  pp;
    if ((i.tinfo >> 16) != 0u) {
        // a circle: its torus from the vertex stage
        pp.ok = true; pp.planar = true; pp.circle = true;
        pp.n  = i.tinfo & 0xFFu; pp.dashes = (i.tinfo >> 8) & 0xFFu;
        pp.c  = i.tc.xyz; pp.R = i.tc.w; pp.nrm = i.tn.xyz; pp.r = i.tn.w; pp.h = i.tn.w; pp.tng = i.tt.xyz;
        float ang[POLY_MAX] = { i.ta0.x, i.ta0.y, i.ta0.z, i.ta0.w, i.ta1.x, i.ta1.y, i.ta1.z, i.ta1.w };
        [ForceUnroll] for (uint k = 0u; k < POLY_MAX; ++k) { pp.ang[k] = ang[k]; pp.q[k] = float3(0.0); }
    } else {
        pp = poly_part(v, b, i.pe.y, i.pe.z, true);
    }
    Ray       r  = pixel_ray(v, i.pos.xy);
    SplineHit ph = poly_hit(r, pp);
    if (ph.t < 0.0) discard;
    float3 pv = r.o + r.d * ph.t;
    // its colour as poly_eval's: the first corner's, a circle's around it between its corners'
    uint  cc[POLY_MAX] = { i.col0.x, i.col0.y, i.col0.z, i.col0.w, i.col1.x, i.col1.y, i.col1.z, i.col1.w };
    float4 c = unpack_rgba8(cc[0]);
    if (pp.circle) {
        float3 q  = pv - pp.c;
        uint   kc;
        float  u;
        circle_segment(pp, circle_angle(float2(dot(q, pp.tng), dot(q, cross(pp.nrm, pp.tng)))), kc, u);
        uint   k1 = kc + 1u < pp.n ? kc + 1u : 0u;
        float  kk = saturate((u - 0.5) / max(1.0 - saturate(b.sharpness), 1e-3) + 0.5);
        c = lerp(unpack_rgba8(cc[kc]), unpack_rgba8(cc[k1]), kk);
    }
    o.n      = oct_encode(ph.n);
    o.color  = finish_color(c.rgb, i.desat, b.tint, b.unlit != 0u);
    float3 dp   = pv - pp.c;
    float4 prev = i.pcen + v.cv_prev0 * dp.x + v.cv_prev1 * dp.y + v.cv_prev2 * dp.z;     // cv_prev's columns: the arguments' (constant)
    o.motion = (i.pos.xy - i.jit) - to_pixels(v, prev);
    o.depth  = capsule_depth(clip_depth(v, pv));
    return o;
}

[shader("fragment")]
DepthOut polygon_depth_fs(SplineV i) {
    ViewData v = MD_ARGS.vd;
    DepthOut o;
    if (v.dbg_probe == 1u) { o.depth = i.pos.z; return o; }     // the probe: the proxy as it is
    Ray   r = pixel_ray(v, i.pos.xy);
    float t = poly_fragment_hit(v, r, i).t;
    if (t < 0.0) discard;
    o.depth = capsule_depth(clip_depth(v, r.o + r.d * t));
    return o;
}

[shader("fragment")]
MaskOut polygon_mask_fs(SplineV i) {
    ViewData v = MD_ARGS.vd;
    Ray   r = pixel_ray(v, i.pos.xy);
    float t = poly_fragment_hit(v, r, i).t;
    if (t < 0.0) discard;
    MaskOut o;
    o.m     = float4(0.0, mark_value(i.state, 1u), 0.0, mark_value(i.state, 2u));
    o.depth = capsule_depth(clip_depth(v, r.o + r.d * t));
    return o;
}

// Triangles, as they are: a corner a vertex, the depth the raster's own. The
// resolve takes their hit again (eval_hit), with the spheres and capsules;
// they write no normal here.
struct TriangleV {
    float4 pos : SV_Position;
    nointerpolation uint2 idv   : IDV;
    nointerpolation uint  state : STATE;
};

// A corner of the triangle at entry i of the draw's list
TriangleV triangle_corner(Args a, uint i, uint corner) {
    ViewData  v = a.vd;
    TriangleV o;
    Elem  el     = decode_work(a.batches, v.batch_count, list_entry(a, i));
    Batch b      = batch_inst(a.batches, el.slot, el.inst);
    Mat   T      = inst_transform(b, el.inst);
    float3 l;
    if ((b.flags & F_MESHLETS) != 0u) {         // (the state lists' triangles: the masks)
        Meshlet ml = meshlet_at(b, el.e >> 6);
        l = meshlet_pos(b, ml, meshlet_tri(b, ml, min(el.e & 63u, max(ml.tc, 1u) - 1u))[corner]);
    } else {
        l = load_pos(b, point_of(b, el.e, corner, 3u));
    }
    float3 q     = mulp(M(v, view), mulp(T, l));
    o.pos   = mul4(M(v, proj), float4(q, 1.0));
    o.idv   = elem_id(a.batches, el);
    o.state = 0u;
    if (a.mode == 1u) {                 // the masks': its state bits
        bool vis;
        o.state = tri_state(b, tri_points(b, el.e), vis);
    }
    return o;
}

[shader("vertex")]
TriangleV triangle_vs(uint vid : SV_VertexID, uint iid : SV_InstanceID,
                      uint base_vertex : SV_StartVertexLocation, uint base_instance : SV_StartInstanceLocation) {
    return triangle_corner(MD_ARGS, base_instance + md_draw_instance(iid, base_instance), md_draw_vertex(vid, base_vertex));
}

// Triangles sharing their vertices: a list of them (hw4, tr4) as an index buffer, made after the cull that wrote it.
// An index names a corner of an entry, 3 entry + corner, which is all the vertex stage needs; of the corners of 64
// consecutive entries that are the same point of the same instance, all name the first. A run of entries is of one
// cluster mostly (a wave's appended together), so a mesh's corner is transformed about once or twice, not six times.
// What a triangle is (its id) is no vertex's then: a vertex is several's. It is kept beside (tri_id) and looked up in
// the fragment stage by SV_PrimitiveID.
// mode 1, 2: the phase's of hw4; 3: tr4's, both phases'.
groupshared uint3 gs_tp[64];        // each entry's points
groupshared uint2 gs_ti[64];        // its batch and instance
[shader("compute")]
[numthreads(64, 1, 1)]
void triangles_index(uint3 gid : SV_GroupID, uint gi : SV_GroupIndex) {
    Args  a = MD_ARGS;
    Lists L = lists_at(a.lists);
    bool  tr = a.mode == 3u;
    uint2 hn = tr ? uint2(min(L.counters[C_TR + 2u], L.cap(L_TR4)), 0u) : held(L.counters[C_HWT1], L.counters[C_HWT2], L.cap(L_HW4), a.mode);
    uint  at = tr ? L.cap(L_HW4) + 1u : 0u;             // where the list's triangles start in tri_index
    for (uint bi = gid.x; 64u * bi < hn.x; bi += 65535u) {      // uniform over the group
        uint first = hn.y + 64u * bi, t = first + gi;
        bool mine  = 64u * bi + gi < hn.x;
        uint3 p    = uint3(~0u, ~0u, ~0u);
        uint2 of   = uint2(~0u, ~0u);
        if (mine) {
            Elem  el = decode_work(a.batches, a.vd.batch_count, tr ? L.tr4[t] : L.hw4[t]);
            Batch b  = batch_inst(a.batches, el.slot, el.inst);
            p  = tri_points(b, el.e);
            of = uint2(el.slot, el.inst);
            L.tri_id[at + t] = elem_id(a.batches, el);
        }
        gs_tp[gi] = p;
        gs_ti[gi] = of;
        GroupMemoryBarrierWithGroupSync();
        uint nv = 0u;                   // its corners no earlier entry has
        if (mine) {
            // the first entry with each point, its own at the latest
            uint3 own = uint3(3u * gi, 3u * gi + 1u, 3u * gi + 2u);
            uint  found = 0u;
            for (uint j = 0u; j < gi && found != 7u; ++j) {
                if (any(gs_ti[j] != of)) continue;
                uint3 q = gs_tp[j];
                [ForceUnroll] for (uint k = 0u; k < 3u; ++k) {
                    if ((found & (1u << k)) != 0u) continue;
                    uint c = q.x == p[k] ? 0u : q.y == p[k] ? 1u : q.z == p[k] ? 2u : 3u;
                    if (c < 3u) { own[k] = 3u * j + c; found |= 1u << k; }
                }
            }
            uint* o = L.tri_index + 3u * (at + t);
            o[0] = 3u * first + own.x;
            o[1] = 3u * first + own.y;
            o[2] = 3u * first + own.z;
            nv = 3u - countbits(found);
        }
        wave_add(L.counters + C_TRIV, nv);
        GroupMemoryBarrierWithGroupSync();
    }
}

struct TriangleIV {
    float4 pos : SV_Position;
};

[shader("vertex")]
TriangleIV triangle_ix_vs(uint vid : SV_VertexID, uint base_vertex : SV_StartVertexLocation) {
    uint i = md_draw_vertex(vid, base_vertex);
    TriangleIV o;
    o.pos = triangle_corner(MD_ARGS, i / 3u, i % 3u).pos;
    return o;
}

// The id of a draw's triangle `prim`: the draw's first is the list's first of its phase
uint2 triangle_ix_id(Args a, uint prim) {
    Lists L = lists_at(a.lists);
    uint first = a.list == 12u ? L.cap(L_HW4) + 1u : a.list == 17u ? min(L.counters[C_HWT1], L.cap(L_HW4)) : 0u;
    return L.tri_id[first + prim];
}

struct TriOut {
    uint2  id : SV_Target0;
    float2 n  : SV_Target1;
};

[shader("fragment")]
TriOut triangle_fs(TriangleV i) {
    TriOut o;
    o.id = i.idv;
    o.n  = float2(0.0);
    return o;
}

[shader("fragment")]
TriOut triangle_ix_fs(TriangleIV i, uint prim : SV_PrimitiveID) {
    TriOut o;
    o.id = triangle_ix_id(MD_ARGS, prim);
    o.n  = float2(0.0);
    return o;
}

struct TriMaskOut {
    float4 m : SV_Target0;
};

[shader("fragment")]
TriMaskOut triangle_mask_fs(TriangleV i) {
    TriMaskOut o;
    o.m = float4(0.0, mark_value(i.state, 1u), 0.0, mark_value(i.state, 2u));
    return o;
}

// Meshlets in hardware: a meshlet an instance (its slot: mhw's, or past its spare mtr's), its 64 triangles three
// vertices each, what each is by a flat varying (triangle_fs). A triangle past its count, or with a corner not visible,
// degenerate (its first corner thrice). Never over an index buffer with SV_PrimitiveID: slower on an RTX 3080 at every
// size tried.
[shader("vertex")]
TriangleV meshlet_vs(uint vid : SV_VertexID, uint iid : SV_InstanceID,
                      uint base_vertex : SV_StartVertexLocation, uint base_instance : SV_StartInstanceLocation) {
    Args       a  = MD_ARGS;
    ViewData   v  = a.vd;
    uint       s  = base_instance + md_draw_instance(iid, base_instance);
    uint       k  = md_draw_vertex(vid, base_vertex);
    uint       t  = k / 3u, corner = k - 3u * t;
    MeshletEnt me = meshlet_ent(a.batches, meshlet_slot_entry(lists_at(a.lists), s));
    Batch      b  = batch_inst(a.batches, me.slot, me.inst);
    Meshlet    ml = meshlet_at(b, me.m);
    Mat        T  = inst_transform(b, me.inst);
    uint3      c  = meshlet_tri(b, ml, min(t, max(ml.tc, 1u) - 1u));
    bool       dr = t >= ml.tc || !meshlet_tri_visible(b, ml, c);
    float3     q  = mulp(M(v, view), mulp(T, meshlet_pos(b, ml, dr ? c.x : c[corner])));
    TriangleV  o;
    o.pos = mul4(M(v, proj), float4(q, 1.0));
    Elem el;
    el.slot = me.slot;
    el.inst = me.inst;
    el.e    = MESHLET_TRIS * me.m + t;
    o.idv   = elem_id(a.batches, el);
    o.state = 0u;
    return o;
}

// ---------------------------------------------------------------------------
// The K-buffer (TRANSPARENCY)
// ---------------------------------------------------------------------------
// Per pixel the kbuf_k nearest transparent fragments in front of the opaque
// surface, as (depth bits << 32 | work index), nearest (largest) first, 0
// empty: the cascade of 64-bit maxima that return the old value. A fragment
// takes the first slot; what it displaces (the farther of the two) takes the
// next, and so on until an empty slot or the last: whatever the order of the
// fragments, the slots end as the K largest values, sorted. A fragment no
// nearer than the last slot's reads that once and costs no atomic (a stale
// read costs only atomics that change nothing). Depth bits compare as
// unsigned because depths are not negative; ties go by the work index.
//
// The fragments test the opaque depth themselves (sampled, Args.src): their
// atomics come before any depth test the pass could make, and the pass has
// no depth attachment.

// Where a pixel's slots are: the one place that knows the K-buffer's layout
// (a tiled one would page here). The fallback's are the same 8 bytes a
// slot as 32-bit words: K depths, then K payloads.
uint64_t* kb_slots(Args a, uint2 px) {
    Lists L = lists_at(a.lists);
    return L.kbuf + (px.y * a.width + px.x) * L.kbuf_k;
}
uint* kb_words(Args a, uint2 px) {
    Lists L = lists_at(a.lists);
    return L.kbuf32 + (px.y * a.width + px.x) * 2u * L.kbuf_k;
}

// Slot k of a pixel as (depth << 32 | work index), either way: 0 past the
// last; ~0 a slot of the fallback's that no fragment claimed (never, unless
// its two passes saw different fragments)
uint64_t kb_entry(Args a, uint2 px, uint k) {
    Lists L = lists_at(a.lists);
    if (L.kbuf_split == 0u) return kb_slots(a, px)[k];
    uint* w = kb_words(a, px);
    uint  d = w[k], e = w[L.kbuf_k + k];
    if (d == 0u) return 0u;
    if (e == 0u) return ~uint64_t(0);
    return (uint64_t(d) << 32) | uint64_t(e - 1u);
}

// The 64-bit maximum that returns what was there, which the cascade below
// takes. Metal has no such form (only atomic_max_explicit on atomic_ulong,
// which returns nothing: atomic_max_u64): there md_gpu reports no
// atomic_int64, md_render makes no *_kb_fs pipeline and takes the two-pass
// fallback (kb2_insert), and this compiles to nothing that runs.
uint64_t atomic_fetch_max_u64(uint64_t* p, uint64_t v) {
    __target_switch {
    case metal:
        return 0u;
    default:
        return ((Atomic<uint64_t>*)p)->max(v);
    }
}

// A fragment of the element of `idv` at depth `d` (reverse Z), pixel px
void kb_insert(Args a, uint2 px, uint2 idv, float d) {
    if (!in_target(a, px)) return;
    if (!(d > a.src.Load(int3(int2(px), 0)))) return;      // behind or on the opaque surface
    uint      K  = a.lists->kbuf_k;
    uint64_t* sl = kb_slots(a, px);
    uint      ent = a.batches[(idv.y >> 20) - 1u].work_offset + idv.x;   // the work index (within 2^31: idv.y's low bits 0)
    uint64_t  val = (uint64_t(asuint(d)) << 32) | uint64_t(ent);
    if (sl[K - 1u] >= val) return;
    for (uint k = 0u; k < K; ++k) {
        uint64_t old = atomic_fetch_max_u64(sl + k, val);
        if (old == 0u) return;
        val = min(old, val);
    }
}

// The fallback without the fetching 64-bit maximum: two passes over the
// same fragments, whose depths are bit for bit the same in both (one
// shader). Args.mode 3: the depths' cascade, as kb_insert's with 32-bit
// maxima (equal depths take a slot each). Mode 4: each fragment claims a
// slot of its depth that has no payload yet (the work index + 1): the
// slots of a depth are as many as its fragments in the K nearest, which
// all claim one.
void kb2_insert(Args a, uint2 px, uint2 idv, float d) {
    if (!in_target(a, px)) return;
    if (!(d > a.src.Load(int3(int2(px), 0)))) return;
    uint  K  = a.lists->kbuf_k;
    uint* w  = kb_words(a, px);
    uint  dv = asuint(d);
    if (a.mode == 3u) {
        if (w[K - 1u] >= dv) return;
        for (uint k = 0u; k < K; ++k) {
            uint old = ((Atomic<uint>*)(w + k))->max(dv);
            if (old == 0u) return;
            dv = min(old, dv);
        }
        return;
    }
    uint ent1 = a.batches[(idv.y >> 20) - 1u].work_offset + idv.x + 1u;
    for (uint k = 0u; k < K; ++k) {
        uint dk = w[k];
        if (dk < dv) return;                                // sorted: no slot of its depth further on
        if (dk == dv && ((Atomic<uint>*)(w + K + k))->compareExchange(0u, ent1) == 0u) return;
    }
}

[shader("fragment")]
float4 sphere_kb2_fs(SphereV i) : SV_Target0 {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    Ray   r = pixel_ray(v, i.pos.xy);
    float t = sphere_hit(r, i.sph.xyz, i.sph.w, false);
    if (t < 0.0) discard;
    kb2_insert(a, uint2(i.pos.xy), i.idv, clip_depth(v, r.o + r.d * t));
    return float4(0.0);
}

[shader("fragment")]
float4 capsule_kb2_fs(CapsuleV i) : SV_Target0 {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    Ray   r = pixel_ray(v, i.pos.xy);
    float t = capsule_fragment_hit(r, i);
    if (t < 0.0) discard;
    kb2_insert(a, uint2(i.pos.xy), i.idv, capsule_depth(clip_depth(v, r.o + r.d * t)));
    return float4(0.0);
}

[shader("fragment")]
float4 triangle_kb2_fs(TriangleV i) : SV_Target0 {
    kb2_insert(MD_ARGS, uint2(i.pos.xy), i.idv, i.pos.z);
    return float4(0.0);
}

[shader("fragment")]
float4 sphere_kb_fs(SphereV i) : SV_Target0 {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    Ray   r = pixel_ray(v, i.pos.xy);
    float t = sphere_hit(r, i.sph.xyz, i.sph.w, false);
    if (t < 0.0) discard;
    kb_insert(a, uint2(i.pos.xy), i.idv, clip_depth(v, r.o + r.d * t));
    return float4(0.0);
}

[shader("fragment")]
float4 capsule_kb_fs(CapsuleV i) : SV_Target0 {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    Ray   r = pixel_ray(v, i.pos.xy);
    float t = capsule_fragment_hit(r, i);
    if (t < 0.0) discard;
    kb_insert(a, uint2(i.pos.xy), i.idv, capsule_depth(clip_depth(v, r.o + r.d * t)));
    return float4(0.0);
}

[shader("fragment")]
float4 triangle_kb_fs(TriangleV i) : SV_Target0 {
    kb_insert(MD_ARGS, uint2(i.pos.xy), i.idv, i.pos.z);
    return float4(0.0);
}

[shader("fragment")]
float4 triangle_kb2_ix_fs(TriangleIV i, uint prim : SV_PrimitiveID) : SV_Target0 {
    kb2_insert(MD_ARGS, uint2(i.pos.xy), triangle_ix_id(MD_ARGS, prim), i.pos.z);
    return float4(0.0);
}

[shader("fragment")]
float4 triangle_kb_ix_fs(TriangleIV i, uint prim : SV_PrimitiveID) : SV_Target0 {
    kb_insert(MD_ARGS, uint2(i.pos.xy), triangle_ix_id(MD_ARGS, prim), i.pos.z);
    return float4(0.0);
}

// ---------------------------------------------------------------------------
// Resolve
// ---------------------------------------------------------------------------

struct Hit {
    bool   valid;
    uint   batch;
    uint   instance;
    uint   element;
    float3 p_view;
    float3 n_view;
    float3 p_world;
    float3 p_world_prev;        // where that surface point was at the previous raster
    float4 color;               // sRGB-encoded, before tint
    uint   attr;                // of the nearest point
    uint   id;
};

float4 unpack_rgba8(uint c) {
    return float4(float(c & 0xFFu), float((c >> 8) & 0xFFu), float((c >> 16) & 0xFFu), float(c >> 24)) / 255.0;
}

// A finished colour (finish_color) as the RGBA8 colour target stores it, for a vertex stage to pass in one word,
// not four (unpack_rgba8 gives the same bytes back to the target: render.forward_matches_resolve)
uint pack_target_rgba8(float4 c) {
    float4 q = round(saturate(c) * 255.0);
    return uint(q.x) | (uint(q.y) << 8) | (uint(q.z) << 16) | (uint(q.w) << 24);
}

float4 attr_color(Batch b, uint ai) { return unpack_rgba8(attr_color_packed(b, ai)); }
// a sphere's: its point's own (F_PT_COLOR), else its attribute's
uint sphere_color_packed(Batch b, uint pi, uint ai) {
    if ((b.flags & F_PT_COLOR) != 0u) return ((uint*)b.cap_side)[pi];
    return attr_color_packed(b, ai);
}

uint attr_color_packed(Batch b, uint ai) {
    uint c;
    if (b.color_mode == COLOR_UNIFORM) {
        c = b.uniform_color;
    } else if (b.color_mode == COLOR_PALETTE) {
        uint idx = 0u;
        if ((b.flags & F_PALETTE_IDX) != 0u) {
            uint pi = (b.ao_ & 1u) != 0u ? attr_paged(b.p->page_palette_index, b.p->attr_pages2, 5u, ai) : ai;
            uint w = b.palette_index[gated(b, F_PALETTE_IDX, pi) >> 1];
            idx = ((pi & 1u) != 0u) ? (w >> 16) : (w & 0xFFFFu);
        }
        if (idx >= b.palette_count) idx = 0u;
        c = b.palette_count > 0u ? b.palette[idx] : 0xFFFFFFFFu;     // idx < palette_count, else 0
    } else {
        uint ci = (b.ao_ & 1u) != 0u ? attr_paged(b.p->page_color, b.p->attr_pages2, 0u, ai) : ai;
        c = ((b.flags & F_COLOR) != 0u) ? b.color[gated(b, F_COLOR, ci)] : 0xFFFFFFFFu;
    }
    return c;
}

float3 srgb_to_linear(float3 c) {
    return select(c <= 0.04045, c / 12.92, pow((c + 0.055) / 1.055, 2.4));
}

float3 linear_to_srgb(float3 c) {
    return select(c <= 0.0031308, c * 12.92, 1.055 * pow(c, 1.0 / 2.4) - 0.055);
}

// An element's desaturation: its batch's, more where the batch desaturates
// what is not marked and it is not
float color_desat(Batch b, uint e) {
    float ds = b.desaturate;
    if (b.desat_unmarked > 0.0 && (b.flags & F_MARKS) != 0u && (elem_state(b, e) & 1u) == 0u) ds = 1.0 - (1.0 - ds) * (1.0 - b.desat_unmarked);
    return ds;
}

// A colour (sRGB-encoded) as the colour target holds it (md_render_targets_t):
// desaturated by ds and tinted, alpha 1, or 1 / 255 for an unlit batch. The
// raster's (forward) and the resolve's, so that both give the same bits.
float4 finish_color(float3 srgb, float ds, float4 tint, bool unlit) {
    float3 lin = srgb_to_linear(srgb);
    float  g   = dot(lin, float3(0.2126, 0.7152, 0.0722));
    lin = lerp(lin, float3(g), saturate(ds));
    lin = lerp(lin, lin * tint.rgb, saturate(tint.a));
    return float4(linear_to_srgb(saturate(lin)), unlit ? 1.0 / 255.0 : 1.0);
}

// A float's half bits, rounded to the nearest (ties away from zero), for finite values within the half's range
// (f32tof16 declares Int16, which not every device has): its bits rebiased by 2^-112 and shifted down. Below the
// half's normals the product is a float denormal and the shift gives the half's (where denormals are not flushed).
uint float_to_half(float f) {
    uint s = (asuint(f) >> 16) & 0x8000u;
    uint h = (asuint(abs(f) * 1.925929944387236e-34) + 0x1000u) >> 13;     // 2^-112
    return s | min(h, 0x7BFFu);
}

// (md_compose.slang's: the splats' normals, kept as the layers')
float half_to_float(uint h) {
    float f = asfloat((h & 0x7FFFu) << 13) * 5.192296858534828e33;   // 2^112
    return (h & 0x8000u) != 0u ? -f : f;
}
float3 oct_decode(float2 e) {
    float3 n = float3(e, 1.0 - abs(e.x) - abs(e.y));
    if (n.z < 0.0) {
        float2 s = select(n.xy >= 0.0, float2(1.0), float2(-1.0));
        n.xy = (1.0 - abs(n.yx)) * s;
    }
    return normalize(n);
}

float2 oct_encode(float3 n) {
    n /= (abs(n.x) + abs(n.y) + abs(n.z));
    float2 p = n.xy;
    if (n.z < 0.0) {
        float2 s = select(p >= 0.0, float2(1.0), float2(-1.0));
        p = (1.0 - abs(p.yx)) * s;
    }
    return p;
}

// ---- Values (COLOR_VALUES, md_render_values_t) ---------------------------------------------
// A triangle coloured by a value per point: the value interpolated at the pixel, mapped to a colour there, and its
// isolines as md_compose draws a colour field's on an isosurface (apply_isolines): a line of value u is |f - u| / g
// pixels away, g the value's change from this pixel to the next across and down, where their rays meet the triangle's
// plane, on which the value is linear.

// A point's value; its index gated to 0 without values (no_null: the block of zeros)
float tri_value_of(Batch b, uint pi) {
    return b.p->tri_value[b.p->tri_vmap_count != 0u ? pi * (b.p->tri_vstride >> 2) : 0u];
}

// The map's colour at value f, in the entries' sRGB, linear between them as an RGBA8 texture filters; clamped to the
// range, and a value that is not finite the first entry's
float4 values_color(Batch b, float f) {
    uint  n  = max(b.p->tri_vmap_count, 2u);
    float t  = (f - b.p->tri_vbeg) * b.p->tri_vinv_ext;
    t = t >= 0.0 ? min(t, 1.0) : 0.0;
    float x  = t * float(n - 1u);
    uint  i0 = min(uint(x), n - 2u);
    uint  g  = b.p->tri_vmap_count != 0u ? 1u : 0u;      // gated, as tri_value_of
    return lerp(unpack_rgba8(b.p->tri_vmap[i0 * g]), unpack_rgba8(b.p->tri_vmap[(i0 + 1u) * g]), x - float(i0));
}

// The value at the point where the ray o + s d meets the plane of the triangle q0 + u e1 + v e2 (view space), of the
// corners' values fv: the unclamped weights of that point (Moller-Trumbore). Edge on, fc: no change.
float tri_plane_value(float3 o, float3 d, float3 q0, float3 e1, float3 e2, float3 fv, float fc) {
    float3 pv  = cross(d, e2);
    float  det = dot(e1, pv);
    if (abs(det) < 1.0e-30) return fc;
    float  id  = 1.0 / det;
    float3 tv  = o - q0;
    float  bu  = dot(tv, pv) * id, bv = dot(d, cross(tv, e1)) * id;
    return fv.x * (1.0 - bu - bv) + fv.y * bu + fv.z * bv;
}

float values_line(float d, float w) { return saturate(0.5 * w + 0.5 - d); }

// The isolines over colour c at value f, g its change per pixel: those of tri_viso dark with a light rim, the
// transient one light with a dark rim (md_compose's apply_isolines). Painted into the colour before it is shaded, so
// a transparent surface's lines are as opaque as it is. Nothing where f or g is not finite.
float4 values_isolines(Batch b, float4 c, float f, float g) {
    const float3 DARK  = float3(0.02);
    const float3 LIGHT = float3(0.95);
    const float  RIM   = 2.0;           // pixels, both sides together
    if (!(abs(f) < 3.0e38) || !(g < 3.0e38)) return c;
    float w  = b.p->tri_viso_width, ig = 1.0 / max(g, 1.0e-30);
    float core = 0.0, rim = 0.0;
    uint  n  = min(b.p->tri_viso_count, 8u);
    for (uint i = 0u; i < n; ++i) {
        float d = abs(f - (i < 4u ? b.p->tri_viso0[i] : b.p->tri_viso1[i - 4u])) * ig;
        core = max(core, values_line(d, w));
        rim  = max(rim,  values_line(d, w + RIM));
    }
    c.rgb = lerp(c.rgb, LIGHT, rim);
    c.rgb = lerp(c.rgb, DARK, core);
    if (b.p->tri_viso_hover != 0u) {
        float d  = abs(f - b.p->tri_viso_hover_value) * ig;
        c.rgb = lerp(c.rgb, DARK, values_line(d, w + RIM));
        c.rgb = lerp(c.rgb, LIGHT, values_line(d, w));
    }
    return c;
}

// SPL 0: spheres and capsules; 1: splines and polygons; 2: splines; 3:
// polygons (the others' pixels come back invalid). The resolve takes the
// heavy kinds a kernel each (2, 3), with zd, the raster's depth at the
// pixel: the raster hit them and wrote the normal (VisOut), so the point is
// the depth's and no hit is taken again; n_view is left unset. The pick
// (1) has neither and takes the hit.
Hit eval_hit<let SPL : int>(ViewData v, BatchData* batches, uint2 idv, float2 pix, float zd) {
    Hit h;
    h.valid = false;
    uint slot1 = idv.y >> 20;
    if (slot1 == 0u) return h;
    h.batch = slot1 - 1u;
    Batch b = batch_at(batches, h.batch);
    uint2 ie = split_linear(idv, max(b.count, 1u));
    h.instance = ie.x;
    h.element  = ie.y;
    b = with_inst(b, h.instance);
    h.id       = elem_id(b, h.element);
    h.attr     = 0xFFFFFFFFu;
    if (b.kind == KIND_EXTERNAL) return h;

    Mat   T  = inst_transform(b, h.instance);
    Mat   Tp = inst_transform_prev(b, h.instance);
    float s  = length(T.c0.xyz);
    Ray   r  = pixel_ray(v, pix);

    if (SPL == 0 && b.kind == KIND_SPHERES) {
        uint   pi  = point_of(b, h.element, 0u, 1u);
        float3 lc  = load_pos(b, pi);
        float3 cw  = mulp(T, lc);
        float3 cwp = mulp(Tp, lc - load_vel(b, pi) * v.dt);
        float3 c   = mulp(M(v, view), cw);
        float  rad = sphere_radius(b, pi) * s;
        if ((b.flags & F_FADE) != 0u && (b.flags & F_FADE_SHRINK) != 0u) rad *= fade_size(fade_ts_keyed(v, b, T, pi, fade_point(b, pi)));   // as element_geo
        float  t   = sphere_hit(r, c, rad, true);
        h.p_view   = r.o + r.d * t;
        h.n_view   = normalize(h.p_view - c);
        h.p_world  = mulp(M(v, inv_view), h.p_view);
        h.p_world_prev = h.p_world - (cw - cwp);
        h.attr     = attr_of(b, pi);
        h.color    = unpack_rgba8(sphere_color_packed(b, pi, h.attr));
        h.valid    = true;
    } else if (SPL == 0 && b.kind == KIND_CAPSULES) {
        uint2  pp  = capsule_pair(b, h.element);
        uint   p0  = pp.x;
        uint   p1  = pp.y;
        float3 l0  = load_pos(b, p0);
        float3 l1  = load_pos(b, p1);
        bool   split;
        capsule_images(b, l0, l1, split);       // drawn: as element_geo
        float3 w0  = mulp(T, l0);
        float3 w1  = mulp(T, l1);
        float3 w0p = mulp(Tp, l0 - load_vel(b, p0) * v.dt);
        float3 w1p = mulp(Tp, l1 - load_vel(b, p1) * v.dt);
        float3 pa  = mulp(M(v, view), w0);
        float3 pb  = mulp(M(v, view), w1);
        float3 mid = 0.5 * (pa + pb);
        bool   shaped = (b.flags & F_SHAPED) != 0u;
        float  rad = shaped ? capsule_scale(b, h.element) * s : capsule_radius(b, h.element) * s;   // as element_geo
        float3 side = (b.flags & F_DISPLACED) != 0u ? capsule_side(v, T, s, b, h.element, pa, pb) : float3(0.0);
        float3 qa  = pa, qb = pb;               // a dash's: trimmed
        bool   dashed = (b.flags & F_DASHED) != 0u && dash_trim(b, p0, p1, s, rad, qa, qb);
        if ((b.flags & F_FADE) != 0u && (b.flags & F_FADE_SHRINK) != 0u) {     // as element_geo
            if ((b.flags & F_FADE_KEY) != 0u)
                rad *= min(fade_size(fade_ts_keyed(v, b, T, p0, fade_point(b, p0))), fade_size(fade_ts_keyed(v, b, T, p1, fade_point(b, p1))));
            else
                rad *= fade_size(fade_ts(b, -0.5 * (qa.z + qb.z)));
        }
        if ((b.flags & F_DISPLACED) != 0u) {        // as element_geo
            capsule_displace(b, h.element, side, rad, qa, qb);
            if (dashed) { float3 dsp = side * (b.cap_offset * rad); pa += dsp; pb += dsp; } else { pa = qa; pb = qb; }
        }
        // The whole, which colours the half and moves it; the half, which is hit
        float3 fa  = pa, fb = pb;
        if (split) {
            capsule_cut(b, mid, pa, pb);
            if (dashed) capsule_cut(b, mid, qa, qb);
        }
        float3 dn  = float3(0.0);
        float  t;
        bool   shaped_hit_ok = false;
        if (dashed) {
            float2 dp = dash_pattern(b, length(qb - qa), s);
            t = dash_hit(r, qa, qb, rad, dp.x, dp.y, dn);
        } else if (shaped) {
            float3 sa = pa, sb = pb;                // as element_geo: cut at the near plane
            float2 rr;
            capsule_shape(v, b, rad, sa, sb, rr);
            ConeHit ch = shaped_hit(r, sa, sb, rr, (b.flags & F_FLAT) != 0u);
            t  = ch.t;
            dn = ch.n;
            shaped_hit_ok = t >= 0.0;
        } else {
            t = capsule_hit(r, pa, pb, rad);
        }
        if (t < 0.0) {
            // A rounding miss at the silhouette: the nearest point of the ray
            // to the axis stands in.
            float  tc;
            Ray    l  = ray_near_segment(r, pa, pb, tc);
            float3 ba = pb - pa;
            float3 oa = l.o - pa;
            float  bd = dot(ba, l.d);
            float  den = max(dot(ba, ba) - bd * bd, 1e-20);
            t = max(tc + (dot(oa, ba) * bd - dot(oa, l.d) * dot(ba, ba)) / den, 0.0);
        }
        h.p_view   = r.o + r.d * t;
        float k    = capsule_param(h.p_view, fa, fb);
        h.n_view   = dashed || shaped_hit_ok ? dn : normalize(h.p_view - lerp(pa, pb, capsule_param(h.p_view, pa, pb)));
        h.p_world  = mulp(M(v, inv_view), h.p_view);
        h.p_world_prev = h.p_world - lerp(w0 - w0p, w1 - w1p, k);
        uint   a0  = attr_of(b, p0);
        uint   a1  = attr_of(b, p1);
        h.attr     = k < 0.5 ? a0 : a1;
        float  sh  = saturate(b.sharpness);
        float  kk  = saturate((k - 0.5) / max(1.0 - sh, 1e-3) + 0.5);
        h.color    = lerp(attr_color(b, a0), attr_color(b, a1), kk);
        h.valid    = true;
    } else if (SPL == 0 && b.kind == KIND_TRIANGLES) {
        // The pixel's ray through the triangle's plane (Moller-Trumbore), its
        // barycentric weights clamped to the triangle: a pixel the raster
        // gave it lies in it but for rounding
        Tri    tr = tri_of(b, h.element, true);
        uint3  p  = tr.p;
        float3 l0 = tr.l0, l1 = tr.l1, l2 = tr.l2;
        float3 q0 = mulp(M(v, view), mulp(T, l0));
        float3 q1 = mulp(M(v, view), mulp(T, l1));
        float3 q2 = mulp(M(v, view), mulp(T, l2));
        float3 e1 = q1 - q0, e2 = q2 - q0;
        float3 pv = cross(r.d, e2);
        float  det = dot(e1, pv);
        float3 tv = r.o - q0;
        float3 qv = cross(tv, e1);
        float  id = det != 0.0 ? 1.0 / det : 0.0;
        float  bu = dot(tv, pv) * id, bv = dot(r.d, qv) * id;
        float  t  = det != 0.0 ? dot(e2, qv) * id : dot((q0 + q1 + q2) / 3.0 - r.o, r.d);   // edge on: its centre's depth
        float3 w  = max(float3(1.0 - bu - bv, bu, bv), float3(0.0));
        w /= max(w.x + w.y + w.z, 1e-30);
        h.p_view = r.o + r.d * max(t, 0.0);
        float3 n;
        if ((b.flags & F_TRI_NORMAL) != 0u) {
            n = load_normal(b, p.x) * w.x + load_normal(b, p.y) * w.y + load_normal(b, p.z) * w.z;
            n = mulv(M(v, view), mulv(T, n));
        } else {
            n = cross(e1, e2);
        }
        n = dot(n, n) > 0.0 ? normalize(n) : -r.d;
        // both sides, the one facing the eye: the triangle's own, which side of the surface is seen. Its smooth normal may
        // lean past the outline from there: held to it, not turned about to the opposite side
        float3 ng = cross(e1, e2);
        if (dot(ng, n) < 0.0) ng = -ng;
        if (dot(ng, r.d) > 0.0) n = -n;
        float  nd = dot(n, r.d);
        h.n_view = nd > 0.0 ? normalize(n - nd * r.d) : n;
        float3 d0 = mulp(T, l0) - mulp(Tp, l0 - load_vel(b, p.x) * v.dt);
        float3 d1 = mulp(T, l1) - mulp(Tp, l1 - load_vel(b, p.y) * v.dt);
        float3 d2 = mulp(T, l2) - mulp(Tp, l2 - load_vel(b, p.z) * v.dt);
        h.p_world      = mulp(M(v, inv_view), h.p_view);
        h.p_world_prev = h.p_world - (d0 * w.x + d1 * w.y + d2 * w.z);
        // its attribute: the corner of the largest weight; its colour the
        // corners' by the weights, sharpened (each raised to 1 / (1 - sharpness))
        uint  km = w.y > w.x ? (w.z > w.y ? 2u : 1u) : (w.z > w.x ? 2u : 0u);
        uint3 ai = uint3(attr_of(b, p.x), attr_of(b, p.y), attr_of(b, p.z));
        h.attr   = km == 0u ? ai.x : km == 1u ? ai.y : ai.z;
        float  sh = saturate(b.sharpness);
        float3 ws = sh >= 0.999 ? float3(km == 0u ? 1.0 : 0.0, km == 1u ? 1.0 : 0.0, km == 2u ? 1.0 : 0.0) : pow(w, float3(1.0 / (1.0 - sh)));
        ws /= max(ws.x + ws.y + ws.z, 1e-30);
        h.color  = attr_color(b, ai.x) * ws.x + attr_color(b, ai.y) * ws.y + attr_color(b, ai.z) * ws.z;
        if (b.color_mode == COLOR_VALUES && b.p->tri_vmap_count != 0u) {
            // by its value: the corners' by the plain weights, mapped here; and its isolines
            float3 fv = float3(tri_value_of(b, p.x), tri_value_of(b, p.y), tri_value_of(b, p.z));
            float  f  = dot(fv, w);
            float4 c  = values_color(b, f);
            if (b.p->tri_viso_count != 0u || b.p->tri_viso_hover != 0u) {
                Ray    rx = pixel_ray(v, pix + float2(1.0, 0.0));
                Ray    ry = pixel_ray(v, pix + float2(0.0, 1.0));
                float  fc = tri_plane_value(r.o, r.d, q0, e1, e2, fv, f);        // unclamped: the plane's, as its neighbours'
                float  gx = tri_plane_value(rx.o, rx.d, q0, e1, e2, fv, fc) - fc;
                float  gy = tri_plane_value(ry.o, ry.d, q0, e1, e2, fv, fc) - fc;
                c = values_isolines(b, c, f, length(float2(gx, gy)));
            }
            h.color = c;
        }
        h.valid  = true;
    } else if ((SPL == 1 || SPL == 2) && b.kind == KIND_SPLINES) {
        // Subsampled (spl_kept): the record the raster drew the part from, and its kept neighbours, from the map
        // spline_records wrote (checked: an entry of an earlier raster may be there), rather than the part made
        // again and its neighbours walked to, per pixel. Else (the pick, none in the map) the part made again.
        bool rec = false;
        uint ri = 0u, rnb = 0u;
        if (spl_strided(v, b)) {
            Lists L  = lists_at(MD_ARGS.lists);
            uint2 sm = L.smap[b.spl_base + h.instance * b.count + h.element];
            uint  nr = min(L.counters[C_HWS1] + L.counters[C_HWS2], L.cap(L_HW2));
            ri  = sm.x - 1u;
            rec = sm.x != 0u && ri < nr && L.hw2[ri] == b.work_offset + h.instance * b.count + h.element;
            rnb = sm.y;
        }
        if (SPL == 2) {
            h.p_view = unproject(M(v, inv_proj), pixel_ndc(v, pix), zd);
            h.n_view = float3(0.0, 0.0, 1.0);
        } else {
            // the part again, cut as the raster cut it (its bounds give the pieces;
            // not through spline_geo, which crashed lavapipe's pick kernel)
            SplinePart sp;
            uint       np;
            if (rec) {
                Lists L = lists_at(MD_ARGS.lists);
                sp = spline_record_part(L, ri);
                np = asuint(L.hw2b[SPLINE_RECORD * ri].w);  // its pieces, as the raster cut it
            } else {
                sp = spline_part(v, b, h.instance, h.element, true);
                Geo g;
                g.ok = true; g.faded = false; g.kind = 1u; g.st = 0u; g.rr = float2(0.0);
                spline_bounds(sp, g.a, g.b, g.r);            // as element_geo: the same pieces
                np = spline_pieces(v, sp, g);
            }
            SplineHit  sh = spline_hit(r, sp, np);
            if (sh.t < 0.0) {                               // a rounding miss at the silhouette: the nearest point to its control point
                sh.t = max(dot(sp.p2 - r.o, r.d), 0.0);
                sh.n = -r.d;
            }
            h.p_view = r.o + r.d * sh.t;
            h.n_view = sh.n;
        }
        // its move: the curve's at the hit's u, of the control points' moves
        // (the same weights), continuous along the spline where one move per
        // part (its control point's) cut steps into the motion at the joints
        uint       ie  = b.index[h.element];
        uint       pi  = ie & SPLINE_POINT;
        // (the record's centre is the part's without the fade: its widths alone differ)
        SplinePart sv  = rec ? spline_record_part(lists_at(MD_ARGS.lists), ri) : spline_part(v, b, h.instance, h.element, false);
        float      u   = sv.ok ? spline_nearest_u(sv, h.p_view) : 0.0;
        uint       nb  = rec ? rnb : spline_neighbours(h.instance, spl_strided(v, b), b, h.element, ie);
        // the move from the kept neighbours' points as they are, not blended (spl_ctl_pos: a walk per point, here
        // per pixel): the blend moves both ends of a move alike, by a fraction of a point's spacing
        SplineCtl  kc  = spline_controls_nb(h.instance, false, b, h.element, ie, 0.0, nb);
        SplineCtl  kp  = spline_controls_nb(h.instance, false, b, h.element, ie, v.dt, nb);
        SplinePart lc  = sv, lp = sv;
        lc.p0 = kc.p0; lc.p1 = kc.p1; lc.p2 = kc.p2; lc.p3 = kc.p3; lc.p4 = kc.p4;
        lp.p0 = kp.p0; lp.p1 = kp.p1; lp.p2 = kp.p2; lp.p3 = kp.p3; lp.p4 = kp.p4;
        float3 cw  = mulp(T, spline_centre(lc, u));
        float3 cwp = mulp(Tp, spline_centre(lp, u));
        h.p_world  = mulp(M(v, inv_view), h.p_view);
        h.p_world_prev = h.p_world - (cw - cwp);
        h.attr     = attr_of(b, pi);
        h.color    = attr_color(b, h.attr);
        h.valid    = true;
    } else if ((SPL == 1 || SPL == 3) && b.kind == KIND_POLYGONS) {
        PolyPart  pp = poly_part(v, b, h.instance, h.element, true);
        SplineHit ph;
        if (SPL == 3) {                                 // the raster's point (its depth)
            ph.t = dot(unproject(M(v, inv_proj), pixel_ndc(v, pix), zd) - r.o, r.d);
            ph.n = float3(0.0, 0.0, 1.0);
        } else {
            ph = poly_hit(r, pp);
            if (ph.t < 0.0) {                           // a rounding miss at the silhouette: the nearest point to its centroid
                ph.t = max(dot(pp.c - r.o, r.d), 0.0);
                ph.n = -r.d;
            }
        }
        poly_eval(v, b, T, Tp, pp, r, ph, h);
    }
    return h;
}

// A polygon's hit as eval_hit makes it (h.batch, h.instance and h.element
// given): its point, normal, previous point, attribute and colour, from its
// part pp and its hit ph along r
void poly_eval(ViewData v, Batch b, Mat T, Mat Tp, PolyPart pp, Ray r, SplineHit ph, inout Hit h) {
    {
        float3 dm = float3(0.0);                        // its motion: its corners' mean
        for (uint k = 0u; k < pp.n; ++k) {
            uint   pk = point_of(b, h.element, k, pp.n);
            float3 lk = load_pos(b, pk);
            dm += mulp(T, lk) - mulp(Tp, lk - load_vel(b, pk) * v.dt);
        }
        h.p_view   = r.o + r.d * ph.t;
        h.n_view   = ph.n;
        h.p_world  = mulp(M(v, inv_view), h.p_view);
        h.p_world_prev = h.p_world - dm / float(pp.n);
        uint  kn = 0u;                                  // its attribute: the corner nearest the hit
        float dn = 3.0e38;
        [ForceUnroll] for (uint k = 0u; k < POLY_MAX; ++k) {
            if (k < pp.n) { float d = length(pp.q[k] - h.p_view); if (d < dn) { dn = d; kn = k; } }
        }
        h.attr     = attr_of(b, point_of(b, h.element, kn, pp.n));
        h.color    = attr_color(b, attr_of(b, point_of(b, h.element, 0u, pp.n)));   // its colour: the first's
        if (pp.circle) {                                // a circle's: around it, as a capsule's along it
            float3 q  = h.p_view - pp.c;
            uint   kc;
            float  u;
            circle_segment(pp, circle_angle(float2(dot(q, pp.tng), dot(q, cross(pp.nrm, pp.tng)))), kc, u);
            uint   k1 = kc + 1u < pp.n ? kc + 1u : 0u;
            float  sh = saturate(b.sharpness);
            float  kk = saturate((u - 0.5) / max(1.0 - sh, 1e-3) + 0.5);
            h.color   = lerp(attr_color(b, attr_of(b, point_of(b, h.element, kc, pp.n))),
                             attr_color(b, attr_of(b, point_of(b, h.element, k1, pp.n))), kk);
        }
        h.valid    = true;
    }
}

float2 to_pixels(ViewData v, float4 clip) {
    float2 ndc = clip.xy / clip.w;
    return float2((ndc.x * 0.5 + 0.5) * v.viewport.x, (0.5 - ndc.y * 0.5) * v.viewport.y);
}

// Each pixel by the twin that takes its kind: the main one clears the empty
// ones, the heavy twins (run after it, when the frame has splines or
// polygons) take theirs, in the tiles the main one listed. The light kinds'
// (SPL 0) returns what heavy kind the pixel holds, for its tile: 1 splines,
// 2 polygons, else 0.
uint resolve_body<let SPL : int>(uint3 tid) {
    Args a = MD_ARGS;
    if (tid.x >= a.width || tid.y >= a.height) return 0u;
    int2  px  = int2(tid.xy);
    uint2 idv = a.id.Load(int3(px, 0));
    if ((idv.y >> 20) == 0u) {
        if (SPL != 0 || a.mode == 0u || idv.x == FIELD_ID) return 0u;     // a raster's frame: the raster cleared it (the field: field_fs')
        a.color[px]  = float4(0.0);
        a.normal[px] = float2(0.0);
        a.motion[px] = float2(0.0);
        return 0u;
    }
    uint kind = a.batches[(idv.y >> 20) - 1u].kind & ~KIND_FLAGS;
    // a raster's frame: polygons the raster shaded (polygon_fs) need no resolve
    if (SPL == 0 && a.mode == 0u && kind == KIND_POLYGONS) return 0u;
    if (SPL == 0 && heavy_kind(kind)) return kind == KIND_SPLINES ? 1u : kind == KIND_POLYGONS ? 2u : 0u;
    // a raster's frame: spheres and capsules the raster shaded (forward),
    // all but the compute raster's, which leaves the colour's alpha 0
    if (SPL == 0 && a.mode == 0u && (kind == KIND_SPHERES || kind == KIND_CAPSULES) && a.shaded.Load(int3(px, 0)).a > 0.0) return 0u;
    if (SPL == 2 ? kind != KIND_SPLINES : SPL == 3 ? kind != KIND_POLYGONS : false) return 0u;
    ViewData v = a.vd;
    Hit h = eval_hit<SPL>(v, a.batches, idv, float2(tid.xy) + 0.5, SPL >= 2 ? a.src.Load(int3(px, 0)) : 0.0);
    if (!h.valid) return 0u;    // EXTERNAL: the caller's

    Batch  b   = batch_inst(a.batches, h.batch, h.instance);
    float4 col = finish_color(h.color.rgb, color_desat(b, h.element), b.tint, b.unlit != 0u);
    float3 nv  = h.n_view;
    a.color[px]  = col;
    if (SPL == 0) a.normal[px] = oct_encode(nv);   // the heavy kinds': the raster's (VisOut)

    float4 cur  = mul4(M(v, proj_cur),  mul4(M(v, view),      float4(h.p_world, 1.0)));
    float4 prev = mul4(M(v, proj_prev), mul4(M(v, view_prev), float4(h.p_world_prev, 1.0)));
    a.motion[px] = to_pixels(v, cur) - to_pixels(v, prev);
    return 0u;
}

// The light kinds' resolve, which lists the 8 x 8 tiles that hold spline or
// polygon pixels (Lists.tiles, C_TILES): the heavy kinds' resolves visit
// those alone. Each over the whole target took 0.1 to 0.25 ms on the M4 at
// one protein copy, a few percent of whose pixels are splines (on the HD 530
// 1.7 ms each).
groupshared uint gs_heavy;

[shader("compute")]
[numthreads(8, 8, 1)]
void resolve(uint3 tid : SV_DispatchThreadID, uint3 gid : SV_GroupID, uint gi : SV_GroupIndex) {
    if (gi == 0u) gs_heavy = 0u;
    GroupMemoryBarrierWithGroupSync();
    uint f = resolve_body<0>(tid);
    if (f != 0u) InterlockedOr(gs_heavy, f);
    GroupMemoryBarrierWithGroupSync();
    if (gi == 0u && gs_heavy != 0u) {
        Lists L = lists_at(MD_ARGS.lists);
        uint  t = gid.x | (gid.y << 16);
        if ((gs_heavy & 1u) != 0u) { uint k = ((Atomic<uint>*)(L.counters + C_TILES))->add(1u);      if (k < L.tiles_cap) L.tiles[k] = t; }
        if ((gs_heavy & 2u) != 0u) { uint k = ((Atomic<uint>*)(L.counters + C_TILES + 1u))->add(1u); if (k < L.tiles_cap) L.tiles[L.tiles_cap + k] = t; }
    }
}

// A heavy kind's resolve over the tiles the light one listed: a group a tile
// at a time, Args.mode groups (run_resolve's)
void resolve_tiles<let SPL : int>(uint3 gid, uint3 gtid) {
    Args  a = MD_ARGS;
    Lists L = lists_at(a.lists);
    uint  n = min(L.counters[C_TILES + (SPL == 3 ? 1u : 0u)], L.tiles_cap);
    uint* t = L.tiles + (SPL == 3 ? L.tiles_cap : 0u);
    for (uint i = gid.x; i < n; i += max(a.mode, 1u)) {
        uint tl = t[i];
        resolve_body<SPL>(uint3((tl & 0xFFFFu) * 8u + gtid.x, (tl >> 16) * 8u + gtid.y, 0u));
    }
}

[shader("compute")]
[numthreads(8, 8, 1)]
void resolve_heavy(uint3 gid : SV_GroupID, uint3 gtid : SV_GroupThreadID) { resolve_tiles<2>(gid, gtid); }   // splines

[shader("compute")]
[numthreads(8, 8, 1)]
void resolve_poly(uint3 gid : SV_GroupID, uint3 gtid : SV_GroupThreadID) { resolve_tiles<3>(gid, gtid); }

// After a raster with nothing else for the resolve (no triangles or splines):
// the compute raster's pixels, in the tiles it listed (raster_small), rather
// than the whole target's to find them (0.6 ms of the GTX 1060's 2248 x 1152).
// A group a tile, Args.px groups taking them in turn.
[shader("compute")]
[numthreads(8, 8, 1)]
void resolve_small(uint3 gid : SV_GroupID, uint3 gtid : SV_GroupThreadID) {
    Args  a = MD_ARGS;
    Lists L = lists_at(a.lists);
    uint  tw = (a.width + 7u) / 8u, words = (tw * ((a.height + 7u) / 8u) + 31u) / 32u;
    uint  n  = L.counters[C_CTILES];
    for (uint i = gid.x; i < n; i += max(a.px, 1u)) {
        uint tl = L.ctiles[words + i];
        resolve_body<0>(uint3((tl & 0xFFFFu) * 8u + gtid.x, (tl >> 16) * 8u + gtid.y, 0u));
    }
}

// The K-buffer into the transparent layers (md_render_targets_t.layers):
// its slots front to back, each the hit of its element again as the main
// resolve takes them, but of a group already laid down (a nearer fragment of
// the same surface: a sphere inside the capsule it joins; a batch without a
// group has none). The layers after the last get depth 0. Last of the
// resolves: the motion becomes the layer's where one makes more of the pixel
// than the opaque surface behind them (md_render_targets_t.motion).
// The motion of a still point at the pixel and depth d (the splats': the camera's alone)
float2 splat_motion(ViewData v, uint2 px, float d) {
    float3 pv   = unproject(M(v, inv_proj), pixel_ndc(v, float2(px) + 0.5), d);
    float3 pw   = mulp(M(v, inv_view), pv);
    float4 cur  = mul4(M(v, proj_cur),  mul4(M(v, view),      float4(pw, 1.0)));
    float4 prev = mul4(M(v, proj_prev), mul4(M(v, view_prev), float4(pw, 1.0)));
    return to_pixels(v, cur) - to_pixels(v, prev);
}

[shader("compute")]
[numthreads(8, 8, 1)]
void resolve_layers(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    if (tid.x >= a.width || tid.y >= a.height) return;
    Lists L = lists_at(a.lists);
    uint  K  = L.kbuf_k;
    uint  KL = L.layer_n;                   // K, and the splats' layer (splat): merged in order
    if (KL == 0u) return;
    ViewData  v  = a.vd;
    uint      P  = a.width * a.height;
    uint      p  = tid.y * a.width + tid.x;
    uint*     lc = L.layers;
    uint*     ln = L.layers + KL * P;
    uint*     ld = L.layers + 2u * KL * P;
    bool  sp  = L.splat_img != nullptr;
    uint  sc8 = 0u, sn = 0u;
    float sd  = 0.0;
    if (sp) { sd = asfloat(L.splat_img[2u * P + p]); sp = sd > 0.0; }
    if (sp) { sc8 = L.splat_img[p]; sn = L.splat_img[P + p]; }
    uint groups[9];                 // (K at most 8, and the splats' layer)
    uint n = 0u;
    float  T  = 1.0;        // the share of the pixel behind the layers so far
    float  wm = 0.0;        // the largest layer's share, and its motion
    float2 mm = float2(0.0);
    for (uint k = 0u; k < K; ++k) {
        uint64_t en = kb_entry(a, tid.xy, k);
        if (en == 0u) break;
        if (en == ~uint64_t(0)) continue;
        Elem  el = decode_work(a.batches, v.batch_count, uint(en & 0xFFFFFFFFu));
        Batch b  = batch_inst(a.batches, el.slot, el.inst);
        bool seen = false;
        if (b.group != 0xFFFFFFFFu) for (uint j = 0u; j < n; ++j) seen = seen || groups[j] == b.group;
        if (seen) continue;
        Hit h = eval_hit<0>(v, a.batches, elem_id(a.batches, el), float2(tid.xy) + 0.5, 0.0);
        if (!h.valid) continue;
        if (sp && sd > asfloat(uint(en >> 32))) {           // the splats' layer before this one
            float sa = float(sc8 >> 24) / 255.0;
            if (T * sa > wm) { wm = T * sa; mm = splat_motion(v, tid.xy, sd); }
            T *= 1.0 - sa;
            groups[n] = 0xFFFFFFFEu;
            lc[n * P + p] = sc8; ln[n * P + p] = sn; ld[n * P + p] = asuint(sd);
            n += 1u;
            sp = false;
        }
        float w = T * b.opacity;
        if (w > wm) {
            float4 cur  = mul4(M(v, proj_cur),  mul4(M(v, view),      float4(h.p_world, 1.0)));
            float4 prev = mul4(M(v, proj_prev), mul4(M(v, view_prev), float4(h.p_world_prev, 1.0)));
            wm = w;
            mm = to_pixels(v, cur) - to_pixels(v, prev);
        }
        T *= 1.0 - b.opacity;
        float3 lin = srgb_to_linear(h.color.rgb);
        float  gr  = dot(lin, float3(0.2126, 0.7152, 0.0722));
        lin = lerp(lin, float3(gr), saturate(b.desaturate));
        lin = lerp(lin, lin * b.tint.rgb, saturate(b.tint.a));
        uint4  c8 = uint4(round(saturate(float4(linear_to_srgb(saturate(lin)), b.opacity)) * 255.0));
        float2 on = oct_encode(h.n_view);
        groups[n] = b.group;
        lc[n * P + p] = c8.x | (c8.y << 8) | (c8.z << 16) | (c8.w << 24);
        ln[n * P + p] = float_to_half(on.x) | (float_to_half(on.y) << 16);
        ld[n * P + p] = uint(en >> 32);
        n += 1u;
    }
    if (sp && n < KL) {                                     // the splats' layer behind them all
        float sa = float(sc8 >> 24) / 255.0;
        if (T * sa > wm) { wm = T * sa; mm = splat_motion(v, tid.xy, sd); }
        T *= 1.0 - sa;
        lc[n * P + p] = sc8; ln[n * P + p] = sn; ld[n * P + p] = asuint(sd);
        n += 1u;
    }
    for (uint k = n; k < KL; ++k) ld[k * P + p] = 0u;
    // The pixel's motion, for its reprojection: of the surface that makes the
    // most of it, a layer or what is behind them (the opaque surface's, or the
    // background's: 0)
    if (wm > T) a.motion[int2(tid.xy)] = mm;
}

// Phase 1's spline boxes, nearest first: a thread a part puts its boxes in
// its depth bucket's run of hw2g (spline_bucket; the finalize's starts)
[shader("compute")]
[numthreads(64, 1, 1)]
void spline_order(uint3 tid : SV_DispatchThreadID, uint gi : SV_GroupIndex) {
    Args     a = MD_ARGS;
    ViewData v = a.vd;
    Lists    L = lists_at(a.lists);
    uint     n = min(L.counters[C_HWS1], L.cap(L_HW2));
    for (uint i = tid.x; i < n; i += 65535u * 64u) {
        float4* rc = L.hw2b + SPLINE_RECORD * i;
        if (asuint(rc[3].w) == ~0u) continue;           // no sections: its boxes are the fallback's (spline_records)
        uint ng = spline_groups(v, asuint(rc[0].w));
        uint bk = asuint(rc[2].w);
        uint at = ((Atomic<uint>*)(L.counters + C_BKO + bk))->add(ng);
        for (uint j = 0u; j < ng; ++j) L.hw2g[L.at(L_HW2G, at + j)] = (i << 4) | j;
    }
}

// The state bits of element e of a batch with marks: a sphere's, a spline
// segment's its control point's, a capsule's (and a polygon's, a triangle's)
// those all its points have
uint elem_state(Batch b, uint e) {
    uint st;
    if (b.kind == KIND_SPHERES) {
        st = attr_state(b, attr_of(b, point_of(b, e, 0u, 1u)));
    } else if (b.kind == KIND_SPLINES) {
        st = attr_state(b, attr_of(b, b.index[e] & SPLINE_POINT));
    } else if (b.kind == KIND_POLYGONS) {
        poly_visible(b, e, st);
    } else if (b.kind == KIND_TRIANGLES) {
        bool vis;
        st = tri_state(b, tri_points(b, e), vis);
    } else {
        st = st_meet(attr_state(b, attr_of(b, capsule_pair(b, e).x)), attr_state(b, attr_of(b, capsule_pair(b, e).y)));
    }
    return st;
}

// The visible part of the masks, from the ids: r state 0, b state 1. The
// raster pass that follows adds g and a (anywhere, hidden too) by max.
[shader("compute")]
[numthreads(8, 8, 1)]
void mask_visible(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    if (tid.x >= a.width || tid.y >= a.height) return;
    int2  px  = int2(tid.xy);
    uint2 idv = a.id.Load(int3(px, 0));
    float4 m  = float4(0.0);
    uint slot1 = idv.y >> 20;
    if (slot1 != 0u) {
        Batch b = batch_at(a.batches, slot1 - 1u);
        if (b.kind == KIND_SPHERES || b.kind == KIND_CAPSULES || b.kind == KIND_POLYGONS || b.kind == KIND_SPLINES || b.kind == KIND_TRIANGLES) {
            uint2 ie = split_linear(idv, max(b.count, 1u));
            uint e = ie.y;
            uint st = elem_state(with_inst(b, ie.x), e);
            m = float4(mark_value(st, 1u), 0.0, mark_value(st, 2u), 0.0);
        }
    }
    a.mask[px] = m;
}

// The targets into the caller's textures (md_render_view_export): the depth
// (dst), the colour with the mask's channels as bits in its alpha and whether
// the visible surface's batch has marks (out_color), the normal and the
// motion (out_surface)
[shader("compute")]
[numthreads(8, 8, 1)]
void export_targets(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    if (tid.x >= a.width || tid.y >= a.height) return;
    int2 px = int2(tid.xy);
    if ((a.mode & 1u) != 0u) a.dst[px] = a.src.Load(int3(px, 0));
    if ((a.mode & 2u) != 0u) {
        float4 m    = a.mask[px];
        uint   bits = (m.x > 0.5 ? 1u : 0u) | (m.y > 0.5 ? 2u : 0u) | (m.z > 0.5 ? 4u : 0u) | (m.w > 0.5 ? 8u : 0u);
        // The tag of state 1: the visible surface's, else the largest anywhere
        float  t1   = m.z > 0.5 ? m.z : m.w;
        uint   tag  = t1 > 0.5 ? uint(t1 * 15.0 + 0.5) - 8u : 0u;
        uint   slot = a.id.Load(int3(px, 0)).y >> 20;
        uint   mk   = slot != 0u && (a.batches[slot - 1u].flags & F_MARKS) != 0u ? 128u : 0u;
        a.out_color[px] = float4(a.color[px].rgb, float(bits | (tag << 4u) | mk) / 255.0);
    }
    if ((a.mode & 4u) != 0u) a.out_surface[px] = float4(a.normal[px], a.motion[px]);
}

// One pixel, decoded: id.x, id.y, element id, attr, position xyz, depth; then its stamp (mode: the request's), last.
// Into memory the CPU reads when it likes, no copy or sync between (md_render_view_pick_result checks the stamp)
[shader("compute")]
[numthreads(1, 1, 1)]
void pick(uint3 tid : SV_DispatchThreadID) {
    Args  a = MD_ARGS;
    uint* o = a.pick_out;
    uint  r[8] = { 0u, 0u, 0u, 0u, 0u, 0u, 0u, 0u };
    uint px = a.px, py = a.py;
    if (px < a.width && py < a.height) {
        uint2 idv = a.id.Load(int3(int(px), int(py), 0));
        r[0] = idv.x;
        r[1] = idv.y;
        if ((idv.y >> 20) != 0u) {
            ViewData v   = a.vd;
            float2   pix = float2(float(px), float(py)) + 0.5;
            Hit h;
            if (heavy_kind(a.batches[(idv.y >> 20) - 1u].kind & ~KIND_FLAGS)) h = eval_hit<1>(v, a.batches, idv, pix, 0.0);
            else                                                h = eval_hit<0>(v, a.batches, idv, pix, 0.0);
            r[2] = h.id;
            r[3] = h.attr;
            if (h.valid) {
                r[4] = asuint(h.p_world.x);
                r[5] = asuint(h.p_world.y);
                r[6] = asuint(h.p_world.z);
                r[7] = asuint(clip_depth(v, h.p_view));
            }
        }
    }
    o[9] = a.mode;                                      // (the stamp around the words: a read between two is told)
    for (uint i = 0u; i < 8u; ++i) o[i] = r[i];
    o[8] = a.mode;
}
