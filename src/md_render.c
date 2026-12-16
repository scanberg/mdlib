#include "md_render.h"
#include "md_render_debug.h"

#include <core/md_allocator.h>
#include <core/md_array.h>
#include <core/md_hash.h>
#include <core/md_log.h>

#include <math.h>
#include <stddef.h>
#include <stdlib.h>     /* PROTOTYPE: getenv (MDR_FIELD) */
#include <string.h>

#include "md_render_shaders.inl"

/* GPU mirrors of src/shaders/render/md_render.slang. The argument-layout check
   in the shader build holds the Slang side to md_gpu's ABI rule; these are the
   C side of the same rule (md_gpu_float4 at 16-byte offsets, handles at 8). */

enum { M_VIEW, M_PROJ, M_INV_PROJ, M_INV_VIEW, M_VIEW_PREV, M_PROJ_PREV, M_PROJ_CUR, M_CV_PREV, M_COUNT };

typedef struct gpu_view_t {
    md_gpu_float4 m[M_COUNT][4];   /* columns */
    md_gpu_float4 viewport;
    float         dt;
    uint32_t      ortho;
    uint32_t      batch_count;
    float         near_z;
    uint32_t      hiz_w, hiz_h;
    uint32_t      hiz_levels;
    uint32_t      occlusion, compute_raster;
    float         small_px;
    uint32_t      total_clusters, total_cluster_work, refit_mode;
    float         jitter_px;        /* how far this raster's jitter moves the image: max |jx|, |jy| */
    uint32_t      vis_keep;         /* the visible set's hysteresis (md_render_debug_visible_keep) */
    float         occl_min_px;      /* elements no wider are not tested for occlusion (clusters are) */
    uint32_t      dbg_probe;      /* md_render_debug_raster_probe */
    uint32_t      spl_group;      /* md_render_debug_spline_group */
    uint32_t      spl_order;      /* md_render_debug_spline_order: buckets */
    float         spl_stride_px;  /* md_render_debug_spline_stride */
    float         jitter_x, jitter_y; /* the jitter itself: pixels move by (jitter_x, jitter_y), y down (small_prepare) */
    uint32_t      total_roots;    /* the batches' roots: one per set (refit_roots) */
    uint32_t      total_inst_work;/* the batches' instances, each a root's (cull_roots) */
    uint32_t      root_cull;      /* phase 2's clusters those of the instances seen (cull_roots' records) */
    uint32_t      root_rec_cap;   /* the records' room */
    md_gpu_addr_t root_mem;       /* per instance its root's word (fate, age); cull_roots' slots' prefixes and instances;
                                     the clusters' records; per copy its word, prefixes, records; the batches' bounds */
    uint32_t      inst_words;     /* instances rounded up to 4 */
    uint32_t      slot_cap;       /* cull_roots' slots: 64 a record of cull_copies' */
    uint32_t      copy_off;       /* where the copies' words start (uint) */
    uint32_t      copy_rec_cap;   /* cull_copies' records' room */
    uint32_t      total_copy_work;/* the batches' copies (one without), each tested whole first (cull_copies) */
    uint32_t      total_mol_work; /* the batches' instances of a copy, 64 a group of a batch's (bound_copies) */
    md_gpu_addr_t igrid;          /* the instances' grid (inst_grid; md_render.slang's ig_*) */
    uint32_t      igrid_cells;    /* the grouped batches' cells, all */
    uint32_t      igrid_blocks;   /* ... in scan blocks of 1024 */
    float         msh_px;         /* meshlets up to this many pixels across go to the compute raster (raster_meshlets); 0 none */
    uint32_t      msh_pad[3];
} gpu_view_t;
_Static_assert(sizeof(gpu_view_t) == 704, "ViewData mirror");

/* Occlusion: elements no wider than occl_min_px pixels are not tested one by
   one (their clusters are): testing one costs about what drawing it does.
   Measured on the M4 at 10M atoms when phase 1 still tested against the
   previous raster's pyramid (far spacefill 5.4 -> 3.3 ms; licorice 14.8 ->
   14.4 moving, 16.8 -> 17.6 still); to be measured again with the visible
   set. Settable for md_render_bench's experiments (md_render_debug.h). */
static float g_occl_min_px = 2.0f;
void md_render_debug_occlusion(float min_px) { g_occl_min_px = min_px; }
/* The visible set's hysteresis: rasters an element or cluster occluded stays in it (1 to 14). H1N1 spinning
   at 2720 x 1344 on Robin's GPU (viamd c750ec6): md_render 27.3 ms at 2, 25.9 at 4, 25.5 at 8 (phase 2 drew
   687k, 372k, 156k elements; phase 1's hardware spheres 1.09M, 1.10M, 1.19M). At least 4 keeps an element
   through a 4-offset jitter's sequence (occlusion_under_jitter). */
static uint32_t g_vis_keep = 8u;
/* Meshlets up to this many pixels across (their box, where it is nearest) go to the compute raster (raster_meshlets);
   at most 64 (its integers' range). md_render_debug_meshlet_px */
static float g_msh_px = 32.0f;
void md_render_debug_meshlet_px(float px) { g_msh_px = px < 0.0f ? 32.0f : px > 64.0f ? 64.0f : px; }
static bool g_root_cull = true;
void md_render_debug_root_cull(bool on) { g_root_cull = on; }
void md_render_debug_visible_keep(uint32_t rasters) { g_vis_keep = rasters < 1u ? 1u : rasters > 14u ? 14u : rasters; }

/* A probe of the rasters' costs (md_render_debug.h): 1, the spline and
   polygon fragments skip their hit and keep the proxy's depth (what the
   vertex stage and the fill cost alone). Wrong pictures. */
static uint32_t g_raster_probe = 0u;
void md_render_debug_raster_probe(uint32_t mode) { g_raster_probe = mode; }

/* Pieces per box of a spline part in the hardware raster: a fragment tests
   its box's pieces alone. 0: one box the part, whose fragments test every
   piece their ray may hit. By the device (spline_group_for): the bench's
   setting overrides it (not in the header; above 16, the device's again). */
static uint32_t g_spline_group = ~0u;
void md_render_debug_spline_group(uint32_t pieces) { g_spline_group = pieces; }

/* Nearest first (6f908220): on the 1060 1 piece took 27 to 37% off the
   others at 64 protein copies near (36 ms against 49 to 56; the 3080, in
   the cull's order: 21%); on the M4 4 pieces and the whole part tied, 1
   piece 4% behind; on the HD 530 4 pieces and the whole part tied, 1 piece
   4 to 12% behind at 64 copies mid, fit and the membrane. AMD and the rest:
   unmeasured, NVIDIA's. */
static uint32_t spline_group_for(uint32_t vendor_id) {
    if (g_spline_group <= 16u) return g_spline_group;
    return vendor_id == 0x106Bu || vendor_id == 0x8086u ? 4u : 1u;
}

/* Phase 1's spline boxes drawn nearest first, in this many buckets of view
   depth (spline_order, spline_bucket; the bench's setting, not in the
   header), each part's boxes by its box's centre. 0: the cull's order. On
   the M4 (c0955d44, 4 pieces a box) nearest first took 18 to 21% off the
   raster of 64 protein copies, 11 to 16% off the nucleosome's, 6 to 7% off
   the membrane's, about nothing off one copy's: the depth test turns away a
   fragment that writes depth against what the pass drew before it. 256
   buckets beat 64 by 2 to 5%, 64 beat 16 more; each box by its own centre
   or near face bought nothing; render passes of their own, nearest first,
   nothing either (both removed). On the HD 530 (6f908220, 4 pieces a box)
   it took 26 to 29% off the protein's 64 copies, 18 to 22% off the
   nucleosome's, 5 to 8% off the membrane's, up to 11% off one copy. On the
   1060 (1 piece a box) a wash: 10% off the 64-copy membrane near and fit,
   2% off the protein near, 4 to 9% on the protein's and the nucleosome's
   mid and fit. (On both the spline boxes drawn again over the final depth,
   in a pass after, cost as much as the first time, where the M4 shaded 39%
   of them again: that line does not tell what one pass turns away there.)
   On for all; the 3080 and AMD to measure. At most 256. */
static uint32_t g_spline_order = 256u;
/* Splines' control points subsampled where their kept ones would lie under this many pixels apart: on for every
   spline batch. Unblended, 4 px looked alike to the full curve on a high-resolution screen; with the blend toward
   the next stride (spl_ctl_pos) 8 px looks as good. H1N1's cartoon (1.5M parts): 638k parts lost to the list's cap
   a raster without it, none with it (md_render.slang, spl_kept). md_render_debug_spline_stride: < 0 this default,
   0 off. */
#define SPLINE_STRIDE_PX 8.0f
static float g_spl_stride_px = SPLINE_STRIDE_PX;
void md_render_debug_spline_stride(float px) { g_spl_stride_px = px < 0.0f ? SPLINE_STRIDE_PX : px; }
void md_render_debug_spline_order(uint32_t buckets) { g_spline_order = buckets > 256u ? 256u : buckets; }
static uint32_t spline_order_on(void) { return g_spline_order != 0u; }

enum {
    F_INDEX        = 1u << 0,
    F_VELOCITY     = 1u << 1,
    F_RADIUS       = 1u << 2,
    F_ATTR_INDEX   = 1u << 3,
    F_VISIBLE0     = 1u << 4,
    F_VISIBLE1     = 1u << 5,
    F_MARKS        = 1u << 6,
    F_INDEX_MAP    = 1u << 7,
    F_ID           = 1u << 8,
    F_RADIUS_SCALE = 1u << 9,
    F_COLOR        = 1u << 10,
    F_PALETTE_IDX  = 1u << 11,
    F_CLUSTERS     = 1u << 12,
    F_SHARED       = 1u << 13,
    F_RADIUS_TABLE = 1u << 14,
    F_FADE_OUT     = 1u << 15,
    F_FADE_IN      = 1u << 16,
    F_FADE_SHRINK  = 1u << 17,
    F_FADE_THIN    = 1u << 18,
    F_SPL_AXIS     = 1u << 19,
    F_TRI_NORMAL   = 1u << 19,    /* TRIANGLES: the spline bit, of another kind */
    F_SPL_INDEX    = 1u << 19,    /* SPHERES: index a SPLINES batch's (the spline bit, of another kind) */
    F_SPL_PROFILE  = 1u << 20,
    F_INDEX16      = 1u << 20,      /* CAPSULES: a compact index (index_base; the spline bit, of another kind) */
    F_MESHLETS     = 1u << 20,      /* TRIANGLES: meshlets (msh*; the spline bit, of another kind) */
    F_SPL_THROUGH  = 1u << 21,
    F_TRI_OCT      = 1u << 21,      /* TRIANGLES: normals octahedral, a uint each (the spline bit, of another kind) */
    F_DASHED       = 1u << 22,
    F_DISPLACED    = 1u << 23,
    F_SIDE         = 1u << 24,
    F_CIRCLE       = 1u << 25,
    F_PERIODIC     = 1u << 25,    /* CAPSULES: the circle bit, of another kind */
    F_FADE_KEY     = 1u << 26,
    F_ID_VISIBLE0  = 1u << 27,
    F_ID_VISIBLE1  = 1u << 28,
    F_SHAPED       = 1u << 29,
    F_FLAT         = 1u << 30,
    F_RADIUS_PX    = 1u << 31,
};

/* The record's kind word: the kind, and whether the instances have attribute offsets (attr_offset), which every
   access of a batch reads (md_render.slang, batch_at) and the flags have no room for */
#define KIND_ATTR_OFFSET 0x80000000u
#define KIND_COORD_SETS  0x40000000u     /* the instances read coordinate sets (coord_set) */
#define KIND_ATTR_PAGES  0x20000000u     /* attributes in pages (attr_pages): read once by batch_at, not per test */
#define KIND_COPIES      0x10000000u     /* drawn in copies (copies): read once by batch_at, not per transform */
#define SM_POSITION   1u
#define SM_VELOCITY   2u
#define SM_RADIUS     4u
#define SM_SPL_AXIS   8u
#define SM_CAP_SIDE   16u
#define SM_TRI_NORMAL 32u

typedef struct gpu_batch_t {
    uint32_t      kind, count, instance_count, flags;
    uint32_t      stride, vel_stride, attr_count, color_mode;
    md_gpu_addr_t position, velocity, radius, attr_index, color, palette_index, palette;
    md_gpu_addr_t visible0, visible1, marks, index_map, index, id, radius_scale;
    md_gpu_addr_t transforms, transforms_prev;
    float         s0, s1;
    uint32_t      uniform_color, palette_count;
    md_gpu_float4 tint;
    float         sharpness, desaturate;
    uint32_t      work_offset, rad_stride;
    md_gpu_addr_t cluster_offset, bounds, cstate, radius_table;
    uint32_t      cluster_count, cluster_work_offset, cluster_base, radius_table_count;
    float         fade_out_a, fade_out_b, fade_in_a, fade_in_b;   /* the bands for this camera (fade_bands) */
    md_gpu_addr_t spl_axis, spl_profile;                          /* SPLINES */
    uint32_t      poly_n;                                         /* POLYGONS: corners */
    float         dash, gap, end_scale, end_add;                  /* CAPSULES dashed: the lengths, the spheres at the ends */
    float         cap_offset;                                     /* CAPSULES displaced: by this many radii */
    md_gpu_addr_t cap_side;                                       /* along this side (float4 per capsule), optional */
    float         poly_inset;                                     /* POLYGONS circles: the inset, */
    uint32_t      poly_dashes;                                    /* the dashes over each edge */
    float         cap_trim;                                       /* CAPSULES displaced: their ends pulled in */
    float         spl_scale;                                      /* SPLINES: of the profile */
    md_gpu_addr_t fade_key;                                       /* F_FADE_KEY: the point standing for each point */
    md_gpu_addr_t id_visible0, id_visible1;                       /* F_ID_VISIBLE0, 1: bitsets over the ids */
    float         cap_end, cap_px;                                /* CAPSULES shaped: the second radius, the radius in pixels */
    md_gpu_addr_t tri_normal;                                     /* TRIANGLES: float3 per point (F_TRI_NORMAL), */
    uint32_t      tri_nstride;                                    /* that many bytes apart */
    uint32_t      group;                                          /* transparent: the first batch of its group */
    float         opacity;                                        /* 1: opaque; below, transparent (0: not drawn) */
    float         desat_unmarked;                                 /* of the elements without state 0 (F_MARKS) */
    uint32_t      unlit;                                          /* 1: its colour's alpha 1/255 (color.unlit) */
    uint32_t      cap_half;                                       /* CAPSULES periodic (F_PERIODIC): the half drawn, */
    md_gpu_addr_t cap_cell;                                       /* of the cell (9 floats) */
    md_gpu_addr_t index_base;                                     /* CAPSULES compact (F_INDEX16): per 64 capsules, their base point */
    md_gpu_addr_t joint_bits;                                     /* SPHERES joints: a bit per sphere x instance, its stick's round end drawn */
    uint32_t      joint_slot;                                     /* CAPSULES: their joints' batch + 1; SPHERES: 1, joints (joint_bits) */
    uint32_t      spl_base;                                       /* SPLINES: its parts' first entry in Lists.smap (of the splines' work) */
    md_gpu_addr_t attr_offset;                                    /* uint32 per instance, added to its attribute indices (KIND_ATTR_OFFSET) */
    uint32_t      set_count, set_mask;                            /* coordinate sets (KIND_COORD_SETS): how many, the fields they move (SM_*) */
    md_gpu_addr_t coord_set;                                      /* uint32 per instance: its set */
    md_gpu_addr_t set_delta;                                      /* int32 per set: its base less set 0's, in 16 bytes */
    md_gpu_addr_t page_visible0, page_visible1, page_marks;       /* arrays in pages (md_render_paged_t): each's table, */
    md_gpu_addr_t page_id_visible0, page_id_visible1, page_color, page_palette_index;
    uint32_t      attr_pages, attr_pages2;                        /* and its shift, 5 bits each in that order (0: flat),
                                                                     the colours' in the second word */
    md_gpu_addr_t roots;                                          /* per set: 2 float4, its clusters' bounds' union (refit_roots) */
    md_gpu_addr_t fate;                                           /* instanced: uint32 per instance, its root's (cull_roots) */
    uint32_t      root_base, inst_work_offset;                    /* its first root, its first instance of the roots' cull */
    uint32_t      mol_count, ig_cell_base;                        /* with copies: the instances per copy (transform_count);
                                                                     COPY_GROUPS: its first cell of the instances' grid */
    md_gpu_addr_t copies, copies_prev;                            /* 4 float4 per copy, after the instances' transforms; 0 without */
    md_gpu_addr_t bbox;                                           /* 16 uint: its instances' bound in a copy's space (bound_copies) */
    uint32_t      copy_work_offset, copy_items;                   /* its first copy of cull_copies' work; its copies (1 without) */
    uint32_t      mols_per_copy, mol_work_offset;                 /* its instances per copy; its first of bound_copies' work */
    uint32_t      copy_mode, ig_bits;                             /* a copy's transform: 0 none, 1 copies, 2 its transforms, 3 none
                                                                     and its copies groups of its instances (COPY_*, INST_GROUP);
                                                                     COPY_GROUPS: its grid's cells per axis, log2 */
    uint32_t      run_first, run_count;                           /* CAPSULES runs (md_render_runs_t): none for a count of 0 */
    md_gpu_addr_t run_record, run_start, run_hint, run_templates, run_pairs, run_ids;
    uint32_t      run_has_ids, attr_first;                        /* 1: run_ids given; md_render_batch_t.attr_first */
    struct {                                                      /* point runs (md_render_point_runs_t), two sets: none for a count of 0 */
        uint32_t      first, count;
        md_gpu_addr_t record, start, hint, templates, attrs, types;
        uint32_t      has_types, end;                             /* 1: types given; the points past the runs: from end on */
    } pr[2];
    md_gpu_addr_t pk_words, pk_box;   /* packed positions (md_render_points_t.packed) */
    uint32_t      pk_base, pk_on, pk_split0, pk_split1;
    md_gpu_addr_t pk_vbox;            /* packed velocities (pk_on bit 1): their blocks' boxes */
    md_gpu_addr_t agg_data;           /* COPY_GROUPS with aggregate_px: its groups' aggregates (agg_stats), 0 none */
    float         agg_px;
    uint32_t      agg_lead;           /* a follower's (the same instances as an earlier aggregating batch): its slot + 1 */
    float         res_px;             /* md_render_batch_t.resident_px: its instances so many pixels across candidates */
    uint32_t      attr_span;      /* md_render_batch_t.attr_span */
    uint32_t      agg_color;      /* a lead: the batch whose colours its field deposit takes, slot + 1; 0 its own (agg_color_of) */
    float         tri_lod_px;     /* TRIANGLES: the pixels an error may be (tri_lod), 0: no levels of detail */
    /* TRIANGLES coloured by values (COLOR_VALUES, md_render_values_t): tri_vmap_count 0 for none */
    md_gpu_addr_t tri_value, tri_vmap;                            /* float per point, tri_vstride bytes apart; RGBA8 [tri_vmap_count] */
    uint32_t      tri_vstride, tri_vmap_count;
    float         tri_vbeg, tri_vinv_ext;                         /* map entry (v - beg) * inv_ext * (count - 1) */
    uint32_t      tri_viso_count, tri_viso_hover;                 /* isolines; 1: the transient one, */
    float         tri_viso_hover_value, tri_viso_width;           /* at this value; their width, pixels */
    md_gpu_addr_t tri_lod;                                        /* TRIANGLES: md_mesh_lod_cut_t per cluster; tri_viso at 928 (float4, 16 bytes) */
    float         tri_viso[MD_RENDER_MAX_ISOLINES];               /* the shader's two float4 */
    /* TRIANGLES as meshlets (F_MESHLETS, md_render_meshlets_t): their headers, triangles, vertices' points and positions */
    md_gpu_addr_t msh, msh_tri, msh_ref, msh_pos;
    md_gpu_float4 msh_grid;                                       /* xyz the grid's origin, w its step */
} gpu_batch_t;
/* a multiple of 16 bytes (the shader's records as far apart on every backend: SPIR-V rounds to 8 only) */
_Static_assert(sizeof(gpu_batch_t) == 1008, "Batch mirror");
_Static_assert(offsetof(gpu_batch_t, tri_value) == 872 && offsetof(gpu_batch_t, tri_viso) == 928, "Batch mirror: tri_value, tri_viso0");

typedef struct gpu_args_t {
    md_gpu_addr_t        batches;
    uint32_t             mode;      /* raster: 0 visibility, 1 mask. cull etc.: phase 1 or 2 */
    uint32_t             list;      /* raster: 0 hw0, 1 hw1, 2 st0, 3 st1, 4 hw2, 5 st2, 6 hw3, 7 st3, 8 hw4, 9 st4;
                                       transparent: 10 spheres, 11 capsules, 12 triangles */
    md_gpu_sampled_tex_t id;
    md_gpu_storage_tex_t color, normal, motion, mask;
    uint32_t             width, height, px, py;
    md_gpu_addr_t        pick_out;
    md_gpu_addr_t        lists;
    md_gpu_sampled_tex_t src, hiz;
    md_gpu_storage_tex_t dst;
    uint32_t             src_mip, src_w, src_h, dst_w, dst_h, _pad0;
    md_gpu_storage_tex_t out_color, out_surface;
    md_gpu_sampled_tex_t shaded;    /* the resolve: the colour target as the raster left it */
    gpu_view_t           vd;        /* the view the kernels read (with the arguments, a uniform buffer) */
} gpu_args_t;
_Static_assert(sizeof(gpu_args_t) == 864, "Args mirror");

typedef struct gpu_lists_t {
    md_gpu_addr_t cvis, cst, hw0, hw1, st0, st1, small, counters, vis64, hw2, st2, hw3, st3;
    md_gpu_addr_t hw2b;             /* per hw2 entry, its spline part's record: box, part, pieces' cuts: 20 float4 (SPLINE_RECORD) */
    md_gpu_addr_t hw2g;             /* boxes of groups of the parts' pieces: record << 4 | group, 16 at most a part */
    md_gpu_addr_t tiles;            /* the resolve's 8 x 8 tiles with spline pixels, then those with polygons */
    md_gpu_addr_t hw4, st4;         /* triangles: hardware raster, state */
    md_gpu_addr_t tr0, tr1, tr4;    /* transparent spheres, capsules, triangles (into the K-buffer) */
    md_gpu_addr_t kbuf;             /* the K-buffer: kbuf_k uint64 per pixel (kb_slots) */
    md_gpu_addr_t layers;           /* the transparent layers: three planes (md_render_targets_t) */
    uint32_t      tiles_cap;        /* tiles of the target */
    uint32_t      kbuf_k;           /* K; 0: no transparency this frame */
    md_gpu_addr_t kbuf32;           /* the same, as 32-bit words (split) */
    uint32_t      kbuf_split;       /* two passes of 32-bit atomics: per pixel K depths, then K payloads */
    uint32_t      _lpad;
    md_gpu_addr_t ctiles;           /* the compute raster's 8 x 8 tiles: a bit each, then those set listed (resolve_small) */
    md_gpu_addr_t hw2s;             /* the spline parts' sections (spline_records): SPLINE_SECTION float4 each */
    uint32_t      sect_cap, _spad;  /* sections hw2s holds */
    md_gpu_addr_t hw2f;             /* the boxes of the parts whose sections hw2s did not hold, as hw2g */
    md_gpu_addr_t cr;               /* blocks of 64 spheres of clusters small on screen, for raster_clusters_spheres (16 bytes) */
    md_gpu_addr_t crc;              /* and of capsules, for raster_clusters_capsules */
    md_gpu_addr_t vbits, vin, vout; /* the visible set (vis_mem): an age per cluster work item (4 bits); the last raster's list, this one's */
    md_gpu_addr_t vin_n, vout_n;    /* their counts, each followed by a grid of a thread an entry (uint4) */
    uint32_t      vis_cap, _vpad;   /* entries vin and vout each hold */
    md_gpu_addr_t sbits;            /* a uint per cluster work item: a spline cluster's stride this raster (md_render.slang, spl_kept) */
    md_gpu_addr_t smap;             /* a uint2 per spline part: its record + 1 this raster and its kept neighbours (spline_records) */
    md_gpu_addr_t hw2x;             /* the spline parts past hw2's entries (its records' list at its most): drawn without records */
    md_gpu_addr_t crt;              /* cr's blocks of clusters of at most 8 spheres: 8 to a group (raster_clusters_tiny) */
    md_gpu_addr_t caps;             /* uint32 [L_COUNT]: the entries each list holds (after this in lists_buf);
                                       an append past them is lost, its count kept */
    md_gpu_addr_t splat;            /* the aggregates' splats (md_render.slang's splat_*: header, records, counts, entries); 0 none */
    md_gpu_addr_t splat_img;        /* their layer per pixel: colour, normal, depth planes (0: none this raster) */
    uint32_t      splat_cap, splat_ecap;   /* records, entries splat holds */
    uint32_t      splat_tx, splat_ty;      /* its tiles (SPLAT_TILE pixels) across, down */
    uint32_t      splat_span, layer_n;     /* a splat's tiles each way at most; the layer planes' count (kbuf_k + 1 with splats) */
    uint32_t      res_cap, res_budget;     /* the residency's candidates held; its budget (elements, saturated) */
    md_gpu_addr_t res;                     /* its header, histogram, candidates, chosen (md_render.slang's res_*); 0 none */
    md_gpu_addr_t field;                   /* PROTOTYPE: the aggregates' density field (md_render.slang's field_*); 0 none */
    md_gpu_addr_t tri_index, tri_id;       /* hw4's and tr4's triangles as an index buffer, their ids (triangles_index) */
    md_gpu_addr_t msw, mhw, mtr;           /* meshlets (uint2: cluster work less the batch's, its slot + 1 << 20): the compute
                                              raster's, the hardware's (phase 1, 2), the transparent ones */
} gpu_lists_t;

/* The lists (gpu_lists_t.caps; md_render.slang's L_*), in ensure_lists' order */
enum { L_CVIS, L_CST, L_HW0, L_HW1, L_ST0, L_ST1, L_SMALL, L_HW2, L_ST2, L_HW3, L_ST3, L_HW2B, L_HW2G, L_TILES,
       L_HW4, L_ST4, L_TR0, L_TR1, L_TR4, L_HW2F, L_CR, L_CRC, L_HW2X, L_CRT, L_TRIX, L_TRID, L_MSW, L_MHW, L_MTR, L_COUNT };

/* counters[] (md_render.slang C_*) */
enum {
    C_HW1 = 0, C_HW2 = 2, C_ST = 4, C_SMALL1 = 6, C_SMALL2 = 7,
    C_HIDDEN = 9, C_OUTSIDE = 10, C_OCCLUDED = 11,
    C_CVIS1 = 12, C_CVIS2 = 13, C_CST = 15,
    C_CMD = 16, C_STCMD = 32, C_GRID_SMALL = 40,
    C_GRID_CVIS = 52, C_GRID_CST = 64, C_CL_VIS = 72, C_CL_OCC = 74,
    C_ICMD = 80,      /* md_gpu_draw_indexed_cmd_t: capsules, phase 1 and 2: 80..89 */
    C_STICMD = 90,    /* the state list's capsules: 90..94 */
    C_LOD = 95,       /* elements dropped by their batch's fade */
    C_HWS1 = 96, C_HWS2 = 97, C_STS = 98,   /* spline parts: hardware raster, phase 1 and 2; state */
    C_ICMDS = 100,    /* md_gpu_draw_indexed_cmd_t: spline parts, phase 1 and 2: 100..109 */
    C_STICMDS = 110,  /* the state list's spline parts: 110..114 */
    C_HWP1 = 116, C_HWP2 = 117, C_STP = 118,  /* polygons: hardware raster, phase 1 and 2; state */
    C_ICMDP = 120,    /* md_gpu_draw_indexed_cmd_t: polygons, phase 1 and 2: 120..129 */
    C_STICMDP = 130,  /* the state list's polygons: 130..134 */
    C_HWSG1 = 136, C_HWSG2 = 137,   /* boxes of the hardware spline parts' pieces (hw2g): phase 1 and 2 */
    C_GRID_ORD = 140,               /* spline_order's grid: 140..142 */
    C_CMDM = 144,                   /* md_gpu_draw_cmd_t, the compute raster's merge [phase - 1]: 144..151 */
    C_CTILES = 152,                 /* the compute raster's tiles listed (Lists.ctiles) */
    C_SECT = 153,                   /* the spline parts' sections asked for (spline_records), held or not */
    C_HWSF1 = 154, C_HWSF2 = 155,   /* the boxes of the parts without sections (hw2f): phase 1 and 2 */
    C_ICMDSF = 156,                 /* md_gpu_draw_indexed_cmd_t of hw2f, phase 1 and 2: 156..165 */
    C_SECT_P1 = 166,                /* C_SECT after phase 1's records: spline_sections' ranges */
    C_HWSX1 = 168, C_HWSX2 = 169,   /* spline parts past hw2's entries (hw2x): phase 1 and 2 */
    C_ICMDSX = 170,                 /* md_gpu_draw_indexed_cmd_t of hw2x, phase 1 and 2: 170..179 */
    C_ROOTREC = 180,                /* cull_roots' records of the instances seen (phase 2) */
    C_GRID_ROOT = 184,              /* the cluster cull's grid over them: 184..186 */
    C_COPYREC = 188,                /* cull_copies' records of the instances of the copies seen (phase 2) */
    C_GRID_COPY = 192,              /* cull_roots' grid over them: 192..194 */
    C_ZRANGE = 316,                 /* phase 1's visible clusters' view depths, for the order: 316, 317 */
    C_BKT = 320, C_BKO = 576,       /* phase 1's spline boxes' depth buckets: counts and starts, 256 each */
    C_TILES = 832,                  /* the resolve's tiles with spline, with polygon pixels: 832, 833 */
    C_HWT1 = 836, C_HWT2 = 837, C_STT = 838,  /* triangles: hardware raster, phase 1 and 2; state */
    C_CMDT = 840,                   /* md_gpu_draw_cmd_t: triangles, phase 1 and 2: 840..847 */
    C_STCMDT = 848,                 /* the state list's triangles: 848..851 */
    C_TR = 852,                     /* transparent elements: spheres, capsules, triangles: 852..854 */
    C_TRCMD = 856,                  /* their draws: spheres 856..859, capsules (indexed) 860..864, triangles 868..871 */
    C_CR1 = 872, C_CR2 = 873,       /* blocks of the clusters small on screen (Lists.cr): phase 1, 2 (with retests) */
    C_CRE1 = 874, C_CRE2 = 875,     /* their elements drawn: phase 1, 2 */
    C_GRID_CR = 876,                /* raster_clusters_spheres' grid [phase - 1]: 876, 880 */
    C_VNEW = 884,                   /* this raster's visible set (vout), as asked for */
    C_VSET = 885,                   /* the last raster's, phase 1 drew from */
    C_CRC1 = 886, C_CRC2 = 887,     /* blocks of the clusters of capsules small on screen (Lists.crc): phase 1, 2 */
    C_GRID_CRC = 888,               /* raster_clusters_capsules' grid [phase - 1]: 888, 892 */
    C_CRT1 = 896, C_CRT2 = 897,     /* blocks of the clusters of at most 8 spheres (Lists.crt): phase 1, 2 */
    C_GRID_CRT = 900,               /* raster_clusters_tiny's grid [phase - 1]: 900, 904 */
    C_TRIV = 908,                   /* the vertices left of the triangles' corners (triangles_index) */
    C_ICMDT = 912,                  /* md_gpu_draw_indexed_cmd_t over tri_index: phase 1, 2, transparent: 912..926 */
    C_GRID_TRI = 928,               /* triangles_index' grids, likewise: 928, 932, 936 */
    C_MSW1 = 940, C_MSW2 = 941,     /* meshlets for the compute raster (Lists.msw): phase 1, 2 */
    C_MHW1 = 942, C_MHW2 = 943,     /* meshlets for the hardware raster (Lists.mhw): phase 1, 2 */
    C_MTR = 944,                    /* transparent meshlets (Lists.mtr), both phases */
    C_GRID_MSW = 948,               /* raster_meshlets' grid [phase - 1]: 948, 952 */
    C_CMDMV = 956,                  /* md_gpu_draw_cmd_t, a meshlet an instance (meshlet_vs): phase 1, 2, transparent: 956, 960, 964 */
    C_COUNT = 968,
};
#define IMPLICIT_CLUSTER 64u
#define CTR(v, i) ((v)->counters + (md_gpu_addr_t)(i) * 4u)

#define MAX_BATCHES 4095u
#define PICK_SLOTS  4u
#define STAT_SLOTS  3u
#define CULL_GROUP  64u
#define SPLAT_TILE      16u     /* md_render.slang's: the splats' tiles, pixels each way */
#define SPLAT_BINS      32u     /* depth bins a tile */
#define SPLAT_SPAN_MAX  8u      /* a splat's tiles each way at most */
#define SPLAT_NODE_PX   2.0f    /* md_render.slang's */
#define RES_HEAD        132u    /* the residency's header and histograms (words): md_render.slang's res_* */
#define RES_BYTES       ((size_t)(RES_HEAD + 6u * MD_RENDER_RESIDENT_CAP) * 4u)    /* + candidates (uint4), chosen (uint2) */
#define SPLINE_RECORD_GROUPS 256u   /* md_render.slang's: spline_records' fixed grid */
#define SPLINE_SECTION 10u          /* md_render.slang's: float4 a spline part's section (Lists.hw2s) */
/* Elements up to this many pixels across go to the compute raster. Its pixels are resolved after it (looked up
   again, where the hardware raster's are shaded by it), so it pays where the hardware raster's quads are mostly empty:
   on the GTX 1060, 6 cost a licorice close-up of 6ncl 1 ms and kept the occlusion off for its spacefill whole (its
   small atoms untested, its measure weighing them light), 2 cost its licorice whole 3 ms; 3 is near the best of
   either in each. Devices without 64-bit atomics have no compute raster (the HD 530). On the M4 (b456345b, H1N1
   whole at 2720 x 1344) a sphere costs its hardware raster ~12 ns from 2 to 8 px, the compute raster ~2.3 ns:
   4 px took 18.6 ms of GPU, 8 px 13.8 (nothing larger in that view); Apple's default is 8. */
static float small_pixels_for(uint32_t vendor_id) {
    return vendor_id == 0x106Bu ? 8.0f : 3.0f;
}

/* A hook after each pass of a draw, for md_render_bench's per-pass profile
   (it syncs the stream in the hook). Not in the header: a debugging aid, set
   by md_render_debug_pass_hook, which the bench declares itself. */
static void (*g_pass_hook)(void* user, const char* pass);
static void* g_pass_user;

void md_render_debug_pass_hook(void (*hook)(void* user, const char* pass), void* user) {
    g_pass_hook = hook;
    g_pass_user = user;
}

#define PASS_DONE(name) do { if (g_pass_hook) g_pass_hook(g_pass_user, name); } while (0)

/* =========================================================================
   Context
   ========================================================================= */

/* The pipelines and kernels: a set of them per value of the shaders' specialization constant ATTR_OFFSETS
   (md_render.slang; bit 0 attribute offsets and sets, bit 1 copies), the drawing ones being the set its frame needs
   (programs_use) */
/* The programs, one list each, from which they are declared, made, checked and destroyed.
   A pipeline: X(name, vertex shader, fragment shader, PIPE_ kind, topology). md_render.slang's entry points. */
#define MDR_PIPELINES(X) \
    X(sphere_vis,        sphere_vs,  sphere_fs,            PIPE_SHADED, STRIP) \
    X(sphere_mask,       sphere_vs,  sphere_mask_fs,       PIPE_MASK,   STRIP) \
    X(capsule_vis,       capsule_vs, capsule_fs,           PIPE_SHADED, LIST) \
    X(capsule_mask,      capsule_vs, capsule_mask_fs,      PIPE_MASK,   LIST) \
    X(spline_vis,        spline_vs,  spline_fs,            PIPE_VIS,    LIST) \
    X(spline_mask,       spline_vs,  spline_mask_fs,       PIPE_MASK,   LIST) \
    X(polygon_vis,       polygon_vs, polygon_fs,           PIPE_SHADED, LIST) \
    X(polygon_mask,      polygon_vs, polygon_mask_fs,      PIPE_MASK,   LIST) \
    X(triangle_vis,      triangle_vs, triangle_fs,         PIPE_VIS,    LIST) \
    X(triangle_mask,     triangle_vs, triangle_mask_fs,    PIPE_MASK,   LIST) \
    X(merge,             merge_vs,   merge_fs,             PIPE_SHADED, LIST) \
    X(field,             merge_vs,   field_fs,             PIPE_SHADED, LIST)  /* PROTOTYPE: the field where opaque (field_fs) */ \
    /* depth-only frames': no colour attachment (triangles: no fragment stage) */ \
    X(sphere_depth,      sphere_vs,  sphere_depth_fs,      PIPE_DEPTH,  STRIP) \
    X(capsule_depth,     capsule_vs, capsule_depth_fs,     PIPE_DEPTH,  LIST) \
    X(spline_depth,      spline_vs,  spline_depth_fs,      PIPE_DEPTH,  LIST) \
    X(polygon_depth,     polygon_vs, polygon_depth_fs,     PIPE_DEPTH,  LIST) \
    X(triangle_depth,    triangle_vs, no_fs,               PIPE_DEPTH,  LIST) \
    X(triangle_ix_depth, triangle_ix_vs, no_fs,            PIPE_DEPTH,  LIST) \
    /* the meshlets in hardware (meshlet_vs): a meshlet an instance, three vertices a triangle, what a triangle is by a
       flat varying. Never over an index buffer: on an RTX 3080 that was slower at every size (its pass, and
       SV_PrimitiveID's lookup in the fragments, cost more than the vertices it saved) */ \
    X(meshlet_vis,       meshlet_vs, triangle_fs,          PIPE_VIS,    LIST) \
    X(meshlet_depth,     meshlet_vs, no_fs,                PIPE_DEPTH,  LIST) \
    X(merge_depth,       merge_vs,   merge_depth_fs,       PIPE_DEPTH,  LIST) \
    /* the parts without sections (hw2f): spline_full_fs */ \
    X(spline_full,       spline_vs,  spline_full_fs,       PIPE_VIS,    LIST) \
    X(spline_full_depth, spline_vs,  spline_full_depth_fs, PIPE_DEPTH,  LIST)
/* transparent, into the K-buffer: its cascade (64-bit atomics that return the old value: atomic_int64_fetch) */
#define MDR_PIPELINES_KB(X) \
    X(sphere_kb,   sphere_vs,   sphere_kb_fs,   PIPE_KB, STRIP) \
    X(capsule_kb,  capsule_vs,  capsule_kb_fs,  PIPE_KB, LIST) \
    X(triangle_kb, triangle_vs, triangle_kb_fs, PIPE_KB, LIST) \
    X(meshlet_kb,  meshlet_vs,  triangle_kb_fs,  PIPE_KB, LIST)
/* the triangles over their index buffer (triangles_index), what they are by SV_PrimitiveID: fragment_primitive_id */
#define MDR_PIPELINES_IX(X)     X(triangle_ix_vis, triangle_ix_vs, triangle_ix_fs,     PIPE_VIS, LIST)
#define MDR_PIPELINES_IX_KB(X)  X(triangle_ix_kb,  triangle_ix_vs, triangle_kb_ix_fs,  PIPE_KB,  LIST)
#define MDR_PIPELINES_IX_KB2(X) X(triangle_ix_kb2, triangle_ix_vs, triangle_kb2_ix_fs, PIPE_KB,  LIST)
/* ... and its two-pass fallback (32-bit atomics: fragment_stores) */
#define MDR_PIPELINES_KB2(X) \
    X(sphere_kb2,   sphere_vs,   sphere_kb2_fs,   PIPE_KB, STRIP) \
    X(capsule_kb2,  capsule_vs,  capsule_kb2_fs,  PIPE_KB, LIST) \
    X(triangle_kb2, triangle_vs, triangle_kb2_fs, PIPE_KB, LIST) \
    X(meshlet_kb2,  meshlet_vs,  triangle_kb2_fs,  PIPE_KB, LIST)
/* A kernel: X(name, entry point). The heavy twins (kind_taken) run only for frames with splines or polygons */
#define MDR_KERNELS(X) \
    X(k_resolve, resolve) X(k_mask_visible, mask_visible) X(k_export, export_targets) X(k_pick, pick) \
    X(k_cull, cull) X(k_finalize, finalize) X(k_hiz, hiz_reduce) X(k_refit, refit) X(k_cull_clusters, cull_clusters) \
    X(k_joints, joints) X(k_tri_index, triangles_index) X(k_resolve_small, resolve_small) X(k_resolve_layers, resolve_layers) \
    X(k_refit_heavy, refit_heavy) X(k_cull_heavy, cull_heavy) X(k_resolve_heavy, resolve_heavy) X(k_resolve_poly, resolve_poly) \
    X(k_spline_order, spline_order) X(k_spline_records, spline_records) X(k_spline_sections, spline_sections) \
    X(k_refit_roots, refit_roots) X(k_cull_roots, cull_roots) X(k_bound_copies, bound_copies) X(k_cull_copies, cull_copies) \
    X(k_inst_grid, inst_grid) X(k_agg_stats, agg_stats) X(k_splat, splat) X(k_field_march, field_march_k)
/* the compute raster's (64-bit minimum and maximum: atomic_int64) */
#define MDR_KERNELS_I64(X) \
    X(k_raster_small, raster_small) X(k_raster_spheres, raster_clusters_spheres) X(k_raster_capsules, raster_clusters_capsules) \
    X(k_raster_tiny, raster_clusters_tiny) X(k_raster_meshlets, raster_meshlets)

#define MDR_DECL_PIPE(name, vs, fs, kind, topo) md_gpu_pipeline_t name;
#define MDR_DECL_KERNEL(name, entry)             md_gpu_kernel_t name;
#define MD_RENDER_PROGRAMS \
    MDR_PIPELINES(MDR_DECL_PIPE) MDR_PIPELINES_KB(MDR_DECL_PIPE) MDR_PIPELINES_KB2(MDR_DECL_PIPE) \
    MDR_PIPELINES_IX(MDR_DECL_PIPE) MDR_PIPELINES_IX_KB(MDR_DECL_PIPE) MDR_PIPELINES_IX_KB2(MDR_DECL_PIPE) \
    MDR_KERNELS(MDR_DECL_KERNEL) MDR_KERNELS_I64(MDR_DECL_KERNEL)

typedef struct programs_t { MD_RENDER_PROGRAMS } programs_t;

struct md_render {
    md_gpu_device_t   dev;
    md_allocator_i*   alloc;
    union {
        struct { MD_RENDER_PROGRAMS };    /* the set in use: r->k_cull, r->sphere_vis, ... */
        programs_t prog;
    };
    programs_t        sets[4];         /* [ATTR_OFFSETS]: made, the others on the first frame that needs them */
    bool              have_set[4];
    uint32_t          set_in_use;
    bool              atomic_int64;    /* the compute raster is possible */
    bool              atomic_int64_fetch;  /* the K-buffer's cascade is (in fragment stages) */
    bool              fragment_stores;     /* its two-pass fallback is */
    bool              primitive_id;        /* triangles share their vertices (triangles_index) */
    uint32_t          vendor_id;       /* the device's (spline_group_for) */
};

/* PIPE_VIS: the ids and the heavy kinds' normals; PIPE_SHADED: all four
   targets (spheres and capsules shade in the raster, ShadedOut) */
enum { PIPE_VIS, PIPE_SHADED, PIPE_MASK, PIPE_KB, PIPE_DEPTH };
/* The shaders' specialization constants (md_render.slang, in declaration order) */
typedef struct spec_t {
    uint32_t attr_offsets;     /* ATTR_OFFSETS: bit 0 batches with per instance attributes (md_render_batch_t.attr_offset)
                                  or coordinate sets, bit 1 batches in copies */
} spec_t;

/* (the spheres' quads as strips of 4, sphere_vs: a list of 6 ran the vertex stage 6 times a sphere) */
#define MDR_TOPO_STRIP MD_GPU_TOPOLOGY_TRIANGLE_STRIP
#define MDR_TOPO_LIST  MD_GPU_TOPOLOGY_TRIANGLES
static md_gpu_pipeline_t make_pipeline(md_gpu_device_t dev, const spec_t* spec, md_gpu_shader_t vs, md_gpu_shader_t fs, int kind, const char* label, md_gpu_topology_t topology) {
    const bool mask = kind == PIPE_MASK;
    md_gpu_pipeline_desc_t pd = {0};
    pd.constants      = spec;
    pd.constants_size = sizeof(*spec);
    pd.vertex       = vs;
    pd.fragment     = fs;
    pd.topology     = topology;
    pd.color_count  = 1;
    pd.depth_format = MD_GPU_FORMAT_D32_FLOAT;
    pd.label        = label;
    if (kind == PIPE_DEPTH) {
        pd.color_count = 0;
    } else if (kind == PIPE_KB) {
        /* The K-buffer's: no depth attachment (the fragments test the opaque
           depth themselves, before their atomics), and a colour attachment
           only because a pass needs one, never written */
        pd.depth_format             = MD_GPU_FORMAT_INVALID;
        pd.color[0].format          = MD_GPU_FORMAT_RGBA8_UNORM;
        pd.color[0].write_disable   = MD_GPU_COLOR_R | MD_GPU_COLOR_G | MD_GPU_COLOR_B | MD_GPU_COLOR_A;
    } else if (mask) {
        pd.color[0].format              = MD_GPU_FORMAT_RGBA8_UNORM;
        pd.color[0].blend.enable        = true;
        pd.color[0].blend.src_color     = MD_GPU_BLEND_ONE;
        pd.color[0].blend.dst_color     = MD_GPU_BLEND_ONE;
        pd.color[0].blend.color_op      = MD_GPU_BLEND_OP_MAX;
        pd.color[0].blend.src_alpha     = MD_GPU_BLEND_ONE;
        pd.color[0].blend.dst_alpha     = MD_GPU_BLEND_ONE;
        pd.color[0].blend.alpha_op      = MD_GPU_BLEND_OP_MAX;
        pd.color[0].write_disable       = MD_GPU_COLOR_R | MD_GPU_COLOR_B;   /* the visible part is the kernel's */
    } else {
        /* the raster's targets: ids, normals, colours, motion (run_raster).
           The colours and the motion are the shaded kinds' (ShadedOut); the
           others leave them to the resolve */
        pd.color_count     = 4;
        pd.color[0].format = MD_GPU_FORMAT_RG32_UINT;
        pd.color[1].format = MD_GPU_FORMAT_RG16_FLOAT;
        pd.color[2].format = MD_GPU_FORMAT_RGBA8_UNORM;
        pd.color[3].format = MD_GPU_FORMAT_RG16_FLOAT;
        if (kind != PIPE_SHADED) {
            pd.color[2].write_disable = MD_GPU_COLOR_R | MD_GPU_COLOR_G | MD_GPU_COLOR_B | MD_GPU_COLOR_A;
            pd.color[3].write_disable = MD_GPU_COLOR_R | MD_GPU_COLOR_G | MD_GPU_COLOR_B | MD_GPU_COLOR_A;
        }
    }
    return md_gpu_pipeline_create(dev, &pd);
}

static md_gpu_kernel_t kernel(md_gpu_device_t device, md_gpu_kernel_desc_t* kd, const spec_t* spec) {
    kd->constants      = spec;
    kd->constants_size = sizeof(*spec);
    return md_gpu_kernel_create(device, kd);
}

static void programs_destroy(programs_t* p);

/* The set of programs of ATTR_OFFSETS attr_offsets into r's fields in use (r->prog). The optional ones (the compute
   raster, the K-buffer) as r's flags allow, which the first set made decides */
static bool create_programs(md_render_ctx_t r, uint32_t attr_offsets) {
    md_gpu_device_t device = r->dev;
    const spec_t spec = { attr_offsets };
    memset(&r->prog, 0, sizeof(r->prog));
    md_gpu_kernel_desc_t kd;
    #define md_shader_md_render_no_fs_shader() ((md_gpu_shader_t){0})
    #define MAKE_PIPE(name, vs, fs, kind, topo) \
        r->name = make_pipeline(device, &spec, md_shader_md_render_##vs##_shader(), md_shader_md_render_##fs##_shader(), kind, "md_render." #name, MDR_TOPO_##topo);
    #define MAKE_KERNEL(name, entry) kd = md_shader_md_render_##entry##_kernel(); r->name = kernel(device, &kd, &spec);
    #define ANY_MISSING(name, ...) || !r->name
    MDR_PIPELINES(MAKE_PIPE)
    MDR_KERNELS(MAKE_KERNEL)
    if (r->fragment_stores) {
        MDR_PIPELINES_KB2(MAKE_PIPE)
        if (false MDR_PIPELINES_KB2(ANY_MISSING)) r->fragment_stores = r->atomic_int64_fetch = false;
    }
    if (r->atomic_int64_fetch) {        /* without it (and the fallback) no transparency */
        MDR_PIPELINES_KB(MAKE_PIPE)
        if (false MDR_PIPELINES_KB(ANY_MISSING)) r->atomic_int64_fetch = false;
    }
    if (r->primitive_id) {
        MDR_PIPELINES_IX(MAKE_PIPE)
        if (r->fragment_stores)    { MDR_PIPELINES_IX_KB2(MAKE_PIPE) }
        if (r->atomic_int64_fetch) { MDR_PIPELINES_IX_KB(MAKE_PIPE) }
        if ((false MDR_PIPELINES_IX(ANY_MISSING)) || (r->fragment_stores && (false MDR_PIPELINES_IX_KB2(ANY_MISSING))) ||
            (r->atomic_int64_fetch && (false MDR_PIPELINES_IX_KB(ANY_MISSING)))) r->primitive_id = false;
    }
    if (r->atomic_int64) {
        MDR_KERNELS_I64(MAKE_KERNEL)
        if (false MDR_KERNELS_I64(ANY_MISSING)) r->atomic_int64 = false;
    }
    const bool missing = false MDR_PIPELINES(ANY_MISSING) MDR_KERNELS(ANY_MISSING);
    #undef md_shader_md_render_no_fs_shader
    #undef MAKE_PIPE
    #undef MAKE_KERNEL
    #undef ANY_MISSING
    if (missing) {
        MD_LOG_ERROR("md_render: pipeline or kernel creation failed: %s", md_gpu_last_error());
        return false;
    }
    return true;
}

md_render_ctx_t md_render_create(md_gpu_device_t device, const md_render_desc_t* desc) {
    if (!device) {
        MD_LOG_ERROR("md_render: no device");
        return NULL;
    }
    md_gpu_device_info_t info;
    if (!md_gpu_device_info(device, &info) || !info.supports_graphics) {
        MD_LOG_ERROR("md_render: the device has no graphics support");
        return NULL;
    }
    md_allocator_i* alloc = (desc && desc->alloc) ? desc->alloc : md_get_heap_allocator();
    md_render_ctx_t r = md_alloc(alloc, sizeof(struct md_render));
    if (!r) return NULL;
    memset(r, 0, sizeof(*r));
    r->dev   = device;
    r->alloc = alloc;

    r->atomic_int64 = info.atomic_int64_min_max;
    r->atomic_int64_fetch = info.atomic_int64 && info.fragment_stores;
    r->fragment_stores    = info.fragment_stores;
    r->primitive_id       = info.fragment_primitive_id;
    r->vendor_id    = info.vendor_id;
    if (!create_programs(r, 0)) {
        programs_destroy(&r->prog);
        md_free(alloc, r, sizeof(struct md_render));
        return NULL;
    }
    r->sets[0] = r->prog;
    r->have_set[0] = true;
    r->set_in_use = 0;
    return r;
}

static void programs_destroy(programs_t* p) {
    #define FREE_PIPE(name, ...)   if (p->name) md_gpu_pipeline_destroy(p->name);
    #define FREE_KERNEL(name, ...) if (p->name) md_gpu_kernel_destroy(p->name);
    MDR_PIPELINES(FREE_PIPE) MDR_PIPELINES_KB(FREE_PIPE) MDR_PIPELINES_KB2(FREE_PIPE)
    MDR_PIPELINES_IX(FREE_PIPE) MDR_PIPELINES_IX_KB(FREE_PIPE) MDR_PIPELINES_IX_KB2(FREE_PIPE)
    MDR_KERNELS(FREE_KERNEL) MDR_KERNELS_I64(FREE_KERNEL)
    #undef FREE_PIPE
    #undef FREE_KERNEL
    memset(p, 0, sizeof(*p));
}

void md_render_destroy(md_render_ctx_t r) {
    if (!r) return;
    /* the set in use is one of the sets made (its fields r->prog) */
    for (uint32_t i = 0; i < 4; ++i) if (r->have_set[i]) programs_destroy(&r->sets[i]);
    md_free(r->alloc, r, sizeof(struct md_render));
}

/* =========================================================================
   Small math (double where it is cheap and matters: inverses)
   ========================================================================= */

static void mat_mul(float out[16], const float a[16], const float b[16]) {
    float t[16];
    for (int c = 0; c < 4; ++c)
        for (int r = 0; r < 4; ++r) {
            double s = 0;
            for (int k = 0; k < 4; ++k) s += (double)a[k * 4 + r] * (double)b[c * 4 + k];
            t[c * 4 + r] = (float)s;
        }
    memcpy(out, t, sizeof(t));
}

static bool mat_inverse(float out[16], const float m[16]) {
    double a[16], inv[16];
    for (int i = 0; i < 16; ++i) a[i] = m[i];
    inv[0]  =  a[5]*a[10]*a[15] - a[5]*a[11]*a[14] - a[9]*a[6]*a[15] + a[9]*a[7]*a[14] + a[13]*a[6]*a[11] - a[13]*a[7]*a[10];
    inv[4]  = -a[4]*a[10]*a[15] + a[4]*a[11]*a[14] + a[8]*a[6]*a[15] - a[8]*a[7]*a[14] - a[12]*a[6]*a[11] + a[12]*a[7]*a[10];
    inv[8]  =  a[4]*a[9]*a[15]  - a[4]*a[11]*a[13] - a[8]*a[5]*a[15] + a[8]*a[7]*a[13] + a[12]*a[5]*a[11] - a[12]*a[7]*a[9];
    inv[12] = -a[4]*a[9]*a[14]  + a[4]*a[10]*a[13] + a[8]*a[5]*a[14] - a[8]*a[6]*a[13] - a[12]*a[5]*a[10] + a[12]*a[6]*a[9];
    inv[1]  = -a[1]*a[10]*a[15] + a[1]*a[11]*a[14] + a[9]*a[2]*a[15] - a[9]*a[3]*a[14] - a[13]*a[2]*a[11] + a[13]*a[3]*a[10];
    inv[5]  =  a[0]*a[10]*a[15] - a[0]*a[11]*a[14] - a[8]*a[2]*a[15] + a[8]*a[3]*a[14] + a[12]*a[2]*a[11] - a[12]*a[3]*a[10];
    inv[9]  = -a[0]*a[9]*a[15]  + a[0]*a[11]*a[13] + a[8]*a[1]*a[15] - a[8]*a[3]*a[13] - a[12]*a[1]*a[11] + a[12]*a[3]*a[9];
    inv[13] =  a[0]*a[9]*a[14]  - a[0]*a[10]*a[13] - a[8]*a[1]*a[14] + a[8]*a[2]*a[13] + a[12]*a[1]*a[10] - a[12]*a[2]*a[9];
    inv[2]  =  a[1]*a[6]*a[15]  - a[1]*a[7]*a[14]  - a[5]*a[2]*a[15] + a[5]*a[3]*a[14] + a[13]*a[2]*a[7]  - a[13]*a[3]*a[6];
    inv[6]  = -a[0]*a[6]*a[15]  + a[0]*a[7]*a[14]  + a[4]*a[2]*a[15] - a[4]*a[3]*a[14] - a[12]*a[2]*a[7]  + a[12]*a[3]*a[6];
    inv[10] =  a[0]*a[5]*a[15]  - a[0]*a[7]*a[13]  - a[4]*a[1]*a[15] + a[4]*a[3]*a[13] + a[12]*a[1]*a[7]  - a[12]*a[3]*a[5];
    inv[14] = -a[0]*a[5]*a[14]  + a[0]*a[6]*a[13]  + a[4]*a[1]*a[14] - a[4]*a[2]*a[13] - a[12]*a[1]*a[6]  + a[12]*a[2]*a[5];
    inv[3]  = -a[1]*a[6]*a[11]  + a[1]*a[7]*a[10]  + a[5]*a[2]*a[11] - a[5]*a[3]*a[10] - a[9]*a[2]*a[7]   + a[9]*a[3]*a[6];
    inv[7]  =  a[0]*a[6]*a[11]  - a[0]*a[7]*a[10]  - a[4]*a[2]*a[11] + a[4]*a[3]*a[10] + a[8]*a[2]*a[7]   - a[8]*a[3]*a[6];
    inv[11] = -a[0]*a[5]*a[11]  + a[0]*a[7]*a[9]   + a[4]*a[1]*a[11] - a[4]*a[3]*a[9]  - a[8]*a[1]*a[7]   + a[8]*a[3]*a[5];
    inv[15] =  a[0]*a[5]*a[10]  - a[0]*a[6]*a[9]   - a[4]*a[1]*a[10] + a[4]*a[2]*a[9]  + a[8]*a[1]*a[6]   - a[8]*a[2]*a[5];
    double det = a[0] * inv[0] + a[1] * inv[4] + a[2] * inv[8] + a[3] * inv[12];
    if (det == 0.0 || !isfinite(det)) return false;
    det = 1.0 / det;
    for (int i = 0; i < 16; ++i) out[i] = (float)(inv[i] * det);
    return true;
}

static void put_mat(md_gpu_float4 dst[4], const float m[16]) {
    for (int c = 0; c < 4; ++c) {
        dst[c].x = m[c * 4 + 0];
        dst[c].y = m[c * 4 + 1];
        dst[c].z = m[c * 4 + 2];
        dst[c].w = m[c * 4 + 3];
    }
}

static const float IDENTITY[16] = { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1 };

static float halton(uint32_t i, uint32_t base) {
    float f = 1.0f, r = 0.0f;
    while (i > 0) {
        f /= (float)base;
        r += f * (float)(i % base);
        i /= base;
    }
    return r;
}

/* =========================================================================
   Views
   ========================================================================= */

typedef struct pick_meta_t {
    uint64_t key;
    uint32_t kind;
    uint32_t count;
} pick_meta_t;

/* A request, by its stamp (seq; its slot seq % PICK_SLOTS): its pixel and the batches of the raster it read */
typedef struct pick_slot_t {
    uint64_t      seq;
    uint32_t      x, y;
    pick_meta_t*  meta;
    uint32_t      meta_count;
} pick_slot_t;

struct md_render_view {
    md_render_ctx_t     r;
    char                label[64];

    uint32_t            width, height;
    md_render_targets_t t;
    bool                depth_only;     /* the targets are a depth-only frame's: the depth alone */

    /* md_render_debug_view's: MD_RENDER_DEBUG_*, the compute raster's extent;
       a change rasterises at the next draw */
    uint32_t            dbg_options;
    float               dbg_small_px;
    bool                dbg_changed;

    /* The frame of the last draw, and of the last raster */
    bool                has_raster;
    md_render_frame_t   last;              /* scalars; batches below           */
    md_render_batch_t*  batches;           /* [batch_cap]                      */
    float*              xforms;            /* transforms of `batches`, packed  */
    uint32_t*           xform_offset;      /* [batch_cap] in floats: batches given the
                                              same transforms share them          */
    uint32_t*           xform_n;           /* [batch_cap] transforms of each    */
    uint32_t*           xform_owner;       /* [batch_cap] scratch: share_transforms */
    uint32_t            batch_cap;
    uint32_t            xform_cap;         /* floats                           */
    pick_meta_t*        raster_meta;       /* batches as of the last raster    */
    uint32_t            raster_meta_count;

    double              raster_time;
    float               raster_view[16];
    float               raster_proj[16];   /* unjittered                       */
    uint32_t            sample;            /* of the targets                   */
    uint32_t            settle;            /* rasters still to make though nothing changes: the
                                              aggregates' membership (cull_copies: a group one once
                                              it was a raster before) settles before the view rests */
    float               jitter[2];

    /* GPU */
    gpu_view_t          vd, vd_mask;       /* the view, and the masks' (unjittered): the arguments' copy (gpu_args_t.vd) */
    md_gpu_addr_t       batch_buf;
    uint32_t            batch_buf_cap;
    md_gpu_addr_t       xform_buf;         /* current then previous per batch  */
    size_t              xform_buf_cap;     /* bytes                            */
    md_gpu_addr_t       sets_buf;          /* per batch with coordinate sets: its sets' deltas, its instances' sets */
    size_t              sets_buf_cap;
    uint64_t            sets_sig;          /* of the tables in sets_buf (upload_sets): written again when it changes */
    uint64_t*           set_hash;          /* the frame's batches' sets_hash, once a frame (md_render_view_draw) */
    uint32_t            set_hash_cap;
    gpu_batch_t*        table;             /* host copy of the batch table     */

    /* Cull lists, counters, compute raster buffer, depth pyramid */
    md_gpu_addr_t       lists_buf;         /* gpu_lists_t                      */
    md_gpu_addr_t       tri_index;         /* its tri_index, for the draws     */
    bool                msh_on, msh_tr;    /* this raster has meshlets; transparent ones */
    bool                tri_on;            /* ... and triangles without (the element cull's) */
    uint64_t            msh_trw;           /* the transparent meshlets' triangle slots (of trw[2]) */
    md_gpu_addr_t       list_mem;          /* the lists themselves             */
    size_t              list_mem_cap;
    md_gpu_addr_t       sect_mem;          /* the spline parts' sections (Lists.hw2s), sized by the count asked */
    size_t              sect_mem_cap;      /* for in a frame before (C_SECT in the stats) */
    uint32_t            sect_need;
    /* Each list's entries (L_*): those it holds (gpu_lists_t.caps), the most it may hold (its worst case, or the
       ceiling), the most a raster asked for (its counts, in the stats) */
    uint32_t            list_cap[L_COUNT];
    uint32_t            list_warned;       /* the lists md_render_view_stats has told of, at their most and short (a bit each) */
    uint32_t            list_max[L_COUNT];
    uint64_t            list_seen[L_COUNT];
    md_gpu_addr_t       counters;          /* uint32 [C_COUNT]                 */
    md_gpu_addr_t       zero;              /* 256 zero bytes: the absent arrays (no_null) */
    md_gpu_addr_t       box_idx;           /* uint16 [36]: a box over its 8 corners (spline parts, polygons) */
    md_gpu_addr_t       quad_idx;          /* uint16 [6]: a capsule's quad over its 4 corners (capsule_quad_corner) */
    md_gpu_addr_t       vis64;
    size_t              vis64_cap;
    /* Joints (md_render_capsule_style_t.joint_key): the spheres' bits, a word range per batch of them, and what
       they were last marked for (joints_mark) */
    md_gpu_addr_t       ctile_mem;         /* Lists.ctiles */
    size_t              ctile_cap;
    md_gpu_addr_t       joint_buf;
    size_t              joint_cap;
    uint32_t            joint_words;
    uint64_t            joint_sig;
    bool                joints_dirty;
    md_gpu_addr_t       kbuf;              /* K-buffer and layers (TRANSPARENCY), while a raster has them */
    size_t              kbuf_cap;
    md_gpu_addr_t       layer_mem;
    size_t              layer_cap;
    uint32_t            kbuf_k;            /* of the last raster; 0: none */
    bool                kbuf_split;        /* by the two-pass fallback */
    md_gpu_addr_t       bounds_mem;        /* per cluster: 2 float4 bounds, 1 uint state */
    md_gpu_addr_t       smap_mem;          /* per spline part (elements times instances): its record and kept neighbours (Lists.smap) */
    md_gpu_addr_t       fate_mem;          /* per instance: its root's word (fate, age); prefixes; records (cull_roots); the copies' */
    size_t              fate_cap;
    uint32_t            total_roots, total_inst_work, inst_words, root_rec_cap;
    uint32_t            slot_cap, copy_off, copy_words, copy_rec_cap, total_copy_work, total_mol_work, bbox_off, bbox_slots;
    /* Aggregates (md_render_batch_t.aggregate_px; agg_setup): per aggregating batch (a lead) its batch, its groups, its
       words in agg_mem (md_render.slang's agg_*); drawn as Gaussian splats (splat_*) into a layer of their own */
    uint32_t            agg_arr_cap, agg_n;
    float               agg_px_max;        /* the largest aggregate_px of the leads */
    uint32_t*           agg_src;
    uint32_t*           agg_groups;
    uint32_t*           agg_lead;          /* per batch of the caller's: UINT32_MAX none, its own index (aggregates of its
                                              own: agg_src's), or the earlier one's whose groups and decisions it takes */
    size_t*             agg_off;
    md_gpu_addr_t       agg_mem;
    size_t              agg_cap;
    uint64_t            agg_layout;        /* of the sources and their groups: the memory zeroed when it changes */
    bool                agg_valid;         /* agg_stats' of the groups and the colours as they are */
    md_gpu_addr_t       splat_mem, splat_img;
    size_t              splat_mem_cap, splat_img_cap;
    md_gpu_addr_t       field_mem;         /* PROTOTYPE: the aggregates' density field, in place of their splats */
    size_t              field_cap;
    uint32_t            field_vox;         /* its voxels at most (0: none) */
    uint32_t            field_groups;      /* the changes it holds: the leads' groups */
    uint32_t            field_tab;         /* its table's bricks */
    bool                splat_on;          /* the last raster drew splats (its lists' splat_img) */
    bool                splat_binned;      /* this raster's splats binned (after phase 1) */
    md_gpu_addr_t       res_mem;           /* the residency's (RES_BYTES) */
    uint64_t            res_budget;        /* md_render_view_set_resident_budget's */
    bool                res_on;            /* this raster's batches have candidates (resident_px) */
    uint32_t            res_returned;      /* the last raster md_render_view_residents returned */
    md_gpu_addr_t       igrid_mem;         /* the instances' grid (inst_grid)  */
    size_t              igrid_cap;
    uint32_t            igrid_cells, igrid_blocks;
    size_t              smap_cap;
    size_t              bounds_cap;
    bool                bounds_valid;      /* of the last raster's geometry   */
    bool                bbox_valid;        /* bound_copies' bounds: of the geometry and instance transforms as they are */
    bool                state_lists_ok;    /* hold the current state bits     */
    /* The depth pyramid of phase 1's raster, which phase 2 tests against */
    md_gpu_texture_t    hiz;
    uint32_t            hiz_w, hiz_h, hiz_levels;
    /* The visible set (cull_clusters), kept from raster to raster in vis_mem: a header of two uint4 (each list's
       count and grid, at 0 and 16), the ages (4 bits a cluster; vis_words of them), then the two lists of vis_cap entries (+1
       spare; a block of a cluster and its elements' ages, 48 bytes), the last raster's the one vis_parity names. It holds for the batches whose keys, kinds, counts,
       clusters and instances vis_sig sums up; vis_seen: the most a raster asked to put in it. */
    md_gpu_addr_t       vis_mem;
    size_t              vis_mem_cap;
    uint32_t            vis_words, vis_cap, vis_parity;
    uint64_t            vis_sbytes;        /* the spline clusters' strides after the ages (ensure_vis) */
    uint64_t            vis_sig, vis_seen;
    bool                vis_ok;
    uint32_t            raster_count;
    bool                moved;          /* of the latest raster: md_render_targets_t.moved */

    struct {
        md_gpu_mem_t    host;
        md_gpu_sync_t   sync;
        bool            pending;
        uint32_t        raster;
        uint64_t        elements;
        uint32_t        clusters;
        bool            refitted;
        uint32_t        caps[L_COUNT];     /* the lists' as it was drawn */
        md_gpu_mem_t    res_host;          /* the residency's chosen (header and list), HOST_READ */
        bool            res;               /* res_host holds this raster's */
        uint64_t*       res_keys;          /* the raster's batches' keys, by slot */
        uint32_t        res_nkeys, res_keys_cap;
    } stats[STAT_SLOTS];
    uint32_t            stats_returned;

    pick_slot_t         picks[PICK_SLOTS];
    uint64_t            pick_seq;
    uint64_t            pick_returned;
    md_gpu_mem_t        pick_host;         /* HOST_READ: the kernel's answer, read without a sync (pick) */
};

md_render_view_t md_render_view_create(md_render_ctx_t r, const char* label) {
    if (!r) return NULL;
    md_render_view_t v = md_alloc(r->alloc, sizeof(struct md_render_view));
    if (!v) return NULL;
    memset(v, 0, sizeof(*v));
    v->r = r;
    if (label) {
        strncpy(v->label, label, sizeof(v->label) - 1);
    }
    return v;
}

void md_render_debug_view(md_render_view_t v, uint32_t options, float small_pixels) {
    if (!v) return;
    v->dbg_changed |= options != v->dbg_options || small_pixels != v->dbg_small_px;
    v->dbg_options  = options;
    v->dbg_small_px = small_pixels;
}

float md_render_debug_small_px(md_render_view_t v) {
    if (!v) return 0.0f;
    return v->dbg_small_px > 0.0f ? v->dbg_small_px : small_pixels_for(v->r->vendor_id);
}

static void destroy_targets(md_render_view_t v) {
    md_gpu_texture_t* ts[] = { &v->t.depth, &v->t.id, &v->t.color, &v->t.normal, &v->t.motion, &v->t.mask };
    for (size_t i = 0; i < sizeof(ts) / sizeof(ts[0]); ++i) {
        if (*ts[i]) md_gpu_texture_destroy(*ts[i]);
        *ts[i] = NULL;
    }
}

static void free_pick(md_render_view_t v, md_gpu_stream_t s, pick_slot_t* p) {
    (void)s;
    if (p->meta)     md_free(v->r->alloc, p->meta, p->meta_count * sizeof(pick_meta_t));
    memset(p, 0, sizeof(*p));
}

void md_render_view_destroy(md_gpu_stream_t s, md_render_view_t v) {
    if (!v) return;
    md_allocator_i* a = v->r->alloc;
    destroy_targets(v);
    if (v->batch_buf) md_gpu_free(s, v->batch_buf);
    if (v->xform_buf) md_gpu_free(s, v->xform_buf);
    if (v->sets_buf)  md_gpu_free(s, v->sets_buf);
    if (v->lists_buf) md_gpu_free(s, v->lists_buf);
    if (v->bounds_mem) md_gpu_free(s, v->bounds_mem);
    if (v->smap_mem) md_gpu_free(s, v->smap_mem);
    if (v->fate_mem) md_gpu_free(s, v->fate_mem);
    if (v->igrid_mem) md_gpu_free(s, v->igrid_mem);
    if (v->agg_mem)   md_gpu_free(s, v->agg_mem);
    if (v->agg_src)    md_free(a, v->agg_src, v->agg_arr_cap * sizeof(uint32_t));
    if (v->agg_groups) md_free(a, v->agg_groups, v->agg_arr_cap * sizeof(uint32_t));
    if (v->agg_lead)   md_free(a, v->agg_lead, v->agg_arr_cap * sizeof(uint32_t));
    if (v->agg_off)    md_free(a, v->agg_off, v->agg_arr_cap * sizeof(size_t));
    if (v->splat_mem)  md_gpu_free(s, v->splat_mem);
    if (v->splat_img)  md_gpu_free(s, v->splat_img);
    if (v->field_mem)  md_gpu_free(s, v->field_mem);
    if (v->list_mem)  md_gpu_free(s, v->list_mem);
    if (v->sect_mem)  md_gpu_free(s, v->sect_mem);
    if (v->counters)  md_gpu_free(s, v->counters);
    if (v->zero)      md_gpu_free(s, v->zero);
    if (v->box_idx)   md_gpu_free(s, v->box_idx);
    if (v->quad_idx)  md_gpu_free(s, v->quad_idx);
    if (v->vis64)     md_gpu_free(s, v->vis64);
    if (v->joint_buf) md_gpu_free(s, v->joint_buf);
    if (v->ctile_mem) md_gpu_free(s, v->ctile_mem);
    if (v->kbuf)      md_gpu_free(s, v->kbuf);
    if (v->layer_mem) md_gpu_free(s, v->layer_mem);
    if (v->hiz)       md_gpu_texture_destroy(v->hiz);
    if (v->vis_mem)   md_gpu_free(s, v->vis_mem);
    for (uint32_t i = 0; i < STAT_SLOTS; ++i) {
        if (v->stats[i].host.gpu) md_gpu_free(s, v->stats[i].host.gpu);
        if (v->stats[i].res_host.gpu) md_gpu_free(s, v->stats[i].res_host.gpu);
        if (v->stats[i].res_keys) md_free(v->r->alloc, v->stats[i].res_keys, v->stats[i].res_keys_cap * sizeof(uint64_t));
    }
    if (v->res_mem) md_gpu_free(s, v->res_mem);
    for (uint32_t i = 0; i < PICK_SLOTS; ++i) free_pick(v, s, &v->picks[i]);
    if (v->pick_host.gpu) md_gpu_free(s, v->pick_host.gpu);
    if (v->batches)      md_free(a, v->batches, v->batch_cap * sizeof(md_render_batch_t));
    if (v->table)        md_free(a, v->table, v->batch_cap * sizeof(gpu_batch_t));
    if (v->xform_offset) md_free(a, v->xform_offset, (v->batch_cap + 1) * sizeof(uint32_t));
    if (v->xform_n)      md_free(a, v->xform_n, v->batch_cap * sizeof(uint32_t));
    if (v->xform_owner)  md_free(a, v->xform_owner, v->batch_cap * sizeof(uint32_t));
    if (v->xforms)       md_free(a, v->xforms, v->xform_cap * sizeof(float));
    if (v->set_hash)     md_free(a, v->set_hash, v->set_hash_cap * sizeof(uint64_t));
    if (v->raster_meta)  md_free(a, v->raster_meta, v->raster_meta_count * sizeof(pick_meta_t));
    md_free(a, v, sizeof(struct md_render_view));
}

static md_gpu_texture_t make_target(md_gpu_stream_t s, md_gpu_format_t fmt, md_gpu_tex_usage_t usage, uint32_t w, uint32_t h, const char* label) {
    md_gpu_texture_desc_t td = {0};
    td.type   = MD_GPU_TEX_2D;
    td.format = fmt;
    td.usage  = usage;
    td.width  = w;
    td.height = h;
    td.label  = label;
    return md_gpu_texture_create(s, &td);
}

/* The targets of a frame of the size, of its kind: a depth-only frame's the
   depth alone (it rasterises into no colour attachment, and nothing resolves) */
static bool ensure_targets(md_gpu_stream_t s, md_render_view_t v, uint32_t w, uint32_t h, bool depth_only) {
    if (v->t.depth && v->width == w && v->height == h && v->depth_only == depth_only) return true;
    destroy_targets(v);
    const md_gpu_tex_usage_t RT = MD_GPU_TEX_RENDER_TARGET, SA = MD_GPU_TEX_SAMPLED, ST = MD_GPU_TEX_STORAGE;
    v->t.depth = make_target(s, MD_GPU_FORMAT_D32_FLOAT, RT | SA, w, h, "md_render.depth");
    if (!depth_only) {
        v->t.id     = make_target(s, MD_GPU_FORMAT_RG32_UINT,   RT | SA | ST, w, h, "md_render.id");
        v->t.color  = make_target(s, MD_GPU_FORMAT_RGBA8_UNORM, RT | SA | ST, w, h, "md_render.color");
        v->t.normal = make_target(s, MD_GPU_FORMAT_RG16_FLOAT,  RT | SA | ST, w, h, "md_render.normal");
        v->t.motion = make_target(s, MD_GPU_FORMAT_RG16_FLOAT,  RT | SA | ST, w, h, "md_render.motion");
        v->t.mask   = make_target(s, MD_GPU_FORMAT_RGBA8_UNORM, RT | SA | ST, w, h, "md_render.mask");
    }
    if (!v->t.depth || (!depth_only && (!v->t.id || !v->t.color || !v->t.normal || !v->t.motion || !v->t.mask))) {
        MD_LOG_ERROR("md_render: target creation failed: %s", md_gpu_last_error());
        destroy_targets(v);
        return false;
    }
    v->width  = w;
    v->height = h;
    v->depth_only = depth_only;
    return true;
}

/* ---- Frame comparison ------------------------------------------------------- */

/* The part of a batch that rasterisation depends on, with padding and the
   transform pointer zeroed so that memcmp compares meaning. */
static uint32_t instance_count(const md_render_batch_t* b);
static uint32_t mol_count(const md_render_batch_t* b);
static uint32_t copy_n(const md_render_batch_t* b);

/* Coordinate sets: how many (1: none, the batch's own addresses) */
static uint32_t batch_sets(const md_render_batch_t* b) {
    return (b->coord_set_base && b->coord_set_count > 1) ? b->coord_set_count : 1u;
}

/* What the sets are, as a number: their bases and each instance's, 0 without. A word at a time (a batch of a template
   has an instance per molecule, and the frame's comparisons hash each several times) */
static MD_THREAD_LOCAL struct { const md_render_batch_t* b; uint32_t n; const uint64_t* h; } g_sets_hashed;   /* the frame drawn's */

static uint64_t sets_hash_of(const md_render_batch_t* b);

static uint64_t sets_hash(const md_render_batch_t* b) {
    if (g_sets_hashed.b && b >= g_sets_hashed.b && b < g_sets_hashed.b + g_sets_hashed.n) return g_sets_hashed.h[b - g_sets_hashed.b];
    return sets_hash_of(b);
}

static uint64_t sets_hash_of(const md_render_batch_t* b) {
    if (batch_sets(b) < 2) return 0;
    uint64_t h = 1469598103934665603ull;
    #define MIX(w) (h = (h ^ (uint64_t)(w)) * 0x9E3779B97F4A7C15ull, h ^= h >> 31)
    for (uint32_t i = 0; i < b->coord_set_count; ++i) MIX(b->coord_set_base[i]);
    if (b->coord_set) {
        const uint32_t n = mol_count(b);
        uint32_t i = 0;
        for (; i + 1 < n; i += 2) MIX((uint64_t)b->coord_set[i] | (uint64_t)b->coord_set[i + 1] << 32);
        if (i < n) MIX(b->coord_set[i]);
        MIX(n);
    }
    #undef MIX
    return h | 1;
}

static void canonical_geometry(md_render_batch_t* out, const md_render_batch_t* b) {
    memset(out, 0, sizeof(*out));
    out->key    = b->key;
    out->kind   = b->kind;
    out->count  = b->count;
    out->points.count           = b->points.count;
    out->points.position        = b->points.position;
    out->points.stride          = b->points.stride;
    out->points.velocity_stride = b->points.velocity_stride;
    out->points.velocity        = b->points.velocity;
    if (b->kind == MD_RENDER_SPHERES && b->style.spheres.radius_scale != 0.0f && b->points.radius) {   /* as fill_batch reads them */
        out->points.radius             = b->points.radius;
        out->points.radius_stride      = b->points.radius_stride;
        out->points.radius_by_attr     = b->points.radius_by_attr;
        out->points.radius_table       = b->points.radius_table;
        out->points.radius_table_count = b->points.radius_table ? b->points.radius_table_count : 0;
    }
    out->points.attr_count      = b->points.attr_count;
    out->points.attr_index      = b->points.attr_index;
    out->points.visible[0]      = b->points.visible[0];
    out->points.visible[1]      = b->points.visible[1];
    out->points.marks           = b->points.marks;      /* addresses: the mask pass draws from them */
    out->points.runs[0]         = b->points.runs[0];
    out->points.runs[1]         = b->points.runs[1];
    out->points.packed          = b->points.packed;
    out->index           = b->index;
    out->index_base      = b->kind == MD_RENDER_CAPSULES ? b->index_base : 0;
    out->runs            = b->kind == MD_RENDER_CAPSULES ? b->runs : (md_render_runs_t){0};
    out->index_map       = b->index_map;
    out->attr_offset     = b->attr_offset;
    /* the sets by their contents, not their (host) arrays: remember keeps this form */
    out->coord_set_count = b->coord_set_count;
    out->coord_set_bytes = b->coord_set_bytes ^ sets_hash(b);
    out->id              = b->id;
    out->id_visible[0]   = b->id_visible[0];
    out->id_visible[1]   = b->id_visible[1];
    out->cluster_offset  = b->cluster_offset;
    out->cluster_count   = b->cluster_offset ? b->cluster_count : 0;
    if (b->kind == MD_RENDER_SPHERES) {
        out->style.spheres.radius_scale = b->style.spheres.radius_scale;
        out->style.spheres.radius_add   = b->style.spheres.radius_add;
        out->style.spheres.spline_index = b->style.spheres.spline_index;
    } else if (b->kind == MD_RENDER_CAPSULES) {
        const md_render_capsule_style_t* c = &b->style.capsules;
        out->style.capsules.radius       = c->radius;
        out->style.capsules.radius_scale = c->radius_scale;
        out->style.capsules.dash_length  = c->dash_length;
        out->style.capsules.gap_length   = c->gap_length;
        out->style.capsules.dash_ends    = c->dash_ends;
        out->style.capsules.offset       = c->offset;
        out->style.capsules.side         = c->offset != 0.0f ? c->side : 0;
        out->style.capsules.trim         = c->offset != 0.0f ? c->trim : 0.0f;
        out->style.capsules.flat         = c->flat;
        out->style.capsules.tapered      = c->tapered;
        out->style.capsules.end_radius   = c->tapered ? c->end_radius : 0.0f;
        out->style.capsules.radius_px    = c->radius_px;
        out->style.capsules.cell         = c->cell;
        out->style.capsules.half         = c->cell ? c->half : 0;
    } else if (b->kind == MD_RENDER_SPLINES) {
        out->style.splines = b->style.splines;
    } else if (b->kind == MD_RENDER_POLYGONS) {
        out->style.polygons = b->style.polygons;
    } else if (b->kind == MD_RENDER_TRIANGLES) {
        out->style.triangles.normal        = b->style.triangles.normal;
        out->style.triangles.normal_stride = b->style.triangles.normal ? b->style.triangles.normal_stride : 0;
        out->style.triangles.normal_oct    = b->style.triangles.normal ? b->style.triangles.normal_oct : false;
        if (b->style.triangles.meshlets.data) out->style.triangles.meshlets = b->style.triangles.meshlets;    /* (no padding: memcmp'd) */
        out->style.triangles.lod           = b->style.triangles.lod;
        out->style.triangles.lod_px        = b->style.triangles.lod ? b->style.triangles.lod_px : 0.0f;
    }
    /* not the instances: the view keeps them apart from its copy of the
       batch (remember), and compare checks their count and transforms */
    if (b->fade.mode) out->fade = b->fade;
    /* opaque, transparent or not drawn: where its elements go (the amount
       and the group are appearance: canonical_color) */
    const float tr = b->color.transparency;
    out->color.transparency = tr > 0.0f ? (tr < 1.0f ? 1.0f : 2.0f) : 0.0f;
}

static void canonical_color(md_render_color_t* out, const md_render_batch_t* b) {
    memset(out, 0, sizeof(*out));
    out->mode          = b->color.mode;
    out->uniform       = b->color.uniform;
    out->palette       = b->color.palette;
    out->palette_count = b->color.palette_count;
    out->sharpness     = b->color.sharpness;
    memcpy(out->tint, b->color.tint, sizeof(out->tint));
    out->desaturate    = b->color.desaturate;
    out->desaturate_unmarked = b->color.desaturate_unmarked;
    out->transparency  = b->color.transparency;
    out->group         = b->color.transparency > 0.0f ? b->color.group : 0;
    out->unlit         = b->color.unlit;
    if (b->color.mode == MD_RENDER_COLOR_VALUES) {     /* field by field: compared as bytes, no padding of the caller's */
        const md_render_values_t* vl = &b->color.values;
        md_render_values_t*       vo = &out->values;
        vo->value     = vl->value;
        vo->stride    = vl->stride;
        vo->map       = vl->map;
        vo->map_count = vl->map_count;
        vo->range[0]  = vl->range[0];
        vo->range[1]  = vl->range[1];
        vo->isoline_count = MD_MIN(vl->isoline_count, (uint32_t)MD_RENDER_MAX_ISOLINES);
        for (uint32_t k = 0; k < vo->isoline_count; ++k) vo->isoline_values[k] = vl->isoline_values[k];
        vo->isoline_hover = vl->isoline_hover;
        vo->isoline_hover_value = vl->isoline_hover ? vl->isoline_hover_value : 0.0f;
        vo->isoline_width = vl->isoline_width;
    }
}

/* The kinds md_render culls and rasterises; and which hardware raster draws
   them: 0 spheres (quads), 1 capsules (boxes), 2 spline parts and 3
   polygons (boxes, their own stages, in the heavy twins: md_render.slang,
   kind_taken), 4 triangles (themselves; culled and resolved with spheres
   and capsules) */
#define HW_KINDS 5
static bool culled_kind(md_render_kind_t k) {
    return k == MD_RENDER_SPHERES || k == MD_RENDER_CAPSULES || k == MD_RENDER_POLYGONS || k == MD_RENDER_SPLINES || k == MD_RENDER_TRIANGLES;
}
static uint32_t hw_kind(md_render_kind_t k) {
    return k == MD_RENDER_SPHERES ? 0u : k == MD_RENDER_SPLINES ? 2u : k == MD_RENDER_POLYGONS ? 3u : k == MD_RENDER_TRIANGLES ? 4u : 1u;
}

static bool validate(const md_render_frame_t* f) {
    if (f->width == 0 || f->height == 0) {
        MD_LOG_ERROR("md_render: frame of zero size");
        return false;
    }
    if (f->batch_count > MAX_BATCHES) {
        MD_LOG_ERROR("md_render: %u batches; at most %u per frame", f->batch_count, MAX_BATCHES);
        return false;
    }
    if (f->batch_count && !f->batches) {
        MD_LOG_ERROR("md_render: batch_count without batches");
        return false;
    }
    if (f->layers > 8) {
        MD_LOG_ERROR("md_render: %u transparent layers; at most 8", f->layers);
        return false;
    }
    if (f->jitter == MD_RENDER_JITTER_GIVEN && !(isfinite(f->jitter_offset[0]) && isfinite(f->jitter_offset[1]))) {
        MD_LOG_ERROR("md_render: a given jitter offset is not finite");
        return false;
    }
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        const md_render_batch_t* b = &f->batches[i];
        const md_render_paged_t* pa[7] = { &b->points.visible[0], &b->points.visible[1], &b->points.marks, &b->id_visible[0], &b->id_visible[1],
                                           &b->points.color, &b->points.palette_index };
        for (int k = 0; k < 7; ++k) {
            if (!pa[k]->data || !pa[k]->pages) continue;
            if (pa[k]->page_shift < 5 || pa[k]->page_shift > 24) {
                MD_LOG_ERROR("md_render: batch %u: an array in pages of 1 << %u; 5 to 24", i, pa[k]->page_shift);
                return false;
            }
        }
    }
    uint64_t total = 0;
    for (uint32_t i = 0; i < f->batch_count; ++i) total += culled_kind(f->batches[i].kind)
        ? (uint64_t)f->batches[i].count * (uint64_t)mol_count(&f->batches[i]) * (copy_n(&f->batches[i]) ? copy_n(&f->batches[i]) : 1u) : 0u;
    if (total >= (1ull << 31)) {
        MD_LOG_ERROR("md_render: %llu elements times instances in a frame; at most 2^31", (unsigned long long)total);
        return false;
    }
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        const md_render_batch_t* b = &f->batches[i];
        if (b->key == 0) {
            MD_LOG_ERROR("md_render: batch %u has key 0", i);
            return false;
        }
        for (uint32_t j = 0; j < i; ++j) {
            if (f->batches[j].key == b->key) {
                MD_LOG_ERROR("md_render: batches %u and %u share the key %llu", j, i, (unsigned long long)b->key);
                return false;
            }
        }
        if (b->fade.mode) {
            const float* bands[2] = { b->fade.in, b->fade.out };
            for (int k = 0; k < 2; ++k) {
                const float* r = bands[k];
                if (r[0] == 0.0f && r[1] == 0.0f) continue;
                if (!(r[0] > r[1] && r[1] > 0.0f)) {
                    MD_LOG_ERROR("md_render: batch %u: a fade band is {start, end} with start > end > 0 (got {%g, %g})", i, r[0], r[1]);
                    return false;
                }
            }
            if (b->fade.in[0] > 0.0f && b->fade.out[0] > 0.0f && b->fade.in[1] < b->fade.out[0]) {
                MD_LOG_ERROR("md_render: batch %u: its fade's `in` band must end where `out` begins or nearer", i);
                return false;
            }
            if (b->fade.key && b->kind != MD_RENDER_SPHERES && b->kind != MD_RENDER_CAPSULES) {
                MD_LOG_ERROR("md_render: batch %u: a fade's key is for spheres and capsules", i);
                return false;
            }
        }
        if (!(b->color.transparency >= 0.0f) || !isfinite(b->color.transparency)) {
            MD_LOG_ERROR("md_render: batch %u: a transparency is finite and not negative (got %g)", i, b->color.transparency);
            return false;
        }
        if (b->color.transparency > 0.0f && b->color.transparency < 1.0f &&
            b->kind != MD_RENDER_SPHERES && b->kind != MD_RENDER_CAPSULES && b->kind != MD_RENDER_TRIANGLES && b->kind != MD_RENDER_EXTERNAL) {
            MD_LOG_ERROR("md_render: batch %u: transparency is for spheres, capsules and triangles (not yet splines and polygons)", i);
            return false;
        }
        for (int k = 0; k < 2; ++k) {
            const md_render_point_runs_t* pr = &b->points.runs[k];
            const md_render_point_runs_t* p0 = &b->points.runs[0];
            if (pr->count && (!pr->record || !pr->start || !pr->hint || !pr->templates || !pr->attrs || pr->first + (uint64_t)pr->points > b->points.count ||
                              (k == 1 && p0->count && pr->first < p0->first + p0->points))) {
                MD_LOG_ERROR("md_render: batch %u: point runs need their records, starts, hints, templates and attributes, over points of the batch, the second set's after the first's", i);
                return false;
            }
        }
        switch (b->kind) {
        case MD_RENDER_SPHERES:
            break;
        case MD_RENDER_CAPSULES: {
            const md_render_capsule_style_t* cs = &b->style.capsules;
            if (b->index_base && !b->index) {
                MD_LOG_ERROR("md_render: batch %u: a compact index (index_base) is of an index", i);
                return false;
            }
            const md_render_runs_t* rn = &b->runs;
            if (rn->count && (rn->first > b->count || !rn->record || !rn->start || !rn->hint || !rn->templates || !rn->pairs)) {
                MD_LOG_ERROR("md_render: batch %u: runs need their records, starts, hints, templates and pairs, from an element of the batch", i);
                return false;
            }
            if (rn->count && rn->first > 0 && !b->index) {
                MD_LOG_ERROR("md_render: batch %u: the elements before the runs are of an index", i);
                return false;
            }
            if (cs->cell && (cs->half > 1 || cs->flat || cs->tapered || cs->radius_px > 0.0f)) {
                MD_LOG_ERROR("md_render: batch %u: periodic capsules are not shaped, and their half is 0 or 1 (got %u)", i, cs->half);
                return false;
            }
            break;
        }
        case MD_RENDER_SPLINES:
            if (b->count && !b->index) {
                MD_LOG_ERROR("md_render: batch %u: splines need an index (control points and their flags)", i);
                return false;
            }
            if (b->index_map || b->id_visible[0].data || b->id_visible[1].data) {
                MD_LOG_ERROR("md_render: batch %u: splines take no index map and no visibility by id", i);
                return false;
            }
            break;
        case MD_RENDER_POLYGONS:
            if (b->style.polygons.corners < 3 || b->style.polygons.corners > 8) {
                MD_LOG_ERROR("md_render: batch %u: polygons have 3 to 8 corners (got %u)", i, b->style.polygons.corners);
                return false;
            }
            if (!(b->style.polygons.inset >= 0.0f) || !isfinite(b->style.polygons.inset) || b->style.polygons.dashes > 16) {
                MD_LOG_ERROR("md_render: batch %u: a circle's inset is finite and not negative, its dashes 16 at most", i);
                return false;
            }
            break;
        case MD_RENDER_TRIANGLES:
            if (b->fade.mode) {
                MD_LOG_ERROR("md_render: batch %u: triangles do not fade", i);
                return false;
            }
            if (b->style.triangles.normal && (b->style.triangles.normal_stride & 3u)) {
                MD_LOG_ERROR("md_render: batch %u: a normal stride is a multiple of 4 (got %u)", i, b->style.triangles.normal_stride);
                return false;
            }
            if (b->style.triangles.normal_oct && !b->style.triangles.normal) {
                MD_LOG_ERROR("md_render: batch %u: normal_oct without normals", i);
                return false;
            }
            if (b->style.triangles.lod && (!b->cluster_offset || !b->cluster_count || !(b->style.triangles.lod_px >= 0.0f) || !isfinite(b->style.triangles.lod_px))) {
                MD_LOG_ERROR("md_render: batch %u: levels of detail need their clusters (md_mesh_lod_build's) and a finite lod_px not negative", i);
                return false;
            }
            if (b->style.triangles.meshlets.data) {
                const md_render_meshlets_t* ms = &b->style.triangles.meshlets;
                if (b->index || b->index_map || b->id || b->id_visible[0].data || b->id_visible[1].data || b->runs.count || b->cluster_offset ||
                    b->style.triangles.lod || batch_sets(b) > 1 || ms->meshlet_count == 0 || b->count != 64u * ms->meshlet_count ||
                    (ms->data & 15u) || (ms->tri_offset & 15u) || (ms->ref_offset & 15u) || (ms->pos_offset & 15u) || !(ms->step > 0.0f)) {
                    MD_LOG_ERROR("md_render: batch %u: meshlets (md_render_meshlets_build's, 16-byte aligned) take a count of 64 per meshlet, "
                                 "and no index, index map, ids, id visibility, runs, cluster offsets, levels of detail or coordinate sets", i);
                    return false;
                }
            }
            if (b->color.mode == MD_RENDER_COLOR_VALUES) {
                const md_render_values_t* vl = &b->color.values;
                if (!vl->value || !vl->map || vl->map_count < 2 || (vl->stride & 3u) || vl->isoline_count > MD_RENDER_MAX_ISOLINES ||
                    !isfinite(vl->range[0]) || !isfinite(vl->range[1]) || !(vl->isoline_width >= 0.0f) || !isfinite(vl->isoline_width)) {
                    MD_LOG_ERROR("md_render: batch %u: values need their values (a stride a multiple of 4) and a map of 2 entries or more, a finite range, "
                                 "at most %d isolines and a finite width not negative", i, MD_RENDER_MAX_ISOLINES);
                    return false;
                }
            }
            break;
        case MD_RENDER_EXTERNAL:
            continue;
        default:
            MD_LOG_ERROR("md_render: batch %u: invalid kind %d", i, (int)b->kind);
            return false;
        }
        if (b->count == 0) continue;
        if (!b->points.position && !(b->kind == MD_RENDER_TRIANGLES && b->style.triangles.meshlets.data)) {
            MD_LOG_ERROR("md_render: batch %u has no positions", i);
            return false;
        }
        if (b->cluster_offset && b->cluster_count == 0) {
            MD_LOG_ERROR("md_render: batch %u has cluster offsets but no cluster count", i);
            return false;
        }
        if ((b->points.stride & 3u) || (b->points.velocity_stride & 3u)) {
            MD_LOG_ERROR("md_render: batch %u: strides must be multiples of 4", i);
            return false;
        }
        if (b->kind == MD_RENDER_CAPSULES) {
            const md_render_capsule_style_t* c = &b->style.capsules;
            if (!isfinite(c->offset) || !(c->trim >= 0.0f) || !(c->trim <= 1.0f)) {
                MD_LOG_ERROR("md_render: batch %u: the offset is finite, the trim in [0, 1]", i);
                return false;
            }
            if (c->dash_length < 0.0f || c->gap_length < 0.0f) {
                MD_LOG_ERROR("md_render: batch %u: dash and gap lengths are not negative", i);
                return false;
            }
            const bool shaped = c->flat || c->tapered || c->radius_px != 0.0f;
            if (shaped && (c->dash_length > 0.0f || c->offset != 0.0f)) {
                MD_LOG_ERROR("md_render: batch %u: shaped capsules (flat, tapered, radius_px) are neither dashed nor displaced", i);
                return false;
            }
            if (!(c->radius_px >= 0.0f && isfinite(c->radius_px)) || (c->tapered && !(c->end_radius >= 0.0f && isfinite(c->end_radius)))) {
                MD_LOG_ERROR("md_render: batch %u: radius_px and end_radius are finite and >= 0", i);
                return false;
            }
            if (c->tapered && c->radius_px != 0.0f) {
                MD_LOG_ERROR("md_render: batch %u: a capsule's radius in pixels is not tapered", i);
                return false;
            }
        }
        const uint64_t inst = (uint64_t)mol_count(b) * (copy_n(b) ? copy_n(b) : 1u);
        if (inst > (1ull << 31)) {
            MD_LOG_ERROR("md_render: batch %u: %llu instances (transforms times copies); at most 2^31", i, (unsigned long long)inst);
            return false;
        }
        if (inst * (uint64_t)b->count >= (1ull << 50)) {
            MD_LOG_ERROR("md_render: batch %u: more than 2^50 elements times instances", i);
            return false;
        }
    }
    return true;
}

/* Instances per copy (its transforms; 1 without) */
static uint32_t mol_count(const md_render_batch_t* b) {
    return ((b->transform || b->transform_gpu) && b->transform_count) ? b->transform_count : 1u;
}

/* The instances' transforms md_render keeps on the host: none of transforms on the device (transform_gpu) */
static uint32_t kept_mols(const md_render_batch_t* b) {
    return b->transform_gpu && !b->transform ? 0u : mol_count(b);
}

/* Copies (0: none) */
static uint32_t copy_n(const md_render_batch_t* b) {
    return (b->copy && b->copy_count) ? b->copy_count : 0u;
}

/* Copies that need the product with the instances' transforms: a batch without transforms of its own, attribute
   offsets or coordinate sets has its copies for transforms (the identity before them, write_xforms, skipped) */
static bool copies_composed(const md_render_batch_t* b) {
    return copy_n(b) && (((b->transform || b->transform_gpu) && b->transform_count) || b->attr_offset || (b->coord_set_base && b->coord_set_count > 1));
}

/* Instances in groups of INST_GROUP, each culled whole before its instances as a copy is (COPY_GROUPS): a batch of
   many instances and no copies (a template's molecules), its instances in an order near in space (each group's
   bound small) */
#define INST_GROUP 64u
#define FIELD_BW (1024u + 32u)     /* PROTOTYPE: a field brick's words (md_render.slang's FIELD_BW) */
static bool inst_grouped(const md_render_batch_t* b) {
    return !copy_n(b) && mol_count(b) >= 2u * INST_GROUP;
}
static uint32_t inst_groups(const md_render_batch_t* b) {
    return (mol_count(b) + INST_GROUP - 1u) / INST_GROUP;
}
/* An aggregating batch's words (md_render.slang's agg_*, G groups): per group its centre and bound, shape (float4
   each), colour; then a bit per group */
static size_t agg_bits_w(uint32_t G)    { return (9u * (size_t)G + 3u) & ~(size_t)3u; }
/* (and the groups' hierarchy, md_render.slang's agg_node: levels of 8, 64, 512 groups a node, 24 words a node) */
static size_t agg_words(uint32_t G) {
    size_t w = (agg_bits_w(G) + ((size_t)G + 31u) / 32u + 3u) & ~(size_t)3u;
    for (uint32_t l = 1; l <= 3; ++l) w += 24u * (((size_t)G + (1u << (3u * l)) - 1u) >> (3u * l));
    return w;
}
/* Its groups are 64 consecutive instances in the order of the cells of a grid over them (inst_grid): 8^bits cells,
   at most its instances (about one each at their mean density over the bounds; a membrane's sheet fills a few) */
static uint32_t inst_grid_bits(const md_render_batch_t* b) {
    uint32_t k = 1;
    while (k < 7u && (1ull << (3u * (k + 1u))) <= (uint64_t)mol_count(b)) ++k;
    return k;
}

/* How a batch's instances are culled whole before themselves (cull_copies): md_render.slang's COPY_* */
enum { COPY_NONE = 0, COPY_COPIES = 1, COPY_TRANSFORMS = 2, COPY_GROUPS = 3 };
typedef struct copy_layout_t {
    uint32_t mode;
    uint32_t items;        /* its copies, its groups, or 1 */
    uint32_t per;          /* the instances (molecules) of an item */
    uint32_t mol_work;     /* its instances' work, a multiple of 64 */
    uint32_t ig_bits;      /* the groups' instance grid: 2^(3 bits) cells (inst_grid_bits), 0 without */
} copy_layout_t;
static copy_layout_t copy_layout(const md_render_batch_t* b) {
    copy_layout_t L;
    const bool grp = inst_grouped(b);
    L.mode     = grp ? COPY_GROUPS : !copy_n(b) ? COPY_NONE : copies_composed(b) ? COPY_COPIES : COPY_TRANSFORMS;
    L.items    = grp ? inst_groups(b) : copy_n(b) ? copy_n(b) : 1u;
    L.per      = grp ? INST_GROUP : instance_count(b) / L.items;
    L.mol_work = ((grp ? instance_count(b) : L.per) + 63u) & ~63u;
    L.ig_bits  = grp ? inst_grid_bits(b) : 0u;
    return L;
}

/* Instances in all: per copy times copies */
static uint32_t instance_count(const md_render_batch_t* b) {
    const uint32_t c = copy_n(b);
    return mol_count(b) * (c ? c : 1u);
}

/* The transforms a batch keeps: its instances', then its copies' (float[16] each) */
static uint32_t xform_mats(const md_render_batch_t* b) {
    return kept_mols(b) + copy_n(b);
}

/* Work items of the cull: elements times instances, for the kinds that are culled */
static uint64_t batch_work(const md_render_batch_t* b) {
    if (!culled_kind(b->kind)) return 0;
    return (uint64_t)b->count * instance_count(b);
}

/* A batch drawn into the K-buffer (TRANSPARENCY) */
static bool transparent(const md_render_batch_t* b) {
    return b->color.transparency > 0.0f && b->color.transparency < 1.0f && batch_work(b) &&
           (b->kind == MD_RENDER_SPHERES || b->kind == MD_RENDER_CAPSULES || b->kind == MD_RENDER_TRIANGLES);
}

/* Whether the heavy twins run: a batch of spline parts or polygons to draw */
static bool frame_has_heavy(const md_render_frame_t* f) {
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        const md_render_kind_t k = f->batches[i].kind;
        if ((k == MD_RENDER_SPLINES || k == MD_RENDER_POLYGONS) && batch_work(&f->batches[i])) return true;
    }
    return false;
}

/* Clusters of a batch: given, or runs of 64 consecutive elements */
static uint32_t batch_clusters(const md_render_batch_t* b) {
    if (!culled_kind(b->kind)) return 0;
    if (b->cluster_offset && b->cluster_count) return b->cluster_count;
    /* a tube's stand-in spheres (spline_index) in runs of 8 along their splines: a template's few a tiny block each
       (raster_clusters_tiny), not one of 64 lanes; md_render.slang's implicit_cluster */
    const uint32_t ic = b->kind == MD_RENDER_SPHERES && b->style.spheres.spline_index && b->index ? 8u : IMPLICIT_CLUSTER;
    return (b->count + ic - 1) / ic;
}

/* Two batches whose cluster bounds are the same refit: the same points,
   index, clusters, visibility, state and style; not the same key, ids (unless
   they are what is visible), velocities, colours or instances */
static void bounds_canonical(md_render_batch_t* x, const md_render_batch_t* a) {
    canonical_geometry(x, a);
    x->key = 0;
    if (!x->id_visible[0].data && !x->id_visible[1].data) x->id = 0;
    x->points.velocity = 0;
    x->color.transparency = 0.0f;                           /* nor on where the elements go */
    x->points.velocity_stride = 0;
    memset(&x->fade, 0, sizeof(x->fade));                   /* the bounds do not depend on it */
}

/* Each batch's first batch of the frame with the same cluster bounds (bounds_canonical equal), itself for the first,
   by a hash of the canonical form: frames of many batches (one per template and part) without comparing each pair */
static bool bounds_owners(md_allocator_i* a, uint32_t* owner, const md_render_frame_t* f) {
    const uint32_t n = f->batch_count;
    uint32_t cap = 16;
    while (cap < 2u * n) cap <<= 1;
    md_render_batch_t* canon = md_alloc(a, (size_t)(n ? n : 1) * sizeof(md_render_batch_t));
    uint32_t* slot = md_alloc(a, cap * sizeof(uint32_t));
    uint64_t* hash = md_alloc(a, (size_t)(n ? n : 1) * sizeof(uint64_t));
    const bool ok = canon && slot && hash;
    for (uint32_t k = 0; ok && k < cap; ++k) slot[k] = UINT32_MAX;
    for (uint32_t i = 0; ok && i < n; ++i) {
        owner[i] = i;
        if (!batch_clusters(&f->batches[i])) continue;
        bounds_canonical(&canon[i], &f->batches[i]);
        const uint8_t* p = (const uint8_t*)&canon[i];
        uint64_t h = 1469598103934665603ull;
        for (size_t k = 0; k < sizeof(md_render_batch_t); ++k) h = (h ^ p[k]) * 1099511628211ull;
        hash[i] = h;
        uint32_t k = (uint32_t)(h ^ (h >> 32)) & (cap - 1);
        for (;;) {
            const uint32_t j = slot[k];
            if (j == UINT32_MAX) { slot[k] = i; break; }
            if (hash[j] == h && memcmp(&canon[j], &canon[i], sizeof(md_render_batch_t)) == 0) { owner[i] = j; break; }
            k = (k + 1) & (cap - 1);
        }
    }
    if (canon) md_free(a, canon, (size_t)(n ? n : 1) * sizeof(md_render_batch_t));
    if (slot)  md_free(a, slot, cap * sizeof(uint32_t));
    if (hash)  md_free(a, hash, (size_t)(n ? n : 1) * sizeof(uint64_t));
    return ok;
}

static bool ensure_batch_cap(md_render_view_t v, uint32_t n) {
    md_allocator_i* a = v->r->alloc;
    if (n <= v->batch_cap && v->batches) return true;
    uint32_t cap = n < 16 ? 16 : n;
    v->batches      = md_realloc(a, v->batches,      v->batch_cap * sizeof(md_render_batch_t), cap * sizeof(md_render_batch_t));
    v->table        = md_realloc(a, v->table,        v->batch_cap * sizeof(gpu_batch_t),       cap * sizeof(gpu_batch_t));
    v->xform_offset = md_realloc(a, v->xform_offset, (v->batch_cap ? v->batch_cap + 1 : 0) * sizeof(uint32_t), (cap + 1) * sizeof(uint32_t));
    v->xform_n      = md_realloc(a, v->xform_n,      v->batch_cap * sizeof(uint32_t), cap * sizeof(uint32_t));
    v->xform_owner  = md_realloc(a, v->xform_owner,  v->batch_cap * sizeof(uint32_t), cap * sizeof(uint32_t));
    if (!v->batches || !v->table || !v->xform_offset || !v->xform_n || !v->xform_owner) return false;
    if (v->batch_cap == 0) v->xform_offset[0] = 0;
    v->batch_cap = cap;
    return true;
}

static const float* batch_transforms(const md_render_batch_t* b) {
    return (b->transform && b->transform_count) ? b->transform : IDENTITY;
}

/* A batch's transforms as kept (xform_mats): its instances', then its copies' */
static void write_xforms(float* dst, const md_render_batch_t* b) {
    const uint32_t m = kept_mols(b), c = copy_n(b);
    memcpy(dst, batch_transforms(b), (size_t)m * 16 * sizeof(float));
    if (c) memcpy(dst + 16u * m, b->copy, (size_t)c * 16 * sizeof(float));
}

static bool xforms_equal(const float* kept, const md_render_batch_t* b) {
    const uint32_t m = kept_mols(b), c = copy_n(b);
    return memcmp(kept, batch_transforms(b), (size_t)m * 16 * sizeof(float)) == 0 &&
           (!c || memcmp(kept + 16u * m, b->copy, (size_t)c * 16 * sizeof(float)) == 0);
}

/* Batches given the same transforms (the same array, as many) and, with
   `prev`, the same previous ones share one copy of them: owner[i] the first
   batch of the frame with batch i's, i itself for the first. A batch per
   template of instanced molecules, each part of each drawn with its
   template's transforms, copies them once. */
static bool share_transforms(md_allocator_i* a, uint32_t* owner, const md_render_frame_t* f, const float* const* prev) {
    const uint32_t n = f->batch_count;
    uint32_t cap = 16;
    while (cap < 2u * n) cap <<= 1;
    uint32_t* slot = md_alloc(a, cap * sizeof(uint32_t));
    if (!slot) return false;
    for (uint32_t k = 0; k < cap; ++k) slot[k] = UINT32_MAX;
    for (uint32_t i = 0; i < n; ++i) {
        const md_render_batch_t* b = &f->batches[i];
        const float* t = batch_transforms(b);
        const float* cp = copy_n(b) ? b->copy : NULL;
        const uint32_t c = mol_count(b), cc = copy_n(b);
        const float* p = prev ? prev[i] : NULL;
        uint64_t h = ((uint64_t)(uintptr_t)t * 0x9E3779B97F4A7C15ull) ^ ((uint64_t)(uintptr_t)p * 0xC2B2AE3D27D4EB4Full) ^ c ^ (b->transform_gpu * 0x27D4EB2F165667C5ull) ^
                     ((uint64_t)(uintptr_t)cp * 0x165667B19E3779F9ull) ^ ((uint64_t)cc << 32);
        h ^= h >> 29;
        uint32_t k = (uint32_t)h & (cap - 1);
        owner[i] = i;
        for (;;) {
            const uint32_t j = slot[k];
            if (j == UINT32_MAX) { slot[k] = i; break; }
            const md_render_batch_t* bj = &f->batches[j];
            if (batch_transforms(bj) == t && mol_count(bj) == c && kept_mols(bj) == kept_mols(b) && bj->transform_gpu == b->transform_gpu &&
                copy_n(bj) == cc && (!cc || bj->copy == cp) && (!prev || prev[j] == p)) { owner[i] = j; break; }
            k = (k + 1) & (cap - 1);
        }
    }
    md_free(a, slot, cap * sizeof(uint32_t));
    return true;
}

static bool remember(md_render_view_t v, const md_render_frame_t* f) {
    md_allocator_i* a = v->r->alloc;
    if (!ensure_batch_cap(v, f->batch_count)) return false;
    uint32_t* owner = v->xform_owner;
    if (!share_transforms(a, owner, f, NULL)) return false;
    uint32_t floats = 0;
    for (uint32_t i = 0; i < f->batch_count; ++i) if (owner[i] == i) floats += 16u * xform_mats(&f->batches[i]);
    if (floats > v->xform_cap) {
        v->xforms = md_realloc(a, v->xforms, v->xform_cap * sizeof(float), floats * sizeof(float));
        if (!v->xforms) return false;
        v->xform_cap = floats;
    }
    uint32_t o = 0;
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        const md_render_batch_t* b = &f->batches[i];
        v->batches[i] = *b;
        v->batches[i].transform = NULL;
        v->batches[i].copy = NULL;
        v->batches[i].copy_count = copy_n(b);
        v->batches[i].coord_set_bytes = b->coord_set_bytes ^ sets_hash(b);     /* the form canonical_geometry takes */
        v->batches[i].coord_set = NULL;
        v->batches[i].coord_set_base = NULL;
        const uint32_t n = xform_mats(b);
        v->xform_n[i] = n;
        if (owner[i] != i) { v->xform_offset[i] = v->xform_offset[owner[i]]; continue; }
        v->xform_offset[i] = o;
        write_xforms(v->xforms + o, b);
        o += 16u * n;
    }
    v->last = *f;
    v->last.batches = NULL;
    return true;
}

/* Whether every batch's instance transforms are the last raster's (its copies' aside): what bound_copies' bounds
   depend on with the geometry */
static bool instance_xforms_unchanged(const md_render_view_t v, const md_render_frame_t* f) {
    if (!v->has_raster || f->batch_count != v->last.batch_count) return false;
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        const md_render_batch_t* b = &f->batches[i];
        if (xform_mats(b) != v->xform_n[i] || copy_n(b) != v->batches[i].copy_count) return false;
        const uint32_t m = kept_mols(b);
        if (m && memcmp(v->xforms + v->xform_offset[i], batch_transforms(b), (size_t)m * 16 * sizeof(float)) != 0) return false;
    }
    return true;
}

typedef enum change_t { CHANGE_NONE = 0, CHANGE_STATE, CHANGE_APPEARANCE, CHANGE_RASTER } change_t;

/* What a raster draws is the last raster's, but for the jitter: the same size,
   camera, batches (but for their colours), instance transforms and debug
   options, and no geometry announced */
static bool raster_unchanged(const md_render_view_t v, const md_render_frame_t* f) {
    if (!v->has_raster) return false;
    const md_render_frame_t* l = &v->last;
    if (f->width != l->width || f->height != l->height) return false;
    if (memcmp(&f->camera, &l->camera, sizeof(f->camera)) != 0) return false;
    if (f->batch_count != l->batch_count) return false;
    if (f->content[MD_RENDER_CONTENT_GEOMETRY] != l->content[MD_RENDER_CONTENT_GEOMETRY]) return false;
    if (v->dbg_changed) return false;
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        md_render_batch_t x, y;
        canonical_geometry(&x, &f->batches[i]);
        canonical_geometry(&y, &v->batches[i]);
        if (memcmp(&x, &y, sizeof(x)) != 0) return false;
        if (xform_mats(&f->batches[i]) != v->xform_n[i] || copy_n(&f->batches[i]) != v->batches[i].copy_count) return false;
    }
    /* each distinct array once, against what its first batch kept (that a batch
       shares it now and its copy was another's last time: equal or not, its own
       copy is compared) */
    uint32_t* owner = v->xform_owner;
    if (!share_transforms(v->r->alloc, owner, f, NULL)) return false;
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        const uint32_t j = owner[i];
        if (j != i && v->xform_offset[i] == v->xform_offset[j]) continue;
        if (!xforms_equal(v->xforms + v->xform_offset[i], &f->batches[i])) return false;
    }
    return true;
}

static change_t compare(const md_render_view_t v, const md_render_frame_t* f) {
    if (!raster_unchanged(v, f)) return CHANGE_RASTER;
    const md_render_frame_t* l = &v->last;
    if (f->jitter == MD_RENDER_JITTER_GIVEN &&
        (l->jitter != MD_RENDER_JITTER_GIVEN || memcmp(f->jitter_offset, l->jitter_offset, sizeof(f->jitter_offset)) != 0)) return CHANGE_RASTER;
    change_t c = CHANGE_NONE;
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        md_render_color_t cx, cy;
        canonical_color(&cx, &f->batches[i]);
        canonical_color(&cy, &v->batches[i]);
        if (memcmp(&cx, &cy, sizeof(cx)) != 0) c = CHANGE_APPEARANCE;
    }
    if (f->content[MD_RENDER_CONTENT_APPEARANCE] != l->content[MD_RENDER_CONTENT_APPEARANCE]) c = CHANGE_APPEARANCE;
    if (c == CHANGE_NONE && f->content[MD_RENDER_CONTENT_STATE] != l->content[MD_RENDER_CONTENT_STATE]) {
        c = CHANGE_STATE;
        /* the colours of a batch that dims the elements without state 0 follow the marks */
        for (uint32_t i = 0; i < f->batch_count; ++i) {
            if (f->batches[i].color.desaturate_unmarked > 0.0f && f->batches[i].points.marks.data) { c = CHANGE_APPEARANCE; break; }
        }
    }
    return c;
}

/* The cluster bounds of the last raster hold for this frame: same batches
   (but for colours and instance transforms) and no geometry announced */
/* The geometry as it was but for the batches' coordinate sets: which set each instance reads, the sets' bases (the
   data at each address as it was, the content unchanged). The bounds are refitted (the sets' bounds), but nothing that
   depends on the elements alone is redone: the state lists (an entry per instance's cluster and block, whatever set it
   reads) and the joints, but for a periodic capsule batch's sets changed (which ends are joints: where its points are;
   *joints set). False when nothing changed. */
static bool geometry_sets_only(const md_render_view_t v, const md_render_frame_t* f, bool* joints) {
    *joints = false;
    if (!v->has_raster || !v->bounds_valid) return false;
    if (f->batch_count != v->last.batch_count) return false;
    if (f->content[MD_RENDER_CONTENT_GEOMETRY] != v->last.content[MD_RENDER_CONTENT_GEOMETRY]) return false;
    bool any = false;
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        md_render_batch_t x, y;
        canonical_geometry(&x, &f->batches[i]);
        canonical_geometry(&y, &v->batches[i]);
        memset(&x.fade, 0, sizeof(x.fade));
        memset(&y.fade, 0, sizeof(y.fade));
        if (x.coord_set_count != y.coord_set_count || x.coord_set_bytes != y.coord_set_bytes) {
            if (f->batches[i].kind == MD_RENDER_CAPSULES && (v->table[i].flags & F_PERIODIC)) *joints = true;
            any = true;
        }
        x.coord_set_count = y.coord_set_count = 0;
        x.coord_set_bytes = y.coord_set_bytes = 0;
        if (memcmp(&x, &y, sizeof(x)) != 0) return false;
    }
    return any;
}

static bool geometry_unchanged(const md_render_view_t v, const md_render_frame_t* f) {
    if (!v->has_raster || !v->bounds_valid) return false;
    if (f->batch_count != v->last.batch_count) return false;
    if (f->content[MD_RENDER_CONTENT_GEOMETRY] != v->last.content[MD_RENDER_CONTENT_GEOMETRY]) return false;
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        md_render_batch_t x, y;
        canonical_geometry(&x, &f->batches[i]);
        canonical_geometry(&y, &v->batches[i]);
        memset(&x.fade, 0, sizeof(x.fade));                     /* a raster, not a refit */
        memset(&y.fade, 0, sizeof(y.fade));
        if (memcmp(&x, &y, sizeof(x)) != 0) return false;
    }
    return true;
}

/* ---- GPU tables --------------------------------------------------------------- */

static md_gpu_addr_t align_addr(md_gpu_addr_t x) { return (x + 255u) & ~(md_gpu_addr_t)255u; }

static bool gpu_realloc(md_gpu_stream_t s, md_gpu_addr_t* addr, size_t* cap, size_t need) {
    if (*addr && *cap >= need) return true;
    if (*addr) md_gpu_free(s, *addr);
    size_t c = need < 4096 ? 4096 : need + need / 2;
    *addr = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, c).gpu;
    *cap  = *addr ? c : 0;
    return *addr != 0;
}

/* As gpu_realloc, to the byte: for the large buffers of a size that follows
   the target's (the K-buffer, the layers), which do not grow by steps */
static bool gpu_realloc_exact(md_gpu_stream_t s, md_gpu_addr_t* addr, size_t* cap, size_t need) {
    if (*addr && *cap == need) return true;
    if (*addr) md_gpu_free(s, *addr);
    *addr = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, need).gpu;
    *cap  = *addr ? need : 0;
    return *addr != 0;
}

/* No array the shaders read is null: an absent one points at a block of zeros,
   and the shaders gate its index by its flag to 0 (md_render.slang, gated).
   A load in a branch not taken then reads that block. lavapipe executes such
   loads, at the address of the group's first lane whatever its mask: the pick
   read attr_index[34] where there was none, at 0x88, and crashed. A driver
   that speculates loads out of branches would do the same. */
static void no_null(gpu_batch_t* g, md_gpu_addr_t zero) {
    md_gpu_addr_t* opt[] = { &g->position, &g->velocity, &g->radius, &g->attr_index, &g->color, &g->palette_index, &g->palette,
                             &g->visible0, &g->visible1, &g->marks, &g->index_map, &g->index, &g->id, &g->id_visible0, &g->id_visible1, &g->radius_scale,
                             &g->radius_table, &g->cluster_offset, &g->spl_axis, &g->spl_profile, &g->cap_side, &g->fade_key, &g->tri_normal,
                             &g->tri_value, &g->tri_vmap, &g->tri_lod,
                             &g->cap_cell, &g->index_base, &g->attr_offset, &g->coord_set, &g->set_delta,
                             &g->page_visible0, &g->page_visible1, &g->page_marks, &g->page_id_visible0, &g->page_id_visible1,
                             &g->page_color, &g->page_palette_index,
                             &g->run_record, &g->run_start, &g->run_hint, &g->run_templates, &g->run_pairs, &g->run_ids,
                             &g->pr[0].record, &g->pr[0].start, &g->pr[0].hint, &g->pr[0].templates, &g->pr[0].attrs, &g->pr[0].types,
                             &g->pr[1].record, &g->pr[1].start, &g->pr[1].hint, &g->pr[1].templates, &g->pr[1].attrs, &g->pr[1].types,
                             &g->pk_words, &g->pk_box, &g->pk_vbox, &g->msh, &g->msh_tri, &g->msh_ref, &g->msh_pos };
    for (size_t i = 0; i < sizeof(opt) / sizeof(opt[0]); ++i) if (!*opt[i]) *opt[i] = zero;
}

static void fill_batch(gpu_batch_t* g, const md_render_batch_t* b, uint32_t n_inst, md_gpu_addr_t xf, md_gpu_addr_t xf_prev) {
    memset(g, 0, sizeof(*g));
    const md_render_points_t* p = &b->points;
    g->kind           = (uint32_t)b->kind | (b->attr_offset ? KIND_ATTR_OFFSET : 0u) | (batch_sets(b) > 1 ? KIND_COORD_SETS : 0u);   /* the flags are all taken */
    g->count          = b->count;
    g->instance_count = n_inst;
    g->stride         = p->stride ? p->stride : 12u;
    g->vel_stride     = p->velocity_stride ? p->velocity_stride : 8u;
    g->rad_stride     = p->radius_stride ? p->radius_stride : 4u;     /* bit 16: uint16 at an odd half word; bit 17: per attribute */
    g->attr_count     = p->attr_count ? p->attr_count : p->count;
    g->color_mode     = (uint32_t)b->color.mode;
    g->position       = p->position;
    g->velocity       = p->velocity;
    /* Spheres read point radii, but not with a radius_scale of 0 (licorice:
       radius_add alone); so do dashed capsules, for the spheres at their
       ends, likewise */
    const bool radii  = p->radius && ((b->kind == MD_RENDER_SPHERES && b->style.spheres.radius_scale != 0.0f) ||
                                      (b->kind == MD_RENDER_CAPSULES && b->style.capsules.dash_length > 0.0f &&
                                       b->style.capsules.dash_ends.radius_scale != 0.0f));
    g->radius         = radii ? p->radius : 0;
    g->radius_table   = radii ? p->radius_table : 0;
    g->radius_table_count = g->radius_table ? (p->radius_table_count < 0x10000u ? p->radius_table_count : 0x10000u) : 0;
    if (g->rad_stride == 2u && (g->radius & 2u)) { g->radius -= 2u; g->rad_stride |= 1u << 16; }   /* the word it is in */
    if (p->radius_by_attr) g->rad_stride |= 1u << 17;
    g->attr_index     = p->attr_index;
    if (p->packed.words) {
        g->pk_words  = p->packed.words;
        g->pk_box    = p->packed.box;
        g->pk_base   = p->packed.base;
        g->pk_split0 = p->packed.split[0];
        g->pk_split1 = p->packed.split[1];
        g->pk_vbox   = p->velocity ? p->packed.vel_box : 0;
        g->pk_on     = g->pk_vbox ? 3u : 1u;      /* bit 1: the velocities packed too */
    }
    for (int k = 0; k < 2; ++k) {
        const md_render_point_runs_t* r = &p->runs[k];
        if (!r->count) continue;
        g->pr[k].first     = r->first;
        g->pr[k].count     = r->count;
        g->pr[k].record    = r->record;
        g->pr[k].start     = r->start;
        g->pr[k].hint      = r->hint;
        g->pr[k].templates = r->templates;
        g->pr[k].attrs     = r->attrs;
        g->pr[k].types     = r->types;
        g->pr[k].has_types = r->types && radii ? (r->types_radii ? 2u : g->radius_table ? 1u : 0u) : 0u;   /* 2: radii */
        g->pr[k].end       = r->first + r->points;
    }
    g->color          = p->color.data;
    g->palette_index  = p->palette_index.data;
    g->palette        = b->color.palette;
    g->visible0       = p->visible[0].data;
    g->visible1       = p->visible[1].data;
    g->marks          = p->marks.data;
    {   /* the arrays in pages: each's table and shift (KIND_ATTR_PAGES: any) */
        const md_render_paged_t* pa[7] = { &p->visible[0], &p->visible[1], &p->marks, &b->id_visible[0], &b->id_visible[1],
                                           &p->color, &p->palette_index };
        md_gpu_addr_t* pt[7] = { &g->page_visible0, &g->page_visible1, &g->page_marks, &g->page_id_visible0, &g->page_id_visible1,
                                 &g->page_color, &g->page_palette_index };
        for (int k = 0; k < 7; ++k) {
            if (!pa[k]->data || !pa[k]->pages || !pa[k]->page_shift) continue;
            *pt[k] = pa[k]->pages;
            if (k < 5) g->attr_pages  |= (pa[k]->page_shift & 31u) << (5 * k);
            else       g->attr_pages2 |= (pa[k]->page_shift & 31u) << (5 * (k - 5));
            if (k < 5) g->attr_pages2 |= (pa[k]->page_consts & 3u) << (10 + 2 * k);   /* the sets' and marks' constant slots */
        }
        if (g->attr_pages || g->attr_pages2) g->kind |= KIND_ATTR_PAGES;
    }
    g->index          = b->index;
    g->index_base     = b->kind == MD_RENDER_CAPSULES && b->index ? b->index_base : 0;
    g->index_map      = b->index_map;
    if (b->kind == MD_RENDER_CAPSULES && b->runs.count) {
        g->run_first     = b->runs.first;
        g->run_count     = b->runs.count;
        g->run_record    = b->runs.record;
        g->run_start     = b->runs.start;
        g->run_hint      = b->runs.hint;
        g->run_templates = b->runs.templates;
        g->run_pairs     = b->runs.pairs;
        g->run_ids       = b->runs.ids;
        g->run_has_ids   = b->runs.ids ? 1u : 0u;
    }
    g->attr_offset    = b->attr_offset;
    g->id             = b->id;
    g->id_visible0    = b->id_visible[0].data;
    g->id_visible1    = b->id_visible[1].data;
    g->transforms      = xf;
    g->transforms_prev = xf_prev;
    uint32_t f = 0;
    if (b->index)          f |= F_INDEX;
    if (b->index_map)      f |= F_INDEX_MAP;
    if (g->index_base)     f |= F_INDEX16;
    if (b->id_visible[0].data) f |= F_ID_VISIBLE0;
    if (b->id_visible[1].data) f |= F_ID_VISIBLE1;
    if (p->velocity)       f |= F_VELOCITY;
    if (g->radius)         f |= F_RADIUS;
    if (g->radius_table)   f |= F_RADIUS_TABLE;
    if (p->attr_index)     f |= F_ATTR_INDEX;
    if (p->visible[0].data) f |= F_VISIBLE0;
    if (p->visible[1].data) f |= F_VISIBLE1;
    if (p->marks.data)      f |= F_MARKS;
    if (b->id)             f |= F_ID;
    if (p->color.data)          f |= F_COLOR;
    if (p->palette_index.data)  f |= F_PALETTE_IDX;
    if (b->kind == MD_RENDER_SPHERES) {
        g->s0 = b->style.spheres.radius_scale;
        g->s1 = b->style.spheres.radius_add;
        if (b->style.spheres.spline_index && b->index) f |= F_SPL_INDEX;
        if (p->point_color && b->color.mode == MD_RENDER_COLOR_POINTS) {   /* in the capsules' side's place (F_PT_COLOR) */
            g->cap_side = p->point_color;
            f |= F_SIDE;
        }
    } else if (b->kind == MD_RENDER_CAPSULES) {
        g->s0 = b->style.capsules.radius;
        g->radius_scale = b->style.capsules.radius_scale;
        if (b->style.capsules.radius_scale) f |= F_RADIUS_SCALE;
        if (b->style.capsules.dash_length > 0.0f) {
            f |= F_DASHED;
            g->dash      = b->style.capsules.dash_length;
            g->gap       = b->style.capsules.gap_length;
            g->end_scale = b->style.capsules.dash_ends.radius_scale;
            g->end_add   = b->style.capsules.dash_ends.radius_add;
        }
        if (b->style.capsules.offset != 0.0f) {
            f |= F_DISPLACED;
            g->cap_offset = b->style.capsules.offset;
            g->cap_side   = b->style.capsules.side;
            g->cap_trim   = b->style.capsules.trim;
            if (g->cap_side) f |= F_SIDE;
        }
        const md_render_capsule_style_t* cs = &b->style.capsules;
        if (cs->flat || cs->tapered || cs->radius_px > 0.0f) {
            f |= F_SHAPED;
            if (cs->flat) f |= F_FLAT;
            g->cap_end = cs->tapered ? cs->end_radius : cs->radius;
            if (cs->radius_px > 0.0f) {
                f |= F_RADIUS_PX;
                g->cap_px = cs->radius_px;
            }
        }
        if (cs->cell) {
            f |= F_PERIODIC;
            g->cap_cell = cs->cell;
            g->cap_half = cs->half;
        }
    } else if (b->kind == MD_RENDER_SPLINES) {
        g->s0        = b->style.splines.radius;
        g->s1        = b->style.splines.flat;
        g->spl_scale = b->style.splines.scale > 0.0f ? b->style.splines.scale : 1.0f;
        if (b->style.splines.through) f |= F_SPL_THROUGH;
        g->spl_axis  = b->style.splines.axis;
        g->spl_profile = b->style.splines.profile;
        if (g->spl_axis)    f |= F_SPL_AXIS;
        if (g->spl_profile) f |= F_SPL_PROFILE;
    } else if (b->kind == MD_RENDER_POLYGONS) {
        g->s0     = b->style.polygons.radius;
        g->s1     = b->style.polygons.plate > 0.0f ? MD_MIN(b->style.polygons.plate, 1.0f) : 1.0f;   /* 0: flat */
        g->poly_n = b->style.polygons.corners;
        if (b->style.polygons.inset > 0.0f) {
            f |= F_CIRCLE;
            g->poly_inset  = b->style.polygons.inset;
            g->poly_dashes = b->style.polygons.dashes;
        }
    } else if (b->kind == MD_RENDER_TRIANGLES) {
        if (b->style.triangles.normal) {
            f |= F_TRI_NORMAL;
            g->tri_normal  = b->style.triangles.normal;
            g->tri_nstride = b->style.triangles.normal_stride ? b->style.triangles.normal_stride : b->style.triangles.normal_oct ? 4u : 12u;
            if (b->style.triangles.normal_oct) f |= F_TRI_OCT;
        }
        const md_render_meshlets_t* ms = &b->style.triangles.meshlets;
        if (ms->data) {
            f |= F_MESHLETS;
            g->msh        = ms->data;
            g->msh_tri    = ms->data + ms->tri_offset;
            g->msh_ref    = ms->data + ms->ref_offset;
            g->msh_pos    = ms->data + ms->pos_offset;
            g->msh_grid.x = ms->origin[0];
            g->msh_grid.y = ms->origin[1];
            g->msh_grid.z = ms->origin[2];
            g->msh_grid.w = ms->step;
        }
        if (b->style.triangles.lod) {
            g->tri_lod    = b->style.triangles.lod;
            g->tri_lod_px = b->style.triangles.lod_px > 0.0f ? b->style.triangles.lod_px : 1.0f;
        }
        if (b->color.mode == MD_RENDER_COLOR_VALUES) {
            const md_render_values_t* vl = &b->color.values;
            const float ext = vl->range[1] - vl->range[0];
            g->tri_value      = vl->value;
            g->tri_vstride    = vl->stride ? vl->stride : 4u;
            g->tri_vmap       = vl->map;
            g->tri_vmap_count = vl->map_count;
            g->tri_vbeg       = vl->range[0];
            g->tri_vinv_ext   = ext != 0.0f ? 1.0f / ext : 0.0f;
            g->tri_viso_count = MD_MIN(vl->isoline_count, (uint32_t)MD_RENDER_MAX_ISOLINES);
            for (uint32_t k = 0; k < g->tri_viso_count; ++k) g->tri_viso[k] = vl->isoline_values[k];
            g->tri_viso_hover       = vl->isoline_hover ? 1u : 0u;
            g->tri_viso_hover_value = vl->isoline_hover_value;
            g->tri_viso_width       = vl->isoline_width > 0.0f ? vl->isoline_width : 1.5f;
        }
    }
    if (b->fade.mode) {
        if (b->fade.out[0] > 0.0f) f |= F_FADE_OUT;
        if (b->fade.in[0]  > 0.0f) f |= F_FADE_IN;
        if (f & (F_FADE_OUT | F_FADE_IN)) {
            if (b->fade.mode & MD_RENDER_FADE_SHRINK) f |= F_FADE_SHRINK;
            if (b->fade.mode & MD_RENDER_FADE_THIN)   f |= F_FADE_THIN;
            if (b->fade.key) { f |= F_FADE_KEY; g->fade_key = b->fade.key; }
        }
    }
    g->flags         = f;
    g->uniform_color = b->color.uniform;
    g->palette_count = b->color.palette_count;
    g->tint.x = b->color.tint[0];
    g->tint.y = b->color.tint[1];
    g->tint.z = b->color.tint[2];
    g->tint.w = b->color.tint[3];
    g->sharpness  = b->color.sharpness;
    g->desaturate = b->color.desaturate;
    g->desat_unmarked = b->color.desaturate_unmarked;
    g->unlit = b->color.unlit ? 1u : 0u;
    g->opacity    = b->color.transparency > 0.0f ? MD_MAX(1.0f - b->color.transparency, 0.0f) : 1.0f;
}

/* The previous transforms of batch i, as kept (xform_mats): those of the batch
   with its key at the last raster, when it had as many instances and copies;
   otherwise NULL, its current ones. */
static const float* prev_transforms(const md_render_view_t v, const md_render_frame_t* prev_frame_scalars,
                                    const md_render_batch_t* prev_batches, const float* prev_xforms,
                                    const uint32_t* prev_offset, const md_render_batch_t* b) {
    if (!prev_frame_scalars) return NULL;
    for (uint32_t j = 0; j < prev_frame_scalars->batch_count; ++j) {
        if (prev_batches[j].key == b->key) {
            const uint32_t n = v->xform_n[j];
            return n == xform_mats(b) && prev_batches[j].copy_count == copy_n(b) ? prev_xforms + prev_offset[j] : NULL;
        }
    }
    return NULL;
}

/* Whether a surface can have moved since the last raster, so the motion of
   this one is not 0 everywhere: its camera (but for the jitter) or an instance
   transform differs from that raster's, or it has velocities and its time
   does (the motion's three terms; positions themselves carry none). */
static bool surfaces_moved(const md_render_view_t v, const md_render_frame_t* f) {
    if (!v->has_raster) return false;
    if (memcmp(f->camera.view, v->raster_view, sizeof(v->raster_view)) != 0 ||
        memcmp(f->camera.proj, v->raster_proj, sizeof(v->raster_proj)) != 0) return true;
    const bool dt = (float)(f->time - v->raster_time) != 0.0f;
    for (uint32_t i = 0; i < f->batch_count; ++i) if (dt && f->batches[i].points.velocity) return true;
    for (uint32_t i = 0; i < f->batch_count; ++i)       /* instances' on the device: moved where a previous is given */
        if (kept_mols(&f->batches[i]) == 0 && f->batches[i].transform_gpu_prev && f->batches[i].transform_gpu_prev != f->batches[i].transform_gpu) return true;
    /* each pair of transforms and previous ones once */
    md_allocator_i* a = v->r->alloc;
    const float** prv = md_alloc(a, (f->batch_count + 1) * sizeof(*prv));
    uint32_t* owner = md_alloc(a, (f->batch_count + 1) * sizeof(uint32_t));
    bool moved = !prv || !owner;
    if (!moved) {
        for (uint32_t i = 0; i < f->batch_count; ++i) prv[i] = prev_transforms(v, &v->last, v->batches, v->xforms, v->xform_offset, &f->batches[i]);
        moved = !share_transforms(a, owner, f, prv);
        for (uint32_t i = 0; i < f->batch_count && !moved; ++i) {
            if (owner[i] != i) continue;
            moved = prv[i] && !xforms_equal(prv[i], &f->batches[i]);
        }
    }
    if (prv)   md_free(a, prv, (f->batch_count + 1) * sizeof(*prv));
    if (owner) md_free(a, owner, (f->batch_count + 1) * sizeof(uint32_t));
    return moved;
}

/* A batch's fade bands for this camera. The scale (pixels per unit) at
   view-space depth d is px / d, px = |proj[5]| * height / 2 (unjittered), so
   a band {s0, s1} is the depths px / s0 .. px / s1, and how far through it
   an element at depth d is, t = saturate(a d + b), is linear in d.
   Orthographic: the scale is px everywhere, every element equally far
   through: a = 0, b = t. Both sides of a handover get the same a and b from
   the same two numbers. */
static void fade_band(float out_ab[2], const float band[2], float px, bool ortho) {
    const double d0 = 1.0 / band[0], d1 = 1.0 / band[1];     /* depths over px */
    if (ortho) {
        out_ab[0] = 0.0f;
        out_ab[1] = (float)((1.0 / px - d0) / (d1 - d0));
        return;
    }
    const double a = 1.0 / (px * (d1 - d0));
    out_ab[0] = (float)a;
    out_ab[1] = (float)(-px * d0 * a);
}

/* PROTOTYPE: the density field in place of the splats (MDR_FIELD) */
static bool field_on(void) { static int on = -1; if (on < 0) on = getenv("MDR_FIELD") != NULL; return on != 0; }
static bool aggregates(const md_render_batch_t* b);
static uint32_t agg_color_of(const md_render_frame_t* f, const md_render_view_t v, uint32_t lead);

static void fade_bands(gpu_batch_t* g, const md_render_batch_t* b, const md_render_frame_t* f) {
    g->fade_out_a = g->fade_out_b = g->fade_in_a = g->fade_in_b = 0.0f;
    if (!(g->flags & (F_FADE_OUT | F_FADE_IN))) return;
    const float* P  = f->camera.proj;
    const float  px = fabsf(P[5]) * 0.5f * (float)f->height;
    const bool ortho = P[3] == 0.0f && P[7] == 0.0f && P[11] == 0.0f && P[15] == 1.0f;
    float ab[2];
    if (g->flags & F_FADE_OUT) { fade_band(ab, b->fade.out, px, ortho); g->fade_out_a = ab[0]; g->fade_out_b = ab[1]; }
    if (g->flags & F_FADE_IN)  { fade_band(ab, b->fade.in,  px, ortho); g->fade_in_a  = ab[0]; g->fade_in_b  = ab[1]; }
}

static gpu_args_t base_args(const md_render_view_t v);

/* Joints (md_render_capsule_style_t.joint_key): each capsule batch whose key names a SPHERES batch over the same
   points, of its radius, its joint_slot; each such spheres batch its range of bits. Marked anew (joints_mark) when
   that changes, as with the geometry. */
static bool joints_resolve(md_gpu_stream_t s, md_render_view_t v, const md_render_frame_t* f) {
    uint32_t words = 0;
    uint64_t sig = 1469598103934665603ull;
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        v->table[i].joint_slot = 0;
        v->table[i].joint_bits = v->zero;
    }
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        const md_render_batch_t* b = &f->batches[i];
        if (b->kind != MD_RENDER_CAPSULES || !b->style.capsules.joint_key) continue;
        const md_render_capsule_style_t* cs = &b->style.capsules;
        if (cs->dash_length > 0.0f || cs->offset != 0.0f || cs->flat || cs->tapered || cs->radius_px > 0.0f ||
            cs->radius_scale || b->fade.mode || v->table[i].opacity < 1.0f) continue;
        for (uint32_t j = 0; j < f->batch_count; ++j) {
            const md_render_batch_t* a = &f->batches[j];
            if (a->key != cs->joint_key || a->kind != MD_RENDER_SPHERES) continue;
            if (a->index || a->points.position != b->points.position || a->style.spheres.radius_scale != 0.0f ||
                a->style.spheres.radius_add != cs->radius || instance_count(a) != instance_count(b) || a->fade.mode ||
                v->table[j].opacity < 1.0f) break;
            gpu_batch_t* g = &v->table[j];
            if (!g->joint_slot) {
                g->joint_slot = 1;
                g->joint_bits = (md_gpu_addr_t)words;      /* its first word, until the buffer is there */
                words += (uint32_t)((batch_work(a) + 31u) / 32u);
            }
            v->table[i].joint_slot = j + 1;
            sig = (sig ^ ((uint64_t)i << 32 | j)) * 0x100000001b3ull;
            sig = (sig ^ batch_work(a)) * 0x100000001b3ull;
            break;
        }
    }
    if (words) {
        const md_gpu_addr_t old = v->joint_buf;
        if (!gpu_realloc(s, &v->joint_buf, &v->joint_cap, (size_t)words * 4u)) return false;
        if (old != v->joint_buf) v->joints_dirty = true;
        for (uint32_t j = 0; j < f->batch_count; ++j) {
            gpu_batch_t* g = &v->table[j];
            if (f->batches[j].kind == MD_RENDER_SPHERES && g->joint_slot) g->joint_bits = v->joint_buf + g->joint_bits * 4u;
        }
    }
    if (sig != v->joint_sig || words != v->joint_words) v->joints_dirty = true;
    v->joint_sig   = sig;
    v->joint_words = words;
    return true;
}

/* A batch's coordinate sets other than the last raster's (v->batches: the frame before it is remembered) */
static bool sets_changed(const md_render_view_t v, const md_render_frame_t* f, uint32_t i) {
    if (i >= v->last.batch_count) return true;
    md_render_batch_t x, y;
    canonical_geometry(&x, &f->batches[i]);
    canonical_geometry(&y, &v->batches[i]);
    return x.coord_set_count != y.coord_set_count || x.coord_set_bytes != y.coord_set_bytes;
}

/* The joints' spheres marked where a capsule of theirs ends: cleared, then each joint capsule batch's shown capsules
   (the joints kernel). After the geometry or the joints changed.
   sets_only: the joints of the spheres batches whose capsule batches' sets changed (geometry_sets_only), the rest kept */
static bool joints_mark(md_gpu_stream_t s, md_render_view_t v, const md_render_frame_t* f, bool sets_only) {
    if (!v->joint_words) return true;
    uint32_t* redo = NULL;      /* sets_only: per batch, 1 a spheres batch whose bits are marked anew */
    if (sets_only) {
        redo = md_alloc(v->r->alloc, (size_t)f->batch_count * 4u);
        if (!redo) return false;
        memset(redo, 0, (size_t)f->batch_count * 4u);
        for (uint32_t i = 0; i < f->batch_count; ++i) {
            if (f->batches[i].kind == MD_RENDER_CAPSULES && v->table[i].joint_slot && sets_changed(v, f, i)) redo[v->table[i].joint_slot - 1u] = 1u;
        }
        bool ok = true;
        for (uint32_t j = 0; j < f->batch_count && ok; ++j) {
            if (!redo[j]) continue;
            const uint64_t words = (batch_work(&f->batches[j]) + 31u) / 32u;
            ok = md_gpu_memset(s, v->table[j].joint_bits, 0, (size_t)words * 4u);
        }
        if (!ok) { md_free(v->r->alloc, redo, (size_t)f->batch_count * 4u); return false; }
    } else if (!md_gpu_memset(s, v->joint_buf, 0, (size_t)v->joint_words * 4u)) {
        return false;
    }
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        if (f->batches[i].kind != MD_RENDER_CAPSULES || !v->table[i].joint_slot) continue;
        if (redo && !redo[v->table[i].joint_slot - 1u]) continue;
        const uint64_t n = batch_work(&f->batches[i]);
        if (!n) continue;
        gpu_args_t a = base_args(v);
        a.mode = i;
        const uint32_t groups = (uint32_t)((n + 63u) / 64u);
        if (!md_gpu_launch(s, v->r->k_joints, md_gpu_grid(groups < 65535u ? groups : 65535u, 1, 1), &a, sizeof(a))) {
            if (redo) md_free(v->r->alloc, redo, (size_t)f->batch_count * 4u);
            return false;
        }
    }
    if (redo) md_free(v->r->alloc, redo, (size_t)f->batch_count * 4u);
    return true;
}

/* A record's coordinate sets: the fields within set 0's span (moved per set), its tables (upload_tables) */
static void set_fields(gpu_batch_t* g, const md_render_batch_t* b, md_gpu_addr_t coord_set, md_gpu_addr_t set_delta) {
    g->set_count = 1;
    g->set_mask  = 0;
    if (batch_sets(b) < 2 || !coord_set || !set_delta) { g->kind &= ~KIND_COORD_SETS; return; }
    const md_gpu_addr_t lo = b->coord_set_base[0], hi = lo + b->coord_set_bytes;
    const md_gpu_addr_t f[6] = { g->position, g->velocity, g->radius, g->spl_axis, g->cap_side, g->tri_normal };
    const uint32_t bit[6] = { SM_POSITION, SM_VELOCITY, SM_RADIUS, SM_SPL_AXIS, SM_CAP_SIDE, SM_TRI_NORMAL };
    for (int k = 0; k < 6; ++k) if (f[k] && f[k] >= lo && f[k] < hi) g->set_mask |= bit[k];
    g->set_count = batch_sets(b);
    g->coord_set = coord_set;
    g->set_delta = set_delta;
}

/* The coordinate sets' tables of the frame's batches: per batch with sets, an int32 delta per set (16-byte units from
   set 0's base) and a uint32 set per instance; the addresses into v->table. False: a set's base not 16 bytes from set
   0's by a whole number, or one past int32 (their sets dropped, with a message), or out of memory */
static bool upload_sets(md_gpu_stream_t s, md_render_view_t v, const md_render_frame_t* f) {
    size_t words = 0;
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        v->table[i].coord_set = v->table[i].set_delta = 0;
        if (batch_sets(&f->batches[i]) > 1) words += batch_sets(&f->batches[i]) + mol_count(&f->batches[i]);
    }
    if (!words) return true;
    /* the tables as they are in sets_buf: their places alone */
    uint64_t sig = 1469598103934665603ull;
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        const md_render_batch_t* b = &f->batches[i];
        if (batch_sets(b) < 2) continue;
        sig = (sig ^ i) * 1099511628211ull;
        sig = (sig ^ sets_hash(b)) * 1099511628211ull;
        sig = (sig ^ mol_count(b)) * 1099511628211ull;
    }
    const bool same = v->sets_buf && sig == v->sets_sig;
    md_allocator_i* a = v->r->alloc;
    int32_t* host = same ? NULL : md_alloc(a, words * 4u);
    if (!same && !host) return false;
    size_t o = 0;
    bool ok = true;
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        const md_render_batch_t* b = &f->batches[i];
        const uint32_t ns = batch_sets(b), ni = mol_count(b);
        if (ns < 2) continue;
        if (same) {         /* checked when written: good */
            v->table[i].set_delta = (md_gpu_addr_t)o * 4u;
            v->table[i].coord_set = (md_gpu_addr_t)(o + ns) * 4u + 1u;
            o += ns + ni;
            continue;
        }
        bool good = true;
        for (uint32_t k = 0; k < ns; ++k) {
            const int64_t d = (int64_t)(b->coord_set_base[k] - b->coord_set_base[0]);
            if ((d & 15) != 0 || d / 16 > INT32_MAX || d / 16 < INT32_MIN) good = false;
            host[o + k] = (int32_t)(d / 16);
        }
        for (uint32_t k = 0; k < ni; ++k) {
            const uint32_t c = b->coord_set ? b->coord_set[k] : 0u;
            host[o + ns + k] = (int32_t)(c < ns ? c : 0u);
        }
        if (!good) {
            MD_LOG_ERROR("md_render: batch %u's coordinate sets are not 16 bytes apart: drawn from set 0", i);
            continue;
        }
        v->table[i].set_delta = (md_gpu_addr_t)o * 4u;           /* offsets for now, addresses below */
        v->table[i].coord_set = (md_gpu_addr_t)(o + ns) * 4u + 1u; /* (+1: not 0) */
        o += ns + ni;
    }
    if (!same) {
        ok = gpu_realloc(s, &v->sets_buf, &v->sets_buf_cap, words * 4u);
        if (ok) md_gpu_upload(s, v->sets_buf, host, o * 4u);
        v->sets_sig = ok && o == words ? sig : 0;     /* (one with bad sets: written again, its message again) */
    }
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        if (!v->table[i].coord_set) continue;
        v->table[i].set_delta = ok ? v->sets_buf + v->table[i].set_delta : 0;
        v->table[i].coord_set = ok ? v->sets_buf + (v->table[i].coord_set - 1u) : 0;
    }
    if (host) md_free(a, host, words * 4u);
    return ok;
}

/* Builds and uploads the batch table and transforms for `f`. At a raster the
   previous transforms come from the frame last rasterised; otherwise the
   transform buffer is left as it is (geometry is unchanged). */
static bool upload_tables(md_gpu_stream_t s, md_render_view_t v, const md_render_frame_t* f, bool raster) {
    if (raster) {
        /* Previous transforms are read from what remember() kept of the last raster; batches with the same
           transforms and previous ones share one copy of them (share_transforms) */
        md_allocator_i* a = v->r->alloc;
        const md_render_frame_t* pf = v->has_raster ? &v->last : NULL;
        const float** prv = md_alloc(a, (f->batch_count + 1) * sizeof(*prv));
        uint32_t* owner = md_alloc(a, (f->batch_count + 1) * sizeof(uint32_t));
        uint32_t* off   = md_alloc(a, (f->batch_count + 1) * sizeof(uint32_t));
        bool ok = prv && owner && off;
        if (ok) {
            for (uint32_t i = 0; i < f->batch_count; ++i) prv[i] = prev_transforms(v, pf, v->batches, v->xforms, v->xform_offset, &f->batches[i]);
            ok = share_transforms(a, owner, f, prv);
        }
        uint32_t floats = 0;
        for (uint32_t i = 0; ok && i < f->batch_count; ++i) {
            if (owner[i] != i) { off[i] = off[owner[i]]; continue; }
            off[i] = floats;
            floats += 16u * xform_mats(&f->batches[i]);
        }
        size_t bytes = (size_t)floats * 2u * sizeof(float);
        if (bytes == 0) bytes = 64;
        float* host = ok ? md_alloc(a, bytes) : NULL;
        ok = ok && host;
        for (uint32_t i = 0; ok && i < f->batch_count; ++i) {
            if (owner[i] != i) continue;
            write_xforms(host + off[i], &f->batches[i]);
            if (prv[i]) memcpy(host + floats + off[i], prv[i], (size_t)xform_mats(&f->batches[i]) * 16 * sizeof(float));
            else        write_xforms(host + floats + off[i], &f->batches[i]);
        }
        ok = ok && gpu_realloc(s, &v->xform_buf, &v->xform_buf_cap, bytes);
        if (ok) md_gpu_upload(s, v->xform_buf, host, bytes);
        /* table addresses */
        for (uint32_t i = 0; ok && i < f->batch_count; ++i) {
            /* copies not composed: the copies its transforms, past the identity (write_xforms) */
            const md_render_batch_t* b = &f->batches[i];
            const md_gpu_addr_t skip = copy_n(b) && !copies_composed(b) ? 64u : 0u;
            const md_gpu_addr_t kx = v->xform_buf + (md_gpu_addr_t)off[i] * sizeof(float), kp = v->xform_buf + (md_gpu_addr_t)(floats + off[i]) * sizeof(float);
            if (kept_mols(b) == 0) {     /* the instances' on the device, where they are; the copies' ours */
                v->table[i].transforms      = b->transform_gpu;
                v->table[i].transforms_prev = b->transform_gpu_prev ? b->transform_gpu_prev : b->transform_gpu;
                v->table[i].copies          = kx;
                v->table[i].copies_prev     = kp;
            } else {
                v->table[i].transforms      = kx + skip;   /* filled again below, kept for resolves */
                v->table[i].transforms_prev = kp + skip;
            }
        }
        if (host)  md_free(a, host, bytes);
        if (prv)   md_free(a, prv, (f->batch_count + 1) * sizeof(*prv));
        if (owner) md_free(a, owner, (f->batch_count + 1) * sizeof(uint32_t));
        if (off)   md_free(a, off, (f->batch_count + 1) * sizeof(uint32_t));
        if (!ok) return false;
    }
    if (raster && !upload_sets(s, v, f)) return false;
    /* Cluster bounds: 2 float4 per cluster, then 2 uint of state each, then 2 float4 per root (a batch's set) */
    uint32_t clusters = 0, roots = 0, iwork = 0, copy_work = 0, mol_work = 0, bbox_slots = 0, ig_cells = 0;
    uint64_t cwork_all = 0;
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        const md_render_batch_t* b = &f->batches[i];
        clusters += batch_clusters(b) * batch_sets(b);    /* each set's */
        if (batch_clusters(b)) {
            roots += batch_sets(b);
            iwork += instance_count(b);
            cwork_all += (uint64_t)batch_clusters(b) * instance_count(b);
            const copy_layout_t L = copy_layout(b);
            copy_work  += L.items;
            mol_work   += L.mol_work;
            bbox_slots += L.mode == COPY_GROUPS ? L.items : 1u;
            if (L.ig_bits && g_root_cull) ig_cells += 1u << (3u * L.ig_bits);
        }
    }
    /* Words (uint) of fate_mem, each part's start a multiple of 4:
       - each instance's root word (fate, age): inst_words
       - cull_roots' slots, 64 a record of cull_copies': their inclusive prefixes of the clusters to test, their
         instances (slot_cap each)
       - the records of phase 2's clusters, a uint4 each (at most one per 64 cluster work items and one per 64 slots)
       - each copy's word, its group's prefix (copy_words each), cull_copies' records (at most one per 64 instances of
         the copies seen and one per 64 copies)
       - the batches' bounds in a copy's space, 16 each (bound_copies); a grouped batch's, each group's */
    v->inst_words   = (iwork + 4u) & ~3u;
    v->copy_words   = (copy_work + 4u) & ~3u;
    v->copy_rec_cap = (iwork + 63u) / 64u + (copy_work + 63u) / 64u + 2u;
    v->slot_cap     = 64u * v->copy_rec_cap;
    v->root_rec_cap = (uint32_t)((cwork_all + 63u) / 64u + v->copy_rec_cap + 2u);
    v->copy_off     = v->inst_words + 2u * v->slot_cap + 4u * v->root_rec_cap;
    const uint32_t bbox_off_before = v->bbox_off;
    v->bbox_off     = v->copy_off + 2u * v->copy_words + 4u * v->copy_rec_cap;
    v->total_copy_work = copy_work;
    v->total_mol_work  = mol_work;
    v->bbox_slots      = bbox_slots;
    {
        /* the instances' grid: counts then offsets, scan sums, keys, ranks, the order, each instance's group, the
           batches' bounds (md_render.slang's ig_*) */
        const uint32_t blocks = (ig_cells + 1023u) / 1024u;
        const size_t words = ((size_t)ig_cells + 4u) + ((size_t)blocks + 4u) + 3u * (size_t)mol_work + v->inst_words + 8u * (size_t)f->batch_count + 4u;
        const md_gpu_addr_t old = v->igrid_mem;
        if (ig_cells && !gpu_realloc(s, &v->igrid_mem, &v->igrid_cap, words * 4u)) return false;
        if (v->igrid_mem != old || v->igrid_cells != ig_cells) v->bbox_valid = false;
        v->igrid_cells  = ig_cells;
        v->igrid_blocks = blocks;
    }
    {
        const md_gpu_addr_t old = v->fate_mem;
        if (!gpu_realloc(s, &v->fate_mem, &v->fate_cap, ((size_t)v->bbox_off + 16u * (size_t)bbox_slots + 16u) * 4u)) return false;
        if (v->fate_mem != old) v->vis_ok = false;          /* the roots' ages lost: the set anew */
        if (v->fate_mem != old || v->bbox_off != bbox_off_before) v->bbox_valid = false;
    }
    {
        size_t need = (size_t)(clusters ? clusters : 1) * 40u + (size_t)roots * 48u + 512u;
        md_gpu_addr_t old = v->bounds_mem;
        if (!gpu_realloc(s, &v->bounds_mem, &v->bounds_cap, need)) return false;
        if (v->bounds_mem != old) v->bounds_valid = false;
    }
    const md_gpu_addr_t cstate_base = align_addr(v->bounds_mem + (md_gpu_addr_t)clusters * 32u);   /* 2 uint per cluster */
    const md_gpu_addr_t roots_base  = align_addr(cstate_base + (md_gpu_addr_t)clusters * 8u);      /* 3 float4 per root */
    if (!v->zero) {
        v->zero = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, 256).gpu;
        if (!v->zero || !md_gpu_memset(s, v->zero, 0, 256)) return false;
    }
    uint32_t work = 0, cbase = 0, cwork = 0, swork = 0, rbase = 0, iw = 0, cw = 0, mw = 0, bslot = 0, igc = 0;
    uint32_t* bowner = v->xform_owner;          /* scratch: the batches' owners of their bounds */
    if (!bounds_owners(v->r->alloc, bowner, f)) return false;
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        const md_render_batch_t* b = &f->batches[i];
        md_gpu_addr_t xf = v->table[i].transforms, xp = v->table[i].transforms_prev;
        const md_gpu_addr_t cs = v->table[i].coord_set, sd = v->table[i].set_delta;      /* the raster's (upload_tables) */
        const md_gpu_addr_t cx = v->table[i].copies, cp = v->table[i].copies_prev;      /* ... of transforms on the device */
        fill_batch(&v->table[i], b, instance_count(b), xf, xp);
        if (copies_composed(b)) {      /* after its instances' transforms (write_xforms), or ours alone */
            v->table[i].kind       |= KIND_COPIES;
            v->table[i].mol_count   = mol_count(b);
            v->table[i].copies      = kept_mols(b) ? xf + (md_gpu_addr_t)mol_count(b) * 64u : cx;
            v->table[i].copies_prev = kept_mols(b) ? xp + (md_gpu_addr_t)mol_count(b) * 64u : cp;
        }
        set_fields(&v->table[i], b, cs, sd);
        fade_bands(&v->table[i], b, f);
        if (field_on() && !(b->fade.mode && b->fade.out[0] > 0.0f) && !f->depth_only && aggregates(b)) {
            /* PROTOTYPE: the field's handover band, its atoms thinned across it as the field fades in (md_render.slang's
               field_band: its numbers the device's, agg_stats mode 12; FIELD_FADE_MARK in fade_out_a marks the batches,
               those without a far band of their own: a level handing over to a coarser one keeps its own) */
            v->table[i].flags     |= F_FADE_OUT | F_FADE_THIN;
            v->table[i].fade_out_a = -1.0e30f;
            v->table[i].fade_out_b = 0.0f;
        }
        gpu_batch_t* g = &v->table[i];
        g->work_offset         = work;
        g->spl_base            = swork;
        g->group               = 0xFFFFFFFFu;       /* none: every fragment a layer; else the first batch of its group */
        if (b->color.group && g->opacity < 1.0f) {
            g->group = i;
            for (uint32_t j = 0; j < i; ++j) {
                if (f->batches[j].color.group == b->color.group && v->table[j].opacity < 1.0f) { g->group = v->table[j].group; break; }
            }
        }
        g->cluster_count       = batch_clusters(b);
        g->cluster_offset      = (b->cluster_offset && b->cluster_count) ? b->cluster_offset : 0;
        if (g->cluster_offset) g->flags |= F_CLUSTERS;
        no_null(g, v->zero);
        g->cluster_base        = cbase;
        g->cluster_work_offset = cwork;
        g->bounds              = v->bounds_mem + (md_gpu_addr_t)cbase * 32u;
        g->cstate              = cstate_base + (md_gpu_addr_t)cbase * 8u;
        g->root_base           = rbase;
        g->roots               = g->cluster_count ? roots_base + (md_gpu_addr_t)rbase * 48u : 0;
        if (g->cluster_count && bowner[i] != i) {
            const uint32_t j = bowner[i];
            g->bounds = v->table[j].bounds;
            g->cstate = v->table[j].cstate;
            g->roots  = v->table[j].roots;
            g->flags |= F_SHARED;
        }
        for (uint32_t k = 0; k < v->agg_n; ++k) {
            const md_gpu_addr_t d = v->agg_mem + v->agg_off[k];
            if (v->agg_src[k] == i || (v->agg_lead[i] == v->agg_src[k] && v->agg_lead[i] != i)) {
                g->agg_data = d;                        /* an aggregating batch: its groups' aggregates; a follower */
                g->agg_px   = b->aggregate_px;          /* its lead's, whose groups and decisions it takes */
                g->agg_lead = v->agg_src[k] == i ? 0u : v->agg_src[k] + 1u;
                g->agg_color = v->agg_src[k] == i ? agg_color_of(f, v, i) : 0u;
            }
        }
        g->res_px = b->resident_px > 0.0f ? b->resident_px : 0.0f;
        g->attr_span  = b->attr_offset ? b->attr_span : 0u;
        g->attr_first = b->attr_offset ? b->attr_first : 0u;
        /* its instances (one without transforms): culled whole first (cull_roots), their fates read by its clusters */
        g->inst_work_offset    = iw;
        g->fate                = g_root_cull && g->cluster_count ? v->fate_mem + (md_gpu_addr_t)iw * 4u : 0;
        if (g->fate) iw += instance_count(b);
        /* its copies (one without), culled whole before their instances (cull_copies), by its instances' bound in a
           copy's space (bound_copies) */
        g->copy_work_offset    = cw;
        g->mol_work_offset     = mw;
        if (g->fate) {
            const copy_layout_t L = copy_layout(b);
            g->copy_items    = L.items;
            g->mols_per_copy = L.per;
            g->copy_mode     = L.mode;
            g->ig_bits       = L.ig_bits;
            g->ig_cell_base  = igc;
            if (L.ig_bits) igc += 1u << (3u * L.ig_bits);
            g->bbox          = v->fate_mem + ((md_gpu_addr_t)v->bbox_off + 16u * bslot) * 4u;
            bslot += L.mode == COPY_GROUPS ? L.items : 1u;
            cw += L.items;
            mw += L.mol_work;
        }
        if (g->cluster_count && !(g->flags & F_SHARED)) rbase += batch_sets(b);
        work  += (uint32_t)batch_work(b);
        if (b->kind == MD_RENDER_SPLINES) swork += (uint32_t)batch_work(b);
        cbase += g->cluster_count * batch_sets(b);
        cwork += g->cluster_count * instance_count(b);
    }
    v->total_roots = rbase;
    v->total_inst_work = iw;
    if (!joints_resolve(s, v, f)) return false;
    /* the spline parts' records and kept neighbours, for the resolve (spline_records writes them; it checks them) */
    if (!gpu_realloc(s, &v->smap_mem, &v->smap_cap, (size_t)(swork + 1u) * 8u)) return false;
    size_t cap = (size_t)v->batch_buf_cap * sizeof(gpu_batch_t);
    size_t need = (size_t)(f->batch_count ? f->batch_count : 1) * sizeof(gpu_batch_t);
    if (!gpu_realloc(s, &v->batch_buf, &cap, need)) return false;
    v->batch_buf_cap = (uint32_t)(cap / sizeof(gpu_batch_t));
    if (f->batch_count) md_gpu_upload(s, v->batch_buf, v->table, f->batch_count * sizeof(gpu_batch_t));
    return true;
}

static gpu_args_t base_args(const md_render_view_t v) {
    gpu_args_t a;
    memset(&a, 0, sizeof(a));
    a.vd      = v->vd;
    a.batches = v->batch_buf;
    a.id      = md_gpu_texture_sampled(v->t.id);
    a.color   = md_gpu_texture_storage(v->t.color, 0);
    a.normal  = md_gpu_texture_storage(v->t.normal, 0);
    a.motion  = md_gpu_texture_storage(v->t.motion, 0);
    a.mask    = md_gpu_texture_storage(v->t.mask, 0);
    a.width   = v->width;
    a.height  = v->height;
    a.lists   = v->lists_buf;
    if (v->hiz) a.hiz = md_gpu_texture_sampled(v->hiz);
    return a;
}

/* ---- Cull lists, pyramid -------------------------------------------------------- */


/* The lists, each up to its worst case for this frame (list_cap_for): every
   element in each list of its kind (hardware, state, small, occluded), 4
   bytes an entry: 16 bytes per element in all (8 for polygons: no compute
   raster, no retest; 392 for spline parts, whose hardware entries carry
   their box, the part itself and its pieces' cuts of the box, 320 bytes,
   and up to 16 boxes of their pieces, 4 bytes each), plus 24 per cluster
   and 16 per block of 64 elements (raster_clusters). */
/* With transparency (kbuf_k > 0, trw: the transparent batches' work by
   kind: spheres, capsules, triangles), their lists, the K-buffer (8 bytes a
   slot) and the layers (12 bytes a layer: md_render_targets_t); without, the
   K-buffer and the layers are let go of. */
/* The entries a list holds. Its worst case (every element of every instance
   in the frustum and drawn, which a raster without a pyramid before it nears)
   while that is at most the floor; past it, half again what a raster before
   asked for, at least the floor and at most the ceiling. What a raster
   appends past them is lost, and counted: the next is sized for it, and
   drawn again at once (lists_poll). The floor and ceiling in bytes, the
   floor twice the target's pixels in entries of 4 bytes. */
#define LIST_FLOOR_MIN   (4u << 20)
#define LIST_CEIL_BYTES  (256ull << 20)
static uint32_t g_list_floor = 0;       /* md_render_debug_list_floor: entries, for every list; 0: the above */
void md_render_debug_list_floor(uint32_t entries) { g_list_floor = entries; }
static uint64_t g_list_ceil = 0;        /* md_render_debug_list_ceiling: bytes, for every list; 0: LIST_CEIL_BYTES */
void md_render_debug_list_ceiling(uint64_t bytes) { g_list_ceil = bytes; }

static uint64_t list_cap_for(uint64_t worst, uint64_t seen, uint64_t bytes, uint64_t px, uint64_t hard, uint64_t* max_out) {
    uint64_t floor = g_list_floor ? g_list_floor : (8u * px > LIST_FLOOR_MIN ? 8u * px : LIST_FLOOR_MIN) / bytes;
    uint64_t ceil  = g_list_floor ? worst : LIST_CEIL_BYTES / bytes;
    if (ceil < floor) ceil = floor;
    if (g_list_ceil && ceil > g_list_ceil / bytes) ceil = g_list_ceil / bytes;     /* a test's, below the floor too */
    if (floor > ceil) floor = ceil;
    if (ceil > hard) ceil = hard;
    if (worst > hard) worst = hard;
    uint64_t mx = worst < ceil ? worst : ceil;
    *max_out = mx;
    if (worst <= floor) return worst;
    uint64_t c = seen + seen / 2u;
    if (c < floor) c = floor;
    return c < mx ? c : mx;
}

/* What a raster's counters say each list needed (L_*) */
static void list_needs(uint64_t out[L_COUNT], const uint32_t* c) {
    memset(out, 0, sizeof(uint64_t) * L_COUNT);
    out[L_CVIS]  = (uint64_t)c[C_CVIS1] + c[C_CVIS2];
    out[L_CST]   = c[C_CST];
    out[L_HW0]   = (uint64_t)c[C_HW1] + c[C_HW2];
    out[L_HW1]   = (uint64_t)c[C_HW1 + 1] + c[C_HW2 + 1];
    out[L_ST0]   = c[C_ST];
    out[L_ST1]   = c[C_ST + 1];
    out[L_SMALL] = (uint64_t)c[C_SMALL1] + c[C_SMALL2];
    out[L_HW2]   = (uint64_t)c[C_HWS1] + c[C_HWS2];
    out[L_ST2]   = c[C_STS];
    out[L_HW3]   = (uint64_t)c[C_HWP1] + c[C_HWP2];
    out[L_ST3]   = c[C_STP];
    out[L_HW2B]  = out[L_HW2];
    out[L_HW2G]  = (uint64_t)c[C_HWSG1] + c[C_HWSG2];
    out[L_HW4]   = (uint64_t)c[C_HWT1] + c[C_HWT2];
    out[L_ST4]   = c[C_STT];
    out[L_TR0]   = c[C_TR];
    out[L_TR1]   = c[C_TR + 1];
    out[L_TR4]   = c[C_TR + 2];
    out[L_HW2F]  = (uint64_t)c[C_HWSF1] + c[C_HWSF2];
    out[L_CR]    = (uint64_t)c[C_CR1] + c[C_CR2];
    out[L_CRC]   = (uint64_t)c[C_CRC1] + c[C_CRC2];
    out[L_HW2X]  = (uint64_t)c[C_HWSX1] + c[C_HWSX2];
    out[L_CRT]   = (uint64_t)c[C_CRT1] + c[C_CRT2];
    out[L_MSW]   = (uint64_t)c[C_MSW1] + c[C_MSW2];
    out[L_MHW]   = (uint64_t)c[C_MHW1] + c[C_MHW2];
    out[L_MTR]   = c[C_MTR];
}

/* The counts of the rasters whose stats have come back: the most each list
   asked for, and the spline sections. True when a list held less than a
   raster asked for and may hold more: the next draw rasterises again. */
static bool lists_poll(md_render_view_t v) {
    for (uint32_t i = 0; i < STAT_SLOTS; ++i) {
        if (!v->stats[i].host.cpu || !md_gpu_sync_is_complete(v->stats[i].sync)) continue;
        const uint32_t* c = (const uint32_t*)v->stats[i].host.cpu;
        if (c[C_SECT] > v->sect_need) v->sect_need = c[C_SECT];
        if (c[C_VNEW] > v->vis_seen)  v->vis_seen  = c[C_VNEW];
        uint64_t need[L_COUNT];
        list_needs(need, c);
        for (int k = 0; k < L_COUNT; ++k) if (need[k] > v->list_seen[k]) v->list_seen[k] = need[k];
    }
    bool shrt = false;
    for (int k = 0; k < L_COUNT; ++k) shrt |= v->list_seen[k] > v->list_cap[k] && v->list_cap[k] < v->list_max[k];
    return shrt;
}

/* The visible set's memory (vis_mem): kept from raster to raster while the
   cluster work it indexes is the same (the batches' keys, kinds, counts,
   clusters and instances), else cleared, as it is when made and after
   rasters without occlusion. It grows (at least twice) as a raster asks for
   more, as the lists do, copied. Cleared, phase 1 draws nothing and phase 2 takes
   everything it does not find occluded behind nothing: a raster then is as
   one without occlusion, and the next has the set. */
static bool ensure_vis(md_gpu_stream_t s, md_render_view_t v, const md_render_frame_t* f, uint64_t cwork, uint64_t blocks) {
    uint64_t sig = 1469598103934665603ull;
    #define MIX(x) do { sig ^= (uint64_t)(x); sig *= 1099511628211ull; } while (0)
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        const md_render_batch_t* b = &f->batches[i];
        MIX(b->key); MIX(b->kind); MIX(b->count); MIX(batch_clusters(b)); MIX(instance_count(b));
    }
    #undef MIX
    const uint32_t words = (uint32_t)((cwork + 7u) / 8u) + 8u;       /* 4 bits a cluster; and the words a group past the end writes */
    const uint64_t sbytes = align_addr((md_gpu_addr_t)words * 8u * 4u);    /* after them, a spline cluster's stride (a uint each, past cwork:
                                                                              of words alone, so that the set's head keeps its size with them) */
    uint64_t mx;
    uint64_t cap = list_cap_for(blocks, v->vis_seen, 48u, (uint64_t)v->width * v->height, 0xFFFFFFFEu, &mx);
    const bool same = v->vis_mem && words == v->vis_words;                /* the same cluster work: the ages hold */
    if (same && cap <= v->vis_cap) cap = v->vis_cap;                      /* never smaller while it holds */
    if (same && cap > v->vis_cap && cap < 2u * (uint64_t)v->vis_cap) cap = 2u * (uint64_t)v->vis_cap < mx ? 2u * (uint64_t)v->vis_cap : mx;
    const bool reset = !v->vis_ok || sig != v->vis_sig || !same;
    if (!same || cap != v->vis_cap) {
        /* Grown, the set is copied, not cleared: cleared, the next raster takes every cluster in the frustum on
           trial, which on a large scene asks for more than it held, and it grew again, cleared again (H1N1 in 27
           images: the culling cycled) */
        const size_t head  = 256u + (size_t)align_addr((md_gpu_addr_t)words * 4u) + (size_t)sbytes;
        const size_t bytes = head + 2u * (size_t)align_addr((cap + 1u) * 48u);
        const md_gpu_addr_t mem = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, bytes).gpu;
        if (!mem) return false;
        if (v->vis_mem && !reset) {
            const size_t old_list = (size_t)align_addr(((md_gpu_addr_t)v->vis_cap + 1u) * 48u);
            const size_t new_list = (size_t)align_addr((cap + 1u) * 48u);
            if (!md_gpu_copy(s, mem, v->vis_mem, head) ||
                !md_gpu_copy(s, mem + head, v->vis_mem + head, old_list) ||
                !md_gpu_copy(s, mem + head + new_list, v->vis_mem + head + old_list, old_list)) return false;
        }
        if (v->vis_mem) md_gpu_free(s, v->vis_mem);
        v->vis_mem     = mem;
        v->vis_mem_cap = bytes;
        v->vis_words   = words;
        v->vis_sbytes  = sbytes;
        v->vis_cap     = (uint32_t)cap;
    }
    if (reset) {
        /* the counts and grids 0, every age 15: none in the set */
        if (!md_gpu_memset(s, v->vis_mem, 0, 256u)) return false;
        if (!md_gpu_memset(s, v->vis_mem + 256u, 0xFF, (size_t)words * 4u)) return false;
        if (v->fate_mem && !md_gpu_memset(s, v->fate_mem, 0xF0, (size_t)v->inst_words * 4u)) return false;   /* every root out (age 15) */
        if (v->fate_mem && !md_gpu_memset(s, v->fate_mem + (md_gpu_addr_t)v->copy_off * 4u, 0xF0, (size_t)v->copy_words * 4u)) return false;   /* every copy */
        v->vis_sig    = sig;
        v->vis_parity = 0;
        v->vis_ok     = true;
    }
    return true;
}

/* Whether triangles are drawn over an index buffer, sharing their vertices (triangles_index) */
static bool tri_shared(md_render_view_t v) {
    return v->r->primitive_id && !(v->dbg_options & MD_RENDER_DEBUG_TRIANGLES_UNSHARED);
}

/* msh: meshlets opaque, transparent (an entry each a phase); their triangle slots opaque, transparent (in work[4] and
   trw[2], though never in the element cull's lists but the state ones) */
static bool ensure_lists(md_gpu_stream_t s, md_render_view_t v, const uint64_t work[HW_KINDS], uint64_t blocks_all, uint64_t blocks, bool compute,
                         const uint64_t trw[3], const uint64_t msh[4], uint32_t kbuf_k) {
    const uint64_t tot = work[0] + work[1];
    /* Cluster entries are 8 bytes, element entries 4 (a global work index).
       Triangles are never small */
    const uint64_t tiles = (uint64_t)((v->width + 7u) / 8u) * ((v->height + 7u) / 8u);
    /* the cull's entries: blocks, phase 1's and phase 2's retests of the same */
    const uint64_t worst[L_COUNT] = { 2u * blocks_all, blocks_all, work[0], work[1], work[0], work[1], tot, work[2], work[2], work[3], work[3], work[2], 16u * work[2],
                                      (work[2] || work[3]) ? 2u * tiles : 0u, work[4] - msh[2], work[4], trw[0], trw[1], trw[2] - msh[3], 16u * work[2],
                                      compute ? 2u * blocks : 0u, compute ? 2u * blocks : 0u, work[2], compute ? 2u * blocks : 0u, 0, 0,
                                      compute ? 2u * msh[0] : 0u, 2u * msh[0], msh[1] };
    const uint32_t esize[L_COUNT] = { 16, 16, 4, 4, 4, 4, 4, 4, 4, 4, 4, 320, 4, 4, 4, 4, 4, 4, 4, 4, 16, 16, 4, 16, 12, 8,   /* SPLINE_RECORD float4; spline_pieces' 16 */
                                      8, 8, 8 };
    const uint64_t npx = (uint64_t)v->width * v->height;
    uint64_t sizes[L_COUNT], mx[L_COUNT];
    for (int i = 0; i < L_COUNT; ++i) {
        /* the compute raster names a pixel's element by its index in the small list (29 bits), or by its block's
           (23) and its lane (small_name_block): a block of Lists.crc past Lists.cr and its spare, then 8 of Lists.crt
           to a block number past both, the three in 23 bits */
        /* (Lists.crt's room: 8 entries a name, in the names Lists.cr and Lists.crc as sized leave, rather than as they
           might be at most: after them in this loop. 0x7FFFF0 at their most; a mitochondrion's tiny spheres after a fast
           zoom asked for 10.8M with Lists.cr far from its most) */
        /* (Lists.msw's: the names past those, meshlet_name_base) */
        const uint64_t names_left = i == L_CRT ? 0x800000u - 2u - sizes[L_CR] - sizes[L_CRC] - 1u :
                                    i == L_MSW ? 0x800000u - 3u - sizes[L_CR] - sizes[L_CRC] - (sizes[L_CRT] + 7u) / 8u - 2u : 0u;
        const uint64_t hard = i == L_SMALL ? 0x1FFFFFFFu : i == L_CR ? 0x5FFFFFu : i == L_CRC ? 0xFFFFEu : i == L_CRT ? 8u * names_left :
                              i == L_MSW ? names_left : 0xFFFFFFFEu;
        sizes[i] = list_cap_for(worst[i], v->list_seen[i], esize[i], npx, hard, &mx[i]);
    }
    /* the tiles are the target's; the spline parts' records go with their list, sized for both */
    sizes[L_TILES] = mx[L_TILES] = worst[L_TILES];
    sizes[L_HW2] = sizes[L_HW2B] = list_cap_for(worst[L_HW2], v->list_seen[L_HW2], esize[L_HW2] + esize[L_HW2B], npx, 0xFFFFFFFEu, &mx[L_HW2]);
    mx[L_HW2B] = mx[L_HW2];
    /* the triangles' index buffer and ids: an entry for each of hw4 (and its spare), then of tr4 */
    sizes[L_TRIX] = sizes[L_TRID] = mx[L_TRIX] = mx[L_TRID] = tri_shared(v) && (work[4] - msh[2] || trw[2] - msh[3]) ? sizes[L_HW4] + 1u + sizes[L_TR4] : 0u;
    size_t need = 0;
    for (int i = 0; i < L_COUNT; ++i) need += (size_t)align_addr((sizes[i] + 1) * esize[i]);
    /* The lists' sizes have their headroom already (list_cap_for): their memory an eighth past them when it grows
       (their sizes creep up as a view turns: a reallocation each step would rebuild the state lists each time), and
       again when they need under half of it (a smaller scene, or a larger one gone). gpu_realloc's half again held
       H1N1's 147 MB of lists in 220 MB, its cartoon's 252 in 378. */
    const size_t list_min = 4096;
    if (!v->list_mem || need > v->list_mem_cap || (2u * need < v->list_mem_cap && v->list_mem_cap > list_min)) {
        if (v->list_mem) md_gpu_free(s, v->list_mem);
        const size_t cap = need + need / 8u > list_min ? need + need / 8u : list_min;
        v->list_mem     = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, cap).gpu;
        v->list_mem_cap = v->list_mem ? cap : 0;
        if (!v->list_mem) return false;
    }
    gpu_lists_t l;
    memset(&l, 0, sizeof(l));
    uint32_t caps[L_COUNT];
    md_gpu_addr_t o = v->list_mem;
    md_gpu_addr_t* dst[L_COUNT] = { &l.cvis, &l.cst, &l.hw0, &l.hw1, &l.st0, &l.st1, &l.small, &l.hw2, &l.st2, &l.hw3, &l.st3, &l.hw2b, &l.hw2g, &l.tiles, &l.hw4, &l.st4,
                                    &l.tr0, &l.tr1, &l.tr4, &l.hw2f, &l.cr, &l.crc, &l.hw2x, &l.crt, &l.tri_index, &l.tri_id,
                                    &l.msw, &l.mhw, &l.mtr };
    for (int i = 0; i < L_COUNT; ++i) {
        *dst[i] = o;
        o += align_addr((sizes[i] + 1) * esize[i]);
        caps[i] = v->list_cap[i] = (uint32_t)sizes[i];
        v->list_max[i] = (uint32_t)mx[i];
    }
    l.tiles_cap = (uint32_t)sizes[L_TILES];
    v->tri_index = l.tri_index;
    /* the visible set (ensure_vis): the last raster's list in, this one's out */
    {
        const md_gpu_addr_t bits = v->vis_mem + 256u;
        const md_gpu_addr_t sb   = bits + align_addr((md_gpu_addr_t)v->vis_words * 4u);
        const md_gpu_addr_t la   = sb + v->vis_sbytes;
        const md_gpu_addr_t lb   = la + align_addr(((md_gpu_addr_t)v->vis_cap + 1u) * 48u);
        l.vbits   = bits;
        l.sbits   = sb;
        l.smap    = v->smap_mem;
        l.vin     = v->vis_parity ? lb : la;
        l.vout    = v->vis_parity ? la : lb;
        l.vin_n   = v->vis_mem + (v->vis_parity ? 16u : 0u);
        l.vout_n  = v->vis_mem + (v->vis_parity ? 0u : 16u);
        l.vis_cap = v->vis_cap;
    }
    const size_t px = (size_t)v->width * v->height;
    /* the layer planes: the K-buffer's K, and the splats' one (agg_setup: aggregates this frame) */
    const uint32_t layer_n = kbuf_k + (v->agg_n ? 1u : 0u);
    if (kbuf_k) {
        if (!gpu_realloc_exact(s, &v->kbuf, &v->kbuf_cap, px * kbuf_k * 8u)) return false;
    } else if (v->kbuf) {
        md_gpu_free(s, v->kbuf);
        v->kbuf = 0;
        v->kbuf_cap = 0;
    }
    if (layer_n) {
        if (!gpu_realloc_exact(s, &v->layer_mem, &v->layer_cap, px * layer_n * 12u)) return false;
    } else if (v->layer_mem) {
        md_gpu_free(s, v->layer_mem);
        v->layer_mem = 0;
        v->layer_cap = 0;
    }
    l.layer_n = layer_n;
    /* the splats (md_render.slang's splat_*): a record per group of the leads, the counts of the tiles' depth bins and
       their blocks' sums, a splat's entries in its tiles (its extent in tiles at most splat_span each way: the
       groups drawn so are under 1.25 aggregate_px across, a Gaussian's 3 sigma 1.5 times its ellipsoid's at most);
       their layer per pixel */
    v->splat_on = false;
    if (v->agg_n) {
        uint32_t groups = 0;
        const float px_max = v->agg_px_max;
        for (uint32_t k = 0; k < v->agg_n; ++k) groups += v->agg_groups[k];
        const uint32_t tx = (v->width + SPLAT_TILE - 1u) / SPLAT_TILE, ty = (v->height + SPLAT_TILE - 1u) / SPLAT_TILE;
        /* (a node's splat up to SPLAT_NODE_PX the threshold: md_render.slang's) */
        const float    ext = SPLAT_NODE_PX * 1.25f * 1.5f * px_max / (float)SPLAT_TILE + 1.0f;
        const uint32_t span = ext >= (float)SPLAT_SPAN_MAX ? SPLAT_SPAN_MAX : (uint32_t)ext + 1u;
        const uint64_t nc = (uint64_t)tx * ty * SPLAT_BINS, nb = (nc + 1023u) / 1024u;
        const uint64_t ecap = (uint64_t)groups * span * span;
        const uint64_t words = 16u + 12u * (uint64_t)groups + ((nc + nb + 3u) & ~(uint64_t)3u) + ecap;
        if (ecap < UINT32_MAX && gpu_realloc(s, &v->splat_mem, &v->splat_mem_cap, (size_t)words * 4u) &&
            gpu_realloc_exact(s, &v->splat_img, &v->splat_img_cap, px * 20u)) {     /* (the field's: a fifth plane, field_fs') */
            l.splat      = v->splat_mem;
            l.splat_img  = v->splat_img;
            l.splat_cap  = groups;
            l.splat_ecap = (uint32_t)ecap;
            l.splat_tx   = tx;
            l.splat_ty   = ty;
            l.splat_span = span;
            v->splat_on  = true;
            /* PROTOTYPE: the field in place of the splats (MDR_FIELD: its voxels, millions) */
            /* (MDR_FIELD: its pool, millions of voxels; MDR_FIELD_RES: its grid's, millions, the bricks' table) */
            const char* fe = getenv("MDR_FIELD");
            const char* fr = getenv("MDR_FIELD_RES");
            const uint32_t fv = fe ? (uint32_t)(atof(fe) * 1e6 / 512.0) : 0u;          /* pool bricks */
            const uint32_t ft = (uint32_t)((fr ? atof(fr) : 64.0) * 1e6 / 512.0);       /* table bricks */
            if (fv >= 8u && ft >= 8u) {
                v->field_tab = ft;
                const size_t fbytes = 128u + (((size_t)ft + 3u) & ~(size_t)3u) * 12u + (size_t)fv * FIELD_BW * 4u + (2u + 2u * (size_t)groups) * 4u;   /* (header, table, pool, changes) */
                if (v->field_vox != fv || v->field_cap < fbytes) {
                    if (gpu_realloc_exact(s, &v->field_mem, &v->field_cap, fbytes)) { v->field_vox = fv; v->agg_valid = false; }
                }
                if (v->field_vox == fv) { l.field = v->field_mem; v->field_groups = groups; }
            }
        }
    }
    /* the residency's: candidates (cull_roots, phase 2) and the chosen (mode 3) */
    l.res = 0;
    l.res_cap = MD_RENDER_RESIDENT_CAP;
    l.res_budget = v->res_budget < UINT32_MAX ? (uint32_t)v->res_budget : UINT32_MAX;
    if (v->res_on) {
        if (!v->res_mem && (v->res_mem = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, RES_BYTES).gpu)) md_gpu_memset(s, v->res_mem, 0, 16u);
        l.res = v->res_mem;
    }
    v->kbuf_k = kbuf_k;
    v->kbuf_split = kbuf_k && (!v->r->atomic_int64_fetch || (v->dbg_options & MD_RENDER_DEBUG_KBUFFER_SPLIT));
    l.kbuf    = v->kbuf;
    l.kbuf32  = v->kbuf;
    l.layers  = v->layer_mem;
    l.kbuf_k  = kbuf_k;
    l.kbuf_split = v->kbuf_split ? 1u : 0u;
    l._lpad   = 0;
    l.ctiles  = 0;
    if (compute) {
        const size_t words = (size_t)((tiles + 31u) / 32u);
        if (!gpu_realloc(s, &v->ctile_mem, &v->ctile_cap, (words + (size_t)tiles) * 4u)) return false;
        l.ctiles = v->ctile_mem;
    }
    v->t.layers       = layer_n ? v->layer_mem : 0;
    v->t.layer_count  = layer_n;
    v->t.layer_stride = layer_n ? (uint32_t)px : 0;
    if (!v->counters) v->counters = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, C_COUNT * 4u).gpu;
    if (!v->lists_buf) v->lists_buf = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, sizeof(gpu_lists_t) + sizeof(caps)).gpu;
    if (!v->counters || !v->lists_buf) return false;
    l.caps = v->lists_buf + sizeof(gpu_lists_t);
    if (!md_gpu_upload(s, l.caps, caps, sizeof(caps))) return false;
    if (!v->box_idx) {
        /* 12 triangles counter-clockwise seen from outside; corner c is
           (c & 1, c >> 1 & 1, c >> 2 & 1) in the part's frame (u, v, axis).
           Indexed, the vertex stage runs once per corner, not per index. */
        static const uint16_t box[36] = {
            0, 4, 6,  0, 6, 2,   1, 3, 7,  1, 7, 5,   0, 1, 5,  0, 5, 4,
            2, 6, 7,  2, 7, 3,   0, 2, 3,  0, 3, 1,   4, 5, 7,  4, 7, 6,
        };
        v->box_idx = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, sizeof(box)).gpu;
        if (!v->box_idx || !md_gpu_upload(s, v->box_idx, box, sizeof(box))) return false;
    }
    if (!v->quad_idx) {
        static const uint16_t quad[6] = { 0, 1, 2,  2, 1, 3 };      /* capsule_quad_corner's corners */
        v->quad_idx = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, sizeof(quad)).gpu;
        if (!v->quad_idx || !md_gpu_upload(s, v->quad_idx, quad, sizeof(quad))) return false;
    }
    /* The compute raster's pixels: zero but where it drew, which the merge (merge_fs) zeroes again as it takes them.
       Cleared whole only when made. */
    if (compute) {
        const md_gpu_addr_t old = v->vis64;
        if (!gpu_realloc(s, &v->vis64, &v->vis64_cap, (size_t)v->width * v->height * 8u)) return false;
        if (v->vis64 != old && !md_gpu_memset(s, v->vis64, 0, v->vis64_cap)) return false;
    }
    l.counters = v->counters;
    l.vis64    = v->vis64;
    /* the spline parts' sections: as many as a frame before asked for, the newest the stats hold (never waited for);
       a part they do not fit makes its frames per fragment */
    l.hw2s = 0; l.sect_cap = 0; l._spad = 0;
    if (work[2]) {
        const size_t sect_bytes = (size_t)SPLINE_SECTION * 16u;
        /* the most a raster has made, and an eighth (as the lists): gpu_realloc's half again held H1N1's cartoon's
           175 MB of sections in 263 MB */
        const size_t sneed = (size_t)(v->sect_need > 1024u ? v->sect_need : 1024u) * sect_bytes;
        if (!v->sect_mem || sneed > v->sect_mem_cap) {
            if (v->sect_mem) md_gpu_free(s, v->sect_mem);
            const size_t cap = sneed + sneed / 8u;
            v->sect_mem     = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, cap).gpu;
            v->sect_mem_cap = v->sect_mem ? cap : 0;
            if (!v->sect_mem) return false;
        }
        l.hw2s     = v->sect_mem;
        l.sect_cap = (uint32_t)(v->sect_mem_cap / sect_bytes);
    }
    return md_gpu_upload(s, v->lists_buf, &l, sizeof(l));
}

/* Level 0 is half the target, rounded up, down to 1 x 1 */
static bool ensure_hiz(md_gpu_stream_t s, md_render_view_t v) {
    uint32_t w = (v->width + 1) / 2, h = (v->height + 1) / 2;
    if (v->hiz && v->hiz_w == w && v->hiz_h == h) return true;
    if (v->hiz) md_gpu_texture_destroy(v->hiz);
    uint32_t levels = 1, m = w > h ? w : h;
    while (m > 1) { m >>= 1; ++levels; }
    md_gpu_texture_desc_t td = {0};
    td.type       = MD_GPU_TEX_2D;
    td.format     = MD_GPU_FORMAT_R32_FLOAT;
    td.usage      = MD_GPU_TEX_SAMPLED | MD_GPU_TEX_STORAGE;
    td.width      = w;
    td.height     = h;
    td.mip_levels = levels;
    td.label      = "md_render.hiz";
    v->hiz        = md_gpu_texture_create(s, &td);
    v->hiz_w      = w;
    v->hiz_h      = h;
    v->hiz_levels = levels;
    return v->hiz != NULL;
}

/* The pyramid of the depth target: each level the farthest depth of the
   one before (the target's for level 0) */
static bool build_hiz(md_gpu_stream_t s, md_render_view_t v) {
    md_gpu_texture_t dst = v->hiz;
    gpu_args_t a = base_args(v);
    uint32_t sw = v->width, sh = v->height, dw = v->hiz_w, dh = v->hiz_h;
    for (uint32_t L = 0; L < v->hiz_levels; ++L) {
        a.src     = L == 0 ? md_gpu_texture_sampled(v->t.depth) : md_gpu_texture_sampled(dst);
        a.src_mip = L == 0 ? 0 : L - 1;
        a.mode    = L == 0 && v->splat_binned ? 1u : 0u;     /* level 0: the splats' occluding depth too */
        a.src_w   = sw;
        a.src_h   = sh;
        a.dst     = md_gpu_texture_storage(dst, L);
        a.dst_w   = dw;
        a.dst_h   = dh;
        if (!md_gpu_launch(s, v->r->k_hiz, md_gpu_grid_for(v->r->k_hiz, dw, dh, 1), &a, sizeof(a))) return false;
        sw = dw; sh = dh;
        dw = dw > 1 ? (dw + 1) / 2 : 1;
        dh = dh > 1 ? (dh + 1) / 2 : 1;
    }
    return true;
}

/* One pass of a cull kernel: over n items directly, or over a grid a
   finalize wrote (n == 0, grid at counter word `grid`) */
static bool pass(md_gpu_stream_t s, md_render_view_t v, md_gpu_kernel_t k, uint32_t mode, uint32_t n, uint32_t grid) {
    gpu_args_t a = base_args(v);
    a.mode = mode;
    if (grid) return md_gpu_launch_indirect(s, k, CTR(v, grid), &a, sizeof(a));
    uint32_t groups = (n + CULL_GROUP - 1) / CULL_GROUP;
    if (groups > 65535) groups = 65535;
    if (groups == 0) groups = 1;
    return md_gpu_launch(s, k, md_gpu_grid(groups, 1, 1), &a, sizeof(a));
}

/* The refit: eight clusters a group, refit_groups(n) of the shader */
static bool pass_per_cluster(md_gpu_stream_t s, md_render_view_t v, md_gpu_kernel_t k, uint32_t mode, uint32_t clusters) {
    gpu_args_t a = base_args(v);
    a.mode = mode;
    uint32_t groups = (clusters + 7u) / 8u;
    if (groups > 65535u) groups = 65535u;
    if (groups == 0) groups = 1;
    return md_gpu_launch(s, k, md_gpu_grid(groups, 1, 1), &a, sizeof(a));
}

static bool fin(md_gpu_stream_t s, md_render_view_t v, uint32_t mode) {
    gpu_args_t a = base_args(v);
    a.mode = mode;
    return md_gpu_launch(s, v->r->k_finalize, md_gpu_grid(1, 1, 1), &a, sizeof(a));
}

/* The state lists, for the masks: clusters with a state bit in the frustum,
   then their elements with one, occluded or not */
static bool run_state_lists(md_gpu_stream_t s, md_render_view_t v, uint32_t cluster_work, bool splines) {
    md_render_ctx_t r = v->r;
    return pass(s, v, r->k_cull_clusters, 3, cluster_work, 0) && fin(s, v, 31) &&
           pass(s, v, r->k_cull, 3, 0, C_GRID_CST) && (!splines || pass(s, v, r->k_cull_heavy, 3, 0, C_GRID_CST)) && fin(s, v, 32);
}

static bool run_raster_small(md_gpu_stream_t s, md_render_view_t v, uint32_t phase) {
    gpu_args_t a = base_args(v);
    a.mode = phase;
    if (!md_gpu_launch_indirect(s, v->r->k_raster_small, CTR(v, C_GRID_SMALL + (phase - 1) * 4), &a, sizeof(a))) return false;
    /* the small clusters' blocks: spheres', capsules' (each kernel of its kind alone: md_render.slang, raster_clusters_k) */
    return md_gpu_launch_indirect(s, v->r->k_raster_spheres, CTR(v, C_GRID_CR + (phase - 1) * 4), &a, sizeof(a)) &&
           md_gpu_launch_indirect(s, v->r->k_raster_tiny, CTR(v, C_GRID_CRT + (phase - 1) * 4), &a, sizeof(a)) &&
           md_gpu_launch_indirect(s, v->r->k_raster_capsules, CTR(v, C_GRID_CRC + (phase - 1) * 4), &a, sizeof(a)) &&
           (!v->msh_on || md_gpu_launch_indirect(s, v->r->k_raster_meshlets, CTR(v, C_GRID_MSW + (phase - 1) * 4), &a, sizeof(a)));
}

/* The index buffer of the triangles a phase draws, or of the transparent ones (phase 3) */
static bool run_triangles_index(md_gpu_stream_t s, md_render_view_t v, uint32_t phase) {
    gpu_args_t a = base_args(v);
    a.mode = phase;
    return md_gpu_launch_indirect(s, v->r->k_tri_index, CTR(v, C_GRID_TRI + (phase - 1) * 4), &a, sizeof(a));
}

/* Phase 1 clears; phase 2 adds. The compute raster's result goes in first, as
   depth and ids, then each kind in one indirect draw whose instance count the
   cull wrote. The CPU's cost is independent of the number of batches. */
/* Each hardware kind's draws (hw_kind's order: spheres, capsules, splines, polygons, triangles): its pipelines
   (offsets in programs_t), the index buffer its proxies take (spheres and triangles none, capsules the quad's, splines
   and polygons a box's), its indirect commands (the raster's of phase 1, the next phase's `stride` words on, and the
   state lists'), its lists (md_render.slang's Args.list) and its face culling (the quads: one face, none) */
enum { IDX_NONE, IDX_QUAD, IDX_BOX };
typedef struct kind_draw_t {
    size_t        vis, depth, mask;
    uint32_t      index;
    uint32_t      cmd, stride, state_cmd;
    uint32_t      list, mask_list;
    md_gpu_cull_t cull;
} kind_draw_t;
static const kind_draw_t kind_draws[HW_KINDS] = {
    { offsetof(programs_t, sphere_vis),   offsetof(programs_t, sphere_depth),   offsetof(programs_t, sphere_mask),   IDX_NONE, C_CMD,   8, C_STCMD,   0, 2, MD_GPU_CULL_NONE },
    { offsetof(programs_t, capsule_vis),  offsetof(programs_t, capsule_depth),  offsetof(programs_t, capsule_mask),  IDX_QUAD, C_ICMD,  5, C_STICMD,  1, 3, MD_GPU_CULL_NONE },
    { offsetof(programs_t, spline_vis),   offsetof(programs_t, spline_depth),   offsetof(programs_t, spline_mask),   IDX_BOX,  C_ICMDS, 5, C_STICMDS, 4, 5, MD_GPU_CULL_BACK },
    { offsetof(programs_t, polygon_vis),  offsetof(programs_t, polygon_depth),  offsetof(programs_t, polygon_mask),  IDX_BOX,  C_ICMDP, 5, C_STICMDP, 6, 7, MD_GPU_CULL_BACK },
    { offsetof(programs_t, triangle_vis), offsetof(programs_t, triangle_depth), offsetof(programs_t, triangle_mask), IDX_NONE, C_CMDT,  4, C_STCMDT,  8, 9, MD_GPU_CULL_NONE },
};
static md_gpu_pipeline_t prog_pipe(md_render_ctx_t r, size_t off) { return *(const md_gpu_pipeline_t*)((const char*)&r->prog + off); }

/* One indirect draw of kind k's proxies (its index buffer, if any) by the command at counter word cmd */
static void draw_kind(md_gpu_stream_t s, md_render_view_t v, md_gpu_pipeline_t p, uint32_t k, uint32_t cmd, const gpu_args_t* a) {
    const uint32_t idx = kind_draws[k].index;
    if (idx == IDX_NONE) md_gpu_draw_indirect(s, p, CTR(v, cmd), 1, a, sizeof(*a));
    else md_gpu_draw_indexed_indirect(s, p, idx == IDX_QUAD ? v->quad_idx : v->box_idx, MD_GPU_INDEX_U16, CTR(v, cmd), 1, a, sizeof(*a));
}

static bool run_raster(md_gpu_stream_t s, md_render_view_t v, uint32_t phase, bool compute, const bool has_kind[HW_KINDS]) {
    md_render_ctx_t r = v->r;
    const bool d = v->depth_only;       /* the depth alone: no colour attachment */
    md_gpu_render_desc_t rd = {0};
    rd.color_count       = d ? 0 : 4;
    rd.color[0].texture  = v->t.id;
    rd.color[1].texture  = v->t.normal;                 /* the shaded and the heavy kinds' normals; the resolve's for the rest */
    rd.color[2].texture  = v->t.color;                  /* the shaded kinds' (ShadedOut); alpha 0: the resolve's */
    rd.color[3].texture  = v->t.motion;
    for (int i = 0; i < 4; ++i) {
        rd.color[i].load  = phase == 1 ? MD_GPU_LOAD_CLEAR : MD_GPU_LOAD;
        rd.color[i].store = MD_GPU_STORE;
    }
    rd.depth.texture     = v->t.depth;
    rd.depth.load        = phase == 1 ? MD_GPU_LOAD_CLEAR : MD_GPU_LOAD;
    rd.depth.store       = MD_GPU_STORE;
    rd.depth.clear_depth = 0.0f;
    rd.label             = phase == 1 ? "md_render.raster1" : "md_render.raster2";
    if (!md_gpu_render_begin(s, &rd)) return false;
    gpu_args_t a = base_args(v);
    md_gpu_draw_state_t ds = {0};
    ds.depth_compare = MD_GPU_COMPARE_GREATER_EQUAL;
    ds.depth_write   = true;
    if (compute) {
        md_gpu_set_draw_state(s, &ds);
        md_gpu_draw_indirect(s, d ? r->merge_depth : r->merge, CTR(v, C_CMDM + (phase - 1) * 4), 1, &a, sizeof(a));
    }
    a.mode = 0;
    for (uint32_t k = 0; k < HW_KINDS; ++k) {
        if (!has_kind[k]) continue;
        const kind_draw_t* K = &kind_draws[k];
        ds.cull = K->cull;
        md_gpu_set_draw_state(s, &ds);
        if (k == 4 && v->msh_on) {
            md_gpu_draw_indirect(s, d ? r->meshlet_depth : r->meshlet_vis, CTR(v, C_CMDMV + (phase - 1) * 4), 1, &a, sizeof(a));
            if (!v->tri_on) continue;
        }
        if (k == 4 && tri_shared(v)) {
            a.list = phase == 1 ? 8 : 17;
            md_gpu_draw_indexed_indirect(s, d ? r->triangle_ix_depth : r->triangle_ix_vis, v->tri_index, MD_GPU_INDEX_U32,
                                         CTR(v, C_ICMDT + (phase - 1) * 5), 1, &a, sizeof(a));
            continue;
        }
        a.list = K->list;
        draw_kind(s, v, prog_pipe(r, d ? K->depth : K->vis), k, K->cmd + (phase - 1) * K->stride, &a);
        if (k == 2) {
            const md_gpu_pipeline_t full = d ? r->spline_full_depth : r->spline_full;
            /* the parts whose sections the buffer did not hold (none, but where the count asked for grew) */
            a.list = 15;
            draw_kind(s, v, full, k, C_ICMDSF + (phase - 1) * 5, &a);
            /* the parts past hw2's entries (its records' list at its most): each made again in its fragments */
            a.list = 16;
            draw_kind(s, v, full, k, C_ICMDSX + (phase - 1) * 5, &a);
        }
    }
    return md_gpu_render_end(s);
}

/* The transparent elements into the K-buffer, after the opaque raster's last
   phase: cleared, then each kind in one indirect draw (the cull's counts and
   C_TRCMD), its fragments tested against the opaque depth (sampled) and their
   (depth, element) inserted. The pass's attachment is never written. */
static bool run_raster_kb(md_gpu_stream_t s, md_render_view_t v, const uint64_t trw[3]) {
    md_render_ctx_t r = v->r;
    if (!md_gpu_memset(s, v->kbuf, 0, (size_t)v->width * v->height * v->kbuf_k * 8u)) return false;
    /* One pass (Args.mode 2), or the fallback's two over the same fragments:
       the depths (3), then each fragment's payload into a slot of its depth (4) */
    const uint32_t first = v->kbuf_split ? 3u : 2u, last = v->kbuf_split ? 4u : 2u;
    for (uint32_t mode = first; mode <= last; ++mode) {
        md_gpu_render_desc_t rd = {0};
        rd.color_count      = 1;
        rd.color[0].texture = v->t.mask;
        rd.color[0].load    = MD_GPU_LOAD;
        rd.color[0].store   = MD_GPU_STORE;
        rd.label            = mode == 2u ? "md_render.raster_kb" : mode == 3u ? "md_render.raster_kb_depths" : "md_render.raster_kb_payloads";
        if (!md_gpu_render_begin(s, &rd)) return false;
        gpu_args_t a = base_args(v);
        a.src  = md_gpu_texture_sampled(v->t.depth);
        a.mode = mode;
        md_gpu_draw_state_t ds = {0};
        for (uint32_t k = 0; k < 3; ++k) {
            if (!trw[k]) continue;
            ds.cull = MD_GPU_CULL_NONE;     /* spheres', capsules' and triangles' proxies: one face */
            md_gpu_set_draw_state(s, &ds);
            a.list = 10 + k;
            if (k == 2 && v->msh_tr) {
                md_gpu_draw_indirect(s, mode == 2u ? r->meshlet_kb : r->meshlet_kb2, CTR(v, C_CMDMV + 8), 1, &a, sizeof(a));
                if (trw[2] == v->msh_trw) continue;
            }
            if (k == 2 && tri_shared(v)) {
                md_gpu_draw_indexed_indirect(s, mode == 2u ? r->triangle_ix_kb : r->triangle_ix_kb2, v->tri_index, MD_GPU_INDEX_U32,
                                             CTR(v, C_ICMDT + 10), 1, &a, sizeof(a));
                continue;
            }
            md_gpu_pipeline_t p = k == 0 ? (mode == 2u ? r->sphere_kb : r->sphere_kb2) : k == 1 ? (mode == 2u ? r->capsule_kb : r->capsule_kb2)
                                                                                         : (mode == 2u ? r->triangle_kb : r->triangle_kb2);
            draw_kind(s, v, p, k == 2 ? 4u : k, C_TRCMD + (k == 0 ? 0u : k == 1 ? 4u : 12u), &a);     /* (k: spheres, capsules, triangles) */
        }
        if (!md_gpu_render_end(s)) return false;
    }
    return true;
}

/* The light kinds' kernel, then a kernel for each heavy kind the frame has:
   splines and polygons together held 255 registers on the 1060 and spilled.
   After a raster (rastered) the light kernel takes only what the raster did
   not shade, spheres and capsules shading there (ShadedOut): triangles, the
   compute raster's pixels, and the heavy kinds' tiles; it is skipped where
   the frame can have none of those. Without one (an appearance's change) it
   takes every pixel. The last pass is left for the caller to mark
   (md_render_debug_pass_hook). */
static const char* run_resolve(md_gpu_stream_t s, md_render_view_t v, const md_render_frame_t* f, bool rastered, bool compute) {
    bool spl = false, poly = false, tri = false;
    /* (the heavy kernels: the raster's depth, the point of the hit it took) */
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        if (!batch_work(&f->batches[i])) continue;
        spl  |= f->batches[i].kind == MD_RENDER_SPLINES;
        poly |= f->batches[i].kind == MD_RENDER_POLYGONS;
        tri  |= f->batches[i].kind == MD_RENDER_TRIANGLES;
    }
    gpu_args_t a = base_args(v);
    a.src    = md_gpu_texture_sampled(v->t.depth);
    a.shaded = md_gpu_texture_sampled(v->t.color);
    a.mode   = rastered ? 0u : 1u;
    const char* last = NULL;
    /* After a raster, polygons are shaded by it (polygon_fs), as spheres and capsules */
    if (rastered) poly = false;
    if (!rastered || tri || spl || poly) {
        md_gpu_grid_t g = md_gpu_grid_for(v->r->k_resolve, v->width, v->height, 1);
        if (!md_gpu_launch(s, v->r->k_resolve, g, &a, sizeof(a))) return NULL;
        last = "resolve";
    } else if (compute) {
        /* only the tiles the compute raster drew in (resolve_small): its pixels, which the raster leaves (merge_fs);
           a group a tile, so many groups taking them in turn (Args.px), which find none where it drew nothing */
        const uint32_t tiles  = ((v->width + 7u) / 8u) * ((v->height + 7u) / 8u);
        const uint32_t groups = tiles < 4096u ? tiles : 4096u;
        gpu_args_t as = a;
        as.px = groups;
        if (!md_gpu_launch(s, v->r->k_resolve_small, md_gpu_grid(groups, 1, 1), &as, sizeof(as))) return NULL;
        last = "resolve small";
    }
    if (spl || poly) {
        /* the heavy ones over the tiles the main one listed (C_TILES): a group
           a tile, so many groups taking them in turn (Args.mode) */
        const uint32_t tiles  = ((v->width + 7u) / 8u) * ((v->height + 7u) / 8u);
        const uint32_t groups = tiles < 4096u ? tiles : 4096u;
        gpu_args_t ah = a;
        ah.mode = groups;
        if (spl) {
            PASS_DONE(last);
            if (!md_gpu_launch(s, v->r->k_resolve_heavy, md_gpu_grid(groups, 1, 1), &ah, sizeof(ah))) return NULL;
            last = "resolve splines";
        }
        if (poly) {
            PASS_DONE(last);
            if (!md_gpu_launch(s, v->r->k_resolve_poly, md_gpu_grid(groups, 1, 1), &ah, sizeof(ah))) return NULL;
            last = "resolve polygons";
        }
    }
    /* The layers last: where one makes more of the pixel than the opaque
       surface, the motion is the layer's (over every kind's resolve) */
    if (v->kbuf_k || v->splat_on) {
        if (last) PASS_DONE(last);
        if (!md_gpu_launch(s, v->r->k_resolve_layers, md_gpu_grid_for(v->r->k_resolve_layers, v->width, v->height, 1), &a, sizeof(a))) return NULL;
        last = "resolve layers";
    }
    return last ? last : "";
}

/* The visible part from the ids; the hidden part by rasterising the state
   lists of the cull without a depth test, so it costs as much as the
   selection and not the system. That raster is of the view unjittered (the
   second ViewData): where the marks are at all, and so their outline, holds
   still while the raster's jitter moves the image (the cull's lists are of
   the jittered frustum, padded by the jitter: they hold the unjittered
   one's). The visible part is the raster's own, jittered with the image. */
static bool run_masks(md_gpu_stream_t s, md_render_view_t v, const md_render_frame_t* f) {
    gpu_args_t a = base_args(v);
    md_gpu_grid_t g = md_gpu_grid_for(v->r->k_mask_visible, v->width, v->height, 1);
    if (!md_gpu_launch(s, v->r->k_mask_visible, g, &a, sizeof(a))) return false;
    a.vd   = v->vd_mask;

    bool has[HW_KINDS] = { false, false, false, false, false };
    bool any = false;
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        const md_render_batch_t* b = &f->batches[i];
        if (b->count && b->points.marks.data) {
            if (culled_kind(b->kind)) has[hw_kind(b->kind)] = any = true;
        }
    }
    if (!any) return true;
    md_gpu_render_desc_t rd = {0};
    rd.color_count      = 1;
    rd.color[0].texture = v->t.mask;
    rd.color[0].load    = MD_GPU_LOAD;
    rd.color[0].store   = MD_GPU_STORE;
    rd.depth.texture    = v->t.depth;     /* not tested: the fragment stage writes depth, which Metal wants an attachment for */
    rd.depth.load       = MD_GPU_LOAD;
    rd.depth.store      = MD_GPU_STORE;
    rd.label            = "md_render.mask";
    if (!md_gpu_render_begin(s, &rd)) return false;
    md_gpu_draw_state_t ds = {0};
    ds.depth_compare = MD_GPU_COMPARE_ALWAYS;
    a.mode = 1;
    for (uint32_t k = 0; k < HW_KINDS; ++k) {
        if (!has[k]) continue;
        const kind_draw_t* K = &kind_draws[k];
        ds.cull = K->cull;
        md_gpu_set_draw_state(s, &ds);
        a.list = K->mask_list;
        draw_kind(s, v, prog_pipe(v->r, K->mask), k, K->state_cmd, &a);
    }
    return md_gpu_render_end(s);
}

static void record_stats(md_gpu_stream_t s, md_render_view_t v, const md_render_frame_t* f, uint64_t elements, uint32_t clusters, bool refitted) {
    /* the slot not pending, else the oldest */
    uint32_t best = 0;
    for (uint32_t i = 0; i < STAT_SLOTS; ++i) {
        if (!v->stats[i].pending) { best = i; break; }
        if (v->stats[i].raster < v->stats[best].raster) best = i;
    }
    if (!v->stats[best].host.gpu) v->stats[best].host = md_gpu_malloc(s, MD_GPU_MEM_HOST_READ, C_COUNT * 4u);
    if (!v->stats[best].host.cpu) return;
    md_gpu_copy(s, v->stats[best].host.gpu, v->counters, C_COUNT * 4u);
    /* the residency's chosen: its header and list (and the raster's keys, by slot) */
    v->stats[best].res = false;
    if (v->res_on && v->res_mem) {
        const size_t bytes = (size_t)(4u + 2u * MD_RENDER_RESIDENT_CAP) * 4u;
        if (!v->stats[best].res_host.gpu) v->stats[best].res_host = md_gpu_malloc(s, MD_GPU_MEM_HOST_READ, bytes);
        if (f->batch_count > v->stats[best].res_keys_cap) {
            if (v->stats[best].res_keys) md_free(v->r->alloc, v->stats[best].res_keys, v->stats[best].res_keys_cap * sizeof(uint64_t));
            v->stats[best].res_keys = md_alloc(v->r->alloc, f->batch_count * sizeof(uint64_t));
            v->stats[best].res_keys_cap = v->stats[best].res_keys ? f->batch_count : 0;
        }
        if (v->stats[best].res_host.cpu && v->stats[best].res_keys) {
            md_gpu_copy(s, v->stats[best].res_host.gpu, v->res_mem, 16u);
            md_gpu_copy(s, v->stats[best].res_host.gpu + 16u, v->res_mem + (RES_HEAD + 4u * MD_RENDER_RESIDENT_CAP) * 4u, bytes - 16u);
            for (uint32_t i = 0; i < f->batch_count; ++i) v->stats[best].res_keys[i] = f->batches[i].key;
            v->stats[best].res_nkeys = f->batch_count;
            v->stats[best].res = true;
        }
    }
    v->stats[best].sync     = md_gpu_stream_record(s);
    v->stats[best].pending  = true;
    v->stats[best].raster   = v->raster_count;
    v->stats[best].elements = elements;
    v->stats[best].clusters = clusters;
    v->stats[best].refitted = refitted;
    memcpy(v->stats[best].caps, v->list_cap, sizeof(v->list_cap));
}

void md_render_view_set_resident_budget(md_render_view_t v, uint64_t elements) {
    if (v) v->res_budget = elements;
}

bool md_render_view_residents(md_render_view_t v, md_render_resident_t* out, uint32_t cap, uint32_t* out_count, uint32_t* out_raster) {
    if (!v) return false;
    int best = -1;
    for (uint32_t i = 0; i < STAT_SLOTS; ++i) {
        if (!v->stats[i].res || v->stats[i].raster <= v->res_returned) continue;     /* (returned as stats or not)*/
        if (!md_gpu_sync_is_complete(v->stats[i].sync)) continue;
        if (best < 0 || v->stats[i].raster > v->stats[best].raster) best = (int)i;
    }
    if (best < 0) return false;
    const uint32_t* h = (const uint32_t*)v->stats[best].res_host.cpu;
    const uint32_t  n = h[1] < MD_RENDER_RESIDENT_CAP ? h[1] : MD_RENDER_RESIDENT_CAP;
    uint32_t m = 0;
    for (uint32_t j = 0; j < n && m < cap && out; ++j) {
        const uint32_t slot = h[4u + 2u * j], word = h[5u + 2u * j];
        if (slot >= v->stats[best].res_nkeys) continue;
        out[m].key      = v->stats[best].res_keys[slot];
        out[m].instance = word;
        out[m].px       = 0.0f;
        ++m;
    }
    if (out_count) *out_count = m;
    if (out_raster) *out_raster = v->stats[best].raster;
    v->res_returned = v->stats[best].raster;
    return true;
}

bool md_render_view_stats(md_render_view_t v, md_render_stats_t* out) {
    if (!v || !out) return false;
    int best = -1;
    for (uint32_t i = 0; i < STAT_SLOTS; ++i) {
        if (!v->stats[i].pending || !md_gpu_sync_is_complete(v->stats[i].sync)) continue;
        if (v->stats[i].raster <= v->stats_returned) { v->stats[i].pending = false; continue; }
        if (best < 0 || v->stats[i].raster > v->stats[best].raster) best = (int)i;
    }
    if (best < 0) return false;
    const uint32_t* c = (const uint32_t*)v->stats[best].host.cpu;
    memset(out, 0, sizeof(*out));
    out->elements    = v->stats[best].elements;
    out->hidden      = c[C_HIDDEN];
    out->outside     = c[C_OUTSIDE];
    out->faded       = c[C_LOD];
    out->occluded    = c[C_OCCLUDED];
    out->hardware[0] = c[C_HW1] + c[C_HW1 + 1] + c[C_HWS1] + c[C_HWP1] + c[C_HWT1];
    out->hardware[1] = c[C_HW2] + c[C_HW2 + 1] + c[C_HWS2] + c[C_HWP2] + c[C_HWT2];
    out->compute[0]  = c[C_SMALL1] + c[C_CRE1];
    out->compute[1]  = c[C_SMALL2] + c[C_CRE2];
    out->blocks[0]   = c[C_CR1] + c[C_CRC1] + c[C_CRT1];
    out->blocks[1]   = c[C_CR2] + c[C_CRC2] + c[C_CRT2];
    out->visible_set = c[C_VSET];
    out->clusters             = v->stats[best].clusters;
    out->clusters_expanded[0] = c[C_CVIS1];
    out->clusters_expanded[1] = c[C_CVIS2];
    out->clusters_occluded    = c[C_CL_OCC];
    out->triangle_vertices    = c[C_TRIV];
    out->meshlets[0]          = c[C_MSW1] + c[C_MSW2];
    out->meshlets[1]          = c[C_MHW1] + c[C_MHW2];
    out->meshlets[2]          = c[C_MTR];
    out->refitted             = v->stats[best].refitted;
    out->raster      = v->stats[best].raster;
    uint64_t need[L_COUNT];
    list_needs(need, c);
    /* hw2's overflow is drawn from hw2x (without records): lost only past hw2x's own entries */
    for (int k = 0; k < L_COUNT; ++k) if (k != L_HW2B && k != L_HW2 && need[k] > v->stats[best].caps[k]) out->dropped += need[k] - v->stats[best].caps[k];
    /* A list at its most and short, told once a view: it will not grow to what the scene asks */
    {
        static const char* names[L_COUNT] = { "cluster entries", "state cluster entries", "hardware spheres", "hardware capsules",
            "state spheres", "state capsules", "small elements", "spline parts", "state spline parts", "polygons", "state polygons",
            "spline records", "spline boxes", "tiles", "triangles", "state triangles", "transparent spheres", "transparent capsules",
            "transparent triangles", "spline parts without sections", "small sphere blocks", "small capsule blocks", "spline parts without records",
            "tiny element blocks", "triangle indices", "triangle ids", "small meshlets", "hardware meshlets", "transparent meshlets" };
        _Static_assert(sizeof(names) / sizeof(names[0]) == L_COUNT, "md_render: a list without a name");
        for (int k = 0; k < L_COUNT; ++k) {
            const uint32_t cap = v->stats[best].caps[k];
            if (k == L_HW2B || need[k] <= cap || cap < v->list_max[k] || (v->list_warned & (1u << k))) continue;
            v->list_warned |= 1u << k;
            if (k == L_HW2) MD_LOG_INFO("md_render: %llu spline parts asked for, records for at most %u: the rest drawn without (slower)",
                                        (unsigned long long)need[k], cap);
            else            MD_LOG_ERROR("md_render: %llu %s asked for, at most %u held: the rest are not drawn",
                                         (unsigned long long)need[k], names[k], cap);
        }
    }
    out->list_bytes  = v->list_mem_cap;
    v->stats_returned = out->raster;
    for (uint32_t i = 0; i < STAT_SLOTS; ++i) if (v->stats[i].raster <= v->stats_returned) v->stats[i].pending = false;
    return true;
}

static void store_raster_meta(md_render_view_t v, const md_render_frame_t* f) {
    md_allocator_i* a = v->r->alloc;
    if (v->raster_meta) md_free(a, v->raster_meta, v->raster_meta_count * sizeof(pick_meta_t));
    v->raster_meta = NULL;
    v->raster_meta_count = f->batch_count;
    if (!f->batch_count) return;
    v->raster_meta = md_alloc(a, f->batch_count * sizeof(pick_meta_t));
    if (!v->raster_meta) { v->raster_meta_count = 0; return; }
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        v->raster_meta[i].key   = f->batches[i].key;
        v->raster_meta[i].kind  = (uint32_t)f->batches[i].kind;
        v->raster_meta[i].count = f->batches[i].count;
    }
}

/* The set of programs the frame's batches need (ATTR_OFFSETS: bit 0 any with attribute offsets or sets, bit 1 any
   in copies) in use, made the first time. Without, the shaders have no trace of them: a path for the offsets, never
   taken, cost licorice on H1N1 1.2 to 1.7% (the raster kernels' registers); the copies' transforms' product 2% */
static bool programs_use(md_render_ctx_t r, const md_render_frame_t* f) {
    uint32_t want = 0;
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        if (f->batches[i].attr_offset || batch_sets(&f->batches[i]) > 1) want |= 1u;
        if (copies_composed(&f->batches[i])) want |= 2u;
    }
    if (want == r->set_in_use) return true;
    r->sets[r->set_in_use] = r->prog;
    if (!r->have_set[want]) {
        if (!create_programs(r, want)) {
            programs_destroy(&r->prog);
            r->prog = r->sets[r->set_in_use];
            return false;
        }
        r->sets[want] = r->prog;
        r->have_set[want] = true;
    } else {
        r->prog = r->sets[want];
    }
    r->set_in_use = want;
    return true;
}

static bool view_draw(md_gpu_stream_t s, md_render_view_t v, const md_render_frame_t* f, md_render_status_t* out);

/* ---- Aggregates (md_render_batch_t.aggregate_px; md_render.slang's agg_* and splat_*): per aggregating batch (the
   first over its instances: a lead; the others follow it) its groups' words in agg_mem; the groups cull_copies
   decides are drawn as Gaussian splats (run_splats) into a layer of their own (targets.layers) */
static bool aggregates(const md_render_batch_t* b) {
    return b->aggregate_px > 0.0f && inst_grouped(b) && !transparent(b) && b->kind != MD_RENDER_TRIANGLES;
}

/* A lead's colour batch (slot + 1; 0 its own): of the batches over its instances, what is drawn where its aggregate
   (the field) takes over, one without a far band of its own (a level of detail's coarsest, not the atoms or the cartoon
   it stands in for: the cartoon's lipids by their heads, as it shows them), of those the most elements. Its area stays
   the lead's (the most elements: the densest) */
static uint32_t agg_color_of(const md_render_frame_t* f, const md_render_view_t v, uint32_t lead) {
    uint32_t best = lead;
    for (uint32_t j = lead; j < f->batch_count; ++j) {
        if (v->agg_lead[j] != lead) continue;
        const md_render_batch_t* bj = &f->batches[j];
        const md_render_batch_t* bb = &f->batches[best];
        const bool fj = !(bj->fade.mode && bj->fade.out[0] > 0.0f), fb = !(bb->fade.mode && bb->fade.out[0] > 0.0f);
        if (fj && (!fb || bj->count > bb->count)) best = j;
    }
    return best == lead ? 0u : best + 1u;
}

/* The frame's aggregating batches and their memory. False: out of memory */
static bool agg_setup(md_gpu_stream_t s, md_render_view_t v, const md_render_frame_t* f) {
    v->agg_n = 0;
    const bool on = g_root_cull && !f->depth_only && !(v->dbg_options & MD_RENDER_DEBUG_NO_OCCLUSION);
    uint32_t n = 0;
    for (uint32_t i = 0; on && i < f->batch_count; ++i) n += aggregates(&f->batches[i]) ? 1u : 0u;
    if (!n) return true;
    md_allocator_i* a = v->r->alloc;
    const uint32_t need = f->batch_count;
    if (need > v->agg_arr_cap) {
        const uint32_t cap = need + need / 2u;
        uint32_t* src = md_realloc(a, v->agg_src, v->agg_arr_cap * sizeof(uint32_t), cap * sizeof(uint32_t));
        if (src) v->agg_src = src;
        uint32_t* grp = src ? md_realloc(a, v->agg_groups, v->agg_arr_cap * sizeof(uint32_t), cap * sizeof(uint32_t)) : NULL;
        if (grp) v->agg_groups = grp;
        size_t* off = grp ? md_realloc(a, v->agg_off, v->agg_arr_cap * sizeof(size_t), cap * sizeof(size_t)) : NULL;
        if (off) v->agg_off = off;
        uint32_t* lead = off ? md_realloc(a, v->agg_lead, v->agg_arr_cap * sizeof(uint32_t), cap * sizeof(uint32_t)) : NULL;
        if (!lead) return false;     /* (out of memory: what was reallocated is kept; the cap is the old one's, which
                                         the arrays all hold at least) */
        v->agg_lead = lead;
        v->agg_arr_cap = cap;
    }
    n = 0;
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        const md_render_batch_t* b = &f->batches[i];
        v->agg_lead[i] = UINT32_MAX;
        if (!aggregates(b)) continue;
        v->agg_lead[i] = i;
        for (uint32_t j = 0; j < i; ++j) {
            const md_render_batch_t* o = &f->batches[j];
            if (v->agg_lead[j] == j && o->transform == b->transform && o->transform_gpu == b->transform_gpu &&
                o->transform_count == b->transform_count && o->coord_set == b->coord_set && o->coord_set_count == b->coord_set_count) {
                v->agg_lead[i] = j;
                break;
            }
        }
        n += v->agg_lead[i] == i ? 1u : 0u;
    }
    /* each set's lead the batch of the most elements: its field deposit's area the densest's (a cartoon's lipid by its
       tubes' points, not its head's one sphere); its colours agg_color_of's */
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        if (v->agg_lead[i] != i) continue;
        uint32_t best = i;
        for (uint32_t j = i + 1; j < f->batch_count; ++j)
            if (v->agg_lead[j] == i && f->batches[j].count > f->batches[best].count) best = j;
        if (best == i) continue;
        for (uint32_t j = i; j < f->batch_count; ++j) if (v->agg_lead[j] == i) v->agg_lead[j] = best;
    }
    size_t words = 0;
    uint64_t layout = 1469598103934665603ull;
    uint32_t k = 0;
    for (uint32_t i = 0; i < f->batch_count; ++i) {
        if (v->agg_lead[i] != i) continue;
        const uint32_t G = inst_groups(&f->batches[i]);
        v->agg_src[k] = i; v->agg_groups[k] = G; v->agg_off[k] = words * 4u;
        v->agg_px_max = k == 0 || f->batches[i].aggregate_px > v->agg_px_max ? f->batches[i].aggregate_px : v->agg_px_max;
        words += agg_words(G);
        layout = (layout ^ ((uint64_t)i << 32 | G)) * 0x100000001B3ull;
        k++;
    }
    const md_gpu_addr_t old = v->agg_mem;
    if (!gpu_realloc(s, &v->agg_mem, &v->agg_cap, words * 4u)) return false;
    if (v->agg_mem != old || layout != v->agg_layout) {          /* none drawn so yet: the bits clear */
        if (!md_gpu_memset(s, v->agg_mem, 0, words * 4u)) return false;
        v->agg_layout = layout;
        v->agg_valid  = false;
    }
    v->agg_n = n;
    return true;
}

/* The frame's coordinate sets hashed once (sets_hash: its comparisons hash each batch's several times), then drawn */
bool md_render_view_draw(md_gpu_stream_t s, md_render_view_t v, const md_render_frame_t* f, md_render_status_t* out) {
    if (v && f && s && !agg_setup(s, v, f)) return false;
    if (v && f && f->batch_count && f->batches) {
        if (f->batch_count > v->set_hash_cap) {
            uint64_t* h = md_realloc(v->r->alloc, v->set_hash, v->set_hash_cap * sizeof(uint64_t), f->batch_count * sizeof(uint64_t));
            if (h) { v->set_hash = h; v->set_hash_cap = f->batch_count; }
        }
        if (f->batch_count <= v->set_hash_cap) {
            for (uint32_t i = 0; i < f->batch_count; ++i) v->set_hash[i] = sets_hash_of(&f->batches[i]);
            g_sets_hashed.b = f->batches;
            g_sets_hashed.n = f->batch_count;
            g_sets_hashed.h = v->set_hash;
        }
    }
    const bool ok = view_draw(s, v, f, out);
    g_sets_hashed.b = NULL;
    g_sets_hashed.n = 0;
    g_sets_hashed.h = NULL;
    return ok;
}

/* The aggregated groups as Gaussian splats (md_render.slang's splat): projected (a thread a group), binned by tile and
   depth (counted, the counts scanned, scattered) after phase 1, where they are all but opaque made phase 1's
   pyramid's (mode 8); blended front to back a tile a group into their layer at the end (mode 7: blend) */
static bool run_splats(md_gpu_stream_t s, md_render_view_t v, bool blend) {
    const uint32_t tx = (v->width + SPLAT_TILE - 1u) / SPLAT_TILE, ty = (v->height + SPLAT_TILE - 1u) / SPLAT_TILE;
    uint32_t groups = 0;
    for (uint32_t k = 0; k < v->agg_n; ++k) groups += v->agg_groups[k];
    const uint32_t nc = tx * ty * SPLAT_BINS, nb = (nc + 1023u) / 1024u;
    const md_gpu_addr_t cnt = v->splat_mem + (16u + 12u * (md_gpu_addr_t)groups) * 4u;
    gpu_args_t a = base_args(v);
    a.src = md_gpu_texture_sampled(v->t.depth);
    const uint32_t g_all = (v->total_copy_work + 255u) / 256u, g_spl = (groups + 255u) / 256u, g_tiles = tx * ty;
    const uint32_t modes[7] = { 1, 2, 3, 4, 5, 6, 8 }, grids[7] = { g_all, g_spl, nb, 1, nb, g_spl, g_tiles };
    if (v->field_vox && v->field_mem) {
        /* PROTOTYPE: the field marched once, where the splats' occluders are (after phase 1's raster): its layer, its
           occluders for the pyramid, its opaque depth for field_fs; the molecules drawn after it depth-tested against
           it there and in the layers' resolve. Of the groups in it as the raster before decided (this raster's changes
           come in cull_copies, after it): a group turning drawn as both a raster, as the splats were */
        if (blend) return true;
        if (!md_gpu_memset(s, v->field_mem + 24u * 4u, 0, 8u)) return false;     /* field_fs' draw: none unless the march sets it */
        if (!md_gpu_launch(s, v->r->k_field_march, md_gpu_grid(g_tiles < 65535u ? g_tiles : 65535u, 1, 1), &a, sizeof(a))) return false;
        PASS_DONE("field march");
        return true;
    }
    if (blend) {
        a.mode = 7;
        if (!md_gpu_launch(s, v->r->k_splat, md_gpu_grid(g_tiles < 65535u ? g_tiles : 65535u, 1, 1), &a, sizeof(a))) return false;
        PASS_DONE("splats");
        return true;
    }
    if (!md_gpu_memset(s, v->splat_mem, 0, 64u) || !md_gpu_memset(s, cnt, 0, (size_t)nc * 4u)) return false;
    for (uint32_t i = 0; i < 7; ++i) {
        const uint32_t g = grids[i] == 0u ? 1u : grids[i] < 65535u ? grids[i] : 65535u;
        a.mode = modes[i];
        if (!md_gpu_launch(s, v->r->k_splat, md_gpu_grid(g, 1, 1), &a, sizeof(a))) return false;
    }
    PASS_DONE("splats1");
    return true;
}

/* The groups' aggregates (agg_stats): a group each */
static bool agg_run(md_gpu_stream_t s, md_render_view_t v) {
    gpu_args_t a = base_args(v);
    const bool field = v->field_vox != 0u && v->field_mem;
    if (field) {    /* PROTOTYPE: the field's grid (mode 5) before the deposits (mode 1), its bricks after (mode 6) */
        const char* fp = getenv("MDR_FIELD_PX");
        const float fpx = fp ? (float)atof(fp) : 0.0f;
        const char* fbe = getenv("MDR_FIELD_BAND");
        const float fband = fbe ? (float)atof(fbe) : 1.25f;     /* the handover band: from a voxel fband x MDR_FIELD_PX across */
        /* the size classes' (md_render.slang's FIELD_FQ): a molecule handed over where it is MDR_FIELD_MOL_PX pixels
           across (0: off, the voxel's), a voxel then MDR_FIELD_VMAX pixels at most (MDR_FIELD_PX: none earlier than
           the voxel's; more hands the small ones over sooner, a translucent haze the march steps through: 38 to 49 ms
           of the mitochondrion whole at 6 pixels and twice MDR_FIELD_PX) */
        const char* fmp = getenv("MDR_FIELD_MOL_PX");
        const char* fvm = getenv("MDR_FIELD_VMAX");
        const float molpx = fmp ? (float)atof(fmp) : 0.0f, vmax = fvm ? (float)atof(fvm) : fpx;
        uint32_t hw[11] = { v->field_vox, 0u, v->field_groups, 0u, 0u, v->field_tab, 0u, 0u, 0u, 0u, 0u };     /* (header words 11..21) */
        memcpy(&hw[3], &fpx, 4u);
        memcpy(&hw[4], &fband, 4u);
        memcpy(&hw[9], &molpx, 4u);
        memcpy(&hw[10], &vmax, 4u);
        if (!md_gpu_memset(s, v->field_mem, 0, v->field_cap) || !md_gpu_upload(s, v->field_mem + 44u, hw, 44u)) return false;
        a.mode = 5;
        if (!md_gpu_launch(s, v->r->k_agg_stats, md_gpu_grid(1, 1, 1), &a, sizeof(a))) return false;
        const uint32_t gm = (v->total_mol_work + 63u) / 64u, gt = (v->field_tab + 63u) / 64u;
        a.mode = 8;
        if (!md_gpu_launch(s, v->r->k_agg_stats, md_gpu_grid(gm < 65535u ? (gm ? gm : 1u) : 65535u, 1, 1), &a, sizeof(a))) return false;
        a.mode = 9;
        if (!md_gpu_launch(s, v->r->k_agg_stats, md_gpu_grid(gt < 65535u ? gt : 65535u, 1, 1), &a, sizeof(a))) return false;
    }
    a.mode = 1;
    const uint32_t g = v->total_copy_work < 65535u ? (v->total_copy_work ? v->total_copy_work : 1u) : 65535u;
    if (!md_gpu_launch(s, v->r->k_agg_stats, md_gpu_grid(g, 1, 1), &a, sizeof(a))) return false;
    /* the hierarchy, a level at a time (a thread a node, at its first group) */
    const uint32_t gn = (v->total_copy_work + 63u) / 64u, gl = gn == 0u ? 1u : gn < 65535u ? gn : 65535u;
    for (uint32_t m = 2; m <= 4; ++m) {
        a.mode = m;
        if (!md_gpu_launch(s, v->r->k_agg_stats, md_gpu_grid(gl, 1, 1), &a, sizeof(a))) return false;
    }
    PASS_DONE("aggregates");
    v->agg_valid = true;
    return true;
}

static bool view_draw(md_gpu_stream_t s, md_render_view_t v, const md_render_frame_t* f, md_render_status_t* out) {
    if (out) memset(out, 0, sizeof(*out));
    if (!s || !v || !f || !validate(f)) return false;
    if (!programs_use(v->r, f)) return false;
    if (f->depth_only) {
        for (uint32_t i = 0; i < f->batch_count; ++i) {
            if (transparent(&f->batches[i])) {
                MD_LOG_ERROR("md_render: batch %u is transparent; a depth-only frame takes none", i);
                return false;
            }
        }
    }
    if (!v->r->fragment_stores) {
        for (uint32_t i = 0; i < f->batch_count; ++i) {
            if (transparent(&f->batches[i])) {
                MD_LOG_ERROR("md_render: batch %u is transparent; this device's fragment stages cannot write memory, which the K-buffer needs", i);
                return false;
            }
        }
    }

    if (!ensure_batch_cap(v, f->batch_count)) return false;
    bool resized = !(v->t.depth && v->width == f->width && v->height == f->height && v->depth_only == f->depth_only);
    if (!ensure_targets(s, v, f->width, f->height, f->depth_only)) return false;

    change_t c = resized ? CHANGE_RASTER : compare(v, f);
    if (lists_poll(v) && v->has_raster) c = CHANGE_RASTER;     /* a raster lost entries its lists may now hold */
    const bool geometry_same = geometry_unchanged(v, f);
    bool sets_joints = false;
    const bool sets_only     = !geometry_same && geometry_sets_only(v, f, &sets_joints);     /* before the tables are this frame's */
    /* before remember(); not for the coordinate sets alone (molecules made resident: their own coordinates within
       about their template's fit, the copies' bounds and aggregates as they were; a resident set growing a few a
       frame redid both every frame, 20 ms in the mitochondrion) */
    if ((!geometry_same && !sets_only) || !instance_xforms_unchanged(v, f)) v->bbox_valid = false;
    if (!v->bbox_valid || !v->has_raster || f->content[MD_RENDER_CONTENT_APPEARANCE] != v->last.content[MD_RENDER_CONTENT_APPEARANCE])
        v->agg_valid = false;      /* the aggregates' colours too */
    const bool state_changed = v->has_raster && f->content[MD_RENDER_CONTENT_STATE] != v->last.content[MD_RENDER_CONTENT_STATE];
    uint32_t samples = f->samples ? f->samples : 1u;

    bool raster = false, resolve = false, mask = false;
    uint32_t sample = v->sample;
    switch (c) {
    case CHANGE_RASTER:
        raster = resolve = mask = true;
        sample = 0;
        v->settle = v->agg_n ? 3u : 0u;
        break;
    case CHANGE_APPEARANCE:
        resolve = mask = true;
        sample = 0;
        break;
    case CHANGE_STATE:
        mask = true;
        break;
    case CHANGE_NONE:
        if (f->redraw && (f->jitter == MD_RENDER_JITTER_GIVEN || f->jitter == MD_RENDER_JITTER_NONE)) {
            raster = resolve = mask = true;     /* (its sample as it was: the same jitter) */
        } else if (v->settle > 0u) {            /* (the samples begin again from the settled raster) */
            raster = resolve = mask = true;
            sample = 0;
            v->settle -= 1u;
        } else if (f->jitter == MD_RENDER_JITTER_ALWAYS ||
            (f->jitter == MD_RENDER_JITTER_STATIC && v->sample + 1 < samples)) {
            raster = resolve = mask = true;
            sample = v->sample + 1;
        }
        break;
    }

    /* a depth-only frame: what changed is of the raster or of nothing */
    if (f->depth_only) resolve = mask = false;

    const bool occlusion = !(v->dbg_options & MD_RENDER_DEBUG_NO_OCCLUSION);
    const bool compute   = !(v->dbg_options & MD_RENDER_DEBUG_NO_COMPUTE_RASTER) && v->r->atomic_int64;

    if (raster) {
        /* Jitter, in pixels. Sample 0 is pixel centres, so a view drawn once
           (or a test) sees exactly what its camera says. */
        float jx = 0.0f, jy = 0.0f;
        if (f->jitter == MD_RENDER_JITTER_GIVEN) {
            jx = f->jitter_offset[0];
            jy = f->jitter_offset[1];
        } else if (f->jitter != MD_RENDER_JITTER_NONE && sample > 0) {
            jx = halton(sample, 2) - 0.5f;
            jy = halton(sample, 3) - 0.5f;
        }
        float proj[16];
        memcpy(proj, f->camera.proj, sizeof(proj));
        const float ndx = 2.0f * jx / (float)f->width, ndy = -2.0f * jy / (float)f->height;
        for (int col = 0; col < 4; ++col) {
            proj[col * 4 + 0] += ndx * proj[col * 4 + 3];
            proj[col * 4 + 1] += ndy * proj[col * 4 + 3];
        }
        gpu_view_t gv;
        memset(&gv, 0, sizeof(gv));
        float inv_proj[16], inv_view[16];
        if (!mat_inverse(inv_proj, proj) || !mat_inverse(inv_view, f->camera.view)) {
            MD_LOG_ERROR("md_render: singular camera matrix");
            return false;
        }
        put_mat(gv.m[M_VIEW],      f->camera.view);
        put_mat(gv.m[M_PROJ],      proj);
        put_mat(gv.m[M_INV_PROJ],  inv_proj);
        put_mat(gv.m[M_INV_VIEW],  inv_view);
        put_mat(gv.m[M_VIEW_PREV], v->has_raster ? v->raster_view : f->camera.view);
        put_mat(gv.m[M_PROJ_PREV], v->has_raster ? v->raster_proj : f->camera.proj);
        put_mat(gv.m[M_PROJ_CUR],  f->camera.proj);
        {
            /* this view to the previous raster's clip space: the raster's motion (motion_of) */
            float cv[16];
            mat_mul(cv, v->has_raster ? v->raster_view : f->camera.view, inv_view);
            mat_mul(cv, v->has_raster ? v->raster_proj : f->camera.proj, cv);
            put_mat(gv.m[M_CV_PREV], cv);
        }
        gv.viewport.x = (float)f->width;
        gv.viewport.y = (float)f->height;
        gv.viewport.z = 1.0f / (float)f->width;
        gv.viewport.w = 1.0f / (float)f->height;
        gv.dt          = v->has_raster ? (float)(f->time - v->raster_time) : 0.0f;
        gv.ortho       = (f->camera.proj[3] == 0.0f && f->camera.proj[7] == 0.0f && f->camera.proj[11] == 0.0f && f->camera.proj[15] == 1.0f) ? 1u : 0u;
        gv.batch_count = f->batch_count;
        /* The near plane: where the projection's depth is 1 */
        {
            const float* P = f->camera.proj;
            float den = P[10] - P[11];
            gv.near_z = den != 0.0f ? (P[15] - P[14]) / den : 0.0f;
        }
        if (occlusion && !ensure_hiz(s, v)) return false;
        gv.hiz_w           = v->hiz_w;
        gv.hiz_h           = v->hiz_h;
        gv.hiz_levels      = v->hiz_levels;
        gv.occlusion       = occlusion ? 1u : 0u;
        gv.compute_raster  = compute ? 1u : 0u;
        gv.small_px        = md_render_debug_small_px(v);
        gv.jitter_px       = fabsf(jx) > fabsf(jy) ? fabsf(jx) : fabsf(jy);
        gv.spl_stride_px   = g_spl_stride_px;
        gv.jitter_x        = jx;
        gv.jitter_y        = jy;
        gv.occl_min_px     = g_occl_min_px;
        gv.msh_px          = g_msh_px;
        gv.vis_keep        = g_vis_keep;
        v->vd = gv;

        if (!upload_tables(s, v, f, true)) return false;
        const bool refit = !geometry_same;
        gv.total_clusters     = 0;
        gv.total_cluster_work = 0;
        for (uint32_t i = 0; i < f->batch_count; ++i) {
            gv.total_clusters     += batch_clusters(&f->batches[i]) * batch_sets(&f->batches[i]);
            gv.total_cluster_work += batch_clusters(&f->batches[i]) * instance_count(&f->batches[i]);
        }
        gv.total_roots     = v->total_roots;
        gv.total_inst_work = v->total_inst_work;
        gv.root_cull       = g_root_cull && v->total_inst_work ? 1u : 0u;
        gv.root_rec_cap    = v->root_rec_cap;
        gv.root_mem        = v->fate_mem;
        gv.inst_words      = v->inst_words;
        gv.slot_cap        = v->slot_cap;
        gv.copy_off        = v->copy_off;
        gv.copy_rec_cap    = v->copy_rec_cap;
        gv.total_copy_work = v->total_copy_work;
        gv.total_mol_work  = v->total_mol_work;
        gv.igrid           = v->igrid_cells ? v->igrid_mem : 0;
        gv.igrid_cells     = v->igrid_cells;
        gv.igrid_blocks    = v->igrid_blocks;
        gv.refit_mode = refit ? 0u : 1u;
        gv.dbg_probe  = g_raster_probe;
        gv.spl_group  = spline_group_for(v->r->vendor_id);
        gv.spl_order  = g_spline_order;
        v->vd = gv;
        /* The masks' raster (run_masks): the same view unjittered, so the marks,
           and the outline drawn from them, hold still under the jitter */
        {
            gpu_view_t gm = gv;
            float inv_cur[16];
            if (!mat_inverse(inv_cur, f->camera.proj)) {
                MD_LOG_ERROR("md_render: singular camera matrix");
                return false;
            }
            put_mat(gm.m[M_PROJ],     f->camera.proj);
            put_mat(gm.m[M_INV_PROJ], inv_cur);
            gm.jitter_px = 0.0f;
            v->vd_mask = gm;
        }

        uint64_t work[HW_KINDS] = { 0, 0, 0, 0, 0 };
        bool has_kind[HW_KINDS] = { false, false, false, false, false };
        uint64_t trw[3] = { 0, 0, 0 };       /* transparent: spheres, capsules, triangles */
        uint64_t msh[4] = { 0, 0, 0, 0 };    /* meshlets opaque, transparent; their triangle slots (ensure_lists) */
        uint64_t blocks = 0;                 /* the clusters' blocks of 64 (raster_clusters): at most */
        uint64_t blocks_all = 0;             /* ... of every kind culled (the cull's entries) */
        for (uint32_t i = 0; i < f->batch_count; ++i) {
            const md_render_batch_t* b = &f->batches[i];
            uint32_t k = hw_kind(b->kind);
            work[k] += batch_work(b);
            const uint64_t bb = culled_kind(b->kind) ? ((uint64_t)(b->count + 63u) / 64u + batch_clusters(b)) * instance_count(b) : 0u;
            blocks_all += bb;
            if (b->kind == MD_RENDER_SPHERES || b->kind == MD_RENDER_CAPSULES) blocks += bb;
            if (batch_work(b)) has_kind[k] = true;
            if (transparent(b)) trw[k == 4 ? 2 : k] += batch_work(b);
            if (b->kind == MD_RENDER_TRIANGLES && b->style.triangles.meshlets.data && batch_work(b)) {
                const bool t = transparent(b);
                msh[t ? 1 : 0] += (uint64_t)b->style.triangles.meshlets.meshlet_count * instance_count(b);
                msh[t ? 3 : 2] += batch_work(b);
            }
        }
        const uint32_t kbuf_k = (trw[0] || trw[1] || trw[2]) ? (f->layers ? f->layers : 4u) : 0u;
        const bool spl = has_kind[2] || has_kind[3];   /* the heavy twins run */
        const uint32_t total = (uint32_t)(work[0] + work[1] + work[2] + work[3] + work[4]);
        const md_gpu_addr_t list_mem_before = v->list_mem;
        uint32_t caps_before[L_COUNT];
        memcpy(caps_before, v->list_cap, sizeof(caps_before));
        if (!ensure_vis(s, v, f, gv.total_cluster_work, blocks_all)) return false;
        v->res_on = false;
        if (g_root_cull && occlusion) for (uint32_t i = 0; i < f->batch_count; ++i) v->res_on |= f->batches[i].resident_px > 0.0f;
        if (!ensure_lists(s, v, work, blocks_all, blocks, compute, trw, msh, kbuf_k)) return false;
        v->msh_on  = msh[0] || msh[1];
        v->msh_tr  = msh[1] != 0;
        v->msh_trw = msh[3];
        v->tri_on  = work[4] > msh[2] + msh[3];
        /* (its header but the last cut, its histograms, cleared) */
        if (v->res_on && (!v->res_mem || !md_gpu_memset(s, v->res_mem, 0, 12u) || !md_gpu_memset(s, v->res_mem + 16u, 0, (RES_HEAD - 4u) * 4u))) v->res_on = false;
        /* State lists: rebuilt only when the state bits or the geometry
           changed (they do not depend on the camera); their counts and
           commands survive the counters' reset otherwise */
        const bool state_lists = (refit && !sets_only) || state_changed || !v->state_lists_ok || v->list_mem != list_mem_before ||
                                 memcmp(caps_before, v->list_cap, sizeof(caps_before)) != 0;     /* moved, or held fewer */
        if (state_lists) {
            md_gpu_memset(s, v->counters, 0, C_COUNT * 4u);
        } else {
            static const uint32_t keep[][2] = { { C_ST, C_ST + 2 }, { C_CST, C_CST + 1 }, { C_STCMD, C_STCMD + 8 }, { C_GRID_CST, C_GRID_CST + 3 },
                                                { C_STICMD, C_STICMD + 5 }, { C_STS, C_STS + 1 }, { C_STICMDS, C_STICMDS + 5 },
                                                { C_STP, C_STP + 1 }, { C_STICMDP, C_STICMDP + 5 }, { C_STT, C_STT + 1 }, { C_STCMDT, C_STCMDT + 4 } };
            uint32_t w = 0;
            for (size_t i = 0; i < sizeof(keep) / sizeof(keep[0]); ++i) {
                if (keep[i][0] > w) md_gpu_memset(s, CTR(v, w), 0, (keep[i][0] - w) * 4u);
                w = keep[i][1];
            }
            if (w < C_COUNT) md_gpu_memset(s, CTR(v, w), 0, (C_COUNT - w) * 4u);
        }
        if ((refit && (!sets_only || sets_joints)) || v->joints_dirty) {
            if (!joints_mark(s, v, f, sets_only && !v->joints_dirty)) return false;
            v->joints_dirty = false;
        }
        if (compute) {
            /* the compute raster's tiles: none yet (their count is a counter) */
            const uint32_t tiles = ((v->width + 7u) / 8u) * ((v->height + 7u) / 8u);
            md_gpu_memset(s, v->ctile_mem, 0, (size_t)((tiles + 31u) / 32u) * 4u);
        }
        PASS_DONE("setup");

        /* Cluster bounds: refitted when the geometry changed, else only their
           state bits when those did. Not when only the camera moved. */
        md_render_ctx_t r = v->r;
        if ((refit || state_changed) && !pass_per_cluster(s, v, r->k_refit, 0, gv.total_clusters)) return false;
        if (refit || state_changed) PASS_DONE("refit");
        if ((refit || state_changed) && spl && !pass_per_cluster(s, v, r->k_refit_heavy, 0, gv.total_clusters)) return false;
        if ((refit || state_changed) && spl) PASS_DONE("refit heavy");
        if (refit && v->total_roots) {      /* the roots' bounds: their clusters' union, a group each */
            gpu_args_t ar = base_args(v);
            const uint32_t g = v->total_roots < 65535u ? v->total_roots : 65535u;
            if (!md_gpu_launch(s, r->k_refit_roots, md_gpu_grid(g, 1, 1), &ar, sizeof(ar))) return false;
            PASS_DONE("refit roots");
        }
        v->bounds_valid = true;
        /* The copies' bounds (bound_copies), the grouped batches' instances in their grids' order first, for phase
           2's copies' cull, and the aggregates of the groups (agg_stats), which phase 1 draws already. Kept while
           the geometry and the instance transforms are: a template's millions of instances in groups bounded once */
        if (occlusion && gv.root_cull && !v->bbox_valid) {
            /* the grouped batches' instances in their grids' order first (inst_grid), their groups' words
               anew (each the youngest age of its instances') */
            if (v->igrid_cells) {
                const uint32_t blocks = v->igrid_blocks;
                const md_gpu_addr_t ig = v->igrid_mem;
                const md_gpu_addr_t bounds = ig + ((md_gpu_addr_t)((v->igrid_cells + 4u) & ~3u) + ((blocks + 4u) & ~3u) +
                                                   3u * (md_gpu_addr_t)v->total_mol_work + v->inst_words) * 4u;
                if (!md_gpu_memset(s, ig, 0, (size_t)v->igrid_cells * 4u) ||
                    !md_gpu_memset(s, bounds, 0, (size_t)f->batch_count * 32u) ||
                    !pass(s, v, r->k_inst_grid, 1, v->total_mol_work, 0) ||
                    !pass(s, v, r->k_inst_grid, 2, v->total_mol_work, 0) ||
                    !pass(s, v, r->k_inst_grid, 3, 64u * blocks, 0) ||
                    !pass(s, v, r->k_inst_grid, 4, 64u, 0) ||
                    !pass(s, v, r->k_inst_grid, 5, 64u * blocks, 0) ||
                    !pass(s, v, r->k_inst_grid, 6, v->total_mol_work, 0)) return false;
                PASS_DONE("instance grid");
            }
            /* the aggregates of the groups (in the grid's order) before the copies' bounds: their batch's root is
               agg_stats', which bound_copies reads */
            if (v->agg_n && !agg_run(s, v)) return false;
            if (!md_gpu_memset(s, v->fate_mem + (md_gpu_addr_t)v->bbox_off * 4u, 0, (size_t)v->bbox_slots * 64u) ||
                !pass(s, v, r->k_bound_copies, 2, v->total_mol_work, 0)) return false;
            v->bbox_valid = true;
        }
        if (occlusion && gv.root_cull && v->agg_n && !v->agg_valid && !agg_run(s, v)) return false;
        if (v->field_vox && v->field_mem && v->agg_n) {    /* PROTOTYPE: the field's band into its batches (mode 12) */
            gpu_args_t a12 = base_args(v);
            a12.mode = 12;
            if (!md_gpu_launch(s, r->k_agg_stats, md_gpu_grid(1, 1, 1), &a12, sizeof(a12))) return false;
        }

        /* Phase 1: the visible set's entries (cull_clusters), then the
           elements of those in the frustum in their masks; without
           occlusion, every cluster */
        if (occlusion) {
            gpu_args_t a1 = base_args(v);
            a1.mode = 1;
            const md_gpu_addr_t vin_n = v->vis_mem + (v->vis_parity ? 16u : 0u);
            if (!md_gpu_launch_indirect(s, r->k_cull_clusters, vin_n + 4u, &a1, sizeof(a1))) return false;     /* its grid */
        } else {
            /* every cluster: the instances culled whole first (the frustum) */
            if (gv.root_cull && !pass(s, v, r->k_cull_roots, 1, v->total_inst_work, 0)) return false;
            if (!pass(s, v, r->k_cull_clusters, 1, gv.total_cluster_work, 0)) return false;
        }
        v->splat_binned = false;
        if (!fin(s, v, 11)) return false;
        PASS_DONE("clusters1");
        if (!pass(s, v, r->k_cull, 1, 0, C_GRID_CVIS)) return false;
        if (spl) PASS_DONE("cull1");
        if (spl && !pass(s, v, r->k_cull_heavy, 1, 0, C_GRID_CVIS)) return false;
        if (has_kind[2] && !pass(s, v, r->k_spline_records, 1, SPLINE_RECORD_GROUPS * CULL_GROUP, 0)) return false;
        if (!fin(s, v, 12)) return false;
        if (has_kind[2] && !pass(s, v, r->k_spline_sections, 1, SPLINE_RECORD_GROUPS * CULL_GROUP, 0)) return false;
        if (has_kind[2] && spline_order_on() && !pass(s, v, r->k_spline_order, 1, 0, C_GRID_ORD)) return false;
        PASS_DONE(spl ? "cull1 heavy" : "cull1");
        if (compute && !run_raster_small(s, v, 1)) return false;
        if (compute) PASS_DONE("small1");
        const bool tris = has_kind[4] && tri_shared(v) && v->tri_on;
        if (tris && !run_triangles_index(s, v, 1)) return false;
        if (tris) PASS_DONE("triangles1");
        if (!run_raster(s, v, 1, compute, has_kind)) return false;
        PASS_DONE("raster1");

        if (occlusion) {
            /* phase 1's pyramid, then phase 2: every cluster against it (the
               set's ages; what it did not hold and is visible now drawn and
               entered), then the set's entries again (their elements phase 1
               did not draw tested and drawn, the new masks) */
            /* the splats binned (the groups as aggregates before this raster's cull), where all but opaque into the
               pyramid's level 0 (hiz_reduce: what lies behind them culled) */
            v->splat_binned = v->splat_on && run_splats(s, v, false);
            if (v->splat_on && !v->splat_binned) return false;
            if (!build_hiz(s, v)) return false;
            PASS_DONE("hiz");
            /* the instances culled whole first (the frustum, phase 1's pyramid), their ages; the clusters of those
               seen alone then, from cull_roots' records */
            if (gv.root_cull) {
                /* the copies first: each batch's instances' bound in a copy's space, each copy against it (their
                   ages), then the instances of those seen, then the clusters of the instances seen */
                /* (their bounds made before phase 1, kept while the geometry and the instance transforms are: a
                   template's millions of instances in groups bounded once) */
                /* PROTOTYPE (field): the groups that turn into aggregates or back (cull_copies) into it or out (after the
                   occluders' march; before the blend's) */
                const size_t fch = 128u + (((size_t)v->field_tab + 3u) & ~(size_t)3u) * 12u + (size_t)v->field_vox * FIELD_BW * 4u;
                if (v->field_vox && v->field_mem && !md_gpu_memset(s, v->field_mem + fch, 0, 4u)) return false;
                if (!pass(s, v, r->k_cull_copies, 2, v->total_copy_work, 0) || !fin(s, v, 42)) return false;
                if (v->field_vox && v->field_mem) {
                    gpu_args_t a7 = base_args(v);
                    a7.mode = 7;
                    if (!md_gpu_launch(s, r->k_agg_stats, md_gpu_grid(4096, 1, 1), &a7, sizeof(a7))) return false;
                }
                PASS_DONE("copies2");
                if (!pass(s, v, r->k_cull_roots, 2, 0, C_GRID_COPY) || !fin(s, v, 41)) return false;
                /* the resident set chosen of its candidates (one group): the largest that fit the budget */
                if (v->res_on && !pass(s, v, r->k_cull_roots, 3, CULL_GROUP, 0)) return false;
                PASS_DONE("roots2");
                if (!pass(s, v, r->k_cull_clusters, 2, 0, C_GRID_ROOT)) return false;
            } else if (!pass(s, v, r->k_cull_clusters, 2, gv.total_cluster_work, 0)) {
                return false;
            }
            {
                gpu_args_t a5 = base_args(v);       /* the set's entries again: retests, and the new set */
                a5.mode = 5;
                const md_gpu_addr_t vin_n = v->vis_mem + (v->vis_parity ? 16u : 0u);
                if (!md_gpu_launch_indirect(s, r->k_cull_clusters, vin_n + 4u, &a5, sizeof(a5))) return false;
            }
            if (!fin(s, v, 21)) return false;
            PASS_DONE("clusters2");
            if (!pass(s, v, r->k_cull, 4, 0, C_GRID_CVIS + 4)) return false;
            if (spl) PASS_DONE("cull2");
            if (spl && !pass(s, v, r->k_cull_heavy, 4, 0, C_GRID_CVIS + 4)) return false;
            if (has_kind[2] && !pass(s, v, r->k_spline_records, 2, SPLINE_RECORD_GROUPS * CULL_GROUP, 0)) return false;
            if (!fin(s, v, 22)) return false;
            if (has_kind[2] && !pass(s, v, r->k_spline_sections, 2, SPLINE_RECORD_GROUPS * CULL_GROUP, 0)) return false;
            PASS_DONE(spl ? "cull2 heavy" : "cull2");
            if (compute && !run_raster_small(s, v, 2)) return false;
            if (compute) PASS_DONE("small2");
            if (tris && !run_triangles_index(s, v, 2)) return false;
            if (tris) PASS_DONE("triangles2");
            if (!run_raster(s, v, 2, compute, has_kind)) return false;
            PASS_DONE("raster2");
            v->vis_parity ^= 1u;                    /* this raster's set is the next one's */
        } else {
            v->vis_ok = false;                      /* cleared when occlusion is back */
        }
        if (kbuf_k) {
            if (trw[2] > v->msh_trw && tri_shared(v) && !run_triangles_index(s, v, 3)) return false;
            if (!run_raster_kb(s, v, trw)) return false;
            PASS_DONE("raster transparent");
        }
        if (state_lists) {
            if (!run_state_lists(s, v, gv.total_cluster_work, spl)) return false;
            v->state_lists_ok = true;
            PASS_DONE("state lists");
        }
        v->moved = surfaces_moved(v, f);
        v->raster_count++;
        record_stats(s, v, f, total, gv.total_cluster_work, refit);

        v->raster_time = f->time;
        memcpy(v->raster_view, f->camera.view, sizeof(v->raster_view));
        memcpy(v->raster_proj, f->camera.proj, sizeof(v->raster_proj));
        v->jitter[0] = jx;
        v->jitter[1] = jy;
        store_raster_meta(v, f);
    } else if (resolve) {
        if (!upload_tables(s, v, f, false)) return false;
    }
    if (!raster && state_changed) {
        /* Only the state bits changed: refit the clusters' state bits, then
           the state lists from them. Cost: the clusters, and the elements of
           the clusters with a state bit. */
        uint32_t clusters = 0, cwork = 0;
        for (uint32_t i = 0; i < f->batch_count; ++i) {
            clusters += batch_clusters(&f->batches[i]);
            cwork    += batch_clusters(&f->batches[i]) * instance_count(&f->batches[i]);
        }
        const uint32_t one = 1;
        v->vd.refit_mode = one;
        if (!pass_per_cluster(s, v, v->r->k_refit, 0, clusters)) return false;
        PASS_DONE("state refit");
        if (frame_has_heavy(f) && !pass_per_cluster(s, v, v->r->k_refit_heavy, 0, clusters)) return false;
        if (frame_has_heavy(f)) PASS_DONE("state refit heavy");
        md_gpu_memset(s, CTR(v, C_ST), 0, 8u);
        md_gpu_memset(s, CTR(v, C_STS), 0, 4u);
        md_gpu_memset(s, CTR(v, C_STP), 0, 4u);
        md_gpu_memset(s, CTR(v, C_STT), 0, 4u);
        md_gpu_memset(s, CTR(v, C_CST), 0, 4u);
        if (!run_state_lists(s, v, cwork, frame_has_heavy(f))) return false;
        PASS_DONE("state lists");
    }

    if (resolve && !raster && v->agg_n && !v->agg_valid && v->bbox_valid && !agg_run(s, v)) return false;   /* their colours */
    if (raster && v->splat_on && v->splat_binned && !run_splats(s, v, true)) return false;     /* (the raster's depth complete) */
    if (raster && v->splat_on && v->splat_binned && v->field_vox && v->field_mem && v->r->field && !v->depth_only) {
        /* PROTOTYPE: the field where opaque into the targets, as the compute raster's merge (field_fs) */
        md_gpu_render_desc_t rd = {0};
        rd.color_count      = 4;
        rd.color[0].texture = v->t.id;
        rd.color[1].texture = v->t.normal;
        rd.color[2].texture = v->t.color;
        rd.color[3].texture = v->t.motion;
        for (int i = 0; i < 4; ++i) { rd.color[i].load = MD_GPU_LOAD; rd.color[i].store = MD_GPU_STORE; }
        rd.depth.texture    = v->t.depth;
        rd.depth.load       = MD_GPU_LOAD;
        rd.depth.store      = MD_GPU_STORE;
        rd.label            = "md_render.field";
        if (!md_gpu_render_begin(s, &rd)) return false;
        md_gpu_draw_state_t ds = {0};
        ds.depth_compare = MD_GPU_COMPARE_GREATER_EQUAL;
        ds.depth_write   = true;
        md_gpu_set_draw_state(s, &ds);
        gpu_args_t a = base_args(v);
        md_gpu_draw_indirect(s, v->r->field, v->field_mem + 24u * 4u, 1, &a, sizeof(a));   /* (header words 24..27: the march's) */
        if (!md_gpu_render_end(s)) return false;
        PASS_DONE("field targets");
    }
    if (resolve) {
        const char* last = run_resolve(s, v, f, raster, compute);
        if (!last) return false;
        if (last[0]) PASS_DONE(last);
    }
    if (mask && !run_masks(s, v, f)) return false;
    if (mask) PASS_DONE("mask");

    if (!remember(v, f)) return false;
    v->has_raster = true;
    v->dbg_changed = false;
    v->sample     = sample;

    if (out) {
        out->work = (raster ? MD_RENDER_WORK_RASTER : 0u) | (resolve ? MD_RENDER_WORK_RESOLVE : 0u) | (mask ? MD_RENDER_WORK_MASK : 0u);
        out->sample    = sample;
        out->jitter[0] = v->jitter[0];
        out->jitter[1] = v->jitter[1];
    }
    return true;
}

/* ---- Marks ------------------------------------------------------------- */

void md_render_marks_write(uint8_t* dst, size_t count, md_bitset_t state0, md_bitset_t state1) {
    if (!dst) return;
    for (size_t base = 0; base < count; base += 64) {
        const uint64_t w0 = md_bitset_word(state0, (uint32_t)base);
        const uint64_t w1 = md_bitset_word(state1, (uint32_t)base);
        const size_t   n  = count - base < 64 ? count - base : 64;
        for (size_t i = 0; i < n; ++i) dst[base + i] = (uint8_t)(((w0 >> i) & 1u) | (((w1 >> i) & 1u) << 1));
    }
}

void md_render_marks_tag(uint8_t* dst, size_t count, md_bitset_t set, uint32_t tag) {
    if (!dst) return;
    const uint8_t t = MD_RENDER_MARK_TAG(tag), keep = (uint8_t)~MD_RENDER_MARK_TAG(7u);
    for (size_t base = 0; base < count; base += 64) {
        uint64_t w = md_bitset_word(set, (uint32_t)base);
        if (count - base < 64) w &= (1ull << (count - base)) - 1u;
        while (w) {
            const size_t i = base + md_ctz64(w);
            dst[i] = (uint8_t)((dst[i] & keep) | t);
            w &= w - 1u;
        }
    }
}


/* ---- Arrays in pages (md_render_pager_t) ------------------------------------------ */

/* Pages of the same contents share a slot (the constants' first, preset; any other by its hash: a map of what the
   slots hold to them, each slot counted by the pages on it). A slot no page is on any more is free for the next. */
struct md_render_pager_t {
    md_allocator_i*     alloc;
    md_gpu_addr_t       pool, table;
    uint64_t            pool_slots, table_cap;      /* capacities: slots, entries */
    uint64_t            page_bytes, bytes;              /* bytes: the array's, as last written whole */
    uint32_t            pages, nc, slots, written;  /* slots: the pool's used, the constants' first */
    uint32_t            page_shift;
    uint8_t             consts[8];
    md_array(uint32_t)  slot;       /* per page: its slot (UINT32_MAX: none yet) */
    md_array(uint32_t)  refs;       /* per slot: the pages on it */
    md_array(uint64_t)  held;       /* per slot: the key of what it holds (0: a constant's, or free) */
    md_array(uint32_t)  free_slots;
    md_hashmap32_t      by_key;     /* what a slot holds -> the slot */
    md_array(uint32_t)  old;        /* the write's: each page's slot before it */
};

md_render_pager_t* md_render_pager_create(md_allocator_i* alloc) {
    if (!alloc) alloc = md_get_heap_allocator();
    md_render_pager_t* p = md_alloc(alloc, sizeof(*p));
    if (!p) return NULL;
    memset(p, 0, sizeof(*p));
    p->alloc = alloc;
    p->by_key.allocator = alloc;
    return p;
}

static void pager_reset(md_render_pager_t* p, md_gpu_stream_t s) {
    if (p->pool)  md_gpu_free(s, p->pool);
    if (p->table) md_gpu_free(s, p->table);
    p->pool = p->table = 0;
    p->pool_slots = p->table_cap = 0;
    p->pages = p->slots = 0;
    md_array_shrink(p->slot, 0);
    md_array_shrink(p->refs, 0);
    md_array_shrink(p->held, 0);
    md_array_shrink(p->free_slots, 0);
    if (p->by_key.keys) md_hashmap_clear(&p->by_key);
}

void md_render_pager_destroy(md_render_pager_t* p, md_gpu_stream_t s) {
    if (!p) return;
    pager_reset(p, s);
    md_array_free(p->slot, p->alloc); md_array_free(p->refs, p->alloc); md_array_free(p->held, p->alloc);
    md_array_free(p->free_slots, p->alloc); md_array_free(p->old, p->alloc);
    md_hashmap_free(&p->by_key);
    md_free(p->alloc, p, sizeof(*p));
}

/* A slot for new contents: a free one, else the next, the pool grown (doubled) to hold it */
static uint32_t pager_new_slot(md_render_pager_t* p, md_gpu_stream_t s) {
    if (md_array_size(p->free_slots)) return p->free_slots[md_array_pop(p->free_slots)];
    if (p->slots >= p->pool_slots) {
        const uint64_t cap = MD_MAX((uint64_t)p->slots + 1u, MD_MAX(p->pool_slots * 2u, (uint64_t)16));
        const md_gpu_addr_t pool = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, (size_t)(cap * p->page_bytes)).gpu;
        if (!pool) { MD_LOG_ERROR("md_render_pager_write: no pool of %llu bytes", (unsigned long long)(cap * p->page_bytes)); return UINT32_MAX; }
        if (p->pool) {
            md_gpu_copy(s, pool, p->pool, (size_t)((uint64_t)p->slots * p->page_bytes));
            md_gpu_free(s, p->pool);
        }
        p->pool = pool;
        p->pool_slots = cap;
    }
    md_array_push(p->refs, 0u, p->alloc);
    md_array_push(p->held, 0u, p->alloc);
    return p->slots++;
}

/* Page q onto the slot of its contents d (its bytes, the last page's the rest of the array's): a constant's, one
   holding the same, or a new one written. The slot it was on is the caller's to let go of (pager_let_go), after */
static bool pager_place(md_render_pager_t* p, md_gpu_stream_t s, uint32_t q, const uint8_t* d, bool* moved) {
    const uint64_t pb = p->page_bytes, n = MD_MIN(pb, p->bytes - (uint64_t)q * pb);
    uint32_t sl = UINT32_MAX;
    for (uint32_t k = 0; k < p->nc && sl == UINT32_MAX; ++k) {
        uint64_t i = 0;
        while (i < n && d[i] == p->consts[k]) ++i;
        if (i == n) sl = k;
    }
    if (sl == UINT32_MAX) {
        const uint64_t key = (md_hash64(d, (size_t)n, 0x5D1Bu ^ n) >> 2) | 1u;   /* never the map's sentinels */
        const uint32_t* at = md_hashmap_get(&p->by_key, key);
        if (at) {
            sl = *at;
        } else {
            sl = pager_new_slot(p, s);
            if (sl == UINT32_MAX) return false;
            p->held[sl] = key;
            md_hashmap_add(&p->by_key, key, sl);
            md_gpu_upload(s, p->pool + (uint64_t)sl * pb, d, (size_t)n);
            p->written++;
        }
    }
    p->refs[sl]++;
    if (sl != p->slot[q]) { p->slot[q] = sl; *moved = true; }
    return true;
}

/* A page off slot sl (UINT32_MAX: none): free once no page is on it (never a constant's) */
static void pager_let_go(md_render_pager_t* p, uint32_t sl) {
    if (sl == UINT32_MAX || --p->refs[sl] != 0u || sl < p->nc) return;
    md_hashmap_remove(&p->by_key, p->held[sl]);
    p->held[sl] = 0;
    md_array_push(p->free_slots, sl, p->alloc);
}

bool md_render_pager_write(md_render_pager_t* p, md_gpu_stream_t s, const void* data, uint64_t bytes, uint32_t elem_bits,
                           uint32_t page_shift, const uint8_t* consts, uint32_t const_count, md_render_paged_t* out) {
    if (!p || !s || !out || (!data && bytes) || const_count > 8 || page_shift > 24 || !elem_bits || elem_bits > 32 ||
        ((uint64_t)elem_bits << page_shift) % 8u != 0u || (elem_bits == 1u && page_shift < 5)) {
        MD_LOG_ERROR("md_render_pager_write: no pager, stream or output, or pages of %u elements of %u bits are not whole %s",
                     1u << MD_MIN(page_shift, 24u), elem_bits, elem_bits == 1u ? "words" : "bytes");
        return false;
    }
    const uint64_t pb = ((uint64_t)elem_bits << page_shift) / 8u;
    const uint32_t np = (uint32_t)((bytes + pb - 1) / pb);
    /* another shape: a pager anew, its constants' slots preset */
    if (pb != p->page_bytes || np != p->pages || const_count != p->nc || memcmp(consts, p->consts, const_count) != 0) {
        pager_reset(p, s);
        p->page_bytes = pb;
        p->pages = np;
        p->nc = const_count;
        memcpy(p->consts, consts, const_count);
        md_array_resize(p->slot, np, p->alloc);
        for (uint32_t q = 0; q < np; ++q) p->slot[q] = UINT32_MAX;
        for (uint32_t k = 0; k < const_count; ++k) {
            const uint32_t sl = pager_new_slot(p, s);
            if (sl == UINT32_MAX) return false;
            md_gpu_memset(s, p->pool + (uint64_t)sl * pb, consts[k], (size_t)pb);
        }
    }
    /* each page onto the slot of its contents: a constant's, one holding the same, or a new one written; the slots
       it was on let go of after (a page moved onto another's slot keeps it) */
    p->bytes = bytes;
    p->page_shift = page_shift;
    md_array_resize(p->old, np, p->alloc);
    memcpy(p->old, p->slot, (size_t)np * 4u);
    bool moved = false;
    p->written = 0;
    for (uint32_t q = 0; q < np; ++q) {
        if (!pager_place(p, s, q, (const uint8_t*)data + (uint64_t)q * pb, &moved)) return false;
    }
    for (uint32_t q = 0; q < np; ++q) pager_let_go(p, p->old[q]);
    if (np > p->table_cap) {
        if (p->table) md_gpu_free(s, p->table);
        p->table = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, (size_t)np * 4u).gpu;
        p->table_cap = p->table ? np : 0;
        moved = true;
        if (!p->table) { MD_LOG_ERROR("md_render_pager_write: no table of %u pages", np); return false; }
    }
    if (moved && np) md_gpu_upload(s, p->table, p->slot, (size_t)np * 4u);
    out->data = p->pool;
    out->pages = p->table;
    out->page_shift = page_shift;
    out->page_consts = (const_count > 0 && consts[0] == 0x00 ? MD_RENDER_PAGED_SLOT0_ZERO : 0u) |
                       (const_count > 1 && consts[1] == 0xFF ? MD_RENDER_PAGED_SLOT1_ONES : 0u);
    return true;
}

bool md_render_pager_write_pages(md_render_pager_t* p, md_gpu_stream_t s, const uint32_t* pages, uint32_t count,
                                 const void* data, md_render_paged_t* out) {
    if (!p || !s || !out || (count && (!pages || !data)) || !p->page_bytes) {
        MD_LOG_ERROR("md_render_pager_write_pages: no pager written whole before, stream, output, or pages");
        return false;
    }
    const uint64_t pb = p->page_bytes;
    p->written = 0;
    bool moved = false;
    for (uint32_t k = 0; k < count; ++k) {
        const uint32_t q = pages[k];
        if (q >= p->pages) { MD_LOG_ERROR("md_render_pager_write_pages: page %u of %u", q, p->pages); return false; }
        const uint32_t was = p->slot[q];
        if (!pager_place(p, s, q, (const uint8_t*)data + (uint64_t)k * pb, &moved)) return false;
        pager_let_go(p, was);
    }
    /* (only the entries that moved: a page's slot a word of the table) */
    if (moved) {
        for (uint32_t k = 0; k < count; ++k) md_gpu_upload(s, p->table + (uint64_t)pages[k] * 4u, &p->slot[pages[k]], 4);
    }
    out->data = p->pool;
    out->pages = p->table;
    out->page_shift = p->page_shift;
    out->page_consts = (p->nc > 0 && p->consts[0] == 0x00 ? MD_RENDER_PAGED_SLOT0_ZERO : 0u) |
                       (p->nc > 1 && p->consts[1] == 0xFF ? MD_RENDER_PAGED_SLOT1_ONES : 0u);
    return true;
}

bool md_render_pager_write_set(md_render_pager_t* p, md_gpu_stream_t s, md_bitset_t set, uint32_t count, uint32_t page_shift,
                               md_render_paged_t* out) {
    if (!p) return false;
    const size_t words = ((size_t)count + 63) / 64;
    uint64_t* w = md_alloc(p->alloc, MD_MAX(words, (size_t)1) * 8);
    if (!w) return false;
    for (size_t k = 0; k < words; ++k) w[k] = md_bitset_word(set, (uint32_t)(k * 64));
    if (count & 63u) w[words - 1] &= (1ull << (count & 63u)) - 1u;      /* none past count */
    const uint8_t consts[2] = { 0x00, 0xFF };
    const bool ok = md_render_pager_write(p, s, w, ((uint64_t)count + 7) / 8, 1u, page_shift, consts, 2, out);
    md_free(p->alloc, w, MD_MAX(words, (size_t)1) * 8);
    return ok;
}

md_render_pager_stats_t md_render_pager_stats(const md_render_pager_t* p) {
    md_render_pager_stats_t st = {0};
    if (!p) return st;
    st.slots = p->slots - (uint32_t)md_array_size(p->free_slots);      /* in use, the constants' among them */
    st.pages = p->pages;
    st.written = p->written;
    st.pool_bytes = p->pool_slots * p->page_bytes;
    st.all_const = UINT32_MAX;
    for (uint32_t k = 0; k < p->nc && p->pages; ++k) if (p->refs[k] == p->pages) st.all_const = k;
    return st;
}

md_render_targets_t md_render_view_targets(md_render_view_t v) {
    md_render_targets_t t = {0};
    if (v) {
        t = v->t;
        t.raster = v->raster_count;
        t.moved  = v->moved;
    }
    return t;
}

static bool export_dst_ok(const md_render_view_t v, md_gpu_texture_t t, md_gpu_format_t format, const char* what) {
    if (!t) return true;
    const md_gpu_texture_desc_t* d = md_gpu_texture_desc(t);
    if (!d || d->type != MD_GPU_TEX_2D || d->format != format || !(d->usage & MD_GPU_TEX_STORAGE) || d->width != v->width || d->height != v->height) {
        MD_LOG_ERROR("md_render_view_export: %s is to be a 2D STORAGE texture of %u x %u (R32_FLOAT, RGBA8_UNORM, RGBA16_FLOAT: depth, color, surface)",
                     what, v->width, v->height);
        return false;
    }
    return true;
}

bool md_render_view_export(md_gpu_stream_t s, md_render_view_t v, const md_render_export_t* dst) {
    if (!s || !v || !dst) return false;
    if (!v->has_raster) {
        MD_LOG_ERROR("md_render_view_export: the view has not been drawn");
        return false;
    }
    if (v->depth_only && (dst->color || dst->surface)) {
        MD_LOG_ERROR("md_render_view_export: a depth-only view has no colour or surface");
        return false;
    }
    if (!export_dst_ok(v, dst->depth,   MD_GPU_FORMAT_R32_FLOAT,    "depth")  ||
        !export_dst_ok(v, dst->color,   MD_GPU_FORMAT_RGBA8_UNORM,  "color")  ||
        !export_dst_ok(v, dst->surface, MD_GPU_FORMAT_RGBA16_FLOAT, "surface")) return false;
    if (!dst->depth && !dst->color && !dst->surface) return true;
    gpu_args_t a = base_args(v);
    a.src  = md_gpu_texture_sampled(v->t.depth);
    a.mode = (dst->depth ? 1u : 0u) | (dst->color ? 2u : 0u) | (dst->surface ? 4u : 0u);
    if (dst->depth)   a.dst         = md_gpu_texture_storage(dst->depth, 0);
    if (dst->color)   a.out_color   = md_gpu_texture_storage(dst->color, 0);
    if (dst->surface) a.out_surface = md_gpu_texture_storage(dst->surface, 0);
    md_gpu_grid_t g = md_gpu_grid_for(v->r->k_export, v->width, v->height, 1);
    return md_gpu_launch(s, v->r->k_export, g, &a, sizeof(a));
}

void md_render_encode_id(uint32_t batch_index, uint64_t linear, uint32_t out_id[2]) {
    out_id[0] = (uint32_t)(linear & 0xFFFFFFFFu);
    out_id[1] = ((batch_index + 1u) << 20) | (uint32_t)((linear >> 32) & 0xFFFFFu);
}

/* ---- Picking -------------------------------------------------------------------- */

bool md_render_view_pick(md_gpu_stream_t s, md_render_view_t v, uint32_t x, uint32_t y) {
    if (!s || !v || !v->has_raster) return false;
    if (v->depth_only) {
        MD_LOG_ERROR("md_render_view_pick: a depth-only view has no ids");
        return false;
    }
    /* No copy and no sync: the kernel writes its answer into memory the CPU reads, stamped with the request (its
       batches kept by the stamp, the last PICK_SLOTS'). The stream goes on as it was (one small dispatch) */
    if (!v->pick_host.gpu) {
        v->pick_host = md_gpu_malloc(s, MD_GPU_MEM_HOST_READ, 64);
        if (!v->pick_host.cpu) { v->pick_host = (md_gpu_mem_t){0}; return false; }
        memset(v->pick_host.cpu, 0, 64);
    }
    const uint64_t seq = ++v->pick_seq;
    if ((uint32_t)seq == 0u) return false;      /* (stamp 0: none) */
    pick_slot_t* p = &v->picks[seq % PICK_SLOTS];
    md_allocator_i* a = v->r->alloc;
    if (p->meta_count != v->raster_meta_count) {
        if (p->meta) md_free(a, p->meta, p->meta_count * sizeof(pick_meta_t));
        p->meta = v->raster_meta_count ? md_alloc(a, v->raster_meta_count * sizeof(pick_meta_t)) : NULL;
        p->meta_count = p->meta ? v->raster_meta_count : 0;
    }
    if (p->meta_count) memcpy(p->meta, v->raster_meta, p->meta_count * sizeof(pick_meta_t));
    p->seq = seq;
    p->x   = x;
    p->y   = y;

    gpu_args_t args = base_args(v);
    args.px = x;
    args.py = y;
    args.mode = (uint32_t)seq;
    args.pick_out = v->pick_host.gpu;
    md_gpu_grid_t g = { 1, 1, 1 };
    return md_gpu_launch(s, v->r->k_pick, g, &args, sizeof(args));
}

bool md_render_view_pick_result(md_render_view_t v, md_render_pick_t* out) {
    if (!v || !out || !v->pick_host.cpu) return false;
    /* what is there now: whole if its stamps agree (read around the words), newer than the last returned, of a
       request whose batches are still kept */
    volatile const uint32_t* h = (volatile const uint32_t*)v->pick_host.cpu;
    const uint32_t s0 = h[8];
    uint32_t w[8];
    for (int i = 0; i < 8; ++i) w[i] = h[i];
    const uint32_t s1 = h[9];
    if (s0 == 0u || s0 != s1) return false;
    const pick_slot_t* best = &v->picks[s0 % PICK_SLOTS];
    if ((uint32_t)best->seq != s0 || best->seq <= v->pick_returned) return false;
    v->pick_returned = best->seq;
    memset(out, 0, sizeof(*out));
    out->x    = best->x;
    out->y    = best->y;
    out->attr = UINT32_MAX;
    uint32_t slot1 = w[1] >> 20;
    if (slot1 == 0 || slot1 > best->meta_count) return true;   /* background */
    const pick_meta_t* m = &best->meta[slot1 - 1];
    uint64_t linear = ((uint64_t)(w[1] & 0xFFFFFu) << 32) | w[0];
    uint32_t cnt = m->count ? m->count : 1;
    out->key         = m->key;
    out->kind        = (md_render_kind_t)m->kind;
    out->batch_index = slot1 - 1;
    out->instance    = (uint32_t)(linear / cnt);
    out->element     = (uint32_t)(linear % cnt);
    out->id          = w[2];
    out->attr        = w[3];
    memcpy(&out->position[0], &w[4], sizeof(float));
    memcpy(&out->position[1], &w[5], sizeof(float));
    memcpy(&out->position[2], &w[6], sizeof(float));
    memcpy(&out->depth,       &w[7], sizeof(float));
    if (m->kind == MD_RENDER_EXTERNAL) {
        out->id   = out->element;
        out->attr = UINT32_MAX;
    }
    return true;
}

/* ---- Helpers ------------------------------------------------------------------------ */

static uint16_t f32_to_f16(float f) {
    uint32_t x;
    memcpy(&x, &f, 4);
    uint32_t sign = (x >> 16) & 0x8000u;
    int32_t  e    = (int32_t)((x >> 23) & 0xFF) - 127 + 15;
    uint32_t m    = x & 0x7FFFFFu;
    if (((x >> 23) & 0xFF) == 0xFF) return (uint16_t)(sign | 0x7C00u | (m ? 0x200u : 0u));
    if (e >= 31) return (uint16_t)(sign | 0x7C00u);
    if (e <= 0) {
        if (e < -10) return (uint16_t)sign;
        m |= 0x800000u;
        uint32_t shift = (uint32_t)(14 - e);
        uint32_t h = m >> shift;
        if ((m >> (shift - 1)) & 1u) h += 1;     /* round half up */
        return (uint16_t)(sign | h);
    }
    uint32_t h = sign | ((uint32_t)e << 10) | (m >> 13);
    if (m & 0x1000u) h += 1;                       /* round half up; carries into the exponent correctly */
    return (uint16_t)h;
}

void md_render_pack_velocity(const float v[3], uint32_t out[2]) {
    out[0] = (uint32_t)f32_to_f16(v[0]) | ((uint32_t)f32_to_f16(v[1]) << 16);
    out[1] = (uint32_t)f32_to_f16(v[2]);
}

/* md_render.slang's load_normal (F_TRI_OCT), in doubles */
static void oct16_decode(int32_t qx, int32_t qy, double n[3]) {
    double u = qx / 32767.0, w = qy / 32767.0;
    if (u < -1.0) u = -1.0;
    if (w < -1.0) w = -1.0;
    double z = 1.0 - fabs(u) - fabs(w);
    if (z < 0.0) {
        const double ou = u, ow = w;
        u = (1.0 - fabs(ow)) * (ou >= 0.0 ? 1.0 : -1.0);
        w = (1.0 - fabs(ou)) * (ow >= 0.0 ? 1.0 : -1.0);
    }
    const double l = sqrt(u * u + w * w + z * z);
    n[0] = u / l; n[1] = w / l; n[2] = z / l;
}

uint32_t md_render_pack_normal(const float n[3]) {
    double x = n[0], y = n[1], z = n[2];
    const double s = fabs(x) + fabs(y) + fabs(z);
    if (!(s > 0.0)) return 0u;
    x /= s; y /= s; z /= s;
    if (z < 0.0) {
        const double ox = x, oy = y;
        x = (1.0 - fabs(oy)) * (ox >= 0.0 ? 1.0 : -1.0);
        y = (1.0 - fabs(ox)) * (oy >= 0.0 ? 1.0 : -1.0);
    }
    /* of the four codes about it, the one nearest the normal */
    const double fx = floor(x * 32767.0), fy = floor(y * 32767.0);
    int32_t best_x = 0, best_y = 0;
    double best = -2.0;
    for (int i = 0; i < 4; ++i) {
        double cx = fx + (i & 1), cy = fy + (i >> 1);
        cx = cx < -32767.0 ? -32767.0 : cx > 32767.0 ? 32767.0 : cx;
        cy = cy < -32767.0 ? -32767.0 : cy > 32767.0 ? 32767.0 : cy;
        double d[3];
        oct16_decode((int32_t)cx, (int32_t)cy, d);
        const double c = d[0] * n[0] + d[1] * n[1] + d[2] * n[2];
        if (c > best) { best = c; best_x = (int32_t)cx; best_y = (int32_t)cy; }
    }
    return ((uint32_t)best_x & 0xFFFFu) | (((uint32_t)best_y & 0xFFFFu) << 16);
}

/* For md_render_bench: the compiled kernels, by index, with what the driver
   reports of each (registers, ...). False past the last. Not in the header. */
bool md_render_debug_kernel_info(md_render_ctx_t r, uint32_t i, const char** name, md_gpu_kernel_info_t* info) {
    if (!r) return false;
    const struct { const char* n; md_gpu_kernel_t k; } ks[] = {
        { "refit", r->k_refit }, { "cull_clusters", r->k_cull_clusters }, { "cull", r->k_cull }, { "finalize", r->k_finalize },
        { "raster_small", r->k_raster_small }, { "raster_clusters_spheres", r->k_raster_spheres }, { "raster_clusters_capsules", r->k_raster_capsules }, { "raster_clusters_tiny", r->k_raster_tiny }, { "hiz", r->k_hiz }, { "resolve", r->k_resolve },
        { "mask_visible", r->k_mask_visible }, { "export_targets", r->k_export }, { "pick", r->k_pick },
        { "refit_heavy", r->k_refit_heavy }, { "cull_heavy", r->k_cull_heavy }, { "resolve_heavy", r->k_resolve_heavy }, { "resolve_poly", r->k_resolve_poly }, { "spline_order", r->k_spline_order }, { "spline_records", r->k_spline_records }, { "spline_sections", r->k_spline_sections },
        { "refit_roots", r->k_refit_roots }, { "cull_roots", r->k_cull_roots },
        { "bound_copies", r->k_bound_copies }, { "cull_copies", r->k_cull_copies }, { "inst_grid", r->k_inst_grid }, { "agg_stats", r->k_agg_stats }, { "splat", r->k_splat }, { "field_march", r->k_field_march },
    };
    if (i >= sizeof(ks) / sizeof(ks[0])) return false;
    if (name) *name = ks[i].n;
    if (info && !ks[i].k) { memset(info, 0, sizeof(*info)); return true; }   /* not made on this device: no stats */
    return info ? md_gpu_kernel_info(ks[i].k, info) : true;
}

/* The same for the raster pipelines: per stage, what the driver says */
bool md_render_debug_pipeline_info(md_render_ctx_t r, uint32_t i, const char** name, md_gpu_pipeline_info_t* info) {
    if (!r) return false;
    const struct { const char* n; md_gpu_pipeline_t p; } ps[] = {
        { "sphere", r->sphere_vis }, { "capsule", r->capsule_vis }, { "spline", r->spline_vis }, { "spline full", r->spline_full }, { "polygon", r->polygon_vis }, { "triangle", r->triangle_vis },
        { "sphere mask", r->sphere_mask }, { "capsule mask", r->capsule_mask }, { "spline mask", r->spline_mask }, { "polygon mask", r->polygon_mask }, { "triangle mask", r->triangle_mask },
    };
    if (i >= sizeof(ps) / sizeof(ps[0])) return false;
    if (name) *name = ps[i].n;
    if (info && !ps[i].p) { memset(info, 0, sizeof(*info)); return true; }
    return info ? md_gpu_pipeline_info(ps[i].p, info) : true;
}

