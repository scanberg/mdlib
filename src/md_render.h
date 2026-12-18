/*
md_render.h

Rendering of analytic primitives on md_gpu. Replaces md_gl (and retires
md_gfx). Molecular knowledge lives one level up, in md_render_mol.h; this
layer knows shapes, cameras and pixels.

    application        shading, AO, accumulation, tone mapping, UI
         |
    md_render_mol.h    molecules -> batches (bonds by kind, cartoons, ...)
         |
    md_render.h        batches of primitives -> view (visibility buffer,
         |             resolve, masks, picking, lazy rendering)
    md_gpu.h

The model, in full
------------------
  * A BATCH is a set of primitives of one KIND over a stream of POINTS that
    live in the caller's GPU memory, read in place:

        SPHERES     one point each
        CAPSULES    two points: a cylinder between them, round caps
                    (dashed, displaced); or flat ends, tapered (cones),
                    a radius in pixels (lines)
        POLYGONS    3..8 points around: a rounded slab
        SPLINES     chains of control points, swept stadium
        TRIANGLES   three points each: a mesh (isosurfaces), with normals
                    per point or flat, seen from both sides
        EXTERNAL    no primitives: a reserved id range for
                    something the caller renders itself

    Every primitive is exact: raycast, or rasterised as the triangle it
    is; nothing is tessellated. Where a sphere and a capsule are the same
    surface (licorice joints), the sphere wins, whatever the order of the
    batches. Capsules in a periodic cell are drawn between their points'
    nearest images, as halves where those are not the points themselves
    (md_render_capsule_style_t.cell). Not yet: transparency (below).

  * Points carry positions and, optionally, a VELOCITY. Through an optional
    index they also carry ATTRIBUTES (usually per atom): a colour or a palette
    index, two visibility bitsets and MARKS, a byte each of two state bits (an
    application's selection and highlight) and a tag (a highlight's group). A
    primitive is visible when all its points are, and has a state bit when all
    its points have it, with the largest of their tags.

  * A FRAME is the list of batches, a camera, a time stamp and three content
    counters. It is copied at the call. There is no scene graph and no object
    per molecule or per representation.

  * A VIEW owns the targets of one camera. Rasterisation writes depth and a
    64-bit id per pixel; spheres and capsules also shade there (base colour,
    normal, motion), from what the vertex stage fetched once per element.
    The view then RESOLVES the other surfaces by intersecting again the one
    primitive that won each pixel: triangles, spline parts, polygons, and the
    elements a few pixels across that it rasterises in a compute kernel. An
    appearance's change resolves every pixel. Then it makes MASKS of the two
    state bits (visible, and present at all including behind other surfaces),
    with their tags.

  * A view does the least work that keeps its targets correct:

        same batches, camera, size and counters      nothing (or the next
                                                     jittered sample, see below)
        only the STATE counter changed               masks
        only appearance changed                      resolve + masks, sample 0
        anything else                                raster + resolve + masks,
                                                     sample 0

    md_render cannot see writes into the caller's memory: the caller bumps the
    counter of the kind of content it changed. md_render_mol's helpers bump
    them for what they write.

    While nothing changes, successive draws rasterise along a fixed jitter
    sequence and report the sample index, so the caller can accumulate a
    supersampled image until it converges, after which nothing is drawn at
    all. Lazy rendering is how a view behaves, not a mode.

  * Motion is per view, from velocity and time. A view remembers the time,
    camera and instance transforms of its last raster; the displacement of a
    point is velocity * (frame.time - that time). So views drawn at different
    rates (insets, hidden views) are each correct without bookkeeping by the
    caller, and periodic images never streak: a velocity has no image.

  * md_render stops at surfaces. Shading, ambient occlusion, accumulation,
    tone mapping, volumes and overlays belong to the caller. Anything rendered
    by other means merges at the same targets, under an EXTERNAL batch's id.

  * TRANSPARENCY (color.transparency; spheres, capsules and triangles).
    Transparent batches resolve into up to K surface layers per pixel
    (frame.layers), front to back, which the caller shades and composites
    (targets.layers): md_render stops at surfaces here too. They are culled
    with the rest, then rasterised after the opaque surfaces, against their
    depth, into a K-buffer: per pixel the K nearest fragments as (depth,
    element), kept by a cascade of 64-bit atomic maxima, exact up to K
    (without the 64-bit maximum that returns the old value, Metal before
    Apple9: two passes over the same fragments with 32-bit atomics, the
    depths' cascade then each fragment's element into a slot of its depth,
    for the same layers). A
    GROUP (color.group: a representation's batches) is one surface: of a
    group only its nearest fragment at a pixel makes a layer, so a ghost of
    spheres and capsules has no inner layers where they meet. Without a
    group every fragment is a layer. Transparent
    surfaces are not picked, marked or in the ids and depth; the motion is
    theirs where they make the most of a pixel (targets.motion).

  * Ordering and memory follow md_gpu: every call that records GPU work takes
    the stream first, and nothing blocks. A view may resolve, mask or pick
    again from the arrays of the frame it last rasterised, without
    rasterising them again, so those arrays must stay valid and unchanged
    (other than as announced by the counters) until a later draw rasterises
    without them, or the view is destroyed. GPU temp scopes do not fit them.

Conventions
-----------
  World units are the caller's (mdlib: Ångström). Positions, radii and cells
  share them; velocities are world units per time unit of frame.time.

  View space looks down -Z (a right-handed look-at). Matrices are column-major
  float[16]. The projection is reverse Z: depth 1 at the near plane, 0 at the
  far plane, which may be infinite. Clip space follows md_gpu (+Y up, depth
  0..1). Perspective and orthographic projections both work.

  Colours are RGBA8 in a uint32_t, red in the low byte, colour channels
  sRGB-encoded. Bitsets are arrays of uint32_t: bit i is bit (i % 32) of
  word (i / 32).

  A velocity is three IEEE half floats packed in two uint32: x | y << 16,
  then z (high half unused). md_render_pack_velocity writes one.
*/

#ifndef MD_RENDER_H
#define MD_RENDER_H

#include <stdint.h>
#include <stdbool.h>
#include <stddef.h>

#include <core/md_gpu.h>
#include <core/md_bitset.h>

struct md_allocator_i;

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
   Context
   ========================================================================= */

/* Pipelines and kernels shared by every view of one device. Not a global:
   tests render headless on a device of their own. */
typedef struct md_render* md_render_ctx_t;

typedef struct md_render_desc_t {
    struct md_allocator_i* alloc;   /* host allocations; NULL: the default heap */
    const char*            label;
    /* What the pipelines and kernels are compiled on, in parallel (md_executor.h): by md_render_create, and by
       md_render_view_draw the first time a frame needs another set of them (ATTR_OFFSETS), so neither may be called
       from a piece of its loops. Copied: it need not outlive the call. NULL: on the calling thread, one at a time */
    const struct md_executor_t* executor;
} md_render_desc_t;

/* Synchronous and possibly slow (pipeline compilation: from a cold driver cache up to a minute): once, at start-up.
   NULL on failure (logged), including a device without graphics support. */
md_render_ctx_t md_render_create(md_gpu_device_t device, const md_render_desc_t* desc);

/* Every view must already be destroyed. Deferred like md_gpu's pipeline and
   kernel destruction. */
void md_render_destroy(md_render_ctx_t render);

/* =========================================================================
   Points
   =========================================================================

   The vertices of every kind of primitive. Positions (and velocities) are per
   point. Attributes are per attribute index: the point itself unless
   `attr_index` maps points onto another array (usually the atoms of a
   system). Every address but `position` is optional, and 0 has a defined
   meaning: no radius is 0, no colour is white, no palette index is entry 0,
   no visibility bitset is all visible, no marks are none set.

   The marks are the caller's memory, written by it: on unified memory straight
   from the CPU (md_render_marks_write fills a byte array from sets, for that or
   for an upload). md_render reads them when it makes the masks, so bump
   MD_RENDER_CONTENT_STATE when they change, and keep what a frame in flight
   reads unchanged until it is done (md_gpu_temp memory, or an upload). */
#define MD_RENDER_MARK_STATE0     0x01u
#define MD_RENDER_MARK_STATE1     0x02u
#define MD_RENDER_MARK_TAG_SHIFT  2
#define MD_RENDER_MARK_TAG_COUNT  8          /* tags 0 .. 7                         */
#define MD_RENDER_MARK_TAG(tag)   ((uint8_t)(((tag) & 7u) << MD_RENDER_MARK_TAG_SHIFT))

/* An array over indices on the GPU (a set's bits, uint32 words, bit i of
   word i / 32; the marks' bytes), flat or in pages as a VM's: with `pages`,
   pages of 1 << page_shift elements, element i in the slot pages[i >>
   page_shift] of `data`, at (slot << page_shift | i & mask) there. Slots may
   be shared: a page of one value (no marks; all set, none set) stands for
   any number. md_render_paged_write keeps one so, writing the pages that
   changed alone. data 0: absent (its default). */
#define MD_RENDER_PAGED_SLOT0_ZERO 0x1u
#define MD_RENDER_PAGED_SLOT1_ONES 0x2u
typedef struct md_render_paged_t {
    md_gpu_addr_t data;
    md_gpu_addr_t pages;           /* uint32 per page; 0: data flat                   */
    uint32_t      page_shift;      /* with pages: 5..24 (a set's pages whole words)   */
    uint32_t      page_consts;     /* with pages, of a set or the marks: slot 0 holds
                                      zeros (MD_RENDER_PAGED_SLOT0_ZERO), slot 1 ones
                                      (..._SLOT1_ONES), so an element on either is
                                      read from the table alone. The pager sets them */
} md_render_paged_t;

/* Points of copies of templates: repeated structure held once. Point
   first + x (x below `points`, start[count]) is of run r, the last whose start[r] <= x,
   its place in it x - start[r]:
       record     uint4 per run: x its first attribute; z its template (bits
                  0..30; bit 31 the caller's); y, w the caller's
       start      uint32 per run + 1: its first point, less first; ascending
       hint       uint32 per 64 points from first, + 1: the run of point 64 q
       templates  uint4 per template: z its first entry in attrs and types
       attrs      uint32 per entry: its attribute less the run's first (in
                  place of attr_index)
       types      uint32 per entry: its type, an index into radius_table (in
                  place of the radius read per point, where radius_table is
                  given); 0: none. With types_radii: its radius, a float,
                  read with or without radius_table
   Before first and past the runs, points are as without them. */
typedef struct md_render_point_runs_t {
    uint32_t      first;
    uint32_t      count;
    uint32_t      points;          /* the points of the runs: start[count]          */
    md_gpu_addr_t record;
    md_gpu_addr_t start;
    md_gpu_addr_t hint;
    md_gpu_addr_t templates;
    md_gpu_addr_t attrs;
    md_gpu_addr_t types;
    uint32_t      types_radii;     /* 1: `types` holds float radii, not types       */
} md_render_point_runs_t;

typedef struct md_render_points_t {
    uint32_t      count;

    md_gpu_addr_t position;        /* float3, `stride` bytes apart                    */
    uint32_t      stride;          /* multiple of 4; 0: 12                            */
    uint32_t      velocity_stride; /* multiple of 4; 0: 8                             */
    md_gpu_addr_t velocity;        /* packed half3 (see conventions); 0: at rest      */
    md_gpu_addr_t radius;          /* float per point (SPHERES), `radius_stride` bytes
                                      apart; 0: radius 0. With radius_table: uint32
                                      per point instead, an index into the table (past
                                      its count: radius 0). Read only by spheres with
                                      a radius_scale other than 0                     */
    uint32_t      radius_stride;   /* multiple of 4; 0: 4. Points stored as float4
                                      (x, y, z, radius or type): position with stride
                                      16 and radius = position + 12 with stride 16.
                                      2: uint16 types (with radius_table), the
                                      address 2-byte aligned                          */
    uint32_t      radius_by_attr;  /* 1: `radius` per attribute index (attr_index's,
                                      or the runs' attrs), not per point             */
    md_gpu_addr_t radius_table;    /* float per type: the radius of a point is
                                      radius_table[type]; 0: `radius` holds radii     */
    uint32_t      radius_table_count; /* entries                                    */

    uint32_t      attr_count;      /* entries of the attribute arrays; 0: count       */
    md_gpu_addr_t attr_index;      /* uint32 per point not of runs (a point past a
                                      set at its index less its points); 0: the
                                      point itself                                    */
    md_render_paged_t color;         /* uint32 RGBA8 per attribute, COLOR_POINTS      */
    md_gpu_addr_t point_color;     /* SPHERES, COLOR_POINTS: uint32 RGBA8 per point,
                                      read in place of `color` (a point standing for
                                      many attributes: their mean); 0: by attribute */
    md_render_paged_t palette_index; /* uint16 per attribute, COLOR_PALETTE           */
    md_render_paged_t visible[2];  /* sets over the attributes, ANDed; none: all set */
    md_render_paged_t marks;       /* uint8 per attribute: bit 0 state 0, bit 1 state
                                      1, bits 2..4 the tag (MD_RENDER_MARK_*), 5..7
                                      zero; none: none set                           */
    md_render_point_runs_t runs[2]; /* points of copies of templates, two sets (count
                                      0: none), the second's after the first's     */
    struct {                       /* positions packed, read instead of `position`
                                      when words is given: uint32 per point, 10
                                      bits an axis (x low, then y, z) in its
                                      block's box, float4 (min corner, step): x =
                                      box.xyz + q * box.w. Point i is base + i of
                                      three regions, [0, split[0]), [split[0],
                                      split[1]) and [split[1], ...), each of
                                      blocks of 64 from its start: block j of a
                                      region is box[the blocks of the regions
                                      before + j]. vel_box: velocities packed
                                      alike, `velocity` uint32 per point (stride
                                      4) in the boxes of vel_box, same blocks    */
        md_gpu_addr_t words, box;
        uint32_t      base, split[2];
        md_gpu_addr_t vel_box;
    } packed;
} md_render_points_t;

/* The marks of `count` attributes into `dst`: the states from two sets (empty:
   none) and no tag. Then md_render_marks_tag for each set of a tag. */
void md_render_marks_write(uint8_t* dst, size_t count, md_bitset_t state0, md_bitset_t state1);
/* The tag of the attributes of `set` (the later call wins where sets overlap) */
void md_render_marks_tag(uint8_t* dst, size_t count, md_bitset_t set, uint32_t tag);

/* A writer of an array in pages (md_render_paged_t), the caller's to keep
   over the writes of one array: it holds the pool of slots and the table on
   the device, and of each page its slot. Pages of the same contents share a
   slot, as a VM's merged pages: a page of one of the constant byte values
   its constant's, any other the slot holding what it holds (by a 62-bit hash
   of it), or a new one, written. So the molecules of a type, coloured alike,
   hold one copy of their colours, and a write writes the contents no slot
   held before alone (the table if a page moved). A slot no page is on any
   more is reused by a later write; the pool grows as it must (its address
   then changes). Slots in use are never written over, but a reused one is:
   what a frame in flight reads is the caller's to keep (stream-ordered). */
typedef struct md_render_pager_t md_render_pager_t;
md_render_pager_t* md_render_pager_create(struct md_allocator_i* alloc);
void md_render_pager_destroy(md_render_pager_t* p, md_gpu_stream_t s);
/* `bytes` of data, elements of elem_bits (1: a set's bits, 8: the marks), in
   pages of 1 << page_shift elements (a page whole bytes; a set's whole words);
   the constants: byte values whose pages share a slot. The array in *out. */
bool md_render_pager_write(md_render_pager_t* p, md_gpu_stream_t s, const void* data, uint64_t bytes, uint32_t elem_bits,
                           uint32_t page_shift, const uint8_t* consts, uint32_t const_count, md_render_paged_t* out);
/* Pages of an array written whole before (md_render_pager_write, its shape and
   constants), anew: pages[k]'s contents at data + k page_bytes (the last page
   of the array its rest alone), the others kept. A pool that grows moves (out) */
bool md_render_pager_write_pages(md_render_pager_t* p, md_gpu_stream_t s, const uint32_t* pages, uint32_t count,
                                 const void* data, md_render_paged_t* out);
/* A set over [0, count): its words, constants none set and all set */
bool md_render_pager_write_set(md_render_pager_t* p, md_gpu_stream_t s, md_bitset_t set, uint32_t count, uint32_t page_shift,
                               md_render_paged_t* out);
/* What it holds: slots (the constants' among them), pages, bytes of the pool, the pages the last write wrote, and
   the constant every page is on (its index in the write's constants; UINT32_MAX: none, or no pages): an array the
   caller may then not pass at all (no marks, a set all shown) */
typedef struct md_render_pager_stats_t { uint32_t slots, pages, written, all_const; uint64_t pool_bytes; } md_render_pager_stats_t;
md_render_pager_stats_t md_render_pager_stats(const md_render_pager_t* p);

/* =========================================================================
   Batches
   ========================================================================= */

typedef enum md_render_kind_t {
    MD_RENDER_KIND_INVALID = 0,    /* a zero-initialised batch is an error */
    MD_RENDER_SPHERES,
    MD_RENDER_CAPSULES,
    MD_RENDER_POLYGONS,            /* rounded flat polygons: md_render_polygon_style_t */
    MD_RENDER_SPLINES,             /* tubes and ribbons along cubic splines: md_render_spline_style_t */
    MD_RENDER_EXTERNAL,            /* an id range for the caller's own renderer */
    MD_RENDER_TRIANGLES,           /* a triangle mesh: md_render_triangle_style_t */
} md_render_kind_t;

typedef struct md_render_sphere_style_t {
    /* radius = point radius * radius_scale + radius_add; <= 0 is not drawn */
    float radius_scale;
    float radius_add;
    /* index is a SPLINES batch's (its control points' flags masked): a
       sphere at each control point, the tube's stand-in far away (its
       attributes the parts', so a THIN handover between the two is exact) */
    bool  spline_index;
    /* > 0: Gaussian splats, not opaque spheres: each sphere a Gaussian of
       sigma radius / 2.5, its peak opacity 1 - e^(-splat radius) (per
       Angstrom: the coverage of what it stands for grows with its size).
       Not rastered: accumulated along each pixel's ray, nearest first, up
       to the opaque surface, into a transparent layer (targets.layers, the
       last, its depth negated; md_compose lights it as a cloud). Not in the
       ids (not picked); not in a depth-only frame. Sparse geometry far away */
    float splat;
} md_render_sphere_style_t;

typedef struct md_render_capsule_style_t {
    /* Radius of every capsule, times its own scale when `radius_scale` is
       given (a weak bond fading out; <= 0 hides it). Round caps: capsules
       join smoothly at a point. */
    float           radius;
    md_gpu_addr_t   radius_scale;  /* float per capsule, optional                      */

    /* Dashed (dash_length > 0): flat-ended cylinders of the radius between
       the spheres at its points (dash_ends: of radius point radius *
       radius_scale + radius_add, those a representation draws there),
       from where their rim meets each sphere, so that none is hidden or cut
       by one (md_gl's); zero dash_ends: from the points. Given by lengths,
       never by a count: as many dashes as come closest, at least two,
       stretched alike to fill the length. Nothing where not half a dash is
       left between the spheres. Only the hardware
       raster draws them (no compute raster for small ones). dash_length 0:
       solid. */
    float           dash_length;
    float           gap_length;
    md_render_sphere_style_t dash_ends;

    /* Displaced (offset != 0): each capsule moved off its points by
       `offset` times its radius, perpendicular to it, along its side: the
       line of `side` (float4 per capsule, xyz, in the points' space; 0: no
       side) weighed by its length against the line perpendicular to the
       capsule and the view, of weight 1/50, the two averaged as lines (by
       their doubled angles about the axis), the result towards `side`.
       So a side of length 1 holds, a short one turns smoothly towards
       facing the view, and none faces it. The thinner sticks of a multiple
       bond: batches over the same capsules and sides, the offset of either
       sign (md_gl's double and triple bonds).
       The ends of a displaced capsule pulled in: by its displacement times
       the miter of each end, side.w as two halves (packHalf2x16, the first
       end's low; 1 / tan of half the angle there, where a neighbour
       displaced alike meets it; 0: none), and by `trim` of its length;
       together at most four fifths of it. The dashed partners of
       delocalized bonds (md_gl's), an inner outline of their group. */
    float           offset;
    md_gpu_addr_t   side;
    float           trim;

    /* Shaped: cylinders and cones, and lines as wide on screen all along.
       `flat`: flat ends, not round (cylinders, truncated cones; the sharp
       edges of an arrow). `tapered`: the radius at the second point is
       end_radius (times the capsule's radius_scale, as the first's): a
       truncated cone, a cone where it is 0; with round ends the hull of
       the two balls. `radius_px` > 0: instead of the radii, at each end the
       world radius of that many pixels at its depth, so that a capsule is as
       wide on screen all along (a cell's edges; round ends close the joints
       of a polyline); a capsule that reaches past the near plane is cut
       short there. Not tapered. The radius_scale, the instance's scale and
       a fade's shrink multiply either. Not dashed or displaced. Only the
       hardware raster draws them (no compute raster for small ones). */
    bool            flat;
    bool            tapered;
    float           end_radius;
    float           radius_px;

    /* Periodic (cell != 0): the periodic cell of the points, nine floats in
       GPU memory, in the points' space: ax, bx, by, cx, cy, cz (its columns
       a, b, c, a along x and b in the xy plane, as md_unitcell_t has them)
       and 1/ax, 1/by, 1/cz (0: not periodic along that axis); md_render_mol
       writes them with its update. Each capsule is taken between its
       points' nearest images (c, then b, then a taken off its difference as
       often as they fit). Where those are not the points themselves (a bond
       across the boundary, between atoms wrapped to opposite faces) it is
       drawn as a half: `half` 0 from its first point, 1 from its second, to
       the middle of the capsule to the other's nearest image, its round end
       there. A half is coloured, displaced, trimmed and faded as that whole
       capsule; dashed, it has dashes of its own. Half 0 draws a capsule
       whose points are each other's nearest images whole, half 1 draws it
       not at all: two batches over the same capsules, half 0 and half 1,
       draw each whole or as its two halves. Not shaped. */
    md_gpu_addr_t   cell;
    uint32_t        half;

    /* Joints (joint_key != 0): the key of a SPHERES batch over the same points
       (no index), of radius_add equal to this batch's radius and no
       radius_scale, whose spheres are the round ends of these capsules: a
       licorice's atoms. Where a capsule of this batch is shown (visible, as
       its id and points are) its round ends at its points pick, mark and
       resolve as those spheres, and those spheres are not drawn: each joint
       is drawn once, by the sticks meeting there, and an atom without a stick
       shown is drawn as its sphere. Solid capsules only, not displaced,
       shaped, faded or with a radius_scale, and with as many instances as
       the spheres; otherwise, or when no such batch is in the frame, nothing. */
    uint64_t        joint_key;
} md_render_capsule_style_t;

/* SPLINES: a profile swept along a uniform cubic B-spline through control
   points, for cartoons, nucleic acid backbones, lipid tails and the like.
   The profile is a stadium (a 2D capsule): a segment of half length a
   along the profile's long axis, rounded by a radius r; a circle where a is
   0 (a tube). Formally, a part is the union of the balls of radius r around
   the swept segments.

   Control points: element e is control point e, at point index[e] & ~flags;
   the control points of a spline are consecutive elements, the first marked
   MD_RENDER_SPLINE_FIRST and the last MD_RENDER_SPLINE_LAST (both on one
   that is alone: not drawn). index is required.
   Parts: element e draws the part of its spline around its control point,
   from halfway to the one before to halfway to the one after (the first
   and the last only their inner half). A part takes the attribute of its
   control point: its colour, state bits, visibility and pick, so a hidden
   control point leaves a gap of its part. The spline passes near the
   control points (a B-spline smooths them) and through the first and the
   last (mirrored end points).
   Axes: the profile's long axis at each control point, any length (md_render
   normalises it and makes it orthogonal to the curve), interpolated along
   the spline as the positions are. Its sign is the caller's: the ribbon
   turns from one axis to the next the short way round only if they are
   within 90 degrees, so keep neighbours' signs consistent. Deciding that
   per frame from the axes alone flips pairs near 90 degrees apart back and
   forth with thermal noise; the decision needs memory across frames, which
   belongs above md_render (md_render_mol keeps it).
   Profile: a and r at the start and the end of each part, linear between:
   equal across a joint for a smooth spline (a coil tapering into a helix's
   ribbon over a part), unequal for a step (the base of an arrow). Ends are
   round: where a spline ends, next to a hidden part and at a step, a cap
   closes the part (the balls of its end's r around its end's segment).
   Through: a B-spline passes near its control points, smoothing them (off
   by a sixth of the second difference: 0.5 A on the C4' helix of DNA). With
   `through` each is moved first by one step of the inverse of that
   smoothing, from the two on either side (md_gl's tubes.through): the
   spline is off by the fourth difference over 36 instead, a sixteenth on
   DNA. For a spline something hangs off at its control points (the sugars
   of a nucleic acid off its C4').
   Fades: SHRINK scales a and r; THIN drops whole parts, which leaves their
   joints open: for splines, shrink.
   Not yet: flat caps. */
enum {
    MD_RENDER_SPLINE_FIRST = 1u << 31,
    MD_RENDER_SPLINE_LAST  = 1u << 30,
};

typedef struct md_render_spline_style_t {
    md_gpu_addr_t axis;            /* float4 per element (xyz), the long axis at
                                      its control point. 0: none (tubes)        */
    md_gpu_addr_t profile;         /* float4 per element: a where its part starts
                                      and where it ends, then r where it starts
                                      and where it ends. A part with r 0 at both
                                      ends is not drawn                         */
    float         radius;          /* without a profile: this r ...              */
    float         flat;            /* ... and this a (0: a tube)                */
    float         scale;           /* the profile's a and r times this; 0: 1     */
    bool          through;         /* through the control points, not near them */
} md_render_spline_style_t;

/* POLYGONS: a flat convex polygon made solid by a ball of `radius`: the
   Minkowski sum, a plate twice the radius thick with round edges (the rings
   of a cartoon, the sugars and bases of nucleic acids). With `plate` below 1
   the plate within the rims is thinner, its faces moved in to plate times
   the radius: a dish, the rims standing above it (md_gl's slabs.plate).
   Every polygon of a batch has n = `corners` corners (3 to 8): element e's
   are points n e .. n e + n - 1 in order around it (through index when it is
   given, as a capsule's two are). Rings of 5 and of 6 are two batches. Its plane is the corners' fit (Newell's normal, through
   their centroid); corners off it are projected onto it. The polygon is
   taken to be convex, as a ring is. A stick joining two polygons is a
   capsule of the same radius: the same surface as their edges.
   A polygon is visible, has a state bit, and survives a THIN fade when all
   its corners do; it takes its colour from its first corner, and a pick
   reports the corner nearest the hit as its attribute. SHRINK scales it
   about its centroid, radius and all.
   Raycast exactly: the plate's two faces, and a capsule along each edge.
   CIRCLES (inset > 0): in the polygon's stead the circle inside it, a
   torus of `radius` in its plane about its centroid (md_gl's circles of
   aromatic rings): its centre line `inset` inside the nearest edge (of
   radius the apothem less inset), none where that leaves less than twice
   `radius`. Coloured around it by the corners as a capsule is along it by
   its two (color.sharpness): between two corners by their angles about the
   centroid. `dashes` over each edge (0: solid), half of each edge's share
   of the circle, the gaps centred on the corners. `plate` does not apply.
   Raycast exactly (the quartic). */
typedef struct md_render_polygon_style_t {
    uint32_t corners;              /* 3 .. 8, the same for every polygon of the batch */
    float    radius;               /* half the thickness, the rounding of the edges;
                                      <= 0 not drawn                                 */
    float    plate;                /* the plate's half thickness within the rims, a
                                      fraction of the radius, up to 1; 0: 1, flat    */
    float    inset;                /* > 0: the circle inside it, so far from the edges */
    uint32_t dashes;               /* the circle's dashes over each edge, up to 16    */
} md_render_polygon_style_t;

/* Triangles over three points each (`index`: three a triangle into the
   points, as a mesh's index buffer), rasterised as they are. A triangle has
   no front: seen from behind it shows its back, its normal turned to the
   eye (an open isosurface, a cut mesh). The normal at a point of it is its
   corners' normals by its barycentric weights, or its own plane's without
   them. Its colour (COLOR_POINTS, PALETTE): its corners' by those weights,
   sharpened by color.sharpness (each weight raised to 1 / (1 - sharpness)),
   at 1 the corner of the largest alone; picking reports that corner's
   attribute. No fade. Normals are appearance: a change of them in place is
   MD_RENDER_CONTENT_APPEARANCE. Coloured by a value per point instead
   (COLOR_VALUES: md_render_values_t), the value is interpolated by the plain
   weights and mapped to a colour at each pixel. */

/* A mesh as MESHLETS (md_render_meshlets_build): the unit the view culls and
   draws. A meshlet is up to 64 triangles over up to 64 of the points, its
   triangles' corners an 8-bit index into its own vertices, its vertices' positions
   16 bits an axis on a grid common to the mesh, from a base of the meshlet's
   (so a point shared by two meshlets is the same position in both, to the bit:
   no crack). A meshlet is culled whole (the frustum, the depth pyramid, the
   visible set), then drawn whole: in hardware, its triangles over its own
   vertices; or, small on screen, by a compute kernel that rasterises its
   triangles itself (the hardware's rules: pixel centres, top-left, 1/256 of a
   pixel), into the same depth and ids. No triangle is culled or listed one by one
   (but for the masks: the state lists' triangles with a state bit).

   The data is one block (`data`, uploaded as built, 16-byte aligned), flat
   arrays a GPU pass could write as well:
       meshlet    2 uint4 each (meshlet_count): x its first vertex, y its first
                  triangle, z vertex_count | triangle_count << 8; w the longest
                  edge's length (float bits); then its base on the grid, xyz, and
                  w its positions' packing: 0 for 48 bits, else 1 << 31 | bx |
                  by << 8 | bz << 16 (bits an axis, bx + by + bz <= 32; bits
                  24..30 free)
       triangle   uint32 each (at tri_offset): its corners' vertices of its
                  meshlet, bits 0..7, 8..15, 16..23
       vertex ref uint32 each (at ref_offset): the point it is (attributes,
                  colours, values, normals, velocity are the points')
       vertex pos uint2 each (at pos_offset): x | y << 16, z: 16-bit steps past
                  its meshlet's base; or packed, a uint32 each: x | y << bx |
                  z << (bx + by), its meshlet's bits an axis
   A vertex is at origin + step * (base + steps). The batch's elements are the
   meshlets' triangle slots, 64 each (element 64 m + t: triangle t of meshlet
   m; past its count none): `count` element_count, its clusters the meshlets
   (cluster_offset 0, as implicit clusters of 64 are). A pick reports the
   element and its corner's attribute as for an index. Positions are the
   meshlets' alone: points.position may be 0. Not with `index`, index_map, id,
   id_visible, runs, coordinate sets or levels of detail. */
typedef struct md_render_meshlets_t {
    md_gpu_addr_t data;            /* 0: the triangles of `index`                     */
    uint32_t      meshlet_count;
    uint32_t      tri_offset, ref_offset, pos_offset;    /* bytes into data            */
    float         origin[3];
    float         step;
} md_render_meshlets_t;

typedef struct md_render_triangle_style_t {
    md_gpu_addr_t normal;          /* float3 per point, unit; 0: each triangle's own   */
    uint32_t      normal_stride;   /* multiple of 4; 0: 12 (16: float4 normals); with
                                      normal_oct 0: 4                                 */
    bool          normal_oct;      /* `normal` a uint32 per point, octahedral, 16 bits
                                      an axis (md_render_pack_normal): within 0.0025
                                      degrees, a third of a float3's memory           */

    /* The mesh at every level of detail at once (core/md_mesh_lod.h): `index`,
       `count` and `cluster_offset` then md_mesh_lod_build's, of all levels,
       and this its cuts, one per cluster (cluster_count of them). Every raster
       draws of each place the one level whose error is no more than lod_px
       pixels where the next coarser one's is more, chosen a cluster at a time
       on the GPU and without cracks between levels. The points are the mesh's
       own: colours, values, marks and picks are as without. The other levels'
       triangles count as faded (md_render_stats_t). 0: the mesh as it is. */
    md_gpu_addr_t lod;             /* md_mesh_lod_cut_t [cluster_count]               */
    float         lod_px;          /* 0: 1                                            */

    md_render_meshlets_t meshlets; /* data 0: `index` (above)                         */
} md_render_triangle_style_t;

/* ---- Colour: only appearance; a change of it costs a resolve, not a raster */

typedef enum md_render_color_mode_t {
    MD_RENDER_COLOR_POINTS = 0,    /* points.color                                    */
    MD_RENDER_COLOR_UNIFORM,       /* `uniform`                                       */
    MD_RENDER_COLOR_PALETTE,       /* palette[points.palette_index]: one entry for a
                                      whole element or residue type                  */
    MD_RENDER_COLOR_VALUES,        /* TRIANGLES: `values`, a value per point through
                                      a colour map, with isolines                    */
} md_render_color_mode_t;

/* COLOR_VALUES (TRIANGLES): a value per point, interpolated across a triangle
   by its barycentric weights (not sharpened) and coloured through a colour map
   at each pixel, so a triangle shows the map's colours between its corners'
   rather than a blend of three colours. With ISOLINES: lines where the value
   takes given values, `isoline_width` pixels wide wherever they are on the
   screen: a pixel's distance to a line is |f - u| over how much f changes from
   one pixel to the next, read where the rays of the next pixels across and
   down meet the triangle's plane (on which f is linear: exact, and no
   gradient asked for). Lines of `isoline_values` dark with a light rim; the
   transient one (isoline_hover, a value under a cursor) light with a dark rim,
   so either reads on any colour of a map and the two are told apart; as
   md_compose draws a colour field's on an isosurface (md_compose_volume_t).
   A point's value that is not finite takes the map's first colour and no
   line. Picking reports the attribute of the corner of the largest weight, as
   for COLOR_POINTS. All of it is appearance: a change of the values in place,
   of the map or the lines is MD_RENDER_CONTENT_APPEARANCE. */
#define MD_RENDER_MAX_ISOLINES 8

typedef struct md_render_values_t {
    md_gpu_addr_t value;           /* float per point                                 */
    uint32_t      stride;          /* multiple of 4; 0: 4                             */
    md_gpu_addr_t map;             /* uint32 RGBA8 [map_count]: entry 0 at range[0],
                                      the last at range[1], linear between (in the
                                      colours' sRGB, as an RGBA8 texture filters);
                                      clamped outside                                */
    uint32_t      map_count;       /* 2 or more                                       */
    float         range[2];        /* range[0] == range[1]: entry 0 everywhere        */
    uint32_t      isoline_count;   /* up to MD_RENDER_MAX_ISOLINES                    */
    float         isoline_values[MD_RENDER_MAX_ISOLINES];
    bool          isoline_hover;   /* the transient line, at isoline_hover_value      */
    float         isoline_hover_value;
    float         isoline_width;   /* pixels; 0: 1.5                                  */
} md_render_values_t;

typedef struct md_render_color_t {
    md_render_color_mode_t mode;
    uint32_t      uniform;         /* RGBA8                                           */
    md_gpu_addr_t palette;         /* uint32 RGBA8 [palette_count]                    */
    uint32_t      palette_count;   /* indices past it take entry 0                    */
    float         sharpness;       /* CAPSULES: 0 blends the end colours smoothly, 1
                                      keeps each end's colour up to the middle.
                                      TRIANGLES: their corners' (above)              */
    md_render_values_t values;     /* COLOR_VALUES                                   */
    float         tint[4];         /* rgb (linear), a: how much, 0 none               */
    float         desaturate;      /* 0 unchanged, 1 grey                             */
    /* More of it on the elements without state 0 (the selection, in viamd: what
       is not selected is dimmed), of a batch with marks: 0 none, 1 grey. While a
       batch has it, a change of the marks (the STATE counter) resolves again. */
    float         desaturate_unmarked;
    /* 0: opaque. (0, 1): transparent (TRANSPARENCY), its layers' opacity 1 -
       transparency; 1 or more: not drawn. Spheres, capsules and triangles.
       Between 0 and not, a raster; otherwise appearance. */
    float         transparency;
    /* Transparent batches of the same group are one surface (a ghost of a
       representation): of a group only the nearest fragment at a pixel is a
       layer. 0: none, every fragment is a layer (a closed isosurface's front
       and back, what is inside it between them) */
    uint64_t      group;
    /* Shown as it is, not shaded: its pixels' alpha in the colour target is
       1/255 (still covered), which md_compose shows as the radiance of a
       white Lambertian surface under the reference irradiance, without
       light, occlusion or shadow (glyphs of a colour scale read as its
       legend). Opaque batches. */
    bool          unlit;
} md_render_color_t;

/* Fading with distance. A band is a range of the projection's scale at an
   element (pixels per view-space unit at a sphere's centre or a capsule's
   midpoint), {start, end} with start > end > 0: where a transition begins,
   nearer, and where it ends, farther. Across `out` the batch fades out and
   beyond it is gone; across `in` it fades in and nearer it is absent (`in`
   nearer than `out`). {0, 0}: no such band. Through a band the transition is
   linear in view-space depth.
     SHRINK  the sizes (sphere and capsule radii) scale down to 0 across `out`
             and up from 0 across `in`: for continuous geometry, and a batch
             that fades to nothing.
     THIN    elements drop out one by one: an element is kept while a hash of
             its attribute (of both, for a capsule) is at least how far
             through `out` it is and below how far through `in`. A batch that
             fades in across the band another fades out across, with the same
             two numbers and over the same attributes, draws exactly the
             attributes the other leaves out: a handover without holes.
   Both may be set. Clusters wholly past a band are dropped by their bounds,
   unread. Which batches hand over to which is the caller's. The instance
   transform's scale does not enter; with an orthographic projection every
   element is equally far through a band. Elements dropped are counted in
   md_render_stats_t.faded.
   Keyed (SPHERES and CAPSULES): `key` gives each point another point of the
   batch's that stands for it (a group's centroid for its members), and that
   point decides its fade across `out`: its depth how far through the band,
   its attribute what THIN hashes. Across `in` each point is its own. A
   group fades out as one, and a batch of the stand-ins themselves (over the
   same positions and attributes, with the same instances) fading in across
   the same band draws exactly the groups the keyed batch leaves out: a level
   of detail. A batch of stand-ins may itself be keyed to coarser ones across
   its `out`: a level between two. A capsule is kept while both its ends are
   (each by its own key), and SHRINK scales it by the smaller of their
   factors. Clusters are dropped by the bounds of their
   visible elements: every key point must lie within them (a group's
   centroid does, when its whole group is in the cluster).
   BY_ID (CAPSULES and POLYGONS, keyed, with ids): `key` gives instead each
   element id (md_render_batch_t.id) the point that stands for the element,
   across both bands: its depth how far through, its attribute what THIN
   hashes. Elements of several batches with one id and one key point (a
   nucleotide's rings, stick and rod) drop out and come in together: one
   batch fading out across a band, another fading in across it, hand over
   whole elements without holes. SHRINK is not keyed this way. */
enum {
    MD_RENDER_FADE_SHRINK = 1u << 0,
    MD_RENDER_FADE_THIN   = 1u << 1,
    MD_RENDER_FADE_BY_ID  = 1u << 2,
};

typedef struct md_render_fade_t {
    uint32_t      mode;            /* MD_RENDER_FADE_* or'ed; 0: no fading            */
    float         in[2];           /* {start, end}, start > end; {0, 0}: none          */
    float         out[2];
    md_gpu_addr_t key;             /* uint32 per point: the point that stands for it
                                      (an index into the same points); 0: itself;
                                      BY_ID: uint32 per element id                */
} md_render_fade_t;

/* Copies of templates (CAPSULES): repeated structure held once. Element
   runs.first + x (x from 0) is of run r, the last whose start[r] <= x, its
   place in it x - start[r]; a run is a copy of a template at a base point:
       record     uint4 per run: y its first id, z its template (bits 0..30;
                  bit 31 the caller's), w its base point; x the caller's
       start      uint32 per run + 1: its first element, less first; ascending
       hint       uint32 per 64 elements, + 1: the run of element 64 q (its
                  last entry the last run), where the search starts
       templates  uint4 per template: w its first entry in pairs and ids
       pairs      uint32 per entry: its two points less the base, k0 | k1 << 16
       ids        uint32 per entry: its id less the run's first (`id`, its
                  pick and its bits in id_visible); 0: its place in the template
   so the points and ids of a copy cost its record, not its elements: the
   capsules of molecules alike, written once for all their copies. The
   elements before first are of the index as without runs. */
typedef struct md_render_runs_t {
    uint32_t      first;
    uint32_t      count;
    md_gpu_addr_t record;
    md_gpu_addr_t start;
    md_gpu_addr_t hint;
    md_gpu_addr_t templates;
    md_gpu_addr_t pairs;
    md_gpu_addr_t ids;
} md_render_runs_t;

typedef struct md_render_batch_t {
    /* Identity across frames, chosen by the caller: non-zero, unique in a
       frame. Carries the previous instance transforms into motion, and comes
       back from picking. */
    uint64_t           key;
    md_render_kind_t   kind;

    /* Elements: spheres, capsules, ... 0 draws nothing. EXTERNAL: the number
       of ids the caller will write (informative). */
    uint32_t           count;
    md_render_points_t points;

    /* uint32 points per element:
           SPHERES     1    0: sphere i is point i
           CAPSULES    2    0: points 2i and 2i + 1
           POLYGONS    n    0: points n i .. n i + n - 1 (n: style.polygons.corners)
           SPLINES     1    required: the control point and its flags
           TRIANGLES   3    0: points 3i, 3i + 1 and 3i + 2
       A subset of the points is an index range or a visibility bitset. */
    md_gpu_addr_t      index;

    /* CAPSULES, optional: `index` compact, a word per capsule instead of two.
       uint32 per run of 64 capsules (capsule i in run i / 64): the run's base
       point, its capsules' words (index[i]) the first point less the base in
       their low 16 bits and the second less the first, signed, in their high
       16. A base with its top bit set instead: the run's capsules as two
       uint32 points each, from word (base & 0x7FFFFFFF) of `index` on (2 (i
       % 64), 2 (i % 64) + 1); for runs that do not fit, or that are rewritten
       as whole points. 0: two uint32 points per capsule. */
    md_gpu_addr_t      index_base;

    /* CAPSULES, optional: elements from runs.first on are copies of
       templates, held once (runs.count runs; 0: none). */
    md_render_runs_t   runs;

    /* uint32 per value of `index` (or per index, without one): the point it
       stands for, so an index can hold something else the points are of
       (atoms, of points a regrouping keeps moving). 0: the index's values are
       points. Not SPLINES. */
    md_gpu_addr_t      index_map;

    /* uint32 per element, reported by picking instead of the element's index:
       the bond a capsule stands for. 0: the index. */
    md_gpu_addr_t      id;

    /* Bitsets (uint32 words, bit i of word i / 32) over the elements' ids
       (`id`, else their index), ANDed: an element whose bit is clear is not
       drawn, picked or marked, as one of an attribute that is not visible.
       Of what the elements stand for (the bonds of a frame, some of which
       broke). Part of the geometry (MD_RENDER_CONTENT_GEOMETRY). 0: all set.
       Not SPLINES. */
    md_render_paged_t  id_visible[2];

    /* Clusters: the first level of the cull. Cluster c is the elements
       cluster_offset[c] .. cluster_offset[c + 1] (uint32 [cluster_count + 1],
       in element order, as `index` orders them), less cluster_offset[0] (a
       batch over the tail of another's elements, its points moved to start
       there, can point into the middle of the other's offsets), best at most 64 and
       spatially compact: md_render_mol makes them from the topology for
       bonded structures and from a grid for solvent. 0: runs of 64
       consecutive elements, which is only as good as the element order.
       Their bounds are refitted when the geometry changes (not when only the
       camera moves), over the element centres, and padded by each batch's
       own style; batches with the same points, index, clusters, visibility
       and style share one refit. */
    md_gpu_addr_t      cluster_offset;
    uint32_t           cluster_count;

    union {
        md_render_sphere_style_t  spheres;
        md_render_capsule_style_t capsules;
        md_render_spline_style_t  splines;
        md_render_polygon_style_t polygons;
        md_render_triangle_style_t triangles;
    } style;

    md_render_color_t  color;

    /* Instances: the batch drawn once per transform (periodic images,
       assemblies, systems side by side). Column-major float[16] each, copied
       at the call; rigid or uniformly scaled. NULL: once, as it is. */
    const float*       transform;
    uint32_t           transform_count;

    /* Instances' transforms on the device instead of `transform` (NULL):
       float[16] per instance (transform_count), column-major, rigid or
       uniformly scaled, read where they are, not copied: what a frame of
       millions of instances needs. The caller keeps them and bumps
       MD_RENDER_CONTENT_GEOMETRY when it rewrites them in place.
       transform_gpu_prev: the previous frame's, for the motion; 0: the same
       (no motion of the instances). */
    md_gpu_addr_t      transform_gpu;
    md_gpu_addr_t      transform_gpu_prev;

    /* Copies: the batch drawn once in each copy of the whole (periodic images,
       assembly copies), the same array for every batch drawn in them.
       Column-major float[16] each, copied at the call; rigid or uniformly
       scaled. Instance c * transform_count + m (m < transform_count, or 0
       without transforms) is instance m in copy c: transform copy[c] *
       transform[m], its attribute offset and coordinate set instance m's.
       NULL: none, the instances alone. At most 2^31 instances in all. */
    const float*       copy;
    uint32_t           copy_count;

    /* uint32 per instance (transform_count of them; in every copy the same), optional: added to
       every attribute index of the instance (attr_index's value, or the
       point), so that each instance of points shared by many (a template
       of the molecules of a type) reads the colours, palette indices,
       visibility and marks of its own (molecule i's atoms, attr_offset[i]
       past the template's). Of the geometry. The clusters' bounds and
       states, shared by the instances, then take every element as visible
       and possibly marked. 0: none. */
    md_gpu_addr_t      attr_offset;

    /* Coordinate sets: the instances of one batch over conformations of
       their own (a template's molecules, some drawn from their own
       coordinates). Instance i reads coord_set_base[coord_set[i]] where the
       batch reads coord_set_base[0]: each of its addresses of the points'
       positions, velocities and radii, the splines' axes, the capsules'
       sides and the triangles' normals that lies within coord_set_base[0]
       .. + coord_set_bytes is read that far past it in the instance's set
       (the same layout in every set; the bases 16-byte aligned). The
       clusters' bounds and states are each set's, refitted from it.
       coord_set: uint32 per instance (transform_count; in every copy the same), copied at the call;
       coord_set_base: [coord_set_count], copied at the call. 0 sets: none,
       the batch's own addresses for every instance. */
    const uint32_t*      coord_set;
    const md_gpu_addr_t* coord_set_base;
    uint32_t             coord_set_count;
    uint64_t             coord_set_bytes;

    md_render_fade_t   fade;

    /* Residency (md_render_view_residents): an instance of this batch seen at
       least resident_px pixels across (a resident: in the frustum, occluded
       or not) is a candidate to be drawn as
       itself, the view choosing among them up to its budget
       (md_render_view_set_resident_budget), the largest on screen first, an
       instance drawn from a coordinate set of its own (its batch's set_of not
       0: a resident) favoured by 1.25. 0: none. */
    float              resident_px;
    /* What an instance of this batch counts against the budget, in the
       budget's units (the caller's: its atoms, say): 0, the batch's count.
       Of batches over the same instances (a molecule's representations, its
       levels of detail) give one resident_px, the rest 0, or each counts. */
    uint32_t           resident_cost;
    /* Its instances before this one never candidates: drawn as themselves
       already (a template's own molecule, its coordinate set 0). */
    uint32_t           resident_first;
    /* With attr_offset: the attributes instance i reads, at most: attr_first
       + attr_offset[i] and attr_span after (a template's atoms, attr_first its
       first), so that the view tells the instances with marks from those
       without by the marks' pages alone (md_render_paged_t; the state lists).
       attr_span 0: not known (every instance possibly marked). */
    uint32_t           attr_first, attr_span;
} md_render_batch_t;

/* =========================================================================
   Views
   ========================================================================= */

typedef struct md_render_view* md_render_view_t;

typedef struct md_render_camera_t {
    float view[16];                /* world to view                                   */
    float proj[16];                /* view to clip, reverse Z, without jitter         */
} md_render_camera_t;

/* Content counters: bump the counter of the kind of content changed in arrays
   a frame refers to, at unchanged addresses. Changes in the frame itself
   (addresses, counts, styles, colours, transforms, camera, size) are found by
   comparison. */
enum {
    MD_RENDER_CONTENT_GEOMETRY = 0, /* positions, velocities, radii, indices, visibility */
    MD_RENDER_CONTENT_APPEARANCE,   /* colours, palette indices, palettes               */
    MD_RENDER_CONTENT_STATE,        /* the marks                                        */
    MD_RENDER_CONTENT_COUNT,
};

typedef enum md_render_jitter_t {
    MD_RENDER_JITTER_STATIC = 0,   /* jitter while nothing rasterised changes:
                                      progressive supersampling of a still image.
                                      Sample 0 is unjittered (pixel centres)       */
    MD_RENDER_JITTER_ALWAYS,       /* every draw rasterises a new sample: TAA       */
    MD_RENDER_JITTER_NONE,         /* one unjittered raster per change              */
    MD_RENDER_JITTER_GIVEN,        /* the caller's: frame.jitter_offset, a raster per
                                      change of it (an application's own TAA sequence,
                                      shared with what else it rasterises)         */
} md_render_jitter_t;

/* How a view rasterises. Every primitive is culled on the GPU each raster:
   by its visibility bits and radius, by the frustum, and by occlusion against
   a depth pyramid in two phases (the previous raster's pyramid first, then
   this raster's for what that found occluded, so the result is exact even
   when the camera or the geometry moved). Survivors go to the hardware
   raster, or, when they are a few pixels across, to a compute raster
   (64-bit atomics; the hardware raster when the device lacks them). */

typedef struct md_render_frame_t {
    uint32_t                 width, height;   /* of the targets, in pixels            */
    md_render_camera_t       camera;
    const md_render_batch_t* batches;         /* copied at the call; at most 4095     */
    uint32_t                 batch_count;
    md_render_jitter_t       jitter;
    uint32_t                 samples;         /* STATIC: rasters a still view makes
                                                 before it stops; 0 is taken as 1     */
    float                    jitter_offset[2];/* GIVEN: this raster's subpixel offset, in
                                                 pixels, x right and y down; motion is
                                                 without it, as without md_render's   */
    bool                     redraw;          /* GIVEN, NONE: a raster though nothing
                                                 changed (the caller's laziness the only
                                                 one: profiling, an application that
                                                 draws every frame)                   */
    double                   time;            /* of the positions, in the velocities'
                                                 time unit                           */
    uint64_t                 content[MD_RENDER_CONTENT_COUNT];
    uint32_t                 layers;          /* K: transparent layers per pixel, at
                                                 most 8; 0: 4                         */
    bool                     depth_only;      /* the raster of the depth alone, no
                                                 resolve nor masks (a shadow map's
                                                 view, drawn from the light): the
                                                 view's targets are its depth alone
                                                 (no ids: not picked); no transparent
                                                 batches. A view keeps to one kind of
                                                 frame: another remakes its targets  */
} md_render_frame_t;

typedef uint32_t md_render_work_t;
enum {
    MD_RENDER_WORK_RASTER  = 1u << 0,  /* depth, id                                  */
    MD_RENDER_WORK_RESOLVE = 1u << 1,  /* color, normal, motion                      */
    MD_RENDER_WORK_MASK    = 1u << 2,  /* mask                                       */
};

typedef struct md_render_status_t {
    md_render_work_t work;         /* 0: every target is as it was                    */
    uint32_t         sample;       /* index in the jitter sequence of what the targets
                                      hold; 0 after any change but of state          */
    float            jitter[2];    /* that raster's subpixel offset, in pixels         */
} md_render_status_t;

/* Records nothing: targets are made at the first draw, at its size. */
md_render_view_t md_render_view_create(md_render_ctx_t render, const char* label);

/* Deferred and non-blocking. */
void md_render_view_destroy(md_gpu_stream_t stream, md_render_view_t view);

/* Brings the targets up to date with the frame. On a GRAPHICS stream, outside
   any render pass. False on an invalid frame (logged): targets unchanged. */
bool md_render_view_draw(md_gpu_stream_t stream, md_render_view_t view,
                         const md_render_frame_t* frame, md_render_status_t* out_status);

/* ---- Targets ----------------------------------------------------------------
   Owned by the view, valid until a draw changes the size. All SAMPLED; id,
   color, normal, motion and mask also STORAGE, so external renderers can
   merge. */

typedef struct md_render_targets_t {
    md_gpu_texture_t depth;    /* D32_FLOAT, reverse Z; 0 where nothing was drawn   */
    md_gpu_texture_t id;       /* RG32_UINT, see "Ids"                             */
    md_gpu_texture_t color;    /* RGBA8_UNORM, sRGB-encoded base colour; a: covered
                                  (1, or 1/255 unlit: color.unlit)                  */
    md_gpu_texture_t normal;   /* RG16_FLOAT, view-space unit normal, octahedral    */
    md_gpu_texture_t motion;   /* RG16_FLOAT, pixels from where the surface was at
                                  the previous raster to where it is: of the
                                  surface that makes the most of the pixel, for
                                  its reprojection (TAA). The opaque surface's
                                  (0 on the background), unless a transparent
                                  layer's share of it (its opacity times what
                                  the layers in front leave) is larger than
                                  what the layers leave of the surface behind */
    md_gpu_texture_t mask;     /* RGBA8_UNORM: state 0 visible, state 0 anywhere
                                  (also hidden), state 1 visible, state 1 anywhere;
                                  0 where not, else (8 + tag) / 15: the visible
                                  surface's tag, of anywhere the largest. Visible:
                                  of the raster, jittered as the image; anywhere:
                                  of the view unjittered, still under the jitter  */
    /* The transparent layers (TRANSPARENCY), while the frame last drawn has
       transparent batches or splats (else 0): three planes of layer_count x
       layer_stride words, layer i of pixel p (y * width + x) at
       i * layer_stride + p of each:
         colour   RGBA8, sRGB-encoded base colour as `color`, a: opacity
         normal   two halves, view-space unit normal, octahedral as `normal`
         depth    float, reverse Z as `depth`; 0: no layer here or behind;
                  negated: the splats' (md_render_sphere_style_t.splat),
                  their accumulation, its depth their opacity's mean
       front to back, nearer than the opaque surface. */
    md_gpu_addr_t    layers;
    uint32_t         layer_count, layer_stride;
    uint32_t         raster;   /* the view's rasters so far: another value each
                                  time the targets are drawn anew (their motion
                                  is from the raster before, also after a draw
                                  that only resolves)                          */
    bool             moved;    /* the latest raster's camera (but for the
                                  jitter) or an instance transform differs from
                                  the raster's before, or it has velocities and
                                  its time does: false, the motion is 0
                                  everywhere                                   */
} md_render_targets_t;

/* Of a view drawn with depth_only frames: the depth, the rest 0 */
md_render_targets_t md_render_view_targets(md_render_view_t view);

/* ---- Export -----------------------------------------------------------------
   The targets into textures of the caller's, of formats every share takes
   (MD_GPU_TEX_SHARED, md_gpu_gl.h): for a compositor in another API to read
   the view, a fetch of each per pixel. Each optional (0: not written),
   STORAGE, of the targets' size:

       depth    R32_FLOAT     the depth target (reverse Z, 0: nothing there)
       color    RGBA8_UNORM   rgb: the colour target's; a: the mask target's
                              four channels as bits over 255 (1 state 0
                              visible, 2 state 0 anywhere, 4 state 1 visible,
                              8 state 1 anywhere), bits 4..6 the tag of
                              state 1 (visible, else anywhere), and 128 where
                              the visible surface's batch has marks
                              (points.marks): a surface of none has no state
                              to be without (a compositor dimming what is not
                              selected leaves it). Coverage is depth > 0
       surface  RGBA16_FLOAT  xy: the normal target's; zw: the motion target's

   Rows as the targets': the first is the top. As of the last draw; ordered in
   `stream` like any other work. */
typedef struct md_render_export_t {
    md_gpu_texture_t depth;
    md_gpu_texture_t color;
    md_gpu_texture_t surface;
} md_render_export_t;

bool md_render_view_export(md_gpu_stream_t stream, md_render_view_t view, const md_render_export_t* dst);

/* ---- Ids --------------------------------------------------------------------
       id.y  bits 31..20  1 + the batch's position in the frame (0: background)
             bits 19..0   linear index, high 20 bits
       id.x               linear index, low 32 bits
   linear = instance * count + element: 4095 batches per frame, 2^52 elements
   times instances per batch. An EXTERNAL batch's renderer writes ids made by
   md_render_encode_id with its own position in the frame. */

void md_render_encode_id(uint32_t batch_index, uint64_t linear, uint32_t out_id[2]);

/* ---- Picking ----------------------------------------------------------------
   Reads what the targets show after the last draw. Asynchronous, and with no
   synchronisation at all: one small dispatch on the stream writes the answer
   into memory the CPU reads whenever it asks (no copy, no point recorded, the
   stream's work not split), stamped with its request. */

typedef struct md_render_pick_t {
    uint64_t         key;          /* of the batch hit; 0: nothing there              */
    md_render_kind_t kind;
    uint32_t         batch_index;  /* in the frame last rasterised                    */
    uint32_t         instance;
    uint32_t         element;      /* in the batch                                    */
    uint32_t         id;           /* the batch's id of the element, else = element    */
    uint32_t         attr;         /* attribute index of the element's point nearest
                                      to the hit; UINT32_MAX for none (EXTERNAL)     */
    float            position[3];  /* world                                           */
    float            depth;
    uint32_t         x, y;         /* the pixel asked about                           */
} md_render_pick_t;

/* The batches of the last 4 requests are kept: an answer to an older one is dropped. */
bool md_render_view_pick(md_gpu_stream_t stream, md_render_view_t view, uint32_t x, uint32_t y);

/* The answer there now, if newer than the one returned before (and whole: its
   stamps agree). Does not block, and waits on nothing. */
bool md_render_view_pick_result(md_render_view_t view, md_render_pick_t* out_pick);

/* ---- Statistics -------------------------------------------------------------
   What the cull did with the elements (times instances) of the last raster
   that has completed on the GPU. Asynchronous like picking: false until one
   has completed since the previous call. */

typedef struct md_render_stats_t {
    uint64_t elements;             /* submitted: count x instances over all batches */
    uint32_t hidden;               /* by visibility bits or a radius <= 0           */
    uint32_t outside;              /* the frustum                                   */
    uint32_t faded;                /* by their batch's fade                         */
    uint32_t occluded;             /* by the depth pyramid, after both phases       */
    uint32_t hardware[2];          /* rasterised in hardware: phase 1, phase 2      */
    uint32_t compute[2];           /* rasterised in compute:  phase 1, phase 2      */
    uint32_t blocks[2];            /* blocks of 64 elements of clusters small on screen,
                                      their elements tested and drawn by the compute raster
                                      in place of the element cull: phase 1, phase 2 (with
                                      phase 1's whose occluded elements it tests again) */
    uint32_t visible_set;          /* the visible set phase 1 drew from (occlusion): its
                                      entries, blocks of up to 64 elements of a cluster
                                      x instance the last rasters found visible      */
    uint32_t clusters;             /* clusters x instances                          */
    uint32_t clusters_expanded[2]; /* whose elements were tested: phase 1, phase 2  */
    uint32_t clusters_occluded;    /* after both phases                             */
    uint32_t triangle_vertices;    /* the vertices the triangles drawn (opaque and transparent) share,
                                      as near as their order lets them; 0 where they do not (a
                                      device without SV_PrimitiveID in fragments)     */
    uint32_t meshlets[3];          /* meshlets drawn (both phases): by the compute raster, in
                                      hardware, transparent (md_render_meshlets_t)    */
    bool     refitted;             /* the cluster bounds were refitted              */
    uint32_t raster;               /* which raster of the view these are from (1..) */
    uint64_t dropped;              /* list entries past what the lists held (lost; the
                                      next raster's are sized for them, up to a ceiling) */
    uint64_t list_bytes;           /* the cull lists' memory                        */
} md_render_stats_t;

bool md_render_view_stats(md_render_view_t view, md_render_stats_t* out_stats);

/* The resident set the view chose (the consumer's: it sees what is on screen), for the caller to supply (the
   instances' own coordinate sets): of the candidates of a raster (md_render_batch_t.resident_px), the largest on
   screen whose costs (md_render_batch_t.resident_cost) fit the budget, by size classes (a sixth of an octave): the
   last one in part, its residents first, each in an order of its own the same every raster (a class of large
   instances over the budget alone: some, not none; the same ones while nothing moves). A resident occluded is a
   candidate still: the choice is of the frustum and the sizes, not of an occlusion test that flickers at its edge.
   Asynchronous as md_render_view_stats: the latest
   raster complete since the last call, a frame or two late; false if none. At most cap entries written; *out_count
   those chosen (past cap: the list's own cap, MD_RENDER_RESIDENT_CAP, in the order found). */
#define MD_RENDER_RESIDENT_CAP 16384u
typedef struct md_render_resident_t {
    uint64_t key;          /* the batch's */
    uint32_t instance;
    float    px;           /* across on screen, as chosen (a resident's times 1.25) */
} md_render_resident_t;
void md_render_view_set_resident_budget(md_render_view_t view, uint64_t budget);     /* (in resident_cost's units) */
bool md_render_view_residents(md_render_view_t view, md_render_resident_t* out, uint32_t cap, uint32_t* out_count,
                              uint32_t* out_raster);

/* ---- Helpers ----------------------------------------------------------------- */

/* A mesh's meshlets (md_render_meshlets_t), built on the CPU from its positions
   and triangles: meshoptimizer's clusterizer (64 vertices, 64 triangles), each
   meshlet's order optimized, positions quantized on the grid. `data` (bytes of
   it) for the caller to upload as it is, the descriptor's offsets into it,
   element_count the batch's count. The descriptor's `data` is the caller's to
   set to where it put the block. Freed with md_render_meshlets_free. */
typedef struct md_render_meshlets_build_t {
    md_render_meshlets_t desc;
    void*    data;
    size_t   bytes;
    uint32_t element_count;        /* 64 x meshlet_count: md_render_batch_t.count     */
    uint32_t triangle_count;
    uint32_t vertex_count;         /* the meshlets' vertices, over all of them        */
    float    max_error;            /* the largest distance of a vertex from its point */
} md_render_meshlets_build_t;

typedef struct md_render_meshlets_input_t {
    const float*    position;      /* float3 per point                                */
    size_t          position_stride;   /* 0: 12                                       */
    uint32_t        point_count;
    const uint32_t* index;         /* 3 per triangle                                  */
    uint32_t        index_count;
    /* A vertex's position: 48 bits (16 an axis, a uint2), or 18 to 32 of a
       uint32 (packed: split between the axes by each meshlet's extent; the grid
       then coarser, the largest meshlets' box volume / 2^bits a step cubed),
       the bits above them 0, free (32 - bits in every vertex). 0: 48. */
    uint32_t        position_bits;
} md_render_meshlets_input_t;

bool md_render_meshlets_build(md_render_meshlets_build_t* out, const md_render_meshlets_input_t* in, struct md_allocator_i* alloc);
void md_render_meshlets_free(md_render_meshlets_build_t* m, struct md_allocator_i* alloc);

/* A velocity in the packed form md_render_points_t.velocity reads. */
void md_render_pack_velocity(const float v[3], uint32_t out[2]);

/* A unit normal in the form md_render_triangle_style_t.normal_oct reads: octahedral, 16 bits an axis (snorm), of the
   four nearest codes the one nearest to it (at most 0.0025 degrees off) */
uint32_t md_render_pack_normal(const float n[3]);

#ifdef __cplusplus
}
#endif

#endif /* MD_RENDER_H */
