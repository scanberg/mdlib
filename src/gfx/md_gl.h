#pragma once

//  MD GL - Molecule Dynamics GL
//  Copyright 2020 Robin Skånberg
//
//  LICENSE: see license file

// Primitives for molecules in OpenGL 4.1 core: spheres, sticks, circles, slabs, splines, lines and triangles, over points in
// buffers of the caller's.
//
//   POINTS      Where things are and what they look like there: positions, velocities, radii, colors, flags. The atoms of a
//               molecule, or any other points (beads, the centers of rings).
//   A SUBSET    Some of the points: a batch may show only what is of these.
//   A BATCH     Primitives of one kind over points. A plain struct, made anew for every frame and free to throw away.
//   A FRAME     A camera and the batches. md_gl_draw draws them into a G-buffer (md_gl_gbuffer.h), md_gl_draw_marks where the
//               marked points of them are. Neither keeps anything of them.
//
// This is the low tier. It knows nothing of molecules: md_gl_mol.h does, and translates how one is shown (a licorice, a
// cartoon) to batches. md_gl_list.h makes batches of shapes given one at a time, a line, a box, an arrow. md_gl_post.h turns
// what is drawn into an image.
//
//   md_gl_points_t atoms = {0};
//   md_gl_points_set_xyz(&atoms, xyz, count, NULL, false);
//   md_gl_points_set_radius(&atoms, radius, count);
//   md_gl_buffer_set(&atoms.color, MD_GL_RGBA8, count, color);
//
//   md_gl_batch_t batch = { .kind = MD_GL_SPHERES, .count = count, .points = atoms, .spheres = { .scale = 1.0f } };
//   md_gl_gbuffer_begin(&gbuffer);
//   md_gl_draw(&(md_gl_frame_t){ .camera = { .view = view, .proj = proj }, .batches = &batch, .batch_count = 1 });
//
// Units are Ångström. Matrices are column major float[16].
//
// A draw of few of the points, a subset or what is marked, costs about as much as those, not as all of them: it goes through the
// blocks of primitives which have one of these, which it finds on the CPU. Not so of points with a source.

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#include <md_gl_gbuffer.h>

#include <core/md_vec.h>

struct md_allocator_i;
struct md_ses_t;
struct md_unitcell_t;

#ifdef __cplusplus
extern "C" {
#endif

// The resources every draw shares: call these with the context current, before and after everything else here. False
// without OpenGL 4.1.
bool md_gl_initialize(void);
void md_gl_shutdown(void);

// What is told of the sections of a frame, the draws here and the passes of md_gl_post.h: they nest, and a label stays valid.
// Without it (NULL) they are debug groups (KHR_debug), which is where debuggers show them.
void md_gl_set_profiler(void (*push)(const char* label), void (*pop)(void));

// ### BUFFERS ###
//
// An array on the GPU which the shaders read, owned by whoever holds it. {0} is one of nothing, which is what a batch
// has for what it goes without. A copy of the struct is the same buffer: free it once.

typedef enum md_gl_format_t {
    MD_GL_F32 = 1,
    MD_GL_F32X3,
    MD_GL_F32X4,
    MD_GL_U32,
    MD_GL_U32X2,
    MD_GL_U32X4,
    MD_GL_U8,
    MD_GL_RGBA8,
} md_gl_format_t;

typedef struct md_gl_buffer_t {
    uint32_t id;        // GL buffer
    uint32_t tex;       // Its GL buffer texture
    uint32_t count;     // Elements
} md_gl_buffer_t;

// Makes it count elements of the format, from data (NULL: of any values). What it held is gone. Of no elements it is {0}.
void md_gl_buffer_set (md_gl_buffer_t* buffer, md_gl_format_t format, size_t count, const void* data);
void md_gl_buffer_free(md_gl_buffer_t* buffer);

// Without a context: a buffer first set between these two is kept in memory and not by GL, for batches which are not drawn here but
// are to be read: written to a file, drawn by something else. Nothing of GL is needed for one, md_gl_initialize neither. It stays there, and is set and freed as any
// other, also after the end. A draw takes it for empty. They can be nested
void md_gl_memory_begin(void);
void md_gl_memory_end(void);

typedef struct md_gl_buffer_data_t {
    const void*    data;            // Until the buffer is set or freed. NULL: what the GPU would write (a spline's points)
    size_t         size;            // Bytes
    md_gl_format_t format;
    uint32_t       count;           // Elements
} md_gl_buffer_data_t;

// What is in a buffer which is in memory. False for any other
bool md_gl_buffer_data(md_gl_buffer_data_t* out_data, md_gl_buffer_t buffer);

// ### SUBSETS ###
//
// Some of the points, for the batches which show only what is of these (md_gl_batch_t subset): a part of an assembly, drawn in
// copies of its own, or what a filter picks.

typedef struct md_gl_subset_t {
    struct md_allocator_i* alloc;
    uint32_t       count;       // Of all points
    uint32_t       size;        // Of those in it
    uint32_t*      bits;        // [MD_DIV_UP(count, 32)]
    uint32_t*      rank;        // [MD_DIV_UP(count, 32)] Those in it before each word of bits
    md_gl_buffer_t visible;     // The bits, for the draws
    md_float3_t    box[2];      // About those in it (md_gl_subset_set_box). All 0 for not known
} md_gl_subset_t;

// The given ones, in any order, of count points
void md_gl_subset_set       (md_gl_subset_t* subset, const uint32_t* points, size_t size, size_t count, struct md_allocator_i* alloc);
// Those whose point of another set is in the subset of that one: of points derived from atoms, those of some of the atoms
void md_gl_subset_set_mapped(md_gl_subset_t* subset, const uint32_t* source_point, const md_gl_subset_t* source, size_t count, struct md_allocator_i* alloc);
// Optional, when the points move: where to. Copies of it which are out of view are then found by its own box, not that of all points
void md_gl_subset_set_box   (md_gl_subset_t* subset, const md_float3_t* xyz);
void md_gl_subset_free      (md_gl_subset_t* subset);

// ### POINTS ###
//
// Everything but the positions may be left out ({0}): it then has the value given here for every point. The buffers may be
// shared between points: the atoms of a molecule in the colors of two representations are two of these which differ in color.

typedef struct md_gl_points_t {
    uint32_t       count;
    md_gl_buffer_t xyz;         // F32X3
    md_gl_buffer_t xyz_prev;    // F32X3 Where they were, which the velocities are from (md_gl_points_set_xyz). Not read by a draw
    md_gl_buffer_t velocity;    // F32X3 Displacement since the previous frame.             {0}: 0
    md_gl_buffer_t radius;      // F32                                                      {0}: 1
    md_gl_buffer_t color;       // RGBA8 A point of alpha 0 is not shown.                   {0}: white
    md_gl_buffer_t flags;       // U8    MD_GL_FLAG_*                                       {0}: 0
    md_gl_buffer_t pick;        // U32   What it picks as (md_gl_batch_t pick_points),
                                //       UINT32_MAX for nothing.                            {0}: its index
    md_gl_buffer_t source;      // U32   Of points derived from others (the center of some atoms): the one of those whose color,
                                //       flags and place in a subset it has, which are then given for those. {0}: itself
    float          max_radius;  // Of radius
    md_float3_t    box[2];      // Of xyz, lower and upper corner: copies out of view are not drawn. All 0 for not known
    md_gl_subset_t marked;      // Those flagged selected or highlighted (md_gl_points_set_flags)
} md_gl_points_t;

// A primitive is shown when all of its points are.

// A primitive has the flags of the point a fragment shows: a stick those of the point of the half it is on (whatever the
// coloring), a circle or a slab those all of its points have, a spline those of the point of its control point.
enum {
    MD_GL_FLAG_HIGHLIGHTED = 1,     // Marked, in the highlight (md_gl_draw_marks)
    MD_GL_FLAG_SELECTED    = 2,     // Marked, in the selection (md_gl_draw_marks)
    MD_GL_FLAG_DIMMED      = 16,    // With less of its color (md_gl_frame_t saturation)
    MD_GL_FLAG_GROUP_SHIFT = 5,     // The group of the highlight, 0 to 7, whose color it is marked in
    MD_GL_FLAG_GROUP_MASK  = 7 << 5,
};

// The points are at xyz, in a cell (NULL: not periodic). They moved there from where they were, which their velocities are from,
// to the nearest periodic image, or are at rest. They are when there is another number of them than there was
void md_gl_points_set_xyz   (md_gl_points_t* points, const md_float3_t* xyz, size_t count, const struct md_unitcell_t* cell, bool moved);
void md_gl_points_set_radius(md_gl_points_t* points, const float* radius, size_t count);
// Also finds which are marked
void md_gl_points_set_flags (md_gl_points_t* points, const uint8_t* flags, size_t count, struct md_allocator_i* alloc);
// Frees all of its buffers: not for points which share one
void md_gl_points_free      (md_gl_points_t* points);

// ### INDEX ###
//
// The points of primitives which are not simply one after another: the pairs sticks are between, and polygons.

// 2 to 7 points in order around a ring
typedef struct md_gl_polygon_t {
    uint32_t id     : 28;       // What it picks as (md_gl_batch_t pick_prims)
    uint32_t dashed : 1;        // Of a circle
    uint32_t count  : 3;
    uint32_t point[7];
} md_gl_polygon_t;

typedef struct md_gl_index_t {
    struct md_allocator_i* alloc;
    uint32_t       count;       // Primitives
    uint32_t*      span;        // The lowest and the highest point of each block of them, by which a draw finds those of a subset
    md_gl_buffer_t buffer;      // U32X2 of a pair, two U32X4 of a polygon
} md_gl_index_t;

void md_gl_index_set_pairs   (md_gl_index_t* index, const uint32_t* pairs, size_t count, struct md_allocator_i* alloc);     // [2 * count]
void md_gl_index_set_polygons(md_gl_index_t* index, const md_gl_polygon_t* polygons, size_t count, struct md_allocator_i* alloc);
void md_gl_index_free        (md_gl_index_t* index);

// ### SPLINES ###
//
// Smooth curves through points, in chains: the backbone of a protein, the tails of a lipid. A profile is swept along the
// curve (md_gl_profile_t), its size and shape given per control point and blended between them. Its orientation follows the
// curve, and is kept steady from one frame to the next.
//
// The curve is evaluated on the GPU, once after it was touched, by the first draw which shows it.

enum {
    MD_GL_SPLINE_FACE    = 32,      // The flat sides of the profile face the direction, rather than following the curve
    MD_GL_SPLINE_THROUGH = 64,      // The curve passes through the point rather than near it (a B-spline cuts corners)
    MD_GL_SPLINE_SIDE    = 128,     // The long axis of the profile points along the direction
};

typedef struct md_gl_spline_point_t {
    uint32_t point;                 // The point it follows
    uint32_t from, to;              // Points: its direction is to - from. Without a flag that is the orientation only where the curve
                                    // runs straight and gives none (of a residue: C to O)
    uint32_t flags;                 // MD_GL_SPLINE_*
} md_gl_spline_point_t;

typedef struct md_gl_spline_t {
    uint32_t       count;           // Control points
    uint32_t       chain_count;
    // The rest is its own
    struct md_allocator_i* alloc;
    uint32_t*      chain_offset;    // [chain_count + 1] The control points of each chain
    uint32_t*      point;           // [count] The point of each control point
    uint32_t*      span;            // The lowest and the highest point of each block of them
    md_float4_t*   chain_sphere;    // [chain_count] About its control points
    md_float4_t    sphere;          // About those of all chains
    bool           bounded;         // The spheres are known: chains out of view are not drawn, far ones more coarsely
    bool           stale;           // To be evaluated
    bool           oriented;        // It was evaluated before, which its orientation continues from
    float          max_extent;      // Of the profiles of its control points (md_gl_spline_set_tube)
    md_gl_buffer_t profile;         // RGBA8 per control point
    md_gl_buffer_t source, neighbors, points, points_oriented, points_prev, rings;
} md_gl_spline_t;

// chain_count chains: chain c has the control points [chain_offset[c], chain_offset[c + 1])
bool md_gl_spline_init (md_gl_spline_t* spline, uint32_t chain_count, const uint32_t* chain_offset, const md_gl_spline_point_t* points, struct md_allocator_i* alloc);
void md_gl_spline_free (md_gl_spline_t* spline);
// The points moved to xyz
void md_gl_spline_touch(md_gl_spline_t* spline, const md_float3_t* xyz);
// The points jumped: the orientation starts over rather than continuing
void md_gl_spline_reset(md_gl_spline_t* spline);

// The profiles of its control points. Those of a cartoon: how much of a helix and of a sheet (0 to 1) each is, coil the
// rest. Those of a tube: the radius, and the half length of the flat sides which make it a band (NULL: a round tube), each up
// to MD_GL_TUBE_MAX. Of either, all are 0 before.
#define MD_GL_TUBE_MAX 8.0f

typedef struct md_gl_secondary_structure_t {
    float helix, sheet;
} md_gl_secondary_structure_t;

void md_gl_spline_set_cartoon(md_gl_spline_t* spline, const md_gl_secondary_structure_t* ss);
void md_gl_spline_set_tube   (md_gl_spline_t* spline, const float* radius, const float* flat);

// ### SURFACES ###
//
// The solvent excluded surface of the spheres of the points, as it was extracted (md_ses.h). It is of three batches: the points
// with a patch of their own as spheres (exposed), the saddles between two of them and the probes between three.
//
//   md_gl_ses_t surface = {0};
//   md_gl_ses_set(&surface, &ses, atoms.count, alloc);
//
//   const md_gl_batch_t batches[] = {
//       { .kind = MD_GL_SPHERES, .count = atoms.count,          .points = atoms, .subset = &surface.exposed, .spheres = { .scale = 1.0f } },
//       { .kind = MD_GL_SADDLES, .count = surface.saddle_count, .points = atoms, .ses = { .surface = &surface } },
//       { .kind = MD_GL_PROBES,  .count = surface.probe_count,  .points = atoms, .ses = { .surface = &surface } },
//   };
//
// The points are where they were when it was extracted, and have the radii it was extracted with: when they move it is
// extracted and set anew.
typedef struct md_gl_ses_t {
    float          probe_radius;
    uint32_t       saddle_count;
    uint32_t       probe_count;
    md_gl_subset_t exposed;         // The points with a patch on their sphere
    md_gl_index_t  saddles;         // U32X4: the two points, the probes at either end
    md_gl_index_t  probes;          // Two U32X4: position and the first of its near probes, the three points and how many near probes
    md_gl_buffer_t near_probe;      // U32
} md_gl_ses_t;

// point_count: of all points, those the surface refers to. Without a primitive it is of none
void md_gl_ses_set (md_gl_ses_t* surface, const struct md_ses_t* ses, size_t point_count, struct md_allocator_i* alloc);
void md_gl_ses_free(md_gl_ses_t* surface);

// ### BATCHES ###

// How a primitive between points takes their colors
typedef enum md_gl_color_mode_t {
    MD_GL_COLOR_NEAREST = 0,    // The nearest
    MD_GL_COLOR_SMOOTH  = 1,    // Blended, over a distance given by the sharpness (0: all the way, 1: next to none)
    MD_GL_COLOR_UNIFORM = 2,    // One of its own
} md_gl_color_mode_t;

typedef struct md_gl_coloring_t {
    md_gl_color_mode_t mode;
    float              sharpness;   // SMOOTH
    uint32_t           uniform;     // UNIFORM, RGBA8
} md_gl_coloring_t;

// STICKS. Anything between two points: bonds of every order and kind, and the dashed lines between and beside them. Each
// has a style, from a table of the batch: a radius, and the lengths of its dashes and of the gaps between them, all relative
// to the radius of the batch. As many dashes as come closest to the lengths, stretched to fit: a line starts and ends with
// a dash, and keeps its look at any length.
typedef enum md_gl_stick_shape_t {
    MD_GL_STICK_ROUND    = 0,   // With a half sphere at each end. Dashed: between spheres of the radius of the batch
    MD_GL_STICK_CYLINDER = 1,   // With flat ends, between the spheres at its points (end_radius)
    MD_GL_STICK_DOUBLE   = 2,   // Two thinner ones side by side in the plane of its refs: up to two points next to its first (xy)
    MD_GL_STICK_TRIPLE   = 3,   // And three. and two next to its second (zw), UINT32_MAX for none
    MD_GL_STICK_PARTNER  = 4,   // A line beside a stick, on the side of its refs: a point next to its first (x) and next to its
                                // second (y). It picks as the stick z
    MD_GL_STICK_GAP      = 5,   // A line from 5/6 of the way from ref x to its first point, to the same of y and its second,
                                // where a spline ends: ref x the point next to the end, or the point itself for its center.
                                // It picks as z
    MD_GL_STICK_CONE     = 6,   // With flat ends, of the radius of the point at either end (times that of the style)
} md_gl_stick_shape_t;

typedef struct md_gl_stick_style_t {
    md_gl_stick_shape_t shape;
    float radius;               // 0: not drawn
    float dash, gap;            // 0: solid
} md_gl_stick_style_t;

#define MD_GL_MAX_STICK_STYLES 16

typedef struct md_gl_sticks_t {
    md_gl_index_t  index;       //       The points of each.                        {0}: 2i and 2i + 1
    md_gl_buffer_t style;       // U32   Its style | the index of its refs << 4.    {0}: style 0, and its own index
    md_gl_buffer_t ref;         // U32X4 What its shape needs
    md_gl_stick_style_t styles[MD_GL_MAX_STICK_STYLES];     // By style
    uint32_t       style_count;
    float          radius;
    float          spread;              // DOUBLE, TRIPLE, PARTNER: how far they reach, relative to the radius. 1: within the stick
    float          end_radius;          // Dashes run between spheres of this radius at the points, or of
    float          end_radius_scale;    // that of the point times this, whichever is larger
    md_gl_coloring_t coloring;
} md_gl_sticks_t;

typedef enum md_gl_prim_t {
    MD_GL_SPHERES = 0,          // One per point
    MD_GL_STICKS,
    MD_GL_CIRCLES,              // Inside polygons, solid or dashed: aromatic rings, to go with the sticks along their edges
    MD_GL_SLABS,                // Filled polygons with a rounded rim: the rings of a nucleic acid. Two points: a stick
    MD_GL_SPLINES,
    MD_GL_LINES,                // Flat, of a width in pixels
    MD_GL_TRIANGLES,
    MD_GL_SADDLES,              // Of a solvent excluded surface: where a probe rolls between two points,
    MD_GL_PROBES,               // and where it rests against three
} md_gl_prim_t;

typedef enum md_gl_profile_t {
    MD_GL_PROFILE_CARTOON = 0,  // scale: of coil, helix and sheet
    MD_GL_PROFILE_RIBBON,       // scale: half width, half thickness
    MD_GL_PROFILE_TUBE,         // scale: of the radius, and of that of a band on top of it. Round ends
} md_gl_profile_t;

// COPIES. The batch drawn once per transform (a rigid one, mirrored or not): biological assemblies, periodic images. All of
// them pick alike. None (count 0) is one where the points are.
typedef struct md_gl_copies_t {
    const float* transforms;        // [16 * count]
    const float* prev_transforms;   // [16 * count] In the previous frame. NULL: the same
    uint32_t     count;
} md_gl_copies_t;

typedef struct md_gl_batch_t {
    md_gl_prim_t    kind;
    uint32_t        first, count;   // Primitives, those of its buffers from first on. Of splines all control points are drawn
    md_gl_points_t  points;
    md_gl_copies_t  copies;

    // Point i picks as pick_points + i (or what it is given, points.pick), primitive i as pick_prims + i (its id, where it has
    // one): a sphere as its point, a saddle and a probe as the nearest of theirs, a stick as its points at either end and as itself in the middle, the rest as the primitive.
    // pick_prims of UINT32_MAX: a stick picks as its points all over, a line and a triangle as the first of theirs, a spline as
    // the point of each control point, a polygon as nothing. pick_points of UINT32_MAX: the points pick as nothing. What is
    // counted from is the buffers, not first.
    uint32_t        pick_points;
    uint32_t        pick_prims;

    const md_gl_subset_t* subset;   // Only what is of these points is shown. NULL: all

    float           max_length;     // A stick or a line, or a polygon with an edge, as long as this is not drawn: it is across the periodic boundary. 0: any

    union {
        struct {
            float scale;            // Of the radii of the points
        } spheres;
        md_gl_sticks_t sticks;
        struct {
            md_gl_index_t    index;     // Polygons
            float            radius;    // Of the sticks along its edges, which it keeps clear of
            float            spread;    // Of those
            md_gl_coloring_t coloring;
        } circles;
        struct {
            md_gl_index_t    index;     // Polygons, each colored by its first point
            float            radius;    // Of the rim
            float            plate;     // Thickness between the rim, relative to it: 1 for flat faces
        } slabs;
        struct {
            md_gl_spline_t*  spline;
            md_gl_profile_t  profile;
            float            scale[3];
        } splines;
        struct {                        // Between the points 2i and 2i + 1
            float            width;
        } lines;
        struct {                        // Of the points 3i, 3i + 1 and 3i + 2
            md_gl_buffer_t   normal;    // F32X3 Of the points.              {0}, or one of 0: that of the triangle
        } triangles;
        struct {                        // SADDLES and PROBES
            const md_gl_ses_t* surface;
            md_gl_coloring_t   coloring;    // Goes on across the edges between them
        } ses;
    };
} md_gl_batch_t;

// ### FRAME ###

typedef struct md_gl_frame_t {
    md_gl_camera_t camera;
    float          saturation;      // What the points flagged MD_GL_FLAG_DIMMED keep of their color: 0 grey, 1 all of it
    const md_gl_batch_t* batches;
    size_t         batch_count;
} md_gl_frame_t;

// Draws into the G-buffer bound (md_gl_gbuffer.h): its surfaces, or what goes over them. With its viewport, the depth test, the
// face culling and the rest of the state as the caller has them. The program, the vertex array and the texture units below
// MD_GL_MARKS_DEPTH_UNIT are its own, and unbound after.
void md_gl_draw(const md_gl_frame_t* frame);
// The same into the marks bound (md_gl_marks_begin), and nothing but the points flagged MD_GL_FLAG_SELECTED or
// MD_GL_FLAG_HIGHLIGHTED: the batches can be those the scene is drawn with.
void md_gl_draw_marks(const md_gl_frame_t* frame);

// ### CAPTURE ###

// What is drawn, as solids in the space of the points (the world), for what needs all of it and not only what is in view: ray
// tracing. They come from the vertex shaders which draw them, so that a new way of showing, coloring or copying needs nothing here.
typedef struct md_gl_solid_t {
    float    p0[3];
    float    radius;                // > 0: a sphere about p0. < 0: a capsule from p0 to p1, of -radius. 0: a triangle
    float    p1[3];
    uint32_t color0;                // RGBA8, as the points have it (md_gl_colors_t). Of a capsule: of the half at p0
    float    p2[3];
    uint32_t color1;                // Of a capsule: of the half at p1. Else as color0
} md_gl_solid_t;

// copies: those they are in, each a transform from where they are given (md_gl_capture_desc_t copies). NULL: they are where they are
typedef void (*md_gl_capture_fn)(void* user, const md_gl_solid_t* solids, size_t count, const md_gl_copies_t* copies);

typedef struct md_gl_capture_desc_t {
    md_gl_capture_fn fn;            // NULL: only counts, without the GPU
    void* user;
    // The splines, each chain as coarse as it may be: how far its surface may be from where it should, and by how much more per
    // unit of length it is away from the eye. The finest where that is not enough
    float error;
    float error_distance;
    float eye[3];
    bool  copies;                   // What is drawn in more than one copy is given once, with these, and its splines as fine as the copy
                                    // has them that needs the most. Else all of them are, each where it is
    bool  later;                    // Not given to fn before md_gl_capture_read: until then the GPU goes on with what comes after. The
                                    // transforms of the copies are read then too
} md_gl_capture_desc_t;

typedef struct md_gl_capture_info_t {
    size_t   count;                 // About how many solids
    float    error;                 // The largest of the splines
    uint64_t detail;                // Another one when the splines are not as coarse as they were
} md_gl_capture_info_t;

// Between the two md_gl_draw draws nothing and gives what it would draw to fn, in all copies, wherever its camera looks. Lines have
// no volume and are left out, and so are, for now, the saddles and the probes of a surface. It waits for the GPU, once for each draw: for every frame only later.
void md_gl_capture_begin(const md_gl_capture_desc_t* desc);
md_gl_capture_info_t md_gl_capture_end(void);
void md_gl_capture_read(void);
bool md_gl_capturing(void);

#ifdef __cplusplus
}
#endif
