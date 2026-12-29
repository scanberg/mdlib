#extension GL_ARB_conservative_depth : enable
#extension GL_ARB_shading_language_packing : enable

// In front of every shader of md_gl which draws (md_gl.c, program_create), after its version and its defines: the uniforms of
// the frame and of the batch. common_vert.glsl or common_frag.glsl follows, for its stage, then the shader itself: a source
// of several strings, so none of the files is a shader of its own.
//
// ORTHO: 1 for an orthographic projection, 0 for a perspective one: every program exists for both. MARKS: 1 for the marks of
// the selection and the highlight (md_gl_marks_t), 0 for the G-buffer. CLIP_CONTROL: 1 where clip space has a z from 0 to w, 0
// where it is from -w to w. FLAG_*: those of md_gl.h.

#ifndef ORTHO
#define ORTHO 0
#endif

#define NONE 0xFFFFFFFFu
#define PI   3.14159265358979

layout (std140) uniform Frame {
    mat4  u_world_to_view;
    mat4  u_world_to_view_normal;
    mat4  u_world_to_clip;
    mat4  u_view_to_clip;       // z / w is the depth: 1 at the near plane, 0 at the far plane
    mat4  u_view_to_world;
    mat4  u_prev_world_to_clip;
    mat4  u_curr_view_to_prev_clip;
    vec4  u_jitter_uv;          // Of this frame (xy) and of the previous one (zw)
    float u_near;               // The near plane is z = -u_near in view space
    float u_pixel;              // The size of a pixel, in units of the image plane z = -1 (orthographic: of view space)
    float u_view_scale;         // Of world_to_view, 1 but for a view which scales
    float u_saturation;         // What the points flagged FLAG_DIMMED keep of their color
};
#define FRAME_BLOCK 1           // So the output (gbuffer.glsl) does not declare what it takes of it

// Bits of u_has: which of the optional buffers of the batch there are. One which is absent is not bound, and what it holds
// has the value md_gl.h gives it.
#define HAS_VELOCITY 1u
#define HAS_RADIUS   2u
#define HAS_COLOR    4u
#define HAS_FLAGS    8u
#define HAS_VISIBLE  16u
#define HAS_PICK     32u
#define HAS_INDEX    64u
#define HAS_STYLE    128u
#define HAS_NORMAL   256u
#define HAS_SOURCE   512u

// How a primitive between points takes their colors (md_gl_color_mode_t)
#define COLOR_NEAREST 0u
#define COLOR_SMOOTH  1u
#define COLOR_UNIFORM 2u

#define MAX_STYLES 16

// One layout for the batches of every kind, which read what is theirs (gl_batch_t in md_gl.c)
layout (std140) uniform Batch {
    uint  u_has;
    uint  u_prim_count;
    uint  u_block_count;        // Blocks per copy (quad_primitive)
    int   u_block_list;         // Where they are listed in u_blocks, -1 for all of them in order
    uint  u_pick_points;        // Point i picks as this + i, or + what it is given, or NONE for as nothing
    uint  u_pick_prims;         // Primitive i as this + i, or NONE for as its points
    float u_max_d2;             // The longest distance between points a primitive joins, squared
    float u_radius;             // Of the sticks, of the rim of a slab. Of spheres: times that of the point. Of lines: half their
                                // width in pixels
    float u_spread;             // How far the sticks of a multiple bond reach, relative to u_radius
    float u_plate;              // Half thickness of the plate of a slab
    float u_end_radius;         // Dashes run between spheres at the points, of this radius or of
    float u_end_radius_scale;   // that of the point times this, whichever is larger
    uint  u_color_mode;
    float u_color_sharpness;
    uint  u_color_uniform;      // RGBA8
    uint  u_first;              // Primitive 0 of the batch, in its buffers
    vec4  u_scale;              // Of the profile of a spline
    vec4  u_style[MAX_STYLES];  // Of the sticks: radius, dash and gap relative to u_radius, shape
};
