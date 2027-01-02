#pragma once

//  MD GL - Molecule Dynamics GL
//  Copyright 2020 Robin Skånberg
//
//  LICENSE: see license file

// Surfaces which light passes through, or not: those of triangles, as the isosurfaces of a field, and those of a union of spheres, as the
// van der Waals surface of a molecule. OpenGL 4.1 core.
//
//   md_gl_surface_mesh_t mesh = {0};
//   md_gl_surface_mesh_set(&mesh, position, normal, 3, vertex_count, index, index_count);
//   md_gl_surface_t surface = { .mesh = &mesh, .index_count = index_count, .model = md_float4x4_ident(), .color = {1, 0, 0, 0.5f} };
//   ...
//   // Over the opaque scene of the G-buffer
//   md_gl_surfaces_draw(ctx, &history, &(md_gl_surfaces_desc_t){
//       .target = { .width = gbuffer.width, .height = gbuffer.height, .depth = gbuffer.depth, .radiance = md_gl_gbuffer_radiance(&gbuffer), .clear = true },
//       .camera = { .view = view, .proj = proj },
//       .surfaces = &surface, .surface_count = 1,
//       .roughness = 0.3f, .shading = settings.shading,
//   }, &converged);
//   // and then md_gl_post_process with that radiance
//
// The opaque ones go into the G-buffer (md_gl_surfaces_draw_opaque) and are lit with the rest of it. The translucent ones are drawn
// with stochastic transparency, a sample per pixel at a time, and averaged over frames until the image has converged. Then it is kept
// as it is until something changes. All of them are in the one composite, whatever the order of the draws and however many
// there are: the caller sorts nothing.
//
// The triangles are drawn as curved patches, divided until they are smooth at the size they are seen (surface_patch.glsl), by
// tessellation, or where there is none as instances of a grid (surface_patch.vert): the vertices, their normals and values are all
// that takes. A union of spheres is not made into triangles: its spheres are ray cast, and what of each is inside of the others is
// left out (md_sphere_union.h).
//
// Spheres drawn as atoms are (MD_GL_SPHERES of md_gl.h) and a union of them look the same as long as nothing is seen through them. The
// union is one surface around all of the atoms rather than an object for each: it has one opacity, with nothing of the atoms showing
// inside of it, and colors which can be of the surface rather than of the atoms.
//
// A solvent excluded surface (md_ses.h) is drawn in the same way, of its spheres, its hollows and the saddles between those.

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#include <md_gl.h>
#include <md_gl_gbuffer.h>
#include <md_gl_post.h>

#include <core/md_str.h>
#include <core/md_vec.h>

struct md_sphere_union_t;
struct md_ses_patches_t;
struct md_point_field_t;

#ifdef __cplusplus
extern "C" {
#endif

// ### MESHES ###

// Triangles, counter-clockwise seen from outside, which is where the normals point. Surfaces are ranges of the indices.
// {0} is none, and it is owned by whoever holds it
typedef struct md_gl_surface_mesh_t {
    uint32_t vao;
    uint32_t vbo;                   // Position and normal: 6 floats per vertex
    uint32_t ibo;
    uint32_t vbo_value;             // A scalar per vertex and its gradient: 4 floats. 0 until there are any
    uint32_t vertex_count;
    uint32_t index_count;
    md_float3_t bounds_min;         // Of the curved surface, in the mesh's own coordinates
    md_float3_t bounds_max;
    float    bend_most;             // How far the curved edges are off straight ones, at most and all but one in a thousand
    float    bend;
    bool     passing;               // The caller's: the next one takes its place within a few frames. It is drawn faster
    uint64_t version;               // Another one for all that it was ever set to
} md_gl_surface_mesh_t;

// Position and normal 'stride' floats apart per vertex (3 or 4), of which xyz are used. False, and the mesh as it was, when something
// is missing or an index is of no vertex
bool md_gl_surface_mesh_set(md_gl_surface_mesh_t* mesh, const float* position, const float* normal, size_t stride, uint32_t vertex_count,
                            const uint32_t* index, uint32_t index_count);

// A scalar per vertex, for MD_GL_SURFACE_VERTEX_FIELD, interpolated across the triangles, and its gradient along the surface (packed
// xyz per vertex, per unit of the mesh's coordinates), which shapes it between the vertices and which the isolines have their width
// from. NULL drops them, and so does setting the mesh
bool md_gl_surface_mesh_set_values(md_gl_surface_mesh_t* mesh, const float* values, const float* gradients, uint32_t count);
void md_gl_surface_mesh_free(md_gl_surface_mesh_t* mesh);

// That gradient, of a scalar given at the vertices of triangles (xyz packed): of its linear interpolation over each triangle, averaged
// over the triangles around the vertex by their area
void md_gl_surface_field_gradient(float* out_xyz, const float* xyz, const float* values, uint32_t vertex_count, const uint32_t* index, uint32_t index_count);

// How much larger the triangles of a mesh could be for one that is passing to be drawn without curving it, in a view of so many
// pixels. Less than 1 where they are too large for that already
double md_gl_surface_mesh_coarser(const md_gl_surface_mesh_t* mesh, const float model[16], const md_gl_camera_t* camera, int height);

// ### SPHERES ###

// The surface of a union of spheres, or a solvent excluded one. {0} is none, and it is owned by whoever holds it
typedef struct md_gl_surface_spheres_t {
    md_gl_buffer_t sphere;          // F32X4 Center and radius
    md_gl_buffer_t index;           // U32   Which of those given it is (md_sphere_union_t index)
    md_gl_buffer_t cap_offset;      // U32
    md_gl_buffer_t cap;             // F32X4
    md_gl_buffer_t color;           // RGBA8 Of those given. {0}: white
    md_gl_buffer_t saddle;          // U32X4 The two spheres and the two hollows of each (md_ses_saddle_t). {0}: none
    uint32_t count;
    uint32_t saddle_count;
    float    probe_radius;          // Of the saddles
    md_float3_t bounds_min;
    md_float3_t bounds_max;
    uint64_t version;               // Another one for all that it was ever set to
} md_gl_surface_spheres_t;

void md_gl_surface_spheres_set(md_gl_surface_spheres_t* spheres, const struct md_sphere_union_t* u);
// Instead a solvent excluded surface. What is given a color is the atoms, and the saddles and hollows have those of the ones they are between,
// which go over into each other. They pick as the nearest
void md_gl_surface_spheres_set_ses(md_gl_surface_spheres_t* spheres, const struct md_ses_patches_t* ses);
// For MD_GL_SURFACE_SPHERE_COLOR. One for each that the union was given, also for those that are not in it. NULL drops them
void md_gl_surface_spheres_set_colors(md_gl_surface_spheres_t* spheres, const uint32_t* colors, size_t count);
void md_gl_surface_spheres_free(md_gl_surface_spheres_t* spheres);

// ### POINTS ###

// Values given at points on a surface, to color it by, of triangles or of spheres. {0} is none, and it is owned by whoever holds it
typedef struct md_gl_surface_points_t {
    md_gl_buffer_t point;           // F32X4, two of each
    md_gl_buffer_t cell_offset;     // U32
    md_float3_t origin;
    float    cell_size;
    int      dim[3];
    uint64_t version;               // Another one for all that it was ever set to
} md_gl_surface_points_t;

void md_gl_surface_points_set(md_gl_surface_points_t* points, const struct md_point_field_t* field);
void md_gl_surface_points_free(md_gl_surface_points_t* points);

// ### ISOLINES ###
//
// Lines on a surface colored by a field, where the field takes given values: the contours of chosen values of the color map. They are
// part of its color, so they are lit, hidden and seen through like the rest of it, and they are where the color is that of the
// value, as both are read from the same.
//
// How far a line is in pixels is |f - v| / |grad f|, the gradient that along the screen, so it keeps its width whatever the slope of
// the field or of the surface.
//
// Two kinds: the lasting ones, dark with a light rim, and one that comes and goes (the value under a cursor), light with a dark
// rim. Either reads on any color, and they are told apart. A lasting one may have a color of its own, with the rim that it is seen by.

#define MD_GL_ISOLINES_MAX 8

typedef struct md_gl_isolines_t {
    uint32_t count;
    float    values[MD_GL_ISOLINES_MAX];        // In the unit of the field
    uint32_t colors[MD_GL_ISOLINES_MAX];        // RGBA8 as the other colors are, opaque. 0: dark
    bool     hover;                 // Whether there is the other one
    float    hover_value;
    float    width;                 // Of a line, in pixels of the target
} md_gl_isolines_t;

static inline bool md_gl_isolines_active(const md_gl_isolines_t* isolines) {
    return isolines->count > 0 || isolines->hover;
}

// The colors as u_isoline_colors has them
static inline void md_gl_isolines_colors(md_float4_t out[MD_GL_ISOLINES_MAX], const md_gl_isolines_t* isolines) {
    for (int i = 0; i < MD_GL_ISOLINES_MAX; ++i) {
        for (int k = 0; k < 4; ++k) out[i].elem[k] = (float)(isolines->colors[i] >> (8 * k) & 255) / 255.0f;
    }
}

// ### SURFACES ###

typedef enum md_gl_surface_coloring_t {
    MD_GL_SURFACE_UNIFORM = 0,
    MD_GL_SURFACE_COLOR_VOLUME,     // The color times that of a volume
    MD_GL_SURFACE_FIELD,            // A volume of values through a color map
    MD_GL_SURFACE_VERTEX_FIELD,     // The values of the vertices (md_gl_surface_mesh_set_values) through a color map
    MD_GL_SURFACE_POINT_FIELD,      // The values of points on it (md_gl_surface_points_t) through a color map. Gray where none is near
    MD_GL_SURFACE_SPHERE_COLOR,     // The color times that of the sphere (md_gl_surface_spheres_set_colors)
} md_gl_surface_coloring_t;

typedef struct md_gl_surface_t {
    // Triangles, a range of those of a mesh, or else a union of spheres
    const md_gl_surface_mesh_t* mesh;
    uint32_t index_offset;
    uint32_t index_count;
    const md_gl_surface_spheres_t* spheres;
    uint32_t pick;                  // The spheres pick as this and which of those given they are, UINT32_MAX for as nothing, when they are
                                    // drawn opaque. Triangles always pick as nothing
    md_float4x4_t model;            // From the coordinates of the mesh or the spheres to the world: a uniform scale, a rotation and a translation
    md_float4_t color;              // Alpha: how much it covers
    float optical_density;          // Of what it encloses, which fades to its color with the depth beneath it. 1 is
                                    // MD_GL_SURFACE_EXTINCTION. 0: nothing
    md_gl_surface_coloring_t coloring;
    uint32_t color_volume;          // 3D, RGBA
    uint32_t field_volume;          // 3D, R
    uint32_t field_colormap;        // 2D, N x 1
    md_float4x4_t world_to_volume;  // To [0, 1]^3 of the volume
    const md_gl_surface_points_t* points;       // In the coordinates of the mesh or the spheres
    float field_range_beg;          // What the color map spans
    float field_range_end;
    md_gl_isolines_t isolines;      // Of MD_GL_SURFACE_VERTEX_FIELD and MD_GL_SURFACE_POINT_FIELD
} md_gl_surface_t;

// How much light is stopped per world unit (Ångström) at an optical density of 1
#define MD_GL_SURFACE_EXTINCTION 150.0f

// ### DRAWING ###

// The programs, and what else is the same for all views
typedef struct md_gl_surfaces_t md_gl_surfaces_t;

// NULL if a program does not build, which is logged. Nothing is drawn with that
md_gl_surfaces_t* md_gl_surfaces_create(void);
void              md_gl_surfaces_destroy(md_gl_surfaces_t* ctx);

// Frames averaged before the image is kept as it is
#define MD_GL_SURFACES_MAX_FRAMES 128

// What is kept of a view from one frame to the next: the frame, 58 bytes per pixel, the running mean, 24, and what it is of. {0} is
// none, and every view needs one of its own
typedef struct md_gl_surfaces_history_t {
    int width, height;
    uint32_t frame;                 // Frames in the mean
    uint32_t first;                 // The first of them in the sequence of thresholds, which goes on from one view to the next
    uint64_t key;                   // Of what the mean is of
    uint64_t triangle_count;        // Of all the meshes, before they are divided

    uint32_t color;                 // RGBA16F. The radiance, and how much of the view it hides
    uint32_t behind;                // RGBA16F. The same of what is estimated: behind the two nearest layers
    uint32_t transmittance;         // R16F.    Its log, of all
    uint32_t optical_depth;         // RGBA16F. Of what the surfaces enclose, in front of four distances
    uint32_t depth;                 // The stochastic depth, to test against
    uint32_t depth_read;            // R32F.    and to read
    uint32_t medium[2];             // RG32F, R32F. The last fragments in front of a random distance, and the first (surface_pass.frag,
                                    //          PASS_TRANSMITTANCE): blended, which not every GPU does with RGBA32F
    uint32_t peel_depth[2];         // 32F.     Of the two nearest layers
    uint32_t peel_opacity;          // RG16F
    uint32_t mean_color[2];         // RGBA16F
    uint32_t mean_transmittance[2]; // RG16F.   With the distance of the opaque scene it is over
    int      curr;                  // Which of the two holds the mean

    uint32_t fbo_peel[2];           // peel_opacity, peel_depth[i]
    uint32_t fbo_depth;             // depth_read, depth
    uint32_t fbo_transmittance;     // transmittance, optical_depth
    uint32_t fbo_medium;            // and medium
    uint32_t fbo_color;             // color, behind, depth
    uint32_t fbo_mean;
} md_gl_surfaces_history_t;

void md_gl_surfaces_history_free(md_gl_surfaces_history_t* history);

typedef struct md_gl_surfaces_desc_t {
    struct {
        int width, height;
        uint32_t depth;             // Of the opaque scene, reversed as that of the G-buffer. 0: nothing there
        uint32_t radiance;          // RGBA16F. Premultiplied, blended over what is there: md_gl_post_input_t radiance
        uint32_t radiance_depth;    // RG16F.   How far away what is seen is: md_gl_post_input_t radiance_depth. 0 for none
        bool clear;                 // Both, first
    } target;

    // As the opaque scene was drawn, jitter and all. Of the current frame only
    md_gl_camera_t camera;
    // Its projection without the jitter, which is what the mean is of. NULL: it has none. The edges are smooth by the mean of jittered
    // frames, so each is then drawn with a jitter of its own
    const float* proj_no_jitter;

    const md_gl_surface_t* surfaces;
    size_t surface_count;

    float roughness;                // Of the surfaces, [0, 1]
    float ior;                      // Their index of refraction, by which they reflect. 0: 1.5, about that of plastic
    md_gl_shading_t shading;        // That of the opaque scene (md_gl_post_settings_t), of whose lights the key light alone is used

    // Of whatever else the image depends on which this does not show: the opaque scene behind the surfaces, the contents of the
    // volumes and color maps
    uint64_t scene_key;

    // For profiling a still view: the surfaces are drawn every frame, also past MD_GL_SURFACES_MAX_FRAMES. It never converges
    bool keep_drawing;
} md_gl_surfaces_desc_t;

// The translucent ones, over the target. True when the target holds the result: cleared, or drawn into. converged (or NULL) is whether
// the image is final: until then a frame more makes it better, and after that nothing changes it until the desc does. The mean
// starts over when anything in the desc is another than it was.
//
// The state of GL is left as it was, but for the textures bound.
bool md_gl_surfaces_draw(md_gl_surfaces_t* ctx, md_gl_surfaces_history_t* history, const md_gl_surfaces_desc_t* desc, bool* converged);

// The opaque ones, into the G-buffer, whatever their alpha: in front of the rest or behind it as their depth has it. Before
// md_gl_surfaces_draw, whose surfaces are over what the G-buffer holds. Where a color volume has less than half of an alpha to give, there is
// a hole
void md_gl_surfaces_draw_opaque(md_gl_surfaces_t* ctx, const md_gl_surface_t* surfaces, size_t count, const md_gl_camera_t* camera, const md_gl_gbuffer_t* gbuffer);

// ### SHADING ###
//
// How the surfaces are lit and their isolines are painted, for a fragment shader of the caller's which draws others beside them, a raycaster
// for example. Goes after its version (surface_shade.glsl).
md_str_t md_gl_surface_glsl(void);

#ifdef __cplusplus
}
#endif
