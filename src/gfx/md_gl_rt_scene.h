#pragma once

//  MD GL - Molecule Dynamics GL
//  Copyright 2020 Robin Skånberg
//
//  LICENSE: see license file

// What is ray traced (md_gl_rt.h): solids, in a hierarchy of boxes. It is made on the processors, without OpenGL and on any thread, so a
// program can go on with what it has until the next one is made.
//
//   md_gl_rt_scene_t* scene = md_gl_rt_scene_create(alloc);
//   // All that md_gl draws, whichever way it shows it
//   md_gl_capture_begin(&(md_gl_capture_desc_t){ .fn = md_gl_rt_scene_add, .user = scene, .copies = true });
//   md_gl_draw(&frame);
//   md_gl_capture_end();
//   md_gl_rt_scene_build(scene, MD_GL_RT_BUILD_BEST, executor);
//
// It is not of md_gl alone: any solids can be given, and what comes out is arrays that a renderer of its own can take (md_gl_rt_tree_t), as
// rt_trace.glsl reads them.

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#include <md_gl.h>

#include <core/md_vec.h>

struct md_allocator_i;
struct md_executor_t;
struct md_sphere_union_t;

#ifdef __cplusplus
extern "C" {
#endif

typedef struct md_gl_rt_scene_t md_gl_rt_scene_t;

// alloc: is only used on the thread that calls
md_gl_rt_scene_t* md_gl_rt_scene_create(struct md_allocator_i* alloc);
void              md_gl_rt_scene_destroy(md_gl_rt_scene_t* scene);

// Nothing is in it, and the memory stays for what comes
void md_gl_rt_scene_clear(md_gl_rt_scene_t* scene);

// md_gl_capture_fn, the user of which is the scene. What is in copies is kept once, with where these are
void md_gl_rt_scene_add(void* scene, const md_gl_solid_t* solids, size_t count, const md_gl_copies_t* copies);

// Triangles in the world, counter-clockwise seen from outside
typedef struct md_gl_rt_mesh_t {
    const float*    position;       // xyz
    const float*    normal;         // xyz, of length 1
    const uint32_t* index;
    const uint32_t* color;          // Of each triangle, RGBA8. Alpha is its opacity: less than 255, and light passes
    size_t vertex_count;
    size_t triangle_count;
    float  density;                 // Of what they enclose: how much of the light is stopped per unit of length, by the color of the triangles
} md_gl_rt_mesh_t;

void md_gl_rt_scene_add_mesh(md_gl_rt_scene_t* scene, const md_gl_rt_mesh_t* mesh, const struct md_executor_t* ex);

// The surface of a union of spheres (md_sphere_union.h), or those of a solvent excluded one (md_ses_patches_t spheres), the saddles of which
// are added as a mesh (md_ses_saddles_mesh)
typedef struct md_gl_rt_spheres_t {
    const struct md_sphere_union_t* surface;
    const uint32_t* color;          // Of each sphere of the surface, as those of a mesh: alpha is the opacity
    float density;
} md_gl_rt_spheres_t;

void md_gl_rt_scene_add_spheres(md_gl_rt_scene_t* scene, const md_gl_rt_spheres_t* spheres);

typedef enum md_gl_rt_build_t {
    MD_GL_RT_BUILD_BEST = 0,        // For a scene that is looked at for a while
    MD_GL_RT_BUILD_QUICK,           // In a tenth of the time, for one of a few frames: rays take about a fifth longer through it
} md_gl_rt_build_t;

// Into a hierarchy, or one for each set of copies. False when ex was cancelled, and the scene is to be cleared
bool md_gl_rt_scene_build(md_gl_rt_scene_t* scene, md_gl_rt_build_t how, const struct md_executor_t* ex);

typedef struct md_gl_rt_scene_info_t {
    size_t spheres, capsules, triangles;
    size_t translucent;             // Of the triangles and the spheres
    size_t hollows;                 // Of the spheres: which are met from within
    size_t copies;                  // Of what is in any, which is counted once
    size_t nodes;
    md_float3_t box[2];             // Around all, in all copies
    md_float3_t layers[2];          // Around the translucent. The first is above the second where there are none
} md_gl_rt_scene_info_t;

// ### AS IT IS READ ###

// Bytes that go one after the other into one buffer
typedef struct md_gl_rt_span_t {
    const void* data;
    size_t      size;
} md_gl_rt_span_t;

#define MD_GL_RT_MEDIA_MAX 32       // Different densities. What has another one gets the last
#define MD_GL_RT_NO_CHILD  INT32_MAX
#define MD_GL_RT_DOOR      7
#define MD_GL_RT_STACK     48       // That a ray needs for the deepest hierarchy there is made, 16 more with copies

// One or more scenes that were built, with what is above them. It points into them
typedef struct md_gl_rt_tree_t {
    // Six times RGBA32F of each node: the least x of the boxes of its four children, the most, the least y, ...
    md_gl_rt_span_t* nodes;
    size_t           node_spans;
    // RGBA32I of each: a node, or ~(first solid << 3 | count - 1), or ~(door << 3 | MD_GL_RT_DOOR), or MD_GL_RT_NO_CHILD. A door is a node
    // too, that takes a ray to where something is that is drawn in copies: its first child is where to go on, its first three
    // texels the rows of the transform to there
    int*             children;
    size_t           node_count;
    // Three times RGBA32F of each solid: as md_gl_solid_t, its colors as whole numbers. The last of a triangle or a sphere is none: 0, or of a
    // translucent one its opacity, of 255, and what it encloses << 8 (density). Of a hollow 1 << 16 too, and the opacity also where it is
    // 255. Such a sphere has in the place of its second point its first cap and past its last one
    md_gl_rt_span_t* solids;
    size_t           solid_spans;
    // RGBA32F of each, to follow after the solids: what is cut from the spheres (md_sphere_union.h)
    md_gl_rt_span_t  caps;
    // RGBA32UI of each of the first solids, those among which triangles have normals: of its corners, octahedral of two times 16 bits
    md_gl_rt_span_t  normals;
    float            density[MD_GL_RT_MEDIA_MAX];   // The first is 0
    size_t           density_count;
    int              root;                          // Where a ray begins
    md_gl_rt_scene_info_t info;
} md_gl_rt_tree_t;

// Of several, only the first can have meshes or translucent spheres. False and empty when none has anything. Freed with the same alloc
bool md_gl_rt_tree_init(md_gl_rt_tree_t* tree, const md_gl_rt_scene_t* const* scenes, size_t count, struct md_allocator_i* alloc);
void md_gl_rt_tree_free(md_gl_rt_tree_t* tree, struct md_allocator_i* alloc);

#ifdef __cplusplus
}
#endif
