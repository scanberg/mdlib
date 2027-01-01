#pragma once

//  MD GL - Molecule Dynamics GL
//  Copyright 2020 Robin Skånberg
//
//  LICENSE: see license file

// Ray tracing: the light at the surfaces of the G-buffer (md_gl_gbuffer.h), by paths through the whole of the scene (md_gl_rt_scene.h) rather than
// what of it is on screen: the shadows, the ambient occlusion, and what light the surfaces pass on to each other. Everything runs in
// fragment shaders, as OpenGL 4.1 has nothing else.
//
//   md_gl_rt_tree_t tree;
//   md_gl_rt_tree_init(&tree, &scene, 1, alloc);
//   md_gl_rt_set_scene(rt, &tree, NULL, false);
//   md_gl_rt_tree_free(&tree, alloc);
//   // Each frame, once the surfaces are drawn, and before the post-processing (md_gl_post.h):
//   md_gl_rt_light_t light = md_gl_rt_trace(rt, &(md_gl_rt_desc_t){ .gbuffer = &gbuffer, .camera = camera, ... });
//   md_gl_rt_shade_layers(rt, &light, gbuffer.radiance);        // Where something translucent was drawn
//   input.traced = light.traced;
//
// It goes on from frame to frame: samples are added to those there are for as long as nothing changes. What it gives comes with how much of
// it to use, by how certain it is, so that the light found in screen space is where it starts from, and its noise is filtered until there
// is none. When the view moves the samples go along with the surfaces they were found at, for as long as they are worth something: the
// lights turn with the view.
//
// What light passes through (translucent surfaces and what they enclose, volumes through a transfer function) takes part as all else
// does. It is not in the G-buffer but drawn over it, into its radiance, and what it is lit by is put there once it has been drawn
// (md_gl_rt_shade_layers): the image of it is scaled by its light as traced over that with nothing in the way.

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#include <md_gl_gbuffer.h>
#include <md_gl_post.h>
#include <md_gl_rt_scene.h>
#include <md_gl_volume.h>

#include <core/md_vec.h>

struct md_allocator_i;
struct md_executor_t;

#ifdef __cplusplus
extern "C" {
#endif

// The programs, the scene, and what was found of the one view it is for
typedef struct md_gl_rt_t md_gl_rt_t;

// NULL if a program does not build, which is logged. Nothing is traced with that. Those that trace are built when a scene first needs them
md_gl_rt_t* md_gl_rt_create(void);
void        md_gl_rt_destroy(md_gl_rt_t* rt);

// ### THE SCENE ###

// How many solids there can be in one: what the GPU can read, of which some take part of
size_t md_gl_rt_solids_max(void);

// How far what is given may be from what is drawn (md_gl_capture_desc_t), which the light starts at: it leaves by as much more
typedef struct md_gl_rt_tolerance_t {
    float error;
    float error_distance;           // Per unit of length from the eye
    float error_max;
    md_float3_t eye;
} md_gl_rt_tolerance_t;

// Copies it to the GPU, in place of the one there is. The samples go on, for the caller to say whether it is another one (scene_key). often: in
// every frame, of about the same size. tree: NULL for none, tolerance: NULL for what is as it is drawn
void md_gl_rt_set_scene(md_gl_rt_t* rt, const md_gl_rt_tree_t* tree, const md_gl_rt_tolerance_t* tolerance, bool often);

// A volume seen through a transfer function (md_gl_volumes_draw): a medium that stops light by its opacity, and scatters it in all directions by
// its color. Its textures are read whenever something is traced, and by the call that sets it
typedef struct md_gl_rt_volume_t {
    uint32_t      values;           // 3D
    uint32_t      transfer;         // 2D, N x 1: a color and an opacity
    float         range_beg;
    float         range_end;
    md_float4x4_t model;            // From its own coordinates, [0, 1]^3, to the world
    md_float4_t   planes[MD_GL_VOLUME_MAX_PLANES];      // In its own: what is behind any is cut off
    uint32_t      plane_count;
} md_gl_rt_volume_t;

#define MD_GL_RT_VOLUMES_MAX 3      // More are left out

// In place of those there are, for whichever scene
void md_gl_rt_set_volumes(md_gl_rt_t* rt, const md_gl_rt_volume_t* volumes, size_t count, const struct md_executor_t* ex);

typedef struct md_gl_rt_info_t {
    md_gl_rt_scene_info_t scene;
    size_t volumes;
    size_t bytes;                   // Of the scene, on the GPU
} md_gl_rt_info_t;

// Of what is traced
const md_gl_rt_info_t* md_gl_rt_info(const md_gl_rt_t* rt);

// ### SURFACES ###

// The triangles of surfaces (md_gl_surface.h) in the world, the opaque and the translucent, each with the color at its middle and what it
// encloses. They are read back from the GPU, and added to a scene on any thread
typedef struct md_gl_rt_surfaces_t md_gl_rt_surfaces_t;

md_gl_rt_surfaces_t* md_gl_rt_surfaces_read(const md_gl_surface_t* surfaces, size_t count);
void md_gl_rt_surfaces_add(md_gl_rt_scene_t* scene, const md_gl_rt_surfaces_t* surfaces, const struct md_executor_t* ex);
void md_gl_rt_surfaces_free(md_gl_rt_surfaces_t* surfaces);

// ### THE LIGHT ###

#define MD_GL_RT_SCALE_MAX 4        // Of moving_scale

typedef struct md_gl_rt_desc_t {
    const md_gl_gbuffer_t* gbuffer;
    md_gl_camera_t  camera;         // It was drawn with
    const float*    proj_still;     // Its projection without the jitter, by which it is told whether the view is the same. NULL: that of the camera
    const float*    proj_layers;    // That the translucent were drawn with, NULL: that of the camera
    md_gl_shading_t shading;        // As the post-processing has it. The radius of the key light is how soft its shadows are
    float layers_roughness;         // That the translucent are drawn with (md_gl_surfaces_desc_t): what is drawn is scaled by how much more or less
                                    // light than it has the rays find. 0: 0.3
    bool  shadows;                  // Those of the key light at the surfaces seen, else they are lit as if there were none
    uint64_t scene_key;             // Of the scene: another starts it over, as does another view or light
    int   bounces;                  // Surfaces a path may meet, 0: shadows and ambient occlusion alone
    float bounce_light;             // How much they pass on of the light that their color reflects, 1: all
    int   samples;                  // Per pixel,
    int   parts;                    // over so many: one part of the image each time. 0: 1
    // Asked after those, of a view that stands still: whether there is time for as many again, in this frame too. They are filtered once, at
    // the end. NULL: no
    bool (*more)(void* user);
    void* more_user;
    int   samples_max;              // Then it is done
    int   carry_most;               // Samples that what was found from the last view is worth, at most: they stay among those of this one
    bool  followed;                 // The scene is another one than the last frame's, but the same elsewhere: with what was found all the same
    float moved;                    // About how far
    bool  moving;                   // Another view is to come: samples for one part of the image and for what was not seen before, and a
                                    // quicker filter
    int   moving_scale;             // While it moves: all of it for one pixel in so many along either side,
    int   key_samples;              // and those of the key light, of all pixels: little of what was found before is still true
    bool  beside;                   // Seen from a point beside that of the last view, which stands still and stays the last: the light is what
                                    // was found for that one, and samples are only of what it did not see
} md_gl_rt_desc_t;

typedef struct md_gl_rt_light_t {
    md_gl_traced_light_t traced;    // For the post-processing
    uint32_t layers;                // For md_gl_rt_shade_layers, 0 without any
    int      layers_scale;
    int      samples;               // Per pixel so far, in all parts of the image. None while the view moves
    bool     done;
} md_gl_rt_light_t;

// Adds samples for the surfaces of the G-buffer. There is no light until all parts of the image have some. The state of GL is left as it was,
// but for the textures bound
md_gl_rt_light_t md_gl_rt_trace(md_gl_rt_t* rt, const md_gl_rt_desc_t* desc);

// Lights what was drawn of the translucent into the radiance of the G-buffer
void md_gl_rt_shade_layers(md_gl_rt_t* rt, const md_gl_rt_light_t* light, uint32_t radiance);

// Whether some parts of the image have a sample that the others are yet to get. The points of the pixels that the translucent are seen from
// (proj_layers) are to stay until they have: each part would else only ever see some of them, and not those that are drawn
bool md_gl_rt_between_parts(const md_gl_rt_t* rt);

// Forgets the samples there are. first_sample: of the sequence of random numbers
void md_gl_rt_restart(md_gl_rt_t* rt, int first_sample);

// Frees what views beside are made in, for as long as there are none
void md_gl_rt_drop_beside(md_gl_rt_t* rt);

#ifdef __cplusplus
}
#endif
