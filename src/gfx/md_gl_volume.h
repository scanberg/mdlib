#pragma once

//  MD GL - Molecule Dynamics GL
//  Copyright 2020 Robin Skånberg
//
//  LICENSE: see license file

// Volumes of values, drawn from their texture: seen through a transfer function, on planes through them, or as isosurfaces without a
// mesh. OpenGL 4.1 core.
//
//   md_gl_volumes_t* volumes = md_gl_volumes_create();
//   ...
//   glTexImage3D(GL_TEXTURE_3D, 0, GL_R32F, ...);
//   md_gl_volumes_touch(volumes, texture);
//   ...
//   // Over the opaque scene of the G-buffer
//   md_gl_volumes_draw(volumes, &(md_gl_volume_desc_t){
//       .target = { .width = gbuffer.width, .height = gbuffer.height, .depth = gbuffer.depth, .color = md_gl_gbuffer_radiance(&gbuffer), .clear = true },
//       .camera = { .view = view, .proj = proj },
//       .volume = texture, .model = texture_to_world,
//       .transfer_function = transfer_function, .range_beg = tf.range_beg, .range_end = tf.range_end,
//       .linear = true,
//   });
//
// A volume is a 3D texture of one component (R32F), filtered linearly and clamped to its edge, of whoever made it. It takes up the unit
// cube of its own coordinates, which model places in the world.

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#include <md_gl_gbuffer.h>
#include <md_gl_post.h>
#include <md_gl_surface.h>

#include <core/md_vec.h>

#ifdef __cplusplus
extern "C" {
#endif

// The programs, and what is known of the volumes drawn: the least and the most value of each block of theirs, for a ray to pass over
// where there is nothing to see
typedef struct md_gl_volumes_t md_gl_volumes_t;

// NULL if a program does not build, which is logged. Nothing is drawn with that
md_gl_volumes_t* md_gl_volumes_create(void);
void             md_gl_volumes_destroy(md_gl_volumes_t* ctx);

// ### VALUES ###

// To be called whenever the texels of a volume are others than they were, or its storage. What is known of it is found anew then, and
// only then
void md_gl_volumes_touch(md_gl_volumes_t* ctx, uint32_t volume);

// Another one after every touch of the volume, and never one that any had before. 0 for one never touched nor drawn
uint64_t md_gl_volumes_version(const md_gl_volumes_t* ctx, uint32_t volume);

// Another one after a touch of any of them
uint64_t md_gl_volumes_version_any(const md_gl_volumes_t* ctx);

// The least and the most of its values. It waits for the GPU the first time after a touch
bool md_gl_volumes_range(md_gl_volumes_t* ctx, uint32_t volume, float* out_min, float* out_max);

// How many of its values are in each of so many bins, which divide [lo, hi] evenly. Those outside of it are in none. Exact up to
// 2^24 in a bin. NULL if it can not be made. It is kept until the next call for another volume, range or number of bins, or
// after a touch, and waits for the GPU when it is made
const float* md_gl_volumes_histogram(md_gl_volumes_t* ctx, uint32_t volume, float lo, float hi, int bins);

// ### TARGET ###

typedef struct md_gl_volume_target_t {
    int width, height;
    uint32_t depth;             // Of the opaque scene, reversed as that of the G-buffer, where the rays end. 0: nothing there
    uint32_t color;             // Premultiplied, blended over what is there. 0: the framebuffer bound
    uint32_t distance;          // RG16F. How far away what is seen is: radiance_depth of the G-buffer. 0 for none. Not of isosurfaces
    bool     clear;             // Both, first. Not of the framebuffer bound, which is the caller's to clear
} md_gl_volume_target_t;

// The part of a volume to be shown, a box in its own coordinates. {0} is all of it
typedef struct md_gl_volume_box_t {
    md_float3_t min, max;
} md_gl_volume_box_t;

// ### THROUGH A TRANSFER FUNCTION ###

#define MD_GL_VOLUME_MAX_PLANES 8

// A plane through a volume, for its values there instead of the volume
typedef struct md_gl_volume_slice_t {
    md_float4_t   plane;        // n (xyz) and d (w), n . x + d = 0, in the coordinates of the volume
    md_float4x4_t rect;         // From those to the rectangle shown of it, [0, 1] in x and y. It may reach past the volume, where the
                                // values at its faces carry on
    float         opacity;      // 0: only its edge
    uint32_t      image;        // 3D, W x H x 1, R32F: its values over the rectangle, for a resolution of its own. 0: those of the volume
    md_float4_t   edge;         // The color of a line around it, on a dark halo. Alpha 0: none
} md_gl_volume_slice_t;

typedef struct md_gl_volume_desc_t {
    md_gl_volume_target_t target;
    md_gl_camera_t camera;              // Of the current frame only
    uint32_t       volume;
    md_float4x4_t  model;               // To the world
    md_gl_volume_box_t box;

    uint32_t       transfer_function;   // 2D, N x 1, RGBA (md_transfer_function_write): the alpha is that of a slab 1/150 of the volume thick
    float          range_beg;           // The values it spans
    float          range_end;
    bool           linear;              // Its colors are taken to be sRGB and written linear, for the radiance of the G-buffer. Else as they are

    const md_float4_t* planes;          // The volume is cut by: n . x + d >= 0 is kept, in its own coordinates
    uint32_t       plane_count;         // Up to MD_GL_VOLUME_MAX_PLANES

    const md_gl_volume_slice_t* slices; // NULL: the volume. Else these and not the volume, the nearest in front. The volume may be 0 when
    uint32_t       slice_count;         // each has an image. Up to MD_GL_VOLUME_MAX_PLANES
    float          slice_edge;          // Half the width of the line around them, in pixels of the target

    bool           fast;                // At half the resolution, for a view that moves: enlarged without crossing the edges of the depth.
                                        // Not of slices
    bool           dither;              // Another pattern of samples every time, for what averages the frames
} md_gl_volume_desc_t;

// True when the target holds the result: cleared, or drawn into. The state of GL is left as it was, but for the textures bound
bool md_gl_volumes_draw(md_gl_volumes_t* ctx, const md_gl_volume_desc_t* desc);

// ### ISOSURFACES ###
//
// Of the volume as it is, filtered linearly, for one which changes too often to make a mesh of. Rays take a sample per voxel and find
// each crossing between two of them, so what is thinner than a voxel along the ray can be missed. Else they look as the meshes of
// md_gl_surface.h do, and those are better where there is one: finer, and all of them in one composite.

#define MD_GL_VOLUME_MAX_ISOSURFACES 8

// Its inside is where the field is further from zero than the value: at or above one that is not negative, at or below a negative one
typedef struct md_gl_volume_isosurface_t {
    float       value;
    md_float4_t color;                  // Alpha: how much it covers
    float       optical_density;        // Of its inside, as that of md_gl_surface_t
} md_gl_volume_isosurface_t;

typedef struct md_gl_volume_isosurfaces_desc_t {
    md_gl_volume_target_t target;
    md_gl_camera_t camera;
    uint32_t       volume;
    md_float4x4_t  model;
    md_gl_volume_box_t box;

    const md_gl_volume_isosurface_t* surfaces;
    uint32_t       surface_count;       // Up to MD_GL_VOLUME_MAX_ISOSURFACES

    md_gl_surface_coloring_t coloring;  // Not by the values of vertices. Of these, both over the same box as the volume, at a resolution
    uint32_t       color_volume;        // of their own
    uint32_t       field_volume;
    uint32_t       field_colormap;      // 2D, N x 1
    float          field_range_beg;     // What the color map spans
    float          field_range_end;
    md_gl_isolines_t isolines;          // Of MD_GL_SURFACE_FIELD

    float          roughness;           // As in md_gl_surfaces_desc_t
    float          ior;
    md_gl_shading_t shading;
} md_gl_volume_isosurfaces_desc_t;

// Over the target. True as of md_gl_volumes_draw. The state of GL is left as it was, but for the textures bound
bool md_gl_volumes_draw_isosurfaces(md_gl_volumes_t* ctx, const md_gl_volume_isosurfaces_desc_t* desc);

// Into the G-buffer, whatever their alpha, for it to light them: of the target only its size is used, and nothing of the shading. Before the ones
// over it
bool md_gl_volumes_draw_isosurfaces_opaque(md_gl_volumes_t* ctx, const md_gl_volume_isosurfaces_desc_t* desc, const md_gl_gbuffer_t* gbuffer);

// ### COLOR VOLUMES ###
//
// The colors of points, atoms for example, carried to the voxels of a volume, for MD_GL_SURFACE_COLOR_VOLUME: at each the mean of all of
// them by the Gaussians exp(-power |x - p|^2 / (2 sigma^2)), of which the nearest count however far away they are.

typedef struct md_gl_volume_points_t {
    const md_float4_t* xyzs;            // Where they are and their sigma, 0.1 or more
    const uint32_t*    colors;          // RGBA8
    size_t             count;
    float              power;           // 0: 4. The larger, the sharper the border between two colors
} md_gl_volume_points_t;

// dim: voxels along each side. index_to_world: from the index of a voxel to its center. Without GL
void md_gl_color_volume_write(uint32_t* out_colors, const int dim[3], const md_float4x4_t* index_to_world, const md_gl_volume_points_t* points);

// The same into a texture of that size, RGBA8, by the GPU where it has compute shaders (OpenGL 4.3)
void md_gl_volumes_color_volume(md_gl_volumes_t* ctx, uint32_t color_volume, const int dim[3], const md_float4x4_t* index_to_world, const md_gl_volume_points_t* points);

#ifdef __cplusplus
}
#endif
