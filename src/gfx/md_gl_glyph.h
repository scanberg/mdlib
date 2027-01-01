#pragma once

//  MD GL - Molecule Dynamics GL
//  Copyright 2020 Robin Skånberg
//
//  LICENSE: see license file

// GLYPHS: a shape at each of many points, of a size, a direction and a color of its own. What values given at points look like: charges
// as spheres, a gradient as arrows, the pieces of a surface as discs along their normals. For shapes given one at a time see md_gl_list.h.
//
//   md_gl_glyphs_t forces = { .alloc = alloc };
//   md_gl_glyphs_set(&forces, &(md_gl_glyph_desc_t){ .shape = MD_GL_GLYPH_ARROW, .count = n, .xyz = xyz, .vector = gradient, .radius_all = 0.1f }, NULL, false);
//   md_gl_glyphs_set_color(&forces, color);
//   ...
//   batch_count += md_gl_glyphs_batch(&batches[batch_count], &forces, pick);
//
// They are ray cast as the atoms are (spheres and sticks of md_gl.h), and drawn, picked and marked with them.

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#include <md_gl.h>

#include <core/md_vec.h>

struct md_allocator_i;
struct md_unitcell_t;

#ifdef __cplusplus
extern "C" {
#endif

typedef enum md_gl_glyph_t {
    MD_GL_GLYPH_SPHERE = 0,     // About its point
    MD_GL_GLYPH_CYLINDER,       // From its point along its vector, with flat ends. A short one is a disc
    MD_GL_GLYPH_ARROW,          // From its point along its vector
} md_gl_glyph_t;

typedef struct md_gl_glyph_desc_t {
    md_gl_glyph_t      shape;
    uint32_t           count;
    const md_float3_t* xyz;
    const float*       radius;      // Of a sphere, a cylinder or the shaft of an arrow. NULL: radius_all
    float              radius_all;

    // Not of spheres. One whose vector or length is no value (NAN) is not shown
    const md_float3_t* vector;      // Where they point to and, without length, how far. Of no extent: along z, and none of an arrow
    const float*       length;      // How far instead, below 0 the other way. NULL: that of the vector times length_scale
    float              length_scale;// 0: 1
    float              anchor;      // Which part of it is at its point: 0 its start, 0.5 its middle, 1 its end

    // Of the head of an arrow, relative to the radius of its shaft. No longer than the arrow
    float              head_radius; // 0: 2
    float              head_length; // 0: 5
} md_gl_glyph_desc_t;

typedef struct md_gl_glyphs_t {
    struct md_allocator_i* alloc;
    // The rest is its own
    md_gl_glyph_t      shape;
    uint32_t           count;
    md_gl_points_t     points;      // md_gl_glyph_points(shape) for each
} md_gl_glyphs_t;

// Their shapes, and where. cell, moved: as in md_gl_points_set_xyz. When the shape or the number is another one than it
// was, they have no colors or flags until they are given
void md_gl_glyphs_set      (md_gl_glyphs_t* glyphs, const md_gl_glyph_desc_t* desc, const struct md_unitcell_t* cell, bool moved);
// One for each. Without: white, and none
void md_gl_glyphs_set_color(md_gl_glyphs_t* glyphs, const uint32_t* color);     // RGBA8, as in md_gl_points_t
void md_gl_glyphs_set_flags(md_gl_glyphs_t* glyphs, const uint8_t* flags);      // MD_GL_FLAG_*
void md_gl_glyphs_free     (md_gl_glyphs_t* glyphs);

// What draws them, each picked as pick and its index (UINT32_MAX: as nothing). False when there are none
bool md_gl_glyphs_batch(md_gl_batch_t* out_batch, const md_gl_glyphs_t* glyphs, uint32_t pick);

// ### SIZES ###

// What a value is
typedef enum md_gl_glyph_size_t {
    MD_GL_GLYPH_SIZE_LENGTH = 0,    // A length: as it is
    MD_GL_GLYPH_SIZE_AREA,          // An area: the radius of a disc of it
    MD_GL_GLYPH_SIZE_OTHER,         // Anything else: relative to the magnitude which one of a hundred is above
} md_gl_glyph_size_t;

// The size of a glyph for each of the values, times the scale. A length keeps the sign of its value. A radius has none, and of
// MD_GL_GLYPH_SIZE_OTHER it is the square root, so that the cross section goes with the value. 0 for what is no value (NAN)
void md_gl_glyph_sizes(float* out_sizes, const float* values, size_t count, md_gl_glyph_size_t kind, bool radius, float scale);

// ### POINTS ###

// What md_gl_glyphs_set uploads, without GL: how many points a glyph has, 1 of a sphere and 2 of each stick, and those of all of them
uint32_t md_gl_glyph_points(md_gl_glyph_t shape);
void     md_gl_glyph_write (md_float3_t* out_xyz, float* out_radius, const md_gl_glyph_desc_t* desc);

#ifdef __cplusplus
}
#endif
