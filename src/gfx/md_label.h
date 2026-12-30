#pragma once

//  MD LABEL
//  Copyright 2020 Robin Skånberg
//
//  LICENSE: see license file

// LABELS: short texts at points of a scene. Where they are in an image, how large, and whether something is in front of them. Without a
// graphics API: md_gl_label.h draws them, and whoever draws text on their own takes the places from here.
//
//   const md_label_view_t view = { .view = V, .proj = P, .width = w, .height = h };
//   md_label_boxes(boxes, labels, count, &view);
//   ... move those which overlap, by their offsets
//   md_gl_labels_draw(ctx, labels, count, &view, gbuffer.depth);
//
// They are not kept from overlapping: which of them give way, and where to, is up to the caller, who has the boxes for it.
//
// Pixels are those of the image, from its lower left corner, y up. Colors are RGBA8 (md_gl.h) as displayed, with a straight alpha.
//
// There is one font, DejaVu Sans, with a fixed set of characters: ASCII, Latin-1, Greek, super- and subscripts, some signs and arrows. No
// others, no kerning, and no scripts written from the right or joined. What it does not have is an empty box.

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#include <core/md_str.h>
#include <core/md_vec.h>

#ifdef __cplusplus
extern "C" {
#endif

// How a label looks. Lengths are in pixels, times the pixel_scale of the view. {0} is black on nothing, centered on its point
typedef struct md_label_style_t {
    float       size;           // Of the font: that of an em. 0: 14
    uint32_t    color;          // 0: black
    uint32_t    halo;           // Around the characters, to tell them from what is behind. 0: none
    float       halo_width;     // 0: 1.5. No wider than the font has room for: 1.7 at a size of 14, and more with it
    uint32_t    background;     // Of a box behind the text. 0: none
    float       padding;        // From the text to the edges of its box, with a background or not
    float       rounding;       // Radius of the corners of the background
    md_float2_t align;          // Where the box is relative to its point: 0 centered on it, 1 to the right or above, -1 to
                                // the left or below
    bool        on_top;         // Never hidden by the scene
} md_label_style_t;

typedef struct md_label_t {
    md_float3_t xyz;            // Its point, in the world
    float       radius;         // Of what it names, an atom for example: that does not hide its own label. In the lengths of xyz
    md_str_t    text;           // UTF-8. Of several lines with \n, aligned as the box is
    md_float2_t offset;         // Moves its box, in pixels times the pixel_scale. For the caller to set it apart from others
    const md_label_style_t* style; // NULL: {0}
} md_label_t;

typedef struct md_label_view_t {
    md_float4x4_t view;         // World to view
    md_float4x4_t proj;         // View to clip, perspective or orthographic. What it is off center is the jitter of the frame, which the
                                // labels do not have
    int   width, height;        // Of the image, in pixels
    float pixel_scale;          // Pixels for each one of a style: 2 for a display with twice as many, or an image twice as large. 0: 1
} md_label_view_t;

// Where a label is in the image
typedef struct md_label_box_t {
    md_float2_t point;          // That its point is at
    md_float2_t min, max;       // Its box: the text, the padding, the offset. The halo can go past it
    float       distance;       // Of its point along the view axis
    bool        shown;          // Its point is between the near and the far plane, and some of its box in the image. When its point is not,
                                // the rest is 0
} md_label_box_t;

// ### EXTENTS ###

// The width and height of a text, without padding. Each line is as high as the next, whatever is in it: from below the lowest character
// to as far above a capital, whose middle is that of the line
md_float2_t md_label_size(md_str_t text, float size);

// One for each of the labels, in their order
void md_label_boxes(md_label_box_t* out_boxes, const md_label_t* labels, size_t count, const md_label_view_t* view);

// ### WHAT IS IN FRONT ###
//
// A label is hidden as a whole, by what is in front of its point and not of its text. That is looked up in the depth of the scene (as in
// md_gl_gbuffer_t: 1 at the near plane, 0 at the far plane), at the texels about its point. How much of these is free is how much of the
// label shows, which so does not jump from one to the other as the view turns.

// Where to look: the point in the depth image as a fraction of it, with the jitter, and the depth there above which something is in
// front. 2 where nothing can be
md_float3_t md_label_probe(const md_label_t* label, const md_label_view_t* view);

// How much of a label shows, from 0 to 1, for who draws it without md_gl_label.h. depth: read back from the renderer, its lowest row
// first, of a size of its own
float md_label_visibility(md_float3_t probe, const float* depth, int width, int height);

// ### FONT ###

typedef struct md_label_glyph_t {
    uint32_t code;              // Unicode
    int16_t  x, y;              // In the texture
    int16_t  width, height;     // 0 for a space
    int16_t  left, bottom;      // From where the character is written, on the line, to the lower left of that. In texels
    float    advance;           // To where the next one is written, of an em
} md_label_glyph_t;

// Its characters are in one texture, a byte for a texel: the distance to the outline, 128 on it, and 1 and 255 range texels outside and
// inside of it
typedef struct md_label_font_t {
    const uint8_t* texels;      // The lowest row first
    int   width, height;
    float em;                   // Texels
    float range;                // Texels
    float ascent, descent;      // Of a line from where it is written, of an em. Both above 0
    const md_label_glyph_t* glyphs; // By their code from the second on. The first is that of what is not there
    size_t glyph_count;
} md_label_font_t;

const md_label_font_t* md_label_font(void);

// That of a character, the first where there is none
const md_label_glyph_t* md_label_glyph(uint32_t code);

// ### QUADS ###

// What md_gl_labels_draw uploads: one after another, blended in this order. 64 bytes
typedef struct md_label_quad_t {
    float    rect[4];           // Lower left and size, in pixels
    float    texels[4];         // Lower left and size in the font. Of a background, without a size, its rounding in pixels first
    float    probe[3];
    float    scale;             // Pixels of a texel. 0: a background
    uint32_t color;
    float    grow;              // Pixels that the outline is moved out by, for a halo
    uint32_t pad[2];
} md_label_quad_t;

// At most how many the labels have
size_t md_label_quad_count(const md_label_t* labels, size_t count);

// Those of the labels shown, the farthest label first. Returns how many
size_t md_label_quads(md_label_quad_t* out_quads, const md_label_t* labels, size_t count, const md_label_view_t* view);

#ifdef __cplusplus
}
#endif
