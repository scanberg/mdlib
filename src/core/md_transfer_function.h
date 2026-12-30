#pragma once

// TRANSFER FUNCTIONS: what a value looks like in a volume that is seen through. A color map gives the color over a range of values,
// and a curve through points the opacity over the same range:
//
//   t     = (value - range_beg) / (range_end - range_beg), clamped to [0, 1]
//   color = the color map at t
//   alpha = opacity * curve(t), the curve straight between its points and level beyond the first and the last
//
// The curve is in [0, 1] and the opacity scales it: the curve says where the volume is seen and the opacity how much. The points are
// in t, so they move with the range.
//
//   md_transfer_function_t tf = md_transfer_function_default();
//   md_transfer_function_set_range(&tf, lo, hi);
//   md_transfer_function_ramp(&tf, 0.2f);
//   md_transfer_function_write(rgba, 256, &tf);     // The texture of md_gl_volumes_draw

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#include <core/md_colormap.h>

#define MD_TRANSFER_FUNCTION_MAX_POINTS 16

typedef struct md_transfer_function_point_t {
    float t;                    // Where over the range, 0 to 1
    float alpha;                // Of the curve, 0 to 1
} md_transfer_function_point_t;

typedef struct md_transfer_function_t {
    md_colormap_t colormap;
    float range_beg;            // The values at t 0 and 1. A range may run backwards
    float range_end;
    bool  symmetric;            // The range is kept around 0, for values of both signs (md_transfer_function_set_range)
    float opacity;              // The alpha where the curve is 1: of a slab 1/150 of the volume thick (md_gl_volumes_draw)
    int   num_points;           // At least 1, in order of t
    md_transfer_function_point_t points[MD_TRANSFER_FUNCTION_MAX_POINTS];
} md_transfer_function_t;

#ifdef __cplusplus
extern "C" {
#endif

// Viridis over [0, 1], an opacity of 0.1 and a curve from 0 at t = 0 to 1 at t = 1
md_transfer_function_t md_transfer_function_default(void);

// t of a value, in the middle for a range of no extent. And the value at t
float md_transfer_function_param(const md_transfer_function_t* tf, float value);
float md_transfer_function_value(const md_transfer_function_t* tf, float t);

// The curve at t, 0 to 1: not times the opacity
float md_transfer_function_curve(const md_transfer_function_t* tf, float t);

// The alpha at count values of t evenly from 0 to 1, into out[i * stride]
void md_transfer_function_write_alpha(float* out, size_t count, size_t stride, const md_transfer_function_t* tf);

// The color and the alpha of the same, RGBA: the pixels of a texture
void md_transfer_function_write(float* out_rgba, size_t count, const md_transfer_function_t* tf);

// Adds a point in its place, clamped to [0, 1]. Its index, or -1 when there is no room
int  md_transfer_function_insert(md_transfer_function_t* tf, float t, float alpha);
// Not the last one there is, for which it is false
bool md_transfer_function_remove(md_transfer_function_t* tf, int i);
// Not past its neighbors
void md_transfer_function_move(md_transfer_function_t* tf, int i, float t, float alpha);

// When symmetric, the range around 0 which reaches the larger of them
void md_transfer_function_set_range(md_transfer_function_t* tf, float beg, float end);

// Curves to start from: 0 up to t = from, and rising to 1 at t = 1. And for values of both signs: 0 within 'from' of the middle, rising
// to 1 at either end
void md_transfer_function_ramp(md_transfer_function_t* tf, float from);
void md_transfer_function_ramp_magnitude(md_transfer_function_t* tf, float from);

// Of all that decides what a value looks like
uint64_t md_transfer_function_hash(const md_transfer_function_t* tf);

#ifdef __cplusplus
}
#endif
