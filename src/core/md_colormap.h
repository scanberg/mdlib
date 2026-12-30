#pragma once

// COLOR MAPS AND SCALES. How values become colors: a map is the colors, a scale is a map spread over a range of values. Colors are
// RGBA with R in the lowest byte, as those of the atoms (md_color.h).
//
// A scale knows nothing of units: its range is in that of the values.

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#include <core/md_str.h>

// The maps, in the order of ImPlot's
typedef enum md_colormap_t {
    MD_COLORMAP_NONE = -1,
    // Qualitative: a few colors which are easy to tell apart, for things which have no order
    MD_COLORMAP_DEEP,
    MD_COLORMAP_DARK,
    MD_COLORMAP_PASTEL,
    MD_COLORMAP_PAIRED,
    // Continuous. Of values which go from low to high
    MD_COLORMAP_VIRIDIS,
    MD_COLORMAP_PLASMA,
    MD_COLORMAP_HOT,
    MD_COLORMAP_COOL,
    MD_COLORMAP_PINK,
    MD_COLORMAP_JET,
    MD_COLORMAP_TWILIGHT,       // Cyclic: its ends are the same color
    // Of values on both sides of something, which is light: a charge, a potential
    MD_COLORMAP_RDBU,           // Red below, blue above
    MD_COLORMAP_BRBG,
    MD_COLORMAP_PIYG,
    MD_COLORMAP_SPECTRAL,
    MD_COLORMAP_GREYS,          // From white to black
    MD_COLORMAP_COUNT
} md_colormap_t;

// The range may run backwards, which reverses the map
typedef struct md_color_scale_t {
    md_colormap_t map;
    float beg, end;             // The values which have the first and the last color of the map
} md_color_scale_t;

// What values reach: all of them, and all but the hundredth at either end, which a scale is better made for when a few are far from
// the rest. Those which are no value (NAN) are not counted
typedef struct md_value_span_t {
    float min, max;
    float lo, hi;
    size_t count;               // 0: there are none, and the rest is 0
} md_value_span_t;

// The color of what has no value: a NAN, which is how attributes mark it, or of what is no map
#define MD_COLOR_NO_VALUE 0xFF808080u

#ifdef __cplusplus
extern "C" {
#endif

// "Viridis", "RdBu"; "" for what is no map
const char* md_colormap_name(md_colormap_t map);

// The map of a name, in upper or lower case. MD_COLORMAP_NONE when there is none of that name
md_colormap_t md_colormap_from_name(md_str_t name);

bool md_colormap_is_qualitative(md_colormap_t map);

// The color at t, from 0 at the first to 1 at the last and clamped to those. Between the colors of a continuous map it is mixed,
// in 255 steps from each to the next. A qualitative map has one of its colors: each has an equal part of the way.
uint32_t md_colormap_sample(md_colormap_t map, float t);

// Writes count colors evenly from the first to the last: the pixels of a texture, or of a legend
void md_colormap_write(uint32_t* out_colors, size_t count, md_colormap_t map);

md_value_span_t md_value_span(const float* values, size_t count);

// The value which the fraction q of them, from 0 to 1, are below: of the values as they are or, when magnitude, without their sign.
// Not counting those which are no value. 0 for none
float md_value_quantile(const float* values, size_t count, double q, bool magnitude);

// The range of a scale for values from lo to hi: that, or when symmetric the one around 0 which reaches the larger of them.
// Zero has the middle color of the map then, as a diverging map needs it.
void md_color_scale_set_range(md_color_scale_t* scale, float lo, float hi, bool symmetric);

// Where a value is on the scale: 0 at beg, 1 at end, and clamped to those. In a range of no extent every value is in the middle.
// NAN stays NAN.
float md_color_scale_param(const md_color_scale_t* scale, float value);

// The color of a value
uint32_t md_color_scale_color(const md_color_scale_t* scale, float value);

#ifdef __cplusplus
}
#endif
