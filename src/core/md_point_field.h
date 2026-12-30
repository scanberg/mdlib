#pragma once

// VALUES GIVEN AT POINTS ON A SURFACE, as a field over all of it: what a solvation model has for the pieces its cavity is divided into
// (charges, energies, decay lengths), or anything else that is sampled there. At x it is the mean of the points about it, each by its
// area a and by a Gaussian of its own exponent w:
//
//   f(x) = sum a_j v_j exp(-w_j |x - r_j|^2) / sum a_j exp(-w_j |x - r_j|^2)
//
// So it is smooth, never beyond the values it is between, and it goes across the seams of a surface made of parts (md_sphere_union.h).
// A point reaches about as far as the next one.
//
// The values can be smoothed first, along the surface, by the heat equation over the points that are next to each other. It keeps
// sum a_j v_j, so what adds up over the surface is the same however smooth, and nothing goes across a gap.
//
//   md_point_field_t field;
//   md_point_field_init(&field, &(md_point_field_desc_t){ .xyz = xyz, .value = value, .area = area, .count = n }, alloc);
//   md_gl_surface_points_set(&points, &field);      // To color a surface by it (md_gl_surface.h)

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#include <core/md_colormap.h>
#include <core/md_vec.h>

struct md_allocator_i;

typedef struct md_point_field_desc_t {
    const md_float3_t* xyz;
    const float*       value;       // Of a density (per area), not a total of the point. NAN: a point without one, which takes no part
    const float*       area;        // Of the surface that each stands for. NULL: they are alike. A point of next to none takes no part
    const float*       exponent;    // NULL: 1 / (2 h^2), h how far apart the points are
    size_t             count;
    float              smoothing;   // The width of what a single point would become, sqrt(2 D t) of the heat equation. 0: as they are
} md_point_field_desc_t;

typedef struct md_point_field_t {
    struct md_allocator_i* alloc;
    uint32_t     count;             // Of those that take part
    md_float4_t* point;             // Two each: where it is and its value, then its area and exponent. In order of the cells
    uint32_t*    cell_offset;       // Cell i has the points cell_offset[i] to cell_offset[i + 1]
    md_float3_t  origin;            // Of the cells, which go along x first. A point reaches no further than the next cell
    float        cell_size;
    int          dim[3];
    float        spacing;           // How far apart the points are
    md_value_span_t span;           // Of the values, as smoothed
} md_point_field_t;

#ifdef __cplusplus
extern "C" {
#endif

// alloc owns what is in it, all of which is written anew
void md_point_field_init(md_point_field_t* out, const md_point_field_desc_t* desc, struct md_allocator_i* alloc);
void md_point_field_free(md_point_field_t* field);

// The value at x and its gradient there (either can be NULL). False, and 0, where no point is near
bool md_point_field_eval(float* out_value, md_float3_t* out_gradient, const md_point_field_t* field, md_float3_t x);

#ifdef __cplusplus
}
#endif
