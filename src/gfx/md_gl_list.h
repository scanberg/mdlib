#pragma once

//  MD GL - Molecule Dynamics GL
//  Copyright 2020 Robin Skånberg
//
//  LICENSE: see license file

// Shapes given one at a time, as batches of primitives (md_gl.h): boxes, axes, arrows, markers. For what is few and changes, or
// is made anew for every frame.
//
//   md_gl_list_t list = { .alloc = alloc };
//   ...
//   md_gl_list_clear(&list);
//   md_gl_list_box(&list, lo, hi, NULL, 0xFFFFFFFF);
//   md_gl_list_arrow(&list, from, to, 0.1f, 0.2f, 0.5f, color, pick);
//
//   const size_t cap = md_gl_list_batch_count(&list);
//   md_gl_batch_t* batches = md_alloc(frame_alloc, cap * sizeof(md_gl_batch_t));
//   const size_t count = md_gl_list_batches(batches, cap, &list);
//
// They are drawn in the order they are given in, which matters where the caller blends them.

#include <md_gl.h>

#ifdef __cplusplus
extern "C" {
#endif

// pick is what it picks as, UINT32_MAX for nothing. A normal of 0 is that of the triangle, of a line it is not used.
typedef struct md_gl_vertex_t {
    md_float3_t xyz;
    uint32_t    color;      // RGBA8
    md_float3_t normal;
    uint32_t    pick;
} md_gl_vertex_t;

typedef struct md_gl_run_t {
    md_gl_prim_t kind;
    uint32_t     first;     // Vertex, a multiple of what a primitive has of them
    uint32_t     count;     // Vertices
} md_gl_run_t;

typedef struct md_gl_list_t {
    struct md_allocator_i* alloc;
    float           line_width; // In pixels, 0 for 1
    md_gl_vertex_t* vertices;   // md_array
    float*          radii;      // md_array, per vertex: of spheres and cones
    md_gl_run_t*    runs;       // md_array
    bool            uploaded;
    md_gl_points_t  points;
    md_gl_buffer_t  normals;
} md_gl_list_t;

void md_gl_list_clear(md_gl_list_t* list);
void md_gl_list_free (md_gl_list_t* list);

// Two vertices per line, three per triangle. tint is multiplied with their colors, NULL for as they are.
void md_gl_list_points   (md_gl_list_t* list, const md_gl_vertex_t* vertices, size_t count, float radius, const md_float4_t* tint);
void md_gl_list_lines    (md_gl_list_t* list, const md_gl_vertex_t* vertices, size_t count, const md_float4_t* tint);
void md_gl_list_triangles(md_gl_list_t* list, const md_gl_vertex_t* vertices, size_t count, const md_float4_t* tint);

// Lines
void md_gl_list_line     (md_gl_list_t* list, md_float3_t from, md_float3_t to, uint32_t color);
void md_gl_list_box      (md_gl_list_t* list, md_float3_t lo, md_float3_t hi, const md_float4x4_t* transform, uint32_t color);
void md_gl_list_axes     (md_gl_list_t* list, const md_float4x4_t* transform, float length, const uint32_t color[3]);

// Solids. A cone is one with flat ends, a cylinder where the radii are the same. An arrow has a cone for its head.
void md_gl_list_sphere   (md_gl_list_t* list, md_float3_t center, float radius, uint32_t color, uint32_t pick);
void md_gl_list_cone     (md_gl_list_t* list, md_float3_t from, md_float3_t to, float radius_from, float radius_to, uint32_t color, uint32_t pick);
void md_gl_list_arrow    (md_gl_list_t* list, md_float3_t from, md_float3_t to, float shaft_radius, float head_radius, float head_length, uint32_t color, uint32_t pick);

// How many batches the list has, and those: written to out, at most cap of them, returns the number written.
// They are of the buffers of the list: for a draw before it changes.
size_t md_gl_list_batch_count(const md_gl_list_t* list);
size_t md_gl_list_batches    (md_gl_batch_t* out, size_t cap, md_gl_list_t* list);

#ifdef __cplusplus
}
#endif
