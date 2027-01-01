#pragma once

// THE SURFACE OF A UNION OF SPHERES: what of each sphere lies outside all of the others. The van der Waals surface of a molecule is
// one, and with larger radii so are the solvent accessible surface and the cavity of a solvation model. It is exact, and it is small:
// the spheres themselves and, for each, what the others cut from it. There are no triangles.
//
// Two spheres that overlap meet in a plane, and what lies beyond that plane of one is inside of the other. So the other cuts a cap from
// it. A point of the sphere where the normal is n is in the cap, and not on the surface, if
//
//   dot(n, cap.xyz) > cap.w        cap.xyz: toward the other sphere, cap.w: the cosine of the angle that the cap reaches out to
//
// Every ray that meets the surface enters and leaves the union by points like that, the first of them its front, so that it can be drawn
// as the spheres are, by casting rays, and seen through as well (md_gl_surface.h).
//
//   md_sphere_union_t surface;
//   md_sphere_union_init(&surface, spheres, count, alloc);
//
// Two of the three parts of a solvent excluded surface have the same form (md_ses_patches_init). In that there are hollows too: what a probe
// leaves is a part of a sphere that is seen from within. Its radius is negative, n points toward its center, and its first three caps are what
// lies beyond the planes of its edges.

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#include <core/md_vec.h>

struct md_allocator_i;

typedef struct md_sphere_union_t {
    struct md_allocator_i* alloc;
    uint32_t     count;             // Fewer than given: those of no radius are not here, nor those inside of another one
    uint32_t     cap_count;
    uint32_t     index_count;
    md_float4_t* sphere;            // Center and radius
    uint32_t*    index;             // Which of those given it is. Of a hollow: where in here the three spheres are that it lies between. Those
                                    // come after the others, and so there can be more than count
    uint32_t*    cap_offset;        // Sphere i has the caps cap_offset[i] to cap_offset[i + 1], the largest first
    md_float4_t* cap;
    md_float3_t  bounds_min;
    md_float3_t  bounds_max;
} md_sphere_union_t;

#ifdef __cplusplus
extern "C" {
#endif

// Of spheres given as center and radius. alloc owns what is in it, all of which is written anew
void md_sphere_union_init(md_sphere_union_t* out, const md_float4_t* spheres, size_t count, struct md_allocator_i* alloc);
void md_sphere_union_free(md_sphere_union_t* u);

// Whether the point of sphere i in the direction of a unit vector is on the surface
bool md_sphere_union_exposed(const md_sphere_union_t* u, uint32_t i, md_float3_t normal);

#ifdef __cplusplus
}
#endif
