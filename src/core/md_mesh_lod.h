#pragma once

/*
md_mesh_lod - a triangle mesh at every level of detail at once, in clusters (meshoptimizer's clusterlod.h).

Built once for a mesh, on the CPU; which level is drawn where is chosen anew for every view, a cluster at a time.
The finest clusters are the mesh itself. Neighbouring ones are put in groups, a group's triangles simplified to about
half with the vertices it shares with other groups locked, the result cut into clusters again, and so on up. A group
and what it was simplified to thus have the same border, whatever its neighbours are drawn as: any cut made of whole
groups is without cracks, nothing to be stitched.

THE CUT. A cluster is drawn where its own error is small enough and what would replace it is not:
    px(fine, fine_error) <= t  and  px(coarse, coarse_error) > t
px being an error's size on the screen at the nearest point of its sphere, t the pixels allowed (md_mesh_lod_in_cut).
Every cluster of a group has the same coarse, and every cluster made of that group has it as its fine, bit for bit, so
all of them come to the same answer, each on its own. The spheres are nested and the errors grow up the levels, so
exactly one level is drawn at each place.

The vertices are the mesh's own: every level is only another list of indices into them, so positions, normals, colours
and values are used as they are, and a colour map, its range or the isolines change without a rebuild. A simplified
triangle still interpolates them over a larger span. `normal` and `value` make the error count that, so that a surface
does not lose detail that only its shading or its colours show. Other values on the same mesh want a rebuild. Measured
on a protein's surface (1a64, 4M triangles at 0.2 bohr, a potential on it) at 1 pixel of error, its vertices against
the surface drawn, in 256ths of the values' range, 99 % of them and the most: positions alone 6 and 21, with the
normals 3.4 and 10, with the values too (the defaults) 2.7 and 7, for 5.8, 6.3 and 6.3 % of the triangles.

Deterministic: the same mesh gives the same clusters. Takes one to two seconds per million triangles: for a thread of
its own, the mesh drawn as it is until it is done.
*/

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

struct md_allocator_i;

#ifdef __cplusplus
extern "C" {
#endif

#define MD_MESH_LOD_CLUSTER 64  /* triangles in a cluster, at most; also its vertices */

typedef struct md_mesh_lod_desc_t {
    const float*    position;           /* 3 per vertex                                      */
    size_t          position_stride;    /* bytes; 0: 12                                      */
    uint32_t        vertex_count;
    const uint32_t* index;              /* 3 per triangle                                    */
    uint32_t        index_count;

    const float*    normal;             /* 3 per vertex, unit; NULL: shading is not counted  */
    size_t          normal_stride;      /* bytes; 0: 12                                      */
    float           normal_weight;      /* 0: the default, 0.5                               */

    const float*    value;              /* 1 per vertex; NULL: none                          */
    size_t          value_stride;       /* bytes; 0: 4                                       */
    float           value_beg;          /* the values' range as it is shown: an error of all */
    float           value_end;          /* of it counts value_weight; both 0: their extent   */
    float           value_weight;       /* 0: the default, 2                                 */
} md_mesh_lod_desc_t;

/* What decides whether a cluster is drawn (THE CUT, above), as md_render reads it on the GPU */
typedef struct md_mesh_lod_cut_t {
    float    fine[4];           /* centre and radius: the group it was simplified from       */
    float    coarse[4];         /* centre and radius: its own group                          */
    float    fine_error;        /* in the mesh's lengths; 0 for the mesh itself              */
    float    coarse_error;      /* of what its group was simplified to; FLT_MAX: not further */
    uint32_t level;             /* 0 the mesh itself                                         */
    uint32_t group;             /* its group; of the clusters of one all are drawn or none   */
} md_mesh_lod_cut_t;

typedef struct md_mesh_lod_t {
    uint32_t           triangle_count;  /* of all levels, about twice the mesh's             */
    uint32_t           cluster_count;
    uint32_t           level_count;
    uint32_t           group_count;
    uint32_t*          index;           /* 3 per triangle, cluster by cluster, level 0 first */
    uint32_t*          cluster_offset;  /* [cluster_count + 1], in triangles                 */
    md_mesh_lod_cut_t* cut;             /* [cluster_count]                                   */
    struct md_allocator_i* alloc;
} md_mesh_lod_t;

/* false (and *out zeroed): no triangles, an index past the vertices, or out of memory. The inputs are only read. */
bool md_mesh_lod_build(md_mesh_lod_t* out, const md_mesh_lod_desc_t* desc, struct md_allocator_i* alloc);
void md_mesh_lod_free(md_mesh_lod_t* lod);

/* The cut on the CPU, as the GPU makes it: eye in the mesh's space, scale the pixels a unit of length takes at unit
   distance (perspective: height / (2 tan(fov / 2)); the distance no less than znear), or with ortho everywhere. */
typedef struct md_mesh_lod_view_t {
    float eye[3];
    float scale;
    float znear;
    bool  ortho;
} md_mesh_lod_view_t;

bool md_mesh_lod_in_cut(const md_mesh_lod_cut_t* cut, const md_mesh_lod_view_t* view, float max_px);

#ifdef __cplusplus
}
#endif
