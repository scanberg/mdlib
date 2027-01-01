#pragma once

#include <md_ses.h>
#include <core/md_common.h>

#include <math.h>
#include <stdlib.h>

// Where a line meets a solvent excluded surface, for the tests of its patches and of what is drawn of them

typedef struct { double t; int way; } ses_hit_t;    // way: 1 into the surface, -1 out of it

static int ses_compare_hit(const void* a, const void* b) {
    const double x = ((const ses_hit_t*)a)->t, y = ((const ses_hit_t*)b)->t;
    return (x > y) - (x < y);
}

// Where a line meets the surface, by what of each patch is not cut
static int ses_line(ses_hit_t* hit, int most, const md_ses_patches_t* p, const md_ses_mesh_t* mesh, const double o[3], const double d[3]) {
    int count = 0;
    for (uint32_t i = 0; i < p->spheres.count; ++i) {
        const md_float4_t s = p->spheres.sphere[i];
        const double c[3] = {o[0] - s.x, o[1] - s.y, o[2] - s.z};
        const double b = c[0] * d[0] + c[1] * d[1] + c[2] * d[2], h = b * b - (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]) + (double)s.w * s.w;
        if (h <= 0.0) continue;
        for (int side = -1; side <= 1; side += 2) {
            const double t = -b + side * sqrt(h);
            const md_float3_t n = {(float)((c[0] + t * d[0]) / s.w), (float)((c[1] + t * d[1]) / s.w), (float)((c[2] + t * d[2]) / s.w)};
            if (!md_sphere_union_exposed(&p->spheres, i, n)) continue;
            if (count < most) hit[count++] = (ses_hit_t){t, s.w > 0.0f ? -side : side};
        }
    }
    for (size_t i = 0; i < mesh->num_triangles; ++i) {
        double v[3][3], n[3], e[3];
        // None has an edge as long as 1. The most of them are farther away than that
        const float* first = mesh->position + 3 * mesh->index[3 * i];
        const double f[3] = {first[0] - o[0], first[1] - o[1], first[2] - o[2]}, along = f[0] * d[0] + f[1] * d[1] + f[2] * d[2];
        if (f[0] * f[0] + f[1] * f[1] + f[2] * f[2] - along * along > 1.0) continue;
        for (int k = 0; k < 3; ++k) for (int c = 0; c < 3; ++c) v[k][c] = mesh->position[3 * mesh->index[3 * i + k] + c] - o[c];
        // By the volumes that the line has with the edges
        for (int k = 0; k < 3; ++k) {
            const double *a = v[(k + 1) % 3], *b = v[(k + 2) % 3];
            e[k] = d[0] * (a[1] * b[2] - a[2] * b[1]) + d[1] * (a[2] * b[0] - a[0] * b[2]) + d[2] * (a[0] * b[1] - a[1] * b[0]);
        }
        const double all = e[0] + e[1] + e[2];
        if (!((e[0] > 0 && e[1] > 0 && e[2] > 0) || (e[0] < 0 && e[1] < 0 && e[2] < 0))) continue;
        for (int c = 0; c < 3; ++c) n[c] = (e[0] * v[0][c] + e[1] * v[1][c] + e[2] * v[2][c]) / all;
        if (count < most) hit[count++] = (ses_hit_t){n[0] * d[0] + n[1] * d[1] + n[2] * d[2], all < 0 ? 1 : -1};
    }
    qsort(hit, (size_t)count, sizeof(ses_hit_t), ses_compare_hit);
    return count;
}
