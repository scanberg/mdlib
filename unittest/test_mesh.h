#pragma once

/* A closed mesh for the tests of md_mesh_lod and its drawing: a torus with bumps of several sizes, nu x nv quads that
   share their vertices around both ways. Analytic normals, and a value per vertex that has detail of its own where the
   surface has none. */

#include <math.h>
#include <stdint.h>
#include <stdlib.h>

typedef struct test_mesh_t {
    uint32_t  nv, ni;
    float*    pos;      /* 3 per vertex */
    float*    nrm;
    float*    val;      /* -1 .. 1      */
    uint32_t* idx;
} test_mesh_t;

static inline double test_mesh_bump(double u, double v) {
    return 0.10 * sin(3 * u) * cos(2 * v) + 0.03 * sin(11 * u + 1.0) * sin(7 * v) + 0.006 * cos(31 * u) * cos(23 * v);
}

static inline void test_mesh_point(double p[3], double u, double v) {
    const double r = 0.8 + test_mesh_bump(u, v), R = 2.0 + r * cos(v);
    p[0] = R * cos(u); p[1] = R * sin(u); p[2] = r * sin(v);
}

static inline test_mesh_t test_mesh_make(uint32_t nu, uint32_t nv) {
    test_mesh_t m;
    m.nv = nu * nv; m.ni = 6 * nu * nv;
    m.pos = malloc(m.nv * 12); m.nrm = malloc(m.nv * 12); m.val = malloc(m.nv * 4); m.idx = malloc(m.ni * 4);
    const double TAU = 6.283185307179586, e = 1.0e-5;
    for (uint32_t i = 0; i < nu; ++i) for (uint32_t j = 0; j < nv; ++j) {
        const double u = TAU * i / nu, v = TAU * j / nv;
        double p[3], a[3], b[3], du[3], dv[3];
        test_mesh_point(p, u, v);
        test_mesh_point(a, u + e, v); test_mesh_point(b, u - e, v);
        for (int k = 0; k < 3; ++k) du[k] = a[k] - b[k];
        test_mesh_point(a, u, v + e); test_mesh_point(b, u, v - e);
        for (int k = 0; k < 3; ++k) dv[k] = a[k] - b[k];
        const double n[3] = { du[1] * dv[2] - du[2] * dv[1], du[2] * dv[0] - du[0] * dv[2], du[0] * dv[1] - du[1] * dv[0] };
        const double l = sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        const uint32_t k = i * nv + j;
        for (int q = 0; q < 3; ++q) { m.pos[3 * k + q] = (float)p[q]; m.nrm[3 * k + q] = (float)(n[q] / l); }
        m.val[k] = (float)(0.6 * sin(2 * u + v) + 0.4 * sin(9 * v) * cos(5 * u));
        const uint32_t i1 = (i + 1) % nu, j1 = (j + 1) % nv;
        const uint32_t q[4] = { k, i1 * nv + j, i1 * nv + j1, i * nv + j1 };
        uint32_t* t = m.idx + 6 * k;
        t[0] = q[0]; t[1] = q[1]; t[2] = q[2]; t[3] = q[0]; t[4] = q[2]; t[5] = q[3];
    }
    return m;
}

static inline void test_mesh_free(test_mesh_t* m) { free(m->pos); free(m->nrm); free(m->val); free(m->idx); }
