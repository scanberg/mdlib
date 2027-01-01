#include "utest.h"

#include <md_camera.h>
#include <core/md_common.h>
#include <core/md_unitcell.h>
#include <core/md_vec_math.h>

#include <float.h>
#include <math.h>

// The default view: what it promises of made up systems, which are the same every time

#define FOV 0.785f

typedef struct atoms_t {
    md_float3_t xyz[4096];
    size_t n;
} atoms_t;

static void add(atoms_t* s, float x, float y, float z) { s->xyz[s->n++] = md_float3_set(x, y, z); }

static float rnd(uint32_t* s) { *s = *s * 1664525u + 1013904223u; return (float)(*s >> 8) / 16777216.0f; }

static md_float3_t backward(md_camera_t c) { return md_quat_mul_float3(c.orientation, md_float3_set(0, 0, 1)); }   // Toward the camera
static md_float3_t upward  (md_camera_t c) { return md_quat_mul_float3(c.orientation, md_float3_set(0, 1, 0)); }

// The extent of the atoms in the view: of the tangents of their angles off its axis. False when one is behind the camera
static bool extent_in_view(md_float2_t* lo, md_float2_t* hi, const atoms_t* s, md_camera_t c) {
    const md_float3_t right = md_quat_mul_float3(c.orientation, md_float3_set(1, 0, 0));
    *lo = md_float2_set( FLT_MAX,  FLT_MAX);
    *hi = md_float2_set(-FLT_MAX, -FLT_MAX);
    for (size_t i = 0; i < s->n; ++i) {
        const md_float3_t p = md_float3_sub(s->xyz[i], c.position);
        const float depth = -md_float3_dot(p, backward(c));
        if (depth <= 0.0f) return false;
        const float x = md_float3_dot(p, right) / depth, y = md_float3_dot(p, upward(c)) / depth;
        lo->x = MD_MIN(lo->x, x); lo->y = MD_MIN(lo->y, y);
        hi->x = MD_MAX(hi->x, x); hi->y = MD_MAX(hi->y, y);
    }
    return true;
}

UTEST(camera, view_of_a_filled_box_is_the_world_view) {
    static atoms_t s;
    s.n = 0;
    uint32_t seed = 1;
    for (int i = 0; i < 4000; ++i) {
        const float x = 60 * rnd(&seed), y = 60 * rnd(&seed), z = 60 * rnd(&seed);
        add(&s, x, y, z);
    }
    const md_unitcell_t cell = md_unitcell_from_extent(60, 60, 60);
    const md_camera_t c = md_camera_default_view(s.xyz, s.n, NULL, s.n, &cell, FOV, 1.0f);
    EXPECT_GT(upward(c).z, 0.9f);
    EXPECT_GT(backward(c).x, 0.8f);     // X toward the viewer,
    EXPECT_GT(backward(c).y, 0.0f);     // and to the left: the camera is turned toward Y,
    EXPECT_GT(backward(c).z, 0.0f);     // from a little above
    md_float2_t lo, hi;
    ASSERT_TRUE(extent_in_view(&lo, &hi, &s, c));
    const float t = tanf(FOV * 0.5f);
    EXPECT_GE(lo.x, -t);
    EXPECT_GE(lo.y, -t);
    EXPECT_LE(hi.x,  t);
    EXPECT_LE(hi.y,  t);
}

// A structure in a system which fills its cell keeps Z up. In a cell which says nothing it is free to turn
UTEST(camera, view_of_a_part_of_a_filled_cell_keeps_z_up) {
    static atoms_t s;
    s.n = 0;
    uint32_t seed = 5;
    static int32_t idx[400];
    for (int i = 0; i < 4000; ++i) {
        const float x = 60 * rnd(&seed), y = 60 * rnd(&seed), z = 60 * rnd(&seed);
        add(&s, x, y, z);
    }
    // A rod which lies askew: along (1, 1, 1)
    for (int i = 0; i < 400; ++i) {
        const float t = 10 + 0.1f * (float)i;
        s.xyz[i] = md_float3_set(t + rnd(&seed), t + rnd(&seed), t + rnd(&seed));
        idx[i] = i;
    }
    const md_unitcell_t filled = md_unitcell_from_extent(60, 60, 60), placeholder = md_unitcell_from_extent(1, 1, 1);
    const md_camera_t a = md_camera_default_view(s.xyz, s.n, idx, MD_COUNTOF(idx), &filled, FOV, 1.0f);
    const float up = cosf(20.0f * 3.14159265f / 180.0f);    // Seen from 20 degrees above
    EXPECT_NEAR(up, upward(a).z, 1.0e-3f);

    const md_camera_t b = md_camera_default_view(s.xyz, s.n, idx, MD_COUNTOF(idx), &placeholder, FOV, 1.0f);
    const md_camera_t c = md_camera_default_view(s.xyz, s.n, idx, MD_COUNTOF(idx), NULL, FOV, 1.0f);
    const md_float3_t right = md_quat_mul_float3(b.orientation, md_float3_set(1, 0, 0));
    EXPECT_GT(fabsf(md_float3_dot(right, md_float3_normalize(md_float3_set(1, 1, 1)))), 0.99f);    // Across the view
    EXPECT_EQ(b.distance, c.distance);
    EXPECT_EQ(b.orientation.x, c.orientation.x);
    EXPECT_EQ(b.orientation.w, c.orientation.w);
}

UTEST(camera, view_of_a_membrane_without_a_cell_keeps_its_normal_up) {
    // As large as a bilayer, with its normal 10 degrees off Z: that is taken as Z, and it is seen from the side
    static atoms_t s;
    s.n = 0;
    uint32_t seed = 2;
    const float c = cosf(0.1745f), sn = sinf(0.1745f);
    for (int i = 0; i < 4000; ++i) {
        const float x = 80 * rnd(&seed), y = 80 * rnd(&seed) - 40, z = 40 * rnd(&seed) - 20;
        add(&s, x, c * y - sn * z, sn * y + c * z);
    }
    const md_camera_t v = md_camera_default_view(s.xyz, s.n, NULL, s.n, NULL, FOV, 1.0f);
    EXPECT_GT(upward(v).z, 0.9f);
    EXPECT_LT(fabsf(backward(v).z), 0.5f);
}

UTEST(camera, view_of_a_planar_molecule_is_face_on) {
    // Benzene, in some orientation
    static atoms_t s;
    s.n = 0;
    const md_float3_t n  = md_float3_normalize(md_float3_set(0.3f, -0.5f, 0.8f));
    const md_float3_t e1 = md_float3_normalize(md_float3_cross(n, md_float3_set(1, 0, 0)));
    const md_float3_t e2 = md_float3_cross(n, e1);
    for (int k = 0; k < 12; ++k) {
        const float a = (float)(k / 2) * 1.0471976f, r = (k & 1) ? 2.47f : 1.39f;
        s.xyz[s.n++] = md_float3_add(md_float3_mul1(e1, r * cosf(a)), md_float3_mul1(e2, r * sinf(a)));
    }
    const md_camera_t c = md_camera_default_view(s.xyz, s.n, NULL, s.n, NULL, FOV, 1.0f);
    EXPECT_GT(fabsf(md_float3_dot(backward(c), n)), 0.99f);
}

// A flat molecule shows the same from either side, and the one that faces the world view is taken, whichever way its axes point
UTEST(camera, view_of_a_planar_molecule_is_from_the_side_of_the_world_view) {
    static atoms_t s;
    const md_unitcell_t none = {0};
    const float azimuth = 25.0f * 3.14159265f / 180.0f, elevation = 20.0f * 3.14159265f / 180.0f;
    const md_float3_t world = {cosf(elevation) * cosf(azimuth), cosf(elevation) * sinf(azimuth), sinf(elevation)};
    uint32_t seed = 3;
    for (int k = 0; k < 256; ++k) {
        const md_float3_t n = k == 0 ? md_float3_set(0, 0, 1) : md_float3_normalize(md_float3_set(rnd(&seed) - 0.5f, rnd(&seed) - 0.5f, rnd(&seed) - 0.5f));
        const md_float3_t a = md_float3_normalize(md_float3_cross(n, fabsf(n.x) < 0.5f ? md_float3_set(1, 0, 0) : md_float3_set(0, 1, 0)));
        const md_float3_t b = md_float3_cross(n, a);
        if (fabsf(md_float3_dot(n, world)) < 0.05f) continue;   // Edge on, where it is as much the one as the other
        s.n = 0;
        for (int i = 0; i < 5; ++i) {
            // A ring that is not regular, and what is at two of its atoms
            const float t = 1.2566f * (float)i, r = 1.2f + 0.3f * rnd(&seed);
            const md_float3_t d = md_float3_add(md_float3_mul1(a, cosf(t)), md_float3_mul1(b, sinf(t)));
            for (int j = 0; j < (i < 2 ? 3 : 1); ++j) {
                const md_float3_t p = md_float3_mul1(d, r + 1.4f * (float)j);
                add(&s, p.x, p.y, p.z);
            }
        }
        const md_float3_t from = backward(md_camera_default_view(s.xyz, s.n, NULL, s.n, &none, FOV, 1.0f));
        EXPECT_GT(fabsf(md_float3_dot(from, n)), 0.9f);
        EXPECT_GT(md_float3_dot(from, world), 0.0f);
    }
}

UTEST(camera, view_is_not_down_a_bond) {
    // Staggered ethane, where one carbon would hide the other
    static atoms_t s;
    s.n = 0;
    const md_float3_t ax = md_float3_normalize(md_float3_set(0.6f, 0.2f, -0.7f));
    const md_float3_t e1 = md_float3_normalize(md_float3_cross(ax, md_float3_set(0, 1, 0)));
    const md_float3_t e2 = md_float3_cross(ax, e1);
    for (int c = 0; c < 2; ++c) {
        const float sign = c ? 1.0f : -1.0f;
        s.xyz[s.n++] = md_float3_mul1(ax, sign * 0.765f);
        for (int k = 0; k < 3; ++k) {
            const float a = (float)k * 2.0943951f + (c ? 1.0471976f : 0.0f);
            const md_float3_t h = md_float3_add(md_float3_mul1(e1, 1.03f * cosf(a)), md_float3_mul1(e2, 1.03f * sinf(a)));
            s.xyz[s.n++] = md_float3_add(md_float3_mul1(ax, sign * 1.125f), h);
        }
    }
    const md_camera_t v = md_camera_default_view(s.xyz, s.n, NULL, s.n, NULL, FOV, 1.0f);
    EXPECT_LT(fabsf(md_float3_dot(backward(v), ax)), 0.8f);
}

UTEST(camera, view_is_the_same_of_a_mirrored_structure) {
    static atoms_t s, m;
    s.n = m.n = 0;
    uint32_t seed = 3;
    for (int i = 0; i < 2000; ++i) {
        const float x = 40 * (rnd(&seed) - 0.5f), y = 20 * (rnd(&seed) - 0.5f), z = 10 * (rnd(&seed) - 0.5f);
        add(&s,  x,  y,  z);
        add(&m, -x, -y, -z);
    }
    const md_camera_t a = md_camera_default_view(s.xyz, s.n, NULL, s.n, NULL, FOV, 1.0f);
    const md_camera_t b = md_camera_default_view(m.xyz, m.n, NULL, m.n, NULL, FOV, 1.0f);
    EXPECT_GT(md_float3_dot(upward(a),   upward(b)),   0.99f);
    EXPECT_GT(md_float3_dot(backward(a), backward(b)), 0.99f);
}

// In the largest square in the middle of the view, whichever way that is longer, and not lost in it
UTEST(camera, view_fits_its_aspect_ratio) {
    static atoms_t s;
    s.n = 0;
    uint32_t seed = 4;
    for (int i = 0; i < 2000; ++i) {
        const float x = 60 * (rnd(&seed) - 0.5f), y = 25 * (rnd(&seed) - 0.5f), z = 25 * (rnd(&seed) - 0.5f);
        add(&s, x, y, z);
    }
    const float aspects[] = {16.0f / 9.0f, 1.0f, 0.4f};
    for (size_t i = 0; i < MD_COUNTOF(aspects); ++i) {
        const md_camera_t c = md_camera_default_view(s.xyz, s.n, NULL, s.n, NULL, FOV, aspects[i]);
        const float side = MD_MIN(aspects[i], 1.0f) * tanf(FOV * 0.5f);
        md_float2_t lo, hi;
        ASSERT_TRUE(extent_in_view(&lo, &hi, &s, c));
        EXPECT_GE(lo.x, -side);
        EXPECT_GE(lo.y, -side);
        EXPECT_LE(hi.x,  side);
        EXPECT_LE(hi.y,  side);
        EXPECT_LT(fabsf(lo.x + hi.x) * 0.5f, 0.1f * side);
        EXPECT_LT(fabsf(lo.y + hi.y) * 0.5f, 0.1f * side);
        EXPECT_GT(MD_MAX(hi.x - lo.x, hi.y - lo.y), side);
    }
}

UTEST(camera, view_of_little) {
    // Of nothing it is one which can be used, and of an atom one which looks at it
    const md_camera_t none = md_camera_default_view(NULL, 0, NULL, 0, NULL, FOV, 1.0f);
    EXPECT_EQ(1.0f, none.orientation.w);
    EXPECT_GT(none.distance, 0.0f);

    const md_float3_t atom = {3, -4, 5};
    const md_camera_t one = md_camera_default_view(&atom, 1, NULL, 1, NULL, FOV, 1.0f);
    const md_float3_t at = md_float3_sub(one.position, md_float3_mul1(backward(one), one.distance));
    EXPECT_NEAR(atom.x, at.x, 1.0e-4f);
    EXPECT_NEAR(atom.y, at.y, 1.0e-4f);
    EXPECT_NEAR(atom.z, at.z, 1.0e-4f);
    EXPECT_EQ(one.distance, md_camera_fit_distance(&atom, NULL, 1, atom, one.orientation, FOV, 1.0f));
}
