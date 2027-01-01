#include "utest.h"

#include <md_gl_rt_scene.h>

#include <core/md_allocator.h>
#include <core/md_array.h>
#include <core/md_executor.h>
#include <core/md_sphere_union.h>
#include <core/md_vec_math.h>

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

// The hierarchy, as the shader goes through it, against a look at every solid

static uint32_t seed;
static float number(float lo, float hi) {
    seed = seed * 747796405u + 2891336453u;
    uint32_t w = ((seed >> ((seed >> 28u) + 4u)) ^ seed) * 277803737u;
    return lo + (hi - lo) * (float)((w ^ (w >> 22u)) >> 8u) / 16777216.0f;
}
// One after the other: in which order arguments are evaluated is up to the compiler
static md_float3_t point(float r) {
    const float x = number(-r, r), y = number(-r, r), z = number(-r, r);
    return md_float3_set(x, y, z);
}
static md_float3_t direction(void) {
    md_float3_t d;
    do { d = point(1.0f); } while (md_float3_dot(d, d) > 1.0f || md_float3_dot(d, d) < 1.0e-3f);
    return md_float3_normalize(d);
}

static float hit_sphere(md_float3_t c, float r, md_float3_t o, md_float3_t d) {
    const md_float3_t oc = md_float3_sub(o, c);
    const float b = md_float3_dot(oc, d), h = b * b - md_float3_dot(oc, oc) + r * r;
    if (h < 0.0f) return FLT_MAX;
    const float t = -b - sqrtf(h);
    return t > 0.0f ? t : FLT_MAX;
}

static float hit(const float s[12], md_float3_t o, md_float3_t d) {
    const md_float3_t a = md_float3_load(s), b = md_float3_load(s + 4), c = md_float3_load(s + 8);
    const float r = s[3];
    if (r > 0.0f) return hit_sphere(a, r, o, d);
    if (r < 0.0f) {
        const md_float3_t ba = md_float3_sub(b, a), oa = md_float3_sub(o, a);
        const float baba = md_float3_dot(ba, ba), bard = md_float3_dot(ba, d), baoa = md_float3_dot(ba, oa), rdoa = md_float3_dot(d, oa), oaoa = md_float3_dot(oa, oa);
        const float A = baba - bard * bard, B = baba * rdoa - baoa * bard, C = baba * oaoa - baoa * baoa - r * r * baba, h = B * B - A * C;
        if (h < 0.0f) return FLT_MAX;
        const float t = (-B - sqrtf(h)) / A, y = baoa + t * bard;
        if (y > 0.0f && y < baba) return t > 0.0f ? t : FLT_MAX;
        return hit_sphere(y <= 0.0f ? a : b, -r, o, d);
    }
    const md_float3_t e1 = md_float3_sub(b, a), e2 = md_float3_sub(c, a), p = md_float3_cross(d, e2), q = md_float3_sub(o, a), x = md_float3_cross(q, e1);
    const float det = md_float3_dot(e1, p), u = md_float3_dot(q, p) / det, v = md_float3_dot(d, x) / det;
    if (fabsf(det) < 1.0e-12f || u < 0.0f || v < 0.0f || u + v > 1.0f) return FLT_MAX;
    const float t = md_float3_dot(e2, x) / det;
    return t > 0.0f ? t : FLT_MAX;
}

typedef struct flat_t {
    float* nodes;
    float* solids;
    const int* children;
    int root;
    size_t steps;               // That rays took
    int deepest;                // Of the stack
} flat_t;

static float* joined(const md_gl_rt_span_t* spans, size_t count) {
    size_t size = 0, at = 0;
    for (size_t i = 0; i < count; ++i) size += spans[i].size;
    uint8_t* out = malloc(size + 1);
    for (size_t i = 0; i < count; ++i) {
        memcpy(out + at, spans[i].data, spans[i].size);
        at += spans[i].size;
    }
    return (float*)out;
}

static flat_t flat(const md_gl_rt_tree_t* t) {
    return (flat_t){ .nodes = joined(t->nodes, t->node_spans), .solids = joined(t->solids, t->solid_spans), .children = t->children, .root = t->root };
}
static void flat_free(flat_t* f) { free(f->nodes); free(f->solids); }

static md_float3_t moved(const float* rows, md_float3_t v, float w) {
    md_float3_t to;
    for (int k = 0; k < 3; ++k) to.elem[k] = rows[4 * k] * v.x + rows[4 * k + 1] * v.y + rows[4 * k + 2] * v.z + rows[4 * k + 3] * w;
    return to;
}

// The nearest, and which it is
static float trace(flat_t* f, md_float3_t o, md_float3_t d, int* solid) {
    int   stack[128], depth = 0, node = f->root;
    float t = FLT_MAX;
    md_float3_t o_all = o, d_all = d;
    *solid = -1;
    for (;;) {
        f->steps += 1;
        if (node >= 0) {
            const float* b = f->nodes + (size_t)node * 24;
            for (int c = 0; c < 4; ++c) {
                const int child = f->children[node * 4 + c];
                if (child == MD_GL_RT_NO_CHILD) continue;
                float enter = 0.0f, leave = t;
                for (int k = 0; k < 3; ++k) {
                    const float inv = 1.0f / (d.elem[k] == 0.0f ? 1.0e-9f : d.elem[k]), x0 = (b[k * 8 + c] - o.elem[k]) * inv, x1 = (b[k * 8 + c + 4] - o.elem[k]) * inv;
                    enter = MD_MAX(enter, MD_MIN(x0, x1));
                    leave = MD_MIN(leave, MD_MAX(x0, x1));
                }
                if (enter <= leave && depth < 128) stack[depth++] = child;
            }
            f->deepest = MD_MAX(f->deepest, depth);
        } else if ((~node & 7) == MD_GL_RT_DOOR) {
            const int door = ~node >> 3;
            const float* rows = f->nodes + (size_t)door * 24;
            stack[depth++] = MD_GL_RT_NO_CHILD;
            o = moved(rows, o_all, 1.0f);
            d = moved(rows, d_all, 0.0f);
            node = f->children[door * 4];
            continue;
        } else {
            const int first = ~node >> 3, last = first + (~node & 7);
            for (int s = first; s <= last; ++s) {
                const float ts = hit(f->solids + (size_t)s * 12, o, d);
                if (ts >= t) continue;
                t = ts;
                *solid = s;
            }
        }
        if (depth == 0) return t;
        node = stack[--depth];
        if (node == MD_GL_RT_NO_CHILD) {
            o = o_all;
            d = d_all;
            if (depth == 0) return t;
            node = stack[--depth];
        }
    }
}

static float trace_all(const md_gl_solid_t* solids, size_t count, const md_float4x4_t* to_solids, md_float3_t o, md_float3_t d) {
    if (to_solids) {
        o = md_float4x4_mul_float3(*to_solids, o, 1.0f);
        d = md_float4x4_mul_float3(*to_solids, d, 0.0f);
    }
    float t = FLT_MAX;
    for (size_t i = 0; i < count; ++i) {
        const md_gl_solid_t* s = &solids[i];
        const float f[12] = { s->p0[0], s->p0[1], s->p0[2], s->radius, s->p1[0], s->p1[1], s->p1[2], 0, s->p2[0], s->p2[1], s->p2[2], 0 };
        t = MD_MIN(t, hit(f, o, d));
    }
    return t;
}

// The same in doubles, of solids that are larger (side 1) or smaller (-1) by what floats do not resolve from where the ray starts: what a ray
// meets is between the two, and where it passes closer to an edge than that, either is right. Where a ray enters one, which is behind its
// start (< 0) if that is inside
static double dot3(const double a[3], const double b[3]) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

static double bound_sphere(const double oc[3], const double d[3], double r2) {
    const double dd = dot3(d, d), b = dot3(oc, d), h = b * b - dd * (dot3(oc, oc) - r2);
    if (r2 < 0.0 || h < 0.0) return DBL_MAX;
    return (-b - sqrt(h)) / dd;
}

static double bound(const md_gl_solid_t* s, const double o[3], const double d[3], int side) {
    const double FLOATS = 2.0e-6;
    double oa[3], ob[3], ba[3], ca[3];
    for (int k = 0; k < 3; ++k) {
        oa[k] = o[k] - s->p0[k];
        ob[k] = o[k] - s->p1[k];
        ba[k] = (double)s->p1[k] - s->p0[k];
        ca[k] = (double)s->p2[k] - s->p0[k];
    }
    const double oaoa = dot3(oa, oa), r2 = (double)s->radius * s->radius + side * FLOATS * oaoa;
    if (s->radius > 0.0f) return bound_sphere(oa, d, r2);
    if (s->radius < 0.0f) {
        // The sides, and the spheres at the ends
        const double dd = dot3(d, d), baba = dot3(ba, ba), bard = dot3(ba, d), baoa = dot3(ba, oa);
        const double A = baba * dd - bard * bard, B = baba * dot3(d, oa) - baoa * bard, C = baba * (oaoa - r2) - baoa * baoa, h = B * B - A * C;
        const double t = MD_MIN(bound_sphere(oa, d, r2), bound_sphere(ob, d, r2));
        if (r2 < 0.0 || h < 0.0 || A <= 0.0) return t;
        const double ts = (-B - sqrt(h)) / A, y = baoa + ts * bard;
        return y > 0.0 && y < baba ? MD_MIN(t, ts) : t;
    }
    const double p[3] = { d[1] * ca[2] - d[2] * ca[1], d[2] * ca[0] - d[0] * ca[2], d[0] * ca[1] - d[1] * ca[0] };
    const double x[3] = { oa[1] * ba[2] - oa[2] * ba[1], oa[2] * ba[0] - oa[0] * ba[2], oa[0] * ba[1] - oa[1] * ba[0] };
    const double det = dot3(ba, p), u = dot3(oa, p) / det, v = dot3(d, x) / det, t = dot3(ca, x) / det;
    const double off = side * FLOATS * sqrt(oaoa) * (sqrt(dot3(p, p)) + sqrt(dot3(ba, ba) * dot3(d, d))) / fabs(det);
    return fabs(det) > 1.0e-12 && u >= -off && v >= -off && u + v <= 1.0 + off ? t : DBL_MAX;
}

static double bound_all(const md_gl_solid_t* solids, size_t count, const md_float4x4_t* to_solids, md_float3_t o, md_float3_t d, int side) {
    double p[3], q[3], t = DBL_MAX;
    for (int k = 0; k < 3; ++k) {
        p[k] = o.elem[k];
        q[k] = d.elem[k];
        if (!to_solids) continue;
        const float (*m)[4] = to_solids->elem;
        p[k] = (double)m[0][k] * o.x + (double)m[1][k] * o.y + (double)m[2][k] * o.z + m[3][k];
        q[k] = (double)m[0][k] * d.x + (double)m[1][k] * d.y + (double)m[2][k] * d.z;
    }
    for (size_t i = 0; i < count; ++i) {
        const double ti = bound(&solids[i], p, q, side);
        if (ti > 0.0) t = MD_MIN(t, ti);
    }
    return t;
}

static md_gl_solid_t solid(int kind, float r) {
    const md_float3_t p0 = point(r), p1 = kind == 0 ? p0 : md_float3_add(p0, point(1.0f)), p2 = kind == 0 ? p0 : kind == 1 ? p1 : md_float3_add(p0, point(1.0f));
    md_gl_solid_t s = { .radius = kind == 0 ? number(0.2f, 0.9f) : kind == 1 ? -number(0.1f, 0.3f) : 0.0f, .color0 = 0xFF000000u | seed >> 8, .color1 = 0xFF000000u | seed >> 7 };
    memcpy(s.p0, p0.elem, sizeof(s.p0));
    memcpy(s.p1, p1.elem, sizeof(s.p1));
    memcpy(s.p2, p2.elem, sizeof(s.p2));
    return s;
}

// The parts in another order and by other threads than one after the other would be
static bool reversed(void* user, uint32_t count, uint32_t grain, md_range_fn body, void* arg) {
    (void)user;
    const uint32_t parts = (count + grain - 1) / grain;
    for (uint32_t p = parts; p-- > 0;) body(arg, p * grain, MD_MIN((p + 1) * grain, count), p % 7);
    return true;
}
static bool cancelled(void* user, uint32_t count, uint32_t grain, md_range_fn body, void* arg) {
    int* left = user;
    if ((*left)-- <= 0) return false;
    return reversed(NULL, count, grain, body, arg);
}

UTEST(gl_rt_scene, nearest) {
    static const size_t counts[] = { 1, 2, 3, 9, 200, 3000, 50000 };
    const md_executor_t threads = { .parallel_for = reversed, .num_threads = 7 };
    md_allocator_i* heap = md_get_heap_allocator();
    md_gl_rt_scene_t* scene = md_gl_rt_scene_create(heap);
    seed = 1;
    for (size_t n = 0; n < sizeof(counts) / sizeof(counts[0]); ++n) {
        const size_t count = counts[n];
        const float  reach = 1.2f * cbrtf((float)count);
        md_gl_solid_t* solids = malloc(count * sizeof(*solids));
        for (size_t i = 0; i < count; ++i) solids[i] = solid((int)(i % 3), reach);
        for (int how = 0; how < 4; ++how) {
            const md_gl_rt_build_t build = how < 2 ? MD_GL_RT_BUILD_BEST : MD_GL_RT_BUILD_QUICK;
            md_gl_rt_scene_clear(scene);
            md_gl_rt_scene_add(scene, solids, count / 2, NULL);
            md_gl_rt_scene_add(scene, solids + count / 2, count - count / 2, NULL);
            ASSERT_TRUE(md_gl_rt_scene_build(scene, build, how & 1 ? &threads : NULL));
            md_gl_rt_tree_t tree;
            const md_gl_rt_scene_t* scenes[1] = { scene };
            ASSERT_TRUE(md_gl_rt_tree_init(&tree, scenes, 1, heap));
            EXPECT_EQ(count, tree.info.spheres + tree.info.capsules + tree.info.triangles);
            EXPECT_EQ(0u, (unsigned)tree.root);
            EXPECT_EQ(0u, (unsigned)tree.info.translucent);
            flat_t f = flat(&tree);

            const int rays = count > 10000 ? 60 : 400;
            int wrong = 0, met = 0;
            for (int i = 0; i < rays; ++i) {
                const md_float3_t o = point(1.5f * reach), d = i & 1 ? direction() : md_float3_normalize(md_float3_sub(point(0.5f * reach), o));
                int which;
                const float t = trace(&f, o, d, &which), should = trace_all(solids, count, NULL, o, d);
                wrong += t != should;
                met   += should < FLT_MAX;
            }
            EXPECT_EQ(0, wrong);
            if (count > 9) EXPECT_GT(met, rays / 8);
            EXPECT_LE(f.deepest, MD_GL_RT_STACK);
            if (count >= 3000) EXPECT_LT(f.steps / (size_t)rays, count / 20);      // It is a hierarchy
            flat_free(&f);
            md_gl_rt_tree_free(&tree, heap);
        }
        free(solids);
    }
    md_gl_rt_scene_destroy(scene);
}

// The same one, however many threads made it
UTEST(gl_rt_scene, threads) {
    enum { COUNT = 60000 };
    md_allocator_i* heap = md_get_heap_allocator();
    md_gl_solid_t* solids = malloc(COUNT * sizeof(*solids));
    seed = 2;
    for (size_t i = 0; i < COUNT; ++i) solids[i] = solid((int)(i % 3), 60.0f);
    int left = 0;
    const md_executor_t threads = { .parallel_for = reversed, .num_threads = 7 }, stops = { .parallel_for = cancelled, .user = &left, .num_threads = 7 };
    for (int how = 0; how < 2; ++how) {
        md_gl_rt_tree_t tree[2];
        md_gl_rt_scene_t* scene[2];
        for (int k = 0; k < 2; ++k) {
            scene[k] = md_gl_rt_scene_create(heap);
            md_gl_rt_scene_add(scene[k], solids, COUNT, NULL);
            ASSERT_TRUE(md_gl_rt_scene_build(scene[k], (md_gl_rt_build_t)how, k ? &threads : NULL));
            const md_gl_rt_scene_t* const scenes[1] = { scene[k] };
            ASSERT_TRUE(md_gl_rt_tree_init(&tree[k], scenes, 1, heap));
        }
        ASSERT_EQ(tree[0].node_count, tree[1].node_count);
        ASSERT_EQ(tree[0].solids[0].size, tree[1].solids[0].size);
        EXPECT_EQ(0, memcmp(tree[0].solids[0].data, tree[1].solids[0].data, tree[0].solids[0].size));
        EXPECT_EQ(0, memcmp(tree[0].nodes[0].data, tree[1].nodes[0].data, tree[0].nodes[0].size));
        EXPECT_EQ(0, memcmp(tree[0].children, tree[1].children, tree[0].node_count * 4 * sizeof(int)));
        // Cancelled at any of its loops it says so, and can be made again
        for (int stop = 0; stop < 40; ++stop) {
            left = stop;
            if (md_gl_rt_scene_build(scene[0], (md_gl_rt_build_t)how, &stops)) break;
            EXPECT_LT(stop, 39);
        }
        md_gl_rt_scene_clear(scene[0]);
        md_gl_rt_scene_add(scene[0], solids, COUNT, NULL);
        EXPECT_TRUE(md_gl_rt_scene_build(scene[0], (md_gl_rt_build_t)how, &threads));
        for (int k = 0; k < 2; ++k) {
            md_gl_rt_tree_free(&tree[k], heap);
            md_gl_rt_scene_destroy(scene[k]);
        }
    }
    free(solids);
}

static md_float4x4_t placed(void) {
    const md_float3_t axis = direction(), at = point(60.0f);
    const float a = number(-3.0f, 3.0f), c = cosf(a), s = sinf(a), m = number(0.0f, 1.0f) < 0.5f ? -1.0f : 1.0f;     // Mirrored or not
    md_float4x4_t T = md_float4x4_ident();
    for (int i = 0; i < 3; ++i) {
        md_float3_t e = {0};
        e.elem[i] = m;
        const md_float3_t r = md_float3_add(md_float3_add(md_float3_mul1(e, c), md_float3_mul1(md_float3_cross(axis, e), s)), md_float3_mul1(axis, md_float3_dot(axis, e) * (1.0f - c)));
        for (int k = 0; k < 3; ++k) T.elem[i][k] = r.elem[k];
        T.elem[3][i] = at.elem[i];
    }
    return T;
}

// What is drawn in copies is there once, and met in each
UTEST(gl_rt_scene, copies) {
    enum { ALONE = 500, SOME = 300, COPIES = 12, OTHER = 100, OTHERS = 3 };
    md_allocator_i* heap = md_get_heap_allocator();
    seed = 3;
    md_gl_solid_t alone[ALONE], some[SOME], other[OTHER];
    md_float4x4_t at[COPIES], others[OTHERS], back[COPIES], others_back[OTHERS];
    for (int i = 0; i < ALONE; ++i) alone[i] = solid(i % 3, 20.0f);
    for (int i = 0; i < SOME;  ++i) some[i]  = solid(i % 3, 10.0f);
    for (int i = 0; i < OTHER; ++i) other[i] = solid(i % 3, 8.0f);
    for (int i = 0; i < COPIES; ++i) { at[i] = placed(); back[i] = md_float4x4_inverse(at[i]); }
    for (int i = 0; i < OTHERS; ++i) { others[i] = placed(); others_back[i] = md_float4x4_inverse(others[i]); }
    const md_gl_copies_t copies = { .transforms = &at[0].elem[0][0], .count = COPIES }, more = { .transforms = &others[0].elem[0][0], .count = OTHERS };

    // In one scene, or what follows the atoms in another
    for (int apart = 0; apart < 2; ++apart) {
        md_gl_rt_scene_t* scene[2] = { md_gl_rt_scene_create(heap), md_gl_rt_scene_create(heap) };
        md_gl_rt_scene_add(scene[0], alone, ALONE, NULL);
        md_gl_rt_scene_add(scene[apart], some, SOME / 2, &copies);
        md_gl_rt_scene_add(scene[apart], other, OTHER, &more);
        md_gl_rt_scene_add(scene[apart], some + SOME / 2, SOME - SOME / 2, &copies);
        for (int i = 0; i < 2; ++i) ASSERT_TRUE(md_gl_rt_scene_build(scene[i], (md_gl_rt_build_t)i, NULL));
        const md_gl_rt_scene_t* const scenes[2] = { scene[0], scene[1] };
        md_gl_rt_tree_t tree;
        ASSERT_TRUE(md_gl_rt_tree_init(&tree, scenes, 2, heap));
        EXPECT_EQ((size_t)(ALONE + SOME + OTHER), tree.info.spheres + tree.info.capsules + tree.info.triangles);
        EXPECT_EQ((size_t)(COPIES + OTHERS), tree.info.copies);
        flat_t f = flat(&tree);
        int wrong = 0, met = 0, sure = 0, outside = 0;
        for (int i = 0; i < 4000; ++i) {
            // Toward one of the copies
            const md_float4x4_t* T = i % 5 ? &at[i % COPIES] : &others[i % OTHERS];
            const md_float3_t o = point(80.0f), d = md_float3_normalize(md_float3_sub(md_float3_add(md_float3_load(T->elem[3]), point(8.0f)), o));
            int which;
            double lo = 0.0, hi = 0.0, alone_hi = 0.0;
            for (int side = 1; side >= -1; side -= 2) {
                const double alone_at = bound_all(alone, ALONE, NULL, o, d, side);
                double at_most = alone_at;
                for (int k = 0; k < COPIES; ++k) at_most = MD_MIN(at_most, bound_all(some, SOME, &back[k], o, d, side));
                for (int k = 0; k < OTHERS; ++k) at_most = MD_MIN(at_most, bound_all(other, OTHER, &others_back[k], o, d, side));
                if (side > 0) lo = at_most; else { hi = at_most; alone_hi = alone_at; }
            }
            const float  found = trace(&f, o, d, &which);
            const double t     = found == FLT_MAX ? DBL_MAX : found;
            wrong += t + 1.0e-4 < lo * (1.0 - 1.0e-5) || t * (1.0 - 1.0e-5) - 1.0e-4 > hi;     // The first is what floats resolve at 100
            sure  += lo > hi * 0.995;
            met   += hi < alone_hi;
            if (hi < DBL_MAX) {
                const md_float3_t p = md_float3_add(o, md_float3_mul1(d, (float)hi));
                for (int k = 0; k < 3; ++k) outside += p.elem[k] < tree.info.box[0].elem[k] - 1.0e-3f || p.elem[k] > tree.info.box[1].elem[k] + 1.0e-3f;
            }
        }
        EXPECT_EQ(0, wrong);
        EXPECT_GT(sure, 3000);
        EXPECT_GT(met, 500);
        EXPECT_EQ(0, outside);
        flat_free(&f);
        md_gl_rt_tree_free(&tree, heap);
        for (int i = 0; i < 2; ++i) md_gl_rt_scene_destroy(scene[i]);
    }
}

// Triangles of meshes with what they are more than solids: how much of the light they stop, what they enclose, and how they bend
UTEST(gl_rt_scene, meshes) {
    enum { SIDE = 40, VERTICES = SIDE * SIDE, TRIANGLES = 2 * (SIDE - 1) * (SIDE - 1) };
    md_allocator_i* heap = md_get_heap_allocator();
    const md_executor_t threads = { .parallel_for = reversed, .num_threads = 7 };
    static float position[VERTICES * 3], normal[VERTICES * 3];
    static uint32_t index[TRIANGLES * 3], color[TRIANGLES];
    seed = 4;
    for (int y = 0; y < SIDE; ++y) for (int x = 0; x < SIDE; ++x) {
        const md_float3_t n = direction();
        const float p[3] = { (float)x, (float)y, sinf(0.3f * (float)x) * cosf(0.2f * (float)y) };
        memcpy(position + 3 * (y * SIDE + x), p, sizeof(p));
        memcpy(normal + 3 * (y * SIDE + x), n.elem, sizeof(n.elem));
    }
    size_t n = 0, clear = 0;
    for (uint32_t y = 0; y + 1 < SIDE; ++y) for (uint32_t x = 0; x + 1 < SIDE; ++x) {
        const uint32_t v = y * SIDE + x, quad[6] = { v, v + 1, v + SIDE + 1, v, v + SIDE + 1, v + SIDE };
        memcpy(index + 3 * n, quad, sizeof(quad));
        for (int k = 0; k < 2; ++k, ++n) {
            const uint32_t opacity = n % 3 == 0 ? 255 : n % 3 == 1 ? 100 : 0;
            clear += opacity < 255;
            color[n] = opacity << 24 | (uint32_t)n;
        }
    }
    const md_gl_solid_t ball = { .p0 = { 5, 5, 5 }, .p1 = { 5, 5, 5 }, .p2 = { 5, 5, 5 }, .radius = 1.5f, .color0 = 0xFF0000FF, .color1 = 0xFF0000FF };

    md_gl_rt_scene_t* scene = md_gl_rt_scene_create(heap);
    md_gl_rt_mesh_t mesh = { .position = position, .normal = normal, .index = index, .color = color, .vertex_count = VERTICES, .triangle_count = TRIANGLES, .density = 2.5f };
    md_gl_rt_scene_add(scene, &ball, 1, NULL);
    md_gl_rt_scene_add_mesh(scene, &mesh, &threads);
    mesh.density = 0.0f;
    md_gl_rt_scene_add_mesh(scene, &mesh, NULL);
    ASSERT_TRUE(md_gl_rt_scene_build(scene, MD_GL_RT_BUILD_BEST, &threads));
    const md_gl_rt_scene_t* const scenes[1] = { scene };
    md_gl_rt_tree_t tree;
    ASSERT_TRUE(md_gl_rt_tree_init(&tree, scenes, 1, heap));
    EXPECT_EQ((size_t)(2 * TRIANGLES), tree.info.triangles);
    EXPECT_EQ(1u, (unsigned)tree.info.spheres);
    EXPECT_EQ(2 * clear, tree.info.translucent);
    ASSERT_EQ(2u, (unsigned)tree.density_count);
    EXPECT_EQ(2.5f, tree.density[1]);
    EXPECT_EQ(0.0f, tree.info.layers[0].x);
    EXPECT_EQ((float)(SIDE - 1), tree.info.layers[1].y);
    EXPECT_LT(tree.info.layers[1].z, 1.01f);                // The ball is not one of them
    ASSERT_EQ((2 * TRIANGLES + 1) * 4 * sizeof(uint32_t), tree.normals.size);

    const float*    solids  = tree.solids[0].data;
    const uint32_t* normals = tree.normals.data;
    int seen[2] = {0}, wrong = 0;
    for (size_t i = 0; i < 2 * TRIANGLES + 1; ++i) {
        const float* s = solids + 12 * i;
        if (s[3] != 0.0f) {
            EXPECT_EQ(255.0f, s[7]);
            EXPECT_EQ(0.0f, s[11]);             // It is opaque
            continue;
        }
        const uint32_t which = (uint32_t)s[7], opacity = color[which] >> 24, code = (uint32_t)s[11], medium = code >> 8;
        const float* p = position + 3 * index[3 * which];
        wrong += memcmp(s, p, sizeof(float) * 3) != 0;
        if (opacity == 255) wrong += code != 0;
        else {
            // One with nothing to it is still told from an opaque one
            wrong += (code & 255) != opacity && !(opacity == 0 && code == 1);
            seen[medium != 0] += 1;
        }
        for (int k = 0; k < 3; ++k) {
            const uint32_t e = normals[4 * i + (size_t)k];
            const float x = (float)(e & 0xFFFF) / 32767.5f - 1.0f, y = (float)(e >> 16) / 32767.5f - 1.0f;
            md_float3_t v = md_float3_set(x, y, 1.0f - fabsf(x) - fabsf(y));
            const float t = MD_MAX(-v.z, 0.0f);
            v.x += v.x >= 0.0f ? -t : t;
            v.y += v.y >= 0.0f ? -t : t;
            wrong += md_float3_distance(md_float3_normalize(v), md_float3_load(normal + 3 * index[3 * which + (uint32_t)k])) > 1.0e-4f;
        }
        wrong += normals[4 * i + 3] != code;
    }
    EXPECT_EQ(0, wrong);
    EXPECT_EQ((int)clear, seen[0]);
    EXPECT_EQ((int)clear, seen[1]);
    md_gl_rt_tree_free(&tree, heap);

    // Nothing
    md_gl_rt_scene_clear(scene);
    EXPECT_TRUE(md_gl_rt_scene_build(scene, MD_GL_RT_BUILD_QUICK, NULL));
    EXPECT_FALSE(md_gl_rt_tree_init(&tree, scenes, 1, heap));
    EXPECT_EQ(0u, (unsigned)tree.node_count);
    md_gl_rt_tree_free(&tree, heap);
    md_gl_rt_scene_destroy(scene);
}

UTEST(gl_rt_scene, spheres) {
    enum { COUNT = 60 };
    md_allocator_i* heap = md_get_heap_allocator();
    md_float4_t given[COUNT];
    uint32_t color[COUNT];
    seed = 5;
    for (int i = 0; i < COUNT; ++i) {
        const md_float3_t p = point(4.0f);
        given[i] = md_float4_set(p.x, p.y, p.z, number(0.8f, 1.6f));
        color[i] = (i % 4 == 0 ? 0xFFu : 0x50u) << 24 | (uint32_t)i;
    }
    md_sphere_union_t u;
    md_sphere_union_init(&u, given, COUNT, heap);
    ASSERT_GT(u.cap_count, 0u);

    md_gl_rt_scene_t* scene = md_gl_rt_scene_create(heap);
    const md_gl_rt_spheres_t spheres = { .surface = &u, .color = color, .density = 0.5f };
    // Twice, as the caps of the second come after those of the first
    md_gl_rt_scene_add_spheres(scene, &spheres);
    md_gl_rt_scene_add_spheres(scene, &spheres);
    ASSERT_TRUE(md_gl_rt_scene_build(scene, MD_GL_RT_BUILD_BEST, NULL));
    const md_gl_rt_scene_t* const scenes[1] = { scene };
    md_gl_rt_tree_t tree;
    ASSERT_TRUE(md_gl_rt_tree_init(&tree, scenes, 1, heap));
    size_t clear = 0;
    for (uint32_t i = 0; i < u.count; ++i) clear += (color[i] >> 24) < 255;
    EXPECT_EQ(2 * (size_t)u.count, tree.info.spheres);
    EXPECT_EQ(2 * clear, tree.info.translucent);
    EXPECT_EQ(2u, (unsigned)tree.density_count);
    ASSERT_EQ(2 * (size_t)u.cap_count * sizeof(md_float4_t), tree.caps.size);

    flat_t f = flat(&tree);
    const md_float4_t* caps = tree.caps.data;
    int wrong = 0;
    size_t seen = 0;
    for (size_t i = 0; i < tree.info.spheres; ++i) {
        const float* s = f.solids + 12 * i;
        const uint32_t which = (uint32_t)s[7];
        wrong += memcmp(s, &u.sphere[which], sizeof(float) * 4) != 0;
        if (color[which] >> 24 == 255) {
            wrong += s[11] != 0.0f;
            continue;
        }
        seen += 1;
        wrong += s[11] != (float)(0x50 | 1 << 8);
        const uint32_t first = (uint32_t)s[4], count = (uint32_t)s[5] - first;
        wrong += count != u.cap_offset[which + 1] - u.cap_offset[which] || memcmp(caps + first, u.cap + u.cap_offset[which], count * sizeof(md_float4_t)) != 0;
    }
    EXPECT_EQ(0, wrong);
    EXPECT_EQ(2 * clear, seen);
    // Rays meet them as spheres, whatever was put in the place of their other points
    int solid;
    for (int k = 0; k < 500; ++k) {
        const md_float3_t o = md_float3_mul1(direction(), 12.0f), d = md_float3_normalize(md_float3_sub(point(4.0f), o));
        float t = FLT_MAX;
        for (uint32_t i = 0; i < u.count; ++i) t = MD_MIN(t, hit_sphere(md_float3_set(u.sphere[i].x, u.sphere[i].y, u.sphere[i].z), u.sphere[i].w, o, d));
        wrong += trace(&f, o, d, &solid) != t;
    }
    EXPECT_EQ(0, wrong);
    flat_free(&f);
    md_gl_rt_tree_free(&tree, heap);
    md_gl_rt_scene_destroy(scene);
    md_sphere_union_free(&u);
}
