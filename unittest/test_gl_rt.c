#include "utest.h"
#include "gl_context.h"
#include "ses_line.h"

#include <md_gl_api.h>

#include <md_gl.h>
#include <md_gl_rt.h>
#include <md_gl_surface.h>

#include <core/md_allocator.h>
#include <core/md_common.h>
#include <core/md_sphere_union.h>
#include <core/md_vec_math.h>

#include <math.h>
#include <stdlib.h>
#include <string.h>

// A floor (z = 0) as seen from above, with things over it that only the light meets. How much of the light comes to each point of it is
// known, and compared for every pixel of the image

#define SIZE 128
#define EYE  20.0f
#define SEEN 5.0f       // Of the floor: from -this to this
#define HALF 40.0f      // Of its own size

typedef struct sphere_t { md_float3_t c; float r; } sphere_t;

typedef struct {
    gl_context_t gl;
    bool there;
    md_gl_gbuffer_t gbuffer;
    md_gl_surfaces_t* surfaces;
    md_gl_surface_mesh_t floor;
    md_gl_rt_t* rt;
    md_gl_rt_scene_t* scene;
    md_float4x4_t view, proj;
    md_directional_light_t key;
    md_gl_rt_desc_t desc;
    float light[SIZE * SIZE][4], visibility[SIZE * SIZE][4];
} test_t;

static md_allocator_i* alloc(void) { return md_get_heap_allocator(); }

static md_gl_surface_t floor_of(const test_t* t, md_float4_t color) {
    return (md_gl_surface_t){.mesh = &t->floor, .index_count = 6, .model = md_float4x4_ident(), .color = color, .coloring = MD_GL_SURFACE_UNIFORM};
}

static void test_free(test_t* t) {
    if (t->there) {
        md_gl_rt_scene_destroy(t->scene);
        md_gl_rt_destroy(t->rt);
        md_gl_surface_mesh_free(&t->floor);
        md_gl_surfaces_destroy(t->surfaces);
        md_gl_gbuffer_free(&t->gbuffer);
        md_gl_shutdown();
        gl_context_free(&t->gl);
    }
    free(t);
}

static test_t* test_init(void) {
    test_t* t = calloc(1, sizeof(test_t));
    t->there = gl_context_init(&t->gl);
    if (!t->there) return t;
    const float position[4][3] = {{-HALF, -HALF, 0}, {HALF, -HALF, 0}, {HALF, HALF, 0}, {-HALF, HALF, 0}};
    const float normal[4][3]   = {{0, 0, 1}, {0, 0, 1}, {0, 0, 1}, {0, 0, 1}};
    const uint32_t index[6] = {0, 1, 2, 0, 2, 3};
    md_gl_surface_mesh_set(&t->floor, &position[0][0], &normal[0][0], 3, 4, index, 6);
    md_gl_gbuffer_resize(&t->gbuffer, SIZE, SIZE);
    t->surfaces = md_gl_surfaces_create();
    t->rt       = md_gl_rt_create();
    t->scene    = md_gl_rt_scene_create(alloc());
    t->view = md_float4x4_translate(0, 0, -EYE);
    t->proj = md_float4x4_persp(2.0f * atanf(SEEN / EYE), 1.0f, 1.0f, 100.0f);
    t->key  = (md_directional_light_t){.direction = {0, 0, 1}, .irradiance = {1, 1, 1}};
    t->desc = (md_gl_rt_desc_t){
        .gbuffer = &t->gbuffer,
        .camera = {.view = &t->view.elem[0][0], .proj = &t->proj.elem[0][0]},
        .shading = {.mode = MD_GL_SHADING_PHYSICAL, .lighting = {.directional_lights = &t->key, .num_directional_lights = 1,
                    .environment = {.up = {0, 0, 1}, .sky_radiance = {1, 1, 1}, .ground_radiance = {1, 1, 1}}}},
        .shadows = true,
        .scene_key = 1,
        .bounce_light = 1.0f,
        .samples = 32,
        .samples_max = 1024,
    };
    return t;
}

static md_float3_t at(int x, int y) {
    return md_float3_set(((float)x + 0.5f) / SIZE * 2.0f * SEEN - SEEN, ((float)y + 0.5f) / SIZE * 2.0f * SEEN - SEEN, 0.0f);
}

static md_gl_solid_t solid_of(sphere_t s, uint32_t color) {
    return (md_gl_solid_t){.p0 = {s.c.x, s.c.y, s.c.z}, .radius = s.r, .color0 = color, .color1 = color};
}

// The floor is drawn and traced, the rest is in the scene already. False when it is not done in as many frames as it should
static bool traced(test_t* t, md_float4_t floor_color) {
    const md_gl_surface_t floor = floor_of(t, floor_color);
    md_gl_gbuffer_begin(&t->gbuffer);
    md_gl_surfaces_draw_opaque(t->surfaces, &floor, 1, &t->desc.camera, &t->gbuffer);
    md_gl_rt_surfaces_t* read = md_gl_rt_surfaces_read(&floor, 1);
    md_gl_rt_surfaces_add(t->scene, read, NULL);
    md_gl_rt_surfaces_free(read);
    md_gl_rt_tree_t tree;
    const md_gl_rt_scene_t* const scenes[1] = {t->scene};
    if (!md_gl_rt_scene_build(t->scene, MD_GL_RT_BUILD_BEST, NULL) || !md_gl_rt_tree_init(&tree, scenes, 1, alloc())) return false;
    md_gl_rt_set_scene(t->rt, &tree, NULL, false);
    md_gl_rt_tree_free(&tree, alloc());
    md_gl_rt_scene_clear(t->scene);

    md_gl_rt_light_t light = {0};
    for (int i = 0; i < t->desc.samples_max / t->desc.samples && !light.done; ++i) light = md_gl_rt_trace(t->rt, &t->desc);
    t->desc.scene_key += 1;
    if (!light.done || light.samples != t->desc.samples_max || !light.traced.light || glGetError() != GL_NO_ERROR) return false;
    glBindTexture(GL_TEXTURE_2D, light.traced.light);
    glGetTexImage(GL_TEXTURE_2D, 0, GL_RGBA, GL_FLOAT, t->light);
    glBindTexture(GL_TEXTURE_2D, light.traced.visibility);
    glGetTexImage(GL_TEXTURE_2D, 0, GL_RGBA, GL_FLOAT, t->visibility);
    glBindTexture(GL_TEXTURE_2D, 0);
    return true;
}

typedef struct apart_t { float mean, most; size_t count; } apart_t;

static void error_add(apart_t* e, float a, float b) {
    const float d = fabsf(a - b);
    e->mean += d;
    e->most  = d <= e->most ? e->most : d;     // And of what is not a number
    e->count += 1;
}

UTEST(gl_rt, sky) {
    test_t* t = test_init();
    if (!t->there) { test_free(t); UTEST_SKIP("there is no OpenGL"); }
    // One sphere in two copies. From nowhere on the floor is any of them in front of the other. What they hide of the sky, by the cosine
    // of what falls in: r^2 cos / d^2
    const sphere_t s[2] = {{{-2, 0, 1.5f}, 1}, {{2, 1, 1.5f}, 1}};
    const md_float4x4_t to[2] = {md_float4x4_ident(), md_float4x4_translate(4, 1, 0)};
    const md_gl_copies_t copies = {.transforms = &to[0].elem[0][0], .count = 2};
    const md_gl_solid_t one = solid_of(s[0], 0xFF000000u);
    md_gl_rt_scene_add(t->scene, &one, 1, &copies);
    ASSERT_TRUE(traced(t, md_float4_set(1, 1, 1, 1)));
    EXPECT_EQ(1u, md_gl_rt_info(t->rt)->scene.spheres);
    EXPECT_EQ(2u, md_gl_rt_info(t->rt)->scene.copies);
    apart_t seen = {0}, light = {0};
    for (int y = 0; y < SIZE; ++y) for (int x = 0; x < SIZE; ++x) {
        float v = 1.0f;
        for (int i = 0; i < 2; ++i) {
            const md_float3_t d = md_float3_sub(s[i].c, at(x, y));
            const float l = md_float3_length(d);
            v -= s[i].r * s[i].r * d.z / (l * l * l);
        }
        error_add(&seen, v, t->visibility[y * SIZE + x][0]);
        for (int k = 0; k < 3; ++k) error_add(&light, v, t->light[y * SIZE + x][k]);
    }
    EXPECT_LT(seen.mean / (float)seen.count, 0.006f);
    EXPECT_LT(seen.most, 0.05f);
    EXPECT_LT(light.mean / (float)light.count, 0.006f);
    EXPECT_LT(light.most, 0.05f);
    test_free(t);
}

// What of the light from a disc of so many degrees in radius around d passes the sphere, by a sum over it
static float disc_past(sphere_t s, md_float3_t p, md_float3_t d, float degrees) {
    enum { RINGS = 24, STEPS = 64 };
    md_float3_t a = md_float3_normalize(md_float3_cross(d, md_float3_set(1, 0, 0))), b = md_float3_cross(d, a), c = md_float3_sub(s.c, p);
    int past = 0;
    for (int i = 0; i < RINGS; ++i) for (int j = 0; j < STEPS; ++j) {
        const float r = sqrtf(((float)i + 0.5f) / RINGS) * degrees * (3.14159265f / 180.0f), f = 6.2831853f * ((float)j + 0.5f) / STEPS;
        const md_float3_t side = md_float3_add(md_float3_mul1(a, cosf(f)), md_float3_mul1(b, sinf(f)));
        const md_float3_t e = md_float3_add(md_float3_mul1(d, cosf(r)), md_float3_mul1(side, sinf(r)));
        const float along = md_float3_dot(c, e);
        past += along < 0.0f || md_float3_dot(c, c) - along * along > s.r * s.r;
    }
    return (float)past / (RINGS * STEPS);
}

UTEST(gl_rt, shadow) {
    test_t* t = test_init();
    if (!t->there) { test_free(t); UTEST_SKIP("there is no OpenGL"); }
    const sphere_t s = {{0, 0, 4}, 1.5f};
    const float radius[2] = {0.0f, 6.0f};
    t->key.direction = md_float3_normalize(md_float3_set(0.3f, 0.2f, 1.0f));
    for (int k = 0; k < 2; ++k) {
        t->key.radius = radius[k];
        const md_gl_solid_t one = solid_of(s, 0xFF000000u);
        md_gl_rt_scene_add(t->scene, &one, 1, NULL);
        ASSERT_TRUE(traced(t, md_float4_set(1, 1, 1, 1)));
        apart_t lit = {0};
        size_t dark = 0;
        for (int y = 0; y < SIZE; ++y) for (int x = 0; x < SIZE; ++x) {
            const float v = disc_past(s, at(x, y), t->key.direction, radius[k]);
            error_add(&lit, v, t->visibility[y * SIZE + x][1]);
            dark += v == 0.0f;
        }
        EXPECT_GT(dark, 100u);
        EXPECT_LT(lit.mean / (float)lit.count, 0.01f);
        // An edge is somewhere in a pixel, and may be on either side of its middle
        if (k == 1) EXPECT_LT(lit.most, 0.12f);
    }
    test_free(t);
}

UTEST(gl_rt, translucent) {
    test_t* t = test_init();
    if (!t->there) { test_free(t); UTEST_SKIP("there is no OpenGL"); }
    // Over all of it, and so far that no more than a thousandth of the sky is seen past it
    const float reach = 100.0f, z = 3.0f;
    const float position[4][3] = {{-reach, -reach, z}, {reach, -reach, z}, {reach, reach, z}, {-reach, reach, z}};
    const float normal[4][3]   = {{0, 0, 1}, {0, 0, 1}, {0, 0, 1}, {0, 0, 1}};
    const uint32_t index[6] = {0, 1, 2, 0, 2, 3}, color[2] = {0x40FFFFFFu, 0x40FFFFFFu};
    const md_gl_rt_mesh_t plate = {.position = &position[0][0], .normal = &normal[0][0], .index = index, .color = color, .vertex_count = 4, .triangle_count = 2};
    md_gl_rt_scene_add_mesh(t->scene, &plate, NULL);
    ASSERT_TRUE(traced(t, md_float4_set(1, 1, 1, 1)));
    EXPECT_EQ(4u, md_gl_rt_info(t->rt)->scene.triangles);
    EXPECT_EQ(2u, md_gl_rt_info(t->rt)->scene.translucent);
    const float left = 1.0f - 64.0f / 255.0f;
    apart_t sky = {0}, key = {0};
    for (int i = 0; i < SIZE * SIZE; ++i) {
        error_add(&sky, left, t->visibility[i][0]);
        error_add(&key, left, t->visibility[i][1]);
    }
    EXPECT_LT(sky.mean / (float)sky.count, 0.01f);
    EXPECT_LT(key.mean / (float)key.count, 0.01f);
    test_free(t);
}

// How often a ray straight up from p goes through the surface of all of them, and how far it goes inside
static int through(const md_sphere_union_t* u, md_float3_t p, float* inside) {
    int count = 0;
    *inside = 0.0f;
    for (uint32_t i = 0; i < u->count; ++i) {
        const md_float4_t s = u->sphere[i];
        const float h = s.w * s.w - (p.x - s.x) * (p.x - s.x) - (p.y - s.y) * (p.y - s.y);
        if (h <= 0.0f) continue;
        for (int side = -1; side <= 1; side += 2) {
            const md_float3_t n = md_float3_set((p.x - s.x) / s.w, (p.y - s.y) / s.w, (float)side * sqrtf(h) / s.w);
            if (!md_sphere_union_exposed(u, i, n)) continue;
            count   += 1;
            *inside += (float)side * (s.z + s.w * n.z);
        }
    }
    return count;
}

UTEST(gl_rt, spheres) {
    test_t* t = test_init();
    if (!t->there) { test_free(t); UTEST_SKIP("there is no OpenGL"); }
    // Those that overlap are one, and one is by itself above another. What each ray to the light goes through is known
    const md_float4_t given[5] = {{-1, 0, 3, 1.5f}, {0.6f, 0.3f, 3.4f, 1.2f}, {0, 1.3f, 2.6f, 1.0f}, {3, -3, 2, 1.0f}, {3.2f, -3, 5, 0.8f}};
    const uint32_t color[5] = {0x26FFFFFFu, 0x26FFFFFFu, 0x26FFFFFFu, 0x26FFFFFFu, 0x26FFFFFFu};
    md_sphere_union_t u;
    md_sphere_union_init(&u, given, 5, alloc());
    ASSERT_EQ(5u, u.count);
    t->desc.samples_max = 256;
    for (int k = 0; k < 2; ++k) {
        const md_gl_rt_spheres_t spheres = {.surface = &u, .color = color, .density = k ? 0.2f : 0.0f};
        md_gl_rt_scene_add_spheres(t->scene, &spheres);
        ASSERT_TRUE(traced(t, md_float4_set(1, 1, 1, 1)));
        EXPECT_EQ(5u, md_gl_rt_info(t->rt)->scene.translucent);
        apart_t key = {0};
        size_t most = 0, edge = 0;
        for (int y = 0; y < SIZE; ++y) for (int x = 0; x < SIZE; ++x) {
            float inside, beside;
            const md_float3_t p = at(x, y);
            const int n = through(&u, p, &inside);
            most += n == 4;
            // Not where it is another number a few pixels away, as those are smoothed over
            const int side[4] = {through(&u, md_float3_set(p.x + 0.3f, p.y, 0), &beside), through(&u, md_float3_set(p.x - 0.3f, p.y, 0), &beside),
                                 through(&u, md_float3_set(p.x, p.y + 0.3f, 0), &beside), through(&u, md_float3_set(p.x, p.y - 0.3f, 0), &beside)};
            if (side[0] != n || side[1] != n || side[2] != n || side[3] != n) {
                edge += 1;
                continue;
            }
            error_add(&key, powf(1.0f - 38.0f / 255.0f, (float)n) * expf(-spheres.density * inside), t->visibility[y * SIZE + x][1]);
        }
        EXPECT_GT(most, 200u);
        EXPECT_LT(edge, 7000u);
        EXPECT_LT(key.mean / (float)key.count, 0.0005f);
        EXPECT_LT(key.most, 0.06f);        // Beside a corner of theirs
    }
    md_sphere_union_free(&u);
    test_free(t);
}

UTEST(gl_rt, solvent_excluded) {
    test_t* t = test_init();
    if (!t->there) { test_free(t); UTEST_SKIP("there is no OpenGL"); }
    // Three that leave a hollow above and one below, and a fourth apart from them, with a saddle to one of the three
    const float xyz[4][3] = {{-1.5f, -1, 4}, {1.5f, -1, 4.2f}, {0, 1.6f, 3.8f}, {3.6f, -3.1f, 3}}, radius[4] = {1.5f, 1.4f, 1.6f, 1.1f};
    md_ses_patches_t ses;
    ASSERT_TRUE(md_ses_patches_init(&ses, &(md_ses_desc_t){.xyz = xyz[0], .radius = radius, .count = 4, .probe_radius = 1.4}, alloc()));
    ASSERT_GT(ses.spheres.count, 5u);
    ASSERT_GT(ses.num_saddles, 3u);
    md_ses_mesh_t mesh;
    md_ses_saddles_mesh(&mesh, &ses, 2.0e-3, alloc());
    uint32_t* color = malloc((ses.spheres.count + mesh.num_triangles) * sizeof(uint32_t));
    t->desc.samples_max = 256;
    for (int k = 0; k < 3; ++k) {
        const bool opaque = k == 2;
        for (size_t i = 0; i < ses.spheres.count + mesh.num_triangles; ++i) color[i] = opaque ? 0xFFFFFFFFu : 0x26FFFFFFu;
        const float density = k == 1 ? 0.2f : 0.0f;
        md_gl_rt_scene_add_spheres(t->scene, &(md_gl_rt_spheres_t){.surface = &ses.spheres, .color = color, .density = density});
        md_gl_rt_scene_add_mesh(t->scene, &(md_gl_rt_mesh_t){.position = mesh.position, .normal = mesh.normal, .index = mesh.index, .color = color + ses.spheres.count,
                                .vertex_count = mesh.num_vertices, .triangle_count = mesh.num_triangles, .density = density}, NULL);
        ASSERT_TRUE(traced(t, md_float4_set(1, 1, 1, 1)));
        EXPECT_GT(md_gl_rt_info(t->rt)->scene.hollows, 1u);
        EXPECT_EQ(opaque, md_gl_rt_info(t->rt)->scene.translucent == 0);
        apart_t key = {0};
        size_t shade = 0;
        for (int y = 3; y < SIZE; y += 2) for (int x = 3; x < SIZE; x += 2) {
            const md_float3_t p = at(x, y);
            double left[5];
            int layers[5];
            for (int j = 0; j < 5; ++j) {
                // Not where it is another number a few pixels away, as those are smoothed over
                const double o[3] = {p.x + (j == 1 ? 0.3 : j == 2 ? -0.3 : 0.0), p.y + (j == 3 ? 0.3 : j == 4 ? -0.3 : 0.0), 0.0}, up[3] = {0, 0, 1};
                ses_hit_t hit[64];
                layers[j] = ses_line(hit, 64, &ses, &mesh, o, up);
                double inside = 0.0;
                for (int i = 0; i < layers[j]; ++i) inside -= hit[i].way * hit[i].t;
                left[j] = opaque ? (layers[j] == 0) : pow(1.0 - 38.0 / 255.0, layers[j]) * exp(-density * inside);
            }
            if (layers[1] != layers[0] || layers[2] != layers[0] || layers[3] != layers[0] || layers[4] != layers[0]) continue;
            shade += layers[0] > 0;
            error_add(&key, (float)left[0], t->visibility[y * SIZE + x][1]);
        }
        EXPECT_GT(key.count, 2500u);
        EXPECT_GT(shade, 500u);
        EXPECT_LT(key.mean / (float)key.count, 0.002f);
        EXPECT_LT(key.most, 0.08f);
        if (getenv("SURFACE_NUMBERS")) printf("compared %zu, in the shade %zu, off by %.5f in the mean and %.4f at most\n", key.count, shade, key.mean / (float)key.count, key.most);
    }
    free(color);
    md_ses_mesh_free(&mesh);
    md_ses_patches_free(&ses);
    test_free(t);
}

UTEST(gl_rt, bounces) {
    test_t* t = test_init();
    if (!t->there) { test_free(t); UTEST_SKIP("there is no OpenGL"); }
    // Things that lose no light, where it comes from everywhere, are not to be seen: what is hidden from the sky gets as much from what
    // hides it. White is 4 % less than that
    const sphere_t s = {{0, 0, 1.2f}, 1};
    float least[2] = {1, 1}, most[2] = {0, 0};
    for (int k = 0; k < 2; ++k) {
        const md_gl_solid_t one = solid_of(s, 0xFFFFFFFFu);
        md_gl_rt_scene_add(t->scene, &one, 1, NULL);
        t->desc.bounces = k ? 60 : 0;
        t->desc.bounce_light = 1.0f / 0.96f;
        t->key.irradiance = md_float3_set1(0);
        ASSERT_TRUE(traced(t, md_float4_set(1, 1, 1, 1)));
        for (int i = 0; i < SIZE * SIZE; ++i) {
            least[k] = MD_MIN(least[k], t->light[i][1]);
            most[k]  = MD_MAX(most[k],  t->light[i][1]);
        }
    }
    EXPECT_NEAR(1.0f - 1.0f / (1.2f * 1.2f), least[0], 0.05f);
    EXPECT_NEAR(1.0f, least[1], 0.01f);
    EXPECT_NEAR(1.0f, most[1],  0.01f);

    // What a red one passes on is red
    const md_gl_solid_t red = solid_of(s, 0xFF0000FFu);
    md_gl_rt_scene_add(t->scene, &red, 1, NULL);
    ASSERT_TRUE(traced(t, md_float4_set(1, 1, 1, 1)));
    const float* below = t->light[SIZE / 2 * SIZE + SIZE / 2];
    EXPECT_GT(below[0], below[1] + 0.1f);
    EXPECT_NEAR(below[1], below[2], 0.02f);
    test_free(t);
}

UTEST(gl_rt, volume) {
    test_t* t = test_init();
    if (!t->there) { test_free(t); UTEST_SKIP("there is no OpenGL"); }
    // The same everywhere: of the light straight through it there is left what its opacity leaves in each of 150 slabs. It covers one half
    enum { N = 8 };
    float values[N * N * N];
    for (size_t i = 0; i < MD_COUNTOF(values); ++i) values[i] = 1.0f;
    const float transfer[2][4] = {{1, 1, 1, 0.005f}, {1, 1, 1, 0.005f}};
    GLuint tex[2];
    glGenTextures(2, tex);
    glBindTexture(GL_TEXTURE_3D, tex[0]);
    glTexImage3D(GL_TEXTURE_3D, 0, GL_R32F, N, N, N, 0, GL_RED, GL_FLOAT, values);
    glBindTexture(GL_TEXTURE_2D, tex[1]);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA32F, 2, 1, 0, GL_RGBA, GL_FLOAT, transfer);
    for (int i = 0; i < 2; ++i) {
        const GLenum target = i ? GL_TEXTURE_2D : GL_TEXTURE_3D;
        glTexParameteri(target, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
        glTexParameteri(target, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
        glTexParameteri(target, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
        glTexParameteri(target, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
        glBindTexture(target, 0);
    }
    md_float4x4_t model = md_float4x4_ident();
    model.elem[0][0] = 10.0f;
    model.elem[1][1] = 20.0f;
    model.elem[2][2] = 2.0f;
    model.elem[3][1] = -10.0f;
    model.elem[3][2] = 1.0f;
    const md_gl_rt_volume_t volume = {.values = tex[0], .transfer = tex[1], .range_beg = 0.0f, .range_end = 1.0f, .model = model};
    md_gl_rt_set_volumes(t->rt, &volume, 1, NULL);
    ASSERT_TRUE(traced(t, md_float4_set(1, 1, 1, 1)));
    EXPECT_EQ(1u, md_gl_rt_info(t->rt)->volumes);
    const float left = powf(1.0f - transfer[0][3], 150.0f);
    apart_t in = {0}, out = {0};
    for (int y = 0; y < SIZE; ++y) for (int x = 0; x < SIZE; ++x) {
        if (abs(x - SIZE / 2) < 4) continue;
        error_add(x > SIZE / 2 ? &in : &out, x > SIZE / 2 ? left : 1.0f, t->visibility[y * SIZE + x][1]);
    }
    EXPECT_LT(in.mean / (float)in.count, 0.01f);
    EXPECT_LT(out.mean / (float)out.count, 0.002f);

    // Without it, and then without anything
    md_gl_rt_set_volumes(t->rt, NULL, 0, NULL);
    ASSERT_TRUE(traced(t, md_float4_set(1, 1, 1, 1)));
    EXPECT_NEAR(1.0f, t->visibility[SIZE / 2 * SIZE + SIZE - 8][1], 0.002f);
    md_gl_rt_set_scene(t->rt, NULL, NULL, false);
    const md_gl_rt_light_t none = md_gl_rt_trace(t->rt, &t->desc);
    EXPECT_TRUE(none.done);
    EXPECT_EQ(0u, none.traced.light);
    EXPECT_EQ(0u, md_gl_rt_info(t->rt)->scene.triangles);
    glDeleteTextures(2, tex);
    test_free(t);
}
