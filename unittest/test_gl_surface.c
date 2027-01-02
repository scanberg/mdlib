#include "utest.h"
#include "gl_context.h"
#include "ses_line.h"

#include <md_gl_api.h>

#include <md_gl.h>
#include <md_gl_surface.h>
#include <md_ses.h>

#include <core/md_allocator.h>
#include <core/md_common.h>
#include <core/md_hash.h>
#include <core/md_vec_math.h>

#include <math.h>
#include <stdlib.h>
#include <string.h>

// A solvent excluded surface as it is drawn of atoms (md_gl.h), and as a surface that light can pass through (md_gl_surface.h)

#define SIZE  256
#define ATOMS 48
#define PROBE 1.4f

typedef struct { float depth[SIZE * SIZE], normal[SIZE * SIZE][2]; uint32_t pick[SIZE * SIZE]; uint8_t color[SIZE * SIZE][4]; } image_t;

typedef struct {
    gl_context_t gl;
    bool there;
    md_gl_gbuffer_t gbuffer;
    md_gl_surfaces_t* surfaces;
    md_float3_t xyz[ATOMS];
    float radius[ATOMS];
    uint32_t color[ATOMS];
    md_gl_points_t points;
    md_gl_ses_t atoms;
    md_ses_patches_t patches;
    md_gl_surface_spheres_t spheres;
    md_float4x4_t view, proj;
    image_t a, b;
} test_t;

static md_allocator_i* alloc(void) { return md_get_heap_allocator(); }

static void test_free(test_t* t) {
    if (t->there) {
        md_gl_surface_spheres_free(&t->spheres);
        md_ses_patches_free(&t->patches);
        md_gl_ses_free(&t->atoms);
        md_gl_points_free(&t->points);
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
    md_gl_gbuffer_resize(&t->gbuffer, SIZE, SIZE);
    t->surfaces = md_gl_surfaces_create();
    return t;
}

// side: of the box the atoms are in
static void atoms_set(test_t* t, float side, uint32_t seed) {
    for (int i = 0; i < ATOMS; ++i) {
        float r[4];
        for (int k = 0; k < 4; ++k) {
            seed = seed * 1664525u + 1013904223u;
            r[k] = (float)(seed >> 8) / 16777216.0f;
        }
        for (int k = 0; k < 3; ++k) t->xyz[i].elem[k] = side * (r[k] - 0.5f);
        t->radius[i] = 1.2f + 0.7f * r[3];
        t->color[i]  = 0xFF000000u | (seed >> 8);
    }
    const md_ses_desc_t desc = {.xyz = t->xyz[0].elem, .radius = t->radius, .count = ATOMS, .probe_radius = PROBE};
    md_ses_t ses;
    md_ses_extract(&ses, &desc, alloc());
    t->points.count = ATOMS;
    md_gl_points_set_xyz(&t->points, t->xyz, ATOMS, NULL, false);
    md_gl_points_set_radius(&t->points, t->radius, ATOMS);
    md_gl_buffer_set(&t->points.color, MD_GL_RGBA8, ATOMS, t->color);
    md_gl_ses_set(&t->atoms, &ses, ATOMS, alloc());
    md_ses_free(&ses);
    md_ses_patches_free(&t->patches);
    md_ses_patches_init(&t->patches, &desc, alloc());
    md_gl_surface_spheres_set_ses(&t->spheres, &t->patches);
    md_gl_surface_spheres_set_colors(&t->spheres, t->color, ATOMS);
    // Turned, so that no axis of the one is one of the other
    t->view = md_float4x4_mul(md_float4x4_translate(0, 0, -2.5f * side), md_float4x4_from_quat(md_quat_axis_angle(md_float3_normalize(md_float3_set(1.0f, -0.6f, 0.3f)), 0.8f)));
    t->proj = md_float4x4_persp(0.5f, 1.0f, 1.0f, 200.0f);
}

static void image_read(image_t* out, const md_gl_gbuffer_t* g) {
    glBindTexture(GL_TEXTURE_2D, g->depth);
    glGetTexImage(GL_TEXTURE_2D, 0, GL_DEPTH_COMPONENT, GL_FLOAT, out->depth);
    glBindTexture(GL_TEXTURE_2D, g->normal);
    glGetTexImage(GL_TEXTURE_2D, 0, GL_RG, GL_FLOAT, out->normal);
    glBindTexture(GL_TEXTURE_2D, g->pick);
    glGetTexImage(GL_TEXTURE_2D, 0, GL_RED_INTEGER, GL_UNSIGNED_INT, out->pick);
    glBindTexture(GL_TEXTURE_2D, g->color);
    glGetTexImage(GL_TEXTURE_2D, 0, GL_RGBA, GL_UNSIGNED_BYTE, out->color);
    glBindTexture(GL_TEXTURE_2D, 0);
}

static md_gl_surface_t surface_of(const test_t* t) {
    return (md_gl_surface_t){.spheres = &t->spheres, .model = md_float4x4_ident(), .color = {1, 1, 1, 1}, .coloring = MD_GL_SURFACE_SPHERE_COLOR};
}

// Both ways. The atoms in smooth colors, as the surface has them
static void draw_both(test_t* t) {
    const md_gl_coloring_t smooth = {.mode = MD_GL_COLOR_SMOOTH};
    const md_gl_batch_t batches[] = {
        {.kind = MD_GL_SPHERES, .count = ATOMS, .points = t->points, .subset = &t->atoms.exposed, .spheres = {.scale = 1.0f}},
        {.kind = MD_GL_SADDLES, .count = t->atoms.saddle_count, .points = t->points, .ses = {.surface = &t->atoms, .coloring = smooth}},
        {.kind = MD_GL_PROBES,  .count = t->atoms.probe_count,  .points = t->points, .ses = {.surface = &t->atoms, .coloring = smooth}},
    };
    const md_gl_camera_t camera = {.view = &t->view.elem[0][0], .proj = &t->proj.elem[0][0]};
    md_gl_gbuffer_begin(&t->gbuffer);
    md_gl_draw(&(md_gl_frame_t){.camera = camera, .saturation = 1.0f, .batches = batches, .batch_count = MD_COUNTOF(batches)});
    image_read(&t->a, &t->gbuffer);
    const md_gl_surface_t s = surface_of(t);
    md_gl_gbuffer_begin(&t->gbuffer);
    md_gl_surfaces_draw_opaque(t->surfaces, &s, 1, &camera, &t->gbuffer);
    image_read(&t->b, &t->gbuffer);
}

static bool utest_verbose_surface(void) { return getenv("SURFACE_NUMBERS") != NULL; }

UTEST(gl_surface, ses_is_that_of_the_atoms) {
    test_t* t = test_init();
    if (!t->there) { test_free(t); UTEST_SKIP("there is no OpenGL"); }
    for (int k = 0; k < 4; ++k) {
        atoms_set(t, k & 1 ? 14.0f : 9.0f, 5 + k);
        ASSERT_GT(t->spheres.saddle_count, 50u);
        if (k >= 2) t->proj = md_float4x4_ortho(-10, 10, -10, 10, 1, 200);
        draw_both(t);
        EXPECT_EQ((GLenum)GL_NO_ERROR, glGetError());
        const md_float4x4_t inv = md_float4x4_inverse(t->proj);
        size_t seen = 0, cover = 0, deep = 0, turned = 0, painted = 0, picked = 0;
        for (int i = 0; i < SIZE * SIZE; ++i) {
            const bool a = t->a.depth[i] > 0.0f, b = t->b.depth[i] > 0.0f;
            cover += a != b;
            if (!a || !b) continue;
            ++seen;
            // The depth is reversed, from 1 at the near plane
            float z[2];
            for (int j = 0; j < 2; ++j) {
                const float d = 1.0f - 2.0f * (j ? t->b.depth[i] : t->a.depth[i]);
                z[j] = (inv.elem[2][2] * d + inv.elem[3][2]) / (inv.elem[2][3] * d + inv.elem[3][3]);
            }
            deep    += fabsf(z[0] - z[1]) > 2.0e-3f;
            turned  += fabsf(t->a.normal[i][0] - t->b.normal[i][0]) + fabsf(t->a.normal[i][1] - t->b.normal[i][1]) > 2.0e-3f;
            picked  += t->a.pick[i] != t->b.pick[i];
            int most = 0;
            for (int c = 0; c < 3; ++c) most = MD_MAX(most, abs(t->a.color[i][c] - t->b.color[i][c]));
            painted += most > 2;
        }
        EXPECT_GT(seen, 8000u);
        // What is left is at the outlines, where a ray meets one patch or the one behind it
        EXPECT_LE(cover, seen / 1000);
        EXPECT_LE(deep, seen / 500);
        EXPECT_LE(turned, seen / 200);
        EXPECT_LE(picked, seen / 200);
        EXPECT_LE(painted, seen / 200);
        if (utest_verbose_surface()) printf("seen %zu: cover %zu, depth %zu, normal %zu, pick %zu, color %zu, atoms %016llx\n", seen, cover, deep, turned, picked, painted, (unsigned long long)md_hash64(&t->a, sizeof(t->a), 0));
    }
    test_free(t);
}

// Each patch hides as much as it should, and what it encloses too: as by the line through each pixel
UTEST(gl_surface, light_through_ses) {
    test_t* t = test_init();
    if (!t->there) { test_free(t); UTEST_SKIP("there is no OpenGL"); }
    for (int k = 0; k < 2; ++k) {
        atoms_set(t, k ? 14.0f : 9.0f, 21 + k);
        md_gl_surface_t s = surface_of(t);
        s.color.w = 0.3f;
        s.optical_density = 0.1f / MD_GL_SURFACE_EXTINCTION;        // A tenth per Ångström
        const md_gl_surfaces_desc_t desc = {
            .target = {.width = SIZE, .height = SIZE, .radiance = md_gl_gbuffer_radiance(&t->gbuffer), .clear = true},
            .camera = {.view = &t->view.elem[0][0], .proj = &t->proj.elem[0][0]},
            .surfaces = &s, .surface_count = 1, .roughness = 0.5f,
            .shading = {.mode = MD_GL_SHADING_BASIC, .basic = {.light = 0.5f, .ambient = 0.5f}},
        };
        md_gl_surfaces_history_t history = {0};
        bool done = false;
        for (int i = 0; i < 2 * MD_GL_SURFACES_MAX_FRAMES && !done; ++i) ASSERT_TRUE(md_gl_surfaces_draw(t->surfaces, &history, &desc, &done));
        EXPECT_TRUE(done);
        EXPECT_EQ((GLenum)GL_NO_ERROR, glGetError());
        float (*light)[4] = calloc(SIZE * SIZE, sizeof(float[4]));
        glBindTexture(GL_TEXTURE_2D, desc.target.radiance);
        glGetTexImage(GL_TEXTURE_2D, 0, GL_RGBA, GL_FLOAT, light);
        glBindTexture(GL_TEXTURE_2D, 0);

        md_ses_mesh_t mesh;
        md_ses_saddles_mesh(&mesh, &t->patches, 2.0e-3, alloc());
        const md_float4x4_t inv_view = md_float4x4_inverse(t->view), inv_proj = md_float4x4_inverse(t->proj);
        size_t compared = 0, wrong = 0, deep = 0;
        double sum = 0.0, worst = 0.0;
        for (int y = 4; y < SIZE; y += 9) for (int x = 4; x < SIZE; x += 9) {
            // Through the middle of the pixel and its corners: where those are of other patches there is an edge in it
            double through[5];
            int layers[5];
            for (int j = 0; j < 5; ++j) {
                const float px = (float)x + (j < 4 ? (float)(j & 1) : 0.5f), py = (float)y + (j < 4 ? (float)(j >> 1) : 0.5f);
                const md_float4_t v = md_float4x4_mul_float4(inv_proj, md_float4_set(px / SIZE * 2.0f - 1.0f, py / SIZE * 2.0f - 1.0f, -1.0f, 1.0f));
                const md_float3_t d = md_float3_normalize(md_float4x4_mul_float3(inv_view, md_float3_set(v.x / v.w, v.y / v.w, v.z / v.w), 0.0f));
                const md_float3_t o = md_float4x4_mul_float3(inv_view, md_float3_set(0, 0, 0), 1.0f);
                ses_hit_t hit[128];
                layers[j]  = ses_line(hit, 128, &t->patches, &mesh, (double[3]){o.x, o.y, o.z}, (double[3]){d.x, d.y, d.z});
                through[j] = 0.0;
                for (int i = 0; i < layers[j]; ++i) through[j] -= hit[i].way * hit[i].t;
            }
            bool even = layers[4] % 2 == 0;
            for (int j = 0; j < 4; ++j) even &= layers[j] == layers[4] && fabs(through[j] - through[4]) < 0.3;
            if (!even) continue;
            const double alpha = 1.0 - pow(0.7, layers[4]) * exp(-0.1 * through[4]), off = fabs(light[y * SIZE + x][3] - alpha);
            ++compared;
            wrong += off > 0.02;
            deep  += layers[4] > 2;
            sum   += off;
            worst  = MD_MAX(worst, off);
        }
        if (utest_verbose_surface()) printf("compared %zu, more than two layers %zu, off by %.4f in the mean and %.4f at most, wrong %zu\n", compared, deep, sum / (double)compared, worst, wrong);
        EXPECT_GT(compared, 300u);
        EXPECT_GT(deep, 15u);
        EXPECT_LE(wrong, compared / 100);
        EXPECT_LT(sum / (double)compared, 0.003);
        free(light);
        md_ses_mesh_free(&mesh);
        md_gl_surfaces_history_free(&history);
    }
    test_free(t);
}

// A square with a field along x from -1 to 1, which lines are drawn on. lines: NULL for none
static void draw_lines(test_t* t, const md_gl_isolines_t* lines, image_t* out) {
    enum { N = 9 };
    float xyz[N * N * 3], normal[N * N * 3], values[N * N], gradient[N * N * 3];
    uint32_t index[(N - 1) * (N - 1) * 6], count = 0;
    for (int j = 0; j < N; ++j) for (int i = 0; i < N; ++i) {
        const int k = j * N + i;
        const float p[3] = {2.0f * i / (N - 1) - 1.0f, 2.0f * j / (N - 1) - 1.0f, 0.0f}, n[3] = {0, 0, 1}, g[3] = {1, 0, 0};
        memcpy(xyz + 3 * k, p, sizeof(p));
        memcpy(normal + 3 * k, n, sizeof(n));
        memcpy(gradient + 3 * k, g, sizeof(g));
        values[k] = p[0];
        if (i == N - 1 || j == N - 1) continue;
        const uint32_t a = (uint32_t)k, six[6] = {a, a + 1, a + N, a + 1, a + N + 1, a + N};
        memcpy(index + count, six, sizeof(six));
        count += 6;
    }
    md_gl_surface_mesh_t mesh = {0};
    md_gl_surface_mesh_set(&mesh, xyz, normal, 3, N * N, index, count);
    md_gl_surface_mesh_set_values(&mesh, values, gradient, N * N);

    const uint32_t gray[2] = {0xFF808080u, 0xFF808080u};
    uint32_t map;
    glGenTextures(1, &map);
    glBindTexture(GL_TEXTURE_2D, map);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, 2, 1, 0, GL_RGBA, GL_UNSIGNED_BYTE, gray);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);

    t->view = md_float4x4_translate(0, 0, -2);
    t->proj = md_float4x4_persp(1.0f, 1.0f, 0.1f, 100.0f);
    const md_gl_camera_t camera = {.view = &t->view.elem[0][0], .proj = &t->proj.elem[0][0]};
    md_gl_surface_t s = {.mesh = &mesh, .index_count = count, .model = md_float4x4_ident(), .world_to_volume = md_float4x4_ident(), .color = {1, 1, 1, 1},
                         .coloring = MD_GL_SURFACE_VERTEX_FIELD, .field_colormap = map, .field_range_beg = -1, .field_range_end = 1};
    if (lines) s.isolines = *lines;
    md_gl_gbuffer_begin(&t->gbuffer);
    md_gl_surfaces_draw_opaque(t->surfaces, &s, 1, &camera, &t->gbuffer);
    image_read(out, &t->gbuffer);
    glDeleteTextures(1, &map);
    md_gl_surface_mesh_free(&mesh);
}

static bool color_near(const uint8_t* c, int r, int g, int b) { return abs(c[0] - r) < 12 && abs(c[1] - g) < 12 && abs(c[2] - b) < 12; }

// Each is where its value is, in its own color, or dark, with the rim that it is seen by
UTEST(gl_surface, isolines_have_their_colors) {
    test_t* t = test_init();
    if (!t->there) { test_free(t); UTEST_SKIP("there is no OpenGL"); }
    draw_lines(t, NULL, &t->a);
    for (int x = 64; x < 192; ++x) EXPECT_TRUE(color_near(t->a.color[128 * SIZE + x], 128, 128, 128));

    const md_gl_isolines_t lines = {.count = 3, .values = {-0.5f, 0.0f, 0.5f}, .colors = {0, 0xFF0000FFu, 0xFF00FFFFu}, .width = 6.0f};
    draw_lines(t, &lines, &t->a);
    const int at = 128 * SIZE, k = (int)(0.5f * SIZE / (2.0f * 2.0f * tanf(0.5f)) + 0.5f);      // Pixels for 0.5 at a distance of 2
    EXPECT_TRUE(color_near(t->a.color[at + 128 - k], 5, 5, 5));
    EXPECT_TRUE(color_near(t->a.color[at + 128],     255, 0, 0));
    EXPECT_TRUE(color_near(t->a.color[at + 128 + k], 255, 255, 0));
    // The rims, of a pixel or so beside what is gray: a light one of the dark and of the red, and a dark one of the yellow
    int light[3] = {0}, dark[3] = {0};
    for (int i = 0; i < 3; ++i) for (int x = -8; x <= 8; ++x) {
        const uint8_t* c = t->a.color[at + 128 + (i - 1) * k + x];
        light[i] += c[0] > 170 && c[1] > 170 && c[2] > 170;
        dark[i]  += c[0] < 90 && c[1] < 90 && c[2] < 90;
    }
    EXPECT_TRUE(light[0] > 0 && light[1] > 0 && light[2] == 0);
    EXPECT_TRUE(dark[1] == 0 && dark[2] > 0);

    // Without a color they are as with the dark one given
    md_gl_isolines_t plain = lines, given = lines;
    for (int i = 0; i < 3; ++i) { plain.colors[i] = 0; given.colors[i] = 0xFF050505u; }
    draw_lines(t, &plain, &t->a);
    draw_lines(t, &given, &t->b);
    for (int i = 0; i < SIZE * SIZE; ++i) for (int c = 0; c < 3; ++c) EXPECT_LE(abs(t->a.color[i][c] - t->b.color[i][c]), 1);
    test_free(t);
}
