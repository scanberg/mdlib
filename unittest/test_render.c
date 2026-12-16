#include "utest.h"

#include <md_render.h>
#include <core/md_mesh_lod.h>
#include "test_mesh.h"
#include <md_render_mol.h>
#include <md_render_debug.h>
#include <md_compose.h>
#include <md_post.h>

#include <md_system.h>
#include <md_system_state.h>
#include <md_element.h>
#include <md_pdb.h>
#include <md_gro.h>
#include <md_mmcif.h>
#include <md_infer.h>
#include <md_backbone.h>
#include <md_ring.h>
#include <md_bond.h>
#include <md_chem.h>
#include <md_xyz.h>
#include <core/md_arena_allocator.h>
#include <core/md_str.h>

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "bench_rev.h"                    /* MD_BENCH_SOURCE_REV, generated at build time */

#if MD_ENABLE_GPU

/* md_render against analytic answers: every covered pixel, depth and pick is
   compared with a ray intersection computed here on the CPU, for the same
   pixel-centre rays (sample 0 is unjittered). Pixels whose ray grazes a
   silhouette within a small margin are not judged. */

typedef struct {
    md_gpu_device_t  dev;
    md_gpu_stream_t  gfx;
    md_render_ctx_t  r;
    md_render_view_t view;
} fix_t;

static bool f_open(fix_t* f) {
    static bool rev_printed = false;            /* once per run: a stale build shows as one */
    if (!rev_printed) { printf("    mdlib %s\n", MD_BENCH_SOURCE_REV); rev_printed = true; }
    memset(f, 0, sizeof(*f));
    md_gpu_device_desc_t dd = {0};
    dd.enable_validation = true;
    dd.label = "md_render unittest";
    f->dev = md_gpu_device_create(&dd);
    if (!f->dev) return false;
    md_gpu_device_info_t info;
    md_gpu_device_info(f->dev, &info);
    if (!info.supports_graphics) {
        md_gpu_device_destroy(f->dev);
        f->dev = NULL;
        return false;
    }
    f->gfx  = md_gpu_stream_default(f->dev, MD_GPU_STREAM_GRAPHICS);
    f->r    = md_render_create(f->dev, NULL);
    f->view = f->r ? md_render_view_create(f->r, "test view") : NULL;
    return f->gfx && f->r && f->view;
}

static const char* f_skip_reason(void) {
    const char* err = md_gpu_last_error();
    return (err && err[0]) ? err : "No GPU device with graphics support";
}

static void f_close(fix_t* f) {
    if (f->view) md_render_view_destroy(f->gfx, f->view);
    if (f->r) md_render_destroy(f->r);
    md_gpu_stream_sync(f->gfx);
    md_gpu_device_destroy(f->dev);
}

static md_gpu_addr_t f_buf(fix_t* f, const void* data, size_t size) {
    md_gpu_addr_t a = md_gpu_malloc(f->gfx, MD_GPU_MEM_DEVICE, size).gpu;
    if (a && data) md_gpu_upload(f->gfx, a, data, size);
    return a;
}

/* Marks of n points from bitset words over them (NULL: none set) */
static void f_marks_bytes(uint8_t* m, const uint32_t* s0, const uint32_t* s1, uint32_t n) {
    for (uint32_t i = 0; i < n; ++i) {
        m[i] = (uint8_t)((s0 && ((s0[i >> 5] >> (i & 31)) & 1u) ? MD_RENDER_MARK_STATE0 : 0u) |
                         (s1 && ((s1[i >> 5] >> (i & 31)) & 1u) ? MD_RENDER_MARK_STATE1 : 0u));
    }
}
static void f_marks_upload(fix_t* f, md_gpu_addr_t dst, const uint32_t* s0, const uint32_t* s1, uint32_t n) {
    uint8_t* m = malloc(n);
    f_marks_bytes(m, s0, s1, n);
    md_gpu_upload(f->gfx, dst, m, n);
    free(m);
}
static md_gpu_addr_t f_marks(fix_t* f, const uint32_t* s0, const uint32_t* s1, uint32_t n) {
    md_gpu_addr_t a = md_gpu_malloc(f->gfx, MD_GPU_MEM_DEVICE, n).gpu;
    if (a) f_marks_upload(f, a, s0, s1, n);
    return a;
}

static bool f_read(fix_t* f, md_gpu_texture_t t, void* dst, size_t size) {
    md_gpu_tex_region_t r = {0};
    r.extent[2] = 1;
    if (md_gpu_texture_region_size(t, &r) != size) return false;
    md_gpu_mem_t rb = md_gpu_malloc(f->gfx, MD_GPU_MEM_HOST_READ, size);
    if (!rb.cpu) return false;
    bool ok = md_gpu_copy_from_texture(f->gfx, rb.gpu, t, &r);
    md_gpu_stream_sync(f->gfx);
    if (ok) memcpy(dst, rb.cpu, size);
    md_gpu_free(f->gfx, rb.gpu);
    return ok;
}

static bool f_pick(fix_t* f, uint32_t x, uint32_t y, md_render_pick_t* out) {
    if (!md_render_view_pick(f->gfx, f->view, x, y)) return false;
    md_gpu_stream_sync(f->gfx);
    return md_render_view_pick_result(f->view, out);
}

/* ---- Cameras ------------------------------------------------------------------ */

typedef struct {
    bool  ortho;
    float tan_half;     /* perspective: tan(fovy / 2) */
    float half_h;       /* ortho: half height of the view */
    float aspect;
    float n, far_;
} cam_t;

/* Reverse Z, view space looking down -Z; the view matrix is identity. */
static md_render_camera_t make_camera(const cam_t* c) {
    md_render_camera_t m;
    memset(&m, 0, sizeof(m));
    m.view[0] = m.view[5] = m.view[10] = m.view[15] = 1.0f;
    if (c->ortho) {
        m.proj[0]  = 1.0f / (c->half_h * c->aspect);
        m.proj[5]  = 1.0f / c->half_h;
        m.proj[10] = 1.0f / (c->far_ - c->n);
        m.proj[14] = c->far_ / (c->far_ - c->n);
        m.proj[15] = 1.0f;
    } else {                                    /* infinite far plane */
        m.proj[0]  = 1.0f / (c->tan_half * c->aspect);
        m.proj[5]  = 1.0f / c->tan_half;
        m.proj[11] = -1.0f;
        m.proj[14] = c->n;
    }
    return m;
}

typedef struct { double o[3], d[3]; } ray_t;

static ray_t pixel_ray(const cam_t* c, uint32_t w, uint32_t h, double px, double py) {
    double nx = px / w * 2.0 - 1.0, ny = 1.0 - py / h * 2.0;
    ray_t r;
    if (c->ortho) {
        r.o[0] = nx * c->half_h * c->aspect; r.o[1] = ny * c->half_h; r.o[2] = 0;
        r.d[0] = 0; r.d[1] = 0; r.d[2] = -1;
    } else {
        double dx = nx * c->tan_half * c->aspect, dy = ny * c->tan_half, l = sqrt(dx * dx + dy * dy + 1);
        r.o[0] = r.o[1] = r.o[2] = 0;
        r.d[0] = dx / l; r.d[1] = dy / l; r.d[2] = -1 / l;
    }
    return r;
}

static double dot3(const double* a, const double* b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

/* t of the hit and the ray's distance to the centre */
static double sphere_t(ray_t r, const double c[3], double rad, double* dist) {
    double oc[3] = { r.o[0] - c[0], r.o[1] - c[1], r.o[2] - c[2] };
    double b = dot3(oc, r.d), cc = dot3(oc, oc);
    double d2 = cc - b * b;
    *dist = sqrt(d2 > 0 ? d2 : 0);
    double h = rad * rad - d2;
    return h < 0 ? -1 : -b - sqrt(h);
}

/* Distance from the ray (line) to the segment, and t of the capsule hit (-1 none) */
static double capsule_t(ray_t r, const double a[3], const double b[3], double rad, double* dist) {
    /* closest approach by sampling the segment finely, then the exact hit by bisection on the ray */
    double best = 1e30;
    for (int i = 0; i <= 2000; ++i) {
        double s = i / 2000.0, p[3] = { a[0] + (b[0] - a[0]) * s, a[1] + (b[1] - a[1]) * s, a[2] + (b[2] - a[2]) * s };
        double sd;
        sphere_t(r, p, 0, &sd);
        if (sd < best) best = sd;
    }
    *dist = best;
    if (best >= rad) return -1;
    double tmin = 1e30;
    for (int i = 0; i <= 400; ++i) {
        double s = i / 400.0, p[3] = { a[0] + (b[0] - a[0]) * s, a[1] + (b[1] - a[1]) * s, a[2] + (b[2] - a[2]) * s };
        double sd, t = sphere_t(r, p, rad, &sd);
        if (t >= 0 && t < tmin) tmin = t;
    }
    /* the union of spheres is within (rad)(1 - cos) of the capsule: good to ~1e-5 at this sampling */
    return tmin < 1e29 ? tmin : -1;
}

static float proj_depth(const md_render_camera_t* m, const double p[3]) {
    double z = m->proj[10] * p[2] + m->proj[14];
    double w = m->proj[11] * p[2] + m->proj[15];
    return (float)(z / w);
}

/* ---- Scenes -------------------------------------------------------------------- */

/* sRGB colours go through linear and back in the resolve: within one step */
static bool near_rgba(uint32_t a, uint32_t b) {
    for (int c = 0; c < 4; ++c) {
        int x = (int)((a >> (8 * c)) & 0xFF), y = (int)((b >> (8 * c)) & 0xFF);
        if (abs(x - y) > 1) return false;
    }
    return true;
}

static md_render_frame_t frame_of(uint32_t w, uint32_t h, md_render_camera_t cam, const md_render_batch_t* b, uint32_t n) {
    md_render_frame_t f;
    memset(&f, 0, sizeof(f));
    f.width = w;
    f.height = h;
    f.camera = cam;
    f.batches = b;
    f.batch_count = n;
    f.jitter = MD_RENDER_JITTER_NONE;
    f.samples = 1;
    return f;
}

static int check_spheres(fix_t* fx, const cam_t* c, md_render_camera_t cam, uint32_t W, uint32_t H,
                         const double (*ctr)[3], const double* rad, uint32_t n, int* judged) {
    md_render_targets_t t = md_render_view_targets(fx->view);
    uint32_t* id = malloc(W * H * 8);
    float*    dp = malloc(W * H * 4);
    int bad = 0;
    *judged = 0;
    if (!f_read(fx, t.id, id, W * H * 8) || !f_read(fx, t.depth, dp, W * H * 4)) { free(id); free(dp); return -1; }
    for (uint32_t y = 0; y < H; ++y) {
        for (uint32_t x = 0; x < W; ++x) {
            ray_t r = pixel_ray(c, W, H, x + 0.5, y + 0.5);
            double best = 1e30; int who = -1; bool unsure = false;
            for (uint32_t i = 0; i < n; ++i) {
                double dist, tt = sphere_t(r, ctr[i], rad[i], &dist);
                if (fabs(dist - rad[i]) < 2e-3 * rad[i]) unsure = true;
                if (tt >= 0 && tt < best) { best = tt; who = (int)i; }
            }
            if (unsure) continue;
            (*judged)++;
            uint32_t ix = id[2 * (y * W + x)], iy = id[2 * (y * W + x) + 1];
            if (who < 0) {
                if (iy != 0) bad++;
                continue;
            }
            if ((iy >> 20) == 0 || ix != (uint32_t)who) { bad++; continue; }
            double p[3] = { r.o[0] + r.d[0] * best, r.o[1] + r.d[1] * best, r.o[2] + r.d[2] * best };
            float ed = proj_depth(&cam, p);
            if (fabsf(ed - dp[y * W + x]) > 1e-4f * fmaxf(fabsf(ed), 1e-3f) + 1e-6f) bad++;
        }
    }
    free(id); free(dp);
    return bad;
}

UTEST(render, sphere_coverage_depth_pick_perspective) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 96, H = 64;
    cam_t c = { .tan_half = 0.4f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);

    const double ctr[3][3] = { { 0, 0, -10 }, { 2.2, 0.8, -12 }, { -1.5, -0.9, -8 } };
    const double rad[3]    = { 1.5, 2.0, 0.7 };
    float pos[9], radius[3];
    for (int i = 0; i < 3; ++i) { for (int k = 0; k < 3; ++k) pos[3 * i + k] = (float)ctr[i][k]; radius[i] = (float)rad[i]; }

    md_render_batch_t b = {0};
    b.key = 7;
    b.kind = MD_RENDER_SPHERES;
    b.count = 3;
    b.points.count = 3;
    b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.points.radius = f_buf(&fx, radius, sizeof(radius));
    b.style.spheres.radius_scale = 1.0f;
    b.color.mode = MD_RENDER_COLOR_UNIFORM;
    b.color.uniform = 0xFF00FF00u;

    md_render_frame_t f = frame_of(W, H, cam, &b, 1);
    md_render_status_t st;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(MD_RENDER_WORK_RASTER | MD_RENDER_WORK_RESOLVE | MD_RENDER_WORK_MASK, st.work);

    int judged = 0;
    int bad = check_spheres(&fx, &c, cam, W, H, ctr, rad, 3, &judged);
    EXPECT_EQ(0, bad);
    EXPECT_GT(judged, (int)(W * H * 9 / 10));

    /* Pick the projected centre of sphere 2 */
    uint32_t px = (uint32_t)((ctr[2][0] / -ctr[2][2] / (c.tan_half * c.aspect) * 0.5 + 0.5) * W);
    uint32_t py = (uint32_t)((0.5 - ctr[2][1] / -ctr[2][2] / c.tan_half * 0.5) * H);
    md_render_pick_t pk;
    ASSERT_TRUE(f_pick(&fx, px, py, &pk));
    EXPECT_EQ(7u, (unsigned)pk.key);
    EXPECT_EQ(MD_RENDER_SPHERES, pk.kind);
    EXPECT_EQ(2u, pk.element);
    EXPECT_EQ(2u, pk.attr);
    EXPECT_EQ(2u, pk.id);
    ray_t r = pixel_ray(&c, W, H, px + 0.5, py + 0.5);
    double dist, tt = sphere_t(r, ctr[2], rad[2], &dist);
    for (int k = 0; k < 3; ++k) EXPECT_NEAR(r.o[k] + r.d[k] * tt, pk.position[k], 1e-3);

    /* Background */
    ASSERT_TRUE(f_pick(&fx, 0, 0, &pk));
    EXPECT_EQ(0u, (unsigned)pk.key);

    /* Colour: uniform green, covered */
    uint32_t* col = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4));
    EXPECT_TRUE(near_rgba(0xFF00FF00u, col[py * W + px]));
    EXPECT_EQ(0u, col[0]);
    free(col);
    f_close(&fx);
}

/* Radii from a table: float4 points whose w is a type, an index into it;
   the spheres as drawn are those of the table's radii, and a type past the
   table's end is radius 0 (not drawn) */
UTEST(render, sphere_radius_table) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 64, H = 64;
    cam_t c = { .ortho = true, .half_h = 3.0f, .aspect = 1.0f, .n = 0.0f, .far_ = 50.0f };
    md_render_camera_t cam = make_camera(&c);
    const double ctr[2][3] = { { 0.5, 0.2, -10 }, { -1.0, -1.0, -20 } };
    const double rad[2]    = { 1.2, 2.5 };
    const float table[3]   = { 0.0f, 2.5f, 1.2f };
    const uint32_t type[3] = { 2u, 1u, 7u };   /* the third: past the table */
    float pts[12];
    for (int i = 0; i < 3; ++i) {
        for (int k = 0; k < 3; ++k) pts[4 * i + k] = i < 2 ? (float)ctr[i][k] : (k == 2 ? -10.0f : 2.0f);
        memcpy(&pts[4 * i + 3], &type[i], 4);
    }
    md_gpu_addr_t P = f_buf(&fx, pts, sizeof(pts));
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = 3; b.points.count = 3;
    b.points.position = P;      b.points.stride = 16;
    b.points.radius   = P + 12; b.points.radius_stride = 16;
    b.points.radius_table = f_buf(&fx, table, sizeof(table));
    b.points.radius_table_count = 3;
    b.style.spheres.radius_scale = 1.0f;
    md_render_frame_t f = frame_of(W, H, cam, &b, 1);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    int judged = 0;
    EXPECT_EQ(0, check_spheres(&fx, &c, cam, W, H, ctr, rad, 2, &judged));
    EXPECT_GT(judged, (int)(W * H * 9 / 10));
    f_close(&fx);
}

UTEST(render, sphere_coverage_orthographic) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 64, H = 64;
    cam_t c = { .ortho = true, .half_h = 3.0f, .aspect = 1.0f, .n = 0.0f, .far_ = 50.0f };
    md_render_camera_t cam = make_camera(&c);
    const double ctr[2][3] = { { 0.5, 0.2, -10 }, { -1.0, -1.0, -20 } };
    const double rad[2]    = { 1.2, 2.5 };
    float pos[6], radius[2];
    for (int i = 0; i < 2; ++i) { for (int k = 0; k < 3; ++k) pos[3 * i + k] = (float)ctr[i][k]; radius[i] = (float)rad[i]; }
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = 2; b.points.count = 2;
    b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.points.radius   = f_buf(&fx, radius, sizeof(radius));
    b.style.spheres.radius_scale = 1.0f;
    md_render_frame_t f = frame_of(W, H, cam, &b, 1);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    int judged = 0;
    EXPECT_EQ(0, check_spheres(&fx, &c, cam, W, H, ctr, rad, 2, &judged));
    EXPECT_GT(judged, (int)(W * H * 9 / 10));
    f_close(&fx);
}

UTEST(render, capsule_coverage_depth_pick) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 80, H = 60;
    cam_t c = { .tan_half = 0.45f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    /* Two capsules: one oblique, receding in depth; one nearly along the view axis */
    const double P[4][3] = { { -3, -1, -9 }, { 2.5, 1.5, -14 }, { 1.0, -1.5, -7 }, { 1.3, -1.2, -11 } };
    const double R = 0.6;
    float pos[12];
    for (int i = 0; i < 4; ++i) for (int k = 0; k < 3; ++k) pos[3 * i + k] = (float)P[i][k];
    uint32_t colors[4] = { 0xFF0000FFu, 0xFFFF0000u, 0xFF00FF00u, 0xFF00FFFFu };
    md_render_batch_t b = {0};
    b.key = 3; b.kind = MD_RENDER_CAPSULES; b.count = 2; b.points.count = 4;
    b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.points.color.data    = f_buf(&fx, colors, sizeof(colors));
    b.style.capsules.radius = (float)R;
    b.color.sharpness = 1.0f;
    md_render_frame_t f = frame_of(W, H, cam, &b, 1);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));

    md_render_targets_t t = md_render_view_targets(fx.view);
    uint32_t* id = malloc(W * H * 8);
    float*    dp = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, t.id, id, W * H * 8));
    ASSERT_TRUE(f_read(&fx, t.depth, dp, W * H * 4));
    int bad = 0, judged = 0, covered = 0;
    for (uint32_t y = 0; y < H; ++y) for (uint32_t x = 0; x < W; ++x) {
        ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
        double best = 1e30; int who = -1; bool unsure = false;
        for (int e = 0; e < 2; ++e) {
            double dist, tt = capsule_t(r, P[2 * e], P[2 * e + 1], R, &dist);
            if (fabs(dist - R) < 3e-3 * R) unsure = true;
            if (tt >= 0 && tt < best) { best = tt; who = e; }
        }
        if (unsure) continue;
        judged++;
        uint32_t ix = id[2 * (y * W + x)], iy = id[2 * (y * W + x) + 1];
        if (who < 0) { if (iy) bad++; continue; }
        covered++;
        if (!iy || ix != (uint32_t)who) { bad++; continue; }
        double p[3] = { r.d[0] * best, r.d[1] * best, r.d[2] * best };
        float ed = proj_depth(&cam, p);
        if (fabsf(ed - dp[y * W + x]) > 2e-4f * ed) bad++;
    }
    free(id); free(dp);
    EXPECT_EQ(0, bad);
    EXPECT_GT(covered, 200);
    EXPECT_GT(judged, (int)(W * H * 9 / 10));

    /* Pick near each end of capsule 0: the nearer point's attribute, its colour (sharp) */
    for (int end = 0; end < 2; ++end) {
        double s = end ? 0.8 : 0.2, q[3];
        for (int k = 0; k < 3; ++k) q[k] = P[0][k] + (P[1][k] - P[0][k]) * s;
        uint32_t px = (uint32_t)((q[0] / -q[2] / (c.tan_half * c.aspect) * 0.5 + 0.5) * W);
        uint32_t py = (uint32_t)((0.5 - q[1] / -q[2] / c.tan_half * 0.5) * H);
        md_render_pick_t pk;
        ASSERT_TRUE(f_pick(&fx, px, py, &pk));
        EXPECT_EQ(3u, (unsigned)pk.key);
        EXPECT_EQ(0u, pk.element);
        EXPECT_EQ((uint32_t)end, pk.attr);
        uint32_t* col = malloc(W * H * 4);
        ASSERT_TRUE(f_read(&fx, t.color, col, W * H * 4));
        EXPECT_TRUE(near_rgba(colors[end], col[py * W + px]));
        free(col);
    }
    f_close(&fx);
}

/* Capsules in a periodic cell (style.capsules.cell): a batch of half 0 and its twin of half 1 over the same two
   capsules in a 10 A cube, one whole within it, one between points wrapped to opposite x faces (9.4 A apart, 0.73 A
   at their nearest images). The whole one is half 0's alone; the split one two halves, each from its point to the
   middle of the capsule to the other's nearest image, nothing between the faces. Coverage, which half each pixel
   shows, depth; then picks of each half near its middle: its own point's attribute and colour (sharp). */
UTEST(render, capsules_periodic_halves) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 160, H = 120;
    cam_t c = { .tan_half = 0.45f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    const double P[4][3] = { { -1.5, -1.5, -12 }, { 0.5, -1.2, -12.5 }, { -4.6, 1.0, -12 }, { 4.8, 1.3, -12.4 } };
    const double R = 0.25, L = 10.0;
    float pos[12];
    for (int i = 0; i < 4; ++i) for (int k = 0; k < 3; ++k) pos[3 * i + k] = (float)P[i][k];
    const float cell[9] = { (float)L, 0, (float)L, 0, 0, (float)L, (float)(1 / L), (float)(1 / L), (float)(1 / L) };   /* ax, bx, by, cx, cy, cz, reciprocals */
    uint32_t colors[4] = { 0xFF0000FFu, 0xFFFF0000u, 0xFF00FF00u, 0xFF00FFFFu };
    md_render_batch_t b[2];
    memset(b, 0, sizeof(b));
    b[0].key = 3; b[0].kind = MD_RENDER_CAPSULES; b[0].count = 2; b[0].points.count = 4;
    b[0].points.position = f_buf(&fx, pos, sizeof(pos));
    b[0].points.color.data    = f_buf(&fx, colors, sizeof(colors));
    b[0].style.capsules.radius = (float)R;
    b[0].style.capsules.cell   = f_buf(&fx, cell, sizeof(cell));
    b[0].color.sharpness = 1.0f;
    b[1] = b[0];
    b[1].key = 4;
    b[1].style.capsules.half = 1;
    md_render_frame_t f = frame_of(W, H, cam, b, 2);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));

    /* What should be drawn: capsule 0 whole (batch 0), capsule 1's halves (batch 0 and 1) */
    double d[3] = { P[3][0] - P[2][0] - L, P[3][1] - P[2][1], P[3][2] - P[2][2] };     /* at the nearest images */
    double m0[3], m1[3];
    for (int k = 0; k < 3; ++k) { m0[k] = P[2][k] + 0.5 * d[k]; m1[k] = P[3][k] - 0.5 * d[k]; }
    const double* seg[3][2] = { { P[0], P[1] }, { P[2], m0 }, { m1, P[3] } };
    const uint32_t slot[3] = { 0, 0, 1 }, elem[3] = { 0, 1, 1 };

    md_render_targets_t t = md_render_view_targets(fx.view);
    uint32_t* id = malloc(W * H * 8);
    float*    dp = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, t.id, id, W * H * 8));
    ASSERT_TRUE(f_read(&fx, t.depth, dp, W * H * 4));
    int bad = 0, judged = 0, covered[3] = {0};
    for (uint32_t y = 0; y < H; ++y) for (uint32_t x = 0; x < W; ++x) {
        ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
        double best = 1e30; int who = -1; bool unsure = false;
        for (int e = 0; e < 3; ++e) {
            double dist, tt = capsule_t(r, seg[e][0], seg[e][1], R, &dist);
            if (fabs(dist - R) < 3e-3 * R) unsure = true;
            if (tt >= 0 && tt < best) { best = tt; who = e; }
        }
        if (unsure) continue;
        judged++;
        uint32_t ix = id[2 * (y * W + x)], iy = id[2 * (y * W + x) + 1];
        if (who < 0) {
            if (iy) { bad++; if (bad < 6) printf("    pixel (%u, %u): drawn, nothing there\n", x, y); }
            continue;
        }
        covered[who]++;
        if (!iy || ix != elem[who] || (iy >> 20) != slot[who] + 1) {
            bad++;
            if (bad < 6) printf("    pixel (%u, %u): %u of batch %d, expected part %d\n", x, y, ix, (int)(iy >> 20) - 1, who);
            continue;
        }
        double p[3] = { r.d[0] * best, r.d[1] * best, r.d[2] * best };
        float ed = proj_depth(&cam, p);
        if (fabsf(ed - dp[y * W + x]) > 2e-4f * ed) bad++;
    }
    free(id); free(dp);
    EXPECT_EQ(0, bad);
    EXPECT_GT(covered[0], 100);
    EXPECT_GT(covered[1], 15);
    EXPECT_GT(covered[2], 15);
    EXPECT_GT(judged, (int)(W * H * 9 / 10));

    /* Each half near the middle of the whole: its own point, its own colour */
    uint32_t* col = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, t.color, col, W * H * 4));
    for (int h = 0; h < 2; ++h) {
        const double* a = seg[1 + h][0];
        const double* e = seg[1 + h][1];
        double q[3];
        for (int k = 0; k < 3; ++k) q[k] = h ? e[k] + (a[k] - e[k]) * 0.75 : a[k] + (e[k] - a[k]) * 0.75;
        uint32_t px = (uint32_t)((q[0] / -q[2] / (c.tan_half * c.aspect) * 0.5 + 0.5) * W);
        uint32_t py = (uint32_t)((0.5 - q[1] / -q[2] / c.tan_half * 0.5) * H);
        md_render_pick_t pk;
        ASSERT_TRUE(f_pick(&fx, px, py, &pk));
        EXPECT_EQ(3u + (uint32_t)h, (unsigned)pk.key);
        EXPECT_EQ(1u, pk.element);
        EXPECT_EQ(2u + (uint32_t)h, pk.attr);
        EXPECT_TRUE(near_rgba(colors[2 + h], col[py * W + px]));
    }
    free(col);
    f_close(&fx);
}

/* ---- Splines ------------------------------------------------------------------- */

static int compare_views(fix_t* fx, md_render_view_t a, md_render_view_t b, uint32_t W, uint32_t H, int* covered);
static bool raster_stats(fix_t* fx, md_render_view_t v, const md_render_frame_t* f, md_render_stats_t* st);

/* Distance from p to the rectangle x in [x0, x1], y in [yc - a, yc + a], z 0 */
static double rect_dist(const double p[3], double x0, double x1, double yc, double a) {
    double dx = p[0] < x0 ? x0 - p[0] : p[0] > x1 ? p[0] - x1 : 0.0;
    double dy = fabs(p[1] - yc) - a;
    if (dy < 0) dy = 0;
    return sqrt(dx * dx + dy * dy + p[2] * p[2]);
}

/* Straight splines along local x: each part is a rectangle (the swept
   segment of its width) widened by the radius, exactly what the pieces of a
   straight spline make, caps included */
typedef struct bar_part_t { double x0, x1, yc, a; int element; } bar_part_t;
typedef struct bar_scene_t {
    double R[3][3];      /* local to view: view = R local + t */
    double t[3];
    double radius;
    const bar_part_t* part;
    int part_count;
} bar_scene_t;

/* The scene's distance at view-space p, and the nearest part and how far the next nearest is behind it */
static double bar_sdf(const bar_scene_t* s, const double pv[3], int* who, double* gap) {
    double q[3] = { pv[0] - s->t[0], pv[1] - s->t[1], pv[2] - s->t[2] }, p[3];
    for (int i = 0; i < 3; ++i) p[i] = s->R[0][i] * q[0] + s->R[1][i] * q[1] + s->R[2][i] * q[2];   /* R^T q */
    double best = 1e30, second = 1e30;
    *who = -1;
    for (int k = 0; k < s->part_count; ++k) {
        double d = rect_dist(p, s->part[k].x0, s->part[k].x1, s->part[k].yc, s->part[k].a) - s->radius;
        if (d < best) { second = best; best = d; *who = s->part[k].element; }
        else if (d < second) second = d;
    }
    *gap = second - best;
    return best;
}

/* Every pixel against the scene, sphere traced: coverage, the part (where no
   other is as near), depth. Rays that graze it are not judged. */
static int check_bars(fix_t* fx, const cam_t* c, md_render_camera_t cam, uint32_t W, uint32_t H, const bar_scene_t* s, int* judged) {
    md_render_targets_t t = md_render_view_targets(fx->view);
    uint32_t* id = malloc(W * H * 8);
    float*    dp = malloc(W * H * 4);
    int bad = 0;
    *judged = 0;
    if (!f_read(fx, t.id, id, W * H * 8) || !f_read(fx, t.depth, dp, W * H * 4)) { free(id); free(dp); return -1; }
    for (uint32_t y = 0; y < H; ++y) {
        for (uint32_t x = 0; x < W; ++x) {
            ray_t r = pixel_ray(c, W, H, x + 0.5, y + 0.5);
            double tt = 0.0, dmin = 1e30, gap = 0.0;
            int who = -1;
            bool hit = false;
            for (int it = 0; it < 4000 && tt < 200.0; ++it) {
                double p[3] = { r.o[0] + r.d[0] * tt, r.o[1] + r.d[1] * tt, r.o[2] + r.d[2] * tt };
                double d = bar_sdf(s, p, &who, &gap);
                if (d < 1e-7) { hit = true; break; }
                if (d < dmin) dmin = d;
                tt += d;
            }
            if (!hit && dmin < 2e-3) continue;              /* grazes */
            if (hit && dmin < 2e-3 && tt > 0) {
                /* near the silhouette on the way in: judge only if the ray came in steeply */
                continue;
            }
            (*judged)++;
            uint32_t ix = id[2 * (y * W + x)], iy = id[2 * (y * W + x) + 1];
            if (!hit) { if (iy != 0) bad++; continue; }
            if ((iy >> 20) == 0) { bad++; continue; }
            if (gap > 1e-3 && ix != (uint32_t)who) { bad++; if (bad < 6) printf("    pixel (%u, %u): part %u, expected %d\n", x, y, ix, who); continue; }
            double p[3] = { r.o[0] + r.d[0] * tt, r.o[1] + r.d[1] * tt, r.o[2] + r.d[2] * tt };
            float ed = proj_depth(&cam, p);
            if (fabsf(ed - dp[y * W + x]) > 1e-4f * fmaxf(fabsf(ed), 1e-3f) + 1e-6f) {
                bad++;
                if (bad < 6) printf("    pixel (%u, %u): depth %.7g, expected %.7g\n", x, y, dp[y * W + x], ed);
            }
        }
    }
    free(id); free(dp);
    return bad;
}

/* Straight splines are exact: a ribbon of seven control points whose parts
   are widths of their own (steps: caps on the wider side), one part hidden
   (caps on its neighbours), and a tube of four (width 0: a capsule). Turned,
   seen in perspective; coverage, the part each pixel shows and depth against
   the rectangles widened by the radius. Then hidden parts, a pick. */
UTEST(render, spline_straight_parts) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    /* the full curve, exact at any distance: the splines' subsampling (a level of detail, md_render_debug_spline_stride)
       off; at its default these points' clusters blend toward the next stride, widths included */
    md_render_debug_spline_stride(0.0f);
    const uint32_t W = 128, H = 96;
    cam_t c = { .tan_half = 0.45f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    enum { NA = 7, NB = 4, N = NA + NB };
    const double d = 1.2, radius = 0.22;
    const double wa[NA] = { 0.5, 0.5, 0.9, 0.9, 0.3, 0.6, 0.6 };
    /* the local frame turned: about x by 50 degrees, then about y by 25 */
    const double ax = 50 * 3.14159265358979 / 180, ay = 25 * 3.14159265358979 / 180;
    const double Rx[3][3] = { { 1, 0, 0 }, { 0, cos(ax), -sin(ax) }, { 0, sin(ax), cos(ax) } };
    const double Ry[3][3] = { { cos(ay), 0, sin(ay) }, { 0, 1, 0 }, { -sin(ay), 0, cos(ay) } };
    bar_scene_t sc = { .t = { -0.4, -0.2, -11.0 }, .radius = radius };
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { sc.R[i][j] = 0; for (int k = 0; k < 3; ++k) sc.R[i][j] += Ry[i][k] * Rx[k][j]; }
    float pos[N * 3], axis[N * 4], profile[N * 4];
    uint32_t index[N];
    double local[N][3];
    for (int k = 0; k < NA; ++k) { local[k][0] = -3.6 + k * d; local[k][1] = -0.8; local[k][2] = 0; }
    for (int k = 0; k < NB; ++k) { local[NA + k][0] = -2.0 + k * d; local[NA + k][1] = 1.6; local[NA + k][2] = 0; }
    for (int k = 0; k < N; ++k) {
        for (int i = 0; i < 3; ++i) pos[3 * k + i] = (float)(sc.R[i][0] * local[k][0] + sc.R[i][1] * local[k][1] + sc.R[i][2] * local[k][2] + sc.t[i]);
        for (int i = 0; i < 3; ++i) axis[4 * k + i] = (float)(sc.R[i][1] * ((k % 2) ? 2.0 : 0.5));    /* local y, any length */
        axis[4 * k + 3] = 0;
        profile[4 * k] = profile[4 * k + 1] = k < NA ? (float)wa[k] : 0.0f;
        profile[4 * k + 2] = profile[4 * k + 3] = (float)radius;
        index[k] = (uint32_t)k;
    }
    index[0] |= MD_RENDER_SPLINE_FIRST; index[NA - 1] |= MD_RENDER_SPLINE_LAST;
    index[NA] |= MD_RENDER_SPLINE_FIRST; index[N - 1] |= MD_RENDER_SPLINE_LAST;
    uint32_t vis = ~0u & ~(1u << 3);                    /* part 3 hidden */
    bar_part_t parts[N];
    int np = 0;
    for (int k = 0; k < N; ++k) {
        if (k == 3) continue;
        const bool first = k == 0 || k == NA, last = k == NA - 1 || k == N - 1;
        parts[np].x0 = local[k][0] - (first ? 0.0 : 0.5 * d);
        parts[np].x1 = local[k][0] + (last ? 0.0 : 0.5 * d);
        parts[np].yc = local[k][1];
        parts[np].a  = profile[4 * k];
        parts[np].element = k;
        np++;
    }
    sc.part = parts; sc.part_count = np;

    md_render_batch_t b = {0};
    b.key = 9; b.kind = MD_RENDER_SPLINES; b.count = N; b.points.count = N;
    b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.points.visible[0].data = f_buf(&fx, &vis, 4);
    b.index = f_buf(&fx, index, sizeof(index));
    b.style.splines.axis    = f_buf(&fx, axis, sizeof(axis));
    b.style.splines.profile = f_buf(&fx, profile, sizeof(profile));
    md_render_frame_t f = frame_of(W, H, cam, &b, 1);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    int judged = 0;
    EXPECT_EQ(0, check_bars(&fx, &c, cam, W, H, &sc, &judged));
    EXPECT_GT(judged, (int)(W * H * 8 / 10));
    printf("    %d parts drawn (one hidden), %d pixels judged\n", np, judged);

    /* the same with the compute raster asked for every part but the spline parts' round tubes left out
       (MD_RENDER_DEBUG_NO_SPLINE_TUBES; spline_tubes_small_in_the_compute_raster has them): the same ids and depths to
       the bit, all from the hardware raster */
    md_render_view_t hw = md_render_view_create(fx.r, "hardware only");
    md_render_frame_t fh = f;
    md_render_debug_view(hw, MD_RENDER_DEBUG_NO_COMPUTE_RASTER, 0.0f);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, hw, &fh, NULL));
    md_render_debug_view(fx.view, MD_RENDER_DEBUG_NO_SPLINE_TUBES, 1000.0f);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_gpu_stream_sync(fx.gfx);
    md_render_stats_t st;
    ASSERT_TRUE(md_render_view_stats(fx.view, &st));
    EXPECT_EQ(0u, st.compute[0] + st.compute[1]);
    EXPECT_EQ((uint32_t)(N - 1), st.hardware[0] + st.hardware[1]);
    int covered = 0;
    EXPECT_EQ(0, compare_views(&fx, fx.view, hw, W, H, &covered));
    md_render_view_destroy(fx.gfx, hw);

    /* a pick at part 5's middle: the part, its point on the face */
    double pl[3] = { local[5][0], local[5][1], radius }, pv[3];
    for (int i = 0; i < 3; ++i) pv[i] = sc.R[i][0] * pl[0] + sc.R[i][1] * pl[1] + sc.R[i][2] * pl[2] + sc.t[i];
    uint32_t qx = (uint32_t)((pv[0] / -pv[2] / (c.tan_half * c.aspect) * 0.5 + 0.5) * W);
    uint32_t qy = (uint32_t)((0.5 - pv[1] / -pv[2] / c.tan_half * 0.5) * H);
    md_render_pick_t pk;
    ASSERT_TRUE(f_pick(&fx, qx, qy, &pk));
    EXPECT_EQ(9u, (unsigned)pk.key);
    EXPECT_EQ(MD_RENDER_SPLINES, pk.kind);
    EXPECT_EQ(5u, pk.element);
    ray_t r = pixel_ray(&c, W, H, qx + 0.5, qy + 0.5);
    double tt = 0.0, gap;
    int who;
    for (int it = 0; it < 4000; ++it) {
        double p[3] = { r.o[0] + r.d[0] * tt, r.o[1] + r.d[1] * tt, r.o[2] + r.d[2] * tt };
        double dd = bar_sdf(&sc, p, &who, &gap);
        if (dd < 1e-7) break;
        tt += dd;
    }
    for (int k = 0; k < 3; ++k) EXPECT_NEAR(r.o[k] + r.d[k] * tt, pk.position[k], 1e-3);
    md_render_debug_spline_stride(-1.0f);
    f_close(&fx);
}


/* Curved splines against the sweep they stand for: the union of the balls
   of the radius around the profile's segments, sampled densely along each
   part from the same B-spline (mirrored ends, unit axes in the sign given,
   made orthogonal to the tangent). The renderer cuts parts into straight
   pieces, so it is judged within a pixel of that surface. */
enum { SW_S = 49 };
typedef struct sweep_part_t {
    int    element;
    double a[SW_S][3], b[SW_S][3];   /* the profile's segment at each sample, view space */
    double r[SW_S];                  /* and its radius */
    double ctr[3], bound;            /* a ball around every segment of the part, radius included */
} sweep_part_t;
typedef struct sweep_t { sweep_part_t* part; int count; } sweep_t;

static double pt_seg_dist(const double p[3], const double a[3], const double b[3]) {
    double ab[3] = { b[0] - a[0], b[1] - a[1], b[2] - a[2] }, ap[3] = { p[0] - a[0], p[1] - a[1], p[2] - a[2] };
    double ll = dot3(ab, ab), s = ll > 0 ? dot3(ap, ab) / ll : 0.0;
    s = s < 0 ? 0 : s > 1 ? 1 : s;
    double d[3] = { ap[0] - ab[0] * s, ap[1] - ab[1] * s, ap[2] - ab[2] * s };
    return sqrt(dot3(d, d));
}

/* Distance between the segments p1 q1 and p2 q2 (Ericson 5.1.9) */
static double seg_seg_dist(const double p1[3], const double q1[3], const double p2[3], const double q2[3]) {
    double d1[3], d2[3], r[3];
    for (int i = 0; i < 3; ++i) { d1[i] = q1[i] - p1[i]; d2[i] = q2[i] - p2[i]; r[i] = p1[i] - p2[i]; }
    double a = dot3(d1, d1), e = dot3(d2, d2), f = dot3(d2, r), s, t;
    if (e <= 1e-30) {
        if (a <= 1e-30) { s = t = 0; }
        else { t = 0; s = -dot3(d1, r) / a; s = s < 0 ? 0 : s > 1 ? 1 : s; }
    } else {
        double c = dot3(d1, r);
        if (a <= 1e-30) { s = 0; t = f / e; t = t < 0 ? 0 : t > 1 ? 1 : t; }
        else {
            double b = dot3(d1, d2), den = a * e - b * b;
            s = den > 1e-30 ? (b * f - c * e) / den : 0.0;
            s = s < 0 ? 0 : s > 1 ? 1 : s;
            t = (b * s + f) / e;
            if (t < 0) { t = 0; s = -c / a; s = s < 0 ? 0 : s > 1 ? 1 : s; }
            else if (t > 1) { t = 1; s = (b - c) / a; s = s < 0 ? 0 : s > 1 ? 1 : s; }
        }
    }
    double dd[3];
    for (int i = 0; i < 3; ++i) dd[i] = p1[i] + d1[i] * s - (p2[i] + d2[i] * t);
    return sqrt(dot3(dd, dd));
}

/* The sweep of every visible part of the splines in pos (view space) */
static int sweep_build(sweep_t* sw, const double (*pos)[3], const double (*axis)[3], const float* profile, const uint32_t* index,
                       const bool* visible, int n) {
    sw->part = calloc(n, sizeof(sweep_part_t));
    sw->count = 0;
    for (int s0 = 0; s0 < n;) {
        int s1 = s0;
        while (!(index[s1] & MD_RENDER_SPLINE_LAST)) s1++;
        int m = s1 - s0 + 1;
        /* the points with two mirrored at each end; axes unit, in the sign given */
        double (*P)[3] = malloc((m + 4) * sizeof(*P)), (*Wx)[3] = malloc((m + 4) * sizeof(*Wx));
        for (int k = 0; k < m; ++k) {
            for (int i = 0; i < 3; ++i) { P[k + 2][i] = pos[s0 + k][i]; Wx[k + 2][i] = axis[s0 + k][i]; }
            double l = sqrt(dot3(Wx[k + 2], Wx[k + 2]));
            for (int i = 0; i < 3; ++i) Wx[k + 2][i] = l > 0 ? Wx[k + 2][i] / l : 0.0;
        }
        for (int i = 0; i < 3; ++i) {
            P[1][i] = 2 * P[2][i] - P[3][i];           P[0][i] = 2 * P[1][i] - P[2][i];
            P[m + 2][i] = 2 * P[m + 1][i] - P[m][i];   P[m + 3][i] = 2 * P[m + 2][i] - P[m + 1][i];
            Wx[0][i] = Wx[1][i] = Wx[2][i];            Wx[m + 2][i] = Wx[m + 3][i] = Wx[m + 1][i];
        }
        for (int k = 0; k < m && m > 1; ++k) {
            int e = s0 + k;
            if (!visible[e]) continue;
            sweep_part_t* pt = &sw->part[sw->count++];
            pt->element = e;
            double u0 = k == 0 ? 0.0 : -0.5, u1 = k == m - 1 ? 0.0 : 0.5;
            for (int j = 0; j < SW_S; ++j) {
                double f = (double)j / (SW_S - 1), u = u0 + (u1 - u0) * f;
                int base = u < 0 ? k : k + 1;          /* extended index of the first of the four */
                double x = u < 0 ? u + 1.0 : u, x2 = x * x, x3 = x2 * x, ix = 1 - x;
                double bw[4] = { ix * ix * ix / 6, (3 * x3 - 6 * x2 + 4) / 6, (-3 * x3 + 3 * x2 + 3 * x + 1) / 6, x3 / 6 };
                double dw[4] = { -0.5 * ix * ix, 1.5 * x2 - 2 * x, -1.5 * x2 + x + 0.5, 0.5 * x2 };
                double c[3] = {0}, t[3] = {0}, w[3] = {0};
                for (int q = 0; q < 4; ++q) for (int i = 0; i < 3; ++i) {
                    c[i] += P[base + q][i] * bw[q]; t[i] += P[base + q][i] * dw[q]; w[i] += Wx[base + q][i] * bw[q];
                }
                double tt = dot3(t, t), wt = dot3(w, t);
                if (tt > 0) for (int i = 0; i < 3; ++i) w[i] -= t[i] * wt / tt;
                double wl = sqrt(dot3(w, w));
                double a = (double)profile[4 * e] + ((double)profile[4 * e + 1] - (double)profile[4 * e]) * f;
                pt->r[j] = (double)profile[4 * e + 2] + ((double)profile[4 * e + 3] - (double)profile[4 * e + 2]) * f;
                for (int i = 0; i < 3; ++i) {
                    double wi = wl > 1e-12 ? w[i] / wl : 0.0;
                    pt->a[j][i] = c[i] - wi * a;
                    pt->b[j][i] = c[i] + wi * a;
                }
            }
            for (int i = 0; i < 3; ++i) pt->ctr[i] = 0.5 * (pt->a[SW_S / 2][i] + pt->b[SW_S / 2][i]);
            pt->bound = 0;
            for (int j = 0; j < SW_S; ++j) {
                double da[3] = { pt->a[j][0] - pt->ctr[0], pt->a[j][1] - pt->ctr[1], pt->a[j][2] - pt->ctr[2] };
                double db[3] = { pt->b[j][0] - pt->ctr[0], pt->b[j][1] - pt->ctr[1], pt->b[j][2] - pt->ctr[2] };
                pt->bound = fmax(pt->bound, fmax(sqrt(dot3(da, da)), sqrt(dot3(db, db))) + pt->r[j]);
            }
        }
        free(P); free(Wx);
        s0 = s1 + 1;
    }
    return sw->count;
}

/* Distance from p to the sweep; the nearest part's element and how much farther the next is */
static double sweep_sdf(const sweep_t* sw, const double p[3], int* who, double* gap) {
    double best = 1e30, second = 1e30;
    *who = -1;
    for (int k = 0; k < sw->count; ++k) {
        const sweep_part_t* pt = &sw->part[k];
        double dc[3] = { p[0] - pt->ctr[0], p[1] - pt->ctr[1], p[2] - pt->ctr[2] };
        if (sqrt(dot3(dc, dc)) - pt->bound > second) continue;
        double d = 1e30;
        for (int j = 0; j < SW_S; ++j) d = fmin(d, pt_seg_dist(p, pt->a[j], pt->b[j]) - pt->r[j]);
        if (d < best) { second = best; best = d; *who = pt->element; }
        else if (d < second) second = d;
    }
    *gap = second - best;
    return best;
}

/* The sweep's normal at p (on its surface) by part k's nearest point:
   between the samples nearest it the segments are interpolated, and the
   nearest of them found by ternary search, good to ~0.1 degree here */
static void sweep_normal(const sweep_t* sw, int k, const double p[3], double n[3]) {
    const sweep_part_t* pt = &sw->part[k];
    int best = 0;
    double bd = 1e30;
    for (int j = 0; j < SW_S; ++j) {
        double d = pt_seg_dist(p, pt->a[j], pt->b[j]) - pt->r[j];
        if (d < bd) { bd = d; best = j; }
    }
    double lo = best > 0 ? best - 1 : 0, hi = best < SW_S - 1 ? best + 1 : SW_S - 1;
    double sa[3], sb[3], sr;
    #define SEG_AT(x) do { int j0 = (int)floor(x); if (j0 >= SW_S - 1) j0 = SW_S - 2; double f = (x) - j0; \
        for (int i = 0; i < 3; ++i) { sa[i] = pt->a[j0][i] + (pt->a[j0 + 1][i] - pt->a[j0][i]) * f; sb[i] = pt->b[j0][i] + (pt->b[j0 + 1][i] - pt->b[j0][i]) * f; } \
        sr = pt->r[j0] + (pt->r[j0 + 1] - pt->r[j0]) * f; } while (0)
    for (int it = 0; it < 60; ++it) {
        double m1 = lo + (hi - lo) / 3, m2 = hi - (hi - lo) / 3;
        SEG_AT(m1); double d1 = pt_seg_dist(p, sa, sb) - sr;
        SEG_AT(m2); double d2 = pt_seg_dist(p, sa, sb) - sr;
        if (d1 < d2) hi = m2; else lo = m1;
    }
    SEG_AT(0.5 * (lo + hi));
    #undef SEG_AT
    double ab[3] = { sb[0] - sa[0], sb[1] - sa[1], sb[2] - sa[2] }, ap[3] = { p[0] - sa[0], p[1] - sa[1], p[2] - sa[2] };
    double ll = dot3(ab, ab), t = ll > 0 ? dot3(ap, ab) / ll : 0.0;
    t = t < 0 ? 0 : t > 1 ? 1 : t;
    for (int i = 0; i < 3; ++i) n[i] = ap[i] - ab[i] * t;
    double l = sqrt(dot3(n, n));
    for (int i = 0; i < 3; ++i) n[i] /= l;
}

static int cmp_double(const void* a, const void* b) {
    double x = *(const double*)a, y = *(const double*)b;
    return x < y ? -1 : x > y ? 1 : 0;
}

static int sweep_part_of(const sweep_t* sw, int element) {
    for (int k = 0; k < sw->count; ++k) if (sw->part[k].element == element) return k;
    return -1;
}

static float half_bits_to_float(uint32_t h) {
    uint32_t s = (h >> 15) & 1u, e = (h >> 10) & 31u, m = h & 1023u;
    float v = e == 0 ? ldexpf((float)m, -24) : e == 31 ? INFINITY : ldexpf((float)(m | 1024u), (int)e - 25);
    return s ? -v : v;
}

/* A still surface's motion: none, but for the rounding of the two projections of a point (now and a frame before),
   far below any a resolve would act on. On Metal, whose fast math may round them their own ways, 1e-3 px (an M4's:
   3e-7 px). Elsewhere a pixel coordinate's rounding: an RTX 3080's were at most 2.9e-6 px in a 192 px raster (where a
   coordinate's float step is 1.5e-5), and 98 % of its still pixels were not exactly 0. 1e-4 px holds for rasters of
   up to about 2000 px across, as these tests' are */
static bool motion_still(double mx, double my) {
#if MD_GPU_BACKEND_METAL
    return fabs(mx) < 1e-3 && fabs(my) < 1e-3;
#else
    return fabs(mx) < 1e-4 && fabs(my) < 1e-4;
#endif
}

static void oct_decode(uint32_t bits, double n[3]) {
    double x = half_bits_to_float(bits & 0xFFFFu), y = half_bits_to_float(bits >> 16), z = 1.0 - fabs(x) - fabs(y);
    if (z < 0) { double px = (1 - fabs(y)) * (x >= 0 ? 1 : -1), py = (1 - fabs(x)) * (y >= 0 ? 1 : -1); x = px; y = py; }
    double l = sqrt(x * x + y * y + z * z);
    n[0] = x / l; n[1] = y / l; n[2] = z / l;
}

/* How far the ray (t in [0, tmax]) passes outside the sweep: < 0, through it */
static double sweep_ray_clearance(const sweep_t* sw, ray_t r, double tmax) {
    double q[3] = { r.o[0] + r.d[0] * tmax, r.o[1] + r.d[1] * tmax, r.o[2] + r.d[2] * tmax };
    double best = 1e30;
    for (int k = 0; k < sw->count; ++k) {
        const sweep_part_t* pt = &sw->part[k];
        if (pt_seg_dist(pt->ctr, r.o, q) - pt->bound > best) continue;
        for (int j = 0; j < SW_S; ++j) best = fmin(best, seg_seg_dist(r.o, q, pt->a[j], pt->b[j]) - pt->r[j]);
    }
    return best;
}

/* Every pixel of a view of splines against their sweep: empty where the rays
   miss it, its surface where they hit, nothing of it in front, the part
   that is nearest where that is clear */
static void sweep_check_pixels(const cam_t* c, uint32_t W, uint32_t H, const sweep_t* sw, const uint32_t* id, const float* dp,
                               int* bad, int* covered, int* judged_parts, double* worst_surface) {
    *bad = 0; *covered = 0; *judged_parts = 0; *worst_surface = 0;
    for (uint32_t y = 0; y < H; ++y) {
        for (uint32_t x = 0; x < W; ++x) {
            ray_t r = pixel_ray(c, W, H, x + 0.5, y + 0.5);
            uint32_t ix = id[2 * (y * W + x)], iy = id[2 * (y * W + x) + 1];
            double clr = sweep_ray_clearance(sw, r, 100.0);
            /* a pixel's size in world at depth z, from the ray through the scene's middle */
            double px_at15 = 15.0 * 2.0 * c->tan_half / H;
            if (iy == 0) {
                if (clr < -0.75 * px_at15) { (*bad)++; if (*bad < 8) printf("    pixel (%u, %u): empty, the sweep %.3f px inside\n", x, y, -clr / px_at15); }
                continue;
            }
            (*covered)++;
            if (clr > 0.75 * px_at15) { (*bad)++; if (*bad < 8) printf("    pixel (%u, %u): covered, the sweep %.3f px away\n", x, y, clr / px_at15); continue; }
            double zv = -c->n / dp[y * W + x], tp = zv / r.d[2];
            double P[3] = { r.o[0] + r.d[0] * tp, r.o[1] + r.d[1] * tp, r.o[2] + r.d[2] * tp };
            double pxw = -P[2] * 2.0 * c->tan_half / H;
            int who; double gap;
            double sd = sweep_sdf(sw, P, &who, &gap);
            *worst_surface = fmax(*worst_surface, fabs(sd) / pxw);
            if (fabs(sd) > 0.5 * pxw) { (*bad)++; if (*bad < 8) printf("    pixel (%u, %u): %.3f px off the surface\n", x, y, sd / pxw); continue; }
            if (gap > pxw) {
                (*judged_parts)++;
                if (ix != (uint32_t)who) { (*bad)++; if (*bad < 8) printf("    pixel (%u, %u): part %u, expected %d\n", x, y, ix, who); continue; }
            }
            /* nothing of the sweep in front: the ray before P stays outside but for a pixel */
            double tt = 0.0;
            for (int it = 0; it < 400 && tt < tp; ++it) {
                double q[3] = { r.o[0] + r.d[0] * tt, r.o[1] + r.d[1] * tt, r.o[2] + r.d[2] * tt };
                double d = sweep_sdf(sw, q, &who, &gap);
                double qw = -q[2] * 2.0 * c->tan_half / H;
                if (d < -0.5 * qw) { (*bad)++; if (*bad < 8) printf("    pixel (%u, %u): the sweep %.3f px in front\n", x, y, (tp - tt) / qw); break; }
                tt += fmax(fabs(d), 0.25 * qw);
            }
        }
    }
}

/* Splines subsampled at a distance (md_render_debug_spline_stride): the culled
   raster, the visible set and both phases against a reference without occlusion
   or the compute raster, both subsampled, to the bit in ids and depth. Wavy
   ribbons in three layers (the front ones occlude the back ones), each slanted
   in depth so its clusters take different strides along it: the parts where
   they change must meet as in the reference, and culling must find the same
   parts. The subsampling drops parts (the faded count) and draws fewer. */
/* Spline parts small on screen go to the compute raster as their round tubes (spline_tube_radius): a capsule along
   each part's chord. Of a straight tube (no profile) that is the sweep itself, so against the hardware raster's parts
   the same pixels, depths within rounding, the same parts but at their seams, and normals (the resolve's, from the
   tube: none left as the merge's) within a degree */
UTEST(render, spline_tubes_small_in_the_compute_raster) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_render_debug_spline_stride(0.0f);
    const uint32_t W = 160, H = 120;
    cam_t c = { .tan_half = 0.45f, .aspect = (float)W / H, .n = 0.1f };
    enum { CH = 6, PER = 18, N = CH * PER };
    float pos[N * 3];
    uint32_t index[N];
    for (int ch = 0; ch < CH; ++ch) {
        for (int k = 0; k < PER; ++k) {
            const int i = ch * PER + k;
            pos[3 * i + 0] = -5.0f + 0.6f * k;
            pos[3 * i + 1] = -3.0f + 1.1f * ch + 0.05f * k;
            pos[3 * i + 2] = -12.0f - 0.3f * ch + 0.1f * k;
            index[i] = (uint32_t)i | (k == 0 ? MD_RENDER_SPLINE_FIRST : 0u) | (k == PER - 1 ? MD_RENDER_SPLINE_LAST : 0u);
        }
    }
    md_render_batch_t b = {0};
    b.key = 36; b.kind = MD_RENDER_SPLINES; b.count = N; b.points.count = N;
    b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.index = f_buf(&fx, index, sizeof(index));
    b.style.splines.radius = 0.25f;
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &b, 1);
    md_render_view_t hw = md_render_view_create(fx.r, "hardware only");
    md_render_debug_view(hw, MD_RENDER_DEBUG_NO_COMPUTE_RASTER, 0.0f);
    md_render_debug_view(fx.view, 0, 1000.0f);         /* every part small */
    for (int r = 0; r < 2; ++r) {
        f.content[MD_RENDER_CONTENT_GEOMETRY]++;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, hw, &f, NULL));
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        md_gpu_stream_sync(fx.gfx);
    }
    md_render_stats_t st;
    ASSERT_TRUE(md_render_view_stats(fx.view, &st));
    EXPECT_EQ(0u, st.hardware[0] + st.hardware[1]);
    EXPECT_EQ((uint32_t)N, st.compute[0] + st.compute[1]);            /* a part each point, half parts at the ends */
    uint32_t* ia = malloc(W * H * 8); uint32_t* ib = malloc(W * H * 8);
    float* da = malloc(W * H * 4); float* db = malloc(W * H * 4);
    uint32_t* na = malloc(W * H * 4); uint32_t* nb = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).id, ia, W * H * 8) && f_read(&fx, md_render_view_targets(hw).id, ib, W * H * 8) &&
                f_read(&fx, md_render_view_targets(fx.view).depth, da, W * H * 4) && f_read(&fx, md_render_view_targets(hw).depth, db, W * H * 4) &&
                f_read(&fx, md_render_view_targets(fx.view).normal, na, W * H * 4) && f_read(&fx, md_render_view_targets(hw).normal, nb, W * H * 4));
    int covered = 0, edge = 0, depth_off = 0, ties = 0, normal_off = 0;
    double worst_n = 0;
    for (uint32_t i = 0; i < W * H; ++i) {
        const bool ca = da[i] > 0.0f, cb = db[i] > 0.0f;
        covered += cb;
        if (ca != cb) { edge++; continue; }
        if (!cb) continue;
        if (fabsf(da[i] - db[i]) > 1e-4f * db[i]) {
            if (depth_off < 6) printf("    pixel (%u, %u): depth %.9g vs %.9g\n", i % W, i / W, da[i], db[i]);
            depth_off++;
        }
        if (ia[2 * i] != ib[2 * i] || ia[2 * i + 1] != ib[2 * i + 1]) ties++;
        double n0[3], n1[3];
        oct_decode(na[i], n0); oct_decode(nb[i], n1);
        const double cs = dot3(n0, n1), deg = acos(cs > 1 ? 1 : cs < -1 ? -1 : cs) * 180.0 / 3.14159265358979;
        if (deg > worst_n) worst_n = deg;
        normal_off += deg > 1.0;
    }
    printf("    %d px covered: %d at an edge in one only, %d depths off, %d ties, normals at most %.3f degrees apart (%d past 1)\n",
           covered, edge, depth_off, ties, worst_n, normal_off);
    EXPECT_GT(covered, (int)(W * H / 20));
    EXPECT_LT(edge, 1 + covered / 50);
    EXPECT_EQ(0, depth_off);
    EXPECT_LT(ties, 1 + covered / 20);
    EXPECT_LT(normal_off, 1 + covered / 100);
    free(ia); free(ib); free(da); free(db); free(na); free(nb);
    md_render_debug_spline_stride(-1.0f);
    md_render_view_destroy(fx.gfx, hw);
    f_close(&fx);
}

UTEST(render, spline_subsampling_culling_changes_nothing) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 160, H = 120;
    cam_t c = { .tan_half = 0.6f, .aspect = (float)W / H, .n = 0.1f };
    enum { CH = 48, PER = 600, N = CH * PER };
    float* pos = malloc(N * 12);
    float* axis = malloc(N * 16);
    float* profile = malloc(N * 16);
    uint32_t* index = malloc(N * 4);
    for (int ch = 0; ch < CH; ++ch) {
        const int layer = ch % 3;
        const float y0 = -2.6f + 5.2f * (float)(ch / 3) / (CH / 3 - 1);
        const float z0 = -7.0f - 4.0f * layer, z1 = z0 - 10.0f;
        for (int k = 0; k < PER; ++k) {
            const int i = ch * PER + k;
            const float u = (float)k / (PER - 1);
            pos[3 * i + 0] = -6.0f + 12.0f * u;
            pos[3 * i + 1] = y0 + 0.08f * sinf(40.0f * u + ch);
            pos[3 * i + 2] = z0 + (z1 - z0) * u + 0.05f * cosf(55.0f * u);
            axis[4 * i + 0] = 0.0f; axis[4 * i + 1] = 1.0f; axis[4 * i + 2] = 0.0f; axis[4 * i + 3] = 0.0f;
            profile[4 * i + 0] = profile[4 * i + 1] = 0.12f;
            profile[4 * i + 2] = profile[4 * i + 3] = 0.04f;
            index[i] = (uint32_t)i | (k == 0 ? MD_RENDER_SPLINE_FIRST : 0u) | (k == PER - 1 ? MD_RENDER_SPLINE_LAST : 0u);
        }
    }
    md_render_batch_t b = {0};
    b.key = 31; b.kind = MD_RENDER_SPLINES; b.count = N; b.points.count = N;
    b.points.position = f_buf(&fx, pos, N * 12);
    b.index = f_buf(&fx, index, N * 4);
    b.style.splines.axis    = f_buf(&fx, axis, N * 16);
    b.style.splines.profile = f_buf(&fx, profile, N * 16);
    free(pos); free(axis); free(profile); free(index);

    /* Each configuration drawn three times, each waited for, before it is compared: the lists are sized from the
       counts of the rasters before that have come back (lists_poll), and the first ones of a scene this size
       overflow. Two parts of a spline meet
       at a seam at the same depth, which the order of the draws (other in a culled view) gives to either: ids
       there may differ at equal depths, depths nowhere. */
    md_render_view_t ref = md_render_view_create(fx.r, "reference, subsampled");
    md_render_debug_view(ref, MD_RENDER_DEBUG_NO_OCCLUSION | MD_RENDER_DEBUG_NO_COMPUTE_RASTER, 0.0f);
    md_render_debug_view(fx.view, MD_RENDER_DEBUG_NO_SPLINE_TUBES, 0.0f);     /* the sweep's parts, small on screen as they are */
    md_render_frame_t fr = frame_of(W, H, make_camera(&c), &b, 1);
    md_render_frame_t f  = frame_of(W, H, make_camera(&c), &b, 1);
    md_render_camera_t moved = make_camera(&c);
    moved.view[12] = 1.5f;
    moved.view[14] = 3.0f;
    /* without the subsampling and with it */
    const float strides[2] = { 0.0f, 4.0f };
    for (int si = 0; si < 2; ++si) {
        md_render_debug_spline_stride(strides[si]);
        for (int cam = 0; cam < 2; ++cam) {
            f.camera = fr.camera = cam ? moved : make_camera(&c);
            for (int r = 0; r < 3; ++r) {
                fr.content[MD_RENDER_CONTENT_GEOMETRY]++;
                f.content[MD_RENDER_CONTENT_GEOMETRY]++;
                ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));
                ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
                md_gpu_stream_sync(fx.gfx);         /* its counts back before the next sizes its lists */
            }
            uint32_t* ia = malloc(W * H * 8); uint32_t* ib = malloc(W * H * 8);
            float* da = malloc(W * H * 4); float* db = malloc(W * H * 4);
            ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).id, ia, W * H * 8) && f_read(&fx, md_render_view_targets(ref).id, ib, W * H * 8) &&
                        f_read(&fx, md_render_view_targets(fx.view).depth, da, W * H * 4) && f_read(&fx, md_render_view_targets(ref).depth, db, W * H * 4));
            int bad = 0, ties = 0, covered = 0;
            for (uint32_t i = 0; i < W * H; ++i) {
                covered += ib[2 * i + 1] != 0u;
                if (da[i] != db[i]) {
                    if (bad < 6) printf("    pixel (%u, %u): id %u depth %.9g  vs reference %u depth %.9g\n", i % W, i / W, ia[2 * i], da[i], ib[2 * i], db[i]);
                    bad++;
                } else if (ia[2 * i] != ib[2 * i] || ia[2 * i + 1] != ib[2 * i + 1]) ties++;
            }
            free(ia); free(ib); free(da); free(db);
            md_render_stats_t st;
            ASSERT_TRUE(md_render_view_stats(fx.view, &st));
            printf("    stride %.0f px, camera %d: %u parts, dropped by the subsampling %u, drawn %u + %u, outside %u; %d px covered, %d ties\n",
                   strides[si], cam, (uint32_t)N, st.faded, st.hardware[0], st.hardware[1], st.outside, covered, ties);
            EXPECT_EQ(0, bad);
            EXPECT_EQ(0u, (uint32_t)st.dropped);
            EXPECT_GT(covered, (int)(W * H / 4));
            EXPECT_LT(ties, 1 + covered / 200);
            if (strides[si] > 0.0f) EXPECT_GT(st.faded, (uint32_t)(N / 4));     /* most dropped: their clusters' strides above 1 */
        }
    }
    md_render_debug_spline_stride(-1.0f);           /* the default again */
    md_render_view_destroy(fx.gfx, ref);
    f_close(&fx);
}

/* Subsampled splines change stride without a step (spl_ctl_pos's blend): a
   camera held, the subsampling's threshold swept from 1 to 16 px in steps of
   1%, every cluster's level rising through its strides. Each step's pixels
   that change, of depth or coverage, with the blend and without (raster probe
   16): without, a step where a cluster's stride changes moves its curve at
   once; with, the curve moves a little at each step. (40 ribbons of 64
   points about 2 px apart, 7700 px covered: at most 449 px changed a step
   without the blend, mean 53; with it at most 81, mean 23.) */
UTEST(render, spline_subsampling_blends) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 200, H = 150;
    cam_t c = { .tan_half = 0.6f, .aspect = (float)W / H, .n = 0.1f };
    enum { CH = 40, PER = 64, N = CH * PER };      /* points about 2 px apart: the sweep takes each cluster through strides 1 to 8 */
    float* pos = malloc(N * 12);
    float* axis = malloc(N * 16);
    float* profile = malloc(N * 16);
    uint32_t* index = malloc(N * 4);
    for (int ch = 0; ch < CH; ++ch) {
        for (int k = 0; k < PER; ++k) {
            const int i = ch * PER + k;
            const float u = (float)k / (PER - 1);
            pos[3 * i + 0] = -5.0f + 10.0f * u;
            pos[3 * i + 1] = -4.0f + 0.2f * ch + 0.08f * sinf(30.0f * u + ch);
            pos[3 * i + 2] = -10.0f - 0.04f * ch + 0.1f * cosf(23.0f * u);
            axis[4 * i + 0] = 0.0f; axis[4 * i + 1] = 1.0f; axis[4 * i + 2] = 0.0f; axis[4 * i + 3] = 0.0f;
            /* runs of 5 wide (a helix's ribbon) and 5 narrow (a coil's tube): the profile steps */
            profile[4 * i + 0] = profile[4 * i + 1] = (k / 5) % 2 ? 0.09f : 0.02f;
            profile[4 * i + 2] = profile[4 * i + 3] = 0.02f;
            index[i] = (uint32_t)i | (k == 0 ? MD_RENDER_SPLINE_FIRST : 0u) | (k == PER - 1 ? MD_RENDER_SPLINE_LAST : 0u);
        }
    }
    md_render_batch_t b = {0};
    b.key = 33; b.kind = MD_RENDER_SPLINES; b.count = N; b.points.count = N;
    b.points.position = f_buf(&fx, pos, N * 12);
    b.index = f_buf(&fx, index, N * 4);
    b.style.splines.axis    = f_buf(&fx, axis, N * 16);
    b.style.splines.profile = f_buf(&fx, profile, N * 16);
    free(pos); free(axis); free(profile); free(index);
    md_render_debug_view(fx.view, MD_RENDER_DEBUG_NO_SPLINE_TUBES, 0.0f);     /* the sweep's parts at every stride */
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &b, 1);
    float* d0 = malloc(W * H * 4);
    float* d1 = malloc(W * H * 4);
    int worst[2] = {0, 0};
    double mean[2] = {0, 0};
    const int steps = 280;                          /* 1 to 16 px */
    for (int blend = 0; blend < 2; ++blend) {
        md_render_debug_raster_probe(blend ? 0u : 16u);
        for (int k = 0; k <= steps; ++k) {
            md_render_debug_spline_stride(powf(1.01f, (float)k));
            for (int r = 0; r < 2; ++r) {              /* the second: its lists as the first asked */
                f.content[MD_RENDER_CONTENT_GEOMETRY]++;
                ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
                md_gpu_stream_sync(fx.gfx);
            }
            ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).depth, d1, W * H * 4));
            if (k > 0) {
                int changed = 0;
                for (uint32_t i = 0; i < W * H; ++i) {
                    const bool cov0 = d0[i] > 0.0f, cov1 = d1[i] > 0.0f;
                    if (cov0 != cov1 || (cov0 && fabsf(d0[i] - d1[i]) > 1e-3f * d0[i])) changed++;
                }
                if (changed > worst[blend]) worst[blend] = changed;
                mean[blend] += changed;
            }
            float* t = d0; d0 = d1; d1 = t;
        }
        mean[blend] /= steps;
    }
    md_render_debug_raster_probe(0u);
    md_render_debug_spline_stride(-1.0f);
    free(d0); free(d1);
    printf("    pixels changed a step of 1%% (of %u): without the blend at most %d (mean %.1f), with it at most %d (mean %.1f)\n",
           W * H, worst[0], mean[0], worst[1], mean[1]);
    EXPECT_GT(worst[0], 0);
    EXPECT_LT(worst[1] * 3, worst[0]);              /* the blend: no step where a stride changes */
    f_close(&fx);
}

/* Spline parts past the records' list (at its most: here md_render_debug_list_ceiling's 640 KB, about 2000 of
   them) are drawn without records (Lists.hw2x, their parts made again in their fragments), not lost: nothing
   dropped, and the picture the reference's, where the lists hold every record. 28 800 parts, wavy ribbons in
   three layers, unsubsampled. Without records nor sections a part's depths may differ from the reference's in
   their last bits; ids at a seam's ties. */
UTEST(render, spline_parts_past_the_records_drawn) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 160, H = 120;
    cam_t c = { .tan_half = 0.6f, .aspect = (float)W / H, .n = 0.1f };
    enum { CH = 48, PER = 600, N = CH * PER };
    float* pos = malloc(N * 12);
    float* axis = malloc(N * 16);
    float* profile = malloc(N * 16);
    uint32_t* index = malloc(N * 4);
    for (int ch = 0; ch < CH; ++ch) {
        const int layer = ch % 3;
        const float y0 = -2.6f + 5.2f * (float)(ch / 3) / (CH / 3 - 1);
        const float z0 = -7.0f - 4.0f * layer, z1 = z0 - 10.0f;
        for (int k = 0; k < PER; ++k) {
            const int i = ch * PER + k;
            const float u = (float)k / (PER - 1);
            pos[3 * i + 0] = -6.0f + 12.0f * u;
            pos[3 * i + 1] = y0 + 0.08f * sinf(40.0f * u + ch);
            pos[3 * i + 2] = z0 + (z1 - z0) * u + 0.05f * cosf(55.0f * u);
            axis[4 * i + 0] = 0.0f; axis[4 * i + 1] = 1.0f; axis[4 * i + 2] = 0.0f; axis[4 * i + 3] = 0.0f;
            profile[4 * i + 0] = profile[4 * i + 1] = 0.12f;
            profile[4 * i + 2] = profile[4 * i + 3] = 0.04f;
            index[i] = (uint32_t)i | (k == 0 ? MD_RENDER_SPLINE_FIRST : 0u) | (k == PER - 1 ? MD_RENDER_SPLINE_LAST : 0u);
        }
    }
    md_render_batch_t b = {0};
    b.key = 35; b.kind = MD_RENDER_SPLINES; b.count = N; b.points.count = N;
    b.points.position = f_buf(&fx, pos, N * 12);
    b.index = f_buf(&fx, index, N * 4);
    b.style.splines.axis    = f_buf(&fx, axis, N * 16);
    b.style.splines.profile = f_buf(&fx, profile, N * 16);
    free(pos); free(axis); free(profile); free(index);
    md_render_debug_spline_stride(0.0f);
    md_render_view_t ref = md_render_view_create(fx.r, "reference, every record");
    md_render_debug_view(ref, MD_RENDER_DEBUG_NO_SPLINE_TUBES, 0.0f);         /* every part in the hardware raster, small or not */
    md_render_debug_view(fx.view, MD_RENDER_DEBUG_NO_SPLINE_TUBES, 0.0f);
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &b, 1);
    for (int r = 0; r < 3; ++r) {                       /* its counts back: its lists as they ask */
        f.content[MD_RENDER_CONTENT_GEOMETRY]++;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &f, NULL));
        md_gpu_stream_sync(fx.gfx);
    }
    md_render_debug_list_ceiling(640u << 10);           /* the views' lists sized from here on: fx.view's */
    for (int r = 0; r < 3; ++r) {
        f.content[MD_RENDER_CONTENT_GEOMETRY]++;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        md_gpu_stream_sync(fx.gfx);
    }
    md_render_debug_list_ceiling(0u);
    md_render_stats_t st;
    ASSERT_TRUE(md_render_view_stats(fx.view, &st));
    uint32_t* ia = malloc(W * H * 8); uint32_t* ib = malloc(W * H * 8);
    float* da = malloc(W * H * 4); float* db = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).id, ia, W * H * 8) && f_read(&fx, md_render_view_targets(ref).id, ib, W * H * 8) &&
                f_read(&fx, md_render_view_targets(fx.view).depth, da, W * H * 4) && f_read(&fx, md_render_view_targets(ref).depth, db, W * H * 4));
    int bad = 0, ties = 0, covered = 0;
    for (uint32_t i = 0; i < W * H; ++i) {
        const bool ca = da[i] > 0.0f, cb = db[i] > 0.0f;
        covered += cb;
        if (ca != cb || fabsf(da[i] - db[i]) > 1e-5f * db[i]) {
            if (bad < 6) printf("    pixel (%u, %u): id %u depth %.9g  vs reference %u depth %.9g\n", i % W, i / W, ia[2 * i], da[i], ib[2 * i], db[i]);
            bad++;
        } else if (ia[2 * i] != ib[2 * i] || ia[2 * i + 1] != ib[2 * i + 1]) ties++;
    }
    free(ia); free(ib); free(da); free(db);
    printf("    %u parts, %u drawn; dropped %llu; %d px covered, %d differ, %d ties\n", (uint32_t)N, st.hardware[0] + st.hardware[1],
           (unsigned long long)st.dropped, covered, bad, ties);
    EXPECT_GT(st.hardware[0] + st.hardware[1], 20000u);   /* far past the records' 2000 */
    EXPECT_EQ(0u, (uint32_t)st.dropped);
    EXPECT_GT(covered, (int)(W * H / 4));
    EXPECT_EQ(0, bad);
    EXPECT_LT(ties, 1 + covered / 100);
    md_render_debug_spline_stride(-1.0f);
    md_render_view_destroy(fx.gfx, ref);
    f_close(&fx);
}

UTEST(render, spline_curves_match_the_sweep) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 192, H = 144;
    cam_t c = { .tan_half = 0.45f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    /* A: a helix ribbon, axes along the helix axis in alternating length, out of a coil over its first two parts (a tube tapering into
       the ribbon); B: a twisting strand with an arrow (a step up, then down
       to 0, thinner); C: a wavy tube, thicker along it, one part hidden */
    enum { NA = 11, NB = 8, NC = 9, N = NA + NB + NC };
    double local[N][3], laxis[N][3];
    float profile[N * 4];
    #define PROFILE(e, a0, a1, r0, r1) (profile[4 * (e)] = (float)(a0), profile[4 * (e) + 1] = (float)(a1), \
                                        profile[4 * (e) + 2] = (float)(r0), profile[4 * (e) + 3] = (float)(r1))
    for (int k = 0; k < NA; ++k) {
        double ph = k * 100.0 * 3.14159265358979 / 180;
        local[k][0] = -5.0 + k * 1.0; local[k][1] = 2.6 + 2.0 * cos(ph); local[k][2] = 2.0 * sin(ph);
        double l = (k % 2) ? 0.5 : 1.5;
        laxis[k][0] = l; laxis[k][1] = 0; laxis[k][2] = 0;
        PROFILE(k, 0.7, 0.7, 0.18, 0.18);
    }
    PROFILE(0, 0.0, 0.35, 0.3, 0.24);
    PROFILE(1, 0.35, 0.7, 0.24, 0.18);
    for (int k = 0; k < NB; ++k) {
        int e = NA + k;
        double th = k * 15.0 * 3.14159265358979 / 180, l = 1.0 + k % 3;
        local[e][0] = -5.0 + k * 1.4; local[e][1] = -1.4 + ((k % 2) ? 0.35 : -0.35); local[e][2] = 0.3 * sin((double)k);
        laxis[e][0] = 0; laxis[e][1] = sin(th) * l; laxis[e][2] = cos(th) * l;
        PROFILE(e, 0.8, 0.8, 0.18, 0.18);
    }
    PROFILE(NA + NB - 2, 1.3, 0.65, 0.24, 0.2);                 /* the arrow */
    PROFILE(NA + NB - 1, 0.65, 0.0, 0.2, 0.16);
    for (int k = 0; k < NC; ++k) {
        int e = NA + NB + k;
        local[e][0] = -5.0 + k * 1.25; local[e][1] = -4.3 + 0.8 * sin(1.3 * k); local[e][2] = 1.0 * cos(0.9 * k);
        laxis[e][0] = laxis[e][1] = laxis[e][2] = 0;
        double x0 = k == 0 ? 0.0 : k - 0.5, x1 = k == NC - 1 ? k : k + 0.5;
        PROFILE(e, 0.0, 0.0, 0.1 + 0.2 * x0 / (NC - 1), 0.1 + 0.2 * x1 / (NC - 1));
    }
    #undef PROFILE
    const double ax = 35 * 3.14159265358979 / 180, ay = -20 * 3.14159265358979 / 180;
    const double Rx[3][3] = { { 1, 0, 0 }, { 0, cos(ax), -sin(ax) }, { 0, sin(ax), cos(ax) } };
    const double Ry[3][3] = { { cos(ay), 0, sin(ay) }, { 0, 1, 0 }, { -sin(ay), 0, cos(ay) } };
    const double tr[3] = { 0.3, 0.2, -15.0 };
    double R[3][3];
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { R[i][j] = 0; for (int k = 0; k < 3; ++k) R[i][j] += Ry[i][k] * Rx[k][j]; }
    float pos[N * 3], axis[N * 4];
    double vpos[N][3], vaxis[N][3];
    uint32_t index[N];
    bool visible[N];
    for (int k = 0; k < N; ++k) {
        for (int i = 0; i < 3; ++i) {
            pos[3 * k + i] = (float)(R[i][0] * local[k][0] + R[i][1] * local[k][1] + R[i][2] * local[k][2] + tr[i]);
            axis[4 * k + i] = (float)(R[i][0] * laxis[k][0] + R[i][1] * laxis[k][1] + R[i][2] * laxis[k][2]);
            vpos[k][i] = pos[3 * k + i];
            vaxis[k][i] = axis[4 * k + i];
        }
        axis[4 * k + 3] = 0;
        index[k] = (uint32_t)k;
        visible[k] = true;
    }
    index[0] |= MD_RENDER_SPLINE_FIRST;       index[NA - 1] |= MD_RENDER_SPLINE_LAST;
    index[NA] |= MD_RENDER_SPLINE_FIRST;      index[NA + NB - 1] |= MD_RENDER_SPLINE_LAST;
    index[NA + NB] |= MD_RENDER_SPLINE_FIRST; index[N - 1] |= MD_RENDER_SPLINE_LAST;
    const int hidden = NA + NB + 4;
    visible[hidden] = false;
    uint32_t vis = ~(1u << hidden);

    md_render_batch_t b = {0};
    b.key = 5; b.kind = MD_RENDER_SPLINES; b.count = N; b.points.count = N;
    b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.points.visible[0].data = f_buf(&fx, &vis, 4);
    b.index = f_buf(&fx, index, sizeof(index));
    b.style.splines.axis    = f_buf(&fx, axis, sizeof(axis));
    b.style.splines.profile = f_buf(&fx, profile, sizeof(profile));
    md_render_frame_t f = frame_of(W, H, cam, &b, 1);
    md_render_debug_view(fx.view, MD_RENDER_DEBUG_NO_COMPUTE_RASTER, 0.0f);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));

    sweep_t sw;
    sweep_build(&sw, (const double (*)[3])vpos, (const double (*)[3])vaxis, profile, index, visible, N);
    md_render_targets_t tg = md_render_view_targets(fx.view);
    uint32_t* id = malloc(W * H * 8);
    float*    dp = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, tg.id, id, W * H * 8) && f_read(&fx, tg.depth, dp, W * H * 4));
    int bad = 0, covered = 0, judged_parts = 0;
    double worst_surface = 0;    /* in pixels */
    sweep_check_pixels(&c, W, H, &sw, id, dp, &bad, &covered, &judged_parts, &worst_surface);
    printf("    %d pixels covered, %d with a clear part; the farthest %.3f px from the sweep\n", covered, judged_parts, worst_surface);

    /* Normals against the sweep's, where the part is clear: smooth across
       the faces' edges into the rims, and along the pieces. The faces were
       once built on the centre's normal and met twisting rims at a crease
       (13 degrees on this helix, a groove under SSAO): its pixels stand
       out at the top of this distribution. */
    {
        uint32_t* nb = malloc(W * H * 4);
        ASSERT_TRUE(f_read(&fx, tg.normal, nb, W * H * 4));
        double* errs = malloc(W * H * sizeof(double));
        int ne = 0;
        for (uint32_t y = 0; y < H; ++y) {
            for (uint32_t x = 0; x < W; ++x) {
                uint32_t i = y * W + x;
                if (id[2 * i + 1] == 0) continue;
                ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
                double zv = -c.n / dp[i], tp = zv / r.d[2];
                double P[3] = { r.o[0] + r.d[0] * tp, r.o[1] + r.d[1] * tp, r.o[2] + r.d[2] * tp };
                double pxw = -P[2] * 2.0 * c.tan_half / H;
                int who; double gap;
                sweep_sdf(&sw, P, &who, &gap);
                if (gap < 2.0 * pxw || who != (int)id[2 * i]) continue;
                double nr[3], ng[3];
                sweep_normal(&sw, sweep_part_of(&sw, who), P, nr);
                if (fabs(dot3(nr, r.d)) < 0.3) continue;   /* grazing: the depth's rounding moves P around a thin rim */
                oct_decode(nb[i], ng);
                double cs = dot3(nr, ng);
                errs[ne++] = acos(cs > 1 ? 1 : cs < -1 ? -1 : cs) * 180.0 / 3.14159265358979;
            }
        }
        qsort(errs, (size_t)ne, sizeof(double), cmp_double);
        double p50 = ne ? errs[ne / 2] : 0, p99 = ne ? errs[(ne * 99) / 100] : 0, pmax = ne ? errs[ne - 1] : 0;
        printf("    normals against the sweep's, %d pixels: median %.2f, 99th %.2f, largest %.2f degrees\n", ne, p50, p99, pmax);
        EXPECT_GT(ne, judged_parts / 2);
        /* The rest is the pieces' sag over a thin rim's radius, near where
           it meets the face (the face's normal is the curve's, the rim's
           point is the piece's); it shrinks as the view comes closer. The
           faces on the centre's normal: median 4.8, 99th 30 degrees. */
        EXPECT_LT(p50, 1.0);
        EXPECT_LT(p99, 6.0);
        free(errs); free(nb);
    }
    EXPECT_EQ(0, bad);
    EXPECT_GT(covered, (int)(W * H / 8));
    EXPECT_GT(judged_parts, covered / 2);

    /* the compute raster asked for, its round tubes left out: spline parts stay with the hardware raster, the same ids
       and depths to the bit */
    md_render_view_t cr = md_render_view_create(fx.r, "compute raster");
    md_render_frame_t fc = f;
    md_render_debug_view(cr, MD_RENDER_DEBUG_NO_SPLINE_TUBES, 1000.0f);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, cr, &fc, NULL));
    md_gpu_stream_sync(fx.gfx);
    md_render_stats_t st;
    ASSERT_TRUE(md_render_view_stats(cr, &st));
    EXPECT_EQ(0u, st.compute[0] + st.compute[1]);
    EXPECT_GT(st.hardware[0] + st.hardware[1], (uint32_t)(N / 2));
    int cov2 = 0;
    EXPECT_EQ(0, compare_views(&fx, cr, fx.view, W, H, &cov2));
    md_render_view_destroy(fx.gfx, cr);

    /* picks at each part's control point: what the raster drew there */
    int picks = 0;
    for (int e = 0; e < N; ++e) {
        double* q = vpos[e];
        int32_t qx = (int32_t)((q[0] / -q[2] / (c.tan_half * c.aspect) * 0.5 + 0.5) * W);
        int32_t qy = (int32_t)((0.5 - q[1] / -q[2] / c.tan_half * 0.5) * H);
        if (qx < 0 || qy < 0 || qx >= (int32_t)W || qy >= (int32_t)H) continue;
        uint32_t i = (uint32_t)qy * W + (uint32_t)qx;
        md_render_pick_t pk;
        ASSERT_TRUE(f_pick(&fx, (uint32_t)qx, (uint32_t)qy, &pk));
        if (id[2 * i + 1] == 0) { EXPECT_EQ(0u, (unsigned)pk.key); continue; }
        picks++;
        EXPECT_EQ(5u, (unsigned)pk.key);
        EXPECT_EQ(id[2 * i], pk.element);
        EXPECT_EQ(pk.element & 0x3FFFFFFFu, pk.attr);
        ray_t r = pixel_ray(&c, W, H, qx + 0.5, qy + 0.5);
        double zv = -c.n / dp[i], tp = zv / r.d[2];
        for (int k = 0; k < 3; ++k) EXPECT_NEAR(r.o[k] + r.d[k] * tp, pk.position[k], 1e-4 * 15.0);
    }
    EXPECT_GT(picks, N / 2);

    /* Through its control points: each moved first, as md_render does
       (c = (8 q - q- - q+) / 6, the ends staying), and the sweep of those */
    {
        double tpos[N][3], before = 0, after = 0;
        for (int k = 0; k < N; ++k) {
            bool end = (index[k] & (MD_RENDER_SPLINE_FIRST | MD_RENDER_SPLINE_LAST)) != 0;
            for (int i = 0; i < 3; ++i) tpos[k][i] = end ? vpos[k][i] : (8.0 * vpos[k][i] - vpos[k - 1][i] - vpos[k + 1][i]) / 6.0;
        }
        for (int k = 1; k < NA - 1; ++k) {       /* the helix: how far its knots are from its points */
            double d0[3], d1[3];
            for (int i = 0; i < 3; ++i) {
                d0[i] = (vpos[k - 1][i] + 4.0 * vpos[k][i] + vpos[k + 1][i]) / 6.0 - vpos[k][i];
                d1[i] = (tpos[k - 1][i] + 4.0 * tpos[k][i] + tpos[k + 1][i]) / 6.0 - vpos[k][i];
            }
            before = fmax(before, sqrt(dot3(d0, d0)));
            after  = fmax(after, sqrt(dot3(d1, d1)));
        }
        printf("    through: the helix's knots off its points by %.3f A at most, %.3f near them\n", after, before);
        EXPECT_LT(after, 0.45 * before);
        b.style.splines.through = true;
        f.content[MD_RENDER_CONTENT_GEOMETRY]++;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        sweep_t tsw;
        sweep_build(&tsw, (const double (*)[3])tpos, (const double (*)[3])vaxis, profile, index, visible, N);
        uint32_t* tid = malloc(W * H * 8);
        float*    tdp = malloc(W * H * 4);
        ASSERT_TRUE(f_read(&fx, tg.id, tid, W * H * 8) && f_read(&fx, tg.depth, tdp, W * H * 4));
        int tbad = 0, tcov = 0, tjudged = 0;
        double tworst = 0;
        sweep_check_pixels(&c, W, H, &tsw, tid, tdp, &tbad, &tcov, &tjudged, &tworst);
        printf("    through: %d pixels covered, %d with a clear part; the farthest %.3f px from the sweep\n", tcov, tjudged, tworst);
        EXPECT_EQ(0, tbad);
        EXPECT_GT(tcov, covered * 3 / 4);
        EXPECT_GT(tjudged, tcov / 2);
        free(tid); free(tdp); free(tsw.part);
        b.style.splines.through = false;
        f.content[MD_RENDER_CONTENT_GEOMETRY]++;
    }

    /* every other part of the helix selected: its mask where the raster
       shows them, its outline around more (where the turn in front covers
       the turn behind) */
    uint32_t sel = 0x555u & ((1u << NA) - 1u);
    b.points.marks.data = f_marks(&fx, &sel, NULL, 32);
    f.content[MD_RENDER_CONTENT_STATE]++;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    /* against this frame's ids, which the mask is made from: it rasterised
       again (the through pass changed the geometry and back), and where two
       parts meet their surfaces tie, so which one a seam pixel shows follows
       the order they were drawn in, which the cull's appends do not fix (the
       HD 530 showed part 7 where the first frame had its neighbour) */
    ASSERT_TRUE(f_read(&fx, tg.id, id, W * H * 8));
    uint32_t* m = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, tg.mask, m, W * H * 4));
    int mbad = 0, mvis = 0, many = 0;
    for (uint32_t i = 0; i < W * H; ++i) {
        bool helix = id[2 * i + 1] != 0 && id[2 * i] < NA && (id[2 * i] % 2) == 0;
        bool vis = (m[i] & 0xFFu) != 0, any = (m[i] & 0xFF00u) != 0;
        mvis += vis; many += any;
        if (vis != helix || (vis && !any) || (m[i] & 0xFFFF0000u)) {
            if (mbad < 6) printf("    pixel (%u, %u): mask %08x, part %u\n", i % W, i / W, m[i], id[2 * i]);
            mbad++;
        }
    }
    EXPECT_EQ(0, mbad);
    EXPECT_GT(mvis, 500);
    EXPECT_GT(many, mvis + 50);
    printf("    the selected parts: %d pixels in view, %d in all\n", mvis, many);
    free(m);

    /* shrunk across a fade band through the scene: thinner, the rasters
       still agree to the bit; past the band, nothing */
    b.points.marks.data = 0;
    b.fade.mode = MD_RENDER_FADE_SHRINK;
    b.fade.out[0] = 14.0f; b.fade.out[1] = 8.0f;     /* px per unit: depth 11.4 to 20 */
    f.content[MD_RENDER_CONTENT_GEOMETRY]++;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    cr = md_render_view_create(fx.r, "compute raster");
    md_render_debug_view(cr, MD_RENDER_DEBUG_NO_SPLINE_TUBES, 1000.0f);     /* (its round tubes left out, as above) */
    ASSERT_TRUE(md_render_view_draw(fx.gfx, cr, &fc, NULL));
    md_gpu_stream_sync(fx.gfx);
    int cov3 = 0;
    EXPECT_EQ(0, compare_views(&fx, cr, fx.view, W, H, &cov3));
    EXPECT_GT(cov3, covered / 4);
    EXPECT_LT(cov3, covered * 3 / 4);
    b.fade.out[0] = 40.0f; b.fade.out[1] = 30.0f;    /* depth 4 to 5.3: the scene is past it */
    f.content[MD_RENDER_CONTENT_GEOMETRY]++;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_gpu_stream_sync(fx.gfx);
    ASSERT_TRUE(md_render_view_stats(fx.view, &st));
    EXPECT_EQ((uint32_t)(N - 1), st.faded);
    ASSERT_TRUE(f_read(&fx, tg.id, id, W * H * 8));
    int left = 0;
    for (uint32_t i = 0; i < W * H; ++i) left += id[2 * i + 1] != 0;
    EXPECT_EQ(0, left);
    printf("    shrunk: %d pixels; past the band: %d\n", cov3, left);
    md_render_view_destroy(fx.gfx, cr);

    /* with spheres in the same frame: the main kernels and the spline twins
       each take theirs, nothing twice, nothing lost. Every pixel as the
       nearer of the two drawn alone: depth, id, colour and normal. */
    b.fade.mode = 0;
    enum { NS = 24 };
    float spos[NS * 3];
    for (int k = 0; k < NS; ++k) {
        /* by control points, in front and behind; each its own (k * 7, the
           first take, put k and k + 12 in one place: N is 28, and which of
           two equal depths wins is the draw order's, no two views' alike) */
        int e = (k * 5) % N;
        for (int i = 0; i < 3; ++i) spos[3 * k + i] = pos[3 * e + i];
        spos[3 * k + 0] += 0.3f * (float)((k % 3) - 1);
        spos[3 * k + 2] += (k % 2) ? 0.6f : -0.6f;
    }
    md_render_batch_t bs = {0};
    bs.key = 6; bs.kind = MD_RENDER_SPHERES; bs.count = NS; bs.points.count = NS;
    bs.points.position = f_buf(&fx, spos, sizeof(spos));
    bs.style.spheres.radius_add = 0.45f;
    bs.color.mode = MD_RENDER_COLOR_UNIFORM;
    bs.color.uniform = 0xFF30C030u;
    md_render_batch_t both[2] = { bs, b };
    md_render_view_t vs = md_render_view_create(fx.r, "spheres"), vp = md_render_view_create(fx.r, "splines"), vb = md_render_view_create(fx.r, "both");
    md_render_frame_t fs = frame_of(W, H, cam, &bs, 1), fp = frame_of(W, H, cam, &b, 1), fbo = frame_of(W, H, cam, both, 2);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, vs, &fs, NULL));
    ASSERT_TRUE(md_render_view_draw(fx.gfx, vp, &fp, NULL));
    ASSERT_TRUE(md_render_view_draw(fx.gfx, vb, &fbo, NULL));
    md_gpu_stream_sync(fx.gfx);
    md_render_view_t views[3] = { vs, vp, vb };
    uint32_t* ids[3]; float* dps[3]; uint32_t* cols[3]; uint32_t* nrms[3];
    for (int k = 0; k < 3; ++k) {
        md_render_targets_t t = md_render_view_targets(views[k]);
        ids[k] = malloc(W * H * 8); dps[k] = malloc(W * H * 4); cols[k] = malloc(W * H * 4); nrms[k] = malloc(W * H * 4);
        ASSERT_TRUE(f_read(&fx, t.id, ids[k], W * H * 8) && f_read(&fx, t.depth, dps[k], W * H * 4) &&
                    f_read(&fx, t.color, cols[k], W * H * 4) && f_read(&fx, t.normal, nrms[k], W * H * 4));
    }
    int mixed_bad = 0, from[2] = { 0, 0 };
    for (uint32_t i = 0; i < W * H; ++i) {
        bool hs = ids[0][2 * i + 1] != 0, hp = ids[1][2 * i + 1] != 0;
        if (!hs && !hp) { if (ids[2][2 * i + 1] != 0) mixed_bad++; continue; }
        int w = !hp || (hs && dps[0][i] >= dps[1][i]) ? 0 : 1;      /* reverse Z: the larger is nearer */
        from[w]++;
        uint32_t ey = (ids[w][2 * i + 1] & 0xFFFFFu) | ((uint32_t)(w + 1) << 20);   /* slot 0 alone, slot w in both */
        if (ids[2][2 * i] != ids[w][2 * i] || ids[2][2 * i + 1] != ey || dps[2][i] != dps[w][i] ||
            cols[2][i] != cols[w][i] || nrms[2][i] != nrms[w][i]) {
            if (mixed_bad < 6) printf("    pixel (%u, %u): both %u/%x, alone (%s) %u/%x\n", i % W, i / W, ids[2][2 * i], ids[2][2 * i + 1],
                                      w ? "splines" : "spheres", ids[w][2 * i], ids[w][2 * i + 1]);
            mixed_bad++;
        }
    }
    EXPECT_EQ(0, mixed_bad);
    EXPECT_GT(from[0], 200);
    EXPECT_GT(from[1], 1000);
    printf("    with spheres: %d pixels theirs, %d the splines'\n", from[0], from[1]);
    for (int k = 0; k < 3; ++k) { free(ids[k]); free(dps[k]); free(cols[k]); free(nrms[k]); md_render_view_destroy(fx.gfx, views[k]); }

    /* every spline pixel coloured, by the heavy resolve over the tiles the
       main one listed: a target of whole tiles, and one whose last row and
       column of tiles are partial */
    {
        md_render_batch_t bc = b;
        bc.color.mode    = MD_RENDER_COLOR_UNIFORM;
        bc.color.uniform = 0xFF4080C0u;
        md_render_batch_t both_c[2] = { bs, bc };
        const uint32_t sz[2][2] = { { W, H }, { W - 3, H - 5 } };
        for (int k = 0; k < 2; ++k) {
            const uint32_t w = sz[k][0], h = sz[k][1];
            md_render_view_t vc = md_render_view_create(fx.r, "colours");
            md_render_frame_t fc2 = frame_of(w, h, cam, both_c, 2);
            ASSERT_TRUE(md_render_view_draw(fx.gfx, vc, &fc2, NULL));
            md_gpu_stream_sync(fx.gfx);
            uint32_t* idc = malloc((size_t)w * h * 8);
            uint32_t* cc  = malloc((size_t)w * h * 4);
            md_render_targets_t t = md_render_view_targets(vc);
            ASSERT_TRUE(f_read(&fx, t.id, idc, (size_t)w * h * 8) && f_read(&fx, t.color, cc, (size_t)w * h * 4));
            int spl = 0, sph = 0, wrong = 0;
            for (uint32_t i = 0; i < w * h; ++i) {
                uint32_t slot = idc[2 * i + 1] >> 20;
                if (slot == 0) continue;
                uint32_t want = slot == 2 ? 0xFF4080C0u : 0xFF30C030u;
                if (slot == 2) spl++; else sph++;
                if (!near_rgba(cc[i], want)) {
                    if (wrong < 4) printf("    %ux%u, pixel (%u, %u) of %s: colour %08x\n", w, h, i % w, i / w, slot == 2 ? "the splines" : "a sphere", cc[i]);
                    wrong++;
                }
            }
            EXPECT_EQ(0, wrong);
            EXPECT_GT(spl, 1000);
            EXPECT_GT(sph, 200);
            printf("    %ux%u: %d spline pixels and %d sphere pixels coloured\n", w, h, spl, sph);
            free(idc); free(cc);
            md_render_view_destroy(fx.gfx, vc);
        }
    }
    free(id); free(dp); free(sw.part);
    f_close(&fx);
}

/* ---- Polygons ------------------------------------------------------------------ */

/* A polygon as md_render.h defines it, in double: the corners' centroid,
   Newell's normal, the corners projected onto that plane; rounded by r. On a
   line: its edges alone. */
typedef struct poly_ref_t {
    double q[8][3], c[3], n[3], r, bound;
    double h;                            /* the plate's half thickness: r flat, less a dish */
    int    corners;
    bool   planar;
    uint32_t key, linear;                /* its batch, and its id's element (instance * count + element) */
    uint32_t point[8];                   /* its corners' points: their attributes */
} poly_ref_t;

static void cross3(const double* a, const double* b, double* o) {
    o[0] = a[1] * b[2] - a[2] * b[1]; o[1] = a[2] * b[0] - a[0] * b[2]; o[2] = a[0] * b[1] - a[1] * b[0];
}

static void poly_ref_build(poly_ref_t* p, const double (*q)[3], int n, double r) {
    p->corners = n;
    p->r = r;
    p->h = r;
    for (int i = 0; i < 3; ++i) { p->c[i] = 0; for (int k = 0; k < n; ++k) p->c[i] += q[k][i] / n; }
    double nv[3] = { 0, 0, 0 }, sz = 0;
    for (int k = 0; k < n; ++k) {
        const double* b = q[(k + 1) % n];
        double u[3] = { q[k][0] - p->c[0], q[k][1] - p->c[1], q[k][2] - p->c[2] }, v[3] = { b[0] - p->c[0], b[1] - p->c[1], b[2] - p->c[2] }, x[3];
        cross3(u, v, x);
        for (int i = 0; i < 3; ++i) nv[i] += x[i];
        sz = fmax(sz, sqrt(dot3(u, u)));
    }
    double nl = sqrt(dot3(nv, nv));
    p->planar = nl > 1e-6 * sz * sz;
    for (int i = 0; i < 3; ++i) p->n[i] = p->planar ? nv[i] / nl : 0.0;
    p->bound = 0;
    for (int k = 0; k < n; ++k) {
        double d[3] = { q[k][0] - p->c[0], q[k][1] - p->c[1], q[k][2] - p->c[2] }, h = dot3(d, p->n);
        for (int i = 0; i < 3; ++i) p->q[k][i] = q[k][i] - p->n[i] * h;
        double e[3] = { p->q[k][0] - p->c[0], p->q[k][1] - p->c[1], p->q[k][2] - p->c[2] };
        p->bound = fmax(p->bound, sqrt(dot3(e, e)));
    }
    p->bound += r;
}

/* Whether x, on the plane, is inside the polygon */
static bool poly_ref_inside(const poly_ref_t* p, const double x[3]) {
    if (!p->planar) return false;
    for (int k = 0; k < p->corners; ++k) {
        const double* a = p->q[k]; const double* b = p->q[(k + 1) % p->corners];
        double e[3] = { b[0] - a[0], b[1] - a[1], b[2] - a[2] }, d[3] = { x[0] - a[0], x[1] - a[1], x[2] - a[2] }, s[3];
        cross3(e, d, s);
        if (dot3(s, p->n) < 0) return false;
    }
    return true;
}

/* Distance from x to the flat polygon (not rounded), and its nearest point */
static double poly_ref_dist(const poly_ref_t* p, const double x[3], double cp[3]) {
    double d[3] = { x[0] - p->c[0], x[1] - p->c[1], x[2] - p->c[2] }, h = dot3(d, p->n);
    double xp[3] = { x[0] - p->n[0] * h, x[1] - p->n[1] * h, x[2] - p->n[2] * h };
    if (poly_ref_inside(p, xp)) { memcpy(cp, xp, sizeof(xp)); return fabs(h); }
    double best = 1e30;
    for (int k = 0; k < p->corners; ++k) {
        const double* a = p->q[k]; const double* b = p->q[(k + 1) % p->corners];
        double ab[3] = { b[0] - a[0], b[1] - a[1], b[2] - a[2] }, ax[3] = { x[0] - a[0], x[1] - a[1], x[2] - a[2] };
        double ll = dot3(ab, ab), s = ll > 0 ? dot3(ax, ab) / ll : 0;
        s = s < 0 ? 0 : s > 1 ? 1 : s;
        double q[3] = { a[0] + ab[0] * s, a[1] + ab[1] * s, a[2] + ab[2] * s }, e[3] = { x[0] - q[0], x[1] - q[1], x[2] - q[2] };
        double dd = sqrt(dot3(e, e));
        if (dd < best) { best = dd; memcpy(cp, q, sizeof(q)); }
    }
    return best;
}

/* The signed distance to the polygon's solid. Flat: to the polygon, less
   the radius. A dish (h < r): the nearer of its rims (the capsules of its
   edges) and its plate (the prism of the polygon, h either side), and how
   near those two are (crease; 1e30 when flat) */
static double poly_ref_sdf(const poly_ref_t* p, const double x[3], double* crease) {
    double cp[3];
    if (crease) *crease = 1e30;
    if (p->h >= p->r || !p->planar) return poly_ref_dist(p, x, cp) - p->r;
    double rim = 1e30, edge = 1e30;
    double d[3] = { x[0] - p->c[0], x[1] - p->c[1], x[2] - p->c[2] }, z = dot3(d, p->n);
    double xp[3] = { x[0] - p->n[0] * z, x[1] - p->n[1] * z, x[2] - p->n[2] * z };
    for (int k = 0; k < p->corners; ++k) {
        rim  = fmin(rim, pt_seg_dist(x, p->q[k], p->q[(k + 1) % p->corners]) - p->r);
        edge = fmin(edge, pt_seg_dist(xp, p->q[k], p->q[(k + 1) % p->corners]));
    }
    double wx = poly_ref_inside(p, xp) ? -edge : edge, wy = fabs(z) - p->h;
    double plate = fmin(fmax(wx, wy), 0.0) + sqrt(fmax(wx, 0.0) * fmax(wx, 0.0) + fmax(wy, 0.0) * fmax(wy, 0.0));
    if (crease) *crease = fabs(rim - plate);
    return fmin(rim, plate);
}

/* The signed distance to the nearest polygon, which, and how much farther the next one is */
static double polys_sdf(const poly_ref_t* P, int count, const double x[3], int* who, double* gap) {
    double best = 1e30, second = 1e30;
    *who = -1;
    for (int k = 0; k < count; ++k) {
        double d = poly_ref_sdf(&P[k], x, NULL);
        if (d < best) { second = best; best = d; *who = k; }
        else if (d < second) second = d;
    }
    *gap = second - best;
    return best;
}

/* How far the ray (t in [0, tmax]) passes outside every polygon: < 0, through
   one. A dish: its rims, or how far inside the polygon it crosses the plate's
   middle, at most h (a ray into the plate either crosses that or leaves
   through a rim) */
static double polys_ray_clearance(const poly_ref_t* P, int count, ray_t r, double tmax) {
    double q[3] = { r.o[0] + r.d[0] * tmax, r.o[1] + r.d[1] * tmax, r.o[2] + r.d[2] * tmax }, cp[3];
    double best = 1e30;
    for (int k = 0; k < count; ++k) {
        const poly_ref_t* p = &P[k];
        if (pt_seg_dist(p->c, r.o, q) - p->bound > best) continue;
        /* the segment and the convex polygon: through it, or nearest at an edge or an end */
        double d = fmin(poly_ref_dist(p, r.o, cp), poly_ref_dist(p, q, cp));
        double o[3] = { r.o[0] - p->c[0], r.o[1] - p->c[1], r.o[2] - p->c[2] }, e[3] = { q[0] - p->c[0], q[1] - p->c[1], q[2] - p->c[2] };
        double h0 = dot3(o, p->n), h1 = dot3(e, p->n);
        if (p->planar && p->h < p->r) {
            double rim = 1e30, plate = 1e30;
            for (int j = 0; j < p->corners; ++j) rim = fmin(rim, seg_seg_dist(r.o, q, p->q[j], p->q[(j + 1) % p->corners]) - p->r);
            if ((h0 > 0) != (h1 > 0)) {
                double s = h0 / (h0 - h1), x[3] = { r.o[0] + (q[0] - r.o[0]) * s, r.o[1] + (q[1] - r.o[1]) * s, r.o[2] + (q[2] - r.o[2]) * s };
                double edge = 1e30;
                for (int j = 0; j < p->corners; ++j) edge = fmin(edge, pt_seg_dist(x, p->q[j], p->q[(j + 1) % p->corners]));
                plate = poly_ref_inside(p, x) ? -fmin(edge, p->h) : edge;
            }
            best = fmin(best, fmin(rim, plate));
            continue;
        }
        if (p->planar && (h0 > 0) != (h1 > 0)) {
            double s = h0 / (h0 - h1), x[3] = { r.o[0] + (q[0] - r.o[0]) * s, r.o[1] + (q[1] - r.o[1]) * s, r.o[2] + (q[2] - r.o[2]) * s };
            if (poly_ref_inside(p, x)) d = 0;
        }
        for (int j = 0; j < p->corners && d > 0; ++j) d = fmin(d, seg_seg_dist(r.o, q, p->q[j], p->q[(j + 1) % p->corners]));
        best = fmin(best, d - p->r);
    }
    return best;
}

/* A regular polygon of n corners and circumradius rho about ctr, its plane
   tilted by `tilt` degrees from facing the camera about the axis at `spin`
   degrees in the image, wound either way; corners off the plane by +-bump
   in turn */
static void poly_corners(double (*out)[3], int n, const double ctr[3], double rho, double tilt, double spin, bool reverse, double bump) {
    double tl = tilt * 3.14159265358979 / 180, sp = spin * 3.14159265358979 / 180;
    double ax[3] = { cos(sp), sin(sp), 0 };                  /* the tilt's axis, in the image plane */
    double nz[3] = { 0, 0, 1 }, w[3];
    cross3(nz, ax, w);                                       /* in the image plane, across the axis */
    double u[3], v[3], nn[3];
    for (int i = 0; i < 3; ++i) { u[i] = ax[i]; v[i] = w[i] * cos(tl) + nz[i] * sin(tl); }
    cross3(u, v, nn);
    for (int k = 0; k < n; ++k) {
        int j = reverse ? n - 1 - k : k;
        double th = 2 * 3.14159265358979 * j / n + 0.3;
        double z = (k % 2 ? 1.0 : -1.0) * bump;
        for (int i = 0; i < 3; ++i) out[k][i] = ctr[i] + rho * (cos(th) * u[i] + sin(th) * v[i]) + z * nn[i];
    }
}

/* Every pixel of a view of polygons against their solids: empty where the
   rays miss them, covered where they hit (flat ones: a dish's coverage is
   its surface's), on the surface, nothing in front; where one polygon is
   clearly the nearest its id and its normal */
static void poly_check_pixels(const cam_t* c, uint32_t W, uint32_t H, const poly_ref_t* ref, int nref, const uint32_t keys[4], bool dished,
                              const uint32_t* id, const float* dp, const uint32_t* nb,
                              int* bad, int* covered, int* judged, double* worst, double* errs, int* nerr, int* per_ref) {
    *bad = 0; *covered = 0; *judged = 0; *worst = 0; *nerr = 0;
    for (int k = 0; k < nref; ++k) per_ref[k] = 0;
    for (uint32_t y = 0; y < H; ++y) {
        for (uint32_t x = 0; x < W; ++x) {
            uint32_t i = y * W + x;
            ray_t r = pixel_ray(c, W, H, x + 0.5, y + 0.5);
            uint32_t ix = id[2 * i], iy = id[2 * i + 1];
            double clr = polys_ray_clearance(ref, nref, r, 100.0);
            double px15 = 15.0 * 2.0 * c->tan_half / H;
            if (iy == 0) {
                if (clr < -0.5 * px15) { (*bad)++; if (*bad < 8) printf("    pixel (%u, %u): empty, a polygon %.3f px inside\n", x, y, -clr / px15); }
                continue;
            }
            (*covered)++;
            if (!dished && clr > 0.5 * px15) { (*bad)++; if (*bad < 8) printf("    pixel (%u, %u): covered, the polygons %.3f px away\n", x, y, clr / px15); continue; }
            double zv = -c->n / dp[i], tp = zv / r.d[2];
            double P[3] = { r.o[0] + r.d[0] * tp, r.o[1] + r.d[1] * tp, r.o[2] + r.d[2] * tp };
            double pxw = -P[2] * 2.0 * c->tan_half / H;
            int who; double gap;
            double sd = polys_sdf(ref, nref, P, &who, &gap);
            *worst = fmax(*worst, fabs(sd) / pxw);
            if (fabs(sd) > 0.05 * pxw) { (*bad)++; if (*bad < 8) printf("    pixel (%u, %u): %.3f px off the surface\n", x, y, sd / pxw); continue; }
            if (gap > pxw) {
                (*judged)++;
                per_ref[who]++;
                uint32_t slot = (iy >> 20) - 1u;
                if (slot >= 4 || keys[slot] != ref[who].key || ix != ref[who].linear) {
                    (*bad)++;
                    if (*bad < 8) printf("    pixel (%u, %u): batch slot %u element %u, expected key %u element %u\n", x, y, slot, ix, ref[who].key, ref[who].linear);
                    continue;
                }
                /* the normal: the distance's gradient, away from a dish's crease */
                double nr[3], ng[3], crease;
                poly_ref_sdf(&ref[who], P, &crease);
                for (int k = 0; k < 3; ++k) {
                    double a[3] = { P[0], P[1], P[2] }, b[3] = { P[0], P[1], P[2] };
                    a[k] += 1e-6; b[k] -= 1e-6;
                    nr[k] = (poly_ref_sdf(&ref[who], a, NULL) - poly_ref_sdf(&ref[who], b, NULL)) / 2e-6;
                }
                double nl = sqrt(dot3(nr, nr));
                if (crease > 0.5 * pxw && fabs(dot3(nr, r.d)) > 0.3 * nl) {
                    for (int k = 0; k < 3; ++k) nr[k] /= nl;
                    oct_decode(nb[i], ng);
                    double cs = dot3(nr, ng);
                    errs[(*nerr)++] = acos(cs > 1 ? 1 : cs < -1 ? -1 : cs) * 180.0 / 3.14159265358979;
                }
            }
            /* nothing in front of it */
            double tt = 0.0;
            for (int it = 0; it < 400 && tt < tp; ++it) {
                double qv[3] = { r.o[0] + r.d[0] * tt, r.o[1] + r.d[1] * tt, r.o[2] + r.d[2] * tt };
                double d = polys_sdf(ref, nref, qv, &who, &gap);
                double qw = -qv[2] * 2.0 * c->tan_half / H;
                if (d < -0.05 * qw) { (*bad)++; if (*bad < 8) printf("    pixel (%u, %u): a polygon %.3f px in front\n", x, y, (tp - tt) / qw); break; }
                tt += fmax(fabs(d), 0.05 * qw);
            }
        }
    }
}

UTEST(render, polygons_match_their_solids) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 192, H = 144;
    cam_t c = { .tan_half = 0.45f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);

    /* Hexagons through an index, one bent out of its plane, one edge-on,
       one with a hidden corner; pentagons in order, twice (an instance
       behind, turned and scaled 1.1); two triangles, one on a line; an
       octagon */
    enum { NH = 6, NP = 4, NT = 2, NO = 1 };
    double hc[NH][3] = { { -6.0, 3.4, -15.0 }, { -2.2, 3.6, -14.0 }, { 1.8, 3.4, -15.5 }, { -6.0, 0.2, -14.5 }, { -2.0, 0.0, -15.0 }, { 2.0, 0.2, -14.0 } };
    double htilt[NH] = { 0, 35, 60, 80, 90, 50 }, hspin[NH] = { 0, 0, 90, 30, 0, 120 };
    double pc[NP][3] = { { -6.5, -3.4, -15.0 }, { -3.0, -3.3, -14.5 }, { 0.5, -3.5, -15.5 }, { 4.0, -3.2, -15.0 } };
    double ptilt[NP] = { 20, 70, 0, 45 }, pspin[NP] = { 60, 10, 0, 200 };
    float  hpos[NH * 6 * 3], ppos[NP * 5 * 3], tpos[NT * 3 * 3], opos[NO * 8 * 3];
    uint32_t hindex[NH * 6];
    double q[8][3];
    for (int k = 0; k < NH; ++k) {
        poly_corners(q, 6, hc[k], 1.3, htilt[k], hspin[k], k == 2, k == 0 ? 0.12 : 0.0);
        for (int j = 0; j < 6; ++j) {
            uint32_t pnt = (uint32_t)(NH * 6 - 1 - (k * 6 + j));    /* stored backwards: the index finds them */
            hindex[k * 6 + j] = pnt;
            for (int i = 0; i < 3; ++i) hpos[3 * pnt + i] = (float)q[j][i];
        }
    }
    for (int k = 0; k < NP; ++k) {
        poly_corners(q, 5, pc[k], 1.0, ptilt[k], pspin[k], k == 1, 0.0);
        for (int j = 0; j < 5; ++j) for (int i = 0; i < 3; ++i) ppos[3 * (k * 5 + j) + i] = (float)q[j][i];
    }
    {
        double tc[3] = { 6.4, 3.5, -14.5 };
        poly_corners(q, 3, tc, 1.2, 25, 45, false, 0.0);
        for (int j = 0; j < 3; ++j) for (int i = 0; i < 3; ++i) tpos[3 * j + i] = (float)q[j][i];
        const float line[9] = { 5.4f, 0.0f, -15.0f,  7.4f, 0.9f, -14.6f,  6.4f, 0.45f, -14.8f };   /* the third between the others */
        memcpy(tpos + 9, line, sizeof(line));
        double oc[3] = { 7.4f, -3.0f, -16.0f };
        poly_corners(q, 8, oc, 1.1, 30, 75, false, 0.0);
        for (int j = 0; j < 8; ++j) for (int i = 0; i < 3; ++i) opos[3 * j + i] = (float)q[j][i];
    }
    const int hidden_hex = 5;
    uint32_t hvis[2] = { ~0u, ~0u };
    { uint32_t pnt = hindex[hidden_hex * 6 + 2]; hvis[pnt >> 5] &= ~(1u << (pnt & 31)); }
    /* the pentagons' second instance: turned 25 degrees about y, scaled 1.1, behind and aside */
    const double ang = 25 * 3.14159265358979 / 180, sc = 1.1;
    const double tx[3] = { 0.8, 0.5, -3.0 };
    float xf[32] = { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1 };
    xf[16] = (float)(sc * cos(ang)); xf[17] = 0; xf[18] = (float)(-sc * sin(ang)); xf[19] = 0;
    xf[20] = 0; xf[21] = (float)sc; xf[22] = 0; xf[23] = 0;
    xf[24] = (float)(sc * sin(ang)); xf[25] = 0; xf[26] = (float)(sc * cos(ang)); xf[27] = 0;
    /* about the pentagons' middle, so the copy stays in view */
    const double mid[3] = { -1.25, -3.35, -15.0 };
    xf[28] = (float)(mid[0] + tx[0] - (xf[16] * mid[0] + xf[24] * mid[2]));
    xf[29] = (float)(mid[1] + tx[1] - xf[21] * mid[1]);
    xf[30] = (float)(mid[2] + tx[2] - (xf[18] * mid[0] + xf[26] * mid[2]));
    xf[31] = 1;

    md_render_batch_t bp[4];
    memset(bp, 0, sizeof(bp));
    bp[0].key = 21; bp[0].kind = MD_RENDER_POLYGONS; bp[0].count = NH; bp[0].points.count = NH * 6;
    bp[0].points.position = f_buf(&fx, hpos, sizeof(hpos));
    bp[0].points.visible[0].data = f_buf(&fx, hvis, sizeof(hvis));
    bp[0].index = f_buf(&fx, hindex, sizeof(hindex));
    bp[0].style.polygons.corners = 6; bp[0].style.polygons.radius = 0.22f;
    bp[1].key = 22; bp[1].kind = MD_RENDER_POLYGONS; bp[1].count = NP; bp[1].points.count = NP * 5;
    bp[1].points.position = f_buf(&fx, ppos, sizeof(ppos));
    bp[1].style.polygons.corners = 5; bp[1].style.polygons.radius = 0.15f;
    bp[1].transform = xf; bp[1].transform_count = 2;
    bp[2].key = 23; bp[2].kind = MD_RENDER_POLYGONS; bp[2].count = NT; bp[2].points.count = NT * 3;
    bp[2].points.position = f_buf(&fx, tpos, sizeof(tpos));
    bp[2].style.polygons.corners = 3; bp[2].style.polygons.radius = 0.3f;
    bp[3].key = 24; bp[3].kind = MD_RENDER_POLYGONS; bp[3].count = NO; bp[3].points.count = NO * 8;
    bp[3].points.position = f_buf(&fx, opos, sizeof(opos));
    bp[3].style.polygons.corners = 8; bp[3].style.polygons.radius = 0.2f;
    md_render_frame_t f = frame_of(W, H, cam, bp, 4);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));

    /* the reference, view space (the view is the identity) */
    enum { NREF = NH + 2 * NP + NT + NO };
    poly_ref_t ref[NREF];
    int nref = 0;
    for (int k = 0; k < NH; ++k) {
        if (k == hidden_hex) continue;
        double qq[8][3];
        for (int j = 0; j < 6; ++j) for (int i = 0; i < 3; ++i) qq[j][i] = hpos[3 * hindex[k * 6 + j] + i];
        poly_ref_build(&ref[nref], (const double (*)[3])qq, 6, 0.22f);
        ref[nref].key = 21; ref[nref].linear = (uint32_t)k;
        for (int j = 0; j < 6; ++j) ref[nref].point[j] = hindex[k * 6 + j];
        nref++;
    }
    for (int in = 0; in < 2; ++in) {
        for (int k = 0; k < NP; ++k) {
            double qq[8][3];
            for (int j = 0; j < 5; ++j) {
                const float* p = ppos + 3 * (k * 5 + j);
                const float* m = xf + 16 * in;
                for (int i = 0; i < 3; ++i) qq[j][i] = (double)m[i] * p[0] + (double)m[4 + i] * p[1] + (double)m[8 + i] * p[2] + m[12 + i];
            }
            poly_ref_build(&ref[nref], (const double (*)[3])qq, 5, 0.15f * (in ? sc : 1.0));
            ref[nref].key = 22; ref[nref].linear = (uint32_t)(in * NP + k);
            for (int j = 0; j < 5; ++j) ref[nref].point[j] = (uint32_t)(k * 5 + j);
            nref++;
        }
    }
    for (int k = 0; k < NT; ++k) {
        double qq[8][3];
        for (int j = 0; j < 3; ++j) for (int i = 0; i < 3; ++i) qq[j][i] = tpos[3 * (k * 3 + j) + i];
        poly_ref_build(&ref[nref], (const double (*)[3])qq, 3, 0.3f);
        ref[nref].key = 23; ref[nref].linear = (uint32_t)k;
        for (int j = 0; j < 3; ++j) ref[nref].point[j] = (uint32_t)(k * 3 + j);
        nref++;
    }
    {
        double qq[8][3];
        for (int j = 0; j < 8; ++j) for (int i = 0; i < 3; ++i) qq[j][i] = opos[3 * j + i];
        poly_ref_build(&ref[nref], (const double (*)[3])qq, 8, 0.2f);
        ref[nref].key = 24; ref[nref].linear = 0;
        for (int j = 0; j < 8; ++j) ref[nref].point[j] = (uint32_t)j;
        nref++;
    }
    EXPECT_FALSE(ref[NH - 1 + 2 * NP + 1].planar);        /* the triangle on a line */

    md_render_targets_t tg = md_render_view_targets(fx.view);
    uint32_t* id = malloc(W * H * 8);
    float*    dp = malloc(W * H * 4);
    uint32_t* nb = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, tg.id, id, W * H * 8) && f_read(&fx, tg.depth, dp, W * H * 4) && f_read(&fx, tg.normal, nb, W * H * 4));
    const uint32_t keys[4] = { 21, 22, 23, 24 };
    int bad = 0, covered = 0, judged = 0, nerr = 0;
    double worst = 0;
    double* errs = malloc(W * H * sizeof(double));
    int per_ref[NREF] = { 0 };
    poly_check_pixels(&c, W, H, ref, nref, keys, false, id, dp, nb, &bad, &covered, &judged, &worst, errs, &nerr, per_ref);
    qsort(errs, (size_t)nerr, sizeof(double), cmp_double);
    double p50 = nerr ? errs[nerr / 2] : 0, p99 = nerr ? errs[(nerr * 99) / 100] : 0;
    printf("    %d pixels covered, %d with a clear polygon; the farthest %.4f px from the solid; normals over %d: median %.3f, 99th %.3f degrees\n",
           covered, judged, worst, nerr, p50, p99);
    EXPECT_EQ(0, bad);
    EXPECT_GT(covered, (int)(W * H / 6));
    EXPECT_GT(judged, covered * 3 / 4);
    for (int k = 0; k < nref; ++k) EXPECT_GT(per_ref[k], 20);  /* every polygon seen, the instance behind and the line too */
    EXPECT_LT(p50, 0.2);
    EXPECT_LT(p99, 1.0);
    free(errs);

    /* picks: at 70% of the way from each polygon's centroid to its second
       corner, what the raster drew there; its attribute the corner nearest
       the hit */
    int picks = 0;
    for (int k = 0; k < nref; ++k) {
        double pq[3];
        for (int i = 0; i < 3; ++i) pq[i] = ref[k].c[i] + 0.7 * (ref[k].q[1][i] - ref[k].c[i]);
        int32_t qx = (int32_t)((pq[0] / -pq[2] / (c.tan_half * c.aspect) * 0.5 + 0.5) * W);
        int32_t qy = (int32_t)((0.5 - pq[1] / -pq[2] / c.tan_half * 0.5) * H);
        if (qx < 0 || qy < 0 || qx >= (int32_t)W || qy >= (int32_t)H) continue;
        uint32_t i = (uint32_t)qy * W + (uint32_t)qx;
        md_render_pick_t pk;
        ASSERT_TRUE(f_pick(&fx, (uint32_t)qx, (uint32_t)qy, &pk));
        if (id[2 * i + 1] == 0) { EXPECT_EQ(0u, (unsigned)pk.key); continue; }
        uint32_t slot = (id[2 * i + 1] >> 20) - 1u;
        ASSERT_LT(slot, 4u);
        EXPECT_EQ(keys[slot], (uint32_t)pk.key);
        EXPECT_EQ(MD_RENDER_POLYGONS, pk.kind);
        EXPECT_EQ(id[2 * i] % bp[slot].count, pk.element);
        EXPECT_EQ(id[2 * i] / bp[slot].count, pk.instance);
        ray_t r = pixel_ray(&c, W, H, qx + 0.5, qy + 0.5);
        double zv = -c.n / dp[i], tp = zv / r.d[2];
        for (int j = 0; j < 3; ++j) EXPECT_NEAR(r.o[j] + r.d[j] * tp, pk.position[j], 1e-4 * 15.0);
        int hit = -1;
        for (int j = 0; j < nref; ++j) if (ref[j].key == keys[slot] && ref[j].linear == id[2 * i]) hit = j;
        ASSERT_GE(hit, 0);
        double P[3] = { pk.position[0], pk.position[1], pk.position[2] }, bd = 1e30;
        uint32_t near = 0;
        for (int j = 0; j < ref[hit].corners; ++j) {
            double e[3] = { P[0] - ref[hit].q[j][0], P[1] - ref[hit].q[j][1], P[2] - ref[hit].q[j][2] };
            if (dot3(e, e) < bd) { bd = dot3(e, e); near = ref[hit].point[j]; }
        }
        EXPECT_EQ(near, pk.attr);
        picks++;
    }
    EXPECT_GT(picks, nref / 2);

    /* state: hexagons 0 and 2 with all their corners, 1 with all but one;
       pentagon 0 (both instances). The mask where the raster shows those. */
    uint32_t hsel[2] = { 0, 0 }, psel = 0x1Fu;
    for (int k = 0; k < 3; ++k) {
        for (int j = 0; j < 6; ++j) {
            if (k == 1 && j == 4) continue;
            uint32_t pnt = hindex[k * 6 + j];
            hsel[pnt >> 5] |= 1u << (pnt & 31);
        }
    }
    bp[0].points.marks.data = f_marks(&fx, hsel, NULL, (uint32_t)sizeof(hsel) * 8);
    bp[1].points.marks.data = f_marks(&fx, &psel, NULL, 32);
    f.content[MD_RENDER_CONTENT_STATE]++;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    uint32_t* m = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, tg.mask, m, W * H * 4));
    int mbad = 0, mvis = 0, many = 0;
    for (uint32_t i = 0; i < W * H; ++i) {
        uint32_t slot = id[2 * i + 1] ? (id[2 * i + 1] >> 20) - 1u : 99u, e = id[2 * i];
        bool want = (slot == 0 && (e == 0 || e == 2)) || (slot == 1 && e % NP == 0);
        bool vis = (m[i] & 0xFFu) != 0, any = (m[i] & 0xFF00u) != 0;
        mvis += vis; many += any;
        if (vis != want || (vis && !any) || (m[i] & 0xFFFF0000u)) {
            if (mbad < 6) printf("    pixel (%u, %u): mask %08x, slot %u element %u\n", i % W, i / W, m[i], slot, e);
            mbad++;
        }
    }
    EXPECT_EQ(0, mbad);
    EXPECT_GT(mvis, 300);
    EXPECT_GE(many, mvis);
    printf("    selected: %d pixels in view, %d in all\n", mvis, many);
    free(m);
    bp[0].points.marks.data = 0;
    bp[1].points.marks.data = 0;

    /* shrunk across a fade band: fewer pixels; past it, nothing */
    for (int k = 0; k < 4; ++k) { bp[k].fade.mode = MD_RENDER_FADE_SHRINK; bp[k].fade.out[0] = 14.0f; bp[k].fade.out[1] = 8.0f; }
    f.content[MD_RENDER_CONTENT_GEOMETRY]++;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    ASSERT_TRUE(f_read(&fx, tg.id, id, W * H * 8));
    int shrunk = 0;
    for (uint32_t i = 0; i < W * H; ++i) shrunk += id[2 * i + 1] != 0;
    EXPECT_GT(shrunk, covered / 8);
    EXPECT_LT(shrunk, covered * 3 / 4);
    for (int k = 0; k < 4; ++k) { bp[k].fade.out[0] = 40.0f; bp[k].fade.out[1] = 30.0f; }
    f.content[MD_RENDER_CONTENT_GEOMETRY]++;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_gpu_stream_sync(fx.gfx);
    md_render_stats_t st;
    ASSERT_TRUE(md_render_view_stats(fx.view, &st));
    EXPECT_EQ((uint32_t)nref, st.faded);
    ASSERT_TRUE(f_read(&fx, tg.id, id, W * H * 8));
    int left = 0;
    for (uint32_t i = 0; i < W * H; ++i) left += id[2 * i + 1] != 0;
    EXPECT_EQ(0, left);
    printf("    shrunk: %d pixels; past the band: %d\n", shrunk, left);
    for (int k = 0; k < 4; ++k) memset(&bp[k].fade, 0, sizeof(bp[k].fade));

    /* dished: the plate half as thick as the rims (md_gl's slabs.plate) */
    {
        for (int k = 0; k < 4; ++k) bp[k].style.polygons.plate = 0.5f;
        for (int k = 0; k < nref; ++k) ref[k].h = 0.5 * ref[k].r;
        f.content[MD_RENDER_CONTENT_GEOMETRY]++;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        ASSERT_TRUE(f_read(&fx, tg.id, id, W * H * 8) && f_read(&fx, tg.depth, dp, W * H * 4) && f_read(&fx, tg.normal, nb, W * H * 4));
        double* derrs = malloc(W * H * sizeof(double));
        int dbad, dcov, djudged, dnerr, dper[NREF];
        double dworst;
        poly_check_pixels(&c, W, H, ref, nref, keys, true, id, dp, nb, &dbad, &dcov, &djudged, &dworst, derrs, &dnerr, dper);
        qsort(derrs, (size_t)dnerr, sizeof(double), cmp_double);
        double d50 = dnerr ? derrs[dnerr / 2] : 0, d99 = dnerr ? derrs[(dnerr * 99) / 100] : 0;
        printf("    dished: %d pixels covered, %d with a clear polygon; the farthest %.4f px from the solid; normals over %d: median %.3f, 99th %.3f degrees\n",
               dcov, djudged, dworst, dnerr, d50, d99);
        EXPECT_EQ(0, dbad);
        EXPECT_GT(dcov, covered * 9 / 10);
        EXPECT_GT(djudged, dcov * 3 / 4);
        for (int k = 0; k < nref; ++k) EXPECT_GT(dper[k], 20);
        EXPECT_LT(d50, 0.2);
        EXPECT_LT(d99, 1.0);
        free(derrs);
        for (int k = 0; k < 4; ++k) bp[k].style.polygons.plate = 0.0f;
        for (int k = 0; k < nref; ++k) ref[k].h = ref[k].r;
        f.content[MD_RENDER_CONTENT_GEOMETRY]++;
    }

    /* with spheres (the main kernels) and a spline (the same twin) in one
       frame: every pixel as the nearest of the three drawn alone */
    enum { NS = 16, NC = 6 };
    float spos[NS * 3];
    for (int k = 0; k < NS; ++k) {
        const poly_ref_t* p = &ref[(k * 5) % nref];
        for (int i = 0; i < 3; ++i) spos[3 * k + i] = (float)p->q[k % p->corners][i];
        spos[3 * k + 2] += (k % 2) ? 0.5f : -0.5f;
    }
    float cpos[NC * 3];
    uint32_t cidx[NC];
    for (int k = 0; k < NC; ++k) {
        cpos[3 * k + 0] = -7.0f + 2.8f * k; cpos[3 * k + 1] = 1.8f + 0.6f * (float)sin(1.7 * k); cpos[3 * k + 2] = -14.8f + 0.8f * (float)cos(1.1 * k);
        cidx[k] = (uint32_t)k;
    }
    cidx[0] |= MD_RENDER_SPLINE_FIRST; cidx[NC - 1] |= MD_RENDER_SPLINE_LAST;
    md_render_batch_t bs = {0}, bc = {0};
    bs.key = 31; bs.kind = MD_RENDER_SPHERES; bs.count = NS; bs.points.count = NS;
    bs.points.position = f_buf(&fx, spos, sizeof(spos));
    bs.style.spheres.radius_add = 0.4f;
    bs.color.mode = MD_RENDER_COLOR_UNIFORM; bs.color.uniform = 0xFF30C030u;
    bc.key = 32; bc.kind = MD_RENDER_SPLINES; bc.count = NC; bc.points.count = NC;
    bc.points.position = f_buf(&fx, cpos, sizeof(cpos));
    bc.index = f_buf(&fx, cidx, sizeof(cidx));
    bc.style.splines.radius = 0.35f;
    bc.color.mode = MD_RENDER_COLOR_UNIFORM; bc.color.uniform = 0xFFC03030u;
    md_render_batch_t all[6] = { bs, bp[0], bp[1], bp[2], bp[3], bc };
    md_render_view_t vw[4] = { md_render_view_create(fx.r, "spheres"), md_render_view_create(fx.r, "polygons"),
                               md_render_view_create(fx.r, "spline"), md_render_view_create(fx.r, "all") };
    md_render_frame_t fr[4] = { frame_of(W, H, cam, &bs, 1), frame_of(W, H, cam, bp, 4), frame_of(W, H, cam, &bc, 1), frame_of(W, H, cam, all, 6) };
    const uint32_t slot0[3] = { 0, 1, 5 };      /* each one's first slot in `all` */
    for (int k = 0; k < 4; ++k) ASSERT_TRUE(md_render_view_draw(fx.gfx, vw[k], &fr[k], NULL));
    md_gpu_stream_sync(fx.gfx);
    uint32_t* ids[4]; float* dps[4]; uint32_t* cols[4]; uint32_t* nrms[4];
    for (int k = 0; k < 4; ++k) {
        md_render_targets_t t = md_render_view_targets(vw[k]);
        ids[k] = malloc(W * H * 8); dps[k] = malloc(W * H * 4); cols[k] = malloc(W * H * 4); nrms[k] = malloc(W * H * 4);
        ASSERT_TRUE(f_read(&fx, t.id, ids[k], W * H * 8) && f_read(&fx, t.depth, dps[k], W * H * 4) &&
                    f_read(&fx, t.color, cols[k], W * H * 4) && f_read(&fx, t.normal, nrms[k], W * H * 4));
    }
    int mixed_bad = 0, from[3] = { 0, 0, 0 };
    for (uint32_t i = 0; i < W * H; ++i) {
        int w = -1;
        for (int k = 0; k < 3; ++k) if (ids[k][2 * i + 1] != 0 && (w < 0 || dps[k][i] > dps[w][i])) w = k;   /* reverse Z: the larger is nearer */
        if (w < 0) { if (ids[3][2 * i + 1] != 0) mixed_bad++; continue; }
        from[w]++;
        uint32_t ay = ids[w][2 * i + 1];
        uint32_t ey = (ay & 0xFFFFFu) | ((slot0[w] + (ay >> 20)) << 20);
        if (ids[3][2 * i] != ids[w][2 * i] || ids[3][2 * i + 1] != ey || dps[3][i] != dps[w][i] || cols[3][i] != cols[w][i] || nrms[3][i] != nrms[w][i]) {
            if (mixed_bad < 6) printf("    pixel (%u, %u): all %u/%x, alone (%d) %u/%x\n", i % W, i / W, ids[3][2 * i], ids[3][2 * i + 1], w, ids[w][2 * i], ids[w][2 * i + 1]);
            mixed_bad++;
        }
    }
    EXPECT_EQ(0, mixed_bad);
    EXPECT_GT(from[0], 100);
    EXPECT_GT(from[1], 1000);
    EXPECT_GT(from[2], 100);
    printf("    with spheres and a spline: %d, %d and %d pixels\n", from[0], from[1], from[2]);
    for (int k = 0; k < 4; ++k) { free(ids[k]); free(dps[k]); free(cols[k]); free(nrms[k]); md_render_view_destroy(fx.gfx, vw[k]); }
    free(id); free(dp); free(nb);
    f_close(&fx);
}

/* ---- Dashed capsules ----------------------------------------------------------- */

/* A dashed capsule as md_render.h defines it, in double: the segment between
   where its rim meets the spheres at its ends, dashes of the batch's
   lengths, as many as come closest (at least two), stretched alike to fill it */
typedef struct dash_ref_t {
    double a[3], u[3], len, r;      /* the trimmed segment: start, direction, length; radius */
    double dash, period;
    int    n;                       /* dashes; 0: none (the spheres meet) */
    uint32_t key, linear;
} dash_ref_t;

static void dash_ref_build(dash_ref_t* d, const double pa[3], const double pb[3], double ea, double eb, double r, double D, double G) {
    double ab[3] = { pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2] }, l = sqrt(dot3(ab, ab));
    /* from where the rim meets the sphere of radius ea, eb */
    double ia = sqrt(fmax(ea * ea - r * r, 0.0)), ib = sqrt(fmax(eb * eb - r * r, 0.0));
    d->r = r;
    d->n = 0;
    if (l - ia - ib <= 0.0 || (ia + ib > 0.0 && l - ia - ib <= 0.5 * D)) return;
    for (int i = 0; i < 3; ++i) { d->u[i] = ab[i] / l; d->a[i] = pa[i] + d->u[i] * ia; }
    d->len = l - ia - ib;
    double n = fmax(2.0, floor((d->len + G) / (D + G) + 0.5));
    double k = d->len / (n * D + (n - 1) * G);
    d->n = (int)n; d->dash = D * k; d->period = (D + G) * k;
}

/* The distance to the dashes: the nearest flat-ended cylinder (dash k from k period, dash long) */
static double dash_ref_sdf(const dash_ref_t* d, const double x[3]) {
    if (!d->n) return 1e30;
    double ox[3] = { x[0] - d->a[0], x[1] - d->a[1], x[2] - d->a[2] }, y = dot3(ox, d->u);
    double rp[3] = { ox[0] - d->u[0] * y, ox[1] - d->u[1] * y, ox[2] - d->u[2] * y }, rad = sqrt(dot3(rp, rp));
    double best = 1e30;
    int k0 = (int)floor(y / d->period);
    for (int k = k0 - 1; k <= k0 + 1; ++k) {
        if (k < 0 || k >= d->n) continue;
        double c = k * d->period + 0.5 * d->dash;
        double qx = rad - d->r, qy = fabs(y - c) - 0.5 * d->dash;
        double s = sqrt(fmax(qx, 0) * fmax(qx, 0) + fmax(qy, 0) * fmax(qy, 0)) + fmin(fmax(qx, qy), 0.0);
        best = fmin(best, s);
    }
    if (best >= 1e29) {                    /* beyond the ends: the end dash */
        int k = y < 0 ? 0 : d->n - 1;
        double c = k * d->period + 0.5 * d->dash;
        double qx = rad - d->r, qy = fabs(y - c) - 0.5 * d->dash;
        best = sqrt(fmax(qx, 0) * fmax(qx, 0) + fmax(qy, 0) * fmax(qy, 0)) + fmin(fmax(qx, qy), 0.0);
    }
    return best;
}

/* Whether the ray hits the dashes grown (e > 0) or shrunk (e < 0) by e: each
   dash a finite cylinder, the ray's interval inside the infinite one and
   inside its slab intersected (independent of md_render's way: the next end) */
static bool dash_ref_hits(const dash_ref_t* d, ray_t ry, double e) {
    if (!d->n) return false;
    double oa[3] = { ry.o[0] - d->a[0], ry.o[1] - d->a[1], ry.o[2] - d->a[2] };
    double du = dot3(ry.d, d->u), ou = dot3(oa, d->u);
    double dp[3] = { ry.d[0] - d->u[0] * du, ry.d[1] - d->u[1] * du, ry.d[2] - d->u[2] * du };
    double op[3] = { oa[0] - d->u[0] * ou, oa[1] - d->u[1] * ou, oa[2] - d->u[2] * ou };
    double r = d->r + e, A = dot3(dp, dp), B = dot3(dp, op), C = dot3(op, op) - r * r;
    double t0 = -1e30, t1 = 1e30;
    if (A > 1e-15) {
        double h = B * B - A * C;
        if (h < 0) return false;
        t0 = (-B - sqrt(h)) / A; t1 = (-B + sqrt(h)) / A;
    } else if (C > 0) return false;
    for (int k = 0; k < d->n; ++k) {
        double y0 = k * d->period - e, y1 = k * d->period + d->dash + e, s0 = -1e30, s1 = 1e30;
        if (fabs(du) > 1e-15) {
            s0 = (y0 - ou) / du; s1 = (y1 - ou) / du;
            if (s0 > s1) { double t = s0; s0 = s1; s1 = t; }
        } else if (ou < y0 || ou > y1) continue;
        double lo = fmax(fmax(t0, s0), 0.0), hi = fmin(t1, s1);
        if (lo <= hi) return true;
    }
    return false;
}

UTEST(render, capsules_dashed_match_their_cylinders) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 192, H = 144;
    cam_t c = { .tan_half = 0.4f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    /* Sticks between points of their own radii: across the view, oblique,
       nearly along it (the ends of the dashes face the camera), short ones,
       one whose spheres meet; a second instance turned and scaled 1.3 */
    enum { NC = 9 };
    const float pos[2 * NC][3] = {
        { -5.0f,  3.0f, -14.0f }, { -1.0f,  3.2f, -14.0f },
        {  0.5f,  3.0f, -13.0f }, {  4.5f,  1.5f, -16.0f },
        { -5.0f,  0.5f, -12.0f }, { -4.6f,  0.9f, -16.5f },     /* nearly along the view */
        { -2.5f,  0.0f, -14.0f }, { -1.6f, -0.2f, -14.0f },     /* short: two dashes */
        {  0.0f,  0.0f, -14.0f }, {  0.6f,  0.0f, -14.0f },     /* the spheres meet */
        {  1.5f, -0.5f, -15.0f }, {  5.5f,  1.0f, -12.0f },
        { -5.5f, -2.5f, -14.0f }, { -1.5f, -3.5f, -15.0f },
        {  0.0f, -2.0f, -14.0f }, {  0.4f, -2.4f, -18.0f },     /* steeply away */
        {  2.0f, -3.0f, -13.5f }, {  5.5f, -2.0f, -14.5f },
    };
    float rad[2 * NC];
    for (int k = 0; k < 2 * NC; ++k) rad[k] = 0.5f + 0.25f * (float)(k % 3);
    const float R = 0.18f, D = 0.35f, G = 0.25f, ES = 0.4f, EA = 0.05f;
    float xf[32] = { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1 };
    {   /* about (0, 0, -14): turned 30 degrees about y, scaled 1.3, moved back and down */
        const double ang = 30 * 3.14159265358979 / 180, sc = 1.3, ctr[3] = { 0, 0, -14 }, mv[3] = { 0.5, -1.0, -6.0 };
        float m[9] = { (float)(sc * cos(ang)), 0, (float)(-sc * sin(ang)), 0, (float)sc, 0, (float)(sc * sin(ang)), 0, (float)(sc * cos(ang)) };
        for (int i = 0; i < 9; ++i) xf[16 + 4 * (i / 3) + i % 3] = m[i];
        for (int i = 0; i < 3; ++i) xf[28 + i] = (float)(ctr[i] + mv[i] - (m[i] * ctr[0] + m[3 + i] * ctr[1] + m[6 + i] * ctr[2]));
    }
    md_render_batch_t b = {0};
    b.key = 41; b.kind = MD_RENDER_CAPSULES; b.count = NC; b.points.count = 2 * NC;
    b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.points.radius   = f_buf(&fx, rad, sizeof(rad));
    b.style.capsules.radius = R;
    b.style.capsules.dash_length = D;
    b.style.capsules.gap_length  = G;
    b.style.capsules.dash_ends.radius_scale = ES;
    b.style.capsules.dash_ends.radius_add   = EA;
    b.transform = xf; b.transform_count = 2;
    md_render_frame_t f = frame_of(W, H, cam, &b, 1);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));

    dash_ref_t ref[2 * NC];
    int nref = 0, none = 0;
    for (int in = 0; in < 2; ++in) {
        const float* m = xf + 16 * in;
        const double s = sqrt((double)m[0] * m[0] + (double)m[1] * m[1] + (double)m[2] * m[2]);
        for (int k = 0; k < NC; ++k) {
            double p[2][3];
            for (int e = 0; e < 2; ++e) for (int i = 0; i < 3; ++i) {
                const float* q = pos[2 * k + e];
                p[e][i] = (double)m[i] * q[0] + (double)m[4 + i] * q[1] + (double)m[8 + i] * q[2] + m[12 + i];
            }
            dash_ref_build(&ref[nref], p[0], p[1], (rad[2 * k] * ES + EA) * s, (rad[2 * k + 1] * ES + EA) * s, R * s, D * s, G * s);
            ref[nref].key = 41; ref[nref].linear = (uint32_t)(in * NC + k);
            none += ref[nref].n == 0;
            nref++;
        }
    }
    EXPECT_EQ(2, none);                    /* the one whose spheres meet, twice */
    EXPECT_EQ(2, ref[3].n);                /* the short one: two */

    md_render_targets_t tg = md_render_view_targets(fx.view);
    uint32_t* id = malloc(W * H * 8);
    float*    dp = malloc(W * H * 4);
    uint32_t* nb = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, tg.id, id, W * H * 8) && f_read(&fx, tg.depth, dp, W * H * 4) && f_read(&fx, tg.normal, nb, W * H * 4));
    int bad = 0, covered = 0, judged = 0, nerr = 0, caps = 0;
    double worst = 0;
    double* errs = malloc(W * H * sizeof(double));
    for (uint32_t y = 0; y < H; ++y) {
        for (uint32_t x = 0; x < W; ++x) {
            uint32_t i = y * W + x;
            ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
            double px = 14.0 * 2.0 * c.tan_half / H;       /* a pixel at the depth of most */
            bool hit_in = false, hit_out = false;
            for (int k = 0; k < nref; ++k) {
                hit_in  |= dash_ref_hits(&ref[k], r, -0.5 * px);
                hit_out |= dash_ref_hits(&ref[k], r, 0.5 * px);
            }
            uint32_t iy = id[2 * i + 1];
            if (iy == 0) {
                if (hit_in) { bad++; if (bad < 8) printf("    pixel (%u, %u): empty, a dash there\n", x, y); }
                continue;
            }
            covered++;
            if (!hit_out) { bad++; if (bad < 8) printf("    pixel (%u, %u): covered, no dash near\n", x, y); continue; }
            double zv = -c.n / dp[i], tp = zv / r.d[2];
            double P[3] = { r.o[0] + r.d[0] * tp, r.o[1] + r.d[1] * tp, r.o[2] + r.d[2] * tp };
            double pxw = -P[2] * 2.0 * c.tan_half / H;
            int who = -1;
            double best = 1e30, second = 1e30;
            for (int k = 0; k < nref; ++k) {
                double sd = dash_ref_sdf(&ref[k], P);
                if (sd < best) { second = best; best = sd; who = k; } else if (sd < second) second = sd;
            }
            worst = fmax(worst, fabs(best) / pxw);
            if (fabs(best) > 0.05 * pxw) { bad++; if (bad < 8) printf("    pixel (%u, %u): %.3f px off the dashes\n", x, y, best / pxw); continue; }
            if (second - best > pxw) {
                judged++;
                if (id[2 * i] != ref[who].linear) { bad++; if (bad < 8) printf("    pixel (%u, %u): element %u, expected %u\n", x, y, id[2 * i], ref[who].linear); continue; }
                /* the normal: the distance's gradient, away from a dash's rim */
                double g[3], ng[3];
                for (int k = 0; k < 3; ++k) {
                    double a[3] = { P[0], P[1], P[2] }, bq[3] = { P[0], P[1], P[2] };
                    a[k] += 1e-6; bq[k] -= 1e-6;
                    g[k] = (dash_ref_sdf(&ref[who], a) - dash_ref_sdf(&ref[who], bq)) / 2e-6;
                }
                double gl = sqrt(dot3(g, g));
                double ox[3] = { P[0] - ref[who].a[0], P[1] - ref[who].a[1], P[2] - ref[who].a[2] }, yy = dot3(ox, ref[who].u);
                double rp[3] = { ox[0] - ref[who].u[0] * yy, ox[1] - ref[who].u[1] * yy, ox[2] - ref[who].u[2] * yy };
                double radial = sqrt(dot3(rp, rp)), kk = floor(yy / ref[who].period), ya = yy - kk * ref[who].period;
                double edge = fmax(fabs(radial - ref[who].r), fmin(fabs(ya), fabs(ya - ref[who].dash)));   /* the rim: both small */
                if (edge > 0.7 * pxw && fabs(dot3(g, r.d)) > 0.3 * gl) {
                    oct_decode(nb[i], ng);
                    double cs = dot3(g, ng) / gl;
                    errs[nerr++] = acos(cs > 1 ? 1 : cs < -1 ? -1 : cs) * 180.0 / 3.14159265358979;
                    caps += fabs(dot3(g, ref[who].u)) > 0.9 * gl;
                }
            }
        }
    }
    qsort(errs, (size_t)nerr, sizeof(double), cmp_double);
    double p50 = nerr ? errs[nerr / 2] : 0, p99 = nerr ? errs[(nerr * 99) / 100] : 0;
    printf("    %d pixels covered, %d with a clear dash; the farthest %.4f px from the dashes; normals over %d (%d on ends): median %.3f, 99th %.3f degrees\n",
           covered, judged, worst, nerr, caps, p50, p99);
    EXPECT_EQ(0, bad);
    EXPECT_GT(covered, 1000);
    EXPECT_GT(judged, covered * 3 / 4);
    EXPECT_GT(caps, 30);
    EXPECT_LT(p50, 0.2);
    EXPECT_LT(p99, 1.0);
    free(errs);

    /* a pick on the middle of the first dash of the first: that capsule, the nearer end's attribute */
    {
        const dash_ref_t* d = &ref[0];
        double q[3];
        for (int i = 0; i < 3; ++i) q[i] = d->a[i] + d->u[i] * 0.5 * d->dash;
        uint32_t qx = (uint32_t)((q[0] / -q[2] / (c.tan_half * c.aspect) * 0.5 + 0.5) * W);
        uint32_t qy = (uint32_t)((0.5 - q[1] / -q[2] / c.tan_half * 0.5) * H);
        md_render_pick_t pk;
        ASSERT_TRUE(f_pick(&fx, qx, qy, &pk));
        EXPECT_EQ(41u, (unsigned)pk.key);
        EXPECT_EQ(0u, pk.element);
        EXPECT_EQ(0u, pk.attr);
    }
    free(id); free(dp); free(nb);
    f_close(&fx);
}

/* ---- Shaped capsules ------------------------------------------------------- */

/* A capped cone (flat ends) or a round cone (the hull of its end balls),
   radius ra at a to rb at b: the exact signed distance (Quilez's) */
typedef struct {
    double   a[3], b[3], ra, rb;
    bool     flat;
    uint32_t key, linear;
} cone_ref_t;

static double cone_ref_sdf(const cone_ref_t* k, const double p[3]) {
    double ba[3] = { k->b[0] - k->a[0], k->b[1] - k->a[1], k->b[2] - k->a[2] };
    double pa[3] = { p[0] - k->a[0], p[1] - k->a[1], p[2] - k->a[2] };
    double baba = dot3(ba, ba), papa = dot3(pa, pa), y = dot3(pa, ba);
    if (k->flat) {
        double rba = k->rb - k->ra, paba = y / baba;
        double x2 = papa - paba * paba * baba, x = sqrt(x2 > 0 ? x2 : 0);
        double cax = fmax(0.0, x - (paba < 0.5 ? k->ra : k->rb)), cay = fabs(paba - 0.5) - 0.5;
        double kk = rba * rba + baba;
        double f = (rba * (x - k->ra) + paba * baba) / kk;
        f = f < 0 ? 0 : f > 1 ? 1 : f;
        double cbx = x - k->ra - f * rba, cby = paba - f;
        double sg = (cbx < 0.0 && cay < 0.0) ? -1.0 : 1.0;
        return sg * sqrt(fmin(cax * cax + cay * cay * baba, cbx * cbx + cby * cby * baba));
    }
    double rr = k->ra - k->rb, a2 = baba - rr * rr, il2 = 1.0 / baba, z = y - baba;
    double q[3] = { pa[0] * baba - ba[0] * y, pa[1] * baba - ba[1] * y, pa[2] * baba - ba[2] * y };
    double x2 = dot3(q, q), y2 = y * y * baba, z2 = z * z * baba;
    double kk = (rr > 0 ? 1 : rr < 0 ? -1 : 0) * rr * rr * x2;
    if ((z > 0 ? 1 : z < 0 ? -1 : 0) * a2 * z2 > kk) return sqrt(x2 + z2) * il2 - k->rb;
    if ((y > 0 ? 1 : y < 0 ? -1 : 0) * a2 * y2 < kk) return sqrt(x2 + y2) * il2 - k->ra;
    return (sqrt(x2 * a2 * il2) + y * rr) * il2 - k->ra;
}

/* The least distance along the ray (convex: unimodal in t), in pixels at
   its depth (px: a pixel's size per unit depth) */
static double cone_ref_ray_min(const cone_ref_t* k, ray_t r, double px) {
    double c[3] = { 0.5 * (k->a[0] + k->b[0]), 0.5 * (k->a[1] + k->b[1]), 0.5 * (k->a[2] + k->b[2]) };
    double ab[3] = { k->b[0] - k->a[0], k->b[1] - k->a[1], k->b[2] - k->a[2] };
    double R = 0.5 * sqrt(dot3(ab, ab)) + fmax(k->ra, k->rb);
    double oc[3] = { c[0] - r.o[0], c[1] - r.o[1], c[2] - r.o[2] }, tc = dot3(oc, r.d);
    double lo = fmax(tc - R, 0.0), hi = fmax(tc + R, 0.0);
    const double g = 0.5 * (sqrt(5.0) - 1.0);
    for (int it = 0; it < 90; ++it) {
        double t1 = hi - g * (hi - lo), t2 = lo + g * (hi - lo);
        double p1[3] = { r.o[0] + r.d[0] * t1, r.o[1] + r.d[1] * t1, r.o[2] + r.d[2] * t1 };
        double p2[3] = { r.o[0] + r.d[0] * t2, r.o[1] + r.d[1] * t2, r.o[2] + r.d[2] * t2 };
        if (cone_ref_sdf(k, p1) < cone_ref_sdf(k, p2)) hi = t2; else lo = t1;
    }
    double t = 0.5 * (lo + hi), p[3] = { r.o[0] + r.d[0] * t, r.o[1] + r.d[1] * t, r.o[2] + r.d[2] * t };
    return cone_ref_sdf(k, p) / (px * fmax(-p[2], 1e-6));
}

/* How far p is from a flat cone's rims (where its normal jumps), world units */
static double cone_ref_rim_dist(const cone_ref_t* k, const double p[3]) {
    if (!k->flat) return 1e30;
    double ab[3] = { k->b[0] - k->a[0], k->b[1] - k->a[1], k->b[2] - k->a[2] }, L = sqrt(dot3(ab, ab));
    double u[3] = { ab[0] / L, ab[1] / L, ab[2] / L };
    double pa[3] = { p[0] - k->a[0], p[1] - k->a[1], p[2] - k->a[2] }, y = dot3(pa, u);
    double q[3] = { pa[0] - u[0] * y, pa[1] - u[1] * y, pa[2] - u[2] * y }, x = sqrt(dot3(q, q));
    return fmin(hypot(y, x - k->ra), hypot(y - L, x - k->rb));
}

UTEST(render, capsules_shaped_match_their_cones) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 192, H = 144;
    cam_t c = { .tan_half = 0.4f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    const double pxd = 2.0 * c.tan_half / H;           /* a pixel per unit depth */

    /* Cylinders (a second instance turned and scaled 1.3), cones pointing
       across, away and at the eye, a truncated cone, round tapered cones,
       lines in pixels (round and flat ends; one long and receding, one
       through the near plane and behind the eye) */
    enum { NB = 6 };
    static const float pos[NB][3][2][3] = {
        { { { -5.0f, 3.0f, -14.0f }, { -1.0f, 3.2f, -14.0f } },         /* flat cylinders */
          { {  0.5f, 3.0f, -13.0f }, {  4.5f, 1.5f, -16.0f } },
          { { -4.8f, 0.5f, -12.0f }, { -4.5f, 0.8f, -16.5f } } },        /* nearly along the view: an end faces it */
        { { { -2.5f, -0.5f, -14.0f }, { -0.5f, 0.3f, -14.0f } },        /* cones */
          { {  0.5f, -1.5f, -12.0f }, {  0.8f, -1.2f, -15.0f } },        /* pointing away: its base faces the eye */
          { {  2.6f, -0.6f, -15.0f }, {  2.1f, -0.1f, -12.0f } } },      /* pointing at the eye */
        { { { -5.0f, -3.0f, -14.0f }, { -2.0f, -2.5f, -15.0f } },       /* a truncated cone */
          { { -1.5f, -3.2f, -13.0f }, { -1.2f, -3.0f, -16.0f } },
          { { -3.5f, 4.0f, -18.0f }, { -2.0f, 4.5f, -18.0f } } },
        { { {  0.0f, -3.0f, -13.0f }, {  3.0f, -3.5f, -15.0f } },       /* round, tapered */
          { {  3.5f,  2.5f, -12.0f }, {  3.8f,  2.8f, -16.0f } },
          { {  4.5f, -1.0f, -14.0f }, {  4.9f, -1.1f, -14.2f } } },      /* short: the cone between the balls steep */
        { { { -5.5f, -4.5f, -20.0f }, {  5.5f, -4.2f, -30.0f } },       /* in pixels, round ends */
          { {  1.0f, -0.5f, -20.0f }, {  0.3f, -0.2f,   2.0f } },        /* through the near plane */
          { { -6.0f,  5.0f, -60.0f }, { 60.0f, 9.0f, -80.0f } } },       /* long, thin, far */
        { { { -6.0f,  4.2f, -25.0f }, {  6.0f,  4.5f, -18.0f } },       /* in pixels, flat ends */
          { { -1.0f,  1.5f, -10.0f }, { -1.0f,  1.5f, -30.0f } },        /* along the view */
          { {  2.0f,  1.0f, -11.0f }, {  2.8f,  1.4f, -11.5f } } },
    };
    static const struct { bool flat, tapered; float radius, end_radius, px; } st[NB] = {
        { true,  false, 0.35f, 0.0f,  0.0f },
        { true,  true,  0.6f,  0.0f,  0.0f },
        { true,  true,  0.5f,  0.2f,  0.0f },
        { false, true,  0.45f, 0.15f, 0.0f },
        { false, false, 0.0f,  0.0f,  1.5f },
        { true,  false, 0.0f,  0.0f,  1.25f },
    };
    float xf[32] = { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1 };
    {   /* about (0, 0, -14): turned 30 degrees about y, scaled 1.3, moved back and down */
        const double ang = 30 * 3.14159265358979 / 180, sc = 1.3, ctr[3] = { 0, 0, -14 }, mv[3] = { 0.5, -1.0, -6.0 };
        float m[9] = { (float)(sc * cos(ang)), 0, (float)(-sc * sin(ang)), 0, (float)sc, 0, (float)(sc * sin(ang)), 0, (float)(sc * cos(ang)) };
        for (int i = 0; i < 9; ++i) xf[16 + 4 * (i / 3) + i % 3] = m[i];
        for (int i = 0; i < 3; ++i) xf[28 + i] = (float)(ctr[i] + mv[i] - (m[i] * ctr[0] + m[3 + i] * ctr[1] + m[6 + i] * ctr[2]));
    }
    md_render_batch_t b[NB];
    cone_ref_t ref[NB * 3 * 2];
    int nref = 0;
    for (int k = 0; k < NB; ++k) {
        memset(&b[k], 0, sizeof(b[k]));
        b[k].key = 60u + (uint32_t)k; b[k].kind = MD_RENDER_CAPSULES; b[k].count = 3; b[k].points.count = 6;
        b[k].points.position = f_buf(&fx, pos[k], sizeof(pos[k]));
        b[k].style.capsules.radius     = st[k].radius;
        b[k].style.capsules.flat       = st[k].flat;
        b[k].style.capsules.tapered    = st[k].tapered;
        b[k].style.capsules.end_radius = st[k].end_radius;
        b[k].style.capsules.radius_px  = st[k].px;
        if (k == 0) { b[k].transform = xf; b[k].transform_count = 2; }
        for (int in = 0; in < (k == 0 ? 2 : 1); ++in) {
            const float* m = xf + 16 * in;
            const double s = sqrt((double)m[0] * m[0] + (double)m[1] * m[1] + (double)m[2] * m[2]);
            for (int e = 0; e < 3; ++e) {
                cone_ref_t* q = &ref[nref++];
                for (int j = 0; j < 2; ++j) for (int i = 0; i < 3; ++i) {
                    const float* v = pos[k][e][j];
                    (j ? q->b : q->a)[i] = (double)m[i] * v[0] + (double)m[4 + i] * v[1] + (double)m[8 + i] * v[2] + m[12 + i];
                }
                q->flat = st[k].flat;
                q->key = b[k].key; q->linear = (uint32_t)(in * 3 + e);
                if (st[k].px > 0) {
                    /* cut at the near plane, cap_px pixels at each end's depth */
                    double zn = -c.n;
                    if (q->a[2] > zn) { double t = (zn - q->b[2]) / (q->a[2] - q->b[2]); for (int i = 0; i < 3; ++i) q->a[i] = q->b[i] + (q->a[i] - q->b[i]) * t; }
                    if (q->b[2] > zn) { double t = (zn - q->a[2]) / (q->b[2] - q->a[2]); for (int i = 0; i < 3; ++i) q->b[i] = q->a[i] + (q->b[i] - q->a[i]) * t; }
                    q->ra = st[k].px * pxd * -q->a[2] * s;
                    q->rb = st[k].px * pxd * -q->b[2] * s;
                } else {
                    q->ra = st[k].radius * s;
                    q->rb = (st[k].tapered ? st[k].end_radius : st[k].radius) * s;
                }
            }
        }
    }
    md_render_frame_t f = frame_of(W, H, cam, b, NB);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));

    md_render_targets_t tg = md_render_view_targets(fx.view);
    uint32_t* id = malloc(W * H * 8);
    float*    dp = malloc(W * H * 4);
    uint32_t* nb = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, tg.id, id, W * H * 8) && f_read(&fx, tg.depth, dp, W * H * 4) && f_read(&fx, tg.normal, nb, W * H * 4));
    int bad = 0, covered = 0, judged = 0, nerr = 0, ends = 0;
    int per_key[NB] = {0};
    double worst = 0, margin_worst = 0;
    double* errs = malloc(W * H * sizeof(double));
    const double M = 0.1;                  /* pixels: the coverage judged this far from the silhouette */
    for (uint32_t y = 0; y < H; ++y) {
        for (uint32_t x = 0; x < W; ++x) {
            uint32_t i = y * W + x;
            ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
            double mmin = 1e30;
            for (int k = 0; k < nref; ++k) mmin = fmin(mmin, cone_ref_ray_min(&ref[k], r, pxd));
            uint32_t iy = id[2 * i + 1];
            if (iy == 0) {
                if (mmin < -M) { bad++; if (bad < 8) printf("    pixel (%u, %u): empty, %.3f px inside a cone\n", x, y, -mmin); }
                continue;
            }
            covered++;
            if (mmin > M) { bad++; if (bad < 8) printf("    pixel (%u, %u): covered, %.3f px off every cone\n", x, y, mmin); continue; }
            if (mmin > 0) margin_worst = fmax(margin_worst, mmin);
            double zv = -c.n / dp[i], tp = zv / r.d[2];
            double P[3] = { r.o[0] + r.d[0] * tp, r.o[1] + r.d[1] * tp, r.o[2] + r.d[2] * tp };
            double pxw = -P[2] * pxd;
            int who = -1;
            double best = 1e30, second = 1e30;
            for (int k = 0; k < nref; ++k) {
                double sd = cone_ref_sdf(&ref[k], P);
                if (sd < best) { second = best; best = sd; who = k; } else if (sd < second) second = sd;
            }
            worst = fmax(worst, fabs(best) / pxw);
            if (fabs(best) > 0.05 * pxw) { bad++; if (bad < 8) printf("    pixel (%u, %u): %.3f px off the cones\n", x, y, best / pxw); continue; }
            if (second - best > pxw) {
                judged++;
                uint32_t key = (iy >> 20) - 1u;     /* the slot: batches in order */
                if (id[2 * i] != ref[who].linear || key != ref[who].key - 60u) {
                    bad++; if (bad < 8) printf("    pixel (%u, %u): batch %u element %u, expected %u, %u\n", x, y, key, id[2 * i], ref[who].key - 60u, ref[who].linear);
                    continue;
                }
                per_key[key]++;
                /* the normal: the distance's gradient, away from a flat end's rim */
                double g[3], ng[3];
                for (int k = 0; k < 3; ++k) {
                    double a[3] = { P[0], P[1], P[2] }, bq[3] = { P[0], P[1], P[2] };
                    a[k] += 1e-6; bq[k] -= 1e-6;
                    g[k] = (cone_ref_sdf(&ref[who], a) - cone_ref_sdf(&ref[who], bq)) / 2e-6;
                }
                double gl = sqrt(dot3(g, g));
                if (cone_ref_rim_dist(&ref[who], P) > 0.7 * pxw && fabs(dot3(g, r.d)) > 0.3 * gl) {
                    oct_decode(nb[i], ng);
                    double cs = dot3(g, ng) / gl;
                    errs[nerr++] = acos(cs > 1 ? 1 : cs < -1 ? -1 : cs) * 180.0 / 3.14159265358979;
                    double ab[3] = { ref[who].b[0] - ref[who].a[0], ref[who].b[1] - ref[who].a[1], ref[who].b[2] - ref[who].a[2] };
                    ends += ref[who].flat && fabs(dot3(g, ab)) > 0.999 * gl * sqrt(dot3(ab, ab));
                }
            }
        }
    }
    qsort(errs, (size_t)nerr, sizeof(double), cmp_double);
    double p50 = nerr ? errs[nerr / 2] : 0, p99 = nerr ? errs[(nerr * 99) / 100] : 0;
    printf("    %d pixels covered, %d clear (by batch %d %d %d %d %d %d); the farthest %.4f px from the cones, %.4f px outside; normals over %d (%d on flat ends): median %.3f, 99th %.3f degrees\n",
           covered, judged, per_key[0], per_key[1], per_key[2], per_key[3], per_key[4], per_key[5], worst, margin_worst, nerr, ends, p50, p99);
    EXPECT_EQ(0, bad);
    EXPECT_GT(covered, 2000);
    EXPECT_GT(judged, covered * 3 / 4);
    for (int k = 0; k < NB; ++k) EXPECT_GT(per_key[k], 40);
    EXPECT_GT(ends, 30);
    EXPECT_LT(p50, 0.2);
    EXPECT_LT(p99, 1.0);
    free(errs);

    /* Picks: near each end of the first cylinder (its nearer point's
       attribute), and on the long line in pixels */
    for (int end = 0; end < 2; ++end) {
        const cone_ref_t* q = &ref[0];
        double s = end ? 0.85 : 0.15, p[3];
        for (int k = 0; k < 3; ++k) p[k] = q->a[k] + (q->b[k] - q->a[k]) * s;
        uint32_t px = (uint32_t)((p[0] / -p[2] / (c.tan_half * c.aspect) * 0.5 + 0.5) * W);
        uint32_t py = (uint32_t)((0.5 - p[1] / -p[2] / c.tan_half * 0.5) * H);
        md_render_pick_t pk;
        ASSERT_TRUE(f_pick(&fx, px, py, &pk));
        EXPECT_EQ(60u, (unsigned)pk.key);
        EXPECT_EQ(0u, pk.element);
        EXPECT_EQ((uint32_t)end, pk.attr);
    }
    {
        const cone_ref_t* q = &ref[3 * 2 + 3 * 3];      /* batch 4's first */
        double p[3];
        for (int k = 0; k < 3; ++k) p[k] = q->a[k] + (q->b[k] - q->a[k]) * 0.7;
        double sx = (p[0] / -p[2] / (c.tan_half * c.aspect) * 0.5 + 0.5) * W, sy = (0.5 - p[1] / -p[2] / c.tan_half * 0.5) * H;
        md_render_pick_t pk;
        ASSERT_TRUE(f_pick(&fx, (uint32_t)sx, (uint32_t)sy, &pk));
        EXPECT_EQ(64u, (unsigned)pk.key);
        EXPECT_EQ(0u, pk.element);
    }

    /* Refused: shaped and dashed, tapered in pixels, a negative radius in pixels */
    for (int k = 0; k < 3; ++k) {
        md_render_batch_t x = b[k == 0 ? 0 : k == 1 ? 4 : 5];
        if (k == 0) { x.style.capsules.dash_length = 0.3f; x.style.capsules.gap_length = 0.2f; }
        if (k == 1) { x.style.capsules.tapered = true; x.style.capsules.end_radius = 0.1f; }
        if (k == 2) x.style.capsules.radius_px = -1.0f;
        md_render_frame_t fr = frame_of(W, H, cam, &x, 1);
        EXPECT_FALSE(md_render_view_draw(fx.gfx, fx.view, &fr, NULL));
    }
    free(id); free(dp); free(nb);
    f_close(&fx);
}

/* ---- Triangles ------------------------------------------------------------------ */

/* An icosphere: the icosahedron's faces split in four `levels` times, the new
   corners pushed out onto the unit sphere; counter-clockwise from outside */
typedef struct { float* xyz; uint32_t nv, cap_v; uint32_t* tri; uint32_t nt; } ico_t;

static uint32_t ico_mid(ico_t* m, uint32_t a, uint32_t b) {
    float p[3];
    for (int k = 0; k < 3; ++k) p[k] = 0.5f * (m->xyz[3 * a + k] + m->xyz[3 * b + k]);
    float l = sqrtf(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
    for (int k = 0; k < 3; ++k) p[k] /= l;
    for (uint32_t i = 0; i < m->nv; ++i) {
        if (fabsf(m->xyz[3 * i] - p[0]) < 1e-6f && fabsf(m->xyz[3 * i + 1] - p[1]) < 1e-6f && fabsf(m->xyz[3 * i + 2] - p[2]) < 1e-6f) return i;
    }
    for (int k = 0; k < 3; ++k) m->xyz[3 * m->nv + k] = p[k];
    return m->nv++;
}

static ico_t ico_make(int levels) {
    const float t = (1.0f + sqrtf(5.0f)) / 2.0f;
    static const float base[12][3] = { {-1, 0, 0}, {1, 0, 0}, {-1, 0, 0}, {1, 0, 0}, {0, -1, 0}, {0, 1, 0}, {0, -1, 0}, {0, 1, 0}, {0, 0, -1}, {0, 0, 1}, {0, 0, -1}, {0, 0, 1} };
    static const uint32_t faces[20][3] = { {0, 11, 5}, {0, 5, 1}, {0, 1, 7}, {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4}, {11, 10, 2}, {10, 7, 6}, {7, 1, 8},
                                           {3, 9, 4}, {3, 4, 2}, {3, 2, 6}, {3, 6, 8}, {3, 8, 9}, {4, 9, 5}, {2, 4, 11}, {6, 2, 10}, {8, 6, 7}, {9, 8, 1} };
    (void)base;
    ico_t m;
    uint32_t nt = 20;
    for (int l = 0; l < levels; ++l) nt *= 4;
    m.cap_v = nt * 3;
    m.xyz = malloc(m.cap_v * 3 * sizeof(float));
    m.tri = malloc(nt * 3 * sizeof(uint32_t));
    const float v12[12][3] = { {-1, t, 0}, {1, t, 0}, {-1, -t, 0}, {1, -t, 0}, {0, -1, t}, {0, 1, t}, {0, -1, -t}, {0, 1, -t}, {t, 0, -1}, {t, 0, 1}, {-t, 0, -1}, {-t, 0, 1} };
    m.nv = 12;
    for (int i = 0; i < 12; ++i) {
        float l = sqrtf(v12[i][0] * v12[i][0] + v12[i][1] * v12[i][1] + v12[i][2] * v12[i][2]);
        for (int k = 0; k < 3; ++k) m.xyz[3 * i + k] = v12[i][k] / l;
    }
    memcpy(m.tri, faces, sizeof(faces));
    m.nt = 20;
    for (int l = 0; l < levels; ++l) {
        uint32_t* nt2 = malloc(m.nt * 4 * 3 * sizeof(uint32_t));
        for (uint32_t f = 0; f < m.nt; ++f) {
            uint32_t a = m.tri[3 * f], b = m.tri[3 * f + 1], c = m.tri[3 * f + 2];
            uint32_t ab = ico_mid(&m, a, b), bc = ico_mid(&m, b, c), ca = ico_mid(&m, c, a);
            uint32_t q[12] = { a, ab, ca, b, bc, ab, c, ca, bc, ab, bc, ca };
            memcpy(nt2 + 12 * f, q, sizeof(q));
        }
        free(m.tri);
        m.tri = nt2;
        m.nt *= 4;
    }
    return m;
}

typedef struct {
    double   q[3][3];                  /* view space (the camera is the identity) */
    double   n[3][3];                  /* the corners' normals; flat: none */
    bool     smooth;
    uint32_t col[3];                   /* the corners' colours */
    float    sharp;
    uint32_t slot, linear, attr[3];
} tri_ref_t;

/* Moller-Trumbore, double: t > 0 and the weights (1 - u - v, u, v) */
static bool tri_ref_hit(const tri_ref_t* k, ray_t r, double* t, double w[3]) {
    double e1[3], e2[3], pv[3], tv[3], qv[3];
    for (int i = 0; i < 3; ++i) { e1[i] = k->q[1][i] - k->q[0][i]; e2[i] = k->q[2][i] - k->q[0][i]; tv[i] = r.o[i] - k->q[0][i]; }
    pv[0] = r.d[1] * e2[2] - r.d[2] * e2[1]; pv[1] = r.d[2] * e2[0] - r.d[0] * e2[2]; pv[2] = r.d[0] * e2[1] - r.d[1] * e2[0];
    double det = dot3(e1, pv);
    if (fabs(det) < 1e-14) return false;
    double u = dot3(tv, pv) / det;
    qv[0] = tv[1] * e1[2] - tv[2] * e1[1]; qv[1] = tv[2] * e1[0] - tv[0] * e1[2]; qv[2] = tv[0] * e1[1] - tv[1] * e1[0];
    double v = dot3(r.d, qv) / det;
    if (u < 0 || v < 0 || u + v > 1) return false;
    *t = dot3(e2, qv) / det;
    w[0] = 1 - u - v; w[1] = u; w[2] = v;
    return *t > 0;
}

/* The view depth of the plane of k where the ray meets it */
static double tri_ref_plane_depth(const tri_ref_t* k, ray_t r) {
    double e1[3], e2[3], n[3], a[3];
    for (int i = 0; i < 3; ++i) { e1[i] = k->q[1][i] - k->q[0][i]; e2[i] = k->q[2][i] - k->q[0][i]; a[i] = k->q[0][i] - r.o[i]; }
    n[0] = e1[1] * e2[2] - e1[2] * e2[1]; n[1] = e1[2] * e2[0] - e1[0] * e2[2]; n[2] = e1[0] * e2[1] - e1[1] * e2[0];
    const double t = dot3(a, n) / dot3(r.d, n);
    return -(r.o[2] + r.d[2] * t);
}

/* The nearest hit along a ray: its triangle (-1 none), t and weights */
static int tri_ref_cast(const tri_ref_t* refs, int n, ray_t r, double* t, double w[3]) {
    int best = -1;
    double tb = 1e30, wb[3] = {0};
    for (int k = 0; k < n; ++k) {
        double tk, wk[3];
        if (tri_ref_hit(&refs[k], r, &tk, wk) && tk < tb) { tb = tk; best = k; memcpy(wb, wk, sizeof(wb)); }
    }
    *t = tb;
    memcpy(w, wb, sizeof(wb));
    return best;
}

UTEST(render, triangles_match_their_mesh) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 192, H = 144;
    cam_t c = { .tan_half = 0.4f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);

    /* Batch 0: an icosphere, its points and normals float4 (as md_gto_iso's
       meshes), indexed, smooth, marked (state 0 on every corner); batch 1:
       the back half of another, open toward the eye (its inside, back faces
       with outward normals, turned to the eye); batch 2: a flat tetrahedron
       of corners coloured red, green and blue, sharp (the nearest corner's),
       twice (the second instance turned and moved); batch 3: the same
       blended (sharpness 0); batch 4: a floor of two triangles reaching
       behind the eye (clipped at the near plane) */
    ico_t s = ico_make(2);
    const float c0[3] = { -2.6f, 1.0f, -14.0f }, r0 = 2.0f;
    const float c1[3] = {  2.8f, 1.2f, -13.0f }, r1 = 1.8f;
    float* pos0 = malloc(s.nv * 16); float* nrm0 = malloc(s.nv * 16);
    float* pos1 = malloc(s.nv * 12); float* nrm1 = malloc(s.nv * 12);
    for (uint32_t i = 0; i < s.nv; ++i) {
        for (int k = 0; k < 3; ++k) {
            pos0[4 * i + k] = c0[k] + r0 * s.xyz[3 * i + k]; nrm0[4 * i + k] = s.xyz[3 * i + k];
            pos1[3 * i + k] = c1[k] + r1 * s.xyz[3 * i + k]; nrm1[3 * i + k] = s.xyz[3 * i + k];
        }
        pos0[4 * i + 3] = 1.0f; nrm0[4 * i + 3] = 0.25f;     /* w unread */
    }
    uint32_t* back = malloc(s.nt * 12);
    uint32_t nback = 0;
    for (uint32_t f = 0; f < s.nt; ++f) {
        bool behind = true;
        for (int k = 0; k < 3; ++k) behind = behind && s.xyz[3 * s.tri[3 * f + k] + 2] <= 0.05f;
        if (behind) { memcpy(back + 3 * nback, s.tri + 3 * f, 12); ++nback; }
    }
    const float tet[4][3] = { { -1.6f, -2.6f, -11.0f }, { 0.4f, -2.2f, -12.5f }, { -0.8f, -0.6f, -12.0f }, { -0.4f, -2.0f, -10.0f } };
    const uint32_t tet_idx[12] = { 0, 1, 2,  0, 3, 1,  1, 3, 2,  2, 3, 0 };
    const uint32_t tet_col[4] = { 0xFF2020E0u, 0xFF20E020u, 0xFFE02020u, 0xFF20E0E0u };
    const float floor_[4][3] = { { -6.0f, -4.0f, 3.0f }, { 6.0f, -4.0f, 3.0f }, { 6.0f, -4.0f, -40.0f }, { -6.0f, -4.0f, -40.0f } };
    const uint32_t floor_idx[6] = { 0, 1, 2,  0, 2, 3 };
    float xf[32] = { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1 };
    {   /* turned 40 degrees about z through the tetrahedron, moved right and back */
        const double a = 40 * 3.14159265358979 / 180, ctr[3] = { -0.6, -1.85, -11.4 }, mv[3] = { 3.2, -0.2, -1.5 };
        float m[9] = { (float)cos(a), (float)sin(a), 0, (float)-sin(a), (float)cos(a), 0, 0, 0, 1 };
        for (int i = 0; i < 9; ++i) xf[16 + 4 * (i / 3) + i % 3] = m[i];
        for (int i = 0; i < 3; ++i) xf[28 + i] = (float)(ctr[i] + mv[i] - (m[i] * ctr[0] + m[3 + i] * ctr[1] + m[6 + i] * ctr[2]));
    }
    uint8_t* marks0 = malloc(s.nv);
    memset(marks0, MD_RENDER_MARK_STATE0, s.nv);

    enum { NB = 5 };
    md_render_batch_t b[NB];
    memset(b, 0, sizeof(b));
    for (int k = 0; k < NB; ++k) { b[k].key = 80u + (uint32_t)k; b[k].kind = MD_RENDER_TRIANGLES; b[k].color.mode = MD_RENDER_COLOR_UNIFORM; }
    b[0].count = s.nt; b[0].points.count = s.nv;
    b[0].points.position = f_buf(&fx, pos0, s.nv * 16); b[0].points.stride = 16;
    b[0].index = f_buf(&fx, s.tri, s.nt * 12);
    b[0].style.triangles.normal = f_buf(&fx, nrm0, s.nv * 16); b[0].style.triangles.normal_stride = 16;
    b[0].points.marks.data = f_buf(&fx, marks0, s.nv);
    b[0].color.uniform = 0xFF3070D0u;
    b[1].count = nback; b[1].points.count = s.nv;
    b[1].points.position = f_buf(&fx, pos1, s.nv * 12);
    b[1].index = f_buf(&fx, back, nback * 12);
    b[1].style.triangles.normal = f_buf(&fx, nrm1, s.nv * 12);
    b[1].color.uniform = 0xFF40C0F0u;
    md_gpu_addr_t TP = f_buf(&fx, tet, sizeof(tet)), TI = f_buf(&fx, tet_idx, sizeof(tet_idx)), TC = f_buf(&fx, tet_col, sizeof(tet_col));
    for (int k = 2; k < 4; ++k) {
        b[k].count = 4; b[k].points.count = 4; b[k].points.position = TP; b[k].index = TI;
        b[k].points.color.data = TC; b[k].color.mode = MD_RENDER_COLOR_POINTS;
    }
    b[2].color.sharpness = 1.0f; b[2].transform = xf; b[2].transform_count = 2;
    b[3].color.sharpness = 0.0f;
    {   /* the blended one beside the sharp one's first instance */
        static float xf3[16] = { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0,3.4f,0,1 };
        b[3].transform = xf3; b[3].transform_count = 1;
    }
    b[4].count = 2; b[4].points.count = 4; b[4].points.position = f_buf(&fx, floor_, sizeof(floor_)); b[4].index = f_buf(&fx, floor_idx, sizeof(floor_idx));
    b[4].color.uniform = 0xFF909090u;

    /* The references, view space (the camera at the origin looking down -z) */
    int nref = 0, cap = (int)(s.nt + nback + 4 * 3 + 2);
    tri_ref_t* ref = calloc((size_t)cap, sizeof(tri_ref_t));
    for (int k = 0; k < NB; ++k) {
        const uint32_t ninst = b[k].transform_count ? b[k].transform_count : 1;
        for (uint32_t in = 0; in < ninst; ++in) {
            const float* m = b[k].transform ? b[k].transform + 16 * in : xf;
            for (uint32_t e = 0; e < b[k].count; ++e) {
                tri_ref_t* q = &ref[nref++];
                q->slot = (uint32_t)k; q->linear = in * b[k].count + e;
                q->smooth = k <= 1; q->sharp = b[k].color.sharpness;
                for (int j = 0; j < 3; ++j) {
                    uint32_t pi = k == 0 ? s.tri[3 * e + j] : k == 1 ? back[3 * e + j] : k <= 3 ? tet_idx[3 * e + j] : floor_idx[3 * e + j];
                    const float* pp = k == 0 ? pos0 + 4 * pi : k == 1 ? pos1 + 3 * pi : k <= 3 ? tet[pi] : floor_[pi];
                    for (int i = 0; i < 3; ++i) q->q[j][i] = (double)m[i] * pp[0] + (double)m[4 + i] * pp[1] + (double)m[8 + i] * pp[2] + m[12 + i];
                    if (k <= 1) for (int i = 0; i < 3; ++i) q->n[j][i] = s.xyz[3 * pi + i];
                    q->col[j]  = k == 0 ? b[0].color.uniform : k == 1 ? b[1].color.uniform : k <= 3 ? tet_col[pi] : b[4].color.uniform;
                    q->attr[j] = pi;
                }
            }
        }
    }

    md_render_frame_t f = frame_of(W, H, cam, b, NB);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_render_targets_t tg = md_render_view_targets(fx.view);
    uint32_t* id = malloc(W * H * 8);
    float*    dp = malloc(W * H * 4);
    uint32_t* nb = malloc(W * H * 4);
    uint32_t* cl = malloc(W * H * 4);
    uint32_t* mk = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, tg.id, id, W * H * 8) && f_read(&fx, tg.depth, dp, W * H * 4) && f_read(&fx, tg.normal, nb, W * H * 4) &&
                f_read(&fx, tg.color, cl, W * H * 4) && f_read(&fx, tg.mask, mk, W * H * 4));

    int bad = 0, sure = 0, per_slot[NB] = {0}, nerr = 0, backs = 0, marked = 0, sharp_ok = 0, blend_ok = 0;
    double worst_depth = 0, worst_col = 0;
    double* errs = malloc(W * H * sizeof(double));
    const double pxd = 2.0 * c.tan_half / H;
    for (uint32_t y = 0; y < H; ++y) {
        for (uint32_t x = 0; x < W; ++x) {
            const uint32_t i = y * W + x;
            /* sure: the centre's triangle (or none) is that of four rays 0.05 px about it too */
            double t, w[3];
            ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
            int k0 = tri_ref_cast(ref, nref, r, &t, w);
            bool agree = true;
            static const double off[4][2] = { { 0.05, 0 }, { -0.05, 0 }, { 0, 0.05 }, { 0, -0.05 } };
            for (int o = 0; o < 4 && agree; ++o) {
                double to, wo[3];
                agree = tri_ref_cast(ref, nref, pixel_ray(&c, W, H, x + 0.5 + off[o][0], y + 0.5 + off[o][1]), &to, wo) == k0;
            }
            if (!agree) continue;
            sure++;
            const uint32_t iy = id[2 * i + 1];
            if (k0 < 0) {
                if (iy != 0) { bad++; if (bad < 8) printf("    pixel (%u, %u): covered, no triangle there\n", x, y); }
                continue;
            }
            const tri_ref_t* q = &ref[k0];
            if (iy == 0 || (iy >> 20) - 1u != q->slot || id[2 * i] != q->linear) {
                bad++; if (bad < 8) printf("    pixel (%u, %u): batch %d element %u, expected %u, %u\n", x, y, iy ? (int)(iy >> 20) - 1 : -1, id[2 * i], q->slot, q->linear);
                continue;
            }
            per_slot[q->slot]++;
            /* depth: the raster's own, within a hundredth of a pixel's depth step at it */
            const double zv = -c.n / dp[i], tp = zv / r.d[2];
            const double dz = fabs(tp - t) * fabs(r.d[2]);
            double tol = 1e-5 * -zv;                                   /* far more than a float depth's step there */
            /* and, as every raster snaps the corners to its sub-pixel grid (a 256th of a pixel: Vulkan's
               subPixelPrecisionBits, 8 on an RTX 3080 and a UHD 770, and taken as the same on Metal), the plane's
               depth over that step. Without it an RTX 3080 failed 726 pixels, the worst 12 times the 1e-5 alone,
               at the depth of the plane 0.003 px away; an M4's were a thousandth of a pixel away */
            {
                const double zx = tri_ref_plane_depth(q, pixel_ray(&c, W, H, x + 1.0, y + 0.5)) - tri_ref_plane_depth(q, pixel_ray(&c, W, H, x, y + 0.5));
                const double zy = tri_ref_plane_depth(q, pixel_ray(&c, W, H, x + 0.5, y + 1.0)) - tri_ref_plane_depth(q, pixel_ray(&c, W, H, x + 0.5, y));
                tol += fmax(fabs(zx), fabs(zy)) / 256.0;
            }
            worst_depth = fmax(worst_depth, dz / tol);
            if (dz > tol) { bad++; if (bad < 8) printf("    pixel (%u, %u): depth %.6f against %.6f\n", x, y, -zv, t * -r.d[2]); continue; }
            /* the normal: by the weights (smooth) or the plane's, facing the eye */
            double n[3] = {0, 0, 0};
            if (q->smooth) {
                for (int j = 0; j < 3; ++j) for (int a = 0; a < 3; ++a) n[a] += w[j] * q->n[j][a];
            } else {
                double e1[3], e2[3];
                for (int a = 0; a < 3; ++a) { e1[a] = q->q[1][a] - q->q[0][a]; e2[a] = q->q[2][a] - q->q[0][a]; }
                n[0] = e1[1] * e2[2] - e1[2] * e2[1]; n[1] = e1[2] * e2[0] - e1[0] * e2[2]; n[2] = e1[0] * e2[1] - e1[1] * e2[0];
            }
            double nl = sqrt(dot3(n, n));
            for (int a = 0; a < 3; ++a) n[a] /= nl;
            if (dot3(n, r.d) > 0) { for (int a = 0; a < 3; ++a) n[a] = -n[a]; backs += q->slot == 1; }
            double ng[3];
            oct_decode(nb[i], ng);
            double cs = dot3(n, ng);
            errs[nerr++] = acos(cs > 1 ? 1 : cs < -1 ? -1 : cs) * 180.0 / 3.14159265358979;
            /* the colour: the nearest corner's (sharp, clear of a tie) or the blend */
            double ws[3] = { w[0], w[1], w[2] };
            int km = w[1] > w[0] ? (w[2] > w[1] ? 2 : 1) : (w[2] > w[0] ? 2 : 0);
            double second = 0;
            for (int j = 0; j < 3; ++j) if (j != km) second = fmax(second, w[j]);
            if (q->sharp >= 1.0f) {
                if (w[km] - second < 0.03) continue;
                for (int j = 0; j < 3; ++j) ws[j] = j == km ? 1 : 0;
            }
            double ce = 0;
            for (int ch = 0; ch < 3; ++ch) {
                double e = 0;
                for (int j = 0; j < 3; ++j) e += ws[j] * ((q->col[j] >> (8 * ch)) & 0xFF);
                ce = fmax(ce, fabs(e - ((cl[i] >> (8 * ch)) & 0xFF)));
            }
            worst_col = fmax(worst_col, ce);
            if (ce > 2.5) { bad++; if (bad < 8) printf("    pixel (%u, %u): colour %08x, expected another (%.1f off)\n", x, y, cl[i], ce); continue; }
            sharp_ok += q->sharp >= 1.0f;
            blend_ok += q->sharp < 1.0f && q->slot == 3;
            /* the mask: batch 0's every corner in state 0, visible */
            if (q->slot == 0) marked += (mk[i] & 0xFF) >= 128;
        }
    }
    qsort(errs, (size_t)nerr, sizeof(double), cmp_double);
    const double p50 = nerr ? errs[nerr / 2] : 0, p99 = nerr ? errs[(nerr * 99) / 100] : 0;
    printf("    %d pixels sure (by batch %d %d %d %d %d), %d of the bowl's from behind; depth at most %.3f of its tolerance, colour %.2f off; normals median %.4f, 99th %.4f degrees; %d sharp, %d blended, %d marked\n",
           sure, per_slot[0], per_slot[1], per_slot[2], per_slot[3], per_slot[4], backs, worst_depth, worst_col, p50, p99, sharp_ok, blend_ok, marked);
    EXPECT_EQ(0, bad);
    for (int k = 0; k < NB; ++k) EXPECT_GT(per_slot[k], 100);
    EXPECT_GT(backs, 100);
    EXPECT_GT(sharp_ok, 100);
    EXPECT_GT(blend_ok, 100);
    EXPECT_EQ(per_slot[0], marked);
    EXPECT_LT(p50, 0.05);
    EXPECT_LT(p99, 0.5);
    free(errs);

    /* A pick on the tetrahedron's second instance: its batch, instance, face
       and the corner of the largest weight */
    bool picked = false;
    for (int k = 0; k < nref; ++k) {
        if (ref[k].slot != 2 || ref[k].linear < 4) continue;
        double ctr[3];
        for (int a = 0; a < 3; ++a) ctr[a] = (0.6 * ref[k].q[0][a] + 0.2 * ref[k].q[1][a] + 0.2 * ref[k].q[2][a]);
        const uint32_t px = (uint32_t)((ctr[0] / -ctr[2] / (c.tan_half * c.aspect) * 0.5 + 0.5) * W);
        const uint32_t py = (uint32_t)((0.5 - ctr[1] / -ctr[2] / c.tan_half * 0.5) * H);
        double t, w[3];
        int kh = tri_ref_cast(ref, nref, pixel_ray(&c, W, H, px + 0.5, py + 0.5), &t, w);
        if (kh != k) continue;      /* that face hidden there: the next */
        md_render_pick_t pk;
        ASSERT_TRUE(f_pick(&fx, px, py, &pk));
        int km = w[1] > w[0] ? (w[2] > w[1] ? 2 : 1) : (w[2] > w[0] ? 2 : 0);
        EXPECT_EQ(82u, (unsigned)pk.key);
        EXPECT_EQ(1u, pk.instance);
        EXPECT_EQ(ref[k].linear - 4u, pk.element);
        EXPECT_EQ(ref[k].attr[km], pk.attr);
        EXPECT_NEAR(t * -pixel_ray(&c, W, H, px + 0.5, py + 0.5).d[2], (double)-pk.position[2], 1e-3);
        picked = true;
        break;
    }
    EXPECT_TRUE(picked);

    /* Motion: the blended tetrahedron's corners given velocities of a
       turning about its centre and a drift, so the motion at a point is the
       field's there, through its corners by the weights. A raster at time 1
       after one at 0 (its positions as they were: the velocity alone says
       where it was) */
    {
        const double om[3] = { 0.3, -0.2, 0.5 }, v0[3] = { 0.4, 0.1, -0.3 }, cc[3] = { -0.6, -1.85, -11.4 };
        uint32_t pv[8];
        for (int j = 0; j < 4; ++j) {
            double d[3] = { tet[j][0] - cc[0], tet[j][1] - cc[1], tet[j][2] - cc[2] };
            float vj[3] = { (float)(om[1] * d[2] - om[2] * d[1] + v0[0]), (float)(om[2] * d[0] - om[0] * d[2] + v0[1]), (float)(om[0] * d[1] - om[1] * d[0] + v0[2]) };
            md_render_pack_velocity(vj, pv + 2 * j);
        }
        b[3].points.velocity = f_buf(&fx, pv, sizeof(pv));
        f = frame_of(W, H, cam, b, NB);
        f.time = 0.0;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        f.time = 1.0;
        f.content[MD_RENDER_CONTENT_GEOMETRY]++;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        uint32_t* mo = malloc(W * H * 4);
        ASSERT_TRUE(f_read(&fx, tg.motion, mo, W * H * 4) && f_read(&fx, tg.id, id, W * H * 8));
        int moved = 0, still = 0, mbad = 0;
        double mworst = 0, still_most = 0;
        for (uint32_t y = 0; y < H; ++y) {
            for (uint32_t x = 0; x < W; ++x) {
                const uint32_t i = y * W + x;
                if (id[2 * i + 1] == 0) continue;
                double t, w[3];
                ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
                int k = tri_ref_cast(ref, nref, r, &t, w);
                if (k < 0 || (id[2 * i + 1] >> 20) - 1u != ref[k].slot || id[2 * i] != ref[k].linear) continue;
                const double mx = half_bits_to_float(mo[i] & 0xFFFFu), my = half_bits_to_float(mo[i] >> 16);
                if (ref[k].slot != 3) { still += motion_still(mx, my); still_most = fmax(still_most, fmax(fabs(mx), fabs(my))); continue; }
                /* the hit point, the field there (the batch's transform: a move up by 3.4) */
                double P[3] = { r.o[0] + r.d[0] * t, r.o[1] + r.d[1] * t, r.o[2] + r.d[2] * t };
                double d[3] = { P[0] - cc[0], P[1] - 3.4 - cc[1], P[2] - cc[2] };
                double v[3] = { om[1] * d[2] - om[2] * d[1] + v0[0], om[2] * d[0] - om[0] * d[2] + v0[1], om[0] * d[1] - om[1] * d[0] + v0[2] };
                double Q[3] = { P[0] - v[0], P[1] - v[1], P[2] - v[2] };
                double ex = ((P[0] / -P[2] - Q[0] / -Q[2]) / (c.tan_half * c.aspect)) * 0.5 * W;
                double ey = -((P[1] / -P[2] - Q[1] / -Q[2]) / c.tan_half) * 0.5 * H;
                double e = fmax(fabs(ex - mx), fabs(ey - my));
                mworst = fmax(mworst, e);
                if (e > 0.02 + 0.002 * fmax(fabs(ex), fabs(ey))) { mbad++; if (mbad < 6) printf("    pixel (%u, %u): motion (%.3f, %.3f), expected (%.3f, %.3f)\n", x, y, mx, my, ex, ey); }
                moved++;
            }
        }
        printf("    motion: %d pixels moving, at most %.4f px off; %d still, at most %.2g px\n", moved, mworst, still, still_most);
        EXPECT_EQ(0, mbad);
        EXPECT_GT(moved, 100);
        EXPECT_GT(still, 1000);
        free(mo);
    }

    /* Refused: a fade, a normal stride not of whole floats */
    for (int k = 0; k < 2; ++k) {
        md_render_batch_t x = b[0];
        if (k == 0) { x.fade.mode = MD_RENDER_FADE_SHRINK; x.fade.out[0] = 10.0f; x.fade.out[1] = 5.0f; }
        if (k == 1) x.style.triangles.normal_stride = 14;
        md_render_frame_t fr = frame_of(W, H, cam, &x, 1);
        EXPECT_FALSE(md_render_view_draw(fx.gfx, fx.view, &fr, NULL));
    }
    (void)pxd;
    free(id); free(dp); free(nb); free(cl); free(mk); free(ref);
    free(pos0); free(nrm0); free(pos1); free(nrm1); free(back); free(marks0); free(s.xyz); free(s.tri);
    f_close(&fx);
}

/* Triangles coloured by a value per point (COLOR_VALUES): a quad facing the eye at an angle, its value x + 0.35 y (its
   isolines slanted, so they pass the pixels at every distance), through a map of three colours. First without
   isolines: every pixel the map's colour of the value at its hit, interpolated in the entries' bytes. Then the same
   frame with two isolines and the transient one, nothing else changed (a change of appearance alone, which must
   resolve again): every pixel the map's colour with the lines painted over it as md_compose paints them (a dark core
   with a light rim, the transient line light with a dark rim; a line's coverage at d pixels saturate(w / 2 + 1 / 2 -
   d), its rim's of a width 2 more), d = |f - u| / g, g the value's change from the pixel to the next across and down
   where the reference's own rays meet the quad's plane. And refused: values without a map, a map of one entry, too
   many isolines. */
#define VAL_SLANT 0.35
static double quad_value_on_plane(ray_t r, const double p0[3], const double n[3]) {
    double a[3] = { p0[0] - r.o[0], p0[1] - r.o[1], p0[2] - r.o[2] };
    const double t = dot3(a, n) / dot3(r.d, n);
    return r.o[0] + r.d[0] * t + VAL_SLANT * (r.o[1] + r.d[1] * t);
}

static double line_cover(double d, double w) { const double c = 0.5 * w + 0.5 - d; return c < 0 ? 0 : c > 1 ? 1 : c; }

UTEST(render, triangles_coloured_by_values) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 160, H = 120;
    cam_t c = { .tan_half = 0.4f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);

    /* the quad, turned 30 degrees about y (its depth changes across it, so the change per pixel does) */
    const double ang = 30.0 * 3.14159265358979 / 180.0;
    float pos[4][3], val[4];
    const double qx[4] = { -3, 3, 3, -3 }, qy[4] = { -2, -2, 2, 2 };
    for (int i = 0; i < 4; ++i) {
        pos[i][0] = (float)(qx[i] * cos(ang));
        pos[i][1] = (float)qy[i];
        pos[i][2] = (float)(-10.0 - qx[i] * sin(ang));
        val[i]    = (float)(pos[i][0] + VAL_SLANT * pos[i][1]);
    }
    const uint32_t idx[6] = { 0, 1, 2,  0, 2, 3 };
    const uint32_t map[3] = { 0xFF2040E0u, 0xFFF0F0F0u, 0xFFE04020u };   /* RGBA8: entry 0 at range[0] */
    const float lo = -2.6f, hi = 2.6f;
    double p0[3] = { pos[0][0], pos[0][1], pos[0][2] }, e1[3], e2[3], n[3];
    for (int a = 0; a < 3; ++a) { e1[a] = pos[1][a] - pos[0][a]; e2[a] = pos[3][a] - pos[0][a]; }
    n[0] = e1[1] * e2[2] - e1[2] * e2[1]; n[1] = e1[2] * e2[0] - e1[0] * e2[2]; n[2] = e1[0] * e2[1] - e1[1] * e2[0];

    md_render_batch_t b;
    memset(&b, 0, sizeof(b));
    b.key = 300; b.kind = MD_RENDER_TRIANGLES; b.count = 2;
    b.points.count = 4; b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.index = f_buf(&fx, idx, sizeof(idx));
    b.color.mode = MD_RENDER_COLOR_VALUES;
    b.color.values.value = f_buf(&fx, val, sizeof(val));
    b.color.values.map = f_buf(&fx, map, sizeof(map));
    b.color.values.map_count = 3;
    b.color.values.range[0] = lo; b.color.values.range[1] = hi;

    const float lines[2] = { -1.0f, 0.5f }, hover = 1.7f, width = 1.5f;
    uint32_t* cl = malloc(W * H * 4);
    uint32_t* id = malloc(W * H * 8);
    for (int run = 0; run < 2; ++run) {
        if (run == 1) {
            b.color.values.isoline_count = 2;
            b.color.values.isoline_values[0] = lines[0]; b.color.values.isoline_values[1] = lines[1];
            b.color.values.isoline_hover = true; b.color.values.isoline_hover_value = hover;
            b.color.values.isoline_width = width;
        }
        md_render_frame_t f = frame_of(W, H, cam, &b, 1);
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        md_render_targets_t tg = md_render_view_targets(fx.view);
        ASSERT_TRUE(f_read(&fx, tg.color, cl, W * H * 4) && f_read(&fx, tg.id, id, W * H * 8));
        int judged = 0, bad = 0, dark = 0, light = 0;
        double worst = 0;
        for (uint32_t y = 2; y + 2 < H; ++y) {
            for (uint32_t x = 2; x + 2 < W; ++x) {
                const uint32_t i = y * W + x;
                if (id[2 * i + 1] == 0) continue;
                /* inside the quad, clear of its edges (two pixels either side of them the quad's too) */
                bool inside = true;
                for (int dy = -2; dy <= 2 && inside; dy += 4) for (int dx = -2; dx <= 2 && inside; dx += 4)
                    inside = id[2 * ((y + dy) * W + x + dx) + 1] != 0;
                if (!inside) continue;
                const double f0 = quad_value_on_plane(pixel_ray(&c, W, H, x + 0.5, y + 0.5), p0, n);
                const double gx = quad_value_on_plane(pixel_ray(&c, W, H, x + 1.5, y + 0.5), p0, n) - f0;
                const double gy = quad_value_on_plane(pixel_ray(&c, W, H, x + 0.5, y + 1.5), p0, n) - f0;
                const double g  = sqrt(gx * gx + gy * gy);
                /* the map's colour, then the lines over it */
                double t = (f0 - lo) / (hi - lo);
                t = t < 0 ? 0 : t > 1 ? 1 : t;
                const double xm = t * 2.0;
                const int    i0 = xm >= 1.0 ? 1 : 0;
                const double u  = xm - i0;
                double e[3];
                for (int ch = 0; ch < 3; ++ch) e[ch] = ((1 - u) * ((map[i0] >> (8 * ch)) & 0xFF) + u * ((map[i0 + 1] >> (8 * ch)) & 0xFF)) / 255.0;
                if (run == 1) {
                    double core = 0, rim = 0;
                    for (int k = 0; k < 2; ++k) {
                        const double d = fabs(f0 - lines[k]) / g;
                        core = fmax(core, line_cover(d, width)); rim = fmax(rim, line_cover(d, width + 2.0));
                    }
                    const double dh = fabs(f0 - hover) / g, hc = line_cover(dh, width), hr = line_cover(dh, width + 2.0);
                    for (int ch = 0; ch < 3; ++ch) {
                        e[ch] += (0.95 - e[ch]) * rim;  e[ch] += (0.02 - e[ch]) * core;
                        e[ch] += (0.02 - e[ch]) * hr;   e[ch] += (0.95 - e[ch]) * hc;
                    }
                    dark  += core > 0.99 && hr == 0;
                    light += hc > 0.99;
                }
                double ce = 0;
                for (int ch = 0; ch < 3; ++ch) ce = fmax(ce, fabs(e[ch] * 255.0 - ((cl[i] >> (8 * ch)) & 0xFF)));
                worst = fmax(worst, ce);
                judged++;
                if (ce > 3.0) { bad++; if (bad < 8) printf("    run %d pixel (%u, %u): colour %08x, %.1f off (value %.4f, %.3f a pixel)\n", run, x, y, cl[i], ce, f0, g); }
            }
        }
        printf("    run %d: %d pixels judged, at most %.2f off; %d on a line's core, %d on the transient one's\n", run, judged, worst, dark, light);
        EXPECT_EQ(0, bad);
        EXPECT_GT(judged, 3000);
        if (run == 1) { EXPECT_GT(dark, 40); EXPECT_GT(light, 15); }   /* fully on a core: within 0.25 px of it */
    }

    /* Refused: no map, a map of one entry, more isolines than there are */
    for (int k = 0; k < 3; ++k) {
        md_render_batch_t x = b;
        if (k == 0) x.color.values.map = 0;
        if (k == 1) x.color.values.map_count = 1;
        if (k == 2) x.color.values.isoline_count = MD_RENDER_MAX_ISOLINES + 1;
        md_render_frame_t fr = frame_of(W, H, cam, &x, 1);
        EXPECT_FALSE(md_render_view_draw(fx.gfx, fx.view, &fr, NULL));
    }
    free(cl); free(id);
    f_close(&fx);
}

/* ---- Levels of detail (md_mesh_lod) ------------------------------------------------ */

/* The bumpy torus of test_mesh.h as the mesh and as its levels of detail, turned, twice its size, its values through a
   map: b[0] the mesh, b[1] the levels */
typedef struct { test_mesh_t m; md_mesh_lod_t l; float xf[16]; uint32_t map[3]; md_render_batch_t b[2]; } lod_scene_t;

static bool lod_scene(fix_t* fx, lod_scene_t* s, uint32_t nu, uint32_t nv) {
    s->m = test_mesh_make(nu, nv);
    if (!md_mesh_lod_build(&s->l, &(md_mesh_lod_desc_t){ .position = s->m.pos, .vertex_count = s->m.nv, .index = s->m.idx, .index_count = s->m.ni,
                                                         .normal = s->m.nrm, .value = s->m.val, .value_beg = -1.0f, .value_end = 1.0f }, md_get_heap_allocator())) return false;
    const double a = 0.9, ca = cos(a), sa = sin(a);
    memset(s->xf, 0, sizeof(s->xf));
    s->xf[0] = 2.0f; s->xf[5] = (float)(2 * ca); s->xf[6] = (float)(2 * sa); s->xf[9] = (float)(-2 * sa); s->xf[10] = (float)(2 * ca); s->xf[15] = 1.0f;
    s->map[0] = 0xFF2040E0u; s->map[1] = 0xFFF0F0F0u; s->map[2] = 0xFFE04020u;
    md_render_batch_t b;
    memset(&b, 0, sizeof(b));
    b.key = 70; b.kind = MD_RENDER_TRIANGLES; b.count = s->m.ni / 3;
    b.points.count = s->m.nv;
    b.points.position = f_buf(fx, s->m.pos, (size_t)s->m.nv * 12);
    b.style.triangles.normal = f_buf(fx, s->m.nrm, (size_t)s->m.nv * 12);
    b.color.mode = MD_RENDER_COLOR_VALUES;
    b.color.values.value = f_buf(fx, s->m.val, (size_t)s->m.nv * 4);
    b.color.values.map = f_buf(fx, s->map, sizeof(s->map));
    b.color.values.map_count = 3;
    b.color.values.range[0] = -1.0f; b.color.values.range[1] = 1.0f;
    b.transform = s->xf; b.transform_count = 1;
    s->b[0] = b;
    s->b[0].index = f_buf(fx, s->m.idx, (size_t)s->m.ni * 4);
    s->b[1] = b;
    s->b[1].count          = s->l.triangle_count;
    s->b[1].index          = f_buf(fx, s->l.index, (size_t)s->l.triangle_count * 12);
    s->b[1].cluster_offset = f_buf(fx, s->l.cluster_offset, ((size_t)s->l.cluster_count + 1) * 4);
    s->b[1].cluster_count  = s->l.cluster_count;
    s->b[1].style.triangles.lod = f_buf(fx, s->l.cut, s->l.cluster_count * sizeof(md_mesh_lod_cut_t));
    return true;
}

static void lod_scene_free(lod_scene_t* s) { test_mesh_free(&s->m); md_mesh_lod_free(&s->l); }

/* Meshlets (md_render_meshlets_build) against the mesh they are made of, its points moved onto their grid (what they
   decode): in hardware the same pixels to the bit (depth, colour, normal, and ids of the same triangles), through both
   phases of occlusion and the second raster's phase 1 from the set; by the compute raster (every meshlet small enough)
   the same but for a few pixels where it and the hardware differ by a rounding (an edge, a tie in depth); the grid
   within its bound of the points. Near and far, opaque and translucent (never by the compute raster). */
static void msh_corners(const md_render_meshlets_build_t* mb, uint32_t e, uint32_t out[3]) {
    const uint32_t* w = (const uint32_t*)mb->data;
    const uint32_t* h = w + 8u * (e >> 6);
    const uint32_t tw = w[mb->desc.tri_offset / 4u + h[1] + (e & 63u)];
    for (int k = 0; k < 3; ++k) out[k] = w[mb->desc.ref_offset / 4u + h[0] + ((tw >> (8 * k)) & 0xFFu)];
}
static void sort3(uint32_t v[3]) {
    uint32_t t;
    if (v[0] > v[1]) { t = v[0]; v[0] = v[1]; v[1] = t; }
    if (v[1] > v[2]) { t = v[1]; v[1] = v[2]; v[2] = t; }
    if (v[0] > v[1]) { t = v[0]; v[0] = v[1]; v[1] = t; }
}

UTEST(render, meshlets_match_their_mesh) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 480, H = 360, N = W * H;
    cam_t c = { .tan_half = 0.4f, .aspect = (float)W / H, .n = 0.1f };
    test_mesh_t m = test_mesh_make(256, 128);
    uint32_t* onrm = malloc((size_t)m.nv * 4);
    for (uint32_t i = 0; i < m.nv; ++i) onrm[i] = md_render_pack_normal(m.nrm + 3 * i);
    {   /* the octahedral normals within their bound */
        double worst = 0;
        uint32_t wi = 0;
        for (uint32_t i = 0; i < m.nv; ++i) {
            const int32_t qx = (int16_t)(onrm[i] & 0xFFFFu), qy = (int16_t)(onrm[i] >> 16);
            double u = fmax(qx / 32767.0, -1.0), w = fmax(qy / 32767.0, -1.0), z = 1.0 - fabs(u) - fabs(w);
            if (z < 0) { const double ou = u; u = (1.0 - fabs(w)) * (ou >= 0 ? 1 : -1); w = (1.0 - fabs(ou)) * (w >= 0 ? 1 : -1); }
            /* the angle by atan2 of the cross and dot products: acos near 1 would make a float normal's length (1 +- 1e-7) 0.02 degrees */
            const double* n = (const double[3]){ m.nrm[3 * i], m.nrm[3 * i + 1], m.nrm[3 * i + 2] };
            const double cx = w * n[2] - z * n[1], cy = z * n[0] - u * n[2], cz = u * n[1] - w * n[0];
            const double ang = atan2(sqrt(cx * cx + cy * cy + cz * cz), u * n[0] + w * n[1] + z * n[2]) * 180.0 / 3.14159265358979;
            if (ang > worst) { worst = ang; wi = i; }
        }
        printf("    octahedral normals: %.5f degrees off at most (point %u)\n", worst, wi);
        EXPECT_LT(worst, 0.003);
    }
    const double a = 0.9, ca = cos(a), sa = sin(a);
    float xf[16] = {0};
    xf[0] = 2.0f; xf[5] = (float)(2 * ca); xf[6] = (float)(2 * sa); xf[9] = (float)(-2 * sa); xf[10] = (float)(2 * ca); xf[15] = 1.0f;
    const uint32_t map[3] = { 0xFF2040E0u, 0xFFF0F0F0u, 0xFFE04020u };
    uint32_t *id[3], *cl[3], *nm[3]; float* d[3];
    for (int k = 0; k < 3; ++k) { id[k] = malloc(N * 8); cl[k] = malloc(N * 4); nm[k] = malloc(N * 4); d[k] = malloc(N * 4); }
    float* qpos = malloc((size_t)m.nv * 12);

    for (int pk = 0; pk < 3; ++pk) {        /* 48-bit positions and float normals; 32-bit, then 30-bit (2 free), and octahedral normals */
        const uint32_t pbits = pk == 0 ? 48u : pk == 1 ? 32u : 30u;
        md_render_meshlets_build_t mb;
        md_render_meshlets_input_t in = { .position = m.pos, .point_count = m.nv, .index = m.idx, .index_count = m.ni, .position_bits = pbits };
        ASSERT_TRUE(md_render_meshlets_build(&mb, &in, md_get_heap_allocator()));
        EXPECT_EQ(m.ni / 3, mb.triangle_count);
        EXPECT_EQ(64u * mb.desc.meshlet_count, mb.element_count);
        EXPECT_LE(mb.max_error, 0.87f * mb.desc.step + 1.0e-6f);    /* half a step's diagonal, and the decode's rounding */
        printf("    %u-bit positions: %u meshlets, %.1f triangles and %.1f vertices each, %.1f bytes a triangle, grid %.3g (%.3g at most off)\n",
               pbits, mb.desc.meshlet_count, (double)mb.triangle_count / mb.desc.meshlet_count,
               (double)mb.vertex_count / mb.desc.meshlet_count, (double)mb.bytes / mb.triangle_count, mb.desc.step, mb.max_error);
        /* every triangle in one meshlet slot, with its corners; packed, every meshlet's bits within 32 */
        {
            uint64_t sum_ref = 0, sum_msh = 0;
            uint32_t n = 0;
            for (uint32_t t = 0; t < m.ni / 3; ++t) for (int k = 0; k < 3; ++k) sum_ref += (uint64_t)m.idx[3 * t + k] * (m.idx[3 * t + k] + 7u);
            const uint32_t* w = (const uint32_t*)mb.data;
            for (uint32_t ml = 0; ml < mb.desc.meshlet_count; ++ml) {
                const uint32_t tc = (w[8 * ml + 2] >> 8) & 0xFFu, pkw = w[8 * ml + 7];
                EXPECT_LE(tc, 64u);
                EXPECT_EQ(pk ? 1u : 0u, pkw >> 31);
                if (pk) EXPECT_LE((pkw & 0xFFu) + ((pkw >> 8) & 0xFFu) + ((pkw >> 16) & 0xFFu), pbits);
                for (uint32_t t = 0; t < tc; ++t, ++n) {
                    uint32_t q[3];
                    msh_corners(&mb, 64u * ml + t, q);
                    for (int k = 0; k < 3; ++k) sum_msh += (uint64_t)q[k] * (q[k] + 7u);
                }
            }
            EXPECT_EQ(m.ni / 3, n);
            EXPECT_EQ(sum_ref, sum_msh);
            uint32_t spare_set = 0;         /* the free bits above the position's, 0 in every vertex */
            if (pk && pbits < 32u) for (uint32_t k = 0; k < mb.vertex_count; ++k) spare_set += (w[mb.desc.pos_offset / 4u + k] >> pbits) != 0u;
            EXPECT_EQ(0u, spare_set);
        }
        /* the points on the grid, as the meshlets decode them */
        for (uint32_t i = 0; i < 3 * m.nv; ++i) {
            const float lo = mb.desc.origin[i % 3], st = mb.desc.step;
            double q = floor(((double)m.pos[i] - lo) / (double)st + 0.5);
            q = q < 0.0 ? 0.0 : q > 16777215.0 ? 16777215.0 : q;
            qpos[i] = fmaf(st, (float)q, lo);
        }
        md_render_batch_t b[2];
        memset(b, 0, sizeof(b));
        b[0].key = 71; b[0].kind = MD_RENDER_TRIANGLES; b[0].count = m.ni / 3;
        b[0].points.count = m.nv;
        b[0].points.position = f_buf(&fx, qpos, (size_t)m.nv * 12);
        b[0].index = f_buf(&fx, m.idx, (size_t)m.ni * 4);
        if (pk) { b[0].style.triangles.normal = f_buf(&fx, onrm, (size_t)m.nv * 4); b[0].style.triangles.normal_oct = true; }
        else      b[0].style.triangles.normal = f_buf(&fx, m.nrm, (size_t)m.nv * 12);
        b[0].color.mode = MD_RENDER_COLOR_VALUES;
        b[0].color.values.value = f_buf(&fx, m.val, (size_t)m.nv * 4);
        b[0].color.values.map = f_buf(&fx, map, sizeof(map));
        b[0].color.values.map_count = 3;
        b[0].color.values.range[0] = -1.0f; b[0].color.values.range[1] = 1.0f;
        b[0].color.values.isoline_count = 3;
        b[0].color.values.isoline_values[0] = -0.5f; b[0].color.values.isoline_values[1] = 0.0f; b[0].color.values.isoline_values[2] = 0.5f;
        b[0].transform = xf; b[0].transform_count = 1;
        b[1] = b[0];
        b[1].index = 0; b[1].points.position = 0;
        b[1].count = mb.element_count;
        b[1].style.triangles.meshlets = mb.desc;
        b[1].style.triangles.meshlets.data = f_buf(&fx, mb.data, mb.bytes);

        const double dist[2] = { 9.0, 40.0 };
        for (int look = 0; look < 2; ++look) {
            for (int q = 0; q < 2; ++q) {
                md_render_camera_t cam = make_camera(&c);
                cam.view[12] = (float)(0.02 * dist[q]); cam.view[14] = (float)-dist[q];
                md_render_stats_t st[3];
                for (int k = 0; k < 3; ++k) {       /* the mesh; meshlets in hardware; meshlets by the compute raster where they can */
                    md_render_batch_t x = b[k ? 1 : 0];
                    x.color.transparency = look ? 0.5f : 0.0f;
                    md_render_debug_meshlet_px(k == 2 ? 64.0f : 0.0f);
                    md_render_view_t v = md_render_view_create(fx.r, "meshlets");
                    md_render_frame_t f = frame_of(W, H, cam, &x, 1);
                    ASSERT_TRUE(raster_stats(&fx, v, &f, &st[k]));
                    f.redraw = true;
                    ASSERT_TRUE(raster_stats(&fx, v, &f, &st[k]));      /* phase 1 from the first's set */
                    md_render_targets_t tg = md_render_view_targets(v);
                    ASSERT_TRUE(f_read(&fx, tg.id, id[k], N * 8) && f_read(&fx, tg.color, cl[k], N * 4) && f_read(&fx, tg.depth, d[k], N * 4) &&
                                f_read(&fx, tg.normal, nm[k], N * 4));
                    EXPECT_EQ(0u, st[k].dropped);
                    md_render_view_destroy(fx.gfx, v);
                }
                EXPECT_EQ(0u, st[1].meshlets[0]);
                EXPECT_GT(st[1].meshlets[look ? 2 : 1], 0u);
                if (!look) EXPECT_GT(st[2].meshlets[0], 0u);
                if (look)  EXPECT_EQ(0u, st[2].meshlets[0]);
                /* the mesh against the meshlets in hardware: to the bit */
                uint32_t cov = 0, diff_px = 0, diff_tri = 0;
                for (uint32_t i = 0; i < N; ++i) {
                    const bool a0 = id[0][2 * i + 1] != 0, a1 = id[1][2 * i + 1] != 0;
                    cov += a0;
                    if (a0 != a1 || memcmp(&d[0][i], &d[1][i], 4) || cl[0][i] != cl[1][i] || nm[0][i] != nm[1][i]) { ++diff_px; continue; }
                    if (!a0) continue;
                    uint32_t t0[3] = { m.idx[3 * id[0][2 * i]], m.idx[3 * id[0][2 * i] + 1], m.idx[3 * id[0][2 * i] + 2] }, t1[3];
                    msh_corners(&mb, id[1][2 * i], t1);
                    sort3(t0); sort3(t1);
                    if (memcmp(t0, t1, sizeof(t0)) || (id[0][2 * i + 1] >> 20) != (id[1][2 * i + 1] >> 20)) ++diff_tri;
                }
                /* the meshlets in hardware against the compute raster's: the same triangle, or a rounding's */
                uint32_t sw_px = 0, sw_cov = 0, sw_col = 0;
                double sw_dz = 0;
                for (uint32_t i = 0; i < N; ++i) {
                    const bool a1 = id[1][2 * i + 1] != 0, a2 = id[2][2 * i + 1] != 0;
                    if (a1 != a2) { ++sw_cov; continue; }
                    if (!a1) continue;
                    if (id[1][2 * i] != id[2][2 * i]) { ++sw_px; continue; }
                    sw_dz = fmax(sw_dz, fabs((double)d[1][i] - d[2][i]));
                    if (!near_rgba(cl[1][i], cl[2][i])) ++sw_col;
                }
                printf("    %s at %.0f: %u px covered; meshlets in hardware %u px and %u triangles off the mesh's; by the compute raster (%u of %u meshlets) "
                       "%u px of another triangle, %u covered or not, %u of another colour, depth within %.2g\n",
                       look ? "translucent" : "opaque", dist[q], cov, diff_px, diff_tri, st[2].meshlets[0], st[2].meshlets[0] + st[2].meshlets[1],
                       sw_px, sw_cov, sw_col, sw_dz);
                if (!look) EXPECT_GT(cov, N / 50);
                EXPECT_EQ(0u, diff_px);
                EXPECT_EQ(0u, diff_tri);
                EXPECT_LE(sw_px + sw_cov, cov / 500u + 2u);
                EXPECT_LE(sw_col, cov / 500u + 2u);
                EXPECT_LE(sw_dz, 2.0e-6);           /* (the hardware's plane maybe of the vertices before their snap) */
            }
        }
        md_render_meshlets_free(&mb, md_get_heap_allocator());
    }
    md_render_debug_meshlet_px(-1.0f);
    for (int k = 0; k < 3; ++k) { free(id[k]); free(cl[k]); free(nm[k]); free(d[k]); }
    free(qpos); free(onrm);
    test_mesh_free(&m);
    f_close(&fx);
}

/* Drawn at a pixel of error, the levels against the mesh itself, near to far: the same surface (its outline within a
   pixel or two, no hole), its depth and its colours all but the same, of ever fewer triangles; the cut the CPU's */
UTEST(render, mesh_lod_matches_its_mesh) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 480, H = 360, N = W * H;
    cam_t c = { .tan_half = 0.4f, .aspect = (float)W / H, .n = 0.1f };
    lod_scene_t s;
    ASSERT_TRUE(lod_scene(&fx, &s, 256, 128));
    uint32_t *id[2], *cl[2]; float* d[2];
    for (int k = 0; k < 2; ++k) { id[k] = malloc(N * 8); cl[k] = malloc(N * 4); d[k] = malloc(N * 4); }
    const double dist[4] = { 9.0, 18.0, 40.0, 110.0 };
    uint32_t last = UINT32_MAX;
    for (int q = 0; q < 4; ++q) {
        md_render_camera_t cam = make_camera(&c);
        cam.view[12] = (float)(0.02 * dist[q]); cam.view[14] = (float)-dist[q];
        md_render_stats_t st[2];
        for (int k = 0; k < 2; ++k) {
            md_render_view_t v = md_render_view_create(fx.r, k ? "levels" : "mesh");
            md_render_frame_t f = frame_of(W, H, cam, &s.b[k], 1);
            ASSERT_TRUE(raster_stats(&fx, v, &f, &st[k]));
            f.redraw = true;
            ASSERT_TRUE(raster_stats(&fx, v, &f, &st[k]));          /* phase 1 from the first's set */
            md_render_targets_t tg = md_render_view_targets(v);
            ASSERT_TRUE(f_read(&fx, tg.id, id[k], N * 8) && f_read(&fx, tg.color, cl[k], N * 4) && f_read(&fx, tg.depth, d[k], N * 4));
            EXPECT_EQ(st[k].elements, (uint64_t)st[k].hidden + st[k].outside + st[k].faded + st[k].occluded + st[k].hardware[0] + st[k].hardware[1]);
            EXPECT_EQ(st[k].dropped, 0u);
            md_render_view_destroy(fx.gfx, v);
        }
        /* the levels the CPU's cut takes: what is not faded */
        double p[3] = { -cam.view[12], 0, dist[q] }, e[3] = { p[0] / 2, 0, 0 };
        e[1] = (s.xf[5] * p[1] + s.xf[6] * p[2]) / 4; e[2] = (s.xf[9] * p[1] + s.xf[10] * p[2]) / 4;
        md_mesh_lod_view_t mv = { .eye = { (float)e[0], (float)e[1], (float)e[2] }, .scale = (float)(H / (2 * 0.4)), .znear = 1.0e-6f };
        uint32_t cut = 0;
        for (uint32_t i = 0; i < s.l.cluster_count; ++i) if (md_mesh_lod_in_cut(&s.l.cut[i], &mv, 1.0f)) cut += s.l.cluster_offset[i + 1] - s.l.cluster_offset[i];

        uint32_t both = 0, one = 0, far_edge = 0, n_off = 0;
        double dsum = 0, csum = 0, cmax = 0, gsum = 0;
        for (uint32_t y = 2; y + 2 < H; ++y) for (uint32_t x = 2; x + 2 < W; ++x) {
            const uint32_t i = y * W + x;
            const bool a0 = id[0][2 * i + 1] != 0, a1 = id[1][2 * i + 1] != 0;
            if (a0 != a1) {
                /* only by the outline: within two pixels, the mesh has both */
                one++;
                bool mixed = false;
                for (int dy = -2; dy <= 2; ++dy) for (int dx = -2; dx <= 2; ++dx) mixed |= (id[0][2 * ((y + dy) * W + x + dx) + 1] != 0) != a0;
                far_edge += !mixed;
                continue;
            }
            if (!a0) continue;
            both++;
            const double z0 = 0.1 / d[0][i], z1 = 0.1 / d[1][i];        /* infinite far plane: depth n / z */
            if (fabs(z1 / z0 - 1) > 0.01) { n_off++; continue; }       /* a fold's edge moved by a pixel */
            dsum += fabs(z1 - z0);
            double ce = 0;
            for (int ch = 0; ch < 3; ++ch) ce = fmax(ce, fabs((double)((cl[0][i] >> (8 * ch)) & 0xFF) - ((cl[1][i] >> (8 * ch)) & 0xFF)));
            csum += ce; cmax = fmax(cmax, ce);
            /* what the mesh itself changes by over a pixel: how far off an error of one may be */
            double ge = 0;
            if (id[0][2 * (i + 1) + 1] != 0)
                for (int ch = 0; ch < 3; ++ch) ge = fmax(ge, fabs((double)((cl[0][i] >> (8 * ch)) & 0xFF) - ((cl[0][i + 1] >> (8 * ch)) & 0xFF)));
            gsum += ge;
        }
        const uint32_t drawn = st[1].hardware[0] + st[1].hardware[1];
        printf("    at %5.1f: %u of %u triangles in the cut, %u drawn (the mesh %u); %u pixels, %u on one alone (%u away from the outline), %u at folds; depth %.2e off, colour %.2f (at most %.0f; the mesh's own over a pixel %.2f)\n",
               dist[q], cut, s.m.ni / 3, drawn, st[0].hardware[0] + st[0].hardware[1], both, one, far_edge, n_off, dsum / both, csum / both, cmax, gsum / both);
        EXPECT_EQ(s.l.triangle_count - st[1].faded, cut);
        EXPECT_EQ(far_edge, 0u);
        EXPECT_GT(both, 400u);
        EXPECT_LT(one, 20u + both / 10);
        EXPECT_LT(n_off, 10u + both / 25);
        EXPECT_LT(csum / both, 0.5 + 0.75 * gsum / both);
        EXPECT_LT(drawn, last);
        last = drawn;
    }
    for (int k = 0; k < 2; ++k) { free(id[k]); free(cl[k]); free(d[k]); }
    lod_scene_free(&s);
    f_close(&fx);
}

/* Moving through the levels, the visible set and both phases draw what no culling draws: a cluster leaves the cut and
   enters it from raster to raster, its parts and what replaces them each in the set or not. The triangles sharing
   their vertices, against three each. Refused: levels without their clusters */
UTEST(render, mesh_lod_culling_changes_nothing) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 320, H = 240;
    cam_t c = { .tan_half = 0.4f, .aspect = (float)W / H, .n = 0.1f };
    lod_scene_t s;
    ASSERT_TRUE(lod_scene(&fx, &s, 192, 96));
    md_render_view_t ref = md_render_view_create(fx.r, "no culling");
    md_render_debug_view(ref, MD_RENDER_DEBUG_NO_OCCLUSION | MD_RENDER_DEBUG_NO_COMPUTE_RASTER | MD_RENDER_DEBUG_TRIANGLES_UNSHARED, 0.0f);
    uint32_t occl = 0;
    uint64_t verts = 0, tris = 0;
    for (int k = 0; k < 10; ++k) {
        md_render_camera_t cam = make_camera(&c);
        const double a = 0.25 * k, dist = 6.0 * pow(1.25, k);
        cam.view[0] = (float)cos(a); cam.view[2] = (float)-sin(a); cam.view[8] = (float)sin(a); cam.view[10] = (float)cos(a);
        cam.view[14] = (float)-dist;
        md_render_frame_t f = frame_of(W, H, cam, &s.b[1], 1);
        md_render_stats_t st;
        ASSERT_TRUE(raster_stats(&fx, fx.view, &f, &st));
        EXPECT_EQ(st.elements, (uint64_t)st.hidden + st.outside + st.faded + st.occluded + st.hardware[0] + st.hardware[1]);
        occl  += st.occluded;
        verts += st.triangle_vertices;
        tris  += st.hardware[0] + st.hardware[1];
        ASSERT_TRUE(raster_stats(&fx, ref, &f, &st));
        EXPECT_EQ(0u, st.triangle_vertices);
        int covered = 0;
        EXPECT_EQ(0, compare_views(&fx, fx.view, ref, W, H, &covered));
        EXPECT_GT(covered, 100);
    }
    EXPECT_GT(occl, 0u);
    if (verts) {                            /* shared, where the device has SV_PrimitiveID: 3 a triangle without */
        printf("    %.2f vertices a triangle\n", (double)verts / (double)tris);
        EXPECT_LT(verts, 2 * tris);
    }
    md_render_batch_t x = s.b[1];
    x.cluster_offset = 0;
    md_render_frame_t fr = frame_of(W, H, make_camera(&c), &x, 1);
    EXPECT_FALSE(md_render_view_draw(fx.gfx, fx.view, &fr, NULL));
    md_render_view_destroy(fx.gfx, ref);
    lod_scene_free(&s);
    f_close(&fx);
}

/* ---- Transparency ----------------------------------------------------------------- */

static bool f_read_buf(fix_t* f, md_gpu_addr_t src, void* dst, size_t size) {
    md_gpu_mem_t rb = md_gpu_malloc(f->gfx, MD_GPU_MEM_HOST_READ, size);
    if (!rb.cpu) return false;
    bool ok = md_gpu_copy(f->gfx, rb.gpu, src, size);
    md_gpu_stream_sync(f->gfx);
    if (ok) memcpy(dst, rb.cpu, size);
    md_gpu_free(f->gfx, rb.gpu);
    return ok;
}

/* A transparent primitive of the reference: a sphere, a capsule (round caps)
   or a triangle of smooth normals; its group and its batch's colour and
   opacity */
typedef struct {
    int      kind;                     /* 0 sphere, 1 capsule, 2 triangle */
    double   a[3], b[3], r;            /* sphere: a, r; capsule: a, b, r */
    tri_ref_t tri;
    uint32_t group, color;
    double   opacity;
} tp_ref_t;

/* Its nearest hit ahead, t and the normal there (outward); false: none */
static bool tp_hit(const tp_ref_t* q, ray_t r, double* t, double n[3]) {
    if (q->kind == 0) {
        double oc[3] = { r.o[0] - q->a[0], r.o[1] - q->a[1], r.o[2] - q->a[2] };
        double b = dot3(oc, r.d), c = dot3(oc, oc) - q->r * q->r, h = b * b - c;
        if (h < 0) return false;
        *t = -b - sqrt(h);
        if (*t <= 0) return false;
        for (int i = 0; i < 3; ++i) n[i] = (r.o[i] + r.d[i] * *t - q->a[i]) / q->r;
        return true;
    }
    if (q->kind == 1) {                /* Quilez's capsule */
        double ba[3] = { q->b[0] - q->a[0], q->b[1] - q->a[1], q->b[2] - q->a[2] };
        double oa[3] = { r.o[0] - q->a[0], r.o[1] - q->a[1], r.o[2] - q->a[2] };
        double baba = dot3(ba, ba), bard = dot3(ba, r.d), baoa = dot3(ba, oa), rdoa = dot3(r.d, oa), oaoa = dot3(oa, oa);
        double A = baba - bard * bard, B = baba * rdoa - baoa * bard, C = baba * oaoa - baoa * baoa - q->r * q->r * baba;
        double h = B * B - A * C;
        double tt = -1;
        if (h >= 0) {
            tt = (-B - sqrt(h)) / A;
            double y = baoa + tt * bard;
            if (y <= 0 || y >= baba) {
                double oc[3];
                for (int i = 0; i < 3; ++i) oc[i] = y <= 0 ? oa[i] : r.o[i] - q->b[i];
                double bb = dot3(r.d, oc), cc = dot3(oc, oc) - q->r * q->r, hh = bb * bb - cc;
                tt = hh > 0 ? -bb - sqrt(hh) : -1;
            }
        }
        if (tt <= 0) return false;
        *t = tt;
        double p[3] = { r.o[0] + r.d[0] * tt, r.o[1] + r.d[1] * tt, r.o[2] + r.d[2] * tt };
        double pa[3] = { p[0] - q->a[0], p[1] - q->a[1], p[2] - q->a[2] };
        double k = dot3(pa, ba) / baba;
        k = k < 0 ? 0 : k > 1 ? 1 : k;
        for (int i = 0; i < 3; ++i) n[i] = (pa[i] - ba[i] * k) / q->r;
        return true;
    }
    double w[3];
    if (!tri_ref_hit(&q->tri, r, t, w)) return false;
    for (int i = 0; i < 3; ++i) n[i] = w[0] * q->tri.n[0][i] + w[1] * q->tri.n[1][i] + w[2] * q->tri.n[2][i];
    double l = sqrt(dot3(n, n));
    for (int i = 0; i < 3; ++i) n[i] /= l;
    return true;
}

typedef struct { double t; int prim; } tp_frag_t;
static int tp_frag_cmp(const void* x, const void* y) {
    const tp_frag_t* a = x; const tp_frag_t* b = y;
    return a->t < b->t ? -1 : a->t > b->t ? 1 : 0;
}

/* The layers a ray should get: its fragments in front of the opaque one
   (t_op), the K nearest, then of each group the first. Out: prims, count. */
static int tp_layers(const tp_ref_t* q, int nq, ray_t r, double t_op, uint32_t K, int* out, double* out_t, int* nfrag) {
    tp_frag_t fr[512];
    int nf = 0;
    for (int i = 0; i < nq && nf < 512; ++i) {
        double t, n[3];
        if (tp_hit(&q[i], r, &t, n) && t < t_op) { fr[nf].t = t; fr[nf].prim = i; ++nf; }
    }
    qsort(fr, (size_t)nf, sizeof(fr[0]), tp_frag_cmp);
    *nfrag = nf;
    int nl = 0;
    for (int k = 0; k < nf && k < (int)K; ++k) {
        bool seen = false;
        for (int j = 0; j < nl; ++j) seen = seen || q[out[j]].group == q[fr[k].prim].group;
        if (seen) continue;
        out[nl] = fr[k].prim;
        out_t[nl] = fr[k].t;
        ++nl;
    }
    /* the K-th and the next too close to tell apart: -1 */
    for (int k = 1; k < nf; ++k) if (fabs(fr[k].t - fr[k - 1].t) < 1e-4 * fr[k].t && q[fr[k].prim].group != q[fr[k - 1].prim].group) return -1;
    return nl;
}

UTEST(render, transparency_layers) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_gpu_device_info_t info;
    md_gpu_device_info(fx.dev, &info);
    if (!info.atomic_int64 || !info.fragment_stores) UTEST_SKIP("no 64-bit atomics returning the old value in fragment stages (the K-buffer's)");
    const uint32_t W = 160, H = 120, K = 4;
    cam_t c = { .tan_half = 0.4f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);

    /* Opaque: a large sphere behind everything. Group 77, transparency 0.4:
       a ghost of two spheres and the capsule between them, two batches of
       different colours. An icosphere of smooth normals, transparency 0.5,
       without a group (its front and its back both layers). Six single
       spheres without a group, transparency 0.3, along one line of sight:
       more surfaces there than K. */
    ico_t s = ico_make(2);
    const float mc[3] = { 0.6f, -0.6f, -14.0f }, mr = 1.6f;
    float* mpos = malloc(s.nv * 12); float* mnrm = malloc(s.nv * 12);
    for (uint32_t i = 0; i < s.nv; ++i) for (int k = 0; k < 3; ++k) { mpos[3 * i + k] = mc[k] + mr * s.xyz[3 * i + k]; mnrm[3 * i + k] = s.xyz[3 * i + k]; }
    float opq[4] = { 0.0f, 0.0f, -22.0f, 0.0f };
    float ga[6] = { -2.0f, 0.5f, -12.0f,   0.0f, 1.5f, -12.5f };
    float st[18];
    const double dir[3] = { 0.24, -0.16, -1.0 };
    for (int j = 0; j < 6; ++j) for (int k = 0; k < 3; ++k) st[3 * j + k] = (float)(dir[k] * (9.0 + 1.1 * j));
    enum { NB = 10 };
    md_render_batch_t b[NB];
    memset(b, 0, sizeof(b));
    for (int k = 0; k < NB; ++k) { b[k].key = 100u + (uint32_t)k; b[k].color.mode = MD_RENDER_COLOR_UNIFORM; }
    b[0].kind = MD_RENDER_SPHERES; b[0].count = 1; b[0].points.count = 1; b[0].points.position = f_buf(&fx, opq, 12);
    b[0].style.spheres.radius_add = 5.0f; b[0].color.uniform = 0xFF808080u;
    md_gpu_addr_t GA = f_buf(&fx, ga, sizeof(ga));
    b[1].kind = MD_RENDER_SPHERES; b[1].count = 2; b[1].points.count = 2; b[1].points.position = GA;
    b[1].style.spheres.radius_add = 0.9f; b[1].color.uniform = 0xFF2040E0u;
    b[2].kind = MD_RENDER_CAPSULES; b[2].count = 1; b[2].points.count = 2; b[2].points.position = GA;
    b[2].style.capsules.radius = 0.35f; b[2].color.uniform = 0xFF20E040u;
    for (int k = 1; k <= 2; ++k) { b[k].color.transparency = 0.4f; b[k].color.group = 77; }
    b[3].kind = MD_RENDER_TRIANGLES; b[3].count = s.nt; b[3].points.count = s.nv;
    b[3].points.position = f_buf(&fx, mpos, s.nv * 12); b[3].index = f_buf(&fx, s.tri, s.nt * 12);
    b[3].style.triangles.normal = f_buf(&fx, mnrm, s.nv * 12);
    b[3].color.uniform = 0xFF20A0E0u; b[3].color.transparency = 0.5f;
    static const uint32_t stc[6] = { 0xFF0000F0u, 0xFF00F000u, 0xFFF00000u, 0xFF00F0F0u, 0xFFF000F0u, 0xFFF0F000u };
    for (int j = 0; j < 6; ++j) {
        md_render_batch_t* x = &b[4 + j];
        x->kind = MD_RENDER_SPHERES; x->count = 1; x->points.count = 1; x->points.position = f_buf(&fx, st + 3 * j, 12);
        x->style.spheres.radius_add = 0.5f; x->color.uniform = stc[j]; x->color.transparency = 0.3f;
    }

    /* The reference */
    int nq = 0;
    tp_ref_t* q = calloc(16 + s.nt, sizeof(tp_ref_t));
    for (int j = 0; j < 2; ++j) { tp_ref_t* x = &q[nq++]; x->kind = 0; for (int i = 0; i < 3; ++i) x->a[i] = ga[3 * j + i]; x->r = 0.9; x->group = 77; x->color = b[1].color.uniform; x->opacity = 0.6; }
    { tp_ref_t* x = &q[nq++]; x->kind = 1; for (int i = 0; i < 3; ++i) { x->a[i] = ga[i]; x->b[i] = ga[3 + i]; } x->r = 0.35; x->group = 77; x->color = b[2].color.uniform; x->opacity = 0.6; }
    for (uint32_t e = 0; e < s.nt; ++e) {
        tp_ref_t* x = &q[nq++];
        x->kind = 2; x->group = 100000u + e; x->color = b[3].color.uniform; x->opacity = 0.5;     /* no group: every fragment */
        for (int j = 0; j < 3; ++j) for (int i = 0; i < 3; ++i) { x->tri.q[j][i] = mpos[3 * s.tri[3 * e + j] + i]; x->tri.n[j][i] = mnrm[3 * s.tri[3 * e + j] + i]; }
    }
    for (int j = 0; j < 6; ++j) { tp_ref_t* x = &q[nq++]; x->kind = 0; for (int i = 0; i < 3; ++i) x->a[i] = st[3 * j + i]; x->r = 0.5; x->group = 1004 + (uint32_t)j; x->color = stc[j]; x->opacity = 0.7; }
    tp_ref_t op = { .kind = 0, .a = { opq[0], opq[1], opq[2] }, .r = 5.0 };

    md_render_frame_t f = frame_of(W, H, cam, b, NB);
    md_render_status_t stt;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &stt));
    md_render_targets_t tg = md_render_view_targets(fx.view);
    ASSERT_TRUE(tg.layers != 0);
    ASSERT_EQ(K, tg.layer_count);
    ASSERT_EQ(W * H, tg.layer_stride);
    const size_t P = (size_t)W * H;
    uint32_t* L  = malloc(P * K * 12);
    uint32_t* id = malloc(P * 8);
    ASSERT_TRUE(f_read_buf(&fx, tg.layers, L, P * K * 12) && f_read(&fx, tg.id, id, P * 8));

    int bad = 0, sure = 0, deduped = 0, full = 0, ghost = 0, mesh_backs = 0, opaque_only = 0, nerr = 0;
    double worst_t = 0;
    double* errs = malloc(P * K * sizeof(double));
    for (uint32_t y = 0; y < H; ++y) {
        for (uint32_t x = 0; x < W; ++x) {
            const uint32_t p = y * W + x;
            /* the opaque ids: the background sphere's, or nothing; no transparent one */
            if (id[2 * p + 1] != 0 && (id[2 * p + 1] >> 20) != 1u) { bad++; if (bad < 8) printf("    pixel (%u, %u): a transparent surface in the ids\n", x, y); }
            int lay[8], nfr;
            double lt[8];
            ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
            double t_op, nop[3];
            if (!tp_hit(&op, r, &t_op, nop)) t_op = 1e30;
            int nl = tp_layers(q, nq, r, t_op, K, lay, lt, &nfr);
            if (nl < 0) continue;
            bool agree = true;
            static const double off[4][2] = { { 0.05, 0 }, { -0.05, 0 }, { 0, 0.05 }, { 0, -0.05 } };
            for (int o = 0; o < 4 && agree; ++o) {
                int l2[8], nf2;
                double t2[8], to2, n2[3];
                ray_t r2 = pixel_ray(&c, W, H, x + 0.5 + off[o][0], y + 0.5 + off[o][1]);
                if (!tp_hit(&op, r2, &to2, n2)) to2 = 1e30;
                int nl2 = tp_layers(q, nq, r2, to2, K, l2, t2, &nf2);
                agree = nl2 == nl && nf2 == nfr && (t_op < 1e29) == (to2 < 1e29);
                for (int j = 0; j < nl && agree; ++j) agree = q[l2[j]].group == q[lay[j]].group;
            }
            if (!agree) continue;
            sure++;
            deduped += nfr > nl && nl < (int)K;
            full    += nfr > (int)K;
            for (int j = 0; j < nl; ++j) ghost += q[lay[j]].group == 77;
            if (nl == 0 && t_op < 1e29) opaque_only++;
            for (int j = 0; j < (int)K; ++j) {
                const float  dl = *(const float*)&L[2 * K * P + j * P + p];
                if (j >= nl) {
                    if (j == nl && dl != 0.0f) { bad++; if (bad < 8) printf("    pixel (%u, %u): layer %d of %d has depth %g\n", x, y, j, nl, dl); }
                    continue;
                }
                const tp_ref_t* e = &q[lay[j]];
                /* depth: reverse Z, n / -z */
                const double tz = (c.n / dl) / -r.d[2];
                const double et = fabs(tz - lt[j]) / lt[j];
                worst_t = fmax(worst_t, et);
                const uint32_t col = L[j * P + p];
                const int ea = (int)lround(e->opacity * 255.0);
                int ce = 0;
                for (int ch = 0; ch < 3; ++ch) ce = MD_MAX(ce, abs((int)((col >> (8 * ch)) & 0xFF) - (int)((e->color >> (8 * ch)) & 0xFF)));
                if (et > 1e-4 || ce > 1 || abs((int)(col >> 24) - ea) > 1) {
                    bad++;
                    if (bad < 8) printf("    pixel (%u, %u) layer %d: depth %.5f against %.5f, colour %08x against %08x (alpha %d)\n", x, y, j, tz, lt[j], col, e->color, ea);
                    continue;
                }
                /* the normal, facing the eye */
                double t, n[3], ng[3];
                tp_hit(e, r, &t, n);
                if (dot3(n, r.d) > 0) { for (int i = 0; i < 3; ++i) n[i] = -n[i]; mesh_backs += e->kind == 2; }
                oct_decode(L[K * P + j * P + p], ng);
                double cs = dot3(n, ng);
                errs[nerr++] = acos(cs > 1 ? 1 : cs < -1 ? -1 : cs) * 180.0 / 3.14159265358979;
            }
        }
    }
    qsort(errs, (size_t)nerr, sizeof(double), cmp_double);
    const double p50 = nerr ? errs[nerr / 2] : 0, p99 = nerr ? errs[(nerr * 99) / 100] : 0;
    printf("    %d pixels sure: %d with fragments of a group dropped, %d with more than K, %d ghost layers, %d opaque alone; depth %.2e relative at most; normals over %d layers: median %.4f, 99th %.4f degrees\n",
           sure, deduped, full, ghost, opaque_only, worst_t, nerr, p50, p99);
    EXPECT_EQ(0, bad);
    EXPECT_GT(deduped, 50);
    EXPECT_GT(full, 3);
    EXPECT_GT(ghost, 200);
    EXPECT_GT(opaque_only, 200);
    EXPECT_LT(p50, 0.05);
    EXPECT_LT(p99, 1.0);
    (void)mesh_backs;

    /* The line of six: its pixel holds the four nearest, in order */
    {
        double pt[3] = { st[0], st[1], st[2] };
        const uint32_t px = (uint32_t)((pt[0] / -pt[2] / (c.tan_half * c.aspect) * 0.5 + 0.5) * W);
        const uint32_t py = (uint32_t)((0.5 - pt[1] / -pt[2] / c.tan_half * 0.5) * H);
        for (uint32_t j = 0; j < K; ++j) EXPECT_EQ(stc[j] & 0xFFFFFFu, L[j * P + py * W + px] & 0xFFFFFFu);
    }

    /* The two-pass fallback (32-bit atomics): the same layers, to the bit */
    {
        uint32_t* L2 = malloc(P * K * 12);
        md_render_debug_view(fx.view, MD_RENDER_DEBUG_KBUFFER_SPLIT, 0.0f);
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &stt));
        EXPECT_NE(0u, stt.work & MD_RENDER_WORK_RASTER);
        ASSERT_TRUE(f_read_buf(&fx, md_render_view_targets(fx.view).layers, L2, P * K * 12));
        size_t diff = 0;
        for (size_t i = 0; i < P * K * 3; ++i) {
            /* the colour and normal behind a layer of depth 0 are left as they were */
            const size_t j = i % (P * K), plane = i / (P * K);
            if (plane < 2 && *(const float*)&L[2 * P * K + j] == 0.0f) continue;
            diff += L[i] != L2[i];
        }
        printf("    two passes: %zu words of %zu differ\n", diff, P * K * 3);
        EXPECT_EQ((size_t)0, diff);
        md_render_debug_view(fx.view, 0, 0.0f);
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &stt));     /* the one pass again (the change rasterises) */
        free(L2);
    }

    /* Appearance alone: a new transparency is a resolve, and the layers'
       opacity follows */
    b[1].color.transparency = b[2].color.transparency = 0.75f;
    f = frame_of(W, H, cam, b, NB);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &stt));
    EXPECT_EQ(0u, stt.work & MD_RENDER_WORK_RASTER);
    EXPECT_NE(0u, stt.work & MD_RENDER_WORK_RESOLVE);
    ASSERT_TRUE(f_read_buf(&fx, tg.layers, L, P * K * 12));
    int quarter = 0;
    for (size_t p = 0; p < P; ++p) for (uint32_t j = 0; j < K; ++j) {
        uint32_t col = L[j * P + p];
        if (*(const float*)&L[2 * K * P + j * P + p] != 0.0f && (col & 0xFFFFFFu) == (b[1].color.uniform & 0xFFFFFFu)) quarter += (col >> 24) == 64u;
    }
    EXPECT_GT(quarter, 100);

    /* Opaque again: a raster, and no layers */
    for (int k = 1; k < NB; ++k) b[k].color.transparency = 0.0f;
    f = frame_of(W, H, cam, b, NB);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &stt));
    EXPECT_NE(0u, stt.work & MD_RENDER_WORK_RASTER);
    EXPECT_EQ(0u, (unsigned)md_render_view_targets(fx.view).layers);

    /* Refused: a transparent spline or polygon batch, more than 8 layers */
    {
        md_render_batch_t x = b[1];
        x.kind = MD_RENDER_POLYGONS; x.style.polygons.corners = 3; x.style.polygons.radius = 0.1f; x.count = 0;
        x.color.transparency = 0.5f;
        x.count = 1; x.points.count = 3;
        md_render_frame_t fr = frame_of(W, H, cam, &x, 1);
        EXPECT_FALSE(md_render_view_draw(fx.gfx, fx.view, &fr, NULL));
        fr = frame_of(W, H, cam, b, NB);
        fr.layers = 9;
        EXPECT_FALSE(md_render_view_draw(fx.gfx, fx.view, &fr, NULL));
    }
    free(errs); free(L); free(id); free(q); free(mpos); free(mnrm); free(s.xyz); free(s.tri);
    f_close(&fx);
}

/* ---- Compose ------------------------------------------------------------------------ */

/* md_compose.slang's shading, in C: the reference */
typedef struct { float x, y, z; } cf3;
static cf3 cf(float x, float y, float z) { cf3 r = { x, y, z }; return r; }
static cf3 cadd(cf3 a, cf3 b) { return cf(a.x + b.x, a.y + b.y, a.z + b.z); }
static cf3 cmul(cf3 a, float s) { return cf(a.x * s, a.y * s, a.z * s); }
static cf3 cmulv(cf3 a, cf3 b) { return cf(a.x * b.x, a.y * b.y, a.z * b.z); }
static float cdot(cf3 a, cf3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static cf3 cnorm(cf3 a) { return cmul(a, 1.0f / sqrtf(cdot(a, a))); }
static float csat(float x) { return x < 0 ? 0 : x > 1 ? 1 : x; }
static float cmix(float a, float b, float t) { return a + (b - a) * t; }
static cf3 cmix3(cf3 a, cf3 b, float t) { return cf(cmix(a.x, b.x, t), cmix(a.y, b.y, t), cmix(a.z, b.z, t)); }
static float c_s2l(float c) { c = csat(c); return c < 0.04045f ? c / 12.92f : powf((c + 0.055f) / 1.055f, 2.4f); }
static cf3 c_srgb(cf3 c) { return cf(c_s2l(c.x), c_s2l(c.y), c_s2l(c.z)); }

/* What a surface reflects diffusely and specularly, and Fe (md_compose.slang's Lit) */
typedef struct { cf3 d, s; float Fe; } c_lit_t;

static c_lit_t c_shade(const md_compose_shading_t* sh, cf3 color, cf3 V, cf3 N, float ao) {
    c_lit_t r = { cf(0, 0, 0), cf(0, 0, 0), 0.0f };
    cf3 L = cnorm(cf(sh->light_dir[0], sh->light_dir[1], sh->light_dir[2]));
    cf3 H = cnorm(cadd(L, V));
    if (sh->mode == MD_COMPOSE_SHADING_BASIC) {
        float w = 0.5f + 0.5f * cdot(N, L), amb = sh->ambient, light = sh->light_strength;
        cf3 c = cmul(cf(csat(color.x), csat(color.y), csat(color.z)), amb + light * (1.0f - amb) * w * w);
        float m = fmaxf(1.0f, fmaxf(c.x, fmaxf(c.y, c.z)));
        c = cmul(c, 1.0f / m);
        float sp = light * sh->specular * powf(fmaxf(cdot(N, H), 0.0f), 48.0f);
        c = cmix3(c, cf(1, 1, 1), csat(sp));
        r.d = cmul(sh->linear_colors ? c : c_srgb(c), ao);
        return r;
    }
    const float PI = 3.1415926535f;
    float HdotV = csat(cdot(H, V)), NdotH = csat(cdot(N, H)), NdotL = csat(cdot(N, L)), NdotV = csat(cdot(N, V));
    float F0 = csat(sh->f0), rough = sh->roughness < 0.04f ? 0.04f : sh->roughness > 1 ? 1 : sh->roughness;
    cf3 albedo = sh->linear_colors ? cf(csat(color.x), csat(color.y), csat(color.z)) : c_srgb(color);
    cf3 sky = cf(sh->sky_radiance[0], sh->sky_radiance[1], sh->sky_radiance[2]);
    cf3 gnd = cf(sh->ground_radiance[0], sh->ground_radiance[1], sh->ground_radiance[2]);
    if (NdotL > 0) {
        float a = rough * rough, a2 = a * a, den = NdotH * NdotH * (a2 - 1) + 1, NDF = a2 / (PI * den * den);
        float rr = rough + 1, k = rr * rr / 8;
        float G = (NdotL / (NdotL * (1 - k) + k)) * (NdotV / (NdotV * (1 - k) + k));
        float F = F0 + (1 - F0) * powf(csat(1 - HdotV), 5.0f);
        float spec = NDF * G * F / (4 * NdotV * NdotL + 0.0001f);
        cf3 E = cmul(cf(sh->dir_radiance[0], sh->dir_radiance[1], sh->dir_radiance[2]), sh->light_strength * NdotL);
        r.s = cadd(r.s, cmul(E, spec));
        r.d = cadd(r.d, cmulv(cmul(albedo, (1 - F) / PI), E));
    }
    float rx = rough * -1.0f + 1.0f, ry = rough * -0.0275f + 0.0425f, rz = rough * -0.572f + 1.04f, rw = rough * 0.022f - 0.04f;
    float a004 = fminf(rx * rx, exp2f(-9.28f * NdotV)) * rx + ry;
    float abx = -1.04f * a004 + rz, aby = 1.04f * a004 + rw;
    r.Fe = F0 * abx + aby;
    cf3 R = cadd(cmul(V, -1), cmul(N, 2 * cdot(V, N)));         /* reflect(-V, N) */
    float wv = 0.1f + rough, tt = csat((R.y + wv) / (2 * wv)), smooth = tt * tt * (3 - 2 * tt);
    const float so = csat(powf(NdotV + ao, exp2f(-16.0f * rough * rough - 1.0f)) - 1.0f + ao);    /* specular occlusion */
    r.d = cadd(r.d, cmul(cmulv(albedo, cmix3(gnd, sky, 0.5f + 0.5f * N.y)), (1 - r.Fe) * ao));
    r.s = cadd(r.s, cmul(cmix3(gnd, sky, smooth), r.Fe * so));
    return r;
}

/* The scene of a view, both models, without occlusion: the opaque surface
   and the layers over it against the reference over the same targets and
   layers (read back) */
UTEST(render, compose_shades_the_scene) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_gpu_device_info_t info;
    md_gpu_device_info(fx.dev, &info);
    if (!info.fragment_stores) UTEST_SKIP("fragment stages cannot write memory (the K-buffer's)");
    const uint32_t W = 96, H = 72, K = 4;
    cam_t c = { .tan_half = 0.4f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    ico_t s = ico_make(2);
    float* mpos = malloc(s.nv * 12);
    for (uint32_t i = 0; i < s.nv; ++i) for (int k = 0; k < 3; ++k) mpos[3 * i + k] = (k == 2 ? -13.0f : k == 0 ? 0.6f : -0.3f) + 1.7f * s.xyz[3 * i + k];
    float opq[3] = { 0.0f, 0.0f, -22.0f };
    float ga[6] = { -2.0f, 0.5f, -12.0f,   0.0f, 1.5f, -12.5f };
    md_render_batch_t b[4];
    memset(b, 0, sizeof(b));
    for (int k = 0; k < 4; ++k) { b[k].key = 200u + (uint32_t)k; b[k].color.mode = MD_RENDER_COLOR_UNIFORM; }
    b[0].kind = MD_RENDER_SPHERES; b[0].count = 1; b[0].points.count = 1; b[0].points.position = f_buf(&fx, opq, 12);
    b[0].style.spheres.radius_add = 5.0f; b[0].color.uniform = 0xFF8060A0u;
    md_gpu_addr_t GA = f_buf(&fx, ga, sizeof(ga));
    b[1].kind = MD_RENDER_SPHERES; b[1].count = 2; b[1].points.count = 2; b[1].points.position = GA;
    b[1].style.spheres.radius_add = 0.9f; b[1].color.uniform = 0xFF2040E0u;
    b[2].kind = MD_RENDER_CAPSULES; b[2].count = 1; b[2].points.count = 2; b[2].points.position = GA;
    b[2].style.capsules.radius = 0.35f; b[2].color.uniform = 0xFF20E040u;
    for (int k = 1; k <= 2; ++k) { b[k].color.transparency = 0.4f; b[k].color.group = 77; }
    b[3].kind = MD_RENDER_TRIANGLES; b[3].count = s.nt; b[3].points.count = s.nv;
    b[3].points.position = f_buf(&fx, mpos, s.nv * 12); b[3].index = f_buf(&fx, s.tri, s.nt * 12);
    b[3].color.uniform = 0xFF20A0E0u; b[3].color.transparency = 0.5f;
    md_render_frame_t f = frame_of(W, H, cam, b, 4);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_render_targets_t tg = md_render_view_targets(fx.view);
    const size_t P = (size_t)W * H;
    uint32_t* L  = malloc(P * K * 12);
    uint32_t* oc = malloc(P * 4);
    uint32_t* on = malloc(P * 4);
    ASSERT_TRUE(f_read_buf(&fx, tg.layers, L, P * K * 12) && f_read(&fx, tg.color, oc, P * 4) && f_read(&fx, tg.normal, on, P * 4));

    md_compose_ctx_t cx = md_compose_create(fx.dev);
    ASSERT_TRUE(cx != NULL);
    md_gpu_texture_desc_t td = {0};
    td.type = MD_GPU_TEX_2D; td.usage = MD_GPU_TEX_STORAGE; td.width = W; td.height = H;
    td.format = MD_GPU_FORMAT_RGBA16_FLOAT; td.label = "compose";
    md_gpu_texture_t out = md_gpu_texture_create(fx.gfx, &td);
    uint16_t* px = malloc(P * 8);
    for (int mode = 0; mode < 2; ++mode) {
        md_compose_desc_t d = {0};
        d.camera = cam;
        d.target = out;
        md_compose_shading_t* sh = &d.shading;
        sh->mode = mode ? MD_COMPOSE_SHADING_BASIC : MD_COMPOSE_SHADING_PBR;
        sh->linear_colors = mode == 1;
        sh->light_dir[0] = 0.3f; sh->light_dir[1] = 0.8f; sh->light_dir[2] = 0.5f;
        sh->light_strength = 1.2f;
        for (int i = 0; i < 3; ++i) { sh->dir_radiance[i] = 2.5f; sh->sky_radiance[i] = 0.4f + 0.1f * i; sh->ground_radiance[i] = 0.15f; }
        sh->roughness = 0.4f; sh->f0 = 0.04f; sh->ambient = 0.3f; sh->specular = 0.25f;
        ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d));
        ASSERT_TRUE(f_read(&fx, out, px, P * 8));
        int bad = 0, covered = 0, multi = 0, opaque = 0, both = 0;
        double worst = 0;
        for (uint32_t y = 0; y < H; ++y) {
            for (uint32_t x = 0; x < W; ++x) {
                const size_t p = (size_t)y * W + x;
                ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
                cf3 V = cf((float)-r.d[0], (float)-r.d[1], (float)-r.d[2]);
                cf3 C = cf(0, 0, 0);
                float T = 1.0f;
                int n = 0;
                for (uint32_t k = 0; k < K; ++k) {
                    if (*(const float*)&L[2 * K * P + k * P + p] == 0.0f) break;
                    const uint32_t c8 = L[k * P + p];
                    cf3 col = cf((c8 & 0xFF) / 255.0f, ((c8 >> 8) & 0xFF) / 255.0f, ((c8 >> 16) & 0xFF) / 255.0f);
                    const float a = (c8 >> 24) / 255.0f;
                    double nd[3];
                    oct_decode(L[K * P + k * P + p], nd);
                    cf3 N = cnorm(cf((float)nd[0], (float)nd[1], (float)nd[2]));
                    c_lit_t l = c_shade(sh, col, V, N, 1.0f);
                    C = cadd(C, cmul(cadd(cmul(l.d, a), l.s), T));        /* a film: a x diffuse + specular */
                    T *= (1.0f - a) * (1.0f - l.Fe);
                    ++n;
                }
                /* the opaque surface behind them */
                const float cov = (oc[p] >> 24) ? 1.0f : 0.0f;
                if (cov > 0) {
                    cf3 col = cf((oc[p] & 0xFF) / 255.0f, ((oc[p] >> 8) & 0xFF) / 255.0f, ((oc[p] >> 16) & 0xFF) / 255.0f);
                    double nd[3];
                    oct_decode(on[p], nd);
                    cf3 N = cnorm(cf((float)nd[0], (float)nd[1], (float)nd[2]));
                    c_lit_t l = c_shade(sh, col, V, N, 1.0f);
                    C = cadd(C, cmul(cadd(l.d, l.s), T));
                }
                covered += n > 0;
                multi   += n > 1;
                opaque  += cov > 0;
                both    += n > 0 && cov > 0;
                const float got[4] = { half_bits_to_float(px[4 * p]), half_bits_to_float(px[4 * p + 1]), half_bits_to_float(px[4 * p + 2]), half_bits_to_float(px[4 * p + 3]) };
                const float exp[4] = { C.x, C.y, C.z, 1.0f - T * (1.0f - cov) };
                for (int ch = 0; ch < 4; ++ch) {
                    const double e = fabs(got[ch] - exp[ch]) / (2e-3 * fmax(1.0, fabs(exp[ch])) + 2e-3);
                    worst = fmax(worst, e);
                    if (e > 1.0) { bad++; if (bad < 6) printf("    %s pixel (%u, %u) channel %d: %g against %g\n", mode ? "basic" : "pbr", x, y, ch, got[ch], exp[ch]); }
                }
            }
        }
        printf("    %s: %d pixels opaque, %d with layers (%d over the opaque surface), %d with more than one; at most %.2f of the tolerance\n",
               mode ? "basic" : "pbr", opaque, covered, both, multi, worst);
        EXPECT_EQ(0, bad);
        EXPECT_GT(covered, 300);
        EXPECT_GT(multi, 100);
        EXPECT_GT(opaque, 500);
        EXPECT_GT(both, 100);
    }
    md_gpu_texture_destroy(out);
    md_compose_destroy(cx);
    free(px); free(L); free(oc); free(on); free(mpos); free(s.xyz); free(s.tri);
    f_close(&fx);
}

/* The occlusion, by what it must do rather than how (the estimator's own
   numbers are viamd's): white surfaces under BASIC shading with no light and
   an ambient of 1 show the visibility itself. A sphere resting on a plane,
   smaller on the screen than the occlusion's reach (a tenth of the height):
   the plane is open far from it and occluded around the contact; the
   sphere's face toward the eye is open. Scale free: the scene and the camera
   scaled by 40 give the same visibility. Perspective and orthographic. An
   intensity of 0 estimates nothing (1 everywhere). */
static bool occ_draw(fix_t* fx, md_render_camera_t cam, uint32_t W, uint32_t H, float k, md_compose_ctx_t cx, md_gpu_texture_t out, float ao, md_compose_ao_mode_t mode, uint16_t* px) {
    const float z0 = -20.0f;
    float quad[12] = { -30, -30, z0,  30, -30, z0,  30, 30, z0,  -30, 30, z0 };
    const uint32_t tri[6] = { 0, 1, 2, 0, 2, 3 };
    float ball[3] = { 0.0f, 0.0f, z0 + 0.5f };
    for (int i = 0; i < 12; ++i) quad[i] *= k;
    for (int i = 0; i < 3; ++i) ball[i] *= k;
    md_render_batch_t b[2];
    memset(b, 0, sizeof(b));
    b[0].key = 1; b[0].kind = MD_RENDER_TRIANGLES; b[0].count = 2; b[0].points.count = 4;
    b[0].points.position = f_buf(fx, quad, sizeof(quad)); b[0].index = f_buf(fx, tri, sizeof(tri));
    b[1].key = 2; b[1].kind = MD_RENDER_SPHERES; b[1].count = 1; b[1].points.count = 1;
    b[1].points.position = f_buf(fx, ball, sizeof(ball)); b[1].style.spheres.radius_add = 0.5f * k;
    for (int i = 0; i < 2; ++i) { b[i].color.mode = MD_RENDER_COLOR_UNIFORM; b[i].color.uniform = 0xFFFFFFFFu; }
    md_render_frame_t f = frame_of(W, H, cam, b, 2);
    f.jitter = MD_RENDER_JITTER_NONE;
    if (!md_render_view_draw(fx->gfx, fx->view, &f, NULL)) return false;
    md_compose_desc_t d = {0};
    d.camera = cam;
    d.target = out;
    d.ao = ao;
    d.ao_mode = mode;
    d.shading.mode = MD_COMPOSE_SHADING_BASIC;
    d.shading.linear_colors = true;
    d.shading.light_dir[2] = 1.0f;
    d.shading.ambient = 1.0f;
    return md_compose(fx->gfx, cx, fx->view, &d) && f_read(fx, out, px, (size_t)W * H * 8);
}

UTEST(render, compose_occlusion) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 256, H = 192;
    const size_t P = (size_t)W * H;
    md_compose_ctx_t cx = md_compose_create(fx.dev);
    ASSERT_TRUE(cx != NULL);
    md_gpu_texture_desc_t td = {0};
    td.type = MD_GPU_TEX_2D; td.usage = MD_GPU_TEX_STORAGE; td.width = W; td.height = H;
    td.format = MD_GPU_FORMAT_RGBA16_FLOAT; td.label = "compose";
    md_gpu_texture_t out = md_gpu_texture_create(fx.gfx, &td);
    uint16_t* v1 = malloc(P * 8);
    uint16_t* v2 = malloc(P * 8);
    for (int run = 0; run < 4; ++run) {
        const int ortho = run & 1;
        const md_compose_ao_mode_t mode = run < 2 ? MD_COMPOSE_AO_QUALITY : MD_COMPOSE_AO_PERFORMANCE;
        const char* mname = mode == MD_COMPOSE_AO_QUALITY ? "quality" : "performance";
        const float k = 40.0f;
        cam_t c1 = ortho ? (cam_t){ .ortho = true, .half_h = 6.0f, .aspect = (float)W / H, .n = 0.0f, .far_ = 100.0f }
                         : (cam_t){ .tan_half = 0.3f, .aspect = (float)W / H, .n = 0.1f };
        cam_t c2 = c1;
        if (ortho) { c2.half_h *= k; c2.far_ *= k; } else { c2.n *= k; }
        ASSERT_TRUE(occ_draw(&fx, make_camera(&c1), W, H, 1.0f, cx, out, 5.0f, mode, v1));
        ASSERT_TRUE(occ_draw(&fx, make_camera(&c2), W, H, k, cx, out, 5.0f, mode, v2));
        /* the sphere's silhouette: its radius on the screen, about its centre */
        const double rs = ortho ? 0.5 / c1.half_h * 0.5 * H : 0.5 / (19.5 * c1.tan_half) * 0.5 * H;
        const double cx0 = 0.5 * W, cy0 = 0.5 * H;
        double far_min = 1, ring_min = 1, ring_sum = 0, top_min = 1, worst = 0;
        int ring_n = 0, far_n = 0, bad = 0;
        for (uint32_t y = 0; y < H; ++y) {
            for (uint32_t x = 0; x < W; ++x) {
                const size_t p = (size_t)y * W + x;
                const double v = half_bits_to_float(v1[4 * p]), w = half_bits_to_float(v2[4 * p]);
                if (!(v >= 0.0 && v <= 1.0)) { bad++; continue; }
                worst = fmax(worst, fabs(v - w));
                const double r = sqrt((x + 0.5 - cx0) * (x + 0.5 - cx0) + (y + 0.5 - cy0) * (y + 0.5 - cy0));
                if (r > rs + 0.1 * H + 16.0) { far_min = fmin(far_min, v); far_n++; }   /* beyond its reach and the blur's */
                else if (r > rs + 1.5 && r < rs + 4.0) { ring_min = fmin(ring_min, v); ring_sum += v; ring_n++; }
                else if (r < 0.3 * rs) top_min = fmin(top_min, v);
            }
        }
        printf("    %s, %s: far from the sphere %.3f at least (%d px), around its contact %.3f mean, %.3f least (%d px); its face %.3f at least; scaled by %g: %.4f off at most\n",
               mname, ortho ? "orthographic" : "perspective", far_min, far_n, ring_sum / fmax(ring_n, 1), ring_min, ring_n, top_min, k, worst);
        EXPECT_EQ(0, bad);
        EXPECT_GT(far_min, 0.97);
        EXPECT_GT(top_min, 0.97);
        EXPECT_LT(ring_sum / fmax(ring_n, 1), 0.92);
        EXPECT_LT(worst, 0.02);
        /* the intensity: twice of it, twice the obscurance (performance, exactly: the blur is linear in
           it) or the visibility squared (quality, before the blur: after it, within its spread) */
        ASSERT_TRUE(occ_draw(&fx, make_camera(&c1), W, H, 1.0f, cx, out, 10.0f, mode, v2));
        double lin = 0;
        for (size_t p = 0; p < P; ++p) {
            const double v = half_bits_to_float(v1[4 * p]), w = half_bits_to_float(v2[4 * p]);
            lin = fmax(lin, fabs(w - (mode == MD_COMPOSE_AO_PERFORMANCE ? 1.0 - 2.0 * (1.0 - v) : v * v)));
        }
        printf("    intensity doubled: %.4f off at most\n", lin);
        EXPECT_LT(lin, mode == MD_COMPOSE_AO_PERFORMANCE ? 4e-3 : 0.03);
        EXPECT_GT(far_n, 1000);
        EXPECT_GT(ring_n, 50);
    }
    /* no occlusion asked: none */
    {
        cam_t c1 = { .tan_half = 0.3f, .aspect = (float)W / H, .n = 0.1f };
        ASSERT_TRUE(occ_draw(&fx, make_camera(&c1), W, H, 1.0f, cx, out, 0.0f, MD_COMPOSE_AO_QUALITY, v1));
        int open = 0, covered = 0;
        for (size_t p = 0; p < P; ++p) {
            if (half_bits_to_float(v1[4 * p + 3]) == 0.0f) continue;
            covered++;
            open += half_bits_to_float(v1[4 * p]) == 1.0f;
        }
        EXPECT_EQ(covered, open);
        EXPECT_GT(covered, (int)(P / 2));
    }
    md_gpu_texture_destroy(out);
    md_compose_destroy(cx);
    free(v1); free(v2);
    f_close(&fx);
}

/* The visibilities' history (the temporal filter), by what it must do: white spheres heaped on a floor under BASIC
   shading with no light and an ambient of 1, so a pixel's value is the occlusion's visibility. Converged at one
   view (16 frames: the pattern's cycle, of one raster, so md_render's motion is stale and taken as none), the view
   moved by a few pixels and composed once: the history reprojected by md_render's motion lands on the same surfaces.
   Against what 16 frames at the new view converge to, where occluded: shifted 4 pixels (whole texels of the history,
   the rotated grid's picks alike) within a third of a fresh start's (one frame) difference, 5 pixels (half texels:
   other picks, interpolated) within three quarters. Turned 3 degrees about the heap and 1 nearer it (perspective):
   no further than a fresh start, as the occlusion itself changes with the view (its reach is a fraction of the
   screen) and moving content keeps 4 frames; there the history is taken almost everywhere, and the motion or the
   camera's left out of the reprojection make it 2 to 4 times as far. Then the raster jittered every frame at a still
   view converges near what the unjittered one does (the history is a jitter average). */
static bool hist_compose(fix_t* fx, md_compose_ctx_t cx, md_render_camera_t cam, const float jit[2], md_compose_history_t h,
                         md_gpu_texture_t out, uint16_t* px, size_t n) {
    md_compose_desc_t d = {0};
    d.camera = cam;
    d.target = out;
    d.ao = 5.0f;
    d.ao_mode = MD_COMPOSE_AO_QUALITY;
    d.history = h;
    d.jitter[0] = jit[0]; d.jitter[1] = jit[1];
    d.shading.mode = MD_COMPOSE_SHADING_BASIC;
    d.shading.linear_colors = true;
    d.shading.light_dir[2] = 1.0f;
    d.shading.ambient = 1.0f;
    return md_compose(fx->gfx, cx, fx->view, &d) && (!px || f_read(fx, out, px, n * 8));
}

static bool hist_draw(fix_t* fx, md_render_camera_t cam, const md_render_batch_t* b, uint32_t W, uint32_t H, const float jit[2]) {
    md_render_frame_t f = frame_of(W, H, cam, b, 2);
    if (jit) {
        f.jitter = MD_RENDER_JITTER_GIVEN;
        f.jitter_offset[0] = jit[0]; f.jitter_offset[1] = jit[1];
    }
    return md_render_view_draw(fx->gfx, fx->view, &f, NULL);
}

/* the mean difference of the visibility from the reference ref, where it is occluded (below 0.95) */
static double hist_diff(const uint16_t* a, const uint16_t* ref, size_t n, int* count) {
    double sum = 0.0;
    int c = 0;
    for (size_t p = 0; p < n; ++p) {
        if (half_bits_to_float(a[4 * p + 3]) == 0.0f || half_bits_to_float(ref[4 * p + 3]) == 0.0f || half_bits_to_float(ref[4 * p]) > 0.95f) continue;
        sum += fabs(half_bits_to_float(a[4 * p]) - half_bits_to_float(ref[4 * p]));
        c++;
    }
    if (count) *count = c;
    return c ? sum / c : 0.0;
}

UTEST(render, compose_history) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 256, H = 192;
    const size_t P = (size_t)W * H;
    const float z0 = -20.0f;
    float quad[12] = { -30, -30, z0,  30, -30, z0,  30, 30, z0,  -30, 30, z0 };
    const uint32_t tri[6] = { 0, 1, 2, 0, 2, 3 };
    enum { NS = 40 };
    float pos[3 * NS], rad[NS];
    uint32_t seed = 4242u;
    for (int i = 0; i < NS; ++i) {
        for (int k = 0; k < 3; ++k) { seed = seed * 1664525u + 1013904223u; pos[3 * i + k] = ((seed >> 8) / 16777216.0f * 2.0f - 1.0f) * (k == 2 ? 0.8f : 3.0f); }
        pos[3 * i + 2] += z0 + 1.0f;
        rad[i] = 0.4f + 0.08f * (float)(i % 5);
    }
    md_render_batch_t b[2];
    memset(b, 0, sizeof(b));
    b[0].key = 1; b[0].kind = MD_RENDER_TRIANGLES; b[0].count = 2; b[0].points.count = 4;
    b[0].points.position = f_buf(&fx, quad, sizeof(quad)); b[0].index = f_buf(&fx, tri, sizeof(tri));
    b[1].key = 2; b[1].kind = MD_RENDER_SPHERES; b[1].count = NS; b[1].points.count = NS;
    b[1].points.position = f_buf(&fx, pos, sizeof(pos)); b[1].points.radius = f_buf(&fx, rad, sizeof(rad));
    b[1].style.spheres.radius_scale = 1.0f;
    for (int i = 0; i < 2; ++i) { b[i].color.mode = MD_RENDER_COLOR_UNIFORM; b[i].color.uniform = 0xFFFFFFFFu; }

    md_compose_ctx_t cx = md_compose_create(fx.dev);
    ASSERT_TRUE(cx != NULL);
    md_gpu_texture_desc_t td = {0};
    td.type = MD_GPU_TEX_2D; td.usage = MD_GPU_TEX_STORAGE; td.width = W; td.height = H;
    td.format = MD_GPU_FORMAT_RGBA16_FLOAT; td.label = "compose";
    md_gpu_texture_t out = md_gpu_texture_create(fx.gfx, &td);
    ASSERT_TRUE(out != NULL);
    uint16_t* moved = malloc(P * 8);
    uint16_t* fresh = malloc(P * 8);
    uint16_t* conv  = malloc(P * 8);
    const float none[2] = { 0.0f, 0.0f };

    for (int run = 0; run < 3; ++run) {
        cam_t c = run < 2 ? (cam_t){ .ortho = true, .half_h = 6.0f, .aspect = (float)W / H, .n = 0.0f, .far_ = 100.0f }
                          : (cam_t){ .tan_half = 0.3f, .aspect = (float)W / H, .n = 0.1f };
        md_render_camera_t ca = make_camera(&c), cb = ca;
        const char* what;
        const double bound = run == 0 ? 0.35 : run == 1 ? 0.75 : 1.25;     /* of a fresh start's difference */
        if (run < 2) {
            const float px = run == 0 ? 4.0f : 5.0f;    /* pixels: 2 history texels, and 2.5 */
            cb.view[12] -= px * 2.0f * c.half_h / H;
            what = run == 0 ? "orthographic, moved 4 px" : "orthographic, moved 5 px";
        } else {
            /* turned 3 degrees about y about the heap's centre, (0, 0, z0 + 1), and 1 nearer it: every depth changes */
            const float t = 3.0f * 3.14159265f / 180.0f, cz = z0 + 1.0f;
            memset(cb.view, 0, sizeof(cb.view));                /* v = R (p - c) + c + (0, 0, 1) */
            cb.view[0] = cosf(t);  cb.view[2] = -sinf(t);
            cb.view[5] = 1.0f;
            cb.view[8] = sinf(t);  cb.view[10] = cosf(t);
            cb.view[12] = -sinf(t) * cz; cb.view[14] = cz - cosf(t) * cz + 1.0f; cb.view[15] = 1.0f;
            what = "perspective, turned 3 degrees and 1 nearer";
        }
        md_compose_history_t h1 = md_compose_history_create(), h2 = md_compose_history_create();
        ASSERT_TRUE(h1 && h2);
        /* converged at a, then a frame at b */
        ASSERT_TRUE(hist_draw(&fx, ca, b, W, H, NULL));
        for (int i = 0; i < 16; ++i) ASSERT_TRUE(hist_compose(&fx, cx, ca, none, h1, out, NULL, P));
        ASSERT_TRUE(hist_draw(&fx, cb, b, W, H, NULL));
        ASSERT_TRUE(hist_compose(&fx, cx, cb, none, h1, out, moved, P));
        /* at b from nothing: a frame, then 16 */
        ASSERT_TRUE(hist_compose(&fx, cx, cb, none, h2, out, fresh, P));
        for (int i = 0; i < 15; ++i) ASSERT_TRUE(hist_compose(&fx, cx, cb, none, h2, out, i == 14 ? conv : NULL, P));
        int n = 0;
        const double e_moved = hist_diff(moved, conv, P, &n), e_fresh = hist_diff(fresh, conv, P, NULL);
        printf("    %s: against 16 frames there, where occluded (%d px), the history carried over %.4f off, a fresh start %.4f\n", what, n, e_moved, e_fresh);
        EXPECT_GT(n, 2000);
        EXPECT_GT(e_fresh, 0.01);
        EXPECT_LT(e_moved, bound * e_fresh);
        md_compose_history_destroy(fx.gfx, h1);
        md_compose_history_destroy(fx.gfx, h2);
    }

    /* jittered every frame at a still view: as unjittered */
    {
        cam_t c = { .tan_half = 0.3f, .aspect = (float)W / H, .n = 0.1f };
        md_render_camera_t ca = make_camera(&c);
        md_compose_history_t h1 = md_compose_history_create(), h2 = md_compose_history_create();
        ASSERT_TRUE(h1 && h2);
        ASSERT_TRUE(hist_draw(&fx, ca, b, W, H, NULL));
        for (int i = 0; i < 32; ++i) ASSERT_TRUE(hist_compose(&fx, cx, ca, none, h1, out, i == 31 ? conv : NULL, P));
        for (int i = 0; i < 32; ++i) {
            const float jit[2] = { (float)((i * 5) % 8) / 8.0f - 0.4375f, (float)((i * 3) % 8) / 8.0f - 0.4375f };
            ASSERT_TRUE(hist_draw(&fx, ca, b, W, H, jit));
            ASSERT_TRUE(hist_compose(&fx, cx, ca, jit, h2, out, i == 31 ? moved : NULL, P));
        }
        ASSERT_TRUE(hist_draw(&fx, ca, b, W, H, NULL));
        md_compose_history_t h3 = md_compose_history_create();
        ASSERT_TRUE(hist_compose(&fx, cx, ca, none, h3, out, fresh, P));
        const double e_jit = hist_diff(moved, conv, P, NULL), e_fresh = hist_diff(fresh, conv, P, NULL);
        printf("    still, jittered for 32 frames: %.4f off the unjittered 32, a single frame %.4f\n", e_jit, e_fresh);
        EXPECT_LT(e_jit, 0.7 * e_fresh);
        md_compose_history_destroy(fx.gfx, h1);
        md_compose_history_destroy(fx.gfx, h2);
        md_compose_history_destroy(fx.gfx, h3);
    }

    md_gpu_texture_destroy(out);
    md_compose_destroy(cx);
    free(moved); free(fresh); free(conv);
    f_close(&fx);
}

static uint16_t float_to_half(float f);

/* ---- Volumes in the compose ---------------------------------------------------------- */

static md_gpu_texture_t f_tex(fix_t* fx, md_gpu_format_t format, md_gpu_tex_usage_t usage, uint32_t w, uint32_t h, const char* label);
static bool f_upload_tex(fix_t* fx, md_gpu_texture_t t, const void* src, size_t size);

/* A box [-2, 2]^2 x [-14, -10] of world: texture space [0, 1]^3 scaled by 4 */
static void vol_model(float m[16]) {
    memset(m, 0, 16 * sizeof(float));
    m[0] = m[5] = m[10] = 4.0f;
    m[12] = -2.0f; m[13] = -2.0f; m[14] = -14.0f; m[15] = 1.0f;
}

static md_gpu_texture_t f_tex3d(fix_t* fx, uint32_t n, const float* v) {
    md_gpu_texture_desc_t td = {0};
    td.type = MD_GPU_TEX_3D; td.usage = MD_GPU_TEX_SAMPLED; td.width = td.height = td.depth_or_layers = n;
    td.format = MD_GPU_FORMAT_R32_FLOAT; td.label = "volume";
    md_gpu_texture_t t = md_gpu_texture_create(fx->gfx, &td);
    md_gpu_tex_region_t r = {0};
    if (t && !md_gpu_upload_texture(fx->gfx, t, &r, v, (size_t)n * n * n * 4)) return 0;
    return t;
}

/* The interval of the ray inside the sphere (c, r); false if it misses */
static bool ray_sphere(ray_t r, const double c[3], double rad, double* t0, double* t1) {
    double oc[3] = { r.o[0] - c[0], r.o[1] - c[1], r.o[2] - c[2] };
    double b = dot3(oc, r.d), cc = dot3(oc, oc) - rad * rad, disc = b * b - cc;
    if (disc < 0) return false;
    *t0 = -b - sqrt(disc); *t1 = -b + sqrt(disc);
    return true;
}

/* The interval of the ray inside the box [lo, hi] */
static bool ray_box(ray_t r, const double lo[3], const double hi[3], double* t0, double* t1) {
    double a = -1e30, b = 1e30;
    for (int k = 0; k < 3; ++k) {
        if (fabs(r.d[k]) < 1e-15) { if (r.o[k] < lo[k] || r.o[k] > hi[k]) return false; continue; }
        double u = (lo[k] - r.o[k]) / r.d[k], v = (hi[k] - r.o[k]) / r.d[k];
        a = fmax(a, fmin(u, v)); b = fmin(b, fmax(u, v));
    }
    *t0 = fmax(a, 0.0); *t1 = b;
    return *t0 < *t1;
}

static void unlit_shading(md_compose_shading_t* sh) {   /* BASIC, no light, ambient 1, linear: a colour shows as it is */
    memset(sh, 0, sizeof(*sh));
    sh->mode = MD_COMPOSE_SHADING_BASIC;
    sh->linear_colors = true;
    sh->light_dir[2] = 1.0f;
    sh->ambient = 1.0f;
}

/* Volumes composited with what md_render drew, against analytic references:
   - emission of a constant field through a constant transfer function: the
     radiance c (1 - T) and the transmittance (1 - alpha)^(150 x the path in
     texture space), cut by the box, a plane and an opaque sphere inside it
     (white, seen through what is left), perspective and orthographic
   - an isosurface of a distance field: a sphere, its shading against the
     analytic sphere's at the analytic hit
   - optical density: an invisible isosurface (coverage 0) absorbing outside a
     ball, around an opaque sphere inside the ball, then around a transparent
     one (its front a layer met inside the volume) */
UTEST(render, compose_volumes) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_gpu_device_info_t info;
    md_gpu_device_info(fx.dev, &info);
    const bool layers_ok = info.fragment_stores;
    const uint32_t W = 96, H = 72, P = W * H, N = 48;
    const double box_lo[3] = { -2, -2, -14 }, box_hi[3] = { 2, 2, -10 }, ctr[3] = { 0, 0, -12 };
    md_compose_ctx_t cx = md_compose_create(fx.dev);
    ASSERT_TRUE(cx != NULL);
    md_gpu_texture_t out = f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_STORAGE, W, H, "compose");
    uint16_t* px = malloc(P * 8);

    /* the fields: constant, and the distance from the box's centre in world units */
    float* fc = malloc(N * N * N * 4);
    float* fd = malloc(N * N * N * 4);
    for (uint32_t z = 0; z < N; ++z) for (uint32_t y = 0; y < N; ++y) for (uint32_t x = 0; x < N; ++x) {
        const size_t i = ((size_t)z * N + y) * N + x;
        const double u[3] = { (x + 0.5) / N - 0.5, (y + 0.5) / N - 0.5, (z + 0.5) / N - 0.5 };
        fc[i] = 0.5f;
        fd[i] = (float)(4.0 * sqrt(dot3(u, u)));
    }
    md_gpu_texture_t vc = f_tex3d(&fx, N, fc), vdist = f_tex3d(&fx, N, fd);
    ASSERT_TRUE(vc && vdist);
    const uint8_t tfc[3] = { 200, 120, 40 }, tfa = 3;
    uint32_t tf[16];
    for (int i = 0; i < 16; ++i) tf[i] = tfc[0] | (tfc[1] << 8) | (tfc[2] << 16) | ((uint32_t)tfa << 24);
    md_gpu_texture_t tft = f_tex(&fx, MD_GPU_FORMAT_RGBA8_UNORM, MD_GPU_TEX_SAMPLED, 16, 1, "transfer");
    ASSERT_TRUE(f_upload_tex(&fx, tft, tf, sizeof(tf)));
    const cf3 tfl = c_srgb(cf(tfc[0] / 255.0f, tfc[1] / 255.0f, tfc[2] / 255.0f));
    const double alpha = tfa / 255.0;

    /* an opaque white sphere inside the box, or nothing */
    const float opq[3] = { 0.3f, -0.2f, -11.8f };
    const double opq_c[3] = { opq[0], opq[1], opq[2] }, opq_r = 0.7;
    md_render_batch_t ob = {0};
    ob.key = 1; ob.kind = MD_RENDER_SPHERES; ob.count = 1; ob.points.count = 1; ob.points.position = f_buf(&fx, opq, 12);
    ob.style.spheres.radius_add = (float)opq_r; ob.color.mode = MD_RENDER_COLOR_UNIFORM; ob.color.uniform = 0xFFFFFFFFu;

    for (int ortho = 0; ortho < 2; ++ortho) {
        cam_t c = ortho ? (cam_t){ .ortho = true, .half_h = 3.0f, .aspect = (float)W / H, .n = 0.0f, .far_ = 100.0f }
                        : (cam_t){ .tan_half = 0.25f, .aspect = (float)W / H, .n = 0.1f };
        md_render_camera_t cam = make_camera(&c);
        for (int cut = 0; cut < 2; ++cut) {
            md_render_frame_t f = frame_of(W, H, cam, &ob, 1);
            ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
            md_compose_volume_t v = {0};
            v.field = vc;
            vol_model(v.model);
            v.clip_max[0] = v.clip_max[1] = v.clip_max[2] = 1.0f;
            v.transfer = tft; v.transfer_range[0] = 0.0f; v.transfer_range[1] = 1.0f;
            if (cut) { v.plane_count = 1; v.planes[0][0] = 1.0f; v.planes[0][3] = -0.4f; }   /* x >= 0.4 kept */
            md_compose_desc_t d = {0};
            d.camera = cam; d.target = out; d.volumes = &v; d.volume_count = 1; d.frame = 3;
            unlit_shading(&d.shading);
            ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d));
            ASSERT_TRUE(f_read(&fx, out, px, P * 8));
            int bad = 0, through = 0, onto = 0;
            double worst = 0;
            for (uint32_t y = 0; y < H; ++y) for (uint32_t x = 0; x < W; ++x) {
                const size_t p = (size_t)y * W + x;
                ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
                double t0, t1, s0, s1;
                bool in = ray_box(r, box_lo, box_hi, &t0, &t1);
                const bool hit = ray_sphere(r, opq_c, opq_r, &s0, &s1) && s0 > 0;
                if (cut && in) {        /* x >= -2 + 0.4 x 4 = -0.4 */
                    if (fabs(r.d[0]) < 1e-12) { if (r.o[0] < -0.4) in = false; }
                    else { const double tx = (-0.4 - r.o[0]) / r.d[0]; if (r.d[0] > 0) t0 = fmax(t0, tx); else t1 = fmin(t1, tx); in = t0 < t1; }
                }
                if (in && hit) t1 = fmin(t1, s0);
                const double len = in ? fmax(t1 - t0, 0.0) / 4.0 : 0.0;       /* texture space */
                const double T = pow(1.0 - alpha, 150.0 * len);
                const double e[4] = { tfl.x * (1 - T) + (hit ? T : 0), tfl.y * (1 - T) + (hit ? T : 0), tfl.z * (1 - T) + (hit ? T : 0), hit ? 1.0 : 1 - T };
                /* not judged: a pixel the box's or the plane's or the sphere's edge crosses */
                bool edge = false;
                for (int k = 0; k < 4 && !edge; ++k) {
                    ray_t q = pixel_ray(&c, W, H, x + 0.5 + (k & 1 ? 0.6 : -0.6), y + 0.5 + (k & 2 ? 0.6 : -0.6));
                    double a0, a1, b0, b1;
                    bool qin = ray_box(q, box_lo, box_hi, &a0, &a1), qhit = ray_sphere(q, opq_c, opq_r, &b0, &b1);
                    if (cut && qin) qin = qin && (q.o[0] + q.d[0] * a1 >= -0.4 || q.o[0] + q.d[0] * a0 >= -0.4);
                    const bool qcut = cut && ((q.o[0] + q.d[0] * a0 < -0.4) != (r.o[0] + r.d[0] * t0 < -0.4));
                    edge = qin != in || qhit != hit || qcut;
                }
                if (edge) continue;
                through += in && !hit;
                onto    += in && hit;
                for (int k = 0; k < 4; ++k) {
                    const double err = fabs(half_bits_to_float(px[4 * p + k]) - e[k]);
                    worst = fmax(worst, err);
                    if (err > 4e-3) { bad++; if (bad < 6) printf("    emission%s%s pixel (%u, %u) channel %d: %g against %g\n", ortho ? ", orthographic" : "", cut ? ", cut" : "", x, y, k, half_bits_to_float(px[4 * p + k]), e[k]); }
                }
            }
            printf("    emission%s%s: %d pixels through the volume, %d onto the sphere in it; %.4f off at most\n",
                   ortho ? ", orthographic" : "", cut ? ", cut by a plane" : "", through, onto, worst);
            EXPECT_EQ(0, bad);
            EXPECT_GT(through, 300);
            EXPECT_GT(onto, 100);
        }

        /* an isosurface of the distance: a sphere of radius 1.3 about the box's centre, opaque, lit; through
           the pixels' centres, then through a jittered sample */
        uint8_t* cov0 = malloc(P);      /* the pixels covered through their centres */
        for (int jit = 0; jit < 2; ++jit) {
            const double jx = jit ? 0.37 : 0.0, jy = jit ? -0.29 : 0.0;
            md_render_frame_t f = frame_of(W, H, cam, NULL, 0);
            ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
            md_compose_volume_t v = {0};
            v.field = vdist;
            vol_model(v.model);
            v.clip_max[0] = v.clip_max[1] = v.clip_max[2] = 1.0f;
            v.iso_count = 1; v.iso_values[0] = 1.3f;
            v.iso_colors[0][0] = 0.9f; v.iso_colors[0][1] = 0.5f; v.iso_colors[0][2] = 0.2f; v.iso_colors[0][3] = 1.0f;
            md_compose_desc_t d = {0};
            d.camera = cam; d.target = out; d.volumes = &v; d.volume_count = 1;
            d.jitter[0] = (float)jx; d.jitter[1] = (float)jy;
            md_compose_shading_t* sh = &d.shading;
            sh->mode = MD_COMPOSE_SHADING_PBR; sh->linear_colors = true;
            sh->light_dir[0] = 0.4f; sh->light_dir[1] = 0.6f; sh->light_dir[2] = 0.7f; sh->light_strength = 1.0f;
            for (int i = 0; i < 3; ++i) { sh->dir_radiance[i] = 2.7f; sh->sky_radiance[i] = 0.59f; sh->ground_radiance[i] = 0.49f; }
            sh->roughness = 0.4f; sh->f0 = 0.04f;
            ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d));
            ASSERT_TRUE(f_read(&fx, out, px, P * 8));
            int bad = 0, covered = 0, moved = 0;
            double worst = 0;
            for (size_t p = 0; p < P; ++p) {
                const uint8_t on = half_bits_to_float(px[4 * p + 3]) > 0.5f;
                if (jit) moved += on != cov0[p]; else cov0[p] = on;
            }
            for (uint32_t y = 0; y < H; ++y) for (uint32_t x = 0; x < W; ++x) {
                const size_t p = (size_t)y * W + x;
                ray_t r = pixel_ray(&c, W, H, x + 0.5 + jx, y + 0.5 + jy);
                double t0, t1, u0, u1;
                const bool hit = ray_sphere(r, ctr, 1.3, &t0, &t1);
                /* a voxel (1/12) from the silhouette either way */
                const bool inner = ray_sphere(r, ctr, 1.3 - 0.12, &u0, &u1), outer = ray_sphere(r, ctr, 1.3 + 0.12, &u0, &u1);
                if (inner != outer) continue;
                const double a = half_bits_to_float(px[4 * p + 3]);
                if (!hit) { if (a != 0.0) bad++; continue; }
                covered++;
                double hp[3], n[3];
                for (int k = 0; k < 3; ++k) hp[k] = r.o[k] + r.d[k] * t0;
                for (int k = 0; k < 3; ++k) n[k] = (hp[k] - ctr[k]) / 1.3;
                c_lit_t l = c_shade(sh, cf(0.9f, 0.5f, 0.2f), cf((float)-r.d[0], (float)-r.d[1], (float)-r.d[2]), cf((float)n[0], (float)n[1], (float)n[2]), 1.0f);
                const double e[4] = { l.d.x + l.s.x, l.d.y + l.s.y, l.d.z + l.s.z, 1.0 };
                for (int k = 0; k < 4; ++k) {
                    const double err = fabs(half_bits_to_float(px[4 * p + k]) - e[k]);
                    worst = fmax(worst, err);
                    if (err > 0.02) { bad++; if (bad < 6) printf("    isosurface%s%s pixel (%u, %u) channel %d: %g against %g\n", ortho ? ", orthographic" : "", jit ? ", jittered" : "", x, y, k, half_bits_to_float(px[4 * p + k]), e[k]); }
                }
            }
            printf("    isosurface%s%s: %d pixels on it, against the analytic sphere %.4f off at most; %d covered or not as without\n",
                   ortho ? ", orthographic" : "", jit ? ", jittered" : "", covered, worst, moved);
            EXPECT_EQ(0, bad);
            EXPECT_GT(covered, 300);
            if (jit) EXPECT_GT(moved, 10);  /* the silhouette moved with the sample */
        }
        free(cov0);

        /* optical density: an isosurface of coverage 0 (radius 1.5) absorbing,
           around an opaque white sphere, then around a transparent one */
        for (int inner_layers = 0; inner_layers < 2; ++inner_layers) {
            if (inner_layers && !layers_ok) break;
            const double sig = 0.6, R = 1.5, rs = 0.6, ta = 0.5;
            const float sp[3] = { (float)ctr[0], (float)ctr[1], (float)ctr[2] };
            md_render_batch_t b = {0};
            b.key = 7; b.kind = MD_RENDER_SPHERES; b.count = 1; b.points.count = 1; b.points.position = f_buf(&fx, sp, 12);
            b.style.spheres.radius_add = (float)rs; b.color.mode = MD_RENDER_COLOR_UNIFORM; b.color.uniform = 0xFFFFFFFFu;
            if (inner_layers) b.color.transparency = (float)(1.0 - ta);
            md_render_frame_t f = frame_of(W, H, cam, &b, 1);
            ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
            md_compose_volume_t v = {0};
            v.field = vdist;
            vol_model(v.model);
            v.clip_max[0] = v.clip_max[1] = v.clip_max[2] = 1.0f;
            v.iso_count = 1; v.iso_values[0] = (float)R; v.iso_densities[0] = (float)sig;
            v.iso_colors[0][0] = v.iso_colors[0][1] = v.iso_colors[0][2] = 1.0f;     /* coverage 0 */
            md_compose_desc_t d = {0};
            d.camera = cam; d.target = out; d.volumes = &v; d.volume_count = 1;
            unlit_shading(&d.shading);
            ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d));
            ASSERT_TRUE(f_read(&fx, out, px, P * 8));
            int bad = 0, judged = 0;
            double worst = 0;
            for (uint32_t y = 0; y < H; ++y) for (uint32_t x = 0; x < W; ++x) {
                const size_t p = (size_t)y * W + x;
                ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
                double a0, a1, b0, b1, u0, u1;
                /* "inside": the distance field's value at or above the isovalue is inside (v >= 0), so the
                   absorbing part is OUTSIDE radius R within the box; the ray's path in the box minus the ball */
                double t0, t1;
                if (!ray_box(r, box_lo, box_hi, &t0, &t1)) continue;
                bool box_edge = false;
                for (int k = 0; k < 4; ++k) {
                    ray_t q = pixel_ray(&c, W, H, x + 0.5 + (k & 1 ? 0.6 : -0.6), y + 0.5 + (k & 2 ? 0.6 : -0.6));
                    double q0, q1;
                    box_edge |= !ray_box(q, box_lo, box_hi, &q0, &q1);
                }
                if (box_edge) continue;
                const bool ball = ray_sphere(r, ctr, R, &a0, &a1);
                const bool hit  = ray_sphere(r, ctr, rs, &b0, &b1);
                /* not judged near the silhouettes */
                if (ray_sphere(r, ctr, R - 0.1, &u0, &u1) != ray_sphere(r, ctr, R + 0.1, &u0, &u1)) continue;
                if (ray_sphere(r, ctr, rs - 0.05, &u0, &u1) != ray_sphere(r, ctr, rs + 0.05, &u0, &u1)) continue;
                double C = 0, T = 1, t = t0;
                /* the absorbing stretches: [t0, a0] and [a1, t1] when the ray meets the ball, else [t0, t1] */
                #define ABSORB_TO(tt) do { double e0 = t, e1 = (tt); if (ball) { double s = fmax(0, fmin(e1, a0) - e0) + fmax(0, e1 - fmax(e0, a1)); T *= exp(-sig * s); } else T *= exp(-sig * (e1 - e0)); t = (tt); } while (0)
                if (hit && !inner_layers) {
                    ABSORB_TO(b0);
                    C += T; T = 0;
                } else if (hit) {       /* a sphere is one surface to md_render: its front, a layer */
                    ABSORB_TO(b0); C += T * ta; T *= 1 - ta;
                    ABSORB_TO(t1);
                } else {
                    ABSORB_TO(t1);
                }
                #undef ABSORB_TO
                judged++;
                const double e[4] = { C, C, C, 1 - T };
                for (int k = 0; k < 4; ++k) {
                    const double err = fabs(half_bits_to_float(px[4 * p + k]) - e[k]);
                    worst = fmax(worst, err);
                    if (err > 6e-3) { bad++; if (bad < 6) printf("    density%s%s pixel (%u, %u) channel %d: %g against %g\n", ortho ? ", orthographic" : "", inner_layers ? ", layers" : "", x, y, k, half_bits_to_float(px[4 * p + k]), e[k]); }
                }
            }
            printf("    density%s, %s: %d pixels; %.4f off at most\n", ortho ? ", orthographic" : "", inner_layers ? "a transparent sphere's layers inside" : "an opaque sphere inside", judged, worst);
            EXPECT_EQ(0, bad);
            EXPECT_GT(judged, 1000);
        }
    }
    md_gpu_texture_destroy(vc); md_gpu_texture_destroy(vdist); md_gpu_texture_destroy(tft); md_gpu_texture_destroy(out);
    md_compose_destroy(cx);
    free(px); free(fc); free(fd);
    f_close(&fx);
}

/* An isosurface's colour and normal from the volumes beside its field: the
   distance field's sphere (radius 1.3) under BASIC shading without light, so
   a colour shows as it is: times a constant colour volume; through a colour
   map of a colour field (the world's x), with an isoline where it is 0; and,
   lit, with a normals volume of one direction (the view's +z) for every
   point */
/* Two volumes overlapping, each with an opaque isosurface sphere: the nearer sphere along each ray, against the
   analytic one. The rays cross one volume, the other or both, and skip their empty space (md_compose's blocks)
   only where every volume they are in is empty, up to where the next begins: the second sphere is 0.2 A inside
   its box's faces, less than a block (0.67 A), so a skip that ran on into the second box would miss it. */
UTEST(render, compose_two_volumes) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 128, H = 96, P = W * H, N = 48;
    md_compose_ctx_t cx = md_compose_create(fx.dev);
    ASSERT_TRUE(cx != NULL);
    md_gpu_texture_t out = f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_STORAGE, W, H, "compose");
    uint16_t* px = malloc(P * 8);
    /* the distance from the box's centre in world units (the box 4 A wide) */
    float* fd = malloc(N * N * N * 4);
    for (uint32_t z = 0; z < N; ++z) for (uint32_t y = 0; y < N; ++y) for (uint32_t x = 0; x < N; ++x) {
        const double u[3] = { (x + 0.5) / N - 0.5, (y + 0.5) / N - 0.5, (z + 0.5) / N - 0.5 };
        fd[((size_t)z * N + y) * N + x] = (float)(4.0 * sqrt(dot3(u, u)));
    }
    md_gpu_texture_t vdist = f_tex3d(&fx, N, fd);
    ASSERT_TRUE(vdist);
    /* A: the box [-2, 2]^2 x [-14, -10]; B: it moved by (1.5, 0.8, -1); spheres of radius 1 and 1.8 about their centres */
    const double ctr[2][3] = { { 0, 0, -12 }, { 1.5, 0.8, -13 } }, rads[2] = { 1.0, 1.8 };
    const float col[2][3] = { { 0.9f, 0.5f, 0.2f }, { 0.2f, 0.4f, 0.9f } };
    md_compose_volume_t v[2];
    memset(v, 0, sizeof(v));
    for (int k = 0; k < 2; ++k) {
        v[k].field = vdist;
        vol_model(v[k].model);
        v[k].model[12] += (float)(ctr[k][0] - ctr[0][0]); v[k].model[13] += (float)(ctr[k][1] - ctr[0][1]); v[k].model[14] += (float)(ctr[k][2] - ctr[0][2]);
        v[k].clip_max[0] = v[k].clip_max[1] = v[k].clip_max[2] = 1.0f;
        v[k].iso_count = 1; v[k].iso_values[0] = (float)rads[k];
        for (int i = 0; i < 3; ++i) v[k].iso_colors[0][i] = col[k][i];
        v[k].iso_colors[0][3] = 1.0f;
    }
    cam_t c = { .tan_half = 0.25f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    md_render_frame_t f = frame_of(W, H, cam, NULL, 0);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_compose_desc_t d = {0};
    d.camera = cam; d.target = out; d.volumes = v; d.volume_count = 2;
    md_compose_shading_t* sh = &d.shading;
    sh->mode = MD_COMPOSE_SHADING_PBR; sh->linear_colors = true;
    sh->light_dir[0] = 0.4f; sh->light_dir[1] = 0.6f; sh->light_dir[2] = 0.7f; sh->light_strength = 1.0f;
    for (int i = 0; i < 3; ++i) { sh->dir_radiance[i] = 2.7f; sh->sky_radiance[i] = 0.59f; sh->ground_radiance[i] = 0.49f; }
    sh->roughness = 0.4f; sh->f0 = 0.04f;
    ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d));
    ASSERT_TRUE(f_read(&fx, out, px, P * 8));
    int bad = 0, on[2] = { 0, 0 }, empty = 0;
    double worst = 0;
    for (uint32_t y = 0; y < H; ++y) for (uint32_t x = 0; x < W; ++x) {
        const size_t p = (size_t)y * W + x;
        ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
        double t[2], u0, u1, w;
        bool hit[2], unsure = false;
        for (int k = 0; k < 2; ++k) {
            hit[k] = ray_sphere(r, ctr[k], rads[k], &t[k], &w);
            /* a voxel (1/12) from the silhouette either way */
            unsure |= ray_sphere(r, ctr[k], rads[k] - 0.12, &u0, &u1) != ray_sphere(r, ctr[k], rads[k] + 0.12, &u0, &u1);
        }
        if (unsure || (hit[0] && hit[1] && fabs(t[0] - t[1]) < 0.1)) continue;   /* where the spheres cut each other */
        const double a = half_bits_to_float(px[4 * p + 3]);
        if (!hit[0] && !hit[1]) { empty++; if (a != 0.0) bad++; continue; }
        const int k = hit[0] && (!hit[1] || t[0] < t[1]) ? 0 : 1;
        on[k]++;
        double n[3];
        for (int i = 0; i < 3; ++i) n[i] = (r.o[i] + r.d[i] * t[k] - ctr[k][i]) / rads[k];
        c_lit_t l = c_shade(sh, cf(col[k][0], col[k][1], col[k][2]), cf((float)-r.d[0], (float)-r.d[1], (float)-r.d[2]), cf((float)n[0], (float)n[1], (float)n[2]), 1.0f);
        const double e[4] = { l.d.x + l.s.x, l.d.y + l.s.y, l.d.z + l.s.z, 1.0 };
        for (int i = 0; i < 4; ++i) {
            const double err = fabs(half_bits_to_float(px[4 * p + i]) - e[i]);
            worst = fmax(worst, err);
            if (err > 0.02) { bad++; if (bad < 6) printf("    pixel (%u, %u), sphere %d, channel %d: %g against %g\n", x, y, k, i, half_bits_to_float(px[4 * p + i]), e[i]); }
        }
    }
    printf("    %d pixels on the first sphere, %d on the second, %d on neither: %.4f off at most\n", on[0], on[1], empty, worst);
    EXPECT_EQ(0, bad);
    EXPECT_GT(on[0], 300);
    EXPECT_GT(on[1], 300);
    EXPECT_GT(empty, 300);
    md_gpu_texture_destroy(vdist);
    free(fd); free(px);
    md_compose_destroy(cx);
    f_close(&fx);
}

UTEST(render, compose_volume_coloring) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 96, H = 72, P = W * H, N = 48, NC = 16;
    const double ctr[3] = { 0, 0, -12 }, R = 1.3;
    cam_t c = { .tan_half = 0.25f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    md_compose_ctx_t cx = md_compose_create(fx.dev);
    ASSERT_TRUE(cx != NULL);
    md_gpu_texture_t out = f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_STORAGE, W, H, "compose");
    uint16_t* px = malloc(P * 8);
    float* fd = malloc(N * N * N * 4);
    float* fx_ = malloc(NC * NC * NC * 4);
    uint32_t* cv = malloc(NC * NC * NC * 4);
    uint32_t* nv = malloc(NC * NC * NC * 4);
    for (uint32_t z = 0; z < N; ++z) for (uint32_t y = 0; y < N; ++y) for (uint32_t x = 0; x < N; ++x) {
        const double u[3] = { (x + 0.5) / N - 0.5, (y + 0.5) / N - 0.5, (z + 0.5) / N - 0.5 };
        fd[((size_t)z * N + y) * N + x] = (float)(4.0 * sqrt(dot3(u, u)));
    }
    for (uint32_t z = 0; z < NC; ++z) for (uint32_t y = 0; y < NC; ++y) for (uint32_t x = 0; x < NC; ++x) {
        const size_t i = ((size_t)z * NC + y) * NC + x;
        fx_[i] = (float)(4.0 * (x + 0.5) / NC - 2.0);          /* the world's x */
        cv[i]  = 128u | (255u << 8) | (64u << 16) | (255u << 24);
        nv[i]  = 128u | (128u << 8) | (255u << 16) | (255u << 24);   /* +z */
    }
    md_gpu_texture_t vdist = f_tex3d(&fx, N, fd), vx = f_tex3d(&fx, NC, fx_);
    md_gpu_texture_desc_t td = {0};
    td.type = MD_GPU_TEX_3D; td.usage = MD_GPU_TEX_SAMPLED; td.width = td.height = td.depth_or_layers = NC;
    td.format = MD_GPU_FORMAT_RGBA8_UNORM; td.label = "colours";
    md_gpu_texture_t vcol = md_gpu_texture_create(fx.gfx, &td);
    td.label = "normals";
    md_gpu_texture_t vnrm = md_gpu_texture_create(fx.gfx, &td);
    md_gpu_tex_region_t rg = {0};
    ASSERT_TRUE(vdist && vx && vcol && vnrm);
    ASSERT_TRUE(md_gpu_upload_texture(fx.gfx, vcol, &rg, cv, NC * NC * NC * 4) && md_gpu_upload_texture(fx.gfx, vnrm, &rg, nv, NC * NC * NC * 4));
    uint32_t ramp[256];
    for (int i = 0; i < 256; ++i) ramp[i] = (uint32_t)(255 - i) | ((uint32_t)i << 16) | (255u << 24);   /* red to blue */
    md_gpu_texture_t cmap = f_tex(&fx, MD_GPU_FORMAT_RGBA8_UNORM, MD_GPU_TEX_SAMPLED, 256, 1, "colour map");
    ASSERT_TRUE(f_upload_tex(&fx, cmap, ramp, sizeof(ramp)));
    md_render_frame_t f = frame_of(W, H, cam, NULL, 0);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));

    for (int run = 0; run < 3; ++run) {
        md_compose_volume_t v = {0};
        v.field = vdist;
        vol_model(v.model);
        v.clip_max[0] = v.clip_max[1] = v.clip_max[2] = 1.0f;
        v.iso_count = 1; v.iso_values[0] = (float)R;
        for (int k = 0; k < 4; ++k) v.iso_colors[0][k] = 1.0f;
        md_compose_desc_t d = {0};
        d.camera = cam; d.target = out; d.volumes = &v; d.volume_count = 1;
        unlit_shading(&d.shading);
        if (run == 0) v.color_volume = vcol;
        if (run == 1) {
            v.color_field = vx; v.color_map = cmap; v.color_range[0] = (float)-R; v.color_range[1] = (float)R;
            v.isoline_count = 1; v.isoline_values[0] = 0.0f; v.isoline_width = 1.5f;
        }
        md_compose_shading_t* sh = &d.shading;
        if (run == 2) {
            v.normals = vnrm;
            sh->mode = MD_COMPOSE_SHADING_PBR;
            sh->light_dir[0] = 0.4f; sh->light_dir[1] = 0.6f; sh->light_dir[2] = 0.7f; sh->light_strength = 1.0f;
            for (int i = 0; i < 3; ++i) { sh->dir_radiance[i] = 2.7f; sh->sky_radiance[i] = 0.59f; sh->ground_radiance[i] = 0.49f; }
            sh->roughness = 0.4f; sh->f0 = 0.04f;
        }
        ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d));
        ASSERT_TRUE(f_read(&fx, out, px, P * 8));
        int bad = 0, judged = 0, line = 0;
        double worst = 0;
        for (uint32_t y = 0; y < H; ++y) for (uint32_t x = 0; x < W; ++x) {
            const size_t p = (size_t)y * W + x;
            ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
            double t0, t1, u0, u1;
            if (!ray_sphere(r, ctr, R - 0.12, &t0, &t1) || !ray_sphere(r, ctr, R, &t0, &t1) || !ray_sphere(r, ctr, R + 0.12, &u0, &u1)) continue;
            const double hx = r.o[0] + r.d[0] * t0;
            const double pxw = 2.0 * c.tan_half * -(r.o[2] + r.d[2] * t0) / H;     /* a pixel's size there */
            double e[3];
            if (run == 0) { e[0] = 128 / 255.0; e[1] = 1.0; e[2] = 64 / 255.0; }
            double tol = 0.012;
            if (run == 1) {
                const double t = (hx + R) / (2 * R);
                /* the map's texels at (i + 0.5) / 256, clamped at its ends */
                const double u = fmin(fmax(t * 256 - 0.5, 0.0), 255.0) / 255.0;
                e[0] = 1 - u; e[1] = 0; e[2] = u;
                /* the line: |x| / (a pixel's x there) pixels from it, near the middle of the view where the
                   surface faces it; dark core over a light rim */
                const double dpx = fabs(hx) / pxw;
                if (dpx < 4.0) {
                    const double w = 1.5, core = fmin(fmax(0.5 * w + 0.5 - dpx, 0.0), 1.0), rim = fmin(fmax(0.5 * (w + 2.0) + 0.5 - dpx, 0.0), 1.0);
                    for (int k = 0; k < 3; ++k) { e[k] += (0.95 - e[k]) * rim; e[k] += (0.02 - e[k]) * core; }
                    tol = 0.06;
                    line += core > 0.5;
                }
            } else if (run == 2) {
                c_lit_t l = c_shade(sh, cf(1, 1, 1), cf((float)-r.d[0], (float)-r.d[1], (float)-r.d[2]), cf(0, 0.0039f, 1), 1.0f);
                e[0] = l.d.x + l.s.x; e[1] = l.d.y + l.s.y; e[2] = l.d.z + l.s.z;
            }
            judged++;
            for (int k = 0; k < 3; ++k) {
                const double err = fabs(half_bits_to_float(px[4 * p + k]) - e[k]);
                worst = fmax(worst, err);
                if (err > tol) { bad++; if (bad < 6) printf("    %s pixel (%u, %u) channel %d: %g against %g\n", run == 0 ? "colour volume" : run == 1 ? "colour field" : "normals", x, y, k, half_bits_to_float(px[4 * p + k]), e[k]); }
            }
        }
        printf("    %s: %d pixels; %.4f off at most%s\n", run == 0 ? "a colour volume" : run == 1 ? "a colour field through a map" : "a normals volume", judged, worst,
               run == 1 ? (line ? ", with the isoline" : ", NO isoline") : "");
        EXPECT_EQ(0, bad);
        EXPECT_GT(judged, 300);
        if (run == 1) EXPECT_GT(line, 10);
    }
    md_gpu_texture_destroy(vdist); md_gpu_texture_destroy(vx); md_gpu_texture_destroy(vcol); md_gpu_texture_destroy(vnrm);
    md_gpu_texture_destroy(cmap); md_gpu_texture_destroy(out);
    md_compose_destroy(cx);
    free(px); free(fd); free(fx_); free(cv); free(nv);
    f_close(&fx);
}

/* The opaque twin: a frame without transparent layers, slices or volumes is
   composed by compose_opaque, with a slice (behind the camera, so no ray meets
   it) by compose; lit, with ambient occlusion and shadows, the two images are
   the same to the bit. */
UTEST(render, compose_opaque_twin) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 96, H = 72, P = W * H;
    cam_t c = { .tan_half = 0.5f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    const float sp[12] = { -1.8f, -0.5f, -9.0f,   0.0f, 0.4f, -9.8f,   1.7f, -0.4f, -8.8f,   0.2f, -2.0f, -9.3f };
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = 4; b.points.count = 4; b.points.position = f_buf(&fx, sp, sizeof(sp));
    b.style.spheres.radius_add = 1.6f;
    b.color.mode = MD_RENDER_COLOR_UNIFORM; b.color.uniform = 0xFF60A0E0u;
    md_render_frame_t f = frame_of(W, H, cam, &b, 1);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_compose_ctx_t cx = md_compose_create(fx.dev);
    ASSERT_TRUE(cx != NULL);
    md_gpu_texture_t out = f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_STORAGE, W, H, "compose");
    uint16_t* img[2] = { malloc(P * 8), malloc(P * 8) };
    md_compose_slice_t sl = {0};
    sl.rect[0] = 4.0f; sl.rect[5] = 4.0f; sl.rect[10] = 1.0f; sl.rect[12] = -2.0f; sl.rect[13] = -2.0f; sl.rect[14] = 5.0f; sl.rect[15] = 1.0f;
    sl.edge[0] = sl.edge[1] = sl.edge[2] = 1.0f; sl.edge[3] = 1.0f; sl.edge_px = 1.0f;     /* its edge alone, behind the camera */
    char ran[2][48] = { "", "" };       /* the compose kernel each ran */
    md_gpu_timing_t tm[64];
    for (int i = 0; i < 2; ++i) {
        md_compose_desc_t d = {0};
        d.camera = cam; d.target = out;
        d.slices = i ? &sl : NULL; d.slice_count = i ? 1 : 0;
        d.shading.mode = MD_COMPOSE_SHADING_PBR;
        d.shading.light_dir[0] = 0.4f; d.shading.light_dir[1] = 0.6f; d.shading.light_dir[2] = 0.7f;
        d.shading.light_strength = 1.0f;
        for (int k = 0; k < 3; ++k) { d.shading.dir_radiance[k] = 2.7f; d.shading.sky_radiance[k] = 0.59f; d.shading.ground_radiance[k] = 0.49f; }
        d.shading.roughness = 0.4f; d.shading.f0 = 0.04f;
        d.ao = 1.0f; d.shadows = true; d.light_radius = 0.1f; d.frame = 3;
        md_gpu_stream_profile(fx.gfx, true);
        ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d));
        ASSERT_TRUE(f_read(&fx, out, img[i], P * 8));
        const size_t n = md_gpu_stream_profile_take(fx.gfx, tm, 64);
        md_gpu_stream_profile(fx.gfx, false);
        for (size_t k = 0; k < n && k < 64; ++k) if (strncmp(tm[k].name, "md_compose.compose", 18) == 0) snprintf(ran[i], sizeof(ran[i]), "%s", tm[k].name);
    }
    int lit = 0, off = 0;
    for (uint32_t p = 0; p < P; ++p) {
        lit += half_bits_to_float(img[0][4 * p + 3]) > 0.5f;
        off += memcmp(img[0] + 4 * p, img[1] + 4 * p, 8) != 0;
    }
    printf("    without the slice: %s; with it: %s; %d pixels lit, %d differ\n", ran[0], ran[1], lit, off);
    EXPECT_STREQ("md_compose.compose_opaque", ran[0]);
    EXPECT_STREQ("md_compose.compose", ran[1]);
    EXPECT_GT(lit, (int)(P / 5));
    EXPECT_EQ(0, off);
    md_gpu_texture_destroy(out);
    md_compose_destroy(cx);
    free(img[0]); free(img[1]);
    f_close(&fx);
}

/* Slices: a rectangle x in [-1.5, 1.5], y in [-1, 1] at z -12 facing the
   view (orthographic, a pixel 1/16 of a unit), showing the world's x through
   a red-to-blue map at opacity 0.6: inside it, 0.6 of the map's colour and
   coverage 0.6; over an opaque white sphere behind it, that over the sphere;
   behind an opaque sphere in front of it, the sphere alone. Its edge: within
   its width of the border, white over a dark halo; outside it, nothing. */
UTEST(render, compose_slices) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 128, H = 96, P = W * H, NC = 16;
    cam_t c = { .ortho = true, .half_h = 3.0f, .aspect = (float)W / H, .n = 0.0f, .far_ = 100.0f };
    md_render_camera_t cam = make_camera(&c);
    const double ppu = H / (2.0 * c.half_h);       /* pixels per unit: 16 */
    md_compose_ctx_t cx = md_compose_create(fx.dev);
    ASSERT_TRUE(cx != NULL);
    md_gpu_texture_t out = f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_STORAGE, W, H, "compose");
    uint16_t* px = malloc(P * 8);
    float* fx_ = malloc(NC * NC * NC * 4);
    for (uint32_t z = 0; z < NC; ++z) for (uint32_t y = 0; y < NC; ++y) for (uint32_t x = 0; x < NC; ++x)
        fx_[((size_t)z * NC + y) * NC + x] = (float)(4.0 * (x + 0.5) / NC - 2.0);          /* the world's x over the box */
    md_gpu_texture_t vx = f_tex3d(&fx, NC, fx_);
    uint32_t ramp[256];
    for (int i = 0; i < 256; ++i) ramp[i] = (uint32_t)(255 - i) | ((uint32_t)i << 16) | (255u << 24);
    md_gpu_texture_t cmap = f_tex(&fx, MD_GPU_FORMAT_RGBA8_UNORM, MD_GPU_TEX_SAMPLED, 256, 1, "colour map");
    ASSERT_TRUE(vx && f_upload_tex(&fx, cmap, ramp, sizeof(ramp)));

    /* an opaque white sphere behind the slice's left part, one in front of its right part */
    const float sp[6] = { -0.8f, 0.0f, -16.0f,   0.9f, 0.3f, -9.0f };
    const double sc[2][3] = { { -0.8, 0, -16 }, { 0.9, 0.3, -9 } }, srad[2] = { 0.5, 0.4 };
    float rad[2] = { 0.5f, 0.4f };
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = 2; b.points.count = 2; b.points.position = f_buf(&fx, sp, sizeof(sp));
    b.points.radius = f_buf(&fx, rad, sizeof(rad)); b.style.spheres.radius_scale = 1.0f;
    b.color.mode = MD_RENDER_COLOR_UNIFORM; b.color.uniform = 0xFFFFFFFFu;
    md_render_frame_t f = frame_of(W, H, cam, &b, 1);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));

    /* 0: the slice; 1: with its edge; 2: its edge alone, of nothing (no field nor transfer function: opacity 0) */
    for (int pass = 0; pass < 3; ++pass) {
        const int with_edge = pass > 0, edge_only = pass == 2;
        md_compose_slice_t sl = {0};
        memset(sl.rect, 0, sizeof(sl.rect));
        sl.rect[0] = 3.0f; sl.rect[5] = 2.0f; sl.rect[10] = 1.0f; sl.rect[12] = -1.5f; sl.rect[13] = -1.0f; sl.rect[14] = -12.0f; sl.rect[15] = 1.0f;
        /* world to the box's texture space: (x + 2) / 4, (y + 2) / 4, (z + 14) / 4 */
        float* F = sl.field_from_world;
        memset(F, 0, 16 * sizeof(float));
        F[0] = F[5] = F[10] = 0.25f; F[12] = 0.5f; F[13] = 0.5f; F[14] = 3.5f; F[15] = 1.0f;
        sl.field = edge_only ? NULL : vx;
        sl.transfer = edge_only ? NULL : cmap; sl.transfer_range[0] = -1.5f; sl.transfer_range[1] = 1.5f;
        sl.opacity = edge_only ? 0.0f : 0.6f;
        if (with_edge) { sl.edge[0] = sl.edge[1] = sl.edge[2] = 1.0f; sl.edge[3] = 1.0f; sl.edge_px = 1.0f; }
        md_compose_desc_t d = {0};
        d.camera = cam; d.target = out; d.slices = &sl; d.slice_count = 1;
        unlit_shading(&d.shading);
        ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d));
        ASSERT_TRUE(f_read(&fx, out, px, P * 8));
        int bad = 0, inside = 0, over = 0, under = 0, edge = 0;
        double worst = 0;
        for (uint32_t y = 0; y < H; ++y) for (uint32_t x = 0; x < W; ++x) {
            const size_t p = (size_t)y * W + x;
            ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
            const double wx = r.o[0], wy = r.o[1];
            /* pixels in from the rectangle's border (out: negative) */
            const double in_x = fmin(wx + 1.5, 1.5 - wx) * ppu, in_y = fmin(wy + 1.0, 1.0 - wy) * ppu;
            const double dd = (in_x >= 0 && in_y >= 0) ? fmin(in_x, in_y) : -sqrt(fmax(-in_x, 0) * fmax(-in_x, 0) + fmax(-in_y, 0) * fmax(-in_y, 0));
            double t0, t1;
            int hit = -1;
            for (int k = 0; k < 2; ++k) {
                double u0, u1;
                if (ray_sphere(r, sc[k], srad[k] - 0.1, &u0, &u1) != ray_sphere(r, sc[k], srad[k] + 0.1, &u0, &u1)) hit = -2;
                else if (hit == -1 && ray_sphere(r, sc[k], srad[k], &t0, &t1)) hit = k;
            }
            if (hit == -2) continue;
            const double got[4] = { half_bits_to_float(px[4 * p]), half_bits_to_float(px[4 * p + 1]), half_bits_to_float(px[4 * p + 2]), half_bits_to_float(px[4 * p + 3]) };
            if (with_edge) {
                if (hit >= 0) continue;
                if (dd < -3.0) { for (int k = 0; k < 4; ++k) bad += got[k] != 0.0; continue; }     /* past the edge and its halo */
                if (edge_only && dd > 3.0) { for (int k = 0; k < 4; ++k) bad += got[k] != 0.0; continue; }   /* within: nothing */
                if (fabs(dd) <= 0.51) {         /* on the line, half a pixel from the border: its core, white, all of it */
                    edge++;
                    for (int k = 0; k < 4; ++k) if (fabs(got[k] - 1.0) > 2e-3) { bad++; if (bad < 6) printf("    edge pixel (%u, %u) channel %d: %g\n", x, y, k, got[k]); }
                }
                continue;
            }
            if (fabs(dd) < 0.6) continue;
            double e[4] = { 0, 0, 0, 0 };
            const double al = dd > 0 ? 0.6 : 0.0;
            if (al > 0 && hit != 1) {
                const double t = (wx + 1.5) / 3.0, u = fmin(fmax(t * 256 - 0.5, 0.0), 255.0) / 255.0;
                e[0] = al * c_s2l((float)(1 - u)); e[2] = al * c_s2l((float)u); e[3] = al;
                inside++;
            }
            if (hit == 1) { for (int k = 0; k < 4; ++k) e[k] = 1.0; under++; }                  /* in front of it */
            else if (hit == 0) { for (int k = 0; k < 3; ++k) e[k] += (1 - al); e[3] = 1.0; over += al > 0; }
            for (int k = 0; k < 4; ++k) {
                const double err = fabs(got[k] - e[k]);
                worst = fmax(worst, err);
                if (err > 6e-3) { bad++; if (bad < 6) printf("    slice pixel (%u, %u) channel %d: %g against %g\n", x, y, k, got[k], e[k]); }
            }
        }
        if (with_edge) {
            printf("    its edge%s: %d pixels on it white, nothing past it\n", edge_only ? " alone" : "", edge);
            EXPECT_GT(edge, 100);
        } else {
            printf("    a slice: %d pixels on it (%d over a sphere behind it), %d behind a sphere in front of it; %.4f off at most\n", inside, over, under, worst);
            EXPECT_GT(inside, 1000);
            EXPECT_GT(over, 50);
            EXPECT_GT(under, 50);
        }
        EXPECT_EQ(0, bad);
    }
    md_gpu_texture_destroy(vx); md_gpu_texture_destroy(cmap); md_gpu_texture_destroy(out);
    md_compose_destroy(cx);
    free(px); free(fx_);
    f_close(&fx);
}

/* A depth-only frame (a shadow map's view): the raster of the depth alone, of every kind (spheres, small ones in the
   compute raster, capsules, triangles, polygons, a spline), the same depth as the full frame of the same scene, and
   the view's targets that depth alone: no ids (not picked), nothing resolved. The same view drawn a full frame
   remakes its targets, and a depth-only one again; a transparent batch is refused. */
/* Two depth targets of one scene from different pipelines: the pixels that differ. Metal compiles md_render with
   fast math, which may round each pipeline's copy of a hit its own way: there a pixel differs past a few rounding
   steps (1e-5 of its depth) where both are covered, or where one alone is, past a silhouette's pixel or so (one
   in a hundred covered). */
static int depths_differ(const float* a, const float* b, uint32_t n, int covered) {
    int differ = 0, flips = 0;
    for (uint32_t i = 0; i < n; ++i) {
        if (a[i] == b[i]) continue;
#if MD_GPU_BACKEND_METAL
        if (a[i] > 0.0f && b[i] > 0.0f) {
            differ += fabs((double)a[i] - (double)b[i]) > 1e-5 * fmax(a[i], b[i]);
        } else {
            flips++;
        }
#else
        differ++;
#endif
    }
    if (flips) printf("    %d pixels covered in one alone\n", flips);
    return differ + (flips > covered / 100 ? flips : 0);
}

UTEST(render, depth_only) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 96, H = 64, P = W * H;
    cam_t c = { .ortho = true, .half_h = 3.0f, .aspect = (float)W / H, .n = 0.0f, .far_ = 40.0f };
    md_render_camera_t cam = make_camera(&c);
    const float sp[9] = { -1.5f, 0.0f, -10.0f,   1.0f, 0.5f, -12.0f,   0.2f, -1.0f, -8.0f };
    float rad[3] = { 1.0f, 1.4f, 0.6f };
    float small[3 * 40];
    for (int i = 0; i < 40; ++i) { small[3 * i] = -4.0f + 0.2f * (float)i; small[3 * i + 1] = 2.4f; small[3 * i + 2] = -9.0f; }
    const float cap[6] = { -4.0f, -2.5f, -11.0f,   -2.0f, -1.5f, -9.0f };
    const float tri[12] = { 2.0f, -2.8f, -10.0f,   4.0f, -2.8f, -10.0f,   4.0f, -1.5f, -12.0f,   2.0f, -1.5f, -12.0f };
    const uint32_t tri_index[6] = { 0, 1, 2, 0, 2, 3 };
    float hex[18];
    for (int k = 0; k < 6; ++k) { hex[3 * k] = 3.2f + 0.6f * cosf((float)k * 1.0472f); hex[3 * k + 1] = 1.2f + 0.6f * sinf((float)k * 1.0472f); hex[3 * k + 2] = -9.5f; }
    float tube[15];
    uint32_t tube_index[5];
    for (int k = 0; k < 5; ++k) {
        tube[3 * k] = -4.2f + 0.5f * (float)k; tube[3 * k + 1] = 0.8f + 0.2f * (float)(k & 1); tube[3 * k + 2] = -10.5f;
        tube_index[k] = (uint32_t)k | (k == 0 ? MD_RENDER_SPLINE_FIRST : 0u) | (k == 4 ? MD_RENDER_SPLINE_LAST : 0u);
    }
    md_render_batch_t b[6];
    memset(b, 0, sizeof(b));
    for (int k = 0; k < 6; ++k) { b[k].key = 1u + (uint32_t)k; b[k].color.mode = MD_RENDER_COLOR_UNIFORM; b[k].color.uniform = 0xFF00FF00u; }
    b[0].kind = MD_RENDER_SPHERES; b[0].count = 3; b[0].points.count = 3; b[0].points.position = f_buf(&fx, sp, sizeof(sp));
    b[0].points.radius = f_buf(&fx, rad, sizeof(rad)); b[0].style.spheres.radius_scale = 1.0f;
    b[1].kind = MD_RENDER_SPHERES; b[1].count = 40; b[1].points.count = 40; b[1].points.position = f_buf(&fx, small, sizeof(small));
    b[1].style.spheres.radius_add = 0.06f;
    b[2].kind = MD_RENDER_CAPSULES; b[2].count = 1; b[2].points.count = 2; b[2].points.position = f_buf(&fx, cap, sizeof(cap));
    b[2].style.capsules.radius = 0.3f;
    b[3].kind = MD_RENDER_TRIANGLES; b[3].count = 2; b[3].points.count = 4; b[3].points.position = f_buf(&fx, tri, sizeof(tri));
    b[3].index = f_buf(&fx, tri_index, sizeof(tri_index));
    b[4].kind = MD_RENDER_POLYGONS; b[4].count = 1; b[4].points.count = 6; b[4].points.position = f_buf(&fx, hex, sizeof(hex));
    b[4].style.polygons.corners = 6; b[4].style.polygons.radius = 0.15f;
    b[5].kind = MD_RENDER_SPLINES; b[5].count = 5; b[5].points.count = 5; b[5].points.position = f_buf(&fx, tube, sizeof(tube));
    b[5].index = f_buf(&fx, tube_index, sizeof(tube_index)); b[5].style.splines.radius = 0.25f;
    md_render_frame_t f = frame_of(W, H, cam, b, 6);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));

    md_render_view_t dv = md_render_view_create(fx.r, "depth only");
    ASSERT_TRUE(dv != NULL);
    md_render_frame_t fd = f;
    fd.depth_only = true;
    md_render_status_t st;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, dv, &fd, &st));
    EXPECT_EQ((uint32_t)MD_RENDER_WORK_RASTER, st.work);
    /* drawn again unchanged: nothing; another colour: still nothing (no resolve) */
    ASSERT_TRUE(md_render_view_draw(fx.gfx, dv, &fd, &st));
    EXPECT_EQ(0u, st.work);
    md_render_batch_t b2[6];
    memcpy(b2, b, sizeof(b));
    b2[0].color.uniform = 0xFFFF0000u;
    md_render_frame_t fd2 = fd;
    fd2.batches = b2;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, dv, &fd2, &st));
    EXPECT_EQ(0u, st.work);

    /* its targets: the depth alone, the full frame's */
    float* d0 = malloc(P * 4);
    float* d1 = malloc(P * 4);
    md_render_targets_t t0 = md_render_view_targets(fx.view), t1 = md_render_view_targets(dv);
    EXPECT_TRUE(t1.depth != NULL);
    EXPECT_TRUE(t1.id == NULL && t1.color == NULL && t1.normal == NULL && t1.motion == NULL && t1.mask == NULL);
    ASSERT_TRUE(f_read(&fx, t0.depth, d0, P * 4) && f_read(&fx, t1.depth, d1, P * 4));
    int covered = 0, kinds = 0;
    for (uint32_t i = 0; i < P; ++i) covered += d0[i] > 0.0f;
    const int differ = depths_differ(d0, d1, P, covered);
    /* every kind drew some of it: the full frame's ids name each batch */
    uint32_t* i0 = malloc(P * 8);
    ASSERT_TRUE(f_read(&fx, t0.id, i0, P * 8));
    for (uint32_t k = 1; k <= 6; ++k) {
        bool seen = false;
        for (uint32_t i = 0; i < P && !seen; ++i) seen = (i0[2 * i + 1] >> 20) == k;
        kinds += seen;
    }
    printf("    %d pixels covered, %d of 6 batches seen, %d differ\n", covered, kinds, differ);
    EXPECT_GT(covered, 800);
    EXPECT_EQ(6, kinds);
    EXPECT_EQ(0, differ);
    EXPECT_FALSE(md_render_view_pick(fx.gfx, dv, W / 2, H / 2));

    /* a full frame in the same view: its targets made again, its ids the other view's; then depth-only again */
    ASSERT_TRUE(md_render_view_draw(fx.gfx, dv, &f, &st));
    EXPECT_NE(0u, st.work & MD_RENDER_WORK_RESOLVE);
    t1 = md_render_view_targets(dv);
    ASSERT_TRUE(t1.id != NULL && t1.color != NULL);
    uint32_t* i1 = malloc(P * 8);
    ASSERT_TRUE(f_read(&fx, t1.id, i1, P * 8));
    EXPECT_EQ(0, memcmp(i0, i1, P * 8));
    ASSERT_TRUE(md_render_view_draw(fx.gfx, dv, &fd, &st));
    EXPECT_EQ((uint32_t)MD_RENDER_WORK_RASTER, st.work);
    t1 = md_render_view_targets(dv);
    EXPECT_TRUE(t1.id == NULL);
    ASSERT_TRUE(f_read(&fx, t1.depth, d1, P * 4));
    EXPECT_EQ(0, depths_differ(d0, d1, P, covered));

    /* transparent: refused */
    md_render_batch_t bt = b[0];
    bt.color.transparency = 0.5f;
    md_render_frame_t ft = fd;
    ft.batches = &bt;
    ft.batch_count = 1;
    EXPECT_FALSE(md_render_view_draw(fx.gfx, dv, &ft, NULL));

    md_render_view_destroy(fx.gfx, dv);
    free(d0); free(d1); free(i0); free(i1);
    f_close(&fx);
}

/* Far from the eye. A ray's intersection with a primitive solved from the ray's origin squares the primitive's
   distance, and a float's rounding of that (some 4 A^2 at 8000 A) outgrows the primitive's own squares: hits lost and
   normals turned, in rings about the view's centre (where the rounding of the ray's direction, which goes with the
   distance from it, adds to it). Spheres 6000 A away in a narrow perspective, against their analytic coverage, depth
   and normals; then every kind of primitive in an orthographic view 10 A away and 8000 A away, where the distance
   moves nothing: the same ids and normals. */
static void far_poly(float (*q)[3], int n, double cx, double cy, double cz, double rad, double tilt) {
    for (int k = 0; k < n; ++k) {
        double a = 2.0 * 3.14159265358979 * k / n, x = rad * cos(a), y = rad * sin(a);
        q[k][0] = (float)(cx + x); q[k][1] = (float)(cy + y); q[k][2] = (float)(cz + tilt * x);
    }
}

UTEST(render, far_from_the_eye) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    /* the full curve, exact at any distance: the splines' subsampling (a level of detail, md_render_debug_spline_stride) off */
    md_render_debug_spline_stride(0.0f);

    /* A 4 x 3 grid of spheres 6000 A away, filling a view 4.8 A high */
    {
        const uint32_t W = 96, H = 72;
        cam_t c = { .tan_half = 0.0008f, .aspect = (float)W / H, .n = 0.1f };
        md_render_camera_t cam = make_camera(&c);
        enum { N = 12 };
        float pos[3 * N], radius[N];
        double ctr[N][3], rad[N];
        for (int i = 0; i < N; ++i) {
            pos[3 * i + 0] = (float)((i % 4 - 1.5) * 1.6);
            pos[3 * i + 1] = (float)((i / 4 - 1.0) * 1.6);
            pos[3 * i + 2] = (float)(-6000.0 - 0.7 * (i % 3));
            radius[i] = (float)(0.55 + 0.1 * (i % 5));
            for (int k = 0; k < 3; ++k) ctr[i][k] = pos[3 * i + k];      /* as drawn */
            rad[i] = radius[i];
        }
        md_render_batch_t b = {0};
        b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = N; b.points.count = N;
        b.points.position = f_buf(&fx, pos, sizeof(pos));
        b.points.radius   = f_buf(&fx, radius, sizeof(radius));
        b.style.spheres.radius_scale = 1.0f;
        md_render_frame_t f = frame_of(W, H, cam, &b, 1);
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        int judged = 0;
        EXPECT_EQ(0, check_spheres(&fx, &c, cam, W, H, (const double (*)[3])ctr, rad, N, &judged));
        EXPECT_GT(judged, (int)(W * H * 8 / 10));
        /* the normals: the hit's offset from the centre of the sphere it shows, away from the silhouettes */
        uint32_t* id = malloc(W * H * 8);
        uint32_t* nb = malloc(W * H * 4);
        ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).id, id, W * H * 8));
        ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).normal, nb, W * H * 4));
        double worst = 0.0;
        int nn = 0;
        for (uint32_t y = 0; y < H; ++y) for (uint32_t x = 0; x < W; ++x) {
            uint32_t i = y * W + x, e = id[2 * i];
            if (!id[2 * i + 1] || e >= N) continue;
            ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
            double dist, t = sphere_t(r, ctr[e], rad[e], &dist);
            if (t < 0 || dist > 0.95 * rad[e]) continue;
            double ne[3], ng[3];
            for (int k = 0; k < 3; ++k) ne[k] = (r.o[k] + r.d[k] * t - ctr[e][k]) / rad[e];
            oct_decode(nb[i], ng);
            double cs = dot3(ne, ng), deg = acos(cs > 1 ? 1 : cs < -1 ? -1 : cs) * 180.0 / 3.14159265358979;
            if (deg > worst) worst = deg;
            nn++;
        }
        printf("    perspective at 6000 A: %d pixels judged; normals of %d, %.3f degrees off at most\n", judged, nn, worst);
        EXPECT_GT(nn, (int)(W * H / 8));                                  /* the spheres cover a sixth of it */
        EXPECT_LT(worst, 0.5);
        free(id); free(nb);
    }

    /* Every kind, orthographic: the same batches seen 10 A away and 8000 A away */
    {
        const uint32_t W = 96, H = 64, P = W * H;
        cam_t c = { .ortho = true, .half_h = 3.0f, .aspect = (float)W / H, .n = 0.0f, .far_ = 8100.0f };
        md_render_camera_t near_cam = make_camera(&c), far_cam = near_cam;
        far_cam.view[14] = -8000.0f;
        const float sp[9] = { -1.5f, 0.0f, -10.0f,   1.0f, 0.5f, -12.0f,   0.2f, -1.0f, -8.0f };
        const float rad[3] = { 1.0f, 1.4f, 0.6f };
        float small[3 * 40];
        for (int i = 0; i < 40; ++i) { small[3 * i] = -4.0f + 0.2f * (float)i; small[3 * i + 1] = 2.5f; small[3 * i + 2] = -9.0f; }
        const float cap[6]  = { -4.0f, -2.5f, -11.0f,   -2.0f, -1.5f, -9.0f };
        const float dash[6] = { -4.2f, -0.9f, -10.0f,   -2.6f, 0.1f, -11.0f };
        const float cone[6] = { 1.6f, -2.6f, -10.0f,    3.6f, -1.6f, -11.5f };
        const float cyl[6]  = { -1.2f, -2.7f, -9.5f,    0.8f, -2.0f, -10.5f };
        float hex[6][3], ring[6][3], pent[5][3];
        far_poly(hex, 6, 3.2, 1.2, -9.5, 0.6, 0.5);
        far_poly(ring, 6, -3.3, 1.3, -10.0, 0.8, -0.6);
        far_poly(pent, 5, -1.0, 1.9, -9.0, 0.6, 0.3);
        float tube[15], rib[15], axis[20], profile[20];
        uint32_t tube_index[5], rib_index[5];
        for (int k = 0; k < 5; ++k) {
            tube[3 * k] = 3.4f + 0.2f * (float)(k & 1); tube[3 * k + 1] = -1.2f + 0.45f * (float)k; tube[3 * k + 2] = -8.5f;
            rib[3 * k] = -0.8f + 0.8f * (float)k; rib[3 * k + 1] = -0.2f + 0.15f * (float)(k & 1); rib[3 * k + 2] = -7.0f - 0.2f * (float)k;
            axis[4 * k] = 0.0f; axis[4 * k + 1] = 0.8f; axis[4 * k + 2] = 0.6f; axis[4 * k + 3] = 0.0f;
            profile[4 * k] = profile[4 * k + 1] = 0.25f; profile[4 * k + 2] = profile[4 * k + 3] = 0.08f;
            const uint32_t ends = (k == 0 ? MD_RENDER_SPLINE_FIRST : 0u) | (k == 4 ? MD_RENDER_SPLINE_LAST : 0u);
            tube_index[k] = (uint32_t)k | ends;
            rib_index[k]  = (uint32_t)k | ends;
        }
        enum { NB = 11 };
        md_render_batch_t b[NB];
        memset(b, 0, sizeof(b));
        for (int k = 0; k < NB; ++k) { b[k].key = 1u + (uint32_t)k; b[k].color.mode = MD_RENDER_COLOR_UNIFORM; b[k].color.uniform = 0xFF00FF00u; }
        b[0].kind = MD_RENDER_SPHERES; b[0].count = 3; b[0].points.count = 3; b[0].points.position = f_buf(&fx, sp, sizeof(sp));
        b[0].points.radius = f_buf(&fx, rad, sizeof(rad)); b[0].style.spheres.radius_scale = 1.0f;
        b[1].kind = MD_RENDER_SPHERES; b[1].count = 40; b[1].points.count = 40; b[1].points.position = f_buf(&fx, small, sizeof(small));
        b[1].style.spheres.radius_add = 0.06f;                                  /* a pixel or so: the compute raster's */
        b[2].kind = MD_RENDER_CAPSULES; b[2].count = 1; b[2].points.count = 2; b[2].points.position = f_buf(&fx, cap, sizeof(cap));
        b[2].style.capsules.radius = 0.3f;
        b[3].kind = MD_RENDER_CAPSULES; b[3].count = 1; b[3].points.count = 2; b[3].points.position = f_buf(&fx, dash, sizeof(dash));
        b[3].style.capsules.radius = 0.2f; b[3].style.capsules.dash_length = 0.3f; b[3].style.capsules.gap_length = 0.2f;
        b[4].kind = MD_RENDER_CAPSULES; b[4].count = 1; b[4].points.count = 2; b[4].points.position = f_buf(&fx, cone, sizeof(cone));
        b[4].style.capsules.radius = 0.35f; b[4].style.capsules.tapered = true; b[4].style.capsules.end_radius = 0.12f;
        b[5].kind = MD_RENDER_CAPSULES; b[5].count = 1; b[5].points.count = 2; b[5].points.position = f_buf(&fx, cyl, sizeof(cyl));
        b[5].style.capsules.radius = 0.3f; b[5].style.capsules.flat = true; b[5].style.capsules.tapered = true; b[5].style.capsules.end_radius = 0.15f;
        b[6].kind = MD_RENDER_POLYGONS; b[6].count = 1; b[6].points.count = 6; b[6].points.position = f_buf(&fx, hex, sizeof(hex));
        b[6].style.polygons.corners = 6; b[6].style.polygons.radius = 0.15f;
        b[7].kind = MD_RENDER_POLYGONS; b[7].count = 1; b[7].points.count = 6; b[7].points.position = f_buf(&fx, ring, sizeof(ring));
        b[7].style.polygons.corners = 6; b[7].style.polygons.radius = 0.07f; b[7].style.polygons.inset = 0.25f;
        b[8].kind = MD_RENDER_POLYGONS; b[8].count = 1; b[8].points.count = 5; b[8].points.position = f_buf(&fx, pent, sizeof(pent));
        b[8].style.polygons.corners = 5; b[8].style.polygons.radius = 0.07f; b[8].style.polygons.inset = 0.15f; b[8].style.polygons.dashes = 2;
        b[9].kind = MD_RENDER_SPLINES; b[9].count = 5; b[9].points.count = 5; b[9].points.position = f_buf(&fx, tube, sizeof(tube));
        b[9].index = f_buf(&fx, tube_index, sizeof(tube_index)); b[9].style.splines.radius = 0.25f;
        b[10].kind = MD_RENDER_SPLINES; b[10].count = 5; b[10].points.count = 5; b[10].points.position = f_buf(&fx, rib, sizeof(rib));
        b[10].index = f_buf(&fx, rib_index, sizeof(rib_index));
        b[10].style.splines.axis = f_buf(&fx, axis, sizeof(axis)); b[10].style.splines.profile = f_buf(&fx, profile, sizeof(profile));

        md_render_frame_t fn = frame_of(W, H, near_cam, b, NB), ff = frame_of(W, H, far_cam, b, NB);
        md_render_view_t vf = md_render_view_create(fx.r, "far");
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &fn, NULL));
        ASSERT_TRUE(md_render_view_draw(fx.gfx, vf, &ff, NULL));
        uint32_t* in = malloc(P * 8); uint32_t* jf = malloc(P * 8);
        uint32_t* nn = malloc(P * 4); uint32_t* nf = malloc(P * 4);
        double* errs = malloc(P * sizeof(double));
        ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).id, in, P * 8) && f_read(&fx, md_render_view_targets(vf).id, jf, P * 8));
        ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).normal, nn, P * 4) && f_read(&fx, md_render_view_targets(vf).normal, nf, P * 4));
        int covered = 0, differ = 0, ne = 0;
        int differ_of[NB + 1] = {0};
        uint32_t kinds = 0;
        for (uint32_t i = 0; i < P; ++i) {
            const uint32_t key = in[2 * i + 1] >> 20;
            if (in[2 * i + 1]) { covered++; kinds |= 1u << key; }
            if (in[2 * i] != jf[2 * i] || in[2 * i + 1] != jf[2 * i + 1]) {
                differ++;
                differ_of[key <= NB ? key : 0]++;
                continue;
            }
            if (!in[2 * i + 1]) continue;
            double a[3], g[3];
            oct_decode(nn[i], a);
            oct_decode(nf[i], g);
            double cs = dot3(a, g);
            errs[ne++] = acos(cs > 1 ? 1 : cs < -1 ? -1 : cs) * 180.0 / 3.14159265358979;
        }
        qsort(errs, (size_t)ne, sizeof(double), cmp_double);
        const double p99 = ne ? errs[(ne * 99) / 100] : 0, pmax = ne ? errs[ne - 1] : 0;
        printf("    orthographic at 8000 A against 10 A: %d pixels covered, %d differ (by batch:", covered, differ);
        for (int k = 1; k <= NB; ++k) printf(" %d", differ_of[k]);
        printf("); normals of %d, 99th %.3f, largest %.3f degrees off\n", ne, p99, pmax);
        EXPECT_EQ((uint32_t)(((1u << NB) - 1u) << 1), kinds);          /* each batch shows */
        EXPECT_LE(differ, covered / 200);                                /* silhouettes' pixels, an ulp of 8000 A apart */
        EXPECT_LT(p99, 0.5);
        EXPECT_LT(pmax, 10.0);          /* where a ribbon's face meets its rim, either may win by an ulp (4 degrees) */
        free(in); free(jf); free(nn); free(nf); free(errs);
        md_render_view_destroy(fx.gfx, vf);
    }
    md_render_debug_spline_stride(-1.0f);
    f_close(&fx);
}

/* A slice seen edge on, in perspective: a rectangle on the floor before the camera, its plane running off to its
   horizon in the middle of the view. Its edge is where its border is, and nothing along the horizon, where the plane
   is so far that a pixel covers more than the rectangle (where an estimate of its border from the rays of the next
   pixels drew the border's line across the view). */
UTEST(render, compose_slice_edge_on) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 128, H = 96, P = W * H;
    cam_t c = { .ortho = false, .tan_half = 0.57735027f, .aspect = (float)W / H, .n = 0.1f, .far_ = 100.0f };
    md_render_camera_t cam = make_camera(&c);
    md_compose_ctx_t cx = md_compose_create(fx.dev);
    ASSERT_TRUE(cx != NULL);
    md_gpu_texture_t out = f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_STORAGE, W, H, "compose");
    uint16_t* px = malloc(P * 8);
    md_render_frame_t f = frame_of(W, H, cam, NULL, 0);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));

    /* x in [-1, 1], z in [-6, -4] on the floor y = -1: its unit square's x along x, y toward -z */
    md_compose_slice_t sl = {0};
    sl.rect[0] = 2.0f; sl.rect[6] = -2.0f; sl.rect[9] = 1.0f; sl.rect[12] = -1.0f; sl.rect[13] = -1.0f; sl.rect[14] = -4.0f; sl.rect[15] = 1.0f;
    sl.edge[0] = sl.edge[1] = sl.edge[2] = 1.0f; sl.edge[3] = 1.0f; sl.edge_px = 1.0f;
    md_compose_desc_t d = {0};
    d.camera = cam; d.target = out; d.slices = &sl; d.slice_count = 1;
    unlit_shading(&d.shading);
    ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d));
    ASSERT_TRUE(f_read(&fx, out, px, P * 8));
    /* the horizon at the middle row; the rectangle from row 62 (z -6) to 69 (z -4) */
    int near_horizon = 0, edge = 0;
    for (uint32_t y = 0; y < H; ++y) for (uint32_t x = 0; x < W; ++x) {
        const double a = half_bits_to_float(px[4 * ((size_t)y * W + x) + 3]);
        if (y >= 36 && y <= 56) near_horizon += a > 0.0;
        if (y >= 58 && y <= 72 && a > 0.5) edge++;
    }
    printf("    the border: %d pixels; along the horizon: %d\n", edge, near_horizon);
    EXPECT_GT(edge, 60);
    EXPECT_EQ(0, near_horizon);
    md_gpu_texture_destroy(out);
    md_compose_destroy(cx);
    free(px);
    f_close(&fx);
}

/* Unlit: a ball unlit beside one lit, of the same colour, under the key light, the environment and the occlusion.
   The unlit one's pixels have alpha 1/255 in the colour target and compose to the colour itself (its sRGB decoded),
   the same at every pixel; the lit one's are shaded. Switching it off is appearance: a resolve, no raster. */
UTEST(render, compose_unlit) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 96, H = 64, P = W * H;
    cam_t c = { .ortho = true, .half_h = 2.0f, .aspect = (float)W / H, .n = 0.0f, .far_ = 40.0f };
    md_render_camera_t cam = make_camera(&c);
    const uint32_t color = 0xFF3366CCu;
    float pos[6] = { -1.4f, 0.0f, -10.0f,   1.4f, 0.0f, -10.0f };
    md_gpu_addr_t PB = f_buf(&fx, pos, sizeof(pos));
    md_render_batch_t b[2];
    memset(b, 0, sizeof(b));
    for (int k = 0; k < 2; ++k) {
        b[k].key = 300u + (uint32_t)k; b[k].kind = MD_RENDER_SPHERES; b[k].count = 1; b[k].points.count = 1;
        b[k].points.position = PB + 12u * (uint32_t)k; b[k].style.spheres.radius_add = 1.2f;
        b[k].color.mode = MD_RENDER_COLOR_UNIFORM; b[k].color.uniform = color;
    }
    b[0].color.unlit = true;
    md_render_frame_t f = frame_of(W, H, cam, b, 2);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    uint32_t* oc = malloc(P * 4);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, oc, P * 4));

    md_compose_ctx_t cx = md_compose_create(fx.dev);
    ASSERT_TRUE(cx != NULL);
    md_gpu_texture_desc_t td = {0};
    td.type = MD_GPU_TEX_2D; td.usage = MD_GPU_TEX_STORAGE; td.width = W; td.height = H;
    td.format = MD_GPU_FORMAT_RGBA16_FLOAT; td.label = "compose";
    md_gpu_texture_t out = md_gpu_texture_create(fx.gfx, &td);
    uint16_t* px = malloc(P * 8);
    md_compose_desc_t d = {0};
    d.camera = cam;
    d.target = out;
    d.shading.mode = MD_COMPOSE_SHADING_PBR;
    const float L[3] = { 0.5f, 0.6f, 0.62f };
    for (int i = 0; i < 3; ++i) { d.shading.light_dir[i] = L[i]; d.shading.dir_radiance[i] = 1.0f; d.shading.sky_radiance[i] = 0.3f; d.shading.ground_radiance[i] = 0.1f; }
    d.shading.light_strength = 2.0f;
    d.shading.roughness = 0.5f; d.shading.f0 = 0.04f;
    d.ao = 2.0f;
    d.ao_mode = MD_COMPOSE_AO_QUALITY;
    ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d) && f_read(&fx, out, px, P * 8));
    const float want[3] = { c_s2l((float)(color & 0xFF) / 255.0f), c_s2l((float)((color >> 8) & 0xFF) / 255.0f), c_s2l((float)((color >> 16) & 0xFF) / 255.0f) };
    int unlit = 0, lit = 0, bad = 0, shaded = 0;
    for (uint32_t i = 0; i < P; ++i) {
        const uint32_t a = oc[i] >> 24;
        if (a == 0) continue;
        const bool left = (i % W) < W / 2;
        if (left) {
            unlit++;
            if (a != 1) bad++;
            for (int k = 0; k < 3; ++k) if (fabsf(half_bits_to_float(px[4 * i + k]) - want[k]) > 2e-3f + 2e-3f * want[k]) { bad++; break; }
            if (fabsf(half_bits_to_float(px[4 * i + 3]) - 1.0f) > 1e-3f) bad++;
        } else {
            lit++;
            if (a != 255) bad++;
            if (fabsf(half_bits_to_float(px[4 * i + 1]) - want[1]) > 0.05f) shaded++;
        }
    }
    printf("    %d pixels unlit, %d lit (%d shaded off the colour), %d wrong\n", unlit, lit, shaded, bad);
    EXPECT_GT(unlit, 600);
    EXPECT_GT(lit, 600);
    EXPECT_EQ(0, bad);
    EXPECT_GT(shaded * 2, lit);

    /* lit again: appearance alone */
    b[0].color.unlit = false;
    md_render_status_t st;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(0u, st.work & MD_RENDER_WORK_RASTER);
    EXPECT_NE(0u, st.work & MD_RENDER_WORK_RESOLVE);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, oc, P * 4));
    int ones = 0;
    for (uint32_t i = 0; i < P; ++i) ones += (oc[i] >> 24) == 1;
    EXPECT_EQ(0, ones);

    md_gpu_texture_destroy(out);
    md_compose_destroy(cx);
    free(px); free(oc);
    f_close(&fx);
}

/* Shadows, by what they must do: a ball over a floor, seen from above (orthographic, then perspective), lit from aside
   with no sky and no ground, so a pixel's value over its value unshadowed is the key light's visibility there. From
   the distance of the floor point's ray toward the light to the ball's centre, against the ball's radius, with the
   penumbra's reach from the light's angular radius and the reach of the blur and the upsample (a box of 8 pixels
   along x and y, and 2: 15 pixels across): the floor beyond is unshadowed (the floor and the receiver's tangent plane
   shadow nothing by themselves), and so is the ball's lit face; under a light of 0.01 rad the floor within is black;
   under one of 0.2 rad the penumbra between is wider. Then a pebble just over
   the floor, seen close: the same estimate at a 50th of the scale finds its shadow (scale free). And a light along
   the view shadows nothing that is seen. */
static void shadow_scene(fix_t* fx, md_render_batch_t b[3], float quad[12], float ball[3], float pebble[3]) {
    static const uint32_t tri[6] = { 0, 1, 2, 0, 2, 3 };
    memset(b, 0, 3 * sizeof(*b));
    b[0].key = 1; b[0].kind = MD_RENDER_TRIANGLES; b[0].count = 2; b[0].points.count = 4;
    b[0].points.position = f_buf(fx, quad, 12 * sizeof(float)); b[0].index = f_buf(fx, tri, sizeof(tri));
    b[1].key = 2; b[1].kind = MD_RENDER_SPHERES; b[1].count = 1; b[1].points.count = 1;
    b[1].points.position = f_buf(fx, ball, 3 * sizeof(float));
    b[2].key = 3; b[2].kind = MD_RENDER_SPHERES; b[2].count = 1; b[2].points.count = 1;
    b[2].points.position = f_buf(fx, pebble, 3 * sizeof(float));
    for (int i = 0; i < 3; ++i) { b[i].color.mode = MD_RENDER_COLOR_UNIFORM; b[i].color.uniform = 0xFFFFFFFFu; }
}

UTEST(render, compose_shadows) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 384, H = 288, P = W * H;
    const double z0 = -20.0;
    const double L[3] = { 0.6, 0.0, 0.8 };
    const double bc[3] = { 0.0, 0.0, z0 + 3.0 }, br = 2.0;
    const double pc[3] = { 2.0, 1.0, z0 + 0.17 }, pr = 0.1;
    float quad[12] = { -40, -40, (float)z0,  40, -40, (float)z0,  40, 40, (float)z0,  -40, 40, (float)z0 };
    float ball[3] = { (float)bc[0], (float)bc[1], (float)bc[2] };
    float pebble[3] = { (float)pc[0], (float)pc[1], (float)pc[2] };
    md_render_batch_t b[3];
    shadow_scene(&fx, b, quad, ball, pebble);
    b[1].style.spheres.radius_add = (float)br;
    b[2].style.spheres.radius_add = (float)pr;

    md_compose_ctx_t cx = md_compose_create(fx.dev);
    ASSERT_TRUE(cx != NULL);
    md_gpu_texture_desc_t td = {0};
    td.type = MD_GPU_TEX_2D; td.usage = MD_GPU_TEX_STORAGE; td.width = W; td.height = H;
    td.format = MD_GPU_FORMAT_RGBA16_FLOAT; td.label = "compose";
    md_gpu_texture_t out = md_gpu_texture_create(fx.gfx, &td);
    ASSERT_TRUE(out != NULL);
    uint16_t* px0 = malloc(P * 8);
    uint16_t* px1 = malloc(P * 8);

    md_compose_desc_t d = {0};
    d.target = out;
    d.shading.mode = MD_COMPOSE_SHADING_PBR;
    d.shading.linear_colors = true;
    for (int i = 0; i < 3; ++i) { d.shading.light_dir[i] = (float)L[i]; d.shading.dir_radiance[i] = 1.0f; }
    d.shading.light_strength = 1.0f;
    d.shading.roughness = 0.5f; d.shading.f0 = 0.04f;

    /* ---- the ball: orthographic and perspective, a light of 0.01 and 0.2 rad ---- */
    for (int persp = 0; persp < 2; ++persp) {
        /* 8 over half the view's height at the floor: the shadows' reach (0.3 of the height) past the ball's penumbra */
        cam_t c = persp ? (cam_t){ .tan_half = 0.4f, .aspect = (float)W / H, .n = 0.1f }
                        : (cam_t){ .ortho = true, .half_h = 8.0f, .aspect = (float)W / H, .n = 0.0f, .far_ = 40.0f };
        md_render_camera_t cam = make_camera(&c);
        md_render_frame_t f = frame_of(W, H, cam, b, 2);
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        d.camera = cam;
        d.shadows = false;
        ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d) && f_read(&fx, out, px0, P * 8));
        int width[2] = { 0, 0 };
        double pred[2] = { 0.0, 0.0 };
        for (int run = 0; run < 2; ++run) {
            const double theta = run ? 0.2 : 0.01;
            d.shadows = true;
            d.light_radius = (float)theta;
            ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d) && f_read(&fx, out, px1, P * 8));
            int lit = 0, dark = 0, face = 0, bad = 0;
            double dark_sum = 0.0;
            for (uint32_t y = 0; y < H; ++y) {
                for (uint32_t x = 0; x < W; ++x) {
                    ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
                    const size_t p = (size_t)y * W + x;
                    const double ref = half_bits_to_float(px0[4 * p + 1]), got = half_bits_to_float(px1[4 * p + 1]);
                    const double vis = ref > 1e-3 ? got / ref : 1.0;
                    double dist;
                    const double tb = sphere_t(r, bc, br, &dist);
                    if (tb > 0.0 && dist < br - 0.2) {                          /* the ball: its lit face */
                        const double n[3] = { (r.o[0] + tb * r.d[0] - bc[0]) / br, (r.o[1] + tb * r.d[1] - bc[1]) / br, (r.o[2] + tb * r.d[2] - bc[2]) / br };
                        if (dot3(n, L) < 0.3) continue;
                        face++;
                        if (fabs(vis - 1.0) > 3e-3) { bad++; if (bad < 6) printf("    %s, run %d: the ball's face (%u, %u) at %g\n", persp ? "perspective" : "orthographic", run, x, y, vis); }
                        continue;
                    }
                    if (dist < br + 0.2) continue;                              /* its silhouette */
                    const double tf = (z0 - r.o[2]) / r.d[2];
                    const double w[3] = { r.o[0] + tf * r.d[0] - bc[0], r.o[1] + tf * r.d[1] - bc[1], z0 - bc[2] };
                    const double wl = dot3(w, L);
                    const double e[3] = { w[0] - wl * L[0], w[1] - wl * L[1], w[2] - wl * L[2] };
                    const double dl = sqrt(dot3(e, e));
                    const double pw = persp ? 2.0 * c.tan_half / H * (r.o[2] - z0) : 2.0 * c.half_h / H;
                    const double reach = (br - wl) * tan(theta) + 15.0 * pw;
                    if (dl > br + reach) {
                        lit++;
                        if (fabs(vis - 1.0) > 3e-3) { bad++; if (bad < 6) printf("    %s, run %d: the floor lit (%u, %u) at %g\n", persp ? "perspective" : "orthographic", run, x, y, vis); }
                    } else if (dl < br - reach) {
                        dark++;
                        dark_sum += vis;
                        if (vis > 0.1) { bad++; if (bad < 6) printf("    %s, run %d: the umbra (%u, %u) at %g\n", persp ? "perspective" : "orthographic", run, x, y, vis); }
                    }
                }
            }
            /* the penumbra across the shadow's far edge on the middle row: from the left, where the visibility
               falls below 0.9 and below 0.1 */
            int x90 = -1, x10 = -1;
            for (uint32_t x = 0; x < W / 2 && x10 < 0; ++x) {
                const size_t p = (size_t)(H / 2) * W + x;
                const double vis = half_bits_to_float(px1[4 * p + 1]) / half_bits_to_float(px0[4 * p + 1]);
                if (x90 < 0 && vis < 0.9) x90 = (int)x;
                if (vis < 0.1) x10 = (int)x;
            }
            if (x90 >= 0 && x10 >= 0) {
                /* a disk light past a straight edge: 10 to 90 % over 0.687 of the penumbra's width, 2 D tan(theta)
                   across the light, D the distance along it to the edge, over Lz along the floor */
                ray_t r = pixel_ray(&c, W, H, 0.5 * (x90 + x10) + 0.5, H / 2 + 0.5);
                const double tf = (z0 - r.o[2]) / r.d[2];
                const double w[3] = { r.o[0] + tf * r.d[0] - bc[0], r.o[1] + tf * r.d[1] - bc[1], z0 - bc[2] };
                const double pw = persp ? 2.0 * c.tan_half / H * (r.o[2] - z0) : 2.0 * c.half_h / H;
                pred[run] = 0.687 * 2.0 * -dot3(w, L) * tan(theta) / L[2] / pw;
                width[run] = x10 - x90;
            }
            printf("    %s, radius %.2f: %d pixels lit, %d in the umbra (mean %.4f), %d of the ball's face; the far edge 10-90 %% over %d pixels (a disk light's alone: %.1f)\n",
                   persp ? "perspective" : "orthographic", theta, lit, dark, dark ? dark_sum / dark : 0.0, face, width[run], pred[run]);
            EXPECT_EQ(0, bad);
            EXPECT_GT(lit, 20000);
            if (run == 0) EXPECT_GT(dark, 300);
            EXPECT_LE(dark_sum, 0.01 * dark);
            EXPECT_GT(face, 2000);
        }
        /* the hard light's edge: the blur's and the upsample's ramp (an 8 texel box: 13 pixels from 10 to 90 %); the
           soft light's: the disk's penumbra through that ramp, about their widths' root sum of squares */
        const double want = sqrt(pred[1] * pred[1] + (double)width[0] * width[0]);
        EXPECT_GE(width[0], 10);
        EXPECT_LE(width[0], 16);
        EXPECT_GT(width[1], 0.85 * want);
        EXPECT_LT(width[1], 1.15 * want);
    }

    /* ---- the pebble, seen close: its shadow's core, where the ray toward the light passes within half its radius
       of its centre ---- */
    {
        cam_t c = { .ortho = true, .half_h = 0.6f, .aspect = (float)W / H, .n = 0.0f, .far_ = 40.0f };
        md_render_camera_t cam = make_camera(&c);
        const double sx = pc[0] - (pc[2] - z0) * L[0] / L[2], sy = pc[1];    /* its shadow's centre on the floor */
        cam.view[12] = (float)-sx; cam.view[13] = (float)-sy;
        md_render_batch_t bp[2] = { b[0], b[2] };
        md_render_frame_t f = frame_of(W, H, cam, bp, 2);
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        d.camera = cam;
        d.shadows = false;
        ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d) && f_read(&fx, out, px0, P * 8));
        d.shadows = true;
        d.light_radius = 0.02f;
        ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d) && f_read(&fx, out, px1, P * 8));
        int n_core = 0, shaded = 0;
        for (uint32_t y = 0; y < H; ++y) {
            for (uint32_t x = 0; x < W; ++x) {
                ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
                const double q[3] = { r.o[0] + sx, r.o[1] + sy, z0 };
                if ((q[0] - pc[0]) * (q[0] - pc[0]) + (q[1] - pc[1]) * (q[1] - pc[1]) < (pr + 0.02) * (pr + 0.02)) continue;
                const double w[3] = { q[0] - pc[0], q[1] - pc[1], q[2] - pc[2] };
                const double wl = dot3(w, L);
                const double e[3] = { w[0] - wl * L[0], w[1] - wl * L[1], w[2] - wl * L[2] };
                if (sqrt(dot3(e, e)) > 0.5 * pr) continue;
                const size_t p = (size_t)y * W + x;
                const double vis = half_bits_to_float(px1[4 * p + 1]) / half_bits_to_float(px0[4 * p + 1]);
                n_core++;
                shaded += vis < 0.1;
            }
        }
        printf("    the pebble: %d pixels in its shadow's core, %d of them below 0.1\n", n_core, shaded);
        EXPECT_GT(n_core, 100);
        EXPECT_EQ(n_core, shaded);
    }

    /* ---- a light along the view: what it shadows is hidden ---- */
    {
        cam_t c = { .ortho = true, .half_h = 6.0f, .aspect = (float)W / H, .n = 0.0f, .far_ = 40.0f };
        md_render_camera_t cam = make_camera(&c);
        md_render_frame_t f = frame_of(W, H, cam, b, 2);
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        d.camera = cam;
        d.shading.light_dir[0] = 0.0f; d.shading.light_dir[1] = 0.0f; d.shading.light_dir[2] = 1.0f;
        d.shadows = false;
        ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d) && f_read(&fx, out, px0, P * 8));
        d.shadows = true;
        ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d) && f_read(&fx, out, px1, P * 8));
        EXPECT_EQ(0, memcmp(px0, px1, P * 8));
    }

    md_gpu_texture_destroy(out);
    md_compose_destroy(cx);
    free(px0); free(px1);
    f_close(&fx);
}

/* Shadows against traced ones, on a protein: 1K4R in space fill (van der Waals radii), seen from 90 and 200 A along
   z under viamd's key light (1, 1, 1) of 10 degrees, settled over 32 frames with a history. Each pixel's visibility
   of the light is traced against every atom (32 rays over the disk); over the pixels facing the light, the mean
   difference from it, and over those within 2 pixels of another atom (the creases, where the blur and the upsample
   once carried the lit side of one atom into the crevice beside it: a light seam along every contact). Depth-only
   filters made 0.063 overall and 0.077 at the creases from 90 A, 0.101 and 0.104 from 200 A; with the normal test
   0.048 and 0.058, 0.064 and 0.067; the bounds lie between. A screen-space estimate cannot see what lies behind the
   nearest atoms or outside the view, so not near 0. */
typedef struct { int nx, ny, nz; double lo[3], cs; int* start; int* list; } atom_grid_t;

static int grid_cell(const atom_grid_t* g, int x, int y, int z) { return (z * g->ny + y) * g->nx + x; }

static void grid_build(atom_grid_t* g, const double (*C)[3], const double* R, int n, double cs) {
    double lo[3] = { 1e30, 1e30, 1e30 }, hi[3] = { -1e30, -1e30, -1e30 };
    for (int i = 0; i < n; ++i) for (int k = 0; k < 3; ++k) { lo[k] = fmin(lo[k], C[i][k] - R[i]); hi[k] = fmax(hi[k], C[i][k] + R[i]); }
    g->cs = cs;
    for (int k = 0; k < 3; ++k) g->lo[k] = lo[k] - 1e-3;
    g->nx = (int)((hi[0] - g->lo[0]) / cs) + 1; g->ny = (int)((hi[1] - g->lo[1]) / cs) + 1; g->nz = (int)((hi[2] - g->lo[2]) / cs) + 1;
    const int nc = g->nx * g->ny * g->nz;
    int* cnt = calloc(nc + 1, sizeof(int));
    for (int pass = 0; pass < 2; ++pass) {
        for (int i = 0; i < n; ++i) {
            int a[3], b[3];
            for (int k = 0; k < 3; ++k) { a[k] = (int)((C[i][k] - R[i] - g->lo[k]) / cs); b[k] = (int)((C[i][k] + R[i] - g->lo[k]) / cs); }
            for (int z = a[2]; z <= b[2]; ++z) for (int y = a[1]; y <= b[1]; ++y) for (int x = a[0]; x <= b[0]; ++x) {
                const int c = grid_cell(g, x, y, z);
                if (pass == 0) cnt[c + 1]++; else g->list[cnt[c]++] = i;
            }
        }
        if (pass == 0) {
            for (int c = 0; c < nc; ++c) cnt[c + 1] += cnt[c];
            g->start = malloc((nc + 1) * sizeof(int));
            memcpy(g->start, cnt, (nc + 1) * sizeof(int));
            g->list = malloc((cnt[nc] + 1) * sizeof(int));
        }
    }
    free(cnt);
}

/* The nearest hit along o + t d, t in (tmin, tmax), past atom skip; any: the first found */
static double grid_trace(const atom_grid_t* g, const double (*C)[3], const double* R, const double o[3], const double d[3], double tmin, double tmax,
                         int skip, bool any, int* who) {
    double t0 = tmin, t1 = tmax;
    const int nn[3] = { g->nx, g->ny, g->nz };
    for (int k = 0; k < 3; ++k) {
        const double lo = g->lo[k], hi = g->lo[k] + nn[k] * g->cs;
        if (fabs(d[k]) < 1e-12) { if (o[k] < lo || o[k] > hi) return -1; continue; }
        double ta = (lo - o[k]) / d[k], tb = (hi - o[k]) / d[k];
        if (ta > tb) { const double s = ta; ta = tb; tb = s; }
        t0 = fmax(t0, ta); t1 = fmin(t1, tb);
    }
    *who = -1;
    if (t0 > t1) return -1;
    int ci[3], step[3];
    double tnext[3], tdel[3];
    for (int k = 0; k < 3; ++k) {
        ci[k] = (int)((o[k] + d[k] * t0 - g->lo[k]) / g->cs);
        ci[k] = ci[k] < 0 ? 0 : ci[k] >= nn[k] ? nn[k] - 1 : ci[k];
        if (d[k] > 0)      { step[k] =  1; tnext[k] = (g->lo[k] + (ci[k] + 1) * g->cs - o[k]) / d[k]; tdel[k] =  g->cs / d[k]; }
        else if (d[k] < 0) { step[k] = -1; tnext[k] = (g->lo[k] + ci[k] * g->cs - o[k]) / d[k];       tdel[k] = -g->cs / d[k]; }
        else               { step[k] =  0; tnext[k] = 1e300; tdel[k] = 1e300; }
    }
    double best = 1e300;
    for (;;) {
        const int c = grid_cell(g, ci[0], ci[1], ci[2]);
        for (int e = g->start[c]; e < g->start[c + 1]; ++e) {
            const int i = g->list[e];
            if (i == skip) continue;
            const double oc[3] = { o[0] - C[i][0], o[1] - C[i][1], o[2] - C[i][2] };
            const double b = dot3(oc, d), h = b * b - (dot3(oc, oc) - R[i] * R[i]);
            if (h < 0) continue;
            const double t = -b - sqrt(h);
            if (t <= tmin || t >= tmax) continue;
            if (any) { *who = i; return t; }
            if (t < best) { best = t; *who = i; }
        }
        const int k = tnext[0] < tnext[1] ? (tnext[0] < tnext[2] ? 0 : 2) : (tnext[1] < tnext[2] ? 1 : 2);
        if (best <= tnext[k] || tnext[k] > t1) break;
        ci[k] += step[k];
        if (ci[k] < 0 || ci[k] >= nn[k]) break;
        tnext[k] += tdel[k];
    }
    return best < 1e299 ? best : -1;
}

static bool load_system(md_system_t* sys, md_system_state_t* state, const char* file);

UTEST(render, compose_shadows_match_traced_ones) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(load_system(&sys, &state, MD_UNITTEST_DATA_DIR "/1k4r.pdb"));
    int n = 0;
    double (*A)[3] = malloc(sys.atom.count * sizeof(*A));
    double (*C)[3] = malloc(sys.atom.count * sizeof(*C));
    double* R = malloc(sys.atom.count * sizeof(double));
    float* pos = malloc(sys.atom.count * 12);
    float* rad = malloc(sys.atom.count * 4);
    double ctr[3] = { 0, 0, 0 };
    for (size_t i = 0; i < sys.atom.count; ++i) {
        const md_atomic_number_t z = md_atom_atomic_number(&sys.atom, i);
        if (!z) continue;
        for (int k = 0; k < 3; ++k) { A[n][k] = state.xyz[i].elem[k]; ctr[k] += A[n][k]; }
        R[n] = md_atomic_number_vdw_radius(z);
        n++;
    }
    ASSERT_GT(n, 9000);
    for (int k = 0; k < 3; ++k) ctr[k] /= n;
    double L[3] = { 1, 1, 1 }, u[3], v[3];
    { const double l = sqrt(dot3(L, L)); for (int k = 0; k < 3; ++k) L[k] /= l; }
    { const double a[3] = { 1, 0, 0 };
      u[0] = a[1] * L[2] - a[2] * L[1]; u[1] = a[2] * L[0] - a[0] * L[2]; u[2] = a[0] * L[1] - a[1] * L[0];
      const double lu = sqrt(dot3(u, u)); for (int k = 0; k < 3; ++k) u[k] /= lu;
      v[0] = L[1] * u[2] - L[2] * u[1]; v[1] = L[2] * u[0] - L[0] * u[2]; v[2] = L[0] * u[1] - L[1] * u[0]; }
    const double theta = 10.0 * 3.14159265358979 / 180.0;
    enum { NL = 32 };
    double Ld[NL][3];   /* the disk: a sunflower of 32 directions */
    for (int s = 0; s < NL; ++s) {
        const double rr = sqrt((s + 0.5) / NL) * tan(theta), ph = s * 2.39996323;
        for (int k = 0; k < 3; ++k) Ld[s][k] = L[k] + rr * (cos(ph) * u[k] + sin(ph) * v[k]);
        const double l = sqrt(dot3(Ld[s], Ld[s])); for (int k = 0; k < 3; ++k) Ld[s][k] /= l;
    }
    const uint32_t W = 640, H = 400, P = W * H;
    cam_t c = { .tan_half = 0.41421356f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    md_compose_ctx_t cx = md_compose_create(fx.dev);
    ASSERT_TRUE(cx != NULL);
    md_gpu_texture_desc_t td = {0};
    td.type = MD_GPU_TEX_2D; td.usage = MD_GPU_TEX_STORAGE; td.width = W; td.height = H;
    td.format = MD_GPU_FORMAT_RGBA16_FLOAT; td.label = "compose";
    md_gpu_texture_t out = md_gpu_texture_create(fx.gfx, &td);
    uint16_t* px0 = malloc(P * 8);
    uint16_t* px1 = malloc(P * 8);
    int* shows = malloc(P * sizeof(int));
    double* ht = malloc(P * sizeof(double));
    const double dist[2] = { 90.0, 200.0 }, bound[2][2] = { { 0.055, 0.067 }, { 0.082, 0.085 } };
    for (int run = 0; run < 2; ++run) {
        /* the camera along z, dist from the centre: the atoms in its view space */
        for (int i = 0; i < n; ++i) {
            for (int k = 0; k < 3; ++k) C[i][k] = A[i][k] - ctr[k] - (k == 2 ? dist[run] : 0.0);
            for (int k = 0; k < 3; ++k) pos[3 * i + k] = (float)C[i][k];
            rad[i] = (float)R[i];
        }
        md_render_batch_t b = {0};
        b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = (uint32_t)n; b.points.count = (uint32_t)n;
        b.points.position = f_buf(&fx, pos, n * 12); b.points.radius = f_buf(&fx, rad, n * 4);
        b.style.spheres.radius_scale = 1.0f;
        b.color.mode = MD_RENDER_COLOR_UNIFORM; b.color.uniform = 0xFFFFFFFFu;
        md_render_frame_t f = frame_of(W, H, cam, &b, 1);
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        md_compose_desc_t d = {0};
        d.camera = cam; d.target = out;
        d.shading.mode = MD_COMPOSE_SHADING_PBR; d.shading.linear_colors = true;
        for (int i = 0; i < 3; ++i) { d.shading.light_dir[i] = (float)L[i]; d.shading.dir_radiance[i] = 1.0f; }
        d.shading.light_strength = 1.0f; d.shading.roughness = 0.5f; d.shading.f0 = 0.04f;
        ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d) && f_read(&fx, out, px0, P * 8));
        d.shadows = true;
        d.light_radius = (float)theta;
        md_compose_history_t hy = md_compose_history_create();
        d.history = hy;
        for (int i = 0; i < 32; ++i) ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d));
        ASSERT_TRUE(f_read(&fx, out, px1, P * 8));
        md_compose_history_destroy(fx.gfx, hy);

        atom_grid_t g;
        grid_build(&g, (const double (*)[3])C, R, n, 3.0);
        for (uint32_t y = 0; y < H; ++y) for (uint32_t x = 0; x < W; ++x) {
            ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
            int who;
            ht[y * W + x] = grid_trace(&g, (const double (*)[3])C, R, r.o, r.d, 0.0, 1e4, -1, false, &who);
            shows[y * W + x] = who;
        }
        double sum[2] = { 0, 0 };
        int cnt[2] = { 0, 0 };
        for (uint32_t y = 0; y < H; ++y) for (uint32_t x = 0; x < W; ++x) {
            const size_t p = (size_t)y * W + x;
            const int j = shows[p];
            if (j < 0) continue;
            ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
            double q[3], nrm[3];
            for (int k = 0; k < 3; ++k) { q[k] = r.o[k] + r.d[k] * ht[p]; nrm[k] = (q[k] - C[j][k]) / R[j]; }
            const double ref = half_bits_to_float(px0[4 * p + 1]);
            if (dot3(nrm, L) < 0.25 || ref < 1e-3) continue;
            int lit = 0, who;
            for (int s = 0; s < NL; ++s) {
                if (dot3(nrm, Ld[s]) > 0.0 && grid_trace(&g, (const double (*)[3])C, R, q, Ld[s], 1e-4, 1e4, j, true, &who) < 0) lit++;
            }
            const double err = fabs(half_bits_to_float(px1[4 * p + 1]) / ref - (double)lit / NL);
            bool crease = false;
            for (int oy = -2; oy <= 2 && !crease; ++oy) for (int ox = -2; ox <= 2 && !crease; ++ox) {
                const int sx = (int)x + ox, sy = (int)y + oy;
                crease = sx >= 0 && sy >= 0 && sx < (int)W && sy < (int)H && shows[(size_t)sy * W + sx] >= 0 && shows[(size_t)sy * W + sx] != j;
            }
            sum[0] += err; cnt[0]++;
            if (crease) { sum[1] += err; cnt[1]++; }
        }
        free(g.start); free(g.list);
        const double all = sum[0] / fmax(cnt[0], 1), at = sum[1] / fmax(cnt[1], 1);
        printf("    from %.0f A: %d pixels facing the light, %d of them at creases; the mean difference from the traced %.3f, at the creases %.3f\n",
               dist[run], cnt[0], cnt[1], all, at);
        EXPECT_GT(cnt[0], 30000);
        EXPECT_GT(cnt[1], 5000);
        EXPECT_LT(all, bound[run][0]);
        EXPECT_LT(at, bound[run][1]);
    }
    md_gpu_texture_destroy(out);
    md_compose_destroy(cx);
    free(px0); free(px1); free(shows); free(ht); free(A); free(C); free(R); free(pos); free(rad);
    md_system_free(&sys);
    md_vm_arena_destroy(alloc);
    f_close(&fx);
}

/* A soft shadow settles smooth: a thin rod (a capsule, radius 0.15) high over a floor, lying along the light, seen from
   above (orthographic) under a light of 0.35 rad (20 degrees) from aside, with a history over one raster (and once
   without). The light's chord is taken across the slice, so each chord moves the rod's narrow shadow sideways: fixed
   chords make as many copies of it, stripes along the light (the bands of a soft shadow seen close), and so do chords
   whose steps keep the same phase. Across the shadow, the occlusion's ripple about its own 9-pixel mean (5 columns
   averaged), over where it is above a tenth of its peak, settled over 32 frames and then averaged over 64 (what the
   history converges to, its noise averaged out): below 0.008 of the peak. */
UTEST(render, compose_soft_shadow_settles_smooth) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 768, H = 576, P = W * H;
    const double z0 = -20.0, hr = 5.0;
    const double L[3] = { 0.6, 0.0, 0.8 };
    float quad[12] = { -40, -40, (float)z0,  40, -40, (float)z0,  40, 40, (float)z0,  -40, 40, (float)z0 };
    const uint32_t tri[6] = { 0, 1, 2, 0, 2, 3 };
    float rod[6] = { -4.0f, 0.0f, (float)(z0 + hr),  4.0f, 0.0f, (float)(z0 + hr) };
    md_render_batch_t b[2];
    memset(b, 0, sizeof(b));
    b[0].key = 1; b[0].kind = MD_RENDER_TRIANGLES; b[0].count = 2; b[0].points.count = 4;
    b[0].points.position = f_buf(&fx, quad, sizeof(quad)); b[0].index = f_buf(&fx, tri, sizeof(tri));
    b[1].key = 2; b[1].kind = MD_RENDER_CAPSULES; b[1].count = 1; b[1].points.count = 2;
    b[1].points.position = f_buf(&fx, rod, sizeof(rod)); b[1].style.capsules.radius = 0.15f;
    for (int i = 0; i < 2; ++i) { b[i].color.mode = MD_RENDER_COLOR_UNIFORM; b[i].color.uniform = 0xFFFFFFFFu; }
    md_compose_ctx_t cx = md_compose_create(fx.dev);
    ASSERT_TRUE(cx != NULL);
    md_gpu_texture_desc_t td = {0};
    td.type = MD_GPU_TEX_2D; td.usage = MD_GPU_TEX_STORAGE; td.width = W; td.height = H;
    td.format = MD_GPU_FORMAT_RGBA16_FLOAT; td.label = "compose";
    md_gpu_texture_t out = md_gpu_texture_create(fx.gfx, &td);
    uint16_t* px0 = malloc(P * 8);
    uint16_t* px1 = malloc(P * 8);
    cam_t c = { .ortho = true, .half_h = 8.0f, .aspect = (float)W / H, .n = 0.0f, .far_ = 40.0f };
    const double pw = 2.0 * c.half_h / H;
    md_render_camera_t cam = make_camera(&c);
    md_render_frame_t f = frame_of(W, H, cam, b, 2);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_compose_desc_t d = {0};
    d.camera = cam;
    d.target = out;
    d.shading.mode = MD_COMPOSE_SHADING_PBR;
    d.shading.linear_colors = true;
    for (int i = 0; i < 3; ++i) { d.shading.light_dir[i] = (float)L[i]; d.shading.dir_radiance[i] = 1.0f; }
    d.shading.light_strength = 1.0f;
    d.shading.roughness = 0.5f; d.shading.f0 = 0.04f;
    ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d) && f_read(&fx, out, px0, P * 8));
    d.shadows = true;
    d.light_radius = 0.35f;
    /* a column through the rod's shadow on the floor, past the rod's own end on the screen */
    const int col = (int)(0.5 * W + (-4.0 - 2.0) / pw);
    double ripple[2], peak[2];
    for (int hist = 0; hist < 2; ++hist) {
        md_compose_history_t hy = hist ? md_compose_history_create() : NULL;
        d.history = hy;
        /* settled over 32 frames, then the mean of the next NA as they are shown */
        for (int i = 0; i < (hist ? 32 : 0); ++i) ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d));
        const int NA = hist ? 64 : 1;
        /* the occlusion down the column: the mean of 5 columns */
        double o[576];
        memset(o, 0, sizeof(o));
        for (int fr = 0; fr < NA; ++fr) {
            ASSERT_TRUE(md_compose(fx.gfx, cx, fx.view, &d) && f_read(&fx, out, px1, P * 8));
            for (uint32_t y = 0; y < H; ++y) {
                for (int l = -2; l <= 2; ++l) {
                    const size_t p = (size_t)y * W + (size_t)(col + l);
                    o[y] += 0.2 / NA * (1.0 - half_bits_to_float(px1[4 * p + 1]) / half_bits_to_float(px0[4 * p + 1]));
                }
            }
        }
        peak[hist] = 0.0;
        for (uint32_t y = 0; y < H; ++y) peak[hist] = fmax(peak[hist], o[y]);
        double sum = 0.0;
        int m = 0;
        for (uint32_t y = 4; y + 4 < H; ++y) {
            if (o[y] < 0.1 * peak[hist]) continue;
            double avg = 0.0;
            for (int k = -4; k <= 4; ++k) avg += o[y + k] / 9.0;
            sum += (o[y] - avg) * (o[y] - avg);
            m++;
        }
        ripple[hist] = m ? sqrt(sum / m) / peak[hist] : 0.0;
        printf("    %s: the shadow across %d pixels, its peak occlusion %.3f, its ripple %.4f of it\n", hist ? "settled with a history, 64 frames' mean" : "no history", m, peak[hist], ripple[hist]);
        if (getenv("MD_DUMP_PROFILE")) { for (uint32_t y = 0; y < H; ++y) if (o[y] >= 0.1 * peak[hist]) printf("%.3f ", o[y]); printf("\n"); }
        if (hy) md_compose_history_destroy(fx.gfx, hy);
    }
    /* the strata's centres alone (as viamd had them) make 0.025, a staircase of bumps; drawn within them but each
       chord paired with the same phase every frame, 0.011 (the history converges to those 16 pairs' mean); paired
       anew each frame, 0.005. Without a history the stripes become a grain of the same size, which this does not
       tell apart */
    EXPECT_LT(ripple[1], 0.008);
    EXPECT_GT(peak[1], 0.10);
    md_gpu_texture_destroy(out);
    md_compose_destroy(cx);
    free(px0); free(px1);
    f_close(&fx);
}

/* ---- Post ----------------------------------------------------------------------------- */

/* md_post.slang's display transform, in C: the reference */
static cf3 c_neutral(cf3 c) {
    const float sc = 0.8f - 0.04f, des = 0.15f;
    float x = fminf(c.x, fminf(c.y, c.z));
    float off = x < 0.08f ? x - 6.25f * x * x : 0.04f;
    c = cf(c.x - off, c.y - off, c.z - off);
    float peak = fmaxf(c.x, fmaxf(c.y, c.z));
    if (peak < sc) return c;
    const float d = 1.0f - sc;
    float np = 1.0f - d * d / (peak + d - sc);
    c = cmul(c, np / peak);
    float g = 1.0f - 1.0f / (des * (peak - np) + 1.0f);
    return cmix3(c, cf(np, np, np), g);
}
static cf3 c_aces(cf3 c) {
    cf3 v = cf(0.59719f * c.x + 0.35458f * c.y + 0.04823f * c.z, 0.07600f * c.x + 0.90834f * c.y + 0.01566f * c.z, 0.02840f * c.x + 0.13383f * c.y + 0.83777f * c.z);
    float r[3], vv[3] = { v.x, v.y, v.z };
    for (int i = 0; i < 3; ++i) r[i] = (vv[i] * (vv[i] + 0.0245786f) - 0.000090537f) / (vv[i] * (0.983729f * vv[i] + 0.4329510f) + 0.238081f);
    return cf(1.60475f * r[0] - 0.53108f * r[1] - 0.07367f * r[2], -0.10208f * r[0] + 1.10813f * r[1] - 0.00605f * r[2], -0.00327f * r[0] - 0.07276f * r[1] + 1.07602f * r[2]);
}
static float c_hable1(float x) { return ((x * (0.15f * x + 0.05f) + 0.004f) / (x * (0.15f * x + 0.5f) + 0.06f)) - 0.02f / 0.3f; }
static cf3 c_curve(int mode, cf3 x) {
    if (mode == 1) { float w = c_neutral(cf(8, 8, 8)).x; return cmul(c_neutral(x), 1.0f / w); }
    if (mode == 2) { float w = c_aces(cf(8, 8, 8)).x;    return cmul(c_aces(x), 1.0f / w); }
    if (mode == 3) { float w = c_hable1(11.2f); return cf(c_hable1(2 * x.x) / w, c_hable1(2 * x.y) / w, c_hable1(2 * x.z) / w); }
    return x;
}
static float c_l2s(float c) { c = csat(c); return c < 0.0031308f ? c * 12.92f : 1.055f * powf(c, 1.0f / 2.4f) - 0.055f; }

static md_gpu_texture_t f_tex(fix_t* fx, md_gpu_format_t format, md_gpu_tex_usage_t usage, uint32_t w, uint32_t h, const char* label) {
    md_gpu_texture_desc_t td = {0};
    td.type = MD_GPU_TEX_2D; td.usage = usage; td.width = w; td.height = h; td.format = format; td.label = label;
    return md_gpu_texture_create(fx->gfx, &td);
}

static bool f_upload_tex(fix_t* fx, md_gpu_texture_t t, const void* src, size_t size) {
    md_gpu_tex_region_t r = {0};
    r.extent[2] = 1;
    return md_gpu_upload_texture(fx->gfx, t, &r, src, size);
}

/* The display transform of every curve over premultiplied radiance of
   coverage 0, a quarter, 0.6 and 1, against the reference */
UTEST(render, post_display_curves) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 32, H = 8, P = W * H;
    uint16_t* in = malloc(P * 8);
    uint16_t* px = malloc(P * 8);
    for (uint32_t i = 0; i < P; ++i) {
        const float a = (float[]){ 0.0f, 0.25f, 0.6f, 1.0f }[i % 4];
        const float L[3] = { 12.0f * fmodf(i * 0.6180339f, 1.0f), 3.0f * fmodf(i * 0.4142135f, 1.0f), 0.5f * fmodf(i * 0.7320508f, 1.0f) };
        for (int k = 0; k < 3; ++k) in[4 * i + k] = float_to_half(L[k] * a);
        in[4 * i + 3] = float_to_half(a);
    }
    md_gpu_texture_t scene = f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_SAMPLED, W, H, "scene");
    md_gpu_texture_t out   = f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_STORAGE, W, H, "display");
    ASSERT_TRUE(f_upload_tex(&fx, scene, in, P * 8));
    md_post_ctx_t pc = md_post_create(fx.dev);
    ASSERT_TRUE(pc != NULL);
    for (int curve = 0; curve < 4; ++curve) {
        md_post_display_t d = { .scene = scene, .target = out, .curve = (md_post_curve_t)curve, .exposure = 1.3f, .gamma = 2.0f,
                                .background = { 0.9f, 0.5f, 0.1f } };
        ASSERT_TRUE(md_post_display(fx.gfx, pc, &d));
        ASSERT_TRUE(f_read(&fx, out, px, P * 8));
        /* without a curve: exposure 1, gamma 2.2 */
        const float e = curve ? 1.3f : 1.0f, g = curve ? 2.0f : 2.2f, kg = g / 2.2f;
        const cf3 bg = cf(c_s2l(powf(0.9f, kg)), c_s2l(powf(0.5f, kg)), c_s2l(powf(0.1f, kg)));
        double worst = 0;
        int bad = 0;
        for (uint32_t i = 0; i < P; ++i) {
            const float a = half_bits_to_float(in[4 * i + 3]);
            cf3 L = cf(half_bits_to_float(in[4 * i]), half_bits_to_float(in[4 * i + 1]), half_bits_to_float(in[4 * i + 2]));
            cf3 sc = a > 1e-4f ? c_curve(curve, cmul(L, e / a)) : cf(0, 0, 0);
            cf3 col = cadd(cmul(cf(csat(sc.x), csat(sc.y), csat(sc.z)), a), cmul(bg, 1 - a));
            const float exp[3] = { powf(c_l2s(col.x), 2.2f / g), powf(c_l2s(col.y), 2.2f / g), powf(c_l2s(col.z), 2.2f / g) };
            for (int k = 0; k < 3; ++k) {
                const double err = fabs(half_bits_to_float(px[4 * i + k]) - exp[k]);
                worst = fmax(worst, err);
                if (err > 2e-3) { bad++; if (bad < 6) printf("    curve %d pixel %u channel %d: %g against %g\n", curve, i, k, half_bits_to_float(px[4 * i + k]), exp[k]); }
            }
            if (half_bits_to_float(px[4 * i + 3]) != 1.0f) bad++;
        }
        printf("    curve %d: %.5f off at most\n", curve, worst);
        EXPECT_EQ(0, bad);
    }
    md_post_destroy(pc);
    md_gpu_texture_destroy(scene);
    md_gpu_texture_destroy(out);
    free(in); free(px);
    f_close(&fx);
}

/* A view's frame through md_compose and md_post_display */
typedef struct {
    md_compose_ctx_t cx;
    md_post_ctx_t    pc;
    md_gpu_texture_t scene, frame;
} f_post_t;

static bool f_frame(fix_t* fx, f_post_t* fp, md_render_frame_t* f, md_render_status_t* st) {
    if (!md_render_view_draw(fx->gfx, fx->view, f, st)) return false;
    md_compose_desc_t d = {0};
    d.camera = f->camera;
    d.target = fp->scene;
    d.shading.mode = MD_COMPOSE_SHADING_PBR;
    d.shading.light_dir[0] = 0.4f; d.shading.light_dir[1] = 0.6f; d.shading.light_dir[2] = 0.7f;
    d.shading.light_strength = 1.0f;
    for (int i = 0; i < 3; ++i) { d.shading.dir_radiance[i] = 2.7f; d.shading.sky_radiance[i] = 0.59f; d.shading.ground_radiance[i] = 0.49f; }
    d.shading.roughness = 0.4f; d.shading.f0 = 0.04f;
    if (!md_compose(fx->gfx, fp->cx, fx->view, &d)) return false;
    md_post_display_t pd = { .scene = fp->scene, .target = fp->frame, .curve = MD_POST_CURVE_NEUTRAL, .exposure = 1.0f, .gamma = 2.2f,
                             .background = { 1, 1, 1 } };
    return md_post_display(fx->gfx, fp->pc, &pd);
}

/* The temporal resolve. A frame jittered by j, resolved alone, is the
   unjittered frame (bilinearly, where it is smooth), and far less so with
   the jitter's sign turned; a still view resolved over 16 jittered frames
   settles on the unjittered image. */
UTEST(render, post_resolve_unjitters_and_settles) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 96, H = 72, P = W * H;
    cam_t c = { .tan_half = 0.4f, .aspect = (float)W / H, .n = 0.1f };
    const float ctr[3] = { 0.0f, 0.0f, -12.0f };
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = 1; b.points.count = 1; b.points.position = f_buf(&fx, ctr, sizeof(ctr));
    b.style.spheres.radius_add = 3.0f; b.color.mode = MD_RENDER_COLOR_UNIFORM; b.color.uniform = 0xFF3080D0u;
    f_post_t fp = { md_compose_create(fx.dev), md_post_create(fx.dev),
                    f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_STORAGE | MD_GPU_TEX_SAMPLED, W, H, "scene"),
                    f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_STORAGE | MD_GPU_TEX_SAMPLED, W, H, "frame") };
    ASSERT_TRUE(fp.cx && fp.pc);
    md_gpu_texture_t hist[2] = { f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_STORAGE | MD_GPU_TEX_SAMPLED, W, H, "history 0"),
                                 f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_STORAGE | MD_GPU_TEX_SAMPLED, W, H, "history 1") };
    uint16_t* ref = malloc(P * 8);
    uint16_t* got = malloc(P * 8);
    uint16_t* last = malloc(P * 8);

    /* the unjittered frame */
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &b, 1);
    f.jitter = MD_RENDER_JITTER_NONE;
    ASSERT_TRUE(f_frame(&fx, &fp, &f, NULL));
    ASSERT_TRUE(f_read(&fx, fp.frame, ref, P * 8));
    /* the sphere's inside, away from its edge: r < 0.7 of its radius on the screen */
    const double rs = 3.0 / (12.0 * c.tan_half) * 0.5 * H;
    #define INSIDE(x, y) (((x) + 0.5 - 0.5 * W) * ((x) + 0.5 - 0.5 * W) + ((y) + 0.5 - 0.5 * H) * ((y) + 0.5 - 0.5 * H) < 0.49 * rs * rs)
    double err[2] = { 0, 0 }, worst = 0;
    int n = 0;
    const float j[2] = { 0.3f, -0.2f };
    f.jitter = MD_RENDER_JITTER_GIVEN;
    f.jitter_offset[0] = j[0]; f.jitter_offset[1] = j[1];
    ASSERT_TRUE(f_frame(&fx, &fp, &f, NULL));
    for (int sign = 0; sign < 2; ++sign) {
        md_post_resolve_t r = { .view = fx.view, .camera = f.camera, .jitter = { sign ? -j[0] : j[0], sign ? -j[1] : j[1] },
                                .frame = fp.frame, .history = hist[0], .feedback_min = 0.8f, .feedback_max = 0.95f };
        ASSERT_TRUE(md_post_resolve(fx.gfx, fp.pc, &r));
        ASSERT_TRUE(f_read(&fx, hist[0], got, P * 8));
        n = 0;
        for (uint32_t y = 0; y < H; ++y) for (uint32_t x = 0; x < W; ++x) {
            if (!INSIDE(x, y)) continue;
            const size_t p = (size_t)y * W + x;
            for (int k = 0; k < 3; ++k) {
                const double e = fabs(half_bits_to_float(got[4 * p + k]) - half_bits_to_float(ref[4 * p + k]));
                err[sign] += e;
                if (!sign) worst = fmax(worst, e);
            }
            n++;
        }
        err[sign] /= 3.0 * n;
    }
    printf("    a frame jittered by (%.1f, %.1f) resolved alone, against the unjittered over %d pixels: %.5f mean (%.5f at most); the jitter's sign turned: %.5f\n",
           j[0], j[1], n, err[0], worst, err[1]);
    EXPECT_LT(err[0], 0.2 * err[1]);
    EXPECT_LT(err[0], 0.002);
    EXPECT_LT(worst, 0.03);     /* bilinear across the highlight's peak */

    /* still: 16 frames of the Halton sequence, each resolved into the other history */
    int cur = 0, nan = 0;
    double settle = 0, still = 0;
    for (int i = 0; i < 16; ++i) {
        float hx = 0, hy = 0;
        for (int base = 2, k = 0; k < 2; base = 3, ++k) {
            float r = 0, fr = 1.0f / base;
            for (int m = i + 1; m > 0; m /= base, fr /= base) r += fr * (m % base);
            if (k == 0) hx = r - 0.5f; else hy = r - 0.5f;
        }
        f.jitter_offset[0] = hx; f.jitter_offset[1] = hy;
        ASSERT_TRUE(f_frame(&fx, &fp, &f, NULL));
        md_post_resolve_t r = { .view = fx.view, .camera = f.camera, .jitter = { hx, hy }, .frame = fp.frame,
                                .history_prev = i ? hist[cur ^ 1] : (md_gpu_texture_t)0, .history = hist[cur], .feedback_min = 0.8f, .feedback_max = 0.95f };
        ASSERT_TRUE(md_post_resolve(fx.gfx, fp.pc, &r));
        if (i == 14) ASSERT_TRUE(f_read(&fx, hist[cur], last, P * 8));
        cur ^= 1;
    }
    ASSERT_TRUE(f_read(&fx, hist[cur ^ 1], got, P * 8));
    for (uint32_t p = 0; p < P; ++p) for (int k = 0; k < 4; ++k) nan += !isfinite(half_bits_to_float(got[4 * p + k]));
    for (uint32_t y = 0; y < H; ++y) for (uint32_t x = 0; x < W; ++x) {
        if (!INSIDE(x, y)) continue;
        const size_t p = (size_t)y * W + x;
        for (int k = 0; k < 3; ++k) {
            settle = fmax(settle, fabs(half_bits_to_float(got[4 * p + k]) - half_bits_to_float(ref[4 * p + k])));
            still  = fmax(still,  fabs(half_bits_to_float(got[4 * p + k]) - half_bits_to_float(last[4 * p + k])));
        }
    }
    #undef INSIDE
    printf("    still, 16 jittered frames: %.5f off the unjittered at most, %.5f from the frame before\n", settle, still);
    EXPECT_EQ(0, nan);
    EXPECT_LT(settle, 0.03);
    EXPECT_LT(still, 0.005);
    md_gpu_texture_destroy(hist[0]); md_gpu_texture_destroy(hist[1]);
    md_gpu_texture_destroy(fp.scene); md_gpu_texture_destroy(fp.frame);
    md_post_destroy(fp.pc); md_compose_destroy(fp.cx);
    free(ref); free(got); free(last);
    f_close(&fx);
}

/* The motion blur, by what it must do: a flat (unlit) dark rectangle on the white background, 41 x 16 pixels, its
   view moved D pixels along x between two rasters (orthographic), resolved with the frame before as the history.
   The history is as without the blur, to the bit; the image shown is too wherever nothing moves within reach of the
   tiles (32 pixels past the rectangle and its motion), and everywhere when the motion is slower than 2 pixels.
   Across its right edge, along the motion, the image shown goes from it to the background over the smear: 11 taps
   over D times the strength weighted 6 - |i|, so 10 to 90 % over 6 of their 10 spacings and the taps' bilinear
   pixel (15 px at 24, 7.8 at 12), within a fifth and 2 px (the noise that offsets the taps; 5 rows averaged); the
   history over a pixel or two. Across its top edge, along which the motion runs, as sharp as the history. Still,
   but for the jitter (the second raster at another given offset): the targets say nothing moved and the image shown
   is the history, to the bit; moved, they say it did. */
UTEST(render, post_motion_blur) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 192, H = 128, P = W * H;
    cam_t c = { .ortho = true, .half_h = 5.0f, .aspect = (float)W / H, .n = 0.0f, .far_ = 40.0f };
    const double pw = 2.0 * c.half_h / H;
    const double hw = 20.5, hh = 8.0;                       /* the rectangle's half extents, pixels */
    const float z = -10.0f, ex = (float)(hw * pw), ey = (float)(hh * pw);
    float quad[12] = { -ex, -ey, z,  ex, -ey, z,  ex, ey, z,  -ex, ey, z };
    const uint32_t tri[6] = { 0, 1, 2, 0, 2, 3 };
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_TRIANGLES; b.count = 2; b.points.count = 4;
    b.points.position = f_buf(&fx, quad, sizeof(quad)); b.index = f_buf(&fx, tri, sizeof(tri));
    b.color.mode = MD_RENDER_COLOR_UNIFORM; b.color.uniform = 0xFF202020u;
    b.color.unlit = true;
    f_post_t fp = { md_compose_create(fx.dev), md_post_create(fx.dev),
                    f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_STORAGE | MD_GPU_TEX_SAMPLED, W, H, "scene"),
                    f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_STORAGE | MD_GPU_TEX_SAMPLED, W, H, "frame") };
    ASSERT_TRUE(fp.cx && fp.pc);
    md_gpu_texture_t hist[3], shown = f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_STORAGE | MD_GPU_TEX_SAMPLED, W, H, "shown");
    for (int i = 0; i < 3; ++i) hist[i] = f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_STORAGE | MD_GPU_TEX_SAMPLED, W, H, "history");
    uint16_t* h_blur = malloc(P * 8);
    uint16_t* h_none = malloc(P * 8);
    uint16_t* s_img  = malloc(P * 8);

    const struct { float D, strength; } runs[] = { { 24.0f, 1.0f }, { 24.0f, 0.5f }, { 1.0f, 1.0f }, { 0.0f, 1.0f } };
    for (int run = 0; run < 4; ++run) {
        const float D = runs[run].D, k = runs[run].strength;
        md_render_camera_t ca = make_camera(&c), cb = ca;
        if (D > 0.0f) {                             /* (not -0 against 0, a camera that moved) */
            ca.view[12] = (float)(-0.5 * D * pw);   /* the rectangle 0.5 D left of the centre, then 0.5 D right of it */
            cb.view[12] = (float)( 0.5 * D * pw);
        }
        md_render_frame_t f = frame_of(W, H, ca, &b, 1);
        f.jitter = MD_RENDER_JITTER_GIVEN;          /* the second raster at another offset: a raster also when still */
        f.jitter_offset[0] = 0.25f; f.jitter_offset[1] = -0.25f;
        ASSERT_TRUE(f_frame(&fx, &fp, &f, NULL));
        md_post_resolve_t r = { .view = fx.view, .camera = ca, .frame = fp.frame, .history = hist[0], .feedback_min = 0.8f, .feedback_max = 0.95f,
                                .jitter = { 0.25f, -0.25f } };
        ASSERT_TRUE(md_post_resolve(fx.gfx, fp.pc, &r));
        const uint32_t raster0 = md_render_view_targets(fx.view).raster;
        f = frame_of(W, H, cb, &b, 1);
        f.jitter = MD_RENDER_JITTER_GIVEN;
        f.jitter_offset[0] = -0.25f; f.jitter_offset[1] = 0.25f;
        ASSERT_TRUE(f_frame(&fx, &fp, &f, NULL));
        const md_render_targets_t tb = md_render_view_targets(fx.view);
        EXPECT_NE(raster0, tb.raster);
        EXPECT_EQ(D > 0.0f, tb.moved);
        r.jitter[0] = -0.25f; r.jitter[1] = 0.25f;
        r.camera = cb;
        r.history_prev = hist[0];
        r.history = hist[1];
        r.motion_blur = k;
        r.shown = shown;
        r.seed = 7;
        ASSERT_TRUE(md_post_resolve(fx.gfx, fp.pc, &r));
        r.history = hist[2];
        r.motion_blur = 0.0f;
        r.shown = 0;
        ASSERT_TRUE(md_post_resolve(fx.gfx, fp.pc, &r));
        ASSERT_TRUE(f_read(&fx, hist[1], h_blur, P * 8) && f_read(&fx, hist[2], h_none, P * 8) && f_read(&fx, shown, s_img, P * 8));

        EXPECT_EQ(0, memcmp(h_blur, h_none, P * 8));           /* the history without the blur */
        const int cx0 = (int)(0.5 * W + 0.5 * D), cy0 = (int)(0.5 * H);    /* the rectangle's centre on the screen */
        int far_n = 0, far_off = 0, all_off = 0;
        for (uint32_t y = 0; y < H; ++y) for (uint32_t x = 0; x < W; ++x) {
            const size_t p = (size_t)y * W + x;
            const int same = memcmp(s_img + 4 * p, h_blur + 4 * p, 8) == 0;
            all_off += !same;
            const double dx = fabs(x + 0.5 - cx0), dy = fabs(y + 0.5 - cy0);
            if (dx > hw + D + 32.0 || dy > hh + 32.0) { far_n++; far_off += !same; }
        }
        /* across an edge, from the inside: where the image goes 10 and 90 % of the way to the background, the mean of 5
           lines about the middle */
        const float in = half_bits_to_float(h_blur[4 * ((size_t)cy0 * W + cx0) + 1]);
        const float bg = half_bits_to_float(h_blur[4 * ((size_t)cy0 * W + W - 1) + 1]);
        double w_shown[2], w_hist[2];
        for (int e = 0; e < 2; ++e) {          /* 0: the right edge, along the motion; 1: the top edge, across it */
            for (int img = 0; img < 2; ++img) {
                const uint16_t* im = img ? h_blur : s_img;
                double x10 = -1, x90 = -1;
                for (int t = 0; t < 60; ++t) {
                    double v = 0.0;
                    for (int l = -2; l <= 2; ++l) {
                        const int x = e ? cx0 + l : cx0 + t, y = e ? cy0 - t : cy0 + l;
                        if (x >= (int)W || y < 0) { v = 1.0; break; }
                        v += 0.2 * (half_bits_to_float(im[4 * ((size_t)y * W + x) + 1]) - in) / (bg - in);
                    }
                    if (x10 < 0 && v >= 0.1) x10 = t;
                    if (x90 < 0 && v >= 0.9) x90 = t;
                }
                (img ? w_hist : w_shown)[e] = x90 - x10;
            }
        }
        const double want = 0.6 * D * k + 0.6;
        printf("    moved %.0f px, strength %.1f: the image shown off the history at %d px, at %d of %d far from the motion; edge 10-90 %%: along the motion %.0f px (the history %.0f; the smear's %.1f), across it %.0f (%.0f)\n",
               D, k, all_off, far_off, far_n, w_shown[0], w_hist[0], want, w_shown[1], w_hist[1]);
        EXPECT_GT(far_n, 5000);
        EXPECT_EQ(0, far_off);
        if (D < 2.0f) {
            EXPECT_EQ(0, all_off);
        } else {
            EXPECT_LE(w_hist[0], 2.0);
            EXPECT_GT(w_shown[0], 0.8 * want - 2.0);
            EXPECT_LT(w_shown[0], 1.2 * want + 2.0);
            EXPECT_LE(w_shown[1], w_hist[1] + 1.0);
        }
    }

    for (int i = 0; i < 3; ++i) md_gpu_texture_destroy(hist[i]);
    md_gpu_texture_destroy(shown);
    md_gpu_texture_destroy(fp.scene); md_gpu_texture_destroy(fp.frame);
    md_post_destroy(fp.pc); md_compose_destroy(fp.cx);
    free(h_blur); free(h_none); free(s_img);
    f_close(&fx);
}

/* The sharpening, by its formula: each pixel (1 + w) of itself less w / 4 of its four neighbours (clamped at the
   borders), within the dither (a triangle of +-1/255) and the 8 bits; w 0 leaves the image as it is, to the bit; an
   image smaller than the output is not sharpened. */
UTEST(render, post_present_sharpens) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 64, H = 48, P = W * H;
    uint16_t* img = malloc(P * 8);
    float* val = malloc(P * 3 * sizeof(float));
    uint32_t seed = 99u;
    for (uint32_t p = 0; p < P; ++p) {
        for (int k = 0; k < 3; ++k) {
            seed = seed * 1664525u + 1013904223u;
            const float v = 0.2f + 0.6f * (float)(seed >> 8) / 16777216.0f;
            img[4 * p + k] = float_to_half(v);
            val[3 * p + k] = half_bits_to_float(img[4 * p + k]);
        }
        img[4 * p + 3] = float_to_half(1.0f);
    }
    md_gpu_texture_t image  = f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_SAMPLED, W, H, "image");
    md_gpu_texture_t small  = f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_SAMPLED, W / 2, H / 2, "small");
    md_gpu_texture_t target = f_tex(&fx, MD_GPU_FORMAT_RGBA8_UNORM, MD_GPU_TEX_STORAGE, W, H, "shown");
    ASSERT_TRUE(f_upload_tex(&fx, image, img, P * 8) && f_upload_tex(&fx, small, img, P * 2));
    md_post_ctx_t pc = md_post_create(fx.dev);
    ASSERT_TRUE(pc != NULL);
    uint32_t* plain = malloc(P * 4);
    uint32_t* sharp = malloc(P * 4);
    md_post_present_t pr = { .image = image, .target = target, .frame = 3 };
    ASSERT_TRUE(md_post_present(fx.gfx, pc, &pr) && f_read(&fx, target, plain, P * 4));
    const float w = 0.5f;
    pr.sharpen = w;
    ASSERT_TRUE(md_post_present(fx.gfx, pc, &pr) && f_read(&fx, target, sharp, P * 4));
    double worst = 0.0, worst_plain = 0.0;
    int changed = 0;
    for (uint32_t y = 0; y < H; ++y) for (uint32_t x = 0; x < W; ++x) {
        const uint32_t p = y * W + x;
        const uint32_t nb[4] = { y * W + (x ? x - 1 : 0), y * W + (x + 1 < W ? x + 1 : W - 1), (y ? y - 1 : 0) * W + x, (y + 1 < H ? y + 1 : H - 1) * W + x };
        for (int k = 0; k < 3; ++k) {
            double want = (1.0 + w) * val[3 * p + k];
            for (int i = 0; i < 4; ++i) want -= 0.25 * w * val[3 * nb[i] + k];
            want = want < 0.0 ? 0.0 : want > 1.0 ? 1.0 : want;
            const double got = ((sharp[p] >> (8 * k)) & 0xFFu) / 255.0, unsharp = ((plain[p] >> (8 * k)) & 0xFFu) / 255.0;
            worst = fmax(worst, fabs(got - want));
            worst_plain = fmax(worst_plain, fabs(unsharp - val[3 * p + k]));
            changed += ((sharp[p] >> (8 * k)) & 0xFFu) != ((plain[p] >> (8 * k)) & 0xFFu);
        }
    }
    printf("    w %.1f: %.4f off the formula at most (unsharpened: %.4f off the image), %d channels changed\n", w, worst, worst_plain, changed);
    EXPECT_LT(worst, 1.6 / 255.0);
    EXPECT_LT(worst_plain, 1.6 / 255.0);
    EXPECT_GT(changed, (int)P);
    /* w 0: as without; a smaller image: not sharpened */
    pr.sharpen = 0.0f;
    ASSERT_TRUE(md_post_present(fx.gfx, pc, &pr) && f_read(&fx, target, sharp, P * 4));
    EXPECT_EQ(0, memcmp(sharp, plain, P * 4));
    pr.image = small;
    ASSERT_TRUE(md_post_present(fx.gfx, pc, &pr) && f_read(&fx, target, plain, P * 4));
    pr.sharpen = w;
    ASSERT_TRUE(md_post_present(fx.gfx, pc, &pr) && f_read(&fx, target, sharp, P * 4));
    EXPECT_EQ(0, memcmp(sharp, plain, P * 4));
    md_gpu_texture_destroy(image); md_gpu_texture_destroy(small); md_gpu_texture_destroy(target);
    md_post_destroy(pc);
    free(img); free(val); free(plain); free(sharp);
    f_close(&fx);
}

/* md_post_present's marks at output pixel (px, py) (its centre) by their formula, from the masks m (RGBA8, mw x mh)
   over an image of grey c: the masks' set channels filtered bilinearly at 4 points 0.5 out diagonally (m) and, with
   an outline w wider than 1, the mean of those and of 4 points w - 0.5 out (the ring); the tints by m, the outline by
   the ring, the highlight's in its group's colour (its texel's tag, else the largest of the 3 x 3 about it, those in
   view first). The coordinates in float, as the shader's. */
static double ref_mask_set(const uint8_t* m, int mw, int mh, int x, int y, int ch) {
    x = x < 0 ? 0 : x >= mw ? mw - 1 : x;
    y = y < 0 ? 0 : y >= mh ? mh - 1 : y;
    return m[4 * ((size_t)y * mw + x) + ch] ? 1.0 : 0.0;
}
static void ref_marks_about(const uint8_t* m, int mw, int mh, float px, float py, float r, float tx, float ty, double o[4]) {
    for (int ch = 0; ch < 4; ++ch) o[ch] = 0.0;
    for (int i = 0; i < 4; ++i) {
        const float mx = (px + (i & 1 ? r : -r)) * tx, my = (py + (i & 2 ? r : -r)) * ty;
        const float bx = floorf(mx - 0.5f), by = floorf(my - 0.5f), fx = mx - 0.5f - bx, fy = my - 0.5f - by;
        const int x = (int)bx, y = (int)by;
        for (int ch = 0; ch < 4; ++ch) {
            const double t = ref_mask_set(m, mw, mh, x, y, ch) * (1 - fx) + ref_mask_set(m, mw, mh, x + 1, y, ch) * fx;
            const double u = ref_mask_set(m, mw, mh, x, y + 1, ch) * (1 - fx) + ref_mask_set(m, mw, mh, x + 1, y + 1, ch) * fx;
            o[ch] += 0.25 * (t * (1 - fy) + u * fy);
        }
    }
}
static const uint8_t* ref_texel(const uint8_t* m, int mw, int mh, int x, int y) {
    x = x < 0 ? 0 : x >= mw ? mw - 1 : x;
    y = y < 0 ? 0 : y >= mh ? mh - 1 : y;
    return m + 4 * ((size_t)y * mw + x);
}
static int ref_tag_of(const uint8_t* t) {
    if (t[2]) return (int)lround(t[2] / 255.0 * 15.0) - 8;
    if (t[3]) return (int)lround(t[3] / 255.0 * 15.0) - 8;
    return -1;
}
static void ref_present_marks(const uint8_t* m, int mw, int mh, int ow, int oh, const md_post_marks_t* mk, double c, int x, int y, double out[3]) {
    const float tx = (float)mw / (float)ow, ty = (float)mh / (float)oh, px = x + 0.5f, py = y + 0.5f;
    const float w = (float)(mk->outline_px ? mk->outline_px : 1u);
    double a[4], ring[4], b[4];
    ref_marks_about(m, mw, mh, px, py, 0.5f, tx, ty, a);
    if (w > 1.0f) {
        ref_marks_about(m, mw, mh, px, py, w - 0.5f, tx, ty, b);
        for (int ch = 0; ch < 4; ++ch) ring[ch] = 0.5 * (a[ch] + b[ch]);
    } else {
        for (int ch = 0; ch < 4; ++ch) ring[ch] = a[ch];
    }
    for (int k = 0; k < 3; ++k) out[k] = c;
    if (fmax(fmax(ring[1], ring[3]), fmax(a[1], a[3])) <= 0.0) return;
    const double vis[2] = { a[0], a[2] }, hidden[2] = { fmax(a[1] - a[0], 0.0), fmax(a[3] - a[2], 0.0) };
    double edge[2];
    for (int i = 0; i < 2; ++i) { const double e = 2.0 - 2.0 * fabs(2.0 * ring[2 * i + 1] - 1.0); edge[i] = e < 0 ? 0 : e > 1 ? 1 : e; }
    const float* v1 = mk->visible[1]; const float* h1 = mk->hidden[1]; const float* o1 = mk->outline[1];
    float gc[3];
    if (fmax(ring[3], a[3]) > 0.0) {
        const int qx = (int)floorf(px * tx), qy = (int)floorf(py * ty);
        int t = ref_tag_of(ref_texel(m, mw, mh, qx, qy));
        if (t < 0) {
            int best = -1;
            for (int i = 0; i < 9; ++i) {
                const uint8_t* q = ref_texel(m, mw, mh, qx + i % 3 - 1, qy + i / 3 - 1);
                const int s = ref_tag_of(q);
                if (s >= 0 && s + (q[2] ? 8 : 0) > best) best = s + (q[2] ? 8 : 0);
            }
            t = best >= 0 ? best % 8 : -1;
        }
        if (t > 0) { for (int k = 0; k < 3; ++k) gc[k] = mk->groups[t - 1][k]; v1 = h1 = o1 = gc; }
    }
    const double hl = mk->highlight < 0 ? 0 : mk->highlight > 1 ? 1 : mk->highlight;
    for (int k = 0; k < 3; ++k) {
        double v = out[k];
        v += (mk->visible[0][k] - v) * mk->visible[0][3] * vis[0];
        v += (mk->hidden[0][k]  - v) * mk->hidden[0][3]  * hidden[0];
        v += (mk->outline[0][k] - v) * mk->outline[0][3] * edge[0];
        v += (v1[k] - v) * mk->visible[1][3] * vis[1] * hl;
        v += (h1[k] - v) * mk->hidden[1][3]  * hidden[1] * hl;
        v += (o1[k] - v) * mk->outline[1][3] * edge[1] * hl;
        out[k] = v;
    }
}

/* The marks over an image: a selected sphere in front of a highlighted one
   of tag 3 (its group's colour): the selection's tint where it is, the
   highlight's in its group's colour where it shows, its fill where it is
   behind the selected sphere, the image (dithered) elsewhere. Every pixel by
   the formula (ref_present_marks), within the dither and the 8 bits, with
   outlines 1 and 3 pixels wide and onto an output 1.5 times the masks' size;
   without marks, the image. */
UTEST(render, post_present_marks) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 96, H = 64, P = W * H;
    cam_t c = { .ortho = true, .half_h = 4.0f, .aspect = (float)W / H, .n = 0.0f, .far_ = 100.0f };
    float pos[6] = { -1.0f, 0.0f, -10.0f,   1.0f, 0.0f, -20.0f };
    uint8_t marks[2] = { MD_RENDER_MARK_STATE0, MD_RENDER_MARK_STATE1 | MD_RENDER_MARK_TAG(3) };
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = 2; b.points.count = 2;
    b.points.position = f_buf(&fx, pos, sizeof(pos)); b.points.marks.data = f_buf(&fx, marks, sizeof(marks));
    b.style.spheres.radius_add = 1.6f;
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &b, 1);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));

    uint16_t* img = malloc(P * 8);
    for (uint32_t i = 0; i < P * 4; ++i) img[i] = float_to_half((i & 3) == 3 ? 1.0f : 0.5f);
    md_gpu_texture_t image  = f_tex(&fx, MD_GPU_FORMAT_RGBA16_FLOAT, MD_GPU_TEX_SAMPLED, W, H, "image");
    md_gpu_texture_t target = f_tex(&fx, MD_GPU_FORMAT_RGBA8_UNORM, MD_GPU_TEX_STORAGE, W, H, "shown");
    ASSERT_TRUE(f_upload_tex(&fx, image, img, P * 8));
    md_post_marks_t mk = {0};
    mk.visible[0][0] = 1.0f; mk.visible[0][3] = 0.5f;                       /* the selection: red, half */
    mk.visible[1][2] = 1.0f; mk.visible[1][3] = 0.5f;                       /* the highlight: blue, half (but its group's) */
    mk.hidden[1][1]  = 1.0f; mk.hidden[1][3]  = 1.0f;                       /* hidden: green, all of it (but its group's) */
    mk.groups[2][0] = 1.0f; mk.groups[2][1] = 1.0f;                         /* tag 3: yellow */
    mk.highlight = 1.0f;
    mk.outline_px = 1;
    md_post_ctx_t pc = md_post_create(fx.dev);
    ASSERT_TRUE(pc != NULL);
    md_post_present_t pr = { .image = image, .marks_view = fx.view, .marks = &mk, .target = target, .frame = 7 };
    ASSERT_TRUE(md_post_present(fx.gfx, pc, &pr));
    uint32_t* out = malloc(P * 4);
    ASSERT_TRUE(f_read(&fx, target, out, P * 4));
    /* at a world point: the pixel's channel k, 0..1 */
    #define PIX(wx, wy, k) (((out[(uint32_t)((0.5 - (wy) / (2.0 * c.half_h)) * H) * W + (uint32_t)(((wx) / (2.0 * c.half_h * c.aspect)) * W + 0.5 * W)] >> (8 * (k))) & 0xFFu) / 255.0)
    const struct { float x, y; float rgb[3]; const char* what; } at[] = {
        { -1.8f, 0.0f, { 0.75f, 0.25f, 0.25f }, "the selection" },
        {  1.8f, 0.0f, { 0.75f, 0.75f, 0.25f }, "the highlight in view (its group's)" },
        {  0.3f, 0.0f, { 1.00f, 1.00f, 0.00f }, "the highlight behind the selection (its fill, its group's)" },
        {  3.8f, 2.5f, { 0.50f, 0.50f, 0.50f }, "nothing" },
    };
    int bad = 0;
    for (size_t i = 0; i < sizeof(at) / sizeof(at[0]); ++i) {
        for (int k = 0; k < 3; ++k) {
            const double v = PIX(at[i].x, at[i].y, k);
            if (fabs(v - at[i].rgb[k]) > 2.5 / 255.0) { bad++; printf("    %s: channel %d %.3f against %.3f\n", at[i].what, k, v, at[i].rgb[k]); }
        }
    }
    #undef PIX
    EXPECT_EQ(0, bad);
    /* every pixel by the formula */
    mk.outline[0][0] = 1.0f; mk.outline[0][3] = 1.0f;                       /* outlined: red, and the highlight white */
    mk.outline[1][0] = mk.outline[1][1] = mk.outline[1][2] = 1.0f; mk.outline[1][3] = 0.75f;
    uint8_t* mask = malloc(P * 4);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).mask, mask, P * 4));
    const struct { uint32_t w, h, outline; } cfg[] = { { W, H, 1 }, { W, H, 3 }, { 3 * W / 2, 3 * H / 2, 3 } };
    for (int ci = 0; ci < 3; ++ci) {
        const uint32_t ow = cfg[ci].w, oh = cfg[ci].h;
        md_gpu_texture_t tg = f_tex(&fx, MD_GPU_FORMAT_RGBA8_UNORM, MD_GPU_TEX_STORAGE, ow, oh, "shown");
        uint32_t* o = malloc((size_t)ow * oh * 4);
        mk.outline_px = cfg[ci].outline;
        md_post_present_t pf = { .image = image, .marks_view = fx.view, .marks = &mk, .target = tg, .frame = 9 };
        ASSERT_TRUE(md_post_present(fx.gfx, pc, &pf) && f_read(&fx, tg, o, (size_t)ow * oh * 4));
        int off_f = 0, marked = 0;
        double worst = 0.0;
        for (uint32_t y = 0; y < oh; ++y) for (uint32_t x = 0; x < ow; ++x) {
            double want[3];
            ref_present_marks(mask, (int)W, (int)H, (int)ow, (int)oh, &mk, 0.5, (int)x, (int)y, want);
            marked += fabs(want[0] - 0.5) + fabs(want[1] - 0.5) + fabs(want[2] - 0.5) > 1.0 / 255.0;
            for (int k = 0; k < 3; ++k) {
                const double e = want[k] < 0 ? 0 : want[k] > 1 ? 1 : want[k];
                const double d = fabs((double)((o[(size_t)y * ow + x] >> (8 * k)) & 0xFFu) - 255.0 * e);
                if (d > worst) worst = d;
                off_f += d > 1.6;
            }
        }
        printf("    %u x %u, outline %u: %d of %u pixels marked, %d channels off the formula (%.2f steps at most)\n",
               ow, oh, cfg[ci].outline, marked, ow * oh, off_f, worst);
        EXPECT_GT(marked, (int)(ow * oh / 8));
        EXPECT_EQ(0, off_f);
        md_gpu_texture_destroy(tg);
        free(o);
    }
    free(mask);
    /* without marks: the image, dithered by at most a step */
    md_post_present_t pn = { .image = image, .target = target, .frame = 8 };
    ASSERT_TRUE(md_post_present(fx.gfx, pc, &pn));
    ASSERT_TRUE(f_read(&fx, target, out, P * 4));
    int off = 0;
    for (uint32_t p = 0; p < P; ++p) for (int k = 0; k < 3; ++k) off += abs((int)((out[p] >> (8 * k)) & 0xFFu) - 128) > 1;
    EXPECT_EQ(0, off);
    md_post_destroy(pc);
    md_gpu_texture_destroy(image); md_gpu_texture_destroy(target);
    free(img); free(out);
    f_close(&fx);
}

/* The overlay, in a view whose world units are its pixels (orthographic, half its height): a disc in pixels with an
   outline, a disc of world size over it (later is on top), three segments of which one behind a ball of the scene
   hidden by the depth, one beside it drawn over it (no depth) and one in front of it, a triangle half transparent;
   then a disc of world size under a perspective camera, its radius in pixels by its depth. */
UTEST(render, post_overlay) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 96, H = 64, P = W * H;
    cam_t c = { .ortho = true, .half_h = 0.5f * H, .aspect = (float)W / H, .n = 0.0f, .far_ = 100.0f };
    md_render_camera_t cam = make_camera(&c);
    float ball[3] = { 30.0f, 20.0f, -20.0f };
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = 1; b.points.count = 1;
    b.points.position = f_buf(&fx, ball, sizeof(ball)); b.style.spheres.radius_add = 6.0f;
    b.color.mode = MD_RENDER_COLOR_UNIFORM; b.color.uniform = 0xFFFFFFFFu;
    md_render_frame_t f = frame_of(W, H, cam, &b, 1);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));

    md_gpu_texture_t target = f_tex(&fx, MD_GPU_FORMAT_RGBA8_UNORM, MD_GPU_TEX_RENDER_TARGET | MD_GPU_TEX_STORAGE, W, H, "shown");
    uint32_t* img = malloc(P * 4);
    for (uint32_t i = 0; i < P; ++i) img[i] = 0xFF404040u;
    ASSERT_TRUE(target && f_upload_tex(&fx, target, img, P * 4));
    md_post_ctx_t pc = md_post_create(fx.dev);
    ASSERT_TRUE(pc != NULL);

    const uint32_t RED = 0xFF0000FFu, WHITE = 0xFFFFFFFFu, GREEN = 0xFF00FF00u, BLUE = 0xFFFF0000u;
    md_post_overlay_item_t it[7];
    memset(it, 0, sizeof(it));
    #define SET3(v, x, y, z) ((v)[0] = (x), (v)[1] = (y), (v)[2] = (z))
    it[0].kind = MD_POST_OVERLAY_DISC; it[0].flags = MD_POST_OVERLAY_PIXELS; SET3(it[0].p0, -24, 0, -10);
    it[0].size = 10; it[0].width = 3; it[0].color = RED; it[0].color2 = WHITE;
    it[1].kind = MD_POST_OVERLAY_DISC; SET3(it[1].p0, -14, 0, -10); it[1].size = 5; it[1].color = GREEN;
    for (int k = 0; k < 3; ++k) {
        md_post_overlay_item_t* s = &it[2 + k];
        s->kind = MD_POST_OVERLAY_SEGMENT; s->flags = MD_POST_OVERLAY_PIXELS | (k != 1 ? MD_POST_OVERLAY_DEPTH : 0u);
        const float y = 16.0f + 4.0f * (float)k, z = k == 2 ? -10.0f : -30.0f;
        SET3(s->p0, 0, y, z); SET3(s->p1, 40, y, z); s->size = 1.0f; s->color = BLUE;
    }
    it[5].kind = MD_POST_OVERLAY_TRIANGLE; SET3(it[5].p0, 10, -10, -10); SET3(it[5].p1, 40, -10, -10); SET3(it[5].p2, 10, -25, -10);
    it[5].color = 0x80FFFFFFu;
    md_post_overlay_t ov = { .target = target, .camera = cam, .items = it, .count = 6, .depth = md_render_view_targets(fx.view).depth };
    ASSERT_TRUE(md_post_overlay(fx.gfx, pc, &ov));
    uint32_t* out = malloc(P * 4);
    ASSERT_TRUE(f_read(&fx, target, out, P * 4));
    /* the pixel of world (x, y): (x + W/2, H/2 - y) */
    #define OPX(x, y) out[(uint32_t)(0.5f * H - (y)) * W + (uint32_t)((x) + 0.5f * W)]
    const struct { float x, y; uint32_t want; const char* what; } at[] = {
        { -24.5f,  -0.5f, RED,         "the disc's fill" },
        { -32.5f,  -0.5f, WHITE,       "its outline" },
        { -36.5f,  -0.5f, 0xFF404040u, "past it" },
        { -16.5f,  -0.5f, GREEN,       "the later disc over its outline" },
        { -10.5f,  -0.5f, GREEN,       "the later disc, of world size" },
        { -7.5f,   -0.5f, 0xFF404040u, "past it" },
        { 10.5f,   16.5f, BLUE,        "the segment behind, beside the ball" },
        { 30.5f,   16.5f, 0xFF404040u, "the segment behind, behind the ball: hidden" },
        { 30.5f,   20.5f, BLUE,        "the segment without depth, over the ball" },
        { 30.5f,   24.5f, BLUE,        "the segment in front of the ball" },
        { 43.5f,   20.5f, 0xFF404040u, "past a segment's round end" },
        { 10.5f,   18.5f, 0xFF404040u, "between the segments" },
    };
    int bad = 0;
    for (size_t i = 0; i < sizeof(at) / sizeof(at[0]); ++i) {
        const uint32_t v = OPX(at[i].x, at[i].y);
        for (int k = 0; k < 3; ++k) {
            const int d = (int)((v >> (8 * k)) & 0xFF) - (int)((at[i].want >> (8 * k)) & 0xFF);
            if (d < -2 || d > 2) { bad++; printf("    %s: %08x against %08x\n", at[i].what, v, at[i].want); break; }
        }
    }
    /* the triangle, half of white over the grey */
    const uint32_t tv = OPX(14.5f, -14.5f);
    for (int k = 0; k < 3; ++k) {
        const int ch = (int)((tv >> (8 * k)) & 0xFF), want = (int)(0.502f * 255.0f + 0.498f * 64.0f + 0.5f);
        if (ch < want - 2 || ch > want + 2) { bad++; printf("    the triangle: %08x\n", tv); break; }
    }
    /* a disc's edge is smooth: the pixels across the green disc's right edge (radius 5 about x = -14) fall from it */
    int ramp = 0;
    for (float x = -10.5f; x <= -7.5f; x += 1.0f) {
        const uint32_t g = (OPX(x, -0.5f) >> 8) & 0xFF;
        if (g > 0x40 + 2 && g < 0xFF - 2) ramp++;
    }
    EXPECT_GE(ramp, 1);
    EXPECT_EQ(0, bad);

    /* perspective: a disc of radius 2 at depth 16, tan(fovy / 2) 0.5: 2 * (H / 2) / (0.5 * 16) = 8 pixels */
    for (uint32_t i = 0; i < P; ++i) img[i] = 0xFF404040u;
    ASSERT_TRUE(f_upload_tex(&fx, target, img, P * 4));
    cam_t cp = { .tan_half = 0.5f, .aspect = (float)W / H, .n = 0.1f };
    md_post_overlay_item_t d = {0};
    d.kind = MD_POST_OVERLAY_DISC; SET3(d.p0, 0, 0, -16); d.size = 2.0f; d.color = RED;
    md_post_overlay_t ovp = { .target = target, .camera = make_camera(&cp), .items = &d, .count = 1 };
    ASSERT_TRUE(md_post_overlay(fx.gfx, pc, &ovp));
    ASSERT_TRUE(f_read(&fx, target, out, P * 4));
    const uint32_t in  = out[(H / 2) * W + W / 2 + 6];   /* 6.5 pixels from the centre */
    const uint32_t off = out[(H / 2) * W + W / 2 + 9];   /* 9.5 */
    EXPECT_EQ(RED, in | 0xFF000000u);
    EXPECT_EQ(0xFF404040u, off | 0xFF000000u);
    #undef OPX
    #undef SET3

    md_post_destroy(pc);
    md_gpu_texture_destroy(target);
    free(img); free(out);
    f_close(&fx);
}

/* A UI's draw lists (md_post_ui): over a cleared target, at a framebuffer scale of 2 with an origin; a red quad
   without a texture cut by its clip rectangle; a quad of a 2 x 2 texture sampled nearest, through a vertex offset;
   a half transparent white quad over the red; then the same into a BGRA8 target (a surface's) with 16-bit indices,
   over what is there, its bytes in that order. */
UTEST(render, post_ui) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 64, H = 48, P = W * H;
    md_post_ctx_t pc = md_post_create(fx.dev);
    ASSERT_TRUE(pc != NULL);
    md_gpu_texture_t target = f_tex(&fx, MD_GPU_FORMAT_RGBA8_UNORM, MD_GPU_TEX_RENDER_TARGET, W, H, "ui");
    md_gpu_texture_t checker = f_tex(&fx, MD_GPU_FORMAT_RGBA8_UNORM, MD_GPU_TEX_SAMPLED, 2, 2, "checker");
    const uint32_t RED = 0xFF0000FFu, GREEN = 0xFF00FF00u, BLUE = 0xFFFF0000u, GREY = 0xFF404040u;
    const uint32_t tex[4] = { GREEN, BLUE, BLUE, GREEN };
    ASSERT_TRUE(target && checker && f_upload_tex(&fx, checker, tex, sizeof(tex)));
    md_gpu_sampler_desc_t sd = {0};
    sd.min_filter = sd.mag_filter = MD_GPU_FILTER_NEAREST;
    md_gpu_sampler_t nearest = md_gpu_sampler(fx.dev, &sd);

    /* Positions in points: the origin (10, 5) at the target's corner, 2 pixels per point. Quads: red from (12, 7)
       to (22, 17), pixels 4 .. 24 by 4 .. 24, clipped at x = 20 (pixel 20); the checker from (24, 7) to (34, 17),
       pixels 28 .. 48 by 4 .. 24; white at half alpha over the red's lower half, (12, 12) to (22, 17). */
    #define QUAD(v, x0, y0, x1, y1, c) \
        (v)[0] = (md_post_ui_vertex_t){ { x0, y0 }, { 0, 0 }, c }; (v)[1] = (md_post_ui_vertex_t){ { x1, y0 }, { 1, 0 }, c }; \
        (v)[2] = (md_post_ui_vertex_t){ { x1, y1 }, { 1, 1 }, c }; (v)[3] = (md_post_ui_vertex_t){ { x0, y1 }, { 0, 1 }, c }
    md_post_ui_vertex_t v[12];
    QUAD(v + 0, 12, 7, 22, 17, RED);
    QUAD(v + 4, 24, 7, 34, 17, 0xFFFFFFFFu);
    QUAD(v + 8, 12, 12, 22, 17, 0x80FFFFFFu);
    const uint32_t idx[6] = { 0, 1, 2, 0, 2, 3 };
    md_post_ui_cmd_t cmd[3] = {0};
    for (int k = 0; k < 3; ++k) {
        cmd[k].clip[0] = 10; cmd[k].clip[1] = 5; cmd[k].clip[2] = 10 + W / 2; cmd[k].clip[3] = 5 + H / 2;
        cmd[k].index_count = 6; cmd[k].vertex_offset = 4u * k;
    }
    cmd[0].clip[2] = 20;
    cmd[1].texture = md_gpu_texture_sampled(checker);
    cmd[1].sampler = nearest;
    md_post_ui_list_t list = { .vertices = v, .vertex_count = 12, .indices = idx, .index_count = 6, .cmds = cmd, .cmd_count = 3 };
    md_post_ui_t ui = { .target = target, .clear = true, .clear_color = { 0.25098f, 0.25098f, 0.25098f, 1.0f },
                        .origin = { 10, 5 }, .scale = { 2, 2 }, .index_type = MD_GPU_INDEX_U32, .lists = &list, .list_count = 1 };
    ASSERT_TRUE(md_post_ui(fx.gfx, pc, &ui));
    uint32_t* out = malloc(P * 4);
    ASSERT_TRUE(f_read(&fx, target, out, P * 4));
    const uint32_t half = 0xFF8080FFu;    /* white at 0.502 over red: (255, 128, 128) */
    const struct { uint32_t x, y, want; const char* what; } at[] = {
        { 2, 2, GREY, "the clear" }, { 6, 6, RED, "the red quad" }, { 19, 6, RED, "the red quad, at its clip" },
        { 21, 6, GREY, "the red quad, clipped" }, { 30, 6, GREEN, "the checker's first texel" },
        { 45, 6, BLUE, "the checker's second texel" }, { 30, 21, BLUE, "the checker's third texel" },
        { 45, 21, GREEN, "the checker's fourth" }, { 6, 20, half, "white at half over red" }, { 50, 30, GREY, "past them" },
    };
    int bad = 0;
    for (size_t i = 0; i < sizeof(at) / sizeof(at[0]); ++i) {
        const uint32_t g = out[at[i].y * W + at[i].x];
        int worst = 0;
        for (int k = 0; k < 4; ++k) {
            const int d = abs((int)((g >> (8 * k)) & 0xFF) - (int)((at[i].want >> (8 * k)) & 0xFF));
            worst = d > worst ? d : worst;
        }
        if (worst > 2) { bad++; printf("    %s (%u, %u): %08x against %08x\n", at[i].what, at[i].x, at[i].y, g, at[i].want); }
    }
    EXPECT_EQ(0, bad);

    /* BGRA8, 16-bit indices, over what is there (a red clear by a first call without lists) */
    md_gpu_texture_t bgra = f_tex(&fx, MD_GPU_FORMAT_BGRA8_UNORM, MD_GPU_TEX_RENDER_TARGET, W, H, "ui.bgra");
    ASSERT_TRUE(bgra != NULL);
    md_post_ui_t clr = { .target = bgra, .clear = true, .clear_color = { 1, 0, 0, 1 } };
    ASSERT_TRUE(md_post_ui(fx.gfx, pc, &clr));
    const uint16_t idx16[6] = { 0, 1, 2, 0, 2, 3 };
    md_post_ui_vertex_t g[4];
    QUAD(g, 0, 0, 8, 8, GREEN);
    md_post_ui_cmd_t gc = { .clip = { 0, 0, (float)W, (float)H }, .index_count = 6 };
    md_post_ui_list_t gl = { .vertices = g, .vertex_count = 4, .indices = idx16, .index_count = 6, .cmds = &gc, .cmd_count = 1 };
    md_post_ui_t ui2 = { .target = bgra, .index_type = MD_GPU_INDEX_U16, .lists = &gl, .list_count = 1 };
    ASSERT_TRUE(md_post_ui(fx.gfx, pc, &ui2));
    ASSERT_TRUE(f_read(&fx, bgra, out, P * 4));
    EXPECT_EQ(0xFF00FF00u, out[4 * W + 4]);              /* green: B 0, G 255, R 0 */
    EXPECT_EQ(0xFFFF0000u, out[20 * W + 20]);            /* the red clear, its R in the third byte */

    /* premultiplied: green at half coverage (0, 128, 0, 128) over the red: (127, 128, 0) */
    QUAD(g, 10, 10, 18, 18, 0x80008000u);
    gc.flags = MD_POST_UI_PREMULTIPLIED;
    ASSERT_TRUE(md_post_ui(fx.gfx, pc, &ui2));
    ASSERT_TRUE(f_read(&fx, bgra, out, P * 4));
    const uint32_t pm = out[14 * W + 14];
    EXPECT_NEAR(127, (int)((pm >> 16) & 0xFF), 2);       /* R */
    EXPECT_NEAR(128, (int)((pm >> 8) & 0xFF), 2);        /* G */
    EXPECT_NEAR(0, (int)(pm & 0xFF), 2);                 /* B */
    #undef QUAD

    md_post_destroy(pc);
    md_gpu_texture_destroy(target); md_gpu_texture_destroy(checker); md_gpu_texture_destroy(bgra);
    free(out);
    f_close(&fx);
}

/* md_render.h's side of a displaced capsule, in double: pa, pb in view space,
   side (already in view space, divided by the scale) or NULL */
static void ref_capsule_side(const double pa[3], const double pb[3], const double* sv, bool ortho, double out[3]) {
    double z[3] = { pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2] }, l = sqrt(dot3(z, z));
    for (int k = 0; k < 3; ++k) z[k] /= l;
    double w[3] = { 0, 0, 1 };
    if (!ortho) for (int k = 0; k < 3; ++k) w[k] = -0.5 * (pa[k] + pb[k]);
    double u[3], vv[3];
    cross3(z, w, u);
    double lu = sqrt(dot3(u, u));
    for (int k = 0; k < 3; ++k) u[k] /= lu;
    if (!sv) { memcpy(out, u, sizeof(u)); return; }
    cross3(z, u, vv);
    double x = dot3(sv, u), y = dot3(sv, vv), m2 = x * x + y * y;
    double q[2] = { 0.02, 0.0 };
    if (m2 > 0) { q[0] += (x * x - y * y) / sqrt(m2); q[1] += 2 * x * y / sqrt(m2); }
    double ang = 0.5 * atan2(q[1], q[0]);         /* half the angle */
    for (int k = 0; k < 3; ++k) out[k] = cos(ang) * u[k] + sin(ang) * vv[k];
    if (dot3(out, sv) < 0) for (int k = 0; k < 3; ++k) out[k] = -out[k];
}

/* Displaced capsules (md_render.h: offset, side) against plain capsules
   moved by the reference's side: strong sides, weak ones, none, one with a
   part along the axis; offsets of either sign over the same capsules (a
   double bond), and without sides (facing the view); a second instance
   turned and scaled, its sides weighed alike */
UTEST(render, capsules_displaced_follow_their_sides) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 192, H = 144;
    cam_t c = { .tan_half = 0.4f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    enum { NC = 6 };
    const float pos[2 * NC][3] = {
        { -5.0f,  3.0f, -14.0f }, { -1.0f,  3.2f, -14.0f },
        {  0.5f,  3.0f, -13.0f }, {  4.5f,  1.5f, -16.0f },
        { -5.0f,  0.0f, -12.0f }, { -2.6f,  0.9f, -16.5f },
        {  0.0f,  0.0f, -14.0f }, {  3.6f,  0.4f, -14.0f },
        { -5.5f, -2.5f, -14.0f }, { -1.5f, -3.5f, -15.0f },
        {  1.0f, -2.0f, -14.0f }, {  4.4f, -3.4f, -15.0f },
    };
    const float side[NC][4] = {
        { 0.0f, 1.0f, 0.0f, 0 },          /* strong, across the view: holds */
        { 0.0f, 0.0f, 1.0f, 0 },          /* strong, along the view: holds, sticks one behind the other */
        { 0.0f, 0.004f, 0.01f, 0 },       /* weak: mostly the view's */
        { 0.0f, 0.0f, 0.0f, 0 },          /* none: the view's */
        { 0.6f, 0.4f, 0.7f, 0 },          /* with a part along the axis */
        { 0.05f, 0.05f, 0.05f, 0 },       /* middling */
    };
    const float R = 0.16f, OFF = 1.38f, OFF3 = 2.57f;
    float xf[32] = { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1 };
    {
        const double ang = 35 * 3.14159265358979 / 180, sc = 1.3, ctr[3] = { 0, 0, -14 }, mv[3] = { 0.3, -0.5, -7.0 };
        float m[9] = { (float)(sc * cos(ang)), 0, (float)(-sc * sin(ang)), 0, (float)sc, 0, (float)(sc * sin(ang)), 0, (float)(sc * cos(ang)) };
        for (int i = 0; i < 9; ++i) xf[16 + 4 * (i / 3) + i % 3] = m[i];
        for (int i = 0; i < 3; ++i) xf[28 + i] = (float)(ctr[i] + mv[i] - (m[i] * ctr[0] + m[3 + i] * ctr[1] + m[6 + i] * ctr[2]));
    }
    /* a fourth: pulled in by miters and a trim (the partners of delocalized bonds) */
    float side4[NC][4];
    const float miter[NC][2] = { { 0.577f, 0.577f }, { 0.0f, 1.2f }, { 0.4f, 0.0f }, { 0.7f, 0.3f }, { 2.0f, 2.5f }, { 0.0f, 0.0f } };
    for (int k = 0; k < NC; ++k) {
        memcpy(side4[k], side[k], sizeof(side4[k]));
        const uint32_t w = (uint32_t)float_to_half(miter[k][0]) | ((uint32_t)float_to_half(miter[k][1]) << 16);
        memcpy(&side4[k][3], &w, 4);
    }
    const float OFF4 = 3.0f, TRIM = 0.08f;
    md_render_batch_t b[4];
    memset(b, 0, sizeof(b));
    b[0].key = 51; b[0].kind = MD_RENDER_CAPSULES; b[0].count = NC; b[0].points.count = 2 * NC;
    b[0].points.position = f_buf(&fx, pos, sizeof(pos));
    b[0].style.capsules.radius = R;
    b[0].style.capsules.offset = OFF;
    b[0].style.capsules.side   = f_buf(&fx, side, sizeof(side));
    b[0].transform = xf; b[0].transform_count = 2;
    b[1] = b[0]; b[1].key = 52; b[1].style.capsules.offset = -OFF;
    b[2] = b[0]; b[2].key = 53; b[2].style.capsules.offset = OFF3; b[2].style.capsules.side = 0;
    b[3] = b[0]; b[3].key = 54; b[3].style.capsules.offset = -OFF4; b[3].style.capsules.side = f_buf(&fx, side4, sizeof(side4));
    b[3].style.capsules.trim = TRIM;
    md_render_frame_t f = frame_of(W, H, cam, b, 4);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));

    double ca[4 * 2 * NC][3], cb[4 * 2 * NC][3], cr[4 * 2 * NC];
    uint32_t ckey[4 * 2 * NC], clin[4 * 2 * NC];
    int n = 0;
    for (int bi = 0; bi < 4; ++bi) {
        for (int in = 0; in < 2; ++in) {
            const float* m = xf + 16 * in;
            const double sc = sqrt((double)m[0] * m[0] + (double)m[1] * m[1] + (double)m[2] * m[2]);
            for (int k = 0; k < NC; ++k) {
                double p[2][3], sv[3];
                for (int e = 0; e < 2; ++e) for (int i = 0; i < 3; ++i) {
                    const float* q = pos[2 * k + e];
                    p[e][i] = (double)m[i] * q[0] + (double)m[4 + i] * q[1] + (double)m[8 + i] * q[2] + m[12 + i];
                }
                for (int i = 0; i < 3; ++i) sv[i] = ((double)m[i] * side[k][0] + (double)m[4 + i] * side[k][1] + (double)m[8 + i] * side[k][2]) / sc;
                double d[3];
                ref_capsule_side(p[0], p[1], bi != 2 ? sv : NULL, false, d);
                const double o = (bi == 0 ? OFF : bi == 1 ? -OFF : bi == 2 ? OFF3 : -OFF4) * R * sc;
                for (int i = 0; i < 3; ++i) { ca[n][i] = p[0][i] + d[i] * o; cb[n][i] = p[1][i] + d[i] * o; }
                if (bi == 3) {          /* pulled in: by the miters times |o|, and the trim, to a fifth at least */
                    double ax[3] = { cb[n][0] - ca[n][0], cb[n][1] - ca[n][1], cb[n][2] - ca[n][2] }, len = sqrt(dot3(ax, ax));
                    double ia = fabs(o) * miter[k][0] + TRIM * len, ib = fabs(o) * miter[k][1] + TRIM * len;
                    if (ia + ib > 0.8 * len) { const double q = 0.8 * len / (ia + ib); ia *= q; ib *= q; }
                    for (int i = 0; i < 3; ++i) { ca[n][i] += ax[i] / len * ia; cb[n][i] -= ax[i] / len * ib; }
                }
                cr[n] = R * sc; ckey[n] = 51u + (uint32_t)bi; clin[n] = (uint32_t)(in * NC + k);
                n++;
            }
        }
    }
    md_render_targets_t tg = md_render_view_targets(fx.view);
    uint32_t* id = malloc(W * H * 8);
    float*    dp = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, tg.id, id, W * H * 8) && f_read(&fx, tg.depth, dp, W * H * 4));
    int bad = 0, covered = 0, judged = 0;
    double worst = 0;
    for (uint32_t y = 0; y < H; ++y) {
        for (uint32_t x = 0; x < W; ++x) {
            const uint32_t i = y * W + x;
            ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
            const double far_[3] = { r.d[0] * 100, r.d[1] * 100, r.d[2] * 100 };
            bool hit_in = false, hit_out = false;
            for (int k = 0; k < n; ++k) {
                const double d = seg_seg_dist(r.o, far_, ca[k], cb[k]);
                const double px = -0.5 * (ca[k][2] + cb[k][2]) * 2.0 * c.tan_half / H;
                hit_in  |= d < cr[k] - 0.6 * px;
                hit_out |= d < cr[k] + 0.6 * px;
            }
            if (id[2 * i + 1] == 0) {
                if (hit_in) { bad++; if (bad < 8) printf("    pixel (%u, %u): empty, a capsule there\n", x, y); }
                continue;
            }
            covered++;
            if (!hit_out) { bad++; if (bad < 8) printf("    pixel (%u, %u): covered, no capsule near\n", x, y); continue; }
            const double zv = -c.n / dp[i], tp = zv / r.d[2];
            const double P[3] = { r.o[0] + r.d[0] * tp, r.o[1] + r.d[1] * tp, r.o[2] + r.d[2] * tp };
            const double pxw = -P[2] * 2.0 * c.tan_half / H;
            int who = -1;
            double best = 1e30, second = 1e30;
            for (int k = 0; k < n; ++k) {
                const double sd = pt_seg_dist(P, ca[k], cb[k]) - cr[k];
                if (sd < best) { second = best; best = sd; who = k; } else if (sd < second) second = sd;
            }
            worst = fmax(worst, fabs(best) / pxw);
            if (fabs(best) > 0.05 * pxw) { bad++; if (bad < 8) printf("    pixel (%u, %u): %.3f px off the capsules\n", x, y, best / pxw); continue; }
            if (second - best > pxw) {
                judged++;
                const uint32_t slot = (id[2 * i + 1] >> 20) - 1u;
                if (id[2 * i] != clin[who] || slot != ckey[who] - 51u) {
                    bad++;
                    if (bad < 8) printf("    pixel (%u, %u): batch %u element %u, expected %u %u\n", x, y, slot, id[2 * i], ckey[who] - 51u, clin[who]);
                }
            }
        }
    }
    printf("    %d pixels covered, %d of one capsule clearly; the farthest %.4f px from the capsules\n", covered, judged, worst);
    EXPECT_EQ(0, bad);
    EXPECT_GT(covered, 2000);
    EXPECT_GT(judged, covered / 2);

    /* the strong side across the view holds: the two sticks of the first, one above the other */
    EXPECT_NEAR(ca[0][1] - pos[0][1], OFF * R, 0.005 * OFF * R);      /* the view's 1/50 turns it a little */
    EXPECT_NEAR(ca[2 * NC][1] - pos[0][1], -OFF * R, 0.005 * OFF * R);
    /* a pick on the middle of the upper stick of the first: that batch and element */
    {
        double q[3];
        for (int i = 0; i < 3; ++i) q[i] = 0.5 * (ca[0][i] + cb[0][i]);
        const uint32_t qx = (uint32_t)((q[0] / -q[2] / (c.tan_half * c.aspect) * 0.5 + 0.5) * W);
        const uint32_t qy = (uint32_t)((0.5 - q[1] / -q[2] / c.tan_half * 0.5) * H);
        md_render_pick_t pk;
        ASSERT_TRUE(f_pick(&fx, qx, qy, &pk));
        EXPECT_EQ(51u, (unsigned)pk.key);
        EXPECT_EQ(0u, pk.element);
    }
    free(id); free(dp);
    f_close(&fx);
}

/* A circle of md_render.h (POLYGONS with an inset), in double: its frame,
   its radii, its corners' angles */
typedef struct {
    double c[3], n[3], t[3], b[3], R, r, ang[8];
    int    nc, dashes;
    uint32_t key, linear;
} circ_ref_t;

static bool circ_ref_build(circ_ref_t* o, const double (*q)[3], int n, double inset, double r, int dashes) {
    memset(o, 0, sizeof(*o));
    o->nc = n; o->r = r; o->dashes = dashes;
    for (int k = 0; k < n; ++k) for (int i = 0; i < 3; ++i) o->c[i] += q[k][i] / n;
    double nv[3] = { 0, 0, 0 };
    for (int k = 0; k < n; ++k) {
        double a[3], b[3], x[3];
        for (int i = 0; i < 3; ++i) { a[i] = q[k][i] - o->c[i]; b[i] = q[(k + 1) % n][i] - o->c[i]; }
        cross3(a, b, x);
        for (int i = 0; i < 3; ++i) nv[i] += x[i];
    }
    double nl = sqrt(dot3(nv, nv));
    for (int i = 0; i < 3; ++i) o->n[i] = nv[i] / nl;
    double p[8][3];
    for (int k = 0; k < n; ++k) {
        double d[3] = { q[k][0] - o->c[0], q[k][1] - o->c[1], q[k][2] - o->c[2] }, h = dot3(d, o->n);
        for (int i = 0; i < 3; ++i) p[k][i] = d[i] - o->n[i] * h;
    }
    double ap = 1e30;
    for (int k = 0; k < n; ++k) {
        double d[3] = { p[(k + 1) % n][0] - p[k][0], p[(k + 1) % n][1] - p[k][1], p[(k + 1) % n][2] - p[k][2] }, x[3];
        cross3(p[k], d, x);
        ap = fmin(ap, fabs(dot3(x, o->n)) / sqrt(dot3(d, d)));
    }
    o->R = ap - inset;
    double l0 = sqrt(dot3(p[0], p[0]));
    for (int i = 0; i < 3; ++i) o->t[i] = p[0][i] / l0;
    cross3(o->n, o->t, o->b);
    for (int k = 1; k < n; ++k) { double a = atan2(dot3(p[k], o->b), dot3(p[k], o->t)); o->ang[k] = a < 0 ? a + 2 * 3.14159265358979 : a; }
    return o->R > 2 * r;
}

/* the edge k and u along it of angle a */
static void circ_ref_segment(const circ_ref_t* o, double a, int* k, double* u) {
    *k = 0;
    for (int i = 1; i < o->nc; ++i) if (o->ang[i] <= a) *k = i;
    double a0 = o->ang[*k], a1 = *k + 1 < o->nc ? o->ang[*k + 1] : 2 * 3.14159265358979;
    *u = (a - a0) / (a1 - a0);
}

/* within a dash at angle a (by a margin of `ma` radians: > 0 shrinks the dashes, < 0 grows them) */
static bool circ_ref_in_dash(const circ_ref_t* o, double a, double ma) {
    if (!o->dashes) return true;
    for (int k = 0; k < o->nc; ++k) {
        double a0 = o->ang[k], a1 = k + 1 < o->nc ? o->ang[k + 1] : 2 * 3.14159265358979, m = o->dashes;
        for (int j = 0; j < o->dashes; ++j) {
            double s0 = a0 + (a1 - a0) * (j + 0.25) / m, s1 = a0 + (a1 - a0) * (j + 0.75) / m;
            if (a >= s0 + ma && a <= s1 - ma) return true;
        }
    }
    return false;
}

/* the least distance from the ray (from its origin on) to the circle's centre line, over its points in dashes */
static double circ_ref_ray_dist(const circ_ref_t* o, ray_t r, double ma) {
    double best = 1e30, dc;
    sphere_t(r, o->c, 0, &dc);
    if (dc > o->R + 2.0 * o->r + 0.5) return best;          /* nowhere near */
    for (int s = 0; s < 1440; ++s) {
        double a = (s + 0.5) * 2 * 3.14159265358979 / 1440;
        if (!circ_ref_in_dash(o, a, ma)) continue;
        double pt[3];
        for (int i = 0; i < 3; ++i) pt[i] = o->c[i] + o->R * (cos(a) * o->t[i] + sin(a) * o->b[i]);
        double d;
        sphere_t(r, pt, 0, &d);
        double oc[3] = { pt[0] - r.o[0], pt[1] - r.o[1], pt[2] - r.o[2] };
        if (dot3(oc, r.d) < 0) d = sqrt(dot3(oc, oc));
        best = fmin(best, d);
    }
    return best;
}

/* signed distance of x to the circle's tube, and x's angle */
static double circ_ref_sdf(const circ_ref_t* o, const double x[3], double* ang) {
    double d[3] = { x[0] - o->c[0], x[1] - o->c[1], x[2] - o->c[2] };
    double lx = dot3(d, o->t), ly = dot3(d, o->b), lz = dot3(d, o->n);
    double a = atan2(ly, lx);
    *ang = a < 0 ? a + 2 * 3.14159265358979 : a;
    double rho = sqrt(lx * lx + ly * ly) - o->R;
    return sqrt(rho * rho + lz * lz) - o->r;
}

/* POLYGONS with an inset: the circles inside them (md_gl's aromatic rings)
   against tori in double: solid hexagons at several tilts, nearly edge on
   too, and dashed pentagons (the gaps on the corners); every pixel empty or
   covered as the reference says, on the tube (or on a dash's flat end),
   the ids where one is clearly nearest; a solid circle's colour by the
   corners either side (sharpness 1: the nearer one's); a pick */
UTEST(render, polygons_circles_match_their_tori) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 200, H = 150;
    cam_t c = { .tan_half = 0.35f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    enum { N6 = 4, N5 = 3 };
    double q6[N6][6][3], q5[N5][5][3];
    const double c6[N6][3] = { { -2.6, 1.3, -12 }, { 0.2, 1.4, -12.5 }, { 2.9, 1.2, -11.5 }, { -1.0, -1.2, -12 } };
    const double t6[N6] = { 0, 55, 84, 30 }, s6[N6] = { 0, 20, -10, 100 };
    const double c5[N5][3] = { { 1.8, -1.4, -11.5 }, { -3.2, -1.6, -13 }, { 3.6, -2.2, -13 } };
    const double t5[N5] = { 10, 60, 40 }, s5[N5] = { 0, -40, 70 };
    for (int k = 0; k < N6; ++k) poly_corners(q6[k], 6, c6[k], 1.39, t6[k], s6[k], k == 3, k == 1 ? 0.12 : 0.0);
    for (int k = 0; k < N5; ++k) poly_corners(q5[k], 5, c5[k], 1.18, t5[k], s5[k], false, 0.0);
    float pos6[N6 * 6][3], pos5[N5 * 5][3];
    for (int k = 0; k < N6; ++k) for (int j = 0; j < 6; ++j) for (int i = 0; i < 3; ++i) pos6[6 * k + j][i] = (float)q6[k][j][i];
    for (int k = 0; k < N5; ++k) for (int j = 0; j < 5; ++j) for (int i = 0; i < 3; ++i) pos5[5 * k + j][i] = (float)q5[k][j][i];
    uint32_t col6[N6 * 6];
    const uint32_t pal[6] = { 0xFF0000FFu, 0xFF00FF00u, 0xFFFF0000u, 0xFF00FFFFu, 0xFFFF00FFu, 0xFFFFFF00u };
    for (int i = 0; i < N6 * 6; ++i) col6[i] = pal[i % 6];
    const float R = 0.07f, INS = 0.38f;
    md_render_batch_t b[2];
    memset(b, 0, sizeof(b));
    b[0].key = 61; b[0].kind = MD_RENDER_POLYGONS; b[0].count = N6; b[0].points.count = N6 * 6;
    b[0].points.position = f_buf(&fx, pos6, sizeof(pos6));
    b[0].points.color.data    = f_buf(&fx, col6, sizeof(col6));
    b[0].color.mode = MD_RENDER_COLOR_POINTS; b[0].color.sharpness = 1.0f;
    b[0].style.polygons.corners = 6; b[0].style.polygons.radius = R; b[0].style.polygons.inset = INS;
    b[1].key = 62; b[1].kind = MD_RENDER_POLYGONS; b[1].count = N5; b[1].points.count = N5 * 5;
    b[1].points.position = f_buf(&fx, pos5, sizeof(pos5));
    b[1].style.polygons.corners = 5; b[1].style.polygons.radius = R; b[1].style.polygons.inset = INS; b[1].style.polygons.dashes = 2;
    md_render_frame_t f = frame_of(W, H, cam, b, 2);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));

    circ_ref_t ref[N6 + N5];
    int nref = 0;
    for (int k = 0; k < N6; ++k) { ASSERT_TRUE(circ_ref_build(&ref[nref], (const double (*)[3])q6[k], 6, INS, R, 0)); ref[nref].key = 61; ref[nref].linear = (uint32_t)k; nref++; }
    for (int k = 0; k < N5; ++k) { ASSERT_TRUE(circ_ref_build(&ref[nref], (const double (*)[3])q5[k], 5, INS, R, 2)); ref[nref].key = 62; ref[nref].linear = (uint32_t)k; nref++; }

    md_render_targets_t tg = md_render_view_targets(fx.view);
    uint32_t* id  = malloc(W * H * 8);
    float*    dp  = malloc(W * H * 4);
    uint32_t* col = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, tg.id, id, W * H * 8) && f_read(&fx, tg.depth, dp, W * H * 4) && f_read(&fx, tg.color, col, W * H * 4));
    int bad = 0, covered = 0, judged = 0, ends = 0, coloured = 0, gaps_seen = 0;
    double worst = 0;
    for (uint32_t y = 0; y < H; ++y) {
        for (uint32_t x = 0; x < W; ++x) {
            const uint32_t i = y * W + x;
            ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
            bool hit_in = false, hit_out = false;
            for (int k = 0; k < nref; ++k) {
                const double px = 12.0 * 2.0 * c.tan_half / H;
                const double grow = (ref[k].r + px) / (ref[k].R - ref[k].r);   /* past a dash's end: its tube, a pixel */
                hit_in  |= circ_ref_ray_dist(&ref[k], r, ref[k].dashes ? 1.5 * grow : 0.0) < ref[k].r - 0.6 * px;
                hit_out |= circ_ref_ray_dist(&ref[k], r, ref[k].dashes ? -grow : 0.0) < ref[k].r + 0.6 * px;
            }
            if (id[2 * i + 1] == 0) {
                if (hit_in) { bad++; if (bad < 8) printf("    pixel (%u, %u): empty, a circle there\n", x, y); }
                continue;
            }
            covered++;
            if (!hit_out) { bad++; if (bad < 8) printf("    pixel (%u, %u): covered, no circle near\n", x, y); continue; }
            const double zv = -c.n / dp[i], tp = zv / r.d[2];
            const double P[3] = { r.o[0] + r.d[0] * tp, r.o[1] + r.d[1] * tp, r.o[2] + r.d[2] * tp };
            const double pxw = -P[2] * 2.0 * c.tan_half / H;
            int who = -1;
            double best = 1e30, second = 1e30, ang = 0;
            for (int k = 0; k < nref; ++k) {
                double a, sd = circ_ref_sdf(&ref[k], P, &a);
                if (ref[k].dashes && !circ_ref_in_dash(&ref[k], a, -0.02)) sd = fabs(sd) + 1.0;     /* in a gap: not this one */
                if (fabs(sd) < fabs(best)) { second = best; best = sd; who = k; ang = a; } else if (fabs(sd) < fabs(second)) second = sd;
            }
            bool on_end = false;
            if (who >= 0 && ref[who].dashes && best < -0.05 * pxw) {
                /* inside the tube: on a dash's flat end, at the end's angle */
                on_end = !circ_ref_in_dash(&ref[who], ang, 0.02) && circ_ref_in_dash(&ref[who], ang, -0.02);
                ends += on_end;
            }
            worst = fmax(worst, on_end ? 0.0 : fabs(best) / pxw);
            if (!on_end && fabs(best) > 0.05 * pxw) { bad++; if (bad < 8) printf("    pixel (%u, %u): %.3f px off the circles\n", x, y, best / pxw); continue; }
            if (fabs(second) - fabs(best) > pxw) {
                judged++;
                const uint32_t slot = (id[2 * i + 1] >> 20) - 1u;
                if (id[2 * i] != ref[who].linear || slot != ref[who].key - 61u) {
                    bad++;
                    if (bad < 8) printf("    pixel (%u, %u): batch %u element %u, expected %u %u\n", x, y, slot, id[2 * i], ref[who].key - 61u, ref[who].linear);
                    continue;
                }
                if (!ref[who].dashes) {
                    int k; double u;
                    circ_ref_segment(&ref[who], ang, &k, &u);
                    if (fabs(u - 0.5) > 0.06) {
                        const int kk = u < 0.5 ? k : (k + 1) % ref[who].nc;
                        coloured++;
                        if (!near_rgba(col[i] | 0xFF000000u, pal[kk])) { bad++; if (bad < 8) printf("    pixel (%u, %u): colour %08x, expected %08x\n", x, y, col[i], pal[kk]); }
                    }
                }
            }
        }
    }
    /* the gaps: along a dashed circle's centre line, a gap's middle is empty */
    {
        const circ_ref_t* d = &ref[N6];
        for (int k = 0; k < d->nc; ++k) {
            const double a = d->ang[k] + (k ? 0.0 : 0.0);        /* a corner: a gap's middle */
            double pt[3];
            for (int i = 0; i < 3; ++i) pt[i] = d->c[i] + d->R * (cos(a) * d->t[i] + sin(a) * d->b[i]);
            const uint32_t qx = (uint32_t)((pt[0] / -pt[2] / (c.tan_half * c.aspect) * 0.5 + 0.5) * W);
            const uint32_t qy = (uint32_t)((0.5 - pt[1] / -pt[2] / c.tan_half * 0.5) * H);
            gaps_seen += id[2 * (qy * W + qx) + 1] == 0;
        }
    }
    printf("    %d pixels covered, %d of one circle clearly (%d on dashes' ends, %d coloured); the farthest %.4f px off; %d of 5 gaps empty\n",
           covered, judged, ends, coloured, worst, gaps_seen);
    EXPECT_EQ(0, bad);
    EXPECT_GT(covered, 800);
    EXPECT_GT(judged, covered / 2);
    EXPECT_GT(coloured, 300);
    if (getenv("MD_RENDER_DUMP")) {
        FILE* fp = fopen(getenv("MD_RENDER_DUMP"), "wb");
        if (fp) {
            fprintf(fp, "P6\n%u %u\n255\n", W, H);
            for (uint32_t i = 0; i < W * H; ++i) { uint8_t px3[3] = { (uint8_t)col[i], (uint8_t)(col[i] >> 8), (uint8_t)(col[i] >> 16) }; fwrite(px3, 1, 3, fp); }
            fclose(fp);
        }
    }
    EXPECT_EQ(5, gaps_seen);
    /* a pick on the first circle, at its first corner's angle, past the gap: that circle */
    {
        const circ_ref_t* d = &ref[0];
        const double a = 0.5 * d->ang[1];
        double pt[3];
        for (int i = 0; i < 3; ++i) pt[i] = d->c[i] + d->R * (cos(a) * d->t[i] + sin(a) * d->b[i]) + d->n[i] * 0.5 * d->r;
        const uint32_t qx = (uint32_t)((pt[0] / -pt[2] / (c.tan_half * c.aspect) * 0.5 + 0.5) * W);
        const uint32_t qy = (uint32_t)((0.5 - pt[1] / -pt[2] / c.tan_half * 0.5) * H);
        md_render_pick_t pk;
        ASSERT_TRUE(f_pick(&fx, qx, qy, &pk));
        EXPECT_EQ(61u, (unsigned)pk.key);
        EXPECT_EQ(0u, pk.element);
    }
    free(id); free(dp); free(col);
    f_close(&fx);
}

UTEST(render, index_visibility_instances) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 64, H = 64;
    cam_t c = { .ortho = true, .half_h = 4.0f, .aspect = 1.0f, .n = 0.0f, .far_ = 100.0f };
    md_render_camera_t cam = make_camera(&c);
    /* 4 points on a row; draw points 3 and 1 through an index; hide point 1 */
    float pos[12] = { -3, 0, -10,  -1, 0, -10,  1, 0, -10,  3, 0, -10 };
    uint32_t index[2] = { 3, 1 };
    uint32_t visible = ~(1u << 1);
    md_render_batch_t b = {0};
    b.key = 11; b.kind = MD_RENDER_SPHERES; b.count = 2; b.points.count = 4;
    b.points.position   = f_buf(&fx, pos, sizeof(pos));
    b.points.visible[1].data = f_buf(&fx, &visible, 4);
    b.index = f_buf(&fx, index, sizeof(index));
    b.style.spheres.radius_add = 0.8f;
    /* Two instances: as is, and moved down by 2 */
    float xf[32] = { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1,   1,0,0,0, 0,1,0,0, 0,0,1,0, 0,-2,0,1 };
    b.transform = xf;
    b.transform_count = 2;
    md_render_frame_t f = frame_of(W, H, cam, &b, 1);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));

    /* world (x, y) -> pixel */
    #define PX(wx) ((uint32_t)(((wx) / 4.0 * 0.5 + 0.5) * W))
    #define PY(wy) ((uint32_t)((0.5 - (wy) / 4.0 * 0.5) * H))
    md_render_pick_t pk;
    ASSERT_TRUE(f_pick(&fx, PX(3.0), PY(0.0), &pk));
    EXPECT_EQ(11u, (unsigned)pk.key);
    EXPECT_EQ(0u, pk.element);          /* element 0 is point 3 */
    EXPECT_EQ(3u, pk.attr);
    EXPECT_EQ(0u, pk.instance);
    ASSERT_TRUE(f_pick(&fx, PX(3.0), PY(-2.0), &pk));
    EXPECT_EQ(11u, (unsigned)pk.key);
    EXPECT_EQ(1u, pk.instance);
    EXPECT_NEAR(4.0 * (1.0 - 2.0 * (PY(-2.0) + 0.5) / H), pk.position[1], 1e-4);   /* the pixel centre's ray */
    ASSERT_TRUE(f_pick(&fx, PX(-1.0), PY(0.0), &pk));   /* hidden */
    EXPECT_EQ(0u, (unsigned)pk.key);
    ASSERT_TRUE(f_pick(&fx, PX(1.0), PY(0.0), &pk));    /* not indexed */
    EXPECT_EQ(0u, (unsigned)pk.key);
    #undef PX
    #undef PY
    f_close(&fx);
}

UTEST(render, lazy_tiers) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 32, H = 32;
    cam_t c = { .tan_half = 0.5f, .aspect = 1.0f, .n = 0.1f };
    float pos[3] = { 0, 0, -5 };
    uint32_t sel = 1;
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = 1; b.points.count = 1;
    b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.points.marks.data = f_marks(&fx, &sel, NULL, 32);
    b.style.spheres.radius_add = 1.0f;
    b.color.mode = MD_RENDER_COLOR_UNIFORM;
    b.color.uniform = 0xFFFFFFFFu;
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &b, 1);
    f.jitter = MD_RENDER_JITTER_STATIC;
    f.samples = 4;

    md_render_status_t st;
    const md_render_work_t ALL = MD_RENDER_WORK_RASTER | MD_RENDER_WORK_RESOLVE | MD_RENDER_WORK_MASK;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(ALL, st.work);
    EXPECT_EQ(0u, st.sample);
    EXPECT_EQ(0.0f, st.jitter[0]);
    /* Still: the jitter sequence runs to `samples`, then nothing is drawn */
    for (uint32_t k = 1; k < 4; ++k) {
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
        EXPECT_EQ(ALL, st.work);
        EXPECT_EQ(k, st.sample);
        EXPECT_TRUE(st.jitter[0] != 0.0f || st.jitter[1] != 0.0f);
    }
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(0u, st.work);
    EXPECT_EQ(3u, st.sample);

    /* State: masks only, the sequence carries on */
    f.content[MD_RENDER_CONTENT_STATE]++;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(MD_RENDER_WORK_MASK, st.work);
    EXPECT_EQ(3u, st.sample);

    /* Appearance, through the frame (a colour field): resolve, sample 0 */
    b.color.uniform = 0xFF0000FFu;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(MD_RENDER_WORK_RESOLVE | MD_RENDER_WORK_MASK, st.work);
    EXPECT_EQ(0u, st.sample);
    /* ...and the next draw continues the sequence with a raster */
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(ALL, st.work);
    EXPECT_EQ(1u, st.sample);

    /* Appearance, through the counter */
    f.content[MD_RENDER_CONTENT_APPEARANCE]++;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(MD_RENDER_WORK_RESOLVE | MD_RENDER_WORK_MASK, st.work);

    /* Geometry, through the frame (a style) and through the counter */
    for (uint32_t k = 0; k < 8; ++k) ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(0u, st.work);
    b.style.spheres.radius_add = 1.1f;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(ALL, st.work);
    EXPECT_EQ(0u, st.sample);
    for (uint32_t k = 0; k < 8; ++k) ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    f.content[MD_RENDER_CONTENT_GEOMETRY]++;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(ALL, st.work);

    /* Camera */
    for (uint32_t k = 0; k < 8; ++k) ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    f.camera.view[14] = -0.5f;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(ALL, st.work);

    /* Invalid frames change nothing */
    md_render_batch_t bad = b;
    bad.key = 0;
    f.batches = &bad;
    EXPECT_FALSE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    f_close(&fx);
}

/* The same tiers for a batch drawn as instances (periodic images,
   assemblies): an unchanged frame draws nothing, a change of state or
   appearance no raster; their transforms and their count are geometry. (Every
   draw of an instanced batch was a raster: the view keeps a batch's
   transforms apart from it, and the comparison read their count off the
   pointer it no longer had.) */
UTEST(render, lazy_tiers_with_instances) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 32, H = 32;
    cam_t c = { .tan_half = 0.5f, .aspect = 1.0f, .n = 0.1f };
    float pos[3] = { 0, 0, -5 };
    uint32_t sel = 1;
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = 1; b.points.count = 1;
    b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.points.marks.data = f_marks(&fx, &sel, NULL, 32);
    b.style.spheres.radius_add = 0.5f;
    b.color.mode = MD_RENDER_COLOR_UNIFORM;
    b.color.uniform = 0xFFFFFFFFu;
    float xf[32] = { 1,0,0,0, 0,1,0,0, 0,0,1,0, -1,0,0,1,   1,0,0,0, 0,1,0,0, 0,0,1,0, 1,0,0,1 };
    b.transform = xf;
    b.transform_count = 2;
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &b, 1);

    md_render_status_t st;
    const md_render_work_t ALL = MD_RENDER_WORK_RASTER | MD_RENDER_WORK_RESOLVE | MD_RENDER_WORK_MASK;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(ALL, st.work);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(0u, st.work);                                          /* unchanged */
    f.content[MD_RENDER_CONTENT_STATE]++;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(MD_RENDER_WORK_MASK, st.work);
    f.content[MD_RENDER_CONTENT_APPEARANCE]++;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(MD_RENDER_WORK_RESOLVE | MD_RENDER_WORK_MASK, st.work);
    b.color.uniform = 0xFF0000FFu;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(MD_RENDER_WORK_RESOLVE | MD_RENDER_WORK_MASK, st.work);

    /* A transform moved: a raster; then nothing again */
    xf[28] = 1.5f;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(ALL, st.work);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(0u, st.work);
    /* One instance fewer, and one more */
    b.transform_count = 1;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(ALL, st.work);
    b.transform_count = 2;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(ALL, st.work);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(0u, st.work);
    f_close(&fx);
}

/* Batches given the same transforms share one copy of them (md_render keeps, compares and uploads it once): each is
   drawn with them, and a change of the array, or a batch's own copy of it changed, is a raster */
UTEST(render, shared_transforms) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 64, H = 16;
    cam_t c = { .ortho = true, .half_h = 1.0f, .aspect = 4.0f, .n = 0.0f, .far_ = 100.0f };
    float p0[3] = { -3, 0, -10 }, p1[3] = { 1, 0, -10 };
    md_render_batch_t b[2] = {{0}};
    b[0].key = 1; b[0].kind = MD_RENDER_SPHERES; b[0].count = 1; b[0].points.count = 1;
    b[0].points.position = f_buf(&fx, p0, sizeof(p0));
    b[0].style.spheres.radius_add = 0.5f;
    b[0].color.mode = MD_RENDER_COLOR_UNIFORM;
    b[0].color.uniform = 0xFF0000FFu;
    b[1] = b[0];
    b[1].key = 2;
    b[1].points.position = f_buf(&fx, p1, sizeof(p1));
    b[1].color.uniform = 0xFF00FF00u;
    float xf[32] = { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1,   1,0,0,0, 0,1,0,0, 0,0,1,0, 2,0,0,1 };
    b[0].transform = b[1].transform = xf;
    b[0].transform_count = b[1].transform_count = 2;
    md_render_frame_t f = frame_of(W, H, make_camera(&c), b, 2);
    const md_render_work_t ALL = MD_RENDER_WORK_RASTER | MD_RENDER_WORK_RESOLVE | MD_RENDER_WORK_MASK;
    md_render_status_t st;
    uint32_t* col = malloc(W * H * 4);
    #define AT(wx) col[(H / 2) * W + (uint32_t)(((wx) / 4.0 * 0.5 + 0.5) * W)]
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(ALL, st.work);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4));
    EXPECT_TRUE(near_rgba(0xFF0000FFu, AT(-3.0)));
    EXPECT_TRUE(near_rgba(0xFF0000FFu, AT(-1.0)));
    EXPECT_TRUE(near_rgba(0xFF00FF00u, AT(1.0)));
    EXPECT_TRUE(near_rgba(0xFF00FF00u, AT(3.0)));
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(0u, st.work);

    /* The shared array changed: a raster, both batches' second instance moved off screen */
    xf[29] = 5.0f;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(ALL, st.work);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4));
    EXPECT_TRUE(near_rgba(0xFF0000FFu, AT(-3.0)));
    EXPECT_FALSE(near_rgba(0xFF0000FFu, AT(-1.0)));
    EXPECT_TRUE(near_rgba(0xFF00FF00u, AT(1.0)));
    EXPECT_FALSE(near_rgba(0xFF00FF00u, AT(3.0)));

    /* The second batch given its own copy, the same: unchanged; its copy changed: a raster, of it alone */
    float own[32];
    memcpy(own, xf, sizeof(own));
    b[1].transform = own;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(0u, st.work);
    own[29] = 0.0f;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(ALL, st.work);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4));
    EXPECT_FALSE(near_rgba(0xFF0000FFu, AT(-1.0)));
    EXPECT_TRUE(near_rgba(0xFF00FF00u, AT(3.0)));
    #undef AT
    free(col);
    f_close(&fx);
}

/* Instances' transforms on the device (transform_gpu): drawn as the same transforms given on the host; rewritten in
   place, drawn again on a geometry bump; and composed with copies */
UTEST(render, device_transforms) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 64, H = 16;
    cam_t c = { .ortho = true, .half_h = 1.0f, .aspect = 4.0f, .n = 0.0f, .far_ = 100.0f };
    float p0[3] = { -3, 0, -10 };
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = 1; b.points.count = 1;
    b.points.position = f_buf(&fx, p0, sizeof(p0));
    b.style.spheres.radius_add = 0.5f;
    b.color.mode = MD_RENDER_COLOR_UNIFORM;
    b.color.uniform = 0xFF0000FFu;
    float xf[32] = { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1,   1,0,0,0, 0,1,0,0, 0,0,1,0, 4,0,0,1 };
    const md_gpu_addr_t dxf = f_buf(&fx, xf, sizeof(xf));
    ASSERT_TRUE(dxf != 0);
    b.transform_gpu = dxf;
    b.transform_count = 2;
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &b, 1);
    const md_render_work_t ALL = MD_RENDER_WORK_RASTER | MD_RENDER_WORK_RESOLVE | MD_RENDER_WORK_MASK;
    md_render_status_t st;
    uint32_t* col = malloc(W * H * 4);
    #define AT(wx) col[(H / 2) * W + (uint32_t)(((wx) / 4.0 * 0.5 + 0.5) * W)]
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(ALL, st.work);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4));
    EXPECT_TRUE(near_rgba(0xFF0000FFu, AT(-3.0)));
    EXPECT_TRUE(near_rgba(0xFF0000FFu, AT(1.0)));
    EXPECT_FALSE(near_rgba(0xFF0000FFu, AT(-1.0)));
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(0u, st.work);

    /* rewritten in place: the second instance to -1; drawn again on the bump */
    xf[28] = 2.0f;
    md_gpu_upload(fx.gfx, dxf, xf, sizeof(xf));
    f.content[MD_RENDER_CONTENT_GEOMETRY]++;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(ALL, st.work);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4));
    EXPECT_TRUE(near_rgba(0xFF0000FFu, AT(-1.0)));
    EXPECT_FALSE(near_rgba(0xFF0000FFu, AT(1.0)));

    /* copies: the pair again 3 to the right (instances at 0 and 2; -3 and -1 empty) */
    float cp[32] = { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1,   1,0,0,0, 0,1,0,0, 0,0,1,0, 3,0,0,1 };
    b.copy = cp;
    b.copy_count = 2;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(ALL, st.work);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4));
    EXPECT_TRUE(near_rgba(0xFF0000FFu, AT(-3.0)));
    EXPECT_TRUE(near_rgba(0xFF0000FFu, AT(-1.0)));
    EXPECT_TRUE(near_rgba(0xFF0000FFu, AT(0.0)));
    EXPECT_TRUE(near_rgba(0xFF0000FFu, AT(2.0)));
    EXPECT_FALSE(near_rgba(0xFF0000FFu, AT(3.5)));
    #undef AT
    free(col);
    f_close(&fx);
}

/* Points shared by instances that each read attributes of their own (attr_offset): two spheres, drawn twice, the
   second time with the colours, visibility and marks of attributes 2 and 3 */
UTEST(render, attr_offset_per_instance) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 64, H = 16;
    cam_t c = { .ortho = true, .half_h = 1.0f, .aspect = 4.0f, .n = 0.0f, .far_ = 100.0f };
    float pos[6] = { -3, 0, -10,  -1, 0, -10 };
    uint32_t colors[4] = { 0xFF0000FFu, 0xFF00FF00u, 0xFFFF0000u, 0xFF808080u };
    uint32_t offs[2] = { 0, 2 };
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = 2; b.points.count = 2;
    b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.points.attr_count = 4;
    b.points.color.data = f_buf(&fx, colors, sizeof(colors));
    b.style.spheres.radius_add = 0.5f;
    float xf[32] = { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1,   1,0,0,0, 0,1,0,0, 0,0,1,0, 4,0,0,1 };
    b.transform = xf;
    b.transform_count = 2;
    md_gpu_addr_t off_buf = f_buf(&fx, offs, sizeof(offs));
    b.attr_offset = off_buf;
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &b, 1);
    uint32_t* col = malloc(W * H * 4);
    #define AT(wx) col[(H / 2) * W + (uint32_t)(((wx) / 4.0 * 0.5 + 0.5) * W)]
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4));
    EXPECT_TRUE(near_rgba(colors[0], AT(-3.0)));
    EXPECT_TRUE(near_rgba(colors[1], AT(-1.0)));
    EXPECT_TRUE(near_rgba(colors[2], AT(1.0)));
    EXPECT_TRUE(near_rgba(colors[3], AT(3.0)));

    /* Attribute 3 hidden: the second instance's second sphere alone gone; attribute 2 marked: the second instance's
       first sphere alone in the mask */
    uint32_t vis = 0x7u, sel = 0x4u;
    b.points.visible[0].data = f_buf(&fx, &vis, sizeof(vis));
    b.points.marks.data = f_marks(&fx, &sel, NULL, 32);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4));
    EXPECT_TRUE(near_rgba(colors[1], AT(-1.0)));
    EXPECT_TRUE(near_rgba(colors[2], AT(1.0)));
    EXPECT_FALSE(near_rgba(colors[3], AT(3.0)));
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).mask, col, W * H * 4));
    EXPECT_EQ(0u, AT(-3.0) & 0xFFu);
    EXPECT_EQ(0u, AT(-1.0) & 0xFFu);
    EXPECT_NE(0u, AT(1.0) & 0xFFu);

    /* Attributes 0 and 1 hidden (the first instance's, all of it): the second instance drawn whole (its clusters'
       visibility its own attributes', not the first's) */
    b.points.marks.data = 0;
    vis = 0xCu;
    b.points.visible[0].data = f_buf(&fx, &vis, sizeof(vis));
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4));
    EXPECT_FALSE(near_rgba(colors[0], AT(-3.0)));
    EXPECT_FALSE(near_rgba(colors[1], AT(-1.0)));
    EXPECT_TRUE(near_rgba(colors[2], AT(1.0)));
    EXPECT_TRUE(near_rgba(colors[3], AT(3.0)));

    /* Without the offsets: both instances read attributes 0 and 1 */
    b.attr_offset = 0;
    b.points.visible[0].data = 0;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4));
    EXPECT_TRUE(near_rgba(colors[0], AT(1.0)));
    EXPECT_TRUE(near_rgba(colors[1], AT(3.0)));
    #undef AT
    free(col);
    f_close(&fx);
}

/* Arrays in pages (md_render_paged_t), as a VM's, by a pager (md_render_pager_t): a 64 x 64 grid of spheres and each
   row a spline (a kind the resolve evaluates apart, by its kind word, which says whether there are pages), two
   instances (attr_offset), 8192 attributes in pages of 32; visible[0] with pages all shown and all hidden (a slot
   each, shared) and mixed ones, visible[1] mostly shown, the marks mostly none with mixed pages of states and tags.
   The ids, the mask and the colour as of the arrays flat, to the bit; then again after a write that changes three
   pages of visible[0] (a mixed page's bits, a constant page mixed, a mixed page constant), of which it writes two, and a
   fourth made a copy of another (onto its slot, unwritten). Pages of the same contents share a slot: the slots are
   the distinct pages, the second instance's marks (a copy of the first's) none of their own. The spheres coloured by
   points and the splines by a palette, colours and palette indices in pages as well (the second instance's again the
   first's, as molecules of a type coloured by element). */
static uint32_t xs32(uint32_t* s) { *s ^= *s << 13; *s ^= *s >> 17; *s ^= *s << 5; return *s; }
/* The slots an array in pages needs: its constants', and one for each distinct page of no constant */
static uint32_t distinct_pages(const uint8_t* d, uint32_t pages, uint32_t pb, const uint8_t* consts, uint32_t nc) {
    uint32_t n = nc;
    for (uint32_t q = 0; q < pages; ++q) {
        bool c = false;
        for (uint32_t k = 0; k < nc && !c; ++k) { uint32_t i = 0; while (i < pb && d[q * pb + i] == consts[k]) ++i; c = i == pb; }
        bool seen = false;
        for (uint32_t r = 0; r < q && !seen && !c; ++r) seen = memcmp(d + q * pb, d + r * pb, pb) == 0;
        n += !c && !seen;
    }
    return n;
}

#define N 4096
#define A (2 * N)

UTEST(render, attr_pages_as_flat) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 512, H = 256, SH = 5, PG = 1u << SH, NP = A / PG;
    cam_t c = { .ortho = true, .half_h = 8.0f, .aspect = 2.0f, .n = 0.0f, .far_ = 100.0f };
    float* pos = malloc((size_t)N * 12);
    for (uint32_t i = 0; i < N; ++i) {
        pos[3 * i + 0] = -16.0f + 0.125f + 0.25f * (float)(i % 64);
        pos[3 * i + 1] = -8.0f + 0.125f + 0.25f * (float)(i / 64);
        pos[3 * i + 2] = -10.0f - 0.01f * (float)(i % 7);
    }
    /* the flat arrays */
    uint32_t v0[A / 32], v1[A / 32];
    uint8_t* mk = calloc(A, 1);
    uint32_t rs = 12345u;
    for (uint32_t p = 0; p < NP; ++p) {
        const uint32_t kind = p % 5;            /* visible0: 0, 1 all shown; 2 all hidden; 3, 4 mixed */
        v0[p] = kind < 2 ? 0xFFFFFFFFu : kind == 2 ? 0u : xs32(&rs);
        v1[p] = (p % 7 == 3) ? xs32(&rs) | xs32(&rs) : 0xFFFFFFFFu;
        if (p % 6 == 1) for (uint32_t k = 0; k < PG; ++k) {
            const uint32_t r = xs32(&rs);
            mk[p * PG + k] = (uint8_t)((r & 3u) | (((r >> 2) % 8u) << 2));
        }
    }
    memcpy(mk + N, mk, N);                      /* the second instance's marks the first's: their pages shared */
    /* colours (the spheres) and palette indices (the splines) as by element: of a few values, the second instance's
       the first's */
    uint32_t* cl = malloc((size_t)A * 4);
    uint16_t* pi = malloc((size_t)A * 2);
    const uint32_t pal[6] = { 0xFF3060C0u, 0xFF20C040u, 0xFFC04020u, 0xFF808080u, 0xFFC0C020u, 0xFF8020C0u };
    for (uint32_t i = 0; i < N; ++i) {
        const uint32_t e = (i * 7u + i / 13u) % 6u;
        cl[i] = cl[N + i] = pal[e];
        pi[i] = pi[N + i] = (uint16_t)((e + 2u) % 6u);
    }
    uint32_t offs[2] = { 0, N };
    float xf[32] = { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1,   1,0,0,0, 0,1,0,0, 0,0,1,0, 16,0,0,1 };
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = N; b.points.count = N;
    b.points.position = f_buf(&fx, pos, (size_t)N * 12);
    b.points.attr_count = A;
    b.style.spheres.radius_add = 0.11f;
    b.color.mode = MD_RENDER_COLOR_POINTS; b.color.desaturate_unmarked = 0.5f;
    b.transform = xf; b.transform_count = 2;
    b.attr_offset = f_buf(&fx, offs, sizeof(offs));
    b.attr_first = 0; b.attr_span = N;          /* each instance's attributes: the state lists by the marks' pages */
    /* each row a spline over the same points, behind the spheres' centres */
    uint32_t* sidx = malloc((size_t)N * 4);
    float* saxis = calloc((size_t)N * 4, 4);
    for (uint32_t i = 0; i < N; ++i) {
        sidx[i] = i | (i % 64 == 0 ? MD_RENDER_SPLINE_FIRST : 0u) | (i % 64 == 63 ? MD_RENDER_SPLINE_LAST : 0u);
        saxis[4 * i + 1] = 1.0f;
    }
    md_render_batch_t bb[2];
    bb[0] = b;
    bb[1] = b;
    bb[1].key = 2; bb[1].kind = MD_RENDER_SPLINES;
    bb[1].index = f_buf(&fx, sidx, (size_t)N * 4);
    memset(&bb[1].style, 0, sizeof(bb[1].style));
    bb[1].style.splines.axis = f_buf(&fx, saxis, (size_t)N * 16);
    bb[1].style.splines.radius = 0.05f;
    bb[1].color.mode = MD_RENDER_COLOR_PALETTE;
    bb[1].color.palette = f_buf(&fx, pal, sizeof(pal));
    bb[1].color.palette_count = 6;
    md_render_frame_t f = frame_of(W, H, make_camera(&c), bb, 2);
    md_render_pager_t* pg[5];
    for (int k = 0; k < 5; ++k) pg[k] = md_render_pager_create(NULL);
    const uint8_t none = 0, sets[2] = { 0x00, 0xFF };
    uint32_t* id[2], *mask[2], *col[2];
    for (int step = 0; step < 3; ++step) {
        if (step == 2) {                        /* the marks of two pages of the first instance changed, written alone */
            memset(mk + 1 * PG, 0, PG);         /* (page 1 marked, page 2 none: swapped) */
            for (uint32_t k = 0; k < PG; ++k) mk[2 * PG + k] = (uint8_t)(1u | ((k % 8u) << 2));
        } else if (step) {                      /* three pages of visible[0] changed */
            v0[3] ^= 0x00F0F000u;               /* mixed, its bits */
            v0[5] = 0x0000FFFFu;                /* all shown, now mixed */
            v0[8] = 0u;                         /* mixed, now all hidden */
            v0[9] = v0[4];                      /* mixed, now as another: onto its slot, unwritten */
        }
        md_render_paged_t P[5];
        ASSERT_TRUE(md_render_pager_write(pg[0], fx.gfx, v0, sizeof(v0), 1, SH, sets, 2, &P[0]));
        ASSERT_TRUE(md_render_pager_write(pg[1], fx.gfx, v1, sizeof(v1), 1, SH, sets, 2, &P[1]));
        if (step == 2) {
            const uint32_t pages[2] = { 1, 2 };
            ASSERT_TRUE(md_render_pager_write_pages(pg[2], fx.gfx, pages, 2, mk + PG, &P[2]));
        } else {
            ASSERT_TRUE(md_render_pager_write(pg[2], fx.gfx, mk, A, 8, SH, &none, 1, &P[2]));
        }
        ASSERT_TRUE(md_render_pager_write(pg[3], fx.gfx, cl, (uint64_t)A * 4, 32, SH, NULL, 0, &P[3]));
        ASSERT_TRUE(md_render_pager_write(pg[4], fx.gfx, pi, (uint64_t)A * 2, 16, SH, NULL, 0, &P[4]));
        md_render_pager_stats_t st[5];
        for (int k = 0; k < 5; ++k) st[k] = md_render_pager_stats(pg[k]);
        printf("    step %d: %u pages; slots (written): visible0 %u (%u), visible1 %u (%u), marks %u (%u), colours %u (%u), palette indices %u (%u)\n",
               step, NP, st[0].slots, st[0].written, st[1].slots, st[1].written, st[2].slots, st[2].written, st[3].slots, st[3].written,
               st[4].slots, st[4].written);
        EXPECT_EQ(distinct_pages((const uint8_t*)v0, NP, PG / 8, sets, 2), st[0].slots);
        EXPECT_EQ(distinct_pages((const uint8_t*)v1, NP, PG / 8, sets, 2), st[1].slots);
        EXPECT_EQ(distinct_pages(mk, NP, PG, &none, 1), st[2].slots);
        EXPECT_EQ(distinct_pages((const uint8_t*)cl, NP, PG * 4, NULL, 0), st[3].slots);
        EXPECT_EQ(distinct_pages((const uint8_t*)pi, NP, PG * 2, NULL, 0), st[4].slots);
        EXPECT_LE(st[3].slots, NP / 2);         /* the second instance's none of their own */
        EXPECT_LE(st[4].slots, NP / 2);
        if (step == 0) { EXPECT_LT(st[0].slots, NP); EXPECT_LT(st[2].slots, NP / 4); }
        else if (step == 1) { EXPECT_EQ(2u, st[0].written); EXPECT_EQ(0u, st[1].written); EXPECT_EQ(0u, st[2].written); }
        else           { EXPECT_EQ(1u, st[2].written); }    /* page 2's alone (page 1 now the constant's) */
        const md_gpu_addr_t V0 = f_buf(&fx, v0, sizeof(v0)), V1 = f_buf(&fx, v1, sizeof(v1)), MK = f_buf(&fx, mk, A);
        const md_gpu_addr_t CL = f_buf(&fx, cl, (size_t)A * 4), PI = f_buf(&fx, pi, (size_t)A * 2);
        for (int paged = 0; paged < 2; ++paged) {
            for (int q = 0; q < 2; ++q) {
                md_render_batch_t* bq = &bb[q];
                bq->points.visible[0] = paged ? P[0] : (md_render_paged_t){ .data = V0 };
                bq->points.visible[1] = paged ? P[1] : (md_render_paged_t){ .data = V1 };
                bq->points.marks      = paged ? P[2] : (md_render_paged_t){ .data = MK };
                bq->points.color         = q == 0 ? (paged ? P[3] : (md_render_paged_t){ .data = CL }) : (md_render_paged_t){0};
                bq->points.palette_index = q == 1 ? (paged ? P[4] : (md_render_paged_t){ .data = PI }) : (md_render_paged_t){0};
            }
            for (int k = 0; k < MD_RENDER_CONTENT_COUNT; ++k) f.content[k]++;
            ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
            id[paged] = malloc((size_t)W * H * 8); mask[paged] = malloc((size_t)W * H * 4); col[paged] = malloc((size_t)W * H * 4);
            ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).id, id[paged], (size_t)W * H * 8));
            ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).mask, mask[paged], (size_t)W * H * 4));
            ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col[paged], (size_t)W * H * 4));
        }
        size_t di = 0, dm = 0, dc = 0, drawn = 0, masked = 0;
        for (size_t i = 0; i < (size_t)W * H; ++i) {
            di += id[0][2 * i] != id[1][2 * i] || id[0][2 * i + 1] != id[1][2 * i + 1];
            dm += mask[0][i] != mask[1][i];
            dc += col[0][i] != col[1][i];
            drawn  += id[0][2 * i] != 0xFFFFFFFFu && id[0][2 * i] != 0u;
            masked += mask[0][i] != 0u;
        }
        printf("    step %d: %zu px drawn, %zu masked; differing: ids %zu, mask %zu, colour %zu\n", step, drawn, masked, di, dm, dc);
        EXPECT_GT(drawn, (size_t)1000);
        EXPECT_GT(masked, (size_t)100);
        EXPECT_EQ((size_t)0, di);
        EXPECT_EQ((size_t)0, dm);
        EXPECT_EQ((size_t)0, dc);
        for (int k = 0; k < 2; ++k) { free(id[k]); free(mask[k]); free(col[k]); }
        md_gpu_free(fx.gfx, V0); md_gpu_free(fx.gfx, V1); md_gpu_free(fx.gfx, MK); md_gpu_free(fx.gfx, CL); md_gpu_free(fx.gfx, PI);
    }
    {   /* all pages on one constant: said, so the caller may pass none */
        md_render_paged_t P;
        EXPECT_EQ(UINT32_MAX, md_render_pager_stats(pg[2]).all_const);
        memset(mk, 0, A);
        ASSERT_TRUE(md_render_pager_write(pg[2], fx.gfx, mk, A, 8, SH, &none, 1, &P));
        EXPECT_EQ(0u, md_render_pager_stats(pg[2]).all_const);
        EXPECT_EQ(1u, md_render_pager_stats(pg[2]).slots);
        memset(v1, 0xFF, sizeof(v1));
        ASSERT_TRUE(md_render_pager_write(pg[1], fx.gfx, v1, sizeof(v1), 1, SH, sets, 2, &P));
        EXPECT_EQ(1u, md_render_pager_stats(pg[1]).all_const);
    }
    for (int k = 0; k < 5; ++k) md_render_pager_destroy(pg[k], fx.gfx);
    free(pos); free(mk); free(cl); free(pi); free(sidx); free(saxis);
    f_close(&fx);
}

#undef N
#undef A

/* Instances over coordinate sets of their own (coord_set): two spheres, two instances without transforms, the second
   reading its positions from a second set (and its attributes past the first's); each set's own bounds: with set 0
   out of view, the second instance still drawn (by set 0's bounds it would be culled) */
UTEST(render, coord_sets_per_instance) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 64, H = 16;
    cam_t c = { .ortho = true, .half_h = 1.0f, .aspect = 4.0f, .n = 0.0f, .far_ = 100.0f };
    float pos0[6] = { -3, 0, -10,  -1, 0, -10 };
    float pos1[6] = {  1, 0, -10,   3, 0, -10 };
    float away[6] = { -30, 0, -10,  -28, 0, -10 };
    uint32_t colors[4] = { 0xFF0000FFu, 0xFF00FF00u, 0xFFFF0000u, 0xFF808080u };
    uint32_t offs[2] = { 0, 2 };
    uint32_t sets[2] = { 0, 1 };
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = 2; b.points.count = 2;
    md_gpu_addr_t base[2] = { f_buf(&fx, pos0, sizeof(pos0)), f_buf(&fx, pos1, sizeof(pos1)) };
    b.points.position = base[0];
    b.points.attr_count = 4;
    b.points.color.data = f_buf(&fx, colors, sizeof(colors));
    b.style.spheres.radius_add = 0.5f;
    float xf[32] = { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1,   1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1 };
    b.transform = xf;
    b.transform_count = 2;
    b.attr_offset = f_buf(&fx, offs, sizeof(offs));
    b.coord_set = sets;
    b.coord_set_base = base;
    b.coord_set_count = 2;
    b.coord_set_bytes = sizeof(pos0);
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &b, 1);
    uint32_t* col = malloc(W * H * 4);
    #define AT(wx) col[(H / 2) * W + (uint32_t)(((wx) / 4.0 * 0.5 + 0.5) * W)]
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4));
    EXPECT_TRUE(near_rgba(colors[0], AT(-3.0)));
    EXPECT_TRUE(near_rgba(colors[1], AT(-1.0)));
    EXPECT_TRUE(near_rgba(colors[2], AT(1.0)));
    EXPECT_TRUE(near_rgba(colors[3], AT(3.0)));

    /* Set 0 out of view: the first instance gone, the second as it was */
    base[0] = f_buf(&fx, away, sizeof(away));
    b.points.position = base[0];
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4));
    EXPECT_FALSE(near_rgba(colors[0], AT(-3.0)));
    EXPECT_FALSE(near_rgba(colors[1], AT(-1.0)));
    EXPECT_TRUE(near_rgba(colors[2], AT(1.0)));
    EXPECT_TRUE(near_rgba(colors[3], AT(3.0)));

    /* Without the sets: both instances read set 0 (out of view): nothing */
    b.coord_set_count = 0;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4));
    EXPECT_FALSE(near_rgba(colors[2], AT(1.0)));
    EXPECT_FALSE(near_rgba(colors[3], AT(3.0)));
    #undef AT
    free(col);
    f_close(&fx);
}

/* As coord_sets_per_instance, of packed points (md_render_points_t.packed): each set its own words and boxes. The
   packed copy's fields were not of the set's (set_fields): every instance drew set 0's points */
UTEST(render, coord_sets_packed) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 64, H = 16;
    cam_t c = { .ortho = true, .half_h = 1.0f, .aspect = 4.0f, .n = 0.0f, .far_ = 100.0f };
    /* a set: two words (q = 0 and 2 along x), padding, its one block's box (min corner, step 1) */
    typedef struct { uint32_t words[4]; float box[4]; } set_t;
    const set_t set0 = { { 0u, 2u, 0u, 0u }, { -3, 0, -10, 1 } };
    const set_t set1 = { { 0u, 2u, 0u, 0u }, {  1, 0, -10, 1 } };
    uint32_t colors[4] = { 0xFF0000FFu, 0xFF00FF00u, 0xFFFF0000u, 0xFF808080u };
    uint32_t offs[2] = { 0, 2 };
    uint32_t sets[2] = { 0, 1 };
    md_gpu_addr_t base[2] = { f_buf(&fx, &set0, sizeof(set0)), f_buf(&fx, &set1, sizeof(set1)) };
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = 2; b.points.count = 2;
    b.points.position = base[0];
    b.points.packed.words = base[0];
    b.points.packed.box = base[0] + 16u;
    b.points.packed.split[0] = b.points.packed.split[1] = UINT32_MAX;
    b.points.attr_count = 4;
    b.points.color.data = f_buf(&fx, colors, sizeof(colors));
    b.style.spheres.radius_add = 0.5f;
    float xf[32] = { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1,   1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1 };
    b.transform = xf;
    b.transform_count = 2;
    b.attr_offset = f_buf(&fx, offs, sizeof(offs));
    b.coord_set = sets;
    b.coord_set_base = base;
    b.coord_set_count = 2;
    b.coord_set_bytes = sizeof(set_t);
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &b, 1);
    uint32_t* col = malloc(W * H * 4);
    #define AT(wx) col[(H / 2) * W + (uint32_t)(((wx) / 4.0 * 0.5 + 0.5) * W)]
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4));
    EXPECT_TRUE(near_rgba(colors[0], AT(-3.0)));
    EXPECT_TRUE(near_rgba(colors[1], AT(-1.0)));
    EXPECT_TRUE(near_rgba(colors[2], AT(1.0)));
    EXPECT_TRUE(near_rgba(colors[3], AT(3.0)));
    #undef AT
    free(col);
    f_close(&fx);
}

UTEST(render, color_modes) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 64, H = 16;
    cam_t c = { .ortho = true, .half_h = 1.0f, .aspect = 4.0f, .n = 0.0f, .far_ = 100.0f };
    float pos[12] = { -3, 0, -10,  -1, 0, -10,  1, 0, -10,  3, 0, -10 };
    uint32_t colors[4]  = { 0xFF0000FFu, 0xFF00FF00u, 0xFFFF0000u, 0xFF808080u };
    uint16_t pal_idx[4] = { 2, 0, 1, 7 };        /* 7: past the palette, takes entry 0 */
    uint32_t palette[3] = { 0xFF102030u, 0xFF405060u, 0xFF708090u };
    md_render_batch_t b[2] = {{0}};
    b[0].key = 1; b[0].kind = MD_RENDER_SPHERES; b[0].count = 2; b[0].points.count = 4;
    b[0].points.position = f_buf(&fx, pos, sizeof(pos));
    b[0].points.color.data    = f_buf(&fx, colors, sizeof(colors));
    b[0].style.spheres.radius_add = 0.5f;
    b[1] = b[0];
    b[1].key = 2;
    uint32_t idx2[2] = { 2, 3 };
    b[1].index = f_buf(&fx, idx2, sizeof(idx2));
    b[1].points.palette_index.data = f_buf(&fx, pal_idx, sizeof(pal_idx));
    b[1].color.mode = MD_RENDER_COLOR_PALETTE;
    b[1].color.palette = f_buf(&fx, palette, sizeof(palette));
    b[1].color.palette_count = 3;
    md_render_frame_t f = frame_of(W, H, make_camera(&c), b, 2);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    uint32_t* col = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4));
    #define AT(wx) col[(H / 2) * W + (uint32_t)(((wx) / 4.0 * 0.5 + 0.5) * W)]
    EXPECT_TRUE(near_rgba(colors[0], AT(-3.0)));
    EXPECT_TRUE(near_rgba(colors[1], AT(-1.0)));
    EXPECT_TRUE(near_rgba(palette[1], AT(1.0)));
    EXPECT_TRUE(near_rgba(palette[0], AT(3.0)));

    /* Tint fully to black, desaturate to grey: appearance only */
    b[0].color.tint[3] = 1.0f;     /* tint rgb 0 */
    b[1].color.desaturate = 1.0f;
    md_render_status_t st;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(MD_RENDER_WORK_RESOLVE | MD_RENDER_WORK_MASK, st.work);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4));
    EXPECT_EQ(0xFF000000u, AT(-3.0));
    uint32_t g = AT(1.0);
    EXPECT_EQ(g & 0xFF, (g >> 8) & 0xFF);
    EXPECT_EQ(g & 0xFF, (g >> 16) & 0xFF);
    #undef AT
    free(col);
    f_close(&fx);
}

/* Spheres, capsules and polygons shade in the raster (forward) what the
   resolve would make of their pixels: drawn with moved instances, velocities,
   marks, per-point colours (capsules' two ends blended across a soft edge),
   desaturation and a tint, dashed, displaced and tapered capsules, a plate
   and a circle coloured and moving by corner; without
   the compute raster (the frame then has no resolve at all), and with it and
   spheres small enough for it (the resolve takes those). Drawn again with
   only the appearance changed, the resolve makes every pixel itself: the
   same colours, normals and motion. */
UTEST(render, forward_matches_resolve) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 192, H = 144, P = W * H;
    cam_t c = { .tan_half = 0.4f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    enum { NS = 6, NC = 4, NT = 24 };
    const float sp[NS][4] = { { -4.0f, 2.5f, -14.0f, 0 }, { -1.5f, 2.0f, -13.0f, 0 }, { 1.0f, 2.6f, -15.0f, 0 },
                              { 3.5f, 2.2f, -14.0f, 0 }, { -3.0f, 0.4f, -16.0f, 0 }, { 2.2f, 0.6f, -13.5f, 0 } };
    const uint32_t scol[NS] = { 0xFF3050E0u, 0xFF40C060u, 0xFFE0A020u, 0xFF8080FFu, 0xFFFFFFFFu, 0xFF202020u };
    const uint8_t  smark[NS] = { 1, 0, 1, 0, 0, 1 };
    const float cp[2 * NC][4] = { { -5.0f, -1.2f, -14.0f, 0 }, { -1.5f, -0.6f, -13.0f, 0 },
                                  { -1.0f, -2.0f, -15.0f, 0 }, {  2.5f, -1.0f, -12.5f, 0 },
                                  {  2.0f, -2.6f, -13.0f, 0 }, {  5.0f, -1.6f, -15.5f, 0 },
                                  { -4.5f, -3.4f, -14.0f, 0 }, { -0.5f, -3.2f, -16.0f, 0 } };
    const uint32_t ccol[2 * NC] = { 0xFF2060F0u, 0xFFF06020u, 0xFF20D0D0u, 0xFFD020D0u, 0xFF808080u, 0xFF40FF40u, 0xFFFF4040u, 0xFF4040FFu };
    const float side[NC][4] = { { 0, 1, 0, 0 }, { 0, 0.3f, 1, 0 }, { 0.2f, 1, 0.1f, 0 }, { 0, 1, 0.5f, 0 } };
    uint32_t sv[NS][2], cv[2 * NC][2];
    for (int i = 0; i < NS; ++i) { const float vel[3] = { 0.4f * (i - 2), 0.3f, -0.2f * i }; md_render_pack_velocity(vel, sv[i]); }
    for (int i = 0; i < 2 * NC; ++i) { const float vel[3] = { -0.3f, 0.2f * (i & 3), 0.5f }; md_render_pack_velocity(vel, cv[i]); }
    float tiny[NT][4];
    for (int i = 0; i < NT; ++i) { tiny[i][0] = -6.0f + 0.5f * i; tiny[i][1] = 4.2f - 0.1f * (i & 3); tiny[i][2] = -22.0f; tiny[i][3] = 0; }
    float xf[2][32] = { { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1,   1,0,0,0, 0,1,0,0, 0,0,1,0, 0.4f,-0.3f,-3.0f,1 },
                        { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0.2f,0.1f,0,1,   1,0,0,0, 0,1,0,0, 0,0,1,0, 0.7f,-0.2f,-3.2f,1 } };

    md_render_batch_t b[8];
    memset(b, 0, sizeof(b));
    b[0].key = 1; b[0].kind = MD_RENDER_SPHERES; b[0].count = NS; b[0].points.count = NS;
    b[0].points.position = f_buf(&fx, sp, sizeof(sp)); b[0].points.stride = 16;
    b[0].points.velocity = f_buf(&fx, sv, sizeof(sv));
    b[0].points.color.data = f_buf(&fx, scol, sizeof(scol));
    b[0].points.marks.data = f_buf(&fx, smark, sizeof(smark));
    b[0].style.spheres.radius_add = 0.9f;
    b[0].color.mode = MD_RENDER_COLOR_POINTS;
    b[0].color.desaturate = 0.2f; b[0].color.desaturate_unmarked = 0.6f;
    b[0].color.tint[0] = 1.0f; b[0].color.tint[1] = 0.6f; b[0].color.tint[2] = 0.4f; b[0].color.tint[3] = 0.3f;
    b[0].transform_count = 2;
    b[1].key = 2; b[1].kind = MD_RENDER_CAPSULES; b[1].count = NC; b[1].points.count = 2 * NC;
    b[1].points.position = f_buf(&fx, cp, sizeof(cp)); b[1].points.stride = 16;
    b[1].points.velocity = f_buf(&fx, cv, sizeof(cv));
    b[1].points.color.data = f_buf(&fx, ccol, sizeof(ccol));
    b[1].color.mode = MD_RENDER_COLOR_POINTS; b[1].color.sharpness = 0.4f;     /* a soft edge: the blend */
    b[1].style.capsules.radius = 0.35f;
    b[1].transform_count = 2;
    b[2] = b[1]; b[2].key = 3; b[2].style.capsules.radius = 0.2f; b[2].style.capsules.dash_length = 0.5f; b[2].style.capsules.gap_length = 0.3f;
    b[2].color.sharpness = 1.0f; b[2].transform_count = 1;
    b[3] = b[1]; b[3].key = 4; b[3].style.capsules.radius = 0.15f; b[3].style.capsules.offset = 1.8f;
    b[3].style.capsules.side = f_buf(&fx, side, sizeof(side)); b[3].transform_count = 1;
    b[4] = b[1]; b[4].key = 5; b[4].style.capsules.radius = 0.5f; b[4].style.capsules.tapered = true; b[4].style.capsules.end_radius = 0.15f;
    b[4].transform_count = 1;
    {   /* the dashed, displaced and tapered ones elsewhere: below and behind the plain ones */
        static float cp2[3][2 * NC][4];
        for (int i = 0; i < 3; ++i) for (int k = 0; k < 2 * NC; ++k) {
            cp2[i][k][0] = cp[k][0] + 0.4f * i; cp2[i][k][1] = cp[k][1] + 4.6f + 0.25f * i; cp2[i][k][2] = cp[k][2] - 6.0f - 2.0f * i; cp2[i][k][3] = 0;
        }
        for (int i = 0; i < 3; ++i) b[2 + i].points.position = f_buf(&fx, cp2[i], sizeof(cp2[i]));
    }
    {   /* polygons, which shade in the raster too: a plate and a circle, of six corners each, coloured and moving
           by corner */
        static float pg[2][6][4];
        static uint32_t pgc[2][6], pgv[2][6][2];
        for (int i = 0; i < 2; ++i) for (int k = 0; k < 6; ++k) {
            const float th = 1.0472f * k, cx = i ? -1.0f : 4.6f, cy = i ? 0.3f : 0.2f;
            pg[i][k][0] = cx + 1.3f * cosf(th); pg[i][k][1] = cy + 1.0f * sinf(th); pg[i][k][2] = -12.0f + 0.8f * sinf(th); pg[i][k][3] = 0;
            pgc[i][k] = 0xFF000000u | (0x30u + 0x20u * k) | ((0xE0u - 0x18u * k) << 8) | ((0x40u + 0x10u * (i + k)) << 16);
            const float vel[3] = { 0.2f * k - 0.5f, 0.3f, 0.1f * i }; md_render_pack_velocity(vel, pgv[i][k]);
        }
        for (int i = 0; i < 2; ++i) {
            md_render_batch_t* bp = &b[5 + i];
            bp->key = 7 + i; bp->kind = MD_RENDER_POLYGONS; bp->count = 1; bp->points.count = 6;
            bp->points.position = f_buf(&fx, pg[i], sizeof(pg[i])); bp->points.stride = 16;
            bp->points.velocity = f_buf(&fx, pgv[i], sizeof(pgv[i]));
            bp->points.color.data = f_buf(&fx, pgc[i], sizeof(pgc[i]));
            bp->color.mode = MD_RENDER_COLOR_POINTS; bp->color.sharpness = 0.5f;
            bp->style.polygons.corners = 6; bp->style.polygons.radius = i ? 0.15f : 0.3f;
            if (i) bp->style.polygons.inset = 0.25f;
        }
    }
    b[7].key = 6; b[7].kind = MD_RENDER_SPHERES; b[7].count = NT; b[7].points.count = NT;
    b[7].points.position = f_buf(&fx, tiny, sizeof(tiny)); b[7].points.stride = 16;
    b[7].style.spheres.radius_add = 0.09f;
    b[7].color.mode = MD_RENDER_COLOR_UNIFORM; b[7].color.uniform = 0xFF20A0F0u;

    md_render_targets_t t;
    uint8_t*  col[2] = { malloc(P * 4), malloc(P * 4) };
    uint16_t* nrm[2] = { malloc(P * 4), malloc(P * 4) };
    uint16_t* mot[2] = { malloc(P * 4), malloc(P * 4) };
    for (int run = 0; run < 2; ++run) {
        const bool compute = run == 1;
        md_render_debug_view(fx.view, compute ? 0u : MD_RENDER_DEBUG_NO_COMPUTE_RASTER, 0.0f);
        const uint32_t nb = compute ? 8 : 7;
        b[0].transform = xf[0]; b[1].transform = xf[0];
        md_render_frame_t f = frame_of(W, H, cam, b, nb);
        f.time = 0.0;
        md_render_status_t st;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
        b[0].transform = xf[1]; b[1].transform = xf[1];          /* moved, and later: the motion */
        f = frame_of(W, H, cam, b, nb);
        f.time = 0.25;
        f.content[MD_RENDER_CONTENT_GEOMETRY] = 1 + run * 2;
        md_gpu_stream_profile(fx.gfx, true);
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
        EXPECT_NE(0u, st.work & MD_RENDER_WORK_RASTER);
        t = md_render_view_targets(fx.view);
        ASSERT_TRUE(f_read(&fx, t.color, col[0], P * 4) && f_read(&fx, t.normal, nrm[0], P * 4) && f_read(&fx, t.motion, mot[0], P * 4));
        md_gpu_timing_t tm[64];
        const size_t nt = md_gpu_stream_profile_take(fx.gfx, tm, 64);
        md_gpu_stream_profile(fx.gfx, false);
        int resolved = 0;
        for (size_t k = 0; k < nt && k < 64; ++k) resolved += strcmp(tm[k].name, "md_render.resolve") == 0 || strcmp(tm[k].name, "md_render.resolve_small") == 0;
        f.content[MD_RENDER_CONTENT_APPEARANCE]++;                   /* the resolve alone, every pixel */
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
        EXPECT_EQ(0u, st.work & MD_RENDER_WORK_RASTER);
        EXPECT_NE(0u, st.work & MD_RENDER_WORK_RESOLVE);
        ASSERT_TRUE(f_read(&fx, t.color, col[1], P * 4) && f_read(&fx, t.normal, nrm[1], P * 4) && f_read(&fx, t.motion, mot[1], P * 4));
        md_render_stats_t rs;
        int covered = 0, moving = 0, off_c = 0, off_n = 0, off_m = 0;
        double dn = 0, dm = 0;
        for (uint32_t p = 0; p < P; ++p) {
            covered += col[1][4 * p + 3] != 0;
            for (int k = 0; k < 4; ++k) off_c += abs((int)col[0][4 * p + k] - (int)col[1][4 * p + k]) > 1;
            for (int k = 0; k < 2; ++k) {
                const double a0 = half_bits_to_float(nrm[0][2 * p + k]), a1 = half_bits_to_float(nrm[1][2 * p + k]);
                const double m0 = half_bits_to_float(mot[0][2 * p + k]), m1 = half_bits_to_float(mot[1][2 * p + k]);
                if (fabs(a0 - a1) > dn) dn = fabs(a0 - a1);
                if (fabs(m0 - m1) > dm) dm = fabs(m0 - m1);
                off_n += fabs(a0 - a1) > 2e-3;
                off_m += fabs(m0 - m1) > 0.02 + 2e-3 * fabs(m1);
                moving += k == 0 && fabs(m1) > 0.1;
            }
        }
        const bool have_stats = md_render_view_stats(fx.view, &rs);
        printf("    %s: %d px covered, %d moving; resolve kernels after the raster %d; off: colour %d, normal %d (%.1e), motion %d (%.1e)%s%u in compute\n",
               compute ? "compute raster" : "no compute raster", covered, moving, resolved, off_c, off_n, dn, off_m, dm,
               have_stats ? "; " : "", have_stats ? rs.compute[0] + rs.compute[1] : 0u);
        EXPECT_GT(covered, (int)(P / 6));
        EXPECT_GT(moving, (int)(P / 10));
        EXPECT_EQ(compute ? 1 : 0, resolved);          /* without the compute raster nothing is left to the resolve */
        EXPECT_EQ(0, off_c);
        EXPECT_EQ(0, off_n);
        EXPECT_EQ(0, off_m);
    }
    md_render_debug_view(fx.view, 0u, 0.0f);
    for (int i = 0; i < 2; ++i) { free(col[i]); free(nrm[i]); free(mot[i]); }
    f_close(&fx);
}

UTEST(render, motion_from_velocity) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 64, H = 64;
    cam_t c = { .tan_half = 0.5f, .aspect = 1.0f, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    float pos[3] = { 0, 0, -10 };
    float vel[3] = { 2.0f, -1.0f, 0.0f };      /* units per second */
    uint32_t pv[2];
    md_render_pack_velocity(vel, pv);
    md_gpu_addr_t P = f_buf(&fx, pos, sizeof(pos));
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = 1; b.points.count = 1;
    b.points.position = P;
    b.points.velocity = f_buf(&fx, pv, sizeof(pv));
    b.style.spheres.radius_add = 1.0f;
    md_render_frame_t f = frame_of(W, H, cam, &b, 1);
    f.time = 0.0;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    EXPECT_FALSE(md_render_view_targets(fx.view).moved);   /* no raster before */

    /* 0.25 s later the point has moved by v * dt; its motion is that, projected */
    const double dt = 0.25;
    float pos2[3] = { (float)(pos[0] + vel[0] * dt), (float)(pos[1] + vel[1] * dt), pos[2] };
    md_gpu_upload(fx.gfx, P, pos2, sizeof(pos2));
    f.content[MD_RENDER_CONTENT_GEOMETRY]++;
    f.time = dt;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    EXPECT_TRUE(md_render_view_targets(fx.view).moved);    /* by its velocity, camera and transforms as they were */

    float* mo = malloc(W * H * 4);
    uint16_t* raw = (uint16_t*)mo;
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).motion, mo, W * H * 4));
    /* The sphere's front point under its new centre's pixel */
    double scale = 1.0 / (c.tan_half * 10.0) * 0.5 * W;   /* pixels per unit at depth 10 (front at 9: close) */
    uint32_t px = (uint32_t)(pos2[0] / 10.0 / c.tan_half * 0.5 * W + W / 2);
    uint32_t py = (uint32_t)(H / 2 - pos2[1] / 10.0 / c.tan_half * 0.5 * H);
    /* half floats */
    uint16_t hx = raw[2 * (py * W + px)], hy = raw[2 * (py * W + px) + 1];
    float mx, my;
    {
        uint32_t s, e, m, bits;
        #define H2F(h, out) s = (h >> 15) & 1; e = (h >> 10) & 31; m = h & 1023; \
            bits = e ? ((s << 31) | ((e + 112) << 23) | (m << 13)) : (s << 31); memcpy(&out, &bits, 4);
        H2F(hx, mx) H2F(hy, my)
        #undef H2F
    }
    /* The hit point in front of the centre is at depth ~9, so the projected motion is v dt / 9 rather than / 10 */
    double ex = vel[0] * dt / 9.0 / c.tan_half * 0.5 * W;
    double ey = -vel[1] * dt / 9.0 / c.tan_half * 0.5 * H;
    (void)scale;
    EXPECT_NEAR(ex, mx, 0.15 * fabs(ex));
    EXPECT_NEAR(ey, my, 0.15 * fabs(ey));
    /* Background: no motion */
    EXPECT_EQ(0, raw[0]);

    /* Drawn anew at the same time (another geometry, the same points): nothing moved, the motion 0 everywhere */
    f.content[MD_RENDER_CONTENT_GEOMETRY]++;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    EXPECT_FALSE(md_render_view_targets(fx.view).moved);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).motion, mo, W * H * 4));
    int moving = 0;
    for (uint32_t i = 0; i < W * H * 2; ++i) moving += (raw[i] & 0x7FFFu) != 0;
    EXPECT_EQ(0, moving);
    free(mo);
    f_close(&fx);
}

/* A spline's motion along it is the curve's of its control points' moves (the
   same weights), not a part's control point's: a tube along x whose control
   points move in y in proportion to their x (a shear: linear, which the
   B-spline reproduces) has a motion along its centre row that is linear in
   x, without the steps at the parts' joints a move per part made (each
   part's step the moves' difference, 0.25 x 0.5 = 0.125 units, about 1.6 px
   here) */
static float half_to_float(uint32_t h);

#define W 160
#define H 48
UTEST(render, spline_motion_continuous) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    cam_t c = { .tan_half = 0.4f, .aspect = (float)W / H, .n = 0.1f };
    enum { N = 10 };
    float    pos[3 * N];
    uint32_t vel[2 * N];
    uint32_t index[N];
    for (int k = 0; k < N; ++k) {
        pos[3 * k + 0] = (float)k - 4.5f;
        pos[3 * k + 1] = 0.0f;
        pos[3 * k + 2] = -10.0f;
        const float v[3] = { 0.0f, 0.5f * pos[3 * k + 0], 0.0f };
        md_render_pack_velocity(v, vel + 2 * k);
        index[k] = (uint32_t)k;
    }
    index[0] |= MD_RENDER_SPLINE_FIRST;
    index[N - 1] |= MD_RENDER_SPLINE_LAST;
    md_render_batch_t b = {0};
    b.key = 3; b.kind = MD_RENDER_SPLINES; b.count = N; b.points.count = N;
    md_gpu_addr_t P = f_buf(&fx, pos, sizeof(pos));
    b.points.position = P;
    b.points.velocity = f_buf(&fx, vel, sizeof(vel));
    b.index = f_buf(&fx, index, sizeof(index));
    b.style.splines.radius = 0.4f;
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &b, 1);
    f.time = 0.0;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    const double dt = 0.25;
    for (int k = 0; k < N; ++k) pos[3 * k + 1] += (float)(0.5 * pos[3 * k + 0] * dt);
    md_gpu_upload(fx.gfx, P, pos, sizeof(pos));
    f.content[MD_RENDER_CONTENT_GEOMETRY]++;
    f.time = dt;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_render_targets_t tg = md_render_view_targets(fx.view);
    uint16_t* mo = malloc(W * H * 4);
    uint32_t* id = malloc(W * H * 8);
    ASSERT_TRUE(f_read(&fx, tg.motion, mo, W * H * 4) && f_read(&fx, tg.id, id, W * H * 8));
    /* column by column, the motion's y over the tube's pixels there, averaged
       (a cross section is symmetric about its centre line) */
    double my[W];
    int    have[W];
    for (uint32_t x = 0; x < W; ++x) {
        double sum = 0.0;
        int    cnt = 0;
        for (uint32_t y = 0; y < H; ++y) {
            if (!id[2 * (y * W + x) + 1]) continue;
            sum += half_to_float(mo[2 * (y * W + x) + 1]);
            cnt++;
        }
        have[x] = cnt >= 4;
        my[x]   = cnt ? sum / cnt : 0.0;
    }
    /* linear in x: the second differences of the run, against the step a part's move made */
    double worst = 0.0;
    int    n = 0;
    for (uint32_t x = 1; x + 1 < W; ++x) {
        if (!have[x - 1] || !have[x] || !have[x + 1]) continue;
        worst = fmax(worst, fabs(my[x + 1] - 2.0 * my[x] + my[x - 1]));
        n++;
    }
    const double step_px = 0.25 * 0.5 / 10.0 / c.tan_half * 0.5 * H;
    printf("    %d columns; worst second difference %.3f px (a part's step was %.2f px)\n", n, worst, step_px);
    EXPECT_GT(n, (int)(W / 4));
    EXPECT_LT(worst, 0.2 * step_px);           /* a move per part: 0.78 px here */
    free(mo); free(id);
    f_close(&fx);
}
#undef W
#undef H

/* The motion of a pixel is that of the surface that makes the most of it: a
   moving transparent sphere in front of a still opaque one has its own motion
   where it is nearly opaque (0.8 of the pixel against 0.2 behind it), and
   leaves the opaque one's (0) where it is faint (0.2 against 0.8) */
static float half_to_float(uint32_t h);

UTEST(render, motion_of_the_dominant_surface) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_gpu_device_info_t info;
    md_gpu_device_info(fx.dev, &info);
    if (!info.fragment_stores) UTEST_SKIP("no stores in fragment stages (the K-buffer's)");
    const uint32_t W = 64, H = 64;
    cam_t c = { .tan_half = 0.5f, .aspect = 1.0f, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    const float vel[3] = { 2.0f, -1.0f, 0.0f };
    const double dt = 0.25;
    uint32_t pv[2];
    md_render_pack_velocity(vel, pv);
    const float opq[3] = { 0.0f, 0.0f, -20.0f };
    const float tp0[3] = { 0.0f, 0.0f, -10.0f };
    const float tp1[3] = { (float)(tp0[0] + vel[0] * dt), (float)(tp0[1] + vel[1] * dt), tp0[2] };
    /* the moved sphere's front point (depth 8.5) under its centre's pixel, and its motion there */
    const uint32_t px = (uint32_t)(tp1[0] / 10.0 / c.tan_half * 0.5 * W + W / 2);
    const uint32_t py = (uint32_t)(H / 2 - tp1[1] / 10.0 / c.tan_half * 0.5 * H);
    const double ex = vel[0] * dt / 8.5 / c.tan_half * 0.5 * W;
    const double ey = -vel[1] * dt / 8.5 / c.tan_half * 0.5 * H;

    md_gpu_addr_t O = f_buf(&fx, opq, sizeof(opq));
    md_gpu_addr_t T = f_buf(&fx, tp0, sizeof(tp0));
    md_render_batch_t b[2];
    memset(b, 0, sizeof(b));
    b[0].key = 1; b[0].kind = MD_RENDER_SPHERES; b[0].count = 1; b[0].points.count = 1; b[0].points.position = O;
    b[0].style.spheres.radius_add = 6.0f;
    b[1].key = 2; b[1].kind = MD_RENDER_SPHERES; b[1].count = 1; b[1].points.count = 1; b[1].points.position = T;
    b[1].points.velocity = f_buf(&fx, pv, sizeof(pv));
    b[1].style.spheres.radius_add = 1.5f;
    uint32_t* mo = malloc(W * H * 4);
    static const float transparency[2] = { 0.2f, 0.8f };
    for (int i = 0; i < 2; ++i) {
        b[1].color.transparency = transparency[i];
        md_gpu_upload(fx.gfx, T, tp0, sizeof(tp0));
        md_render_frame_t f = frame_of(W, H, cam, b, 2);
        f.time = 0.0;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        md_gpu_upload(fx.gfx, T, tp1, sizeof(tp1));
        f.content[MD_RENDER_CONTENT_GEOMETRY]++;
        f.time = dt;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).motion, mo, W * H * 4));
        const uint32_t w = mo[py * W + px];
        const double mx = half_to_float(w & 0xFFFFu), my = half_to_float(w >> 16);
        if (i == 0) {
            EXPECT_NEAR(ex, mx, 0.15 * fabs(ex));
            EXPECT_NEAR(ey, my, 0.15 * fabs(ey));
        } else {
            EXPECT_TRUE(motion_still(mx, my));
        }
        /* outside the transparent sphere: the opaque one's */
        const uint32_t wo = mo[(H / 2 + 12) * W + W / 2 - 12];
        EXPECT_TRUE(motion_still(half_to_float(wo & 0xFFFFu), half_to_float(wo >> 16)));
    }
    free(mo);
    f_close(&fx);
}

/* The marks' tags: a set mask channel holds (8 + tag) / 15, the visible
   surface's tag in the visible channels and the largest in the anywhere
   ones; a capsule has a state when both its points have it, with the larger
   tag. The export carries the tag of state 1 in the colour's alpha. And the
   CPU helpers that write marks from sets. */
UTEST(render, masks_carry_tags) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 64, H = 32;
    cam_t c = { .ortho = true, .half_h = 2.0f, .aspect = 2.0f, .n = 0.0f, .far_ = 100.0f };
    /* 0 highlighted (tag 2) in front of 1 highlighted (tag 6); 2 selected (tag 5);
       capsules 3-4 highlighted (tags 1, 4) and 5-6 (only 5 highlighted) */
    float pos[21] = { -1.0f, 0, -10,   0.0f, 0, -20,   2.5f, 0, -10,
                      -3.0f, 1.5f, -10,  -1.0f, 1.5f, -10,   1.0f, 1.5f, -10,   3.0f, 1.5f, -10 };
    uint8_t marks[7] = {
        MD_RENDER_MARK_STATE1 | MD_RENDER_MARK_TAG(2), MD_RENDER_MARK_STATE1 | MD_RENDER_MARK_TAG(6),
        MD_RENDER_MARK_STATE0 | MD_RENDER_MARK_TAG(5),
        MD_RENDER_MARK_STATE1 | MD_RENDER_MARK_TAG(1), MD_RENDER_MARK_STATE1 | MD_RENDER_MARK_TAG(4),
        MD_RENDER_MARK_STATE1 | MD_RENDER_MARK_TAG(3), MD_RENDER_MARK_TAG(7) };
    uint32_t index[4] = { 3, 4, 5, 6 };
    md_gpu_addr_t P = f_buf(&fx, pos, sizeof(pos)), M = f_buf(&fx, marks, sizeof(marks));
    md_render_batch_t b[2];
    memset(b, 0, sizeof(b));
    b[0].key = 1; b[0].kind = MD_RENDER_SPHERES; b[0].count = 3;
    b[0].style.spheres.radius_add = 0.9f;
    b[1].key = 2; b[1].kind = MD_RENDER_CAPSULES; b[1].count = 2;
    b[1].index = f_buf(&fx, index, sizeof(index));
    b[1].style.capsules.radius = 0.3f;
    for (int k = 0; k < 2; ++k) { b[k].points.position = P; b[k].points.count = 7; b[k].points.marks.data = M; }
    md_render_frame_t f = frame_of(W, H, make_camera(&c), b, 2);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    uint32_t* m = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).mask, m, W * H * 4));
    #define AT(wx, wy) m[(uint32_t)((0.5 - (wy) / 4.0) * H) * W + (uint32_t)(((wx) / 4.0 * 0.5 + 0.5) * W)]
    #define CH(tag) ((8u + (tag)) * 17u)
    EXPECT_EQ((CH(6) << 24) | (CH(2) << 16), AT(-0.5, 0.0));   /* 0 in view (tag 2), 1 behind it: the larger, 6 */
    EXPECT_EQ((CH(6) << 24) | (CH(6) << 16), AT(0.5, 0.0));    /* 1 in view */
    EXPECT_EQ((CH(5) << 8) | CH(5), AT(2.5, 0.0));             /* the selection's tag */
    EXPECT_EQ((CH(4) << 24) | (CH(4) << 16), AT(-2.0, 1.5));   /* both points highlighted: the larger tag */
    EXPECT_EQ(0u, AT(2.0, 1.5));                               /* one of them: not */

    /* The export: the state 1 tag of the visible surface, else of the largest */
    md_gpu_texture_desc_t td = {0};
    td.type = MD_GPU_TEX_2D; td.usage = MD_GPU_TEX_STORAGE; td.width = W; td.height = H;
    td.format = MD_GPU_FORMAT_RGBA8_UNORM; td.label = "export color";
    md_gpu_texture_t xc = md_gpu_texture_create(fx.gfx, &td);
    md_render_export_t ex = { 0, xc, 0 };
    ASSERT_TRUE(md_render_view_export(fx.gfx, fx.view, &ex));
    ASSERT_TRUE(f_read(&fx, xc, m, W * H * 4));
    EXPECT_EQ(12u | (2u << 4) | 128u, AT(-0.5, 0.0) >> 24);        /* 128: of a batch with marks */
    EXPECT_EQ(12u | (6u << 4) | 128u, AT(0.5, 0.0) >> 24);
    EXPECT_EQ(3u | 128u, AT(2.5, 0.0) >> 24);
    #undef CH
    #undef AT
    md_gpu_texture_destroy(xc);
    free(m);

    /* The helpers: states from sets, then tags (the later wins) */
    uint64_t w0 = 0x5ull, w1 = 0x6ull, wt = 0xCull, wu = 0x8ull;
    md_bitset_t s0 = { .words = &w0, .beg = 0, .end = 64 }, s1 = { .words = &w1, .beg = 0, .end = 64 };
    md_bitset_t st = { .words = &wt, .beg = 0, .end = 64 }, su = { .words = &wu, .beg = 0, .end = 64 }, none = {0};
    uint8_t out[5];
    memset(out, 0xFF, sizeof(out));
    md_render_marks_write(out, 4, s0, s1);
    EXPECT_EQ(MD_RENDER_MARK_STATE0, out[0]);
    EXPECT_EQ(MD_RENDER_MARK_STATE1, out[1]);
    EXPECT_EQ(MD_RENDER_MARK_STATE0 | MD_RENDER_MARK_STATE1, out[2]);
    EXPECT_EQ(0, out[3]);
    EXPECT_EQ(0xFF, out[4]);                                   /* beyond the count: untouched */
    md_render_marks_tag(out, 4, st, 3);
    md_render_marks_tag(out, 4, su, 6);
    EXPECT_EQ(MD_RENDER_MARK_STATE0 | MD_RENDER_MARK_STATE1 | MD_RENDER_MARK_TAG(3), out[2]);
    EXPECT_EQ(MD_RENDER_MARK_TAG(6), out[3]);
    md_render_marks_write(out, 4, none, none);
    EXPECT_EQ(0, out[0] | out[1] | out[2] | out[3]);
    f_close(&fx);
}

/* desaturate_unmarked: of two spheres, the one without state 0 grey, the other
   red; the marks changed (the STATE counter), the colours follow */
UTEST(render, desaturate_unmarked) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 64, H = 32;
    cam_t c = { .ortho = true, .half_h = 2.0f, .aspect = 2.0f, .n = 0.0f, .far_ = 100.0f };
    float pos[6] = { -2.0f, 0, -10,   2.0f, 0, -10 };
    uint8_t marks[2] = { MD_RENDER_MARK_STATE0, 0 };
    md_gpu_addr_t M = f_buf(&fx, marks, sizeof(marks));
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = 2; b.points.count = 2; b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.points.marks.data = M; b.style.spheres.radius_add = 1.0f;
    b.color.mode = MD_RENDER_COLOR_UNIFORM; b.color.uniform = 0xFF0000FFu; b.color.desaturate_unmarked = 1.0f;
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &b, 1);
    uint32_t* col = malloc(W * H * 4);
    for (int step = 0; step < 2; ++step) {
        if (step) {
            marks[0] = 0; marks[1] = MD_RENDER_MARK_STATE0;
            md_gpu_upload(fx.gfx, M, marks, sizeof(marks));
            f.content[MD_RENDER_CONTENT_STATE]++;
        }
        md_render_status_t st;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
        if (step) EXPECT_NE(0u, st.work & MD_RENDER_WORK_RESOLVE);
        ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4));
        const uint32_t l = col[(H / 2) * W + W / 4], r = col[(H / 2) * W + 3 * W / 4];
        const uint32_t red = 0xFFu, grey_l = (l & 0xFF);
        /* the selected one red, the other grey (its channels equal) */
        const uint32_t sel = step ? r : l, other = step ? l : r;
        EXPECT_EQ(red, sel & 0xFFFFFFu);
        EXPECT_EQ(other & 0xFFu, (other >> 8) & 0xFFu);
        EXPECT_EQ(other & 0xFFu, (other >> 16) & 0xFFu);
        EXPECT_GT(other & 0xFFu, 0u);
        (void)grey_l;
    }
    free(col);
    f_close(&fx);
}

UTEST(render, masks_visible_and_hidden) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 64, H = 32;
    cam_t c = { .ortho = true, .half_h = 2.0f, .aspect = 2.0f, .n = 0.0f, .far_ = 100.0f };
    /* Point 0 selected, behind point 1 which overlaps its right half; point 2 highlighted */
    float pos[9] = { -1.0f, 0, -20,   0.0f, 0, -10,   2.5f, 0, -10 };
    uint32_t sel = 1u << 0, hl = 1u << 2;
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = 3; b.points.count = 3;
    b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.points.marks.data = f_marks(&fx, &sel, &hl, 32);
    b.style.spheres.radius_add = 0.9f;
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &b, 1);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    uint32_t* m = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).mask, m, W * H * 4));
    #define AT(wx) m[(H / 2) * W + (uint32_t)(((wx) / 4.0 * 0.5 + 0.5) * W)]
    EXPECT_EQ(0x00008800u | 0x00000088u, AT(-1.5));   /* selection, visible and there   */
    EXPECT_EQ(0x00008800u, AT(-0.3));                 /* selection hidden behind point 1 */
    EXPECT_EQ(0x88000000u | 0x00880000u, AT(2.5));    /* highlight, visible             */
    EXPECT_EQ(0u, AT(0.6));                           /* point 1: nothing               */
    #undef AT

    /* Selection moves to point 1: STATE only */
    sel = 1u << 1;
    f_marks_upload(&fx, b.points.marks.data, &sel, &hl, 32);
    f.content[MD_RENDER_CONTENT_STATE]++;
    md_render_status_t st;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(MD_RENDER_WORK_MASK, st.work);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).mask, m, W * H * 4));
    #define AT(wx) m[(H / 2) * W + (uint32_t)(((wx) / 4.0 * 0.5 + 0.5) * W)]
    EXPECT_EQ(0u, AT(-1.5));
    EXPECT_EQ(0x00008800u | 0x00000088u, AT(-0.3));
    #undef AT

    /* The camera moves a little: a raster that keeps the state lists, and the
       masks still show the selection */
    f.camera.view[12] = 0.05f;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
    EXPECT_EQ(MD_RENDER_WORK_RASTER | MD_RENDER_WORK_RESOLVE | MD_RENDER_WORK_MASK, st.work);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).mask, m, W * H * 4));
    #define AT(wx) m[(H / 2) * W + (uint32_t)(((wx) / 4.0 * 0.5 + 0.5) * W)]
    EXPECT_EQ(0u, AT(-1.5));
    EXPECT_EQ(0x00008800u | 0x00000088u, AT(-0.3));
    EXPECT_EQ(0x88000000u | 0x00880000u, AT(2.5));    /* the highlight too */
    #undef AT
    free(m);
    f_close(&fx);
}

/* Where the marks are at all (the anywhere channels, which the outline is drawn from) is of the view unjittered: the
   same, to the bit, whatever the raster's jitter, for spheres, capsules and triangles, in front and behind, in
   perspective and orthographic; the visible channels, of the raster's ids, move with the jitter. */
UTEST(render, masks_anywhere_hold_still_under_the_jitter) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 96, H = 64, P = W * H;
    /* spheres: 0 selected, 1 in front of its right half, 2 highlighted */
    float sp[9] = { -1.5f, 0.5f, -20,   -0.5f, 0.5f, -14,   2.5f, 1.0f, -16 };
    uint32_t s_sel = 1u << 0, s_hl = 1u << 2;
    /* capsules: 0 selected (both its points), 1 across in front of it */
    float cp[12] = { -3.0f, -1.5f, -18,   1.0f, -1.0f, -18,   -1.0f, -2.5f, -12,   -0.5f, 0.0f, -12 };
    uint32_t c_sel = 3u, c_hl = 0u;
    /* a quad highlighted, behind sphere 2 */
    float q[12] = { 1.5f, -2.0f, -24,   4.0f, -2.0f, -24,   4.0f, 0.5f, -24,   1.5f, 0.5f, -24 };
    const uint32_t tri[6] = { 0, 1, 2, 0, 2, 3 };
    uint32_t t_sel = 0u, t_hl = 15u;
    md_render_batch_t b[3];
    memset(b, 0, sizeof(b));
    b[0].key = 1; b[0].kind = MD_RENDER_SPHERES; b[0].count = 3; b[0].points.count = 3;
    b[0].points.position = f_buf(&fx, sp, sizeof(sp)); b[0].points.marks.data = f_marks(&fx, &s_sel, &s_hl, 32);
    b[0].style.spheres.radius_add = 1.0f;
    b[1].key = 2; b[1].kind = MD_RENDER_CAPSULES; b[1].count = 2; b[1].points.count = 4;
    b[1].points.position = f_buf(&fx, cp, sizeof(cp)); b[1].points.marks.data = f_marks(&fx, &c_sel, &c_hl, 32);
    b[1].style.capsules.radius = 0.3f;
    b[2].key = 3; b[2].kind = MD_RENDER_TRIANGLES; b[2].count = 2; b[2].points.count = 4;
    b[2].points.position = f_buf(&fx, q, sizeof(q)); b[2].index = f_buf(&fx, tri, sizeof(tri));
    b[2].points.marks.data = f_marks(&fx, &t_sel, &t_hl, 32);
    uint8_t* m0 = malloc(P * 4);
    uint8_t* mj = malloc(P * 4);
    const float jit[4][2] = { { 0.3f, -0.2f }, { -0.45f, 0.1f }, { 0.25f, 0.45f }, { -0.1f, -0.4f } };
    for (int ortho = 0; ortho < 2; ++ortho) {
        cam_t c = ortho ? (cam_t){ .ortho = true, .half_h = 3.5f, .aspect = (float)W / H, .n = 0.0f, .far_ = 100.0f }
                        : (cam_t){ .tan_half = 0.2f, .aspect = (float)W / H, .n = 0.1f };
        md_render_frame_t f = frame_of(W, H, make_camera(&c), b, 3);
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).mask, m0, P * 4));
        int marked = 0, hidden = 0;
        for (uint32_t p = 0; p < P; ++p) {
            marked += m0[4 * p + 1] != 0 || m0[4 * p + 3] != 0;
            hidden += (m0[4 * p + 1] != 0 && m0[4 * p + 0] == 0) || (m0[4 * p + 3] != 0 && m0[4 * p + 2] == 0);
        }
        int anywhere_off = 0, visible_off = 0;
        f.jitter = MD_RENDER_JITTER_GIVEN;
        for (int k = 0; k < 4; ++k) {
            f.jitter_offset[0] = jit[k][0]; f.jitter_offset[1] = jit[k][1];
            ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
            ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).mask, mj, P * 4));
            for (uint32_t p = 0; p < P; ++p) {
                anywhere_off += mj[4 * p + 1] != m0[4 * p + 1] || mj[4 * p + 3] != m0[4 * p + 3];
                visible_off  += mj[4 * p + 0] != m0[4 * p + 0] || mj[4 * p + 2] != m0[4 * p + 2];
            }
        }
        printf("    %s: %d pixels marked (%d hidden); over 4 jitters, the anywhere channels off the unjittered at %d, the visible at %d\n",
               ortho ? "orthographic" : "perspective", marked, hidden, anywhere_off, visible_off);
        EXPECT_GT(marked, 600);
        EXPECT_GT(hidden, 50);
        EXPECT_EQ(0, anywhere_off);
        EXPECT_GT(visible_off, 20);
    }
    free(m0); free(mj);
    f_close(&fx);
}

/* The export copies the targets into the caller's textures, bit for bit:
   depth, the colour with the mask's channels as bits in its alpha, the normal
   and the motion together */
UTEST(render, export_copies_the_targets) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 64, H = 32;
    cam_t c = { .tan_half = 0.4f, .aspect = 2.0f, .n = 0.1f };
    /* Point 0 selected, behind point 1 which overlaps it; point 2 highlighted and moving */
    float pos[9] = { -1.0f, 0, -20,   0.0f, 0, -12,   2.5f, 0, -10 };
    float vel[9] = { 0 }; vel[6] = 3.0f; vel[7] = 1.0f;
    uint32_t pv[6];
    for (int i = 0; i < 3; ++i) md_render_pack_velocity(vel + 3 * i, pv + 2 * i);
    uint32_t sel = 1u << 0, hl = 1u << 2;
    uint32_t col[3] = { 0xFF2040E0u, 0xFF10C010u, 0xFFE0E0E0u };
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = 3; b.points.count = 3;
    b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.points.velocity = f_buf(&fx, pv, sizeof(pv));
    b.points.color.data    = f_buf(&fx, col, sizeof(col));
    b.points.marks.data = f_marks(&fx, &sel, &hl, 32);
    b.style.spheres.radius_add = 1.2f;
    /* and a sphere of a batch without marks: none of the states, nor the bit
       of a batch with marks */
    float pos2[3] = { -4.0f, 0, -12 };
    md_render_batch_t bb[2] = { b, b };
    bb[1].key = 2; bb[1].count = 1; bb[1].points.count = 1;
    bb[1].points.position = f_buf(&fx, pos2, sizeof(pos2));
    bb[1].points.velocity = 0;
    bb[1].points.marks.data = 0;
    md_render_frame_t f = frame_of(W, H, make_camera(&c), bb, 2);
    f.time = 0.0;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    f.time = 0.1;
    f.camera.view[12] = 0.1f;                  /* and the camera moves: motion everywhere */
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));

    md_gpu_texture_desc_t td = {0};
    td.type = MD_GPU_TEX_2D; td.usage = MD_GPU_TEX_STORAGE; td.width = W; td.height = H;
    td.format = MD_GPU_FORMAT_R32_FLOAT;    td.label = "export depth";   md_gpu_texture_t xd = md_gpu_texture_create(fx.gfx, &td);
    td.format = MD_GPU_FORMAT_RGBA8_UNORM;  td.label = "export color";   md_gpu_texture_t xc = md_gpu_texture_create(fx.gfx, &td);
    td.format = MD_GPU_FORMAT_RGBA16_FLOAT; td.label = "export surface"; md_gpu_texture_t xs = md_gpu_texture_create(fx.gfx, &td);
    ASSERT_TRUE(xd && xc && xs);
    md_render_export_t ex = { xd, xc, xs };
    ASSERT_TRUE(md_render_view_export(fx.gfx, fx.view, &ex));

    /* A texture of another size or format is refused */
    md_render_export_t wrong = { xc, 0, 0 };
    EXPECT_FALSE(md_render_view_export(fx.gfx, fx.view, &wrong));

    md_render_targets_t t = md_render_view_targets(fx.view);
    const size_t n = (size_t)W * H;
    uint32_t* d0 = malloc(n * 4); uint32_t* d1 = malloc(n * 4);
    uint32_t* c0 = malloc(n * 4); uint32_t* c1 = malloc(n * 4); uint32_t* m0 = malloc(n * 4);
    uint32_t* n0 = malloc(n * 4); uint32_t* v0 = malloc(n * 4); uint32_t* s1 = malloc(n * 8);
    uint32_t* id = malloc(n * 8);
    ASSERT_TRUE(f_read(&fx, t.id, id, n * 8));
    ASSERT_TRUE(f_read(&fx, t.depth, d0, n * 4) && f_read(&fx, xd, d1, n * 4));
    ASSERT_TRUE(f_read(&fx, t.color, c0, n * 4) && f_read(&fx, xc, c1, n * 4) && f_read(&fx, t.mask, m0, n * 4));
    ASSERT_TRUE(f_read(&fx, t.normal, n0, n * 4) && f_read(&fx, t.motion, v0, n * 4) && f_read(&fx, xs, s1, n * 8));
    int bad_depth = 0, bad_color = 0, bad_mask = 0, bad_surface = 0, covered = 0, masked = 0, moving = 0, unmarked = 0;
    for (size_t i = 0; i < n; ++i) {
        bad_depth += d0[i] != d1[i];
        bad_color += (c0[i] & 0xFFFFFFu) != (c1[i] & 0xFFFFFFu);
        uint32_t bits = 0;
        for (int k = 0; k < 4; ++k) bits |= ((m0[i] >> (8 * k)) & 0xFFu) >= 128u ? 1u << k : 0u;
        const uint32_t slot = id[2 * i + 1] >> 20;     /* the batch + 1 */
        if (slot == 1) bits |= 128u;
        unmarked += slot == 2;
        bad_mask += (c1[i] >> 24) != bits;
        bad_surface += s1[2 * i] != n0[i] || s1[2 * i + 1] != v0[i];
        covered += d0[i] != 0;
        masked  += bits != 0;
        moving  += v0[i] != 0;
    }
    EXPECT_EQ(0, bad_depth);
    EXPECT_EQ(0, bad_color);
    EXPECT_EQ(0, bad_mask);
    EXPECT_EQ(0, bad_surface);
    EXPECT_GT(covered, 100);
    EXPECT_GT(masked, 20);
    EXPECT_GT(moving, 20);
    EXPECT_GT(unmarked, 20);
    free(d0); free(d1); free(c0); free(c1); free(m0); free(n0); free(v0); free(s1); free(id);
    md_gpu_texture_destroy(xd); md_gpu_texture_destroy(xc); md_gpu_texture_destroy(xs);
    f_close(&fx);
}

/* A jitter the caller gives: the raster is that of the camera moved by it (as
   md_render moves it for its own), the motion is without it, and the view
   rasterises again when, and only when, it changes */
UTEST(render, jitter_given) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 48, H = 40;
    cam_t c = { .tan_half = 0.4f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    const double ctr[2][3] = { { 0.3, 0.1, -10 }, { -1.2, -0.4, -7 } };
    const double rad[2]    = { 1.6, 0.9 };
    float pos[6], radius[2];
    for (int i = 0; i < 2; ++i) { for (int k = 0; k < 3; ++k) pos[3 * i + k] = (float)ctr[i][k]; radius[i] = (float)rad[i]; }
    md_render_batch_t b = {0};
    b.key = 3; b.kind = MD_RENDER_SPHERES; b.count = 2; b.points.count = 2;
    b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.points.radius = f_buf(&fx, radius, sizeof(radius));
    b.style.spheres.radius_scale = 1.0f;

    md_render_view_t ref = md_render_view_create(fx.r, "jitter reference");
    ASSERT_TRUE(ref != NULL);
    const float off[2][2] = { { 0.31f, -0.27f }, { -0.42f, 0.18f } };
    for (int j = 0; j < 2; ++j) {
        md_render_frame_t f = frame_of(W, H, cam, &b, 1);
        f.jitter = MD_RENDER_JITTER_GIVEN;
        f.jitter_offset[0] = off[j][0];
        f.jitter_offset[1] = off[j][1];
        md_render_status_t st;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
        EXPECT_TRUE((st.work & MD_RENDER_WORK_RASTER) != 0);
        EXPECT_EQ(off[j][0], st.jitter[0]);
        EXPECT_EQ(off[j][1], st.jitter[1]);
        /* The same offset again: nothing to do */
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &st));
        EXPECT_EQ(0u, st.work);

        /* The reference: the camera moved as md_render moves it, unjittered */
        md_render_frame_t g = frame_of(W, H, cam, &b, 1);
        const float ndx = 2.0f * off[j][0] / (float)W, ndy = -2.0f * off[j][1] / (float)H;
        for (int col = 0; col < 4; ++col) {
            g.camera.proj[col * 4 + 0] += ndx * g.camera.proj[col * 4 + 3];
            g.camera.proj[col * 4 + 1] += ndy * g.camera.proj[col * 4 + 3];
        }
        ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &g, NULL));
        const size_t n = (size_t)W * H;
        uint32_t* i0 = malloc(n * 8); uint32_t* i1 = malloc(n * 8);
        float* p0 = malloc(n * 4); float* p1 = malloc(n * 4);
        ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).id, i0, n * 8) && f_read(&fx, md_render_view_targets(ref).id, i1, n * 8));
        ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).depth, p0, n * 4) && f_read(&fx, md_render_view_targets(ref).depth, p1, n * 4));
        int bad = 0, covered = 0;
        for (size_t i = 0; i < n; ++i) {
            bad += i0[2 * i] != i1[2 * i] || (i0[2 * i + 1] >> 20 != 0) != (i1[2 * i + 1] >> 20 != 0) || p0[i] != p1[i];
            covered += (i0[2 * i + 1] >> 20) != 0;
        }
        EXPECT_EQ(0, bad);
        EXPECT_GT(covered, (int)(n / 10));
        free(i0); free(i1); free(p0); free(p1);
    }
    /* Still geometry and camera: the motion of the second raster is without
       the jitter's change, nothing (half-float 0, or -0 from rounding) */
    uint32_t* mo = malloc((size_t)W * H * 4);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).motion, mo, (size_t)W * H * 4));
    float worst = 0.0f;
    for (size_t i = 0; i < (size_t)W * H; ++i) {
        for (int k = 0; k < 2; ++k) {
            uint32_t h = (mo[i] >> (16 * k)) & 0xFFFFu, sgn = h >> 15, e = (h >> 10) & 31u, m = h & 1023u, bits;
            bits = e ? ((sgn << 31) | ((e + 112u) << 23) | (m << 13)) : (sgn << 31);
            float v; memcpy(&v, &bits, 4);
            worst = fmaxf(worst, fabsf(v));
        }
    }
    EXPECT_LT(worst, 1e-3f);
    free(mo);
    md_render_view_destroy(fx.gfx, ref);
    f_close(&fx);
}

UTEST(render, external_ids) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_render_batch_t b[2] = {{0}};
    float pos[3] = { 0, 0, -5 };
    b[0].key = 5; b[0].kind = MD_RENDER_SPHERES; b[0].count = 1; b[0].points.count = 1;
    b[0].points.position = f_buf(&fx, pos, sizeof(pos));
    b[0].style.spheres.radius_add = 0.1f;
    b[1].key = 99; b[1].kind = MD_RENDER_EXTERNAL; b[1].count = 1000;
    cam_t c = { .tan_half = 0.5f, .aspect = 1.0f, .n = 0.1f };
    md_render_frame_t f = frame_of(16, 16, make_camera(&c), b, 2);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    /* The caller's renderer writes id 1 + 3 * 1000 + 17 (instance 3, element 17) at pixel (1, 1) */
    uint32_t id[2];
    md_render_encode_id(1, 3 * 1000 + 17, id);
    md_render_targets_t t = md_render_view_targets(fx.view);
    md_gpu_mem_t up = md_gpu_malloc(fx.gfx, MD_GPU_MEM_HOST_WRITE, 8);
    memcpy(up.cpu, id, 8);
    md_gpu_tex_region_t reg = {0};
    reg.offset[0] = 1; reg.offset[1] = 1;
    reg.extent[0] = 1; reg.extent[1] = 1; reg.extent[2] = 1;
    ASSERT_TRUE(md_gpu_copy_to_texture(fx.gfx, t.id, &reg, up.gpu));
    md_render_pick_t pk;
    ASSERT_TRUE(f_pick(&fx, 1, 1, &pk));
    EXPECT_EQ(99u, (unsigned)pk.key);
    EXPECT_EQ(MD_RENDER_EXTERNAL, pk.kind);
    EXPECT_EQ(3u, pk.instance);
    EXPECT_EQ(17u, pk.element);
    EXPECT_EQ(UINT32_MAX, pk.attr);
    md_gpu_free(fx.gfx, up.gpu);
    f_close(&fx);
}

/* ---- Culling and the compute raster ---------------------------------------------
   The options change the cost, never the image: a dense scene of spheres and
   capsules of all sizes (many under a pixel or two, most occluded) through
   the full pipeline must give the ids and depths of the plain hardware raster
   with nothing culled but the frustum. */

typedef struct {
    uint32_t n_sph, n_cap;
    md_gpu_addr_t pos, rad, cap_idx;
    md_render_batch_t b[2];
} dense_t;

static void dense_scene(fix_t* fx, dense_t* d) {
    const int NX = 48, NY = 32, NZ = 12;
    d->n_sph = (uint32_t)(NX * NY * NZ);
    float* pos = malloc(d->n_sph * 12);
    float* rad = malloc(d->n_sph * 4);
    uint32_t seed = 12345;
    #define RND() ((seed = seed * 1664525u + 1013904223u) >> 8) / 16777216.0f
    for (int z = 0, i = 0; z < NZ; ++z) for (int y = 0; y < NY; ++y) for (int x = 0; x < NX; ++x, ++i) {
        pos[3 * i + 0] = (x - NX / 2) * 0.9f + RND() * 0.3f;
        pos[3 * i + 1] = (y - NY / 2) * 0.9f + RND() * 0.3f;
        pos[3 * i + 2] = -8.0f - z * 3.0f - RND();
        rad[i] = z == 0 ? 0.65f : 0.05f + 0.5f * RND() * RND();   /* the front layer is a wall */
    }
    #undef RND
    /* capsules between neighbours along x */
    d->n_cap = 0;
    uint32_t* idx = malloc(d->n_sph * 8);
    for (uint32_t i = 0; i + 1 < d->n_sph; i += 3) { idx[2 * d->n_cap] = i; idx[2 * d->n_cap + 1] = i + 1; d->n_cap++; }
    d->pos = f_buf(fx, pos, d->n_sph * 12);
    d->rad = f_buf(fx, rad, d->n_sph * 4);
    d->cap_idx = f_buf(fx, idx, d->n_cap * 8);
    free(pos); free(rad); free(idx);
    memset(d->b, 0, sizeof(d->b));
    d->b[0].key = 1; d->b[0].kind = MD_RENDER_SPHERES; d->b[0].count = d->n_sph; d->b[0].points.count = d->n_sph;
    d->b[0].points.position = d->pos; d->b[0].points.radius = d->rad;
    d->b[0].style.spheres.radius_scale = 1.0f;
    d->b[1].key = 2; d->b[1].kind = MD_RENDER_CAPSULES; d->b[1].count = d->n_cap; d->b[1].points.count = d->n_sph;
    d->b[1].points.position = d->pos; d->b[1].index = d->cap_idx;
    d->b[1].style.capsules.radius = 0.04f;
}

/* md_render's occlusion settings, for a test of the path its defaults skip,
   and its own choice whether to cull by occlusion at all (in md_render.c, not
   in its header) */

/* ids and depths equal; with depth_only, depths (an index renumbers the elements) */
/* depth_tol: the relative depth difference a pixel may have (0: exact). For surfaces that coincide by design (a licorice's
   sphere and its bonds' caps, the same sphere): where they meet the two formulas round apart by an ulp or two, and
   which element wins there is the raster's order */
static int compare_views_tol(fix_t* fx, md_render_view_t a, md_render_view_t b, uint32_t W, uint32_t H, int* covered, bool depth_only,
                             double depth_tol) {
    uint32_t* ia = malloc(W * H * 8); uint32_t* ib = malloc(W * H * 8);
    float* da = malloc(W * H * 4); float* db = malloc(W * H * 4);
    int bad = -1;
    if (f_read(fx, md_render_view_targets(a).id, ia, W * H * 8) && f_read(fx, md_render_view_targets(b).id, ib, W * H * 8) &&
        f_read(fx, md_render_view_targets(a).depth, da, W * H * 4) && f_read(fx, md_render_view_targets(b).depth, db, W * H * 4)) {
        bad = 0; *covered = 0;
        for (uint32_t i = 0; i < W * H; ++i) {
            if (ib[2 * i + 1]) (*covered)++;
            const bool depth_off = da[i] != db[i] && !(depth_tol > 0.0 && da[i] > 0.0f && db[i] > 0.0f &&
                                                       fabs((double)da[i] - (double)db[i]) <= depth_tol * fmax(da[i], db[i]));
            if ((!depth_only && (ia[2 * i] != ib[2 * i] || ia[2 * i + 1] != ib[2 * i + 1])) || depth_off) {
                if (bad < 8) printf("    pixel (%u, %u): id %u/%x depth %.9g  vs reference %u/%x depth %.9g\n", i % W, i / W,
                                    ia[2 * i], ia[2 * i + 1], da[i], ib[2 * i], ib[2 * i + 1], db[i]);
                bad++;
            }
        }
    }
    free(ia); free(ib); free(da); free(db);
    return bad;
}

static int compare_views_ex(fix_t* fx, md_render_view_t a, md_render_view_t b, uint32_t W, uint32_t H, int* covered, bool depth_only) {
    return compare_views_tol(fx, a, b, W, H, covered, depth_only, 0.0);
}

static int compare_views(fix_t* fx, md_render_view_t a, md_render_view_t b, uint32_t W, uint32_t H, int* covered) {
    return compare_views_ex(fx, a, b, W, H, covered, false);
}

/* Splats (md_render_sphere_style_t.splat): each pixel of a sphere kept by a draw against its Gaussian's opacity there,
   the same draw in every raster, so the compute raster and the culling still change nothing, raster after raster; and
   they cover less than the spheres do, the front wall see-through */
static int count_covered(fix_t* fx, md_render_view_t v, uint32_t W, uint32_t H);

static double srgb_lin(double c) { return c <= 0.04045 ? c / 12.92 : pow((c + 0.055) / 1.055, 2.4); }
static double lin_srgb(double c) { return c <= 0.0031308 ? c * 12.92 : 1.055 * pow(c, 1.0 / 2.4) - 0.055; }

/* Gaussian splats: not in the opaque raster (its ids), but accumulated along each pixel's ray, nearest first, up to
   the opaque surface, into the splats' layer: as a reference on the CPU does. Two clouds of splats, red and blue, their
   depths interleaved, around an opaque sphere. The opacity behind is order-free (a product); the colour is not. */
UTEST(render, splats_accumulate_into_a_layer) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 160, H = 120;
    cam_t c = { .tan_half = 0.6f, .aspect = (float)W / H, .n = 0.1f };
    enum { NS = 600 };
    const float splat = 1.5f;
    float* pos = malloc(NS * 12);
    float* rad = malloc(NS * 4);
    uint32_t seed = 777;
    #define RND() (((seed = seed * 1664525u + 1013904223u) >> 8) / 16777216.0f)
    for (int i = 0; i < NS; ++i) {
        pos[3 * i + 0] = -7.0f + 14.0f * RND();
        pos[3 * i + 1] = -5.0f + 10.0f * RND();
        pos[3 * i + 2] = -10.0f - 10.0f * RND();
        rad[i] = 0.3f + 0.9f * RND();
    }
    #undef RND
    const float opq[3] = { 0.5f, -0.5f, -15.0f }, opr = 2.5f;
    md_render_batch_t b[3];
    memset(b, 0, sizeof(b));
    b[0].key = 1; b[0].kind = MD_RENDER_SPHERES; b[0].count = 1; b[0].points.count = 1; b[0].points.position = f_buf(&fx, opq, 12);
    b[0].style.spheres.radius_add = opr; b[0].color.mode = MD_RENDER_COLOR_UNIFORM; b[0].color.uniform = 0xFF808080u;
    const uint32_t col[2] = { 0xFF2020E0u, 0xFFE04020u };     /* ABGR: red, blue */
    for (int k = 0; k < 2; ++k) {
        md_render_batch_t* x = &b[1 + k];
        x->key = 2u + (uint32_t)k; x->kind = MD_RENDER_SPHERES; x->count = NS / 2; x->points.count = NS / 2;
        x->points.position = f_buf(&fx, pos + 3 * k * (NS / 2), (NS / 2) * 12); x->points.radius = f_buf(&fx, rad + k * (NS / 2), (NS / 2) * 4);
        x->style.spheres.radius_scale = 1.0f; x->style.spheres.splat = splat;
        x->color.mode = MD_RENDER_COLOR_UNIFORM; x->color.uniform = col[k];
    }
    md_render_frame_t f = frame_of(W, H, make_camera(&c), b, 3);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_gpu_stream_sync(fx.gfx);
    md_render_targets_t tg = md_render_view_targets(fx.view);
    ASSERT_TRUE(tg.layers != 0);
    ASSERT_EQ(1u, tg.layer_count);
    const size_t np = (size_t)W * H;
    uint32_t* L  = malloc(np * 12);
    uint32_t* id = malloc(np * 8);
    ASSERT_TRUE(f_read_buf(&fx, tg.layers, L, np * 12) && f_read(&fx, tg.id, id, np * 8));
    int in_ids = 0, bad_a = 0, bad_c = 0, covered = 0, behind = 0;
    double lc[2][3];
    for (int k = 0; k < 2; ++k) for (int j = 0; j < 3; ++j) lc[k][j] = srgb_lin(((col[k] >> (8 * j)) & 0xFFu) / 255.0);
    int* order = malloc(NS * sizeof(int));
    for (int i = 0; i < NS; ++i) order[i] = i;
    for (int i = 1; i < NS; ++i) for (int j = i; j > 0 && pos[3 * order[j] + 2] > pos[3 * order[j - 1] + 2]; --j) { int t = order[j]; order[j] = order[j - 1]; order[j - 1] = t; }
    for (uint32_t y = 0; y < H; ++y) {
        for (uint32_t x = 0; x < W; ++x) {
            const uint32_t p = y * W + x;
            if (id[2 * p + 1] != 0 && (id[2 * p + 1] >> 20) != 1u) in_ids++;
            ray_t r = pixel_ray(&c, W, H, x + 0.5, y + 0.5);
            double top = 1e30;
            {
                double oc[3] = { -opq[0], -opq[1], -opq[2] };
                double bb = dot3(oc, r.d), cc = dot3(oc, oc) - (double)opr * opr, h = bb * bb - cc;
                if (h >= 0) top = -bb - sqrt(h);
            }
            double T = 1.0, C[3] = { 0, 0, 0 };
            for (int n = 0; n < NS && T >= 1.0 / 255.0; ++n) {
                const int i = order[n];
                const double cen[3] = { pos[3 * i], pos[3 * i + 1], pos[3 * i + 2] };
                const double tc = dot3(cen, r.d);
                if (tc > top) { behind++; continue; }
                const double b2 = dot3(cen, cen) - tc * tc, R2 = (double)rad[i] * rad[i];
                if (b2 >= R2) continue;
                double al = (1.0 - exp(-(double)splat * rad[i])) * exp(-3.125 * b2 / R2);
                if (al > 0.99) al = 0.99;
                if (al < 1.0 / 1024.0) continue;
                for (int j = 0; j < 3; ++j) C[j] += T * al * lc[i >= NS / 2][j];
                T *= 1.0 - al;
            }
            const double A = 1.0 - T;
            const uint32_t cw = L[p], dw = L[2 * np + p];
            const double ga = dw ? (cw >> 24) / 255.0 : 0.0;
            if (fabs(ga - A) > 3.0 / 255.0) {
                bad_a++;
                if (bad_a <= 6) printf("    pixel (%u, %u): the layer's opacity %.3f, the reference's %.3f\n", x, y, ga, A);
            }
            if (A >= 8.0 / 255.0 && dw) {
                covered++;
                double e = 0.0;
                for (int j = 0; j < 3; ++j) e = fmax(e, fabs(((cw >> (8 * j)) & 0xFFu) / 255.0 - lin_srgb(C[j] / A)));
                if (e > 6.0 / 255.0) { bad_c++; if (bad_c <= 6) printf("    pixel (%u, %u): its colour off by %.0f / 255\n", x, y, e * 255.0); }
            }
        }
    }
    printf("    %d pixels covered, %d splats' pixels behind the opaque sphere; %d opacities and %d colours off\n", covered, behind, bad_a, bad_c);
    EXPECT_EQ(0, in_ids);
    EXPECT_GT(covered, (int)(np / 2));
    EXPECT_GT(behind, 0);
    EXPECT_LE(bad_a, (int)(np / 200));
    EXPECT_LE(bad_c, (int)(np / 200));
    free(order); free(L); free(id); free(pos); free(rad);
    f_close(&fx);
}

UTEST(render, culling_and_compute_raster_change_nothing) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_gpu_device_info_t info;
    md_gpu_device_info(fx.dev, &info);
    const uint32_t W = 160, H = 120;
    cam_t c = { .tan_half = 0.6f, .aspect = (float)W / H, .n = 0.1f };
    dense_t d;
    dense_scene(&fx, &d);

    md_render_view_t ref = md_render_view_create(fx.r, "reference");
    md_render_frame_t fr = frame_of(W, H, make_camera(&c), d.b, 2);
    md_render_debug_view(ref, MD_RENDER_DEBUG_NO_OCCLUSION | MD_RENDER_DEBUG_NO_COMPUTE_RASTER, 0.0f);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));

    md_render_frame_t f = frame_of(W, H, make_camera(&c), d.b, 2);
    md_render_debug_view(fx.view, 0, 4.0f);
    md_render_stats_t st;
    /* First raster: no visible set yet, so phase 1 draws nothing and phase 2
       everything (nothing drawn before it to occlude) */
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_gpu_stream_sync(fx.gfx);
    ASSERT_TRUE(md_render_view_stats(fx.view, &st));
    EXPECT_EQ((uint64_t)(d.n_sph + d.n_cap), st.elements);
    EXPECT_EQ(0u, st.visible_set);
    EXPECT_EQ(0u, st.hardware[0] + st.compute[0]);
    if (info.atomic_int64_min_max) EXPECT_GT(st.compute[1], 0u);
    int covered = 0;
    EXPECT_EQ(0, compare_views(&fx, fx.view, ref, W, H, &covered));
    EXPECT_GT(covered, (int)(W * H / 2));

    /* Second and third rasters of the same scene (the positions announced as
       changed): the set the first made is everything it drew, on trial; the
       second keeps what phase 1's pyramid does not occlude, and the third
       draws that in phase 1 and nothing in phase 2. This scene's clusters
       are runs of 64, rows across the stack, each seen through some gap in
       the wall: the cluster level culls few of them, and the elements of a
       cluster in the set are drawn without a test of their own. (The tiles
       below cull.) */
    f.content[MD_RENDER_CONTENT_GEOMETRY]++;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    f.content[MD_RENDER_CONTENT_GEOMETRY]++;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_gpu_stream_sync(fx.gfx);
    ASSERT_TRUE(md_render_view_stats(fx.view, &st));
    EXPECT_EQ(3u, st.raster);
    EXPECT_GT(st.visible_set, 0u);
    EXPECT_TRUE(st.refitted);                             /* the geometry was announced as changed */
    EXPECT_EQ(0u, st.hardware[1] + st.compute[1]);
    EXPECT_EQ(st.elements, (uint64_t)st.hidden + st.outside + st.occluded + st.hardware[0] + st.hardware[1] + st.compute[0] + st.compute[1]);
    EXPECT_EQ(0, compare_views(&fx, fx.view, ref, W, H, &covered));
    printf("    elements %llu: outside %u, occluded %u (set %u clusters), hardware %u + %u, compute %u + %u\n",
           (unsigned long long)st.elements, st.outside, st.occluded, st.visible_set, st.hardware[0], st.hardware[1], st.compute[0], st.compute[1]);

    /* The camera moves: the old set is wrong for it. Phase 2 must find
       everything visible now that it did not hold. */
    md_render_camera_t moved = make_camera(&c);
    moved.view[12] = 2.5f;       /* translate x */
    moved.view[13] = -1.0f;
    f.camera  = moved;
    fr.camera = moved;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_gpu_stream_sync(fx.gfx);
    ASSERT_TRUE(md_render_view_stats(fx.view, &st));
    EXPECT_GT(st.hardware[1] + st.compute[1], 0u);         /* phase 2 found some */
    EXPECT_FALSE(st.refitted);                             /* only the camera moved: bounds kept */
    EXPECT_EQ(0, compare_views(&fx, fx.view, ref, W, H, &covered));
    printf("    moved:  occluded %u (set %u clusters), phase 2 drew %u + %u\n", st.occluded, st.visible_set, st.hardware[1], st.compute[1]);

    /* Explicit clusters over the same spheres, compact this time: 4 x 4 tiles
       of each layer, through an index that orders the spheres tile by tile.
       The same image, and the cluster level now culls. */
    {
        const uint32_t NX = 48, NY = 32, NZ = 12;
        uint32_t* perm = malloc(d.n_sph * 4);
        uint32_t* off  = malloc((d.n_sph + 1) * 4);
        uint32_t ne = 0, nc = 0;
        for (uint32_t z = 0; z < NZ; ++z) for (uint32_t ty = 0; ty < NY; ty += 4) for (uint32_t tx = 0; tx < NX; tx += 4) {
            off[nc++] = ne;
            for (uint32_t y = ty; y < ty + 4; ++y) for (uint32_t x = tx; x < tx + 4; ++x) perm[ne++] = (z * NY + y) * NX + x;
        }
        off[nc] = ne;
        md_gpu_addr_t C = f_buf(&fx, off, (nc + 1) * 4);
        md_gpu_addr_t I = f_buf(&fx, perm, ne * 4);
        md_render_batch_t bc[2] = { d.b[0], d.b[1] };
        bc[0].index          = I;
        bc[0].cluster_offset = C;
        bc[0].cluster_count  = nc;
        f.batches = bc;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));     /* new clusters: a refit, the set cleared */
        f.content[MD_RENDER_CONTENT_GEOMETRY]++;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));     /* the set: what the first drew */
        f.content[MD_RENDER_CONTENT_GEOMETRY]++;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));     /* the set: what is visible */
        md_gpu_stream_sync(fx.gfx);
        ASSERT_TRUE(md_render_view_stats(fx.view, &st));
        EXPECT_EQ(nc + (d.n_cap + 63) / 64, st.clusters);
        EXPECT_GT(st.clusters_occluded, nc / 5);           /* a quarter are outside; of the rest, the layers behind the wall */
        EXPECT_EQ(st.elements, (uint64_t)st.hidden + st.outside + st.occluded + st.hardware[0] + st.hardware[1] + st.compute[0] + st.compute[1]);
        EXPECT_EQ(0, compare_views_ex(&fx, fx.view, ref, W, H, &covered, true));
        printf("    tiles:  clusters %u, expanded %u + %u, occluded %u; elements occluded %u\n", st.clusters,
               st.clusters_expanded[0], st.clusters_expanded[1], st.clusters_occluded, st.occluded);
        f.batches = d.b;
        free(off);
        free(perm);
    }

    /* Every element tested for occlusion, the tiny ones too (md_render
       leaves those up to 2 px to its depth test by default): the same image.
       The elements tested are phase 2's, of clusters the set did not hold:
       here, after three rasters still, a step aside (few, of these rows). */
    {
        md_render_debug_occlusion(0.0f);
        md_render_view_t vo = md_render_view_create(fx.r, "every element tested");
        md_render_frame_t fo = frame_of(W, H, make_camera(&c), d.b, 2);
        md_render_debug_view(vo, 0, 4.0f);
        for (int k = 0; k < 3; ++k) {
            fo.content[MD_RENDER_CONTENT_GEOMETRY]++;
            ASSERT_TRUE(md_render_view_draw(fx.gfx, vo, &fo, NULL));
        }
        fo.camera = moved;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, vo, &fo, NULL));
        md_gpu_stream_sync(fx.gfx);
        md_render_stats_t so;
        ASSERT_TRUE(md_render_view_stats(vo, &so));
        EXPECT_EQ(so.elements, (uint64_t)so.hidden + so.outside + so.occluded + so.hardware[0] + so.hardware[1] + so.compute[0] + so.compute[1]);
        md_render_view_t ro = md_render_view_create(fx.r, "its reference");
        md_render_frame_t fro = fo;
        md_render_debug_view(ro, MD_RENDER_DEBUG_NO_OCCLUSION | MD_RENDER_DEBUG_NO_COMPUTE_RASTER, 0.0f);
        ASSERT_TRUE(md_render_view_draw(fx.gfx, ro, &fro, NULL));
        EXPECT_EQ(0, compare_views(&fx, vo, ro, W, H, &covered));
        md_render_view_destroy(fx.gfx, vo);
        md_render_view_destroy(fx.gfx, ro);
        md_render_debug_occlusion(2.0f);
    }

    /* Jittered: the compute raster tests only the pixels the jittered shape
       can reach, so check it against the hardware raster sample by sample */
    {
        md_render_view_t vj = md_render_view_create(fx.r, "jittered");
        md_render_view_t rj = md_render_view_create(fx.r, "jittered reference");
        md_render_frame_t fj = frame_of(W, H, make_camera(&c), d.b, 2);
        fj.jitter = MD_RENDER_JITTER_ALWAYS;
        md_render_debug_view(vj, 0, 4.0f);
        md_render_frame_t fjr = fj;
        md_render_debug_view(rj, MD_RENDER_DEBUG_NO_OCCLUSION | MD_RENDER_DEBUG_NO_COMPUTE_RASTER, 0.0f);
        for (int k = 0; k < 5; ++k) {
            ASSERT_TRUE(md_render_view_draw(fx.gfx, vj, &fj, NULL));
            ASSERT_TRUE(md_render_view_draw(fx.gfx, rj, &fjr, NULL));
            EXPECT_EQ(0, compare_views(&fx, vj, rj, W, H, &covered));
        }
        md_render_view_destroy(fx.gfx, vj);
        md_render_view_destroy(fx.gfx, rj);
    }

    /* Selection after culling: the state cull (phase 3) follows a change of
       the bits without a raster, hidden ones included */
    uint32_t words = (d.n_sph + 31) / 32;
    uint32_t* sel = calloc(words, 4);
    const uint32_t deep = d.n_sph - 1;                      /* back of the stack: hidden */
    sel[deep / 32] |= 1u << (deep % 32);
    md_gpu_addr_t S = f_buf(&fx, NULL, words * 32);
    md_gpu_memset(fx.gfx, S, 0, words * 32);
    d.b[0].points.marks.data = S;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));   /* the address is geometry: a raster */
    f_marks_upload(&fx, S, sel, NULL, words * 32);
    f.content[MD_RENDER_CONTENT_STATE]++;
    md_render_status_t rs;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, &rs));
    EXPECT_EQ(MD_RENDER_WORK_MASK, rs.work);
    uint32_t* m = malloc(W * H * 4);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).mask, m, W * H * 4));
    int anywhere = 0, visible = 0;
    for (uint32_t i = 0; i < W * H; ++i) { if (m[i] & 0x0000FF00u) anywhere++; if (m[i] & 0xFFu) visible++; }
    EXPECT_GT(anywhere, 0);
    EXPECT_LE(visible, anywhere);
    free(m); free(sel);
    md_render_view_destroy(fx.gfx, ref);
    f_close(&fx);
}

/* Occlusion under a jitter (TAA): rasters that differ only by their subpixel
   offset sample the pixels elsewhere, so an element at the edge of
   visibility is seen at some offsets and not at others. Phase 1 draws the
   visible set, which keeps such an element (and cluster) vis_keep (4)
   rasters: once a still view has had every offset of its 4-offset sequence,
   phase 1 draws everything and phase 2 nothing (but test the set's other
   elements). After a sequence, a view moved here culls exactly as one that
   was always here. */
typedef struct slab_t { md_render_batch_t b; uint32_t n, nc; } slab_t;

/* a slab of NX x NY x NZ overlapping spheres about 3 px across, in clusters of
   4 x 4 x 2 */
/* clusters of CX x CY x CZ spheres (dividing 64, 48, 32) */
static void slab_scene_clusters(fix_t* fx, slab_t* sl, int CX, int CY, int CZ) {
    enum { NX = 64, NY = 48, NZ = 32 };
    const uint32_t n = NX * NY * NZ;
    float* pos = malloc(n * 12);
    float* rad = malloc(n * 4);
    uint32_t seed = 777;
    #define RND() ((seed = seed * 1664525u + 1013904223u) >> 8) / 16777216.0f
    for (int z = 0, i = 0; z < NZ; ++z) for (int y = 0; y < NY; ++y) for (int x = 0; x < NX; ++x, ++i) {
        pos[3 * i + 0] = (x - NX / 2) * 0.25f + RND() * 0.12f;
        pos[3 * i + 1] = (y - NY / 2) * 0.25f + RND() * 0.12f;
        pos[3 * i + 2] = -20.0f - z * 0.25f - RND() * 0.12f;
        rad[i] = 0.17f;
    }
    #undef RND
    uint32_t* perm = malloc(n * 4);
    uint32_t* off  = malloc((n + 1) * 4);
    uint32_t ne = 0, nc = 0;
    for (int tz = 0; tz < NZ; tz += CZ) for (int ty = 0; ty < NY; ty += CY) for (int tx = 0; tx < NX; tx += CX) {
        off[nc++] = ne;
        for (int z = tz; z < tz + CZ; ++z) for (int y = ty; y < ty + CY; ++y) for (int x = tx; x < tx + CX; ++x) perm[ne++] = (z * NY + y) * NX + x;
    }
    off[nc] = ne;
    memset(&sl->b, 0, sizeof(sl->b));
    sl->b.key = 1; sl->b.kind = MD_RENDER_SPHERES; sl->b.count = n; sl->b.points.count = n;
    sl->b.points.position = f_buf(fx, pos, n * 12);
    sl->b.points.radius   = f_buf(fx, rad, n * 4);
    sl->b.style.spheres.radius_scale = 1.0f;
    sl->b.index          = f_buf(fx, perm, n * 4);
    sl->b.cluster_offset = f_buf(fx, off, (nc + 1) * 4);
    sl->b.cluster_count  = nc;
    sl->n  = n;
    sl->nc = nc;
    free(pos); free(rad); free(perm); free(off);
}

static void slab_scene(fix_t* fx, slab_t* sl) { slab_scene_clusters(fx, sl, 4, 4, 2); }

static void jitter_k(md_render_frame_t* f, int k) {     /* a sequence of 4 offsets */
    f->jitter_offset[0] = (k & 1) ? 0.37f : -0.41f;
    f->jitter_offset[1] = (k & 2) ? 0.29f : -0.33f;
}

static bool raster_stats(fix_t* fx, md_render_view_t v, const md_render_frame_t* f, md_render_stats_t* st) {
    if (!md_render_view_draw(fx->gfx, v, f, NULL)) return false;
    md_gpu_stream_sync(fx->gfx);
    return md_render_view_stats(v, st);
}

UTEST(render, occlusion_under_jitter) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 320, H = 240;
    cam_t c = { .tan_half = 0.6f, .aspect = (float)W / H, .n = 0.1f };
    slab_t sl;
    slab_scene(&fx, &sl);
    md_render_camera_t aside = make_camera(&c);
    aside.view[12] = 6.0f;          /* the slab off to the right: the left of the pyramid empty */

    md_render_view_t v = md_render_view_create(fx.r, "jittered");
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &sl.b, 1);
    f.jitter = MD_RENDER_JITTER_GIVEN;
    md_render_stats_t st;
    uint32_t phase2 = 0;
    for (int k = 0; k < 16; ++k) {
        jitter_k(&f, k);
        ASSERT_TRUE(raster_stats(&fx, v, &f, &st));
        EXPECT_EQ((uint32_t)k + 1, st.raster);
        EXPECT_EQ(st.elements, (uint64_t)st.hidden + st.outside + st.occluded + st.hardware[0] + st.hardware[1] + st.compute[0] + st.compute[1]);
        if (k >= 8) phase2 += st.hardware[1] + st.compute[1];      /* every offset of the sequence seen twice */
    }
    EXPECT_EQ(0u, phase2);
    EXPECT_GT(st.occluded, sl.n * 3 / 4);
    EXPECT_GT(st.clusters_occluded, sl.nc / 2);
    printf("    still: occluded %u (set %u clusters), drawn %u + %u, clusters expanded %u + %u, occluded %u\n", st.occluded, st.visible_set,
           st.hardware[0] + st.compute[0], st.hardware[1] + st.compute[1], st.clusters_expanded[0], st.clusters_expanded[1], st.clusters_occluded);

    /* the same image as without culling, at the same offset */
    md_render_view_t ref = md_render_view_create(fx.r, "no culling");
    md_render_debug_view(ref, MD_RENDER_DEBUG_NO_OCCLUSION | MD_RENDER_DEBUG_NO_COMPUTE_RASTER, 0.0f);
    md_render_frame_t fr = f;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));
    int covered = 0;
    EXPECT_EQ(0, compare_views(&fx, v, ref, W, H, &covered));
    EXPECT_GT(covered, (int)(W * H / 4));

    /* From aside to here: a view that was aside, and one always here, after
       a sequence the same */
    md_render_view_t moved = md_render_view_create(fx.r, "moved");
    md_render_view_t here  = md_render_view_create(fx.r, "here");
    md_render_frame_t fa = f;
    fa.camera = aside;
    for (int k = 0; k < 4; ++k) { jitter_k(&fa, k); ASSERT_TRUE(raster_stats(&fx, moved, &fa, &st)); }
    md_render_stats_t sm, sh;
    for (int k = 0; k < 16; ++k) {                 /* past the set's keep of what it no longer sees (VIS_KEEP) */
        jitter_k(&f, k);
        ASSERT_TRUE(raster_stats(&fx, moved, &f, &sm));
        ASSERT_TRUE(raster_stats(&fx, here, &f, &sh));
    }
    EXPECT_EQ(sh.occluded, sm.occluded);
    EXPECT_EQ(sh.visible_set, sm.visible_set);
    EXPECT_EQ(sh.hardware[0] + sh.compute[0], sm.hardware[0] + sm.compute[0]);
    EXPECT_EQ(0u, sm.hardware[1] + sm.compute[1]);
    EXPECT_EQ(sh.clusters_expanded[0], sm.clusters_expanded[0]);
    fr = f;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));
    EXPECT_EQ(0, compare_views(&fx, moved, ref, W, H, &covered));

    md_render_view_destroy(fx.gfx, here);
    md_render_view_destroy(fx.gfx, moved);
    md_render_view_destroy(fx.gfx, ref);
    md_render_view_destroy(fx.gfx, v);
    f_close(&fx);
}

/* Copies (batch.copy): instance c * transform_count + m drawn with copy[c] * transform[m], its attribute offset and
   coordinate set m's. Spheres and capsules of a molecule, 10 instances in 6 rotated copies (the copies shared by the
   two batches), each instance its own colours (attr_offset) and every other one a second conformation (coord_set),
   and spheres without transforms of their own in the copies (the copies their transforms, no product):
   as the same 60 instances given expanded, their transforms the products, their offsets and sets repeated per copy,
   to the pixel (ids, depth, colour), under jitter and with the copies moving (motion, to a 1e-3 px). */
static float half_to_float(uint32_t h);
static void mat_mul_cm(float* out, const float* a, const float* b) {
    for (int j = 0; j < 4; ++j) for (int i = 0; i < 4; ++i)
        out[4 * j + i] = a[i] * b[4 * j] + a[4 + i] * b[4 * j + 1] + a[8 + i] * b[4 * j + 2] + a[12 + i] * b[4 * j + 3];
}

UTEST(render, copies_as_expanded) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    enum { MN = 64, NM = 10, NC = 6, NE = NM * NC };
    const uint32_t W = 256, H = 192;
    cam_t c = { .tan_half = 0.6f, .aspect = (float)W / H, .n = 0.1f };
    float pos0[MN * 3], pos1[MN * 3];
    uint32_t col[NM * MN], idx[2 * (MN - 1)];
    for (uint32_t i = 0; i < MN; ++i) {
        pos0[3 * i + 0] = 0.35f * (float)(i % 4); pos0[3 * i + 1] = 0.35f * (float)((i / 4) % 4); pos0[3 * i + 2] = 0.35f * (float)(i / 16);
        pos1[3 * i + 0] = pos0[3 * i + 0] * 1.3f; pos1[3 * i + 1] = pos0[3 * i + 1] - 0.2f; pos1[3 * i + 2] = pos0[3 * i + 2] * 0.8f;
    }
    for (uint32_t i = 0; i < NM * MN; ++i) col[i] = 0xFF000000u | (0x1F3B57u * (i / MN + 1)) ^ (i % MN) * 0x030201u;
    for (uint32_t i = 0; i + 1 < MN; ++i) { idx[2 * i] = i; idx[2 * i + 1] = i + 1; }
    float mol[NM * 16], cp[NC * 16], ex[NE * 16];
    uint32_t offs[NM], sets[NM], ex_offs[NE], ex_sets[NE];
    for (uint32_t m = 0; m < NM; ++m) {
        float* x = mol + 16 * m;
        memset(x, 0, 64);
        const float a = 0.7f * (float)m;
        x[0] = cosf(a); x[2] = -sinf(a); x[5] = 1.0f; x[8] = sinf(a); x[10] = cosf(a); x[15] = 1.0f;
        x[12] = -6.0f + 3.0f * (float)(m % 5); x[13] = -2.0f + 3.0f * (float)(m / 5); x[14] = 0.0f;
        offs[m] = m * MN; sets[m] = m & 1u;
    }
    md_gpu_addr_t base[2] = { f_buf(&fx, pos0, sizeof(pos0)), f_buf(&fx, pos1, sizeof(pos1)) };
    md_gpu_addr_t off_buf = f_buf(&fx, offs, sizeof(offs));
    md_render_batch_t bb[3] = {0};
    for (int k = 0; k < 2; ++k) {
        md_render_batch_t* b = &bb[k];
        b->key = 1 + k; b->points.count = MN; b->points.position = base[0]; b->points.attr_count = NM * MN;
        b->points.color.data = f_buf(&fx, col, sizeof(col));
        b->transform = mol; b->transform_count = NM;
        b->attr_offset = off_buf;
        b->coord_set = sets; b->coord_set_base = base; b->coord_set_count = 2; b->coord_set_bytes = sizeof(pos0);
        b->copy = cp; b->copy_count = NC;
    }
    bb[0].kind = MD_RENDER_SPHERES; bb[0].count = MN; bb[0].style.spheres.radius_add = 0.2f;
    bb[1].kind = MD_RENDER_CAPSULES; bb[1].count = MN - 1; bb[1].index = f_buf(&fx, idx, sizeof(idx)); bb[1].style.capsules.radius = 0.08f;
    /* and spheres of no transforms of their own: the copies their transforms */
    bb[2].key = 3; bb[2].kind = MD_RENDER_SPHERES; bb[2].count = MN; bb[2].points.count = MN; bb[2].points.position = base[1];
    bb[2].points.color.data = f_buf(&fx, col, sizeof(col)); bb[2].style.spheres.radius_add = 0.12f;
    bb[2].copy = cp; bb[2].copy_count = NC;
    md_render_batch_t be[3] = { bb[0], bb[1], bb[2] };
    md_gpu_addr_t ex_off_buf = 0;
    md_render_view_t vw[2] = { md_render_view_create(fx.r, "copies"), md_render_view_create(fx.r, "expanded") };
    uint32_t* ia = malloc(W * H * 8); uint32_t* ib = malloc(W * H * 8);
    uint32_t* ca = malloc(W * H * 4); uint32_t* cb = malloc(W * H * 4);
    uint16_t* ma = malloc(W * H * 4); uint16_t* mb = malloc(W * H * 4);
    int bad_id = 0, bad_col = 0, bad_motion = 0, covered = 0;
    for (int k = 0; k < 10; ++k) {
        for (uint32_t ci = 0; ci < NC; ++ci) {       /* moving from raster 6 on */
            float* x = cp + 16 * ci;
            memset(x, 0, 64);
            const float a = 0.5f * (float)ci + (k >= 6 ? 0.02f * (float)k : 0.0f);
            x[0] = cosf(a); x[1] = sinf(a); x[4] = -sinf(a); x[5] = cosf(a); x[10] = 1.0f; x[15] = 1.0f;
            x[12] = 0.5f * (float)ci; x[13] = -0.3f * (float)ci; x[14] = -22.0f - 2.0f * (float)ci;
        }
        for (uint32_t ci = 0; ci < NC; ++ci) for (uint32_t m = 0; m < NM; ++m) {
            mat_mul_cm(ex + 16 * (ci * NM + m), cp + 16 * ci, mol + 16 * m);
            ex_offs[ci * NM + m] = offs[m]; ex_sets[ci * NM + m] = sets[m];
        }
        if (!ex_off_buf) ex_off_buf = f_buf(&fx, ex_offs, sizeof(ex_offs));
        for (int j = 0; j < 2; ++j) {
            be[j].transform = ex; be[j].transform_count = NE; be[j].copy = NULL; be[j].copy_count = 0;
            be[j].attr_offset = ex_off_buf; be[j].coord_set = ex_sets;
        }
        be[2].transform = cp; be[2].transform_count = NC; be[2].copy = NULL; be[2].copy_count = 0;
        md_render_frame_t f[2] = { frame_of(W, H, make_camera(&c), bb, 3), frame_of(W, H, make_camera(&c), be, 3) };
        for (int m = 0; m < 2; ++m) {
            f[m].jitter = MD_RENDER_JITTER_GIVEN;
            jitter_k(&f[m], k);
            ASSERT_TRUE(md_render_view_draw(fx.gfx, vw[m], &f[m], NULL));
        }
        /* the ids equal; the depths within a few float steps: the copies' transforms composed on the GPU and the
           expanded ones on the CPU (mat_mul_cm) round apart. An RTX 3080's differed in up to 165 pixels a raster, at
           most 9.7e-7 of the depth (14 float steps, the moving copies' rasters); 4e-6 is four times that */
        bad_id += compare_views_tol(&fx, vw[0], vw[1], W, H, &covered, false, 4e-6) != 0;
        ASSERT_TRUE(f_read(&fx, md_render_view_targets(vw[0]).color, ca, W * H * 4) && f_read(&fx, md_render_view_targets(vw[1]).color, cb, W * H * 4));
        bad_col += memcmp(ca, cb, W * H * 4) != 0;
        ASSERT_TRUE(f_read(&fx, md_render_view_targets(vw[0]).motion, ma, W * H * 4) && f_read(&fx, md_render_view_targets(vw[1]).motion, mb, W * H * 4));
        float worst = 0.0f, most = 0.0f;
        for (uint32_t i = 0; i < 2 * W * H; ++i) {
            const float d = fabsf(half_to_float(ma[i]) - half_to_float(mb[i]));
            if (d > worst) worst = d;
            if (fabsf(half_to_float(ma[i])) > most) most = fabsf(half_to_float(ma[i]));
        }
        bad_motion += worst > 1e-3f;
        if (k == 9) { EXPECT_GT(most, 0.5f); }      /* the copies moved: motion */
    }
    EXPECT_GT(covered, (int)(W * H / 20));
    EXPECT_EQ(0, bad_id);
    EXPECT_EQ(0, bad_col);
    EXPECT_EQ(0, bad_motion);
    free(ia); free(ib); free(ca); free(cb); free(ma); free(mb);
    for (int m = 0; m < 2; ++m) md_render_view_destroy(fx.gfx, vw[m]);
    f_close(&fx);
}

/* The roots' cull: an instanced batch's instances culled whole before their clusters. Behind a wall of large
   spheres, 200 instances of a molecule of 128 spheres (two clusters), in a grid wider than the view: some outside,
   some behind the wall, some seen. Under jitter, with the roots' cull and without, each raster as the reference's
   (no occlusion) to the pixel, and every element's fate counted the same (outside and occluded together: a cluster
   of an occluded instance may be outside itself); then panning across, instances entering and leaving the view and
   the wall's shadow, each raster as the reference's. (The wall's spheres apart: two that meet tie where they meet.) */
UTEST(render, roots_cull_as_clusters) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 320, H = 240, WN = 81, MN = 128, NI = 200;
    cam_t c = { .tan_half = 0.6f, .aspect = (float)W / H, .n = 0.1f };
    float wpos[81 * 3], mpos[128 * 3];
    /* the wall in four layers by (x, y) parity, 1.6 apart in depth: no two of its spheres (1.5 across) meet, so no pixel
       is a tie between two at the same depth (spheres that meet tie along where they meet, whatever their depths;
       which wins there is the order they are drawn in, which the cull's phases change) */
    for (uint32_t i = 0; i < WN; ++i) {
        wpos[3 * i] = -4.0f + (float)(i % 9);
        wpos[3 * i + 1] = -4.0f + (float)(i / 9);
        wpos[3 * i + 2] = -6.0f - 1.6f * (float)((i % 9) % 2 + 2 * ((i / 9) % 2));
    }
    for (uint32_t i = 0; i < MN; ++i) {
        mpos[3 * i + 0] = 0.3f * (float)(i % 4);
        mpos[3 * i + 1] = 0.3f * (float)((i / 4) % 4);
        mpos[3 * i + 2] = 0.3f * (float)(i / 16);
    }
    float* xf = malloc((size_t)NI * 64);
    for (uint32_t k = 0; k < NI; ++k) {
        float* m = xf + 16 * k;
        memset(m, 0, 64);
        m[0] = m[5] = m[10] = m[15] = 1.0f;
        const uint32_t cc = k / 25, mm = k % 25;      /* in the copies' order (bc below): copy cc's instance mm */
        m[12] = -30.0f + 15.0f * (float)(cc % 4) + 3.0f * (float)(mm % 5);
        m[13] = -14.0f + 15.0f * (float)(cc / 4) + 3.0f * (float)(mm / 5);
        m[14] = -14.0f;
    }
    md_render_batch_t bb[2] = {0};
    bb[0].key = 1; bb[0].kind = MD_RENDER_SPHERES; bb[0].count = WN; bb[0].points.count = WN;
    bb[0].points.position = f_buf(&fx, wpos, sizeof(wpos));
    bb[0].style.spheres.radius_add = 0.75f;
    bb[0].color.mode = MD_RENDER_COLOR_UNIFORM; bb[0].color.uniform = 0xFF808080u;
    bb[1].key = 2; bb[1].kind = MD_RENDER_SPHERES; bb[1].count = MN; bb[1].points.count = MN;
    bb[1].points.position = f_buf(&fx, mpos, sizeof(mpos));
    bb[1].style.spheres.radius_add = 0.16f;
    bb[1].color.mode = MD_RENDER_COLOR_UNIFORM; bb[1].color.uniform = 0xFF3060C0u;
    bb[1].transform = xf; bb[1].transform_count = NI;
    /* the same 200 as 8 copies (4 x 2, 15 apart) of a block of 5 x 5 */
    float xm[25 * 16], xc[8 * 16];
    for (uint32_t k = 0; k < 25; ++k) {
        float* m = xm + 16 * k;
        memset(m, 0, 64); m[0] = m[5] = m[10] = m[15] = 1.0f;
        m[12] = 3.0f * (float)(k % 5); m[13] = 3.0f * (float)(k / 5);
    }
    for (uint32_t k = 0; k < 8; ++k) {
        float* m = xc + 16 * k;
        memset(m, 0, 64); m[0] = m[5] = m[10] = m[15] = 1.0f;
        m[12] = -30.0f + 15.0f * (float)(k % 4); m[13] = -14.0f + 15.0f * (float)(k / 4); m[14] = -14.0f;
    }
    md_render_batch_t bc[2] = { bb[0], bb[1] };
    bc[1].transform = xm; bc[1].transform_count = 25; bc[1].copy = xc; bc[1].copy_count = 8;
    md_render_frame_t f = frame_of(W, H, make_camera(&c), bb, 2);
    f.jitter = MD_RENDER_JITTER_GIVEN;
    md_render_view_t ref = md_render_view_create(fx.r, "reference");
    md_render_debug_view(ref, MD_RENDER_DEBUG_NO_OCCLUSION | MD_RENDER_DEBUG_NO_COMPUTE_RASTER, 0.0f);
    md_render_view_t vw[3] = { md_render_view_create(fx.r, "roots culled"), md_render_view_create(fx.r, "clusters alone"),
                               md_render_view_create(fx.r, "copies") };
    md_render_stats_t st[3];
    for (int k = 0; k < 12; ++k) {
        jitter_k(&f, k);
        for (int m = 0; m < 3; ++m) {
            md_render_debug_root_cull(m != 1);
            md_render_frame_t fm = f;
            if (m == 2) fm.batches = bc;
            ASSERT_TRUE(raster_stats(&fx, vw[m], &fm, &st[m]));
            EXPECT_EQ(st[m].elements, (uint64_t)st[m].hidden + st[m].outside + st[m].occluded + st[m].hardware[0] + st[m].hardware[1] + st[m].compute[0] + st[m].compute[1]);
        }
        md_render_debug_root_cull(true);
        md_render_frame_t fr = f;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));
        int covered = 0;
        for (int m = 0; m < 3; ++m) EXPECT_EQ(0, compare_views(&fx, vw[m], ref, W, H, &covered));
        EXPECT_GT(covered, (int)(W * H / 8));
        for (int m = 1; m < 3; ++m) {
            EXPECT_EQ(st[m].outside + st[m].occluded, st[0].outside + st[0].occluded);
            EXPECT_EQ(st[m].hardware[0] + st[m].hardware[1] + st[m].compute[0] + st[m].compute[1],
                      st[0].hardware[0] + st[0].hardware[1] + st[0].compute[0] + st[0].compute[1]);
        }
    }
    printf("    roots culled: outside %u, occluded %u, drawn %u; clusters alone: outside %u, occluded %u; copies: outside %u, occluded %u\n",
           st[0].outside, st[0].occluded, st[0].hardware[0] + st[0].hardware[1] + st[0].compute[0] + st[0].compute[1], st[1].outside, st[1].occluded,
           st[2].outside, st[2].occluded);
    EXPECT_GT(st[0].outside, MN * NI / 4);
    EXPECT_GT(st[0].occluded, MN * 4);
    /* panning across: instances coming into view and leaving it, from behind the wall and out from it; each raster
       as the reference's */
    int bad = 0;
    for (int k = 0; k < 40; ++k) {
        jitter_k(&f, k);
        f.camera.view[12] = -12.0f + 0.6f * (float)k;
        f.camera.view[13] = 0.15f * (float)(k % 7);
        for (int m = 0; m < 3; ++m) {
            md_render_debug_root_cull(m != 1);
            md_render_frame_t fm = f;
            if (m == 2) fm.batches = bc;
            ASSERT_TRUE(raster_stats(&fx, vw[m], &fm, &st[m]));
        }
        md_render_debug_root_cull(true);
        md_render_frame_t fr = f;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));
        int covered = 0;
        for (int m = 0; m < 3; ++m) bad += compare_views(&fx, vw[m], ref, W, H, &covered) != 0;
    }
    EXPECT_EQ(0, bad);
    for (int m = 0; m < 3; ++m) md_render_view_destroy(fx.gfx, vw[m]);
    md_render_view_destroy(fx.gfx, ref);
    free(xf);
    f_close(&fx);
}

/* Clusters small on screen (cluster_small) drawn whole by the compute
   raster (raster_clusters): the slab farther off, its spheres 2 to 2.5 px
   across, so that each is tested for occlusion too (above occl_min_px),
   seen from a camera stepping sideways under jitter. Each raster is the
   reference's (no culling, no compute raster) to the pixel; its clusters
   go to the compute raster as blocks, all but a few never expanded into
   elements; phase 2 has blocks (clusters occluded before, or phase 1's
   blocks with an element occluded), and every element is counted once. */
/* Many instances (a template's molecules: groups of 64 culled whole, COPY_GROUPS), given shuffled, in layers that
   hide each other:
   the same depths and ids as drawn without culling, the camera moving, then the instances' transforms changed in
   place: a group outside the view brought into it (the groups' bounds kept between rasters must be made again) */
UTEST(render, instance_groups) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 320, H = 240;
    enum { NX = 16, NY = 16, NZ = 4, NL = NX * NY * NZ, NI = NL + 64 };    /* the last group's off to the side */
    cam_t c = { .tan_half = 0.6f, .aspect = (float)W / H, .n = 0.1f };
    float pos[4][3] = { { 0, 0, 0 }, { 0.3f, 0, 0 }, { 0, 0.3f, 0 }, { 0.3f, 0.3f, 0 } };
    uint32_t off[2] = { 0, 4 };
    md_render_batch_t b = {0};
    b.key = 1; b.kind = MD_RENDER_SPHERES; b.count = 4; b.points.count = 4;
    b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.style.spheres.radius_add = 0.3f;
    b.cluster_offset = f_buf(&fx, off, sizeof(off));
    b.cluster_count  = 1;
    b.color.mode = MD_RENDER_COLOR_UNIFORM;
    b.color.uniform = 0xFF8080FFu;
    float* xf = malloc(sizeof(float) * 16 * NI);
    for (int z = 0, i = 0; z < NZ; ++z) for (int y = 0; y < NY; ++y) for (int x = 0; x < NX; ++x, ++i) {
        float* m = xf + 16 * i;
        memset(m, 0, 64);
        m[0] = m[5] = m[10] = m[15] = 1.0f;
        m[12] = (x - NX / 2) * 0.7f; m[13] = (y - NY / 2) * 0.7f; m[14] = -20.0f - z * 0.7f;
    }
    for (int i = NL; i < NI; ++i) {
        float* m = xf + 16 * i;
        memset(m, 0, 64);
        m[0] = m[5] = m[10] = m[15] = 1.0f;
        m[12] = 200.0f + (i - NL) % 8 * 0.7f; m[13] = (i - NL) / 8 * 0.7f; m[14] = -15.0f;
    }
    /* given shuffled: the groups near in space only in the grid's order (inst_grid); the moved ones by their place */
    uint32_t* at = malloc(sizeof(uint32_t) * NI);
    for (uint32_t i = 0; i < NI; ++i) at[i] = i;
    uint32_t seed = 4711;
    for (uint32_t i = NI - 1; i > 0; --i) {
        seed = seed * 1664525u + 1013904223u;
        const uint32_t j = (seed >> 8) % (i + 1), t = at[i]; at[i] = at[j]; at[j] = t;
    }
    float* sh = malloc(sizeof(float) * 16 * NI);
    for (uint32_t i = 0; i < NI; ++i) memcpy(sh + 16 * at[i], xf + 16 * i, 64);
    b.transform = sh;
    b.transform_count = NI;
    md_render_view_t v   = md_render_view_create(fx.r, "groups");
    md_render_view_t ref = md_render_view_create(fx.r, "no culling");
    md_render_debug_view(ref, MD_RENDER_DEBUG_NO_OCCLUSION | MD_RENDER_DEBUG_NO_COMPUTE_RASTER, 0.0f);
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &b, 1);
    f.jitter = MD_RENDER_JITTER_GIVEN;
    md_render_stats_t st;
    uint64_t occluded = 0;
    for (int k = 0; k < 12; ++k) {
        f.camera = make_camera(&c);
        f.camera.view[12] = 0.4f * (float)(k / 3);
        if (k == 8 || k == 10) {    /* the group outside brought before the others, then out again */
            const float dx = k == 8 ? -202.0f : 202.0f;
            for (int i = NL; i < NI; ++i) sh[16 * at[i] + 12] += dx;
        }
        jitter_k(&f, k);
        f.time = k;
        ASSERT_TRUE(raster_stats(&fx, v, &f, &st));
        occluded += st.occluded;
        md_render_frame_t fr = f;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));
        int covered = 0;
        EXPECT_EQ(0, compare_views(&fx, v, ref, W, H, &covered));
        EXPECT_GT(covered, (int)(W * H / 8));
    }
    EXPECT_GT(occluded, (uint64_t)NI);
    md_render_view_destroy(fx.gfx, ref);
    md_render_view_destroy(fx.gfx, v);
    free(xf); free(sh); free(at);
    f_close(&fx);
}

/* Clusters of 4 spheres small on screen (Lists.crt: 8 blocks to a group): the same depths and ids as drawn without
   culling or the compute raster, moving (phase 2's retests, the visible set) and still */
UTEST(render, small_clusters_tiny) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_gpu_device_info_t info;
    md_gpu_device_info(fx.dev, &info);
    if (!info.atomic_int64_min_max) UTEST_SKIP("no 64-bit atomics: no compute raster");
    const uint32_t W = 320, H = 240;
    cam_t c = { .tan_half = 0.6f, .aspect = (float)W / H, .n = 0.1f };
    slab_t sl;
    slab_scene_clusters(&fx, &sl, 2, 2, 1);
    md_render_view_t v   = md_render_view_create(fx.r, "tiny blocks");
    md_render_view_t ref = md_render_view_create(fx.r, "no culling");
    md_render_debug_view(ref, MD_RENDER_DEBUG_NO_OCCLUSION | MD_RENDER_DEBUG_NO_COMPUTE_RASTER, 0.0f);
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &sl.b, 1);
    f.jitter = MD_RENDER_JITTER_GIVEN;
    uint64_t blocks = 0, drawn = 0;
    md_render_stats_t st;
    for (int k = 0; k < 10; ++k) {
        f.camera = make_camera(&c);
        f.camera.view[14] -= 7.0f + (k < 8 ? 0.0f : 6.0f);
        f.camera.view[12] = 0.35f * (float)((k < 8 ? k : 7) / 3);
        jitter_k(&f, k);
        f.time = k;
        ASSERT_TRUE(raster_stats(&fx, v, &f, &st));
        EXPECT_EQ(st.elements, (uint64_t)st.hidden + st.outside + st.occluded + st.faded + st.hardware[0] + st.hardware[1] + st.compute[0] + st.compute[1]);
        blocks += st.blocks[0] + st.blocks[1];
        drawn  += st.compute[0] + st.compute[1];
        md_render_frame_t fr = f;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));
        int covered = 0;
        EXPECT_EQ(0, compare_views(&fx, v, ref, W, H, &covered));
        EXPECT_GT(covered, (int)(W * H / 16));      /* the farther two: the slab smaller */
    }
    printf("    over 10 rasters: blocks %llu (clusters %u a raster), drawn in compute %llu\n", (unsigned long long)blocks, sl.nc, (unsigned long long)drawn);
    EXPECT_GT(blocks, (uint64_t)sl.nc);
    EXPECT_GT(drawn, (uint64_t)sl.n);
    md_render_view_destroy(fx.gfx, ref);
    md_render_view_destroy(fx.gfx, v);
    f_close(&fx);
}

UTEST(render, small_clusters_whole) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_gpu_device_info_t info;
    md_gpu_device_info(fx.dev, &info);
    if (!info.atomic_int64_min_max) UTEST_SKIP("no 64-bit atomics: no compute raster");
    const uint32_t W = 320, H = 240;
    cam_t c = { .tan_half = 0.6f, .aspect = (float)W / H, .n = 0.1f };
    slab_t sl;
    slab_scene(&fx, &sl);
    md_render_view_t v   = md_render_view_create(fx.r, "blocks");
    md_render_view_t ref = md_render_view_create(fx.r, "no culling");
    md_render_debug_view(ref, MD_RENDER_DEBUG_NO_OCCLUSION | MD_RENDER_DEBUG_NO_COMPUTE_RASTER, 0.0f);
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &sl.b, 1);
    f.jitter = MD_RENDER_JITTER_GIVEN;
    uint64_t blocks[2] = { 0, 0 }, expanded = 0, drawn = 0, occluded = 0;
    md_render_stats_t st;
    for (int k = 0; k < 12; ++k) {
        f.camera = make_camera(&c);
        f.camera.view[14] -= 7.0f;                      /* 27 to 35 away */
        f.camera.view[12] = 0.35f * (float)(k / 4);     /* a step sideways every fourth */
        jitter_k(&f, k);
        f.time = k;
        ASSERT_TRUE(raster_stats(&fx, v, &f, &st));
        EXPECT_EQ(st.elements, (uint64_t)st.hidden + st.outside + st.occluded + st.faded + st.hardware[0] + st.hardware[1] + st.compute[0] + st.compute[1]);
        blocks[0] += st.blocks[0];
        blocks[1] += st.blocks[1];
        expanded  += st.clusters_expanded[0] + st.clusters_expanded[1];
        drawn     += st.compute[0] + st.compute[1];
        occluded  += st.occluded;
        md_render_frame_t fr = f;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));
        int covered = 0;
        EXPECT_EQ(0, compare_views(&fx, v, ref, W, H, &covered));
        EXPECT_GT(covered, (int)(W * H / 8));
    }
    printf("    over 12 rasters: blocks %llu + %llu, clusters expanded %llu (of %u a raster), drawn in compute %llu, occluded %llu\n",
           (unsigned long long)blocks[0], (unsigned long long)blocks[1], (unsigned long long)expanded, sl.nc,
           (unsigned long long)drawn, (unsigned long long)occluded);
    EXPECT_GT(blocks[0], (uint64_t)sl.nc);
    EXPECT_GT(blocks[1], 0ull);
    EXPECT_LT(expanded, (uint64_t)sl.nc);
    EXPECT_GT(occluded, (uint64_t)sl.n);

    /* Farther still, every sphere under occl_min_px (2 px): their clusters'
       elements are never tested, so a block of the set phase 1 drew whole
       has no retest, and a still view's phase 2 has no blocks */
    f.camera = make_camera(&c);
    f.camera.view[14] -= 25.0f;                         /* 45 to 53 away: 1.3 to 1.5 px */
    for (int k = 0; k < 8; ++k) {
        jitter_k(&f, k);
        f.time = 100 + k;
        ASSERT_TRUE(raster_stats(&fx, v, &f, &st));
    }
    printf("    far, still: blocks %u + %u, set %u\n", st.blocks[0], st.blocks[1], st.visible_set);
    EXPECT_GT(st.blocks[0], 0u);
    EXPECT_EQ(0u, st.blocks[1]);
    EXPECT_EQ(0u, st.hardware[1] + st.compute[1]);
    {
        md_render_frame_t fr = f;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));
        int covered = 0;
        EXPECT_EQ(0, compare_views(&fx, v, ref, W, H, &covered));
    }
    md_render_view_destroy(fx.gfx, ref);
    md_render_view_destroy(fx.gfx, v);
    f_close(&fx);
}

/* The cull lists sized from what a raster asked for, not the worst case
   (md_render_debug_list_floor: from 64 entries up): the first raster's
   lists lose entries and say so (dropped), the next draw rasterises again
   though nothing changed, sized for them, and draws what a view with lists
   for the worst case draws, in less list memory; then it rests. Three
   times at most: the clusters a list lost had no elements counted, which
   the next raster counts, and the visible set it then makes has entries
   of its own (phase 1's and the retests). */
UTEST(render, lists_overflow_recovers) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 320, H = 240;
    cam_t c = { .tan_half = 0.6f, .aspect = (float)W / H, .n = 0.1f };
    slab_t sl;
    slab_scene(&fx, &sl);
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &sl.b, 1);

    md_render_view_t ref = md_render_view_create(fx.r, "worst case");
    md_render_stats_t sr;
    ASSERT_TRUE(raster_stats(&fx, ref, &f, &sr));
    EXPECT_EQ(0u, (uint32_t)sr.dropped);

    md_render_debug_list_floor(64);
    md_render_view_t v = md_render_view_create(fx.r, "sized");
    md_render_status_t status;
    md_render_stats_t st;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, v, &f, &status));
    md_gpu_stream_sync(fx.gfx);
    ASSERT_TRUE(md_render_view_stats(v, &st));
    EXPECT_GT(st.dropped, (uint64_t)1000);
    printf("    first raster: dropped %llu entries, lists %llu KB (worst case %llu KB)\n", (unsigned long long)st.dropped,
           (unsigned long long)(st.list_bytes >> 10), (unsigned long long)(sr.list_bytes >> 10));
    int rasters = 1;
    for (int k = 0; k < 4; ++k) {
        ASSERT_TRUE(md_render_view_draw(fx.gfx, v, &f, &status));
        md_gpu_stream_sync(fx.gfx);
        if (!(status.work & MD_RENDER_WORK_RASTER)) break;
        rasters++;
        ASSERT_TRUE(md_render_view_stats(v, &st));
    }
    EXPECT_GE(rasters, 2);
    EXPECT_LE(rasters, 4);
    EXPECT_EQ(0u, (uint32_t)st.dropped);
    EXPECT_LT(st.list_bytes, sr.list_bytes);
    printf("    then: %d rasters, dropped %llu, lists %llu KB\n", rasters, (unsigned long long)st.dropped, (unsigned long long)(st.list_bytes >> 10));
    int covered = 0;
    EXPECT_EQ(0, compare_views(&fx, v, ref, W, H, &covered));
    EXPECT_GT(covered, (int)(W * H / 4));

    /* Jittered from here, the visible set grown from 64 entries too: copied
       as it grows, not cleared (cleared, a raster takes every cluster on
       trial and asks for more again: the culling cycled), it settles, and
       phase 2 draws nothing */
    md_render_frame_t fj = f;
    fj.jitter = MD_RENDER_JITTER_GIVEN;
    uint32_t phase2 = 0, set_last = 0, set_changes = 0;
    for (int k = 0; k < 24; ++k) {                 /* past the set's keep (8) of what only the unjittered view saw */
        jitter_k(&fj, k);
        fj.time = 1 + k;
        ASSERT_TRUE(raster_stats(&fx, v, &fj, &st));
        if (k >= 16) phase2 += st.hardware[1] + st.compute[1];
        if (k >= 17) set_changes += st.visible_set != set_last;
        set_last = st.visible_set;
    }
    printf("    jittered: set %u, phase 2 drew %u over the last 8, the set changed %u times in 7\n", set_last, phase2, set_changes);
    EXPECT_EQ(0u, phase2);
    EXPECT_EQ(0u, set_changes);
    md_render_debug_list_floor(0);

    md_render_view_destroy(fx.gfx, v);
    md_render_view_destroy(fx.gfx, ref);
    f_close(&fx);
}

/* Radii from tables: six tables over seven batches (one read by two, one of
   600 entries), types past a table's end among them, small spheres for the compute raster and large ones for the hardware. They
   draw what float radii draw, to the bit; a sphere style that ignores radii
   (radius_scale 0, licorice's) draws what no radii do. */
UTEST(render, radius_tables_change_nothing) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_gpu_device_info_t info;
    md_gpu_device_info(fx.dev, &info);
    const uint32_t W = 160, H = 120;
    cam_t c = { .tan_half = 0.6f, .aspect = (float)W / H, .n = 0.1f };
    enum { NB = 7, PER = 48, NT = 6 };
    /* the last batch reads table 0 again */
    const uint32_t tsize[NT] = { 8, 600, 13, 5, 300, 7 };
    const uint32_t which[NB] = { 0, 1, 2, 3, 4, 5, 0 };
    float* table[NT];
    md_gpu_addr_t T[NT];
    uint32_t seed = 4711;
    #define RND() ((seed = seed * 1664525u + 1013904223u) >> 8) / 16777216.0f
    for (uint32_t t = 0; t < NT; ++t) {
        table[t] = malloc(tsize[t] * sizeof(float));
        for (uint32_t i = 0; i < tsize[t]; ++i) table[t][i] = 0.05f + 0.6f * RND() * RND();
        T[t] = f_buf(&fx, table[t], tsize[t] * sizeof(float));
    }
    md_render_batch_t bt[NB + 1], bf[NB + 1];         /* by table, by float radius; and one more, licorice's style */
    memset(bt, 0, sizeof(bt));
    memset(bf, 0, sizeof(bf));
    float pts[PER * 4], rad[PER];
    for (uint32_t k = 0; k <= NB; ++k) {
        const uint32_t t = which[k < NB ? k : 0];
        for (uint32_t i = 0; i < PER; ++i) {
            float z = -6.0f - 24.0f * RND();
            pts[4 * i + 0] = (RND() * 2.0f - 1.0f) * 0.55f * -z * c.aspect;
            pts[4 * i + 1] = (RND() * 2.0f - 1.0f) * 0.55f * -z;
            pts[4 * i + 2] = z;
            uint32_t type = i % 11 == 10 ? tsize[t] + i : (uint32_t)(RND() * tsize[t]) % tsize[t];   /* some past the end: radius 0 */
            memcpy(&pts[4 * i + 3], &type, 4);
            rad[i] = type < tsize[t] ? table[t][type] : 0.0f;
        }
        md_gpu_addr_t P = f_buf(&fx, pts, sizeof(pts));
        md_render_batch_t b = {0};
        b.key = 10 + k; b.kind = MD_RENDER_SPHERES; b.count = PER; b.points.count = PER;
        b.points.position = P; b.points.stride = 16;
        b.style.spheres.radius_scale = 1.0f;
        bt[k] = bf[k] = b;
        bt[k].points.radius = P + 12; bt[k].points.radius_stride = 16;
        bt[k].points.radius_table = T[t]; bt[k].points.radius_table_count = tsize[t];
        if (k < NB) {
            bf[k].points.radius = f_buf(&fx, rad, sizeof(rad));
        } else {
            bt[k].style.spheres.radius_scale = bf[k].style.spheres.radius_scale = 0.0f;
            bt[k].style.spheres.radius_add   = bf[k].style.spheres.radius_add   = 0.12f;
        }
    }
    #undef RND

    md_render_view_t ref = md_render_view_create(fx.r, "float radii");
    md_render_frame_t fr = frame_of(W, H, make_camera(&c), bf, NB + 1);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));

    md_render_frame_t f = frame_of(W, H, make_camera(&c), bt, NB + 1);
    md_render_stats_t st;
    int covered = 0;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_gpu_stream_sync(fx.gfx);
    ASSERT_TRUE(md_render_view_stats(fx.view, &st));
    EXPECT_GT(st.hardware[0] + st.hardware[1], 0u);
    if (info.atomic_int64_min_max) EXPECT_GT(st.compute[0] + st.compute[1], 0u);
    EXPECT_EQ(0, compare_views(&fx, fx.view, ref, W, H, &covered));
    EXPECT_GT(covered, (int)(W * H / 20));
    /* again, the positions announced as changed: a refit, and phase 1
       against the first raster's pyramid */
    f.content[MD_RENDER_CONTENT_GEOMETRY]++;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    EXPECT_EQ(0, compare_views(&fx, fx.view, ref, W, H, &covered));
    printf("    %u spheres in %u batches, %u tables: %d pixels covered, hardware %u + %u, compute %u + %u\n",
           (NB + 1) * PER, NB + 1, NT, covered, st.hardware[0], st.hardware[1], st.compute[0], st.compute[1]);

    md_render_view_destroy(fx.gfx, ref);
    for (uint32_t t = 0; t < NT; ++t) free(table[t]);
    f_close(&fx);
}

/* ---- Fading with distance ------------------------------------------------- */

/* md_render.c's fade_band and md_render.slang's fade_t and fade_keeps,
   replicated: a band {s0, s1} for this camera as t = saturate(a d + b) */
static void fade_ab(const float band[2], float px, bool ortho, float ab[2]) {
    const double d0 = 1.0 / band[0], d1 = 1.0 / band[1];
    if (ortho) { ab[0] = 0.0f; ab[1] = (float)((1.0 / px - d0) / (d1 - d0)); return; }
    const double a = 1.0 / (px * (d1 - d0));
    ab[0] = (float)a;
    ab[1] = (float)(-px * d0 * a);
}
static float fade_t_cpu(const float ab[2], float d) {
    float t = fmaf(ab[0], d, ab[1]);
    return t < 0.0f ? 0.0f : t > 1.0f ? 1.0f : t;
}
static float fade_h_cpu(uint32_t x) {
    x ^= x >> 16; x *= 0x7FEB352Du;
    x ^= x >> 15; x *= 0x846CA68Bu;
    x ^= x >> 16;
    return (float)(x >> 8) * (1.0f / 16777216.0f);
}

typedef struct fade_scene_t {
    uint32_t      n;
    float*        z;               /* view-space z of each sphere, camera at rest */
    md_gpu_addr_t vis[2];          /* the reference's visibility bits, batch 0 and 1 */
    md_render_batch_t b[2];        /* fading */
    md_render_batch_t r[2];        /* the reference: no fade, visibility bits */
} fade_scene_t;

/* The reference's bits for a THIN handover across `band` (batch 0 fading
   out, 1 in), the camera moved by dz along view z; how near the nearest
   sphere's hash is to its t */
static double fade_split(fix_t* fx, fade_scene_t* fs, const float band[2], float px, float dz, bool ortho) {
    uint32_t words = (fs->n + 31) / 32;
    uint32_t* bits = calloc(2 * words, 4);
    float ab[2];
    fade_ab(band, px, ortho, ab);
    double margin = 1e30;
    for (uint32_t i = 0; i < fs->n; ++i) {
        float d = -(fs->z[i] + dz);
        float t = fade_t_cpu(ab, d), h = fade_h_cpu(i);
        uint32_t k = h >= t ? 0u : 1u;
        bits[k * words + i / 32] |= 1u << (i % 32);
        if (t > 0.0f && t < 1.0f && fabs((double)h - t) < margin) margin = fabs((double)h - t);
    }
    md_gpu_upload(fx->gfx, fs->vis[0], bits, words * 4);
    md_gpu_upload(fx->gfx, fs->vis[1], bits + words, words * 4);
    free(bits);
    return margin;
}

static int compare_masks(fix_t* fx, md_render_view_t a, md_render_view_t b, uint32_t W, uint32_t H, int* set) {
    uint32_t* ma = malloc(W * H * 4); uint32_t* mb = malloc(W * H * 4);
    int bad = -1;
    if (f_read(fx, md_render_view_targets(a).mask, ma, W * H * 4) && f_read(fx, md_render_view_targets(b).mask, mb, W * H * 4)) {
        bad = 0; *set = 0;
        for (uint32_t i = 0; i < W * H; ++i) { if (mb[i]) (*set)++; if (ma[i] != mb[i]) bad++; }
    }
    free(ma); free(mb);
    return bad;
}

/* THIN: one batch thinning out across a band, another thinning in across the
   same band, over the same spheres, draw what the two draw with each sphere
   given by visibility bits to the side its hash puts it on: ids, depths and
   masks to the bit, and each sphere counted faded exactly once. The spheres
   are in depth order, so clusters of 64 leave by their bounds and those in
   the band are decided sphere by sphere. A camera move changes who draws
   what without a refit; orthographic, every sphere is equally far through. */
UTEST(render, fade_thin_hands_over) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 160, H = 120;
    cam_t c = { .tan_half = 0.6f, .aspect = (float)W / H, .n = 0.1f };
    enum { N = 512 };
    fade_scene_t fs;
    memset(&fs, 0, sizeof(fs));
    fs.n = N;
    fs.z = malloc(N * sizeof(float));
    float* pos = malloc(N * 12);
    float* rad = malloc(N * 4);
    uint32_t sel[N / 32];
    for (uint32_t i = 0; i < N / 32; ++i) sel[i] = 0x55555555u;   /* every other sphere selected: masks */
    uint32_t seed = 99;
    #define RND() ((seed = seed * 1664525u + 1013904223u) >> 8) / 16777216.0f
    for (uint32_t i = 0; i < N; ++i) {          /* farther with i: clusters of 64 by depth */
        float z = -4.0f - 56.0f * (float)i / N;
        pos[3 * i + 0] = (RND() * 2.0f - 1.0f) * 0.5f * -z * c.tan_half * c.aspect;
        pos[3 * i + 1] = (RND() * 2.0f - 1.0f) * 0.5f * -z * c.tan_half;
        pos[3 * i + 2] = z;
        rad[i] = 0.05f + 0.15f * RND();
        fs.z[i] = z;
    }
    #undef RND
    md_gpu_addr_t P = f_buf(&fx, pos, N * 12), R = f_buf(&fx, rad, N * 4), S = f_marks(&fx, sel, NULL, N);
    fs.vis[0] = f_buf(&fx, NULL, N / 8);
    fs.vis[1] = f_buf(&fx, NULL, N / 8);
    md_render_camera_t cam = make_camera(&c);
    const float px = fabsf(cam.proj[5]) * 0.5f * (float)H;
    /* the band: from sphere 150's depth to sphere 300's, inside clusters */
    float band[2] = { px / -fs.z[150], px / -fs.z[300] };
    for (int k = 0; k < 2; ++k) {
        md_render_batch_t b = {0};
        b.key = 1 + k; b.kind = MD_RENDER_SPHERES; b.count = N; b.points.count = N;
        b.points.position = P; b.points.radius = R; b.points.marks.data = S;
        b.style.spheres.radius_scale = k ? 1.5f : 1.0f;         /* the stand-in: larger */
        b.color.mode = MD_RENDER_COLOR_UNIFORM;
        b.color.uniform = k ? 0xFFFF0000u : 0xFF0000FFu;
        fs.b[k] = fs.r[k] = b;
        fs.r[k].points.visible[0].data = fs.vis[k];
        fs.b[k].fade.mode = MD_RENDER_FADE_THIN;
        memcpy(k ? fs.b[k].fade.in : fs.b[k].fade.out, band, sizeof(band));
    }
    while (fade_split(&fx, &fs, band, px, 0.0f, false) < 1e-4) band[1] *= 0.9993f;
    memcpy(fs.b[0].fade.out, band, sizeof(band));
    memcpy(fs.b[1].fade.in,  band, sizeof(band));

    md_render_view_t ref = md_render_view_create(fx.r, "visibility bits");
    md_render_frame_t f  = frame_of(W, H, cam, fs.b, 2);
    md_render_frame_t fr = frame_of(W, H, cam, fs.r, 2);
    md_render_stats_t st;
    int covered = 0, set = 0;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_gpu_stream_sync(fx.gfx);
    ASSERT_TRUE(md_render_view_stats(fx.view, &st));
    EXPECT_EQ((uint32_t)N, st.faded);
    EXPECT_EQ(st.elements, (uint64_t)st.hidden + st.outside + st.faded + st.occluded + st.hardware[0] + st.hardware[1] + st.compute[0] + st.compute[1]);
    EXPECT_LT(st.clusters_expanded[0] + st.clusters_expanded[1], 16u);     /* 8 clusters a batch: some left whole */
    EXPECT_EQ(0, compare_views(&fx, fx.view, ref, W, H, &covered));
    EXPECT_GT(covered, (int)(W * H / 20));
    EXPECT_EQ(0, compare_masks(&fx, fx.view, ref, W, H, &set));
    EXPECT_GT(set, 0);
    printf("    %u spheres, band %.2f .. %.2f px per unit: %d pixels covered, %d masked; faded %u, clusters expanded %u\n",
           (unsigned)N, band[0], band[1], covered, set, st.faded, st.clusters_expanded[0] + st.clusters_expanded[1]);

    /* The camera backs off: more spheres to the stand-in, the bounds kept */
    float dz = 6.0f;
    while (fade_split(&fx, &fs, band, px, dz, false) < 1e-4) dz += 0.0137f;
    f.camera.view[14] = fr.camera.view[14] = dz;
    fr.content[MD_RENDER_CONTENT_GEOMETRY]++;           /* the reference's bits changed */
    ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_gpu_stream_sync(fx.gfx);
    ASSERT_TRUE(md_render_view_stats(fx.view, &st));
    EXPECT_FALSE(st.refitted);
    EXPECT_EQ((uint32_t)N, st.faded);
    EXPECT_EQ(0, compare_views(&fx, fx.view, ref, W, H, &covered));
    EXPECT_EQ(0, compare_masks(&fx, fx.view, ref, W, H, &set));

    /* Orthographic: every sphere equally far through the band */
    cam_t co = { .ortho = true, .half_h = 6.0f, .aspect = (float)W / H, .n = 0.0f, .far_ = 80.0f };
    md_render_camera_t camo = make_camera(&co);
    const float pxo = fabsf(camo.proj[5]) * 0.5f * (float)H;
    band[0] = pxo * 1.5f; band[1] = pxo * 0.5f;                /* halfway through, near enough */
    while (fade_split(&fx, &fs, band, pxo, 0.0f, true) < 1e-4) band[1] *= 0.9993f;
    memcpy(fs.b[0].fade.out, band, sizeof(band));
    memcpy(fs.b[1].fade.in,  band, sizeof(band));
    f.camera = fr.camera = camo;
    fr.content[MD_RENDER_CONTENT_GEOMETRY]++;
    ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_gpu_stream_sync(fx.gfx);
    ASSERT_TRUE(md_render_view_stats(fx.view, &st));
    EXPECT_EQ((uint32_t)N, st.faded);
    EXPECT_EQ(0, compare_views(&fx, fx.view, ref, W, H, &covered));
    EXPECT_GT(covered, 0);

    md_render_view_destroy(fx.gfx, ref);
    free(pos); free(rad); free(fs.z);
    f_close(&fx);
}

/* Keyed THIN: groups of spheres, each with its centroid as the key of its
   members, fading out across a band, and the centroids themselves (a batch
   over the tail of the same points, its clusters the tail of the same
   offsets) fading in across it; sticks within the groups keyed alike. They
   draw what the same batches draw unfaded with each group given by
   visibility bits to the side its centroid's hash and depth put it on:
   every group as its members or as its stand-in, never both or neither, to
   the bit. A camera move hands groups over without a refit. */
typedef struct key_scene_t {
    uint32_t      groups, members;
    float*        cz;              /* view-space z of each centroid, camera at rest */
    md_gpu_addr_t vis[2];          /* the reference's bits over the attributes: members, stand-ins */
} key_scene_t;

static double key_split(fix_t* fx, key_scene_t* ks, const float band[2], float px, float dz, uint32_t* to_standin) {
    const uint32_t G = ks->groups, M = ks->members, A = G * M + G, words = (A + 31) / 32;
    uint32_t* bits = calloc(2 * words, 4);
    float ab[2];
    fade_ab(band, px, false, ab);
    double margin = 1e30;
    *to_standin = 0;
    for (uint32_t g = 0; g < G; ++g) {
        const uint32_t sp = G * M + g;              /* the stand-in's point and attribute */
        float d = -(ks->cz[g] + dz);
        float t = fade_t_cpu(ab, d), h = fade_h_cpu(sp);
        if (h >= t) { for (uint32_t m = 0; m < M; ++m) bits[(g * M + m) / 32] |= 1u << ((g * M + m) % 32); }
        else        { bits[words + sp / 32] |= 1u << (sp % 32); (*to_standin)++; }
        if (t > 0.0f && t < 1.0f && fabs((double)h - t) < margin) margin = fabs((double)h - t);
    }
    md_gpu_upload(fx->gfx, ks->vis[0], bits, words * 4);
    md_gpu_upload(fx->gfx, ks->vis[1], bits + words, words * 4);
    free(bits);
    return margin;
}

UTEST(render, fade_key_hands_over_groups) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 160, H = 120;
    cam_t c = { .tan_half = 0.6f, .aspect = (float)W / H, .n = 0.1f };
    enum { G = 96, M = 8, NP = G * M + G, NS = G * (M - 1), PER = 8 };   /* PER groups a cluster */
    key_scene_t ks = { .groups = G, .members = M };
    ks.cz = malloc(G * sizeof(float));
    float*    pos  = malloc(NP * 12);
    float*    rad  = malloc(NP * 4);
    uint32_t* key  = malloc(NP * 4);
    uint32_t* attr = malloc(G * 4);
    uint32_t* pair = malloc(NS * 8);
    uint32_t  coff[G / PER + G / PER + 1];          /* the members' clusters, then the stand-ins' */
    uint32_t  soff[G / PER + 1];                    /* the sticks' */
    uint32_t  sel[(NP + 31) / 32];
    memset(sel, 0x55, sizeof(sel));                 /* every other attribute selected: masks */
    uint32_t seed = 7;
    #define RND() ((seed = seed * 1664525u + 1013904223u) >> 8) / 16777216.0f
    for (uint32_t g = 0; g < G; ++g) {              /* farther with g */
        float z = -4.0f - 40.0f * (float)g / G;
        float cx = (RND() * 2.0f - 1.0f) * 0.5f * -z * c.tan_half * c.aspect;
        float cy = (RND() * 2.0f - 1.0f) * 0.5f * -z * c.tan_half;
        double sum[3] = { 0, 0, 0 };
        for (uint32_t m = 0; m < M; ++m) {
            uint32_t i = g * M + m;
            pos[3 * i + 0] = cx + 0.4f * (RND() - 0.5f);
            pos[3 * i + 1] = cy + 0.4f * (RND() - 0.5f);
            pos[3 * i + 2] = z  + 0.4f * (RND() - 0.5f);
            rad[i] = 0.06f + 0.06f * RND();
            for (int k = 0; k < 3; ++k) sum[k] += pos[3 * i + k];
            key[i] = G * M + g;
        }
        uint32_t sp = G * M + g;
        for (int k = 0; k < 3; ++k) pos[3 * sp + k] = (float)(sum[k] / M);
        rad[sp] = 0.25f;
        key[sp] = sp;
        attr[g] = sp;
        ks.cz[g] = pos[3 * sp + 2];
        for (uint32_t m = 0; m + 1 < M; ++m) { pair[2 * (g * (M - 1) + m) + 0] = g * M + m; pair[2 * (g * (M - 1) + m) + 1] = g * M + m + 1; }
    }
    #undef RND
    for (uint32_t k = 0; k <= G / PER; ++k) { coff[k] = k * PER * M; soff[k] = k * PER * (M - 1); }
    for (uint32_t k = 1; k <= G / PER; ++k) coff[G / PER + k] = G * M + k * PER;   /* coff[G / PER] = G M: the stand-ins' first */
    md_gpu_addr_t P = f_buf(&fx, pos, NP * 12), R = f_buf(&fx, rad, NP * 4), K = f_buf(&fx, key, NP * 4);
    md_gpu_addr_t AI = f_buf(&fx, attr, G * 4), PR = f_buf(&fx, pair, NS * 8), S = f_marks(&fx, sel, NULL, (uint32_t)sizeof(sel) * 8);
    md_gpu_addr_t CO = f_buf(&fx, coff, sizeof(coff)), SO = f_buf(&fx, soff, sizeof(soff));
    ks.vis[0] = f_buf(&fx, NULL, sizeof(sel));
    ks.vis[1] = f_buf(&fx, NULL, sizeof(sel));
    md_render_camera_t cam = make_camera(&c);
    const float px = fabsf(cam.proj[5]) * 0.5f * (float)H;
    float band[2] = { px / -ks.cz[20], px / -ks.cz[70] };
    uint32_t n_in = 0;
    while (key_split(&fx, &ks, band, px, 0.0f, &n_in) < 1e-4) band[1] *= 0.9993f;

    md_render_batch_t b[3], r[3];
    memset(b, 0, sizeof(b));
    for (int k = 0; k < 3; ++k) {
        b[k].key = 1 + k;
        b[k].points.position = P; b[k].points.radius = R; b[k].points.count = NP; b[k].points.attr_count = NP;
        b[k].points.marks.data = S;
        b[k].color.mode = MD_RENDER_COLOR_UNIFORM;
        b[k].color.uniform = 0xFF0000FFu + 0x4000u * k;
    }
    /* 0: the members, keyed, fading out */
    b[0].kind = MD_RENDER_SPHERES; b[0].count = G * M;
    b[0].cluster_offset = CO; b[0].cluster_count = G / PER;
    b[0].style.spheres.radius_scale = 1.0f;
    /* 1: the stand-ins, the tail of the points and of the cluster offsets */
    b[1].kind = MD_RENDER_SPHERES; b[1].count = G;
    b[1].points.position = P + G * M * 12; b[1].points.radius = R + G * M * 4; b[1].points.count = G;
    b[1].points.attr_index = AI;
    b[1].cluster_offset = CO + (G / PER) * 4; b[1].cluster_count = G / PER;
    b[1].style.spheres.radius_scale = 1.0f;
    /* 2: sticks within the groups, keyed */
    b[2].kind = MD_RENDER_CAPSULES; b[2].count = NS; b[2].index = PR;
    b[2].cluster_offset = SO; b[2].cluster_count = G / PER;
    b[2].style.capsules.radius = 0.03f;
    memcpy(r, b, sizeof(b));
    r[0].points.visible[0].data = r[2].points.visible[0].data = ks.vis[0];
    r[1].points.visible[0].data = ks.vis[1];
    for (int k = 0; k < 3; ++k) {
        b[k].fade.mode = MD_RENDER_FADE_THIN;
        memcpy(k == 1 ? b[k].fade.in : b[k].fade.out, band, sizeof(band));
        if (k != 1) b[k].fade.key = K;
    }

    md_render_view_t ref = md_render_view_create(fx.r, "visibility bits");
    md_render_frame_t f  = frame_of(W, H, cam, b, 3);
    md_render_frame_t fr = frame_of(W, H, cam, r, 3);
    md_render_stats_t st;
    int covered = 0, set = 0;
    for (int pass = 0; pass < 2; ++pass) {
        if (pass == 1) {                              /* the camera moves in: groups change sides */
            float dz = 5.0f;
            while (key_split(&fx, &ks, band, px, dz, &n_in) < 1e-4) dz += 0.0137f;
            f.camera.view[14] = fr.camera.view[14] = dz;
            fr.content[MD_RENDER_CONTENT_GEOMETRY]++;     /* the reference's bits changed */
        }
        ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        md_gpu_stream_sync(fx.gfx);
        ASSERT_TRUE(md_render_view_stats(fx.view, &st));
        if (pass == 1) EXPECT_FALSE(st.refitted);
        /* each group faded once: as members (and their sticks) or as its stand-in */
        EXPECT_EQ(n_in * (M + (M - 1)) + (G - n_in), st.faded);
        EXPECT_GT(n_in, 0u);
        EXPECT_LT(n_in, (uint32_t)G);
        EXPECT_EQ(0, compare_views(&fx, fx.view, ref, W, H, &covered));
        EXPECT_GT(covered, (int)(W * H / 50));
        EXPECT_EQ(0, compare_masks(&fx, fx.view, ref, W, H, &set));
        EXPECT_GT(set, 0);
        printf("    %u groups of %u, %u as their stand-in: %d pixels covered, %d masked, faded %u\n",
               (unsigned)G, (unsigned)M, n_in, covered, set, st.faded);
    }
    md_render_view_destroy(fx.gfx, ref);
    free(pos); free(rad); free(key); free(attr); free(pair); free(ks.cz);
    f_close(&fx);
}

/* BY_ID: groups of a hexagon and a stick fading out across a band and a rod
   fading in across it, each element with its group's id, keyed per id by the
   group's centre: every group is drawn whole one way or the other (all of its
   near elements or its rod, never a mix nor nothing), both ways happen within
   the band, and the faded count is the groups' elements so dropped. */
UTEST(render, fade_by_id_hands_over_whole_groups) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    enum { COLS = 8, ROWS = 6, G = COLS * ROWS, PG = 8 };
    const uint32_t W = 32 * COLS, H = 32 * ROWS;
    cam_t c = { .tan_half = 0.5f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    const float px = fabsf(cam.proj[5]) * 0.5f * (float)H;
    float pos[G * PG * 3];
    uint32_t hidx[G * 6], sidx[G * 2], ridx[G * 2], gid[G], key[G];
    float zg[G];
    for (uint32_t g = 0; g < G; ++g) {
        const uint32_t col = g % COLS, row = g / COLS;
        const double z = -(5.0 + 12.0 * ((g * 7u) % G) / (G - 1));       /* depths 5 .. 17, mixed over the screen */
        zg[g] = (float)-z;
        const double cell = 2.0 * -z * c.tan_half / ROWS;                 /* a cell's height at that depth */
        double ctr[3] = { ((col + 0.5) / COLS * 2.0 - 1.0) * -z * c.tan_half * c.aspect,
                          ((row + 0.5) / ROWS * 2.0 - 1.0) * -z * c.tan_half, z };
        double q[8][3];
        poly_corners(q, 6, ctr, 0.22 * cell, 20, 30, false, 0.0);
        float* p = pos + g * PG * 3;
        for (int j = 0; j < 6; ++j) for (int i = 0; i < 3; ++i) p[3 * j + i] = (float)q[j][i];
        for (int i = 0; i < 3; ++i) p[18 + i] = (float)ctr[i];
        p[21] = (float)ctr[0]; p[22] = (float)(ctr[1] + 0.3 * cell); p[23] = (float)ctr[2];
        for (int j = 0; j < 6; ++j) hidx[6 * g + j] = g * PG + j;
        sidx[2 * g] = g * PG + 6; sidx[2 * g + 1] = g * PG + 0;
        ridx[2 * g] = g * PG + 6; ridx[2 * g + 1] = g * PG + 7;
        gid[g] = g;
        key[g] = g * PG + 6;
    }
    const float band[2] = { px / 7.0f, px / 15.0f };
    md_gpu_addr_t P = f_buf(&fx, pos, sizeof(pos)), ID = f_buf(&fx, gid, sizeof(gid)), K = f_buf(&fx, key, sizeof(key));
    md_render_batch_t b[3];
    memset(b, 0, sizeof(b));
    for (int k = 0; k < 3; ++k) {
        b[k].key = 31 + k;
        b[k].count = G;
        b[k].points.position = P; b[k].points.count = G * PG; b[k].points.attr_count = G * PG;
        b[k].id = ID;
        b[k].color.mode = MD_RENDER_COLOR_UNIFORM;
        b[k].color.uniform = k == 2 ? 0xFF00FF00u : 0xFF0000FFu;
        b[k].fade.mode = MD_RENDER_FADE_THIN | MD_RENDER_FADE_BY_ID;
        b[k].fade.key  = K;
        memcpy(k == 2 ? b[k].fade.in : b[k].fade.out, band, sizeof(band));
    }
    b[0].kind = MD_RENDER_POLYGONS; b[0].index = f_buf(&fx, hidx, sizeof(hidx));
    b[0].style.polygons.corners = 6; b[0].style.polygons.radius = 0.02f;
    b[1].kind = MD_RENDER_CAPSULES; b[1].index = f_buf(&fx, sidx, sizeof(sidx)); b[1].style.capsules.radius = 0.06f;
    b[2].kind = MD_RENDER_CAPSULES; b[2].index = f_buf(&fx, ridx, sizeof(ridx)); b[2].style.capsules.radius = 0.15f;
    md_render_frame_t f = frame_of(W, H, cam, b, 3);
    uint32_t* col = malloc((size_t)W * H * 4);
    {
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        md_gpu_stream_sync(fx.gfx);
        md_render_stats_t st;
        ASSERT_TRUE(md_render_view_stats(fx.view, &st));
        ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).color, col, (size_t)W * H * 4));
        uint32_t n_near = 0, n_far = 0, n_mixed = 0, n_none = 0, in_near = 0, in_far = 0;
        for (uint32_t g = 0; g < G; ++g) {
            const uint32_t cx = (g % COLS) * 32, cy = (ROWS - 1 - g / COLS) * 32;
            uint32_t red = 0, green = 0;
            for (uint32_t y = cy; y < cy + 32; ++y) for (uint32_t x = cx; x < cx + 32; ++x) {
                const uint32_t v = col[y * W + x], r = v & 0xFF, gr = (v >> 8) & 0xFF;
                red += r > 128 && gr < 64;
                green += gr > 128 && r < 64;
            }
            if (red && green) n_mixed++; else if (red) n_near++; else if (green) n_far++; else n_none++;
            if (zg[g] > 7.0f && zg[g] < 15.0f) { in_near += red && !green; in_far += green && !red; }
            if (zg[g] < 6.9f) EXPECT_TRUE(red && !green);
            if (zg[g] > 15.1f) EXPECT_TRUE(green && !red);
        }
        EXPECT_EQ(0u, n_mixed);
        EXPECT_EQ(0u, n_none);
        EXPECT_GT(in_near, 0u);
        EXPECT_GT(in_far, 0u);
        EXPECT_EQ(n_near * 1u + n_far * 2u, (uint32_t)st.faded);
        printf("    %u groups: %u near, %u as rods (%u and %u within the band), faded %u\n",
               (unsigned)G, n_near, n_far, in_near, in_far, (unsigned)st.faded);
    }
    free(col);
    f_close(&fx);
}

/* SHRINK: a sphere's radius scales down to 0 across `out` and up from 0
   across `in`, linearly in depth. Against analytic spheres of those radii
   (coverage, depth, a pick on one in the band), and the spheres past a band
   counted faded. */
UTEST(render, fade_shrink_scales_radii) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 128, H = 96;
    cam_t c = { .tan_half = 0.5f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    const float px = fabsf(cam.proj[5]) * 0.5f * (float)H;
    enum { N = 12 };
    double ctr[N][3], rexp[N];
    float pos[N * 3], rad[N];
    /* in: nearer than depth 6 absent, full from 8; out: full to 12, gone at 16 */
    md_render_batch_t b = {0};
    b.key = 5; b.kind = MD_RENDER_SPHERES; b.count = N; b.points.count = N;
    b.style.spheres.radius_scale = 1.0f;
    b.fade.mode = MD_RENDER_FADE_SHRINK;
    b.fade.in[0]  = px / 6.0f;  b.fade.in[1]  = px / 8.0f;
    b.fade.out[0] = px / 12.0f; b.fade.out[1] = px / 16.0f;
    float ai[2], ao[2];
    fade_ab(b.fade.in, px, false, ai);
    fade_ab(b.fade.out, px, false, ao);
    uint32_t gone = 0;
    for (int i = 0; i < N; ++i) {
        double z = -(5.0 + 12.0 * i / (N - 1));                     /* 5 .. 17 */
        ctr[i][0] = (i % 4 - 1.5) * 0.25 * -z * c.tan_half * c.aspect;
        ctr[i][1] = ((i / 4) % 3 - 1.0) * 0.3 * -z * c.tan_half;
        ctr[i][2] = z;
        rad[i] = 0.12f * (float)-z * c.tan_half;                    /* about the same on screen */
        for (int k = 0; k < 3; ++k) pos[3 * i + k] = (float)ctr[i][k];
        float d = (float)-z;
        double f = (1.0 - fade_t_cpu(ao, d)) * fade_t_cpu(ai, d);
        rexp[i] = rad[i] * f;
        if (rexp[i] <= 0.0) gone++;
    }
    b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.points.radius   = f_buf(&fx, rad, sizeof(rad));
    md_render_frame_t f = frame_of(W, H, cam, &b, 1);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_gpu_stream_sync(fx.gfx);
    int judged = 0;
    EXPECT_EQ(0, check_spheres(&fx, &c, cam, W, H, (const double (*)[3])ctr, rexp, N, &judged));
    EXPECT_GT(judged, (int)(W * H * 9 / 10));
    md_render_stats_t st;
    ASSERT_TRUE(md_render_view_stats(fx.view, &st));
    EXPECT_GT(gone, 0u);
    EXPECT_EQ(gone, st.faded);
    /* a pick on a sphere in the out band: the hit on the shrunk sphere */
    int pi = -1;
    for (int i = 0; i < N; ++i) if (rexp[i] > 0.0 && rexp[i] < rad[i] * 0.9) { pi = i; if (ctr[i][2] < -12.5) break; }
    ASSERT_GE(pi, 0);
    uint32_t qx = (uint32_t)((ctr[pi][0] / -ctr[pi][2] / (c.tan_half * c.aspect) * 0.5 + 0.5) * W);
    uint32_t qy = (uint32_t)((0.5 - ctr[pi][1] / -ctr[pi][2] / c.tan_half * 0.5) * H);
    md_render_pick_t pk;
    ASSERT_TRUE(f_pick(&fx, qx, qy, &pk));
    EXPECT_EQ((uint32_t)pi, pk.element);
    ray_t r = pixel_ray(&c, W, H, qx + 0.5, qy + 0.5);
    double dist, tt = sphere_t(r, ctr[pi], rexp[pi], &dist);
    for (int k = 0; k < 3; ++k) EXPECT_NEAR(r.o[k] + r.d[k] * tt, pk.position[k], 1e-3);
    printf("    %d spheres from depth 5 to 17, in 6 -> 8, out 12 -> 16: %u gone, %d pixels judged; picked %d (radius %.3f of %.3f)\n",
           N, gone, judged, pi, rexp[pi], rad[pi]);
    f_close(&fx);
}

/* ---- The molecular layer ------------------------------------------------------- */

static const char ethanol_pdb[] =
    "HETATM    1  C1  EOH A   1      -0.748   0.015   0.024  1.00  0.00           C\n"
    "HETATM    2  C2  EOH A   1       0.558  -0.743  -0.059  1.00  0.00           C\n"
    "HETATM    3  O   EOH A   1       1.578   0.215   0.208  1.00  0.00           O\n"
    "HETATM    4  H11 EOH A   1      -0.832   0.507   0.996  1.00  0.00           H\n"
    "HETATM    5  H12 EOH A   1      -0.829   0.770  -0.762  1.00  0.00           H\n"
    "HETATM    6  H13 EOH A   1      -1.587  -0.676  -0.081  1.00  0.00           H\n"
    "HETATM    7  H21 EOH A   1       0.646  -1.239  -1.030  1.00  0.00           H\n"
    "HETATM    8  H22 EOH A   1       0.630  -1.501   0.726  1.00  0.00           H\n"
    "HETATM    9  HO  EOH A   1       2.414  -0.237   0.135  1.00  0.00           H\n"
    "END\n";

UTEST(render, mol_licorice_emit_and_pick) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(md_pdb_system_init_from_str(&sys, &state, md_str_from_cstr(ethanol_pdb), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
    ASSERT_EQ(8u, (uint32_t)(sys.bond.count + sys.bond.interaction_count));

    uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};

    /* Topology: plan, the caller allocates, write */
    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    md_gpu_mem_t mem = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size);
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, mem.gpu, content));
    md_temp_end(temp);
    EXPECT_EQ(sys.topology_version, topo.topology_version);
    EXPECT_EQ(8u, topo.bond_count);
    EXPECT_EQ(8u, topo.bond_kind_offset[1]);   /* all covalent */

    /* The caller's atom arrays */
    md_gpu_addr_t P = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, 9 * 12).gpu;
    ASSERT_TRUE(md_render_mol_upload_state(fx.gfx, P, &state, content));
    uint32_t colors[9];
    for (int i = 0; i < 9; ++i) colors[i] = 0xFF000000u | (uint32_t)(i * 20);
    md_render_mol_atoms_t atoms = {0};
    atoms.position = P;
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, 0, content));   /* the copy that is drawn */

    md_render_mol_rep_t rep = {0};
    rep.key  = 42;
    rep.type = MD_RENDER_MOL_REP_LICORICE;
    rep.params.licorice.radius = 0.15f;
    rep.atom_color.data = f_buf(&fx, colors, sizeof(colors));
    rep.color.mode = MD_RENDER_COLOR_POINTS;

    md_render_batch_t batches[8];
    uint32_t nb = md_render_mol_emit(&topo, dyn, &atoms, &rep, batches, 8);
    ASSERT_EQ(2u, nb);                          /* atoms, covalent bonds */
    EXPECT_EQ(MD_RENDER_CAPSULES, batches[0].kind);
    EXPECT_EQ(MD_RENDER_SPHERES, batches[1].kind);
    EXPECT_EQ(8u, batches[0].count);
    /* emit is pure: asking with no room says how many it needs */
    EXPECT_EQ(2u, md_render_mol_emit(&topo, dyn, &atoms, &rep, NULL, 0));
    /* a representation's fade goes on every batch it emits */
    {
        md_render_mol_rep_t rw = rep;
        rw.fade.mode = MD_RENDER_FADE_THIN;
        rw.fade.out[0] = 2.5f; rw.fade.out[1] = 1.25f;
        md_render_batch_t bw[8];
        ASSERT_EQ(2u, md_render_mol_emit(&topo, dyn, &atoms, &rw, bw, 8));
        for (int k = 0; k < 2; ++k) { EXPECT_EQ((uint32_t)MD_RENDER_FADE_THIN, bw[k].fade.mode); EXPECT_EQ(2.5f, bw[k].fade.out[0]); EXPECT_EQ(1.25f, bw[k].fade.out[1]); }
        EXPECT_EQ(0u, batches[0].fade.mode);
    }

    /* Looking down -Z at the molecule from 6 Å, orthographic */
    const uint32_t W = 128, H = 96;
    cam_t c = { .ortho = true, .half_h = 2.0f, .aspect = (float)W / H, .n = 0.0f, .far_ = 100.0f };
    md_render_camera_t cam = make_camera(&c);
    cam.view[14] = -6.0f;
    md_render_frame_t f = frame_of(W, H, cam, batches, nb);
    memcpy(f.content, content, sizeof(content));
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));

    /* The oxygen (atom 2) at its projected centre is an atom hit... */
    const float* o = &state.xyz[2].x;
    uint32_t px = (uint32_t)((o[0] / (c.half_h * c.aspect) * 0.5 + 0.5) * W);
    uint32_t py = (uint32_t)((0.5 - o[1] / c.half_h * 0.5) * H);
    md_render_pick_t pk;
    md_render_mol_hit_t hit;
    ASSERT_TRUE(f_pick(&fx, px, py, &pk));
    ASSERT_TRUE(md_render_mol_decode_pick(&pk, &hit));
    EXPECT_EQ(MD_RENDER_MOL_HIT_ATOM, hit.kind);
    EXPECT_EQ(42u, (unsigned)hit.rep_key);
    EXPECT_EQ(2u, hit.atom);

    /* ...and the middle of the C-O bond is a bond hit on that bond */
    const float* c2 = &state.xyz[1].x;
    float mid[2] = { 0.5f * (o[0] + c2[0]), 0.5f * (o[1] + c2[1]) };
    px = (uint32_t)((mid[0] / (c.half_h * c.aspect) * 0.5 + 0.5) * W);
    py = (uint32_t)((0.5 - mid[1] / c.half_h * 0.5) * H);
    ASSERT_TRUE(f_pick(&fx, px, py, &pk));
    ASSERT_TRUE(md_render_mol_decode_pick(&pk, &hit));
    EXPECT_EQ(MD_RENDER_MOL_HIT_BOND, hit.kind);
    ASSERT_LT(hit.bond, 8u);
    md_atom_pair_t pr = md_bond_pair(&sys.bond, (md_bond_idx_t)(hit.bond));
    EXPECT_TRUE((pr.idx[0] == 1 && pr.idx[1] == 2) || (pr.idx[0] == 2 && pr.idx[1] == 1));

    if (getenv("MD_RENDER_DUMP")) {
        uint32_t* col = malloc(W * H * 4);
        if (f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4)) {
            FILE* fp = fopen(getenv("MD_RENDER_DUMP"), "wb");
            if (fp) {
                fprintf(fp, "P6\n%u %u\n255\n", W, H);
                for (uint32_t i = 0; i < W * H; ++i) { uint8_t px3[3] = { (uint8_t)col[i], (uint8_t)(col[i] >> 8), (uint8_t)(col[i] >> 16) }; fwrite(px3, 1, 3, fp); }
                fclose(fp);
            }
        }
        free(col);
    }

    md_gpu_free(fx.gfx, P);
    md_gpu_free(fx.gfx, dyn);
    md_gpu_free(fx.gfx, topo.base);
    md_render_mol_destroy(kernels);
    md_system_free(&sys);
    f_close(&fx);
}

/* ---- Clusters of the molecular layer -------------------------------------------
   The topology block holds every atom and bond once, in cluster order: static
   clusters of whole residues (at most 64 atoms, one molecule each), then one
   per grid cell holding whole small molecules. Checked on the host image of a
   block (the plan's, or a copy of the GPU's). */

static int32_t* molecule_of_atoms(const md_system_t* sys) {
    int32_t* mol = malloc((sys->atom.count + 1) * sizeof(int32_t));
    for (size_t i = 0; i < sys->atom.count; ++i) mol[i] = -1;
    for (size_t m = 0; m < sys->molecule.count; ++m)
        for (uint32_t k = sys->molecule.offset[m]; k < sys->molecule.offset[m + 1]; ++k) mol[md_system_molecule_slot_atom(sys, k)] = (int32_t)m;
    return mol;
}

/* A topology image against its system and resident set (NULL: all): every
   resident atom at one point, no other atom at any; static clusters whole
   residues of one molecule; a small molecule's resident atoms contiguous;
   exactly the bonds with both ends resident, between their atoms' points */
/* Every point's atom (point_count + derived_count + lod_point_count of them), as md_render resolves them: atom_order
   but the small molecules' points, those through their runs (md_render_mol_point_runs). blk holds the topology's bytes
   from address base on (a plan's image: base 0). Allocated. */
#define ALL_POINTS(T) ((size_t)(T)->point_count + (T)->derived_count + (T)->lod_point_count)
static void* point_order(const void* blk_, md_gpu_addr_t base, const md_render_mol_topo_t* T, size_t n) {
    const uint8_t* blk = blk_;
    uint32_t* out = malloc(n * 4 + 4);
    const uint32_t* ord = (const uint32_t*)(blk + (T->atom_order - base));
    const md_render_point_runs_t sets[2] = { md_render_mol_point_runs(T), md_render_mol_derived_runs(T) };
    for (size_t p = 0, k = 0; p < n; ++p) {           /* atom_order's: the points of no set */
        bool in = false;
        for (int s2 = 0; s2 < 2; ++s2) in |= sets[s2].count && p >= sets[s2].first && p < (size_t)sets[s2].first + sets[s2].points;
        out[p] = in ? 0 : ord[k];
        k += in ? 0 : 1;
    }
    for (int s2 = 0; s2 < 2; ++s2) {
        const md_render_point_runs_t pr = sets[s2];
        if (!pr.count) continue;
        const uint32_t* start = (const uint32_t*)(blk + (pr.start - base));
        const uint32_t* rec   = (const uint32_t*)(blk + (pr.record - base));
        const uint32_t* tmpl  = (const uint32_t*)(blk + (pr.templates - base));
        const uint32_t* attrs = (const uint32_t*)(blk + (pr.attrs - base));
        for (uint32_t r = 0; r < pr.count; ++r) {
            const uint32_t* t = tmpl + 4 * (size_t)(rec[4 * (size_t)r + 2] & 0x7FFFFFFFu);
            for (uint32_t k = start[r]; k < start[r + 1] && pr.first + k < n; ++k) out[pr.first + k] = rec[4 * (size_t)r] + attrs[t[2] + k - start[r]];
        }
    }
    return out;
}

/* A derived member's or mixed bond's reference (bit 31: a mixed molecule, bits 4..30, its place, 0..3; else a static
   point) as its point, from the topology's bytes from base on */
static uint32_t ref_point_of(const uint8_t* blk, md_gpu_addr_t base, const md_render_mol_topo_t* T, uint32_t ref) {
    if (!(ref & 0x80000000u)) return ref;
    const uint32_t* mp = (const uint32_t*)(blk + (T->mixed_point - base));
    return mp[(ref & 0x7FFFFFFFu) >> 4] + (ref & 15u);
}

static int check_topo_image(const md_system_t* sys, const md_render_mol_topo_t* T, const uint8_t* img, const md_bitset_t* resident) {
    int bad = 0;
    #define FAIL(...) do { if (bad++ < 6) { printf("    "); printf(__VA_ARGS__); printf("\n"); } } while (0)
    const uint32_t n = T->atom_count, np = T->point_count, nb = T->bond_count;
    const uint32_t nb_sys = (uint32_t)(sys->bond.count + sys->bond.interaction_count);
    #define RES(a) (!resident || md_bitset_test(*resident, (a)))
    const uint32_t* order = point_order(img, 0, T, ALL_POINTS(T));
    const uint32_t* coff  = (const uint32_t*)(img + T->atom_cluster_offset);
    int32_t* mol = molecule_of_atoms(sys);
    uint8_t* seen = calloc(n + nb_sys + 1, 1);
    uint32_t n_res = 0;
    for (uint32_t a = 0; a < n; ++a) n_res += RES(a);
    if (np != n_res) FAIL("%u points for %u resident atoms", np, n_res);
    const uint32_t n_static = T->atom_cluster_count - T->grid_cells;
    if (coff[0] != 0 || coff[T->atom_cluster_count] != np) FAIL("atom cluster offsets span %u..%u of %u", coff[0], coff[T->atom_cluster_count], np);
    for (uint32_t c = 0; c < T->atom_cluster_count; ++c) {
        if (coff[c + 1] < coff[c]) { FAIL("atom cluster %u decreasing", c); continue; }
        uint32_t size = coff[c + 1] - coff[c];
        bool dynamic = c >= n_static;
        if (!dynamic && (size == 0 || size > 64)) FAIL("static cluster %u has %u atoms", c, size);
        for (uint32_t k = coff[c]; k < coff[c + 1] && k < np; ++k) {
            uint32_t a = order[k];
            if (a >= n || seen[a]) { FAIL("atom %u at %u: out of range or twice", a, k); continue; }
            if (!RES(a)) FAIL("atom %u at %u is not resident", a, k);
            seen[a] = 1;
            bool small = mol[a] >= 0 && sys->molecule.offset[mol[a] + 1] - sys->molecule.offset[mol[a]] <= MD_RENDER_MOL_SMALL;
            if (small != dynamic) FAIL("atom %u (small %d) in a %s cluster", a, small, dynamic ? "grid" : "static");
            if (!dynamic && mol[a] != mol[order[coff[c]]]) FAIL("static cluster %u crosses molecules", c);
            /* a small molecule is contiguous: the slots after its first resident atom hold the rest */
            if (dynamic && mol[a] >= 0) {
                uint32_t mb = sys->molecule.offset[mol[a]], me = sys->molecule.offset[mol[a] + 1];
                uint32_t rest[MD_RENDER_MOL_SMALL], nr = 0;
                for (uint32_t j = mb; j < me; ++j) if (RES((uint32_t)md_system_molecule_slot_atom(sys, j))) rest[nr++] = (uint32_t)md_system_molecule_slot_atom(sys, j);
                if (nr && rest[0] == a) {
                    if (k + nr > coff[c + 1]) FAIL("molecule %d split by cluster %u", mol[a], c);
                    for (uint32_t j = 1; j < nr; ++j) if (order[k + j] != rest[j]) { FAIL("molecule %d not contiguous", mol[a]); break; }
                }
            }
        }
    }
    /* the mixed molecules' first points (mixed_point): each a record's marked mixed, one each (their bonds' and the
       derived points' references show below and in the derived tests) */
    {
        const md_render_point_runs_t pr = md_render_mol_point_runs(T);
        const uint32_t* rec = pr.count ? (const uint32_t*)(img + pr.record) : NULL;
        uint32_t n_rm = 0;
        uint8_t* is_first = calloc((size_t)np + 1, 1);
        for (uint32_t r = 0; r < pr.count; ++r) if (rec[4 * (size_t)r + 2] & 0x80000000u) { n_rm++; if (rec[4 * (size_t)r + 3] < np) is_first[rec[4 * (size_t)r + 3]] = 1; }
        if (n_rm != T->mixed_molecule_count) FAIL("%u records marked mixed, %u mixed molecules", n_rm, T->mixed_molecule_count);
        if (T->mixed_molecule_count && !T->mixed_point) FAIL("mixed molecules without their points");
        const uint32_t* mp = T->mixed_molecule_count ? (const uint32_t*)(img + T->mixed_point) : NULL;
        for (uint32_t k = 0; k < T->mixed_molecule_count; ++k) {
            if (mp[k] >= np || !is_first[mp[k]]) { FAIL("mixed molecule %u at point %u, no mixed record's first", k, mp[k]); break; }
            is_first[mp[k]] = 0;          /* one each */
        }
        free(is_first);
    }
    /* the small molecules' points of runs (md_render_point_runs_t), resolved as md_render does: their atoms and types */
    {
        const md_render_point_runs_t pr = md_render_mol_point_runs(T);
        if (T->small_atom_count && (!pr.count || pr.first != np - T->small_atom_count || pr.points != T->small_atom_count)) FAIL("point runs: %u from %u over %u", pr.count, pr.first, pr.points);
        if (pr.count) {
            const uint32_t* start = (const uint32_t*)(img + pr.start);
            const uint32_t* hint  = (const uint32_t*)(img + pr.hint);
            const uint32_t* rec   = (const uint32_t*)(img + pr.record);
            const uint32_t* tmpl  = (const uint32_t*)(img + pr.templates);
            const uint32_t* attrs = (const uint32_t*)(img + pr.attrs);
            const uint32_t* types = (const uint32_t*)(img + pr.types);
            uint32_t bad_pts = 0;
            if (start[pr.count] != pr.points) FAIL("point runs end at %u, not %u", start[pr.count], pr.points);
            for (uint32_t x = 0; x < pr.points && bad_pts < 5; ++x) {
                uint32_t lo = hint[x >> 6], hi = hint[(x >> 6) + 1];
                if (lo > hi || hi >= pr.count) { FAIL("point %u: hints %u..%u of %u runs", pr.first + x, lo, hi, pr.count); bad_pts++; continue; }
                while (lo < hi) { const uint32_t mid = (lo + hi + 1) >> 1; if (start[mid] <= x) lo = mid; else hi = mid - 1; }
                const uint32_t* r = rec + 4 * (size_t)lo;
                const uint32_t place = x - start[lo];
                const uint32_t* t = tmpl + 4 * (size_t)(r[2] & 0x7FFFFFFFu);
                if (place >= t[0]) { FAIL("point %u: place %u past its run's %u atoms", pr.first + x, place, t[0]); bad_pts++; continue; }
                if (r[3] != pr.first + start[lo]) { FAIL("run %u: first point %u, its start says %u", lo, r[3], pr.first + start[lo]); bad_pts++; continue; }
                const uint32_t atom = r[0] + attrs[t[2] + place];
                const uint32_t type = sys->atom.type_idx ? (uint32_t)sys->atom.type_idx[atom] : 0u;
                if (atom != order[pr.first + x] || types[t[2] + place] != type) { FAIL("point %u: run %u gives atom %u type %u, the order atom %u type %u", pr.first + x, lo, atom, types[t[2] + place], order[pr.first + x], type); bad_pts++; }
            }
        }
    }
    /* bonds are between points: atom order[p] is at point p */
    /* compact (md_render_batch_t.index_base): per kind, runs of 64 with a base, or escapes' whole pairs, from the
       kind's first word; the small molecules' bonds (the covalent kind's tail) of runs, resolved as md_render does */
    const uint32_t* words = (const uint32_t*)(img + T->bond_pairs);
    const uint32_t* bases = (const uint32_t*)(img + T->bond_base);
    const uint32_t* wids  = (const uint32_t*)(img + T->bond_ids);
    uint32_t*       pairs = (uint32_t*)calloc((size_t)nb * 2 + 2, 4);
    uint32_t*       ids   = (uint32_t*)calloc((size_t)nb + 1, 4);
    uint32_t        escapes = 0;
    const uint32_t  nbw = nb - T->small_bond_count;
    const md_render_runs_t rn = md_render_mol_bond_runs(T);
    for (uint32_t c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) {
        const uint32_t beg = T->bond_kind_offset[c], wb = T->bond_word_offset[c];
        const uint32_t held = T->bond_kind_offset[c + 1] - beg - (c == 0 ? T->small_bond_count : 0);
        if (T->bond_word_offset[c + 1] - wb != held) FAIL("kind %u: %u words for %u bonds held", c, T->bond_word_offset[c + 1] - wb, held);
        for (uint32_t j = beg; j < T->bond_kind_offset[c + 1]; ++j) {
            const uint32_t e = j - beg;
            if (c == 0 && rn.count && e >= rn.first) {
                const uint32_t* start = (const uint32_t*)(img + rn.start);
                const uint32_t* hint  = (const uint32_t*)(img + rn.hint);
                const uint32_t* rec   = (const uint32_t*)(img + rn.record);
                const uint32_t* tmpl  = (const uint32_t*)(img + rn.templates);
                const uint32_t* tp    = (const uint32_t*)(img + rn.pairs);
                const uint32_t* tid   = (const uint32_t*)(img + rn.ids);
                const uint32_t x = e - rn.first;
                uint32_t lo = hint[x >> 6], hi = hint[(x >> 6) + 1];
                if (lo > hi || hi >= rn.count) { FAIL("bond %u: hints %u..%u of %u runs", j, lo, hi, rn.count); continue; }
                while (lo < hi) { const uint32_t mid = (lo + hi + 1) >> 1; if (start[mid] <= x) lo = mid; else hi = mid - 1; }
                const uint32_t place = x - start[lo];
                if (start[lo] > x || place >= start[lo + 1] - start[lo]) { FAIL("bond %u: not of run %u (%u..%u)", j, lo, start[lo], start[lo + 1]); continue; }
                const uint32_t* r = rec + 4 * (size_t)lo;
                const uint32_t entry = tmpl[4 * (size_t)(r[2] & 0x7FFFFFFFu) + 3] + place;
                pairs[2 * j]     = r[3] + (tp[entry] & 0xFFFFu);
                pairs[2 * j + 1] = r[3] + (tp[entry] >> 16);
                ids[j] = r[1] + tid[entry];
                continue;
            }
            const uint32_t base = bases[T->bond_run_offset[c] + e / 64];
            ids[j] = wids[wb + e];
            if (base & 0x80000000u) {
                const uint32_t w = wb + (base & 0x7FFFFFFFu) + 2 * (e & 63);
                if (w + 1 >= nbw + 128 * T->bond_escape_runs) { FAIL("bond %u: its escape is past the pairs", j); continue; }
                pairs[2 * j] = words[w]; pairs[2 * j + 1] = words[w + 1];
                escapes += (e & 63) == 0;
            } else {
                pairs[2 * j]     = base + (words[wb + e] & 0xFFFFu);
                pairs[2 * j + 1] = pairs[2 * j] + (uint32_t)((int32_t)words[wb + e] >> 16);
            }
        }
    }
    if (escapes != T->bond_escape_runs) FAIL("escape runs: %u, the topology says %u", escapes, T->bond_escape_runs);
    memset(seen, 0, n + nb_sys + 1);
    for (uint32_t j = 0; j < nb; ++j) {
        uint32_t i = ids[j];
        if (i >= nb_sys || seen[i]) { FAIL("bond id %u at %u: out of range or twice", i, j); continue; }
        seen[i] = 1;
        if (pairs[2 * j] >= np || pairs[2 * j + 1] >= np ||
            order[pairs[2 * j]] != (uint32_t)md_bond_pair(&sys->bond, (md_bond_idx_t)(i)).idx[0] || order[pairs[2 * j + 1]] != (uint32_t)md_bond_pair(&sys->bond, (md_bond_idx_t)(i)).idx[1]) FAIL("bond %u: points do not match its id", j);
    }
    free(pairs); free(ids);
    for (uint32_t i = 0; i < nb_sys; ++i) {
        uint32_t a = (uint32_t)md_bond_pair(&sys->bond, (md_bond_idx_t)(i)).idx[0], b = (uint32_t)md_bond_pair(&sys->bond, (md_bond_idx_t)(i)).idx[1];
        bool expect = a < n && b < n && RES(a) && RES(b);
        if (expect != (bool)seen[i]) { FAIL("bond %u (%u-%u): %s", i, a, b, expect ? "missing" : "kept with an end not resident"); }
    }
    for (uint32_t c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) {
        const uint32_t* bo = (const uint32_t*)(img + T->bond_cluster_offset[c]);
        uint32_t size = T->bond_kind_offset[c + 1] - T->bond_kind_offset[c], cc = T->bond_cluster_count[c];
        if (bo[0] != 0 || bo[cc] != size) FAIL("class %u: clusters span %u..%u of %u", c, bo[0], bo[cc], size);
        uint32_t n_grid = (c == 0 && T->small_bond_count) ? T->grid_cells : 0;
        for (uint32_t k = 0; k < cc; ++k) {
            if (bo[k + 1] < bo[k]) FAIL("class %u cluster %u decreasing", c, k);
            else if (k < cc - n_grid && bo[k + 1] - bo[k] > 64) FAIL("class %u cluster %u has %u bonds", c, k, bo[k + 1] - bo[k]);
        }
    }
    #undef RES
    #undef FAIL
    free(mol); free(seen);
    return bad;
}

static bool load_system(md_system_t* sys, md_system_state_t* state, const char* file) {
    md_str_t path = md_str_from_cstr(file);
    bool ok = md_str_ends_with(path, MD_STR_LIT(".gro")) ? md_gro_system_init_from_file(sys, state, path, NULL)
            : md_pdb_system_init_from_file(sys, state, path, NULL);
    return ok && md_system_infer(sys, state, NULL);
}

static uint8_t* read_block(fix_t* fx, md_gpu_addr_t base, uint64_t size);

/* The plan of systems with chains, ligands and small molecules; then (with a
   GPU) the same after a regroup, which moves the small molecules and with
   them the bonds that reach them from elsewhere (mixed) */
UTEST(render, mol_plan_clusters) {
    const char* files[] = { MD_UNITTEST_DATA_DIR "/tubulin-A-B.pdb", MD_UNITTEST_DATA_DIR "/1a64.pdb", MD_UNITTEST_DATA_DIR "/tryptophan-md.gro" };
    fix_t fx;
    bool gpu = f_open(&fx);
    md_render_mol_ctx_t kernels = gpu ? md_render_mol_create(fx.dev, NULL) : NULL;
    for (size_t f = 0; f < sizeof(files) / sizeof(files[0]); ++f) {
        md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
        md_system_t sys = { .alloc = alloc };
        md_system_state_t state = { .alloc = alloc };
        ASSERT_TRUE(load_system(&sys, &state, files[f]));
        md_temp_scope_t temp = md_temp_begin();
        md_render_mol_plan_t plan;
        ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
        const md_render_mol_topo_t* T = &plan.layout;
        EXPECT_EQ(0, check_topo_image(&sys, T, plan.data, NULL));
        uint32_t n_static = T->atom_count - T->small_atom_count, cl_static = T->atom_cluster_count - T->grid_cells;
        printf("    %s: %u atoms: %u in %u residue clusters (%.1f per cluster), %u in %u small molecules (%u kinds) over %u cells; %u bonds (%u mixed)\n",
               strrchr(files[f], '/') + 1, T->atom_count, n_static, cl_static, cl_static ? (double)n_static / cl_static : 0.0,
               T->small_atom_count, T->small_molecule_count, T->kind_count, T->grid_cells, T->bond_count, T->mixed_bond_count);
        EXPECT_LE(T->kind_count, T->small_molecule_count);
        if (n_static > 1000) EXPECT_GT((double)n_static / cl_static, 40.0);   /* residues pack well */
        if (kernels) {
            md_render_mol_topo_t topo;
            ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, NULL));
            md_gpu_addr_t P   = f_buf(&fx, state.xyz, T->atom_count * 12);
            md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
            md_render_mol_atoms_t atoms = {0};
            atoms.position = P;
            md_render_mol_topo_t rel = topo;
            rel.atom_order -= topo.base; rel.mixed_point -= topo.base; rel.atom_cluster_offset -= topo.base;
            rel.bond_pairs -= topo.base; rel.bond_base -= topo.base; rel.bond_ids -= topo.base; rel.small_tables -= topo.base;
            for (int c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) rel.bond_cluster_offset[c] -= topo.base;
            /* twice: the second from the first's records (the other buffer),
               mixed bonds and all */
            for (int rg = 0; rg < 2; ++rg) {
                ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, NULL));
                uint8_t* img = read_block(&fx, topo.base, topo.size);
                EXPECT_EQ(0, check_topo_image(&sys, &rel, img, NULL));
                free(img);
            }
            md_gpu_free(fx.gfx, P); md_gpu_free(fx.gfx, dyn); md_gpu_free(fx.gfx, topo.base);
        }
        md_temp_end(temp);
        md_system_free(&sys);
        md_vm_arena_destroy(alloc);
    }
    if (kernels) md_render_mol_destroy(kernels);
    if (gpu) f_close(&fx);
}

/* Pages (md_render_mol_atoms_t.page_table): the positions and velocities in
   pages of 64 atoms, the pages' slots shuffled in their pools, the topology's
   atoms past the table's first (page_base), give the per-frame block of the
   positions flat: byte for byte without a regroup, given velocities and those
   derived from the positions (velocity_dt); with one (whose order of the small
   molecules is the atomics', flat or not), the same points. */
static void* point_order_dev(fix_t* fx, const md_render_mol_topo_t* T, size_t n);
static uint8_t* read_block(fix_t* fx, md_gpu_addr_t base, uint64_t size);

/* The copy's points [first, first + count) as float4 (md_render_mol_read_points: decoded where packed); err (optional):
   a new array of each one's bound of the packing's error */
/* The copy's velocities [first, first + count) as float3 (md_render_mol_read_velocities: decoded where packed); err
   (optional): a new array of each one's bound of the packing's error. dyn: a block with velocities */
static float* read_vels(fix_t* fx, const md_render_mol_topo_t* topo, md_gpu_addr_t dyn, uint32_t first, uint32_t count, float** err) {
    uint8_t* blk = read_block(fx, dyn, topo->dynamic_size_velocity);
    float* out = malloc((size_t)count * 12 + 12);
    if (err) *err = malloc((size_t)count * 4 + 4);
    md_render_mol_read_velocities(topo, blk, first, count, out, err ? *err : NULL);
    free(blk);
    return out;
}

static float* read_points(fix_t* fx, const md_render_mol_topo_t* topo, md_gpu_addr_t dyn, uint32_t first, uint32_t count, float** err) {
    uint8_t* blk = read_block(fx, dyn, topo->dynamic_size);
    float* out = malloc((size_t)count * 16 + 16);
    if (err) *err = malloc((size_t)count * 4 + 4);
    md_render_mol_read_points(topo, blk, first, count, out, err ? *err : NULL);
    free(blk);
    return out;
}

/* Each atom's position where the copy has it (packed: decoded), the state's for the others: a new buffer of float3 */
static md_gpu_addr_t copy_positions(fix_t* fx, const md_render_mol_topo_t* topo, md_gpu_addr_t dyn, const md_system_state_t* st, uint32_t n) {
    float* xyz = malloc((size_t)n * 12);
    for (uint32_t i = 0; i < n; ++i) memcpy(xyz + 3 * (size_t)i, &st->xyz[i].x, 12);
    uint32_t* po = (uint32_t*)point_order_dev(fx, topo, topo->point_count);
    float* pp = read_points(fx, topo, dyn, 0, topo->point_count, NULL);
    for (uint32_t p = 0; p < topo->point_count; ++p) memcpy(xyz + 3 * (size_t)po[p], pp + 4 * (size_t)p, 12);
    md_gpu_addr_t b = f_buf(fx, xyz, (size_t)n * 12);
    free(xyz); free(po); free(pp);
    return b;
}

UTEST(render, mol_pages_as_flat) {
    const char* files[] = { MD_UNITTEST_DATA_DIR "/tryptophan-md.gro", MD_UNITTEST_DATA_DIR "/tubulin-A-B.pdb" };
    fix_t fx;
    if (!f_open(&fx)) return;
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    for (size_t f = 0; f < sizeof(files) / sizeof(files[0]); ++f) {
        md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
        md_system_t sys = { .alloc = alloc };
        md_system_state_t state = { .alloc = alloc };
        ASSERT_TRUE(load_system(&sys, &state, files[f]));
        md_temp_scope_t temp = md_temp_begin();
        md_render_mol_plan_t plan;
        ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
        md_render_mol_topo_t topo;
        ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, NULL));
        const uint32_t n = topo.atom_count, shift = 6, page = 1u << shift, base = 37;
        const uint32_t pages = (base + n + page - 1) / page, slots = pages + 1;
        /* two frames, the second moved; the velocities any half3 */
        float* x0 = malloc((size_t)n * 12), *x1 = malloc((size_t)n * 12);
        uint16_t* v = malloc((size_t)n * 8);
        for (uint32_t i = 0; i < n; ++i) {
            for (int c = 0; c < 3; ++c) { x0[3 * i + c] = (&state.xyz[i].x)[c]; x1[3 * i + c] = x0[3 * i + c] + 0.05f * (float)((i * 7 + c) % 5); }
            for (int c = 0; c < 4; ++c) v[4 * i + c] = (uint16_t)(0x3800 + ((i + c) % 64));
        }
        /* slot of page p: reversed, slot 0 left unused */
        uint32_t* table = malloc((size_t)pages * 4);
        for (uint32_t p = 0; p < pages; ++p) table[p] = slots - 1 - p;
        float* px0 = calloc((size_t)slots * page, 12), *px1 = calloc((size_t)slots * page, 12);
        uint16_t* pv = calloc((size_t)slots * page, 8);
        for (uint32_t i = 0; i < n; ++i) {
            const uint32_t g = base + i, at = (table[g >> shift] << shift) | (g & (page - 1));
            memcpy(px0 + 3 * (size_t)at, x0 + 3 * (size_t)i, 12); memcpy(px1 + 3 * (size_t)at, x1 + 3 * (size_t)i, 12);
            memcpy(pv + 4 * (size_t)at, v + 4 * (size_t)i, 8);
        }
        const md_gpu_addr_t F0 = f_buf(&fx, x0, n * 12), F1 = f_buf(&fx, x1, n * 12), FV = f_buf(&fx, v, n * 8);
        const md_gpu_addr_t P0 = f_buf(&fx, px0, slots * page * 12), P1 = f_buf(&fx, px1, slots * page * 12), PV = f_buf(&fx, pv, slots * page * 8);
        const md_gpu_addr_t TB = f_buf(&fx, table, pages * 4);
        for (int mode = 0; mode < 4; ++mode) {          /* & 1: velocities derived, & 2: regrouped */
            const md_render_mol_update_flags_t rg = (mode & 2) ? MD_RENDER_MOL_UPDATE_REGROUP : 0;
            uint8_t* img[2];
            uint32_t* pord[2] = {0}; float* perr[2] = {0}; float* ppts[2] = {0};
            for (int paged = 0; paged < 2; ++paged) {
                const md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size_velocity).gpu;
                md_render_mol_atoms_t a = {0};
                if (paged) { a.page_table = TB; a.page_shift = shift; a.page_base = base; }
                if (!(mode & 1)) a.velocity = paged ? PV : FV; else a.velocity_dt = 0.5f;
                a.position = paged ? P0 : F0;
                ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &a, rg | MD_RENDER_MOL_UPDATE_RESET_VELOCITY, NULL));
                a.position = paged ? P1 : F1;
                ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &a, rg, NULL));
                img[paged] = read_block(&fx, dyn, topo.dynamic_size_velocity);
                if (rg) {                               /* the points by atom (each run regroups to an order of its own) */
                    pord[paged] = (uint32_t*)point_order_dev(&fx, &topo, topo.point_count);
                    perr[paged] = malloc((size_t)topo.point_count * 4);
                    ppts[paged] = malloc((size_t)topo.point_count * 16);
                    md_render_mol_read_points(&topo, img[paged], 0, topo.point_count, ppts[paged], perr[paged]);
                }
                md_gpu_free(fx.gfx, dyn);
            }
            uint64_t bytes = topo.dynamic_size_velocity;
            size_t diff = 0;
            if (rg) {                                   /* the points (first in the block): each atom's, within the packing's error */
                bytes = (uint64_t)topo.point_count * 16u;
                float* by_atom[2]; float* e_atom[2];
                for (int k = 0; k < 2; ++k) {
                    by_atom[k] = calloc((size_t)n, 16); e_atom[k] = calloc((size_t)n, 4);
                    for (uint32_t p = 0; p < topo.point_count; ++p) {
                        memcpy(by_atom[k] + 4 * (size_t)pord[k][p], ppts[k] + 4 * (size_t)p, 16);
                        e_atom[k][pord[k][p]] = perr[k][p];
                    }
                }
                for (uint32_t i = 0; i < n; ++i) {
                    for (int d = 0; d < 3; ++d) diff += fabsf(by_atom[0][4 * i + d] - by_atom[1][4 * i + d]) > e_atom[0][i] + e_atom[1][i] + 1e-5f ? 4 : 0;
                    diff += memcmp(&by_atom[0][4 * i + 3], &by_atom[1][4 * i + 3], 4) != 0 ? 4 : 0;
                }
                for (int k = 0; k < 2; ++k) { free(by_atom[k]); free(e_atom[k]); free(pord[k]); free(perr[k]); free(ppts[k]); }
            } else {
                for (uint64_t k = 0; k < bytes; ++k) diff += img[0][k] != img[1][k];
            }
            printf("    %s, velocities %s%s: %u atoms, %zu of %llu bytes differ\n", strrchr(files[f], '/') + 1, (mode & 1) ? "derived" : "given",
                   rg ? ", regrouped (the points)" : "", n, diff, (unsigned long long)bytes);
            EXPECT_EQ((size_t)0, diff);
            free(img[0]); free(img[1]);
        }
        md_gpu_free(fx.gfx, F0); md_gpu_free(fx.gfx, F1); md_gpu_free(fx.gfx, FV);
        md_gpu_free(fx.gfx, P0); md_gpu_free(fx.gfx, P1); md_gpu_free(fx.gfx, PV); md_gpu_free(fx.gfx, TB);
        md_gpu_free(fx.gfx, topo.base);
        free(x0); free(x1); free(v); free(table); free(px0); free(px1); free(pv);
        md_temp_end(temp);
        md_system_free(&sys);
        md_vm_arena_destroy(alloc);
    }
    md_render_mol_destroy(kernels);
    f_close(&fx);
}

static void* point_order_dev(fix_t* fx, const md_render_mol_topo_t* T, size_t n);
static uint8_t* read_block(fix_t* fx, md_gpu_addr_t base, uint64_t size) {
    md_gpu_mem_t rb = md_gpu_malloc(fx->gfx, MD_GPU_MEM_HOST_READ, size);
    if (!rb.cpu) return NULL;
    md_gpu_copy(fx->gfx, rb.gpu, base, size);
    md_gpu_stream_sync(fx->gfx);
    uint8_t* out = malloc(size);
    memcpy(out, rb.cpu, size);
    md_gpu_free(fx->gfx, rb.gpu);
    return out;
}

/* Mean bounding-box diagonal of the grid clusters */
static double grid_cluster_extent(const md_render_mol_topo_t* T, const uint8_t* img, const float* xyz) {
    const uint32_t* order = point_order(img, 0, T, ALL_POINTS(T));
    const uint32_t* coff  = (const uint32_t*)(img + T->atom_cluster_offset);
    double sum = 0; uint32_t cnt = 0;
    for (uint32_t c = T->atom_cluster_count - T->grid_cells; c < T->atom_cluster_count; ++c) {
        if (coff[c + 1] == coff[c]) continue;
        double lo[3] = { 1e30, 1e30, 1e30 }, hi[3] = { -1e30, -1e30, -1e30 };
        for (uint32_t k = coff[c]; k < coff[c + 1]; ++k)
            for (int j = 0; j < 3; ++j) { double v = xyz[3 * order[k] + j]; if (v < lo[j]) lo[j] = v; if (v > hi[j]) hi[j] = v; }
        sum += sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
        cnt++;
    }
    return cnt ? sum / cnt : 0.0;
}

/* Tryptophan in water, the waters shuffled (whole molecules swap places) so
   their order says nothing of where they are: the update must regroup them,
   and the clustered licorice must give the depths and picks of a plain one. */
/* Point p's radius as md_render reads it: the float at radius + p * stride,
   or with a radius table the table's entry for the type in its low 16 bits */
static float* read_radius_table(fix_t* fx, const md_render_batch_t* b) {
    if (!b->points.radius_table) return NULL;
    return (float*)read_block(fx, b->points.radius_table, (uint64_t)b->points.radius_table_count * 4u + 4u);
}

/* Each point's radius as md_render reads it for the batch (point_radius): the
   runs' types or radii, else the radius per point (uint16 types at stride 2) or
   per attribute, through the table if given. Points [0, b->points.count) */
static float* batch_radii(fix_t* fx, const md_render_batch_t* b) {
    const md_render_points_t* P = &b->points;
    const uint32_t n = P->count;
    float* out = calloc(n ? n : 1, 4);
    float* table = read_radius_table(fx, b);
    const uint32_t tn = P->radius_table ? P->radius_table_count : 0;
    uint32_t* attr = P->attr_index ? (uint32_t*)read_block(fx, P->attr_index, (uint64_t)n * 4u + 4u) : NULL;
    int8_t* in_run = calloc(n ? n : 1, 1);
    uint32_t* run_attr = calloc(n ? n : 1, 4);
    for (int k = 0; k < 2; ++k) {
        const md_render_point_runs_t* R = &P->runs[k];
        if (!R->count) continue;
        uint32_t* rec = (uint32_t*)read_block(fx, R->record, (uint64_t)R->count * 16u);
        uint32_t* st  = (uint32_t*)read_block(fx, R->start, ((uint64_t)R->count + 1) * 4u);
        uint32_t ntp = 0;
        for (uint32_t r = 0; r < R->count; ++r) ntp = MD_MAX(ntp, (rec[4 * r + 2] & 0x7FFFFFFFu) + 1);
        uint32_t* tpl = (uint32_t*)read_block(fx, R->templates, (uint64_t)ntp * 16u);
        uint32_t ne = 0;
        for (uint32_t r = 0; r < R->count; ++r) ne = MD_MAX(ne, tpl[4 * (rec[4 * r + 2] & 0x7FFFFFFFu) + 2] + st[r + 1] - st[r]);
        uint32_t* at = (uint32_t*)read_block(fx, R->attrs, (uint64_t)ne * 4u + 4u);
        uint32_t* ty = R->types ? (uint32_t*)read_block(fx, R->types, (uint64_t)ne * 4u + 4u) : NULL;
        for (uint32_t r = 0; r < R->count; ++r)
            for (uint32_t x = st[r]; x < st[r + 1]; ++x) {
                const uint32_t pi = R->first + x, e = tpl[4 * (rec[4 * r + 2] & 0x7FFFFFFFu) + 2] + x - st[r];
                if (pi >= n) continue;
                in_run[pi] = 1;
                run_attr[pi] = rec[4 * r] + at[e];
                if (ty && R->types_radii) { memcpy(&out[pi], &ty[e], 4); in_run[pi] = 2; }
                else if (ty && table) { out[pi] = ty[e] < tn ? table[ty[e]] : 0.0f; in_run[pi] = 2; }
            }
        free(rec); free(st); free(tpl); free(at); free(ty);
    }
    if (P->radius) {
        const uint32_t rs = P->radius_stride ? P->radius_stride : 4;
        uint32_t na = 0;                                  /* the attributes', when per attribute */
        uint32_t held = 0;
        if (P->radius_by_attr) na = P->attr_count ? P->attr_count : n;
        const uint64_t bytes = P->radius_by_attr ? (uint64_t)na * rs : (uint64_t)n * rs;
        uint8_t* r = read_block(fx, P->radius, (bytes + 3u) & ~3ull);     /* no further: a copy past the buffer fails */
        for (uint32_t pi = 0; pi < n; ++pi) {
            if (in_run[pi] == 2) continue;
            uint32_t i = pi;
            if (P->radius_by_attr) i = in_run[pi] ? run_attr[pi] : (attr ? attr[held] : pi);
            if (!in_run[pi]) held++;
            if (rs == 2) { uint16_t t; memcpy(&t, r + 2 * (size_t)i, 2); out[pi] = table && t < tn ? table[t] : 0.0f; continue; }
            float v; memcpy(&v, r + (size_t)rs * i, 4);
            if (!table) { out[pi] = v; continue; }
            uint32_t w; memcpy(&w, &v, 4);
            out[pi] = (w & 0xFFFFu) < tn ? table[w & 0xFFFFu] : 0.0f;
        }
        free(r);
    }
    free(table); free(attr); free(in_run); free(run_attr);
    return out;
}

/* The copy's radii follow their source across regroups: the types' (the
   regroup writes the small molecules' from their kinds) or the caller's
   array, switched with and without a regroup, no flags */
static int radii_wrong(fix_t* fx, const md_render_mol_topo_t* topo, md_gpu_addr_t dyn, const md_render_mol_atoms_t* atoms,
                       const md_render_mol_rep_t* rep, const float* expect) {
    md_render_batch_t b;
    if (md_render_mol_emit(topo, dyn, atoms, rep, &b, 1) != 1) return -1;
    uint8_t* blk = read_block(fx, dyn, topo->dynamic_size);
    uint8_t* ord = point_order_dev(fx, topo, ALL_POINTS(topo));
    const uint32_t* order = (const uint32_t*)ord;
    float* rad = batch_radii(fx, &b);                   /* as md_render reads them */
    int wrong = 0;
    for (uint32_t p = 0; p < topo->point_count; ++p) wrong += rad[p] != expect[order[p]];
    free(blk); free(ord); free(rad);
    return wrong;
}

/* ---- Spacefill's level of detail ------------------------------------------- */

static int count_covered(fix_t* fx, md_render_view_t v, uint32_t W, uint32_t H) {
    uint32_t* id = malloc(W * H * 8);
    int n = -1;
    if (f_read(fx, md_render_view_targets(v).id, id, W * H * 8)) { n = 0; for (uint32_t i = 0; i < W * H; ++i) n += id[2 * i + 1] != 0; }
    free(id);
    return n;
}

/* The topology's levels, host copies (the plan's image goes with its scope) */
typedef struct lod_host_t {
    uint32_t  levels, first, n_static, total;
    uint32_t  lfirst[MD_RENDER_MOL_LOD_LEVELS], count[MD_RENDER_MOL_LOD_LEVELS], keyed[MD_RENDER_MOL_LOD_LEVELS];
    uint32_t  clusters[MD_RENDER_MOL_LOD_LEVELS], kclusters[MD_RENDER_MOL_LOD_LEVELS];
    uint32_t* order;                              /* atom_order: [first + total] */
    uint32_t* range;                              /* [2 total] */
    uint32_t* res;                                /* [total] */
    uint32_t* coff[MD_RENDER_MOL_LOD_LEVELS];
    uint32_t* key[MD_RENDER_MOL_LOD_LEVELS];      /* [0] per static point, [j] per keyed point of level j - 1 (0-based) */
} lod_host_t;

static void* point_order_dev(fix_t* fx, const md_render_mol_topo_t* T, size_t n) {
    uint8_t* topb = read_block(fx, T->base, T->size);
    void* out = point_order(topb, T->base, T, n);
    free(topb);
    return out;
}

static void* lod_copy(const md_render_mol_plan_t* plan, md_gpu_addr_t off, size_t bytes) {
    void* p = malloc(bytes + 4);
    memcpy(p, (const uint8_t*)plan->data + off, bytes);
    return p;
}

static void lod_host_read(lod_host_t* h, const md_render_mol_plan_t* plan) {
    const md_render_mol_topo_t* T = &plan->layout;
    memset(h, 0, sizeof(*h));
    h->levels   = T->lod_levels;
    h->first    = T->point_count + T->derived_count;
    h->n_static = T->point_count - T->small_atom_count;
    h->total    = T->lod_point_count;
    h->order = point_order(plan->data, 0, T, ALL_POINTS(T));
    h->range = lod_copy(plan, T->lod_range, (size_t)h->total * 8);
    h->res   = lod_copy(plan, T->lod_residue, (size_t)h->total * 4);
    for (uint32_t j = 0; j < h->levels; ++j) {
        h->lfirst[j] = T->lod_first[j]; h->count[j] = T->lod_count[j]; h->keyed[j] = T->lod_keyed[j];
        h->clusters[j] = T->lod_cluster_count[j]; h->kclusters[j] = T->lod_keyed_clusters[j];
        h->coff[j] = lod_copy(plan, T->lod_cluster_offset[j], ((size_t)h->clusters[j] + 1) * 4);
        h->key[j]  = lod_copy(plan, T->lod_key[j], (size_t)(j ? T->lod_keyed[j - 1] : h->n_static) * 4);
    }
}

static void lod_host_free(lod_host_t* h) {
    free(h->order); free(h->range); free(h->res);
    for (uint32_t j = 0; j < h->levels; ++j) { free(h->coff[j]); free(h->key[j]); }
}

/* Level j's point k: its index among all the levels' points */
static inline uint32_t lod_at(const lod_host_t* h, uint32_t j, uint32_t k) { return h->lfirst[j] + k; }

static uint32_t residue_of_atom(const md_system_t* sys, uint32_t a) {
    for (size_t r = 0; r < sys->residue.count; ++r)
        if (a >= sys->residue.atom_offset[r] && a < sys->residue.atom_offset[r + 1]) return (uint32_t)r;
    return UINT32_MAX;
}

/* The levels' structure: the first's points partition the static points, keyed by them; each next level's point the
   whole of its children, all in one cluster of the level before; every point of one molecule, standing for an atom
   of its own and the residue of its first; clusters up to 64 points of one molecule, the keyed ones first, of more
   than one point, the rest of one; the last level's none keyed. Problems found, the first few printed. */
static int lod_check(const lod_host_t* h, const md_system_t* sys) {
    int bad = 0;
    #define LOD_BAD(...) do { if (bad++ < 6) printf("    " __VA_ARGS__); } while (0)
    int32_t* mol = molecule_of_atoms(sys);
    uint8_t* seen = calloc(h->n_static + 1, 1);
    for (uint32_t j = 0; j < h->levels; ++j) {
        const uint32_t* co = h->coff[j];
        if (co[0] != 0 || co[h->clusters[j]] != h->count[j]) LOD_BAD("level %u: clusters over %u of %u points\n", j, co[h->clusters[j]], h->count[j]);
        if (co[h->kclusters[j]] != h->keyed[j]) LOD_BAD("level %u: keyed clusters end at %u, not %u\n", j, co[h->kclusters[j]], h->keyed[j]);
        if (j + 1 == h->levels && h->keyed[j]) LOD_BAD("level %u, the last: %u keyed\n", j, h->keyed[j]);
        for (uint32_t c = 0; c < h->clusters[j]; ++c) {
            const uint32_t m = co[c + 1] - co[c];
            if (m == 0 || m > 64) LOD_BAD("level %u cluster %u: %u points\n", j, c, m);
            if (c < h->kclusters[j] && m < 2) LOD_BAD("level %u keyed cluster %u: %u points\n", j, c, m);
            if (c >= h->kclusters[j] && m != 1 && j + 1 < MD_RENDER_MOL_LOD_LEVELS && mol[h->order[h->range[2 * lod_at(h, j, co[c])]]] >= 0) LOD_BAD("level %u cluster %u of a molecule: %u points\n", j, c, m);
            for (uint32_t k = co[c]; k < co[c + 1]; ++k)
                if (mol[h->order[h->range[2 * lod_at(h, j, k)]]] != mol[h->order[h->range[2 * lod_at(h, j, co[c])]]]) LOD_BAD("level %u cluster %u: molecules apart\n", j, c);
        }
        for (uint32_t k = 0; k < h->count[j]; ++k) {
            const uint32_t i = lod_at(h, j, k), p0 = h->range[2 * i], p1 = h->range[2 * i + 1], a = h->order[h->first + i];
            if (p1 <= p0 || p1 > h->n_static) { LOD_BAD("level %u point %u: range %u..%u\n", j, k, p0, p1); continue; }
            bool own = false;
            for (uint32_t q = p0; q < p1; ++q) {
                own |= h->order[q] == a;
                if (mol[h->order[q]] != mol[h->order[p0]]) { LOD_BAD("level %u point %u: atoms of two molecules\n", j, k); break; }
            }
            if (!own) LOD_BAD("level %u point %u stands for atom %u, not its own\n", j, k, a);
            if (h->res[i] != residue_of_atom(sys, h->order[p0])) LOD_BAD("level %u point %u: residue %u, not its first atom's\n", j, k, h->res[i]);
            if (j == 0) {
                for (uint32_t q = p0; q < p1; ++q) {
                    if (seen[q]++) LOD_BAD("static point %u in two points\n", q);
                    if (h->key[0][q] != h->first + i) LOD_BAD("static point %u keyed %u, not %u\n", q, h->key[0][q], h->first + i);
                }
            }
        }
        if (j == 0) for (uint32_t q = 0; q < h->n_static; ++q) if (!seen[q]) { LOD_BAD("static point %u in no point\n", q); break; }
        if (j > 0) {
            /* the children: the keyed points of the level before, each keyed to one point here */
            uint32_t* got = calloc(h->count[j] + 1, 4), *cl = malloc((h->count[j] + 1) * 4);
            for (uint32_t k = 0; k < h->count[j]; ++k) cl[k] = UINT32_MAX;
            uint32_t c = 0;
            for (uint32_t x = 0; x < h->keyed[j - 1]; ++x) {
                while (h->coff[j - 1][c + 1] <= x) ++c;
                const uint32_t y = h->key[j][x] - h->count[j - 1];
                if (h->key[j][x] < h->count[j - 1] || y >= h->count[j]) { LOD_BAD("level %u point %u keyed %u\n", j - 1, x, h->key[j][x]); continue; }
                const uint32_t xi = lod_at(h, j - 1, x), yi = lod_at(h, j, y);
                if (h->range[2 * xi] < h->range[2 * yi] || h->range[2 * xi + 1] > h->range[2 * yi + 1]) LOD_BAD("level %u point %u outside its parent %u\n", j - 1, x, y);
                got[y] += h->range[2 * xi + 1] - h->range[2 * xi];
                if (cl[y] != UINT32_MAX && cl[y] != c) LOD_BAD("level %u point %u over clusters %u and %u\n", j, y, cl[y], c);
                cl[y] = c;
            }
            for (uint32_t y = 0; y < h->count[j]; ++y) {
                const uint32_t yi = lod_at(h, j, y);
                if (got[y] != h->range[2 * yi + 1] - h->range[2 * yi]) LOD_BAD("level %u point %u: children over %u of its %u\n", j, y, got[y], h->range[2 * yi + 1] - h->range[2 * yi]);
            }
            free(got); free(cl);
        }
    }
    #undef LOD_BAD
    free(mol); free(seen);
    return bad;
}

static void lod_print(const lod_host_t* h) {
    printf("    %u static atoms, %u levels:", h->n_static, h->levels);
    for (uint32_t j = 0; j < h->levels; ++j) printf(" %u (%u keyed) in %u clusters%s", h->count[j], h->keyed[j], h->clusters[j], j + 1 < h->levels ? "," : "\n");
}

/* The update's sphere over the atoms order[p0, p1) (md_render_mol.slang,
   lod_points): the centroid, and the radius of the projected area of the
   ellipsoid of the covariance with the atoms' radius in each axis; 0 when
   spread wider than its atoms could be. */
static double fit_sphere_cpu(const md_system_t* sys, const md_system_state_t* state, const uint32_t* order, uint32_t p0, uint32_t p1, double c[3]) {
    const uint32_t m = p1 - p0;
    double s[3] = { 0, 0, 0 }, sd[3] = { 0, 0, 0 }, so[3] = { 0, 0, 0 }, r2 = 0;
    const float* ref = &state->xyz[order[p0]].x;
    for (uint32_t q = p0; q < p1; ++q) {
        const float* x = &state->xyz[order[q]].x;
        double d[3] = { x[0] - ref[0], x[1] - ref[1], x[2] - ref[2] };
        for (int j = 0; j < 3; ++j) { s[j] += d[j]; sd[j] += d[j] * d[j]; }
        so[0] += d[0] * d[1]; so[1] += d[0] * d[2]; so[2] += d[1] * d[2];
        const double r = sys->atom.type.radius[sys->atom.type_idx[order[q]]];
        r2 += r * r;
    }
    double mm[3], cd[3], co[3];
    for (int j = 0; j < 3; ++j) { mm[j] = s[j] / m; cd[j] = fmax(sd[j] / m - mm[j] * mm[j], 0.0) + r2 / m / 5.0; c[j] = ref[j] + mm[j]; }
    co[0] = so[0] / m - mm[0] * mm[1]; co[1] = so[1] / m - mm[0] * mm[2]; co[2] = so[2] / m - mm[1] * mm[2];
    const double i2 = cd[0] * cd[1] + cd[0] * cd[2] + cd[1] * cd[2] - co[0] * co[0] - co[1] * co[1] - co[2] * co[2];
    double rad = sqrt(5.0 * sqrt(fmax(i2, 0.0) / 3.0));
    if (rad > 4.0 * sqrt(r2 / m) * cbrt((double)m)) rad = 0.0;      /* spread (md_render_mol.slang) */
    return rad;
}

/* Every level's points, as the update writes them, against the host's: the worst centroid and radius errors */
static void lod_fit_errors(const lod_host_t* h, const md_system_t* sys, const md_system_state_t* state, const float* pts, double* worst_c, double* worst_r) {
    *worst_c = *worst_r = 0;
    for (uint32_t i = 0; i < h->total; ++i) {
        double c[3];
        const double rad = fit_sphere_cpu(sys, state, h->order, h->range[2 * i], h->range[2 * i + 1], c);
        for (int j = 0; j < 3; ++j) *worst_c = fmax(*worst_c, fabs(c[j] - pts[4 * i + j]));
        *worst_r = fmax(*worst_r, fabs(rad - pts[4 * i + 3]));
    }
}

/* The handover from level m to level m + 1 (m = 0: from the atoms to the first level's points; levels 1-based): the
   lod band set so that its m-th step (MD_RENDER_MOL_LOD_STEP) lies across the middle of the depths of the points of level m + 1, every
   band before wholly passed and every one after not reached (the view far enough for that: its nearest point at
   least as far as the depths' spread). Drawn, against the same batches unfaded with the visibility the THIN hashes
   give each element by the point at level m + 1 that stands for it: a child out where its parent is in, to the bit.
   Returns the mismatched pixels (-1: no draw), and how many of the level's points took over. */
static int lod_handover(fix_t* fx, const lod_host_t* h, const md_render_mol_topo_t* topo, md_gpu_addr_t dyn, const md_render_mol_atoms_t* atoms,
                        const float* pts, uint32_t n_atoms, uint32_t m, md_render_camera_t cam, uint32_t W, uint32_t H, const uint64_t content[],
                        uint32_t* took, uint32_t* parents) {
    const uint32_t lv = m;                         /* the parents' level, 0-based */
    const uint32_t np = h->count[lv];
    const float px = fabsf(cam.proj[5]) * 0.5f * (float)H;
    float* d = malloc((np + 1) * 4);
    float dmin = 1e30f, dmax = 0;
    for (uint32_t y = 0; y < np; ++y) {
        const float* p = pts + 4 * lod_at(h, lv, y);
        d[y] = -(cam.view[2] * p[0] + cam.view[6] * p[1] + cam.view[10] * p[2] + cam.view[14]);
        dmin = fminf(dmin, d[y]); dmax = fmaxf(dmax, d[y]);
    }
    float band[2] = { px / (dmin + 0.3f * (dmax - dmin)), px / (dmin + 0.7f * (dmax - dmin)) };
    const uint32_t words = (n_atoms + 31) / 32;
    uint32_t* bits = malloc(4 * (size_t)words * 4);        /* children, parents, all, none */
    for (int tries = 0; ; ++tries) {
        float ab[2];
        fade_ab(band, px, false, ab);
        double margin = 1e30;
        memset(bits, 0, 4 * (size_t)words * 4);
        memset(bits + 2 * words, 0xFF, (size_t)words * 4);
        *took = 0;
        for (uint32_t y = 0; y < np; ++y) {
            const uint32_t ya = h->order[h->first + lod_at(h, lv, y)];
            const float t = fade_t_cpu(ab, d[y]), hv = fade_h_cpu(ya);
            if (t > 0.0f && t < 1.0f) margin = fmin(margin, fabs((double)hv - t));
            if (hv < t) { (*took)++; bits[words + ya / 32] |= 1u << (ya % 32); }
        }
        /* the children visible where their parent is not */
        const uint32_t nc = m == 0 ? h->n_static : h->keyed[lv - 1];
        for (uint32_t x = 0; x < nc; ++x) {
            const uint32_t y  = m == 0 ? h->key[0][x] - h->first : h->key[lv][x] - h->count[lv - 1];
            const uint32_t ya = h->order[h->first + lod_at(h, lv, y)];
            const uint32_t xa = m == 0 ? h->order[x] : h->order[h->first + lod_at(h, lv - 1, x)];
            if (!((bits[words + ya / 32] >> (ya % 32)) & 1u)) bits[xa / 32] |= 1u << (xa % 32);
        }
        if (margin >= 1e-4 || tries > 200) break;
        band[1] *= 0.9993f;
    }
    *parents = np;
    md_gpu_addr_t V[4];
    for (int k = 0; k < 4; ++k) V[k] = f_buf(fx, bits + (size_t)k * words, (size_t)words * 4);
    md_render_mol_rep_t rep = {0};
    rep.key  = 7;
    rep.type = MD_RENDER_MOL_REP_SPACEFILL;
    rep.params.spacefill.radius_scale = 1.0f;
    rep.params.spacefill.lod[0] = band[0] / powf(MD_RENDER_MOL_LOD_STEP, (float)m);
    rep.params.spacefill.lod[1] = band[1] / powf(MD_RENDER_MOL_LOD_STEP, (float)m);
    rep.color.mode = MD_RENDER_COLOR_UNIFORM;
    rep.color.uniform = 0xFF8080FFu;
    md_render_batch_t b[2 + 2 * MD_RENDER_MOL_LOD_LEVELS], r[2 + 2 * MD_RENDER_MOL_LOD_LEVELS];
    const uint32_t nb = md_render_mol_emit(topo, dyn, atoms, &rep, b, 2 + 2 * MD_RENDER_MOL_LOD_LEVELS);
    int diff = -1;
    if (nb) {
        memcpy(r, b, nb * sizeof(b[0]));
        for (uint32_t k = 0; k < nb; ++k) {
            memset(&r[k].fade, 0, sizeof(r[k].fade));
            const uint32_t part = (uint32_t)(b[k].key & 0xFFu);
            md_gpu_addr_t v = V[2];
            if (part == MD_RENDER_MOL_PART_ATOMS) v = m == 0 ? V[0] : V[3];
            else if (part >= MD_RENDER_MOL_PART_LOD) {
                const uint32_t j = (part - MD_RENDER_MOL_PART_LOD) / 2, rest = (part - MD_RENDER_MOL_PART_LOD) & 1u;
                if (j + 1 < m)       v = rest ? V[2] : V[3];       /* levels before: the keyed passed on, the rest stay */
                else if (j + 1 == m) v = rest ? V[2] : V[0];       /* the children's level */
                else if (j == m)     v = V[1];                     /* the parents' */
                else                 v = V[3];
            }
            r[k].points.visible[0].data = v;
        }
        md_render_view_t ref = md_render_view_create(fx->r, "visibility bits");
        md_render_frame_t f  = frame_of(W, H, cam, b, nb);
        md_render_frame_t fr = frame_of(W, H, cam, r, nb);
        memcpy(f.content, content, sizeof(f.content));
        memcpy(fr.content, content, sizeof(fr.content));
        f.content[MD_RENDER_CONTENT_GEOMETRY] += 100 + m;
        fr.content[MD_RENDER_CONTENT_GEOMETRY] += 200 + m;
        if (md_render_view_draw(fx->gfx, ref, &fr, NULL) && md_render_view_draw(fx->gfx, fx->view, &f, NULL)) {
            md_gpu_stream_sync(fx->gfx);
            int covered = 0;
            diff = compare_views(fx, fx->view, ref, W, H, &covered);
            printf("    level %u to %u across %.2f .. %.2f px/A: %u of %u as their sphere, %d pixels covered, %d differ\n", m, m + 1,
                   rep.params.spacefill.lod[0] * powf(MD_RENDER_MOL_LOD_STEP, (float)m), rep.params.spacefill.lod[1] * powf(MD_RENDER_MOL_LOD_STEP, (float)m), *took, np, covered, diff);
        }
        md_render_view_destroy(fx->gfx, ref);
    }
    for (int k = 0; k < 4; ++k) md_gpu_free(fx->gfx, V[k]);
    free(d); free(bits);
    return diff;
}

/* A camera down -z at the static atoms' centre, from `dist` beyond the
   nearest atom */
static md_render_camera_t lod_camera(const lod_host_t* h, const md_system_state_t* state, uint32_t n, uint32_t W, uint32_t Hh, double dist, double* zspan) {
    cam_t c = { .tan_half = 0.5f, .aspect = (float)W / Hh, .n = 1.0f };
    md_render_camera_t cam = make_camera(&c);
    double ctr[3] = { 0, 0, 0 }, zmax = -1e30, zmin = 1e30;
    for (uint32_t q = 0; q < h->n_static; ++q) for (int j = 0; j < 3; ++j) ctr[j] += (&state->xyz[h->order[q]].x)[j] / h->n_static;
    for (uint32_t i = 0; i < n; ++i) { zmax = fmax(zmax, state->xyz[i].z); zmin = fmin(zmin, state->xyz[i].z); }
    if (zspan) *zspan = zmax - zmin;
    cam.view[12] = (float)-ctr[0]; cam.view[13] = (float)-ctr[1]; cam.view[14] = (float)-(zmax + dist);
    return cam;
}

/* The levels of residues of more than 16 carbons: the first's pieces of
   consecutive atoms of up to 10, about equal, a point each, ended too where
   the next atom is not within two bonds of the piece. One of 134 carbons
   packed in a chain (a lipid's size) is 14 points of 9 or 10 atoms, across
   the clusters it is packed into; one of 268 in two halves 600 A apart (two
   lipids a file made one residue: a molecule each, a residue of copies) is
   pieces of either half alone, all drawn, 14 of 9 or 10 each; one of 600 is
   60 of 10. Up the levels, the packed 134 comes to one
   sphere, and none spans the halves. */
static void pdb_blob(md_array(char)* text, md_allocator_i* alloc, int* serial, const char* res, int seq, int n, float x0, float x1) {
    for (int i = 0; i < n; ++i) {
        const bool  two = x0 != x1;                     /* two halves, each packed */
        const float ox = two && i >= n / 2 ? x1 : x0;
        const int   j  = two ? i % (n / 2) : i;
        /* a chain: a helix of radius 3 A, each atom 1.45 A on from the one before (bonded to it alone: the next
           but one 2.8 A off, the turn above as far) */
        const float t = 0.49f * (float)j;
        char line[96];
        snprintf(line, sizeof(line), "ATOM  %5d  C   %-4sA%4d    %8.3f%8.3f%8.3f  1.00  0.00           C\n", *serial % 100000, res, seq,
                 ox + 3.0f * cosf(t), 3.0f * sinf(t), 0.22f * (float)j);
        md_array_push_array(*text, line, strlen(line), alloc);
        *serial += 1;
    }
}

UTEST(render, mol_lod_of_large_residues) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_array(char) text = 0;
    int serial = 1;
    pdb_blob(&text, alloc, &serial, "LIG", 1, 134, 0.0f, 0.0f);        /* packed */
    pdb_blob(&text, alloc, &serial, "LIG", 2, 268, 100.0f, 700.0f);    /* two halves far apart */
    pdb_blob(&text, alloc, &serial, "BIG", 3, 600, 300.0f, 300.0f);    /* packed, past 512 */
    md_array_push_array(text, "END\n", 4, alloc);
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(md_pdb_system_init_from_str(&sys, &state, (md_str_t){ text, md_array_size(text) }, NULL));
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
    ASSERT_EQ((size_t)3, sys.residue.count);
    uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};

    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    ASSERT_EQ(0u, plan.layout.small_atom_count);
    lod_host_t h;
    lod_host_read(&h, &plan);
    lod_print(&h);
    EXPECT_EQ(0, lod_check(&h, &sys));
    ASSERT_GE(h.levels, 3u);
    ASSERT_EQ(14u + 28u + 60u, h.count[0]);
    uint32_t sizes[3][2] = { { 99, 0 }, { 99, 0 }, { 99, 0 } };     /* the pieces' least and most atoms, per residue */
    uint32_t across = 0;
    for (uint32_t k = 0; k < h.count[0]; ++k) {
        const uint32_t p0 = h.range[2 * k], p1 = h.range[2 * k + 1], r = h.res[k], m = p1 - p0;
        ASSERT_LT(r, 3u);
        sizes[r][0] = MD_MIN(sizes[r][0], m);
        sizes[r][1] = MD_MAX(sizes[r][1], m);
        if (r == 1) across += p0 < 134u + 134u && p1 > 134u + 134u;     /* the second residue's halves: its points 134 .. */
    }
    EXPECT_EQ(9u, sizes[0][0]);  EXPECT_EQ(10u, sizes[0][1]);
    EXPECT_EQ(9u, sizes[1][0]);  EXPECT_EQ(10u, sizes[1][1]);
    EXPECT_EQ(10u, sizes[2][0]); EXPECT_EQ(10u, sizes[2][1]);
    EXPECT_EQ(0u, across);
    /* the packed chain one sphere at some level (it stays there); nothing at any level spans the halves */
    uint32_t whole = 0, span = 0;
    for (uint32_t i = 0; i < h.total; ++i) {
        whole += h.range[2 * i] == 0 && h.range[2 * i + 1] == 134u;
        span  += h.range[2 * i] < 268u && h.range[2 * i + 1] > 268u;
    }
    EXPECT_EQ(1u, whole);
    EXPECT_EQ(0u, span);
    md_gpu_mem_t mem = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size);
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, mem.gpu, content));
    md_temp_end(temp);

    const uint32_t n = (uint32_t)sys.atom.count;
    md_gpu_addr_t P = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, (size_t)n * 12).gpu;
    ASSERT_TRUE(md_render_mol_upload_state(fx.gfx, P, &state, content));
    md_render_mol_atoms_t atoms = {0};
    atoms.position = P;
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, 0, content));
    md_gpu_stream_sync(fx.gfx);
    float* perr = NULL;
    float* pts = read_points(&fx, &topo, dyn, h.first, h.total, &perr);
    float ptol = 0.0f;                                   /* the packing's error (of the points the pieces are of, alike) */
    {
        float* aerr = NULL;
        free(read_points(&fx, &topo, dyn, 0, h.first + h.total, &aerr));
        for (uint32_t i = 0; i < h.first + h.total; ++i) ptol = MD_MAX(ptol, aerr[i]);
        free(aerr);
    }
    free(perr);
    (void)ptol;
    ASSERT_TRUE(pts != NULL);
    /* the pieces' radii: of 10 carbons along the chain, about 3.5 A; none across the halves to be 0, nor any level's */
    float lo = 1e9f, hi = 0.0f;
    uint32_t zero = 0;
    for (uint32_t i = 0; i < h.total; ++i) {
        const float r = pts[4 * i + 3];
        if (r == 0.0f) { zero++; continue; }
        if (i < h.count[0]) { lo = MD_MIN(lo, r); hi = MD_MAX(hi, r); }
    }
    printf("    piece radii %.2f to %.2f A, %u points not drawn\n", lo, hi, zero);
    EXPECT_EQ(0u, zero);
    EXPECT_GT(lo, 1.5f);
    EXPECT_LT(hi, 6.0f);
    free(pts);
    lod_host_free(&h);
    md_render_mol_destroy(kernels);
    md_vm_arena_destroy(alloc);
    f_close(&fx);
}

/* The levels of real lipids: DPPC (50 united atoms: choline, phosphate,
   glycerol, two 16-carbon tails, in that order, the file's ends of one tail
   and start of the other's ester far apart). The first level: each lipid
   pieces of about 10 carbons' weight, each of atoms near each other (every
   atom after its first within two bonds of one before it in the piece:
   the choline's methyls come before their N), none spread out (a radius under 6 A where the whole lipid's is about 11). The second:
   a sphere per lipid, the last (a molecule down to one sphere goes no
   further), not keyed. Across the band to it the pieces hand over lipid by
   lipid, with the cell's images. */
UTEST(render, mol_lod_of_lipids) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(load_system(&sys, &state, MD_UNITTEST_DATA_DIR "/dppc64.pdb"));
    uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};
    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    lod_host_t h;
    lod_host_read(&h, &plan);
    lod_print(&h);
    EXPECT_EQ(0, lod_check(&h, &sys));
    ASSERT_GE(h.levels, 1u);
    uint32_t lipids = 0, pieces = 0, most = 0, broken = 0, per_lipid_max = 0, per = 0, last_res = UINT32_MAX;
    for (uint32_t k = 0; k < h.count[0]; ++k) {
        const uint32_t r = h.res[k];
        if (r == UINT32_MAX) continue;
        const md_str_t rn = md_system_residue_name(&sys, r);
        if (rn.len < 3 || strncmp(rn.ptr, "DPP", 3) != 0) continue;
        if (r != last_res) { lipids++; per_lipid_max = MD_MAX(per_lipid_max, per); per = 0; last_res = r; }
        per++; pieces++;
        const uint32_t p0 = h.range[2 * k], p1 = h.range[2 * k + 1];
        most = MD_MAX(most, p1 - p0);
        for (uint32_t j = p0 + 1; j < p1; ++j) {
            bool near = false;
            md_bond_iter_t it = md_bond_iter(&sys.bond, h.order[j]);
            for (; md_bond_iter_has_next(&it); md_bond_iter_next(&it)) {
                const uint32_t b = (uint32_t)md_bond_iter_atom_index(&it);
                for (uint32_t i = p0; i < j; ++i) near |= h.order[i] == b;
                md_bond_iter_t jt = md_bond_iter(&sys.bond, b);
                for (; md_bond_iter_has_next(&jt); md_bond_iter_next(&jt))
                    for (uint32_t i = p0; i < j; ++i) near |= h.order[i] == (uint32_t)md_bond_iter_atom_index(&jt);
            }
            broken += !near;
        }
    }
    per_lipid_max = MD_MAX(per_lipid_max, per);
    printf("    %u lipids: %u pieces (up to %u a lipid), up to %u atoms; %u atoms not near their piece\n", lipids, pieces, per_lipid_max, most, broken);
    EXPECT_EQ(64u, lipids);
    EXPECT_LE(most, 12u);
    EXPECT_GE(pieces, 64u * 5u);
    EXPECT_LE(per_lipid_max, 7u);
    EXPECT_EQ(0u, broken);
    ASSERT_EQ(3u, h.levels);                                /* pieces, pairs of them or so, the lipids */
    EXPECT_EQ(64u, h.count[2]);
    EXPECT_EQ(0u, h.keyed[2]);
    EXPECT_EQ(h.count[1], h.keyed[1]);
    EXPECT_EQ(h.count[0], h.keyed[0]);

    md_gpu_mem_t mem = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size);
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, mem.gpu, content));
    md_temp_end(temp);
    const uint32_t n = (uint32_t)sys.atom.count;
    md_gpu_addr_t P = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, (size_t)n * 12).gpu;
    ASSERT_TRUE(md_render_mol_upload_state(fx.gfx, P, &state, content));
    md_render_mol_atoms_t atoms = {0};
    atoms.position = P;
    md_render_mol_frame_cell(atoms.cell, &state.unitcell);         /* lipids across the box's faces, whole */
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, 0, content));
    md_gpu_stream_sync(fx.gfx);
    float* perr = NULL;
    float* pts = read_points(&fx, &topo, dyn, h.first, h.total, &perr);
    float ptol = 0.0f;                                   /* the packing's error (of the points the pieces are of, alike) */
    {
        float* aerr = NULL;
        free(read_points(&fx, &topo, dyn, 0, h.first + h.total, &aerr));
        for (uint32_t i = 0; i < h.first + h.total; ++i) ptol = MD_MAX(ptol, aerr[i]);
        free(aerr);
    }
    free(perr);
    (void)ptol;
    ASSERT_TRUE(pts != NULL);
    float hi[2] = { 0, 0 }, lo1 = 1e9f;
    uint32_t zero = 0;
    for (uint32_t i = 0; i < h.total; ++i) {
        const uint32_t j = i < h.count[0] ? 0 : 1;
        zero += pts[4 * i + 3] == 0.0f;
        if (j && i < h.count[0] + h.count[1]) continue;     /* the pieces' pairs: neither */
        hi[j] = MD_MAX(hi[j], pts[4 * i + 3]);
        if (j) lo1 = MD_MIN(lo1, pts[4 * i + 3]);
    }
    printf("    piece radii up to %.2f A, a lipid's %.2f to %.2f A, %u not drawn\n", hi[0], lo1, hi[1], zero);
    EXPECT_LT(hi[0], 6.0f);
    EXPECT_GT(lo1, hi[0] * 0.8f);
    EXPECT_LT(hi[1], 14.0f);
    EXPECT_EQ(0u, zero);

    /* to the lipids' spheres, against the bits (the band stepped twice, over the lipids' depths) */
    const uint32_t W = 160, H = 120;
    double zspan = 0;
    md_render_camera_t cam = lod_camera(&h, &state, n, W, H, 0.0, &zspan);
    cam = lod_camera(&h, &state, n, W, H, zspan * 1.2 + 20.0, NULL);
    uint32_t took = 0, parents = 0;
    EXPECT_EQ(0, lod_handover(&fx, &h, &topo, dyn, &atoms, pts, n, 2, cam, W, H, content, &took, &parents));
    EXPECT_GT(took, parents / 10);
    EXPECT_LT(took, parents - parents / 10);

    free(pts);
    lod_host_free(&h);
    md_render_mol_destroy(kernels);
    md_vm_arena_destroy(alloc);
    f_close(&fx);
}

/* Spacefill's level of detail on a protein with its crystal waters (1a64):
   the levels' structure; every level's centroids and radii as the update
   writes them; at each handover (the atoms to the first level, each level to
   the next with points enough to split) the same image as the batches
   unfaded with each element given by visibility bits by its parent's depth
   and hash, to the bit; the emitted batches (the water's atoms apart). A pick
   on a sphere is its residue's. Seen from far, the first two levels' spheres
   cover about what their atoms do (0.96 and 1.10 of it), the coarser ones,
   a sphere for half a chain or all of it, more (1.33 and 1.23): no sphere
   follows a domain's clefts. */
UTEST(render, mol_spacefill_lod) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(load_system(&sys, &state, MD_UNITTEST_DATA_DIR "/1a64.pdb"));
    const uint32_t n = (uint32_t)sys.atom.count;
    uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};

    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    ASSERT_GT(plan.layout.small_atom_count, 0u);
    lod_host_t h;
    lod_host_read(&h, &plan);
    lod_print(&h);
    EXPECT_EQ(0, lod_check(&h, &sys));
    ASSERT_GE(h.levels, 3u);
    EXPECT_LE(h.count[1], h.count[0] / 4);
    md_gpu_mem_t mem = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size);
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, mem.gpu, content));
    md_temp_end(temp);

    md_gpu_addr_t P = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, (size_t)n * 12).gpu;
    ASSERT_TRUE(md_render_mol_upload_state(fx.gfx, P, &state, content));
    md_render_mol_atoms_t atoms = {0};
    atoms.position = P;
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, 0, content));
    md_gpu_stream_sync(fx.gfx);
    float* perr = NULL;
    float* pts = read_points(&fx, &topo, dyn, h.first, h.total, &perr);
    float ptol = 0.0f;                                   /* the packing's error (of the points the pieces are of, alike) */
    {
        float* aerr = NULL;
        free(read_points(&fx, &topo, dyn, 0, h.first + h.total, &aerr));
        for (uint32_t i = 0; i < h.first + h.total; ++i) ptol = MD_MAX(ptol, aerr[i]);
        free(aerr);
    }
    free(perr);
    (void)ptol;
    ASSERT_TRUE(pts != NULL);
    {
        double wc, wr;
        lod_fit_errors(&h, &sys, &state, pts, &wc, &wr);
        EXPECT_LT(wc, 1e-4 + 2.0 * ptol);
        EXPECT_LT(wr, 1e-4 + 2.0 * ptol);
        printf("    centroids within %.2g A, radii within %.2g A of the host's\n", wc, wr);
    }

    /* The batches: no band, the atoms; with one, the static atoms keyed, the water's apart, a batch or two per level */
    md_render_mol_rep_t rep = {0};
    rep.key  = 7;
    rep.type = MD_RENDER_MOL_REP_SPACEFILL;
    rep.params.spacefill.radius_scale = 1.0f;
    rep.color.mode = MD_RENDER_COLOR_UNIFORM;
    rep.color.uniform = 0xFF8080FFu;
    md_render_batch_t b[2 + 2 * MD_RENDER_MOL_LOD_LEVELS];
    ASSERT_EQ(1u, md_render_mol_emit(&topo, dyn, &atoms, &rep, b, 2 + 2 * MD_RENDER_MOL_LOD_LEVELS));
    md_render_batch_t atoms_only = b[0];
    rep.params.spacefill.lod[0] = 4.0f; rep.params.spacefill.lod[1] = 3.0f;
    const uint32_t nb = md_render_mol_emit(&topo, dyn, &atoms, &rep, b, 2 + 2 * MD_RENDER_MOL_LOD_LEVELS);
    {
        uint32_t expect = 2;
        for (uint32_t j = 0; j < h.levels; ++j) expect += (h.keyed[j] != 0) + (h.count[j] > h.keyed[j]);
        ASSERT_EQ(expect, nb);
        EXPECT_EQ((uint64_t)7 << 8 | MD_RENDER_MOL_PART_ATOMS, b[0].key);
        EXPECT_EQ((uint64_t)7 << 8 | MD_RENDER_MOL_PART_SMALL_ATOMS, b[1].key);
        EXPECT_EQ(h.n_static, b[0].count);
        EXPECT_EQ(topo.lod_key[0], b[0].fade.key);
        EXPECT_EQ(0u, b[1].fade.mode);
        uint32_t k = 2;
        float s = 1.0f;
        for (uint32_t j = 0; j < h.levels; ++j, s *= MD_RENDER_MOL_LOD_STEP) {
            if (h.keyed[j]) {
                EXPECT_EQ((uint64_t)7 << 8 | (MD_RENDER_MOL_PART_LOD + 2 * j), b[k].key);
                EXPECT_EQ(h.keyed[j], b[k].count);
                EXPECT_EQ(topo.lod_key[j + 1], b[k].fade.key);
                EXPECT_NEAR(4.0f * s, b[k].fade.in[0], 1e-5f);
                EXPECT_NEAR(3.0f * MD_RENDER_MOL_LOD_STEP * s, b[k].fade.out[1], 1e-5f);
                k++;
            }
            if (h.count[j] > h.keyed[j]) {
                EXPECT_EQ((uint64_t)7 << 8 | (MD_RENDER_MOL_PART_LOD + 2 * j + 1), b[k].key);
                EXPECT_EQ(h.count[j] - h.keyed[j], b[k].count);
                EXPECT_EQ(0u, b[k].fade.key);
                EXPECT_EQ(0.0f, b[k].fade.out[0]);
                k++;
            }
        }
    }

    /* The handovers */
    const uint32_t W = 160, H = 120;
    double zspan = 0;
    md_render_camera_t cam = lod_camera(&h, &state, n, W, H, 0.0, &zspan);
    cam = lod_camera(&h, &state, n, W, H, fmax(40.0, zspan * 1.2), NULL);
    for (uint32_t m = 0; m < h.levels; ++m) {
        if (h.count[m] < 10) continue;
        uint32_t took = 0, parents = 0;
        EXPECT_EQ(0, lod_handover(&fx, &h, &topo, dyn, &atoms, pts, n, m, cam, W, H, content, &took, &parents));
        EXPECT_GT(took, parents / 10);
        EXPECT_LT(took, parents - parents / 10);
    }

    /* Licorice: the same levels as splats, the first's band to the second its own (lod_far), the next ones stepped from
       it; a far band not past lod's end, or wider than a step, refused */
    {
        md_render_mol_rep_t lr = rep;
        lr.type = MD_RENDER_MOL_REP_LICORICE;
        memset(&lr.params, 0, sizeof(lr.params));
        lr.params.licorice.radius = 0.3f;
        lr.params.licorice.lod[0] = 4.0f; lr.params.licorice.lod[1] = 3.0f;
        lr.params.licorice.lod_far[0] = 1.2f; lr.params.licorice.lod_far[1] = 0.9f;
        md_render_batch_t lb[64];
        const uint32_t ln = md_render_mol_emit(&topo, dyn, &atoms, &lr, lb, 64);
        ASSERT_GT(ln, 2u);
        ASSERT_LE(ln, 64u);
        uint32_t levels_seen = 0;
        for (uint32_t k = 0; k < ln; ++k) {
            const uint32_t part = (uint32_t)(lb[k].key & 0xFFu) - MD_RENDER_MOL_PART_LOD;
            if (part >= 2u * MD_RENDER_MOL_LOD_LEVELS) continue;
            const uint32_t j = part / 2;
            const float s = j == 0 ? 1.0f : powf(MD_RENDER_MOL_LOD_STEP, (float)(j - 1));
            const float in0 = j == 0 ? 4.0f : 1.2f * s, in1 = j == 0 ? 3.0f : 0.9f * s;
            EXPECT_GT(lb[k].style.spheres.splat, 0.0f);
            EXPECT_NEAR(in0, lb[k].fade.in[0], 1e-5f);
            EXPECT_NEAR(in1, lb[k].fade.in[1], 1e-5f);
            if ((part & 1u) == 0) {                       /* keyed: out across the next level's band */
                const float t = j == 0 ? 1.0f : MD_RENDER_MOL_LOD_STEP;
                EXPECT_NEAR(j == 0 ? 1.2f : in0 * t, lb[k].fade.out[0], 1e-5f);
                EXPECT_NEAR(j == 0 ? 0.9f : in1 * t, lb[k].fade.out[1], 1e-5f);
            }
            levels_seen |= 1u << j;
        }
        EXPECT_EQ((1u << h.levels) - 1u, levels_seen);
        lr.params.licorice.lod_far[0] = 3.5f;             /* past lod's end */
        EXPECT_EQ(0u, md_render_mol_emit(&topo, dyn, &atoms, &lr, lb, 64));
        lr.params.licorice.lod_far[0] = 1.6f;             /* wider than a step */
        EXPECT_EQ(0u, md_render_mol_emit(&topo, dyn, &atoms, &lr, lb, 64));
    }

    /* From far, each level's spheres, unfaded: a pick is a residue's, and they cover about what the atoms do */
    md_render_view_t ref = md_render_view_create(fx.r, "atoms");
    cam = lod_camera(&h, &state, n, W, H, 250.0, NULL);
    {
        md_render_batch_t a = atoms_only;
        a.count = h.n_static;
        a.cluster_count = topo.atom_cluster_count - topo.grid_cells;
        md_render_frame_t fo = frame_of(W, H, cam, &a, 1);
        memcpy(fo.content, content, sizeof(content));
        fo.content[MD_RENDER_CONTENT_GEOMETRY] += 1;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fo, NULL));
    }
    md_gpu_stream_sync(fx.gfx);
    const int cov_atoms = count_covered(&fx, ref, W, H);
    EXPECT_GT(cov_atoms, 200);
    rep.params.spacefill.lod[0] = 4.0f; rep.params.spacefill.lod[1] = 3.0f;
    ASSERT_EQ(nb, md_render_mol_emit(&topo, dyn, &atoms, &rep, b, 2 + 2 * MD_RENDER_MOL_LOD_LEVELS));
    for (uint32_t j = 0; j < h.levels; ++j) {
        md_render_batch_t lv[2];
        uint32_t m = 0;
        for (uint32_t k = 2; k < nb; ++k)
            if ((uint32_t)(b[k].key & 0xFFu) - MD_RENDER_MOL_PART_LOD < 2u * MD_RENDER_MOL_LOD_LEVELS &&
                ((uint32_t)(b[k].key & 0xFFu) - MD_RENDER_MOL_PART_LOD) / 2 == j) { lv[m] = b[k]; memset(&lv[m].fade, 0, sizeof(lv[m].fade)); m++; }
        md_render_frame_t fo = frame_of(W, H, cam, lv, m);
        memcpy(fo.content, content, sizeof(content));
        fo.content[MD_RENDER_CONTENT_GEOMETRY] += 10 + j;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &fo, NULL));
        md_gpu_stream_sync(fx.gfx);
        const int cov = count_covered(&fx, fx.view, W, H);
        printf("    from 250 A: level %u's %u spheres cover %d pixels, the atoms %d\n", j + 1, h.count[j], cov, cov_atoms);
        EXPECT_NEAR(1.0, (double)cov / cov_atoms, j < 2 ? 0.15 : 0.4);      /* a sphere for a domain: its outline, not its clefts */
        uint32_t* id = malloc(W * H * 8);
        ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).id, id, W * H * 8));
        uint32_t picked = 0, seen = 0;
        for (uint32_t i = 0; i < W * H && picked < 8; ++i) {
            if (!id[2 * i + 1] || seen++ % 13) continue;
            md_render_pick_t pk;
            md_render_mol_hit_t hit;
            ASSERT_TRUE(f_pick(&fx, i % W, i / W, &pk));
            ASSERT_TRUE(md_render_mol_decode_pick(&pk, &hit));
            EXPECT_EQ(MD_RENDER_MOL_HIT_RESIDUE, hit.kind);
            ASSERT_LT(hit.residue, (uint32_t)sys.residue.count);
            EXPECT_LT(hit.atom, n);
            picked++;
        }
        free(id);
        EXPECT_GT(picked, 0u);
    }

    /* The level of detail's colours (md_render_mol_lod_colors): each point the mean of its atoms' (rgb in squares),
       flat, in pages and past an atom base alike; drawn, the levels' spheres take them: atoms all grey, as grey uniform; a third of them
       red, the rest blue, every sphere of more than one atom a mix, where its first atom's colour alone was pure */
    {
        uint32_t* ac = malloc((size_t)n * 4);
        for (uint32_t i = 0; i < n; ++i) ac[i] = i % 3 == 0 ? 0xFF0000FFu : 0xFFFF0000u;
        md_render_paged_t pc = { .data = f_buf(&fx, ac, (size_t)n * 4) };
        const md_gpu_addr_t LC = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, (size_t)h.total * 4).gpu;
        const md_gpu_addr_t LP = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, (size_t)h.total * 4).gpu;
        ASSERT_TRUE(md_render_mol_lod_colors(kernels, fx.gfx, &topo, &pc, 0, NULL, LC));
        const uint32_t np = (n + 31) / 32;
        uint32_t* pg = malloc((size_t)np * 4);
        for (uint32_t i = 0; i < np; ++i) pg[i] = i;
        md_render_paged_t pp = pc;
        pp.pages = f_buf(&fx, pg, (size_t)np * 4);
        pp.page_shift = 5;
        ASSERT_TRUE(md_render_mol_lod_colors(kernels, fx.gfx, &topo, &pp, 0, NULL, LP));
        /* a molecule's past atom_base: the colours one on, the same means */
        uint32_t* as = malloc(((size_t)n + 1) * 4);
        as[0] = 0xFF00FF00u;
        memcpy(as + 1, ac, (size_t)n * 4);
        md_render_paged_t ps = { .data = f_buf(&fx, as, ((size_t)n + 1) * 4) };
        const md_gpu_addr_t LS = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, (size_t)h.total * 4).gpu;
        ASSERT_TRUE(md_render_mol_lod_colors(kernels, fx.gfx, &topo, &ps, 1, NULL, LS));
        md_gpu_stream_sync(fx.gfx);
        uint32_t* gots = malloc((size_t)h.total * 4);
        ASSERT_TRUE(f_read_buf(&fx, LS, gots, (size_t)h.total * 4));
        md_gpu_free(fx.gfx, LS);
        free(as);
        uint32_t* got = malloc((size_t)h.total * 4);
        uint32_t* gotp = malloc((size_t)h.total * 4);
        ASSERT_TRUE(f_read_buf(&fx, LC, got, (size_t)h.total * 4));
        ASSERT_TRUE(f_read_buf(&fx, LP, gotp, (size_t)h.total * 4));
        int bad = 0, same = 0;
        for (uint32_t k = 0; k < h.total; ++k) {
            const uint32_t p0 = h.range[2 * k], p1 = h.range[2 * k + 1];
            double m[4] = {0};
            for (uint32_t q = p0; q < p1; ++q) {
                const uint32_t c = ac[h.order[q]];
                for (int ch = 0; ch < 4; ++ch) { const double f = ((c >> (8 * ch)) & 255u) / 255.0; m[ch] += ch < 3 ? f * f : f; }
            }
            for (int ch = 0; ch < 4; ++ch) {
                double e = m[ch] / (double)MD_MAX(p1 - p0, 1u);
                if (ch < 3) e = sqrt(e);
                if (fabs(e * 255.0 - (double)((got[k] >> (8 * ch)) & 255u)) > 1.01) bad++;
            }
            same += got[k] == gotp[k] && got[k] == gots[k];
        }
        EXPECT_EQ(0, bad);
        EXPECT_EQ((int)h.total, same);

        /* drawn: level 1's spheres from 250 A */
        md_render_view_t pv = md_render_view_create(fx.r, "lod colours");
        uint32_t* c0 = malloc(W * H * 4);
        uint32_t* c1 = malloc(W * H * 4);
        int gen = 0;
        #define DRAW_LEVEL1(view, r, out) do {                                                                          \
            md_render_batch_t lb[2 + 2 * MD_RENDER_MOL_LOD_LEVELS], lv[2];                                          \
            const uint32_t nl = md_render_mol_emit(&topo, dyn, &atoms, &(r), lb, 2 + 2 * MD_RENDER_MOL_LOD_LEVELS);  \
            uint32_t m = 0;                                                                                          \
            for (uint32_t k = 2; k < nl; ++k)                                                                        \
                if ((uint32_t)(lb[k].key & 0xFFu) - MD_RENDER_MOL_PART_LOD < 2u) { lv[m] = lb[k]; memset(&lv[m].fade, 0, sizeof(lv[m].fade)); m++; } \
            md_render_frame_t fo = frame_of(W, H, cam, lv, m);                                                       \
            memcpy(fo.content, content, sizeof(content));                                                            \
            fo.content[MD_RENDER_CONTENT_GEOMETRY] += 100 + gen;                                                     \
            fo.content[MD_RENDER_CONTENT_APPEARANCE] += 100 + gen++;                                                 \
            ASSERT_TRUE(md_render_view_draw(fx.gfx, view, &fo, NULL));                                               \
            md_gpu_stream_sync(fx.gfx);                                                                              \
            ASSERT_TRUE(f_read(&fx, md_render_view_targets(view).color, out, W * H * 4));                           \
        } while (0)
        md_render_mol_rep_t rc = rep;
        rc.color.mode = MD_RENDER_COLOR_POINTS;
        rc.atom_color = pc;
        rc.lod_color  = LC;
        DRAW_LEVEL1(pv, rc, c1);
        rc.lod_color  = 0;
        DRAW_LEVEL1(pv, rc, c0);
        int cov = 0, mixed1 = 0, mixed0 = 0;
        for (uint32_t i = 0; i < W * H; ++i) {
            if (!(c1[i] >> 24)) continue;
            cov++;
            const uint32_t r1 = c1[i] & 255u, b1 = (c1[i] >> 16) & 255u, r0 = c0[i] & 255u, b0 = (c0[i] >> 16) & 255u;
            mixed1 += r1 > 40 && b1 > 40;
            mixed0 += r0 > 40 && b0 > 40;
        }
        printf("    lod colours: of %d pixels, mixed %d with the means, %d with each sphere's first atom's\n", cov, mixed1, mixed0);
        EXPECT_GT(cov, 200);
        EXPECT_GT(mixed1, cov / 2);
        EXPECT_LT(mixed0, cov / 10);

        for (uint32_t i = 0; i < n; ++i) ac[i] = 0xFF808080u;
        pc.data = f_buf(&fx, ac, (size_t)n * 4);
        ASSERT_TRUE(md_render_mol_lod_colors(kernels, fx.gfx, &topo, &pc, 0, NULL, LC));
        rc.atom_color = pc;
        rc.lod_color  = LC;
        DRAW_LEVEL1(pv, rc, c1);
        md_render_mol_rep_t ru = rep;
        ru.color.mode = MD_RENDER_COLOR_UNIFORM;
        ru.color.uniform = 0xFF808080u;
        DRAW_LEVEL1(pv, ru, c0);
        #undef DRAW_LEVEL1
        int differ = 0;
        for (uint32_t i = 0; i < W * H; ++i)
            for (int ch = 0; ch < 4; ++ch) differ += abs((int)((c1[i] >> (8 * ch)) & 255u) - (int)((c0[i] >> (8 * ch)) & 255u)) > 1;
        EXPECT_EQ(0, differ);
        md_render_view_destroy(fx.gfx, pv);
        free(c0); free(c1); free(got); free(gotp); free(gots); free(pg); free(ac);
        md_gpu_free(fx.gfx, LC); md_gpu_free(fx.gfx, LP);
    }

    md_render_view_destroy(fx.gfx, ref);
    free(pts);
    lod_host_free(&h);
    md_gpu_free(fx.gfx, P);
    md_gpu_free(fx.gfx, dyn);
    md_gpu_free(fx.gfx, topo.base);
    md_render_mol_destroy(kernels);
    md_system_free(&sys);
    f_close(&fx);
}

UTEST(render, mol_radii_follow_their_source) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(load_system(&sys, &state, MD_UNITTEST_DATA_DIR "/tryptophan-md.gro"));
    const uint32_t n = (uint32_t)sys.atom.count;
    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, NULL));
    md_temp_end(temp);
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
    md_render_mol_rep_t rep = {0};
    rep.key = 1; rep.type = MD_RENDER_MOL_REP_SPACEFILL; rep.params.spacefill.radius_scale = 1.0f;

    float* by_type = malloc(n * 4), *own = malloc(n * 4);
    for (uint32_t i = 0; i < n; ++i) {
        by_type[i] = sys.atom.type.radius[sys.atom.type_idx[i]];
        own[i] = 0.5f + 0.001f * (float)(i % 997);          /* no type's */
    }
    md_render_mol_atoms_t types = {0}, mine = {0};
    types.position = f_buf(&fx, state.xyz, n * 12);
    mine = types;
    mine.radius = f_buf(&fx, own, n * 4);
    const md_render_mol_update_flags_t RG = MD_RENDER_MOL_UPDATE_REGROUP;
    const struct { const md_render_mol_atoms_t* atoms; md_render_mol_update_flags_t flags; const float* expect; const char* what; } steps[] = {
        { &types, RG, by_type, "types, regroup" },
        { &types, 0,  by_type, "types" },
        { &mine,  0,  own,     "own, no regroup (the source changed)" },
        { &mine,  RG, own,     "own, regroup (the write's from the array)" },
        { &mine,  RG, own,     "own, regroup again" },
        { &types, 0,  by_type, "types, no regroup (the source changed back)" },
        { &types, RG, by_type, "types, regroup" },
    };
    for (size_t k = 0; k < sizeof(steps) / sizeof(steps[0]); ++k) {
        ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, steps[k].atoms, steps[k].flags, NULL));
        const int wrong = radii_wrong(&fx, &topo, dyn, steps[k].atoms, &rep, steps[k].expect);
        if (wrong) printf("    %s: %d points with a wrong radius\n", steps[k].what, wrong);
        EXPECT_EQ(0, wrong);
    }
    /* A topology written again at the same address, of the same system
       version and the same number of points, but another one (the resident
       set differs by an atom): the copy made for the first is not the
       second's, nor are frames made for the first */
    {
        md_bitmask_t ra = md_bitmask_create(0, n, md_get_heap_allocator());
        md_bitmask_t rb = md_bitmask_create(0, n, md_get_heap_allocator());
        md_bitmask_set_range(&ra, 0, n); md_bitmask_clear_bit(&ra, 0);
        md_bitmask_set_range(&rb, 0, n); md_bitmask_clear_bit(&rb, 1);
        md_bitset_t sa = md_bitmask_view(&ra), sb = md_bitmask_view(&rb);
        md_temp_scope_t t2 = md_temp_begin();
        md_render_mol_plan_t pa, pb;
        ASSERT_TRUE(md_render_mol_plan(&pa, &sys, &sa, t2));
        ASSERT_TRUE(md_render_mol_plan(&pb, &sys, &sb, t2));
        ASSERT_EQ(pa.layout.point_count, pb.layout.point_count);   /* (the sizes may differ: the bonds left out differ) */
        md_gpu_addr_t base = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, MD_MAX(pa.size, pb.size)).gpu;
        md_gpu_addr_t dyn2 = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, MD_MAX(pa.layout.dynamic_size, pb.layout.dynamic_size)).gpu;
        md_render_mol_topo_t ta, tb;
        ASSERT_TRUE(md_render_mol_write(fx.gfx, &ta, &pa, base, NULL));
        ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &ta, dyn2, &types, 0, NULL));
        EXPECT_EQ(0, radii_wrong(&fx, &ta, dyn2, &types, &rep, by_type));
        md_render_mol_frames_t fr;
        md_gpu_addr_t frb = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, md_render_mol_frames_size(&ta, 1)).gpu;
        ASSERT_TRUE(md_render_mol_frames_init(&fr, &ta, frb, 1));
        {
            /* a frame in its slot, so only the topology can refuse it below */
            const float cell[9] = { 0 };
            uint16_t* q = malloc((size_t)n * 6);
            md_render_mol_frame_t f;
            md_render_mol_frame_quantize(&f, q, (const float*)state.xyz, 0, n, cell, &sa);
            ASSERT_TRUE(md_render_mol_frame_upload(kernels, fx.gfx, &ta, dyn2, &fr, 0, &f, 0));
            md_render_mol_atoms_t af = {0};
            af.frames = &fr; af.frame_count = 1;
            EXPECT_TRUE(md_render_mol_update(kernels, fx.gfx, &ta, dyn2, &af, 0, NULL));
            md_gpu_stream_sync(fx.gfx);
            free(q);
        }
        ASSERT_TRUE(md_render_mol_write(fx.gfx, &tb, &pb, base, NULL));
        EXPECT_NE(ta.instance, tb.instance);
        ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &tb, dyn2, &types, 0, NULL));
        const int wrong = radii_wrong(&fx, &tb, dyn2, &types, &rep, by_type);
        if (wrong) printf("    written again at the same base: %d points with a wrong radius\n", wrong);
        EXPECT_EQ(0, wrong);
        md_render_mol_atoms_t af = {0};
        af.frames = &fr; af.frame_count = 1;
        EXPECT_FALSE(md_render_mol_update(kernels, fx.gfx, &tb, dyn2, &af, 0, NULL));   /* frames of the other one */
        md_temp_end(t2);
        md_gpu_free(fx.gfx, frb); md_gpu_free(fx.gfx, dyn2); md_gpu_free(fx.gfx, base);
        md_bitmask_free(&ra); md_bitmask_free(&rb);
    }
    free(by_type); free(own);
    md_gpu_free(fx.gfx, types.position); md_gpu_free(fx.gfx, mine.radius);
    md_gpu_free(fx.gfx, dyn); md_gpu_free(fx.gfx, topo.base);
    md_render_mol_destroy(kernels);
    md_system_free(&sys);
    md_vm_arena_destroy(alloc);
    f_close(&fx);
}

UTEST(render, mol_clusters_follow_the_solvent) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(load_system(&sys, &state, MD_UNITTEST_DATA_DIR "/tryptophan-md.gro"));
    const uint32_t n = (uint32_t)sys.atom.count, nb = (uint32_t)(sys.bond.count + sys.bond.interaction_count);
    uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};

    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, content));
    md_temp_end(temp);
    EXPECT_EQ(27u, n - topo.small_atom_count);              /* the tryptophan */
    EXPECT_EQ(2156u, topo.small_molecule_count);            /* the waters */
    ASSERT_GT(topo.dynamic_size, 0u);

    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;

    /* Shuffle */
    float* xyz = malloc(n * 12);
    memcpy(xyz, state.xyz, n * 12);
    uint32_t seed = 7;
    const md_molecule_data_t* M = &sys.molecule;
    for (size_t k = M->count; k-- > 1;) {
        seed = seed * 1664525u + 1013904223u;
        size_t j = (seed >> 8) % (k + 1);
        uint32_t sk = M->offset[k + 1] - M->offset[k], sj = M->offset[j + 1] - M->offset[j];
        if (sk != sj || sk > MD_RENDER_MOL_SMALL) continue;
        for (uint32_t s = 0; s < sk; ++s) {
            float* a = xyz + 3 * md_system_molecule_slot_atom(&sys, M->offset[k] + s);
            float* b = xyz + 3 * md_system_molecule_slot_atom(&sys, M->offset[j] + s);
            for (int d = 0; d < 3; ++d) { float t = a[d]; a[d] = b[d]; b[d] = t; }
        }
    }
    md_gpu_addr_t P = f_buf(&fx, xyz, n * 12);
    content[MD_RENDER_CONTENT_GEOMETRY]++;
    md_render_mol_atoms_t atoms = {0};
    atoms.position = P;

    uint8_t* before = read_block(&fx, topo.base, topo.size);
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, content));
    uint8_t* after = read_block(&fx, topo.base, topo.size);
    /* the block's own image: rebase the addresses to offsets */
    md_render_mol_topo_t rel = topo;
    rel.atom_order -= topo.base; rel.mixed_point -= topo.base; rel.atom_cluster_offset -= topo.base; rel.bond_pairs -= topo.base; rel.bond_base -= topo.base; rel.bond_ids -= topo.base; rel.small_tables -= topo.base;
    for (int c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) rel.bond_cluster_offset[c] -= topo.base;
    EXPECT_EQ(0, check_topo_image(&sys, &rel, after, NULL));
    double e0 = grid_cluster_extent(&rel, before, xyz), e1 = grid_cluster_extent(&rel, after, xyz);
    printf("    grid clusters: mean extent %.1f A in molecule order, %.1f A after the update\n", e0, e1);
    EXPECT_LT(e1, 0.4 * e0);
    /* again from the regrouped order: the same cells (the order within one is the atomics') */
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, content));
    uint8_t* again = read_block(&fx, topo.base, topo.size);
    EXPECT_EQ(0, check_topo_image(&sys, &rel, again, NULL));
    EXPECT_EQ(0, memcmp(after + rel.atom_cluster_offset, again + rel.atom_cluster_offset, (topo.atom_cluster_count + 1) * 4));
    /* Velocities: copied into the point order when given (a per-frame block
       of dynamic_size_velocity), and emit hands md_render that copy */
    {
        EXPECT_GT(topo.dynamic_size_velocity, topo.dynamic_size);
        md_gpu_addr_t dyn_v = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size_velocity).gpu;
        uint32_t* vel = malloc((size_t)n * 8);
        for (uint32_t i = 0; i < n; ++i) { vel[2 * i] = 0x10000u + i; vel[2 * i + 1] = 0x20000u + i; }
        md_render_mol_atoms_t av = atoms;
        av.velocity = f_buf(&fx, vel, (size_t)n * 8);
        /* no regroup: that would reorder the topology under `dyn`, whose copy is drawn below */
        ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn_v, &av, 0, content));
        md_render_mol_rep_t rv = {0};
        rv.key = 9; rv.type = MD_RENDER_MOL_REP_SPACEFILL; rv.params.spacefill.radius_scale = 1.0f;
        md_render_batch_t bv;
        ASSERT_EQ(1u, md_render_mol_emit(&topo, dyn_v, &av, &rv, &bv, 1));
        ASSERT_TRUE(bv.points.velocity != 0);
        uint8_t* blk  = read_block(&fx, dyn_v, topo.dynamic_size_velocity);
        uint8_t* topb = read_block(&fx, topo.base, topo.size);
        float* verr = NULL;
        float* cv = read_vels(&fx, &topo, dyn_v, 0, n, &verr);      /* the halves given, within the packing's error */
        const uint32_t* order = point_order(topb, topo.base, &topo, ALL_POINTS(&topo));
        int wrong = 0;
        for (uint32_t p = 0; p < n; ++p) {
            const uint32_t w0 = vel[2 * order[p]], w1 = vel[2 * order[p] + 1];
            const float want[3] = { half_to_float(w0 & 0xFFFFu), half_to_float(w0 >> 16), half_to_float(w1 & 0xFFFFu) };
            for (int k = 0; k < 3; ++k) wrong += fabsf(cv[3 * p + k] - want[k]) > verr[p];
        }
        free(cv); free(verr);
        EXPECT_EQ(0, wrong);
        /* and without velocities, no velocity for md_render */
        ASSERT_EQ(1u, md_render_mol_emit(&topo, dyn_v, &atoms, &rv, &bv, 1));
        EXPECT_TRUE(bv.points.velocity == 0);
        free(blk); free(topb); free(vel);
        md_gpu_free(fx.gfx, av.velocity);
        md_gpu_free(fx.gfx, dyn_v);
    }

    /* the radii of the particle types */
    {
        const float* r = (const float*)(again + (topo.type_radius - topo.base));
        int wrong = 0;
        for (size_t t = 0; t < sys.atom.type.count; ++t) wrong += r[t] != sys.atom.type.radius[t];
        EXPECT_EQ(0, wrong);
        EXPECT_EQ((uint32_t)sys.atom.type.count, topo.type_count);
    }

    /* Licorice: clustered (from emit) against plain batches in system order */
    md_render_mol_rep_t rep = {0};
    rep.key  = 7;
    rep.type = MD_RENDER_MOL_REP_LICORICE;
    rep.params.licorice.radius = 0.3f;
    rep.bond_kinds = MD_RENDER_MOL_BONDS_ALL;
    md_render_batch_t batches[8];
    uint32_t nbat = md_render_mol_emit(&topo, dyn, &atoms, &rep, batches, 8);
    ASSERT_GE(nbat, 2u);
    EXPECT_EQ(topo.atom_cluster_count, batches[nbat - 1].cluster_count);

    uint32_t* plain_pairs = malloc(nb * 8);
    for (uint32_t i = 0; i < nb; ++i) { plain_pairs[2 * i] = (uint32_t)md_bond_pair(&sys.bond, (md_bond_idx_t)(i)).idx[0]; plain_pairs[2 * i + 1] = (uint32_t)md_bond_pair(&sys.bond, (md_bond_idx_t)(i)).idx[1]; }
    md_render_batch_t plain[2];
    memset(plain, 0, sizeof(plain));
    const md_gpu_addr_t PC = copy_positions(&fx, &topo, dyn, &state, n);    /* where the copy has them (packed: within its error) */
    plain[0].key = 1; plain[0].kind = MD_RENDER_SPHERES; plain[0].count = n;
    plain[0].points.count = n; plain[0].points.position = PC;
    plain[0].style.spheres.radius_add = 0.3f;
    plain[1].key = 2; plain[1].kind = MD_RENDER_CAPSULES; plain[1].count = nb;
    plain[1].points.count = n; plain[1].points.position = PC; plain[1].index = f_buf(&fx, plain_pairs, nb * 8);
    plain[1].style.capsules.radius = 0.3f;

    /* the 40 A box from outside, in perspective */
    const uint32_t W = 160, H = 120;
    cam_t c = { .tan_half = 0.5f, .aspect = (float)W / H, .n = 1.0f };
    md_render_camera_t cam = make_camera(&c);
    cam.view[12] = -20.0f; cam.view[13] = -20.0f; cam.view[14] = -85.0f;
    md_render_view_t ref = md_render_view_create(fx.r, "reference");
    md_render_frame_t fr = frame_of(W, H, cam, plain, 2);
    md_render_debug_view(ref, MD_RENDER_DEBUG_NO_OCCLUSION | MD_RENDER_DEBUG_NO_COMPUTE_RASTER, 0.0f);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));
    md_render_frame_t f = frame_of(W, H, cam, batches, nbat);
    memcpy(f.content, content, sizeof(content));
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    f.content[MD_RENDER_CONTENT_GEOMETRY]++;                 /* again, culling against the pyramid */
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_gpu_stream_sync(fx.gfx);
    md_render_stats_t st;
    ASSERT_TRUE(md_render_view_stats(fx.view, &st));
    printf("    clusters %u, expanded %u + %u, occluded %u; elements %llu, occluded %u\n", st.clusters,
           st.clusters_expanded[0], st.clusters_expanded[1], st.clusters_occluded, (unsigned long long)st.elements, st.occluded);
    int covered = 0;
    /* the depth alone, to rounding: the spheres and the bonds' caps coincide (licorice) */
    EXPECT_EQ(0, compare_views_tol(&fx, fx.view, ref, W, H, &covered, true, 1e-6));
    EXPECT_GT(covered, (int)(W * H / 4));

    /* Picks: the same atom or bond under the same pixel */
    int picked = 0, agree = 0;
    for (uint32_t y = 5; y < H; y += 23) for (uint32_t x = 7; x < W; x += 29) {
        md_render_pick_t pa, pb;
        ASSERT_TRUE(f_pick(&fx, x, y, &pa));
        if (!md_render_view_pick(fx.gfx, ref, x, y)) continue;
        md_gpu_stream_sync(fx.gfx);
        ASSERT_TRUE(md_render_view_pick_result(ref, &pb));
        if (pb.key == 0) { EXPECT_EQ(0u, (unsigned)pa.key); continue; }
        md_render_mol_hit_t hit;
        ASSERT_TRUE(md_render_mol_decode_pick(&pa, &hit));
        picked++;
        if (pb.kind == MD_RENDER_SPHERES) agree += hit.kind == MD_RENDER_MOL_HIT_ATOM && hit.atom == pb.attr;
        else                              agree += hit.kind == MD_RENDER_MOL_HIT_BOND && hit.bond == pb.id;
    }
    EXPECT_GT(picked, 10);
    EXPECT_EQ(picked, agree);

    /* Spacefill: the radii of the particle types, then of an edited table */
    float* rad = malloc(n * 4);
    for (int pass = 0; pass < 2; ++pass) {
        const float scale = pass ? 0.5f : 1.0f;
        if (pass) {
            float* table = malloc(sys.atom.type.count * 4);
            for (size_t t = 0; t < sys.atom.type.count; ++t) table[t] = sys.atom.type.radius[t] * scale;
            atoms.radius_table = f_buf(&fx, table, sys.atom.type.count * 4);
            free(table);
            ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, MD_RENDER_MOL_UPDATE_RADII, content));   /* refills the copy too */
        }
        /* a plain update (positions only) keeps the copy's radii: its w, not the source */
        ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, 0, content));
        for (uint32_t i = 0; i < n; ++i) rad[i] = sys.atom.type.radius[sys.atom.type_idx[i]] * scale;
        md_gpu_addr_t R = f_buf(&fx, rad, n * 4);
        rep.type = MD_RENDER_MOL_REP_SPACEFILL;
        rep.params.spacefill.radius_scale = 1.0f;
        nbat = md_render_mol_emit(&topo, dyn, &atoms, &rep, batches, 8);
        ASSERT_EQ(1u, nbat);
        md_render_batch_t ps = plain[0];
        ps.points.radius = R;
        ps.style.spheres.radius_add = 0.0f;
        ps.style.spheres.radius_scale = 1.0f;
        fr.batches = &ps; fr.batch_count = 1;
        fr.content[MD_RENDER_CONTENT_GEOMETRY]++;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));
        f.batches = batches; f.batch_count = nbat;
        memcpy(f.content, content, sizeof(content));
        f.content[MD_RENDER_CONTENT_GEOMETRY] += 1000;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        EXPECT_EQ(0, compare_views_ex(&fx, fx.view, ref, W, H, &covered, true));
        EXPECT_GT(covered, (int)(W * H / 4));
        md_gpu_stream_sync(fx.gfx);
        md_gpu_free(fx.gfx, R);
    }
    free(rad);
    md_gpu_free(fx.gfx, atoms.radius_table);

    md_render_view_destroy(fx.gfx, ref);
    free(xyz); free(before); free(after); free(again); free(plain_pairs);
    md_gpu_free(fx.gfx, plain[1].index);
    md_gpu_free(fx.gfx, P);
    md_gpu_free(fx.gfx, dyn);
    md_gpu_free(fx.gfx, topo.base);
    md_render_mol_destroy(kernels);
    md_system_free(&sys);
    f_close(&fx);
}

/* ---- Frames: resident on the GPU, interpolated there ---------------------------- */

/* All atoms, or (partial) the bonded structures, every third small molecule
   and the first atom of every fifth: whole molecules, parts of molecules and
   molecules left out */
static md_bitmask_t make_resident(const md_system_t* sys, bool partial) {
    const uint32_t n = (uint32_t)sys->atom.count;
    md_bitmask_t mask = md_bitmask_create(0, n, md_get_heap_allocator());
    const md_molecule_data_t* M = &sys->molecule;
    uint32_t w = 0;
    for (size_t m = 0; m < M->count; ++m) {
        uint32_t b = M->offset[m], e = M->offset[m + 1];
        bool small = e - b <= MD_RENDER_MOL_SMALL;
        if (small) w++;
        for (uint32_t k = b; k < e; ++k) {
            bool keep = !partial || !small || w % 3 == 0 || (w % 5 == 0 && k == b);
            if (keep) md_bitmask_set_bit(&mask, (uint32_t)md_system_molecule_slot_atom(sys, k));
        }
    }
    return mask;
}


static float half_to_float(uint32_t h) {
    uint32_t sgn = (h >> 15) & 1u, e = (h >> 10) & 31u, m = h & 1023u;
    float v = e == 0 ? ldexpf((float)m, -24) : e == 31 ? (m ? NAN : INFINITY) : ldexpf((float)(m | 1024u), (int)e - 25);
    return sgn ? -v : v;
}

/* The tryptophan box over five frames: every atom on its own curve, wrapped
   into the box, so many cross it between frames. Uploads that regroup (one
   into a slot that holds a frame) must leave every resident frame in the new
   point order, and nearest, linear and cubic must give the CPU's answer from
   the same quantized frames, minimum image included. `partial`: only some
   atoms resident (the residue, every third water, the oxygen of every
   fifth): only those are quantized, uploaded, regrouped and drawn. */
/* in md_render_mol.c, not in its header: the frames' gather from at most `groups` groups */

static void frames_case(int* utest_result, bool partial) {
    fix_t fx;
    if (!f_open(&fx)) { printf("    skipped: %s\n", f_skip_reason()); return; }
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(load_system(&sys, &state, MD_UNITTEST_DATA_DIR "/tryptophan-md.gro"));
    const uint32_t n = (uint32_t)sys.atom.count;
    ASSERT_TRUE(md_unitcell_is_orthorhombic(&state.unitcell));
    const float L[3] = { (float)state.unitcell.x, (float)state.unitcell.y, (float)state.unitcell.z };
    float cell[9];
    md_render_mol_frame_cell(cell, &state.unitcell);
    EXPECT_EQ(L[0], cell[0]); EXPECT_EQ(L[1], cell[4]); EXPECT_EQ(L[2], cell[8]);

    /* the resident atoms */
    md_bitmask_t mask = make_resident(&sys, partial);
    md_bitset_t rset = md_bitmask_view(&mask);
    const md_bitset_t* resident = partial ? &rset : NULL;
    uint32_t* rlist = malloc((size_t)n * 4);           /* the resident atoms in order: a frame's rows */
    uint32_t nres = (uint32_t)md_bitset_extract_indices(rlist, n, rset);
    printf("    %s: %u of %u atoms resident\n", partial ? "partial" : "all", nres, n);

    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, resident, temp));
    EXPECT_EQ(nres, plan.layout.point_count);
    EXPECT_EQ(0, check_topo_image(&sys, &plan.layout, plan.data, resident));
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, NULL));
    md_temp_end(temp);
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size_velocity).gpu;

    /* Five frames: x(k) = x + v k + c k^2, wrapped; the waters shuffled
       first, so their file order says nothing of where they are */
    enum { NF = 5 };
    float* xyz = malloc((size_t)n * 12);
    memcpy(xyz, state.xyz, (size_t)n * 12);
    uint32_t seed = 11;
    #define RND() (((seed = seed * 1664525u + 1013904223u) >> 8) / 16777216.0f)
    const md_molecule_data_t* M = &sys.molecule;
    for (size_t k = M->count; k-- > 1;) {
        size_t j = (size_t)(RND() * (k + 1));
        uint32_t sk = M->offset[k + 1] - M->offset[k], sj = M->offset[j + 1] - M->offset[j];
        if (sk != sj || sk > MD_RENDER_MOL_SMALL) continue;
        for (uint32_t q = 0; q < sk; ++q) {
            float* a = xyz + 3 * md_system_molecule_slot_atom(&sys, M->offset[k] + q);
            float* b = xyz + 3 * md_system_molecule_slot_atom(&sys, M->offset[j] + q);
            for (int d = 0; d < 3; ++d) { float t = a[d]; a[d] = b[d]; b[d] = t; }
        }
    }
    float* fpos[NF];
    uint16_t* qs[NF];
    md_render_mol_frame_t frames[NF];
    float* deq[NF];                                /* what the GPU holds, atom order */
    float* v = malloc((size_t)n * 24);
    for (uint32_t i = 0; i < 6 * n; ++i) v[i] = (RND() - 0.5f) * (i % 2 ? 0.3f : 1.6f);
    int crossings = 0, quant_bad = 0;
    for (int f = 0; f < NF; ++f) {
        fpos[f] = malloc((size_t)n * 12);
        deq[f]  = malloc((size_t)n * 12);
        for (uint32_t i = 0; i < n; ++i) for (int d = 0; d < 3; ++d) {
            float x = xyz[3 * i + d] + v[6 * i + 2 * d] * f + v[6 * i + 2 * d + 1] * f * f;
            fpos[f][3 * i + d] = x - L[d] * floorf(x / L[d]);
            if (f && fabsf(fpos[f][3 * i + d] - fpos[f - 1][3 * i + d]) > 0.5f * L[d]) crossings++;
        }
        qs[f] = malloc((size_t)n * 6);
        md_render_mol_frame_quantize(&frames[f], qs[f], fpos[f], 0, n, cell, resident);
        for (uint32_t r = 0; r < nres; ++r) for (int d = 0; d < 3; ++d) {
            const uint32_t i = rlist[r];
            deq[f][3 * i + d] = frames[f].origin[d] + (float)qs[f][3 * r + d] * frames[f].scale[d];
            quant_bad += fabsf(deq[f][3 * i + d] - fpos[f][3 * i + d]) > 0.5f * frames[f].scale[d] + 1e-5f;
        }
    }
    printf("    %d crossings of the box between frames; step %.4f A\n", crossings, frames[0].scale[0]);
    EXPECT_GT(crossings, 100);
    EXPECT_EQ(0, quant_bad);
    /* the vector path and the scalar one agree: the same frame through a
       stride the vector path does not take */
    if (!partial) {
        float* wide = malloc((size_t)n * 16);
        uint16_t* q2 = malloc((size_t)n * 6);
        for (uint32_t i = 0; i < n; ++i) { memcpy(wide + 4 * i, fpos[2] + 3 * i, 12); wide[4 * i + 3] = NAN; }
        md_render_mol_frame_t f2;
        md_render_mol_frame_quantize(&f2, q2, wide, 16, n, cell, NULL);
        EXPECT_EQ(0, memcmp(f2.origin, frames[2].origin, sizeof(f2.origin)));
        EXPECT_EQ(0, memcmp(f2.scale, frames[2].scale, sizeof(f2.scale)));
        int diff = 0;
        for (uint32_t k = 0; k < 3 * n; ++k) diff += abs((int)q2[k] - (int)qs[2][k]) > 1;
        EXPECT_EQ(0, diff);
        free(wide); free(q2);
    }
    /* frames 3 and 4 from GPU-visible memory the host quantized into (the
       unified-memory path: nothing copied), the others from the host */
    md_gpu_mem_t up[2];
    for (int k = 0; k < 2; ++k) {
        up[k] = md_gpu_malloc(fx.gfx, MD_GPU_MEM_HOST_WRITE, md_render_mol_frame_size(&topo));
        ASSERT_TRUE(up[k].cpu != NULL);
        md_render_mol_frame_quantize(&frames[3 + k], up[k].cpu, fpos[3 + k], 0, n, cell, resident);
        frames[3 + k].q_gpu = up[k].gpu;
    }

    md_render_mol_frames_t fr;
    const uint64_t fsize = md_render_mol_frames_size(&topo, 4);
    ASSERT_GE(fsize, (uint64_t)nres * 24);           /* four slots of 6 bytes per atom, no staging */
    ASSERT_LT(fsize, (uint64_t)nres * 29 + 4096);
    ASSERT_TRUE(md_render_mol_frames_init(&fr, &topo, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, fsize).gpu, 4));
    const md_render_mol_update_flags_t RG = MD_RENDER_MOL_UPDATE_REGROUP;
    /* frames 0..3 into slots 0..3, regrouping with the first and the last */
    uint8_t* order0 = point_order_dev(&fx, &topo, ALL_POINTS(&topo));
    ASSERT_TRUE(md_render_mol_frame_upload(kernels, fx.gfx, &topo, dyn, &fr, 0, &frames[0], RG));
    uint8_t* order1 = point_order_dev(&fx, &topo, ALL_POINTS(&topo));
    ASSERT_TRUE(md_render_mol_frame_upload(kernels, fx.gfx, &topo, 0,   &fr, 1, &frames[1], 0));
    ASSERT_TRUE(md_render_mol_frame_upload(kernels, fx.gfx, &topo, 0,   &fr, 2, &frames[2], 0));
    ASSERT_TRUE(md_render_mol_frame_upload(kernels, fx.gfx, &topo, dyn, &fr, 3, &frames[3], RG));
    uint8_t* order2 = point_order_dev(&fx, &topo, ALL_POINTS(&topo));
    EXPECT_NE(0, memcmp(order0, order1, (size_t)nres * 4));
    EXPECT_NE(0, memcmp(order1, order2, (size_t)nres * 4));
    EXPECT_EQ(15u, fr.valid);

    /* the slots' frames, by slot: which of ours each holds */
    int held[4] = { 0, 1, 2, 3 };
    md_render_mol_atoms_t atoms = {0};
    atoms.frames = &fr;
    md_render_mol_rep_t rep = {0};
    rep.key = 3; rep.type = MD_RENDER_MOL_REP_SPACEFILL; rep.params.spacefill.radius_scale = 1.0f;

    /* nearest, linear, cubic; then frame 4 into slot 0 (which held frame 0),
       regrouping, and cubic over the four latest */
    const struct { uint32_t count; uint32_t slot[4]; float t, dt; bool replace; } cases[] = {
        { 1, { 2 },          0.0f, 0.0f, false },
        { 2, { 1, 2 },       0.6f, 2.0f, false },
        { 4, { 0, 1, 2, 3 }, 0.3f, 2.0f, false },
        { 4, { 1, 2, 3, 0 }, 0.8f, 0.5f, true  },
    };
    for (size_t ci = 0; ci < sizeof(cases) / sizeof(cases[0]); ++ci) {
        if (cases[ci].replace) {
            ASSERT_TRUE(md_render_mol_frame_upload(kernels, fx.gfx, &topo, dyn, &fr, 0, &frames[4], RG));
            held[0] = 4;
        }
        atoms.frame_count = cases[ci].count;
        memcpy(atoms.frame_slot, cases[ci].slot, sizeof(atoms.frame_slot));
        md_render_mol_frame_weights(atoms.frame_w, atoms.frame_dw, cases[ci].count, cases[ci].t, cases[ci].dt, 0.5f);
        ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, 0, NULL));
        md_render_batch_t b;
        ASSERT_EQ(1u, md_render_mol_emit(&topo, dyn, &atoms, &rep, &b, 1));
        const bool with_v = cases[ci].count > 1;
        EXPECT_EQ(with_v, b.points.velocity != 0);

        uint8_t* blk = read_block(&fx, dyn, topo.dynamic_size_velocity);
        uint8_t* ord = point_order_dev(&fx, &topo, ALL_POINTS(&topo));
        float* perr = NULL;
        float* pts = read_points(&fx, &topo, dyn, 0, ALL_POINTS(&topo), &perr);
        float* rtab = read_radius_table(&fx, &b);
        float* brad = batch_radii(&fx, &b);         /* as md_render reads them: w, or packed the topology's types */
        EXPECT_EQ(topo.packed_points ? 4u : 16u, b.points.stride);
        EXPECT_EQ(topo.packed_points ? 2u : 16u, b.points.radius_stride);
        EXPECT_TRUE(rtab != NULL);                  /* the types' table: w is the type */
        float* verr = NULL;
        float* vel = with_v ? read_vels(&fx, &topo, dyn, 0, topo.point_count, &verr) : NULL;   /* decoded */
        const uint32_t* order = (const uint32_t*)ord;
        double pos_err = 0, vel_err = 0, vmax = 0;
        int rad_bad = 0;
        for (uint32_t p = 0; p < nres; ++p) {
            const uint32_t i = order[p];
            double x[4][3];
            for (uint32_t k = 0; k < cases[ci].count; ++k)
                for (int d = 0; d < 3; ++d) x[k][d] = deq[held[cases[ci].slot[k]]][3 * i + d];
            /* the minimum image, as documented: of [0] for two, of [1] (and [3] of [2]) for four */
            for (int d = 0; d < 3; ++d) {
                #define MI(a, ref) (a) = (ref) + ((a) - (ref)) - L[d] * roundf((float)(((a) - (ref)) / L[d]))
                if (cases[ci].count == 2) { MI(x[1][d], x[0][d]); }
                if (cases[ci].count == 4) { MI(x[0][d], x[1][d]); MI(x[2][d], x[1][d]); MI(x[3][d], x[2][d]); }
                #undef MI
                double pr = 0, vr = 0;
                for (uint32_t k = 0; k < cases[ci].count; ++k) { pr += atoms.frame_w[k] * x[k][d]; vr += atoms.frame_dw[k] * x[k][d]; }
                double e = fabs(pts[4 * p + d] - pr) - perr[p];      /* past the packing's error */
                if (e > pos_err) pos_err = e;
                if (with_v) {
                    /* half precision, and the float sum of terms of 45 A: relative and absolute; past the packing's error */
                    double ev = MD_MAX(fabs(vel[3 * p + d] - vr) - verr[p], 0.0) / (2e-3 * fabs(vr) + 1e-4);
                    if (ev > vel_err) vel_err = ev;
                    if (fabs(vr) > vmax) vmax = fabs(vr);
                }
            }
            rad_bad += brad[p] != sys.atom.type.radius[sys.atom.type_idx[i]];
        }
        printf("    %u frame(s), t %.1f: position error %.2g A, velocity error %.2g of the tolerance (max |v| %.2f)\n",
               cases[ci].count, cases[ci].t, pos_err, vel_err, vmax);
        EXPECT_LT(pos_err, 1e-3);
        if (with_v) EXPECT_LT(vel_err, 1.0);
        EXPECT_EQ(0, rad_bad);
        {
            /* the same from one group, its threads striding over every point */
            md_render_mol_debug_frame_groups(1);
            ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, 0, NULL));
            md_render_mol_debug_frame_groups(0);
            uint8_t* blk1 = read_block(&fx, dyn, topo.dynamic_size_velocity);
            float* q0 = malloc((size_t)nres * 16), *q1 = malloc((size_t)nres * 16);
            md_render_mol_read_points(&topo, blk, 0, nres, q0, NULL);
            md_render_mol_read_points(&topo, blk1, 0, nres, q1, NULL);
            EXPECT_EQ(0, memcmp(q0, q1, (size_t)nres * 16));
            free(q0); free(q1);
            if (with_v) { const size_t vo = (size_t)(b.points.velocity - dyn); EXPECT_EQ(0, memcmp(blk + vo, blk1 + vo, (size_t)nres * b.points.velocity_stride)); }
            free(blk1);
        }
        free(blk); free(ord); free(rtab); free(brad); free(pts); free(perr); free(vel); free(verr);
    }
    /* the topology after the regroups: whole and consistent */
    uint8_t* img = read_block(&fx, topo.base, topo.size);
    md_render_mol_topo_t rel = topo;
    rel.atom_order -= topo.base; rel.mixed_point -= topo.base; rel.atom_cluster_offset -= topo.base; rel.bond_pairs -= topo.base; rel.bond_base -= topo.base; rel.bond_ids -= topo.base; rel.small_tables -= topo.base;
    for (int c = 0; c < MD_RENDER_MOL_BOND_KIND_COUNT; ++c) rel.bond_cluster_offset[c] -= topo.base;
    EXPECT_EQ(0, check_topo_image(&sys, &rel, img, resident));
    /* refused: a regroup in the update, a slot without a frame, a cell with a
       not along x (the minimum image is GROMACS's, for that form) */
    EXPECT_FALSE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, RG, NULL));
    {
        md_render_mol_frame_t tilted = frames[0];
        tilted.cell[1] = 0.5f;
        EXPECT_FALSE(md_render_mol_frame_upload(kernels, fx.gfx, &topo, 0, &fr, 0, &tilted, 0));
    }
    md_render_mol_frames_t empty;
    ASSERT_TRUE(md_render_mol_frames_init(&empty, &topo, fr.base, 4));
    atoms.frames = &empty;
    EXPECT_FALSE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, 0, NULL));
    #undef RND

    md_gpu_stream_sync(fx.gfx);
    free(img); free(order0); free(order1); free(order2); free(v); free(xyz);
    for (int f = 0; f < NF; ++f) { free(fpos[f]); free(deq[f]); free(qs[f]); }
    md_gpu_free(fx.gfx, up[0].gpu);
    md_gpu_free(fx.gfx, up[1].gpu);
    md_gpu_free(fx.gfx, fr.base);
    md_gpu_free(fx.gfx, dyn);
    md_gpu_free(fx.gfx, topo.base);
    md_render_mol_destroy(kernels);
    md_system_free(&sys);
    md_bitmask_free(&mask);
    free(rlist);
    f_close(&fx);
}

/* Velocities derived from the positions (velocity_dt): each atom's
   displacement since the last update of the per-frame block, at the minimum
   image, over the time between, in the point order of the copy, through a
   regroup that moves the molecules a jump across the cell carried to other
   cells; at rest at a block's first update */
UTEST(render, mol_velocity_derived) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(load_system(&sys, &state, MD_UNITTEST_DATA_DIR "/tryptophan-md.gro"));
    const uint32_t n = (uint32_t)sys.atom.count;
    uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};
    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, content));
    md_temp_end(temp);
    ASSERT_GT(topo.small_molecule_count, 100u);
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size_velocity).gpu;

    float cell[9];
    md_render_mol_frame_cell(cell, &state.unitcell);
    ASSERT_GT(cell[0], 1.0f);
    float* x0 = malloc((size_t)n * 12);
    memcpy(x0, state.xyz, (size_t)n * 12);
    md_gpu_addr_t P = f_buf(&fx, x0, (size_t)n * 12);
    md_render_mol_atoms_t atoms = {0};
    atoms.position = P;
    memcpy(atoms.cell, cell, sizeof(cell));
    atoms.velocity_dt = 0.5f;
    md_render_mol_rep_t rep = {0};
    rep.key = 3; rep.type = MD_RENDER_MOL_REP_SPACEFILL; rep.params.spacefill.radius_scale = 1.0f;

    /* the first update of the block: at rest */
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, content));
    md_render_batch_t b;
    ASSERT_EQ(1u, md_render_mol_emit(&topo, dyn, &atoms, &rep, &b, 1));
    ASSERT_TRUE(b.points.velocity != 0);
    {
        uint8_t* blk = read_block(&fx, dyn, topo.dynamic_size_velocity);
        float* v = read_vels(&fx, &topo, dyn, 0, n, NULL);          /* (packed: a box of zeros decodes to zeros) */
        int moving = 0;
        for (uint32_t p = 0; p < n; ++p) moving += v[3 * p] != 0.0f || v[3 * p + 1] != 0.0f || v[3 * p + 2] != 0.0f;
        EXPECT_EQ(0, moving);
        free(blk); free(v);
    }

    /* every atom moved by its own small displacement, every fifth small
       molecule as well across the cell (a jump by a and by -b) */
    float* d  = malloc((size_t)n * 12);
    float* x1 = malloc((size_t)n * 12);
    for (uint32_t i = 0; i < n; ++i) {
        d[3 * i + 0] =  0.20f * (float)(i % 7) / 7.0f;
        d[3 * i + 1] = -0.10f * (float)(i % 5) / 5.0f;
        d[3 * i + 2] =  0.05f * (float)(i % 3) / 3.0f;
        for (int k = 0; k < 3; ++k) x1[3 * i + k] = x0[3 * i + k] + d[3 * i + k];
    }
    const md_molecule_data_t* M = &sys.molecule;
    uint32_t jumped = 0;
    for (size_t m = 0; m < M->count; ++m) {
        const uint32_t sz = M->offset[m + 1] - M->offset[m];
        if (sz > MD_RENDER_MOL_SMALL || m % 5) continue;
        for (uint32_t s = M->offset[m]; s < M->offset[m + 1]; ++s) {
            float* x = x1 + 3 * md_system_molecule_slot_atom(&sys, s);
            for (int k = 0; k < 3; ++k) x[k] += cell[k] - cell[3 + k];
        }
        jumped++;
    }
    ASSERT_GT(jumped, 20u);
    md_gpu_upload(fx.gfx, P, x1, (size_t)n * 12);
    float vtol = 0.0f;              /* the old copy's packing error, over the time between */
    {
        float* oerr = NULL;
        free(read_points(&fx, &topo, dyn, 0, topo.point_count, &oerr));
        for (uint32_t p = 0; p < topo.point_count; ++p) vtol = MD_MAX(vtol, oerr[p] / 0.5f);
        free(oerr);
    }
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, content));
    ASSERT_EQ(1u, md_render_mol_emit(&topo, dyn, &atoms, &rep, &b, 1));
    {
        uint8_t* blk  = read_block(&fx, dyn, topo.dynamic_size_velocity);
        uint8_t* topb = read_block(&fx, topo.base, topo.size);
        float* verr = NULL;
        float* v    = read_vels(&fx, &topo, dyn, 0, topo.point_count, &verr);
        float* perr = NULL;
        float* pts  = read_points(&fx, &topo, dyn, 0, topo.point_count, &perr);
        const uint32_t* order = point_order(topb, topo.base, &topo, ALL_POINTS(&topo));
        int wrong = 0, misplaced = 0;
        double worst = 0.0;
        for (uint32_t p = 0; p < topo.point_count; ++p) {
            const uint32_t a = order[p];
            const float* got = v + 3 * (size_t)p;
            for (int k = 0; k < 3; ++k) {
                const double want = d[3 * a + k] / 0.5, err = fabs(got[k] - want);
                worst = err > worst ? err : worst;
                wrong += err > 2e-3 + 1e-3 * fabs(want) + vtol + verr[p];
                misplaced += fabs(pts[4 * p + k] - x1[3 * a + k]) > perr[p];
            }
        }
        printf("    velocities derived: %u molecules jumped, worst error %.2g\n", jumped, worst);
        EXPECT_EQ(0, wrong);
        EXPECT_EQ(0, misplaced);
        free(blk); free(topb); free(pts); free(perr); free(v); free(verr);
    }

    /* a jump: at rest */
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, MD_RENDER_MOL_UPDATE_RESET_VELOCITY, content));
    {
        uint8_t* blk = read_block(&fx, dyn, topo.dynamic_size_velocity);
        float* v = read_vels(&fx, &topo, dyn, 0, n, NULL);          /* (packed: a box of zeros decodes to zeros) */
        int moving = 0;
        for (uint32_t p = 0; p < n; ++p) moving += v[3 * p] != 0.0f || v[3 * p + 1] != 0.0f || v[3 * p + 2] != 0.0f;
        EXPECT_EQ(0, moving);
        free(blk); free(v);
    }

    /* one source of velocities at a time */
    md_render_mol_atoms_t both = atoms;
    both.velocity = P;
    EXPECT_FALSE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &both, 0, content));

    free(d); free(x1); free(x0);
    md_gpu_free(fx.gfx, P);
    md_gpu_free(fx.gfx, dyn);
    md_gpu_free(fx.gfx, topo.base);
    md_render_mol_destroy(kernels);
    md_vm_arena_destroy(alloc);
    f_close(&fx);
}

/* A bond across the periodic boundary: one water's hydrogen wrapped to the far face of the cell (moved by a), its
   bond to the oxygen then nearly as long as the cell, but 1 A at their nearest images. Drawn as two halves, each from
   its atom toward the other's nearest image: nothing along the span between the faces, a half at each atom, picked
   as the bond and its own atom. Only that water shown. From the positions with their cell, then from a resident
   frame of them, whose cell the update copies. */
UTEST(render, mol_bonds_across_the_cell) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(load_system(&sys, &state, MD_UNITTEST_DATA_DIR "/tryptophan-md.gro"));
    const uint32_t n = (uint32_t)sys.atom.count;
    float cell[9];
    md_render_mol_frame_cell(cell, &state.unitcell);
    ASSERT_GT(cell[0], 10.0f);

    /* a water (a molecule of three atoms) and its oxygen's bond to a hydrogen */
    int32_t o = -1, h = -1, bond = -1;
    for (size_t m = 0; m < sys.molecule.count && bond < 0; ++m) {
        if (sys.molecule.offset[m + 1] - sys.molecule.offset[m] != 3) continue;
        for (size_t i = 0; i < sys.bond.count; ++i) {
            const uint32_t a = md_bond_pair(&sys.bond, (md_bond_idx_t)(i)).idx[0], b = md_bond_pair(&sys.bond, (md_bond_idx_t)(i)).idx[1];
            bool in_a = false, in_b = false;
            for (uint32_t s = sys.molecule.offset[m]; s < sys.molecule.offset[m + 1]; ++s) {
                in_a |= md_system_molecule_slot_atom(&sys, s) == a;
                in_b |= md_system_molecule_slot_atom(&sys, s) == b;
            }
            if (in_a && in_b) { o = (int32_t)a; h = (int32_t)b; bond = (int32_t)i; break; }
        }
    }
    ASSERT_GE(bond, 0);
    float* x = malloc((size_t)n * 12);
    memcpy(x, state.xyz, (size_t)n * 12);
    double po[3], ph[3], d[3];
    const float sgn = x[3 * h] < 0.5f * cell[0] ? 1.0f : -1.0f;    /* to the other half of the cell */
    for (int k = 0; k < 3; ++k) {
        d[k]  = x[3 * h + k] - x[3 * o + k];             /* as it was: the nearest images */
        x[3 * h + k] += sgn * cell[k];                   /* wrapped across an a face */
        po[k] = x[3 * o + k];
        ph[k] = x[3 * h + k];
    }
    uint32_t* vis = calloc((n + 31) / 32, 4);
    for (size_t m = 0; m < sys.molecule.count; ++m) {
        bool ours = false;
        for (uint32_t s = sys.molecule.offset[m]; s < sys.molecule.offset[m + 1]; ++s) ours |= md_system_molecule_slot_atom(&sys, s) == (uint32_t)o;
        if (!ours) continue;
        for (uint32_t s = sys.molecule.offset[m]; s < sys.molecule.offset[m + 1]; ++s) vis[md_system_molecule_slot_atom(&sys, s) >> 5] |= 1u << (md_system_molecule_slot_atom(&sys, s) & 31);
    }

    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, NULL));
    md_temp_end(temp);
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
    md_gpu_addr_t P = f_buf(&fx, x, (size_t)n * 12);

    md_render_mol_rep_t rep = {0};
    rep.key = 9; rep.type = MD_RENDER_MOL_REP_BONDS; rep.params.bonds.radius = 0.2f; rep.bond_kinds = MD_RENDER_MOL_BONDS(MD_BOND_KIND_COVALENT);

    /* looking down z at the two atoms and the span between them, some 30 pixels an Angstrom */
    const uint32_t W = 1024, H = 1024;
    const float half = 0.5f * (float)fabs(ph[0] - po[0]) + 3.0f;
    cam_t c = { .ortho = true, .half_h = half, .aspect = 1.0f, .n = 0.0f, .far_ = 1000.0f };
    md_render_camera_t cam = make_camera(&c);
    cam.view[12] = -0.5f * (float)(po[0] + ph[0]); cam.view[13] = -0.5f * (float)(po[1] + ph[1]); cam.view[14] = -(cell[8] + 40.0f);
    #define PX(p) (uint32_t)((((p)[0] + cam.view[12]) / half * 0.5 + 0.5) * W)
    #define PY(p) (uint32_t)((0.5 - ((p)[1] + cam.view[13]) / half * 0.5) * H)

    md_render_mol_frames_t fr;
    md_gpu_addr_t frb = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, md_render_mol_frames_size(&topo, 1)).gpu;
    ASSERT_TRUE(md_render_mol_frames_init(&fr, &topo, frb, 1));
    uint16_t* q = malloc((size_t)n * 6);

    for (int path = 0; path < 2; ++path) {
        md_render_mol_atoms_t atoms = {0};
        atoms.visible.data = f_buf(&fx, vis, (n + 31) / 32 * 4);
        if (path == 0) {
            atoms.position = P;
            memcpy(atoms.cell, cell, sizeof(cell));
        } else {
            md_render_mol_frame_t f;
            md_render_mol_frame_quantize(&f, q, x, 0, n, cell, NULL);
            ASSERT_TRUE(md_render_mol_frame_upload(kernels, fx.gfx, &topo, dyn, &fr, 0, &f, 0));
            EXPECT_EQ(1u, fr.periodic);
            atoms.frames = &fr;
            atoms.frame_count = 1;
        }
        ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, 0, NULL));
        md_render_batch_t b[8];
        const uint32_t nb = md_render_mol_emit(&topo, dyn, &atoms, &rep, b, 8);
        ASSERT_EQ(2u, nb);
        EXPECT_EQ(b[0].key | MD_RENDER_MOL_PART_HALF, b[1].key);
        md_render_frame_t f = frame_of(W, H, cam, b, nb);
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));

        /* the span between the faces: nothing; a half at each atom, 0.4 of the way to the other's nearest image (clear
           of the other bond, 0.2 A thick) */
        double mid[3], so[3], sh[3];
        for (int k = 0; k < 3; ++k) { mid[k] = 0.5 * (po[k] + ph[k]); so[k] = po[k] + 0.4 * d[k]; sh[k] = ph[k] - 0.4 * d[k]; }
        md_render_pick_t pk;
        ASSERT_TRUE(f_pick(&fx, PX(mid), PY(mid), &pk));
        EXPECT_EQ(0u, (unsigned)pk.key);
        const double* at[2] = { so, sh };
        const int32_t atom[2] = { o, h };
        for (int e = 0; e < 2; ++e) {
            ASSERT_TRUE(f_pick(&fx, PX(at[e]), PY(at[e]), &pk));
            md_render_mol_hit_t hit;
            ASSERT_TRUE(md_render_mol_decode_pick(&pk, &hit));
            EXPECT_EQ(MD_RENDER_MOL_HIT_BOND, hit.kind);
            EXPECT_EQ((uint32_t)bond, hit.bond);
            EXPECT_EQ((uint32_t)atom[e], hit.atom);
            printf("    %s, the half at atom %d: %s, bond %u, atom %u\n", path ? "frames" : "positions", atom[e],
                   hit.kind == MD_RENDER_MOL_HIT_BOND ? "a bond" : "no bond", hit.bond, hit.atom);
        }
    }
    #undef PX
    #undef PY
    free(q); free(vis); free(x);
    md_gpu_free(fx.gfx, frb);
    md_gpu_free(fx.gfx, P);
    md_gpu_free(fx.gfx, dyn);
    md_gpu_free(fx.gfx, topo.base);
    md_render_mol_destroy(kernels);
    md_vm_arena_destroy(alloc);
    f_close(&fx);
}

/* The caller's pairs (PAIRS) draw what the topology's bonds draw (BONDS)
   when they are those bonds: through the per-frame block's points (the
   index map from atoms), so through a regroup that moves molecules a jump
   carried to other cells, with the same derived velocities; a pick reports
   the pair's id */
UTEST(render, mol_pairs_draw_what_bonds_draw) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(load_system(&sys, &state, MD_UNITTEST_DATA_DIR "/tryptophan-md.gro"));
    const uint32_t n = (uint32_t)sys.atom.count;
    uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};
    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, content));
    md_temp_end(temp);
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size_velocity).gpu;

    /* the covalent bonds as the caller's pairs, their ids reversed */
    const uint32_t kv = MD_RENDER_MOL_BOND_KIND(MD_BOND_KIND_COVALENT);
    uint32_t np = 0;
    uint32_t* pairs = malloc(sys.bond.count * 8);
    for (size_t i = 0; i < sys.bond.count; ++i) {
        if (MD_RENDER_MOL_BOND_KIND(md_bond_kind(md_bond_flags(&sys.bond, (md_bond_idx_t)(i)))) != kv) continue;
        pairs[2 * np] = md_bond_pair(&sys.bond, (md_bond_idx_t)(i)).idx[0]; pairs[2 * np + 1] = md_bond_pair(&sys.bond, (md_bond_idx_t)(i)).idx[1]; np++;
    }
    ASSERT_GT(np, 1000u);
    uint32_t* ids = malloc(np * 4);
    for (uint32_t i = 0; i < np; ++i) ids[i] = np - 1 - i;
    uint32_t offset[MD_RENDER_MOL_BOND_KIND_COUNT + 1];
    for (uint32_t k = 0; k <= MD_RENDER_MOL_BOND_KIND_COUNT; ++k) offset[k] = k <= kv ? 0 : np;

    float cell[9];
    md_render_mol_frame_cell(cell, &state.unitcell);
    float* x = malloc((size_t)n * 12);
    memcpy(x, state.xyz, (size_t)n * 12);
    md_gpu_addr_t P = f_buf(&fx, x, (size_t)n * 12);
    md_render_mol_atoms_t atoms = {0};
    atoms.position = P;
    memcpy(atoms.cell, cell, sizeof(cell));
    atoms.velocity_dt = 1.0f;

    md_render_mol_rep_t rp = {0}, rb = {0};
    rp.key = 7; rp.type = MD_RENDER_MOL_REP_PAIRS; rp.params.pairs.radius = 0.25f;
    const md_gpu_addr_t pair_atoms = f_buf(&fx, pairs, (size_t)np * 8);
    rp.pair_points = f_buf(&fx, NULL, (size_t)np * 8); rp.pair_id = f_buf(&fx, ids, (size_t)np * 4); rp.pair_offset = offset;   /* the points: after each update */
    rb.key = 8; rb.type = MD_RENDER_MOL_REP_BONDS; rb.params.bonds.radius = 0.25f; rb.bond_kinds = MD_RENDER_MOL_BONDS(MD_BOND_KIND_COVALENT);

    float lo[3] = { 1e30f, 1e30f, 1e30f }, hi[3] = { -1e30f, -1e30f, -1e30f };
    for (uint32_t i = 0; i < n; ++i) for (int k = 0; k < 3; ++k) { lo[k] = fminf(lo[k], x[3 * i + k]); hi[k] = fmaxf(hi[k], x[3 * i + k]); }
    const uint32_t W = 192, H = 192;
    cam_t c = { .ortho = true, .half_h = 0.6f * fmaxf(hi[0] - lo[0], hi[1] - lo[1]) + 2.0f, .aspect = 1.0f, .n = 0.0f, .far_ = 1000.0f };
    md_render_camera_t cam = make_camera(&c);
    cam.view[12] = -0.5f * (lo[0] + hi[0]); cam.view[13] = -0.5f * (lo[1] + hi[1]); cam.view[14] = -(hi[2] + 40.0f);
    md_render_view_t vb = md_render_view_create(fx.r, "bonds");
    ASSERT_TRUE(vb != NULL);
    float* dp = malloc(W * H * 4); float* db = malloc(W * H * 4);
    uint32_t* mp = malloc(W * H * 4); uint32_t* mb = malloc(W * H * 4);

    for (int step = 0; step < 2; ++step) {
        if (step == 1) {
            /* every atom a little further, every fifth small molecule across the cell too */
            for (uint32_t i = 0; i < n; ++i) { x[3 * i + 0] += 0.3f; x[3 * i + 1] -= 0.1f * (float)(i % 3); }
            const md_molecule_data_t* M = &sys.molecule;
            for (size_t m = 0; m < M->count; ++m) {
                if (M->offset[m + 1] - M->offset[m] > MD_RENDER_MOL_SMALL || m % 5) continue;
                for (uint32_t s = M->offset[m]; s < M->offset[m + 1]; ++s) for (int k = 0; k < 3; ++k) x[3 * md_system_molecule_slot_atom(&sys, s) + k] += cell[k];
            }
            md_gpu_upload(fx.gfx, P, x, (size_t)n * 12);
        }
        ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, content));
        ASSERT_TRUE(md_render_mol_points_of(kernels, fx.gfx, &topo, pair_atoms, rp.pair_points, 2u * np));
        md_render_batch_t bp[8], bb[8];
        const uint32_t np_b = md_render_mol_emit(&topo, dyn, &atoms, &rp, bp, 8);
        const uint32_t nb_b = md_render_mol_emit(&topo, dyn, &atoms, &rb, bb, 8);
        ASSERT_EQ(2u, np_b);            /* in the cell: the sticks, and their second halves across it */
        ASSERT_EQ(2u, nb_b);
        EXPECT_EQ((uint64_t)(7 << 8 | (MD_RENDER_MOL_PART_PAIRS + kv)), bp[0].key);
        EXPECT_EQ(bp[0].key | MD_RENDER_MOL_PART_HALF, bp[1].key);
        EXPECT_EQ(0u, bp[0].style.capsules.half);
        EXPECT_EQ(1u, bp[1].style.capsules.half);
        EXPECT_TRUE(bp[0].style.capsules.cell != 0 && bp[0].style.capsules.cell == bp[1].style.capsules.cell);
        EXPECT_TRUE(bp[0].points.velocity != 0);
        md_render_frame_t fp = frame_of(W, H, cam, bp, 2), fb = frame_of(W, H, cam, bb, 2);
        memcpy(fp.content, content, sizeof(content)); memcpy(fb.content, content, sizeof(content));
        fp.time = fb.time = (double)step;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &fp, NULL));
        ASSERT_TRUE(md_render_view_draw(fx.gfx, vb, &fb, NULL));
        ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).depth, dp, W * H * 4) && f_read(&fx, md_render_view_targets(vb).depth, db, W * H * 4));
        ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).motion, mp, W * H * 4) && f_read(&fx, md_render_view_targets(vb).motion, mb, W * H * 4));
        int covered = 0, depth_off = 0, motion_off = 0, moving = 0;
        for (uint32_t i = 0; i < W * H; ++i) {
            covered += db[i] > 0.0f;
            depth_off += dp[i] != db[i];
            motion_off += db[i] > 0.0f && mp[i] != mb[i];
            moving += db[i] > 0.0f && mb[i] != 0;
        }
        printf("    step %d: %d pixels of bonds, %d moving; %d of another depth, %d of another motion\n", step, covered, moving, depth_off, motion_off);
        EXPECT_GT(covered, (int)(W * H / 20));
        EXPECT_EQ(0, depth_off);
        EXPECT_EQ(0, motion_off);
        if (step == 1) EXPECT_GT(moving, covered / 2);
    }

    /* a pick on a pair: its id, the pair the topology's bond there joins */
    uint32_t px = W, py = H;
    for (uint32_t i = 0; i < W * H && px == W; ++i) if (dp[i] > 0.0f && (i % W) > W / 3 && (i / W) > H / 3) { px = i % W; py = i / W; }
    ASSERT_LT(px, W);
    md_render_pick_t pk;
    md_render_mol_hit_t hp, hb;
    ASSERT_TRUE(f_pick(&fx, px, py, &pk));
    ASSERT_TRUE(md_render_mol_decode_pick(&pk, &hp));
    EXPECT_EQ(MD_RENDER_MOL_HIT_PAIR, hp.kind);
    EXPECT_EQ(7u, (unsigned)hp.rep_key);
    ASSERT_LT(hp.bond, np);
    const uint32_t pi = np - 1 - hp.bond;                      /* the id's pair */
    EXPECT_TRUE(hp.atom == pairs[2 * pi] || hp.atom == pairs[2 * pi + 1]);
    ASSERT_TRUE(md_render_view_pick(fx.gfx, vb, px, py));
    md_gpu_stream_sync(fx.gfx);
    ASSERT_TRUE(md_render_view_pick_result(vb, &pk));
    ASSERT_TRUE(md_render_mol_decode_pick(&pk, &hb));
    EXPECT_EQ(MD_RENDER_MOL_HIT_BOND, hb.kind);
    const md_atom_pair_t bp2 = md_bond_pair(&sys.bond, (md_bond_idx_t)(hb.bond));
    EXPECT_TRUE((bp2.idx[0] == pairs[2 * pi] && bp2.idx[1] == pairs[2 * pi + 1]) || (bp2.idx[1] == pairs[2 * pi] && bp2.idx[0] == pairs[2 * pi + 1]));

    /* refused: no pairs, or no offsets */
    md_render_mol_rep_t bad = rp;
    bad.pair_offset = NULL;
    EXPECT_EQ(0u, md_render_mol_emit(&topo, dyn, &atoms, &bad, NULL, 0));

    free(dp); free(db); free(mp); free(mb); free(x); free(pairs); free(ids);
    md_render_view_destroy(fx.gfx, vb);
    md_gpu_free(fx.gfx, P);
    md_gpu_free(fx.gfx, dyn);
    md_gpu_free(fx.gfx, topo.base);
    md_render_mol_destroy(kernels);
    md_vm_arena_destroy(alloc);
    f_close(&fx);
}

/* A representation's batches drawn into a view, its depth and motion read */
static bool mol_draw(fix_t* fx, md_render_view_t v, const md_render_mol_topo_t* topo, md_gpu_addr_t dyn, const md_render_mol_atoms_t* atoms,
                     const md_render_mol_rep_t* rep, md_render_camera_t cam, uint32_t W, uint32_t H, const uint64_t* content, double time,
                     float* depth, uint32_t* motion) {
    md_render_batch_t b[32];
    const uint32_t n = md_render_mol_emit(topo, dyn, atoms, rep, b, 32);
    if (n == 0 || n > 32) return false;
    md_render_frame_t f = frame_of(W, H, cam, b, n);
    memcpy(f.content, content, sizeof(f.content));
    f.time = time;
    return md_render_view_draw(fx->gfx, v, &f, NULL) && f_read(fx, md_render_view_targets(v).depth, depth, W * H * 4) &&
           f_read(fx, md_render_view_targets(v).motion, motion, W * H * 4);
}

/* Depth and motion of two draws compared: pixels of another depth, of
   another motion where the depth is the same (by more than a twentieth of a
   pixel: a tie at a joint between two sticks' round ends goes to either,
   llvmpipe from run to run, and their motions there differ by a rounding) */
static void depth_motion_off(const float* d0, const uint32_t* m0, const float* d1, const uint32_t* m1, uint32_t n, int* covered, int* depth_off,
                             int* motion_off) {
    *covered = *depth_off = *motion_off = 0;
    for (uint32_t i = 0; i < n; ++i) {
        *covered   += d0[i] > 0.0f;
        *depth_off += d1[i] != d0[i];
        if (!(d0[i] > 0.0f) || d1[i] != d0[i] || m1[i] == m0[i]) continue;
        const float dm = fmaxf(fabsf(half_bits_to_float(m1[i] & 0xFFFFu) - half_bits_to_float(m0[i] & 0xFFFFu)),
                               fabsf(half_bits_to_float(m1[i] >> 16) - half_bits_to_float(m0[i] >> 16)));
        *motion_off += dm > 0.05f;
    }
}

/* A frame's bonds (md_render_mol_bonds_t) that are the system's draw what
   the system draws, through a regroup that moves the waters (and their
   bonds). Without a chemistry: every third bond broken and formed again,
   the sticks (a pick of one formed reports its id, sys->bond.count past
   its index, never a broken bond); only broken, less. With the whole system
   as the region (md_chem_delta_t of every atom, bond and ring, as perceived)
   and the bond orders: its sticks, multiple sticks, circles and partners,
   all of them the frame's own */
UTEST(render, mol_frame_bonds_draw_the_system) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(load_system(&sys, &state, MD_UNITTEST_DATA_DIR "/tryptophan-md.gro"));
    const uint32_t n = (uint32_t)sys.atom.count, count = (uint32_t)sys.bond.count;
    uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};
    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, content));
    ASSERT_GT(topo.small_bond_count, 100u);
    ASSERT_GT(topo.orders.order_count[0], 0u);
    ASSERT_GT(topo.orders.aromatic_count[3] + topo.orders.aromatic_count[2], 0u);
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size_velocity).gpu;

    /* every third covalent bond broken and formed again (its flags kept) */
    md_bitmask_t broken = md_bitmask_create(0, count, alloc);
    md_atom_pair_t*  fpair = md_alloc(alloc, ((size_t)count + 1) * sizeof(md_atom_pair_t));
    md_bond_flags_t* fflag = md_alloc(alloc, ((size_t)count + 1) * sizeof(md_bond_flags_t));
    uint32_t nf = 0;
    for (uint32_t i = 0; i < count; ++i) {
        if (i % 3 || md_bond_kind(md_bond_flags(&sys.bond, (md_bond_idx_t)(i))) != MD_BOND_KIND_COVALENT) continue;
        md_bitmask_set_bit(&broken, i);
        fpair[nf] = md_bond_pair(&sys.bond, (md_bond_idx_t)(i));
        fflag[nf++] = md_bond_flags(&sys.bond, (md_bond_idx_t)(i));
    }
    ASSERT_GT(nf, 1000u);
    md_bond_delta_t again  = { .broken = md_bitmask_view(&broken), .num_formed = nf, .formed_pair = fpair, .formed_flags = fflag };
    md_bond_delta_t gone   = { .broken = md_bitmask_view(&broken) };
    /* the whole system as the region, as perceived */
    md_chem_delta_t whole = {0};
    whole.num_atoms  = n;
    whole.atom_idx   = md_alloc(alloc, (size_t)n * sizeof(int32_t));
    whole.atom_flags = md_alloc(alloc, (size_t)n * sizeof(md_atom_flags_t));
    for (uint32_t i = 0; i < n; ++i) { whole.atom_idx[i] = (int32_t)i; whole.atom_flags[i] = sys.atom.flags[i]; }
    whole.bond_idx   = md_alloc(alloc, ((size_t)count + 1) * 4u);
    whole.bond_flags = md_alloc(alloc, ((size_t)count + 1) * sizeof(md_bond_flags_t));
    for (uint32_t i = 0; i < count; ++i) {
        if (md_bond_kind(md_bond_flags(&sys.bond, (md_bond_idx_t)(i))) != MD_BOND_KIND_COVALENT) continue;
        whole.bond_idx[whole.num_bonds] = i;
        whole.bond_flags[whole.num_bonds++] = md_bond_flags(&sys.bond, (md_bond_idx_t)(i));
    }
    whole.ring = sys.ring;
    const md_bond_delta_t none = {0};

    md_render_mol_bonds_t fb[3];
    const md_bond_delta_t* deltas[3] = { &again, &gone, &none };
    const md_chem_delta_t* chems[3]  = { NULL, NULL, &whole };
    for (int k = 0; k < 3; ++k) {
        md_render_mol_bonds_plan_t bp;
        ASSERT_TRUE(md_render_mol_bonds_plan(&bp, &sys, NULL, NULL, deltas[k], chems[k], temp));
        ASSERT_TRUE(md_render_mol_bonds_write(fx.gfx, &fb[k], &bp, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, bp.size).gpu, content));
    }
    EXPECT_EQ(nf, fb[0].pair_offset[MD_RENDER_MOL_BOND_KIND_COUNT]);
    EXPECT_EQ(0u, fb[1].pair_offset[MD_RENDER_MOL_BOND_KIND_COUNT]);
    EXPECT_EQ(topo.orders.order_count[0], fb[2].orders.order_count[0]);
    EXPECT_EQ(topo.orders.order_count[1], fb[2].orders.order_count[1]);
    EXPECT_EQ(topo.orders.partner_count, fb[2].orders.partner_count);
    for (uint32_t k = 0; k < MD_RENDER_MOL_RING_SIZES; ++k) EXPECT_EQ(topo.orders.aromatic_count[k], fb[2].orders.aromatic_count[k]);
    md_temp_end(temp);

    float cell[9];
    md_render_mol_frame_cell(cell, &state.unitcell);
    float* x = malloc((size_t)n * 12);
    memcpy(x, state.xyz, (size_t)n * 12);
    md_gpu_addr_t P = f_buf(&fx, x, (size_t)n * 12);
    md_render_mol_atoms_t atoms = {0};
    atoms.position = P;
    memcpy(atoms.cell, cell, sizeof(cell));
    atoms.velocity_dt = 1.0f;

    md_render_mol_rep_t rep = {0};
    rep.key = 5; rep.type = MD_RENDER_MOL_REP_LICORICE; rep.params.licorice.radius = 0.25f;
    float lo[3] = { 1e30f, 1e30f, 1e30f }, hi[3] = { -1e30f, -1e30f, -1e30f };
    for (uint32_t i = 0; i < n; ++i) for (int k = 0; k < 3; ++k) { lo[k] = fminf(lo[k], x[3 * i + k]); hi[k] = fmaxf(hi[k], x[3 * i + k]); }
    const uint32_t W = 192, H = 192;
    cam_t c = { .ortho = true, .half_h = 0.6f * fmaxf(hi[0] - lo[0], hi[1] - lo[1]) + 2.0f, .aspect = 1.0f, .n = 0.0f, .far_ = 1000.0f };
    md_render_camera_t cam = make_camera(&c);
    cam.view[12] = -0.5f * (lo[0] + hi[0]); cam.view[13] = -0.5f * (lo[1] + hi[1]); cam.view[14] = -(hi[2] + 40.0f);
    /* a view per draw, each drawn once a step: the motion over the same time */
    md_render_view_t vs[2], vf[2][3];
    for (int o = 0; o < 2; ++o) {
        vs[o] = md_render_view_create(fx.r, "system");
        ASSERT_TRUE(vs[o] != NULL);
        for (int k = 0; k < 3; ++k) { vf[o][k] = md_render_view_create(fx.r, "frame"); ASSERT_TRUE(vf[o][k] != NULL); }
    }
    float* d0 = malloc(W * H * 4); float* d1 = malloc(W * H * 4);
    uint32_t* m0 = malloc(W * H * 4); uint32_t* m1 = malloc(W * H * 4);

    /* a frame, then every atom a little further and every fifth small
       molecule across the cell: regrouped */
    for (int step = 0; step < 2; ++step) {
        if (step == 1) {
            for (uint32_t i = 0; i < n; ++i) { x[3 * i + 0] += 0.3f; x[3 * i + 1] -= 0.1f * (float)(i % 3); }
            const md_molecule_data_t* M = &sys.molecule;
            for (size_t m = 0; m < M->count; ++m) {
                if (M->offset[m + 1] - M->offset[m] > MD_RENDER_MOL_SMALL || m % 5) continue;
                for (uint32_t q = M->offset[m]; q < M->offset[m + 1]; ++q) for (int k = 0; k < 3; ++k) x[3 * md_system_molecule_slot_atom(&sys, q) + k] += cell[k];
            }
            md_gpu_upload(fx.gfx, P, x, (size_t)n * 12);
        }
        /* one update a step, with the bonds whose orders want sides (theirs
           kept in their block, so the other draws need none) */
        atoms.bonds = &fb[2];
        ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, content));
        for (int k = 0; k < 2; ++k) ASSERT_TRUE(md_render_mol_bonds_points(kernels, fx.gfx, &topo, &fb[k]));   /* the others' points */
        for (int orders = 0; orders < 2; ++orders) {
            rep.bond_orders = orders != 0;
            atoms.bonds = NULL;
            ASSERT_TRUE(mol_draw(&fx, vs[orders], &topo, dyn, &atoms, &rep, cam, W, H, content, step, d0, m0));
            int moving = 0;
            for (uint32_t i = 0; i < W * H; ++i) moving += d0[i] > 0.0f && m0[i] != 0;
            if (step == 1) EXPECT_GT(moving, (int)(W * H / 40));
            for (int k = 0; k < 3; ++k) {
                if (orders != (k == 2) && k != 1) continue;
                atoms.bonds = &fb[k];
                ASSERT_TRUE(mol_draw(&fx, vf[orders][k], &topo, dyn, &atoms, &rep, cam, W, H, content, step, d1, m1));
                int covered, depth_off, motion_off;
                depth_motion_off(d0, m0, d1, m1, W * H, &covered, &depth_off, &motion_off);
                static const char* what[3] = { "every third bond broken and formed again", "every third bond broken", "the region the whole system" };
                printf("    step %d, %s, %s: %d of %d pixels of another depth (%d moving), %d of another motion\n", step, orders ? "bond orders" : "sticks",
                       what[k], depth_off, covered, moving, motion_off);
                EXPECT_GT(covered, (int)(W * H / 20));
                if (k == 1) {
                    EXPECT_GT(depth_off, covered / 50);
                    continue;
                }
                EXPECT_EQ(0, depth_off);
                EXPECT_EQ(0, motion_off);
                if (k != 0 || step != 1) continue;
                /* picks: a formed bond reports its id, never a broken one */
                int formed_hits = 0, broken_hits = 0, bond_hits = 0;
                for (uint32_t i = 0; i < W * H && formed_hits < 4; i += 37) {
                    if (!(d1[i] > 0.0f)) continue;
                    md_render_pick_t pk;
                    md_render_mol_hit_t h;
                    if (!md_render_view_pick(fx.gfx, vf[orders][k], i % W, i / W)) continue;
                    md_gpu_stream_sync(fx.gfx);
                    if (!md_render_view_pick_result(vf[orders][k], &pk) || !md_render_mol_decode_pick(&pk, &h)) continue;
                    if (h.kind == MD_RENDER_MOL_HIT_PAIR) {
                        formed_hits++;
                        ASSERT_GE(h.bond, count);
                        ASSERT_LT(h.bond - count, nf);
                        const md_atom_pair_t bp = fpair[h.bond - count];
                        EXPECT_TRUE(h.atom == (uint32_t)bp.idx[0] || h.atom == (uint32_t)bp.idx[1]);
                    } else if (h.kind == MD_RENDER_MOL_HIT_BOND) {
                        bond_hits++;
                        broken_hits += h.bond < count && md_bitmask_test_bit(&broken, h.bond);
                    }
                }
                printf("    picks: %d of formed bonds, %d of bonds, %d of broken ones\n", formed_hits, bond_hits, broken_hits);
                EXPECT_GT(formed_hits, 0);
                EXPECT_GT(bond_hits, 0);
                EXPECT_EQ(0, broken_hits);
            }
        }
    }
    /* refused: pairs on anything but PAIRS */
    md_render_mol_rep_t bad = rep;
    uint32_t offs[MD_RENDER_MOL_BOND_KIND_COUNT + 1] = {0};
    bad.pair_points = fb[0].pair_points; bad.pair_offset = offs;
    EXPECT_EQ(0u, md_render_mol_emit(&topo, dyn, &atoms, &bad, NULL, 0));

    free(d0); free(d1); free(m0); free(m1); free(x);
    for (int o = 0; o < 2; ++o) {
        md_render_view_destroy(fx.gfx, vs[o]);
        for (int k = 0; k < 3; ++k) md_render_view_destroy(fx.gfx, vf[o][k]);
    }
    md_gpu_free(fx.gfx, P);
    for (int k = 0; k < 3; ++k) md_gpu_free(fx.gfx, fb[k].bond_visible);
    md_gpu_free(fx.gfx, dyn);
    md_gpu_free(fx.gfx, topo.base);
    md_render_mol_destroy(kernels);
    md_vm_arena_destroy(alloc);
    f_close(&fx);
}

/* Benzene, a small molecule (12 atoms): its circle drawn (md_render_mol's
   small molecules regroup, their orders through each atom's point), picked
   where the molecule is, before and after the regroup moves them */
/* Every atom's point from the topology (md_render_mol_points_of: no map of every atom) is the point the copy has it
   at: before and after regroups that move the small molecules, in systems of static and small molecules; an atom
   that is not resident at 0 */
UTEST(render, mol_points_of_atoms) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const char* files[] = { MD_UNITTEST_DATA_DIR "/tryptophan-md.gro", MD_UNITTEST_DATA_DIR "/1a64.pdb", MD_UNITTEST_DATA_DIR "/tubulin-A-B.pdb",
                            MD_UNITTEST_DATA_DIR "/1LAF.pdb" };
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    for (size_t f = 0; f < sizeof(files) / sizeof(files[0]); ++f) {
        md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
        md_system_t sys = { .alloc = alloc };
        md_system_state_t state = { .alloc = alloc };
        ASSERT_TRUE(load_system(&sys, &state, files[f]));
        const uint32_t n = (uint32_t)sys.atom.count;
        md_temp_scope_t temp = md_temp_begin();
        md_render_mol_plan_t plan;
        ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
        md_render_mol_topo_t topo;
        ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, NULL));
        md_temp_end(temp);
        md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
        float* x = malloc((size_t)n * 12);
        memcpy(x, state.xyz, (size_t)n * 12);
        md_gpu_addr_t P = f_buf(&fx, x, (size_t)n * 12);
        md_render_mol_atoms_t atoms = {0};
        atoms.position = P;
        uint32_t* idx = malloc((size_t)n * 4);
        for (uint32_t i = 0; i < n; ++i) idx[i] = i;
        md_gpu_addr_t A = f_buf(&fx, idx, (size_t)n * 4), Q = f_buf(&fx, NULL, (size_t)n * 4);
        for (int step = 0; step < 3; ++step) {
            if (step) {                     /* everything a third of the system along x: the small molecules regrouped */
                float lo = 1e30f, hi = -1e30f;
                for (uint32_t i = 0; i < n; ++i) { lo = fminf(lo, x[3 * i]); hi = fmaxf(hi, x[3 * i]); }
                for (uint32_t i = 0; i < n; ++i) { x[3 * i] += (hi - lo) / 3.0f; if (x[3 * i] > hi) x[3 * i] -= hi - lo; }
                md_gpu_upload(fx.gfx, P, x, (size_t)n * 12);
            }
            ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, NULL));
            ASSERT_TRUE(md_render_mol_points_of(kernels, fx.gfx, &topo, A, Q, n));
            uint32_t* got = (uint32_t*)read_block(&fx, Q, (size_t)n * 4);
            uint32_t* ord = (uint32_t*)point_order_dev(&fx, &topo, topo.point_count);
            uint32_t* want = calloc(n, 4);
            for (uint32_t p = 0; p < topo.point_count; ++p) want[ord[p]] = p;
            int wrong = 0, first = -1;
            for (uint32_t i = 0; i < n; ++i) if (got[i] != want[i]) { wrong++; if (first < 0) first = (int)i; }
            printf("    %s, step %d: %u atoms (%u small, %u static runs), %d off%s\n", files[f] + strlen(MD_UNITTEST_DATA_DIR) + 1, step, n,
                   topo.small_atom_count, topo.static_run_count, wrong, wrong ? " (the first:" : "");
            if (wrong) printf("      atom %d: point %u, the copy's %u\n", first, got[first], want[first]);
            EXPECT_EQ(0, wrong);
            free(got); free(ord); free(want);
        }
        free(x); free(idx);
        md_gpu_free(fx.gfx, A); md_gpu_free(fx.gfx, Q); md_gpu_free(fx.gfx, P);
        md_gpu_free(fx.gfx, dyn);
        md_gpu_free(fx.gfx, topo.base);
        md_vm_arena_destroy(alloc);
    }
    md_render_mol_destroy(kernels);
    f_close(&fx);
}

UTEST(render, mol_small_molecule_orders) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    /* 27 benzenes in the xy plane, 9 apart in a box of 27 */
    char* pdb = md_alloc(alloc, 1 << 16);
    int len = sprintf(pdb, "CRYST1   27.000   27.000   27.000  90.00  90.00  90.00 P 1           1\n");
    int serial = 1;
    for (int m = 0; m < 27; ++m) {
        const float cx = 4.5f + 9.0f * (float)(m % 3), cy = 4.5f + 9.0f * (float)((m / 3) % 3), cz = 4.5f + 9.0f * (float)(m / 9);
        for (int e = 0; e < 2; ++e) {
            for (int k = 0; k < 6; ++k) {
                const float a = 1.0471976f * (float)k, r = e ? 2.479f : 1.39f;
                len += sprintf(pdb + len, "HETATM%5d %-4s BNZ A%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n", serial++, e ? " H" : " C", m + 1,
                               cx + r * cosf(a), cy + r * sinf(a), cz, e ? "H" : "C");
            }
        }
    }
    len += sprintf(pdb + len, "END\n");
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(md_pdb_system_init_from_str(&sys, &state, (md_str_t){ pdb, (size_t)len }, NULL));
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
    const uint32_t n = (uint32_t)sys.atom.count;
    ASSERT_EQ(27u * 12u, n);
    uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};
    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, content));
    md_temp_end(temp);
    EXPECT_EQ(27u, topo.small_molecule_count);
    EXPECT_EQ(27u, topo.orders.aromatic_count[3]);
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
    float* x = malloc((size_t)n * 12);
    memcpy(x, state.xyz, (size_t)n * 12);
    md_gpu_addr_t P = f_buf(&fx, x, (size_t)n * 12);
    md_render_mol_atoms_t atoms = {0};
    atoms.position = P;
    md_render_mol_frame_cell(atoms.cell, &state.unitcell);
    md_render_mol_rep_t rep = {0};
    rep.key = 3; rep.type = MD_RENDER_MOL_REP_LICORICE; rep.params.licorice.radius = 0.2f; rep.bond_orders = true;
    const uint32_t W = 256, H = 256;
    cam_t c = { .ortho = true, .half_h = 16.0f, .aspect = 1.0f, .n = 0.0f, .far_ = 1000.0f };
    md_render_camera_t cam = make_camera(&c);
    cam.view[12] = -13.5f; cam.view[13] = -13.5f; cam.view[14] = -100.0f;
    float* depth = malloc(W * H * 4);
    uint32_t* motion = malloc(W * H * 4);
    /* each benzene of the front layer (z 22.5) picked on its circle: the
       apothem 1.204 less the inset 0.38, towards an edge's middle */
    for (int step = 0; step < 2; ++step) {
        if (step == 1) {        /* every molecule a third of the box along x, wrapped: regrouped */
            for (uint32_t i = 0; i < n; ++i) { x[3 * i] += 9.0f; if (x[3 * i] > 27.0f) x[3 * i] -= 27.0f; }
            md_gpu_upload(fx.gfx, P, x, (size_t)n * 12);
        }
        ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, content));
        ASSERT_TRUE(mol_draw(&fx, fx.view, &topo, dyn, &atoms, &rep, cam, W, H, content, step, depth, motion));
        int rings = 0, right = 0;
        for (int m = 18; m < 27; ++m) {
            float cx = 0, cy = 0;
            for (int k = 0; k < 6; ++k) { cx += x[3 * (12 * m + k)] / 6.0f; cy += x[3 * (12 * m + k) + 1] / 6.0f; }
            const float px = cx + 0.824f * cosf(0.5235988f), py = cy + 0.824f * sinf(0.5235988f);
            md_render_pick_t pk;
            md_render_mol_hit_t h;
            const uint32_t sx = (uint32_t)(((px + cam.view[12]) / c.half_h * 0.5f + 0.5f) * W);
            const uint32_t sy = (uint32_t)((0.5f - (py + cam.view[13]) / c.half_h * 0.5f) * H);
            if (!f_pick(&fx, sx, sy, &pk) || !md_render_mol_decode_pick(&pk, &h)) continue;
            rings += h.kind == MD_RENDER_MOL_HIT_RING;
            right += h.kind == MD_RENDER_MOL_HIT_RING && h.atom / 12u == (uint32_t)m && md_ring_atoms(&sys.ring, h.ring)[0] / 12 == m;
        }
        printf("    step %d: %d of the 9 front benzenes' circles picked, %d as their own\n", step, rings, right);
        EXPECT_EQ(9, rings);
        EXPECT_EQ(9, right);
    }
    free(x); free(depth); free(motion);
    md_gpu_free(fx.gfx, P);
    md_gpu_free(fx.gfx, dyn);
    md_gpu_free(fx.gfx, topo.base);
    md_render_mol_destroy(kernels);
    md_vm_arena_destroy(alloc);
    f_close(&fx);
}

/* A Diels-Alder reaction (test_chem's: butadiene and ethylene, as a frame
   cyclohexene): the frame's bonds as md_chem perceives them. The formed
   bonds and the region's are the frame's own: one double bond, the middle
   one of the butadiene, which the system has single; the system's three
   doubles hidden. Drawn, its sticks pick as that bond */
static const char render_diels_alder_before[] =
    "16\n" "diels_alder before\n"
    "C 0.8500 -0.0113 1.0574\n" "C 1.9229 0.4135 0.3803\n" "C 3.0805 -0.4135 0.1454\n" "C 4.1534 0.0113 -0.5317\n"
    "C 11.9048 0.0070 0.0359\n" "C 10.5710 -0.0070 -0.0359\n" "H 0.7872 -1.0117 1.4734\n" "H 0.0000 0.6463 1.2104\n"
    "H 1.9319 1.4272 -0.0150\n" "H 3.0715 -1.4272 0.5408\n" "H 5.0034 -0.6463 -0.6847\n" "H 4.2162 1.0117 -0.9476\n"
    "H 12.4725 -0.9167 0.0885\n" "H 12.4553 0.9426 0.0434\n" "H 10.0206 -0.9426 -0.0434\n" "H 10.0034 0.9167 -0.0885\n";
static const float render_diels_alder_after[16][3] = {
    { 3.4709f, -0.6842f, 0.2563f }, { 3.5206f, 0.6899f, -0.3459f }, { 2.4234f, 1.4151f, -0.6089f }, { 1.0302f, 0.9144f, -0.3607f },
    { 0.9723f, -0.5923f, -0.0956f }, { 2.0979f, -1.0368f, 0.8345f }, { 4.2226f, -0.7617f, 1.0500f }, { 3.7444f, -1.4108f, -0.5180f },
    { 4.5024f, 1.1004f, -0.5682f }, { 2.5261f, 2.4139f, -1.0257f }, { 0.3992f, 1.1488f, -1.2256f }, { 0.6155f, 1.4576f, 0.4968f },
    { 1.0530f, -1.1351f, -1.0462f }, { 0.0000f, -0.8534f, 0.3374f }, { 2.0379f, -2.1168f, 1.0098f }, { 1.9748f, -0.5491f, 1.8101f } };

static int32_t find_bond_of(const md_system_t* sys, int a, int b) {
    for (size_t i = 0; i < sys->bond.count; ++i) {
        const md_atom_pair_t p = md_bond_pair(&sys->bond, (md_bond_idx_t)(i));
        if ((p.idx[0] == a && p.idx[1] == b) || (p.idx[0] == b && p.idx[1] == a)) return (int32_t)i;
    }
    return -1;
}

UTEST(render, mol_frame_bonds_diels_alder) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(md_xyz_system_init_from_str(&sys, &state, md_str_from_cstr(render_diels_alder_before), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
    md_system_state_t frame = { .alloc = alloc };
    md_system_state_init(&frame, 16);
    for (int i = 0; i < 16; ++i) frame.xyz[i] = (md_float3_t){ render_diels_alder_after[i][0], render_diels_alder_after[i][1], render_diels_alder_after[i][2] };
    md_bond_delta_t delta = {0};
    const md_bond_delta_desc_t desc = { .tolerance = MD_BOND_DELTA_TOLERANCE, .breakable = MD_BOND_DELTA_BREAKABLE };
    ASSERT_TRUE(md_bond_delta_compute(&delta, &sys, &frame, &desc, alloc));
    ASSERT_EQ(2, (int)delta.num_formed);
    md_chem_delta_t chem = {0};
    ASSERT_TRUE(md_chem_perceive_delta(&chem, &sys, &frame, &delta, MD_CHEM_FLAG_PROTONATE_PH7, alloc));
    const int32_t c12 = find_bond_of(&sys, 1, 2), c01 = find_bond_of(&sys, 0, 1), c23 = find_bond_of(&sys, 2, 3), c45 = find_bond_of(&sys, 4, 5);
    ASSERT_TRUE(c12 >= 0 && c01 >= 0 && c23 >= 0 && c45 >= 0);
    const uint32_t count = (uint32_t)sys.bond.count;

    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    EXPECT_EQ(3u, plan.layout.orders.order_count[0]);       /* the system's: butadiene's two, ethylene's */
    md_render_mol_bonds_plan_t bp;
    ASSERT_TRUE(md_render_mol_bonds_plan(&bp, &sys, NULL, &frame, &delta, &chem, temp));
    const md_render_mol_bonds_t* L = &bp.layout;
    const uint8_t* img = bp.data;
    ASSERT_EQ(1u, L->orders.order_count[0]);
    EXPECT_EQ(0u, L->orders.order_count[1]);
    EXPECT_EQ((uint32_t)c12, ((const uint32_t*)(img + L->orders.order_id))[0]);
    const uint32_t* oa = (const uint32_t*)(img + L->orders.order_atoms);
    EXPECT_TRUE((oa[0] == 1 && oa[1] == 2) || (oa[0] == 2 && oa[1] == 1));
    const uint32_t* bv = (const uint32_t*)(img + L->bond_visible);
    #define BIT(w, i) (((w)[(i) >> 5] >> ((i) & 31)) & 1u)
    EXPECT_EQ(0u, BIT(bv, (uint32_t)c12));
    EXPECT_EQ(0u, BIT(bv, (uint32_t)c01));
    EXPECT_EQ(0u, BIT(bv, (uint32_t)c23));
    EXPECT_EQ(0u, BIT(bv, (uint32_t)c45));
    #undef BIT
    /* the frame's own sticks: every bond of the region but the double, the formed ones among them by their ids */
    const uint32_t np = L->pair_offset[MD_RENDER_MOL_BOND_KIND_COUNT];
    const uint32_t* pid = (const uint32_t*)(img + L->pair_id);
    uint32_t formed_ids = 0;
    for (uint32_t k = 0; k < np; ++k) { formed_ids += pid[k] >= count; EXPECT_NE((uint32_t)c12, pid[k]); }
    printf("    the frame's own: %u sticks (%u formed), %u double\n", np, formed_ids, L->orders.order_count[0]);
    EXPECT_EQ(2u, formed_ids);
    EXPECT_EQ((uint32_t)chem.num_bonds - 1u, np);

    fix_t fx;
    if (!f_open(&fx)) { md_temp_end(temp); md_vm_arena_destroy(alloc); UTEST_SKIP(f_skip_reason()); }
    uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, content));
    md_render_mol_bonds_t fb;
    ASSERT_TRUE(md_render_mol_bonds_write(fx.gfx, &fb, &bp, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, bp.size).gpu, content));
    md_temp_end(temp);
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
    md_gpu_addr_t P = f_buf(&fx, frame.xyz, 16 * 12);
    md_render_mol_atoms_t atoms = {0};
    atoms.position = P;
    atoms.bonds = &fb;
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, content));
    md_render_mol_rep_t rep = {0};
    rep.key = 9; rep.type = MD_RENDER_MOL_REP_LICORICE; rep.params.licorice.radius = 0.2f; rep.bond_orders = true;
    /* looking down the plane of the ring's double bond face on: along its
       neighbours' normal, so its two sticks lie side by side */
    const md_float3_t a = frame.xyz[1], b = frame.xyz[2], r3 = frame.xyz[3];
    const double u[3] = { b.x - a.x, b.y - a.y, b.z - a.z }, v[3] = { r3.x - a.x, r3.y - a.y, r3.z - a.z };
    double nz[3];
    cross3(u, v, nz);
    double ln = sqrt(dot3(nz, nz)), lu = sqrt(dot3(u, u));
    double ex[3] = { u[0] / lu, u[1] / lu, u[2] / lu }, ez[3] = { nz[0] / ln, nz[1] / ln, nz[2] / ln }, ey[3];
    cross3(ez, ex, ey);
    const double mid[3] = { 0.5 * (a.x + b.x), 0.5 * (a.y + b.y), 0.5 * (a.z + b.z) };
    const uint32_t W = 128, H = 128;
    cam_t c = { .ortho = true, .half_h = 2.0f, .aspect = 1.0f, .n = 0.0f, .far_ = 1000.0f };
    md_render_camera_t cam = make_camera(&c);
    for (int i = 0; i < 3; ++i) { cam.view[4 * i + 0] = (float)ex[i]; cam.view[4 * i + 1] = (float)ey[i]; cam.view[4 * i + 2] = (float)ez[i]; }
    cam.view[12] = (float)-dot3(ex, mid); cam.view[13] = (float)-dot3(ey, mid); cam.view[14] = (float)(-dot3(ez, mid) - 50.0);
    float* depth = malloc(W * H * 4);
    uint32_t* motion = malloc(W * H * 4);
    ASSERT_TRUE(mol_draw(&fx, fx.view, &topo, dyn, &atoms, &rep, cam, W, H, content, 0.0, depth, motion));
    /* along a vertical line through the bond's middle: the double's two sticks, as the bond */
    int on = 0, hidden = 0;
    for (uint32_t py = 0; py < H; ++py) {
        md_render_pick_t pk;
        md_render_mol_hit_t h;
        if (!f_pick(&fx, W / 2, py, &pk) || !md_render_mol_decode_pick(&pk, &h)) continue;
        on += h.kind == MD_RENDER_MOL_HIT_PAIR && h.bond == (uint32_t)c12;
        hidden += h.kind == MD_RENDER_MOL_HIT_BOND && (h.bond == (uint32_t)c12 || h.bond == (uint32_t)c01 || h.bond == (uint32_t)c23);
    }
    printf("    picks across the double bond: %d of it, %d of the system's bonds of the region\n", on, hidden);
    EXPECT_GT(on, 4);
    EXPECT_EQ(0, hidden);
    free(depth); free(motion);
    md_gpu_free(fx.gfx, P);
    md_gpu_free(fx.gfx, dyn);
    md_gpu_free(fx.gfx, fb.bond_visible);
    md_gpu_free(fx.gfx, topo.base);
    md_render_mol_destroy(kernels);
    md_vm_arena_destroy(alloc);
    f_close(&fx);
}

UTEST(render, mol_frames_interpolate) {
    frames_case(utest_result, false);
}

UTEST(render, mol_frames_resident_set) {
    frames_case(utest_result, true);
}

/* Leaving atoms out of the topology draws what hiding them draws: licorice
   from a topology of the resident atoms against plain batches of every atom
   with the others hidden (and the bonds between resident atoms), depth by
   depth, and picks of the same atoms and bonds */
UTEST(render, mol_resident_set_draws_what_hiding_draws) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(load_system(&sys, &state, MD_UNITTEST_DATA_DIR "/tryptophan-md.gro"));
    const uint32_t n = (uint32_t)sys.atom.count, nb = (uint32_t)sys.bond.count;
    md_bitmask_t mask = make_resident(&sys, true);
    md_bitset_t rset = md_bitmask_view(&mask);
    const uint32_t nres = (uint32_t)md_bitset_count(rset);

    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, &rset, temp));
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, NULL));
    md_temp_end(temp);
    EXPECT_EQ(nres, topo.point_count);
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
    md_gpu_addr_t P = f_buf(&fx, state.xyz, (size_t)n * 12);
    md_render_mol_atoms_t atoms = {0};
    atoms.position = P;
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, NULL));

    md_render_mol_rep_t rep = {0};
    rep.key  = 7;
    rep.type = MD_RENDER_MOL_REP_LICORICE;
    rep.params.licorice.radius = 0.3f;
    rep.bond_kinds = MD_RENDER_MOL_BONDS_ALL;
    md_render_batch_t batches[8];
    uint32_t nbat = md_render_mol_emit(&topo, dyn, &atoms, &rep, batches, 8);
    ASSERT_GE(nbat, 2u);
    EXPECT_EQ(nres, batches[nbat - 1].count);
    EXPECT_EQ(n, batches[nbat - 1].points.attr_count);

    /* the reference: every atom, the others hidden; the bonds between resident atoms */
    uint32_t* bits = calloc((n + 31) / 32, 4);
    for (uint32_t i = 0; i < n; ++i) if (md_bitset_test(rset, i)) bits[i >> 5] |= 1u << (i & 31);
    uint32_t* pairs = malloc((size_t)nb * 8);
    uint32_t* ids   = malloc((size_t)nb * 4);
    uint32_t kept = 0;
    for (uint32_t i = 0; i < nb; ++i) {
        uint32_t a = (uint32_t)md_bond_pair(&sys.bond, (md_bond_idx_t)(i)).idx[0], b = (uint32_t)md_bond_pair(&sys.bond, (md_bond_idx_t)(i)).idx[1];
        if (!md_bitset_test(rset, a) || !md_bitset_test(rset, b)) continue;
        pairs[2 * kept] = a; pairs[2 * kept + 1] = b; ids[kept] = i; kept++;
    }
    EXPECT_EQ(kept, topo.bond_count);
    md_render_batch_t plain[2];
    memset(plain, 0, sizeof(plain));
    const md_gpu_addr_t PC = copy_positions(&fx, &topo, dyn, &state, n);    /* where the copy has them (packed: within its error) */
    plain[0].key = 1; plain[0].kind = MD_RENDER_SPHERES; plain[0].count = n;
    plain[0].points.count = n; plain[0].points.position = PC;
    plain[0].points.visible[0].data = f_buf(&fx, bits, (n + 31) / 32 * 4);
    plain[0].style.spheres.radius_add = 0.3f;
    plain[1].key = 2; plain[1].kind = MD_RENDER_CAPSULES; plain[1].count = kept;
    plain[1].points.count = n; plain[1].points.position = PC;
    plain[1].index = f_buf(&fx, pairs, (size_t)kept * 8);
    plain[1].id    = f_buf(&fx, ids, (size_t)kept * 4);
    plain[1].style.capsules.radius = 0.3f;

    const uint32_t W = 160, H = 120;
    cam_t c = { .tan_half = 0.5f, .aspect = (float)W / H, .n = 1.0f };
    md_render_camera_t cam = make_camera(&c);
    cam.view[12] = -20.0f; cam.view[13] = -20.0f; cam.view[14] = -85.0f;
    md_render_view_t ref = md_render_view_create(fx.r, "reference");
    md_render_frame_t fr = frame_of(W, H, cam, plain, 2);
    md_render_debug_view(ref, MD_RENDER_DEBUG_NO_OCCLUSION | MD_RENDER_DEBUG_NO_COMPUTE_RASTER, 0.0f);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, ref, &fr, NULL));
    md_render_frame_t f = frame_of(W, H, cam, batches, nbat);
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    f.content[MD_RENDER_CONTENT_GEOMETRY]++;                 /* again, culling against the pyramid */
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_gpu_stream_sync(fx.gfx);
    int covered = 0;
    /* packed: the reference's positions decoded on the host, the copy's on the GPU, may differ in their last bit
       (1 to 4 pixels of some 4000 seen, from run to run) */
    EXPECT_LE(compare_views_ex(&fx, fx.view, ref, W, H, &covered, true), topo.packed_points ? 8 : 0);
    printf("    %u of %u atoms resident, %u of %u bonds; %d pixels covered\n", nres, n, kept, nb, covered);
    EXPECT_GT(covered, (int)(W * H / 8));

    int picked = 0, agree = 0;
    for (uint32_t y = 3; y < H; y += 11) for (uint32_t x = 5; x < W; x += 13) {
        md_render_pick_t pa, pb;
        ASSERT_TRUE(f_pick(&fx, x, y, &pa));
        if (!md_render_view_pick(fx.gfx, ref, x, y)) continue;
        md_gpu_stream_sync(fx.gfx);
        ASSERT_TRUE(md_render_view_pick_result(ref, &pb));
        if (pb.key == 0) { EXPECT_EQ(0u, (unsigned)pa.key); continue; }
        md_render_mol_hit_t hit;
        ASSERT_TRUE(md_render_mol_decode_pick(&pa, &hit));
        picked++;
        if (pb.kind == MD_RENDER_SPHERES) agree += hit.kind == MD_RENDER_MOL_HIT_ATOM && hit.atom == pb.attr;
        else                              agree += hit.kind == MD_RENDER_MOL_HIT_BOND && hit.bond == pb.id;
    }
    EXPECT_GT(picked, 10);
    EXPECT_EQ(picked, agree);

    md_gpu_stream_sync(fx.gfx);
    md_render_view_destroy(fx.gfx, ref);
    free(bits); free(pairs); free(ids);
    md_gpu_free(fx.gfx, dyn);
    md_gpu_free(fx.gfx, topo.base);
    md_render_mol_destroy(kernels);
    md_system_free(&sys);
    md_bitmask_free(&mask);
    f_close(&fx);
}

/* ---- The cartoon ------------------------------------------------------------------
   The protein backbone through md_render's splines: control points at the CAs
   (the topology), axes oriented by the update with memory across updates,
   profiles from the secondary structure; drawn and picked as residues. */

static uint32_t lcg_next(uint32_t* s) { *s = *s * 1664525u + 1013904223u; return *s; }
static float lcg_gauss(uint32_t* s) {
    float u1 = ((lcg_next(s) >> 8) + 1u) * (1.0f / 16777217.0f), u2 = (lcg_next(s) >> 8) * (1.0f / 16777216.0f);
    return sqrtf(-2.0f * logf(u1)) * cosf(6.2831853f * u2);
}

UTEST(render, mol_cartoon_backbone) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    /* the full curve, exact at any distance: the splines' subsampling (a level of detail, md_render_debug_spline_stride) off */
    md_render_debug_spline_stride(0.0f);
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(load_system(&sys, &state, MD_UNITTEST_DATA_DIR "/tubulin-A-B.pdb"));
    const md_protein_backbone_data_t* PB = &sys.protein_backbone;
    ASSERT_GT((uint32_t)PB->segment.count, 50u);
    uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};

    /* The topology: a control point per residue at its CA, pieces flagged */
    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    const md_render_mol_topo_t* L = &plan.layout;
    const uint32_t ncp = L->backbone_count;
    ASSERT_GT(ncp, 50u);
    {
        const uint8_t*  img   = (const uint8_t*)plan.data;
        const uint32_t* order = point_order(img, 0, L, ALL_POINTS(L));
        const uint32_t* idx   = (const uint32_t*)(img + L->backbone_index);
        const uint32_t* seg   = (const uint32_t*)(img + L->backbone_segment);
        const uint32_t* chain = (const uint32_t*)(img + L->backbone_chain);
        int bad = 0;
        for (uint32_t j = 0; j < ncp; ++j) {
            uint32_t ca = order[idx[j] & 0x3FFFFFFFu];
            if (seg[j] >= PB->segment.count || (uint32_t)PB->segment.atoms[seg[j]].ca != ca) bad++;
        }
        EXPECT_EQ(0, bad);
        for (uint32_t c = 0; c < L->backbone_chain_count; ++c) {
            EXPECT_TRUE((idx[chain[c]] & MD_RENDER_SPLINE_FIRST) != 0);
            EXPECT_TRUE((idx[chain[c + 1] - 1] & MD_RENDER_SPLINE_LAST) != 0);
            EXPECT_GE(chain[c + 1] - chain[c], 2u);
        }
        printf("    %u residues in %u pieces, of %u segments\n", ncp, L->backbone_chain_count, (uint32_t)PB->segment.count);
    }
    md_gpu_mem_t mem = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size);
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, mem.gpu, content));
    md_temp_end(temp);

    /* Positions, the update (axes), the secondary structure, the profile */
    const uint32_t na = (uint32_t)sys.atom.count;
    md_gpu_addr_t P = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, (uint64_t)na * 12).gpu;
    ASSERT_TRUE(md_render_mol_upload_state(fx.gfx, P, &state, content));
    md_render_mol_atoms_t atoms = {0};
    atoms.position = P;
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, 0, content));
    ASSERT_TRUE(md_system_state_backbone_compute(&state, &sys));
    const md_secondary_structure_t* ss = md_system_state_secondary_structure(&state, &sys);
    ASSERT_TRUE(ss != NULL);
    md_gpu_addr_t SS = f_buf(&fx, ss, PB->segment.count * sizeof(int32_t));
    md_gpu_addr_t prof = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, md_render_mol_cartoon_size(&topo)).gpu;
    const float scale[3] = { 1.0f, 1.0f, 1.0f };
    ASSERT_TRUE(md_render_mol_cartoon_profile(kernels, fx.gfx, &topo, prof, SS, scale, content));

    /* The profile: md_gl's shapes inside runs of one structure, and parts
       meeting without a step (md_render would cap them) */
    {
        float*    pf  = (float*)read_block(&fx, prof, (uint64_t)ncp * 16);
        uint32_t* idx = (uint32_t*)read_block(&fx, topo.backbone_index, (uint64_t)ncp * 4);
        uint32_t* seg = (uint32_t*)read_block(&fx, topo.backbone_segment, (uint64_t)ncp * 4);
        ASSERT_TRUE(pf && idx && seg);
        int runs[3] = { 0, 0, 0 }, bad = 0, steps = 0;
        for (uint32_t j = 0; j < ncp; ++j) {
            if (!(idx[j] & MD_RENDER_SPLINE_LAST) && (pf[4 * j + 1] != pf[4 * (j + 1)] || pf[4 * j + 3] != pf[4 * (j + 1) + 2])) steps++;
            if (j < 2 || j + 2 >= ncp) continue;
            int cls[5];
            bool same = true;
            for (int k = -2; k <= 2; ++k) {
                if (k < 0 && (idx[j + k + 1] & MD_RENDER_SPLINE_FIRST)) same = false;
                if (k > 0 && (idx[j + k - 1] & MD_RENDER_SPLINE_LAST)) same = false;
                int t = ss[seg[j + k]];
                cls[k + 2] = (t >= MD_SECONDARY_STRUCTURE_HELIX_310 && t <= MD_SECONDARY_STRUCTURE_HELIX_PI) ? 1 : (t == MD_SECONDARY_STRUCTURE_BETA_SHEET || t == MD_SECONDARY_STRUCTURE_BETA_BRIDGE) ? 2 : 0;
                if (cls[k + 2] != cls[0]) same = false;
            }
            if (!same) continue;
            const float want[3][2] = { { 0.0f, 0.2f }, { 1.0f, 0.2f }, { 1.4f, 0.1f } };
            const float* w = want[cls[0]];
            runs[cls[0]]++;
            if (fabsf(pf[4 * j] - w[0]) > 1e-6f || fabsf(pf[4 * j + 1] - w[0]) > 1e-6f || fabsf(pf[4 * j + 2] - w[1]) > 1e-6f || fabsf(pf[4 * j + 3] - w[1]) > 1e-6f) {
                if (bad < 4) printf("    control point %u (class %d): %g %g %g %g\n", j, cls[0], pf[4 * j], pf[4 * j + 1], pf[4 * j + 2], pf[4 * j + 3]);
                bad++;
            }
        }
        EXPECT_EQ(0, bad);
        EXPECT_EQ(0, steps);
        EXPECT_GT(runs[0], 5);
        EXPECT_GT(runs[1] + runs[2], 5);
        printf("    profiles inside runs: coil %d, helix %d, sheet %d\n", runs[0], runs[1], runs[2]);
        free(pf); free(idx); free(seg);
    }

    /* The axes: unit, across the trace, and (the first update decides from
       the structure alone) each within 90 degrees of the one before */
    md_render_mol_rep_t rep = {0};
    rep.key  = 7;
    rep.type = MD_RENDER_MOL_REP_CARTOON;
    rep.params.cartoon.profile = prof;
    rep.color.mode = MD_RENDER_COLOR_UNIFORM;
    rep.color.uniform = 0xFF40A0E0u;
    md_render_batch_t batch;
    ASSERT_EQ(1u, md_render_mol_emit(&topo, dyn, &atoms, &rep, &batch, 1));
    EXPECT_EQ(MD_RENDER_SPLINES, batch.kind);
    EXPECT_EQ(ncp, batch.count);
    const md_gpu_addr_t axes = batch.style.splines.axis;
    {
        float* ax = (float*)read_block(&fx, axes, (uint64_t)ncp * 16);
        uint32_t* idx = (uint32_t*)read_block(&fx, topo.backbone_index, (uint64_t)ncp * 4);
        uint32_t* order = (uint32_t*)point_order_dev(&fx, &topo, ALL_POINTS(&topo));
        float* cpts = read_points(&fx, &topo, dyn, 0, ALL_POINTS(&topo), NULL);   /* the copy's (packed: decoded) */
        int bad = 0;
        for (uint32_t j = 0; j < ncp; ++j) {
            const float* a = ax + 4 * j;
            float l = sqrtf(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
            uint32_t jp = (idx[j] & MD_RENDER_SPLINE_FIRST) ? j : j - 1, jn = (idx[j] & MD_RENDER_SPLINE_LAST) ? j : j + 1;
            const float* xp = cpts + 4 * (size_t)(idx[jp] & 0x3FFFFFFFu);
            const float* xn = cpts + 4 * (size_t)(idx[jn] & 0x3FFFFFFFu);
            float t[3] = { xn[0] - xp[0], xn[1] - xp[1], xn[2] - xp[2] };
            float tl = sqrtf(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]);
            float across = fabsf(a[0] * t[0] + a[1] * t[1] + a[2] * t[2]) / (tl * l);
            float prev = 1.0f;
            if (!(idx[j] & MD_RENDER_SPLINE_FIRST)) prev = a[0] * ax[4 * j - 4] + a[1] * ax[4 * j - 3] + a[2] * ax[4 * j - 2];
            if (fabsf(l - 1.0f) > 1e-4f || across > 1e-3f || prev < 0.0f) bad++;
        }
        EXPECT_EQ(0, bad);
        free(cpts);
        free(ax); free(idx); free(order);
    }

    /* Drawn: an orthographic view of the whole protein from +z; the curve
       point nearest the viewer (no part in front of it) picks as its residue */
    float lo[3] = { 1e30f, 1e30f, 1e30f }, hi[3] = { -1e30f, -1e30f, -1e30f };
    for (uint32_t i = 0; i < na; ++i) for (int k = 0; k < 3; ++k) { lo[k] = fminf(lo[k], (&state.xyz[i].x)[k]); hi[k] = fmaxf(hi[k], (&state.xyz[i].x)[k]); }
    const uint32_t W = 256, H = 256;
    float ext = fmaxf(hi[0] - lo[0], hi[1] - lo[1]) * 0.55f + 2.0f;
    cam_t c = { .ortho = true, .half_h = ext, .aspect = 1.0f, .n = 0.0f, .far_ = 1000.0f };
    md_render_camera_t cam = make_camera(&c);
    float ctr[3] = { 0.5f * (lo[0] + hi[0]), 0.5f * (lo[1] + hi[1]), hi[2] + 20.0f };
    cam.view[12] = -ctr[0]; cam.view[13] = -ctr[1]; cam.view[14] = -ctr[2];
    md_render_frame_t f = frame_of(W, H, cam, &batch, 1);
    memcpy(f.content, content, sizeof(content));
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    md_gpu_stream_sync(fx.gfx);
    md_render_stats_t st;
    ASSERT_TRUE(md_render_view_stats(fx.view, &st));
    EXPECT_GT(st.hardware[0] + st.hardware[1], ncp / 2);
    {
        uint32_t* idx = (uint32_t*)read_block(&fx, topo.backbone_index, (uint64_t)ncp * 4);
        uint32_t* order = (uint32_t*)point_order_dev(&fx, &topo, ALL_POINTS(&topo));
        uint32_t* seg = (uint32_t*)read_block(&fx, topo.backbone_segment, (uint64_t)ncp * 4);
        uint32_t best = 0;
        float bz = -1e30f, bp[3] = { 0, 0, 0 };
        for (uint32_t j = 0; j < ncp; ++j) {
            if (idx[j] & (MD_RENDER_SPLINE_FIRST | MD_RENDER_SPLINE_LAST)) continue;
            const float* a = &state.xyz[order[idx[j - 1] & 0x3FFFFFFFu]].x;
            const float* b = &state.xyz[order[idx[j] & 0x3FFFFFFFu]].x;
            const float* d = &state.xyz[order[idx[j + 1] & 0x3FFFFFFFu]].x;
            float q[3];
            for (int k = 0; k < 3; ++k) q[k] = (a[k] + 4.0f * b[k] + d[k]) / 6.0f;
            if (q[2] > bz) { bz = q[2]; best = j; memcpy(bp, q, sizeof(q)); }
        }
        uint32_t px = (uint32_t)(((bp[0] - ctr[0]) / ext * 0.5f + 0.5f) * W);
        uint32_t py = (uint32_t)((0.5f - (bp[1] - ctr[1]) / ext * 0.5f) * H);
        md_render_pick_t pk;
        md_render_mol_hit_t hit;
        ASSERT_TRUE(f_pick(&fx, px, py, &pk));
        ASSERT_TRUE(md_render_mol_decode_pick(&pk, &hit));
        EXPECT_EQ(MD_RENDER_MOL_HIT_BACKBONE, hit.kind);
        EXPECT_EQ(7u, (unsigned)hit.rep_key);
        EXPECT_EQ(seg[best], hit.segment);
        EXPECT_EQ((uint32_t)PB->segment.atoms[seg[best]].ca, hit.atom);
        EXPECT_EQ(UINT32_MAX, hit.bond);
        free(idx); free(order); free(seg);
    }

    /* Sides over a jittered trajectory (0.15 A per coordinate, 40 steps):
       with memory no axis turns over against its last; decided afresh every
       update (the reset), pairs near 90 degrees apart turn over against each
       other (a ribbon's half turn between two residues, what is seen; a
       whole piece turned over is not, and is not counted) */
    {
        md_float3_t* xyz = malloc((size_t)na * sizeof(md_float3_t));
        uint32_t* idx_host = (uint32_t*)read_block(&fx, topo.backbone_index, (uint64_t)ncp * 4);
        float* last = (float*)read_block(&fx, axes, (uint64_t)ncp * 16);
        int turned[2] = { 0, 0 };
        for (int mode = 0; mode < 2; ++mode) {
            uint32_t rng = 12345u;
            ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, MD_RENDER_MOL_UPDATE_RESET_BACKBONE, content));
            free(last);
            last = (float*)read_block(&fx, axes, (uint64_t)ncp * 16);
            for (int step = 0; step < 40; ++step) {
                for (uint32_t i = 0; i < na; ++i) {
                    xyz[i].x = state.xyz[i].x + 0.15f * lcg_gauss(&rng);
                    xyz[i].y = state.xyz[i].y + 0.15f * lcg_gauss(&rng);
                    xyz[i].z = state.xyz[i].z + 0.15f * lcg_gauss(&rng);
                }
                md_gpu_upload(fx.gfx, P, xyz, (size_t)na * 12);
                ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, mode ? MD_RENDER_MOL_UPDATE_RESET_BACKBONE : 0, content));
                float* now = (float*)read_block(&fx, axes, (uint64_t)ncp * 16);
                bool prev_over = false;
                for (uint32_t j = 0; j < ncp; ++j) {
                    float d = now[4 * j] * last[4 * j] + now[4 * j + 1] * last[4 * j + 1] + now[4 * j + 2] * last[4 * j + 2];
                    bool over = d < 0.0f;
                    if (mode == 0 && over) turned[0]++;
                    if (mode == 1 && !(idx_host[j] & MD_RENDER_SPLINE_FIRST) && over != prev_over) turned[1]++;
                    prev_over = over;
                }
                free(last);
                last = now;
            }
        }
        free(last); free(xyz); free(idx_host);
        printf("    in 40 jittered updates: %d axes turned over with memory, %d pairs against each other decided afresh\n", turned[0], turned[1]);
        EXPECT_EQ(0, turned[0]);
        EXPECT_GT(turned[1], 0);
    }

    md_gpu_free(fx.gfx, P);
    md_gpu_free(fx.gfx, dyn);
    md_gpu_free(fx.gfx, prof);
    md_gpu_free(fx.gfx, topo.base);
    md_render_mol_destroy(kernels);
    md_system_free(&sys);
    md_render_debug_spline_stride(-1.0f);
    f_close(&fx);
}

/* The cartoon of a nucleic acid (a nucleosome: 294 nucleotides of DNA in two
   strands, and its histones): the band through the C4', the rings of each
   nucleotide as polygons from their colour's corner, the sticks; the band's
   axes towards the bases; picks of a ring and of the band */
UTEST(render, mol_cartoon_nucleic) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(load_system(&sys, &state, MD_UNITTEST_DATA_DIR "/nucl-dna.gro"));
    const md_nucleic_backbone_data_t* NB = &sys.nucleic_backbone;
    const uint32_t nseg = (uint32_t)NB->segment.count;
    ASSERT_GT(nseg, 200u);
    uint32_t purines = 0;
    for (uint32_t g = 0; g < nseg; ++g) {
        md_str_t rn = md_system_residue_name(&sys, (size_t)NB->segment.res_idx[g]);
        purines += (md_str_contains_char(rn, 'A') || md_str_contains_char(rn, 'G')) ? 1u : 0u;
    }
    uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};

    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    const md_render_mol_topo_t* L = &plan.layout;
    const uint8_t*  img   = (const uint8_t*)plan.data;
    const uint32_t* order = point_order(img, 0, L, ALL_POINTS(L));
    printf("    %u nucleotides (%u purines) in %u strands: band %u, rings of 5 %u, of 6 %u, sticks %u\n", nseg, purines,
           (uint32_t)NB->range.count, L->nucleic_count, L->ring_count[2], L->ring_count[3], L->stick_count);
    /* Every nucleotide: a control point, a sugar, a ring of six, a purine's
       ring of five, a stick; the pieces the strands */
    EXPECT_EQ(nseg, L->nucleic_count);
    EXPECT_EQ(nseg + purines, L->ring_count[2]);
    EXPECT_EQ(nseg, L->ring_count[3]);
    EXPECT_EQ(nseg, L->stick_count);
    EXPECT_EQ(0u, L->ring_count[0] + L->ring_count[1] + L->ring_count[4]);
    {
        const uint32_t* idx  = (const uint32_t*)(img + L->nucleic_index);
        const uint32_t* seg  = (const uint32_t*)(img + L->nucleic_segment);
        const uint32_t* face = (const uint32_t*)(img + L->nucleic_face);
        int bad = 0, pieces = 0;
        for (uint32_t j = 0; j < L->nucleic_count; ++j) {
            const md_nucleic_acid_atoms_t at = NB->segment.atoms[seg[j]];
            if (order[idx[j] & 0x3FFFFFFFu] != (uint32_t)at.c4) bad++;
            uint32_t f = order[face[j]];        /* the glycosidic N: bonded to the C1', a nitrogen */
            if (md_bond_find(&sys.bond, (md_atom_idx_t)f, at.c1) < 0 || md_atom_atomic_number(&sys.atom, f) != 7) bad++;
            pieces += (idx[j] & MD_RENDER_SPLINE_FIRST) ? 1 : 0;
        }
        EXPECT_EQ(0, bad);
        EXPECT_EQ((int)NB->range.count, pieces);
        /* the rings: around, from the C1' of a sugar or a carbon of a base */
        for (uint32_t k = 2; k <= 3; ++k) {
            const uint32_t  nc  = 3 + k;
            const uint32_t* pts = (const uint32_t*)(img + L->ring_points[k]);
            const uint32_t* rs  = (const uint32_t*)(img + L->ring_segment[k]);
            int rbad = 0, sugars = 0;
            for (uint32_t r = 0; r < L->ring_count[k]; ++r) {
                const md_nucleic_acid_atoms_t at = NB->segment.atoms[rs[r]];
                for (uint32_t l = 0; l < nc; ++l) {
                    if (md_bond_find(&sys.bond, (md_atom_idx_t)order[pts[nc * r + l]], (md_atom_idx_t)order[pts[nc * r + (l + 1) % nc]]) < 0) rbad++;
                }
                uint32_t a0 = order[pts[nc * r]];
                bool sugar = false;
                for (uint32_t l = 0; l < nc; ++l) sugar |= order[pts[nc * r + l]] == (uint32_t)at.o4;
                sugars += sugar;
                if (sugar ? a0 != (uint32_t)at.c1 : md_atom_atomic_number(&sys.atom, a0) != 6) rbad++;
            }
            EXPECT_EQ(0, rbad);
            EXPECT_EQ(k == 2 ? (int)nseg : 0, sugars);
        }
        const uint32_t* sp = (const uint32_t*)(img + L->stick_points);
        const uint32_t* ss = (const uint32_t*)(img + L->stick_segment);
        int sbad = 0;
        for (uint32_t i = 0; i < L->stick_count; ++i) {
            if (order[sp[2 * i]] != (uint32_t)NB->segment.atoms[ss[i]].c1) sbad++;
            if (md_atom_atomic_number(&sys.atom, order[sp[2 * i + 1]]) != 7) sbad++;
        }
        EXPECT_EQ(0, sbad);
    }
    md_gpu_mem_t mem = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size);
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, mem.gpu, content));
    md_temp_end(temp);

    const uint32_t na = (uint32_t)sys.atom.count;
    md_gpu_addr_t P = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, (uint64_t)na * 12).gpu;
    ASSERT_TRUE(md_render_mol_upload_state(fx.gfx, P, &state, content));
    md_render_mol_atoms_t atoms = {0};
    atoms.position = P;
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, 0, content));

    /* The batches: the protein's band, the nucleic band, rings of 5 and 6, sticks */
    md_render_mol_rep_t rep = {0};
    rep.key  = 9;
    rep.type = MD_RENDER_MOL_REP_CARTOON;
    md_render_batch_t bt[8];
    ASSERT_EQ(5u, md_render_mol_emit(&topo, dyn, &atoms, &rep, bt, 8));
    EXPECT_EQ(MD_RENDER_SPLINES, bt[1].kind);
    EXPECT_TRUE(bt[1].style.splines.through);
    EXPECT_EQ(MD_RENDER_POLYGONS, bt[2].kind);
    EXPECT_EQ(5u, bt[2].style.polygons.corners);
    EXPECT_EQ(6u, bt[3].style.polygons.corners);
    EXPECT_EQ(MD_RENDER_CAPSULES, bt[4].kind);

    /* The axes: unit, across the chord, across the way to the base (so the
       faces face it) */
    {
        const uint32_t n = topo.nucleic_count;
        float*    ax   = (float*)read_block(&fx, bt[1].style.splines.axis, (uint64_t)n * 16);
        uint32_t* idx  = (uint32_t*)read_block(&fx, topo.nucleic_index, (uint64_t)n * 4);
        uint32_t* face = (uint32_t*)read_block(&fx, topo.nucleic_face, (uint64_t)n * 4);
        uint32_t* ord  = (uint32_t*)point_order_dev(&fx, &topo, ALL_POINTS(&topo));
        float*    cpts = read_points(&fx, &topo, dyn, 0, ALL_POINTS(&topo), NULL);   /* the copy's (packed: decoded) */
        int bad = 0;
        float worst = 0;
        for (uint32_t j = 0; j < n; ++j) {
            const float* a = ax + 4 * j;
            uint32_t jp = (idx[j] & MD_RENDER_SPLINE_FIRST) ? j : j - 1, jn = (idx[j] & MD_RENDER_SPLINE_LAST) ? j : j + 1;
            const float* xp = cpts + 4 * (size_t)(idx[jp] & 0x3FFFFFFFu);
            const float* xn = cpts + 4 * (size_t)(idx[jn] & 0x3FFFFFFFu);
            const float* c4 = cpts + 4 * (size_t)(idx[j] & 0x3FFFFFFFu);
            const float* fc = cpts + 4 * (size_t)face[j];
            float t[3] = { xn[0] - xp[0], xn[1] - xp[1], xn[2] - xp[2] }, F[3] = { fc[0] - c4[0], fc[1] - c4[1], fc[2] - c4[2] };
            float l  = sqrtf(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
            float tl = sqrtf(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]), fl = sqrtf(F[0] * F[0] + F[1] * F[1] + F[2] * F[2]);
            float at = fabsf(a[0] * t[0] + a[1] * t[1] + a[2] * t[2]) / tl, af = fabsf(a[0] * F[0] + a[1] * F[1] + a[2] * F[2]) / fl;
            worst = fmaxf(worst, fmaxf(at, af));
            if (fabsf(l - 1.0f) > 1e-4f || at > 1e-3f || af > 1e-3f) bad++;
        }
        EXPECT_EQ(0, bad);
        printf("    axes: across the chord and the way to the base within %.1e\n", worst);
        free(ax); free(idx); free(face); free(ord); free(cpts);
    }

    /* Picks: of one nucleotide alone (the representation's filter), viewed
       from +z: its ring of six at its centre, the band at its C4' */
    {
        const uint32_t g = nseg / 3;
        const md_nucleic_acid_atoms_t at = NB->segment.atoms[g];
        uint32_t words = (na + 31) / 32;
        uint32_t* bits = calloc(words, 4);
        const md_residue_idx_t res = NB->segment.res_idx[g];
        md_urange_t rr = md_system_residue_atom_range(&sys, (size_t)res);
        for (uint32_t i = (uint32_t)rr.beg; i < (uint32_t)rr.end; ++i) bits[i >> 5] |= 1u << (i & 31);
        rep.visible.data = f_buf(&fx, bits, (size_t)words * 4);
        ASSERT_EQ(5u, md_render_mol_emit(&topo, dyn, &atoms, &rep, bt, 8));
        /* the ring of six: its atoms, its centre */
        uint32_t* pts = (uint32_t*)read_block(&fx, topo.ring_points[3], (uint64_t)topo.ring_count[3] * 24);
        uint32_t* rs  = (uint32_t*)read_block(&fx, topo.ring_segment[3], (uint64_t)topo.ring_count[3] * 4);
        uint32_t* ord = (uint32_t*)point_order_dev(&fx, &topo, ALL_POINTS(&topo));
        int32_t ring = -1;
        for (uint32_t r = 0; r < topo.ring_count[3]; ++r) if (rs[r] == g) ring = (int32_t)r;
        ASSERT_GE(ring, 0);
        float cen[3] = { 0, 0, 0 }, lo[3] = { 1e30f, 1e30f, 1e30f }, hi[3] = { -1e30f, -1e30f, -1e30f };
        for (uint32_t l = 0; l < 6; ++l) for (int k = 0; k < 3; ++k) cen[k] += (&state.xyz[ord[pts[6 * ring + l]]].x)[k] / 6.0f;
        for (uint32_t i = (uint32_t)rr.beg; i < (uint32_t)rr.end; ++i) for (int k = 0; k < 3; ++k) { lo[k] = fminf(lo[k], (&state.xyz[i].x)[k]); hi[k] = fmaxf(hi[k], (&state.xyz[i].x)[k]); }
        const uint32_t W = 128, H = 128;
        float ext = fmaxf(hi[0] - lo[0], hi[1] - lo[1]) * 0.6f + 2.0f;
        cam_t c = { .ortho = true, .half_h = ext, .aspect = 1.0f, .n = 0.0f, .far_ = 1000.0f };
        md_render_camera_t cam = make_camera(&c);
        float ctr[3] = { 0.5f * (lo[0] + hi[0]), 0.5f * (lo[1] + hi[1]), hi[2] + 20.0f };
        cam.view[12] = -ctr[0]; cam.view[13] = -ctr[1]; cam.view[14] = -ctr[2];
        #define PX(x) ((uint32_t)((((x) - ctr[0]) / ext * 0.5f + 0.5f) * W))
        #define PY(y) ((uint32_t)((0.5f - ((y) - ctr[1]) / ext * 0.5f) * H))
        md_render_frame_t f = frame_of(W, H, cam, &bt[3], 1);       /* the rings of six */
        memcpy(f.content, content, sizeof(content));
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        md_render_pick_t pk;
        md_render_mol_hit_t hit;
        ASSERT_TRUE(f_pick(&fx, PX(cen[0]), PY(cen[1]), &pk));
        ASSERT_TRUE(md_render_mol_decode_pick(&pk, &hit));
        EXPECT_EQ(MD_RENDER_MOL_HIT_NUCLEOTIDE, hit.kind);
        EXPECT_EQ(9u, (unsigned)hit.rep_key);
        EXPECT_EQ(g, hit.segment);
        uint32_t near = 0;
        float bd = 1e30f;
        for (uint32_t l = 0; l < 6; ++l) {
            const float* q = &state.xyz[ord[pts[6 * ring + l]]].x;
            float d = (q[0] - hit.position[0]) * (q[0] - hit.position[0]) + (q[1] - hit.position[1]) * (q[1] - hit.position[1]) + (q[2] - hit.position[2]) * (q[2] - hit.position[2]);
            if (d < bd) { bd = d; near = ord[pts[6 * ring + l]]; }
        }
        EXPECT_EQ(near, hit.atom);
        /* the band at the C4': through it */
        f = frame_of(W, H, cam, &bt[1], 1);
        memcpy(f.content, content, sizeof(content));
        f.content[MD_RENDER_CONTENT_GEOMETRY]++;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        const float* c4 = &state.xyz[at.c4].x;
        ASSERT_TRUE(f_pick(&fx, PX(c4[0]), PY(c4[1]), &pk));
        ASSERT_TRUE(md_render_mol_decode_pick(&pk, &hit));
        EXPECT_EQ(MD_RENDER_MOL_HIT_NUCLEOTIDE, hit.kind);
        EXPECT_EQ(g, hit.segment);
        EXPECT_EQ((uint32_t)at.c4, hit.atom);
        #undef PX
        #undef PY
        free(pts); free(rs); free(ord); free(bits);
    }
    md_gpu_free(fx.gfx, P);
    md_gpu_free(fx.gfx, dyn);
    md_gpu_free(fx.gfx, topo.base);
    md_render_mol_destroy(kernels);
    md_system_free(&sys);
    f_close(&fx);
}

static uint16_t float_to_half(float f) {        /* round to nearest; tiny values to 0 (the tests' are not) */
    uint32_t x;
    memcpy(&x, &f, 4);
    uint32_t sign = (x >> 16) & 0x8000u;
    int32_t  e = (int32_t)((x >> 23) & 0xFFu) - 127 + 15;
    if ((x & 0x7FFFFFFFu) == 0 || e <= 0) return (uint16_t)sign;
    if (e >= 31) return (uint16_t)(sign | 0x7C00u);
    return (uint16_t)(sign | (((uint32_t)e << 10) + (((x & 0x7FFFFFu) + 0x1000u) >> 13)));
}

/* Derived points: the lipids' head centres of the Martini 3 lipid zoo (its
   molecules broken across the box as the run wrote them; the lipids of up
   to 16 beads small molecules, which every regroup moves among the points).
   Each the mean of its head's beads: as given without a cell, at their
   images nearest the first with the frames' cell; still after a regroup;
   its velocity the mean of theirs; standing for its first bead */
/* A derived point as the topology defines it, in double: the weighted sum of
   its members, each at its image nearest the first (L: an orthorhombic cell,
   NULL none) */
typedef struct der_ref_t { uint32_t count; const uint32_t* offset; const uint32_t* member; const float* weight; } der_ref_t;

/* A plan's derived points flat, as derive resolves their runs: per point its members' atoms (offset [count + 1],
   member, weight) and its radius. Allocated. */
static void derived_flat(const md_render_mol_plan_t* plan, uint32_t** off_out, uint32_t** mem_out, float** w_out, float** rad_out) {
    const uint8_t* img = plan->data;
    const md_render_mol_topo_t* T = &plan->layout;
    const uint32_t nd = T->derived_count;
    const uint32_t* start = (const uint32_t*)(img + T->derived_run_start);
    const uint32_t* info  = (const uint32_t*)(img + T->derived_run_info);
    const uint32_t* tmpl  = (const uint32_t*)(img + T->derived_template);
    const uint32_t* eoff  = (const uint32_t*)(img + T->derived_offset);
    const uint32_t* emem  = (const uint32_t*)(img + T->derived_member);
    const float*    ew    = (const float*)(img + T->derived_weight);
    const float*    erad  = (const float*)(img + T->derived_radius);
    const uint32_t* mp    = T->mixed_point ? (const uint32_t*)(img + T->mixed_point) : NULL;
    uint32_t* po = point_order(img, 0, T, ALL_POINTS(T));
    uint32_t n_mem = 0;
    for (uint32_t r = 0; r < T->derived_run_count; ++r) {
        const uint32_t t = info[4 * r + 2] & 0x7FFFFFFFu;
        for (uint32_t d = start[r]; d < start[r + 1]; ++d) { const uint32_t e = tmpl[4 * t + 2] + d - start[r]; n_mem += eoff[e + 1] - eoff[e]; }
    }
    uint32_t* off = malloc(((size_t)nd + 1) * 4); uint32_t* mem = malloc((size_t)n_mem * 4 + 4);
    float* w = malloc((size_t)n_mem * 4 + 4); float* rad = malloc((size_t)nd * 4 + 4);
    uint32_t k = 0;
    off[0] = 0;
    for (uint32_t r = 0; r < T->derived_run_count; ++r) {
        const uint32_t t = info[4 * r + 2] & 0x7FFFFFFFu;
        const bool loc = (info[4 * r + 2] & 0x80000000u) != 0;
        for (uint32_t d = start[r]; d < start[r + 1]; ++d) {
            const uint32_t e = tmpl[4 * t + 2] + d - start[r];
            for (uint32_t j = eoff[e]; j < eoff[e + 1]; ++j, ++k) {
                mem[k] = po[loc ? mp[info[4 * r + 1]] + emem[j] : ref_point_of(img, 0, T, emem[j])];
                w[k] = ew[j];
            }
            off[d + 1] = k;
            rad[d] = erad[e];
        }
    }
    free(po);
    *off_out = off; *mem_out = mem; *w_out = w; *rad_out = rad;
}
static void derived_expect(const der_ref_t* D, const float* xyz, const float L[3], uint32_t d, double out[3]) {
    const float* r = xyz + 3 * D->member[D->offset[d]];
    for (int k = 0; k < 3; ++k) out[k] = 0;
    for (uint32_t o = D->offset[d]; o < D->offset[d + 1]; ++o) {
        const float* x = xyz + 3 * D->member[o];
        for (int k = 0; k < 3; ++k) {
            double v = x[k] - r[k];
            if (L) v -= L[k] * round(v / L[k]);
            out[k] += D->weight[o] * (r[k] + v);
        }
    }
}

/* The derived points of the lipids' cartoon (viamd's glyphs) on Martini 3
   lipids: their spheres (a head, a split head as one or its parts), the
   tubes; every derived point where its members' weighted sum is: as given,
   with velocities, after a regroup (the small lipids' beads elsewhere among
   the points), from a frame with the cell and from positions with it (whole
   across the box, each lipid about its first head bead) */
UTEST(render, mol_derived_points) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(load_system(&sys, &state, MD_UNITTEST_DATA_DIR "/martini/martini3_lipids.gro"));
    const uint32_t n = (uint32_t)sys.atom.count;
    const size_t nh = sys.lipid.head.count;
    ASSERT_TRUE(md_unitcell_is_orthorhombic(&state.unitcell));
    const float L[3] = { (float)state.unitcell.x, (float)state.unitcell.y, (float)state.unitcell.z };
    uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};

    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, content));
    const uint32_t nd = topo.derived_count;
    der_ref_t D = { nd, NULL, NULL, NULL };
    float* rad = NULL;
    {
        uint32_t* o2; uint32_t* m2; float* w2;
        derived_flat(&plan, &o2, &m2, &w2, &rad);
        D.offset = o2; D.member = m2; D.weight = w2;
        printf("    derived: %u points in %u runs of %u templates (%u entries)\n", nd, plan.layout.derived_run_count, plan.layout.derived_template_count, plan.layout.derived_entry_count);
    }
    md_temp_end(temp);
    uint32_t small_heads = 0, split = 0;
    for (size_t h = 0; h < nh; ++h) {
        const md_atom_idx_t at0 = md_lipid_span_at(md_lipid_head_atoms(&sys.lipid, h), 0);
        int32_t m = -1;
        for (size_t k = 0; k < sys.molecule.count && m < 0; ++k) {
            for (uint32_t j = sys.molecule.offset[k]; j < sys.molecule.offset[k + 1]; ++j) if (md_system_molecule_slot_atom(&sys, j) == at0) m = (int32_t)k;
        }
        if (m >= 0 && sys.molecule.offset[m + 1] - sys.molecule.offset[m] <= MD_RENDER_MOL_SMALL) small_heads++;
    }
    for (uint32_t d = 0; d < nd; ++d) {
        double a[3], b[3];
        derived_expect(&D, &state.xyz[0].x, NULL, d, a);
        derived_expect(&D, &state.xyz[0].x, L, d, b);
        split += fabs(a[0] - b[0]) + fabs(a[1] - b[1]) + fabs(a[2] - b[2]) > 1.0;
    }
    const uint32_t* sc = topo.lipid_sphere_count;
    printf("    %zu lipids, %zu heads (%u of small molecules): %u derived points after %u atoms' points, %u split by the box; spheres %u + %u (or %u parts), tubes' control points %u %u %u\n",
           sys.lipid.count, nh, small_heads, nd, topo.point_count, split, sc[0], sc[1], sc[2], topo.lipid_tube_count[0], topo.lipid_tube_count[1], topo.lipid_tube_count[2]);
    EXPECT_EQ((uint32_t)nh, sc[0] + sc[1]);        /* a sphere per head (every lipid's heads known here) */
    EXPECT_GT(sc[2], sc[1]);                        /* the split heads' parts */
    EXPECT_GT(topo.lipid_tube_count[0], 100u);
    EXPECT_GT(topo.lipid_tube_count[2], 0u);        /* a cholesterol's slab */
    EXPECT_GT(small_heads, 0u);
    EXPECT_GT(split, 0u);
    {   /* a head's sphere: its radius viamd's, standing for its heaviest (a bead: the phosphate's, or its first) */
        uint32_t* sph = (uint32_t*)read_block(&fx, topo.lipid_spheres, ((size_t)sc[0] + sc[1] + sc[2]) * 4);
        int bad = 0;
        for (uint32_t k = 0; k < sc[0] + sc[1] + sc[2]; ++k) {
            const uint32_t d = sph[k] - topo.point_count;
            const uint32_t m = D.offset[d + 1] - D.offset[d] - (D.weight[D.offset[d]] == 0.0f ? 1u : 0u);   /* less a lead of weight 0 */
            float r = 1.6f * cbrtf(4.0f * (float)m);
            r = r < 1.8f ? 1.8f : r > 7.0f ? 7.0f : r;
            bad += d >= nd || fabsf(rad[d] - r) > 1e-5f;
        }
        EXPECT_EQ(0, bad);
        free(sph); free(rad);
    }

    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size_velocity).gpu;
    const uint32_t np = topo.point_count;
    #define CHECK_DERIVED(cellL, tol, label) do { \
        float* perr = NULL; \
        float* pts = read_points(&fx, &topo, dyn, 0, np + nd, &perr); \
        double worst = 0, ptol = 0; \
        for (uint32_t i = 0; i < np + nd; ++i) ptol = fmax(ptol, perr[i]);  /* the members' packing and the point's own */ \
        for (uint32_t d = 0; d < nd; ++d) { \
            double e[3]; derived_expect(&D, &state.xyz[0].x, cellL, d, e); \
            for (int k = 0; k < 3; ++k) worst = fmax(worst, fabs(pts[4 * (np + d) + k] - e[k])); \
        } \
        printf("    %s: the derived points within %.2e A of their sums\n", label, worst); \
        EXPECT_LT(worst, (tol) + 2.0 * ptol); \
        free(pts); free(perr); \
    } while (0)

    /* as given, no cell; with velocities (packed half3) */
    md_gpu_addr_t P = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, (uint64_t)n * 12).gpu;
    ASSERT_TRUE(md_render_mol_upload_state(fx.gfx, P, &state, content));
    uint16_t* vel = malloc((size_t)n * 8);
    float* velf = malloc((size_t)n * 12);
    for (uint32_t i = 0; i < n; ++i) {
        for (int d = 0; d < 3; ++d) { velf[3 * i + d] = (float)((int)((i * 7u + (uint32_t)d * 13u) % 29u) - 14) * 0.25f; vel[4 * i + d] = float_to_half(velf[3 * i + d]); }
        vel[4 * i + 3] = 0;
    }
    md_render_mol_atoms_t atoms = {0};
    atoms.position = P;
    atoms.velocity = f_buf(&fx, vel, (size_t)n * 8);
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, 0, content));
    CHECK_DERIVED(NULL, 1e-4, "as given");
    {
        float* verr = NULL;
        float* pv = read_vels(&fx, &topo, dyn, np, nd, &verr);
        double worst = 0, vtol = 0;
        for (uint32_t d = 0; d < nd; ++d) vtol = fmax(vtol, verr[d]);
        for (uint32_t d = 0; d < nd; ++d) {
            for (int k = 0; k < 3; ++k) {
                double e = 0;
                for (uint32_t o = D.offset[d]; o < D.offset[d + 1]; ++o) e += D.weight[o] * velf[3 * D.member[o] + k];
                worst = fmax(worst, fabs(pv[3 * (size_t)d + k] - e));
            }
        }
        printf("    velocities: the derived points within %.2e of their sums (packing %.1e)\n", worst, vtol);
        EXPECT_LT(worst, 1e-2 + 2.0 * vtol);           /* the members' packing and the derived points' own */
        free(pv); free(verr);
    }
    /* regrouped: the small lipids' beads elsewhere among the points, the derived where they were */
    uint32_t* ord0 = (uint32_t*)point_order_dev(&fx, &topo, ALL_POINTS(&topo));
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, content));
    uint32_t* ord1 = (uint32_t*)point_order_dev(&fx, &topo, ALL_POINTS(&topo));
    EXPECT_NE(0, memcmp(ord0, ord1, (size_t)np * 4));
    CHECK_DERIVED(NULL, 1e-4, "after a regroup");
    free(ord0); free(ord1);

    /* from positions with their cell: whole */
    {
        md_render_mol_atoms_t ac = atoms;
        md_render_mol_frame_cell(ac.cell, &state.unitcell);
        ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &ac, 0, content));
        CHECK_DERIVED(L, 1e-4, "with the positions' cell, whole");
    }
    /* from a frame with the cell: whole */
    {
        float cell[9];
        md_render_mol_frame_cell(cell, &state.unitcell);
        uint16_t* q = malloc((size_t)n * 6);
        md_render_mol_frame_t f;
        md_render_mol_frame_quantize(&f, q, &state.xyz[0].x, 0, n, cell, NULL);
        md_render_mol_frames_t fr;
        ASSERT_TRUE(md_render_mol_frames_init(&fr, &topo, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, md_render_mol_frames_size(&topo, 1)).gpu, 1));
        ASSERT_TRUE(md_render_mol_frame_upload(kernels, fx.gfx, &topo, dyn, &fr, 0, &f, MD_RENDER_MOL_UPDATE_REGROUP));
        md_render_mol_atoms_t af = {0};
        af.frames = &fr;
        af.frame_count = 1;
        af.frame_w[0] = 1.0f;
        ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &af, 0, content));
        const double qtol = 2.0 * fmax(fmax(f.scale[0], f.scale[1]), f.scale[2]);
        CHECK_DERIVED(L, qtol, "from a frame, whole");
        free(q);
    }
    #undef CHECK_DERIVED
    free((void*)D.offset); free((void*)D.member); free((void*)D.weight);
    free(vel); free(velf);
    md_render_mol_destroy(kernels);
    md_system_free(&sys);
    f_close(&fx);
}

/* The bonds that are not covalent dashed, in their kind's style (md_gl's
   BOND DASHES, the default table): the coordinate bonds of a catalyst. Their
   batches' styles by representation and by the caller's table (radius,
   dashes, colour; radius 0 not drawn; a negative length refused); drawn,
   the dashes cover part of what the solid sticks do, never more */
UTEST(render, mol_bonds_dashed_by_kind) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(load_system(&sys, &state, MD_UNITTEST_DATA_DIR "/catalyst.gro"));
    uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};
    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, content));
    md_temp_end(temp);
    const uint32_t ncoord = topo.bond_kind_offset[MD_RENDER_MOL_BOND_KIND(MD_BOND_KIND_COORDINATE) + 1] - topo.bond_kind_offset[MD_RENDER_MOL_BOND_KIND(MD_BOND_KIND_COORDINATE)];
    ASSERT_GT(ncoord, 0u);
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
    md_gpu_addr_t P = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, (uint64_t)sys.atom.count * 12).gpu;
    ASSERT_TRUE(md_render_mol_upload_state(fx.gfx, P, &state, content));
    md_render_mol_atoms_t atoms = {0};
    atoms.position = P;
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, 0, content));

    const float r = 0.2f;
    md_render_mol_rep_t rep = {0};
    rep.key = 5; rep.type = MD_RENDER_MOL_REP_LICORICE; rep.params.licorice.radius = r;
    md_render_batch_t bt[8];
    ASSERT_EQ(3u, md_render_mol_emit(&topo, dyn, &atoms, &rep, bt, 8));     /* covalent, coordinate, atoms */
    const md_render_capsule_style_t* cv = &bt[0].style.capsules;
    const md_render_capsule_style_t* cd = &bt[1].style.capsules;
    EXPECT_EQ((uint64_t)(5 << 8 | (MD_RENDER_MOL_PART_BONDS + MD_RENDER_MOL_BOND_KIND(MD_BOND_KIND_COORDINATE))), bt[1].key);
    EXPECT_EQ(0.0f, cv->dash_length);
    EXPECT_NEAR(0.70f * r, cd->radius, 1e-6f);
    EXPECT_NEAR(2.0f * r, cd->dash_length, 1e-6f);
    EXPECT_NEAR(0.8f * r, cd->gap_length, 1e-6f);
    EXPECT_EQ(0.0f, cd->dash_ends.radius_scale);       /* licorice: its joints, r */
    EXPECT_NEAR(r, cd->dash_ends.radius_add, 1e-6f);
    EXPECT_EQ((int)MD_RENDER_COLOR_POINTS, (int)bt[1].color.mode);   /* the atoms' colours */
    md_render_batch_t dashed = bt[1];
    const uint32_t kc = MD_RENDER_MOL_BOND_KIND(MD_BOND_KIND_COORDINATE), kv = MD_RENDER_MOL_BOND_KIND(MD_BOND_KIND_COVALENT);
    md_render_mol_bond_style_t tab[MD_RENDER_MOL_BOND_KIND_COUNT];
    memcpy(tab, md_render_mol_bond_styles, sizeof(tab));
    tab[kc] = (md_render_mol_bond_style_t){ 1.0f, 0.0f, 0.0f, 0xFF00FF00u };     /* solid, a colour of its own */
    rep.bond_style = tab;
    ASSERT_EQ(3u, md_render_mol_emit(&topo, dyn, &atoms, &rep, bt, 8));
    EXPECT_EQ(0.0f, bt[1].style.capsules.dash_length);
    EXPECT_NEAR(r, bt[1].style.capsules.radius, 1e-6f);
    EXPECT_EQ((int)MD_RENDER_COLOR_UNIFORM, (int)bt[1].color.mode);
    EXPECT_EQ(0xFF00FF00u, bt[1].color.uniform);
    EXPECT_EQ((int)MD_RENDER_COLOR_POINTS, (int)bt[0].color.mode);
    md_render_batch_t solid = bt[1];
    solid.color = bt[0].color;                                                 /* compared below by coverage only */
    tab[kv] = (md_render_mol_bond_style_t){ 1.0f, 2.4f, 0.6f, 0 };             /* md_gl's DASHES_ALL for the covalent */
    ASSERT_EQ(3u, md_render_mol_emit(&topo, dyn, &atoms, &rep, bt, 8));
    EXPECT_NEAR(2.4f * r, bt[0].style.capsules.dash_length, 1e-6f);
    EXPECT_NEAR(0.6f * r, bt[0].style.capsules.gap_length, 1e-6f);
    EXPECT_NEAR(1.0f * r, bt[0].style.capsules.radius, 1e-6f);
    tab[kc].radius = 0.0f;                                                     /* not drawn */
    ASSERT_EQ(2u, md_render_mol_emit(&topo, dyn, &atoms, &rep, bt, 8));
    EXPECT_EQ((uint64_t)(5 << 8 | (MD_RENDER_MOL_PART_BONDS + kv)), bt[0].key);
    EXPECT_EQ((uint64_t)(5 << 8 | MD_RENDER_MOL_PART_ATOMS), bt[1].key);
    tab[kc] = (md_render_mol_bond_style_t){ 0.7f, -1.0f, 0.8f, 0 };
    EXPECT_EQ(0u, md_render_mol_emit(&topo, dyn, &atoms, &rep, bt, 8));      /* refused */
    rep.bond_style = NULL;
    md_render_mol_rep_t bs = {0};
    bs.key = 6; bs.type = MD_RENDER_MOL_REP_BALL_AND_STICK; bs.params.ball_and_stick.ball_scale = 0.3f; bs.params.ball_and_stick.stick_radius = 0.12f;
    ASSERT_EQ(3u, md_render_mol_emit(&topo, dyn, &atoms, &bs, bt, 8));
    EXPECT_NEAR(0.3f, bt[1].style.capsules.dash_ends.radius_scale, 1e-6f);   /* its balls */
    EXPECT_EQ(0.0f, bt[1].style.capsules.dash_ends.radius_add);
    EXPECT_NEAR(2.0f * 0.12f, bt[1].style.capsules.dash_length, 1e-6f);

    /* drawn alone: the dashes within the solid sticks, and less of them */
    float lo[3] = { 1e30f, 1e30f, 1e30f }, hi[3] = { -1e30f, -1e30f, -1e30f };
    for (size_t i = 0; i < sys.atom.count; ++i) for (int k = 0; k < 3; ++k) { lo[k] = fminf(lo[k], (&state.xyz[i].x)[k]); hi[k] = fmaxf(hi[k], (&state.xyz[i].x)[k]); }
    const uint32_t W = 256, H = 256;
    float ext = 0.55f * fmaxf(hi[0] - lo[0], hi[1] - lo[1]) + 1.0f;
    cam_t c = { .ortho = true, .half_h = ext, .aspect = 1.0f, .n = 0.0f, .far_ = 1000.0f };
    md_render_camera_t cam = make_camera(&c);
    cam.view[12] = -0.5f * (lo[0] + hi[0]); cam.view[13] = -0.5f * (lo[1] + hi[1]); cam.view[14] = -(hi[2] + 20.0f);
    uint32_t* ids[2];
    md_render_targets_t tg = md_render_view_targets(fx.view);
    const md_render_batch_t* which[2] = { &solid, &dashed };
    for (int k = 0; k < 2; ++k) {
        md_render_frame_t f = frame_of(W, H, cam, which[k], 1);
        memcpy(f.content, content, sizeof(content));
        f.content[MD_RENDER_CONTENT_GEOMETRY] += (uint64_t)k + 1;
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        ids[k] = malloc(W * H * 8);
        tg = md_render_view_targets(fx.view);       /* of this size */
        ASSERT_TRUE(f_read(&fx, tg.id, ids[k], W * H * 8));
    }
    int ns = 0, nd = 0, outside = 0;
    for (uint32_t i = 0; i < W * H; ++i) {
        ns += ids[0][2 * i + 1] != 0;
        if (ids[1][2 * i + 1] == 0) continue;
        nd++;
        outside += ids[0][2 * i + 1] == 0;      /* (where sticks cross, another may be in front) */
    }
    printf("    %u coordinate bonds: %d pixels solid, %d dashed\n", ncoord, ns, nd);
    EXPECT_EQ(0, outside);
    EXPECT_GT(nd, ns / 5);
    EXPECT_LT(nd, ns * 3 / 4);
    free(ids[0]); free(ids[1]);
    md_render_mol_destroy(kernels);
    md_system_free(&sys);
    f_close(&fx);
}

/* md_gl's chain gaps on 9gfu (residues missing in its chains, as md_mmcif's
   test has it): the cartoon's from CA to CA, the links' from the C to the N;
   emitted by the representations that ask for them; along the cartoon's,
   dashes and gaps, a dash picking as the residue before the break and the
   end nearer the hit */
UTEST(render, mol_chain_gaps) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(md_mmcif_system_init_from_file(&sys, &state, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/9gfu.cif"), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
    uint32_t brk[64], nbrk = 0;
    for (uint32_t i = 0; i + 1 < sys.residue.count && nbrk < 64; ++i) {
        if (md_system_residue_flags(&sys, i) & MD_RESIDUE_FLAG_BREAK_AFTER) brk[nbrk++] = i;
    }
    ASSERT_GE(nbrk, 4u);
    /* each residue's CA */
    const md_protein_backbone_data_t* PB = &sys.protein_backbone;
    int32_t* ca = malloc(sys.residue.count * sizeof(int32_t));
    for (size_t i = 0; i < sys.residue.count; ++i) ca[i] = -1;
    for (size_t g = 0; g < PB->segment.count; ++g) if (PB->segment.res_idx[g] >= 0) ca[PB->segment.res_idx[g]] = PB->segment.atoms[g].ca;

    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    const md_render_mol_topo_t* L = &plan.layout;
    EXPECT_EQ(nbrk, L->gap_count[0]);
    EXPECT_EQ(nbrk, L->gap_count[1]);
    const uint8_t*  img   = plan.data;
    const uint32_t* order = point_order(img, 0, L, ALL_POINTS(L));
    const uint32_t* gp    = (const uint32_t*)(img + L->gap_points);
    const uint32_t* gr    = (const uint32_t*)(img + L->gap_residue);
    int wrong = 0;
    for (uint32_t k = 0; k < nbrk && k < L->gap_count[0] && k < L->gap_count[1]; ++k) {
        const uint32_t i = brk[k];
        md_atom_idx_t la[2];
        ASSERT_TRUE(md_system_chain_break_atoms(la, &sys, i));
        wrong += gr[k] != i || (int32_t)order[gp[2 * k]] != ca[i] || (int32_t)order[gp[2 * k + 1]] != ca[i + 1];
        const uint32_t j = L->gap_count[0] + k;
        wrong += gr[j] != i || (int32_t)order[gp[2 * j]] != la[0] || (int32_t)order[gp[2 * j + 1]] != la[1];
    }
    EXPECT_EQ(0, wrong);

    /* A nucleic acid's from C4' to C4': 8g7u without the sixth nucleotide of
       its RNA (chain E) */
    {
        FILE* fp = fopen(MD_UNITTEST_DATA_DIR "/8g7u.cif", "rb");
        ASSERT_TRUE(fp != NULL);
        fseek(fp, 0, SEEK_END);
        const long fsz = ftell(fp);
        fseek(fp, 0, SEEK_SET);
        char* txt = malloc((size_t)fsz + 1), *cut = malloc((size_t)fsz + 1);
        ASSERT_EQ((size_t)fsz, fread(txt, 1, (size_t)fsz, fp));
        fclose(fp);
        txt[fsz] = 0;
        size_t m = 0, dropped = 0;
        for (char* ln = txt; *ln; ) {
            char* nl = strchr(ln, '\n');
            const size_t ll = nl ? (size_t)(nl - ln) + 1 : strlen(ln);
            char f[10][16] = {{0}};
            if (!strncmp(ln, "ATOM", 4)) sscanf(ln, "%15s %15s %15s %15s %15s %15s %15s %15s %15s", f[0], f[1], f[2], f[3], f[4], f[5], f[6], f[7], f[8]);
            if (!strcmp(f[6], "E") && !strcmp(f[8], "6")) dropped++;
            else { memcpy(cut + m, ln, ll); m += ll; }
            ln += ll;
        }
        cut[m] = 0;
        EXPECT_GT(dropped, 10u);
        md_allocator_i* a2 = md_vm_arena_create(MD_GIGABYTES(1));
        md_system_t ns = { .alloc = a2 };
        md_system_state_t nst = { .alloc = a2 };
        ASSERT_TRUE(md_mmcif_system_init_from_str(&ns, &nst, (md_str_t){ cut, m }, NULL));
        ASSERT_TRUE(md_system_infer(&ns, &nst, NULL));
        int32_t* c4 = malloc((ns.residue.count + 1) * sizeof(int32_t));
        for (size_t i = 0; i < ns.residue.count; ++i) c4[i] = -1;
        const md_nucleic_backbone_data_t* NB = &ns.nucleic_backbone;
        for (size_t g = 0; g < NB->segment.count; ++g) if (NB->segment.res_idx[g] >= 0) c4[NB->segment.res_idx[g]] = NB->segment.atoms[g].c4;
        md_temp_scope_t t2 = md_temp_begin();
        md_render_mol_plan_t np;
        ASSERT_TRUE(md_render_mol_plan(&np, &ns, NULL, t2));
        const md_render_mol_topo_t* NL = &np.layout;
        const uint32_t* no = point_order(np.data, 0, NL, ALL_POINTS(NL));
        const uint32_t* ngp = (const uint32_t*)((const uint8_t*)np.data + NL->gap_points);
        const uint32_t* ngr = (const uint32_t*)((const uint8_t*)np.data + NL->gap_residue);
        int nucleic = 0;
        for (uint32_t k = 0; k < NL->gap_count[0]; ++k) {
            const uint32_t i = ngr[k];
            if (c4[i] < 0 && c4[i + 1] < 0) continue;
            nucleic++;
            EXPECT_EQ(c4[i], (int32_t)no[ngp[2 * k]]);
            EXPECT_EQ(c4[i + 1], (int32_t)no[ngp[2 * k + 1]]);
            md_atom_idx_t la[2];
            EXPECT_TRUE(md_system_chain_break_atoms(la, &ns, i));
            bool link = false;          /* and its link, from the O3' to the P */
            for (uint32_t j = NL->gap_count[0]; j < NL->gap_count[0] + NL->gap_count[1]; ++j) {
                link |= ngr[j] == i && (int32_t)no[ngp[2 * j]] == la[0] && (int32_t)no[ngp[2 * j + 1]] == la[1];
            }
            EXPECT_TRUE(link);
            EXPECT_TRUE(md_str_eq_cstr(md_atom_name(&ns.atom, (size_t)la[0]), "O3'"));
            EXPECT_TRUE(md_str_eq_cstr(md_atom_name(&ns.atom, (size_t)la[1]), "P"));
        }
        printf("    8g7u without a nucleotide: %u gaps of its cartoon, %d of them a nucleic acid's\n", NL->gap_count[0], nucleic);
        EXPECT_EQ(1, nucleic);
        md_temp_end(t2);
        free(c4); free(txt); free(cut);
        md_system_free(&ns);
        md_vm_arena_destroy(a2);
    }

    fix_t fx;
    if (!f_open(&fx)) { md_temp_end(temp); free(ca); md_system_free(&sys); UTEST_SKIP(f_skip_reason()); }
    uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, content));
    md_temp_end(temp);
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
    md_gpu_addr_t P = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, (uint64_t)sys.atom.count * 12).gpu;
    ASSERT_TRUE(md_render_mol_upload_state(fx.gfx, P, &state, content));
    md_render_mol_atoms_t atoms = {0};
    atoms.position = P;
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, 0, content));

    /* who emits them */
    md_render_mol_rep_t rep = {0};
    rep.key = 9; rep.type = MD_RENDER_MOL_REP_CARTOON;
    md_render_batch_t bt[16];
    const uint32_t n0 = md_render_mol_emit(&topo, dyn, &atoms, &rep, bt, 16);
    rep.chain_gaps = true;
    const uint32_t n1 = md_render_mol_emit(&topo, dyn, &atoms, &rep, bt, 16);
    ASSERT_EQ(n0 + 1, n1);
    md_render_batch_t gaps = bt[n1 - 1];
    EXPECT_EQ((uint64_t)(9 << 8 | MD_RENDER_MOL_PART_GAPS), gaps.key);
    EXPECT_EQ(nbrk, gaps.count);
    EXPECT_NEAR(0.14f, gaps.style.capsules.radius, 1e-6f);
    EXPECT_NEAR(0.56f, gaps.style.capsules.dash_length, 1e-6f);
    EXPECT_NEAR(0.56f, gaps.style.capsules.gap_length, 1e-6f);
    EXPECT_EQ(0.0f, gaps.style.capsules.dash_ends.radius_add);
    EXPECT_EQ(0.0f, gaps.color.sharpness);
    md_render_mol_rep_t lic = {0};
    lic.key = 10; lic.type = MD_RENDER_MOL_REP_LICORICE; lic.params.licorice.radius = 0.2f;
    const uint32_t m0 = md_render_mol_emit(&topo, dyn, &atoms, &lic, bt, 16);
    lic.chain_gaps = true;
    ASSERT_EQ(m0 + 1, md_render_mol_emit(&topo, dyn, &atoms, &lic, bt, 16));
    EXPECT_EQ((uint64_t)(10 << 8 | MD_RENDER_MOL_PART_GAPS), bt[m0 - 1].key);       /* before the atoms */
    EXPECT_EQ(topo.gap_points + (md_gpu_addr_t)topo.gap_count[0] * 8u, bt[m0 - 1].index);
    EXPECT_NEAR(0.1f, bt[m0 - 1].style.capsules.radius, 1e-6f);
    EXPECT_NEAR(0.4f, bt[m0 - 1].style.capsules.dash_length, 1e-6f);
    EXPECT_NEAR(0.2f, bt[m0 - 1].style.capsules.dash_ends.radius_add, 1e-6f);   /* from the joints' spheres */
    md_render_mol_rep_t sf = {0};
    sf.key = 11; sf.type = MD_RENDER_MOL_REP_SPACEFILL; sf.params.spacefill.radius_scale = 1.0f; sf.chain_gaps = true;
    EXPECT_EQ(1u, md_render_mol_emit(&topo, dyn, &atoms, &sf, bt, 16));          /* no sticks, no gaps */

    /* The first gap side on, along x: picks along it */
    const float* pa = &state.xyz[ca[brk[0]]].x;
    const float* pb = &state.xyz[ca[brk[0] + 1]].x;
    double x[3] = { pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2] }, len = sqrt(dot3(x, x));
    for (int k = 0; k < 3; ++k) x[k] /= len;
    double z[3] = { 0, 0, 1 };
    if (fabs(x[2]) > 0.9) { z[0] = 1; z[2] = 0; }
    double y[3];
    cross3(z, x, y);
    double ly = sqrt(dot3(y, y));
    for (int k = 0; k < 3; ++k) y[k] /= ly;
    cross3(x, y, z);
    double eye[3];
    for (int k = 0; k < 3; ++k) eye[k] = 0.5 * (pa[k] + pb[k]) + 50.0 * z[k];
    const uint32_t W = 256, H = 64;
    cam_t c = { .ortho = true, .half_h = (float)(0.55 * len / 4.0), .aspect = 4.0f, .n = 0.0f, .far_ = 1000.0f };
    md_render_camera_t cam = make_camera(&c);
    for (int k = 0; k < 3; ++k) {
        cam.view[4 * k + 0] = (float)x[k];
        cam.view[4 * k + 1] = (float)y[k];
        cam.view[4 * k + 2] = (float)z[k];
    }
    cam.view[12] = (float)-dot3(x, eye); cam.view[13] = (float)-dot3(y, eye); cam.view[14] = (float)-dot3(z, eye);
    md_render_frame_t f = frame_of(W, H, cam, &gaps, 1);
    memcpy(f.content, content, sizeof(content));
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    int hits = 0, misses = 0, bad = 0, runs = 0;
    bool was = false;
    for (int s = 3; s <= 97; ++s) {
        const double t = s / 100.0, sx = (t - 0.5) * len;
        const uint32_t px = (uint32_t)((sx / (c.half_h * c.aspect) * 0.5 + 0.5) * W);
        md_render_pick_t pk;
        md_render_mol_hit_t hit;
        bool on = f_pick(&fx, px, H / 2, &pk) && md_render_mol_decode_pick(&pk, &hit) && hit.kind == MD_RENDER_MOL_HIT_CHAIN_GAP && hit.residue == brk[0];
        if (on) {
            hits++;
            if (fabs(t - 0.5) > 0.02) bad += hit.atom != (uint32_t)(t < 0.5 ? ca[brk[0]] : ca[brk[0] + 1]);
            bad += hit.rep_key != 9;
        } else {
            misses++;
        }
        runs += on && !was;
        was = on;
    }
    const double D = 0.56, nd = fmax(2.0, floor((len + D) / (2 * D) + 0.5));
    printf("    %u breaks; the first %.2f A: %d of %d picks on a dash, %d dashes met (%.0f drawn)\n", nbrk, len, hits, hits + misses, runs, nd);
    EXPECT_EQ(0, bad);
    EXPECT_GT(hits, 30);
    EXPECT_GT(misses, 30);
    EXPECT_GE(runs, (int)nd - 1);
    md_render_mol_destroy(kernels);
    free(ca);
    md_system_free(&sys);
    f_close(&fx);
}

/* Oct-7-ynal, built by hand (ideal lengths and angles, no file of it): a
   triple bond, a double, 21 atoms (not a small molecule) */
static const char octynal_pdb[] =
    "HETATM    1 H1   OYN A   1      -1.060   0.000   0.000  1.00  0.00           H\n"
    "HETATM    2 C2   OYN A   1       0.000   0.000   0.000  1.00  0.00           C\n"
    "HETATM    3 C3   OYN A   1       1.200   0.000   0.000  1.00  0.00           C\n"
    "HETATM    4 C4   OYN A   1       2.660   0.000   0.000  1.00  0.00           C\n"
    "HETATM    5 C5   OYN A   1       3.921   0.867   0.000  1.00  0.00           C\n"
    "HETATM    6 C6   OYN A   1       5.182   0.000   0.000  1.00  0.00           C\n"
    "HETATM    7 C7   OYN A   1       6.443   0.867   0.000  1.00  0.00           C\n"
    "HETATM    8 C8   OYN A   1       7.704   0.000   0.000  1.00  0.00           C\n"
    "HETATM    9 C9   OYN A   1       8.948   0.855   0.000  1.00  0.00           C\n"
    "HETATM   10 H10  OYN A   1       2.847  -0.601  -0.890  1.00  0.00           H\n"
    "HETATM   11 H11  OYN A   1       2.847  -0.601   0.890  1.00  0.00           H\n"
    "HETATM   12 H12  OYN A   1       3.921   1.496   0.890  1.00  0.00           H\n"
    "HETATM   13 H13  OYN A   1       3.921   1.496  -0.890  1.00  0.00           H\n"
    "HETATM   14 H14  OYN A   1       5.182  -0.629  -0.890  1.00  0.00           H\n"
    "HETATM   15 H15  OYN A   1       5.182  -0.629   0.890  1.00  0.00           H\n"
    "HETATM   16 H16  OYN A   1       6.443   1.496   0.890  1.00  0.00           H\n"
    "HETATM   17 H17  OYN A   1       6.443   1.496  -0.890  1.00  0.00           H\n"
    "HETATM   18 H18  OYN A   1       7.704  -0.629  -0.890  1.00  0.00           H\n"
    "HETATM   19 H19  OYN A   1       7.704  -0.629   0.890  1.00  0.00           H\n"
    "HETATM   20 O20  OYN A   1      10.040   0.334   0.000  1.00  0.00           O\n"
    "HETATM   21 H21  OYN A   1       8.862   1.952   0.000  1.00  0.00           H\n"
    "CONECT    1    2\n"
    "CONECT    2    1    3\n"
    "CONECT    3    2    4\n"
    "CONECT    4    3    5   10   11\n"
    "CONECT    5    4    6   12   13\n"
    "CONECT    6    5    7   14   15\n"
    "CONECT    7    6    8   16   17\n"
    "CONECT    8    7    9   18   19\n"
    "CONECT    9    8   20   21\n"
    "CONECT   10    4\n"
    "CONECT   11    4\n"
    "CONECT   12    5\n"
    "CONECT   13    5\n"
    "CONECT   14    6\n"
    "CONECT   15    6\n"
    "CONECT   16    7\n"
    "CONECT   17    7\n"
    "CONECT   18    8\n"
    "CONECT   19    8\n"
    "CONECT   20    9\n"
    "CONECT   21    9\n"
    "END\n";

/* The double bond's side as md_render_mol's bond_sides has it, in double */
static void ref_end_lines(const double ax[3], const double p[3], const double* c0, const double* c1, const double u[3], const double v[3], double s[2]) {
    const double* cs[2] = { c0, c1 };
    double acc[2] = { 0, 0 };
    for (int k = 0; k < 2; ++k) {
        if (!cs[k]) continue;
        double c[3] = { cs[k][0] - p[0], cs[k][1] - p[1], cs[k][2] - p[2] }, cc = dot3(c, c);
        if (!(cc > 0 && cc < 16.0)) { cs[k] = NULL; continue; }
        double x = dot3(c, u), y = dot3(c, v);
        acc[0] += (x * x - y * y) / cc; acc[1] += 2 * x * y / cc;
    }
    if (cs[0] && cs[1]) {
        double a[3] = { cs[0][0] - p[0], cs[0][1] - p[1], cs[0][2] - p[2] }, b[3] = { cs[1][0] - p[0], cs[1][1] - p[1], cs[1][2] - p[2] }, m[3];
        cross3(a, b, m);
        double so = fabs(dot3(ax, m)) / sqrt(fmax(dot3(m, m), 1e-20));
        double t = so <= 0.17 ? 0 : so >= 0.5 ? 1 : (so - 0.17) / (0.5 - 0.17);
        t = t * t * (3 - 2 * t);
        acc[0] *= 1 - t; acc[1] *= 1 - t;
    }
    s[0] += acc[0]; s[1] += acc[1];
}

/* md_gl's bond orders on 1LAF: the double bonds of the plan are those of
   order 2, neither aromatic nor delocalized, the sticks of the covalent
   class leave them out; the partners those of every delocalized bond, small
   molecules' (ions) too; the update's sides are the reference's; licorice
   with bond_orders emits the two thinner sticks, picked as the bond */
UTEST(render, mol_bond_orders) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(load_system(&sys, &state, MD_UNITTEST_DATA_DIR "/1LAF.pdb"));
    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    const md_render_mol_topo_t* L = &plan.layout;
    const uint8_t*  img   = plan.data;
    const uint32_t* order = point_order(img, 0, L, ALL_POINTS(L));
    const uint32_t* op    = (const uint32_t*)(img + L->orders.order_atoms);
    const uint32_t* ob    = (const uint32_t*)(img + L->orders.order_id);
    const uint32_t* orf   = (const uint32_t*)(img + L->orders.order_ref);
    const uint32_t  nd = L->orders.order_count[0], nt = L->orders.order_count[1];
    ASSERT_GT(nd, 100u);
    int wrong = 0, both_ends = 0;
    uint8_t* is_ord = calloc(sys.bond.count + 1, 1);
    for (uint32_t k = 0; k < nd + nt; ++k) {
        const uint32_t bi = ob[k], f = md_bond_flags(&sys.bond, (md_bond_idx_t)(bi));
        is_ord[bi] = 1;
        wrong += md_bond_order(f) != (k < nd ? 2 : 3) || (f & (MD_BOND_FLAG_AROMATIC | MD_BOND_FLAG_DELOCALIZED)) || md_bond_kind(f) != MD_BOND_KIND_COVALENT;
        const uint32_t a = op[2 * k], b = op[2 * k + 1];
        wrong += !((a == (uint32_t)md_bond_pair(&sys.bond, (md_bond_idx_t)(bi)).idx[0] && b == (uint32_t)md_bond_pair(&sys.bond, (md_bond_idx_t)(bi)).idx[1]));
        if (k >= nd) continue;
        int ends = 0;
        for (int e = 0; e < 2; ++e) {
            const uint32_t at = e ? b : a, other = e ? a : b;
            bool any = false;
            for (int q = 0; q < 2; ++q) {
                const uint32_t r = orf[4 * k + 2 * e + q];
                if (r == UINT32_MAX) continue;
                any = true;
                const uint32_t ra = r;
                bool bonded = false;
                md_bond_iter_t it = md_bond_iter(&sys.bond, at);
                for (; md_bond_iter_has_next(&it); md_bond_iter_next(&it)) bonded |= (uint32_t)md_bond_iter_atom_index(&it) == ra;
                wrong += !bonded || ra == other;
            }
            ends += any;
        }
        both_ends += ends >= 1;     /* a C=O's O has none */
    }
    /* the sticks of the covalent class leave them out */
    {
        const uint32_t beg = L->bond_kind_offset[MD_RENDER_MOL_BOND_KIND(MD_BOND_KIND_COVALENT)], cnt = L->bond_kind_offset[MD_RENDER_MOL_BOND_KIND(MD_BOND_KIND_COVALENT) + 1] - beg;
        const uint32_t* ids = (const uint32_t*)(img + L->bond_ids);
        const uint32_t* one = (const uint32_t*)(img + L->single_bonds);
        ASSERT_TRUE(L->single_bonds != 0);
        uint32_t zeros = 0;
        for (uint32_t j = 0; j < cnt; ++j) {
            const uint32_t id = ids[beg + j], set = (one[id >> 5] >> (id & 31)) & 1u;
            wrong += (set == 0) != (is_ord[id] != 0);
            zeros += set == 0;
        }
        EXPECT_EQ(nd + nt, zeros);
    }
    printf("    1LAF: %u double, %u triple bonds; %u doubles with a plane by an end\n", nd, nt, both_ends);
    EXPECT_EQ(0, wrong);
    EXPECT_GT(both_ends, (int)nd * 9 / 10);
    /* the aromatic rings' circles: every aromatic ring of static atoms, the fused ones dashed, last */
    uint32_t n_circ = 0, n_dash = 0, n_arom = 0;
    for (size_t rg = 0; rg < md_ring_data_count(&sys.ring); ++rg) n_arom += (md_ring_flags(&sys.ring, rg) & MD_RING_FLAG_AROMATIC) != 0;
    for (uint32_t k = 0; k < MD_RENDER_MOL_RING_SIZES; ++k) {
        const uint32_t* ap = (const uint32_t*)(img + L->orders.aromatic_atoms[k]);
        const uint32_t* ai = (const uint32_t*)(img + L->orders.aromatic_id[k]);
        for (uint32_t j = 0; j < L->orders.aromatic_count[k]; ++j) {
            const md_ring_flags_t rf = md_ring_flags(&sys.ring, ai[j]);
            const bool dashed = j >= L->orders.aromatic_count[k] - L->orders.aromatic_dashed[k];
            wrong += !(rf & MD_RING_FLAG_AROMATIC) || ((rf & MD_RING_FLAG_FUSED_AROMATIC) != 0) != dashed || md_ring_size(&sys.ring, ai[j]) != 3u + k;
            const int32_t* ra = md_ring_atoms(&sys.ring, ai[j]);
            for (uint32_t l = 0; l < 3u + k; ++l) wrong += (int32_t)ap[(3u + k) * j + l] != ra[l];
        }
        n_circ += L->orders.aromatic_count[k];
        n_dash += L->orders.aromatic_dashed[k];
    }
    /* the partners: the delocalized bonds, the aromatic ones no circle covers (none here: every ring has one) */
    uint8_t* in_circle = calloc(sys.bond.count + 1, 1);
    for (uint32_t k = 0; k < MD_RENDER_MOL_RING_SIZES; ++k) {
        const uint32_t* ai = (const uint32_t*)(img + L->orders.aromatic_id[k]);
        for (uint32_t j = 0; j < L->orders.aromatic_count[k]; ++j) {
            const int32_t* ra = md_ring_atoms(&sys.ring, ai[j]);
            for (uint32_t l = 0; l < 3u + k; ++l) {
                md_bond_iter_t it = md_bond_iter(&sys.bond, (size_t)ra[l]);
                for (; md_bond_iter_has_next(&it); md_bond_iter_next(&it)) if (md_bond_iter_atom_index(&it) == ra[(l + 1) % (3u + k)]) in_circle[md_bond_iter_bond_index(&it)] = 1;
            }
        }
    }
    uint32_t n_deloc = 0, n_small = 0;
    int32_t* mol_of = molecule_of_atoms(&sys);
    for (size_t i = 0; i < sys.bond.count; ++i) {
        const uint32_t f = md_bond_flags(&sys.bond, (md_bond_idx_t)(i));
        if (!(md_bond_kind(f) == MD_BOND_KIND_COVALENT && (((f & MD_BOND_FLAG_DELOCALIZED) && !(f & MD_BOND_FLAG_AROMATIC)) || ((f & MD_BOND_FLAG_AROMATIC) && !in_circle[i])))) continue;
        const int32_t m = mol_of[md_bond_pair(&sys.bond, (md_bond_idx_t)(i)).idx[0]];      /* a small molecule's (an ion) has one too */
        const bool small = m >= 0 && sys.molecule.offset[m + 1] - sys.molecule.offset[m] <= MD_RENDER_MOL_SMALL;
        n_small += small;
        n_deloc++;
    }
    free(mol_of);
    const uint32_t* pbnd = (const uint32_t*)(img + L->orders.partner_id);
    const uint32_t* ppts = (const uint32_t*)(img + L->orders.partner_atoms);
    for (uint32_t k = 0; k < L->orders.partner_count; ++k) {
        const uint32_t f = md_bond_flags(&sys.bond, (md_bond_idx_t)(pbnd[k]));
        wrong += !(((f & MD_BOND_FLAG_DELOCALIZED) && !(f & MD_BOND_FLAG_AROMATIC)) || ((f & MD_BOND_FLAG_AROMATIC) && !in_circle[pbnd[k]]));
        wrong += ppts[2 * k] != (uint32_t)md_bond_pair(&sys.bond, (md_bond_idx_t)(pbnd[k])).idx[0] || ppts[2 * k + 1] != (uint32_t)md_bond_pair(&sys.bond, (md_bond_idx_t)(pbnd[k])).idx[1];
    }
    printf("    %u aromatic rings, %u circles (%u dashed); %u partners of %u bonds that want one (%u in small molecules)\n", n_arom, n_circ, n_dash, L->orders.partner_count, n_deloc, n_small);
    EXPECT_EQ(n_deloc, L->orders.partner_count);
    free(in_circle);
    EXPECT_EQ(0, wrong);
    EXPECT_EQ(n_arom, n_circ);
    EXPECT_GT(n_dash, 0u);
    EXPECT_LT(n_dash, n_circ);

    fix_t fx;
    if (!f_open(&fx)) { md_temp_end(temp); free(is_ord); md_system_free(&sys); UTEST_SKIP(f_skip_reason()); }
    uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, content));
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
    md_gpu_addr_t P = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, (uint64_t)sys.atom.count * 12).gpu;
    ASSERT_TRUE(md_render_mol_upload_state(fx.gfx, P, &state, content));
    md_render_mol_atoms_t atoms = {0};
    atoms.position = P;
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, 0, content));

    /* the sides against the reference */
    uint8_t* blk = read_block(&fx, dyn, topo.dynamic_size);
    ASSERT_TRUE(blk != NULL);
    md_render_batch_t bt[16];
    md_render_mol_rep_t rep = {0};
    rep.key = 7; rep.type = MD_RENDER_MOL_REP_LICORICE; rep.params.licorice.radius = 0.2f; rep.bond_orders = true;
    const uint32_t nb = md_render_mol_emit(&topo, dyn, &atoms, &rep, bt, 16);
    rep.bond_orders = false;
    const uint32_t nb0 = md_render_mol_emit(&topo, dyn, &atoms, &rep, NULL, 0);
    rep.bond_orders = true;
    uint32_t n_cb = 0;            /* batches of circles: per size, solid and dashed */
    for (uint32_t k = 0; k < MD_RENDER_MOL_RING_SIZES; ++k) n_cb += (topo.orders.aromatic_count[k] > topo.orders.aromatic_dashed[k]) + (topo.orders.aromatic_dashed[k] > 0);
    ASSERT_EQ(nb0 + 3u + n_cb, nb);   /* the covalent sticks, its doubles' two, the circles, the partners */
    const md_render_batch_t* bpt = &bt[3 + n_cb];
    EXPECT_EQ((uint64_t)(7 << 8 | MD_RENDER_MOL_PART_PARTNER), bpt->key);
    EXPECT_EQ(topo.orders.partner_count, bpt->count);
    EXPECT_NEAR(0.066f, bpt->style.capsules.radius, 1e-6f);
    EXPECT_NEAR(0.38f / 0.066f, bpt->style.capsules.offset, 1e-4f);
    EXPECT_NEAR(0.08f, bpt->style.capsules.trim, 1e-6f);
    EXPECT_NEAR(0.15f, bpt->style.capsules.dash_length, 1e-6f);
    EXPECT_NEAR(0.15f, bpt->style.capsules.gap_length, 1e-6f);
    const md_render_batch_t* c6 = NULL;
    for (uint32_t i = 3; i < 3 + n_cb; ++i) {
        const md_render_polygon_style_t* ps = &bt[i].style.polygons;
        EXPECT_EQ(MD_RENDER_POLYGONS, bt[i].kind);
        EXPECT_NEAR(0.066f, ps->radius, 1e-6f);
        EXPECT_NEAR(0.38f, ps->inset, 1e-6f);
        const uint32_t part = (uint32_t)(bt[i].key & 0xFF) - MD_RENDER_MOL_PART_AROMATIC;
        EXPECT_EQ(3u + part / 2u, ps->corners);
        EXPECT_EQ(part % 2u ? 2u : 0u, ps->dashes);      /* two over each bond: 1.39 bonds leave room */
        if (ps->corners == 6 && !ps->dashes) c6 = &bt[i];
    }
    ASSERT_TRUE(c6 != NULL);
    const md_render_batch_t* d0 = &bt[1];
    const md_render_batch_t* d1 = &bt[2];
    EXPECT_EQ(topo.single_bonds, bt[0].id_visible[0].data);
    EXPECT_EQ((uint64_t)(7 << 8 | MD_RENDER_MOL_PART_DOUBLE), d0->key);
    EXPECT_EQ((uint64_t)(7 << 8 | (MD_RENDER_MOL_PART_DOUBLE + 1)), d1->key);
    EXPECT_NEAR(0.084f, d0->style.capsules.radius, 1e-6f);
    EXPECT_NEAR(0.58f / 0.42f, d0->style.capsules.offset, 1e-5f);
    EXPECT_NEAR(-0.58f / 0.42f, d1->style.capsules.offset, 1e-5f);
    EXPECT_EQ(d0->style.capsules.side, d1->style.capsules.side);
    EXPECT_EQ(nd, d0->count);
    const float* side = (const float*)(blk + (d0->style.capsules.side - dyn));
    /* the atoms where the copy has them (packed: within its error of the state's), what the sides are of */
    float* at_xyz = malloc((size_t)sys.atom.count * 12);
    {
        uint32_t* po = (uint32_t*)point_order_dev(&fx, &topo, topo.point_count);
        float* pp = read_points(&fx, &topo, dyn, 0, topo.point_count, NULL);
        for (size_t i = 0; i < sys.atom.count; ++i) memcpy(at_xyz + 3 * i, &state.xyz[i].x, 12);
        for (uint32_t p = 0; p < topo.point_count; ++p) memcpy(at_xyz + 3 * (size_t)po[p], pp + 4 * (size_t)p, 12);
        free(po); free(pp);
    }
    double worst = 0;
    int strong = 0, first_strong = -1;
    for (uint32_t k = 0; k < nd; ++k) {
        double pa[3], pb[3], c[4][3];
        const float* xa = at_xyz + 3 * (size_t)op[2 * k];
        const float* xb = at_xyz + 3 * (size_t)op[2 * k + 1];
        for (int i = 0; i < 3; ++i) { pa[i] = xa[i]; pb[i] = xb[i]; }
        for (int q = 0; q < 4; ++q) {
            const uint32_t r = orf[4 * k + q];
            if (r != UINT32_MAX) for (int i = 0; i < 3; ++i) c[q][i] = at_xyz[3 * (size_t)r + i];
        }
        double ax[3] = { pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2] }, l = sqrt(dot3(ax, ax));
        for (int i = 0; i < 3; ++i) ax[i] /= l;
        /* the kernel's basis is its own: compare the sides as lines of a weight */
        double u[3], v[3], hlp[3] = { 1, 0, 0 };
        if (fabs(ax[0]) >= 0.9) { hlp[0] = 0; hlp[1] = 1; }
        cross3(ax, hlp, u);
        double lu = sqrt(dot3(u, u));
        for (int i = 0; i < 3; ++i) u[i] /= lu;
        cross3(ax, u, v);
        double sv[2] = { 0, 0 };
        ref_end_lines(ax, pa, orf[4 * k] != UINT32_MAX ? c[0] : NULL, orf[4 * k + 1] != UINT32_MAX ? c[1] : NULL, u, v, sv);
        ref_end_lines(ax, pb, orf[4 * k + 2] != UINT32_MAX ? c[2] : NULL, orf[4 * k + 3] != UINT32_MAX ? c[3] : NULL, u, v, sv);
        const double w = sqrt(sv[0] * sv[0] + sv[1] * sv[1]), ang = 0.5 * atan2(sv[1], sv[0]);
        double ref[3];
        for (int i = 0; i < 3; ++i) ref[i] = (cos(ang) * u[i] + sin(ang) * v[i]) * w;
        const float* g = side + 4 * k;
        const double gl = sqrt((double)g[0] * g[0] + (double)g[1] * g[1] + (double)g[2] * g[2]);
        const double dt = fabs(g[0] * ref[0] + g[1] * ref[1] + g[2] * ref[2]);   /* lines: either sign */
        worst = fmax(worst, fabs(gl - w) + (w > 1e-3 ? fabs(dt / (gl * w) - 1.0) : 0.0));
        if (w > 1.0 && first_strong < 0) first_strong = (int)k;
        strong += w > 1.0;
    }
    printf("    sides: %d strong (> 1); the worst off the reference %.2e\n", strong, worst);
    EXPECT_LT(worst, 1e-4);
    EXPECT_GT(strong, (int)nd / 2);
    free(blk);

    /* The first strong one side on, the two sticks above and below: each
       picks as the bond, from its own batch */
    ASSERT_GE(first_strong, 0);
    {
        const uint32_t k = (uint32_t)first_strong;
        const float* gs = side + 0;     /* (read again below) */
        (void)gs;
        uint8_t* blk2 = read_block(&fx, dyn, topo.dynamic_size);
        const float* g = (const float*)(blk2 + (d0->style.capsules.side - dyn)) + 4 * k;
        const float* xa = &state.xyz[op[2 * k]].x;
        const float* xb = &state.xyz[op[2 * k + 1]].x;
        double x[3] = { xb[0] - xa[0], xb[1] - xa[1], xb[2] - xa[2] }, len = sqrt(dot3(x, x));
        for (int i = 0; i < 3; ++i) x[i] /= len;
        double y[3] = { g[0], g[1], g[2] }, ly = sqrt(dot3(y, y));
        for (int i = 0; i < 3; ++i) y[i] /= ly;
        double z[3];
        cross3(x, y, z);
        double eye[3];
        for (int i = 0; i < 3; ++i) eye[i] = 0.5 * (xa[i] + xb[i]) + 30.0 * z[i];
        const uint32_t W = 128, H = 128;
        cam_t c = { .ortho = true, .half_h = 1.0f, .aspect = 1.0f, .n = 0.0f, .far_ = 100.0f };
        md_render_camera_t cam = make_camera(&c);
        for (int i = 0; i < 3; ++i) { cam.view[4 * i + 0] = (float)x[i]; cam.view[4 * i + 1] = (float)y[i]; cam.view[4 * i + 2] = (float)z[i]; }
        cam.view[12] = (float)-dot3(x, eye); cam.view[13] = (float)-dot3(y, eye); cam.view[14] = (float)-dot3(z, eye);
        md_render_frame_t f = frame_of(W, H, cam, bt + 1, 2);
        memcpy(f.content, content, sizeof(content));
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        const double o = 0.58 * 0.2;    /* the sticks' axes off the bond's */
        for (int m = 0; m < 2; ++m) {
            const double sy = m == 0 ? o : -o;
            const uint32_t py = (uint32_t)((0.5 - sy / c.half_h * 0.5) * H);
            md_render_pick_t pk;
            md_render_mol_hit_t hit;
            ASSERT_TRUE(f_pick(&fx, W / 2, py, &pk));
            ASSERT_TRUE(md_render_mol_decode_pick(&pk, &hit));
            EXPECT_EQ(MD_RENDER_MOL_HIT_BOND, hit.kind);
            EXPECT_EQ(ob[k], hit.bond);
            EXPECT_EQ((uint64_t)(7 << 8 | (MD_RENDER_MOL_PART_DOUBLE + m)), pk.key);
        }
        free(blk2);
    }

    /* The partners' sides and miters against md_gl's plane_side and inset_factor; then a
       carboxylate face on, the partner of one of its bonds picked along its centre line */
    {
        uint8_t* blk3 = read_block(&fx, dyn, topo.dynamic_size);
        const float*    ps   = (const float*)(blk3 + (bpt->style.capsules.side - dyn));
        const uint32_t* pref = (const uint32_t*)(img + L->orders.partner_ref);
        const uint32_t* ppt  = (const uint32_t*)(img + L->orders.partner_atoms);
        const uint32_t* pbd  = (const uint32_t*)(img + L->orders.partner_id);
        double pworst = 0;
        int carbox = -1;
        for (uint32_t k = 0; k < topo.orders.partner_count; ++k) {
            double pa[3], pb[3], ca[3] = { 0, 0, 0 }, cb[3] = { 0, 0, 0 };
            for (int i = 0; i < 3; ++i) { pa[i] = at_xyz[3 * (size_t)ppt[2 * k] + i]; pb[i] = at_xyz[3 * (size_t)ppt[2 * k + 1] + i]; }
            const bool ha = pref[2 * k] != UINT32_MAX, hb = pref[2 * k + 1] != UINT32_MAX;
            if (ha) for (int i = 0; i < 3; ++i) ca[i] = at_xyz[3 * (size_t)pref[2 * k] + i] - pa[i];
            if (hb) for (int i = 0; i < 3; ++i) cb[i] = at_xyz[3 * (size_t)pref[2 * k + 1] + i] - pb[i];
            double ax[3] = { pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2] }, l = sqrt(dot3(ax, ax));
            for (int i = 0; i < 3; ++i) ax[i] /= l;
            double nv[3] = { 0, 0, 0 }, c2 = 0, sd[3] = { 0, 0, 0 };
            if (ha) { cross3(ax, ca, nv); c2 = dot3(ca, ca); }
            if (hb) { double nb[3]; cross3(ax, cb, nb); const double sg = dot3(nv, nb) < 0 ? -1 : 1; for (int i = 0; i < 3; ++i) nv[i] += sg * nb[i]; c2 = fmax(c2, dot3(cb, cb)); }
            if (c2 > 0 && dot3(nv, nv) > 0.01 * c2) {
                cross3(nv, ax, sd);
                const double sl = sqrt(dot3(sd, sd));
                for (int i = 0; i < 3; ++i) sd[i] /= sl;
                if ((ha && dot3(sd, ca) < 0) || (!ha && hb && dot3(sd, cb) < 0)) for (int i = 0; i < 3; ++i) sd[i] = -sd[i];
            }
            double mt[2];
            for (int e = 0; e < 2; ++e) {
                const double* c = e ? cb : ca;
                if (!(e ? hb : ha)) { mt[e] = 0.57735; continue; }
                double cs = (e ? -1 : 1) * dot3(ax, c) / sqrt(dot3(c, c));
                cs = fmin(fmax(cs, -0.999), 0.999);
                mt[e] = sqrt((1 + cs) / (1 - cs));
            }
            const float* g = ps + 4 * k;
            uint32_t w;
            memcpy(&w, &g[3], 4);
            const double gm[2] = { half_to_float(w & 0xFFFFu), half_to_float(w >> 16) };
            for (int i = 0; i < 3; ++i) pworst = fmax(pworst, fabs(g[i] - sd[i]));
            for (int e = 0; e < 2; ++e) pworst = fmax(pworst, fabs(gm[e] - mt[e]) / fmax(mt[e], 1.0) * 0.1);   /* halves: 1e-3 relative */
            /* a carboxylate's (an O-C-O centre with two delocalized bonds) with a side */
            if (carbox < 0 && dot3(sd, sd) > 0.5 && ha != hb && md_atom_atomic_number(&sys.atom, ppt[2 * k + (ha ? 0 : 1)]) == 6) carbox = (int)k;
        }
        printf("    partners: the worst off the reference %.2e\n", pworst);
        EXPECT_LT(pworst, 2e-4);
        free(at_xyz); at_xyz = NULL;
        ASSERT_GE(carbox, 0);
        const uint32_t k = (uint32_t)carbox;
        const float* g = ps + 4 * k;
        double pa[3], pb[3];
        for (int i = 0; i < 3; ++i) { pa[i] = (&state.xyz[ppt[2 * k]].x)[i]; pb[i] = (&state.xyz[ppt[2 * k + 1]].x)[i]; }
        double x[3] = { pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2] }, len = sqrt(dot3(x, x));
        for (int i = 0; i < 3; ++i) x[i] /= len;
        double y[3] = { g[0], g[1], g[2] }, z[3];
        cross3(x, y, z);
        uint32_t w;
        memcpy(&w, &g[3], 4);
        const double d = 0.38, ia = d * half_to_float(w & 0xFFFFu) + 0.08 * len, ib = d * half_to_float(w >> 16) + 0.08 * len;
        double eye[3];
        for (int i = 0; i < 3; ++i) eye[i] = 0.5 * (pa[i] + pb[i]) + 30.0 * z[i];
        const uint32_t W = 160, H = 160;
        cam_t c = { .ortho = true, .half_h = 1.6f, .aspect = 1.0f, .n = 0.0f, .far_ = 100.0f };
        md_render_camera_t cam = make_camera(&c);
        for (int i = 0; i < 3; ++i) { cam.view[4 * i + 0] = (float)x[i]; cam.view[4 * i + 1] = (float)y[i]; cam.view[4 * i + 2] = (float)z[i]; }
        cam.view[12] = (float)-dot3(x, eye); cam.view[13] = (float)-dot3(y, eye); cam.view[14] = (float)-dot3(z, eye);
        md_render_frame_t f = frame_of(W, H, cam, bt, nb);
        memcpy(f.content, content, sizeof(content));
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        if (getenv("MD_RENDER_DUMP")) {
            uint32_t* col = malloc(W * H * 4);
            if (f_read(&fx, md_render_view_targets(fx.view).color, col, W * H * 4)) {
                FILE* fp = fopen(getenv("MD_RENDER_DUMP"), "wb");
                if (fp) {
                    fprintf(fp, "P6\n%u %u\n255\n", W, H);
                    for (uint32_t i = 0; i < W * H; ++i) { uint8_t px3[3] = { (uint8_t)col[i], (uint8_t)(col[i] >> 8), (uint8_t)(col[i] >> 16) }; fwrite(px3, 1, 3, fp); }
                    fclose(fp);
                }
            }
            free(col);
        }
        /* along its centre line: from -len/2 + ia to len/2 - ib in x, d up in y */
        int on = 0, other = 0;
        for (int sI = 0; sI <= 20; ++sI) {
            const double sx = -0.5 * len + ia + (len - ia - ib) * sI / 20.0;
            const uint32_t px = (uint32_t)((sx / c.half_h * 0.5 + 0.5) * W);
            const uint32_t py = (uint32_t)((0.5 - d / c.half_h * 0.5) * H);
            md_render_pick_t pk;
            md_render_mol_hit_t hit;
            if (!f_pick(&fx, px, py, &pk) || !md_render_mol_decode_pick(&pk, &hit)) continue;
            if ((pk.key & 0xFF) == MD_RENDER_MOL_PART_PARTNER) { on += hit.kind == MD_RENDER_MOL_HIT_BOND && hit.bond == pbd[k]; other += hit.bond != pbd[k]; }
        }
        printf("    a carboxylate's partner: %d of 21 picks along it on its dashes\n", on);
        EXPECT_GT(on, 5);
        EXPECT_EQ(0, other);
        free(blk3);
    }

    /* The first solid 6-ring's circle face on: picks as the ring, the corner nearest the hit */
    {
        const uint32_t* ap = (const uint32_t*)(img + L->orders.aromatic_atoms[3]);
        const uint32_t* ai = (const uint32_t*)(img + L->orders.aromatic_id[3]);
        double q[6][3];
        for (int l = 0; l < 6; ++l) for (int i = 0; i < 3; ++i) q[l][i] = (&state.xyz[ap[l]].x)[i];
        circ_ref_t cr;
        ASSERT_TRUE(circ_ref_build(&cr, (const double (*)[3])q, 6, 0.38, 0.066, 0));
        double x[3], y[3], z[3];
        for (int i = 0; i < 3; ++i) { x[i] = cr.t[i]; y[i] = cr.b[i]; z[i] = cr.n[i]; }
        double eye[3];
        for (int i = 0; i < 3; ++i) eye[i] = cr.c[i] + 30.0 * z[i];
        const uint32_t W = 128, H = 128;
        cam_t c = { .ortho = true, .half_h = 1.5f, .aspect = 1.0f, .n = 0.0f, .far_ = 100.0f };
        md_render_camera_t cam = make_camera(&c);
        for (int i = 0; i < 3; ++i) { cam.view[4 * i + 0] = (float)x[i]; cam.view[4 * i + 1] = (float)y[i]; cam.view[4 * i + 2] = (float)z[i]; }
        cam.view[12] = (float)-dot3(x, eye); cam.view[13] = (float)-dot3(y, eye); cam.view[14] = (float)-dot3(z, eye);
        md_render_frame_t f = frame_of(W, H, cam, c6, 1);
        memcpy(f.content, content, sizeof(content));
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        const double a = 0.2 * cr.ang[1];           /* nearer the first corner */
        const uint32_t px = (uint32_t)((cr.R * cos(a) / c.half_h * 0.5 + 0.5) * W);
        const uint32_t py = (uint32_t)((0.5 - cr.R * sin(a) / c.half_h * 0.5) * H);
        md_render_pick_t pk;
        md_render_mol_hit_t hit;
        ASSERT_TRUE(f_pick(&fx, px, py, &pk));
        ASSERT_TRUE(md_render_mol_decode_pick(&pk, &hit));
        EXPECT_EQ(MD_RENDER_MOL_HIT_RING, hit.kind);
        EXPECT_EQ(ai[0], hit.ring);
        EXPECT_EQ(ap[0], hit.atom);
    }

    /* A triple bond: three sticks facing the view, the middle one on the
       bond's axis, the others either side; picked as the bond */
    {
        md_allocator_i* a2 = md_vm_arena_create(MD_GIGABYTES(1));
        md_system_t ys = { .alloc = a2 };
        md_system_state_t yst = { .alloc = a2 };
        ASSERT_TRUE(md_pdb_system_init_from_str(&ys, &yst, (md_str_t){ octynal_pdb, sizeof(octynal_pdb) - 1 }, NULL));
        ASSERT_TRUE(md_system_infer(&ys, &yst, NULL));
        md_temp_scope_t t2 = md_temp_begin();
        md_render_mol_plan_t yp;
        ASSERT_TRUE(md_render_mol_plan(&yp, &ys, NULL, t2));
        EXPECT_EQ(1u, yp.layout.orders.order_count[0]);
        ASSERT_EQ(1u, yp.layout.orders.order_count[1]);
        md_render_mol_topo_t yt;
        ASSERT_TRUE(md_render_mol_write(fx.gfx, &yt, &yp, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, yp.size).gpu, content));
        const uint32_t* yo  = point_order(yp.data, 0, &yp.layout, ALL_POINTS(&yp.layout));
        const uint32_t* yop = (const uint32_t*)((const uint8_t*)yp.data + yp.layout.orders.order_atoms);
        const uint32_t* yob = (const uint32_t*)((const uint8_t*)yp.data + yp.layout.orders.order_id);
        const uint32_t  ta = yop[2], tb = yop[3], tbond = yob[1];
        (void)yo;
        EXPECT_EQ(3, md_bond_order(md_bond_flags(&ys.bond, tbond)));
        md_gpu_addr_t ydyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, yt.dynamic_size).gpu;
        md_gpu_addr_t YP = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, (uint64_t)ys.atom.count * 12).gpu;
        ASSERT_TRUE(md_render_mol_upload_state(fx.gfx, YP, &yst, content));
        md_render_mol_atoms_t yat = {0};
        yat.position = YP;
        ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &yt, ydyn, &yat, 0, content));
        md_render_mol_rep_t yr = {0};
        yr.key = 8; yr.type = MD_RENDER_MOL_REP_LICORICE; yr.params.licorice.radius = 0.2f; yr.bond_orders = true;
        md_render_batch_t yb[16];
        const uint32_t ny = md_render_mol_emit(&yt, ydyn, &yat, &yr, yb, 16);
        ASSERT_EQ(7u, ny);          /* covalent, the double's two, the triple's three, atoms: no ring */
        for (int m = 0; m < 3; ++m) {
            const md_render_batch_t* tq = &yb[3 + m];
            EXPECT_EQ((uint64_t)(8 << 8 | (MD_RENDER_MOL_PART_TRIPLE + m)), tq->key);
            EXPECT_NEAR(0.056f, tq->style.capsules.radius, 1e-6f);
            EXPECT_NEAR((m == 0 ? 1.0f : m == 1 ? 0.0f : -1.0f) * 0.72f / 0.28f, tq->style.capsules.offset, 1e-5f);
            EXPECT_EQ((md_gpu_addr_t)0, tq->style.capsules.side);
        }
        /* along x on the screen, orthographic: the sticks off by 0.144 down (+) and up (-) */
        const float* xa = &yst.xyz[ta].x;
        const float* xb = &yst.xyz[tb].x;
        double x[3] = { xb[0] - xa[0], xb[1] - xa[1], xb[2] - xa[2] }, len = sqrt(dot3(x, x));
        for (int i = 0; i < 3; ++i) x[i] /= len;
        double y[3] = { 0, 1, 0 }, z[3];
        if (fabs(x[1]) > 0.9) { y[0] = 1; y[1] = 0; }
        cross3(x, y, z);
        double lz = sqrt(dot3(z, z));
        for (int i = 0; i < 3; ++i) z[i] /= lz;
        cross3(z, x, y);
        double eye[3];
        for (int i = 0; i < 3; ++i) eye[i] = 0.5 * (xa[i] + xb[i]) + 30.0 * z[i];
        const uint32_t W = 128, H = 128;
        cam_t c = { .ortho = true, .half_h = 0.6f, .aspect = 1.0f, .n = 0.0f, .far_ = 100.0f };
        md_render_camera_t cam = make_camera(&c);
        for (int i = 0; i < 3; ++i) { cam.view[4 * i + 0] = (float)x[i]; cam.view[4 * i + 1] = (float)y[i]; cam.view[4 * i + 2] = (float)z[i]; }
        cam.view[12] = (float)-dot3(x, eye); cam.view[13] = (float)-dot3(y, eye); cam.view[14] = (float)-dot3(z, eye);
        md_render_frame_t f = frame_of(W, H, cam, yb + 3, 3);
        memcpy(f.content, content, sizeof(content));
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        const double o = 0.72 * 0.2;
        for (int m = 0; m < 3; ++m) {
            const double sy = m == 0 ? -o : m == 1 ? 0.0 : o;       /* +offset: cross(axis, view) = -y */
            const uint32_t py = (uint32_t)((0.5 - sy / c.half_h * 0.5) * H);
            md_render_pick_t pk;
            md_render_mol_hit_t hit;
            ASSERT_TRUE(f_pick(&fx, W / 2, py, &pk));
            ASSERT_TRUE(md_render_mol_decode_pick(&pk, &hit));
            EXPECT_EQ(MD_RENDER_MOL_HIT_BOND, hit.kind);
            EXPECT_EQ(tbond, hit.bond);
            EXPECT_EQ((uint64_t)(8 << 8 | (MD_RENDER_MOL_PART_TRIPLE + m)), pk.key);
        }
        md_temp_end(t2);
        md_system_free(&ys);
        md_vm_arena_destroy(a2);
    }
    md_temp_end(temp);
    md_render_mol_destroy(kernels);
    free(is_ord);
    md_system_free(&sys);
    f_close(&fx);
}

/* The cartoon of coarse grained systems (viamd's glyphs): a Martini 3 RNA
   duplex, its bases the rings of ideal ones where their beads are (a ring
   of six per nucleotide, one of five more per purine), planar with bonds
   about as long as a base's; a Martini 3 membrane, its lipids' spheres (one
   per head, or a split head's parts) and tubes, a cholesterol's slab with
   its axes the update's; a head picked as a lipid, its atom the one its
   point stands for */
UTEST(render, mol_cartoon_coarse_grained) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};
    {
        md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
        md_system_t sys = { .alloc = alloc };
        md_system_state_t state = { .alloc = alloc };
        ASSERT_TRUE(load_system(&sys, &state, MD_UNITTEST_DATA_DIR "/martini/martini3_rna.gro"));
        uint32_t nuc = 0, purines = 0;
        const md_nucleic_backbone_data_t* NB = &sys.nucleic_backbone;
        for (size_t g = 0; g < NB->segment.count; ++g) {
            md_str_t nm = md_system_residue_name(&sys, (size_t)NB->segment.res_idx[g]);
            while (nm.len > 1 && (nm.ptr[nm.len - 1] == '3' || nm.ptr[nm.len - 1] == '5')) nm.len--;
            const char c = nm.ptr[nm.len - 1];
            nuc++;
            purines += c == 'A' || c == 'G';
        }
        md_temp_scope_t temp = md_temp_begin();
        md_render_mol_plan_t plan;
        ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
        const md_render_mol_topo_t* T = &plan.layout;
        printf("    RNA: %u nucleotides (%u purines): band %u, rings of six %u and of five %u, sticks %u; %u derived points\n",
               nuc, purines, T->nucleic_count, T->ring_count[3], T->ring_count[2], T->stick_count, T->derived_count);
        EXPECT_EQ(nuc, T->nucleic_count);
        EXPECT_EQ(nuc, T->ring_count[3]);
        EXPECT_EQ(purines, T->ring_count[2]);
        EXPECT_EQ(nuc, T->stick_count);
        EXPECT_EQ(6u * nuc + 3u * purines, T->derived_count);
        md_render_mol_topo_t topo;
        ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, content));
        uint32_t* r6 = malloc((size_t)T->ring_count[3] * 24 + 4);
        memcpy(r6, (const uint8_t*)plan.data + T->ring_points[3], (size_t)T->ring_count[3] * 24);
        const uint32_t n6 = T->ring_count[3];
        md_temp_end(temp);
        md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
        md_gpu_addr_t P = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, (uint64_t)sys.atom.count * 12).gpu;
        ASSERT_TRUE(md_render_mol_upload_state(fx.gfx, P, &state, content));
        md_render_mol_atoms_t atoms = {0};
        atoms.position = P;
        md_render_mol_frame_cell(atoms.cell, &state.unitcell);
        ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, 0, content));
        float* pts = read_points(&fx, &topo, dyn, 0, topo.point_count + topo.derived_count, NULL);
        double lmin = 1e9, lmax = 0, worst_plane = 0;
        for (uint32_t r = 0; r < n6; ++r) {
            double q[6][3];
            for (int k = 0; k < 6; ++k) for (int i = 0; i < 3; ++i) q[k][i] = pts[4 * r6[6 * r + k] + i];
            circ_ref_t cr;
            circ_ref_build(&cr, (const double (*)[3])q, 6, 0.0, 0.0, 0);
            for (int k = 0; k < 6; ++k) {
                double e[3] = { q[(k + 1) % 6][0] - q[k][0], q[(k + 1) % 6][1] - q[k][1], q[(k + 1) % 6][2] - q[k][2] }, l = sqrt(dot3(e, e));
                lmin = fmin(lmin, l); lmax = fmax(lmax, l);
                double dc[3] = { q[k][0] - cr.c[0], q[k][1] - cr.c[1], q[k][2] - cr.c[2] };
                worst_plane = fmax(worst_plane, fabs(dot3(dc, cr.n)));
            }
        }
        printf("    the rings of six: bonds %.2f .. %.2f A, off their planes %.3f A at most\n", lmin, lmax, worst_plane);
        EXPECT_GT(lmin, 1.0);
        EXPECT_LT(lmax, 1.8);
        EXPECT_LT(worst_plane, 0.25);
        free(pts); free(r6);
        md_system_free(&sys);
        md_vm_arena_destroy(alloc);
    }
    {
        md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
        md_system_t sys = { .alloc = alloc };
        md_system_state_t state = { .alloc = alloc };
        ASSERT_TRUE(load_system(&sys, &state, MD_UNITTEST_DATA_DIR "/martini/martini3_membrane.gro"));
        md_temp_scope_t temp = md_temp_begin();
        md_render_mol_plan_t plan;
        ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
        md_render_mol_topo_t topo;
        ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, content));
        const uint32_t nsl = topo.lipid_tube_count[2];
        ASSERT_GT(nsl, 0u);
        uint32_t* slab_pts  = malloc((size_t)nsl * 4);
        uint32_t* slab_side = malloc((size_t)nsl * 4);
        memcpy(slab_pts, (const uint8_t*)plan.data + plan.layout.lipid_tubes + ((size_t)topo.lipid_tube_count[0] + topo.lipid_tube_count[1]) * 4, (size_t)nsl * 4);
        memcpy(slab_side, (const uint8_t*)plan.data + plan.layout.lipid_slab_side, (size_t)nsl * 4);
        md_temp_end(temp);
        md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
        md_gpu_addr_t P = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, (uint64_t)sys.atom.count * 12).gpu;
        ASSERT_TRUE(md_render_mol_upload_state(fx.gfx, P, &state, content));
        md_render_mol_atoms_t atoms = {0};
        atoms.position = P;
        md_render_mol_frame_cell(atoms.cell, &state.unitcell);
        ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, 0, content));
        md_render_mol_rep_t rep = {0};
        rep.key = 12; rep.type = MD_RENDER_MOL_REP_CARTOON;
        md_render_batch_t bt[16];
        const uint32_t nb = md_render_mol_emit(&topo, dyn, &atoms, &rep, bt, 16);
        ASSERT_EQ(4u, nb);          /* the spheres: always, a split head as one; the tubes: chains, slabs */
        EXPECT_EQ((uint64_t)(12 << 8 | MD_RENDER_MOL_PART_LIPID_SPHERES), bt[0].key);
        EXPECT_EQ(topo.lipid_sphere_count[1], bt[1].count);
        EXPECT_EQ(0u, (uint32_t)bt[1].points.radius_table);
        EXPECT_NEAR(1.1f, bt[2].style.splines.radius, 1e-6f);
        EXPECT_EQ((uint64_t)(12 << 8 | (MD_RENDER_MOL_PART_LIPID_TUBES + 2)), bt[3].key);
        EXPECT_EQ(topo.lipid_slab_profile, bt[3].style.splines.profile);
        rep.params.cartoon.split_heads = true;
        rep.params.cartoon.lipid_scale = 0.5f;
        md_render_batch_t bs[16];
        ASSERT_EQ(4u, md_render_mol_emit(&topo, dyn, &atoms, &rep, bs, 16));
        EXPECT_EQ(topo.lipid_sphere_count[2], bs[1].count);
        EXPECT_NEAR(0.5f, bs[1].style.spheres.radius_scale, 1e-6f);
        EXPECT_NEAR(0.55f, bs[2].style.splines.radius, 1e-6f);
        EXPECT_NEAR(0.5f, bs[3].style.splines.scale, 1e-6f);
        /* the slabs' axes: from each control point to its side */
        float* pts = read_points(&fx, &topo, dyn, 0, topo.point_count + topo.derived_count, NULL);
        float* ax  = (float*)read_block(&fx, bt[3].style.splines.axis, (size_t)nsl * 16);
        double worst = 0;
        for (uint32_t j = 0; j < nsl; ++j) {
            const uint32_t p = slab_pts[j] & ~(uint32_t)(MD_RENDER_SPLINE_FIRST | MD_RENDER_SPLINE_LAST);
            for (int i = 0; i < 3; ++i) worst = fmax(worst, fabs(ax[4 * j + i] - (slab_side[j] != UINT32_MAX ? pts[4 * slab_side[j] + i] - pts[4 * p + i] : 0.0f)));
        }
        printf("    membrane: %zu lipids; spheres %u + %u (or %u parts), control points %u + %u; the slabs' axes within %.2e\n", sys.lipid.count,
               topo.lipid_sphere_count[0], topo.lipid_sphere_count[1], topo.lipid_sphere_count[2], topo.lipid_tube_count[0], nsl, worst);
        EXPECT_LT(worst, 1e-4);         /* the same decoded points (a fused multiply-add apart) */
        /* a head's sphere, the first, face on: a LIPID hit, its point's atom */
        uint32_t* sph = (uint32_t*)read_block(&fx, topo.lipid_spheres, 4);
        uint32_t* ord = (uint32_t*)point_order_dev(&fx, &topo, ALL_POINTS(&topo));
        const float* c = pts + 4 * sph[0];
        const uint32_t W = 96, H = 96;
        cam_t cm = { .ortho = true, .half_h = 8.0f, .aspect = 1.0f, .n = 0.0f, .far_ = 1000.0f };
        md_render_camera_t cam = make_camera(&cm);
        cam.view[12] = -c[0]; cam.view[13] = -c[1]; cam.view[14] = -(c[2] + 200.0f);
        md_render_frame_t f = frame_of(W, H, cam, bt, 1);
        memcpy(f.content, content, sizeof(content));
        ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
        md_render_pick_t pk;
        md_render_mol_hit_t hit;
        ASSERT_TRUE(f_pick(&fx, W / 2, H / 2, &pk));
        ASSERT_TRUE(md_render_mol_decode_pick(&pk, &hit));
        EXPECT_EQ(MD_RENDER_MOL_HIT_LIPID, hit.kind);
        EXPECT_EQ(ord[sph[0]], hit.atom);
        free(pts); free(ax); free(sph); free(ord); free(slab_pts); free(slab_side);
        md_system_free(&sys);
        md_vm_arena_destroy(alloc);
    }
    md_render_mol_destroy(kernels);
    f_close(&fx);
}

/* RIBBONS (md_gl's): the backbone's splines as a flat stadium, oriented as
   the cartoon; its gaps as thick as the ribbon; drawn and picked as the
   backbone */
UTEST(render, mol_ribbons) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(md_mmcif_system_init_from_file(&sys, &state, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/9gfu.cif"), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &state, NULL));
    uint64_t content[MD_RENDER_CONTENT_COUNT] = {0};
    md_temp_scope_t temp = md_temp_begin();
    md_render_mol_plan_t plan;
    ASSERT_TRUE(md_render_mol_plan(&plan, &sys, NULL, temp));
    md_render_mol_topo_t topo;
    ASSERT_TRUE(md_render_mol_write(fx.gfx, &topo, &plan, md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, plan.size).gpu, content));
    md_temp_end(temp);
    md_render_mol_ctx_t kernels = md_render_mol_create(fx.dev, NULL);
    ASSERT_TRUE(kernels != NULL);
    md_gpu_addr_t dyn = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
    md_gpu_addr_t P = md_gpu_malloc(fx.gfx, MD_GPU_MEM_DEVICE, (uint64_t)sys.atom.count * 12).gpu;
    ASSERT_TRUE(md_render_mol_upload_state(fx.gfx, P, &state, content));
    md_render_mol_atoms_t atoms = {0};
    atoms.position = P;
    ASSERT_TRUE(md_render_mol_update(kernels, fx.gfx, &topo, dyn, &atoms, 0, content));
    md_render_mol_rep_t rep = {0};
    rep.key = 13; rep.type = MD_RENDER_MOL_REP_RIBBONS; rep.chain_gaps = true;
    md_render_batch_t bt[4];
    ASSERT_EQ(2u, md_render_mol_emit(&topo, dyn, &atoms, &rep, bt, 4));
    EXPECT_EQ((uint64_t)(13 << 8 | MD_RENDER_MOL_PART_BACKBONE), bt[0].key);
    EXPECT_EQ(MD_RENDER_SPLINES, bt[0].kind);
    EXPECT_EQ(topo.backbone_count, bt[0].count);
    EXPECT_NEAR(0.1f, bt[0].style.splines.radius, 1e-6f);
    EXPECT_NEAR(0.9f, bt[0].style.splines.flat, 1e-6f);
    EXPECT_EQ((md_gpu_addr_t)0, bt[0].style.splines.profile);
    EXPECT_NEAR(0.14f, bt[1].style.capsules.radius, 1e-6f);
    rep.params.ribbons.half_width = 1.5f; rep.params.ribbons.half_thickness = 0.25f;
    ASSERT_EQ(2u, md_render_mol_emit(&topo, dyn, &atoms, &rep, bt, 4));
    EXPECT_NEAR(1.25f, bt[0].style.splines.flat, 1e-6f);
    EXPECT_NEAR(0.35f, bt[1].style.capsules.radius, 1e-6f);
    /* drawn, orthographic over all of it: a pick on a covered pixel is the backbone */
    float lo[3] = { 1e30f, 1e30f, 1e30f }, hi[3] = { -1e30f, -1e30f, -1e30f };
    for (size_t i = 0; i < sys.atom.count; ++i) for (int k = 0; k < 3; ++k) { lo[k] = fminf(lo[k], (&state.xyz[i].x)[k]); hi[k] = fmaxf(hi[k], (&state.xyz[i].x)[k]); }
    const uint32_t W = 160, H = 160;
    cam_t c = { .ortho = true, .half_h = 0.55f * fmaxf(hi[0] - lo[0], hi[1] - lo[1]), .aspect = 1.0f, .n = 0.0f, .far_ = 1000.0f };
    md_render_camera_t cam = make_camera(&c);
    cam.view[12] = -0.5f * (lo[0] + hi[0]); cam.view[13] = -0.5f * (lo[1] + hi[1]); cam.view[14] = -(hi[2] + 20.0f);
    md_render_frame_t f = frame_of(W, H, cam, bt, 1);
    memcpy(f.content, content, sizeof(content));
    ASSERT_TRUE(md_render_view_draw(fx.gfx, fx.view, &f, NULL));
    uint32_t* id = malloc(W * H * 8);
    ASSERT_TRUE(f_read(&fx, md_render_view_targets(fx.view).id, id, W * H * 8));
    uint32_t covered = 0, first = UINT32_MAX;
    for (uint32_t i = 0; i < W * H; ++i) if (id[2 * i + 1]) { covered++; if (first == UINT32_MAX) first = i; }
    printf("    9gfu ribbons: %u pixels of %u covered\n", covered, W * H);
    EXPECT_GT(covered, W * H / 20);
    ASSERT_NE(UINT32_MAX, first);
    md_render_pick_t pk;
    md_render_mol_hit_t hit;
    ASSERT_TRUE(f_pick(&fx, first % W, first / W, &pk));
    ASSERT_TRUE(md_render_mol_decode_pick(&pk, &hit));
    EXPECT_EQ(MD_RENDER_MOL_HIT_BACKBONE, hit.kind);
    EXPECT_LT(hit.segment, (uint32_t)sys.protein_backbone.segment.count);
    free(id);
    md_render_mol_destroy(kernels);
    md_system_free(&sys);
    f_close(&fx);
}

/* ---- One submission against each pass synced -----------------------------------
   A frame recorded in one go must draw what the same frame draws with the
   stream synced after each of its passes. On the HD 530 (Vulkan 1.3.215) it
   did not: synced pass by pass the rasters drew, in one go they left the
   targets empty, until md_gpu's implicit barrier named its stages and
   accesses (md_vk_stream_full_masks). Each variant draws on a view of its own (its first frame,
   as the tests' frames are); the lines it prints say where an ordering is
   missing: a flush (a submission boundary, no wait) or a sync after one pass
   alone that repairs the frame names the boundary. */

typedef struct order_probe_t {
    md_gpu_stream_t s;
    int             mode;           /* 0 nothing, 1 sync, 2 flush (submit, no wait) */
    const char*     at;             /* NULL: after every pass, else after this one */
    const char*     seen[32];
    int             n;
} order_probe_t;

static void order_hook(void* user, const char* pass) {
    order_probe_t* p = user;
    if (p->n < 32) p->seen[p->n++] = pass;
    if (p->at && strcmp(p->at, pass) != 0) return;
    if (p->mode == 1) md_gpu_stream_sync(p->s);
    else if (p->mode == 2) md_gpu_stream_flush(p->s);
}

typedef struct order_result_t { int ids, depth, color; uint32_t hw; bool ok; } order_result_t;

static order_result_t order_draw(fix_t* fx, const md_render_frame_t* f, order_probe_t* p) {
    order_result_t o = {0};
    const uint32_t W = f->width, H = f->height;
    md_render_view_t v = md_render_view_create(fx->r, "ordering view");
    if (!v) return o;
    p->s = fx->gfx;
    p->n = 0;
    md_render_debug_pass_hook(order_hook, p);
    md_render_status_t st;
    o.ok = md_render_view_draw(fx->gfx, v, f, &st);
    md_render_debug_pass_hook(NULL, NULL);
    md_render_targets_t t = md_render_view_targets(v);
    uint32_t* id  = malloc(W * H * 8);
    float*    dp  = malloc(W * H * 4);
    uint32_t* col = malloc(W * H * 4);
    if (o.ok && f_read(fx, t.id, id, W * H * 8) && f_read(fx, t.depth, dp, W * H * 4) && f_read(fx, t.color, col, W * H * 4)) {
        for (uint32_t i = 0; i < W * H; ++i) {
            o.ids   += (id[2 * i + 1] >> 20) != 0;
            o.depth += dp[i] > 0.0f;
            o.color += col[i] != 0;
        }
    } else {
        o.ok = false;
    }
    md_render_stats_t rs;
    if (md_render_view_stats(v, &rs)) o.hw = rs.hardware[0] + rs.hardware[1];
    free(id); free(dp); free(col);
    md_render_view_destroy(fx->gfx, v);
    md_gpu_stream_sync(fx->gfx);
    return o;
}

static void order_print(const char* what, order_result_t r) {
    printf("    %-34s ids %5d px, depth %5d px, colour %5d px, hardware %u%s\n", what, r.ids, r.depth, r.color, r.hw, r.ok ? "" : " (draw or readback failed)");
}

UTEST(render, one_submission_draws_what_synced_passes_draw) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 96, H = 64;
    cam_t c = { .tan_half = 0.4f, .aspect = (float)W / H, .n = 0.1f };
    md_render_camera_t cam = make_camera(&c);
    const float pos[9]    = { 0, 0, -10,  2.2f, 0.8f, -12,  -1.5f, -0.9f, -8 };
    const float radius[3] = { 1.5f, 2.0f, 0.7f };
    md_render_batch_t b = {0};
    b.key = 7;
    b.kind = MD_RENDER_SPHERES;
    b.count = 3;
    b.points.count = 3;
    b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.points.radius = f_buf(&fx, radius, sizeof(radius));
    b.style.spheres.radius_scale = 1.0f;
    b.color.mode = MD_RENDER_COLOR_UNIFORM;
    b.color.uniform = 0xFF00FF00u;
    md_gpu_stream_sync(fx.gfx);
    md_render_frame_t f = frame_of(W, H, cam, &b, 1);

    order_probe_t p = {0};
    p.mode = 1;
    const order_result_t synced = order_draw(&fx, &f, &p);
    order_print("each pass synced:", synced);
    const char* passes[32];
    const int   npass = p.n;
    for (int i = 0; i < npass; ++i) passes[i] = p.seen[i];

    p.mode = 0;
    const order_result_t one = order_draw(&fx, &f, &p);
    order_print("one submission:", one);

    if (one.ids != synced.ids || one.depth != synced.depth || one.color != synced.color) {
        p.mode = 2;
        order_print("each pass flushed (no wait):", order_draw(&fx, &f, &p));
        for (int i = 0; i < npass; ++i) {
            char what[64];
            p.at = passes[i];
            p.mode = 1;
            snprintf(what, sizeof(what), "synced after '%s' alone:", passes[i]);
            order_print(what, order_draw(&fx, &f, &p));
            p.mode = 2;
            snprintf(what, sizeof(what), "flushed after '%s' alone:", passes[i]);
            order_print(what, order_draw(&fx, &f, &p));
        }
        p.at = NULL;
    }
    EXPECT_TRUE(synced.ok && one.ok);
    EXPECT_GT(synced.ids, (int)(W * H / 10));
    EXPECT_EQ(synced.ids, one.ids);
    EXPECT_EQ(synced.depth, one.depth);
    EXPECT_EQ(synced.color, one.color);
    md_gpu_free(fx.gfx, b.points.position);
    md_gpu_free(fx.gfx, b.points.radius);
    f_close(&fx);
}

#endif

/* Residency (resident_px, md_render_view_residents): a sheet of instances (grouped: no copies, over 128) tilted away
   from the eye, its near side larger on screen. The view chooses of those seen at least resident_px across the largest
   whose elements fit its budget: at most the budget's, and of the near side; none with no budget. A frame or two late
   (asynchronous), the raster it was chosen in told. */
UTEST(render, residency) {
    fix_t fx;
    if (!f_open(&fx)) UTEST_SKIP(f_skip_reason());
    const uint32_t W = 320, H = 240;
    enum { NX = 32, NY = 32, NI = NX * NY };
    cam_t c = { .tan_half = 0.6f, .aspect = (float)W / H, .n = 0.1f };
    float pos[4][3] = { { 0, 0, 0 }, { 0.3f, 0, 0 }, { 0, 0.3f, 0 }, { 0.3f, 0.3f, 0 } };
    uint32_t col[4] = { 0xFF0000FFu, 0xFFFF0000u, 0xFFFF0000u, 0xFF0000FFu };
    md_render_batch_t b = {0};
    b.key = 7; b.kind = MD_RENDER_SPHERES; b.count = 4; b.points.count = 4;
    b.points.position = f_buf(&fx, pos, sizeof(pos));
    b.points.color.data = f_buf(&fx, col, sizeof(col));
    b.style.spheres.radius_add = 0.3f;
    b.color.mode = MD_RENDER_COLOR_POINTS;
    float* xf = malloc(sizeof(float) * 16 * NI);
    for (int y = 0, i = 0; y < NY; ++y) for (int x = 0; x < NX; ++x, ++i) {
        float* m = xf + 16 * i;
        memset(m, 0, 64);
        m[0] = m[5] = m[10] = m[15] = 1.0f;
        m[12] = (x - NX / 2) * 0.7f; m[13] = (y - NY / 2) * 0.7f;
        m[14] = -12.0f - 0.8f * (float)x;           /* x = 0 nearest */
    }
    b.transform = xf;
    b.transform_count = NI;
    b.resident_px = 2.0f;
    md_render_frame_t f = frame_of(W, H, make_camera(&c), &b, 1);
    f.jitter = MD_RENDER_JITTER_GIVEN;
    md_render_stats_t st;
    md_render_resident_t* res = malloc(sizeof(md_render_resident_t) * MD_RENDER_RESIDENT_CAP);
    for (int pass = 0; pass < 4; ++pass) {
        /* a hundred instances' elements; none; a hundred instances' costs of their own (resident_cost 25: atoms, say);
           a hundred's, the first half of the instances never candidates (resident_first: drawn as themselves) */
        const uint64_t budget = pass == 0 ? 100u * 4u : pass == 1 ? 0u : pass == 2 ? 100u * 25u : 100u * 4u;
        b.resident_cost = pass == 2 ? 25u : 0u;
        b.resident_first = pass == 3 ? NI / 2u : 0u;
        md_render_view_set_resident_budget(fx.view, budget);
        uint32_t n = 0, raster = 0, got = 0;
        for (int k = 0; k < 4; ++k) {
            jitter_k(&f, k);
            f.time = 10 * pass + k;
            ASSERT_TRUE(raster_stats(&fx, fx.view, &f, &st));
            if (md_render_view_residents(fx.view, res, MD_RENDER_RESIDENT_CAP, &n, &raster)) ++got;
        }
        EXPECT_GE(got, 1u);
        EXPECT_GT(raster, 0u);
        int near = 0, wrong = 0;
        for (uint32_t j = 0; j < n; ++j) {
            if (res[j].key != 7u || res[j].instance >= NI || res[j].instance < b.resident_first) { ++wrong; continue; }
            near += (int)(res[j].instance % NX) < NX / 2;
        }
        printf("    budget %llu: %u chosen (%d of the near half), raster %u\n", (unsigned long long)budget, n, near, raster);
        EXPECT_EQ(0, wrong);
        if (pass != 1) {
            EXPECT_LE(n, 100u);
            if (pass == 3) { EXPECT_GE(n, 30u); continue; }
            EXPECT_GE(n, 30u);                      /* (the histogram's bins a sixth of an octave: the cut under it) */
            EXPECT_EQ((int)n, near);
        } else {
            EXPECT_EQ(0u, n);
        }
    }
    free(res); free(xf);
    f_close(&fx);
}

