#include "utest.h"

#include <md_label.h>
#include <core/md_common.h>
#include <core/md_vec_math.h>

#include <math.h>
#include <string.h>

#define W 640
#define H 480

static bool near2(md_float2_t a, md_float2_t b) { return fabsf(a.x - b.x) < 2.0e-3f && fabsf(a.y - b.y) < 2.0e-3f; }

// At z = 20, looking along -z
static md_label_view_t view_at(bool ortho, float jitter_x, float jitter_y) {
    md_label_view_t v = {.view = md_float4x4_ident(), .width = W, .height = H};
    v.view.elem[3][2] = -20.0f;
    const float n = 1.0f, f = 100.0f, s = 2.0f, a = (float)W / H;
    v.proj.elem[1][1] = ortho ? 0.1f : s;
    v.proj.elem[0][0] = v.proj.elem[1][1] / a;
    v.proj.elem[2][2] = ortho ? -2.0f / (f - n) : -(f + n) / (f - n);
    v.proj.elem[3][2] = ortho ? -(f + n) / (f - n) : -2.0f * f * n / (f - n);
    v.proj.elem[2][3] = ortho ? 0.0f : -1.0f;
    v.proj.elem[3][3] = ortho ? 1.0f : 0.0f;
    // As fractions of the image, by which it moves
    v.proj.elem[ortho ? 3 : 2][0] = (ortho ? 2.0f : -2.0f) * jitter_x;
    v.proj.elem[ortho ? 3 : 2][1] = (ortho ? 2.0f : -2.0f) * jitter_y;
    return v;
}

// The depth of the G-buffer that far from the eye
static float depth_at(bool ortho, float distance) {
    const float n = 1.0f, f = 100.0f;
    return ortho ? (f - distance) / (f - n) : (n / distance) * (f - distance) / (f - n);
}

UTEST(label, font) {
    const md_label_font_t* f = md_label_font();
    ASSERT_TRUE(f->glyph_count > 100);
    for (size_t i = 0; i < f->glyph_count; ++i) {
        const md_label_glyph_t* g = &f->glyphs[i];
        if (i > 1) ASSERT_LT(g[-1].code, g->code);      // For the search
        if (i > 0) ASSERT_TRUE(md_label_glyph(g->code) == g);
        ASSERT_GT(g->advance, 0.0f);
        ASSERT_GE(g->x, 0);
        ASSERT_GE(g->y, 0);
        ASSERT_LE(g->x + g->width, f->width);
        ASSERT_LE(g->y + g->height, f->height);
        if (g->width == 0) continue;
        // Something inside, and the ends of the range all around it: a halo is not cut off
        int most = 0, edge = 0;
        for (int y = 0; y < g->height; ++y) {
            for (int x = 0; x < g->width; ++x) {
                const int t = f->texels[(g->y + y) * f->width + g->x + x];
                most = MD_MAX(most, t);
                if (x == 0 || y == 0 || x == g->width - 1 || y == g->height - 1) edge = MD_MAX(edge, t);
            }
        }
        EXPECT_GT(most, 128);
        EXPECT_EQ(1, edge);
    }
    // The digits are as wide as each other, for numbers that change
    for (uint32_t c = '1'; c <= '9'; ++c) EXPECT_EQ(md_label_glyph('0')->advance, md_label_glyph(c)->advance);
    EXPECT_TRUE(md_label_glyph(0x4E2D) == &f->glyphs[0]);
    EXPECT_TRUE(md_label_glyph(UINT32_MAX) == &f->glyphs[0]);
    EXPECT_TRUE(md_label_glyph(0) == &f->glyphs[0]);
}

UTEST(label, text_size) {
    const md_label_font_t* f = md_label_font();
    const float line = f->ascent + f->descent;
    const float c = md_label_glyph('C')->advance, one = md_label_glyph('1')->advance, a = md_label_glyph(0xC5)->advance;
    EXPECT_TRUE(near2(md_label_size(MD_STR_LIT("C1"), 10.0f), (md_float2_t){10 * (c + one), 10 * line}));
    EXPECT_TRUE(near2(md_label_size(MD_STR_LIT("C1"), 20.0f), (md_float2_t){20 * (c + one), 20 * line}));
    EXPECT_TRUE(near2(md_label_size(MD_STR_LIT("\xC3\x85"), 10.0f), (md_float2_t){10 * a, 10 * line}));      // One character of two bytes
    EXPECT_TRUE(near2(md_label_size(MD_STR_LIT("C\r\nC1\n1"), 10.0f), (md_float2_t){10 * (c + one), 30 * line}));
    EXPECT_TRUE(near2(md_label_size((md_str_t){0}, 10.0f), (md_float2_t){0, 0}));
    EXPECT_TRUE(near2(md_label_size(MD_STR_LIT("\n"), 10.0f), (md_float2_t){0, 20 * line}));
    // Not UTF-8, or cut off within a character: a box for each byte, and nothing past the end is read
    const float box = f->glyphs[0].advance;
    EXPECT_TRUE(near2(md_label_size(MD_STR_LIT("\xFF" "C"), 10.0f), (md_float2_t){10 * (box + c), 10 * line}));
    EXPECT_TRUE(near2(md_label_size((md_str_t){"\xE2\x88\x92", 2}, 10.0f), (md_float2_t){20 * box, 10 * line}));
}

UTEST(label, boxes) {
    const md_str_t text = MD_STR_LIT("C12");
    for (int ortho = 0; ortho < 2; ++ortho) {
        const md_label_view_t view = view_at(ortho, 0, 0);
        const md_label_style_t right = {.size = 20, .padding = 3, .align = {1, 1}}, left = {.size = 20, .align = {-1, -1}};
        const md_label_t labels[] = {
            {.xyz = {0, 0, 0},   .text = text},
            {.xyz = {2, 1, 0},   .text = text, .style = &right, .offset = {5, -7}},
            {.xyz = {0, 0, 0},   .text = text, .style = &left},
            {.xyz = {0, 0, 30},  .text = text},             // Behind the eye
            {.xyz = {0, 0, 19.5f}, .text = text},           // Nearer than the near plane
            {.xyz = {0, 0, -90}, .text = text},             // Farther than the far plane
            {.xyz = {500, 0, 0}, .text = text},             // Beside the image
        };
        md_label_box_t b[7];
        md_label_boxes(b, labels, 7, &view);
        const md_float2_t s14 = md_label_size(text, 14), s20 = md_label_size(text, 20);
        EXPECT_TRUE(b[0].shown && b[1].shown && b[2].shown);
        EXPECT_TRUE(near2(b[0].point, (md_float2_t){W / 2, H / 2}));
        EXPECT_TRUE(near2(b[0].min, (md_float2_t){W / 2 - s14.x / 2, H / 2 - s14.y / 2}));
        EXPECT_TRUE(near2(b[0].max, (md_float2_t){W / 2 + s14.x / 2, H / 2 + s14.y / 2}));
        EXPECT_NEAR(20.0f, b[0].distance, 1e-4f);
        // Of the height of the view, 1 is a twentieth in both
        const md_float2_t p = {W / 2 + 2 * H / 20.0f, H / 2 + H / 20.0f};
        EXPECT_TRUE(near2(b[1].point, p));
        EXPECT_TRUE(near2(b[1].min, (md_float2_t){p.x + 5, p.y - 7}));
        EXPECT_TRUE(near2(b[1].max, (md_float2_t){p.x + 5 + s20.x + 6, p.y - 7 + s20.y + 6}));
        EXPECT_TRUE(near2(b[2].max, (md_float2_t){W / 2, H / 2}));
        for (int i = 3; i < 7; ++i) EXPECT_FALSE(b[i].shown);
        EXPECT_GT(b[6].point.x, (float)W);                  // But known where

        // Twice the pixels: all of it is twice as large
        md_label_view_t twice = view;
        twice.width *= 2; twice.height *= 2; twice.pixel_scale = 2;
        md_label_box_t c[7];
        md_label_boxes(c, labels, 7, &twice);
        for (int i = 0; i < 3; ++i) {
            EXPECT_TRUE(near2(c[i].min, md_float2_mul1(b[i].min, 2)));
            EXPECT_TRUE(near2(c[i].max, md_float2_mul1(b[i].max, 2)));
        }

        // The jitter of the scene is not that of its labels, but where the depth is looked up has it
        const md_label_view_t moved = view_at(ortho, 0.01f, -0.02f);
        md_label_boxes(c, labels, 7, &moved);
        for (int i = 0; i < 3; ++i) EXPECT_TRUE(near2(c[i].point, b[i].point));
        const md_float3_t q = md_label_probe(&labels[1], &moved);
        EXPECT_NEAR(p.x / W + 0.01f, q.x, 1e-5f);
        EXPECT_NEAR(p.y / H - 0.02f, q.y, 1e-5f);
    }
}

// What the caller does with the boxes: moves labels off each other
UTEST(label, boxes_set_apart) {
    const md_label_view_t view = view_at(false, 0, 0);
    md_label_t labels[2] = {{.xyz = {0, 0, 0}, .text = MD_STR_LIT("N7")}, {.xyz = {0.1f, 0.05f, 0}, .text = MD_STR_LIT("C12")}};
    md_label_box_t b[2];
    md_label_boxes(b, labels, 2, &view);
    const float over = b[0].max.y - b[1].min.y;
    ASSERT_GT(over, 0.0f);
    labels[1].offset.y = over;
    md_label_boxes(b, labels, 2, &view);
    EXPECT_NEAR(b[0].max.y, b[1].min.y, 1e-3f);
}

UTEST(label, probe) {
    const md_label_style_t on_top = {.on_top = true};
    for (int ortho = 0; ortho < 2; ++ortho) {
        const md_label_view_t view = view_at(ortho, 0, 0);
        md_label_t l = {.xyz = {0, 0, 0}, .radius = 1.5f, .text = MD_STR_LIT("O")};
        const md_float3_t p = md_label_probe(&l, &view);
        // The front of the atom is not in front of its label, what is a little nearer is
        EXPECT_LE(depth_at(ortho, 18.5f), p.z);
        EXPECT_GT(depth_at(ortho, 18.4f), p.z);
        l.radius = 30;                                      // The eye is within
        EXPECT_GE(md_label_probe(&l, &view).z, 1.0f);
        l.radius = 0;
        l.style = &on_top;
        EXPECT_GT(md_label_probe(&l, &view).z, 1.0f);
    }
}

UTEST(label, visibility) {
    enum { DW = 32, DH = 24 };
    float depth[DW * DH] = {0};
    const md_float3_t mid = {0.5f, 0.5f, 0.3f};
    EXPECT_EQ(1.0f, md_label_visibility(mid, depth, DW, DH));
    for (int i = 0; i < DW * DH; ++i) depth[i] = 0.3f;      // At it is not in front of it
    EXPECT_EQ(1.0f, md_label_visibility(mid, depth, DW, DH));
    for (int i = 0; i < DW * DH; ++i) depth[i] = 0.31f;
    EXPECT_EQ(0.0f, md_label_visibility(mid, depth, DW, DH));
    // Outside of the image nothing is known to be in front
    EXPECT_EQ(1.0f, md_label_visibility((md_float3_t){1.2f, 0.5f, 0.3f}, depth, DW, DH));
    EXPECT_EQ(0.0f, md_label_visibility((md_float3_t){1.01f, 0.5f, 0.3f}, depth, DW, DH));
    // Of a point next to the plane of the eye, which is anywhere
    EXPECT_EQ(1.0f, md_label_visibility((md_float3_t){1.0e20f, -1.0e20f, 0.3f}, depth, DW, DH));
    EXPECT_EQ(1.0f, md_label_visibility((md_float3_t){NAN, 0.5f, 0.3f}, depth, DW, DH));

    // An edge at x = 16: less the farther the point is behind it, without steps
    for (int y = 0; y < DH; ++y) for (int x = 0; x < DW; ++x) depth[y * DW + x] = x < 16 ? 0.5f : 0.0f;
    float before = 0.0f;
    for (float x = 12.0f; x <= 20.0f; x += 0.125f) {
        const float v = md_label_visibility((md_float3_t){x / DW, 0.5f, 0.3f}, depth, DW, DH);
        EXPECT_GE(v, before - 1e-5f);
        EXPECT_LE(v, before + 0.05f);
        before = v;
    }
    EXPECT_NEAR(0.5f, md_label_visibility(mid, depth, DW, DH), 1e-5f);
    EXPECT_EQ(1.0f, before);
}

UTEST(label, quads) {
    const md_label_view_t view = view_at(false, 0, 0);
    const md_label_style_t style = {.size = 32, .color = 0xFF0000FF, .halo = 0xFFFFFFFF, .halo_width = 100, .background = 0x80808080, .padding = 4, .rounding = 50};
    const md_label_t labels[] = {
        {.xyz = {0, 0, 5},  .text = MD_STR_LIT("N 7"), .style = &style},
        {.xyz = {0, 0, -5}, .text = MD_STR_LIT("C")},
        {.xyz = {0, 0, 0},  .text = {0}, .style = &style},
        {.xyz = {0, 0, 50}, .text = MD_STR_LIT("behind")},
        {.xyz = {0, 0, -5}, .text = MD_STR_LIT("O")},
    };
    md_label_quad_t q[64];
    ASSERT_LE(md_label_quad_count(labels, 5), 64u);
    ASSERT_EQ(7u, md_label_quads(q, labels, 5, &view));
    const md_label_font_t* f = md_label_font();
    // The far ones first, in their order, then the near one: its background, its halos, itself. A space is not drawn
    EXPECT_EQ((float)md_label_glyph('C')->x, q[0].texels[0]);
    EXPECT_EQ((float)md_label_glyph('O')->x, q[1].texels[0]);
    EXPECT_EQ(0xFF000000u, q[0].color);
    EXPECT_EQ(0.0f, q[0].grow);
    EXPECT_EQ(0.0f, q[2].scale);
    EXPECT_EQ(0x80808080u, q[2].color);
    EXPECT_NEAR(0.5f * q[2].rect[3], q[2].texels[0], 1e-3f);        // No rounder than round
    for (int i = 3; i < 7; ++i) {
        const md_label_glyph_t* g = md_label_glyph(i & 1 ? 'N' : '7');
        EXPECT_EQ((float)g->x, q[i].texels[0]);
        EXPECT_EQ((float)g->y, q[i].texels[1]);
        EXPECT_NEAR(32.0f / f->em, q[i].scale, 1e-6f);
        EXPECT_NEAR(g->width * q[i].scale, q[i].rect[2], 1e-3f);
        EXPECT_EQ(i < 5 ? 0xFFFFFFFFu : 0xFF0000FFu, q[i].color);
        EXPECT_NEAR(i < 5 ? f->range * q[i].scale - 0.5f : 0.0f, q[i].grow, 1e-4f);     // No wider than the font has room for
    }
    // A capital is in the middle of the box
    md_label_box_t b;
    md_label_boxes(&b, labels, 1, &view);
    const md_label_glyph_t* n = md_label_glyph('N');
    const float line = q[5].rect[1] - q[5].scale * n->bottom, cap = 0.729f * 32;
    EXPECT_NEAR(0.5f * (b.min.y + b.max.y), line + 0.5f * cap, 0.02f);
    EXPECT_NEAR(b.min.x + 4.0f, q[5].rect[0] - q[5].scale * n->left, 1e-3f);
}

// Lines shorter than the longest one: toward the point, or in the middle
UTEST(label, lines) {
    const md_label_view_t view = view_at(false, 0, 0);
    for (int side = -1; side <= 1; ++side) {
        const md_label_style_t style = {.size = 32, .align = {(float)side, 0}};
        const md_label_t l = {.text = MD_STR_LIT("I\nWWW"), .style = &style};
        md_label_quad_t q[16];
        ASSERT_EQ(4u, md_label_quads(q, &l, 1, &view));
        md_label_box_t b;
        md_label_boxes(&b, &l, 1, &view);
        const md_label_glyph_t* g = md_label_glyph('I');
        const float beg = q[0].rect[0] - q[0].scale * g->left, end = beg + 32 * g->advance;
        if (side ==  1) EXPECT_NEAR(b.min.x, beg, 1e-3f);
        if (side == -1) EXPECT_NEAR(b.max.x, end, 1e-3f);
        if (side ==  0) EXPECT_NEAR(b.min.x + b.max.x, beg + end, 2e-3f);
        const float line = md_label_font()->ascent + md_label_font()->descent;
        EXPECT_NEAR(32 * line, (q[0].rect[1] - q[0].scale * g->bottom) - (q[1].rect[1] - q[1].scale * md_label_glyph('W')->bottom), 1e-3f);
    }
}
