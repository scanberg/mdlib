#include <md_label.h>
#include <md_gl_util.h>

#include <core/md_common.h>
#include <core/md_allocator.h>
#include <core/md_vec_math.h>

#include <math.h>
#include <stdlib.h>

#include <label_font.inl>
#include "md_label_font.inl"

MD_STATIC_ASSERT(sizeof(md_label_font_r8) == LABEL_FONT_WIDTH * LABEL_FONT_HEIGHT + 1,
                 "The texture and the table are not of the same font");
MD_STATIC_ASSERT(sizeof(md_label_quad_t) == 64, "Must match what md_gl_label.c tells GL");

#define DEFAULT_SIZE       14.0f
#define DEFAULT_HALO_WIDTH 1.5f
#define OPAQUE_BLACK       0xFF000000u

#define PROBE_RADIUS       3            // Texels about a point which are looked at. As in label.vert
#define PROBE_TOLERANCE    2.0e-3f      // Of the distance to the eye, that something has to be in front of it by
#define PROBE_ALWAYS       2.0f         // A depth that nothing has

#define LINE_ASCENT        (LABEL_FONT_CAP + LABEL_FONT_LOW)
#define LINE_HEIGHT        (LINE_ASCENT + LABEL_FONT_LOW)

// ### FONT ###

const md_label_font_t* md_label_font(void) {
    static const md_label_font_t font = {
        .texels  = md_label_font_r8,
        .width   = LABEL_FONT_WIDTH,
        .height  = LABEL_FONT_HEIGHT,
        .em      = LABEL_FONT_EM,
        .range   = LABEL_FONT_RANGE,
        .ascent  = LINE_ASCENT,
        .descent = LABEL_FONT_LOW,
        .glyphs  = label_font_glyphs,
        .glyph_count = MD_COUNTOF(label_font_glyphs),
    };
    return &font;
}

const md_label_glyph_t* md_label_glyph(uint32_t code) {
    size_t beg = 1, end = MD_COUNTOF(label_font_glyphs);
    while (beg < end) {
        const size_t mid = beg + (end - beg) / 2;
        if (label_font_glyphs[mid].code < code) beg = mid + 1;
        else                                    end = mid;
    }
    return beg < MD_COUNTOF(label_font_glyphs) && label_font_glyphs[beg].code == code ? &label_font_glyphs[beg] : &label_font_glyphs[0];
}

// The next character, which is taken off the text. What is not UTF-8 is one of a byte, that no font has
static uint32_t next_code(md_str_t* text) {
    const uint8_t* s = (const uint8_t*)text->ptr;
    const uint8_t  c = s[0];
    const size_t   n = c < 0x80 ? 1 : (c & 0xE0) == 0xC0 ? 2 : (c & 0xF0) == 0xE0 ? 3 : (c & 0xF8) == 0xF0 ? 4 : 0;
    uint32_t code = n == 1 ? c : n == 2 ? (c & 0x1Fu) : n == 3 ? (c & 0x0Fu) : (c & 0x07u);
    bool ok = n > 0 && n <= text->len;
    for (size_t i = 1; ok && i < n; ++i) {
        ok   = (s[i] & 0xC0) == 0x80;
        code = (code << 6) | (s[i] & 0x3Fu);
    }
    const size_t len = ok ? n : 1;
    text->ptr += len;
    text->len -= len;
    return ok ? code : UINT32_MAX;
}

// The next line, which is taken off the text with its end. False when there are no more
static bool next_line(md_str_t* line, md_str_t* text) {
    if (!text->ptr) return false;
    size_t len = 0;
    while (len < text->len && text->ptr[len] != '\n') ++len;
    *line = (md_str_t){text->ptr, len > 0 && text->ptr[len - 1] == '\r' ? len - 1 : len};
    if (len < text->len) {
        text->ptr += len + 1;
        text->len -= len + 1;
    } else {
        text->ptr = NULL;
    }
    return true;
}

// Of an em
static float line_width(md_str_t line) {
    float width = 0.0f;
    while (line.len > 0) width += md_label_glyph(next_code(&line))->advance;
    return width;
}

md_float2_t md_label_size(md_str_t text, float size) {
    md_float2_t ext = {0};
    if (text.len == 0) return ext;
    for (md_str_t line; next_line(&line, &text);) {
        ext.x  = MD_MAX(ext.x, line_width(line));
        ext.y += LINE_HEIGHT;
    }
    return (md_float2_t){ext.x * size, ext.y * size};
}

// ### PLACES ###

// The style with its defaults, in the pixels of the image
static md_label_style_t style_of(const md_label_t* label, const md_label_view_t* view) {
    const float scale  = view->pixel_scale > 0.0f ? view->pixel_scale : 1.0f;
    md_label_style_t s = label->style ? *label->style : (md_label_style_t){0};
    s.size       = scale * (s.size > 0.0f ? s.size : DEFAULT_SIZE);
    s.halo_width = scale * (s.halo_width > 0.0f ? s.halo_width : DEFAULT_HALO_WIDTH);
    s.halo_width = MD_CLAMP(s.halo_width, 0.0f, MD_MAX(s.size * (LABEL_FONT_RANGE / (float)LABEL_FONT_EM) - 0.5f, 0.0f));
    s.padding   *= scale;
    s.rounding  *= scale;
    if (s.color == 0) s.color = OPAQUE_BLACK;
    return s;
}

typedef struct {
    md_float3_t pos;        // In view space
    md_float2_t uv;         // In the image, as the scene is drawn: with the jitter
    bool        inside;     // Between the near and the far plane
} projected_t;

static projected_t project(md_float3_t xyz, const md_label_view_t* view, const md_float4x4_t* view_to_clip) {
    projected_t p = { .pos = md_float4x4_mul_float3(view->view, xyz, 1.0f) };
    const md_float4_t c = md_float4x4_mul_float4(*view_to_clip, md_float4_from_float3(p.pos, 1.0f));
    if (!(c.w > 0.0f)) return p;
    p.uv     = (md_float2_t){0.5f * c.x / c.w + 0.5f, 0.5f * c.y / c.w + 0.5f};
    p.inside = c.z >= 0.0f && c.z <= c.w;
    return p;
}

static md_label_box_t box_of(const md_label_t* label, const md_label_style_t* style, const md_label_view_t* view,
                                  const md_float4x4_t* view_to_clip) {
    const projected_t p = project(label->xyz, view, view_to_clip);
    if (!p.inside) return (md_label_box_t){0};

    const float scale = view->pixel_scale > 0.0f ? view->pixel_scale : 1.0f;
    const md_float2_t jitter = md_gl_jitter_uv(&view->proj);
    const md_float2_t text   = md_label_size(label->text, style->size);
    const float res[2] = {(float)view->width, (float)view->height};
    md_label_box_t b = { .distance = -p.pos.z, .shown = true };
    for (int i = 0; i < 2; ++i) {
        const float ext = text.elem[i] + 2.0f * style->padding;
        b.point.elem[i] = (p.uv.elem[i] + jitter.elem[i]) * res[i];
        b.min.elem[i]   = b.point.elem[i] + scale * label->offset.elem[i] + 0.5f * (style->align.elem[i] - 1.0f) * ext;
        b.max.elem[i]   = b.min.elem[i] + ext;
        b.shown = b.shown && b.max.elem[i] > 0.0f && b.min.elem[i] < res[i];
    }
    return b;
}

void md_label_boxes(md_label_box_t* out_boxes, const md_label_t* labels, size_t count, const md_label_view_t* view) {
    MD_ASSERT(view && (count == 0 || (out_boxes && labels)));
    const md_float4x4_t view_to_clip = md_gl_reverse_depth(&view->proj);
    for (size_t i = 0; i < count; ++i) {
        const md_label_style_t style = style_of(&labels[i], view);
        out_boxes[i] = box_of(&labels[i], &style, view, &view_to_clip);
    }
}

// ### WHAT IS IN FRONT ###

md_float3_t md_label_probe(const md_label_t* label, const md_label_view_t* view) {
    MD_ASSERT(label && view);
    const md_float4x4_t view_to_clip = md_gl_reverse_depth(&view->proj);
    const projected_t p = project(label->xyz, view, &view_to_clip);
    md_float3_t probe = {p.uv.x, p.uv.y, PROBE_ALWAYS};
    if (label->style && label->style->on_top) return probe;

    // The point as far toward the eye as it is known not to be hidden by what it names
    const bool  ortho = view->proj.elem[2][3] == 0.0f;
    const float dist  = ortho ? fabsf(p.pos.z) : md_float3_length(p.pos);
    const float ahead = MD_MAX(label->radius, 0.0f) + PROBE_TOLERANCE * dist;
    if (!ortho && ahead >= dist) return probe;
    const float z = ortho ? p.pos.z + ahead : p.pos.z * (1.0f - ahead / dist);
    const md_float4_t c = md_float4x4_mul_float4(view_to_clip, md_float4_set(0.0f, 0.0f, z, 1.0f));
    if (c.w > 0.0f && c.z < c.w) probe.z = c.z / c.w;
    return probe;
}

float md_label_visibility(md_float3_t probe, const float* depth, int width, int height) {
    MD_ASSERT(depth && width > 0 && height > 0);
    const float x = probe.x * (float)width, y = probe.y * (float)height;
    // Far outside of the image, or nowhere: no texel to look at
    if (!(fabsf(x) < 1.0e6f && fabsf(y) < 1.0e6f)) return 1.0f;
    const int   x0 = (int)floorf(x - PROBE_RADIUS + 0.5f), y0 = (int)floorf(y - PROBE_RADIUS + 0.5f);
    float seen = 0.0f, all = 0.0f;
    for (int j = y0; j < y0 + 2 * PROBE_RADIUS; ++j) {
        for (int i = x0; i < x0 + 2 * PROBE_RADIUS; ++i) {
            if (i < 0 || j < 0 || i >= width || j >= height) continue;
            const float w = MD_MAX(1.0f - fabsf((float)i + 0.5f - x) / PROBE_RADIUS, 0.0f) *
                            MD_MAX(1.0f - fabsf((float)j + 0.5f - y) / PROBE_RADIUS, 0.0f);
            all += w;
            if (depth[(size_t)j * width + i] <= probe.z) seen += w;
        }
    }
    // None of them is in the image: what is outside of it is not known to be hidden
    return all > 0.0f ? seen / all : 1.0f;
}

// ### QUADS ###

size_t md_label_quad_count(const md_label_t* labels, size_t count) {
    size_t n = 0;
    for (size_t i = 0; i < count; ++i) n += 1 + 2 * labels[i].text.len;
    return n;
}

// All characters of a text, moved out by grow. Returns how many it wrote
static size_t text_quads(md_label_quad_t* out, const md_label_t* label, const md_label_style_t* style,
                         const md_label_box_t* box, md_float3_t probe, uint32_t color, float grow) {
    const float scale = style->size / (float)LABEL_FONT_EM;
    const float inner = box->max.x - box->min.x - 2.0f * style->padding;
    const float side  = 0.5f * (1.0f - MD_CLAMP(style->align.x, -1.0f, 1.0f));    // How much of what a line is shorter by is to its left
    float  y = box->max.y - style->padding - LINE_ASCENT * style->size;
    size_t n = 0;
    md_str_t text = label->text;
    for (md_str_t line; next_line(&line, &text); y -= LINE_HEIGHT * style->size) {
        float x = box->min.x + style->padding + side * (inner - style->size * line_width(line));
        while (line.len > 0) {
            const md_label_glyph_t* g = md_label_glyph(next_code(&line));
            if (g->width > 0) {
                out[n++] = (md_label_quad_t){
                    .rect   = {x + scale * g->left, y + scale * g->bottom, scale * g->width, scale * g->height},
                    .texels = {g->x, g->y, g->width, g->height},
                    .probe  = {probe.x, probe.y, probe.z},
                    .scale  = scale,
                    .color  = color,
                    .grow   = grow,
                };
            }
            x += g->advance * style->size;
        }
    }
    return n;
}

typedef struct {
    float    distance;
    uint32_t index;
} order_t;

// The farthest first, and of those as far the one given first
static int order_compare(const void* a, const void* b) {
    const order_t* x = a;
    const order_t* y = b;
    if (x->distance != y->distance) return x->distance > y->distance ? -1 : 1;
    return x->index < y->index ? -1 : 1;
}

size_t md_label_quads(md_label_quad_t* out_quads, const md_label_t* labels, size_t count, const md_label_view_t* view) {
    MD_ASSERT(view && (count == 0 || (out_quads && labels)));
    if (count == 0) return 0;
    md_temp_scope_t temp = md_temp_begin();
    md_label_box_t* boxes = md_temp_alloc_array(temp, md_label_box_t, count);
    order_t*        order = md_temp_alloc_array(temp, order_t, count);
    md_label_boxes(boxes, labels, count, view);
    size_t shown = 0;
    for (size_t i = 0; i < count; ++i) {
        if (boxes[i].shown && labels[i].text.len > 0) order[shown++] = (order_t){boxes[i].distance, (uint32_t)i};
    }
    qsort(order, shown, sizeof(order_t), order_compare);

    size_t n = 0;
    for (size_t i = 0; i < shown; ++i) {
        const md_label_t*           label = &labels[order[i].index];
        const md_label_box_t*       box   = &boxes[order[i].index];
        const md_label_style_t style = style_of(label, view);
        const md_float3_t      probe = md_label_probe(label, view);
        if (style.background) {
            const float w = box->max.x - box->min.x, h = box->max.y - box->min.y;
            out_quads[n++] = (md_label_quad_t){
                .rect   = {box->min.x, box->min.y, w, h},
                .texels = {MD_CLAMP(style.rounding, 0.0f, 0.5f * MD_MIN(w, h))},
                .probe  = {probe.x, probe.y, probe.z},
                .color  = style.background,
            };
        }
        // The halos of all characters before any of them, as they reach over the next
        if (style.halo) n += text_quads(out_quads + n, label, &style, box, probe, style.halo, style.halo_width);
        n += text_quads(out_quads + n, label, &style, box, probe, style.color, 0.0f);
    }
    md_temp_end(temp);
    return n;
}
