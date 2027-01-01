#include <core/md_colormap.h>

#include <core/md_allocator.h>
#include <core/md_common.h>

#include <math.h>

typedef struct colormap_t {
    const char* name;
    bool        qualitative;
    int         num_colors;
    uint32_t    colors[12];     // 0xRRGGBB
} colormap_t;

// The colors are those of ImPlot (https://github.com/epezent/implot, MIT License, Copyright (c) 2020 Evan Pezent,
// see THIRD_PARTY_NOTICES.md), as they are there:
// the first of Paired is not that of ColorBrewer (0xA6CEE3), where it is from.
static const colormap_t colormaps[MD_COLORMAP_COUNT] = {
    [MD_COLORMAP_DEEP]     = {"Deep",     true,  10, {0x4C72B0, 0xDD8452, 0x55A868, 0xC44E52, 0x8172B3, 0x937860, 0xDA8BC3, 0x8C8C8C, 0xCCB974, 0x64B5CD}},
    [MD_COLORMAP_DARK]     = {"Dark",     true,   9, {0xE41A1C, 0x377EB8, 0x4DAF4A, 0x984EA3, 0xFF7F00, 0xFFFF33, 0xA65628, 0xF781BF, 0x999999}},
    [MD_COLORMAP_PASTEL]   = {"Pastel",   true,   9, {0xFBB4AE, 0xB3CDE3, 0xCCEBC5, 0xDECBE4, 0xFED9A6, 0xFFFFCC, 0xE5D8BD, 0xFDDAEC, 0xF2F2F2}},
    [MD_COLORMAP_PAIRED]   = {"Paired",   true,  12, {0x42CEE3, 0x1F78B4, 0xB2DF8A, 0x33A02C, 0xFB9A99, 0xE31A1C, 0xFDBF6F, 0xFF7F00, 0xCAB2D6, 0x6A3D9A, 0xFFFF99, 0xB15928}},
    [MD_COLORMAP_VIRIDIS]  = {"Viridis",  false, 11, {0x440154, 0x482475, 0x414487, 0x355F8D, 0x2A788E, 0x21918C, 0x22A884, 0x44BF70, 0x7AD151, 0xBDDF26, 0xFDE725}},
    [MD_COLORMAP_PLASMA]   = {"Plasma",   false, 11, {0x0D0887, 0x41049D, 0x6A00A8, 0x8F0DA4, 0xB12A90, 0xCC4778, 0xE16462, 0xF2844B, 0xFCA636, 0xFCCE25, 0xF0F921}},
    [MD_COLORMAP_HOT]      = {"Hot",      false, 11, {0x400000, 0x800000, 0xBF0000, 0xFF0000, 0xFF4000, 0xFF8000, 0xFFBF00, 0xFFFF00, 0xFFFF55, 0xFFFFAA, 0xFFFFFF}},
    [MD_COLORMAP_COOL]     = {"Cool",     false, 11, {0x00FFFF, 0x1AE6FF, 0x33CCFF, 0x4DB3FF, 0x6699FF, 0x8080FF, 0x9966FF, 0xB34DFF, 0xCC33FF, 0xE61AFF, 0xFF00FF}},
    [MD_COLORMAP_PINK]     = {"Pink",     false, 11, {0x4A0000, 0x7B4242, 0x9E5D5D, 0xBA7272, 0xC69784, 0xD0B493, 0xDACEA1, 0xE4E4AE, 0xEDEDCD, 0xF6F6E7, 0xFFFFFF}},
    [MD_COLORMAP_JET]      = {"Jet",      false, 11, {0x0000AA, 0x0000FF, 0x0055FF, 0x00AAFF, 0x00FFFF, 0x55FFAA, 0xAAFF55, 0xFFFF00, 0xFFAA00, 0xFF5500, 0xFF0000}},
    [MD_COLORMAP_TWILIGHT] = {"Twilight", false, 11, {0xE2D9E2, 0xA6BFCA, 0x6D90C0, 0x5F58B0, 0x531E7C, 0x2F1436, 0x64194B, 0x9F3C50, 0xC0755E, 0xD0B39E, 0xE2D9E2}},
    [MD_COLORMAP_RDBU]     = {"RdBu",     false, 11, {0x67001F, 0xB2182B, 0xD6604D, 0xF4A582, 0xFDDBC7, 0xF7F7F7, 0xD1E5F0, 0x92C5DE, 0x4393C3, 0x2166AC, 0x053061}},
    [MD_COLORMAP_BRBG]     = {"BrBG",     false, 11, {0x543005, 0x8C510A, 0xBF812D, 0xDFC27D, 0xF6E8C3, 0xF5F5F5, 0xC7EAE5, 0x80CDC1, 0x35978F, 0x01665E, 0x003C30}},
    [MD_COLORMAP_PIYG]     = {"PiYG",     false, 11, {0x8E0152, 0xC51B7D, 0xDE77AE, 0xF1B6DA, 0xFDE0EF, 0xF7F7F7, 0xE6F5D0, 0xB8E186, 0x7FBC41, 0x4D9221, 0x276419}},
    [MD_COLORMAP_SPECTRAL] = {"Spectral", false, 11, {0x9E0142, 0xD53E4F, 0xF46D43, 0xFDAE61, 0xFEE08B, 0xFFFFBF, 0xE6F598, 0xABDDA4, 0x66C2A5, 0x3288BD, 0x5E4FA2}},
    [MD_COLORMAP_GREYS]    = {"Greys",    false,  2, {0xFFFFFF, 0x000000}},
};

#define STEPS 255   // From one color of a continuous map to the next

static const colormap_t* colormap(md_colormap_t map) {
    return 0 <= (int)map && (int)map < MD_COLORMAP_COUNT ? &colormaps[map] : NULL;
}

// The color which is step of 256 parts of the way from a to b
static uint32_t mix(uint32_t a, uint32_t b, uint32_t step) {
    uint32_t color = 0xFF000000u;
    for (uint32_t c = 0; c < 3; ++c) {
        const uint32_t shift = 16 - 8 * c;      // Of red, green and blue in 0xRRGGBB
        const uint32_t x = ((a >> shift) & 0xFFu) * (256 - step) + ((b >> shift) & 0xFFu) * step;
        color |= (x >> 8) << (8 * c);
    }
    return color;
}

const char* md_colormap_name(md_colormap_t map) {
    const colormap_t* m = colormap(map);
    return m ? m->name : "";
}

md_colormap_t md_colormap_from_name(md_str_t name) {
    for (int i = 0; i < MD_COLORMAP_COUNT; ++i) {
        if (md_str_eq_cstr_ignore_case(name, colormaps[i].name)) return (md_colormap_t)i;
    }
    return MD_COLORMAP_NONE;
}

bool md_colormap_is_qualitative(md_colormap_t map) {
    const colormap_t* m = colormap(map);
    return m && m->qualitative;
}

uint32_t md_colormap_sample(md_colormap_t map, float t) {
    const colormap_t* m = colormap(map);
    if (!m || isnan(t)) return MD_COLOR_NO_VALUE;
    t = MD_CLAMP(t, 0.0f, 1.0f);

    if (m->qualitative) {
        const int i = MD_MIN((int)((float)m->num_colors * t), m->num_colors - 1);
        return mix(m->colors[i], 0, 0);
    }
    const int step = (int)((float)(STEPS * (m->num_colors - 1)) * t + 0.5f);
    const int i = MD_MIN(step / STEPS, m->num_colors - 2);
    if (step == STEPS * (m->num_colors - 1)) return mix(m->colors[i + 1], 0, 0);
    return mix(m->colors[i], m->colors[i + 1], (uint32_t)(step - i * STEPS));
}

void md_colormap_write(uint32_t* out_colors, size_t count, md_colormap_t map) {
    MD_ASSERT(out_colors || count == 0);
    for (size_t i = 0; i < count; ++i) {
        out_colors[i] = md_colormap_sample(map, count > 1 ? (float)i / (float)(count - 1) : 0.0f);
    }
}

void md_color_scale_set_range(md_color_scale_t* scale, float lo, float hi, bool symmetric) {
    MD_ASSERT(scale);
    if (symmetric) {
        const float r = fmaxf(fabsf(lo), fabsf(hi));
        lo = -r;
        hi =  r;
    }
    scale->beg = lo;
    scale->end = hi;
}

float md_color_scale_param(const md_color_scale_t* scale, float value) {
    MD_ASSERT(scale);
    if (isnan(value)) return value;
    const float ext = scale->end - scale->beg;
    if (!(fabsf(ext) > 0.0f)) return 0.5f;
    const float t = (value - scale->beg) / ext;
    return MD_CLAMP(t, 0.0f, 1.0f);
}

uint32_t md_color_scale_color(const md_color_scale_t* scale, float value) {
    MD_ASSERT(scale);
    return md_colormap_sample(scale->map, md_color_scale_param(scale, value));
}

// ### VALUES ###

// v is put in such an order that the one at k is the one it would be sorted, none before it larger and none after it smaller
static float value_select(float* v, size_t count, size_t k) {
    size_t lo = 0, hi = count - 1;
    while (lo < hi) {
        const float pivot = v[lo + (hi - lo) / 2];
        size_t i = lo, j = hi;
        for (;;) {
            while (v[i] < pivot) ++i;
            while (pivot < v[j]) --j;
            if (i >= j) break;
            const float t = v[i];
            v[i++] = v[j];
            v[j--] = t;
        }
        // Up to j none is larger than the pivot, and after it none is smaller
        if (k <= j) hi = j;
        else        lo = j + 1;
    }
    return v[k];
}

static size_t values_copy(float* out, const float* values, size_t count, bool magnitude) {
    size_t n = 0;
    for (size_t i = 0; i < count; ++i) {
        if (!isfinite(values[i])) continue;
        out[n++] = magnitude ? fabsf(values[i]) : values[i];
    }
    return n;
}

md_value_span_t md_value_span(const float* values, size_t count) {
    md_value_span_t span = {0};
    if (!values || count == 0) return span;
    md_temp_scope_t temp = md_temp_begin();
    float* v = md_temp_alloc_array(temp, float, count);
    const size_t n = values_copy(v, values, count, false);
    if (n > 0) {
        span.count = n;
        span.min = span.max = v[0];
        for (size_t i = 1; i < n; ++i) {
            span.min = MD_MIN(span.min, v[i]);
            span.max = MD_MAX(span.max, v[i]);
        }
        span.lo = value_select(v, n, (size_t)(0.01 * (double)(n - 1)));
        span.hi = value_select(v, n, (size_t)(0.99 * (double)(n - 1)));
    }
    md_temp_end(temp);
    return span;
}

float md_value_quantile(const float* values, size_t count, double q, bool magnitude) {
    if (!values || count == 0) return 0.0f;
    md_temp_scope_t temp = md_temp_begin();
    float* v = md_temp_alloc_array(temp, float, count);
    const size_t n = values_copy(v, values, count, magnitude);
    const float value = n > 0 ? value_select(v, n, MD_MIN(n - 1, (size_t)(MD_CLAMP(q, 0.0, 1.0) * (double)n))) : 0.0f;
    md_temp_end(temp);
    return value;
}
