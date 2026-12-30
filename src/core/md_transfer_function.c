#include <core/md_transfer_function.h>

#include <core/md_common.h>
#include <core/md_hash.h>

#include <math.h>
#include <string.h>

typedef md_transfer_function_point_t point_t;

static inline float clamp01(float x) { return x < 0.0f ? 0.0f : (x > 1.0f ? 1.0f : x); }

md_transfer_function_t md_transfer_function_default(void) {
    return (md_transfer_function_t) {
        .colormap   = MD_COLORMAP_VIRIDIS,
        .range_beg  = 0.0f,
        .range_end  = 1.0f,
        .opacity    = 0.1f,
        .num_points = 2,
        .points     = {{0.0f, 0.0f}, {1.0f, 1.0f}},
    };
}

float md_transfer_function_param(const md_transfer_function_t* tf, float value) {
    const float ext = tf->range_end - tf->range_beg;
    if (!(fabsf(ext) > 0.0f)) return 0.5f;
    return clamp01((value - tf->range_beg) / ext);
}

float md_transfer_function_value(const md_transfer_function_t* tf, float t) {
    return tf->range_beg + t * (tf->range_end - tf->range_beg);
}

float md_transfer_function_curve(const md_transfer_function_t* tf, float t) {
    const int n = tf->num_points;
    if (n <= 0) return 0.0f;
    const point_t* p = tf->points;
    if (t <= p[0].t) return p[0].alpha;
    if (t >= p[n - 1].t) return p[n - 1].alpha;
    for (int i = 1; i < n; ++i) {
        if (t <= p[i].t) {
            const float dt = p[i].t - p[i - 1].t;
            const float s  = dt > 0.0f ? (t - p[i - 1].t) / dt : 1.0f;
            return p[i - 1].alpha + s * (p[i].alpha - p[i - 1].alpha);
        }
    }
    return p[n - 1].alpha;
}

static inline float param_of(size_t i, size_t count) {
    return count > 1 ? (float)i / (float)(count - 1) : 0.0f;
}

void md_transfer_function_write_alpha(float* out, size_t count, size_t stride, const md_transfer_function_t* tf) {
    const float opacity = clamp01(tf->opacity);
    for (size_t i = 0; i < count; ++i) {
        out[i * stride] = opacity * clamp01(md_transfer_function_curve(tf, param_of(i, count)));
    }
}

void md_transfer_function_write(float* out_rgba, size_t count, const md_transfer_function_t* tf) {
    const float scale = 1.0f / 255.0f;
    for (size_t i = 0; i < count; ++i) {
        const uint32_t c = md_colormap_sample(tf->colormap, param_of(i, count));
        out_rgba[4 * i + 0] = (float)((c >>  0) & 0xFF) * scale;
        out_rgba[4 * i + 1] = (float)((c >>  8) & 0xFF) * scale;
        out_rgba[4 * i + 2] = (float)((c >> 16) & 0xFF) * scale;
    }
    md_transfer_function_write_alpha(out_rgba + 3, count, 4, tf);
}

int md_transfer_function_insert(md_transfer_function_t* tf, float t, float alpha) {
    if (tf->num_points >= MD_TRANSFER_FUNCTION_MAX_POINTS) return -1;
    t     = clamp01(t);
    alpha = clamp01(alpha);
    int i = 0;
    while (i < tf->num_points && tf->points[i].t <= t) ++i;
    memmove(tf->points + i + 1, tf->points + i, sizeof(point_t) * (size_t)(tf->num_points - i));
    tf->points[i] = (point_t){t, alpha};
    tf->num_points += 1;
    return i;
}

bool md_transfer_function_remove(md_transfer_function_t* tf, int i) {
    if (tf->num_points <= 1 || i < 0 || i >= tf->num_points) return false;
    memmove(tf->points + i, tf->points + i + 1, sizeof(point_t) * (size_t)(tf->num_points - i - 1));
    tf->num_points -= 1;
    return true;
}

void md_transfer_function_move(md_transfer_function_t* tf, int i, float t, float alpha) {
    if (i < 0 || i >= tf->num_points) return;
    const float lo = i > 0 ? tf->points[i - 1].t : 0.0f;
    const float hi = i + 1 < tf->num_points ? tf->points[i + 1].t : 1.0f;
    t = clamp01(t);
    tf->points[i] = (point_t){t < lo ? lo : (t > hi ? hi : t), clamp01(alpha)};
}

void md_transfer_function_set_range(md_transfer_function_t* tf, float beg, float end) {
    if (tf->symmetric) {
        const float r = fmaxf(fabsf(beg), fabsf(end));
        beg = -r;
        end =  r;
    }
    tf->range_beg = beg;
    tf->range_end = end;
}

void md_transfer_function_ramp(md_transfer_function_t* tf, float from) {
    from = clamp01(from);
    tf->num_points = 0;
    if (from > 0.0f) tf->points[tf->num_points++] = (point_t){0.0f, 0.0f};
    tf->points[tf->num_points++] = (point_t){from, 0.0f};
    tf->points[tf->num_points++] = (point_t){1.0f, 1.0f};
}

void md_transfer_function_ramp_magnitude(md_transfer_function_t* tf, float from) {
    const float h = 0.5f * clamp01(from);
    tf->num_points = 0;
    tf->points[tf->num_points++] = (point_t){0.0f, 1.0f};
    tf->points[tf->num_points++] = (point_t){0.5f - h, 0.0f};
    if (h > 0.0f) tf->points[tf->num_points++] = (point_t){0.5f + h, 0.0f};
    tf->points[tf->num_points++] = (point_t){1.0f, 1.0f};
}

uint64_t md_transfer_function_hash(const md_transfer_function_t* tf) {
    const int   map  = (int)tf->colormap;
    const float f[3] = {tf->range_beg, tf->range_end, tf->opacity};
    const int   n    = MD_CLAMP(tf->num_points, 0, MD_TRANSFER_FUNCTION_MAX_POINTS);
    uint64_t h = md_hash64(&map, sizeof(map), 0);
    h = md_hash64(f, sizeof(f), h);
    h = md_hash64(&tf->num_points, sizeof(tf->num_points), h);
    return md_hash64(tf->points, sizeof(point_t) * (size_t)n, h);
}
