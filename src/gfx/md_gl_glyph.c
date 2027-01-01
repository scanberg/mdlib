#include <md_gl_glyph.h>

#include <core/md_common.h>
#include <core/md_allocator.h>
#include <core/md_colormap.h>
#include <core/md_vec_math.h>

#include <math.h>

#define DEFAULT_HEAD_RADIUS 2.0f
#define DEFAULT_HEAD_LENGTH 5.0f
#define MIN_LENGTH          1.0e-3f     // Of a cylinder: one of no height is still a disc

uint32_t md_gl_glyph_points(md_gl_glyph_t shape) {
    return shape == MD_GL_GLYPH_ARROW ? 4 : shape == MD_GL_GLYPH_CYLINDER ? 2 : 1;
}

void md_gl_glyph_write(md_float3_t* out_xyz, float* out_radius, const md_gl_glyph_desc_t* desc) {
    MD_ASSERT(desc && (desc->count == 0 || (out_xyz && out_radius && desc->xyz)));
    const uint32_t per = md_gl_glyph_points(desc->shape);
    const float length_scale = desc->length_scale != 0.0f ? desc->length_scale : 1.0f;
    const float head_radius  = desc->head_radius > 0.0f ? desc->head_radius : DEFAULT_HEAD_RADIUS;
    const float head_length  = desc->head_length > 0.0f ? desc->head_length : DEFAULT_HEAD_LENGTH;

    for (uint32_t i = 0; i < desc->count; ++i) {
        const md_float3_t p = desc->xyz[i];
        float r = MD_MAX(desc->radius ? desc->radius[i] : desc->radius_all, 0.0f);
        md_float3_t* xyz    = out_xyz    + (size_t)per * i;
        float*       radius = out_radius + (size_t)per * i;
        if (desc->shape == MD_GL_GLYPH_SPHERE) {
            xyz[0]    = p;
            radius[0] = r;
            continue;
        }

        md_float3_t dir = desc->vector ? desc->vector[i] : md_float3_set(0.0f, 0.0f, 0.0f);
        const float ext = md_float3_length(dir);
        dir = ext > 0.0f ? md_float3_mul1(dir, 1.0f / ext) : md_float3_set(0.0f, 0.0f, 1.0f);
        float len = desc->length ? desc->length[i] : length_scale * ext;
        if (!isfinite(ext) || !isfinite(len)) {
            // No value, which is not shown
            dir = md_float3_set(0.0f, 0.0f, 1.0f);
            len = r = 0.0f;
        } else if (desc->shape == MD_GL_GLYPH_CYLINDER) {
            len = copysignf(MD_MAX(fabsf(len), MIN_LENGTH), len);
        }

        const md_float3_t from = md_float3_add(p, md_float3_mul1(dir, -desc->anchor * len));
        const md_float3_t to   = md_float3_add(p, md_float3_mul1(dir, (1.0f - desc->anchor) * len));
        if (desc->shape == MD_GL_GLYPH_CYLINDER) {
            xyz[0] = from;
            xyz[1] = to;
            radius[0] = radius[1] = r;
            continue;
        }

        // The shaft, then the head. What has no length is not drawn: of an arrow all head the shaft, and of one of none both
        const float head = fabsf(len) > 0.0f ? MD_MIN(head_length * r / fabsf(len), 1.0f) : 0.0f;
        const md_float3_t neck = head < 1.0f ? md_float3_lerp(to, from, head) : from;
        xyz[0] = from;
        xyz[1] = xyz[2] = neck;
        xyz[3] = to;
        radius[0] = radius[1] = r;
        radius[2] = head_radius * r;
        radius[3] = 0.0f;
    }
}

void md_gl_glyphs_set(md_gl_glyphs_t* glyphs, const md_gl_glyph_desc_t* desc, const struct md_unitcell_t* cell, bool moved) {
    MD_ASSERT(glyphs && glyphs->alloc && desc);
    if (desc->count == 0) {
        md_gl_glyphs_free(glyphs);
        return;
    }
    const uint32_t per   = md_gl_glyph_points(desc->shape);
    const size_t   count = (size_t)per * desc->count;

    md_temp_scope_t temp = md_temp_begin_avoid(glyphs->alloc);
    if (glyphs->shape != desc->shape || glyphs->count != desc->count) {
        md_gl_points_free(&glyphs->points);
        glyphs->shape = desc->shape;
        glyphs->count = desc->count;
        if (per > 1) {
            // All of the points of a glyph pick as it
            uint32_t* pick = md_temp_alloc_array(temp, uint32_t, count);
            for (size_t i = 0; i < count; ++i) pick[i] = (uint32_t)(i / per);
            md_gl_buffer_set(&glyphs->points.pick, MD_GL_U32, count, pick);
        }
    }
    md_float3_t* xyz    = md_temp_alloc_array(temp, md_float3_t, count);
    float*       radius = md_temp_alloc_array(temp, float, count);
    md_gl_glyph_write(xyz, radius, desc);
    md_gl_points_set_xyz(&glyphs->points, xyz, count, cell, moved);
    md_gl_points_set_radius(&glyphs->points, radius, count);
    md_temp_end(temp);
}

void md_gl_glyphs_set_color(md_gl_glyphs_t* glyphs, const uint32_t* color) {
    MD_ASSERT(glyphs);
    const uint32_t per   = md_gl_glyph_points(glyphs->shape);
    const size_t   count = (size_t)per * glyphs->count;
    if (!color || count == 0) {
        md_gl_buffer_free(&glyphs->points.color);
        return;
    }
    md_temp_scope_t temp = md_temp_begin_avoid(glyphs->alloc);
    uint32_t* all = md_temp_alloc_array(temp, uint32_t, count);
    for (size_t i = 0; i < count; ++i) all[i] = color[i / per];
    md_gl_buffer_set(&glyphs->points.color, MD_GL_RGBA8, count, all);
    md_temp_end(temp);
}

void md_gl_glyphs_set_flags(md_gl_glyphs_t* glyphs, const uint8_t* flags) {
    MD_ASSERT(glyphs);
    const uint32_t per   = md_gl_glyph_points(glyphs->shape);
    const size_t   count = (size_t)per * glyphs->count;
    if (!flags || count == 0) {
        md_gl_buffer_free(&glyphs->points.flags);
        md_gl_subset_free(&glyphs->points.marked);
        return;
    }
    md_temp_scope_t temp = md_temp_begin_avoid(glyphs->alloc);
    uint8_t* all = md_temp_alloc_array(temp, uint8_t, count);
    for (size_t i = 0; i < count; ++i) all[i] = flags[i / per];
    md_gl_points_set_flags(&glyphs->points, all, count, glyphs->alloc);
    md_temp_end(temp);
}

void md_gl_glyphs_free(md_gl_glyphs_t* glyphs) {
    MD_ASSERT(glyphs);
    md_gl_points_free(&glyphs->points);
    glyphs->count = 0;
}

bool md_gl_glyphs_batch(md_gl_batch_t* out_batch, const md_gl_glyphs_t* glyphs, uint32_t pick) {
    MD_ASSERT(out_batch && glyphs);
    if (glyphs->count == 0 || !glyphs->points.xyz.id) return false;
    const uint32_t per = md_gl_glyph_points(glyphs->shape);
    *out_batch = (md_gl_batch_t){
        .kind        = per > 1 ? MD_GL_STICKS : MD_GL_SPHERES,
        .count       = per > 1 ? glyphs->count * (per / 2) : glyphs->count,
        .points      = glyphs->points,
        .pick_points = pick,
        .pick_prims  = UINT32_MAX,
    };
    if (per > 1) {
        // With flat ends, of the radius of its points
        out_batch->sticks.styles[0]   = (md_gl_stick_style_t){.shape = MD_GL_STICK_CONE, .radius = 1.0f};
        out_batch->sticks.style_count = 1;
        out_batch->sticks.radius      = 1.0f;
    } else {
        out_batch->spheres.scale = 1.0f;
    }
    return true;
}

void md_gl_glyph_sizes(float* out_sizes, const float* values, size_t count, md_gl_glyph_size_t kind, bool radius, float scale) {
    MD_ASSERT(count == 0 || (out_sizes && values));
    const float ref = kind == MD_GL_GLYPH_SIZE_OTHER ? md_value_quantile(values, count, 0.99, true) : 1.0f;
    for (size_t i = 0; i < count; ++i) {
        const float x = isfinite(values[i]) ? values[i] : 0.0f;
        const float m = fabsf(x);
        float s = 0.0f;
        switch (kind) {
        case MD_GL_GLYPH_SIZE_LENGTH: s = m; break;
        case MD_GL_GLYPH_SIZE_AREA:   s = sqrtf(m / (float)MD_PI); break;
        case MD_GL_GLYPH_SIZE_OTHER:  s = ref > 0.0f ? (radius ? sqrtf(m / ref) : m / ref) : 0.0f; break;
        }
        out_sizes[i] = scale * (radius ? s : copysignf(s, x));
    }
}
