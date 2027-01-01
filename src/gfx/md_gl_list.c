#include <md_gl_list.h>

#include <core/md_common.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_vec_math.h>

void md_gl_list_clear(md_gl_list_t* list) {
    MD_ASSERT(list);
    md_array_shrink(list->vertices, 0);
    md_array_shrink(list->radii, 0);
    md_array_shrink(list->runs, 0);
    list->uploaded = false;
}

void md_gl_list_free(md_gl_list_t* list) {
    MD_ASSERT(list);
    md_array_free(list->vertices, list->alloc);
    md_array_free(list->radii, list->alloc);
    md_array_free(list->runs, list->alloc);
    md_gl_points_free(&list->points);
    md_gl_buffer_free(&list->normals);
    list->uploaded = false;
}

static uint32_t vertices_per(md_gl_prim_t kind) {
    return kind == MD_GL_SPHERES ? 1 : kind == MD_GL_TRIANGLES ? 3 : 2;
}

static void push(md_gl_list_t* list, md_gl_prim_t kind, const md_gl_vertex_t* vertices, size_t count, const float* radii, const md_float4_t* tint) {
    MD_ASSERT(list && list->alloc);
    const uint32_t per = vertices_per(kind);
    count -= count % per;
    if (count == 0) return;

    md_gl_run_t* run = md_array_last(list->runs);
    if (!run || run->kind != kind) {
        // The primitives of a run are counted from the first vertex of the list
        const md_gl_vertex_t none = {0};
        while (md_array_size(list->vertices) % per != 0) {
            md_array_push(list->vertices, none, list->alloc);
            md_array_push(list->radii, 0.0f, list->alloc);
        }
        const md_gl_run_t next = {kind, (uint32_t)md_array_size(list->vertices), 0};
        md_array_push(list->runs, next, list->alloc);
        run = md_array_last(list->runs);
    }
    run->count += (uint32_t)count;

    const size_t offset = md_array_size(list->vertices);
    md_array_push_array(list->vertices, vertices, count, list->alloc);
    for (size_t i = 0; i < count; ++i) {
        md_array_push(list->radii, radii ? radii[i % per] : 1.0f, list->alloc);
        if (tint) {
            uint32_t* color = &list->vertices[offset + i].color;
            *color = md_u32_from_float4(md_float4_mul(md_float4_from_u32(*color), *tint));
        }
    }
    list->uploaded = false;
}

void md_gl_list_points(md_gl_list_t* list, const md_gl_vertex_t* vertices, size_t count, float radius, const md_float4_t* tint) {
    push(list, MD_GL_SPHERES, vertices, count, &radius, tint);
}

void md_gl_list_lines(md_gl_list_t* list, const md_gl_vertex_t* vertices, size_t count, const md_float4_t* tint) {
    push(list, MD_GL_LINES, vertices, count, NULL, tint);
}

void md_gl_list_triangles(md_gl_list_t* list, const md_gl_vertex_t* vertices, size_t count, const md_float4_t* tint) {
    push(list, MD_GL_TRIANGLES, vertices, count, NULL, tint);
}

void md_gl_list_line(md_gl_list_t* list, md_float3_t from, md_float3_t to, uint32_t color) {
    const md_gl_vertex_t v[2] = {
        {.xyz = from, .color = color, .pick = UINT32_MAX},
        {.xyz = to,   .color = color, .pick = UINT32_MAX},
    };
    push(list, MD_GL_LINES, v, 2, NULL, NULL);
}

static md_float3_t transform_point(const md_float4x4_t* transform, md_float3_t p) {
    return transform ? md_float3_from_float4(md_float4x4_mul_float4(*transform, md_float4_from_float3(p, 1.0f))) : p;
}

void md_gl_list_box(md_gl_list_t* list, md_float3_t lo, md_float3_t hi, const md_float4x4_t* transform, uint32_t color) {
    // Bit k of i is the side of corner i along axis k
    md_float3_t corner[8];
    for (int i = 0; i < 8; ++i) {
        corner[i] = transform_point(transform, (md_float3_t){(i & 1) ? hi.x : lo.x, (i & 2) ? hi.y : lo.y, (i & 4) ? hi.z : lo.z});
    }
    for (int i = 0; i < 8; ++i) {
        for (int k = 0; k < 3; ++k) {
            if (!(i & (1 << k))) md_gl_list_line(list, corner[i], corner[i | (1 << k)], color);
        }
    }
}

void md_gl_list_axes(md_gl_list_t* list, const md_float4x4_t* transform, float length, const uint32_t color[3]) {
    const md_float3_t origin = transform_point(transform, (md_float3_t){0, 0, 0});
    for (int k = 0; k < 3; ++k) {
        md_float3_t p = {0, 0, 0};
        p.elem[k] = length;
        md_gl_list_line(list, origin, transform_point(transform, p), color[k]);
    }
}

void md_gl_list_sphere(md_gl_list_t* list, md_float3_t center, float radius, uint32_t color, uint32_t pick) {
    const md_gl_vertex_t v = {.xyz = center, .color = color, .pick = pick};
    push(list, MD_GL_SPHERES, &v, 1, &radius, NULL);
}

void md_gl_list_cone(md_gl_list_t* list, md_float3_t from, md_float3_t to, float radius_from, float radius_to, uint32_t color, uint32_t pick) {
    const md_gl_vertex_t v[2] = {
        {.xyz = from, .color = color, .pick = pick},
        {.xyz = to,   .color = color, .pick = pick},
    };
    push(list, MD_GL_STICKS, v, 2, (const float[2]){MD_MAX(radius_from, 0.0f), MD_MAX(radius_to, 0.0f)}, NULL);
}

void md_gl_list_arrow(md_gl_list_t* list, md_float3_t from, md_float3_t to, float shaft_radius, float head_radius, float head_length, uint32_t color, uint32_t pick) {
    const float length = md_float3_distance(from, to);
    if (!(length > 0.0f)) return;
    const float head = MD_CLAMP(head_length, 0.0f, length) / length;
    const md_float3_t neck = md_float3_lerp(to, from, head);
    if (head < 1.0f) md_gl_list_cone(list, from, neck, shaft_radius, shaft_radius, color, pick);
    if (head > 0.0f) md_gl_list_cone(list, neck, to, MD_MAX(head_radius, shaft_radius), 0.0f, color, pick);
}

static void upload(md_gl_list_t* list) {
    const size_t count = md_array_size(list->vertices);
    md_temp_scope_t temp = md_temp_begin_avoid(list->alloc);
    md_float3_t* xyz    = md_temp_alloc(temp, MD_MAX(count, 1) * sizeof(md_float3_t));
    md_float3_t* normal = md_temp_alloc(temp, MD_MAX(count, 1) * sizeof(md_float3_t));
    uint32_t*    color  = md_temp_alloc(temp, MD_MAX(count, 1) * sizeof(uint32_t));
    uint32_t*    pick   = md_temp_alloc(temp, MD_MAX(count, 1) * sizeof(uint32_t));
    for (size_t i = 0; i < count; ++i) {
        xyz[i]    = list->vertices[i].xyz;
        normal[i] = list->vertices[i].normal;
        color[i]  = list->vertices[i].color;
        pick[i]   = list->vertices[i].pick;
    }
    md_gl_points_set_xyz(&list->points, xyz, count, NULL, false);
    md_gl_points_set_radius(&list->points, list->radii, count);
    md_gl_buffer_set(&list->points.color, MD_GL_RGBA8, count, color);
    md_gl_buffer_set(&list->points.pick,  MD_GL_U32,   count, pick);
    md_gl_buffer_set(&list->normals,      MD_GL_F32X3, count, normal);
    md_temp_end(temp);
    list->uploaded = true;
}

size_t md_gl_list_batch_count(const md_gl_list_t* list) {
    MD_ASSERT(list);
    return md_array_size(list->runs);
}

size_t md_gl_list_batches(md_gl_batch_t* out, size_t cap, md_gl_list_t* list) {
    MD_ASSERT(out || cap == 0);
    MD_ASSERT(list);
    const size_t count = MD_MIN(md_gl_list_batch_count(list), cap);
    if (count == 0) return 0;
    if (!list->uploaded) upload(list);

    static const md_gl_stick_style_t cone = {MD_GL_STICK_CONE, 1.0f, 0.0f, 0.0f};
    for (size_t i = 0; i < count; ++i) {
        const md_gl_run_t run = list->runs[i];
        const uint32_t per = vertices_per(run.kind);
        md_gl_batch_t batch = {
            .kind       = run.kind,
            .first      = run.first / per,
            .count      = run.count / per,
            .points     = list->points,
            .pick_prims = UINT32_MAX,
        };
        switch (run.kind) {
        case MD_GL_SPHERES:   batch.spheres.scale = 1.0f; break;
        case MD_GL_STICKS:    batch.sticks = (md_gl_sticks_t){ .styles = { cone }, .style_count = 1, .radius = 1.0f }; break;
        case MD_GL_TRIANGLES: batch.triangles.normal = list->normals; break;
        default:              batch.lines.width = list->line_width > 0.0f ? list->line_width : 1.0f; break;
        }
        out[i] = batch;
    }
    return count;
}
