#include <md_gl.h>
#include <md_gl_gbuffer.h>
#include <md_gl_util.h>

#include <core/md_common.h>
#include <core/md_compiler.h>
#include <core/md_log.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_geom.h>
#include <core/md_hash.h>
#include <core/md_os.h>
#include <core/md_unitcell.h>
#include <core/md_vec_math.h>

#include <md_ses.h>

#include <float.h>      // FLT_MAX
#include <math.h>
#include <stddef.h>     // offsetof
#include <stdio.h>      // snprintf
#include <string.h>     // strcmp

#include <md_gl_api.h>

// Baked shaders
#include <gl_shaders.inl>

// The low tier (md_gl.h): primitives over points in buffers, and nothing of molecules.
//
//   - Everything is fetched by the shaders from buffer textures, by index: there are no vertex attributes.
//   - All but the splines are quads, most of them raycast (src/shaders/gl/*.vert, *.frag). An instance of a draw is a block of
//     them, BLOCK quads from one static index buffer. Splines are meshes, an instance per control point, from static
//     index buffers per level of detail.
//   - A draw gathers what it needs of all its batches on the CPU first, the copies in view, the lists of blocks and the
//     uniforms, uploads each of these whole, once, and then only binds and draws. A buffer which is written between draws
//     is one the draws queued before still read: some drivers wait for those (Apple documents this of its GL).

// ### CONSTANTS ###

// Primitives are drawn, and found to be of a subset, this many at a time (common_vert.glsl)
#define BLOCK 128

// Resolution of the splines, at the finest level of detail
#define SPLINE_SEGMENTS          12     // Along the curve, per control point (even)
#define SPLINE_PROFILE_COUNT     16     // Vertices around a cartoon and a tube (even)
#define SPLINE_RIBBON_FACE_COUNT 4      // Segments across the wide faces of a ribbon

// Levels of detail, each halves the resolution of the previous (or less, the segments must divide the finest level). A chain
// gets the coarsest whose segments are at most SPLINE_LOD_PIXELS long where it is closest to the camera.
#define SPLINE_LOD_COUNT  3
#define SPLINE_LOD_PIXELS 2.5f
#define SPLINE_LOD_CULLED 0xFF
// The distance between control points (Ångström): that of the CA of a protein
#define SPLINE_POINT_DISTANCE 3.8f
// How far a spline may reach beyond its control points (Ångström): one through them (MD_GL_SPLINE_THROUGH) overshoots a
// little where it bends
#define SPLINE_SLACK 1.0f

// A relation between neighbouring orientations is kept until the angle between them under it exceeds 90 degrees + this
#define SPLINE_HYSTERESIS_DEG 40.0f

// A control point and a ring of a spline, as the passes which compute them write them (spline_*.vert)
#define SPLINE_POINT_TEXELS 3           // U32X4
#define SPLINE_RING_TEXELS  3           // U32X4

// Texture units, the same in every program: set when it is linked
enum {
    UNIT_POINT_XYZ = 0,
    UNIT_POINT_VELOCITY,
    UNIT_POINT_RADIUS,
    UNIT_POINT_COLOR,
    UNIT_POINT_FLAGS,
    UNIT_POINT_VISIBLE,
    UNIT_POINT_PICK,
    UNIT_POINT_SOURCE,
    UNIT_INSTANCES,
    UNIT_BLOCKS,
    UNIT_PRIM,                          // Three, of what the primitives of the kind are made of
    UNIT_NORMAL = UNIT_PRIM + 3,
    UNIT_COUNT,
};
MD_STATIC_ASSERT(UNIT_COUNT <= MD_GL_MARKS_DEPTH_UNIT, "The depth of the scene is on a unit of its own, for the marks");

static const struct {
    const char* name;
    uint32_t    unit;
} samplers[] = {
    {"u_point_xyz",         UNIT_POINT_XYZ},
    {"u_point_velocity",    UNIT_POINT_VELOCITY},
    {"u_point_radius",      UNIT_POINT_RADIUS},
    {"u_point_color",       UNIT_POINT_COLOR},
    {"u_point_flags",       UNIT_POINT_FLAGS},
    {"u_point_visible",     UNIT_POINT_VISIBLE},
    {"u_point_pick",        UNIT_POINT_PICK},
    {"u_point_source",      UNIT_POINT_SOURCE},
    {"u_instances",         UNIT_INSTANCES},
    {"u_blocks",            UNIT_BLOCKS},
    {"u_index",             UNIT_PRIM + 0},
    {"u_stick_style",       UNIT_PRIM + 1},
    {"u_stick_ref",         UNIT_PRIM + 2},
    {"u_polygons",          UNIT_PRIM + 0},
    {"u_ses_probes",        UNIT_PRIM + 1},
    {"u_ses_near",          UNIT_PRIM + 2},
    {"u_spline_rings",      UNIT_PRIM + 0},
    {"u_spline_points",     UNIT_PRIM + 1},
    {"u_spline_neighbors",  UNIT_PRIM + 2},
    {"u_triangle_normal",   UNIT_NORMAL},
};

// ### UNIFORMS ###

enum {
    BINDING_FRAME = 0,
    BINDING_BATCH = 1,
};

// Frame and Batch of common.glsl
typedef struct {
    md_float4x4_t world_to_view;
    md_float4x4_t world_to_view_normal;
    md_float4x4_t world_to_clip;
    md_float4x4_t view_to_clip;
    md_float4x4_t view_to_world;
    md_float4x4_t prev_world_to_clip;
    md_float4x4_t curr_view_to_prev_clip;
    md_float4_t   jitter_uv;
    float         near_plane;
    float         pixel;
    float         view_scale;
    float         saturation;
} gl_frame_t;

typedef struct {
    uint32_t has;
    uint32_t prim_count;
    uint32_t block_count;
    int32_t  block_list;
    uint32_t pick_points;
    uint32_t pick_prims;
    float    max_d2;
    float    radius;
    float    spread;
    float    plate;
    float    end_radius;
    float    end_radius_scale;
    uint32_t color_mode;
    float    color_sharpness;
    uint32_t color_uniform;
    uint32_t first;
    float    scale[4];
    float    style[MD_GL_MAX_STICK_STYLES][4];
} gl_batch_t;

MD_STATIC_ASSERT(sizeof(gl_frame_t) == 7 * 64 + 32, "std140 layout of Frame");
MD_STATIC_ASSERT(offsetof(gl_batch_t, scale) == 64 && sizeof(gl_batch_t) == 80 + MD_GL_MAX_STICK_STYLES * 16, "std140 layout of Batch");

enum {
    HAS_VELOCITY = 1,
    HAS_RADIUS   = 2,
    HAS_COLOR    = 4,
    HAS_FLAGS    = 8,
    HAS_VISIBLE  = 16,
    HAS_PICK     = 32,
    HAS_INDEX    = 64,
    HAS_STYLE    = 128,
    HAS_NORMAL   = 256,
    HAS_SOURCE   = 512,
};

// ### CONTEXT ###

typedef struct {
    GLuint id;
    GLint  instance_base;
    // Of the splines
    GLint  run;
    GLint  mesh;
    GLint  rings;
} program_t;

enum {
    PROGRAM_SPHERE = 0,
    PROGRAM_STICK,
    PROGRAM_CIRCLE,
    PROGRAM_SLAB,
    PROGRAM_SADDLE,
    PROGRAM_PROBE,                      // Those which no other cuts into
    PROGRAM_PROBE_CUT,                  // And the others
    PROGRAM_LINE,
    PROGRAM_TRIANGLE,
    PROGRAM_SPLINE,                     // One per profile
    PROGRAM_COUNT = PROGRAM_SPLINE + 3,
};

// The mesh of a spline, per control point (spline.vert)
typedef struct {
    GLuint   index_buffer;      // u16
    uint32_t index_count;
    uint32_t segments;
    uint32_t profile_count;     // Vertices around the cross section
    uint32_t outline_count;     // Vertices around a cap
    uint32_t cap_detail;        // Face subdivisions of a ribbon, rings of the round cap of a tube
} spline_mesh_t;

static struct {
    program_t program[2][2][PROGRAM_COUNT];     // [into the marks][of an orthographic projection]
    GLuint vao;                 // Without attributes: core GL draws nothing without one
    bool   clip_control;        // There is glClipControl (GL 4.5): not on macOS
    GLuint quad_index;          // u16, BLOCK quads
    GLuint quad_index_capture;  // The first triangle of each
    GLuint uniform_buffer;      // Of the last draw: a gl_frame_t, then a gl_batch_t for each batch
    GLint  uniform_align;
    md_gl_buffer_t instances;   // Of the last draw, F32X4, INSTANCE_TEXELS each
    md_gl_buffer_t blocks;      // Of the last draw, U32
    md_gl_buffer_t none[2];     // Bound for what is absent, floats and integers: some drivers warn about (and slow down on) a
                                // sampler without a texture, whether it is read or not
    GLuint velocity;
    GLuint spline_extract;
    GLuint spline_orient;
    GLuint spline_subdivide;
    spline_mesh_t spline_mesh[3][SPLINE_LOD_COUNT];     // Per profile (md_gl_profile_t)
} ctx;

// ### BUFFERS ###

static const struct {
    GLenum   internal;
    uint32_t size;
} formats[] = {
    [MD_GL_F32]   = {GL_R32F,     4},
    [MD_GL_F32X3] = {GL_RGB32F,   12},
    [MD_GL_F32X4] = {GL_RGBA32F,  16},
    [MD_GL_U32]   = {GL_R32UI,    4},
    [MD_GL_U32X2] = {GL_RG32UI,   8},
    [MD_GL_U32X4] = {GL_RGBA32UI, 16},
    [MD_GL_U8]    = {GL_R8UI,     1},
    [MD_GL_RGBA8] = {GL_RGBA8,    4},
};

// The buffers without a context. The id of one is its place here and this bit, which no id of GL has: they count up from 1
#define MEMORY_BIT 0x80000000u

static struct {
    int                            depth;       // Of md_gl_memory_begin
    uint32_t                       used;        // Of buffers
    md_array(md_gl_buffer_data_t)  buffers;     // Of no count: free
} memory;

void md_gl_memory_begin(void) {
    memory.depth += 1;
}

void md_gl_memory_end(void) {
    MD_ASSERT(memory.depth > 0);
    memory.depth -= 1;
}

static void memory_free(uint32_t id) {
    md_gl_buffer_data_t* b = &memory.buffers[id & ~MEMORY_BIT];
    MD_ASSERT(b->count > 0);
    if (b->data) md_free(md_get_heap_allocator(), (void*)b->data, b->size);
    *b = (md_gl_buffer_data_t){0};
    memory.used -= 1;
    if (memory.used == 0) md_array_free(memory.buffers, md_get_heap_allocator());
}

// Id 0: a new one
static uint32_t memory_set(uint32_t id, md_gl_format_t format, size_t count, const void* data) {
    md_allocator_i* alloc = md_get_heap_allocator();
    const size_t size = count * formats[format].size;
    void* copy = NULL;
    if (data) {
        copy = md_alloc(alloc, size);
        md_memcpy(copy, data, size);
    }
    size_t i = id & ~MEMORY_BIT;
    if (id) {
        if (memory.buffers[i].data) md_free(alloc, (void*)memory.buffers[i].data, memory.buffers[i].size);
    } else {
        // As many are made and freed again, the first which is free is near
        for (i = 0; i < md_array_size(memory.buffers) && memory.buffers[i].count; ++i) {}
        if (i == md_array_size(memory.buffers)) md_array_push(memory.buffers, (md_gl_buffer_data_t){0}, alloc);
        memory.used += 1;
    }
    memory.buffers[i] = (md_gl_buffer_data_t){ .data = copy, .size = size, .format = format, .count = (uint32_t)count };
    return (uint32_t)i | MEMORY_BIT;
}

bool md_gl_buffer_data(md_gl_buffer_data_t* out_data, md_gl_buffer_t buffer) {
    MD_ASSERT(out_data);
    *out_data = (md_gl_buffer_data_t){0};
    if (!(buffer.id & MEMORY_BIT)) return false;
    *out_data = memory.buffers[buffer.id & ~MEMORY_BIT];
    return true;
}

void md_gl_buffer_free(md_gl_buffer_t* buffer) {
    if (buffer->id & MEMORY_BIT) {
        memory_free(buffer->id);
        *buffer = (md_gl_buffer_t){0};
        return;
    }
    if (buffer->tex) glDeleteTextures(1, &buffer->tex);
    if (buffer->id)  glDeleteBuffers(1, &buffer->id);
    *buffer = (md_gl_buffer_t){0};
}

void md_gl_buffer_set(md_gl_buffer_t* buffer, md_gl_format_t format, size_t count, const void* data) {
    MD_ASSERT(buffer);
    MD_ASSERT(MD_GL_F32 <= format && format <= MD_GL_RGBA8);
    if (count == 0) {
        md_gl_buffer_free(buffer);
        return;
    }
    if (buffer->id ? (buffer->id & MEMORY_BIT) != 0 : memory.depth > 0) {
        *buffer = (md_gl_buffer_t){ .id = memory_set(buffer->id, format, count, data), .count = (uint32_t)count };
        return;
    }
    // One that is set more than once is likely to be again
    const GLenum usage = !data ? GL_DYNAMIC_COPY : buffer->id ? GL_DYNAMIC_DRAW : GL_STATIC_DRAW;
    if (!buffer->id) {
        glGenBuffers(1, &buffer->id);
        glGenTextures(1, &buffer->tex);
    }
    glBindBuffer(GL_TEXTURE_BUFFER, buffer->id);
    glBufferData(GL_TEXTURE_BUFFER, (GLsizeiptr)(count * formats[format].size), data, usage);
    glBindBuffer(GL_TEXTURE_BUFFER, 0);

    glBindTexture(GL_TEXTURE_BUFFER, buffer->tex);
    glTexBuffer(GL_TEXTURE_BUFFER, formats[format].internal, buffer->id);
    glBindTexture(GL_TEXTURE_BUFFER, 0);

    buffer->count = (uint32_t)count;
}

// The texture of a buffer, or of an empty one of its type, on a unit
static void unit_bind(uint32_t unit, md_gl_buffer_t buffer, bool integer) {
    glActiveTexture(GL_TEXTURE0 + unit);
    glBindTexture(GL_TEXTURE_BUFFER, buffer.tex ? buffer.tex : ctx.none[integer].tex);
}

// Leaves the first of them active
static void units_unbind(uint32_t count) {
    while (count-- > 0) {
        glActiveTexture(GL_TEXTURE0 + count);
        glBindTexture(GL_TEXTURE_BUFFER, 0);
    }
}

// ### CAPTURE ###

// What the vertex shaders write, by transform feedback: of a quad all of it is the same in its vertices, but the position, so that
// one of its triangles tells it
#define CAPTURE_EXTENT 1.0e6f       // Of the view everything is in, from the origin

typedef struct { float clip[4]; float sphere[4]; float color[4]; } capture_sphere_t;
typedef struct { float clip[4]; float pa[3], pb[3]; float radius; int32_t shape; float side[3]; float sub[2]; uint32_t dash_count; float dash[4]; float color[2][4]; } capture_stick_t;
typedef struct { float clip[4]; float center[3], normal[3], tangent[3]; float radii[2]; uint32_t count, dashes; uint32_t color[8]; } capture_circle_t;
typedef struct { float clip[4]; float center[3], normal[3], tangent[3]; float corner[8][2]; uint32_t count; float color[4]; } capture_slab_t;
typedef struct { float clip[4]; float pos[3]; float color[4]; } capture_vertex_t;

static const struct {
    size_t      size;               // Of a vertex, 0: not captured
    const char* varyings[MD_GL_PROGRAM_MAX_VARYINGS];
} capture_layout[] = {
    [MD_GL_SPHERES]   = {sizeof(capture_sphere_t), {"gl_Position", "vf_view_sphere", "vf_color"}},
    [MD_GL_STICKS]    = {sizeof(capture_stick_t),  {"gl_Position", "vf_pa", "vf_pb", "vf_radius", "vf_shape", "vf_side", "vf_sub", "vf_dash_count", "vf_dash", "vf_color"}},
    [MD_GL_CIRCLES]   = {sizeof(capture_circle_t), {"gl_Position", "vf_center", "vf_normal", "vf_tangent", "vf_radii", "vf_count", "vf_dashes", "vf_color"}},
    [MD_GL_SLABS]     = {sizeof(capture_slab_t),   {"gl_Position", "vf_center", "vf_normal", "vf_tangent", "vf_corner", "vf_count", "vf_color"}},
    [MD_GL_SPLINES]   = {sizeof(capture_vertex_t), {"gl_Position", "vf_view_coord", "vf_color"}},
    [MD_GL_LINES]     = {0},
    [MD_GL_TRIANGLES] = {sizeof(capture_vertex_t), {"gl_Position", "vf_view_coord", "vf_color"}},
    [MD_GL_SADDLES]   = {0},
    [MD_GL_PROBES]    = {0},
};

#define CAPTURE_BYTES (64u << 20)   // Read back at a time, about
#define CAPTURE_PARTS 8             // It is read in, on a thread each,
#define CAPTURE_PART_BYTES (1u << 20)   // which are not less than this

// A draw, its vertices in a buffer
typedef struct {
    md_gl_batch_t batch;
    GLuint buffer;
    size_t buffer_size;
    size_t vertices;
    const char* data;               // While it is mapped
    size_t ends[CAPTURE_PARTS];     // How many solids each of the parts it is read in has with those of this
} capture_draw_t;

// The solids of a part of it
typedef struct {
    size_t beg, end;                // Bytes of all draws, one after the other
    md_gl_solid_t* solids;
    size_t count, capacity;
} capture_part_t;

static struct {
    bool active;                    // Else draws
    md_gl_capture_desc_t desc;
    md_gl_capture_info_t info;
    capture_draw_t* draws;          // Not read yet. Those there is room for keep their buffers
    size_t draw_count, draw_capacity;
    capture_part_t parts[CAPTURE_PARTS];
} capture;

static MD_THREAD_LOCAL capture_part_t* capture_part;    // Of the thread

static void capture_push(md_gl_solid_t solid) {
    capture_part_t* part = capture_part;
    if (part->count == part->capacity) {
        const size_t capacity = MD_MAX(2 * part->capacity, 1024);
        part->solids   = md_realloc(md_get_heap_allocator(), part->solids, part->capacity * sizeof(md_gl_solid_t), capacity * sizeof(md_gl_solid_t));
        part->capacity = capacity;
    }
    part->solids[part->count++] = solid;
}

static uint32_t capture_color(const float c[4]) {
    uint32_t rgba = 0;
    for (int i = 0; i < 4; ++i) rgba |= (uint32_t)(MD_CLAMP(c[i], 0.0f, 1.0f) * 255.0f + 0.5f) << (8 * i);
    return rgba;
}

static void capture_sphere(md_float3_t p, float radius, uint32_t color) {
    if (!(radius > 0.0f)) return;
    capture_push((md_gl_solid_t){.p0 = {p.x, p.y, p.z}, .radius = radius, .p1 = {p.x, p.y, p.z}, .color0 = color, .p2 = {p.x, p.y, p.z}, .color1 = color});
}

static void capture_capsule(md_float3_t a, md_float3_t b, float radius, uint32_t color_a, uint32_t color_b) {
    if (!(radius > 0.0f)) return;
    const md_float3_t d = md_float3_sub(b, a);
    if (md_float3_dot(d, d) < 1.0e-10f) {
        capture_sphere(a, radius, color_a);
        return;
    }
    capture_push((md_gl_solid_t){.p0 = {a.x, a.y, a.z}, .radius = -radius, .p1 = {b.x, b.y, b.z}, .color0 = color_a, .p2 = {b.x, b.y, b.z}, .color1 = color_b});
}

static void capture_triangle(md_float3_t a, md_float3_t b, md_float3_t c, uint32_t color) {
    const md_float3_t n = md_float3_cross(md_float3_sub(b, a), md_float3_sub(c, a));
    if (!(md_float3_dot(n, n) > 1.0e-14f)) return;
    capture_push((md_gl_solid_t){.p0 = {a.x, a.y, a.z}, .p1 = {b.x, b.y, b.z}, .color0 = color, .p2 = {c.x, c.y, c.z}, .color1 = color});
}

static md_float3_t capture_along(md_float3_t a, md_float3_t d, float t) {
    return md_float3_add(a, md_float3_mul1(d, t));
}

// The shapes of stick.vert. Ends that are flat become round, of the same reach
static void capture_stick(const capture_stick_t* s) {
    enum { ROUND, CYLINDER, DOUBLE, TRIPLE, PARTNER, GAP, CONE, DASHED };
    const md_float3_t pa = md_float3_load(s->pa), pb = md_float3_load(s->pb), d = md_float3_sub(pb, pa);
    const uint32_t ca = capture_color(s->color[0]), cb = capture_color(s->color[1]);

    switch (s->shape) {
    case ROUND:
        capture_capsule(pa, pb, s->radius, ca, cb);
        return;
    case DOUBLE:
    case TRIPLE: {
        const md_float3_t o = md_float3_mul1(md_float3_load(s->side), s->sub[0]);
        capture_capsule(md_float3_sub(pa, o), md_float3_sub(pb, o), s->sub[1], ca, cb);
        capture_capsule(md_float3_add(pa, o), md_float3_add(pb, o), s->sub[1], ca, cb);
        if (s->shape == TRIPLE) capture_capsule(pa, pb, s->sub[1], ca, cb);
        capture_sphere(pa, s->radius, ca);
        capture_sphere(pb, s->radius, cb);
        return;
    }
    case CONE: {        // Roughly: in steps
        const int n = 12;
        for (int i = 0; i < n; ++i) {
            const float t = ((float)i + 0.5f) / (float)n, half = 0.5f / (float)n;
            capture_capsule(capture_along(pa, d, t - half), capture_along(pa, d, t + half), s->sub[0] + (s->sub[1] - s->sub[0]) * t, t < 0.5f ? ca : cb, t < 0.5f ? ca : cb);
        }
        return;
    }
    default: break;
    }

    // Dashes, one for all of it where it is solid
    if (s->shape == DASHED) {
        capture_sphere(pa, s->radius, ca);
        capture_sphere(pb, s->radius, cb);
    }
    const float radius = s->dash[0], fill = s->dash[1], beg = s->dash[2], end = 1.0f - s->dash[3];
    const float length = md_float3_length(d);
    if (s->dash_count == 0 || s->dash_count > 4096 || !(length > 0.0f)) return;
    const float period = (end - beg) / ((float)s->dash_count - 1.0f + fill);
    const float inset  = MD_MIN(radius / length, 0.45f * period * fill);
    for (uint32_t i = 0; i < s->dash_count; ++i) {
        const float t0 = beg + (float)i * period + inset;
        const float t1 = beg + (float)i * period + period * fill - inset;
        const uint32_t c = t0 + t1 < 1.0f ? ca : cb;
        const bool solid = s->dash_count == 1;
        capture_capsule(capture_along(pa, d, t0), capture_along(pa, d, t1), radius, solid ? ca : c, solid ? cb : c);
    }
}

// A torus as a ring of capsules
static void capture_circle(const capture_circle_t* s) {
    if (s->count == 0 || s->count > 8 || s->dashes > 8) return;
    const md_float3_t c = md_float3_load(s->center), x = md_float3_load(s->tangent), y = md_float3_cross(md_float3_load(s->normal), x);
    const uint32_t n    = s->dashes ? s->count * s->dashes : 18;
    const float    step = 2.0f * (float)MD_PI / (float)n;
    const float    half = s->dashes ? 0.25f : 0.5f;
    for (uint32_t i = 0; i < n; ++i) {
        const float a0 = ((float)i + 0.5f - half) * step, a1 = ((float)i + 0.5f + half) * step;
        const uint32_t color = s->color[(i * s->count) / n];
        capture_capsule(md_float3_add(c, md_float3_mul1(md_float3_add(md_float3_mul1(x, cosf(a0)), md_float3_mul1(y, sinf(a0))), s->radii[0])),
                        md_float3_add(c, md_float3_mul1(md_float3_add(md_float3_mul1(x, cosf(a1)), md_float3_mul1(y, sinf(a1))), s->radii[0])), s->radii[1], color, color);
    }
}

// The rim as capsules, the plate as its two faces
static void capture_slab(const capture_slab_t* s, const md_gl_batch_t* batch) {
    if (s->count < 2 || s->count > 8) return;
    const md_float3_t c = md_float3_load(s->center), z = md_float3_load(s->normal), x = md_float3_load(s->tangent), y = md_float3_cross(z, x);
    const uint32_t color = capture_color(s->color);
    const float radius = batch->slabs.radius;
    const md_float3_t up = md_float3_mul1(z, radius * MD_CLAMP(batch->slabs.plate, 0.0f, 1.0f));
    md_float3_t p[8];
    for (uint32_t i = 0; i < s->count; ++i) {
        p[i] = md_float3_add(c, md_float3_add(md_float3_mul1(x, s->corner[i][0]), md_float3_mul1(y, s->corner[i][1])));
    }
    for (uint32_t i = 0; i < (s->count == 2 ? 1 : s->count); ++i) {
        capture_capsule(p[i], p[(i + 1) % s->count], radius, color, color);
    }
    for (uint32_t i = 1; i + 1 < s->count; ++i) {
        capture_triangle(md_float3_add(p[0], up), md_float3_add(p[i], up), md_float3_add(p[i + 1], up), color);
        capture_triangle(md_float3_sub(p[0], up), md_float3_sub(p[i], up), md_float3_sub(p[i + 1], up), color);
    }
}

// Not shown: cull() of common_vert.glsl. Everything else is inside the view
static bool capture_culled(const float clip[4]) {
    return clip[0] == 2.0f && clip[1] == 2.0f && clip[2] == 2.0f;
}

static void capture_read(const md_gl_batch_t* batch, const char* data, size_t vertices) {
    const size_t size = capture_layout[batch->kind].size;
    if (batch->kind == MD_GL_SPLINES || batch->kind == MD_GL_TRIANGLES) {
        const capture_vertex_t* v = (const capture_vertex_t*)data;
        for (size_t i = 0; i + 2 < vertices; i += 3) {
            if (capture_culled(v[i].clip)) continue;
            float color[4];
            for (int k = 0; k < 4; ++k) color[k] = (v[i].color[k] + v[i + 1].color[k] + v[i + 2].color[k]) / 3.0f;
            capture_triangle(md_float3_load(v[i].pos), md_float3_load(v[i + 1].pos), md_float3_load(v[i + 2].pos), capture_color(color));
        }
        return;
    }
    for (size_t i = 0; i < vertices; i += 3) {
        const char* v = data + i * size;
        if (capture_culled((const float*)v)) continue;
        switch (batch->kind) {
        case MD_GL_SPHERES: { const capture_sphere_t* s = (const capture_sphere_t*)v; capture_sphere(md_float3_load(s->sphere), s->sphere[3], capture_color(s->color)); break; }
        case MD_GL_STICKS:  capture_stick((const capture_stick_t*)v); break;
        case MD_GL_CIRCLES: capture_circle((const capture_circle_t*)v); break;
        case MD_GL_SLABS:   capture_slab((const capture_slab_t*)v, batch); break;
        default: break;
        }
    }
}

static void capture_read_part(void* data) {
    capture_part_t* part = (capture_part_t*)data;
    capture_part = part;
    size_t first = 0;
    for (size_t i = 0; i < capture.draw_count; ++i) {
        capture_draw_t* draw = &capture.draws[i];
        // By whole triangles: those which begin in it
        const size_t size = 3 * capture_layout[draw->batch.kind].size, count = draw->vertices / 3;
        const size_t beg = part->beg > first ? MD_DIV_UP(part->beg - first, size) : 0;
        const size_t end = part->end > first ? MD_MIN(MD_DIV_UP(part->end - first, size), count) : 0;
        if (draw->data && beg < end) capture_read(&draw->batch, draw->data + beg * size, 3 * (end - beg));
        draw->ends[part - capture.parts] = part->count;
        first += count * size;
    }
    capture_part = NULL;
}

// Whether a batch is given once, with its copies
static bool capture_once(const md_gl_batch_t* batch) {
    return capture.active && capture.desc.copies && batch->copies.transforms && batch->copies.count > 1;
}

// Those of a part, by the copies they are in
static void capture_give_part(size_t p) {
    const capture_part_t* part = &capture.parts[p];
    size_t given = 0;
    for (size_t i = 0; i < capture.draw_count; ++i) {
        const md_gl_copies_t* copies = &capture.draws[i].batch.copies;
        const md_gl_copies_t* next   = i + 1 < capture.draw_count ? &capture.draws[i + 1].batch.copies : NULL;
        const size_t end = capture.draws[i].ends[p];
        if (next && next->transforms == copies->transforms && next->count == copies->count) continue;
        if (end > given) capture.desc.fn(capture.desc.user, part->solids + given, end - given, copies->count ? copies : NULL);
        given = end;
    }
}

// The solids of the draws there are, in the order of these
static void capture_give(void) {
    size_t bytes = 0;
    for (size_t i = 0; i < capture.draw_count; ++i) {
        capture_draw_t* draw = &capture.draws[i];
        const size_t size = draw->vertices * capture_layout[draw->batch.kind].size;
        glBindBuffer(GL_TRANSFORM_FEEDBACK_BUFFER, draw->buffer);
        draw->data = size ? glMapBufferRange(GL_TRANSFORM_FEEDBACK_BUFFER, 0, (GLsizeiptr)size, GL_MAP_READ_BIT) : NULL;
        if (size && !draw->data) MD_LOG_ERROR("Could not read back what was captured (%zu vertices)", draw->vertices);
        bytes += size;
    }

    const size_t parts = MD_CLAMP(bytes / CAPTURE_PART_BYTES, 1, CAPTURE_PARTS);
    md_thread_t* threads[CAPTURE_PARTS] = {0};
    for (size_t i = 0; i < parts; ++i) {
        capture_part_t* part = &capture.parts[i];
        part->beg   = bytes / parts * i;
        part->end   = i + 1 < parts ? bytes / parts * (i + 1) : bytes;
        part->count = 0;
        if (i > 0) threads[i] = md_thread_create(capture_read_part, part);
    }
    capture_read_part(&capture.parts[0]);
    for (size_t i = 0; i < parts; ++i) {
        capture_part_t* part = &capture.parts[i];
        if (threads[i]) md_thread_join(threads[i]); else if (i > 0) capture_read_part(part);
        capture_give_part(i);
    }

    for (size_t i = 0; i < capture.draw_count; ++i) {
        if (!capture.draws[i].data) continue;
        glBindBuffer(GL_TRANSFORM_FEEDBACK_BUFFER, capture.draws[i].buffer);
        glUnmapBuffer(GL_TRANSFORM_FEEDBACK_BUFFER);
        capture.draws[i].data = NULL;
    }
    glBindBuffer(GL_TRANSFORM_FEEDBACK_BUFFER, 0);
    capture.draw_count = 0;
}

static void capture_free(void) {
    for (size_t i = 0; i < capture.draw_capacity; ++i) {
        if (capture.draws[i].buffer) glDeleteBuffers(1, &capture.draws[i].buffer);
    }
    if (capture.draws) md_free(md_get_heap_allocator(), capture.draws, capture.draw_capacity * sizeof(capture_draw_t));
    capture.draws = NULL;
    capture.draw_count = capture.draw_capacity = 0;
    for (size_t i = 0; i < CAPTURE_PARTS; ++i) {
        capture_part_t* part = &capture.parts[i];
        if (part->solids) md_free(md_get_heap_allocator(), part->solids, part->capacity * sizeof(md_gl_solid_t));
        *part = (capture_part_t){0};
    }
}

// The instanced draw of the bound indices, its vertices read back rather than drawn
static void capture_solids(const md_gl_batch_t* batch, uint32_t index_count, uint32_t instances) {
    const size_t vertices = (size_t)index_count * instances, size = vertices * capture_layout[batch->kind].size;
    if (size == 0) return;
    capture.info.count += vertices / 3;
    if (!capture.desc.fn) return;
    if (capture.draw_count == capture.draw_capacity) {
        const size_t capacity = MD_MAX(2 * capture.draw_capacity, 8);
        capture.draws = md_realloc(md_get_heap_allocator(), capture.draws, capture.draw_capacity * sizeof(capture_draw_t), capacity * sizeof(capture_draw_t));
        md_memset(capture.draws + capture.draw_capacity, 0, (capacity - capture.draw_capacity) * sizeof(capture_draw_t));
        capture.draw_capacity = capacity;
    }
    capture_draw_t* draw = &capture.draws[capture.draw_count++];
    draw->batch    = *batch;
    if (!capture_once(batch)) draw->batch.copies = (md_gl_copies_t){0};
    draw->vertices = vertices;
    if (!draw->buffer) glGenBuffers(1, &draw->buffer);
    glBindBuffer(GL_TRANSFORM_FEEDBACK_BUFFER, draw->buffer);
    if (size > draw->buffer_size) {
        draw->buffer_size = size;
        glBufferData(GL_TRANSFORM_FEEDBACK_BUFFER, (GLsizeiptr)size, NULL, GL_STREAM_READ);
    }
    glBindBufferBase(GL_TRANSFORM_FEEDBACK_BUFFER, 0, draw->buffer);
    glEnable(GL_RASTERIZER_DISCARD);
    glBeginTransformFeedback(GL_TRIANGLES);
    glDrawElementsInstanced(GL_TRIANGLES, (GLsizei)index_count, GL_UNSIGNED_SHORT, 0, (GLsizei)instances);
    glEndTransformFeedback();
    glDisable(GL_RASTERIZER_DISCARD);
    glBindBufferBase(GL_TRANSFORM_FEEDBACK_BUFFER, 0, 0);
    if (!capture.desc.later) capture_give();
}

void md_gl_capture_begin(const md_gl_capture_desc_t* desc) {
    MD_ASSERT(desc && !capture.active);
    capture.active = true;
    capture.desc = *desc;
    capture.info = (md_gl_capture_info_t){0};
    capture.draw_count = 0;
}

bool md_gl_capturing(void) {
    return capture.active;
}

md_gl_capture_info_t md_gl_capture_end(void) {
    MD_ASSERT(capture.active);
    capture.active = false;
    // What is read later comes in every frame, with the same buffers
    if (capture.desc.fn && !capture.desc.later) capture_free();
    return capture.info;
}

void md_gl_capture_read(void) {
    MD_ASSERT(!capture.active);
    if (capture.draw_count > 0) capture_give();
}

// ### PROGRAMS ###

static void program_set_unit(GLuint program, const char* name, uint32_t unit) {
    const GLint loc = glGetUniformLocation(program, name);
    if (loc != -1) glUniform1i(loc, (GLint)unit);
}

// The varyings of a program are as long as the struct they are read back as
static bool capture_layout_valid(GLuint program, md_gl_prim_t kind) {
    GLint count = 0;
    glGetProgramiv(program, GL_TRANSFORM_FEEDBACK_VARYINGS, &count);
    size_t size = 0;
    for (GLint i = 0; i < count; ++i) {
        char    name[64];
        GLsizei length = 0;
        GLenum  type = 0;
        glGetTransformFeedbackVarying(program, (GLuint)i, sizeof(name), NULL, &length, &type, name);
        const uint32_t components = type == GL_FLOAT_VEC4 || type == GL_UNSIGNED_INT_VEC4 ? 4 : type == GL_FLOAT_VEC3 ? 3 : type == GL_FLOAT_VEC2 ? 2 : 1;
        size += (size_t)length * components * 4;
    }
    return size == capture_layout[kind].size;
}

static bool program_create(program_t* program, uint32_t kind, bool ortho, bool marks) {
    static const char* names[PROGRAM_COUNT] = {"sphere", "stick", "circle", "slab", "saddle", "probe", "probe (cut)", "line", "triangle", "cartoon", "ribbon", "tube"};
    const bool spline  = kind >= PROGRAM_SPLINE;
    const bool raycast = kind <= PROGRAM_PROBE_CUT;
    const bool polygon = kind == PROGRAM_CIRCLE || kind == PROGRAM_SLAB;
    const bool ses     = kind == PROGRAM_SADDLE || kind == PROGRAM_PROBE || kind == PROGRAM_PROBE_CUT;

    md_str_t vert, frag;
    switch (kind) {
    case PROGRAM_SPHERE:   vert = MD_GL_SRC(sphere_vert);   frag = MD_GL_SRC(sphere_frag);  break;
    case PROGRAM_STICK:    vert = MD_GL_SRC(stick_vert);    frag = MD_GL_SRC(stick_frag);   break;
    case PROGRAM_CIRCLE:   vert = MD_GL_SRC(circle_vert);   frag = MD_GL_SRC(circle_frag);  break;
    case PROGRAM_SLAB:     vert = MD_GL_SRC(slab_vert);     frag = MD_GL_SRC(slab_frag);    break;
    case PROGRAM_SADDLE:   vert = MD_GL_SRC(saddle_vert);   frag = MD_GL_SRC(saddle_frag);  break;
    case PROGRAM_PROBE:
    case PROGRAM_PROBE_CUT: vert = MD_GL_SRC(probe_vert);   frag = MD_GL_SRC(probe_frag);   break;
    case PROGRAM_LINE:     vert = MD_GL_SRC(line_vert);     frag = MD_GL_SRC(surface_frag); break;
    case PROGRAM_TRIANGLE: vert = MD_GL_SRC(triangle_vert); frag = MD_GL_SRC(surface_frag); break;
    default:               vert = MD_GL_SRC(spline_vert);   frag = MD_GL_SRC(surface_frag); break;
    }

    char defines[320];
    const int len = snprintf(defines, sizeof(defines), "#define ORTHO %d\n#define RAYCAST %d\n#define PROFILE %d\n#define MARKS %d\n#define CLIP_CONTROL %d\n#define CUT %d\n"
                             "#define FLAG_HIGHLIGHTED %du\n#define FLAG_SELECTED %du\n#define FLAG_DIMMED %du\n#define FLAG_GROUP_SHIFT %du\n",
                             (int)ortho, (int)raycast, spline ? (int)(kind - PROGRAM_SPLINE) : 0, (int)marks, (int)ctx.clip_control, (int)(kind == PROGRAM_PROBE_CUT),
                             MD_GL_FLAG_HIGHLIGHTED, MD_GL_FLAG_SELECTED, MD_GL_FLAG_DIMMED, MD_GL_FLAG_GROUP_SHIFT);
    const md_str_t head = {defines, (size_t)len};
    // What goes in front of the vertex shader, and of both
    md_str_t shared = MD_STR_LIT("\n"), both = MD_STR_LIT("\n");
    if (polygon) shared = MD_GL_SRC(polygon_glsl);
    if (kind == PROGRAM_SPHERE) shared = md_gl_sphere_bounds_glsl();
    if (ses) {
        shared = MD_GL_SRC(ses_glsl);
        both   = md_gl_ses_patch_glsl();
    }

    static const md_gl_prim_t prims[PROGRAM_COUNT] = {MD_GL_SPHERES, MD_GL_STICKS, MD_GL_CIRCLES, MD_GL_SLABS, MD_GL_SADDLES, MD_GL_PROBES, MD_GL_PROBES, MD_GL_LINES, MD_GL_TRIANGLES, MD_GL_SPLINES, MD_GL_SPLINES, MD_GL_SPLINES};
    const md_gl_prim_t prim = prims[kind];
    const bool captures = ortho && !marks && capture_layout[prim].size > 0;     // md_gl_capture_begin

    md_gl_program_desc_t desc = {
        .name = names[kind],
        .vert = {head, MD_GL_SRC(common_glsl), MD_GL_SRC(common_vert_glsl), both, shared, vert},
        .frag = {head, MD_GL_SRC(common_glsl), marks ? MD_GL_SRC(marks_glsl) : md_gl_gbuffer_glsl(), MD_GL_SRC(common_frag_glsl), both, frag},
    };
    if (captures) md_memcpy(desc.varyings, capture_layout[prim].varyings, sizeof(desc.varyings));
    const GLuint id = md_gl_program_create(&desc);
    if (!id) return false;
    if (captures && !capture_layout_valid(id, prim)) {
        MD_LOG_ERROR("What the '%s' program gives is not what is read back", names[kind]);
        glDeleteProgram(id);
        return false;
    }

    *program = (program_t){
        .id            = id,
        .instance_base = glGetUniformLocation(id, "u_instance_base"),
        .run           = glGetUniformLocation(id, "u_run"),
        .mesh          = glGetUniformLocation(id, "u_mesh"),
        .rings         = glGetUniformLocation(id, "u_rings"),
    };

    const GLuint frame = glGetUniformBlockIndex(id, "Frame");
    const GLuint batch = glGetUniformBlockIndex(id, "Batch");
    if (frame != GL_INVALID_INDEX) glUniformBlockBinding(id, frame, BINDING_FRAME);
    if (batch != GL_INVALID_INDEX) glUniformBlockBinding(id, batch, BINDING_BATCH);

    glUseProgram(id);
    for (size_t i = 0; i < MD_COUNTOF(samplers); ++i) {
        program_set_unit(id, samplers[i].name, samplers[i].unit);
    }
    program_set_unit(id, "u_scene_depth", MD_GL_MARKS_DEPTH_UNIT);
    glUseProgram(0);
    return true;
}

// ### TRANSFORM FEEDBACK ###
//
// The passes which compute on the GPU: an array of points without attributes, which fetch what they need by gl_VertexID and
// write what they compute to a buffer.

static GLuint capture_program_create(const char* name, md_str_t src, const char* const varyings[], size_t varying_count) {
    md_gl_program_desc_t desc = {
        .name = name,
        .vert = {src},
        // Shades nothing, but has to be there: without one, the GL of macOS refuses the draw (GL_INVALID_OPERATION) while an
        // integer color buffer is bound, as the picking of the G-buffer is, even though the rasterizer is off
        .frag = {MD_STR_LIT("void main() {}\n")},
    };
    for (size_t i = 0; i < varying_count; ++i) {
        desc.varyings[i] = varyings[i];
    }
    return md_gl_program_create(&desc);
}

static void capture_begin(void) {
    glEnable(GL_RASTERIZER_DISCARD);
    glBindVertexArray(ctx.vao);
}

// A buffer the pass reads, its program in use
static void capture_source(GLuint program, const char* name, uint32_t unit, md_gl_buffer_t buffer) {
    unit_bind(unit, buffer, false);
    program_set_unit(program, name, unit);
}

static void capture_draw(md_gl_buffer_t dst, uint32_t vertex_count, uint32_t instance_count) {
    glBindBufferBase(GL_TRANSFORM_FEEDBACK_BUFFER, 0, dst.id);
    glBeginTransformFeedback(GL_POINTS);
    glDrawArraysInstanced(GL_POINTS, 0, (GLsizei)vertex_count, (GLsizei)instance_count);
    glEndTransformFeedback();
    glBindBufferBase(GL_TRANSFORM_FEEDBACK_BUFFER, 0, 0);
}

static void capture_end(uint32_t unit_count) {
    units_unbind(unit_count);
    glUseProgram(0);
    glBindVertexArray(0);
    glDisable(GL_RASTERIZER_DISCARD);
}

// ### SUBSETS ###

void md_gl_subset_free(md_gl_subset_t* subset) {
    MD_ASSERT(subset);
    if (subset->bits) {
        const size_t words = MD_DIV_UP(subset->count, 32);
        md_free(subset->alloc, subset->bits, words * sizeof(uint32_t));
        md_free(subset->alloc, subset->rank, words * sizeof(uint32_t));
    }
    md_gl_buffer_free(&subset->visible);
    *subset = (md_gl_subset_t){0};
}

// Of count points with none in it yet
static void subset_begin(md_gl_subset_t* subset, size_t count, md_allocator_i* alloc) {
    MD_ASSERT(subset);
    MD_ASSERT(alloc);
    const size_t words = MD_DIV_UP(count, 32);
    if (subset->count != count || subset->alloc != alloc) {
        md_gl_subset_free(subset);
        subset->alloc = alloc;
        subset->count = (uint32_t)count;
        if (words) {
            subset->bits = md_alloc(alloc, words * sizeof(uint32_t));
            subset->rank = md_alloc(alloc, words * sizeof(uint32_t));
        }
    }
    if (words) md_memset(subset->bits, 0, words * sizeof(uint32_t));
    md_memset(subset->box, 0, sizeof(subset->box));
}

static inline void subset_add(md_gl_subset_t* subset, uint32_t i) {
    subset->bits[i >> 5] |= 1u << (i & 31);
}

static void subset_end(md_gl_subset_t* subset) {
    const size_t words = MD_DIV_UP(subset->count, 32);
    subset->size = 0;
    for (size_t i = 0; i < words; ++i) {
        subset->rank[i] = subset->size;
        subset->size += md_popcnt32(subset->bits[i]);
    }
}

static void subset_upload(md_gl_subset_t* subset) {
    md_gl_buffer_set(&subset->visible, MD_GL_U32, MD_DIV_UP(subset->count, 32), subset->bits);
}

static inline bool subset_has(const md_gl_subset_t* subset, uint32_t i) {
    return i < subset->count && (subset->bits[i >> 5] >> (i & 31)) & 1;
}

// How many of its points come before i
static inline uint32_t subset_rank(const md_gl_subset_t* subset, uint32_t i) {
    if (i >= subset->count) return subset->size;
    return subset->rank[i >> 5] + md_popcnt32(subset->bits[i >> 5] & ((1u << (i & 31)) - 1));
}

// Whether one of [lo, hi] is in it
static inline bool subset_any(const md_gl_subset_t* subset, uint32_t lo, uint32_t hi) {
    return subset_rank(subset, lo) < subset_rank(subset, hi + 1);
}

void md_gl_subset_set(md_gl_subset_t* subset, const uint32_t* points, size_t size, size_t count, struct md_allocator_i* alloc) {
    subset_begin(subset, count, alloc);
    for (size_t i = 0; i < size; ++i) {
        if (points[i] < count) subset_add(subset, points[i]);
    }
    subset_end(subset);
    subset_upload(subset);
}

void md_gl_subset_set_mapped(md_gl_subset_t* subset, const uint32_t* source_point, const md_gl_subset_t* source, size_t count, struct md_allocator_i* alloc) {
    MD_ASSERT(source);
    subset_begin(subset, count, alloc);
    for (size_t i = 0; i < count; ++i) {
        if (subset_has(source, source_point[i])) subset_add(subset, (uint32_t)i);
    }
    subset_end(subset);
    subset_upload(subset);
}

void md_gl_subset_set_box(md_gl_subset_t* subset, const md_float3_t* xyz) {
    MD_ASSERT(subset);
    md_memset(subset->box, 0, sizeof(subset->box));
    if (subset->size == 0) return;
    md_float3_t lo = { FLT_MAX,  FLT_MAX,  FLT_MAX};
    md_float3_t hi = {-FLT_MAX, -FLT_MAX, -FLT_MAX};
    const size_t words = MD_DIV_UP(subset->count, 32);
    for (size_t w = 0; w < words; ++w) {
        for (uint32_t bits = subset->bits[w]; bits; bits &= bits - 1) {
            const md_float3_t p = xyz[32 * w + md_ctz32(bits)];
            lo = md_float3_min(lo, p);
            hi = md_float3_max(hi, p);
        }
    }
    subset->box[0] = lo;
    subset->box[1] = hi;
}

// ### POINTS ###

void md_gl_points_set_xyz(md_gl_points_t* points, const md_float3_t* xyz, size_t count, const md_unitcell_t* cell, bool moved) {
    MD_ASSERT(points);
    MD_ASSERT(xyz || count == 0);

    moved = moved && points->xyz.id && points->count == count;

    // Where they are becomes where they were, and what holds where they were before that is written anew
    const md_gl_buffer_t tmp = points->xyz_prev;
    points->xyz_prev = points->xyz;
    points->xyz      = tmp;
    points->count    = (uint32_t)count;
    md_gl_buffer_set(&points->xyz, MD_GL_F32X3, count, xyz);

    md_memset(points->box, 0, sizeof(points->box));
    if (count > 0) {
        md_geom_aabb(points->box[0].elem, points->box[1].elem, (const float*)xyz, 0, NULL, count);
    }

    if (!moved || count == 0 || (points->xyz.id & MEMORY_BIT)) {
        md_gl_buffer_free(&points->velocity);
        return;
    }

    if (points->velocity.count != count) {
        md_gl_buffer_set(&points->velocity, MD_GL_F32X3, count, NULL);
    }
    float axes[3][3] = {0};
    float inv_ext[3] = {0};
    md_unitcell_A_extract_float(axes, cell);
    for (int i = 0; i < 3; ++i) {
        if (md_unitcell_flags(cell) & (MD_UNITCELL_PBC_X << i)) inv_ext[i] = 1.0f / axes[i][i];
    }
    const GLuint program = ctx.velocity;
    capture_begin();
    glUseProgram(program);
    capture_source(program, "u_xyz",      0, points->xyz);
    capture_source(program, "u_xyz_prev", 1, points->xyz_prev);
    glUniformMatrix3fv(glGetUniformLocation(program, "u_cell"), 1, GL_FALSE, &axes[0][0]);
    glUniform3fv(glGetUniformLocation(program, "u_inv_ext"), 1, inv_ext);
    capture_draw(points->velocity, (uint32_t)count, 1);
    capture_end(2);
}

void md_gl_points_set_radius(md_gl_points_t* points, const float* radius, size_t count) {
    MD_ASSERT(points);
    md_gl_buffer_set(&points->radius, MD_GL_F32, count, radius);
    points->max_radius = 0.0f;
    for (size_t i = 0; i < count; ++i) {
        points->max_radius = MD_MAX(points->max_radius, radius[i]);
    }
}

void md_gl_points_set_flags(md_gl_points_t* points, const uint8_t* flags, size_t count, struct md_allocator_i* alloc) {
    MD_ASSERT(points);
    md_gl_buffer_set(&points->flags, MD_GL_U8, count, flags);
    // On the CPU alone: the shaders have the flags
    subset_begin(&points->marked, count, alloc);
    for (size_t i = 0; i < count; ++i) {
        if (flags[i] & (MD_GL_FLAG_SELECTED | MD_GL_FLAG_HIGHLIGHTED)) subset_add(&points->marked, (uint32_t)i);
    }
    subset_end(&points->marked);
}

void md_gl_points_free(md_gl_points_t* points) {
    MD_ASSERT(points);
    md_gl_buffer_free(&points->xyz);
    md_gl_buffer_free(&points->xyz_prev);
    md_gl_buffer_free(&points->velocity);
    md_gl_buffer_free(&points->radius);
    md_gl_buffer_free(&points->color);
    md_gl_buffer_free(&points->flags);
    md_gl_buffer_free(&points->pick);
    md_gl_buffer_free(&points->source);
    md_gl_subset_free(&points->marked);
    *points = (md_gl_points_t){0};
}

// ### INDEX ###

// The span of each block of count primitives, of no points yet
static uint32_t* spans_make(size_t count, md_allocator_i* alloc) {
    const size_t blocks = MD_DIV_UP(count, BLOCK);
    uint32_t* span = md_alloc(alloc, blocks * 2 * sizeof(uint32_t));
    for (size_t b = 0; b < blocks; ++b) {
        span[2 * b + 0] = UINT32_MAX;
        span[2 * b + 1] = 0;
    }
    return span;
}

static void spans_free(uint32_t* span, size_t count, md_allocator_i* alloc) {
    if (span) md_free(alloc, span, MD_DIV_UP(count, BLOCK) * 2 * sizeof(uint32_t));
}

// The points of a primitive, into the span of its block
static inline void span_add(uint32_t* span, size_t prim, const uint32_t* point, uint32_t count) {
    uint32_t* s = span + 2 * (prim / BLOCK);
    for (uint32_t k = 0; k < count; ++k) {
        s[0] = MD_MIN(s[0], point[k]);
        s[1] = MD_MAX(s[1], point[k]);
    }
}

void md_gl_index_free(md_gl_index_t* index) {
    MD_ASSERT(index);
    spans_free(index->span, index->count, index->alloc);
    md_gl_buffer_free(&index->buffer);
    *index = (md_gl_index_t){0};
}

// Of count primitives, whose spans and buffer are up to the caller. False for none
static bool index_begin(md_gl_index_t* index, size_t count, md_allocator_i* alloc) {
    MD_ASSERT(index);
    MD_ASSERT(alloc);
    if (count == 0) {
        md_gl_index_free(index);
        return false;
    }
    // The buffer stays: it is written anew
    spans_free(index->span, index->count, index->alloc);
    index->alloc = alloc;
    index->count = (uint32_t)count;
    index->span  = spans_make(count, alloc);
    return true;
}

void md_gl_index_set_pairs(md_gl_index_t* index, const uint32_t* pairs, size_t count, struct md_allocator_i* alloc) {
    if (!index_begin(index, count, alloc)) return;
    for (size_t i = 0; i < count; ++i) span_add(index->span, i, pairs + 2 * i, 2);
    md_gl_buffer_set(&index->buffer, MD_GL_U32X2, count, pairs);
}

void md_gl_index_set_polygons(md_gl_index_t* index, const md_gl_polygon_t* polygons, size_t count, struct md_allocator_i* alloc) {
    // As polygon.glsl reads it: the id in the lowest bits of the first, as every compiler of the targets packs them
    MD_STATIC_ASSERT(sizeof(md_gl_polygon_t) == 32, "A polygon is read as two U32X4");
    if (!index_begin(index, count, alloc)) return;
    for (size_t i = 0; i < count; ++i) span_add(index->span, i, polygons[i].point, polygons[i].count);
    md_gl_buffer_set(&index->buffer, MD_GL_U32X4, 2 * count, polygons);
}

// ### SURFACES ###

void md_gl_ses_free(md_gl_ses_t* surface) {
    MD_ASSERT(surface);
    md_gl_subset_free(&surface->exposed);
    md_gl_index_free(&surface->saddles);
    md_gl_index_free(&surface->probes);
    md_gl_buffer_free(&surface->near_probe);
    *surface = (md_gl_ses_t){0};
}

void md_gl_ses_set(md_gl_ses_t* surface, const struct md_ses_t* ses, size_t point_count, struct md_allocator_i* alloc) {
    MD_ASSERT(surface);
    MD_ASSERT(ses);
    MD_STATIC_ASSERT(sizeof(md_ses_arc_t) == 16, "An arc is read as one U32X4");

    surface->probe_radius = ses->probe_radius;
    surface->saddle_count = (uint32_t)ses->num_arcs;
    surface->probe_count  = (uint32_t)ses->num_probes;
    md_gl_subset_set(&surface->exposed, ses->atom, ses->num_atoms, point_count, alloc);

    if (index_begin(&surface->saddles, ses->num_arcs, alloc)) {
        for (size_t i = 0; i < ses->num_arcs; ++i) span_add(surface->saddles.span, i, ses->arc[i].atom, 2);
        md_gl_buffer_set(&surface->saddles.buffer, MD_GL_U32X4, ses->num_arcs, ses->arc);
    }

    if (index_begin(&surface->probes, ses->num_probes, alloc)) {
        typedef struct {
            md_float3_t pos;
            uint32_t    near_first;
            uint32_t    atom[3];
            uint32_t    near_count;
        } gl_probe_t;
        MD_STATIC_ASSERT(sizeof(gl_probe_t) == 32, "A probe is read as two U32X4");

        gl_probe_t* data = md_alloc(alloc, ses->num_probes * sizeof(gl_probe_t));
        for (size_t i = 0; i < ses->num_probes; ++i) {
            const md_ses_probe_t* p = &ses->probe[i];
            data[i] = (gl_probe_t){
                .pos        = p->pos,
                .near_first = ses->near_off[i],
                .atom       = {p->atom[0], p->atom[1], p->atom[2]},
                .near_count = ses->near_off[i + 1] - ses->near_off[i],
            };
            span_add(surface->probes.span, i, p->atom, 3);
        }
        md_gl_buffer_set(&surface->probes.buffer, MD_GL_U32X4, 2 * ses->num_probes, data);
        md_free(alloc, data, ses->num_probes * sizeof(gl_probe_t));
        md_gl_buffer_set(&surface->near_probe, MD_GL_U32, ses->near_off[ses->num_probes], ses->near_probe);
    } else {
        md_gl_buffer_free(&surface->near_probe);
    }
}

// ### SPLINES ###

bool md_gl_spline_init(md_gl_spline_t* spline, uint32_t chain_count, const uint32_t* chain_offset, const md_gl_spline_point_t* points, struct md_allocator_i* alloc) {
    MD_ASSERT(spline);
    MD_ASSERT(alloc);
    *spline = (md_gl_spline_t){0};
    if (chain_count == 0) return true;

    if (chain_offset[0] != 0) {
        MD_LOG_ERROR("The control points of the first chain of a spline do not begin at 0");
        return false;
    }
    for (uint32_t c = 0; c < chain_count; ++c) {
        if (chain_offset[c + 1] < chain_offset[c]) {
            MD_LOG_ERROR("The chains of a spline are not in order");
            return false;
        }
    }
    const uint32_t count = chain_offset[chain_count];
    if (count == 0) return true;

    spline->alloc        = alloc;
    spline->count        = count;
    spline->chain_count  = chain_count;
    spline->chain_offset = md_alloc(alloc, (chain_count + 1) * sizeof(uint32_t));
    spline->chain_sphere = md_alloc(alloc, chain_count * sizeof(md_float4_t));
    spline->point        = md_alloc(alloc, count * sizeof(uint32_t));
    spline->span         = spans_make(count, alloc);
    spline->stale        = true;
    md_memcpy(spline->chain_offset, chain_offset, (chain_count + 1) * sizeof(uint32_t));
    md_memset(spline->chain_sphere, 0, chain_count * sizeof(md_float4_t));
    for (uint32_t i = 0; i < count; ++i) {
        spline->point[i] = points[i].point;
        span_add(spline->span, i, &spline->point[i], 1);
    }

    // The control points before and after each, and those before and after these, within its chain
    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    uint32_t (*neighbors)[4] = md_temp_alloc(temp, count * sizeof(uint32_t[4]));
    for (uint32_t c = 0; c < chain_count; ++c) {
        const uint32_t beg = chain_offset[c];
        const uint32_t end = chain_offset[c + 1];
        for (uint32_t i = beg; i < end; ++i) {
            const uint32_t prev = i > beg     ? i - 1 : i;
            const uint32_t next = i + 1 < end ? i + 1 : i;
            neighbors[i][0] = prev;
            neighbors[i][1] = next;
            neighbors[i][2] = prev > beg     ? prev - 1 : prev;
            neighbors[i][3] = next + 1 < end ? next + 1 : next;
        }
    }
    MD_STATIC_ASSERT(sizeof(md_gl_spline_point_t) == 16, "A control point is read as a U32X4");
    md_gl_buffer_set(&spline->source,          MD_GL_U32X4, count, points);
    md_gl_buffer_set(&spline->neighbors,       MD_GL_U32X4, count, neighbors);
    md_gl_buffer_set(&spline->points,          MD_GL_U32X4, (size_t)count * SPLINE_POINT_TEXELS, NULL);
    md_gl_buffer_set(&spline->points_oriented, MD_GL_U32X4, (size_t)count * SPLINE_POINT_TEXELS, NULL);
    md_gl_buffer_set(&spline->points_prev,     MD_GL_U32X4, (size_t)count * SPLINE_POINT_TEXELS, NULL);
    md_gl_buffer_set(&spline->rings,           MD_GL_U32X4, (size_t)count * SPLINE_RING_TEXELS * SPLINE_SEGMENTS, NULL);
    md_temp_end(temp);

    md_gl_spline_set_cartoon(spline, NULL);
    return true;
}

void md_gl_spline_free(md_gl_spline_t* spline) {
    MD_ASSERT(spline);
    if (spline->alloc) {
        md_free(spline->alloc, spline->chain_offset, (spline->chain_count + 1) * sizeof(uint32_t));
        md_free(spline->alloc, spline->chain_sphere, spline->chain_count * sizeof(md_float4_t));
        md_free(spline->alloc, spline->point, spline->count * sizeof(uint32_t));
        spans_free(spline->span, spline->count, spline->alloc);
    }
    md_gl_buffer_free(&spline->profile);
    md_gl_buffer_free(&spline->source);
    md_gl_buffer_free(&spline->neighbors);
    md_gl_buffer_free(&spline->points);
    md_gl_buffer_free(&spline->points_oriented);
    md_gl_buffer_free(&spline->points_prev);
    md_gl_buffer_free(&spline->rings);
    *spline = (md_gl_spline_t){0};
}

void md_gl_spline_touch(md_gl_spline_t* spline, const md_float3_t* xyz) {
    MD_ASSERT(spline);
    if (spline->count == 0) return;
    MD_ASSERT(xyz);
    spline->stale   = true;
    spline->bounded = true;

    md_float3_t all_lo = { FLT_MAX,  FLT_MAX,  FLT_MAX};
    md_float3_t all_hi = {-FLT_MAX, -FLT_MAX, -FLT_MAX};
    for (uint32_t c = 0; c < spline->chain_count; ++c) {
        const uint32_t beg = spline->chain_offset[c];
        const uint32_t end = spline->chain_offset[c + 1];
        if (beg == end) continue;
        md_float3_t lo = xyz[spline->point[beg]];
        md_float3_t hi = lo;
        for (uint32_t i = beg + 1; i < end; ++i) {
            lo = md_float3_min(lo, xyz[spline->point[i]]);
            hi = md_float3_max(hi, xyz[spline->point[i]]);
        }
        const md_float3_t center = md_float3_mul1(md_float3_add(lo, hi), 0.5f);
        float r2 = 0.0f;
        for (uint32_t i = beg; i < end; ++i) {
            r2 = MD_MAX(r2, md_float3_distance_squared(center, xyz[spline->point[i]]));
        }
        spline->chain_sphere[c] = md_float4_from_float3(center, sqrtf(r2));
        all_lo = md_float3_min(all_lo, lo);
        all_hi = md_float3_max(all_hi, hi);
    }

    // The sphere of all chains: about the center of their box, out to the farthest point of the sphere of any of them
    const md_float3_t center = md_float3_mul1(md_float3_add(all_lo, all_hi), 0.5f);
    float radius = 0.0f;
    for (uint32_t c = 0; c < spline->chain_count; ++c) {
        if (spline->chain_offset[c] == spline->chain_offset[c + 1]) continue;
        const md_float4_t s = spline->chain_sphere[c];
        radius = MD_MAX(radius, md_float3_distance(center, md_float3_from_float4(s)) + s.w);
    }
    // Rounding: a little more, so that every chain is within it as computed
    spline->sphere = md_float4_from_float3(center, radius * 1.0001f + 1.0e-3f);
}

void md_gl_spline_reset(md_gl_spline_t* spline) {
    MD_ASSERT(spline);
    spline->oriented = false;
    spline->stale    = true;
}

static void spline_set_profile(md_gl_spline_t* spline, const uint32_t* profile) {
    md_gl_buffer_set(&spline->profile, MD_GL_RGBA8, spline->count, profile);
    spline->stale = true;
}

void md_gl_spline_set_cartoon(md_gl_spline_t* spline, const md_gl_secondary_structure_t* ss) {
    MD_ASSERT(spline);
    if (spline->count == 0) return;
    md_temp_scope_t temp = md_temp_begin();
    uint32_t* profile = md_temp_alloc(temp, spline->count * sizeof(uint32_t));
    for (uint32_t i = 0; i < spline->count; ++i) {
        const float helix = ss ? MD_CLAMP(ss[i].helix, 0.0f, 1.0f) : 0.0f;
        const float sheet = ss ? MD_CLAMP(ss[i].sheet, 0.0f, 1.0f) : 0.0f;
        const float coil  = MD_CLAMP(1.0f - (helix + sheet), 0.0f, 1.0f);
        profile[i] = (uint32_t)(coil * 255.0f) | (uint32_t)(helix * 255.0f) << 8 | (uint32_t)(sheet * 255.0f) << 16;
    }
    spline_set_profile(spline, profile);
    spline->max_extent = 0.0f;
    md_temp_end(temp);
}

void md_gl_spline_set_tube(md_gl_spline_t* spline, const float* radius, const float* flat) {
    MD_ASSERT(spline);
    MD_ASSERT(radius || spline->count == 0);
    if (spline->count == 0) return;
    md_temp_scope_t temp = md_temp_begin();
    uint32_t* profile = md_temp_alloc(temp, spline->count * sizeof(uint32_t));
    spline->max_extent = 0.0f;
    for (uint32_t i = 0; i < spline->count; ++i) {
        // As fractions of the maximum, the half length of the flat sides in y and the radius in w (spline_extract.vert)
        const float r = MD_CLAMP(radius[i], 0.0f, MD_GL_TUBE_MAX);
        const float l = flat ? MD_CLAMP(flat[i], 0.0f, MD_GL_TUBE_MAX) : 0.0f;
        profile[i] = 255u | (uint32_t)(l / MD_GL_TUBE_MAX * 255.0f + 0.5f) << 8 | (uint32_t)(r / MD_GL_TUBE_MAX * 255.0f + 0.5f) << 24;
        spline->max_extent = MD_MAX(spline->max_extent, r + l);
    }
    spline_set_profile(spline, profile);
    md_temp_end(temp);
}

// The rings of a spline from where its points are, in three passes on the GPU
static void spline_evaluate(md_gl_spline_t* spline, const md_gl_points_t* points) {
    capture_begin();

    // The control points, from the points they follow
    GLuint program = ctx.spline_extract;
    glUseProgram(program);
    capture_source(program, "u_xyz",      0, points->xyz);
    capture_source(program, "u_velocity", 1, points->velocity);
    capture_source(program, "u_source",   2, spline->source);
    capture_source(program, "u_profile",  3, spline->profile);
    glUniform1i(glGetUniformLocation(program, "u_has_velocity"), points->velocity.id != 0);
    capture_draw(spline->points, spline->count, 1);

    // Their orientation, which continues from how they were oriented last
    const md_gl_buffer_t tmp = spline->points_prev;
    spline->points_prev      = spline->points_oriented;
    spline->points_oriented  = tmp;
    program = ctx.spline_orient;
    glUseProgram(program);
    capture_source(program, "u_points",      0, spline->points);
    capture_source(program, "u_points_prev", 1, spline->points_prev);
    capture_source(program, "u_neighbors",   2, spline->neighbors);
    glUniform1i(glGetUniformLocation(program, "u_has_history"), spline->oriented);
    glUniform1f(glGetUniformLocation(program, "u_flip_threshold"), -sinf((float)MD_DEG_TO_RAD(SPLINE_HYSTERESIS_DEG)));
    capture_draw(spline->points_oriented, spline->count, 1);

    // The rings of the curve
    program = ctx.spline_subdivide;
    glUseProgram(program);
    capture_source(program, "u_points",    0, spline->points_oriented);
    capture_source(program, "u_neighbors", 1, spline->neighbors);
    glUniform1i(glGetUniformLocation(program, "u_segments"), SPLINE_SEGMENTS);
    capture_draw(spline->rings, SPLINE_SEGMENTS, spline->count);

    capture_end(4);
    spline->oriented = true;
    spline->stale    = false;
}

// Triangulation of the part of a spline that belongs to a control point, matching the vertex decoding in spline.vert:
// Tube vertices ring * P + k for ring in [0, S], k in [0, P), then a cap at the beginning and one at the end. A cap is
// flat, its center and its O outline vertices, or round for the tube profile: a dome of D + 1 rings of O vertices,
// d * O + m for ring d in [0, D] (ring 0 is the rim, ring D the top, a point or a segment).
// Triangles are counter clockwise seen from the outside.
// segments: even, profile_count: even (cartoon, tube), face_count: >= 1 (ribbon)
static void spline_mesh_create(spline_mesh_t* mesh, md_gl_profile_t profile, uint32_t segments, uint32_t profile_count, uint32_t face_count) {
    MD_ASSERT(segments >= 2 && segments % 2 == 0);
    const uint32_t S = segments;
    uint32_t P, O, D = 0;
    uint32_t edges[64][2];
    uint32_t edge_count = 0;

    if (profile == MD_GL_PROFILE_RIBBON) {
        // Bottom face K + 1 vertices, right face 2 vertices, then their point reflection (top face, left face)
        MD_ASSERT(face_count >= 1 && face_count <= 29);
        const uint32_t K = face_count;
        const uint32_t half = K + 3;
        P = 2 * half;
        O = 2 * (K + 1);
        for (uint32_t h = 0; h < 2; ++h) {
            const uint32_t base = h * half;
            for (uint32_t m = 0; m < K; ++m) {
                edges[edge_count][0] = base + m;
                edges[edge_count][1] = base + m + 1;
                ++edge_count;
            }
            edges[edge_count][0] = base + K + 1;
            edges[edge_count][1] = base + K + 2;
            ++edge_count;
        }
    } else {
        MD_ASSERT(profile_count >= 4 && profile_count % 2 == 0 && profile_count <= 64);
        P = profile_count;
        O = P;
        // The quarter circle of a dome as finely as the profile
        D = profile == MD_GL_PROFILE_TUBE ? MD_MAX(1, P / 4) : 0;
        for (uint32_t k = 0; k < P; ++k) {
            edges[edge_count][0] = k;
            edges[edge_count][1] = (k + 1) % P;
            ++edge_count;
        }
    }

    const uint32_t cap_vertex_count = D ? (D + 1) * O : O + 1;
    const uint32_t cap_index_count  = D ? D * O * 6 : O * 3;
    const uint32_t index_count      = S * edge_count * 6 + 2 * cap_index_count;
    MD_ASSERT((S + 1) * P + 2 * cap_vertex_count <= 0xFFFF);

    md_temp_scope_t temp = md_temp_begin();
    uint16_t* idx = md_temp_alloc(temp, index_count * sizeof(uint16_t));
    uint32_t len = 0;

    for (uint32_t j = 0; j < S; ++j) {
        for (uint32_t e = 0; e < edge_count; ++e) {
            const uint16_t a = (uint16_t)( j      * P + edges[e][0]);
            const uint16_t b = (uint16_t)( j      * P + edges[e][1]);
            const uint16_t c = (uint16_t)((j + 1) * P + edges[e][0]);
            const uint16_t d = (uint16_t)((j + 1) * P + edges[e][1]);
            idx[len++] = a; idx[len++] = b; idx[len++] = c;
            idx[len++] = b; idx[len++] = d; idx[len++] = c;
        }
    }

    // Caps: the beginning faces backwards, the end forwards
    const uint32_t cap_base[2] = { (S + 1) * P, (S + 1) * P + cap_vertex_count };
    for (uint32_t cap = 0; cap < 2; ++cap) {
        if (D == 0) {
            const uint16_t center = (uint16_t)cap_base[cap];
            for (uint32_t m = 0; m < O; ++m) {
                const uint16_t r0 = (uint16_t)(cap_base[cap] + 1 + m);
                const uint16_t r1 = (uint16_t)(cap_base[cap] + 1 + (m + 1) % O);
                idx[len++] = center;
                idx[len++] = cap == 0 ? r1 : r0;
                idx[len++] = cap == 0 ? r0 : r1;
            }
            continue;
        }
        // A dome: ring d + 1 lies further out than ring d, beyond the end of the tube (backwards for the beginning). The
        // end continues the tube as its next ring would, the beginning as its previous ring would. The top ring has no
        // area (all of its vertices are on a point or a segment), so nothing closes it.
        for (uint32_t d = 0; d < D; ++d) {
            for (uint32_t m = 0; m < O; ++m) {
                const uint16_t a = (uint16_t)(cap_base[cap] + d * O + m);
                const uint16_t b = (uint16_t)(cap_base[cap] + d * O + (m + 1) % O);
                const uint16_t c = (uint16_t)(a + O);
                const uint16_t e = (uint16_t)(b + O);
                if (cap == 1) {
                    idx[len++] = a; idx[len++] = b; idx[len++] = c;
                    idx[len++] = b; idx[len++] = e; idx[len++] = c;
                } else {
                    idx[len++] = c; idx[len++] = e; idx[len++] = a;
                    idx[len++] = e; idx[len++] = b; idx[len++] = a;
                }
            }
        }
    }
    MD_ASSERT(len == index_count);

    glGenBuffers(1, &mesh->index_buffer);
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, mesh->index_buffer);
    glBufferData(GL_ELEMENT_ARRAY_BUFFER, index_count * sizeof(uint16_t), idx, GL_STATIC_DRAW);
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, 0);
    mesh->index_count   = index_count;
    mesh->segments      = S;
    mesh->profile_count = P;
    mesh->outline_count = O;
    mesh->cap_detail    = profile == MD_GL_PROFILE_RIBBON ? face_count : D;

    md_temp_end(temp);
}

// ### INITIALIZE ###

bool md_gl_initialize(void) {
    if (ctx.vao) return true;

    // It fails too where libOpenGL is not installed and EGL alone gives the functions, which whoever made the context has loaded then
    md_gl_load(NULL);
    if (!md_gl_has_version(4, 1)) {
        MD_LOG_ERROR("MD GL needs OpenGL 4.1");
        return false;
    }

    ctx.clip_control = glClipControl && (md_gl_has_version(4, 5) || md_gl_has_extension("GL_ARB_clip_control"));
    glGetIntegerv(GL_UNIFORM_BUFFER_OFFSET_ALIGNMENT, &ctx.uniform_align);
    glGenVertexArrays(1, &ctx.vao);
    glGenBuffers(1, &ctx.uniform_buffer);
    glBindVertexArray(ctx.vao);

    const uint32_t zero[4] = {0};
    md_gl_buffer_set(&ctx.none[0], MD_GL_F32X4, 1, zero);
    md_gl_buffer_set(&ctx.none[1], MD_GL_U32X4, 1, zero);

    static const char* const velocity[]  = {"out_velocity"};
    static const char* const extract[]   = {"out_position", "out_point", "out_velocity", "out_radius", "out_profile_and_flags", "out_support_and_tangent"};
    static const char* const orient[]    = {"out_0", "out_1", "out_2"};
    static const char* const subdivide[] = {"out_ring_0", "out_ring_1", "out_ring_2"};
    ctx.velocity         = capture_program_create("velocity",         MD_GL_SRC(velocity_vert),         velocity,  MD_COUNTOF(velocity));
    ctx.spline_extract   = capture_program_create("spline extract",   MD_GL_SRC(spline_extract_vert),   extract,   MD_COUNTOF(extract));
    ctx.spline_orient    = capture_program_create("spline orient",    MD_GL_SRC(spline_orient_vert),    orient,    MD_COUNTOF(orient));
    ctx.spline_subdivide = capture_program_create("spline subdivide", MD_GL_SRC(spline_subdivide_vert), subdivide, MD_COUNTOF(subdivide));

    // Quad q has the vertices 4q .. 4q + 3 (common_vert.glsl): triangles (0, 1, 2) and (2, 1, 3), counter clockwise
    MD_STATIC_ASSERT(BLOCK * 4 <= 65536, "Quad indices must fit in u16");
    uint16_t indices[BLOCK][6];
    for (uint32_t q = 0; q < BLOCK; ++q) {
        static const uint16_t corner[6] = {0, 1, 2, 2, 1, 3};
        for (uint32_t i = 0; i < 6; ++i) {
            indices[q][i] = (uint16_t)(q * 4 + corner[i]);
        }
    }
    glGenBuffers(1, &ctx.quad_index);
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, ctx.quad_index);
    glBufferData(GL_ELEMENT_ARRAY_BUFFER, sizeof(indices), indices, GL_STATIC_DRAW);
    uint16_t first[BLOCK][3];
    for (uint32_t q = 0; q < BLOCK; ++q) md_memcpy(first[q], indices[q], sizeof(first[q]));
    glGenBuffers(1, &ctx.quad_index_capture);
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, ctx.quad_index_capture);
    glBufferData(GL_ELEMENT_ARRAY_BUFFER, sizeof(first), first, GL_STATIC_DRAW);
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, 0);

    uint32_t segments      = SPLINE_SEGMENTS;
    uint32_t profile_count = SPLINE_PROFILE_COUNT;
    uint32_t face_count    = SPLINE_RIBBON_FACE_COUNT;
    for (uint32_t lod = 0; lod < SPLINE_LOD_COUNT; ++lod) {
        for (int profile = 0; profile < (int)MD_COUNTOF(ctx.spline_mesh); ++profile) {
            spline_mesh_create(&ctx.spline_mesh[profile][lod], (md_gl_profile_t)profile, segments, profile_count, face_count);
        }
        // Halve the resolution: the segments must be an even divisor of the finest level (they pick its rings)
        uint32_t next = MD_MAX(2, segments / 2);
        while (next > 2 && (next % 2 != 0 || SPLINE_SEGMENTS % next != 0)) --next;
        segments      = next;
        profile_count = MD_MAX(4, (profile_count / 2) & ~1u);
        face_count    = MD_MAX(1, face_count / 2);
    }
    glBindVertexArray(0);

    bool ok = ctx.velocity && ctx.spline_extract && ctx.spline_orient && ctx.spline_subdivide;
    for (uint32_t marks = 0; marks < 2; ++marks) {
        for (uint32_t ortho = 0; ortho < 2; ++ortho) {
            for (uint32_t kind = 0; kind < PROGRAM_COUNT && ok; ++kind) {
                ok = program_create(&ctx.program[marks][ortho][kind], kind, ortho != 0, marks != 0);
            }
        }
    }
    if (!ok) {
        md_gl_shutdown();
        return false;
    }
    return true;
}

void md_gl_shutdown(void) {
    if (!ctx.vao) return;
    capture_free();
    for (size_t p = 0; p < MD_COUNTOF(ctx.spline_mesh); ++p) {
        for (uint32_t lod = 0; lod < SPLINE_LOD_COUNT; ++lod) {
            glDeleteBuffers(1, &ctx.spline_mesh[p][lod].index_buffer);
        }
    }
    for (uint32_t marks = 0; marks < 2; ++marks) {
        for (uint32_t ortho = 0; ortho < 2; ++ortho) {
            for (uint32_t kind = 0; kind < PROGRAM_COUNT; ++kind) {
                glDeleteProgram(ctx.program[marks][ortho][kind].id);
            }
        }
    }
    glDeleteProgram(ctx.velocity);
    glDeleteProgram(ctx.spline_extract);
    glDeleteProgram(ctx.spline_orient);
    glDeleteProgram(ctx.spline_subdivide);
    md_gl_buffer_free(&ctx.instances);
    md_gl_buffer_free(&ctx.blocks);
    md_gl_buffer_free(&ctx.none[0]);
    md_gl_buffer_free(&ctx.none[1]);
    glDeleteBuffers(1, &ctx.quad_index);
    glDeleteBuffers(1, &ctx.quad_index_capture);
    glDeleteBuffers(1, &ctx.uniform_buffer);
    glDeleteVertexArrays(1, &ctx.vao);
    md_memset(&ctx, 0, sizeof(ctx));
}

// ### VIEW ###

// The planes of the view volume of a matrix to clip space, inward and of unit normal (xyz), and what the level of detail
// of the splines takes from it: the row of w, the length of its xyz and the pixels per unit of length at w = 1
typedef struct {
    md_float4_t plane[6];
    md_float4_t row_w;
    float  w_scale;
    float  pixel_scale;
    // Or, of a capture, from where it is seen, and how far the splines are off at each level of detail
    bool        captured;
    md_float3_t eye;
    float       error[SPLINE_LOD_COUNT];
} view_t;

static view_t view_make(const md_float4x4_t* to_clip, float viewport_half_height) {
    md_float4_t row[4];
    for (int r = 0; r < 4; ++r) {
        row[r] = (md_float4_t){to_clip->elem[0][r], to_clip->elem[1][r], to_clip->elem[2][r], to_clip->elem[3][r]};
    }
    view_t v = {
        .plane = {
            md_float4_add(row[3], row[0]), md_float4_sub(row[3], row[0]),
            md_float4_add(row[3], row[1]), md_float4_sub(row[3], row[1]),
            md_float4_add(row[3], row[2]), md_float4_sub(row[3], row[2]),
        },
        .row_w = row[3],
        .w_scale = md_float3_length(md_float3_from_float4(row[3])),
        .pixel_scale = md_float3_length(md_float3_from_float4(row[1])) * viewport_half_height,
    };
    for (int i = 0; i < 6; ++i) {
        const float len = md_float3_length(md_float3_from_float4(v.plane[i]));
        v.plane[i] = len > 0.0f ? md_float4_mul1(v.plane[i], 1.0f / len) : (md_float4_t){0, 0, 0, 1};
    }
    return v;
}

static bool box_known(const md_float3_t box[2]) {
    return box[0].x != 0.0f || box[0].y != 0.0f || box[0].z != 0.0f || box[1].x != 0.0f || box[1].y != 0.0f || box[1].z != 0.0f;
}

// Whether the box [lo, hi] grown by margin, moved by the rigid transform T, is out of view
static bool box_out_of_view(const view_t* view, const md_float4x4_t* T, md_float3_t lo, md_float3_t hi, float margin) {
    const md_float3_t c_local = md_float3_mul1(md_float3_add(lo, hi), 0.5f);
    const md_float3_t e = md_float3_mul1(md_float3_sub(hi, lo), 0.5f);
    const md_float4_t c = md_float4x4_mul_float4(*T, md_float4_from_float3(c_local, 1.0f));
    const md_float3_t ax = md_float3_from_float4(T->col[0]);
    const md_float3_t ay = md_float3_from_float4(T->col[1]);
    const md_float3_t az = md_float3_from_float4(T->col[2]);
    for (int i = 0; i < 6; ++i) {
        const md_float3_t n = md_float3_from_float4(view->plane[i]);
        const float dist = md_float3_dot(n, md_float3_from_float4(c)) + view->plane[i].w;
        const float reach = fabsf(md_float3_dot(n, ax)) * e.x + fabsf(md_float3_dot(n, ay)) * e.y + fabsf(md_float3_dot(n, az)) * e.z + margin;
        if (dist < -reach) return true;
    }
    return false;
}

// The coarsest level of detail whose segments are at most SPLINE_LOD_PIXELS long at the depth w (clip space)
static uint8_t spline_lod_at(const view_t* view, const spline_mesh_t meshes[SPLINE_LOD_COUNT], float w) {
    if (w <= 0.0f || view->pixel_scale <= 0.0f) {
        return 0;
    }
    const float pixels_per_unit = view->pixel_scale / w;
    for (uint32_t lod = SPLINE_LOD_COUNT - 1; lod > 0; --lod) {
        if (SPLINE_POINT_DISTANCE / (float)meshes[lod].segments * pixels_per_unit <= SPLINE_LOD_PIXELS) {
            return (uint8_t)lod;
        }
    }
    return 0;
}

// How far the triangles of the levels of detail are from the surface they stand for: along the curve, that of an arc of so
// many Ångström (an alpha helix has a radius of 2.3), and around the round of the profile
static void spline_errors(float error[SPLINE_LOD_COUNT], const md_gl_batch_t* batch, const spline_mesh_t meshes[SPLINE_LOD_COUNT]) {
    const float  CURVE_RADIUS = 2.0f;
    const float* s = batch->splines.scale;
    const float  round = batch->splines.profile == MD_GL_PROFILE_CARTOON ? 0.2f * MD_MAX(s[0], s[1]) :
                         batch->splines.profile == MD_GL_PROFILE_TUBE    ? batch->splines.spline->max_extent * s[0] : 0.0f;
    for (uint32_t lod = 0; lod < SPLINE_LOD_COUNT; ++lod) {
        const float length = SPLINE_POINT_DISTANCE / (float)meshes[lod].segments;
        error[lod] = length * length / (8.0f * CURVE_RADIUS) + round * (1.0f - cosf((float)MD_PI / (float)meshes[lod].profile_count));
    }
}

// That of the sphere about c at what of it is closest (side -1) or farthest (side 1)
static uint8_t spline_lod_of(const view_t* view, const spline_mesh_t meshes[SPLINE_LOD_COUNT], md_float4_t c, float radius, float side) {
    if (!view->captured) return spline_lod_at(view, meshes, md_float4_dot(view->row_w, c) + side * radius * view->w_scale);
    const float distance = MD_MAX(md_float3_distance(md_float3_from_float4(c), view->eye) + side * radius, 0.0f);
    const float error    = capture.desc.error + capture.desc.error_distance * distance;
    uint32_t lod = SPLINE_LOD_COUNT - 1;
    while (lod > 0 && view->error[lod] > error) --lod;
    return (uint8_t)lod;
}

static inline uint32_t spline_chain_size(const md_gl_spline_t* spline, uint32_t c) {
    return spline->chain_offset[c + 1] - spline->chain_offset[c];
}

// Level of detail of each chain, or SPLINE_LOD_CULLED: the chains are culled against the view frustum and get the coarsest
// level whose segments are at most SPLINE_LOD_PIXELS long where the chain is closest to the camera
static void spline_chain_lod(uint8_t* chain_lod, const md_gl_spline_t* spline, const spline_mesh_t meshes[SPLINE_LOD_COUNT], float extent, const view_t* view) {
    for (uint32_t c = 0; c < spline->chain_count; ++c) {
        if (spline_chain_size(spline, c) < 2) {
            chain_lod[c] = SPLINE_LOD_CULLED;
            continue;
        }
        chain_lod[c] = 0;
        if (!spline->bounded) continue;

        const md_float4_t sphere = spline->chain_sphere[c];
        const md_float4_t center = {sphere.x, sphere.y, sphere.z, 1.0f};
        const float radius = sphere.w + extent;
        bool culled = false;
        for (int i = 0; i < 6 && !culled; ++i) {
            culled = md_float4_dot(view->plane[i], center) < -radius;
        }
        chain_lod[c] = culled ? SPLINE_LOD_CULLED : spline_lod_of(view, meshes, center, radius, -1.0f);
    }
}

// The level of detail all chains get when they are all in view and all at the same level, which the sphere of all
// chains tells without looking at each (no chain is closer or farther than it): -1 when it does not
static int spline_uniform_lod(const md_gl_spline_t* spline, const spline_mesh_t meshes[SPLINE_LOD_COUNT], float extent, const view_t* view) {
    if (!spline->bounded) return -1;
    const md_float4_t center = {spline->sphere.x, spline->sphere.y, spline->sphere.z, 1.0f};
    const float radius = spline->sphere.w + extent;
    for (int i = 0; i < 6; ++i) {
        if (md_float4_dot(view->plane[i], center) < radius) return -1;
    }
    const uint8_t lod_near = spline_lod_of(view, meshes, center, radius, -1.0f);
    const uint8_t lod_far  = spline_lod_of(view, meshes, center, radius,  1.0f);
    return lod_near == lod_far ? lod_near : -1;
}

// ### DRAW ###

static inline bool is_ortho(const md_float4x4_t* proj) { return proj->elem[2][3] == 0.0f; }

static gl_frame_t frame_uniforms(const md_gl_frame_t* frame, float viewport_width, float viewport_height) {
    const md_gl_camera_t* camera = &frame->camera;
    const md_float4x4_t view = md_float4x4_load(camera->view);
    const md_float4x4_t proj = md_float4x4_load(camera->proj);
    const md_float4x4_t prev_view = camera->prev_view ? md_float4x4_load(camera->prev_view) : view;
    const md_float4x4_t prev_proj = camera->prev_proj ? md_float4x4_load(camera->prev_proj) : proj;

    gl_frame_t f = {
        .world_to_view      = view,
        .world_to_clip      = md_float4x4_mul(proj, view),
        .view_to_clip       = md_gl_reverse_depth(&proj),
        .view_to_world      = md_float4x4_inverse(view),
        .prev_world_to_clip = md_float4x4_mul(prev_proj, prev_view),
        .saturation         = MD_CLAMP(frame->saturation, 0.0f, 1.0f),
        .near_plane         = md_gl_near_plane(&proj),
        .view_scale         = (md_float3_length(md_float3_from_float4(view.col[0])) +
                               md_float3_length(md_float3_from_float4(view.col[1])) +
                               md_float3_length(md_float3_from_float4(view.col[2]))) / 3.0f,
    };
    f.world_to_view_normal   = md_float4x4_transpose(f.view_to_world);
    f.curr_view_to_prev_clip = md_float4x4_mul(f.prev_world_to_clip, f.view_to_world);
    const md_float2_t jitter      = md_gl_jitter_uv(&proj);
    const md_float2_t prev_jitter = md_gl_jitter_uv(&prev_proj);
    f.jitter_uv = (md_float4_t){jitter.x, jitter.y, prev_jitter.x, prev_jitter.y};
    if (viewport_width > 0.0f && viewport_height > 0.0f) {
        // The longer side of one
        f.pixel = MD_MAX(fabsf(2.0f / (viewport_width * proj.elem[0][0])), fabsf(2.0f / (viewport_height * proj.elem[1][1])));
    }
    return f;
}

// How far the profile of a spline reaches from its curve
static float spline_extent(const md_gl_batch_t* batch) {
    const float* s = batch->splines.scale;
    switch (batch->splines.profile) {
    // The largest half widths of coil, helix and sheet (spline.vert)
    case MD_GL_PROFILE_CARTOON: return MD_MAX(MD_MAX(0.2f * s[0], 1.2f * s[1]), 1.5f * s[2]);
    case MD_GL_PROFILE_RIBBON:  return sqrtf(s[0] * s[0] + s[1] * s[1]);
    case MD_GL_PROFILE_TUBE:    return batch->splines.spline->max_extent * s[0] * MD_MAX(s[1], 1.0f);
    }
    return 0.0f;
}

// How far the primitives of a batch reach beyond its points, which its copies are culled with
static float batch_reach(const md_gl_batch_t* batch) {
    float reach = 0.0f;
    switch (batch->kind) {
    case MD_GL_SPHERES:
        reach = (batch->points.radius.id ? batch->points.max_radius : 1.0f) * batch->spheres.scale;
        break;
    case MD_GL_STICKS: {
        const md_gl_sticks_t* s = &batch->sticks;
        float r = 1.0f;
        for (uint32_t i = 0; i < s->style_count; ++i) {
            const float point_radius = s->styles[i].shape == MD_GL_STICK_CONE && batch->points.radius.id ? batch->points.max_radius : 1.0f;
            r = MD_MAX(r, s->styles[i].radius * point_radius);
        }
        r *= s->radius;
        // A dashed partner is offset by at most 1.9 times the spread, and a third of the stick thick (stick.vert)
        reach = r * (1.0f + 2.0f * MD_MAX(s->spread, 0.0f));
        break;
    }
    case MD_GL_CIRCLES:
        reach = batch->circles.radius;
        break;
    case MD_GL_SLABS:
        reach = batch->slabs.radius;
        break;
    case MD_GL_SPLINES:
        reach = spline_extent(batch) + SPLINE_SLACK;
        break;
    case MD_GL_LINES:
    case MD_GL_TRIANGLES:
        break;
    case MD_GL_SADDLES:
    case MD_GL_PROBES:
        // On a probe, which touches one of the spheres
        reach = (batch->points.radius.id ? batch->points.max_radius : 1.0f) + 2.0f * batch->ses.surface->probe_radius;
        break;
    }
    return fabsf(reach) * 1.01f + 1.0e-2f;
}

// The index of the primitives of a batch, NULL where they are of points one after another
static const md_gl_index_t* batch_index(const md_gl_batch_t* batch) {
    switch (batch->kind) {
    case MD_GL_STICKS:  return batch->sticks.index.count ? &batch->sticks.index : NULL;
    case MD_GL_CIRCLES: return &batch->circles.index;
    case MD_GL_SLABS:   return &batch->slabs.index;
    case MD_GL_SADDLES: return &batch->ses.surface->saddles;
    case MD_GL_PROBES:  return &batch->ses.surface->probes;
    default:            return NULL;
    }
}

// Whether there is something to draw of a batch, and it is as it should be
static bool batch_valid(const md_gl_batch_t* batch) {
    if (!batch->points.xyz.id) return false;
    if (batch->kind == MD_GL_SPLINES) return batch->splines.spline && batch->splines.spline->count > 0;
    if (batch->count == 0) return false;
    if ((batch->kind == MD_GL_SADDLES || batch->kind == MD_GL_PROBES) && !batch->ses.surface) return false;
    if (batch->kind == MD_GL_STICKS && (batch->sticks.style_count == 0 || batch->sticks.style_count > MD_GL_MAX_STICK_STYLES)) {
        MD_LOG_ERROR("A batch of sticks needs 1 to %i styles, not %u", MD_GL_MAX_STICK_STYLES, batch->sticks.style_count);
        return false;
    }
    const md_gl_index_t* index = batch_index(batch);
    if (index && index->count < batch->first + batch->count) {
        MD_LOG_ERROR("A batch of the primitives [%u, %u) has an index of %u", batch->first, batch->first + batch->count, index->count);
        return false;
    }
    return true;
}

static gl_batch_t batch_uniforms(const md_gl_batch_t* batch) {
    const md_gl_points_t* p = &batch->points;
    gl_batch_t u = {
        .has = (p->velocity.id ? HAS_VELOCITY : 0) | (p->radius.id ? HAS_RADIUS : 0) | (p->color.id ? HAS_COLOR : 0) |
               (p->flags.id ? HAS_FLAGS : 0) | (batch->subset ? HAS_VISIBLE : 0) | (p->pick.id ? HAS_PICK : 0) |
               (p->source.id ? HAS_SOURCE : 0),
        .prim_count  = batch->count,
        .block_count = (uint32_t)MD_DIV_UP(batch->count, BLOCK),
        .block_list  = -1,
        .pick_points = batch->pick_points,
        .pick_prims  = batch->pick_prims,
        .first       = batch->first,
        .max_d2      = batch->max_length > 0.0f ? batch->max_length * batch->max_length : FLT_MAX,
    };
    md_gl_coloring_t coloring = {0};
    switch (batch->kind) {
    case MD_GL_SPHERES:
        u.radius = batch->spheres.scale;
        break;
    case MD_GL_STICKS: {
        const md_gl_sticks_t* s = &batch->sticks;
        u.has |= (s->index.count ? HAS_INDEX : 0) | (s->style.id ? HAS_STYLE : 0);
        u.radius = s->radius;
        u.spread = s->spread;
        u.end_radius = s->end_radius;
        u.end_radius_scale = s->end_radius_scale;
        for (uint32_t i = 0; i < s->style_count; ++i) {
            u.style[i][0] = s->styles[i].radius;
            u.style[i][1] = s->styles[i].dash;
            u.style[i][2] = s->styles[i].gap;
            u.style[i][3] = (float)s->styles[i].shape;
        }
        coloring = s->coloring;
        break;
    }
    case MD_GL_CIRCLES:
        u.radius = batch->circles.radius;
        u.spread = batch->circles.spread;
        coloring = batch->circles.coloring;
        break;
    case MD_GL_SLABS:
        u.radius = batch->slabs.radius;
        u.plate  = batch->slabs.radius * MD_CLAMP(batch->slabs.plate, 0.0f, 1.0f);
        break;
    case MD_GL_SPLINES:
        md_memcpy(u.scale, batch->splines.scale, sizeof(batch->splines.scale));
        break;
    case MD_GL_LINES:
        u.radius = 0.5f * batch->lines.width;
        break;
    case MD_GL_TRIANGLES:
        u.has |= batch->triangles.normal.id ? HAS_NORMAL : 0;
        break;
    case MD_GL_SADDLES:
    case MD_GL_PROBES:
        u.radius = batch->ses.surface->probe_radius;
        coloring = batch->ses.coloring;
        break;
    }
    u.color_mode      = (uint32_t)coloring.mode;
    u.color_sharpness = coloring.sharpness;
    u.color_uniform   = coloring.uniform;
    return u;
}

// COPIES. A transform and its previous one, as the shaders read them (common_vert.glsl): the rows of both
#define INSTANCE_TEXELS 6

static void instance_push(md_array(md_float4_t)* data, const md_float4x4_t* T, const md_float4x4_t* T_prev, md_allocator_i* alloc) {
    const md_float4x4_t* M[2] = {T, T_prev};
    for (int k = 0; k < 2; ++k) {
        for (int r = 0; r < 3; ++r) {
            const md_float4_t row = {M[k]->elem[0][r], M[k]->elem[1][r], M[k]->elem[2][r], M[k]->elem[3][r]};
            md_array_push(*data, row, alloc);
        }
    }
}

// NULL for one where the points are
static md_float4x4_t copy_transform(const float* transforms, uint32_t i) {
    return transforms ? md_float4x4_load(transforms + 16 * (size_t)i) : md_float4x4_ident();
}

// Copies of a batch which are drawn together. Of a spline those whose chains have the same levels of detail, and which are
// mirror images or not: the meshes of these face the other way. Of the rest all.
typedef struct {
    uint32_t       inst_base;
    uint32_t       inst_count;
    const uint8_t* chain_lod;   // [chain_count] Level of detail of each chain, or SPLINE_LOD_CULLED
    bool           mirrored;
} group_t;

typedef struct {
    const md_gl_batch_t* batch;
    gl_batch_t uniforms;
    uint32_t   group_count;
    group_t*   groups;
    uint32_t*  blocks;          // The blocks to draw, in order. NULL: all
    uint32_t   block_count;
} draw_t;

// The blocks of a batch which have a point that may be shown, as far as the CPU knows: one of its subset, and of the marks one
// which is marked. This only saves work, what is shown is up to the shaders. False for none.
static bool draw_find_blocks(draw_t* draw, bool marks, md_allocator_i* alloc) {
    const md_gl_batch_t*  batch  = draw->batch;
    const md_gl_subset_t* subset = batch->subset;
    const md_gl_subset_t* marked = marks && batch->points.marked.count ? &batch->points.marked : NULL;
    // A subset and marks are of the sources, which a block does not know its span of
    if ((!subset && !marked) || batch->points.source.id) return true;

    const bool spline = batch->kind == MD_GL_SPLINES;
    const md_gl_index_t* index = batch_index(batch);
    const uint32_t* span  = spline ? batch->splines.spline->span : index ? index->span : NULL;
    const uint32_t  first = spline ? 0 : batch->first;
    const uint32_t  count = spline ? batch->splines.spline->count : batch->count;
    const uint32_t  per   = batch->kind == MD_GL_SPHERES ? 1 : batch->kind == MD_GL_TRIANGLES ? 3 : 2;     // Points, without an index

    const uint32_t block_count = (uint32_t)MD_DIV_UP(count, BLOCK);
    draw->blocks = md_alloc(alloc, block_count * sizeof(uint32_t));
    for (uint32_t b = 0; b < block_count; ++b) {
        const uint32_t beg = first + b * BLOCK;
        const uint32_t end = first + MD_MIN(count, (b + 1) * BLOCK);
        uint32_t lo = beg * per;
        uint32_t hi = end * per - 1;
        if (span) {
            // Its blocks are from 0 on, those of the batch from the first: of two of them
            const uint32_t i = beg / BLOCK;
            const uint32_t k = (end - 1) / BLOCK;
            lo = MD_MIN(span[2 * i + 0], span[2 * k + 0]);
            hi = MD_MAX(span[2 * i + 1], span[2 * k + 1]);
        }
        if (lo > hi || (subset && !subset_any(subset, lo, hi)) || (marked && !subset_any(marked, lo, hi))) continue;
        draw->blocks[draw->block_count++] = b;
    }
    return draw->block_count > 0;
}

// The groups of the visible copies of a spline, and in member the group of each. Returns how many.
static uint32_t spline_groups(group_t* groups, uint32_t* member, const uint32_t* visible, uint32_t visible_count, const float* transforms, const md_gl_batch_t* batch,
                              const md_float4x4_t* world_to_clip, float viewport_half_height, md_allocator_i* alloc) {
    const md_gl_spline_t* spline = batch->splines.spline;
    const spline_mesh_t*  meshes = ctx.spline_mesh[batch->splines.profile];
    const float extent = spline_extent(batch);

    // The same level of detail for all chains, shared by the copies which have it
    uint8_t* uniform[SPLINE_LOD_COUNT] = {0};
    uint32_t group_count = 0;
    for (uint32_t v = 0; v < visible_count; ++v) {
        const md_float4x4_t T       = copy_transform(transforms, visible[v]);
        const md_float4x4_t to_clip = md_float4x4_mul(*world_to_clip, T);
        view_t view = view_make(&to_clip, viewport_half_height);
        if (capture.active) {
            view.captured = true;
            view.eye = md_float3_from_float4(md_float4x4_mul_float4(md_float4x4_inverse(T), md_float4_from_float3(md_float3_load(capture.desc.eye), 1.0f)));
            spline_errors(view.error, batch, meshes);
        }

        uint8_t* lod;
        const int u = spline_uniform_lod(spline, meshes, extent, &view);
        if (u >= 0 && uniform[u]) {
            lod = uniform[u];
        } else {
            lod = md_alloc(alloc, spline->chain_count);
            if (u >= 0) {
                for (uint32_t c = 0; c < spline->chain_count; ++c) {
                    lod[c] = spline_chain_size(spline, c) < 2 ? SPLINE_LOD_CULLED : (uint8_t)u;
                }
                uniform[u] = lod;
            } else {
                spline_chain_lod(lod, spline, meshes, extent, &view);
            }
        }
        const bool mirrored = md_float3x3_determinant(md_float3x3_from_float4x4(T)) < 0.0f;

        uint32_t g = 0;
        while (g < group_count && !(groups[g].mirrored == mirrored && (groups[g].chain_lod == lod || md_memcmp(groups[g].chain_lod, lod, spline->chain_count) == 0))) ++g;
        if (g == group_count) {
            groups[group_count++] = (group_t){.chain_lod = lod, .mirrored = mirrored};
        }
        member[v] = g;
    }
    return group_count;
}

// Of a capture: one group for all copies, each chain as fine as any of them has it
static uint32_t spline_groups_join(group_t* groups, uint32_t group_count, uint32_t chain_count, md_allocator_i* alloc) {
    uint8_t* lod = md_alloc(alloc, chain_count);
    for (uint32_t c = 0; c < chain_count; ++c) {
        lod[c] = groups[0].chain_lod[c];
        for (uint32_t g = 1; g < group_count; ++g) lod[c] = MD_MIN(lod[c], groups[g].chain_lod[c]);
    }
    groups[0] = (group_t){.chain_lod = lod};
    return 1;
}

// What a capture tells of the splines of a batch
static void capture_note_splines(const md_gl_batch_t* batch, const group_t* groups, uint32_t group_count, const uint32_t* member, uint32_t member_count) {
    const uint32_t chain_count = batch->splines.spline->chain_count;
    float error[SPLINE_LOD_COUNT];
    spline_errors(error, batch, ctx.spline_mesh[batch->splines.profile]);
    for (uint32_t g = 0; g < group_count; ++g) {
        capture.info.detail = md_hash64(groups[g].chain_lod, chain_count, capture.info.detail);
        for (uint32_t c = 0; c < chain_count; ++c) {
            if (groups[g].chain_lod[c] != SPLINE_LOD_CULLED) capture.info.error = MD_MAX(capture.info.error, error[groups[g].chain_lod[c]]);
        }
    }
    capture.info.detail = md_hash64(member, member_count * sizeof(uint32_t), capture.info.detail);
}

// The copies of the batch of a draw which are in view, pushed to the instances group by group
static void draw_add_copies(draw_t* draw, md_array(md_float4_t)* instances, const view_t* view, const md_float4x4_t* world_to_clip, float viewport_half_height, md_allocator_i* alloc) {
    const md_gl_batch_t*  batch  = draw->batch;
    const md_gl_copies_t* copies = &batch->copies;
    const bool     copied = copies->count > 0 && copies->transforms;
    const uint32_t count  = copied ? copies->count : 1;
    const float*   curr   = copied ? copies->transforms : NULL;
    const float*   prev   = copied && copies->prev_transforms ? copies->prev_transforms : curr;
    const bool     once   = capture_once(batch);

    const md_float3_t* box = batch->subset && box_known(batch->subset->box) ? batch->subset->box : batch->points.box;
    const bool  bounded = box_known(box);
    const float reach   = batch_reach(batch);

    uint32_t* visible = md_alloc(alloc, count * sizeof(uint32_t));
    uint32_t  visible_count = 0;
    for (uint32_t i = 0; i < count; ++i) {
        const md_float4x4_t T = copy_transform(curr, i);
        if (bounded && box_out_of_view(view, &T, box[0], box[1], reach)) continue;
        visible[visible_count++] = i;
    }
    if (visible_count == 0) return;

    uint32_t* member = md_alloc(alloc, visible_count * sizeof(uint32_t));
    draw->groups = md_alloc(alloc, visible_count * sizeof(group_t));
    if (batch->kind == MD_GL_SPLINES) {
        draw->group_count = spline_groups(draw->groups, member, visible, visible_count, curr, batch, world_to_clip, viewport_half_height, alloc);
        if (once) {
            draw->group_count = spline_groups_join(draw->groups, draw->group_count, batch->splines.spline->chain_count, alloc);
            md_memset(member, 0, visible_count * sizeof(uint32_t));
        }
        if (capture.active) capture_note_splines(batch, draw->groups, draw->group_count, member, visible_count);
    } else {
        draw->group_count = 1;
        draw->groups[0] = (group_t){0};
        md_memset(member, 0, visible_count * sizeof(uint32_t));
    }

    if (once) {
        const md_float4x4_t T = md_float4x4_ident();
        draw->groups[0].inst_base  = (uint32_t)(md_array_size(*instances) / INSTANCE_TEXELS);
        draw->groups[0].inst_count = 1;
        instance_push(instances, &T, &T, alloc);
        return;
    }
    for (uint32_t g = 0; g < draw->group_count; ++g) {
        group_t* group = &draw->groups[g];
        group->inst_base = (uint32_t)(md_array_size(*instances) / INSTANCE_TEXELS);
        for (uint32_t v = 0; v < visible_count; ++v) {
            if (member[v] != g) continue;
            const md_float4x4_t T      = copy_transform(curr, visible[v]);
            const md_float4x4_t T_prev = copy_transform(prev, visible[v]);
            instance_push(instances, &T, &T_prev, alloc);
            group->inst_count += 1;
        }
    }
}

// Draws per_copy instances of the bound indices for each copy of a group. gl_InstanceID is a signed int: the copies in as
// few draws as keep it within that.
static void draw_instances(const program_t* program, const md_gl_batch_t* batch, const group_t* group, uint32_t index_count, uint32_t per_copy) {
    uint32_t per_draw = MD_MAX(1u, (uint32_t)(INT32_MAX / per_copy));
    if (capture.active) per_draw = (uint32_t)MD_CLAMP(CAPTURE_BYTES / (MD_MAX(capture_layout[batch->kind].size, 1) * index_count * per_copy), 1, per_draw);
    for (uint32_t i = 0; i < group->inst_count; i += per_draw) {
        const uint32_t n = MD_MIN(per_draw, group->inst_count - i);
        glUniform1i(program->instance_base, (GLint)(group->inst_base + i));
        if (capture.active) {
            capture_solids(batch, index_count, per_copy * n);
            continue;
        }
        glDrawElementsInstanced(GL_TRIANGLES, (GLsizei)index_count, GL_UNSIGNED_SHORT, 0, (GLsizei)(per_copy * n));
    }
}

// One instance of the mesh per control point and copy, consecutive chains of the same level of detail together, and of these
// only the blocks of the draw, if it lists them. A group of mirror images is drawn with the other front face, as its
// triangles turn the other way.
static void draw_splines(const program_t* program, const draw_t* draw, GLint front_face) {
    const md_gl_batch_t*  batch  = draw->batch;
    const md_gl_spline_t* spline = batch->splines.spline;
    for (uint32_t g = 0; g < draw->group_count; ++g) {
        const group_t* group = &draw->groups[g];
        if (group->mirrored) glFrontFace(front_face == GL_CCW ? GL_CW : GL_CCW);

        for (uint32_t lod = 0; lod < SPLINE_LOD_COUNT; ++lod) {
            const spline_mesh_t* mesh = &ctx.spline_mesh[batch->splines.profile][lod];
            bool     bound = false;
            uint32_t block = 0;     // Of the list, the first which is not behind
            for (uint32_t c = 0; c < spline->chain_count;) {
                if (group->chain_lod[c] != lod) {
                    ++c;
                    continue;
                }
                uint32_t beg = spline->chain_offset[c];
                while (c < spline->chain_count && group->chain_lod[c] == lod) ++c;
                const uint32_t end = spline->chain_offset[c];

                if (!bound) {
                    glUniform4ui(program->mesh, mesh->segments, mesh->profile_count, mesh->outline_count, mesh->cap_detail);
                    glUniform2ui(program->rings, SPLINE_SEGMENTS, SPLINE_SEGMENTS / mesh->segments);
                    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, mesh->index_buffer);
                    bound = true;
                }

                while (beg < end) {
                    uint32_t stop = end;
                    if (draw->blocks) {
                        const uint32_t* blocks = draw->blocks;
                        while (block < draw->block_count && (blocks[block] + 1) * BLOCK <= beg) ++block;
                        if (block == draw->block_count || blocks[block] * BLOCK >= end) break;
                        beg = MD_MAX(beg, blocks[block] * BLOCK);
                        while (block + 1 < draw->block_count && blocks[block + 1] == blocks[block] + 1 && blocks[block + 1] * BLOCK < end) ++block;
                        stop = MD_MIN(end, (blocks[block] + 1) * BLOCK);
                    }
                    const uint32_t most = capture.active ? (uint32_t)MD_MAX(CAPTURE_BYTES / (sizeof(capture_vertex_t) * mesh->index_count), 1) : UINT32_MAX;
                    while (beg < stop) {
                        const uint32_t count = MD_MIN(stop - beg, most);
                        glUniform2ui(program->run, beg, count);
                        draw_instances(program, batch, group, mesh->index_count, count);
                        beg += count;
                    }
                }
            }
        }
        if (group->mirrored) glFrontFace((GLenum)front_face);
    }
}

static void draw_batch(const program_t programs[PROGRAM_COUNT], const draw_t* draw, GLint front_face) {
    const md_gl_batch_t*  batch  = draw->batch;
    const md_gl_points_t* points = &batch->points;

    uint32_t       kind    = 0;
    md_gl_buffer_t prim[3] = {0};
    md_gl_buffer_t normal  = {0};
    switch (batch->kind) {
    case MD_GL_SPHERES:
        kind    = PROGRAM_SPHERE;
        break;
    case MD_GL_STICKS:
        kind    = PROGRAM_STICK;
        prim[0] = batch->sticks.index.buffer;
        prim[1] = batch->sticks.style;
        prim[2] = batch->sticks.ref;
        break;
    case MD_GL_CIRCLES:
        kind    = PROGRAM_CIRCLE;
        prim[0] = batch->circles.index.buffer;
        break;
    case MD_GL_SLABS:
        kind    = PROGRAM_SLAB;
        prim[0] = batch->slabs.index.buffer;
        break;
    case MD_GL_SPLINES:
        kind    = PROGRAM_SPLINE + batch->splines.profile;
        prim[0] = batch->splines.spline->rings;
        prim[1] = batch->splines.spline->points_oriented;
        prim[2] = batch->splines.spline->neighbors;
        break;
    case MD_GL_LINES:
        kind    = PROGRAM_LINE;
        break;
    case MD_GL_TRIANGLES:
        kind    = PROGRAM_TRIANGLE;
        normal  = batch->triangles.normal;
        break;
    case MD_GL_SADDLES:
        kind    = PROGRAM_SADDLE;
        prim[0] = batch->ses.surface->saddles.buffer;
        prim[1] = batch->ses.surface->probes.buffer;
        break;
    case MD_GL_PROBES:
        kind    = PROGRAM_PROBE;
        prim[1] = batch->ses.surface->probes.buffer;
        prim[2] = batch->ses.surface->near_probe;
        break;
    }
    const program_t* program = &programs[kind];

    glUseProgram(program->id);
    unit_bind(UNIT_POINT_XYZ,      points->xyz,      false);
    unit_bind(UNIT_POINT_VELOCITY, points->velocity, false);
    unit_bind(UNIT_POINT_RADIUS,   points->radius,   false);
    unit_bind(UNIT_POINT_COLOR,    points->color,    false);
    unit_bind(UNIT_POINT_FLAGS,    points->flags,    true);
    unit_bind(UNIT_POINT_VISIBLE,  batch->subset ? batch->subset->visible : (md_gl_buffer_t){0}, true);
    unit_bind(UNIT_POINT_PICK,     points->pick,     true);
    unit_bind(UNIT_POINT_SOURCE,   points->source,   true);
    unit_bind(UNIT_PRIM + 0, prim[0], true);
    unit_bind(UNIT_PRIM + 1, prim[1], true);
    unit_bind(UNIT_PRIM + 2, prim[2], true);
    unit_bind(UNIT_NORMAL,   normal,  false);

    if (batch->kind == MD_GL_SPLINES) {
        draw_splines(program, draw, front_face);
    } else {
        glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, capture.active ? ctx.quad_index_capture : ctx.quad_index);
        draw_instances(program, batch, &draw->groups[0], BLOCK * (capture.active ? 3 : 6), draw->uniforms.block_count);
        if (kind == PROGRAM_PROBE && !capture.active) {
            program = &programs[PROGRAM_PROBE_CUT];
            glUseProgram(program->id);
            draw_instances(program, batch, &draw->groups[0], BLOCK * 6, draw->uniforms.block_count);
        }
    }
}

static void frame_draw(const md_gl_frame_t* frame, bool marks) {
    MD_ASSERT(frame);
    if (!ctx.vao) {
        MD_LOG_ERROR("MD GL has not been initialized");
        return;
    }
    if (!frame->camera.view || !frame->camera.proj) {
        MD_LOG_ERROR("A frame needs a view and a projection");
        return;
    }

    if (marks && capture.active) return;

    md_gl_section_push(marks ? "MD GL MARKS" : "MD GL DRAW");
    md_temp_scope_t temp = md_temp_begin();
    md_allocator_i* alloc = md_temp_allocator(temp);

    GLint viewport[4] = {0};
    glGetIntegerv(GL_VIEWPORT, viewport);
    float half_height = (float)viewport[3] * 0.5f;

    // A capture is of a view of its own: along z, all in it, its view space the world
    md_gl_frame_t captured;
    md_float4x4_t capture_view = md_float4x4_ident(), capture_proj = md_float4x4_ident();
    if (capture.active) {
        capture_proj.elem[0][0] = capture_proj.elem[1][1] = 1.0f / CAPTURE_EXTENT;
        capture_proj.elem[2][2] = -1.0f / CAPTURE_EXTENT;
        captured = *frame;
        captured.camera = (md_gl_camera_t){.view = &capture_view.elem[0][0], .proj = &capture_proj.elem[0][0]};
        frame = &captured;
    }

    // What there is to draw, of all batches: the copies in view, the lists of blocks, the uniforms. The splines are evaluated
    // here, those whose points moved since they were last drawn.
    const gl_frame_t uniforms = frame_uniforms(frame, (float)viewport[2], (float)viewport[3]);
    const view_t     view     = view_make(&uniforms.world_to_clip, half_height);
    const bool       ortho    = is_ortho(&uniforms.view_to_clip);

    draw_t*  draws      = md_alloc(alloc, MD_MAX(frame->batch_count, 1) * sizeof(draw_t));
    uint32_t draw_count = 0;
    bool     mirrored   = false;
    md_array(md_float4_t) instances = 0;
    md_array(uint32_t)    blocks    = 0;

    for (size_t i = 0; i < frame->batch_count; ++i) {
        const md_gl_batch_t* batch = &frame->batches[i];
        if (!batch_valid(batch)) continue;

        draw_t draw = { .batch = batch, .uniforms = batch_uniforms(batch) };
        if (!draw_find_blocks(&draw, marks, alloc)) continue;
        draw_add_copies(&draw, &instances, &view, &uniforms.world_to_clip, half_height, alloc);
        if (draw.group_count == 0) continue;
        for (uint32_t g = 0; g < draw.group_count; ++g) {
            mirrored |= draw.groups[g].mirrored;
        }
        if (batch->kind == MD_GL_SPLINES) {
            if (batch->splines.spline->stale) {
                md_gl_section_push("Evaluate Splines");
                spline_evaluate(batch->splines.spline, &batch->points);
                md_gl_section_pop();
            }
        } else if (draw.blocks) {
            draw.uniforms.block_list  = (int32_t)md_array_size(blocks);
            draw.uniforms.block_count = draw.block_count;
            md_array_push_array(blocks, draw.blocks, draw.block_count, alloc);
        }
        draws[draw_count++] = draw;
    }

    if (draw_count > 0) {
        md_gl_buffer_set(&ctx.instances, MD_GL_F32X4, md_array_size(instances), instances);
        if (md_array_size(blocks) > 0) {
            md_gl_buffer_set(&ctx.blocks, MD_GL_U32, md_array_size(blocks), blocks);
        }

        const size_t align      = (size_t)MD_MAX(ctx.uniform_align, 16);
        const size_t frame_size = MD_DIV_UP(sizeof(gl_frame_t), align) * align;
        const size_t batch_size = MD_DIV_UP(sizeof(gl_batch_t), align) * align;
        const size_t total_size = frame_size + draw_count * batch_size;
        char* data = md_alloc(alloc, total_size);
        md_memcpy(data, &uniforms, sizeof(gl_frame_t));
        for (uint32_t i = 0; i < draw_count; ++i) {
            md_memcpy(data + frame_size + i * batch_size, &draws[i].uniforms, sizeof(gl_batch_t));
        }
        glBindBuffer(GL_UNIFORM_BUFFER, ctx.uniform_buffer);
        glBufferData(GL_UNIFORM_BUFFER, (GLsizeiptr)total_size, data, GL_STREAM_DRAW);
        glBindBufferRange(GL_UNIFORM_BUFFER, BINDING_FRAME, ctx.uniform_buffer, 0, sizeof(gl_frame_t));

        // The front face of the caller, asked for only when it is changed: a query may wait for a driver of its own thread
        GLint front_face = GL_CCW;
        if (mirrored) glGetIntegerv(GL_FRONT_FACE, &front_face);

        GLint clip_origin = GL_LOWER_LEFT, clip_depth = GL_NEGATIVE_ONE_TO_ONE;
        if (ctx.clip_control) {
            glGetIntegerv(GL_CLIP_ORIGIN, &clip_origin);
            glGetIntegerv(GL_CLIP_DEPTH_MODE, &clip_depth);
            glClipControl((GLenum)clip_origin, GL_ZERO_TO_ONE);
        }

        glBindVertexArray(ctx.vao);
        unit_bind(UNIT_INSTANCES, ctx.instances, false);
        unit_bind(UNIT_BLOCKS,    ctx.blocks,    true);
        static const char* const kind_name[] = {"Spheres", "Sticks", "Circles", "Slabs", "Splines", "Lines", "Triangles", "Saddles", "Probes"};
        for (uint32_t i = 0; i < draw_count; ++i) {
            const md_gl_prim_t kind = draws[i].batch->kind;
            if (i == 0 || draws[i - 1].batch->kind != kind) md_gl_section_push(kind_name[kind]);
            glBindBufferRange(GL_UNIFORM_BUFFER, BINDING_BATCH, ctx.uniform_buffer, (GLintptr)(frame_size + i * batch_size), sizeof(gl_batch_t));
            draw_batch(ctx.program[marks][ortho], &draws[i], front_face);
            if (i + 1 == draw_count || draws[i + 1].batch->kind != kind) md_gl_section_pop();
        }

        glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, 0);
        glBindBuffer(GL_UNIFORM_BUFFER, 0);
        glBindVertexArray(0);
        glUseProgram(0);
        units_unbind(UNIT_COUNT);
        if (ctx.clip_control) glClipControl((GLenum)clip_origin, (GLenum)clip_depth);
    }

    md_temp_end(temp);
    md_gl_section_pop();
}

void md_gl_draw(const md_gl_frame_t* frame) {
    frame_draw(frame, false);
}

void md_gl_draw_marks(const md_gl_frame_t* frame) {
    frame_draw(frame, true);
}
