#include <md_gl.h>
#include <md_gl_surface.h>
#include <md_gl_util.h>

#include <core/md_common.h>
#include <core/md_log.h>
#include <core/md_allocator.h>
#include <core/md_hash.h>
#include <core/md_vec_math.h>
#include <core/md_point_field.h>
#include <core/md_sphere_union.h>
#include <md_ses.h>

#include <md_gl_api.h>

#include <float.h>
#include <math.h>
#include <string.h>

#include <gl_surface_shaders.inl>

// A frame is five passes over the surfaces (surface_pass.frag): two layers peeled exactly, the stochastic depth behind them, the
// transmittance in front of each of those and where the ray entered what it is in there, the radiance times visibility. Each is a
// program of its own, into a target of a sample per pixel. Then one pass into the mean (surface_mean.frag) that also puts it over the
// caller's target: once the mean is kept, or in the first frame of a view, that alone. All of it is over the pixels the bounds of the
// surfaces cover.
//
// The frames are independent estimates of the composite, and the history has their mean, which antialiases the edges: it is of the
// caller's jittered projections, or when there are none of a jitter of its own over the pixel. The caller's moves the edges of the
// opaque scene as well, and what goes over it has to be of the frames with the same surface behind: the mean is of those alone, and has
// the distance of that surface beside it.

// ### CONSTANTS ###

#define SMOOTH_FRAMES    4          // The first ones of a view are smoothed (surface_mean.frag): few of MD_GL_SURFACES_MAX_FRAMES, so the mean
#define SMOOTH_RADIUS    2          // of all is as sharp as without
#define BLUE_NOISE_SIZE  64         // Must match surface_pass.frag

// How far a triangle drawn without curving it may be off the curve, in pixels
#define FLAT_TOLERANCE         0.25f    // Must match PATCH_TOLERANCE in surface_patch.glsl
#define FLAT_TOLERANCE_MOVING  1.0f
#define FLAT_TOLERANCE_PASSING 2.0f

// ### CONTEXT ###

typedef enum {                      // Must match surface_pass.frag. In the order they are drawn
    PASS_PEEL0,
    PASS_PEEL1,
    PASS_DEPTH,
    PASS_TRANSMITTANCE,
    PASS_ACCUMULATE,
    PASS_OPAQUE,                    // Into the G-buffer, apart from those before it
    PASS_COUNT,
} pass_t;

typedef enum {                      // What the programs of a pass differ by
    GEOMETRY_CURVED,                // The triangles of a mesh, divided
    GEOMETRY_FLAT,                  // and as they are
    GEOMETRY_SPHERES,
    GEOMETRY_SADDLES,               // Between those. Its programs are made when there are any for the first time
    GEOMETRY_COUNT,
} geometry_t;

enum {
    U_MODEL, U_VIEW, U_PROJ, U_INV_VIEW, U_INV_PROJ, U_INV_RES, U_ORTHO, U_NEAR,
    U_COLOR, U_COLORING, U_WORLD_TO_VOLUME, U_FIELD_BEG, U_FIELD_INV_EXT,
    U_USE_DEPTH, U_FRAME, U_SURFACE_ID, U_EYE_OUTSIDE,
    U_TAU, U_MEDIUM_ID, U_MEDIUM_COUNT, U_BOUNDS_MIN, U_BOUNDS_MAX,
    U_LIGHT_DIR, U_DIR_RADIANCE, U_SKY_RADIANCE, U_GROUND_RADIANCE, U_ROUGHNESS, U_F0,
    U_BASIC, U_BASIC_AMBIENT, U_BASIC_SPECULAR, U_BASIC_LIGHT, U_LINEAR_COLORS,
    U_ISOLINE_COUNT, U_ISOLINE_VALUES, U_ISOLINE_COLORS, U_ISOLINE_HOVER, U_ISOLINE_HOVER_VALUE, U_ISOLINE_WIDTH,
    U_POINT_ORIGIN, U_POINT_CELL_SIZE, U_POINT_DIM, U_SIDES, U_PICK, U_PROBE_RADIUS,
    MESH_UNIFORM_COUNT,
};

static const char* const mesh_uniforms[MESH_UNIFORM_COUNT] = {
    [U_MODEL] = "u_model", [U_VIEW] = "u_view", [U_PROJ] = "u_proj", [U_INV_VIEW] = "u_inv_view", [U_INV_PROJ] = "u_inv_proj",
    [U_INV_RES] = "u_inv_res", [U_ORTHO] = "u_ortho", [U_NEAR] = "u_near",
    [U_COLOR] = "u_color", [U_COLORING] = "u_coloring", [U_WORLD_TO_VOLUME] = "u_world_to_volume", [U_FIELD_BEG] = "u_field_beg",
    [U_FIELD_INV_EXT] = "u_field_inv_ext",
    [U_USE_DEPTH] = "u_use_depth", [U_FRAME] = "u_frame", [U_SURFACE_ID] = "u_surface_id", [U_EYE_OUTSIDE] = "u_eye_outside",
    [U_TAU] = "u_tau", [U_MEDIUM_ID] = "u_medium_id", [U_MEDIUM_COUNT] = "u_medium_count", [U_BOUNDS_MIN] = "u_bounds_min",
    [U_BOUNDS_MAX] = "u_bounds_max",
    [U_LIGHT_DIR] = "u_light_dir", [U_DIR_RADIANCE] = "u_dir_radiance", [U_SKY_RADIANCE] = "u_sky_radiance",
    [U_GROUND_RADIANCE] = "u_ground_radiance", [U_ROUGHNESS] = "u_roughness", [U_F0] = "u_F0",
    [U_BASIC] = "u_basic", [U_BASIC_AMBIENT] = "u_basic_ambient", [U_BASIC_SPECULAR] = "u_basic_specular", [U_BASIC_LIGHT] = "u_basic_light",
    [U_LINEAR_COLORS] = "u_linear_colors",
    [U_ISOLINE_COUNT] = "u_isoline_count", [U_ISOLINE_VALUES] = "u_isoline_values", [U_ISOLINE_COLORS] = "u_isoline_colors",
    [U_ISOLINE_HOVER] = "u_isoline_hover",
    [U_ISOLINE_HOVER_VALUE] = "u_isoline_hover_value", [U_ISOLINE_WIDTH] = "u_isoline_width",
    [U_POINT_ORIGIN] = "u_point_origin", [U_POINT_CELL_SIZE] = "u_point_cell_size", [U_POINT_DIM] = "u_point_dim", [U_SIDES] = "u_sides", [U_PICK] = "u_pick",
    [U_PROBE_RADIUS] = "u_probe_radius",
};

// Their textures, each at the unit which is its place here
enum {
    UNIT_SCENE_DEPTH, UNIT_OPTICAL_DEPTH, UNIT_COLOR_VOLUME, UNIT_FIELD, UNIT_FIELD_COLORMAP, UNIT_BLUE_NOISE,
    UNIT_PEEL_DEPTH0, UNIT_PEEL_DEPTH1, UNIT_PEEL_OPACITY, UNIT_STOCHASTIC_DEPTH, UNIT_MEDIUM_LAST, UNIT_MEDIUM_FIRST,
    // Buffers. The first five are those of the vertex shader alone: the fragment shader has 16 at most
    UNIT_BUFFERS,
    UNIT_SPHERE = UNIT_BUFFERS, UNIT_SPHERE_INDEX, UNIT_SPHERE_COLOR, UNIT_CAP_OFFSET, UNIT_SADDLE, UNIT_CAP, UNIT_POINT, UNIT_POINT_CELL,
    MESH_UNIT_COUNT,
};

static const char* const mesh_samplers[MESH_UNIT_COUNT] = {
    [UNIT_SCENE_DEPTH] = "u_tex_depth", [UNIT_OPTICAL_DEPTH] = "u_tex_od", [UNIT_COLOR_VOLUME] = "u_tex_color_volume",
    [UNIT_FIELD] = "u_tex_field", [UNIT_FIELD_COLORMAP] = "u_tex_field_colormap", [UNIT_BLUE_NOISE] = "u_tex_blue_noise",
    [UNIT_PEEL_DEPTH0] = "u_tex_peel_depth0", [UNIT_PEEL_DEPTH1] = "u_tex_peel_depth1", [UNIT_PEEL_OPACITY] = "u_tex_peel_opacity",
    [UNIT_STOCHASTIC_DEPTH] = "u_tex_stochastic_depth", [UNIT_MEDIUM_LAST] = "u_tex_medium_last", [UNIT_MEDIUM_FIRST] = "u_tex_medium_first",
    [UNIT_SPHERE] = "u_sphere", [UNIT_SPHERE_INDEX] = "u_sphere_index", [UNIT_SPHERE_COLOR] = "u_sphere_color", [UNIT_CAP_OFFSET] = "u_cap_offset",
    [UNIT_SADDLE] = "u_saddle",
    [UNIT_CAP] = "u_cap", [UNIT_POINT] = "u_point", [UNIT_POINT_CELL] = "u_point_cell",
};

enum {
    U_MEAN_USE_DEPTH, U_MEAN_PROJ_ZW, U_MEAN_PIXEL_SIZE, U_MEAN_USE_DISTANCE, U_MEAN_SMOOTH, U_MEAN_WEIGHT,
    MEAN_UNIFORM_COUNT,
};

static const char* const mean_uniforms[MEAN_UNIFORM_COUNT] = {
    [U_MEAN_USE_DEPTH] = "u_use_depth", [U_MEAN_PROJ_ZW] = "u_proj_zw", [U_MEAN_PIXEL_SIZE] = "u_pixel_size",
    [U_MEAN_USE_DISTANCE] = "u_use_distance", [U_MEAN_SMOOTH] = "u_smooth", [U_MEAN_WEIGHT] = "u_weight",
};

enum {
    MEAN_UNIT_COLOR, MEAN_UNIT_TRANSMITTANCE, MEAN_UNIT_SCENE_DEPTH, MEAN_UNIT_FRAME_COLOR, MEAN_UNIT_FRAME_TRANSMITTANCE,
    MEAN_UNIT_FRAME_BEHIND, MEAN_UNIT_PEEL_DEPTH0, MEAN_UNIT_PEEL_DEPTH1, MEAN_UNIT_PEEL_OPACITY,
    MEAN_UNIT_COUNT,
};

static const char* const mean_samplers[MEAN_UNIT_COUNT] = {
    [MEAN_UNIT_COLOR] = "u_tex_history_color", [MEAN_UNIT_TRANSMITTANCE] = "u_tex_history_t", [MEAN_UNIT_SCENE_DEPTH] = "u_tex_depth",
    [MEAN_UNIT_FRAME_COLOR] = "u_tex_color", [MEAN_UNIT_FRAME_TRANSMITTANCE] = "u_tex_t", [MEAN_UNIT_FRAME_BEHIND] = "u_tex_behind",
    [MEAN_UNIT_PEEL_DEPTH0] = "u_tex_peel_depth0", [MEAN_UNIT_PEEL_DEPTH1] = "u_tex_peel_depth1", [MEAN_UNIT_PEEL_OPACITY] = "u_tex_peel_opacity",
};

// A uniform which a program does not have is at -1, which is ignored, so all of them are set up alike

typedef struct {
    GLuint id;
    GLint  loc[MESH_UNIFORM_COUNT];
} mesh_program_t;

typedef struct {
    GLuint id;
    GLint  loc[MEAN_UNIFORM_COUNT];
} mean_program_t;

struct md_gl_surfaces_t {
    mesh_program_t mesh[PASS_COUNT][GEOMETRY_COUNT];
    mean_program_t accumulate;              // The frame into the mean, and that over the caller's target
    mean_program_t composite;               // The mean as it is over it
    GLuint blue_noise;
    GLuint vao;                             // Empty, for the triangle over the view
    GLuint fbo;                             // Onto the caller's target
    bool   rehearsed[PASS_COUNT][2];        // Its meshes drawn both flat and not. [With media, which have other targets]
    bool   saddles_failed;                  // Their programs do not build, which was logged
};

// ### PROGRAMS ###

static void program_setup(GLuint id, GLint* loc, const char* const* uniforms, int uniform_count, const char* const* samplers, int sampler_count) {
    for (int i = 0; i < uniform_count; ++i) loc[i] = glGetUniformLocation(id, uniforms[i]);
    glUseProgram(id);
    for (int i = 0; i < sampler_count; ++i) glUniform1i(glGetUniformLocation(id, samplers[i]), i);
    glUseProgram(0);
}

static bool mesh_program_create(mesh_program_t* p, pass_t pass, geometry_t geometry) {
    static const char* const names[PASS_COUNT] = {
        "surfaces first peel", "surfaces second peel", "surfaces stochastic depth", "surfaces transmittance", "surfaces radiance", "surfaces opaque",
    };
    static const char* const defines[PASS_COUNT] = {
        "#define SURFACE_PASS 0\n", "#define SURFACE_PASS 1\n", "#define SURFACE_PASS 2\n", "#define SURFACE_PASS 3\n", "#define SURFACE_PASS 4\n",
        "#define SURFACE_PASS 5\n",
    };
    static const char* const variants[GEOMETRY_COUNT] = {
        [GEOMETRY_CURVED] = "\n", [GEOMETRY_FLAT] = "#define SURFACE_FLAT\n", [GEOMETRY_SPHERES] = "#define SURFACE_SPHERES\n", [GEOMETRY_SADDLES] = "#define SURFACE_SADDLES\n",
    };
    const md_str_t variant = md_str_from_cstr(variants[geometry]), nothing = MD_STR_LIT("\n");
    md_gl_program_desc_t desc = {
        .name = names[pass],
        .vert = {variant, MD_GL_SRC(surface_mesh_vert)},
        .frag = {variant, md_str_from_cstr(defines[pass]), pass == PASS_OPAQUE ? md_gl_gbuffer_glsl() : nothing, MD_GL_SRC(surface_shade_glsl),
                 geometry == GEOMETRY_SADDLES ? md_gl_ses_patch_glsl() : nothing, MD_GL_SRC(surface_pass_frag)},
    };
    if (geometry == GEOMETRY_CURVED) {
        desc.tesc[0] = desc.tese[0] = MD_GL_SRC(surface_patch_glsl);
        desc.tesc[1] = MD_GL_SRC(surface_mesh_tesc);
        desc.tese[1] = MD_GL_SRC(surface_mesh_tese);
    } else if (geometry == GEOMETRY_SPHERES || geometry == GEOMETRY_SADDLES) {
        desc.vert[1] = md_gl_sphere_bounds_glsl();
        desc.vert[2] = md_gl_ses_patch_glsl();
        desc.vert[3] = MD_GL_SRC(surface_spheres_vert);
    }
    p->id = md_gl_program_create(&desc);
    if (p->id) program_setup(p->id, p->loc, mesh_uniforms, MESH_UNIFORM_COUNT, mesh_samplers, MESH_UNIT_COUNT);
    return p->id != 0;
}

static bool mean_program_create(mean_program_t* p, const char* name, const char* defines) {
    static const char vert[] =
        "void main() {\n"
        "    uint idx = uint(gl_VertexID) % 3u;\n"
        "    gl_Position = vec4(float(idx & 1u) * 4.0 - 1.0, float((idx >> 1u) & 1u) * 4.0 - 1.0, 0.0, 1.0);\n"
        "}\n";
    p->id = md_gl_program_create(&(md_gl_program_desc_t){
        .name = name,
        .vert = {md_str_from_cstr(vert)},
        .frag = {md_str_from_cstr(defines), MD_GL_SRC(surface_mean_frag)},
    });
    if (p->id) program_setup(p->id, p->loc, mean_uniforms, MEAN_UNIFORM_COUNT, mean_samplers, MEAN_UNIT_COUNT);
    return p->id != 0;
}

// ### BLUE NOISE ###
//
// A threshold map, BLUE_NOISE_SIZE along either side and toroidal: the rank of each pixel in a void and cluster ordering (Ulichney
// 1993), as (rank + 0.5) / the number of them. Each threshold level is a pattern of evenly spread pixels, so any threshold keeps its
// pixels apart, and so does the map shifted by any offset.

#define NOISE_SIZE  BLUE_NOISE_SIZE
#define NOISE_COUNT (NOISE_SIZE * NOISE_SIZE)

typedef struct {
    float   energy[NOISE_COUNT];
    uint8_t on[NOISE_COUNT];
} noise_pattern_t;

typedef struct {
    float   kernel[NOISE_COUNT];    // A toroidal Gaussian, by offset
    int     rank[NOISE_COUNT];
    float   map[NOISE_COUNT];
    noise_pattern_t pattern, initial;
} noise_t;

static void noise_set(noise_t* n, int i, bool on) {
    const int   ix = i % NOISE_SIZE, iy = i / NOISE_SIZE;
    const float sign = on ? 1.0f : -1.0f;
    n->pattern.on[i] = on;
    for (int y = 0; y < NOISE_SIZE; ++y) {
        const int ky = ((y - iy) & (NOISE_SIZE - 1)) * NOISE_SIZE;
        for (int x = 0; x < NOISE_SIZE; ++x) {
            n->pattern.energy[y * NOISE_SIZE + x] += sign * n->kernel[ky + ((x - ix) & (NOISE_SIZE - 1))];
        }
    }
}

static int noise_tightest_cluster(const noise_pattern_t* p) {
    int best = -1;
    for (int i = 0; i < NOISE_COUNT; ++i) {
        if (p->on[i] && (best < 0 || p->energy[i] > p->energy[best])) best = i;
    }
    return best;
}

static int noise_largest_void(const noise_pattern_t* p) {
    int best = -1;
    for (int i = 0; i < NOISE_COUNT; ++i) {
        if (!p->on[i] && (best < 0 || p->energy[i] < p->energy[best])) best = i;
    }
    return best;
}

static GLuint blue_noise_create(void) {
    noise_t* n = md_alloc(md_get_heap_allocator(), sizeof(noise_t));
    md_memset(n, 0, sizeof(noise_t));

    const float sigma = 1.9f;
    for (int y = 0; y < NOISE_SIZE; ++y) {
        for (int x = 0; x < NOISE_SIZE; ++x) {
            const int dx = MD_MIN(x, NOISE_SIZE - x), dy = MD_MIN(y, NOISE_SIZE - y);
            n->kernel[y * NOISE_SIZE + x] = expf(-(float)(dx * dx + dy * dy) / (2.0f * sigma * sigma));
        }
    }

    // The initial pattern: a tenth of the pixels at random, relaxed until moving the tightest cluster to the largest void changes
    // nothing
    uint32_t rng = 0x9E3779B9u;
    const int num_initial = NOISE_COUNT / 10;
    for (int k = 0; k < num_initial;) {
        rng = rng * 1664525u + 1013904223u;
        const int i = (int)((rng >> 8) % (uint32_t)NOISE_COUNT);
        if (n->pattern.on[i]) continue;
        noise_set(n, i, true);
        ++k;
    }
    for (int iter = 0; iter < 4 * NOISE_COUNT; ++iter) {
        const int c = noise_tightest_cluster(&n->pattern);
        noise_set(n, c, false);
        const int v = noise_largest_void(&n->pattern);
        noise_set(n, v, true);
        if (v == c) break;
    }

    // The ranks below the initial: take the tightest clusters away. And above: fill the largest voids
    n->initial = n->pattern;
    for (int r = num_initial - 1; r >= 0; --r) {
        const int c = noise_tightest_cluster(&n->pattern);
        noise_set(n, c, false);
        n->rank[c] = r;
    }
    n->pattern = n->initial;
    for (int r = num_initial; r < NOISE_COUNT; ++r) {
        const int v = noise_largest_void(&n->pattern);
        noise_set(n, v, true);
        n->rank[v] = r;
    }
    for (int i = 0; i < NOISE_COUNT; ++i) n->map[i] = ((float)n->rank[i] + 0.5f) / (float)NOISE_COUNT;

    GLuint tex = 0;
    glGenTextures(1, &tex);
    glBindTexture(GL_TEXTURE_2D, tex);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_R32F, NOISE_SIZE, NOISE_SIZE, 0, GL_RED, GL_FLOAT, n->map);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAX_LEVEL,  0);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glBindTexture(GL_TEXTURE_2D, 0);

    md_free(md_get_heap_allocator(), n, sizeof(noise_t));
    return tex;
}

// ### CREATE ###

md_gl_surfaces_t* md_gl_surfaces_create(void) {
    md_gl_surfaces_t* ctx = md_alloc(md_get_heap_allocator(), sizeof(md_gl_surfaces_t));
    md_memset(ctx, 0, sizeof(md_gl_surfaces_t));

    bool ok = true;
    for (int p = 0; p < PASS_COUNT; ++p) {
        for (int g = 0; g < GEOMETRY_SADDLES; ++g) ok = mesh_program_create(&ctx->mesh[p][g], (pass_t)p, (geometry_t)g) && ok;
    }
    ok = mean_program_create(&ctx->accumulate, "surfaces mean", "\n") && ok;
    ok = mean_program_create(&ctx->composite, "surfaces composite", "#define SURFACE_COMPOSITE\n") && ok;
    if (!ok) {
        md_gl_surfaces_destroy(ctx);
        return NULL;
    }

    glGenVertexArrays(1, &ctx->vao);
    glGenFramebuffers(1, &ctx->fbo);
    ctx->blue_noise = blue_noise_create();
    return ctx;
}

void md_gl_surfaces_destroy(md_gl_surfaces_t* ctx) {
    if (!ctx) return;
    // 0 is ignored
    for (int p = 0; p < PASS_COUNT; ++p) {
        for (int g = 0; g < GEOMETRY_COUNT; ++g) glDeleteProgram(ctx->mesh[p][g].id);
    }
    glDeleteProgram(ctx->accumulate.id);
    glDeleteProgram(ctx->composite.id);
    glDeleteVertexArrays(1, &ctx->vao);
    glDeleteFramebuffers(1, &ctx->fbo);
    glDeleteTextures(1, &ctx->blue_noise);
    md_free(md_get_heap_allocator(), ctx, sizeof(md_gl_surfaces_t));
}

// ### MESHES ###

// The smallest of the largest: heap[0] is the smallest of those in it
static void heap_sift_down(float* heap, size_t count, size_t i) {
    for (;;) {
        size_t least = i;
        for (size_t c = 2 * i + 1; c <= 2 * i + 2 && c < count; ++c) {
            if (heap[c] < heap[least]) least = c;
        }
        if (least == i) return;
        const float t = heap[i];
        heap[i] = heap[least];
        heap[least] = t;
        i = least;
    }
}

// The largest of the values, and all but one in a thousand of them. They are put in another order
static void bend_find(float* out_bend, float* out_bend_most, float* bends, size_t count) {
    *out_bend = *out_bend_most = 0.0f;
    if (count == 0) return;
    const size_t kept = count / 1000 + 1;
    for (size_t i = kept / 2; i-- > 0;) heap_sift_down(bends, kept, i);
    for (size_t i = kept; i < count; ++i) {
        if (bends[i] > bends[0]) {
            bends[0] = bends[i];
            heap_sift_down(bends, kept, 0);
        }
    }
    *out_bend = bends[0];
    for (size_t i = 0; i < kept; ++i) *out_bend_most = MD_MAX(*out_bend_most, bends[i]);
}

bool md_gl_surface_mesh_set(md_gl_surface_mesh_t* mesh, const float* position, const float* normal, size_t stride, uint32_t vertex_count,
                            const uint32_t* index, uint32_t index_count) {
    MD_ASSERT(mesh);
    if (vertex_count > 0 && (!position || !normal || stride < 3)) return false;
    if (index_count > 0 && !index) return false;
    for (uint32_t i = 0; i < index_count; ++i) {
        if (index[i] >= vertex_count) return false;
    }

    if (!mesh->vao) glGenVertexArrays(1, &mesh->vao);
    if (!mesh->vbo) glGenBuffers(1, &mesh->vbo);
    if (!mesh->ibo) glGenBuffers(1, &mesh->ibo);

    md_allocator_i* heap = md_get_heap_allocator();
    const size_t vertices_size = sizeof(float) * 6 * MD_MAX(vertex_count, 1u);
    const size_t bends_size    = sizeof(float) * MD_MAX(index_count, 1u);
    float* vertices = md_alloc(heap, vertices_size);
    float* bends    = md_alloc(heap, bends_size);

    md_float3_t lo = {FLT_MAX, FLT_MAX, FLT_MAX}, hi = {-FLT_MAX, -FLT_MAX, -FLT_MAX};
    for (uint32_t i = 0; i < vertex_count; ++i) {
        for (int k = 0; k < 3; ++k) {
            const float x = position[stride * i + k];
            vertices[6 * (size_t)i + k]     = x;
            vertices[6 * (size_t)i + 3 + k] = normal[stride * i + k];
            lo.elem[k] = MD_MIN(lo.elem[k], x);
            hi.elem[k] = MD_MAX(hi.elem[k], x);
        }
    }

    // The patches reach beyond their corners, by at most half of the most an end of an edge is off the plane of the other (patch_control of
    // surface_patch.glsl)
    float  reach = 0.0f;
    size_t bend_count = 0;          // As patch_bend of surface_patch.glsl
    for (uint32_t t = 0; t + 2 < index_count; t += 3) {
        for (int k = 0; k < 3; ++k) {
            const float* a = vertices + 6 * (size_t)index[t + k];
            const float* b = vertices + 6 * (size_t)index[t + (k + 1) % 3];
            const md_float3_t e  = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
            const md_float3_t na = {a[3], a[4], a[5]}, nb = {b[3], b[4], b[5]};
            if (md_float3_dot(na, nb) < -0.5f) continue;    // Straight
            reach = MD_MAX(reach, MD_MAX(fabsf(md_float3_dot(e, na)), fabsf(md_float3_dot(e, nb))));
            bends[bend_count++] = fabsf(md_float3_dot(e, md_float3_sub(nb, na))) / 8.0f;
        }
    }
    bend_find(&mesh->bend, &mesh->bend_most, bends, bend_count);
    const md_float3_t r = md_float3_set1(0.5f * reach);
    mesh->bounds_min = vertex_count ? md_float3_sub(lo, r) : (md_float3_t){0};
    mesh->bounds_max = vertex_count ? md_float3_add(hi, r) : (md_float3_t){0};

    glBindVertexArray(mesh->vao);
    glBindBuffer(GL_ARRAY_BUFFER, mesh->vbo);
    glBufferData(GL_ARRAY_BUFFER, (GLsizeiptr)(sizeof(float) * 6 * vertex_count), vertices, GL_STATIC_DRAW);
    glEnableVertexAttribArray(0);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, sizeof(float) * 6, (const void*)0);
    glEnableVertexAttribArray(1);
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, sizeof(float) * 6, (const void*)(sizeof(float) * 3));
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, mesh->ibo);
    glBufferData(GL_ELEMENT_ARRAY_BUFFER, (GLsizeiptr)(sizeof(uint32_t) * index_count), index, GL_STATIC_DRAW);
    // The values were of the vertices before
    glDisableVertexAttribArray(2);
    glDisableVertexAttribArray(3);
    glBindVertexArray(0);
    glBindBuffer(GL_ARRAY_BUFFER, 0);
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, 0);

    md_free(heap, bends, bends_size);
    md_free(heap, vertices, vertices_size);

    mesh->vertex_count = vertex_count;
    mesh->index_count  = index_count;
    mesh->version += 1;
    return true;
}

bool md_gl_surface_mesh_set_values(md_gl_surface_mesh_t* mesh, const float* values, const float* gradients, uint32_t count) {
    MD_ASSERT(mesh);
    if (!mesh->vao) return false;
    if (values && (!gradients || count != mesh->vertex_count)) return false;
    glBindVertexArray(mesh->vao);
    if (!values) {
        glDisableVertexAttribArray(2);
        glDisableVertexAttribArray(3);
        glVertexAttrib1f(2, 0.0f);
        glVertexAttrib3f(3, 0.0f, 0.0f, 0.0f);
    } else {
        const size_t size = sizeof(float) * 4 * MD_MAX(count, 1u);
        float* data = md_alloc(md_get_heap_allocator(), size);
        for (size_t i = 0; i < count; ++i) {
            data[4 * i + 0] = values[i];
            data[4 * i + 1] = gradients[3 * i + 0];
            data[4 * i + 2] = gradients[3 * i + 1];
            data[4 * i + 3] = gradients[3 * i + 2];
        }
        if (!mesh->vbo_value) glGenBuffers(1, &mesh->vbo_value);
        glBindBuffer(GL_ARRAY_BUFFER, mesh->vbo_value);
        glBufferData(GL_ARRAY_BUFFER, (GLsizeiptr)(sizeof(float) * 4 * count), data, GL_STATIC_DRAW);
        glEnableVertexAttribArray(2);
        glVertexAttribPointer(2, 1, GL_FLOAT, GL_FALSE, sizeof(float) * 4, (const void*)0);
        glEnableVertexAttribArray(3);
        glVertexAttribPointer(3, 3, GL_FLOAT, GL_FALSE, sizeof(float) * 4, (const void*)(sizeof(float)));
        glBindBuffer(GL_ARRAY_BUFFER, 0);
        md_free(md_get_heap_allocator(), data, size);
    }
    glBindVertexArray(0);
    mesh->version += 1;
    return true;
}

void md_gl_surface_mesh_free(md_gl_surface_mesh_t* mesh) {
    MD_ASSERT(mesh);
    glDeleteVertexArrays(1, &mesh->vao);
    glDeleteBuffers(1, &mesh->vbo);
    glDeleteBuffers(1, &mesh->ibo);
    glDeleteBuffers(1, &mesh->vbo_value);
    const uint64_t version = mesh->version;
    *mesh = (md_gl_surface_mesh_t){.version = version + 1};
}

void md_gl_surface_field_gradient(float* out_xyz, const float* xyz, const float* values, uint32_t vertex_count, const uint32_t* index, uint32_t index_count) {
    MD_ASSERT(out_xyz);
    md_memset(out_xyz, 0, sizeof(float) * 3 * vertex_count);
    if (!xyz || !values || !index || vertex_count == 0) return;
    float* weight = md_alloc(md_get_heap_allocator(), sizeof(float) * vertex_count);
    md_memset(weight, 0, sizeof(float) * vertex_count);

    for (uint32_t t = 0; t + 2 < index_count; t += 3) {
        const uint32_t tri[3] = {index[t], index[t + 1], index[t + 2]};
        if (tri[0] >= vertex_count || tri[1] >= vertex_count || tri[2] >= vertex_count) continue;
        const float* p0 = xyz + 3 * (size_t)tri[0];
        const float* p1 = xyz + 3 * (size_t)tri[1];
        const float* p2 = xyz + 3 * (size_t)tri[2];
        const md_float3_t e1 = {p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]};
        const md_float3_t e2 = {p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]};
        const md_float3_t n  = md_float3_cross(e1, e2);
        const float a2 = md_float3_dot(n, n);       // (Twice the area)^2
        if (!(a2 > 0.0f)) continue;
        // The gradient g of the linear interpolation in the triangle's plane: g . e1 = f1 - f0, g . e2 = f2 - f0
        const float df1 = values[tri[1]] - values[tri[0]];
        const float df2 = values[tri[2]] - values[tri[0]];
        const md_float3_t g = md_float3_mul1(md_float3_add(md_float3_mul1(md_float3_cross(e2, n), df1), md_float3_mul1(md_float3_cross(n, e1), df2)), 1.0f / a2);
        const float w = sqrtf(a2);
        for (int k = 0; k < 3; ++k) {
            float* o = out_xyz + 3 * (size_t)tri[k];
            o[0] += g.x * w;
            o[1] += g.y * w;
            o[2] += g.z * w;
            weight[tri[k]] += w;
        }
    }
    for (size_t v = 0; v < vertex_count; ++v) {
        if (weight[v] > 0.0f) {
            const float inv = 1.0f / weight[v];
            out_xyz[3 * v + 0] *= inv;
            out_xyz[3 * v + 1] *= inv;
            out_xyz[3 * v + 2] *= inv;
        }
    }
    md_free(md_get_heap_allocator(), weight, sizeof(float) * vertex_count);
}

// ### SPHERES AND POINTS ###

static void spheres_set(md_gl_surface_spheres_t* s, const md_sphere_union_t* u, const md_ses_saddle_t* saddle, size_t saddle_count, float probe_radius) {
    MD_STATIC_ASSERT(sizeof(md_ses_saddle_t) == 16, "A saddle is four numbers of a buffer");
    md_gl_buffer_set(&s->sphere,     MD_GL_F32X4, u->count, u->sphere);
    md_gl_buffer_set(&s->index,      MD_GL_U32,   u->index_count, u->index);
    md_gl_buffer_set(&s->cap_offset, MD_GL_U32,   u->count ? u->count + 1 : 0, u->cap_offset);
    md_gl_buffer_set(&s->cap,        MD_GL_F32X4, u->cap_count, u->cap);
    md_gl_buffer_set(&s->saddle,     MD_GL_U32X4, saddle_count, saddle);
    s->count        = u->count;
    s->saddle_count = (uint32_t)saddle_count;
    s->probe_radius = probe_radius;
    s->bounds_min   = u->bounds_min;
    s->bounds_max   = u->bounds_max;
    s->version     += 1;
}

void md_gl_surface_spheres_set(md_gl_surface_spheres_t* s, const md_sphere_union_t* u) {
    MD_ASSERT(s && u);
    spheres_set(s, u, NULL, 0, 0.0f);
}

void md_gl_surface_spheres_set_ses(md_gl_surface_spheres_t* s, const md_ses_patches_t* ses) {
    MD_ASSERT(s && ses);
    spheres_set(s, &ses->spheres, ses->saddle, ses->num_saddles, ses->probe_radius);
}

void md_gl_surface_spheres_set_colors(md_gl_surface_spheres_t* s, const uint32_t* colors, size_t count) {
    MD_ASSERT(s);
    md_gl_buffer_set(&s->color, MD_GL_RGBA8, colors ? count : 0, colors);
    s->version += 1;
}

void md_gl_surface_spheres_free(md_gl_surface_spheres_t* s) {
    MD_ASSERT(s);
    md_gl_buffer_free(&s->sphere);
    md_gl_buffer_free(&s->index);
    md_gl_buffer_free(&s->cap_offset);
    md_gl_buffer_free(&s->cap);
    md_gl_buffer_free(&s->color);
    md_gl_buffer_free(&s->saddle);
    *s = (md_gl_surface_spheres_t){.version = s->version + 1};
}

void md_gl_surface_points_set(md_gl_surface_points_t* p, const md_point_field_t* field) {
    MD_ASSERT(p && field);
    md_gl_buffer_set(&p->point,       MD_GL_F32X4, 2 * (size_t)field->count, field->point);
    md_gl_buffer_set(&p->cell_offset, MD_GL_U32,   field->count ? (size_t)field->dim[0] * field->dim[1] * field->dim[2] + 1 : 0, field->cell_offset);
    p->origin    = field->origin;
    p->cell_size = field->cell_size;
    for (int k = 0; k < 3; ++k) p->dim[k] = field->dim[k];
    p->version  += 1;
}

void md_gl_surface_points_free(md_gl_surface_points_t* p) {
    MD_ASSERT(p);
    md_gl_buffer_free(&p->point);
    md_gl_buffer_free(&p->cell_offset);
    *p = (md_gl_surface_points_t){.version = p->version + 1};
}

// Corner i of 8
static md_float3_t box_corner(md_float3_t lo, md_float3_t hi, int i) {
    return (md_float3_t){(i & 1) ? hi.x : lo.x, (i & 2) ? hi.y : lo.y, (i & 4) ? hi.z : lo.z};
}

// How far its edges are off the curve on the screen, in pixels: the most of any. Moving: of next to all, that is where their middle is
static float bend_on_screen(const md_gl_surface_mesh_t* mesh, const md_float4x4_t* model, const md_float4x4_t* view, const md_float4x4_t* proj, int height, bool moving) {
    const md_float4x4_t M = md_float4x4_mul(md_float4x4_mul(*proj, *view), *model);
    float nearest = FLT_MAX, middle = 0.0f;     // w: the depth, 1 in an orthographic view
    for (int c = 0; c < 8; ++c) {
        const float w = md_float4x4_mul_float4(M, md_float4_from_float3(box_corner(mesh->bounds_min, mesh->bounds_max, c), 1.0f)).w;
        nearest = MD_MIN(nearest, w);
        middle += w / 8.0f;
    }
    const float w     = MD_MAX(moving ? MD_MAX(nearest, 0.5f * middle) : nearest, 1.0e-3f);
    const float scale = md_float3_length((md_float3_t){model->elem[0][0], model->elem[0][1], model->elem[0][2]});
    return (moving ? mesh->bend : mesh->bend_most) * scale * 0.5f * proj->elem[1][1] * (float)height / w;
}

double md_gl_surface_mesh_coarser(const md_gl_surface_mesh_t* mesh, const float model[16], const md_gl_camera_t* camera, int height) {
    MD_ASSERT(mesh && camera);
    const md_float4x4_t M = md_float4x4_load(model);
    const md_float4x4_t V = md_float4x4_load(camera->view);
    const md_float4x4_t P = md_float4x4_load(camera->proj);
    // It goes with the square of how far they are apart. With some room, as those of the next one are not quite the same
    const float bend = bend_on_screen(mesh, &M, &V, &P, height, true);
    return bend > 0.0f ? sqrt(0.8 * FLAT_TOLERANCE_PASSING / bend) : 1.0;
}

// ### HISTORY ###

void md_gl_surfaces_history_free(md_gl_surfaces_history_t* h) {
    MD_ASSERT(h);
    const GLuint fbos[] = {h->fbo_peel[0], h->fbo_peel[1], h->fbo_depth, h->fbo_transmittance, h->fbo_medium, h->fbo_color, h->fbo_mean};
    const GLuint textures[] = {h->color, h->behind, h->transmittance, h->optical_depth, h->depth, h->depth_read, h->medium[0], h->medium[1], h->peel_depth[0], h->peel_depth[1],
                               h->peel_opacity, h->mean_color[0], h->mean_color[1], h->mean_transmittance[0], h->mean_transmittance[1]};
    glDeleteFramebuffers((GLsizei)MD_COUNTOF(fbos), fbos);
    glDeleteTextures((GLsizei)MD_COUNTOF(textures), textures);
    *h = (md_gl_surfaces_history_t){0};
}

static GLuint texture_create(GLenum format, GLenum base, int width, int height) {
    GLuint tex = 0;
    glGenTextures(1, &tex);
    glBindTexture(GL_TEXTURE_2D, tex);
    glTexImage2D(GL_TEXTURE_2D, 0, (GLint)format, width, height, 0, base, GL_FLOAT, NULL);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAX_LEVEL,  0);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glBindTexture(GL_TEXTURE_2D, 0);
    return tex;
}

// Of the colors, up to the first which is 0, and a depth or 0. False if it is not complete, which is logged
static bool framebuffer_create(GLuint* fbo, const char* name, const GLuint color[4], GLuint depth) {
    glGenFramebuffers(1, fbo);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, *fbo);
    for (int i = 0; i < 4 && color[i]; ++i) glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0 + i, GL_TEXTURE_2D, color[i], 0);
    if (depth) glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_TEXTURE_2D, depth, 0);
    const GLenum status = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER);
    if (status == GL_FRAMEBUFFER_COMPLETE) return true;
    MD_LOG_ERROR("The framebuffer of the %s of the surfaces is not complete (0x%04X)", name, (unsigned int)status);
    return false;
}

static bool history_resize(md_gl_surfaces_history_t* h, int width, int height) {
    if (h->fbo_mean && h->width == width && h->height == height) return true;
    md_gl_surfaces_history_free(h);

    h->width  = width;
    h->height = height;
    h->color         = texture_create(GL_RGBA16F, GL_RGBA, width, height);
    h->behind        = texture_create(GL_RGBA16F, GL_RGBA, width, height);
    h->transmittance = texture_create(GL_R16F,    GL_RED,  width, height);
    h->optical_depth = texture_create(GL_RGBA16F, GL_RGBA, width, height);
    h->depth         = texture_create(GL_DEPTH_COMPONENT24, GL_DEPTH_COMPONENT, width, height);
    h->depth_read    = texture_create(GL_R32F,    GL_RED,  width, height);
    h->medium[0]     = texture_create(GL_RG32F,   GL_RG,   width, height);
    h->medium[1]     = texture_create(GL_R32F,    GL_RED,  width, height);
    h->peel_opacity  = texture_create(GL_RG16F,   GL_RG,   width, height);
    for (int i = 0; i < 2; ++i) {
        h->peel_depth[i]         = texture_create(GL_DEPTH_COMPONENT32F, GL_DEPTH_COMPONENT, width, height);
        h->mean_color[i]         = texture_create(GL_RGBA16F, GL_RGBA, width, height);
        h->mean_transmittance[i] = texture_create(GL_RG16F,   GL_RG,   width, height);
    }

    bool ok = true;
    ok = framebuffer_create(&h->fbo_peel[0],       "first peel",       (GLuint[4]){h->peel_opacity}, h->peel_depth[0]) && ok;
    ok = framebuffer_create(&h->fbo_peel[1],       "second peel",      (GLuint[4]){h->peel_opacity}, h->peel_depth[1]) && ok;
    ok = framebuffer_create(&h->fbo_depth,         "stochastic depth", (GLuint[4]){h->depth_read}, h->depth) && ok;
    ok = framebuffer_create(&h->fbo_transmittance, "transmittance",    (GLuint[4]){h->transmittance, h->optical_depth}, 0) && ok;
    ok = framebuffer_create(&h->fbo_medium,        "media",            (GLuint[4]){h->transmittance, h->optical_depth, h->medium[0], h->medium[1]}, 0) && ok;
    ok = framebuffer_create(&h->fbo_color,         "radiance",         (GLuint[4]){h->color, h->behind}, h->depth) && ok;
    glGenFramebuffers(1, &h->fbo_mean);
    if (!ok) md_gl_surfaces_history_free(h);
    return ok;
}

// ### TARGETS ###

// The first 'count' color attachments
static void draw_buffers(int count) {
    static const GLenum bufs[4] = {GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1, GL_COLOR_ATTACHMENT2, GL_COLOR_ATTACHMENT3};
    glDrawBuffers(count, bufs);
}

static void clear_color(int buffer, float r) {
    const GLfloat value[4] = {r, 0, 0, 0};
    glClearBufferfv(GL_COLOR, buffer, value);
}

// ### SURFACES ###

static bool drawable(const md_gl_surface_t* s) {
    if (!s->mesh) return s->spheres && s->spheres->count > 0;
    return s->mesh->vao && s->index_count > 0 && s->index_offset + s->index_count <= s->mesh->index_count;
}

// Corner i of 8 of its bounds, in the world
static md_float3_t surface_corner(const md_gl_surface_t* s, int i) {
    const md_float3_t lo = s->mesh ? s->mesh->bounds_min : s->spheres->bounds_min;
    const md_float3_t hi = s->mesh ? s->mesh->bounds_max : s->spheres->bounds_max;
    return md_float4x4_mul_float3(s->model, box_corner(lo, hi, i), 1.0f);
}

#define HASH(x) (h = md_hash64(&(x), sizeof(x), h))

static uint64_t desc_key(const md_gl_surfaces_desc_t* desc, const md_float4x4_t* view, const md_float4x4_t* proj_no_jitter) {
    uint64_t h = desc->scene_key;
    HASH(desc->target.width);
    HASH(desc->target.height);
    HASH(desc->target.depth);
    HASH(*view);
    HASH(*proj_no_jitter);
    const md_gl_shading_t* look = &desc->shading;
    const float shading[7] = {desc->roughness, desc->ior, (float)look->mode, (float)look->colors, look->basic.light, look->basic.ambient, look->basic.specular};
    HASH(shading);
    // By what the lights are, not by where they are stored
    HASH(look->lighting.environment);
    h = md_hash64(look->lighting.directional_lights, look->lighting.num_directional_lights * sizeof(md_directional_light_t), h);
    for (size_t i = 0; i < desc->surface_count; ++i) {
        const md_gl_surface_t* s = &desc->surfaces[i];
        const uint64_t mesh[3] = {(uint64_t)(uintptr_t)s->mesh, s->mesh ? s->mesh->version : 0, s->mesh ? s->mesh->vao : 0};
        HASH(mesh);
        HASH(s->index_offset);
        HASH(s->index_count);
        const uint64_t spheres[2] = {(uint64_t)(uintptr_t)s->spheres, s->spheres ? s->spheres->version : 0};
        HASH(spheres);
        HASH(s->model);
        HASH(s->color);
        HASH(s->optical_density);
        HASH(s->coloring);
        if (s->coloring == MD_GL_SURFACE_UNIFORM) continue;
        HASH(s->color_volume);
        HASH(s->field_volume);
        HASH(s->field_colormap);
        const uint64_t points[2] = {(uint64_t)(uintptr_t)s->points, s->points ? s->points->version : 0};
        HASH(points);
        HASH(s->world_to_volume);
        HASH(s->field_range_beg);
        HASH(s->field_range_end);
        // The lines change the image as the colors do, the one that comes and goes too
        if (md_gl_isolines_active(&s->isolines)) {
            HASH(s->isolines.count);
            h = md_hash64(s->isolines.values, sizeof(float) * MD_MIN(s->isolines.count, MD_GL_ISOLINES_MAX), h);
            h = md_hash64(s->isolines.colors, sizeof(uint32_t) * MD_MIN(s->isolines.count, MD_GL_ISOLINES_MAX), h);
            HASH(s->isolines.hover);
            if (s->isolines.hover) HASH(s->isolines.hover_value);
            HASH(s->isolines.width);
        }
    }
    return h ? h : 1;
}

#undef HASH

static void bind_buffer(int unit, md_gl_buffer_t buffer) {
    md_gl_bind_texture(unit, GL_TEXTURE_BUFFER, buffer.tex);
}

// Those of the geometry, by the program in use: what differs between them. sides: of a sphere, 2 for where the rays leave it too
static void surfaces_draw(const md_gl_surfaces_t* ctx, const mesh_program_t* p, const md_gl_surface_t* surfaces, size_t count, geometry_t geometry, int sides) {
    if (geometry == GEOMETRY_CURVED) glPatchParameteri(GL_PATCH_VERTICES, 3);
    GLint medium = 0;
    for (size_t i = 0; i < count; ++i) {
        const md_gl_surface_t* s = &surfaces[i];
        if (!drawable(s)) continue;
        // The media are counted over all of them
        const GLint medium_id = s->optical_density > 0.0f ? medium++ : -1;
        if (!s->mesh != (geometry >= GEOMETRY_SPHERES) || (geometry == GEOMETRY_SADDLES && s->spheres->saddle_count == 0)) continue;
        // As surface_pass.frag has them, uniform for what there is nothing to color by
        GLint coloring = 0;
        if (s->coloring == MD_GL_SURFACE_COLOR_VOLUME && s->color_volume) {
            coloring = 1;
            md_gl_bind_texture(UNIT_COLOR_VOLUME, GL_TEXTURE_3D, s->color_volume);
        } else if (s->coloring == MD_GL_SURFACE_FIELD && s->field_volume && s->field_colormap) {
            coloring = 2;
            md_gl_bind_texture(UNIT_FIELD, GL_TEXTURE_3D, s->field_volume);
            md_gl_bind_texture(UNIT_FIELD_COLORMAP, GL_TEXTURE_2D, s->field_colormap);
        } else if (s->coloring == MD_GL_SURFACE_VERTEX_FIELD && s->mesh && s->mesh->vbo_value && s->field_colormap) {
            coloring = 3;
            md_gl_bind_texture(UNIT_FIELD_COLORMAP, GL_TEXTURE_2D, s->field_colormap);
        } else if (s->coloring == MD_GL_SURFACE_POINT_FIELD && s->points && s->points->point.count > 0 && s->field_colormap) {
            coloring = 4;
            md_gl_bind_texture(UNIT_FIELD_COLORMAP, GL_TEXTURE_2D, s->field_colormap);
            bind_buffer(UNIT_POINT,      s->points->point);
            bind_buffer(UNIT_POINT_CELL, s->points->cell_offset);
            glUniform3fv(p->loc[U_POINT_ORIGIN], 1, s->points->origin.elem);
            glUniform1f(p->loc[U_POINT_CELL_SIZE], s->points->cell_size);
            glUniform3iv(p->loc[U_POINT_DIM], 1, s->points->dim);
        } else if (s->coloring == MD_GL_SURFACE_SPHERE_COLOR && s->spheres && s->spheres->color.count > 0) {
            coloring = 5;
        }
        const float ext = s->field_range_end - s->field_range_beg;
        glUniformMatrix4fv(p->loc[U_MODEL], 1, GL_FALSE, &s->model.elem[0][0]);
        glUniform4fv(p->loc[U_COLOR], 1, s->color.elem);
        glUniform1i(p->loc[U_COLORING], coloring);
        glUniformMatrix4fv(p->loc[U_WORLD_TO_VOLUME], 1, GL_FALSE, &s->world_to_volume.elem[0][0]);
        glUniform1f(p->loc[U_FIELD_BEG], s->field_range_beg);
        glUniform1f(p->loc[U_FIELD_INV_EXT], ext != 0.0f ? 1.0f / ext : 0.0f);
        glUniform1f(p->loc[U_TAU], MD_MAX(s->optical_density, 0.0f) * MD_GL_SURFACE_EXTINCTION);
        glUniform1i(p->loc[U_MEDIUM_ID], medium_id);
        glUniform1ui(p->loc[U_SURFACE_ID], (GLuint)i);

        // Only on the values of the vertices and of points, which have the gradient that the width is taken from
        const bool  lines = (coloring == 3 || coloring == 4) && md_gl_isolines_active(&s->isolines);
        const GLint line_count = lines ? (GLint)MD_MIN(s->isolines.count, MD_GL_ISOLINES_MAX) : 0;
        glUniform1i(p->loc[U_ISOLINE_COUNT], line_count);
        if (line_count > 0) {
            md_float4_t colors[MD_GL_ISOLINES_MAX];
            md_gl_isolines_colors(colors, &s->isolines);
            glUniform1fv(p->loc[U_ISOLINE_VALUES], line_count, s->isolines.values);
            glUniform4fv(p->loc[U_ISOLINE_COLORS], line_count, colors[0].elem);
        }
        glUniform1i(p->loc[U_ISOLINE_HOVER], lines && s->isolines.hover ? 1 : 0);
        glUniform1f(p->loc[U_ISOLINE_HOVER_VALUE], s->isolines.hover_value);
        glUniform1f(p->loc[U_ISOLINE_WIDTH], MD_MAX(s->isolines.width, 0.0f));

        if (geometry >= GEOMETRY_SPHERES) {
            const bool saddles = geometry == GEOMETRY_SADDLES;
            bind_buffer(UNIT_SPHERE,       s->spheres->sphere);
            bind_buffer(UNIT_SPHERE_INDEX, s->spheres->index);
            bind_buffer(UNIT_SPHERE_COLOR, s->spheres->color);
            bind_buffer(UNIT_CAP_OFFSET,   s->spheres->cap_offset);
            bind_buffer(UNIT_CAP,          s->spheres->cap);
            bind_buffer(UNIT_SADDLE,       s->spheres->saddle);
            glUniform1i(p->loc[U_SIDES], sides);
            glUniform1ui(p->loc[U_PICK], s->pick);
            glUniform1f(p->loc[U_PROBE_RADIUS], s->spheres->probe_radius);
            glBindVertexArray(ctx->vao);
            glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, 4, saddles ? (GLsizei)s->spheres->saddle_count * sides * sides : (GLsizei)s->spheres->count * sides);
        } else {
            glBindVertexArray(s->mesh->vao);
            glDrawElements(geometry == GEOMETRY_FLAT ? GL_TRIANGLES : GL_PATCHES, (GLsizei)s->index_count, GL_UNSIGNED_INT, (const void*)(sizeof(uint32_t) * s->index_offset));
        }
    }
    for (int unit = UNIT_BUFFERS; unit < MESH_UNIT_COUNT; ++unit) md_gl_bind_texture(unit, GL_TEXTURE_BUFFER, 0);
}

enum { KIND_MESH = 1, KIND_SPHERES = 2, KIND_SADDLES = 4 };

// Which of them there are
static int surfaces_kinds(const md_gl_surface_t* surfaces, size_t count) {
    int kinds = 0;
    for (size_t i = 0; i < count; ++i) {
        if (!drawable(&surfaces[i])) continue;
        kinds |= surfaces[i].mesh ? KIND_MESH : KIND_SPHERES;
        if (!surfaces[i].mesh && surfaces[i].spheres->saddle_count > 0) kinds |= KIND_SADDLES;
    }
    return kinds;
}

// The program of the saddles for a pass, NULL if there is none
static const mesh_program_t* saddles_program(md_gl_surfaces_t* ctx, pass_t pass) {
    mesh_program_t* p = &ctx->mesh[pass][GEOMETRY_SADDLES];
    if (!p->id && !ctx->saddles_failed) ctx->saddles_failed = !mesh_program_create(p, pass, GEOMETRY_SADDLES);
    return p->id ? p : NULL;
}

// Whether the surfaces can be drawn without curving them. The tessellation takes most of the time of a pass, even where it divides
// nothing. In a view that stands still: where no edge would be divided. In one that moves: where next to none is off by more than a
// pixel, and near the eye by no more than two. Twice that for a mesh that is gone in the next frames.
static bool surfaces_flat(const md_gl_surface_t* surfaces, size_t count, const md_float4x4_t* view, const md_float4x4_t* proj, int height, bool moving) {
    for (size_t i = 0; i < count; ++i) {
        const md_gl_surface_t* s = &surfaces[i];
        if (!s->mesh || !drawable(s)) continue;
        // Curved by the field too, along its lines
        if (!moving && s->coloring == MD_GL_SURFACE_VERTEX_FIELD && md_gl_isolines_active(&s->isolines)) return false;
        const float tolerance = !moving ? FLAT_TOLERANCE : s->mesh->passing ? FLAT_TOLERANCE_PASSING : FLAT_TOLERANCE_MOVING;
        if (bend_on_screen(s->mesh, &s->model, view, proj, height, moving) > tolerance) return false;
    }
    return true;
}

// ### A FRAME ###

typedef struct {
    const md_gl_surfaces_desc_t* desc;
    md_float4x4_t view, proj, proj_no_jitter;       // The caller's
    md_float4x4_t mesh_proj;                        // What the meshes are drawn with, which has a jitter
    int      kinds;                 // Of what there is to draw, 0 for nothing
    int      medium_count;          // The surfaces with an optical density
    md_float3_t bounds[2];          // Of all of them, in the world
    int      rect[4];               // The pixels they can cover: x, y, width, height
    bool     eye_outside;           // The near plane, where the rays start, is in front of all of them
    bool     flat;                  // The meshes
    uint32_t index;                 // In the sequence of thresholds
} frame_t;

// Their bounds, and those projected (without the jitter, as the mean is of all), with a margin for the jitter: all of the target when
// they reach through the near plane. The mean and the composite are of these pixels alone. What is outside is not read, and a new
// view or new bounds is a new mean.
static void frame_bounds(frame_t* f, uint64_t* out_triangle_count) {
    const md_gl_surfaces_desc_t* desc = f->desc;
    const int w = desc->target.width, h = desc->target.height;
    md_float3_t lo = {FLT_MAX, FLT_MAX, FLT_MAX}, hi = {-FLT_MAX, -FLT_MAX, -FLT_MAX};
    uint64_t triangle_count = 0;
    for (size_t i = 0; i < desc->surface_count; ++i) {
        const md_gl_surface_t* s = &desc->surfaces[i];
        if (!drawable(s)) continue;
        if (s->mesh) triangle_count += s->index_count / 3;
        if (s->optical_density > 0.0f) ++f->medium_count;
        for (int c = 0; c < 8; ++c) {
            const md_float3_t q = surface_corner(s, c);
            lo = md_float3_min(lo, q);
            hi = md_float3_max(hi, q);
        }
    }
    *out_triangle_count = triangle_count;
    f->bounds[0] = lo;
    f->bounds[1] = hi;
    f->rect[2] = w;
    f->rect[3] = h;
    f->eye_outside = true;
    f->kinds = surfaces_kinds(desc->surfaces, desc->surface_count);
    if (!f->kinds) return;

    const md_float4x4_t PV = md_float4x4_mul(f->proj_no_jitter, f->view);
    float x0 = FLT_MAX, y0 = FLT_MAX, x1 = -FLT_MAX, y1 = -FLT_MAX;
    for (int c = 0; c < 8; ++c) {
        const md_float4_t q = md_float4x4_mul_float4(PV, md_float4_from_float3(box_corner(lo, hi, c), 1.0f));
        if (q.z <= -q.w) {
            f->eye_outside = false;
            return;
        }
        const float x = MD_CLAMP((q.x / q.w * 0.5f + 0.5f) * (float)w, -4.0f, (float)w + 4.0f);
        const float y = MD_CLAMP((q.y / q.w * 0.5f + 0.5f) * (float)h, -4.0f, (float)h + 4.0f);
        x0 = MD_MIN(x0, x);
        x1 = MD_MAX(x1, x);
        y0 = MD_MIN(y0, y);
        y1 = MD_MAX(y1, y);
    }
    const int ix0 = MD_CLAMP((int)floorf(x0) - 2, 0, w);
    const int iy0 = MD_CLAMP((int)floorf(y0) - 2, 0, h);
    const int ix1 = MD_CLAMP((int)ceilf(x1) + 2, 0, w);
    const int iy1 = MD_CLAMP((int)ceilf(y1) + 2, 0, h);
    f->rect[0] = ix0;
    f->rect[1] = iy0;
    f->rect[2] = ix1 - ix0;
    f->rect[3] = iy1 - iy0;
}

// What the draws of the frame share, for the program of each pass
static void frame_uniforms(const mesh_program_t* p, const frame_t* f) {
    const md_gl_surfaces_desc_t* desc = f->desc;
    const md_gl_shading_t* look = &desc->shading;
    static const md_directional_light_t none = {.direction = {0, 0, 1}};
    const md_directional_light_t* light = look->lighting.num_directional_lights > 0 ? &look->lighting.directional_lights[0] : &none;
    const md_float3_t   light_dir = md_float3_normalize(md_float4x4_mul_float3(f->view, light->direction, 0.0f));
    const md_float4x4_t inv_proj  = md_float4x4_inverse(f->mesh_proj);
    const md_float4x4_t inv_view  = md_float4x4_inverse(f->view);
    const float n2 = desc->ior > 0.0f ? desc->ior : 1.5f;

    glUseProgram(p->id);
    glUniformMatrix4fv(p->loc[U_VIEW], 1, GL_FALSE, &f->view.elem[0][0]);
    glUniformMatrix4fv(p->loc[U_PROJ], 1, GL_FALSE, &f->mesh_proj.elem[0][0]);
    glUniformMatrix4fv(p->loc[U_INV_VIEW], 1, GL_FALSE, &inv_view.elem[0][0]);
    glUniformMatrix4fv(p->loc[U_INV_PROJ], 1, GL_FALSE, &inv_proj.elem[0][0]);
    glUniform2f(p->loc[U_INV_RES], 1.0f / (float)desc->target.width, 1.0f / (float)desc->target.height);
    glUniform1i(p->loc[U_ORTHO], f->mesh_proj.elem[3][3] == 1.0f ? 1 : 0);
    glUniform1f(p->loc[U_NEAR], md_gl_near_plane(&f->mesh_proj));
    glUniform1i(p->loc[U_USE_DEPTH], desc->target.depth != 0 ? 1 : 0);
    glUniform1ui(p->loc[U_FRAME], f->index);
    glUniform1i(p->loc[U_EYE_OUTSIDE], f->eye_outside ? 1 : 0);
    glUniform1i(p->loc[U_MEDIUM_COUNT], f->medium_count);
    glUniform3fv(p->loc[U_BOUNDS_MIN], 1, f->bounds[0].elem);
    glUniform3fv(p->loc[U_BOUNDS_MAX], 1, f->bounds[1].elem);

    glUniform3fv(p->loc[U_LIGHT_DIR], 1, light_dir.elem);
    glUniform3fv(p->loc[U_DIR_RADIANCE], 1, light->irradiance.elem);
    glUniform3fv(p->loc[U_SKY_RADIANCE], 1, look->lighting.environment.sky_radiance.elem);
    glUniform3fv(p->loc[U_GROUND_RADIANCE], 1, look->lighting.environment.ground_radiance.elem);
    glUniform1f(p->loc[U_ROUGHNESS], desc->roughness);
    glUniform1f(p->loc[U_F0], powf((1.0f - n2) / (1.0f + n2), 2.0f));
    glUniform1f(p->loc[U_BASIC], look->mode == MD_GL_SHADING_BASIC ? 1.0f : 0.0f);
    glUniform1f(p->loc[U_BASIC_AMBIENT], MD_CLAMP(look->basic.ambient, 0.0f, 1.0f));
    glUniform1f(p->loc[U_BASIC_SPECULAR], MD_MAX(look->basic.specular, 0.0f));
    glUniform1f(p->loc[U_BASIC_LIGHT], MD_MAX(look->basic.light, 0.0f));
    glUniform1f(p->loc[U_LINEAR_COLORS], look->colors == MD_GL_COLORS_LINEAR ? 1.0f : 0.0f);
}

// A pass: its program for each of the kinds, then the surfaces
static void pass_draw(md_gl_surfaces_t* ctx, const frame_t* f, pass_t pass) {
    const md_gl_surfaces_desc_t* desc = f->desc;
    const geometry_t geometry = f->flat ? GEOMETRY_FLAT : GEOMETRY_CURVED, other = f->flat ? GEOMETRY_CURVED : GEOMETRY_FLAT;
    if (f->kinds & KIND_MESH) {
        // The driver compiles a program when it is first drawn with, for the targets it draws into. What a view needs that begins to
        // move is drawn beside them before, or its first frames would take as long as that
        bool* rehearsed = &ctx->rehearsed[pass][f->medium_count > 0];
        if (!*rehearsed) {
            glViewport(-2, -2, 1, 1);
            frame_uniforms(&ctx->mesh[pass][other], f);
            surfaces_draw(ctx, &ctx->mesh[pass][other], desc->surfaces, desc->surface_count, other, 0);
            glViewport(0, 0, desc->target.width, desc->target.height);
            *rehearsed = true;
        }
        frame_uniforms(&ctx->mesh[pass][geometry], f);
        surfaces_draw(ctx, &ctx->mesh[pass][geometry], desc->surfaces, desc->surface_count, geometry, 0);
    }
    if (f->kinds & KIND_SPHERES) {
        frame_uniforms(&ctx->mesh[pass][GEOMETRY_SPHERES], f);
        surfaces_draw(ctx, &ctx->mesh[pass][GEOMETRY_SPHERES], desc->surfaces, desc->surface_count, GEOMETRY_SPHERES, 2);
    }
    const mesh_program_t* saddles = f->kinds & KIND_SADDLES ? saddles_program(ctx, pass) : NULL;
    if (saddles) {
        frame_uniforms(saddles, f);
        surfaces_draw(ctx, saddles, desc->surfaces, desc->surface_count, GEOMETRY_SADDLES, 2);
    }
}

static void frame_draw(md_gl_surfaces_t* ctx, const md_gl_surfaces_history_t* h, const frame_t* f) {
    const bool media = f->medium_count > 0;
    glViewport(0, 0, h->width, h->height);
    md_gl_bind_texture(UNIT_SCENE_DEPTH, GL_TEXTURE_2D, f->desc->target.depth);
    md_gl_bind_texture(UNIT_BLUE_NOISE,  GL_TEXTURE_2D, ctx->blue_noise);

    // The two nearest layers, exactly: their depths and opacities
    md_gl_section_push("Peel");
    glDisable(GL_BLEND);
    glEnable(GL_DEPTH_TEST);
    glDepthFunc(GL_LESS);
    glDepthMask(GL_TRUE);
    glClearDepth(1.0);
    for (int k = 0; k < 2; ++k) {
        md_gl_section_push(k == 0 ? "Peel 0" : "Peel 1");
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, h->fbo_peel[k]);
        draw_buffers(1);
        if (k == 0) clear_color(0, 0.0f);       // Opacity 0: no layer
        glClear(GL_DEPTH_BUFFER_BIT);
        glColorMask(k == 0, k == 1, GL_FALSE, GL_FALSE);
        if (k == 1) md_gl_bind_texture(UNIT_PEEL_DEPTH0, GL_TEXTURE_2D, h->peel_depth[0]);
        pass_draw(ctx, f, k == 0 ? PASS_PEEL0 : PASS_PEEL1);
        md_gl_section_pop();
    }
    glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
    md_gl_section_pop();

    // The stochastic depth of the layers behind them
    md_gl_section_push("Stochastic depth");
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, h->fbo_depth);
    draw_buffers(1);
    clear_color(0, 1.0f);
    glClear(GL_DEPTH_BUFFER_BIT);
    md_gl_bind_texture(UNIT_PEEL_DEPTH1, GL_TEXTURE_2D, h->peel_depth[1]);
    pass_draw(ctx, f, PASS_DEPTH);
    md_gl_bind_texture(UNIT_STOCHASTIC_DEPTH, GL_TEXTURE_2D, h->depth_read);
    md_gl_section_pop();

    glDisable(GL_DEPTH_TEST);
    glDepthMask(GL_FALSE);
    glEnable(GL_BLEND);
    glBlendFunc(GL_ONE, GL_ONE);

    // The coverage of all the surfaces together, and the optical depth of what they enclose in front of each of those layers. In the
    // same pass, if they enclose any, where the ray entered those it is in at a random distance behind the second layer: the maximum
    // of every fragment
    md_gl_section_push("Transmittance");
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, media ? h->fbo_medium : h->fbo_transmittance);
    draw_buffers(media ? 4 : 2);
    clear_color(0, 0.0f);
    clear_color(1, 0.0f);
    if (media) {
        clear_color(2, 0.0f);
        clear_color(3, -2.0f);
        glBlendEquationi(2, GL_MAX);
        glBlendEquationi(3, GL_MAX);
    }
    pass_draw(ctx, f, PASS_TRANSMITTANCE);
    glBlendEquation(GL_FUNC_ADD);
    md_gl_section_pop();

    // Those layers times their visibility, and what they enclose. Where the ray starts inside of a surface, by its back wherever
    // that is
    md_gl_section_push("Accumulate");
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, h->fbo_color);
    draw_buffers(2);
    clear_color(0, 0.0f);
    clear_color(1, 0.0f);
    if (f->eye_outside) glEnable(GL_DEPTH_TEST);
    glDepthFunc(GL_LEQUAL);
    md_gl_bind_texture(UNIT_OPTICAL_DEPTH, GL_TEXTURE_2D, h->optical_depth);
    md_gl_bind_texture(UNIT_PEEL_OPACITY,  GL_TEXTURE_2D, h->peel_opacity);
    md_gl_bind_texture(UNIT_MEDIUM_LAST,   GL_TEXTURE_2D, h->medium[0]);
    md_gl_bind_texture(UNIT_MEDIUM_FIRST,  GL_TEXTURE_2D, h->medium[1]);
    pass_draw(ctx, f, PASS_ACCUMULATE);
    for (int unit = UNIT_PEEL_DEPTH0; unit < UNIT_BUFFERS; ++unit) md_gl_bind_texture(unit, GL_TEXTURE_2D, 0);
    glDisable(GL_DEPTH_TEST);
    glDepthFunc(GL_LESS);
    glDisable(GL_BLEND);
    md_gl_section_pop();
}

// The caller's, that of the distances after that of the radiance. 0: none
static void target_attach(GLenum first, uint32_t radiance, uint32_t radiance_depth) {
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, first,     GL_TEXTURE_2D, radiance, 0);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, first + 1, GL_TEXTURE_2D, radiance_depth, 0);
}

// The triangle over the pixels of the surfaces, with the mean and the depth of the scene it goes over
static void mean_draw(const md_gl_surfaces_t* ctx, const mean_program_t* p, const md_gl_surfaces_history_t* h, const frame_t* f) {
    const md_gl_surfaces_desc_t* desc = f->desc;
    const md_float4x4_t* P = &f->proj;
    md_gl_bind_texture(MEAN_UNIT_COLOR,         GL_TEXTURE_2D, h->mean_color[h->curr]);
    md_gl_bind_texture(MEAN_UNIT_TRANSMITTANCE, GL_TEXTURE_2D, h->mean_transmittance[h->curr]);
    md_gl_bind_texture(MEAN_UNIT_SCENE_DEPTH,   GL_TEXTURE_2D, desc->target.depth);
    md_gl_bind_texture(MEAN_UNIT_PEEL_DEPTH0,   GL_TEXTURE_2D, h->peel_depth[0]);
    md_gl_bind_texture(MEAN_UNIT_PEEL_DEPTH1,   GL_TEXTURE_2D, h->peel_depth[1]);
    md_gl_bind_texture(MEAN_UNIT_PEEL_OPACITY,  GL_TEXTURE_2D, h->peel_opacity);
    glUniform1i(p->loc[U_MEAN_USE_DEPTH], desc->target.depth != 0 ? 1 : 0);
    glUniform1i(p->loc[U_MEAN_USE_DISTANCE], desc->target.radiance_depth != 0 ? 1 : 0);
    glUniform4f(p->loc[U_MEAN_PROJ_ZW], P->elem[2][2], P->elem[3][2], P->elem[2][3], P->elem[3][3]);
    glUniform1f(p->loc[U_MEAN_PIXEL_SIZE], 2.0f / (P->elem[1][1] * (float)desc->target.height));

    glEnable(GL_SCISSOR_TEST);
    glScissor(f->rect[0], f->rect[1], f->rect[2], f->rect[3]);
    glBindVertexArray(ctx->vao);
    glDrawArrays(GL_TRIANGLES, 0, 3);
    glDisable(GL_SCISSOR_TEST);
}

// The frame drawn into the mean, and that over the caller's target. False if the latter could not be done along with it.
// alone: only over the target, the mean stays as it is
static bool mean_update(const md_gl_surfaces_t* ctx, md_gl_surfaces_history_t* h, const frame_t* f, bool alone) {
    const md_gl_surfaces_desc_t* desc = f->desc;
    const int  next = 1 - h->curr;
    const bool distance = desc->target.radiance_depth != 0;
    bool composited = false;

    md_gl_section_push("Mean");
    if (alone) {
        // The two of the mean are not even attached, or the GPU would load and store them
        static const GLenum last_of_all[4] = {GL_NONE, GL_NONE, GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1};
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, ctx->fbo);
        target_attach(GL_COLOR_ATTACHMENT0, desc->target.radiance, desc->target.radiance_depth);
        glDrawBuffers(distance ? 4 : 3, last_of_all);
        composited = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE;
    }
    const bool kept = !composited;
    if (kept) {
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, h->fbo_mean);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, h->mean_color[next], 0);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT1, GL_TEXTURE_2D, h->mean_transmittance[next], 0);
        // and the new mean over the caller's target in the same pass, blended there alone
        target_attach(GL_COLOR_ATTACHMENT2, desc->target.radiance, desc->target.radiance_depth);
        draw_buffers(distance ? 4 : 3);
        composited = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE;
        if (!composited) {
            target_attach(GL_COLOR_ATTACHMENT2, 0, 0);
            draw_buffers(2);
        }
    }
    if (composited) {
        if (desc->target.clear) {
            clear_color(2, 0.0f);
            if (distance) clear_color(3, 0.0f);
        }
        for (int i = 2; i < 4; ++i) {
            glEnablei(GL_BLEND, i);
            glBlendFunci(i, GL_ONE, GL_ONE_MINUS_SRC_ALPHA);
        }
    }

    const mean_program_t* p = &ctx->accumulate;
    glUseProgram(p->id);
    md_gl_bind_texture(MEAN_UNIT_FRAME_COLOR,         GL_TEXTURE_2D, h->color);
    md_gl_bind_texture(MEAN_UNIT_FRAME_TRANSMITTANCE, GL_TEXTURE_2D, h->transmittance);
    md_gl_bind_texture(MEAN_UNIT_FRAME_BEHIND,        GL_TEXTURE_2D, h->behind);
    glUniform1i(p->loc[U_MEAN_SMOOTH], h->frame < SMOOTH_FRAMES ? SMOOTH_RADIUS : 0);
    glUniform1f(p->loc[U_MEAN_WEIGHT], 1.0f / (float)(MD_MIN(h->frame, MD_GL_SURFACES_MAX_FRAMES - 1) + 1));    // Past the last: keep_drawing
    mean_draw(ctx, p, h, f);

    if (composited) {
        target_attach(kept ? GL_COLOR_ATTACHMENT2 : GL_COLOR_ATTACHMENT0, 0, 0);
        glDisable(GL_BLEND);
    }
    for (int unit = 0; unit < MEAN_UNIT_COUNT; ++unit) md_gl_bind_texture(unit, GL_TEXTURE_2D, 0);
    md_gl_section_pop();

    if (kept) {
        h->curr   = next;
        h->frame += 1;
    } else {
        h->first += 1;
    }
    return composited;
}

// The mean as it is over the caller's target
static bool mean_composite(const md_gl_surfaces_t* ctx, const md_gl_surfaces_history_t* h, const frame_t* f) {
    const md_gl_surfaces_desc_t* desc = f->desc;
    const bool distance = desc->target.radiance_depth != 0;
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, ctx->fbo);
    target_attach(GL_COLOR_ATTACHMENT0, desc->target.radiance, desc->target.radiance_depth);
    draw_buffers(distance ? 2 : 1);
    const GLenum status = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER);
    const bool   ok = status == GL_FRAMEBUFFER_COMPLETE;
    if (ok) {
        glViewport(0, 0, desc->target.width, desc->target.height);
        if (desc->target.clear) {
            clear_color(0, 0.0f);
            if (distance) clear_color(1, 0.0f);
        }
        if (f->kinds && h->frame > 0) {
            glEnable(GL_BLEND);
            glBlendFunc(GL_ONE, GL_ONE_MINUS_SRC_ALPHA);
            glUseProgram(ctx->composite.id);
            mean_draw(ctx, &ctx->composite, h, f);
        }
    } else {
        MD_LOG_ERROR("The framebuffer of the target of the surfaces is not complete (0x%04X)", (unsigned int)status);
    }
    target_attach(GL_COLOR_ATTACHMENT0, 0, 0);
    return ok;
}

bool md_gl_surfaces_draw(md_gl_surfaces_t* ctx, md_gl_surfaces_history_t* h, const md_gl_surfaces_desc_t* desc, bool* converged) {
    MD_ASSERT(h && desc);
    if (converged) *converged = true;
    const int width = desc->target.width, height = desc->target.height;
    if (!ctx || !desc->target.radiance || width <= 0 || height <= 0) return false;
    MD_ASSERT(desc->camera.view && desc->camera.proj);

    const md_gl_state_t state = md_gl_state_save();
    if (!history_resize(h, width, height)) {
        md_gl_state_restore(&state);
        return false;
    }

    frame_t f = {
        .desc = desc,
        .view = md_float4x4_load(desc->camera.view),
        .proj = md_float4x4_load(desc->camera.proj),
        .proj_no_jitter = md_float4x4_load(desc->proj_no_jitter ? desc->proj_no_jitter : desc->camera.proj),
    };
    frame_bounds(&f, &h->triangle_count);

    // The first frame of a view is not kept for the mean: while the view moves the next one would not use it
    const uint64_t key = desc_key(desc, &f.view, &f.proj_no_jitter);
    const bool passing = key != h->key;
    if (passing) {
        h->key    = key;
        h->first += h->frame;       // Other thresholds than the last view had: the same ones would stand still on a scene that moves
        h->frame  = 0;
    }

    md_gl_section_push("SURFACES");
    glDisable(GL_SCISSOR_TEST);
    glDisable(GL_CULL_FACE);
    glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
    glFrontFace(GL_CCW);
    glBlendEquation(GL_FUNC_ADD);

    bool done = false;
    if (f.kinds && (h->frame < MD_GL_SURFACES_MAX_FRAMES || desc->keep_drawing)) {
        // The caller's projection, or when that has no jitter one over the pixel by the frame (Halton 2, 3): the mean is then of the
        // area of the pixel, the edges antialiased
        f.mesh_proj = f.proj;
        if (memcmp(&f.proj, &f.proj_no_jitter, sizeof(md_float4x4_t)) == 0) {
            md_float4x4_t J = md_float4x4_ident();
            J.elem[3][0] = 2.0f * (md_halton((int)h->frame + 1, 2) - 0.5f) / (float)width;
            J.elem[3][1] = 2.0f * (md_halton((int)h->frame + 1, 3) - 0.5f) / (float)height;
            f.mesh_proj = md_float4x4_mul(J, f.proj);
        }
        f.index = h->first + h->frame;
        // The same in all of the passes, which compare depths
        f.flat  = surfaces_flat(desc->surfaces, desc->surface_count, &f.view, &f.mesh_proj, height, h->frame < SMOOTH_FRAMES);
        frame_draw(ctx, h, &f);
        done = mean_update(ctx, h, &f, passing);
    }
    if (!f.kinds) h->frame = 0;
    if (!done) done = mean_composite(ctx, h, &f);

    for (int unit = 0; unit < MEAN_UNIT_COUNT; ++unit) {
        md_gl_bind_texture(unit, GL_TEXTURE_2D, 0);
        md_gl_bind_texture(unit, GL_TEXTURE_3D, 0);
    }
    md_gl_section_pop();
    md_gl_state_restore(&state);

    if (converged) *converged = !f.kinds || (h->frame >= MD_GL_SURFACES_MAX_FRAMES && !desc->keep_drawing);
    return done;
}

void md_gl_surfaces_draw_opaque(md_gl_surfaces_t* ctx, const md_gl_surface_t* surfaces, size_t count, const md_gl_camera_t* camera, const md_gl_gbuffer_t* gbuffer) {
    if (!ctx || count == 0) return;
    MD_ASSERT(surfaces && camera && gbuffer);
    const md_gl_state_t state = md_gl_state_save();

    md_gl_section_push("SURFACES");
    md_gl_gbuffer_bind(gbuffer);
    glDisable(GL_CULL_FACE);        // The inside of a surface too, seen where it is open or the near plane cuts it

    const md_float4x4_t V = md_float4x4_load(camera->view);
    const md_float4x4_t P = md_float4x4_load(camera->proj);
    const md_float4x4_t inv_proj = md_float4x4_inverse(P);
    // Drawn with the depth of the G-buffer, which is reversed: z / w from 1 at the near plane to -1 at the far one
    md_float4x4_t reversed = P;
    for (int i = 0; i < 4; ++i) reversed.elem[i][2] = -P.elem[i][2];

    // Where the near plane cuts a surface its inside is seen, and nowhere else: triangles that are open aside
    bool inside = false;
    const float near_plane = md_gl_near_plane(&P);
    for (size_t i = 0; i < count; ++i) {
        for (int c = 0; c < 8 && surfaces[i].spheres && drawable(&surfaces[i]); ++c) inside |= md_float4x4_mul_float3(V, surface_corner(&surfaces[i], c), 1.0f).z > -near_plane;
    }

    const int kinds = surfaces_kinds(surfaces, count);
    const geometry_t mesh = surfaces_flat(surfaces, count, &V, &P, gbuffer->height, false) ? GEOMETRY_FLAT : GEOMETRY_CURVED;
    const md_float4x4_t inv_view = md_float4x4_inverse(V);
    for (int kind = KIND_MESH; kind <= KIND_SADDLES; kind <<= 1) {
        if (!(kinds & kind)) continue;
        const geometry_t geometry = kind == KIND_MESH ? mesh : kind == KIND_SPHERES ? GEOMETRY_SPHERES : GEOMETRY_SADDLES;
        const mesh_program_t* p = kind == KIND_SADDLES ? saddles_program(ctx, PASS_OPAQUE) : &ctx->mesh[PASS_OPAQUE][geometry];
        if (!p) continue;
        glUseProgram(p->id);
        md_gl_gbuffer_set_uniforms(p->id, camera);
        glUniformMatrix4fv(p->loc[U_VIEW], 1, GL_FALSE, &V.elem[0][0]);
        glUniformMatrix4fv(p->loc[U_PROJ], 1, GL_FALSE, &reversed.elem[0][0]);
        glUniformMatrix4fv(p->loc[U_INV_VIEW], 1, GL_FALSE, &inv_view.elem[0][0]);
        glUniformMatrix4fv(p->loc[U_INV_PROJ], 1, GL_FALSE, &inv_proj.elem[0][0]);
        glUniform2f(p->loc[U_INV_RES], 1.0f / (float)gbuffer->width, 1.0f / (float)gbuffer->height);
        glUniform1i(p->loc[U_ORTHO], P.elem[3][3] == 1.0f ? 1 : 0);
        glUniform1f(p->loc[U_NEAR], near_plane);
        surfaces_draw(ctx, p, surfaces, count, geometry, inside ? 2 : 1);
    }
    md_gl_section_pop();

    md_gl_state_restore(&state);
}

// ### SHADING ###

md_str_t md_gl_surface_glsl(void) {
    return MD_GL_SRC(surface_shade_glsl);
}
