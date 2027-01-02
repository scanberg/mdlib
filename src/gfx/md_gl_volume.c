#include <md_gl_volume.h>
#include <md_gl_util.h>

#include <core/md_common.h>
#include <core/md_log.h>
#include <core/md_allocator.h>
#include <core/md_vec_math.h>

#include <md_gl_api.h>

#include <float.h>
#include <math.h>

#include <gl_volume_shaders.inl>

// ### CONTEXT ###

// What is known of a volume: the least and the most in each block of it, by which a ray passes over what shows nothing. Built when it is
// first needed after a touch
#define BLOCK_MIN_SIZE     8        // Voxels along the side of one, at least
#define BLOCK_MAX_PER_AXIS 32       // Larger volumes have larger ones: the proxy draws a box for each
#define BLOCK_CACHE_SIZE   64       // Volumes known at a time

typedef struct {
    GLuint   volume;
    GLuint   minmax;                // RG32F, a texel per block
    uint64_t version;               // Of the texels of the volume
    uint64_t built_version;         // That minmax is of
    uint64_t range_version;         // And that the range is of
    uint64_t last_used;
    int      dim[3];                // Of the volume when it was built
    int      block_dim[3];
    int      block_size;
    float    range[2];
} blocks_t;

// Their uniforms by name. One which a program does not have is at -1, which is ignored, so that they are all set up alike

enum {
    U_VOLUME_BLOCK_SIZE, U_VOLUME_SCALE,
    VOLUME_UNIFORM_COUNT,
};

static const char* const volume_uniforms[VOLUME_UNIFORM_COUNT] = {
    [U_VOLUME_BLOCK_SIZE] = "u_block_size", [U_VOLUME_SCALE] = "u_scale",
};

enum {
    U_ENLARGE_PROJ_ZW,
    ENLARGE_UNIFORM_COUNT,
};

static const char* const enlarge_uniforms[ENLARGE_UNIFORM_COUNT] = {
    [U_ENLARGE_PROJ_ZW] = "u_proj_zw",
};

enum {
    U_BLOCKS_LAYER, U_BLOCKS_BLOCK_SIZE,
    BLOCKS_UNIFORM_COUNT,
};

static const char* const blocks_uniforms[BLOCKS_UNIFORM_COUNT] = {
    [U_BLOCKS_LAYER] = "u_layer", [U_BLOCKS_BLOCK_SIZE] = "u_block_size",
};

enum {
    U_PROXY_MODEL_TO_CLIP, U_PROXY_BLOCK_DIM, U_PROXY_BLOCK_EXT, U_PROXY_CLIP_MIN, U_PROXY_CLIP_MAX, U_PROXY_VALUES, U_PROXY_TAU, U_PROXY_COUNT,
    PROXY_UNIFORM_COUNT,
};

static const char* const proxy_uniforms[PROXY_UNIFORM_COUNT] = {
    [U_PROXY_MODEL_TO_CLIP] = "u_model_to_clip", [U_PROXY_BLOCK_DIM] = "u_block_dim", [U_PROXY_BLOCK_EXT] = "u_block_ext",
    [U_PROXY_CLIP_MIN] = "u_clip_min", [U_PROXY_CLIP_MAX] = "u_clip_max",
    [U_PROXY_VALUES] = "u_iso_values", [U_PROXY_TAU] = "u_iso_tau", [U_PROXY_COUNT] = "u_iso_count",
};

enum {
    U_ISO_VALUES, U_ISO_COLORS, U_ISO_TAU, U_ISO_COUNT,
    U_ISO_LINE_COUNT, U_ISO_LINE_VALUES, U_ISO_LINE_COLORS, U_ISO_LINE_HOVER, U_ISO_LINE_HOVER_VALUE, U_ISO_LINE_WIDTH, U_ISO_FIELD_GRAD_SCALE,
    ISO_UNIFORM_COUNT,
};

static const char* const iso_uniforms[ISO_UNIFORM_COUNT] = {
    [U_ISO_VALUES] = "u_iso_values", [U_ISO_COLORS] = "u_iso_colors", [U_ISO_TAU] = "u_iso_tau", [U_ISO_COUNT] = "u_iso_count",
    [U_ISO_LINE_COUNT] = "u_isoline_count", [U_ISO_LINE_VALUES] = "u_isoline_values", [U_ISO_LINE_COLORS] = "u_isoline_colors",
    [U_ISO_LINE_HOVER] = "u_isoline_hover",
    [U_ISO_LINE_HOVER_VALUE] = "u_isoline_hover_value", [U_ISO_LINE_WIDTH] = "u_isoline_width",
    [U_ISO_FIELD_GRAD_SCALE] = "u_field_grad_scale",
};

enum {
    U_HISTOGRAM_DIM, U_HISTOGRAM_LO, U_HISTOGRAM_INV_EXT, U_HISTOGRAM_BINS,
    HISTOGRAM_UNIFORM_COUNT,
};

static const char* const histogram_uniforms[HISTOGRAM_UNIFORM_COUNT] = {
    [U_HISTOGRAM_DIM] = "u_dim", [U_HISTOGRAM_LO] = "u_lo", [U_HISTOGRAM_INV_EXT] = "u_inv_ext", [U_HISTOGRAM_BINS] = "u_bins",
};

// Their textures, each at the unit which is its place here

enum {
    UNIT_VOLUME, UNIT_DEPTH, UNIT_TRANSFER, UNIT_SLICES,        // One for each of the slices
    UNIT_MINMAX = UNIT_SLICES + MD_GL_VOLUME_MAX_PLANES, UNIT_SHOWN,
    VOLUME_UNIT_COUNT,
};

static const char* const volume_samplers[VOLUME_UNIT_COUNT] = {
    [UNIT_VOLUME] = "u_tex_volume", [UNIT_DEPTH] = "u_tex_depth", [UNIT_TRANSFER] = "u_tex_tf",
    [UNIT_SLICES + 0] = "u_tex_slices[0]", [UNIT_SLICES + 1] = "u_tex_slices[1]", [UNIT_SLICES + 2] = "u_tex_slices[2]", [UNIT_SLICES + 3] = "u_tex_slices[3]",
    [UNIT_SLICES + 4] = "u_tex_slices[4]", [UNIT_SLICES + 5] = "u_tex_slices[5]", [UNIT_SLICES + 6] = "u_tex_slices[6]", [UNIT_SLICES + 7] = "u_tex_slices[7]",
    [UNIT_MINMAX] = "u_tex_minmax", [UNIT_SHOWN] = "u_tex_tf_shown",
};

enum {
    ENLARGE_UNIT_HALF, ENLARGE_UNIT_DEPTH, ENLARGE_UNIT_HALF_DISTANCE,
    ENLARGE_UNIT_COUNT,
};

static const char* const enlarge_samplers[ENLARGE_UNIT_COUNT] = {
    [ENLARGE_UNIT_HALF] = "u_tex_half", [ENLARGE_UNIT_DEPTH] = "u_tex_depth", [ENLARGE_UNIT_HALF_DISTANCE] = "u_tex_half_distance",
};

enum {
    ISO_UNIT_VOLUME, ISO_UNIT_DEPTH, ISO_UNIT_COLOR_VOLUME, ISO_UNIT_FIELD, ISO_UNIT_FIELD_COLORMAP, ISO_UNIT_ENTRY, ISO_UNIT_EXIT,
    ISO_UNIT_COUNT,
};

static const char* const iso_samplers[ISO_UNIT_COUNT] = {
    [ISO_UNIT_VOLUME] = "u_tex_volume", [ISO_UNIT_DEPTH] = "u_tex_depth", [ISO_UNIT_COLOR_VOLUME] = "u_tex_color_volume",
    [ISO_UNIT_FIELD] = "u_tex_field", [ISO_UNIT_FIELD_COLORMAP] = "u_tex_field_colormap", [ISO_UNIT_ENTRY] = "u_tex_entry", [ISO_UNIT_EXIT] = "u_tex_exit",
};

// Of the others the only one
static const char* const volume_sampler[1]   = {"u_tex_volume"};
static const char* const minmax_sampler[1]   = {"u_tex_minmax"};
static const char* const transfer_sampler[1] = {"u_tex_tf"};

typedef enum {
    ISO_UNIFORM,
    ISO_COLOR_VOLUME,
    ISO_FIELD,
    ISO_VARIANT_COUNT
} iso_variant_t;

typedef struct {
    GLuint id;
    GLint  loc[ISO_UNIFORM_COUNT];
    bool   failed;
} iso_program_t;

struct md_gl_volumes_t {
    struct { GLuint id; GLint loc[VOLUME_UNIFORM_COUNT]; }    volume;
    struct { GLuint id; GLint loc[ENLARGE_UNIFORM_COUNT]; }   enlarge;
    struct { GLuint id; GLint loc[BLOCKS_UNIFORM_COUNT]; }    blocks;
    struct { GLuint id; GLint loc[PROXY_UNIFORM_COUNT]; }     proxy;
    struct { GLuint id; GLint loc[HISTOGRAM_UNIFORM_COUNT]; } histogram;
    GLuint shown;
    GLuint point_colors;                        // 0: no compute shaders
    iso_program_t iso[ISO_VARIANT_COUNT][2];    // [Into the G-buffer]. Built when first drawn with

    GLuint vao;                     // Empty: all vertices are from their index
    GLuint fbo;
    GLuint ubo_volume;
    GLuint ubo_iso;

    blocks_t known[BLOCK_CACHE_SIZE];
    uint64_t use_counter;
    uint64_t changed;               // The version of the last touch

    GLuint tex_shown;               // R32F, as wide as the transfer function: how many of its entries up to each have an opacity
    int    shown_size;
    GLuint tex_half;                // RGBA16F, what is drawn at half the resolution
    GLuint tex_half_distance;       // RG16F
    int    half_width, half_height;
    GLuint tex_entry;               // DEPTH_COMPONENT32F, the nearest depth of the proxy
    GLuint tex_exit;                // And the farthest
    int    proxy_width, proxy_height;
    float  time;                    // Of the pattern of samples

    struct {                        // The last one made
        GLuint   target;            // R32F, bins x 1
        GLuint   volume;
        uint64_t version;
        float    lo, hi;
        int      bins;
        float*   counts;
    } bins;
};

// Unique across volumes, contexts, and what is no longer known, so that a texture and a version are of the same texels wherever they
// are seen together
static uint64_t version_counter = 0;

// ### PROGRAMS ###

#define QUAD_VERT MD_STR_LIT( \
    "void main() {\n" \
    "    uint idx = uint(gl_VertexID) % 3u;\n" \
    "    gl_Position = vec4(float(idx & 1u) * 4.0 - 1.0, float((idx >> 1u) & 1u) * 4.0 - 1.0, 0.0, 1.0);\n" \
    "}\n")

static bool program_setup(GLuint* out_id, GLint* loc, const char* const* uniforms, int uniform_count, const char* const* samplers, int sampler_count,
                          const char* block, const md_gl_program_desc_t* desc) {
    const GLuint id = md_gl_program_create(desc);
    *out_id = id;
    if (!id) return false;
    for (int i = 0; i < uniform_count; ++i) loc[i] = glGetUniformLocation(id, uniforms[i]);
    glUseProgram(id);
    for (int i = 0; i < sampler_count; ++i) glUniform1i(glGetUniformLocation(id, samplers[i]), i);
    glUseProgram(0);
    if (block) glUniformBlockBinding(id, glGetUniformBlockIndex(id, block), 0);
    return true;
}

// The one of its kind, built the first time it is asked for. NULL if it does not
static const iso_program_t* iso_program_get(md_gl_volumes_t* ctx, iso_variant_t variant, bool opaque) {
    static const char* const names[ISO_VARIANT_COUNT]   = {"volume isosurfaces", "volume isosurfaces, color volume", "volume isosurfaces, field"};
    static const char* const defines[ISO_VARIANT_COUNT] = {"\n", "#define USE_COLOR_VOLUME\n", "#define USE_FIELD\n"};
    iso_program_t* p = &ctx->iso[variant][opaque];
    if (!p->id && !p->failed) {
        p->failed = !program_setup(&p->id, p->loc, iso_uniforms, ISO_UNIFORM_COUNT, iso_samplers, ISO_UNIT_COUNT, "IsoUniforms", &(md_gl_program_desc_t){
            .name = names[variant],
            .vert = {QUAD_VERT},
            .frag = {md_str_from_cstr(defines[variant]), opaque ? MD_STR_LIT("#define OPAQUE\n") : MD_STR_LIT("\n"), opaque ? md_gl_gbuffer_glsl() : MD_STR_LIT("\n"),
                     MD_GL_SRC(volume_iso_glsl), md_gl_surface_glsl(), MD_GL_SRC(volume_iso_frag)},
        });
    }
    return p->id ? p : NULL;
}

// With a version of its own, and so not by md_gl_program_create. 0 where there are none
static GLuint point_colors_program_create(void) {
    GLint major = 0, minor = 0;
    glGetIntegerv(GL_MAJOR_VERSION, &major);
    glGetIntegerv(GL_MINOR_VERSION, &minor);
    if (major < 4 || (major == 4 && minor < 3) || !glDispatchCompute) return 0;

    const md_str_t src = MD_GL_SRC(volume_point_colors_comp);
    const GLchar*  str = src.ptr;
    const GLint    len = (GLint)src.len;
    const GLuint shader  = glCreateShader(GL_COMPUTE_SHADER);
    const GLuint program = glCreateProgram();
    glShaderSource(shader, 1, &str, &len);
    glCompileShader(shader);
    glAttachShader(program, shader);
    glLinkProgram(program);
    GLint success = 0;
    glGetProgramiv(program, GL_LINK_STATUS, &success);
    if (!success) {
        char err[2048] = "";
        glGetShaderInfoLog(shader, sizeof(err), NULL, err);
        MD_LOG_ERROR("Failed to build the program 'volume point colors', they are found without it:\n%s", err);
        glDeleteProgram(program);
    }
    glDeleteShader(shader);
    return success ? program : 0;
}

// ### UNIFORMS ###

// std140, must match VolumeUniforms in volume.frag
typedef struct {
    md_float4x4_t clip_to_model;
    md_float3_t clip_min;
    float       tf_min;
    md_float3_t clip_max;
    float       tf_inv_ext;
    md_float2_t inv_res;
    float       time;
    float       use_depth;
    md_float4_t planes[MD_GL_VOLUME_MAX_PLANES];
    int32_t     num_planes;
    float       linear_out;
    float       slice;
    float       edge_px;
    float       slice_opacity[MD_GL_VOLUME_MAX_PLANES];
    float       slice_image[MD_GL_VOLUME_MAX_PLANES];       // 1 where a slice is read from its image
    md_float4x4_t slice_rect_from_model[MD_GL_VOLUME_MAX_PLANES];
    md_float4_t slice_edge[MD_GL_VOLUME_MAX_PLANES];
    md_float4_t view_distance;
} volume_uniforms_t;
MD_STATIC_ASSERT(sizeof(volume_uniforms_t) == 64 + 3 * 16 + 8 * 16 + 16 + 2 * 16 + 2 * 16 + 8 * 64 + 8 * 16 + 16, "Must match the std140 layout of the block");

// std140, must match IsoUniforms in volume_iso.glsl
typedef struct {
    md_float4x4_t clip_to_model;
    md_float4x4_t model_to_view;
    md_float4x4_t grad_offsets;
    md_float3_t clip_min;
    float       pad0;
    md_float3_t clip_max;
    float       use_depth;
    md_float3_t sky_radiance;
    float       roughness;
    md_float3_t dir_radiance;
    float       F0;
    md_float3_t light_dir;
    float       field_beg;
    md_float2_t inv_res;
    float       field_inv_ext;
    float       optical_scale;
    float       use_proxy;
    float       entry_from_near;
    float       pad1[2];            // A vec3 is at a multiple of 16 bytes
    md_float3_t ground_radiance;
    float       basic;
    float       basic_ambient;
    float       basic_specular;
    float       linear_colors;
    float       basic_light;
} iso_uniforms_t;
MD_STATIC_ASSERT(sizeof(iso_uniforms_t) == 3 * 64 + 9 * 16, "Must match the std140 layout of the block");

static GLuint uniform_buffer_create(size_t size) {
    GLuint ubo = 0;
    glGenBuffers(1, &ubo);
    glBindBuffer(GL_UNIFORM_BUFFER, ubo);
    glBufferData(GL_UNIFORM_BUFFER, (GLsizeiptr)size, NULL, GL_DYNAMIC_DRAW);
    glBindBuffer(GL_UNIFORM_BUFFER, 0);
    return ubo;
}

static void uniform_buffer_set(GLuint ubo, const void* data, size_t size) {
    glBindBuffer(GL_UNIFORM_BUFFER, ubo);
    glBufferSubData(GL_UNIFORM_BUFFER, 0, (GLsizeiptr)size, data);
    glBindBuffer(GL_UNIFORM_BUFFER, 0);
    glBindBufferBase(GL_UNIFORM_BUFFER, 0, ubo);
}

// ### CREATE ###

md_gl_volumes_t* md_gl_volumes_create(void) {
    md_gl_volumes_t* ctx = md_alloc(md_get_heap_allocator(), sizeof(md_gl_volumes_t));
    md_memset(ctx, 0, sizeof(md_gl_volumes_t));

    bool ok = true;
    ok = program_setup(&ctx->volume.id, ctx->volume.loc, volume_uniforms, VOLUME_UNIFORM_COUNT, volume_samplers, VOLUME_UNIT_COUNT, "DvrUniforms", &(md_gl_program_desc_t){
        .name = "volume", .vert = {QUAD_VERT}, .frag = {MD_GL_SRC(volume_frag)}}) && ok;
    ok = program_setup(&ctx->shown, NULL, NULL, 0, transfer_sampler, 1, NULL, &(md_gl_program_desc_t){
        .name = "volume shown", .vert = {QUAD_VERT}, .frag = {MD_GL_SRC(volume_shown_frag)}}) && ok;
    ok = program_setup(&ctx->enlarge.id, ctx->enlarge.loc, enlarge_uniforms, ENLARGE_UNIFORM_COUNT, enlarge_samplers, ENLARGE_UNIT_COUNT, NULL, &(md_gl_program_desc_t){
        .name = "volume enlarge", .vert = {QUAD_VERT}, .frag = {MD_GL_SRC(volume_enlarge_frag)}}) && ok;
    ok = program_setup(&ctx->blocks.id, ctx->blocks.loc, blocks_uniforms, BLOCKS_UNIFORM_COUNT, volume_sampler, 1, NULL, &(md_gl_program_desc_t){
        .name = "volume blocks", .vert = {QUAD_VERT}, .frag = {MD_GL_SRC(volume_blocks_frag)}}) && ok;
    ok = program_setup(&ctx->proxy.id, ctx->proxy.loc, proxy_uniforms, PROXY_UNIFORM_COUNT, minmax_sampler, 1, NULL, &(md_gl_program_desc_t){
        .name = "volume proxy", .vert = {MD_GL_SRC(volume_proxy_vert)}, .frag = {MD_GL_SRC(volume_proxy_frag)}}) && ok;
    ok = program_setup(&ctx->histogram.id, ctx->histogram.loc, histogram_uniforms, HISTOGRAM_UNIFORM_COUNT, volume_sampler, 1, NULL, &(md_gl_program_desc_t){
        .name = "volume histogram", .vert = {MD_GL_SRC(volume_histogram_vert)}, .frag = {MD_GL_SRC(volume_histogram_frag)}}) && ok;
    if (!ok) {
        md_gl_volumes_destroy(ctx);
        return NULL;
    }
    ctx->point_colors = point_colors_program_create();

    glGenVertexArrays(1, &ctx->vao);
    glGenFramebuffers(1, &ctx->fbo);
    ctx->ubo_volume = uniform_buffer_create(sizeof(volume_uniforms_t));
    ctx->ubo_iso    = uniform_buffer_create(sizeof(iso_uniforms_t));
    ctx->changed    = ++version_counter;
    return ctx;
}

void md_gl_volumes_destroy(md_gl_volumes_t* ctx) {
    if (!ctx) return;
    // 0 is ignored
    glDeleteProgram(ctx->volume.id);
    glDeleteProgram(ctx->shown);
    glDeleteProgram(ctx->enlarge.id);
    glDeleteProgram(ctx->blocks.id);
    glDeleteProgram(ctx->proxy.id);
    glDeleteProgram(ctx->histogram.id);
    glDeleteProgram(ctx->point_colors);
    for (int v = 0; v < ISO_VARIANT_COUNT; ++v) {
        for (int o = 0; o < 2; ++o) glDeleteProgram(ctx->iso[v][o].id);
    }
    for (int i = 0; i < BLOCK_CACHE_SIZE; ++i) glDeleteTextures(1, &ctx->known[i].minmax);
    const GLuint textures[] = {ctx->tex_shown, ctx->tex_half, ctx->tex_half_distance, ctx->tex_entry, ctx->tex_exit, ctx->bins.target};
    glDeleteTextures((GLsizei)MD_COUNTOF(textures), textures);
    glDeleteBuffers(1, &ctx->ubo_volume);
    glDeleteBuffers(1, &ctx->ubo_iso);
    glDeleteVertexArrays(1, &ctx->vao);
    glDeleteFramebuffers(1, &ctx->fbo);
    if (ctx->bins.counts) md_free(md_get_heap_allocator(), ctx->bins.counts, sizeof(float) * ctx->bins.bins);
    md_free(md_get_heap_allocator(), ctx, sizeof(md_gl_volumes_t));
}

// ### TARGETS ###

static void texture_storage(GLuint* tex, GLint internal_format, GLenum format, int width, int height) {
    if (!*tex) glGenTextures(1, tex);
    glBindTexture(GL_TEXTURE_2D, *tex);
    glTexImage2D(GL_TEXTURE_2D, 0, internal_format, width, height, 0, format, GL_FLOAT, NULL);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAX_LEVEL,  0);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
    glBindTexture(GL_TEXTURE_2D, 0);
}

static bool framebuffer_complete(const char* what) {
    const GLenum status = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER);
    if (status == GL_FRAMEBUFFER_COMPLETE) return true;
    MD_LOG_ERROR("The framebuffer of %s is not complete (0x%04X)", what, (unsigned int)status);
    return false;
}

static bool target_bind(const md_gl_volumes_t* ctx, GLuint color, GLuint distance, int width, int height, bool clear) {
    static const GLenum buffers[2] = {GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1};
    static const GLfloat zero[4] = {0};
    const int count = distance ? 2 : 1;
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, ctx->fbo);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, color, 0);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT1, GL_TEXTURE_2D, distance, 0);
    glDrawBuffers(count, buffers);
    if (!framebuffer_complete("a volume")) return false;
    glViewport(0, 0, width, height);
    for (int i = 0; clear && i < count; ++i) glClearBufferfv(GL_COLOR, i, zero);
    return true;
}

// That of the caller, which is the framebuffer that was bound when there is no color
static bool caller_target_bind(const md_gl_volumes_t* ctx, const md_gl_volume_target_t* target, GLuint distance, const md_gl_state_t* state) {
    if (target->color) return target_bind(ctx, target->color, distance, target->width, target->height, target->clear);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, (GLuint)state->fbo);
    glViewport(state->viewport[0], state->viewport[1], state->viewport[2], state->viewport[3]);
    return true;
}

static void draw_all(const md_gl_volumes_t* ctx) {
    glBindVertexArray(ctx->vao);
    glDrawArrays(GL_TRIANGLES, 0, 3);
}

// What all of the passes have in common. The state is the caller's again after them
static void state_begin(void) {
    glDisable(GL_DEPTH_TEST);
    glDisable(GL_CULL_FACE);
    glDisable(GL_SCISSOR_TEST);
    glDisable(GL_BLEND);
    glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
    glDepthMask(GL_TRUE);
    glBlendEquation(GL_FUNC_ADD);
}

// Premultiplied over what is there
static void state_blend(void) {
    glDisable(GL_DEPTH_TEST);
    glDepthMask(GL_FALSE);
    glEnable(GL_BLEND);
    glBlendFunc(GL_ONE, GL_ONE_MINUS_SRC_ALPHA);
}

static bool volume_dim(int dim[3], GLuint volume) {
    dim[0] = dim[1] = dim[2] = 0;
    if (!volume || !glIsTexture(volume)) return false;
    glBindTexture(GL_TEXTURE_3D, volume);
    glGetTexLevelParameteriv(GL_TEXTURE_3D, 0, GL_TEXTURE_WIDTH,  &dim[0]);
    glGetTexLevelParameteriv(GL_TEXTURE_3D, 0, GL_TEXTURE_HEIGHT, &dim[1]);
    glGetTexLevelParameteriv(GL_TEXTURE_3D, 0, GL_TEXTURE_DEPTH,  &dim[2]);
    glBindTexture(GL_TEXTURE_3D, 0);
    return dim[0] > 0 && dim[1] > 0 && dim[2] > 0;
}

// ### BLOCKS ###

static blocks_t* blocks_find(const md_gl_volumes_t* ctx, GLuint volume) {
    for (int i = 0; i < BLOCK_CACHE_SIZE; ++i) {
        if (ctx->known[i].volume == volume) return (blocks_t*)&ctx->known[i];
    }
    return NULL;
}

// Those of the volume, not yet built if it was not known: in a free place, or else that of the one used longest ago
static blocks_t* blocks_get(md_gl_volumes_t* ctx, GLuint volume) {
    blocks_t* b = blocks_find(ctx, volume);
    if (b) return b;
    b = &ctx->known[0];
    for (int i = 0; i < BLOCK_CACHE_SIZE && b->volume; ++i) {
        if (!ctx->known[i].volume || ctx->known[i].last_used < b->last_used) b = &ctx->known[i];
    }
    *b = (blocks_t){
        .volume    = volume,
        .minmax    = b->minmax,     // The texture is used again, with another storage
        .version   = ++version_counter,
        .last_used = ++ctx->use_counter,
    };
    return b;
}

void md_gl_volumes_touch(md_gl_volumes_t* ctx, uint32_t volume) {
    if (!ctx || !volume) return;
    ctx->changed = ++version_counter;
    blocks_get(ctx, volume)->version = ctx->changed;
}

uint64_t md_gl_volumes_version(const md_gl_volumes_t* ctx, uint32_t volume) {
    const blocks_t* b = ctx && volume ? blocks_find(ctx, volume) : NULL;
    return b ? b->version : 0;
}

uint64_t md_gl_volumes_version_any(const md_gl_volumes_t* ctx) {
    return ctx ? ctx->changed : 0;
}

// Those of the volume as it is. NULL if they can not be made. Draws, and leaves its state behind
static blocks_t* blocks_update(md_gl_volumes_t* ctx, GLuint volume, const int dim[3]) {
    blocks_t* b = blocks_get(ctx, volume);
    b->last_used = ++ctx->use_counter;

    const bool same_dim = b->dim[0] == dim[0] && b->dim[1] == dim[1] && b->dim[2] == dim[2];
    if (b->minmax && same_dim && b->built_version == b->version) return b;

    int size = BLOCK_MIN_SIZE;
    while (MD_DIV_UP(MD_MAX(dim[0], MD_MAX(dim[1], dim[2])), size) > BLOCK_MAX_PER_AXIS) size *= 2;
    const int block_dim[3] = {MD_DIV_UP(dim[0], size), MD_DIV_UP(dim[1], size), MD_DIV_UP(dim[2], size)};

    if (!b->minmax) glGenTextures(1, &b->minmax);
    if (!same_dim || b->block_size != size || b->built_version == 0) {
        glBindTexture(GL_TEXTURE_3D, b->minmax);
        glTexImage3D(GL_TEXTURE_3D, 0, GL_RG32F, block_dim[0], block_dim[1], block_dim[2], 0, GL_RG, GL_FLOAT, NULL);
        glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAX_LEVEL,  0);
        glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
        glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
        glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_WRAP_R, GL_CLAMP_TO_EDGE);
        glBindTexture(GL_TEXTURE_3D, 0);
    }

    md_gl_section_push("Block min/max");
    state_begin();
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, ctx->fbo);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT1, GL_TEXTURE_2D, 0, 0);
    glDrawBuffer(GL_COLOR_ATTACHMENT0);
    glViewport(0, 0, block_dim[0], block_dim[1]);
    glUseProgram(ctx->blocks.id);
    glUniform1i(ctx->blocks.loc[U_BLOCKS_BLOCK_SIZE], size);
    md_gl_bind_texture(0, GL_TEXTURE_3D, volume);
    bool ok = true;
    for (int z = 0; ok && z < block_dim[2]; ++z) {
        glFramebufferTextureLayer(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, b->minmax, 0, z);
        ok = z > 0 || framebuffer_complete("the blocks of a volume");
        if (!ok) break;
        glUniform1i(ctx->blocks.loc[U_BLOCKS_LAYER], z);
        draw_all(ctx);
    }
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, 0, 0);
    md_gl_bind_texture(0, GL_TEXTURE_3D, 0);
    md_gl_section_pop();
    if (!ok) return NULL;

    for (int i = 0; i < 3; ++i) {
        b->dim[i]       = dim[i];
        b->block_dim[i] = block_dim[i];
    }
    b->block_size    = size;
    b->built_version = b->version;
    return b;
}

bool md_gl_volumes_range(md_gl_volumes_t* ctx, uint32_t volume, float* out_min, float* out_max) {
    MD_ASSERT(out_min && out_max);
    if (!ctx || !volume) return false;
    const md_gl_state_t state = md_gl_state_save();
    int dim[3];
    blocks_t* b = volume_dim(dim, volume) ? blocks_update(ctx, volume, dim) : NULL;
    if (b && b->range_version != b->built_version) {
        const size_t count = (size_t)b->block_dim[0] * (size_t)b->block_dim[1] * (size_t)b->block_dim[2];
        md_temp_scope_t temp = md_temp_begin();
        float* minmax = md_temp_alloc_array(temp, float, 2 * count);
        glBindTexture(GL_TEXTURE_3D, b->minmax);
        glGetTexImage(GL_TEXTURE_3D, 0, GL_RG, GL_FLOAT, minmax);
        glBindTexture(GL_TEXTURE_3D, 0);
        float lo = FLT_MAX, hi = -FLT_MAX;
        for (size_t i = 0; i < count; ++i) {
            lo = MD_MIN(lo, minmax[2 * i]);
            hi = MD_MAX(hi, minmax[2 * i + 1]);
        }
        md_temp_end(temp);
        b->range[0] = lo;
        b->range[1] = hi;
        b->range_version = b->built_version;
    }
    md_gl_state_restore(&state);
    if (!b) return false;
    *out_min = b->range[0];
    *out_max = b->range[1];
    return b->range[0] <= b->range[1];
}

const float* md_gl_volumes_histogram(md_gl_volumes_t* ctx, uint32_t volume, float lo, float hi, int bins) {
    if (!ctx || !volume || bins <= 0 || bins > 4096 || !(hi > lo)) return NULL;
    const uint64_t version = md_gl_volumes_version(ctx, volume);
    if (ctx->bins.counts && ctx->bins.volume == volume && ctx->bins.version == version && ctx->bins.lo == lo && ctx->bins.hi == hi && ctx->bins.bins == bins) {
        return ctx->bins.counts;
    }

    const md_gl_state_t state = md_gl_state_save();
    int dim[3];
    bool ok = volume_dim(dim, volume) && (int64_t)dim[0] * dim[1] * dim[2] < INT32_MAX;
    if (ok && (!ctx->bins.counts || ctx->bins.bins != bins)) {
        texture_storage(&ctx->bins.target, GL_R32F, GL_RED, bins, 1);
        if (ctx->bins.counts) md_free(md_get_heap_allocator(), ctx->bins.counts, sizeof(float) * ctx->bins.bins);
        ctx->bins.counts = md_alloc(md_get_heap_allocator(), sizeof(float) * bins);
        ctx->bins.bins   = bins;
    }
    ctx->bins.volume = 0;
    if (ok) ok = target_bind(ctx, ctx->bins.target, 0, bins, 1, true);
    if (ok) {
        md_gl_section_push("Volume histogram");
        state_begin();
        const GLboolean point_size = glIsEnabled(GL_PROGRAM_POINT_SIZE);
        glDisable(GL_PROGRAM_POINT_SIZE);
        glEnable(GL_BLEND);
        glBlendFunc(GL_ONE, GL_ONE);
        glUseProgram(ctx->histogram.id);
        glUniform3i(ctx->histogram.loc[U_HISTOGRAM_DIM], dim[0], dim[1], dim[2]);
        glUniform1f(ctx->histogram.loc[U_HISTOGRAM_LO], lo);
        glUniform1f(ctx->histogram.loc[U_HISTOGRAM_INV_EXT], 1.0f / (hi - lo));
        glUniform1i(ctx->histogram.loc[U_HISTOGRAM_BINS], bins);
        md_gl_bind_texture(0, GL_TEXTURE_3D, volume);
        glBindVertexArray(ctx->vao);
        glDrawArrays(GL_POINTS, 0, (GLsizei)(dim[0] * dim[1] * dim[2]));
        glBindFramebuffer(GL_READ_FRAMEBUFFER, ctx->fbo);
        glReadBuffer(GL_COLOR_ATTACHMENT0);
        glReadPixels(0, 0, bins, 1, GL_RED, GL_FLOAT, ctx->bins.counts);
        md_gl_bind_texture(0, GL_TEXTURE_3D, 0);
        if (point_size) glEnable(GL_PROGRAM_POINT_SIZE);
        md_gl_section_pop();
        ctx->bins.volume  = volume;
        ctx->bins.version = version;
        ctx->bins.lo      = lo;
        ctx->bins.hi      = hi;
    }
    md_gl_state_restore(&state);
    return ok ? ctx->bins.counts : NULL;
}

// ### THROUGH A TRANSFER FUNCTION ###

static void box_get(md_float3_t* out_min, md_float3_t* out_max, const md_gl_volume_box_t* box) {
    *out_min = box->min;
    *out_max = box->max;
    bool none = true;
    for (int i = 0; i < 3; ++i) none = none && box->min.elem[i] == 0.0f && box->max.elem[i] == 0.0f;
    if (none) *out_max = md_float3_set(1.0f, 1.0f, 1.0f);
}

// What the volume is passed over by: its blocks, and which values the transfer function shows. NULL if it can not be
static const blocks_t* volume_blocks(md_gl_volumes_t* ctx, GLuint volume, GLuint transfer) {
    int dim[3], size = 0;
    if (!volume_dim(dim, volume)) return NULL;
    glBindTexture(GL_TEXTURE_2D, transfer);
    glGetTexLevelParameteriv(GL_TEXTURE_2D, 0, GL_TEXTURE_WIDTH, &size);
    glBindTexture(GL_TEXTURE_2D, 0);
    if (size <= 0) return NULL;

    const blocks_t* blocks = blocks_update(ctx, volume, dim);
    if (!blocks) return NULL;

    if (ctx->shown_size != size) {
        texture_storage(&ctx->tex_shown, GL_R32F, GL_RED, size, 1);
        ctx->shown_size = size;
    }
    if (!target_bind(ctx, ctx->tex_shown, 0, size, 1, false)) return NULL;
    glUseProgram(ctx->shown);
    md_gl_bind_texture(0, GL_TEXTURE_2D, transfer);
    draw_all(ctx);
    md_gl_bind_texture(0, GL_TEXTURE_2D, 0);
    return blocks;
}

bool md_gl_volumes_draw(md_gl_volumes_t* ctx, const md_gl_volume_desc_t* desc) {
    MD_ASSERT(desc);
    const md_gl_volume_target_t* target = &desc->target;
    const bool slices      = desc->slices != NULL;
    const int  slice_count = slices ? (int)MD_MIN(desc->slice_count, MD_GL_VOLUME_MAX_PLANES) : 0;
    const int  plane_count = slices ? slice_count : desc->planes ? (int)MD_MIN(desc->plane_count, MD_GL_VOLUME_MAX_PLANES) : 0;
    bool needs_volume = !slices;
    for (int i = 0; i < slice_count; ++i) needs_volume |= desc->slices[i].opacity > 0.0f && !desc->slices[i].image;
    if (!ctx || (needs_volume && !desc->volume) || !desc->transfer_function || target->width <= 0 || target->height <= 0) return false;
    MD_ASSERT(desc->camera.view && desc->camera.proj);

    ctx->time = desc->dither ? fmodf(ctx->time + 0.01f, 100.0f) : 0.0f;

    const md_float4x4_t proj = md_float4x4_load(desc->camera.proj);
    const md_float4x4_t model_to_view = md_float4x4_mul(md_float4x4_load(desc->camera.view), desc->model);
    const md_float4x4_t model_to_clip = md_float4x4_mul(proj, model_to_view);
    const float ext = desc->range_end - desc->range_beg;

    volume_uniforms_t data = {
        .clip_to_model = md_float4x4_inverse(model_to_clip),
        .tf_min        = desc->range_beg,
        .tf_inv_ext    = ext != 0.0f ? 1.0f / ext : 1.0f,
        .inv_res       = {1.0f / (float)target->width, 1.0f / (float)target->height},
        .time          = ctx->time,
        .use_depth     = target->depth ? 1.0f : 0.0f,
        .num_planes    = plane_count,
        .linear_out    = desc->linear ? 1.0f : 0.0f,
        .slice         = slices ? 1.0f : 0.0f,
        .edge_px       = desc->slice_edge,
    };
    box_get(&data.clip_min, &data.clip_max, &desc->box);
    for (int i = 0; i < plane_count; ++i) data.planes[i] = slices ? desc->slices[i].plane : desc->planes[i];
    for (int i = 0; i < slice_count; ++i) {
        const md_gl_volume_slice_t* s = &desc->slices[i];
        data.slice_opacity[i] = s->opacity;
        data.slice_image[i]   = s->image ? 1.0f : 0.0f;
        data.slice_rect_from_model[i] = s->rect;
        data.slice_edge[i]    = s->edge;
    }
    for (int i = 0; i < 4; ++i) data.view_distance.elem[i] = -model_to_view.elem[i][2];

    const md_gl_state_t state = md_gl_state_save();
    md_gl_section_push("VOLUME");

    // At half the resolution it is drawn beside the target, then over it
    const bool half = desc->fast && !slices && target->depth && target->color;
    const int  half_width = (target->width + 1) / 2, half_height = (target->height + 1) / 2;
    if (half && (ctx->half_width != half_width || ctx->half_height != half_height)) {
        texture_storage(&ctx->tex_half,          GL_RGBA16F, GL_RGBA, half_width, half_height);
        texture_storage(&ctx->tex_half_distance, GL_RG16F,   GL_RG,   half_width, half_height);
        ctx->half_width  = half_width;
        ctx->half_height = half_height;
    }

    state_begin();
    const blocks_t* blocks = slices ? NULL : volume_blocks(ctx, desc->volume, desc->transfer_function);
    bool ok = half ? target_bind(ctx, ctx->tex_half, target->distance ? ctx->tex_half_distance : 0, half_width, half_height, true)
                   : caller_target_bind(ctx, target, target->distance, &state);
    if (ok) {
        uniform_buffer_set(ctx->ubo_volume, &data, sizeof(data));

        // Every unit has a texture of the kind the shader reads, also those it does not read
        const GLuint any_volume = desc->volume ? desc->volume : slice_count > 0 ? desc->slices[0].image : 0;
        md_gl_bind_texture(UNIT_VOLUME,   GL_TEXTURE_3D, any_volume);
        md_gl_bind_texture(UNIT_DEPTH,    GL_TEXTURE_2D, target->depth);
        md_gl_bind_texture(UNIT_TRANSFER, GL_TEXTURE_2D, desc->transfer_function);
        for (int i = 0; i < MD_GL_VOLUME_MAX_PLANES; ++i) {
            const GLuint image = i < slice_count ? desc->slices[i].image : 0;
            md_gl_bind_texture(UNIT_SLICES + i, GL_TEXTURE_3D, image ? image : any_volume);
        }
        md_gl_bind_texture(UNIT_MINMAX, GL_TEXTURE_3D, blocks ? blocks->minmax : any_volume);
        md_gl_bind_texture(UNIT_SHOWN,  GL_TEXTURE_2D, blocks ? ctx->tex_shown : desc->transfer_function);

        glUseProgram(ctx->volume.id);
        glUniform1i(ctx->volume.loc[U_VOLUME_SCALE], half ? 2 : 1);
        glUniform1f(ctx->volume.loc[U_VOLUME_BLOCK_SIZE], blocks ? (float)blocks->block_size : 0.0f);

        state_blend();
        md_gl_section_push("Raycast");
        draw_all(ctx);
        md_gl_section_pop();

        if (half) {
            ok = caller_target_bind(ctx, target, target->distance, &state);
            if (ok) {
                md_gl_bind_texture(ENLARGE_UNIT_HALF,          GL_TEXTURE_2D, ctx->tex_half);
                md_gl_bind_texture(ENLARGE_UNIT_DEPTH,         GL_TEXTURE_2D, target->depth);
                md_gl_bind_texture(ENLARGE_UNIT_HALF_DISTANCE, GL_TEXTURE_2D, ctx->tex_half_distance);
                glUseProgram(ctx->enlarge.id);
                glUniform4f(ctx->enlarge.loc[U_ENLARGE_PROJ_ZW], proj.elem[2][2], proj.elem[3][2], proj.elem[2][3], proj.elem[3][3]);
                draw_all(ctx);
            }
        }
        for (int unit = 0; unit < VOLUME_UNIT_COUNT; ++unit) {
            md_gl_bind_texture(unit, GL_TEXTURE_2D, 0);
            md_gl_bind_texture(unit, GL_TEXTURE_3D, 0);
        }
    }
    md_gl_section_pop();
    md_gl_state_restore(&state);
    return ok;
}

// ### ISOSURFACES ###

// Whether a corner of the box is at the near plane or behind it. Then the rays start there and not at the nearest depth of the proxy,
// which has none of the faces of a box around the eye
static bool near_plane_cuts(const md_float4x4_t* model_to_clip, md_float3_t lo, md_float3_t hi) {
    for (int i = 0; i < 8; ++i) {
        const md_float4_t p = {(i & 1) ? hi.x : lo.x, (i & 2) ? hi.y : lo.y, (i & 4) ? hi.z : lo.z, 1.0f};
        const md_float4_t c = md_float4x4_mul_float4(*model_to_clip, p);
        if (c.z <= -c.w) return true;
    }
    return false;
}

// The boxes of the blocks which can hold a surface, into the nearest and the farthest depth
static bool proxy_draw(md_gl_volumes_t* ctx, const blocks_t* b, const md_float4x4_t* model_to_clip, md_float3_t clip_min, md_float3_t clip_max,
                       const float* values, const float* tau, int count, int width, int height) {
    if (ctx->proxy_width < width || ctx->proxy_height < height) {
        ctx->proxy_width  = MD_MAX(ctx->proxy_width,  width);
        ctx->proxy_height = MD_MAX(ctx->proxy_height, height);
        texture_storage(&ctx->tex_entry, GL_DEPTH_COMPONENT32F, GL_DEPTH_COMPONENT, ctx->proxy_width, ctx->proxy_height);
        texture_storage(&ctx->tex_exit,  GL_DEPTH_COMPONENT32F, GL_DEPTH_COMPONENT, ctx->proxy_width, ctx->proxy_height);
    }

    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, ctx->fbo);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, 0, 0);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT1, GL_TEXTURE_2D, 0, 0);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_DEPTH_ATTACHMENT,  GL_TEXTURE_2D, ctx->tex_entry, 0);
    glDrawBuffer(GL_NONE);
    const bool ok = framebuffer_complete("the blocks of an isosurface");
    if (ok) {
        md_gl_section_push("Entry / exit");
        state_begin();              // Both faces: the nearest and the farthest of each box count
        glViewport(0, 0, width, height);
        glEnable(GL_DEPTH_TEST);
        // A box which reaches past the far plane, or in front of the near plane, is not cut there but has its depth. Else the farthest
        // could be that of a front face
        const GLboolean depth_clamp = glIsEnabled(GL_DEPTH_CLAMP);
        glEnable(GL_DEPTH_CLAMP);

        const float block_ext[3] = {
            (float)b->block_size / (float)b->dim[0],
            (float)b->block_size / (float)b->dim[1],
            (float)b->block_size / (float)b->dim[2],
        };
        const GLint*  loc   = ctx->proxy.loc;
        const GLsizei boxes = b->block_dim[0] * b->block_dim[1] * b->block_dim[2];
        glUseProgram(ctx->proxy.id);
        md_gl_bind_texture(0, GL_TEXTURE_3D, b->minmax);
        glUniformMatrix4fv(loc[U_PROXY_MODEL_TO_CLIP], 1, GL_FALSE, &model_to_clip->elem[0][0]);
        glUniform3i (loc[U_PROXY_BLOCK_DIM], b->block_dim[0], b->block_dim[1], b->block_dim[2]);
        glUniform3fv(loc[U_PROXY_BLOCK_EXT], 1, block_ext);
        glUniform3fv(loc[U_PROXY_CLIP_MIN],  1, clip_min.elem);
        glUniform3fv(loc[U_PROXY_CLIP_MAX],  1, clip_max.elem);
        glUniform1fv(loc[U_PROXY_VALUES], count, values);
        glUniform1fv(loc[U_PROXY_TAU],    count, tau);
        glUniform1i (loc[U_PROXY_COUNT],  count);
        glBindVertexArray(ctx->vao);

        static const GLfloat farthest = 1.0f, nearest = 0.0f;
        glClearBufferfv(GL_DEPTH, 0, &farthest);
        glDepthFunc(GL_LESS);
        glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, 14, boxes);

        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_TEXTURE_2D, ctx->tex_exit, 0);
        glClearBufferfv(GL_DEPTH, 0, &nearest);
        glDepthFunc(GL_GREATER);
        glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, 14, boxes);

        if (!depth_clamp) glDisable(GL_DEPTH_CLAMP);
        glDisable(GL_DEPTH_TEST);
        md_gl_section_pop();
    }
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_TEXTURE_2D, 0, 0);
    return ok;
}

// Over the target, or into the G-buffer when there is one
static bool isosurfaces_draw(md_gl_volumes_t* ctx, const md_gl_volume_isosurfaces_desc_t* desc, const md_gl_gbuffer_t* gbuffer) {
    MD_ASSERT(desc && (desc->surfaces || desc->surface_count == 0));
    const bool opaque = gbuffer != NULL;
    const md_gl_volume_target_t* target = &desc->target;
    if (!ctx || !desc->volume || target->width <= 0 || target->height <= 0) return false;
    MD_ASSERT(desc->camera.view && desc->camera.proj);

    const bool use_field        = desc->coloring == MD_GL_SURFACE_FIELD && desc->field_volume && desc->field_colormap;
    const bool use_color_volume = desc->coloring == MD_GL_SURFACE_COLOR_VOLUME && desc->color_volume;
    const iso_program_t* p = iso_program_get(ctx, use_field ? ISO_FIELD : use_color_volume ? ISO_COLOR_VOLUME : ISO_UNIFORM, opaque);
    if (!p) return false;

    const int   count = (int)MD_MIN(desc->surface_count, MD_GL_VOLUME_MAX_ISOSURFACES);
    float       values[MD_GL_VOLUME_MAX_ISOSURFACES] = {0};
    md_float4_t colors[MD_GL_VOLUME_MAX_ISOSURFACES] = {0};
    float       tau   [MD_GL_VOLUME_MAX_ISOSURFACES] = {0};
    for (int i = 0; i < count; ++i) {
        values[i] = desc->surfaces[i].value;
        colors[i] = desc->surfaces[i].color;
        tau[i]    = opaque ? 0.0f : desc->surfaces[i].optical_density;
    }

    const md_gl_state_t state = md_gl_state_save();
    int dim[3];
    if (!volume_dim(dim, desc->volume)) {
        md_gl_state_restore(&state);
        return false;
    }

    const md_float4x4_t view = md_float4x4_load(desc->camera.view);
    const md_float4x4_t proj = md_float4x4_load(desc->camera.proj);
    const md_float4x4_t model_to_view = md_float4x4_mul(view, desc->model);
    const md_float4x4_t view_to_model = md_float4x4_inverse(model_to_view);
    const md_float4x4_t model_to_clip = md_float4x4_mul(proj, model_to_view);

    // The shortest side of a voxel. A gradient over offsets of it along the axes of the view is the normal in view space as it is
    float h = FLT_MAX;
    for (int i = 0; i < 3; ++i) h = MD_MIN(h, md_float3_length(md_float3_from_float4(desc->model.col[i])) / (float)dim[i]);
    h = MD_MAX(1.0e-6f, h);

    const float n1 = 1.0f;
    const float n2 = desc->ior > 0.0f ? desc->ior : 1.5f;
    const float field_ext = desc->field_range_end - desc->field_range_beg;
    const md_gl_shading_t* look = &desc->shading;
    const md_directional_light_t light = look->lighting.num_directional_lights > 0 ? look->lighting.directional_lights[0] : (md_directional_light_t){.direction = {0, 0, 1}};

    iso_uniforms_t data = {
        .clip_to_model   = md_float4x4_inverse(model_to_clip),
        .model_to_view   = model_to_view,
        .grad_offsets    = md_float4x4_mul(view_to_model, md_float4x4_scale(h, h, h)),
        .use_depth       = target->depth && !opaque ? 1.0f : 0.0f,      // That of the G-buffer is tested
        .sky_radiance    = look->lighting.environment.sky_radiance,
        .roughness       = desc->roughness,
        .dir_radiance    = light.irradiance,
        .F0              = powf((n1 - n2) / (n1 + n2), 2.0f),
        .light_dir       = md_float3_normalize(md_float4x4_mul_float3(view, light.direction, 0.0f)),
        .field_beg       = desc->field_range_beg,
        .inv_res         = {1.0f / (float)target->width, 1.0f / (float)target->height},
        .field_inv_ext   = field_ext != 0.0f ? 1.0f / field_ext : 0.0f,
        .optical_scale   = MD_GL_SURFACE_EXTINCTION,
        .ground_radiance = look->lighting.environment.ground_radiance,
        .basic           = look->mode == MD_GL_SHADING_BASIC ? 1.0f : 0.0f,
        .basic_ambient   = MD_CLAMP(look->basic.ambient, 0.0f, 1.0f),
        .basic_specular  = MD_MAX(look->basic.specular, 0.0f),
        .linear_colors   = look->colors == MD_GL_COLORS_LINEAR ? 1.0f : 0.0f,
        .basic_light     = MD_MAX(look->basic.light, 0.0f),
    };
    box_get(&data.clip_min, &data.clip_max, &desc->box);
    data.entry_from_near = near_plane_cuts(&model_to_clip, data.clip_min, data.clip_max) ? 1.0f : 0.0f;

    md_gl_section_push("ISOSURFACES");
    const blocks_t* blocks = count > 0 ? blocks_update(ctx, desc->volume, dim) : NULL;
    const bool use_proxy = blocks && proxy_draw(ctx, blocks, &model_to_clip, data.clip_min, data.clip_max, values, tau, count, target->width, target->height);
    data.use_proxy = use_proxy ? 1.0f : 0.0f;

    state_begin();
    bool ok = true;
    if (opaque) {
        md_gl_gbuffer_bind(gbuffer);
        glDisable(GL_CULL_FACE);
    } else {
        ok = caller_target_bind(ctx, target, 0, &state);
        state_blend();
    }
    if (ok && count > 0) {
        uniform_buffer_set(ctx->ubo_iso, &data, sizeof(data));

        md_gl_bind_texture(ISO_UNIT_VOLUME, GL_TEXTURE_3D, desc->volume);
        md_gl_bind_texture(ISO_UNIT_DEPTH,  GL_TEXTURE_2D, opaque ? 0 : target->depth);
        if (use_color_volume) md_gl_bind_texture(ISO_UNIT_COLOR_VOLUME, GL_TEXTURE_3D, desc->color_volume);
        if (use_field) {
            md_gl_bind_texture(ISO_UNIT_FIELD,          GL_TEXTURE_3D, desc->field_volume);
            md_gl_bind_texture(ISO_UNIT_FIELD_COLORMAP, GL_TEXTURE_2D, desc->field_colormap);
        }
        md_gl_bind_texture(ISO_UNIT_ENTRY, GL_TEXTURE_2D, use_proxy ? ctx->tex_entry : 0);
        md_gl_bind_texture(ISO_UNIT_EXIT,  GL_TEXTURE_2D, use_proxy ? ctx->tex_exit  : 0);

        glUseProgram(p->id);
        glUniform1fv(p->loc[U_ISO_VALUES], count, values);
        glUniform4fv(p->loc[U_ISO_COLORS], count, colors[0].elem);
        glUniform1fv(p->loc[U_ISO_TAU],    count, tau);
        glUniform1i (p->loc[U_ISO_COUNT],  count);
        if (use_field) {
            // The gradient of the field is over the same offsets as the normals
            const bool  lines = md_gl_isolines_active(&desc->isolines);
            const GLint line_count = lines ? (GLint)MD_MIN(desc->isolines.count, MD_GL_ISOLINES_MAX) : 0;
            glUniform1i(p->loc[U_ISO_LINE_COUNT], line_count);
            if (line_count > 0) {
                md_float4_t line_colors[MD_GL_ISOLINES_MAX];
                md_gl_isolines_colors(line_colors, &desc->isolines);
                glUniform1fv(p->loc[U_ISO_LINE_VALUES], line_count, desc->isolines.values);
                glUniform4fv(p->loc[U_ISO_LINE_COLORS], line_count, line_colors[0].elem);
            }
            glUniform1i(p->loc[U_ISO_LINE_HOVER], lines && desc->isolines.hover ? 1 : 0);
            glUniform1f(p->loc[U_ISO_LINE_HOVER_VALUE], desc->isolines.hover_value);
            glUniform1f(p->loc[U_ISO_LINE_WIDTH], MD_MAX(desc->isolines.width, 0.0f));
            glUniform1f(p->loc[U_ISO_FIELD_GRAD_SCALE], 0.5f / h);
        }
        if (opaque) md_gl_gbuffer_set_uniforms(p->id, &desc->camera);

        md_gl_section_push("Raycast");
        draw_all(ctx);
        md_gl_section_pop();

        for (int unit = 0; unit < ISO_UNIT_COUNT; ++unit) {
            md_gl_bind_texture(unit, GL_TEXTURE_2D, 0);
            md_gl_bind_texture(unit, GL_TEXTURE_3D, 0);
        }
    }
    md_gl_section_pop();
    md_gl_state_restore(&state);
    return ok;
}

bool md_gl_volumes_draw_isosurfaces(md_gl_volumes_t* ctx, const md_gl_volume_isosurfaces_desc_t* desc) {
    return isosurfaces_draw(ctx, desc, NULL);
}

bool md_gl_volumes_draw_isosurfaces_opaque(md_gl_volumes_t* ctx, const md_gl_volume_isosurfaces_desc_t* desc, const md_gl_gbuffer_t* gbuffer) {
    MD_ASSERT(gbuffer);
    return isosurfaces_draw(ctx, desc, gbuffer);
}

// ### COLOR VOLUMES ###

static md_float4_t color_unpack(uint32_t c) {
    return (md_float4_t){(float)(c & 0xFF) / 255.f, (float)((c >> 8) & 0xFF) / 255.f, (float)((c >> 16) & 0xFF) / 255.f, (float)(c >> 24) / 255.f};
}

static uint32_t color_pack(md_float4_t c) {
    uint32_t r = 0;
    for (int i = 0; i < 4; ++i) r |= (uint32_t)(MD_CLAMP(c.elem[i], 0.0f, 1.0f) * 255.0f + 0.5f) << (8 * i);
    return r;
}

static float points_power(const md_gl_volume_points_t* points) {
    return points->power > 0.0f ? points->power : 4.0f;
}

// Must match volume_point_colors.comp. The weights are relative to the largest of them, over the points that can matter in each block of
// 8^3 voxels
void md_gl_color_volume_write(uint32_t* out_colors, const int dim[3], const md_float4x4_t* index_to_world, const md_gl_volume_points_t* points) {
    MD_ASSERT(out_colors && dim && index_to_world && points);
    const int    BLOCK  = 8;
    const float  CUTOFF = 20.0f;    // A point of a weight less than exp(-CUTOFF) of the largest is left out
    const size_t count  = points->count;
    if (dim[0] <= 0 || dim[1] <= 0 || dim[2] <= 0 || count == 0) return;

    md_temp_scope_t temp = md_temp_begin();
    md_float4_t* xyzk  = md_temp_alloc_array(temp, md_float4_t, count);     // w: power / (2 sigma^2)
    md_float4_t* color = md_temp_alloc_array(temp, md_float4_t, count);
    uint32_t*    near_points = md_temp_alloc_array(temp, uint32_t, count);
    const float  power = points_power(points);
    for (size_t i = 0; i < count; ++i) {
        const float sigma = MD_MAX(points->xyzs[i].w, 0.1f);
        xyzk[i]   = md_float4_set(points->xyzs[i].x, points->xyzs[i].y, points->xyzs[i].z, power / (2.0f * sigma * sigma));
        color[i]  = color_unpack(points->colors[i]);
    }
    const md_float4x4_t M = *index_to_world;

    for (int bz = 0; bz < dim[2]; bz += BLOCK) {
        for (int by = 0; by < dim[1]; by += BLOCK) {
            for (int bx = 0; bx < dim[0]; bx += BLOCK) {
                const int lo[3] = {bx, by, bz};
                const int hi[3] = {MD_MIN(bx + BLOCK, dim[0]) - 1, MD_MIN(by + BLOCK, dim[1]) - 1, MD_MIN(bz + BLOCK, dim[2]) - 1};

                // The bounds of the centers of its voxels in the world, where the volume may be turned
                md_float3_t bmin = md_float3_set( FLT_MAX,  FLT_MAX,  FLT_MAX);
                md_float3_t bmax = md_float3_set(-FLT_MAX, -FLT_MAX, -FLT_MAX);
                for (int c = 0; c < 8; ++c) {
                    const md_float4_t idx = {(float)((c & 1) ? hi[0] : lo[0]), (float)((c & 2) ? hi[1] : lo[1]), (float)((c & 4) ? hi[2] : lo[2]), 1.0f};
                    const md_float3_t p = md_float3_from_float4(md_float4x4_mul_float4(M, idx));
                    bmin = md_float3_min(bmin, p);
                    bmax = md_float3_max(bmax, p);
                }

                // The largest exponent that some point has at least all over the block, then the points that can matter there
                float e_best = -FLT_MAX;
                for (size_t i = 0; i < count; ++i) {
                    const md_float3_t p = md_float3_from_float4(xyzk[i]);
                    const md_float3_t d = md_float3_max(md_float3_abs(md_float3_sub(p, bmin)), md_float3_abs(md_float3_sub(p, bmax)));
                    e_best = MD_MAX(e_best, -md_float3_dot(d, d) * xyzk[i].w);
                }
                size_t near_count = 0;
                for (size_t i = 0; i < count; ++i) {
                    const md_float3_t p = md_float3_from_float4(xyzk[i]);
                    const md_float3_t d = md_float3_sub(p, md_float3_clamp(p, bmin, bmax));
                    if (-md_float3_dot(d, d) * xyzk[i].w >= e_best - CUTOFF) near_points[near_count++] = (uint32_t)i;
                }

                for (int z = lo[2]; z <= hi[2]; ++z) {
                    for (int y = lo[1]; y <= hi[1]; ++y) {
                        for (int x = lo[0]; x <= hi[0]; ++x) {
                            const md_float3_t xw = md_float3_from_float4(md_float4x4_mul_float4(M, md_float4_set((float)x, (float)y, (float)z, 1.0f)));
                            float m   = -FLT_MAX;       // The largest exponent so far, which the sums are relative to
                            float sum = 0.0f;
                            md_float4_t acc = {0};
                            for (size_t j = 0; j < near_count; ++j) {
                                const uint32_t i = near_points[j];
                                const md_float3_t d = md_float3_sub(xw, md_float3_from_float4(xyzk[i]));
                                const float e = -md_float3_dot(d, d) * xyzk[i].w;
                                if (e > m) {
                                    const float scale = expf(m - e);
                                    sum = sum * scale + 1.0f;
                                    acc = md_float4_add(md_float4_mul1(acc, scale), color[i]);
                                    m = e;
                                } else {
                                    const float w = expf(e - m);
                                    sum += w;
                                    acc = md_float4_add(acc, md_float4_mul1(color[i], w));
                                }
                            }
                            const md_float4_t c = sum > 0.0f ? md_float4_mul1(acc, 1.0f / sum) : md_float4_set(1.0f, 1.0f, 1.0f, 0.0f);
                            out_colors[(size_t)x + ((size_t)y + (size_t)z * (size_t)dim[1]) * (size_t)dim[0]] = color_pack(c);
                        }
                    }
                }
            }
        }
    }
    md_temp_end(temp);
}

void md_gl_volumes_color_volume(md_gl_volumes_t* ctx, uint32_t color_volume, const int dim[3], const md_float4x4_t* index_to_world, const md_gl_volume_points_t* points) {
    MD_ASSERT(dim && index_to_world && points);
    if (!glIsTexture(color_volume)) {
        MD_LOG_ERROR("The color volume is no texture");
        return;
    }
    if (points->count == 0 || dim[0] <= 0 || dim[1] <= 0 || dim[2] <= 0) return;

    if (!ctx || !ctx->point_colors) {
        md_temp_scope_t temp = md_temp_begin();
        uint32_t* colors = md_temp_alloc_array(temp, uint32_t, (size_t)dim[0] * (size_t)dim[1] * (size_t)dim[2]);
        md_gl_color_volume_write(colors, dim, index_to_world, points);
        glBindTexture(GL_TEXTURE_3D, color_volume);
        glTexSubImage3D(GL_TEXTURE_3D, 0, 0, 0, 0, dim[0], dim[1], dim[2], GL_RGBA, GL_UNSIGNED_BYTE, colors);
        glBindTexture(GL_TEXTURE_3D, 0);
        md_temp_end(temp);
        return;
    }

    md_gl_section_push("Point colors");
    const GLuint program = ctx->point_colors;
    glUseProgram(program);
    glUniformMatrix4fv(glGetUniformLocation(program, "u_voxel_to_world"), 1, GL_FALSE, &index_to_world->elem[0][0]);
    glUniform3iv(glGetUniformLocation(program, "u_volume_dim"), 1, dim);
    glUniform1i (glGetUniformLocation(program, "u_num_points"), (GLint)points->count);
    glUniform1f (glGetUniformLocation(program, "u_power"), points_power(points));

    GLuint buffers[2] = {0};
    const void*  data[2] = {points->xyzs, points->colors};
    const size_t size[2] = {sizeof(md_float4_t) * points->count, sizeof(uint32_t) * points->count};
    glGenBuffers(2, buffers);
    for (GLuint i = 0; i < 2; ++i) {
        glBindBuffer(GL_SHADER_STORAGE_BUFFER, buffers[i]);
        glBufferData(GL_SHADER_STORAGE_BUFFER, (GLsizeiptr)size[i], data[i], GL_STREAM_DRAW);
        glBindBufferBase(GL_SHADER_STORAGE_BUFFER, i, buffers[i]);
    }
    glBindImageTexture(0, color_volume, 0, GL_TRUE, 0, GL_WRITE_ONLY, GL_RGBA8);
    glDispatchCompute((GLuint)MD_DIV_UP(dim[0], 8), (GLuint)MD_DIV_UP(dim[1], 8), (GLuint)MD_DIV_UP(dim[2], 8));
    glMemoryBarrier(GL_TEXTURE_FETCH_BARRIER_BIT | GL_SHADER_IMAGE_ACCESS_BARRIER_BIT);
    glBindImageTexture(0, 0, 0, GL_FALSE, 0, GL_WRITE_ONLY, GL_RGBA8);
    glBindBuffer(GL_SHADER_STORAGE_BUFFER, 0);
    glDeleteBuffers(2, buffers);
    glUseProgram(0);
    md_gl_section_pop();
}
