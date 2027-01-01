/*-----------------------------------------------------------------------
  Copyright (c) 2014, NVIDIA. All rights reserved.

  Redistribution and use in source and binary forms, with or without
  modification, are permitted provided that the following conditions
  are met:
   * Redistributions of source code must retain the above copyright
     notice, this list of conditions and the following disclaimer.
   * Neither the name of its contributors may be used to endorse
     or promote products derived from this software without specific
     prior written permission.

  THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS ``AS IS'' AND ANY
  EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
  IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
  PURPOSE ARE DISCLAIMED.  IN NO EVENT SHALL THE COPYRIGHT OWNER OR
  CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
  EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
  PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
  PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY
  OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
  (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
  OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
-----------------------------------------------------------------------*/

// The depth linearization (post/depth_linear.frag) and proj_info are based on NVIDIA's gl_ssao sample and are covered by the
// notice above

#include <md_gl_post.h>
#include <md_gl_util.h>

#include <core/md_common.h>
#include <core/md_log.h>
#include <core/md_allocator.h>
#include <core/md_vec_math.h>

#include <md_gl_api.h>

#include <math.h>
#include <string.h>

#include <gl_post_shaders.inl>

// Every pass is a triangle over the corner of the textures it draws into (target_set), which reads others (program_use). The
// textures of md_gl_post_t can be larger than a view, which then has their corner.

// ### CONSTANTS ###

// The visibilities. None depends on the scale of the scene: the sampling range is in screen space and the occlusion test is
// angular, so there is no radius in the world to tune.
#define DEPTH_MAX_MIP    5          // Must match AO_MAX_MIP in ao.frag and ao_quality.frag
#define AO_R_MIN         2.0f       // Smallest sampling distance in pixels
#define AO_REACH         0.1f       // Largest, a fraction of the height of the view
#define SHADOW_R_MIN     1.0f
#define SHADOW_REACH     0.3f       // Further: a cavity is in the shadow of its rim as far below it as the slant of the light carries it
#define SAMPLE_PATTERNS  64         // Of the frames of temporal ones: 16 permutations of the 4 sets of the ambient occlusion

// The depth of field, at half resolution
#define DOF_TILE         8          // Pixels per side, must match TILE in the shaders
#define DOF_MAX_COC      0.04f      // The circle of confusion is clamped to this fraction of the height of the view
#define DOF_MAX_BANDS    8

// The velocities, for motion blur: pixels per side of a tile
#define VELOCITY_TILE    8

#define MATERIAL_ROUGHNESS 0.4f
#define MATERIAL_F0        0.04f

// ### CONTEXT ###

typedef enum {
    PROGRAM_COPY,
    PROGRAM_DEPTH_MIP,
    PROGRAM_VELOCITY_TILE_MAX,
    PROGRAM_VELOCITY_NEIGHBOR_MAX,
    PROGRAM_DOF_PREPASS,
    PROGRAM_DOF_TILE,
    PROGRAM_DOF_GATHER,
    PROGRAM_DOF_NEAR_DOWN,
    PROGRAM_DOF_NEAR,
    PROGRAM_DOF_LAYER_DOWN,
    PROGRAM_DOF_LAYER,
    PROGRAM_DOF_COMPOSITE,
    PROGRAM_DISPLAY,
    PROGRAM_LUMA,
    PROGRAM_FXAA,
    PROGRAM_TAA,                    // [+ upscale + 2 * motion blur]
    PROGRAM_UPSCALE = PROGRAM_TAA + 4,
    PROGRAM_PRESENT,
    PROGRAM_PRESENT_MARKS,

    // [+ perspective]
    PROGRAM_DEPTH_LINEAR,
    PROGRAM_AO                  = PROGRAM_DEPTH_LINEAR + 2,
    PROGRAM_AO_QUALITY          = PROGRAM_AO + 2,
    PROGRAM_SHADOW              = PROGRAM_AO_QUALITY + 2,
    PROGRAM_VISIBILITY_TEMPORAL = PROGRAM_SHADOW + 2,
    PROGRAM_VISIBILITY_BLUR     = PROGRAM_VISIBILITY_TEMPORAL + 2,
    PROGRAM_VISIBILITY_UPSAMPLE = PROGRAM_VISIBILITY_BLUR + 2,
    PROGRAM_COMPOSE             = PROGRAM_VISIBILITY_UPSAMPLE + 2,
    PROGRAM_COUNT               = PROGRAM_COMPOSE + 2,
} program_t;

// What was accumulated over the frames of a view: written to one texture while the other, of the last frame, is read
typedef struct {
    GLuint tex[2];
    int    curr;                    // Which was written last
    bool   valid;
    int    width, height;           // Of the view it is of
    int    source;                  // What it was made of
    md_float4x4_t view, proj;
} history_t;

struct md_gl_post_history_t {
    history_t visibility;           // Half res RG32UI (the two, frame count, normal, linear depth), packed by visibility_temporal.frag
    int       visibility_width, visibility_height;      // Its textures. They only grow
    uint32_t  frame;                // Which sample pattern of the visibilities is next
    md_float3_t light;              // Toward the key light, in the world, in the frame before
    history_t taa;                  // RGB10_A2 (RGBA16F with matte), of the size of the image shown
    int       taa_width, taa_height;
    bool      taa_matte;
};

struct md_gl_post_t {
    GLuint program[PROGRAM_COUNT];
    GLuint vao;
    GLuint fbo;
    uint32_t attached;              // To the framebuffer, how many textures
    float  time;                    // Seeds the noise

    int width, height;              // The textures which are of the size of the G-buffer
    int out_width, out_height;      // Those which are of the size of the image shown

    GLuint depth;                   // R32F: linear, with DEPTH_MAX_MIP mips of a rotated grid
    int    depth_levels;
    GLuint hdr[2];                  // Ping-pong: shading, depth of field
    GLuint ldr[2];                  // Ping-pong: everything after the display transform
    bool   matte;                   // They have an alpha of more than 2 bits (settings)
    GLuint out[2];                  // The same once it is upscaled
    GLuint coverage;                // RG8: of the geometry, through the depth of field, and of what is over it (dof_composite)
    GLuint rgbl;                    // RGBA8: color and luma for FXAA
    GLuint velocity[2];             // the largest of each tile, with its depth, and of the tiles about it
    int    velocity_width, velocity_height;

    struct {                        // RG16 (ambient occlusion, shadow): how much there is to see of the light
        GLuint    half[2];          // Half res, ping-pong
        GLuint    full;             // What is used
    } visibility;

    struct {
        int    width, height;       // Half res
        GLuint half_color;          // Half res RGBA16F: color + signed circle of confusion (mipmapped)
        GLuint far_layer;           // Half res RGBA16F: the far layer, and what is behind the foreground
        GLuint near_layer;          // Half res RGBA16F: the near layer, premultiplied
        GLuint half_cover, far_cover, near_cover;   // Half res R8, R8, RG16F: the coverage of the geometry in them (the first mipmapped), and
                                    // the circle of the last
        GLuint tile[2];             // Tile res RGBA16F: (max near, max far, min near circle), and of the tiles about it
        GLuint src[3];              // Half res RGBA16F: near, far (mipmapped), circle (mipmapped)
        GLuint band_src;            // RGBA16F, level i: the source of near band i + 1
        GLuint band_coc;            // RG16F,   level i: its circle of confusion, its coverage
        GLuint band_acc;            // RGBA16F, level i: the near field of bands i + 1 and up
        GLuint band_acc_cover;      // RG16F,   level i: its coverage and circle
        int    band_top;            // The coarsest near band
        int    band_width, band_height;     // Of level 0 of the band textures (level 1 of the pyramid, padded)
        // What is over the scene, made when there is something: half res (mipmapped), blurred, as it is beside a surface, and at last
        // at full res
        GLuint layer[4];            // RGBA16F, premultiplied
        GLuint layer_coc[2];        // RGBA16F, RG16F, half res: its circle of confusion and coverage (mipmapped), and what of them is about here
    } dof;
};

// What the passes know of the view
typedef struct {
    int  width, height;             // The G-buffer's part of its textures
    int  out_width, out_height;     // The viewport
    bool perspective;
    md_float4x4_t view, proj, prev_view, prev_proj;
    md_float2_t jitter, prev_jitter;            // In pixels of the G-buffer
    md_float4_t proj_info, prev_proj_info;
    float pixel_scale;              // The size of a pixel in the world: at depth 1 (perspective), or anywhere (orthographic)
    md_float2_t depth_row;          // Of the projection: the depth times w is x * z + y, z in view space
    float z_far;
    int region[4];                  // What is processed: from (x, y) to (x, y), in pixels. All 0: everything
} view_t;

// ### PROGRAMS ###

#define MAX_SAMPLERS 11
#define SAMPLERS(...) (const char* const[MAX_SAMPLERS]){__VA_ARGS__}

static GLuint program_create(const char* name, md_str_t frag, const char* defines, const char* const samplers[MAX_SAMPLERS]) {
    const GLuint program = md_gl_program_create(&(md_gl_program_desc_t){
        .name = name,
        .vert = {MD_GL_SRC(quad_vert)},
        .frag = {md_str_from_cstr(defines), frag},
    });
    if (program) {
        // The unit of a sampler is its place in the list, which is that of its texture in program_use
        glUseProgram(program);
        for (int i = 0; i < MAX_SAMPLERS && samplers[i]; ++i) {
            glUniform1i(glGetUniformLocation(program, samplers[i]), i);
        }
        // All of the textures, but for the pass which reads a part of one
        glUniform2f(glGetUniformLocation(program, "u_tc_scl"), 1.0f, 1.0f);
        glUseProgram(0);
    }
    return program;
}

static bool programs_create(md_gl_post_t* post) {
    GLuint* p = post->program;
    p[PROGRAM_COPY]                  = program_create("copy",                  MD_GL_SRC(copy_frag),                  "\n", SAMPLERS("u_texture"));
    p[PROGRAM_DEPTH_MIP]             = program_create("depth mip",             MD_GL_SRC(depth_mip_frag),             "\n", SAMPLERS("u_tex_linear_depth"));
    p[PROGRAM_VELOCITY_TILE_MAX]     = program_create("velocity tile max",     MD_GL_SRC(velocity_tile_max_frag),     "#define TILE_SIZE " MD_STRINGIFY_VAL(VELOCITY_TILE) "\n", SAMPLERS("u_tex_vel", "u_tex_linear_depth"));
    p[PROGRAM_VELOCITY_NEIGHBOR_MAX] = program_create("velocity neighbor max", MD_GL_SRC(velocity_neighbor_max_frag), "\n", SAMPLERS("u_tex_vel"));
    p[PROGRAM_DOF_PREPASS]           = program_create("dof prepass",           MD_GL_SRC(dof_prepass_frag),           "\n", SAMPLERS("u_tex_color", "u_tex_linear_depth", "u_tex_albedo"));
    p[PROGRAM_DOF_TILE]              = program_create("dof tile",              MD_GL_SRC(dof_tile_frag),              "\n", SAMPLERS("u_tex", "u_tex_near_src", "u_tex_coc_src"));
    p[PROGRAM_DOF_GATHER]            = program_create("dof gather",            MD_GL_SRC(dof_gather_frag),            "\n", SAMPLERS("u_tex", "u_tex_tile", "u_tex_far_src", "u_tex_coc_src", "u_tex_cover"));
    p[PROGRAM_DOF_NEAR_DOWN]         = program_create("dof near down",         MD_GL_SRC(dof_near_down_frag),         "\n", SAMPLERS("u_tex_near_src", "u_tex_coc_src"));
    p[PROGRAM_DOF_NEAR]              = program_create("dof near",              MD_GL_SRC(dof_near_frag),              "\n", SAMPLERS("u_tex_src", "u_tex_coc", "u_tex_up", "u_tex_up_cover", "u_tex_tile"));
    p[PROGRAM_DOF_COMPOSITE]         = program_create("dof composite",         MD_GL_SRC(dof_composite_frag),         "\n", SAMPLERS("u_tex_color", "u_tex_linear_depth", "u_tex_far", "u_tex_near", "u_tex_albedo", "u_tex_far_cover", "u_tex_near_cover", "u_tex_radiance", "u_tex_layer", "u_tex_layer_beside", "u_tex_layer_coc"));
    p[PROGRAM_DOF_LAYER_DOWN]        = program_create("dof layer down",        MD_GL_SRC(dof_layer_down_frag),        "\n", SAMPLERS("u_tex_radiance", "u_tex_radiance_depth"));
    p[PROGRAM_DOF_LAYER]             = program_create("dof layer",             MD_GL_SRC(dof_layer_frag),             "\n", SAMPLERS("u_tex_layer", "u_tex_layer_coc", "u_tex", "u_tex_cover"));
    p[PROGRAM_DISPLAY]               = program_create("display transform",     MD_GL_SRC(display_frag),               "\n", SAMPLERS("u_texture", "u_texture_coverage", "u_texture_iso", "u_texture_overlay"));
    p[PROGRAM_LUMA]                  = program_create("luma",                  MD_GL_SRC(luma_frag),                  "\n", SAMPLERS("u_tex_rgba"));
    p[PROGRAM_FXAA]                  = program_create("fxaa",                  MD_GL_SRC(fxaa_frag),                  "#define FXAA_PC 1\n#define FXAA_GLSL_130 1\n#define FXAA_QUALITY__PRESET 12\n", SAMPLERS("u_tex_rgbl"));
    p[PROGRAM_UPSCALE]               = program_create("upscale",               MD_GL_SRC(upscale_frag),               "\n", SAMPLERS("u_tex"));
    p[PROGRAM_PRESENT]               = program_create("present",               MD_GL_SRC(present_frag),               "\n", SAMPLERS("u_texture"));
    p[PROGRAM_PRESENT_MARKS]         = program_create("present marks",         MD_GL_SRC(present_frag),               "#define MARKS 1\n", SAMPLERS("u_texture", "u_marks", "u_marks_group"));

    static const char* const taa_defines[4] = {
        "#define USE_MOTION_BLUR 0\n#define UPSCALE 0\n", "#define USE_MOTION_BLUR 0\n#define UPSCALE 1\n",
        "#define USE_MOTION_BLUR 1\n#define UPSCALE 0\n", "#define USE_MOTION_BLUR 1\n#define UPSCALE 1\n",
    };
    for (int i = 0; i < 4; ++i) {
        p[PROGRAM_TAA + i] = program_create("taa", MD_GL_SRC(taa_frag), taa_defines[i], SAMPLERS("u_tex_linear_depth", "u_tex_main", "u_tex_prev", "u_tex_vel", "u_tex_vel_neighbormax"));
    }

    static const char* const view_defines[2] = {"#define PERSPECTIVE 0\n", "#define PERSPECTIVE 1\n"};
    for (int i = 0; i < 2; ++i) {
        const char* d = view_defines[i];
        p[PROGRAM_DEPTH_LINEAR        + i] = program_create("depth linear",        MD_GL_SRC(depth_linear_frag),        d, SAMPLERS("u_tex_depth"));
        p[PROGRAM_AO                  + i] = program_create("ao",                  MD_GL_SRC(ao_frag),                  d, SAMPLERS("u_tex_linear_depth", "u_tex_normal"));
        p[PROGRAM_AO_QUALITY          + i] = program_create("ao quality",          MD_GL_SRC(ao_quality_frag),          d, SAMPLERS("u_tex_linear_depth", "u_tex_normal"));
        p[PROGRAM_SHADOW              + i] = program_create("shadow",              MD_GL_SRC(shadow_frag),              d, SAMPLERS("u_tex_linear_depth", "u_tex_normal"));
        p[PROGRAM_VISIBILITY_TEMPORAL + i] = program_create("visibility temporal", MD_GL_SRC(visibility_temporal_frag), d, SAMPLERS("u_tex_visibility", "u_tex_linear_depth", "u_tex_normal", "u_tex_history", "u_tex_velocity"));
        p[PROGRAM_VISIBILITY_BLUR     + i] = program_create("visibility blur",     MD_GL_SRC(visibility_blur_frag),     d, SAMPLERS("u_tex_visibility", "u_tex_linear_depth", "u_tex_normal", "u_tex_history"));
        p[PROGRAM_VISIBILITY_UPSAMPLE + i] = program_create("visibility upsample", MD_GL_SRC(visibility_upsample_frag), d, SAMPLERS("u_tex_visibility", "u_tex_linear_depth", "u_tex_normal"));
        p[PROGRAM_COMPOSE             + i] = program_create("compose",             MD_GL_SRC(compose_frag),             d, SAMPLERS("u_texture_depth", "u_texture_color", "u_texture_normal", "u_texture_visibility", "u_texture_traced_light", "u_texture_traced_visibility"));
    }

    for (int i = 0; i < PROGRAM_COUNT; ++i) {
        if (!p[i]) return false;
    }
    return true;
}

// ### PASSES ###

// Textures for the two arguments they are passed by, the names and how many
#define TEXTURES(...) (const GLuint[]){__VA_ARGS__}, (uint32_t)(sizeof((const GLuint[]){__VA_ARGS__}) / sizeof(GLuint))

// The pass draws into a level of these textures, all of it or their corner
static void target_set(md_gl_post_t* post, int width, int height, int level, const GLuint tex[], uint32_t count) {
    static const GLenum buffers[] = {GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1, GL_COLOR_ATTACHMENT2, GL_COLOR_ATTACHMENT3, GL_COLOR_ATTACHMENT4};
    MD_ASSERT(count <= MD_COUNTOF(buffers));
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, post->fbo);
    for (uint32_t i = 0; i < count; ++i) {
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, buffers[i], GL_TEXTURE_2D, tex[i], level);
    }
    for (uint32_t i = count; i < post->attached; ++i) {
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, buffers[i], GL_TEXTURE_2D, 0, 0);
    }
    post->attached = count;
    glDrawBuffers((GLsizei)count, buffers);
    glViewport(0, 0, width, height);
}

// The pass reads these textures: those of the samplers of the program, in order (programs_create)
static GLuint program_use(const md_gl_post_t* post, int program, const GLuint tex[], uint32_t count) {
    for (uint32_t i = 0; i < count; ++i) {
        glActiveTexture(GL_TEXTURE0 + i);
        glBindTexture(GL_TEXTURE_2D, tex[i]);
    }
    glUseProgram(post->program[program]);
    return post->program[program];
}

static void set_int  (GLuint p, const char* name, int x)                            { glUniform1i(glGetUniformLocation(p, name), x); }
static void set_float(GLuint p, const char* name, float x)                          { glUniform1f(glGetUniformLocation(p, name), x); }
static void set_vec2 (GLuint p, const char* name, float x, float y)                 { glUniform2f(glGetUniformLocation(p, name), x, y); }
static void set_vec3 (GLuint p, const char* name, const md_float3_t* v, int count)  { glUniform3fv(glGetUniformLocation(p, name), count, v->elem); }
static void set_vec4 (GLuint p, const char* name, const md_float4_t* v, int count)  { glUniform4fv(glGetUniformLocation(p, name), count, v->elem); }
static void set_mat4 (GLuint p, const char* name, const md_float4x4_t* m)           { glUniformMatrix4fv(glGetUniformLocation(p, name), 1, GL_FALSE, &m->elem[0][0]); }

// Limits what is drawn to the region of the view, at the resolution of a mip level, in a target with its origin at (x, y)
static void region_use(const view_t* v, int level, int x, int y) {
    const int* r = v->region;
    if (r[2] <= r[0] || r[3] <= r[1]) return;
    const int x0 = r[0] >> level, x1 = MD_DIV_UP(r[2], 1 << level);
    const int y0 = r[1] >> level, y1 = MD_DIV_UP(r[3], 1 << level);
    glEnable(GL_SCISSOR_TEST);
    glScissor(x + x0, y + y0, x1 - x0, y1 - y0);
}

static void draw(void) {
    glDrawArrays(GL_TRIANGLES, 0, 3);
}

// Restricts what is read of the texture bound to some of its levels, so that another can be drawn into
static void texture_set_levels(int base, int max) {
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_BASE_LEVEL, base);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAX_LEVEL,  max);
}

static void texture_make(GLuint* tex, GLint format, int width, int height, int levels, GLenum min_filter, GLenum mag_filter) {
    if (!*tex) glGenTextures(1, tex);
    glBindTexture(GL_TEXTURE_2D, *tex);
    const bool integer = format == GL_RG32UI;
    for (int level = 0; level < levels; ++level) {
        // There is no data, but its format and type have to be ones which go with the internal format
        glTexImage2D(GL_TEXTURE_2D, level, format, MD_MAX(width >> level, 1), MD_MAX(height >> level, 1), 0,
            integer ? GL_RGBA_INTEGER : GL_RGBA, integer ? GL_UNSIGNED_INT : GL_FLOAT, NULL);
    }
    texture_set_levels(0, levels - 1);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, (GLint)min_filter);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, (GLint)mag_filter);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
    glBindTexture(GL_TEXTURE_2D, 0);
}

static int mip_count(int width, int height) {
    int levels = 1;
    while ((width >> levels) > 0 || (height >> levels) > 0) ++levels;
    return levels;
}

// The other one of a pair
static inline GLuint other(const GLuint pair[2], GLuint tex) {
    return pair[tex == pair[0]];
}

// ### TEXTURES ###

static void visibility_make(md_gl_post_t* post, int width, int height) {
    // Must have the dimensions of level 1 of the linear depth, which has the depths that go with it
    const int w = MD_MAX(width / 2, 1);
    const int h = MD_MAX(height / 2, 1);
    for (int i = 0; i < 2; ++i) {
        texture_make(&post->visibility.half[i], GL_RG16, w, h, 1, GL_NEAREST, GL_NEAREST);
    }
    texture_make(&post->visibility.full, GL_RG16, width, height, 1, GL_NEAREST, GL_NEAREST);
}

static void dof_make(md_gl_post_t* post, int width, int height) {
    const int w = MD_MAX(width / 2, 1);
    const int h = MD_MAX(height / 2, 1);
    post->dof.width  = w;
    post->dof.height = h;
    const int levels = mip_count(w, h);
    texture_make(&post->dof.half_color, GL_RGBA16F, w, h, levels, GL_LINEAR_MIPMAP_LINEAR, GL_LINEAR);
    texture_make(&post->dof.far_layer,  GL_RGBA16F, w, h, 1, GL_LINEAR, GL_LINEAR);
    texture_make(&post->dof.near_layer, GL_RGBA16F, w, h, 1, GL_LINEAR, GL_LINEAR);
    texture_make(&post->dof.half_cover, GL_R8,      w, h, levels, GL_LINEAR_MIPMAP_LINEAR, GL_LINEAR);
    texture_make(&post->dof.far_cover,  GL_R8,      w, h, 1, GL_LINEAR, GL_LINEAR);
    texture_make(&post->dof.near_cover, GL_RG16F,   w, h, 1, GL_LINEAR, GL_LINEAR);
    for (int i = 0; i < 2; ++i) {
        texture_make(&post->dof.tile[i], GL_RGBA16F, MD_DIV_UP(w, DOF_TILE), MD_DIV_UP(h, DOF_TILE), 1, GL_NEAREST, GL_NEAREST);
    }
    texture_make(&post->dof.src[0], GL_RGBA16F, w, h, 1,      GL_NEAREST, GL_NEAREST);
    texture_make(&post->dof.src[1], GL_RGBA16F, w, h, levels, GL_LINEAR_MIPMAP_LINEAR, GL_LINEAR);
    texture_make(&post->dof.src[2], GL_RGBA16F, w, h, levels, GL_LINEAR_MIPMAP_LINEAR, GL_LINEAR);

    // Near bands 1..top at the pyramid levels 1..top, padded to a multiple of the coarsest texel so that every level covers all
    // of the view. The coarsest: band L holds circles of up to 2^(L + 1.5) half res pixels (dof_near.frag)
    const float max_coc = DOF_MAX_COC * (float)height * 0.5f;
    const int   top     = MD_CLAMP((int)ceilf(log2f(MD_MAX(max_coc, 1.0f)) - 1.5f), 1, DOF_MAX_BANDS - 1);
    post->dof.band_top    = top;
    post->dof.band_width  = MD_DIV_UP(w, 1 << top) << (top - 1);
    post->dof.band_height = MD_DIV_UP(h, 1 << top) << (top - 1);
    texture_make(&post->dof.band_src, GL_RGBA16F, post->dof.band_width, post->dof.band_height, top, GL_NEAREST_MIPMAP_NEAREST, GL_LINEAR);
    texture_make(&post->dof.band_coc, GL_RG16F,   post->dof.band_width, post->dof.band_height, top, GL_NEAREST_MIPMAP_NEAREST, GL_LINEAR);
    texture_make(&post->dof.band_acc, GL_RGBA16F, post->dof.band_width, post->dof.band_height, top, GL_LINEAR_MIPMAP_NEAREST,  GL_LINEAR);
    texture_make(&post->dof.band_acc_cover, GL_RG16F, post->dof.band_width, post->dof.band_height, top, GL_LINEAR_MIPMAP_NEAREST, GL_LINEAR);
}

static void dof_layer_make(md_gl_post_t* post, int width, int height) {
    const int w = post->dof.width, h = post->dof.height, levels = MD_MIN(mip_count(w, h), 7);    // As dof_layer.frag reads
    texture_make(&post->dof.layer[0],     GL_RGBA16F, w, h, levels, GL_LINEAR_MIPMAP_LINEAR, GL_LINEAR);
    texture_make(&post->dof.layer_coc[0], GL_RGBA16F, w, h, levels, GL_LINEAR_MIPMAP_LINEAR, GL_LINEAR);
    texture_make(&post->dof.layer[1],     GL_RGBA16F, w, h, 1, GL_LINEAR, GL_LINEAR);
    texture_make(&post->dof.layer_coc[1], GL_RG16F,   w, h, 1, GL_LINEAR, GL_LINEAR);
    texture_make(&post->dof.layer[2],     GL_RGBA16F, w, h, 1, GL_LINEAR, GL_LINEAR);
    texture_make(&post->dof.layer[3],     GL_RGBA16F, width, height, 1, GL_NEAREST, GL_NEAREST);
}

// Of the images after the display transform
static GLint display_format(const md_gl_post_t* post) {
    return post->matte ? GL_RGBA16F : GL_RGB10_A2;
}

// For G-buffers of width x height, and images of out_width x out_height
static void reserve(md_gl_post_t* post, int width, int height, int out_width, int out_height) {
    if (width != post->width || height != post->height) {
        // 32 bits: 16 cannot hold the far plane (1e5 > 65504), and are as coarse as the footprint of a pixel at high resolutions
        post->depth_levels = MD_MIN(mip_count(width, height), DEPTH_MAX_MIP + 1);
        texture_make(&post->depth, GL_R32F, width, height, post->depth_levels, GL_NEAREST_MIPMAP_NEAREST, GL_LINEAR);

        // R11F_G11F_B10F is fine for linear radiance, but its mantissas of 6, 6 and 5 bits are too coarse for the values after the
        // display transform (steps of 1/128 and 1/64 near white: visible bands, and the TAA can get stuck). Those are in RGB10_A2
        for (int i = 0; i < 2; ++i) {
            texture_make(&post->hdr[i],      GL_R11F_G11F_B10F, width, height, 1, GL_LINEAR, GL_LINEAR);
            texture_make(&post->ldr[i],      display_format(post), width, height, 1, GL_LINEAR, GL_LINEAR);
        }
        texture_make(&post->coverage, GL_RG8, width, height, 1, GL_NEAREST, GL_NEAREST);
        texture_make(&post->rgbl, GL_RGBA8, width, height, 1, GL_LINEAR, GL_LINEAR);

        post->velocity_width  = MD_MAX(width  / VELOCITY_TILE, 1);
        post->velocity_height = MD_MAX(height / VELOCITY_TILE, 1);
        texture_make(&post->velocity[0], GL_RGBA16F, post->velocity_width, post->velocity_height, 1, GL_NEAREST, GL_NEAREST);
        texture_make(&post->velocity[1], GL_RG16F, post->velocity_width, post->velocity_height, 1, GL_LINEAR, GL_LINEAR);

        visibility_make(post, width, height);
        dof_make(post, width, height);
        if (post->dof.layer[0]) dof_layer_make(post, width, height);
        post->width  = width;
        post->height = height;
    }
    if (out_width != post->out_width || out_height != post->out_height) {
        for (int i = 0; i < 2; ++i) {
            texture_make(&post->out[i], display_format(post), out_width, out_height, 1, GL_LINEAR, GL_LINEAR);
        }
        post->out_width  = out_width;
        post->out_height = out_height;
    }
}

md_gl_post_t* md_gl_post_create(void) {
    md_gl_post_t* post = md_alloc(md_get_heap_allocator(), sizeof(md_gl_post_t));
    md_memset(post, 0, sizeof(md_gl_post_t));
    if (!programs_create(post)) {
        md_gl_post_destroy(post);
        return NULL;
    }
    glGenVertexArrays(1, &post->vao);
    glGenFramebuffers(1, &post->fbo);
    return post;
}

static void history_free(md_gl_post_history_t* history) {
    glDeleteTextures(2, history->visibility.tex);
    glDeleteTextures(2, history->taa.tex);
}

md_gl_post_history_t* md_gl_post_history_create(void) {
    md_gl_post_history_t* history = md_alloc(md_get_heap_allocator(), sizeof(md_gl_post_history_t));
    md_memset(history, 0, sizeof(md_gl_post_history_t));
    return history;
}

void md_gl_post_history_destroy(md_gl_post_history_t* history) {
    if (!history) return;
    history_free(history);
    md_free(md_get_heap_allocator(), history, sizeof(md_gl_post_history_t));
}

void md_gl_post_destroy(md_gl_post_t* post) {
    if (!post) return;
    for (int i = 0; i < PROGRAM_COUNT; ++i) {
        glDeleteProgram(post->program[i]);
    }
    // Names of 0, of what was never made, are ignored
    const GLuint textures[] = {
        post->depth, post->hdr[0], post->hdr[1], post->ldr[0], post->ldr[1], post->out[0], post->out[1], post->coverage,
        post->rgbl, post->velocity[0], post->velocity[1],
        post->visibility.half[0], post->visibility.half[1], post->visibility.full,
        post->dof.half_color, post->dof.far_layer, post->dof.near_layer, post->dof.half_cover, post->dof.far_cover, post->dof.near_cover, post->dof.band_acc_cover, post->dof.tile[0], post->dof.tile[1],
        post->dof.src[0], post->dof.src[1], post->dof.src[2],
        post->dof.band_src, post->dof.band_coc, post->dof.band_acc,
        post->dof.layer[0], post->dof.layer[1], post->dof.layer[2], post->dof.layer[3], post->dof.layer_coc[0], post->dof.layer_coc[1],
    };
    glDeleteTextures((GLsizei)MD_COUNTOF(textures), textures);
    glDeleteFramebuffers(1, &post->fbo);
    glDeleteVertexArrays(1, &post->vao);
    md_free(md_get_heap_allocator(), post, sizeof(md_gl_post_t));
}

// ### VIEW ###

static inline bool is_perspective(const md_float4x4_t* proj) {
    return proj->elem[2][3] != 0.0f;
}

// A position in view space is ((uv * xy + zw) * z, z) (perspective) or (uv * xy + zw, z) (orthographic), z the linear depth.
// The offsets of x and y have the same sign. The original flips that of y, which only shows where the frustum is off center:
// with the jitter it misplaced every position by twice that of y.
static md_float4_t proj_info_make(const md_float4x4_t* proj) {
    const float sx = 1.0f / proj->elem[0][0];
    const float sy = 1.0f / proj->elem[1][1];
    if (is_perspective(proj)) {
        return (md_float4_t){2.0f * sx, 2.0f * sy, -(1.0f - proj->elem[2][0]) * sx, -(1.0f - proj->elem[2][1]) * sy};
    }
    return (md_float4_t){2.0f * sx, 2.0f * sy, -(1.0f + proj->elem[3][0]) * sx, -(1.0f + proj->elem[3][1]) * sy};
}

// The jitter of a projection in pixels
static md_float2_t jitter_make(const md_float4x4_t* proj, int width, int height) {
    const md_float2_t uv = md_gl_jitter_uv(proj);
    return (md_float2_t){uv.x * (float)width, uv.y * (float)height};
}

static md_float4x4_t matrix_load(const float* m) {
    md_float4x4_t r;
    md_memcpy(&r, m, sizeof(r));
    return r;
}

// Instead of the distance to a far plane at infinity: its square is still a number
#define Z_INFINITE 1.0e18f

static view_t view_make(const md_gl_post_input_t* in, int out_width, int out_height) {
    const md_gl_camera_t* c = &in->camera;
    const int width  = in->gbuffer->width;
    const int height = in->gbuffer->height;
    view_t v = {
        .width = width, .height = height, .out_width = out_width, .out_height = out_height,
        .view = matrix_load(c->view), .proj = matrix_load(c->proj),
        .prev_view = matrix_load(c->prev_view ? c->prev_view : c->view),
        .prev_proj = matrix_load(c->prev_proj ? c->prev_proj : c->proj),
    };
    v.perspective    = is_perspective(&v.proj);
    // As the depths were made: of a far plane far away there is little left in the projection, but what is lost of it is lost there
    // too
    const md_float4x4_t view_to_clip = md_gl_reverse_depth(&v.proj);
    v.depth_row      = (md_float2_t){view_to_clip.elem[2][2], view_to_clip.elem[3][2]};
    v.z_far          = MD_MIN(v.depth_row.y / v.depth_row.x, Z_INFINITE);      // Where the depth is 0
    v.jitter         = jitter_make(&v.proj, width, height);
    v.prev_jitter    = jitter_make(&v.prev_proj, width, height);
    v.proj_info      = proj_info_make(&v.proj);
    v.prev_proj_info = proj_info_make(&v.prev_proj);
    v.pixel_scale    = v.proj_info.y / (float)height;
    return v;
}

// ### HISTORY ###

// Written in the frame before of this very view, of its size and made of the same: another shows at once instead of blending into it
static bool history_usable(const history_t* h, const view_t* v, int width, int height, int source) {
    return h->valid && h->source == source && h->width == width && h->height == height &&
        memcmp(&h->view, &v->prev_view, sizeof(md_float4x4_t)) == 0 &&
        memcmp(&h->proj, &v->prev_proj, sizeof(md_float4x4_t)) == 0;
}

// The other one is what was just written
static void history_swap(history_t* h, const view_t* v, int width, int height, int source) {
    h->curr   ^= 1;
    h->valid   = true;
    h->width   = width;
    h->height  = height;
    h->source  = source;
    h->view    = v->view;
    h->proj    = v->proj;
}

// ### SHADING ###

// The view is rigid: the inverse of its rotation is the transpose
static md_float3_t direction_to_world(const float view[16], md_float3_t d) {
    return (md_float3_t){
        view[0] * d.x + view[1] * d.y + view[2]  * d.z,
        view[4] * d.x + view[5] * d.y + view[6]  * d.z,
        view[8] * d.x + view[9] * d.y + view[10] * d.z,
    };
}

// Normalized, or 0 of one which was not given
static md_float3_t direction_to_view(const view_t* v, md_float3_t d) {
    return md_float3_dot(d, d) > 0.0f ? md_float3_normalize(md_float4x4_mul_float3(v->view, d, 0.0f)) : d;
}

md_lighting_t md_gl_lighting(md_directional_light_t* key_light, const float view[16]) {
    MD_ASSERT(key_light && view);
    // The key light from the upper right, 55 degrees off the view axis, which models the shapes, and light from all
    // around, nearly uniform: a sky a little brighter than the ground, which keeps a hint of up and down. The side away from the
    // key light keeps about 0.37 of the lit side. A white surface facing the viewer:
    //   key: 0.87 * cos(55 deg) = 0.50, environment: (0.59 + 0.49) / 2 = 0.54
    // which, less what the specular reflection takes off the diffuse (Fresnel, about 3.5%), is a diffuse reflection of 1:
    // reference white. The specular reflection adds about 0.02 (the neutral curve takes off 0.04). Facing the key light it is
    // about 1.4.
    *key_light = (md_directional_light_t){
        .direction  = direction_to_world(view, (md_float3_t){1.0f, 1.0f, 1.0f}),
        .irradiance = md_float3_set1(0.87f * (float)MD_PI),
    };
    return (md_lighting_t){
        .directional_lights     = key_light,
        .num_directional_lights = 1,
        .environment = {
            .up              = direction_to_world(view, (md_float3_t){0.0f, 1.0f, 0.0f}),
            .sky_radiance    = md_float3_set1(0.59f),
            .ground_radiance = md_float3_set1(0.49f),
        },
    };
}

// The G-buffer lit: the visibilities are applied to the light they are of, that of the surroundings and that of the key light.
// What was traced takes the place of either by its share (md_gl_post_input_t)
static void compose(md_gl_post_t* post, const view_t* v, const md_gl_post_input_t* in, const md_gl_shading_t* s, GLuint visibility, GLuint dst) {
    const md_gl_gbuffer_t* g = in->gbuffer;
    md_gl_section_push("Compose");
    const md_environment_light_t* env = &s->lighting.environment;
    const md_float3_t up     = direction_to_view(v, env->up);
    const md_float3_t sky    = env->sky_radiance;
    const md_float3_t ground = env->ground_radiance;

    md_float3_t light_dir[MD_GL_MAX_LIGHTS] = {0};
    md_float3_t light_irradiance[MD_GL_MAX_LIGHTS] = {0};
    const int light_count = (int)MD_MIN(s->lighting.num_directional_lights, MD_GL_MAX_LIGHTS);
    for (int i = 0; i < light_count; ++i) {
        const md_directional_light_t* light = &s->lighting.directional_lights[i];
        light_dir[i]        = direction_to_view(v, light->direction);
        light_irradiance[i] = light->irradiance;
    }

    target_set(post, v->width, v->height, 0, TEXTURES(dst));
    const GLuint p = program_use(post, PROGRAM_COMPOSE + v->perspective, TEXTURES(post->depth, g->color, g->normal, visibility, in->traced.light ? in->traced.light : visibility, in->traced.visibility ? in->traced.visibility : visibility));
    set_float(p, "u_traced_light",      in->traced.light      ? 1.0f : 0.0f);
    set_float(p, "u_traced_visibility", in->traced.visibility ? 1.0f : 0.0f);
    set_vec4 (p, "u_proj_info",       &v->proj_info, 1);
    set_vec2 (p, "u_inv_viewport",    1.0f / (float)v->width, 1.0f / (float)v->height);
    set_float(p, "u_linear_colors",   s->colors == MD_GL_COLORS_LINEAR ? 1.0f : 0.0f);
    set_int  (p, "u_light_count",     light_count);
    set_vec3 (p, "u_light_dir",       light_dir, MD_GL_MAX_LIGHTS);
    set_vec3 (p, "u_dir_radiance",    light_irradiance, MD_GL_MAX_LIGHTS);
    set_vec3 (p, "u_up",              &up, 1);
    set_vec3 (p, "u_sky_radiance",    &sky, 1);
    set_vec3 (p, "u_ground_radiance", &ground, 1);
    set_float(p, "u_roughness",       MATERIAL_ROUGHNESS);
    set_float(p, "u_F0",              MATERIAL_F0);
    set_float(p, "u_basic",           s->mode == MD_GL_SHADING_BASIC ? 1.0f : 0.0f);
    set_float(p, "u_unlit",           s->mode == MD_GL_SHADING_NONE ? 1.0f : 0.0f);
    set_float(p, "u_basic_light",     MD_MAX(s->basic.light, 0.0f));
    set_float(p, "u_basic_ambient",   MD_CLAMP(s->basic.ambient, 0.0f, 1.0f));
    set_float(p, "u_basic_specular",  MD_MAX(s->basic.specular, 0.0f));
    draw();
    md_gl_section_pop();
}

// ### DEPTH AND VELOCITY ###

static void linearize_depth(md_gl_post_t* post, const view_t* v, GLuint depth, bool mips) {
    md_gl_section_push("Linearize Depth");
    target_set(post, v->width, v->height, 0, TEXTURES(post->depth));
    const GLuint p = program_use(post, PROGRAM_DEPTH_LINEAR + v->perspective, TEXTURES(depth));
    set_vec2(p, "u_depth_row", v->depth_row.x, v->depth_row.y);
    set_float(p, "u_z_far", v->z_far);
    draw();
    md_gl_section_pop();

    if (!mips) return;
    md_gl_section_push("Linear Depth Mipmaps");
    for (int level = 1; level < post->depth_levels; ++level) {
        // The texels which any pixel of the view is in, if they are there: a level is rounded down
        const int w = MD_MIN(MD_DIV_UP(v->width,  1 << level), MD_MAX(post->width  >> level, 1));
        const int h = MD_MIN(MD_DIV_UP(v->height, 1 << level), MD_MAX(post->height >> level, 1));
        target_set(post, w, h, level, TEXTURES(post->depth));
        const GLuint q = program_use(post, PROGRAM_DEPTH_MIP, TEXTURES(post->depth));
        texture_set_levels(level - 1, level - 1);
        set_int(q, "u_src_lod", 0);
        draw();
    }
    texture_set_levels(0, post->depth_levels - 1);
    md_gl_section_pop();
}

// The largest velocity about each tile, which is what the pixels it moves over are blurred by
static void velocity_max(md_gl_post_t* post, GLuint velocity) {
    md_gl_section_push("Velocity Max");
    target_set(post, post->velocity_width, post->velocity_height, 0, TEXTURES(post->velocity[0]));
    program_use(post, PROGRAM_VELOCITY_TILE_MAX, TEXTURES(velocity, post->depth));
    draw();
    target_set(post, post->velocity_width, post->velocity_height, 0, TEXTURES(post->velocity[1]));
    program_use(post, PROGRAM_VELOCITY_NEIGHBOR_MAX, TEXTURES(post->velocity[0]));
    draw();
    md_gl_section_pop();
}

// ### OCCLUSION ###
//
// How much there is to see of the surroundings (the ambient occlusion) and of the key light (the shadow): the two channels of a
// texture. Each has an estimator, which writes its own at half resolution. What follows only goes by the geometry, and does both.
// All of it takes only what is on the same surface, by depth and by normal:
//   - temporal: accumulated in a history, reprojected by the velocities, of estimates whose pattern changes with the frame;
//   - a separable bilateral blur, less of it the more frames are accumulated;
//   - a joint bilateral upsample to full resolution.

// Of the pass that program does, with the uniforms all of them have
static GLuint occlusion_program_use(const md_gl_post_t* post, const view_t* v, int program, const GLuint tex[], uint32_t count) {
    const GLuint p = program_use(post, program + v->perspective, tex, count);
    set_vec4 (p, "u_proj_info", &v->proj_info, 1);
    set_vec2 (p, "u_full_res",  (float)v->width, (float)v->height);
    set_float(p, "u_px_scale",  v->pixel_scale);
    set_float(p, "u_z_max",     0.99f * v->z_far);      // What is behind it is the background, which is at z_far
    return p;
}

// Writes to one channel of the target
static GLuint estimator_use(const md_gl_post_t* post, const view_t* v, int program, int channel, GLuint normal, float r_min, float reach, int height, int frame) {
    glColorMask(channel == 0, channel == 1, false, false);
    const GLuint p = occlusion_program_use(post, v, program, TEXTURES(post->depth, normal));
    set_float(p, "u_r_min", r_min);
    set_float(p, "u_r_max", MD_MAX(reach * (float)(height > 0 ? height : v->height), 2.0f * r_min));
    set_int  (p, "u_frame", frame);
    return p;
}

static inline bool use_ao(const md_gl_post_settings_t* s) { return s->ao.mode != MD_GL_AO_NONE; }

// Of a key light which gives any
static bool use_shadow(const md_gl_post_settings_t* s) {
    if (!(s->flags & MD_GL_POST_FLAG_SHADOWS) || s->shading.lighting.num_directional_lights == 0) return false;
    if (s->shading.mode == MD_GL_SHADING_BASIC) return s->shading.basic.light > 0.0f;
    const md_float3_t irradiance = s->shading.lighting.directional_lights[0].irradiance;
    return irradiance.x > 0.0f || irradiance.y > 0.0f || irradiance.z > 0.0f;
}

// The visibilities over the view, 1 of what is off
static GLuint occlusion(md_gl_post_t* post, const view_t* v, const md_gl_post_input_t* in, const md_gl_post_settings_t* settings) {
    static const float visible[4] = {1, 1, 1, 1};
    const bool ao         = use_ao(settings);
    const bool shadow     = use_shadow(settings);
    const int  ao_program = settings->ao.mode == MD_GL_AO_QUALITY ? PROGRAM_AO_QUALITY : PROGRAM_AO;
    const md_gl_gbuffer_t* g = in->gbuffer;
    md_gl_post_history_t* history = in->history;
    const GLuint full = post->visibility.full;
    if (!ao && !shadow) {
        target_set(post, v->width, v->height, 0, TEXTURES(full));
        glClearBufferfv(GL_COLOR, 0, visible);
        return full;
    }

    const int half_w = MD_MAX(v->width / 2, 1);
    const int half_h = MD_MAX(v->height / 2, 1);
    const int frame  = history ? (int)(history->frame++ % SAMPLE_PATTERNS) : 0;
    GLuint curr = post->visibility.half[0];

    md_gl_section_push("Occlusion");
    region_use(v, 1, 0, 0);
    target_set(post, half_w, half_h, 0, TEXTURES(curr));
    if (!ao || !shadow) {
        glClearBufferfv(GL_COLOR, 0, visible);
    }
    if (ao) {
        md_gl_section_push("AO");
        const GLuint p = estimator_use(post, v, ao_program, 0, g->normal, AO_R_MIN, AO_REACH, in->view_height, frame);
        set_float(p, "u_intensity", MD_MAX(settings->ao.intensity, 0.0f));
        draw();
        md_gl_section_pop();
    }
    if (shadow) {
        md_gl_section_push("Shadow");
        const GLuint p = estimator_use(post, v, PROGRAM_SHADOW, 1, g->normal, SHADOW_R_MIN, SHADOW_REACH, in->view_height, frame);
        const md_directional_light_t* light = &settings->shading.lighting.directional_lights[0];
        md_float3_t light_dir = direction_to_view(v, light->direction);
        light_dir.z = -light_dir.z;     // The view space of the passes has z into the screen
        set_vec3 (p, "u_light_dir",    &light_dir, 1);
        set_float(p, "u_light_radius", MD_MAX((float)MD_DEG_TO_RAD(light->radius), 1.0e-3f));
        draw();
        md_gl_section_pop();
    }
    glColorMask(true, true, true, true);

    if (history) {
        md_gl_section_push("Temporal");
        // From the view space of this frame to that of the last. That of the passes has z into the screen, that of OpenGL
        // mirrored: S * M * S with S = diag(1, 1, -1, 1).
        md_float4x4_t curr_to_prev = md_float4x4_mul(v->prev_view, md_float4x4_inverse(v->view));
        for (int c = 0; c < 4; ++c) {
            for (int r = 0; r < 4; ++r) {
                if ((c == 2) != (r == 2)) curr_to_prev.elem[c][r] = -curr_to_prev.elem[c][r];
            }
        }
        history_t* h = &history->visibility;
        if (half_w > history->visibility_width || half_h > history->visibility_height) {
            history->visibility_width  = MD_MAX(half_w, history->visibility_width);
            history->visibility_height = MD_MAX(half_h, history->visibility_height);
            for (int i = 0; i < 2; ++i) {
                texture_make(&h->tex[i], GL_RG32UI, history->visibility_width, history->visibility_height, 1, GL_NEAREST, GL_NEAREST);
            }
            h->valid = false;
        }
        const int source = (ao ? ao_program : 0) + (shadow ? PROGRAM_COUNT : 0) + v->perspective;
        const GLuint dst = other(post->visibility.half, curr);
        target_set(post, half_w, half_h, 0, TEXTURES(h->tex[h->curr ^ 1], dst));
        if (glIsEnabled(GL_SCISSOR_TEST)) {
            // The region of the next frame can be another one: there is to be nothing outside of this one
            static const GLuint background[4] = {0};
            glDisable(GL_SCISSOR_TEST);
            glClearBufferuiv(GL_COLOR, 0, background);
            glEnable(GL_SCISSOR_TEST);
        }
        const GLuint p = occlusion_program_use(post, v, PROGRAM_VISIBILITY_TEMPORAL, TEXTURES(curr, post->depth, g->normal, h->tex[h->curr], g->velocity));
        set_vec4 (p, "u_proj_info_prev", &v->prev_proj_info, 1);
        set_mat4 (p, "u_curr_to_prev",   &curr_to_prev);
        set_vec2 (p, "u_jitter_delta",   v->jitter.x - v->prev_jitter.x, v->jitter.y - v->prev_jitter.y);
        set_int  (p, "u_history_valid",  history_usable(h, v, v->width, v->height, source));
        const md_float3_t light = shadow ? settings->shading.lighting.directional_lights[0].direction : history->light;
        set_float(p, "u_light_turn",     md_float3_length(md_float3_sub(light, history->light)));
        history->light = light;
        draw();
        history_swap(h, v, v->width, v->height, source);
        curr = dst;
        md_gl_section_pop();
    }

    md_gl_section_push("Blur");
    for (int axis = 0; axis < 2; ++axis) {
        const GLuint dst = other(post->visibility.half, curr);
        target_set(post, half_w, half_h, 0, TEXTURES(dst));
        const GLuint accumulated = history ? history->visibility.tex[history->visibility.curr] : 0;
        const GLuint p = occlusion_program_use(post, v, PROGRAM_VISIBILITY_BLUR, TEXTURES(curr, post->depth, g->normal, accumulated));
        set_int(p, "u_temporal", history != NULL);
        glUniform2i(glGetUniformLocation(p, "u_dir"), axis == 0, axis == 1);
        draw();
        curr = dst;
    }
    md_gl_section_pop();

    md_gl_section_push("Upsample");
    region_use(v, 0, 0, 0);
    target_set(post, v->width, v->height, 0, TEXTURES(full));
    occlusion_program_use(post, v, PROGRAM_VISIBILITY_UPSAMPLE, TEXTURES(curr, post->depth, g->normal));
    draw();
    md_gl_section_pop();
    md_gl_section_pop();
    return full;
}

// ### DEPTH OF FIELD ###
//
// At half resolution: a prepass (color, circle of confusion, the sources of the gathers), tiles, the far gather, the near bands,
// and a composite at full resolution. The circle of confusion is
// aperture * (1 - focus / z), the aperture a fraction of the height of the view: the blur depends on neither the scale of the
// scene nor the resolution. There is no noise in it for TAA to average.
// The coverage of the geometry (albedo: the colors of the G-buffer), which puts it over the background, is blurred as its colors are.

// radiance: what goes over the scene, and how far away that is (radiance_depth), blurred into dof.layer[3]. 0 for none

static void depth_of_field(md_gl_post_t* post, const view_t* v, float focus, float aperture, GLuint src, GLuint albedo, GLuint radiance, GLuint radiance_depth, GLuint dst, GLuint dst_coverage) {
    const int   half_w  = MD_MAX(v->width / 2, 1);
    const int   half_h  = MD_MAX(v->height / 2, 1);
    const float max_coc = DOF_MAX_COC * (float)v->height;
    aperture = MD_MAX(aperture, 0.0f) * (float)v->height;       // In pixels
    focus    = MD_MAX(focus, 1.0e-3f);
    GLuint p;

    md_gl_section_push("DOF");

    md_gl_section_push("Prepass");
    // The mips also average what is outside of the view, where the textures are larger: nothing that spreads
    const GLfloat zero[4] = {0, 0, 0, 0};
    target_set(post, half_w, half_h, 0, TEXTURES(post->dof.half_color, post->dof.src[0], post->dof.src[1], post->dof.src[2], post->dof.half_cover));
    const GLfloat nearest[4] = {0, 0, 0, -max_coc};
    glClearBufferfv(GL_COLOR, 0, nearest);
    for (int i = 1; i < 5; ++i) {
        glClearBufferfv(GL_COLOR, i, zero);
    }
    p = program_use(post, PROGRAM_DOF_PREPASS, TEXTURES(src, post->depth, albedo));
    set_float(p, "u_focus",       focus);
    set_float(p, "u_aperture_px", aperture * 0.5f);
    set_float(p, "u_max_coc_px",  max_coc * 0.5f);
    draw();
    md_gl_section_pop();
    md_gl_section_push("Mips");
    glActiveTexture(GL_TEXTURE0);
    const GLuint mipmapped[4] = {post->dof.half_color, post->dof.half_cover, post->dof.src[1], post->dof.src[2]};
    for (int i = 0; i < 4; ++i) {
        glBindTexture(GL_TEXTURE_2D, mipmapped[i]);
        glGenerateMipmap(GL_TEXTURE_2D);
    }

    md_gl_section_pop();
    md_gl_section_push("Tiles");
    // The largest and smallest circles of each tile, then of the tiles about it: as far as the foreground can spread
    for (int pass = 0; pass < 2; ++pass) {
        target_set(post, MD_DIV_UP(half_w, DOF_TILE), MD_DIV_UP(half_h, DOF_TILE), 0, TEXTURES(post->dof.tile[pass]));
        p = program_use(post, PROGRAM_DOF_TILE, TEXTURES(pass == 0 ? post->dof.half_color : post->dof.tile[0], post->dof.src[0], post->dof.src[2]));
        set_int(p, "u_reach_tiles", (int)ceilf(max_coc * 0.5f / (float)DOF_TILE));
        set_int(p, "u_dilate",      pass);
        draw();
    }

    md_gl_section_pop();
    md_gl_section_push("Far");
    // The far field, and what is behind the foreground
    target_set(post, half_w, half_h, 0, TEXTURES(post->dof.far_layer, post->dof.far_cover));
    program_use(post, PROGRAM_DOF_GATHER, TEXTURES(post->dof.half_color, post->dof.tile[1], post->dof.src[1], post->dof.src[2], post->dof.half_cover));
    draw();

    md_gl_section_pop();
    md_gl_section_push("Near");
    // The near field in bands of the circle of confusion, band L gathered at level L of a pyramid (dof_near.frag), which is
    // level L - 1 of the band textures
    const int top = post->dof.band_top;
    for (int level = 1; level <= top; ++level) {
        target_set(post, post->dof.band_width >> (level - 1), post->dof.band_height >> (level - 1), level - 1, TEXTURES(post->dof.band_src, post->dof.band_coc));
        p = program_use(post, PROGRAM_DOF_NEAR_DOWN, TEXTURES(post->dof.src[0], post->dof.src[2]));
        set_int(p, "u_top",   top);
        set_int(p, "u_level", level);
        draw();
    }
    // Each band is gathered and what is in the levels above added, the coarsest first. The last is the near layer
    for (int level = top; level >= 0; --level) {
        if (level > 0) {
            target_set(post, post->dof.band_width >> (level - 1), post->dof.band_height >> (level - 1), level - 1, TEXTURES(post->dof.band_acc, post->dof.band_acc_cover));
            p = program_use(post, PROGRAM_DOF_NEAR, TEXTURES(post->dof.band_src, post->dof.band_coc, post->dof.band_acc, post->dof.band_acc_cover, post->dof.tile[1]));
        } else {
            target_set(post, half_w, half_h, 0, TEXTURES(post->dof.near_layer, post->dof.near_cover));
            p = program_use(post, PROGRAM_DOF_NEAR, TEXTURES(post->dof.src[0], post->dof.src[2], post->dof.band_acc, post->dof.band_acc_cover, post->dof.tile[1]));
        }
        // The level above, or for the coarsest one which is not drawn into: it is not read
        for (int i = 0; i < 2; ++i) {
            glActiveTexture(GL_TEXTURE2 + i);
            texture_set_levels(level < top ? level : 0, level < top ? level : 0);
        }
        set_int(p, "u_top",     top);
        set_int(p, "u_level",   level);
        set_int(p, "u_src_lod", MD_MAX(level - 1, 0));
        set_int(p, "u_has_up",  level < top);
        draw();
    }
    for (int i = 0; i < 2; ++i) {
        glActiveTexture(GL_TEXTURE2 + i);
        texture_set_levels(0, top - 1);
    }

    md_gl_section_pop();
    if (radiance) {
        md_gl_section_push("Layer");
        if (!post->dof.layer[0]) dof_layer_make(post, post->width, post->height);
        target_set(post, half_w, half_h, 0, TEXTURES(post->dof.layer[0], post->dof.layer_coc[0]));
        glClearBufferfv(GL_COLOR, 0, zero);
        glClearBufferfv(GL_COLOR, 1, zero);
        p = program_use(post, PROGRAM_DOF_LAYER_DOWN, TEXTURES(radiance, radiance_depth));
        set_float(p, "u_focus",       focus);
        set_float(p, "u_aperture_px", aperture * 0.5f);
        set_float(p, "u_max_coc_px",  max_coc * 0.5f);
        draw();
        glActiveTexture(GL_TEXTURE0);
        glBindTexture(GL_TEXTURE_2D, post->dof.layer[0]);
        glGenerateMipmap(GL_TEXTURE_2D);
        glBindTexture(GL_TEXTURE_2D, post->dof.layer_coc[0]);
        glGenerateMipmap(GL_TEXTURE_2D);
        target_set(post, half_w, half_h, 0, TEXTURES(post->dof.layer[1], post->dof.layer[2], post->dof.layer_coc[1]));
        program_use(post, PROGRAM_DOF_LAYER, TEXTURES(post->dof.layer[0], post->dof.layer_coc[0], post->dof.half_color, post->dof.half_cover));
        draw();
        md_gl_section_pop();
    }

    md_gl_section_push("Composite");
    // The last target and the last four textures only where there is a layer
    const GLuint targets[] = {dst, dst_coverage, post->dof.layer[3]};
    target_set(post, v->width, v->height, 0, targets, radiance ? 3 : 2);
    const GLuint textures[] = {src, post->depth, post->dof.far_layer, post->dof.near_layer, albedo, post->dof.far_cover, post->dof.near_cover, radiance, post->dof.layer[1], post->dof.layer[2], post->dof.layer_coc[1]};
    p = program_use(post, PROGRAM_DOF_COMPOSITE, textures, (uint32_t)MD_COUNTOF(textures));
    set_int  (p, "u_use_layer",   radiance != 0);
    set_float(p, "u_focus",       focus);
    set_float(p, "u_aperture_px", aperture);
    set_float(p, "u_max_coc_px",  max_coc);
    draw();

    md_gl_section_pop();
    md_gl_section_pop();
}

// ### DISPLAY TRANSFORM ###

static inline float srgb_decode(float x) {
    x = MD_CLAMP(x, 0.0f, 1.0f);
    return x <= 0.04045f ? x / 12.92f : powf((x + 0.055f) / 1.055f, 2.4f);
}

// With what goes over the scene (radiance) and over the image as it is shown (overlay), or 0: in passes of their own either would
// take as long as this one. coverage: 0 where the geometry is as sharp as its colors
static void display_transform(md_gl_post_t* post, const view_t* v, const md_gl_post_settings_t* settings, GLuint src, GLuint coverage, GLuint color, GLuint radiance, GLuint overlay, GLuint dst) {
    // Only physical shading is tone mapped, the others show the colors as they are: there is only the encoding
    static const int curves[MD_GL_CURVE_COUNT] = {
        [MD_GL_CURVE_NEUTRAL] = 1, [MD_GL_CURVE_ACES] = 2, [MD_GL_CURVE_FILMIC] = 3,    // display.frag
    };
    const md_gl_tonemap_t* t = &settings->tonemap;
    const bool  on       = t->curve != MD_GL_CURVE_NONE && settings->shading.mode == MD_GL_SHADING_PHYSICAL;
    const int   curve    = on && (uint32_t)t->curve < MD_GL_CURVE_COUNT ? curves[t->curve] : 0;
    const float exposure = on ? MD_MAX(t->exposure, 1.0e-6f) : 1.0f;
    const float gamma    = on ? MD_CLAMP(t->gamma, 0.1f, 10.0f) : 2.2f;

    // What the encoding, with its gamma, shows as the background
    md_float3_t background;
    for (int i = 0; i < 3; ++i) {
        background.elem[i] = srgb_decode(powf(MD_CLAMP(settings->background.elem[i], 0.0f, 1.0f), gamma / 2.2f));
    }

    md_gl_section_push("Display Transform");
    target_set(post, v->width, v->height, 0, TEXTURES(dst));
    const GLuint p = program_use(post, PROGRAM_DISPLAY, TEXTURES(src, coverage ? coverage : color, radiance ? radiance : color, overlay ? overlay : color));
    set_int  (p, "u_covers_color", coverage == 0);
    set_int  (p, "u_use_iso",    radiance != 0);
    set_int  (p, "u_use_overlay", overlay != 0);
    set_vec3 (p, "u_background", &background, 1);
    set_int  (p, "u_matte",      (settings->flags & MD_GL_POST_FLAG_MATTE) != 0);
    set_int  (p, "u_linear",     settings->output == MD_GL_OUTPUT_LINEAR);
    set_int  (p, "u_curve",      curve);
    set_float(p, "u_exposure",   exposure);
    set_float(p, "u_gamma",      gamma);
    draw();
    md_gl_section_pop();
}

// ### ANTI-ALIASING ###

static void fxaa(md_gl_post_t* post, const view_t* v, GLuint src, GLuint dst) {
    md_gl_section_push("FXAA");
    target_set(post, v->width, v->height, 0, TEXTURES(post->rgbl));
    program_use(post, PROGRAM_LUMA, TEXTURES(src));
    draw();
    target_set(post, v->width, v->height, 0, TEXTURES(dst));
    const GLuint p = program_use(post, PROGRAM_FXAA, TEXTURES(post->rgbl));
    set_vec2(p, "u_tc_scl",  (float)v->width / (float)post->width, (float)v->height / (float)post->height);
    set_vec2(p, "u_rcp_res", 1.0f / (float)post->width, 1.0f / (float)post->height);
    draw();
    md_gl_section_pop();
}

// Into the history, and with the motion blur, which is only shown, into dst: both of the size of the image shown
static void taa(md_gl_post_t* post, md_gl_post_history_t* history, const view_t* v, const md_gl_taa_t* settings, GLuint velocity, GLuint src, GLuint dst) {
    // Sampled over all of it, so it has the very size
    if (history->taa_width != v->out_width || history->taa_height != v->out_height || history->taa_matte != post->matte) {
        for (int i = 0; i < 2; ++i) {
            texture_make(&history->taa.tex[i], display_format(post), v->out_width, v->out_height, 1, GL_LINEAR, GL_LINEAR);
        }
        history->taa_width  = v->out_width;
        history->taa_height = v->out_height;
        history->taa_matte  = post->matte;
        history->taa.valid  = false;
    }

    const bool  upscale = v->width != v->out_width || v->height != v->out_height;
    const bool  blur    = settings->motion_blur != 0.0f;
    const bool  usable  = history_usable(&history->taa, v, v->out_width, v->out_height, PROGRAM_TAA);
    const float w = (float)post->width;
    const float h = (float)post->height;
    const md_float4_t texel_size     = {1.0f / w, 1.0f / h, w, h};
    const md_float4_t out_texel_size = {1.0f / (float)v->out_width, 1.0f / (float)v->out_height, (float)v->out_width, (float)v->out_height};
    const md_float4_t jitter_uv      = {v->jitter.x / w, v->jitter.y / h, v->prev_jitter.x / w, v->prev_jitter.y / h};

    md_gl_section_push("TAA");
    target_set(post, v->out_width, v->out_height, 0, TEXTURES(history->taa.tex[history->taa.curr ^ 1], dst));
    const GLuint p = program_use(post, PROGRAM_TAA + (upscale ? 1 : 0) + (blur ? 2 : 0), TEXTURES(post->depth, src, history->taa.tex[history->taa.curr], velocity, post->velocity[1]));
    set_vec4 (p, "u_texel_size",     &texel_size, 1);
    set_vec2 (p, "u_in_size",        (float)v->width, (float)v->height);
    set_vec4 (p, "u_out_texel_size", &out_texel_size, 1);
    set_vec4 (p, "u_jitter_uv",      &jitter_uv, 1);
    set_float(p, "u_time",           post->time);
    set_float(p, "u_feedback_min",   usable ? settings->feedback_min : 0.0f);
    set_float(p, "u_feedback_max",   usable ? settings->feedback_max : 0.0f);
    set_float(p, "u_motion_scale",   settings->motion_blur);
    set_vec2 (p, "u_pixel_size",     2.0f / (v->proj.elem[1][1] * (float)v->height), v->perspective ? 1.0f : 0.0f);
    draw();
    history_swap(&history->taa, v, v->out_width, v->out_height, PROGRAM_TAA);
    md_gl_section_pop();
}

// ### PROCESS ###

// What the passes change of the state of the caller's
typedef struct {
    GLint     fbo;
    GLint     viewport[4];
    GLboolean depth_test, blend, scissor_test;
    GLint scissor[4];
} gl_state_t;

static gl_state_t state_begin(const md_gl_post_t* post) {
    gl_state_t s = {
        .depth_test   = glIsEnabled(GL_DEPTH_TEST),
        .blend        = glIsEnabled(GL_BLEND),
        .scissor_test = glIsEnabled(GL_SCISSOR_TEST),
    };
    glGetIntegerv(GL_SCISSOR_BOX, s.scissor);
    glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &s.fbo);
    glGetIntegerv(GL_VIEWPORT, s.viewport);
    glDisable(GL_DEPTH_TEST);
    glDisable(GL_BLEND);
    glDisable(GL_SCISSOR_TEST);
    glBindVertexArray(post->vao);
    return s;
}

static void state_bind_target(const gl_state_t* s) {
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, (GLuint)s->fbo);
    glViewport(s->viewport[0], s->viewport[1], s->viewport[2], s->viewport[3]);
}

static void state_end(const gl_state_t* s) {
    if (s->depth_test)   glEnable(GL_DEPTH_TEST);
    if (s->blend)        glEnable(GL_BLEND);
    if (s->scissor_test) glEnable(GL_SCISSOR_TEST); else glDisable(GL_SCISSOR_TEST);
    glScissor(s->scissor[0], s->scissor[1], s->scissor[2], s->scissor[3]);
    glBindVertexArray(0);
    glUseProgram(0);
    glActiveTexture(GL_TEXTURE0);
}

static void time_advance(md_gl_post_t* post) {
    post->time += 0.01f;
    if (post->time > 100.0f) post->time -= 100.0f;
}

// Dithered into the target of the caller, with the marks. time: the grain is another one at each
static void present(md_gl_post_t* post, float time, const gl_state_t* s, GLuint image, const md_gl_marks_t* marks, const md_gl_marks_style_t* style, const md_float3_t* matte_background) {
    const bool marked = marks && marks->mask;
    md_gl_section_push("Present");
    state_bind_target(s);
    const GLuint p = marked ?
        program_use(post, PROGRAM_PRESENT_MARKS, TEXTURES(image, marks->mask, marks->group)) :
        program_use(post, PROGRAM_PRESENT,       TEXTURES(image));
    set_float(p, "u_time",   time);
    set_int  (p, "u_matte",  matte_background != NULL);
    if (matte_background) set_vec3(p, "u_background", matte_background, 1);
    set_vec2 (p, "u_origin", (float)s->viewport[0], (float)s->viewport[1]);
    if (marked) {
        set_vec4 (p, "u_visible",      style->visible, 2);
        set_vec4 (p, "u_hidden",       style->hidden, 2);
        set_vec4 (p, "u_outline",      style->outline, 2);
        set_vec3 (p, "u_groups",       style->groups, (int)MD_COUNTOF(style->groups));
        set_float(p, "u_highlight",    style->highlight);
        set_int  (p, "u_outline_step", MD_MAX(style->outline_step, 1));
    }
    draw();
    md_gl_section_pop();
}

void md_gl_post_present(md_gl_post_t* post, uint32_t image, const md_gl_marks_t* marks, const md_gl_marks_style_t* style, const md_float3_t* matte_background) {
    MD_ASSERT(post);
    MD_ASSERT(image);
    MD_ASSERT(style || !marks);
    const gl_state_t state = state_begin(post);
    time_advance(post);
    present(post, post->time, &state, image, marks, style, matte_background);
    state_end(&state);
}

// A texture as it is, its first pixel at x, y of the target
static void copy(md_gl_post_t* post, GLuint src, int x, int y) {
    set_vec2(program_use(post, PROGRAM_COPY, TEXTURES(src)), "u_origin", (float)x, (float)y);
    draw();
}

void md_gl_post_process(md_gl_post_t* post, const md_gl_post_input_t* in, const md_gl_post_settings_t* settings) {
    MD_ASSERT(post);
    MD_ASSERT(in && in->gbuffer && in->gbuffer->fbo && in->camera.view && in->camera.proj);
    MD_ASSERT(in->marks_style || !in->marks);
    MD_ASSERT(settings);

    const gl_state_t state = state_begin(post);
    const int out_width  = state.viewport[2];
    const int out_height = state.viewport[3];
    const md_gl_gbuffer_t* g = in->gbuffer;
    view_t v = view_make(in, out_width, out_height);
    const bool upscale = v.width != out_width || v.height != out_height;
    const bool linear   = settings->output == MD_GL_OUTPUT_LINEAR;
    const bool matte    = settings->flags & MD_GL_POST_FLAG_MATTE;
    const bool use_dof  = settings->dof.aperture > 0.0f;
    const bool use_fxaa = settings->aa.mode == MD_GL_AA_FXAA && !linear;
    const bool use_taa  = settings->aa.mode == MD_GL_AA_TAA  && !linear && in->history;
    if (!use_dof && !use_fxaa && !use_taa && !upscale) {
        v.region[0] = MD_CLAMP(in->region.x, 0, v.width);
        v.region[1] = MD_CLAMP(in->region.y, 0, v.height);
        v.region[2] = MD_CLAMP(in->region.x + in->region.width,  0, v.width);
        v.region[3] = MD_CLAMP(in->region.y + in->region.height, 0, v.height);
    }

    if ((matte || linear) && !post->matte) {
        // All of them again, with alpha. They keep it: views without may come between those with it
        post->matte = true;
        post->width = post->height = post->out_width = post->out_height = 0;
    }

    // Shared by views of different sizes: here they only grow
    if (v.width > post->width || v.height > post->height || out_width > post->out_width || out_height > post->out_height) {
        reserve(post, MD_MAX(v.width, post->width), MD_MAX(v.height, post->height), MD_MAX(out_width, post->out_width), MD_MAX(out_height, post->out_height));
    }
    time_advance(post);

    linearize_depth(post, &v, g->depth, use_ao(settings) || use_shadow(settings));
    if (use_taa && settings->aa.taa.motion_blur != 0.0f) {
        velocity_max(post, g->velocity);
    }

    // The depths are those of all of it: the passes read them from around the region
    region_use(&v, 0, 0, 0);

    // Radiance
    const GLuint visibility = occlusion(post, &v, in, settings);
    GLuint image = post->hdr[0];
    compose(post, &v, in, &settings->shading, visibility, image);

    GLuint coverage = 0, radiance = in->radiance;
    if (use_dof) {
        const bool layer = in->radiance && in->radiance_depth;
        depth_of_field(post, &v, settings->dof.focus_depth, settings->dof.aperture, image, g->color, layer ? in->radiance : 0, in->radiance_depth, post->hdr[1], post->coverage);
        image    = post->hdr[1];
        coverage = post->coverage;
        if (layer) radiance = post->dof.layer[3];
    }

    // Display colors
    display_transform(post, &v, settings, image, coverage, g->color, radiance, g->overlay, post->ldr[0]);
    image = post->ldr[0];
    if (use_fxaa) {
        fxaa(post, &v, image, post->ldr[1]);
        image = post->ldr[1];
    }

    // Of the size of the image shown
    const GLuint* out = upscale ? post->out : post->ldr;
    if (use_taa) {
        const GLuint dst = other(out, image);
        taa(post, in->history, &v, &settings->aa.taa, g->velocity, image, dst);
        image = dst;
    } else if (upscale) {
        // Each frame on its own
        md_gl_section_push("Upscale");
        target_set(post, out_width, out_height, 0, TEXTURES(out[0]));
        const GLuint p = program_use(post, PROGRAM_UPSCALE, TEXTURES(image));
        const md_float4_t texel = {1.0f / (float)post->width, 1.0f / (float)post->height, (float)post->width, (float)post->height};
        set_vec4(p, "u_src_texel", &texel, 1);
        set_vec2(p, "u_src_size",  (float)v.width, (float)v.height);
        draw();
        image = out[0];
        md_gl_section_pop();
    }

    region_use(&v, 0, state.viewport[0], state.viewport[1]);
    if (settings->output != MD_GL_OUTPUT_DISPLAY) {
        state_bind_target(&state);
        copy(post, image, state.viewport[0], state.viewport[1]);
    } else {
        present(post, in->history ? post->time : 0.0f, &state, image, in->marks, in->marks_style, matte ? &settings->background : NULL);
    }
    state_end(&state);
}
