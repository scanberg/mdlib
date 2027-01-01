#include <md_gl.h>
#include <md_gl_gbuffer.h>
#include <md_gl_util.h>

#include <core/md_common.h>
#include <core/md_log.h>
#include <core/md_vec_math.h>

#include <md_gl_api.h>

#include <gl_gbuffer_shaders.inl>

static void texture_make(uint32_t* tex, GLint format, GLenum data_format, GLenum data_type, int width, int height, GLint filter) {
    if (!*tex) glGenTextures(1, tex);
    glBindTexture(GL_TEXTURE_2D, *tex);
    glTexImage2D(GL_TEXTURE_2D, 0, format, width, height, 0, data_format, data_type, NULL);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAX_LEVEL,  0);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, filter);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, filter);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
    glBindTexture(GL_TEXTURE_2D, 0);
}

static void attach(GLenum attachment, uint32_t tex) {
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, attachment, GL_TEXTURE_2D, tex, 0);
}

static bool framebuffer_check(const char* name) {
    const GLenum status = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER);
    if (status != GL_FRAMEBUFFER_COMPLETE) {
        MD_LOG_ERROR("The framebuffer of the %s is not complete (0x%04X)", name, (unsigned int)status);
        return false;
    }
    return true;
}

// ### G-BUFFER ###

static void radiance_make(md_gl_gbuffer_t* g) {
    texture_make(&g->radiance, GL_RGBA16F, GL_RGBA, GL_HALF_FLOAT, g->width, g->height, GL_NEAREST);
}

static void radiance_depth_make(md_gl_gbuffer_t* g) {
    texture_make(&g->radiance_depth, GL_RG16F, GL_RG, GL_HALF_FLOAT, g->width, g->height, GL_NEAREST);
}

bool md_gl_gbuffer_resize(md_gl_gbuffer_t* g, int width, int height) {
    MD_ASSERT(g);
    // A window which is not shown has no size, but a framebuffer has to have one
    width  = MD_MAX(width, 1);
    height = MD_MAX(height, 1);
    if (g->fbo && g->width == width && g->height == height) return true;

    g->width  = width;
    g->height = height;
    texture_make(&g->depth,    GL_DEPTH_COMPONENT32F, GL_DEPTH_COMPONENT, GL_FLOAT,         width, height, GL_NEAREST);
    texture_make(&g->color,    GL_RGBA8,             GL_RGBA,            GL_UNSIGNED_BYTE,  width, height, GL_NEAREST);
    texture_make(&g->normal,   GL_RG16,              GL_RG,              GL_UNSIGNED_SHORT, width, height, GL_NEAREST);
    texture_make(&g->velocity, GL_RG16F,             GL_RG,              GL_HALF_FLOAT,     width, height, GL_NEAREST);
    texture_make(&g->pick,     GL_R32UI,             GL_RED_INTEGER,     GL_UNSIGNED_INT,   width, height, GL_NEAREST);
    texture_make(&g->overlay,  GL_RGBA8,             GL_RGBA,            GL_UNSIGNED_BYTE,  width, height, GL_NEAREST);
    if (g->radiance) radiance_make(g);
    if (g->radiance_depth) radiance_depth_make(g);

    if (!g->fbo) glGenFramebuffers(1, &g->fbo);
    GLint prev = 0;
    glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &prev);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, g->fbo);
    attach(GL_DEPTH_ATTACHMENT, g->depth);
    attach(GL_COLOR_ATTACHMENT0 + MD_GL_GBUFFER_COLOR,    g->color);
    attach(GL_COLOR_ATTACHMENT0 + MD_GL_GBUFFER_NORMAL,   g->normal);
    attach(GL_COLOR_ATTACHMENT0 + MD_GL_GBUFFER_VELOCITY, g->velocity);
    attach(GL_COLOR_ATTACHMENT0 + MD_GL_GBUFFER_PICK,     g->pick);
    attach(GL_COLOR_ATTACHMENT0 + MD_GL_GBUFFER_OVERLAY,  g->overlay);
    const bool complete = framebuffer_check("G-buffer");
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, (GLuint)prev);
    return complete;
}

void md_gl_gbuffer_free(md_gl_gbuffer_t* g) {
    MD_ASSERT(g);
    const GLuint textures[] = {g->depth, g->color, g->normal, g->velocity, g->pick, g->overlay, g->radiance, g->radiance_depth};
    glDeleteTextures((GLsizei)MD_COUNTOF(textures), textures);
    glDeleteFramebuffers(1, &g->fbo);
    *g = (md_gl_gbuffer_t){0};
}

uint32_t md_gl_gbuffer_radiance(md_gl_gbuffer_t* g) {
    MD_ASSERT(g);
    if (!g->radiance && g->fbo) radiance_make(g);
    return g->radiance;
}

uint32_t md_gl_gbuffer_radiance_depth(md_gl_gbuffer_t* g) {
    MD_ASSERT(g);
    if (!g->radiance_depth && g->fbo) radiance_depth_make(g);
    return g->radiance_depth;
}

static void framebuffer_bind(uint32_t fbo, int width, int height) {
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, fbo);
    glViewport(0, 0, width, height);
    glDisable(GL_SCISSOR_TEST);
    glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
}

static void state_surfaces(void) {
    glEnable(GL_DEPTH_TEST);
    glDepthFunc(GL_GREATER);
    glDepthMask(GL_TRUE);
    glDisable(GL_BLEND);
    glEnable(GL_CULL_FACE);
    glCullFace(GL_BACK);
}

void md_gl_gbuffer_bind(const md_gl_gbuffer_t* g) {
    MD_ASSERT(g && g->fbo);
    static const GLenum buffers[] = {
        GL_COLOR_ATTACHMENT0 + MD_GL_GBUFFER_COLOR,    GL_COLOR_ATTACHMENT0 + MD_GL_GBUFFER_NORMAL,
        GL_COLOR_ATTACHMENT0 + MD_GL_GBUFFER_VELOCITY, GL_COLOR_ATTACHMENT0 + MD_GL_GBUFFER_PICK,
    };
    framebuffer_bind(g->fbo, g->width, g->height);
    glDrawBuffers((GLsizei)MD_COUNTOF(buffers), buffers);
    state_surfaces();
}

void md_gl_gbuffer_bind_overlay(const md_gl_gbuffer_t* g) {
    MD_ASSERT(g && g->fbo);
    static const GLenum buffers[] = {
        GL_COLOR_ATTACHMENT0 + MD_GL_GBUFFER_OVERLAY,  GL_NONE,
        GL_COLOR_ATTACHMENT0 + MD_GL_GBUFFER_VELOCITY, GL_COLOR_ATTACHMENT0 + MD_GL_GBUFFER_PICK,
    };
    framebuffer_bind(g->fbo, g->width, g->height);
    glDrawBuffers((GLsizei)MD_COUNTOF(buffers), buffers);
    glDisable(GL_DEPTH_TEST);
    glDepthMask(GL_FALSE);
    glDisable(GL_CULL_FACE);
    // The color alone: a velocity is not to be blended with another
    glDisable(GL_BLEND);
    glEnablei(GL_BLEND, 0);
    glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA);
}

void md_gl_gbuffer_begin(const md_gl_gbuffer_t* g) {
    MD_ASSERT(g && g->fbo);
    // Each by itself: the picking is an integer, which glClear does not clear, and it goes apart from the others with no
    // blending on, whatever state the caller left: drivers warn of both
    static const GLenum colors[] = {
        GL_COLOR_ATTACHMENT0 + MD_GL_GBUFFER_COLOR,    GL_COLOR_ATTACHMENT0 + MD_GL_GBUFFER_NORMAL,
        GL_COLOR_ATTACHMENT0 + MD_GL_GBUFFER_VELOCITY, GL_COLOR_ATTACHMENT0 + MD_GL_GBUFFER_OVERLAY,
    };
    static const GLenum pick = GL_COLOR_ATTACHMENT0 + MD_GL_GBUFFER_PICK;
    static const GLfloat zero[4]    = {0, 0, 0, 0};
    static const GLuint  nothing[4] = {UINT32_MAX, UINT32_MAX, UINT32_MAX, UINT32_MAX};
    static const GLfloat far_plane  = 0.0f;
    framebuffer_bind(g->fbo, g->width, g->height);
    state_surfaces();
    glDrawBuffers((GLsizei)MD_COUNTOF(colors), colors);
    for (GLint i = 0; i < (GLint)MD_COUNTOF(colors); ++i) glClearBufferfv(GL_COLOR, i, zero);
    glClearBufferfv(GL_DEPTH, 0, &far_plane);
    glDrawBuffers(1, &pick);
    glClearBufferuiv(GL_COLOR, 0, nothing);
    md_gl_gbuffer_bind(g);
}

// ### MARKS ###

bool md_gl_marks_resize(md_gl_marks_t* m, int width, int height) {
    MD_ASSERT(m);
    width  = MD_MAX(width, 1);
    height = MD_MAX(height, 1);
    if (m->fbo && m->width == width && m->height == height) return true;

    m->width  = width;
    m->height = height;
    texture_make(&m->mask,  GL_RGBA8, GL_RGBA, GL_UNSIGNED_BYTE, width, height, GL_LINEAR);
    texture_make(&m->group, GL_R8,    GL_RED,  GL_UNSIGNED_BYTE, width, height, GL_NEAREST);

    if (!m->fbo) glGenFramebuffers(1, &m->fbo);
    GLint prev = 0;
    glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &prev);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, m->fbo);
    attach(GL_COLOR_ATTACHMENT0, m->mask);
    attach(GL_COLOR_ATTACHMENT1, m->group);
    static const GLenum buffers[] = {GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1};
    glDrawBuffers((GLsizei)MD_COUNTOF(buffers), buffers);
    const bool complete = framebuffer_check("marks");
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, (GLuint)prev);
    return complete;
}

void md_gl_marks_free(md_gl_marks_t* m) {
    MD_ASSERT(m);
    const GLuint textures[] = {m->mask, m->group};
    glDeleteTextures((GLsizei)MD_COUNTOF(textures), textures);
    glDeleteFramebuffers(1, &m->fbo);
    *m = (md_gl_marks_t){0};
}

void md_gl_marks_begin(const md_gl_marks_t* m, const md_gl_gbuffer_t* scene) {
    MD_ASSERT(m && m->fbo);
    MD_ASSERT(scene && scene->depth);
    static const GLfloat zero[4] = {0, 0, 0, 0};
    framebuffer_bind(m->fbo, m->width, m->height);
    glClearBufferfv(GL_COLOR, 0, zero);
    glClearBufferfv(GL_COLOR, 1, zero);

    // Culled as the scene is, whose geometry they have to be of
    state_surfaces();
    glDisable(GL_DEPTH_TEST);
    glDepthMask(GL_FALSE);
    glEnable(GL_BLEND);
    glBlendEquation(GL_MAX);

    glActiveTexture(GL_TEXTURE0 + MD_GL_MARKS_DEPTH_UNIT);
    glBindTexture(GL_TEXTURE_2D, scene->depth);
    glActiveTexture(GL_TEXTURE0);
}

void md_gl_marks_end(void) {
    glActiveTexture(GL_TEXTURE0 + MD_GL_MARKS_DEPTH_UNIT);
    glBindTexture(GL_TEXTURE_2D, 0);
    glActiveTexture(GL_TEXTURE0);
    glBlendEquation(GL_FUNC_ADD);
    state_surfaces();
}

// ### OUTPUT ###

md_str_t md_gl_gbuffer_glsl(void) {
    return MD_GL_SRC(gbuffer_glsl);
}

void md_gl_gbuffer_set_uniforms(uint32_t program, const md_gl_camera_t* camera) {
    MD_ASSERT(camera && camera->view && camera->proj);
    const md_float4x4_t view = md_float4x4_load(camera->view);
    const md_float4x4_t proj = md_float4x4_load(camera->proj);
    const md_float4x4_t prev_view = camera->prev_view ? md_float4x4_load(camera->prev_view) : view;
    const md_float4x4_t prev_proj = camera->prev_proj ? md_float4x4_load(camera->prev_proj) : proj;

    // As the frame block has them (frame_uniforms in md_gl.c)
    const md_float4x4_t view_to_clip           = md_gl_reverse_depth(&proj);
    const md_float4x4_t curr_view_to_prev_clip = md_float4x4_mul(md_float4x4_mul(prev_proj, prev_view), md_float4x4_inverse(view));
    const md_float2_t jitter      = md_gl_jitter_uv(&proj);
    const md_float2_t prev_jitter = md_gl_jitter_uv(&prev_proj);

    // One which the program does not have is at -1, which is ignored
    glUniformMatrix4fv(glGetUniformLocation(program, "u_view_to_clip"), 1, GL_FALSE, &view_to_clip.elem[0][0]);
    glUniformMatrix4fv(glGetUniformLocation(program, "u_curr_view_to_prev_clip"), 1, GL_FALSE, &curr_view_to_prev_clip.elem[0][0]);
    glUniform4f(glGetUniformLocation(program, "u_jitter_uv"), jitter.x, jitter.y, prev_jitter.x, prev_jitter.y);
}
