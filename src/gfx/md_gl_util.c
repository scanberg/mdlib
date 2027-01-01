#include <md_gl.h>
#include <md_gl_util.h>

#include <core/md_common.h>
#include <core/md_log.h>

#include <md_gl_api.h>

#include <gl_prelude.inl>

md_float2_t md_gl_jitter_uv(const md_float4x4_t* proj) {
    const bool   ortho = proj->elem[2][3] == 0.0f;
    const float* c = proj->elem[ortho ? 3 : 2];
    const float  s = ortho ? -0.5f : 0.5f;
    return (md_float2_t){c[0] * s, c[1] * s};
}

md_float4x4_t md_gl_reverse_depth(const md_float4x4_t* proj) {
    // From z / w in [-1, 1], where the near plane is -1
    md_float4x4_t r = *proj;
    for (int i = 0; i < 4; ++i) r.elem[i][2] = 0.5f * (r.elem[i][3] - r.elem[i][2]);
    return r;
}

md_str_t md_gl_sphere_bounds_glsl(void) {
    return MD_GL_SRC(sphere_bounds_glsl);
}

md_str_t md_gl_ses_patch_glsl(void) {
    return MD_GL_SRC(ses_patch_glsl);
}

float md_gl_near_plane(const md_float4x4_t* proj) {
    const float a = proj->elem[2][2], b = proj->elem[3][2];
    return proj->elem[2][3] == 0.0f ? (b + 1.0f) / a : b / (a - 1.0f);
}

static void debug_group_push(const char* label) {
    if (glPushDebugGroup) glPushDebugGroup(GL_DEBUG_SOURCE_APPLICATION, 0, -1, label);
}

static void debug_group_pop(void) {
    if (glPopDebugGroup) glPopDebugGroup();
}

static void (*section_push)(const char* label) = debug_group_push;
static void (*section_pop)(void)               = debug_group_pop;

void md_gl_set_profiler(void (*push)(const char* label), void (*pop)(void)) {
    section_push = push && pop ? push : debug_group_push;
    section_pop  = push && pop ? pop  : debug_group_pop;
}

void md_gl_section_push(const char* label) {
    section_push(label);
}

void md_gl_section_pop(void) {
    section_pop();
}

md_gl_state_t md_gl_state_save(void) {
    md_gl_state_t s = {0};
    glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &s.fbo);
    glGetIntegerv(GL_READ_FRAMEBUFFER_BINDING, &s.read_fbo);
    glGetIntegerv(GL_VIEWPORT, s.viewport);
    for (int i = 0; i < (int)MD_COUNTOF(s.draw_buffer); ++i) {
        glGetIntegerv(GL_DRAW_BUFFER0 + i, &s.draw_buffer[i]);
        if (s.draw_buffer[i] != GL_NONE) s.draw_buffer_count = i + 1;
    }
    s.depth_test   = glIsEnabled(GL_DEPTH_TEST);
    s.blend        = glIsEnabled(GL_BLEND);
    s.cull_face    = glIsEnabled(GL_CULL_FACE);
    s.scissor_test = glIsEnabled(GL_SCISSOR_TEST);
    glGetBooleanv(GL_DEPTH_WRITEMASK, &s.depth_mask);
    glGetBooleanv(GL_COLOR_WRITEMASK, s.color_mask);
    glGetIntegerv(GL_DEPTH_FUNC, &s.depth_func);
    glGetIntegerv(GL_FRONT_FACE, &s.front_face);
    glGetIntegerv(GL_BLEND_SRC_RGB, &s.blend_src_rgb);
    glGetIntegerv(GL_BLEND_DST_RGB, &s.blend_dst_rgb);
    glGetIntegerv(GL_BLEND_SRC_ALPHA, &s.blend_src_alpha);
    glGetIntegerv(GL_BLEND_DST_ALPHA, &s.blend_dst_alpha);
    glGetIntegerv(GL_BLEND_EQUATION_RGB, &s.blend_eq_rgb);
    glGetIntegerv(GL_BLEND_EQUATION_ALPHA, &s.blend_eq_alpha);
    glGetIntegerv(GL_CURRENT_PROGRAM, &s.program);
    glGetIntegerv(GL_VERTEX_ARRAY_BINDING, &s.vao);
    glGetIntegerv(GL_ACTIVE_TEXTURE, &s.active_texture);
    glGetFloatv(GL_COLOR_CLEAR_VALUE, s.clear_color);
    glGetDoublev(GL_DEPTH_CLEAR_VALUE, &s.clear_depth);
    return s;
}

static void state_enable(GLenum cap, GLboolean on) {
    if (on) glEnable(cap);
    else    glDisable(cap);
}

void md_gl_state_restore(const md_gl_state_t* s) {
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, (GLuint)s->fbo);
    glBindFramebuffer(GL_READ_FRAMEBUFFER, (GLuint)s->read_fbo);
    glViewport(s->viewport[0], s->viewport[1], s->viewport[2], s->viewport[3]);
    // glDrawBuffers does not take the front and back buffers of the window's framebuffer
    if (s->fbo == 0) {
        glDrawBuffer(s->draw_buffer_count > 0 ? (GLenum)s->draw_buffer[0] : GL_NONE);
    } else if (s->draw_buffer_count > 0) {
        glDrawBuffers(s->draw_buffer_count, (const GLenum*)s->draw_buffer);
    } else {
        glDrawBuffer(GL_NONE);
    }
    state_enable(GL_DEPTH_TEST,   s->depth_test);
    state_enable(GL_BLEND,        s->blend);
    state_enable(GL_CULL_FACE,    s->cull_face);
    state_enable(GL_SCISSOR_TEST, s->scissor_test);
    glDepthMask(s->depth_mask);
    glColorMask(s->color_mask[0], s->color_mask[1], s->color_mask[2], s->color_mask[3]);
    glDepthFunc((GLenum)s->depth_func);
    glFrontFace((GLenum)s->front_face);
    glBlendFuncSeparate((GLenum)s->blend_src_rgb, (GLenum)s->blend_dst_rgb, (GLenum)s->blend_src_alpha, (GLenum)s->blend_dst_alpha);
    glBlendEquationSeparate((GLenum)s->blend_eq_rgb, (GLenum)s->blend_eq_alpha);
    glUseProgram((GLuint)s->program);
    glBindVertexArray((GLuint)s->vao);
    glActiveTexture((GLenum)s->active_texture);
    glClearColor(s->clear_color[0], s->clear_color[1], s->clear_color[2], s->clear_color[3]);
    glClearDepth(s->clear_depth);
}

void md_gl_bind_texture(int unit, uint32_t target, uint32_t texture) {
    glActiveTexture(GL_TEXTURE0 + unit);
    glBindTexture(target, texture);
}

static const char* stage_name(GLenum stage) {
    switch (stage) {
    case GL_VERTEX_SHADER:          return "vertex";
    case GL_TESS_CONTROL_SHADER:    return "tessellation control";
    case GL_TESS_EVALUATION_SHADER: return "tessellation evaluation";
    default:                        return "fragment";
    }
}

static bool shader_attach(GLuint program, GLenum stage, const md_str_t src[MD_GL_PROGRAM_MAX_SRC], const char* name) {
    const md_str_t prelude = MD_GL_SRC(prelude_gl41_glsl);
    const GLchar* str[1 + MD_GL_PROGRAM_MAX_SRC] = {prelude.ptr};
    GLint         len[1 + MD_GL_PROGRAM_MAX_SRC] = {(GLint)prelude.len};
    GLsizei count = 1;
    for (int i = 0; i < MD_GL_PROGRAM_MAX_SRC && src[i].len > 0; ++i, ++count) {
        str[count] = src[i].ptr;
        len[count] = (GLint)src[i].len;
    }

    const GLuint shader = glCreateShader(stage);
    glShaderSource(shader, count, str, len);
    glCompileShader(shader);

    GLint success = 0;
    glGetShaderiv(shader, GL_COMPILE_STATUS, &success);
    if (success) {
        glAttachShader(program, shader);
    } else {
        char err[2048] = "";
        glGetShaderInfoLog(shader, sizeof(err), NULL, err);
        MD_LOG_ERROR("Failed to compile the %s shader of '%s':\n%s", stage_name(stage), name, err);
    }
    // One that is attached goes with its program
    glDeleteShader(shader);
    return success != 0;
}

uint32_t md_gl_program_create(const md_gl_program_desc_t* desc) {
    const GLuint program = glCreateProgram();
    bool ok = shader_attach(program, GL_VERTEX_SHADER, desc->vert, desc->name);
    if (desc->tesc[0].len > 0) {
        ok = shader_attach(program, GL_TESS_CONTROL_SHADER,    desc->tesc, desc->name) && ok;
        ok = shader_attach(program, GL_TESS_EVALUATION_SHADER, desc->tese, desc->name) && ok;
    }
    if (desc->frag[0].len > 0) {
        ok = shader_attach(program, GL_FRAGMENT_SHADER, desc->frag, desc->name) && ok;
    }

    if (ok) {
        GLsizei varying_count = 0;
        while (varying_count < MD_GL_PROGRAM_MAX_VARYINGS && desc->varyings[varying_count]) ++varying_count;
        if (varying_count > 0) {
            glTransformFeedbackVaryings(program, varying_count, desc->varyings, GL_INTERLEAVED_ATTRIBS);
        }
        glLinkProgram(program);

        GLint success = 0;
        glGetProgramiv(program, GL_LINK_STATUS, &success);
        if (!success) {
            char err[2048] = "";
            glGetProgramInfoLog(program, sizeof(err), NULL, err);
            MD_LOG_ERROR("Failed to link the program '%s':\n%s", desc->name, err);
            ok = false;
        }
    }

    if (!ok) {
        glDeleteProgram(program);
        return 0;
    }
    if (glObjectLabel) glObjectLabel(GL_PROGRAM, program, -1, desc->name);
    return program;
}
