#include <md_gl.h>
#include <md_gl_util.h>

#include <core/md_common.h>
#include <core/md_log.h>

#include <GL/gl3w.h>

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
