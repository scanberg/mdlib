#include <md_gl_label.h>
#include <md_gl_util.h>

#include <core/md_common.h>
#include <core/md_allocator.h>

#include <md_gl_api.h>

#include <gl_label_shaders.inl>

enum {
    U_IMAGE, U_USE_DEPTH, U_FONT_RANGE,
    UNIFORM_COUNT,
};

static const char* const uniforms[UNIFORM_COUNT] = {
    [U_IMAGE] = "u_image", [U_USE_DEPTH] = "u_use_depth", [U_FONT_RANGE] = "u_font_range",
};

// Their textures, each at the unit which is its place here
enum {
    UNIT_FONT, UNIT_DEPTH,
    UNIT_COUNT,
};

static const char* const samplers[UNIT_COUNT] = {
    [UNIT_FONT] = "u_tex_font", [UNIT_DEPTH] = "u_tex_depth",
};

struct md_gl_labels_t {
    GLuint program;
    GLint  loc[UNIFORM_COUNT];
    GLuint font;
    GLuint vao;
    GLuint quads;       // md_label_quad_t, one an instance
};

static void attribute(GLuint index, GLint size, GLenum type, GLboolean normalized, size_t offset) {
    glEnableVertexAttribArray(index);
    glVertexAttribPointer(index, size, type, normalized, sizeof(md_label_quad_t), (const void*)offset);
    glVertexAttribDivisor(index, 1);
}

md_gl_labels_t* md_gl_labels_create(void) {
    const GLuint program = md_gl_program_create(&(md_gl_program_desc_t){
        .name = "labels", .vert = {MD_GL_SRC(label_vert)}, .frag = {MD_GL_SRC(label_frag)}});
    if (!program) return NULL;

    md_gl_labels_t* ctx = md_alloc(md_get_heap_allocator(), sizeof(md_gl_labels_t));
    md_memset(ctx, 0, sizeof(md_gl_labels_t));
    ctx->program = program;
    for (int i = 0; i < UNIFORM_COUNT; ++i) ctx->loc[i] = glGetUniformLocation(program, uniforms[i]);

    const md_gl_state_t state = md_gl_state_save();
    glUseProgram(program);
    for (int i = 0; i < UNIT_COUNT; ++i) glUniform1i(glGetUniformLocation(program, samplers[i]), i);

    const md_label_font_t* font = md_label_font();
    glUniform1f(ctx->loc[U_FONT_RANGE], font->range);
    GLint alignment = 4;
    glGetIntegerv(GL_UNPACK_ALIGNMENT, &alignment);
    glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
    glGenTextures(1, &ctx->font);
    glBindTexture(GL_TEXTURE_2D, ctx->font);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_R8, font->width, font->height, 0, GL_RED, GL_UNSIGNED_BYTE, font->texels);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAX_LEVEL,  0);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
    glBindTexture(GL_TEXTURE_2D, 0);
    glPixelStorei(GL_UNPACK_ALIGNMENT, alignment);

    glGenVertexArrays(1, &ctx->vao);
    glGenBuffers(1, &ctx->quads);
    glBindVertexArray(ctx->vao);
    glBindBuffer(GL_ARRAY_BUFFER, ctx->quads);
    attribute(0, 4, GL_FLOAT,         GL_FALSE, offsetof(md_label_quad_t, rect));
    attribute(1, 4, GL_FLOAT,         GL_FALSE, offsetof(md_label_quad_t, texels));
    attribute(2, 4, GL_FLOAT,         GL_FALSE, offsetof(md_label_quad_t, probe));      // With the scale, which is next to it
    attribute(3, 4, GL_UNSIGNED_BYTE, GL_TRUE,  offsetof(md_label_quad_t, color));
    attribute(4, 1, GL_FLOAT,         GL_FALSE, offsetof(md_label_quad_t, grow));
    glBindBuffer(GL_ARRAY_BUFFER, 0);
    md_gl_state_restore(&state);
    return ctx;
}

void md_gl_labels_destroy(md_gl_labels_t* ctx) {
    if (!ctx) return;
    glDeleteProgram(ctx->program);
    glDeleteTextures(1, &ctx->font);
    glDeleteBuffers(1, &ctx->quads);
    glDeleteVertexArrays(1, &ctx->vao);
    md_free(md_get_heap_allocator(), ctx, sizeof(md_gl_labels_t));
}

void md_gl_labels_draw(md_gl_labels_t* ctx, const md_label_t* labels, size_t count, const md_label_view_t* view, uint32_t depth) {
    MD_ASSERT(ctx && view && (labels || count == 0));
    const size_t cap = md_label_quad_count(labels, count);
    if (cap == 0) return;
    md_temp_scope_t temp = md_temp_begin();
    md_label_quad_t* quads = md_temp_alloc_array(temp, md_label_quad_t, cap);
    const size_t quad_count = md_label_quads(quads, labels, count, view);
    if (quad_count > 0) {
        md_gl_section_push("Labels");
        const md_gl_state_t state = md_gl_state_save();
        glBindBuffer(GL_ARRAY_BUFFER, ctx->quads);
        glBufferData(GL_ARRAY_BUFFER, (GLsizeiptr)(quad_count * sizeof(md_label_quad_t)), quads, GL_STREAM_DRAW);
        glBindBuffer(GL_ARRAY_BUFFER, 0);

        glUseProgram(ctx->program);
        glUniform2f(ctx->loc[U_IMAGE], (float)view->width, (float)view->height);
        glUniform1i(ctx->loc[U_USE_DEPTH], depth != 0);
        md_gl_bind_texture(UNIT_FONT,  GL_TEXTURE_2D, ctx->font);
        md_gl_bind_texture(UNIT_DEPTH, GL_TEXTURE_2D, depth);

        glDisable(GL_DEPTH_TEST);
        glDisable(GL_CULL_FACE);
        glEnable(GL_BLEND);
        glBlendEquation(GL_FUNC_ADD);
        glBlendFunc(GL_ONE, GL_ONE_MINUS_SRC_ALPHA);
        glBindVertexArray(ctx->vao);
        glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, 4, (GLsizei)quad_count);

        md_gl_bind_texture(UNIT_DEPTH, GL_TEXTURE_2D, 0);
        md_gl_bind_texture(UNIT_FONT,  GL_TEXTURE_2D, 0);
        md_gl_state_restore(&state);
        md_gl_section_pop();
    }
    md_temp_end(temp);
}
