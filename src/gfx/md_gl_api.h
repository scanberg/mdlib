#pragma once

// The functions of OpenGL, loaded at run time, and its constants: those that are in use here and in what is built on this. In place
// of GL/gl.h and its like, which are not to be included with it.
//
// For one more, add it to the list with the signature of the registry (https://registry.khronos.org/OpenGL/api/GL/glcorearb.h), its
// constants, and the name that it is called by. Those later than OpenGL 4.1 can be NULL, and are to be checked.

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

// The headers of a system, which others include (glfw3.h), find themselves included
#ifndef __gl_h_
#define __gl_h_
#endif
#ifndef __GL_H__
#define __GL_H__
#endif

#if defined(_WIN32)
#define MD_GL_CALL __stdcall
#else
#define MD_GL_CALL
#endif

#ifdef __cplusplus
extern "C" {
#endif

// ### LOADING ###

typedef void (*md_gl_proc_t)(void);
typedef md_gl_proc_t (*md_gl_get_proc_t)(const char* name);

// Loads the functions, with the context current that they are for. get_proc gives the address of one, and is the system's if it is
// NULL. False if there is no OpenGL of version 3 or later. What an earlier call has loaded is kept then.
bool md_gl_load(md_gl_get_proc_t get_proc);

// Whether the context that was current in md_gl_load has this version or a later one
bool md_gl_has_version(int major, int minor);

// Whether the context that is current has an extension
bool md_gl_has_extension(const char* name);

// ### TYPES ###

typedef unsigned int     GLenum;
typedef unsigned int     GLbitfield;
typedef unsigned char    GLboolean;
typedef unsigned char    GLubyte;
typedef int              GLint;
typedef unsigned int     GLuint;
typedef int              GLsizei;
typedef float            GLfloat;
typedef double           GLdouble;
typedef char             GLchar;
typedef void             GLvoid;
typedef intptr_t         GLintptr;
typedef intptr_t         GLsizeiptr;
typedef uint64_t         GLuint64;
typedef struct __GLsync* GLsync;
typedef void (MD_GL_CALL *GLDEBUGPROC)(GLenum source, GLenum type, GLuint id, GLenum severity, GLsizei length, const GLchar* message, const void* userParam);

// ### CONSTANTS, BY THE VERSION THAT THEY CAME WITH ###

// OpenGL 1.0
#define GL_DEPTH_BUFFER_BIT                0x00000100
#define GL_COLOR_BUFFER_BIT                0x00004000
#define GL_FALSE                           0
#define GL_TRUE                            1
#define GL_POINTS                          0x0000
#define GL_TRIANGLES                       0x0004
#define GL_TRIANGLE_STRIP                  0x0005
#define GL_LESS                            0x0201
#define GL_LEQUAL                          0x0203
#define GL_GREATER                         0x0204
#define GL_ZERO                            0
#define GL_ONE                             1
#define GL_SRC_ALPHA                       0x0302
#define GL_ONE_MINUS_SRC_ALPHA             0x0303
#define GL_DST_COLOR                       0x0306
#define GL_NONE                            0
#define GL_BACK                            0x0405
#define GL_NO_ERROR                        0
#define GL_OUT_OF_MEMORY                   0x0505
#define GL_CW                              0x0900
#define GL_CCW                             0x0901
#define GL_CULL_FACE                       0x0B44
#define GL_FRONT_FACE                      0x0B46
#define GL_DEPTH_TEST                      0x0B71
#define GL_DEPTH_WRITEMASK                 0x0B72
#define GL_DEPTH_CLEAR_VALUE               0x0B73
#define GL_DEPTH_FUNC                      0x0B74
#define GL_VIEWPORT                        0x0BA2
#define GL_DITHER                          0x0BD0
#define GL_BLEND                           0x0BE2
#define GL_SCISSOR_BOX                     0x0C10
#define GL_SCISSOR_TEST                    0x0C11
#define GL_COLOR_CLEAR_VALUE               0x0C22
#define GL_COLOR_WRITEMASK                 0x0C23
#define GL_UNPACK_ALIGNMENT                0x0CF5
#define GL_PACK_ROW_LENGTH                 0x0D02
#define GL_PACK_ALIGNMENT                  0x0D05
#define GL_MAX_TEXTURE_SIZE                0x0D33
#define GL_MAX_VIEWPORT_DIMS               0x0D3A
#define GL_TEXTURE_1D                      0x0DE0
#define GL_TEXTURE_2D                      0x0DE1
#define GL_TEXTURE_WIDTH                   0x1000
#define GL_TEXTURE_HEIGHT                  0x1001
#define GL_TEXTURE_BORDER_COLOR            0x1004
#define GL_DONT_CARE                       0x1100
#define GL_UNSIGNED_BYTE                   0x1401
#define GL_UNSIGNED_SHORT                  0x1403
#define GL_UNSIGNED_INT                    0x1405
#define GL_FLOAT                           0x1406
#define GL_COLOR                           0x1800
#define GL_DEPTH                           0x1801
#define GL_DEPTH_COMPONENT                 0x1902
#define GL_RED                             0x1903
#define GL_RGBA                            0x1908
#define GL_VENDOR                          0x1F00
#define GL_RENDERER                        0x1F01
#define GL_VERSION                         0x1F02
#define GL_EXTENSIONS                      0x1F03
#define GL_NEAREST                         0x2600
#define GL_LINEAR                          0x2601
#define GL_NEAREST_MIPMAP_NEAREST          0x2700
#define GL_LINEAR_MIPMAP_NEAREST           0x2701
#define GL_LINEAR_MIPMAP_LINEAR            0x2703
#define GL_TEXTURE_MAG_FILTER              0x2800
#define GL_TEXTURE_MIN_FILTER              0x2801
#define GL_TEXTURE_WRAP_S                  0x2802
#define GL_TEXTURE_WRAP_T                  0x2803
#define GL_REPEAT                          0x2901
// OpenGL 1.1
#define GL_TEXTURE_INTERNAL_FORMAT         0x1003
#define GL_RGBA8                           0x8058
#define GL_RGB10_A2                        0x8059
// OpenGL 1.2
#define GL_TEXTURE_BINDING_3D              0x806A
#define GL_TEXTURE_3D                      0x806F
#define GL_TEXTURE_DEPTH                   0x8071
#define GL_TEXTURE_WRAP_R                  0x8072
#define GL_CLAMP_TO_EDGE                   0x812F
#define GL_TEXTURE_BASE_LEVEL              0x813C
#define GL_TEXTURE_MAX_LEVEL               0x813D
// OpenGL 1.3
#define GL_TEXTURE0                        0x84C0
#define GL_TEXTURE2                        0x84C2
#define GL_ACTIVE_TEXTURE                  0x84E0
#define GL_CLAMP_TO_BORDER                 0x812D
// OpenGL 1.4
#define GL_BLEND_DST_RGB                   0x80C8
#define GL_BLEND_SRC_RGB                   0x80C9
#define GL_BLEND_DST_ALPHA                 0x80CA
#define GL_BLEND_SRC_ALPHA                 0x80CB
#define GL_DEPTH_COMPONENT24               0x81A6
#define GL_CONSTANT_ALPHA                  0x8003
#define GL_ONE_MINUS_CONSTANT_ALPHA        0x8004
#define GL_FUNC_ADD                        0x8006
#define GL_MAX                             0x8008
// OpenGL 1.5
#define GL_QUERY_RESULT                    0x8866
#define GL_QUERY_RESULT_AVAILABLE          0x8867
#define GL_ARRAY_BUFFER                    0x8892
#define GL_ELEMENT_ARRAY_BUFFER            0x8893
#define GL_ARRAY_BUFFER_BINDING            0x8894
#define GL_WRITE_ONLY                      0x88B9
#define GL_STREAM_DRAW                     0x88E0
#define GL_STREAM_READ                     0x88E1
#define GL_STATIC_DRAW                     0x88E4
#define GL_DYNAMIC_DRAW                    0x88E8
#define GL_DYNAMIC_READ                    0x88E9
#define GL_DYNAMIC_COPY                    0x88EA
// OpenGL 2.0
#define GL_BLEND_EQUATION_RGB              0x8009
#define GL_MAX_DRAW_BUFFERS                0x8824
#define GL_DRAW_BUFFER0                    0x8825
#define GL_BLEND_EQUATION_ALPHA            0x883D
#define GL_FRAGMENT_SHADER                 0x8B30
#define GL_VERTEX_SHADER                   0x8B31
#define GL_FLOAT_VEC2                      0x8B50
#define GL_FLOAT_VEC3                      0x8B51
#define GL_FLOAT_VEC4                      0x8B52
#define GL_COMPILE_STATUS                  0x8B81
#define GL_LINK_STATUS                     0x8B82
#define GL_SHADING_LANGUAGE_VERSION        0x8B8C
#define GL_CURRENT_PROGRAM                 0x8B8D
#define GL_LOWER_LEFT                      0x8CA1
// OpenGL 2.1
#define GL_PIXEL_PACK_BUFFER               0x88EB
#define GL_PIXEL_UNPACK_BUFFER             0x88EC
// OpenGL 3.0
#define GL_MAJOR_VERSION                   0x821B
#define GL_MINOR_VERSION                   0x821C
#define GL_NUM_EXTENSIONS                  0x821D
#define GL_RGBA32F                         0x8814
#define GL_RGB32F                          0x8815
#define GL_RGBA16F                         0x881A
#define GL_R11F_G11F_B10F                  0x8C3A
#define GL_TRANSFORM_FEEDBACK_VARYINGS     0x8C83
#define GL_RASTERIZER_DISCARD              0x8C89
#define GL_INTERLEAVED_ATTRIBS             0x8C8C
#define GL_SEPARATE_ATTRIBS                0x8C8D
#define GL_TRANSFORM_FEEDBACK_BUFFER       0x8C8E
#define GL_RGBA32UI                        0x8D70
#define GL_RGBA32I                         0x8D82
#define GL_RED_INTEGER                     0x8D94
#define GL_RGBA_INTEGER                    0x8D99
#define GL_UNSIGNED_INT_VEC4               0x8DC8
#define GL_DEPTH_COMPONENT32F              0x8CAC
#define GL_DRAW_FRAMEBUFFER_BINDING        0x8CA6
#define GL_READ_FRAMEBUFFER                0x8CA8
#define GL_DRAW_FRAMEBUFFER                0x8CA9
#define GL_READ_FRAMEBUFFER_BINDING        0x8CAA
#define GL_FRAMEBUFFER_COMPLETE            0x8CD5
#define GL_COLOR_ATTACHMENT0               0x8CE0
#define GL_COLOR_ATTACHMENT1               0x8CE1
#define GL_COLOR_ATTACHMENT2               0x8CE2
#define GL_COLOR_ATTACHMENT3               0x8CE3
#define GL_COLOR_ATTACHMENT4               0x8CE4
#define GL_DEPTH_ATTACHMENT                0x8D00
#define GL_FRAMEBUFFER                     0x8D40
#define GL_HALF_FLOAT                      0x140B
#define GL_MAP_READ_BIT                    0x0001
#define GL_MAP_WRITE_BIT                   0x0002
#define GL_RG                              0x8227
#define GL_R8                              0x8229
#define GL_RG8                             0x822B
#define GL_RG16                            0x822C
#define GL_R16F                            0x822D
#define GL_R32F                            0x822E
#define GL_RG16F                           0x822F
#define GL_RG32F                           0x8230
#define GL_R8UI                            0x8232
#define GL_R32UI                           0x8236
#define GL_RG32UI                          0x823C
#define GL_VERTEX_ARRAY_BINDING            0x85B5
// OpenGL 3.1
#define GL_TEXTURE_BUFFER                  0x8C2A
#define GL_MAX_TEXTURE_BUFFER_SIZE         0x8C2B
#define GL_COPY_READ_BUFFER                0x8F36
#define GL_UNIFORM_BUFFER                  0x8A11
#define GL_UNIFORM_BUFFER_OFFSET_ALIGNMENT 0x8A34
#define GL_INVALID_INDEX                   0xFFFFFFFFu
// OpenGL 3.2
#define GL_PROGRAM_POINT_SIZE              0x8642
#define GL_GEOMETRY_SHADER                 0x8DD9
#define GL_DEPTH_CLAMP                     0x864F
#define GL_SYNC_GPU_COMMANDS_COMPLETE      0x9117
#define GL_ALREADY_SIGNALED                0x911A
#define GL_CONDITION_SATISFIED             0x911C
#define GL_SYNC_FLUSH_COMMANDS_BIT         0x00000001
// OpenGL 3.3
#define GL_TIME_ELAPSED                    0x88BF
// OpenGL 4.0
#define GL_PATCHES                         0x000E
#define GL_PATCH_VERTICES                  0x8E72
#define GL_TESS_EVALUATION_SHADER          0x8E87
#define GL_TESS_CONTROL_SHADER             0x8E88
// OpenGL 4.2
#define GL_TEXTURE_FETCH_BARRIER_BIT       0x00000008
#define GL_SHADER_IMAGE_ACCESS_BARRIER_BIT 0x00000020
#define GL_TEXTURE_UPDATE_BARRIER_BIT      0x00000100
// OpenGL 4.3
#define GL_COMPUTE_SHADER                  0x91B9
#define GL_MAX_COMPUTE_SHARED_MEMORY_SIZE  0x8262
#define GL_DEBUG_OUTPUT_SYNCHRONOUS        0x8242
#define GL_DEBUG_SOURCE_API                0x8246
#define GL_DEBUG_SOURCE_WINDOW_SYSTEM      0x8247
#define GL_DEBUG_SOURCE_SHADER_COMPILER    0x8248
#define GL_DEBUG_SOURCE_THIRD_PARTY        0x8249
#define GL_DEBUG_SOURCE_APPLICATION        0x824A
#define GL_DEBUG_TYPE_ERROR                0x824C
#define GL_DEBUG_TYPE_DEPRECATED_BEHAVIOR  0x824D
#define GL_DEBUG_TYPE_UNDEFINED_BEHAVIOR   0x824E
#define GL_DEBUG_TYPE_PORTABILITY          0x824F
#define GL_DEBUG_TYPE_PERFORMANCE          0x8250
#define GL_DEBUG_TYPE_OTHER                0x8251
#define GL_DEBUG_SEVERITY_HIGH             0x9146
#define GL_DEBUG_SEVERITY_MEDIUM           0x9147
#define GL_DEBUG_SEVERITY_LOW              0x9148
#define GL_DEBUG_TYPE_MARKER               0x8268
#define GL_DEBUG_TYPE_PUSH_GROUP           0x8269
#define GL_DEBUG_TYPE_POP_GROUP            0x826A
#define GL_DEBUG_SEVERITY_NOTIFICATION     0x826B
#define GL_PROGRAM                         0x82E2
#define GL_DEBUG_OUTPUT                    0x92E0
#define GL_SHADER_STORAGE_BUFFER           0x90D2
// OpenGL 4.4
#define GL_MAP_PERSISTENT_BIT              0x0040
#define GL_MAP_COHERENT_BIT                0x0080
// OpenGL 4.5
#define GL_NEGATIVE_ONE_TO_ONE             0x935E
#define GL_ZERO_TO_ONE                     0x935F
#define GL_CLIP_ORIGIN                     0x935C
#define GL_CLIP_DEPTH_MODE                 0x935D

// ### FUNCTIONS, BY THE VERSION THAT THEY CAME WITH ###

// X(what it returns, its name without gl, its parameters)
#define MD_GL_FUNCTIONS(X) \
    /* OpenGL 1.0 */ \
    X(void, CullFace, (GLenum mode)) \
    X(void, FrontFace, (GLenum mode)) \
    X(void, Scissor, (GLint x, GLint y, GLsizei width, GLsizei height)) \
    X(void, TexParameterfv, (GLenum target, GLenum pname, const GLfloat* params)) \
    X(void, TexParameteri, (GLenum target, GLenum pname, GLint param)) \
    X(void, TexImage2D, (GLenum target, GLint level, GLint internalformat, GLsizei width, GLsizei height, GLint border, GLenum format, GLenum type, const void* pixels)) \
    X(void, DrawBuffer, (GLenum buf)) \
    X(void, Clear, (GLbitfield mask)) \
    X(void, ClearColor, (GLfloat red, GLfloat green, GLfloat blue, GLfloat alpha)) \
    X(void, ClearDepth, (GLdouble depth)) \
    X(void, ColorMask, (GLboolean red, GLboolean green, GLboolean blue, GLboolean alpha)) \
    X(void, DepthMask, (GLboolean flag)) \
    X(void, Disable, (GLenum cap)) \
    X(void, Enable, (GLenum cap)) \
    X(void, Finish, (void)) \
    X(void, Flush, (void)) \
    X(void, BlendFunc, (GLenum sfactor, GLenum dfactor)) \
    X(void, DepthFunc, (GLenum func)) \
    X(void, PixelStorei, (GLenum pname, GLint param)) \
    X(void, ReadBuffer, (GLenum src)) \
    X(void, ReadPixels, (GLint x, GLint y, GLsizei width, GLsizei height, GLenum format, GLenum type, void* pixels)) \
    X(void, GetBooleanv, (GLenum pname, GLboolean* data)) \
    X(void, GetDoublev, (GLenum pname, GLdouble* data)) \
    X(GLenum, GetError, (void)) \
    X(void, GetFloatv, (GLenum pname, GLfloat* data)) \
    X(void, GetIntegerv, (GLenum pname, GLint* data)) \
    X(const GLubyte *, GetString, (GLenum name)) \
    X(void, GetTexImage, (GLenum target, GLint level, GLenum format, GLenum type, void* pixels)) \
    X(void, GetTexLevelParameteriv, (GLenum target, GLint level, GLenum pname, GLint* params)) \
    X(GLboolean, IsEnabled, (GLenum cap)) \
    X(void, Viewport, (GLint x, GLint y, GLsizei width, GLsizei height)) \
    /* OpenGL 1.1 */ \
    X(void, DrawArrays, (GLenum mode, GLint first, GLsizei count)) \
    X(void, DrawElements, (GLenum mode, GLsizei count, GLenum type, const void* indices)) \
    X(void, TexSubImage1D, (GLenum target, GLint level, GLint xoffset, GLsizei width, GLenum format, GLenum type, const void* pixels)) \
    X(void, TexSubImage2D, (GLenum target, GLint level, GLint xoffset, GLint yoffset, GLsizei width, GLsizei height, GLenum format, GLenum type, const void* pixels)) \
    X(void, BindTexture, (GLenum target, GLuint texture)) \
    X(void, DeleteTextures, (GLsizei n, const GLuint* textures)) \
    X(void, GenTextures, (GLsizei n, GLuint* textures)) \
    X(GLboolean, IsTexture, (GLuint texture)) \
    /* OpenGL 1.2 */ \
    X(void, TexImage3D, (GLenum target, GLint level, GLint internalformat, GLsizei width, GLsizei height, GLsizei depth, GLint border, GLenum format, GLenum type, const void* pixels)) \
    X(void, TexSubImage3D, (GLenum target, GLint level, GLint xoffset, GLint yoffset, GLint zoffset, GLsizei width, GLsizei height, GLsizei depth, GLenum format, GLenum type, const void* pixels)) \
    /* OpenGL 1.3 */ \
    X(void, ActiveTexture, (GLenum texture)) \
    /* OpenGL 1.4 */ \
    X(void, BlendFuncSeparate, (GLenum sfactorRGB, GLenum dfactorRGB, GLenum sfactorAlpha, GLenum dfactorAlpha)) \
    X(void, BlendColor, (GLfloat red, GLfloat green, GLfloat blue, GLfloat alpha)) \
    X(void, BlendEquation, (GLenum mode)) \
    /* OpenGL 1.5 */ \
    X(void, GenQueries, (GLsizei n, GLuint* ids)) \
    X(void, DeleteQueries, (GLsizei n, const GLuint* ids)) \
    X(void, BeginQuery, (GLenum target, GLuint id)) \
    X(void, EndQuery, (GLenum target)) \
    X(void, GetQueryObjectiv, (GLuint id, GLenum pname, GLint* params)) \
    X(void, BindBuffer, (GLenum target, GLuint buffer)) \
    X(void, DeleteBuffers, (GLsizei n, const GLuint* buffers)) \
    X(void, GenBuffers, (GLsizei n, GLuint* buffers)) \
    X(void, BufferData, (GLenum target, GLsizeiptr size, const void* data, GLenum usage)) \
    X(void, BufferSubData, (GLenum target, GLintptr offset, GLsizeiptr size, const void* data)) \
    X(void, GetBufferSubData, (GLenum target, GLintptr offset, GLsizeiptr size, void* data)) \
    X(GLboolean, UnmapBuffer, (GLenum target)) \
    /* OpenGL 2.0 */ \
    X(void, BlendEquationSeparate, (GLenum modeRGB, GLenum modeAlpha)) \
    X(void, DrawBuffers, (GLsizei n, const GLenum* bufs)) \
    X(void, AttachShader, (GLuint program, GLuint shader)) \
    X(void, CompileShader, (GLuint shader)) \
    X(GLuint, CreateProgram, (void)) \
    X(GLuint, CreateShader, (GLenum type)) \
    X(void, DeleteProgram, (GLuint program)) \
    X(void, DeleteShader, (GLuint shader)) \
    X(void, DetachShader, (GLuint program, GLuint shader)) \
    X(void, DisableVertexAttribArray, (GLuint index)) \
    X(void, EnableVertexAttribArray, (GLuint index)) \
    X(void, GetProgramiv, (GLuint program, GLenum pname, GLint* params)) \
    X(void, GetProgramInfoLog, (GLuint program, GLsizei bufSize, GLsizei* length, GLchar* infoLog)) \
    X(void, GetShaderiv, (GLuint shader, GLenum pname, GLint* params)) \
    X(void, GetShaderInfoLog, (GLuint shader, GLsizei bufSize, GLsizei* length, GLchar* infoLog)) \
    X(GLint, GetUniformLocation, (GLuint program, const GLchar* name)) \
    X(void, LinkProgram, (GLuint program)) \
    X(void, ShaderSource, (GLuint shader, GLsizei count, const GLchar* const* string, const GLint* length)) \
    X(void, UseProgram, (GLuint program)) \
    X(void, Uniform1f, (GLint location, GLfloat v0)) \
    X(void, Uniform2f, (GLint location, GLfloat v0, GLfloat v1)) \
    X(void, Uniform3f, (GLint location, GLfloat v0, GLfloat v1, GLfloat v2)) \
    X(void, Uniform4f, (GLint location, GLfloat v0, GLfloat v1, GLfloat v2, GLfloat v3)) \
    X(void, Uniform1i, (GLint location, GLint v0)) \
    X(void, Uniform2i, (GLint location, GLint v0, GLint v1)) \
    X(void, Uniform3i, (GLint location, GLint v0, GLint v1, GLint v2)) \
    X(void, Uniform1fv, (GLint location, GLsizei count, const GLfloat* value)) \
    X(void, Uniform2fv, (GLint location, GLsizei count, const GLfloat* value)) \
    X(void, Uniform3fv, (GLint location, GLsizei count, const GLfloat* value)) \
    X(void, Uniform4fv, (GLint location, GLsizei count, const GLfloat* value)) \
    X(void, Uniform3iv, (GLint location, GLsizei count, const GLint* value)) \
    X(void, UniformMatrix3fv, (GLint location, GLsizei count, GLboolean transpose, const GLfloat* value)) \
    X(void, UniformMatrix4fv, (GLint location, GLsizei count, GLboolean transpose, const GLfloat* value)) \
    X(void, VertexAttrib1f, (GLuint index, GLfloat x)) \
    X(void, VertexAttrib3f, (GLuint index, GLfloat x, GLfloat y, GLfloat z)) \
    X(void, VertexAttribPointer, (GLuint index, GLint size, GLenum type, GLboolean normalized, GLsizei stride, const void* pointer)) \
    /* OpenGL 3.0 */ \
    X(void, Enablei, (GLenum target, GLuint index)) \
    X(void, BeginTransformFeedback, (GLenum primitiveMode)) \
    X(void, EndTransformFeedback, (void)) \
    X(void, BindBufferRange, (GLenum target, GLuint index, GLuint buffer, GLintptr offset, GLsizeiptr size)) \
    X(void, BindBufferBase, (GLenum target, GLuint index, GLuint buffer)) \
    X(void, TransformFeedbackVaryings, (GLuint program, GLsizei count, const GLchar* const* varyings, GLenum bufferMode)) \
    X(void, GetTransformFeedbackVarying, (GLuint program, GLuint index, GLsizei bufSize, GLsizei* length, GLsizei* size, GLenum* type, GLchar* name)) \
    X(void, Uniform1ui, (GLint location, GLuint v0)) \
    X(void, Uniform2ui, (GLint location, GLuint v0, GLuint v1)) \
    X(void, Uniform4ui, (GLint location, GLuint v0, GLuint v1, GLuint v2, GLuint v3)) \
    X(void, ClearBufferuiv, (GLenum buffer, GLint drawbuffer, const GLuint* value)) \
    X(void, ClearBufferfv, (GLenum buffer, GLint drawbuffer, const GLfloat* value)) \
    X(const GLubyte *, GetStringi, (GLenum name, GLuint index)) \
    X(void, BindFramebuffer, (GLenum target, GLuint framebuffer)) \
    X(void, DeleteFramebuffers, (GLsizei n, const GLuint* framebuffers)) \
    X(void, GenFramebuffers, (GLsizei n, GLuint* framebuffers)) \
    X(GLenum, CheckFramebufferStatus, (GLenum target)) \
    X(void, FramebufferTexture2D, (GLenum target, GLenum attachment, GLenum textarget, GLuint texture, GLint level)) \
    X(void, GenerateMipmap, (GLenum target)) \
    X(void, FramebufferTextureLayer, (GLenum target, GLenum attachment, GLuint texture, GLint level, GLint layer)) \
    X(void *, MapBufferRange, (GLenum target, GLintptr offset, GLsizeiptr length, GLbitfield access)) \
    X(void, BindVertexArray, (GLuint array)) \
    X(void, DeleteVertexArrays, (GLsizei n, const GLuint* arrays)) \
    X(void, GenVertexArrays, (GLsizei n, GLuint* arrays)) \
    /* OpenGL 3.1 */ \
    X(void, DrawArraysInstanced, (GLenum mode, GLint first, GLsizei count, GLsizei instancecount)) \
    X(void, DrawElementsInstanced, (GLenum mode, GLsizei count, GLenum type, const void* indices, GLsizei instancecount)) \
    X(void, TexBuffer, (GLenum target, GLenum internalformat, GLuint buffer)) \
    X(GLuint, GetUniformBlockIndex, (GLuint program, const GLchar* uniformBlockName)) \
    X(void, UniformBlockBinding, (GLuint program, GLuint uniformBlockIndex, GLuint uniformBlockBinding)) \
    /* OpenGL 3.2 */ \
    X(GLsync, FenceSync, (GLenum condition, GLbitfield flags)) \
    X(void, DeleteSync, (GLsync sync)) \
    X(GLenum, ClientWaitSync, (GLsync sync, GLbitfield flags, GLuint64 timeout)) \
    /* OpenGL 3.3 */ \
    X(void, GetQueryObjectui64v, (GLuint id, GLenum pname, GLuint64* params)) \
    X(void, VertexAttribDivisor, (GLuint index, GLuint divisor)) \
    /* OpenGL 4.0 */ \
    X(void, BlendEquationi, (GLuint buf, GLenum mode)) \
    X(void, BlendFunci, (GLuint buf, GLenum src, GLenum dst)) \
    X(void, PatchParameteri, (GLenum pname, GLint value)) \
    /* OpenGL 4.2 */ \
    X(void, BindImageTexture, (GLuint unit, GLuint texture, GLint level, GLboolean layered, GLint layer, GLenum access, GLenum format)) \
    X(void, MemoryBarrier, (GLbitfield barriers)) \
    X(void, TexStorage1D, (GLenum target, GLsizei levels, GLenum internalformat, GLsizei width)) \
    X(void, TexStorage2D, (GLenum target, GLsizei levels, GLenum internalformat, GLsizei width, GLsizei height)) \
    X(void, TexStorage3D, (GLenum target, GLsizei levels, GLenum internalformat, GLsizei width, GLsizei height, GLsizei depth)) \
    /* OpenGL 4.3 */ \
    X(void, DispatchCompute, (GLuint num_groups_x, GLuint num_groups_y, GLuint num_groups_z)) \
    X(void, DebugMessageControl, (GLenum source, GLenum type, GLenum severity, GLsizei count, const GLuint* ids, GLboolean enabled)) \
    X(void, DebugMessageCallback, (GLDEBUGPROC callback, const void* userParam)) \
    X(void, PushDebugGroup, (GLenum source, GLuint id, GLsizei length, const GLchar* message)) \
    X(void, PopDebugGroup, (void)) \
    X(void, ObjectLabel, (GLenum identifier, GLuint name, GLsizei length, const GLchar* label)) \
    /* OpenGL 4.4 */ \
    X(void, BufferStorage, (GLenum target, GLsizeiptr size, const void* data, GLbitfield flags)) \
    X(void, ClearTexImage, (GLuint texture, GLint level, GLenum format, GLenum type, const void* data)) \
    /* OpenGL 4.5 */ \
    X(void, ClipControl, (GLenum origin, GLenum depth))

typedef struct md_gl_api_t {
#define X(ret, name, params) ret (MD_GL_CALL *name) params;
    MD_GL_FUNCTIONS(X)
#undef X
} md_gl_api_t;

extern md_gl_api_t md_gl_api;

#ifdef __cplusplus
}
#endif

#define glCullFace                    md_gl_api.CullFace
#define glFrontFace                   md_gl_api.FrontFace
#define glScissor                     md_gl_api.Scissor
#define glTexParameterfv              md_gl_api.TexParameterfv
#define glTexParameteri               md_gl_api.TexParameteri
#define glTexImage2D                  md_gl_api.TexImage2D
#define glDrawBuffer                  md_gl_api.DrawBuffer
#define glClear                       md_gl_api.Clear
#define glClearColor                  md_gl_api.ClearColor
#define glClearDepth                  md_gl_api.ClearDepth
#define glColorMask                   md_gl_api.ColorMask
#define glDepthMask                   md_gl_api.DepthMask
#define glDisable                     md_gl_api.Disable
#define glEnable                      md_gl_api.Enable
#define glFinish                      md_gl_api.Finish
#define glFlush                       md_gl_api.Flush
#define glBlendFunc                   md_gl_api.BlendFunc
#define glDepthFunc                   md_gl_api.DepthFunc
#define glPixelStorei                 md_gl_api.PixelStorei
#define glReadBuffer                  md_gl_api.ReadBuffer
#define glReadPixels                  md_gl_api.ReadPixels
#define glGetBooleanv                 md_gl_api.GetBooleanv
#define glGetDoublev                  md_gl_api.GetDoublev
#define glGetError                    md_gl_api.GetError
#define glGetFloatv                   md_gl_api.GetFloatv
#define glGetIntegerv                 md_gl_api.GetIntegerv
#define glGetString                   md_gl_api.GetString
#define glGetTexImage                 md_gl_api.GetTexImage
#define glGetTexLevelParameteriv      md_gl_api.GetTexLevelParameteriv
#define glIsEnabled                   md_gl_api.IsEnabled
#define glViewport                    md_gl_api.Viewport
#define glDrawArrays                  md_gl_api.DrawArrays
#define glDrawElements                md_gl_api.DrawElements
#define glTexSubImage1D               md_gl_api.TexSubImage1D
#define glTexSubImage2D               md_gl_api.TexSubImage2D
#define glBindTexture                 md_gl_api.BindTexture
#define glDeleteTextures              md_gl_api.DeleteTextures
#define glGenTextures                 md_gl_api.GenTextures
#define glIsTexture                   md_gl_api.IsTexture
#define glTexImage3D                  md_gl_api.TexImage3D
#define glTexSubImage3D               md_gl_api.TexSubImage3D
#define glActiveTexture               md_gl_api.ActiveTexture
#define glBlendFuncSeparate           md_gl_api.BlendFuncSeparate
#define glBlendColor                  md_gl_api.BlendColor
#define glBlendEquation               md_gl_api.BlendEquation
#define glGenQueries                  md_gl_api.GenQueries
#define glDeleteQueries               md_gl_api.DeleteQueries
#define glBeginQuery                  md_gl_api.BeginQuery
#define glEndQuery                    md_gl_api.EndQuery
#define glGetQueryObjectiv            md_gl_api.GetQueryObjectiv
#define glBindBuffer                  md_gl_api.BindBuffer
#define glDeleteBuffers               md_gl_api.DeleteBuffers
#define glGenBuffers                  md_gl_api.GenBuffers
#define glBufferData                  md_gl_api.BufferData
#define glBufferSubData               md_gl_api.BufferSubData
#define glGetBufferSubData            md_gl_api.GetBufferSubData
#define glUnmapBuffer                 md_gl_api.UnmapBuffer
#define glBlendEquationSeparate       md_gl_api.BlendEquationSeparate
#define glDrawBuffers                 md_gl_api.DrawBuffers
#define glAttachShader                md_gl_api.AttachShader
#define glCompileShader               md_gl_api.CompileShader
#define glCreateProgram               md_gl_api.CreateProgram
#define glCreateShader                md_gl_api.CreateShader
#define glDeleteProgram               md_gl_api.DeleteProgram
#define glDeleteShader                md_gl_api.DeleteShader
#define glDetachShader                md_gl_api.DetachShader
#define glDisableVertexAttribArray    md_gl_api.DisableVertexAttribArray
#define glEnableVertexAttribArray     md_gl_api.EnableVertexAttribArray
#define glGetProgramiv                md_gl_api.GetProgramiv
#define glGetProgramInfoLog           md_gl_api.GetProgramInfoLog
#define glGetShaderiv                 md_gl_api.GetShaderiv
#define glGetShaderInfoLog            md_gl_api.GetShaderInfoLog
#define glGetUniformLocation          md_gl_api.GetUniformLocation
#define glLinkProgram                 md_gl_api.LinkProgram
#define glShaderSource                md_gl_api.ShaderSource
#define glUseProgram                  md_gl_api.UseProgram
#define glUniform1f                   md_gl_api.Uniform1f
#define glUniform2f                   md_gl_api.Uniform2f
#define glUniform3f                   md_gl_api.Uniform3f
#define glUniform4f                   md_gl_api.Uniform4f
#define glUniform1i                   md_gl_api.Uniform1i
#define glUniform2i                   md_gl_api.Uniform2i
#define glUniform3i                   md_gl_api.Uniform3i
#define glUniform1fv                  md_gl_api.Uniform1fv
#define glUniform2fv                  md_gl_api.Uniform2fv
#define glUniform3fv                  md_gl_api.Uniform3fv
#define glUniform4fv                  md_gl_api.Uniform4fv
#define glUniform3iv                  md_gl_api.Uniform3iv
#define glUniformMatrix3fv            md_gl_api.UniformMatrix3fv
#define glUniformMatrix4fv            md_gl_api.UniformMatrix4fv
#define glVertexAttrib1f              md_gl_api.VertexAttrib1f
#define glVertexAttrib3f              md_gl_api.VertexAttrib3f
#define glVertexAttribPointer         md_gl_api.VertexAttribPointer
#define glEnablei                     md_gl_api.Enablei
#define glBeginTransformFeedback      md_gl_api.BeginTransformFeedback
#define glEndTransformFeedback        md_gl_api.EndTransformFeedback
#define glBindBufferRange             md_gl_api.BindBufferRange
#define glBindBufferBase              md_gl_api.BindBufferBase
#define glTransformFeedbackVaryings   md_gl_api.TransformFeedbackVaryings
#define glGetTransformFeedbackVarying md_gl_api.GetTransformFeedbackVarying
#define glUniform1ui                  md_gl_api.Uniform1ui
#define glUniform2ui                  md_gl_api.Uniform2ui
#define glUniform4ui                  md_gl_api.Uniform4ui
#define glClearBufferuiv              md_gl_api.ClearBufferuiv
#define glClearBufferfv               md_gl_api.ClearBufferfv
#define glGetStringi                  md_gl_api.GetStringi
#define glBindFramebuffer             md_gl_api.BindFramebuffer
#define glDeleteFramebuffers          md_gl_api.DeleteFramebuffers
#define glGenFramebuffers             md_gl_api.GenFramebuffers
#define glCheckFramebufferStatus      md_gl_api.CheckFramebufferStatus
#define glFramebufferTexture2D        md_gl_api.FramebufferTexture2D
#define glGenerateMipmap              md_gl_api.GenerateMipmap
#define glFramebufferTextureLayer     md_gl_api.FramebufferTextureLayer
#define glMapBufferRange              md_gl_api.MapBufferRange
#define glBindVertexArray             md_gl_api.BindVertexArray
#define glDeleteVertexArrays          md_gl_api.DeleteVertexArrays
#define glGenVertexArrays             md_gl_api.GenVertexArrays
#define glDrawArraysInstanced         md_gl_api.DrawArraysInstanced
#define glDrawElementsInstanced       md_gl_api.DrawElementsInstanced
#define glTexBuffer                   md_gl_api.TexBuffer
#define glGetUniformBlockIndex        md_gl_api.GetUniformBlockIndex
#define glUniformBlockBinding         md_gl_api.UniformBlockBinding
#define glFenceSync                   md_gl_api.FenceSync
#define glDeleteSync                  md_gl_api.DeleteSync
#define glClientWaitSync              md_gl_api.ClientWaitSync
#define glGetQueryObjectui64v         md_gl_api.GetQueryObjectui64v
#define glVertexAttribDivisor         md_gl_api.VertexAttribDivisor
#define glBlendEquationi              md_gl_api.BlendEquationi
#define glBlendFunci                  md_gl_api.BlendFunci
#define glPatchParameteri             md_gl_api.PatchParameteri
#define glBindImageTexture            md_gl_api.BindImageTexture
#define glMemoryBarrier               md_gl_api.MemoryBarrier
#define glTexStorage1D                md_gl_api.TexStorage1D
#define glTexStorage2D                md_gl_api.TexStorage2D
#define glTexStorage3D                md_gl_api.TexStorage3D
#define glDispatchCompute             md_gl_api.DispatchCompute
#define glDebugMessageControl         md_gl_api.DebugMessageControl
#define glDebugMessageCallback        md_gl_api.DebugMessageCallback
#define glPushDebugGroup              md_gl_api.PushDebugGroup
#define glPopDebugGroup               md_gl_api.PopDebugGroup
#define glObjectLabel                 md_gl_api.ObjectLabel
#define glBufferStorage               md_gl_api.BufferStorage
#define glClearTexImage               md_gl_api.ClearTexImage
#define glClipControl                 md_gl_api.ClipControl
