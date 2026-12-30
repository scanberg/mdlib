#pragma once

// What md_gl.c, md_gl_post.c and md_gl_surface.c have in common. Not part of either API.

#include <stdint.h>
#include <stdbool.h>

#include <core/md_str.h>
#include <core/md_vec.h>

#ifdef __cplusplus
extern "C" {
#endif

// The GLSL a resource is baked as (create_resources), without the zero it ends with
#define MD_GL_SRC(name) ((md_str_t){(const char*)name, name##_size - 1})

#define MD_GL_PROGRAM_MAX_SRC      8
#define MD_GL_PROGRAM_MAX_VARYINGS 12

// Each stage is the strings of it one after another, up to the first empty one: its defines, what is shared, its own. In front of
// them goes what is so for every shader, its version among it (prelude_gl41.glsl). An error names the string by its number, the
// prelude is 0.
typedef struct md_gl_program_desc_t {
    const char* name;                                   // For errors, and debuggers
    md_str_t    vert[MD_GL_PROGRAM_MAX_SRC];
    md_str_t    tesc[MD_GL_PROGRAM_MAX_SRC];            // The two of tessellation, for one which is drawn in patches. Not on WebGL2
    md_str_t    tese[MD_GL_PROGRAM_MAX_SRC];
    md_str_t    frag[MD_GL_PROGRAM_MAX_SRC];            // None for one which is only captured
    const char* varyings[MD_GL_PROGRAM_MAX_VARYINGS];   // Captured by transform feedback, interleaved
} md_gl_program_desc_t;

// 0 for one which does not compile or link, which is logged
uint32_t md_gl_program_create(const md_gl_program_desc_t* desc);

// How far a projection is off center, which is the jitter of the frame, as a fraction of the view
md_float2_t md_gl_jitter_uv(const md_float4x4_t* proj);

// The projection, with z / w the depth of the G-buffer: 1 at the near plane, 0 at the far plane
md_float4x4_t md_gl_reverse_depth(const md_float4x4_t* proj);

// Sections of a frame, for md_gl_set_profiler
void md_gl_section_push(const char* label);
void md_gl_section_pop(void);

#ifdef __cplusplus
}
#endif
