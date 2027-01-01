#pragma once

// What md_gl.c, md_gl_post.c, md_gl_surface.c and md_gl_volume.c have in common. Not part of either API.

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

// The bounds of the image of a sphere (sphere_bounds.glsl), for the vertex shaders which draw quads over spheres
md_str_t md_gl_sphere_bounds_glsl(void);
// The patches of a solvent excluded surface (ses_patch.glsl), for the shaders which ray cast them
md_str_t md_gl_ses_patch_glsl(void);

// How far a projection is off center, which is the jitter of the frame, as a fraction of the view
md_float2_t md_gl_jitter_uv(const md_float4x4_t* proj);

// The projection, with z / w the depth of the G-buffer: 1 at the near plane, 0 at the far plane
md_float4x4_t md_gl_reverse_depth(const md_float4x4_t* proj);

// How far in front of the eye its near plane is
float md_gl_near_plane(const md_float4x4_t* proj);

// The state of GL that the passes of a renderer change, for it to be put back after them. Not the textures bound
typedef struct md_gl_state_t {
    int32_t fbo, read_fbo;
    int32_t viewport[4];
    int32_t draw_buffer[8];
    int     draw_buffer_count;
    uint8_t depth_test, blend, cull_face, scissor_test, depth_mask;
    uint8_t color_mask[4];
    int32_t depth_func, front_face;
    int32_t blend_src_rgb, blend_dst_rgb, blend_src_alpha, blend_dst_alpha, blend_eq_rgb, blend_eq_alpha;
    int32_t program, vao, active_texture;
    float   clear_color[4];
    double  clear_depth;
} md_gl_state_t;

md_gl_state_t md_gl_state_save(void);
void md_gl_state_restore(const md_gl_state_t* state);

// To the unit, which is the active one after
void md_gl_bind_texture(int unit, uint32_t target, uint32_t texture);

// Sections of a frame, for md_gl_set_profiler
void md_gl_section_push(const char* label);
void md_gl_section_pop(void);

#ifdef __cplusplus
}
#endif
