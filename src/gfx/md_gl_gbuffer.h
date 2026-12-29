#pragma once

//  MD GL - Molecule Dynamics GL
//  Copyright 2020 Robin Skånberg
//
//  LICENSE: see license file

// What a scene is drawn into (md_gl.h) before it is an image (md_gl_post.h). OpenGL 4.1 core.
//
//   md_gl_gbuffer_t gbuffer = {0};
//   md_gl_gbuffer_resize(&gbuffer, width, height);
//   md_gl_gbuffer_begin(&gbuffer);
//   md_gl_draw(...);
//
// Plain structs of GL names, owned by whoever holds them: {0} is none, and anything may be drawn into them or read from them.

#include <stdint.h>
#include <stdbool.h>

#include <core/md_str.h>

#ifdef __cplusplus
extern "C" {
#endif

// ### CAMERA ###
//
// What the scene is seen with, by the draws and by the post-processing alike. Column major float[16].

typedef struct md_gl_camera_t {
    const float* view;          // World to view
    const float* proj;          // View to clip: perspective or orthographic, off center by the jitter
    const float* prev_view;     // Those of the previous frame, for what moves. NULL: the same
    const float* prev_proj;
} md_gl_camera_t;

// ### G-BUFFER ###

// The color attachments of its framebuffer, which are the locations of the outputs of a fragment shader too: but that the color
// goes to the overlay while that is bound
enum {
    MD_GL_GBUFFER_COLOR = 0,
    MD_GL_GBUFFER_NORMAL,
    MD_GL_GBUFFER_VELOCITY,
    MD_GL_GBUFFER_PICK,
    MD_GL_GBUFFER_OVERLAY,
};

typedef struct md_gl_gbuffer_t {
    int width, height;
    uint32_t fbo;

    // The nearest surface
    uint32_t depth;         // DEPTH_COMPONENT32F. Reversed: 1 at the near plane, 0 at the far plane and where nothing is, for the
                            //          relative precision to be the same at all distances
    uint32_t color;         // RGBA8.   Alpha 0: nothing there, 1/255: shown as it is, not lit
    uint32_t normal;        // RG16.    In view space, as a spheremap: n.xy / sqrt(8 n.z + 8) + 0.5
    uint32_t velocity;      // RG16F.   The displacement since the last frame as a fraction of the view, without that of the jitter
    uint32_t pick;          // R32UI.   UINT32_MAX: nothing

    // Over the surfaces, both premultiplied by their alpha
    uint32_t overlay;       // RGBA8.   Display colors, blended over the image as it is shown: lines, shapes, text
    uint32_t radiance;      // RGBA16F. Linear radiance, blended over the scene before it is: translucent surfaces. Not part of the
                            //          framebuffer, and only there once it was asked for (md_gl_gbuffer_radiance)
    uint32_t radiance_depth;// RG16F.   How far away that is: alpha / the distance along the view axis, and alpha. Blended with its
                            //          alpha as it is, for the mean of what is seen. Likewise (md_gl_gbuffer_radiance_depth)
} md_gl_gbuffer_t;

// Of another size than it is: made anew, of nothing. False if the framebuffer is not complete, which is logged
bool md_gl_gbuffer_resize(md_gl_gbuffer_t* gbuffer, int width, int height);
void md_gl_gbuffer_free(md_gl_gbuffer_t* gbuffer);

// Made the first time, and not cleared: that is up to who draws into it
uint32_t md_gl_gbuffer_radiance(md_gl_gbuffer_t* gbuffer);
uint32_t md_gl_gbuffer_radiance_depth(md_gl_gbuffer_t* gbuffer);

// For surfaces, all of the viewport: depth tested (GL_GREATER) and written, back faces culled, not blended. begin also clears it,
// but for the radiance
void md_gl_gbuffer_begin(const md_gl_gbuffer_t* gbuffer);
void md_gl_gbuffer_bind(const md_gl_gbuffer_t* gbuffer);
// For what goes over the image, in display colors with a straight alpha: blended in the order it is drawn, without depth nor
// culling. The velocity and the picking are those of what was drawn last.
void md_gl_gbuffer_bind_overlay(const md_gl_gbuffer_t* gbuffer);

// ### MARKS ###
//
// Where the points of a selection and of a highlight are (MD_GL_FLAG_SELECTED and MD_GL_FLAG_HIGHLIGHTED of md_gl.h), of the size of
// the image shown and without the jitter. They are drawn after the scene and put over the finished image (md_gl_post.h), so
// changing them changes nothing in it. Each fragment is marked as in view or behind the scene.

typedef struct md_gl_marks_t {
    int width, height;
    uint32_t fbo;
    uint32_t mask;          // RGBA8.   1 where the selection is in view (r), there at all (g), the highlight the same (b, a)
    uint32_t group;         // R8.      The group of the highlight in units of 1/255: 1 + the group, 8 more in view, 0 none
} md_gl_marks_t;

bool md_gl_marks_resize(md_gl_marks_t* marks, int width, int height);
void md_gl_marks_free(md_gl_marks_t* marks);

// Clears and binds them, all of the viewport, blended by the largest: neither the order nor the depth matter. The depth of the
// scene is bound to the texture unit MD_GL_MARKS_DEPTH_UNIT, which tells what is in view. end puts blending and depth testing
// back to what they are for surfaces.
void md_gl_marks_begin(const md_gl_marks_t* marks, const md_gl_gbuffer_t* scene);
void md_gl_marks_end(void);

#define MD_GL_MARKS_DEPTH_UNIT 15

// ### OUTPUT ###
//
// For a fragment shader of the caller's, a raycaster for example, which draws into the G-buffer as md_gl does. Goes after its
// version, and declares all it needs: the outputs, their uniforms, and what the shader calls,
//
//   void write_gbuffer(vec3 view_coord, vec3 view_vel, vec3 view_normal, vec4 color, uint pick);
//
// view_vel is the displacement since the previous frame. It has the uniform u_view_to_clip (mat4), for a shader which writes its
// depth: that of a point in clip space is z / w.
md_str_t md_gl_gbuffer_glsl(void);

// Sets those uniforms of the program, which has to be in use, for what it draws with this camera
void md_gl_gbuffer_set_uniforms(uint32_t program, const md_gl_camera_t* camera);

#ifdef __cplusplus
}
#endif
