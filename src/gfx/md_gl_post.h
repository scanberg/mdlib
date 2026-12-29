#pragma once

//  MD GL - Molecule Dynamics GL
//  Copyright 2020 Robin Skånberg
//
//  LICENSE: see license file

// From a G-buffer (md_gl_gbuffer.h) to the image shown: ambient occlusion, shadows, shading, depth of field, the display
// transform, anti-aliasing. OpenGL 4.1 core.
//
//   md_gl_post_t* post = md_gl_post_create();
//   ...
//   // Into the framebuffer bound, over the viewport
//   md_gl_post_process(post, &(md_gl_post_input_t){ .gbuffer = &gbuffer, .camera = { .view = view, .proj = proj } }, &settings);
//
// Settings of {0} turn everything off, so only what is wanted is filled in.
//
// All it needs besides is in md_gl_post_t, which views of different sizes can share: it grows to the largest. It only has a history of the frames of one
// view, though: one of them can accumulate over frames (occlusion, TAA), others which do each want one of their own.

#include <stdint.h>
#include <stdbool.h>

#include <md_gl_gbuffer.h>
#include <md_light.h>

#include <core/md_vec.h>

#ifdef __cplusplus
extern "C" {
#endif

// ### SHADING ###

// How the colors are lit. The values of these enums are stored in files: new ones go at the end.
typedef enum md_gl_shading_mode_t {
    // A simplified Cook-Torrance model of the colors under directional lights and an environment of sky and ground, then
    // tone mapped
    MD_GL_SHADING_PHYSICAL = 0,
    // The colors as given where a surface faces the light, darkened away from it, with an optional white highlight. Shown
    // without a curve or exposure (the tone mapping is not used), so a color in full light appears as it was picked
    MD_GL_SHADING_BASIC,
    MD_GL_SHADING_COUNT
} md_gl_shading_mode_t;

// How the colors are read
typedef enum md_gl_colors_t {
    // As picked and seen: decoded to linear for the lighting. A color in full light shows as it was picked
    MD_GL_COLORS_SRGB = 0,
    // As the fraction of the light reflected per channel. Lighter and paler on screen than the swatch a picker shows (0.5
    // reflects half the light, which the display shows as 0.735)
    MD_GL_COLORS_LINEAR,
    MD_GL_COLORS_COUNT
} md_gl_colors_t;

typedef struct md_gl_shading_t {
    md_gl_shading_mode_t mode;
    md_gl_colors_t       colors;
    md_lighting_t lighting; // The first of the directional lights is the key light, the only one which casts shadows. Of more than
                            // MD_GL_MAX_LIGHTS the rest is left out. None: only the environment
    float light;            // The directional lights, times their irradiance
    float environment;      // The light from the surroundings, times its radiance:                               physical
    float ambient;          // The fraction of the color left on the side facing away from the light:              basic
    float specular;         // Of the white highlight, 0 for none:                                                 basic
    // Not lit, for a renderer which lights the colors itself by the normals of the G-buffer: the colors times how much of the
    // diffuse light of the lighting arrives, that is what the ambient occlusion and the shadow leave of it. The mode is not used
    bool unlit;
} md_gl_shading_t;

#define MD_GL_MAX_LIGHTS 4

// The usual lights of a mode, attached to the camera with this view (world to view, column major and rigid): a key light, written to
// key_light, which is to be there for as long as the lighting is, and an environment. Basic shading only uses the direction of the key
// light. The physical ones are scaled so that the diffuse reflection of a white surface facing the viewer is 1: the display
// transform at exposure 1 then shows a color on it close to as it was picked (with the neutral curve, within about 0.02 of
// reference white).
md_lighting_t md_gl_lighting(md_directional_light_t* key_light, md_gl_shading_mode_t mode, const float view[16]);

// ### DISPLAY TRANSFORM ###

typedef enum md_gl_curve_t {
    MD_GL_CURVE_NONE = 0,           // Clipped to the display
    MD_GL_CURVE_EXPOSURE_GAMMA,     // The same as none (exposure and gamma apply to every curve), kept for what is stored
    MD_GL_CURVE_FILMIC,             // John Hable's Uncharted 2 curve
    MD_GL_CURVE_ACES,               // Fitted ACES (RRT + ODT): contrast, but it shifts and desaturates colors
    MD_GL_CURVE_NEUTRAL,            // Khronos PBR Neutral: the colors as they are, only the highlights compressed
    MD_GL_CURVE_COUNT
} md_gl_curve_t;

// x = exposure * radiance, shown as curve(x) / curve(W), W the white point: 8, three stops above reference white (of the
// filmic curve its own, 5.6). Then the sRGB encoding raised to 2.2 / gamma: at 2.2 the sRGB curve itself.
typedef struct md_gl_tonemap_t {
    bool          enabled;          // Off: no curve, an exposure of 1 and a gamma of 2.2
    md_gl_curve_t curve;
    float         exposure;
    float         gamma;
} md_gl_tonemap_t;

// ### PROCESSING ###

typedef enum md_gl_ao_mode_t {
    MD_GL_AO_PERFORMANCE = 0,       // Point samples
    MD_GL_AO_QUALITY,               // Screen-space slices with a visibility bitmask
    MD_GL_AO_COUNT
} md_gl_ao_mode_t;

// The colors of the marks: [0] of the selection, [1] of the highlight. A tint where they are in view, a fill where they are
// behind something, and the outline of where they are at all, the alpha of each how much of it.
typedef struct md_gl_marks_style_t {
    md_float4_t visible[2];
    md_float4_t hidden[2];
    md_float4_t outline[2];
    md_float3_t groups[7];          // The highlight's group 0 has its colors, group k > 0 the color [k - 1] with their alphas
    float       highlight;          // How much of the highlight shows
    int         outline_step;       // Pixels between the taps that find the outline, which is about twice as wide. 0: 1
} md_gl_marks_style_t;

// What is kept of a view from one frame to the next: what the visibilities and the TAA have accumulated. Several views which take
// turns, as windows, eyes or the faces of a cube, need one each. It takes no memory of the GPU until one of the two is on
typedef struct md_gl_post_history_t md_gl_post_history_t;

md_gl_post_history_t* md_gl_post_history_create(void);
void                  md_gl_post_history_destroy(md_gl_post_history_t* history);

typedef struct md_gl_post_input_t {
    // Of the viewport's size, or smaller: it is then upscaled to it, by TAA where that is on. Its overlay is put over the scene
    const md_gl_gbuffer_t* gbuffer;
    md_gl_camera_t camera;          // It was drawn with. The views rigid. The far plane can be at infinity
    // Of this view. It is only used for a camera whose previous view and projection are those of the frame before in it. NULL: that
    // of md_gl_post_t, for where there is one view
    md_gl_post_history_t* history;
    // The part of the G-buffer with something in it, in pixels: only that is processed, and written to the target. Of no size: all of
    // it. It is not used with what looks further than the surfaces themselves: depth of field, FXAA, TAA, and upscaling
    struct { int x, y, width, height; } region;
    // Blended over the surfaces, of the size of the G-buffer: that of the G-buffer or another, 0 for none
    uint32_t radiance;
    // How far away that is (md_gl_gbuffer_radiance_depth), for the depth of field. 0: it stays sharp
    uint32_t radiance_depth;
    // The light at the surfaces as found elsewhere (ray traced), textures of the size of the G-buffer. Each takes the place of what
    // is found in screen space by a share from 0 to 1, so that it can come in as it converges. 0 for none
    struct {
        uint32_t light;             // RGB: the irradiance of all but the key light, over pi. A: its share, instead of the environment's
        uint32_t visibility;        // R: of the surroundings (ambient occlusion), G: of the key light (shadow). B and A: the share of each
    } traced;
    // Put over the finished image, of the size of the viewport, and how. NULL for none
    const md_gl_marks_t* marks;
    const md_gl_marks_style_t* marks_style;
} md_gl_post_input_t;

typedef struct md_gl_post_settings_t {
    // Shown as it is (sRGB), whatever the light and the curve: the scene is put over it by its coverage after the display
    // transform, so it is no part of the scene.
    md_float3_t     background;
    md_gl_shading_t shading;
    md_gl_tonemap_t tonemap;

    // What of the light does not arrive: that of the key light (shadow) and that of the surroundings (ambient occlusion). Either
    // can be on without the other. Both are found in screen space and have no scale: how far they reach is a fraction of the
    // viewport.
    struct {
        bool temporal;              // They accumulate over frames, else they have a fixed sample pattern
        int  view_height;           // That of the view they reach a fraction of, in pixels, where the image is not all of it but a part, or
                                    // goes past its edges. 0: that of the image
        struct {
            bool  enabled;          // How soft they are is up to the light (md_directional_light_t radius)
        } shadow;
        struct {
            bool  enabled;
            md_gl_ao_mode_t mode;
            float intensity;
        } ao;
    } occlusion;

    struct {
        bool  enabled;
        float focus_depth;          // Distance to the plane in focus along the view axis
        float aperture;             // The circle of confusion of what is at infinity, as a fraction of the height of the viewport
    } dof;

    bool fxaa;
    struct {
        bool  enabled;
        float feedback_min;         // How much of the history is kept, by how alike it is
        float feedback_max;
        float motion_blur;          // How much of the motion of a frame it is blurred by, 0 for none
    } taa;

    // The image is as it is made, to be presented later: without the marks and the dither to 8 bits (md_gl_post_present)
    bool keep;

    // For an image without the background, to be put over others: the alpha of the one kept has how much the scene hides of the
    // background, through all the averages over pixels and frames, and md_gl_post_present takes the background out. The target it is
    // kept in is to have 8 bits of alpha or more. Not through FXAA
    bool matte;

    // The light itself, for a renderer with a display transform of its own: linear radiance, premultiplied by how much the scene
    // covers, which is in alpha. Kept, and without the background, the tone mapping and the overlay. The target is to be of
    // floating point. Not through FXAA or TAA
    bool linear;
} md_gl_post_settings_t;

typedef struct md_gl_post_t md_gl_post_t;

md_gl_post_t* md_gl_post_create(void);
void          md_gl_post_destroy(md_gl_post_t* post);

// Into the framebuffer bound, over the viewport, with writes to its colors on
void md_gl_post_process(md_gl_post_t* post, const md_gl_post_input_t* input, const md_gl_post_settings_t* settings);

// An image which was kept (RGB10_A2, or RGBA16F with matte, of the size of the viewport) into the framebuffer bound, over the viewport: dithered to 8
// bits, with the marks in this style (NULL for none). For showing it again while nothing in it has changed.
// matte_background: NULL, or the background of an image made with `matte`, which is taken out of it: the target gets the colors of the
// scene and how much it covers (alpha, not premultiplied).
void md_gl_post_present(md_gl_post_t* post, uint32_t image, const md_gl_marks_t* marks, const md_gl_marks_style_t* style, const md_float3_t* matte_background);

#ifdef __cplusplus
}
#endif
