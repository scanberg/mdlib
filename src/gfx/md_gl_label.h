#pragma once

//  MD GL - Molecule Dynamics GL
//  Copyright 2020 Robin Skånberg
//
//  LICENSE: see license file

// Draws labels (md_label.h) over an image. OpenGL 4.1 core.
//
//   md_gl_labels_t* ctx = md_gl_labels_create();
//   ...
//   md_gl_post_process(post, &input, &settings);     // or md_gl_post_present
//   md_gl_labels_draw(ctx, labels, count, &view, gbuffer.depth);
//
// Over the finished image, and so in no average over pixels or frames, sharp at whatever size the scene is drawn: other labels do not
// need another image. For an image without its background see md_gl_labels_draw.

#include <stdint.h>
#include <stddef.h>

#include <md_label.h>

#ifdef __cplusplus
extern "C" {
#endif

// The font and the program. NULL if that does not build, which is logged
typedef struct md_gl_labels_t md_gl_labels_t;

md_gl_labels_t* md_gl_labels_create(void);
void            md_gl_labels_destroy(md_gl_labels_t* ctx);

// Into the framebuffer bound, over the viewport, which is of the size of the view. The nearest one last, over the others.
//
// depth: that of the scene (md_gl_gbuffer_t), drawn with the matrices of the view and of any size. A label goes with how much of its point
// is in front of it (md_label_visibility). 0: none is hidden.
//
// The target gets colors premultiplied by their alpha, over what it has, and that alpha. So it is to be opaque, or premultiplied as well:
// one with a straight alpha (md_gl_post_present with matte_background) has the labels drawn into another one, cleared to 0, and put over it.
void md_gl_labels_draw(md_gl_labels_t* ctx, const md_label_t* labels, size_t count, const md_label_view_t* view, uint32_t depth);

#ifdef __cplusplus
}
#endif
