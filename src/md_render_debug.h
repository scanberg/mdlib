/*
md_render_debug.h

Not part of the API: the switches md_render and md_render_mol keep for
measuring and testing (md_render_bench, the unit tests). None changes the
image but where it says so; most change only what it costs. Settings are
global unless they take a view.
*/

#ifndef MD_RENDER_DEBUG_H
#define MD_RENDER_DEBUG_H

#include <md_render.h>
#include <md_render_mol.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---- md_render ---------------------------------------------------------------- */

/* A view's raster: without occlusion culling, without the compute raster,
   and the compute raster up to small_pixels across (0: the device's
   default, md_render.c's small_pixels_for); the K-buffer by its two-pass fallback (32-bit
   atomics) where the device has the one-pass way (the same layers). The
   next draw of the view rasterises. */
enum {
    MD_RENDER_DEBUG_NO_OCCLUSION     = 1u << 0,
    MD_RENDER_DEBUG_NO_COMPUTE_RASTER = 1u << 1,
    MD_RENDER_DEBUG_KBUFFER_SPLIT    = 1u << 2,
    MD_RENDER_DEBUG_NO_SPLINE_TUBES  = 1u << 3,     /* spline parts in the hardware raster at any size: the exact sweep,
                                                       never the compute raster's round tube (spline_tube_radius) */
    MD_RENDER_DEBUG_TRIANGLES_UNSHARED = 1u << 4,   /* three vertices a triangle, as without SV_PrimitiveID in fragments
                                                       (meshlets always are: meshlet_vs) */
};
void md_render_debug_view(md_render_view_t view, uint32_t options, float small_pixels);
/* The compute raster's boundary the view uses: small_pixels, or the device's default */
float md_render_debug_small_px(md_render_view_t view);

/* Meshlets (md_render_meshlets_t) up to this many pixels across where they are nearest go to the compute raster;
   0: none (all in hardware), at most 64, < 0 the default (32). From the next raster. */
void md_render_debug_meshlet_px(float px);

/* Occlusion: the extent under which elements are not tested one by one
   (md_render.c says how it was chosen) */
void md_render_debug_occlusion(float min_px);
/* Rasters an element or cluster found occluded stays in the visible set (1..14; 8) */
void md_render_debug_visible_keep(uint32_t rasters);
/* The roots' cull: an instanced batch's instances culled whole before their clusters (on by default; off: every
   cluster tested itself, as before it). From the next draw. */
void md_render_debug_root_cull(bool on);
/* Pieces per box of a spline part in the hardware raster (above 16: the
   device's), and phase 1's spline boxes in this many buckets of depth,
   nearest first (0: the cull's order) */
void md_render_debug_spline_group(uint32_t pieces);
void md_render_debug_spline_order(uint32_t buckets);
/* Splines' control points subsampled, by strides of 2, 4 or 8 per cluster, where
   the kept ones lie under this many pixels apart; the rest dropped before their
   parts are made (md_render.slang, spl_kept). On by default (8 px); 0 off, < 0
   the default */
void md_render_debug_spline_stride(float px);
/* Wrong pictures, for what parts cost alone, or'ed: 1 the spline and
   polygon fragments skip their hit and keep the proxy's depth (what the
   vertex stage and the fill cost); the compute raster 2 draws no pixels (its
   elements culled, tested and set up), 4 tests its pixels but writes none
   (no atomics), 8 does nothing of raster_clusters' in phase 2 (the retests
   and the new), 16 leaves out the splines' blend toward their next stride
   (spl_ctl_pos: a pop where a cluster's stride changes) */
void md_render_debug_raster_probe(uint32_t mode);
/* Every cull list sized from this many entries up (as its counts ask), in
   place of the worst case below a floor of the target's pixels: their
   overflow, on small scenes. 0: the default. */
void md_render_debug_list_floor(uint32_t entries);
/* Every cull list at most this many bytes (0: md_render's own ceiling): to
   test what happens past a list's most on a small scene */
void md_render_debug_list_ceiling(uint64_t bytes);
/* Called with each pass's name as it is recorded */
void md_render_debug_pass_hook(void (*hook)(void* user, const char* pass), void* user);
bool md_render_debug_kernel_info(md_render_ctx_t r, uint32_t i, const char** name, md_gpu_kernel_info_t* info);
bool md_render_debug_pipeline_info(md_render_ctx_t r, uint32_t i, const char** name, md_gpu_pipeline_info_t* info);

/* ---- md_render_mol ------------------------------------------------------------ */

void md_render_mol_debug_prefetch(uint32_t windows_ahead);
void md_render_mol_debug_write(uint32_t leave_out);
void md_render_mol_debug_frame_groups(uint32_t groups);
bool md_render_mol_debug_kernel_info(md_render_mol_ctx_t r, uint32_t i, const char** name, md_gpu_kernel_info_t* info);

#ifdef __cplusplus
}
#endif

#endif /* MD_RENDER_DEBUG_H */
