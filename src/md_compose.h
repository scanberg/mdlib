/*
md_compose.h
The scene of a frame on md_gpu, from what md_render drew: the opaque surface
shaded under the ambient occlusion of its depth, and the transparent layers
(md_render_targets_t.layers) shaded and composited over it front to back,
into premultiplied linear radiance with the coverage in alpha (nothing
behind the scene: the background is the display's, md_post.h).

    md_render.h       surfaces: the opaque targets, the transparent layers
         |
    md_compose.h      surfaces (and, to come, volumes between them) -> radiance
         |
    md_post.h         radiance -> the image shown

The shading models are those of viamd's deferred compose pass
(compose_deferred.frag), with the same parameters, so that a transparent and
an opaque surface of one colour under one light look alike:
  PBR    a simplified Cook-Torrance (GGX, Smith-Schlick, Schlick Fresnel) of a
         dielectric whose albedo is the colour; a key light, and an
         environment of two uniform hemispheres split at the view's horizon
         (sky above, ground below; view-space y): exact diffuse irradiance,
         and specular through Karis' analytic split-sum fit. The occlusion
         takes the environment's diffuse light, and its specular light
         through Lagarde's specular occlusion
  BASIC  the colours as given, darkened away from the light to `ambient` of
         themselves along a wrapped Lambert, (0.5 + 0.5 N.L)^2, with a
         Blinn-Phong highlight blended toward white; the occlusion darkens
         all of it (the depth cue it is there)
No occlusion or shadow on transparent surfaces (below). An unlit surface
(md_render_color_t's unlit) is not shaded: its colour is its radiance, as a
white Lambertian surface's under the reference irradiance, without light,
occlusion or shadow.

THE AMBIENT OCCLUSION is one of viamd's two scale-free screen-space
estimators, at half resolution, from a mip chain of the linear depth that
keeps one real pixel per texel (a rotated grid), with samples spread
log-uniformly between 2 pixels and a tenth of the view's height:
  QUALITY      horizon based with a visibility bitmask (ssao_bitmask.frag):
               2 slices of 8 steps a side; each sample occludes the arc from
               its front to its front pushed back by twice its distance
               beside the point; 32 sectors of equal shares of the
               cosine-weighted hemisphere. A thin occluder hides only the
               arc it covers. Visibility^(ao / 5)
  PERFORMANCE  obscurance (ssao.frag): 16 point samples, each judged at its
               own scale (its falloff radius 2.5 times its distance).
               1 - ao x the obscurance
The pattern's 16 strata (the samples' turn and phase) are each drawn within,
not taken at their centres, so that they do not show as 16 fixed copies of an
edge where those are wider than the blur. Then, with a history
(md_compose_history_t), viamd's temporal filter (ssao_temporal.frag): the
4 x 4 pattern permuted, which phase goes with which turn changed, and the
draws within its strata new every frame (else the history converges to the
mean of 16 fixed pairs, bands in a soft shadow seen close), and each texel
averaged over it in its history (32 frames still, down to 4
moving a pixel a frame and more), reprojected by md_render's motion and taken
where it lies on the surface's tangent plane (no colour clamp); then a
separable bilateral blur over one period of the pattern. Without a history,
the pattern fixed and the blur over two periods. Then a joint bilateral
upsample. The blur and the upsample take a sample by its depth and its
normal: where atoms meet, their surfaces share the depth along the crease,
and depth alone carried the lit side of one into the shadowed crevice
beside it (a light seam along every contact).

THE SHADOWS of the key light are viamd's screen-space estimate
(shadows/screen_space.frag), from the same depth at half resolution and
through the same blur and upsample, applied to the key light as the
occlusion is to the environment's. The light is a disk of angular radius
light_radius: each pixel walks the line toward it on screen (20 steps,
log-uniform between a pixel and 0.3 of the view's height), a slice along the
light, where each depth sample occludes the arc from its front to its front
pushed back by its distance beside the point, and the union of the arcs is a
32-sector bitmask over a chord of the disk (drawn within 16 strata by the
4 x 4 pattern, averaged by the blur and the history): a thin occluder
shadows the part of the light it covers, which makes the penumbra. Only
what is on screen casts them, and of what lies behind the nearest surface
its thickness is a guess.
The opaque surface takes them; the transparent layers and the volumes
neither cast nor take them.

A transparent surface is a dielectric film of coverage a (its layer's
opacity), as viamd's isosurfaces were (isosurface.frag, isomesh.frag): of
what it is lit by it reflects a x diffuse + specular, so a clear surface
still shows its reflections, and lets through (1 - a)(1 - Fe), Fe the part
of the environment its specular lobe reflects (BASIC: a x its colour, and
1 - a). Front to back over what is behind them:
    C += T (a D + S);  T *= (1 - a)(1 - Fe)    (T: what is left, from 1)
and over the opaque surface of radiance R and coverage c (1, or 0 where
nothing was drawn) the result is (C + T c R, 1 - T (1 - c)).
*/
#ifndef MD_COMPOSE_H
#define MD_COMPOSE_H

#include <stdint.h>
#include <stdbool.h>
#include <core/md_gpu.h>
#include <md_render.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct md_compose* md_compose_ctx_t;

/* Kernels for one device. The occlusion's scratch is temp memory of the
   stream, for the call. */
md_compose_ctx_t md_compose_create(md_gpu_device_t device);
void             md_compose_destroy(md_compose_ctx_t compose);

typedef enum md_compose_shading_mode_t {
    MD_COMPOSE_SHADING_PBR = 0,
    MD_COMPOSE_SHADING_BASIC,
} md_compose_shading_mode_t;

/* View space throughout (the light's direction too) */
typedef struct md_compose_shading_t {
    md_compose_shading_mode_t mode;
    bool  linear_colors;           /* the surfaces' colours are linear reflectances,
                                      not sRGB                                       */
    float light_dir[3];            /* toward the key light (normalised here)        */
    float light_strength;          /* of the key light (both modes)                 */
    /* PBR */
    float dir_radiance[3];         /* the key light: irradiance at normal incidence */
    float sky_radiance[3];         /* the environment above the view's horizon      */
    float ground_radiance[3];      /* and below                                     */
    float roughness;               /* clamped to [0.04, 1]                          */
    float f0;                      /* 0.04: plastic                                 */
    /* BASIC */
    float ambient;
    float specular;
} md_compose_shading_t;

/* ---- Volumes ------------------------------------------------------------------
   A scalar field on a 3D texture over a box, seen along each pixel's ray in
   front of the opaque surface, front to back with the layers: wherever a
   layer lies along the ray, what is in front of it is composited first. Each
   volume, cut to its clip box and to the kept side of its planes:
     EMISSION   what it emits and absorbs, through its transfer function
                (direct volume rendering), unshaded: the colour map's colour
     ISOSURFACES where the ray crosses one of its isovalues, a film shaded as
                a layer is (its colour's alpha the coverage), the optical
                density of the surfaces the ray is inside of absorbing the
                light in between. INSIDE isosurface i: the field on the far
                side of its value from 0 (f >= v for v >= 0, f <= v for v < 0)
   Marched at a voxel of the finest volume the ray is in, half a voxel where
   one emits (as viamd's fast isosurfaces and its DVR), all of them together
   (overlapping volumes are sampled at the same points); the samples
   jittered by a pixel's hash (a temporal resolve after it averages them),
   each the emission's and where the crossings since the one before end: a
   fetch a step. A crossing found between two samples is refined on the
   trilinear field, so where it is does not depend on the sampling, but one
   the ray enters and leaves within a step is missed (as viamd's fast mode).
   Empty space is skipped: each call marks the blocks of 8^3 voxels where
   the field may take an isovalue or a value the transfer function gives
   opacity (a read of the field), and a ray steps over the others where it
   is in no volume that is not empty there.
   An isosurface's colour is its iso_colors' times, when given, the colour
   volume's there, or the colour map's at the colour field's value there,
   with isolines of that field: lines where it takes given values, as wide in
   pixels however the surface is turned (|f - v| / |its change per pixel|, the
   change from the field's gradient and ray differentials), the persistent
   ones dark on a light rim, the transient one (hover) light on a dark rim,
   opaque paint on the surface. Its normal is the normals volume's direction
   there when given (and not too short), else the field's gradient.
   To come: the exact intersection (cell by cell). */

#define MD_COMPOSE_MAX_VOLUMES 4
#define MD_COMPOSE_MAX_ISO     8
#define MD_COMPOSE_MAX_PLANES  8
#define MD_COMPOSE_MAX_ISOLINES 8

typedef struct md_compose_volume_t {
    md_gpu_texture_t field;        /* 3D, R32_FLOAT or R16_FLOAT, SAMPLED: values at
                                      the voxels' centres, filtered trilinearly; or
                                      RGBA32_FLOAT or RGBA16_FLOAT, several channels,
                                      mixed into the value by mix                    */
    float    mix[4];               /* the value: mix . (r, g, b, a), a channel 1 in
                                      its place, A less B 1 and -1; all 0: r. Volumes
                                      of one field, model, clip box and planes are
                                      sampled once a step along the ray, together   */
    float    model[16];            /* its texture space [0, 1]^3 to the world
                                      (column-major)                                 */
    float    clip_min[3];          /* the box drawn, in texture space: 0 and 1 all */
    float    clip_max[3];
    uint32_t plane_count;
    float    planes[MD_COMPOSE_MAX_PLANES][4]; /* texture space, n . x + d >= 0 kept */

    /* Emission (none without a transfer function) */
    md_gpu_texture_t transfer;     /* 2D, N x 1, RGBA8_UNORM, SAMPLED: sRGB colour,
                                      the opacity of a slab 1/150 of the box thick  */
    float    transfer_range[2];    /* the field's values at its first and last texel */

    /* The steps along a ray through it: per voxel of its field (the most of the
       volumes it passes through is taken); 0: two where it emits, one where it
       has isosurfaces alone. Each pixel's steps are jittered, the jitter another
       each frame: fewer steps are noise an average of frames removes, not bands */
    float    steps_per_voxel;

    /* Isosurfaces */
    uint32_t iso_count;
    float    iso_values[MD_COMPOSE_MAX_ISO];
    float    iso_colors[MD_COMPOSE_MAX_ISO][4];   /* a: coverage                    */
    float    iso_densities[MD_COMPOSE_MAX_ISO];   /* optical density inside it:
                                                     extinction per world unit      */
    /* Optional, over the same box (each at its own resolution) */
    md_gpu_texture_t color_volume; /* 3D RGBA8_UNORM: times the isosurfaces' colours */
    md_gpu_texture_t color_field;  /* 3D R32_FLOAT or R16_FLOAT: through color_map
                                      (2D, N x 1, RGBA8_UNORM) over color_range; not
                                      with a colour volume                          */
    md_gpu_texture_t color_map;
    float    color_range[2];
    uint32_t isoline_count;        /* of the colour field                           */
    float    isoline_values[MD_COMPOSE_MAX_ISOLINES];
    bool     isoline_hover;        /* the transient line, at isoline_hover_value    */
    float    isoline_hover_value;
    float    isoline_width;        /* pixels                                        */
    md_gpu_texture_t normals;      /* 3D RGB10A2_UNORM or RGBA8_UNORM: the field's
                                      gradient's direction in world axes, (n + 1) / 2
                                      (md_gto_gpu_gradient_pack)                     */
} md_compose_volume_t;

/* ---- Slices --------------------------------------------------------------------
   A field shown on a rectangle in the world: where a pixel's ray meets it in
   front of the opaque surface, the transfer function's colour of the field's
   value there with the slice's opacity, composited in order along the ray
   with the layers and the volumes (viamd's planes display, dvr.frag's slice
   mode). Its edge: a line along the rectangle's border, edge_px pixels each
   way, on a dark halo a pixel wider, as wide in pixels wherever it is (the
   rectangle's size in pixels where the ray meets it, from the rays of the
   next pixels), in front of the slice. The field's value from a 3D texture
   through field_from_world, past the texture clamped to its edges: a
   volume's field (its texture space), or the slice's own image evaluated on
   the rectangle (W x H x 1, the rectangle's unit square as its x and y). */
#define MD_COMPOSE_MAX_SLICES 8

typedef struct md_compose_slice_t {
    float            rect[16];         /* the unit square x, y in [0, 1] (z 0) to the
                                          world (column-major)                       */
    md_gpu_texture_t field;            /* 3D, R32_FLOAT or R16_FLOAT, SAMPLED (null
                                          with opacity 0, as the transfer function) */
    float            field_from_world[16];
    md_gpu_texture_t transfer;         /* 2D, N x 1, RGBA8_UNORM: sRGB colour (its
                                          alpha unused)                              */
    float            transfer_range[2];
    float            opacity;          /* 0: its edge alone                          */
    float            edge[4];          /* sRGB colour, alpha: how much (0: none)     */
    float            edge_px;          /* half the line's width, pixels              */
} md_compose_slice_t;

/* The visibilities' history (the temporal filter): of one view, kept by the
   caller and passed to each md_compose of it, as md_post_resolve's history.
   md_compose is then called once for each raster of the view (md_render's
   motion is from the raster before). Its planes are made at the first call,
   at the view's size; destroyed with them (deferred on the stream). */
typedef struct md_compose_history* md_compose_history_t;

md_compose_history_t md_compose_history_create(void);
void                 md_compose_history_destroy(md_gpu_stream_t stream, md_compose_history_t history);

typedef enum md_compose_ao_mode_t {
    MD_COMPOSE_AO_QUALITY = 0,
    MD_COMPOSE_AO_PERFORMANCE,
} md_compose_ao_mode_t;

typedef struct md_compose_desc_t {
    md_render_camera_t   camera;   /* as the view was drawn (its projection: the
                                      direction each pixel looks along, and the
                                      depths' distances)                            */
    md_compose_shading_t shading;
    float                ao;       /* the occlusion's intensity (viamd's: 5); 0:
                                      none, not estimated                           */
    md_compose_ao_mode_t ao_mode;
    bool                 shadows;  /* the key light's (THE SHADOWS); none without
                                      a light (shading.light_strength 0)            */
    float                light_radius;     /* the key light's angular radius,
                                              radians: the shadows' softness (at
                                              least 1e-3)                           */
    md_compose_history_t history;  /* the occlusion's and the shadows'
                                      accumulation over frames; 0: none (the
                                      pattern fixed)                                */
    const md_compose_volume_t* volumes;    /* read at the call                      */
    uint32_t             volume_count;     /* at most MD_COMPOSE_MAX_VOLUMES        */
    const md_compose_slice_t*  slices;     /* read at the call                      */
    uint32_t             slice_count;      /* at most MD_COMPOSE_MAX_SLICES         */
    uint32_t             frame;            /* the volumes' steps' jitter: a running
                                              count, another each frame, so that
                                              consecutive frames are stratified     */
    float                jitter[2];        /* the raster's subpixel offset, pixels,
                                              x right and y down (md_render_status_t.
                                              jitter): each pixel's ray is through
                                              the sample its surfaces are of, so the
                                              volumes are jittered as the raster is
                                              and a temporal resolve smooths their
                                              edges too; 0: the pixels' centres     */
    md_gpu_texture_t     target;   /* RGBA16_FLOAT, STORAGE, of the view's size:
                                      the scene's radiance premultiplied by its
                                      coverage (alpha), 0 where nothing was drawn   */
} md_compose_desc_t;

/* The scene of the frame `view` last drew, into desc->target. False on a bad
   target (logged). */
bool md_compose(md_gpu_stream_t stream, md_compose_ctx_t compose, md_render_view_t view, const md_compose_desc_t* desc);

#ifdef __cplusplus
}
#endif

#endif /* MD_COMPOSE_H */
