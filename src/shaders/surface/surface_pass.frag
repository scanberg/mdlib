// Surfaces with stochastic transparency (Enderton et al., "Stochastic Transparency", 2010) behind two
// exactly peeled layers, a sample per pixel; the passes of a frame are programs of their own (SURFACE_PASS)
// (md_gl_surface.c):
//
//   PASS_PEEL0          the nearest fragment of every pixel (depth test), and its opacity
//   PASS_PEEL1          the nearest one behind that, and its opacity
//   PASS_DEPTH          the stochastic depth of the fragments behind those two: each covers the pixel with
//                       probability = its opacity, and the depth test keeps the nearest covering one
//   PASS_TRANSMITTANCE  every fragment, no depth test: sum log(1 - opacity) (the exact coverage of all of them
//                       together) and the optical depth of what they enclose, in all and in front of each of those
//                       depths, additively. Where any enclose something, in targets of their own that keep the
//                       maximum, the last fragment in front of a random distance behind the second layer, of all and
//                       of one surface, and the first of that surface: what that distance is inside of (below)
//   PASS_ACCUMULATE     the fragments at the first three depths add their radiance times their visibility: 1 for the
//                       nearest, 1 - o0 for the second, (1 - o0)(1 - o1) / opacity for the one at the stochastic
//                       depth, which is there with a probability of its opacity times the transmittance of those
//                       between; each times the transmittance of what is enclosed in front of it. And the fragments
//                       where the ray enters a surface add the radiance of what it encloses
//
// The two nearest layers and what lies between them are exact; what is seen behind them is estimated. Without the
// peeling, and where surfaces lie behind nearer ones (the back of a lobe, a lobe behind another), all of it would be:
// the speckle that takes long to converge.
//
// What is drawn is the triangles of a mesh, or a union of spheres (SURFACE_SPHERES): each sphere twice, for where a ray enters it and for
// where it leaves it. A hit that is inside of another sphere is not there at all (patch_hit), so what is left are the front and the back
// of the union itself, and the passes see no difference to a mesh of it. A solvent excluded surface is drawn as its spheres, some of which
// are hollow, and the saddles between them (SURFACE_SADDLES), which a ray can enter and leave twice.
//
// A sample per pixel, in plain textures: the depth the passes compare with the peeled ones is the rasterizer's,
// which with one sample is the pixel's, so nothing writes gl_FragDepth and the depth tests run before the shading. The spheres
// do write it, but never one that is in front of their quads, so that the test can still run before.
// Each pass is a program of its own (SURFACE_PASS), without the others' discards and registers. On an M4 Pro the
// four passes cost a tenth of what they did per sample into a multisampled target of two, in one program writing
// the depth it compared (under sample shading Apple's OpenGL gives gl_FragCoord.z at the pixel's centre, not at
// the sample the depth buffer holds). The edges are antialiased by the mean of the frames (md_gl_surface.h).
//
// Opaque surfaces take none of this: they are drawn into the G-buffer with the opaque geometry, which lights them
// (PASS_OPAQUE).
//
// Every fragment is shaded like a hit of the isosurface raycasters (surface_shade.glsl, the model of the deferred
// compose pass): a surface reflects L = a * diffuse + specular and lets 1 - opacity through, opacity =
// 1 - (1 - a)(1 - Fe) (the basic model: L = a * color, opacity = a). The sum of L times visibility is in
// expectation the front-to-back composite, whatever the number of surfaces and the order of the draws;
// surface_mean.frag scales the sum to the exact coverage (Enderton's alpha correction) and averages the frames,
// which converges to the composite.
//
// The coverage thresholds (PASS_DEPTH): from a blue noise threshold map (a void and cluster ordering,
// md_gl_surface.c) tiled over the screen, read at an offset per frame (the R2 sequence, so a pixel goes through
// the values of the map evenly) and per layer. A layer is a
// triangle - the finest there is, so two sheets that overlap in a pixel never share their thresholds (the
// draws told apart by u_surface_id, as gl_PrimitiveID starts from 0 in each) - and its offset is drawn again
// every few frames, so no two layers stay at one relative offset for long. Thresholds correlated between the
// layers of a pixel would not average to the composite; offsets of the map leave them close to independent,
// and the noise of every frame blue. An offset of the threshold VALUES per layer instead (a constant over the
// triangle) makes the error of a frame a constant over each triangle: triangles that flicker as it converges.
//
// The optical density of what the surfaces enclose (the raycaster's absorption between them): an entry (a
// front face: triangles are counter-clockwise seen from outside) adds -tau * min(d, s), an exit +tau * min(d, s), d its
// distance along the ray, so whatever the order the sum is the integral of tau from the near plane to the distance s, inside
// the surfaces: a face behind s counts at s, where the ray ends. A ray that starts inside (the camera in a lobe) has an exit
// without an entry and counts from the near plane. One sum gives it for one s, so the pass takes several: the two peeled
// layers, the stochastic depth, the random distance, and the opaque scene. That is why only the covering fragment behind the
// peeled layers adds to a frame, and not also those before it, whose visibility the stochastic depth would give as well: what
// absorbs in front of those is not known.
//
// What absorbs fades to a color, that of the surface where the ray entered it (medium_radiance, as the raycaster's): along the
// ray inside of a surface, tau * M * (the transmittance to there) is added. From the near plane to the first layer and from there
// to the second no surface begins or ends, so it is integrated (medium_integral). Behind them it is taken at one random distance
// per frame, up to the stochastic depth. A front face that is the last one before it is where the ray entered the innermost
// surface there. Of the surfaces around that (shells of several values), one is looked for a frame, in turn, and counts for their
// number: the distance is inside if its last fragment before it is a front face.
//
// Isolines (md_gl_surface.h): on a surface colored by the values of its vertices or of points on it (u_coloring 3, 4), the lines where
// the field takes given values are painted into its color before it is shaded, so every pass sees the same
// opacity. Their width in pixels comes from ray differentials, as in the raycasters (surface_shade.glsl), with the
// gradient along the surface, which the vertices carry (vf_grad). No screen space derivatives: the passes depend on discard,
// and on Metal (Apple's OpenGL) a shader that takes derivatives does not stop at a discard, the invocation carries on
// for the derivatives' sake.

// Where the surface is in this pixel. Of triangles this is given, and of spheres and saddles it is found by patch_hit()
#if defined(SURFACE_SPHERES) || defined(SURFACE_SADDLES)
#define SURFACE_RAY_CAST                // surface_spheres.vert
#if defined(SURFACE_SADDLES)
INVARIANT_IN flat in vec4 vf_center;
INVARIANT_IN flat in vec3 vf_axis;
INVARIANT_IN flat in vec3 vf_end0;
INVARIANT_IN flat in vec3 vf_end1;
INVARIANT_IN flat in vec4 vf_shape;
#define FRONT_FACING ((vf_layer & 2) == 0)
#define LAYER        (-1 - vf_layer)    // Another one than all of the spheres
#else
INVARIANT_IN flat in vec4 vf_sphere;
flat in ivec2 vf_caps;
#define FRONT_FACING ((vf_layer & 1) == 0)
#define LAYER        vf_layer
#endif
flat in uvec3 vf_colors;
flat in uvec3 vf_picks;
flat in int   vf_layer;
vec4  vf_color;
uint  vf_pick;
vec3  vf_world;
vec3  vf_view_pos;
vec3  vf_view_nrm;
float vf_value = 0.0;
vec3  vf_grad  = vec3(0.0);
float hit_depth;
#define FRAGMENT_Z   hit_depth
#else
in vec3 vf_world;
in vec3 vf_view_pos;
in vec3 vf_view_nrm;
in float vf_value;
in vec3  vf_grad;                    // the gradient of the field along the surface, view space, per world unit
#define FRONT_FACING gl_FrontFacing
#define FRAGMENT_Z   gl_FragCoord.z
// Tells the triangles of a draw apart. Without gl_PrimitiveID by one of their vertices: those which have the same one are beside
// each other
#if defined(GL_ES)
flat in int vf_triangle;
#define LAYER vf_triangle
#else
#define LAYER gl_PrimitiveID
#endif
#endif

uniform vec4  u_color;              // the surface's color, alpha = coverage
uniform int   u_coloring;           // 0: u_color, 1: times the color volume, 2: the field through its color map,
                                    // 3: the value of the vertices (vf_value) through the color map, 4: that of the points
                                    // about it (u_point) through the color map, 5: u_color times that of the sphere (vf_color)
uniform mat4  u_world_to_volume;    // world -> the [0,1]^3 texture space of the color / field volume
uniform sampler3D u_tex_color_volume;
uniform sampler3D u_tex_field;
uniform sampler2D u_tex_field_colormap;
uniform float u_field_beg;
uniform float u_field_inv_ext;
uniform mat4  u_model;              // the surface's own coordinates, those of the points too -> world

// Values given at points (md_point_field.h), by the cells of a grid
uniform BUFFER  u_point;            // two each: where it is and its value, then its area and the exponent of its Gaussian
uniform UBUFFER u_point_cell;       // the first point of each cell, and one past the last cell
uniform vec3  u_point_origin;
uniform float u_point_cell_size;
uniform ivec3 u_point_dim;

uniform sampler2D u_tex_depth;      // the opaque scene, single sampled
uniform int   u_use_depth;

uniform uint  u_frame;              // index of the frame being accumulated
uniform uint  u_surface_id;         // tells the draws apart (gl_PrimitiveID starts from 0 in each)

// A program per pass: SURFACE_PASS is which
#define PASS_PEEL0         0
#define PASS_PEEL1         1
#define PASS_DEPTH         2
#define PASS_TRANSMITTANCE 3
#define PASS_ACCUMULATE    4
#define PASS_OPAQUE        5
#ifndef SURFACE_PASS
#error "surface_pass.frag is built for a pass: SURFACE_PASS"
#endif

uniform sampler2D   u_tex_od;       // PASS_ACCUMULATE: the optical depths of this frame (out_od)
uniform sampler2D   u_tex_stochastic_depth; // that of PASS_DEPTH
uniform sampler2D   u_tex_medium_last;  // PASS_ACCUMULATE: those of PASS_TRANSMITTANCE (out_last, out_first)
uniform sampler2D   u_tex_medium_first;
uniform sampler2D   u_tex_peel_depth0;  // the depth of the nearest layer (PASS_PEEL0)
uniform sampler2D   u_tex_peel_depth1;  // and of the second (PASS_PEEL1)
uniform sampler2D   u_tex_peel_opacity; // their opacities (r, g)
uniform float u_tau;                // optical density of the surface times the extinction per world unit
uniform int   u_medium_id;          // the surface's number among those with an optical density
uniform int   u_medium_count;       // and how many those are
uniform vec3  u_bounds_min;         // of all the surfaces, world space
uniform vec3  u_bounds_max;
uniform mat4  u_inv_view;
uniform int   u_eye_outside;        // the near plane is in front of all the surfaces: distances can be from the nearest layer
uniform mat4  u_inv_proj;
uniform sampler2D u_tex_blue_noise; // BLUE_NOISE_SIZE^2 thresholds
uniform vec2  u_inv_res;
uniform int   u_ortho;

#if SURFACE_PASS == PASS_OPAQUE
// the G-buffer's (md_gl_gbuffer.h)
#elif SURFACE_PASS == PASS_TRANSMITTANCE
layout(location = 0) out vec4 out_t;        // log of the transmittance of all, the surfaces and what they enclose
layout(location = 1) out vec4 out_od;       // the optical depth in front of the two peeled layers, of the stochastic depth, of the
                                            // random distance
// Where the ray entered what they enclose: the maximum of all fragments, where any encloses something
layout(location = 2) out vec4 out_last;     // the depths of the last fragment of all in front of the random distance, and of the last
                                            // one of the surface whose turn it is
layout(location = 3) out vec4 out_first;    // the depth of the first fragment of that surface, negative (the maximum is kept)
#else
layout(location = 0) out vec4 out_color;    // PASS_ACCUMULATE: radiance, and what it is the radiance of: the part of the view that
                                            // the surfaces and what they enclose hide. PASS_PEEL*: the opacity. PASS_DEPTH: the depth.
#if SURFACE_PASS == PASS_ACCUMULATE
layout(location = 1) out vec4 out_behind;   // the same of what is estimated: the layer at the stochastic depth, and the media. The two
                                            // nearest layers, which are exact, are in out_color
#endif
#endif

#if defined(SURFACE_RAY_CAST)
#if defined(SURFACE_SADDLES)
uniform int    u_sides;             // surface_spheres.vert
#else
uniform BUFFER u_cap;               // of all the spheres: toward the other sphere, and the cosine of how far it reaches out
#endif
uniform mat4   u_proj;
uniform float  u_near;              // the near plane is z = -u_near in view space
#if SURFACE_PASS != PASS_TRANSMITTANCE && defined(GL_ARB_conservative_depth)
#if SURFACE_PASS == PASS_OPAQUE
layout(depth_less) out float gl_FragDepth;      // Reversed in the G-buffer
#else
layout(depth_greater) out float gl_FragDepth;
#endif
#endif
#endif

// A fragment at most this far behind a peeled depth is that layer: the same rasterized depth, within rounding
const float PEEL_EPS = 2.0e-7;

const int  BLUE_NOISE_SIZE = 64;      // a power of two, as md_gl_surface.c makes it
const uint LAYER_FRAMES    = 8u;      // frames a layer keeps its offset of the map

// Fully opaque surfaces would make the log infinite: a little light gets through all of them
const float MAX_OPACITY = 0.999;

// The value at a point in world space by the points about it, and its gradient (view space, per world unit). False: none is near.
// As md_point_field_eval
bool point_value(vec3 world, out float value, out vec3 grad) {
    mat3  M  = mat3(u_model);
    float s2 = dot(M[0], M[0]);
    vec3  x  = (world - u_model[3].xyz) * M / s2;
    ivec3 c  = clamp(ivec3(floor((x - u_point_origin) / u_point_cell_size)), ivec3(0), u_point_dim - 1);
    int   x0 = max(c.x - 1, 0);
    int   x1 = min(c.x + 1, u_point_dim.x - 1);
    float sum = 0.0, sum_value = 0.0;
    vec3  sum_grad = vec3(0.0), sum_value_grad = vec3(0.0);     // the gradients of the two
    for (int z = max(c.z - 1, 0); z <= min(c.z + 1, u_point_dim.z - 1); ++z) {
        for (int y = max(c.y - 1, 0); y <= min(c.y + 1, u_point_dim.y - 1); ++y) {
            int row = (z * u_point_dim.y + y) * u_point_dim.x;
            int end = int(FETCH(u_point_cell, row + x1 + 1).r);
            for (int i = int(FETCH(u_point_cell, row + x0).r); i < end; ++i) {
                vec4  p  = FETCH(u_point, 2 * i);
                vec2  w  = FETCH(u_point, 2 * i + 1).xy;
                vec3  d  = x - p.xyz;
                float g  = w.x * exp(-w.y * dot(d, d));
                vec3  dg = (-2.0 * w.y * g) * d;
                sum            += g;
                sum_value      += g * p.w;
                sum_grad       += dg;
                sum_value_grad += dg * p.w;
            }
        }
    }
    value = 0.0;
    grad  = vec3(0.0);
    if (!(sum > 0.0)) return false;
    value = sum_value / sum;
    grad  = (M * ((sum_value_grad - value * sum_grad) / sum) / s2) * mat3(u_inv_view);
    return true;
}

// The value the surface is colored by here and its gradient, unless it is that of a volume. False: it has none
bool surface_value(out float value, out vec3 grad) {
    value = vf_value;
    grad  = vf_grad;
    return u_coloring != 4 || point_value(vf_world, value, grad);
}

bool isolines_on() {
    return (u_coloring == 3 || u_coloring == 4) && (u_isoline_count > 0 || u_isoline_hover != 0);
}

// The color of the surface at a point in world space, with the value here if it has one. The volumes have no mips, and level 0 takes no
// derivatives
vec4 surface_color(vec3 world, float value, bool valued) {
    if (u_coloring == 1) {
        vec3 p = (u_world_to_volume * vec4(world, 1.0)).xyz;
        return u_color * textureLod(u_tex_color_volume, p, 0.0);
    }
    if (u_coloring == 3) {
        float t = clamp((value - u_field_beg) * u_field_inv_ext, 0.0, 1.0);
        return u_color * vec4(textureLod(u_tex_field_colormap, vec2(t, 0.5), 0.0).rgb, 1.0);
    }
    if (u_coloring == 4) {
        if (!valued) return vec4(vec3(0.5), u_color.a);
        // The ends of the range are the middles of the first and the last texel
        float n = float(textureSize(u_tex_field_colormap, 0).x);
        float t = (u_field_inv_ext != 0.0) ? clamp((value - u_field_beg) * u_field_inv_ext, 0.0, 1.0) : 0.5;
        return u_color * vec4(textureLod(u_tex_field_colormap, vec2((t * (n - 1.0) + 0.5) / n, 0.5), 0.0).rgb, 1.0);
    }
    if (u_coloring == 2) {
        vec3 p = (u_world_to_volume * vec4(world, 1.0)).xyz;
        float f = textureLod(u_tex_field, p, 0.0).r;
        float t = clamp((f - u_field_beg) * u_field_inv_ext, 0.0, 1.0);
        return u_color * vec4(textureLod(u_tex_field_colormap, vec2(t, 0.5), 0.0).rgb, 1.0);
    }
#if defined(SURFACE_RAY_CAST)
    return u_color * vf_color;
#else
    return u_color;
#endif
}

// The view space ray through normalized device coordinates ndc: its origin on the near plane, its direction
void isoline_view_ray(vec2 ndc, out vec3 o, out vec3 d) {
    vec4 a = u_inv_proj * vec4(ndc, -1.0, 1.0);
    vec4 b = u_inv_proj * vec4(ndc,  0.0, 1.0);
    o = a.xyz / a.w;
    d = b.xyz / b.w - o;
}

// The change of the field per pixel along the surface at P (view space) with normal N, G the field's gradient:
// how far the point of the surface moves from this pixel's ray to the next pixel's, along x and along y, times G
float isoline_change_per_pixel(vec3 P, vec3 N, vec3 G) {
    vec2  ndc  = gl_FragCoord.xy * u_inv_res * 2.0 - 1.0;
    vec2  step = 2.0 * u_inv_res;
    vec3  o, d;
    isoline_view_ray(ndc, o, d);
    vec3  H  = isoline_plane_hit(o, d, P, N);
    isoline_view_ray(ndc + vec2(step.x, 0.0), o, d);
    vec3  Hx = isoline_plane_hit(o, d, P, N);
    isoline_view_ray(ndc + vec2(0.0, step.y), o, d);
    vec3  Hy = isoline_plane_hit(o, d, P, N);
    return length(vec2(dot(G, Hx - H), dot(G, Hy - H)));
}

// The color of the fragment, and that with the isolines on it. And the value it is of, if there is one
struct Paint {
    vec3  color;
    vec4  lines;
    float value;
    bool  valued;
};

Paint surface_paint(vec3 N) {
    Paint p;
    vec3  grad;
    p.valued = surface_value(p.value, grad);
    p.lines  = surface_color(vf_world, p.value, p.valued);
    p.color  = p.lines.rgb;
    if (p.valued && isolines_on()) p.lines = apply_isolines(p.lines, p.value, isoline_change_per_pixel(vf_view_pos, N, grad));
    return p;
}

// The opacity alone, for the passes before the last: the alpha of surface_paint, and the Fresnel term of shade_surface

// The cover apply_isolines gives the lines (their rims), without their colors
float isoline_cover(float f, float g) {
    const float RIM = 2.0;              // as apply_isolines'
    float inv_g = 1.0 / max(g, 1.0e-30);
    float w = u_isoline_width + RIM;
    float cover = 0.0;
    for (int i = 0; i < u_isoline_count; ++i) {
        cover = max(cover, isoline_coverage(abs(f - u_isoline_values[i]) * inv_g, w));
    }
    if (u_isoline_hover != 0) {
        cover = max(cover, isoline_coverage(abs(f - u_isoline_hover_value) * inv_g, w));
    }
    return cover;
}

float surface_alpha(vec3 N) {
    float a = u_color.a;
    if (u_coloring == 1) {
        vec3 p = (u_world_to_volume * vec4(vf_world, 1.0)).xyz;
        a *= textureLod(u_tex_color_volume, p, 0.0).a;
    }
#if defined(SURFACE_RAY_CAST)
    a *= vf_color.a;
#endif
    float value;
    vec3  grad;
    if (isolines_on() && surface_value(value, grad)) {
        a = mix(a, 1.0, isoline_cover(value, isoline_change_per_pixel(vf_view_pos, N, grad)));
    }
    return a;
}

float surface_opacity(float alpha, vec3 N, vec3 V) {
    float a = clamp(alpha, 0.0, 1.0);
    if (u_basic > 0.5) return min(a, MAX_OPACITY);
    float roughness = clamp(u_roughness, 0.04, 1.0);
    float F0 = clamp(u_F0, 0.0, 1.0);
    vec2  ab = EnvBRDFApprox(clamp(dot(N, V), 0.0, 1.0), roughness);
    float Fe = F0 * ab.x + ab.y;
    return min(1.0 - (1.0 - a) * (1.0 - Fe), MAX_OPACITY);
}

uint pcg(uint v) {
    uint s = v * 747796405u + 2891336453u;
    uint w = ((s >> ((s >> 28u) + 4u)) ^ s) * 277803737u;
    return (w >> 22u) ^ w;
}

// Toward the eye from view position p, in the direction of the ray
vec3 view_dir(vec3 p) {
    return (u_ortho != 0) ? vec3(0.0, 0.0, 1.0) : normalize(-p);
}

// Distance along the ray to view position p
float ray_distance(vec3 p) {
    return (u_ortho != 0) ? -p.z : length(p);
}

// What is at depth z in this pixel, in view space
vec3 view_pos_at(float z) {
    vec4 v = u_inv_proj * vec4(gl_FragCoord.xy * u_inv_res * 2.0 - 1.0, z * 2.0 - 1.0, 1.0);
    return v.xyz / v.w;
}

float ray_distance_at(float z) {
    return ray_distance(view_pos_at(z));
}

// Where the ray starts, in world space
vec3 ray_start() {
    return (u_inv_view * vec4(view_pos_at(0.0), 1.0)).xyz;
}

// The distances the media of a pixel are seen from, at the opaque scene (z_opaque) or in front of it: those of the two peeled
// layers and of the stochastic depth, and a random one between the last two, out of a range which ends with the bounds of the
// surfaces. That goes through the range evenly over the frames, a turn of the surfaces each.
struct Media {
    float d0, d1, d2, d, range;
};

Media media(ivec2 px, float z_opaque) {
    Media m;
    m.d0 = ray_distance_at(min(texelFetch(u_tex_peel_depth0, px, 0).r, z_opaque));
    m.d1 = ray_distance_at(min(texelFetch(u_tex_peel_depth1, px, 0).r, z_opaque));
    m.d2 = ray_distance_at(min(texelFetch(u_tex_stochastic_depth, px, 0).r, z_opaque));

    vec3  p   = view_pos_at(0.0);
    vec3  o   = (u_inv_view * vec4(p, 1.0)).xyz;
    vec3  inv = -1.0 / (mat3(u_inv_view) * view_dir(p) + vec3(1.0e-12));
    vec3  t   = max((u_bounds_min - o) * inv, (u_bounds_max - o) * inv);
    float end = min(m.d2, ray_distance(p) + min(t.x, min(t.y, t.z)));

    float r = texelFetch(u_tex_blue_noise, px & (BLUE_NOISE_SIZE - 1), 0).r;
    m.range = max(end - m.d1, 0.0);
    m.d     = m.d1 + m.range * fract(r + 0.6180339887 * float(u_frame / uint(max(u_medium_count, 1))));
    return m;
}

// Whether this surface is the one whose medium is looked for in this pixel and frame, at the random distance
bool media_turn(ivec2 px) {
    uint turn = u_frame + (pcg(uint(px.x) ^ pcg(uint(px.y))) >> 8u);
    return int(turn % uint(max(u_medium_count, 1))) == u_medium_id;
}

// The integral of the transmittance over a length of the ray with an even optical density, from optical depth od0 to od1. All of the
// length is inside of this surface, so its density times the length is no more than that. At an outline the back of a surface may be
// at the depth of its front, not a layer of its own: the length is then to whatever is behind, and nothing is enclosed
float medium_integral(float len, float od0, float od1) {
    float x = max(od1 - od0, 0.0);
    len = min(len, (x + 0.002) / max(u_tau, 1.0e-6));     // half floats
    return exp(-max(od0, 0.0)) * max(len, 0.0) * ((x < 1.0e-3) ? 1.0 - 0.5 * x : (1.0 - exp(-x)) / x);
}

#if SURFACE_PASS == PASS_ACCUMULATE
// How much is seen of the medium a surface encloses, per optical density, if the ray enters the surface by this fragment: the first
// layer, or the last fragment in front of the random distance (PASS_TRANSMITTANCE). A surface the ray starts in has no such fragment: by
// its first one then, a back face. od: out_od, vis1 and vis2: the transmittance of the first layer and of the two
float medium_seen(ivec2 px, float z, float z_opaque, bool is0, vec4 od, float vis1, float vis2) {
    vec2 last  = texelFetch(u_tex_medium_last, px, 0).rg;
    bool turn  = media_turn(px);
    bool inner = abs(z - last.x) <= PEEL_EPS;
    bool outer = !inner && turn && abs(z - last.y) <= PEEL_EPS;
    bool first = turn && abs(z + texelFetch(u_tex_medium_first, px, 0).r) <= PEEL_EPS;
    if (FRONT_FACING ? !(is0 || inner || outer) : !(u_eye_outside == 0 && (is0 || first))) return 0.0;

    Media m   = media(px, z_opaque);
    float to0 = medium_integral(m.d0 - ray_distance_at(0.0), 0.0, od.x);    // from the near plane to the first layer
    float to1 = vis1 * medium_integral(m.d1 - m.d0, od.x, od.y);            // from there to the second
    float at  = vis2 * m.range * exp(-max(od.w, 0.0));                      // behind that, at the random distance
    float n   = float(u_medium_count);
    if (FRONT_FACING) return (is0 ? to1 : 0.0) + (inner ? at : outer ? n * at : 0.0);
    return is0 ? to0 : n * (to0 + to1 + ((ray_distance(vf_view_pos) >= m.d) ? at : 0.0));
}
#endif

// Whether the fragment, of this opacity, covers its pixel in this frame: with a probability of its opacity. The threshold is
// from the blue noise at an offset per layer and frame
bool covers(ivec2 px, float opacity) {
    uint  layer = pcg(pcg(uint(LAYER)) ^ (u_surface_id * 0x9E3779B9u));
    uint  shift = pcg(layer ^ ((u_frame / LAYER_FRAMES + 1u) * 0x68E31DA4u));
    vec2  r2    = fract(vec2(0.7548776662, 0.5698402910) * float(u_frame) + 0.5);
    ivec2 q     = (px + ivec2(int(shift & 0xFFFFu), int(shift >> 16u)) + ivec2(r2 * float(BLUE_NOISE_SIZE))) & (BLUE_NOISE_SIZE - 1);
    return texelFetch(u_tex_blue_noise, q, 0).r < opacity;
}

#if defined(SURFACE_RAY_CAST)
// At a seam the ray meets two patches in about the same place. Rounding may then have each of them cut off there, which would leave a hole,
// so a hit has to be further out than that
const float SEAM = 1.0e-4;

#if defined(SURFACE_SADDLES)
// The hit of the ray from o along d with the saddle that the quad is for: where it enters the surface, or where it leaves it. That is where
// the ray back leaves the tube
bool patch_hit(vec3 o, vec3 d) {
    vec3  p;
    float t;
    Saddle s = Saddle(vf_center.xyz, vf_axis, vf_end0, vf_end1, vf_shape);
    if (!saddle_hit(s, vf_center.w, o - vf_center.xyz, FRONT_FACING ? d : -d, SEAM, (u_sides == 1) ? -1 : (vf_layer & 1), -u_near, p, vf_view_nrm, t)) return false;
    vf_view_pos = vf_center.xyz + p;
    vf_color    = mix(unpackUnorm4x8(vf_colors.x), unpackUnorm4x8(vf_colors.y), t);
    vf_pick     = (t < 0.5) ? vf_picks.x : vf_picks.y;
    return true;
}
#else
// The same with the sphere that the quad is for. False when the ray misses it, when the near plane cuts it off, and when it is not of the surface
// there, by the caps those cut from it. In a hollow all of it is the other way about
bool patch_hit(vec3 o, vec3 d) {
    // By the point of the ray that is nearest to the center, relative to that: far away the squares of the distances have no digits
    // left for the radius
    vec3  c = vf_sphere.xyz - o;
    vec3  p = d * dot(c, d) - c;
    float r = vf_sphere.w;
    float h = r * r - dot(p, p);
    if (h < 0.0) return false;
    vec3  n = (p + d * (FRONT_FACING == (r > 0.0) ? -sqrt(h) : sqrt(h))) / r;
    vf_view_pos = vf_sphere.xyz + n * r;
    vf_view_nrm = n;
    if (vf_view_pos.z > -u_near) return false;

    vec3 m = normalize((mat3(u_inv_view) * n) * mat3(u_model));     // in the coordinates of the caps
    for (int i = vf_caps.x; i < vf_caps.y; ++i) {
        vec4 cap = FETCH(u_cap, i);
        if (dot(m, cap.xyz) > cap.w + SEAM) return false;
    }

    vf_color = unpackUnorm4x8(vf_colors.x);
    vf_pick  = vf_picks.x;
    if (r < 0.0) {
        // How much there is of the directions to its three, which the first caps are across from
        vec3 w = max(-vec3(dot(m, FETCH(u_cap, vf_caps.x).xyz), dot(m, FETCH(u_cap, vf_caps.x + 1).xyz), dot(m, FETCH(u_cap, vf_caps.x + 2).xyz)), 0.0);
        w /= max(w.x + w.y + w.z, 1.0e-12);
        vf_color = w.x * vf_color + w.y * unpackUnorm4x8(vf_colors.y) + w.z * unpackUnorm4x8(vf_colors.z);
        vf_pick  = (w.x >= w.y && w.x >= w.z) ? vf_picks.x : (w.y >= w.z) ? vf_picks.y : vf_picks.z;
    }
    return true;
}
#endif

// What the quad is for, by the ray of this pixel. False when there is none
bool ray_cast() {
    vec2 ndc   = gl_FragCoord.xy * u_inv_res * 2.0 - 1.0;
    vec2 scale = vec2(u_proj[0][0], u_proj[1][1]);
    vec3 o     = (u_ortho != 0) ? vec3((ndc - u_proj[3].xy) / scale, 0.0) : vec3(0.0);
    vec3 d     = (u_ortho != 0) ? vec3(0.0, 0.0, -1.0) : normalize(vec3((ndc + u_proj[2].xy) / scale, -1.0));
    if (!patch_hit(o, d)) return false;

    vf_world = (u_inv_view * vec4(vf_view_pos, 1.0)).xyz;
#if SURFACE_PASS == PASS_OPAQUE
    vec4 clip = u_view_to_clip * vec4(vf_view_pos, 1.0);
    hit_depth = clip.z / clip.w;
#else
    vec4 clip = u_proj * vec4(vf_view_pos, 1.0);
    hit_depth = clip.z / clip.w * 0.5 + 0.5;
#endif
    return hit_depth >= 0.0 && hit_depth <= 1.0;
}
#endif

void main() {
#if defined(SURFACE_RAY_CAST)
    if (!ray_cast()) discard;
#if SURFACE_PASS != PASS_TRANSMITTANCE
    gl_FragDepth = hit_depth;
#endif
#endif
    vec3 V = view_dir(vf_view_pos);
    vec3 N = normalize(vf_view_nrm);
    if (dot(N, V) < 0.0) N = -N;

#if SURFACE_PASS == PASS_OPAQUE
    vec4 c = surface_paint(N).lines;
    if (c.a < 0.5) discard;     // the color volume has no color to give there (no atom near): cut out
#if defined(SURFACE_RAY_CAST)
    write_gbuffer(vf_view_pos, vec3(0.0), N, vec4(c.rgb, 1.0), vf_pick);
#else
    write_gbuffer(vf_view_pos, vec3(0.0), N, vec4(c.rgb, 1.0), 0xFFFFFFFFu);
#endif
#else
    ivec2 px = ivec2(gl_FragCoord.xy);
    float z  = FRAGMENT_Z;
    float z_opaque = (u_use_depth != 0) ? 1.0 - texelFetch(u_tex_depth, px, 0).r : 1.0;      // Reversed in the G-buffer, not in the targets here
    bool  occluded = z >= z_opaque;     // behind the opaque scene
#endif

#if SURFACE_PASS == PASS_PEEL0 || SURFACE_PASS == PASS_PEEL1 || SURFACE_PASS == PASS_DEPTH
    if (occluded) discard;
#if SURFACE_PASS == PASS_PEEL1
    if (z <= texelFetch(u_tex_peel_depth0, px, 0).r + PEEL_EPS) discard;
#elif SURFACE_PASS == PASS_DEPTH
    if (z <= texelFetch(u_tex_peel_depth1, px, 0).r + PEEL_EPS) discard;
#endif
    float opacity = surface_opacity(surface_alpha(N), N, V);
#if SURFACE_PASS == PASS_DEPTH
    if (!covers(px, opacity)) discard;
    out_color = vec4(z);
#else
    out_color = vec4(opacity);
#endif

#elif SURFACE_PASS == PASS_TRANSMITTANCE
    // From the nearest layer on, so that the sums stay small (half floats): as many entries as exits lie behind it, so where the
    // distances are from does not matter. It does where the near plane cuts the surfaces: from there then, where the ray starts.
    Media m    = media(px, z_opaque);
    float from = (u_eye_outside != 0) ? m.d0 : ray_distance_at(0.0);
    float d    = ray_distance(vf_view_pos);
    float tau  = FRONT_FACING ? -u_tau : u_tau;
    out_od = tau * (min(vec4(d), vec4(m.d0, m.d1, m.d2, m.d)) - from);

    // Behind the opaque scene: hides nothing, and the ray through what is enclosed ends at the scene
    float opacity = surface_opacity(surface_alpha(N), N, V);
    out_t = vec4((occluded ? 0.0 : log(1.0 - opacity)) - tau * (min(d, ray_distance_at(z_opaque)) - from), 0.0, 0.0, 0.0);

    float last = (d < m.d) ? z : 0.0;
    bool  turn = u_medium_count > 0 && media_turn(px);
    out_last  = vec4(last, turn ? last : 0.0, 0.0, 0.0);
    out_first = vec4(turn ? -z : -2.0);

#elif SURFACE_PASS == PASS_ACCUMULATE
    // Which of the layers that are seen this is, if any
    float z0 = texelFetch(u_tex_peel_depth0, px, 0).r;
    float z1 = texelFetch(u_tex_peel_depth1, px, 0).r;
    bool is0 = !occluded && z <= z0 + PEEL_EPS;
    bool is1 = !occluded && !is0 && z <= z1 + PEEL_EPS;
    bool is2 = !occluded && !is0 && !is1 && abs(z - texelFetch(u_tex_stochastic_depth, px, 0).r) <= PEEL_EPS;

    // The transmittance in front of it, of the surfaces and of what they enclose. The third is there with a probability of its
    // opacity times the transmittance of the surfaces between
    vec2  o01  = texelFetch(u_tex_peel_opacity, px, 0).rg;
    vec4  od   = texelFetch(u_tex_od, px, 0);
    float vis1 = 1.0 - o01.r;
    float vis2 = vis1 * (1.0 - o01.g);
    float seen = is0 ? exp(-max(od.x, 0.0)) : is1 ? vis1 * exp(-max(od.y, 0.0)) : is2 ? vis2 * exp(-max(od.z, 0.0)) : 0.0;

    // How much is seen of what the surface encloses, if this is where the ray enters it
    float medium = (u_tau > 0.0) ? u_tau * medium_seen(px, z, z_opaque, is0, od, vis1, vis2) : 0.0;
    if (seen <= 0.0 && medium <= 0.0) discard;

    Paint paint = surface_paint(N);
    vec3  L;
    float opacity;
    shade_surface(paint.lines.rgb, paint.lines.a, N, V, L, opacity);
    opacity = min(opacity, MAX_OPACITY);
    out_color  = is2 ? vec4(0.0) : vec4(L, opacity) * seen;
    out_behind = is2 ? vec4(L, opacity) * (seen / max(opacity, 1.0e-4)) : vec4(0.0);

    // A surface the ray starts in has the color there (that of the fragment, where it is of its value), as if it faced the eye
    if (medium > 0.0) {
        vec3 M = FRONT_FACING ? medium_radiance(paint.color, N, V) : medium_radiance(surface_color(ray_start(), paint.value, paint.valued).rgb, V, V);
        out_behind += vec4(M, 1.0) * medium;
    }
#endif
}
