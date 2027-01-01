// A union of spheres (md_gl_surface.c): for each hit that a ray can have with a sphere, where it enters it and where it leaves it, a quad
// over the image of the sphere, in front of it. The hit itself is found in the fragment shader (patch_hit of surface_pass.frag). In front
// of this go gl/sphere_bounds.glsl and gl/ses_patch.glsl, with SURFACE_SADDLES for the saddles between the spheres: the quads of those.
//
// A sphere of a negative radius is a hollow (md_sphere_union.h), of which only a triangle between three others is there. The quad is over that
// alone, and not for a side that all of it faces away from.

uniform BUFFER  u_sphere;           // center and radius, in the coordinates of u_model
uniform UBUFFER u_sphere_index;     // which of those the caller gave it is
uniform BUFFER  u_sphere_color;     // of those
uniform UBUFFER u_cap_offset;       // its first cap (md_sphere_union.h), and one past the last sphere
uniform UBUFFER u_saddle;           // the two spheres it is between, and the hollows at its ends, NONE for a whole circle
uniform float u_probe_radius;

uniform mat4  u_model;              // a uniform scale, a rotation and a translation
uniform mat4  u_view;
uniform mat4  u_proj;
uniform float u_near;               // the near plane is z = -u_near in view space
uniform int   u_ortho;
uniform int   u_coloring;           // surface_pass.frag
uniform int   u_sides;              // 1: only where they are entered, 2: both. A saddle can be met twice by either: 1: the first, 2: each
uniform uint  u_pick;               // of the first sphere, 0xFFFFFFFF for none

// The passes compare depths, which come from these
#if defined(SURFACE_SADDLES)
invariant flat out vec4 vf_center;  // view space: those of Saddle (gl/ses_patch.glsl), and the radius of the tube
invariant flat out vec3 vf_axis;
invariant flat out vec3 vf_end0;
invariant flat out vec3 vf_end1;
invariant flat out vec4 vf_shape;
#else
invariant flat out vec4 vf_sphere;  // view space: center, radius
flat out ivec2 vf_caps;             // the first of its caps, and past the last
#endif
flat out uvec3 vf_colors;           // of the sphere, or those that a hollow or a saddle is between
flat out uvec3 vf_picks;
flat out int   vf_layer;            // twice the sphere, and 1 where it is left. Four times the saddle, and 2 where that is, 1 the second time

const uint NONE = 0xFFFFFFFFu;

uint color_of(int i) { return (u_coloring == 5) ? packUnorm4x8(FETCH(u_sphere_color, int(FETCH(u_sphere_index, i).r))) : NONE; }
uint pick_of(int i)  { return (u_pick == NONE) ? NONE : u_pick + FETCH(u_sphere_index, i).r; }

const float INSIDE = 1.0 - 1.0e-6;      // rather than cut off by rounding

void none() {
    gl_Position = vec4(2.0, 2.0, 2.0, 1.0);
}

// In the image, and at the depth of z
void corner(vec2 at, float z) {
    vec2  scale = vec2(u_proj[0][0], u_proj[1][1]);
    vec2  ndc   = (u_ortho != 0) ? at * scale + u_proj[3].xy : at * scale - u_proj[2].xy;
    float depth = (u_ortho != 0) ? u_proj[2][2] * z + u_proj[3][2] : -u_proj[2][2] - u_proj[3][2] / z;
    gl_Position = vec4(clamp(ndc, -1.0, 1.0), clamp(depth, -INSIDE, INSIDE), 1.0);
}

// Over the image of the box about c, h from there along the axes of the view, in front of it
void box_quad(vec3 c, vec3 h) {
    if (c.z - h.z > -u_near) {
        none();
        return;
    }
    bvec2 upper = bvec2((gl_VertexID & 1) != 0, (gl_VertexID & 2) != 0);
    vec2  at    = c.xy + mix(-h.xy, h.xy, upper);
    float z     = min(c.z + h.z, -u_near);
    if (u_ortho == 0) {
        vec2 a = at / -z;
        vec2 b = at / max(h.z - c.z, u_near);
        at = mix(min(a, b), max(a, b), upper);
    }
    corner(at, z);
}

// Whether a side of a patch is never met, side 0: where it is entered. It is on a tube or a probe with the center c in reach r of it, in
// directions from there within a cone about m (c_a, the cosine of its half angle), and is seen from the side of the center. off: the centers
// are off c by that, the other way
bool never_met(int side, vec3 m, float c_a, vec3 c, float r, float off) {
    if (u_ortho != 0) {
        c = vec3(0.0, 0.0, -1.0);
        r = off = 0.0;
    }
    float slack = 1.0e-3 * max(length(c), 1.0);
    return (side == 0) ? cone_most(m, c_a, c) + r < -slack : cone_most(m, c_a, -c) - r + off < -slack;
}

#if defined(SURFACE_SADDLES)
void main() {
    int   count = u_sides * u_sides;
    int   i     = gl_InstanceID / count;
    int   side  = (gl_InstanceID - i * count) / 2;
    uvec4 arc   = FETCH(u_saddle, i);
    vec4  a     = FETCH(u_sphere, int(arc.x));
    vec4  b     = FETCH(u_sphere, int(arc.y));
    mat4  M     = u_view * u_model;
    float scale = length(M[0].xyz);
    float rp    = u_probe_radius * scale;
    bool  whole = arc.z == NONE;
    vec3  p0    = whole ? vec3(0.0) : (M * vec4(FETCH(u_sphere, int(arc.z)).xyz, 1.0)).xyz;
    vec3  p1    = whole ? vec3(0.0) : (M * vec4(FETCH(u_sphere, int(arc.w)).xyz, 1.0)).xyz;

    Saddle s;
    vec3   mid;
    vec2   half_arc;
    bool   there = saddle_shape((M * vec4(a.xyz, 1.0)).xyz, (M * vec4(b.xyz, 1.0)).xyz, a.w * scale + rp, b.w * scale + rp, whole, p0, p1, s, mid, half_arc);
    vf_center = vec4(s.center, rp);
    vf_axis   = s.axis;
    vf_end0   = s.end0;
    vf_end1   = s.end1;
    vf_shape  = s.shape;
    vf_colors = uvec3(color_of(int(arc.x)), color_of(int(arc.y)), 0u);
    vf_picks  = uvec3(pick_of(int(arc.x)), pick_of(int(arc.y)), NONE);
    vf_layer  = 4 * i + gl_InstanceID - i * count;

    // From the center of the tube the patch is towards the axis, by at least the cosine near_c, which the tube is off the center by too
    float near_c = there ? saddle_reach(s) : 0.0;
    float c_a    = near_c * half_arc.x;
    if (!there || (c_a > 0.0 && (side == 0 ? never_met(0, -mid, c_a, s.center, rp - s.shape.x * near_c, 0.0) : never_met(1, -mid, c_a, s.center, rp, s.shape.x)))) {
        none();
        return;
    }
    vec3 c, e[3];
    saddle_box(s, rp, mid, half_arc, 1.0e-3 * max(rp, 1.0), c, e);
    box_quad(c, abs(e[0]) + abs(e[1]) + abs(e[2]));
}
#else
void main() {
    int  i     = gl_InstanceID / u_sides;
    int  side  = gl_InstanceID - i * u_sides;
    vec4 s     = FETCH(u_sphere, i);
    mat4 M     = u_view * u_model;
    vec3 c     = (M * vec4(s.xyz, 1.0)).xyz;
    float r    = s.w * length(M[0].xyz);

    vf_sphere = vec4(c, r);
    vf_layer  = 2 * i + side;
    vf_caps   = ivec2(int(FETCH(u_cap_offset, i).r), int(FETCH(u_cap_offset, i + 1).r));

    if (r < 0.0) {
        int  three = int(FETCH(u_sphere_index, i).r);
        vec3 d[3];
        for (int k = 0; k < 3; ++k) {
            int j = int(FETCH(u_sphere_index, three + k).r);
            d[k] = normalize(mat3(M) * (FETCH(u_sphere, j).xyz - s.xyz));
            vf_colors[k] = color_of(j);
            vf_picks[k]  = pick_of(j);
        }
        vec3  m;
        float ch;
        hollow_cone(d, -1.0, m, ch);
        r = -r;
        if (never_met(side, m, ch, c, r, 0.0)) {
            none();
            return;
        }
        // About the part of the ball that the cone cuts off
        box_quad(c + m * (0.5 * r * (1.0 + ch)), abs(m) * (0.5 * r * (1.0 - ch)) + sqrt(max(1.0 - m * m, 0.0)) * (r * sqrt(1.0 - ch * ch)) + 1.0e-3 * max(r, 1.0));
        return;
    }
    vf_colors = uvec3(color_of(i), 0u, 0u);
    vf_picks  = uvec3(pick_of(i), NONE, NONE);

    // All of it is in front of the near plane
    if (c.z - r > -u_near) {
        none();
        return;
    }

    // At the depth of its nearest point, or of the near plane where that cuts it
    vec2 uv = vec2(float(gl_VertexID & 1), float((gl_VertexID >> 1) & 1)) * 2.0 - 1.0;
    vec2 at = c.xy + uv * r;
    if (u_ortho == 0) {
        vec2 bx = sphere_bounds(c.x, c.z, r, u_near);
        vec2 by = sphere_bounds(c.y, c.z, r, u_near);
        at = vec2(uv.x < 0.0 ? bx.x : bx.y, uv.y < 0.0 ? by.x : by.y);
    }
    corner(at, min(c.z + r, -u_near));
}
#endif
