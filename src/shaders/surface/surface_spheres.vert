// A union of spheres (md_gl_surface.c): for each hit that a ray can have with a sphere, where it enters it and where it leaves it, a quad
// over the image of the sphere, in front of it. The hit itself is found in the fragment shader (sphere_hit of surface_pass.frag). In front
// of this goes gl/sphere_bounds.glsl.

uniform BUFFER  u_sphere;           // center and radius, in the coordinates of u_model
uniform UBUFFER u_sphere_index;     // which of those the caller gave it is
uniform BUFFER  u_sphere_color;     // of those
uniform UBUFFER u_cap_offset;       // its first cap (md_sphere_union.h), and one past the last sphere

uniform mat4  u_model;              // a uniform scale, a rotation and a translation
uniform mat4  u_view;
uniform mat4  u_proj;
uniform float u_near;               // the near plane is z = -u_near in view space
uniform int   u_ortho;
uniform int   u_coloring;           // surface_pass.frag
uniform int   u_sides;              // 1: only where they are entered, 2: both
uniform uint  u_pick;               // of the first sphere, 0xFFFFFFFF for none

// The passes compare depths, which come from these
invariant flat out vec4 vf_sphere;  // view space: center, radius
flat out vec4  vf_color;
flat out uint  vf_pick;
flat out int   vf_layer;            // twice the sphere, and 1 where it is left
flat out ivec2 vf_caps;             // the first of its caps, and past the last

void main() {
    int  i     = gl_InstanceID / u_sides;
    vec4 s     = FETCH(u_sphere, i);
    int  index = int(FETCH(u_sphere_index, i).r);
    mat4 M     = u_view * u_model;
    vec3 c     = (M * vec4(s.xyz, 1.0)).xyz;
    float r    = s.w * length(M[0].xyz);

    vf_sphere = vec4(c, r);
    vf_color  = (u_coloring == 5) ? FETCH(u_sphere_color, index) : vec4(1.0);
    vf_pick   = (u_pick == 0xFFFFFFFFu) ? u_pick : u_pick + uint(index);
    vf_layer  = 2 * i + (gl_InstanceID - i * u_sides);
    vf_caps   = ivec2(int(FETCH(u_cap_offset, i).r), int(FETCH(u_cap_offset, i + 1).r));

    // All of it is in front of the near plane
    if (c.z - r > -u_near) {
        gl_Position = vec4(2.0, 2.0, 2.0, 1.0);
        return;
    }

    // At the depth of its nearest point, or of the near plane where that cuts it
    vec2  uv    = vec2(float(gl_VertexID & 1), float((gl_VertexID >> 1) & 1)) * 2.0 - 1.0;
    vec2  scale = vec2(u_proj[0][0], u_proj[1][1]);
    float z     = min(c.z + r, -u_near);
    vec2  ndc;
    float depth;
    if (u_ortho != 0) {
        ndc   = (c.xy + uv * r) * scale + u_proj[3].xy;
        depth = u_proj[2][2] * z + u_proj[3][2];
    } else {
        vec2 bx = sphere_bounds(c.x, c.z, r, u_near);
        vec2 by = sphere_bounds(c.y, c.z, r, u_near);
        ndc   = vec2(uv.x < 0.0 ? bx.x : bx.y, uv.y < 0.0 ? by.x : by.y) * scale - u_proj[2].xy;
        depth = -u_proj[2][2] - u_proj[3][2] / z;
    }
    const float INSIDE = 1.0 - 1.0e-6;      // rather than cut off by rounding
    gl_Position = vec4(clamp(ndc, -1.0, 1.0), clamp(depth, -INSIDE, INSIDE), 1.0);
}
