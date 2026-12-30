// PROBES raycast within the quads of probe.vert: the triangle of a sphere, seen from within it, which is where the solvent is. So
// the hit is where the ray leaves the sphere. What is inside of a probe near it is not of the surface: the solvent is there too.
//
// CUT: 1 for the probes which others cut into, 0 for the rest, most of them. Those have a program without a loop: with one the
// GL of NVIDIA does not test the depth before the shader, and all that is hidden is shaded.
//
// The color, and what it picks as, is of the atom whose direction the hit has the most of (saddle.frag).

in VS_FS {
    flat vec3  center;
    flat vec3  edge[3];
    flat uvec2 near;
    flat uint  copy;
    flat uvec3 color;
    flat uvec3 pick;
    flat uvec3 flags;
    flat vec3  view_vel[3];
    smooth vec3 view_pos;
} IN;

uniform usamplerBuffer u_ses_probes;    // ses.glsl
uniform usamplerBuffer u_ses_near;      // R32UI
uniform samplerBuffer  u_instances;     // common_vert.glsl
uniform int            u_instance_base;

#define SES_SLACK 5.0e-4                // saddle.frag

void main() {
    vec3  ro = IN.view_pos;
    vec3  rd = ray_direction(ro);
    float r  = u_radius;

    // From the point of the ray closest to the center
    vec3  o = ro - IN.center;
    o -= rd * dot(o, rd);
    float h = r * r - dot(o, o);
    if (h < 0.0) discard;
    vec3 p = o + rd * sqrt(h);

    vec3  w = vec3(dot(IN.edge[0], p), dot(IN.edge[1], p), dot(IN.edge[2], p)) / r;
    vec3  l = vec3(length(IN.edge[0]), length(IN.edge[1]), length(IN.edge[2]));
    if (any(lessThan(w, -SES_SLACK * l))) discard;

    vec3 view_coord = IN.center + p;
    if (view_coord.z > -u_near) discard;

#if CUT
    {
        int  base = (u_instance_base + int(IN.copy)) * 6;
        vec4 row[3] = vec4[3](texelFetch(u_instances, base), texelFetch(u_instances, base + 1), texelFetch(u_instances, base + 2));
        float r2 = r * r * (1.0 - 2.0 * SES_SLACK);
        for (uint i = 0u; i < IN.near.y; ++i) {
            uint k = texelFetch(u_ses_near, int(IN.near.x + i)).x;
            vec4 q = vec4(uintBitsToFloat(texelFetch(u_ses_probes, int(2u * k)).xyz), 1.0);
            q.xyz  = vec3(dot(row[0], q), dot(row[1], q), dot(row[2], q));
            vec3 v = vec3(u_world_to_view * q) - view_coord;
            if (dot(v, v) < r2) discard;
        }
    }
#endif

    w = max(w, 0.0);
    w /= max(w.x + w.y + w.z, 1.0e-12);
    int  n = w.x >= w.y ? (w.x >= w.z ? 0 : 2) : (w.y >= w.z ? 1 : 2);
    vec4 color;
    if (u_color_mode == COLOR_NEAREST) {
        color = unpackUnorm4x8(IN.color[n]);
    } else if (u_color_mode == COLOR_UNIFORM) {
        color = unpackUnorm4x8(u_color_uniform);
    } else {
        // As color_between, of three
        vec3 k = pow(w, vec3(mix(1.0, 32.0, u_color_sharpness * u_color_sharpness)));
        color  = (k.x * unpackUnorm4x8(IN.color.x) + k.y * unpackUnorm4x8(IN.color.y) + k.z * unpackUnorm4x8(IN.color.z)) / (k.x + k.y + k.z);
    }

    write_depth(view_coord);
    write_fragment(view_coord, w.x * IN.view_vel[0] + w.y * IN.view_vel[1] + w.z * IN.view_vel[2], p / -r, color, IN.pick[n], IN.flags[n]);
}
