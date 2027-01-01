// SADDLES raycast within the quads of saddle.vert: the part of a torus which faces its axis (saddle_hit of ses_patch.glsl).
//
// The color, and what it picks as, is of the atom the hit is nearer to in angle, seen from the center of the probe. As that is
// what a probe does too (probe.frag), the colors go on across the edge between them.

flat   in vec3  vf_center;
flat   in vec3  vf_axis;
flat   in vec3  vf_end0;
flat   in vec3  vf_end1;
flat   in vec4  vf_shape;
flat   in uvec2 vf_color;
flat   in uvec2 vf_pick;
flat   in uvec2 vf_flags;
flat   in vec3  vf_view_vel[2];
smooth in vec3  vf_view_pos;

#define SES_SLACK 5.0e-4        // Of saddle_hit

void main() {
    vec3  p, n;
    float t;
    Saddle s = Saddle(vf_center, vf_axis, vf_end0, vf_end1, vf_shape);
    if (!saddle_hit(s, u_radius, vf_view_pos - vf_center, ray_direction(vf_view_pos), SES_SLACK, -1, -u_near, p, n, t)) discard;

    vec3 view_coord = vf_center + p;
    int  k = t < 0.5 ? 0 : 1;
    write_depth(view_coord);
    write_fragment(view_coord, mix(vf_view_vel[0], vf_view_vel[1], t), n,
                   color_between(unpackUnorm4x8(vf_color.x), unpackUnorm4x8(vf_color.y), t), vf_pick[k], vf_flags[k]);
}
