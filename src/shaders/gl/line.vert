// LINES. A quad per line in the image plane, as wide on screen all along (u_radius pixels to either side), and as far past its
// ends, so that lines which meet join. It is at the depth of the line, and faces the eye.

smooth out vec3 vf_view_coord;
smooth out vec3 vf_view_vel;
smooth out vec4 vf_color;
smooth out vec3 vf_view_normal;
flat   out uint vf_pick;
flat   out uint vf_flags;

void main() {
    uint prim = quad_primitive();
    if (prim == NONE) {
        cull();
        return;
    }
    uvec2 pair = uvec2(2u * prim, 2u * prim + 1u);
    vec4 color_a, color_b;
    uint flags_a, flags_b;
    if (!point_shown(pair.x, color_a, flags_a) || !point_shown(pair.y, color_b, flags_b)) {
        cull();
        return;
    }

    vec3  pa = view_point(point_xyz(pair.x));
    vec3  pb = view_point(point_xyz(pair.y));
    vec3  d  = pb - pa;
    float z_near = -u_near * (1.0 + 1.0e-5);
    if (u_max_d2 <= dot(d, d) || min(pa.z, pb.z) >= z_near) {
        cull();
        return;
    }
    // The part of it behind the near plane, as fractions of its length: in front of the eye it has no image
    float ta = pa.z > z_near ? (z_near - pa.z) / d.z : 0.0;
    float tb = pb.z > z_near ? (z_near - pa.z) / d.z : 1.0;

    uint corner = uint(gl_VertexID) & 3u;
    bool end    = (corner & 1u) != 0u;
    bool left   = (corner & 2u) != 0u;

    vec2  ia  = image(pa + d * ta);
    vec2  ib  = image(pa + d * tb);
    vec2  g   = ib - ia;
    float len = length(g);
    g = len > 0.0 ? g / len : vec2(1.0, 0.0);

    float half_width = u_radius * u_pixel;
    float t  = end ? tb : ta;
    vec2  at = (end ? ib + g * half_width : ia - g * half_width) + vec2(-g.y, g.x) * (left ? half_width : -half_width);

    vf_view_coord  = unproject(at, (pa + d * t).z);
    vf_view_vel    = mix(view_velocity(point_xyz(pair.x), point_velocity(pair.x)), view_velocity(point_xyz(pair.y), point_velocity(pair.y)), t);
    vf_color       = mix(color_a, color_b, t);
#if ORTHO
    vf_view_normal = vec3(0.0, 0.0, 1.0);
#else
    vf_view_normal = -vf_view_coord;
#endif
    vf_pick        = u_pick_prims != NONE ? u_pick_prims + prim : point_pick(pair.x);
    vf_flags       = flags_a & flags_b;
    emit_corner(vf_view_coord);
}
