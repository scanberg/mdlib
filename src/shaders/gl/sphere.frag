smooth in vec3 vf_view_pos;
flat   in vec4 vf_view_sphere;
flat   in vec3 vf_view_vel;
flat   in vec4 vf_color;
flat   in uint vf_pick;
flat   in uint vf_flags;
smooth in vec2 vf_uv;

void main() {
    vec3  center = vf_view_sphere.xyz;
    float radius = vf_view_sphere.w;

#if ORTHO
    float len = length(vf_uv);
    if (len > 1.0) discard;
    vec3 view_coord = vf_view_pos + vec3(0.0, 0.0, radius * sqrt(1.0 - len * len));
#else
    // From the eye, not from the quad. By the distance of the ray from the center rather than by the difference of their squared
    // distances from the eye: that has lost the hit by 0.01 where these are 200
    vec3  rd = normalize(vf_view_pos);
    float t  = dot(center, rd);
    vec3  d  = rd * t - center;
    float h  = radius * radius - dot(d, d);
    if (h < 0.0) discard;
    vec3 view_coord = rd * (t - sqrt(h));
    // Cut by the near plane. This is also what the line hits behind the eye
    if (view_coord.z > -u_near) discard;
#endif

    write_depth(view_coord);
    write_fragment(view_coord, vf_view_vel, (view_coord - center) / radius, vf_color, vf_pick, vf_flags);
}
