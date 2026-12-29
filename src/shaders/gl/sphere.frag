in VS_FS {
    smooth vec3 view_pos;
    flat   vec4 view_sphere;
    flat   vec3 view_vel;
    flat   vec4 color;
    flat   uint pick;
    flat   uint flags;
    smooth vec2 uv;
} IN;

void main() {
    vec3  center = IN.view_sphere.xyz;
    float radius = IN.view_sphere.w;

#if ORTHO
    float len = length(IN.uv);
    if (len > 1.0) discard;
    vec3 view_coord = IN.view_pos + vec3(0.0, 0.0, radius * sqrt(1.0 - len * len));
#else
    // From the eye, not from the quad
    vec3  rd = normalize(IN.view_pos);
    float b  = dot(-center, rd);
    float h  = b * b - (dot(center, center) - radius * radius);
    if (h < 0.0) discard;
    vec3 view_coord = rd * (-b - sqrt(h));
    // Cut by the near plane. This is also what the line hits behind the eye
    if (view_coord.z > -u_near) discard;
#endif

    write_depth(view_coord);
    write_fragment(view_coord, IN.view_vel, (view_coord - center) / radius, IN.color, IN.pick, IN.flags);
}
