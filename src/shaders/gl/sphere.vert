// SPHERES. One quad per point that bounds the image of its sphere and lies in front of it. It holds the points of the image
// plane whose rays the fragment shader intersects with the sphere:
//   - perspective: the bounds of the projected sphere (Mara and McGuire 2013) on the plane of its nearest point, or on the near
//     plane if that is in front of it;
//   - orthographic: the square of its silhouette, moved to its nearest point.

out VS_FS {
    smooth vec3 view_pos;
    flat   vec4 view_sphere;
    flat   vec3 view_vel;
    flat   vec4 color;
    flat   uint pick;
    flat   uint flags;
    smooth vec2 uv;
} OUT;

// The bounds along one axis of the image plane z = -1 of the part of a sphere behind the near plane, (min, max): a is the
// center along that axis, z its depth coordinate (Mara and McGuire, "2D Polyhedral Bounds of a Clipped, Perspective-Projected
// 3D Sphere", 2013). In the plane of the axis and the view direction the sphere is a circle, and a bound is where a line
// through the eye touches it, or where the near plane cuts it if that point is in front of the near plane.
vec2 sphere_bounds(float a, float z, float r) {
    float cut = sqrt(max(r * r - (u_near + z) * (u_near + z), 0.0));
    vec2  s   = (a + vec2(-cut, cut)) / u_near;
    float c2  = a * a + z * z;
    if (c2 > r * r) {
        float t = sqrt(c2 - r * r);
        vec2  p = t * a + vec2(r, -r) * z;
        vec2  q = vec2(r, -r) * a - t * z;
        if (q.x * t > u_near * c2) s.x = p.x / q.x;
        if (q.y * t > u_near * c2) s.y = p.y / q.y;
    }
    return s;
}

void main() {
    uint point = quad_primitive();
    vec4 color;
    uint flags;
    float r;
    if (point == NONE || !point_shown(point, color, flags) || !((r = point_radius(point) * u_radius) > 0.0)) {
        cull();
        return;
    }

    vec3 xyz    = point_xyz(point);
    vec4 sphere = vec4(view_point(xyz), r);

    // All of it is in front of the near plane
    if (sphere.z - r > -u_near) {
        cull();
        return;
    }

    uint corner = uint(gl_VertexID) & 3u;
    vec2 uv = vec2((corner & 1u) != 0u ? 1.0 : -1.0, (corner & 2u) != 0u ? 1.0 : -1.0);

    OUT.view_sphere = sphere;
    OUT.view_vel    = view_velocity(xyz, point_velocity(point));
    OUT.color       = color;
    OUT.pick        = point_pick(point);
    OUT.flags       = flags;
    OUT.uv          = uv;

#if ORTHO
    OUT.view_pos = sphere.xyz + vec3(uv * r, 0.0);
    gl_Position  = clip_position(u_view_to_clip * vec4(OUT.view_pos + vec3(0.0, 0.0, r), 1.0));
#else
    // On the plane of the sphere's nearest point, or on the near plane for what reaches past it: beside the eye a sphere can be
    // in view while a part of it is behind the eye. Taken back to view space from its image and that depth rather than through
    // the inverse projection, which has few digits left for what is far away.
    float z      = min(sphere.z + r, -u_near);
    vec2  bx     = sphere_bounds(sphere.x, sphere.z, r);
    vec2  by     = sphere_bounds(sphere.y, sphere.z, r);
    vec2  scale  = vec2(u_view_to_clip[0][0], u_view_to_clip[1][1]);
    vec2  image  = vec2(uv.x < 0.0 ? bx.x : bx.y, uv.y < 0.0 ? by.x : by.y);
    vec2  ndc    = clamp(image * scale - u_view_to_clip[2].xy, -1.0, 1.0);
    vec2  at     = (ndc + u_view_to_clip[2].xy) / scale;
    OUT.view_pos = vec3(at * -z, z);
    gl_Position  = clip_position(vec4(ndc, min(-u_view_to_clip[2][2] - u_view_to_clip[3][2] / z, 1.0 - 1.0e-6), 1.0));
#endif
}
