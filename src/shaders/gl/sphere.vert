// SPHERES. One quad per point that bounds the image of its sphere and lies in front of it. It holds the points of the image
// plane whose rays the fragment shader intersects with the sphere:
//   - perspective: the bounds of the projected sphere (Mara and McGuire 2013) on the plane of its nearest point;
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

// 2D Polyhedral Bounds of a Clipped, Perspective-Projected 3D Sphere. Michael Mara, Morgan McGuire. 2013
// Should work for asymmetric projection matrices
vec4 project_sphere(vec4 S, mat4 P) {
    vec2 cx = vec2(S.x, -S.z);
    vec2 vx = vec2(sqrt(dot(cx, cx) - S.w * S.w), S.w);
    vec2 minx = mat2(vx.x, -vx.y, vx.y, vx.x) * cx;
    vec2 maxx = mat2(vx.x, vx.y, -vx.y, vx.x) * cx;

    vec2 cy = vec2(S.y, -S.z);
    vec2 vy = vec2(sqrt(dot(cy, cy) - S.w * S.w), S.w);
    vec2 miny = mat2(vy.x, -vy.y, vy.y, vy.x) * cy;
    vec2 maxy = mat2(vy.x, vy.y, -vy.y, vy.x) * cy;

    return vec4(
        minx.x / minx.y * P[0][0] - P[2][0],
        maxx.x / maxx.y * P[0][0] - P[2][0],
        miny.x / miny.y * P[1][1] - P[2][1],
        maxy.x / maxy.y * P[1][1] - P[2][1]);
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
    // On the plane of the sphere's nearest point. Taken back to view space from its image and that depth rather than through
    // the inverse projection, which has few digits left for what is far away.
    float z      = sphere.z + r;
    vec4  aabb   = project_sphere(sphere, u_view_to_clip);
    vec2  ndc    = vec2(uv.x < 0.0 ? aabb.x : aabb.y, uv.y < 0.0 ? aabb.z : aabb.w);
    vec2  at     = (ndc + u_view_to_clip[2].xy) / vec2(u_view_to_clip[0][0], u_view_to_clip[1][1]);
    OUT.view_pos = vec3(at * -z, z);
    gl_Position  = clip_position(vec4(ndc, -u_view_to_clip[2][2] - u_view_to_clip[3][2] / z, 1.0));
#endif
}
