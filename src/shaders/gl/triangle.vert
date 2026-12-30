// TRIANGLES, as they are: a quad of the index buffer each, whose fourth corner lies on its third. The normals and colors of
// the points are blended across it. Without one (or one of 0) it has that of its plane.

uniform BUFFER u_triangle_normal; // RGB32F, HAS_NORMAL: per point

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
    uint corner = min(uint(gl_VertexID) & 3u, 2u);
    uint point[3];
    vec4 color[3];
    uint flags = NONE;
    for (int k = 0; k < 3; ++k) {
        point[k] = 3u * prim + uint(k);
        uint f;
        if (!point_shown(point[k], color[k], f)) {
            cull();
            return;
        }
        flags &= f;
    }

    vec3 xyz = point_xyz(point[corner]);
    vec3 normal = (u_has & HAS_NORMAL) != 0u ? FETCH(u_triangle_normal, int(point[corner])).xyz : vec3(0.0);
    if (normal == vec3(0.0)) {
        vec3 a = point_xyz(point[0]);
        normal = cross(point_xyz(point[1]) - a, point_xyz(point[2]) - a);
    }

    vf_view_coord  = view_point(xyz);
    vf_view_vel    = view_velocity(xyz, point_velocity(point[corner]));
    vf_color       = color[corner];
    vf_view_normal = mat3(u_world_to_view_normal) * instance_vector(normal);
    vf_pick        = u_pick_prims != NONE ? u_pick_prims + prim : point_pick(point[0]);
    vf_flags       = flags;
    gl_Position    = clip_position(u_view_to_clip * vec4(vf_view_coord, 1.0));
}
