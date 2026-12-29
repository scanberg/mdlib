// TRIANGLES, as they are: a quad of the index buffer each, whose fourth corner lies on its third. The normals and colors of
// the points are blended across it. Without one (or one of 0) it has that of its plane.

uniform samplerBuffer u_triangle_normal;    // RGB32F, HAS_NORMAL: per point

out VS_FS {
    smooth vec3 view_coord;
    smooth vec3 view_vel;
    smooth vec4 color;
    smooth vec3 view_normal;
    flat   uint pick;
    flat   uint flags;
} OUT;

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
    vec3 normal = (u_has & HAS_NORMAL) != 0u ? texelFetch(u_triangle_normal, int(point[corner])).xyz : vec3(0.0);
    if (normal == vec3(0.0)) {
        vec3 a = point_xyz(point[0]);
        normal = cross(point_xyz(point[1]) - a, point_xyz(point[2]) - a);
    }

    OUT.view_coord  = view_point(xyz);
    OUT.view_vel    = view_velocity(xyz, point_velocity(point[corner]));
    OUT.color       = color[corner];
    OUT.view_normal = mat3(u_world_to_view_normal) * instance_vector(normal);
    OUT.pick        = u_pick_prims != NONE ? u_pick_prims + prim : point_pick(point[0]);
    OUT.flags       = flags;
    gl_Position     = clip_position(u_view_to_clip * vec4(OUT.view_coord, 1.0));
}
