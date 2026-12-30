// POLYGONS. What circles and slabs are drawn from (md_gl_polygon_t): 2 to 7 points in order around it, which it follows in
// every frame. In view space:
//   - center: the centroid of the points
//   - normal: Newell's, the sum of the cross products of consecutive points about the center. Robust for a ring which is
//     puckered or in motion, and along the order of the points: they go counter clockwise about it. Two points have no plane
//     of their own, and get one through them.
//   - tangent: in the plane towards the first point
// It is not shown when one of its points is not, as for every primitive, nor when an edge is longer than u_max_d2 (across the
// periodic boundary) or it has no plane.

#define MAX_CORNERS 7

uniform UBUFFER u_polygons; // RGBA32UI, two per polygon: id | dashed << 28 | count << 29, then its points

struct Polygon {
    uint id;
    bool dashed;
    int  count;
    vec3 p    [MAX_CORNERS];
    vec4 color[MAX_CORNERS];
    vec3 center;
    vec3 normal;
    vec3 tangent;
    vec3 view_vel;      // The mean of its points
    uint flags;         // Those its points have in common
};

bool polygon_load(uint prim, out Polygon poly) {
    uvec4 e0 = FETCH(u_polygons, int(2u * prim + 0u));
    uvec4 e1 = FETCH(u_polygons, int(2u * prim + 1u));
    uint point[MAX_CORNERS] = uint[MAX_CORNERS](e0.y, e0.z, e0.w, e1.x, e1.y, e1.z, e1.w);
    int  n = int(e0.x >> 29u);
    if (n < 2) return false;

    // Not written in the struct: D3D, which WebGL is on Windows, writes no array of a struct by a variable index
    vec3 p[MAX_CORNERS];
    vec4 color[MAX_CORNERS];

    poly.id     = e0.x & ((1u << 28u) - 1u);
    poly.dashed = ((e0.x >> 28u) & 1u) != 0u;
    poly.count  = n;
    poly.flags  = 0xFFFFFFFFu;

    vec3 center   = vec3(0.0);
    vec3 xyz      = vec3(0.0);      // Of the points as they are, for the velocity
    vec3 velocity = vec3(0.0);
    for (int k = 0; k < MAX_CORNERS; ++k) {
        p[k]     = vec3(0.0);
        color[k] = vec4(0.0);
        if (k >= n) continue;
        uint flags;
        if (!point_shown(point[k], color[k], flags)) return false;
        poly.flags &= flags;
        vec3 w    = point_xyz(point[k]);
        p[k] = view_point(w);
        center   += p[k];
        xyz      += w;
        velocity += point_velocity(point[k]);
    }
    center /= float(n);

    vec3 N = vec3(0.0);
    for (int k = 0; k < n; ++k) {
        vec3 a = p[k];
        vec3 b = p[(k + 1) % n];
        vec3 e = b - a;
        if (u_max_d2 <= dot(e, e)) return false;
        N += cross(a - center, b - center);
    }
    vec3 q0 = p[0] - center;
    if (n == 2) {
        // The plane through its axis and the coordinate axis furthest from it
        vec3 e = p[1] - p[0];
        vec3 a = abs(e);
        N = cross(e, (a.x <= a.y && a.x <= a.z) ? vec3(1.0, 0.0, 0.0) : (a.y <= a.z ? vec3(0.0, 1.0, 0.0) : vec3(0.0, 0.0, 1.0)));
    }
    float N2    = dot(N, N);
    float size2 = dot(q0, q0);
    if (!(N2 > 1.0e-8 * size2 * size2)) return false;

    vec3 normal = N * inversesqrt(N2);
    q0 -= normal * dot(q0, normal);
    poly.p        = p;
    poly.color    = color;
    poly.center   = center;
    poly.normal   = normal;
    poly.tangent  = dot(q0, q0) > 0.0 ? normalize(q0) : normalize(cross(normal, abs(normal.x) < 0.9 ? vec3(1.0, 0.0, 0.0) : vec3(0.0, 1.0, 0.0)));
    poly.view_vel = view_velocity(xyz / float(n), velocity / float(n));
    return true;
}
