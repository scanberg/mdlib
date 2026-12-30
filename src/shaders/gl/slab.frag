// SLABS raycast within the quads of slab.vert: the Minkowski sum of a convex polygon (z = 0 in the frame of the slab)
// with a sphere of radius u_radius, its faces moved in to the half thickness u_plate. Everything is exact and closed
// form: the rim is a capsule along each edge, the faces are the planes z = +-u_plate within the polygon, and the nearest
// hit of the ray with any of them is the surface. A slab of n corners costs n capsule and two plane intersections.
//
// The polygon is taken to be convex (a ring of a sugar or a base, projected on its plane): a point is within it when it
// is to the left of every edge, which go counter clockwise. A concave one would get its plate filled in at the concave
// corners, under the rim. A slab of two corners has no plate, its rim is the one capsule between them.

flat   in vec3 vf_center;
flat   in vec3 vf_normal;
flat   in vec3 vf_tangent;
flat   in vec4 vf_corner[4];
flat   in uint vf_count;
flat   in vec4 vf_color;
flat   in uint vf_pick;
flat   in uint vf_flags;
flat   in vec3 vf_view_vel;
smooth in vec3 vf_view_pos;

vec2 corner_pos(int k) {
    vec4 c = vf_corner[k / 2];
    return (k % 2) == 0 ? c.xy : c.zw;
}

float cross2(vec2 a, vec2 b) {
    return a.x * b.y - a.y * b.x;
}

void main() {
    // The ray of the fragment, from its point on the quad, which is in front of the slab, in the frame of the slab
    vec3 ro    = vf_view_pos;
    vec3 rd    = ray_direction(ro);
    mat3 basis = mat3(vf_tangent, cross(vf_normal, vf_tangent), vf_normal);
    vec3 lo    = (ro - vf_center) * basis;      // transpose(basis) * v: view -> local
    vec3 ld    = rd * basis;

    int   n = int(vf_count);
    float r = u_radius;
    float h = clamp(u_plate, 0.0, r);

    float t_hit = 3.4e38;
    vec3  n_hit = vec3(0.0);

    // The plates: the face the ray comes from, within the polygon
    if (n >= 3 && abs(ld.z) > 1.0e-6) {
        float side = lo.z > 0.0 ? 1.0 : -1.0;
        float t = (side * h - lo.z) / ld.z;
        if (t > 0.0) {
            vec2 pt = lo.xy + ld.xy * t;
            bool inside = true;
            for (int k = 0; k < n; ++k) {
                vec2 a = corner_pos(k);
                vec2 b = corner_pos((k + 1) % n);
                if (cross2(b - a, pt - a) < 0.0) {
                    inside = false;
                }
            }
            if (inside) {
                t_hit = t;
                n_hit = vec3(0.0, 0.0, side);
            }
        }
    }

    // The rim, one edge between two corners
    int edges = n == 2 ? 1 : n;
    for (int k = 0; k < edges; ++k) {
        vec3 a = vec3(corner_pos(k), 0.0);
        vec3 b = vec3(corner_pos((k + 1) % n), 0.0);
        float t = capsule_intersect(lo, ld, a, b, r);
        if (t > 0.0 && t < t_hit) {
            vec3  p  = lo + ld * t;
            vec3  ba = b - a;
            float s  = clamp(dot(p - a, ba) / max(dot(ba, ba), 1.0e-12), 0.0, 1.0);
            t_hit = t;
            n_hit = (p - (a + ba * s)) / r;
        }
    }

    if (t_hit >= 3.0e38) {
        discard;
    }

    vec3 view_coord = vf_center + basis * (lo + ld * t_hit);
    write_depth(view_coord);
    write_fragment(view_coord, vf_view_vel, normalize(basis * n_hit), vf_color, vf_pick, vf_flags);
}
