// SLABS: flat rounded polygons through points, the rings of a cartoon (the sugars and bases of nucleic acids), raycast
// within quads by slab.frag.
//
// The solid is the Minkowski sum of the polygon, its corners projected on its plane, with a sphere of radius u_radius, with
// its faces moved in to the half thickness u_plate: a rim of capsules along the edges and a plate between them. With
// u_plate = u_radius the faces are flat, with less the plate is recessed within the rim. Two corners make a capsule between
// them (a stick). Its color is that of its first corner.
//
// The slab lies within the convex hull of the spheres of radius u_radius at its corners (in the plane), and its image
// within the hull of their images (a central projection keeps convex hulls in front of the eye). The quad is the
// rectangle about those images along the principal axis of the images of the corners, or along the axes of the screen
// if that is smaller, its sides tangent to the outlines of the spheres. slab.frag tests every edge of a slab for each
// fragment, hit or not, so the cost is in the area of the quad: a ring at an angle to the screen, or a stick, fills a
// rectangle along the screen axes poorly (about 38% of it was hit, measured over random orientations; along its principal
// axis 75% for a ring and 95% for a stick). Across the near plane, the box of the spheres bounds it instead.
// The quad lies at the depth of the point of the spheres closest to the image plane (or at the near plane, if that is in
// front of it).

out VS_FS {
    flat vec3  center;          // View space
    flat vec3  normal;          // Unit, the corners go counter clockwise about it
    flat vec3  tangent;         // Unit, in the plane towards the first corner
    flat vec4  corner[4];       // The corners in the plane, (x, y) of corner 2i in .xy and of 2i + 1 in .zw
    flat uint  count;
    flat vec4  color;
    flat uint  pick;
    flat uint  flags;
    flat vec3  view_vel;
    smooth vec3 view_pos;       // On the quad, the ray of the fragment starts here
} OUT;

void main() {
    uint prim = quad_primitive();
    Polygon poly;
    if (prim == NONE || !polygon_load(prim, poly)) {
        cull();
        return;
    }
    int   n   = poly.count;
    float r   = u_radius;
    vec3  c   = poly.center;
    vec3  tng = poly.tangent;
    vec3  bit = cross(poly.normal, tng);

    // The corners in the plane, and the box of the spheres about them
    vec3 p[MAX_CORNERS];
    vec3 box_lo = vec3( 3.4e38);
    vec3 box_hi = vec3(-3.4e38);
    OUT.corner = vec4[4](vec4(0.0), vec4(0.0), vec4(0.0), vec4(0.0));
    for (int k = 0; k < MAX_CORNERS; ++k) {
        p[k] = c;
        if (k >= n) continue;
        vec3 d = poly.p[k] - c;
        vec2 q = vec2(dot(d, tng), dot(d, bit));
        OUT.corner[k / 2][2 * (k % 2) + 0] = q.x;
        OUT.corner[k / 2][2 * (k % 2) + 1] = q.y;
        p[k]   = c + tng * q.x + bit * q.y;
        box_lo = min(box_lo, p[k] - r);
        box_hi = max(box_hi, p[k] + r);
    }
    if (box_lo.z >= -u_near) {
        // Entirely in front of the near plane
        cull();
        return;
    }

    OUT.center   = c;
    OUT.normal   = poly.normal;
    OUT.tangent  = tng;
    OUT.count    = uint(n);
    OUT.color    = poly.color[0];
    OUT.pick     = u_pick_prims + poly.id;
    OUT.flags    = poly.flags;
    OUT.view_vel = poly.view_vel;

    // The rectangle (g, gp) of the image: (sg, st) its extents along g and gp
    vec2 g  = vec2(1.0, 0.0);
    vec2 gp = vec2(0.0, 1.0);
    vec2 sg, st;
#if !ORTHO
    if (box_hi.z > -u_near) {
        // Crosses the near plane: the part behind it, within the box in view space
        sg = box_support(box_lo, box_hi, g);
        st = box_support(box_lo, box_hi, gp);
    } else
#endif
    {
        // The principal axis of the images of the corners
        vec2 mean = vec2(0.0);
        for (int k = 0; k < n; ++k) mean += image(p[k]);
        mean /= float(n);
        vec3 m2 = vec3(0.0);    // xx, yy, xy
        for (int k = 0; k < n; ++k) {
            vec2 d = image(p[k]) - mean;
            m2 += vec3(d.x * d.x, d.y * d.y, d.x * d.y);
        }
        float angle = 0.5 * atan(2.0 * m2.z, m2.x - m2.y + 1.0e-30);
        vec2  dir[2] = vec2[2](vec2(cos(angle), sin(angle)), vec2(1.0, 0.0));
        float best = 3.4e38;
        for (int i = 0; i < 2; ++i) {
            vec2 u  = dir[i];
            vec2 v  = vec2(-u.y, u.x);
            vec2 su = vec2(3.4e38, -3.4e38);
            vec2 sv = vec2(3.4e38, -3.4e38);
            for (int k = 0; k < n; ++k) {
                vec2 a = sphere_support(p[k], r, u);
                vec2 b = sphere_support(p[k], r, v);
                su = vec2(min(su.x, a.x), max(su.y, a.y));
                sv = vec2(min(sv.x, b.x), max(sv.y, b.y));
            }
            float area = (su.y - su.x) * (sv.y - sv.x);
            if (area < best) {
                best = area;
                g = u; gp = v; sg = su; st = sv;
            }
        }
    }
    sg += vec2(-MARGIN, MARGIN);
    st += vec2(-MARGIN, MARGIN);

    uint corner = uint(gl_VertexID) & 3u;
    vec2 at = ((corner & 1u) != 0u ? sg.y : sg.x) * g + ((corner & 2u) != 0u ? st.y : st.x) * gp;
    OUT.view_pos = unproject(at, min(box_hi.z, -u_near));
    emit_corner(OUT.view_pos);
}
