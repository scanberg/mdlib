// CIRCLES (aromatic rings) as raycast tori: a circle inside each polygon, drawn with the sticks along its edges.
//
//   - major radius: the apothem, the smallest distance in the plane from the center to an edge, less the offset the dashed
//     partners have from their stick (stick.vert), at most a fraction of the apothem. The circle sits where the dashes of a
//     delocalized group do, and keeps clear of the sticks in an irregular ring (a pyrrole).
//   - tube radius: a fraction of the radius of the sticks, as the dashes
//   - dashes: none (a solid circle) or the dashes over each edge of a dashed circle, the circle of a ring of a fused
//     aromatic system. DASHED_PER_EDGE, or one where those would be shorter than the tube is thick (thick sticks), as in a
//     ring of the same size with bonds of IDEAL_EDGE and the same sticks: the number follows from the size of the ring and
//     the sticks alone, and does not change from frame to frame as the points move.
// It is not drawn when there is no room inside for the circle.
//
// The quad bounds the image of the box of the torus, half extents R + r in its plane and r along its normal, and is
// placed at the depth of the point of the box closest to the image plane (or at the near plane, if that is in front of
// it).

// Relative to the radius of the sticks (r), as the dashed partners of stick.vert
#define TUBE_RADIUS     0.33    // * r
#define OFFSET          1.9     // * u_spread * r, from the axes of the sticks to the axis of the tube
#define MAX_INSET       0.45    // * apothem, the most the offset may take...
#define MIN_GAP         0.5     // ...unless the tube would then come closer to a stick than this * its radius

// Dashed circles (circle.frag): dashes over each edge, the gaps centred on the points
#define DASHED_PER_EDGE 2u
#define DASH_FILL       0.5     // Of each dash and its gap, the dash (as circle.frag)
#define IDEAL_EDGE      1.39    // Å, of the ring the number of dashes is decided on
#define MIN_DASH        1.0     // * the diameter of the tube, the shortest dash (otherwise one dash per edge)

out VS_FS {
    flat vec3  center;          // View space
    flat vec3  normal;          // Unit, the points go counter clockwise about it
    flat vec3  tangent;         // Unit, in the plane towards the first point: the x axis of the frame of the torus
    flat vec2  radii;           // Major, tube
    flat vec4  angle[2];        // Of point k (in angle[k / 4][k % 4]) about the normal from the tangent, increasing from 0
    flat uvec4 color[2];        // RGBA8 of point k (in color[k / 4][k % 4])
    flat uint  count;
    flat uint  dashes;          // Over each edge, 0 for a solid circle
    flat uint  pick;
    flat uint  flags;
    flat vec3  view_vel;
    smooth vec3 view_pos;       // On the quad, the ray of the fragment starts here
} OUT;

// From the center of a ring to the axis of its circle, of the apothem a
float circle_radius(float a, float stick) {
    return a - max(min(OFFSET * u_spread * stick, MAX_INSET * a), stick + (1.0 + MIN_GAP) * TUBE_RADIUS * stick);
}

void main() {
    uint prim = quad_primitive();
    Polygon poly;
    if (prim == NONE || !polygon_load(prim, poly) || poly.count < 3) {
        cull();
        return;
    }
    int  n   = poly.count;
    vec3 c   = poly.center;
    vec3 nrm = poly.normal;
    vec3 tng = poly.tangent;
    vec3 bit = cross(nrm, tng);

    // Apothem: the smallest distance in the plane from the center to the line of an edge
    float apothem = 3.4e38;
    for (int k = 0; k < n; ++k) {
        vec3 a = poly.p[k] - c;
        vec3 b = poly.p[(k + 1) % n] - c;
        a -= nrm * dot(a, nrm);
        b -= nrm * dot(b, nrm);
        vec3 d = b - a;
        float dd = dot(d, d);
        if (dd > 0.0) {
            apothem = min(apothem, abs(dot(cross(a, d), nrm)) * inversesqrt(dd));
        }
    }

    // Thick sticks in a small ring: the circle keeps clear of them, or there is no room for it
    float r = TUBE_RADIUS * u_radius;
    float R = circle_radius(apothem, u_radius);
    if (!(r > 0.0) || !(R > 2.0 * r)) {
        cull();
        return;
    }

    // Dashes over each edge, from the ring of the same size with ideal bonds (in view space: scaled as the sticks are)
    uint dashes = 0u;
    if (poly.dashed) {
        float ideal = IDEAL_EDGE * u_view_scale / (2.0 * tan(PI / float(n)));
        float arc   = 2.0 * PI * circle_radius(ideal, u_radius) / float(n);
        float dash  = arc / float(DASHED_PER_EDGE) * DASH_FILL;
        dashes = dash >= MIN_DASH * 2.0 * r ? DASHED_PER_EDGE : 1u;
    }

    OUT.angle = vec4[2](vec4(0.0), vec4(0.0));
    OUT.color = uvec4[2](uvec4(0u), uvec4(0u));
    for (int k = 0; k < n; ++k) {
        vec3  q = poly.p[k] - c;
        float a = k > 0 ? atan(dot(q, bit), dot(q, tng)) : 0.0;
        OUT.angle[k / 4][k % 4] = a < 0.0 ? a + 2.0 * PI : a;
        OUT.color[k / 4][k % 4] = packUnorm4x8(poly.color[k]);
    }
    OUT.center   = c;
    OUT.normal   = nrm;
    OUT.tangent  = tng;
    OUT.radii    = vec2(R, r);
    OUT.count    = uint(n);
    OUT.dashes   = dashes;
    OUT.pick     = u_pick_prims + poly.id;
    OUT.flags    = poly.flags;
    OUT.view_vel = poly.view_vel;

    // The box of the torus in view space: half extents R + r along the tangent and bitangent, r along the normal
    vec3 ext = abs(tng) * (R + r) + abs(bit) * (R + r) + abs(nrm) * r;
    vec3 box_lo = c - ext;
    vec3 box_hi = c + ext;
    if (box_lo.z >= -u_near) {
        // Entirely in front of the near plane
        cull();
        return;
    }

    vec2 lo, hi;
#if ORTHO
    lo = box_lo.xy;
    hi = box_hi.xy;
#else
    if (box_hi.z > -u_near) {
        // Crosses the near plane: the part behind it, within the box in view space
        vec2 sx = box_support(box_lo, box_hi, vec2(1.0, 0.0));
        vec2 sy = box_support(box_lo, box_hi, vec2(0.0, 1.0));
        lo = vec2(sx.x, sy.x);
        hi = vec2(sx.y, sy.y);
    } else {
        // The corners of the oriented box, all behind the near plane: their images bound that of the box
        lo = vec2( 3.4e38);
        hi = vec2(-3.4e38);
        for (int i = 0; i < 8; ++i) {
            vec3 v = c + tng * (R + r) * ((i & 1) != 0 ? 1.0 : -1.0)
                       + bit * (R + r) * ((i & 2) != 0 ? 1.0 : -1.0)
                       + nrm * r       * ((i & 4) != 0 ? 1.0 : -1.0);
            lo = min(lo, image(v));
            hi = max(hi, image(v));
        }
    }
#endif
    lo -= MARGIN;
    hi += MARGIN;

    uint corner = uint(gl_VertexID) & 3u;
    vec2 at = vec2((corner & 1u) != 0u ? hi.x : lo.x, (corner & 2u) != 0u ? hi.y : lo.y);
    OUT.view_pos = unproject(at, min(box_hi.z, -u_near));
    emit_corner(OUT.view_pos);
}
