// STICKS: anything between two points, bonds of every kind and the dashed lines beside and between them, as raycast
// impostors. What one looks like is its style (md_gl_stick_style_t): a radius, a dash and a gap relative to u_radius, and a
// shape. A style of no radius is not drawn.
//
//   ROUND     A capsule, the cylinder of the stick with a half sphere at each end. Dashed: dashes between the joints, the
//             spheres of radius u_radius at the points, which a solid one has too (also where nothing else gives one).
//   CYLINDER  Dashes with flat ends, or one solid one, between the spheres at the points (DASHED LINES), and no joints.
//   DOUBLE,   Two or three thinner sticks side by side in the plane of the surroundings of the stick (bond_side): up to two
//   TRIPLE    points per end (its refs), each end weighed by how planar it is in the frame shown. Without a plane (O=O, the
//             C=O of CO2, a triple bond, one between pyramidal ends) they are perpendicular to the view. They stay within
//             u_spread times the radius of the stick, and it keeps the joints: with a u_spread of 1 the thinner sticks end
//             within them.
//   PARTNER   The thin dashed line beside a stick, on the side its refs give (a point next to either end), within the group
//             of a delocalized bond. Its ends are inset to where the partners of the neighbouring sticks at the same offset
//             meet, as on an inner polygon, and a little more. It colors and picks as the part of the stick it spans.
//   CONE      From the radius of its first point to that of its second, times that of its style, with flat ends.
//   GAP       A dashed line from 5/6 of the way from ref.x to its first point, to the same from ref.y at its second: where the
//             spline of a chain ends (its uniform cubic B-spline at the clamped end of a chain), so that the line starts at
//             the end of a cartoon rather than a little past it. A ref which is the point itself starts at the point. All of
//             it picks as the gap.
//
// DASHED LINES. A line is given by the lengths of its dashes and of the gaps between them, never by a number of dashes. One
// of length L gets the number n that comes closest to them, n = round((L + gap) / (dash + gap)), at least 2: the first
// starts at one end and the last ends at the other, the dashes and gaps stretched or shrunk alike by
// L / (n dash + (n - 1) gap) to fit. So no dash is cut off at an end, and each kind of line keeps a look of its own at any
// length. The line of a ROUND or a CYLINDER runs between the spheres at its points (u_end_radius, u_end_radius_scale): from
// where the rim of its first dash meets the one to where that of its last meets the other, so that no dash is hidden in a
// sphere and none stands off from it.
//
// THE QUAD bounds the image of the capsule around the segment (all points within the radius of it), which contains the solid
// cylinder and its dashes. It is a trapezoid in the image plane:
//   - The long sides are the two planes through the eye that are tangent to the capsule. They are parallel to the
//     axis and touch the infinite cylinder of the stick, so they are the exact outline of its body.
//   - The short sides are perpendicular to the bisector of the long sides and tangent to the outline of the end
//     spheres. The capsule lies in the wedge of the long sides, which opens away from its apex (the vanishing point of
//     the axis), so the short sides cut the wedge before the apex and the trapezoid is convex.
// The capsule is the convex hull of its end spheres, and a central projection keeps convex hulls for points in front
// of the eye, so the trapezoid bounds its image. Where the trapezoid is larger than the rectangle of the same
// orientation bounding both spheres (the eye close to the axis, where the long sides diverge), the rectangle is used
// instead, as it is when there are no tangent planes (the eye within the radius of the axis).
// In orthographic projection the image is a stadium and the quad is its bounding rectangle, which is exact.
// It is placed at the depth of the point of the capsule closest to the image plane, or at the near plane if that is in front
// of it.

// md_gl_stick_shape_t, and as the fragment shader has them
#define SHAPE_ROUND     0
#define SHAPE_CYLINDER  1
#define SHAPE_DOUBLE    2
#define SHAPE_TRIPLE    3
#define SHAPE_PARTNER   4
#define SHAPE_GAP       5
#define SHAPE_CONE      6
#define SHAPE_DASHED    7       // ROUND with dashes

// Relative to the radius of the stick (r) and to the envelope of the thinner sticks (u_spread * r)
#define DOUBLE_RADIUS   0.42    // * envelope
#define TRIPLE_RADIUS   0.28    // * envelope
#define PARTNER_OFFSET  1.9     // * envelope, axis to axis
#define PARTNER_GAP     0.08    // * length of the stick, added to the inset of either end

uniform usamplerBuffer u_index;         // RG32UI, HAS_INDEX: the points of each. Consecutive ones without
uniform usamplerBuffer u_stick_style;   // R32UI, HAS_STYLE: its style | the index of its refs << 4
uniform usamplerBuffer u_stick_ref;     // RGBA32UI, by that index, or without styles by that of the stick

out VS_FS {
    flat vec3  pa;
    flat vec3  pb;
    flat float radius;                  // Of the capsule, or of the joints
    flat int   shape;
    flat vec4  color[2];
    flat vec3  view_vel[2];
    flat uint  flags[2];                // Of the points, a half each
    flat uint  pick_point[2];
    flat uint  pick;                    // NONE for as its points
    flat vec3  side;                    // DOUBLE, TRIPLE: unit, perpendicular to the axis, in the plane of the stick
    flat vec2  sub;                     // DOUBLE, TRIPLE: (offset, radius) of the thinner sticks. CONE: the radius at either end.
                                        // Else the part of the stick drawn, in [0, 1]
    flat uint  dash_count;              // 0 for none
    flat vec4  dash;                    // Of the dashes: radius, the fraction of the period they cover, and where they
                                        // start and end, as the fractions of the length of the line before and after
    smooth vec3 view_pos;               // On the quad, the ray of the fragment starts here
} OUT;

// Unit direction perpendicular to the axis ax and to the view of the stick (pa, pb)
vec3 view_side(vec3 ax, vec3 pa, vec3 pb) {
#if ORTHO
    vec3 v = vec3(0.0, 0.0, 1.0);
#else
    vec3 v = -0.5 * (pa + pb);
#endif
    vec3 s = cross(ax, v);
    if (dot(s, s) <= 1.0e-12 * dot(v, v)) {
        s = cross(ax, abs(ax.x) < 0.9 ? vec3(1.0, 0.0, 0.0) : vec3(0.0, 1.0, 0.0));
    }
    return normalize(s);
}

// A surrounding point (NONE for none) of the end at p, as a vector c from it. One farther than a stick can be long is
// across the periodic boundary, and does not count.
bool surrounding(uint ref, vec3 p, out vec3 c) {
    c = vec3(0.0);
    if (ref == NONE) return false;
    c = view_point(point_xyz(ref)) - p;
    return dot(c, c) < u_max_d2;
}

// Unit direction in the plane of the stick (axis ax), perpendicular to the axis, for the side of a dashed partner. The
// normal of the plane is the sum of the normals the surroundings give, aligned. A surrounding point within 6 degrees of
// the axis gives none; without a plane, perpendicular to the view.
vec3 plane_side(vec3 ax, vec3 pa, vec3 pb, vec3 ca, vec3 cb, bool has_a, bool has_b) {
    vec3  n  = vec3(0.0);
    float c2 = 0.0;
    if (has_a) {
        n = cross(ax, ca);
        c2 = dot(ca, ca);
    }
    if (has_b) {
        vec3 nb = cross(ax, cb);
        n += dot(n, nb) < 0.0 ? -nb : nb;
        c2 = max(c2, dot(cb, cb));
    }
    if (c2 > 0.0 && dot(n, n) > 0.01 * c2) {
        return normalize(cross(n, ax));
    }
    return view_side(ax, pa, pb);
}

// The weight of the side perpendicular to the view (bond_side): about that of one surrounding point 8 degrees off the
// axis, sin^2
#define VIEW_SIDE_WEIGHT 0.02

// The line of c perpendicular to the axis, as its doubled angle in the basis (u, v) of the plane perpendicular to the
// axis, of length sin^2 of the angle between c and the axis: lines of opposite directions are the same
vec2 doubled_angle(vec3 c, vec3 u, vec3 v) {
    float x = dot(c, u);
    float y = dot(c, v);
    return vec2(x * x - y * y, 2.0 * x * y) / dot(c, c);
}

// The lines the surroundings (ref, up to two) of the end at p give, as doubled angles (doubled_angle). Two count as
// much as the end is planar: fully while the bond is within 10 degrees of their plane, not at all past 30. An end that
// is pyramidal in the frame shown has no plane of its own (an sp3 center, whatever the order of the bond says).
vec2 end_lines(vec3 ax, vec3 p, uvec2 ref, vec3 u, vec3 v) {
    vec3 c0, c1;
    bool has0 = surrounding(ref.x, p, c0);
    bool has1 = surrounding(ref.y, p, c1);
    vec2 s = vec2(0.0);
    if (has0) s += doubled_angle(c0, u, v);
    if (has1) s += doubled_angle(c1, u, v);
    if (has0 && has1) {
        // sin of the angle between the bond and the plane of the two (0 for two in a line, whose plane any is)
        vec3  m = cross(c0, c1);
        float sin_out = abs(dot(ax, m)) * inversesqrt(max(dot(m, m), 1.0e-20));
        s *= 1.0 - smoothstep(0.17, 0.5, sin_out);
    }
    return s;
}

// Unit direction of the thinner sticks of a DOUBLE or a TRIPLE (axis ax, ends pa and pb), perpendicular to the axis:
// in the plane of the sp2 centers. Its sign is of no consequence, the sticks lie symmetrically about the axis. ref: two
// surrounding points of either end, none for a triple bond.
// Each surrounding point gives a line, the plane of the stick and the point, and the lines are averaged as such: as
// doubled angles about the axis, weighted by sin^2 of the angle to the axis (end_lines). So cis and trans substituents
// agree, an end twisted against the other moves the side smoothly instead of flipping it, a point close to the axis
// fades out, and a pyramidal end gives nothing. The side perpendicular to the view is a weak line of its own: it takes
// over where the surroundings give none (a triple bond, O=O, the C=O of CO2), and the plane fades into it rather than
// switching where they give little.
vec3 bond_side(vec3 ax, vec3 pa, vec3 pb, uvec4 ref) {
    vec3 u = view_side(ax, pa, pb);
    vec3 v = cross(ax, u);
    vec2 s = vec2(VIEW_SIDE_WEIGHT, 0.0) + end_lines(ax, pa, ref.xy, u, v) + end_lines(ax, pb, ref.zw, u, v);
    // Half the angle of s: (cos, sin) of it is along (|s| + s.x, s.y) and along (s.y, |s| - s.x), the larger of the two
    float l = length(s);
    vec2  h = s.x >= 0.0 ? vec2(l + s.x, s.y) : vec2(s.y, l - s.x);
    float hh = dot(h, h);
    if (!(hh > 0.0)) return u;
    h *= inversesqrt(hh);
    return h.x * u + h.y * v;
}

// 1 / tan(angle / 2) for the angle at an end between the bond (u, unit) and its surrounding point (c): where the
// parallels to the two bonds at the same distance on the inside meet, along the bond, per unit of distance. 1 / tan(60)
// without one.
float inset_factor(vec3 u, vec3 c, bool has) {
    if (!has) return 0.57735;
    float cos_angle = clamp(dot(u, c) * inversesqrt(dot(c, c)), -0.999, 0.999);
    return sqrt((1.0 + cos_angle) / (1.0 - cos_angle));
}

// Where the dashes of radius rd of a line start, from its point: where their rim meets the sphere there (u_end_radius, or
// u_end_radius_scale times the radius of the point), 0 without one
float dash_inset(uint point, float rd) {
    float re = max(u_end_radius, u_end_radius_scale * point_radius(point));
    return sqrt(max(re * re - rd * rd, 0.0));
}

// DASHED LINES: the dashes of radius rd, of length dash with gap between them, over the line of length len less ia at its
// start and ib at its end. A dash length of 0 or less is one solid dash. Between spheres (ia, ib) too short a line, not half
// a dash, is left out: the spheres all but touch.
void set_dashes(float len, float rd, float dash, float gap, float ia, float ib) {
    float span = len - ia - ib;
    uint  n;
    float fill;
    if (!(dash > 0.0)) {
        n = span > 0.0 ? 1u : 0u;
        fill = 1.0;
    } else {
        gap  = max(gap, 0.0);
        fill = dash / (dash + gap);
        bool left_out = span <= 0.0 || (ia + ib > 0.0 && span <= 0.5 * dash);
        n = left_out ? 0u : uint(clamp(floor((span + gap) / (dash + gap) + 0.5), 2.0, 4096.0));
    }
    OUT.dash_count = n;
    OUT.dash = vec4(rd, fill, ia / len, ib / len);
}

void main() {
    uint prim = quad_primitive();
    if (prim == NONE) {
        cull();
        return;
    }

    uint  word  = (u_has & HAS_STYLE) != 0u ? texelFetch(u_stick_style, int(prim)).x : 0u;
    uint  entry = (u_has & HAS_STYLE) != 0u ? word >> 4u : prim;
    vec4  style = u_style[word & 15u];
    int   shape = int(style.w);
    float r     = u_radius * style.x;
    uvec2 pair  = (u_has & HAS_INDEX) != 0u ? texelFetch(u_index, int(prim)).xy : uvec2(2u * prim, 2u * prim + 1u);

    vec2  cone  = vec2(r);
    if (shape == SHAPE_CONE) {
        cone *= vec2(point_radius(pair.x), point_radius(pair.y));
        r = max(cone.x, cone.y);
    }

    vec4 color_a, color_b;
    uint flags_a, flags_b;
    if (!(r > 0.0) || !point_shown(pair.x, color_a, flags_a) || !point_shown(pair.y, color_b, flags_b)) {
        cull();
        return;
    }

    vec3 xa = point_xyz(pair.x);
    vec3 xb = point_xyz(pair.y);
    vec3 va = point_velocity(pair.x);
    vec3 vb = point_velocity(pair.y);
    uvec4 ref = uvec4(NONE);
    if (SHAPE_DOUBLE <= shape && shape <= SHAPE_GAP) {
        ref = texelFetch(u_stick_ref, int(entry));
    }
    if (shape == SHAPE_GAP) {
        xa = (5.0 * xa + point_xyz(ref.x)) * (1.0 / 6.0);
        xb = (5.0 * xb + point_xyz(ref.y)) * (1.0 / 6.0);
        va = (5.0 * va + point_velocity(ref.x)) * (1.0 / 6.0);
        vb = (5.0 * vb + point_velocity(ref.y)) * (1.0 / 6.0);
    }

    vec3  pa = view_point(xa);
    vec3  pb = view_point(xb);
    vec3  d  = pb - pa;
    float d2 = dot(d, d);
    if (d2 <= 0.0 || u_max_d2 <= d2) {
        cull();
        return;
    }
    float len = sqrt(d2);

    // What it picks as: a partner as its stick and a gap as what it is of, which their refs name
    uint id = (shape == SHAPE_PARTNER || shape == SHAPE_GAP) ? ref.z : prim;
    OUT.pick          = u_pick_prims != NONE ? u_pick_prims + id : NONE;
    OUT.pick_point[0] = point_pick(pair.x);
    OUT.pick_point[1] = point_pick(pair.y);
    OUT.color[0]      = color_a;
    OUT.color[1]      = color_b;
    OUT.flags[0]      = flags_a;
    OUT.flags[1]      = flags_b;
    OUT.view_vel[0]   = view_velocity(xa, va);
    OUT.view_vel[1]   = view_velocity(xb, vb);
    OUT.side          = vec3(0.0);
    OUT.sub           = vec2(0.0, 1.0);
    OUT.dash_count    = 0u;
    OUT.dash          = vec4(0.0);

    float dash  = style.y * u_radius;
    float gap   = style.z * u_radius;
    float joint = r;            // The quad is of the radius r, which is at least that of the joints
    if (shape == SHAPE_ROUND) {
        if (dash > 0.0) {
            shape = SHAPE_DASHED;
            set_dashes(len, r, dash, gap, dash_inset(pair.x, r), dash_inset(pair.y, r));
            r = joint = u_radius;
        }
    } else if (shape == SHAPE_CYLINDER) {
        set_dashes(len, r, dash, gap, dash_inset(pair.x, r), dash_inset(pair.y, r));
        if (OUT.dash_count == 0u) {
            // Within the spheres at its points
            cull();
            return;
        }
    } else if (shape == SHAPE_DOUBLE || shape == SHAPE_TRIPLE) {
        float envelope = u_spread * r;
        float rs = (shape == SHAPE_DOUBLE ? DOUBLE_RADIUS : TRIPLE_RADIUS) * envelope;
        OUT.side = bond_side(d / len, pa, pb, ref);
        OUT.sub  = vec2(envelope - rs, rs);
        r = max(envelope, joint);
    } else if (shape == SHAPE_PARTNER) {
        // On the side of its surroundings, in their plane
        vec3 ax = d / len;
        vec3 ca, cb;
        bool has_a = surrounding(ref.x, pa, ca);
        bool has_b = surrounding(ref.y, pb, cb);
        vec3 side = plane_side(ax, pa, pb, ca, cb, has_a, has_b);
        if ((has_a && dot(side, ca) < 0.0) || (!has_a && has_b && dot(side, cb) < 0.0)) {
            side = -side;
        }
        float fa = inset_factor( ax, ca, has_a);
        float fb = inset_factor(-ax, cb, has_b);
        // Not past a fraction of the inradius of the ring, len / 2 * tan(angle / 2) for a regular one
        float offset = min(PARTNER_OFFSET * u_spread * u_radius, 0.225 * len / max(fa, fb));
        float ia = offset * fa + PARTNER_GAP * len;
        float ib = offset * fb + PARTNER_GAP * len;
        float k  = min(1.0, 0.8 * len / (ia + ib));
        ia *= k;
        ib *= k;
        OUT.sub = vec2(ia / len, 1.0 - ib / len);
        // From here on the primitive is the partner
        pa = pa + side * offset + ax * ia;
        pb = pb + side * offset - ax * ib;
        d  = pb - pa;
        d2 = dot(d, d);
        set_dashes(sqrt(d2), r, dash, gap, 0.0, 0.0);
    } else if (shape == SHAPE_CONE) {
        OUT.sub = cone;
    } else {
        set_dashes(len, r, dash, gap, 0.0, 0.0);
    }
    OUT.pa     = pa;
    OUT.pb     = pb;
    OUT.radius = joint;
    OUT.shape  = shape;

    // THE QUAD. re are the radii of the spheres at the ends, whose hull holds what is drawn: those of the capsule, or of a cone
    vec2 re = shape == SHAPE_CONE ? cone : vec2(r);

    // Extent along z
    float z_front = max(pa.z + re.x, pb.z + re.y);
    float z_back  = min(pa.z - re.x, pb.z - re.y);
    if (z_back >= -u_near) {
        // Entirely in front of the near plane
        cull();
        return;
    }
    // The quad is in front of the part of the capsule which is behind the near plane: the part in front is clipped
    float z_quad = min(z_front, -u_near);

    float margin = MARGIN;

    // Corner: (s, t) in the basis (g, gp) of the image plane
    uint corner = uint(gl_VertexID) & 3u;
    bool hi = (corner & 1u) != 0u;
    bool up = (corner & 2u) != 0u;
    vec2 g, gp;
    float s, t;

#if ORTHO
    // The image is the stadium of the segment (pa.xy, pb.xy) and the radius (of a cone, a hull of two circles)
    vec2 a2 = pa.xy;
    vec2 b2 = pb.xy;
    vec2 ab = b2 - a2;
    float lab = length(ab);
    g  = lab > 1.0e-6 * r ? ab / lab : vec2(1.0, 0.0);
    gp = vec2(-g.y, g.x);
    float sa = dot(a2, g);
    float sb = dot(b2, g);
    float ta = dot(a2, gp);
    float tb = dot(b2, gp);
    s = hi ? max(sa + re.x, sb + re.y) + margin : min(sa - re.x, sb - re.y) - margin;
    t = up ? max(ta + re.x, tb + re.y) + margin : min(ta - re.x, tb - re.y) - margin;
#else
    // A capsule that crosses the near plane may extend behind the eye, where its image is unbounded. The part behind
    // the near plane lies within the capsule of the part of the axis behind z = -u_near + r (other points of the axis are
    // farther than r from it), and that within its box. The image of the box clipped at the near plane is bounded.
    bool crossing = z_front > -u_near;
    vec3 box_lo, box_hi;
    if (crossing) {
        float zc = -u_near + r;
        vec3 ca = pa;
        vec3 cb = pb;
        if (ca.z > zc) ca = mix(ca, cb, (ca.z - zc) / (ca.z - cb.z));
        if (cb.z > zc) cb = mix(cb, ca, (cb.z - zc) / (cb.z - ca.z));
        box_lo = min(ca, cb) - r;
        box_hi = max(ca, cb) + r;
    }

    vec3 ax = d * inversesqrt(d2);
    vec3 w  = pa - ax * dot(pa, ax);    // From the eye to the closest point of the axis
    float h2 = dot(w, w);

    bool trapezoid = false;
    vec2 n_lo, n_up;    // Unit inward normals of the long sides, n.x >= c, which bound t from below and above
    float c_lo, c_up;

    if (re.x == re.y && h2 > r * r * 1.0001) {
        // Planes through the eye at distance r from the axis and parallel to it: N.X = 0 with
        // N = (r e1 +- sqrt(h^2 - r^2) e2) / h. N.X = r on the axis, so the capsule is in N.X >= 0, which is N.xy.x >= N.z
        // in the image (X = (x, -1) * depth) for the points in front of the eye.
        float h  = sqrt(h2);
        vec3  e1 = w / h;
        vec3  e2 = cross(ax, e1);
        vec3  N0 = (r * e1 + sqrt(h2 - r * r) * e2) / h;
        vec3  N1 = (r * e1 - sqrt(h2 - r * r) * e2) / h;
        float l0 = length(N0.xy);
        float l1 = length(N1.xy);
        if (l0 > 1.0e-4 && l1 > 1.0e-4) {
            vec2 n0 = N0.xy / l0;
            vec2 n1 = N1.xy / l1;
            // The wedge n0.x >= c0, n1.x >= c1 opens along n0 + n1, away from its apex
            vec2 bis = n0 + n1;
            g  = dot(bis, bis) > 1.0e-8 ? normalize(bis) : vec2(-n0.y, n0.x);
            gp = vec2(-g.y, g.x);
            float g0 = dot(n0, gp);
            float g1 = dot(n1, gp);
            // One side bounds t from below (n.gp > 0), the other from above
            if (abs(g0) > 1.0e-4 && abs(g1) > 1.0e-4 && g0 * g1 < 0.0) {
                trapezoid = true;
                n_lo = g0 > 0.0 ? n0 : n1;
                n_up = g0 > 0.0 ? n1 : n0;
                c_lo = (g0 > 0.0 ? N0.z / l0 : N1.z / l1) - margin;
                c_up = (g0 > 0.0 ? N1.z / l1 : N0.z / l0) - margin;
            }
        }
    }

    if (!trapezoid) {
        // Rectangle along the image of the axis, or of the image plane for the box
        vec2 ab = crossing ? vec2(0.0) : pb.xy / -pb.z - pa.xy / -pa.z;
        float len2 = dot(ab, ab);
        g  = len2 > 1.0e-12 ? ab * inversesqrt(len2) : vec2(1.0, 0.0);
        gp = vec2(-g.y, g.x);
    }

    // Short sides tangent to the end spheres, or to the box
    vec2 sg, st;
    if (crossing) {
        sg = box_support(box_lo, box_hi, g);
        st = box_support(box_lo, box_hi, gp);
    } else {
        vec2 sa = sphere_support(pa, re.x, g);
        vec2 sb = sphere_support(pb, re.y, g);
        vec2 ta = sphere_support(pa, re.x, gp);
        vec2 tb = sphere_support(pb, re.y, gp);
        sg = vec2(min(sa.x, sb.x), max(sa.y, sb.y));
        st = vec2(min(ta.x, tb.x), max(ta.y, tb.y));
    }
    float s_lo = sg.x - margin;
    float s_hi = sg.y + margin;
    // Long sides of the rectangle
    float t_lo = st.x - margin;
    float t_hi = st.y + margin;

    if (trapezoid) {
        // The long sides at the short sides: n.(s g + t gp) = c
        float lo0 = (c_lo - s_lo * dot(n_lo, g)) / dot(n_lo, gp);
        float lo1 = (c_lo - s_hi * dot(n_lo, g)) / dot(n_lo, gp);
        float up0 = (c_up - s_lo * dot(n_up, g)) / dot(n_up, gp);
        float up1 = (c_up - s_hi * dot(n_up, g)) / dot(n_up, gp);
        // The width grows along g. The box (and rounding) may reach past the apex, which then becomes the narrow end.
        float w0 = up0 - lo0;
        float w1 = up1 - lo1;
        if (w0 < 0.0 && w1 > 0.0) {
            float f = -w0 / (w1 - w0);
            s_lo = mix(s_lo, s_hi, f);
            lo0  = mix(lo0, lo1, f);
            up0  = lo0;
            w0   = 0.0;
        }
        if (w0 >= 0.0 && (w0 + w1) * (s_hi - s_lo) < 2.0 * (t_hi - t_lo) * (sg.y - sg.x + 2.0 * margin)) {
            t = up ? (hi ? up1 : up0) : (hi ? lo1 : lo0);
        } else {
            trapezoid = false;
            s_lo = sg.x - margin;
        }
    }
    if (!trapezoid) {
        t = up ? t_hi : t_lo;
    }
    s = hi ? s_hi : s_lo;

#endif

    OUT.view_pos = unproject(s * g + t * gp, z_quad);
    emit_corner(OUT.view_pos);
}
