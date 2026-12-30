// STICKS raycast within the quads of stick.vert, by their shape: a capsule, two or three thinner ones and the joints, or a
// dashed cylinder, with or without the joints. The nearest hit counts.

#define SHAPE_ROUND     0
#define SHAPE_CYLINDER  1
#define SHAPE_DOUBLE    2
#define SHAPE_TRIPLE    3
#define SHAPE_PARTNER   4
#define SHAPE_GAP       5
#define SHAPE_CONE      6
#define SHAPE_DASHED    7

flat   in vec3  vf_pa;
flat   in vec3  vf_pb;
flat   in float vf_radius;
flat   in int   vf_shape;
flat   in vec4  vf_color[2];
flat   in vec3  vf_view_vel[2];
flat   in uint  vf_flags[2];
flat   in uint  vf_pick_point[2];
flat   in uint  vf_pick;
flat   in vec3  vf_side;
flat   in vec2  vf_sub;
flat   in uint  vf_dash_count;
flat   in vec4  vf_dash;
smooth in vec3  vf_view_pos;

// Ray (ro, rd) against the dashed cylinder from pa to pb of radius r. rd is unit length.
// Returns (t, normal), t < 0 for a miss, and the coordinate along the axis in [0, 1] in seg_t.
//
// The ray is within the infinite cylinder for t in [t_in, t_out] (intersected with the slab of the pattern), where
// its coordinate along the axis is linear in t. If it enters within a dash it hits the side of the cylinder (or the
// flat end of the line), otherwise it enters in a gap and hits the end of the next dash in its direction along the
// axis, if it reaches it before it leaves the cylinder. Constant time for any number of dashes.
vec4 dashed_cylinder_intersect(vec3 ro, vec3 rd, vec3 pa, vec3 pb, float r, uint count, float fill, out float seg_t) {
    vec3  ba  = pb - pa;
    float len = length(ba);
    vec3  ax  = ba / len;
    vec3  oc  = ro - pa;

    float k  = dot(rd, ax);         // Rate of the axial coordinate along the ray
    float y0 = dot(oc, ax);         // Axial coordinate at t = 0
    vec3  q  = rd - ax * k;         // Components perpendicular to the axis
    vec3  w  = oc - ax * y0;

    float k2 = dot(q, q);
    float k1 = dot(q, w);
    float k0 = dot(w, w) - r * r;

    float t_in  = -3.4e38;
    float t_out =  3.4e38;
    bool  side  = true;             // t_in is on the side of the cylinder (otherwise on an end plane)

    if (k2 > 0.0) {
        float h = k1 * k1 - k2 * k0;
        if (h < 0.0) return vec4(-1.0);
        h = sqrt(h);
        t_in  = (-k1 - h) / k2;
        t_out = (-k1 + h) / k2;
    } else if (k0 > 0.0) {
        // Along the axis, outside of the radius
        return vec4(-1.0);
    }

    if (k != 0.0) {
        float t0 = (0.0 - y0) / k;
        float t1 = (len - y0) / k;
        float ts_in  = min(t0, t1);
        float ts_out = max(t0, t1);
        if (ts_in > t_in) {
            t_in = ts_in;
            side = false;
        }
        t_out = min(t_out, ts_out);
    } else if (y0 < 0.0 || len < y0) {
        return vec4(-1.0);
    }

    if (t_in > t_out) return vec4(-1.0);

    // Pattern: dash i covers [i * period, i * period + dash], the last one ends at len
    float n      = float(max(count, 1u));
    float f      = clamp(fill, 0.0, 1.0);
    float period = len / (n - 1.0 + f);
    float dash   = period * f;

    float y = clamp(y0 + k * t_in, 0.0, len);
    float i = min(floor(y / period), n - 1.0);
    float t = t_in;

    if (y - i * period > dash) {
        // In the gap after dash i: the next dash begins at (i + 1) * period, dash i ends at i * period + dash
        if (k == 0.0) return vec4(-1.0);
        y = k > 0.0 ? (i + 1.0) * period : i * period + dash;
        t = (y - y0) / k;
        if (t > t_out) return vec4(-1.0);
        side = false;
    }

    seg_t = y / len;

    vec3 normal;
    if (side) {
        vec3 p = oc + rd * t;
        normal = (p - ax * dot(p, ax)) / r;
    } else {
        normal = k > 0.0 ? -ax : ax;
    }
    return vec4(t, normal);
}

// A hit: where along the ray (t < 0 for none), its normal, and where along the stick from pa to pb, in [0, 1]
struct Hit {
    float t;
    vec3  normal;
    float s;
};

// The dashes of the line
void hit_dashes(inout Hit hit, vec3 ro, vec3 rd) {
    if (vf_dash_count == 0u) return;
    float s;
    float s0 = vf_dash.z;
    float s1 = 1.0 - vf_dash.w;
    vec4 h = dashed_cylinder_intersect(ro, rd, mix(vf_pa, vf_pb, s0), mix(vf_pa, vf_pb, s1), vf_dash.x, vf_dash_count, vf_dash.y, s);
    if (h.x >= 0.0) hit = Hit(h.x, h.yzw, mix(s0, s1, s));
}

// The capsule of radius r, moved by o
void hit_capsule(inout Hit hit, vec3 ro, vec3 rd, vec3 o, float r) {
    vec3  pa = vf_pa + o;
    vec3  pb = vf_pb + o;
    float t  = capsule_intersect(ro, rd, pa, pb, r);
    if (t < 0.0 || (hit.t >= 0.0 && hit.t <= t)) return;
    vec3  p  = ro + rd * t - pa;
    vec3  ba = pb - pa;
    float s  = clamp(dot(p, ba) / dot(ba, ba), 0.0, 1.0);
    hit = Hit(t, (p - s * ba) / r, s);
}

// The cone between the discs of the radii vf_sub at the ends, its radius linear along its axis: the nearest of its side and
// its discs. In the frame of the axis, from the point of the ray closest to the axis line, so that every term is of the size
// of the radius however long the cone and far the ray's origin. (The general form, its terms the length to the fourth
// power times distances squared, cancels to noise in float for a long thin cone, such as an edge of the cell near the camera.)
void hit_cone(inout Hit hit, vec3 ro, vec3 rd) {
    float ra  = vf_sub.x;
    float rb  = vf_sub.y;
    vec3  ba  = vf_pb - vf_pa;
    float len = length(ba);
    if (!(len > 0.0)) return;
    vec3  ax  = ba / len;
    float sl  = (rb - ra) / len;    // the radius gained per unit along the axis

    float k  = dot(rd, ax);         // rate of the axial coordinate along the ray
    vec3  q  = rd - ax * k;         // the part of the ray across the axis
    float qq = dot(q, q);
    vec3  oc = ro - vf_pa;
    float t0 = qq > 1.0e-12 ? -dot(q, oc - ax * dot(oc, ax)) / qq : 0.0;
    oc += rd * t0;                  // from the point of the ray closest to the axis: t counts from there
    float y0 = dot(oc, ax);
    vec3  w  = oc - ax * y0;        // across the axis, as small as the ray passes it
    float r0 = ra + sl * y0;        // the radius at y0

    float best = 3.4e38;
    vec3  n    = vec3(0.0);
    float s    = 0.0;

    // The side, |w + q t| = r0 + sl k t: within [0, len] along the axis the radius is positive, so the other half of the
    // double cone the square also describes lies beyond either end
    float A = qq - sl * sl * k * k;
    float B = dot(q, w) - r0 * sl * k;
    float C = dot(w, w) - r0 * r0;
    float h = B * B - A * C;
    if (h >= 0.0 && (A != 0.0 || B != 0.0)) {
        float Q = -(B + (B < 0.0 ? -sqrt(h) : sqrt(h)));
        float ta = A != 0.0 ? Q / A : -C / (2.0 * B);
        float tb = Q != 0.0 ? C / Q : ta;
        float tt[2] = float[2](min(ta, tb), max(ta, tb));
        for (int i = 0; i < 2; ++i) {
            float y = y0 + k * tt[i];
            if (tt[i] + t0 <= 0.0 || y <= 0.0 || y >= len) continue;
            vec3 across = w + q * tt[i];
            float l2 = dot(across, across);
            best = tt[i];
            n    = (l2 > 0.0 ? across * inversesqrt(l2) - ax * sl : -ax * sign(sl)) * inversesqrt(1.0 + sl * sl);
            s    = y / len;
            break;
        }
    }

    // The discs at the ends
    if (k != 0.0) {
        for (int e = 0; e < 2; ++e) {
            float r = e == 0 ? ra : rb;
            float t = ((e == 0 ? 0.0 : len) - y0) / k;
            if (t + t0 <= 0.0 || t >= best) continue;
            vec3 across = w + q * t;
            if (dot(across, across) >= r * r) continue;
            best = t;
            n    = e == 0 ? -ax : ax;
            s    = float(e);
        }
    }

    if (best < 3.4e38) hit = Hit(best + t0, n, s);
}

// The spheres at the ends: the joints a stick has at its points, within the balls of a ball and stick
void hit_joints(inout Hit hit, vec3 ro, vec3 rd) {
    for (int e = 0; e < 2; ++e) {
        vec3  c = e == 0 ? vf_pa : vf_pb;
        float t = sphere_intersect(ro, rd, c, vf_radius);
        if (t < 0.0 || (hit.t >= 0.0 && hit.t <= t)) continue;
        hit = Hit(t, (ro + rd * t - c) / vf_radius, float(e));
    }
}

void main() {
    // The ray of the fragment, from its point on the quad, which is in front of the stick
    vec3 ro = vf_view_pos;
    vec3 rd = ray_direction(ro);

    Hit hit = Hit(-1.0, vec3(0.0), 0.0);
    if (vf_shape == SHAPE_ROUND) {
        hit_capsule(hit, ro, rd, vec3(0.0), vf_radius);
    } else if (vf_shape == SHAPE_CONE) {
        hit_cone(hit, ro, rd);
    } else if (vf_shape == SHAPE_DOUBLE || vf_shape == SHAPE_TRIPLE) {
        vec3 o = vf_side * vf_sub.x;
        hit_capsule(hit, ro, rd, -o, vf_sub.y);
        if (vf_shape == SHAPE_TRIPLE) hit_capsule(hit, ro, rd, vec3(0.0), vf_sub.y);
        hit_capsule(hit, ro, rd, o, vf_sub.y);
        hit_joints(hit, ro, rd);
    } else {
        hit_dashes(hit, ro, rd);
        if (vf_shape == SHAPE_DASHED) hit_joints(hit, ro, rd);
        // A partner spans a part of its stick
        if (vf_shape == SHAPE_PARTNER) hit.s = mix(vf_sub.x, vf_sub.y, hit.s);
    }
    if (hit.t < 0.0) {
        discard;
    }

    // The middle half of a stick picks as the stick, the quarters at its ends (and the joints there) as their points,
    // whatever it is drawn as; without an index of its own all of it as its points. A gap is nothing of its points: all of
    // it picks as the gap.
    int  half_at = int(hit.s + 0.5);
    bool middle  = vf_shape == SHAPE_GAP || (abs(0.5 - hit.s) <= 0.25 && vf_pick != NONE);

    vec3 view_coord = ro + rd * hit.t;
    write_depth(view_coord);
    write_fragment(view_coord, mix(vf_view_vel[0], vf_view_vel[1], hit.s), hit.normal, color_between(vf_color[0], vf_color[1], hit.s),
                   middle ? vf_pick : vf_pick_point[half_at], vf_flags[half_at]);
}
