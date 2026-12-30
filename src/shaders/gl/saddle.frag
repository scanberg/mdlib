// SADDLES raycast within the quads of saddle.vert: the part of a torus which faces its axis.
//
// The surface is seen from within the tube, which is where the solvent is: a hit is where the ray leaves the tube. Along the ray
// the tube is where a quartic is negative, and it is left where that rises through 0: between the lowest and the highest of a
// stretch between its extrema. There are at most two of these, whose ends are the roots of a cubic. So a root is always
// bracketed, and none is lost to rounding, which would be a hole in the surface: the closed form of the quartic loses some
// (circle.frag). From the point of the ray closest to the center, the quartic has no cubic term.
//
// Where the probe is larger than its circle the torus passes through itself: past the axis it is not of the surface. The
// quartic has both parts, those of a tube at R and at -R from the axis, and only the first counts.
//
// The color, and what it picks as, is of the atom the hit is nearer to in angle, seen from the center of the probe. As that is
// what a probe does too (probe.frag), the colors go on across the edge between them.

flat   in vec3  vf_center;
flat   in vec3  vf_axis;
flat   in vec3  vf_end0;
flat   in vec3  vf_end1;
flat   in vec4  vf_shape;
flat   in uvec2 vf_color;
flat   in uvec2 vf_pick;
flat   in uvec2 vf_flags;
flat   in vec3  vf_view_vel[2];
smooth in vec3  vf_view_pos;

// How far outside of its edges a patch is still drawn, relative to the probe. Those which share an edge go on smoothly into one
// another: they overlap by this rather than leaving a gap of the size of the rounding
#define SES_SLACK 1.0e-4

void main() {
    vec3  ro = vf_view_pos;
    vec3  rd = ray_direction(ro);
    float rp = u_radius;
    float R  = vf_shape.x;

    // From the point of the ray closest to the center
    vec3  o  = ro - vf_center;
    float t0 = -dot(o, rd);
    o += rd * t0;
    float oz = dot(o, vf_axis);
    float dz = dot(rd, vf_axis);
    float m  = dot(o, o);
    float reach = R + rp;
    if (m >= reach * reach) discard;

    // s^4 + a s^2 + b s + c, along the ray
    float R2 = R * R;
    float k  = m + (R - rp) * (R + rp);
    float a  = 2.0 * k - 4.0 * R2 * (1.0 - dz * dz);
    float b  = 8.0 * R2 * oz * dz;
    float c  = k * k - 4.0 * R2 * max(m - oz * oz, 0.0);

    // The stretches it rises in: from each of its minima, to its maximum and to the end
    float smax = sqrt(reach * reach - m);
    vec2  stretch[2] = vec2[2](vec2(0.0), vec2(0.0));
    int   count = 1;
    float P = 0.5 * a, Q = 0.25 * b;
    float D = 0.25 * Q * Q + P * P * P / 27.0;
    if (D < 0.0) {
        float q   = sqrt(-P / 3.0);
        float phi = acos(clamp(-0.5 * Q / (q * q * q), -1.0, 1.0)) / 3.0;
        float s2  = 2.0 * q * cos(phi);
        float s0  = 2.0 * q * cos(phi + 2.0 * PI / 3.0);
        stretch[0] = vec2(s0, -s0 - s2);
        stretch[1] = vec2(s2, smax);
        count = 2;
    } else {
        float v = pow(0.5 * abs(Q) + sqrt(D), 1.0 / 3.0);
        float w = v > 0.0 ? v - P / (3.0 * v) : 0.0;
        stretch[0] = vec2(Q > 0.0 ? -w : w, smax);
    }

    float ra = length(vec2(R, vf_shape.y));     // From the center of the probe to those of the atoms
    float rb = length(vec2(R, vf_shape.z));
    vec2  da = vec2(-R, vf_shape.y) / ra;       // Towards them, as (away from the axis, along it)
    vec2  db = vec2(-R, vf_shape.z) / rb;

    for (int i = 0; i < count; ++i) {
        float lo = stretch[i].x;
        float hi = stretch[i].y;
        if (((lo * lo + a) * lo + b) * lo + c >= 0.0) continue;
        if (((hi * hi + a) * hi + b) * hi + c <= 0.0) continue;

        // Newton, kept within the bracket by halving it
        float s = 0.5 * (lo + hi);
        for (int j = 0; j < 12; ++j) {
            float f = ((s * s + a) * s + b) * s + c;
            if (f < 0.0) lo = s; else hi = s;
            float df = (4.0 * s * s + 2.0 * a) * s + b;
            float n  = s - f / df;
            if (!(n > lo && n < hi)) n = 0.5 * (lo + hi);
            bool done = abs(n - s) < 1.0e-5 * rp;
            s = n;
            if (done) break;
        }

        // And by the distance to the tube, which has digits left where the quartic is flat
        vec3  p, e;
        float z, rho, dist;
        for (int j = 0; ; ++j) {
            p    = o + rd * s;
            z    = dot(p, vf_axis);
            e    = p - vf_axis * z;
            rho  = length(e);
            dist = length(vec2(rho - R, z)) - rp;
            if (j == 2) break;
            float slope = (dot(e, rd) * (1.0 - R / max(rho, 1.0e-6)) + z * dz) / rp;
            if (slope > 0.05) s -= clamp(dist / slope, -0.01 * rp, 0.01 * rp);
        }
        // Of the part past the axis
        if (abs(dist) > 1.0e-3 * rp) continue;

        // Between the atoms: positive parts of it are along the directions to both
        vec2  dp = vec2(rho - R, z) / rp;
        float wa = dp.x * db.y - dp.y * db.x;
        float wb = da.x * dp.y - da.y * dp.x;
        if (wa > SES_SLACK || wb > SES_SLACK) continue;

        // Between the ends
        if (vf_shape.w == 0.0 || vf_end0 != vf_end1) {
            float slack = SES_SLACK * max(rho, rp);
            bool past0 = dot(cross(vf_end0, e), vf_axis) >= -slack;
            bool past1 = dot(cross(e, vf_end1), vf_axis) >= -slack;
            if (vf_shape.w == 0.0 ? !(past0 && past1) : !(past0 || past1)) continue;
        }

        vec3 view_coord = vf_center + p;
        if (view_coord.z > -u_near) continue;

        wa = max(-wa, 0.0);
        wb = max(-wb, 0.0);
        float t = wb / max(wa + wb, 1.0e-12);
        int   n = t < 0.5 ? 0 : 1;
        vec3  view_normal = normalize(e * (R / max(rho, 1.0e-6)) - p);

        write_depth(view_coord);
        write_fragment(view_coord, mix(vf_view_vel[0], vf_view_vel[1], t), view_normal,
                       color_between(unpackUnorm4x8(vf_color.x), unpackUnorm4x8(vf_color.y), t), vf_pick[n], vf_flags[n]);
        return;
    }
    discard;
}
