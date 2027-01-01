// The patches of a solvent excluded surface which are not parts of its atoms, in view space: what the shaders have in common that draw them as
// atoms (gl/saddle.*, gl/probe.*) and as a surface (surface/surface_saddles.vert, surface/surface_spheres.vert, surface/surface_pass.frag).

// The largest d.c of the directions d within a cone about m, c_a the cosine of its half angle
float cone_most(vec3 m, float c_a, vec3 c) {
    float along = dot(m, c);
    float l     = length(c);
    if (along >= l * c_a) return l;         // The ray through the center is in the cone
    return along * c_a + sqrt(max((l - along) * (l + along), 0.0) * (1.0 - c_a * c_a));
}

// Of a hollow: the cone that the triangle is in between the directions d to its three atoms, s as its plane is turned
void hollow_cone(vec3 d[3], float s, out vec3 m, out float c_a) {
    // That of the circle through its corners or, if that is smaller, the one about the middle of an edge
    m   = vec3(0.0);
    c_a = -1.0;
    for (int k = 0; k < 4; ++k) {
        vec3  n = k < 3 ? d[k] + d[(k + 1) % 3] : s * cross(d[1] - d[0], d[2] - d[0]);
        float l = length(n);
        if (l < 1.0e-4) continue;
        n /= l;
        float x = min(dot(n, d[0]), min(dot(n, d[1]), dot(n, d[2])));
        if (x > c_a) {
            c_a = x;
            m   = n;
        }
    }
    c_a = clamp(c_a, 0.0, 1.0);
}

// What a probe leaves which rolls between two atoms, touching both. The part of a torus about their axis, of the circle the center of the
// probe is on and a tube of its radius, which is
//   - between the circles where it touches the atoms, on the side of the axis
//   - between the probes at its ends, counter clockwise about the axis from the first atom to the second
struct Saddle {
    vec3 center;    // Of the circle
    vec3 axis;      // From atom 0 to atom 1
    vec3 end0;      // From the center to the probes at the ends, unit. Of a whole circle the same, and
    vec3 end1;      // reflex is set
    vec4 shape;     // The radius of the circle, where the atoms are along the axis, 1: the arc is above pi
};

// Of atoms at pa and pb, ra and rb: their radii and that of the probe. p0 and p1: the probes at the ends, unless it is whole. False if there is
// none. mid: to the middle of the arc, half_arc: the cosine and sine of half of it
bool saddle_shape(vec3 pa, vec3 pb, float ra, float rb, bool whole, vec3 p0, vec3 p1, out Saddle s, out vec3 mid, out vec2 half_arc) {
    s.center = s.axis = s.end0 = s.end1 = mid = vec3(0.0);
    s.shape  = vec4(0.0);
    half_arc = vec2(-1.0, 0.0);
    vec3  d = pb - pa;
    float l = length(d);
    if (!(l > 0.0)) return false;

    // The circle: at h along the axis from the first atom, of the radius R
    vec3  u  = d / l;
    float h  = 0.5 * (l + (ra - rb) * (ra + rb) / l);
    float R2 = (ra - h) * (ra + h);
    if (!(R2 > 0.0)) return false;
    float R  = sqrt(R2);
    s.center = pa + u * h;
    s.axis   = u;
    s.shape  = vec4(R, -h, l - h, 1.0);

    if (whole) {
        mid = normalize(cross(u, abs(u.x) < 0.7 ? vec3(1.0, 0.0, 0.0) : vec3(0.0, 1.0, 0.0)));
        s.end0 = s.end1 = mid;
        return true;
    }
    vec3  e0 = p0 - s.center;
    vec3  e1 = p1 - s.center;
    e0 = normalize(e0 - u * dot(e0, u));
    e1 = normalize(e1 - u * dot(e1, u));
    float t = dot(cross(e0, e1), u);
    // Ends closer than their positions are precise to are of an arc as short: which of them is first is lost to rounding, and
    // would turn it into nearly all of the circle
    vec3 gap = R * (e1 - e0);
    if (dot(gap, gap) < 4.0e-8) t = max(t, 0.0);
    // The middle from the sum of the ends or, near a half circle, from what is perpendicular to their difference
    vec3 sum = e0 + e1;
    mid = dot(sum, sum) > 1.0 ? (t < 0.0 ? -sum : sum) : cross(u, e0 - e1);
    mid = normalize(mid);
    half_arc.x = clamp(dot(mid, e0), -1.0, 1.0);
    half_arc.y = sqrt(1.0 - half_arc.x * half_arc.x);
    s.end0    = e0;
    s.end1    = e1;
    s.shape.w = t < 0.0 ? 1.0 : 0.0;
    return true;
}

// The cosine of how far the directions from the center of the tube to the patch are from that towards the axis, at most
float saddle_reach(Saddle s) {
    return s.shape.x / length(vec2(s.shape.x, max(-s.shape.y, s.shape.z)));
}

// The box about it along the axis and along the middle of the arc, rp: the radius of the probe
void saddle_box(Saddle s, float rp, vec3 mid, vec2 half_arc, float slack, out vec3 c, out vec3 e[3]) {
    float R = s.shape.x;
    // Where the probe touches the atoms, as distances from the axis and along it, and the nearest it is to the axis
    vec2  ta = vec2(R, 0.0) + (rp / length(vec2(R, s.shape.y))) * vec2(-R, s.shape.y);
    vec2  tb = vec2(R, 0.0) + (rp / length(vec2(R, s.shape.z))) * vec2(-R, s.shape.z);
    float far  = max(ta.x, tb.x);
    float near = max(R - rp, 0.0);
    float ch   = half_arc.x;
    float lo   = ch >= 0.0 ? near * ch : far * ch;
    float side = ch >= 0.0 ? far * half_arc.y : far;
    e[0] = s.axis * (0.5 * (tb.y - ta.y) + slack);
    e[1] = mid * (0.5 * (far - lo) + slack);
    e[2] = cross(s.axis, mid) * (side + slack);
    c    = s.center + s.axis * (0.5 * (ta.y + tb.y)) + mid * (0.5 * (far + lo));
}

// Where a ray leaves the tube on the patch, o: where it starts relative to the center, rd: its direction. slack: how far outside of its
// edges the patch still is, relative to the probe. Those which share an edge go on smoothly into one another: they overlap by this rather
// than leaving a gap of the size of the rounding. which: of the two times it can, negative: the first that is one. z_most: in front of that
// there is none. p: relative to the center. n: out of the surface. t: from 0 at the first atom to 1 at the second, as the angle is from the
// center of the probe.
//
// The surface is seen from within the tube, which is where the solvent is. Along the ray the tube is where a quartic is negative, and it is
// left where that rises through 0: between the lowest and the highest of a stretch between its extrema. There are at most two of these, whose
// ends are the roots of a cubic. So a root is always bracketed, and none is lost to rounding, which would be a hole in the surface: the closed
// form of the quartic loses some (circle.frag). From the point of the ray closest to the center, the quartic has no cubic term.
//
// Where the probe is larger than its circle the torus passes through itself: past the axis it is not of the surface. The quartic has both
// parts, those of a tube at R and at -R from the axis, and only the first counts.
bool saddle_hit(Saddle saddle, float rp, vec3 o, vec3 rd, float slack, int which, float z_most, out vec3 p, out vec3 n, out float t) {
    p = n = vec3(0.0);
    t = 0.0;
    float R = saddle.shape.x;

    // From the point of the ray closest to the center
    o -= rd * dot(o, rd);
    float oz = dot(o, saddle.axis);
    float dz = dot(rd, saddle.axis);
    float m  = dot(o, o);
    float reach = R + rp;
    if (m >= reach * reach) return false;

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
        float s0  = 2.0 * q * cos(phi + 2.0 * 3.14159265 / 3.0);
        stretch[0] = vec2(s0, -s0 - s2);
        stretch[1] = vec2(s2, smax);
        count = 2;
    } else {
        float v = pow(0.5 * abs(Q) + sqrt(D), 1.0 / 3.0);
        float w = v > 0.0 ? v - P / (3.0 * v) : 0.0;
        stretch[0] = vec2(Q > 0.0 ? -w : w, smax);
    }

    float bend = sqrt(max(-a / 6.0, 0.0));      // Its curvature is 0 at this and at minus this

    float ra = length(vec2(R, saddle.shape.y)); // From the center of the probe to those of the atoms
    float rb = length(vec2(R, saddle.shape.z));
    vec2  da = vec2(-R, saddle.shape.y) / ra;   // Towards them, as (away from the axis, along it)
    vec2  db = vec2(-R, saddle.shape.z) / rb;

    // The number of steps is fixed and there is one way out of the loop: otherwise the GL of NVIDIA does not test the depth before the shader, and
    // all that is hidden is shaded
    bool found = false;
    for (int i = 0; i < 2; ++i) {
        if (found || i >= count || (which >= 0 && i != which)) continue;
        float lo = stretch[i].x;
        float hi = stretch[i].y;
        if (((lo * lo + a) * lo + b) * lo + c >= 0.0) continue;
        if (((hi * hi + a) * hi + b) * hi + c <= 0.0) continue;

        // Newton, from the end or, where the root is before it, from where the curve bends the other way: from there it goes towards
        // the root without passing it
        float s = hi;
        if (-bend > lo && -bend < hi) {
            bool before0 = ((bend * bend + a) * bend - b) * bend + c > 0.0;     // The root is before -bend
            bool before1 = hi < bend || ((bend * bend + a) * bend + b) * bend + c > 0.0;
            if (before0 || before1) s = -bend;
        }
        for (int j = 0; j < 8; ++j) {
            s -= (((s * s + a) * s + b) * s + c) / ((4.0 * s * s + 2.0 * a) * s + b);
        }

        // And by the distance to the tube, which has digits left where the quartic is flat
        vec3  q, e;
        float z, rho, dist;
        for (int j = 0; j < 3; ++j) {
            q    = o + rd * s;
            z    = dot(q, saddle.axis);
            e    = q - saddle.axis * z;
            rho  = length(e);
            dist = length(vec2(rho - R, z)) - rp;
            float slope = (dot(e, rd) * (1.0 - R / max(rho, 1.0e-6)) + z * dz) / rp;
            if (j < 2 && slope > 0.05) s -= clamp(dist / slope, -0.01 * rp, 0.01 * rp);
        }
        // Of the part past the axis
        if (abs(dist) > 1.0e-3 * rp) continue;

        // Between the atoms: positive parts of it are along the directions to both
        vec2  dp = vec2(rho - R, z) / rp;
        float wa = dp.x * db.y - dp.y * db.x;
        float wb = da.x * dp.y - da.y * dp.x;
        if (wa > slack || wb > slack) continue;

        // Between the ends
        if (saddle.shape.w == 0.0 || saddle.end0 != saddle.end1) {
            float off = slack * max(rho, rp);
            bool past0 = dot(cross(saddle.end0, e), saddle.axis) >= -off;
            bool past1 = dot(cross(e, saddle.end1), saddle.axis) >= -off;
            if (saddle.shape.w == 0.0 ? !(past0 && past1) : !(past0 || past1)) continue;
        }
        if (saddle.center.z + q.z > z_most) continue;

        wa = max(-wa, 0.0);
        wb = max(-wb, 0.0);
        t = wb / max(wa + wb, 1.0e-12);
        p = q;
        n = normalize(e * (R / max(rho, 1.0e-6)) - q);
        found = true;
    }
    return found;
}
