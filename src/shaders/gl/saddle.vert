// SADDLES of a solvent excluded surface: what a probe leaves which rolls between two atoms, touching both. The part of a torus
// about their axis, of the circle the center of the probe is on and a tube of its radius, which is
//   - between the circles where it touches the atoms, on the side of the axis
//   - between the probes at its ends, counter clockwise about the axis from the first atom to the second
//
// The quad bounds the image of a box about it: along the axis, and along the middle of the arc.

out VS_FS {
    flat vec3  center;                  // Of the circle
    flat vec3  axis;                    // From atom 0 to atom 1
    flat vec3  end0;                    // From the center to the probes at the ends, unit. Of a whole circle the same, and
    flat vec3  end1;                    // reflex is set
    flat vec4  shape;                   // The radius of the circle, where the atoms are along the axis, 1: the arc is above pi
    flat uvec2 color;
    flat uvec2 pick;
    flat uvec2 flags;
    flat vec3  view_vel[2];
    smooth vec3 view_pos;               // On the quad, the ray of the fragment starts here
} OUT;

void main() {
    uint prim = quad_primitive();
    if (prim == NONE) {
        cull();
        return;
    }

    uvec4 arc = texelFetch(u_index, int(prim));
    vec4  color_a, color_b;
    uint  flags_a, flags_b;
    if (!point_shown(arc.x, color_a, flags_a) || !point_shown(arc.y, color_b, flags_b)) {
        cull();
        return;
    }

    vec3  xa = point_xyz(arc.x);
    vec3  xb = point_xyz(arc.y);
    vec3  pa = view_point(xa);
    vec3  pb = view_point(xb);
    float rp = u_radius;
    float ra = point_radius(arc.x) + rp;
    float rb = point_radius(arc.y) + rp;
    vec3  d  = pb - pa;
    float l  = length(d);
    if (!(l > 0.0)) {
        cull();
        return;
    }

    // The circle: at h along the axis from the first atom, of the radius R
    vec3  u  = d / l;
    float h  = 0.5 * (l + (ra - rb) * (ra + rb) / l);
    float R2 = (ra - h) * (ra + h);
    if (!(R2 > 0.0)) {
        cull();
        return;
    }
    float R  = sqrt(R2);
    float za = -h;
    float zb = l - h;
    vec3  c  = pa + u * h;

    // The arc, from e0 to e1, its middle, and the cosine and sine of half of it
    vec3  e0, e1, mid;
    float reflex, ch, sh;
    if (arc.z == NONE) {
        e0 = e1 = mid = normalize(cross(u, abs(u.x) < 0.7 ? vec3(1.0, 0.0, 0.0) : vec3(0.0, 1.0, 0.0)));
        reflex = 1.0;
        ch = -1.0;
        sh = 0.0;
    } else {
        e0 = ses_probe(arc.z) - c;
        e1 = ses_probe(arc.w) - c;
        if (instance_mirrored() < 0.0) {
            vec3 t = e0; e0 = e1; e1 = t;
        }
        e0 = normalize(e0 - u * dot(e0, u));
        e1 = normalize(e1 - u * dot(e1, u));
        float s = dot(cross(e0, e1), u);
        // Ends closer than their positions are precise to are of an arc as short: which of them is first is lost to rounding, and
        // would turn it into nearly all of the circle
        vec3 gap = R * (e1 - e0);
        if (dot(gap, gap) < 4.0e-8) s = max(s, 0.0);
        reflex = s < 0.0 ? 1.0 : 0.0;
        // The middle from the sum of the ends or, near a half circle, from what is perpendicular to their difference
        vec3 sum = e0 + e1;
        mid = dot(sum, sum) > 1.0 ? (s < 0.0 ? -sum : sum) : cross(u, e0 - e1);
        mid = normalize(mid);
        ch  = clamp(dot(mid, e0), -1.0, 1.0);
        sh  = sqrt(1.0 - ch * ch);
    }

    // From the center of the tube the patch is towards the axis, by at least the cosine near_c, which the tube is off c by too
    float near_c = R / max(ra, rb);
    if (faces_away(-mid, near_c * ch, c, rp - R * near_c)) {
        cull();
        return;
    }

    // Its box. Where the probe touches the atoms, as distances from the axis and along it, and the nearest it is to the axis
    vec2  ta = vec2(R, 0.0) + (rp / ra) * vec2(-R, za);
    vec2  tb = vec2(R, 0.0) + (rp / rb) * vec2(-R, zb);
    float far  = max(ta.x, tb.x);
    float near = max(R - rp, 0.0);
    float lo   = ch >= 0.0 ? near * ch : far * ch;
    float side = ch >= 0.0 ? far * sh : far;
    vec3  e[3];
    e[0] = u * (0.5 * (tb.y - ta.y) + BOX_SLACK);
    e[1] = mid * (0.5 * (far - lo) + BOX_SLACK);
    e[2] = cross(u, mid) * (side + BOX_SLACK);
    vec3 box = c + u * (0.5 * (ta.y + tb.y)) + mid * (0.5 * (far + lo));

    vec3 view_pos;
    if (!box_corner(box, e, view_pos)) {
        cull();
        return;
    }

    OUT.center      = c;
    OUT.axis        = u;
    OUT.end0        = e0;
    OUT.end1        = e1;
    OUT.shape       = vec4(R, za, zb, reflex);
    OUT.color       = uvec2(packUnorm4x8(color_a), packUnorm4x8(color_b));
    OUT.pick        = uvec2(point_pick(arc.x), point_pick(arc.y));
    OUT.flags       = uvec2(flags_a, flags_b);
    OUT.view_vel[0] = view_velocity(xa, point_velocity(arc.x));
    OUT.view_vel[1] = view_velocity(xb, point_velocity(arc.y));
    OUT.view_pos    = view_pos;
    emit_corner(view_pos);
}
