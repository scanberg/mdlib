// SADDLES of a solvent excluded surface: what a probe leaves which rolls between two atoms, touching both (Saddle of ses_patch.glsl).
//
// The quad bounds the image of a box about it: along the axis, and along the middle of the arc.

flat   out vec3  vf_center;       // Those of Saddle
flat   out vec3  vf_axis;
flat   out vec3  vf_end0;
flat   out vec3  vf_end1;
flat   out vec4  vf_shape;
flat   out uvec2 vf_color;
flat   out uvec2 vf_pick;
flat   out uvec2 vf_flags;
flat   out vec3  vf_view_vel[2];
smooth out vec3  vf_view_pos;     // On the quad, the ray of the fragment starts here

void main() {
    uint prim = quad_primitive();
    if (prim == NONE) {
        cull();
        return;
    }

    uvec4 arc = FETCH(u_index, int(prim));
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

    // Counter clockwise is the other way about in a mirrored copy
    bool whole  = arc.z == NONE;
    bool turned = instance_mirrored() < 0.0;
    vec3 p0 = whole ? vec3(0.0) : ses_probe(turned ? arc.w : arc.z);
    vec3 p1 = whole ? vec3(0.0) : ses_probe(turned ? arc.z : arc.w);
    Saddle s;
    vec3   mid;
    vec2   half_arc;
    if (!saddle_shape(pa, pb, ra, rb, whole, p0, p1, s, mid, half_arc)) {
        cull();
        return;
    }

    // From the center of the tube the patch is towards the axis, by at least the cosine near_c, which the tube is off the center by too
    float near_c = saddle_reach(s);
    if (faces_away(-mid, near_c * half_arc.x, s.center, rp - s.shape.x * near_c)) {
        cull();
        return;
    }

    vec3 box, e[3];
    saddle_box(s, rp, mid, half_arc, BOX_SLACK, box, e);
    vec3 view_pos;
    if (!box_corner(box, e, view_pos)) {
        cull();
        return;
    }

    vf_center      = s.center;
    vf_axis        = s.axis;
    vf_end0        = s.end0;
    vf_end1        = s.end1;
    vf_shape       = s.shape;
    vf_color       = uvec2(packUnorm4x8(color_a), packUnorm4x8(color_b));
    vf_pick        = uvec2(point_pick(arc.x), point_pick(arc.y));
    vf_flags       = uvec2(flags_a, flags_b);
    vf_view_vel[0] = view_velocity(xa, point_velocity(arc.x));
    vf_view_vel[1] = view_velocity(xb, point_velocity(arc.y));
    vf_view_pos    = view_pos;
    emit_corner(view_pos);
}
