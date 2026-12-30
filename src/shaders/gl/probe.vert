// PROBES of a solvent excluded surface: a probe which rests against three atoms leaves the triangle of its sphere between the
// three points it touches them at, less what is inside of another probe.
//
// The triangle is within the cap of the sphere through its corners or, if that is smaller, within the one about the middle of
// an edge. The quad bounds the image of a box about the cap.

flat   out vec3  vf_center;
flat   out vec3  vf_edge[3];      // Normals of the planes of the edges, inwards, edge k across from atom k. Their lengths are such
                                  // that a direction along the sum of w[k] times those to the atoms has the w[k] of these
flat   out uvec2 vf_near;         // The first of the probes near it and how many there are
flat   out uint  vf_copy;         // Whose transform these have
flat   out uvec3 vf_color;
flat   out uvec3 vf_pick;
flat   out uvec3 vf_flags;
flat   out vec3  vf_view_vel[3];
smooth out vec3  vf_view_pos;     // On the quad, the ray of the fragment starts here

void main() {
    uint prim = quad_primitive();
    if (prim == NONE) {
        cull();
        return;
    }

    uvec4 atoms = FETCH(u_ses_probes, int(2u * prim + 1u));
    if ((atoms.w > 0u) != (CUT == 1)) {
        cull();
        return;
    }
    vec3  c     = ses_probe(prim);
    vec3  d[3];                         // Towards the atoms
    uvec3 color;
    for (int k = 0; k < 3; ++k) {
        vec4 rgba;
        uint flags;
        if (!point_shown(atoms[k], rgba, flags)) {
            cull();
            return;
        }
        vec3 x = point_xyz(atoms[k]);
        d[k] = normalize(view_point(x) - c);
        color[k]        = packUnorm4x8(rgba);
        vf_pick[k]     = point_pick(atoms[k]);
        vf_flags[k]    = flags;
        vf_view_vel[k] = view_velocity(x, point_velocity(atoms[k]));
    }

    // The atoms are counter clockwise as seen from the probe: clockwise along the directions to them
    float s = -instance_mirrored();
    for (int k = 0; k < 3; ++k) {
        vf_edge[k] = s * cross(d[(k + 1) % 3], d[(k + 2) % 3]);
    }

    vec3  m  = vec3(0.0);
    float ch = -1.0;
    for (int k = 0; k < 4; ++k) {
        vec3  n = k < 3 ? d[k] + d[(k + 1) % 3] : s * cross(d[1] - d[0], d[2] - d[0]);
        float l = length(n);
        if (l < 1.0e-4) continue;
        n /= l;
        float x = min(dot(n, d[0]), min(dot(n, d[1]), dot(n, d[2])));
        if (x > ch) {
            ch = x;
            m  = n;
        }
    }
    ch = clamp(ch, 0.0, 1.0);

    float r  = u_radius;
    if (faces_away(m, ch, c, r)) {
        cull();
        return;
    }
    float sh = sqrt(1.0 - ch * ch);
    vec3  t  = d[0] - m * dot(d[0], m);
    t = dot(t, t) > 1.0e-8 ? normalize(t) : normalize(cross(m, abs(m.x) < 0.7 ? vec3(1.0, 0.0, 0.0) : vec3(0.0, 1.0, 0.0)));
    vec3 e[3];
    e[0] = m * (0.5 * r * (1.0 - ch) + BOX_SLACK);
    e[1] = t * (r * sh + BOX_SLACK);
    e[2] = cross(m, t) * (r * sh + BOX_SLACK);

    vec3 view_pos;
    if (!box_corner(c + m * (0.5 * r * (1.0 + ch)), e, view_pos)) {
        cull();
        return;
    }

    vf_center   = c;
    vf_near     = uvec2(FETCH(u_ses_probes, int(2u * prim)).w, atoms.w);
    vf_copy     = uint(gl_InstanceID) / u_block_count;
    vf_color    = color;
    vf_view_pos = view_pos;
    emit_corner(view_pos);
}
