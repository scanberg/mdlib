// What makes a triangle of a surface curved: a patch through its corners, at right angles to their normals (Vlachos et al., "Curved PN
// Triangles", 2001), a cubic in position and a quadratic in the normal. The field of the vertices is a cubic too, from its values and
// gradients there, so that its colors and isolines go on smoothly from one triangle to the next. In front of surface_mesh.tesc and
// surface_mesh.tese, and of surface_patch.vert where there is no tessellation.

const float PATCH_TOLERANCE = 0.25;     // pixels: how far the straight pieces of an edge may be off the curve

struct Corner {
    vec4 pos;       // world space, and the field
    vec3 nrm;       // world space, unit length
    vec3 grad;      // of the field, per world unit
};

// An edge whose ends face away from each other joins two sheets of the surface across a thin gap: it stays straight
bool patch_straight(Corner a, Corner b) {
    return dot(a.nrm, b.nrm) < -0.5;
}

// The most an edge is off a straight one: at its middle, and with n pieces 1 / n^2 of that
float patch_bend(Corner a, Corner b) {
    precise float off = patch_straight(a, b) ? 0.0 : abs(dot(b.pos.xyz - a.pos.xyz, b.nrm - a.nrm)) / 8.0;
    return off;
}

// Into how many pieces an edge that is off by so much is divided. w: the depth of its nearer end, 1 in an orthographic view
float patch_pieces(float off, float w, mat4 proj, float inv_height, float most) {
    precise float pixels = off * 0.5 * proj[1][1] / (inv_height * max(w, 1.0e-3));
    return clamp(ceil(sqrt(pixels / PATCH_TOLERANCE)), 1.0, most);
}

// Whether all of a patch is outside of one side of the view, by more than it can reach beyond its corners. p: those in clip space
bool patch_outside(Corner a, Corner b, Corner c, vec4 pa, vec4 pb, vec4 pc, mat4 proj) {
    vec3  ab = b.pos.xyz - a.pos.xyz, bc = c.pos.xyz - b.pos.xyz, ca = a.pos.xyz - c.pos.xyz;
    float reach = max(max(max(abs(dot(ab, a.nrm)), abs(dot(ab, b.nrm))), max(abs(dot(bc, b.nrm)), abs(dot(bc, c.nrm)))), max(abs(dot(ca, c.nrm)), abs(dot(ca, a.nrm))));
    reach *= 0.5 * (1.0 + max(proj[0][0], proj[1][1]));
    vec3 x = vec3(pa.x, pb.x, pc.x), y = vec3(pa.y, pb.y, pc.y), w = vec3(pa.w, pb.w, pc.w) + reach;
    return all(greaterThan(x, w)) || all(lessThan(x, -w)) || all(greaterThan(y, w)) || all(lessThan(y, -w));
}

// The control point next to a on the edge to b, and that of the field: along the surface at a, a third of the way
vec4 patch_control(Corner a, Corner b) {
    precise vec3  e = b.pos.xyz - a.pos.xyz;
    precise float d = patch_straight(a, b) ? 0.0 : dot(e, a.nrm);
    precise vec3  t = (e - d * a.nrm) / 3.0;
    precise vec4  c = a.pos + vec4(t, dot(t, a.grad));
    return c;
}

// That of the normal at the middle of an edge
vec3 patch_control_normal(Corner a, Corner b) {
    vec3 s = a.nrm + b.nrm;
    if (patch_straight(a, b)) return 0.5 * s;
    vec3 e = b.pos.xyz - a.pos.xyz;
    return normalize(s - 2.0 * dot(e, s) / max(dot(e, e), 1.0e-30) * e);
}

// Where the patch is at b, and the field there. On an edge it is the same curve from both of its triangles, to the last bit, or there would be
// holes between them: what makes it is 'precise' and does not depend on which end is the first
vec4 patch_position(vec3 b, Corner c0, Corner c1, Corner c2) {
    vec4 c01 = patch_control(c0, c1), c10 = patch_control(c1, c0);
    vec4 c12 = patch_control(c1, c2), c21 = patch_control(c2, c1);
    vec4 c20 = patch_control(c2, c0), c02 = patch_control(c0, c2);
    vec4 c   = (c01 + c10 + c12 + c21 + c20 + c02) / 4.0 - (c0.pos + c1.pos + c2.pos) / 6.0;

    precise vec4 corners = (b.x * b.x * b.x * c0.pos + b.y * b.y * b.y * c1.pos) + b.z * b.z * b.z * c2.pos;
    precise vec4 e01 = 3.0 * (b.x * b.y) * (b.x * c01 + b.y * c10);
    precise vec4 e12 = 3.0 * (b.y * b.z) * (b.y * c12 + b.z * c21);
    precise vec4 e20 = 3.0 * (b.z * b.x) * (b.z * c20 + b.x * c02);
    precise vec4 p   = corners + ((e01 + e12) + e20) + 6.0 * b.x * b.y * b.z * c;
    return p;
}

vec3 patch_normal(vec3 b, Corner c0, Corner c1, Corner c2) {
    return b.x * b.x * c0.nrm + b.y * b.y * c1.nrm + b.z * b.z * c2.nrm
         + 2.0 * (b.x * b.y * patch_control_normal(c0, c1) + b.y * b.z * patch_control_normal(c1, c2) + b.z * b.x * patch_control_normal(c2, c0));
}
