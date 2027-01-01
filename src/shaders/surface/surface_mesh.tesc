// The triangles of surfaces: into how many triangles each is divided, to be curved (surface_patch.glsl). An edge gets as many pieces as it
// takes for the straight ones to stay within PATCH_TOLERANCE of the curve on the screen, one where they do already. That is
// decided from its two ends alone and the same from either, so the triangles on both sides of it agree.
//
// Near an isoline (md_gl_surface.h) the same goes for the line: the field is curved along the edge as well, and where it is taken as
// even over a piece the line is off to the side.

layout(vertices = 3) out;

in vec4 c_pos[];
in vec3 c_nrm[];
in vec3 c_grad[];

out vec4 e_pos[];
out vec3 e_nrm[];
out vec3 e_grad[];

uniform mat4 u_view;
uniform mat4 u_proj;
uniform vec2 u_inv_res;

#define ISOLINES_MAX 8
uniform int   u_isoline_count;
uniform float u_isoline_values[ISOLINES_MAX];
uniform int   u_isoline_hover;
uniform float u_isoline_hover_value;

// Whether the field takes the value of a line between lo and hi
bool isoline_between(float lo, float hi) {
    bool hit = u_isoline_hover != 0 && u_isoline_hover_value >= lo && u_isoline_hover_value <= hi;
    for (int i = 0; i < u_isoline_count; ++i) hit = hit || (u_isoline_values[i] >= lo && u_isoline_values[i] <= hi);
    return hit;
}

// The pieces of the edge between a and b, w: the depth of its nearer end (1 in an orthographic view)
float pieces(Corner a, Corner b, float w) {
    precise float off = patch_bend(a, b);
    if (!patch_straight(a, b)) {
        // The same of the field, and how far that moves a line: by no more than the edge is long
        precise vec3  e  = b.pos.xyz - a.pos.xyz;
        precise float df = abs(dot(e, b.grad - a.grad)) / 8.0;
        if (isoline_between(min(a.pos.w, b.pos.w) - df, max(a.pos.w, b.pos.w) + df)) {
            off = max(off, min(df / max(min(length(a.grad), length(b.grad)), 1.0e-30), length(e)));
        }
    }
    return patch_pieces(off, w, u_proj, u_inv_res.y, float(gl_MaxTessGenLevel));
}

void main() {
    e_pos[gl_InvocationID]  = c_pos[gl_InvocationID];
    e_nrm[gl_InvocationID]  = c_nrm[gl_InvocationID];
    e_grad[gl_InvocationID] = c_grad[gl_InvocationID];

    if (gl_InvocationID == 0) {
        Corner c[3];
        vec4   p[3];
        for (int i = 0; i < 3; ++i) {
            c[i] = Corner(c_pos[i], c_nrm[i], c_grad[i]);
            p[i] = u_proj * (u_view * vec4(c_pos[i].xyz, 1.0));
        }
        vec3 n = patch_outside(c[0], c[1], c[2], p[0], p[1], p[2], u_proj) ? vec3(0.0)      // Not drawn
               : vec3(pieces(c[1], c[2], min(p[1].w, p[2].w)), pieces(c[2], c[0], min(p[2].w, p[0].w)), pieces(c[0], c[1], min(p[0].w, p[1].w)));
        for (int i = 0; i < 3; ++i) gl_TessLevelOuter[i] = n[i];
        gl_TessLevelInner[0] = max(n.x, max(n.y, n.z));
    }
}
