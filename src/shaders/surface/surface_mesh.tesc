// The triangles of surfaces: into how many triangles each is divided, to be curved (surface_patch.glsl). An edge gets as many pieces as it
// takes for the straight ones to stay within PATCH_TOLERANCE of the curve on the screen, one where they do already. That is
// decided from its two ends alone and the same from either, so the triangles on both sides of it agree.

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

// The pieces of the edge between a and b, w: the depth of its nearer end (1 in an orthographic view)
float pieces(Corner a, Corner b, float w) {
    return patch_pieces(patch_bend_lines(a, b), w, u_proj, u_inv_res.y, float(gl_MaxTessGenLevel));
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
