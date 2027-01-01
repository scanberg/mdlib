// The triangles of surfaces: each as a curved patch (surface_patch.glsl). A vertex is where it is in every pass, which compare depths

layout(triangles, equal_spacing, ccw) in;

in vec4 e_pos[];
in vec3 e_nrm[];
in vec3 e_grad[];

uniform mat4 u_view;
uniform mat4 u_proj;

out vec3 vf_world;
out vec3 vf_view_pos;
out vec3 vf_view_nrm;
out float vf_value;
out vec3  vf_grad;       // in view space, per world unit

invariant gl_Position;

void main() {
    vec3   b  = gl_TessCoord;
    Corner c0 = Corner(e_pos[0], e_nrm[0], e_grad[0]), c1 = Corner(e_pos[1], e_nrm[1], e_grad[1]), c2 = Corner(e_pos[2], e_nrm[2], e_grad[2]);
    precise vec4 p = patch_position(b, c0, c1, c2);

    vec4 vp     = u_view * vec4(p.xyz, 1.0);
    vf_world    = p.xyz;
    vf_view_pos = vp.xyz;
    vf_view_nrm = mat3(u_view) * patch_normal(b, c0, c1, c2);
    vf_value    = p.w;
    vf_grad     = mat3(u_view) * (b.x * c0.grad + b.y * c1.grad + b.z * c2.grad);
    gl_Position = u_proj * vp;
}
