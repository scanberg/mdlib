// The velocities of the points: where they are less where they were, in the periodic image nearest to where they are.
// Captured by transform feedback, a point each.

uniform samplerBuffer u_xyz;        // RGB32F
uniform samplerBuffer u_xyz_prev;   // RGB32F
uniform vec3 u_pbc_ext;             // 0 where not periodic

out vec3 out_velocity;

void main() {
    vec3 d = texelFetch(u_xyz, gl_VertexID).xyz - texelFetch(u_xyz_prev, gl_VertexID).xyz;
    out_velocity = d - u_pbc_ext * sign(d) * step(u_pbc_ext * 0.5, abs(d));
}
