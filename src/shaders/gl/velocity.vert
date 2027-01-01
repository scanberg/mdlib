// The velocities of the points: where they are less where they were, in the periodic image nearest to where they are.
// Captured by transform feedback, a point each.

uniform BUFFER u_xyz;      // RGB32F
uniform BUFFER u_xyz_prev; // RGB32F
uniform mat3   u_cell;     // Its axes as columns, each with no components past its own (md_unitcell_t)
uniform vec3   u_inv_ext;  // One over the diagonal of it, 0 where not periodic

out vec3 out_velocity;

void main() {
    vec3 d = FETCH(u_xyz, gl_VertexID).xyz - FETCH(u_xyz_prev, gl_VertexID).xyz;
    // An axis may have components along the ones before it, so the last is first. This finds the way a point went as long as that is
    // less than half the cell along each axis
    d -= u_cell[2] * round(d.z * u_inv_ext.z);
    d -= u_cell[1] * round(d.y * u_inv_ext.y);
    d -= u_cell[0] * round(d.x * u_inv_ext.x);
    out_velocity = d;
}
