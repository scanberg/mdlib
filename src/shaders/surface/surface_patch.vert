// The triangles of surfaces as curved patches (surface_patch.glsl) where there is no tessellation, as in WebGL2: in place of surface_mesh.vert,
// .tesc and .tese, and the same to the pixel but for isolines, which divide no triangles here. A draw is instances of a grid. An instance has
// u_patches of the triangles, those from u_patches * a_group on, each of them a grid of u_pieces along its edges, that is vertices with the
// numbers (u_pieces + 1) * row + column + (u_pieces + 1)^2 * patch, with the corners at the rows and columns (0, 0), (u_pieces, 0) and
// (0, u_pieces).
//
// The host gives each group enough pieces for all of its edges (patch_pieces, u_most the limit of them as of u_pieces), and an edge that takes
// fewer has several of the vertices in one place. So the triangles on both sides of it agree, whatever groups they are of. What is on an edge is
// worked out from its two ends alone, the one with the lower number first: that is the same from both sides to the last bit, which ES 3.00 has no
// 'precise' for.

layout(location = 0) in uint a_group;

uniform UBUFFER u_mesh_index;       // three vertices of each triangle
uniform BUFFER  u_mesh_pos;
uniform BUFFER  u_mesh_nrm;
uniform BUFFER  u_mesh_value;       // as a_value and a_grad of surface_mesh.vert, with u_mesh_field
uniform BUFFER  u_mesh_grad;

uniform int   u_mesh_field;
uniform int   u_triangle_count;
uniform int   u_patches;
uniform int   u_pieces;
uniform float u_most;

uniform mat4 u_model;
uniform mat4 u_view;
uniform mat4 u_proj;
uniform vec2 u_inv_res;

out vec3  vf_world;
out vec3  vf_view_pos;
out vec3  vf_view_nrm;
out float vf_value;
out vec3  vf_grad;
#if defined(GL_ES)
flat out int vf_triangle;
#endif

invariant gl_Position;

// As surface_mesh.vert
Corner corner_of(int v) {
    vec3   n  = mat3(u_model) * FETCH(u_mesh_nrm, v).xyz;
    float  s2 = dot(u_model[0].xyz, u_model[0].xyz);
    Corner c;
    c.pos  = vec4((u_model * vec4(FETCH(u_mesh_pos, v).xyz, 1.0)).xyz, u_mesh_field != 0 ? FETCH(u_mesh_value, v).x : 0.0);
    c.nrm  = n / max(length(n), 1.0e-30);
    c.grad = u_mesh_field != 0 ? mat3(u_model) * FETCH(u_mesh_grad, v).xyz / max(s2, 1.0e-30) : vec3(0.0);
    return c;
}

int pieces(Corner a, Corner b, vec4 pa, vec4 pb) {
    return min(int(patch_pieces(patch_bend(a, b), min(pa.w, pb.w), u_proj, u_inv_res.y, u_most)), u_pieces);
}

void main() {
    int side = u_pieces + 1, id = gl_VertexID % (side * side), triangle = u_patches * int(a_group) + gl_VertexID / (side * side);
#if defined(GL_ES)
    vf_triangle = triangle;
#endif
    vf_world    = vec3(0.0);
    vf_view_pos = vec3(0.0);
    vf_view_nrm = vec3(0.0);
    vf_value    = 0.0;
    vf_grad     = vec3(0.0);
    gl_Position = vec4(2.0, 2.0, 2.0, 1.0);         // Nowhere, and with all of its patch there
    if (triangle >= u_triangle_count) return;

    // How many of the pieces from the edge across from each corner
    ivec3 k = ivec3(0, id / side, id % side);
    k.x = u_pieces - k.y - k.z;
    ivec3 v = ivec3(FETCH(u_mesh_index, 3 * triangle).x, FETCH(u_mesh_index, 3 * triangle + 1).x, FETCH(u_mesh_index, 3 * triangle + 2).x);
    // On an edge: its ends are the first two, and of those the lower one is the first
    if (k.x == 0)      { k = k.yzx; v = v.yzx; }
    else if (k.y == 0) { k = k.zxy; v = v.zxy; }
    if (k.z == 0 && v.y < v.x) { k = k.yxz; v = v.yxz; }

    Corner c0 = corner_of(v.x), c1 = corner_of(v.y), c2 = corner_of(v.z);
    vec4 p0 = u_proj * (u_view * vec4(c0.pos.xyz, 1.0)), p1 = u_proj * (u_view * vec4(c1.pos.xyz, 1.0)), p2 = u_proj * (u_view * vec4(c2.pos.xyz, 1.0));
    if (patch_outside(c0, c1, c2, p0, p1, p2, u_proj)) return;

    vec3 b = vec3(k) / float(u_pieces);
    if (k.z == 0) {
        // To the nearest of the places that the edge has. In the middle between two it is the one away from the other edge with more pieces. Else
        // that one would have a whole triangle along it, which is as straight as the edge was. This is for each triangle to say: the
        // places are the same from both sides
        int   n = pieces(c0, c1, p0, p1), back = pieces(c2, c0, p2, p0) >= pieces(c1, c2, p1, p2) ? 0 : 1;
        float t = float((2 * k.y * n + u_pieces - back) / (2 * u_pieces)) / float(n);
        b = vec3(1.0 - t, t, 0.0);
    }
    vec4 p      = patch_position(b, c0, c1, c2);
    vec4 vp     = u_view * vec4(p.xyz, 1.0);
    vf_world    = p.xyz;
    vf_view_pos = vp.xyz;
    vf_view_nrm = mat3(u_view) * patch_normal(b, c0, c1, c2);
    vf_value    = p.w;
    vf_grad     = mat3(u_view) * (b.x * c0.grad + b.y * c1.grad + b.z * c2.grad);
    gl_Position = u_proj * vp;
}
