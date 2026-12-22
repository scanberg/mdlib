// The viewport as one triangle, which its edges cut the rest off
out vec2 tc;

uniform vec2 u_tc_scl = vec2(1.0);

void main() {
    uint idx = uint(gl_VertexID) % 3u;
    gl_Position = vec4(float(idx & 1u) * 4.0 - 1.0, float((idx >> 1u) & 1u) * 4.0 - 1.0, 0.0, 1.0);
    tc = (gl_Position.xy * 0.5 + 0.5) * u_tc_scl;
}
