// Every texel of a volume is a point at the column of its bin, and added into a row of bins. One outside of the interval, or which is
// no number, is outside of the target and so not counted

uniform sampler3D u_tex_volume;
uniform ivec3 u_dim;
uniform float u_lo;
uniform float u_inv_ext;
uniform int   u_bins;

void main() {
    int   i = gl_VertexID;
    ivec3 c = ivec3(i % u_dim.x, (i / u_dim.x) % u_dim.y, i / (u_dim.x * u_dim.y));
    float t = (texelFetch(u_tex_volume, c, 0).r - u_lo) * u_inv_ext;
    if (!(t >= 0.0 && t <= 1.0)) {
        gl_Position = vec4(2.0, 2.0, 2.0, 1.0);
        return;
    }
    float b = min(floor(t * float(u_bins)), float(u_bins - 1));
    gl_Position  = vec4((b + 0.5) / float(u_bins) * 2.0 - 1.0, 0.0, 0.0, 1.0);
    gl_PointSize = 1.0;
}
