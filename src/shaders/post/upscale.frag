// Catmull-Rom from nine bilinear taps (the four of a row of weights folded into two where they are the same sign):
// sharp, but each frame on its own, for upscaling without TAA. Clamped at 0 for its overshoot.
uniform sampler2D u_tex;
uniform vec4 u_src_texel;   // 1 / size, size of u_tex
uniform vec2 u_src_size;    // of the image in it: its corner (the texture can be larger, shared with larger views)

in vec2 tc;
out vec4 out_frag;

void main() {
    vec2 p   = tc * u_src_size;
    vec2 t1  = floor(p - 0.5) + 0.5;
    vec2 f   = p - t1;
    vec2 w0  = f * (-0.5 + f * (1.0 - 0.5 * f));
    vec2 w1  = 1.0 + f * f * (-2.5 + 1.5 * f);
    vec2 w2  = f * (0.5 + f * (2.0 - 1.5 * f));
    vec2 w3  = f * f * (-0.5 + 0.5 * f);
    vec2 w12 = w1 + w2;
    vec2 t0  = (t1 - 1.0) * u_src_texel.xy;
    vec2 t3  = (t1 + 2.0) * u_src_texel.xy;
    vec2 t12 = (t1 + w2 / w12) * u_src_texel.xy;
    vec4 c =
        (texture(u_tex, vec2(t0.x,  t0.y)) * w0.x + texture(u_tex, vec2(t12.x,  t0.y)) * w12.x + texture(u_tex, vec2(t3.x,  t0.y)) * w3.x) * w0.y +
        (texture(u_tex, vec2(t0.x, t12.y)) * w0.x + texture(u_tex, vec2(t12.x, t12.y)) * w12.x + texture(u_tex, vec2(t3.x, t12.y)) * w3.x) * w12.y +
        (texture(u_tex, vec2(t0.x,  t3.y)) * w0.x + texture(u_tex, vec2(t12.x,  t3.y)) * w12.x + texture(u_tex, vec2(t3.x,  t3.y)) * w3.x) * w3.y;
    out_frag = max(c, vec4(0.0));
}
