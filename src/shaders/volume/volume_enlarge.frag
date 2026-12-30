// What was drawn at half the resolution (volume.frag, u_scale 2), enlarged: of the four about a pixel, those that are of about its
// depth. Which pixel each of them is of is as there

uniform sampler2D u_tex_half;
uniform sampler2D u_tex_half_distance;
uniform sampler2D u_tex_depth;
uniform vec4 u_proj_zw;     // (P22, P32, P23, P33)
layout(location = 0) out vec4 out_color;
layout(location = 1) out vec4 out_distance;

float distance_of(float depth) {
    float z = 1.0 - 2.0 * depth;    // Reversed in the G-buffer
    return abs((u_proj_zw.w * z - u_proj_zw.y) / (u_proj_zw.x - u_proj_zw.z * z));
}

void main() {
    ivec2 px = ivec2(gl_FragCoord.xy), last = textureSize(u_tex_half, 0) - 1, last_px = textureSize(u_tex_depth, 0) - 1;
    float z  = distance_of(texelFetch(u_tex_depth, px, 0).r);
    vec2  at = gl_FragCoord.xy * 0.5 - 0.5, f = fract(at);
    ivec2 base = ivec2(floor(at));
    vec4  sum = vec4(0.0);
    vec2  sum_distance = vec2(0.0);
    float weights = 0.0;
    for (int i = 0; i < 4; ++i) {
        ivec2 o = ivec2(i & 1, i >> 1), p = clamp(base + o, ivec2(0), last), q = min(p * 2 + ((p.x + p.y) & 1), last_px);
        float w = (o.x == 1 ? f.x : 1.0 - f.x) * (o.y == 1 ? f.y : 1.0 - f.y);
        w /= 1.0e-3 + abs(distance_of(texelFetch(u_tex_depth, q, 0).r) - z) / z;
        sum     += w * texelFetch(u_tex_half, p, 0);
        sum_distance += w * texelFetch(u_tex_half_distance, p, 0).rg;
        weights += w;
    }
    out_color    = sum / weights;
    out_distance = vec4(sum_distance / weights, 0.0, out_color.a);
}
