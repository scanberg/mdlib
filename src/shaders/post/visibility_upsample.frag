// Joint bilateral upsample of the half-res visibilities to full res, by depth and normal, which the compose pass applies.
#ifndef PERSPECTIVE
#define PERSPECTIVE 1
#endif
uniform sampler2D u_tex_visibility;     // half res (ambient occlusion, shadow)
uniform sampler2D u_tex_linear_depth;   // level 0: the pixels, level 1: the half-res texels
uniform sampler2D u_tex_normal;         // full-res G-buffer normal
uniform vec2  u_full_res;
uniform float u_px_scale;
uniform float u_z_max;
out vec4 out_visibility;

vec3 decode_normal(vec2 enc) {
    vec2 fenc = enc * 4.0 - 2.0;
    float f = dot(fenc, fenc);
    float g = sqrt(max(1.0 - f / 4.0, 0.0));   // no NaN of the background, whose (0, 0) is no normal
    return vec3(fenc * g, 1.0 - f / 2.0);
}
// full-res pixel represented by half-res texel p (matches the rotated-grid pick)
ivec2 rep_px(ivec2 p) { return p * 2 + ivec2(p.y & 1, p.x & 1); }

// How much a sample with normal b counts for a surface with normal a. Where two surfaces meet they are at the same depth, and
// only their normals tell them apart: without this the light side of one leaks into the shaded crevice beside it, as a rim
float normal_weight(vec3 a, vec3 b) { return pow(clamp(dot(a, b), 0.0, 1.0), 32.0); }

void main() {
    ivec2 p = ivec2(gl_FragCoord.xy);
    float z = texelFetch(u_tex_linear_depth, p, 0).r;
    if (z >= u_z_max) { out_visibility = vec4(1.0); return; }
    vec3 N = decode_normal(texelFetch(u_tex_normal, p, 0).xy);
#if PERSPECTIVE
    float px_world = u_px_scale * z;
#else
    float px_world = u_px_scale;
#endif
    ivec2 last = max(ivec2(u_full_res) / 2, ivec2(1)) - 1;
    vec2  hq = (vec2(p) + 0.5) * 0.5 - 0.5;
    ivec2 h0 = ivec2(floor(hq));
    vec2  f  = hq - vec2(h0);
    vec3  sum = vec3(0.0);      // (visibilities, weight)
    for (int i = 0; i < 4; ++i) {
        ivec2 o  = ivec2(i & 1, i >> 1);
        ivec2 h  = clamp(h0 + o, ivec2(0), last);
        vec2  b  = mix(1.0 - f, f, vec2(o));
        float wz = 1.0 / (1.0 + abs(texelFetch(u_tex_linear_depth, h, 1).r - z) / (2.0 * px_world));
        // Of what is a few pixels wide there may be no sample which faces the same way: then those at its depth are to be used, and
        // not the background, whose visibility is 1
        float wn = max(normal_weight(N, decode_normal(texelFetch(u_tex_normal, rep_px(h), 0).xy)), 0.01);
        sum += vec3(texelFetch(u_tex_visibility, h, 0).rg, 1.0) * (b.x * b.y * wz * wz * wn + 1e-5);
    }
    out_visibility = vec4(sum.xy / sum.z, 0.0, 0.0);
}
