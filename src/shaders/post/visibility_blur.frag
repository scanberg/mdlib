// Separable bilateral blur of the visibilities at half resolution.
// Box kernel with half-weight end taps: with u_radius = 2*n it integrates exactly n periods of the 4x4 sample
// pattern, so the interleaving structure cancels on smooth surfaces. Edge-stopping uses the distance of the tap from
// the centre pixel's tangent plane (needs the centre normal only), measured in pixel footprints -> scale-free.
#ifndef PERSPECTIVE
#define PERSPECTIVE 1
#endif
#define BLUR_TOLERANCE_PX 2.0     // tangent-plane distance tolerance, in full-res pixel footprints
uniform sampler2D u_tex_visibility;     // half res (ambient occlusion, shadow)
uniform sampler2D u_tex_linear_depth;   // level 1: the depths of the half-res texels
uniform sampler2D u_tex_normal;         // full-res G-buffer normal
uniform vec4  u_proj_info;
uniform vec2  u_full_res;
uniform ivec2 u_dir;
uniform float u_px_scale;       // world size of a FULL-res pixel at depth 1 (persp) / absolute (ortho)
uniform float u_z_max;
uniform int   u_radius;         // even: 4 without temporal filtering (two pattern periods), 2 with it (one)
out vec4 out_visibility;

vec3 uv_to_view(vec2 uv, float z) {
#if PERSPECTIVE
    return vec3((uv * u_proj_info.xy + u_proj_info.zw) * z, z);
#else
    return vec3((uv * u_proj_info.xy + u_proj_info.zw), z);
#endif
}
vec3 decode_normal(vec2 enc) {
    vec2 fenc = enc * 4.0 - 2.0;
    float f = dot(fenc, fenc);
    float g = sqrt(1.0 - f / 4.0);
    return vec3(fenc * g, 1.0 - f / 2.0);
}
// full-res pixel represented by half-res texel p (matches the rotated-grid pick)
ivec2 rep_px(ivec2 p) { return p * 2 + ivec2(p.y & 1, p.x & 1); }

vec3 view_pos(ivec2 p, float z) { return uv_to_view((vec2(rep_px(p)) + 0.5) / u_full_res, z); }

void main() {
    ivec2 p = ivec2(gl_FragCoord.xy);
    float z = texelFetch(u_tex_linear_depth, p, 1).r;
    if (z >= u_z_max) { out_visibility = vec4(1.0); return; }
    vec3 N = decode_normal(texelFetch(u_tex_normal, rep_px(p), 0).xy) * vec3(1, 1, -1);
    vec3 P = view_pos(p, z);
#if PERSPECTIVE
    float inv_tol = 1.0 / (BLUR_TOLERANCE_PX * u_px_scale * z);
#else
    float inv_tol = 1.0 / (BLUR_TOLERANCE_PX * u_px_scale);
#endif
    ivec2 last = max(ivec2(u_full_res) / 2, ivec2(1)) - 1;
    vec3  sum  = vec3(texelFetch(u_tex_visibility, p, 0).rg, 1.0);      // (visibilities, weight)
    for (int i = -u_radius; i <= u_radius; ++i) {
        if (i == 0) continue;
        ivec2 q = clamp(p + u_dir * i, ivec2(0), last);
        vec3  S = view_pos(q, texelFetch(u_tex_linear_depth, q, 1).r);
        float d = abs(dot(S - P, N)) * inv_tol;
        float w = (abs(i) == u_radius ? 0.5 : 1.0) * clamp(1.0 - d, 0.0, 1.0);
        sum += vec3(texelFetch(u_tex_visibility, q, 0).rg, 1.0) * w;
    }
    out_visibility = vec4(sum.xy / sum.z, 0.0, 0.0);
}
