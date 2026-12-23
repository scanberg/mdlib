// Separable bilateral blur of the visibilities at half resolution.
// Box kernel with half-weight end taps: with a radius of 2*n it integrates exactly n periods of the 4x4 sample
// pattern, so the interleaving structure cancels on smooth surfaces. Edge-stopping uses the distance of the tap from
// the centre pixel's tangent plane, measured in pixel footprints -> scale-free, and its normal.
//
// Beside an edge the kernel is one-sided, and what it averages lies away from the edge: in a crevice, where the visibilities
// fall off steeply, that is lighter. So it only stays as long as it is needed. Where the history holds the whole pattern
// there is nothing left to integrate, and the kernel narrows to a tent (1 2 1), which cancels the checkerboard of the
// rotated-grid picks (depth_mip.frag).
#ifndef PERSPECTIVE
#define PERSPECTIVE 1
#endif
#define BLUR_TOLERANCE_PX 2.0     // tangent-plane distance tolerance, in full-res pixel footprints
uniform sampler2D u_tex_visibility;     // half res (ambient occlusion, shadow)
uniform sampler2D u_tex_linear_depth;   // level 1: the depths of the half-res texels
uniform sampler2D u_tex_normal;         // full-res G-buffer normal
uniform usampler2D u_tex_history;       // what the temporal filter wrote, with its frame count from bit 26 on
uniform vec4  u_proj_info;
uniform vec2  u_full_res;
uniform ivec2 u_dir;
uniform float u_px_scale;       // world size of a FULL-res pixel at depth 1 (persp) / absolute (ortho)
uniform float u_z_max;
uniform int   u_temporal;       // the visibilities come from the temporal filter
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
    float g = sqrt(max(1.0 - f / 4.0, 0.0));   // no NaN of the background, whose (0, 0) is no normal
    return vec3(fenc * g, 1.0 - f / 2.0);
}
// full-res pixel represented by half-res texel p (matches the rotated-grid pick)
ivec2 rep_px(ivec2 p) { return p * 2 + ivec2(p.y & 1, p.x & 1); }

vec3 view_pos(ivec2 p, float z) { return uv_to_view((vec2(rep_px(p)) + 0.5) / u_full_res, z); }
vec3 normal(ivec2 p) { return decode_normal(texelFetch(u_tex_normal, rep_px(p), 0).xy) * vec3(1, 1, -1); }

// How much a sample with normal b counts for a surface with normal a. Where two surfaces meet they are at the same depth, and
// only their normals tell them apart: without this the light side of one leaks into the shaded crevice beside it, as a rim
float normal_weight(vec3 a, vec3 b) { return pow(clamp(dot(a, b), 0.0, 1.0), 32.0); }

void main() {
    ivec2 p = ivec2(gl_FragCoord.xy);
    float z = texelFetch(u_tex_linear_depth, p, 1).r;
    if (z >= u_z_max) { out_visibility = vec4(1.0); return; }
    vec3 N = normal(p);
    vec3 P = view_pos(p, z);
#if PERSPECTIVE
    float inv_tol = 1.0 / (BLUR_TOLERANCE_PX * u_px_scale * z);
#else
    float inv_tol = 1.0 / (BLUR_TOLERANCE_PX * u_px_scale);
#endif
    // Two periods of the pattern without a history, one with it, less the more frames it holds: none from the 16 of a period on
    int   radius = u_temporal != 0 ? 2 : 4;
    float fresh  = u_temporal != 0 ? 1.0 - smoothstep(4.0, 16.0, float(texelFetch(u_tex_history, p, 0).x >> 26)) : 1.0;
    int   reach  = fresh > 0.0 ? radius : 1;

    ivec2 last = max(ivec2(u_full_res) / 2, ivec2(1)) - 1;
    vec3  sum  = vec3(texelFetch(u_tex_visibility, p, 0).rg, 1.0);      // (visibilities, weight)
    for (int i = -reach; i <= reach; ++i) {
        if (i == 0) continue;
        ivec2 q = clamp(p + u_dir * i, ivec2(0), last);
        vec3  S = view_pos(q, texelFetch(u_tex_linear_depth, q, 1).r);
        float d = abs(dot(S - P, N)) * inv_tol;
        float w = mix(abs(i) == 1 ? 0.5 : 0.0, abs(i) == radius ? 0.5 : 1.0, fresh);
        w   *= clamp(1.0 - d, 0.0, 1.0) * normal_weight(N, normal(q));
        sum += vec3(texelFetch(u_tex_visibility, q, 0).rg, 1.0) * w;
    }
    out_visibility = vec4(sum.xy / sum.z, 0.0, 0.0);
}
