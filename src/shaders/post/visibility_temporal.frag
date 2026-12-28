// Temporal accumulation of the half-res visibilities, between the estimators and the spatial blur.
//
// The blur can only remove the interleaved sampling pattern where it finds a full period of it on the same surface.
// In crevasses, on small atoms and along silhouettes the bilateral weights cut it short and the raw per-pixel estimate
// shows through. There is no spatial neighbourhood left to borrow samples from there, so this pass borrows from earlier
// frames instead: the estimators permute the pattern every frame and the history averages each pixel over all of it.
//
// Unlike the TAA resolve, history is not clamped to the colour of the current neighbourhood (this noise is much coarser
// than a 3x3 window). It is accepted or rejected on geometry: a history texel is used when it lies on the tangent plane
// of the current surface point and faces the same way, both expressed in the previous frame's view space.
//
// The history is a jitter average, like the TAA history: texels are reprojected with the jitter-free velocity, so with a
// still camera every texel reads exactly its own history while the camera jitter moves the sample point under it.
#ifndef PERSPECTIVE
#define PERSPECTIVE 1
#endif
#define N_STILL     32.0    // history length (frames) for still content: two periods of the 16 frame pattern cycle
#define N_MOVING    4.0     // history length for content that moves MOVING_PX or more per frame. What is found in screen space
#define MOVING_PX   1.0     // changes with the view, so a long history lags behind (full-res px per frame)
#define TURN        1.0     // The same for the turn of the view or of the light about a surface, in degrees per frame: what is close
                            // to the axis of a rotation hardly moves on screen, but how it is lit changes as much as elsewhere. The noise
                            // of n frames goes with 1 / sqrt(n) and their lag with n * turn, least together for n ~ turn^(-2/3)
#define TOL_PX      1.5     // tangent-plane distance, in full-res pixel footprints, below which history is fully trusted
#define MIN_NZ      0.25    // |N.z| floor for the plane test, so a tap far behind a silhouette is not on its plane

uniform sampler2D u_tex_visibility;     // half res (ambient occlusion, shadow) of this frame
uniform sampler2D u_tex_linear_depth;   // level 1: the depths of the half-res texels
uniform usampler2D u_tex_history;       // half res, of the previous frame: see history_pack
uniform sampler2D u_tex_normal;         // full-res G-buffer normal
uniform sampler2D u_tex_velocity;       // full-res screen-space motion in uv, jitter excluded (prev uv = uv - vel)

uniform vec4  u_proj_info;
uniform vec4  u_proj_info_prev;
uniform mat4  u_curr_to_prev;       // view space (z into the screen) of this frame -> view space of the previous frame
uniform vec2  u_jitter_delta;       // (jitter this frame - jitter previous frame), full-res px
uniform vec2  u_full_res;
uniform float u_px_scale;
uniform float u_z_max;
uniform int   u_history_valid;
uniform float u_light_turn;         // Of the key light in the world since the previous frame (radians)

layout(location = 0) out uvec2 out_history;
layout(location = 1) out vec4  out_visibility;

vec3 uv_to_view(vec2 uv, float z, vec4 proj_info) {
#if PERSPECTIVE
    return vec3((uv * proj_info.xy + proj_info.zw) * z, z);
#else
    return vec3((uv * proj_info.xy + proj_info.zw), z);
#endif
}

vec3 decode_normal(vec2 enc) {
    vec2 fenc = enc * 4.0 - 2.0;
    float f = dot(fenc, fenc);
    float g = sqrt(1.0 - f / 4.0);
    return vec3(fenc * g, 1.0 - f / 2.0);
}

// Full-res pixel picked for half-res texel h by the rotated-grid downsample (see depth_mip.frag)
ivec2 rep_px(ivec2 h) { return h * 2 + ivec2(h.y & 1, h.x & 1); }

// How much a sample with normal b counts for a surface with normal a. Where two surfaces meet they are at the same depth, and
// only their normals tell them apart: without this the light side of one leaks into the shaded crevice beside it, as a rim
float normal_weight(vec3 a, vec3 b) { return pow(clamp(dot(a, b), 0.0, 1.0), 32.0); }

// A texel of the history, in 64 bits: ambient occlusion 13, shadow 13, frame count 6 (0: background) | normal 2 x 6, depth 20
//   - The visibilities are fed back. What a frame adds to a long history is a 32nd of the difference to it, which is lost where
//     it is less than half a step: with 8 bits the history would stop up to 6 % short of where it is heading, with 13 at 0.2 %.
//   - The depth is tested at the scale of the footprint of a pixel. It is the top bits of the float, from 2^-5 on, whose steps are
//     2^-15 of the value or less. Those of a half float are more than a footprint at 4K.
#define HISTORY_Z_MIN 0.03125
uvec2 history_pack(vec2 vis, float count, vec2 enc, float z) {
    uvec2 v = uvec2(vis * 8191.0 + 0.5);
    uvec2 n = uvec2(enc * 63.0 + 0.5);
    uint  d = (floatBitsToUint(max(z, HISTORY_Z_MIN)) - floatBitsToUint(HISTORY_Z_MIN) + 128u) >> 8;
    return uvec2(v.x | (v.y << 13) | (uint(count) << 26), n.x | (n.y << 6) | (d << 12));
}
vec2  history_visibility(uvec2 h) { return vec2(h.x & 8191u, (h.x >> 13) & 8191u) / 8191.0; }
float history_count     (uvec2 h) { return float(h.x >> 26); }
vec2  history_normal    (uvec2 h) { return vec2(h.y & 63u, (h.y >> 6) & 63u) / 63.0; }
float history_depth     (uvec2 h) { return uintBitsToFloat(((h.y >> 12) << 8) + floatBitsToUint(HISTORY_Z_MIN)); }

void main() {
    ivec2 hp = ivec2(gl_FragCoord.xy);
    vec2  c  = texelFetch(u_tex_visibility, hp, 0).rg;
    float z  = texelFetch(u_tex_linear_depth, hp, 1).r;
    ivec2 fp = rep_px(hp);
    vec2  enc = texelFetch(u_tex_normal, fp, 0).xy;
    if (z >= u_z_max) {
        out_history    = uvec2(0u);
        out_visibility = vec4(1.0);
        return;
    }

    vec2  px = vec2(fp) + 0.5;
    vec3  P  = uv_to_view(px / u_full_res, z, u_proj_info);
    vec3  N  = decode_normal(enc) * vec3(1, 1, -1);
    vec2  vel_px = texelFetch(u_tex_velocity, fp, 0).xy * u_full_res;

#if PERSPECTIVE
    float px_world = u_px_scale * z;
#else
    float px_world = u_px_scale;
#endif

    // This surface point in the previous frame. Its depth comes from the camera motion; its screen position from the
    // velocity, which also carries the motion of the atoms. Only atom motion along the view axis is unaccounted for.
    float zp = (u_curr_to_prev * vec4(P, 1.0)).z;
    vec3  Pp = uv_to_view((px - vel_px + u_jitter_delta) / u_full_res, zp, u_proj_info_prev);
    vec3  Np = mat3(u_curr_to_prev) * N;
    vec3  plane = normalize(vec3(Np.xy, (Np.z < 0.0 ? -1.0 : 1.0) * max(abs(Np.z), MIN_NZ)));
    float inv_tol = 1.0 / (TOL_PX * px_world);

    // Where the history of this texel is, in half-res texels, with the jitter left out. History is interpolated on
    // the regular half-res grid: still content then reads exactly its own texel (the rotated-grid picks of diagonal
    // neighbours are only sqrt(2) px apart, a filter on true positions would blend them in every frame).
    vec2 hq = vec2(hp) - 0.5 * vel_px;

    vec3  prev = vec3(0.0);     // (visibilities, frame count)
    ivec2 half_size = max(ivec2(u_full_res) / 2, ivec2(1));
    if (u_history_valid != 0 && all(greaterThan(hq, vec2(-0.5))) && all(lessThan(hq, vec2(half_size) - 0.5))) {
        ivec2 h0 = ivec2(floor(hq));
        vec2  f  = hq - vec2(h0);
        vec4  bilinear  = vec4(0.0);    // 2x2 at h0, bilinear x geometric weights: (sum, weight)
        vec4  geometric = vec4(0.0);    // 3x3 around h0, geometric weights only, to fall back on
        for (int y = -1; y <= 1; ++y) {
            for (int x = -1; x <= 1; ++x) {
                ivec2 h = h0 + ivec2(x, y);
                if (any(lessThan(h, ivec2(0))) || any(greaterThanEqual(h, half_size))) continue;

                uvec2 hist  = texelFetch(u_tex_history, h, 0).xy;
                float count = history_count(hist);
                if (count == 0.0) continue;     // background last frame: disoccluded
                vec3  H = uv_to_view((vec2(rep_px(h)) + 0.5) / u_full_res, history_depth(hist), u_proj_info_prev);
                float w = clamp(2.0 - abs(dot(H - Pp, plane)) * inv_tol, 0.0, 1.0);
                w *= normal_weight(Np, decode_normal(history_normal(hist)) * vec3(1, 1, -1));
                vec4  s = vec4(history_visibility(hist), count, 1.0) * w;
                vec2  b = mix(1.0 - f, f, vec2(x, y));
                if (x >= 0 && y >= 0) bilinear += s * (b.x * b.y);
                geometric += s;
            }
        }
        if (bilinear.w > 1e-3) {
            prev = bilinear.xyz / bilinear.w;
        } else if (geometric.w > 1e-3) {
            // The texel's own history is on another surface. Typical in crevasses, where the camera jitter moves the
            // picked pixel from one atom to the next: continue from the neighbours on this surface, at reduced trust.
            prev = geometric.xyz / geometric.w * vec3(1.0, 1.0, 0.5);
        }
    }

    // Whole frames: what is left of one after the reduced trust above is worth less than the estimate of this frame
    float n_max = floor(mix(N_STILL, N_MOVING, clamp(length(vel_px) / MOVING_PX, 0.0, 1.0)) + 0.5);
#if PERSPECTIVE
    float turn  = max(u_light_turn, length(mat3(u_curr_to_prev) * normalize(P) - normalize(Pp)));
#else
    float turn  = max(u_light_turn, length(mat3(u_curr_to_prev) * vec3(0, 0, 1) - vec3(0, 0, 1)));
#endif
    n_max       = min(n_max, floor(1.5 + pow(radians(TURN) / max(turn, 1e-6), 2.0 / 3.0)));
    float n     = min(floor(prev.z + 1e-3) + 1.0, n_max);
    vec2  vis   = mix(prev.xy, c, 1.0 / n);

    out_history    = history_pack(vis, n, enc, z);
    out_visibility = vec4(vis, 0.0, 0.0);
}
