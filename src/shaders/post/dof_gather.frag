// Part of the half-res depth of field: prepass -> tiles -> gather (far) / near bands -> composite.
// Far field (what is at / behind the focus plane), scatter-as-gather evaluated as a quadrature rather than a point
// sampled estimate: the disk of the centre's own CoC is integrated with a fixed pattern (no per-pixel or per-frame
// rotation), every sample reading the mip level whose texels are as large as the spacing between samples, so it stands
// for the average over its share of the disk. The result is smooth in space and time on its own; a noisy estimate
// (rotated per frame for TAA to average) flickers instead, since TAA clips the history to the 3x3 neighbourhood of the
// current frame, which cannot hold the variance of noise correlated over several pixels.
//
// A sample contributes where its own CoC reaches the centre too, so a blurred background never bleeds over a sharper
// object in front of it.
//
// Where the centre belongs to the foreground (near field, dof_near), what shows through its blurred edge is what is
// behind it. That is not known, but it is about what is seen beside the edge: the mean of all that is deeper than the
// centre within its own CoC, be it far, in focus or itself a part of the foreground that is less blurred. (Only from
// the far field it would often be the backdrop, as a bright outline of one atom before another.) Where nothing within it
// is deeper there is no edge.
//
// Output (consumed by dof_composite): (rgb, coverage) * a, a = whether anything is known, 1 but for the foreground.
#ifndef TILE
#define TILE 8
#endif
#ifndef FAR_SAMPLES
#define FAR_SAMPLES 32
#endif
#ifndef BEHIND_SAMPLES
#define BEHIND_SAMPLES 32
#endif
uniform sampler2D u_tex;            // half-res: rgb, signed coc (half-res px), mipmapped
uniform sampler2D u_tex_tile;       // .r = gather radius per tile (half-res px)
uniform sampler2D u_tex_far_src;    // mipmapped (rgb, 1) * far CoC
uniform sampler2D u_tex_coc_src;    // mipmapped (-, -, (coc, coverage) * far CoC)
uniform sampler2D u_tex_cover;      // .r = coverage of u_tex, mipmapped
layout(location = 0) out vec4 out_far;
layout(location = 1) out vec4 out_cover;

const float GOLDEN_ANGLE = 2.39996323;
const float SQRT_PI      = 1.7724539;

// Sample i of n on the unit disk (Vogel spiral)
vec2 disk(int i, int n) {
    float a = float(i) * GOLDEN_ANGLE;
    return vec2(cos(a), sin(a)) * sqrt((float(i) + 0.5) / float(n));
}

void main() {
    ivec2 p = ivec2(gl_FragCoord.xy);
    vec4  c = texelFetch(u_tex, p, 0);
    float c_cover = texelFetch(u_tex_cover, p, 0).r;
    float R = texelFetch(u_tex_tile, min(p / TILE, textureSize(u_tex_tile, 0) - 1), 0).r;
    if (R < 0.5) {
        out_far   = vec4(c.rgb, 1.0);
        out_cover = vec4(c_cover);
        return;
    }

    vec3  far = c.rgb;
    float far_cover = c_cover;
    float cc  = c.a;
    if (cc > 1.0) {
        vec2  inv_size = 1.0 / vec2(textureSize(u_tex_far_src, 0));
        vec2  uv0      = (vec2(p) + 0.5) * inv_size;
        const int NF = FAR_SAMPLES;
        float spacing = max(cc * SQRT_PI / sqrt(float(NF)), 1.0);   // cc * sqrt(pi / NF)
        float lod     = log2(spacing);
        vec4  acc     = vec4(0);
        float cover   = 0.0;
        for (int i = 0; i < NF; ++i) {
            vec2  o  = disk(i, NF) * cc;
            vec2  uv = uv0 + o * inv_size;
            vec4  s  = textureLod(u_tex_far_src, uv, lod);
            if (s.a <= 1.0e-4) continue;
            vec2  sc    = textureLod(u_tex_coc_src, uv, lod).ba;
            float reach = clamp((min(sc.x / s.a, cc) - length(o)) / spacing + 0.5, 0.0, 1.0);
            acc   += s * reach;
            cover += sc.y * reach;
        }
        // The centre counts as one sample of its own CoC: where little or nothing reaches it the result goes smoothly
        // to the centre's colour instead of switching to it.
        far       = (acc.rgb + c.rgb * cc) / (acc.a + cc);
        far_cover = (cover + c_cover * cc) / (acc.a + cc);
    }

    vec4  behind  = vec4(0);
    float behind_cover = 0.0;
    float is_near = smoothstep(0.5, 1.5, -cc);
    if (is_near > 0.0) {
        vec2  inv_size = 1.0 / vec2(textureSize(u_tex, 0));
        vec2  uv0      = (vec2(p) + 0.5) * inv_size;
        const int NB = BEHIND_SAMPLES;
        float r   = max(-cc, 1.5);
        float lod = max(log2(r * SQRT_PI / sqrt(float(NB))) - 1.0, 0.0);    // Finer than their spacing: less of the foreground in them
        for (int i = 0; i < NB; ++i) {
            vec2  uv = uv0 + disk(i, NB) * r * inv_size;
            vec4  s  = textureLod(u_tex, uv, lod);
            float w  = clamp(2.0 * (s.a - cc) / r - 0.5, 0.0, 1.0);
            if (w <= 0.0) continue;
            behind       += vec4(s.rgb, 1.0) * w;
            behind_cover += textureLod(u_tex_cover, uv, lod).r * w;
        }
        float known = smoothstep(0.0, 1.5, behind.a) / max(behind.a, 1.0e-6);
        behind       *= known;
        behind_cover *= known;
    }
    out_far   = mix(vec4(far, 1.0), behind, is_near);
    out_cover = vec4(mix(far_cover, behind_cover, is_near));
}
