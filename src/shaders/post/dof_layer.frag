// Part of the half-res depth of field: what is over the scene (dof_layer_down) blurred, by a disk of the circle of confusion it has
// about here, of samples as in dof_gather.
//
// A surface cuts it off: only what is before it is there. The mean is not of what a nearer surface than the one here has cut, or it
// would fade toward the edge of that surface. And through the blurred edge of a surface shows what is behind that, with all of the
// layer before it: about what it is beside the edge, where the surfaces are deeper.
uniform sampler2D u_tex_layer;      // mipmapped, premultiplied
uniform sampler2D u_tex_layer_coc;  // mipmapped, (coc, 1, coverage) * coverage
uniform sampler2D u_tex;            // mipmapped, .a = the circle of confusion of the surfaces
uniform sampler2D u_tex_cover;      // .r = whether there is one
layout(location = 0) out vec4 out_layer;
layout(location = 1) out vec4 out_beside;   // The layer beside the surface here
layout(location = 2) out vec4 out_coc;      // The circle of confusion of the layer, and its coverage where it is not blurred

const float GOLDEN_ANGLE = 2.39996323;
const float SQRT_PI      = 1.7724539;

// The mean over a disk, of the layer over surfaces as deep as this one or deeper (at_least 1.5), or deeper (-0.5). here: what it is
// where there are none
vec4 mean(int samples, float r, float surface, float at_least, vec4 here) {
    vec2  inv_size = 1.0 / vec2(textureSize(u_tex_layer, 0));
    float lod  = max(log2(r * SQRT_PI / sqrt(float(samples))), 0.0);
    vec4  sum  = vec4(0.0);
    float seen = 0.0;
    for (int i = 0; i < samples; ++i) {
        float a  = float(i) * GOLDEN_ANGLE;
        vec2  uv = (gl_FragCoord.xy + vec2(cos(a), sin(a)) * (r * sqrt((float(i) + 0.5) / float(samples)))) * inv_size;
        float w  = clamp(at_least + 2.0 * (textureLod(u_tex, uv, lod).a - surface) / max(r, 1.5), 0.0, 1.0);
        if (w <= 0.0) continue;
        sum  += w * textureLod(u_tex_layer, uv, lod);
        seen += w;
    }
    return (sum + here * max(1.0 - seen, 0.0)) / max(seen, 1.0);
}

void main() {
    ivec2 p  = ivec2(gl_FragCoord.xy);
    vec2  uv = gl_FragCoord.xy / vec2(textureSize(u_tex_layer, 0));

    // These here, or beside it those of the nearest there is: the finest level that has any outweighs the coarser ones
    vec3  near = vec3(0.0);
    float weight = 1.0;
    for (int level = 0; level < 7; ++level) {
        near   += weight * textureLod(u_tex_layer_coc, uv, float(level)).rgb;
        weight *= 1.0 / 16.0;
    }
    near.xz /= max(near.y, 1.0e-12);
    float coc = near.x, surface = texelFetch(u_tex, p, 0).a;
    vec4  layer = texelFetch(u_tex_layer, p, 0);
    if (near.y > 0.0 && abs(coc) > 0.5) layer = mean(32, abs(coc), surface, 1.5, layer);
    vec4  beside = layer;
    if (near.y > 0.0 && abs(surface) > 0.5 && texelFetch(u_tex_cover, p, 0).r > 0.0) beside = mean(16, abs(surface), surface, -0.5, layer);
    out_layer  = layer;
    out_beside = beside;
    out_coc    = near.xzzz;
}
