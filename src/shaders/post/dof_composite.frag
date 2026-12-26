// Part of the half-res depth of field: prepass -> tiles -> gather (far) / near bands -> composite.
// Full-res composite. The far layer replaces the sharp image according to this pixel's own full-res CoC (so blurred
// background does not leak onto sharp edges at half-res granularity); the premultiplied near layer goes on top once.
//
// What is over the scene (dof_layer) stays a layer of its own, which goes over this image. It is not the same over all that is in a
// pixel: none of it is over what of the near field is in front of it, and through the blurred edge of a surface it is as beside that.
uniform sampler2D u_tex_color;   // full-res sharp HDR
uniform sampler2D u_tex_linear_depth;
uniform sampler2D u_tex_far;     // half-res far layer and what is behind the foreground, premultiplied (bilinear), see dof_gather
uniform sampler2D u_tex_near;    // half-res near layer, premultiplied and unnormalised (bilinear), see dof_near
uniform sampler2D u_tex_albedo;      // of the G-buffer: alpha > 0 where it holds a surface
uniform sampler2D u_tex_far_cover;   // .r = their coverage by the geometry, premultiplied as they are
uniform sampler2D u_tex_near_cover;  // .g = its circle of confusion, half-res px, premultiplied too
uniform sampler2D u_tex_radiance;    // full-res sharp, what is over the scene, premultiplied
uniform sampler2D u_tex_layer;       // half-res, blurred, its colors compressed (bilinear)
uniform sampler2D u_tex_layer_beside;
uniform sampler2D u_tex_layer_coc;   // .r = in half-res px, .g = its coverage where it is not blurred
uniform int   u_use_layer;
uniform float u_focus;
uniform float u_aperture_px;     // full-res px
uniform float u_max_coc_px;      // full-res px
layout(location = 0) out vec4 out_frag;
layout(location = 1) out vec4 out_cover;   // of the geometry, and of the layer: how much is not beyond its blurred edge
layout(location = 2) out vec4 out_layer;
// Thin-lens circle of confusion, normalised so it is independent of scene scale:
//   coc = aperture * (1 - z_focus / z)        (signed; < 0 in front of the focus plane)
// (1 - zf/z) = (1/zf - 1/z) * zf. Without the zf factor the blur would shrink as 1/zf when zooming out, so the same
// setting would look different for every scene scale.
// u_aperture_px is the CoC (in px of the target being written) of an object at infinity.
float signed_coc_px(float z, float z_focus, float aperture_px, float max_px) {
    return clamp(aperture_px * (1.0 - z_focus / z), -max_px, max_px);
}
// The layers hold colours compressed by dof_prepass, the blend happens in that space. It is of the geometry alone: where there is
// none they are 0, which is no color to blend with, so what the coverage has taken off them is left out of it
vec3 compress(vec3 c) {
    return c / (1.0 + max(max(c.r, c.g), c.b));
}
vec3 decompress(vec3 c, float coverage) {
    return c / max(1.0 - max(max(c.r, c.g), c.b) / max(coverage, 1.0e-3), 1.0e-3);
}
// How much is seen of the layer behind a surface, by their circles of confusion: 0 where the surface is in front. The layer has that of
// the mean of all in it, of which some can be before the surface
float seen_behind(float surface, float layer) {
    return clamp(1.5 + 2.5 * (surface - layer) / max(abs(layer), 1.5), 0.0, 1.0);
}
void main() {
    ivec2 q = ivec2(gl_FragCoord.xy);
    vec3 sharp_hdr = texelFetch(u_tex_color, q, 0).rgb;
    vec3 sharp = compress(max(sharp_hdr, vec3(0)));
    float coc = signed_coc_px(texelFetch(u_tex_linear_depth, q, 0).r, u_focus, u_aperture_px, u_max_coc_px);
    vec2 uv = (vec2(q) + 0.5) * 0.5 / vec2(textureSize(u_tex_far, 0));
    vec4 far  = texture(u_tex_far, uv);
    vec4 near = texture(u_tex_near, uv);
    float sharp_cover = texelFetch(u_tex_albedo, q, 0).a > 0.0 ? 1.0 : 0.0;
    float near_cover  = texture(u_tex_near_cover, uv).r;
    float far_cover   = texture(u_tex_far_cover, uv).r;
    float near_coc    = -texture(u_tex_near_cover, uv).g / max(near.a, 1.0e-6);
    // The near field holds the sum of colour * coverage and of coverage over all bands; overlapping foregrounds can
    // cover a pixel more than once
    float near_a = min(near.a, 1.0);
    near_cover *= near_a / max(near.a, 1.0e-6);
    near = vec4(near.rgb * (near_a / max(near.a, 1.0e-6)), near_a);
    float blur = smoothstep(1.0, 3.0, abs(coc));
    // The layer over the near field here, and over all else
    vec4  over_near = vec4(0.0), over_base = vec4(0.0);
    float layer_cover = 1.0;
    if (u_use_layer != 0) {
        vec4  layer = max(texelFetch(u_tex_radiance, q, 0), vec4(0.0));
        layer.rgb *= layer.a / max(layer.a + max(max(layer.r, layer.g), layer.b), 1.0e-6);
        vec2  own = texture(u_tex_layer_coc, uv).rg;
        float layer_coc = own.r, layer_blur = smoothstep(0.5, 1.5, abs(layer_coc));
        vec4  beside  = texture(u_tex_layer_beside, uv);
        vec4  blurred = sharp_cover > 0.0 ? texture(u_tex_layer, uv) : beside;      // Next to a surface the texels are of that
        layer = mix(layer, blurred * seen_behind(0.5 * coc, layer_coc), layer_blur);
        over_near = layer * seen_behind(near_coc, layer_coc);
        over_base = mix(layer, beside, sharp_cover * blur * (coc < 0.0 ? 1.0 : 1.0 - far_cover));
        layer     = mix(over_base, over_near, near_a);
        out_layer = vec4(decompress(layer.rgb, layer.a), layer.a);
        layer_cover = mix(1.0, min(layer.a / max(own.g, 1.0e-3), 1.0), layer_blur);
    }
    if (blur == 0.0 && near.a == 0.0) {
        out_frag  = vec4(sharp_hdr, 1.0);   // exactly the input where nothing is blurred
        out_cover = vec4(sharp_cover, layer_cover, 0.0, 0.0);
        return;
    }
    // Where nothing is known to be behind the foreground there is more of it
    vec4  own    = near.a > 0.0 ? vec4(near.rgb, near_cover) / near.a : vec4(sharp, sharp_cover);
    vec4  base   = mix(vec4(sharp, sharp_cover), vec4(far.rgb, far_cover) + (1.0 - far.a) * own, blur);
    vec4  result = base * ((1.0 - near.a) * (1.0 - over_base.a)) + vec4(near.rgb, near_cover) * (1.0 - over_near.a);
    result /= max(1.0 - mix(over_base.a, over_near.a, near.a), 1.0e-3);     // The layer goes over it
    out_frag  = vec4(decompress(result.rgb, result.a), 1.0);
    out_cover = vec4(result.a, layer_cover, 0.0, 0.0);
}
