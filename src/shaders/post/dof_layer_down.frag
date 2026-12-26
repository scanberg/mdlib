// Part of the half-res depth of field, where there is something over the scene (translucent surfaces, volumes): that at half res, as
// the mean of the 4, and its circles of confusion. It is one layer, as far away as what is seen of it is in the mean.
uniform sampler2D u_tex_radiance;       // full-res, premultiplied
uniform sampler2D u_tex_radiance_depth; // (coverage / depth, coverage), of what is known to be how far away
uniform float u_focus;
uniform float u_aperture_px;     // half-res px
uniform float u_max_coc_px;      // half-res px
layout(location = 0) out vec4 out_layer;    // premultiplied, the colors compressed (dof_prepass)
layout(location = 1) out vec4 out_coc;      // (coc, 1, coverage) * coverage

void main() {
    ivec2 p = ivec2(gl_FragCoord.xy) * 2;
    ivec2 last = textureSize(u_tex_radiance, 0) - 1;
    vec4  layer = vec4(0.0);
    vec3  coc = vec3(0.0);
    for (int i = 0; i < 4; ++i) {
        ivec2 q = min(p + ivec2(i & 1, i >> 1), last);
        vec4  c = max(texelFetch(u_tex_radiance, q, 0), vec4(0.0));
        vec2  d = texelFetch(u_tex_radiance_depth, q, 0).rg;
        // compress(rgb / a) * a
        layer += vec4(c.rgb * (c.a / max(c.a + max(max(c.r, c.g), c.b), 1.0e-6)), c.a);
        // aperture * (1 - focus / z), linear in 1 / z: that of the mean is the mean of them
        if (d.y > 0.0) coc += vec3(clamp(u_aperture_px * (1.0 - u_focus * d.x / d.y), -u_max_coc_px, u_max_coc_px), 1.0, c.a) * d.y;
    }
    out_layer = layer * 0.25;
    out_coc   = vec4(coc * 0.25, 0.0);
}
