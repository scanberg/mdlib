// The quads of labels (md_label_quad_t, one an instance), over the image and not over the scene: in pixels. With how much of its label
// shows, which is asked of the depth of the scene, once for the label as all of its quads have the same probe.

layout(location = 0) in vec4  in_rect;      // Lower left and size, in pixels
layout(location = 1) in vec4  in_texels;    // Lower left and size in the font. Of a background its rounding
layout(location = 2) in vec4  in_probe;     // Where in the image, and the depth above which something is in front. w: the pixels of a texel
layout(location = 3) in vec4  in_color;     // Straight alpha
layout(location = 4) in float in_grow;

uniform vec2      u_image;                  // In pixels
uniform int       u_use_depth;
uniform sampler2D u_tex_depth;              // As in the G-buffer: 1 at the near plane, 0 at the far plane

out vec2 vf_at;                             // In the font, in texels. Of a background in pixels, from its middle
flat out vec4 vf_color;
flat out vec4 vf_shape;                     // The pixels of a texel and what the outline grows by. 0 of a background, then its rounding, and
                                            // half of its size

const int RADIUS = 3;                       // As in md_label.c

// As md_label_visibility
float visibility(vec3 probe) {
    ivec2 size = textureSize(u_tex_depth, 0);
    vec2  at   = probe.xy * vec2(size);
    ivec2 lo   = ivec2(floor(at - float(RADIUS) + 0.5));
    float seen = 0.0;
    float all  = 0.0;
    for (int j = 0; j < 2 * RADIUS; ++j) {
        for (int i = 0; i < 2 * RADIUS; ++i) {
            ivec2 p = lo + ivec2(i, j);
            if (any(lessThan(p, ivec2(0))) || any(greaterThanEqual(p, size))) continue;
            vec2  t = max(1.0 - abs(vec2(p) + 0.5 - at) / float(RADIUS), 0.0);
            float w = t.x * t.y;
            all += w;
            if (texelFetch(u_tex_depth, p, 0).r <= probe.z) seen += w;
        }
    }
    return all > 0.0 ? seen / all : 1.0;
}

void main() {
    vec2  corner = vec2(float(gl_VertexID & 1), float(gl_VertexID >> 1));
    float scale  = in_probe.w;
    float shows  = u_use_depth != 0 ? visibility(in_probe.xyz) : 1.0;

    vec2 pixel;
    if (scale > 0.0) {
        pixel    = in_rect.xy + corner * in_rect.zw;
        vf_at    = in_texels.xy + corner * in_texels.zw;
        vf_shape = vec4(scale, in_grow, 0.0, 0.0);
    } else {
        // With a pixel around it, for the smooth ends of its edges
        vec2 from_middle = (corner - 0.5) * (in_rect.zw + 2.0);
        pixel    = in_rect.xy + 0.5 * in_rect.zw + from_middle;
        vf_at    = from_middle;
        vf_shape = vec4(0.0, in_texels.x, 0.5 * in_rect.zw);
    }
    vf_color    = vec4(in_color.rgb, in_color.a * shows);
    gl_Position = shows > 0.0 ? vec4(pixel / u_image * 2.0 - 1.0, 0.0, 1.0) : vec4(2.0, 2.0, 2.0, 1.0);
}
