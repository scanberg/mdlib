// The finished image to the (8-bit) output with triangular dither of +-1 LSB: quantisation happens only here.
//
// With MARKS those of the selection and the highlight are put over it (md_gl_marks_t). The image is anti-aliased, the marks
// are not: they are a pixel soft, by a tent over the 3x3 pixels about each, which four bilinear taps between the pixels
// make. The outline is the band in which the tent of where the marks are at all is neither 0 nor 1: two pixels wide, and
// with taps further out (u_outline_step) as many times wider.

#ifndef MARKS
#define MARKS 0
#endif

uniform sampler2D u_texture;
uniform float u_time;
uniform int   u_matte;              // the image without its background, which alpha has how much is hidden of
uniform vec3  u_background;         // as it is shown
uniform vec2  u_origin;             // the viewport's corner in the target: the textures' first pixel

out vec4 out_frag;

float hash(vec2 p) {
    vec3 p3 = fract(vec3(p.xyx) * 0.1031);
    p3 += dot(p3, p3.yzx + 33.33);
    return fract((p3.x + p3.y) * p3.z);
}

#if MARKS
uniform sampler2D u_marks;          // the output's size, filtered: selection in view, at all; highlight in view, at all
uniform sampler2D u_marks_group;    // the highlight's group: 1 + it, 8 more in view, 0 none (in 1/255)
uniform vec4  u_visible[2];         // selection, highlight
uniform vec4  u_hidden[2];
uniform vec4  u_outline[2];
uniform vec3  u_groups[7];          // the highlight's groups after the first
uniform float u_highlight;          // how much of the highlight shows
uniform int   u_outline_step;

// The mean of the four 2x2 blocks of pixels about this one, r pixels out diagonally
vec4 marks_about(vec2 px, float r, vec2 inv_size) {
    return 0.25 * (texture(u_marks, (px + vec2(-r, -r)) * inv_size) +
                   texture(u_marks, (px + vec2( r, -r)) * inv_size) +
                   texture(u_marks, (px + vec2(-r,  r)) * inv_size) +
                   texture(u_marks, (px + vec2( r,  r)) * inv_size));
}

// The highlight's group at the pixel, of the 3x3 about it where it has none (by its tent its marks reach that far):
// the one in view first, of those the last
int group_about(vec2 px, vec2 inv_size) {
    float g = texelFetch(u_marks_group, ivec2(px), 0).r;
    if (g == 0.0) {
        vec4 m = max(max(textureGather(u_marks_group, (px + vec2(-0.49, -0.49)) * inv_size),
                         textureGather(u_marks_group, (px + vec2( 0.49, -0.49)) * inv_size)),
                     max(textureGather(u_marks_group, (px + vec2(-0.49,  0.49)) * inv_size),
                         textureGather(u_marks_group, (px + vec2( 0.49,  0.49)) * inv_size)));
        g = max(max(m.x, m.y), max(m.z, m.w));
    }
    int code = int(g * 255.0 + 0.5);
    return code > 0 ? (code - 1) % 8 : 0;
}
#endif

void main() {
    vec2 px = gl_FragCoord.xy - u_origin;
    vec4 c = texelFetch(u_texture, ivec2(px), 0);

#if MARKS
    vec2 inv_size = 1.0 / vec2(textureSize(u_marks, 0));

    // The tent of the marks about the pixel, and for the outline, wider with the taps further out
    vec4 m = marks_about(px, 0.5, inv_size);
    vec4 ring = m;
    if (u_outline_step > 1) {
        ring = 0.5 * (m + marks_about(px, float(u_outline_step) - 0.5, inv_size));
    }

    if (max(max(ring.y, ring.w), max(m.y, m.w)) > 0.0) {
        vec2 vis    = m.xz;
        vec2 hidden = max(m.yw - m.xz, 0.0);
        vec2 edge   = clamp(2.0 - 2.0 * abs(2.0 * ring.yw - 1.0), 0.0, 1.0);

        // The highlight over the selection, in the colours of its group
        vec3 visible[2] = vec3[2](u_visible[0].rgb, u_visible[1].rgb);
        vec3 hidden_c[2] = vec3[2](u_hidden[0].rgb, u_hidden[1].rgb);
        vec3 outline[2] = vec3[2](u_outline[0].rgb, u_outline[1].rgb);
        if (max(ring.w, m.w) > 0.0) {
            int g = group_about(px, inv_size);
            if (g > 0) {
                visible[1] = hidden_c[1] = outline[1] = u_groups[g - 1];
            }
        }
        for (int i = 0; i < 2; ++i) {
            float k = i == 0 ? 1.0 : u_highlight;
            c = mix(c, vec4(visible[i],  1.0), u_visible[i].a * vis[i] * k);
            c = mix(c, vec4(hidden_c[i], 1.0), u_hidden[i].a * hidden[i] * k);
            c = mix(c, vec4(outline[i],  1.0), u_outline[i].a * edge[i] * k);
        }
    }
#endif

    if (u_matte != 0) {
        // What gives the image as it was when put over that background. Not premultiplied, as PNG has it
        c.a   = clamp(c.a, 0.0, 1.0);
        c.rgb = c.a > 0.5 / 255.0 ? clamp((c.rgb - u_background * (1.0 - c.a)) / c.a, 0.0, 1.0) : vec3(0.0);
    }

    vec2 p = px + u_time * 61.0;
    float d = hash(p) + hash(p + vec2(17.31, 41.17)) - 1.0;   // triangular in [-1, 1]
    // Less of it close to black and white, which it can only be to one side of: these stay as they are
    vec3 room = clamp(255.0 * min(c.rgb, 1.0 - c.rgb), 0.0, 1.0);
    out_frag = vec4(c.rgb + d * room / 255.0, c.a);
}
