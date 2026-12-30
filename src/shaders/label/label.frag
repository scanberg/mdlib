// A character out of the distances to its outline, or the box behind a text. Both by how far inside of an edge the pixel is, which is
// how much of the pixel is covered where that is less than half of one.

uniform sampler2D u_tex_font;       // 128 / 255 on the outline, more inside
uniform float     u_font_range;     // The texels from there to 1

in vec2 vf_at;
flat in vec4 vf_color;
flat in vec4 vf_shape;

layout(location = 0) out vec4 out_color;    // Premultiplied

void main() {
    float inside;                   // In pixels
    if (vf_shape.x > 0.0) {
        float value = textureLod(u_tex_font, vf_at / vec2(textureSize(u_tex_font, 0)), 0.0).r;
        inside = (value * 255.0 - 128.0) / 127.0 * u_font_range * vf_shape.x + vf_shape.y;
    } else {
        vec2 q = abs(vf_at) - vf_shape.zw + vf_shape.y;
        inside = vf_shape.y - length(max(q, 0.0)) - min(max(q.x, q.y), 0.0);
    }
    float alpha = vf_color.a * clamp(inside + 0.5, 0.0, 1.0);
    out_color = vec4(vf_color.rgb * alpha, alpha);
}
