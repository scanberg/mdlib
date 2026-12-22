uniform sampler2D u_texture;
uniform vec2 u_origin;              // of the viewport in the target: the first pixel of the texture

out vec4 out_frag;

void main() {
    out_frag = texelFetch(u_texture, ivec2(gl_FragCoord.xy - u_origin), 0);
}
