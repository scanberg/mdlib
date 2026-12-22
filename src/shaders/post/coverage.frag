// The coverage of the geometry: 1 where the G-buffer holds a surface (its colour has alpha), 0 for the background
uniform sampler2D u_texture;

out vec4 out_frag;

void main() {
    out_frag = vec4(texelFetch(u_texture, ivec2(gl_FragCoord.xy), 0).a > 0.0 ? 1.0 : 0.0);
}
