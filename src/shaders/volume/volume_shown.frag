// How many entries of the transfer function up to each one have an opacity, for volume.frag to tell whether a range of values shows
// anything by two of them

uniform sampler2D u_tex_tf;
layout(location = 0) out float out_count;
void main() {
    float count = 0.0;
    for (int i = 0; i <= int(gl_FragCoord.x); ++i) count += texelFetch(u_tex_tf, ivec2(i, 0), 0).a > 0.0 ? 1.0 : 0.0;
    out_count = count;
}
