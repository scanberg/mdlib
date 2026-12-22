uniform sampler2D u_tex;
uniform float u_weight;

out vec4 out_frag;

void main() {
    ivec2 px = ivec2(gl_FragCoord.xy);
    vec3 cc = texelFetch(u_tex, px, 0).rgb;
    vec3 cl = texelFetch(u_tex, px + ivec2(-1,  0), 0).rgb;
    vec3 ct = texelFetch(u_tex, px + ivec2( 0,  1), 0).rgb;
    vec3 cr = texelFetch(u_tex, px + ivec2( 1,  0), 0).rgb;
    vec3 cb = texelFetch(u_tex, px + ivec2( 0, -1), 0).rgb;

    float pos_weight = 1.0 + u_weight;
    float neg_weight = -u_weight * 0.25;
    out_frag = vec4(vec3(pos_weight * cc + neg_weight * (cl + ct + cr + cb)), 1.0);
}
