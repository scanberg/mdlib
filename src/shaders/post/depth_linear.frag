// The depth of the G-buffer as the distance along the view axis

#ifndef PERSPECTIVE
#define PERSPECTIVE 1
#endif

uniform sampler2D u_tex_depth;
uniform vec3 u_clip_info;           // z_n * z_f, z_n - z_f, z_f

out vec4 out_frag;

void main() {
    float d = texelFetch(u_tex_depth, ivec2(gl_FragCoord.xy), 0).x;
#if PERSPECTIVE
    out_frag = vec4(u_clip_info.x / (d * u_clip_info.y + u_clip_info.z));
#else
    out_frag = vec4(u_clip_info.y + u_clip_info.z - d * u_clip_info.y);
#endif
}
