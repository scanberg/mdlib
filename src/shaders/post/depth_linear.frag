// The depth of the G-buffer as the distance along the view axis

#ifndef PERSPECTIVE
#define PERSPECTIVE 1
#endif

uniform sampler2D u_tex_depth;
uniform vec2 u_depth_row;           // Of the projection: the depth times w is x * z + y, z in view space
uniform float u_z_far;              // Where the depth is 0

out vec4 out_frag;

void main() {
    float d = texelFetch(u_tex_depth, ivec2(gl_FragCoord.xy), 0).x;
#if PERSPECTIVE
    out_frag = vec4(d > 0.0 ? u_depth_row.y / (d + u_depth_row.x) : u_z_far);
#else
    out_frag = vec4((u_depth_row.y - d) / u_depth_row.x);
#endif
}
