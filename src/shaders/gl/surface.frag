// What is rasterized as it is: splines, lines and triangles.

smooth in vec3 vf_view_coord;
smooth in vec3 vf_view_vel;
smooth in vec4 vf_color;
smooth in vec3 vf_view_normal;
flat   in uint vf_pick;
flat   in uint vf_flags;

void main() {
    write_fragment(vf_view_coord, vf_view_vel, normalize(vf_view_normal), vf_color, vf_pick, vf_flags);
}
