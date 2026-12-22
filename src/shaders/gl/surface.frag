// What is rasterized as it is: splines, lines and triangles.

in VS_FS {
    smooth vec3 view_coord;
    smooth vec3 view_vel;
    smooth vec4 color;
    smooth vec3 view_normal;
    flat   uint pick;
    flat   uint flags;
} IN;

void main() {
    write_fragment(IN.view_coord, IN.view_vel, normalize(IN.view_normal), IN.color, IN.pick, IN.flags);
}
