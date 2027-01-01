// POINTS. What a batch is drawn over, read by index.

uniform BUFFER  u_point_xyz;      // RGB32F
uniform BUFFER  u_point_velocity; // RGB32F, HAS_VELOCITY
uniform BUFFER  u_point_radius;   // R32F,   HAS_RADIUS
uniform BUFFER  u_point_color;    // RGBA8,  HAS_COLOR
uniform UBUFFER u_point_flags;    // R8UI,   HAS_FLAGS
uniform UBUFFER u_point_visible;  // R32UI,  HAS_VISIBLE: a bit per point, those of a subset
uniform UBUFFER u_point_pick;     // R32UI,  HAS_PICK
uniform UBUFFER u_point_source;   // R32UI,  HAS_SOURCE: the point it has its color, flags and place in the subset from

vec3  point_xyz     (uint i) { return FETCH(u_point_xyz, int(i)).xyz; }
vec3  point_velocity(uint i) { return (u_has & HAS_VELOCITY) != 0u ? FETCH(u_point_velocity, int(i)).xyz : vec3(0.0); }
float point_radius  (uint i) { return (u_has & HAS_RADIUS)   != 0u ? FETCH(u_point_radius, int(i)).x : 1.0; }
vec4  point_color   (uint i) { return (u_has & HAS_COLOR)    != 0u ? FETCH(u_point_color, int(i)) : vec4(1.0); }
uint  point_flags   (uint i) { return (u_has & HAS_FLAGS)    != 0u ? FETCH(u_point_flags, int(i)).x : 0u; }

// What point i picks as, and a primitive as itself
uint point_pick(uint i) {
    uint pick = (u_has & HAS_PICK) != 0u ? FETCH(u_point_pick, int(i)).x : i;
    return pick == NONE || u_pick_points == NONE ? NONE : u_pick_points + pick;
}
uint prim_pick(uint id) { return u_pick_prims == NONE ? NONE : u_pick_prims + id; }

// Whether point i is shown: of the subset, not transparent and, in the marks, marked. A primitive is shown when all its points are.
bool point_shown(uint i, out vec4 color, out uint flags) {
    if ((u_has & HAS_SOURCE) != 0u) i = FETCH(u_point_source, int(i)).x;
    flags = point_flags(i);
    color = point_color(i);
    if ((u_has & HAS_VISIBLE) != 0u && ((FETCH(u_point_visible, int(i >> 5u)).x >> (i & 31u)) & 1u) == 0u) return false;
#if MARKS
    if ((flags & (FLAG_SELECTED | FLAG_HIGHLIGHTED)) == 0u) return false;
#endif
    return color.a > 0.0;
}

// COPIES. instance_load reads the transforms of copy i of the draw, and the positions and directions of the points are
// taken into world space through them. The velocity of a point is its displacement over the last frame in world space: the
// motion of the point (v, in the frame of the points) carried by the transform of the previous frame, and the motion of the
// copy itself, which is 0 when the transform did not change.

uniform BUFFER u_instances;     // RGBA32F, 6 per copy: the rows of its transform and of the previous one
uniform int    u_instance_base;

vec4 instance_row[6];

void instance_load(uint i) {
    int base = (u_instance_base + int(i)) * 6;
    for (int k = 0; k < 6; ++k) instance_row[k] = FETCH(u_instances, base + k);
}

vec3 instance_point(vec3 p) {
    vec4 q = vec4(p, 1.0);
    return vec3(dot(instance_row[0], q), dot(instance_row[1], q), dot(instance_row[2], q));
}

vec3 instance_vector(vec3 v) {
    return vec3(dot(instance_row[0].xyz, v), dot(instance_row[1].xyz, v), dot(instance_row[2].xyz, v));
}

vec3 instance_velocity(vec3 p, vec3 v) {
    vec4 q = vec4(p - v, 1.0);
    return instance_point(p) - vec3(dot(instance_row[3], q), dot(instance_row[4], q), dot(instance_row[5], q));
}

// And on into view space
vec3 view_point   (vec3 p)         { return vec3(u_world_to_view * vec4(instance_point(p), 1.0)); }
vec3 view_velocity(vec3 p, vec3 v) { return mat3(u_world_to_view) * instance_velocity(p, v); }

// QUADS. Everything but the splines is drawn as quads, by vertex pulling without a geometry shader. A primitive is one
// quad of 4 vertices, corner c = gl_VertexID & 3 (bit 0: right, bit 1: top), two triangles (0, 1, 2), (2, 1, 3) of a static
// index buffer. That holds BLOCK quads, and an instance of the draw is one block of one copy: u_block_count blocks per copy,
// copy-major in gl_InstanceID, all blocks in order or (u_block_list >= 0) those of the list there.

#define BLOCK 128u

uniform UBUFFER u_blocks; // R32UI

// The primitive of the vertex, NONE past the count, with its copy loaded
uint quad_primitive() {
    uint i = uint(gl_InstanceID) / u_block_count;
    uint b = uint(gl_InstanceID) - i * u_block_count;
    instance_load(i);
    if (u_block_list >= 0) b = FETCH(u_blocks, u_block_list + int(b)).x;
    uint p = b * BLOCK + (uint(gl_VertexID) >> 2u);
    return p < u_prim_count ? u_first + p : NONE;
}

// gl_Position of a point in clip space (u_view_to_clip). Without clip control GL maps the depth back from [-1, 1], which rounds
// it to 24 bits: no worse than a fixed point depth, but without what the reversed one gains.
vec4 clip_position(vec4 clip) {
#if !CLIP_CONTROL
    clip.z = 2.0 * clip.z - clip.w;
#endif
    return clip;
}

// All vertices of a primitive which is not drawn are here: no area, no fragments
void cull() {
    gl_Position = vec4(2.0, 2.0, 2.0, 1.0);
}

// The sides of the quad something is raycast within are tangent to its outline. They are moved out by a fraction of a pixel,
// so that neither rounding nor the snapping of the vertices to the subpixel grid of the rasterizer loses fragments whose
// centers are just inside of it.
#define MARGIN (u_pixel * (1.0 / 32.0))

// The depth of a quad that rays start from, of what has its nearest point at z: a little in front of that, as it would be touched there, and
// rounding would have the hit behind the start of the ray. Something flat to the view, a bond, would have holes along its axis. And not in
// front of the near plane
float quad_depth(float z) {
    return min(z + 1.0e-5 * abs(z), -u_near);
}

// A corner of such a quad. The quad is in front of what is raycast within it, so the depth the fragment shader writes only
// decreases (layout (depth_less)); it is kept behind the near plane, its depth does not change its image.
void emit_corner(vec3 view_pos) {
    vec4 clip = u_view_to_clip * vec4(view_pos, 1.0);
    clip.z = min(clip.z, clip.w * (1.0 - 1.0e-6));
    gl_Position = clip_position(clip);
}

// The image of a point in front of the eye, on the image plane z = -1 (orthographic: the view plane)
vec2 image(vec3 p) {
#if ORTHO
    return p.xy;
#else
    return p.xy / -p.z;
#endif
}

// And back, to the depth z
vec3 unproject(vec2 at, float z) {
#if ORTHO
    return vec3(at, z);
#else
    return vec3(at, -1.0) * -z;
#endif
}

// Support of the image of the sphere (c, r) along the unit direction n of the image plane z = -1: the lines n.x = s
// which are tangent to its outline, returned as (s_min, s_max). The plane through the eye and such a line has the
// normal (n, s), and it is tangent to the sphere where (n.c.xy + s c.z)^2 = r^2 (1 + s^2).
// Requires the sphere to be in front of the eye (c.z + r < 0).
vec2 sphere_support(vec3 c, float r, vec2 n) {
    float m = dot(n, c.xy);
#if ORTHO
    return vec2(m - r, m + r);
#else
    float k = c.z * c.z - r * r;
    float h = r * sqrt(max(k + m * m, 0.0));
    float s = -c.z * m;
    return vec2(s - h, s + h) / k;
#endif
}

// Support of the image of the part of the box [lo, hi] (view space) behind the near plane, along the unit direction n
// of the image plane z = -1, as (s_min, s_max). n.xy over the box is within the center +- the extent, and divided by
// the depth in [-hi.z, -lo.z] past near it is extremal at either end.
vec2 box_support(vec3 lo, vec3 hi, vec2 n) {
    float m  = dot(n, 0.5 * (lo.xy + hi.xy));
    float e  = dot(abs(n), 0.5 * (hi.xy - lo.xy));
    float d0 = max(-hi.z, u_near);
    float d1 = max(-lo.z, u_near);
    return vec2(min((m - e) / d0, (m - e) / d1), max((m + e) / d0, (m + e) / d1));
}
