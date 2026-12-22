// RAYCAST: the program raycasts within quads, which lie in front of what is hit (common_vert.glsl): the depth only
// increases, so the depth test can run before the shader.
#if RAYCAST
#ifdef GL_ARB_conservative_depth
layout (depth_greater) out float gl_FragDepth;
#endif

void write_depth(vec3 view_coord) {
    vec4 clip = u_view_to_clip * vec4(view_coord, 1.0);
    gl_FragDepth = (clip.z / clip.w) * 0.5 + 0.5;
}
#endif

// The direction of the ray through a point of the quad, which it starts from
vec3 ray_direction(vec3 view_pos) {
#if ORTHO
    return vec3(0.0, 0.0, -1.0);
#else
    return normalize(view_pos);
#endif
}

// The color at t in [0, 1] between two points of the colors a and b
vec4 color_between(vec4 a, vec4 b, float t) {
    if (u_color_mode == COLOR_NEAREST) return t < 0.5 ? a : b;
    if (u_color_mode == COLOR_UNIFORM) return unpackUnorm4x8(u_color_uniform);
    float k = mix(1.0, 32.0, u_color_sharpness * u_color_sharpness);
    float wa = pow(1.0 - t, k);
    float wb = pow(t, k);
    return mix(a, b, wb / (wa + wb));
}

// Ray against the capsule of the segment [pa, pb] and radius r. rd is unit length. Returns t of the hit where the ray enters
// it, or -1 for none. From Inigo Quilez (https://iquilezles.org/articles/intersectors).
float capsule_intersect(vec3 ro, vec3 rd, vec3 pa, vec3 pb, float r) {
    vec3  ba   = pb - pa;
    vec3  oa   = ro - pa;
    float baba = dot(ba, ba);
    float bard = dot(ba, rd);
    float baoa = dot(ba, oa);
    float rdoa = dot(rd, oa);
    float oaoa = dot(oa, oa);
    float a = baba - bard * bard;
    float b = baba * rdoa - baoa * bard;
    float c = baba * oaoa - baoa * baoa - r * r * baba;
    float h = b * b - a * c;
    if (h >= 0.0) {
        float t = (-b - sqrt(h)) / a;
        float y = baoa + t * bard;
        // The body
        if (y > 0.0 && y < baba) return t;
        // The caps
        vec3 oc = (y <= 0.0) ? oa : ro - pb;
        b = dot(rd, oc);
        c = dot(oc, oc) - r * r;
        h = b * b - c;
        if (h > 0.0) return -b - sqrt(h);
    }
    return -1.0;
}

// Ray against the sphere (c, r), t < 0 for a miss
float sphere_intersect(vec3 ro, vec3 rd, vec3 c, float r) {
    vec3  oc = ro - c;
    float b  = dot(oc, rd);
    float h  = b * b - (dot(oc, oc) - r * r);
    return h < 0.0 ? -1.0 : -b - sqrt(h);
}

// What a fragment is written as, after the outputs (gbuffer.glsl or marks.glsl, in front of this). view_coord and view_normal:
// the surface in view space, view_vel: its displacement since the previous frame in view space of this one, pick: what it is of
// (pick_points, pick_prims of the batch), flags: of the point it shows
#if MARKS
void write_fragment(vec3 view_coord, vec3 view_vel, vec3 view_normal, vec4 color, uint pick, uint flags) {
    write_marks(view_coord, view_normal, (flags & FLAG_SELECTED) != 0u, (flags & FLAG_HIGHLIGHTED) != 0u, (flags >> FLAG_GROUP_SHIFT) & 7u);
}
#else
void write_fragment(vec3 view_coord, vec3 view_vel, vec3 view_normal, vec4 color, uint pick, uint flags) {
    if ((flags & FLAG_DIMMED) != 0u) {
        color.rgb = mix(vec3(dot(color.rgb, vec3(0.2126, 0.7152, 0.0722))), color.rgb, u_saturation);
    }
    write_gbuffer(view_coord, view_vel, view_normal, color, pick);
}
#endif
