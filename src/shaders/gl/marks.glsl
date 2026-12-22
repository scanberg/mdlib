// The targets of md_gl_marks_t (md_gl_gbuffer.h)
layout(location = 0) out vec4 out_mask;
layout(location = 1) out vec4 out_group;

uniform sampler2D u_scene_depth;    // on MD_GL_MARKS_DEPTH_UNIT

// Of the frame block in md_gl, else set by md_gl_output_set_uniforms
#ifndef FRAME_BLOCK
uniform mat4 u_view_to_clip;
uniform mat4 u_clip_to_view;
#endif

// In view is within a tolerance of the depth of the scene. That has the jitter and can be of another size, the marks neither: it is
// up to about a pixel of the scene off, which on a surface at an angle to the view is a step in depth. The tolerance is that of
// about two pixels.
bool mark_in_view(vec3 view_coord, vec3 view_normal) {
    vec4  clip  = u_view_to_clip * vec4(view_coord, 1.0);
    vec2  uv    = clip.xy / clip.w * 0.5 + 0.5;
    ivec2 size  = textureSize(u_scene_depth, 0);
    ivec2 texel = clamp(ivec2(uv * vec2(size)), ivec2(0), size - 1);
    float depth = texelFetch(u_scene_depth, texel, 0).r;
    vec4  scene = u_clip_to_view * vec4(uv * 2.0 - 1.0, depth * 2.0 - 1.0, 1.0);
    float scene_z = -scene.z / scene.w;
    float z = -view_coord.z;

    // The size of a pixel of the scene where the fragment is, and the slope of its surface to the view
    bool  ortho  = u_view_to_clip[3][3] != 0.0;
    float pixel  = 2.0 * (ortho ? 1.0 : z) / (u_view_to_clip[1][1] * float(size.y));
    float facing = abs(dot(view_normal, ortho ? vec3(0.0, 0.0, 1.0) : normalize(view_coord)));
    float slope = sqrt(max(1.0 - facing * facing, 0.0)) / max(facing, 0.125);
    return z <= scene_z + 2.0 * pixel * slope + 2e-3 * z;
}

void write_marks(vec3 view_coord, vec3 view_normal, bool selected, bool highlighted, uint group) {
    bool in_view = mark_in_view(view_coord, view_normal);
    vec2 mark = vec2(in_view ? 1.0 : 0.0, 1.0);
    // Of the groups the one in view wins, as they are blended by the largest
    float code = float(1u + (group & 7u) + (in_view ? 8u : 0u)) / 255.0;

    out_mask  = vec4(selected ? mark : vec2(0.0), highlighted ? mark : vec2(0.0));
    out_group = vec4(highlighted ? code : 0.0, 0.0, 0.0, 0.0);
}
