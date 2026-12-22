// The targets of md_gl_gbuffer_t (md_gl_gbuffer.h)
layout(location = 0) out vec4 out_color;
layout(location = 1) out vec2 out_normal;
layout(location = 2) out vec2 out_velocity;
layout(location = 3) out uint out_pick;

// Of the frame block in md_gl, else set by md_gl_gbuffer_set_uniforms
#ifndef FRAME_BLOCK
uniform mat4 u_view_to_clip;
uniform mat4 u_curr_view_to_prev_clip;
uniform vec4 u_jitter_uv;           // Of this frame (xy) and of the previous one (zw), as a fraction of the view
#endif

void write_gbuffer(vec3 view_coord, vec3 view_vel, vec3 view_normal, vec4 color, uint pick) {
    vec4 clip      = u_view_to_clip * vec4(view_coord, 1.0);
    vec4 prev_clip = u_curr_view_to_prev_clip * vec4(view_coord - view_vel, 1.0);

    out_color    = color;
    out_normal   = view_normal.xy / sqrt(view_normal.z * 8.0 + 8.0) + 0.5;
    out_velocity = (clip.xy / clip.w - prev_clip.xy / prev_clip.w) * 0.5 + (u_jitter_uv.xy - u_jitter_uv.zw);
    out_pick     = pick;
}
