#pragma optionNV(unroll all)

#define EXTENT 3

uniform sampler2D u_tex_vel;		// That of each tile, and its depth (velocity_tile_max.frag)

in vec2 tc;
out vec4 out_max_neighbor_vel;

void main() {
	ivec2 base = ivec2(gl_FragCoord.xy);
	ivec2 last = textureSize(u_tex_vel, 0) - 1;
	float center_depth = texelFetch(u_tex_vel, base, 0).z;

	vec2 mv = vec2(0.0);
	float mv2 = 0.0;

	for (int i = -EXTENT; i <= EXTENT; i++) {
		for (int j = -EXTENT; j <= EXTENT; j++) {
			vec3 v = texelFetch(u_tex_vel, clamp(base + ivec2(i, j), ivec2(0), last), 0).xyz;
			float v2 = dot(v.xy, v.xy);
			if (v.z <= center_depth && v2 > mv2) {
				mv = v.xy;
				mv2 = v2;
			}
		}
	}

	out_max_neighbor_vel = vec4(mv, 0.0, 0.0);
}
