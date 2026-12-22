// SPLINES, pass 1 of 3, captured by transform feedback, a vertex per control point. The control points from the points they
// follow: where they are, and a direction (to - from), which is their fallback orientation (spline_orient.vert: the carbonyl
// of a residue), or with FLAG_FIXED_FACE the direction the flat faces of the profile face and with FLAG_FIXED_SIDE its long
// axis.
// The profile of a cartoon is its secondary structure (coil, helix, sheet) in xyz. That of a tube has the half length of its
// flat sides in y and its radius in w, as fractions of TUBE_RADIUS_MAX.

// Must match md_gl.c, spline_subdivide.vert and spline.vert
#define TUBE_RADIUS_MAX 8.0

uniform samplerBuffer  u_xyz;
uniform samplerBuffer  u_velocity;
uniform usamplerBuffer u_source;            // RGBA32UI: the point, from, to, flags (md_gl_spline_point_t)
uniform samplerBuffer  u_profile;           // RGBA8
uniform bool           u_has_velocity;

// 3 x uvec4, as every pass after reads them
out vec3  out_position;
out uint  out_point;
out vec3  out_velocity;
out float out_radius;
out uint  out_profile_and_flags;
out uvec3 out_support_and_tangent;

vec3 safe_normalize(vec3 v) {
    float d2 = dot(v, v);
    return d2 > 0.0 ? v * inversesqrt(d2) : vec3(0.0, 0.0, 1.0);
}

#ifndef GL_ARB_shading_language_packing
uint packSnorm2x16(in vec2 v) {
    ivec2 iv = ivec2(round(clamp(v, -1.0f, 1.0f) * 32767.0f));
    return uint(iv.y << 16) | uint(iv.x & 0xFFFF);
}
#endif

void main() {
    uvec4 cp      = texelFetch(u_source, gl_VertexID);
    vec4  profile = texelFetch(u_profile, gl_VertexID);
    vec3  support = safe_normalize(texelFetch(u_xyz, int(cp.z)).xyz - texelFetch(u_xyz, int(cp.y)).xyz);

    out_position = texelFetch(u_xyz, int(cp.x)).xyz;
    out_point    = cp.x;
    out_velocity = u_has_velocity ? texelFetch(u_velocity, int(cp.x)).xyz : vec3(0.0);
    out_radius   = profile.w * TUBE_RADIUS_MAX;
    out_profile_and_flags   = ((cp.w & 0xFFu) << 24u) | (packUnorm4x8(vec4(profile.xyz, 0.0)) & 0x00FFFFFFu);
    out_support_and_tangent = uvec3(packSnorm2x16(support.xy), packSnorm2x16(vec2(support.z, 0.0)), 0u);
}
