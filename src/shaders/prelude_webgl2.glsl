#version 300 es

// In front of every shader of md_gl on WebGL2, in place of prelude_gl41.glsl, which has the rules the shaders keep to. What
// GLSL ES 3.00 does not have of what they use is written out here. The version has to be the first line of all.

precision highp float;
precision highp int;
precision highp sampler2D;
precision highp usampler2D;
precision highp isampler2D;
precision highp sampler3D;

// A buffer is a texture of 2048 elements a row
#define BUFFER      sampler2D
#define UBUFFER     usampler2D
#define IBUFFER     isampler2D
#define FETCH(b, i) texelFetch(b, buffer_at(i), 0)

#define INVARIANT_IN

// What has to come out the same in two places is worked out the same way there, from the same numbers in the same order
#define precise

ivec2 buffer_at(int i) {
    return ivec2(i & 2047, i >> 11);
}

vec4 unpackUnorm4x8(uint p) {
    return vec4(p & 255u, (p >> 8u) & 255u, (p >> 16u) & 255u, p >> 24u) / 255.0;
}

uint packUnorm4x8(vec4 v) {
    uvec4 u = uvec4(round(clamp(v, 0.0, 1.0) * 255.0));
    return u.x | (u.y << 8u) | (u.z << 16u) | (u.w << 24u);
}

uint bitfieldReverse(uint v) {
    v = ((v >> 1u) & 0x55555555u) | ((v & 0x55555555u) << 1u);
    v = ((v >> 2u) & 0x33333333u) | ((v & 0x33333333u) << 2u);
    v = ((v >> 4u) & 0x0F0F0F0Fu) | ((v & 0x0F0F0F0Fu) << 4u);
    v = ((v >> 8u) & 0x00FF00FFu) | ((v & 0x00FF00FFu) << 8u);
    return (v >> 16u) | (v << 16u);
}

int bitCount(uint v) {
    v -= (v >> 1u) & 0x55555555u;
    v  = (v & 0x33333333u) + ((v >> 2u) & 0x33333333u);
    return int((((v + (v >> 4u)) & 0x0F0F0F0Fu) * 0x01010101u) >> 24u);
}

// Of what is not negative
int findMSB(int v) {
    int bit = -1;
    for (; v > 0; v >>= 1) ++bit;
    return bit;
}

// The red of the four texels a linear filter would mix, in the order of the one of GLSL 4.00, clamped to the edge. Under a name
// of its own, as some compilers know the other one from later versions
#define textureGather gather_red
vec4 gather_red(sampler2D s, vec2 uv) {
    ivec2 last = textureSize(s, 0) - 1;
    ivec2 p    = ivec2(floor(uv * vec2(last + 1) - 0.5));
    return vec4(texelFetch(s, clamp(p + ivec2(0, 1), ivec2(0), last), 0).r,
                texelFetch(s, clamp(p + ivec2(1, 1), ivec2(0), last), 0).r,
                texelFetch(s, clamp(p + ivec2(1, 0), ivec2(0), last), 0).r,
                texelFetch(s, clamp(p,               ivec2(0), last), 0).r);
}
