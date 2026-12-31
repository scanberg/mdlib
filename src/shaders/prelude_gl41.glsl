#version 410 core

// In front of every shader of md_gl on OpenGL 4.1 (md_gl_program_create). On WebGL2 it is prelude_webgl2.glsl, with the same
// names, and the shaders are the same: both of them compile what follows. So the shaders keep to what GLSL 4.10 and GLSL ES 3.00
// have in common, but for the stages which WebGL2 does not have:
//   - No interface blocks between the stages, which ES 3.00 does not have: plain varyings, vf_* from the vertex to the fragment
//     shader. Those of integers are flat on both sides, also where they are only captured.
//   - No initial values of uniforms: the host sets them all.
//   - No number becomes another type by itself: 1.0, not 1, for a float, float(i) for an int, 1u for a uint.
//   - No array of a struct is written by a variable index, which Direct3D does not take, and WebGL is Direct3D on Windows.
//   - No #version and no #extension: they are here.
//   - What is invariant is so on both sides here, and ES 3.00 only has it for what goes out: INVARIANT_IN for what comes in.
//   - A buffer is a BUFFER, a UBUFFER or an IBUFFER (of integers) and read with FETCH, as WebGL2 has no buffer textures.

#extension GL_ARB_conservative_depth : enable
#extension GL_ARB_shading_language_packing : enable
#extension GL_ARB_gpu_shader5 : enable

#define BUFFER      samplerBuffer
#define UBUFFER     usamplerBuffer
#define IBUFFER     isamplerBuffer
#define FETCH(b, i) texelFetch(b, i)

#define INVARIANT_IN invariant
