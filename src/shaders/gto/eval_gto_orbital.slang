// eval_gto_orbital.slang
//
// One orbital on a 3D grid, psi(r) = sum_mu C[mu] phi_mu(r), or its magnitude, one workgroup per 8x8x8 block of voxels
// (32x16x1 for a grid of one layer); with NORMALS the direction of its gradient too (md_gto_gpu_orbital_launch).
//
//   * The shells are the orbital's own, made by the host for each launch (gto_orbital_table in md_gto.c): those which
//     reach the cutoff anywhere, each with a ball outside of which max|C| |phi| is below it, their coefficients with the
//     normalizations in them. Nothing of the screening is worked out per block that is the same in all of them.
//   * They are in the order of a curve through space, in chunks of CHUNK_SHELLS with a box around each chunk's balls: a
//     block passes over the chunks whose boxes it is outside of, which in a large system is nearly all of them.
//   * Of a chunk it does not pass over, a thread tests a shell, and the ones which reach the block are bits of a mask in
//     groupshared memory, taken in order: the sum is the same whatever the subgroups are.
//   * The angular part of a shell is contracted with its coefficients before it meets the voxels (gto_shell_poly.slang):
//     psi += P(d) R(d^2).
//
// VPT: voxels per thread, sharing every load. Every load of a shell is uniform across the group.

#include "../md_gpu.slang"
#include "gto_common.slang"
#include "gto_shell_poly.slang"

#ifndef VPT
#define VPT 4
#endif
#ifndef BLOCK_X
#define BLOCK_X 8
#define BLOCK_Y 8
#define BLOCK_Z 8
#endif
#define BLOCK_SHAPE uint3(BLOCK_X, BLOCK_Y, BLOCK_Z)
#if BLOCK_Z > 1
#define WG_X BLOCK_X
#define WG_Y BLOCK_Y
#define WG_Z (BLOCK_Z / VPT)
#define VPT_STEP uint3(0u, 0u, uint(WG_Z))
#else
#define WG_X BLOCK_X
#define WG_Y (BLOCK_Y / VPT)
#define WG_Z 1
#define VPT_STEP uint3(0u, uint(WG_Y), 0u)
#endif

#define CHUNK_SHELLS 128        // GTO_ORBITAL_CHUNK in md_gto.c; at most the threads of a group
#define MASK_WORDS (CHUNK_SHELLS / 32)

// Mirrored in C by gto_orbital_args_t in md_gto.c
struct RootArgs {
    float4x4 index_to_world;
    float4   step;              // xyz: a voxel's edges, bohr
    uint4    grid_dim;
    uint4    first_block;       // xyz: added to the group's, a launch being a range of the grid's layers of blocks
    uint     num_shells;
    uint     magnitude;         // |psi|
    uint     _pad0;
    uint     _pad1;

    float4*  shell_ball;        // in the grid's axes from its origin: the centre, and w the radius squared
    float4*  shell_centre;      // xyz, in the world's
    uint4*   shell_info;        // (first primitive, primitives, l, first coefficient)
    float4*  chunk_box;         // 2 per chunk, in the grid's axes: the least and the greatest corner
    float2*  shell_prim;        // the basis's: (coeff, alpha * log2(e))
    float*   coeffs;            // with the normalizations of the Cartesian components
    DescriptorHandle<RWTexture3D<float>> out_tex;
    DescriptorHandle<RWTexture3D<uint>>  out_normals;   // NORMALS only
};

struct MdGpuRoot { RootArgs* args_ptr; };
[[vk::push_constant]]
ConstantBuffer<MdGpuRoot> md_root;

#define args (*md_root.args_ptr)

#define LN2 0.69314718056f

struct ShellCoeffs : IGtoShellCoeffs {
    float* C;
    __init(float* first) { C = first; }
    float at(uint c) { return C[c]; }
};

groupshared uint chunk_mask[MASK_WORDS];

[shader("compute")]
[numthreads(WG_X, WG_Y, WG_Z)]
void main(uint3 gid : SV_GroupID, uint3 gtid : SV_GroupThreadID, uint tid : SV_GroupIndex) {
    const uint3  block  = gid + args.first_block.xyz;
    const float3 box_lo = float3( block              * BLOCK_SHAPE) * args.step.xyz;
    const float3 box_hi = float3((block + uint3(1u)) * BLOCK_SHAPE) * args.step.xyz;

    uint3  vox[VPT];
    float3 coord[VPT];
    float  psi[VPT];
#ifdef NORMALS
    float3 grad[VPT];
#endif
    [ForceUnroll] for (int v = 0; v < VPT; ++v) {
        vox[v]   = block * BLOCK_SHAPE + gtid + uint(v) * VPT_STEP;
        coord[v] = mul(args.index_to_world, float4(float3(vox[v]), 1.0f)).xyz;
        psi[v]   = 0.0f;
#ifdef NORMALS
        grad[v]  = float3(0.0f);
#endif
    }

    for (uint base = 0u; base < args.num_shells; base += CHUNK_SHELLS) {
        // Uniform across the group: every thread passes over the same chunks
        const uint ch = base / CHUNK_SHELLS;
        if (any(args.chunk_box[2u * ch].xyz > box_hi) || any(args.chunk_box[2u * ch + 1u].xyz < box_lo)) continue;

        if (tid < MASK_WORDS) chunk_mask[tid] = 0u;
        GroupMemoryBarrierWithGroupSync();
        if (tid < CHUNK_SHELLS && base + tid < args.num_shells) {
            // Clamped, so that no lane forms an address out of range even where the loads of inactive lanes are made
            const float4 ball = args.shell_ball[min(base + tid, args.num_shells - 1u)];
            if (gto_aabb_dist2(ball.xyz, box_lo, box_hi) < ball.w) InterlockedOr(chunk_mask[tid >> 5u], 1u << (tid & 31u));
        }
        GroupMemoryBarrierWithGroupSync();

        for (uint word = 0u; word < MASK_WORDS; ++word) {
            for (uint left = WaveReadLaneFirst(chunk_mask[word]); left != 0u; left &= left - 1u) {
                const uint   sh   = min(base + 32u * word + firstbitlow(left), args.num_shells - 1u);
                const uint4  info = args.shell_info[sh];
                const float3 ctr  = args.shell_centre[sh].xyz;

                float3 d[VPT];
                float  r2[VPT];
                float  R[VPT];
#ifdef NORMALS
                float  Rp[VPT];     // sum_p c_p alpha_p log2(e) exp(-alpha_p r^2): dR/dr^2 = -Rp ln 2
#endif
                [ForceUnroll] for (int v = 0; v < VPT; ++v) {
                    d[v]  = coord[v] - ctr;
                    r2[v] = dot(d[v], d[v]);
                    R[v]  = 0.0f;
#ifdef NORMALS
                    Rp[v] = 0.0f;
#endif
                }
                for (uint p = 0u; p < info.y; ++p) {
                    const float2 cp = args.shell_prim[info.x + p];
                    [ForceUnroll] for (int v = 0; v < VPT; ++v) {
                        const float e = cp.x * exp2(-cp.y * r2[v]);
                        R[v] += e;
#ifdef NORMALS
                        Rp[v] += cp.y * e;
#endif
                    }
                }

                float  P[VPT];
                float3 G[VPT];
                gto_shell_poly<ShellCoeffs, VPT>(info.z, ShellCoeffs(args.coeffs + info.w), d, P, G);
                [ForceUnroll] for (int v = 0; v < VPT; ++v) {
                    psi[v] += P[v] * R[v];
#ifdef NORMALS
                    grad[v] += R[v] * G[v] - (2.0f * LN2 * P[v] * Rp[v]) * d[v];
#endif
                }
            }
        }
        GroupMemoryBarrierWithGroupSync();   // chunk_mask is written again for the next chunk
    }

    [ForceUnroll] for (int v = 0; v < VPT; ++v) {
        if (all(vox[v] < args.grid_dim.xyz)) {
            const bool flip = args.magnitude != 0u && psi[v] < 0.0f;
            args.out_tex[vox[v]] = flip ? -psi[v] : psi[v];
#ifdef NORMALS
            args.out_normals[vox[v]] = gto_pack_normal(flip ? -grad[v] : grad[v]);
#endif
        }
    }
}
