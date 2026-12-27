// eval_gto_density_grad_core.slang
//
// The density and its gradient on the GEMM core (gto_gemm_core.slang), of one product:
//
//   X = Phi_b (GP voxels x n) * D_b (n x n, whole),   rho_p = sum_m phi_m X[p][m],   grad rho_p = 2 sum_m grad phi_m X[p][m]
//
// n^2 multiply-adds a voxel for n AOs at its block: twice the density's alone, whose quadratic form needs half of D
// only. (The gradient by half of D is a bilinear form, the products of both its sides: ELF's four rows, 2 n^2.) Phi with
// the AOs' gradients from phi_grad_main: row c of AO k at voxel p at Phi[(4 k + c) 512 + p]. D_b gathered whole
// (d_mode 2).
//
// out_grad: the gradient in xyz and the density in w, by the operation. out_tex: the density too, where given (out_value).
// For a list of blocks, out_points instead (e1.w the block's place in the list): the same four, set.
//
// Compile-time configuration (the eval_gto_density_grad_core_*.slang wrappers): GP voxels per group, GM columns per tile.

#include "gto_gemm_args.slang"

#ifndef GP
#define GP 128
#endif
#ifndef GM
#define GM 64
#endif

#include "gto_gemm_core.slang"

#define GC_TX 16
#define GC_TY 16
#define RP (GP / GC_TY)
#define RM (GM / GC_TX)
GC_MEM(GcMem, GP, GM)

float dg_phi(uint phi_off, uint k, uint c, uint p) {
    return args.phi[phi_off + (k * 4u + c) * BLOCK_VOXELS + p];
}

// A: the AOs' values at the group's voxels; B: D_b
struct DensityGradOperands : IGemmOperands {
    uint phi_off, db_off, n, p0;
    float a(uint row, uint k) { return dg_phi(phi_off, k, 0u, p0 + row); }
    float b(uint k, uint m)   { return args.D_blocks[db_off + k * n + m]; }
};

// Per row (voxel): the sums over the thread's columns of phi X and of each component of grad phi X
struct DensityGradEpilogue : IGemmEpilogue {
    float acc[RP][4];
    uint  phi_off, p0;
    [mutating] void take<let R : int, let M : int>(uint m0, uint n, uint tx, uint ty, float X[R][M]) {
        [ForceUnroll] for (int j = 0; j < M; ++j) {
            const uint m = m0 + tx * M + uint(j);
            if (m < n) {
                [ForceUnroll] for (int c = 0; c < 4; ++c) {
                    [ForceUnroll] for (int i = 0; i < R; ++i) acc[i][c] += dg_phi(phi_off, m, uint(c), p0 + ty * R + uint(i)) * X[i][j];
                }
            }
        }
    }
};

[shader("compute")]
[numthreads(16, 16, 1)]
void main(uint3 gid : SV_GroupID, uint3 gtid : SV_GroupThreadID, uint tid : SV_GroupIndex) {
    const uint groups_per_block = BLOCK_VOXELS / GP;
    const uint b  = gid.x / groups_per_block;
    const uint pt = gid.x % groups_per_block;
    if (b >= args.num_blocks) return;   // uniform per group

    uint4 e0 = args.block_table[2u * b + 0u];
    uint4 e1 = args.block_table[2u * b + 1u];
    const uint n = e0.w;                // 0: an empty block, its voxels written as of a density of 0

    DensityGradOperands ops;
    ops.phi_off = e1.x;
    ops.db_off  = e1.z;
    ops.n       = n;
    ops.p0      = pt * GP;
    DensityGradEpilogue epi;
    epi.phi_off = e1.x;
    epi.p0      = pt * GP;
    [ForceUnroll] for (int i = 0; i < RP; ++i) [ForceUnroll] for (int c = 0; c < 4; ++c) epi.acc[i][c] = 0.0f;

    gemm_core<GP, GM, GC_TX, GC_TY, GcMem, DensityGradOperands, DensityGradEpilogue>(ops, epi, n, n, false, tid, gtid.x, gtid.y);

    float4 s;
    [ForceUnroll] for (int c = 0; c < 4; ++c) {
        float v[RP], sum;
        [ForceUnroll] for (int i = 0; i < RP; ++i) v[i] = epi.acc[i][c];
        gemm_row_sums<GP, GC_TX, RP, GcMem>(v, tid, gtid.x, gtid.y, sum);
        s[c] = sum;
    }
    if (tid < GP) {
        const uint3 vox = e0.xyz * BLOCK_SHAPE + block_voxel(pt * GP + tid);
        const float  rho = s.x;
        const float3 g   = 2.0f * s.yzw;
        if (args.out_points != nullptr) {
            args.out_points[e1.w * BLOCK_VOXELS + pt * GP + tid] = float4(g, rho);
        } else if (all(vox < args.grid_dim.xyz)) {
            const float4 prev = gto_op_reads_prev(args.operation) ? args.out_grad[vox] : float4(0.0f);
            const float  val  = gto_apply_op(rho, prev.w, args.operation);
            args.out_grad[vox] = float4(gto_apply_op_grad(rho, g, prev.w, prev.xyz, args.operation), val);
            if (args.out_value != 0u) args.out_tex[vox] = val;
        }
    }
}
