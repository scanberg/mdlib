// gto_gradient_pack.slang
//
// md_gto_gpu_gradient_pack: the direction of a gradient (RGBA32F, xyz) packed into 32 bits (gto_pack_normal).

#include "../md_gpu.slang"
#include "gto_common.slang"

struct RootArgs {
    uint4 grid_dim;
    DescriptorHandle<RWTexture3D<float4>> src;
    DescriptorHandle<RWTexture3D<uint>>   dst;
};

struct MdGpuRoot { RootArgs* args_ptr; };
[[vk::push_constant]]
ConstantBuffer<MdGpuRoot> md_root;

#define args (*md_root.args_ptr)

[shader("compute")]
[numthreads(8, 8, 4)]
void main(uint3 id : SV_DispatchThreadID) {
    if (!all(id < args.grid_dim.xyz)) return;
    args.dst[id] = gto_pack_normal(args.src[id].xyz);
}
