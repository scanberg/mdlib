// md_gpu.slang
//
// Prelude for kernels and vertex/fragment shaders used through md_gpu.h.
//
// There is deliberately almost nothing here. Textures and samplers are passed
// as Slang `DescriptorHandle<T>` values living directly in the argument
// struct, so there is no binding table to declare, nothing to keep in sync
// with the host, and no combinatorial list of (dimension x sampled type x
// access) arrays. Slang emits whatever descriptor arrays a given shader needs
// and md_gpu provides a single heap for them to index.
//
// Usage:
//
//     #include "md_gpu.slang"
//
//     struct Args {
//         uint4  dim;                  // xyz used, w spare (see below)
//         DescriptorHandle<RWTexture3D<float>> vol;
//         DescriptorHandle<Texture3D<float4>>  src;
//         DescriptorHandle<SamplerState>       samp;
//         float* dst;
//     };
//     MD_SHADER_ARGS(Args);
//
//     [shader("compute")]
//     [numthreads(4, 4, 4)]
//     void main(uint3 tid : SV_DispatchThreadID) {
//         Args   a   = MD_ARGS;
//         uint3  dim = a.dim.xyz;
//         if (any(tid >= dim)) return;
//         a.vol[tid] = a.src.SampleLevel(a.samp, float3(tid) / float3(dim), 0).x;
//     }
//
// A handle is type-checked: a DescriptorHandle<RWTexture3D<float>> cannot be
// used where a Texture2D is expected, so the mismatched-index class of bug
// that an untyped `uint` handle allows is a compile error here.
//
// Build requirement: shaders must be compiled with
//
//     -bindless-space-index MD_GPU_BINDLESS_SPACE   (currently 0)
//
// which is what cmake/CompileGpuShaders.cmake passes. Combined with the
// getDescriptorFromHandle override below, Slang then places its sampler heap
// at (space, binding 0), sampled images at binding 2 and storage images at
// binding 3; md_gpu creates a matching descriptor set. See md_gpu_vulkan.c
// "Bindless heap" for the host side of that contract.

#ifndef MD_GPU_SLANG_INCLUDED
#define MD_GPU_SLANG_INCLUDED

// ---------------------------------------------------------------------------
// Argument block
// ---------------------------------------------------------------------------
//
// A kernel takes exactly one pointer to a caller-defined struct. md_gpu
// copies the struct into device memory and passes its address in an 8-byte
// push constant -- the only push constant used, and small enough to fit the
// 128-byte Vulkan minimum with room to spare.
//
// MIRRORING THE ARGUMENT STRUCT IN C
//
// The two backends do not lay vectors out identically. Slang emits SPIR-V with
// *scalar* layout -- a vector's alignment is its component's -- while MSL gives
// vec2 8/8 and vec4 16/16. The sizes agree; only the alignment differs. So one
// C struct is correct on both backends exactly when every vector member sits at
// an offset that satisfies the stricter (Metal) alignment:
//
//     vec2, texture/sampler handle    offset must be a multiple of 8
//     vec4, float4x4                  offset must be a multiple of 16
//
// Mirror those members with md_gpu.h's md_gpu_uint4 / md_gpu_float4x4 / ...
// which declare that alignment, and the C struct falls out correct with no
// per-backend #ifdef anywhere:
//
//     struct Args {                        // Slang
//         uint4  dim;                      // xyz used
//         float  scale;
//         uint   _pad;
//         DescriptorHandle<RWTexture3D<float>> vol;
//         float* dst;
//     };
//
//     typedef struct {                     // C
//         md_gpu_uint4 dim;
//         float        scale;
//         uint32_t     _pad;
//         md_gpu_storage_tex_t vol;
//         md_gpu_addr_t dst;
//     } my_args_t;
//
// Scalars and device pointers place themselves. Texture and sampler handles do
// not: Slang lowers DescriptorHandle<T> to two 32-bit words, which SPIR-V
// aligns to 4 and MSL to 8, so a handle after an odd number of 32-bit scalars
// lands 4 bytes apart on the two targets. Pad it to an 8-byte offset, exactly
// as for a vec2.
//
// NO THREE-COMPONENT VECTORS IN ARGUMENT STRUCTS. uint3 is 12 bytes in SPIR-V
// and 16 in MSL, and padding cannot close that: MSL's slack sits *inside* the
// vector and SPIR-V's sits after it, so every following member shifts by 4 on
// one target only -- putting the vector on a 16-byte boundary fixes where it
// starts and nothing else:
//
//     struct { uint*a; uint*b; uint3 v; uint pad; uint next; }
//         SPIR-V: v@16  pad@28  next@32
//         MSL:    v@16  pad@32  next@36
//
// Use uint4 and ignore .w, or three scalars. Everywhere else -- locals,
// groupshared, arithmetic -- 3-vectors are fine and cost nothing.
//
// This is enforced, not trusted: tools/check_gpu_arg_layout.py works out each
// compiled kernel's layouts on both targets and rejects any argument struct
// containing a 3-vector, or whose two layouts disagree at any member. If it passes, one C
// mirror written with the md_gpu_* types is correct on every backend.

// ---------------------------------------------------------------------------
// Bindless binding assignment
// ---------------------------------------------------------------------------
//
// Slang's default SPIR-V lowering for DescriptorHandle<T> is
// BindlessDescriptorOptions.VkMutable: every resource type is aliased onto a
// single binding, which is only legal with VK_EXT_mutable_descriptor_type.
// That extension is unavailable on NVIDIA hardware before Turing, and Khronos
// explicitly advises against mutable descriptors when the alternative is a
// handful of concrete types rather than emulating a DirectX 12 heap -- static
// types let implementations keep their fast paths.
//
// So take the other preset. `None` gives one binding per descriptor type:
//
//     0  SAMPLER            3  STORAGE_IMAGE          6  UNIFORM_BUFFER
//     1  COMBINED_SAMPLER   4  UNIFORM_TEXEL_BUFFER   7  STORAGE_BUFFER
//     2  SAMPLED_IMAGE      5  STORAGE_TEXEL_BUFFER   8  other
//
// Nothing else changes: handles stay typed, the argument structs are
// untouched, and Metal is unaffected (this option is SPIR-V only, and the
// override lowers to an identity function there).
export T getDescriptorFromHandle<T>(DescriptorHandle<T> handle) where T : IOpaqueDescriptor
{
    return defaultGetDescriptorFromHandle(handle, BindlessDescriptorOptions.None);
}

// Declares the push constant holding the pointer to the argument struct.
// Place once at file scope, after defining the struct. Every entry point in
// the file -- kernel, vertex or fragment -- reads the same root, which is how
// a draw's vertex and fragment stages share one argument struct.
#ifndef MD_GPU_WGSL
#define MD_SHADER_ARGS(T)                                    \
    struct MdGpuRoot { T* args; };                           \
    [[vk::push_constant]] ConstantBuffer<MdGpuRoot> md_root

// The argument struct, by value. Load it once into a local.
#define MD_ARGS (*md_root.args)

// The argument struct, by pointer, when you want to write through it.
#define MD_ARGS_PTR (md_root.args)

// Record i of an array of argument structs, for launches and draws given an
// address (md_gpu_launch_at, md_gpu_draw_*_at) that points at a table: one
// record per indirect draw, chosen by SV_StartInstanceLocation.
#define MD_ARGS_AT(i) (md_root.args[i])
#else
#define MD_SHADER_ARGS(T) ConstantBuffer<T> md_root
#define MD_ARGS md_root
#endif

// The previous name, kept until callers have moved.
#define MD_KERNEL_ARGS(T) MD_SHADER_ARGS(T)

// ---------------------------------------------------------------------------
// WebGPU
// ---------------------------------------------------------------------------
//
// A web page can run a kernel too, where it is compiled with -target wgsl and
// MD_GPU_WGSL defined, and written with the words below. Everywhere else they
// are the plain thing they stand for, and the compiled kernel is the same as
// without them. There is no backend of md_gpu for it: the page binds what is
// declared here itself, and the arguments are a uniform buffer.
//
//   MdPtr<T>          T*, in the argument struct and wherever such a pointer
//                     goes. WGSL has no addresses: there it is an offset in
//                     bytes into one buffer that has everything, md_heap.
//   MD_IS_SET(p)      p != nullptr
//   MD_ADDRESS        uint64_t, an address that is kept as a number in memory.
//                     WGSL has no such number, and its offset fits a uint.
//   MD_PTR(T, a)      (T*)a, of such an address.
//   MdAtomicPtr       uint*, of numbers that are counted on by atomics. WGSL
//                     cannot bind a buffer both for these and for others, so
//                     it is an offset in words into a second one. p[i] reads
//                     and writes, MD_AT(p, i) is what the atomics take.
//   MD_ATOMIC_UINT    uint, groupshared and counted on. WGSL has a type for it,
//                     which is read and written by MD_LOAD(x), MD_STORE(x, v).
//   MD_ATOMIC_ADD(x, v), _OR, _MIN, _MAX; with _WAS: what it was goes to 'was'.
//   MD_SAME(x, tid)   x, a uint, where it decides whether a barrier is reached:
//                     WGSL has that only by what all threads of a group are known
//                     to agree on. There it is the first thread's, and a barrier
//                     itself, so every thread of the group has to get to it.
//                     MD_SAME_IF for a bool.
//
// Not every browser has subgroups, so there each thread is one of its own. A
// kernel keeps what it has per subgroup in arrays that are large enough then,
// and a group is of at most 256 threads.
#ifndef MD_GPU_WGSL

typealias MdPtr<T> = T*;
typealias MdAtomicPtr = uint*;
#define MD_IS_SET(p)                       ((p) != nullptr)
#define MD_ADDRESS                         uint64_t
#define MD_PTR(T, a)                       (T*)(a)
#define MD_AT(p, i)                        (p)[i]
#define MD_ATOMIC_UINT                     uint
#define MD_LOAD(x)                         (x)
#define MD_STORE(x, v)                     (x) = (v)
#define MD_ATOMIC_ADD(x, v)                InterlockedAdd(x, v)
#define MD_ATOMIC_OR(x, v)                 InterlockedOr(x, v)
#define MD_ATOMIC_MIN(x, v)                InterlockedMin(x, v)
#define MD_ATOMIC_MAX(x, v)                InterlockedMax(x, v)
#define MD_ATOMIC_ADD_WAS(x, v, was)       InterlockedAdd(x, v, was)
#define MD_ATOMIC_OR_WAS(x, v, was)        InterlockedOr(x, v, was)
#define MD_ATOMIC_MIN_WAS(x, v, was)       InterlockedMin(x, v, was)
#define MD_ATOMIC_CAS_WAS(x, old, v, was)  InterlockedCompareExchange(x, old, v, was)
#define MD_SAME(x, tid)                    (x)
#define MD_SAME_IF(x, tid)                 (x)

#else

RWByteAddressBuffer              md_heap;
RWStructuredBuffer<Atomic<uint>> md_heap_atomic;

struct MdPtr<T> {
    uint at;
    __init(uint a) { at = a; }
    __subscript(uint i) -> T {
        get { return md_heap.Load<T>(at + i * uint(sizeof(T))); }
        [nonmutating] set { md_heap.Store<T>(at + i * uint(sizeof(T)), newValue); }
    }
};
MdPtr<T> operator+<T>(MdPtr<T> p, uint i) { return MdPtr<T>(p.at + i * uint(sizeof(T))); }

struct MdAtomicPtr {
    uint at;
    __subscript(uint i) -> uint {
        get { return md_heap_atomic[at + i].load(); }
        [nonmutating] set { md_heap_atomic[at + i].store(newValue); }
    }
};

#define MD_IS_SET(p)                       ((p).at != 0u)
#define MD_ADDRESS                         uint
#define MD_PTR(T, a)                       MdPtr<T>(a)
#define MD_AT(p, i)                        md_heap_atomic[(p).at + uint(i)]
#define MD_ATOMIC_UINT                     Atomic<uint>
#define MD_LOAD(x)                         (x).load()
#define MD_STORE(x, v)                     (x).store(v)
#define MD_ATOMIC_ADD(x, v)                (x).add(v)
#define MD_ATOMIC_OR(x, v)                 (x).or(v)
#define MD_ATOMIC_MIN(x, v)                (x).min(v)
#define MD_ATOMIC_MAX(x, v)                (x).max(v)
#define MD_ATOMIC_ADD_WAS(x, v, was)       was = (x).add(v)
#define MD_ATOMIC_OR_WAS(x, v, was)        was = (x).or(v)
#define MD_ATOMIC_MIN_WAS(x, v, was)       was = (x).min(v)
#define MD_ATOMIC_CAS_WAS(x, old, v, was)  was = (x).compareExchange(old, v)
#define MD_SAME(x, tid)                    md_same(x, tid)
#define MD_SAME_IF(x, tid)                 (md_same((x) ? 1u : 0u, tid) != 0u)

groupshared uint md_same_of;
uint md_load_same(__ref groupshared uint x) { __intrinsic_asm "workgroupUniformLoad(&($0))"; }
uint md_same(uint x, uint tid) {
    if (tid == 0u) md_same_of = x;
    return md_load_same(md_same_of);
}

#define WaveGetLaneCount()   1u
#define WaveIsFirstLane()    true
#define WaveReadLaneFirst(x) (x)
#define WaveActiveSum(x)     (x)
#define WaveActiveMin(x)     (x)
#define WaveActiveMax(x)     (x)
#define WavePrefixSum(x)     0u

#endif

// ---------------------------------------------------------------------------
// Draw-relative vertex and instance ids
// ---------------------------------------------------------------------------
//
// Direct draws (md_gpu_draw / md_gpu_draw_indexed) have no base vertex or base
// instance, so SV_VertexID and SV_InstanceID are already draw-relative on
// every backend. Indirect commands carry bases, and there the targets differ:
// Slang's SPIR-V subtracts them, but on Metal SV_VertexID is [[vertex_id]], which
// includes the base. SV_InstanceID is draw-relative on Metal as well as of Slang
// 2026.24.2 (2026.8.1 left the base in), so nothing is subtracted from it here.
// Shaders drawn indirectly pass the bases in and get the draw-relative id
// everywhere:
//
//     VOut vs_main(uint vid : SV_VertexID, uint iid : SV_InstanceID,
//                  uint base_vertex : SV_StartVertexLocation,
//                  uint base_instance : SV_StartInstanceLocation) {
//         uint v    = md_draw_vertex(vid, base_vertex);
//         uint i    = md_draw_instance(iid, base_instance);
//         Draw draw = MD_ARGS.draws[base_instance];      // one record per command
//         ...
//
// SV_StartInstanceLocation itself is portable, which makes it the way to give
// each indirect command its own record: a culling kernel writes command i with
// first_instance = i.
uint md_draw_vertex(uint vid, uint base_vertex) {
    __target_switch {
    case metal: return vid - base_vertex;
    default:    return vid;
    }
}

uint md_draw_instance(uint iid, uint base_instance) {
    return iid;
}

#endif // MD_GPU_SLANG_INCLUDED
