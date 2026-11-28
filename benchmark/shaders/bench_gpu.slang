// bench_gpu.slang: md_gpu_bench's kernels (bench_gpu.c). Each asks one question of the hardware: what reading a full
// screen's constants, depths or images in one way costs against another.

#include "../../src/shaders/md_gpu.slang"

struct Mat { float4 c0, c1, c2, c3; };
float4 mul4(Mat m, float4 v) { return m.c0 * v.x + m.c1 * v.y + m.c2 * v.z + m.c3 * v.w; }

// ---------------------------------------------------------------------------
// Constants: a matrix read through a pointer (as md_render's ViewData), from the argument struct (as md_compose's
// Args), or from push constants (the constant bank); depths from a buffer (as md_compose's linear depth levels) or a
// texture. heavy_*: AO-like, STEPS dependent depth reads a pixel and a transform each; light_*: one read and two
// transforms a pixel (a motion's, a display's).
// ---------------------------------------------------------------------------

struct Args {
    float4  m0, m1, m2, m3;     // the matrix, in the arguments
    float4* mats;               // the matrix through a pointer: mats[0..3] (as ViewData*), and a second at [4..7]
    float*  depth;              // W x H
    float*  out;
    DescriptorHandle<Texture2D<float>> tex;
    uint    width;
    uint    height;
    uint    steps;
    uint    _pad;
};

struct PtrRoot  { Args* args; };
struct PushRoot { Args* args; uint2 _pad; float4 m0, m1, m2, m3, n0, n1, n2, n3; };   // two matrices from offset 16 (bench_gpu.c pushes them)

[[vk::push_constant]] ConstantBuffer<PushRoot> push_root;

Mat mat_ptr(Args a, uint k)  { return Mat(a.mats[4u * k + 0u], a.mats[4u * k + 1u], a.mats[4u * k + 2u], a.mats[4u * k + 3u]); }
Mat mat_args(Args a)         { return Mat(a.m0, a.m1, a.m2, a.m3); }
Mat mat_push()               { return Mat(push_root.m0, push_root.m1, push_root.m2, push_root.m3); }
Mat mat_push2()              { return Mat(push_root.n0, push_root.n1, push_root.n2, push_root.n3); }

float depth_buf(Args a, int2 p) { return a.depth[uint(p.y) * a.width + uint(p.x)]; }
float depth_tex(Args a, int2 p) { return a.tex.Load(int3(p, 0)); }

float heavy(Args a, Mat m, uint2 tid, bool tex) {
    float2 p   = float2(tid) + 0.5;
    float2 d   = normalize(float2(1.0, 0.618) + float2(tid & 7u) * 0.1);
    float2 dim = float2(a.width, a.height);
    float  acc = 0.0, s = 1.0;
    for (uint i = 0u; i < a.steps; ++i, s *= 1.25) {
        float2 q  = p + d * s;
        if (any(q >= dim)) q = p - d * s;
        int2   qi = clamp(int2(q), int2(0), int2(dim) - 1);
        float  z  = tex ? depth_tex(a, qi) : depth_buf(a, qi);
        float4 c  = mul4(m, float4(q, z, 1.0));
        acc += c.z / c.w;
    }
    return acc;
}

float light(Args a, Mat m0, Mat m1, uint2 tid) {
    float  z = depth_buf(a, int2(tid));
    float4 p = float4(float2(tid) + 0.5, z, 1.0);
    float4 c = mul4(m0, p), q = mul4(m1, p);
    return c.x / c.w - q.x / q.w + c.y / c.w - q.y / q.w;
}

#define HEAVY(name, MAT, TEX)                                                         \
    [shader("compute")] [numthreads(8, 8, 1)]                                         \
    void name(uint3 tid : SV_DispatchThreadID) {                                       \
        Args a = *push_root.args;                                                      \
        if (tid.x >= a.width || tid.y >= a.height) return;                             \
        a.out[tid.y * a.width + tid.x] = heavy(a, MAT, tid.xy, TEX);                   \
    }

HEAVY(heavy_ptr_buf,  mat_ptr(a, 0u), false)
HEAVY(heavy_args_buf, mat_args(a),    false)
HEAVY(heavy_push_buf, mat_push(),     false)
HEAVY(heavy_ptr_tex,  mat_ptr(a, 0u), true)
HEAVY(heavy_push_tex, mat_push(),     true)

#define LIGHT(name, M0, M1)                                                           \
    [shader("compute")] [numthreads(8, 8, 1)]                                         \
    void name(uint3 tid : SV_DispatchThreadID) {                                       \
        Args a = *push_root.args;                                                      \
        if (tid.x >= a.width || tid.y >= a.height) return;                             \
        a.out[tid.y * a.width + tid.x] = light(a, M0, M1, tid.xy);                     \
    }

LIGHT(light_ptr,  mat_ptr(a, 0u), mat_ptr(a, 1u))
LIGHT(light_args, mat_args(a),    mat_ptr(a, 1u))
LIGHT(light_push, mat_push(),     mat_push2())
LIGHT(light_none, Mat(float4(1, 0, 0, 0), float4(0, 1, 0, 0), float4(0, 0, 1, 0), float4(0, 0, 0, 1)),
                  Mat(float4(2, 0, 0, 0), float4(0, 2, 0, 0), float4(0, 0, 1, 0), float4(0, 0, 0, 1)))

// ---------------------------------------------------------------------------
// Images: a full screen stored from compute (as md_post's present and display, md_render's resolve), and loaded
// ---------------------------------------------------------------------------

struct ImgArgs {
    DescriptorHandle<RWTexture2D<float4>> dst;
    DescriptorHandle<Texture2D<float4>>   src;
    float*  out;
    uint    width;
    uint    height;
    uint    _p0;
    uint    _p1;
};
MD_SHADER_ARGS(ImgArgs);

[shader("compute")] [numthreads(8, 8, 1)]
void img_store(uint3 tid : SV_DispatchThreadID) {
    ImgArgs a = MD_ARGS;
    if (tid.x >= a.width || tid.y >= a.height) return;
    a.dst[tid.xy] = float4(float2(tid.xy & 255u) / 255.0, 0.5, 1.0);
}

[shader("compute")] [numthreads(8, 8, 1)]
void img_load(uint3 tid : SV_DispatchThreadID) {
    ImgArgs a = MD_ARGS;
    if (tid.x >= a.width || tid.y >= a.height) return;
    float4 c = a.src.Load(int3(int2(tid.xy), 0));
    if (c.x == 12345.0) a.out[0] = c.y;
}

[shader("compute")] [numthreads(8, 8, 1)]
void img_copy(uint3 tid : SV_DispatchThreadID) {
    ImgArgs a = MD_ARGS;
    if (tid.x >= a.width || tid.y >= a.height) return;
    a.dst[tid.xy] = a.src.Load(int3(int2(tid.xy), 0)) * 0.5;
}
