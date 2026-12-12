// bench_point_cloud.slang: md_point_cloud_bench's kernels (bench_point_cloud.c). A point cloud's points
// (md_point_cloud.h) deposited on the GPU onto a grid, cloud in cell, in 32-bit fixed point, then smoothed by a
// Gaussian along each axis: what the density window would do for every dataset it shows, in a grid shared by all.
//
// Fixed point, so that the sums are integers (the same however the points are ordered) and every backend has the
// atomics (32-bit integer adds). A voxel takes shares of the points whose lower corner is one of the 8 cells about it,
// so it never holds more than 8 x the most points of one cell x the heaviest point: the scale is chosen from that
// count, which a pass before the deposit takes, so that no voxel can overflow.
//
//   pc_count     the points of each cell (by its lower corner), into sum
//   pc_max       the most of them, into meta[0]
//   pc_scale     the scale, from meta[0] and wmax, into meta[1] (as float bits)
//   pc_deposit   each point's weight x scale, as an integer, split exactly over its 8 voxels
//   pc_convert   the sums back to weights, as floats, in place
//   pc_smooth    a Gaussian along one axis, src to dst

#include "../../src/shaders/md_gpu.slang"

// Mirrored in bench_point_cloud.c (pc_args_t). No 3-vectors (md_gpu.slang).
struct Args {
    float4  g0, g1, g2;     // a point's u (in the box's span, w 1) to grid coordinates, voxel centres at whole numbers
    uint4   dims;           // xyz voxels; w: 1 when periodic (wrapped, the cloud's own grid only)
    uint4   bits;           // of x, y, z and the group
    float4  pad;            // of the box's span each side, xyz
    uint*   codes;
    float*  weights;        // a weight per point, or none (0): 1
    float*  group_weights;  // per group, or none (0): 1
    uint*   sum;            // [dims] the cells' counts, then the fixed point sums
    float*  field;          // the same memory as sum, as floats (pc_convert)
    float*  src;            // pc_smooth's
    float*  dst;
    float*  kern;           // pc_smooth's weights, 2 radius + 1
    uint*   meta;           // [0] the most points of a cell, [1] the scale (float bits)
    uint    beg, end;       // the points codes[beg, end)
    uint    width;          // threads along x of the launch: thread (x, y) is point beg + y width + x
    float   wmax;           // the heaviest a point can be: its weight x its group's
    uint    axis;           // pc_smooth's: 0 x (the slowest index), 1 y, 2 z (the fastest)
    int     radius;
    float   norm;           // pc_convert's: what a weight's float is multiplied by
    uint    rows;           // pc_max's: rows of its launch, so that it strides over all its threads
};
MD_SHADER_ARGS(Args);

static const uint GROUP = 256u;

uint num_voxels(Args a) { return a.dims.x * a.dims.y * a.dims.z; }
uint voxel(Args a, int3 c) { return (uint(c.x) * a.dims.y + uint(c.y)) * a.dims.z + uint(c.z); }

// Point i's grid coordinates and weight; false when it weighs nothing
bool point(Args a, uint i, out float3 g, out float w) {
    uint code = a.codes[i];
    float3 u;
    uint shift = 0u;
    [ForceUnroll] for (int k = 0; k < 3; ++k) {
        uint b = a.bits[k];
        uint q = (code >> shift) & ((1u << b) - 1u);
        u[k] = -a.pad[k] + (float(q) + 0.5) / float(1u << b) * (1.0 + 2.0 * a.pad[k]);
        shift += b;
    }
    uint grp = a.bits.w != 0u ? code >> shift : 0u;
    w = 1.0;
    if (a.weights != nullptr) w *= a.weights[i];
    if (a.group_weights != nullptr) w *= a.group_weights[grp];
    float4 u1 = float4(u, 1.0);
    g = float3(dot(a.g0, u1), dot(a.g1, u1), dot(a.g2, u1));
    return w > 0.0;
}

// A corner on the grid: wrapped when periodic, else false off it
bool corner(Args a, inout int3 c) {
    int3 d = int3(a.dims.xyz);
    if (a.dims.w != 0u) {
        c = ((c % d) + d) % d;
        return true;
    }
    return all(c >= 0) && all(c < d);
}

[shader("compute")] [numthreads(256, 1, 1)]
void pc_count(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint i = a.beg + tid.y * a.width + tid.x;
    if (i >= a.end) return;
    float3 g;
    float  w;
    if (!point(a, i, g, w)) return;
    int3 c = int3(floor(g));
    int3 d = int3(a.dims.xyz);
    if (a.dims.w != 0u) {
        c = ((c % d) + d) % d;
    } else {
        // A cell wholly off the grid reaches no voxel; one a voxel off reaches the edge, counted with it
        if (any(c < -1) || any(c >= d)) return;
        c = clamp(c, int3(0), d - 1);
    }
    InterlockedAdd(a.sum[voxel(a, c)], 1u);
}

groupshared uint gs_max[256];

[shader("compute")] [numthreads(256, 1, 1)]
void pc_max(uint3 tid : SV_DispatchThreadID, uint3 lid : SV_GroupThreadID) {
    Args a = MD_ARGS;
    // Each thread the voxels a launch's width apart
    uint n = num_voxels(a), m = 0u;
    for (uint v = tid.y * a.width + tid.x; v < n; v += a.width * a.rows) m = max(m, a.sum[v]);
    gs_max[lid.x] = m;
    GroupMemoryBarrierWithGroupSync();
    for (uint s = GROUP / 2u; s > 0u; s >>= 1u) {
        if (lid.x < s) gs_max[lid.x] = max(gs_max[lid.x], gs_max[lid.x + s]);
        GroupMemoryBarrierWithGroupSync();
    }
    if (lid.x == 0u) InterlockedMax(a.meta[0], gs_max[0]);
}

[shader("compute")] [numthreads(1, 1, 1)]
void pc_scale(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    // The most a voxel can take, a little more for the rounding of floats
    float bound = 8.0 * float(max(a.meta[0], 1u)) * max(a.wmax, 1e-30) * 1.0001;
    float scale = max(floor(4294967295.0 / bound), 1.0);
    a.meta[1] = asuint(scale);
}

void add(Args a, int3 c, uint share) {
    if (share != 0u && corner(a, c)) InterlockedAdd(a.sum[voxel(a, c)], share);
}

[shader("compute")] [numthreads(256, 1, 1)]
void pc_deposit(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint i = a.beg + tid.y * a.width + tid.x;
    if (i >= a.end) return;
    float3 g;
    float  w;
    if (!point(a, i, g, w)) return;
    float scale = asfloat(a.meta[1]);
    float3 fl = floor(g);
    float3 f  = g - fl;
    int3   c  = int3(fl);
    // The weight as an integer, split exactly: along x, then each part along y, then along z
    uint q = uint(w * scale + 0.5);
    uint qx1 = min(uint(f.x * float(q) + 0.5), q), qx0 = q - qx1;
    [ForceUnroll] for (int dx = 0; dx < 2; ++dx) {
        uint qx = dx != 0 ? qx1 : qx0;
        uint qy1 = min(uint(f.y * float(qx) + 0.5), qx), qy0 = qx - qy1;
        [ForceUnroll] for (int dy = 0; dy < 2; ++dy) {
            uint qy = dy != 0 ? qy1 : qy0;
            uint qz1 = min(uint(f.z * float(qy) + 0.5), qy), qz0 = qy - qz1;
            add(a, c + int3(dx, dy, 0), qz0);
            add(a, c + int3(dx, dy, 1), qz1);
        }
    }
}

[shader("compute")] [numthreads(256, 1, 1)]
void pc_convert(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint v = tid.y * a.width + tid.x;
    if (v >= num_voxels(a)) return;
    float inv = a.norm / asfloat(a.meta[1]);
    a.field[v] = float(a.sum[v]) * inv;
}

// A thread a voxel: x of the launch the fastest index (z), so that neighbouring threads read neighbouring memory along
// every axis
[shader("compute")] [numthreads(64, 4, 1)]
void pc_smooth(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    if (tid.x >= a.dims.z || tid.y >= a.dims.y || tid.z >= a.dims.x) return;
    int3   p = int3(tid.z, tid.y, tid.x);
    int    n = int(a.dims[a.axis]);
    int    x = p[a.axis];
    uint   stride = a.axis == 0u ? a.dims.y * a.dims.z : a.axis == 1u ? a.dims.z : 1u;
    int3   p0 = p;
    p0[a.axis] = 0;
    uint   base = voxel(a, p0);
    bool   periodic = a.dims.w != 0u;
    float  acc = 0.0;
    for (int t = -a.radius; t <= a.radius; ++t) {
        int y = x + t;
        if (periodic) y = ((y % n) + n) % n;
        else if (y < 0 || y >= n) continue;
        acc += a.kern[t + a.radius] * a.src[base + uint(y) * stride];
    }
    a.dst[voxel(a, p)] = acc;
}
