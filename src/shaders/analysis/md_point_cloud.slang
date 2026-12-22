// md_point_cloud.slang: md_point_cloud_gpu's kernels (md_point_cloud_gpu.c). A point cloud's points
// (md_point_cloud.h) deposited onto a field, cloud in cell, in 32-bit fixed point, smoothed by a Gaussian along each
// axis, and stored in a channel of the field's texture.
//
// Fixed point, so that the sums are integers (the same however the points are ordered) and every backend has the
// atomics (32-bit integer adds). A voxel takes shares of the points whose lower corner is one of the 8 cells about it,
// so it never holds more than 8 x the most points of one cell x the heaviest point: the scale is chosen from that
// count, which a pass before the deposit takes, so that no voxel can overflow.
//
// The field's grid is indexed slow to fast d0, d1, d2: its texture's z, y and x.
//
//   pc_count       the points of each cell (by its lower corner), into sum
//   pc_max         the most of them, into meta[0]
//   pc_scale       the scale, from meta[0] and wmax, into meta[1] (as float bits)
//   pc_deposit     each point's weight x scale, as an integer, split exactly over its 8 voxels
//   pc_convert     the sums back to weights x norm, as floats, in place
//   pc_smooth      a Gaussian along one axis, src to dst, a thread a voxel (any radius)
//   pc_smooth_z    the same along d2, a stretch of a line at a time in groupshared memory (radius up to SMOOTH_RMAX)
//   pc_smooth_xy   the same along d0 or d1, a stretch along it of 32 neighbouring d2 lines at a time
//   pc_accumulate  dst += src
//   pc_store       src (or 0 without one) into a channel of the channels, the texture written from them

#include "../md_gpu.slang"

// Mirrored in md_point_cloud_gpu.c (pc_args_t). No 3-vectors (md_gpu.slang).
struct Args {
    float4  g0, g1, g2;     // a point's u (in its box's span, w 1) to the grid's coordinates, voxel centres whole
    uint4   dims;           // d0, d1, d2
    uint4   bits;           // of x, y, z and the group
    float4  pad;            // of the box's span each side, xyz
    uint*   codes;
    float*  weights;        // a weight per point, or none (0): 1
    float*  group_weights;  // per group: 0 for those not of this pass
    uint*   sum;            // [dims] the cells' counts, then the fixed point sums
    float*  field;          // the same memory as sum, as floats (pc_convert)
    float*  src;
    float*  dst;
    float*  kern;           // the smoothing's weights, 2 radius + 1
    uint*   meta;           // [0] the most points of a cell, [1] the scale (float bits)
    float4* chan;           // [dims] the channels, RGBA a voxel: what the texture is written from
    DescriptorHandle<RWTexture3D<float4>> tex;
    uint    beg, end;       // the points codes[beg, end)
    uint    width;          // threads along x of a launch: thread (x, y) is item y width + x
    uint    rows;           // ... and its rows
    float   wmax;           // the heaviest a point can be: its weight x its group's
    uint    axis;           // the smoothing's: 0 (the slowest index), 1, 2 (the fastest)
    int     radius;
    float   norm;           // pc_convert's: what a weight's float is multiplied by
    uint    channel;        // pc_store's
    uint    _pad0, _pad1, _pad2;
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
    w = a.group_weights[grp];
    if (a.weights != nullptr) w *= a.weights[i];
    float4 u1 = float4(u, 1.0);
    g = float3(dot(a.g0, u1), dot(a.g1, u1), dot(a.g2, u1));
    return w > 0.0;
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
    // A cell wholly off the grid reaches no voxel; one a voxel off reaches the edge, counted with it
    if (any(c < -1) || any(c >= d)) return;
    c = clamp(c, int3(0), d - 1);
    InterlockedAdd(a.sum[voxel(a, c)], 1u);
}

groupshared uint gs_max[256];

[shader("compute")] [numthreads(256, 1, 1)]
void pc_max(uint3 tid : SV_DispatchThreadID, uint3 lid : SV_GroupThreadID) {
    Args a = MD_ARGS;
    // Each thread the voxels the launch's threads apart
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
    if (share != 0u && all(c >= 0) && all(c < int3(a.dims.xyz))) InterlockedAdd(a.sum[voxel(a, c)], share);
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
    // The weight as an integer, split exactly: along d0, then each part along d1, then along d2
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

// ## Smoothing

// The input at index y of a line along the axis, 0 off the grid
float line_at(Args a, uint base, uint stride, int n, int y) {
    return (y < 0 || y >= n) ? 0.0 : a.src[base + uint(y) * stride];
}

// A thread a voxel: x of the launch the fastest index, so that neighbouring threads read neighbouring memory along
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
    float  acc = 0.0;
    for (int t = -a.radius; t <= a.radius; ++t) acc += a.kern[t + a.radius] * line_at(a, base, stride, n, x + t);
    a.dst[voxel(a, p)] = acc;
}

static const int SMOOTH_RMAX = 32;
static const int ZSEG = 256;
groupshared float gs_z[ZSEG + 2 * SMOOTH_RMAX];

// A group: 256 outputs of a line along d2, (group x) the stretch, (group y, z) the line's d1 and d0
[shader("compute")] [numthreads(256, 1, 1)]
void pc_smooth_z(uint3 gid : SV_GroupID, uint3 lid : SV_GroupThreadID) {
    Args a = MD_ARGS;
    int  n = int(a.dims.z), r = a.radius;
    int  z0 = int(gid.x) * ZSEG;
    uint base = (gid.z * a.dims.y + gid.y) * a.dims.z;
    for (int j = int(lid.x); j < ZSEG + 2 * r; j += ZSEG) gs_z[j] = line_at(a, base, 1u, n, z0 - r + j);
    GroupMemoryBarrierWithGroupSync();
    int z = z0 + int(lid.x);
    if (z >= n) return;
    float acc = 0.0;
    for (int t = -r; t <= r; ++t) acc += a.kern[t + r] * gs_z[int(lid.x) + r + t];
    a.dst[base + uint(z)] = acc;
}

static const int XYW = 32;      // neighbouring d2 lines: a lane each, so that every load is of neighbouring memory
static const int XYSEG = 64;    // outputs along the axis
groupshared float gs_xy[(XYSEG + 2 * SMOOTH_RMAX) * XYW];

// A group: 64 outputs along the axis (d0 for axis 0, d1 for 1) of 32 neighbouring d2 lines; (group x) the d2 block,
// (group y) the stretch, (group z) the other of d0 and d1
[shader("compute")] [numthreads(32, 8, 1)]
void pc_smooth_xy(uint3 gid : SV_GroupID, uint3 lid : SV_GroupThreadID) {
    Args a = MD_ARGS;
    int  r = a.radius;
    int  n = int(a.axis == 0u ? a.dims.x : a.dims.y);
    uint stride = a.axis == 0u ? a.dims.y * a.dims.z : a.dims.z;
    int  z = int(gid.x) * XYW + int(lid.x);
    int  p0 = int(gid.y) * XYSEG;
    uint other = a.axis == 0u ? gid.z * a.dims.z : gid.z * a.dims.y * a.dims.z;
    bool lane_on = z < int(a.dims.z);
    uint base = other + uint(min(z, int(a.dims.z) - 1));
    for (int j = int(lid.y); j < XYSEG + 2 * r; j += 8) {
        gs_xy[j * XYW + int(lid.x)] = lane_on ? line_at(a, base, stride, n, p0 - r + j) : 0.0;
    }
    GroupMemoryBarrierWithGroupSync();
    if (!lane_on) return;
    for (int i = int(lid.y); i < XYSEG; i += 8) {
        int p = p0 + i;
        if (p >= n) break;
        float acc = 0.0;
        for (int t = -r; t <= r; ++t) acc += a.kern[t + r] * gs_xy[(i + r + t) * XYW + int(lid.x)];
        a.dst[base + uint(p) * stride] = acc;
    }
}

// ## Into the field

[shader("compute")] [numthreads(256, 1, 1)]
void pc_accumulate(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint v = tid.y * a.width + tid.x;
    if (v >= num_voxels(a)) return;
    a.dst[v] += a.src[v];
}

[shader("compute")] [numthreads(256, 1, 1)]
void pc_store(uint3 tid : SV_DispatchThreadID) {
    Args a = MD_ARGS;
    uint v = tid.y * a.width + tid.x;
    if (v >= num_voxels(a)) return;
    // Index (d0, d1, d2) is texel (d2, d1, d0)
    uint3 t = uint3(v % a.dims.z, (v / a.dims.z) % a.dims.y, v / (a.dims.z * a.dims.y));
    // The channel into its buffer, the voxel's texel written whole from it (the texture never read: it may be
    // RGBA16F, which a read of a storage texture without its format need not support)
    float4 c = a.chan[v];
    c[a.channel] = a.src != nullptr ? a.src[v] : 0.0;
    a.chan[v] = c;
    a.tex[t] = c;
}
