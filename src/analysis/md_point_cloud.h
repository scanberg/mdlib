#pragma once

// A point cloud: the points a density adds over the frames of a run (VIAL's sdf() and density()), quantized in a box,
// so that a volume is made from them when one is wanted: over chosen frames, on any grid, each group of points spread
// as a Gaussian of its own width and weight. VIAL publishes one as <path>/points/... (md_vial.h); md_point_cloud_t is
// a view of that data, and nothing here reads anything else.
//
// A point is a uint32: a code per axis over the box, x lowest, then its group in the top bits. The layout follows the
// number of groups: 11:11:10 for one (the 10 along the shortest axis), 10:10:10:2 for up to 4, 9:9:9:5 for up to 32,
// 8:8:8:8 for up to 256 (decided 12 December). The box is the volume's grid's span, u in [0, 1) along each axis, a
// position origin + sum_a u_a axes[a], widened by pad each side: a point within half a voxel outside the grid still
// reaches its edge voxels. A code q of b bits stands for u = -pad + (q + 0.5) / 2^b (1 + 2 pad). Over a unit cell u is
// fractional, pad 0, and wraps.
//
// Points are kept frame by frame, frame-major. The order of a frame's points does not matter: they are added as
// integers.

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define MD_POINT_CLOUD_MAX_GROUPS   256
#define MD_POINT_CLOUD_ONE          16777216.0      // 2^24: a point's whole weight in the sums

typedef struct md_point_cloud_box_t {
    double      origin[3];      // Å, the grid's corner
    double      axes[3][3];     // Å, the grid's span along each index; over a cell, frame 0's cell vectors
    double      pad[3];         // of the span, each side; 0 when periodic
    uint32_t    bits[4];        // x, y, z, group
    bool        periodic;       // over a unit cell: fractional, wrapping, the cell each frame's (md_point_cloud_t.cells)
} md_point_cloud_box_t;

typedef struct md_point_cloud_t {
    md_point_cloud_box_t box;
    uint32_t        dims[3];        // the grid the cloud was made for, and its smoothing: what a volume of it is by default
    double          sigma;          // Å, every group's; NaN when none was given: each group's own, group_sigmas
    int64_t         num_frames;     // of the run
    const uint64_t* offsets;        // [num_frames + 1]: frame f's points are codes[offsets[f], offsets[f + 1])
    const uint32_t* codes;
    const float*    weights;        // each point's weight, or NULL: every point weighs 1, times its group's weight
    const uint32_t* added;          // [num_frames]: what each frame added, an sdf's structures fitted at it, else 1; 0: none
    const double*   bulk;           // [num_frames]: the target's weight over the frame's cell volume, per Å³; NaN without a cell
    const double*   cells;          // [num_frames][3][3]: each frame's cell, row q its q-th vector, Å; periodic only, else NULL
    uint32_t        num_groups;
    const double*   group_weights;  // [num_groups]
    const double*   group_sigmas;   // [num_groups], Å: each group's smoothing when sigma is NaN; NULL: none (0)
} md_point_cloud_t;

// A view of a cloud as published, in attributes under prefix ("script/s": <prefix>/points/codes and the rest, as
// VIAL publishes them, md_vial.h). Its arrays point into the attributes: good until the table changes. False when they
// are not there, or do not agree.
struct md_attributes_t;
bool md_point_cloud_from_attributes(md_point_cloud_t* out, const struct md_attributes_t* attributes, const char* prefix);

// The layout for num_groups groups (1 to 256) of a box of lengths len, as bits of x, y, z and the group
void md_point_cloud_layout(uint32_t bits[4], uint32_t num_groups, const double len[3]);

// Whether u (in the box's span) is taken: within its pad, or anywhere when periodic (wrapped by encode)
static inline bool md_point_cloud_within(const md_point_cloud_box_t* box, const double u[3]) {
    if (box->periodic) return true;
    for (int a = 0; a < 3; ++a) if (!(u[a] >= -box->pad[a] && u[a] < 1.0 + box->pad[a])) return false;
    return true;
}

static inline uint32_t md_point_cloud_encode(const md_point_cloud_box_t* box, const double u[3], uint32_t group) {
    uint32_t code = 0, shift = 0;
    for (int a = 0; a < 3; ++a) {
        const uint32_t b = box->bits[a], top = (1u << b) - 1u;
        double t = (u[a] + box->pad[a]) / (1.0 + 2.0 * box->pad[a]);
        if (box->periodic) t -= floor(t);
        const double q = floor(t * (double)(1u << b));
        const uint32_t qi = q <= 0.0 ? 0u : q >= (double)top ? top : (uint32_t)q;
        code |= qi << shift;
        shift += b;
    }
    if (box->bits[3]) code |= group << shift;
    return code;
}

static inline void md_point_cloud_decode(const md_point_cloud_box_t* box, uint32_t code, double u[3], uint32_t* group) {
    uint32_t shift = 0;
    for (int a = 0; a < 3; ++a) {
        const uint32_t b = box->bits[a];
        const uint32_t q = (code >> shift) & ((1u << b) - 1u);
        u[a] = -box->pad[a] + ((double)q + 0.5) / (double)(1u << b) * (1.0 + 2.0 * box->pad[a]);
        shift += b;
    }
    if (group) *group = box->bits[3] ? code >> shift : 0;
}

// What a volume of a cloud is made with. Zeroed, it is the cloud's own over every frame.
typedef struct md_point_cloud_volume_desc_t {
    const uint8_t*  frames;         // [num_frames]: frame f where frames[f] is nonzero; NULL: every frame
    uint32_t        dims[3];        // 0: the cloud's
    bool            sigma_given;    // else the cloud's sigma
    double          sigma;          // Å, 0 for none
    const double*   group_weights;  // [num_groups]: in place of the cloud's; a group of weight 0 adds nothing
    const double*   group_sigmas;   // [num_groups], Å: each group's own smoothing, in place of sigma
} md_point_cloud_volume_desc_t;

// The grid a volume is on, and what it was normalized by
typedef struct md_point_cloud_grid_t {
    uint32_t    dims[3];
    double      origin[3];          // Å, the corner of voxel [0][0][0]
    double      basis[3][3];        // Å, one step along each index; over a cell, the mean of the chosen frames' cells
    uint64_t    added;              // what the chosen frames added
    double      bulk;               // the mean of their bulk densities, NaN when none has a cell
} md_point_cloud_grid_t;

// A volume of the cloud: float[dims[0]][dims[1]][dims[2]], k fastest, a density per Å³ over what the chosen frames
// added. Each point is shared over the eight voxels about it by distance (cloud in cell), in 2^-24 parts of its weight
// summed as integers, so the volume is the same bits however it is made; over a cell, a frame's points weigh the first
// cell's volume over its own, so the shares are of one voxel. Then smoothed along each axis by a Gaussian of sigma,
// normalized over its whole width: zero past the ends, around them when periodic. A group of a sigma of its own is
// deposited and smoothed apart and added. Returns the number of voxels; writes them, and grid when given, only when cap
// holds them; 0 when the cloud or desc will not do. Any thread.
size_t md_point_cloud_volume(float* out, size_t cap, md_point_cloud_grid_t* grid, const md_point_cloud_t* pc, const md_point_cloud_volume_desc_t* desc);

// The grid a volume of pc made with desc is on, without making it: what md_point_cloud_volume gives in grid. False
// when the cloud or desc will not do.
bool md_point_cloud_grid(md_point_cloud_grid_t* out, const md_point_cloud_t* pc, const md_point_cloud_volume_desc_t* desc);

// The points codes[n] added to sum (dims voxels over the box's span) in 2^-24 parts, each weighing
// (float)(weight * group_weight * scale): weight weights[i], or 1 without weights. Points of a group of weight 0, or
// outside group_mask (NULL: every group), add nothing. Corners off the grid are dropped, or wrapped when periodic.
void md_point_cloud_deposit(int64_t* sum, const uint32_t dims[3], const md_point_cloud_box_t* box, const uint32_t* codes,
                            const float* weights, size_t n, const double* group_weights, const uint8_t* group_mask, double scale);

// v convolved along each axis a with a Gaussian of sigma[a] voxels, normalized over its whole width, in place: zero past
// the ends, or around them when periodic. An axis of sigma below 1/3 voxel is left as it is.
void md_volume_smooth(float* v, const uint32_t dims[3], const double sigma[3], bool periodic);

// The Gaussian, in voxels of step Å, that a grid the points were deposited onto is smoothed by for points smoothed by
// sigma Å: the deposit spreads each point over a voxel itself (cloud in cell: a variance of step^2 / 6 an axis), so
// that much less; 0 when that is all of it
double md_point_cloud_sigma_voxels(double sigma, double step);

#ifdef __cplusplus
}
#endif
