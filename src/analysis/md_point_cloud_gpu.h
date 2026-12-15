#pragma once

// Point clouds (md_point_cloud.h) deposited on the GPU into a field: a grid of cubic voxels, axis aligned in a space
// several clouds share, with up to four channels, a cloud each. Each group of a cloud's points is smoothed by its own
// Gaussian (groups of the same sigma together), and the field is a 3D texture (RGBA32F), its x, y and z the space's,
// for drawing (md_compose).
//
// The deposit is cloud in cell in 32-bit fixed point, with the integer atomics every backend has: the sums are the
// same in whatever order the points come. Its scale is chosen from a count of the points of each cell taken first, so
// that no voxel can overflow. The density is what md_point_cloud_volume gives on a grid alike: per Å³, over what the
// frames added (an sdf's structures). A cloud over a cell (periodic) is placed in frame 0's cell, as its box is, and
// not scaled by each frame's cell volume.

#include <stdbool.h>
#include <stdint.h>

#include <core/md_gpu.h>
#include <core/md_vec_math.h>
#include <md_point_cloud.h>

#ifdef __cplusplus
extern "C" {
#endif

// A cloud's points on the GPU: its codes (and weights) uploaded once, what else a deposit reads kept here
typedef struct md_point_cloud_gpu_t md_point_cloud_gpu_t;

// Uploads pc's points, recorded on stream. NULL when they do not fit (logged).
md_point_cloud_gpu_t* md_point_cloud_gpu_create(md_gpu_stream_t stream, const md_point_cloud_t* pc);
void md_point_cloud_gpu_destroy(md_point_cloud_gpu_t* points);

// The field's grid: voxel (i, j, k) is centred at origin + (i, j, k) voxel + voxel / 2
typedef struct md_point_cloud_field_desc_t {
    uint32_t    dims[3];        // voxels along x, y, z
    md_float3_t origin;         // Å: the corner of voxel (0, 0, 0)
    float       voxel;          // Å
    // The texture's (md_point_cloud_field_texture): MD_GPU_FORMAT_RGBA32_FLOAT (INVALID: that) or RGBA16_FLOAT, half
    // the bytes a texel to sample. The channels are kept in 32-bit floats either way (md_point_cloud_field_read).
    md_gpu_format_t format;
} md_point_cloud_field_desc_t;

typedef struct md_point_cloud_field_t md_point_cloud_field_t;

// Every channel 0. NULL when it cannot be made (logged).
md_point_cloud_field_t* md_point_cloud_field_create(md_gpu_stream_t stream, const md_point_cloud_field_desc_t* desc);
void md_point_cloud_field_destroy(md_point_cloud_field_t* field);

// What a deposit puts into a channel
typedef struct md_point_cloud_deposit_desc_t {
    const md_point_cloud_gpu_t* points;
    uint32_t                channel;        // 0 to 3
    // The frames [frame_beg, frame_end); frame_end <= frame_beg: every frame from frame_beg
    int64_t                 frame_beg, frame_end;
    // The cloud's frame (where its box is) to the field's space; NULL: the same
    const md_float4x4_t*    transform;
    // [num_groups]: in place of the cloud's; a group of weight 0 adds nothing
    const double*           group_weights;
    // [num_groups], Å: each group's smoothing, in place of the cloud's (its sigma when it has one, else each group's)
    const double*           group_sigmas;
    // Every group's smoothing, Å, in place of both
    bool                    sigma_given;
    double                  sigma;
    // The density times this (1 / bulk: how many times bulk); 0: 1
    double                  scale;
} md_point_cloud_deposit_desc_t;

// Deposits into its channel, replacing what it held, recorded on stream. False when it cannot (logged).
bool md_point_cloud_field_deposit(md_point_cloud_field_t* field, md_gpu_stream_t stream, const md_point_cloud_deposit_desc_t* desc);

// A channel 0
void md_point_cloud_field_clear(md_point_cloud_field_t* field, md_gpu_stream_t stream, uint32_t channel);

// The channels as deposited, in 32-bit floats: RGBA a voxel, x fastest (dims[0] * dims[1] * dims[2] * 4 floats), read
// back to the host (waiting for the stream). False when they cannot be.
bool md_point_cloud_field_read(md_point_cloud_field_t* field, md_gpu_stream_t stream, float* rgba);

// The field to sample: RGBA32F or RGBA16F (md_point_cloud_field_desc_t::format), width, height and depth its dims
// along x, y and z, a channel a component
md_gpu_texture_t md_point_cloud_field_texture(const md_point_cloud_field_t* field);
const md_point_cloud_field_desc_t* md_point_cloud_field_desc(const md_point_cloud_field_t* field);

#ifdef __cplusplus
}
#endif
