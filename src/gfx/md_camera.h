#pragma once

// A camera which looks at a structure, as plain data, for whatever renders with it. Lengths are in Angstrom.

#include <stdint.h>
#include <stddef.h>

#include <core/md_vec.h>

struct md_unitcell_t;

// It looks along its -z, with x to the right and y up. What it looks at, and turns about, is distance ahead of it.
typedef struct md_camera_t {
    md_quat_t   orientation;    // Of the camera in the world: turns its x, y and z into those of the world
    md_float3_t position;
    float       distance;
} md_camera_t;

#ifdef __cplusplus
extern "C" {
#endif

// A good first view of a set of atoms: a whole system, or a structure within it. The same atoms always give the same view.
//
// xyz:          All num_atoms atoms, as drawn (no periodic treatment)
// indices:      The count atoms the view frames, or NULL for all of them
// cell:         The unit cell, or NULL for none. It is only used to judge whether the axes of the world mean anything
// fov_y:        The vertical field of view, in radians
// aspect_ratio: The width of the view over its height. The atoms fit in the largest square in its middle
//
// A system which fills its cell, and a large flat one (a membrane, a surface), are seen from the side with their normal up.
// A small molecule is seen from where the most of its atoms are visible, a large one by its broad side. md_camera.c has the
// choices this makes. Without atoms the camera is at the origin, not turned.
md_camera_t md_camera_default_view(const md_float3_t* xyz, size_t num_atoms, const int32_t* indices, size_t count,
    const struct md_unitcell_t* cell, float fov_y, float aspect_ratio);

// The distance at which all atoms (the count in indices, or the first count of xyz when that is NULL) fit in a view as the one
// above, from orientation and with look_at in its middle
float md_camera_fit_distance(const md_float3_t* xyz, const int32_t* indices, size_t count, md_float3_t look_at,
    md_quat_t orientation, float fov_y, float aspect_ratio);

#ifdef __cplusplus
}
#endif
