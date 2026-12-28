#pragma once

// Lights as plain data, for whatever renders with them: rasterized or ray traced, on any graphics API. How many of them a renderer
// supports, and which cast shadows, is up to it (of OpenGL: md_gl_post.h).
//
// Directions are in world space, of any length. A light which moves with the camera is turned into world space by the caller. An image
// of several views (the eyes, the faces of a dome) is lit the same in all of them if that is by one camera and not by each view.
//
// Radiance is in units of reference white, that of a white Lambertian surface under irradiance pi.

#include <stddef.h>

#include <core/md_vec.h>

typedef struct md_directional_light_t {
    md_float3_t direction;          // Toward the light
    md_float3_t irradiance;         // At normal incidence
    float       radius;             // Angular, in degrees: how its shadows soften with distance
} md_directional_light_t;

// The light of the surroundings: of two uniform hemispheres, split at the horizon
typedef struct md_environment_light_t {
    md_float3_t up;                 // Toward the sky
    md_float3_t sky_radiance;       // Above the horizon
    md_float3_t ground_radiance;    // Below it
} md_environment_light_t;

typedef struct md_lighting_t {
    const md_directional_light_t* directional_lights;
    size_t                        num_directional_lights;
    md_environment_light_t        environment;
} md_lighting_t;
