#pragma once

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#include <core/md_vec.h>

struct md_allocator_i;
struct md_executor_t;

// ### SOLVENT EXCLUDED SURFACE ###
//
// The surface of a set of spheres which a probe sphere rolled over them can touch (Connolly, J. Appl. Cryst. 16, 548
// (1983)), as the complete set of the primitives it is made of (the reduced surface; Sanner, Olson & Spehner,
// Biopolymers 38, 305 (1996)):
//
//   ATOMS   the probe rolls over one atom:       convex patches, on the spheres of the atoms
//   ARCS    it rolls touching two atoms:         toroidal patches, one for every arc its centre moves along
//   PROBES  it rests against three atoms:        concave patches, on the probe itself
//
// This is the extraction only. It is exact, has no resolution and knows of no camera: the same spheres give the same
// primitives whatever is done with them. What draws them, meshes them or measures them takes md_ses_t, and does not
// care how it was made, so an extraction of only what a view needs can hand over the same primitives, fewer of them.
//
// Every surface is there: the outer one, and those of cavities large enough for a probe.
//
// Positions are taken as they are given: there are no periodic images.

#define MD_SES_NONE UINT32_MAX

// The centre of the probe moves on the circle at distance radius + probe radius from both atoms, counter clockwise
// about the axis from atom[0] to atom[1], from probe[0] to probe[1]. Both are MD_SES_NONE for a whole circle.
// atom[0] comes before atom[1] in the order the atoms were given.
typedef struct md_ses_arc_t {
    uint32_t atom[2];
    uint32_t probe[2];          // Into md_ses_t.probe
} md_ses_arc_t;

// A probe at rest against three atoms, which are counter clockwise as seen from it: it is on the side of their plane
// that (atom[1] - atom[0]) x (atom[2] - atom[0]) points to. atom[0] is the first of them in the order they were given.
// Each of its three edges, atom[0] to atom[1] and so on, is where the patch meets that of an arc.
typedef struct md_ses_probe_t {
    md_float3_t pos;
    uint32_t    atom[3];
} md_ses_probe_t;

typedef struct md_ses_t {
    float probe_radius;

    // The atoms with a convex patch, in the order they were given
    size_t    num_atoms;
    uint32_t* atom;

    // By their first atom, in the order the atoms were given
    size_t          num_arcs;
    md_ses_arc_t*   arc;
    size_t          num_probes;
    md_ses_probe_t* probe;

    // The probes which may cut into the patch of a probe, [near_off[i], near_off[i + 1]) of near_probe for probe i, in
    // ascending order: what is inside any of these probes is not part of the surface, and no other probe reaches the
    // patch. Only a probe closer than its radius to the plane of its atoms can be cut, so most have none.
    uint32_t* near_off;         // [num_probes + 1]
    uint32_t* near_probe;       // [near_off[num_probes]]

    struct md_allocator_i* alloc;
} md_ses_t;

typedef struct md_ses_desc_t {
    // The atoms: count of them, xyz stride bytes apart (0: packed), of the entries of idx in order (NULL: the first
    // count). The primitives refer to atoms as xyz and radius are indexed. Required.
    const float*   xyz;
    size_t         stride;
    const int32_t* idx;
    size_t         count;

    // One per atom, indexed as xyz. An atom whose radius is not above 0 is left out. Required.
    const float*   radius;

    // Ångström, above 0. Water is 1.4.
    double probe_radius;

    // Where it runs (md_executor.h), with the same result. NULL runs on the calling thread.
    const struct md_executor_t* executor;
} md_ses_desc_t;

#ifdef __cplusplus
extern "C" {
#endif

// Extract the primitives of the surface. False if the executor was cancelled, and out is empty then.
//
// The radii are varied by less than MD_SES_RADIUS_JITTER, always the same way for the same input. Four atoms which one
// probe touches at once (any square or cube of equal atoms, so most crystals and symmetric models) have no unique
// primitives: rounding would decide them differently for each atom, and leave arcs which end nowhere.
#define MD_SES_RADIUS_JITTER 1.0e-4

bool md_ses_extract(md_ses_t* out, const md_ses_desc_t* desc, struct md_allocator_i* alloc);

void md_ses_free(md_ses_t* ses);

#ifdef __cplusplus
}
#endif
