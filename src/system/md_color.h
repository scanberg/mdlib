#pragma once

#include <stdint.h>
#include <stddef.h>

#include <md_backbone.h>

struct md_system_t;

// COLORS OF ATOMS. One per atom, RGBA with R in the lowest byte, as those of the types. Of the particle and residue types
// the system carries the colors (md_particle_type_color, md_residue_type_color). Of everything else they are of a palette:
// the same value has the same color in any system, and values next to each other have colors which are easy to tell apart.
typedef enum md_color_by_t {
    MD_COLOR_BY_PARTICLE_TYPE,
    MD_COLOR_BY_PARTICLE_INDEX,
    MD_COLOR_BY_RESIDUE_TYPE,
    MD_COLOR_BY_RESIDUE_NAME,
    MD_COLOR_BY_RESIDUE_SEQ_ID,
    MD_COLOR_BY_RESIDUE_INDEX,
    MD_COLOR_BY_CHAIN_ID,
    MD_COLOR_BY_CHAIN_INDEX,
    MD_COLOR_BY_PART_INDEX,
    MD_COLOR_BY_STRAND_INDEX,   // The parts which are strands of a polymer: close to the chains where the data gives none
} md_color_by_t;

typedef struct md_secondary_structure_colors_t {
    uint32_t coil, helix, sheet;
    uint32_t other;             // What is no protein, or everything without a secondary structure
} md_secondary_structure_colors_t;

#ifdef __cplusplus
extern "C" {
#endif

// The color of a value (an index, a hash) in the palette
uint32_t md_color_of_value(uint32_t value);

// Writes the colors of the first cap atoms of the system to out, and returns how many there are: those of the system. An
// atom which is in none of what it is colored by (a residue, a chain) is white.
size_t md_system_atom_colors(uint32_t out[], size_t cap, const struct md_system_t* sys, md_color_by_t by);

// The same by the secondary structure: one per segment of the protein backbone (md_system_state_secondary_structure, or
// one interpolated), NULL for none. A coil of a single segment within a sheet has the color of the sheet.
size_t md_system_atom_colors_secondary_structure(uint32_t out[], size_t cap, const struct md_system_t* sys,
    const md_secondary_structure_t* secondary_structure, const md_secondary_structure_colors_t* colors);

#ifdef __cplusplus
}
#endif
