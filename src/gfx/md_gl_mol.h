#pragma once

//  MD GL - Molecule Dynamics GL
//  Copyright 2020 Robin Skånberg
//
//  LICENSE: see license file

// Molecules, as batches of primitives: the high tier of md_gl.h. It draws nothing itself.
//
//   A MOLECULE         What there is to draw of a system, in buffers: its atoms, bonds, aromatic rings, backbone, lipids and
//                      nucleic acids, and the gaps of its chains. Owned by the caller, made of the system once and moved with
//                      every frame.
//   A REPRESENTATION   How it is shown: a type, its scales and options, the colors of the atoms, and where (in copies, a
//                      part of it). A plain struct, made anew for every frame and free to throw away.
//
// md_gl_mol_batches translates the two to batches, which are drawn with md_gl_draw, with whatever else there is:
//
//   md_gl_mol_t mol;
//   md_gl_mol_init(&mol, &sys, alloc);
//   md_gl_mol_set_xyz(&mol, state.xyz, &state.unitcell, true);
//
//   md_gl_rep_t rep = { .type = MD_GL_REP_LICORICE, .stick = 1.0f, .bond_orders = true, .color = color };
//   const size_t cap = md_gl_mol_batch_count(&mol, &rep);
//   md_gl_batch_t* batches = md_alloc(frame_alloc, cap * sizeof(md_gl_batch_t));
//   const size_t count = md_gl_mol_batches(batches, cap, &mol, &rep);
//   md_gl_draw(&(md_gl_frame_t){ .camera = { .view = view, .proj = proj }, .batches = batches, .batch_count = count });

#include <md_gl.h>

#include <md_backbone.h>
#include <md_bond.h>
#include <md_types.h>

struct md_system_t;
struct md_unitcell_t;
struct md_chem_delta_t;
struct md_executor_t;

#ifdef __cplusplus
extern "C" {
#endif

// ### BONDS ###
//
// Sticks between atoms, each with a kind which its representation gives a style: those of a molecule, or a list of others.

typedef struct md_gl_bonds_t {
    md_gl_index_t  index;           // As of md_gl_sticks_t
    md_gl_buffer_t style;
    md_gl_buffer_t ref;
} md_gl_bonds_t;

// Bonds which are not of the molecule, or some of them on their own: hydrogen bonds and other interactions, those a filter picks
// (md_gl_rep_t bonds). One with an atom which is not of the molecule is not drawn, and keeps its place: what it picks as.
// flags: the kinds, which give their dashes. NULL: hydrogen bonds
void md_gl_bonds_set (md_gl_bonds_t* bonds, const md_atom_pair_t* pairs, const md_bond_flags_t* flags, size_t count, size_t atom_count, struct md_allocator_i* alloc);
void md_gl_bonds_free(md_gl_bonds_t* bonds);

// ### MOLECULE ###

typedef struct md_gl_mol_t {
    struct md_allocator_i* alloc;
    md_gl_points_t atoms;           // The caller may set their radii and flags. The colors are of a representation
    md_gl_bonds_t  bonds;           // Then the dashed partners of those which are delocalized (partner_count)
    uint32_t       partner_count;
    md_gl_index_t  circles;         // Of the aromatic rings
    uint32_t       ring_count;      // Of all the rings, aromatic or not (md_gl_mol_pick_t ring)
    md_gl_spline_t backbone;        // A control point per protein backbone segment
    md_gl_bonds_t  trace_gaps;      // The gaps of the chains: between the ends of the backbone
    md_gl_bonds_t  link_gaps;       // and between the atoms a bond would join
    uint32_t       residue_count;   // (md_gl_mol_pick_t gap)
    float          cell_reach;      // A longer bond is across the periodic boundary, and is not drawn (md_gl_max_bond_length): in
    float          bond_reach;      // the cell it is in, or when it is in none (0), by its system in its reference
    struct md_gl_mol_cartoon_t* cartoon;    // Of its lipids and nucleic acids. NULL: it has none
} md_gl_mol_t;

// Of a system: the atoms where it has them (its reference), their radii, its bonds, its chains with the secondary structure of its
// reference, its lipids and nucleic acids
void md_gl_mol_init(md_gl_mol_t* mol, const struct md_system_t* sys, struct md_allocator_i* alloc);
void md_gl_mol_free(md_gl_mol_t* mol);

// The atoms are at xyz, [the number of atoms], in a cell (NULL: not periodic). They moved there from where they were, which their
// velocities are from, or are at rest
void md_gl_mol_set_xyz(md_gl_mol_t* mol, const md_float3_t* xyz, const struct md_unitcell_t* cell, bool moved);

// The bonds of the system changed. In a frame which has others than the system: delta, those broken and formed, and chem, the
// chemistry of the region they reach (md_chem_perceive_delta). Either may be NULL: without chem the bonds formed are plain.
// The bonds formed follow those of the system, and the rings of the region those of the system.
//
// Shown with their orders (md_gl_rep_t bond_orders):
//   Double         Two thinner sticks in the plane of its surroundings, as planar as these are in the frame shown: where neither
//                  end gives a plane the sticks turn towards lying perpendicular to the view
//   Triple         Three thinner sticks, perpendicular to the view
//   Aromatic       The sticks and a circle inside the ring. Solid where the ring holds a sextet of its own (benzene), dashed in
//                  a fused system (MD_RING_FLAG_FUSED_AROMATIC: naphthalene, indole), whose sextets are not of particular rings
//   Delocalized    The stick and a thin dashed line towards the next bond of the group (carboxylate, nitro, guanidinium). So is
//                  an aromatic bond in no circle
//   Of an unknown order a bond is single.
void md_gl_mol_set_bonds(md_gl_mol_t* mol, const struct md_system_t* sys, const struct md_bond_delta_t* delta, const struct md_chem_delta_t* chem);

// The chains of the system changed: its backbone, and the residues which break them. All of it is coil until told
// otherwise (md_gl_mol_set_secondary_structure)
void md_gl_mol_set_chains(md_gl_mol_t* mol, const struct md_system_t* sys);

// The secondary structure of its protein backbone, of the frames around the one it is in: as in md_gl_secondary_structure_weights,
// which it does at once
void md_gl_mol_set_secondary_structure(md_gl_mol_t* mol, const struct md_system_t* sys, const md_secondary_structure_t* const* frames,
                                       size_t frame_count, float t, const struct md_executor_t* ex);

static inline md_gl_secondary_structure_t md_gl_secondary_structure_convert(md_secondary_structure_t ss) {
    md_gl_secondary_structure_t out = {0, 0};
    switch (ss) {
    case MD_SECONDARY_STRUCTURE_HELIX_310:
    case MD_SECONDARY_STRUCTURE_HELIX_ALPHA:
    case MD_SECONDARY_STRUCTURE_HELIX_PI:
        out.helix = 1.0f;
        break;
    case MD_SECONDARY_STRUCTURE_BETA_SHEET:
    case MD_SECONDARY_STRUCTURE_BETA_BRIDGE:
        out.sheet = 1.0f;
        break;
    default:
        break;
    }
    return out;
}

// What a cartoon is given (md_gl_spline_set_cartoon) for the secondary structure of its segments, in
//   1 frame        As it is there
//   2 frames       Between the two at t (0 to 1)
//   4 frames       Between the two in the middle at t, eased in and out. A change which only one frame has is left out
// A coil of a single segment within a helix or a sheet is part of it: such are the noise of the assignment, and make a cartoon
// flicker. Continuous in t, and over a frame from the ones before it to the ones after it.
// out and each of the frames: [backbone->segment.count]. ex: the threads for it (NULL: this one)
void md_gl_secondary_structure_weights(md_gl_secondary_structure_t* out, const md_secondary_structure_t* const* frames, size_t frame_count, float t,
                                       const md_protein_backbone_data_t* backbone, const struct md_executor_t* ex);

// ### REPRESENTATION ###

typedef enum md_gl_rep_type_t {
    MD_GL_REP_SPACE_FILL = 0,
    MD_GL_REP_LICORICE,
    MD_GL_REP_BALL_AND_STICK,
    MD_GL_REP_RIBBONS,
    MD_GL_REP_CARTOON,
    MD_GL_REP_BONDS,                // Only the bonds given with it
    MD_GL_REP_SES,                  // The solvent excluded surface given with it
} md_gl_rep_type_t;

// BOND DASHES. A bond which is not covalent is dashed, in the style of its kind, so that the kinds are told apart and the
// stronger reads as the stronger: the thicker, the more of its length covered, the longer its dashes (md_gl_mol.c has them).
// Which of the bonds given with a representation are:
typedef enum md_gl_dashes_t {
    MD_GL_DASHES_BY_KIND = 0,       // Those which are not covalent
    MD_GL_DASHES_NONE,
    MD_GL_DASHES_ALL,               // The covalent ones too, in a style of their own
} md_gl_dashes_t;

// What the elements of a molecule pick as: element i as beg + i. One without a range, or with one too short for all of its
// elements, is not picked: {0} for nothing at all. Bonds and segments pick as their atoms then.
typedef struct md_gl_mol_pick_t {
    md_urange_t atom;
    md_urange_t bond;               // Of the molecule (md_gl_mol_set_bonds). The quarters at either end are of the atoms
    md_urange_t ring;               // Of the system (md_system_t ring), then those of the region (md_gl_mol_set_bonds)
    md_urange_t segment;            // Of the protein backbone
    md_urange_t gap;                // The residue before it
    md_urange_t head, tail;         // Of the lipids (md_system_t lipid)
    md_urange_t lipid;              // One whose heads and tails are not known, which is a sphere
    md_urange_t nucleotide;         // Of the segments of the nucleic backbone
    md_urange_t extra_bond;         // Of md_gl_rep_t bonds
} md_gl_mol_pick_t;

typedef struct md_gl_rep_t {
    md_gl_rep_type_t type;
    md_gl_buffer_t   color;         // RGBA8 per atom. An atom of alpha 0 is not shown, nor is what it is part of

    // Its size, 1 for the usual one
    float ball;                     // SPACE_FILL: of the radii. BALL_AND_STICK: of 0.2 of them
    float stick;                    // LICORICE, BALL_AND_STICK, BONDS: of 0.2 Å
    float width, thickness;         // RIBBONS
    float coil, sheet, helix;       // CARTOON, of the proteins
    float lipid;                    // of the lipids: spheres for their heads and tubes for their tails
    float nucleic, band, rim;       // of the nucleic acids: all of it, and on top of that how thick their bands are and the rims of
                                    // their rings
    bool  split_heads;              // The head of a lipid as two spheres, on either side of its phosphate

    // LICORICE, BALL_AND_STICK, BONDS, SES
    md_gl_coloring_t coloring;
    // LICORICE, BALL_AND_STICK, BONDS
    bool  bond_orders;              // Shown (md_gl_mol_set_bonds), or every bond single
    bool  elastic_bonds;            // The springs of a force field, which are left out otherwise. Metallic bonds always are
    bool  solid_coordinate_bonds;   // Not dashed

    bool  chain_gaps;               // A dashed line where residues of a chain are missing

    // Bonds which are not of the molecule, drawn along with it
    const md_gl_bonds_t* bonds;
    md_gl_dashes_t       dashes;

    // SES: of the atoms as they are, with their radii in the molecule (md_ses.h, md_gl_ses_set). Colored as coloring has it
    const md_gl_ses_t* ses;

    // Where
    md_gl_copies_t        copies;
    const md_gl_subset_t* subset;   // Only what is of these atoms. NULL: all

    md_gl_mol_pick_t pick;
} md_gl_rep_t;

// The length to take a bond by as one across the periodic boundary, from an atom to the far side of the cell, covalent or not. A
// molecule has its own (md_gl_mol_t): this is for what draws them by other means.
//   In a cell      Half its smallest width, of the axes that are periodic, and at least 3 Å
//   Without one    The boundary is not known, but the positions may be wrapped all the same (a trajectory without its cell): 1.5
//                  times the longest bond of the system at xyz, and at least 5 Å for the bonds which are not of the system. Keep it
//                  for as long as the topology stays, as a bond wrapped later is about as long as the cell. One that is wrapped at xyz
//                  cannot be told from a long one
// sys, xyz: [the number of its atoms], and cell may each be NULL
float md_gl_max_bond_length(const struct md_system_t* sys, const md_float3_t* xyz, const struct md_unitcell_t* cell);

// How many batches a representation of the molecule has, and those: written to out, at most cap of them, returns the number
// written. What they point to belongs to what is given here: they are for a draw right after.
size_t md_gl_mol_batch_count(md_gl_mol_t* mol, const md_gl_rep_t* rep);
size_t md_gl_mol_batches    (md_gl_batch_t* out, size_t cap, md_gl_mol_t* mol, const md_gl_rep_t* rep);

#ifdef __cplusplus
}
#endif
