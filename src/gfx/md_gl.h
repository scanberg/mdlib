#pragma once

//  MD GL - Molecule Dynamics GL
//  Copyright 2020 Robin Skånberg
// 
//  LICENSE: see license file

/*
@NOTE(Robin): This is a clusterf*ck API and I'm too lazy to change it by now since it will at some point be superseded by something that supports next gen rendering APIs.
*/

#include <stdint.h>
#include <stdbool.h>

#include <core/md_str.h>
#include <md_types.h>
#include <md_bond.h>
#include <md_backbone.h>

struct md_float3_t;

// Forward declarations
struct md_system_t;
struct md_unitcell_t;
struct md_bond_delta_t;
struct md_chem_delta_t;

#ifdef __cplusplus
extern "C" {
#endif

// ### MD GL ###
// Initialize the GL module and its resources

void md_gl_initialize(void);
void md_gl_shutdown(void);

/*

In order to interface with your application, the shaders have a customizable output.
A function called 'write_fragment' is called in the fragment shader to finalize and write the fragments to the respective outputs.
This part is customizable by providing a snipped which controls what parameters to write and to which channels of the framebuffer.

If no custom_shader_snippet is supplied to md_gl_context_init, then a default_shader_snippet is used which is listed below:

layout(location = 0) out vec4 out_color;

void write_fragment(vec3 view_coord, vec3 view_vel, vec3 view_normal, vec4 color, uint element_index, uint atom_flags) {
   out_color  = color;
}

element_index is what the fragment picks as (md_gl_picking_offset_t). atom_flags are the flags (md_gl_mol_set_atom_flags)
of the atom the fragment shows, as its colour is: an atom's own, on a bond those of the atom of the half it is on (as it
is coloured, whatever the colouring), on a ring or a slab those all of its atoms have, on a backbone segment those of
the atom of its control point.

The snippet is in the fragment shader of every representation, after the uniform block of the view (u_view_to_clip,
u_clip_to_view, ...), and may sample textures of the caller's: a sampler uniform named md_user_texture_<i>, i in
[0, MD_GL_USER_TEXTURE_COUNT), samples texture unit MD_GL_USER_TEXTURE_UNIT + i, which md_gl never binds anything to.
The caller binds its textures there before md_gl_draw. ORTHO is 1 when the projection is orthographic, otherwise 0.
*/

#define MD_GL_USER_TEXTURE_UNIT  12
#define MD_GL_USER_TEXTURE_COUNT 4

// The shaders are customizable in their output as mentioned in the comment above.
// You could have multiple versions of shaders each compiled for a specific output.
typedef struct {
    uint32_t id;
} md_gl_shaders_t;

md_gl_shaders_t md_gl_shaders_create(md_str_t str);
void md_gl_shaders_destroy(md_gl_shaders_t handle);


// ### GL MOLECULE ###
//
// The gl molecule represents the state of a single molecule which can be drawn.
// The required fields depends on the visual representation applied to the molecule, but to cover all cases the following fields are used:
//  - atom
//      - x      : f32
//      - y      : f32
//      - z      : f32
//      - radius : f32
//      - flags  : u8
//  - residue
//      - atom_range : u32[2]
//  - bond
//      - bond : md_bond_t = u32[2]
//  - backbone
//      - backbone_atoms      : md_backbone_atoms_t = u32[4] (N, CA, C, O)
//      - secondary_structure : md_secondary_structure_t = u8[4]

typedef struct {
    uint32_t id;
} md_gl_mol_t;

// Secondary Structure Type
// This is different from md_secondary_structure_t to allow interpolated values
// It essentially controls the blend (barycentric) between the geometrical representations of coil, helix, and sheet
// coil is implied when both helix and sheet are zero
typedef struct {
    float helix;  // 1.0 = full helix
    float sheet;  // 1.0 = full sheet
} md_gl_secondary_structure_t;

static inline md_gl_secondary_structure_t md_gl_secondary_structure_convert(md_secondary_structure_t ss) {
    md_gl_secondary_structure_t gl_ss = {0};
    switch (ss) {
        case MD_SECONDARY_STRUCTURE_HELIX_310:
        case MD_SECONDARY_STRUCTURE_HELIX_ALPHA:
        case MD_SECONDARY_STRUCTURE_HELIX_PI:
            gl_ss.helix = 1.0f;
            gl_ss.sheet = 0.0f;
            break;
        case MD_SECONDARY_STRUCTURE_BETA_SHEET:
        case MD_SECONDARY_STRUCTURE_BETA_BRIDGE:
            gl_ss.helix = 0.0f;
            gl_ss.sheet = 1.0f;
            break;
        case MD_SECONDARY_STRUCTURE_COIL:
        case MD_SECONDARY_STRUCTURE_TURN:
        case MD_SECONDARY_STRUCTURE_BEND:
        case MD_SECONDARY_STRUCTURE_UNKNOWN:
        default:
            gl_ss.helix = 0.0f;
            gl_ss.sheet = 0.0f;
            break;
    }
    return gl_ss;
}


md_gl_mol_t md_gl_mol_create(const struct md_system_t* mol);
// A molecule of bare particles without bonds or a backbone, for geometry which stands in for parts of a system (the
// cartoon of lipids and nucleic acids): set their positions, or derive them from the atoms of the system
// (md_gl_mol_set_derived), and their radii, and draw them as spheres (MD_GL_REP_SPACE_FILL, a radius of 0 is not
// drawn), as capsules between them (the weak bonds of a representation, MD_GL_REP_WEAK_BONDS) and as tubes through them
// (md_gl_mol_set_tubes, MD_GL_REP_TUBES). Positions and radii start at 0.
md_gl_mol_t md_gl_mol_create_particles(uint32_t count);
void md_gl_mol_destroy(md_gl_mol_t handle);
// The molecule made again of the system (as md_gl_mol_create does), keeping its handle: for a system whose bonds,
// backbone or chains changed (they were inferred after it was made) but whose atoms did not. The representations and
// subsets made of it, and the molecules derived from it (md_gl_mol_set_derived), stay valid: what holds one need not
// know. The positions, velocities, flags and secondary structure set before are not kept: set them again. Fails, and
// leaves the molecule as it was, when the atom count changed.
bool md_gl_mol_rebuild(md_gl_mol_t handle, const struct md_system_t* sys);

// ### DERIVED PARTICLES ###
// The particles of a molecule (md_gl_mol_create_particles) derived on the GPU from the atoms of another molecule, their
// source: particle i is the weighted sum of the atoms atom[offset[i] .. offset[i + 1]) of the source, with the weights
// weight[offset[i] .. offset[i + 1]) (their mean when the weights sum to 1), and its velocity the same sum of theirs.
// Each atom is taken in its periodic image nearest to the atom ref[i] of the source, so the particles which share a
// reference stay whole and together across the periodic boundary of the cell (the points of one molecule).
//  offset: [particle count + 1], atom and weight: [offset[particle count]], ref: [particle count]
// Atoms outside of the source are left out; a particle of no atoms is at the origin. Replaces a previous derivation.
// The source must outlive it.
void md_gl_mol_set_derived(md_gl_mol_t mol, md_gl_mol_t source, const uint32_t* offset, const uint32_t* atom, const float* weight, const uint32_t* ref);

// Computes the positions and velocities of the derived particles from the positions and velocities of the atoms of their
// source on the GPU (md_gl_mol_set_atom_position, md_gl_mol_compute_velocity, md_gl_mol_zero_velocity): call it after
// those change.
//  cell:       (optional) the unit cell of the positions, for the periodic images. Without it there are none.
//  source_xyz: (optional) the positions of the atoms of the source on the CPU, the same as on the GPU. They place the
//              tubes (md_gl_mol_set_tubes) for their culling and level of detail; without them the tubes are drawn in
//              full detail and never culled.
void md_gl_mol_compute_derived(md_gl_mol_t mol, const struct md_unitcell_t* cell, const struct md_float3_t* source_xyz);

// ### TUBES ###
// Splines through the particles of a molecule (md_gl_mol_create_particles), drawn by MD_GL_REP_TUBES: the backbone of a
// molecule of particles, as the protein backbone is that of a system (MD_GL_REP_CARTOON), and computed the same way
// (uniform cubic B-splines, which pass near rather than through their control points, and smooth them: or through
// them, within about a tenth of what the B-spline is off by, for a tube with through set). Tube t has the control points
// [offset[t], offset[t + 1]), each a particle, in order.
// The profile is a stadium (a 2D capsule, as the cartoon's): a segment of half length flat widened by radius, two half
// circles joined by flat sides, a circle for a flat of 0. Both follow the control points smoothly along the tube
// (Ångström, at most 8 each). The flat sides face the particle face of a control point, where it has one: the backbone
// of a nucleic acid faces its bases. Or they lie towards the particle side, the long axis of the profile pointing at it:
// the ring system of a sterol is flat in the plane of its rings, which a particle off its axis in that plane gives where
// no particle lies off the plane. Otherwise the profile turns with the curve as the cartoon of a protein does.
// The ends are round: the Minkowski sum of the segment and a half sphere of the radius there, which also closes a tube
// next to a part of it that is hidden. A tube of fewer than two control points is not drawn.
// A part of a tube belongs to its control point: it picks as it (md_gl_picking_offset_t), takes its colour from the
// particle and is shown when the particle is (the alpha of its colour, the atom mask), so the particles of the control
// points can have colours and flags while a radius of 0 keeps them from being drawn as spheres.
typedef struct md_gl_tubes_t {
    uint32_t        count;      // Tubes
    const uint32_t* offset;     // [count + 1] The control points of each tube in the arrays below
    const uint32_t* particle;   // The particle of each control point
    const float*    radius;     // The radius of the profile, half its thickness
    const float*    flat;       // (optional) Half the length of the flat sides of the profile, NULL for 0: round tubes
    const uint32_t* face;       // (optional) The particle the flat sides face, UINT32_MAX for none
    const uint32_t* side;       // (optional) The particle the long axis of the profile points at, UINT32_MAX for none (a face wins)
    const uint8_t*  through;    // (optional) [count] Per tube: it passes (nearly) through its control points rather than near them
} md_gl_tubes_t;

// Replaces the previous tubes; NULL or a count of 0 clears them
void md_gl_mol_set_tubes(md_gl_mol_t mol, const md_gl_tubes_t* tubes);

// ### SLABS ###
// Flat rounded polygons through the particles of a molecule (md_gl_mol_create_particles), drawn by MD_GL_REP_SLABS: the
// rings of a cartoon, the sugars and bases of nucleic acids. Slab s has the corners particle[offset[s] .. offset[s + 1]),
// 2 to 7 particles in order around it. It lies in the plane that fits its corners best, through their centroid, and is
// the polygon of the corners projected on that plane, made solid by a sphere: a rim of capsules along its edges and a
// plate between them (md_gl_draw_op_t args.slabs). The polygon is taken to be convex, as a ring is. A slab of two
// corners is the capsule between them, of the radius of the rims: a stick which joins two rings as smoothly as their
// own edges do (the sugar and the base of a nucleotide).
// A slab is raycast, exactly: it picks as md_gl_picking_offset_t ring_base + its index, takes the colour of its first
// corner and is shown when all its corners are. Replaces the previous slabs; a count of 0 clears them.
void md_gl_mol_set_slabs(md_gl_mol_t mol, uint32_t count, const uint32_t* offset, const uint32_t* particle);

// ### Set molecule data fields ###
void md_gl_mol_set_index_base   (md_gl_mol_t handle, uint32_t atom_index_base, uint32_t bond_index_base);
// Packed xyz, the buffers' own layout. Setting positions keeps the current ones as the previous.
void md_gl_mol_set_atom_position(md_gl_mol_t handle, uint32_t atom_offset, uint32_t atom_count, const struct md_float3_t* xyz);
void md_gl_mol_set_atom_velocity(md_gl_mol_t handle, uint32_t atom_offset, uint32_t atom_count, const struct md_float3_t* xyz);
void md_gl_mol_set_atom_radius  (md_gl_mol_t handle, uint32_t atom_offset, uint32_t atom_count, const float* radius,  uint32_t byte_stride);
void md_gl_mol_set_atom_flags   (md_gl_mol_t handle, uint32_t atom_offset, uint32_t atom_count, const uint8_t* flags, uint32_t byte_stride);

// Call this function after setting new atomic positions to update velocities
// It will compute a new velocity as the difference between new and old atomic positions
// pbc_ext is an optional parameter which corresponds to the extent of the periodic boundry conditions.
// If supplied, it will make sure to deperiodize the atomic positions before computing the velocity,
// which is crucial in order to resolve an accurate velocity in a periodic domain.
void md_gl_mol_compute_velocity(md_gl_mol_t handle, const float pbc_ext[3]);

// Clear the velocity to zero.
void md_gl_mol_zero_velocity(md_gl_mol_t handle);

// Changing the bonds clears the bond orders: set them again after (md_gl_mol_set_bond_orders)
void md_gl_mol_set_bonds(md_gl_mol_t mol, uint32_t offset, uint32_t count, const struct md_atom_pair_t* bond_pairs, uint32_t byte_stride);

// The orders of the bonds, for the licorice and ball and stick representations with bond_orders set, from the topology
// of the system: the order and the aromatic and delocalized flags of its bonds (md_chem_perceive), its rings and their
// flags and the hybridization of its atoms. The bonds of the bond graph of the system must be the first bonds of the
// molecule (md_gl_mol_set_bonds), in the same order; those after them are the bonds formed in a frame (see delta and
// chem below). A bond of the graph whose pair is set to one atom twice is not drawn (broken in a frame).
// md_gl_mol_create sets them.
//   - double bond: two thinner sticks in the plane of its sp2 centers (the plane of their substituents), as planar as
//     they are in the frame shown: an end that is pyramidal there gives no plane, and where neither end gives one the
//     sticks turn towards lying perpendicular to the view
//   - triple bond: three thinner sticks, perpendicular to the view
//   - aromatic ring (MD_RING_FLAG_AROMATIC): the sticks of its bonds and a thin circle inside it, in its plane, one in
//     each of two fused rings. Solid where the ring holds a sextet of its own (benzene, the benzene ring of tetralin),
//     dashed in the rings of a fused aromatic system (MD_RING_FLAG_FUSED_AROMATIC: naphthalene, indole, a purine),
//     whose sextets are not assigned to particular rings. The circle picks as the ring (md_gl_picking_offset_t).
//   - delocalized bond (carboxylate, nitro, guanidinium, phosphate, ...): the stick and a thin dashed line towards
//     the next bond of the group. So is an aromatic bond in no circle (in a ring larger than MD_RING_MAX_SIZE).
// A bond whose order is unknown is drawn as a single bond.
// It also tells the elastic bonds (MD_BOND_KIND_ELASTIC), springs of the force field, which the licorice and ball and
// stick representations leave out unless their elastic_bonds is set, and then draw as single bonds, and the metallic
// bonds (MD_BOND_KIND_METALLIC), which they never draw (a Bonds representation does), and the coordinate bonds
// (MD_BOND_KIND_COORDINATE), which they draw dashed (see BOND DASHES below) unless their solid_coordinate_bonds is set.
// Until it is set for the bonds of the molecule every bond is drawn, as a single bond.
// The bonds of a frame which has other bonds than the system (md_gl_mol_set_bonds given those of the system, then the
// bonds formed): delta, its bonds broken and formed, and chem, the chemistry of the region they reach
// (md_chem_perceive_delta), which gives the orders, aromaticity and rings there. The rings of the system keep their
// indices, those of the region (none drawn of the system's where they have an atom) follow them: their circles pick as
// md_ring_data_count(&sys->ring) + their index in chem->ring. Either may be NULL: without chem the bonds formed
// are plain, without delta those of the system are drawn as they are.
void md_gl_mol_set_bond_orders(md_gl_mol_t mol, const struct md_system_t* sys, const struct md_bond_delta_t* delta, const struct md_chem_delta_t* chem);


void md_gl_mol_set_backbone_secondary_structure(md_gl_mol_t mol, uint32_t offset, uint32_t count, const md_gl_secondary_structure_t* secondary_structure, uint32_t byte_stride);

// The backbone (ribbons, cartoon) orients its cross sections with temporal coherence: the spline is computed again in
// the first draw after its positions, velocities or secondary structure changed, once, and continues from the
// orientation computed the time before, which keeps segments from flipping while the structure moves.
// Call this when the positions jump discontinuously (e.g. seeking to a distant frame) so the next draw starts
// from the structure alone.
void md_gl_mol_reset_backbone_history(md_gl_mol_t mol);

/*
 *  REPRESENTATIONS
 *  Interface for creating visual representations for molecules
 *  A representations is just a set of colors for each atom in the molecule
 */

typedef struct {
    uint32_t id;
} md_gl_rep_t;

md_gl_rep_t md_gl_rep_create(md_gl_mol_t mol);
void        md_gl_rep_destroy(md_gl_rep_t rep);

void        md_gl_rep_set_atom_colors(md_gl_rep_t rep, uint32_t offset, uint32_t count, const uint32_t* color, uint32_t byte_stride);

// BOND DASHES. A bond which is not covalent is drawn dashed, in a style of its kind (md_bond_kind_t), so that the kinds
// are told apart and the stronger reads as the stronger: the thicker, the more of its length covered, the longer its
// dashes. Given relative to the radius r of the sticks of the representation, so the look holds at any scale:
//                  radius    dash    gap     covered   dash / diameter
//   COORDINATE     0.70 r    2.0 r   0.8 r   71 %      1.4     long dashes, narrow gaps: nearly a stick
//   IONIC          0.55 r    1.4 r   0.85 r  62 %      1.3
//   HYDROGEN       0.45 r    0.9 r   0.9 r   50 %      1.0     even dashes
//   HALOGEN        0.40 r    0.7 r   1.0 r   41 %      0.9
//   CONTACT        0.35 r    0.5 r   1.1 r   31 %      0.7     short dashes, wide gaps: dotted
//   other kinds    1.00 r    2.4 r   0.6 r   80 %      1.2     only where every bond is dashed (MD_GL_DASHES_ALL)
// Under minification the dashes blend into lines whose weight (radius times coverage) falls by about a third from one
// kind to the next (0.50, 0.34, 0.23, 0.17, 0.11), so the order holds where they are too small to be seen as dashes. Other dashed lines of md_gl keep styles of
// their own apart from these: the partners of delocalized bonds (thin, beside a stick) and the gaps of chains (long
// dashes, long gaps). The dashes run between the surfaces of the spheres at the atoms (the joints of a licorice, the
// balls of a ball and stick), not from the centers of the atoms, so that none is hidden or cut by a sphere.

// Weak bonds (e.g. hydrogen bonds) of the representation, drawn by MD_GL_REP_WEAK_BONDS as dashed cylinders between the
// atoms. Unlike the covalent bonds of the molecule they belong to the representation, and are typically set every frame.
// Replaces the previous set; count 0 clears it. The arrays match md_hbond_set_t (hydrogen, acceptor, strength).
//  atom_a, atom_b: [count] atom indices of the bonds. A bond with an atom outside of the molecule is not drawn, and keeps
//                  its place: bond i is the i:th given, which is what it picks as (md_gl_draw_op_t weak_bonds picking_base).
//  weight:         [count] (optional, NULL for 1) scales the radius of each bond, so a bond can fade out continuously. A
//                  weight of 0 or less hides it.
//  flags:          [count] (optional, NULL for hydrogen bonds) of each bond: its kind gives its dashes (BOND DASHES).
// As for the other representations, a bond is shown only when both of its atoms are (alpha of the colors, atom mask).
void        md_gl_rep_set_weak_bonds(md_gl_rep_t rep, uint32_t count, const uint32_t* atom_a, const uint32_t* atom_b, const float* weight, const md_bond_flags_t* flags);

/*
 *  SUBSETS
 *  A part of a molecule which a draw op shows (md_gl_draw_op_t subset), given by its atoms: any set of them, such as the
 *  instances a part of an assembly copies (drawn with the operators of the part as copies, md_gl_copies_t), or what a
 *  filter picks within a structure
 *
 *  What of the representation holds only atoms of the subset: an atom of it, a bond, ring, slab or gap of a chain all of
 *  whose atoms are in it, the dashed partner of a delocalized bond whose atoms are, a backbone segment whose control
 *  point is (closed with a cap where the next is not), and of the weak bonds those with both atoms in it. A draw of a
 *  subset costs about as much as the subset, not as the molecule:
 *  - What it holds is found on the CPU from its atoms, once after they or what the molecule draws changed (its bonds,
 *    bond orders, gaps, slabs, backbone), through which primitives each atom is in. The atoms of the primitives are read
 *    back from the GPU when a subset first needs them: a molecule drawn without subsets keeps no copy of them.
 *  - It is kept with the subset in a buffer of its own on the GPU, uploaded when it changes: a draw of a subset which did
 *    not change uploads nothing, and names exactly what it holds.
 *  - The copies of an op of a subset are culled with the box of the subset, kept where positions are set (or derived),
 *    and otherwise found from the positions on the GPU once.
 *  So one molecule can be drawn as many disjoint or overlapping parts, each with its own transforms (md_gl_copies_t)
 *  and colours (md_gl_rep_t), without a copy of the molecule or of its colours per part.
 *
 *  A subset is of the molecule it was created for, and is drawn only with representations of it. The atom mask of a
 *  draw (md_gl_draw_args_t atom_mask) still applies within it, as does the alpha of the colours.
 */

typedef struct {
    uint32_t id;
} md_gl_subset_t;

md_gl_subset_t md_gl_subset_create(md_gl_mol_t mol);
void           md_gl_subset_destroy(md_gl_subset_t subset);

// The atoms of the subset, in any order: duplicates and atoms outside of the molecule are left out. Replaces the
// previous set; count 0 leaves it empty, which draws nothing.
void           md_gl_subset_set_atoms(md_gl_subset_t subset, const uint32_t* atoms, uint32_t count);

// Of a molecule of particles derived from another (md_gl_mol_set_derived, such as the cartoon of the lipids and nucleic
// acids), the subset which a subset of that other one makes: the particles whose reference atom is in source. Set it
// again after either changes.
void           md_gl_subset_set_derived(md_gl_subset_t subset, md_gl_subset_t source);

/*
 *  DRAW
 *  Interface for defining representations of molecules
 *
 */

typedef enum {
    MD_GL_REP_SPACE_FILL,
    MD_GL_REP_LICORICE,
    MD_GL_REP_BALL_AND_STICK,
    MD_GL_REP_RIBBONS,
    MD_GL_REP_CARTOON,
    MD_GL_REP_WEAK_BONDS,   // The weak bonds of the representation (md_gl_rep_set_weak_bonds), dashed
    MD_GL_REP_TUBES,        // The tubes of a molecule of particles (md_gl_mol_set_tubes)
    MD_GL_REP_SLABS,        // The slabs of a molecule of particles (md_gl_mol_set_slabs)
} md_gl_rep_type_t;

// Controls how the color of the bonds are calculated in the licorice and ball-and-stick representations
typedef enum {
	MD_GL_BOND_MODE_NEAREST,
	MD_GL_BOND_MODE_SMOOTH,
    MD_GL_BOND_MODE_UNIFORM,
} md_gl_bond_mode_t;

// Which of the weak bonds of a representation are dashed (MD_GL_REP_WEAK_BONDS), each in the style of its kind (BOND
// DASHES). Solid ones are plain cylinders with flat ends, of the radius of the sticks.
typedef enum {
    MD_GL_DASHES_BY_KIND,   // Those which are not covalent: coordinate bonds and the interactions
    MD_GL_DASHES_NONE,      // None
    MD_GL_DASHES_ALL,       // All, covalent ones too (and elastic and metallic), in a style of their own
} md_gl_dashes_t;

// COPIES. The copies of the molecule a draw op shows (the periodic images of a cell, the copies of an assembly), drawn
// by instancing: each draw of the op covers all of them, whatever their number. Copy i is the molecule moved by
// transforms[i]. A transform is rigid: a rotation, or a rotation and a reflection (a mirror image, determinant -1), and
// a translation. It is not scaled: a scale is not applied to the radii and thicknesses of the representations.
// Each copy is culled against the view on the CPU with the box of the positions of what the op shows (of the molecule,
// or of its subset, as set on it or derived): a copy out of view costs nothing on the GPU. Of the backbone
// representations, each chain of each copy is culled and gets its level of detail.
// What a copy draws picks as the same elements (md_gl_picking_offset_t) as the molecule itself would.
typedef struct md_gl_copies_t {
    const float* transforms;        // [count] Column major float[4][4]
    const float* prev_transforms;   // [count] (optional) As of the previous frame, for the velocities: a copy which
                                    // moved shows as moving. NULL: each as in transforms, standing still
    uint32_t     count;             // 0: once, as it is (transforms are then not read)
} md_gl_copies_t;

typedef struct md_gl_draw_op_t {
    md_gl_rep_type_t type;

    union {
        struct {
            float radius_scale;
        } space_fill;

        struct {
            float radius;
			md_gl_bond_mode_t color_mode;
            float sharpness; // 0.0 = fully smooth, 1.0 = fully sharp
			uint32_t uniform_color; // Used if color_mode is MD_GL_BOND_MODE_UNIFORM
            bool bond_orders;       // Show the orders of the bonds (md_gl_mol_set_bond_orders)
            bool chain_gaps;        // Show the gaps of the chains (md_gl_mol_set_chain_gaps)
            bool elastic_bonds;     // Show the elastic bonds (MD_BOND_KIND_ELASTIC), which are left out otherwise
            bool solid_coordinate_bonds; // Draw the coordinate bonds (MD_BOND_KIND_COORDINATE) as sticks, not dashed
        } licorice;

        struct {
            float ball_scale;
            float stick_radius;
            md_gl_bond_mode_t color_mode;
            float sharpness;
            uint32_t uniform_color; // Used if color_mode is MD_GL_BOND_MODE_UNIFORM
            bool bond_orders;       // Show the orders of the bonds (md_gl_mol_set_bond_orders)
            bool chain_gaps;        // Show the gaps of the chains (md_gl_mol_set_chain_gaps)
            bool elastic_bonds;     // Show the elastic bonds (MD_BOND_KIND_ELASTIC), which are left out otherwise
            bool solid_coordinate_bonds; // Draw the coordinate bonds (MD_BOND_KIND_COORDINATE) as sticks, not dashed
        } ball_and_stick;

        struct {
            float width_scale;
            float thickness_scale;
            bool  chain_gaps;       // Show the gaps of the chains (md_gl_mol_set_chain_gaps)
            bool  cross_links;      // Show the cross-links of the strands, as disulfides (md_gl_mol_set_cross_links)
        } ribbons;

        struct {
            float coil_scale;
            float sheet_scale;
            float helix_scale;
            bool  chain_gaps;       // Show the gaps of the chains (md_gl_mol_set_chain_gaps)
            bool  cross_links;      // Show the cross-links of the strands, as disulfides (md_gl_mol_set_cross_links)
        } cartoon;

        // Dashed cylinders between the atoms, each in the style of its kind (BOND DASHES), relative to the radius. As
        // every dashed line of md_gl (the partners of delocalized bonds, the gaps of chains), they are given by the
        // lengths of their dashes and of the gaps between them, not by a number of dashes: a bond has as many flat ended
        // dashes as come closest to the lengths, at least two, the first starting at the sphere of its first atom and
        // the last ending at that of the second, the dashes and gaps stretched or shrunk alike to fit. No dash is cut
        // off at an end, and the pattern looks the same on a bond of any length.
        // They pick as the sticks of a licorice do (md_gl_picking_offset_t): the middle half of weak bond i as the bond,
        // picking_base + i, the quarters at its ends as its atoms. A weak bond is a bond of the representation, not of
        // the molecule, so it is not in the range of those (bond_base): the caller reserves one of its own for the weak
        // bonds of each representation, an index per bond. UINT32_MAX for none: all of a weak bond picks as its atoms.
        struct {
            float radius;           // Ångström, of the sticks the dashes are relative to, scaled by the weight of each bond
            md_gl_dashes_t dashes;  // Which are dashed
            float end_radius;       // Ångström, of the spheres at the atoms the dashes start from: the joints of a
            float end_radius_scale; // licorice (end_radius), the balls of a ball and stick (end_radius_scale, of the
                                    // radii of the atoms as space_fill radius_scale), whichever is larger; 0 for none
            md_gl_bond_mode_t color_mode;
            float sharpness;
            uint32_t uniform_color; // Used if color_mode is MD_GL_BOND_MODE_UNIFORM
            uint32_t picking_base;  // What the middle of weak bond i picks as: picking_base + i. UINT32_MAX for none
        } weak_bonds;

        struct {
            float radius_scale;     // Of the profiles at the control points
            float band_scale;       // Of the radius of the profiles with flat sides (bands), on top of radius_scale: their
                                    // thickness, the flat sides keep their length. 0 or less is taken as 1
        } tubes;

        struct {
            float radius;           // Ångström, of the rim: half the thickness of the slab, and how far out of its corners it reaches
            float plate;            // The half thickness of the plate within the rim, as a fraction of the radius: 1 is flat
        } slabs;
    } args;

    md_gl_rep_t rep;
    md_gl_subset_t subset;                  // Zero: all of the molecule. Of the molecule of rep (SUBSETS)
    md_gl_copies_t copies;                  // Zero: drawn once, as it is. Must outlive md_gl_draw
} md_gl_draw_op_t;

// Picking offsets: each renderable element writes base + its own index to the picking target, so the caller
// reserves one disjoint range per kind. Atoms (spacefill, the ends of bonds) write their atom index, bonds their bond
// index: the middle half of a bond picks as the bond, the quarters at its ends (and the spheres there) as their atoms,
// however it is drawn (a stick, the sticks of its order, dashes). The backbone representations (cartoon, ribbons)
// write their protein backbone segment index (md_system_t::protein_backbone.segment). A cartoon is not made of atoms:
// it writes the segment it stems from, never an atom of it. A tube writes the index of its control point among those
// of all tubes (md_gl_mol_set_tubes) as a backbone, a slab its index (md_gl_mol_set_slabs) as a ring. A weak bond is
// not a bond of the molecule: its middle writes the index of its own (md_gl_draw_op_t weak_bonds picking_base), its
// ends their atoms.
// The circle of an aromatic ring writes the index of the ring in md_system_t::ring (all of its rings, so the range
// is md_ring_data_count(&sys->ring) long, of which only the aromatic ones are drawn). The gap of a chain
// (md_gl_mol_set_chain_gaps) writes the index of the residue before its break (a range of the system's residue
// count, of which only those with MD_RESIDUE_FLAG_BREAK_AFTER are drawn). A cross-link of the cartoon and ribbons (a
// disulfide, md_gl_mol_set_cross_links) writes the index of its bond, as the bond does in licorice.
typedef struct md_gl_picking_offset_t {
    uint32_t atom_base;
    uint32_t bond_base;
    uint32_t backbone_base;
    uint32_t ring_base;
    uint32_t gap_base;
} md_gl_picking_offset_t;

typedef struct md_gl_draw_args_t {
    md_gl_shaders_t shaders;

    struct {
        size_t count;
        md_gl_draw_op_t* ops;
    } draw_operations;

    struct {
        // @NOTE: Matrices are column major float[4][4]
        const float* view_matrix;
        const float* proj_matrix;

        // [Optional] These fields are only used to compute screen space velocity
        const float* prev_view_matrix; 
        const float* prev_proj_matrix;
    } view_transform;

    md_gl_picking_offset_t picking_offset;

    // Only what the atoms with all of these flags show (md_gl_mol_set_atom_flags): an atom, a bond, ring or slab all of
    // whose atoms have them, a backbone segment whose control point has them. 0 for all. With a mask, the draws cover
    // only the parts of the molecule which hold such atoms, found on the CPU from the flags as last set: a pass of a
    // few marked atoms (a selection, a highlight) costs about as much as those atoms, not as the whole molecule.
    uint32_t atom_mask;
	float max_bond_length;	// Maximum bond length for rendering bonds, covalent and weak (in Ångström)
} md_gl_draw_args_t;

void md_gl_draw(const md_gl_draw_args_t* args);

#ifdef __cplusplus
}
#endif
