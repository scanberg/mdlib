#pragma once

// The cartoon of lipids and nucleic acids. That of a protein is the backbone of md_gl_mol_t: this is what goes along with it, for a
// representation which is given it (md_gl_rep_t cartoon).
//
//   LIPIDS          A sphere for each head, sized by its heavy atoms, or two where a representation asks for them (split_heads):
//                   the head group with its phosphate, and the backbone the tails hang off. A tube for each tail, from its head
//                   along its spine. The ring system of a sterol is a tube which is flat in the plane of its rings. A lipid
//                   whose heads and tails are not known is one sphere.
//   NUCLEIC ACIDS   After Lindow et al. (Interactive Visualization of RNA and DNA Structures, 2019): a flat band through the C4'
//                   which faces the bases, a slab for each ring of the sugar and the base, and a stick between these. The beads
//                   of a coarse grained base (Martini) are drawn as the rings of an ideal base where they are, without a sugar.
//
// All of it goes through points of its own, each a weighted sum of some atoms. It is made of a system once, and placed when its atoms
// move, which is only needed while it is shown:
//
//   md_gl_cartoon_t cartoon;
//   md_gl_cartoon_init(&cartoon, &sys, alloc);
//   md_gl_cartoon_set_xyz(&cartoon, state.xyz, &state.unitcell, NULL);
//   md_gl_cartoon_colors(&color, &cartoon, atom_colors, false);
//
//   md_gl_rep_t rep = { .type = MD_GL_REP_CARTOON, ..., .cartoon = { .shapes = &cartoon, .color = color, .scale = 1, .band = 1, .rim = 1 } };

#include <md_gl.h>

struct md_system_t;
struct md_unitcell_t;

#ifdef __cplusplus
extern "C" {
#endif

// What a point is of
typedef enum md_gl_cartoon_kind_t {
    MD_GL_CARTOON_LIPID_HEAD = 0,       // A head which does not split
    MD_GL_CARTOON_LIPID_SPLIT_HEAD,     // All of one which does, which is shown as this
    MD_GL_CARTOON_LIPID_HEAD_GROUP,     // or as these two (split_heads)
    MD_GL_CARTOON_LIPID_BACKBONE,
    MD_GL_CARTOON_LIPID_TAIL,
    MD_GL_CARTOON_STEROL,
    MD_GL_CARTOON_NUCLEIC_BACKBONE,
    MD_GL_CARTOON_NUCLEIC_SUGAR,
    MD_GL_CARTOON_NUCLEIC_BASE,
    MD_GL_CARTOON_KIND_COUNT,
} md_gl_cartoon_kind_t;

typedef struct md_gl_cartoon_t {
    struct md_allocator_i* alloc;
    uint32_t sphere_count;              // Points with a sphere
    uint32_t split_head_count;          // Heads which split

    struct {
        uint32_t  count;
        uint32_t* offset;               // [count + 1] The atoms of point i are atom[offset[i] .. offset[i + 1]]
        int32_t*  atom;
        float*    weight;               // Of each of these atoms. Those of a point sum to 1
        int32_t*  ref;                  // [count] The atom next to whose image the others are taken: one for all of a lipid or a
                                        // nucleotide, which keeps it whole across the periodic boundary
        int32_t*  color_atom;           // [count] The atom whose color it has
        float*    radius;               // [count] Of its sphere, 0 for none
        uint8_t*  kind;                 // [count] md_gl_cartoon_kind_t
    } point;

    struct {
        uint32_t  count;
        uint32_t* offset;               // [count + 1] The control points of tube t are point[offset[t] .. offset[t + 1]]
        md_gl_spline_point_t* point;
        float*    radius;               // Of each control point, as of md_gl_spline_set_tube
        float*    flat;
    } tube;

    struct {
        uint32_t  count;
        md_gl_polygon_t* polygon;       // [count] A ring, or a stick between two points
    } slab;

    // The same on the GPU, from the first md_gl_cartoon_set_xyz on
    md_gl_points_t points;
    md_gl_spline_t tubes;
    md_gl_index_t  slabs;
} md_gl_cartoon_t;

// Of the lipids and nucleic acids of a system, once these are inferred. Without either it is empty, and can be used all the same.
// Takes no GL: on any thread
void md_gl_cartoon_init(md_gl_cartoon_t* cartoon, const struct md_system_t* sys, struct md_allocator_i* alloc);
void md_gl_cartoon_free(md_gl_cartoon_t* cartoon);

// Where its points are, of atoms at xyz in a cell (NULL: not periodic). Writes at most cap, returns the number written. Takes no GL
size_t md_gl_cartoon_points(md_float3_t* out, size_t cap, const md_gl_cartoon_t* cartoon, const md_float3_t* xyz, const struct md_unitcell_t* cell);

// The atoms moved, with velocities as of md_gl_points_set_xyz
void md_gl_cartoon_set_xyz  (md_gl_cartoon_t* cartoon, const md_float3_t* xyz, const struct md_unitcell_t* cell, const float pbc_ext[3]);
// The flags of the atoms: a point has those of all of its atoms
void md_gl_cartoon_set_flags(md_gl_cartoon_t* cartoon, const uint8_t* atom_flags);

// The colors for a representation, from those of the atoms (RGBA8). A point is shown when any of its atoms is, of an alpha other
// than 0. Returns whether any is
bool md_gl_cartoon_colors(md_gl_buffer_t* color, const md_gl_cartoon_t* cartoon, const uint32_t* atom_colors, bool split_heads);

// What it picks as (md_gl_rep_t pick.cartoon): its points, then the control points of its tubes, then its slabs. How many these are,
// and the point one of them stands for, UINT32_MAX for none
uint32_t md_gl_cartoon_pick_count(const md_gl_cartoon_t* cartoon);
uint32_t md_gl_cartoon_pick_point(const md_gl_cartoon_t* cartoon, uint32_t idx);

#ifdef __cplusplus
}
#endif
