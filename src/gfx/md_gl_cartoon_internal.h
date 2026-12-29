#pragma once

// What the cartoon of the lipids and nucleic acids of a system is made of, which md_gl_mol.c draws. There is no GL in here.
//
//   LIPIDS          A sphere for each head, sized by its heavy atoms, or as two where it is split (md_gl_rep_t split_heads): the
//                   head group with its phosphate, and the backbone the tails hang off. A tube for each tail, from its head along
//                   its spine. The ring system of a sterol is a tube which is flat in the plane of its rings. A lipid whose heads
//                   and tails are not known is one sphere.
//   NUCLEIC ACIDS   After Lindow et al. (Interactive Visualization of RNA and DNA Structures, 2019): a flat band through the C4'
//                   which faces the bases, a slab for each ring of the sugar and the base, and a stick between these. The beads
//                   of a coarse grained base (Martini) are drawn as the rings of an ideal base where they are, without a sugar.
//
// All of it goes through points of its own, each a weighted sum of some atoms.

#include <md_gl.h>

#include <md_types.h>

#include <core/md_array.h>

struct md_system_t;
struct md_unitcell_t;

typedef struct md_gl_cartoon_tubes_t {
    md_array(uint32_t) offset;              // [tubes + 1] The control points of each
    md_array(md_gl_spline_point_t) point;
    md_array(float) radius;                 // Of each control point, as of md_gl_spline_set_tube
    md_array(float) flat;
} md_gl_cartoon_tubes_t;

typedef struct md_gl_cartoon_t {
    struct md_allocator_i* alloc;
    struct {
        uint32_t count;
        md_array(uint32_t) offset;          // [count + 1] The atoms of point i are atom[offset[i] .. offset[i + 1]]
        md_array(int32_t)  atom;
        md_array(float)    weight;          // Of each of these atoms. Those of a point sum to 1
        md_array(int32_t)  ref;             // The atom next to whose image the others are taken: one for all of a lipid or a
                                            // nucleotide, which keeps it whole across the periodic boundary
        md_array(uint32_t) source;          // The atom it has its color from
        md_array(uint32_t) pick;            // The head, tail or nucleotide of the system it is of, or the lipid (unknown)
        md_array(float)    radius;          // Of its sphere, 0 for none
        md_array(float)    split_radius;    // The same where heads are split
    } point;
    md_urange_t unknown;                    // The points of the lipids whose heads and tails are not known, one each. The heads of
                                            // the others are before them
    md_gl_cartoon_tubes_t tails;
    md_gl_cartoon_tubes_t bands;
    md_array(md_gl_polygon_t) slabs;        // The rings, and the sticks between the sugars and the bases. The id is the nucleotide
} md_gl_cartoon_t;

void md_gl_cartoon_init(md_gl_cartoon_t* cartoon, const struct md_system_t* sys, struct md_allocator_i* alloc);
void md_gl_cartoon_free(md_gl_cartoon_t* cartoon);

// Where its points are [point.count], of atoms at xyz in a cell (NULL: not periodic)
void md_gl_cartoon_place(md_float3_t* out, const md_gl_cartoon_t* cartoon, const md_float3_t* xyz, const struct md_unitcell_t* cell);
