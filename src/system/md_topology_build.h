#pragma once

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include <core/md_str.h>
#include <core/md_str_source.h>

struct md_atom_pair_t;

struct md_system_t;

#ifdef __cplusplus
extern "C" {
#endif

// A TOPOLOGY FROM ARRAYS
//
// What a system is made of, but not where it is: its atoms, their residues and the bonds between them, in one shape, and
// the two things done with it: building a system from it, and applying it to a system loaded from a structure file of
// the same atoms. A format without coordinates (an Amber prmtop, a CHARMM/NAMD PSF) is read into it, and a program which
// has its atoms in memory points it at its arrays. Nothing of it is kept: the system has copies.
//
// Only the number of atoms and what they are, by element or by name, is needed. The positions are a state's, as those of
// any system, which need not be a copy to infer from:
//
//     const md_topology_desc_t desc  = { .num_atoms = n, .atomic_number = z, .num_bonds = m, .bonds = bonds, .bonds_complete = true };
//     const md_system_state_t  state = { .num_atoms = n, .xyz = xyz, .frame = -1 };     // Angstrom
//     bool ok = md_topology_system_init(&sys, &desc) && md_system_infer(&sys, &state, NULL);

typedef struct md_topology_desc_t {
    const char* format;             // for the log, "Amber topology". NULL for none

    // The atoms: atomic_number or atom_name, or both. A source of strings is of nothing ({0}) or of one for each atom
    size_t num_atoms;
    const int64_t*  atomic_number;  // NULL for none, <= 0 for one not known: inferred from the name and the mass. One of no
                                    // mass is a virtual site, and without masses one given as 0 whose name does not tell
    md_str_source_t atom_name;      // none: the symbols of the elements
    md_str_source_t atom_type;      // force field types, or none
    const double*   mass;           // Da, NULL for none, which all of them 0 is as well: those of the elements
    const double*   charge;         // e, NULL for none

    // The residues, as many as have a name: none for a system without
    md_str_source_t res_name;
    const uint32_t* res_offset;     // [res_name.count + 1] The first atom of each, ascending from 0, and then num_atoms
    const int64_t*  res_number;     // [res_name.count] NULL: numbered from 1
    md_str_source_t res_chain;      // [res_name.count] the chain or segment of each residue, or none

    // The bonds, a pair of atoms each, in either order: a pair given again is one bond
    size_t num_bonds;
    const struct md_atom_pair_t* bonds;
    bool bonds_complete;            // They are all there are, none as well. False: inference finds the others by distance

    md_str_t title;
} md_topology_desc_t;

// The system from the topology, which is not inferred yet (md_system_infer). Bonds to virtual sites are left out (a site
// is tied to its atom by its construction). Atoms of which nothing but names is given get their types as those of a
// structure file do (md_system_infer_particle_types), beads included.
// Published: 'atom/charge' (e) and 'atom/mass' (Da) where the topology has them.
// False, and logged, when the topology does not hold together (a bond of an atom which is not there, names for another
// number of atoms, ...): the system is then as it was. Or when its atoms are of more types than a system can have: it is
// then empty.
bool md_topology_system_init(struct md_system_t* sys, const md_topology_desc_t* desc);

// Applies the topology to a loaded system of the same atoms in the same order: the atom count and every atom name
// (compared as structure files truncate them), which it has to have, must agree, and the residue boundaries where the
// residue counts do. The topology's bonds replace those the data gave (the user's are apart), every atom has its bonds
// given complete (md_atom_data_t::bonds_complete) or, without bonds_complete, none has, 'atom/charge' and 'atom/mass'
// are published, and a system which was inferred is inferred again (md_system_infer, from its reference state); one with
// nothing derived yet (as its loader left it) is not, its caller infers it. Nothing changes when they do not agree.
bool md_topology_system_supplement(struct md_system_t* sys, const md_topology_desc_t* desc, md_str_t filename);

#ifdef __cplusplus
}
#endif
