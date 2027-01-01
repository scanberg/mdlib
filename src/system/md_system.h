#pragma once

#include <stdint.h>
#include <stdbool.h>

#include <md_types.h>
#include <md_ring.h>
#include <md_fragment.h>

#include <md_atom.h>
#include <md_hierarchy.h>
#include <md_backbone.h>
#include <md_lipid.h>
#include <md_bond.h>
#include <md_assembly.h>
#include <md_group.h>
#include <md_system_state.h>

// @NOTE: do NOT add <math.h> to this header. simde-math.h keys off HUGE_VAL to detect "a math header
// was already included", and when that fires under C++ it assumes the header was <cmath> and starts
// emitting std::trunc. On glibc that is harmless (math.h defines an isnan MACRO, which simde checks
// for first) and on gcc/clang __has_builtin wins before it matters - but MSVC has neither, so any
// C++ translation unit that reaches simde through this header fails with "trunc is not a member of
// std". md_system.h is included nearly everywhere, so it is the worst possible place to trip that.

// This represents the persistent portion (topology) of a system which does not change over time, such as the particle types, bonds, residues, etc.
// It may of course be modified through some special operations, though it is not expected to change frequently.
typedef struct md_system_t {
    // ALLOCATORS. What the data gives, the CORE of the system (md_system_fields.h: the atoms, their types, the residues,
    // the instances, the assemblies, the bonds given), is allocated with alloc, which may be an arena: the core is there
    // as long as the system. What inference writes, the DERIVED (the bonds, the molecules, the rings, the chemistry, the
    // fragments, ...), and the reference state are in derived_arena, the system's own: md_system_infer infers into a
    // new arena and destroys the one before, so the derived is replaced whole and the system holds one copy of it,
    // however often it is inferred. NULL until something of the derived is written (md_system_derived_alloc); destroyed
    // with the system. Its pages come from where alloc takes its own: the backing of alloc when that is an arena of
    // md_arena_allocator_create (the heap, for one over the heap: the pages of an inference replaced are given back),
    // else alloc itself (an arena of the OS, md_vm_arena_create, which keeps them until it is reset). A system of the
    // former needs md_system_free to give the derived back; one of the latter is gone with its arena. Whatever it is
    // allows another thread, for an inference in the background (md_system_infer_prepare).
    md_allocator_i*             alloc;
    md_allocator_i*             derived_arena;

    // TOPOLOGY VERSION. Changes whenever the topology does: the atoms, their types (what the particles are), their
    // flags, the residues, the instances, the parts and their types, the bonds, and what is derived from them (rings,
    // molecules and their types, backbones, the perceived chemistry). The properties of the particle types (mass, radius, color) are not topology.
    //
    // A consumer which keeps something derived from the topology (a query, a lookup, a classification) stores the
    // version it was built from and rebuilds when it differs. Versions come from one counter shared by every system and
    // are never handed out twice, so a system freed and loaded anew has a version no consumer has seen. Compare for
    // equality only: it is not a count of changes. 0 is a system no mdlib function has built.
    //
    // Every mdlib function which changes the topology bumps it: md_system_reset (and so every loader),
    // md_system_infer and the md_system_infer_* functions, md_chem_perceive, md_system_bond_insert and
    // md_system_bond_remove, md_itp_system_supplement. Code which changes the arrays by hand calls
    // md_system_topology_changed afterwards.
    uint64_t                    topology_version;

    // The state from which the derived topology below (bonds, rings, molecules, backbones) was
    // inferred. Written by md_system_infer as part of performing the inference, so it is by
    // construction the input which produced that topology and cannot go stale.
    //
    // RULE: only inference and load time completion read this. Every other operation takes the
    // state it works on as an explicit parameter. Reaching for sys->reference to avoid threading
    // a state through is how the previous coupling arose.
    md_system_state_t           reference;

    md_atom_data_t              atom;
    md_residue_data_t           residue;
    md_instance_data_t          instance;           // What the data gives, the input of inference, see md_instance_data_t
    md_chain_data_t             chain;              // The instances by the chain id the data gives them, see md_chain_data_t
    md_part_data_t              part;               // Strands, glycan trees, ligands, ions, waters, see md_part_data_t

    md_protein_backbone_data_t  protein_backbone;
    md_nucleic_backbone_data_t  nucleic_backbone;
    md_lipid_data_t             lipid;              // The heads and tails of the lipids, see md_lipid_data_t
    
    // Of the core, what md_system_infer makes the bonds from, with those it infers between the atoms whose bonds are not
    // given complete (md_atom_data_t::bonds_complete, md_bond_merge): the bonds the data gives (a topology, the CONECT
    // records of a PDB file), written by the loaders and the supplements, and the user's edits of them, few
    // (md_system_bond_insert, md_system_bond_remove, md_system_bond_restore): a bond added, or one removed
    // (MD_BOND_FLAG_INACTIVE), which takes away the bond the data gives or inference finds of its pair and range, as
    // neither is certain. Apart, as they change apart: an edit leaves the data's as they were given. Lists, without
    // ranges or connectivity (md_bond_list_t); md_system_bond_find and the iterators are of bond.
    md_bond_list_t              given_bond;
    md_bond_list_t              bond_edit;
    // The bonds, inferred (md_system_infer): those given, and those found between the atoms whose bonds are not given
    // complete; the bond graph, then the interactions (md_bond_data_t), with their connectivity and the orders the
    // chemistry perceives. Empty until inferred.
    md_bond_data_t              bond;
    
    md_ring_data_t              ring;               // Rings formed by persistent bonds: 3 to 7 ordered atoms and their flags
    md_molecule_data_t          molecule;           // The molecules: connected by persistent bonds, within residues and along polymer chains (md_molecule_t)
    md_fragment_data_t          fragment;           // What the molecules are made of: ring systems, functional groups, backbones (md_fragment.h)

    md_assembly_data_t          assembly;           // The biological assemblies of a deposited structure, see md_assembly_data_t
    md_group_data_t             group;              // Named sets of atoms the data gives (GROMACS index groups), see md_group_data_t
    
    // ONE table, holding everything this system carries that is not one of the fields above.
    //
    // Whether a quantity varies over the trajectory is a FLAG on the attribute
    // (MD_ATTRIBUTE_FLAG_TEMPORAL), not a separate table, because a single producer emits both
    // kinds into one namespace: a script yields temporal series AND distributions, and both are
    // "script/...". Splitting by kind would cut a group in half and make enumerating or removing
    // that namespace two operations on two containers.
    //
    // "What varies over time in this dataset" is an md_attributes_iter over a prefix, testing the
    // temporal bit.
    md_attributes_t             attributes;

    // The non-bonded force field (md_nonbonded.h), when the system was loaded with one (a tpr): particle types,
    // charges, pair parameters, exclusions and how the simulation cut the interactions off. NULL otherwise.
    struct md_nb_forcefield_t*  nonbonded;

    md_str_t                    description;
} md_system_t;

// The arena of the system's DERIVED arrays and its reference state (md_system_t, ALLOCATORS), created when it has none
md_allocator_i* md_system_derived_alloc(md_system_t* sys);

#ifdef __cplusplus
extern "C" {
#endif

// Records that the topology of the system changed: gives it a new topology_version, which it returns
uint64_t md_system_topology_changed(md_system_t* sys);

// ASSEMBLIES (md_assembly_data_t). Sets the assemblies of the system from the rows of a file and its operators: the
// rows of an assembly id are merged into its groups in canonical form, the instances of each operator the union of those
// of the rows which name it, and the operators with the same instances one group. The assemblies are in the order their
// ids first appear, an assembly's groups in the order of their first operator, and the operators of a group in the order
// they first appear. Instances out of range are left out; a row without instances or operators adds nothing.
// oper_id: the id of each operator, or none ({0}), which numbers them from 1.
// An operator which is not rigid is logged, and kept. Replaces the previous assemblies; false (and none) on bad input.
bool md_system_assemblies_init(md_system_t* sys, const md_assembly_gen_t* gen, size_t gen_count, const md_float4x4_t* oper_transform, md_str_source_t oper_id, size_t oper_count);

// GROUPS (md_group_data_t)

// Adds a group of atoms, a copy of atoms, of an origin, after the groups there are, and returns its index. A group of
// the same name, atoms and origin is not added again: its index is returned (a user's group is never one of the data's,
// nor the other way round). A group gains roles from md_system_group_set_role alone. Atoms past the system's are left
// out. A group added gives the groups a new version (md_group_data_t::version); the topology's is left as it is.
size_t md_system_group_add(md_system_t* sys, md_str_t name, md_bitset_t atoms, md_group_origin_t origin);

// Sets the groups of a role, in its order, replacing what it had: indices of groups, which gain the role (the bit of
// their roles) while those it had before and not now lose it. The only writer of the roles and their order. A role is
// of the data: an index of a user's group is left out, as one out of range is. Gives the groups a new version.
void md_system_group_set_role(md_system_t* sys, md_group_role_t role, const uint32_t* group_idx, size_t count);

// The user's groups changed: false (logged), and nothing changed, for an index out of range or of a group of the data.
// Each gives the groups a new version. Removing a group moves those after it one index down, in the order they were.
bool md_system_group_set_atoms(md_system_t* sys, size_t group_idx, md_bitset_t atoms);   // A copy; atoms past the system's left out
bool md_system_group_rename(md_system_t* sys, size_t group_idx, md_str_t name);
bool md_system_group_remove(md_system_t* sys, size_t group_idx);


// RESIDUES (md_residue_data_t)

static inline size_t md_system_residue_count(const md_system_t* sys) {
    MD_ASSERT(sys);
    return sys->residue.count;
}

static inline md_str_t md_system_residue_name(const md_system_t* sys, size_t res_idx) {
    MD_ASSERT(sys);
    if (sys->residue.name && res_idx < sys->residue.count) return MD_NAME8_STR(sys->residue.name[res_idx]);
    return MD_STR_LIT("");
}

static inline md_sequence_id_t md_system_residue_seq_id(const md_system_t* sys, size_t res_idx) {
    MD_ASSERT(sys);
    return (sys->residue.seq_id && res_idx < sys->residue.count) ? sys->residue.seq_id[res_idx] : 0;
}

static inline md_urange_t md_system_residue_atom_range(const md_system_t* sys, size_t res_idx) {
    MD_ASSERT(sys);
    md_urange_t range = {0, 0};
    if (sys->residue.atom_offset && res_idx < sys->residue.count) {
        range.beg = sys->residue.atom_offset[res_idx];
        range.end = sys->residue.atom_offset[res_idx + 1];
    }
    return range;
}

static inline size_t md_system_residue_atom_count(const md_system_t* sys, size_t res_idx) {
    const md_urange_t range = md_system_residue_atom_range(sys, res_idx);
    return range.end - range.beg;
}

static inline md_residue_flags_t md_system_residue_flags(const md_system_t* sys, size_t res_idx) {
    MD_ASSERT(sys);
    return (sys->residue.flags && res_idx < sys->residue.count) ? sys->residue.flags[res_idx] : MD_RESIDUE_FLAG_NONE;
}

// The kind of the residue: that of its type (md_residue_type_data_t). OTHER for a residue of no type yet (one never
// classified, before md_system_infer_residue_types)
static inline md_residue_kind_t md_system_residue_kind(const md_system_t* sys, size_t res_idx) {
    MD_ASSERT(sys);
    if (!sys->residue.type_idx || res_idx >= sys->residue.count || res_idx >= md_array_size(sys->residue.type_idx)) return MD_RESIDUE_KIND_OTHER;
    const md_residue_type_idx_t t = sys->residue.type_idx[res_idx];
    return (t >= 0 && (size_t)t < sys->residue.type.count) ? sys->residue.type.kind[t] : MD_RESIDUE_KIND_OTHER;
}

// The residue of the atom, -1 for an atom in none
static inline md_residue_idx_t md_system_residue_find_by_atom_idx(const md_system_t* sys, size_t atom_idx) {
    MD_ASSERT(sys);
    return (md_residue_idx_t)md_offset_range_find(sys->residue.atom_offset, sys->residue.count, atom_idx);
}

// The type of the residue, -1 for one of none yet
static inline md_residue_type_idx_t md_system_residue_type_idx(const md_system_t* sys, size_t res_idx) {
    MD_ASSERT(sys);
    return (sys->residue.type_idx && res_idx < sys->residue.count && res_idx < md_array_size(sys->residue.type_idx)) ? sys->residue.type_idx[res_idx] : -1;
}

// PART TYPES (md_part_type_data_t)

static inline size_t md_system_part_type_count(const md_system_t* sys) {
    MD_ASSERT(sys);
    return sys->part.type.count;
}

// The part type of the id, -1 for none
static inline md_part_type_idx_t md_system_part_type_find_by_id(const md_system_t* sys, md_str_t id) {
    MD_ASSERT(sys);
    if (sys->part.type.id) {
        for (size_t i = 0; i < sys->part.type.count; ++i) {
            if (md_str_eq(MD_NAME8_STR(sys->part.type.id[i]), id)) return (md_part_type_idx_t)i;
        }
    }
    return -1;
}

static inline md_str_t md_system_part_type_id(const md_system_t* sys, size_t type_idx) {
    MD_ASSERT(sys);
    if (sys->part.type.id && type_idx < sys->part.type.count) return MD_NAME8_STR(sys->part.type.id[type_idx]);
    return MD_STR_LIT("");
}

static inline md_str_t md_system_part_type_description(const md_system_t* sys, size_t type_idx) {
    MD_ASSERT(sys);
    if (sys->part.type.description && type_idx < sys->part.type.count) return sys->part.type.description[type_idx];
    return MD_STR_LIT("");
}

static inline md_part_type_flags_t md_system_part_type_flags(const md_system_t* sys, size_t type_idx) {
    MD_ASSERT(sys);
    return (sys->part.type.flags && type_idx < sys->part.type.count) ? sys->part.type.flags[type_idx] : MD_PART_TYPE_FLAG_NONE;
}

static inline md_part_kind_t md_system_part_type_kind(const md_system_t* sys, size_t type_idx) {
    return md_part_type_flags_kind(md_system_part_type_flags(sys, type_idx));
}

// INSTANCES (md_instance_data_t)

static inline size_t md_system_instance_count(const md_system_t* sys) {
    MD_ASSERT(sys);
    return sys->instance.count;
}

static inline md_urange_t md_system_instance_residue_range(const md_system_t* sys, size_t inst_idx) {
    MD_ASSERT(sys);
    md_urange_t range = {0, 0};
    if (sys->instance.res_offset && inst_idx < sys->instance.count) {
        range.beg = sys->instance.res_offset[inst_idx];
        range.end = sys->instance.res_offset[inst_idx + 1];
    }
    return range;
}

static inline size_t md_system_instance_residue_count(const md_system_t* sys, size_t inst_idx) {
    const md_urange_t range = md_system_instance_residue_range(sys, inst_idx);
    return range.end - range.beg;
}

// The atoms of the instance: one range, as its residues are consecutive
static inline md_urange_t md_system_instance_atom_range(const md_system_t* sys, size_t inst_idx) {
    const md_urange_t res = md_system_instance_residue_range(sys, inst_idx);
    md_urange_t range = {0, 0};
    if (res.beg < res.end) {
        range.beg = md_system_residue_atom_range(sys, res.beg).beg;
        range.end = md_system_residue_atom_range(sys, res.end - 1).end;
    }
    return range;
}

static inline size_t md_system_instance_atom_count(const md_system_t* sys, size_t inst_idx) {
    const md_urange_t range = md_system_instance_atom_range(sys, inst_idx);
    return range.end - range.beg;
}

static inline md_str_t md_system_instance_id(const md_system_t* sys, size_t inst_idx) {
    MD_ASSERT(sys);
    if (sys->instance.id && inst_idx < sys->instance.count) return MD_NAME8_STR(sys->instance.id[inst_idx]);
    return MD_STR_LIT("");
}

static inline md_str_t md_system_instance_auth_id(const md_system_t* sys, size_t inst_idx) {
    MD_ASSERT(sys);
    if (sys->instance.auth_id && inst_idx < sys->instance.count) return MD_NAME8_STR(sys->instance.auth_id[inst_idx]);
    return MD_STR_LIT("");
}

// The part type the data gives the instance (an mmCIF entity), -1 for none
static inline md_part_type_idx_t md_system_instance_part_type_idx(const md_system_t* sys, size_t inst_idx) {
    MD_ASSERT(sys);
    return (sys->instance.part_type_idx && inst_idx < sys->instance.count) ? sys->instance.part_type_idx[inst_idx] : -1;
}

// The molecule type the data gives the instance (a molecule type of a topology), -1 for none
static inline md_molecule_type_idx_t md_system_instance_molecule_type_idx(const md_system_t* sys, size_t inst_idx) {
    MD_ASSERT(sys);
    return (sys->instance.mol_type_idx && inst_idx < sys->instance.count) ? sys->instance.mol_type_idx[inst_idx] : -1;
}

// The instance of the residue, -1 for none
static inline md_instance_idx_t md_system_instance_find_by_residue_idx(const md_system_t* sys, size_t res_idx) {
    MD_ASSERT(sys);
    return (md_instance_idx_t)md_offset_range_find(sys->instance.res_offset, sys->instance.count, res_idx);
}

// The instance of the atom, -1 for none
static inline md_instance_idx_t md_system_instance_find_by_atom_idx(const md_system_t* sys, size_t atom_idx) {
    const md_residue_idx_t res_idx = md_system_residue_find_by_atom_idx(sys, atom_idx);
    return res_idx >= 0 ? md_system_instance_find_by_residue_idx(sys, (size_t)res_idx) : -1;
}

// SYSTEM
// System level convenience accessors

static inline size_t md_system_atom_count(const md_system_t* sys) {
    MD_ASSERT(sys);
    return md_atom_count(&sys->atom);
}

static inline md_atom_flags_t md_system_atom_flags(const md_system_t* sys, size_t atom_idx) {
    MD_ASSERT(sys);
    return md_atom_flags(&sys->atom, atom_idx);
}

static inline md_particle_kind_t md_system_atom_particle_kind(const md_system_t* sys, size_t atom_idx) {
    MD_ASSERT(sys);
    return md_atom_particle_kind(&sys->atom, atom_idx);
}

static inline size_t md_system_particle_type_count(const md_system_t* sys) {
    MD_ASSERT(sys);
    return md_particle_type_count(&sys->atom.type);
}

static inline md_particle_type_flags_t md_system_particle_type_flags(const md_system_t* sys, size_t type_idx) {
    MD_ASSERT(sys);
    return md_particle_type_flags(&sys->atom.type, type_idx);
}

// A system is coarse grained when any of its particles is a bead
static inline bool md_system_is_coarse_grained(const md_system_t* sys) {
    MD_ASSERT(sys);
    for (size_t i = 0; i < sys->atom.type.count; ++i) {
        if (md_particle_type_particle_kind(&sys->atom.type, i) == MD_PARTICLE_BEAD) return true;
    }
    return false;
}

// The bonds of the bond graph. The persistent interactions come after them (md_bond_data_t).
static inline size_t md_system_bond_count(const md_system_t* sys) {
    MD_ASSERT(sys);
    return sys->bond.count;
}

static inline size_t md_system_chain_count(const md_system_t* sys) {
    MD_ASSERT(sys);
    return sys->chain.count;
}

// The author's identifier of the chain
static inline md_str_t md_system_chain_id(const md_system_t* sys, size_t chain_idx) {
    MD_ASSERT(sys);
    md_str_t id = MD_STR_INIT("");
    if (sys->chain.id && chain_idx < sys->chain.count) {
        id = MD_NAME8_STR(sys->chain.id[chain_idx]);
    }
    return id;
}

// The runs of consecutive residues of the chain, ascending: [beg, end)
static inline const md_urange_t* md_system_chain_run_beg(const md_system_t* sys, size_t chain_idx) {
    MD_ASSERT(sys);
    return (sys->chain.run && chain_idx < sys->chain.count) ? sys->chain.run + sys->chain.run_offset[chain_idx] : NULL;
}

static inline const md_urange_t* md_system_chain_run_end(const md_system_t* sys, size_t chain_idx) {
    MD_ASSERT(sys);
    return (sys->chain.run && chain_idx < sys->chain.count) ? sys->chain.run + sys->chain.run_offset[chain_idx + 1] : NULL;
}

// The atoms of a run of residues
static inline md_urange_t md_system_chain_run_atom_range(const md_system_t* sys, md_urange_t run) {
    MD_ASSERT(sys);
    md_urange_t r = {0, 0};
    if (sys->residue.atom_offset && run.beg < run.end && run.end <= sys->residue.count) {
        r.beg = sys->residue.atom_offset[run.beg];
        r.end = sys->residue.atom_offset[run.end];
    }
    return r;
}

// The chain of the residue, -1 for a residue in none
static inline md_chain_idx_t md_system_chain_find_by_residue_idx(const md_system_t* sys, size_t res_idx) {
    MD_ASSERT(sys);
    return (sys->chain.res_chain && res_idx < sys->residue.count) ? sys->chain.res_chain[res_idx] : -1;
}

// The chain of the atom, -1 for an atom in none
static inline md_chain_idx_t md_system_chain_find_by_atom_idx(const md_system_t* sys, size_t atom_idx) {
    MD_ASSERT(sys);
    const md_residue_idx_t res_idx = md_system_residue_find_by_atom_idx(sys, atom_idx);
    return res_idx >= 0 ? md_system_chain_find_by_residue_idx(sys, (size_t)res_idx) : -1;
}

// The atoms of the chain: the atom ranges of its runs. Mostly one, as a chain is mostly one strand, but the ligands and
// waters a file files under a chain id come after all of the polymers, and they are of the chain too.
static inline size_t md_system_chain_atom_count(const md_system_t* sys, size_t chain_idx) {
    MD_ASSERT(sys);
    size_t n = 0;
    const md_urange_t* end = md_system_chain_run_end(sys, chain_idx);
    for (const md_urange_t* it = md_system_chain_run_beg(sys, chain_idx); it && it < end; ++it) {
        const md_urange_t r = md_system_chain_run_atom_range(sys, *it);
        n += r.end - r.beg;
    }
    return n;
}

static inline size_t md_system_part_count(const md_system_t* sys) {
    MD_ASSERT(sys);
    return sys->part.count;
}

// The residues of the part
static inline md_urange_t md_system_part_residue_range(const md_system_t* sys, size_t part_idx) {
    MD_ASSERT(sys);
    md_urange_t r = {0, 0};
    if (sys->part.res_offset && part_idx < sys->part.count) {
        r.beg = sys->part.res_offset[part_idx];
        r.end = sys->part.res_offset[part_idx + 1];
    }
    return r;
}

// The atoms of the part: one range, as its residues are consecutive
static inline md_urange_t md_system_part_atom_range(const md_system_t* sys, size_t part_idx) {
    MD_ASSERT(sys);
    const md_urange_t residues = md_system_part_residue_range(sys, part_idx);
    md_urange_t r = {0, 0};
    if (residues.beg < residues.end && sys->residue.atom_offset && residues.end <= sys->residue.count) {
        r.beg = sys->residue.atom_offset[residues.beg];
        r.end = sys->residue.atom_offset[residues.end];
    }
    return r;
}

// The part of the residue, -1 for none (a system whose parts were not inferred)
static inline md_part_idx_t md_system_part_find_by_residue_idx(const md_system_t* sys, size_t res_idx) {
    MD_ASSERT(sys);
    return (md_part_idx_t)md_offset_range_find(sys->part.res_offset, sys->part.count, res_idx);
}

// The part of the atom, -1 for an atom in none
static inline md_part_idx_t md_system_part_find_by_atom_idx(const md_system_t* sys, size_t atom_idx) {
    MD_ASSERT(sys);
    const md_residue_idx_t res_idx = md_system_residue_find_by_atom_idx(sys, atom_idx);
    return res_idx >= 0 ? md_system_part_find_by_residue_idx(sys, (size_t)res_idx) : -1;
}

// The type of the part, -1 for none
static inline md_part_type_idx_t md_system_part_type_idx(const md_system_t* sys, size_t part_idx) {
    MD_ASSERT(sys);
    return (sys->part.type_idx && part_idx < sys->part.count) ? sys->part.type_idx[part_idx] : -1;
}

// What the part is, the kind of its type: MD_PART_KIND_UNKNOWN when it has none
static inline md_part_kind_t md_system_part_kind(const md_system_t* sys, size_t part_idx) {
    const md_part_type_idx_t type_idx = md_system_part_type_idx(sys, part_idx);
    return type_idx >= 0 ? md_system_part_type_kind(sys, (size_t)type_idx) : MD_PART_KIND_UNKNOWN;
}

// The strands of the polymers (md_part_data_t::strand): each is one or more consecutive parts, its segments, joined over
// the breaks of the chain
static inline size_t md_system_strand_count(const md_system_t* sys) {
    MD_ASSERT(sys);
    return sys->part.strand_count;
}

// The strand the part is a segment of, as polymer[i] counts them, -1 for a part which is none
static inline int32_t md_system_part_strand(const md_system_t* sys, size_t part_idx) {
    MD_ASSERT(sys);
    return (sys->part.strand && part_idx < sys->part.count) ? sys->part.strand[part_idx] : -1;
}

static inline size_t md_system_molecule_count(const md_system_t* sys) {
    MD_ASSERT(sys);
    return sys->molecule.count;
}

// The molecule of the atom, -1 when the molecules have not been inferred (md_molecule_infer). The atoms
// of a molecule need not be consecutive: it is found by the atom's slot (md_molecule_data_t), or compact by the atom.
static inline md_molecule_idx_t md_system_molecule_find_by_atom_idx(const md_system_t* sys, size_t atom_idx) {
    MD_ASSERT(sys);
    const md_molecule_data_t* st = &sys->molecule;
    if (!st->offset || atom_idx >= sys->atom.count) return -1;
    if (md_molecule_data_compact(st)) return (md_molecule_idx_t)md_offset_range_find(st->offset, st->count, atom_idx);
    if (!st->atom_slot) return -1;
    return (md_molecule_idx_t)md_offset_range_find(st->offset, st->count, (size_t)st->atom_slot[atom_idx]);
}

static inline size_t md_system_molecule_atom_count(const md_system_t* sys, size_t mol_idx) {
    MD_ASSERT(sys);
    const md_molecule_data_t* st = &sys->molecule;
    return (st->offset && mol_idx < st->count) ? st->offset[mol_idx + 1] - st->offset[mol_idx] : 0;
}

// The type of the molecule, -1 for none
static inline md_molecule_type_idx_t md_system_molecule_type_idx(const md_system_t* sys, size_t mol_idx) {
    MD_ASSERT(sys);
    return (sys->molecule.type_idx && mol_idx < sys->molecule.count) ? sys->molecule.type_idx[mol_idx] : -1;
}

static inline size_t md_system_molecule_type_count(const md_system_t* sys) {
    MD_ASSERT(sys);
    return sys->molecule.type.count;
}

static inline md_str_t md_system_molecule_type_name(const md_system_t* sys, size_t type_idx) {
    MD_ASSERT(sys);
    if (sys->molecule.type.name && type_idx < sys->molecule.type.count) return sys->molecule.type.name[type_idx];
    return MD_STR_LIT("");
}

static inline md_molecule_type_flags_t md_system_molecule_type_flags(const md_system_t* sys, size_t type_idx) {
    MD_ASSERT(sys);
    return (sys->molecule.type.flags && type_idx < sys->molecule.type.count) ? sys->molecule.type.flags[type_idx] : MD_MOLECULE_TYPE_FLAG_NONE;
}

// The atoms of the molecule in the order of its tree, with the atom each was reached from (md_molecule_t). Of no atoms
// for an index out of range.
static inline md_molecule_t md_system_molecule(const md_system_t* sys, size_t mol_idx) {
    MD_ASSERT(sys);
    const md_molecule_data_t* st = &sys->molecule;
    md_molecule_t mol = {0};
    if (st->offset && mol_idx < st->count) {
        const uint32_t beg = st->offset[mol_idx];
        mol.count = st->offset[mol_idx + 1] - beg;
        if (md_molecule_data_compact(st)) {
            const uint32_t loc = st->local_offset[st->structure_idx[mol_idx]];
            mol.atom   = st->local_atom + loc;
            mol.parent = st->local_parent + loc;
            mol.base   = (int32_t)beg;
        } else {
            mol.atom   = st->atom_idx + beg;
            mol.parent = st->parent_idx + beg;
        }
    }
    return mol;
}

// Makes every molecule whole across the cell of state, in place, along the tree of each (md_geom_unwrap)
void md_system_unwrap(md_system_state_t* state, const md_system_t* sys);

// Moves every molecule, whole, to where its center is in the cell of state, in place: what md_geom_pbc is to atoms. A
// molecule reaches out of the cell rather than being split by it, and goes to the other side at once, when its center
// does. Requires the molecules (md_molecule_infer). ex: the threads for it (NULL: this one)
void md_system_pbc(md_system_state_t* state, const md_system_t* sys, const struct md_executor_t* ex);

// The slot of the atom in the arrays of the molecules (md_molecule_data_t). Requires the molecules
// (md_molecule_infer).
static inline int32_t md_system_molecule_atom_slot(const md_system_t* sys, size_t atom_idx) {
    MD_ASSERT(sys);
    const md_molecule_data_t* st = &sys->molecule;
    if (md_molecule_data_compact(st)) {
        const size_t m = md_offset_range_find(st->offset, st->count, atom_idx);
        return (int32_t)st->offset[m] + st->local_slot[st->local_offset[st->structure_idx[m]] + (atom_idx - st->offset[m])];
    }
    MD_ASSERT(st->atom_slot);
    return st->atom_slot[atom_idx];
}

// The atom of the slot (md_molecule_data_t::atom_idx, of either form). Requires the molecules (md_molecule_infer).
static inline int32_t md_system_molecule_slot_atom(const md_system_t* sys, size_t slot) {
    MD_ASSERT(sys);
    const md_molecule_data_t* st = &sys->molecule;
    if (md_molecule_data_compact(st)) {
        const size_t m = md_offset_range_find(st->offset, st->count, slot);
        return (int32_t)st->offset[m] + st->local_atom[st->local_offset[st->structure_idx[m]] + (slot - st->offset[m])];
    }
    MD_ASSERT(st->atom_idx);
    return st->atom_idx[slot];
}

// The atom the atom of the slot was reached from (md_molecule_data_t::parent_idx, of either form). Requires the molecules.
static inline int32_t md_system_molecule_slot_parent(const md_system_t* sys, size_t slot) {
    MD_ASSERT(sys);
    const md_molecule_data_t* st = &sys->molecule;
    if (md_molecule_data_compact(st)) {
        const size_t m = md_offset_range_find(st->offset, st->count, slot);
        return (int32_t)st->offset[m] + st->local_parent[st->local_offset[st->structure_idx[m]] + (slot - st->offset[m])];
    }
    MD_ASSERT(st->parent_idx);
    return st->parent_idx[slot];
}

// The atom the atom was reached from in the tree of its molecule; a root is its own parent. Requires the molecules
// (md_molecule_infer).
static inline int32_t md_system_molecule_atom_parent(const md_system_t* sys, size_t atom_idx) {
    MD_ASSERT(sys);
    const md_molecule_data_t* st = &sys->molecule;
    if (md_molecule_data_compact(st)) {
        const size_t m = md_offset_range_find(st->offset, st->count, atom_idx);
        const uint32_t loc = st->local_offset[st->structure_idx[m]];
        return (int32_t)st->offset[m] + st->local_parent[loc + st->local_slot[loc + (atom_idx - st->offset[m])]];
    }
    MD_ASSERT(st->atom_slot);
    return st->parent_idx[st->atom_slot[atom_idx]];
}

// The kind of the residue which holds the atom, MD_RESIDUE_KIND_OTHER when it is in none.
// A binary search: a loop over all atoms is better served walking the residues.
static inline md_residue_kind_t md_system_atom_residue_kind(const md_system_t* sys, size_t atom_idx) {
    MD_ASSERT(sys);
    const md_residue_idx_t res_idx = md_system_residue_find_by_atom_idx(sys, atom_idx);
    return res_idx >= 0 ? md_system_residue_kind(sys, (size_t)res_idx) : MD_RESIDUE_KIND_OTHER;
}

void md_system_bond_build_connectivity(md_system_t* sys);

static inline md_bond_idx_t md_system_bond_find(const md_system_t* sys, md_atom_idx_t atom_idx_a, md_atom_idx_t atom_idx_b) {
    MD_ASSERT(sys);
    return md_bond_find(&sys->bond, atom_idx_a, atom_idx_b);
}

// Every atom of the system has its bonds given complete (md_atom_data_t::bonds_complete): what a loader of a topology
// which describes the whole system says (a TPR, a prmtop, a PSF, the bonds of a LAMMPS data file)
void md_system_set_bonds_complete(md_system_t* sys);

// Adds a bond of the user (md_system_t::bond_edit), of origin MD_BOND_ORIGIN_USER whatever flags says, unless the two
// atoms have one the user added already, or one the data gives which is not removed (but for an elastic bond, which
// stands in for no bond of the molecule). An edit of the core: the bonds (sys->bond) and all that follows from them are of it once the system is inferred again
// (md_system_infer). False when nothing was added.
bool md_system_bond_insert(md_system_t* sys, md_atom_idx_t atom_idx_a, md_atom_idx_t atom_idx_b, md_bond_flags_t flags);

// Removes the bond between the two atoms in the range of a bond of flags (md_bond_key: the graph or the interactions,
// an elastic bond apart): one the user added is gone, and one the data gives or inference finds is removed by an
// edit (MD_BOND_FLAG_INACTIVE, md_system_t::bond_edit), whether there is one now or not. An edit of the core, as
// md_system_bond_insert. False when it was removed already.
bool md_system_bond_remove(md_system_t* sys, md_atom_idx_t atom_idx_a, md_atom_idx_t atom_idx_b, md_bond_flags_t flags);

// Undoes md_system_bond_remove of a bond the data gives or inference finds: the edit which removed the bond between the
// two atoms in the range of a bond of flags goes, and the bond is there again once the system is inferred again, if the
// data gives it or inference finds it. An edit of the core, as md_system_bond_insert. False when
// nothing of it was removed.
bool md_system_bond_restore(md_system_t* sys, md_atom_idx_t atom_idx_a, md_atom_idx_t atom_idx_b, md_bond_flags_t flags);

// Flags of ring ring_idx of sys->ring, NONE when they have not been inferred
static inline md_ring_flags_t md_system_ring_flags(const md_system_t* sys, size_t ring_idx) {
    MD_ASSERT(sys);
    return md_ring_flags(&sys->ring, ring_idx);
}

static inline md_bond_flags_t md_system_bond_flags(const md_system_t* sys, md_bond_idx_t bond_idx) {
    MD_ASSERT(sys);
    if (bond_idx >= 0 && (size_t)bond_idx < sys->bond.count + sys->bond.interaction_count) {
        return md_bond_flags(&sys->bond, bond_idx);
    }
    return MD_BOND_FLAG_NONE;
}

// The system with its bonds explicit (md_bond_data_t, COMPACT), for what reads their arrays: sys itself where they
// are, else view, a copy of sys whose bonds are expanded into alloc (a temporary scope's), to read only
static inline const md_system_t* md_system_bonds_explicit(md_system_t* view, const md_system_t* sys, md_allocator_i* alloc) {
    if (!md_bond_data_compact(&sys->bond)) return sys;
    *view = *sys;
    md_bond_data_expand(&view->bond, &sys->bond, sys->atom.count, alloc);
    return view;
}

// The system's bonds explicit for good, in its derived arena: for a step of the inference which changes them run on a
// system inferred, whose bonds are compact
void md_system_bonds_make_explicit(md_system_t* sys);

// @NOTE(Robin): This is just to be thorough,
// I would recommend using an explicit arena allocator for the molecule and just clearing that in one go instead of calling this.
// Initialize a system with an allocator. This helper records the allocator on the system so
// subsequent calls that accept a NULL allocator may fall back to `sys->alloc`.

void md_system_reset(md_system_t* sys); // Reset to empty state, maintain allocators
void md_system_free(md_system_t* sys); // Free all memory associated with the system, including the allocator if set.

// The DERIVED arrays of the system (md_system_fields.h) and its reference state freed (its derived arena destroyed),
// and emptied: the rest of the system as it was.
void md_system_derived_free(md_system_t* sys);

// The DERIVED arrays of the system and its reference state emptied, without freeing them: what holds them (its derived
// arena) is the caller's to destroy, which takes them from the system (md_system_infer, md_system_infer_publish).
void md_system_derived_clear(md_system_t* sys);

// A copy of src in dst's allocator, which dst keeps: every array of the system, its reference state and description,
// and its topology version (it is the same topology). Not the attribute table, which dst gets empty, nor the force
// field (nonbonded): what is computed on a copy (inference, in the background) reads neither. What dst had is freed.
bool md_system_copy(md_system_t* dst, const md_system_t* src);

// Some of the atoms of src as a system of their own, in dst's allocator, which dst keeps: atom i of it is the i-th of the
// set, and md_system_state_copy_atoms gives it its coordinates. A protein without its water is a few of many atoms, and a
// trajectory may have been written of some atoms only.
//
// It has what the data gives of them (the CORE, md_system_fields.h): the residues, the instances, the groups and the
// assemblies which have any of the atoms, with those of them, all of the types, the bonds between two of them, and the
// columns of the atoms among the attributes (at or below "atom", one for each atom, resident numbers). Not the force
// field. Its topology is another one, and has a version of its own.
//
// Nothing of it is inferred: md_system_infer comes next. Of a system which was inferred the part has its bonds, though,
// as bonds given and complete (md_atom_data_t::bonds_complete), so that they are those of the whole and not what would be
// found without the neighbours left out. Atoms past those of src are left out, and what dst had is freed.
bool md_system_copy_atoms(md_system_t* dst, const md_system_t* src, md_bitset_t atoms);

#ifdef __cplusplus
}
#endif
