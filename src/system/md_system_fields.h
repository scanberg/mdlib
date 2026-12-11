#pragma once

// The arrays of md_system_t, as X macros: X(field), field a path from the system ("atom.type_idx"). Each array of the
// system is in exactly one of the lists, by what it is to inference (md_system_infer):
//
//   CORE       What the data gives, and the user: the atoms, their types, the residues, the instances with the part
//              and molecule types given, the assemblies and the bonds given. Inference reads it and never writes it, so
//              a system inferred on another thread can share it (md_system_infer_prepare), but for the bonds given,
//              which it makes compact when it is done (md_system_infer, md_system_infer_publish; md_bond_list_t,
//              COMPACT): the same bonds, held otherwise.
//   DERIVED    What inference writes, all of it anew from the core: the bonds (those given with those inferred), chains,
//              parts, backbones, molecules, rings, lipids, fragments, the chemistry, the kinds of the residues and the
//              roles of their atoms.
//   DERIVED_STRINGS  Arrays of strings of DERIVED, each string allocated of its own
//
// A new array of the system goes in one of the lists, or it is neither copied (md_system_copy) nor published from a
// system inferred in the background (md_system_infer_publish). The unit test system_invariants.infer_write_set
// fails when inference writes an array of CORE.

#define MD_SYSTEM_CORE_ARRAYS(X) \
    X(atom.type_idx) X(atom.qm) X(atom.bonds_complete) \
    X(atom.type.name) X(atom.type.ff_type) X(atom.type.z) X(atom.type.mass) X(atom.type.radius) X(atom.type.color) X(atom.type.flags) \
    X(residue.name) X(residue.seq_id) X(residue.atom_offset) X(residue.typed_kind) \
    X(instance.id) X(instance.auth_id) X(instance.res_offset) X(instance.part_type_idx) X(instance.mol_type_idx) \
    X(instance.part_type.id) X(instance.part_type.flags) X(instance.mol_type.flags) \
    X(assembly.id) X(assembly.group_offset) X(assembly.group_inst_offset) X(assembly.inst) X(assembly.group_oper_offset) \
    X(assembly.oper) X(assembly.oper_id) X(assembly.oper_transform) \
    X(given_bond.pairs) X(given_bond.flags) X(bond_edit.pairs) X(bond_edit.flags) \
    X(given_bond.unit_atom) X(given_bond.unit_rec) X(given_bond.unit_tmpl) X(given_bond.tmpl_rec) X(given_bond.tmpl_pairs) X(given_bond.tmpl_flags)

#define MD_SYSTEM_DERIVED_ARRAYS(X) \
    X(atom.flags) X(atom.formal_charge) X(atom.hydrogen_count) \
    X(residue.flags) X(residue.type_idx) \
    X(residue.type.name) X(residue.type.kind) X(residue.type.monomer) X(residue.type.color) \
    X(chain.id) X(chain.run_offset) X(chain.run) X(chain.res_chain) \
    X(part.res_offset) X(part.type_idx) X(part.type.id) X(part.type.flags) X(part.strand) \
    X(protein_backbone.range.offset) X(protein_backbone.range.part_idx) X(protein_backbone.segment.atoms) X(protein_backbone.segment.res_idx) \
    X(nucleic_backbone.range.offset) X(nucleic_backbone.range.part_idx) X(nucleic_backbone.segment.atoms) X(nucleic_backbone.segment.res_idx) \
    X(lipid.head_offset) X(lipid.tail_offset) X(lipid.tmpl) X(lipid.atom_base) X(lipid.res_base) \
    X(lipid.templ.res_offset) X(lipid.templ.res) X(lipid.templ.head_offset) X(lipid.templ.tail_offset) \
    X(lipid.templ.head_atom_offset) X(lipid.templ.head_atom) X(lipid.templ.spine_offset) X(lipid.templ.spine) \
    X(lipid.templ.tail_atom_offset) X(lipid.templ.tail_atom) X(lipid.templ.anchor_beg) X(lipid.templ.anchor_end) \
    X(lipid.templ.head_beg) X(lipid.templ.head_end) X(lipid.templ.kind) \
    X(bond.explicit_pairs) X(bond.explicit_flags) X(bond.explicit_conn.atom_idx) X(bond.explicit_conn.bond_idx) X(bond.explicit_conn.offset) \
    X(bond.unit_atom) X(bond.unit_bond) X(bond.unit_tmpl) X(bond.atom_page) X(bond.tmpl_atom) X(bond.tmpl_bond) \
    X(bond.tmpl_conn_offset) X(bond.tmpl_conn_atom) X(bond.tmpl_conn_bond) X(bond.tmpl_pairs) X(bond.tmpl_flags) \
    X(ring.rings) \
    X(molecule.offset) X(molecule.atom_idx) X(molecule.parent_idx) X(molecule.atom_slot) X(molecule.local_offset) X(molecule.local_atom) X(molecule.local_parent) X(molecule.local_slot) X(molecule.type_idx) X(molecule.type.flags) \
    X(molecule.structure_idx) X(molecule.structure_ref) \
    X(fragment.mol_template) X(fragment.frag_offset) X(fragment.template_molecule) X(fragment.template_slot_offset) \
    X(fragment.slot_frag) X(fragment.template_frag_offset) X(fragment.frag_type) X(fragment.frag_slot_offset) \
    X(fragment.frag_slot) X(fragment.type.kind) X(fragment.type.color)

// Arrays of strings of CORE, each string allocated of its own
#define MD_SYSTEM_CORE_STRINGS(X) \
    X(instance.part_type.description) X(instance.mol_type.name)

#define MD_SYSTEM_DERIVED_STRINGS(X) \
    X(part.type.description) X(molecule.type.name) X(fragment.type.name)

// The structs of DERIVED whole, with their counts: what md_system_infer_publish moves into the system. Of the atoms
// and the residues, which are CORE and DERIVED both, the DERIVED arrays one by one (MD_SYSTEM_DERIVED_ARRAYS) and these
// counts and structs.
#define MD_SYSTEM_DERIVED_STRUCTS(X) \
    X(residue.type) X(chain) X(part) X(protein_backbone) X(nucleic_backbone) X(lipid) X(bond) X(ring) X(molecule) X(fragment)
