#include <md_topology_build.h>

#include <md_system.h>
#include <md_infer.h>
#include <md_element.h>

#include <core/md_allocator.h>
#include <core/md_array.h>
#include <core/md_common.h>
#include <core/md_hash.h>
#include <core/md_log.h>
#include <core/md_sort.h>
#include <core/md_str.h>
#include <core/md_unit.h>

#include <math.h>
#include <string.h>

#define TOPO_LOG_INFO(prefix, fmt, ...)  MD_LOG_INFO("%s: " fmt, prefix, ##__VA_ARGS__)
#define TOPO_LOG_ERROR(prefix, fmt, ...) MD_LOG_ERROR("%s: " fmt, prefix, ##__VA_ARGS__)

// The element of an atom from its mass alone, 0 for none
static md_atomic_number_t topology_element_of_mass(double mass) {
    if (!(mass > 0.0)) return 0;
    const md_atomic_number_t exact = md_atomic_number_infer_from_mass((float)mass);
    if (exact) return exact;
    // Force fields round masses their own way (CHARMM's potassium is 39.102): the nearest element within a percent
    md_atomic_number_t best = 0;
    double best_diff = 0.01 * mass;
    for (md_atomic_number_t k = 1; k <= 118; ++k) {
        const double diff = fabs(md_atomic_number_mass(k) - mass);
        if (diff < best_diff) {
            best_diff = diff;
            best = k;
        }
    }
    return best;
}

// The element of an atom from its name and mass, for a topology without ATOMIC_NUMBER. The name first when its
// element is of about the mass, else the mass alone. The mass is that of the topology, and that before hydrogen mass
// repartitioning, where there was any (topology_undo_repartitioning).
static md_atomic_number_t topology_infer_element(md_str_t name, md_str_t res_name, size_t res_size, double mass, double mass_before) {
    const md_atomic_number_t z = md_atomic_number_infer_from_label(name, res_name, res_size);
    if (z) {
        const double m = md_atomic_number_mass(z);
        // Within what it moves from an atom to one hydrogen, for those whose bonds are not given: a name that reads as
        // another element than the mass (SIA, silicon not sulfur) is not trusted. Of a hydrogen which was given some only
        // the mass before counts: HE1 is no helium
        if (mass <= 0.0 || fabs(mass_before - m) <= 2.5 || (mass <= mass_before && fabs(mass - m) <= 2.5) || (z == 1 && mass < 4.5)) return z;
    }
    // A mass which is an element's own has nothing taken from it, also next to a hydrogen of 2 Da or 3: that is an isotope
    const md_atomic_number_t exact = md_atomic_number_infer_from_mass((float)mass);
    if (exact) return exact;
    const md_atomic_number_t before = topology_element_of_mass(mass_before);
    return before ? before : topology_element_of_mass(mass);
}

// Whether any of the atoms has a mass. A file which gives all of them as 0 does not know them: they are then not used
static bool topology_has_mass(const md_topology_desc_t* d) {
    for (size_t i = 0; d->mass && i < d->num_atoms; ++i) {
        if (d->mass[i] > 0.0) return true;
    }
    return false;
}

// Particles without an element and without a mass are virtual sites (extra points); bonds to them are dropped, as
// for a GROMACS topology: a site is tied to its atom by its construction, and kept with its molecule by inference.
// Without masses it is those whose atomic number is given as 0: one which is not given at all is only not known.
static bool topology_is_virtual(const md_topology_desc_t* d, size_t i, md_atomic_number_t z) {
    if (z != 0) return false;
    return d->mass ? d->mass[i] == 0.0 : d->atomic_number && d->atomic_number[i] == 0;
}

// Whether what desc has holds together, so that all of it can be read without a further look. Logs what does not
static bool topology_check(const md_topology_desc_t* d) {
    const size_t N = d->num_atoms, R = d->res_name.count;
    if (N == 0 || N > INT32_MAX) {
        TOPO_LOG_ERROR(d->format, "a system of %zu atoms", N);
        return false;
    }
    if (!d->atomic_number && d->atom_name.count == 0) {
        TOPO_LOG_ERROR(d->format, "neither the elements nor the names of the atoms are given");
        return false;
    }
    if ((d->atom_name.count && d->atom_name.count != N) || (d->atom_type.count && d->atom_type.count != N)) {
        TOPO_LOG_ERROR(d->format, "%zu names and %zu types for %zu atoms", d->atom_name.count, d->atom_type.count, N);
        return false;
    }
    if (d->res_chain.count && d->res_chain.count != R) {
        TOPO_LOG_ERROR(d->format, "%zu chain ids for %zu residues", d->res_chain.count, R);
        return false;
    }
    if (R) {
        if (!d->res_offset || d->res_offset[0] != 0 || d->res_offset[R] != N) {
            TOPO_LOG_ERROR(d->format, "the residues are not of the atoms from the first to the last");
            return false;
        }
        for (size_t r = 0; r < R; ++r) {
            if (d->res_offset[r] < d->res_offset[r + 1]) continue;
            TOPO_LOG_ERROR(d->format, "residue %zu begins at atom %u and the next at %u", r, d->res_offset[r], d->res_offset[r + 1]);
            return false;
        }
    }
    if (d->num_bonds && !d->bonds) {
        TOPO_LOG_ERROR(d->format, "%zu bonds, but not which", d->num_bonds);
        return false;
    }
    for (size_t b = 0; b < d->num_bonds; ++b) {
        const int64_t i = d->bonds[b].idx[0], j = d->bonds[b].idx[1];
        if (i >= 0 && j >= 0 && i < (int64_t)N && j < (int64_t)N && i != j) continue;
        TOPO_LOG_ERROR(d->format, "bond %zu is between atoms %lld and %lld of %zu, counted from 0", b, (long long)i, (long long)j, N);
        return false;
    }
    return true;
}

// Of each bond of the topology whether its pair was given before. NULL without bonds
static uint8_t* topology_bonds_again(const md_topology_desc_t* d, md_temp_scope_t temp) {
    const size_t n = d->num_bonds;
    if (n == 0) return NULL;
    uint64_t* key   = md_temp_alloc_array(temp, uint64_t, n);
    uint32_t* order = md_temp_alloc_array(temp, uint32_t, n);
    uint8_t*  again = md_temp_alloc_array(temp, uint8_t, n);
    for (size_t b = 0; b < n; ++b) key[b] = md_bond_key(d->bonds[b], MD_BOND_FLAG_NONE);
    md_argsort_radix_u64(order, key, n);    // stable: the first of a pair comes first
    again[order[0]] = 0;
    for (size_t k = 1; k < n; ++k) again[order[k]] = key[order[k]] == key[order[k - 1]];
    return again;
}

// The masses before hydrogen mass repartitioning, for longer time steps: it moves some 2 Da to each hydrogen from the atom
// it is bonded to, 6 of the 12 of a methyl carbon. What a hydrogen has too much is given back to that atom. The bonds tell
// what the masses do not: a sulfur which gave to two hydrogens is as heavy as a silicon.
static const double* topology_undo_repartitioning(const md_topology_desc_t* d, const uint8_t* again, md_temp_scope_t temp) {
    if (!d->mass || d->num_bonds == 0) return d->mass;
    const double hydrogen = md_atomic_number_mass(1);
    double* before = md_temp_alloc_array(temp, double, d->num_atoms);
    md_memcpy(before, d->mass, d->num_atoms * sizeof(double));
    for (size_t b = 0; b < d->num_bonds; ++b) {
        if (again[b]) continue;
        size_t h = (size_t)d->bonds[b].idx[0], x = (size_t)d->bonds[b].idx[1];
        if (d->mass[h] > d->mass[x]) { const size_t t = h; h = x; x = t; }
        // The lighter of the two, of up to 4 Da. Of two alike (the hydrogens of a rigid water) neither gave to the other
        if (d->mass[h] > hydrogen + 0.1 && d->mass[h] < 4.5 && d->mass[h] < d->mass[x]) {
            before[x] += d->mass[h] - hydrogen;
            before[h] = hydrogen;
        }
    }
    return before;
}

// The bonds of the topology, after those list has: each pair once (again: topology_bonds_again), in their order, and none
// of a virtual site of sys
static size_t topology_push_bonds(md_bond_list_t* list, const md_system_t* sys, const md_topology_desc_t* d, const uint8_t* again) {
    const size_t n = d->num_bonds, before = md_bond_list_count(list);
    if (n == 0) return 0;
    const md_bond_flags_t flags = md_bond_flags_set_origin(MD_BOND_FLAG_NONE, d->bonds_complete ? MD_BOND_ORIGIN_TOPOLOGY : MD_BOND_ORIGIN_FILE);

    md_array_ensure(list->pairs, before + n, sys->alloc);
    md_array_ensure(list->flags, before + n, sys->alloc);
    size_t num_again = 0, num_virtual = 0;
    for (size_t b = 0; b < n; ++b) {
        const md_atom_pair_t pair = d->bonds[b];
        if (again[b]) {
            num_again += 1;
        } else if (md_atom_particle_kind(&sys->atom, (size_t)pair.idx[0]) == MD_PARTICLE_VIRTUAL_SITE ||
                   md_atom_particle_kind(&sys->atom, (size_t)pair.idx[1]) == MD_PARTICLE_VIRTUAL_SITE) {
            num_virtual += 1;
        } else {
            md_array_push_no_grow(list->pairs, pair);
            md_array_push_no_grow(list->flags, flags);
        }
    }
    if (num_again || num_virtual) {
        TOPO_LOG_INFO(d->format, "%zu bonds left out: %zu given again, %zu of virtual sites", num_again + num_virtual, num_again, num_virtual);
    }
    return n - num_again - num_virtual;
}

bool md_topology_system_init(md_system_t* sys, const md_topology_desc_t* desc) {
    MD_ASSERT(sys);
    MD_ASSERT(desc);
    md_topology_desc_t d = *desc;
    if (!d.format) d.format = "Topology";
    if (!sys->alloc) {
        TOPO_LOG_ERROR(d.format, "system allocator not set");
        return false;
    }
    if (!topology_check(&d)) return false;
    if (!topology_has_mass(&d)) d.mass = NULL;

    md_temp_scope_t temp = md_temp_begin_avoid(sys->alloc);
    md_allocator_i* temp_alloc = md_temp_allocator(temp);
    bool result = false;

    md_system_reset(sys);
    md_allocator_i* alloc = sys->alloc;
    const size_t N = d.num_atoms, R = d.res_name.count;
    const uint8_t* again = topology_bonds_again(&d, temp);

    // ## Residues
    if (R) {
        for (size_t r = 0; r < R; ++r) {
            md_array_push(sys->residue.atom_offset, d.res_offset[r], alloc);
            md_array_push(sys->residue.name, md_name8_make(md_str_source_get(d.res_name, r)), alloc);
            md_array_push(sys->residue.seq_id, (md_sequence_id_t)(d.res_number ? d.res_number[r] : (int64_t)r + 1), alloc);
        }
        md_array_push(sys->residue.atom_offset, (uint32_t)N, alloc);
        sys->residue.count = R;
    }

    // ## Particle types
    const size_t capacity = MD_ROUND_UP(N, 16);
    md_array_resize(sys->atom.type_idx, capacity, alloc);
    md_memset(sys->atom.type_idx, 0, capacity * sizeof(md_particle_type_idx_t));
    sys->atom.type.count = 0;
    md_particle_type_find_or_add(&sys->atom.type, MD_STR_LIT("Unk"), 0, 0.0f, 0.0f, 0, 0, alloc);
    sys->atom.count = N;

    const bool by_name = !d.atomic_number && !d.mass && d.atom_type.count == 0;
    if (by_name) {
        // Of names alone: what a structure file says of its atoms, and read as one
        md_system_infer_particle_types(sys, d.atom_name, NULL);
    } else {
        // Elements
        md_atomic_number_t* z = md_temp_alloc_array(temp, md_atomic_number_t, N);
        const double* before = topology_undo_repartitioning(&d, again, temp);
        size_t num_inferred = 0;
        for (size_t r = 0; r < MD_MAX(R, 1); ++r) {
            const size_t beg = R ? d.res_offset[r] : 0, end = R ? d.res_offset[r + 1] : N;
            const md_str_t res_name = md_str_source_get(d.res_name, r);
            for (size_t i = beg; i < end; ++i) {
                const int64_t given = d.atomic_number ? d.atomic_number[i] : -1;
                if (given > 0 && given <= 118) {
                    z[i] = (md_atomic_number_t)given;
                } else if (d.mass && d.mass[i] == 0.0) {
                    z[i] = 0;   // an extra point, whatever its name reads as: OM of CHARMM's TIP4P is no oxygen
                } else {
                    z[i] = topology_infer_element(md_str_source_get(d.atom_name, i), res_name, R ? end - beg : 0,
                                                  d.mass ? d.mass[i] : 0.0, d.mass ? before[i] : 0.0);
                    num_inferred += z[i] != 0;
                }
            }
        }
        if (num_inferred) {
            TOPO_LOG_INFO(d.format, "the elements of %zu atoms were inferred from their names and masses", num_inferred);
        }

        // One type per name, force field type, element, mass and kind
        md_hashmap32_t type_map = { .allocator = temp_alloc };
        bool names_cut = false;
        md_str_t names[64], types[64];
        for (size_t i = 0; i < N; ++i) {
            const size_t k = i % MD_COUNTOF(names);
            if (k == 0) {
                md_str_source_extract(names, d.atom_name, i, MD_COUNTOF(names));
                md_str_source_extract(types, d.atom_type, i, MD_COUNTOF(types));
            }
            const md_str_t name = d.atom_name.count ? names[k] : md_atomic_number_symbol(z[i]);
            const md_str_t ff = types[k];
            const float mass = d.mass ? (float)d.mass[i] : md_atomic_number_mass(z[i]);
            const md_particle_kind_t kind = topology_is_virtual(&d, i, z[i]) ? MD_PARTICLE_VIRTUAL_SITE : MD_PARTICLE_ATOM;
            const struct { float mass; uint32_t z; uint32_t kind; } key_data = { mass, z[i], (uint32_t)kind };
            const uint64_t key = md_hash64_str(name, md_hash64_str(ff, md_hash64(&key_data, sizeof(key_data), 0)));
            const uint32_t* cached = md_hashmap_get(&type_map, key);
            if (cached) {
                sys->atom.type_idx[i] = (md_particle_type_idx_t)*cached;
                continue;
            }
            const float radius = kind == MD_PARTICLE_VIRTUAL_SITE ? 0.0f : md_atomic_number_vdw_radius(z[i]);
            const uint32_t color = md_atomic_number_cpk_color(z[i]);
            const md_particle_type_flags_t flags = md_particle_type_flags_set_particle_kind(MD_PARTICLE_TYPE_FLAG_NONE, kind);
            const md_particle_type_idx_t type = md_particle_type_add(&sys->atom.type, name, ff, z[i], mass, radius, color, flags, alloc);
            names_cut |= name.len > sizeof(md_name8_t) || ff.len > sizeof(md_name16_t);
            md_hashmap_add(&type_map, key, (uint32_t)type);
            sys->atom.type_idx[i] = type;
        }
        if (names_cut) {
            TOPO_LOG_INFO(d.format, "names longer than 8 characters, or 16 of a type, are shown cut short; the types stay apart");
        }
    }
    MD_STATIC_ASSERT(sizeof(md_particle_type_idx_t) == 2, "The number of particle types is checked against 16 bits");
    if (sys->atom.type.count > (size_t)UINT16_MAX + 1) {
        TOPO_LOG_ERROR(d.format, "the atoms are of %zu types, more than a system can have", sys->atom.type.count);
        md_system_reset(sys);
        goto done;
    }

    // ## Bonds
    topology_push_bonds(&sys->given_bond, sys, &d, again);
    if (d.bonds_complete) md_system_set_bonds_complete(sys);

    if (!by_name) md_system_augment_particle_types(sys);

    // ## Chains, as ParmEd keeps them from the structure the topology was made from
    if (d.res_chain.count) {
        md_str_t* chain = md_temp_alloc_array(temp, md_str_t, R);
        md_str_source_extract(chain, d.res_chain, 0, R);
        md_system_instances_from_chain_ids(sys, chain, NULL);
    }

    // ## Attributes
    if (!sys->attributes.alloc) sys->attributes.alloc = alloc;
    float* column = md_temp_alloc_array(temp, float, N);
    if (d.charge) {
        for (size_t i = 0; i < N; ++i) column[i] = (float)d.charge[i];
        md_attributes_publish_atom_column(&sys->attributes, MD_STR_LIT("atom/charge"), md_unit_elementary_charge(), 1, column, N);
    }
    if (d.mass) {
        for (size_t i = 0; i < N; ++i) column[i] = (float)d.mass[i];
        md_attributes_publish_atom_column(&sys->attributes, MD_STR_LIT("atom/mass"), md_unit_dalton(), 1, column, N);
    }
    if (!md_str_empty(d.title)) {
        sys->description = md_alloc_str(alloc, d.title);
    }

    result = true;

done:
    md_temp_end(temp);
    return result;
}

// Names as a structure file has them against the topology's: equal ignoring case, or the structure's a cut short
// form of the topology's.
static bool topology_name_matches(md_str_t structure, md_str_t topology) {
    if (md_str_eq_ignore_case(structure, topology)) return true;
    return structure.len >= 3 && topology.len > structure.len && md_str_begins_with_ignore_case(topology, structure);
}

bool md_topology_system_supplement(md_system_t* sys, const md_topology_desc_t* desc, md_str_t filename) {
    MD_ASSERT(sys);
    MD_ASSERT(desc);
    md_topology_desc_t d = *desc;
    if (!d.format) d.format = "Topology";
    if (!sys->alloc || sys->atom.count == 0) {
        TOPO_LOG_ERROR(d.format, "a topology can only supplement a loaded system");
        return false;
    }
    if (!topology_check(&d)) return false;
    if (!topology_has_mass(&d)) d.mass = NULL;
    if (d.atom_name.count == 0) {
        TOPO_LOG_ERROR(d.format, "without the names of its atoms nothing tells whether they are those of the loaded system");
        return false;
    }

    md_temp_scope_t temp = md_temp_begin_avoid(sys->alloc);
    bool result = false;

    const size_t N = sys->atom.count;
    if (d.num_atoms != N) {
        TOPO_LOG_ERROR(d.format, "'" MD_STR_FMT "' has %zu atoms, the loaded system %zu", MD_STR_ARG(filename), d.num_atoms, N);
        goto done;
    }
    // The atoms in the same order: every name matches. The residues may be cut otherwise in the structure (a PDB file
    // of several chains which reuse residue numbers), so their boundaries are compared only when the counts agree.
    for (size_t i = 0; i < N; ++i) {
        const md_str_t name = md_atom_name(&sys->atom, i);
        const md_str_t topology_name = md_str_source_get(d.atom_name, i);
        if (!topology_name_matches(name, topology_name)) {
            TOPO_LOG_ERROR(d.format, "atom %zu is '" MD_STR_FMT "' in the loaded system and '" MD_STR_FMT "' in '" MD_STR_FMT "'; the topology is not of these atoms in this order",
                i + 1, MD_STR_ARG(name), MD_STR_ARG(topology_name), MD_STR_ARG(filename));
            goto done;
        }
    }
    if (d.res_name.count && sys->residue.count == d.res_name.count) {
        size_t renamed = 0;
        for (size_t r = 0; r < d.res_name.count; ++r) {
            const md_urange_t range = md_system_residue_atom_range(sys, r);
            if (range.beg != d.res_offset[r] || range.end != d.res_offset[r + 1]) {
                TOPO_LOG_ERROR(d.format, "residue %zu of '" MD_STR_FMT "' does not have the atoms of the loaded system's", r + 1, MD_STR_ARG(filename));
                goto done;
            }
            renamed += !topology_name_matches(md_system_residue_name(sys, r), md_str_source_get(d.res_name, r));
        }
        if (renamed) {
            TOPO_LOG_INFO(d.format, "%zu residues are named otherwise in the topology (HIE for HIS, ...); the loaded names are kept", renamed);
        }
    }

    // ## Bonds: the topology's replace those the data gave of the graph; its interactions are kept,
    // and the user's edits are apart (md_system_t::bond_edit)
    {
        const md_bond_list_t* old = &sys->given_bond;
        const size_t old_count = md_bond_list_count(old);
        size_t num_interactions = 0;
        for (size_t i = 0; i < old_count; ++i) num_interactions += md_bond_is_interaction(old->flags[i]);
        md_bond_list_t given = {0};
        md_array_ensure(given.pairs, d.num_bonds + num_interactions, sys->alloc);
        md_array_ensure(given.flags, d.num_bonds + num_interactions, sys->alloc);
        const size_t num_topology = topology_push_bonds(&given, sys, &d, topology_bonds_again(&d, temp));
        for (size_t i = 0; i < old_count; ++i) {
            if (!md_bond_is_interaction(old->flags[i])) continue;
            md_array_push_no_grow(given.pairs, old->pairs[i]);
            md_array_push_no_grow(given.flags, old->flags[i]);
        }
        md_bond_list_free(&sys->given_bond, sys->alloc);
        sys->given_bond = given;
        if (d.bonds_complete) md_system_set_bonds_complete(sys);
        else md_array_free(sys->atom.bonds_complete, sys->alloc);
        md_system_topology_changed(sys);
        TOPO_LOG_INFO(d.format, "%zu bonds of the topology replace those inferred", num_topology);
    }

    // ## Charge and mass
    if (!sys->attributes.alloc) sys->attributes.alloc = sys->alloc;
    float* column = md_temp_alloc_array(temp, float, N);
    // Replacing what the structure file published, if anything
    md_attributes_remove_prefix(&sys->attributes, MD_STR_LIT("atom/charge"));
    md_attributes_remove_prefix(&sys->attributes, MD_STR_LIT("atom/mass"));
    if (d.charge) {
        for (size_t i = 0; i < N; ++i) column[i] = (float)d.charge[i];
        md_attributes_publish_atom_column(&sys->attributes, MD_STR_LIT("atom/charge"), md_unit_elementary_charge(), 1, column, N);
    }
    if (d.mass) {
        for (size_t i = 0; i < N; ++i) column[i] = (float)d.mass[i];
        md_attributes_publish_atom_column(&sys->attributes, MD_STR_LIT("atom/mass"), md_unit_dalton(), 1, column, N);
    }

    // ## Derived topology, from the new bonds and the coordinates the system was inferred from: of a system which was
    // inferred. One straight from its loader, which has nothing derived yet, is left to its caller to infer (with the
    // coordinates it loaded, on its threads): inferring it here as well was the whole of an inference thrown away.
    if (sys->derived_arena) md_system_infer(sys, &sys->reference, NULL);
    result = true;

done:
    md_temp_end(temp);
    return result;
}
