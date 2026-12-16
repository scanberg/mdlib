#include "md_infer_internal.h"
#include <core/md_format.h>
#include <core/md_hash.h>
#include <core/md_log.h>

// Inference of the levels of a system above its atoms: chains, instances, parts, molecules and residue types
// (md_util.h).

void md_chain_data_free(md_chain_data_t* chain, md_allocator_i* alloc) {
    MD_ASSERT(chain);
    MD_ASSERT(alloc);
    md_array_free(chain->id, alloc);
    md_array_free(chain->run_offset, alloc);
    md_array_free(chain->run, alloc);
    md_array_free(chain->res_chain, alloc);
    md_memset(chain, 0, sizeof(*chain));
}


static void clear_instances(md_system_t* sys, md_allocator_i* alloc) {
    md_array_free(sys->instance.id, alloc);
    md_array_free(sys->instance.auth_id, alloc);
    md_array_free(sys->instance.res_offset, alloc);
    md_array_free(sys->instance.part_type_idx, alloc);
    md_array_free(sys->instance.mol_type_idx, alloc);
    md_part_type_data_free(&sys->instance.part_type, alloc);
    md_molecule_type_data_free(&sys->instance.mol_type, alloc);
    md_memset(&sys->instance, 0, sizeof(sys->instance));
}

bool md_system_instances_from_chain_ids(md_system_t* sys, const md_str_t res_chain_id[], const bool res_unit_begins[]) {
    if (!sys) {
        MD_LOG_ERROR("Missing system");
        return false;
    }
    MD_ASSERT(sys->alloc);
    md_allocator_i* alloc = sys->alloc;
    clear_instances(sys, alloc);
    md_system_topology_changed(sys);

    const size_t num_res = sys->residue.count;
    if (!res_chain_id || num_res == 0) return true;

    // No ids at all is no units: the data gives none
    bool any_id = false;
    for (size_t c = 0; c < num_res && !any_id; ++c) any_id = !md_str_empty(md_str_trim(res_chain_id[c]));
    if (!any_id) return true;

    // The runs of one id. Every residue is in one, as the instances are back to back; a run without an id is an
    // instance the data does not name (md_instance_data_t)
    size_t i = 0;
    while (i < num_res) {
        const md_str_t id = md_str_trim(res_chain_id[i]);
        size_t j = i + 1;
        while (j < num_res && md_str_eq(id, md_str_trim(res_chain_id[j])) && !(res_unit_begins && res_unit_begins[j])) ++j;
        md_array_push(sys->instance.id, (md_label_t){0}, alloc);
        md_array_push(sys->instance.auth_id, md_label_make(id), alloc);
        md_array_push(sys->instance.res_offset, (uint32_t)i, alloc);
        md_array_push(sys->instance.part_type_idx, -1, alloc);
        md_array_push(sys->instance.mol_type_idx, -1, alloc);
        sys->instance.count += 1;
        i = j;
    }
    md_array_push(sys->instance.res_offset, (uint32_t)num_res, alloc);
    return true;
}

bool md_chain_infer(md_chain_data_t* out, const md_system_t* sys, md_allocator_i* alloc) {
    MD_ASSERT(out);
    MD_ASSERT(sys);
    MD_ASSERT(alloc);
    MD_ASSERT(out != &sys->chain);
    md_chain_data_free(out, alloc);

    const size_t num_inst = sys->instance.count;
    const size_t num_res = sys->residue.count;
    if (num_inst == 0 || num_res == 0) return true;

    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    md_allocator_i* temp_arena = md_temp_allocator(temp);

    // The chain of each id, by the hash of the id
    md_hashmap32_t chain_of_id = { .allocator = temp_arena };
    md_array_resize(out->res_chain, num_res, alloc);
    for (size_t c = 0; c < num_res; ++c) out->res_chain[c] = -1;

    // The runs, in the order they are found, each with its chain. A chain is a label: only what carries an id is in one.
    md_array(md_urange_t) runs = 0;
    md_array(md_chain_idx_t) run_chain = 0;

    for (size_t i = 0; i < num_inst; ++i) {
        const md_str_t id = md_str_trim(md_system_instance_auth_id(sys, i));
        const md_urange_t residues = md_system_instance_residue_range(sys, i);
        if (md_str_empty(id) || residues.beg >= residues.end || residues.end > num_res) continue;
        const uint64_t key = md_hash64_str(id, 0);
        const uint32_t* found = md_hashmap_get(&chain_of_id, key);
        md_chain_idx_t chain;
        if (found) {
            chain = (md_chain_idx_t)*found;
        } else {
            chain = (md_chain_idx_t)out->count++;
            md_array_push(out->id, md_label_make(id), alloc);
            md_hashmap_add(&chain_of_id, key, (uint32_t)chain);
        }
        md_array_push(runs, residues, temp_arena);
        md_array_push(run_chain, chain, temp_arena);
    }

    // The runs of each chain, in the order of the chains, the consecutive ones of a chain joined
    if (out->count) {
        const size_t num_runs = md_array_size(runs);
        uint32_t* count = md_temp_alloc_zero_array(temp, uint32_t, out->count + 1);
        for (size_t r = 0; r < num_runs; ++r) count[run_chain[r] + 1] += 1;
        for (size_t c = 0; c < out->count; ++c) count[c + 1] += count[c];
        md_urange_t* sorted = md_temp_alloc_array(temp, md_urange_t, MD_MAX(1, num_runs));
        uint32_t* fill = md_temp_alloc_array(temp, uint32_t, out->count);
        md_memcpy(fill, count, sizeof(uint32_t) * out->count);
        for (size_t r = 0; r < num_runs; ++r) sorted[fill[run_chain[r]]++] = runs[r];

        md_array_resize(out->run_offset, out->count + 1, alloc);
        out->run_offset[0] = 0;
        for (size_t c = 0; c < out->count; ++c) {
            for (uint32_t r = count[c]; r < count[c + 1]; ++r) {
                const md_urange_t run = sorted[r];
                const size_t n = md_array_size(out->run);
                if (r > count[c] && out->run[n - 1].end == run.beg) {
                    out->run[n - 1].end = run.end;
                } else {
                    md_array_push(out->run, run, alloc);
                }
                for (uint32_t k = run.beg; k < run.end; ++k) out->res_chain[k] = (md_chain_idx_t)c;
            }
            out->run_offset[c + 1] = (uint32_t)md_array_size(out->run);
        }
    }

    md_temp_end(temp);
    return true;
}

static inline bool residue_kind_is_monomer(md_residue_kind_t kind) {
    return kind == MD_RESIDUE_KIND_AMINO_ACID || kind == MD_RESIDUE_KIND_NUCLEOTIDE;
}

// Whether a nucleotide is DNA (1) or RNA (2), 0 when it cannot be told. The name decides when it is one of the
// standard names (DA, DC, ... and A, C, ...). Otherwise (ADE, CYT, ... of CHARMM, which are both) the sugar does: a
// resolved nucleotide with a 2' oxygen is RNA, one without DNA.
static int nucleotide_type(const md_system_t* sys, size_t res_idx) {
    const md_str_t name = md_system_residue_name(sys, res_idx);
    if (md_resname_dna(name)) return 1;
    if (md_resname_rna(name)) return 2;
    md_nucleic_acid_atoms_t na;
    if ((md_system_residue_flags(sys, res_idx) & MD_RESIDUE_FLAG_RESOLVED) && mdi_residue_nucleotide_atoms(&na, sys, md_system_residue_atom_range(sys, res_idx))) {
        return mdi_bonded_atom_with(sys, na.c2, MD_Z_O, 0, 0, -1, -1) >= 0 ? 2 : 1;
    }
    return 0;
}

// What a part made of the residues in res_range is, from what its residues are. Two or more amino acids
// (nucleotides) which make up at least half of the residues are a peptide (nucleic acid), which lets the caps of a
// chain (ACE, NME) and modified residues the names do not cover come along. A segment of a strand (a part on either
// side of a break of its chain) is one of its polymer with one of them: a residue a crystal structure resolved between
// two gaps.
static md_part_kind_t classify_part(const md_system_t* sys, md_urange_t res_range) {
    const size_t n = res_range.end - res_range.beg;
    if (n == 0) return MD_PART_KIND_UNKNOWN;
    const bool segment = (md_system_residue_flags(sys, res_range.beg) & MD_RESIDUE_FLAG_BREAK_BEFORE) ||
                         (md_system_residue_flags(sys, res_range.end - 1) & MD_RESIDUE_FLAG_BREAK_AFTER);
    const size_t min_monomers = segment ? 1 : 2;
    if (n == 1 && !segment) {
        return md_system_residue_kind(sys, res_range.beg) == MD_RESIDUE_KIND_WATER ? MD_PART_KIND_WATER : MD_PART_KIND_NON_POLYMER;
    }

    size_t num_amino = 0, num_nucl = 0, num_dna = 0, num_rna = 0;
    for (uint32_t c = res_range.beg; c < res_range.end; ++c) {
        const md_residue_kind_t kind = md_system_residue_kind(sys, c);
        if (kind == MD_RESIDUE_KIND_AMINO_ACID) {
            num_amino += 1;
        } else if (kind == MD_RESIDUE_KIND_NUCLEOTIDE) {
            num_nucl += 1;
            const int type = nucleotide_type(sys, c);
            num_dna += type == 1;
            num_rna += type == 2;
        }
    }

    if (num_amino >= min_monomers && 2 * num_amino >= n) {
        return MD_PART_KIND_PEPTIDE;
    }
    if (num_nucl >= min_monomers && 2 * num_nucl >= n) {
        if (num_dna == num_nucl) return MD_PART_KIND_DNA;
        if (num_rna == num_nucl) return MD_PART_KIND_RNA;
        return MD_PART_KIND_NUCLEIC;
    }
    return MD_PART_KIND_NON_POLYMER;
}

// The types the data gives (md_instance_data_t::part_type), copied into out: the first types of the parts, which
// keep their indices
static void copy_given_part_types(md_part_type_data_t* out, const md_part_type_data_t* type, md_allocator_i* alloc) {
    const size_t n = type->count;
    for (size_t i = 0; i < n; ++i) {
        md_array_push(out->id, type->id[i], alloc);
        md_array_push(out->flags, type->flags[i], alloc);
        md_array_push(out->description, md_alloc_str(alloc, type->description[i]), alloc);
    }
    out->count = n;
}

void md_part_data_free(md_part_data_t* part, md_allocator_i* alloc) {
    MD_ASSERT(part);
    MD_ASSERT(alloc);
    md_array_free(part->res_offset, alloc);
    md_array_free(part->type_idx, alloc);
    md_array_free(part->strand, alloc);
    md_part_type_data_free(&part->type, alloc);
    md_memset(part, 0, sizeof(*part));
}

// What an inferred part type says it is: the kind of a polymer or water, the residue names of anything else (the first
// four, joined, or the first name alone of a longer one). In buf where it is made.
static md_str_t inferred_part_description(char* buf, size_t cap, const md_system_t* sys, md_part_kind_t kind, md_urange_t residues) {
    if (md_part_kind_is_polymer(kind) || kind == MD_PART_KIND_WATER) return md_str_from_cstr(md_part_kind_name(kind));
    if (residues.end - residues.beg > 4) return md_system_residue_name(sys, residues.beg);
    int len = 0;
    for (uint32_t c = residues.beg; c < residues.end; ++c) {
        const md_str_t name = md_system_residue_name(sys, c);
        len += md_snprintf(buf + len, cap - len, "%s" MD_STR_FMT, c > residues.beg ? "-" : "", MD_STR_ARG(name));
        len = MD_MIN(len, (int)cap - 1);
    }
    return (md_str_t){ buf, (size_t)len };
}

// The type of a part which is not all of an instance of a given type: one per kind and sequence of residue names. That
// the type was inferred is carried by its flags, the description only says what it is: the kind of a polymer, the
// residue names of anything else.
static md_part_type_idx_t inferred_part_type(md_part_type_data_t* types, const md_system_t* sys, md_hashmap32_t* type_of_key, md_urange_t residues, md_allocator_i* alloc) {
    const md_part_kind_t kind = classify_part(sys, residues);

    uint64_t key = md_hash64(&kind, sizeof(kind), 0);
    for (uint32_t c = residues.beg; c < residues.end; ++c) {
        key = md_hash64_str(md_system_residue_name(sys, c), key);
    }
    const uint32_t* found = md_hashmap_get(type_of_key, key);
    if (found) return (md_part_type_idx_t)*found;

    char buf[64];
    const md_str_t desc = inferred_part_description(buf, sizeof(buf), sys, kind, residues);
    const md_part_type_idx_t type = md_part_type_data_push(types, MD_STR_LIT(""), md_part_type_flags_set_kind(MD_PART_TYPE_FLAG_INFERRED, kind), desc, alloc);
    md_hashmap_add(type_of_key, key, (uint32_t)type);
    return type;
}

bool md_part_infer(md_part_data_t* out, const md_system_t* sys, md_allocator_i* alloc) {
    MD_ASSERT(out);
    MD_ASSERT(sys);
    MD_ASSERT(alloc);
    MD_ASSERT(out != &sys->part);
    md_part_data_free(out, alloc);
    copy_given_part_types(&out->type, &sys->instance.part_type, alloc);

    const size_t num_res = sys->residue.count;
    if (num_res == 0) return true;

    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    md_allocator_i* temp_arena = md_temp_allocator(temp);

    // The bonds between residues, but those of a metal coordinated by residues: the residue bonded to the one before
    // it (by an atom of a backbone: a cap, a modified residue in a strand, rather than a glycan on a side chain), and
    // the last residue before each which it is bonded to
    uint64_t* bonded_to_prev = make_bitfield(num_res, temp_arena);
    uint64_t* backbone_to_prev = make_bitfield(num_res, temp_arena);
    int32_t* last_bonded_before = md_temp_alloc_array(temp, int32_t, num_res);
    for (size_t c = 0; c < num_res; ++c) last_bonded_before[c] = -1;
    if (sys->bond.count > 0) {
        md_residue_idx_t* atom_res = md_temp_alloc_array(temp, md_residue_idx_t, MD_MAX(1, sys->atom.count));
        md_memset(atom_res, -1, sizeof(md_residue_idx_t) * sys->atom.count);
        for (size_t c = 0; c < num_res; ++c) {
            const md_urange_t r = md_system_residue_atom_range(sys, c);
            for (uint32_t a = r.beg; a < r.end && a < sys->atom.count; ++a) atom_res[a] = (md_residue_idx_t)c;
        }
        md_atom_pair_t pair;
        md_bond_flags_t bflags;
        for (md_bond_walk_t w = md_bond_walk(&sys->bond, 0, sys->bond.count); md_bond_walk_next(&w, &pair, &bflags);) {
            if (!md_bond_is_graph(bflags) || md_bond_kind(bflags) == MD_BOND_KIND_COORDINATE) continue;
            if ((size_t)pair.idx[0] >= sys->atom.count || (size_t)pair.idx[1] >= sys->atom.count) continue;
            const md_residue_idx_t x = atom_res[pair.idx[0]];
            const md_residue_idx_t y = atom_res[pair.idx[1]];
            if (x < 0 || y < 0 || x == y) continue;
            const md_residue_idx_t lo = MD_MIN(x, y), hi = MD_MAX(x, y);
            if (hi - lo == 1) {
                bitfield_set_bit(bonded_to_prev, hi);
                if ((md_atom_flags(&sys->atom, pair.idx[0]) | md_atom_flags(&sys->atom, pair.idx[1])) & MD_ATOM_FLAG_BACKBONE) {
                    bitfield_set_bit(backbone_to_prev, hi);
                }
            }
            last_bonded_before[hi] = MD_MAX(last_bonded_before[hi], lo);
        }
    }

    // The instance of each residue, -1 for one in none: the instances name the parts (their given types), they do not
    // find them
    md_instance_idx_t* res_inst = md_temp_alloc_array(temp, md_instance_idx_t, num_res);
    for (size_t c = 0; c < num_res; ++c) res_inst[c] = -1;
    for (size_t i = 0; i < sys->instance.count; ++i) {
        const md_urange_t r = md_system_instance_residue_range(sys, i);
        for (uint32_t c = r.beg; c < r.end && c < num_res; ++c) res_inst[c] = (md_instance_idx_t)i;
    }

    md_hashmap32_t type_of_key = { .allocator = temp_arena };

    // The parts, by the bonds between consecutive residues and what the residues are
    md_array_push(out->res_offset, 0, alloc);
    {
        uint32_t beg = 0;
        bool run_polymer = residue_kind_is_monomer(md_system_residue_kind(sys, 0));
        for (uint32_t j = 1; j <= (uint32_t)num_res; ++j) {
            bool goes_on = false;
            if (j < num_res) {
                const md_residue_kind_t kj = md_system_residue_kind(sys, j);
                const md_residue_kind_t kp = md_system_residue_kind(sys, j - 1);
                const bool bonded = bitfield_test_bit(bonded_to_prev, j);
                if (kj == MD_RESIDUE_KIND_WATER || kj == MD_RESIDUE_KIND_ION || kp == MD_RESIDUE_KIND_WATER || kp == MD_RESIDUE_KIND_ION) {
                    goes_on = false;
                } else if (residue_kind_is_monomer(kj) && kj == kp) {
                    // A segment of a strand while its backbone is bonded; beads without any bonds while the numbering
                    // runs on by one. Over a break the strand goes on in the next part (md_part_data_t::strand).
                    if (bonded) {
                        goes_on = true;
                    } else if (sys->bond.count == 0 && !mdi_polymer_chain_ends_between(sys, j - 1, j)) {
                        goes_on = md_system_residue_seq_id(sys, j) == md_system_residue_seq_id(sys, j - 1) + 1;
                    }
                } else if (!residue_kind_is_monomer(kj) && !run_polymer) {
                    // Of no polymer: on while bonded to a residue of the run (the branches of a glycan)
                    goes_on = bonded || last_bonded_before[j] >= (int32_t)beg;
                } else {
                    // A cap or a modified residue bonded into a strand by its backbone, not a glycan on a side chain
                    goes_on = bitfield_test_bit(backbone_to_prev, j);
                }
            }
            if (goes_on) {
                run_polymer |= residue_kind_is_monomer(md_system_residue_kind(sys, j));
                continue;
            }
            md_array_push(out->res_offset, j, alloc);
            beg = j;
            if (j < num_res) run_polymer = residue_kind_is_monomer(md_system_residue_kind(sys, j));
        }
    }

    // The types: that of the instance which holds all of the part, where it is of the part's kind (or says no kind),
    // else an inferred one
    const size_t num_parts = md_array_size(out->res_offset) - 1;
    for (size_t p = 0; p < num_parts; ++p) {
        const md_urange_t r = { out->res_offset[p], out->res_offset[p + 1] };
        const md_instance_idx_t inst = res_inst[r.beg];
        const md_part_type_idx_t given = (inst >= 0 && res_inst[r.end - 1] == inst) ? md_system_instance_part_type_idx(sys, (size_t)inst) : -1;
        md_part_type_idx_t type = -1;
        if (given >= 0 && (size_t)given < out->type.count) {
            const md_part_kind_t kind = classify_part(sys, r);
            const md_part_kind_t given_kind = md_part_type_flags_kind(out->type.flags[given]);
            if (given_kind == MD_PART_KIND_UNKNOWN) {
                // A given type which does not say what it is (a polymer entity without _entity_poly)
                out->type.flags[given] = md_part_type_flags_set_kind(out->type.flags[given], kind);
                type = given;
            } else if (given_kind == kind || (md_part_kind_is_nucleic_acid(given_kind) && md_part_kind_is_nucleic_acid(kind))) {
                type = given;
            }
        }
        if (type < 0) type = inferred_part_type(&out->type, sys, &type_of_key, r, alloc);
        md_array_push(out->type_idx, type, alloc);
    }

    // The strands: the segments of a polymer joined over the breaks of its chain, consecutive parts
    md_array_resize(out->strand, num_parts, alloc);
    out->strand_count = 0;
    for (size_t p = 0; p < num_parts; ++p) {
        const md_part_kind_t kind = md_part_type_flags_kind(out->type.flags[out->type_idx[p]]);
        if (!md_part_kind_is_polymer(kind)) {
            out->strand[p] = -1;
            continue;
        }
        const uint32_t first = out->res_offset[p];
        const bool joined = p > 0 && out->strand[p - 1] >= 0 && (md_system_residue_flags(sys, first) & MD_RESIDUE_FLAG_BREAK_BEFORE) &&
            md_part_kind_is_nucleic_acid(kind) == md_part_kind_is_nucleic_acid(md_part_type_flags_kind(out->type.flags[out->type_idx[p - 1]]));
        out->strand[p] = joined ? out->strand[p - 1] : (int32_t)out->strand_count++;
    }

    out->count = md_array_size(out->res_offset) - 1;
    MD_ASSERT(md_array_size(out->type_idx) == out->count);

    md_temp_end(temp);
    return true;
}

// The inferred type of a part found after the others (md_system_split_lipid_parts): the one of its kind and description
// where there is one, else a new one
static md_part_type_idx_t find_inferred_part_type(md_part_type_data_t* types, const md_system_t* sys, md_urange_t residues, md_allocator_i* alloc) {
    const md_part_kind_t kind = classify_part(sys, residues);
    const md_part_type_flags_t flags = md_part_type_flags_set_kind(MD_PART_TYPE_FLAG_INFERRED, kind);
    char buf[64];
    const md_str_t desc = inferred_part_description(buf, sizeof(buf), sys, kind, residues);
    for (size_t t = 0; t < types->count; ++t) {
        if (types->flags[t] == flags && md_str_eq(types->description[t], desc)) return (md_part_type_idx_t)t;
    }
    return md_part_type_data_push(types, MD_STR_LIT(""), flags, desc, alloc);
}

void md_system_split_lipid_parts(md_system_t* sys) {
    MD_ASSERT(sys);
    const size_t num_parts = sys->part.count;
    const size_t num_res = sys->residue.count;
    if (sys->lipid.count == 0 || num_parts == 0 || num_res == 0 || md_array_size(sys->ring.rings) == 0) return;

    md_temp_scope_t temp = md_temp_begin();
    md_allocator_i* temp_arena = md_temp_allocator(temp);

    // The residues of a lipid's core, which hold its tails, and those with a sugar ring
    uint8_t* core  = md_temp_alloc_zero_array(temp, uint8_t, num_res);
    uint8_t* sugar = md_temp_alloc_zero_array(temp, uint8_t, num_res);
    for (size_t t = 0; t < sys->lipid.tail.count; ++t) {
        const md_lipid_span_t atoms = md_lipid_tail_atoms(&sys->lipid, t);
        for (size_t k = 0; k < atoms.count; ++k) {
            const md_residue_idx_t r = md_system_residue_find_by_atom_idx(sys, (size_t)md_lipid_span_at(atoms, k));
            if (r >= 0) core[r] = 1;
        }
    }
    for (size_t i = 0; i < md_array_size(sys->ring.rings); ++i) {
        const md_ring_t* ring = &sys->ring.rings[i];
        if (!(ring->flags & MD_RING_FLAG_SUGAR)) continue;
        for (uint16_t k = 0; k < ring->count; ++k) {
            const md_residue_idx_t r = md_system_residue_find_by_atom_idx(sys, (size_t)ring->atoms[k]);
            if (r >= 0) sugar[r] = 1;
        }
    }

    // The parts anew: one which holds a core residue and is no polymer is cut where its residues turn from glycan (a
    // sugar of no core) to not, or back
    md_array(uint32_t) offset = 0;
    md_array(md_part_type_idx_t) type = 0;
    md_array(int32_t) strand = 0;
    int32_t* first_of = md_temp_alloc_array(temp, int32_t, num_parts);     // The new index of each part's first piece
    md_array_push(offset, 0, temp_arena);
    bool split = false;
    for (size_t p = 0; p < num_parts; ++p) {
        const md_urange_t r = md_system_part_residue_range(sys, p);
        first_of[p] = (int32_t)(md_array_size(offset) - 1);
        bool holds_core = false;
        for (uint32_t c = r.beg; c < r.end && !holds_core; ++c) holds_core = core[c] != 0;
        if (!holds_core || md_part_kind_is_polymer(md_system_part_kind(sys, p))) {
            md_array_push(offset, r.end, temp_arena);
            md_array_push(type, sys->part.type_idx[p], temp_arena);
            md_array_push(strand, md_system_part_strand(sys, p), temp_arena);
            continue;
        }
        uint32_t beg = r.beg;
        for (uint32_t c = r.beg + 1; c <= r.end; ++c) {
            const bool cut = c == r.end || ((sugar[c] && !core[c]) != (sugar[c - 1] && !core[c - 1]));
            if (!cut) continue;
            const md_urange_t piece = { beg, c };
            const bool whole = piece.beg == r.beg && piece.end == r.end;
            md_array_push(offset, c, temp_arena);
            md_array_push(type, whole ? sys->part.type_idx[p] : find_inferred_part_type(&sys->part.type, sys, piece, md_system_derived_alloc(sys)), temp_arena);
            md_array_push(strand, -1, temp_arena);
            split |= !whole;
            beg = c;
        }
    }

    if (split) {
        md_allocator_i* alloc = md_system_derived_alloc(sys);
        const size_t count = md_array_size(type);
        md_array_resize(sys->part.res_offset, count + 1, alloc);
        md_array_resize(sys->part.type_idx, count, alloc);
        md_array_resize(sys->part.strand, count, alloc);
        md_memcpy(sys->part.res_offset, offset, sizeof(uint32_t) * (count + 1));
        md_memcpy(sys->part.type_idx, type, sizeof(md_part_type_idx_t) * count);
        md_memcpy(sys->part.strand, strand, sizeof(int32_t) * count);
        sys->part.count = count;
        // The backbones are of polymer parts, never split: their indices move
        for (size_t i = 0; i < sys->protein_backbone.range.count; ++i) {
            const md_part_idx_t p = sys->protein_backbone.range.part_idx[i];
            if (p >= 0 && (size_t)p < num_parts) sys->protein_backbone.range.part_idx[i] = first_of[p];
        }
        for (size_t i = 0; i < sys->nucleic_backbone.range.count; ++i) {
            const md_part_idx_t p = sys->nucleic_backbone.range.part_idx[i];
            if (p >= 0 && (size_t)p < num_parts) sys->nucleic_backbone.range.part_idx[i] = first_of[p];
        }
        md_system_topology_changed(sys);
    }
    md_temp_end(temp);
}

// The molecules (md_molecule_data_t) are the connected components of the bond graph, joined where the bonds do not
// hold a molecule together (see there).
// Breadth first from seed over the atoms not yet in visited, marking them: the atoms in the order they are reached into
// order, which is the queue, and the atom each was reached from into pred where given (the seed its own). Returns how
// many were reached. The order is by distance from the seed, so the last is as far from it as any.
// The entries of atom a in the connectivity of bd: none without one, as a system without bonds (beads which only links
// hold together, a metal whose bonds are all metallic) may have
static inline md_urange_t conn_range(const md_bond_data_t* bd, int32_t a) {
    const uint32_t* off = bd->explicit_conn.offset;
    return off ? (md_urange_t){ off[a], off[a + 1] } : (md_urange_t){ 0, 0 };
}

static size_t bfs_order(int32_t* order, int32_t* pred, uint64_t* visited, const md_bond_data_t* bond, int32_t seed) {
    size_t n = 0;
    bitfield_set_bit(visited, seed);
    if (pred) pred[seed] = seed;
    order[n++] = seed;
    for (size_t h = 0; h < n; ++h) {
        const int32_t cur = order[h];
        for (md_bond_iter_t it = md_bond_iter(bond, cur); md_bond_iter_has_next(&it); md_bond_iter_next(&it)) {
            const int32_t next = md_bond_iter_atom_index(&it);
            if (bitfield_test_bit(visited, next)) continue;
            bitfield_set_bit(visited, next);
            if (pred) pred[next] = cur;
            order[n++] = next;
        }
    }
    return n;
}

// Whether a bond holds a molecule together (md_molecule_data_t): a bond of the graph, but not a coordination bond
// between two residues, a metal and what surrounds it (the Mg of a GTP with its phosphates and the waters of its shell,
// the Zn of a zinc finger with its cysteines), which are molecules of their own. Unless a topology gives it: a bond
// within one of its molecules, as GROMACS has it. A coordination bond within a residue (the Fe of a heme) holds it.
static bool bond_holds_molecule(const md_system_t* sys, size_t b) {
    if (!sys->bond.explicit_flags) return true;
    const md_bond_flags_t flags = sys->bond.explicit_flags[b];
    if (!md_bond_is_graph(flags)) return false;
    if (md_bond_kind(flags) != MD_BOND_KIND_COORDINATE || md_bond_origin(flags) == MD_BOND_ORIGIN_TOPOLOGY) return true;
    if (!sys->residue.count || !sys->residue.atom_offset) return false;
    const md_atom_pair_t pair = sys->bond.explicit_pairs[b];
    return md_system_residue_find_by_atom_idx(sys, (size_t)pair.idx[0]) == md_system_residue_find_by_atom_idx(sys, (size_t)pair.idx[1]);
}

// The molecules of a topology are whole (md_instance_data_t::mol_type_idx): the atoms of each of its instances, joined
// to the first where nothing else joins them (the two strands of a duplex which martinize-dna writes as one molecule
// type, held together by an elastic network which is no bond of the graph)
static void link_topology_molecules(const md_system_t* sys, int32_t* set, md_array(md_atom_pair_t)* links, md_allocator_i* alloc) {
    if (!sys->instance.mol_type_idx) return;
    const size_t atom_count = md_system_atom_count(sys);
    for (size_t inst = 0; inst < sys->instance.count; ++inst) {
        if (md_system_instance_molecule_type_idx(sys, inst) < 0) continue;
        md_urange_t r = md_system_instance_atom_range(sys, inst);
        if (r.end > atom_count) r.end = (uint32_t)atom_count;
        for (uint32_t a = r.beg + 1; a < r.end; ++a) {
            if (uf_union(set, (int32_t)r.beg, (int32_t)a)) {
                md_atom_pair_t pair = {{ (int32_t)r.beg, (int32_t)a }};
                md_array_push(*links, pair, alloc);
            }
        }
    }
}

// Hierarchy links for coarse grained systems, used where bonds leave the topology disconnected.
//
// md_molecule_data_t is a spanning forest and unwrap only needs each atom's parent to stay within half a cell
// of it, not to be bonded to it. Coarse grained systems frequently have no bonds (md_system_infer skips
// bond inference for them) or have a distance guess that misses stretched ones. So the missing links are
// synthesized from the residue hierarchy instead, WITHOUT looking at coordinates:
//   - within a residue, every bead hangs off the residue's anchor (its backbone bead, else its first bead)
//   - the anchors of consecutive polymer residues (amino acid or nucleotide, same kind, consecutive sequence
//     ids, or of one part whatever their ids when the parts are known) are linked along the chain
// A link is only emitted between atoms that are not already connected, by bonds or by an earlier link, so a
// fully bonded system gets none and the result stays a forest over bonds + links.
//
// Deliberately NOT done: distance based linking. In a dense coarse grained membrane or solvent that percolates
// into one box spanning structure, and unwrapping that is meaningless. Non polymer residues (lipids, sterols)
// are not chained together either - a span of residues may hold hundreds of them in file order, not spatial order.
//
// The links are returned as pairs and never written to sys->bond: they are not bonds, must not be drawn and
// must not feed ring detection.
// UNITS. Residues and molecules are two partitions of the atoms, neither within the other: a molecule may hold several
// residues (a protein), and a residue several molecules, where the data files copies of a molecule as one residue (a
// Bentopy model names all copies of a placed protein, RNA or metabolite as one residue: rm, pm01, miGLU, of up to
// millions of beads). What the links make one molecule of a residue is so its unit: the residue, or each copy of a
// residue of copies.
// The smallest run of a residue's particle types which the residue is copies of, one after the other: its size if
// none shorter is (the prefix function of the types). buf is scratch.
// A residue is copies only past this size: a residue of a force field names its atoms apart (the types of its atoms
// are no run over and over), and a builder which files its copies as one residue files many
#define COPIES_MIN_RESIDUE 32
static uint32_t residue_period(const md_system_t* sys, md_urange_t range, md_array(int32_t)* buf, md_allocator_i* alloc) {
    const uint32_t n = range.end - range.beg;
    if (!sys->atom.type_idx || n == 0) return n;
    const md_particle_type_idx_t* t = sys->atom.type_idx + range.beg;
    md_array_resize(*buf, n, alloc);
    int32_t* pi = *buf;
    pi[0] = 0;
    for (uint32_t i = 1; i < n; ++i) {
        int32_t k = pi[i - 1];
        while (k > 0 && t[i] != t[k]) k = pi[k - 1];
        if (t[i] == t[k]) k += 1;
        pi[i] = k;
    }
    const uint32_t p0 = n - (uint32_t)pi[n - 1];
    if (p0 >= n || n % p0 != 0) return n;
    // Copies are what the bonds keep apart: the least multiple of the run (of the copies of the types) which no bond
    // (of those which hold molecules) crosses, from a copy to the next. A residue of atoms all of one type bonded in a
    // chain is no copies of its atom: its chains are, if any.
    if (sys->bond.count == 0) return p0;
    if (!sys->bond.explicit_conn.offset) return n;
    for (uint32_t p = p0; p < n; p += p0) {
        if (n % p) continue;
        bool apart = true;
        for (uint32_t i = 0; i < n && apart; ++i) {
            const md_urange_t c = conn_range(&sys->bond, (int32_t)(range.beg + i));
            for (uint32_t j = c.beg; j < c.end && apart; ++j) {
                const int32_t o = sys->bond.explicit_conn.atom_idx[j] - (int32_t)range.beg;
                if (o < 0 || (uint32_t)o >= n) continue;    // out of the residue
                if (!bond_holds_molecule(sys, (size_t)sys->bond.explicit_conn.bond_idx[j])) continue;
                apart = (uint32_t)o / p == i / p;
            }
        }
        if (apart) return p;
    }
    return n;
}

static md_array(md_atom_pair_t) synthesize_hierarchy_links(const md_system_t* sys, md_allocator_i* alloc) {
    md_array(md_atom_pair_t) links = 0;
    md_array(int32_t) period_buf = 0;

    const size_t atom_count = md_system_atom_count(sys);
    const size_t res_count = sys->residue.count;
    if (atom_count == 0 || res_count == 0) {
        return links;
    }

    int32_t* set = md_alloc(alloc, sizeof(int32_t) * atom_count);
    for (size_t i = 0; i < atom_count; ++i) set[i] = (int32_t)i;

    for (size_t i = 0; i < sys->bond.count; ++i) {
        if (!bond_holds_molecule(sys, i)) continue;
        const md_atom_pair_t pair = sys->bond.explicit_pairs[i];
        if ((size_t)pair.idx[0] < atom_count && (size_t)pair.idx[1] < atom_count) {
            uf_union(set, pair.idx[0], pair.idx[1]);
        }
    }

    // Part of each residue, -1 when the parts are unknown (md_system_infer infers them before the molecules)
    int32_t* res_part = md_alloc(alloc, sizeof(int32_t) * res_count);
    for (size_t i = 0; i < res_count; ++i) res_part[i] = -1;
    for (size_t p = 0; p < sys->part.count; ++p) {
        md_urange_t range = md_system_part_residue_range(sys, p);
        for (uint32_t ci = range.beg; ci < range.end && ci < res_count; ++ci) {
            res_part[ci] = (int32_t)p;
        }
    }

    int32_t             prev_anchor = -1;
    size_t              prev_res    = 0;
    md_residue_kind_t prev_kind     = MD_RESIDUE_KIND_OTHER;

    for (size_t ci = 0; ci < res_count; ++ci) {
        md_urange_t range = md_system_residue_atom_range(sys, ci);
        if (range.end > atom_count) range.end = (uint32_t)atom_count;
        if (range.beg >= range.end) {
            prev_anchor = -1;
            continue;
        }

        // Its units (UNITS above): the residue, or each copy of a residue of copies
        const uint32_t size = range.end - range.beg;
        const uint32_t period = size >= COPIES_MIN_RESIDUE ? residue_period(sys, range, &period_buf, alloc) : size;

        int32_t anchor = -1;
        for (uint32_t cb = range.beg; cb < range.end; cb += period) {
            const uint32_t ce = cb + period;
            int32_t a = (int32_t)cb;
            for (uint32_t i = cb; i < ce; ++i) {
                if (md_atom_flags(&sys->atom, i) & MD_ATOM_FLAG_BACKBONE) {
                    a = (int32_t)i;
                    break;
                }
            }
            if (anchor < 0) anchor = a;
            for (uint32_t i = cb; i < ce; ++i) {
                if ((int32_t)i != a && uf_union(set, a, (int32_t)i)) {
                    md_atom_pair_t pair = {{ a, (int32_t)i }};
                    md_array_push(links, pair, alloc);
                }
            }
        }

        const md_residue_kind_t ck = md_system_residue_kind(sys, ci);
        const md_residue_kind_t kind = residue_kind_is_monomer(ck) ? ck : MD_RESIDUE_KIND_OTHER;
        // Within a part the residues are of one strand whatever their numbering (a strand goes on over a gap,
        // md_part_infer), as a molecule holds its parts whole; without parts by consecutive numbers
        const bool same_part = res_part[prev_res] >= 0 && res_part[prev_res] == res_part[ci];
        const bool consecutive = !sys->residue.seq_id || md_system_residue_seq_id(sys, ci) == md_system_residue_seq_id(sys, prev_res) + 1;
        if (kind && prev_anchor >= 0 && prev_res + 1 == ci && prev_kind == kind &&
            res_part[prev_res] == res_part[ci] && (same_part || consecutive))
        {
            if (uf_union(set, prev_anchor, anchor)) {
                md_atom_pair_t pair = {{ prev_anchor, anchor }};
                md_array_push(links, pair, alloc);
            }
        }

        prev_anchor = kind ? anchor : -1;
        prev_res    = ci;
        prev_kind   = kind;
    }

    link_topology_molecules(sys, set, &links, alloc);
    return links;
}

// The links which make a molecule whole where its bonds leave it in pieces (see md_molecule_data_t). The atoms of a
// residue are of one molecule: an atom which no bond reaches (the virtual site of a TIP4P water, an ion a file names
// with the residue it sits in) is linked to the first heavy atom of its residue. The residues of a polymer chain are of
// one molecule: over a gap (residues missing from a crystal structure, a chain of a topology whose bonds are not
// given) its two ends are linked. Between the pieces only: a residue or a chain its bonds join gets no link.
static md_array(md_atom_pair_t) synthesize_molecule_links(const md_system_t* sys, md_allocator_i* alloc) {
    md_array(md_atom_pair_t) links = 0;
    const size_t atom_count = md_system_atom_count(sys);
    if (atom_count == 0 || sys->residue.count == 0) return links;

    int32_t* set = md_alloc(alloc, sizeof(int32_t) * atom_count);
    for (size_t i = 0; i < atom_count; ++i) set[i] = (int32_t)i;
    for (size_t i = 0; i < sys->bond.count; ++i) {
        if (!bond_holds_molecule(sys, i)) continue;
        const md_atom_pair_t pair = sys->bond.explicit_pairs[i];
        if ((size_t)pair.idx[0] < atom_count && (size_t)pair.idx[1] < atom_count) {
            uf_union(set, pair.idx[0], pair.idx[1]);
        }
    }

    md_array(int32_t) period_buf = 0;
    for (size_t ci = 0; ci < sys->residue.count; ++ci) {
        md_urange_t range = md_system_residue_atom_range(sys, ci);
        if (range.end > atom_count) range.end = (uint32_t)atom_count;
        if (range.beg >= range.end) continue;
        // Its units (UNITS above): the residue, or each copy of a residue of copies
        const uint32_t size = range.end - range.beg;
        const uint32_t period = size >= COPIES_MIN_RESIDUE ? residue_period(sys, range, &period_buf, alloc) : size;
        for (uint32_t cb = range.beg; cb < range.end; cb += period) {
            const uint32_t ce = cb + period;
            int32_t anchor = -1;
            for (uint32_t i = cb; i < ce && anchor < 0; ++i) {
                if (md_atom_particle_kind(&sys->atom, i) != MD_PARTICLE_VIRTUAL_SITE && md_atom_atomic_number(&sys->atom, i) > MD_Z_H) anchor = (int32_t)i;
            }
            if (anchor < 0) anchor = (int32_t)cb;
            for (uint32_t i = cb; i < ce; ++i) {
                if (uf_union(set, anchor, (int32_t)i)) {
                    md_atom_pair_t pair = {{ anchor, (int32_t)i }};
                    md_array_push(links, pair, alloc);
                }
            }
        }
    }

    // Over the breaks of the chains (CHAIN BREAKS in md_backbone.h), and the residues of a strand of beads without bonds
    // (md_part_infer joins them by their numbering)
    for (size_t ci = 0; ci + 1 < sys->residue.count; ++ci) {
        const bool gap = md_system_residue_flags(sys, ci) & MD_RESIDUE_FLAG_BREAK_AFTER;
        const md_part_idx_t part = md_system_part_find_by_residue_idx(sys, ci);
        const bool strand = part >= 0 && part == md_system_part_find_by_residue_idx(sys, ci + 1) && md_part_kind_is_polymer(md_system_part_kind(sys, (size_t)part));
        if (!gap && !strand) continue;
        const md_urange_t ra = md_system_residue_atom_range(sys, ci);
        const md_urange_t rb = md_system_residue_atom_range(sys, ci + 1);
        if (ra.beg >= ra.end || rb.beg >= rb.end || rb.end > atom_count) continue;
        if (uf_find(set, (int32_t)ra.beg) == uf_find(set, (int32_t)rb.beg)) continue;
        const md_atom_pair_t pair = mdi_chain_gap_link(sys, ci);
        MD_ASSERT(pair.idx[0] >= 0 && pair.idx[1] >= 0);
        uf_union(set, pair.idx[0], pair.idx[1]);
        md_array_push(links, pair, alloc);
    }
    link_topology_molecules(sys, set, &links, alloc);
    return links;
}

// The name of an inferred molecule type: what its parts are ("peptide + NAG-NAG"), a strand once whatever its segments,
// or its formula where it has no parts (an XYZ file), C and H first and the other elements by symbol
static void molecule_type_name(char* buf, size_t cap, const md_system_t* sys, const md_part_idx_t* parts, size_t num_parts, const md_molecule_t* mol) {
    MD_ASSERT(cap > 0);
    buf[0] = '\0';
    int len = 0;
    if (num_parts > 0) {
        const size_t MAX_SHOWN = 3;
        size_t num_items = 0;
        for (size_t i = 0; i < num_parts; ++i) {
            // A segment of the strand of the one before is no item of its own
            const int32_t strand = md_system_part_strand(sys, (size_t)parts[i]);
            if (i > 0 && strand >= 0 && strand == md_system_part_strand(sys, (size_t)parts[i - 1])) continue;
            if (num_items++ >= MAX_SHOWN) continue;
            const md_str_t desc = md_system_part_type_description(sys, (size_t)md_system_part_type_idx(sys, (size_t)parts[i]));
            len += md_snprintf(buf + len, cap - len, "%s" MD_STR_FMT, num_items > 1 ? " + " : "", MD_STR_ARG(desc));
            len = MD_MIN(len, (int)cap - 1);
        }
        if (num_items > MAX_SHOWN) {
            len += md_snprintf(buf + len, cap - len, " + %zu more", num_items - MAX_SHOWN);
        }
        return;
    }

    uint32_t count[MD_Z_Count] = {0};
    for (size_t i = 0; i < mol->count; ++i) {
        const md_atomic_number_t z = md_atom_atomic_number(&sys->atom, (size_t)md_molecule_atom(mol, i));
        if (z < MD_Z_Count) count[z] += 1;
    }
    const md_atomic_number_t first[2] = {MD_Z_C, MD_Z_H};
    for (int k = 0; k < 2; ++k) {
        if (count[MD_Z_C] == 0 && first[k] == MD_Z_H) break;    // Without carbon, H goes in order (Hill)
        const md_atomic_number_t z = first[k];
        if (!count[z]) continue;
        const md_str_t sym = md_atomic_number_symbol(z);
        len += count[z] > 1 ? md_snprintf(buf + len, cap - len, MD_STR_FMT "%u", MD_STR_ARG(sym), count[z]) : md_snprintf(buf + len, cap - len, MD_STR_FMT, MD_STR_ARG(sym));
        len = MD_MIN(len, (int)cap - 1);
        count[z] = 0;
    }
    // The rest by symbol: few elements, a selection each time is cheap
    for (;;) {
        md_atomic_number_t best = 0;
        for (int z = 1; z < MD_Z_Count; ++z) {
            if (count[z] && (!best || md_str_cmp_lex(md_atomic_number_symbol((md_atomic_number_t)z), md_atomic_number_symbol(best)) < 0)) best = (md_atomic_number_t)z;
        }
        if (!best) break;
        const md_str_t sym = md_atomic_number_symbol(best);
        len += count[best] > 1 ? md_snprintf(buf + len, cap - len, MD_STR_FMT "%u", MD_STR_ARG(sym), count[best]) : md_snprintf(buf + len, cap - len, MD_STR_FMT, MD_STR_ARG(sym));
        len = MD_MIN(len, (int)cap - 1);
        count[best] = 0;
    }
    if (len == 0) {
        md_snprintf(buf, cap, "%zu particles", mol->count);
    }
}

// The types of the molecules (md_molecule_type_data_t). The molecule which is all of an instance of a given type (a
// molecule of a topology) is of that type. The others are of inferred types, one for the molecules of one layout: of
// the same part types in the same order, each atom of the same particle type at the same place and each bond between
// the same places (MOLECULE TYPES). The given types come first (md_instance_data_t::mol_type), keeping their indices.
static void infer_molecule_types(md_molecule_data_t* mol, const md_system_t* sys, md_allocator_i* alloc) {
    {
        const md_molecule_type_data_t* type = &sys->instance.mol_type;
        for (size_t i = 0; i < type->count; ++i) md_molecule_type_data_push(&mol->type, type->name[i], type->flags[i], alloc);
    }
    md_array_resize(mol->type_idx, mol->count, alloc);
    if (mol->count == 0) return;

    const size_t atom_count = sys->atom.count;
    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    md_allocator_i* temp_arena = md_temp_allocator(temp);

    int32_t* mol_of_atom = md_temp_alloc_array(temp, int32_t, MD_MAX(1, atom_count));
    for (size_t a = 0; a < atom_count; ++a) mol_of_atom[a] = -1;      // (an atom of no molecule)
    for (size_t m = 0; m < mol->count; ++m) {
        for (uint32_t slot = mol->offset[m]; slot < mol->offset[m + 1]; ++slot) {
            mol_of_atom[mol->atom_idx[slot]] = (int32_t)m;
        }
    }

    // What each molecule is made of: its part types in order (hashed in sequence), and its layout: each atom's particle
    // type at its place, each of its bonds (those which hold it) by its atoms' places and its kind, the places counted
    // from its first atom (summed, in whatever order they are visited; out of the molecule nothing: a structure counts
    // the bonds out of it too, the two Mg of 1fez by what they coordinate, its two chains by what they bind)
    uint64_t* seq_key  = md_temp_alloc_zero_array(temp, uint64_t, mol->count);
    uint64_t* atom_sum = md_temp_alloc_zero_array(temp, uint64_t, mol->count);
    uint64_t* bond_sum = md_temp_alloc_zero_array(temp, uint64_t, mol->count);
    uint32_t* first_part = md_temp_alloc_array(temp, uint32_t, mol->count);
    uint32_t* num_parts  = md_temp_alloc_zero_array(temp, uint32_t, mol->count);
    uint32_t* last_part  = md_temp_alloc_array(temp, uint32_t, mol->count);
    for (size_t m = 0; m < mol->count; ++m) first_part[m] = last_part[m] = UINT32_MAX;

    // A part counts for each molecule it overlaps (UNITS: a part of a residue of copies overlaps each copy), once
    for (size_t p = 0; p < sys->part.count; ++p) {
        const md_urange_t atoms = md_system_part_atom_range(sys, p);
        if (atoms.beg >= atoms.end || atoms.beg >= atom_count) continue;
        const md_part_type_idx_t t = md_system_part_type_idx(sys, p);
        int32_t prev = -1;
        for (uint32_t a = atoms.beg; a < atoms.end && a < atom_count; ++a) {
            const int32_t m = mol_of_atom[a];
            if (m < 0 || m == prev) continue;
            prev = m;
            if (last_part[m] == (uint32_t)p) continue;     // a molecule whose atoms the part's interleave
            last_part[m] = (uint32_t)p;
            seq_key[m] = md_hash64(&t, sizeof(t), seq_key[m] + 1);
            if (first_part[m] == UINT32_MAX) first_part[m] = (uint32_t)p;
            num_parts[m] += 1;
        }
    }
    uint32_t* first = md_temp_alloc_array(temp, uint32_t, mol->count);
    for (size_t m = 0; m < mol->count; ++m) {
        uint32_t lo = UINT32_MAX;
        for (uint32_t slot = mol->offset[m]; slot < mol->offset[m + 1]; ++slot) lo = MD_MIN(lo, (uint32_t)mol->atom_idx[slot]);
        first[m] = lo;
    }
    // an atom's place and type, a bond's places and kind, each hashed (summed per molecule)
    #define LAYOUT_ATOM(la, t) md_hash64((const uint64_t[1]){ ((uint64_t)(la) << 32) | (uint32_t)(t) }, 8, 0x9E3779B97F4A7C15ull)
    #define LAYOUT_BOND(la, lb, f) md_hash64((const uint64_t[2]){ ((uint64_t)MD_MIN(la, lb) << 32) | MD_MAX(la, lb), (uint64_t)((f) & MD_BOND_FLAG_KIND_MASK) }, 16, 0xC2B2AE3D27D4EB4Full)
    if (mol->structure_idx) {
        // The bonds of a molecule are those of the connectivity of its atoms, each once, from its first atom (a copy's
        // its own: a structure is slot by slot, and the slots of two copies may be atoms at other places)
        for (size_t m = 0; m < mol->count; ++m) {
            for (uint32_t slot = mol->offset[m]; slot < mol->offset[m + 1]; ++slot) {
                const int32_t a = mol->atom_idx[slot];
                const md_particle_type_idx_t t = sys->atom.type_idx ? sys->atom.type_idx[a] : 0;
                atom_sum[m] += LAYOUT_ATOM((uint32_t)a - first[m], t);
                const md_urange_t ca = conn_range(&sys->bond, a);
                for (uint32_t j = ca.beg; j < ca.end; ++j) {
                    const md_bond_idx_t b = sys->bond.explicit_conn.bond_idx[j];
                    const md_atom_pair_t pair = sys->bond.explicit_pairs[b];
                    if (pair.idx[0] != a || (size_t)pair.idx[1] >= atom_count || !bond_holds_molecule(sys, (size_t)b)) continue;
                    bond_sum[m] += LAYOUT_BOND((uint32_t)a - first[m], (uint32_t)pair.idx[1] - first[m], (sys->bond.explicit_flags ? sys->bond.explicit_flags[b] : 0));
                }
            }
        }
    } else {
        for (size_t a = 0; a < atom_count; ++a) {
            const int32_t m = mol_of_atom[a];
            if (m < 0) continue;
            const md_particle_type_idx_t t = sys->atom.type_idx ? sys->atom.type_idx[a] : 0;
            atom_sum[m] += LAYOUT_ATOM((uint32_t)a - first[m], t);
        }
        for (size_t b = 0; b < sys->bond.count; ++b) {
            if (!bond_holds_molecule(sys, b)) continue;
            const md_atom_pair_t pair = sys->bond.explicit_pairs[b];
            if ((size_t)pair.idx[0] >= atom_count || (size_t)pair.idx[1] >= atom_count) continue;
            const int32_t m = mol_of_atom[pair.idx[0]];
            if (m < 0) continue;
            bond_sum[m] += LAYOUT_BOND((uint32_t)pair.idx[0] - first[m], (uint32_t)pair.idx[1] - first[m], (sys->bond.explicit_flags ? sys->bond.explicit_flags[b] : 0));
        }
    }
    #undef LAYOUT_ATOM
    #undef LAYOUT_BOND

    md_hashmap32_t type_of_key = { .allocator = temp_arena };
    md_array(md_part_idx_t) parts = 0;
    char name[128];

    for (size_t m = 0; m < mol->count; ++m) {
        md_molecule_t molecule = {0};
        molecule.count  = mol->offset[m + 1] - mol->offset[m];
        molecule.atom   = mol->atom_idx + mol->offset[m];
        molecule.parent = mol->parent_idx + mol->offset[m];

        // All of one instance of a given type
        md_molecule_type_idx_t type = -1;
        if (sys->instance.mol_type_idx && molecule.count > 0) {
            int32_t lo = INT32_MAX, hi = -1;
            for (size_t i = 0; i < molecule.count; ++i) {
                lo = MD_MIN(lo, md_molecule_atom(&molecule, i));
                hi = MD_MAX(hi, md_molecule_atom(&molecule, i));
            }
            const md_instance_idx_t inst = md_system_instance_find_by_atom_idx(sys, (size_t)lo);
            if (inst >= 0) {
                const md_urange_t r = md_system_instance_atom_range(sys, (size_t)inst);
                const md_molecule_type_idx_t given = md_system_instance_molecule_type_idx(sys, (size_t)inst);
                if (given >= 0 && (size_t)given < mol->type.count && r.beg == (uint32_t)lo && r.end == (uint32_t)hi + 1 && r.end - r.beg == molecule.count) {
                    type = given;
                }
            }
        }

        // A copy of a molecule of an inferred type, of the same parts and laid out alike, is of its type (its key is the
        // same; a structure is slot by slot, from a root: the same atoms listed in another order can be one)
        if (type < 0 && mol->structure_idx) {
            const int32_t r = mol->structure_ref[mol->structure_idx[m]];
            if (r != (int32_t)m && seq_key[r] == seq_key[m] && num_parts[r] == num_parts[m] && atom_sum[r] == atom_sum[m] && bond_sum[r] == bond_sum[m] &&
                (mol->type.flags[mol->type_idx[r]] & MD_MOLECULE_TYPE_FLAG_INFERRED)) {
                type = mol->type_idx[r];
            }
        }
        if (type < 0) {
            const size_t n = molecule.count;
            const uint64_t key = md_hash64_combine(md_hash64(&n, sizeof(n), seq_key[m]), md_hash64_combine(atom_sum[m], bond_sum[m]));
            const uint32_t* found = md_hashmap_get(&type_of_key, key);
            if (found) {
                type = (md_molecule_type_idx_t)*found;
            } else {
                // The parts it overlaps, ascending: by its atoms (a part may hold other molecules too, UNITS)
                md_array_shrink(parts, 0);
                for (uint32_t slot = mol->offset[m]; slot < mol->offset[m + 1]; ++slot) {
                    const md_residue_idx_t r = md_system_residue_find_by_atom_idx(sys, (size_t)mol->atom_idx[slot]);
                    const md_part_idx_t p = r >= 0 ? md_system_part_find_by_residue_idx(sys, (size_t)r) : -1;
                    if (p < 0) continue;
                    bool have = false;
                    for (size_t q = 0; q < md_array_size(parts) && !have; ++q) have = parts[q] == p;
                    if (!have) md_array_push(parts, p, temp_arena);
                }
                for (size_t x = 1; x < md_array_size(parts); ++x) {
                    const md_part_idx_t v = parts[x];
                    size_t y = x;
                    while (y > 0 && parts[y - 1] > v) { parts[y] = parts[y - 1]; --y; }
                    parts[y] = v;
                }
                molecule_type_name(name, sizeof(name), sys, parts, md_array_size(parts), &molecule);
                type = md_molecule_type_data_push(&mol->type, md_str_from_cstr(name), MD_MOLECULE_TYPE_FLAG_INFERRED, alloc);
                md_hashmap_add(&type_of_key, key, (uint32_t)type);
            }
        }
        mol->type_idx[m] = type;
    }

    md_temp_end(temp);
}

// ### STRUCTURES ###

// What a bond is to the structure of a molecule: its kind and origin (which decide whether it holds the molecule) and,
// unless perceived, its order and resonance
static inline uint32_t structure_bond_key(md_bond_flags_t f) {
    const uint32_t kind = (uint32_t)f & (MD_BOND_FLAG_KIND_MASK | MD_BOND_FLAG_KIND_GIVEN | MD_BOND_FLAG_ORIGIN_MASK);
    if (f & MD_BOND_FLAG_ORDER_PERCEIVED) return kind;
    return kind | ((uint32_t)f & (MD_BOND_FLAG_ORDER_MASK | MD_BOND_FLAG_RESONANCE_MASK));
}

// The key of the bond of entry j of the connectivity of bd: of no flags where the bonds have none (pairs alone)
static inline uint32_t conn_bond_key(const md_bond_data_t* bd, uint32_t j) {
    return structure_bond_key(bd->explicit_flags ? bd->explicit_flags[bd->explicit_conn.bond_idx[j]] : 0);
}

typedef struct structure_ctx_t {
    const uint32_t*           offset;       // [molecule + 1] Its slots
    const int32_t*            atom_idx;     // [slot]
    const int32_t*            atom_slot;    // [atom]
    const md_bond_data_t*     bond;
    const md_particle_type_idx_t* type;     // [atom] NULL: all of one
    const int32_t*            res_of;       // [atom] The residue, -1 outside of every residue
} structure_ctx_t;

// What slot k of molecule m is bonded to, in its j'th bond: the slot of the molecule, or out of it ~particle type
static inline int64_t structure_partner(const structure_ctx_t* c, uint32_t beg, uint32_t end, int32_t o) {
    const uint32_t s = (uint32_t)c->atom_slot[o];
    if (s >= beg && s < end) return (int64_t)(s - beg);
    return ~(int64_t)(c->type ? c->type[o] : 0);
}

// The residue of an atom within its molecule, from that of the molecule's first slot: (outside << 32 | offset)
static inline uint64_t structure_residue(const structure_ctx_t* c, int32_t a, int32_t a0) {
    const int32_t r = c->res_of[a], r0 = c->res_of[a0];
    if (r < 0) return 1ull << 32;
    return (uint32_t)(r - r0);
}

static bool same_structure(const structure_ctx_t* c, size_t m, size_t r) {
    const uint32_t mb = c->offset[m], me = c->offset[m + 1], rb = c->offset[r], re = c->offset[r + 1];
    if (me - mb != re - rb) return false;
    const int32_t m0 = c->atom_idx[mb], r0 = c->atom_idx[rb];
    for (uint32_t k = 0; k < me - mb; ++k) {
        const int32_t a = c->atom_idx[mb + k], b = c->atom_idx[rb + k];
        if (c->type && c->type[a] != c->type[b]) return false;
        if (structure_residue(c, a, m0) != structure_residue(c, b, r0)) return false;
        const md_urange_t ca = conn_range(c->bond, a), cb = conn_range(c->bond, b);
        const uint32_t ao = ca.beg, bo = cb.beg, n = ca.end - ca.beg;
        if (cb.end - cb.beg != n) return false;
        for (uint32_t j = 0; j < n; ++j) {
            if (structure_partner(c, mb, me, c->bond->explicit_conn.atom_idx[ao + j]) != structure_partner(c, rb, re, c->bond->explicit_conn.atom_idx[bo + j])) return false;
            if (conn_bond_key(c->bond, ao + j) != conn_bond_key(c->bond, bo + j)) return false;
        }
    }
    return true;
}

static uint64_t structure_hash(const structure_ctx_t* c, size_t m) {
    const uint32_t mb = c->offset[m], me = c->offset[m + 1];
    const int32_t m0 = c->atom_idx[mb];
    uint64_t h = md_hash64_combine(0x9E3779B97F4A7C15ull, me - mb);
    for (uint32_t k = 0; k < me - mb; ++k) {
        const int32_t a = c->atom_idx[mb + k];
        const md_urange_t ca = conn_range(c->bond, a);
        h = md_hash64_combine(h, (uint64_t)(c->type ? c->type[a] : 0) << 32 | (ca.end - ca.beg));
        h = md_hash64_combine(h, structure_residue(c, a, m0));
        for (uint32_t j = ca.beg; j < ca.end; ++j) {
            h = md_hash64_combine(h, (uint64_t)structure_partner(c, mb, me, c->bond->explicit_conn.atom_idx[j]));
            h = md_hash64_combine(h, conn_bond_key(c->bond, j));
        }
    }
    return h;
}

uint64_t md_system_molecule_structure_hash(const md_system_t* sys) {
    MD_ASSERT(sys);
    const size_t N = sys->atom.count;
    uint64_t h = md_hash64(&N, sizeof(N), 0x5EED5EED5EED5EEDull);
    if (sys->atom.type_idx) h = md_hash64(sys->atom.type_idx, sizeof(*sys->atom.type_idx) * N, h);
    if (sys->residue.atom_offset) h = md_hash64(sys->residue.atom_offset, sizeof(*sys->residue.atom_offset) * (sys->residue.count + 1), h);
    const size_t B = sys->bond.count;
    h = md_hash64(&B, sizeof(B), h);
    // The pairs, then the flags as the structures see them, a block at a time, of either form (COMPACT)
    md_atom_pair_t pairs[256];
    md_bond_flags_t flags[256];
    uint32_t key[256];
    for (size_t b = 0; b < B; b += 256) {
        const size_t n = MD_MIN(B - b, (size_t)256);
        md_bond_get(pairs, NULL, &sys->bond, b, b + n);
        h = md_hash64(pairs, sizeof(md_atom_pair_t) * n, h);
    }
    for (size_t b = 0; b < B; b += 256) {
        const size_t n = MD_MIN(B - b, (size_t)256);
        md_bond_get(NULL, flags, &sys->bond, b, b + n);
        for (size_t k = 0; k < n; ++k) key[k] = structure_bond_key(flags[k]);
        h = md_hash64(key, sizeof(uint32_t) * n, h);
    }
    return h;
}

bool md_system_molecule_structures_valid(md_system_t* sys) {
    MD_ASSERT(sys);
    md_molecule_data_t* mol = &sys->molecule;
    if (!mol->structure_idx || mol->count == 0 || (!md_molecule_data_compact(mol) && md_array_size(mol->atom_slot) != sys->atom.count)) return false;
    if (mol->topology_version && mol->topology_version == sys->topology_version) return true;
    if (md_system_molecule_structure_hash(sys) != mol->structure_hash) return false;
    mol->topology_version = sys->topology_version;
    return true;
}

// Whether the component of molecule m, in the order its atoms were discovered (comp, from the atom with the lowest
// index), is the previous molecule's (prev) atom for atom: the same particle types and residues of the molecule, each
// atom bonded in the same order to the same atoms of its molecule (by pos, the position in that order), or out of it to
// an atom of the same type, by bonds alike (structure_bond_key); and in the graph the traversal follows, the same. Then
// its traversal is the previous one's atom for atom: the same slots, the same structure.
static bool same_as_previous(const structure_ctx_t* c, const md_bond_data_t* graph, const int32_t* comp, const int32_t* prev, size_t n, int32_t m, const int32_t* mol_of, const int32_t* pos) {
    const md_bond_data_t* bd = c->bond;
    const int32_t a0 = comp[0], b0 = prev[0];
    for (size_t k = 0; k < n; ++k) {
        const int32_t a = comp[k], b = prev[k];
        if (c->type && c->type[a] != c->type[b]) return false;
        if (structure_residue(c, a, a0) != structure_residue(c, b, b0)) return false;
        const md_urange_t ca = conn_range(bd, a), cb = conn_range(bd, b);
        const uint32_t ao = ca.beg, bo = cb.beg, na = ca.end - ca.beg;
        if (cb.end - cb.beg != na) return false;
        for (uint32_t j = 0; j < na; ++j) {
            const int32_t oa = bd->explicit_conn.atom_idx[ao + j], ob = bd->explicit_conn.atom_idx[bo + j];
            const bool ia = mol_of[oa] == m, ib = mol_of[ob] == m - 1;
            if (ia != ib) return false;
            if (ia ? pos[oa] != pos[ob] : (c->type && c->type[oa] != c->type[ob])) return false;
            if (conn_bond_key(bd, ao + j) != conn_bond_key(bd, bo + j)) return false;
        }
        if (graph != bd) {
            const md_urange_t ga = conn_range(graph, a), gb = conn_range(graph, b);
            const uint32_t gao = ga.beg, gbo = gb.beg, gn = ga.end - ga.beg;
            if (gb.end - gb.beg != gn) return false;
            for (uint32_t j = 0; j < gn; ++j) {
                const int32_t oa = graph->explicit_conn.atom_idx[gao + j], ob = graph->explicit_conn.atom_idx[gbo + j];
                if ((mol_of[oa] == m) != (mol_of[ob] == m - 1) || pos[oa] != pos[ob]) return false;
            }
        }
    }
    return true;
}

void md_molecule_data_free(md_molecule_data_t* mol, md_allocator_i* alloc) {
    MD_ASSERT(mol);
    MD_ASSERT(alloc);
    md_array_free(mol->offset, alloc);
    md_array_free(mol->atom_idx, alloc);
    md_array_free(mol->parent_idx, alloc);
    md_array_free(mol->atom_slot, alloc);
    md_array_free(mol->local_offset, alloc);
    md_array_free(mol->local_atom, alloc);
    md_array_free(mol->local_parent, alloc);
    md_array_free(mol->local_slot, alloc);
    md_array_free(mol->type_idx, alloc);
    md_molecule_type_data_free(&mol->type, alloc);
    md_array_free(mol->structure_idx, alloc);
    md_array_free(mol->structure_ref, alloc);
    md_memset(mol, 0, sizeof(*mol));
}

// Whether every molecule is a run of atoms, slot by slot the tree of its structure's reference local to its first atom
// (md_molecule_data_t, COMPACT): then that tree is all there is to keep of it
static bool molecules_compactable(const md_molecule_data_t* mol) {
    if (!mol->structure_idx || !mol->structure_ref || !mol->count) return false;
    for (size_t m = 0; m < mol->count; ++m) {
        const uint32_t beg = mol->offset[m], n = mol->offset[m + 1] - beg;
        const int32_t r = mol->structure_ref[mol->structure_idx[m]];
        const uint32_t rb = mol->offset[r];
        if (mol->offset[r + 1] - rb != n) return false;
        for (uint32_t k = 0; k < n; ++k) {
            const int32_t a = mol->atom_idx[beg + k] - (int32_t)beg, p = mol->parent_idx[beg + k] - (int32_t)beg;
            if (a < 0 || (uint32_t)a >= n || p < 0 || (uint32_t)p >= n) return false;
            if (a != mol->atom_idx[rb + k] - (int32_t)rb || p != mol->parent_idx[rb + k] - (int32_t)rb) return false;
        }
    }
    return true;
}

// What the system keeps of the molecules out, whose explicit arrays are in temporary memory: the trees of their
// structures where they are compact, else the arrays, in alloc
static void molecules_keep(md_molecule_data_t* out, size_t atom_count, md_allocator_i* alloc) {
    int32_t* atom_idx = out->atom_idx, *parent_idx = out->parent_idx, *atom_slot = out->atom_slot;
    out->atom_idx = out->parent_idx = out->atom_slot = NULL;
    const md_molecule_data_t tmp = { .count = out->count, .offset = out->offset, .atom_idx = atom_idx, .parent_idx = parent_idx,
                                     .structure_idx = out->structure_idx, .structure_ref = out->structure_ref };
    if (molecules_compactable(&tmp)) {
        const size_t S = out->structure_count;
        md_array_resize(out->local_offset, S + 1, alloc);
        out->local_offset[0] = 0;
        for (size_t t = 0; t < S; ++t) {
            const int32_t r = out->structure_ref[t];
            out->local_offset[t + 1] = out->local_offset[t] + (out->offset[r + 1] - out->offset[r]);
        }
        const size_t L = out->local_offset[S];
        md_array_resize(out->local_atom, MD_MAX(L, 1), alloc);
        md_array_resize(out->local_parent, MD_MAX(L, 1), alloc);
        md_array_resize(out->local_slot, MD_MAX(L, 1), alloc);
        for (size_t t = 0; t < S; ++t) {
            const int32_t r = out->structure_ref[t];
            const uint32_t rb = out->offset[r], n = out->offset[r + 1] - rb, loc = out->local_offset[t];
            for (uint32_t k = 0; k < n; ++k) {
                const int32_t a = atom_idx[rb + k] - (int32_t)rb;
                out->local_atom[loc + k]   = a;
                out->local_parent[loc + k] = parent_idx[rb + k] - (int32_t)rb;
                out->local_slot[loc + (uint32_t)a] = (int32_t)k;
            }
        }
        return;
    }
    md_array_push_array(out->atom_idx,   atom_idx,   atom_count, alloc);
    md_array_push_array(out->parent_idx, parent_idx, atom_count, alloc);
    md_array_push_array(out->atom_slot,  atom_slot,  atom_count, alloc);
}

void md_molecule_data_expand(const md_molecule_data_t* mol, size_t atom_count, const int32_t** out_atom_idx, const int32_t** out_parent_idx,
                             const int32_t** out_atom_slot, md_allocator_i* alloc) {
    MD_ASSERT(mol);
    if (!md_molecule_data_compact(mol)) {
        if (out_atom_idx)   *out_atom_idx   = mol->atom_idx;
        if (out_parent_idx) *out_parent_idx = mol->parent_idx;
        if (out_atom_slot)  *out_atom_slot  = mol->atom_slot;
        return;
    }
    MD_ASSERT(alloc);
    int32_t* atom_idx   = out_atom_idx   ? md_alloc(alloc, sizeof(int32_t) * MD_MAX(atom_count, 1)) : NULL;
    int32_t* parent_idx = out_parent_idx ? md_alloc(alloc, sizeof(int32_t) * MD_MAX(atom_count, 1)) : NULL;
    int32_t* atom_slot  = out_atom_slot  ? md_alloc(alloc, sizeof(int32_t) * MD_MAX(atom_count, 1)) : NULL;
    for (size_t m = 0; m < mol->count; ++m) {
        const uint32_t beg = mol->offset[m], n = mol->offset[m + 1] - beg, loc = mol->local_offset[mol->structure_idx[m]];
        for (uint32_t k = 0; k < n; ++k) {
            const int32_t a = (int32_t)beg + mol->local_atom[loc + k];
            if (atom_idx)   atom_idx[beg + k] = a;
            if (parent_idx) parent_idx[beg + k] = (int32_t)beg + mol->local_parent[loc + k];
            if (atom_slot)  atom_slot[a] = (int32_t)(beg + k);
        }
    }
    if (out_atom_idx)   *out_atom_idx   = atom_idx;
    if (out_parent_idx) *out_parent_idx = parent_idx;
    if (out_atom_slot)  *out_atom_slot  = atom_slot;
}

bool md_molecule_infer(md_molecule_data_t* out, const md_system_t* sys, md_allocator_i* alloc) {
    MD_ASSERT(out);
    MD_ASSERT(sys);
    MD_ASSERT(alloc);
    MD_ASSERT(out != &sys->molecule);
    md_molecule_data_free(out, alloc);

    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    md_allocator_i* temp_arena = md_temp_allocator(temp);
    md_system_t sys_view;                   // Compact bonds (md_bond_data_t, COMPACT) read as arrays
    sys = md_system_bonds_explicit(&sys_view, sys, temp_arena);

    const size_t atom_count = md_system_atom_count(sys);

    // Reverse map from atom to slot, one entry per atom in the system. Every atom is in one molecule: the slots are as
    // many as the atoms, and made at once rather than grown (the system's allocator is often an arena, which keeps
    // what a growing array leaves behind). The molecules are at most as many: their offsets are copied out at the end.
    // In temporary memory: what the system keeps of them is made at the end, compact where it can be (molecules_keep)
    out->atom_slot  = md_temp_alloc_array(temp, int32_t, MD_MAX(atom_count, 1));
    out->atom_idx   = md_temp_alloc_array(temp, int32_t, MD_MAX(atom_count, 1));
    out->parent_idx = md_temp_alloc_array(temp, int32_t, MD_MAX(atom_count, 1));
    uint32_t* offset = md_temp_alloc_array(temp, uint32_t, atom_count + 1);

    // Which atoms have been assigned to a molecule. Persists across components.
    uint64_t* visited = make_bitfield(atom_count, temp_arena);

    // Reused by the sweeps below. Cleared over the atoms of the current component only, so the cost
    // stays proportional to the component rather than to the system.
    uint64_t* sweep_visited = make_bitfield(atom_count, temp_arena);

    // The atoms of the current component in the order of the first sweep and of the second, and the atom each was
    // reached from in the second and the third. Only the entries of the current component are meaningful.
    int32_t* component = md_temp_alloc_array(temp, int32_t, atom_count);
    int32_t* sweep     = md_temp_alloc_array(temp, int32_t, atom_count);
    int32_t* pred      = md_temp_alloc_array(temp, int32_t, atom_count);

    // The traversal runs over the bonds which hold molecules together (bond_holds_molecule: not the coordination of a
    // metal by other residues), plus hierarchy links for coarse grained systems where bonds leave beads disconnected
    // (see synthesize_hierarchy_links), and otherwise the links which keep a residue and a polymer chain in one molecule
    // where no bond does (see synthesize_molecule_links). The links only shape the forest; sys->bond is untouched.
    const md_bond_data_t* graph = &sys->bond;
    md_bond_data_t link_graph = {0};
    {
        md_array(md_atom_pair_t) links = md_system_is_coarse_grained(sys) ? synthesize_hierarchy_links(sys, temp_arena) : synthesize_molecule_links(sys, temp_arena);
        const size_t num_links = md_array_size(links);
        // The bonds which hold molecules together (bond_holds_molecule): the coordination bonds between residues left out
        size_t num_held = 0;
        for (size_t b = 0; b < sys->bond.count; ++b) num_held += bond_holds_molecule(sys, b);
        if (num_links > 0 || num_held < sys->bond.count) {
            link_graph.count = num_held + num_links;
            md_array_resize(link_graph.explicit_pairs, link_graph.count, temp_arena);
            md_array_resize(link_graph.explicit_flags, link_graph.count, temp_arena);
            if (link_graph.count) md_memset(link_graph.explicit_flags, 0, sizeof(md_bond_flags_t) * link_graph.count);
            size_t n = 0;
            for (size_t b = 0; b < sys->bond.count; ++b) {
                if (!bond_holds_molecule(sys, b)) continue;
                link_graph.explicit_pairs[n] = sys->bond.explicit_pairs[b];
                if (sys->bond.explicit_flags) link_graph.explicit_flags[n] = sys->bond.explicit_flags[b];
                n += 1;
            }
            if (num_links) md_memcpy(link_graph.explicit_pairs + n, links, sizeof(md_atom_pair_t) * num_links);
            md_bond_build_connectivity(&link_graph, atom_count, temp_arena);
            graph = &link_graph;
        }
    }

    // STRUCTURES (md_molecule_data_t), found as the molecules are: a molecule is most often a copy of the one before it
    // (a solvent), which is told from its component as discovered (same_as_previous), and then it takes the slots of
    // that one atom for atom, without the sweeps which find them. Else by the references of the structures it hashes
    // alike with. A system without bonds has them too (beads held by links alone: of their types and residues), but
    // not one whose bonds have no connectivity for every atom, which the molecules could not be found from either.
    const bool structures = sys->bond.count == 0 || (sys->bond.explicit_conn.offset && sys->bond.explicit_conn.offset_count >= atom_count + 1);
    int32_t* res_of     = NULL;     // [atom] Its residue, -1 outside of every residue
    int32_t* mol_of     = NULL;     // [atom] Its molecule, -1 not yet in one
    int32_t* pos        = NULL;     // [atom] Its position in its component as discovered
    int32_t* prev       = NULL;     // The component of the previous molecule as discovered
    int32_t* slot_src   = NULL;     // [slot of the previous molecule] The position of its atom in its component
    int32_t* parent_src = NULL;     // [slot of the previous molecule] The position of the atom it was reached from
    int32_t* structure_of  = NULL;  // [molecule]
    md_array(int32_t) structure_ref = 0;
    md_array(int32_t) next = 0;     // [structure] The next of its hash
    md_hashmap32_t first_of_hash = { .allocator = temp_arena };     // The first structure of a hash
    if (structures) {
        res_of       = md_temp_alloc_array(temp, int32_t, MD_MAX(atom_count, 1));
        mol_of       = md_temp_alloc_array(temp, int32_t, MD_MAX(atom_count, 1));
        pos          = md_temp_alloc_array(temp, int32_t, MD_MAX(atom_count, 1));
        prev         = md_temp_alloc_array(temp, int32_t, MD_MAX(atom_count, 1));
        slot_src     = md_temp_alloc_array(temp, int32_t, MD_MAX(atom_count, 1));
        parent_src   = md_temp_alloc_array(temp, int32_t, MD_MAX(atom_count, 1));
        structure_of = md_temp_alloc_array(temp, int32_t, MD_MAX(atom_count, 1));
        for (size_t a = 0; a < atom_count; ++a) res_of[a] = mol_of[a] = -1;
        for (size_t ci = 0; ci < sys->residue.count && sys->residue.atom_offset; ++ci) {
            const md_urange_t r = md_system_residue_atom_range(sys, ci);
            for (uint32_t a = r.beg; a < r.end && a < atom_count; ++a) res_of[a] = (int32_t)ci;
        }
    }
    // Scratch which the temporary arena could not give (a system too large for its reservation): no molecules rather
    // than writes through null
    if (!offset || !visited || !sweep_visited || !component || !sweep || !pred || (atom_count && !out->atom_slot) ||
        (structures && (!res_of || !mol_of || !pos || !prev || !slot_src || !parent_src || !structure_of))) {
        MD_LOG_ERROR("Molecules: not enough temporary memory for %zu atoms", atom_count);
        out->atom_slot = out->atom_idx = out->parent_idx = NULL;
        md_temp_end(temp);
        md_molecule_data_free(out, alloc);
        return false;
    }
    const structure_ctx_t sc = { .offset = offset, .atom_idx = out->atom_idx, .atom_slot = out->atom_slot, .bond = &sys->bond, .type = sys->atom.type_idx, .res_of = res_of };
    size_t prev_size = 0;

    size_t num_slots = 0;
    offset[0] = 0;
    for (int32_t i = 0; i < (int32_t)atom_count; ++i) {
        if (bitfield_test_bit(visited, i)) continue;

        // Sweep 1: discover the component from an arbitrary seed and note an atom at maximum distance
        // from it. This is the sweep that claims the atoms in 'visited'; the atom list it produces is
        // what lets the following sweeps clear their bits without touching the rest of the system.
        const size_t component_size = bfs_order(component, NULL, visited, graph, i);
        const int32_t m = (int32_t)out->count;
        int32_t* slot_atom = out->atom_idx + num_slots;

        bool copy = false;
        if (structures) {
            for (size_t k = 0; k < component_size; ++k) {
                mol_of[component[k]] = m;
                pos[component[k]] = (int32_t)k;
            }
            copy = m > 0 && prev_size == component_size && same_as_previous(&sc, graph, component, prev, component_size, m, mol_of, pos);
        }
        if (copy) {
            for (size_t k = 0; k < component_size; ++k) {
                slot_atom[k] = component[slot_src[k]];
                out->atom_slot[slot_atom[k]] = (int32_t)(num_slots + k);
                out->parent_idx[num_slots + k] = component[parent_src[k]];
            }
            structure_of[m] = structure_of[m - 1];
            num_slots += component_size;
            out->count += 1;
            offset[out->count] = (uint32_t)num_slots;
            int32_t* t = prev; prev = component; component = t;
            continue;
        }

        // Locate the graph center: the atom whose greatest distance to any other atom in the
        // component is smallest. Standard double sweep - the midpoint of a longest path. Exact for
        // acyclic structures, a close approximation in the presence of rings.
        // Components of two atoms or fewer are their own center.
        int32_t root = i;
        if (component_size > 2) {
            // Sweep 2: from far_a, find the opposite end of the path and the chain leading back
            const int32_t far_a = component[component_size - 1];
            for (size_t k = 0; k < component_size; ++k) bitfield_clear_bit(sweep_visited, component[k]);
            const int32_t far_b = sweep[bfs_order(sweep, pred, sweep_visited, graph, far_a) - 1];

            int length = 0;
            for (int32_t a = far_b; a != pred[a]; a = pred[a]) length += 1;

            root = far_b;
            for (int k = 0; k < length / 2; ++k) root = pred[root];
        }

        // Sweep 3: the component in breadth first order from the root, into its slots, which establishes the
        // slot(parent) < slot(child) invariant md_molecule_data_t documents (the root is its own parent)
        for (size_t k = 0; k < component_size; ++k) bitfield_clear_bit(sweep_visited, component[k]);
        const size_t n = bfs_order(slot_atom, pred, sweep_visited, graph, root);
        for (size_t k = 0; k < n; ++k) {
            out->atom_slot[slot_atom[k]] = (int32_t)(num_slots + k);
            out->parent_idx[num_slots + k] = pred[slot_atom[k]];
        }
        num_slots += n;
        out->count += 1;
        offset[out->count] = (uint32_t)num_slots;

        if (structures) {
            // How the slots follow from the component, for a copy of this one next
            for (size_t k = 0; k < n; ++k) {
                slot_src[k]   = pos[slot_atom[k]];
                parent_src[k] = pos[out->parent_idx[num_slots - n + k]];
            }
            // Its structure: of the references it hashes alike with, else one of its own
            int32_t st = -1;
            const uint64_t h = structure_hash(&sc, (size_t)m);
            const uint32_t* first = md_hashmap_get(&first_of_hash, h);
            int32_t last = -1;
            for (int32_t t = first ? (int32_t)*first : -1; t >= 0; t = next[t]) {
                if (same_structure(&sc, (size_t)m, (size_t)structure_ref[t])) { st = t; break; }
                last = t;
            }
            if (st < 0) {
                st = (int32_t)md_array_size(structure_ref);
                md_array_push(structure_ref, m, temp_arena);
                md_array_push(next, -1, temp_arena);
                if (last >= 0) next[last] = st;
                else md_hashmap_add(&first_of_hash, h, (uint32_t)st);
            }
            structure_of[m] = st;
            prev_size = component_size;
            int32_t* t = prev; prev = component; component = t;
        }
    }
    MD_ASSERT(num_slots == atom_count);
    md_array_resize(out->offset, out->count + 1, alloc);
    md_memcpy(out->offset, offset, (out->count + 1) * sizeof(uint32_t));
    if (structures) {
        out->structure_count = md_array_size(structure_ref);
        md_array_push_array(out->structure_idx, structure_of, out->count, alloc);
        md_array_push_array(out->structure_ref, structure_ref, out->structure_count, alloc);
        out->structure_hash = md_system_molecule_structure_hash(sys);
    }

    infer_molecule_types(out, sys, alloc);
    molecules_keep(out, atom_count, alloc);
    md_temp_end(temp);
    return true;
}

// ### RESIDUE TYPES ###

// The color a new component type starts out with: that of its standard monomer, that of the element of a monatomic
// ion, and otherwise one of its name, the same in every system
static uint32_t residue_type_default_color(const md_system_t* sys, size_t res_idx, md_str_t name, md_residue_kind_t kind, md_monomer_t monomer) {
    if (monomer != MD_MONOMER_NONE) {
        return md_monomer_color(monomer);
    }
    if (kind == MD_RESIDUE_KIND_ION) {
        const md_urange_t range = md_system_residue_atom_range(sys, res_idx);
        const md_atomic_number_t z = range.end > range.beg ? md_atom_atomic_number(&sys->atom, range.beg) : 0;
        if (z) return md_atomic_number_cpk_color(z);
    }
    // The golden ratio spreads the hues of names which hash alike
    const uint32_t h = (uint32_t)md_hash64_str(name, 0) * 0x9E3779B9u;
    const float hue = (float)(h >> 8) * (1.0f / 16777216.0f);
    const md_float3_t rgb = hcl_to_rgb(hue, 0.5f, 0.7f);    // Channels within [0.45, 0.95]
    const uint32_t r = (uint32_t)(MD_CLAMP(rgb.x, 0.0f, 1.0f) * 255.0f + 0.5f);
    const uint32_t g = (uint32_t)(MD_CLAMP(rgb.y, 0.0f, 1.0f) * 255.0f + 0.5f);
    const uint32_t b = (uint32_t)(MD_CLAMP(rgb.z, 0.0f, 1.0f) * 255.0f + 0.5f);
    return (0xFFu << 24) | (b << 16) | (g << 8) | r;
}

void md_system_set_residue_kind(md_system_t* sys, size_t res_idx, md_residue_kind_t kind) {
    MD_ASSERT(sys);
    md_residue_data_t* res = &sys->residue;
    if (res_idx >= res->count) return;
    MD_ASSERT(sys->alloc);
    if (md_array_size(res->type_idx) < res->count) {
        const size_t size = md_array_size(res->type_idx);
        md_array_resize(res->type_idx, res->count, md_system_derived_alloc(sys));
        for (size_t i = size; i < res->count; ++i) res->type_idx[i] = -1;
    }
    const md_label_t name = res->name[res_idx];
    const md_residue_type_idx_t cur = res->type_idx[res_idx];
    if (cur >= 0 && (size_t)cur < res->type.count && res->type.kind[cur] == kind && md_label_eq(res->type.name[cur], name)) return;

    // The type of the residue before it is most often the one (a solvent, a membrane), else one of the types
    md_residue_type_idx_t type_idx = -1;
    const md_residue_type_idx_t prev = res_idx > 0 ? res->type_idx[res_idx - 1] : -1;
    if (prev >= 0 && (size_t)prev < res->type.count && res->type.kind[prev] == kind && md_label_eq(res->type.name[prev], name)) {
        type_idx = prev;
    }
    for (size_t t = 0; t < res->type.count && type_idx < 0; ++t) {
        if (res->type.kind[t] == kind && md_label_eq(res->type.name[t], name)) type_idx = (md_residue_type_idx_t)t;
    }
    if (type_idx < 0) {
        const md_str_t name_str = MD_LABEL_STR(res->name[res_idx]);
        const md_monomer_t monomer = md_monomer_from_residue_name(name_str, kind);
        const uint32_t color = residue_type_default_color(sys, res_idx, name_str, kind, monomer);
        type_idx = md_residue_type_add(&res->type, name_str, kind, monomer, color, md_system_derived_alloc(sys));
    }
    res->type_idx[res_idx] = type_idx;
}

bool md_system_infer_residue_types(md_system_t* sys) {
    MD_ASSERT(sys);
    if (sys->residue.count == 0) return false;
    if (!sys->alloc) {
        MD_LOG_ERROR("System allocator not set");
        return false;
    }
    for (size_t c = 0; c < sys->residue.count; ++c) {
        if (md_system_residue_type_idx(sys, c) < 0) md_system_set_residue_kind(sys, c, MD_RESIDUE_KIND_OTHER);
    }
    return true;
}
