#pragma once

#include <stdint.h>
#include <stdbool.h>
#include <stddef.h>
#include <md_types.h>
#include <core/md_common.h>

struct md_system_t;
struct md_allocator_i;

struct md_allocator_i;

// Lipids: the heads and tails of each lipid molecule.

// What a tail of a lipid is (md_lipid_data_t)
typedef enum md_lipid_tail_kind_t {
    MD_LIPID_TAIL_CHAIN     = 0,    // A hydrocarbon chain: acyl, alkyl, alkenyl or sphingoid, branched or not (phytanyl).
                                    // It hangs off a head, or spans two (the chains of a bolalipid).
    MD_LIPID_TAIL_SKELETON  = 1,    // The fused ring system of a sterol, with its side chain
} md_lipid_tail_kind_t;

// LIPIDS (md_lipid_infer): the anatomy of each lipid molecule, its heads and its tails.
//
// A tail is a hydrocarbon part of the molecule which hangs off the rest of it at one point: an acyl, alkyl or sphingoid
// chain (MD_LIPID_TAIL_CHAIN), or the fused ring skeleton of a sterol with its side chain (MD_LIPID_TAIL_SKELETON). A
// chain which hangs between two points spans them: the chains of a bolalipid, which join its two heads. A head is a
// connected part of what is not a tail, so a lipid has one head, a bolalipid two. For an atomistic lipid the tails are
// found from the bonds alone (carbons bonded to carbons and hydrogens only), whatever the atoms are named; for a
// coarse grained (Martini) lipid from the names of its beads.
//
// Each tail has a SPINE: its atoms (heavy atoms or beads) in order along it, from where it hangs off its head out to its
// tip (or, for a spanning chain, on to where it joins its other head). Methyl branches and the atoms of the rings off the
// shortest way through a skeleton are not on it. The spine is what a spline of the tail follows.
//
// A lipid is a molecule, residues bonded to each other wherever they are in the system (a lipid split into head and
// tails, as the AMBER lipids are, is one; so is a lipid A whose acyl chains are ligands of their own), all of them
// MD_RESIDUE_KIND_LIPID. Of a molecule of several residues which holds a lipid and more (a glycolipid or a
// lipopolysaccharide whose sugars are residues of their own, a PEG lipid whose monomers are), the lipid is the
// residues which hold the tails and those between them, and the residues bonded to these: the head group of a
// residue of its own, the first sugar of a glycolipid, the first Kdo of a lipid A. The rest of the molecule is attached
// to the lipid but no part of it, nor of its heads, and keeps its kind. Every lipid molecule of the system is here, also
// one whose heads and tails could not be found (a lipid by name in a system without bonds): it has none. The atoms of
// the tails: md_lipid_tail_atom_mask.
// TEMPLATES. Lipids alike have the same anatomy relative to their first atom and first residue: it is held once, a
// template, and each lipid is its template and these two (a membrane of millions of lipids holds a few dozen
// templates). A lipid is the same as any other of its template atom for atom, as found: the templates are of what is
// found, whatever the lipids are named. Read through the accessors, which give the indices of the system: a range of
// them is a span, its indices local to its base (md_lipid_span_at).
//
// The heads and tails are numbered over all lipids: those of lipid i are head_offset[i] .. head_offset[i + 1] and
// tail_offset[i] .. tail_offset[i + 1].
typedef struct md_lipid_data_t {
    size_t count;                       // Lipid molecules
    uint32_t* head_offset;              // [count + 1] The heads of lipid i are head_offset[i] .. head_offset[i + 1]
    uint32_t* tail_offset;              // [count + 1] Its tails, tail_offset[i] .. tail_offset[i + 1]
    uint32_t* tmpl;                     // [count] Its template
    int32_t*  atom_base;                // [count] Its first atom: the atoms of its template are local to it
    int32_t*  res_base;                 // [count] Its first residue: the residues of its template are local to it

    struct { size_t count; } head;      // All heads
    struct { size_t count; } tail;      // All tails

    struct {
        size_t count;
        uint32_t* res_offset;           // [count + 1] The residues of template t: res[res_offset[t] .. res_offset[t + 1]]
        int32_t*  res;                  // Local, ascending within a lipid (not necessarily consecutive)
        uint32_t* head_offset;          // [count + 1] Its heads (index into the heads of the templates)
        uint32_t* tail_offset;          // [count + 1] Its tails (index into the tails of the templates)

        uint32_t* head_atom_offset;     // [heads + 1] The atoms of each head: head_atom[head_atom_offset[h] .. [h + 1]]
        int32_t*  head_atom;            // The heavy atoms (beads) of each head, local, ascending

        uint32_t* spine_offset;         // [tails + 1] The spine of each tail, in order from its head
        int32_t*  spine;                // Local
        uint32_t* tail_atom_offset;     // [tails + 1] All atoms of each tail (branches and hydrogens too)
        int32_t*  tail_atom;            // Local, ascending
        int32_t*  anchor_beg;           // [tails] The atom of the head the tail hangs off (the carbonyl C of an ester,
                                        // a GL bead), local
        int32_t*  anchor_end;           // [tails] The atom of the other head a spanning chain joins, local;
                                        // MD_LIPID_NO_ANCHOR for a free tip
        uint32_t* head_beg;             // [tails] The head the tail hangs off, of the lipid's (0 its first)
        uint32_t* head_end;             // [tails] The head a spanning chain joins, UINT32_MAX for a free tip
        md_lipid_tail_kind_t* kind;     // [tails]
    } templ;
} md_lipid_data_t;

#define MD_LIPID_NO_ANCHOR INT32_MIN

// A range of indices of the system: idx[k] + base for k < count (md_lipid_span_at)
typedef struct md_lipid_span_t {
    const int32_t* idx;
    size_t  count;
    int32_t base;
} md_lipid_span_t;

static inline int32_t md_lipid_span_at(md_lipid_span_t s, size_t k) { return s.idx[k] + s.base; }

#ifdef __cplusplus
extern "C" {
#endif

// Frees the lipids of a system (allocated from alloc, the system's) and leaves them empty
void md_lipid_data_free(md_lipid_data_t* lipid, struct md_allocator_i* alloc);

// The range i of offset[0 .. count] which holds value: the last with offset[i] <= value (empty ranges before it skipped)
static inline int32_t md_lipid_offset_find(const uint32_t* offset, size_t count, size_t value) {
    if (!offset || count == 0 || value < offset[0] || value >= offset[count]) return -1;
    size_t lo = 0, hi = count;
    while (hi - lo > 1) {
        const size_t mid = lo + (hi - lo) / 2;
        if (offset[mid] <= value) lo = mid; else hi = mid;
    }
    return (int32_t)lo;
}

// The lipid of a head and of a tail, -1 for an index out of range
static inline int32_t md_lipid_of_head(const md_lipid_data_t* lipid, size_t head_idx) {
    return head_idx < lipid->head.count ? md_lipid_offset_find(lipid->head_offset, lipid->count, head_idx) : -1;
}
static inline int32_t md_lipid_of_tail(const md_lipid_data_t* lipid, size_t tail_idx) {
    return tail_idx < lipid->tail.count ? md_lipid_offset_find(lipid->tail_offset, lipid->count, tail_idx) : -1;
}

// The residues of a lipid: an empty span when the index is out of range
static inline md_lipid_span_t md_lipid_residues(const md_lipid_data_t* lipid, size_t lipid_idx) {
    MD_ASSERT(lipid);
    md_lipid_span_t s = {0};
    if (lipid_idx < lipid->count) {
        const uint32_t t = lipid->tmpl[lipid_idx];
        s.idx   = lipid->templ.res + lipid->templ.res_offset[t];
        s.count = lipid->templ.res_offset[t + 1] - lipid->templ.res_offset[t];
        s.base  = lipid->res_base[lipid_idx];
    }
    return s;
}

static inline size_t md_lipid_residue_count(const md_lipid_data_t* lipid, size_t lipid_idx) {
    return md_lipid_residues(lipid, lipid_idx).count;
}

// The index of a head (tail) in the heads (tails) of the templates, and the lipid's base atom; -1 out of range
static inline int64_t md_lipid__head_templ(const md_lipid_data_t* lipid, size_t head_idx, int32_t* base) {
    const int32_t l = md_lipid_of_head(lipid, head_idx);
    if (l < 0) return -1;
    *base = lipid->atom_base[l];
    return (int64_t)lipid->templ.head_offset[lipid->tmpl[l]] + (int64_t)(head_idx - lipid->head_offset[l]);
}
static inline int64_t md_lipid__tail_templ(const md_lipid_data_t* lipid, size_t tail_idx, int32_t* base, int32_t* lipid_idx) {
    const int32_t l = md_lipid_of_tail(lipid, tail_idx);
    if (l < 0) return -1;
    *base = lipid->atom_base[l];
    if (lipid_idx) *lipid_idx = l;
    return (int64_t)lipid->templ.tail_offset[lipid->tmpl[l]] + (int64_t)(tail_idx - lipid->tail_offset[l]);
}

// The heavy atoms (beads) of a head, ascending
static inline md_lipid_span_t md_lipid_head_atoms(const md_lipid_data_t* lipid, size_t head_idx) {
    MD_ASSERT(lipid);
    md_lipid_span_t s = {0};
    const int64_t h = md_lipid__head_templ(lipid, head_idx, &s.base);
    if (h >= 0) {
        s.idx   = lipid->templ.head_atom + lipid->templ.head_atom_offset[h];
        s.count = lipid->templ.head_atom_offset[h + 1] - lipid->templ.head_atom_offset[h];
    }
    return s;
}

static inline size_t md_lipid_head_atom_count(const md_lipid_data_t* lipid, size_t head_idx) {
    return md_lipid_head_atoms(lipid, head_idx).count;
}

// The spine of a tail, in order from its head
static inline md_lipid_span_t md_lipid_tail_spine(const md_lipid_data_t* lipid, size_t tail_idx) {
    MD_ASSERT(lipid);
    md_lipid_span_t s = {0};
    const int64_t t = md_lipid__tail_templ(lipid, tail_idx, &s.base, NULL);
    if (t >= 0) {
        s.idx   = lipid->templ.spine + lipid->templ.spine_offset[t];
        s.count = lipid->templ.spine_offset[t + 1] - lipid->templ.spine_offset[t];
    }
    return s;
}

static inline size_t md_lipid_tail_spine_size(const md_lipid_data_t* lipid, size_t tail_idx) {
    return md_lipid_tail_spine(lipid, tail_idx).count;
}

// All atoms of a tail (branches and hydrogens too), ascending
static inline md_lipid_span_t md_lipid_tail_atoms(const md_lipid_data_t* lipid, size_t tail_idx) {
    MD_ASSERT(lipid);
    md_lipid_span_t s = {0};
    const int64_t t = md_lipid__tail_templ(lipid, tail_idx, &s.base, NULL);
    if (t >= 0) {
        s.idx   = lipid->templ.tail_atom + lipid->templ.tail_atom_offset[t];
        s.count = lipid->templ.tail_atom_offset[t + 1] - lipid->templ.tail_atom_offset[t];
    }
    return s;
}

static inline size_t md_lipid_tail_atom_count(const md_lipid_data_t* lipid, size_t tail_idx) {
    return md_lipid_tail_atoms(lipid, tail_idx).count;
}

// What a tail is, MD_LIPID_TAIL_CHAIN for an index out of range
static inline md_lipid_tail_kind_t md_lipid_tail_kind(const md_lipid_data_t* lipid, size_t tail_idx) {
    int32_t base;
    const int64_t t = md_lipid__tail_templ(lipid, tail_idx, &base, NULL);
    return t >= 0 ? lipid->templ.kind[t] : MD_LIPID_TAIL_CHAIN;
}

// The atom of the head a tail hangs off; -1 out of range
static inline md_atom_idx_t md_lipid_tail_anchor_beg(const md_lipid_data_t* lipid, size_t tail_idx) {
    int32_t base;
    const int64_t t = md_lipid__tail_templ(lipid, tail_idx, &base, NULL);
    return t >= 0 ? lipid->templ.anchor_beg[t] + base : -1;
}

// The atom of the other head a spanning chain joins, -1 for a free tip
static inline md_atom_idx_t md_lipid_tail_anchor_end(const md_lipid_data_t* lipid, size_t tail_idx) {
    int32_t base;
    const int64_t t = md_lipid__tail_templ(lipid, tail_idx, &base, NULL);
    return t >= 0 && lipid->templ.anchor_end[t] != MD_LIPID_NO_ANCHOR ? lipid->templ.anchor_end[t] + base : -1;
}

// The head (of all heads) a tail hangs off; UINT32_MAX out of range
static inline uint32_t md_lipid_tail_head_beg(const md_lipid_data_t* lipid, size_t tail_idx) {
    int32_t base, l;
    const int64_t t = md_lipid__tail_templ(lipid, tail_idx, &base, &l);
    return t >= 0 ? lipid->head_offset[l] + lipid->templ.head_beg[t] : UINT32_MAX;
}

// The head a spanning chain joins, UINT32_MAX for a free tip
static inline uint32_t md_lipid_tail_head_end(const md_lipid_data_t* lipid, size_t tail_idx) {
    int32_t base, l;
    const int64_t t = md_lipid__tail_templ(lipid, tail_idx, &base, &l);
    return t >= 0 && lipid->templ.head_end[t] != UINT32_MAX ? lipid->head_offset[l] + lipid->templ.head_end[t] : UINT32_MAX;
}

// ### INFERENCE ###

// The lipids of the system (md_lipid_data_t): every lipid molecule, its heads and tails. A molecule (a run of consecutive residues bonded to each other, none of them an amino
// acid, a nucleotide, water or an ion) whose residues are lipids by name gets the tails found in it. One whose
// residues are not is a lipid by its structure when it has a polar head and a hydrocarbon chain of at least 8 carbons
// or the skeleton of a sterol (atomistic molecules only): lipids of
// names nothing knows (the 3 letter names of PDB files, the codes of the PDB, lipids split into several residues).
// Tails are found from the bonds alone for atoms, and from the names of the beads (the conventions of the Martini
// lipidomes) for coarse grained lipids. Requires the classified residues, the bonds for the heads and tails and for
// the molecules of several residues (without them a lipid is its residue), and for sterols the rings.
// Into out (allocated with alloc, never &sys->lipid); the system is read and never written: the kinds of the residues
// follow from the lipids, md_system_infer_lipid_kinds.
bool md_lipid_infer(md_lipid_data_t* out, const struct md_system_t* sys, struct md_allocator_i* alloc);

// The kinds of the residues from the lipids of the system (sys->lipid): the residues of a lipid are
// MD_RESIDUE_KIND_LIPID (lipids of names nothing knows, found by their structure), and a residue of kind LIPID which is
// of no lipid now is MD_RESIDUE_KIND_OTHER, unless it is a lipid by its name (md_resname_lipid) or a coarse grained
// one (its kind is the force field's): a lipid by its structure alone stays one only while it is found to be one.
void md_system_infer_lipid_kinds(struct md_system_t* sys);

// The atoms of the tails of the lipids: out[i] is 1 for an atom of a tail, 0 for any other, of atom_count atoms.
// Returns how many there are.
size_t md_lipid_tail_atom_mask(uint8_t* out, const md_lipid_data_t* lipid, size_t atom_count);

#ifdef __cplusplus
}
#endif
