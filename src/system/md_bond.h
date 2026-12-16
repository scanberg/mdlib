#pragma once

#include <stdint.h>
#include <stdbool.h>
#include <md_types.h>
#include <core/md_array.h>
#include <md_atom.h>
#include <core/md_bitset.h>

struct md_system_t;
struct md_system_state_t;
struct md_executor_t;

// Bonds: the bond graph of the atoms and the interactions (md_bond_data_t), and iterating them.

// Bond flags: what a bond is (the CHEMISTRY in the low byte: order, resonance and kind) and where it and its chemistry
// came from (the PROVENANCE above it). Each field is one value or one bit, so every combination describes a case (bar
// the unused values of a field). Only the low byte is part of a bond's identity when comparing structures.
//
//   bit   12        11         10               9-8     7-5    4-3        2-0
//         INACTIVE  KIND_GIVEN ORDER_PERCEIVED  ORIGIN  KIND   RESONANCE  ORDER
//
// CHEMISTRY
//   ORDER      A value in bits 0-2: read it with md_bond_order and write it with md_bond_flags_set_order. 0 is unknown
//              (not perceived, and not given by the file), which is not the same as single. Always 0 for a bond outside
//              of the bond graph.
//   RESONANCE  A value in bits 3-4, at most one of:
//     AROMATIC     In an aromatic ring.
//     DELOCALIZED  Resonance outside of rings: carboxylate, guanidinium, nitro, phosphate, ...
//              Either comes on top of an order which holds one Kekule structure: a benzene bond is AROMATIC with order 1
//              or 2, the two C-O of a carboxylate are DELOCALIZED with orders 2 and 1. Neither is localized. Always
//              localized for a bond outside of the bond graph.
//   KIND       A value in bits 5-7 (md_bond_kind_t): read it with md_bond_kind and write it with md_bond_flags_set_kind.
//              What holds the two atoms together, one kind per bond. Bits 7 and 6 clear: of the bond graph
//              (md_bond_is_graph). Bit 7 set: an interaction, of the second range of md_bond_data_t
//              (md_bond_is_interaction).
//     COVALENT     0x00  A bond of the molecule, also between two metals of a molecule (the Mn-Mn of Mn2(CO)10, the
//                        Mo-Mo of a paddlewheel): whether a bond involves a metal is a question for the elements of its
//                        atoms. Two metal atoms of a metallic phase have a METALLIC bond instead.
//     COORDINATE   0x20  A metal-ligand bond, a covalent bond whose pair of electrons comes from the ligand (dative),
//                        which counts towards the valence of neither atom: every bond between a metal and a non-metal unless its kind was
//                        given (md_system_infer_coordination), and any other bond a file says is one. Whether the ligand
//                        is then an anion (the thiolate of a zinc finger cysteine) is for the perception of its atom to
//                        say (md_chem_perceive), not the bond.
//     ELASTIC      0x40  Not a bond of the molecule but a spring of its force field which holds two particles at a
//                        distance: the elastic network of a coarse grained protein or nucleic acid (the rubber bands of
//                        martinize, ElNeDyn), the restraints of its secondary structure, a restraint between two atoms.
//                        GROMACS writes them as bonds which make no connection (bond types 6, 9 and 10, constraints of
//                        type 2), or as plain bonds (md_system_infer_elastic_bonds). They are kept, as
//                        information, in the first range of md_bond_data_t, and left out of everything which follows
//                        the bonds of a molecule: the connectivity (md_bond_conn_data_t, so md_bond_iter and
//                        md_bond_find), the molecules, rings, chemistry and matching. The representations do not draw
//                        them unless asked to.
//     METALLIC     0x60  Between two atoms of a metallic phase (md_bond_metallic_atoms: a metal in bulk, at a surface,
//                        in a particle), neighbours within its first coordination shell. The bonding of a metal is not
//                        that of a molecule, so like the elastic bonds they are kept in the first range of
//                        md_bond_data_t and left out of everything which follows the bonds of a molecule (the
//                        connectivity, molecules, rings, chemistry, matching, the bonds formed and broken over a run).
//                        Licorice and ball and stick do not draw them; a Bonds representation does (bond(kind=
//                        "metallic")). Inferred only (METALLIC PHASES in md_bond.c).
//     CONTACT      0x80  An interaction of no particular kind: one a user marks between two atoms.
//     HYDROGEN     0xA0  A hydrogen bond, D-H...A. Stored with the hydrogen (or the donor without one) as the first
//                        atom; one a file gives is of the atoms it names, in its order (mmCIF's struct_conn: the donor
//                        and the acceptor, of a base pair, either first).
//     IONIC        0xC0  Between two ions or charged groups: a salt bridge, an ion pair (mmCIF's saltbr).
//     HALOGEN      0xE0  A halogen bond, C-X...A: a halogen and the acceptor of its sigma hole, the halogen first.
//              COVALENT and COORDINATE bonds make up the bond graph, from which the connectivity, the rings, the
//              molecules and the perceived chemistry are derived. CONTACT, HYDROGEN, IONIC and HALOGEN are the
//              interactions, the non-covalent bonds, which md_bond_data_t keeps in a range of their own. Pi stacking
//              and cation-pi are not among them: they are of a ring, not of two atoms.
//
// PROVENANCE
//   ORIGIN           A value in bits 8-9 (md_bond_origin_t): read it with md_bond_origin and write it with
//                    md_bond_flags_set_origin.
//   ORDER_PERCEIVED  The order and the resonance were perceived (md_chem_perceive), not given. A known order without
//                    it was given, by the file or by hand, and stays as it is when the chemistry is perceived again;
//                    one with it is perceived anew. A bond without an order is perceived whether or not it is set, so
//                    a loader which gives orders gets them kept without saying so.
//   KIND_GIVEN       The kind was given, by the file or by hand, and stays as it is when bonds are perceived again: a
//                    bond between a metal and a non-metal a user says is covalent stays covalent. The other way around
//                    from ORDER_PERCEIVED, as a kind has no 'unknown' to tell a given one by: a bond without it has the
//                    kind perception gives it.
//   INACTIVE         Of an edit of the user (md_system_t::bond_edit) only: no bond, but the removal of the bond the data
//                    gives or inference finds of its pair and range (md_bond_key), as neither is certain. Never of a bond
//                    of the system (md_system_t::bond).
typedef enum {
    MD_BOND_FLAG_NONE            = 0,
    MD_BOND_FLAG_ORDER_MASK      = 0x7,     // See md_bond_order
    MD_BOND_FLAG_AROMATIC        = 0x8,     // Resonance: in an aromatic ring
    MD_BOND_FLAG_DELOCALIZED     = 0x10,    // Resonance: outside of rings
    MD_BOND_FLAG_RESONANCE_MASK  = 0x18,
    MD_BOND_FLAG_KIND_MASK       = 0xE0,    // See md_bond_kind
    MD_BOND_FLAG_ORIGIN_MASK     = 0x300,   // See md_bond_origin
    MD_BOND_FLAG_ORDER_PERCEIVED = 0x400,   // The order and the resonance were perceived, not given
    MD_BOND_FLAG_KIND_GIVEN      = 0x800,   // The kind was given, not perceived
    MD_BOND_FLAG_INACTIVE        = 0x1000,  // An edit which removes a bond (md_system_t::bond_edit), no bond
} md_bond_flags_t;

MD_ENUM_FLAGS(md_bond_flags_t)

enum {
    MD_BOND_ORDER_UNKNOWN   = 0,
    MD_BOND_ORDER_SINGLE    = 1,
    MD_BOND_ORDER_DOUBLE    = 2,
    MD_BOND_ORDER_TRIPLE    = 3,
    MD_BOND_ORDER_QUADRUPLE = 4,
};

// Where a bond came from. FILE is 0, so a bond added without saying where it came from counts as given.
typedef enum md_bond_origin_t {
    MD_BOND_ORIGIN_FILE     = 0,    // Given by the file, for some of its atoms (CONECT records, a residue's bonds)
    MD_BOND_ORIGIN_TOPOLOGY = 1,    // A force field topology: all of the bonds of the atoms it covers
    MD_BOND_ORIGIN_USER     = 2,    // Added by hand
    MD_BOND_ORIGIN_INFERRED = 3,    // Inferred from the geometry, and replaced when inferred again
} md_bond_origin_t;

#define MD_BOND_ORDER_SHIFT  0
#define MD_BOND_ORIGIN_SHIFT 8

static inline int md_bond_order(md_bond_flags_t flags) {
    return (int)((flags & MD_BOND_FLAG_ORDER_MASK) >> MD_BOND_ORDER_SHIFT);
}

static inline md_bond_flags_t md_bond_flags_set_order(md_bond_flags_t flags, int order) {
    const unsigned int value = (order < 0 ? 0u : (order > 4 ? 4u : (unsigned int)order)) << MD_BOND_ORDER_SHIFT;
    return (md_bond_flags_t)(((unsigned int)flags & ~(unsigned int)MD_BOND_FLAG_ORDER_MASK) | value);
}

static inline md_bond_origin_t md_bond_origin(md_bond_flags_t flags) {
    return (md_bond_origin_t)(((unsigned int)flags & (unsigned int)MD_BOND_FLAG_ORIGIN_MASK) >> MD_BOND_ORIGIN_SHIFT);
}

static inline md_bond_flags_t md_bond_flags_set_origin(md_bond_flags_t flags, md_bond_origin_t origin) {
    const unsigned int value = ((unsigned int)origin << MD_BOND_ORIGIN_SHIFT) & (unsigned int)MD_BOND_FLAG_ORIGIN_MASK;
    return (md_bond_flags_t)(((unsigned int)flags & ~(unsigned int)MD_BOND_FLAG_ORIGIN_MASK) | value);
}

// What a bond is, the KIND of md_bond_flags_t, in place (not shifted down): see there.
typedef enum md_bond_kind_t {
    MD_BOND_KIND_COVALENT    = 0x00,
    MD_BOND_KIND_COORDINATE  = 0x20,
    MD_BOND_KIND_ELASTIC     = 0x40,
    MD_BOND_KIND_METALLIC    = 0x60,
    MD_BOND_KIND_CONTACT     = 0x80,
    MD_BOND_KIND_HYDROGEN    = 0xA0,
    MD_BOND_KIND_IONIC       = 0xC0,
    MD_BOND_KIND_HALOGEN     = 0xE0,
} md_bond_kind_t;

static inline md_bond_kind_t md_bond_kind(md_bond_flags_t flags) {
    return (md_bond_kind_t)((unsigned int)flags & (unsigned int)MD_BOND_FLAG_KIND_MASK);
}

static inline md_bond_flags_t md_bond_flags_set_kind(md_bond_flags_t flags, md_bond_kind_t kind) {
    const unsigned int mask = (unsigned int)MD_BOND_FLAG_KIND_MASK;
    return (md_bond_flags_t)(((unsigned int)flags & ~mask) | ((unsigned int)kind & mask));
}

// A bond of the bond graph: covalent or coordinate. Elastic and metallic bonds and the interactions are not.
static inline bool md_bond_is_graph(md_bond_flags_t flags) {
    return ((unsigned int)flags & 0xC0u) == 0;
}

// An interaction, a non-covalent bond, of the second range of md_bond_data_t: a contact, a hydrogen, ionic or halogen bond.
static inline bool md_bond_is_interaction(md_bond_flags_t flags) {
    return ((unsigned int)flags & 0x80u) != 0;
}

#ifdef __cplusplus
extern "C" {
#endif

const char* md_bond_origin_name(md_bond_origin_t origin);   // "" for a value out of range

// The word of a kind, as the script and a workspace name it: 'covalent', 'coordinate', 'elastic', 'metallic', 'contact',
// 'hydrogen', 'ionic', 'halogen'.
const char* md_bond_kind_name(md_bond_kind_t kind);

// The words of the kinds, as the script selects them: a bond is of a word when (flags & mask) == value. Each kind of
// md_bond_kind_t has its word (md_bond_kind_name), and two of the words take in several kinds: 'covalent' the bond
// graph, covalent and coordinate bonds (a coordinate bond is a covalent bond whose pair of electrons comes from one
// atom), and 'interaction' the four interactions. A covalent bond is then the one kind no word names alone: 'covalent'
// and not 'coordinate'.
typedef struct md_bond_kind_name_t {
    const char*     name;
    md_bond_flags_t mask;
    md_bond_flags_t value;
} md_bond_kind_name_t;

// The table, in the order above. count receives its length.
const md_bond_kind_name_t* md_bond_kind_names(size_t* count);

#ifdef __cplusplus
}
#endif

// Atom centric representation of bonds: the graph of the molecules, every bond but the elastic ones
// (MD_BOND_KIND_ELASTIC), which are springs of the force field and connect nothing. Whatever follows bonds through it
// (md_bond_iter, md_bond_find, the molecules, rings and chemistry) leaves them out.
typedef struct md_bond_conn_data_t {
    size_t count;
    md_atom_idx_t* atom_idx; // Indices to the 'other' atoms
    md_bond_idx_t* bond_idx; // Indices to the bonds
    // The offsets into the atom_idx and bond_idx for each atom.
    // Consequently offset_count should be atom count + 1
    size_t offset_count;
    uint32_t* offset;
} md_bond_conn_data_t;

// Bond centric representation, in two ranges of the same arrays:
//   [0, count)                              the bond graph, covalent and coordinate bonds, and the bonds outside of it
//                                           which the connectivity leaves out: the elastic bonds (MD_BOND_KIND_ELASTIC),
//                                           springs of the force field, and the metallic bonds (MD_BOND_KIND_METALLIC)
//   [count, count + interaction_count)      the persistent interactions (md_bond_is_interaction): contacts,
//                                           hydrogen, ionic and halogen bonds a file gives or a user marks
// Whatever walks the bonds as the graph (the connectivity, rings, molecules, perception, matching, bonds formed and
// broken over a run) reads the first range only, by count, and leaves the elastic and metallic bonds out. The arrays
// hold both ranges, so they are uploaded as one. A bond index names a bond in either range: md_bond_pair and
// md_system_bond_flags take both. Made by md_bond_merge in md_system_infer, which then perceives their kinds and orders
// in place; no bond is added or removed here, but by the edits of the core (md_system_bond_insert, md_system_bond_remove)
// and inference again. md_bond_find finds a bond of the graph, md_bond_find_interaction one of the second range. Bonds computed for a frame
// (bonds formed, hydrogen bonds found) are never here: they are a bond set of their own (md_bond_delta_t, the script).
//
// Within each range the bonds come by how stable they are: those given (the files and the topology, in their order),
// then the inferred (by their atoms, whatever the threads of the search), then the user's (in the order of the edits).
// So a bond's index changes only when bonds as stable as it or more do: a given bond's only when the files do or an
// edit removes a given one before it, an inferred bond's when the bonds are inferred again, a user's when bonds are
// edited; the interactions follow the whole first range, so a bond added to it moves them on by one.
//
// ### COMPACT ###
//
// Copies of a molecule have the same bonds, so they are held once (md_bond_data_compact): where the molecules are runs
// of atoms (md_molecule_data_t, COMPACT), md_bond_compact gives each molecule, a unit, a template of its bonds in
// indices local to its first atom, one template for all the copies of a structure whose bonds and flags are alike and one
// of its own for a copy which differs. The bonds of the graph then come first, by unit and within it by its template:
//   [0, compact_count)                      the graph, from the templates
//   [compact_count, count)                  the elastic and metallic bonds, in explicit_pairs from index 0
//   [count, count + interaction_count)      the interactions, in explicit_pairs after them
// and the connectivity is the templates'. Held explicitly, compact_count is 0 and explicit_pairs, explicit_flags and
// explicit_conn are all of the bonds, as md_bond_merge makes them. Read the bonds through md_bond_pair,
// md_bond_flags and md_bond_iter, which serve both; md_bond_data_expand gives arrays of either.
typedef struct md_bond_data_t {
    size_t count;                   // Bonds of the first range: the graph, the elastic and the metallic bonds
    size_t interaction_count;       // Interactions, the second range
    size_t compact_count;           // Bonds of the templates (COMPACT): those before the explicit ones
    md_atom_pair_t*  explicit_pairs;    // [count + interaction_count - compact_count]: bond compact_count + i at i
    md_bond_flags_t* explicit_flags;    // [count + interaction_count - compact_count]
    md_bond_conn_data_t explicit_conn;  // Connectivity of the graph, without the elastic bonds, when not compact

    // COMPACT: the units (molecules) and the templates of their bonds
    size_t    unit_count;
    uint32_t* unit_atom;            // [unit_count + 1] first atom of unit u
    uint32_t* unit_bond;            // [unit_count + 1] first bond of unit u
    uint32_t* unit_tmpl;            // [unit_count] its template
    uint32_t* atom_page;            // [atoms / MD_BOND_ATOM_PAGE + 2] the unit of each page's first atom
    size_t    tmpl_count;
    uint32_t* tmpl_atom;            // [tmpl_count + 1] first local atom of template t, in tmpl_conn_offset
    uint32_t* tmpl_bond;            // [tmpl_count + 1] first bond of template t, in tmpl_pairs and tmpl_flags
    uint32_t* tmpl_conn_offset;     // [tmpl_atom[tmpl_count] + 1] of each local atom, in tmpl_conn_atom and _bond
    int32_t*  tmpl_conn_atom;       // the other atom, local to the unit's first
    int32_t*  tmpl_conn_bond;       // the bond, local to the template's first
    md_atom_pair_t*  tmpl_pairs;    // local to the unit's first atom
    md_bond_flags_t* tmpl_flags;
} md_bond_data_t;

#define MD_BOND_ATOM_PAGE 16

// A list of bonds: records of pairs and their flags, in an order of no meaning, without ranges or connectivity. What
// the data gives of a system and the user's edits of its bonds (md_system_t::given_bond, ::bond_edit), and what
// md_bond_infer finds: md_bond_merge makes the bonds of the system (md_bond_data_t) of them.
//
// COMPACT (md_bond_list_compact): the bonds given of a system inferred, held once for each copy of a molecule alike, as
// the bonds are (md_bond_data_t). The records then come unit by unit, a unit a run of atoms (a molecule's) whose records
// are those of a template, local to the unit's first atom: record i of unit u, unit_rec[u] <= i < unit_rec[u + 1], is
// record tmpl_rec[unit_tmpl[u]] + i - unit_rec[u] of the templates with unit_atom[u] added to its atoms. pairs and flags
// are NULL then and count is the number of records; md_bond_list_expand gives them as arrays, in their order. A list
// is changed explicit only (md_bond_list_push, md_bond_list_remove, md_bond_list_clear).
typedef struct md_bond_list_t {
    md_array(md_atom_pair_t)  pairs;
    md_array(md_bond_flags_t) flags;    // [pairs]

    size_t           count;             // COMPACT: the records
    size_t           unit_count;        // the units with records
    uint32_t*        unit_atom;         // [unit_count] the first atom
    uint32_t*        unit_rec;          // [unit_count + 1] the first record
    uint32_t*        unit_tmpl;         // [unit_count]
    size_t           tmpl_count;
    uint32_t*        tmpl_rec;          // [tmpl_count + 1] the first record of a template, in tmpl_pairs
    md_atom_pair_t*  tmpl_pairs;        // local to the unit's first atom
    md_bond_flags_t* tmpl_flags;
} md_bond_list_t;

// The bonds of an atom, of either form (COMPACT): the other atom is atom[i] + atom_base, the bond bond[i] + bond_base,
// its flags flags[bond[i]]
typedef struct md_bond_iter_t {
    const md_bond_data_t* data;
	uint32_t i;
    uint32_t end_idx;
    const md_atom_idx_t*   atom;
    const md_bond_idx_t*   bond;
    const md_bond_flags_t* flags;
    int32_t atom_base;
    int32_t bond_base;
} md_bond_iter_t;

static inline bool md_bond_data_compact(const md_bond_data_t* b) { return b->unit_atom != NULL; }

// Whether the bonds have connectivity, of either form: what md_bond_iter and md_bond_find need
static inline bool md_bond_has_conn(const md_bond_data_t* b) { return b && (b->unit_atom != NULL || b->explicit_conn.offset != NULL); }

// The unit (COMPACT) of an atom: its page tells where to look
static inline uint32_t md_bond_unit_of_atom(const md_bond_data_t* b, uint32_t atom) {
    const uint32_t p = atom / MD_BOND_ATOM_PAGE;
    uint32_t lo = b->atom_page[p], hi = b->atom_page[p + 1];
    while (lo < hi) {
        const uint32_t mid = (lo + hi + 1) >> 1;
        if (b->unit_atom[mid] <= atom) lo = mid; else hi = mid - 1;
    }
    return lo;
}

// The unit (COMPACT) of a bond of the templates
static inline uint32_t md_bond_unit_of_bond(const md_bond_data_t* b, uint32_t bond) {
    uint32_t lo = 0, hi = (uint32_t)b->unit_count - 1;
    while (lo < hi) {
        const uint32_t mid = (lo + hi + 1) >> 1;
        if (b->unit_bond[mid] <= bond) lo = mid; else hi = mid - 1;
    }
    return lo;
}

#ifdef __cplusplus
extern "C" {
#endif

static inline md_bond_iter_t md_bond_iter(const md_bond_data_t* bond_data, size_t atom_idx) {
    md_bond_iter_t it = {0};
    if (!bond_data) return it;
    if (bond_data->unit_atom) {
        if (atom_idx >= bond_data->unit_atom[bond_data->unit_count]) return it;
        const uint32_t u = md_bond_unit_of_atom(bond_data, (uint32_t)atom_idx);
        const uint32_t t = bond_data->unit_tmpl[u];
        const uint32_t g = bond_data->tmpl_atom[t] + ((uint32_t)atom_idx - bond_data->unit_atom[u]);
        it.data = bond_data;
        it.i = bond_data->tmpl_conn_offset[g];
        it.end_idx = bond_data->tmpl_conn_offset[g + 1];
        it.atom = bond_data->tmpl_conn_atom;
        it.bond = bond_data->tmpl_conn_bond;
        it.flags = bond_data->tmpl_flags + bond_data->tmpl_bond[t];
        it.atom_base = (int32_t)bond_data->unit_atom[u];
        it.bond_base = (int32_t)bond_data->unit_bond[u];
    } else if (bond_data->explicit_conn.offset && atom_idx + 1 < bond_data->explicit_conn.offset_count) {
        it.data = bond_data;
        it.i = bond_data->explicit_conn.offset[atom_idx];
		it.end_idx = bond_data->explicit_conn.offset[atom_idx + 1];
        it.atom = bond_data->explicit_conn.atom_idx;
        it.bond = bond_data->explicit_conn.bond_idx;
        it.flags = bond_data->explicit_flags;
    }
    return it;
}

// This is not something which should be done frequently. The elastic and metallic bonds (md_bond_is_graph) are left out.
void md_bond_build_connectivity(md_bond_data_t* in_out_bond, size_t atom_count, md_allocator_i* alloc);

// Frees the arrays of the bond data, allocated with alloc, and empties it
void md_bond_data_free(md_bond_data_t* bond, md_allocator_i* alloc);

// ### BOND LISTS ###

static inline bool md_bond_list_is_compact(const md_bond_list_t* list) {
    return list->unit_rec != NULL;
}

static inline size_t md_bond_list_count(const md_bond_list_t* list) {
    MD_ASSERT(list);
    return md_bond_list_is_compact(list) ? list->count : md_array_size(list->pairs);
}

static inline void md_bond_list_push(md_bond_list_t* list, md_atom_idx_t atom_idx_a, md_atom_idx_t atom_idx_b, md_bond_flags_t flags, md_allocator_i* alloc) {
    MD_ASSERT(list);
    MD_ASSERT(alloc);
    MD_ASSERT(!md_bond_list_is_compact(list));
    const md_atom_pair_t pair = {{ atom_idx_a, atom_idx_b }};
    md_array_push(list->pairs, pair, alloc);
    md_array_push(list->flags, flags, alloc);
}

// The last record takes the place of the one removed
static inline void md_bond_list_remove(md_bond_list_t* list, size_t idx) {
    MD_ASSERT(list);
    MD_ASSERT(!md_bond_list_is_compact(list));
    const size_t count = md_array_size(list->pairs);
    MD_ASSERT(idx < count);
    list->pairs[idx] = list->pairs[count - 1];
    list->flags[idx] = list->flags[count - 1];
    md_array_shrink(list->pairs, count - 1);
    md_array_shrink(list->flags, count - 1);
}

static inline void md_bond_list_clear(md_bond_list_t* list) {
    MD_ASSERT(list);
    MD_ASSERT(!md_bond_list_is_compact(list));
    md_array_shrink(list->pairs, 0);
    md_array_shrink(list->flags, 0);
}

static inline void md_bond_list_free(md_bond_list_t* list, md_allocator_i* alloc) {
    MD_ASSERT(list);
    md_array_free(list->pairs, alloc);
    md_array_free(list->flags, alloc);
    md_array_free(list->unit_atom, alloc);
    md_array_free(list->unit_rec, alloc);
    md_array_free(list->unit_tmpl, alloc);
    md_array_free(list->tmpl_rec, alloc);
    md_array_free(list->tmpl_pairs, alloc);
    md_array_free(list->tmpl_flags, alloc);
    md_memset(list, 0, sizeof(*list));
}

// The list compact (COMPACT), its units the molecules (md_molecule_data_t, COMPACT): where each record is within a
// molecule and they come molecule by molecule, in the order of the molecules. False otherwise, and out untouched.
bool md_bond_list_compact(md_bond_list_t* out, const md_bond_list_t* list, const struct md_molecule_data_t* mol, md_allocator_i* alloc);

// The records of list as arrays, in their order: into alloc where it is compact, else out is list (no copy)
void md_bond_list_expand(md_bond_list_t* out, const md_bond_list_t* list, md_allocator_i* alloc);

// The range of a bond of flags a pair has one bond of: 0 of the first range of md_bond_data_t but the elastic bonds, 1
// the elastic bonds (which stand in for no bond of the molecule), 2 the interactions
static inline uint32_t md_bond_range(md_bond_flags_t flags) {
    return md_bond_is_interaction(flags) ? 2 : md_bond_kind(flags) == MD_BOND_KIND_ELASTIC ? 1 : 0;
}

// The pair and the range of a bond of flags (md_bond_range), as one: a pair has one bond of each range. The atoms in
// either order.
static inline uint64_t md_bond_key(md_atom_pair_t pair, md_bond_flags_t flags) {
    const uint64_t range = md_bond_range(flags);
    const uint32_t lo = (uint32_t)(pair.idx[0] < pair.idx[1] ? pair.idx[0] : pair.idx[1]);
    const uint32_t hi = (uint32_t)(pair.idx[0] < pair.idx[1] ? pair.idx[1] : pair.idx[0]);
    return (range << 62) | ((uint64_t)lo << 31) | hi;
}

// The record of the list of the pair and the range of a bond of flags (md_bond_key), active or not as flags is
// (MD_BOND_FLAG_INACTIVE), or -1
md_bond_idx_t md_bond_list_find(const md_bond_list_t* list, md_atom_idx_t atom_idx_a, md_atom_idx_t atom_idx_b, md_bond_flags_t flags);

// The number of bonds of the graph an atom has
static inline size_t md_bond_conn_count(const md_bond_data_t* bond_data, size_t atom_idx) {
    MD_ASSERT(bond_data);
    const md_bond_iter_t it = md_bond_iter(bond_data, atom_idx);
    return it.end_idx - it.i;
}

static inline bool md_bond_iter_has_next(const md_bond_iter_t* it) {
    MD_ASSERT(it);
    return it->i < it->end_idx;
}

static inline void md_bond_iter_next(md_bond_iter_t* it) {
    MD_ASSERT(it);
    it->i += 1;
}

static inline md_atom_idx_t md_bond_iter_atom_index(const md_bond_iter_t* it) {
    MD_ASSERT(it);
	return it->atom[it->i] + it->atom_base;
}

static inline md_atom_idx_t md_bond_iter_bond_index(const md_bond_iter_t* it) {
    MD_ASSERT(it);
    return it->bond[it->i] + it->bond_base;
}

static inline uint32_t md_bond_iter_bond_flags(const md_bond_iter_t* it) {
    MD_ASSERT(it);
    return it->flags ? it->flags[it->bond[it->i]] : (md_bond_flags_t)0;
}

// The bond of the graph between two atoms (covalent or coordinate), or -1: whether the two are bonded. Found through
// the connectivity, so neither an elastic bond nor a bond inserted since it was last built is found.
static inline md_bond_idx_t md_bond_find(const md_bond_data_t* bond_data, md_atom_idx_t atom_idx_a, md_atom_idx_t atom_idx_b) {
    MD_ASSERT(bond_data);
	md_bond_iter_t it = md_bond_iter(bond_data, atom_idx_a);
    while (md_bond_iter_has_next(&it)) {
        md_atom_idx_t other_atom_idx = md_bond_iter_atom_index(&it);
        if (other_atom_idx == atom_idx_b) {
            return md_bond_iter_bond_index(&it);
        }
        md_bond_iter_next(&it);
	}
	return -1;
}

// The interaction between two atoms (an index in the second range of md_bond_data_t), or -1. An atom pair has one bond
// at most, of the graph (md_bond_find) or an interaction.
static inline md_bond_idx_t md_bond_find_interaction(const md_bond_data_t* bond_data, md_atom_idx_t atom_idx_a, md_atom_idx_t atom_idx_b) {
    MD_ASSERT(bond_data);
    // They are few and have no connectivity
    const size_t end = bond_data->count + bond_data->interaction_count;
    for (size_t i = bond_data->count; i < end; ++i) {
        const md_atom_pair_t p = bond_data->explicit_pairs[i - bond_data->compact_count];
        if ((p.idx[0] == atom_idx_a && p.idx[1] == atom_idx_b) || (p.idx[0] == atom_idx_b && p.idx[1] == atom_idx_a)) {
            return (md_bond_idx_t)i;
        }
    }
	return -1;
}

static inline md_atom_pair_t md_bond_pair(const md_bond_data_t* bond_data, md_bond_idx_t bond_idx) {
    MD_ASSERT(bond_data);
    if (bond_idx >= 0 && (size_t)bond_idx < bond_data->compact_count) {
        const uint32_t u = md_bond_unit_of_bond(bond_data, (uint32_t)bond_idx);
        const uint32_t t = bond_data->unit_tmpl[u];
        md_atom_pair_t p = bond_data->tmpl_pairs[bond_data->tmpl_bond[t] + ((uint32_t)bond_idx - bond_data->unit_bond[u])];
        p.idx[0] += (int32_t)bond_data->unit_atom[u];
        p.idx[1] += (int32_t)bond_data->unit_atom[u];
        return p;
    }
    if (bond_idx >= 0 && (size_t)bond_idx < bond_data->count + bond_data->interaction_count) {
        return bond_data->explicit_pairs[(size_t)bond_idx - bond_data->compact_count];
    }
    md_atom_pair_t invalid_pair = { -1, -1 };
    return invalid_pair;
}

// The flags of a bond of either range, of either form (COMPACT); none for an index out of range
static inline md_bond_flags_t md_bond_flags(const md_bond_data_t* bond_data, md_bond_idx_t bond_idx) {
    MD_ASSERT(bond_data);
    if (bond_idx >= 0 && (size_t)bond_idx < bond_data->compact_count) {
        const uint32_t u = md_bond_unit_of_bond(bond_data, (uint32_t)bond_idx);
        const uint32_t t = bond_data->unit_tmpl[u];
        return bond_data->tmpl_flags[bond_data->tmpl_bond[t] + ((uint32_t)bond_idx - bond_data->unit_bond[u])];
    }
    if (bond_data->explicit_flags && bond_idx >= 0 && (size_t)bond_idx < bond_data->count + bond_data->interaction_count) {
        return bond_data->explicit_flags[(size_t)bond_idx - bond_data->compact_count];
    }
    return (md_bond_flags_t)0;
}

// The interactions (the second range) as arrays, of either form: explicit in both, after the bonds of the first range
// which are not compact. NULL without them.
static inline const md_atom_pair_t* md_bond_interaction_pairs(const md_bond_data_t* bond_data) {
    return bond_data->interaction_count && bond_data->explicit_pairs ? bond_data->explicit_pairs + (bond_data->count - bond_data->compact_count) : NULL;
}
static inline const md_bond_flags_t* md_bond_interaction_flags(const md_bond_data_t* bond_data) {
    return bond_data->interaction_count && bond_data->explicit_flags ? bond_data->explicit_flags + (bond_data->count - bond_data->compact_count) : NULL;
}

// The bonds [beg, end) one after the other, of either form (COMPACT), in O(1) each:
//   md_atom_pair_t p; md_bond_flags_t f;
//   for (md_bond_walk_t w = md_bond_walk(&sys->bond, 0, sys->bond.count); md_bond_walk_next(&w, &p, &f);) { bond w.idx - 1 }
typedef struct md_bond_walk_t {
    const md_bond_data_t* data;
    size_t   idx;
    size_t   end;
    uint32_t unit;
} md_bond_walk_t;

static inline md_bond_walk_t md_bond_walk(const md_bond_data_t* bond_data, size_t beg, size_t end) {
    md_bond_walk_t w = { bond_data, beg, MD_MIN(end, bond_data->count + bond_data->interaction_count), 0 };
    if (beg < bond_data->compact_count) w.unit = md_bond_unit_of_bond(bond_data, (uint32_t)beg);
    return w;
}

static inline bool md_bond_walk_next(md_bond_walk_t* w, md_atom_pair_t* out_pair, md_bond_flags_t* out_flags) {
    if (w->idx >= w->end) return false;
    const md_bond_data_t* b = w->data;
    const size_t i = w->idx++;
    if (i < b->compact_count) {
        while (b->unit_bond[w->unit + 1] <= i) w->unit += 1;
        const uint32_t t = b->unit_tmpl[w->unit];
        const size_t k = b->tmpl_bond[t] + (i - b->unit_bond[w->unit]);
        if (out_pair) {
            const int32_t base = (int32_t)b->unit_atom[w->unit];
            *out_pair = b->tmpl_pairs[k];
            out_pair->idx[0] += base;
            out_pair->idx[1] += base;
        }
        if (out_flags) *out_flags = b->tmpl_flags[k];
    } else {
        if (out_pair) *out_pair = b->explicit_pairs[i - b->compact_count];
        if (out_flags) *out_flags = b->explicit_flags ? b->explicit_flags[i - b->compact_count] : (md_bond_flags_t)0;
    }
    return true;
}

// The pairs and flags of the bonds [beg, end) (either range, either form) into out_pairs and out_flags (either may be
// NULL): a walk of the units, not a search per bond
void md_bond_get(md_atom_pair_t* out_pairs, md_bond_flags_t* out_flags, const md_bond_data_t* bond_data, size_t beg, size_t end);

// The connectivity of bonds given as arrays (the first bond_count of pairs and flags, the elastic bonds left out), in
// alloc: what md_bond_data_expand builds, for one that holds the arrays without it
void md_bond_conn_build(md_bond_conn_data_t* conn, const md_atom_pair_t* pairs, const md_bond_flags_t* flags, size_t bond_count, size_t atom_count, md_allocator_i* alloc);

// The bonds held explicitly, of either form: a copy of the data whose explicit arrays and connectivity are all of the
// bonds, in alloc (a temporary scope's, typically); for data already explicit, the data itself, nothing allocated. Free
// nothing of it but what alloc frees.
void md_bond_data_expand(md_bond_data_t* out, const md_bond_data_t* bond_data, size_t atom_count, md_allocator_i* alloc);

// The bonds compact (COMPACT), where the molecules are runs of atoms which hold all of their bonds of the graph: the
// templates and the explicit rest into alloc. False, and out untouched, where they cannot be.
struct md_molecule_data_t;
bool md_bond_compact(md_bond_data_t* out, const md_bond_data_t* bond_data, const struct md_molecule_data_t* mol, size_t atom_count, md_allocator_i* alloc);

// The explicit data (count, interaction_count, the arrays) of bond_data copied into alloc: what md_system_infer keeps
// of bonds it cannot make compact
void md_bond_data_copy(md_bond_data_t* out, const md_bond_data_t* bond_data, md_allocator_i* alloc);

static inline void md_bond_conn_clear(md_bond_conn_data_t* conn_data) {
    MD_ASSERT(conn_data);
    conn_data->count = 0;
    md_array_shrink(conn_data->atom_idx, 0);
    md_array_shrink(conn_data->bond_idx, 0);

    conn_data->offset_count = 0;
    md_array_shrink(conn_data->offset, 0);
}

static inline void md_bond_data_clear(md_bond_data_t* bond_data) {
    MD_ASSERT(bond_data);

    bond_data->count = 0;
    bond_data->interaction_count = 0;
    MD_ASSERT(!md_bond_data_compact(bond_data));
    md_array_shrink(bond_data->explicit_pairs, 0);
    md_array_shrink(bond_data->explicit_flags, 0);
    md_bond_conn_clear(&bond_data->explicit_conn);
}

static inline bool md_atom_is_connected_to_atomic_numbers(const md_atom_data_t* atom_data, const md_bond_data_t* bond_data, size_t atom_idx, const md_atomic_number_t z_list[], size_t z_count) {
    MD_ASSERT(bond_data);
    MD_ASSERT(atom_data);
    MD_ASSERT(atom_idx < atom_data->count);
    bool found = false;
    md_bond_iter_t it = md_bond_iter(bond_data, atom_idx);
    while (md_bond_iter_has_next(&it) && !found) {
        md_atom_idx_t other_atom_idx = md_bond_iter_atom_index(&it);
        md_atomic_number_t other_z = md_atom_atomic_number(atom_data, other_atom_idx);
        for (size_t i = 0; i < z_count; ++i) {
            if (other_z == z_list[i]) {
                found = true;
                break;
            }
        }
        md_bond_iter_next(&it);
    }
    return found;
}

// ### INFERENCE ###
// What is written is out, allocated with alloc; the system is read and never written. out is not the system's own
// (&sys->bond): md_system_infer gives the system the result, or the caller does (md_bond_data_free the old, assign).

// The bonds of the atoms of the system from the coordinates of state alone, every one of origin
// MD_BOND_ORIGIN_INFERRED: the bonds the system has are not looked at (md_bond_merge puts them together). Atoms are bonded by their covalent radii (derived from the element). The atoms of a metallic phase (a
// metal in bulk, at a surface or in a particle) are bonded to the metal atoms of their first coordination shell by
// metallic bonds and to nothing else, and a halogen bonded to a non-metal coordinates no metal (METALLIC PHASES in
// md_bond.c). Coarse grained systems (md_system_is_coarse_grained) are bonded as their Martini topologies are: a residue
// whose beads are those of a residue of the Martini force fields has the bonds of its topology, any other amino acid or
// nucleotide a minimum spanning tree of its beads with its rings. The backbone bead of each residue is bonded to that of
// the next unless the numbering starts over, and cysteines are bridged (infer_coarse_grained_bonds in md_martini.c). The
// pairs within reach are found on the threads of the executor (NULL: the calling thread), and the bonds come out the
// same whatever the threads. False, and out empty, when state has no coordinates.
bool md_bond_infer(md_bond_list_t* out, const struct md_system_t* sys, const struct md_system_state_t* state, md_allocator_i* alloc, const struct md_executor_t* executor);

// The bonds of a system (md_bond_data_t, with their connectivity over atom_count atoms) of those the data gives, the
// user's edits and those inferred (md_bond_infer), any of which may be NULL. In each range (md_bond_data_t) the
// inferred come first, then those given, then the user's, each in its order. An edit which removes a bond
// (MD_BOND_FLAG_INACTIVE) takes the bond given or inferred of its pair and range away (md_bond_key); one which adds a
// bond is kept, and the bond given or inferred of its pair goes. An inferred bond is left out between two atoms of
// complete (md_atom_data_t::bonds_complete; NULL: of none), and where it would duplicate a pair given a bond (an
// interaction included: a pair has one bond, and that one was given). An elastic bond, which is no bond of the
// molecule, takes no other bond's place.
void md_bond_merge(md_bond_data_t* out, const md_bond_list_t* given, const md_bond_list_t* edits, const md_bond_list_t* inferred, const uint8_t* complete, size_t atom_count, md_allocator_i* alloc);

// The atoms of the metallic phases: those of the metallic bonds (MD_BOND_KIND_METALLIC, METALLIC PHASES in md_bond.c).
// out[i] is 1 for such an atom and 0 for any other, of atom_count atoms. Returns how many there are.
size_t md_bond_metallic_atoms(uint8_t* out, const md_bond_data_t* bond, size_t atom_count);

// Marks every bond between a metal and a non-metal MD_BOND_KIND_COORDINATE, whatever its origin, unless its kind was
// given (MD_BOND_FLAG_KIND_GIVEN), and returns how many it marked. md_system_infer does it for each system.
size_t md_system_infer_coordination(struct md_system_t* sys);

// Marks the bonds of a coarse grained topology which hold a protein or nucleic acid in shape without being bonds of it
// MD_BOND_KIND_ELASTIC, and returns how many it marked: an elastic network (ElNeDyn, the rubber bands of martinize) and
// the restraints of secondary structure, when they are written as plain bonds (bond type 1), as they are as often as
// not. Between two residues of a chain (amino acids or nucleotides, beads) a Martini topology has the link from the last
// backbone bead of one to the first of the next (BB to BB, BB3 to BB1, and BB2 to BB1 as well in Martini 3 RNA), a
// disulfide (the SC1 of two cysteines), and the bond which closes a cyclic chain; every other bond between beads of
// two residues of a chain is elastic. Bonds within a residue, and to anything other than amino acids and nucleotides,
// are left as they are. Needs the kinds of the residues and the backbone beads (md_system_infer_residue_flags),
// and rebuilds the connectivity when it marks any. md_system_infer does it for each system, after the kinds of the
// residues.
size_t md_system_infer_elastic_bonds(struct md_system_t* sys);

// Grows mask by the bonds (their connectivity, over atom_count atoms) up to extent bonds from the atoms it holds (at
// most 255). viable_mask (optional) keeps the growth within it.
void md_bond_mask_grow(struct md_bitmask_t* mask, const md_bond_data_t* bond, size_t atom_count, size_t extent, const struct md_bitset_t* viable_mask);

// ### BONDS FORMED AND BROKEN ###
// The bonds of a state against the bond graph of the system, which is the reference topology: the bonds of the graph
// broken in the state, and the bonds formed in it which the system does not have. What the bonds of the state are is
// the graph without the broken bonds and with the formed ones; the system is not changed. Only the bonds of a scope are
// looked at, those with an atom in it (so a bond to an atom just outside of it forms too): outside of it the bonds of
// the state are those of the graph.
//
// The rules are those of md_bond_infer, with a band around their cutoffs so that a bond does not flicker
// from frame to frame as it vibrates near one: a bond of the graph breaks only beyond (1 + tolerance) times its cutoff,
// and a pair forms a bond only within (1 - tolerance) times it. Measured against the graph rather than an earlier state,
// so the bonds of a state are those of that state alone, whatever was evaluated before it.
//   - Only the bonds of the breakable origins break. A bond a user added stays, and by default so does one of a force
//     field topology, which holds throughout a classical simulation.
//   - A formed bond is limited by what its atoms can take (md_bond_infer prunes the same way). A bond of
//     the graph counts against that while it is within its cutoff, but not once it is stretched beyond it on its way to
//     breaking: a bond forming as another breaks (a proton moving, the transition state of a substitution) shows both
//     for the frames it takes, while two atoms which clash in the reference do not bond in every frame.
//   - A pair with an interaction in the system forms no bond: what was given of it stands.
//   - The metallic bonds neither break nor form: two atoms of a metallic phase (atoms of metallic bonds, md_bond_metallic_atoms) are
//     left out.
//     What touches the phase has its bonds to it here only, formed in the frames where it is close enough, as it
//     moves across a surface.
//   - A halogen bonded to a non-metal in the state, by a bond of the graph which is not broken or by one formed,
//     forms no coordination bond.
//   - A coarse grained system has no bonds formed or broken: its bonds come from templates, not distances.
typedef struct md_bond_delta_t {
    md_bitset_t      broken;        // Bonds of the graph broken in the state: indices into sys->bond, in [0, count)
    size_t           num_formed;
    md_atom_pair_t*  formed_pair;   // [num_formed] Pairs bonded in the state which have no bond in the system, each the
                                    // lower atom first, sorted
    md_bond_flags_t* formed_flags;  // [num_formed] Covalent or coordinate, of order unknown and origin inferred
} md_bond_delta_t;

#define MD_BOND_DELTA_TOLERANCE 0.1f
#define MD_BOND_DELTA_BREAKABLE ((1u << MD_BOND_ORIGIN_FILE) | (1u << MD_BOND_ORIGIN_INFERRED))

typedef struct md_bond_delta_desc_t {
    const md_bitset_t* scope;       // The atoms whose bonds are looked at, NULL for all of them
    float    tolerance;             // Half the width of the band around the cutoffs, as a fraction of them: [0, 0.5).
                                    // MD_BOND_DELTA_TOLERANCE is what to use without a reason for another
    uint32_t breakable;             // The origins whose bonds may break, a mask of 1 << md_bond_origin_t:
                                    // MD_BOND_DELTA_BREAKABLE (a file's and those inferred) without a reason for another
} md_bond_delta_desc_t;

// The delta of a state, written to out and allocated with alloc. False, with an empty delta, when the state has no
// coordinates (or not those of the system) or the system is coarse grained.
bool md_bond_delta_compute(md_bond_delta_t* out, const struct md_system_t* sys, const struct md_system_state_t* state, const md_bond_delta_desc_t* desc, md_allocator_i* alloc);
void md_bond_delta_free(md_bond_delta_t* delta, md_allocator_i* alloc);

#ifdef __cplusplus
}
#endif
