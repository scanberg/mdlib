#include <md_gl_mol.h>
#include <md_gl_cartoon_internal.h>

#include <core/md_common.h>
#include <core/md_log.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_bitset.h>
#include <core/md_executor.h>
#include <core/md_unitcell.h>
#include <core/md_vec_math.h>

#include <md_system.h>
#include <md_atom.h>
#include <md_bond.h>
#include <md_chem.h>
#include <md_ring.h>
#include <md_backbone.h>

#include <float.h>
#include <math.h>

// The high tier (md_gl_mol.h): what there is to draw of a system, and how a representation of it is made of primitives. There
// is no GL in here.

// ### STYLES ###
//
// Each stick of a molecule has the kind of its bond, which is its style in the batches: what that looks like is up to the
// representation (bond_styles).

enum {
    KIND_PLAIN = 0,
    KIND_DOUBLE,
    KIND_TRIPLE,
    KIND_ELASTIC,
    KIND_METALLIC,
    KIND_COORDINATE,
    KIND_HYDROGEN,
    KIND_CONTACT,
    KIND_IONIC,
    KIND_HALOGEN,
    KIND_PARTNER,       // The dashed line beside a delocalized bond
    KIND_COUNT,
};
MD_STATIC_ASSERT(KIND_COUNT <= MD_GL_MAX_STICK_STYLES, "A style per kind");

#define NONE UINT32_MAX

// The radius of a stick and of a ball at a scale of 1 (Ångström, and of the radius of the atom)
#define STICK_RADIUS 0.2f
#define BALL_SCALE   0.2f

// The rim of the rings of nucleic acids, and how thick the plate within it is relative to it
#define RIM_RADIUS   0.2f
#define RIM_PLATE    0.6f

// How far the sticks of a multiple bond reach (md_gl_sticks_t spread): within the stick, so that their ends stay within the joints
// of a licorice, or further, as balls are larger
#define SPREAD_LICORICE       1.0f
#define SPREAD_BALL_AND_STICK 1.3f

// Relative to the radius r of the sticks, so the look holds at any scale. Under minification the dashes blend into lines whose
// weight (radius times coverage) falls by about a third from one kind to the next (0.50, 0.34, 0.23, 0.17, 0.11), so the order
// holds where they are too small to be seen as dashes. They are designed together: change one and check that it still reads
// apart from the others.
//                  radius   dash    gap        covered  dash / diameter
static const md_gl_stick_style_t dashed_styles[KIND_COUNT] = {
    [KIND_PLAIN]      = {0, 1.00f, 2.40f, 0.60f},   // 80 %     1.2     Only where every bond is dashed (MD_GL_DASHES_ALL)
    [KIND_ELASTIC]    = {0, 1.00f, 2.40f, 0.60f},
    [KIND_METALLIC]   = {0, 1.00f, 2.40f, 0.60f},
    [KIND_COORDINATE] = {0, 0.70f, 2.00f, 0.80f},   // 71 %     1.4     Long dashes, narrow gaps: nearly a stick
    [KIND_IONIC]      = {0, 0.55f, 1.40f, 0.85f},   // 62 %     1.3
    [KIND_HYDROGEN]   = {0, 0.45f, 0.90f, 0.90f},   // 50 %     1.0     Even dashes
    [KIND_HALOGEN]    = {0, 0.40f, 0.70f, 1.00f},   // 41 %     0.9
    [KIND_CONTACT]    = {0, 0.35f, 0.50f, 1.10f},   // 31 %     0.7     Short dashes, wide gaps: dotted
    // Thin, short and tight: about three dashes along the partner of a bond in a ring
    [KIND_PARTNER]    = {MD_GL_STICK_PARTNER, 1.0f / 3.0f, 0.75f, 0.75f},
};

// The line in a gap of a chain: long dashes and long gaps, which tell it from a bond. Its radius relative to the coil of a
// cartoon (as thick as a ribbon is, of the same scale), and to the sticks
static const md_gl_stick_style_t gap_style = {MD_GL_STICK_GAP, 1.0f, 4.0f, 4.0f};
#define GAP_RADIUS_TRACE 0.7f
#define GAP_RADIUS_LINK  0.5f

// The kind of a bond by its flags, before its order makes a plain one double or triple
static uint32_t bond_kind(md_bond_flags_t flags) {
    switch (md_bond_kind(flags)) {
    case MD_BOND_KIND_ELASTIC:    return KIND_ELASTIC;
    case MD_BOND_KIND_METALLIC:   return KIND_METALLIC;
    case MD_BOND_KIND_COORDINATE: return KIND_COORDINATE;
    case MD_BOND_KIND_HYDROGEN:   return KIND_HYDROGEN;
    case MD_BOND_KIND_CONTACT:    return KIND_CONTACT;
    case MD_BOND_KIND_IONIC:      return KIND_IONIC;
    case MD_BOND_KIND_HALOGEN:    return KIND_HALOGEN;
    default:                      return KIND_PLAIN;
    }
}

// ### BONDS ###

void md_gl_bonds_free(md_gl_bonds_t* bonds) {
    MD_ASSERT(bonds);
    md_gl_index_free(&bonds->index);
    md_gl_buffer_free(&bonds->style);
    md_gl_buffer_free(&bonds->ref);
    *bonds = (md_gl_bonds_t){0};
}

// style and ref are optional
static void bonds_upload(md_gl_bonds_t* bonds, const uint32_t (*pair)[2], const uint32_t* style, const uint32_t (*ref)[4], size_t ref_count, size_t count, md_allocator_i* alloc) {
    md_gl_index_set_pairs(&bonds->index, (const uint32_t*)pair, count, alloc);
    md_gl_buffer_set(&bonds->style, MD_GL_U32,   style ? count : 0, style);
    md_gl_buffer_set(&bonds->ref,   MD_GL_U32X4, ref ? ref_count : 0, ref);
}

void md_gl_bonds_set(md_gl_bonds_t* bonds, const md_atom_pair_t* pairs, const md_bond_flags_t* flags, size_t count, size_t atom_count, struct md_allocator_i* alloc) {
    MD_ASSERT(bonds);
    MD_ASSERT(pairs || count == 0);
    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    uint32_t (*pair)[2] = md_temp_alloc(temp, MD_MAX(count, 1) * sizeof(uint32_t[2]));
    uint32_t* style     = md_temp_alloc(temp, MD_MAX(count, 1) * sizeof(uint32_t));
    size_t outside = 0;
    for (size_t i = 0; i < count; ++i) {
        pair[i][0] = (uint32_t)pairs[i].idx[0];
        pair[i][1] = (uint32_t)pairs[i].idx[1];
        style[i]   = flags ? bond_kind(flags[i]) : KIND_HYDROGEN;
        if (pair[i][0] >= atom_count || pair[i][1] >= atom_count) {
            // From an atom to itself, which has no length and is not drawn
            pair[i][0] = pair[i][1] = 0;
            outside += 1;
        }
    }
    if (outside) {
        MD_LOG_ERROR("%zu of %zu bonds are of atoms which the molecule (%zu atoms) does not have, and are not drawn", outside, count, atom_count);
    }
    if (atom_count == 0) count = 0;
    bonds_upload(bonds, (const uint32_t (*)[2])pair, style, NULL, 0, count, alloc);
    md_temp_end(temp);
}

// ### BOND ORDERS ###
//
// What shows the order of a bond needs its plane, given by its surroundings: atoms bonded to either end which lie in it. That is the
// plane of the sp2 centers: the substituents of a double bond, the ring of an aromatic bond, the group of a delocalized one.
//   - A double bond has up to two atoms per end (plane_refs), from which the shader tells how planar the end is in the frame
//     shown.
//   - An aromatic ring is a circle inside it, whose bonds are plain. Two fused rings have one each.
//   - A delocalized bond is plain, with a dashed partner on a side (delocalized_refs). So is an aromatic bond in no circle (in a ring
//     larger than MD_RING_MAX_SIZE, or of a system without ring flags): no aromatic bond goes unmarked.

typedef struct {
    uint32_t               atom_count;
    const uint32_t*        adj_offset;      // [atom_count + 1] The bonds of the bond graph each atom has, in adj_atom and adj_bond
    const uint32_t*        adj_atom;        // The other atom
    const uint32_t*        adj_bond;
    const uint8_t*         hybridization;   // [atom_count] md_hybridization_t
    const uint8_t*         hydrogen;        // [atom_count] Whether it is one: the last choice of surroundings
    const md_float3_t*     xyz;             // [atom_count] Reference coordinates (optional)
    const uint32_t       (*pair)[2];        // Per bond
    const md_bond_flags_t* flags;
} graph_t;

static uint32_t find_bond(const graph_t* g, uint32_t a, uint32_t b) {
    if (a >= g->atom_count || b >= g->atom_count) return NONE;
    for (uint32_t j = g->adj_offset[a]; j < g->adj_offset[a + 1]; ++j) {
        if (g->adj_atom[j] == b) return g->adj_bond[j];
    }
    return NONE;
}

// Only a covalent bond shows its order: a coordinate bond is dashed whatever its order, and the bonds outside of the graph have none
static bool has_order(const graph_t* g, uint32_t bond) {
    const uint32_t a = g->pair[bond][0];
    const uint32_t b = g->pair[bond][1];
    return a < g->atom_count && b < g->atom_count && a != b && md_bond_kind(g->flags[bond]) == MD_BOND_KIND_COVALENT;
}

// Whether c is off the axis from e to o by more than 10 degrees in the reference coordinates (or there are none)
static bool off_axis(const graph_t* g, uint32_t e, uint32_t o, uint32_t c) {
    if (!g->xyz) return true;
    const md_float3_t u = md_float3_sub(g->xyz[o], g->xyz[e]);
    const md_float3_t v = md_float3_sub(g->xyz[c], g->xyz[e]);
    const md_float3_t x = md_float3_cross(u, v);
    return md_float3_dot(x, x) > 0.03f * md_float3_dot(u, u) * md_float3_dot(v, v);
}

// The atoms bonded to end e of the bond to o which give its plane, up to two (NONE past those): off the axis, through bonds which
// are not coordinate bonds, heavy atoms before hydrogens (whose motion out of the plane is the largest). An end which is not sp2
// (the S of a sulfone, the P of a phosphine oxide) takes those through a multiple bond when it has any, so the bond lies in the
// plane they share (O=S=O). A linear end (sp) gives none. The hybridization is of the bonds, the plane of the coordinates: an end
// which is pyramidal in these gives none either, whatever its order says, which is up to the shader.
static void plane_refs(uint32_t out[2], const graph_t* g, uint32_t e, uint32_t o) {
    out[0] = NONE;
    out[1] = NONE;
    const uint8_t hyb = g->hybridization[e];
    if (hyb == MD_HYBRIDIZATION_SP) return;
    uint32_t n = 0;
    // 0: through a multiple bond, and then only those. 1: a heavy atom. 2: a hydrogen
    for (int rank = 0; rank < 3 && n < 2; ++rank) {
        for (uint32_t j = g->adj_offset[e]; j < g->adj_offset[e + 1] && n < 2; ++j) {
            const uint32_t c = g->adj_atom[j];
            const md_bond_flags_t f = g->flags[g->adj_bond[j]];
            if (c == o || md_bond_kind(f) == MD_BOND_KIND_COORDINATE || !off_axis(g, e, o, c)) continue;
            const bool multiple = md_bond_order(f) >= 2 || (f & (MD_BOND_FLAG_AROMATIC | MD_BOND_FLAG_DELOCALIZED));
            const int  r = (hyb != MD_HYBRIDIZATION_SP2 && multiple) ? 0 : g->hydrogen[c] ? 2 : 1;
            if (r == rank) out[n++] = c;
        }
        if (rank == 0 && n > 0) return;
    }
}

static uint32_t plane_ref(const graph_t* g, uint32_t e, uint32_t o) {
    uint32_t ref[2];
    plane_refs(ref, g, e, o);
    return ref[0];
}

static uint32_t delocalized_count(const graph_t* g, uint32_t a) {
    uint32_t n = 0;
    for (uint32_t j = g->adj_offset[a]; j < g->adj_offset[a + 1]; ++j) {
        n += (g->flags[g->adj_bond[j]] & MD_BOND_FLAG_DELOCALIZED) ? 1 : 0;
    }
    return n;
}

// The partner of a delocalized bond is within its group, whose center is the end with more delocalized bonds (the C of a
// carboxylate or guanidinium, the N of a nitro group). It lies towards the next of them in order of atom index, so the partners of a
// carboxylate are both between its O, and those of a guanidinium one in each angle.
static void delocalized_refs(uint32_t* ref_a, uint32_t* ref_b, const graph_t* g, uint32_t a, uint32_t b) {
    const uint32_t na = delocalized_count(g, a);
    const uint32_t nb = delocalized_count(g, b);
    if (na < 2 && nb < 2) {
        // No group to speak of: the plane only
        *ref_a = plane_ref(g, a, b);
        *ref_b = plane_ref(g, b, a);
        return;
    }
    const bool     a_center = na >= nb;
    const uint32_t center   = a_center ? a : b;
    const uint32_t other    = a_center ? b : a;

    // The lowest of its delocalized neighbors, and the lowest past other
    uint32_t first = NONE;
    uint32_t next  = NONE;
    for (uint32_t j = g->adj_offset[center]; j < g->adj_offset[center + 1]; ++j) {
        const uint32_t c = g->adj_atom[j];
        if (c == other || !(g->flags[g->adj_bond[j]] & MD_BOND_FLAG_DELOCALIZED)) continue;
        first = MD_MIN(first, c);
        if (c > other) next = MD_MIN(next, c);
    }
    const uint32_t ref = next != NONE ? next : first;
    *ref_a = a_center ? ref : NONE;
    *ref_b = a_center ? NONE : ref;
}

// An aromatic bond in no circle has its partner on the side of the aromatic bonds which continue from its ends (along its ring, when
// that is too large for a circle), failing those in its plane
static uint32_t aromatic_ref(const graph_t* g, uint32_t e, uint32_t o) {
    for (uint32_t j = g->adj_offset[e]; j < g->adj_offset[e + 1]; ++j) {
        const uint32_t c = g->adj_atom[j];
        const md_bond_flags_t f = g->flags[g->adj_bond[j]];
        if (c != o && (f & MD_BOND_FLAG_AROMATIC) && md_bond_kind(f) != MD_BOND_KIND_COORDINATE && off_axis(g, e, o, c)) return c;
    }
    return plane_ref(g, e, o);
}

#define MAX_CIRCLE_ATOMS 7
MD_STATIC_ASSERT(sizeof(((md_gl_polygon_t*)0)->point) == MAX_CIRCLE_ATOMS * sizeof(uint32_t), "The points of a polygon");

// The bonds of a ring drawn as a circle: an aromatic one (which says that every bond of it is), whose bonds the molecule draws
static bool circle_bonds(uint32_t bond[MAX_CIRCLE_ATOMS], const graph_t* g, const md_ring_t* ring) {
    if (!(ring->flags & MD_RING_FLAG_AROMATIC) || ring->count < 3 || ring->count > MAX_CIRCLE_ATOMS) return false;
    for (uint32_t k = 0; k < ring->count; ++k) {
        bond[k] = find_bond(g, (uint32_t)ring->atoms[k], (uint32_t)ring->atoms[(k + 1) % ring->count]);
        if (bond[k] == NONE || !has_order(g, bond[k])) return false;
    }
    return true;
}

// Per atom the bonds it has, of those of the bond graph: the elastic bonds and the interactions are no part of it, they give no plane
// to a double bond and close no ring
static void graph_connect(graph_t* g, uint32_t bond_count, md_temp_scope_t temp) {
    uint32_t* offset = md_temp_alloc(temp, ((size_t)g->atom_count + 1) * sizeof(uint32_t));
    uint32_t* cursor = md_temp_alloc(temp, ((size_t)g->atom_count + 1) * sizeof(uint32_t));
    uint32_t* atom   = md_temp_alloc(temp, 2 * (size_t)MD_MAX(bond_count, 1) * sizeof(uint32_t));
    uint32_t* bond   = md_temp_alloc(temp, 2 * (size_t)MD_MAX(bond_count, 1) * sizeof(uint32_t));
    md_memset(offset, 0, ((size_t)g->atom_count + 1) * sizeof(uint32_t));
    for (int pass = 0; pass < 2; ++pass) {
        for (uint32_t i = 0; i < bond_count; ++i) {
            const uint32_t a = g->pair[i][0];
            const uint32_t b = g->pair[i][1];
            if (a >= g->atom_count || b >= g->atom_count || a == b || !md_bond_is_graph(g->flags[i])) continue;
            if (pass == 0) {
                offset[a + 1] += 1;
                offset[b + 1] += 1;
            } else {
                atom[cursor[a]] = b;
                bond[cursor[a]++] = i;
                atom[cursor[b]] = a;
                bond[cursor[b]++] = i;
            }
        }
        if (pass == 0) {
            for (uint32_t i = 0; i < g->atom_count; ++i) offset[i + 1] += offset[i];
            md_memcpy(cursor, offset, ((size_t)g->atom_count + 1) * sizeof(uint32_t));
        }
    }
    g->adj_offset = offset;
    g->adj_atom   = atom;
    g->adj_bond   = bond;
}

static void bonds_clear(md_gl_mol_t* mol) {
    md_gl_bonds_free(&mol->bonds);
    md_gl_index_free(&mol->circles);
    mol->partner_count = 0;
    mol->ring_count = 0;
}

void md_gl_mol_set_bonds(md_gl_mol_t* mol, const struct md_system_t* sys, const struct md_bond_delta_t* delta, const struct md_chem_delta_t* chem) {
    MD_ASSERT(mol);
    MD_ASSERT(sys);
    bonds_clear(mol);

    const md_system_state_t* state = &sys->reference;
    const bool placed = md_system_state_has_coords(state) && state->num_atoms >= sys->atom.count;
    mol->bond_reach = md_gl_max_bond_length(sys, placed ? state->xyz : NULL, &state->unitcell);

    const uint32_t atom_count     = (uint32_t)sys->atom.count;
    const uint32_t sys_bond_count = (uint32_t)sys->bond.count;
    const uint32_t formed_count   = delta ? (uint32_t)delta->num_formed : 0;
    const uint32_t bond_count     = sys_bond_count + formed_count;
    if (bond_count == 0 || atom_count == 0) return;
    if (bond_count >= (1u << 28)) {
        // The refs of a stick are found by the 28 bits above its style
        MD_LOG_ERROR("Too many bonds to draw: %u", bond_count);
        return;
    }

    md_temp_scope_t temp = md_temp_begin_avoid(mol->alloc);

    // The bonds as the frame has them: a broken one goes from an atom to itself, which is no bond and is not drawn, the formed ones
    // follow. There may be a partner to each.
    uint32_t (*pair)[2]    = md_temp_alloc(temp, 2 * (size_t)bond_count * sizeof(uint32_t[2]));
    md_bond_flags_t* flags = md_temp_alloc(temp, (size_t)bond_count * sizeof(md_bond_flags_t));
    MD_STATIC_ASSERT(sizeof(md_atom_pair_t) == sizeof(uint32_t[2]), "The pairs are read as u32[2]");
    md_bond_get((md_atom_pair_t*)pair, flags, &sys->bond, 0, sys_bond_count);
    if (delta) {
        md_bitset_iter_t it = md_bitset_iter(delta->broken);
        while (md_bitset_iter_next(&it)) {
            if (it.idx < sys_bond_count) pair[it.idx][1] = pair[it.idx][0];
        }
        md_memcpy(pair  + sys_bond_count, delta->formed_pair,  formed_count * sizeof(uint32_t[2]));
        md_memcpy(flags + sys_bond_count, delta->formed_flags, formed_count * sizeof(md_bond_flags_t));
    }

    uint8_t* hybridization = md_temp_alloc(temp, atom_count);
    uint8_t* hydrogen      = md_temp_alloc(temp, atom_count);
    for (uint32_t i = 0; i < atom_count; ++i) {
        hybridization[i] = (uint8_t)md_atom_hybridization(&sys->atom, i);
        hydrogen[i]      = md_atom_atomic_number(&sys->atom, i) == 1;
    }

    // The rings of the system, those with an atom in the region of the frame's chemistry drawn no more, then those of the region
    const uint32_t sys_ring_count  = (uint32_t)md_ring_data_count(&sys->ring);
    const uint32_t chem_ring_count = chem && chem->num_atoms ? (uint32_t)md_ring_data_count(&chem->ring) : 0;
    const uint32_t ring_count      = sys_ring_count + chem_ring_count;
    md_ring_t* rings = md_temp_alloc(temp, (size_t)MD_MAX(ring_count, 1) * sizeof(md_ring_t));
    if (sys_ring_count)  md_memcpy(rings, sys->ring.rings, sys_ring_count * sizeof(md_ring_t));
    if (chem_ring_count) md_memcpy(rings + sys_ring_count, chem->ring.rings, chem_ring_count * sizeof(md_ring_t));

    if (chem && chem->num_atoms) {
        uint8_t* region = md_temp_alloc(temp, atom_count);
        md_memset(region, 0, atom_count);
        for (size_t k = 0; k < chem->num_atoms; ++k) {
            const uint32_t a = (uint32_t)chem->atom_idx[k];
            if (a >= atom_count) continue;
            region[a] = 1;
            hybridization[a] = (uint8_t)md_atom_flags_hybridization(chem->atom_flags[k]);
        }
        for (size_t k = 0; k < chem->num_bonds; ++k) {
            if (chem->bond_idx[k] < bond_count) flags[chem->bond_idx[k]] = chem->bond_flags[k];
        }
        for (uint32_t r = 0; r < sys_ring_count; ++r) {
            for (uint32_t k = 0; k < rings[r].count; ++k) {
                const uint32_t a = (uint32_t)rings[r].atoms[k];
                if (a < atom_count && region[a]) rings[r].flags = MD_RING_FLAG_NONE;
            }
        }
    }

    graph_t g = {
        .atom_count    = atom_count,
        .hybridization = hybridization,
        .hydrogen      = hydrogen,
        .xyz           = md_system_state_has_coords(&sys->reference) && sys->reference.num_atoms >= atom_count ? sys->reference.xyz : NULL,
        .pair          = (const uint32_t (*)[2])pair,
        .flags         = flags,
    };
    graph_connect(&g, bond_count, temp);

    // The circles, and the bonds they cover
    uint8_t* covered = md_temp_alloc(temp, bond_count);
    md_memset(covered, 0, bond_count);
    md_gl_polygon_t* circles = md_temp_alloc(temp, (size_t)MD_MAX(ring_count, 1) * sizeof(md_gl_polygon_t));
    uint32_t circle_count = 0;
    for (uint32_t r = 0; r < MD_MIN(ring_count, 1u << 28); ++r) {
        uint32_t bond[MAX_CIRCLE_ATOMS];
        if (!circle_bonds(bond, &g, &rings[r])) continue;
        md_gl_polygon_t* circle = &circles[circle_count++];
        *circle = (md_gl_polygon_t){ .id = r, .dashed = (rings[r].flags & MD_RING_FLAG_FUSED_AROMATIC) != 0, .count = (uint32_t)rings[r].count };
        for (uint32_t k = 0; k < rings[r].count; ++k) {
            circle->point[k] = (uint32_t)rings[r].atoms[k];
            covered[bond[k]] = 1;
        }
    }

    // The style of each bond and of each partner: its kind, and where its refs are
    uint32_t* style   = md_temp_alloc(temp, 2 * (size_t)bond_count * sizeof(uint32_t));
    uint32_t (*ref)[4] = md_temp_alloc(temp, ((size_t)bond_count + 1) * sizeof(uint32_t[4]));
    uint32_t count     = bond_count;
    uint32_t ref_count = 1;
    ref[0][0] = ref[0][1] = ref[0][2] = ref[0][3] = NONE;   // Of the triple bonds, which have no plane
    for (uint32_t i = 0; i < bond_count; ++i) {
        const md_bond_flags_t f = flags[i];
        const uint32_t a = pair[i][0];
        const uint32_t b = pair[i][1];
        style[i] = bond_kind(f);
        if (!has_order(&g, i)) continue;

        const bool aromatic    = (f & MD_BOND_FLAG_AROMATIC) != 0;
        const bool delocalized = (f & MD_BOND_FLAG_DELOCALIZED) != 0;
        if (aromatic || delocalized) {
            if (aromatic && covered[i]) continue;
            uint32_t* e = ref[ref_count];
            if (aromatic) {
                e[0] = aromatic_ref(&g, a, b);
                e[1] = aromatic_ref(&g, b, a);
            } else {
                delocalized_refs(&e[0], &e[1], &g, a, b);
            }
            e[2] = i;
            e[3] = 0;
            pair[count][0] = a;
            pair[count][1] = b;
            style[count++] = KIND_PARTNER | ref_count++ << 4;
        } else if (md_bond_order(f) == 2) {
            plane_refs(ref[ref_count] + 0, &g, a, b);
            plane_refs(ref[ref_count] + 2, &g, b, a);
            style[i] = KIND_DOUBLE | ref_count++ << 4;
        } else if (md_bond_order(f) >= 3) {
            style[i] = KIND_TRIPLE;
        }
    }

    bonds_upload(&mol->bonds, (const uint32_t (*)[2])pair, style, (const uint32_t (*)[4])ref, ref_count, count, mol->alloc);
    mol->partner_count = count - bond_count;
    mol->ring_count    = ring_count;
    md_gl_index_set_polygons(&mol->circles, circles, circle_count, mol->alloc);

    md_temp_end(temp);
}

// ### CHAINS ###

static void set_backbone(md_gl_mol_t* mol, const md_protein_backbone_data_t* backbone) {
    md_gl_spline_free(&mol->backbone);
    if (backbone->range.count == 0 || !backbone->range.offset || !backbone->segment.atoms) return;

    const uint32_t chain_count = (uint32_t)backbone->range.count;
    const uint32_t count = backbone->range.offset[chain_count];
    md_temp_scope_t temp = md_temp_begin_avoid(mol->alloc);
    md_gl_spline_point_t* points = md_temp_alloc(temp, MD_MAX(count, 1) * sizeof(md_gl_spline_point_t));
    for (uint32_t i = 0; i < count; ++i) {
        // Of a trace (coarse grained) the bead is in ca, and there is no C or O: it follows its curve, and where that runs straight a
        // fixed direction
        const md_amino_acid_atoms_t atoms = backbone->segment.atoms[i];
        points[i] = (md_gl_spline_point_t){
            .point = (uint32_t)atoms.ca,
            .from  = (uint32_t)(atoms.c >= 0 ? atoms.c : atoms.ca),
            .to    = (uint32_t)(atoms.o >= 0 ? atoms.o : atoms.ca),
        };
    }
    md_gl_spline_init(&mol->backbone, chain_count, backbone->range.offset, points, mol->alloc);
    md_temp_end(temp);
}

// Where a chain is broken (MD_RESIDUE_FLAG_BREAK_AFTER) a line of its own kind is drawn between its two ends: of a cartoon and of
// ribbons from where the spline ends, 5/6 of the way from the control point before the last to the last (MD_GL_STICK_GAP), or where a
// side has no backbone (a piece of chain too short for one) from the atom of the link there. Of sticks between the atoms a link
// would join, each its own neighbour. They pick as the residue before the break.
static void set_gaps(md_gl_mol_t* mol, const md_system_t* sys) {
    md_gl_bonds_free(&mol->trace_gaps);
    md_gl_bonds_free(&mol->link_gaps);
    mol->residue_count = (uint32_t)sys->residue.count;
    if (!sys->residue.flags || sys->residue.count < 2) return;

    const size_t residue_count = MD_MIN(sys->residue.count, md_array_size(sys->residue.flags));
    size_t break_count = 0;
    for (size_t i = 0; i + 1 < residue_count; ++i) {
        break_count += (sys->residue.flags[i] & MD_RESIDUE_FLAG_BREAK_AFTER) ? 1 : 0;
    }
    if (break_count == 0) return;

    md_temp_scope_t temp = md_temp_begin_avoid(mol->alloc);

    // The control point of each residue in the backbone, NONE for none, and the ends of the range it is in
    typedef struct { uint32_t point, beg, end; } trace_t;
    trace_t* trace = md_temp_alloc(temp, residue_count * sizeof(trace_t));
    for (size_t i = 0; i < residue_count; ++i) trace[i] = (trace_t){NONE, 0, 0};
    const md_protein_backbone_data_t* backbone = &sys->protein_backbone;
    if (backbone->range.offset && backbone->segment.atoms && backbone->segment.res_idx) {
        for (size_t r = 0; r < backbone->range.count; ++r) {
            const uint32_t beg = backbone->range.offset[r];
            const uint32_t end = (uint32_t)MD_MIN(backbone->range.offset[r + 1], backbone->segment.count);
            for (uint32_t j = beg; j < end; ++j) {
                const size_t residue = (size_t)backbone->segment.res_idx[j];
                if (residue < residue_count) trace[residue] = (trace_t){j, beg, end};
            }
        }
    }

    typedef struct {
        size_t count;
        uint32_t (*pair)[2];
        uint32_t (*ref)[4];
    } gaps_t;
    gaps_t links  = {0, md_temp_alloc(temp, break_count * sizeof(uint32_t[2])), md_temp_alloc(temp, break_count * sizeof(uint32_t[4]))};
    gaps_t traces = {0, md_temp_alloc(temp, break_count * sizeof(uint32_t[2])), md_temp_alloc(temp, break_count * sizeof(uint32_t[4]))};

    for (size_t i = 0; i + 1 < residue_count; ++i) {
        if (!(sys->residue.flags[i] & MD_RESIDUE_FLAG_BREAK_AFTER)) continue;
        md_atom_idx_t atoms[2];
        if (!md_system_chain_break_atoms(atoms, sys, i)) continue;
        const uint32_t link[2] = {(uint32_t)atoms[0], (uint32_t)atoms[1]};
        if (link[0] >= sys->atom.count || link[1] >= sys->atom.count) continue;
        for (int k = 0; k < 2; ++k) {
            links.pair[links.count][k] = link[k];
            links.ref[links.count][k]  = link[k];
        }
        links.ref[links.count][2] = (uint32_t)i;
        links.ref[links.count][3] = 0;
        links.count += 1;

        const trace_t* side[2] = {&trace[i], &trace[i + 1]};
        if (side[0]->point == NONE && side[1]->point == NONE) continue;
        uint32_t end[2]  = {link[0], link[1]};
        uint32_t next[2] = {link[0], link[1]};
        for (int k = 0; k < 2; ++k) {
            const uint32_t p = side[k]->point;
            if (p == NONE) continue;
            // A control point which its range goes on past (a break the backbone did not end the range at), or one alone, is its own
            // neighbour
            end[k]  = (uint32_t)backbone->segment.atoms[p].ca;
            next[k] = end[k];
            if (k == 0 && p + 1 == side[k]->end && p > side[k]->beg)      next[k] = (uint32_t)backbone->segment.atoms[p - 1].ca;
            if (k == 1 && p == side[k]->beg     && p + 1 < side[k]->end)  next[k] = (uint32_t)backbone->segment.atoms[p + 1].ca;
        }
        if (end[0] >= sys->atom.count || end[1] >= sys->atom.count || next[0] >= sys->atom.count || next[1] >= sys->atom.count) continue;
        for (int k = 0; k < 2; ++k) {
            traces.pair[traces.count][k] = end[k];
            traces.ref[traces.count][k]  = next[k];
        }
        traces.ref[traces.count][2] = (uint32_t)i;
        traces.ref[traces.count][3] = 0;
        traces.count += 1;
    }

    bonds_upload(&mol->link_gaps,  (const uint32_t (*)[2])links.pair,  NULL, (const uint32_t (*)[4])links.ref,  links.count,  links.count,  mol->alloc);
    bonds_upload(&mol->trace_gaps, (const uint32_t (*)[2])traces.pair, NULL, (const uint32_t (*)[4])traces.ref, traces.count, traces.count, mol->alloc);
    md_temp_end(temp);
}

void md_gl_mol_set_chains(md_gl_mol_t* mol, const struct md_system_t* sys) {
    MD_ASSERT(mol);
    MD_ASSERT(sys);
    set_backbone(mol, &sys->protein_backbone);
    set_gaps(mol, sys);
}

// ### LIPIDS AND NUCLEIC ACIDS ###
//
// Their points are derived from the atoms, whose colors, flags and subsets they have. They are placed when they are first shown
// where the atoms are, as that takes time and most representations do not show them.

typedef struct md_gl_mol_cartoon_t {
    md_gl_cartoon_t parts;
    md_gl_points_t  points;
    md_gl_buffer_t  split_radius;
    md_gl_spline_t  tails;
    md_gl_spline_t  bands;
    md_gl_index_t   slabs;

    // Of the system, which its points pick as
    uint32_t        head_count, tail_count, lipid_count, nucleotide_count;

    // Where the atoms are
    md_float3_t*    xyz;
    size_t          atom_count;
    md_unitcell_t   cell;
    bool            moved;
    bool            placed;
} md_gl_mol_cartoon_t;

static void tubes_set(md_gl_spline_t* spline, const md_gl_cartoon_tubes_t* tubes, md_allocator_i* alloc) {
    md_gl_spline_init(spline, (uint32_t)md_array_size(tubes->offset) - 1, tubes->offset, tubes->point, alloc);
    md_gl_spline_set_tube(spline, tubes->radius, tubes->flat);
}

static void set_cartoon(md_gl_mol_t* mol, const md_system_t* sys) {
    md_gl_cartoon_t parts;
    md_gl_cartoon_init(&parts, sys, mol->alloc);
    if (parts.point.count == 0) {
        md_gl_cartoon_free(&parts);
        return;
    }
    md_gl_mol_cartoon_t* c = md_alloc(mol->alloc, sizeof(md_gl_mol_cartoon_t));
    *c = (md_gl_mol_cartoon_t){
        .parts            = parts,
        .head_count       = (uint32_t)sys->lipid.head.count,
        .tail_count       = (uint32_t)sys->lipid.tail.count,
        .lipid_count      = (uint32_t)sys->lipid.count,
        .nucleotide_count = (uint32_t)sys->nucleic_backbone.segment.count,
        .atom_count       = sys->atom.count,
        .xyz              = md_alloc(mol->alloc, sys->atom.count * sizeof(md_float3_t)),
    };
    md_gl_points_set_radius(&c->points, parts.point.radius, parts.point.count);
    md_gl_buffer_set(&c->split_radius,  MD_GL_F32, parts.point.count, parts.point.split_radius);
    md_gl_buffer_set(&c->points.source, MD_GL_U32, parts.point.count, parts.point.source);
    md_gl_buffer_set(&c->points.pick,   MD_GL_U32, parts.point.count, parts.point.pick);
    tubes_set(&c->tails, &parts.tails, mol->alloc);
    tubes_set(&c->bands, &parts.bands, mol->alloc);
    md_gl_index_set_polygons(&c->slabs, parts.slabs, md_array_size(parts.slabs), mol->alloc);
    mol->cartoon = c;
}

static void cartoon_free(md_gl_mol_cartoon_t* c, md_allocator_i* alloc) {
    md_gl_cartoon_free(&c->parts);
    md_gl_points_free(&c->points);
    md_gl_buffer_free(&c->split_radius);
    md_gl_spline_free(&c->tails);
    md_gl_spline_free(&c->bands);
    md_gl_index_free(&c->slabs);
    md_free(alloc, c->xyz, c->atom_count * sizeof(md_float3_t));
    md_free(alloc, c, sizeof(md_gl_mol_cartoon_t));
}

static void cartoon_place(md_gl_mol_cartoon_t* c) {
    if (c->placed) return;
    md_temp_scope_t temp = md_temp_begin();
    md_float3_t* xyz = md_temp_alloc_array(temp, md_float3_t, c->parts.point.count);
    md_gl_cartoon_place(xyz, &c->parts, c->xyz, &c->cell);
    md_gl_points_set_xyz(&c->points, xyz, c->parts.point.count, &c->cell, c->moved);
    md_gl_spline_touch(&c->tails, xyz);
    md_gl_spline_touch(&c->bands, xyz);
    md_temp_end(temp);
    c->placed = true;
}

// ### MOLECULE ###

void md_gl_mol_init(md_gl_mol_t* mol, const struct md_system_t* sys, struct md_allocator_i* alloc) {
    MD_ASSERT(mol);
    MD_ASSERT(sys);
    MD_ASSERT(alloc);
    *mol = (md_gl_mol_t){ .alloc = alloc };
    const size_t count = sys->atom.count;

    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    float* radii = md_temp_alloc(temp, MD_MAX(count, 1) * sizeof(float));
    md_atom_extract_radii(radii, 0, count, &sys->atom);
    md_gl_points_set_radius(&mol->atoms, radii, count);
    md_temp_end(temp);

    md_gl_mol_set_bonds(mol, sys, NULL, NULL);
    md_gl_mol_set_chains(mol, sys);
    const md_secondary_structure_t* ss = md_system_state_secondary_structure(&sys->reference, sys);
    if (ss) md_gl_mol_set_secondary_structure(mol, sys, &ss, 1, 0.0f, NULL);
    set_cartoon(mol, sys);

    mol->atoms.count = (uint32_t)count;
    if (md_system_state_has_coords(&sys->reference) && sys->reference.num_atoms >= count) {
        md_gl_mol_set_xyz(mol, sys->reference.xyz, &sys->reference.unitcell, false);
    }
}

void md_gl_mol_free(md_gl_mol_t* mol) {
    MD_ASSERT(mol);
    bonds_clear(mol);
    md_gl_bonds_free(&mol->trace_gaps);
    md_gl_bonds_free(&mol->link_gaps);
    md_gl_spline_free(&mol->backbone);
    md_gl_points_free(&mol->atoms);
    if (mol->cartoon) cartoon_free(mol->cartoon, mol->alloc);
    *mol = (md_gl_mol_t){0};
}

void md_gl_mol_set_xyz(md_gl_mol_t* mol, const md_float3_t* xyz, const md_unitcell_t* cell, bool moved) {
    MD_ASSERT(mol);
    md_gl_points_set_xyz(&mol->atoms, xyz, mol->atoms.count, cell, moved);
    md_gl_spline_touch(&mol->backbone, xyz);
    mol->cell_reach = (md_unitcell_flags(cell) & MD_UNITCELL_PBC_ALL) ? md_gl_max_bond_length(NULL, NULL, cell) : 0.0f;

    md_gl_mol_cartoon_t* c = mol->cartoon;
    if (c) {
        md_memcpy(c->xyz, xyz, c->atom_count * sizeof(md_float3_t));
        c->cell   = cell ? *cell : md_unitcell_none();
        c->moved  = moved && c->placed;     // Else they are not where the atoms were
        c->placed = false;
    }
}

// ### BATCHES ###

// Where the batches of a representation go, and what they have in common
typedef struct {
    md_gl_batch_t*      out;
    size_t              cap;
    size_t              count;      // Those past cap too, which are not written
    const md_gl_rep_t*  rep;
    md_gl_batch_t       base;
} emit_t;

// What count elements pick as (md_gl_batch_t pick_points, pick_prims): UINT32_MAX where the range is too short for them
static uint32_t pick_base(md_urange_t range, uint32_t count) {
    return range.beg < range.end && range.end - range.beg >= count ? range.beg : UINT32_MAX;
}

static void emit(emit_t* e, const md_gl_batch_t* batch) {
    if (e->count < e->cap) e->out[e->count] = *batch;
    e->count += 1;
}

// Of the points [beg, end)
static void emit_spheres(emit_t* e, uint32_t beg, uint32_t end, float scale) {
    if (beg == end) return;
    md_gl_batch_t batch = e->base;
    batch.kind          = MD_GL_SPHERES;
    batch.first         = beg;
    batch.count         = end - beg;
    batch.spheres.scale = scale;
    emit(e, &batch);
}

// The first count of them
static void emit_sticks(emit_t* e, const md_gl_bonds_t* bonds, uint32_t count, uint32_t pick, float max_length, md_gl_sticks_t sticks) {
    if (count == 0) return;
    sticks.index = bonds->index;
    sticks.style = bonds->style;
    sticks.ref   = bonds->ref;
    md_gl_batch_t batch = e->base;
    batch.kind       = MD_GL_STICKS;
    batch.count      = count;
    batch.pick_prims = pick;
    batch.max_length = max_length;
    batch.sticks     = sticks;
    emit(e, &batch);
}

static void emit_gaps(emit_t* e, const md_gl_mol_t* mol, const md_gl_bonds_t* gaps, float radius, md_gl_coloring_t coloring) {
    // At any length
    emit_sticks(e, gaps, gaps->index.count, pick_base(e->rep->pick.gap, mol->residue_count), 0.0f, (md_gl_sticks_t){ .styles = { gap_style }, .style_count = 1, .radius = radius, .coloring = coloring });
}

static void emit_spline(emit_t* e, md_gl_spline_t* spline, uint32_t pick, md_gl_profile_t profile, float s0, float s1, float s2) {
    if (spline->count == 0) return;
    md_gl_batch_t batch = e->base;
    batch.kind       = MD_GL_SPLINES;
    batch.count      = spline->count;
    batch.pick_prims = pick;
    batch.splines.spline   = spline;
    batch.splines.profile  = profile;
    batch.splines.scale[0] = s0;
    batch.splines.scale[1] = s1;
    batch.splines.scale[2] = s2;
    emit(e, &batch);
}

static void emit_cartoon(emit_t* e, md_gl_mol_t* mol) {
    const md_gl_rep_t* rep = e->rep;
    md_gl_mol_cartoon_t* c = mol->cartoon;
    if (!c || (rep->lipid <= 0.0f && rep->nucleic <= 0.0f)) return;
    cartoon_place(c);
    e->base.points        = c->points;
    e->base.points.color  = rep->color;
    e->base.points.flags  = mol->atoms.flags;
    if (rep->split_heads) e->base.points.radius = c->split_radius;

    if (rep->lipid > 0.0f && c->points.max_radius > 0.0f) {
        const md_urange_t unknown = c->parts.unknown;
        e->base.pick_points = pick_base(rep->pick.head, c->head_count);
        emit_spheres(e, 0, unknown.beg, rep->lipid);
        e->base.pick_points = pick_base(rep->pick.lipid, c->lipid_count);
        emit_spheres(e, unknown.beg, unknown.end, rep->lipid);
        e->base.pick_points = pick_base(rep->pick.tail, c->tail_count);
        emit_spline(e, &c->tails, UINT32_MAX, MD_GL_PROFILE_TUBE, rep->lipid, 1.0f, 0.0f);
    }
    if (rep->nucleic > 0.0f) {
        e->base.pick_points = pick_base(rep->pick.nucleotide, c->nucleotide_count);
        emit_spline(e, &c->bands, UINT32_MAX, MD_GL_PROFILE_TUBE, rep->nucleic, rep->band, 0.0f);
        if (c->slabs.count > 0) {
            md_gl_batch_t batch = e->base;
            batch.kind       = MD_GL_SLABS;
            batch.count      = c->slabs.count;
            batch.pick_prims = e->base.pick_points;
            batch.slabs.index  = c->slabs;
            batch.slabs.radius = RIM_RADIUS * rep->rim * rep->nucleic;
            batch.slabs.plate  = RIM_PLATE;
            emit(e, &batch);
        }
    }
}

// The bonds of the molecule: sticks, those of a coordinate bond (and whatever else is weaker) dashed
static void bond_styles(md_gl_stick_style_t styles[KIND_COUNT], const md_gl_rep_t* rep) {
    md_memcpy(styles, dashed_styles, KIND_COUNT * sizeof(md_gl_stick_style_t));
    const md_gl_stick_style_t solid = {MD_GL_STICK_ROUND, 1.0f, 0.0f, 0.0f};
    const md_gl_stick_style_t none  = {MD_GL_STICK_ROUND, 0.0f, 0.0f, 0.0f};
    styles[KIND_PLAIN]    = solid;
    styles[KIND_DOUBLE]   = (md_gl_stick_style_t){rep->bond_orders ? MD_GL_STICK_DOUBLE : MD_GL_STICK_ROUND, 1.0f, 0.0f, 0.0f};
    styles[KIND_TRIPLE]   = (md_gl_stick_style_t){rep->bond_orders ? MD_GL_STICK_TRIPLE : MD_GL_STICK_ROUND, 1.0f, 0.0f, 0.0f};
    styles[KIND_ELASTIC]  = rep->elastic_bonds ? solid : none;
    styles[KIND_METALLIC] = none;
    if (rep->solid_coordinate_bonds) styles[KIND_COORDINATE] = solid;
}

// The bonds given with a representation: with flat ends, those which are dashed by kind
static void extra_styles(md_gl_stick_style_t styles[KIND_COUNT], md_gl_dashes_t dashes) {
    for (uint32_t kind = 0; kind < KIND_COUNT; ++kind) {
        const bool covalent = kind == KIND_PLAIN || kind == KIND_ELASTIC || kind == KIND_METALLIC;
        const bool dashed   = dashes == MD_GL_DASHES_ALL || (dashes == MD_GL_DASHES_BY_KIND && !covalent);
        styles[kind] = dashed ? dashed_styles[kind] : (md_gl_stick_style_t){0, 1.0f, 0.0f, 0.0f};
        styles[kind].shape = MD_GL_STICK_CYLINDER;
    }
}

// Writes at most cap of them, returns how many there are
static size_t emit_rep(md_gl_batch_t* out, size_t cap, md_gl_mol_t* mol, const md_gl_rep_t* rep) {
    MD_ASSERT(mol);
    MD_ASSERT(rep);
    if (mol->atoms.count == 0 || !mol->atoms.xyz.id) return 0;

    emit_t e = {
        .out  = out,
        .cap  = cap,
        .rep  = rep,
        .base = {
            .points      = mol->atoms,
            .copies      = rep->copies,
            .subset      = rep->subset,
            .pick_points = pick_base(rep->pick.atom, mol->atoms.count),
            .pick_prims  = UINT32_MAX,
            .max_length  = mol->cell_reach > 0.0f ? mol->cell_reach : mol->bond_reach,
        },
    };
    e.base.points.color = rep->color;

    const float stick = STICK_RADIUS * rep->stick;
    const float ball  = rep->type == MD_GL_REP_BALL_AND_STICK ? BALL_SCALE * rep->ball : 0.0f;

    switch (rep->type) {
    case MD_GL_REP_SPACE_FILL:
        emit_spheres(&e, 0, mol->atoms.count, rep->ball);
        return e.count;

    case MD_GL_REP_LICORICE:
    case MD_GL_REP_BALL_AND_STICK: {
        const float spread = ball > 0.0f ? SPREAD_BALL_AND_STICK : SPREAD_LICORICE;
        const uint32_t count = mol->bonds.index.count - (rep->bond_orders ? 0 : mol->partner_count);
        md_gl_sticks_t sticks = {
            .style_count      = KIND_COUNT,
            .radius           = stick,
            .spread           = spread,
            .end_radius       = stick,
            .end_radius_scale = ball,
            .coloring         = rep->coloring,
        };
        bond_styles(sticks.styles, rep);
        emit_sticks(&e, &mol->bonds, count, pick_base(rep->pick.bond, mol->bonds.index.count - mol->partner_count), e.base.max_length, sticks);
        if (rep->bond_orders && mol->circles.count) {
            md_gl_batch_t batch = e.base;
            batch.kind       = MD_GL_CIRCLES;
            batch.count      = mol->circles.count;
            batch.pick_prims = pick_base(rep->pick.ring, mol->ring_count);
            batch.circles.index    = mol->circles;
            batch.circles.radius   = stick;
            batch.circles.spread   = spread;
            batch.circles.coloring = rep->coloring;
            emit(&e, &batch);
        }
        if (rep->chain_gaps) emit_gaps(&e, mol, &mol->link_gaps, GAP_RADIUS_LINK * stick, rep->coloring);
        if (rep->type == MD_GL_REP_BALL_AND_STICK) emit_spheres(&e, 0, mol->atoms.count, ball);
        break;
    }

    case MD_GL_REP_RIBBONS:
        emit_spline(&e, &mol->backbone, pick_base(rep->pick.segment, mol->backbone.count), MD_GL_PROFILE_RIBBON, rep->width, 0.1f * rep->thickness, 0.0f);
        if (rep->chain_gaps) emit_gaps(&e, mol, &mol->trace_gaps, GAP_RADIUS_TRACE * 0.2f * rep->thickness, (md_gl_coloring_t){ .mode = MD_GL_COLOR_SMOOTH });
        return e.count;

    case MD_GL_REP_CARTOON:
        emit_spline(&e, &mol->backbone, pick_base(rep->pick.segment, mol->backbone.count), MD_GL_PROFILE_CARTOON, rep->coil, rep->helix, rep->sheet);
        if (rep->chain_gaps) emit_gaps(&e, mol, &mol->trace_gaps, GAP_RADIUS_TRACE * 0.2f * rep->coil, (md_gl_coloring_t){ .mode = MD_GL_COLOR_SMOOTH });
        emit_cartoon(&e, mol);
        return e.count;

    case MD_GL_REP_BONDS:
        break;

    case MD_GL_REP_SES: {
        if (!rep->ses) return 0;
        // Whole spheres: what is not of the surface is behind the rest of it. Those of a subset are all of its atoms, exposed or not
        if (!rep->subset) e.base.subset = &rep->ses->exposed;
        emit_spheres(&e, 0, mol->atoms.count, 1.0f);
        e.base.subset = rep->subset;
        const uint32_t counts[2] = {rep->ses->saddle_count, rep->ses->probe_count};
        for (int i = 0; i < 2; ++i) {
            if (counts[i] == 0) continue;
            md_gl_batch_t batch = e.base;
            batch.kind         = i == 0 ? MD_GL_SADDLES : MD_GL_PROBES;
            batch.count        = counts[i];
            batch.ses.surface  = rep->ses;
            batch.ses.coloring = rep->coloring;
            emit(&e, &batch);
        }
        return e.count;
    }

    default:
        MD_LOG_ERROR("Unexpected type of representation (%d), not drawn", (int)rep->type);
        return 0;
    }

    if (rep->bonds) {
        // Between the joints or the balls of the sticks they go along with. On their own there are none
        md_gl_sticks_t sticks = {
            .style_count      = KIND_COUNT,
            .radius           = stick,
            .end_radius       = rep->type == MD_GL_REP_BONDS ? 0.0f : stick,
            .end_radius_scale = ball,
            .coloring         = rep->coloring,
        };
        extra_styles(sticks.styles, rep->dashes);
        emit_sticks(&e, rep->bonds, rep->bonds->index.count, pick_base(rep->pick.extra_bond, rep->bonds->index.count), e.base.max_length, sticks);
    }
    return e.count;
}

float md_gl_max_bond_length(const md_system_t* sys, const md_float3_t* xyz, const md_unitcell_t* cell) {
    if (md_unitcell_flags(cell) & MD_UNITCELL_PBC_ALL) {
        // A bond across the boundary is a vector of the lattice less the bond, and none of those is shorter than the smallest of
        // the diagonal
        md_float3_t ext = {0};
        md_unitcell_diag_extract_float(ext.elem, cell);
        float width = FLT_MAX;
        for (int i = 0; i < 3; ++i) {
            if (cell->flags & (MD_UNITCELL_PBC_X << i)) width = MD_MIN(width, ext.elem[i]);
        }
        return MD_MAX(3.0f, 0.5f * width);
    }

    float max_d2 = 0.0f;
    if (sys && xyz) {
        md_atom_pair_t pair;
        for (md_bond_walk_t w = md_bond_walk(&sys->bond, 0, sys->bond.count); md_bond_walk_next(&w, &pair, NULL);) {
            if ((size_t)pair.idx[0] >= sys->atom.count || (size_t)pair.idx[1] >= sys->atom.count) continue;
            const float d2 = md_float3_distance_squared(xyz[pair.idx[0]], xyz[pair.idx[1]]);
            if (d2 > max_d2) max_d2 = d2;
        }
    }
    return MD_MAX(5.0f, 1.5f * sqrtf(max_d2));
}

// ### SECONDARY STRUCTURE ###

typedef struct ss_weights_t {
    md_gl_secondary_structure_t*            out;
    const md_secondary_structure_t* const*  frames;
    size_t                                  frame_count;
    float                                   t;
    const md_protein_backbone_data_t*       backbone;
} ss_weights_t;

static inline bool ss_equal(md_gl_secondary_structure_t a, md_gl_secondary_structure_t b) {
    return a.helix == b.helix && a.sheet == b.sheet;
}

// Of a segment in a frame. inside: it has one on either side of it in its chain
static inline md_gl_secondary_structure_t ss_of_segment(const md_secondary_structure_t* ss, size_t i, bool inside) {
    const md_gl_secondary_structure_t coil = {0, 0};
    const md_gl_secondary_structure_t self = md_gl_secondary_structure_convert(ss[i]);
    if (!inside || !ss_equal(self, coil)) return self;
    const md_gl_secondary_structure_t prev = md_gl_secondary_structure_convert(ss[i - 1]);
    return ss_equal(prev, md_gl_secondary_structure_convert(ss[i + 1])) ? prev : self;
}

static void ss_weights_body(void* arg, uint32_t beg, uint32_t end, uint32_t thread_idx) {
    (void)thread_idx;
    const ss_weights_t* s = (const ss_weights_t*)arg;
    const uint32_t* offset = s->backbone->range.offset;
    const size_t range_count = s->backbone->range.count;
    size_t range = 0;
    for (size_t i = beg; i < end; ++i) {
        while (range < range_count && offset[range + 1] <= i) ++range;
        const bool inside = range < range_count && offset[range] < i && i + 1 < offset[range + 1];
        md_gl_secondary_structure_t w[4];
        for (size_t f = 0; f < s->frame_count; ++f) w[f] = ss_of_segment(s->frames[f], i, inside);

        md_gl_secondary_structure_t a = w[0], b = w[0];
        if (s->frame_count == 2) {
            b = w[1];
        } else if (s->frame_count == 4) {
            // Each by the frames on either side of it as they are, so that it is the same from both
            a = ss_equal(w[0], w[2]) ? w[0] : w[1];
            b = ss_equal(w[1], w[3]) ? w[1] : w[2];
        }
        s->out[i].helix = a.helix + (b.helix - a.helix) * s->t;
        s->out[i].sheet = a.sheet + (b.sheet - a.sheet) * s->t;
    }
}

void md_gl_secondary_structure_weights(md_gl_secondary_structure_t* out, const md_secondary_structure_t* const* frames, size_t frame_count, float t,
                                       const md_protein_backbone_data_t* backbone, const md_executor_t* ex) {
    MD_ASSERT(out && frames && backbone);
    MD_ASSERT(frame_count == 1 || frame_count == 2 || frame_count == 4);
    t = MD_CLAMP(t, 0.0f, 1.0f);
    if (frame_count == 4) t = t * t * t * (t * (t * 6.0f - 15.0f) + 10.0f);
    ss_weights_t s = { .out = out, .frames = frames, .frame_count = frame_count, .t = t, .backbone = backbone };
    md_parallel_for(ex, (uint32_t)backbone->segment.count, 1024, ss_weights_body, &s);
}

void md_gl_mol_set_secondary_structure(md_gl_mol_t* mol, const md_system_t* sys, const md_secondary_structure_t* const* frames,
                                       size_t frame_count, float t, const md_executor_t* ex) {
    MD_ASSERT(mol);
    MD_ASSERT(sys);
    const size_t count = sys->protein_backbone.segment.count;
    if (count == 0 || mol->backbone.count != count) return;
    md_temp_scope_t temp = md_temp_begin_avoid(mol->alloc);
    md_gl_secondary_structure_t* weights = md_temp_alloc_array(temp, md_gl_secondary_structure_t, count);
    md_gl_secondary_structure_weights(weights, frames, frame_count, t, &sys->protein_backbone, ex);
    md_gl_spline_set_cartoon(&mol->backbone, weights);
    md_temp_end(temp);
}

size_t md_gl_mol_batch_count(md_gl_mol_t* mol, const md_gl_rep_t* rep) {
    return emit_rep(NULL, 0, mol, rep);
}

size_t md_gl_mol_batches(md_gl_batch_t* out, size_t cap, md_gl_mol_t* mol, const md_gl_rep_t* rep) {
    MD_ASSERT(out || cap == 0);
    const size_t count = emit_rep(out, cap, mol, rep);
    return MD_MIN(count, cap);
}
