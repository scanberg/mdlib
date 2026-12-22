#include <md_chem.h>

#include <md_system.h>
#include <core/md_geom.h>
#include <md_attributes.h>
#include <md_element.h>
#include "md_infer_internal.h"

#include <core/md_common.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_log.h>
#include <core/md_vec_math.h>

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

// ### ELEMENTS ###

// Valence of the neutral atom in its lowest common state, 0 for elements outside of what perception handles
// (metals, noble gases, unknown): those take no part.
static inline int base_valence(md_atomic_number_t z) {
    switch (z) {
    case MD_Z_H:  return 1;
    case MD_Z_B:  return 3;
    case MD_Z_C:  return 4;
    case MD_Z_N:  return 3;
    case MD_Z_O:  return 2;
    case MD_Z_F:  return 1;
    case MD_Z_Si: return 4;
    case MD_Z_P:  return 3;
    case MD_Z_S:  return 2;
    case MD_Z_Cl: return 1;
    case 33:      return 3; // As
    case 34:      return 2; // Se
    case MD_Z_Br: return 1;
    case 52:      return 2; // Te
    case MD_Z_I:  return 1;
    default:      return 0;
    }
}

static inline bool is_chalcogen(md_atomic_number_t z) { return z == MD_Z_O || z == MD_Z_S || z == 34 || z == 52; }
static inline bool is_heavy_chalcogen(md_atomic_number_t z) { return z == MD_Z_S || z == 34 || z == 52; }
static inline bool is_pnictogen(md_atomic_number_t z) { return z == MD_Z_N || z == MD_Z_P || z == 33; }
static inline bool is_halogen_z(md_atomic_number_t z) { return z == MD_Z_F || z == MD_Z_Cl || z == MD_Z_Br || z == MD_Z_I; }

// Charge of a lone ion of the element, as found in biomolecular structures and simulations
static int monatomic_ion_charge(md_atomic_number_t z) {
    switch (z) {
    case 3: case 11: case 19: case 37: case 55: case 47:    return 1;   // Li Na K Rb Cs Ag
    case 4: case 12: case 20: case 38: case 56:             return 2;   // Be Mg Ca Sr Ba
    case 25: case 26: case 27: case 28: case 29: case 30:   return 2;   // Mn Fe Co Ni Cu Zn
    case 48: case 80: case 82:                              return 2;   // Cd Hg Pb
    case 13:                                                return 3;   // Al
    case MD_Z_F: case MD_Z_Cl: case MD_Z_Br: case MD_Z_I:   return -1;
    default:                                                return 0;
    }
}

enum {
    HMODE_ALL   = 0,    // Hydrogens on carbons present: all hydrogens explicit
    HMODE_POLAR = 1,    // Hydrogens on N, O, S only: carbons implicit (united atom)
    HMODE_NONE  = 2,    // No hydrogens
};

// What the perception works on: N atoms and their bonds, in indices of their own (those of the system for
// md_chem_perceive, of the region for md_chem_perceive_delta)
typedef struct chem_t {
    const md_float3_t* xyz;              // NULL without coordinates
    const md_unitcell_t* cell;
    size_t N;
    uint32_t flags;
    md_allocator_i* alloc;

    const md_atom_pair_t*  pairs;   // [num_bonds]
    const md_bond_flags_t* bflags;  // [num_bonds]
    const md_ring_data_t* rings;   // Rings with an atom out of range are left out

    // The edge of a region: atoms whose state is given, which take part with that charge, those implicit hydrogens
    // and that hybridization, want no pi bond and are never charged nor protonated (NULL: none)
    const uint8_t* frozen;
    const int8_t*  frozen_charge;
    const uint8_t* frozen_h_imp;
    const uint8_t* frozen_hyb;
    const uint8_t* ext_heavy;       // [N] Heavy neighbours outside of the N atoms (NULL: none)
    const uint8_t* ext_h;           // [N] Hydrogens outside of the N atoms (NULL: none)

    // The covalent graph between atoms that take part (no metals, no virtual sites, no coordination bonds), CSR
    uint32_t* off;
    uint32_t* nbr;
    uint32_t* nbr_bond;

    uint8_t* z;
    uint8_t* part;                  // Takes part
    uint8_t* mode;
    uint8_t* heavy;                 // Heavy neighbours
    uint8_t* h_exp;
    uint8_t* h_imp;
    int8_t*  charge;
    uint8_t* charge_fixed;
    uint8_t* metal_bound;           // Coordinates a metal: without hydrogens the metal takes the place of a proton
    uint8_t* hyb;                   // From the geometry: 1 sp, 2 sp2, 3 sp3, 0 unknown
    uint8_t* in_ring;
    uint8_t* ring_bond;             // [bond] The bond lies in a ring
    uint8_t* cap;                   // Pi bonds the atom wants, beyond the fixed ones
    uint8_t* left;                  // Pi bonds the atom still wants after matching

    size_t   num_bonds;
    uint8_t* bond_part;
    uint8_t* pi_fixed;              // Extra order given by the file, or settled before the matching (triple bonds)
    uint8_t* given;                 // The order is the file's: the matching leaves the bond alone
    uint8_t* pi_match;              // Extra order from the matching
    float*   ratio;                 // Length relative to the sum of the covalent radii, 1 without coordinates
    uint8_t* aromatic;
    uint8_t* delocalized;

    uint32_t* mark;                 // Visited, when equal to mark_gen
    uint32_t  mark_gen;
} chem_t;

// Starts a new set of marks, without clearing them all
static inline void mark_begin(chem_t* c) {
    c->mark_gen += 1;
    if (c->mark_gen == 0) {
        md_memset(c->mark, 0, sizeof(uint32_t) * c->N);
        c->mark_gen = 1;
    }
}

// Built with fast math: NAN is told by its bits, not by v != v
static inline bool float_bits_nan(float v) {
    uint32_t u;
    md_memcpy(&u, &v, sizeof(u));
    return (u & 0x7F800000u) == 0x7F800000u && (u & 0x007FFFFFu) != 0;
}

static inline int sigma(const chem_t* c, uint32_t i) {
    return (int)c->heavy[i] + (int)c->h_exp[i] + (int)c->h_imp[i];
}

static inline int pi_of_bond(const chem_t* c, uint32_t b) {
    return (int)c->pi_fixed[b] + (int)c->pi_match[b];
}

static inline int pi_sum(const chem_t* c, uint32_t i) {
    int s = 0;
    for (uint32_t k = c->off[i]; k < c->off[i + 1]; ++k) s += pi_of_bond(c, c->nbr_bond[k]);
    return s;
}

static inline md_float3_t bond_vec(const chem_t* c, uint32_t from, uint32_t to) {
    md_float3_t d = md_float3_sub(c->xyz[to], c->xyz[from]);
    // A bond is far shorter than 3 Å: only one split by the periodic boundary pays for the minimum image
    if (md_float3_dot(d, d) > 9.0f) md_geom_min_image(d.elem, 0, 1, c->cell);
    return d;
}

// ### GEOMETRY ###

// Hybridization from the geometry around a heavy atom: the angles between its bonds, and for a terminal atom the
// length of its bond. 1 sp, 2 sp2, 3 sp3, 0 unknown.
static uint8_t geometric_hybridization(const chem_t* c, uint32_t i) {
    if (!c->xyz) return 0;
    md_float3_t v[4];
    uint32_t nb[4];
    int n = 0;
    for (uint32_t k = c->off[i]; k < c->off[i + 1] && n < 4; ++k) {
        nb[n] = c->nbr[k];
        v[n] = bond_vec(c, i, c->nbr[k]);
        n += 1;
    }
    const int total = (int)(c->off[i + 1] - c->off[i]) + (int)c->h_imp[i];
    if (total >= 4) return 3;
    if (n == 3) {
        const float sum = (float)MD_RAD_TO_DEG(md_float3_angle(v[0], v[1]) + md_float3_angle(v[1], v[2]) + md_float3_angle(v[0], v[2]));
        return sum >= 350.0f ? 2 : 3;
    }
    if (n == 2) {
        // The angle is only compared, so by its cosine: no atan2 for every water oxygen of a solvent
        const float len = sqrtf(md_float3_dot(v[0], v[0]) * md_float3_dot(v[1], v[1]));
        const float cos_a = len > 0.0f ? md_float3_dot(v[0], v[1]) / len : 1.0f;
        if (cos_a < -0.96592583f) return 1;     // Above 165 degrees
        // sp2 has a short bond (a double or aromatic one), whatever the angle: about 108 in a five membered ring.
        // Without one only a wide angle says sp2: a CH2 in a ring is often opened to 117.
        float rmin = FLT_MAX;
        for (uint32_t k = c->off[i]; k < c->off[i + 1]; ++k) {
            if (c->z[c->nbr[k]] != MD_Z_H) rmin = MD_MIN(rmin, c->ratio[c->nbr_bond[k]]);
        }
        if (rmin < 0.83f) return 1;     // A triple bond, also bent (in a strained ring)
        if (rmin < 0.94f) return 2;
        return cos_a < -0.61566148f ? 2 : 3;    // Above 128 degrees
    }
    if (n == 1) {
        if (c->z[nb[0]] == MD_Z_H) return 3;
        const float r = c->ratio[c->nbr_bond[c->off[i]]];
        if (r < 0.83f) return 1;
        if (r < 0.935f) return 2;
        return 3;
    }
    return 3;
}

static float planar_angle_sum(const chem_t* c, uint32_t i) {
    if (!c->xyz || c->off[i + 1] - c->off[i] != 3) return 0.0f;
    md_float3_t v[3];
    for (int k = 0; k < 3; ++k) v[k] = bond_vec(c, i, c->nbr[c->off[i] + k]);
    return (float)MD_RAD_TO_DEG(md_float3_angle(v[0], v[1]) + md_float3_angle(v[1], v[2]) + md_float3_angle(v[0], v[2]));
}

// ### SETUP ###

// The atoms and the bonds of the system, which md_chem_perceive works on as they are
static void setup_system(chem_t* c, const md_system_t* sys, const md_ring_data_t* rings) {
    const size_t N = c->N;
    c->z     = md_alloc(c->alloc, N);
    c->part  = md_alloc(c->alloc, N);
    for (size_t i = 0; i < N; ++i) {
        const md_atomic_number_t z = md_atom_atomic_number(&sys->atom, i);
        c->z[i] = (uint8_t)z;
        c->part[i] = base_valence(z) > 0 && md_atom_particle_kind(&sys->atom, i) == MD_PARTICLE_ATOM;
    }

    c->num_bonds = sys->bond.count;
    c->pairs     = sys->bond.explicit_pairs;
    c->bflags    = sys->bond.explicit_flags;
    c->rings     = rings;
    c->metal_bound = md_alloc(c->alloc, MD_MAX(N, 1));
    md_memset(c->metal_bound, 0, MD_MAX(N, 1));
    for (size_t b = 0; b < c->num_bonds; ++b) {
        const md_atom_pair_t p = sys->bond.explicit_pairs[b];
        if (p.idx[0] < 0 || p.idx[1] < 0 || (size_t)p.idx[0] >= N || (size_t)p.idx[1] >= N) continue;
        if (sys->bond.explicit_flags && !md_bond_is_graph(sys->bond.explicit_flags[b])) continue;   // A spring, which binds nothing
        const bool m0 = !c->part[p.idx[0]] && c->z[p.idx[0]] > 2;
        const bool m1 = !c->part[p.idx[1]] && c->z[p.idx[1]] > 2;
        if (m0 && c->part[p.idx[1]]) c->metal_bound[p.idx[1]] = 1;
        if (m1 && c->part[p.idx[0]]) c->metal_bound[p.idx[0]] = 1;
    }
}

// The covalent graph of the atoms that take part (c->z, c->part, c->pairs and c->bflags set), and the lengths of its bonds
static void build_graph(chem_t* c) {
    const size_t N = c->N;
    c->bond_part = md_alloc(c->alloc, MD_MAX(c->num_bonds, 1));
    uint32_t* deg = md_alloc(c->alloc, sizeof(uint32_t) * (N + 1));
    md_memset(deg, 0, sizeof(uint32_t) * (N + 1));
    for (size_t b = 0; b < c->num_bonds; ++b) {
        const md_atom_pair_t p = c->pairs[b];
        const md_bond_flags_t f = c->bflags[b];
        const bool ok = p.idx[0] >= 0 && p.idx[1] >= 0 && (size_t)p.idx[0] < N && (size_t)p.idx[1] < N && p.idx[0] != p.idx[1] &&
                        c->part[p.idx[0]] && c->part[p.idx[1]] && md_bond_kind(f) == MD_BOND_KIND_COVALENT;
        c->bond_part[b] = ok;
        if (ok) {
            deg[p.idx[0]] += 1;
            deg[p.idx[1]] += 1;
        }
    }
    c->off = md_alloc(c->alloc, sizeof(uint32_t) * (N + 1));
    c->off[0] = 0;
    for (size_t i = 0; i < N; ++i) c->off[i + 1] = c->off[i] + deg[i];
    const uint32_t total = c->off[N];
    c->nbr      = md_alloc(c->alloc, sizeof(uint32_t) * MD_MAX(total, 1));
    c->nbr_bond = md_alloc(c->alloc, sizeof(uint32_t) * MD_MAX(total, 1));
    md_memset(deg, 0, sizeof(uint32_t) * (N + 1));
    for (size_t b = 0; b < c->num_bonds; ++b) {
        if (!c->bond_part[b]) continue;
        const uint32_t x = (uint32_t)c->pairs[b].idx[0];
        const uint32_t y = (uint32_t)c->pairs[b].idx[1];
        c->nbr[c->off[x] + deg[x]] = y; c->nbr_bond[c->off[x] + deg[x]] = (uint32_t)b; deg[x] += 1;
        c->nbr[c->off[y] + deg[y]] = x; c->nbr_bond[c->off[y] + deg[y]] = (uint32_t)b; deg[y] += 1;
    }

    c->ratio = md_alloc(c->alloc, sizeof(float) * MD_MAX(c->num_bonds, 1));
    for (size_t b = 0; b < c->num_bonds; ++b) {
        c->ratio[b] = 1.0f;
        if (!c->bond_part[b] || !c->xyz) continue;
        // Bonds to hydrogens are never double, and their lengths say nothing the angles do not
        if (c->z[c->pairs[b].idx[0]] == MD_Z_H || c->z[c->pairs[b].idx[1]] == MD_Z_H) continue;
        const uint32_t x = (uint32_t)c->pairs[b].idx[0];
        const uint32_t y = (uint32_t)c->pairs[b].idx[1];
        const float sum = md_atomic_number_covalent_radius(c->z[x]) + md_atomic_number_covalent_radius(c->z[y]);
        if (sum > 0) c->ratio[b] = md_float3_length(bond_vec(c, x, y)) / sum;
    }
}

// Hydrogen mode of each atom: by residue where there are residues, by molecule otherwise

static void assign_modes(chem_t* c, const md_system_t* sys) {
    const size_t N = c->N;
    c->mode = md_alloc(c->alloc, N);
    uint32_t* group = md_alloc(c->alloc, sizeof(uint32_t) * MD_MAX(N, 1));

    if (sys->residue.count && sys->residue.atom_offset) {
        for (size_t i = 0; i < N; ++i) group[i] = UINT32_MAX;
        for (size_t ci = 0; ci < sys->residue.count; ++ci) {
            const md_urange_t r = md_system_residue_atom_range(sys, ci);
            for (uint32_t i = r.beg; i < r.end && i < N; ++i) group[i] = (uint32_t)ci;
        }
        // Atoms outside of every residue form their own groups by molecule
        for (size_t i = 0; i < N; ++i) if (group[i] == UINT32_MAX) group[i] = (uint32_t)(sys->residue.count + i);
    } else {
        // By molecule: union find (md_infer_internal.h) over the groups, as indices below INT32_MAX
        int32_t* parent = (int32_t*)group;
        for (size_t i = 0; i < N; ++i) parent[i] = (int32_t)i;
        for (size_t i = 0; i < N; ++i) {
            for (uint32_t k = c->off[i]; k < c->off[i + 1]; ++k) {
                const int32_t a = uf_find(parent, (int32_t)i);
                const int32_t b = uf_find(parent, (int32_t)c->nbr[k]);
                if (a != b) parent[MD_MAX(a, b)] = MD_MIN(a, b);
            }
        }
        for (size_t i = 0; i < N; ++i) parent[i] = uf_find(parent, (int32_t)i);
    }

    // Per group: any hydrogen, any hydrogen on a carbon
    const size_t num_groups = sys->residue.count + N;
    uint8_t* has = md_alloc(c->alloc, MD_MAX(num_groups, 1));
    md_memset(has, 0, num_groups);
    for (size_t i = 0; i < N; ++i) {
        if (c->z[i] != MD_Z_H) continue;
        has[group[i]] |= 1;
        for (uint32_t k = c->off[i]; k < c->off[i + 1]; ++k) {
            if (c->z[c->nbr[k]] == MD_Z_C) has[group[i]] |= 2;
        }
    }
    for (size_t i = 0; i < N; ++i) {
        const uint8_t h = has[group[i]];
        c->mode[i] = (h & 2) ? HMODE_ALL : (h & 1) ? HMODE_POLAR : HMODE_NONE;
    }
}

static int find_bond(const chem_t* c, uint32_t a, uint32_t b) {
    for (uint32_t k = c->off[a]; k < c->off[a + 1]; ++k) if (c->nbr[k] == b) return (int)c->nbr_bond[k];
    return -1;
}

static void mark_rings(chem_t* c) {
    c->in_ring = md_alloc(c->alloc, c->N);
    md_memset(c->in_ring, 0, c->N);
    c->ring_bond = md_alloc(c->alloc, MD_MAX(c->num_bonds, 1));
    md_memset(c->ring_bond, 0, MD_MAX(c->num_bonds, 1));
    const md_ring_data_t* rings = c->rings;
    const size_t num = rings ? md_ring_data_count(rings) : 0;
    for (size_t r = 0; r < num; ++r) {
        const int32_t* ring = md_ring_atoms(rings, r);
        const size_t n = md_ring_size(rings, r);
        bool valid = true;
        for (size_t k = 0; k < n; ++k) valid &= ring[k] >= 0 && (size_t)ring[k] < c->N;
        if (!valid) continue;
        for (size_t k = 0; k < n; ++k) {
            c->in_ring[ring[k]] = 1;
            const int b = find_bond(c, (uint32_t)ring[k], (uint32_t)ring[(k + 1) % n]);
            if (b >= 0) c->ring_bond[b] = 1;
        }
    }
}

// Valence the atom has to fill with its sigma bonds and pi bonds, given its sigma bonds and charge. Sets the charge
// of atoms whose sigma bonds alone call for one (ammonium N+, oxonium O+, borate B-).
static int target_valence(chem_t* c, uint32_t i) {
    const md_atomic_number_t z = c->z[i];
    const int s = sigma(c, i);
    const int base = base_valence(z);
    // Clusters (boranes, carboranes) have more sigma bonds than any classical valence: nothing to place
    if ((z == MD_Z_B || z == MD_Z_C) && s >= 5) return s;
    if (c->charge_fixed[i] || c->charge[i]) {
        const int q = c->charge[i];
        if (z == MD_Z_C || z == MD_Z_Si) return 4 - abs(q);
        if (z == MD_Z_B) return 3 - q;
        if (is_pnictogen(z) || is_chalcogen(z)) {
            // Hypervalent with a charge: keep the expanded valence
            if (z != MD_Z_N && z != MD_Z_O && s > base + q) return s + ((s - base - q) & 1);
            return base + q;
        }
        return base - q;
    }
    switch (z) {
    case MD_Z_N:
        if (s >= 4) { c->charge[i] = 1; return 4; }
        return 3;
    case MD_Z_O:
        if (s >= 3) { c->charge[i] = 1; return 3; }
        return 2;
    case MD_Z_B:
        if (s >= 4) { c->charge[i] = -1; return 4; }
        return 3;
    case MD_Z_P: case 33:
        if (s >= 4) return 5;   // Phosphate, phosphine oxide: P=O
        return 3;
    case MD_Z_S: case 34: case 52:
        if (s == 3) return 4;   // Sulfoxide
        if (s >= 4) return 6;   // Sulfone, sulfonamide, sulfate
        return 2;
    case MD_Z_Cl: case MD_Z_Br: case MD_Z_I:
        if (s >= 2) return 7;   // Perchlorate and kin
        return 1;
    default:
        return base;
    }
}

// Implicit hydrogens from the geometry and the valence. Carbons in residues without hydrogens on carbon, and every
// heavy atom in residues without any hydrogen. N, O and S start with those the geometry demands (an sp3 amine, an
// alcohol); whether the rest are protonated is settled after the matching.
static void implicit_hydrogens(chem_t* c) {
    for (size_t i = 0; i < c->N; ++i) {
        c->h_imp[i] = 0;
        if (c->frozen && c->frozen[i]) { c->h_imp[i] = c->frozen_h_imp[i]; continue; }
        if (!c->part[i] || c->z[i] == MD_Z_H || is_halogen_z(c->z[i])) continue;
        const int mode = c->mode[i];
        if (mode == HMODE_ALL) continue;
        const md_atomic_number_t z = c->z[i];
        if (mode == HMODE_POLAR && z != MD_Z_C && z != MD_Z_B && z != MD_Z_Si) continue;

        const int n = (int)c->heavy[i] + (int)c->h_exp[i];
        const int hyb = c->hyb[i] ? c->hyb[i] : 3;
        const int pi = 3 - hyb;
        if (c->charge_fixed[i] && mode == HMODE_NONE) {
            // A charge the file gives sets the valence; the geometry says how much of it is pi bonds (a flat N+
            // has one: the protonated N of a cationic histidine, a pyridinium)
            const int q = c->charge[i];
            int v = base_valence(z);
            if (z == MD_Z_C || z == MD_Z_Si) v = 4 - abs(q);
            else if (z == MD_Z_B) v = 3 - q;
            else if (is_pnictogen(z) || is_chalcogen(z)) v = base_valence(z) + q;
            c->h_imp[i] = (uint8_t)MD_MAX(0, v - n - pi);
            continue;
        }
        if (z == MD_Z_C || z == MD_Z_Si) {
            c->h_imp[i] = (uint8_t)MD_MAX(0, 4 - n - pi);
        } else if (z == MD_Z_B) {
            c->h_imp[i] = (uint8_t)MD_MAX(0, 3 - n);
        } else if (z == MD_Z_N) {
            // An sp3 amine. A flat terminal N has at least one (=NH, or -NH2 conjugated: the matching decides), a
            // linear one none (nitrile); anything else flat waits for the matching.
            if (hyb == 3 && c->hyb[i]) c->h_imp[i] = (uint8_t)MD_MAX(0, 3 - n);
            else if (n == 1 && c->hyb[i] == 2) c->h_imp[i] = 1;
            if (n == 0) c->h_imp[i] = 3;
        } else if (z == MD_Z_O) {
            if (n == 0) c->h_imp[i] = 2;                    // Water
            else if (n == 1 && c->hyb[i]) {
                // A terminal oxygen on an atom which cannot take a double bond (an sp3 carbon), or bonded to a
                // carbon by a single bond (a phenol, enol, the OH of an acid), is a hydroxyl: the matching would
                // otherwise rather make quinones. The oxygens of P, S, As and Cl are left to the matching (P=O).
                uint32_t nb = UINT32_MAX;
                float r = 0;
                for (uint32_t k = c->off[i]; k < c->off[i + 1]; ++k) {
                    if (c->z[c->nbr[k]] != MD_Z_H) { nb = c->nbr[k]; r = c->ratio[c->nbr_bond[k]]; }
                }
                const md_atomic_number_t zn = nb != UINT32_MAX ? c->z[nb] : 0;
                if (zn == MD_Z_C || zn == MD_Z_Si || zn == MD_Z_B) {
                    const int nn = (int)c->heavy[nb] + (int)c->h_exp[nb];
                    // The C-O of a phenol is 1.36 A (0.96 of the radii), of an acid 1.31 (0.92), a C=O 1.23 (0.87).
                    // Acids (another terminal O or S on the carbon) are left to the matching and to the pH.
                    int terminal = 0;
                    for (uint32_t k = c->off[nb]; k < c->off[nb + 1]; ++k) terminal += is_chalcogen(c->z[c->nbr[k]]) && c->heavy[c->nbr[k]] == 1;
                    if ((hyb == 3 && nn >= 4) || (r >= 0.945f && terminal == 1)) c->h_imp[i] = 1;
                }
            }
        } else if (is_heavy_chalcogen(z)) {
            if (n == 0) c->h_imp[i] = 2;
        }
    }
}

// N-oxides and nitro groups in their charge separated form: an N with three sigma bonds and a terminal O without
// hydrogen is N+ and the O, of the longest such bond, O-. The N then takes its pi bond where it is conjugated
// (pyridine N-oxide, nitrone, the other O of a nitro group). Without hydrogens the O must be short enough not to be
// an N-OH (hydroxylamine, hydroxamic acid).
static void charge_n_oxides(chem_t* c) {
    for (size_t i = 0; i < c->N; ++i) {
        if (!c->part[i] || c->z[i] != MD_Z_N || sigma(c, (uint32_t)i) != 3 || c->charge[i] || c->charge_fixed[i]) continue;
        int best = -1;
        float best_ratio = 0;
        for (uint32_t k = c->off[i]; k < c->off[i + 1]; ++k) {
            const uint32_t o = c->nbr[k];
            if (c->z[o] != MD_Z_O || c->heavy[o] != 1 || c->h_exp[o] + c->h_imp[o] != 0 || c->charge[o] || c->charge_fixed[o]) continue;
            const float r = c->ratio[c->nbr_bond[k]];
            if (c->mode[o] == HMODE_NONE && c->xyz && r > 0.98f) continue;
            if (best < 0 || r > best_ratio) {
                best = (int)o;
                best_ratio = r;
            }
        }
        if (best >= 0) {
            c->charge[i] = 1;
            c->charge[best] = -1;
        }
    }
}

// ### MATCHING ###
// Maximum matching in a general graph (Edmonds), over vertices which stand for the pi bonds an atom wants: an atom
// wanting two has two vertices. The graphs are the conjugated parts of molecules, small.

typedef struct matcher_t {
    int n;
    int* adj_off;
    int* adj;
    int* match;
    int* p;
    int* base;
    int* q;
    uint8_t* used;
    uint8_t* blossom;
    uint8_t* lca_used;
} matcher_t;

static int mt_lca(matcher_t* m, int a, int b) {
    md_memset(m->lca_used, 0, (size_t)m->n);
    for (;;) {
        a = m->base[a];
        m->lca_used[a] = 1;
        if (m->match[a] == -1) break;
        a = m->p[m->match[a]];
    }
    for (;;) {
        b = m->base[b];
        if (m->lca_used[b]) return b;
        b = m->p[m->match[b]];
    }
}

static void mt_mark_path(matcher_t* m, int v, int b, int children) {
    while (m->base[v] != b) {
        m->blossom[m->base[v]] = m->blossom[m->base[m->match[v]]] = 1;
        m->p[v] = children;
        children = m->match[v];
        v = m->p[m->match[v]];
    }
}

static int mt_find_path(matcher_t* m, int root) {
    const int n = m->n;
    md_memset(m->used, 0, (size_t)n);
    for (int i = 0; i < n; ++i) { m->p[i] = -1; m->base[i] = i; }
    m->used[root] = 1;
    int qh = 0, qt = 0;
    m->q[qt++] = root;
    while (qh < qt) {
        const int v = m->q[qh++];
        for (int k = m->adj_off[v]; k < m->adj_off[v + 1]; ++k) {
            int to = m->adj[k];
            if (m->base[v] == m->base[to] || m->match[v] == to) continue;
            if (to == root || (m->match[to] != -1 && m->p[m->match[to]] != -1)) {
                const int curbase = mt_lca(m, v, to);
                md_memset(m->blossom, 0, (size_t)n);
                mt_mark_path(m, v, curbase, to);
                mt_mark_path(m, to, curbase, v);
                for (int i = 0; i < n; ++i) {
                    if (m->blossom[m->base[i]]) {
                        m->base[i] = curbase;
                        if (!m->used[i]) {
                            m->used[i] = 1;
                            m->q[qt++] = i;
                        }
                    }
                }
            } else if (m->p[to] == -1) {
                m->p[to] = v;
                if (m->match[to] == -1) return to;
                to = m->match[to];
                m->used[to] = 1;
                m->q[qt++] = to;
            }
        }
    }
    return -1;
}

typedef struct vedge_t {
    float key;
    int a, b;
} vedge_t;

static int compare_vedge(const void* x, const void* y) {
    const vedge_t* a = (const vedge_t*)x;
    const vedge_t* b = (const vedge_t*)y;
    if (a->key != b->key) return a->key < b->key ? -1 : 1;
    if (a->a != b->a) return a->a < b->a ? -1 : 1;
    return (a->b > b->b) - (a->b < b->b);
}

// Collects the atoms that want pi bonds and are connected to 'seed' through bonds between such atoms
static size_t collect_component(chem_t* c, uint32_t seed, uint32_t* out) {
    size_t n = 0;
    if (!c->cap[seed] || c->mark[seed] == c->mark_gen) return 0;
    out[n++] = seed;
    c->mark[seed] = c->mark_gen;
    for (size_t h = 0; h < n; ++h) {
        const uint32_t a = out[h];
        for (uint32_t k = c->off[a]; k < c->off[a + 1]; ++k) {
            const uint32_t b = c->nbr[k];
            if (c->cap[b] && c->mark[b] != c->mark_gen) {
                c->mark[b] = c->mark_gen;
                out[n++] = b;
            }
        }
    }
    return n;
}

enum { RELOCATE_NONE = 0, RELOCATE_GEOMETRY = 1, RELOCATE_SCORE = 2 };

// How well an atom resolves a pi bond it cannot have: a terminal O or S as an anion (or protonated), an N charged or
// protonated, a P or hypervalent S as a cation. A carbon left wanting is a radical or carbocation.
static int free_score(const chem_t* c, uint32_t a) {
    const md_atomic_number_t z = c->z[a];
    // Without hydrogens what is left is protonated, and which atom is a tautomer. Carbons are avoided, and an N is
    // protonated before an O or S: amide, lactam, thioamide and thiourea over imidic acid and isothiourea; a
    // terminal N most of all: amino over imino (aminopyridine, adenine, cytosine). Otherwise the geometry decides.
    if (c->mode[a] == HMODE_NONE) {
        if (z == MD_Z_C || z == MD_Z_Si || z == MD_Z_B) return 0;
        if (z == MD_Z_N) return c->heavy[a] <= 1 ? 3 : 2;
        return 1;
    }
    if (is_chalcogen(z)) return c->heavy[a] <= 1 ? 3 : 1;
    if (z == MD_Z_N) return 2;
    if (z == MD_Z_P || z == 33) return 1;
    return 0;
}

// Matches the atoms of one component; returns the number of pi bonds left wanting
static int match_component(chem_t* c, const uint32_t* atoms, size_t num, int32_t* vbase, int relocate) {
    // Two atoms wanting one pi bond each (a carbonyl, most of them): nothing to choose
    if (num == 2 && c->cap[atoms[0]] == 1 && c->cap[atoms[1]] == 1) {
        const uint32_t a = atoms[0], b = atoms[1];
        int bond = -1;
        for (uint32_t k = c->off[a]; k < c->off[a + 1]; ++k) {
            c->pi_match[c->nbr_bond[k]] = 0;
            if (c->nbr[k] == b) bond = (int)c->nbr_bond[k];
        }
        for (uint32_t k = c->off[b]; k < c->off[b + 1]; ++k) c->pi_match[c->nbr_bond[k]] = 0;
        const bool too_long = bond >= 0 && ((c->xyz && c->ratio[bond] >= 0.95f && (c->mode[a] == HMODE_NONE || c->mode[b] == HMODE_NONE)) || c->given[bond]);
        if (bond >= 0 && !too_long) {
            c->pi_match[bond] = 1;
            c->left[a] = c->left[b] = 0;
            return 0;
        }
        c->left[a] = c->left[b] = 1;
        return 2;
    }

    md_allocator_i* arena = c->alloc;
    const size_t arena_pos = md_vm_arena_get_pos(arena);

    // Vertices
    int nv = 0;
    for (size_t k = 0; k < num; ++k) {
        vbase[atoms[k]] = nv;
        nv += c->cap[atoms[k]];
        c->left[atoms[k]] = c->cap[atoms[k]];
    }
    // Reset the matching of the component's bonds
    for (size_t k = 0; k < num; ++k) {
        const uint32_t a = atoms[k];
        for (uint32_t j = c->off[a]; j < c->off[a + 1]; ++j) c->pi_match[c->nbr_bond[j]] = 0;
    }

    md_array(vedge_t) edges = 0;
    for (size_t k = 0; k < num; ++k) {
        const uint32_t a = atoms[k];
        for (uint32_t j = c->off[a]; j < c->off[a + 1]; ++j) {
            const uint32_t b = c->nbr[j];
            if (b <= a || !c->cap[b] || vbase[b] < 0 || c->given[c->nbr_bond[j]]) continue;
            const float key = c->ratio[c->nbr_bond[j]];
            // Without hydrogens the lengths are the evidence: a bond as long as a single one is not made double (the
            // N-N of a hydrazide, the link of a biaryl)
            if (c->xyz && key >= 0.95f && (c->mode[a] == HMODE_NONE || c->mode[b] == HMODE_NONE)) continue;
            for (int x = 0; x < c->cap[a]; ++x) {
                for (int y = 0; y < c->cap[b]; ++y) {
                    vedge_t e = { key, vbase[a] + x, vbase[b] + y };
                    md_array_push(edges, e, arena);
                }
            }
        }
    }
    const size_t ne = md_array_size(edges);

    matcher_t m = { .n = nv };
    m.adj_off = md_alloc(arena, sizeof(int) * (nv + 1));
    m.adj     = md_alloc(arena, sizeof(int) * MD_MAX(2 * ne, 1));
    float* adj_key = md_alloc(arena, sizeof(float) * MD_MAX(2 * ne, 1));
    m.match   = md_alloc(arena, sizeof(int) * MD_MAX(nv, 1));
    m.p       = md_alloc(arena, sizeof(int) * MD_MAX(nv, 1));
    m.base    = md_alloc(arena, sizeof(int) * MD_MAX(nv, 1));
    m.q       = md_alloc(arena, sizeof(int) * MD_MAX(nv, 1));
    m.used    = md_alloc(arena, MD_MAX(nv, 1));
    m.blossom = md_alloc(arena, MD_MAX(nv, 1));
    m.lca_used = md_alloc(arena, MD_MAX(nv, 1));

    if (ne) qsort(edges, ne, sizeof(vedge_t), compare_vedge);
    int* deg = md_alloc(arena, sizeof(int) * (nv + 1));
    md_memset(deg, 0, sizeof(int) * (nv + 1));
    for (size_t e = 0; e < ne; ++e) { deg[edges[e].a] += 1; deg[edges[e].b] += 1; }
    m.adj_off[0] = 0;
    for (int v = 0; v < nv; ++v) m.adj_off[v + 1] = m.adj_off[v] + deg[v];
    md_memset(deg, 0, sizeof(int) * (nv + 1));
    for (size_t e = 0; e < ne; ++e) {
        const int a = edges[e].a, b = edges[e].b;
        adj_key[m.adj_off[a] + deg[a]] = edges[e].key;
        adj_key[m.adj_off[b] + deg[b]] = edges[e].key;
        m.adj[m.adj_off[a] + deg[a]++] = b;
        m.adj[m.adj_off[b] + deg[b]++] = a;
    }

    // Greedy start: the shortest bonds (relative to single) first
    for (int v = 0; v < nv; ++v) m.match[v] = -1;
    for (size_t e = 0; e < ne; ++e) {
        const int a = edges[e].a, b = edges[e].b;
        if (m.match[a] == -1 && m.match[b] == -1) {
            m.match[a] = b;
            m.match[b] = a;
        }
    }
    // Vertex back to atom
    uint32_t* vatom = md_alloc(arena, sizeof(uint32_t) * MD_MAX(nv, 1));
    for (size_t k = 0; k < num; ++k) {
        for (int x = 0; x < c->cap[atoms[k]]; ++x) vatom[vbase[atoms[k]] + x] = atoms[k];
    }

    // Augment to a maximum matching. A vertex once matched stays matched, so the roots are taken carbons first and
    // the atoms which resolve a missing pi bond best (free_score) last: those are the ones left over.
    for (int level = 0; level <= 3; ++level) {
        for (int v = 0; v < nv; ++v) {
            if (m.match[v] != -1 || free_score(c, vatom[v]) != level) continue;
            int u = mt_find_path(&m, v);
            while (u != -1) {
                const int pv = m.p[u];
                const int ppv = m.match[pv];
                m.match[u] = pv;
                m.match[pv] = u;
                u = ppv;
            }
        }
    }


    // A maximum matching may leave any of several vertices unmatched, and the augmentation does not look at the
    // bond lengths. Unmatched vertices are moved along even alternating paths u - x1 = y1 - x2 = y2 ... yk, which
    // match u and free yk: to an atom that resolves the missing pi bond better (RELOCATE_SCORE: a terminal O becomes
    // an anion, an N is protonated or charged; a carbon is avoided), or, as well, where the double bonds come out
    // shorter (RELOCATE_GEOMETRY: the C=O of an amide rather than a quinoid C=N).
    int*   via   = md_alloc(arena, sizeof(int) * MD_MAX(nv, 1));
    int*   from  = md_alloc(arena, sizeof(int) * MD_MAX(nv, 1));
    float* delta = md_alloc(arena, sizeof(float) * MD_MAX(nv, 1));
    for (int u = 0; u < nv && relocate; ++u) {
        if (m.match[u] != -1) continue;
        const int su = free_score(c, vatom[u]);
        md_memset(m.used, 0, (size_t)nv);
        int qh = 0, qt = 0;
        m.q[qt++] = u;
        m.used[u] = 1;
        delta[u] = 0;
        int best = -1, best_gain = 0;
        float best_delta = -0.02f;      // Shorter by more than noise
        while (qh < qt) {
            const int y = m.q[qh++];
            for (int k = m.adj_off[y]; k < m.adj_off[y + 1]; ++k) {
                const int x = m.adj[k];
                if (m.used[x] || m.match[x] == -1 || m.match[y] == x) continue;
                const int y2 = m.match[x];
                if (m.used[y2]) continue;
                // Length of the matched edge x = y2
                float matched = 1.0f;
                for (int j = m.adj_off[x]; j < m.adj_off[x + 1]; ++j) if (m.adj[j] == y2) { matched = adj_key[j]; break; }
                m.used[x] = m.used[y2] = 1;
                from[x] = y;
                via[y2] = x;
                delta[y2] = delta[y] + adj_key[k] - matched;
                m.q[qt++] = y2;
                const int gain = free_score(c, vatom[y2]) - su;
                // Before the fixes a carbon keeps what it lacks (a cation nearby may complete it), except without
                // hydrogens, where the only fix is the protonation of a heteroatom anyway
                if (gain < 0 || (relocate == RELOCATE_GEOMETRY && gain > 0 && c->mode[vatom[u]] != HMODE_NONE)) continue;
                if (gain > best_gain || (gain == best_gain && delta[y2] < best_delta)) {
                    best = y2;
                    best_gain = gain;
                    best_delta = delta[y2];
                }
            }
        }
        if (best == -1) continue;
        int cur = best;
        m.match[cur] = -1;
        for (;;) {
            const int x = via[cur];
            const int y = from[x];
            m.match[x] = y;
            m.match[y] = x;
            if (y == u) break;
            cur = y;
        }
    }
    int left = 0;
    for (int v = 0; v < nv; ++v) {
        const int u = m.match[v];
        if (u == -1) { left += 1; continue; }
        if (u < v) continue;
        const uint32_t a = vatom[v], b = vatom[u];
        for (uint32_t j = c->off[a]; j < c->off[a + 1]; ++j) {
            if (c->nbr[j] == b) { c->pi_match[c->nbr_bond[j]] += 1; break; }
        }
        c->left[a] -= 1;
        c->left[b] -= 1;
    }
    for (size_t k = 0; k < num; ++k) vbase[atoms[k]] = -1;
    md_vm_arena_set_pos_back(arena, arena_pos);
    return left;
}

static int match_all(chem_t* c, uint32_t* buf, int32_t* vbase, int relocate) {
    mark_begin(c);
    int left = 0;
    for (size_t i = 0; i < c->N; ++i) {
        if (!c->cap[i] || c->mark[i] == c->mark_gen) continue;
        const size_t n = collect_component(c, (uint32_t)i, buf);
        if (relocate == RELOCATE_SCORE) {
            // Only what is left wanting is moved: components matched completely stay as they are
            int want = 0;
            for (size_t k = 0; k < n; ++k) want += c->left[buf[k]];
            if (!want) continue;
        }
        left += match_component(c, buf, n, vbase, relocate);
    }
    return left;
}

// An oxygen (or S) on the end of a group with another such oxygen: carboxylate, phosphate, sulfonate, nitro
static bool in_anionic_group(const chem_t* c, uint32_t o) {
    if (c->heavy[o] != 1 || c->h_exp[o] + c->h_imp[o] != 0) return false;
    uint32_t center = UINT32_MAX;
    for (uint32_t k = c->off[o]; k < c->off[o + 1]; ++k) if (c->z[c->nbr[k]] != MD_Z_H) center = c->nbr[k];
    if (center == UINT32_MAX) return false;
    const md_atomic_number_t zc = c->z[center];
    if (!(zc == MD_Z_C || zc == MD_Z_N || zc == MD_Z_P || zc == MD_Z_S || zc == 33 || zc == 34 || zc == MD_Z_Cl)) return false;
    int terminal = 0;
    for (uint32_t k = c->off[center]; k < c->off[center + 1]; ++k) {
        const uint32_t x = c->nbr[k];
        if (is_chalcogen(c->z[x]) && c->heavy[x] == 1 && c->h_exp[x] + c->h_imp[x] == 0) terminal += 1;
    }
    return terminal >= 2;
}

// The components a change at atom x touches: those of x, of its neighbours and of 'seed'. Returns the pi bonds they
// leave wanting, after matching them again if 'rematch'.
static int region_seed(chem_t* c, uint32_t s, bool rematch, uint32_t* buf, int32_t* vbase) {
    if (!c->cap[s] || c->mark[s] == c->mark_gen) return 0;
    const size_t n = collect_component(c, s, buf);
    if (rematch) return match_component(c, buf, n, vbase, RELOCATE_GEOMETRY);
    int left = 0;
    for (size_t k = 0; k < n; ++k) left += c->left[buf[k]];
    return left;
}

static int region(chem_t* c, uint32_t seed, uint32_t x, bool rematch, uint32_t* buf, int32_t* vbase) {
    if (rematch) {
        for (uint32_t k = c->off[x]; k < c->off[x + 1]; ++k) c->pi_match[c->nbr_bond[k]] = 0;
        if (!c->cap[x]) c->left[x] = 0;
    }
    mark_begin(c);
    int left = region_seed(c, seed, rematch, buf, vbase) + region_seed(c, x, rematch, buf, vbase);
    for (uint32_t k = c->off[x]; k < c->off[x + 1]; ++k) left += region_seed(c, c->nbr[k], rematch, buf, vbase);
    return left;
}

static bool expandable(const chem_t* c, uint32_t x) {
    const md_atomic_number_t z = c->z[x];
    const int s = sigma(c, x);
    return (z == MD_Z_N && s == 3) || ((z == MD_Z_O || is_heavy_chalcogen(z)) && s == 2 && c->in_ring[x]);
}

#define PROTONATE_BIT 0x80000000u
#define MAX_FIX_CANDIDATES 8

// An N next to a carbonyl (amide, lactam, urea) has its lone pair taken: a poor place for a positive charge
static bool next_to_carbonyl(const chem_t* c, uint32_t x) {
    for (uint32_t k = c->off[x]; k < c->off[x + 1]; ++k) {
        const uint32_t y = c->nbr[k];
        if (c->z[y] != MD_Z_C) continue;
        for (uint32_t j = c->off[y]; j < c->off[y + 1]; ++j) {
            const uint32_t o = c->nbr[j];
            if (is_chalcogen(c->z[o]) && c->heavy[o] == 1 && pi_of_bond(c, c->nbr_bond[j]) > 0) return true;
        }
    }
    return false;
}

// Preference among fixes that resolve as much: a cation on N before O or S (pyrylium, thiophenium), an N whose lone
// pair is free before an amide N, and for a leftover in a ring a cation in the ring (an aromatic N-alkyl pyridinium
// or adeninium, not an exocyclic iminium).
static int fix_penalty(const chem_t* c, uint32_t cand, uint32_t leftover) {
    if (cand & PROTONATE_BIT) return 0;
    const uint32_t x = cand;
    int p = 0;
    if (c->z[x] != MD_Z_N) p += 4;
    if (next_to_carbonyl(c, x)) p += 2;
    if (c->in_ring[leftover]) {
        // Joined to the conjugated atoms through a ring bond
        bool ring = false;
        for (uint32_t k = c->off[x]; k < c->off[x + 1]; ++k) ring |= c->cap[c->nbr[k]] && c->ring_bond[c->nbr_bond[k]];
        if (!ring) p += 1;
    }
    return p;
}

static void apply_fix(chem_t* c, uint32_t cand, bool undo) {
    const uint32_t x = cand & ~PROTONATE_BIT;
    if (cand & PROTONATE_BIT) {
        c->cap[x] = undo ? 1 : 0;
        c->h_imp[x] = (uint8_t)(c->h_imp[x] + (undo ? -1 : 1));
    } else {
        c->cap[x] = (uint8_t)(c->cap[x] + (undo ? -1 : 1));
        c->charge[x] = undo ? 0 : 1;
    }
}

// A linear N with two sigma bonds which can take a second pi bond as a cation: the middle N of an azide or diazo
static bool linear_cation(const chem_t* c, uint32_t a) {
    return c->z[a] == MD_Z_N && c->cap[a] == 1 && !c->charge_fixed[a] && !c->charge[a] && sigma(c, a) == 2 && (c->hyb[a] == 1 || !c->xyz);
}

// What a component's leftovers can be resolved with by changing one atom: an N (or ring O, S) with three sigma bonds
// that becomes cationic and takes a pi bond (nitro, N-oxide, guanidinium, pyridinium, protonated imidazole), a
// linear N that takes a second one (azide, diazo), or,
// without hydrogens, an N that is protonated and gives one up (the N-H of pyrrole, imidazole, indole, amide). Every
// candidate is tried; the one leaving the least wanting is kept, an amide N last, then the nearest. A terminal O or S
// only takes the atom it is bonded to (nitro, N-oxide): a cation further away would turn a phenolate into a
// quinoid with two more charges.
static bool try_fix(chem_t* c, uint32_t leftover, uint32_t* buf, uint32_t* buf2, int32_t* vbase) {
    mark_begin(c);
    const size_t n = collect_component(c, leftover, buf);
    if (!n) return false;

    uint32_t cand[MAX_FIX_CANDIDATES];
    size_t nc = 0;
    const bool none = c->mode[leftover] == HMODE_NONE;
    const bool chalcogen = is_chalcogen(c->z[leftover]) && c->heavy[leftover] == 1;
    for (size_t h = 0; h < n && nc < MAX_FIX_CANDIDATES; ++h) {
        const uint32_t a = buf[h];
        if (chalcogen && a != leftover) break;
        if (none && c->z[a] == MD_Z_N && c->cap[a] == 1 && !c->charge_fixed[a] && !c->charge[a] && !c->metal_bound[a] && sigma(c, a) == 2 && c->hyb[a] != 1) {
            cand[nc++] = a | PROTONATE_BIT;
        }
        if (linear_cation(c, a) && nc < MAX_FIX_CANDIDATES) cand[nc++] = a;
        // Expandable neighbours of the atom, the shortest bond first
        uint32_t loc[8];
        float key[8];
        int nl = 0;
        for (uint32_t k = c->off[a]; k < c->off[a + 1] && nl < 8; ++k) {
            const uint32_t x = c->nbr[k];
            if (c->cap[x] || c->charge_fixed[x] || c->charge[x] || !expandable(c, x)) continue;
            bool dup = false;
            for (size_t j = 0; j < nc; ++j) dup |= (cand[j] & ~PROTONATE_BIT) == x;
            if (dup) continue;
            const float r = c->ratio[c->nbr_bond[k]];
            int j = nl++;
            while (j > 0 && key[j - 1] > r) { loc[j] = loc[j - 1]; key[j] = key[j - 1]; --j; }
            loc[j] = x;
            key[j] = r;
        }
        for (int j = 0; j < nl && nc < MAX_FIX_CANDIDATES; ++j) cand[nc++] = loc[j];
    }

    int best = -1, best_after = INT32_MAX;
    float best_penalty = FLT_MAX;
    for (size_t k = 0; k < nc; ++k) {
        const uint32_t x = cand[k] & ~PROTONATE_BIT;
        const int before = region(c, leftover, x, false, buf2, vbase);
        float penalty = (float)fix_penalty(c, cand[k], leftover);
        if (cand[k] & PROTONATE_BIT) {
            // The N whose pi bond is the longest (an amide or anilide N rather than that of a pyridine)
            for (uint32_t j = c->off[x]; j < c->off[x + 1]; ++j) if (c->pi_match[c->nbr_bond[j]]) penalty += 1.0f - c->ratio[c->nbr_bond[j]];
        }
        apply_fix(c, cand[k], false);
        const int after = region(c, leftover, x, true, buf2, vbase);
        if (after < before && c->left[x] == 0 && (after < best_after || (after == best_after && penalty < best_penalty))) {
            best = (int)k;
            best_after = after;
            best_penalty = penalty;
        }
        apply_fix(c, cand[k], true);
        region(c, leftover, x, true, buf2, vbase);
    }
    if (best < 0) return false;
    apply_fix(c, cand[best], false);
    region(c, leftover, cand[best] & ~PROTONATE_BIT, true, buf2, vbase);
    return true;
}

// ### RINGS ###

// An exocyclic double bond from a ring atom to x takes the ring atom's electron away when x is the more
// electronegative: O, N, S or Se from a carbon (C=O, C=N, C=S, C=Se), O from a nitrogen
static bool exocyclic_acceptor(md_atomic_number_t ring, md_atomic_number_t x) {
    if (ring == MD_Z_C || ring == MD_Z_B) return x == MD_Z_O || x == MD_Z_N || is_heavy_chalcogen(x);
    if (ring == MD_Z_N || ring == MD_Z_P || ring == 33) return x == MD_Z_O;
    return false;
}

// Pi electrons an atom gives to a ring (or fused ring system) whose atoms are marked in 'member', -1 if it cannot
// take part. This is the aromaticity model of RDKit, which most SMILES are written in, so that a lowercase atom of a
// SMILES pattern finds the atom here:
//   - a double bond within the ring gives one electron, as does one leaving the ring into a fused ring (the Kekule
//     structure of naphthalene or anthracene)
//   - a double bond leaving the ring to a more electronegative atom takes the electron away (the C=O of a pyridone,
//     uracil, guanine or flavin): none, but the ring may still be aromatic. Any other exocyclic double bond (C=C)
//     breaks the ring.
//   - a lone pair gives two (pyrrole N-H, furan O, thiophene S), an empty orbital none (B, a carbocation)
// The PDB chemical component dictionary differs in the second point: there a ring with an exocyclic C=O is not aromatic.
static int ring_electrons(const chem_t* c, uint32_t a, const uint8_t* member) {
    const md_atomic_number_t z = c->z[a];
    if (!(z == MD_Z_C || z == MD_Z_N || z == MD_Z_O || is_heavy_chalcogen(z) || z == MD_Z_B || z == MD_Z_P || z == 33)) return -1;
    int in_double = 0, exo_ring_double = 0, exo_electronegative = 0;
    for (uint32_t k = c->off[a]; k < c->off[a + 1]; ++k) {
        const uint32_t b = c->nbr_bond[k];
        const int pi = pi_of_bond(c, b);
        if (pi <= 0) continue;
        if (pi >= 2) return -1;
        const uint32_t x = c->nbr[k];
        if (member[x]) in_double += 1;
        else if (c->ring_bond[b]) exo_ring_double += 1;
        else if (exocyclic_acceptor(z, c->z[x])) exo_electronegative += 1;
        else return -1;
    }
    if (in_double) return (in_double == 1 && !exo_electronegative) ? 1 : -1;
    if (exo_ring_double) return exo_electronegative ? -1 : 1;
    if (exo_electronegative) return exo_electronegative == 1 ? 0 : -1;
    const int q = c->charge[a];
    const int s = sigma(c, a);
    if (z == MD_Z_C) return q < 0 ? 2 : (q > 0 ? 0 : -1);
    if (z == MD_Z_B) return s == 3 ? 0 : -1;
    if (z == MD_Z_N || z == MD_Z_P || z == 33) return ((s == 3 && q == 0) || (s == 2 && q == -1)) ? 2 : -1;
    if (z == MD_Z_O || is_heavy_chalcogen(z)) return (s == 2 && q == 0) ? 2 : -1;
    return -1;
}

static bool huckel(const chem_t* c, const int32_t* atoms, size_t n, uint8_t* member) {
    for (size_t k = 0; k < n; ++k) member[atoms[k]] = 1;
    int e = 0;
    bool ok = true;
    for (size_t k = 0; k < n && ok; ++k) {
        const int x = ring_electrons(c, (uint32_t)atoms[k], member);
        if (x < 0) ok = false; else e += x;
    }
    for (size_t k = 0; k < n; ++k) member[atoms[k]] = 0;
    return ok && e % 4 == 2;
}

static void mark_aromatic_ring(chem_t* c, const int32_t* ring, size_t n, uint8_t* atom_aromatic) {
    for (size_t k = 0; k < n; ++k) {
        const uint32_t a = (uint32_t)ring[k];
        const uint32_t b = (uint32_t)ring[(k + 1) % n];
        atom_aromatic[a] = 1;
        const int bi = find_bond(c, a, b);
        if (bi >= 0) c->aromatic[bi] = 1;
    }
}

static void perceive_aromaticity(chem_t* c, uint8_t* atom_aromatic) {
    const md_ring_data_t* rings = c->rings;
    const size_t num = rings ? md_ring_data_count(rings) : 0;
    if (!num) return;
    uint8_t* member = md_alloc(c->alloc, c->N);
    md_memset(member, 0, c->N);
    uint8_t* aromatic_ring = md_alloc(c->alloc, num);
    md_memset(aromatic_ring, 0, num);

    // The rings which can be aromatic, alone or fused: of 4 atoms or more, all of them taking part. Huckel rejects the
    // others anyway, but the search for fused pairs below would still visit every ring sharing an atom with them.
    uint8_t* candidate = md_alloc(c->alloc, num);
    for (size_t r = 0; r < num; ++r) {
        const int32_t* ring = md_ring_atoms(rings, r);
        const size_t n = md_ring_size(rings, r);
        bool ok = n >= 4;
        for (size_t k = 0; k < n && ok; ++k) ok = ring[k] >= 0 && (size_t)ring[k] < c->N && c->part[ring[k]];
        candidate[r] = ok;
    }

    for (size_t r = 0; r < num; ++r) {
        if (!candidate[r]) continue;
        const int32_t* ring = md_ring_atoms(rings, r);
        const size_t n = md_ring_size(rings, r);
        if (huckel(c, ring, n, member)) aromatic_ring[r] = 1;
    }
    // Fused pairs: rings that are not aromatic alone but are as a system with a neighbour sharing a bond. The
    // neighbours are found through the rings of each atom.
    uint32_t* ring_off = md_alloc(c->alloc, sizeof(uint32_t) * (c->N + 1));
    md_memset(ring_off, 0, sizeof(uint32_t) * (c->N + 1));
    for (size_t r = 0; r < num; ++r) {
        const int32_t* ring = md_ring_atoms(rings, r);
        const size_t n = md_ring_size(rings, r);
        for (size_t k = 0; k < n; ++k) if (ring[k] >= 0 && (size_t)ring[k] < c->N) ring_off[ring[k] + 1] += 1;
    }
    for (size_t i = 0; i < c->N; ++i) ring_off[i + 1] += ring_off[i];
    uint32_t* ring_idx = md_alloc(c->alloc, sizeof(uint32_t) * MD_MAX(ring_off[c->N], 1));
    uint32_t* fill = md_alloc(c->alloc, sizeof(uint32_t) * MD_MAX(c->N, 1));
    md_memcpy(fill, ring_off, sizeof(uint32_t) * c->N);
    for (size_t r = 0; r < num; ++r) {
        const int32_t* ring = md_ring_atoms(rings, r);
        const size_t n = md_ring_size(rings, r);
        for (size_t k = 0; k < n; ++k) if (ring[k] >= 0 && (size_t)ring[k] < c->N) ring_idx[fill[ring[k]]++] = (uint32_t)r;
    }

    int32_t buf[64];
    for (size_t r = 0; r < num; ++r) {
        if (aromatic_ring[r] || !candidate[r]) continue;
        const int32_t* ra = md_ring_atoms(rings, r);
        const size_t na = md_ring_size(rings, r);
        for (size_t i = 0; i < na && !aromatic_ring[r]; ++i) {
            if (ra[i] < 0 || (size_t)ra[i] >= c->N) continue;
            for (uint32_t t = ring_off[ra[i]]; t < ring_off[ra[i] + 1]; ++t) {
                const size_t s = ring_idx[t];
                // Each pair once from the ring of lower index; skip pairs met through an earlier shared atom
                if (s == r || !candidate[s]) continue;
                const int32_t* rb = md_ring_atoms(rings, s);
                const size_t nb = md_ring_size(rings, s);
                if (na + nb > MD_COUNTOF(buf)) continue;
                bool earlier = false;
                for (size_t j = 0; j < i && !earlier; ++j) for (size_t l = 0; l < nb; ++l) earlier |= ra[j] == rb[l];
                if (earlier) continue;
                size_t shared = 0;
                for (size_t j = 0; j < na; ++j) for (size_t l = 0; l < nb; ++l) shared += ra[j] == rb[l];
                if (shared < 2) continue;
                size_t n = 0;
                for (size_t j = 0; j < na; ++j) buf[n++] = ra[j];
                for (size_t l = 0; l < nb; ++l) {
                    bool dup = false;
                    for (size_t j = 0; j < na; ++j) dup |= rb[l] == ra[j];
                    if (!dup) buf[n++] = rb[l];
                }
                if (huckel(c, buf, n, member)) {
                    aromatic_ring[r] = 1;
                    aromatic_ring[s] = 1;
                    break;
                }
            }
        }
    }
    for (size_t r = 0; r < num; ++r) {
        if (aromatic_ring[r]) mark_aromatic_ring(c, md_ring_atoms(rings, r), md_ring_size(rings, r), atom_aromatic);
    }
}

// ### DELOCALIZED GROUPS ###

static void perceive_delocalized(chem_t* c, const uint8_t* atom_aromatic) {
    for (size_t i = 0; i < c->N; ++i) {
        if (!c->part[i] || c->z[i] == MD_Z_H) continue;
        const md_atomic_number_t z = c->z[i];
        // Anionic: two or more terminal O/S on one centre, one of them double bonded, one charged
        int terminal = 0, dbl = 0, neg = 0;
        for (uint32_t k = c->off[i]; k < c->off[i + 1]; ++k) {
            const uint32_t x = c->nbr[k];
            if (!is_chalcogen(c->z[x]) || c->heavy[x] != 1 || c->h_exp[x] + c->h_imp[x] != 0) continue;
            terminal += 1;
            if (pi_of_bond(c, c->nbr_bond[k]) == 1) dbl += 1;
            if (c->charge[x] < 0) neg += 1;
        }
        if (terminal >= 2 && dbl >= 1 && neg >= 1) {
            for (uint32_t k = c->off[i]; k < c->off[i + 1]; ++k) {
                const uint32_t x = c->nbr[k];
                if (is_chalcogen(c->z[x]) && c->heavy[x] == 1 && c->h_exp[x] + c->h_imp[x] == 0) c->delocalized[c->nbr_bond[k]] = 1;
            }
            continue;
        }
        // 1,3-dipoles: an sp N+ between two atoms, one of them negative (azide, diazo)
        if (z == MD_Z_N && c->charge[i] > 0 && c->heavy[i] == 2 && sigma(c, (uint32_t)i) == 2 && pi_sum(c, (uint32_t)i) == 2) {
            bool negative = false;
            for (uint32_t k = c->off[i]; k < c->off[i + 1]; ++k) negative |= c->charge[c->nbr[k]] < 0;
            if (negative) {
                for (uint32_t k = c->off[i]; k < c->off[i + 1]; ++k) c->delocalized[c->nbr_bond[k]] = 1;
                continue;
            }
        }
        // Cationic: a carbon with two or three flat N, one of them N+ double bonded (amidinium, guanidinium)
        if (z == MD_Z_C && !atom_aromatic[i]) {
            int n_flat = 0, n_plus = 0;
            for (uint32_t k = c->off[i]; k < c->off[i + 1]; ++k) {
                const uint32_t x = c->nbr[k];
                if (c->z[x] != MD_Z_N || atom_aromatic[x]) continue;
                const int pi = pi_of_bond(c, c->nbr_bond[k]);
                if (pi == 1 && c->charge[x] > 0) n_plus += 1;
                else if (pi == 0 && sigma(c, x) == 3 && pi_sum(c, x) == 0) n_flat += 1;
            }
            if (n_plus == 1 && n_flat >= 1) {
                for (uint32_t k = c->off[i]; k < c->off[i + 1]; ++k) {
                    const uint32_t x = c->nbr[k];
                    if (c->z[x] != MD_Z_N || atom_aromatic[x]) continue;
                    const int pi = pi_of_bond(c, c->nbr_bond[k]);
                    if ((pi == 1 && c->charge[x] > 0) || (pi == 0 && sigma(c, x) == 3 && pi_sum(c, x) == 0)) {
                        c->delocalized[c->nbr_bond[k]] = 1;
                    }
                }
            }
        }
    }
}

// ### PROTONATION AT PH 7 (no hydrogens) ###

static bool adjacent_to_pi(const chem_t* c, uint32_t i, const uint8_t* atom_aromatic) {
    for (uint32_t k = c->off[i]; k < c->off[i + 1]; ++k) {
        const uint32_t x = c->nbr[k];
        if (atom_aromatic[x] || pi_sum(c, x) > 0) return true;
    }
    return false;
}

static void protonate_ph7(chem_t* c, const uint8_t* atom_aromatic) {
    for (size_t i = 0; i < c->N; ++i) {
        if (c->mode[i] != HMODE_NONE || c->z[i] != MD_Z_N || c->charge_fixed[i] || c->charge[i] || c->metal_bound[i]) continue;
        const int s = sigma(c, (uint32_t)i);
        const int pi = pi_sum(c, (uint32_t)i);
        if (atom_aromatic[i]) continue;
        // Aliphatic amine
        if (pi == 0 && s == 3 && !adjacent_to_pi(c, (uint32_t)i, atom_aromatic)) {
            bool all_carbon = true;
            for (uint32_t k = c->off[i]; k < c->off[i + 1]; ++k) all_carbon &= c->z[c->nbr[k]] == MD_Z_C || c->z[c->nbr[k]] == MD_Z_H;
            if (all_carbon) {
                c->h_imp[i] += 1;
                c->charge[i] = 1;
            }
            continue;
        }
        // Imine N of an acyclic amidine or guanidine
        if (pi == 1 && s == 2 && !c->in_ring[i]) {
            for (uint32_t k = c->off[i]; k < c->off[i + 1]; ++k) {
                const uint32_t x = c->nbr[k];
                if (c->z[x] != MD_Z_C || c->in_ring[x] || pi_of_bond(c, c->nbr_bond[k]) != 1) continue;
                int amino = 0;
                for (uint32_t j = c->off[x]; j < c->off[x + 1]; ++j) {
                    const uint32_t y = c->nbr[j];
                    if (y != i && c->z[y] == MD_Z_N && pi_sum(c, y) == 0 && !atom_aromatic[y]) amino += 1;
                }
                if (amino >= 1) {
                    c->h_imp[i] += 1;
                    c->charge[i] = 1;
                }
                break;
            }
        }
    }
}

// ### PERCEPTION ###

// The perception of what c holds (its atoms, bonds, modes and rings set up), q_given [N] the formal charges a file gives
// (NAN where it gives none), or NULL. Returns the atoms in aromatic rings [N].
static uint8_t* perceive(chem_t* c, const float* q_given) {
    const size_t N = c->N;
    c->heavy        = md_alloc(c->alloc, N);
    c->h_exp        = md_alloc(c->alloc, N);
    c->h_imp        = md_alloc(c->alloc, N);
    c->charge       = md_alloc(c->alloc, N);
    c->charge_fixed = md_alloc(c->alloc, N);
    c->hyb          = md_alloc(c->alloc, N);
    c->cap          = md_alloc(c->alloc, N);
    c->left         = md_alloc(c->alloc, N);
    md_memset(c->h_imp, 0, N);
    md_memset(c->cap, 0, N);
    md_memset(c->left, 0, N);
    for (size_t i = 0; i < N; ++i) {
        uint8_t nh = 0, nx = 0;
        for (uint32_t k = c->off[i]; k < c->off[i + 1]; ++k) {
            if (c->z[c->nbr[k]] == MD_Z_H) nh += 1; else nx += 1;
        }
        if (c->ext_heavy) nx += c->ext_heavy[i];
        if (c->ext_h)     nh += c->ext_h[i];
        c->heavy[i] = nx;
        c->h_exp[i] = nh;
        c->charge[i] = 0;
        c->charge_fixed[i] = 0;
        if (c->frozen && c->frozen[i]) {
            c->charge[i] = c->frozen_charge[i];
            c->charge_fixed[i] = 1;
        } else if (q_given && !float_bits_nan(q_given[i])) {
            const long q = lroundf(q_given[i]);
            c->charge[i] = (int8_t)MD_CLAMP(q, -8, 8);
            c->charge_fixed[i] = q != 0;
        }
    }

    const size_t nb = c->num_bonds;
    c->pi_fixed    = md_alloc(c->alloc, MD_MAX(nb, 1));
    c->pi_match    = md_alloc(c->alloc, MD_MAX(nb, 1));
    c->given       = md_alloc(c->alloc, MD_MAX(nb, 1));
    md_memset(c->given, 0, MD_MAX(nb, 1));
    c->aromatic    = md_alloc(c->alloc, MD_MAX(nb, 1));
    c->delocalized = md_alloc(c->alloc, MD_MAX(nb, 1));
    md_memset(c->pi_fixed, 0, MD_MAX(nb, 1));
    md_memset(c->pi_match, 0, MD_MAX(nb, 1));
    md_memset(c->aromatic, 0, MD_MAX(nb, 1));
    md_memset(c->delocalized, 0, MD_MAX(nb, 1));

    // Orders the file gives are kept
    for (size_t b = 0; b < nb; ++b) {
        if (!c->bond_part[b]) continue;
        const md_bond_flags_t f = c->bflags[b];
        const int order = md_bond_order(f);
        if (order > 0 && !(f & MD_BOND_FLAG_ORDER_PERCEIVED)) {
            c->pi_fixed[b] = (uint8_t)(order - 1);
            c->given[b] = 1;
            if (f & MD_BOND_FLAG_AROMATIC)    c->aromatic[b] = 1;
            if (f & MD_BOND_FLAG_DELOCALIZED) c->delocalized[b] = 1;
        }
    }

    // Geometry, then implicit hydrogens (the geometry of an atom counts its implicit hydrogens as neighbours, so twice)
    for (size_t i = 0; i < N; ++i) {
        c->hyb[i] = 0;
        if (c->frozen && c->frozen[i]) { c->hyb[i] = c->frozen_hyb[i]; continue; }
        if (!c->part[i] || c->z[i] == MD_Z_H) continue;
        // An atom saturated by its sigma bonds, whose hydrogens are all explicit (implicit_hydrogens adds it none),
        // has no use for its geometry: a CH3, or the O of water, whose residue has hydrogens but none on carbon
        const md_atomic_number_t z = c->z[i];
        const bool h_explicit = c->mode[i] == HMODE_ALL || (c->mode[i] == HMODE_POLAR && z != MD_Z_C && z != MD_Z_B && z != MD_Z_Si);
        if (h_explicit && sigma(c, (uint32_t)i) >= base_valence(z) && !c->charge[i]) { c->hyb[i] = 3; continue; }
        c->hyb[i] = geometric_hybridization(c, (uint32_t)i);
    }
    implicit_hydrogens(c);
    charge_n_oxides(c);

    // Pi bonds wanted
    for (size_t i = 0; i < N; ++i) {
        if (!c->part[i] || c->z[i] == MD_Z_H || (c->frozen && c->frozen[i])) continue;
        const int v = target_valence(c, (uint32_t)i);
        int fixed = 0;
        for (uint32_t k = c->off[i]; k < c->off[i + 1]; ++k) fixed += c->pi_fixed[c->nbr_bond[k]];
        c->cap[i] = (uint8_t)MD_CLAMP(v - sigma(c, (uint32_t)i) - fixed, 0, 3);
    }

    // Triple bonds first: two atoms that each want two, joined by a short bond
    for (size_t b = 0; b < nb; ++b) {
        if (!c->bond_part[b] || c->given[b]) continue;
        const uint32_t x = (uint32_t)c->pairs[b].idx[0];
        const uint32_t y = (uint32_t)c->pairs[b].idx[1];
        if (c->cap[x] >= 2 && c->cap[y] >= 2 && (!c->xyz || c->ratio[b] < 0.86f || (c->hyb[x] == 1 && c->hyb[y] == 1))) {
            c->pi_fixed[b] += 2;
            c->cap[x] -= 2;
            c->cap[y] -= 2;
        }
    }

    uint32_t* buf  = md_alloc(c->alloc, sizeof(uint32_t) * N);
    uint32_t* buf2 = md_alloc(c->alloc, sizeof(uint32_t) * N);
    c->mark = md_alloc(c->alloc, sizeof(uint32_t) * N);
    md_memset(c->mark, 0, sizeof(uint32_t) * N);
    c->mark_gen = 0;
    int32_t*  vbase = md_alloc(c->alloc, sizeof(int32_t) * N);
    for (size_t i = 0; i < N; ++i) vbase[i] = -1;

    match_all(c, buf, vbase, RELOCATE_GEOMETRY);

    // Leftovers: fix by a cation or a protonation where that completes the matching, else by the atom itself
    for (int pass = 0; pass < 2; ++pass) {
        // What pass 0 leaves is moved off carbons, to the atoms that resolve it themselves
        if (pass == 1) match_all(c, buf, vbase, RELOCATE_SCORE);
        for (size_t i = 0; i < N; ++i) {
            if (!c->left[i]) continue;
            const md_atomic_number_t z = c->z[i];
            const bool none = c->mode[i] == HMODE_NONE;
            if (pass == 0) {
                // Charge separation or protonation elsewhere is only tried for what the atom cannot resolve
                // itself: a carbon, or (with hydrogens) an N; a terminal O or S is an anion or, without
                // hydrogens, protonated, unless an N+ (nitro) completes it.
                const bool terminal_chalcogen = is_chalcogen(z) && c->heavy[i] == 1;
                if (terminal_chalcogen && none && !in_anionic_group(c, (uint32_t)i)) continue;
                try_fix(c, (uint32_t)i, buf, buf2, vbase);
                continue;
            }
            // Pass 1: the atom resolves what is left itself
            while (c->left[i]) {
                // Without hydrogens a metal bound atom is the anion (the thiolate of a zinc finger cysteine, the
                // N of a porphyrin, an imidazolate bridging two metals)
                const bool protonate = none && !c->metal_bound[i];
                if (is_chalcogen(z) && c->heavy[i] <= 1) {
                    if (protonate && !((c->flags & MD_CHEM_FLAG_PROTONATE_PH7) && in_anionic_group(c, (uint32_t)i))) {
                        c->h_imp[i] += 1;
                    } else {
                        c->charge[i] -= 1;
                    }
                } else if (z == MD_Z_N) {
                    if (protonate) c->h_imp[i] += 1;
                    else c->charge[i] -= 1;
                } else if ((z == MD_Z_P || is_heavy_chalcogen(z) || z == 33) && c->left[i] >= 2) {
                    // An expanded valence with no partners for its pi bonds: the lower one (S(IV), not S(VI)2+)
                    c->left[i] -= 1;
                    c->cap[i] -= 1;
                } else if (z == MD_Z_P || is_heavy_chalcogen(z) || z == 33) {
                    c->charge[i] += 1;       // Phosphonium, sulfonium
                } else if (z == MD_Z_C || z == MD_Z_Si) {
                    if (none) c->h_imp[i] += 1;
                    else break;             // A carbocation or radical: left as it is
                } else {
                    break;
                }
                c->left[i] -= 1;
                c->cap[i] -= 1;
            }
        }
    }

    uint8_t* atom_aromatic = md_alloc(c->alloc, N);
    md_memset(atom_aromatic, 0, N);
    perceive_aromaticity(c, atom_aromatic);
    if (c->flags & MD_CHEM_FLAG_PROTONATE_PH7) protonate_ph7(c, atom_aromatic);
    perceive_delocalized(c, atom_aromatic);

    return atom_aromatic;
}

// The hybridization of an atom which takes part, from its bonds as perceived
static md_hybridization_t perceived_hybridization(const chem_t* c, uint32_t i, const uint8_t* atom_aromatic) {
    const md_atomic_number_t z = c->z[i];
    if (!c->part[i] || z == MD_Z_H || is_halogen_z(z)) return MD_HYBRIDIZATION_UNKNOWN;
    const int pi = pi_sum(c, i);
    const int s = sigma(c, i);
    if (atom_aromatic[i]) return MD_HYBRIDIZATION_SP2;
    if ((z == MD_Z_P || is_heavy_chalcogen(z) || z == 33) && s >= 3) return MD_HYBRIDIZATION_SP3;   // Tetrahedral, whatever the formal double bonds
    if (pi >= 2) return MD_HYBRIDIZATION_SP;
    if (pi == 1 || z == MD_Z_B) return MD_HYBRIDIZATION_SP2;
    if (z == MD_Z_N && adjacent_to_pi(c, i, atom_aromatic) && (s < 3 || !c->xyz || planar_angle_sum(c, i) >= 345.0f || c->off[i + 1] - c->off[i] < 3)) {
        return MD_HYBRIDIZATION_SP2;    // Amide, aniline, sulfonamide N: conjugated and flat
    }
    return MD_HYBRIDIZATION_SP3;
}

// A bond's flags with the order, aromaticity and delocalization perceived, unless the order is the file's
static md_bond_flags_t perceived_bond_flags(const chem_t* c, uint32_t b) {
    md_bond_flags_t f = c->bflags[b];
    if (md_bond_order(f) > 0 && !(f & MD_BOND_FLAG_ORDER_PERCEIVED)) return f;
    f = md_bond_flags_set_order(f, 1 + pi_of_bond(c, b));
    f &= ~(MD_BOND_FLAG_AROMATIC | MD_BOND_FLAG_DELOCALIZED);
    if (c->aromatic[b])    f |= MD_BOND_FLAG_AROMATIC;
    if (c->delocalized[b]) f |= MD_BOND_FLAG_DELOCALIZED;
    return f | MD_BOND_FLAG_ORDER_PERCEIVED;
}


bool md_chem_perceive(md_system_t* sys, const md_system_state_t* reference, uint32_t flags) {
    if (!sys || !sys->alloc) {
        MD_LOG_ERROR("Chemistry perception: missing system");
        return false;
    }
    const size_t N = sys->atom.count;
    if (N == 0) return true;
    if (N > INT32_MAX / 4) {
        MD_LOG_ERROR("Chemistry perception: too many atoms");
        return false;
    }
    // The copies of a molecule take its chemistry (COPIES OF A MOLECULE) when the structures of the molecules are of the
    // system as it is, which the chemistry leaves them: it changes no bond they are found from
    md_system_bonds_make_explicit(sys);     // Its orders are written into the bonds: explicit (md_bond_compact)
    const bool structures = md_system_molecule_structures_valid(sys);
    md_system_topology_changed(sys);
    if (structures) sys->molecule.topology_version = sys->topology_version;

    if (sys->bond.count && (structures || md_ring_data_count(&sys->ring) == 0) && !sys->bond.explicit_conn.offset) md_bond_build_connectivity(&sys->bond, N, md_system_derived_alloc(sys));
    if (sys->bond.count && md_ring_data_count(&sys->ring) == 0) {
        md_ring_data_t rings = {0};
        md_ring_infer(&rings, sys, md_system_derived_alloc(sys));
        md_ring_data_free(&sys->ring, md_system_derived_alloc(sys));
        sys->ring = rings;
    }

    if (!sys->atom.flags) {
        md_array_resize(sys->atom.flags, N, md_system_derived_alloc(sys));
        md_memset(sys->atom.flags, 0, md_array_bytes(sys->atom.flags));
    }

    md_temp_scope_t temp = md_temp_begin_avoid(sys->alloc);
    mdi_chem_write(sys, mdi_chem_compute(sys, &sys->ring, reference, flags, structures ? &sys->molecule : NULL, md_temp_allocator(temp)));
    md_temp_end(temp);
    return true;
}

// The perception of a system, computed (mdi_chem_compute) and not yet written into it (mdi_chem_write): what it writes
typedef struct mdi_chem_t {
    size_t           num_bonds;
    size_t           num_atoms;
    md_bond_flags_t* bond_flags;        // [num_bonds]
    md_atom_flags_t* atom_flags;        // [num_atoms]
    int8_t*          formal_charge;     // [num_atoms]
    uint8_t*         hydrogen_count;    // [num_atoms]
} mdi_chem_t;

// The perception of all of the atoms of the system, into out
static void perceive_system(mdi_chem_t* out, const md_system_t* sys, const md_ring_data_t* rings, const md_system_state_t* reference, uint32_t flags, const float* q_given, md_allocator_i* temp) {
    const size_t N = sys->atom.count;
    chem_t c = {
        .xyz   = (md_system_state_has_coords(reference) && reference->num_atoms == N) ? reference->xyz : NULL,
        .cell  = reference ? &reference->unitcell : NULL,
        .N     = N,
        .flags = flags,
        .alloc = temp,
    };
    setup_system(&c, sys, rings);
    build_graph(&c);
    assign_modes(&c, sys);
    mark_rings(&c);

    const uint8_t* atom_aromatic = perceive(&c, q_given);

    // Monatomic ions
    for (size_t ci = 0; ci < sys->residue.count && sys->residue.atom_offset; ++ci) {
        const md_urange_t r = md_system_residue_atom_range(sys, ci);
        if (r.end - r.beg != 1 || r.beg >= N) continue;
        const uint32_t a = r.beg;
        if (c.charge_fixed[a] || (sys->bond.explicit_conn.offset && md_bond_conn_count(&sys->bond, a))) continue;
        const int q = monatomic_ion_charge(c.z[a] ? c.z[a] : md_atom_atomic_number(&sys->atom, a));
        if (q) c.charge[a] = (int8_t)q;
    }

    // What is written: the orders of the bonds which take part, the charges, the hydrogens, the aromaticity and the
    // hybridization of the atoms
    for (size_t b = 0; b < c.num_bonds; ++b) {
        out->bond_flags[b] = c.bond_part[b] ? perceived_bond_flags(&c, (uint32_t)b) : sys->bond.explicit_flags[b];
    }
    for (size_t i = 0; i < N; ++i) {
        out->formal_charge[i] = c.charge[i];
        out->hydrogen_count[i] = (c.part[i] && c.z[i] != MD_Z_H) ? (uint8_t)(c.h_exp[i] + c.h_imp[i]) : 0;
        md_atom_flags_t f = sys->atom.flags[i] & ~MD_ATOM_FLAG_AROMATIC;
        if (atom_aromatic[i] && c.part[i] && c.z[i] != MD_Z_H && !is_halogen_z(c.z[i])) f |= MD_ATOM_FLAG_AROMATIC;
        out->atom_flags[i] = md_atom_flags_set_hybridization(f, perceived_hybridization(&c, (uint32_t)i, atom_aromatic));
    }
}

// ### COPIES OF A MOLECULE ###
//
// md_system_infer gives the chemistry the molecules it infers, with their structures (md_molecule_data_t): which are
// copies of one another. A copy whose chemistry follows from its structure takes that of its reference rather than
// being perceived: one whose hydrogens are all explicit (the geometry then only chooses between equivalent forms:
// which O of a carboxylate has the double bond, which N of a guanidinium the charge, the Kekule structure of a ring;
// every copy has its reference's), whose residues are within it (the hydrogens of a residue set its mode) and whose
// formal charges given by the file are those of the reference. The others are perceived, with the references.

static inline bool atom_takes_part(const md_system_t* sys, size_t a) {
    return base_valence(md_atom_atomic_number(&sys->atom, a)) > 0 && md_atom_particle_kind(&sys->atom, a) == MD_PARTICLE_ATOM;
}

// The hydrogen mode of a residue, as assign_modes gives it
static uint8_t residue_hydrogen_mode(const md_system_t* sys, size_t ci) {
    const md_urange_t r = md_system_residue_atom_range(sys, ci);
    uint8_t h = 0;
    for (uint32_t a = r.beg; a < r.end && h != 3; ++a) {
        if (md_atom_atomic_number(&sys->atom, a) != MD_Z_H) continue;
        h |= 1;
        if (!atom_takes_part(sys, a)) continue;
        md_bond_iter_t it = md_bond_iter(&sys->bond, a);
        for (; md_bond_iter_has_next(&it); md_bond_iter_next(&it)) {
            const uint32_t o = (uint32_t)md_bond_iter_atom_index(&it);
            if (o == a || md_bond_kind((md_bond_flags_t)md_bond_iter_bond_flags(&it)) != MD_BOND_KIND_COVALENT) continue;
            if (md_atom_atomic_number(&sys->atom, o) == MD_Z_C && atom_takes_part(sys, o)) h |= 2;
        }
    }
    return (h & 2) ? HMODE_ALL : (h & 1) ? HMODE_POLAR : HMODE_NONE;
}

typedef struct copy_plan_t {
    const md_molecule_data_t* mol;
    md_molecule_data_t view;    // Compact molecules (md_molecule_data_t) with their arrays made: what mol points to then
    uint8_t*  copy;             // [molecule] Takes the chemistry of its reference
    uint8_t*  res_mode;         // [residue] Its hydrogen mode, 0xFF until needed
    uint32_t* atoms;            // The atoms perceived, ascending
    size_t    num_atoms;
} copy_plan_t;

static inline uint8_t plan_res_mode(copy_plan_t* p, const md_system_t* sys, size_t ci) {
    if (p->res_mode[ci] == 0xFF) p->res_mode[ci] = residue_hydrogen_mode(sys, ci);
    return p->res_mode[ci];
}

// Which molecules are copies taking their reference's chemistry: false when none is, or the system is not one this
// is for (its atoms all in residues, in order)
static bool plan_copies(copy_plan_t* p, const md_system_t* sys, const md_molecule_data_t* mol, const float* q_given, md_allocator_i* temp) {
    const size_t N = sys->atom.count;
    if (!mol || !mol->structure_idx || mol->structure_count >= mol->count || !mol->offset || mol->offset[mol->count] != N) return false;
    if (!md_molecule_data_compact(mol) && md_array_size(mol->atom_slot) != N) return false;
    if (!sys->bond.explicit_conn.offset || !sys->residue.count || !sys->residue.atom_offset) return false;
    if (md_molecule_data_compact(mol)) {
        p->view = *mol;
        const int32_t *atom_idx = NULL, *atom_slot = NULL;
        md_molecule_data_expand(mol, N, &atom_idx, NULL, &atom_slot, temp);
        p->view.atom_idx  = (int32_t*)atom_idx;
        p->view.atom_slot = (int32_t*)atom_slot;
        mol = &p->view;
    }
    const uint32_t* ro = sys->residue.atom_offset;
    if (ro[0] != 0 || ro[sys->residue.count] != N) return false;
    for (size_t ci = 0; ci < sys->residue.count; ++ci) if (ro[ci] > ro[ci + 1]) return false;

    int32_t* mol_of = md_alloc(temp, sizeof(int32_t) * MD_MAX(N, 1));
    for (size_t m = 0; m < mol->count; ++m) {
        for (uint32_t k = mol->offset[m]; k < mol->offset[m + 1]; ++k) mol_of[mol->atom_idx[k]] = (int32_t)m;
    }
    // A molecule which shares a residue with another
    uint8_t* open = md_alloc(temp, MD_MAX(mol->count, 1));
    md_memset(open, 0, mol->count);
    for (size_t ci = 0; ci < sys->residue.count; ++ci) {
        if (ro[ci] == ro[ci + 1]) continue;
        const int32_t m0 = mol_of[ro[ci]];
        for (uint32_t a = ro[ci] + 1; a < ro[ci + 1]; ++a) {
            if (mol_of[a] != m0) open[m0] = open[mol_of[a]] = 1;
        }
    }
    p->mol = mol;
    p->res_mode = md_alloc(temp, sys->residue.count);
    md_memset(p->res_mode, 0xFF, sys->residue.count);

    // The structures whose copies take their reference's chemistry: every hydrogen of the reference explicit
    uint8_t* share = md_alloc(temp, MD_MAX(mol->structure_count, 1));
    for (size_t s = 0; s < mol->structure_count; ++s) {
        const int32_t r = mol->structure_ref[s];
        share[s] = !open[r];
        for (uint32_t k = mol->offset[r]; k < mol->offset[r + 1] && share[s]; ++k) {
            const int32_t a = mol->atom_idx[k];
            if (!atom_takes_part(sys, (size_t)a)) continue;
            const md_atomic_number_t z = md_atom_atomic_number(&sys->atom, (size_t)a);
            const uint8_t mode = plan_res_mode(p, sys, (size_t)md_system_residue_find_by_atom_idx(sys, (size_t)a));
            share[s] = mode == HMODE_ALL || (mode == HMODE_POLAR && z != MD_Z_C && z != MD_Z_B && z != MD_Z_Si);
        }
    }

    p->copy = md_alloc(temp, MD_MAX(mol->count, 1));
    size_t num_copies = 0;
    for (size_t m = 0; m < mol->count; ++m) {
        const int32_t s = mol->structure_idx[m];
        const int32_t r = mol->structure_ref[s];
        bool copy = share[s] && !open[m] && (int32_t)m != r;
        for (uint32_t k = 0; copy && q_given && k < mol->offset[m + 1] - mol->offset[m]; ++k) {
            uint32_t qa, qb;
            md_memcpy(&qa, &q_given[mol->atom_idx[mol->offset[m] + k]], sizeof(qa));
            md_memcpy(&qb, &q_given[mol->atom_idx[mol->offset[r] + k]], sizeof(qb));
            copy = qa == qb;
        }
        p->copy[m] = copy;
        num_copies += copy;
    }
    if (!num_copies) return false;

    p->atoms = md_alloc(temp, sizeof(uint32_t) * MD_MAX(N - num_copies, 1));
    p->num_atoms = 0;
    for (size_t a = 0; a < N; ++a) {
        if (!p->copy[mol_of[a]]) p->atoms[p->num_atoms++] = (uint32_t)a;
    }
    return true;
}

static int compare_u32_asc(const void* x, const void* y) {
    const uint32_t a = *(const uint32_t*)x, b = *(const uint32_t*)y;
    return a < b ? -1 : a > b;
}

// The perception of the atoms of the plan (whole molecules), into out: as perceive_system perceives them, their bonds in
// the order of the system's and their neighbours in that order. perceived[bond] marks the bonds perceived.
static void perceive_planned(mdi_chem_t* out, uint8_t* perceived, const md_system_t* sys, const md_ring_data_t* rings, const md_system_state_t* reference, uint32_t flags, const float* q_given, copy_plan_t* p, md_allocator_i* temp) {
    const size_t N = sys->atom.count;
    const size_t NL = p->num_atoms;
    const uint32_t* atoms = p->atoms;
    int32_t* local = md_alloc(temp, sizeof(int32_t) * MD_MAX(N, 1));
    for (size_t a = 0; a < N; ++a) local[a] = -1;
    for (size_t l = 0; l < NL; ++l) local[atoms[l]] = (int32_t)l;

    md_float3_t* xyz = NULL;
    if (md_system_state_has_coords(reference) && reference->num_atoms == N) {
        xyz = md_alloc(temp, sizeof(md_float3_t) * MD_MAX(NL, 1));
        for (size_t l = 0; l < NL; ++l) xyz[l] = reference->xyz[atoms[l]];
    }
    chem_t c = {
        .xyz   = xyz,
        .cell  = reference ? &reference->unitcell : NULL,
        .N     = NL,
        .flags = flags,
        .alloc = temp,
    };
    c.z           = md_alloc(temp, MD_MAX(NL, 1));
    c.part        = md_alloc(temp, MD_MAX(NL, 1));
    c.mode        = md_alloc(temp, MD_MAX(NL, 1));
    c.metal_bound = md_alloc(temp, MD_MAX(NL, 1));
    uint8_t* ext_heavy = md_alloc(temp, MD_MAX(NL, 1));
    uint8_t* ext_h     = md_alloc(temp, MD_MAX(NL, 1));
    bool ext = false;
    float* q_local = q_given ? md_alloc(temp, sizeof(float) * MD_MAX(NL, 1)) : NULL;

    // The bonds between the atoms, by their index in the system. The residues cover the atoms in order (plan_copies),
    // so the residue of each atom follows from that of the one before.
    const uint32_t* ro = sys->residue.atom_offset;
    uint32_t* res_of = md_alloc(temp, sizeof(uint32_t) * MD_MAX(NL, 1));
    md_array(uint32_t) bond_id = 0;
    size_t ci = 0;
    for (size_t l = 0; l < NL; ++l) {
        const uint32_t a = atoms[l];
        while (ro[ci + 1] <= a) ++ci;
        res_of[l] = (uint32_t)ci;
        c.z[l] = (uint8_t)md_atom_atomic_number(&sys->atom, a);
        c.part[l] = atom_takes_part(sys, a);
        c.mode[l] = plan_res_mode(p, sys, ci);
        c.metal_bound[l] = 0;
        ext_heavy[l] = ext_h[l] = 0;
        if (q_local) q_local[l] = q_given[a];
        md_bond_iter_t it = md_bond_iter(&sys->bond, a);
        for (; md_bond_iter_has_next(&it); md_bond_iter_next(&it)) {
            const uint32_t o = (uint32_t)md_bond_iter_atom_index(&it);
            const int32_t lo = local[o];
            if (lo > (int32_t)l) md_array_push(bond_id, (uint32_t)md_bond_iter_bond_index(&it), temp);
            if (!c.part[l] || o == a) continue;
            const bool o_part = atom_takes_part(sys, o);
            if (!o_part && md_atom_atomic_number(&sys->atom, o) > 2) c.metal_bound[l] = 1;
            if (lo < 0 && o_part && md_bond_kind((md_bond_flags_t)md_bond_iter_bond_flags(&it)) == MD_BOND_KIND_COVALENT) {
                if (md_atom_atomic_number(&sys->atom, o) == MD_Z_H) ext_h[l] += 1; else ext_heavy[l] += 1;
                ext = true;
            }
        }
    }
    const size_t nb = md_array_size(bond_id);
    if (nb) qsort(bond_id, nb, sizeof(uint32_t), compare_u32_asc);
    md_atom_pair_t*  pairs  = md_alloc(temp, sizeof(md_atom_pair_t) * MD_MAX(nb, 1));
    md_bond_flags_t* bflags = md_alloc(temp, sizeof(md_bond_flags_t) * MD_MAX(nb, 1));
    for (size_t k = 0; k < nb; ++k) {
        const md_atom_pair_t g = sys->bond.explicit_pairs[bond_id[k]];
        pairs[k] = (md_atom_pair_t){{ local[g.idx[0]], local[g.idx[1]] }};
        bflags[k] = sys->bond.explicit_flags[bond_id[k]];
    }
    c.num_bonds = nb;
    c.pairs  = pairs;
    c.bflags = bflags;
    if (ext) {
        c.ext_heavy = ext_heavy;
        c.ext_h     = ext_h;
    }
    build_graph(&c);

    // The rings of the atoms
    md_ring_data_t local_rings = {0};
    {
        int32_t lr[MD_RING_MAX_SIZE];
        const size_t num = rings ? md_ring_data_count(rings) : 0;
        for (size_t r = 0; r < num; ++r) {
            const int32_t* ring = md_ring_atoms(rings, r);
            const size_t n = md_ring_size(rings, r);
            bool all = n <= MD_RING_MAX_SIZE;
            for (size_t k = 0; k < n && all; ++k) {
                all = ring[k] >= 0 && (size_t)ring[k] < N && local[ring[k]] >= 0;
                if (all) lr[k] = local[ring[k]];
            }
            if (all) md_ring_data_push(&local_rings, lr, n, MD_RING_FLAG_NONE, temp);
        }
    }
    c.rings = &local_rings;
    mark_rings(&c);

    const uint8_t* atom_aromatic = perceive(&c, q_local);

    // Monatomic ions: an atom of a residue of its own, without bonds
    for (size_t l = 0; l < NL; ++l) {
        const uint32_t a = atoms[l];
        if (c.charge_fixed[l] || md_bond_conn_count(&sys->bond, a) || ro[res_of[l] + 1] - ro[res_of[l]] != 1) continue;
        const int q = monatomic_ion_charge(c.z[l]);
        if (q) c.charge[l] = (int8_t)q;
    }

    md_memcpy(out->bond_flags, sys->bond.explicit_flags, sizeof(md_bond_flags_t) * out->num_bonds);
    for (size_t k = 0; k < nb; ++k) {
        if (!c.bond_part[k]) continue;
        out->bond_flags[bond_id[k]] = perceived_bond_flags(&c, (uint32_t)k);
        perceived[bond_id[k]] = 1;
    }
    for (size_t l = 0; l < NL; ++l) {
        const uint32_t a = atoms[l];
        out->formal_charge[a] = c.charge[l];
        out->hydrogen_count[a] = (c.part[l] && c.z[l] != MD_Z_H) ? (uint8_t)(c.h_exp[l] + c.h_imp[l]) : 0;
        md_atom_flags_t f = sys->atom.flags[a] & ~MD_ATOM_FLAG_AROMATIC;
        if (atom_aromatic[l] && c.part[l] && c.z[l] != MD_Z_H && !is_halogen_z(c.z[l])) f |= MD_ATOM_FLAG_AROMATIC;
        out->atom_flags[a] = md_atom_flags_set_hybridization(f, perceived_hybridization(&c, (uint32_t)l, atom_aromatic));
    }
}

// The copies take the chemistry of their references, slot by slot and bond by bond
static void copy_planned(mdi_chem_t* out, const uint8_t* perceived, const md_system_t* sys, const copy_plan_t* p) {
    const md_molecule_data_t* mol = p->mol;
    const md_atom_flags_t atom_mask = MD_ATOM_FLAG_AROMATIC | MD_ATOM_FLAG_HYBRIDIZATION_MASK;
    const md_bond_flags_t bond_mask = MD_BOND_FLAG_ORDER_MASK | MD_BOND_FLAG_RESONANCE_MASK | MD_BOND_FLAG_ORDER_PERCEIVED;
    const uint32_t* off = sys->bond.explicit_conn.offset;
    for (size_t m = 0; m < mol->count; ++m) {
        if (!p->copy[m]) continue;
        const int32_t r = mol->structure_ref[mol->structure_idx[m]];
        const uint32_t mb = mol->offset[m], me = mol->offset[m + 1], rb = mol->offset[r];
        for (uint32_t k = 0; k < me - mb; ++k) {
            const int32_t a = mol->atom_idx[mb + k], b = mol->atom_idx[rb + k];
            out->formal_charge[a]  = out->formal_charge[b];
            out->hydrogen_count[a] = out->hydrogen_count[b];
            out->atom_flags[a] = (sys->atom.flags[a] & ~atom_mask) | (out->atom_flags[b] & atom_mask);
            const uint32_t ao = off[a], bo = off[b], n = off[a + 1] - ao;
            for (uint32_t j = 0; j < n; ++j) {
                const uint32_t bb = (uint32_t)sys->bond.explicit_conn.bond_idx[bo + j];
                if (!perceived[bb]) continue;
                const uint32_t ba = (uint32_t)sys->bond.explicit_conn.bond_idx[ao + j];
                out->bond_flags[ba] = (sys->bond.explicit_flags[ba] & ~bond_mask) | (out->bond_flags[bb] & bond_mask);
            }
        }
    }
}

mdi_chem_t* mdi_chem_compute(const md_system_t* sys, const md_ring_data_t* rings, const md_system_state_t* reference, uint32_t flags, const md_molecule_data_t* molecules, md_allocator_i* alloc) {
    const size_t N = sys->atom.count;
    const size_t num_bonds = sys->bond.count;
    // The perception in a temporary scope of the thread; what it writes into alloc
    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    md_allocator_i* temp_alloc = md_temp_allocator(temp);

    // The formal charges a file gives: the atom/formal_charge column its loader publishes, NAN where it gives none.
    // The charges in md_atom_data_t are this function's output and are not read back, so running it again starts
    // from the same place.
    const md_attribute_t* q_attr = md_attributes_find(&sys->attributes, MD_STR_LIT("atom/formal_charge"));
    const float* q_given = (const float*)md_attribute_view(q_attr, MD_ATTRIBUTE_TYPE_F32, 1, 1);
    if (q_given && md_attribute_slice_count(q_attr, md_attribute_slice_all()) != N) q_given = NULL;

    mdi_chem_t* out = md_alloc(alloc, sizeof(mdi_chem_t));
    *out = (mdi_chem_t){ .num_bonds = num_bonds, .num_atoms = N };
    out->bond_flags     = md_alloc(alloc, sizeof(md_bond_flags_t) * MD_MAX(num_bonds, 1));
    out->atom_flags     = md_alloc(alloc, sizeof(md_atom_flags_t) * MD_MAX(N, 1));
    out->formal_charge  = md_alloc(alloc, MD_MAX(N, 1));
    out->hydrogen_count = md_alloc(alloc, MD_MAX(N, 1));

    copy_plan_t plan = {0};
    if (plan_copies(&plan, sys, molecules, q_given, temp_alloc)) {
        uint8_t* perceived = md_alloc(temp_alloc, MD_MAX(num_bonds, 1));
        md_memset(perceived, 0, MD_MAX(num_bonds, 1));
        perceive_planned(out, perceived, sys, rings, reference, flags, q_given, &plan, temp_alloc);
        copy_planned(out, perceived, sys, &plan);
    } else {
        perceive_system(out, sys, rings, reference, flags, q_given, temp_alloc);
    }
    md_temp_end(temp);
    return out;
}

void mdi_chem_write(md_system_t* sys, const mdi_chem_t* chem) {
    const size_t N = chem->num_atoms;
    if (chem->num_bonds) md_memcpy(sys->bond.explicit_flags, chem->bond_flags, sizeof(md_bond_flags_t) * chem->num_bonds);
    md_array_resize(sys->atom.formal_charge, N, md_system_derived_alloc(sys));
    md_array_resize(sys->atom.hydrogen_count, N, md_system_derived_alloc(sys));
    md_memcpy(sys->atom.formal_charge, chem->formal_charge, N);
    md_memcpy(sys->atom.hydrogen_count, chem->hydrogen_count, N);
    md_memcpy(sys->atom.flags, chem->atom_flags, sizeof(md_atom_flags_t) * N);

    // The ring flags follow the aromaticity and orders just written
    md_system_infer_ring_flags(sys);
}

// ### A FRAME WITH OTHER BONDS ###

// Bonds from the region within which its rings are searched: a ring of up to 7 atoms is found from each of its atoms
// within 4 bonds, and the smaller rings which may make it a sum of rings (remove_envelope_rings) lie 3 bonds further
#define DELTA_RING_REACH 11

enum {
    DELTA_REGION  = 1,
    DELTA_SEED    = 2,      // An atom of a bond formed or broken
    DELTA_EDGE    = 4,
    DELTA_BALL    = 8,
    DELTA_RING    = 16,     // In a ring of the system
    DELTA_MODE    = 32,     // mode[] holds its hydrogen mode
};

typedef struct delta_nbr_t {
    uint32_t atom;
    uint32_t bond;          // Of the system, or sys->bond.count + the index of a bond formed
    md_bond_flags_t flags;
} delta_nbr_t;

typedef struct delta_graph_t {
    const md_system_t* sys;
    const md_bond_delta_t* delta;
    size_t    num_ends;
    uint64_t* ends;         // [2 * num_formed] The atoms of the bonds formed << 32 | the bond formed, ascending
} delta_graph_t;

// The bonds of the graph of atom a in the state: those of the system not broken, and those formed
static void delta_neighbors(md_array(delta_nbr_t)* out, const delta_graph_t* g, uint32_t a, md_allocator_i* alloc) {
    md_array_shrink(*out, 0);
    md_bond_iter_t it = md_bond_iter(&g->sys->bond, a);
    for (; md_bond_iter_has_next(&it); md_bond_iter_next(&it)) {
        const uint32_t b = (uint32_t)md_bond_iter_bond_index(&it);
        if (md_bitset_test(g->delta->broken, b)) continue;
        const delta_nbr_t n = { (uint32_t)md_bond_iter_atom_index(&it), b, (md_bond_flags_t)md_bond_iter_bond_flags(&it) };
        md_array_push(*out, n, alloc);
    }
    const uint64_t key = (uint64_t)a << 32;
    size_t lo = 0, hi = g->num_ends;
    while (lo < hi) {
        const size_t mid = (lo + hi) / 2;
        if (g->ends[mid] < key) lo = mid + 1; else hi = mid;
    }
    for (size_t k = lo; k < g->num_ends && (g->ends[k] >> 32) == a; ++k) {
        const uint32_t j = (uint32_t)(g->ends[k] & 0xFFFFFFFFu);
        const md_atom_pair_t p = g->delta->formed_pair[j];
        const uint32_t o = (uint32_t)(p.idx[0] == (md_atom_idx_t)a ? p.idx[1] : p.idx[0]);
        const delta_nbr_t n = { o, (uint32_t)g->sys->bond.count + j, g->delta->formed_flags[j] };
        md_array_push(*out, n, alloc);
    }
}

static inline bool delta_takes_part(const md_system_t* sys, uint32_t a) {
    return base_valence(md_atom_atomic_number(&sys->atom, a)) > 0 && md_atom_particle_kind(&sys->atom, a) == MD_PARTICLE_ATOM;
}

// Rings are made of atoms, and none of water or of an ion (md_ring_infer)
static inline bool delta_ring_skip(const md_system_t* sys, uint32_t a) {
    if (md_atom_particle_kind(&sys->atom, a) != MD_PARTICLE_ATOM) return true;
    const md_residue_idx_t ci = md_system_residue_find_by_atom_idx(sys, a);
    if (ci < 0) return false;
    const md_residue_kind_t kind = md_system_residue_kind(sys, (size_t)ci);
    return kind == MD_RESIDUE_KIND_WATER || kind == MD_RESIDUE_KIND_ION;
}

// Whether an atom whose bonds did not change can take part in a conjugated network of the state, from what it is in the
// system: a pi bond, a charge, a valence it does not fill (a radical, a carbocation, a lone pair anion), or an atom a
// leftover can be resolved on (an N with three sigma bonds, an O or S of a ring), as the matching may charge it
static bool delta_conjugable(const md_system_t* sys, const uint8_t* state, uint32_t a) {
    const md_atomic_number_t z = md_atom_atomic_number(&sys->atom, a);
    if (z == MD_Z_H) return false;
    if (md_atom_formal_charge(&sys->atom, a) != 0) return true;
    int heavy = 0, h_exp = 0;
    md_bond_iter_t it = md_bond_iter(&sys->bond, a);
    for (; md_bond_iter_has_next(&it); md_bond_iter_next(&it)) {
        const md_bond_flags_t f = (md_bond_flags_t)md_bond_iter_bond_flags(&it);
        const uint32_t o = (uint32_t)md_bond_iter_atom_index(&it);
        if (md_bond_kind(f) != MD_BOND_KIND_COVALENT || !delta_takes_part(sys, o)) continue;
        if (md_bond_order(f) >= 2 || (f & (MD_BOND_FLAG_AROMATIC | MD_BOND_FLAG_DELOCALIZED))) return true;
        if (md_atom_atomic_number(&sys->atom, o) == MD_Z_H) h_exp += 1; else heavy += 1;
    }
    const int s = heavy + MD_MAX(h_exp, md_atom_hydrogen_count(&sys->atom, a));
    if (is_halogen_z(z)) return s >= 2;
    if (s < base_valence(z)) return true;
    if (z == MD_Z_N && s == 3) return true;
    if ((z == MD_Z_O || is_heavy_chalcogen(z)) && s == 2 && (state[a] & DELTA_RING)) return true;
    return false;
}

// The hydrogen mode of an atom in the system (assign_modes): of its residue, or of its molecule outside of residues
static uint8_t delta_mode(const md_system_t* sys, uint8_t* state, uint8_t* mode, uint32_t a, md_allocator_i* temp) {
    if (state[a] & DELTA_MODE) return mode[a];
    md_array(uint32_t) group = 0;
    if (sys->residue.count && sys->residue.atom_offset) {
        // Its residue; an atom outside of every residue is a group of its own
        const md_residue_idx_t ci = md_system_residue_find_by_atom_idx(sys, a);
        if (ci >= 0) {
            const md_urange_t r = md_system_residue_atom_range(sys, (size_t)ci);
            for (uint32_t i = r.beg; i < r.end; ++i) md_array_push(group, i, temp);
        } else {
            md_array_push(group, a, temp);
        }
    } else {
        // Its molecule in the covalent bonds between atoms that take part
        state[a] |= DELTA_MODE;
        md_array_push(group, a, temp);
        for (size_t h = 0; h < md_array_size(group); ++h) {
            md_bond_iter_t it = md_bond_iter(&sys->bond, group[h]);
            for (; md_bond_iter_has_next(&it); md_bond_iter_next(&it)) {
                const uint32_t o = (uint32_t)md_bond_iter_atom_index(&it);
                if (md_bond_kind((md_bond_flags_t)md_bond_iter_bond_flags(&it)) != MD_BOND_KIND_COVALENT) continue;
                if (!delta_takes_part(sys, group[h]) || !delta_takes_part(sys, o) || (state[o] & DELTA_MODE)) continue;
                state[o] |= DELTA_MODE;
                md_array_push(group, o, temp);
            }
        }
    }
    uint8_t has = 0;
    for (size_t k = 0; k < md_array_size(group); ++k) {
        const uint32_t i = group[k];
        if (md_atom_atomic_number(&sys->atom, i) != MD_Z_H || !delta_takes_part(sys, i)) continue;
        has |= 1;
        md_bond_iter_t it = md_bond_iter(&sys->bond, i);
        for (; md_bond_iter_has_next(&it); md_bond_iter_next(&it)) {
            const uint32_t o = (uint32_t)md_bond_iter_atom_index(&it);
            if (md_bond_kind((md_bond_flags_t)md_bond_iter_bond_flags(&it)) == MD_BOND_KIND_COVALENT && md_atom_atomic_number(&sys->atom, o) == MD_Z_C) has |= 2;
        }
    }
    const uint8_t m = (has & 2) ? HMODE_ALL : (has & 1) ? HMODE_POLAR : HMODE_NONE;
    for (size_t k = 0; k < md_array_size(group); ++k) {
        state[group[k]] |= DELTA_MODE;
        mode[group[k]] = m;
    }
    return m;
}

static inline int compare_u32(const void* a, const void* b) {
    const uint32_t x = *(const uint32_t*)a, y = *(const uint32_t*)b;
    return (x > y) - (x < y);
}

static inline int compare_u64(const void* a, const void* b) {
    const uint64_t x = *(const uint64_t*)a, y = *(const uint64_t*)b;
    return (x > y) - (x < y);
}

// Index of x in the ascending array, -1 if it is not there
static inline int64_t find_u32(const uint32_t* arr, size_t n, uint32_t x) {
    size_t lo = 0, hi = n;
    while (lo < hi) {
        const size_t mid = (lo + hi) / 2;
        if (arr[mid] < x) lo = mid + 1; else hi = mid;
    }
    return (lo < n && arr[lo] == x) ? (int64_t)lo : -1;
}

// Position of the key of the bond between x and y in the ascending keys (lower atom << 32 | higher atom), n if absent
static inline size_t find_pair_key(const uint64_t* keys, size_t n, uint32_t x, uint32_t y) {
    const uint64_t key = (uint64_t)MD_MIN(x, y) << 32 | MD_MAX(x, y);
    size_t lo = 0, hi = n;
    while (lo < hi) {
        const size_t mid = (lo + hi) / 2;
        if (keys[mid] < key) lo = mid + 1; else hi = mid;
    }
    return (lo < n && keys[lo] == key) ? lo : n;
}

// The rings of the state within DELTA_RING_REACH bonds of the atoms of the region, in the indices of the system,
// pushed to out (cleared first): those md_ring_infer would find there in the bonds of the state
static void delta_rings(md_ring_data_t* out, const delta_graph_t* g, const uint32_t* region, size_t num_region, uint8_t* state, md_allocator_i* temp) {
    const md_system_t* sys = g->sys;
    md_ring_data_clear(out);
    md_array(uint32_t) ball = 0;
    md_array(delta_nbr_t) nbr = 0;
    for (size_t k = 0; k < num_region; ++k) {
        if (delta_ring_skip(sys, region[k]) || (state[region[k]] & DELTA_BALL)) continue;
        state[region[k]] |= DELTA_BALL;
        md_array_push(ball, region[k], temp);
    }
    size_t level_beg = 0;
    for (int d = 0; d < DELTA_RING_REACH; ++d) {
        const size_t level_end = md_array_size(ball);
        for (size_t k = level_beg; k < level_end; ++k) {
            delta_neighbors(&nbr, g, ball[k], temp);
            for (size_t j = 0; j < md_array_size(nbr); ++j) {
                const uint32_t b = nbr[j].atom;
                if ((state[b] & DELTA_BALL) || delta_ring_skip(sys, b)) continue;
                state[b] |= DELTA_BALL;
                md_array_push(ball, b, temp);
            }
        }
        level_beg = level_end;
    }
    const size_t n = md_array_size(ball);
    qsort(ball, n, sizeof(uint32_t), compare_u32);

    // The graph of the ball in its own indices, which keep the order of those of the system: the rings come out in the
    // same canonical order (sort_ring in md_util.c)
    md_bond_data_t bonds = {0};
    for (size_t k = 0; k < n; ++k) {
        delta_neighbors(&nbr, g, ball[k], temp);
        for (size_t j = 0; j < md_array_size(nbr); ++j) {
            const int64_t l = find_u32(ball, n, nbr[j].atom);
            if (l <= (int64_t)k) continue;
            const md_atom_pair_t p = {{ (md_atom_idx_t)k, (md_atom_idx_t)l }};
            md_array_push(bonds.explicit_pairs, p, temp);
            md_array_push(bonds.explicit_flags, nbr[j].flags, temp);
            bonds.count += 1;
        }
    }
    for (size_t k = 0; k < n; ++k) state[ball[k]] &= ~DELTA_BALL;
    if (!bonds.count) return;
    md_bond_build_connectivity(&bonds, n, temp);
    md_ring_data_t local = {0};
    md_ring_infer_from_bonds(&local, &bonds, n, temp);
    int32_t ring[MD_RING_MAX_SIZE];
    for (size_t r = 0; r < md_ring_data_count(&local); ++r) {
        const int32_t* lr = md_ring_atoms(&local, r);
        const size_t m = md_ring_size(&local, r);
        if (m > MD_RING_MAX_SIZE) continue;
        for (size_t k = 0; k < m; ++k) ring[k] = (int32_t)ball[lr[k]];
        md_ring_data_push(out, ring, m, MD_RING_FLAG_NONE, temp);
    }
}

void md_chem_delta_free(md_chem_delta_t* chem, md_allocator_i* alloc) {
    MD_ASSERT(chem);
    if (chem->atom_idx)       md_array_free(chem->atom_idx, alloc);
    if (chem->atom_flags)     md_array_free(chem->atom_flags, alloc);
    if (chem->formal_charge)  md_array_free(chem->formal_charge, alloc);
    if (chem->hydrogen_count) md_array_free(chem->hydrogen_count, alloc);
    if (chem->bond_idx)       md_array_free(chem->bond_idx, alloc);
    if (chem->bond_flags)     md_array_free(chem->bond_flags, alloc);
    md_ring_data_free(&chem->ring, alloc);
    md_memset(chem, 0, sizeof(md_chem_delta_t));
}

bool md_chem_perceive_delta(md_chem_delta_t* out, const md_system_t* sys, const md_system_state_t* state, const md_bond_delta_t* delta, uint32_t flags, md_allocator_i* alloc) {
    MD_ASSERT(out);
    MD_ASSERT(alloc);
    md_chem_delta_free(out, alloc);
    if (!sys || !delta) {
        MD_LOG_ERROR("Chemistry of a frame: missing system or bond delta");
        return false;
    }
    const size_t N = sys->atom.count;
    if (N == 0 || N > INT32_MAX / 4) return false;
    if (!sys->atom.hydrogen_count || md_array_size(sys->atom.hydrogen_count) != N || !md_bond_has_conn(&sys->bond)) return false;
    if (delta->num_formed == 0 && md_bitset_empty(delta->broken)) return true;
    const uint32_t num_sys_bonds = (uint32_t)sys->bond.count;

    md_temp_scope_t temp_scope = md_temp_begin_avoid(alloc);
    md_allocator_i* temp = md_temp_allocator(temp_scope);
    md_system_t sys_view;                   // Compact bonds (md_bond_data_t, COMPACT) read as arrays
    sys = md_system_bonds_explicit(&sys_view, sys, temp);
    bool result = false;

    delta_graph_t g = { .sys = sys, .delta = delta, .num_ends = 2 * delta->num_formed };
    g.ends = md_alloc(temp, sizeof(uint64_t) * MD_MAX(g.num_ends, 1));
    for (size_t j = 0; j < delta->num_formed; ++j) {
        g.ends[2 * j + 0] = (uint64_t)(uint32_t)delta->formed_pair[j].idx[0] << 32 | j;
        g.ends[2 * j + 1] = (uint64_t)(uint32_t)delta->formed_pair[j].idx[1] << 32 | j;
    }
    if (g.num_ends) qsort(g.ends, g.num_ends, sizeof(uint64_t), compare_u64);

    uint8_t* st = md_alloc(temp, N);
    md_memset(st, 0, N);
    uint8_t* mode = md_alloc(temp, N);
    for (size_t r = 0; r < md_ring_data_count(&sys->ring); ++r) {
        const int32_t* ring = md_ring_atoms(&sys->ring, r);
        const size_t n = md_ring_size(&sys->ring, r);
        for (size_t k = 0; k < n; ++k) if (ring[k] >= 0 && (size_t)ring[k] < N) st[ring[k]] |= DELTA_RING;
    }

    // ## The region
    md_array(uint32_t) region = 0;
    #define DELTA_SEED_ATOM(x) do { const uint32_t a_ = (uint32_t)(x); \
        if (a_ < N && !(st[a_] & DELTA_SEED)) { st[a_] |= DELTA_SEED; \
            if (delta_takes_part(sys, a_)) { st[a_] |= DELTA_REGION; md_array_push(region, a_, temp); } } } while (0)
    for (size_t j = 0; j < delta->num_formed; ++j) {
        DELTA_SEED_ATOM(delta->formed_pair[j].idx[0]);
        DELTA_SEED_ATOM(delta->formed_pair[j].idx[1]);
    }
    {
        md_bitset_iter_t it = md_bitset_iter(delta->broken);
        while (md_bitset_iter_next(&it)) {
            if (it.idx >= num_sys_bonds) continue;
            DELTA_SEED_ATOM(sys->bond.explicit_pairs[it.idx].idx[0]);
            DELTA_SEED_ATOM(sys->bond.explicit_pairs[it.idx].idx[1]);
        }
    }
    #undef DELTA_SEED_ATOM

    md_array(delta_nbr_t) nbr = 0;
    md_ring_data_t rings = {0};
    size_t head = 0;
    for (;;) {
        // Through every atom which can take part in a network
        while (head < md_array_size(region)) {
            const uint32_t a = region[head++];
            delta_neighbors(&nbr, &g, a, temp);
            for (size_t j = 0; j < md_array_size(nbr); ++j) {
                const uint32_t b = nbr[j].atom;
                if ((st[b] & DELTA_REGION) || !delta_takes_part(sys, b)) continue;
                if ((st[b] & DELTA_SEED) || delta_conjugable(sys, st, b)) {
                    st[b] |= DELTA_REGION;
                    md_array_push(region, b, temp);
                }
            }
            if (md_array_size(region) > MD_CHEM_DELTA_MAX_ATOMS) goto done;
        }
        // Then every atom of the rings it is in which can be aromatic
        delta_rings(&rings, &g, region, md_array_size(region), st, temp);
        bool grew = false;
        for (size_t r = 0; r < md_ring_data_count(&rings); ++r) {
            const int32_t* ring = md_ring_atoms(&rings, r);
            const size_t n = md_ring_size(&rings, r);
            if (n < 4) continue;
            bool touches = false, part = true;
            for (size_t k = 0; k < n; ++k) {
                touches |= (st[ring[k]] & DELTA_REGION) != 0;
                part &= delta_takes_part(sys, (uint32_t)ring[k]);
            }
            if (!touches || !part) continue;
            for (size_t k = 0; k < n; ++k) {
                if (st[ring[k]] & DELTA_REGION) continue;
                st[ring[k]] |= DELTA_REGION;
                md_array_push(region, (uint32_t)ring[k], temp);
                grew = true;
            }
        }
        if (md_array_size(region) > MD_CHEM_DELTA_MAX_ATOMS) goto done;
        if (!grew) break;
    }
    const size_t num_region = md_array_size(region);
    qsort(region, num_region, sizeof(uint32_t), compare_u32);

    // ## The atoms perceived: the region and its edge, in the order of the system
    md_array(uint32_t) atoms = 0;
    for (size_t k = 0; k < num_region; ++k) {
        md_array_push(atoms, region[k], temp);
        delta_neighbors(&nbr, &g, region[k], temp);
        for (size_t j = 0; j < md_array_size(nbr); ++j) {
            const uint32_t b = nbr[j].atom;
            if ((st[b] & (DELTA_REGION | DELTA_EDGE)) || !delta_takes_part(sys, b)) continue;
            st[b] |= DELTA_EDGE;
            md_array_push(atoms, b, temp);
        }
    }
    const size_t NL = md_array_size(atoms);
    qsort(atoms, NL, sizeof(uint32_t), compare_u32);

    md_float3_t* xyz = NULL;
    if (state && md_system_state_has_coords(state) && state->num_atoms == N) {
        xyz = md_alloc(temp, sizeof(md_float3_t) * NL);
        for (size_t l = 0; l < NL; ++l) xyz[l] = state->xyz[atoms[l]];
    }
    chem_t c = {
        .xyz   = xyz,
        .cell  = state ? &state->unitcell : NULL,
        .N     = NL,
        .flags = flags,
        .alloc = temp,
    };
    c.z           = md_alloc(temp, NL);
    c.part        = md_alloc(temp, NL);
    c.mode        = md_alloc(temp, NL);
    c.metal_bound = md_alloc(temp, NL);
    uint8_t* frozen        = md_alloc(temp, NL);
    int8_t*  frozen_charge = md_alloc(temp, NL);
    uint8_t* frozen_h_imp  = md_alloc(temp, NL);
    uint8_t* frozen_hyb    = md_alloc(temp, NL);
    uint8_t* ext_heavy     = md_alloc(temp, NL);
    uint8_t* ext_h         = md_alloc(temp, NL);
    uint8_t* lone          = md_alloc(temp, NL);   // No bond at all in the state
    float*   q_given       = NULL;
    const md_attribute_t* q_attr = md_attributes_find(&sys->attributes, MD_STR_LIT("atom/formal_charge"));
    const float* q_sys = (const float*)md_attribute_view(q_attr, MD_ATTRIBUTE_TYPE_F32, 1, 1);
    if (q_sys && md_attribute_slice_count(q_attr, md_attribute_slice_all()) == N) q_given = md_alloc(temp, sizeof(float) * NL);

    md_array(md_atom_pair_t)  pairs = 0;
    md_array(md_bond_flags_t) bflags = 0;
    md_array(uint32_t)        bond_id = 0;
    for (size_t l = 0; l < NL; ++l) {
        const uint32_t a = atoms[l];
        c.z[l] = (uint8_t)md_atom_atomic_number(&sys->atom, a);
        c.part[l] = 1;
        c.mode[l] = delta_mode(sys, st, mode, a, temp);
        c.metal_bound[l] = 0;
        frozen[l] = (st[a] & DELTA_REGION) ? 0 : 1;
        frozen_charge[l] = (int8_t)md_atom_formal_charge(&sys->atom, a);
        frozen_hyb[l] = (uint8_t)md_atom_hybridization(&sys->atom, a);
        ext_heavy[l] = ext_h[l] = 0;
        if (q_given) q_given[l] = q_sys[a];
        delta_neighbors(&nbr, &g, a, temp);
        lone[l] = md_array_size(nbr) == 0;
        int h_exp = 0;
        for (size_t j = 0; j < md_array_size(nbr); ++j) {
            const uint32_t b = nbr[j].atom;
            const md_atomic_number_t zb = md_atom_atomic_number(&sys->atom, b);
            if (!delta_takes_part(sys, b)) {
                if (zb > 2) c.metal_bound[l] = 1;
                continue;
            }
            if (zb == MD_Z_H && md_bond_kind(nbr[j].flags) == MD_BOND_KIND_COVALENT) h_exp += 1;
            const int64_t m = find_u32(atoms, NL, b);
            if (m < 0) {
                if (md_bond_kind(nbr[j].flags) == MD_BOND_KIND_COVALENT) {
                    if (zb == MD_Z_H) ext_h[l] += 1; else ext_heavy[l] += 1;
                }
                continue;
            }
            if (m <= (int64_t)l) continue;
            const md_atom_pair_t p = {{ (md_atom_idx_t)l, (md_atom_idx_t)m }};
            md_array_push(pairs, p, temp);
            md_array_push(bflags, nbr[j].flags, temp);
            md_array_push(bond_id, nbr[j].bond, temp);
        }
        frozen_h_imp[l] = (uint8_t)MD_MAX(0, md_atom_hydrogen_count(&sys->atom, a) - h_exp);
    }
    c.num_bonds = md_array_size(pairs);
    c.pairs  = pairs;
    c.bflags = bflags;
    c.frozen = frozen;
    c.frozen_charge = frozen_charge;
    c.frozen_h_imp  = frozen_h_imp;
    c.frozen_hyb    = frozen_hyb;
    c.ext_heavy = ext_heavy;
    c.ext_h     = ext_h;
    build_graph(&c);

    // The rings: those within the atoms perceived for their aromaticity, all of them for the atoms and bonds in rings
    md_ring_data_t local_rings = {0};
    c.in_ring   = md_alloc(temp, NL);
    c.ring_bond = md_alloc(temp, MD_MAX(c.num_bonds, 1));
    md_memset(c.in_ring, 0, NL);
    md_memset(c.ring_bond, 0, MD_MAX(c.num_bonds, 1));
    {
        int32_t lr[MD_RING_MAX_SIZE];
        for (size_t r = 0; r < md_ring_data_count(&rings); ++r) {
            const int32_t* ring = md_ring_atoms(&rings, r);
            const size_t n = md_ring_size(&rings, r);
            bool all = true;
            for (size_t k = 0; k < n; ++k) {
                const int64_t m = find_u32(atoms, NL, (uint32_t)ring[k]);
                lr[k] = (int32_t)m;
                if (m < 0) { all = false; continue; }
                c.in_ring[m] = 1;
            }
            for (size_t k = 0; k < n; ++k) {
                const int32_t x = lr[k], y = lr[(k + 1) % n];
                if (x < 0 || y < 0) continue;
                const int b = find_bond(&c, (uint32_t)x, (uint32_t)y);
                if (b >= 0) c.ring_bond[b] = 1;
            }
            if (all) md_ring_data_push(&local_rings, lr, n, MD_RING_FLAG_NONE, temp);
        }
    }
    c.rings = &local_rings;

    const uint8_t* atom_aromatic = perceive(&c, q_given);

    // An atom of the region without any bond in the state is a monatomic ion (a bromide leaving), unless the file says
    for (size_t l = 0; l < NL; ++l) {
        if (frozen[l] || !lone[l] || c.charge_fixed[l]) continue;
        const int q = monatomic_ion_charge(c.z[l]);
        if (q) c.charge[l] = (int8_t)q;
    }

    // ## What the region is in the state
    md_array_resize(out->atom_idx,       num_region, alloc);
    md_array_resize(out->atom_flags,     num_region, alloc);
    md_array_resize(out->formal_charge,  num_region, alloc);
    md_array_resize(out->hydrogen_count, num_region, alloc);
    out->num_atoms = num_region;
    for (size_t k = 0; k < num_region; ++k) {
        const uint32_t a = region[k];
        const uint32_t l = (uint32_t)find_u32(atoms, NL, a);
        md_atom_flags_t f = md_atom_flags(&sys->atom, a) & ~MD_ATOM_FLAG_AROMATIC;
        if (atom_aromatic[l] && c.z[l] != MD_Z_H && !is_halogen_z(c.z[l])) f |= MD_ATOM_FLAG_AROMATIC;
        out->atom_idx[k]       = (int32_t)a;
        out->atom_flags[k]     = md_atom_flags_set_hybridization(f, perceived_hybridization(&c, l, atom_aromatic));
        out->formal_charge[k]  = c.charge[l];
        out->hydrogen_count[k] = c.z[l] != MD_Z_H ? (uint8_t)(c.h_exp[l] + c.h_imp[l]) : 0;
    }

    md_array(uint64_t) keyed = 0;   // bond id << 32 | local bond
    for (size_t b = 0; b < c.num_bonds; ++b) {
        if (!c.bond_part[b] || (frozen[c.pairs[b].idx[0]] && frozen[c.pairs[b].idx[1]])) continue;
        md_array_push(keyed, (uint64_t)bond_id[b] << 32 | b, temp);
    }
    const size_t num_out_bonds = md_array_size(keyed);
    if (num_out_bonds) qsort(keyed, num_out_bonds, sizeof(uint64_t), compare_u64);
    md_array_resize(out->bond_idx,   num_out_bonds, alloc);
    md_array_resize(out->bond_flags, num_out_bonds, alloc);
    out->num_bonds = num_out_bonds;
    for (size_t k = 0; k < num_out_bonds; ++k) {
        out->bond_idx[k]   = (uint32_t)(keyed[k] >> 32);
        out->bond_flags[k] = perceived_bond_flags(&c, (uint32_t)(keyed[k] & 0xFFFFFFFFu));
    }

    // The rings with an atom in the region, and their flags as md_system_infer_ring_flags gives them, from all
    // the rings around (a ring outside of the region shares its bonds and its aromaticity with those within)
    {
        const size_t num_rings = md_ring_data_count(&rings);
        // The bonds of the rings, each once: (lower atom << 32 | higher atom), with the rings they are in and the
        // aromatic rings they are in
        md_array(uint64_t) ring_bonds = 0;
        for (size_t r = 0; r < num_rings; ++r) {
            const int32_t* ring = md_ring_atoms(&rings, r);
            const size_t n = md_ring_size(&rings, r);
            for (size_t k = 0; k < n; ++k) {
                const uint32_t x = (uint32_t)ring[k], y = (uint32_t)ring[(k + 1) % n];
                md_array_push(ring_bonds, (uint64_t)MD_MIN(x, y) << 32 | MD_MAX(x, y), temp);
            }
        }
        const size_t num_rb = md_array_size(ring_bonds);
        if (num_rb) qsort(ring_bonds, num_rb, sizeof(uint64_t), compare_u64);
        uint8_t* rb_count    = md_alloc(temp, MD_MAX(num_rb, 1));
        uint8_t* rb_aromatic = md_alloc(temp, MD_MAX(num_rb, 1));
        md_memset(rb_count, 0, MD_MAX(num_rb, 1));
        md_memset(rb_aromatic, 0, MD_MAX(num_rb, 1));

        // Whether the bond between two atoms of a ring is aromatic in the state
        uint8_t* ring_aromatic = md_alloc(temp, MD_MAX(num_rings, 1));
        for (size_t r = 0; r < num_rings; ++r) {
            const int32_t* ring = md_ring_atoms(&rings, r);
            const size_t n = md_ring_size(&rings, r);
            bool aromatic = n > 0;
            for (size_t k = 0; k < n; ++k) {
                const uint32_t x = (uint32_t)ring[k], y = (uint32_t)ring[(k + 1) % n];
                const size_t i = find_pair_key(ring_bonds, num_rb, x, y);
                if (i < num_rb && rb_count[i] < 255) rb_count[i] += 1;
                const int64_t lx = find_u32(atoms, NL, x), ly = find_u32(atoms, NL, y);
                bool bond_aromatic = false;
                if (lx >= 0 && ly >= 0 && (!frozen[lx] || !frozen[ly])) {
                    const int b = find_bond(&c, (uint32_t)lx, (uint32_t)ly);
                    bond_aromatic = b >= 0 && c.aromatic[b];
                } else {
                    const md_bond_idx_t b = md_bond_find(&sys->bond, (md_atom_idx_t)x, (md_atom_idx_t)y);
                    bond_aromatic = b >= 0 && !md_bitset_test(delta->broken, (uint32_t)b) && (sys->bond.explicit_flags[b] & MD_BOND_FLAG_AROMATIC);
                }
                aromatic &= bond_aromatic;
            }
            ring_aromatic[r] = aromatic;
            if (aromatic) {
                for (size_t k = 0; k < n; ++k) {
                    const size_t i = find_pair_key(ring_bonds, num_rb, (uint32_t)ring[k], (uint32_t)ring[(k + 1) % n]);
                    if (i < num_rb && rb_aromatic[i] < 255) rb_aromatic[i] += 1;
                }
            }
        }

        for (size_t r = 0; r < num_rings; ++r) {
            const int32_t* ring = md_ring_atoms(&rings, r);
            const size_t n = md_ring_size(&rings, r);
            bool touches = false;
            for (size_t k = 0; k < n; ++k) touches |= (st[ring[k]] & DELTA_REGION) != 0;
            if (!touches) continue;
            md_ring_flags_t rf = ring_aromatic[r] ? MD_RING_FLAG_AROMATIC : MD_RING_FLAG_NONE;
            for (size_t k = 0; k < n; ++k) {
                if (md_atom_atomic_number(&sys->atom, ring[k]) != MD_Z_C) rf |= MD_RING_FLAG_HETERO;
                const size_t i = find_pair_key(ring_bonds, num_rb, (uint32_t)ring[k], (uint32_t)ring[(k + 1) % n]);
                if (i < num_rb && rb_count[i] > 1) rf |= MD_RING_FLAG_FUSED;
                if (i < num_rb && rb_aromatic[i] > (ring_aromatic[r] ? 1 : 0)) rf |= MD_RING_FLAG_FUSED_AROMATIC;
            }
            md_ring_data_push(&out->ring, ring, n, rf, alloc);
        }
    }
    result = true;

done:
    md_temp_end(temp_scope);
    if (!result) md_chem_delta_free(out, alloc);
    return result;
}
