#include <md_gl_cartoon_internal.h>

#include <core/md_common.h>
#include <core/md_allocator.h>
#include <core/md_geom.h>
#include <core/md_str.h>
#include <core/md_unitcell.h>
#include <core/md_vec_math.h>

#include <md_element.h>
#include <md_system.h>

#include <float.h>
#include <math.h>

#define NONE UINT32_MAX

// ### SIZES ###
//
// In Ångström, at a scale of 1

#define HEAD_RADIUS_SCALE       1.6f    // A head of n heavy atoms is 1.6 cbrt(n): 4.3 for the 20 of a phosphatidyl choline
#define HEAD_RADIUS_MIN         1.8f
#define HEAD_RADIUS_MAX         7.0f
#define HEAVY_ATOMS_PER_BEAD    4.0f    // What a Martini bead stands for
#define TAIL_RADIUS             1.1f

// The ring system of a sterol: as thick as a tail and about twice as wide, with a section about every ring. A round tube of
// STEROL_ROUND_RADIUS where its rings cannot lay it out
#define STEROL_RADIUS           1.0f
#define STEROL_FLAT             1.0f
#define STEROL_SECTION          3.2f
#define STEROL_ROUND_RADIUS     1.5f

// The band of a nucleic acid is 2 r thick and 2 (r + l) wide. A representation scales the r
#define BAND_RADIUS             0.25f
#define BAND_FLAT               1.6f

// ### BUILDING ###

// What is being built: the points which are added are of the lipid or nucleotide whose reference atom is ref, and pick as pick
typedef struct {
    md_gl_cartoon_t*   cartoon;
    const md_system_t* sys;
    md_temp_scope_t    temp;
    int32_t            ref;
    uint32_t           pick;
} build_t;

// The weighted sum of n atoms, or their mean without weights
static uint32_t add_point(build_t* b, const int32_t* atoms, const float* weights, size_t n, int32_t source, float radius, float split_radius) {
    md_gl_cartoon_t* c = b->cartoon;
    md_array_push_array(c->point.atom, atoms, n, c->alloc);
    for (size_t i = 0; i < n; ++i) {
        const float weight = weights ? weights[i] : 1.0f / (float)n;
        md_array_push(c->point.weight, weight, c->alloc);
    }
    md_array_push(c->point.offset, (uint32_t)md_array_size(c->point.atom), c->alloc);
    md_array_push(c->point.ref, b->ref, c->alloc);
    md_array_push(c->point.source, (uint32_t)source, c->alloc);
    md_array_push(c->point.pick, b->pick, c->alloc);
    md_array_push(c->point.radius, radius, c->alloc);
    md_array_push(c->point.split_radius, split_radius, c->alloc);
    return c->point.count++;
}

// The mean of n atoms, which a tube or a slab goes through: without a sphere
static uint32_t add_joint(build_t* b, const int32_t* atoms, size_t n, int32_t source) {
    return add_point(b, atoms, NULL, n, source, 0.0f, 0.0f);
}

static uint32_t atom_count(const md_gl_cartoon_t* c, uint32_t point) {
    return c->point.offset[point + 1] - c->point.offset[point];
}

// One where another point is
static uint32_t add_joint_at(build_t* b, uint32_t point) {
    const md_gl_cartoon_t* c = b->cartoon;
    const uint32_t n = atom_count(c, point);
    int32_t* atoms = md_temp_alloc_array(b->temp, int32_t, n);
    md_memcpy(atoms, c->point.atom + c->point.offset[point], n * sizeof(int32_t));
    return add_joint(b, atoms, n, (int32_t)c->point.source[point]);
}

// A control point of the current tube, which end_tube closes. flags: how its profile lies towards the point to (MD_GL_SPLINE_*)
static void add_tube_point(md_gl_cartoon_tubes_t* tubes, uint32_t point, float radius, float flat, uint32_t to, uint32_t flags, md_allocator_i* alloc) {
    const md_gl_spline_point_t p = { .point = point, .from = point, .to = to != NONE ? to : point, .flags = flags };
    md_array_push(tubes->point, p, alloc);
    md_array_push(tubes->radius, radius, alloc);
    md_array_push(tubes->flat, flat, alloc);
}

static void end_tube(md_gl_cartoon_tubes_t* tubes, md_allocator_i* alloc) {
    md_array_push(tubes->offset, (uint32_t)md_array_size(tubes->point), alloc);
}

static void add_tail_point(build_t* b, uint32_t point, float radius, float flat, uint32_t side) {
    add_tube_point(&b->cartoon->tails, point, radius, flat, side, side != NONE ? MD_GL_SPLINE_SIDE : 0, b->cartoon->alloc);
}

static void add_slab(build_t* b, const uint32_t* points, size_t n) {
    MD_ASSERT(2 <= n && n <= MD_RING_MAX_SIZE);
    md_gl_polygon_t polygon = { .id = b->pick, .count = (uint32_t)n };
    md_memcpy(polygon.point, points, n * sizeof(uint32_t));
    md_array_push(b->cartoon->slabs, polygon, b->cartoon->alloc);
}

static bool is_bead(const md_system_t* sys, int32_t atom) {
    return md_atom_particle_kind(&sys->atom, (size_t)atom) != MD_PARTICLE_ATOM && md_atom_atomic_number(&sys->atom, (size_t)atom) == 0;
}

static bool is_hydrogen(const md_system_t* sys, int32_t atom) {
    return md_atom_atomic_number(&sys->atom, (size_t)atom) == MD_Z_H;
}

// The name of a bead is the prefix and a digit
static bool is_bead_numbered(const md_system_t* sys, int32_t atom, md_str_t prefix) {
    const md_str_t name = md_atom_name(&sys->atom, (size_t)atom);
    return is_bead(sys, atom) && name.len > prefix.len && md_str_begins_with(name, prefix) && md_ascii_is_digit(name.ptr[prefix.len]);
}

// ### LIPIDS ###

// The phosphorus of a phosphate, or the bead of one: PO4, PO1, PO41. Not the P1 .. P5 of an inositol, which are of its head group
static bool is_phosphate(const md_system_t* sys, int32_t atom) {
    return md_atom_atomic_number(&sys->atom, (size_t)atom) == MD_Z_P || is_bead_numbered(sys, atom, MD_STR_LIT("PO"));
}

// The atom a head has its color from: its heaviest (the phosphorus of a phospholipid, the oxygen of a sterol), of beads that of the
// phosphate
static int32_t head_color_atom(const md_system_t* sys, const int32_t* atoms, size_t n) {
    int32_t best = atoms[0];
    for (size_t i = 0; i < n; ++i) {
        const md_atomic_number_t z = md_atom_atomic_number(&sys->atom, (size_t)atoms[i]);
        const md_atomic_number_t best_z = md_atom_atomic_number(&sys->atom, (size_t)best);
        if (z > best_z || (best_z == 0 && is_phosphate(sys, atoms[i]))) best = atoms[i];
    }
    return best;
}

// The sphere of a head (whole), of a part of one (split), or of one which does not split (both)
static uint32_t add_head(build_t* b, const int32_t* atoms, size_t n, bool whole, bool split) {
    const float heavy  = (float)n * (is_bead(b->sys, atoms[0]) ? HEAVY_ATOMS_PER_BEAD : 1.0f);
    const float radius = MD_CLAMP(HEAD_RADIUS_SCALE * cbrtf(heavy), HEAD_RADIUS_MIN, HEAD_RADIUS_MAX);
    return add_point(b, atoms, NULL, n, head_color_atom(b->sys, atoms, n), whole ? radius : 0.0f, split ? radius : 0.0f);
}

// The index of an atom in ascending ones, -1 for none
static int32_t find_atom(const int32_t* atoms, size_t n, int32_t atom) {
    size_t lo = 0, hi = n;
    while (lo < hi) {
        const size_t mid = (lo + hi) / 2;
        if (atoms[mid] < atom) lo = mid + 1;
        else hi = mid;
    }
    return (lo < n && atoms[lo] == atom) ? (int32_t)lo : -1;
}

// Labels of the atoms of a head: the part each is in, or
enum { UNLABELED = -1, PHOSPHATE = -2 };

// Labels the connected parts of what is unlabeled, from count on. Returns the count with these
static int32_t label_parts(int32_t* label, int32_t count, const md_system_t* sys, const int32_t* atoms, size_t n, int32_t* stack) {
    for (size_t i = 0; i < n; ++i) {
        if (label[i] != UNLABELED) continue;
        size_t top = 0;
        stack[top++] = (int32_t)i;
        label[i] = count;
        while (top > 0) {
            const int32_t a = stack[--top];
            for (md_bond_iter_t it = md_bond_iter(&sys->bond, (size_t)atoms[a]); md_bond_iter_has_next(&it); md_bond_iter_next(&it)) {
                const int32_t b = find_atom(atoms, n, md_bond_iter_atom_index(&it));
                if (b < 0 || label[b] != UNLABELED) continue;
                label[b] = count;
                stack[top++] = b;
            }
        }
        ++count;
    }
    return count;
}

// Splits a head at its phosphates, into the backbones its tails hang off (a glycerol and its esters, the polar part of a sphingosine)
// and the head groups beyond these with the phosphates (a phosphocholine, the phosphoglycerol between the two backbones of a
// cardiolipin). The beads of Martini split alike: NC3 PO4 | GL1 GL2. Writes the part of each atom, those of the backbones first.
// Returns the number of parts, 0 for a head which does not split: one without a phosphate, or with a tail on the phosphate itself
static int32_t split_head(int32_t* label, int32_t* backbone_count, const md_system_t* sys, const int32_t* atoms, size_t n, const int32_t* anchors, size_t anchor_count, md_temp_scope_t temp) {
    bool any = false;
    for (size_t i = 0; i < n; ++i) {
        label[i] = is_phosphate(sys, atoms[i]) ? PHOSPHATE : UNLABELED;
        any |= label[i] == PHOSPHATE;
    }
    if (!any || anchor_count == 0) return 0;

    // The parts between the phosphates: backbones are those with an anchor
    int32_t* stack = md_temp_alloc_array(temp, int32_t, n);
    const int32_t part_count = label_parts(label, 0, sys, atoms, n, stack);
    int32_t* backbone = md_temp_alloc_zero_array(temp, int32_t, n);
    for (size_t i = 0; i < anchor_count; ++i) {
        const int32_t a = find_atom(atoms, n, anchors[i]);
        if (a < 0 || label[a] == PHOSPHATE) return 0;
        backbone[label[a]] = 1;
    }
    *backbone_count = 0;
    for (int32_t p = 0; p < part_count; ++p) {
        backbone[p] = backbone[p] ? (*backbone_count)++ : UNLABELED;
    }

    // The rest connects through the phosphates
    for (size_t i = 0; i < n; ++i) {
        label[i] = label[i] == PHOSPHATE ? UNLABELED : backbone[label[i]];
    }
    return label_parts(label, *backbone_count, sys, atoms, n, stack);
}

// Of the ring system of a sterol, whose beads need not be bonded in rings: R1 .. R6
static bool is_sterol_ring(const md_system_t* sys, const uint8_t* in_ring, int32_t atom) {
    return is_bead(sys, atom) ? is_bead_numbered(sys, atom, MD_STR_LIT("R")) : in_ring[atom] && !is_hydrogen(sys, atom);
}

// Beads which carry the mass of the rings and do not interact (VOH V1 V2 V3 of a Martini 2 cholesterol). The spine runs through them
static bool is_sterol_dummy(const md_system_t* sys, int32_t atom) {
    const md_str_t name = md_atom_name(&sys->atom, (size_t)atom);
    return is_bead(sys, atom) && name.len > 0 && name.ptr[0] == 'V';
}

// Along a chain: a control point per bead, or per two atoms, which is on the axis of the zigzag, and the tip
static void add_chain(build_t* b, const int32_t* spine, size_t n, float radius, uint32_t side) {
    if (n == 0) return;
    const size_t step = is_bead(b->sys, spine[0]) ? 1 : 2;
    for (size_t i = 0; i + step <= n; i += step) {
        add_tail_point(b, add_joint(b, spine + i, step, spine[i]), radius, 0.0f, side);
    }
    if (step > 1) {
        add_tail_point(b, add_joint(b, spine + n - 1, 1, spine[n - 1]), radius, 0.0f, side);
    }
}

static void sort_by_key(int32_t* idx, size_t n, const float* key) {
    for (size_t i = 1; i < n; ++i) {
        const int32_t x = idx[i];
        size_t j = i;
        for (; j > 0 && key[idx[j - 1]] > key[x]; --j) idx[j] = idx[j - 1];
        idx[j] = x;
    }
}

// A sterol: from its head through its rings, flat in their plane, and along its side chain. The rings are rigid, so they are laid out
// once, from the reference of the system: along the first principal axis of their atoms, and as wide as the second. A section has a
// share of the atoms on either side of the first, so that its middle is on that axis, and the middle of those on the one side is
// across from it. False without the rings for this
static bool add_sterol(build_t* b, uint32_t tail, uint32_t head, const uint8_t* in_ring) {
    const md_system_t* sys = b->sys;
    const md_temp_scope_t temp = b->temp;
    const md_system_state_t* state = &sys->reference;
    const int32_t* atoms = md_lipid_tail_atoms(&sys->lipid, tail);
    const int32_t* spine = md_lipid_tail_spine(&sys->lipid, tail);
    const size_t   count = md_lipid_tail_atom_count(&sys->lipid, tail);
    const size_t   len   = md_lipid_tail_spine_size(&sys->lipid, tail);
    if (!state->xyz || state->num_atoms != sys->atom.count) return false;

    int32_t* ring = md_temp_alloc_array(temp, int32_t, count);
    size_t n = 0;
    for (size_t i = 0; i < count; ++i) {
        if (is_sterol_ring(sys, in_ring, atoms[i])) ring[n++] = atoms[i];
    }
    if (n < 3) return false;

    // From the atom of the head it hangs off
    const md_float3_t anchor = state->xyz[sys->lipid.tail.anchor_beg[tail]];
    md_float3_t* d = md_temp_alloc_array(temp, md_float3_t, n);
    for (size_t i = 0; i < n; ++i) d[i] = md_float3_sub(state->xyz[ring[i]], anchor);
    md_geom_min_image(d->elem, 0, n, &state->unitcell);
    md_float3_t center = md_float3_zero();
    for (size_t i = 0; i < n; ++i) center = md_float3_add(center, md_float3_mul1(d[i], 1.0f / (float)n));
    const md_float3x3_eigen_t eigen = md_float3x3_eigen(md_float3x3_covariance_matrix(d, NULL, NULL, n, center));
    const md_float3_t width = eigen.vectors.col[1];
    const md_float3_t axis  = md_float3_mul1(eigen.vectors.col[0], md_float3_dot(center, eigen.vectors.col[0]) < 0.0f ? -1.0f : 1.0f);

    // The atoms on either side, in order along the axis
    float*   along   = md_temp_alloc_array(temp, float, n);
    int32_t* side[2] = { md_temp_alloc_array(temp, int32_t, n), md_temp_alloc_array(temp, int32_t, n) };
    size_t   side_count[2] = { 0, 0 };
    float lo = FLT_MAX, hi = -FLT_MAX;
    for (size_t i = 0; i < n; ++i) {
        const md_float3_t v = md_float3_sub(d[i], center);
        const int s = md_float3_dot(v, width) > 0.0f ? 0 : 1;
        side[s][side_count[s]++] = (int32_t)i;
        along[i] = md_float3_dot(v, axis);
        lo = MD_MIN(lo, along[i]);
        hi = MD_MAX(hi, along[i]);
    }
    if (side_count[0] == 0 || side_count[1] == 0) return false;
    sort_by_key(side[0], side_count[0], along);
    sort_by_key(side[1], side_count[1], along);

    const size_t sections = (size_t)MD_CLAMP((int)((hi - lo) / STEROL_SECTION + 0.5f), 1, (int)MD_MIN(side_count[0], side_count[1]));
    int32_t* group = md_temp_alloc_array(temp, int32_t, n);
    uint32_t across = NONE;
    for (size_t s = 0; s < sections; ++s) {
        size_t size = 0;
        for (size_t i = s * side_count[0] / sections; i < (s + 1) * side_count[0] / sections; ++i) group[size++] = ring[side[0][i]];
        const size_t one_side = size;
        for (size_t i = s * side_count[1] / sections; i < (s + 1) * side_count[1] / sections; ++i) group[size++] = ring[side[1][i]];
        const uint32_t middle = add_joint(b, group, size, group[0]);
        across                = add_joint(b, group, one_side, group[0]);
        if (s == 0) add_tail_point(b, add_joint_at(b, head), STEROL_RADIUS, 0.0f, across);
        add_tail_point(b, middle, STEROL_RADIUS, STEROL_FLAT, across);
    }

    // The side chain: what of the spine is past the rings
    size_t beg = len;
    while (beg > 0 && !is_sterol_ring(sys, in_ring, spine[beg - 1]) && !is_sterol_dummy(sys, spine[beg - 1])) --beg;
    add_chain(b, spine + beg, len - beg, TAIL_RADIUS, across);
    end_tube(&b->cartoon->tails, b->cartoon->alloc);
    return true;
}

// A lipid whose heads and tails are not known: a sphere for all of it
static void add_unknown_lipid(build_t* b, size_t lipid) {
    const int32_t* residues = md_lipid_residues(&b->sys->lipid, lipid);
    md_array(int32_t) atoms = NULL;
    for (size_t r = 0; r < md_lipid_residue_count(&b->sys->lipid, lipid); ++r) {
        const md_urange_t range = md_system_residue_atom_range(b->sys, (size_t)residues[r]);
        for (int32_t i = (int32_t)range.beg; i < (int32_t)range.end; ++i) {
            if (!is_hydrogen(b->sys, i)) md_array_push(atoms, i, b->temp.arena);
        }
    }
    if (!atoms) return;
    b->ref  = atoms[0];
    b->pick = (uint32_t)lipid;
    add_head(b, atoms, md_array_size(atoms), true, true);
}

static void add_lipid(build_t* b, size_t lipid, const uint8_t* in_ring) {
    const md_lipid_data_t* L = &b->sys->lipid;
    const uint32_t tail_beg = L->tail_offset[lipid];
    const uint32_t tail_end = L->tail_offset[lipid + 1];
    const size_t   end_cap  = 2 * (size_t)(tail_end - tail_beg);
    b->ref = md_lipid_head_atoms(L, L->head_offset[lipid])[0];

    // The points the two ends of each tail are at: a head, or the backbone of one which splits
    uint32_t* root    = md_temp_alloc_array(b->temp, uint32_t, end_cap);
    uint32_t* ends    = md_temp_alloc_array(b->temp, uint32_t, end_cap);
    int32_t*  anchors = md_temp_alloc_array(b->temp, int32_t, end_cap);
    for (size_t i = 0; i < end_cap; ++i) root[i] = NONE;

    for (uint32_t h = L->head_offset[lipid]; h < L->head_offset[lipid + 1]; ++h) {
        const int32_t* atoms = md_lipid_head_atoms(L, h);
        const size_t n = md_lipid_head_atom_count(L, h);
        b->pick = h;

        size_t end_count = 0;
        for (uint32_t t = tail_beg; t < tail_end; ++t) {
            const uint32_t head[2]   = { L->tail.head_beg[t], L->tail.head_end[t] };
            const int32_t  anchor[2] = { L->tail.anchor_beg[t], L->tail.anchor_end[t] };
            for (uint32_t k = 0; k < 2; ++k) {
                if (head[k] != h || anchor[k] < 0) continue;
                anchors[end_count] = anchor[k];
                ends[end_count++]  = 2 * (t - tail_beg) + k;
            }
        }

        int32_t* label = md_temp_alloc_array(b->temp, int32_t, n);
        int32_t  backbone_count = 0;
        const int32_t  part_count = split_head(label, &backbone_count, b->sys, atoms, n, anchors, end_count, b->temp);
        const uint32_t point      = add_head(b, atoms, n, true, part_count == 0);
        for (size_t i = 0; i < end_count; ++i) root[ends[i]] = point;

        int32_t* part = md_temp_alloc_array(b->temp, int32_t, n);
        for (int32_t p = 0; p < part_count; ++p) {
            size_t size = 0;
            for (size_t i = 0; i < n; ++i) {
                if (label[i] == p) part[size++] = atoms[i];
            }
            const uint32_t part_point = add_head(b, part, size, false, true);
            for (size_t i = 0; i < end_count && p < backbone_count; ++i) {
                if (find_atom(part, size, anchors[i]) >= 0) root[ends[i]] = part_point;
            }
        }
    }

    for (uint32_t t = tail_beg; t < tail_end; ++t) {
        const int32_t* spine = md_lipid_tail_spine(L, t);
        const size_t   len   = md_lipid_tail_spine_size(L, t);
        const uint32_t beg   = root[2 * (t - tail_beg)];
        const uint32_t end   = root[2 * (t - tail_beg) + 1];
        const bool     rings = L->tail.kind[t] == MD_LIPID_TAIL_SKELETON;
        b->pick = t;
        if (len == 0 || beg == NONE) continue;
        if (rings && add_sterol(b, t, beg, in_ring)) continue;

        // From the center of the head over its atom the tail hangs off, unless that is all of it, and for a spanning chain into the
        // other head the same way
        const float radius = rings ? STEROL_ROUND_RADIUS : TAIL_RADIUS;
        add_tail_point(b, add_joint_at(b, beg), radius, 0.0f, NONE);
        if (atom_count(b->cartoon, beg) > 1) {
            add_tail_point(b, add_joint(b, &L->tail.anchor_beg[t], 1, spine[0]), radius, 0.0f, NONE);
        }
        add_chain(b, spine, len, radius, NONE);
        if (end != NONE) {
            if (atom_count(b->cartoon, end) > 1) {
                add_tail_point(b, add_joint(b, &L->tail.anchor_end[t], 1, spine[len - 1]), radius, 0.0f, NONE);
            }
            add_tail_point(b, add_joint_at(b, end), radius, 0.0f, NONE);
        }
        end_tube(&b->cartoon->tails, b->cartoon->alloc);
    }
}

static void add_lipids(md_gl_cartoon_t* c, const md_system_t* sys) {
    if (sys->lipid.count == 0) return;
    md_temp_scope_t temp = md_temp_begin_avoid(c->alloc);
    uint8_t* in_ring = md_temp_alloc_zero(temp, sys->atom.count);
    for (size_t r = 0; r < md_ring_data_count(&sys->ring); ++r) {
        const int32_t* atoms = md_ring_atoms(&sys->ring, r);
        for (size_t i = 0; i < md_ring_size(&sys->ring, r); ++i) in_ring[atoms[i]] = 1;
    }
    build_t b = { .cartoon = c, .sys = sys, .temp = temp };
    const md_temp_mark_t mark = md_temp_mark(temp);
    for (size_t i = 0; i < sys->lipid.count; ++i) {
        if (sys->lipid.head_offset[i] < sys->lipid.head_offset[i + 1]) add_lipid(&b, i, in_ring);
        md_temp_reset(temp, mark);
    }
    c->unknown.beg = c->point.count;
    for (size_t i = 0; i < sys->lipid.count; ++i) {
        if (sys->lipid.head_offset[i] == sys->lipid.head_offset[i + 1]) add_unknown_lipid(&b, i);
        md_temp_reset(temp, mark);
    }
    c->unknown.end = c->point.count;
    md_temp_end(temp);
}

// ### NUCLEIC ACIDS ###

// The rings of each atom: those of atom a are ring[offset[a] .. offset[a + 1]]
typedef struct {
    uint32_t* offset;
    uint32_t* ring;
} atom_rings_t;

static atom_rings_t atom_rings(const md_system_t* sys, md_temp_scope_t temp) {
    const size_t ring_count = md_ring_data_count(&sys->ring);
    // Counted two after their atom, and filled from one after, which leaves it at the end of its atom: the beginning of the next
    atom_rings_t out = { .offset = md_temp_alloc_zero_array(temp, uint32_t, sys->atom.count + 2) };
    for (size_t r = 0; r < ring_count; ++r) {
        for (size_t i = 0; i < md_ring_size(&sys->ring, r); ++i) out.offset[md_ring_atoms(&sys->ring, r)[i] + 2] += 1;
    }
    for (size_t i = 2; i < sys->atom.count + 2; ++i) out.offset[i] += out.offset[i - 1];
    out.ring = md_temp_alloc_array(temp, uint32_t, out.offset[sys->atom.count + 1]);
    for (size_t r = 0; r < ring_count; ++r) {
        for (size_t i = 0; i < md_ring_size(&sys->ring, r); ++i) out.ring[out.offset[md_ring_atoms(&sys->ring, r)[i] + 1]++] = (uint32_t)r;
    }
    return out;
}

static bool ring_has_atom(const md_system_t* sys, uint32_t ring, int32_t atom) {
    const int32_t* atoms = md_ring_atoms(&sys->ring, ring);
    for (size_t i = 0; i < md_ring_size(&sys->ring, ring); ++i) {
        if (atoms[i] == atom) return true;
    }
    return false;
}

static bool rings_fused(const md_system_t* sys, uint32_t a, uint32_t b) {
    const int32_t* atoms = md_ring_atoms(&sys->ring, a);
    size_t shared = 0;
    for (size_t i = 0; i < md_ring_size(&sys->ring, a); ++i) shared += ring_has_atom(sys, b, atoms[i]);
    return shared >= 2;
}

// The rings of a nucleotide, more than any known one has: its sugar and those of its base
typedef struct {
    uint32_t ring[8];
    size_t   count;
    int32_t  base_atom;         // The one of the base which is bonded to the C1', -1 for none
} nucleotide_rings_t;

static void push_ring(nucleotide_rings_t* rings, uint32_t ring) {
    for (size_t i = 0; i < rings->count; ++i) {
        if (rings->ring[i] == ring) return;
    }
    if (rings->count < MD_COUNTOF(rings->ring)) rings->ring[rings->count++] = ring;
}

// Found from the C1', as there may be no residues: its own ring, that of the atom next to it, and those fused to that
static nucleotide_rings_t nucleotide_rings(const md_system_t* sys, const atom_rings_t* of, int32_t c1) {
    nucleotide_rings_t out = { .base_atom = -1 };
    if (c1 < 0) return out;
    const bool has_sugar = of->offset[c1] < of->offset[c1 + 1];
    if (has_sugar) push_ring(&out, of->ring[of->offset[c1]]);
    for (md_bond_iter_t it = md_bond_iter(&sys->bond, (size_t)c1); md_bond_iter_has_next(&it) && out.base_atom < 0; md_bond_iter_next(&it)) {
        const int32_t a = md_bond_iter_atom_index(&it);
        if (of->offset[a] < of->offset[a + 1] && !(has_sugar && ring_has_atom(sys, out.ring[0], a))) out.base_atom = a;
    }
    if (out.base_atom < 0) return out;

    const size_t first = out.count;
    for (uint32_t i = of->offset[out.base_atom]; i < of->offset[out.base_atom + 1]; ++i) push_ring(&out, of->ring[i]);
    for (size_t r = first; r < out.count; ++r) {
        const int32_t* atoms = md_ring_atoms(&sys->ring, out.ring[r]);
        for (size_t i = 0; i < md_ring_size(&sys->ring, out.ring[r]); ++i) {
            for (uint32_t j = of->offset[atoms[i]]; j < of->offset[atoms[i] + 1]; ++j) {
                if (rings_fused(sys, out.ring[r], of->ring[j])) push_ring(&out, of->ring[j]);
            }
        }
    }
    return out;
}

// The bases of Martini. Their beads are rigid, so each ring atom is a fixed weighted sum of the real ones (generated and checked by
// tools/gen_cartoon_nucleobases.py). The versions of Martini name them alike, and differ in how many beads a base has
#define NUCLEOBASE_MAX_REAL    4
#define NUCLEOBASE_MAX_CORNERS 9

typedef struct {
    char        base;           // A, C, G, T or U
    uint8_t     bead_count;     // Of the base, real and virtual
    uint8_t     real_count;
    const char* real[NUCLEOBASE_MAX_REAL];
    uint8_t     corner_count;   // N1 C2 N3 C4 C5 C6, and N7 C8 N9 of a purine
    float       weight[NUCLEOBASE_MAX_CORNERS][NUCLEOBASE_MAX_REAL];    // [corner][real bead]
} nucleobase_t;

#include "md_gl_cartoon_nucleobases.inl"

// The base in the name of a nucleotide: A, DA, RA, and those at an end of a strand, DA5, A3. 0 for none
static char base_of_name(md_str_t name) {
    if (name.len > 1 && (name.ptr[name.len - 1] == '3' || name.ptr[name.len - 1] == '5')) name.len -= 1;
    if (name.len == 2 && (name.ptr[0] == 'D' || name.ptr[0] == 'R')) name = md_str_substr(name, 1, 1);
    return name.len == 1 ? name.ptr[0] : 0;
}

// The rings of a coarse grained base. Returns the point of its N next to the sugar, NONE for a base which is not known: it is not drawn
static uint32_t add_coarse_grained_base(build_t* b, int32_t res) {
    const md_system_t* sys = b->sys;
    if (res < 0) return NONE;
    const char base = base_of_name(md_system_residue_name(sys, (size_t)res));
    const md_urange_t range = md_system_residue_atom_range(sys, (size_t)res);
    uint32_t bead_count = 0;
    for (uint32_t i = range.beg; i < range.end; ++i) {
        bead_count += (md_atom_flags(&sys->atom, i) & MD_ATOM_FLAG_NUCLEOBASE) != 0;
    }
    const nucleobase_t* ideal = NULL;
    for (size_t i = 0; i < MD_COUNTOF(nucleobases) && !ideal; ++i) {
        if (nucleobases[i].base == base && nucleobases[i].bead_count == bead_count) ideal = &nucleobases[i];
    }
    if (!ideal) return NONE;

    int32_t real[NUCLEOBASE_MAX_REAL];
    for (uint32_t k = 0; k < ideal->real_count; ++k) {
        real[k] = -1;
        for (uint32_t i = range.beg; i < range.end && real[k] < 0; ++i) {
            if (md_str_eq_cstr(md_atom_name(&sys->atom, i), ideal->real[k])) real[k] = (int32_t)i;
        }
        if (real[k] < 0) return NONE;
    }

    uint32_t p[NUCLEOBASE_MAX_CORNERS];
    for (uint32_t k = 0; k < ideal->corner_count; ++k) {
        p[k] = add_point(b, real, ideal->weight[k], ideal->real_count, real[0], 0.0f, 0.0f);
    }
    add_slab(b, p, 6);
    if (ideal->corner_count < NUCLEOBASE_MAX_CORNERS) return p[0];
    add_slab(b, (uint32_t[]){ p[3], p[4], p[6], p[7], p[8] }, 5);
    return p[8];
}

// The point of an atom of the nucleotide, whose points are from first on. What goes through the same atom shares it
static uint32_t atom_point(build_t* b, uint32_t first, int32_t atom) {
    const md_gl_cartoon_t* c = b->cartoon;
    for (uint32_t i = first; i < c->point.count; ++i) {
        if (atom_count(c, i) == 1 && c->point.atom[c->point.offset[i]] == atom) return i;
    }
    return add_joint(b, &atom, 1, atom);
}

static void add_nucleotide(build_t* b, const md_nucleic_acid_atoms_t* atoms, int32_t res, bool coarse_grained, const atom_rings_t* of) {
    const md_system_t* sys = b->sys;
    b->ref = atoms->c4;
    const uint32_t first = b->cartoon->point.count;
    const uint32_t c4    = atom_point(b, first, atoms->c4);
    uint32_t stick[2] = { NONE, NONE };     // From the sugar, or the band without one, to the base

    if (coarse_grained) {
        stick[0] = c4;
        stick[1] = add_coarse_grained_base(b, res);
    } else {
        const nucleotide_rings_t rings = nucleotide_rings(sys, of, atoms->c1);
        for (size_t r = 0; r < rings.count; ++r) {
            const int32_t* ring  = md_ring_atoms(&sys->ring, rings.ring[r]);
            const size_t   n     = md_ring_size(&sys->ring, rings.ring[r]);
            const bool     sugar = ring_has_atom(sys, rings.ring[r], atoms->c1);

            // A slab has the color of its first corner: the C1' of the sugar, a carbon of the base
            size_t start = 0;
            while (start < n && !(sugar ? ring[start] == atoms->c1 : md_atom_atomic_number(&sys->atom, (size_t)ring[start]) == MD_Z_C)) ++start;
            uint32_t corners[MD_RING_MAX_SIZE];
            for (size_t i = 0; i < n; ++i) corners[i] = atom_point(b, first, ring[(start + i) % n]);
            add_slab(b, corners, n);
            if (sugar) stick[0] = corners[0];
        }
        if (rings.base_atom >= 0) stick[1] = atom_point(b, first, rings.base_atom);
    }
    if (stick[0] != NONE && stick[1] != NONE) add_slab(b, stick, 2);

    // The band faces the base, or without one the sugar. It passes through the C4', which the sugar hangs off
    uint32_t face = stick[1];
    if (face == NONE && atoms->c1 >= 0) face = atom_point(b, first, atoms->c1);
    const uint32_t flags = MD_GL_SPLINE_THROUGH | (face != NONE ? MD_GL_SPLINE_FACE : 0);
    add_tube_point(&b->cartoon->bands, c4, BAND_RADIUS, BAND_FLAT, face, flags, b->cartoon->alloc);
}

static void add_nucleic_acids(md_gl_cartoon_t* c, const md_system_t* sys) {
    const md_nucleic_backbone_data_t* backbone = &sys->nucleic_backbone;
    if (backbone->range.count == 0) return;
    md_temp_scope_t temp = md_temp_begin_avoid(c->alloc);
    const atom_rings_t of = atom_rings(sys, temp);
    build_t b = { .cartoon = c, .sys = sys, .temp = temp };
    for (size_t r = 0; r < backbone->range.count; ++r) {
        const bool coarse_grained = md_nucleic_backbone_range_is_coarse_grained(backbone, r);
        bool open = false;
        for (uint32_t s = backbone->range.offset[r]; s < backbone->range.offset[r + 1]; ++s) {
            // A band ends where a C4' is missing
            const bool on_band = backbone->segment.atoms[s].c4 >= 0;
            b.pick = s;
            if (on_band) add_nucleotide(&b, &backbone->segment.atoms[s], backbone->segment.res_idx[s], coarse_grained, &of);
            if (open && !on_band) end_tube(&c->bands, c->alloc);
            open = on_band;
        }
        if (open) end_tube(&c->bands, c->alloc);
    }
    md_temp_end(temp);
}

// ### CARTOON ###

void md_gl_cartoon_init(md_gl_cartoon_t* cartoon, const md_system_t* sys, md_allocator_i* alloc) {
    MD_ASSERT(cartoon);
    MD_ASSERT(sys);
    MD_ASSERT(alloc);
    *cartoon = (md_gl_cartoon_t){ .alloc = alloc };
    md_array_push(cartoon->point.offset, 0, alloc);
    md_array_push(cartoon->tails.offset, 0, alloc);
    md_array_push(cartoon->bands.offset, 0, alloc);
    add_lipids(cartoon, sys);
    add_nucleic_acids(cartoon, sys);
}

static void tubes_free(md_gl_cartoon_tubes_t* tubes, md_allocator_i* alloc) {
    md_array_free(tubes->offset, alloc);
    md_array_free(tubes->point, alloc);
    md_array_free(tubes->radius, alloc);
    md_array_free(tubes->flat, alloc);
}

void md_gl_cartoon_free(md_gl_cartoon_t* cartoon) {
    MD_ASSERT(cartoon);
    md_allocator_i* alloc = cartoon->alloc;
    md_array_free(cartoon->point.offset, alloc);
    md_array_free(cartoon->point.atom, alloc);
    md_array_free(cartoon->point.weight, alloc);
    md_array_free(cartoon->point.ref, alloc);
    md_array_free(cartoon->point.source, alloc);
    md_array_free(cartoon->point.pick, alloc);
    md_array_free(cartoon->point.radius, alloc);
    md_array_free(cartoon->point.split_radius, alloc);
    tubes_free(&cartoon->tails, alloc);
    tubes_free(&cartoon->bands, alloc);
    md_array_free(cartoon->slabs, alloc);
    *cartoon = (md_gl_cartoon_t){0};
}

void md_gl_cartoon_place(md_float3_t* out, const md_gl_cartoon_t* cartoon, const md_float3_t* xyz, const md_unitcell_t* cell) {
    MD_ASSERT(cartoon);
    const uint32_t  count  = cartoon->point.count;
    const uint32_t* offset = cartoon->point.offset;
    if (count == 0) return;
    MD_ASSERT(out);
    MD_ASSERT(xyz);

    // The atoms from the reference of their point, in the image nearest to it
    md_temp_scope_t temp = md_temp_begin();
    md_float3_t* d = md_temp_alloc_array(temp, md_float3_t, offset[count]);
    for (uint32_t i = 0; i < count; ++i) {
        for (uint32_t j = offset[i]; j < offset[i + 1]; ++j) {
            d[j] = md_float3_sub(xyz[cartoon->point.atom[j]], xyz[cartoon->point.ref[i]]);
        }
    }
    md_geom_min_image(d->elem, 0, offset[count], cell);
    for (uint32_t i = 0; i < count; ++i) {
        out[i] = xyz[cartoon->point.ref[i]];
        for (uint32_t j = offset[i]; j < offset[i + 1]; ++j) {
            out[i] = md_float3_add(out[i], md_float3_mul1(d[j], cartoon->point.weight[j]));
        }
    }
    md_temp_end(temp);
}
