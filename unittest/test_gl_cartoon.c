#include "utest.h"

#include <md_gl_cartoon_internal.h>

#include <md_system.h>
#include <md_element.h>
#include <md_infer.h>
#include <md_pdb.h>
#include <md_tpr.h>
#include <md_gro.h>
#include <md_xyz.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_unitcell.h>
#include <core/md_vec_math.h>

#include <float.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>

// The cartoon of the lipids and nucleic acids: the points, which atoms each stands for, and what goes through them. It is found and
// placed on the CPU, which is what these check. Only drawing it takes GL.

typedef enum { NO_SPHERE = 0, WHOLE = 1, SPLIT = 2, EITHER = 3 } sphere_t;

// Where the point has a sphere: with whole heads, with split ones, or either way
static sphere_t sphere_of(const md_gl_cartoon_t* g, uint32_t p) {
    return (sphere_t)((g->point.radius[p] > 0.0f ? WHOLE : 0) | (g->point.split_radius[p] > 0.0f ? SPLIT : 0));
}

static uint32_t count_spheres(const md_gl_cartoon_t* g, sphere_t sphere) {
    uint32_t n = 0;
    for (uint32_t i = 0; i < g->point.count; ++i) n += sphere_of(g, i) == sphere;
    return n;
}

static uint32_t tube_count(const md_gl_cartoon_tubes_t* tubes) { return (uint32_t)md_array_size(tubes->offset) - 1; }

static bool is_of_base(const md_gl_cartoon_t* g, const md_system_t* sys, uint32_t p) {
    return (md_atom_flags(&sys->atom, g->point.source[p]) & MD_ATOM_FLAG_NUCLEOBASE) != 0;
}

static bool point_has_atom_named(const md_gl_cartoon_t* g, const md_system_t* sys, uint32_t p, const char* name) {
    for (uint32_t j = g->point.offset[p]; j < g->point.offset[p + 1]; ++j) {
        if (md_str_eq_cstr(md_atom_name(&sys->atom, g->point.atom[j]), name)) return true;
    }
    return false;
}

static bool point_has_element(const md_gl_cartoon_t* g, const md_system_t* sys, uint32_t p, md_atomic_number_t z) {
    for (uint32_t j = g->point.offset[p]; j < g->point.offset[p + 1]; ++j) {
        if (md_atom_atomic_number(&sys->atom, g->point.atom[j]) == z) return true;
    }
    return false;
}

UTEST(gl_cartoon, dppc_heads_split_at_the_phosphate) {
    md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_pdb_system_init_from_file(&sys, &st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/dppc64.pdb"), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    ASSERT_EQ(64, (int)sys.lipid.count);

    md_gl_cartoon_t g;
    md_gl_cartoon_init(&g, &sys, alloc);

    // Every head splits: one sphere for it, or the phosphocholine and the glycerol with its esters
    EXPECT_EQ(64u, count_spheres(&g, WHOLE));
    EXPECT_EQ(128u, count_spheres(&g, SPLIT));
    EXPECT_EQ(0u, count_spheres(&g, EITHER));
    for (uint32_t i = 0; i < g.point.count; ++i) {
        const uint32_t n = g.point.offset[i + 1] - g.point.offset[i];
        const sphere_t sphere = sphere_of(&g, i);
        if (sphere == NO_SPHERE) continue;
        // It has the color of the phosphorus, and picks as the head of the system
        ASSERT_LT(g.point.pick[i], (uint32_t)sys.lipid.head.count);
        EXPECT_EQ(md_lipid_head_atoms(&sys.lipid, g.point.pick[i])[0], g.point.ref[i]);
        if (sphere == WHOLE) {
            EXPECT_EQ(20u, n);
            EXPECT_EQ(15, (int)md_atom_atomic_number(&sys.atom, g.point.source[i]));
        } else {
            // Choline, its O, the P and the two free O of the phosphate; the O to the glycerol, the glycerol, the esters
            EXPECT_EQ(10u, n);
            EXPECT_EQ(point_has_element(&g, &sys, i, 15), point_has_element(&g, &sys, i, 7));   // P and N
        }
    }

    // Two tubes per lipid, each from a backbone root
    ASSERT_EQ(128u, tube_count(&g.tails));
    EXPECT_EQ(0u, tube_count(&g.bands));
    for (uint32_t t = 0; t < 128; ++t) {
        const uint32_t first = g.tails.point[g.tails.offset[t]].point;
        EXPECT_EQ(10u, g.point.offset[first + 1] - g.point.offset[first]);
        EXPECT_FALSE(point_has_element(&g, &sys, first, 15));
        EXPECT_GE(g.tails.offset[t + 1] - g.tails.offset[t], 8u);
        for (uint32_t k = g.tails.offset[t]; k < g.tails.offset[t + 1]; ++k) {
            // It picks as the tail of the system, all of it
            EXPECT_EQ(t, g.point.pick[g.tails.point[k].point]);
            EXPECT_EQ(NO_SPHERE, sphere_of(&g, g.tails.point[k].point));
        }
    }

    md_gl_cartoon_free(&g);
    md_arena_allocator_destroy(alloc);
}

UTEST(gl_cartoon, martini_phospholipids_split_and_sterols_do_not) {
    md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_tpr_system_init_from_file(&sys, &st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/martini/martini3_membrane.tpr"), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));

    md_gl_cartoon_t g;
    md_gl_cartoon_init(&g, &sys, alloc);

    // POPC, POPE and POPS at their PO4: the head group bead and PO4, GL1 and GL2. CHOL has no phosphate.
    EXPECT_EQ(32u + 16u + 8u, count_spheres(&g, WHOLE));
    for (uint32_t i = 0; i < g.point.count; ++i) {
        if (sphere_of(&g, i) != SPLIT) continue;
        EXPECT_EQ(2u, g.point.offset[i + 1] - g.point.offset[i]);
        EXPECT_NE(point_has_atom_named(&g, &sys, i, "PO4"), point_has_atom_named(&g, &sys, i, "GL1"));
    }
    // The heads of the sterols are one sphere either way
    EXPECT_EQ(16u, count_spheres(&g, EITHER));

    md_gl_cartoon_free(&g);
    md_arena_allocator_destroy(alloc);
}

// A hopanoid is all rings, whose head is not known: one sphere for the lipid, which picks as it
UTEST(gl_cartoon, lipids_without_a_known_head_are_a_sphere_each) {
    md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_tpr_system_init_from_file(&sys, &st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/martini/martini2_lipids.tpr"), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));

    md_gl_cartoon_t g;
    md_gl_cartoon_init(&g, &sys, alloc);

    uint32_t p = g.unknown.beg;
    for (uint32_t i = 0; i < sys.lipid.count; ++i) {
        if (sys.lipid.head_offset[i] < sys.lipid.head_offset[i + 1]) continue;
        ASSERT_LT(p, g.unknown.end);
        EXPECT_EQ(i, g.point.pick[p]);
        EXPECT_EQ(EITHER, sphere_of(&g, p));
        p += 1;
    }
    EXPECT_GT(p, g.unknown.beg);
    EXPECT_EQ(p, g.unknown.end);
    // The other spheres are of heads, before them
    for (uint32_t i = 0; i < g.point.count; ++i) {
        if (sphere_of(&g, i) == NO_SPHERE || (g.unknown.beg <= i && i < g.unknown.end)) continue;
        EXPECT_LT(i, g.unknown.beg);
        EXPECT_LT(g.point.pick[i], (uint32_t)sys.lipid.head.count);
    }

    md_gl_cartoon_free(&g);
    md_arena_allocator_destroy(alloc);
}

// The optimal LINCS cholesterol of Martini 2 carries the mass of its rings on dummies which do not interact (VOH V1 V2
// V3), its ring beads virtual sites of them, so the spine of its skeleton runs over the dummies to the side chain. It is
// drawn as the cholesterol of 8 beads is: the slab of its ring beads, then the side chain C1 C2, and no control point on
// a dummy. Here one of each, of the same beads where they are (the dummies on the beads they stand in for, as a
// structure built from the cholesterol of 8 beads has them).
UTEST(gl_cartoon, martini_cholesterol_of_dummies_drawn_as_of_beads) {
    static const char gro[] =
        "CHOL of 12 and of 8\n"
        "   20\n"
        "    1CHOL   VOH    1   9.702  18.783  12.773\n"
        "    1CHOL    V2    2   9.932  18.814  13.207\n"
        "    1CHOL    V3    3   9.919  18.555  13.286\n"
        "    1CHOL    V1    4  10.081  18.381  13.768\n"
        "    1CHOL   ROH    5   9.702  18.783  12.773\n"
        "    1CHOL    R1    6   9.905  18.703  12.954\n"
        "    1CHOL    R2    7   9.932  18.814  13.207\n"
        "    1CHOL    R3    8   9.919  18.555  13.286\n"
        "    1CHOL    R4    9  10.034  18.695  13.515\n"
        "    1CHOL    R5   10  10.117  18.521  13.415\n"
        "    1CHOL    C1   11  10.081  18.381  13.768\n"
        "    1CHOL    C2   12   9.921  18.432  14.041\n"
        "    2CHOL   ROH   13   6.702  18.783  12.773\n"
        "    2CHOL    R1   14   6.905  18.703  12.954\n"
        "    2CHOL    R2   15   6.932  18.814  13.207\n"
        "    2CHOL    R3   16   6.919  18.555  13.286\n"
        "    2CHOL    R4   17   7.034  18.695  13.515\n"
        "    2CHOL    R5   18   7.117  18.521  13.415\n"
        "    2CHOL    C1   19   7.081  18.381  13.768\n"
        "    2CHOL    C2   20   6.921  18.432  14.041\n"
        "  20.00000  30.00000  30.00000\n";
    md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_gro_system_init_from_str(&sys, &st, md_str_from_cstr(gro), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    ASSERT_EQ(2u, (uint32_t)sys.lipid.count);

    md_gl_cartoon_t g;
    md_gl_cartoon_init(&g, &sys, alloc);
    ASSERT_EQ(2u, tube_count(&g.tails));
    // Alike: the head, the sections of the slab, C1 and C2
    EXPECT_EQ(g.tails.offset[2] - g.tails.offset[1], g.tails.offset[1] - g.tails.offset[0]);
    for (uint32_t t = 0; t < 2; ++t) {
        const uint32_t beg = g.tails.offset[t], end = g.tails.offset[t + 1];
        ASSERT_GE(end - beg, 3u);
        EXPECT_TRUE(point_has_atom_named(&g, &sys, g.tails.point[end - 1].point, "C2"));
        EXPECT_TRUE(point_has_atom_named(&g, &sys, g.tails.point[end - 2].point, "C1"));
        for (uint32_t k = beg; k < end; ++k) {
            const uint32_t p = g.tails.point[k].point;
            const bool dummy = g.point.offset[p + 1] - g.point.offset[p] == 1 && md_atom_name(&sys.atom, g.point.atom[g.point.offset[p]]).ptr[0] == 'V';
            EXPECT_FALSE(dummy);
        }
    }

    md_gl_cartoon_free(&g);
    md_arena_allocator_destroy(alloc);
}

UTEST(gl_cartoon, nucleic_acids_are_a_band_with_sugar_and_base_slabs) {
    md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(16));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_gro_system_init_from_file(&sys, &st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/nucl-dna.gro"), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    const md_nucleic_backbone_data_t* bb = &sys.nucleic_backbone;
    ASSERT_GT(bb->segment.count, (size_t)100);

    // A sugar and a ring for a pyrimidine, two for a purine, and the stick between the sugar and the base
    uint32_t expected_slabs = 0;
    uint32_t nucleotides = 0;
    for (size_t s = 0; s < bb->segment.count; ++s) {
        if (bb->segment.atoms[s].c4 < 0) continue;
        const md_str_t name = md_system_residue_name(&sys, bb->segment.res_idx[s]);
        const bool purine = md_str_eq_cstr(name, "DA") || md_str_eq_cstr(name, "DG");
        expected_slabs += purine ? 4 : 3;
        nucleotides += 1;
    }

    md_gl_cartoon_t g;
    md_gl_cartoon_init(&g, &sys, alloc);
    const uint32_t slab_count = (uint32_t)md_array_size(g.slabs);
    EXPECT_EQ(expected_slabs, slab_count);
    // A control point per nucleotide, which faces its base and which the band passes through
    EXPECT_EQ((size_t)nucleotides, md_array_size(g.bands.point));
    // No spheres: the points are control points and corners
    EXPECT_EQ(0u, g.point.count - count_spheres(&g, NO_SPHERE));
    for (size_t i = 0; i < md_array_size(g.bands.point); ++i) {
        EXPECT_GT(g.bands.flat[i], 0.0f);
        EXPECT_EQ((uint32_t)(MD_GL_SPLINE_THROUGH | MD_GL_SPLINE_FACE), g.bands.point[i].flags);
        ASSERT_LT(g.bands.point[i].to, g.point.count);
        EXPECT_TRUE(is_of_base(&g, &sys, g.bands.point[i].to));
    }
    uint32_t sticks = 0;
    for (uint32_t s = 0; s < slab_count; ++s) {
        const uint32_t n = g.slabs[s].count;
        EXPECT_TRUE(n == 2 || n == 5 || n == 6);
        // Corners without spheres
        for (uint32_t k = 0; k < n; ++k) {
            EXPECT_EQ(0.0f, g.point.radius[g.slabs[s].point[k]]);
        }
        if (n == 2) {
            // A stick: a capsule from the C1' of the sugar to the glycosidic N of the base, each a corner of its ring
            const uint32_t c1 = g.slabs[s].point[0];
            const uint32_t n9 = g.slabs[s].point[1];
            EXPECT_TRUE(is_of_base(&g, &sys, n9));
            EXPECT_TRUE(point_has_atom_named(&g, &sys, c1, "C1'"));
            EXPECT_TRUE(point_has_element(&g, &sys, n9, 7));
            sticks += 1;
        }
    }
    EXPECT_EQ(nucleotides, sticks);

    // All of a nucleotide picks as its segment of the backbone
    for (uint32_t s = 0; s < slab_count; ++s) {
        for (uint32_t k = 0; k < g.slabs[s].count; ++k) {
            EXPECT_EQ((uint32_t)g.slabs[s].id, g.point.pick[g.slabs[s].point[k]]);
        }
    }
    for (size_t i = 0; i < md_array_size(g.bands.point); ++i) {
        const uint32_t p = g.bands.point[i].point;
        EXPECT_EQ(bb->segment.atoms[g.point.pick[p]].c4, (int32_t)g.point.source[p]);
    }

    md_gl_cartoon_free(&g);
    md_arena_allocator_destroy(alloc);
}

static int compare_u64(const void* a, const void* b) {
    const uint64_t x = *(const uint64_t*)a, y = *(const uint64_t*)b;
    return (x > y) - (x < y);
}

// The atoms of the corners of each slab, each slab a key of its atoms in order of index, sorted: the slabs as a set
static md_array(uint64_t) slab_keys(const md_gl_cartoon_t* g, md_allocator_i* alloc) {
    md_array(uint64_t) keys = NULL;
    for (size_t s = 0; s < md_array_size(g->slabs); ++s) {
        int32_t atoms[8];
        const uint32_t m = g->slabs[s].count;
        for (uint32_t k = 0; k < m && k < 8; ++k) atoms[k] = g->point.atom[g->point.offset[g->slabs[s].point[k]]];
        for (uint32_t i = 1; i < m && i < 8; ++i) {
            for (uint32_t j = i; j > 0 && atoms[j - 1] > atoms[j]; --j) {
                const int32_t t = atoms[j]; atoms[j] = atoms[j - 1]; atoms[j - 1] = t;
            }
        }
        uint64_t key = 1469598103934665603ull;
        for (uint32_t k = 0; k < m && k < 8; ++k) key = (key ^ (uint64_t)(uint32_t)atoms[k]) * 1099511628211ull;
        md_array_push(keys, key, alloc);
    }
    qsort(keys, md_array_size(keys), sizeof(uint64_t), compare_u64);
    return keys;
}

// A nucleic acid from an XYZ file, the element and the position of each atom: without residues, its backbones are found
// from the bonds alone (md_system_infer) and the rings of each nucleotide from its C1'. The same slabs as of the
// same atoms read with their residues, and the same band, though no point stands for a residue.
UTEST(gl_cartoon, nucleic_acids_without_residues) {
    md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(16));
    md_system_t ref = { .alloc = alloc };
    md_system_state_t ref_st = { .alloc = alloc };
    ASSERT_TRUE(md_gro_system_init_from_file(&ref, &ref_st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/nucl-dna.gro"), NULL));
    ASSERT_TRUE(md_system_infer(&ref, &ref_st, NULL));

    char* text = (char*)md_alloc(alloc, 64 * (ref.atom.count + 1));
    size_t len = (size_t)snprintf(text, 64, "%zu\nxyz\n", ref.atom.count);
    for (size_t i = 0; i < ref.atom.count; ++i) {
        const md_str_t sym = md_atomic_number_symbol(md_atom_atomic_number(&ref.atom, i));
        const md_float3_t p = md_state_coord(&ref_st, i);
        len += (size_t)snprintf(text + len, 64, "%.*s %.4f %.4f %.4f\n", (int)sym.len, sym.ptr, p.x, p.y, p.z);
    }
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_xyz_system_init_from_str(&sys, &st, (md_str_t){ text, len }, NULL));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    ASSERT_EQ((size_t)0, sys.residue.count);
    ASSERT_EQ(ref.nucleic_backbone.segment.count, sys.nucleic_backbone.segment.count);

    md_gl_cartoon_t g_ref;
    md_gl_cartoon_t g;
    md_gl_cartoon_init(&g_ref, &ref, alloc);
    md_gl_cartoon_init(&g, &sys, alloc);
    ASSERT_GT(md_array_size(g_ref.slabs), (size_t)0);
    EXPECT_EQ(g_ref.point.count, g.point.count);
    EXPECT_EQ(tube_count(&g_ref.bands), tube_count(&g.bands));
    EXPECT_EQ(md_array_size(g_ref.bands.point), md_array_size(g.bands.point));
    EXPECT_EQ(md_array_size(g_ref.slabs), md_array_size(g.slabs));

    md_array(uint64_t) keys_ref = slab_keys(&g_ref, alloc);
    md_array(uint64_t) keys = slab_keys(&g, alloc);
    ASSERT_EQ(md_array_size(keys_ref), md_array_size(keys));
    EXPECT_EQ(0, memcmp(keys_ref, keys, md_array_bytes(keys)));

    for (size_t i = 0; i < md_array_size(g.bands.point); ++i) {
        ASSERT_LT(g.bands.point[i].to, g.point.count);
        EXPECT_TRUE(is_of_base(&g, &sys, g.bands.point[i].to));
    }

    md_gl_cartoon_free(&g);
    md_gl_cartoon_free(&g_ref);
    md_arena_allocator_destroy(alloc);
}

// The points of a lipid are placed together: moving its atoms to other periodic images, each to one of its own, moves all of them by the
// image its reference atom moved by
UTEST(gl_cartoon, lipids_are_whole_across_the_periodic_boundary) {
    md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_gro_system_init_from_file(&sys, &st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/martini/martini3_membrane.gro"), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    ASSERT_TRUE(md_unitcell_flags(&st.unitcell) != 0);

    md_gl_cartoon_t g;
    md_gl_cartoon_init(&g, &sys, alloc);
    ASSERT_GT(g.point.count, 0u);
    md_float3_t* before = md_alloc(alloc, sizeof(md_float3_t) * g.point.count);
    md_float3_t* after  = md_alloc(alloc, sizeof(md_float3_t) * g.point.count);
    md_float3_t* moved  = md_alloc(alloc, sizeof(md_float3_t) * sys.atom.count);
    md_gl_cartoon_place(before, &g, st.xyz, &st.unitcell);

    float A[3][3];
    md_unitcell_A_extract_float(A, &st.unitcell);
    for (size_t i = 0; i < sys.atom.count; ++i) {
        const float n[3] = { (float)(i % 3) - 1.0f, (float)(i * 7 % 3) - 1.0f, (float)(i * 5 % 3) - 1.0f };
        moved[i] = st.xyz[i];
        for (int c = 0; c < 3; ++c) {
            for (int k = 0; k < 3; ++k) moved[i].elem[k] += A[c][k] * n[c];
        }
    }
    md_gl_cartoon_place(after, &g, moved, &st.unitcell);
    float worst = 0.0f;
    for (uint32_t i = 0; i < g.point.count; ++i) {
        const int32_t ref = g.point.ref[i];
        const md_float3_t shift = md_float3_sub(moved[ref], st.xyz[ref]);
        worst = MD_MAX(worst, md_float3_distance(after[i], md_float3_add(before[i], shift)));
    }
    EXPECT_LT(worst, 1.0e-3f);

    md_gl_cartoon_free(&g);
    md_arena_allocator_destroy(alloc);
}

// A system with neither has nothing, which can be used as one that has
UTEST(gl_cartoon, nothing_of_water) {
    md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t st = { .alloc = alloc };
    ASSERT_TRUE(md_gro_system_init_from_file(&sys, &st, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/water.gro"), NULL));
    ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
    md_gl_cartoon_t g;
    md_gl_cartoon_init(&g, &sys, alloc);
    EXPECT_EQ(0u, g.point.count);
    EXPECT_EQ((size_t)0, md_array_size(g.slabs));
    md_gl_cartoon_place(NULL, &g, st.xyz, &st.unitcell);
    md_gl_cartoon_free(&g);
    md_arena_allocator_destroy(alloc);
}

// The nucleic acids of Martini: a band through the BB2 of each nucleotide, and its base with the rings of an ideal base
// (two for a purine) and a stick from the band to it; no sugar. The rings come out where the beads of the frame put
// them: their edges as long as the bonds of a ring, flat, the glycosidic N a corner of them.
UTEST(gl_cartoon, martini_nucleic_acids_have_the_rings_of_ideal_bases) {
    static const char* names[] = { "martini2_dna", "martini2_rna", "martini3_rna" };
    for (size_t n = 0; n < MD_COUNTOF(names); ++n) {
        md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
        md_system_t sys = { .alloc = alloc };
        md_system_state_t st = { .alloc = alloc };
        char path[256];
        snprintf(path, sizeof(path), MD_UNITTEST_DATA_DIR "/martini/%s.gro", names[n]);
        ASSERT_TRUE(md_gro_system_init_from_file(&sys, &st, md_str_from_cstr(path), NULL));
        ASSERT_TRUE(md_system_infer(&sys, &st, NULL));
        const md_nucleic_backbone_data_t* bb = &sys.nucleic_backbone;
        ASSERT_EQ((size_t)2, bb->range.count);

        uint32_t expected_slabs = 0;
        for (size_t s = 0; s < bb->segment.count; ++s) {
            const md_str_t name = md_system_residue_name(&sys, bb->segment.res_idx[s]);
            const bool purine = md_str_contains_char(name, 'A') || md_str_contains_char(name, 'G');
            expected_slabs += purine ? 3 : 2;
        }

        md_gl_cartoon_t g;
        md_gl_cartoon_init(&g, &sys, alloc);
        const uint32_t slab_count = (uint32_t)md_array_size(g.slabs);
        EXPECT_EQ_MSG(expected_slabs, slab_count, names[n]);
        EXPECT_EQ(2u, tube_count(&g.bands));
        EXPECT_EQ(bb->segment.count, md_array_size(g.bands.point));
        EXPECT_EQ(0u, g.point.count - count_spheres(&g, NO_SPHERE));

        // Every point a weighted sum of its atoms: the weights sum to 1
        for (uint32_t i = 0; i < g.point.count; ++i) {
            float sum = 0.0f;
            for (uint32_t j = g.point.offset[i]; j < g.point.offset[i + 1]; ++j) sum += g.point.weight[j];
            EXPECT_NEAR(1.0f, sum, 1e-3f);
        }
        // The band through the BB2, facing the glycosidic N
        for (size_t i = 0; i < md_array_size(g.bands.point); ++i) {
            const uint32_t p = g.bands.point[i].point;
            EXPECT_TRUE(point_has_atom_named(&g, &sys, p, "BB2"));
            ASSERT_LT(g.bands.point[i].to, g.point.count);
            EXPECT_TRUE(is_of_base(&g, &sys, g.bands.point[i].to));
        }

        md_float3_t* xyz = md_alloc(alloc, sizeof(md_float3_t) * g.point.count);
        md_gl_cartoon_place(xyz, &g, st.xyz, &st.unitcell);
        uint32_t sticks = 0;
        float shortest_edge = FLT_MAX, longest_edge = 0.0f, worst_plane = 0.0f, longest_stick = 0.0f;
        for (uint32_t s = 0; s < slab_count; ++s) {
            const uint32_t m = g.slabs[s].count;
            const uint32_t* corner = g.slabs[s].point;
            ASSERT_TRUE(m == 2 || m == 5 || m == 6);
            if (m == 2) {
                // From the band to the glycosidic N, the corner of a ring
                EXPECT_TRUE(is_of_base(&g, &sys, corner[1]));
                longest_stick = MD_MAX(longest_stick, md_float3_distance(xyz[corner[0]], xyz[corner[1]]));
                sticks += 1;
                continue;
            }
            md_float3_t c[6];
            md_float3_t mid = md_float3_zero();
            for (uint32_t k = 0; k < m; ++k) {
                EXPECT_TRUE(is_of_base(&g, &sys, corner[k]));
                c[k] = xyz[corner[k]];
                mid = md_float3_add(mid, md_float3_mul1(c[k], 1.0f / (float)m));
            }
            for (uint32_t k = 0; k < m; ++k) {
                const float d = md_float3_distance(c[k], c[(k + 1) % m]);
                shortest_edge = MD_MIN(shortest_edge, d);
                longest_edge = MD_MAX(longest_edge, d);
            }
            const md_float3_t normal = md_float3_normalize(md_float3_cross(md_float3_sub(c[0], mid), md_float3_sub(c[1], mid)));
            for (uint32_t k = 0; k < m; ++k) worst_plane = MD_MAX(worst_plane, fabsf(md_float3_dot(md_float3_sub(c[k], mid), normal)));
        }
        EXPECT_EQ((uint32_t)bb->segment.count, sticks);
        // The bonds of the rings of the ideal bases are 1.31 to 1.45 long; the purines of Martini 2 flex a little
        EXPECT_GT(shortest_edge, 1.26f);
        EXPECT_LT(longest_edge, 1.50f);
        EXPECT_LT(worst_plane, 0.05f);
        // Within the band and the base: shorter than the longest bond of a Martini nucleotide is drawn (md_gl culls a
        // capsule longer than that as across the periodic boundary)
        EXPECT_LT(longest_stick, 5.0f);

        md_gl_cartoon_free(&g);
        md_arena_allocator_destroy(alloc);
    }
}
