#include "utest.h"

#include <md_gl_mol.h>

// What the elements of a representation pick as, of the ranges it is given. Making the batches takes no GL, only the molecule does:
// this one is made up.

static md_gl_mol_t some_molecule(void) {
    return (md_gl_mol_t){
        .atoms      = { .xyz = { .id = 1 }, .count = 10 },
        .bonds      = { .index = { .count = 12 } },
        .partner_count = 3,
        .circles    = { .count = 1 },
        .ring_count = 2,
    };
}

static const md_gl_batch_t* find_batch(const md_gl_batch_t* batches, size_t count, md_gl_prim_t kind) {
    for (size_t i = 0; i < count; ++i) {
        if (batches[i].kind == kind) return &batches[i];
    }
    return NULL;
}

UTEST(gl_mol, elements_pick_from_their_ranges) {
    md_gl_mol_t mol = some_molecule();
    const md_gl_rep_t rep = {
        .type = MD_GL_REP_BALL_AND_STICK, .ball = 1.0f, .stick = 1.0f, .bond_orders = true,
        .pick = { .atom = {100, 110}, .bond = {110, 119}, .ring = {119, 121} },     // Just enough
    };
    md_gl_batch_t batches[8];
    const size_t count = md_gl_mol_batches(batches, MD_COUNTOF(batches), &mol, &rep);
    const md_gl_batch_t* spheres = find_batch(batches, count, MD_GL_SPHERES);
    const md_gl_batch_t* sticks  = find_batch(batches, count, MD_GL_STICKS);
    const md_gl_batch_t* circles = find_batch(batches, count, MD_GL_CIRCLES);
    ASSERT_TRUE(spheres && sticks && circles);
    EXPECT_EQ(100u, spheres->pick_points);
    EXPECT_EQ(100u, sticks->pick_points);
    EXPECT_EQ(110u, sticks->pick_prims);
    EXPECT_EQ(119u, circles->pick_prims);
}

UTEST(gl_mol, elements_without_room_in_their_range_do_not_pick) {
    md_gl_mol_t mol = some_molecule();
    // None, and each one short
    const md_gl_mol_pick_t picks[] = { {0}, { .atom = {100, 109}, .bond = {110, 118}, .ring = {119, 120} } };
    for (size_t i = 0; i < MD_COUNTOF(picks); ++i) {
        const md_gl_rep_t rep = { .type = MD_GL_REP_BALL_AND_STICK, .ball = 1.0f, .stick = 1.0f, .bond_orders = true, .pick = picks[i] };
        md_gl_batch_t batches[8];
        const size_t count = md_gl_mol_batches(batches, MD_COUNTOF(batches), &mol, &rep);
        EXPECT_EQ(3u, count);
        for (size_t b = 0; b < count; ++b) {
            EXPECT_EQ(UINT32_MAX, batches[b].pick_points);
            EXPECT_EQ(UINT32_MAX, batches[b].pick_prims);
        }
    }
}

UTEST(gl_mol, a_surface_is_spheres_saddles_and_probes) {
    md_gl_mol_t mol = some_molecule();
    const md_gl_ses_t surface = { .probe_radius = 1.4f, .saddle_count = 7, .probe_count = 5 };
    md_gl_rep_t rep = {
        .type = MD_GL_REP_SES, .ses = &surface,
        .pick = { .atom = {100, 110} },
    };
    md_gl_batch_t batches[8];
    size_t count = md_gl_mol_batches(batches, MD_COUNTOF(batches), &mol, &rep);
    ASSERT_EQ(3u, count);
    const md_gl_batch_t* spheres = find_batch(batches, count, MD_GL_SPHERES);
    const md_gl_batch_t* saddles = find_batch(batches, count, MD_GL_SADDLES);
    const md_gl_batch_t* probes  = find_batch(batches, count, MD_GL_PROBES);
    ASSERT_TRUE(spheres && saddles && probes);

    // The atoms as they are, those with a patch of their own. The rest is of all points: it is shown when the atoms are
    EXPECT_EQ(1.0f, spheres->spheres.scale);
    EXPECT_TRUE(spheres->subset == &surface.exposed);
    EXPECT_TRUE(saddles->subset == NULL);
    EXPECT_EQ(7u, saddles->count);
    EXPECT_EQ(5u, probes->count);
    for (size_t i = 0; i < count; ++i) EXPECT_EQ(100u, batches[i].pick_points);

    // Of a part of the molecule
    const md_gl_subset_t part = { .count = 10, .size = 4 };
    rep.subset = &part;
    count = md_gl_mol_batches(batches, MD_COUNTOF(batches), &mol, &rep);
    EXPECT_EQ(3u, count);
    for (size_t i = 0; i < count; ++i) EXPECT_TRUE(batches[i].subset == &part);

    // None was given
    rep.ses = NULL;
    EXPECT_EQ(0u, md_gl_mol_batch_count(&mol, &rep));
}
