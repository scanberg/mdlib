#include "utest.h"
#include "test_mesh.h"

#include <core/md_mesh_lod.h>
#include <core/md_allocator.h>

#include <float.h>
#include <stdio.h>
#include <string.h>

static int edge_cmp(const void* a, const void* b) {
    const uint64_t x = *(const uint64_t*)a, y = *(const uint64_t*)b;
    return x < y ? -1 : x > y;
}

/* Edges of the triangles (n indices) without exactly one other running the other way: 0 for a closed surface */
static uint32_t open_edges(const uint32_t* t, size_t n) {
    uint64_t *e = malloc(n * 8 + 8), *r = malloc(n * 8 + 8);
    for (size_t i = 0; i < n; ++i) {
        const uint32_t a = t[i], b = t[i % 3 == 2 ? i - 2 : i + 1];
        e[i] = (uint64_t)a << 32 | b;
        r[i] = (uint64_t)b << 32 | a;
    }
    qsort(e, n, 8, edge_cmp);
    qsort(r, n, 8, edge_cmp);
    uint32_t bad = 0;
    for (size_t i = 0; i < n; ++i) bad += e[i] != r[i] || (i && e[i] == e[i - 1]);
    free(e); free(r);
    return bad;
}

/* The volume the triangles enclose (signed): that of one sheet, if each place is drawn at one level */
static double volume(const uint32_t* t, size_t n, const float* p) {
    double v = 0;
    for (size_t i = 0; i < n; i += 3) {
        const float *a = p + 3 * t[i], *b = p + 3 * t[i + 1], *c = p + 3 * t[i + 2];
        v += a[0] * (b[1] * (double)c[2] - b[2] * (double)c[1]) + a[1] * (b[2] * (double)c[0] - b[0] * (double)c[2]) + a[2] * (b[0] * (double)c[1] - b[1] * (double)c[0]);
    }
    return v / 6.0;
}

static size_t cut_of(uint32_t* out, uint32_t* levels, const md_mesh_lod_t* l, const md_mesh_lod_view_t* v, float px) {
    size_t n = 0;
    *levels = 0;
    for (uint32_t c = 0; c < l->cluster_count; ++c) {
        if (!md_mesh_lod_in_cut(&l->cut[c], v, px)) continue;
        const uint32_t b = l->cluster_offset[c], e = l->cluster_offset[c + 1];
        memcpy(out + n, l->index + 3 * b, (size_t)(e - b) * 12);
        n += 3 * (size_t)(e - b);
        *levels |= 1u << l->cut[c].level;
    }
    return n;
}

/* Whatever the view, the cut is one closed surface, of fewer triangles the farther it is; the finest is the mesh */
UTEST(mesh_lod, cuts_are_closed) {
    test_mesh_t m = test_mesh_make(384, 192);
    md_mesh_lod_t l;
    ASSERT_TRUE(md_mesh_lod_build(&l, &(md_mesh_lod_desc_t){ .position = m.pos, .vertex_count = m.nv, .index = m.idx, .index_count = m.ni,
                                                             .normal = m.nrm, .value = m.val }, md_get_heap_allocator()));
    printf("    %u triangles: %u in %u clusters, %u groups, %u levels\n", m.ni / 3, l.triangle_count, l.cluster_count, l.group_count, l.level_count);
    EXPECT_GT(l.level_count, 5u);
    EXPECT_EQ(l.cluster_offset[0], 0u);
    EXPECT_EQ(l.cluster_offset[l.cluster_count], l.triangle_count);
    uint32_t fine = 0;
    for (uint32_t c = 0; c < l.cluster_count; ++c) {
        const uint32_t n = l.cluster_offset[c + 1] - l.cluster_offset[c];
        ASSERT_TRUE(n >= 1 && n <= MD_MESH_LOD_CLUSTER);
        ASSERT_TRUE(l.cut[c].fine_error <= l.cut[c].coarse_error);
        if (l.cut[c].level == 0) { fine += n; ASSERT_TRUE(l.cut[c].fine_error == 0.0f); }
    }
    EXPECT_EQ(fine, m.ni / 3);
    for (uint32_t i = 0; i < 3 * l.triangle_count; ++i) ASSERT_TRUE(l.index[i] < m.nv);

    const double v0 = volume(m.idx, m.ni, m.pos);
    uint32_t* t = malloc((size_t)l.triangle_count * 12);
    uint32_t mixed = 0, levels;
    size_t last = m.ni;
    for (int k = 0; k < 48; ++k) {
        /* from inside its hole to far off, at a turning angle; some orthographic */
        const double d = k < 8 ? 0.2 * k : 3.0 * pow(1.12, k - 8), a = 0.7 * k;
        md_mesh_lod_view_t v = { .eye = { (float)(d * cos(a)), (float)(d * sin(a)), (float)(0.4 * d) }, .scale = 1200.0f, .znear = 0.01f };
        if (k % 6 == 5) { v.ortho = true; v.scale = 600.0f / (float)(k + 1); }
        const size_t n = cut_of(t, &levels, &l, &v, 1.0f);
        ASSERT_TRUE(n > 0);
        EXPECT_EQ(open_edges(t, n), 0u);
        EXPECT_LT(fabs(volume(t, n, m.pos) / v0 - 1.0), 0.05);
        if (levels & (levels - 1)) mixed++;
        if (k == 47) last = n;
    }
    printf("    %u of 48 views mix levels; %zu triangles from the farthest\n", mixed, last / 3);
    EXPECT_GT(mixed, 20u);
    EXPECT_LT(last, (size_t)m.ni / 20);

    /* no error allowed: the mesh itself */
    const size_t n = cut_of(t, &levels, &l, &(md_mesh_lod_view_t){ .scale = 1000.0f, .ortho = true }, 0.0f);
    EXPECT_EQ(n, (size_t)m.ni);
    EXPECT_EQ(levels, 1u);
    free(t);
    md_mesh_lod_free(&l);
    test_mesh_free(&m);
}

/* Built again, bit for bit the same; a mesh of one cluster; refused what is no mesh */
UTEST(mesh_lod, deterministic_and_small) {
    test_mesh_t m = test_mesh_make(96, 48);
    md_mesh_lod_desc_t d = { .position = m.pos, .vertex_count = m.nv, .index = m.idx, .index_count = m.ni, .value = m.val };
    md_mesh_lod_t a, b;
    ASSERT_TRUE(md_mesh_lod_build(&a, &d, md_get_heap_allocator()) && md_mesh_lod_build(&b, &d, md_get_heap_allocator()));
    ASSERT_EQ(a.cluster_count, b.cluster_count);
    ASSERT_EQ(a.triangle_count, b.triangle_count);
    EXPECT_EQ(0, memcmp(a.index, b.index, (size_t)a.triangle_count * 12));
    EXPECT_EQ(0, memcmp(a.cut, b.cut, a.cluster_count * sizeof(md_mesh_lod_cut_t)));
    md_mesh_lod_free(&a); md_mesh_lod_free(&b);

    d.index_count = 3;
    ASSERT_TRUE(md_mesh_lod_build(&a, &d, md_get_heap_allocator()));
    EXPECT_EQ(a.cluster_count, 1u);
    EXPECT_EQ(a.triangle_count, 1u);
    EXPECT_TRUE(a.cut[0].coarse_error == FLT_MAX);
    md_mesh_lod_free(&a);

    d.index_count = 0;
    EXPECT_FALSE(md_mesh_lod_build(&a, &d, md_get_heap_allocator()));
    uint32_t past[3] = { 0, 1, m.nv };
    d.index = past; d.index_count = 3;
    EXPECT_FALSE(md_mesh_lod_build(&a, &d, md_get_heap_allocator()));
    test_mesh_free(&m);
}
