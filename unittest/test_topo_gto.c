#include "utest.h"

#include "qm_test_util.h"
#include "test_executor.h"
#ifdef MD_HDF5
#include "vlx_test_util.h"
#endif

#include <md_molden.h>
#include <md_topo.h>

#include <core/md_allocator.h>
#include <core/md_str.h>

#include <math.h>
#include <string.h>

// Certified critical points of a GTO density (md_topo_compute_extremum_graph_gto), driven exactly the way
// a consumer drives it: a QM file is read into a system, and the basis, the total density matrix and the
// geometry come back out of the attribute table. Water, cc-pVDZ, RHF (see test_data/molden/README.md):
// the topology is three nuclear attractors and two O-H bond critical points, nothing else.

typedef struct topo_gto_input_t {
    qm_test_t      t;
    md_gto_basis_t basis;
    double*        density;
    md_gto_dmat_t  dm;          // the density as tiles, every pair kept (qm_test_dmat_from_matrix)
    float          xyz[3 * 3];  // Bohr
} topo_gto_input_t;

static bool topo_gto_load_water(topo_gto_input_t* in) {
    memset(in, 0, sizeof(*in));
    qm_test_init(&in->t, MD_MEGABYTES(16));
    if (!md_molden_system_init_from_file(&in->t.sys, &in->t.state, md_str_from_cstr(MD_UNITTEST_DATA_DIR "/molden/h2o_ccpvdz.molden"), NULL)) return false;
    if (!qm_test_basis(&in->basis, &in->t)) return false;
    size_t dim = 0;
    in->density = qm_test_density(&in->t, MD_STR_LIT("orbital/total/density"), &dim);
    if (!in->density || dim != md_gto_basis_num_ao(&in->basis)) return false;
    double xyz[9] = {0};
    const md_attribute_t* coord = qm_test_attr(&in->t, MD_STR_LIT("qm/atom/coordinate"));   // Angstrom
    if (!coord || md_attribute_extract_f64(xyz, 9, &in->t.sys.attributes, coord, md_attribute_slice_all(), md_unit_none()) != 9) return false;
    for (int i = 0; i < 9; ++i) in->xyz[i] = (float)(xyz[i] * QM_TEST_ANGSTROM_TO_BOHR);
    return qm_test_dmat_from_matrix(&in->dm, &in->basis, in->xyz, 0, in->density, in->t.alloc);
}

static md_topo_gto_desc_t topo_gto_desc(const topo_gto_input_t* in) {
    return (md_topo_gto_desc_t){
        .basis = &in->basis,
        .atom_xyz = in->xyz,
        .dmat = &in->dm,
        .rho_min = 1.0e-4,
        .h_min = 1.0e-4,
        .trace_separatrices = true,
    };
}

static double topo_gto_dist(const md_topo_vert_t* v, const float* p) {
    const double dx = v->x - p[0], dy = v->y - p[1], dz = v->z - p[2];
    return sqrt(dx * dx + dy * dy + dz * dz);
}

UTEST(topo_gto, water_topology_is_certified) {
    topo_gto_input_t in;
    ASSERT_TRUE(topo_gto_load_water(&in));
    md_topo_gto_desc_t desc = topo_gto_desc(&in);
    volatile float progress = -1.0f;
    desc.progress = &progress;

    md_topo_extremum_graph_t graph = { .alloc = in.t.alloc };
    md_topo_gto_info_t info;
    ASSERT_TRUE(md_topo_compute_extremum_graph_gto(&graph, &info, &desc));

    // Every cube was decided: nothing near-degenerate here, so the result is proven complete.
    EXPECT_TRUE(info.complete);
    EXPECT_EQ(1.0f, progress);
    EXPECT_EQ(0u, info.num_unresolved_boxes);
    EXPECT_EQ(1, info.poincare_hopf);
    EXPECT_GT(info.domain_pad, 3.0);

    uint32_t count[MD_TOPO_NUM_TYPES] = {0};
    md_topo_count_vertex_types(count, &graph);
    EXPECT_EQ(3u, count[MD_TOPO_MAXIMUM]);
    EXPECT_EQ(2u, count[MD_TOPO_SPLIT_SADDLE]);
    EXPECT_EQ(0u, count[MD_TOPO_JOIN_SADDLE]);
    EXPECT_EQ(0u, count[MD_TOPO_MINIMUM]);

    // The Hessian at each: the eigenvalues are ascending with signs that give the type, the eigenvectors orthonormal. A
    // copy keeps them.
    ASSERT_TRUE(graph.vertices != NULL);
    for (uint32_t i = 0; i < graph.num_vertices; ++i) {
        const md_topo_vert_t* d = &graph.vertices[i];
        EXPECT_LE(d->hessian_eigenvalues[0], d->hessian_eigenvalues[1]);
        EXPECT_LE(d->hessian_eigenvalues[1], d->hessian_eigenvalues[2]);
        int npos = 0;
        for (int k = 0; k < 3; ++k) npos += d->hessian_eigenvalues[k] > 0.0;
        EXPECT_EQ(graph.types[i] == MD_TOPO_MAXIMUM ? 0 : 1, npos);   // water: maxima and bond CPs only
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
            const double* u = d->hessian_eigenvectors[a];
            const double* w = d->hessian_eigenvectors[b];
            EXPECT_NEAR(a == b ? 1.0 : 0.0, u[0] * w[0] + u[1] * w[1] + u[2] * w[2], 1e-12);
        }
    }
    {
        md_topo_extremum_graph_t copy = { .alloc = in.t.alloc };
        md_topo_extremum_graph_copy(&copy, &graph);
        ASSERT_TRUE(copy.vertices != NULL);
        EXPECT_EQ(0, memcmp(copy.vertices, graph.vertices, sizeof(md_topo_vert_t) * graph.num_vertices));
        md_topo_extremum_graph_free(&copy);
        EXPECT_TRUE(copy.vertices == NULL);
    }

    // Each maximum is a nuclear attractor. A GTO density has no cusp, so attractors are displaced from the
    // nuclei: negligibly for O, by several hundredths of a Bohr for H.
    int max_of_atom[3] = { -1, -1, -1 };
    for (uint32_t i = 0; i < graph.num_vertices; ++i) {
        if (graph.types[i] != MD_TOPO_MAXIMUM) continue;
        int best = -1; double bd = 1e9;
        for (int a = 0; a < 3; ++a) {
            const double d = topo_gto_dist(&graph.vertices[i], in.xyz + 3 * a);
            if (d < bd) { bd = d; best = a; }
        }
        ASSERT_GE(best, 0);
        EXPECT_EQ(-1, max_of_atom[best]);
        max_of_atom[best] = (int)i;
        EXPECT_LT(bd, best == 0 ? 1.0e-3 : 0.15);
    }

    // Each bond critical point lies between O and one H, and its two separatrices (the bond path) end in
    // exactly those two attractors.
    uint32_t bcp_seen = 0;
    for (uint32_t i = 0; i < graph.num_vertices; ++i) {
        if (graph.types[i] != MD_TOPO_SPLIT_SADDLE) continue;
        bcp_seen++;
        EXPECT_GT(graph.vertices[i].value, 0.2);   // a covalent O-H bond, rho_b ~ 0.37
        int ends[2] = { -1, -1 }, n = 0;
        for (uint32_t e = 0; e < graph.num_edges; ++e) {
            if (graph.edges[e].from == i && n < 2) ends[n++] = (int)graph.edges[e].to;
        }
        ASSERT_EQ(2, n);
        const bool o_end = ends[0] == max_of_atom[0] || ends[1] == max_of_atom[0];
        const bool h_end = ends[0] == max_of_atom[1] || ends[1] == max_of_atom[1] || ends[0] == max_of_atom[2] || ends[1] == max_of_atom[2];
        EXPECT_TRUE(o_end);
        EXPECT_TRUE(h_end);
    }
    EXPECT_EQ(2u, bcp_seen);
    EXPECT_EQ(4u, graph.num_edges);

    md_topo_extremum_graph_free(&graph);
    qm_test_free(&in.t);
}

// Same input, same output, bit for bit, whatever the executor: cubes are decided independently and their
// results merged in cube order, with no ordering that depends on scheduling. The shuffled executor runs the
// pieces out of order and hands them thread_idx in turn, so a dependence on either shows here every time.
UTEST(topo_gto, deterministic_across_executors) {
    topo_gto_input_t in;
    ASSERT_TRUE(topo_gto_load_water(&in));
    test_executor_t threads = test_executor_threads(4);
    test_executor_t shuffled = test_executor_shuffled(3);
    md_topo_gto_desc_t da = topo_gto_desc(&in);
    md_topo_gto_desc_t db = topo_gto_desc(&in);
    md_topo_gto_desc_t dc = topo_gto_desc(&in);
    da.executor = NULL;
    db.executor = test_executor(&threads);
    dc.executor = test_executor(&shuffled);

    md_topo_extremum_graph_t a = { .alloc = in.t.alloc };
    md_topo_extremum_graph_t b = { .alloc = in.t.alloc };
    md_topo_extremum_graph_t c = { .alloc = in.t.alloc };
    md_topo_gto_info_t ia, ib, ic;
    ASSERT_TRUE(md_topo_compute_extremum_graph_gto(&a, &ia, &da));
    ASSERT_TRUE(md_topo_compute_extremum_graph_gto(&b, &ib, &db));
    ASSERT_TRUE(md_topo_compute_extremum_graph_gto(&c, &ic, &dc));
    EXPECT_EQ(1u, ia.num_threads);
    EXPECT_EQ(4u, ib.num_threads);
    EXPECT_EQ(3u, ic.num_threads);
    EXPECT_GT((uint32_t)threads.pieces, 0u);
    EXPECT_GT((uint32_t)shuffled.pieces, 0u);
    const md_topo_extremum_graph_t* other[2] = { &b, &c };
    const md_topo_gto_info_t* other_info[2] = { &ib, &ic };
    for (int k = 0; k < 2; ++k) {
        const md_topo_extremum_graph_t* o = other[k];
        ASSERT_EQ(a.num_vertices, o->num_vertices);
        ASSERT_EQ(a.num_edges, o->num_edges);
        EXPECT_EQ(ia.num_box_evals, other_info[k]->num_box_evals);
        EXPECT_EQ(0, memcmp(a.vertices, o->vertices, sizeof(md_topo_vert_t) * a.num_vertices));
        EXPECT_EQ(0, memcmp(a.types, o->types, sizeof(md_topo_critical_point_type_t) * a.num_vertices));
        EXPECT_EQ(0, memcmp(a.edges, o->edges, sizeof(md_topo_edge_t) * a.num_edges));
    }

    md_topo_extremum_graph_free(&c);
    md_topo_extremum_graph_free(&a);
    md_topo_extremum_graph_free(&b);
    qm_test_free(&in.t);
}

// A density threshold above the bond critical points removes them, and only them: what is reported is
// exactly the set of CPs with rho >= rho_min.
UTEST(topo_gto, rho_min_is_respected) {
    topo_gto_input_t in;
    ASSERT_TRUE(topo_gto_load_water(&in));
    md_topo_gto_desc_t desc = topo_gto_desc(&in);
    desc.rho_min = 0.5;
    desc.trace_separatrices = false;

    md_topo_extremum_graph_t graph = { .alloc = in.t.alloc };
    md_topo_gto_info_t info;
    ASSERT_TRUE(md_topo_compute_extremum_graph_gto(&graph, &info, &desc));
    uint32_t count[MD_TOPO_NUM_TYPES] = {0};
    md_topo_count_vertex_types(count, &graph);
    EXPECT_EQ(1u, count[MD_TOPO_MAXIMUM]);     // only the O attractor has rho > 0.5
    EXPECT_EQ(0u, count[MD_TOPO_SPLIT_SADDLE]);
    for (uint32_t i = 0; i < graph.num_vertices; ++i) EXPECT_GE(graph.vertices[i].value, 0.5);

    md_topo_extremum_graph_free(&graph);
    qm_test_free(&in.t);
}

// A cancel flag that is already raised stops the search before any cube is decided: the call reports
// failure, says it was cancelled, and never claims completeness, nor reports the progress of one.
UTEST(topo_gto, cancel) {
    topo_gto_input_t in;
    ASSERT_TRUE(topo_gto_load_water(&in));
    md_topo_gto_desc_t desc = topo_gto_desc(&in);
    volatile int32_t cancel = 1;
    volatile float progress = -1.0f;
    desc.cancel = &cancel;
    desc.progress = &progress;

    md_topo_extremum_graph_t graph = { .alloc = in.t.alloc };
    md_topo_gto_info_t info;
    EXPECT_FALSE(md_topo_compute_extremum_graph_gto(&graph, &info, &desc));
    EXPECT_TRUE(info.cancelled);
    EXPECT_FALSE(info.complete);
    EXPECT_GE(progress, 0.0f);
    EXPECT_LT(progress, 0.1f);

    md_topo_extremum_graph_free(&graph);
    qm_test_free(&in.t);
}

static bool topo_gto_same_graph(const md_topo_extremum_graph_t* a, const md_topo_extremum_graph_t* b) {
    // Same CPs (matched by position: symmetry-equivalent CPs of equal density may be listed in another
    // order) and the same edges between them.
    if (a->num_vertices != b->num_vertices || a->num_edges != b->num_edges || a->num_vertices > 64) return false;
    uint32_t map[64];
    bool used[64] = { false };
    for (uint32_t i = 0; i < a->num_vertices; ++i) {
        double best = 1e9; uint32_t bj = 0;
        for (uint32_t j = 0; j < b->num_vertices; ++j) {
            if (a->types[i] != b->types[j]) continue;
            const double dx = a->vertices[i].x - b->vertices[j].x, dy = a->vertices[i].y - b->vertices[j].y, dz = a->vertices[i].z - b->vertices[j].z;
            const double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < best) { best = d; bj = j; }
        }
        if (best > 1e-5 || used[bj]) return false;
        if (fabs(a->vertices[i].value - b->vertices[bj].value) > 1e-6 * (1.0 + fabs(a->vertices[i].value))) return false;
        used[bj] = true;
        map[i] = bj;
    }
    for (uint32_t e = 0; e < a->num_edges; ++e) {
        bool found = false;
        for (uint32_t f = 0; f < b->num_edges && !found; ++f) found = b->edges[f].from == map[a->edges[e].from] && b->edges[f].to == map[a->edges[e].to];
        if (!found) return false;
    }
    return true;
}

// k waters 'sep' Bohr apart along x, D block-diagonal: an input whose AOs mostly do not meet.
#define TOPO_GTO_CHAIN_MAX 8
typedef struct topo_gto_pair_t {
    md_gto_shell_t shells[256];
    md_gto_basis_t basis;
    float          xyz[9 * TOPO_GTO_CHAIN_MAX];
    double*        D;
    md_gto_dmat_t  dm;          // D as tiles, every pair kept
    size_t         N;
} topo_gto_pair_t;

static bool topo_gto_make_chain(topo_gto_pair_t* p, const topo_gto_input_t* in, int k, float sep, md_allocator_i* alloc) {
    const uint32_t ns = in->basis.num_shells;
    const size_t n = md_gto_basis_num_ao(&in->basis);
    if (k > TOPO_GTO_CHAIN_MAX || k * ns > 256) return false;
    for (int c = 0; c < k; ++c) {
        for (uint32_t s = 0; s < ns; ++s) {
            p->shells[c * ns + s] = in->basis.shells[s];
            p->shells[c * ns + s].atom_idx += 3 * c;
        }
        for (int i = 0; i < 9; ++i) p->xyz[9 * c + i] = in->xyz[i] + (i % 3 == 0 ? sep * c : 0.0f);
    }
    p->basis = (md_gto_basis_t){ .num_shells = k * ns, .num_primitives = in->basis.num_primitives, .shells = p->shells, .alpha = in->basis.alpha, .coeff = in->basis.coeff };
    p->N = k * n;
    p->D = (double*)md_alloc(alloc, sizeof(double) * p->N * p->N);
    memset(p->D, 0, sizeof(double) * p->N * p->N);
    for (int c = 0; c < k; ++c) {
        for (size_t i = 0; i < n; ++i) for (size_t j = 0; j < n; ++j) p->D[(c * n + i) * p->N + c * n + j] = in->density[i * n + j];
    }
    return md_gto_basis_num_ao(&p->basis) == p->N && qm_test_dmat_from_matrix(&p->dm, &p->basis, p->xyz, 0, p->D, alloc);
}

static md_topo_gto_desc_t topo_gto_pair_desc(const topo_gto_input_t* in, const topo_gto_pair_t* p, double rho_min) {
    md_topo_gto_desc_t desc = topo_gto_desc(in);
    desc.basis = &p->basis;
    desc.atom_xyz = p->xyz;
    desc.dmat = &p->dm;
    desc.rho_min = rho_min;
    return desc;
}

// Screening by region: a cube keeps the shells within the local radius, which lies below the far one,
// and is charged the bound of those in between. Two waters beyond each other's far radius: every CP is
// the water's, in place or moved by the separation, and so are the edges.
UTEST(topo_gto, screening_by_region) {
    topo_gto_input_t in;
    ASSERT_TRUE(topo_gto_load_water(&in));
    md_topo_gto_desc_t dw = topo_gto_desc(&in);
    dw.rho_min = 1.0e-3;
    topo_gto_pair_t pair;
    ASSERT_TRUE(topo_gto_make_chain(&pair, &in, 2, 60.0f, in.t.alloc));
    const md_topo_gto_desc_t dp = topo_gto_pair_desc(&in, &pair, 1.0e-3);

    md_topo_extremum_graph_t w = { .alloc = in.t.alloc }, g = { .alloc = in.t.alloc };
    md_topo_gto_info_t iw, ip;
    ASSERT_TRUE(md_topo_compute_extremum_graph_gto(&w, &iw, &dw));
    ASSERT_TRUE(md_topo_compute_extremum_graph_gto(&g, &ip, &dp));
    EXPECT_GT(iw.screening_rung, 0u);
    EXPECT_LT(iw.screening_radius_local, iw.screening_radius_far);
    EXPECT_GT(iw.local_ao_bound, 0u);
    EXPECT_LE(iw.local_ao_bound, (uint32_t)md_gto_basis_num_ao(&in.basis));
    EXPECT_LT(ip.screening_radius_far, 60.0);
    EXPECT_TRUE(ip.complete);
    ASSERT_EQ(2 * w.num_vertices, g.num_vertices);
    EXPECT_EQ(2 * w.num_edges, g.num_edges);
    uint32_t matched = 0;
    for (uint32_t i = 0; i < g.num_vertices; ++i) {
        for (uint32_t j = 0; j < w.num_vertices; ++j) {
            if (g.types[i] != w.types[j]) continue;
            const float shift = g.vertices[i].x > 30.0f ? 60.0f : 0.0f;
            const double dx = g.vertices[i].x - shift - w.vertices[j].x, dy = g.vertices[i].y - w.vertices[j].y, dz = g.vertices[i].z - w.vertices[j].z;
            if (sqrt(dx * dx + dy * dy + dz * dz) < 1e-4) { matched++; break; }
        }
    }
    EXPECT_EQ(g.num_vertices, matched);

    md_topo_extremum_graph_free(&w);
    md_topo_extremum_graph_free(&g);
    md_free(in.t.alloc, pair.D, sizeof(double) * pair.N * pair.N);
    qm_test_free(&in.t);
}

// ------------------------------------------------------------------------------------------ the grid search

#ifdef MD_HDF5
// A VeloxChem result's total density as the search takes it
typedef struct topo_gto_vlx_t {
    vlx_test_t     t;
    md_gto_basis_t basis;
    md_gto_dmat_t  dm;
    float          xyz[3 * 64];
} topo_gto_vlx_t;

static bool topo_gto_load_vlx(topo_gto_vlx_t* in, md_str_t path, md_topo_gto_desc_t* desc) {
    memset(in, 0, sizeof(*in));
    if (!vlx_test_load(&in->t, path, MD_MEGABYTES(64)) || in->t.sys.atom.count > 64) return false;
    if (vlx_test_atom_xyz_bohr(in->xyz, 3 * 64, &in->t) != in->t.sys.atom.count || !qm_test_basis(&in->basis, &in->t)) return false;
    size_t dim = 0;
    const double* D = qm_test_density(&in->t, MD_STR_LIT("orbital/total/density"), &dim);
    if (!D || dim != md_gto_basis_num_ao(&in->basis) || !qm_test_dmat_from_matrix(&in->dm, &in->basis, in->xyz, 0, D, in->t.alloc)) return false;
    *desc = (md_topo_gto_desc_t){ .basis = &in->basis, .atom_xyz = in->xyz, .dmat = &in->dm, .rho_min = 1.0e-4, .trace_separatrices = true };
    return true;
}

// Without a proof, the certified search's critical points and edges: water and an amide (23 CPs, a hydrogen bond critical
// point of 0.3 Bohr from its hydrogen among them), on lattices of several spacings, each another set of points.
UTEST(topo_gto, grid_matches_certified) {
    topo_gto_input_t w;
    ASSERT_TRUE(topo_gto_load_water(&w));
    topo_gto_vlx_t a;
    md_topo_gto_desc_t desc[2] = { topo_gto_desc(&w) };
    ASSERT_TRUE(topo_gto_load_vlx(&a, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/vlx/amide.h5"), &desc[1]));
    test_executor_t threads = test_executor_threads(4);
    for (int m = 0; m < 2; ++m) {
        md_topo_extremum_graph_t c = { .alloc = w.t.alloc }, g = { .alloc = w.t.alloc };
        md_topo_gto_info_t ic, ig;
        desc[m].executor = test_executor(&threads);
        ASSERT_TRUE(md_topo_compute_extremum_graph_gto(&c, &ic, &desc[m]));
        EXPECT_TRUE(ic.complete);
        EXPECT_TRUE(ic.consistent);
        desc[m].search = MD_TOPO_GTO_SEARCH_GRID;
        const double spacing[] = { 0.0, 0.3, 0.37, 0.44 };
        for (int i = 0; i < 4; ++i) {
            volatile float progress = -1.0f;
            desc[m].progress = &progress;
            desc[m].grid_spacing = spacing[i];
            ASSERT_TRUE(md_topo_compute_extremum_graph_gto(&g, &ig, &desc[m]));
            EXPECT_EQ(1.0f, progress);
            EXPECT_FALSE(ig.complete);          // it proves nothing
            EXPECT_TRUE(ig.consistent);
            EXPECT_EQ(0u, ig.num_grid_open);
            EXPECT_EQ(1, ig.poincare_hopf);
            EXPECT_TRUE(topo_gto_same_graph(&c, &g));
            // polished on the density itself: the positions and the Hessians are the certified ones'
            for (uint32_t v = 0; v < g.num_vertices; ++v) {
                double best = 1e9;
                uint32_t at = 0;
                for (uint32_t u = 0; u < c.num_vertices; ++u) {
                    const double d = fabs(g.vertices[v].x - c.vertices[u].x) + fabs(g.vertices[v].y - c.vertices[u].y) + fabs(g.vertices[v].z - c.vertices[u].z);
                    if (d < best) { best = d; at = u; }
                }
                EXPECT_LT(best, 1.0e-9);
                for (int k = 0; k < 3; ++k) {
                    const double e = c.vertices[at].hessian_eigenvalues[k];
                    EXPECT_NEAR(e, g.vertices[v].hessian_eigenvalues[k], 1.0e-5 * (1.0 + fabs(e)));
                }
            }
        }
        md_topo_extremum_graph_free(&c);
        md_topo_extremum_graph_free(&g);
    }
    qm_test_free(&a.t);
    qm_test_free(&w.t);
}

// A molecule with rings (26 atoms; certified: 26 maxima, 27 bond and 2 ring critical points): the same graph bit for bit
// whatever the executor.
UTEST(topo_gto, grid_deterministic_across_executors) {
    topo_gto_vlx_t in;
    md_topo_gto_desc_t desc;
    ASSERT_TRUE(topo_gto_load_vlx(&in, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/vlx/mol.h5"), &desc));
    desc.search = MD_TOPO_GTO_SEARCH_GRID;
    test_executor_t threads = test_executor_threads(4);
    test_executor_t shuffled = test_executor_shuffled(3);
    const md_executor_t* executor[3] = { NULL, test_executor(&threads), test_executor(&shuffled) };
    md_topo_extremum_graph_t g[3] = { { .alloc = in.t.alloc }, { .alloc = in.t.alloc }, { .alloc = in.t.alloc } };
    for (int i = 0; i < 3; ++i) {
        md_topo_gto_info_t info;
        desc.executor = executor[i];
        ASSERT_TRUE(md_topo_compute_extremum_graph_gto(&g[i], &info, &desc));
        EXPECT_TRUE(info.consistent);
        EXPECT_EQ(1, info.poincare_hopf);
        ASSERT_EQ(g[0].num_vertices, g[i].num_vertices);
        ASSERT_EQ(g[0].num_edges, g[i].num_edges);
        EXPECT_EQ(0, memcmp(g[0].vertices, g[i].vertices, sizeof(md_topo_vert_t) * g[0].num_vertices));
        EXPECT_EQ(0, memcmp(g[0].types, g[i].types, sizeof(md_topo_critical_point_type_t) * g[0].num_vertices));
        EXPECT_EQ(0, memcmp(g[0].edges, g[i].edges, sizeof(md_topo_edge_t) * g[0].num_edges));
    }
    uint32_t count[MD_TOPO_NUM_TYPES] = {0};
    md_topo_count_vertex_types(count, &g[0]);
    EXPECT_EQ(26u, count[MD_TOPO_MAXIMUM]);
    EXPECT_EQ(27u, count[MD_TOPO_SPLIT_SADDLE]);
    EXPECT_EQ(2u, count[MD_TOPO_JOIN_SADDLE]);
    EXPECT_EQ(0u, count[MD_TOPO_MINIMUM]);
    EXPECT_EQ(54u, g[0].num_edges);
    for (int i = 0; i < 3; ++i) md_topo_extremum_graph_free(&g[i]);
    qm_test_free(&in.t);
}
#endif  // MD_HDF5

// An executor that stops handing out work at any of the search's loops, from the setup's on: no result, and it says so
typedef struct { int left; } topo_gto_stop_t;

static bool topo_gto_stop_for(void* user, uint32_t count, uint32_t grain, md_range_fn body, void* arg) {
    topo_gto_stop_t* st = (topo_gto_stop_t*)user;
    (void)grain;
    if (st->left-- <= 0) {
        body(arg, 0, count / 2, 0);
        return false;
    }
    body(arg, 0, count, 0);
    return true;
}

UTEST(topo_gto, grid_stopped_by_its_executor) {
    topo_gto_input_t in;
    ASSERT_TRUE(topo_gto_load_water(&in));
    md_topo_gto_desc_t desc = topo_gto_desc(&in);
    desc.search = MD_TOPO_GTO_SEARCH_GRID;
    int loops = 0;
    for (bool done = false; !done && loops < 100; ++loops) {
        topo_gto_stop_t st = { .left = loops };
        const md_executor_t ex = { .parallel_for = topo_gto_stop_for, .user = &st, .num_threads = 1 };
        desc.executor = &ex;
        md_topo_extremum_graph_t graph = { .alloc = in.t.alloc };
        md_topo_gto_info_t info;
        done = md_topo_compute_extremum_graph_gto(&graph, &info, &desc);
        EXPECT_EQ(!done, info.cancelled);
        EXPECT_EQ(done, info.consistent);
        md_topo_extremum_graph_free(&graph);
    }
    EXPECT_GT(loops, 6);        // the setup's two, the lattice, its cells, the candidates, the polishes, ...
    EXPECT_LT(loops, 100);
    qm_test_free(&in.t);
}

// rho_min as the certified search has it, and a raised cancel flag
UTEST(topo_gto, grid_rho_min_and_cancel) {
    topo_gto_input_t in;
    ASSERT_TRUE(topo_gto_load_water(&in));
    md_topo_gto_desc_t desc = topo_gto_desc(&in);
    desc.search = MD_TOPO_GTO_SEARCH_GRID;
    desc.rho_min = 0.5;
    md_topo_extremum_graph_t graph = { .alloc = in.t.alloc };
    md_topo_gto_info_t info;
    ASSERT_TRUE(md_topo_compute_extremum_graph_gto(&graph, &info, &desc));
    ASSERT_EQ(1u, graph.num_vertices);          // only the O attractor has rho > 0.5
    EXPECT_EQ(MD_TOPO_MAXIMUM, graph.types[0]);
    volatile int32_t cancel = 1;
    desc.cancel = &cancel;
    EXPECT_FALSE(md_topo_compute_extremum_graph_gto(&graph, &info, &desc));
    EXPECT_TRUE(info.cancelled);
    EXPECT_FALSE(info.consistent);
    md_topo_extremum_graph_free(&graph);
    qm_test_free(&in.t);
}

#if MD_ENABLE_GPU
#include <core/md_gpu.h>

// The GPU sweep (fp32 with rounding margins; roots polished in double on the CPU) reaches the same
// certified topology as the CPU reference, and is itself deterministic. The separatrices are traced on the
// GPU in fp32 (trace_main): on water they end where the CPU's do.
UTEST(topo_gto, gpu_matches_cpu) {
    md_gpu_device_t dev = md_gpu_device_create(&(md_gpu_device_desc_t){ .label = "topo_gto unittest" });
    if (!dev) UTEST_SKIP("no GPU device");
    md_gpu_stream_t stream = md_gpu_stream_default(dev, MD_GPU_STREAM_COMPUTE);

    topo_gto_input_t in;
    ASSERT_TRUE(topo_gto_load_water(&in));
    md_topo_gto_desc_t desc = topo_gto_desc(&in);
    desc.rho_min = 1.0e-3;      // the same 5 CPs in a smaller domain: quick on software Vulkan too
    volatile float progress = -1.0f;
    desc.progress = &progress;

    md_topo_extremum_graph_t cpu = { .alloc = in.t.alloc }, gpu = { .alloc = in.t.alloc }, gpu2 = { .alloc = in.t.alloc };
    md_topo_gto_info_t ic, ig, ig2;
    ASSERT_TRUE(md_topo_compute_extremum_graph_gto(&cpu, &ic, &desc));
    ASSERT_TRUE(md_topo_compute_extremum_graph_gto_gpu(&gpu, &ig, &desc, stream));
    EXPECT_EQ(1.0f, progress);
    EXPECT_TRUE(ig.used_gpu);
    EXPECT_TRUE(ig.complete);
    EXPECT_GT(ig.num_gpu_box_evals, 0u);
    EXPECT_EQ(1, ig.poincare_hopf);
    EXPECT_TRUE(ig.separatrices_on_gpu);
    EXPECT_EQ(4u, ig.num_separatrix_paths);
    EXPECT_EQ(0u, ig.num_separatrix_cpu_paths);
    EXPECT_EQ(ig.num_separatrix_evals, ig.num_separatrix_evals_gpu);
    EXPECT_TRUE(topo_gto_same_graph(&cpu, &gpu));

    ASSERT_TRUE(md_topo_compute_extremum_graph_gto_gpu(&gpu2, &ig2, &desc, stream));
    EXPECT_EQ(ig.num_box_evals, ig2.num_box_evals);
    ASSERT_EQ(gpu.num_vertices, gpu2.num_vertices);
    ASSERT_EQ(gpu.num_edges, gpu2.num_edges);
    EXPECT_EQ(0, memcmp(gpu.vertices, gpu2.vertices, sizeof(md_topo_vert_t) * gpu.num_vertices));
    EXPECT_EQ(0, memcmp(gpu.edges, gpu2.edges, sizeof(md_topo_edge_t) * gpu.num_edges));

    md_topo_extremum_graph_free(&cpu);
    md_topo_extremum_graph_free(&gpu);
    md_topo_extremum_graph_free(&gpu2);
    qm_test_free(&in.t);
    md_topo_gpu_shutdown();      // releases the kernel before its device
    md_gpu_device_destroy(dev);
}

// D on the device as the density's tiles (md_gto_gpu_dmat), uploaded by the run or given (desc.gpu_dmat): eight
// waters 60 Bohr apart in a row with a block-diagonal D, its tiles at 1e-6, margin 1 (viamd's), which drop the pairs
// across them: at most half the dense size. The same graph as the CPU's either way, and the given tiles read in place
// (no density bytes of the run's own). (rho_min 1e-2 keeps the domain small; every CP of water lies far above it.)
UTEST(topo_gto, gpu_density_tiles) {
    md_gpu_device_t dev = md_gpu_device_create(&(md_gpu_device_desc_t){ .label = "topo_gto unittest" });
    if (!dev) UTEST_SKIP("no GPU device");
    md_gpu_stream_t stream = md_gpu_stream_default(dev, MD_GPU_STREAM_COMPUTE);

    topo_gto_input_t in;
    ASSERT_TRUE(topo_gto_load_water(&in));
    topo_gto_pair_t pair;
    ASSERT_TRUE(topo_gto_make_chain(&pair, &in, 8, 60.0f, in.t.alloc));
    const size_t N = pair.N;
    md_gto_dmat_t cut;
    ASSERT_TRUE(qm_test_dmat_from_matrix_at(&cut, &pair.basis, pair.xyz, 0, pair.D, 1.0e-6, 1.0, in.t.alloc));
    md_topo_gto_desc_t desc = topo_gto_pair_desc(&in, &pair, 1.0e-2);
    desc.dmat = &cut;

    md_topo_extremum_graph_t c = { .alloc = in.t.alloc }, g = { .alloc = in.t.alloc }, g2 = { .alloc = in.t.alloc };
    md_topo_gto_info_t ic, ig, ig2;
    ASSERT_TRUE(md_topo_compute_extremum_graph_gto(&c, &ic, &desc));
    ASSERT_TRUE(md_topo_compute_extremum_graph_gto_gpu(&g, &ig, &desc, stream));
    EXPECT_TRUE(ig.used_gpu);
    EXPECT_TRUE(ig.complete);
    EXPECT_GT(ig.gpu_density_bytes, 0u);
    EXPECT_LE(2 * ig.gpu_density_bytes, sizeof(float) * N * N);   // tiles, not the dense matrix
    uint32_t count[MD_TOPO_NUM_TYPES] = {0};
    md_topo_count_vertex_types(count, &g);
    EXPECT_EQ(24u, count[MD_TOPO_MAXIMUM]);
    EXPECT_EQ(16u, count[MD_TOPO_SPLIT_SADDLE]);
    EXPECT_TRUE(topo_gto_same_graph(&c, &g));

    // given: read in place, the same graph bit for bit
    desc.gpu_dmat = md_gto_gpu_dmat_upload(stream, &cut);
    ASSERT_TRUE(desc.gpu_dmat != NULL);
    ASSERT_TRUE(md_topo_compute_extremum_graph_gto_gpu(&g2, &ig2, &desc, stream));
    EXPECT_TRUE(ig2.used_gpu);
    EXPECT_EQ(0u, ig2.gpu_density_bytes);
    ASSERT_EQ(g.num_vertices, g2.num_vertices);
    ASSERT_EQ(g.num_edges, g2.num_edges);
    EXPECT_EQ(0, memcmp(g.vertices, g2.vertices, sizeof(md_topo_vert_t) * g.num_vertices));
    EXPECT_EQ(0, memcmp(g.edges, g2.edges, sizeof(md_topo_edge_t) * g.num_edges));
    md_gto_gpu_dmat_destroy(stream, desc.gpu_dmat);

    md_topo_extremum_graph_free(&c);
    md_topo_extremum_graph_free(&g);
    md_topo_extremum_graph_free(&g2);
    md_gto_dmat_free(&cut);
    md_free(in.t.alloc, pair.D, sizeof(double) * N * N);
    qm_test_free(&in.t);
    md_topo_gpu_shutdown();
    md_gpu_device_destroy(dev);
}

#ifdef MD_HDF5
// The grid search with its lattice evaluated on the GPU: the CPU's graph
UTEST(topo_gto, grid_gpu_matches_cpu) {
    md_gpu_device_t dev = md_gpu_device_create(&(md_gpu_device_desc_t){ .label = "topo_gto unittest" });
    if (!dev) UTEST_SKIP("no GPU device");
    md_gpu_stream_t stream = md_gpu_stream_default(dev, MD_GPU_STREAM_COMPUTE);
    md_gto_gpu_initialize(dev);

    topo_gto_vlx_t in;
    md_topo_gto_desc_t desc;
    ASSERT_TRUE(topo_gto_load_vlx(&in, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/vlx/amide.h5"), &desc));
    desc.search = MD_TOPO_GTO_SEARCH_GRID;
    volatile float progress = -1.0f;
    desc.progress = &progress;
    md_topo_extremum_graph_t c = { .alloc = in.t.alloc }, g = { .alloc = in.t.alloc };
    md_topo_gto_info_t ic, ig;
    ASSERT_TRUE(md_topo_compute_extremum_graph_gto(&c, &ic, &desc));
    EXPECT_FALSE(ic.used_gpu);
    ASSERT_TRUE(md_topo_compute_extremum_graph_gto_gpu(&g, &ig, &desc, stream));
    EXPECT_TRUE(ig.used_gpu);
    EXPECT_EQ(1.0f, progress);
    EXPECT_TRUE(ig.consistent);
    EXPECT_EQ(23u, g.num_vertices);
    EXPECT_TRUE(topo_gto_same_graph(&c, &g));

    md_topo_extremum_graph_free(&c);
    md_topo_extremum_graph_free(&g);
    qm_test_free(&in.t);
    md_gto_gpu_shutdown();
    md_gpu_device_destroy(dev);
}
#endif  // MD_HDF5
#endif
