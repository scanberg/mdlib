#pragma once
#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#if MD_ENABLE_GPU
#include <core/md_gpu.h>
#endif

struct md_grid_t;
struct md_allocator_i;

// Topology analysis for scalar fields
// Constructs extremum graphs using Morse-Smale complex decomposition

#define MD_TOPO_NUM_TYPES 5

// Critical point types
typedef enum md_topo_critical_point_type_t {
    MD_TOPO_UNDEFINED = 0,      // Sentinel value (should not appear in extremum graph)
    MD_TOPO_MAXIMUM = 1,
    MD_TOPO_SPLIT_SADDLE = 2,
    MD_TOPO_MINIMUM = 3,
    MD_TOPO_JOIN_SADDLE = 4,
} md_topo_critical_point_type_t;

static inline const char* md_topo_critical_point_type_str(int type) {
    static const char* table[] = {
        "Undefined",
        "Maximum",
        "Split Saddle",
        "Minimum",
        "Join Saddle"
    };
    return (type >= 0 && type <= (int)MD_TOPO_JOIN_SADDLE) ? table[type] : table[MD_TOPO_UNDEFINED];
}

// Edge in the Morse-Smale complex
// Edges connect critical points along integral lines:
// - Maxima -> Split saddles (descending 1-manifolds)
// - Split saddles -> Minima (descending 2-manifolds)
// - Minima -> Join saddles (ascending 1-manifolds)
// - Join saddles -> Maxima (ascending 2-manifolds)
typedef struct md_topo_edge_t {
    uint32_t from;  // Source vertex index
    uint32_t to;    // Target vertex index
} md_topo_edge_t;

typedef struct md_topo_vert_t {
    float x, y, z; // World-space position
    float value;   // Scalar field value at the vertex
} md_topo_vert_t;

// A vertex in double, where its producer has it (the GTO search): the position and value the float vertex
// is rounded from, and the Hessian of the field there.
typedef struct md_topo_vert_f64_t {
    double x, y, z;
    double value;
    double hessian_eigenvalues[3];      // ascending
    double hessian_eigenvectors[3][3];  // [k]: the unit eigenvector of hessian_eigenvalues[k]
} md_topo_vert_f64_t;

// Result structure containing the Morse-Smale complex.
// vertices[i] holds position + scalar value; types[i] holds the critical-point type.
// Edge indices (from, to) are indices into the vertices/types arrays.
typedef struct md_topo_extremum_graph_t {
    md_topo_vert_t*                vertices;    // [num_vertices] position + value
    md_topo_critical_point_type_t* types;       // [num_vertices] per-vertex type
    uint32_t                       num_vertices;

    md_topo_edge_t*                edges;       // [num_edges]
    uint32_t                       num_edges;

    struct md_allocator_i*         alloc;

    // [num_vertices] or NULL: the vertices in double with the Hessian there, from a producer that has them
    // (md_topo_compute_extremum_graph_gto*). md_topo_extremum_graph_copy carries them, md_topo_simplify does not.
    md_topo_vert_f64_t*            vertices_f64;
} md_topo_extremum_graph_t;

#ifdef __cplusplus
extern "C" {
#endif

#if MD_ENABLE_GPU

void md_topo_gpu_initialize(md_gpu_device_t device);
void md_topo_gpu_shutdown(void);

// Persistent context for GPU topology computation.
// Create once per volume size; reuse across multiple computations.
// All scratch and result buffers are pre-allocated at create time.
typedef struct md_topo_gpu_context md_topo_gpu_context_t;

// Allocate a context sized for a dim_x × dim_y × dim_z volume.
// Result buffers are pre-allocated to a worst-case vertex/edge capacity.
// Returns NULL on failure.
md_topo_gpu_context_t* md_topo_gpu_context_create(md_gpu_device_t device, uint32_t dim_x, uint32_t dim_y, uint32_t dim_z);

// Release all GPU resources owned by the context.
void md_topo_gpu_context_destroy(md_topo_gpu_context_t* context);

// Issue the full topology pipeline into `stream`:
//   bidirectional manifold → path compression → critical-point detection
//   → compaction → vertex/edge extraction → copies into host-readable memory.
// Everything is ordered by the stream, so no barriers or resource declarations
// are needed. `volume` must have MD_GPU_TEX_STORAGE usage; mip 0 is read.
// Wait for the stream (md_gpu_stream_sync, or a recorded sync) before calling
// md_topo_gpu_context_extract.
void md_topo_gpu_record(md_gpu_stream_t stream, md_topo_gpu_context_t* context,
    md_gpu_texture_t volume, const struct md_grid_t* grid, float scalar_threshold);

// Call once the work issued by md_topo_gpu_record has completed.
// Reads the host-readable results into out_graph (vertices, types, edges).
// Returns false if zero critical points were found (out_graph left unchanged).
bool md_topo_gpu_context_extract(md_topo_extremum_graph_t* out_graph, md_topo_gpu_context_t* context);

#endif

// ---------------------------------------------------------------------------
// Certified critical points of a GTO electron density (CPU reference)
// ---------------------------------------------------------------------------
// Grid-free alternative to the volume based extraction above. Works directly on
//     rho(r) = sum_{mu,nu} D_{mu nu} phi_mu(r) phi_nu(r)
// and PROVES, cube by cube, that a region holds no critical point or exactly one (Krawczyk on the cube
// grown 1.5x; its type is proven with it). Every non-degenerate critical point with rho >= rho_min is found;
// near-degenerate topology that cannot be resolved down to h_min is reported, never guessed.
// Newton polishes each certified CP until its step is below 1e-13 Bohr, on the field screened as the search
// screens it (what is left out adds at most ~1e-12 to the gradient: weak CPs, whose Hessian eigenvalues are
// small, are placed to within about that over the smallest eigenvalue).
// Vertices are in Bohr, rounded to float; vertices_f64 holds them as polished, in double, with the Hessian
// of rho there. Types follow md_topo_critical_point_type_t (SPLIT_SADDLE = bond CP (3,-1), JOIN_SADDLE =
// ring CP (3,+1), MINIMUM = cage CP (3,+3)). Edges run from a saddle to the extremum its separatrix ends in
// (bond paths for BCPs, RCP attractor paths for RCPs), as in the volume pipeline; the separatrices are
// integrated numerically, outside the certificate.
// out_graph->alloc must be set (as for md_topo_simplify).
// Parallel through the caller's executor, and deterministic: the output is bit-identical for any executor and
// thread count. Blocking; run it from a worker thread for interactive use and cancel through 'cancel', or through
// the executor (returns false, info.cancelled).

struct md_gto_basis_t;
struct md_gto_dmat_t;
struct md_executor_t;

// How the critical points are found
typedef enum md_topo_gto_search_t {
    // A sweep of an octree over the whole domain which certifies every cube to hold none or exactly one: with
    // info.complete, all of them, proven.
    MD_TOPO_GTO_SEARCH_CERTIFIED = 0,
    // From rho and its gradient on a lattice, then Newton on the density itself in double: for a small part of the certified
    // sweep's work the same critical points, to 1e-11 Bohr, on every all-electron molecule compared (45, of 2 to 72 atoms,
    // on 40 lattices each), but no proof. info.consistent is its check. Inside the core of an atom with a pseudopotential
    // the valence density has shells where it is all but stationary; neither search resolves the points there.
    MD_TOPO_GTO_SEARCH_GRID,
} md_topo_gto_search_t;

// The grid search, to tell builds apart in measurements
#define MD_TOPO_GTO_GRID_REVISION "grid search r1 (lattice 0.4 Bohr in blocks of 8^3, AOs to 1e-5, one product a block; Newton in groups of up to 8; a check by place)"

typedef struct md_topo_gto_desc_t {
    md_topo_gto_search_t search;
    double        grid_spacing;          // MD_TOPO_GTO_SEARCH_GRID: of the lattice (0 -> 0.4 Bohr)
    const struct md_gto_basis_t* basis;  // Cartesian basis, md_gto conventions
    const float*  atom_xyz;              // atom positions in Bohr, indexed by shell.atom_idx
    size_t        atom_xyz_stride;       // bytes between positions, 0 = packed float[3]
    const struct md_gto_dmat_t* dmat;    // D: the density's tiles over the basis (md_gto_dmat.h). The search certifies the
                                         // critical points of the density they hold; at viamd's cutoff (1e-6, margin 1)
                                         // a 1152 atom protein's are those of its whole matrix to 1e-11 Bohr
                                         // (md_benchmark topo --tiles)
    struct md_gto_gpu_dmat* gpu_dmat;    // GPU sweep, optional: the same tiles on the device (md_gto_gpu_dmat_upload of dmat),
                                         // read in place, so that the density is in device memory once; complete on the
                                         // stream the search is given, unchanged until it returns. NULL: uploaded for the run
    double        rho_min;               // only critical points with rho >= rho_min are sought (0 -> 1e-4)
    double        h_min;                 // smallest cube half-width before a cube is reported unresolved (0 -> 1e-4 Bohr)
    double        h_root;                // root cube half-width (0 -> 1 Bohr)
    bool          trace_separatrices;    // trace separatrices to produce the graph edges
    const struct md_executor_t* executor; // what its loops run on (md_executor.h); NULL: on the calling thread
    volatile int32_t* cancel;            // optional: set non-zero from another thread to stop early
    volatile float*   progress;          // optional: how far the search is, 0 to 1, for a progress display. An
                                         // estimate (the sweep's work is known only as it unfolds) that never
                                         // goes back; 1 once the search has completed
    bool          profile_gpu_kernels;   // GPU sweep only: wait for each kernel and time it (ms_gpu_*); slower, for benchmarks
} md_topo_gto_desc_t;

// A diagnostic for a group of adjacent unresolved cubes, not part of the certificate.
typedef struct md_topo_gto_cluster_t {
    float    lo[3], hi[3];               // the box the degree is taken on (Bohr): the group's cubes' bounds, grown
                                         // by the largest cube's half-width. It can hold certified CPs too
    uint32_t num_boxes;
    int32_t  degree;                     // degree of grad rho on the box's boundary, estimated from grad rho / |grad rho|
                                         // sampled on a 32 x 32 grid per face. When the sampling resolves it, it is the
                                         // sum of sign(det H) over the CPs inside (max -1, BCP +1, RCP -1, CCP +1)
    float    degree_residual;            // distance of the estimate from the nearest integer
    float    min_boundary_grad;          // smallest |grad rho| seen on the boundary
} md_topo_gto_cluster_t;

#define MD_TOPO_GTO_MAX_CLUSTERS 32

typedef struct md_topo_gto_info_t {
    uint64_t num_box_evals;
    uint64_t num_inflated_evals;         // cubes Krawczyk was tried on (on the cube grown 1.5x)
    uint32_t num_levels;
    uint32_t num_threads;
    uint32_t num_unresolved_boxes;
    uint32_t num_clusters;
    bool     clusters_truncated;
    bool     cancelled;                  // stopped through desc->cancel; the graph holds what was certified so far
    bool     complete;                   // true: no unresolved cubes, the graph holds every CP with rho >= rho_min
    bool     consistent;                 // as complete; for the grid search, which proves nothing: num_grid_open is 0
    int32_t  poincare_hopf;              // n_max - n_bcp + n_rcp - n_ccp: with all of them the Euler characteristic of
                                         // {rho >= rho_min}, 1 for a molecule without cavities and one more for each cavity
    double   domain_pad;                 // derived padding (Bohr) around the atoms outside which rho < rho_min
    uint32_t local_ao_bound;             // no cube, batch or point has more local AOs (shells that can meet)
    // Screening: shells within the local radius of a cube or batch are evaluated; those between it and the
    // far radius are left out and their bound charged to that region; beyond the far radius, to all at once.
    uint32_t screening_rung;             // local radius where the AO tails reach tau 10^(rung/2) (0: the far radius)
    double   screening_radius_local;     // the most diffuse shell's local and far radius (Bohr)
    double   screening_radius_far;
    double   screening_tail_sampled;     // the largest Hessian tail sampled when the rung was chosen
    double   screening_tail_max;         // the largest Hessian tail charged to a GPU batch (rounded up)
    double   screening_aos_local;        // local AOs at an atom with the local radius, and with the far one (averages)
    double   screening_aos_far;
    md_topo_gto_cluster_t clusters[MD_TOPO_GTO_MAX_CLUSTERS];
    // GPU sweep only (md_topo_compute_extremum_graph_gto_gpu)
    bool     used_gpu;                   // the octree sweep ran on the GPU
    uint64_t num_gpu_box_evals;          // cubes decided (or handed over) by the GPU; included in num_box_evals
    uint32_t num_escalated_boxes;        // cubes fp32 could not decide, finished on the CPU with their subtree
    uint32_t num_gpu_dispatches;
    uint64_t gpu_density_bytes;          // D on the device that the run made: the density's tiles uploaded (md_gto_gpu_dmat),
                                         // 0 when they were given (desc.gpu_dmat)
    // Wall-clock milliseconds per phase. ms_sweep is the whole octree sweep; the three after it are parts of it.
    double   ms_setup;                   // tables, screening radii, domain
    double   ms_sweep;
    double   ms_sweep_gpu_wait;          // waiting for GPU dispatches and readbacks
    double   ms_sweep_polish;            // Newton polish of the roots the GPU certified (host)
    double   ms_sweep_cpu;               // CPU levels: the escalated subtrees, or the whole sweep without a GPU
    double   ms_sweep_host_launch;       // GPU sweep, host: forming, uploading and launching chunks
    double   ms_sweep_host_outcomes;     // GPU sweep, host: reading outcomes, forming and screening the child batches
    double   ms_separatrices;
    uint32_t num_separatrix_paths;       // traced (two per saddle whose target type exists)
    uint32_t num_separatrix_open;        // of them, ending at rho_min or the length cap rather than at a CP
    uint64_t num_separatrix_evals;       // point evaluations (rho, grad rho) over all paths
    uint32_t max_separatrix_evals;       // the most for one path
    double   separatrix_mean_local_aos;  // CPU paths: local AOs per point evaluation, on average (the cost is ~ its square)
    double   separatrix_mean_block_aos;  // CPU paths, large D: AOs of the cached block per evaluation (0: no block, D read directly)
    bool     separatrices_on_gpu;        // traced on the GPU in fp32 (GPU search; else, or if the GPU failed, on the CPU)
    uint32_t num_separatrix_cpu_paths;   // of them, traced on the CPU after all (a local AO list beyond the GPU's scratch)
    uint64_t num_separatrix_evals_gpu;   // part of num_separatrix_evals
    uint32_t num_separatrix_dispatches;
    double   ms_separatrix_gpu_ended[3];  // GPU tracing: time until 50%, 90%, 99% of its paths had ended (the rest is
                                         // the longest paths' serial evaluations)
    double   ms_clusters;
    // Per GPU kernel, with desc.profile_gpu_kernels (part of ms_sweep_gpu_wait): AO values and remainders,
    // the D products, the dot products and AO sums, the tests.
    double   ms_gpu_ao;
    double   ms_gpu_gemm;
    double   ms_gpu_epilogue;
    double   ms_gpu_decide;
    uint64_t num_children_skipped;       // children of split cubes excluded by their parent's expansion, never evaluated
    uint64_t num_gpu_batches;            // batches of 8 sibling cubes the GPU evaluated
    uint64_t num_gpu_rows;               // their local AOs, summed (rows / batches = mean local AO count)
    double   gpu_gemm_flop;              // arithmetic issued by the D-product kernel, padding included
    // Grid search only (MD_TOPO_GTO_SEARCH_GRID; its time is ms_sweep too, of which the ms_grid* are the parts)
    uint32_t num_grid_refined;           // places where the indices of the CPs found and of the lattice's own zeros of the
                                         // gradient did not add up to the same, searched again on a lattice of half the
                                         // spacing; and those where they still do not
    uint32_t num_grid_open;
    double   grid_spacing;
    uint64_t num_grid_points;
    uint64_t num_grid_seeds;             // starts on the interpolant, and of those and the nuclei on the density itself
    uint64_t num_grid_starts;
    uint64_t num_grid_point_evals;       // of the density in double (with its gradient and Hessian)
    double   ms_grid;                    // rho and grad rho on the lattice
    double   ms_grid_candidates;         // the search on the interpolant
    double   ms_grid_polish;             // Newton on the density
} md_topo_gto_info_t;

bool md_topo_compute_extremum_graph_gto(md_topo_extremum_graph_t* out_graph, md_topo_gto_info_t* out_info, const md_topo_gto_desc_t* desc);

// THE REACH OF THE SEARCH'S SCREENING, from its setup alone (no sweep): which pairs of the density matrix it
// reads. Shells s and t share a cube's, a GPU batch's or a separatrix's local AO list only where
//     |A_s - A_t| <= radius_local[s] + radius_local[t] + region_margin,
// and a polish's point list (CP positions as if nothing were left out) only where
//     |A_s - A_t| <= radius_far[s] + radius_far[t].
// Every other pair enters only through the tail bounds, which take |D| over whole rows in setup. The GPU sweep's
// D tiles are made with radius_far + region_margin (a superset of both). For measurements: how far the search
// reads, beyond what the density's tiles keep.
typedef struct md_topo_gto_reach_t {
    uint32_t num_shells;
    double*  radius_local;       // [num_shells] bohr: the local radius (the rung chosen in setup)
    double*  radius_far;         // [num_shells] bohr: where the AO and its derivatives (order <= 2) fall below tau
    double   region_margin;      // bohr: twice the largest half-diagonal of a screened region (a GPU batch's)
    double   region_margin_cpu;  // the same for the CPU sweep's regions alone (its cubes' 1.5x enclosures)
    double   tau;                // the far radius' tail threshold
    uint32_t screening_rung;     // as md_topo_gto_info_t
    double   ms_setup;
} md_topo_gto_reach_t;

// desc as for md_topo_compute_extremum_graph_gto (the density's tiles are read: tau depends on them). The arrays are
// allocated from alloc; release with md_topo_gto_reach_free.
bool md_topo_gto_reach(md_topo_gto_reach_t* out, const md_topo_gto_desc_t* desc, struct md_allocator_i* alloc);
void md_topo_gto_reach_free(md_topo_gto_reach_t* reach, struct md_allocator_i* alloc);

#if MD_ENABLE_GPU
// The same search with the octree sweep on the GPU, in fp32 with rigorous rounding margins (every bound
// the tests use carries the rounding error of its own computation), so the guarantee is unchanged. The
// CPU keeps what needs double precision or is inherently few: Newton polish of the certified roots, the
// cubes fp32 cannot decide (with their subtree, see num_escalated_boxes), and clusters.
// The separatrices (edges) are traced on the GPU in fp32, a numerical integration outside the certificate
// in either precision: an edge can differ from the CPU search's where a path runs close to the boundary
// between two basins (none did on the test inputs, nor on a 9636-AO protein). The critical points are the
// same as the CPU search's, both being polished in double; positions can differ in the last bits where the
// two searches polish a CP from different cubes (Newton from another start), which they did on none of the
// test inputs.
// The grid search (desc.search) has its lattice evaluated on the GPU (md_gto_gpu_density_job_begin: md_gto_gpu_initialize must
// have been called) and the rest, little, on the CPU: info.used_gpu.
// Blocking: works through 'stream' in chunks, two in flight. If the GPU cannot be used the whole sweep
// runs on the CPU (info.used_gpu false). Same inputs; deterministic on a given device.
bool md_topo_compute_extremum_graph_gto_gpu(md_topo_extremum_graph_t* out_graph, md_topo_gto_info_t* out_info,
                                            const md_topo_gto_desc_t* desc, md_gpu_stream_t stream);

// The search's GPU kernels as the driver compiled them, for profiling: the entry point's name and its
// md_gpu_kernel_info (stats: registers, shared memory, ... as far as the backend reports them, "" where
// it reports nothing), which decide how many groups an SM holds. Creates the kernels for 'device' if
// they are not yet. i < md_topo_gto_gpu_kernel_count().
uint32_t md_topo_gto_gpu_kernel_count(void);
bool     md_topo_gto_gpu_kernel_info(md_gpu_device_t device, uint32_t i, const char** out_name, md_gpu_kernel_info_t* out_info);
#endif

// Free an extremum graph structure
void md_topo_extremum_graph_free(md_topo_extremum_graph_t* graph);

// Copy an extremum graph structure (deep copy)
void md_topo_extremum_graph_copy(md_topo_extremum_graph_t* out_graph, const md_topo_extremum_graph_t* src_graph);

// Simplify an extremum graph into out_graph.
// - threshold: vertices with value < threshold are killed (pass 0 to skip).
// - prune_duplicate_saddles: for each pair of maxima connected by more than one
//   split-saddle, keep only the highest-value saddle and remove the rest.
// out_graph->alloc must be set before calling; it is freed and rebuilt.
void md_topo_simplify(md_topo_extremum_graph_t* out_graph, const md_topo_extremum_graph_t* in_graph,
    float threshold, bool prune_duplicate_saddles);

void md_topo_count_vertex_types(uint32_t out_counts[MD_TOPO_NUM_TYPES], const md_topo_extremum_graph_t* graph);

static inline size_t md_topo_num_critical_points(const md_topo_extremum_graph_t* graph) {
    return graph ? graph->num_vertices : 0;
}

static inline size_t md_topo_num_edges(const md_topo_extremum_graph_t* graph) {
    return graph ? graph->num_edges : 0;
}

static inline md_topo_critical_point_type_t md_topo_vertex_type(const md_topo_extremum_graph_t* graph, size_t vertex_idx) {
    if (!graph || !graph->types || vertex_idx >= graph->num_vertices) return MD_TOPO_UNDEFINED;
    return graph->types[vertex_idx];
}

#ifdef __cplusplus
}
#endif
