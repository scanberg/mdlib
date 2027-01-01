// md_gto_iso_gpu.inl - the md_gpu path of md_gto_iso (included by md_gto_iso.c under MD_ENABLE_GPU).
//
// Host side of src/shaders/iso/gto_iso_gpu.slang: builds a field set (basis, coefficient matrix C,
// terms per field), then issues the pipeline as a job (md_gto_iso_gpu_job_*): octree level by level
// (bricks in Morton order, their corner slots), corner values (for densities whose maxima are at the
// atoms, from seeds and a flood), Surface Nets, relaxation on the lattice's surface, Newton
// projection, per-field regrouping. The host waits for the device three times (the brick and slot
// counts, the vertex count, the final counts with the mesh), and once per flood round.
// md_gto_iso_gpu_evaluate_launch runs the same vertex evaluators on the caller's points (at the end).

#include <core/md_allocator.h>

#include <core/md_common.h>
#include <core/md_gpu.h>
#include <core/md_gpu_pieces.h>
#include <gto_iso_gpu_shaders.inl>

// BENCHMARK (temporary, branch gto-iso-gpu-opt): which round of changes this is, in every profile report
// The D form's local lists keep a shell's index in 18 bits (gto_iso_gpu.slang, D_SHB)
#define ISOG_DFORM_MAX_SHELLS ((1u << 18) - 1u)

#define ISOG_REVISION "r91 (an orbital's vertices evaluated again where the gradient is small for the value, as a density's: step_is_last; r90: LOL and ELF by a flood, its seeds the bricks whose every second lattice point come near the isovalue; r89: densities in the D form: every second lattice point evaluated, the density's logarithm interpolated at the others, and only those near an isovalue evaluated too; r88: densities: the octree's nodes tested by families of eight, each element of D looked up once for them; r87: densities of more than 128 functions in the D form; r86: densities in the D form: a group's rows in passes over those near each other, a vertex a row, the shells listed by their blocks' boxes, D's elements and the AOs' values loaded and made for less; vertices from where the density's logarithm crosses an edge, evaluated again where their normals may turn; r85: one orbital: its Taylor model's remainder by the shells' values in the node's own directions; r84: an orbital made without its groups, which the CPU makes when it evaluates it; r83: orbitals: only the shells which reach the cutoff anywhere; r82: orbitals: the shells a node leaves out bounded by how far they are, not by how many the system has; r81: one orbital: the blocks of shells that reach a group tested by its threads at once, not in turn; r80: cells, quads and shared corners look at what there is once; r79: one orbital's upper octree levels by the shells' sizes; r78: an orbital made without what only its evaluation on the CPU needs; r77: one orbital: a shell in one load for the corners, the octree model and the projection, IsoOrbShell; r75: one orbital, corners and octree model: the shells of a group as bits, read where they are, not staged; r74: fewer operations: the octree's offsets, nodes, slots and grids by one kernel a level; uploads unordered; r73: what a frame computes on the host per shell, bounded without calls or per radial function; r72: one orbital: one submission, with room by the last extraction's counts; the split edges as masks of the vertices; r70: what the shells of a radial function share kept once, their radii derived once, for the cutoff used; r69: a field's groups hold only their own primitives, their radius in closed form; r68: one orbital: the octree's last two levels tested by a Taylor model of it over each node, iso_octree_model: a third to 0.4 of the bricks are left; r67: a set and its fields made from the distinct radial functions, not shell by shell; r66: the kernels made with the sets that use them, not all with the first; one density of one orbital by the GEMM; r65: orbitals: a shell's angular part one polynomial, the shells along a curve through space, blocks of them passed over by their boxes, one orbital's coefficients together; r64: edges split where the surface strays from them: iso_split_edges, iso_split_vertices, desc.split_tol; the buckets count triangles; r63: LOL and ELF of tiles: the corners decided by a model of the AOs, as a switch, off: iso_comp_model, GTO_ISO_CORNER_MODEL; r62: the tile pairs' index a table of every pair up to 65536 AOs (r58's), two levels past them: dm_fmt; r61's staging cache gone (no gain); r60: LOL and ELF of tiles under Windows' watchdog: their vertex projection in chunks of 8192 vertices every iteration, their corners in 8 times the chunks; r59: the tile pairs' index in two levels, gto_dmat_entry: linear in the tiles kept, not nt^2; iso_dmat_rows by the index's blocks; r58: the D form's matrices read where they are: given tiles and the given pattern not copied, per-matrix tile addresses in a table on the device; r57: the D form to 262143 shells: d_ent's shell in 18 bits, its local AO in 14; the per-item kernels past 4194240 items (vertices, quads, points): rows over y; r56: LOL and ELF of tiles in the D form: iso_dloc_corners, iso_dloc_vertices; r55: the D form past 65535 AOs; r54: densities given as their tiles alone, md_gto_iso_field_create_dmat: the D form only, from their tiles on the device; r53: the D form one kernel pair: eight waves, the lookups staged (r51's 3); r52: the octree D form's row AO clamped; r50: no factorization slack, densities as products only; r49: a density's tiles given with its field: read where they are as the set's only matrix, else copied; r47: the D form in tiles only)"

typedef struct isog_shell_t {        // mirrors IsoShell
    md_gpu_float4 c;
    md_gpu_uint4  info;
    md_gpu_uint4  info2;
} isog_shell_t;

typedef struct isog_field_t {        // mirrors IsoField
    float    iso;
    float    _pad;
    uint32_t term_off;
    uint32_t term_count;
} isog_field_t;

typedef struct isog_orb_t {          // mirrors IsoOrbShell
    md_gpu_float4 k;
    uint32_t info, rest;
    md_gpu_float2 pr;
} isog_orb_t;

typedef struct isog_term_t {         // mirrors IsoTerm
    float    w;
    uint32_t a, b, _pad;
} isog_term_t;

typedef struct isog_args_t {         // mirrors IsoArgs
    md_gpu_float4 origin_h;
    uint32_t num_shells, num_ao, num_fn, fn_stride;
    uint32_t num_fields, level, brick_level, cap;
    uint32_t hash_mask, mode, count, grid_mul;
    uint32_t grid_div;
    float    step_max, lambda, tol;
    uint32_t canon, split_cap;
    uint32_t dform, num_dmat;
    md_gpu_addr_t shells, prims, crit, ao_nrm, ao_ijk, C, terms, fields;
    md_gpu_addr_t nodes_in, nodes_out, count_in, count_out, grid_out;
    md_gpu_addr_t bricks, brick_slot, hash_keys, hash_vals, corners, cell_vert;
    md_gpu_addr_t vpos, vpos_out, vnrm, vval, vinfo, quads, counters, bucket, remap, vdone;
    md_gpu_addr_t out_pos, out_nrm, out_idx;
    md_gpu_addr_t fn_tail;
    md_gpu_addr_t plist;
    md_gpu_addr_t wts;
    md_gpu_addr_t dmat_at, fdmat, drs, dprop;
    md_gpu_addr_t scan;
    md_gpu_addr_t bstate;
    uint32_t group_base, grid_max;
    uint32_t dm_fmt, dm_nt;
    md_gpu_addr_t count_at;
    md_gpu_addr_t dm_tao, dm_map, dm_rows;
    md_gpu_addr_t pts, pval;
    uint32_t pts_stride, pts_field;
    md_gpu_addr_t owner;
    md_gpu_addr_t vsub;
    uint32_t comp_kind, comp_spins;
    float    comp_rho_min, comp_d_min;
    uint32_t comp_stride, vfield;
    float    split_tol;
    uint32_t split_nv;
    md_gpu_addr_t eslot, eends;
    md_gpu_addr_t shell_box;
    md_gpu_addr_t orb, orb_c;
    md_gpu_addr_t batom;
    float    pass_reach, pad0;
} isog_args_t;

enum {
    ISOG_K_GRID, ISOG_K_SCAN, ISOG_K_OCTREE, ISOG_K_OCTREE_SMALL, ISOG_K_OSIZE, ISOG_K_OMODEL, ISOG_K_ODFORM, ISOG_K_OEMIT, ISOG_K_HASH,
    ISOG_K_OWNERS, ISOG_K_POINTS, ISOG_K_CORNERS_FILL, ISOG_K_BETWEEN, ISOG_K_CLIST_F1V4,
    ISOG_K_GCORN_F16, ISOG_K_GCORN_F32, ISOG_K_GCORN_F64, ISOG_K_GEVAL_F16, ISOG_K_GEVAL_F32, ISOG_K_GEVAL_F64,
    // the wide GEMM for canonical sets of more than 64 functions, by width: 128, 192, 256 columns
    ISOG_K_GCORN_W128, ISOG_K_GCORN_W192, ISOG_K_GCORN_Y256, ISOG_K_GEVAL_W128, ISOG_K_GEVAL_W192, ISOG_K_GEVAL_Y256,
    ISOG_K_DCORN, ISOG_K_DEVAL,
    ISOG_K_FSEED, ISOG_K_FFACE, ISOG_K_FFINISH, ISOG_K_FATOMS,
    ISOG_K_CELLS, ISOG_K_QUADS, ISOG_K_RELAX, ISOG_K_NEWTON, ISOG_K_EVAL1, ISOG_K_PROJ1,
    ISOG_K_SEDGES, ISOG_K_SVERTS,
    ISOG_K_BCOUNT, ISOG_K_BSCAN, ISOG_K_BVERTS, ISOG_K_BTRIS,
    ISOG_K_DROWS,
    ISOG_K_PLOAD, ISOG_K_PSTORE,
    ISOG_K_COMP_CORNERS, ISOG_K_COMP_VERTS,
    ISOG_K_DLOC_CORN, ISOG_K_DLOC_VERT,
    ISOG_K_COMP_MODEL,
    ISOG_K_COUNT
};

static md_gpu_kernel_desc_t (*const isog_kdesc[ISOG_K_COUNT])(void) = {
    [ISOG_K_GRID]         = md_shader_gto_iso_gpu_iso_grid_kernel,
    [ISOG_K_SCAN]         = md_shader_gto_iso_gpu_iso_scan_kernel,
    [ISOG_K_OCTREE]       = md_shader_gto_iso_gpu_iso_octree_kernel,
    [ISOG_K_OCTREE_SMALL] = md_shader_gto_iso_gpu_iso_octree_small_kernel,
    [ISOG_K_OSIZE]        = md_shader_gto_iso_gpu_iso_octree_size_kernel,
    [ISOG_K_OMODEL]       = md_shader_gto_iso_gpu_iso_octree_model_kernel,
    [ISOG_K_ODFORM]       = md_shader_gto_iso_gpu_iso_octree_dform_kernel,
    [ISOG_K_OEMIT]        = md_shader_gto_iso_gpu_iso_octree_emit_kernel,
    [ISOG_K_HASH]         = md_shader_gto_iso_gpu_iso_hash_kernel,
    [ISOG_K_OWNERS]       = md_shader_gto_iso_gpu_iso_owners_kernel,
    [ISOG_K_POINTS]       = md_shader_gto_iso_gpu_iso_points_kernel,
    [ISOG_K_CORNERS_FILL] = md_shader_gto_iso_gpu_iso_corners_fill_kernel,
    [ISOG_K_BETWEEN]      = md_shader_gto_iso_gpu_iso_corners_between_kernel,
    [ISOG_K_CLIST_F1V4]   = md_shader_gto_iso_gpu_iso_corners_list_f1v4_kernel,
    [ISOG_K_GCORN_F16]    = md_shader_gto_iso_gpu_iso_gcorners_f16_kernel,
    [ISOG_K_GCORN_F32]    = md_shader_gto_iso_gpu_iso_gcorners_f32_kernel,
    [ISOG_K_GCORN_F64]    = md_shader_gto_iso_gpu_iso_gcorners_f64_kernel,
    [ISOG_K_GEVAL_F16]    = md_shader_gto_iso_gpu_iso_geval_f16_kernel,
    [ISOG_K_GEVAL_F32]    = md_shader_gto_iso_gpu_iso_geval_f32_kernel,
    [ISOG_K_GEVAL_F64]    = md_shader_gto_iso_gpu_iso_geval_f64_kernel,
    [ISOG_K_GCORN_W128]   = md_shader_gto_iso_gpu_iso_gcorners_w128_kernel,
    [ISOG_K_GCORN_W192]   = md_shader_gto_iso_gpu_iso_gcorners_w192_kernel,
    [ISOG_K_GCORN_Y256]   = md_shader_gto_iso_gpu_iso_gcorners_y256_kernel,
    [ISOG_K_GEVAL_W128]   = md_shader_gto_iso_gpu_iso_geval_w128_kernel,
    [ISOG_K_GEVAL_W192]   = md_shader_gto_iso_gpu_iso_geval_w192_kernel,
    [ISOG_K_GEVAL_Y256]   = md_shader_gto_iso_gpu_iso_geval_y256_kernel,
    [ISOG_K_DCORN]        = md_shader_gto_iso_gpu_iso_dcorners_kernel,
    [ISOG_K_DEVAL]        = md_shader_gto_iso_gpu_iso_deval_kernel,
    [ISOG_K_FSEED]        = md_shader_gto_iso_gpu_iso_flood_seed_kernel,
    [ISOG_K_FFACE]        = md_shader_gto_iso_gpu_iso_flood_face_kernel,
    [ISOG_K_FFINISH]      = md_shader_gto_iso_gpu_iso_flood_finish_kernel,
    [ISOG_K_FATOMS]       = md_shader_gto_iso_gpu_iso_flood_atoms_kernel,
    [ISOG_K_CELLS]        = md_shader_gto_iso_gpu_iso_cells_kernel,
    [ISOG_K_QUADS]        = md_shader_gto_iso_gpu_iso_quads_kernel,
    [ISOG_K_RELAX]        = md_shader_gto_iso_gpu_iso_relax_kernel,
    [ISOG_K_NEWTON]       = md_shader_gto_iso_gpu_iso_newton_kernel,
    [ISOG_K_EVAL1]        = md_shader_gto_iso_gpu_iso_eval_orbital_kernel,
    [ISOG_K_PROJ1]        = md_shader_gto_iso_gpu_iso_project_list_f1_kernel,
    [ISOG_K_SEDGES]       = md_shader_gto_iso_gpu_iso_split_edges_kernel,
    [ISOG_K_SVERTS]       = md_shader_gto_iso_gpu_iso_split_vertices_kernel,
    [ISOG_K_BCOUNT]       = md_shader_gto_iso_gpu_iso_bucket_count_kernel,
    [ISOG_K_BSCAN]        = md_shader_gto_iso_gpu_iso_bucket_scan_kernel,
    [ISOG_K_BVERTS]       = md_shader_gto_iso_gpu_iso_bucket_vertices_kernel,
    [ISOG_K_BTRIS]        = md_shader_gto_iso_gpu_iso_bucket_triangles_kernel,
    [ISOG_K_DROWS]        = md_shader_gto_iso_gpu_iso_dmat_rows_kernel,
    [ISOG_K_PLOAD]        = md_shader_gto_iso_gpu_iso_points_load_kernel,
    [ISOG_K_PSTORE]       = md_shader_gto_iso_gpu_iso_points_store_kernel,
    [ISOG_K_COMP_CORNERS] = md_shader_gto_iso_gpu_iso_comp_corners_kernel,
    [ISOG_K_COMP_VERTS]   = md_shader_gto_iso_gpu_iso_comp_vertices_kernel,
    [ISOG_K_DLOC_CORN]    = md_shader_gto_iso_gpu_iso_dloc_corners_kernel,
    [ISOG_K_DLOC_VERT]    = md_shader_gto_iso_gpu_iso_dloc_vertices_kernel,
    [ISOG_K_COMP_MODEL]   = md_shader_gto_iso_gpu_iso_comp_model_kernel,
};

static md_gpu_device_t   isog_device;
static md_gpu_kernel_t   isog_k[ISOG_K_COUNT];      // read by isog_kernel
static volatile uint64_t isog_ktried;               // a bit per kernel made, or found that the device cannot make
MD_STATIC_ASSERT(ISOG_K_COUNT <= 64, "a bit per kernel");
// Held while a kernel is made: sets are made on whatever threads their callers like, two at once too
static md_mutex_t        isog_kernel_mutex;
static bool              isog_kernel_mutex_ok;
static md_mutex_t        isog_guess_mutex;      // the extractions' counts (isog_guesses)
static bool              isog_guess_mutex_ok;

// The choices, from the measurements of branch gto-iso-gpu-opt (r1 to r31; the reports in its
// history), fixed where one form won everywhere it was measured:
//   - the bricks of the octree's last tested level's children untested: the corners decide, for less than
//     the last level's bound costs (on the RTX 3080 orbitals 0.2-1 ms faster, flooded densities 2.5 ms);
//   - the octree tests levels from 2 on: the root box holds the surfaces, levels 0 and 1 never dropped a
//     node, and their few nodes reaching every AO took a group each in turn (2.9 ms on the M4 Pro);
//   - one orbital: the last two levels, the bricks' included, by a Taylor model over each node (iso_octree_model), which
//     leaves 0.33-0.39 of the bricks (r68, GTX 1060); the levels above, over whose nodes the AOs vary too much for it, by
//     the shells' sizes (iso_octree_size): for a fifth to a third of what the AOs' intervals cost they leave the model
//     hardly a node more (r79);
//   - a brick's high-face corners from the neighbour that owns them; the corners from a point list in the
//     bricks' (Morton) order, 256 points per group;
//   - one function: four corner points per thread (iso_corners_list_f1v4) and the Newton projection in
//     one launch (iso_project_list_f1); more: the tiled GEMM (iso_gcorners_f*, iso_geval_f*), canonical
//     sets of more than 64 functions in one pass of 128, 192 (iso_gcorners_w*: two groups to an RTX 3080
//     SM) or 256 columns (iso_gcorners_y256: the next chunk's rows of C ahead);
//   - the vertices relaxed on the lattice's surface first, then projected, converged within 1e-2 h, a step
//     predicted far below that ending the vertex.
// What stays a switch (md_gto_iso_gpu_switches_set, or GTO_ISO_* in the environment at initialization):
//   GTO_ISO_EVAL_EPS=10|8|6   the AO cutoff 1e-N of the evaluation (and of the octree's culling, whose
//                             bound adds the dropped part): the volume path uses 1e-6 (default 6)
static int isog_eval_eps_exp = 6;
//   GTO_ISO_DFORM=1           sets of densities: corners and vertices as phi^T D phi over the AOs reaching each
//                             group, D from the fields' terms (iso_dcorners, iso_deval). 0: those of more than
//                             ISOG_DFORM_FN functions a matrix, whose number the factored GEMM's work grows with and the
//                             D form's does not (GTX 1060, r86, factored against it, ms: 119 functions 67 and 77, 180
//                             106 and 89, 550 1255 and 242) (default 0)
#define ISOG_DFORM_FN 128u
static int isog_dform = 0;
//   GTO_ISO_FLOOD=0|1|2       APPROXIMATE: the corners from seeds and a flood instead of every brick the octree
//                             keeps. The bricks' corners are evaluated first; one whose corners straddle an iso
//                             value is a seed, evaluated in full; then, round by round, a brick across a face of
//                             an evaluated one with a sign change on that face. Only bricks with surface cells
//                             are evaluated, but a surface piece no seed reaches (smaller than about 4 cells, or
//                             between the brick corners) is missed. The bricks holding an atom are seeds too, so
//                             a total density's pieces (each holds a nucleus, its maxima are there) are reached
//                             however small. 1: densities whose maxima are at the atoms (SCF densities, total or
//                             of one spin: md_gto_iso_field_set_maxima_at_atoms) with every weight >= 0, exact on
//                             every case measured (iso 0.0025 to 3); 2: every field (to see what it misses:
//                             orbitals' small lobes, attachment and detachment densities' pieces between the
//                             atoms at high iso values); 0 off (default 1)
static int isog_flood = 1;
//   GTO_ISO_FLOOD_COMP=0|1    APPROXIMATE: LOL and ELF by a flood too (unless GTO_ISO_FLOOD=0). They are sharp about the
//                             nuclei and between the shells, and their maxima are anywhere, so that neither the atoms
//                             nor the bricks' corners find every piece of a surface. Every second lattice point of every
//                             brick is evaluated first, and every point of the bricks where these come near the isovalue
//                             (iso_flood_seed), of those with an atom, and of those the flood reaches from them. None
//                             with a surface was missed on amide, mol, tq and C60, LOL from 0.2 to 0.7 and ELF from 0.3
//                             to 0.95 (composites_flooded_lose_no_brick). 0: every brick the octree keeps (default 1)
static int isog_flood_comp = 1;
//   GTO_ISO_BETWEEN=0|1       APPROXIMATE: the flood of densities in the D form (GTO_ISO_FLOOD=1, whose densities are
//                             positive) evaluates every second lattice point along each axis, and of the others only
//                             those where the density's logarithm, interpolated, is near an isovalue, or an atom, whose
//                             cusp may lie between the points, is (iso_corners_between). The margin is no bound: a
//                             point on the wrong side of the isovalue would move the surface by a cell there. None was
//                             on amide, mol and tq at isovalues from 0.0005 to 3
//                             (densities_between_points_keep_every_side). 0: every point (default 1)
static int isog_between = 1;
//   GTO_ISO_CORNER_MODEL=1    LOL and ELF of tiles: the corners' sides of the iso value decided by a model of the AOs over
//                             each brick (iso_comp_model), and only those it leaves undecided evaluated. The same
//                             cells, the vertices' first positions from the model's values (default 0: every corner
//                             evaluated; to be measured)
static int isog_corner_model = 0;
//   GTO_ISO_FLOOD_ATOMS=0     TEST: the flood without the atoms' bricks as seeds (default 1)
static int isog_flood_atoms = 1;
//   GTO_ISO_CHUNKS=n          TEST: the corner and vertex launches in n chunks, each followed by a progress marker
//                             (default 0: as many as the octree's time suggests, 1 when it was quick)
static int isog_chunks = 0;
//   GTO_ISO_READBACK_SHORT=1  TEST: the first readback copies no triangles, so that the second one does (default 0)
static int isog_readback_short = 0;
//   GTO_ISO_FN_CAP=n          TEST: fewer functions than the factored kernels hold (ISOG_FN_CAP), to exercise the sets
//                             of the D form only on small systems
#define ISOG_FN_CAP 1024     // O_FN_CAP in the shader
static uint32_t isog_fn_cap = ISOG_FN_CAP;
//   GTO_ISO_MODEL_LEVELS=n    TEST: how many of the octree's levels are tested by the model of one orbital; 0: none, its
//                             bricks untested (default 2)
#define ISOG_MODEL_GROUP 64  // TM_GROUP in the shader: the nodes of a group
#define ISOG_ODFORM_GROUP 8           // and iso_octree_dform (OD_FAM): a family
// TEST: 0 every extraction waits for its counts, 2 it guesses too little for them (isog_guess_get)
static int isog_guess = 1;
static int isog_model_levels = 2;
// The pattern's margin (md_gto_gpu_dmat_desc_t): the AO lists and the pattern take their radii from different
// bounds; a pair the lists hold and the pattern not is zero in the matrix (both AOs below the cutoff wherever one is)
#define ISOG_DMAT_MARGIN 1.0
// The D form's passes: how far (bohr, along an axis) from its first row's point a pass's others are. A pass costs the
// square of the AOs that reach its box, so two of their own are cheaper than one across a gap; 3 to 6 cost the same
#define ISOG_PASS_REACH 4.0f

#define ISOG_NEWTON_TOL_EXP 2       // converged within 1e-2 h: the facets' own deviation is about 3e-2 h rms
#define ISOG_OCTREE_START   2       // the first level the octree tests
#define ISOG_OCTREE_START_ONE 3     // one orbital's, whose test costs least; at most 3 (isog_job_step: lv[512])
// Densities in the D form: only the last two levels are tested, and of 2^6 nodes a side at the most. A test costs the square
// of the AOs that reach a family, so the levels above, which drop little, cost more than they save. Up to that many AOs a
// launch, more in several (Windows' watchdog)
static int isog_dform_levels = 2;   // 0, by the tests: none, every brick kept
#define ISOG_ODFORM_FINEST  6
#define ISOG_ODFORM_AOS     4096u
// The deepest brick level, 2^L bricks a side (4 << L cells): a brick's coordinates are 10 bits each in the hash's key
// (brick_key and brick_lookup in gto_iso_gpu.slang; iso_flood_atoms the same), and the levels' marks and counts are
// sized for it (isog_job_step: level_step[10], cn[12]). At 0.12 bohr, 491 bohr a side.
#define ISOG_MAX_BRICK_LEVEL 10

// The kernels are made with the sets that use them, so initializing costs nothing
void md_gto_iso_gpu_initialize(md_gpu_device_t device) {
    isog_device = device;
    if (!isog_kernel_mutex_ok) isog_kernel_mutex_ok = md_mutex_init(&isog_kernel_mutex);
    if (!isog_guess_mutex_ok) isog_guess_mutex_ok = md_mutex_init(&isog_guess_mutex);
    const char* e = getenv("GTO_ISO_EVAL_EPS");
    if (e && e[0]) isog_eval_eps_exp = atoi(e);
    if (isog_eval_eps_exp < 4 || isog_eval_eps_exp > 12) isog_eval_eps_exp = 6;
    e = getenv("GTO_ISO_DFORM");
    if (e && e[0]) isog_dform = atoi(e);
    e = getenv("GTO_ISO_BETWEEN");
    if (e && e[0]) isog_between = atoi(e);
    e = getenv("GTO_ISO_FLOOD_COMP");
    if (e && e[0]) isog_flood_comp = atoi(e);
    e = getenv("GTO_ISO_FLOOD");
    if (e && e[0]) isog_flood = atoi(e);
    if (isog_flood < 0 || isog_flood > 2) isog_flood = 1;
    e = getenv("GTO_ISO_CORNER_MODEL");
    if (e && e[0]) isog_corner_model = atoi(e) != 0;
    e = getenv("GTO_ISO_FLOOD_ATOMS");
    if (e && e[0]) isog_flood_atoms = atoi(e);
    e = getenv("GTO_ISO_CHUNKS");
    if (e && e[0]) isog_chunks = atoi(e);
    // Read here, with the others, and not on an extraction's first use: extractions run on any thread
    isog_readback_short = getenv("GTO_ISO_READBACK_SHORT") != NULL;
    e = getenv("GTO_ISO_GUESS");
    if (e && e[0]) isog_guess = atoi(e);
    e = getenv("GTO_ISO_MODEL_LEVELS");
    if (e && e[0]) isog_model_levels = atoi(e);
    isog_fn_cap = ISOG_FN_CAP;
    e = getenv("GTO_ISO_FN_CAP");
    if (e && atoi(e) > 0 && (uint32_t)atoi(e) < isog_fn_cap) isog_fn_cap = (uint32_t)atoi(e);
}

// Kernel k, made when it is first asked for; NULL when this device cannot make it (more groupshared memory than it allows,
// say), logged once. A driver which has not compiled them before takes seconds (7 to 11 for all of them on a GTX 1060), so a
// set's are made with the set, on its thread (isog_set_kernels), not by the first launch. Without the lock where it is made
// already: another thread making kernels does not hold up a launch.
static md_gpu_kernel_t isog_kernel(int k) {
    const uint64_t bit = 1ull << k;
    if (!(md_atomic_load64(&isog_ktried) & bit) && isog_device) {
        if (isog_kernel_mutex_ok) md_mutex_lock(&isog_kernel_mutex);
        const uint64_t tried = md_atomic_load64(&isog_ktried);
        if (!(tried & bit)) {
            const md_gpu_kernel_desc_t d = isog_kdesc[k]();
            isog_k[k] = md_gpu_kernel_create(isog_device, &d);
            if (!isog_k[k]) MD_LOG_ERROR("md_gto_iso_gpu: kernel %s: %s", d.label ? d.label : "?", md_gpu_last_error() ? md_gpu_last_error() : "?");
            md_atomic_store64(&isog_ktried, tried | bit);       // after the handle: whoever sees the bit may read it
        }
        if (isog_kernel_mutex_ok) md_mutex_unlock(&isog_kernel_mutex);
    }
    return isog_k[k];
}

// Whether there is kernel k, with a message when not
static bool isog_have(int k) {
    if (isog_kernel(k)) return true;
    MD_LOG_ERROR("md_gto_iso_gpu_extract: kernel %s is not available on this device", isog_kdesc[k]().label);
    return false;
}

static bool isog_set_kernels(const md_gto_iso_gpu_set_t* set);
static bool isog_set_current(md_gpu_stream_t s, const md_gto_iso_gpu_set_t* set);

const char* md_gto_iso_gpu_revision(void) {
    return ISOG_REVISION;
}

void md_gto_iso_gpu_shutdown(void) {
    for (int i = 0; i < ISOG_K_COUNT; ++i) {
        if (isog_k[i]) { md_gpu_kernel_destroy(isog_k[i]); isog_k[i] = NULL; }
    }
    md_atomic_store64(&isog_ktried, 0);
    isog_device = NULL;
    if (isog_kernel_mutex_ok) md_mutex_destroy(&isog_kernel_mutex);
    isog_kernel_mutex_ok = false;
    if (isog_guess_mutex_ok) md_mutex_destroy(&isog_guess_mutex);
    isog_guess_mutex_ok = false;
}

// ---------------------------------------------------------------------------------------------
// The field set
// ---------------------------------------------------------------------------------------------

// A contracted radial function, of the shells of one kind
typedef struct isog_radial_t {
    uint32_t l, nprim, prim;    // prim: its first in host_prims (and prims on the device)
    double   nmax;              // the largest AO normalization
    double   amin;              // the smallest exponent
} isog_radial_t;

struct md_gto_iso_gpu_set_t {
    md_gpu_mem_t shells, shell_box, prims, crit, ao_nrm, ao_ijk, C, terms, fn_tail, wts, fdmat, drs, dprop;
    // dform, the matrices in tiles (isog_dmat_tiles): per matrix where its tiles are, all in one pattern (dm_tao,
    // dm_map: md_gto_gpu_dmat_view) read where it is, a given density's or dm_own's. Given tiles are read where they
    // are; what the set builds is in dm_own's tiles (the last) and dm_store (the others).
    md_gpu_addr_t dmat_u[MD_GTO_ISO_GPU_MAX_FIELDS], dm_tao, dm_map;
    uint32_t      dm_fmt;                   // dm_map's format (md_gto_gpu_dmat_view_t.map_format)
    md_gpu_mem_t  dmat_at, dm_store, dm_rows; // dmat_at: dmat_u on the device, what the kernels read (IsoArgs.dmat_at)
    md_gto_gpu_dmat_t dm_own;               // the set's: built into, its pattern a given density's (create_like) or its own
    uint32_t     dm_nt, dm_pool;            // dm_pool: floats per matrix
    uint32_t     num_shells, num_ao, num_fn, fn_stride, num_fields;
    bool         orbitals_only;     // every field one function, one linear term: iso_eval_orbital
    bool         canon;             // every term w a, w a^2 or w a b (a even, b = a + 1): wts holds them per column
    uint32_t     num_dmat;          // > 0: every field a density, as phi^T D phi: dmat (one per distinct field), fdmat
    bool         factorless;        // more functions than the factored kernels hold: the D form only
    double       d_sraw[MD_GTO_ISO_GPU_MAX_FIELDS];    // per matrix: sum of |D| (without the AO normalization)
    bool         d_psd[MD_GTO_ISO_GPU_MAX_FIELDS];     // positive semidefinite (every term w a^2, w >= 0)
    isog_field_t fields[MD_GTO_ISO_GPU_MAX_FIELDS];    // iso filled in per extraction
    iso_field_t  host[MD_GTO_ISO_GPU_MAX_FIELDS];         // shallow copies for the root box (their tails): the fields outlive the set
    const md_gto_iso_field_t* src[MD_GTO_ISO_GPU_MAX_FIELDS];
    struct md_allocator_i* alloc;
    md_gpu_mem_t  orb;              // a set of one orbital: its shells once more, for evaluating it (IsoOrbShell), then orb_c
    uint32_t      num_orb_c;
    isog_shell_t* prof_shells;      // BENCHMARK: the shells on the host, for the profile's work counts
    // the evaluation cutoff the shells' radii (c.w) and fn_tail are for (0: none yet), and what re-derives them
    int           eps_exp;
    int*          sh_radial;        // per shell: its radial function, one of
    isog_radial_t* radial;          // [num_radial] the distinct ones: those of the basis' few elements
    uint32_t      num_radial;
    md_gpu_float2* host_prims;      // alpha, contraction coefficient: the radial functions'
    double*       colsum;           // per function column: sum of |C|
    // a set of orbitals has only the shells which reach the cutoff it was made for: that, what the others add at most to a
    // function, the shells and AOs of the basis, and the atoms, to make the set again for a finer cutoff (isog_set_current)
    int           pick_eps_exp;     // 0: every shell
    double        left_out;
    uint32_t      basis_shells, basis_ao;
    float*        xyz;
    double*       sh_cmax;          // per shell: the largest |C| of its AOs over the functions (coefficient screening)
    uint32_t*     sh_src;           // per shell, of a set without a stream: its first AO in the basis
    int           screen;           // the radii are coefficient-screened (sets of orbitals)
    int           eps_own;          // md_gto_iso_gpu_set_cutoff: the set's own cutoff exponent, 0: the switch's
    int           dm_eps_exp;       // the cutoff the D form's tiles were made for (0: no tiles)
    // a composite field (md_gto_iso_field_create_lol, _elf): field 0, a function of fields 1 .. num_fields - 1
    // (gto_iso_gpu.slang, "Composite fields"); comp_kind 0 otherwise
    uint32_t      comp_kind, comp_spins;
    double        comp_rho_min, comp_d_min;
};

static inline float isog_f32_up(double x);

// A set's arrays are on the device, or in the memory of the host for a set without a stream (md_gto_iso_gpu_orbital_create),
// where .cpu is their address
static md_gpu_mem_t isog_set_malloc(md_gpu_stream_t s, size_t bytes) {
    if (s) return md_gpu_malloc(s, MD_GPU_MEM_DEVICE, bytes);
    void* p = calloc(1, bytes);
    return (md_gpu_mem_t){ .gpu = (md_gpu_addr_t)(uintptr_t)p, .cpu = p };
}
static void isog_set_free(md_gpu_stream_t s, md_gpu_mem_t m) {
    if (m.cpu) free(m.cpu);
    else if (s) md_gpu_free(s, m.gpu);
}
static void* isog_set_write_begin(md_gpu_stream_t s, md_gpu_mem_t m, size_t bytes) { return m.cpu ? m.cpu : md_gpu_upload_begin(s, m.gpu, bytes); }
static bool  isog_set_write_end(md_gpu_stream_t s, md_gpu_mem_t m) { return m.cpu || md_gpu_upload_end(s); }
static bool  isog_set_write(md_gpu_stream_t s, md_gpu_mem_t m, const void* data, size_t bytes) {
    if (!m.cpu) return md_gpu_upload(s, m.gpu, data, bytes);
    md_memcpy(m.cpu, data, bytes);
    return true;
}

// One orbital alone, which has kernels of its own
static bool isog_set_one(const md_gto_iso_gpu_set_t* set) { return set->orbitals_only && set->num_fn == 1 && set->num_fields == 1; }

// Per shell the radius (squared) beyond which every AO of it, times its weight, is below eps; the weight 0: -1, nothing of
// it is ever to be listed. weight NULL: 1 for all. at_radius, or NULL: what they are at most at the radius. The radii are r0 + 0.05 k; what a radial function falls to at each is
// tabulated once for its shells, as far as the largest weight among them needs, and each shell looks its own up (beyond r0
// it only decreases). False when out of memory.
static bool isog_shell_radii(float* out_r2, size_t stride, double* at_radius, const md_gto_iso_gpu_set_t* set, const double* weight, double eps) {
    md_temp_scope_t temp = md_temp_begin();
    enum { MAX_STEPS = 1 << 14 };       // 819 bohr
    const double step = 0.05;
    typedef struct { double wmax, r0; size_t at; uint32_t size; } table_t;     // size: a power of two
    table_t* tab = md_temp_alloc_zero_array(temp, table_t, set->num_radial + 1);
    md_array(double) at = NULL;
    for (uint32_t s = 0; s < set->num_shells && tab; ++s) {
        table_t* t = &tab[set->sh_radial[s]];
        t->wmax = MD_MAX(t->wmax, weight ? weight[s] : 1.0);
    }
    for (uint32_t u = 0; u < set->num_radial && tab; ++u) {
        const isog_radial_t* f = &set->radial[u];
        const md_gpu_float2* prim = set->host_prims + f->prim;
        const double r0 = sqrt(f->l / (2.0 * f->amin));
        tab[u].r0 = r0;
        tab[u].at = md_array_size(at);
        tab[u].size = 1;
        uint32_t n = 0;
        if (tab[u].wmax > 0.0) {
            // each primitive's exp(-a r^2) from the last step's: times e1 = exp(-a (2 r step + step^2)), and e1 times e2
            double e0[64], e1[64], e2[64];
            for (uint32_t q = 0; q < f->nprim; ++q) {
                const double a = prim[q].x;
                e0[q] = fabs((double)prim[q].y) * f->nmax * exp(-a * r0 * r0);
                e1[q] = exp(-a * step * (2.0 * r0 + step));
                e2[q] = exp(-2.0 * a * step * step);
            }
            const double least = eps / tab[u].wmax;
            for (double t = DBL_MAX; t >= least && n < MAX_STEPS; ++n) {
                const double r = r0 + step * n;
                t = 0.0;
                for (uint32_t q = 0; q < f->nprim; ++q) { t += e0[q]; e0[q] *= e1[q]; e1[q] *= e2[q]; }
                for (uint32_t k = 0; k < f->l; ++k) t *= r;
                md_array_push(at, t, md_get_heap_allocator());
            }
        }
        while (tab[u].size < n) tab[u].size *= 2;
        for (; n < tab[u].size; ++n) md_array_push(at, 0.0, md_get_heap_allocator());
    }
    for (uint32_t s = 0; s < set->num_shells && tab; ++s) {
        const table_t* t = &tab[set->sh_radial[s]];
        const double w = weight ? weight[s] : 1.0, least = eps / w;
        const double* v = at + t->at;
        uint32_t k = 0;                 // how many are not below
        for (uint32_t half = t->size / 2; half; half /= 2) k += v[k + half - 1] >= least ? half : 0u;
        const double r = t->r0 + step * k;
        if (at_radius) at_radius[s] = w > 0.0 ? w * v[k] : 0.0;
        *(float*)((char*)out_r2 + stride * s) = w > 0.0 ? (float)(r * r * (1.0 + 1.0e-7)) : -1.0f;     // rounded up
    }
    const bool ok = tab != NULL;
    md_array_free(at, md_get_heap_allocator());
    md_temp_end(temp);
    return ok;
}

// The matrices' tail constants for the cutoff eps (what the AOs a node drops, each below eps over it,
// can add; doubled for the float distances that decide it), uploaded. False when the upload fails.
static bool isog_set_dprop(md_gpu_stream_t stream, md_gto_iso_gpu_set_t* set, double eps) {
    if (!set->num_dmat || !set->dprop.gpu) return true;
    md_gpu_float4 pr[MD_GTO_ISO_GPU_MAX_FIELDS];
    for (uint32_t u = 0; u < set->num_dmat; ++u) {
        pr[u].x = isog_f32_up(4.0 * eps * eps * set->d_sraw[u] * (1.0 + 1.0e-6));
        pr[u].y = isog_f32_up(4.0 * eps * (1.0 + 1.0e-6));
        pr[u].z = set->d_psd[u] ? 1.0f : 0.0f;
        pr[u].w = 0.0f;
    }
    return md_gpu_upload(stream, set->dprop.gpu, pr, sizeof(md_gpu_float4) * set->num_dmat);
}

// Shells per box (SHELL_BLOCK in gto_iso_gpu.slang)
#define ISOG_SHELL_BLOCK 64u

// The boxes of the blocks of shells for their radii, two corners each: what lies outside of a block's box is beyond the radius
// of each of its shells, by a margin over the rounding of the kernels' distances (octree_small's allows 16 U of r^2).
// With at_radius (isog_shell_radii, times the coefficients), what a block's shells add to an orbital a distance g or more
// from its box: at most lo.w exp(-hi.w g). At r >= r0 from its centre a shell is at most what it is at its radius r0 times
// (r / r0)^l exp(-a (r^2 - r0^2)), a its smallest exponent; the largest that is of exp(-k (r - r0)) is at the r where
// l / r - 2 a r = -k, or 1 if that is not beyond r0. Any k holds: with this one what is left out is about as much for
// a large system as for the shells near by.
static void isog_set_boxes(md_gpu_float4* box, const md_gto_iso_gpu_set_t* set, const double* at_radius) {
    const double k = 1.0;
    const uint32_t nb = MD_DIV_UP(set->num_shells, ISOG_SHELL_BLOCK);
    for (uint32_t b = 0; b < nb; ++b) {
        md_gpu_float4 lo = { FLT_MAX, FLT_MAX, FLT_MAX, 0.0f }, hi = { -FLT_MAX, -FLT_MAX, -FLT_MAX, (float)k };
        double sum = 0.0;
        for (uint32_t s = b * ISOG_SHELL_BLOCK; s < MD_MIN((b + 1) * ISOG_SHELL_BLOCK, set->num_shells); ++s) {
            const md_gpu_float4 c = set->prof_shells[s].c;
            if (c.w < 0.0f) continue;               // no coefficient: reaches nothing
            const float r = sqrtf(c.w) * (1.0f + 1.0e-5f) + 1.0e-4f;
            lo.x = MD_MIN(lo.x, c.x - r); hi.x = MD_MAX(hi.x, c.x + r);
            lo.y = MD_MIN(lo.y, c.y - r); hi.y = MD_MAX(hi.y, c.y + r);
            lo.z = MD_MIN(lo.z, c.z - r); hi.z = MD_MAX(hi.z, c.z + r);
            if (!at_radius) continue;
            const isog_radial_t* f = &set->radial[set->sh_radial[s]];
            const double l = f->l, r0 = sqrt(c.w), top = (k + sqrt(k * k + 8.0 * f->amin * l)) / (4.0 * f->amin);
            double most = at_radius[s] * set->prof_shells[s].info.y;
            if (top > r0) most *= pow(top / MD_MAX(r0, 1.0e-30), l) * exp(k * (top - r0) - f->amin * (top * top - r0 * r0));
            sum += most;
        }
        lo.w = isog_f32_up(2.0 * sum * (1.0 + 1.0e-3));     // twice, as fn_tail (isog_set_eps)
        box[2 * b] = lo;
        box[2 * b + 1] = hi;
    }
}

// The shells' radii and the functions' tails for the cutoff 1e-eps_exp, uploaded. False when an upload
// fails: the set's eps_exp and screen are then left as they were, so the next use redoes all of it (the
// shells' radii on the device may be the new ones meanwhile, which nothing reads before then).
static bool isog_set_eps(md_gpu_stream_t stream, md_gto_iso_gpu_set_t* set, int eps_exp, int screen) {
    const double eps = pow(10.0, -(double)eps_exp);
    screen = screen && set->orbitals_only && set->sh_cmax;
    // screened, by the coefficients: |C| |AO| below eps beyond the radius
    md_temp_scope_t temp = md_temp_begin();
    const size_t box_bytes = sizeof(md_gpu_float4) * 2 * MD_DIV_UP(set->num_shells, ISOG_SHELL_BLOCK);
    md_gpu_float4* box = (md_gpu_float4*)md_temp_alloc_array(temp, uint8_t, box_bytes + 1);
    double* at_radius = screen ? md_temp_alloc_array(temp, double, (size_t)set->num_shells + 1) : NULL;
    bool ok = box && (at_radius || !screen) && isog_shell_radii(&set->prof_shells[0].c.w, sizeof(isog_shell_t), at_radius, set, screen ? set->sh_cmax : NULL, eps)
           && isog_set_write(stream, set->shells, set->prof_shells, sizeof(isog_shell_t) * set->num_shells);
    if (ok) isog_set_boxes(box, set, at_radius);
    ok = ok && (box_bytes == 0 || isog_set_write(stream, set->shell_box, box, box_bytes));
    md_temp_end(temp);
    if (!ok) return false;
    // per function: what the shells that do not reach a box can add over it, every AO of theirs being
    // below eps there, twice that for the float distances that decide it; screened: the blocks' boxes
    // say it, but for the shells the set does not have. Written in place (the padding columns past num_fn are never read).
    if (set->num_fn > 0) {
        float* tail = (float*)isog_set_write_begin(stream, set->fn_tail, sizeof(float) * set->num_fn);
        if (!tail) return false;
        for (uint32_t j = 0; j < set->num_fn; ++j) {
            const double t = screen ? set->left_out : 2.0 * eps * set->colsum[j];
            tail[j] = isog_f32_up(t * (1.0 + 1.0e-6));
        }
        if (!isog_set_write_end(stream, set->fn_tail)) return false;
    }
    if (!isog_set_dprop(stream, set, eps)) return false;
    set->eps_exp = eps_exp;
    set->screen = screen;
    return true;
}

static inline float isog_f32_dn(double x) { float f = (float)x; return (double)f > x ? nextafterf(f, -INFINITY) : f; }
static inline float isog_f32_up(double x) { float f = (float)x; return (double)f < x ? nextafterf(f,  INFINITY) : f; }

// Every term of the density a square (w a^2)
static bool isog_density_squares(const iso_density_t* d) {
    for (int t = 0; t < d->num_terms; ++t) if (d->terms[t].a != d->terms[t].b) return false;
    return true;
}

// Positive semidefinite: every term a square with w >= 0 (a density given as its tiles: as its maker said)
static bool isog_density_psd(const iso_density_t* d) {
    if (d->dmat) return d->psd;
    for (int t = 0; t < d->num_terms; ++t) if (d->terms[t].a != d->terms[t].b || d->terms[t].w < 0.0) return false;
    return true;
}

// A density of squares: per function the sum of its terms' weights (the functions are the columns of d->C).
// In temp; NULL when out of memory.
static double* isog_density_column_weights(md_temp_scope_t temp, const iso_density_t* d) {
    double* w = md_temp_alloc_zero_array(temp, double, (size_t)d->num_fn + 1);
    if (!w) return NULL;
    for (int t = 0; t < d->num_terms; ++t) w[d->terms[t].a] += d->terms[t].w;
    return w;
}

// Any density: its terms as weighted squares of rows over the na AOs, a square as its function's column, a
// product as (w/4) ((a + b)^2 - (a - b)^2). The rows (na each) and weights in temp; false when out of memory.
static bool isog_density_square_rows(md_temp_scope_t temp, const iso_density_t* d, size_t na, double** out_rows, double** out_w, size_t* out_nr) {
    const size_t nf = (size_t)d->num_fn;
    size_t nr = 0;
    for (int t = 0; t < d->num_terms; ++t) nr += d->terms[t].a == d->terms[t].b ? 1 : 2;
    double* rows = md_temp_alloc_array(temp, double, nr * na + 1);
    double* w    = md_temp_alloc_array(temp, double, nr + 1);
    if (!rows || !w) return false;
    size_t r = 0;
    for (int t = 0; t < d->num_terms; ++t) {
        const iso_term_t* tm = &d->terms[t];
        double* p = rows + r * na;
        if (tm->a == tm->b) {
            for (size_t i = 0; i < na; ++i) p[i] = d->C[i * nf + (size_t)tm->a];
            w[r++] = tm->w;
        } else {
            double* q = p + na;
            for (size_t i = 0; i < na; ++i) {
                const double ca = d->C[i * nf + (size_t)tm->a], cb = d->C[i * nf + (size_t)tm->b];
                p[i] = ca + cb;
                q[i] = ca - cb;
            }
            w[r++] = 0.25 * tm->w;
            w[r++] = -0.25 * tm->w;
        }
    }
    *out_rows = rows;
    *out_w = w;
    *out_nr = nr;
    return true;
}

// A density's tiles on the device that the set may take (md_gto_iso_field_set_gpu_dmat): of this basis, holding at the
// atoms' places (its pattern), made for the cutoff the set's AO lists are for or a tighter one. Its cutoff's exponent
// into out_eps_exp (rounded down: a cutoff between two powers of ten counts as the looser).
static bool isog_hint_usable(md_gto_gpu_dmat_t hint, size_t nao, const float* atom_xyz, size_t atom_xyz_stride, int* out_eps_exp) {
    if (!hint) return false;
    md_gto_gpu_dmat_info_t hi;
    md_gto_gpu_dmat_info(&hi, hint);
    if (hi.num_ao != nao || !(hi.cutoff > 0.0) || !md_gto_gpu_dmat_pattern_valid(hint, atom_xyz, atom_xyz_stride)) return false;
    const int e = (int)floor(-log10(hi.cutoff) + 1.0e-9);
    if (e < isog_eval_eps_exp) return false;
    *out_eps_exp = e;
    return true;
}

// The D form's matrices in tiles of the AO pairs that meet (md_gto_gpu_dmat), one pattern for all: matrix u's tiles at
// set->dmat_u[u] (set->dm_pool floats), set->dm_tao and set->dm_map the pattern. The pattern is that of the first
// density given its tiles (md_gto_iso_field_set_gpu_dmat, isog_hint_usable), and any other density's is built on the
// device from its functions into it; with none given, a pattern of the set's own for the cutoff the extraction's AO
// lists are for. Given tiles, and the given pattern, are read where they are (they outlive the set): a density is in
// device memory once however many sets show it, and the set holds only the tiles it builds (dm_own's, dm_store). A density given as its tiles
// (md_gto_iso_field_create_dmat) has no functions to build from: its tiles on the device are the set's pattern (they
// are taken first), or copied where they are in that same pattern (md_gto_gpu_dmat_same_pattern); else false (logged). Per field its matrix into fdm, the matrices' properties (d_psd;
// d_sraw with the row sums, isog_dmat_rows), and the cutoff the tiles are for (dm_eps_exp). False, with
// nothing kept, where md_gto cannot (md_gto_gpu_initialize not called, out of memory): the set then has no D form.
static bool isog_dmat_tiles(md_gto_iso_gpu_set_t* set, md_gpu_stream_t stream, const md_gto_basis_t* basis, const float* atom_xyz, size_t atom_xyz_stride,
                            const md_gto_iso_field_t* const* fields, uint32_t num_fields, const int* first_of, uint32_t* fdm, uint32_t num_dmat) {
    const md_tick_t t0 = md_tick_now();
    const size_t num_ao = md_gto_basis_num_ao(basis);
    md_gto_gpu_dmat_t hint = NULL;
    int eps_exp = isog_eval_eps_exp;
    // the densities given as tiles first: theirs are on the device or nowhere
    uint32_t hint_k = 0;
    for (uint32_t k = 0; k < num_fields; ++k) {
        const iso_density_t* d = fields[k]->f.dens;
        if (first_of[k] != (int)k || !d || !d->dmat) continue;
        int e = isog_eval_eps_exp;
        if (!isog_hint_usable(fields[k]->gpu_dmat, num_ao, atom_xyz, atom_xyz_stride, &e)) {
            MD_LOG_ERROR("md_gto_iso_gpu_set_create: field %u, a density given as its tiles, has no tiles on the device for these atom positions and "
                         "the AO cutoff 1e-%d (md_gto_iso_field_set_gpu_dmat)", k, isog_eval_eps_exp);
            return false;
        }
        if (!hint) {
            hint = fields[k]->gpu_dmat;
            hint_k = k;
            eps_exp = e;
        } else if (!md_gto_gpu_dmat_same_pattern(fields[k]->gpu_dmat, hint)) {
            MD_LOG_ERROR("md_gto_iso_gpu_set_create: field %u, a density given as its tiles, is in another pattern than field %u's", k, hint_k);
            return false;
        }
    }
    for (uint32_t k = 0; k < num_fields && !hint; ++k) {
        if (first_of[k] == (int)k && isog_hint_usable(fields[k]->gpu_dmat, num_ao, atom_xyz, atom_xyz_stride, &eps_exp)) hint = fields[k]->gpu_dmat;
    }
    // the others' builds: in the given tiles' pattern, or for the cutoff the extraction's AO lists are for (isog_set_eps)
    // plus a margin for their different radii
    const md_gto_gpu_dmat_desc_t desc = {
        .basis = basis, .atom_xyz = atom_xyz, .atom_xyz_stride = atom_xyz_stride,
        .cutoff = pow(10.0, -(double)isog_eval_eps_exp), .margin = ISOG_DMAT_MARGIN,
    };
    uint32_t num_built = 0;     // what is built from its functions (a tiles field's are copied)
    for (uint32_t k = 0; k < num_fields; ++k) {
        num_built += first_of[k] == (int)k && (!hint || fields[k]->gpu_dmat != hint) && !(fields[k]->f.dens && fields[k]->f.dens->dmat);
    }
    md_gto_gpu_dmat_t dm = NULL;
    if (num_built) {
        dm = hint ? md_gto_gpu_dmat_create_like(stream, hint) : md_gto_gpu_dmat_create(stream, &desc);
        if (!dm) return false;
    }
    const double t_pattern = md_tick_to_milliseconds(md_tick_now() - t0);
    md_gto_gpu_dmat_view_t v, vh;
    md_gto_gpu_dmat_view(&v, dm ? dm : hint);
    md_gto_gpu_dmat_view(&vh, hint);
    const size_t nao = v.num_ao;
    const size_t pool = 256 * (size_t)MD_MAX(1, v.num_tiles);
    // The pattern where it is: the given density's (dm, made like it, shares it) or dm's own. What the set builds
    // goes into dm's tiles, and all but the last is copied out of them into dm_store first.
    set->dm_tao = v.tao;
    set->dm_map = v.map;
    set->dm_fmt = v.map_format;
    const uint32_t num_store = num_built > 1 ? num_built - 1 : 0;
    bool ok = true;
    if (num_store) {
        set->dm_store = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(float) * pool * num_store);
        ok = set->dm_store.gpu != 0;
    }
    uint32_t u = 0, b = 0;
    for (uint32_t k = 0; k < num_fields && ok; ++k) {
        if (first_of[k] != (int)k) { fdm[k] = fdm[first_of[k]]; continue; }
        const md_gto_iso_field_t* fk = fields[k];
        const iso_density_t* d = fk->f.dens;
        if (hint && fk->gpu_dmat == hint) {
            set->dmat_u[u] = vh.tiles;
        } else if (d && d->dmat) {
            // given as tiles in the hint's pattern (checked above): read where they are
            md_gto_gpu_dmat_view_t vk;
            md_gto_gpu_dmat_view(&vk, fk->gpu_dmat);
            ok = vk.num_tiles == vh.num_tiles;
            set->dmat_u[u] = vk.tiles;
        } else {
            md_temp_scope_t temp = md_temp_begin();     // the build's inputs: md_gto_gpu_dmat_build* consumes them before returning
            if (isog_density_squares(d)) {
                const double* w = isog_density_column_weights(temp, d);
                ok = w && md_gto_gpu_dmat_build_columns(stream, dm, d->C, (size_t)d->num_fn, w, (size_t)d->num_fn);
            } else {
                double *rows, *w;
                size_t nr;
                ok = isog_density_square_rows(temp, d, nao, &rows, &w, &nr) && md_gto_gpu_dmat_build(stream, dm, rows, w, nr);
            }
            md_temp_end(temp);
            if (++b < num_built) {
                // copied out before the next build (stream-ordered)
                const md_gpu_addr_t at = set->dm_store.gpu + sizeof(float) * pool * (b - 1);
                ok = ok && md_gpu_copy(stream, at, v.tiles, sizeof(float) * pool);
                set->dmat_u[u] = at;
            } else {
                set->dmat_u[u] = v.tiles;
            }
        }
        set->d_psd[u] = isog_density_psd(d);
        fdm[k] = u++;
    }
    if (ok && u == num_dmat) {
        // the kernels' table of the matrices' addresses (dmat_of)
        set->dmat_at = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(md_gpu_addr_t) * num_dmat);
        ok = set->dmat_at.gpu && md_gpu_upload(stream, set->dmat_at.gpu, set->dmat_u, sizeof(md_gpu_addr_t) * num_dmat);
    }
    if (!ok || u != num_dmat) {
        md_gpu_free(stream, set->dmat_at.gpu);
        set->dmat_at = (md_gpu_mem_t){0};
        md_gpu_free(stream, set->dm_store.gpu);
        md_gto_gpu_dmat_destroy(stream, dm);    // stream-ordered
        set->dm_store = (md_gpu_mem_t){0};
        set->dm_tao = set->dm_map = 0;
        md_memset(set->dmat_u, 0, sizeof(set->dmat_u));
        MD_LOG_DEBUG("md_gto_iso_gpu_set_create: the matrices in tiles could not be made; no D form");
        return false;
    }
    set->dm_own = dm;
    set->dm_nt = v.nt;
    set->dm_pool = (uint32_t)pool;
    set->dm_eps_exp = hint ? eps_exp : isog_eval_eps_exp;
    MD_LOG_DEBUG("md_gto_iso_gpu_set_create: %u matrices in tiles (%u given, read where they are; %u built), %llu of %llu tile pairs (%.1f MB each), "
                 "%.1f MB of the set's own (tiles only: the pattern %s); the pattern %.1f ms, the builds' host part %.1f ms",
                 num_dmat, num_dmat - num_built, num_built, (unsigned long long)v.num_tiles, (unsigned long long)v.nt * (v.nt + 1) / 2, sizeof(float) * pool / 1.0e6,
                 sizeof(float) * pool * num_built / 1.0e6, hint ? "the given density's" : "the set's",
                 t_pattern, md_tick_to_milliseconds(md_tick_now() - t0) - t_pattern);
    return true;
}

// The tiles' row sums (iso_dmat_rows): the octree's tails (drs), and per matrix the sum of |D| (d_sraw), read back.
// After the AO normalizations are on the device.
static bool isog_dmat_rows(md_gto_iso_gpu_set_t* set, md_gpu_stream_t stream) {
    if (!isog_have(ISOG_K_DROWS)) return false;
    const uint32_t n = set->num_ao, nm = set->num_dmat;
    set->drs = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(float) * (size_t)nm * n);
    set->dm_rows = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(float) * (size_t)nm * n);
    md_gpu_mem_t rb = md_gpu_malloc(stream, MD_GPU_MEM_HOST_READ, sizeof(float) * (size_t)nm * n);
    if (!set->drs.gpu || !set->dm_rows.gpu || !rb.cpu) {
        MD_LOG_ERROR("md_gto_iso_gpu_set_create: out of device memory for the matrices' row sums");
        md_gpu_free(stream, rb.gpu);
        return false;
    }
    isog_args_t a;
    memset(&a, 0, sizeof(a));
    a.num_ao = n;
    a.num_dmat = nm;
    a.dm_nt = set->dm_nt;
    a.dm_fmt = set->dm_fmt;
    a.dmat_at = set->dmat_at.gpu;
    a.dm_tao = set->dm_tao;
    a.dm_map = set->dm_map;
    a.dm_rows = set->dm_rows.gpu;
    a.ao_nrm = set->ao_nrm.gpu;
    a.drs = set->drs.gpu;
    bool ok = md_gpu_launch(stream, isog_kernel(ISOG_K_DROWS), md_gpu_grid((n + 63u) / 64u, nm, 1), &a, sizeof(a));
    ok = ok && md_gpu_copy(stream, rb.gpu, set->dm_rows.gpu, sizeof(float) * (size_t)nm * n);
    md_gpu_stream_sync(stream);
    for (uint32_t u = 0; ok && u < nm; ++u) {
        const float* r = (const float*)rb.cpu + (size_t)u * n;
        double t = 0.0;
        for (uint32_t i = 0; i < n; ++i) t += (double)r[i];
        set->d_sraw[u] = t * 1.001;     // the float sums' rounding, as drs
    }
    md_gpu_free(stream, rb.gpu);
    return ok;
}

// The basis as iso_density_ao_shells and iso_radial_init make it (heap arrays)
static void isog_basis_free(iso_density_t* B) {
    iso_field_free(&B->radial);
    md_array_free(B->ao_radial, md_get_heap_allocator());
    free(B->ao_shells);
    B->ao_shells = NULL;
}

// A composite field's set (md_gto_iso_gpu_set_create): the functions its parts share, over the union of the
// density's basis and tau's (the derivatives), and every field's terms over them. Field 0 has none (its values come
// from the parts'). md_free'd with the heap allocator (isog_comp_free).
typedef struct isog_comp_build_t {
    uint32_t    ncol, nao;              // the functions, the union's AOs
    double*     C;                      // [nao][ncol]
    uint32_t    num_fields;             // 1 + the parts
    iso_term_t* terms;
    uint32_t    num_terms;
    uint32_t    term_off[MD_GTO_ISO_GPU_MAX_FIELDS], term_count[MD_GTO_ISO_GPU_MAX_FIELDS];
} isog_comp_build_t;

static void isog_comp_free(isog_comp_build_t* cb) {
    free(cb->C);
    free(cb->terms);
    memset(cb, 0, sizeof(*cb));
}

// The parts, per spin s (a closed shell: one): LOL rho, tau, each its own functions (rho's AOs first, then
// tau's); ELF rho, tau, d_x rho, d_y rho, d_z rho over six functions per orbital k, phi_k, G_kx, phi_k, G_ky, phi_k,
// G_kz (G_ka = d_a phi_k, tau's functions 3k + a), so that every product of the gradient's components is a pair
// (2j, 2j + 1) as the register-form epilogues take them: rho = sum w_k phi_k^2, tau = sum_a w'_ka G_ka^2,
// d_a rho = sum 2 w_k phi_k G_ka. NULL, or what it could not do.
static const char* isog_comp_layout(isog_comp_build_t* cb, const iso_composite_t* c) {
    memset(cb, 0, sizeof(*cb));
    const iso_density_t* r0 = c->rho[0]->dens;
    const iso_density_t* t0 = c->tau[0]->dens;
    const uint32_t nar = (uint32_t)r0->num_ao, nat = (uint32_t)t0->num_ao;
    for (int s = 0; s < c->num_spins; ++s) {
        const iso_density_t* r = c->rho[s]->dens;
        const iso_density_t* t = c->tau[s]->dens;
        if ((uint32_t)r->num_ao != nar || (uint32_t)t->num_ao != nat || r->num_ao_shells != r0->num_ao_shells || t->num_ao_shells != t0->num_ao_shells)
            return "the spins' densities are over different bases";
    }
    const uint32_t K = c->kind == ISO_COMP_ELF ? 5u : 2u;
    cb->num_fields = 1u + K * (uint32_t)c->num_spins;
    if (cb->num_fields > MD_GTO_ISO_GPU_MAX_FIELDS) return "too many parts";
    cb->nao = nar + nat;
    // the columns and terms in all
    uint32_t ncol = 0, nterm = 0;
    for (int s = 0; s < c->num_spins; ++s) {
        const iso_density_t* r = c->rho[s]->dens;
        const iso_density_t* t = c->tau[s]->dens;
        if (c->kind == ISO_COMP_ELF) {
            ncol += 6u * (uint32_t)r->num_fn;
            nterm += 7u * (uint32_t)r->num_fn;     // rho 1, tau 3, the gradient 3
        } else {
            ncol = (ncol + 1u) & ~1u;
            ncol += (uint32_t)r->num_fn;
            ncol = (ncol + 1u) & ~1u;
            ncol += (uint32_t)t->num_fn;
            nterm += (uint32_t)(r->num_terms + t->num_terms);
        }
    }
    cb->ncol = ncol;
    cb->C = (double*)calloc((size_t)cb->nao * ncol + 1, sizeof(double));
    cb->terms = (iso_term_t*)malloc(sizeof(iso_term_t) * (nterm + 1));
    if (!cb->C || !cb->terms) return "out of memory";
    // column j over the union from function fn of density d, whose AOs start at row ao0
    #define ISOG_COL(j, d, fn, ao0) do { for (int i_ = 0; i_ < (d)->num_ao; ++i_) cb->C[(size_t)((ao0) + i_) * ncol + (j)] = (d)->C[(size_t)i_ * (d)->num_fn + (fn)]; } while (0)
    uint32_t col = 0, nt = 0;
    cb->term_off[0] = 0; cb->term_count[0] = 0;
    for (int s = 0; s < c->num_spins; ++s) {
        const iso_density_t* r = c->rho[s]->dens;
        const iso_density_t* t = c->tau[s]->dens;
        const uint32_t f = 1u + K * (uint32_t)s;
        if (c->kind == ISO_COMP_ELF) {
            // create_elf checked: rho's term k is w_k phi_k^2, tau's 3k + a w_k / 2 G_ka^2
            const uint32_t n = (uint32_t)r->num_fn, base = col;
            for (uint32_t k = 0; k < n; ++k) {
                for (uint32_t x = 0; x < 3; ++x) {
                    ISOG_COL(base + 6 * k + 2 * x, r, (int)k, 0);
                    ISOG_COL(base + 6 * k + 2 * x + 1, t, (int)(3 * k + x), nar);
                }
            }
            col += 6u * n;
            for (uint32_t p = 0; p < 5; ++p) {
                cb->term_off[f + p] = nt;
                for (uint32_t k = 0; k < n; ++k) {
                    const double w = r->terms[k].w;
                    const int c0 = (int)(base + 6 * k);
                    if (p == 0) cb->terms[nt++] = (iso_term_t){w, c0, c0};
                    else if (p == 1) for (int x = 0; x < 3; ++x) cb->terms[nt++] = (iso_term_t){t->terms[3 * k + x].w, c0 + 2 * x + 1, c0 + 2 * x + 1};
                    else cb->terms[nt++] = (iso_term_t){2.0 * w, c0 + 2 * (int)(p - 2), c0 + 2 * (int)(p - 2) + 1};
                }
                cb->term_count[f + p] = nt - cb->term_off[f + p];
            }
        } else {
            const iso_density_t* part[2] = {r, t};
            for (uint32_t p = 0; p < 2; ++p) {
                const iso_density_t* d = part[p];
                col = (col + 1u) & ~1u;
                for (int j = 0; j < d->num_fn; ++j) ISOG_COL(col + (uint32_t)j, d, j, p == 0 ? 0u : nar);
                cb->term_off[f + p] = nt;
                for (int k = 0; k < d->num_terms; ++k) {
                    const iso_term_t* tm = &d->terms[k];
                    cb->terms[nt++] = (iso_term_t){tm->w, (int)col + tm->a, tm->b < 0 ? -1 : (int)col + tm->b};
                }
                cb->term_count[f + p] = nt - cb->term_off[f + p];
                col += (uint32_t)d->num_fn;
            }
        }
    }
    #undef ISOG_COL
    MD_ASSERT(col == ncol && nt == nterm);
    cb->num_terms = nt;
    return NULL;
}

// The set's arrays, on the host and the device (md_gto_iso_gpu_set_create, which fills in the set's sizes first).
// NULL, or what failed. The scratch is in temp; what it gives the set is the set's, freed by
// md_gto_iso_gpu_set_destroy whether the set was made or not. A composite's set: cb its functions and terms
// (fields unused but for field 0's: the composite).
static const char* isog_set_build(md_gto_iso_gpu_set_t* set, md_gpu_stream_t stream, md_temp_scope_t temp, const iso_density_t* B,
                                  const md_gto_basis_t* basis, const float* atom_xyz, size_t atom_xyz_stride,
                                  const md_gto_iso_field_t* const* fields, const int* first_of, bool dform_ok,
                                  const isog_comp_build_t* cb) {
    const uint32_t nao = set->num_ao, nsh = set->num_shells, nf = set->num_fn, stride = set->fn_stride, num_fields = set->num_fields;
    const bool factorless = set->factorless;
    const uint32_t align = set->orbitals_only ? 0u : 1u;

    // what the arrays hold: the terms (per distinct field), the primitives and critical intervals (per radial function)
    size_t num_terms = cb ? cb->num_terms : 0, num_prims = 0, num_crit = 0;
    for (uint32_t k = 0; k < num_fields && !cb; ++k) {
        if (first_of[k] != (int)k) continue;
        const iso_density_t* d = fields[k]->f.dens;
        num_terms += !d ? 1 : factorless ? 0 : (size_t)d->num_terms;
    }
    const uint32_t num_radial = (uint32_t)B->radial.num_shells;
    for (uint32_t u = 0; u < num_radial; ++u) {
        num_prims += (size_t)B->radial.shells[u].nprim;
        num_crit  += (size_t)B->radial.shells[u].crit_num[0][0];
    }

    // kept with the set: isog_set_eps re-derives the shells' radii and the functions' tails from these (and the
    // profile counts work with the shells)
    isog_shell_t*  sh = set->prof_shells = (isog_shell_t*)calloc(nsh + 1, sizeof(isog_shell_t));
    md_gpu_float2* pr = set->host_prims  = (md_gpu_float2*)malloc(sizeof(md_gpu_float2) * (num_prims + 1));
    set->sh_radial = (int*)malloc(sizeof(int) * (nsh + 1));
    set->sh_src    = stream ? NULL : (uint32_t*)malloc(sizeof(uint32_t) * (nsh + 1));
    set->radial    = (isog_radial_t*)calloc(num_radial + 1, sizeof(isog_radial_t));
    set->num_radial = num_radial;
    set->colsum  = (double*)calloc(stride + 1, sizeof(double));
    // scratch for the uploads: C (its padding columns zero: the kernels read whole tiles of 64), the terms, the
    // weights per field and column, the critical intervals, the AO tables
    float*         C     = md_temp_alloc_zero_array(temp, float, (size_t)nao * stride + 1);
    isog_term_t*   terms = md_temp_alloc_array(temp, isog_term_t, num_terms + 1);
    float*         W     = md_temp_alloc_zero_array(temp, float, (size_t)num_fields * 3 * stride + 1);
    md_gpu_float4* cr    = md_temp_alloc_array(temp, md_gpu_float4, num_crit + 1);
    float*         nrm   = md_temp_alloc_zero_array(temp, float, (size_t)nao + 1);
    uint32_t*      ijk   = md_temp_alloc_zero_array(temp, uint32_t, (size_t)nao + 1);
    if (!sh || !pr || !set->sh_radial || (!set->sh_src && !stream) || !set->radial || !set->colsum || !C || !terms || !W || !cr || !nrm || !ijk) return "out of memory";

    // functions: every field's, each field starting at an even index (pairs never straddle a tile); a field
    // given more than once shares its functions
    uint32_t f0 = 0;
    size_t nt = 0;
    if (cb) {   // a composite's: the parts' shared functions, each field's terms over them
        for (uint32_t i = 0; i < nao; ++i) for (uint32_t j = 0; j < cb->ncol; ++j) C[(size_t)i * stride + j] = (float)cb->C[(size_t)i * cb->ncol + j];
        for (uint32_t k = 0; k < num_fields; ++k) {
            set->src[k] = k == 0 ? fields[0] : NULL;
            set->host[k] = k == 0 ? fields[0]->f : (iso_field_t){0};
            set->fields[k].term_off = (uint32_t)nt;
            for (uint32_t t = 0; t < cb->term_count[k]; ++t) {
                const iso_term_t* tm = &cb->terms[cb->term_off[k] + t];
                const isog_term_t g = {(float)tm->w, (uint32_t)tm->a, tm->b < 0 ? 0xFFFFFFFFu : (uint32_t)tm->b, 0};
                if (tm->b >= 0 && (g.a / 64u) != (g.b / 64u)) return "a pair term spans two tiles of 64 functions";
                terms[nt++] = g;
            }
            set->fields[k].term_count = cb->term_count[k];
        }
        f0 = cb->ncol;
    }
    for (uint32_t k = 0; k < num_fields && !cb; ++k) {
        const md_gto_iso_field_t* fk = fields[k];
        set->src[k] = fk;
        set->host[k] = fk->f;
        if (first_of[k] != (int)k) { set->fields[k] = set->fields[first_of[k]]; continue; }
        f0 = (f0 + align) & ~align;
        set->fields[k].term_off = (uint32_t)nt;
        if (fk->f.dens && factorless) {
            // no functions, no terms
        } else if (fk->f.dens) {
            const iso_density_t* d = fk->f.dens;
            for (uint32_t i = 0; i < nao; ++i) for (int j = 0; j < d->num_fn; ++j) C[(size_t)i * stride + f0 + j] = (float)d->C[(size_t)i * d->num_fn + j];
            for (int t = 0; t < d->num_terms; ++t) {
                const iso_term_t* tm = &d->terms[t];
                const isog_term_t g = {(float)tm->w, f0 + (uint32_t)tm->a, tm->b < 0 ? 0xFFFFFFFFu : f0 + (uint32_t)tm->b, 0};
                if (tm->b >= 0 && (g.a / 64u) != (g.b / 64u)) return "a pair term spans two tiles of 64 functions";   // the epilogue sees one tile
                terms[nt++] = g;
            }
            f0 += (uint32_t)d->num_fn;
        } else {
            for (uint32_t s = 0; s < nsh; ++s) {
                const iso_ao_shell_t* a = &B->ao_shells[s];
                for (int n = 0; n < a->ncart; ++n) C[(size_t)(a->ao + n) * stride + f0] = (float)fk->f.of->coeff[a->src + n];
            }
            terms[nt++] = (isog_term_t){1.0f, f0, 0xFFFFFFFFu, 0};
            f0 += 1u;
        }
        set->fields[k].term_count = (uint32_t)nt - set->fields[k].term_off;
    }
    MD_ASSERT(nt == num_terms);

    // the terms per field and column, when each is w a, w a^2 or w a b with a even and b = a + 1 (what
    // orbitals, density matrices and products of pairs give): the register-form epilogues' weights
    bool canon = true;
    for (uint32_t k = 0; k < num_fields && canon; ++k) {
        float* wl = W + (size_t)k * 3 * stride;
        float* wd = wl + stride;
        float* wp = wd + stride;
        for (uint32_t t = 0; t < set->fields[k].term_count; ++t) {
            const isog_term_t* g = &terms[set->fields[k].term_off + t];
            uint32_t ta = g->a, tb = g->b;
            if (tb == 0xFFFFFFFFu) { wl[ta] += g->w; continue; }
            if (ta == tb) { wd[ta] += g->w; continue; }
            if (tb < ta) { const uint32_t x = ta; ta = tb; tb = x; }
            if ((ta & 1u) == 0 && tb == ta + 1) wp[ta] += g->w;
            else canon = false;
        }
    }
    set->canon = canon;

    // a set of orbitals: its shells in the order of a curve through space, so that those of a block are together
    // (isog_set_boxes) and a group passes over the blocks far from it. So with the D form's; other densities keep the
    // basis's order, which their kernels are measured in.
    uint32_t* order = md_temp_alloc_array(temp, uint32_t, (size_t)nsh + 1);
    float*    centre = md_temp_alloc_array(temp, float, 3 * (size_t)nsh + 1);
    if (!order || !centre) return "out of memory";
    for (uint32_t s = 0; s < nsh; ++s) {
        order[s] = s;
        for (int k = 0; k < 3; ++k) centre[3 * (size_t)s + k] = (float)B->ao_shells[s].c[k];
    }
    if (set->orbitals_only || dform_ok) md_sort_spatial(order, centre, 0, nsh);

    // the radial functions: their primitives and critical intervals (outward rounded), which their shells share
    size_t np = 0, nc = 0;
    uint32_t* crit_off = md_temp_alloc_array(temp, uint32_t, num_radial + 1);
    // and what the AOs of its shells have in common, per component
    typedef struct isog_radial_ao_t { float nrm[ISO_MAX_CART]; uint32_t ijk[ISO_MAX_CART]; double m2[ISO_MAX_CART]; } isog_radial_ao_t;
    isog_radial_ao_t* rao = md_temp_alloc_array(temp, isog_radial_ao_t, num_radial + 1);
    if (!crit_off || !rao) return "out of memory";
    for (uint32_t u = 0; u < num_radial; ++u) {
        const iso_shell_t* g = &B->radial.shells[u];
        if (g->nprim > 64) return "a shell of more than 64 primitives";     // the corner and vertex kernels stage at most 64 per shell
        isog_radial_t* f = &set->radial[u];
        *f = (isog_radial_t){ .l = (uint32_t)g->l, .nprim = (uint32_t)g->nprim, .prim = (uint32_t)np, .amin = DBL_MAX };
        for (int q = 0; q < g->nprim; ++q) {
            f->amin = fmin(f->amin, g->alpha[q]);
            pr[np++] = (md_gpu_float2){(float)g->alpha[q], (float)g->w[q]};
        }
        crit_off[u] = (uint32_t)nc;
        for (int k = 0; k < g->crit_num[0][0]; ++k) {
            const iso_crit_t* c = &B->radial.crit[g->crit_off[0][0] + k];
            cr[nc++] = (md_gpu_float4){isog_f32_dn(c->lo), isog_f32_up(c->hi), isog_f32_dn(c->g.lo - 1e-7 * fabs(c->g.lo)), isog_f32_up(c->g.hi + 1e-7 * fabs(c->g.hi))};
        }
        const iso_ao_radial_t* a = &B->ao_radial[u];
        for (int n = 0; n < (int)md_gto_num_cart_ao((uint32_t)a->l); ++n) {
            static const double fact[] = {1, 1, 2, 6, 24};
            rao[u].nrm[n] = (float)a->nrm[n];
            rao[u].ijk[n] = (uint32_t)a->ijk[n][0] | ((uint32_t)a->ijk[n][1] << 4) | ((uint32_t)a->ijk[n][2] << 8);
            rao[u].m2[n]  = a->nrm[n] * a->nrm[n] * fact[a->ijk[n][0]] * fact[a->ijk[n][1]] * fact[a->ijk[n][2]] / fact[a->l];
            f->nmax = fmax(f->nmax, fabs(a->nrm[n]));
        }
    }

    // one orbital: its shells as what evaluating them takes, the coefficients with their normalizations
    isog_orb_t* orb = NULL;
    md_gpu_float4* orb_c = NULL;
    if (isog_set_one(set)) {
        size_t num_c = 0;
        for (uint32_t s = 0; s < nsh; ++s) num_c += B->ao_shells[s].l > 1 ? (size_t)MD_DIV_UP(B->ao_shells[s].ncart, 4) - 1 : 0;
        const size_t bytes = sizeof(isog_orb_t) * nsh + sizeof(md_gpu_float4) * num_c;
        set->orb = isog_set_malloc(stream, MD_MAX(bytes, 16));
        orb = set->orb.gpu ? (isog_orb_t*)isog_set_write_begin(stream, set->orb, MD_MAX(bytes, 16)) : NULL;
        if (!orb) return "out of device memory";
        set->num_orb_c = (uint32_t)num_c;
        orb_c = (md_gpu_float4*)(orb + nsh);
    }
    uint32_t num_orb_c = 0;

    // the shells and their AO tables
    for (uint32_t s = 0; s < nsh; ++s) {
        const iso_ao_shell_t* a = &B->ao_shells[order[s]];
        const int u = a->radial;
        set->sh_radial[s] = u;
        if (set->sh_src) set->sh_src[s] = (uint32_t)a->src;
        sh[s].c     = (md_gpu_float4){(float)a->c[0], (float)a->c[1], (float)a->c[2], 0.0f};
        sh[s].info  = (md_gpu_uint4){(uint32_t)a->l, (uint32_t)a->ncart, (uint32_t)a->nprim, set->radial[u].prim};
        sh[s].info2 = (md_gpu_uint4){(uint32_t)a->ao, crit_off[u], (uint32_t)B->radial.shells[u].crit_num[0][0], 0};
        if (orb) {
            const float* const cc = C + (size_t)a->ao * stride;
            const float* const nr = rao[u].nrm;
            float k[4] = {0};
            if (a->l == 0) k[0] = cc[0] * nr[0];
            else for (int n = 0; n < (a->l == 1 ? 3 : 4); ++n) k[n + (a->l == 1)] = cc[(size_t)n * stride] * nr[n];
            orb[s] = (isog_orb_t){ .k = { k[0], k[1], k[2], k[3] }, .info = (uint32_t)a->l | (uint32_t)a->nprim << 4 | set->radial[u].prim << 12,
                                   .rest = num_orb_c, .pr = pr[set->radial[u].prim] };
            if (a->l > 1) {
                float* rest = &orb_c[num_orb_c].x;
                const int nr4 = MD_DIV_UP(a->ncart, 4) * 4;
                for (int n = 4; n < nr4; ++n) rest[n - 4] = n < a->ncart ? cc[(size_t)n * stride] * nr[n] : 0.0f;
                num_orb_c += (uint32_t)(nr4 / 4 - 1);
            }
        }
        if (set->orbitals_only && nf == 1) {
            // one orbital: its polynomial P of the shell, |P(d)| <= M |d|^l by Cauchy-Schwarz, as sum_n (l! / i!j!k!) (x^i y^j z^k)^2
            // = |d|^(2l) (iso_octree_model)
            double m2 = 0.0;
            for (int n = 0; n < a->ncart; ++n) {
                const double c = C[(size_t)(a->ao + n) * stride];
                m2 += c * c * rao[u].m2[n];
            }
            const float m = (float)(sqrt(m2) * (1.0 + 1.0e-6));     // rounded up
            md_memcpy(&sh[s].info2.w, &m, sizeof(m));
        }
        for (int n = 0; n < a->ncart; ++n) {
            nrm[a->ao + n] = rao[u].nrm[n];
            ijk[a->ao + n] = rao[u].ijk[n];
        }
    }
    if (orb && !isog_set_write_end(stream, set->orb)) return "out of device memory";
    MD_ASSERT(np == num_prims && nc == num_crit);

    // the densities as matrices (dform): D = sum of the terms' symmetrized products, in tiles, one per distinct field;
    // when every field is a density of products (no linear terms) and the local lists of the kernels hold every shell
    uint32_t num_dmat = 0;
    uint32_t fdm[MD_GTO_ISO_GPU_MAX_FIELDS] = {0};
    bool dform = dform_ok;
    for (uint32_t k = 0; k < num_fields && dform; ++k) if (first_of[k] == (int)k) num_dmat++;
    // in tiles of the AO pairs that meet, built on the device (isog_dmat_tiles); where they cannot be made, no D form. On the
    // host (md_gto_iso_gpu_density_create) the set is without them
    if (!stream) dform = false;
    if (dform && !isog_dmat_tiles(set, stream, basis, atom_xyz, atom_xyz_stride, fields, num_fields, first_of, fdm, num_dmat)) dform = false;
    if (!dform) num_dmat = 0;
    if (!num_dmat) set->dm_eps_exp = 0;
    if (factorless && !num_dmat && stream) return "the D form's matrices could not be made, which a set of more functions than the factored kernels hold, or with a density given as its tiles, needs";

    // per function column: the sum of |C| (the tails for the shells a box drops: isog_set_eps)
    for (uint32_t j = 0; j < nf; ++j) {
        double t = 0.0;
        for (uint32_t i = 0; i < nao; ++i) t += fabs((double)C[(size_t)i * stride + j]);
        set->colsum[j] = t;
    }

    bool up_ok = true;
#define ISOG_UP(mem, ptr, bytes) do { \
        const size_t nb_ = (bytes); \
        set->mem = isog_set_malloc(stream, nb_ > 0 ? nb_ : 16); \
        up_ok = up_ok && set->mem.gpu && (nb_ == 0 || isog_set_write(stream, set->mem, (ptr), nb_)); \
    } while (0)
    const md_gpu_ordering_t ordering = stream ? md_gpu_stream_set_ordering(stream, MD_GPU_ORDER_EXPLICIT) : MD_GPU_ORDER_IMPLICIT;     // each to memory of its own
    ISOG_UP(prims,   pr,    sizeof(md_gpu_float2) * num_prims);
    ISOG_UP(crit,    cr,    sizeof(md_gpu_float4) * num_crit);
    ISOG_UP(ao_nrm,  nrm,   sizeof(float) * nao);
    ISOG_UP(ao_ijk,  ijk,   sizeof(uint32_t) * nao);
    ISOG_UP(C,       C,     sizeof(float) * (size_t)nao * stride);
    ISOG_UP(terms,   terms, sizeof(isog_term_t) * num_terms);
    ISOG_UP(wts,     W,     sizeof(float) * (size_t)num_fields * 3 * stride);
    if (num_dmat) ISOG_UP(fdmat, fdm, sizeof(fdm));
    if (stream) md_gpu_stream_set_ordering(stream, ordering);
    if (!up_ok) return "out of device memory";
    if (num_dmat) {
        set->dprop = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(md_gpu_float4) * MD_GTO_ISO_GPU_MAX_FIELDS);
        if (!set->dprop.gpu) return "out of device memory";
    }
#undef ISOG_UP
    set->shell_box = isog_set_malloc(stream, sizeof(md_gpu_float4) * 2 * MD_MAX(1, MD_DIV_UP(nsh, ISOG_SHELL_BLOCK)));
    set->shells  = isog_set_malloc(stream, sizeof(isog_shell_t) * MD_MAX(1, nsh));
    set->fn_tail = isog_set_malloc(stream, sizeof(float) * MD_MAX(4, stride));
    if (!set->shell_box.gpu || !set->shells.gpu || !set->fn_tail.gpu) return "out of device memory";
    set->num_dmat = num_dmat;
    // the tiles' row sums (drs, and d_sraw), with the AO normalizations above
    if (num_dmat && !isog_dmat_rows(set, stream)) return "the D form's row sums could not be made";

    // per shell, the largest coefficient of its AOs over the set's functions (orbitals: coefficient screening)
    if (set->orbitals_only) {
        set->sh_cmax = (double*)calloc(nsh + 1, sizeof(double));
        if (!set->sh_cmax) return "out of memory";
        for (uint32_t k = 0; k < nsh; ++k) set->sh_cmax[k] = B->ao_shells[order[k]].weight;
    }
    // the shells, with their radii for the cutoff the set will be used at, and what goes with these
    if (!isog_set_current(stream, set)) return "the shells could not be uploaded";
    return NULL;
}

static md_gto_iso_gpu_set_t* isog_set_create(md_gpu_stream_t stream, const md_gto_basis_t* basis, const float* atom_xyz, size_t atom_xyz_stride,
                                             const md_gto_iso_field_t* const* fields, uint32_t num_fields, struct md_allocator_i* alloc, int eps_own);

// A set of one composite field (LOL, ELF) of densities given as their tiles: a set of the densities in the D form,
// spin s's as fields 1 + s K .. 1 + s K + K - 1 (K = 2, LOL: rho, tau; 5, ELF: rho, tau, grad rho), each part made of
// its spin's tiles by the localization kernels (iso_dloc_corners, iso_dloc_vertices), field 0 the composite (its
// root box the composite's: iso_composite_surface_box). The densities need their tiles on the device
// (md_gto_iso_field_set_gpu_dmat), both spins in one pattern.
static md_gto_iso_gpu_set_t* isog_set_create_comp_dmat(md_gpu_stream_t stream, const md_gto_iso_field_t* field, struct md_allocator_i* alloc) {
    const iso_composite_t* c = field->f.comp;
    const uint32_t K = c->kind == ISO_COMP_ELF ? 5u : 2u, ns = (uint32_t)c->num_spins;
    const md_gto_iso_field_t* parts[MD_GTO_ISO_GPU_MAX_FIELDS];
    parts[0] = c->owned[0];
    for (uint32_t s = 0; s < ns; ++s) for (uint32_t k = 0; k < K; ++k) parts[1 + s * K + k] = c->owned[2 * s];
    const iso_density_t* d = c->rho[0]->dens;
    md_gto_iso_gpu_set_t* set = isog_set_create(stream, &d->dbasis, d->dxyz, 0, parts, 1 + K * ns, alloc, 0);
    if (!set) return NULL;
    if (!set->factorless || set->num_dmat != ns) {
        MD_LOG_ERROR("md_gto_iso_gpu_set_create: LOL or ELF of tiles: the densities' set is not of their %u matrices in the D form", ns);
        md_gto_iso_gpu_set_destroy(stream, set);
        return NULL;
    }
    set->comp_kind = (uint32_t)c->kind;
    set->comp_spins = ns;
    set->comp_rho_min = c->rho_min;
    set->comp_d_min = c->d_min;
    set->host[0] = field->f;
    for (uint32_t k = 1; k < set->num_fields; ++k) set->host[k] = (iso_field_t){0};
    return set;
}

// A set of one composite field (LOL, ELF): its parts (isog_comp_layout) as fields 1 .., over the union of the
// density's basis and tau's, the composite field 0
static md_gto_iso_gpu_set_t* isog_set_create_comp(md_gpu_stream_t stream, const md_gto_iso_field_t* field, struct md_allocator_i* alloc) {
    const iso_composite_t* c = field->f.comp;
    isog_comp_build_t cb;
    const char* err = isog_comp_layout(&cb, c);
    if (!err && cb.ncol > isog_fn_cap) err = "more functions than the factored kernels hold (the CPU takes it)";
    if (err) {
        MD_LOG_ERROR("md_gto_iso_gpu_set_create: the composite field: %s", err);
        isog_comp_free(&cb);
        return NULL;
    }
    // the union basis: the density's AO shells, then tau's
    const iso_density_t* r = c->rho[0]->dens;
    const iso_density_t* t = c->tau[0]->dens;
    iso_density_t B = {0};
    B.num_ao_shells = r->num_ao_shells + t->num_ao_shells;
    B.ao_shells = (iso_ao_shell_t*)calloc((size_t)B.num_ao_shells + 1, sizeof(iso_ao_shell_t));
    if (!B.ao_shells) { isog_comp_free(&cb); MD_LOG_ERROR("md_gto_iso_gpu_set_create: out of memory"); return NULL; }
    memcpy(B.ao_shells, r->ao_shells, sizeof(iso_ao_shell_t) * (size_t)r->num_ao_shells);
    memcpy(B.ao_shells + r->num_ao_shells, t->ao_shells, sizeof(iso_ao_shell_t) * (size_t)t->num_ao_shells);
    for (int i = r->num_ao_shells; i < B.num_ao_shells; ++i) {
        B.ao_shells[i].ao     += r->num_ao;
        B.ao_shells[i].radial += (int)md_array_size(r->ao_radial);
    }
    md_array_push_array(B.ao_radial, r->ao_radial, md_array_size(r->ao_radial), md_get_heap_allocator());
    md_array_push_array(B.ao_radial, t->ao_radial, md_array_size(t->ao_radial), md_get_heap_allocator());
    B.num_ao = (int)cb.nao;
    iso_radial_init(&B);

    md_gto_iso_gpu_set_t* set = (md_gto_iso_gpu_set_t*)md_alloc(alloc, sizeof(md_gto_iso_gpu_set_t));
    if (!set) {
        MD_LOG_ERROR("md_gto_iso_gpu_set_create: out of memory");
        isog_basis_free(&B);
        isog_comp_free(&cb);
        return NULL;
    }
    memset(set, 0, sizeof(*set));
    set->alloc = alloc;
    set->num_shells = (uint32_t)B.num_ao_shells;
    set->num_ao = cb.nao;
    set->num_fn = cb.ncol;
    set->fn_stride = cb.ncol > 0 ? ((cb.ncol + 63u) / 64u) * 64u : 64u;
    set->num_fields = cb.num_fields;
    set->comp_kind = (uint32_t)c->kind;
    set->comp_spins = (uint32_t)c->num_spins;
    set->comp_rho_min = c->rho_min;
    set->comp_d_min = c->d_min;
    const md_gto_iso_field_t* fl[MD_GTO_ISO_GPU_MAX_FIELDS] = {field};
    int first_of[MD_GTO_ISO_GPU_MAX_FIELDS];
    for (int k = 0; k < MD_GTO_ISO_GPU_MAX_FIELDS; ++k) first_of[k] = k;
    md_temp_scope_t temp = md_temp_begin();
    err = isog_set_build(set, stream, temp, &B, NULL, NULL, 0, fl, first_of, false, &cb);
    md_temp_end(temp);
    isog_basis_free(&B);
    isog_comp_free(&cb);
    if (err) {
        MD_LOG_ERROR("md_gto_iso_gpu_set_create: %s", err);
        md_gto_iso_gpu_set_destroy(stream, set);
        return NULL;
    }
    return set;
}

// At most what the shells left out of a set (iso_ao_pick_t: n of them) add to an orbital anywhere. By the cells of a grid,
// edges of at least h: at a point the shells of its cell and the 26 around it add at most what they have, any other
// exp(-ISO_AO_DECAY h) of it; outside of the grid no more than at its nearest point. So it does not grow with the system.
static double isog_left_out(md_temp_scope_t temp, const float* p, size_t n) {
    if (!n) return 0.0;
    float lo[3] = { FLT_MAX, FLT_MAX, FLT_MAX }, hi[3] = { -FLT_MAX, -FLT_MAX, -FLT_MAX };
    for (size_t i = 0; i < n; ++i) for (int k = 0; k < 3; ++k) {
        lo[k] = MD_MIN(lo[k], p[4 * i + k]);
        hi[k] = MD_MAX(hi[k], p[4 * i + k]);
    }
    const double ext = MD_MAX(MD_MAX(hi[0] - lo[0], hi[1] - lo[1]), hi[2] - lo[2]), h = MD_MAX(16.0, ext / 32.0);
    size_t num[3];                  // cells, and one around them
    for (int k = 0; k < 3; ++k) num[k] = (size_t)((hi[k] - lo[k]) / h) + 3;
    const size_t step[3] = { 1, num[0], num[0] * num[1] }, total = step[2] * num[2];
    double* sum = md_temp_alloc_zero_array(temp, double, total);
    if (!sum) return DBL_MAX;
    double all = 0.0, most = 0.0;
    for (size_t i = 0; i < n; ++i) {
        size_t c = 0;
        for (int k = 0; k < 3; ++k) c += ((size_t)((p[4 * i + k] - lo[k]) / h) + 1) * step[k];
        sum[c] += p[4 * i + 3];
        all += p[4 * i + 3];
    }
    for (int k = 0; k < 3; ++k) {   // the sums of three along each axis
        for (size_t c = 0; c < total; ++c) {
            if (c / step[k] % num[k] == 0) for (double before = 0.0, *s = sum + c, *e = s + (num[k] - 1) * step[k]; s < e; s += step[k]) {
                const double at = *s;
                *s += before + s[step[k]];
                before = at;
            }
        }
    }
    for (size_t c = 0; c < total; ++c) most = MD_MAX(most, sum[c]);
    return (most + exp(-ISO_AO_DECAY * h) * all) * (1.0 + 1.0e-3);
}

// Per shell of the basis its largest coefficient over the orbitals, in temp; NULL when out of memory
static double* isog_shell_weights(md_temp_scope_t temp, const md_gto_basis_t* basis, const md_gto_iso_field_t* const* fields, uint32_t num_fields) {
    double* w = md_temp_alloc_zero_array(temp, double, (size_t)basis->num_shells + 1);
    for (uint32_t k = 0; k < num_fields && w; ++k) {
        const double* c = fields[k]->f.of->coeff;
        for (uint32_t s = 0; s < basis->num_shells; ++s) {
            const uint32_t l = basis->shells[s].l, nc = (l + 1) * (l + 2) / 2;
            double m = w[s];
            for (uint32_t n = 0; n < nc; ++n) m = MD_MAX(m, fabs(c[n]));
            w[s] = m;
            c += nc;
        }
    }
    return w;
}

// md_gto_iso_gpu_set_create but for the kernels. eps_own: the cutoff it is for, md_gto_iso_gpu_set_t.eps_own. No stream: of
// one orbital, or of one density and then only what it has of the basis, on the host
static md_gto_iso_gpu_set_t* isog_set_create(md_gpu_stream_t stream, const md_gto_basis_t* basis, const float* atom_xyz, size_t atom_xyz_stride,
                                             const md_gto_iso_field_t* const* fields, uint32_t num_fields, struct md_allocator_i* alloc, int eps_own) {
    if (!fields || !alloc || num_fields == 0 || num_fields > MD_GTO_ISO_GPU_MAX_FIELDS) {
        MD_LOG_ERROR("md_gto_iso_gpu_set_create: invalid arguments (1 to %d fields)", MD_GTO_ISO_GPU_MAX_FIELDS);
        return NULL;
    }
    for (uint32_t k = 0; k < num_fields; ++k) {
        if (!fields[k]) { MD_LOG_ERROR("md_gto_iso_gpu_set_create: field %u is NULL", k); return NULL; }
        if (fields[k]->f.comp && num_fields > 1) { MD_LOG_ERROR("md_gto_iso_gpu_set_create: field %u is a composite (md_gto_iso_field_create_lol, _elf), which must be the set's only field", k); return NULL; }
    }
    // a composite brings its own bases (its fields'), so basis and atom_xyz may be NULL for it
    if (fields[0]->f.comp) {
        return fields[0]->f.comp->tau[0] ? isog_set_create_comp(stream, fields[0], alloc) : isog_set_create_comp_dmat(stream, fields[0], alloc);
    }
    if (!basis || !atom_xyz) {
        MD_LOG_ERROR("md_gto_iso_gpu_set_create: invalid arguments (no basis)");
        return NULL;
    }
    if (stream && !isog_device) { MD_LOG_ERROR("md_gto_iso_gpu_set_create: md_gto_iso_gpu_initialize not called"); return NULL; }
    const uint32_t nao = (uint32_t)md_gto_basis_num_ao(basis);

    // A field given more than once (one density at several iso values) shares its functions
    int first_of[MD_GTO_ISO_GPU_MAX_FIELDS];
    for (uint32_t k = 0; k < num_fields; ++k) {
        first_of[k] = (int)k;
        for (uint32_t j = 0; j < k; ++j) if (fields[j] == fields[k]) { first_of[k] = (int)j; break; }
    }
    // the functions in all; a set of orbitals has no pair terms, so its functions need no alignment
    bool orbitals_only = true;
    for (uint32_t k = 0; k < num_fields; ++k) orbitals_only &= fields[k]->f.dens == NULL;
    const uint32_t align = orbitals_only ? 0u : 1u;
    uint32_t nf = 0;
    for (uint32_t k = 0; k < num_fields; ++k) {
        const md_gto_iso_field_t* fk = fields[k];
        if (first_of[k] != (int)k) continue;
        const uint32_t fao = fk->f.dens ? (uint32_t)fk->f.dens->num_ao : (uint32_t)fk->num_coeff;
        if (fao != nao) {
            MD_LOG_ERROR("md_gto_iso_gpu_set_create: field %u is over %u AOs, the basis has %u", k, fao, nao);
            return NULL;
        }
        nf = (nf + align) & ~align;
        nf += fk->f.dens ? (uint32_t)fk->f.dens->num_fn : 1u;
    }

    // the basis as contracted shells, and their radial functions; of orbitals only what reaches the cutoff
    size_t num_atoms;
    float* xyz = iso_pack_atoms(basis, atom_xyz, atom_xyz_stride, &num_atoms);
    if (!xyz) { MD_LOG_ERROR("md_gto_iso_gpu_set_create: out of memory"); return NULL; }
    iso_density_t B = {0};
    const int pick_eps_exp = orbitals_only ? eps_own ? eps_own : isog_eval_eps_exp : 0;
    double left_out = 0.0;
    {
        md_temp_scope_t temp = md_temp_begin();
        iso_ao_pick_t pick = { .eps = pow(10.0, -(double)pick_eps_exp) };
        if (orbitals_only) pick.weight = isog_shell_weights(temp, basis, fields, num_fields);
        // the shells' radial functions as the first orbital found them, if it was made of this basis
        const iso_orbital_t* o = fields[0]->f.of;
        const bool known = o && o->basis.num_shells == basis->num_shells && o->basis.num_primitives == basis->num_primitives
                        && memcmp(o->basis.shells, basis->shells, sizeof(md_gto_shell_t) * basis->num_shells) == 0
                        && memcmp(o->basis.alpha, basis->alpha, sizeof(float) * basis->num_primitives) == 0
                        && memcmp(o->basis.coeff, basis->coeff, sizeof(float) * basis->num_primitives) == 0;
        int* found = known ? NULL : md_temp_alloc_array(temp, int, (size_t)basis->num_shells + 1);
        if (known) md_array_push_array(B.ao_radial, o->ao_radial, md_array_size(o->ao_radial), md_get_heap_allocator());
        const bool basis_ok = (pick.weight || !orbitals_only) && (known || (found && iso_basis_radials(&B.ao_radial, found, basis)));
        if (basis_ok) iso_density_ao_shells(&B, basis, xyz, known ? o->radial : found, orbitals_only ? &pick : NULL);
        if (basis_ok) left_out = isog_left_out(temp, pick.left_out, md_array_size(pick.left_out) / 4);
        md_array_free(pick.left_out, md_get_heap_allocator());
        md_temp_end(temp);
        if (!basis_ok) { free(xyz); isog_basis_free(&B); MD_LOG_ERROR("md_gto_iso_gpu_set_create: unsupported basis"); return NULL; }
    }
    iso_radial_init(&B);
    // the D form (phi^T D phi): every field a density of products (no linear terms), the shell indices
    // of the local lists in 18 bits (d_ent: shell | first local AO << 18; the local AOs are a box's, at
    // most 16383 listed and DQ_CAP * 16 = 8192 used; a box with more is split or kept, as one with more
    // than D_LS shells). AOs are 32-bit throughout (the shells' first AO, the tiles' map).
    // With more functions than the factored kernels hold, the set has no functions at all and only the
    // D form runs.
    bool dform_ok = (uint32_t)B.num_ao_shells <= ISOG_DFORM_MAX_SHELLS;
    for (uint32_t k = 0; k < num_fields && dform_ok; ++k) {
        const iso_density_t* d = fields[k]->f.dens;
        if (!d) { dform_ok = false; break; }
        for (int t = 0; t < d->num_terms; ++t) if (d->terms[t].b < 0) dform_ok = false;
    }
    // a density given as its tiles (md_gto_iso_field_create_dmat) has no functions: its set runs the D form only
    bool any_tiles = false;
    for (uint32_t k = 0; k < num_fields; ++k) any_tiles |= fields[k]->f.dens && fields[k]->f.dens->dmat;
    const uint32_t fn_cap = isog_fn_cap;
    const bool factorless = (nf > fn_cap || any_tiles || !stream) && dform_ok;
    if ((nf > fn_cap || any_tiles) && !factorless) {
        if (any_tiles) {
            MD_LOG_ERROR("md_gto_iso_gpu_set_create: a density given as its tiles, and not every field a density of products, or more than %u shells (the D form)", ISOG_DFORM_MAX_SHELLS);
        } else {
            MD_LOG_ERROR("md_gto_iso_gpu_set_create: %u functions in all, more than %u, and not every field a density of products (the D form)", nf, fn_cap);
        }
        free(xyz);
        isog_basis_free(&B);
        return NULL;
    }
    if (factorless) nf = 0;

    md_gto_iso_gpu_set_t* set = (md_gto_iso_gpu_set_t*)md_alloc(alloc, sizeof(md_gto_iso_gpu_set_t));
    if (!set) {
        MD_LOG_ERROR("md_gto_iso_gpu_set_create: out of memory");
        free(xyz);
        isog_basis_free(&B);
        return NULL;
    }
    memset(set, 0, sizeof(*set));
    set->alloc = alloc;
    set->num_shells = (uint32_t)B.num_ao_shells;
    set->num_ao = (uint32_t)B.num_ao;
    set->basis_shells = basis->num_shells;
    set->basis_ao = nao;
    set->eps_own = eps_own;
    set->xyz = xyz;
    if (set->num_shells < basis->num_shells) {
        set->pick_eps_exp = pick_eps_exp;
        set->left_out = left_out;
    }
    set->num_fn = nf;
    set->num_fields = num_fields;
    set->orbitals_only = orbitals_only;
    // one field of one orbital: its column of C alone, a shell's coefficients together. The kernels of any other set read
    // tiles of 64 columns (as does iso_octree, which stands in for iso_octree_small on a device that cannot make it).
    const bool one_column = orbitals_only && nf == 1 && num_fields == 1 && (!stream || isog_kernel(ISOG_K_OCTREE_SMALL));
    set->fn_stride = one_column ? 1u : nf > 0 ? ((nf + 63u) / 64u) * 64u : 64u;
    set->factorless = factorless;

    md_temp_scope_t temp = md_temp_begin();
    const char* err = isog_set_build(set, stream, temp, &B, basis, atom_xyz, atom_xyz_stride, fields, first_of, dform_ok, NULL);
    md_temp_end(temp);
    isog_basis_free(&B);
    if (err) {
        MD_LOG_ERROR("md_gto_iso_gpu_set_create: %s", err);
        md_gto_iso_gpu_set_destroy(stream, set);
        return NULL;
    }
    return set;
}

md_gto_iso_gpu_set_t* md_gto_iso_gpu_set_create(md_gpu_stream_t stream, const md_gto_basis_t* basis, const float* atom_xyz, size_t atom_xyz_stride,
                                                const md_gto_iso_field_t* const* fields, uint32_t num_fields, struct md_allocator_i* alloc) {
    if (!stream) { MD_LOG_ERROR("md_gto_iso_gpu_set_create: invalid arguments (no stream)"); return NULL; }
    md_gto_iso_gpu_set_t* set = isog_set_create(stream, basis, atom_xyz, atom_xyz_stride, fields, num_fields, alloc, 0);
    if (!set) return NULL;
    // the kernels it is used with, here: an extraction, on whatever thread, then waits for no compiler
    const md_tick_t t0 = md_tick_now();
    const uint64_t had = md_atomic_load64(&isog_ktried);
    const bool ok = isog_set_kernels(set);
    const uint64_t made = md_atomic_load64(&isog_ktried) & ~had;
    if (made) MD_LOG_DEBUG("md_gto_iso_gpu_set_create: %u kernels made in %.1f ms", md_popcnt64(made), md_tick_to_milliseconds(md_tick_now() - t0));
    if (!ok) {
        md_gto_iso_gpu_set_destroy(stream, set);
        return NULL;
    }
    return set;
}

void md_gto_iso_gpu_set_destroy(md_gpu_stream_t stream, md_gto_iso_gpu_set_t* set) {
    if (!set) return;
    isog_set_free(stream, set->orb);
    isog_set_free(stream, set->shells); isog_set_free(stream, set->shell_box); isog_set_free(stream, set->prims); isog_set_free(stream, set->crit);
    isog_set_free(stream, set->ao_nrm); isog_set_free(stream, set->ao_ijk); isog_set_free(stream, set->C);
    isog_set_free(stream, set->terms); isog_set_free(stream, set->fn_tail); isog_set_free(stream, set->wts);
    if (stream) {
        md_gpu_free(stream, set->dm_store.gpu); md_gpu_free(stream, set->dmat_at.gpu);
        md_gto_gpu_dmat_destroy(stream, set->dm_own);
        md_gpu_free(stream, set->fdmat.gpu);
        md_gpu_free(stream, set->drs.gpu); md_gpu_free(stream, set->dprop.gpu); md_gpu_free(stream, set->dm_rows.gpu);
    }
    free(set->prof_shells);
    free(set->sh_radial); free(set->sh_src); free(set->radial); free(set->colsum); free(set->host_prims); free(set->sh_cmax);
    free(set->xyz);
    md_free(set->alloc, set, sizeof(*set));
}

// ---------------------------------------------------------------------------------------------
// Extraction
// ---------------------------------------------------------------------------------------------

// Tests: when set, the extraction copies its bricks, slots and corner values here.
typedef struct isog_debug_t {
    uint32_t  num_bricks, num_slots;
    uint32_t* bricks;       // 4 per brick: x, y, z, sheet mask
    uint32_t* slots;        // per brick
    float*    corners;      // 125 per slot
    double    origin[3];
    int       brick_level;
} isog_debug_t;
static isog_debug_t* isog_debug = NULL;

// [src, src + bytes) to dst (blocking). False, with dst untouched, when the copy cannot be made.
static bool isog_read(md_gpu_stream_t s, void* dst, md_gpu_addr_t src, size_t bytes) {
    if (!bytes) return true;
    md_gpu_mem_t m = md_gpu_malloc(s, MD_GPU_MEM_HOST_READ, bytes);
    if (!m.gpu) return false;
    const bool ok = md_gpu_copy(s, m.gpu, src, bytes);
    if (ok) {
        md_gpu_stream_sync(s);
        memcpy(dst, m.cpu, bytes);
    }
    md_gpu_free(s, m.gpu);
    return ok;
}

// BENCHMARK: the AOs of the shells that reach the box [lo, hi] (what a kernel lists for it)
static uint32_t isog_prof_box_aos(const md_gto_iso_gpu_set_t* set, const float lo[3], const float hi[3]) {
    uint32_t n = 0;
    for (uint32_t k = 0; k < set->num_shells; ++k) {
        const isog_shell_t* sh = &set->prof_shells[k];
        const float c[3] = {sh->c.x, sh->c.y, sh->c.z};
        float d2 = 0.0f;
        for (int ax = 0; ax < 3; ++ax) {
            const float d = fmaxf(fmaxf(lo[ax] - c[ax], c[ax] - hi[ax]), 0.0f);
            d2 += d * d;
        }
        if (d2 <= sh->c.w) n += sh->info.y;
    }
    return n;
}

// BENCHMARK: the AOs that reach the boxes of consecutive groups of gs points (xyz)
static void isog_prof_groups(const md_gto_iso_gpu_set_t* set, const float* xyz, size_t stride, uint32_t n, uint32_t gs,
                             uint64_t* ao_sum, uint32_t* count) {
    *ao_sum = 0;
    *count = 0;
    for (uint32_t g = 0; g < n; g += gs) {
        float lo[3] = {FLT_MAX, FLT_MAX, FLT_MAX}, hi[3] = {-FLT_MAX, -FLT_MAX, -FLT_MAX};
        for (uint32_t i = g; i < g + gs && i < n; ++i) {
            const float* p = xyz + stride * i;
            for (int ax = 0; ax < 3; ++ax) { lo[ax] = fminf(lo[ax], p[ax]); hi[ax] = fmaxf(hi[ax], p[ax]); }
        }
        *ao_sum += isog_prof_box_aos(set, lo, hi);
        (*count)++;
    }
}

static md_gpu_grid_t isog_groups(uint32_t n) {     // one group per item, split over y
    if (n == 0) return md_gpu_grid(0, 0, 0);
    return md_gpu_grid(n < 65535u ? n : 65535u, (n + 65534u) / 65535u, 1);
}

// A thread per item for the 64-wide kernels that index with item_1d (gto_iso_gpu.slang): iso_hash, the
// vertices' (newton, relax, comp_vertices, eval_orbital, bucket_*) and the points'. A grid's x holds at most
// 65535 groups, 4194240 items; past that the rows go over y (a 200k AO mesh has millions of vertices).
static md_gpu_grid_t isog_items(uint32_t n) {
    return isog_groups((uint32_t)(((uint64_t)n + 63u) / 64u));
}

// The set's cutoff and screening as switched (remade when the switch changed since the set was made). False
// when they could not be uploaded: nothing may then evaluate the set (its radii and tails may disagree).
static bool isog_set_current(md_gpu_stream_t s, const md_gto_iso_gpu_set_t* set) {
    const int screen = set->orbitals_only && set->sh_cmax;    // orbitals: a shell dropped where its largest coefficient times its AOs is below eps
    const int eps_exp = set->eps_own ? set->eps_own : isog_eval_eps_exp;
    if (set->eps_exp == eps_exp && set->screen == screen) return true;
    if (set->pick_eps_exp && eps_exp > set->pick_eps_exp) {     // a finer one than its shells were taken for: made again
        md_gto_iso_gpu_set_t* fresh = isog_set_create(s, &set->src[0]->f.of->basis, set->xyz, 0, set->src, set->num_fields, set->alloc, eps_exp);
        if (!fresh) return false;
        const md_gto_iso_gpu_set_t old = *set;
        *(md_gto_iso_gpu_set_t*)set = *fresh;
        ((md_gto_iso_gpu_set_t*)set)->eps_own = old.eps_own;
        *fresh = old;
        md_gto_iso_gpu_set_destroy(s, fresh);
        return true;
    }
    if (isog_set_eps(s, (md_gto_iso_gpu_set_t*)set, eps_exp, screen)) return true;
    MD_LOG_ERROR("md_gto_iso_gpu: the set's cutoff 1e-%d could not be uploaded", eps_exp);
    return false;
}

bool md_gto_iso_gpu_set_cutoff(md_gpu_stream_t stream, md_gto_iso_gpu_set_t* set, int eps_exp) {
    if (!set || (eps_exp != 0 && (eps_exp < 4 || eps_exp > 12))) {
        MD_LOG_ERROR("md_gto_iso_gpu_set_cutoff: the cutoff is 1e-4 to 1e-12 (4 to 12), or 0 for the switch's");
        return false;
    }
    // a D form in tiles holds the AO pairs that meet at the cutoff it was made for (and a margin): a tighter one
    // lists AOs whose pairs it does not have. Only the evaluation of a set past 1024 functions reads it (the
    // octree's bound reads it too, as when the switch changes after a set is made)
    const int eff = eps_exp ? eps_exp : isog_eval_eps_exp;
    if (set->factorless && set->dm_eps_exp && eff > set->dm_eps_exp) {
        MD_LOG_ERROR("md_gto_iso_gpu_set_cutoff: the set's densities are in tiles made for 1e-%d, not the 1e-%d asked for; make the set with the switch at that", set->dm_eps_exp, eff);
        return false;
    }
    set->eps_own = eps_exp;
    return isog_set_current(stream, set);
}

// Whether its corners and vertices are evaluated in the D form, phi^T D phi
static bool isog_set_dform(const md_gto_iso_gpu_set_t* set) {
    return set->num_dmat > 0 && (isog_dform || set->factorless || set->num_fn > ISOG_DFORM_FN * set->num_dmat);
}

// What every evaluation of the set reads: the basis, the functions (C), the fields' terms and the D form
static void isog_args_set(isog_args_t* a, const md_gto_iso_gpu_set_t* set) {
    a->num_shells = set->num_shells;
    a->num_ao     = set->num_ao;
    a->num_fn     = set->num_fn;
    a->fn_stride  = set->fn_stride;
    a->num_fields = set->num_fields;
    a->shells = set->shells.gpu; a->shell_box = set->shell_box.gpu; a->prims = set->prims.gpu; a->crit = set->crit.gpu;
    a->ao_nrm = set->ao_nrm.gpu; a->ao_ijk = set->ao_ijk.gpu; a->C = set->C.gpu; a->terms = set->terms.gpu;
    a->fn_tail = set->fn_tail.gpu;
    a->orb = set->orb.gpu;
    a->orb_c = set->orb.gpu ? set->orb.gpu + sizeof(isog_orb_t) * set->num_shells : 0;
    a->wts = set->wts.gpu;
    a->canon = set->canon ? 1u : 0u;
    a->dmat_at = set->dmat_at.gpu;
    a->fdmat = set->fdmat.gpu;
    a->num_dmat = set->num_dmat;
    a->dform = isog_set_dform(set) ? 1u : 0u;
    a->drs = set->drs.gpu;
    a->dm_nt = set->dm_nt;
    a->dm_fmt = set->dm_fmt;
    a->dm_tao = set->dm_tao;
    a->dm_map = set->dm_map;
    a->dprop = set->dprop.gpu;
    a->comp_kind = set->comp_kind;
    a->comp_spins = set->comp_spins;
    a->comp_rho_min = (float)set->comp_rho_min;
    a->comp_d_min = (float)set->comp_d_min;
    a->pass_reach = ISOG_PASS_REACH;
}

// The kernel that evaluates value and gradient at a list of vertices (vpos; vinfo.z the field; vdone 0 for the
// ones to evaluate) into vval, and how many vertices a group of it takes (0: a thread each, isog_items).
// 'project': a set of one orbital is evaluated and projected in one launch (iso_project_list_f1), as the
// extraction does; otherwise only evaluated.
//   orbitals:                          a thread per vertex, its field's one column of C (iso_eval_orbital)
//   densities as phi^T D phi (dform):  32 per group (iso_deval); LOL's and ELF's parts per spin 8 (iso_dloc_vertices)
//   canonical sets of > 64 functions:  the wide GEMM, 16 per group (iso_geval_w128, _w192, _y256)
//   otherwise:                         the tiled GEMM, 32 per group (iso_geval_f16, _f32, _f64)
typedef struct isog_vkernel_t {
    int      k;
    uint32_t per_group;
} isog_vkernel_t;

// The tiled and the wide GEMM by a set's function count: the corners' kernel, the vertices' is GEVAL_* - GCORN_*
// further on. The wide one -1 where there is none (fewer than 65 functions, or not canonical).
// isog_corner_cols: the columns its GEMM works through, its width times its passes (64 where the work is not by
// columns: one function, the D form).
// Each width the fastest in its band, measured against its neighbours (the extraction's total, the densities of the N
// highest occupied orbitals; isosurface r41-r43), as a fraction of the other's time: at N <= 16 tiled 16 0.88-0.95 of
// 32's (M4 Pro, GTX 1060, HD 530); at 17-32 tiled 32 0.71-0.81 of 64's (the same three); at 65-128 w128 0.64-0.67 of
// y256's; at 129-192 w192 0.80-0.86 of y256's and 0.72-0.75 of w128's two passes; past 192 y256 0.64-0.90 of the
// passes of w128 or w192 (N to 1024; the wide ones on the M4 Pro and the GTX 1060). Tiled 64 is the only one for sets
// of more than 32 functions that are not canonical. At N 96 w128 took 0.80 of tiled 64's time on the M4 Pro, 0.99 on
// the GTX 1060, but 1.27 on the HD 530: by the count alone, w128.
static int isog_tiled_corners(uint32_t nf) {
    return nf <= 16 ? ISOG_K_GCORN_F16 : nf <= 32 ? ISOG_K_GCORN_F32 : ISOG_K_GCORN_F64;
}
static int isog_wide_corners(const md_gto_iso_gpu_set_t* set, uint32_t nf) {
    if (!set->canon || nf <= 64u) return -1;
    const int k = nf <= 128 ? ISOG_K_GCORN_W128 : nf <= 192 ? ISOG_K_GCORN_W192 : ISOG_K_GCORN_Y256;
    return isog_kernel(k) ? k : -1;
}

// The kernel of the octree's last levels, down to the bricks, by a Taylor model over each node (iso_octree_model): one
// orbital's. -1 for other sets: their bricks are not tested, the corners decide
static int isog_model_kernel(const md_gto_iso_gpu_set_t* set) {
    return isog_model_levels > 0 && isog_set_one(set) && isog_kernel(ISOG_K_OMODEL) ? ISOG_K_OMODEL : -1;
}

// The kernel of the octree's levels: for densities the D form's bound (of the density its tiles hold, which is the one the
// factored evaluation gives, so either evaluation goes with it); above the levels of one orbital's model (isog_model_kernel)
// the shells' sizes; a thread per shell for at most 4 functions; else the functions' ranges in groupshared memory
static int isog_octree_kernel(const md_gto_iso_gpu_set_t* set) {
    if (set->num_dmat > 0) return ISOG_K_ODFORM;
    if (isog_model_kernel(set) >= 0 && isog_kernel(ISOG_K_OSIZE)) return ISOG_K_OSIZE;
    return set->num_fn <= 4 && isog_kernel(ISOG_K_OCTREE_SMALL) ? ISOG_K_OCTREE_SMALL : ISOG_K_OCTREE;
}

// The corners' kernel:
//   one orbital:                       four points per thread (iso_corners_list_f1v4); not one density of one orbital,
//                                      which is squared
//   densities as phi^T D phi (dform):  iso_dcorners, 128 points per group; LOL and ELF: their parts per spin, 32
//                                      (iso_dloc_corners)
//   canonical sets of > 64 functions:  the wide GEMM, 64 points per group
//   otherwise:                         the tiled GEMM, 128 points per group
static int isog_corner_kernel(const md_gto_iso_gpu_set_t* set, bool dform) {
    if (dform) return set->comp_kind ? ISOG_K_DLOC_CORN : ISOG_K_DCORN;
    if (isog_set_one(set)) return ISOG_K_CLIST_F1V4;
    const int kw = isog_wide_corners(set, set->num_fn);
    return kw >= 0 ? kw : isog_tiled_corners(set->num_fn);
}

static uint32_t isog_corner_cols(const md_gto_iso_gpu_set_t* set, bool dform) {
    uint32_t fc = 64u;
    switch (isog_corner_kernel(set, dform)) {
        case ISOG_K_CLIST_F1V4: case ISOG_K_DCORN: case ISOG_K_DLOC_CORN: return 64u;
        case ISOG_K_GCORN_F16:  fc = 16u;  break;
        case ISOG_K_GCORN_F32:  fc = 32u;  break;
        case ISOG_K_GCORN_W128: fc = 128u; break;
        case ISOG_K_GCORN_W192: fc = 192u; break;
        case ISOG_K_GCORN_Y256: fc = 256u; break;
        default: break;
    }
    return fc * ((set->num_fn + fc - 1) / fc);
}

static isog_vkernel_t isog_vertex_kernel(const md_gto_iso_gpu_set_t* set, bool dform, bool project) {
    if (project && isog_set_one(set)) return (isog_vkernel_t){ISOG_K_PROJ1, 128u};
    if (set->orbitals_only) return (isog_vkernel_t){ISOG_K_EVAL1, 0u};
    if (dform) return set->comp_kind ? (isog_vkernel_t){ISOG_K_DLOC_VERT, 8u} : (isog_vkernel_t){ISOG_K_DEVAL, 128u};
    const uint32_t nf = set->num_fn;
    const int kw = isog_wide_corners(set, nf);
    if (kw >= 0 && isog_kernel(kw + (ISOG_K_GEVAL_W128 - ISOG_K_GCORN_W128))) return (isog_vkernel_t){kw + (ISOG_K_GEVAL_W128 - ISOG_K_GCORN_W128), 16u};
    return (isog_vkernel_t){isog_tiled_corners(nf) + (ISOG_K_GEVAL_F16 - ISOG_K_GCORN_F16), 32u};
}

// APPROXIMATE: whether its corners are found by a seed and a flood (GTO_ISO_FLOOD): every field (2), or sets of densities
// whose maxima are at the atoms (md_gto_iso_field_set_maxima_at_atoms) and whose every weight is >= 0 (1): each piece of
// their surfaces holds an atom, whose brick is a seed. LOL and ELF have seeds of their own (GTO_ISO_FLOOD_COMP)
static bool isog_set_floods(const md_gto_iso_gpu_set_t* set) {
    if (!isog_flood) return false;
    if (set->comp_kind) return isog_flood_comp && !isog_corner_model;
    for (uint32_t k = 0; k < set->num_fields && isog_flood == 1; ++k) {
        const md_gto_iso_field_t* f = set->src[k];
        const iso_density_t* d = f ? f->f.dens : NULL;
        if (!d || !f->maxima_at_atoms || !isog_density_psd(d)) return false;
    }
    return true;
}

// LOL and ELF of tiles, D positive semidefinite: whether the corners are decided by the model first (iso_comp_model)
static bool isog_set_models(const md_gto_iso_gpu_set_t* set) {
    bool model = isog_corner_model != 0 && set->comp_kind != 0 && isog_set_dform(set);
    for (uint32_t u = 0; u < set->num_dmat; ++u) model = model && set->d_psd[u];
    return model;
}

// Makes the kernels which the set's extractions and evaluations launch, as the switches are: the ones every extraction
// launches, and those chosen for it. False when one of the former cannot be made; of the latter, its use fails.
static bool isog_set_kernels(const md_gto_iso_gpu_set_t* set) {
    static const int every[] = {
        ISOG_K_GRID, ISOG_K_SCAN, ISOG_K_OEMIT, ISOG_K_HASH, ISOG_K_OWNERS, ISOG_K_POINTS, ISOG_K_CORNERS_FILL, ISOG_K_CELLS,
        ISOG_K_QUADS, ISOG_K_RELAX, ISOG_K_NEWTON, ISOG_K_SEDGES, ISOG_K_SVERTS, ISOG_K_BCOUNT, ISOG_K_BSCAN, ISOG_K_BVERTS, ISOG_K_BTRIS,
    };
    bool ok = true;
    for (size_t i = 0; i < MD_COUNTOF(every); ++i) ok = isog_kernel(every[i]) && ok;
    const bool dform = isog_set_dform(set);
    isog_kernel(isog_octree_kernel(set));
    isog_model_kernel(set);
    isog_kernel(isog_corner_kernel(set, dform));
    isog_kernel(isog_vertex_kernel(set, dform, true).k);
    if (set->comp_kind) {
        isog_kernel(ISOG_K_COMP_CORNERS);
        isog_kernel(ISOG_K_COMP_VERTS);
        if (isog_set_models(set)) isog_kernel(ISOG_K_COMP_MODEL);
    } else {        // evaluated at points too
        isog_kernel(isog_vertex_kernel(set, dform, false).k);
        isog_kernel(ISOG_K_PLOAD);
        isog_kernel(ISOG_K_PSTORE);
    }
    if (isog_set_floods(set)) {
        isog_kernel(ISOG_K_FSEED);
        isog_kernel(ISOG_K_FFACE);
        isog_kernel(ISOG_K_FFINISH);
        if (isog_flood_atoms) isog_kernel(ISOG_K_FATOMS);
        if (dform && !set->comp_kind && isog_between && isog_flood == 1 && isog_flood_atoms) isog_kernel(ISOG_K_BETWEEN);
    }
    return ok;
}

static void isog_stage(md_gpu_stream_t s, const md_gto_iso_gpu_desc_t* desc, md_gto_iso_gpu_mesh_t* out, int stage, md_tick_t* t) {
    if (!desc->time_stages) return;
    md_gpu_stream_sync(s);
    const md_tick_t now = md_tick_now();
    out->seconds[stage] += md_tick_to_seconds(now - *t);
    *t = now;
}

// ---------------------------------------------------------------------------------------------
// BENCHMARK (temporary, branch gto-iso-gpu-opt): the step by step profile (md_gto_iso_gpu_profile_set)
// ---------------------------------------------------------------------------------------------

static md_gto_iso_gpu_profile_t* isog_prof = NULL;
static md_tick_t isog_prof_tick;

void md_gto_iso_gpu_profile_set(md_gto_iso_gpu_profile_t* profile) { isog_prof = profile; }

void md_gto_iso_gpu_switches(md_gto_iso_gpu_switches_t* out) {
    if (!out) return;
    out->eval_eps_exp = isog_eval_eps_exp;
    out->dform = isog_dform != 0;
    out->flood = isog_flood;
    out->corner_model = isog_corner_model != 0;
}

void md_gto_iso_gpu_switches_set(const md_gto_iso_gpu_switches_t* in) {
    if (!in) return;
    if (in->eval_eps_exp >= 4 && in->eval_eps_exp <= 12) isog_eval_eps_exp = in->eval_eps_exp;
    isog_dform = in->dform;
    if (in->flood >= 0 && in->flood <= 2) isog_flood = in->flood;
    isog_corner_model = in->corner_model;
}

// The revision and the switches the extraction runs with, as one line
static const char* md_gto_iso_gpu_profile_variant(void) {
    // the switches first: the revision's history is long, and they must not be cut off with it
    static char buf[1024];
    snprintf(buf, sizeof(buf), "dform %d flood %d corner_model %d eval_eps 1e-%d | %s", isog_dform, isog_flood, isog_corner_model, isog_eval_eps_exp, ISOG_REVISION);
    return buf;
}

// Waits for the GPU and appends a step: the time since the previous one. Returns its index (or ~0u).
static uint32_t isog_mark(md_gpu_stream_t s, const char* name, uint32_t items, uint32_t aux) {
    if (!isog_prof) return ~0u;
    md_gpu_stream_sync(s);
    const md_tick_t now = md_tick_now();
    const uint32_t i = isog_prof->num_steps;
    if (i < MD_GTO_ISO_GPU_PROFILE_CAP) {
        md_gto_iso_gpu_profile_step_t* st = &isog_prof->step[i];
        st->name = name;
        st->ms = md_tick_to_seconds(now - isog_prof_tick) * 1e3;
        st->items = items;
        st->aux = aux;
        isog_prof->num_steps = i + 1;
    }
    isog_prof_tick = now;
    return i < MD_GTO_ISO_GPU_PROFILE_CAP ? i : ~0u;
}

static void isog_mark_set(uint32_t i, uint32_t items, uint32_t aux) {
    if (!isog_prof || i >= isog_prof->num_steps) return;
    isog_prof->step[i].items = items;
    isog_prof->step[i].aux = aux;
}

// What happened since the previous mark is not timed (profile-only readbacks)
static void isog_mark_skip(md_gpu_stream_t s, const char* name) {
    if (!isog_prof) return;
    md_gpu_stream_sync(s);
    const md_tick_t now = md_tick_now();
    const double ms = md_tick_to_seconds(now - isog_prof_tick) * 1e3;
    isog_prof->skip_ms += ms;
    uint32_t i = 0;
    while (i < isog_prof->num_skip && strcmp(isog_prof->skip[i].name, name) != 0) ++i;
    if (i == isog_prof->num_skip && i < 16) { isog_prof->skip[i].name = name; isog_prof->skip[i].ms = 0.0; isog_prof->skip[i].n = 0; isog_prof->num_skip++; }
    if (i < 16) { isog_prof->skip[i].ms += ms; isog_prof->skip[i].n++; }
    isog_prof_tick = now;
}

// BENCHMARK: kernel i is launched in this extraction (the profile lists the driver's statistics of it)
static void isog_used(int i) {
    if (isog_prof && i >= 0 && i < ISOG_K_COUNT) isog_prof->kernels_used |= 1ull << i;
}

static void isog_prof_begin(md_gpu_stream_t s) {
    if (!isog_prof) return;
    isog_prof->num_steps = 0;
    isog_prof->skip_ms = 0.0;
    isog_prof->num_skip = 0;
    isog_prof->kernels_used = 0;
    isog_prof->brick_ao_sum = 0;
    isog_prof->brick_ao_max = 0;
    isog_prof->corner_cols = 0;
    isog_prof->corner_points = 0;
    isog_prof->cgroup_ao_sum = 0; isog_prof->cgroup_count = 0; isog_prof->cgroup_size = 0;
    isog_prof->vgroup_ao_sum = 0; isog_prof->vgroup_count = 0; isog_prof->vgroup_size = 0;
    isog_prof->brick_surf = 0; isog_prof->brick_in = 0; isog_prof->brick_out = 0;
    md_gpu_stream_sync(s);
    double best = 1e30;
    for (int i = 0; i < 8; ++i) {
        const md_tick_t t0 = md_tick_now();
        md_gpu_stream_sync(s);
        best = fmin(best, md_tick_to_seconds(md_tick_now() - t0) * 1e3);
    }
    isog_prof->wait_ms = best;
    isog_prof_tick = md_tick_now();
}

// Vertices still moving (vdone == 0) and the 64-vertex groups holding any of them (profile only)
static void isog_prof_active(md_gpu_stream_t s, md_gpu_addr_t vdone, uint32_t nv, uint32_t* out_active, uint32_t* out_groups) {
    *out_active = 0;
    *out_groups = 0;
    if (!isog_prof || nv == 0) return;
    md_temp_scope_t temp = md_temp_begin();
    uint32_t* d = md_temp_alloc_array(temp, uint32_t, nv);
    if (d && isog_read(s, d, vdone, sizeof(uint32_t) * nv)) {
        for (uint32_t g = 0; g < nv; g += 64) {
            uint32_t n = 0;
            for (uint32_t k = g; k < g + 64 && k < nv; ++k) n += d[k] == 0;
            *out_active += n;
            *out_groups += n > 0;
        }
    }
    md_temp_end(temp);
    isog_mark_skip(s, "vertices moving: read");
}

size_t md_gto_iso_gpu_profile_print(const md_gto_iso_gpu_profile_t* p, char* buf, size_t cap) {
    if (!buf || cap == 0) return 0;
    buf[0] = '\0';
    if (!p) return 0;
    size_t len = 0;
#define ISOG_PR(...) do { if (len < cap) { const int n_ = snprintf(buf + len, cap - len, __VA_ARGS__); if (n_ > 0) len += (size_t)n_; } } while (0)
    enum { MAXN = 64 };
    const char* name[MAXN];
    uint32_t cnt[MAXN];
    double ms[MAXN];
    uint64_t items[MAXN], aux[MAXN];
    int nn = 0;
    double total = 0.0;
    for (uint32_t i = 0; i < p->num_steps; ++i) {
        const md_gto_iso_gpu_profile_step_t* st = &p->step[i];
        int k = 0;
        while (k < nn && strcmp(name[k], st->name) != 0) ++k;
        if (k == nn) {
            if (nn == MAXN) continue;
            name[k] = st->name; cnt[k] = 0; ms[k] = 0.0; items[k] = 0; aux[k] = 0;
            nn++;
        }
        cnt[k]++;
        ms[k] += st->ms;
        items[k] += st->items;
        aux[k] += st->aux;
        total += st->ms;
    }
    ISOG_PR("    %-26s %4s %9s %9s %11s %11s\n", "step", "n", "ms", "-waits", "items", "aux");
    for (int k = 0; k < nn; ++k) {
        const double w = ms[k] - cnt[k] * p->wait_ms;
        ISOG_PR("    %-26s %4u %9.3f %9.3f %11llu %11llu\n", name[k], cnt[k], ms[k], w > 0.0 ? w : 0.0, (unsigned long long)items[k], (unsigned long long)aux[k]);
    }
    ISOG_PR("    %-26s %4u %9.3f %9.3f   (one empty wait: %.3f ms)\n", "all", p->num_steps, total, fmax(0.0, total - p->num_steps * p->wait_ms), p->wait_ms);
    ISOG_PR("    %-26s %4s %9.3f   (between the steps, in none: the profile's readbacks and statistics, and what ran\n"
            "    %-26s %4s %9s    since the step before them)\n", "left out", "", p->skip_ms, "", "", "");
    for (uint32_t i = 0; i < p->num_skip && i < 16; ++i)
        ISOG_PR("      %-24s %4u %9.3f\n", p->skip[i].name, p->skip[i].n, p->skip[i].ms);
    // work: the corner GEMM's multiply-adds (points x reaching AOs x function columns), the octree's
    for (int k = 0; k < nn; ++k) {
        const double w = fmax(1e-6, ms[k] - cnt[k] * p->wait_ms);
        if (strncmp(name[k], "corners (", 9) == 0 && items[k] > 0) {
            const double cols = (double)p->corner_cols;
            // the points evaluated per brick: 128 threads' worth, or those left after sharing (counted)
            const double pts = p->corner_points ? (double)p->corner_points / (double)items[k] : 128.0;
            // dform (no columns): A^2 / 2 per point for A AOs reaching the brick (the group's list is longer)
            const double fma = cols > 0.0 ? pts * (double)p->brick_ao_sum * cols : pts * 0.5 * (double)p->brick_ao_sq;
            ISOG_PR("    corners: %.1f AOs reach a brick (max %u of %u), %.1f points evaluated per brick, %u functions%s: %.3g multiply-adds, %.1f G/s\n",
                    (double)p->brick_ao_sum / (double)items[k], p->brick_ao_max, p->num_ao, pts, p->num_fn, cols > 0.0 ? "" : " (as D: A^2/2)",
                    fma, fma / (w * 1e6));
        }
        if (strncmp(name[k], "corners (", 9) == 0 && items[k] > 0 && p->brick_surf + p->brick_in + p->brick_out > 0) {
            ISOG_PR("    corner bricks: %u with surface cells, %u without (all corners inside %u, outside %u)\n",
                    p->brick_surf, p->brick_in + p->brick_out, p->brick_in, p->brick_out);
        }
        if (strncmp(name[k], "corners (", 9) == 0 && items[k] > 0 && p->cgroup_count > 0) {
            ISOG_PR("    corner groups: %.1f AOs reach a group of %u points (%u groups)\n",
                    (double)p->cgroup_ao_sum / (double)p->cgroup_count, p->cgroup_size, p->cgroup_count);
        }
        if (strcmp(name[k], "vertex eval") == 0 && p->vgroup_count > 0) {
            ISOG_PR("    vertex groups: %.1f AOs reach a group of %u vertices (%u groups)\n",
                    (double)p->vgroup_ao_sum / (double)p->vgroup_count, p->vgroup_size, p->vgroup_count);
        }
        if (strcmp(name[k], "octree level") == 0 && items[k] > 0 && (p->kernels_used & (1ull << ISOG_K_ODFORM))) {
            ISOG_PR("    octree (dform): %llu nodes, about 4 A^2 multiply-adds each for A AOs reaching a node\n", (unsigned long long)items[k]);
        } else if (strcmp(name[k], "octree level") == 0 && items[k] > 0) {
            const double fma = (double)items[k] * (double)p->num_ao * (double)p->fn_stride * 5.0;
            ISOG_PR("    octree: %llu nodes x %u AOs x %u function columns x 5: %.3g multiply-adds, %.1f G/s\n",
                    (unsigned long long)items[k], p->num_ao, p->fn_stride, fma, fma / (w * 1e6));
        }
    }
    // per pass: vertices still moving at each evaluation (and the groups holding them)
    ISOG_PR("    variant: %s\n", md_gto_iso_gpu_profile_variant());
    ISOG_PR("    eval passes, moving vertices (groups):");
    int col = 0;
    for (uint32_t i = 0; i < p->num_steps; ++i) {
        if (strcmp(p->step[i].name, "vertex eval") != 0) continue;
        if (col && col % 8 == 0) ISOG_PR("\n%42s", "");
        ISOG_PR(" %u (%u)", p->step[i].items, p->step[i].aux);
        col++;
    }
    ISOG_PR("\n");
    ISOG_PR("    octree levels, nodes in -> kept (ms):");
    for (uint32_t i = 0; i < p->num_steps; ++i) {
        if (strcmp(p->step[i].name, "octree level") != 0) continue;
        ISOG_PR(" %u->%u (%.2f)", p->step[i].items, p->step[i].aux, p->step[i].ms);
    }
    ISOG_PR("\n");
    // the main kernels as the driver compiled them (registers, shared memory: what limits occupancy)
    for (int i = 0; i < ISOG_K_COUNT; ++i) {
        md_gpu_kernel_info_t ki;
        if (!(p->kernels_used & (1ull << i)) || !isog_k[i] || !md_gpu_kernel_info(isog_k[i], &ki) || !ki.stats[0]) continue;
        ISOG_PR("    kernel %s (%u threads): %s\n", isog_kdesc[i]().label, ki.group_size[0] * ki.group_size[1] * ki.group_size[2], ki.stats);
    }
#undef ISOG_PR
    return len < cap ? len : cap - 1;
}

// ---------------------------------------------------------------------------------------------
// The extraction as a job: the host steps through it, and where it needs a count from the device it
// copies the count to host-readable memory, records a sync and returns; md_gto_iso_gpu_job_poll takes
// the count once the sync has passed and issues the work after it.
// ---------------------------------------------------------------------------------------------

// How much an extraction made, the next one's room: from frame to frame of a trajectory, and between the orbitals of a
// molecule, it differs little. With room for a quarter more than last time an extraction need not wait for its counts,
// and is one submission; one that needs more finds out at its end, and is made again with the waits.
// For sets of one orbital: others take tens of milliseconds, which three waits do not add to.
typedef struct isog_guess_key_t {
    uint32_t num_shells, num_ao, sheets;        // of the basis
    float    iso, cell, split_tol;
} isog_guess_key_t;

typedef struct isog_guess_t {
    uint32_t bricks, vertices, quads, split;
} isog_guess_t;

#define ISOG_GUESSES 16
static struct { isog_guess_key_t key; isog_guess_t most; } isog_guesses[ISOG_GUESSES];
static uint32_t isog_guess_next;            // the entry the next new key takes

static bool isog_guess_get(const isog_guess_key_t* key, isog_guess_t* out) {
    if (!isog_guess || !isog_guess_mutex_ok) return false;
    bool found = false;
    md_mutex_lock(&isog_guess_mutex);
    for (int i = 0; i < ISOG_GUESSES && !found; ++i) {
        found = isog_guesses[i].most.bricks && memcmp(&isog_guesses[i].key, key, sizeof(*key)) == 0;
        if (found) *out = isog_guesses[i].most;
    }
    md_mutex_unlock(&isog_guess_mutex);
    if (!found) return false;
    uint32_t* n = &out->bricks;
    for (int i = 0; i < 4; ++i) n[i] = isog_guess == 2 ? n[i] / 2 + 1 : n[i] + n[i] / 4 + 256;
    return true;
}

// The most there was, less a sixteenth of itself every time there is less
static void isog_guess_put(const isog_guess_key_t* key, const isog_guess_t* made) {
    if (!made->bricks || !isog_guess_mutex_ok) return;
    md_mutex_lock(&isog_guess_mutex);
    int at = 0;
    while (at < ISOG_GUESSES && memcmp(&isog_guesses[at].key, key, sizeof(*key)) != 0) ++at;
    if (at == ISOG_GUESSES) {
        at = (int)(isog_guess_next++ % ISOG_GUESSES);
        isog_guesses[at].key = *key;
        isog_guesses[at].most = (isog_guess_t){0};
    }
    uint32_t* n = &isog_guesses[at].most.bricks;
    const uint32_t* m = &made->bricks;
    for (int i = 0; i < 4; ++i) n[i] = MD_MAX(m[i], n[i] - n[i] / 16);
    md_mutex_unlock(&isog_guess_mutex);
}

enum {
    ISOG_J_OCTREE,          // issue the octree (an attempt) and the bricks' slots, then read their counts
    ISOG_J_OCTREE_READ,     // the brick and slot counts: retry with more room, or on
    ISOG_J_BRICKS,          // the corners' buffers, the hash
    ISOG_J_PASS,            // a pass of the corners (one, or the flood's rounds)
    ISOG_J_FLOOD_READ,      // the bricks the next round adds
    ISOG_J_NETS,            // count the cells, then read the vertex count
    ISOG_J_NETS_READ,       // the vertex count: the vertices; with split_tol the edges to split, then read their count
    ISOG_J_SPLIT_READ,      // the new vertices, or none
    ISOG_J_OUTPUT,          // the output, then read the final counts (and the mesh)
    ISOG_J_FINAL_READ,      // the final counts, the buckets: the mesh's ranges
    ISOG_J_MESH_READ,       // the rest of the mesh's host copy, when more triangles came than the first copy held
    ISOG_J_DONE,
    ISOG_J_FAILED,
};

#define ISOG_JOB_ALLOCS 64
#define ISOG_JOB_FETCH  8
#define ISOG_JOB_MARKS  128

// The device memory a job keeps for all its attempts: the fields, the counters, the grid
#define ISOG_JOB_OWN 3

struct md_gto_iso_gpu_job_t {
    md_gpu_stream_t s;
    const md_gto_iso_gpu_set_t* set;
    md_gto_iso_gpu_desc_t desc;
    md_gto_iso_gpu_mesh_t out;
    int   stage;
    float progress;
    // device memory the job owns, freed at its end (recorded on the stream: the GPU may still use it)
    md_gpu_addr_t alloc[ISOG_JOB_ALLOCS];
    uint32_t num_alloc;
    // the readback in flight: copies into one host-readable buffer, then to their destinations
    bool          fetching, fetch_keep;
    md_gpu_mem_t  fetch_mem, kept;     // kept: a readback kept as the mesh's host copy
    size_t        mesh_off[3];         // in it: the positions, normals and indices
    uint32_t      idx_copied;          // indices it holds
    md_gpu_sync_t fetch_sync;
    uint32_t      num_fetch;
    void*         fetch_dst[ISOG_JOB_FETCH];
    size_t        fetch_off[ISOG_JOB_FETCH], fetch_bytes[ISOG_JOB_FETCH];
    // the extraction, across its waits
    md_tick_t t_start, ts;
    uint32_t F, root_mask;
    int L, Lt, l0, attempt;
    double origin[3];
    isog_field_t fields[MD_GTO_ISO_GPU_MAX_FIELDS];
    isog_args_t a;
    bool cdform, flood;
    uint32_t cap, nb, ctr[12], cn[12], level_step[10];
    md_gpu_addr_t nodes[2], counts, bricks, bslot;
    md_gpu_uint4* bl;
    uint32_t* slot;
    uint32_t nslots, nkept, hcap;
    uint32_t pass, flood_rounds, flood_bricks, points_all, next;
    bool     second;               // the round's second half: of the points between, the undecided
    uint32_t nv, nsplit, cap_q;     // the vertices, those the split adds
    // the counts guessed: these (and nb, nslots) are room for as many then, until the final counts are read
    bool             guessable, guessed;
    isog_guess_key_t key;
    isog_guess_t     guess;
    uint32_t bk[128];
    // progress: markers recorded after chunks of the long launches, each the progress once it has passed
    md_gpu_sync_t mark_sync[ISOG_JOB_MARKS];
    float         mark_val[ISOG_JOB_MARKS];
    uint32_t      mark_head, mark_tail;
    uint32_t      chunks;          // the corner and vertex launches in this many chunks (1: whole)
    bool          blocking;        // md_gto_iso_gpu_extract's: nobody watches the progress (the watchdog does)
};

static md_gpu_addr_t isog_jalloc(md_gto_iso_gpu_job_t* j, size_t bytes) {
    if (j->num_alloc >= ISOG_JOB_ALLOCS) return 0;
    const md_gpu_mem_t m = md_gpu_malloc(j->s, MD_GPU_MEM_DEVICE, bytes ? bytes : 16);
    if (m.gpu) j->alloc[j->num_alloc++] = m.gpu;
    return m.gpu;
}

static void isog_jfree(md_gto_iso_gpu_job_t* j, md_gpu_addr_t p) {
    for (uint32_t i = 0; i < j->num_alloc; ++i) {
        if (j->alloc[i] == p) {
            md_gpu_free(j->s, p);
            j->alloc[i] = j->alloc[--j->num_alloc];
            return;
        }
    }
}

// A copy of [src, src + bytes) to dst, made with the next isog_jfetch. Every add takes the next slot, of no
// bytes too: the callers find their copies in fetch_off by the order of their adds.
static void isog_jfetch_add(md_gto_iso_gpu_job_t* j, void* dst, md_gpu_addr_t src, size_t bytes) {
    MD_ASSERT(j->num_fetch < ISOG_JOB_FETCH);
    if (j->num_fetch >= ISOG_JOB_FETCH) return;
    j->fetch_dst[j->num_fetch] = dst;
    j->fetch_off[j->num_fetch] = (size_t)src;      // the source until isog_jfetch
    j->fetch_bytes[j->num_fetch] = bytes;
    j->num_fetch++;
}

// Copies what was added to host-readable memory and records the sync the host waits for
static bool isog_jfetch(md_gto_iso_gpu_job_t* j) {
    size_t total = 0;
    for (uint32_t i = 0; i < j->num_fetch; ++i) total += (j->fetch_bytes[i] + 15) & ~(size_t)15;
    j->fetch_mem = md_gpu_malloc(j->s, MD_GPU_MEM_HOST_READ, total ? total : 16);
    if (!j->fetch_mem.gpu) { j->num_fetch = 0; return false; }
    size_t off = 0;
    bool ok = true;
    for (uint32_t i = 0; i < j->num_fetch; ++i) {
        if (j->fetch_bytes[i]) ok = ok && md_gpu_copy(j->s, j->fetch_mem.gpu + off, (md_gpu_addr_t)j->fetch_off[i], j->fetch_bytes[i]);
        j->fetch_off[i] = off;
        off += (j->fetch_bytes[i] + 15) & ~(size_t)15;
    }
    if (!ok) {      // stream-ordered: after whatever copies were made
        md_gpu_free(j->s, j->fetch_mem.gpu);
        j->fetch_mem = (md_gpu_mem_t){0};
        j->num_fetch = 0;
        return false;
    }
    j->fetch_sync = md_gpu_stream_record(j->s);
    j->fetching = true;
    return true;
}

// The readback has passed: its bytes to their destinations
static void isog_jfetch_take(md_gto_iso_gpu_job_t* j) {
    for (uint32_t i = 0; i < j->num_fetch; ++i) {
        if (j->fetch_dst[i] && j->fetch_bytes[i]) memcpy(j->fetch_dst[i], (const char*)j->fetch_mem.cpu + j->fetch_off[i], j->fetch_bytes[i]);
    }
    if (j->fetch_keep) j->kept = j->fetch_mem;
    else md_gpu_free(j->s, j->fetch_mem.gpu);
    j->fetch_mem = (md_gpu_mem_t){0};
    j->num_fetch = 0;
    j->fetching = false;
    j->fetch_keep = false;
}

static void isog_job_fail(md_gto_iso_gpu_job_t* j, const char* msg) {
    if (msg) MD_LOG_ERROR("%s", msg);
    md_gto_iso_gpu_mesh_free(j->s, &j->out);
    j->stage = ISOG_J_FAILED;
}

// The progress, never back
static void isog_jprog(md_gto_iso_gpu_job_t* j, float v) {
    if (v > j->progress) j->progress = v;
}

// A progress marker: the work issued so far is at 'value' once this sync has passed
// A chunk's end: its own submission either way (the marks full: submitted without one).
static void isog_jmark(md_gto_iso_gpu_job_t* j, float value) {
    if (j->mark_tail - j->mark_head >= ISOG_JOB_MARKS) { md_gpu_stream_flush(j->s); return; }
    const uint32_t i = j->mark_tail++ % ISOG_JOB_MARKS;
    j->mark_sync[i] = md_gpu_stream_record(j->s);
    j->mark_val[i] = value;
}

// The markers passed: their progress
static void isog_jmarks_take(md_gto_iso_gpu_job_t* j) {
    while (j->mark_head != j->mark_tail) {
        const uint32_t i = j->mark_head % ISOG_JOB_MARKS;
        if (!md_gpu_sync_is_complete(j->mark_sync[i])) break;
        if (j->mark_val[i] > j->progress) j->progress = j->mark_val[i];
        j->mark_head++;
    }
}

// A launch of 'groups' groups in the job's chunks (direct grid), each followed by a marker, the progress
// going from p0 to p1 over them; whole when the job is not chunked. node_index adds group_base.
static void isog_jlaunch_n(md_gto_iso_gpu_job_t* j, md_gpu_kernel_t k, isog_args_t args, uint32_t groups, uint32_t chunks, float p0, float p1) {
    const uint32_t n = chunks > 1 ? chunks : 1;
    uint32_t per = (groups + n - 1) / n;
    if (per > 65535u) per = 65535u;     // one row of groups a chunk: the grid's y adds no groups past it
    if (n == 1 || per == 0) {
        MD_GPU_LAUNCH(j->s, k, isog_groups(groups), args);
        return;
    }
    const uint32_t m = (groups + per - 1) / per;
    for (uint32_t c = 0; c < m; ++c) {
        args.group_base = c * per;
        const uint32_t g = groups - c * per < per ? groups - c * per : per;
        MD_GPU_LAUNCH(j->s, k, md_gpu_grid(g, 1, 1), args);
        isog_jmark(j, p0 + (p1 - p0) * (float)(c + 1) / (float)m);
    }
}
static void isog_jlaunch(md_gto_iso_gpu_job_t* j, md_gpu_kernel_t k, isog_args_t args, uint32_t groups, float p0, float p1) {
    isog_jlaunch_n(j, k, args, groups, j->chunks, p0, p1);
}

// The same for a launch whose groups the device counts: whole with the grid that is in grid_out already, in chunks each with
// one from count_in (iso_grid), 'expect' groups expected, the last chunk taking whatever is left
static void isog_jlaunch_indirect(md_gto_iso_gpu_job_t* j, md_gpu_kernel_t k, isog_args_t args, uint32_t expect, float p0, float p1) {
    md_gpu_stream_t s = j->s;
    const uint32_t n = j->chunks > 1 ? j->chunks : 1;
    uint32_t per = (expect + n - 1) / n;
    if (per > 65535u) per = 65535u;
    if (n == 1 || per == 0) {
        md_gpu_launch_indirect(s, k, args.grid_out, &args, sizeof(args));
        return;
    }
    const uint32_t m = (expect + per - 1) / per;
    for (uint32_t c = 0; c < m; ++c) {
        args.group_base = c * per;
        args.grid_max = c + 1 < m ? per : 0xFFFFFFFFu;     // the last: the rest, however many
        MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_GRID), md_gpu_grid(1, 1, 1), args);
        md_gpu_launch_indirect(s, k, args.grid_out, &args, sizeof(args));
        isog_jmark(j, p0 + (p1 - p0) * (float)(c + 1) / (float)m);
    }
}

// The v.count vertices of v onto the surface: Newton steps (desc.project_iterations), then their normals
static void isog_jproject(md_gto_iso_gpu_job_t* j, isog_args_t v, float p0, float p1) {
    md_gpu_stream_t s = j->s;
    const md_gto_iso_gpu_set_t* set = j->set;
    const uint32_t nv = v.count;
    const uint32_t iters = j->desc.project_iterations;
    const uint32_t nparts = set->comp_kind ? set->num_fields - 1u : 0u;
    // the job's chunks are for all its vertices: fewer (the split's), as many less, each as long
    const uint32_t chunks = MD_MAX(1u, (uint32_t)((uint64_t)j->chunks * nv / j->nv));
    // one orbital: the projection in one launch, a group of 128 vertices through every iteration
    // (iso_project_list_f1); other sets of orbitals: a thread per vertex (iso_eval_orbital); densities
    // (and sets with any): the tiled GEMM, 32 vertices (4 channels each) per group, the wide one for
    // canonical sets of more than 64 functions, 16 per group; or the D form, 128 per group
    const isog_vkernel_t vk = isog_vertex_kernel(set, v.dform != 0u, true);
    md_gpu_kernel_t k_eval = isog_kernel(vk.k);
    isog_used(vk.k);
    // the evaluation's groups (0: a thread per vertex)
    const uint32_t n_eval_groups = vk.per_group ? (nv + vk.per_group - 1) / vk.per_group : 0u;
    const md_gpu_grid_t g_vert = isog_items(nv);
    const md_gpu_grid_t g_eval = n_eval_groups ? isog_groups(n_eval_groups) : g_vert;
    if (vk.k == ISOG_K_PROJ1) {
        v.level = iters;
        isog_jlaunch_n(j, k_eval, v, n_eval_groups, chunks, p0, p1);
        isog_mark(s, "vertex project (fused)", nv, 0);
        return;
    }
    // an evaluation and a step per iteration; converged vertices are flagged and skipped (they no
    // longer move, so their values stay valid for the final normals)
    md_gpu_memset(s, v.vdone, 0, sizeof(uint32_t) * nv);
    for (uint32_t it = 0; it <= iters; ++it) {
        uint32_t act, grp;
        isog_prof_active(s, v.vdone, nv, &act, &grp);
        if (nparts && v.dform) {
            // a composite in the D form: every part per spin, with its gradient, into vsub (8
            // vertices per group), then field 0's from them. In chunks of at most 1024 groups (8192
            // vertices at four points each), every iteration: one launch over a million vertices
            // ran past Windows' 2 s watchdog on a GTX 1060 (the protein's ELF).
            const uint32_t nc = MD_MAX(chunks, (n_eval_groups + 1023u) / 1024u);
            const float q0 = p0 + (p1 - p0) * (float)it / (float)(iters + 1), q1 = p0 + (p1 - p0) * (float)(it + 1) / (float)(iters + 1);
            isog_jlaunch_n(j, k_eval, v, n_eval_groups, nc, q0, q1);
            MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_COMP_VERTS), isog_items(nv), v);
            isog_used(ISOG_K_COMP_VERTS);
        } else if (nparts) {
            // a composite: each part's values into its own vsub, then field 0's from them
            for (uint32_t pt = 0; pt < nparts; ++pt) {
                isog_args_t vp = v;
                vp.vfield = pt + 2u;     // field pt + 1
                vp.vval = v.vsub + sizeof(md_gpu_float4) * (size_t)v.comp_stride * pt;
                const float q0 = p0 + (p1 - p0) * (float)pt / (float)nparts, q1 = p0 + (p1 - p0) * (float)(pt + 1) / (float)nparts;
                if (it == 0 && n_eval_groups) isog_jlaunch_n(j, k_eval, vp, n_eval_groups, chunks, q0, q1);
                else MD_GPU_LAUNCH(s, k_eval, g_eval, vp);
            }
            MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_COMP_VERTS), isog_items(nv), v);
            isog_used(ISOG_K_COMP_VERTS);
        } else if (it == 0 && n_eval_groups) isog_jlaunch_n(j, k_eval, v, n_eval_groups, chunks, p0, p1);
        else MD_GPU_LAUNCH(s, k_eval, g_eval, v);
        isog_mark(s, "vertex eval", act, grp);
        v.mode = it == iters ? 1u : 0u;     // 1: the normals; 0: a step (one predicted far below the tolerance ends the vertex)
        MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_NEWTON), g_vert, v);
        isog_mark(s, v.mode == 1u ? "vertex normals" : "vertex newton", act, 0);
    }
}

// Runs the job from its stage until it waits for a readback, is done, or fails
static void isog_job_step(md_gto_iso_gpu_job_t* j) {
    md_gpu_stream_t s = j->s;
    const md_gto_iso_gpu_set_t* set = j->set;
    const md_gto_iso_gpu_desc_t* desc = &j->desc;
    md_gto_iso_gpu_mesh_t* out = &j->out;
    const uint32_t F = j->F;
    const int L = j->L;
    const double h = desc->cell_size;
    isog_args_t* ap0 = &j->a;
#define a (*ap0)
    while (!j->fetching && j->stage != ISOG_J_DONE && j->stage != ISOG_J_FAILED) {
        switch (j->stage) {
        case ISOG_J_OCTREE: {
            // ---- octree, one launch per level sized by the previous level's count; retried with more room
            const uint32_t cap = j->cap;
            j->nodes[0] = isog_jalloc(j, sizeof(md_gpu_uint4) * cap);
            j->nodes[1] = isog_jalloc(j, sizeof(md_gpu_uint4) * cap);
            j->counts = isog_jalloc(j, sizeof(uint32_t) * (L + 2));
            j->bslot = isog_jalloc(j, sizeof(uint32_t) * ((size_t)cap + 1));     // the bricks' first slots
            if (!j->nodes[0] || !j->nodes[1] || !j->counts || !j->bslot) { isog_job_fail(j, "md_gto_iso_gpu_extract: octree overflow or out of device memory"); break; }
            // One orbital: the last levels, the bricks' too, by a Taylor model over each node, which costs less than
            // the corners of the bricks it drops. Else the bricks' level is not tested (but a root that is one): every child
            // of a node of the last tested level is a brick, with its parent's sheet bits, and the corners decide (for less
            // than the bound costs). A superset of the bricks, so no cell is missed.
            const int kb = isog_model_kernel(set);
            const int Lt = kb >= 0 || L == 0 ? L : L - 1;
            // the first tested level l0, its nodes every node of the levels above (siblings together, in
            // Morton order), with the root's sheet bits
            const bool dform = set->num_dmat > 0;
            const int l0 = Lt > 0 ? MD_MIN(kb >= 0 || dform ? ISOG_OCTREE_START_ONE : ISOG_OCTREE_START, Lt) : 0;
            const int lt = dform ? isog_dform_levels ? MD_MAX(MD_MIN(Lt - (isog_dform_levels - 1), ISOG_ODFORM_FINEST), l0) : Lt + 1 : l0;     // the first tested; every node above is kept
            const uint32_t olaunches = dform ? MD_DIV_UP(set->num_ao, ISOG_ODFORM_AOS) : 1;
            j->Lt = Lt;
            j->l0 = l0;
            uint32_t num0 = 1;
            {
                md_gpu_uint4 lv[512];
                uint32_t nl = 1;
                const uint32_t root_mask = j->root_mask;
                lv[0] = (md_gpu_uint4){0, 0, 0, root_mask};
                for (int l = 0; l < l0; ++l) {
                    md_gpu_uint4 nx[512];
                    for (uint32_t i = 0; i < nl; ++i)
                        for (uint32_t c = 0; c < 8; ++c)
                            nx[8 * i + c] = (md_gpu_uint4){lv[i].x * 2 + (c & 1), lv[i].y * 2 + ((c >> 1) & 1), lv[i].z * 2 + (c >> 2), root_mask};
                    nl *= 8;
                    memcpy(lv, nx, sizeof(md_gpu_uint4) * nl);
                }
                num0 = nl;
                uint32_t cn[ISOG_MAX_BRICK_LEVEL + 2] = {0};
                cn[l0] = nl;
                const md_gpu_ordering_t ord = md_gpu_stream_set_ordering(s, MD_GPU_ORDER_EXPLICIT);      // each to memory of its own
                const bool up = md_gpu_upload(s, j->nodes[l0 & 1], lv, sizeof(md_gpu_uint4) * nl) && md_gpu_upload(s, j->counts, cn, sizeof(uint32_t) * (L + 2)) &&
                                md_gpu_upload(s, a.fields, j->fields, sizeof(j->fields)) && md_gpu_memset(s, a.counters, 0, sizeof(uint32_t) * 12);
                md_gpu_stream_set_ordering(s, ord);
                if (!up) {
                    isog_job_fail(j, "md_gto_iso_gpu_extract: the octree's first level could not be uploaded");
                    break;
                }
            }
            isog_mark(s, "octree setup", 0, 0);
            bool ok = true;
            for (int l = l0; l <= Lt; ++l) {
                const bool by_model = kb >= 0 && l > L - isog_model_levels;
                isog_args_t o = a;
                o.level = (uint32_t)l;
                o.nodes_in  = j->nodes[l & 1];
                o.nodes_out = j->nodes[(l + 1) & 1];
                o.count_in  = j->counts + sizeof(uint32_t) * l;
                o.count_out = j->counts + sizeof(uint32_t) * (l + 1);
                o.cap = cap;
                const int ko = by_model ? kb : isog_octree_kernel(set);
                if (!isog_have(ko)) { ok = false; break; }
                const uint32_t per_group = by_model ? ISOG_MODEL_GROUP : dform ? ISOG_ODFORM_GROUP * olaunches : 1;
                for (uint32_t i = 0; i < olaunches && l >= lt; ++i) {
                    o.grid_max = i;         // iso_octree_dform: launch i of grid_mul takes every grid_mul-th family
                    o.grid_mul = olaunches;
                    if (l == l0) MD_GPU_LAUNCH(s, isog_kernel(ko), isog_groups(MD_DIV_UP(num0, per_group)), o);
                    else         md_gpu_launch_indirect(s, isog_kernel(ko), a.grid_out, &o, sizeof(o));
                    isog_used(ko);
                }
                // what they leave, in order, and the grid of the next level's launch
                o.mode = l == Lt ? 1u : 0u;
                o.brick_slot = j->bslot;
                o.grid_div = kb >= 0 && l + 1 > L - isog_model_levels ? ISOG_MODEL_GROUP : dform ? ISOG_ODFORM_GROUP * olaunches : 1;
                MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_OEMIT), md_gpu_grid(1, 1, 1), o);
                j->level_step[l] = isog_mark(s, "octree level", 0, 0);
            }
            if (!ok) { isog_job_fail(j, "md_gto_iso_gpu_extract: octree overflow or out of device memory"); break; }
            if (isog_prof) {    // nodes per level: in, and kept (children appended, 8 per kept node above the bricks)
                uint32_t cn[12] = {0};
                isog_read(s, cn, j->counts, sizeof(uint32_t) * (L + 2));
                for (int l = l0; l <= Lt; ++l) isog_mark_set(j->level_step[l], cn[l], l < L ? cn[l + 1] / 8 : cn[l + 1]);
                isog_mark_skip(s, "octree counts: read");
            }
            j->bricks = j->nodes[(Lt + 1) & 1];
            if (j->guessed) {
                md_gpu_stream_flush(s);         // the GPU on it while the rest is recorded
                j->nb = j->nslots = j->guess.bricks;
                j->chunks = 1;
                j->stage = ISOG_J_BRICKS;
                break;
            }
            isog_jfetch_add(j, &j->nb, j->counts + sizeof(uint32_t) * (Lt + 1), sizeof(uint32_t));
            isog_jfetch_add(j, j->ctr, a.counters, sizeof(j->ctr));
            if (!isog_jfetch(j)) { isog_job_fail(j, "md_gto_iso_gpu_extract: out of device memory"); break; }
            j->stage = ISOG_J_OCTREE_READ;
            isog_jprog(j, 0.05f);
        } break;

        case ISOG_J_OCTREE_READ: {
            isog_mark(s, "readback: brick count", j->nb, 0);
            if (j->ctr[3] || j->nb > j->cap) {
                if (++j->attempt < 4) {     // more room, and again
                    isog_jfree(j, j->nodes[0]);
                    isog_jfree(j, j->nodes[1]);
                    isog_jfree(j, j->counts);
                    isog_jfree(j, j->bslot);
                    j->cap *= 4;
                    j->nb = 0;
                    j->stage = ISOG_J_OCTREE;
                    break;
                }
                isog_job_fail(j, "md_gto_iso_gpu_extract: octree overflow or out of device memory");
                break;
            }
            isog_stage(s, desc, out, MD_GTO_ISO_GPU_STAGE_OCTREE, &j->ts);
            // A long octree means a long extraction: its corner and vertex launches then go in chunks, each
            // followed by a progress marker (and a point where other work, the rendering, can get the GPU).
            // The octree is a tenth to a quarter of an extraction: a chunk every 2 ms of it, about 10-20 ms of
            // work each. A quick one (under 4 ms) is not split: the markers would cost more than they tell.
            // The GEMMs' work grows with their columns as the octree's does not: as many chunks again for every
            // 64 columns past the first 64 (a canonical set of 512 functions in passes of 128: 8 times), so that
            // no chunk runs long enough for a watchdog on a slow GPU (Windows' 2 s: a GTX 1060 lost the device on
            // the protein's 512 functions in one launch). The blocking extraction too: nobody watches its
            // progress, the watchdog does.
            {
                const double oms = md_tick_to_seconds(md_tick_now() - j->t_start) * 1e3;
                uint32_t n = (oms < 4.0 || isog_prof) ? 1u : (uint32_t)(oms / 2.0);
                if (n > 32) n = 32;
                const uint32_t cols = isog_corner_cols(set, j->cdform);
                if (n > 1 && cols > 64u) n *= (cols + 63u) / 64u;
                // a composite (LOL, ELF) in the D form evaluates per point every part with its gradient, at the
                // point and three steps from it (iso_dloc_corners): eight times the work of a density's, as many
                // chunks (the protein's ELF lost a GTX 1060 where its density did not)
                if (n > 1 && j->cdform && set->comp_kind) n *= 8u;
                if (n > 256) n = 256;
                if (isog_chunks > 0) n = (uint32_t)isog_chunks;
                j->chunks = n;
            }
            // the bricks in Morton order and their slots, all on the device; the counts sized what follows
            j->nslots = j->ctr[4];
            j->nkept = j->ctr[8];     // the bricks may keep their sibling slots: rejected ones have no sheet bits
            out->num_bricks = j->nkept;
            out->num_corner_slots = j->nslots;
            j->stage = ISOG_J_BRICKS;
            isog_jprog(j, 0.15f);
        } break;

        case ISOG_J_BRICKS: {
            const uint32_t nb = j->nb, nslots = j->nslots;
            const double* origin = j->origin;
            if (isog_prof || isog_debug) {    // the bricks and their slots on the host: the profile's and the tests' only
                // held across the job's waits (polls), so on the heap rather than in a temp scope
                j->bl = (md_gpu_uint4*)malloc(sizeof(md_gpu_uint4) * (nb + 1));
                j->slot = (uint32_t*)malloc(sizeof(uint32_t) * (nb + 1));
                if (!j->bl || !j->slot) { isog_job_fail(j, "md_gto_iso_gpu_extract: out of memory (the profile's or the tests' brick list)"); break; }
                if (!isog_read(s, j->bl, j->bricks, sizeof(md_gpu_uint4) * nb) || !isog_read(s, j->slot, j->bslot, sizeof(uint32_t) * nb)) {
                    isog_job_fail(j, "md_gto_iso_gpu_extract: the brick list could not be read back");
                    break;
                }
                isog_mark_skip(s, "brick list: read");
            }
            const md_gpu_uint4* bl = j->bl;
            if (isog_prof && bl) {    // BENCHMARK: the AOs that reach each brick (what the corner kernels list), not timed
                uint64_t sum = 0, sq = 0;
                uint32_t mx = 0;
                const float he = (float)h;
                for (uint32_t b = 0; b < nb; ++b) {
                    if (bl[b].w == 0) continue;
                    const float blo[3] = {(float)origin[0] + (float)(bl[b].x * 4u) * he, (float)origin[1] + (float)(bl[b].y * 4u) * he, (float)origin[2] + (float)(bl[b].z * 4u) * he};
                    const float bhi[3] = {blo[0] + 4.0f * he, blo[1] + 4.0f * he, blo[2] + 4.0f * he};
                    const uint32_t n = isog_prof_box_aos(set, blo, bhi);
                    sum += n;
                    sq += (uint64_t)n * n;
                    mx = n > mx ? n : mx;
                }
                isog_prof->brick_ao_sum = sum;
                isog_prof->brick_ao_sq = sq;
                isog_prof->brick_ao_max = mx;
                isog_prof->num_ao = set->num_ao;
                isog_prof->num_fn = set->num_fn;
                isog_prof->fn_stride = set->fn_stride;
                isog_prof->orbitals_only = set->orbitals_only;
                isog_mark_skip(s, "bricks' AOs: host");
            }
            a.bricks = j->bricks;
            a.count = nb;
            a.count_at = j->counts + sizeof(uint32_t) * (j->Lt + 1);
            a.brick_slot = j->bslot;
            uint32_t hcap = 64;
            while (hcap < 2 * nb) hcap <<= 1;
            j->hcap = hcap;
            a.hash_mask = hcap - 1;
            a.hash_keys = isog_jalloc(j, sizeof(uint32_t) * hcap);
            a.hash_vals = isog_jalloc(j, sizeof(uint32_t) * hcap);
            a.corners   = isog_jalloc(j, sizeof(float) * 125 * ((size_t)nslots + 1));
            a.cell_vert = isog_jalloc(j, sizeof(uint32_t) * 128 * ((size_t)nslots + 1));
            a.plist = isog_jalloc(j, sizeof(uint32_t) * 125 * ((size_t)nb + 1));
            // per brick: counts, then offsets (ordered lists). Allocated either way: llvmpipe may load it in a
            // branch not taken
            a.scan  = isog_jalloc(j, sizeof(uint32_t) * ((size_t)nb + 1));
            a.bstate = isog_jalloc(j, sizeof(uint32_t) * ((size_t)nb + 1));     // flood: per brick, its round
            a.batom = isog_jalloc(j, sizeof(uint32_t) * ((size_t)nb + 1));      // flood: per brick, whether an atom is near
            a.owner = isog_jalloc(j, sizeof(uint32_t) * 8 * ((size_t)nb + 1));
            if (!a.scan || !a.bstate || !a.batom || !a.owner || !a.brick_slot || !a.hash_keys || !a.hash_vals || !a.corners || !a.cell_vert || !a.plist) {
                isog_job_fail(j, "md_gto_iso_gpu_extract: out of device memory or buffer overflow");
                break;
            }
            isog_jprog(j, 0.2f);
            if (nb == 0) {
                isog_stage(s, desc, out, MD_GTO_ISO_GPU_STAGE_CORNERS, &j->ts);
                j->stage = ISOG_J_NETS;
                break;
            }
            md_gpu_memset(s, a.hash_keys, 0, sizeof(uint32_t) * hcap);
            MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_HASH), isog_items(nb), a);
            isog_args_t ow = a;
            ow.mode = j->flood || (j->cdform && isog_set_models(set)) ? 1u : 0u;     // iso_points counts then
            MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_OWNERS), isog_items(nb), ow);
            isog_mark(s, "hash", nb, hcap);
            // the points to evaluate, listed brick by brick; then 256 of them per group. APPROXIMATE: seed and
            // flood (GTO_ISO_FLOOD): pass 0 the bricks' corners, then the seeds (and the bricks holding an atom),
            // then round by round the bricks across faces with a sign change; else one pass over every brick
            j->pass = 0;
            j->second = false;
            j->flood_rounds = j->flood_bricks = j->points_all = 0;
            j->stage = ISOG_J_PASS;
        } break;

        case ISOG_J_PASS: {
            const uint32_t nb = j->nb, pass = j->pass, nfn = set->num_fn;
            // a density's round in two: every second point, then of those between (iso_corners_between) the undecided
            const bool between = j->flood && j->cdform && !set->comp_kind && pass > 0 && isog_between && isog_flood == 1 && isog_flood_atoms;
            const bool second = between && j->second;
            const bool flood = j->flood, cdform = j->cdform;
            const uint32_t nkept = j->nkept, nslots = j->nslots;
            const double* origin = j->origin;
            const md_gpu_uint4* bl = j->bl;
            if (pass > 0) md_gpu_memset(s, a.counters + sizeof(uint32_t) * 5, 0, sizeof(uint32_t));
            if (second) {
                isog_args_t ab = a;
                ab.level = pass;
                MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_BETWEEN), isog_groups(nb), ab);
                isog_used(ISOG_K_BETWEEN);
                isog_mark(s, "corners: between", nb, 0);
            }
            const bool model = cdform && isog_set_models(set) && isog_have(ISOG_K_COMP_MODEL);
            if (model) {
                isog_jlaunch(j, isog_kernel(ISOG_K_COMP_MODEL), a, nb, 0.2f, 0.45f);
                isog_used(ISOG_K_COMP_MODEL);
                isog_mark(s, "corners: model", nkept, 0);
            }
            const int kc = isog_corner_kernel(set, cdform);
            const bool gemm = kc != ISOG_K_CLIST_F1V4;
            const bool wide = kc == ISOG_K_GCORN_W128 || kc == ISOG_K_GCORN_W192 || kc == ISOG_K_GCORN_Y256;
            const bool cloc = kc == ISOG_K_DLOC_CORN;
            if (!isog_have(kc)) { isog_job_fail(j, "md_gto_iso_gpu_extract: a corner kernel is missing"); break; }
            const uint32_t per_group = cloc ? 32 : wide ? 64 : gemm ? 128 : 256;     // points
            isog_args_t ap = a;
            // shared corners (mode 1): a brick's high-face corners from the neighbour that owns them
            ap.mode = 1u;
            const uint32_t half = flood && set->comp_kind ? 256u : 0u;      // a composite's seeds by every second point
            if (flood) { ap.mode |= (pass == 0 ? 16u : 8u) | half; ap.level = pass; }
            if (model || second) ap.mode |= 32u;
            else if (between) ap.mode |= 128u;
            // in the order of the bricks: the counts, their prefix sum, then the points at the offsets
            // (iso_owners' where every brick evaluates all it owns)
            ap.mode |= 2u;
            ap.grid_div = per_group;        // the scan leaves the corners' grid
            if (flood || model) MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_POINTS), isog_groups(nb), ap);
            MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_SCAN), md_gpu_grid(1, 1, 1), ap);
            isog_used(ISOG_K_SCAN);
            ap.mode = (ap.mode & ~2u) | 4u;
            MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_POINTS), isog_groups(nb), ap);
            isog_mark(s, "corners: point list", nb, 0);
            isog_args_t ac = a;
            ac.count_in = a.counters + sizeof(uint32_t) * 5;
            ac.cap = 0;
            ac.grid_mul = 1;
            ac.grid_div = per_group;
            {   // in chunks when the job is long: the points expected (about 70 a brick evaluated in full, as the
                // profile counts them; a brick's corners in the flood's first pass), the progress spread over them
                const uint32_t nbp = !flood ? nkept : pass == 0 ? nb : pass == 1 ? j->next : j->next;
                const uint64_t pts = (uint64_t)nbp * (flood && pass == 0 ? 8u : second ? 4u : between ? 12u : 70u);
                const uint32_t expect = (uint32_t)((pts + ac.grid_div - 1) / ac.grid_div);
                const float p0 = j->progress < 0.15f ? 0.15f : j->progress;
                const float p1 = !flood ? 0.6f : pass == 0 ? 0.2f : pass == 1 ? 0.55f : p0 + 0.5f * (0.6f - p0);
                isog_jlaunch_indirect(j, isog_kernel(kc), ac, (flood && pass == 0 && !half) ? 0u : expect, p0, p1);
            }
            isog_used(kc);
            uint32_t fc = 0;
            const char* kn = "";
            switch (kc) {
                case ISOG_K_CLIST_F1V4: fc = 1;  kn = "corners (list f1 x4)"; break;
                case ISOG_K_GCORN_F16:  fc = 16; kn = "corners (gemm f16)"; break;
                case ISOG_K_GCORN_F32:  fc = 32; kn = "corners (gemm f32)"; break;
                case ISOG_K_DCORN:     fc = 0;  kn = "corners (dform)"; break;
                case ISOG_K_DLOC_CORN: fc = 0;  kn = "corners (dform, LOL/ELF parts)"; break;
                case ISOG_K_GCORN_W128: fc = 128; kn = "corners (gemm w128)"; break;
                case ISOG_K_GCORN_W192: fc = 192; kn = "corners (gemm w192)"; break;
                case ISOG_K_GCORN_Y256: fc = 256; kn = "corners (gemm y256)"; break;
                default:                fc = 64; kn = "corners (gemm f64)"; break;
            }
            if (isog_prof) isog_prof->corner_cols = fc ? fc * ((nfn + fc - 1) / fc) : 0;
            const uint32_t ck = isog_mark(s, kn, nkept, nslots);
            if (isog_prof && flood) {   // aux: the lattice points evaluated, summed over the passes
                uint32_t c8[8];
                isog_read(s, c8, a.counters, sizeof(c8));
                j->points_all += c8[5];
                isog_mark_set(ck, nkept, c8[5]);
                isog_prof->corner_points = j->points_all;
                if (pass == 1) {
                    // the boxes of the groups the corner kernel takes (consecutive points of the list)
                    const uint32_t np = c8[5];
                    md_temp_scope_t temp = md_temp_begin();
                    uint32_t* pl = md_temp_alloc_array(temp, uint32_t, np + 1);
                    float* px = md_temp_alloc_array(temp, float, 3 * ((size_t)np + 1));
                    if (pl && px && np > 0 && isog_read(s, pl, a.plist, sizeof(uint32_t) * np)) {
                        for (uint32_t i = 0; i < np; ++i) {
                            const uint32_t b = pl[i] >> 7, k = (pl[i] & 127u) < 124u ? (pl[i] & 127u) : 124u;
                            const uint32_t g[3] = {bl[b].x * 4u + k % 5u, bl[b].y * 4u + (k / 5u) % 5u, bl[b].z * 4u + k / 25u};
                            for (int ax = 0; ax < 3; ++ax) px[3 * i + ax] = (float)origin[ax] + (float)g[ax] * (float)h;
                        }
                        isog_prof->cgroup_size = wide ? 64u : gemm ? 128u : 256u;     // f1v4: 64 threads x 4 points
                        isog_prof_groups(set, px, 3, np, isog_prof->cgroup_size, &isog_prof->cgroup_ao_sum, &isog_prof->cgroup_count);
                    }
                    md_temp_end(temp);
                    isog_mark_skip(s, "corner groups' AOs");
                }
                isog_mark_skip(s, "corner counts: read");
            } else if (isog_prof) {    // aux: the lattice points evaluated
                uint32_t c8[8];
                isog_read(s, c8, a.counters, sizeof(c8));
                isog_mark_set(ck, nkept, c8[5]);
                isog_prof->corner_points = c8[5];
                // the boxes of the groups the corner kernel takes (consecutive points of the list)
                const uint32_t np = c8[5];
                md_temp_scope_t temp = md_temp_begin();
                uint32_t* pl = md_temp_alloc_array(temp, uint32_t, np + 1);
                float* px = md_temp_alloc_array(temp, float, 3 * ((size_t)np + 1));
                if (pl && px && np > 0 && isog_read(s, pl, a.plist, sizeof(uint32_t) * np)) {
                    for (uint32_t i = 0; i < np; ++i) {
                        const uint32_t b = pl[i] >> 7, k = (pl[i] & 127u) < 124u ? (pl[i] & 127u) : 124u;
                        const uint32_t g[3] = {bl[b].x * 4u + k % 5u, bl[b].y * 4u + (k / 5u) % 5u, bl[b].z * 4u + k / 25u};
                        for (int ax = 0; ax < 3; ++ax) px[3 * i + ax] = (float)origin[ax] + (float)g[ax] * (float)h;
                    }
                    isog_prof->cgroup_size = wide ? 64u : gemm ? 128u : 256u;     // f1v4: 64 threads x 4 points
                    isog_prof_groups(set, px, 3, np, isog_prof->cgroup_size, &isog_prof->cgroup_ao_sum, &isog_prof->cgroup_count);
                }
                md_temp_end(temp);
                isog_mark_skip(s, "corner groups' AOs");
            }
            if (model) {    // those evaluated, before they are shared
                isog_args_t am = a;
                am.mode = 32u;
                MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_COMP_CORNERS), isog_groups(nb), am);
                isog_used(ISOG_K_COMP_CORNERS);
                isog_mark(s, "corners: composite", nb, 0);
            }
            {   // the corners a brick shares with the neighbours that evaluated them
                isog_args_t af = a;
                af.mode = flood ? (pass == 0 ? 16u : 8u) | half : 0u;
                af.level = pass;
                MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_CORNERS_FILL), isog_groups(nb), af);
                isog_mark(s, "corners: fill shared", nb, 0);
            }
            if (set->comp_kind && !model) {   // a composite: field 0's corners from its parts', whose bits are cleared
                isog_args_t am = a;
                am.mode = flood ? (pass == 0 ? 16u : 8u) : 0u;
                am.level = pass;
                MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_COMP_CORNERS), isog_groups(nb), am);
                isog_used(ISOG_K_COMP_CORNERS);
                isog_mark(s, "corners: composite", nb, 0);
            }
            if (!flood) {
                isog_stage(s, desc, out, MD_GTO_ISO_GPU_STAGE_CORNERS, &j->ts);
                j->stage = ISOG_J_NETS;
                break;
            }
            if (between && !second) { j->second = true; break; }      // the same round's other half
            j->second = false;
            // the next round: the seeds (pass 0), or the bricks across this round's faces with a sign change
            md_gpu_memset(s, a.counters + sizeof(uint32_t) * 6, 0, sizeof(uint32_t));
            isog_args_t ar = a;
            ar.level = pass;
            if (pass == 0) {
                MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_FSEED), md_gpu_grid((nb + 63) / 64, 1, 1), ar);
                isog_used(ISOG_K_FSEED);
                if (isog_flood_atoms) {
                    md_gpu_memset(s, a.batom, 0, sizeof(uint32_t) * nb);
                    MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_FATOMS), md_gpu_grid((set->num_shells + 63) / 64, 1, 1), ar);
                    isog_used(ISOG_K_FATOMS);
                }
            } else {
                MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_FFACE), isog_groups(nb), ar);
                isog_used(ISOG_K_FFACE);
            }
            j->next = 0;
            isog_jfetch_add(j, &j->next, a.counters + sizeof(uint32_t) * 6, sizeof(uint32_t));
            if (!isog_jfetch(j)) { isog_job_fail(j, "md_gto_iso_gpu_extract: out of device memory"); break; }
            j->stage = ISOG_J_FLOOD_READ;
        } break;

        case ISOG_J_FLOOD_READ: {
            const uint32_t nb = j->nb;
            isog_mark(s, j->pass == 0 ? "flood: seeds" : "flood: faces", nb, j->next);
            j->flood_bricks += j->next;
            if (j->next != 0 && j->pass < 64) {
                // the pass done: the end of its share (the first its brick corners, the second the most, the
                // others less and less)
                isog_jprog(j, j->pass == 0 ? 0.2f : j->pass == 1 ? 0.55f : j->progress + 0.5f * (0.6f - j->progress));
                j->flood_rounds++;
                j->pass++;
                j->stage = ISOG_J_PASS;
                break;
            }
            // the bricks no round reached: no cells (and the host's list says so, for the profile)
            MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_FFINISH), md_gpu_grid((nb + 63) / 64, 1, 1), a);
            isog_used(ISOG_K_FFINISH);
            if ((isog_prof || isog_debug) && !isog_read(s, j->bl, a.bricks, sizeof(md_gpu_uint4) * nb)) {   // the profile's and the tests' only
                isog_job_fail(j, "md_gto_iso_gpu_extract: the brick list could not be read back");
                break;
            }
            isog_mark(s, "flood: finish", j->flood_bricks, j->flood_rounds);
            isog_stage(s, desc, out, MD_GTO_ISO_GPU_STAGE_CORNERS, &j->ts);
            j->stage = ISOG_J_NETS;
        } break;

        case ISOG_J_NETS: {
            // ---- Surface Nets: count, then size the vertex buffers and emit
            const uint32_t nb = j->nb;
            j->nv = 0;
            j->stage = ISOG_J_NETS_READ;
            if (nb == 0) break;
            a.mode = 0u;     // the bricks' counts into scan, for vertices in the order of the bricks
            MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_CELLS), isog_groups(nb), a);
            MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_SCAN), md_gpu_grid(1, 1, 1), a);
            isog_used(ISOG_K_SCAN);
            isog_mark(s, "cells: count", nb, 0);
            if (j->guessed) { j->nv = j->guess.vertices; break; }
            isog_jfetch_add(j, &j->nv, a.counters, sizeof(uint32_t));
            if (!isog_jfetch(j)) { isog_job_fail(j, "md_gto_iso_gpu_extract: out of device memory"); break; }
        } break;

        case ISOG_J_NETS_READ: {
            const uint32_t nb = j->nb, nslots = j->nslots, nv = j->nv;
            const md_gpu_uint4* bl = j->bl;
            const uint32_t* slot = j->slot;
            const isog_field_t* fields = j->fields;
            isog_jprog(j, 0.65f);
            if (nb > 0) isog_mark(s, "readback: vertex count", nv, 0);
            if (nb > 0 && isog_prof) {     // BENCHMARK: the bricks given corners, by their corners (not timed)
                md_temp_scope_t temp = md_temp_begin();
                uint32_t* sc = md_temp_alloc_array(temp, uint32_t, nb + 1);
                float* cv = md_temp_alloc_array(temp, float, 125 * ((size_t)nslots + 1));
                if (sc && cv && isog_read(s, sc, a.scan, sizeof(uint32_t) * (nb + 1)) &&
                    isog_read(s, cv, a.corners, sizeof(float) * 125 * (size_t)nslots)) {
                    for (uint32_t b = 0; b < nb; ++b) {
                        const uint32_t m = bl[b].w;
                        if (m == 0) continue;
                        if (sc[b + 1] > sc[b]) { isog_prof->brick_surf++; continue; }
                        bool in = false;
                        for (uint32_t f = 0; f < F && !in; ++f) {
                            const uint32_t fb = (m >> (2 * f)) & 3u;
                            if (fb == 0) continue;
                            const float* c = cv + (size_t)(slot[b] + md_popcnt32((m | (m >> 1)) & 0x55555555u & ((1u << (2 * f)) - 1u))) * 125;
                            for (uint32_t sh = 0; sh < 2 && !in; ++sh) {
                                if (!(fb & (1u << sh))) continue;
                                const float sg = sh == 0 ? 1.0f : -1.0f;
                                bool all = true;
                                for (int k = 0; k < 125 && all; ++k) all = sg * c[k] > fields[f].iso;
                                in = all;
                            }
                        }
                        if (in) isog_prof->brick_in++; else isog_prof->brick_out++;
                    }
                }
                md_temp_end(temp);
                isog_mark_skip(s, "bricks by corners");
            }
            if (isog_debug) {
                isog_debug_t* dbg = isog_debug;     // the test frees the arrays (free)
                dbg->bricks  = (uint32_t*)malloc(sizeof(md_gpu_uint4) * (nb + 1));
                dbg->slots   = (uint32_t*)malloc(sizeof(uint32_t) * (nb + 1));
                dbg->corners = (float*)malloc(sizeof(float) * 125 * ((size_t)nslots + 1));
                if (!dbg->bricks || !dbg->slots || !dbg->corners || !isog_read(s, dbg->corners, a.corners, sizeof(float) * 125 * (size_t)nslots)) {
                    free(dbg->bricks); free(dbg->slots); free(dbg->corners);
                    dbg->bricks = dbg->slots = NULL;
                    dbg->corners = NULL;
                    isog_job_fail(j, "md_gto_iso_gpu_extract: out of memory, or the corners could not be read back (the tests' copy)");
                    break;
                }
                dbg->num_bricks = nb;
                dbg->num_slots = nslots;
                memcpy(dbg->bricks, bl, sizeof(md_gpu_uint4) * nb);
                memcpy(dbg->slots, slot, sizeof(uint32_t) * nb);
                memcpy(dbg->origin, j->origin, sizeof(j->origin));
                dbg->brick_level = L;
                isog_mark_skip(s, "debug: brick list");
            }
            free(j->bl);
            free(j->slot);
            j->bl = NULL;
            j->slot = NULL;

            // guessed: with room for the split edges' vertices after the cells'
            const uint32_t cap_v = nv + 1 + (j->guessed ? j->guess.split : 0u), cap_q = j->guessed ? j->guess.quads : 3 * nv + 1;
            j->cap_q = cap_q;
            a.vpos     = isog_jalloc(j, sizeof(md_gpu_float4) * cap_v);
            a.vpos_out = isog_jalloc(j, sizeof(md_gpu_float4) * cap_v);
            a.vnrm     = isog_jalloc(j, sizeof(md_gpu_float4) * cap_v);
            a.vval     = isog_jalloc(j, sizeof(md_gpu_float4) * cap_v);
            a.vinfo    = isog_jalloc(j, sizeof(md_gpu_uint4) * cap_v);
            a.quads    = isog_jalloc(j, sizeof(md_gpu_uint4) * cap_q);
            a.remap    = isog_jalloc(j, sizeof(uint32_t) * cap_v);
            a.bucket   = isog_jalloc(j, sizeof(uint32_t) * 192);
            a.vdone    = isog_jalloc(j, sizeof(uint32_t) * cap_v);
            // a composite: its parts' values per vertex (iso_comp_vertices combines them)
            const uint32_t nparts = set->comp_kind ? set->num_fields - 1u : 0u;
            a.vsub = nparts ? isog_jalloc(j, sizeof(md_gpu_float4) * cap_v * nparts) : 0;
            a.comp_stride = cap_v;
            a.split_nv = nv;
            if (!a.vpos || !a.vpos_out || !a.vnrm || !a.vval || !a.vinfo || !a.quads || !a.remap || !a.bucket || !a.vdone || (nparts && !a.vsub)) {
                isog_job_fail(j, "md_gto_iso_gpu_extract: out of device memory or buffer overflow");
                break;
            }
            if (nv > 0) {
                md_gpu_memset(s, a.cell_vert, 0xFF, sizeof(uint32_t) * 128 * (size_t)nslots);
                a.mode = 1u;
                a.cap = nv;
                MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_CELLS), isog_groups(nb), a);
                isog_mark(s, "cells: emit", nb, nv);
                a.cap = cap_q;
                isog_args_t q = a;
                q.count = nv;
                q.count_at = a.counters;
                MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_QUADS), isog_items(nv), q);
                isog_mark(s, "quads", nv, 0);
            }
            isog_stage(s, desc, out, MD_GTO_ISO_GPU_STAGE_NETS, &j->ts);

            // ---- vertices: relaxed on the lattice's own (trilinear) surface, with its normals from iso_cells,
            // then projected by Newton steps: no field evaluation before the projection
            if (nv > 0) {
                isog_args_t v = a;
                v.count = nv;
                v.count_at = a.counters;
                const md_gpu_grid_t g_vert = isog_items(nv);
                const isog_vkernel_t vk = isog_vertex_kernel(set, a.dform != 0u, true);
                if (!isog_have(vk.k)) {
                    isog_job_fail(j, "md_gto_iso_gpu_extract: an evaluation kernel is missing");
                    break;
                }
                if (isog_prof) {    // BENCHMARK: the boxes of the vertex groups (consecutive vertices), not timed
                    const uint32_t vg = vk.per_group;
                    md_temp_scope_t temp = md_temp_begin();
                    md_gpu_float4* vp = vg ? md_temp_alloc_array(temp, md_gpu_float4, nv) : NULL;
                    if (vp && isog_read(s, vp, a.vpos, sizeof(md_gpu_float4) * nv)) {
                        isog_prof->vgroup_size = vg;
                        isog_prof_groups(set, &vp[0].x, 4, nv, vg, &isog_prof->vgroup_ao_sum, &isog_prof->vgroup_count);
                    }
                    md_temp_end(temp);
                    isog_mark_skip(s, "vertex groups' AOs");
                }
                // relaxation reads vpos and writes vpos_out: the two swap roles after every pass (no copy)
                for (uint32_t r = 0; r < desc->relax_iterations; ++r) {
                    MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_RELAX), g_vert, v);
                    isog_mark(s, "relax", nv, 0);
                    const md_gpu_addr_t t = v.vpos;
                    v.vpos = v.vpos_out;
                    v.vpos_out = t;
                }
                isog_stage(s, desc, out, MD_GTO_ISO_GPU_STAGE_RELAX, &j->ts);
                isog_jproject(j, v, 0.65f, 0.9f);
                isog_stage(s, desc, out, MD_GTO_ISO_GPU_STAGE_PROJECT, &j->ts);
                a.vpos = v.vpos;            // where the vertices ended up
                a.vpos_out = v.vpos_out;
            }
            j->nsplit = 0;
            j->stage = ISOG_J_OUTPUT;
            if (nv == 0 || !(desc->split_tol > 0.0)) break;

            // ---- the edges the surface strays from, by the normals at their ends, and how many they are
            a.eslot = isog_jalloc(j, sizeof(uint32_t) * ((size_t)nv + 1));
            a.eends = isog_jalloc(j, sizeof(uint32_t) * 2 * 6 * (size_t)nv);
            if (!a.eslot || !a.eends) { isog_job_fail(j, "md_gto_iso_gpu_extract: out of device memory or buffer overflow"); break; }
            a.split_tol = (float)desc->split_tol;
            a.split_cap = j->guessed ? j->guess.split : 6 * nv;
            a.cap = cap_q;
            md_gpu_memset(s, a.eslot, 0, sizeof(uint32_t) * (size_t)nv);
            MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_SEDGES), isog_items(cap_q), a);
            isog_args_t e = a;
            e.scan = a.eslot;
            e.count = nv;
            e.count_at = a.counters;
            e.count_out = a.counters + sizeof(uint32_t) * 11;
            e.mode = 64u;
            MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_SCAN), md_gpu_grid(1, 1, 1), e);
            isog_mark(s, "split: edges, scan", cap_q, nv);
            j->stage = ISOG_J_SPLIT_READ;
            if (j->guessed) { j->nsplit = j->guess.split; break; }
            isog_jfetch_add(j, &j->nsplit, a.counters + sizeof(uint32_t) * 11, sizeof(uint32_t));
            if (!isog_jfetch(j)) { isog_job_fail(j, "md_gto_iso_gpu_extract: out of host-readable memory"); break; }
        } break;

        case ISOG_J_SPLIT_READ: {
            const uint32_t nv = j->nv, nn = j->nsplit;
            j->stage = ISOG_J_OUTPUT;
            isog_jprog(j, 0.9f);
            isog_mark(s, "readback: split count", nn, 0);
            if (nn > 0) {
                // the vertices' arrays with room for the new ones after them
                md_gpu_addr_t* grow[3] = { &a.vpos, &a.vnrm, &a.vinfo };
                bool ok = true;
                for (int k = 0; k < 3 && !j->guessed; ++k) {
                    const md_gpu_addr_t old = *grow[k];
                    *grow[k] = isog_jalloc(j, sizeof(md_gpu_float4) * ((size_t)nv + nn));
                    if (*grow[k]) md_gpu_copy(s, *grow[k], old, sizeof(md_gpu_float4) * (size_t)nv);
                    else ok = false;
                }
                if (!j->guessed) a.remap = isog_jalloc(j, sizeof(uint32_t) * ((size_t)nv + nn));
                // the new ones alone, projected as the others were
                const uint32_t nparts = set->comp_kind ? set->num_fields - 1u : 0u;
                isog_args_t v = a;
                v.count = nn;
                v.count_at = a.counters + sizeof(uint32_t) * 11;
                v.vpos  = a.vpos  + sizeof(md_gpu_float4) * (size_t)nv;
                v.vnrm  = a.vnrm  + sizeof(md_gpu_float4) * (size_t)nv;
                v.vinfo = a.vinfo + sizeof(md_gpu_uint4) * (size_t)nv;
                v.vval  = isog_jalloc(j, sizeof(md_gpu_float4) * (size_t)nn);
                v.vdone = isog_jalloc(j, sizeof(uint32_t) * (size_t)nn);
                v.vsub  = nparts ? isog_jalloc(j, sizeof(md_gpu_float4) * (size_t)nn * nparts) : 0;
                v.comp_stride = nn;
                if (!ok || !a.remap || !v.vval || !v.vdone || (nparts && !v.vsub)) {
                    isog_job_fail(j, "md_gto_iso_gpu_extract: out of device memory or buffer overflow");
                    break;
                }
                a.count = nv;
                a.count_at = a.counters;
                MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_SVERTS), isog_items(nv), a);
                isog_mark(s, "split: vertices", nn, 0);
                isog_jproject(j, v, 0.9f, 0.94f);
                j->nv = nv + nn;
            }
            isog_stage(s, desc, out, MD_GTO_ISO_GPU_STAGE_SPLIT, &j->ts);
        } break;

        case ISOG_J_OUTPUT: {
            // ---- regroup per (field, sheet) into the output buffers: sized by the vertices, and the triangles there can be
            // (on the device: no count is read for them): two of each of at most cap_q quads, and one more of each of the at
            // most four around a split edge
            const uint32_t nv = j->nv, cap_q = j->cap_q;
            md_gpu_mem_t pos = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, sizeof(md_gpu_float4) * ((size_t)nv + 1));
            md_gpu_mem_t nrm = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, sizeof(md_gpu_float4) * ((size_t)nv + 1));
            md_gpu_mem_t idx = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, sizeof(uint32_t) * 3 * (2 * (size_t)cap_q + 4 * (size_t)j->nsplit));
            out->position = pos.gpu; out->normal = nrm.gpu; out->index = idx.gpu;
            if (!pos.gpu || !nrm.gpu || !idx.gpu) { isog_job_fail(j, "md_gto_iso_gpu_extract: out of device memory or buffer overflow"); break; }
            if (nv == 0) {
                isog_stage(s, desc, out, MD_GTO_ISO_GPU_STAGE_OUTPUT, &j->ts);
                j->stage = ISOG_J_DONE;
                break;
            }
            a.out_pos = out->position; a.out_nrm = out->normal; a.out_idx = out->index;
            a.count = nv;
            a.cap = cap_q;      // the kernels take the quad count from counters[1]
            isog_mark(s, "output alloc", nv, cap_q);
            md_gpu_memset(s, a.bucket, 0, sizeof(uint32_t) * 192);
            MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_BCOUNT), isog_items(MD_MAX(nv, cap_q)), a);
            MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_BSCAN), md_gpu_grid(1, 1, 1), a);
            isog_mark(s, "bucket: count, scan", nv, cap_q);
            MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_BVERTS), isog_items(nv), a);
            isog_mark(s, "bucket: vertices", nv, 0);
            MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_BTRIS), isog_items(cap_q), a);
            isog_mark(s, "bucket: triangles", cap_q, 0);
            // the final counts and the buckets; with read_back the mesh too, its triangles up to four times the
            // vertices (a closed surface has about twice as many; more are read after)
            isog_jfetch_add(j, j->bk, a.bucket, sizeof(j->bk));
            isog_jfetch_add(j, j->ctr, a.counters, sizeof(j->ctr));
            isog_jfetch_add(j, &j->nb, j->counts + sizeof(uint32_t) * (j->Lt + 1), sizeof(uint32_t));
            j->idx_copied = 0;
            if (desc->read_back) {
                const uint32_t qc = isog_readback_short ? 0u : cap_q < 2 * nv + 64 ? cap_q : 2 * nv + 64;
                j->idx_copied = 6 * qc;
                isog_jfetch_add(j, NULL, out->position, sizeof(md_gpu_float4) * nv);
                isog_jfetch_add(j, NULL, out->normal, sizeof(md_gpu_float4) * nv);
                isog_jfetch_add(j, NULL, out->index, sizeof(uint32_t) * j->idx_copied);
            }
            if (!isog_jfetch(j)) { isog_job_fail(j, "md_gto_iso_gpu_extract: out of host-readable memory"); break; }
            if (desc->read_back) {
                j->fetch_keep = true;
                for (int k = 0; k < 3; ++k) j->mesh_off[k] = j->fetch_off[3 + k];
            }
            j->stage = ISOG_J_FINAL_READ;
        } break;

        case ISOG_J_FINAL_READ: {
            const uint32_t* bk = j->bk;
            const isog_guess_t made = { j->nb, j->ctr[0], j->ctr[1], j->ctr[11] };
            if (j->guessed) {
                const isog_guess_t* g = &j->guess;
                if (j->ctr[3] || made.bricks > g->bricks || made.vertices > g->vertices || made.quads > g->quads || made.split > g->split) {
                    // more than there was room for: all of it again, waiting for the counts
                    if (j->kept.gpu) { md_gpu_free(s, j->kept.gpu); j->kept = (md_gpu_mem_t){0}; }
                    md_gpu_free(s, out->position);
                    md_gpu_free(s, out->normal);
                    md_gpu_free(s, out->index);
                    out->position = out->normal = out->index = 0;
                    while (j->num_alloc > ISOG_JOB_OWN) md_gpu_free(s, j->alloc[--j->num_alloc]);
                    a.split_cap = 0;
                    j->guessed = false;
                    j->stage = ISOG_J_OCTREE;
                    break;
                }
                j->nv = made.vertices + made.split;
                out->num_bricks = j->ctr[8];
                out->num_corner_slots = j->ctr[4];
            }
            if (j->guessable && j->chunks == 1) isog_guess_put(&j->key, &made);
            const uint32_t nv = j->nv;
            isog_jprog(j, 0.95f);
            if (j->kept.gpu) {      // the mesh's host copy: the mesh's from here (freed with it)
                out->host_mem = j->kept.gpu;
                out->host_position = (const float*)((const char*)j->kept.cpu + j->mesh_off[0]);
                out->host_normal = (const float*)((const char*)j->kept.cpu + j->mesh_off[1]);
                out->host_index = (const uint32_t*)((const char*)j->kept.cpu + j->mesh_off[2]);
                j->kept = (md_gpu_mem_t){0};
            }
            isog_mark(s, "readback: counts, buckets", nv, j->ctr[1]);
            if (j->ctr[7]) {
                // the box of the points that could not be split further (a vertex's four, or one corner) and what
                // reached it: a box of bohrs, or not finite, is a vertex gone astray, not a crowded point
                float ext;
                md_memcpy(&ext, &j->ctr[9], sizeof(ext));
                char msg[256];
                if (j->ctr[10] == 0xFFFFFFFFu) {
                    snprintf(msg, sizeof(msg), "md_gto_iso_gpu_extract: more than 1984 shells or 16383 AOs reach a single point (the D form; %u such, the largest box %g bohr)", j->ctr[7], ext);
                } else {
                    snprintf(msg, sizeof(msg), "md_gto_iso_gpu_extract: more than 8192 AOs reach a single point (the D form; %u such, up to %u AOs, the largest box %g bohr)", j->ctr[7], j->ctr[10], ext);
                }
                isog_job_fail(j, msg);
                break;
            }
            if (j->ctr[3]) { isog_job_fail(j, "md_gto_iso_gpu_extract: out of device memory or buffer overflow"); break; }
            out->open_edges = j->ctr[2];
            for (uint32_t k = 0; k < F; ++k) {
                for (int sh = 0; sh < 2; ++sh) {
                    const uint32_t i = 2 * k + (uint32_t)sh;
                    out->vertex_offset[k][sh]   = bk[64 + i];
                    out->vertex_count_of[k][sh] = bk[i];
                    out->index_offset[k][sh]    = 3 * bk[96 + i];
                    out->index_count_of[k][sh]  = 3 * bk[32 + i];
                }
            }
            out->vertex_count = nv;
            out->index_count = 0;
            for (uint32_t i = 0; i < 32; ++i) out->index_count += 3 * bk[32 + i];
            isog_stage(s, desc, out, MD_GTO_ISO_GPU_STAGE_OUTPUT, &j->ts);
            if (!desc->read_back || out->index_count <= j->idx_copied) { j->stage = ISOG_J_DONE; break; }
            // more triangles than the first copy held: the whole mesh again
            const size_t bv = sizeof(float) * 4 * nv, bi = sizeof(uint32_t) * out->index_count;
            isog_jfetch_add(j, NULL, out->position, bv);
            isog_jfetch_add(j, NULL, out->normal, bv);
            isog_jfetch_add(j, NULL, out->index, bi);
            if (!isog_jfetch(j)) { isog_job_fail(j, "md_gto_iso_gpu_extract: out of host-readable memory"); break; }
            j->fetch_keep = true;
            for (int k = 0; k < 3; ++k) j->mesh_off[k] = j->fetch_off[k];
            j->stage = ISOG_J_MESH_READ;
        } break;

        case ISOG_J_MESH_READ:
            md_gpu_free(s, out->host_mem);      // the first copy
            out->host_mem = j->kept.gpu;
            out->host_position = (const float*)((const char*)j->kept.cpu + j->mesh_off[0]);
            out->host_normal = (const float*)((const char*)j->kept.cpu + j->mesh_off[1]);
            out->host_index = (const uint32_t*)((const char*)j->kept.cpu + j->mesh_off[2]);
            j->kept = (md_gpu_mem_t){0};
            j->stage = ISOG_J_DONE;
            break;

        default:
            isog_job_fail(j, "md_gto_iso_gpu_extract: invalid job state");
            break;
        }
    }
#undef a
    if (j->stage == ISOG_J_DONE) {
        isog_jprog(j, 1.0f);
        out->seconds_total = md_tick_to_seconds(md_tick_now() - j->t_start);
    }
}

md_gto_iso_gpu_job_t* md_gto_iso_gpu_job_begin(md_gpu_stream_t s, const md_gto_iso_gpu_set_t* set, const md_gto_iso_gpu_desc_t* desc) {
    const double h = desc ? iso_lattice_float(desc->cell_size) : 0.0;
    if (!s || !set || !desc || !(h > 0.0)) {
        MD_LOG_ERROR("md_gto_iso_gpu_extract: invalid arguments");
        return NULL;
    }
    if (!isog_set_kernels(set) || !isog_set_current(s, set)) return NULL;     // the kernels: made with it, but a switch may have changed
    // a composite: one mesh, field 0's (its parts have no surfaces of their own)
    const bool comp = set->comp_kind != 0;
    const uint32_t F = comp ? 1u : set->num_fields;
    // root: the union of every field's surface box, as on the CPU (the same lattice for one field)
    double lo[3] = {DBL_MAX, DBL_MAX, DBL_MAX}, hi[3] = {-DBL_MAX, -DBL_MAX, -DBL_MAX};
    isog_field_t fields[MD_GTO_ISO_GPU_MAX_FIELDS];
    memset(fields, 0, sizeof(fields));     // all 16 uploaded: unrolled loops may read past num_fields
    for (uint32_t k = F; k < set->num_fields; ++k) {
        fields[k] = set->fields[k];
        fields[k].iso = 1.0f;
    }
    if (comp && !isog_have(ISOG_K_COMP_CORNERS)) return NULL;
    if (comp && !isog_have(ISOG_K_COMP_VERTS)) return NULL;
    uint32_t root_mask = 0;
    for (uint32_t k = 0; k < F; ++k) {
        if (!(desc->iso[k] > 0.0)) { MD_LOG_ERROR("md_gto_iso_gpu_extract: iso[%u] must be positive", k); return NULL; }
        double bl[3], bh[3];
        iso_surface_box(&set->host[k], desc->iso[k], bl, bh);
        for (int a = 0; a < 3; ++a) { lo[a] = fmin(lo[a], bl[a]); hi[a] = fmax(hi[a], bh[a]); }
        fields[k] = set->fields[k];
        fields[k].iso = (float)desc->iso[k];
        uint32_t sheets = desc->sheets[k] ? (desc->sheets[k] & 3u) : 3u;
        if (comp) sheets &= 1u;     // LOL and ELF are >= 0
        root_mask |= sheets << (2u * k);
    }
    double origin[3];
    const int L = iso_root_box(lo, hi, 4.0 * h, origin);
    if (L > ISOG_MAX_BRICK_LEVEL) {
        double ext = 0.0;
        for (int a = 0; a < 3; ++a) ext = fmax(ext, hi[a] - lo[a]);
        MD_LOG_ERROR("md_gto_iso_gpu_extract: the surfaces span %.0f bohr, more than %u cells of %g bohr (cells of %.3g bohr or more fit)",
                     ext, 4u << ISOG_MAX_BRICK_LEVEL, h, ext / (double)(4u << ISOG_MAX_BRICK_LEVEL));
        return NULL;
    }

    md_gto_iso_gpu_job_t* j = (md_gto_iso_gpu_job_t*)calloc(1, sizeof(md_gto_iso_gpu_job_t));
    if (!j) return NULL;
    j->s = s;
    j->set = set;
    j->desc = *desc;
    j->desc.cell_size = h;
    j->F = F;
    j->L = L;
    memcpy(j->origin, origin, sizeof(origin));
    memcpy(j->fields, fields, sizeof(fields));
    j->out.num_fields = F;
    isog_prof_begin(s);
    j->t_start = j->ts = md_tick_now();
    isog_mark(s, "host: root box", F, (uint32_t)L);
    memcpy(j->out.origin, origin, sizeof(origin));
    j->out.cell_size = h;
    j->out.cells_per_axis = 4u << L;

    isog_args_t* a = &j->a;
    isog_args_set(a, set);
    a->origin_h   = (md_gpu_float4){(float)origin[0], (float)origin[1], (float)origin[2], (float)h};
    a->brick_level = (uint32_t)L;
    a->step_max   = (float)(0.5 * h);
    a->lambda     = 0.5f;
    a->tol        = (float)(pow(10.0, -(double)ISOG_NEWTON_TOL_EXP) * h);
    j->cdform = a->dform != 0;      // the corners in the D form with it
    j->flood = isog_set_floods(set);
    a->fields = isog_jalloc(j, sizeof(fields));
    a->counters = isog_jalloc(j, sizeof(uint32_t) * 12);
    a->grid_out = isog_jalloc(j, sizeof(uint32_t) * 4);
    if (!a->fields || !a->counters || !a->grid_out) {
        md_gto_iso_gpu_job_end(j, NULL);
        MD_LOG_ERROR("md_gto_iso_gpu_extract: out of device memory");
        return NULL;
    }
    // count_in valid wherever a kernel may read it (llvmpipe loads both sides of a select)
    a->count_in = a->counters;
    a->count_at = a->counters;
    j->root_mask = root_mask;
    j->guessable = isog_model_kernel(set) >= 0 && !j->flood && !j->cdform && isog_chunks <= 1 && !isog_prof && !isog_debug && !desc->time_stages;
    if (j->guessable) {
        j->key = (isog_guess_key_t){ set->basis_shells, set->basis_ao, root_mask, fields[0].iso, (float)h, (float)desc->split_tol };
        j->guessed = isog_guess_get(&j->key, &j->guess);
    }
    j->cap = 1u << 18;
    j->stage = ISOG_J_OCTREE;
    isog_job_step(j);        // the GPU starts at once
    return j;
}

md_gto_iso_gpu_job_status_t md_gto_iso_gpu_job_poll(md_gto_iso_gpu_job_t* j, double budget_ms) {
    if (!j) return MD_GTO_ISO_GPU_JOB_FAILED;
    const md_tick_t t0 = md_tick_now();
    for (;;) {
        isog_jmarks_take(j);
        if (j->stage == ISOG_J_DONE) return MD_GTO_ISO_GPU_JOB_DONE;
        if (j->stage == ISOG_J_FAILED) return MD_GTO_ISO_GPU_JOB_FAILED;
        if (j->fetching) {
            if (!md_gpu_sync_is_complete(j->fetch_sync)) {
                if (budget_ms < 0.0) {
                    md_gpu_sync_wait(j->fetch_sync);
                } else if (md_tick_to_seconds(md_tick_now() - t0) * 1e3 >= budget_ms) {
                    return MD_GTO_ISO_GPU_JOB_RUNNING;
                } else {
                    continue;
                }
            }
            isog_jfetch_take(j);
        }
        isog_job_step(j);
    }
}

float md_gto_iso_gpu_job_progress(const md_gto_iso_gpu_job_t* j) {
    return j ? j->progress : 0.0f;
}

bool md_gto_iso_gpu_job_end(md_gto_iso_gpu_job_t* j, md_gto_iso_gpu_mesh_t* out) {
    if (!j) {
        if (out) memset(out, 0, sizeof(*out));
        return false;
    }
    const bool done = j->stage == ISOG_J_DONE;
    if (done && out) {
        *out = j->out;
    } else {
        md_gto_iso_gpu_mesh_free(j->s, &j->out);
        if (out) memset(out, 0, sizeof(*out));
    }
    if (j->fetching && j->fetch_mem.gpu) md_gpu_free(j->s, j->fetch_mem.gpu);   // after the copy in flight
    if (j->kept.gpu) md_gpu_free(j->s, j->kept.gpu);
    for (uint32_t i = 0; i < j->num_alloc; ++i) md_gpu_free(j->s, j->alloc[i]);
    free(j->bl);
    free(j->slot);
    free(j);
    return done && out;
}

bool md_gto_iso_gpu_extract(md_gpu_stream_t s, const md_gto_iso_gpu_set_t* set, const md_gto_iso_gpu_desc_t* desc, md_gto_iso_gpu_mesh_t* out) {
    if (!out) {
        MD_LOG_ERROR("md_gto_iso_gpu_extract: invalid arguments");
        return false;
    }
    memset(out, 0, sizeof(*out));
    md_gto_iso_gpu_job_t* j = md_gto_iso_gpu_job_begin(s, set, desc);
    if (!j) return false;
    j->blocking = true;
    md_gto_iso_gpu_job_poll(j, -1.0);
    return md_gto_iso_gpu_job_end(j, out);
}

void md_gto_iso_gpu_mesh_free(md_gpu_stream_t stream, md_gto_iso_gpu_mesh_t* mesh) {
    if (!mesh) return;
    md_gpu_free(stream, mesh->position);
    md_gpu_free(stream, mesh->normal);
    md_gpu_free(stream, mesh->index);
    if (mesh->host_mem) md_gpu_free(stream, mesh->host_mem);
    memset(mesh, 0, sizeof(*mesh));
}

bool md_gto_iso_gpu_mesh_read(md_gpu_stream_t stream, const md_gto_iso_gpu_mesh_t* mesh, uint32_t field, md_gto_iso_mesh_t* out, struct md_allocator_i* alloc) {
    if (!stream || !mesh || !out || !alloc || field >= mesh->num_fields) return false;
    memset(out, 0, sizeof(*out));
    out->alloc = alloc;
    const uint32_t v0 = mesh->vertex_offset[field][0];
    const uint32_t nv = mesh->vertex_count_of[field][0] + mesh->vertex_count_of[field][1];
    const uint32_t i0 = mesh->index_offset[field][0];
    const uint32_t ni = mesh->index_count_of[field][0] + mesh->index_count_of[field][1];
    out->vertex_count = nv;
    out->index_count = ni;
    out->position = (float*)md_alloc(alloc, sizeof(float) * 3 * (nv + 1));
    out->normal   = (float*)md_alloc(alloc, sizeof(float) * 3 * (nv + 1));
    out->index    = (uint32_t*)md_alloc(alloc, sizeof(uint32_t) * (ni + 1));
    for (int s = 0; s < 2; ++s) {
        out->sheet_vertex_offset[s] = mesh->vertex_offset[field][s] - v0;
        out->sheet_vertex_count[s]  = mesh->vertex_count_of[field][s];
        out->sheet_index_offset[s]  = mesh->index_offset[field][s] - i0;
        out->sheet_index_count[s]   = mesh->index_count_of[field][s];
    }
    // the device's float4 positions and normals, to the CPU layout's float3
    md_temp_scope_t temp = md_temp_begin();
    float* p4 = md_temp_alloc_array(temp, float, 4 * ((size_t)nv + 1));
    float* n4 = md_temp_alloc_array(temp, float, 4 * ((size_t)nv + 1));
    const bool ok = out->position && out->normal && out->index && p4 && n4
                 && isog_read(stream, p4, mesh->position + sizeof(float) * 4 * v0, sizeof(float) * 4 * nv)
                 && isog_read(stream, n4, mesh->normal + sizeof(float) * 4 * v0, sizeof(float) * 4 * nv)
                 && isog_read(stream, out->index, mesh->index + sizeof(uint32_t) * i0, sizeof(uint32_t) * ni);
    if (ok) {
        for (uint32_t i = 0; i < nv; ++i) {
            for (int k = 0; k < 3; ++k) { out->position[3 * i + k] = p4[4 * i + k]; out->normal[3 * i + k] = n4[4 * i + k]; }
        }
        for (uint32_t i = 0; i < ni; ++i) out->index[i] -= v0;
    }
    md_temp_end(temp);
    if (!ok) {
        MD_LOG_ERROR("md_gto_iso_gpu_mesh_read: out of memory, or the mesh could not be read back");
        md_gto_iso_mesh_free(out);      // nothing for the caller to free
    }
    return ok;
}

bool md_gto_iso_gpu_mesh_read_all(md_gpu_stream_t stream, const md_gto_iso_gpu_mesh_t* mesh, float* position, float* normal, uint32_t* index) {
    if (!stream || !mesh) return false;
    const size_t bv = sizeof(float) * 4 * mesh->vertex_count;
    const size_t bi = sizeof(uint32_t) * mesh->index_count;
    const size_t bytes = (position ? bv : 0) + (normal ? bv : 0) + (index ? bi : 0);
    if (!bytes) return true;
    md_gpu_mem_t m = md_gpu_malloc(stream, MD_GPU_MEM_HOST_READ, bytes);
    if (!m.gpu) return false;
    size_t off = 0;
    bool ok = true;
    if (position && bv) { ok = ok && md_gpu_copy(stream, m.gpu + off, mesh->position, bv); off += bv; }
    if (normal && bv)   { ok = ok && md_gpu_copy(stream, m.gpu + off, mesh->normal, bv);   off += bv; }
    if (index && bi)    { ok = ok && md_gpu_copy(stream, m.gpu + off, mesh->index, bi);    off += bi; }
    if (ok) {
        md_gpu_stream_sync(stream);
        off = 0;
        if (position) { memcpy(position, (const char*)m.cpu + off, bv); off += bv; }
        if (normal)   { memcpy(normal,   (const char*)m.cpu + off, bv); off += bv; }
        if (index)    { memcpy(index,    (const char*)m.cpu + off, bi); off += bi; }
    }
    md_gpu_free(stream, m.gpu);
    return ok;
}

// ---------------------------------------------------------------------------------------------
// Surfaces to look at (md_gto_iso_surfaces_extract)
// ---------------------------------------------------------------------------------------------

void md_gto_iso_gpu_desc_init(md_gto_iso_gpu_desc_t* out, const md_gto_iso_surface_t* surfaces, uint32_t count, double cell_size) {
    MD_ASSERT(out && count <= MD_GTO_ISO_GPU_MAX_FIELDS);
    *out = (md_gto_iso_gpu_desc_t){
        .cell_size = cell_size,
        .project_iterations = MD_GTO_ISO_DISPLAY_PROJECT,
        .relax_iterations   = MD_GTO_ISO_DISPLAY_RELAX,
        .split_tol          = MD_GTO_ISO_DISPLAY_SPLIT_CELLS * cell_size,
        .read_back          = true,
    };
    for (uint32_t k = 0; k < count && k < MD_GTO_ISO_GPU_MAX_FIELDS; ++k) {
        out->iso[k]    = surfaces[k].iso;
        out->sheets[k] = surfaces[k].sheets;
    }
}

bool md_gto_iso_surfaces_add_gpu_mesh(md_gto_iso_surfaces_t* out, const md_gto_iso_gpu_mesh_t* m, struct md_allocator_i* alloc) {
    if (!out || !m || !alloc || (m->vertex_count && (!m->host_position || !m->host_normal)) || (m->index_count && !m->host_index)) {
        MD_LOG_ERROR("md_gto_iso_surfaces_add_gpu_mesh: missing argument, or a mesh that was not read back");
        return false;
    }
    if (!iso_surfaces_reserve(out, m->vertex_count, m->index_count, m->num_fields, alloc)) return false;
    const uint32_t v0 = out->vertex_count, i0 = out->index_count;
    float* p = out->position + 3 * (size_t)v0;
    float* n = out->normal   + 3 * (size_t)v0;
    for (size_t i = 0; i < m->vertex_count; ++i) {
        for (int a = 0; a < 3; ++a) {
            p[3 * i + a] = m->host_position[4 * i + a];
            n[3 * i + a] = m->host_normal[4 * i + a];
        }
    }
    for (uint32_t i = 0; i < m->index_count; ++i) out->index[i0 + i] = v0 + m->host_index[i];
    for (uint32_t k = 0; k < m->num_fields; ++k) {
        for (int s = 0; s < 2; ++s) {
            out->range[out->count][s] = (md_gto_iso_range_t){v0 + m->vertex_offset[k][s], m->vertex_count_of[k][s], i0 + m->index_offset[k][s], m->index_count_of[k][s]};
        }
        out->count += 1;
    }
    out->vertex_count += m->vertex_count;
    out->index_count  += m->index_count;
    return true;
}

static bool iso_surfaces_extract_gpu(md_gto_iso_surfaces_t* out, const md_gto_iso_surface_t* surfaces, uint32_t count, const md_gto_iso_surfaces_desc_t* desc, struct md_allocator_i* alloc) {
    if (count > MD_GTO_ISO_GPU_MAX_FIELDS) {
        MD_LOG_ERROR("md_gto_iso_surfaces_extract: %u surfaces, and the GPU takes %d at once", count, MD_GTO_ISO_GPU_MAX_FIELDS);
        return false;
    }
    const md_gto_iso_field_t* fields[MD_GTO_ISO_GPU_MAX_FIELDS];
    for (uint32_t k = 0; k < count; ++k) fields[k] = surfaces[k].field;
    md_gto_iso_gpu_set_t* set = md_gto_iso_gpu_set_create(desc->stream, desc->basis, desc->atom_xyz, desc->atom_xyz_stride, fields, count, alloc);
    if (!set) return false;
    md_gto_iso_gpu_desc_t gd;
    md_gto_iso_gpu_desc_init(&gd, surfaces, count, desc->cell_size);
    md_gto_iso_gpu_mesh_t mesh;
    bool ok = md_gto_iso_gpu_extract(desc->stream, set, &gd, &mesh);
    if (ok) {
        ok = md_gto_iso_surfaces_add_gpu_mesh(out, &mesh, alloc);
        md_gto_iso_gpu_mesh_free(desc->stream, &mesh);
    }
    md_gto_iso_gpu_set_destroy(desc->stream, set);
    return ok;
}

// ---------------------------------------------------------------------------------------------
// One orbital or density, for kernels that run without md_gpu
// ---------------------------------------------------------------------------------------------

// Where its surfaces are, of the isovalues from the least one up, and the set of it, which is on the host. NULL, logged
static md_gto_iso_gpu_set_t* isog_set_on_host(float origin[3], float* cell_size, uint32_t* brick_level, const md_gto_basis_t* basis, const float* atom_xyz, size_t atom_xyz_stride,
                                              const md_gto_iso_field_t* field, double least_iso, double h, struct md_allocator_i* alloc) {
    double lo[3], hi[3], root[3];
    iso_surface_box(&field->f, least_iso, lo, hi);
    const int L = iso_root_box(lo, hi, 4.0 * h, root);
    if (L > ISOG_MAX_BRICK_LEVEL) {
        MD_LOG_ERROR("md_gto_iso_gpu: the surface spans more than %u cells of %g bohr", 4u << ISOG_MAX_BRICK_LEVEL, h);
        return NULL;
    }
    for (int k = 0; k < 3; ++k) origin[k] = (float)root[k];
    *cell_size = (float)h;
    *brick_level = (uint32_t)L;
    return isog_set_create(NULL, basis, atom_xyz, atom_xyz_stride, &field, 1, alloc, 0);
}

// Copies after each other, in memory of theirs. NULL, logged
static char* isog_copies(size_t* out_size, size_t* at, const void* const* from, const size_t* size, size_t count, struct md_allocator_i* alloc) {
    size_t total = 0;
    for (size_t i = 0; i < count; ++i) {
        at[i] = total;
        total += MD_ALIGN_TO(size[i], 16);
    }
    *out_size = MD_MAX(total, 1);
    char* mem = (char*)md_alloc(alloc, *out_size);
    if (!mem) MD_LOG_ERROR("md_gto_iso_gpu: out of memory");
    for (size_t i = 0; i < count && mem; ++i) if (size[i]) md_memcpy(mem + at[i], from[i], size[i]);
    return mem;
}

bool md_gto_iso_gpu_orbital_create(md_gto_iso_gpu_orbital_t* out, const md_gto_basis_t* basis, const float* atom_xyz, size_t atom_xyz_stride,
                                   const md_gto_iso_field_t* orbital, double least_iso, double cell_size, struct md_allocator_i* alloc) {
    const double h = iso_lattice_float(cell_size);
    if (out) *out = (md_gto_iso_gpu_orbital_t){0};
    if (!out || !basis || !atom_xyz || !orbital || !alloc || !(least_iso > 0.0) || !(h > 0.0) || !orbital->f.of) {
        MD_LOG_ERROR("md_gto_iso_gpu_orbital_create: invalid arguments, or a field that is not an orbital");
        return false;
    }
    md_gto_iso_gpu_orbital_t o = { .alloc = alloc };
    md_gto_iso_gpu_set_t* set = isog_set_on_host(o.origin, &o.cell_size, &o.brick_level, basis, atom_xyz, atom_xyz_stride, orbital, least_iso, h, alloc);
    if (!set) return false;
    size_t num_prims = 0;
    for (uint32_t u = 0; u < set->num_radial; ++u) num_prims = MD_MAX(num_prims, (size_t)set->radial[u].prim + set->radial[u].nprim);

    const uint32_t n = set->num_shells;
    const void* from[] = { set->shells.cpu, set->shell_box.cpu, set->prims.cpu, set->orb.cpu, (const isog_orb_t*)set->orb.cpu + n, set->sh_src };
    const size_t size[MD_COUNTOF(from)] = { sizeof(isog_shell_t) * n, sizeof(md_gpu_float4) * 2 * MD_DIV_UP(n, ISOG_SHELL_BLOCK), sizeof(md_gpu_float2) * num_prims,
                                            sizeof(isog_orb_t) * n, sizeof(md_gpu_float4) * set->num_orb_c, sizeof(uint32_t) * n };
    size_t at[MD_COUNTOF(from)];
    char* mem = isog_copies(&o.mem_size, at, from, size, MD_COUNTOF(from), alloc);
    if (mem) {
        o.mem        = mem;
        o.fn_tail    = *(const float*)set->fn_tail.cpu;
        o.num_shells = n;
        o.num_boxes  = MD_DIV_UP(n, ISOG_SHELL_BLOCK);
        o.num_prims  = (uint32_t)num_prims;
        o.num_orb_c  = set->num_orb_c;
        o.shells     = mem + at[0];
        o.shell_box  = mem + at[1];
        o.prims      = mem + at[2];
        o.orb        = mem + at[3];
        o.orb_c      = mem + at[4];
        o.shell_ao   = (const uint32_t*)(mem + at[5]);
        *out = o;
    }
    md_gto_iso_gpu_set_destroy(NULL, set);
    return mem != NULL;
}

void md_gto_iso_gpu_orbital_free(md_gto_iso_gpu_orbital_t* orbital) {
    if (orbital && orbital->mem) md_free(orbital->alloc, orbital->mem, orbital->mem_size);
    if (orbital) *orbital = (md_gto_iso_gpu_orbital_t){0};
}

bool md_gto_iso_gpu_density_create(md_gto_iso_gpu_density_t* out, const md_gto_basis_t* basis, const float* atom_xyz, size_t atom_xyz_stride,
                                   const md_gto_iso_field_t* density, double least_iso, double cell_size, struct md_allocator_i* alloc) {
    const double h = iso_lattice_float(cell_size);
    if (out) *out = (md_gto_iso_gpu_density_t){0};
    const iso_density_t* d = density ? density->f.dens : NULL;
    bool products = d && !d->dmat && d->num_ao_shells <= ISOG_DFORM_MAX_SHELLS;
    for (int t = 0; products && t < d->num_terms; ++t) products = d->terms[t].b >= 0;
    if (!out || !basis || !atom_xyz || !products || !alloc || !(least_iso > 0.0) || !(h > 0.0)) {
        MD_LOG_ERROR("md_gto_iso_gpu_density_create: invalid arguments, or a field that is not a density of products");
        return false;
    }
    md_gto_iso_gpu_density_t o = { .alloc = alloc };
    md_gto_iso_gpu_set_t* set = isog_set_on_host(o.origin, &o.cell_size, &o.brick_level, basis, atom_xyz, atom_xyz_stride, density, least_iso, h, alloc);
    if (!set) return false;
    size_t num_prims = 0, num_crit = 0;
    for (uint32_t u = 0; u < set->num_radial; ++u) num_prims = MD_MAX(num_prims, (size_t)set->radial[u].prim + set->radial[u].nprim);
    for (uint32_t s = 0; s < set->num_shells; ++s) num_crit = MD_MAX(num_crit, (size_t)set->prof_shells[s].info2.y + set->prof_shells[s].info2.z);

    const uint32_t n = set->num_shells, na = set->num_ao;
    md_temp_scope_t temp = md_temp_begin();
    double *rows, *weight;
    size_t count;
    char* mem = NULL;
    float *c = NULL, *w = NULL;
    if (isog_density_square_rows(temp, d, na, &rows, &weight, &count)) {
        c = md_temp_alloc_array(temp, float, count * na + 1);
        w = md_temp_alloc_array(temp, float, count + 1);
    }
    if (c && w) {
        for (size_t i = 0; i < count * na; ++i) c[i] = (float)rows[i];
        for (size_t i = 0; i < count; ++i)      w[i] = (float)weight[i];
        const void*  from[] = { set->shells.cpu, set->shell_box.cpu, set->prims.cpu, set->crit.cpu, set->ao_nrm.cpu, set->ao_ijk.cpu, c, w };
        const size_t size[MD_COUNTOF(from)] = { sizeof(isog_shell_t) * n, sizeof(md_gpu_float4) * 2 * MD_DIV_UP(n, ISOG_SHELL_BLOCK), sizeof(md_gpu_float2) * num_prims,
                                                sizeof(md_gpu_float4) * num_crit, sizeof(float) * na, sizeof(uint32_t) * na, sizeof(float) * count * na, sizeof(float) * count };
        size_t at[MD_COUNTOF(from)];
        mem = isog_copies(&o.mem_size, at, from, size, MD_COUNTOF(from), alloc);
        if (mem) {
            o.mem           = mem;
            o.cutoff        = (float)pow(10.0, -(double)set->eps_exp);
            o.num_shells    = n;
            o.num_ao        = na;
            o.num_boxes     = MD_DIV_UP(n, ISOG_SHELL_BLOCK);
            o.num_prims     = (uint32_t)num_prims;
            o.num_crit      = (uint32_t)num_crit;
            o.num_functions = (uint32_t)count;
            o.shells        = mem + at[0];
            o.shell_box     = mem + at[1];
            o.prims         = mem + at[2];
            o.crit          = mem + at[3];
            o.ao_nrm        = (const float*)(mem + at[4]);
            o.ao_ijk        = (const uint32_t*)(mem + at[5]);
            o.functions     = (const float*)(mem + at[6]);
            o.weight        = (const float*)(mem + at[7]);
            *out = o;
        }
    } else {
        MD_LOG_ERROR("md_gto_iso_gpu_density_create: out of memory");
    }
    md_temp_end(temp);
    md_gto_iso_gpu_set_destroy(NULL, set);
    return mem != NULL;
}

void md_gto_iso_gpu_density_free(md_gto_iso_gpu_density_t* density) {
    if (density && density->mem) md_free(density->alloc, density->mem, density->mem_size);
    if (density) *density = (md_gto_iso_gpu_density_t){0};
}

// ---------------------------------------------------------------------------------------------
// The fields at arbitrary points: the vertex evaluators on the caller's points
// ---------------------------------------------------------------------------------------------

// Points of a piece at most: its scratch is ~52 bytes a point, 13 MB at this size
#define ISOG_EVAL_PIECE_MAX (1u << 18)
// Points of the first piece, before the device has timed one: a D form of ~150 AOs a group, ~10^4 multiply-adds
// a point, under a millisecond on a GTX 1060
#define ISOG_EVAL_PIECE_FIRST 4096u

// The evaluation at points, in pieces (md_gpu_pieces.h): a piece is a range of the points, every field asked for
// evaluated over it, and its own submission. The launch issues them all at once, the job a few ahead of the GPU.
struct md_gto_iso_gpu_eval_job_t {
    md_gpu_stream_t s;
    const md_gto_iso_gpu_set_t* set;
    md_gto_iso_gpu_eval_desc_t desc;
    isog_args_t a;
    isog_vkernel_t vk;
    uint32_t stride;
    md_gpu_mem_t m_fields, m_counters, m_vpos, m_vinfo, m_vdone, m_vval;
    md_gpu_pieces_t pieces;
    bool failed;
    md_tick_t t0;
};

static void isog_eval_job_free(md_gto_iso_gpu_eval_job_t* j) {
    // stream ordered: after the pieces in flight
    md_gpu_stream_t s = j->s;
    if (j->m_fields.gpu)   md_gpu_free(s, j->m_fields.gpu);
    if (j->m_counters.gpu) md_gpu_free(s, j->m_counters.gpu);
    if (j->m_vpos.gpu)     md_gpu_free(s, j->m_vpos.gpu);
    if (j->m_vinfo.gpu)    md_gpu_free(s, j->m_vinfo.gpu);
    if (j->m_vdone.gpu)    md_gpu_free(s, j->m_vdone.gpu);
    if (j->m_vval.gpu)     md_gpu_free(s, j->m_vval.gpu);
    free(j);
}

// The points [off, off + nb), every field asked for; with the last of them the count of failures
static bool isog_eval_piece(md_gto_iso_gpu_eval_job_t* j, uint32_t off, uint32_t nb) {
    md_gpu_stream_t s = j->s;
    const md_gto_iso_gpu_eval_desc_t* desc = &j->desc;
    const uint32_t n = desc->num_xyz;
    isog_args_t a = j->a;
    a.count = nb;
    a.pts = desc->xyz + (md_gpu_addr_t)off * j->stride;
    const md_gpu_grid_t g_pts = isog_items(nb);
    const md_gpu_grid_t g_eval = j->vk.per_group ? isog_groups((nb + j->vk.per_group - 1) / j->vk.per_group) : isog_items(nb);
    bool ok = true;
    for (uint32_t k = 0; ok && k < desc->num_fields; ++k) {
        const size_t first = (size_t)k * n + off;      // this piece's first output of field k
        a.pts_field = desc->fields[k];
        a.mode = k == 0 ? 1u : 0u;                      // the positions once a piece, then only the field
        ok = MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_PLOAD), g_pts, a);
        a.mode = 0;
        a.vval = desc->out_gradient ? desc->out_gradient + first * sizeof(md_gpu_float4) : j->m_vval.gpu;
        ok = ok && md_gpu_memset(s, a.vval, 0xFF, sizeof(md_gpu_float4) * nb);    // NaN where no value is made
        ok = ok && MD_GPU_LAUNCH(s, isog_kernel(j->vk.k), g_eval, a);
        if (ok && desc->out_value) {
            a.pval = desc->out_value + first * sizeof(float);
            ok = MD_GPU_LAUNCH(s, isog_kernel(ISOG_K_PSTORE), g_pts, a);
        }
    }
    if (ok && off + nb >= n && desc->out_failed) ok = md_gpu_copy(s, desc->out_failed, j->m_counters.gpu + 7 * sizeof(uint32_t), sizeof(uint32_t));
    return ok;
}

// Issues what the pieces have room for; false when a piece could not be issued
static bool isog_eval_issue(md_gto_iso_gpu_eval_job_t* j) {
    for (uint64_t n; !j->failed && (n = md_gpu_pieces_next(&j->pieces)) > 0;) {
        if (!isog_eval_piece(j, (uint32_t)j->pieces.issued, (uint32_t)n)) {
            MD_LOG_ERROR("md_gto_iso_gpu_evaluate: the evaluation could not be issued (%u points)", j->desc.num_xyz);
            j->failed = true;
        }
        md_gpu_pieces_end(&j->pieces, n);
    }
    return !j->failed;
}

static md_gto_iso_gpu_eval_job_t* isog_eval_job_create(md_gpu_stream_t s, const md_gto_iso_gpu_set_t* set, const md_gto_iso_gpu_eval_desc_t* desc,
                                                       const md_gpu_pieces_policy_t* policy) {
    if (!s || !set || !desc || !desc->xyz || desc->num_fields == 0 || desc->num_fields > MD_GTO_ISO_GPU_MAX_FIELDS ||
        (!desc->out_value && !desc->out_gradient) || (desc->xyz_stride & 3u)) {
        MD_LOG_ERROR("md_gto_iso_gpu_evaluate: invalid arguments");
        return NULL;
    }
    if (set->comp_kind) {
        MD_LOG_ERROR("md_gto_iso_gpu_evaluate: a composite field's set (LOL, ELF) is for extraction only; evaluate it on the CPU (md_gto_iso_field_evaluate)");
        return NULL;
    }
    for (uint32_t k = 0; k < desc->num_fields; ++k) {
        if (desc->fields[k] >= set->num_fields) {
            MD_LOG_ERROR("md_gto_iso_gpu_evaluate: field %u is not in the set (%u fields)", desc->fields[k], set->num_fields);
            return NULL;
        }
    }
    if (desc->num_xyz > 0 && (!isog_set_kernels(set) || !isog_set_current(s, set))) return NULL;

    md_gto_iso_gpu_eval_job_t* j = (md_gto_iso_gpu_eval_job_t*)calloc(1, sizeof(md_gto_iso_gpu_eval_job_t));
    if (!j) {
        MD_LOG_ERROR("md_gto_iso_gpu_evaluate: out of memory");
        return NULL;
    }
    j->s = s;
    j->set = set;
    j->desc = *desc;
    j->t0 = md_tick_now();
    const uint32_t n = desc->num_xyz;
    if (n == 0) {
        md_gpu_pieces_init(&j->pieces, s, 0, 1, 1, 1, policy);
        if (desc->out_failed && !md_gpu_memset(s, desc->out_failed, 0, sizeof(uint32_t))) j->failed = true;
        return j;
    }

    isog_args_set(&j->a, set);
    j->vk = isog_vertex_kernel(set, j->a.dform != 0u, false);
    if (!isog_have(j->vk.k) || !isog_have(ISOG_K_PLOAD) || !isog_have(ISOG_K_PSTORE)) {
        free(j);
        return NULL;
    }
    // a piece: whole groups of the evaluator (the last takes the rest), at most the scratch
    const uint32_t gran = j->vk.per_group ? j->vk.per_group : 64u;
    const uint32_t B = n < ISOG_EVAL_PIECE_MAX ? n : ISOG_EVAL_PIECE_MAX;
    j->stride = desc->xyz_stride ? desc->xyz_stride : 3u * (uint32_t)sizeof(float);
    // the vertices' state; vval the caller's gradients where they are wanted
    j->m_fields   = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, sizeof(isog_field_t) * MD_GTO_ISO_GPU_MAX_FIELDS);
    j->m_counters = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, sizeof(uint32_t) * 12);
    j->m_vpos     = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, sizeof(md_gpu_float4) * B);
    j->m_vinfo    = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, sizeof(md_gpu_uint4) * B);
    j->m_vdone    = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, sizeof(uint32_t) * B);
    j->m_vval     = desc->out_gradient ? (md_gpu_mem_t){0} : md_gpu_malloc(s, MD_GPU_MEM_DEVICE, sizeof(md_gpu_float4) * B);
    bool ok = j->m_fields.gpu && j->m_counters.gpu && j->m_vpos.gpu && j->m_vinfo.gpu && j->m_vdone.gpu && (desc->out_gradient || j->m_vval.gpu);
    if (!ok) MD_LOG_ERROR("md_gto_iso_gpu_evaluate: out of device memory (%u points)", B);
    if (ok) {
        // the fields as the extraction uploads them, all 16 (unrolled loops may read past num_fields); their iso
        // values are not read by an evaluation
        isog_field_t fields[MD_GTO_ISO_GPU_MAX_FIELDS];
        memset(fields, 0, sizeof(fields));
        memcpy(fields, set->fields, sizeof(isog_field_t) * set->num_fields);
        ok = md_gpu_upload(s, j->m_fields.gpu, fields, sizeof(fields)) && md_gpu_memset(s, j->m_counters.gpu, 0, sizeof(uint32_t) * 12);
    }
    if (!ok) {
        isog_eval_job_free(j);
        return NULL;
    }
    j->a.fields   = j->m_fields.gpu;
    j->a.counters = j->m_counters.gpu;
    j->a.count_in = j->m_counters.gpu;     // valid wherever a kernel may read it (llvmpipe loads both sides of a select)
    j->a.vpos     = j->m_vpos.gpu;
    j->a.vinfo    = j->m_vinfo.gpu;
    j->a.vdone    = j->m_vdone.gpu;
    j->a.pts_stride = j->stride / 4u;
    md_gpu_pieces_init(&j->pieces, s, n, ISOG_EVAL_PIECE_FIRST, gran, B, policy);
    return j;
}

static void isog_eval_job_log(const md_gto_iso_gpu_eval_job_t* j, const char* what) {
    char buf[384];
    md_gpu_pieces_describe(&j->pieces, buf, sizeof(buf));
    MD_LOG_DEBUG("md_gto_iso_gpu_evaluate: %u points x %u fields %s after %.1f ms: %s", j->desc.num_xyz, j->desc.num_fields, what,
                 md_tick_to_seconds(md_tick_now() - j->t0) * 1e3, buf);
}

bool md_gto_iso_gpu_evaluate_launch(md_gpu_stream_t s, const md_gto_iso_gpu_set_t* set, const md_gto_iso_gpu_eval_desc_t* desc) {
    md_gpu_pieces_policy_t all = {0};
    all.ahead_ms = -1.0;    // every piece at once: a launch never waits
    md_gto_iso_gpu_eval_job_t* j = isog_eval_job_create(s, set, desc, &all);
    if (!j) return false;
    const bool ok = isog_eval_issue(j);
    isog_eval_job_free(j);
    return ok;
}

md_gto_iso_gpu_eval_job_t* md_gto_iso_gpu_evaluate_job_begin(md_gpu_stream_t s, const md_gto_iso_gpu_set_t* set, const md_gto_iso_gpu_eval_desc_t* desc,
                                                             const md_gpu_pieces_policy_t* policy) {
    md_gto_iso_gpu_eval_job_t* j = isog_eval_job_create(s, set, desc, policy);
    if (!j) return NULL;
    if (!isog_eval_issue(j)) {      // the GPU starts at once
        isog_eval_job_free(j);
        return NULL;
    }
    return j;
}

md_gto_iso_gpu_job_status_t md_gto_iso_gpu_evaluate_job_poll(md_gto_iso_gpu_eval_job_t* j, double budget_ms) {
    if (!j || j->failed) return MD_GTO_ISO_GPU_JOB_FAILED;
    const md_tick_t t0 = md_tick_now();
    for (;;) {
        if (md_gpu_pieces_poll(&j->pieces)) {
            if (j->pieces.num_pieces) isog_eval_job_log(j, "done");
            return MD_GTO_ISO_GPU_JOB_DONE;
        }
        if (!isog_eval_issue(j)) return MD_GTO_ISO_GPU_JOB_FAILED;
        if (budget_ms < 0.0) {
            md_gpu_pieces_wait(&j->pieces);
            continue;
        }
        if (md_tick_to_seconds(md_tick_now() - t0) * 1e3 >= budget_ms) return MD_GTO_ISO_GPU_JOB_RUNNING;
        // within the budget: the oldest piece may pass in a moment, the next one then issued sooner
        if (j->pieces.head == j->pieces.tail) continue;
        if (!md_gpu_sync_is_complete(j->pieces.mark[j->pieces.head % MD_GPU_PIECES_MARKS].sync)) return MD_GTO_ISO_GPU_JOB_RUNNING;
    }
}

float md_gto_iso_gpu_evaluate_job_progress(const md_gto_iso_gpu_eval_job_t* j) {
    return j ? md_gpu_pieces_progress(&j->pieces) : 0.0f;
}

bool md_gto_iso_gpu_evaluate_job_end(md_gto_iso_gpu_eval_job_t* j) {
    if (!j) return false;
    const bool done = !j->failed && md_gpu_pieces_done(&j->pieces);
    if (!done && !j->failed) isog_eval_job_log(j, "cancelled");
    isog_eval_job_free(j);
    return done;
}

// 10 bits of x spread to every third bit
static inline uint32_t isog_morton_spread(uint32_t x) {
    x &= 0x3FFu;
    x = (x | (x << 16)) & 0x030000FFu;
    x = (x | (x << 8))  & 0x0300F00Fu;
    x = (x | (x << 4))  & 0x030C30C3u;
    x = (x | (x << 2))  & 0x09249249u;
    return x;
}

void md_gto_iso_gpu_morton_order(uint32_t* out, const float* xyz, size_t xyz_stride, size_t count) {
    if (!out || !xyz || count == 0) return;
    const size_t st = xyz_stride ? xyz_stride : 3 * sizeof(float);
#define ISOG_P(i) ((const float*)((const char*)xyz + (i) * st))
    float lo[3] = {FLT_MAX, FLT_MAX, FLT_MAX}, hi[3] = {-FLT_MAX, -FLT_MAX, -FLT_MAX};
    for (size_t i = 0; i < count; ++i) {
        const float* p = ISOG_P(i);
        for (int c = 0; c < 3; ++c) { lo[c] = MD_MIN(lo[c], p[c]); hi[c] = MD_MAX(hi[c], p[c]); }
    }
    float scl[3];
    for (int c = 0; c < 3; ++c) scl[c] = hi[c] > lo[c] ? 1023.0f / (hi[c] - lo[c]) : 0.0f;
    md_temp_scope_t temp = md_temp_begin();
    uint32_t* code = md_temp_alloc_array(temp, uint32_t, count);
    uint32_t* tmp = md_temp_alloc_array(temp, uint32_t, count);
    if (!code || !tmp) {
        md_temp_end(temp);
        for (size_t i = 0; i < count; ++i) out[i] = (uint32_t)i;   // as they come
        return;
    }
    for (size_t i = 0; i < count; ++i) {
        const float* p = ISOG_P(i);
        uint32_t q[3];
        for (int c = 0; c < 3; ++c) {
            const float t = (p[c] - lo[c]) * scl[c];
            q[c] = t > 0.0f ? (t < 1023.0f ? (uint32_t)t : 1023u) : 0u;     // NaN to 0
        }
        code[i] = isog_morton_spread(q[0]) | (isog_morton_spread(q[1]) << 1) | (isog_morton_spread(q[2]) << 2);
        out[i] = (uint32_t)i;
    }
#undef ISOG_P
    // the 30 bits of the codes, 10 at a time, least significant first: stable, so equal codes keep the points'
    // order (as sorting code << 32 | index would)
    uint32_t* src = out;
    uint32_t* dst = tmp;
    for (uint32_t shift = 0; shift < 30; shift += 10) {
        uint32_t hist[1025];
        memset(hist, 0, sizeof(hist));
        for (size_t i = 0; i < count; ++i) hist[((code[src[i]] >> shift) & 1023u) + 1] += 1;
        for (uint32_t b = 0; b < 1024; ++b) hist[b + 1] += hist[b];
        for (size_t i = 0; i < count; ++i) dst[hist[(code[src[i]] >> shift) & 1023u]++] = src[i];
        uint32_t* t = src; src = dst; dst = t;
    }
    if (src != out) memcpy(out, src, sizeof(uint32_t) * count);
    md_temp_end(temp);
}

bool md_gto_iso_gpu_evaluate(md_gpu_stream_t s, const md_gto_iso_gpu_set_t* set, const uint32_t* fields, uint32_t num_fields,
                             const float* xyz, size_t xyz_stride, size_t num_xyz, float* out_value, float* out_gradient) {
    if (!s || !set || !fields || num_fields == 0 || num_fields > MD_GTO_ISO_GPU_MAX_FIELDS || (num_xyz && !xyz) ||
        (!out_value && !out_gradient) || num_xyz > UINT32_MAX) {
        MD_LOG_ERROR("md_gto_iso_gpu_evaluate: invalid arguments");
        return false;
    }
    if (num_xyz == 0) return true;
    const size_t n = num_xyz;
    const size_t st = xyz_stride ? xyz_stride : 3 * sizeof(float);

    // a Morton curve through the points' box
    md_temp_scope_t temp = md_temp_begin();
    uint32_t* order = md_temp_alloc_array(temp, uint32_t, n);
    md_gpu_float4* pts = md_temp_alloc_array(temp, md_gpu_float4, n);
    if (!order || !pts) {
        md_temp_end(temp);
        MD_LOG_ERROR("md_gto_iso_gpu_evaluate: out of memory");
        return false;
    }
    md_gto_iso_gpu_morton_order(order, xyz, st, n);
    for (size_t r = 0; r < n; ++r) {
        const float* p = (const float*)((const char*)xyz + (size_t)order[r] * st);
        pts[r] = (md_gpu_float4){p[0], p[1], p[2], 1.0f};
    }

    // device: the points, the outputs and the count of failures; then all of it to one host-readable buffer
    const size_t bv = out_value ? sizeof(float) * num_fields * n : 0;
    const size_t bg = out_gradient ? sizeof(md_gpu_float4) * num_fields * n : 0;
    md_gpu_mem_t d_pts = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, sizeof(md_gpu_float4) * n);
    md_gpu_mem_t d_out = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, bv + bg + 16);
    md_gpu_mem_t h_out = md_gpu_malloc(s, MD_GPU_MEM_HOST_READ, bv + bg + 16);
    bool ok = d_pts.gpu && d_out.gpu && h_out.gpu;
    if (ok) {
        md_gto_iso_gpu_eval_desc_t d;
        memset(&d, 0, sizeof(d));
        d.xyz = d_pts.gpu;
        d.xyz_stride = sizeof(md_gpu_float4);
        d.num_xyz = (uint32_t)n;
        d.num_fields = num_fields;
        memcpy(d.fields, fields, sizeof(uint32_t) * num_fields);
        d.out_value    = out_value ? d_out.gpu : 0;
        d.out_gradient = out_gradient ? d_out.gpu + bv : 0;
        d.out_failed   = d_out.gpu + bv + bg;
        ok = md_gpu_upload(s, d_pts.gpu, pts, sizeof(md_gpu_float4) * n)
          && md_gto_iso_gpu_evaluate_launch(s, set, &d)
          && md_gpu_copy(s, h_out.gpu, d_out.gpu, bv + bg + sizeof(uint32_t));
        if (ok) {
            md_gpu_stream_sync(s);
            const float* hv = (const float*)h_out.cpu;
            const md_gpu_float4* hg = (const md_gpu_float4*)((const char*)h_out.cpu + bv);
            const uint32_t failed = *(const uint32_t*)((const char*)h_out.cpu + bv + bg);
            for (uint32_t k = 0; k < num_fields; ++k) {
                for (size_t r = 0; r < n; ++r) {
                    const size_t i = (size_t)order[r];
                    if (out_value) out_value[(size_t)k * n + i] = hv[(size_t)k * n + r];
                    if (out_gradient) {
                        const md_gpu_float4 g = hg[(size_t)k * n + r];
                        float* o = out_gradient + 3 * ((size_t)k * n + i);
                        o[0] = g.x; o[1] = g.y; o[2] = g.z;
                    }
                }
            }
            if (failed) {
                MD_LOG_ERROR("md_gto_iso_gpu_evaluate: %u values could not be made (too many shells reach their points)", failed);
                ok = false;
            }
        }
    } else {
        MD_LOG_ERROR("md_gto_iso_gpu_evaluate: out of device memory (%zu points)", n);
    }
    if (d_pts.gpu) md_gpu_free(s, d_pts.gpu);
    if (d_out.gpu) md_gpu_free(s, d_out.gpu);
    if (h_out.gpu) md_gpu_free(s, h_out.gpu);
    md_temp_end(temp);
    return ok;
}
