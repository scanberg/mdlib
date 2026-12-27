#include <md_topo.h>

#include <core/md_platform.h>
#include <core/md_log.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_grid.h>
#include <core/md_array.h>
#include <core/md_executor.h>

#include <float.h>

#if MD_DEBUG
#include <core/md_hash.h>
#include <stdlib.h>

#endif

static inline void index_to_world_matrix(float out_mat[4][4], const md_grid_t* grid) {
    out_mat[0][0] = grid->orientation.elem[0][0] * grid->spacing.elem[0];
    out_mat[0][1] = grid->orientation.elem[0][1] * grid->spacing.elem[0];
    out_mat[0][2] = grid->orientation.elem[0][2] * grid->spacing.elem[0];
    out_mat[0][3] = 0.0f;
    out_mat[1][0] = grid->orientation.elem[1][0] * grid->spacing.elem[1];
    out_mat[1][1] = grid->orientation.elem[1][1] * grid->spacing.elem[1];
    out_mat[1][2] = grid->orientation.elem[1][2] * grid->spacing.elem[1];
    out_mat[1][3] = 0.0f;
    out_mat[2][0] = grid->orientation.elem[2][0] * grid->spacing.elem[2];
    out_mat[2][1] = grid->orientation.elem[2][1] * grid->spacing.elem[2];
    out_mat[2][2] = grid->orientation.elem[2][2] * grid->spacing.elem[2];
    out_mat[2][3] = 0.0f;
    out_mat[3][0] = grid->origin.elem[0];
    out_mat[3][1] = grid->origin.elem[1];
    out_mat[3][2] = grid->origin.elem[2];
    out_mat[3][3] = 1.0f;

    // Incorporate a half voxel offset to move to voxel centers
    out_mat[3][0] += 0.5f * (out_mat[0][0] + out_mat[1][0] + out_mat[2][0]);
    out_mat[3][1] += 0.5f * (out_mat[0][1] + out_mat[1][1] + out_mat[2][1]);
    out_mat[3][2] += 0.5f * (out_mat[0][2] + out_mat[1][2] + out_mat[2][2]);
}

#if MD_ENABLE_GPU

#include <core/md_gpu.h>
#include <topo_gpu_shaders.inl>

/* ---------------------------------------------------------------------------
   Kernels. One per Slang file. The generated *_kernel() descriptors carry the
   group size and argument-struct size, so nothing here repeats [numthreads].
   --------------------------------------------------------------------------- */
static md_gpu_kernel_t k_bidirectional_manifold    = NULL;
static md_gpu_kernel_t k_path_compression          = NULL;
static md_gpu_kernel_t k_critical_points           = NULL;
static md_gpu_kernel_t k_critical_point_compaction = NULL;
static md_gpu_kernel_t k_vertex_edge_extraction    = NULL;

static void ensure_kernel(md_gpu_device_t device, md_gpu_kernel_t* slot, md_gpu_kernel_desc_t desc) {
    if (*slot) return;
    *slot = md_gpu_kernel_create(device, &desc);
    if (!*slot) MD_LOG_ERROR("md_topo: failed to create kernel '%s': %s", desc.label, md_gpu_last_error());
}

// The GTO kernel, see the GPU sweep at the end of the file.
static bool topo_gto_gpu_ensure(md_gpu_device_t device);
static void topo_gto_gpu_release(void);

void md_topo_gpu_initialize(md_gpu_device_t device) {
    if (!device) return;
    ensure_kernel(device, &k_bidirectional_manifold,    md_shader_bidirectional_manifold_main_kernel());
    ensure_kernel(device, &k_path_compression,          md_shader_path_compression_main_kernel());
    ensure_kernel(device, &k_critical_points,           md_shader_critical_points_main_kernel());
    ensure_kernel(device, &k_critical_point_compaction, md_shader_critical_point_compaction_main_kernel());
    ensure_kernel(device, &k_vertex_edge_extraction,    md_shader_vertex_edge_extraction_main_kernel());
    topo_gto_gpu_ensure(device);
}

void md_topo_gpu_shutdown(void) {
    topo_gto_gpu_release();
    if (k_bidirectional_manifold)    { md_gpu_kernel_destroy(k_bidirectional_manifold);    k_bidirectional_manifold = NULL; }
    if (k_path_compression)          { md_gpu_kernel_destroy(k_path_compression);          k_path_compression = NULL; }
    if (k_critical_points)           { md_gpu_kernel_destroy(k_critical_points);           k_critical_points = NULL; }
    if (k_critical_point_compaction) { md_gpu_kernel_destroy(k_critical_point_compaction); k_critical_point_compaction = NULL; }
    if (k_vertex_edge_extraction)    { md_gpu_kernel_destroy(k_vertex_edge_extraction);    k_vertex_edge_extraction = NULL; }
}

// Meta buffer: shared by every kernel in the chain.
typedef struct {
    uint32_t vertex_count;  // total CP count (critical_points output)
    uint32_t edge_count;    // actual edge count (extraction output)
    uint32_t changed_read;  // path-compression convergence flag, read by shader
    uint32_t changed_write; // path-compression convergence flag, written by shader
    uint32_t counter;       // compaction write cursor
} topo_meta_t;

/* Argument structs, mirroring the kernels in src/shaders/topo/. The leading float4x4
   is at offset 0, where SPIR-V and MSL agree; md_gpu_float4x4 keeps it that way
   if anything is ever inserted before it.
   tools/check_gpu_arg_layout.py verifies these against the compiled shaders. */
typedef struct {
    md_gpu_float4x4 index_to_world;
    md_gpu_uint4    dims;
    float           scalar_threshold;
    md_gpu_addr_t   ascending;
    md_gpu_addr_t   descending;
    md_gpu_storage_tex_t vol_tex;
} topo_manifold_args_t;

typedef struct {
    md_gpu_float4x4 index_to_world;
    md_gpu_uint4    dims;
    float           scalar_threshold;
    md_gpu_addr_t   ascending;
    md_gpu_addr_t   descending;
    md_gpu_addr_t   meta;
} topo_path_args_t;

typedef struct {
    md_gpu_float4x4 index_to_world;
    md_gpu_uint4    dims;
    float           scalar_threshold;
    md_gpu_addr_t   ascending;
    md_gpu_addr_t   descending;
    md_gpu_addr_t   types;
    md_gpu_addr_t   meta;
    md_gpu_storage_tex_t vol_tex;
} topo_critical_args_t;

typedef struct {
    md_gpu_float4x4 index_to_world;
    md_gpu_uint4    dims;
    float           scalar_threshold;
    md_gpu_addr_t   types;
    md_gpu_addr_t   cp_indices;
    md_gpu_addr_t   meta;
    md_gpu_addr_t   voxel_to_vertex_idx;
    md_gpu_addr_t   vertex_types;
} topo_compact_args_t;

typedef struct {
    md_gpu_float4x4 index_to_world;
    md_gpu_uint4    dims;
    float           scalar_threshold;
    md_gpu_addr_t   cp_indices;
    md_gpu_addr_t   vertex_types;
    md_gpu_addr_t   vertex_data;
    md_gpu_addr_t   edges;
    md_gpu_addr_t   ascending;
    md_gpu_addr_t   descending;
    md_gpu_addr_t   voxel_to_vertex_idx;
    md_gpu_addr_t   meta;
    md_gpu_storage_tex_t vol_tex;
} topo_extract_args_t;

// Worst-case capacity ratios:
//   vert_cap = num_points / TOPO_VERT_RATIO  (1 CP per 8 voxels is very generous)
//   edge_cap = vert_cap * TOPO_EDGE_RATIO
#define TOPO_VERT_RATIO  8
#define TOPO_EDGE_RATIO  4
#define TOPO_VERT_CAP_MIN 64

struct md_topo_gpu_context {
    md_gpu_device_t device;
    md_gpu_stream_t stream;        // the stream the last record used; frees go here
    uint32_t        num_points;
    uint32_t        dim[3];
    uint32_t        vert_cap;
    uint32_t        edge_cap;

    // Scratch, device-local, allocated once for the lifetime of the context.
    md_gpu_addr_t   ascending;
    md_gpu_addr_t   descending;
    md_gpu_addr_t   voxel_types;
    md_gpu_addr_t   voxel_to_vert;
    md_gpu_addr_t   meta;          // topo_meta_t
    md_gpu_addr_t   grid_args;     // 3 x uint32, indirect dispatch dimensions

    // Results, device-local, sized to worst case.
    md_gpu_addr_t   indices;
    md_gpu_addr_t   verts;         // float4 per vertex
    md_gpu_addr_t   types;
    md_gpu_addr_t   edges;         // uint2 per edge

    // Host-readable mirrors, filled at the end of md_topo_gpu_record.
    md_gpu_mem_t    host_meta;     // topo_meta_t
    md_gpu_mem_t    host_verts;
    md_gpu_mem_t    host_types;
    md_gpu_mem_t    host_edges;
};

md_topo_gpu_context_t* md_topo_gpu_context_create(md_gpu_device_t device, uint32_t dim_x, uint32_t dim_y, uint32_t dim_z) {
    if (!device) return NULL;

    struct md_topo_gpu_context* ctx = (struct md_topo_gpu_context*)md_alloc(md_get_heap_allocator(), sizeof(struct md_topo_gpu_context));
    if (!ctx) return NULL;
    md_memset(ctx, 0, sizeof(*ctx));

    ctx->device     = device;
    ctx->num_points = dim_x * dim_y * dim_z;
    ctx->dim[0] = dim_x; ctx->dim[1] = dim_y; ctx->dim[2] = dim_z;

    uint32_t vert_cap = ctx->num_points / TOPO_VERT_RATIO;
    if (vert_cap < TOPO_VERT_CAP_MIN) vert_cap = TOPO_VERT_CAP_MIN;
    ctx->vert_cap = vert_cap;
    ctx->edge_cap = vert_cap * TOPO_EDGE_RATIO;

    md_gpu_stream_t s = md_gpu_stream_default(device, MD_GPU_STREAM_COMPUTE);
    ctx->stream = s;
    const size_t voxel_bytes = (size_t)ctx->num_points * sizeof(uint32_t);

    ctx->ascending     = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, voxel_bytes).gpu;
    ctx->descending    = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, voxel_bytes).gpu;
    ctx->voxel_types   = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, voxel_bytes).gpu;
    ctx->voxel_to_vert = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, voxel_bytes).gpu;
    ctx->meta          = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, sizeof(topo_meta_t)).gpu;
    ctx->grid_args     = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, 3 * sizeof(uint32_t)).gpu;

    ctx->indices = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, vert_cap * sizeof(uint32_t)).gpu;
    ctx->verts   = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, vert_cap * 4 * sizeof(float)).gpu;
    ctx->types   = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, vert_cap * sizeof(uint32_t)).gpu;
    ctx->edges   = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, ctx->edge_cap * 2 * sizeof(uint32_t)).gpu;

    ctx->host_meta  = md_gpu_malloc(s, MD_GPU_MEM_HOST_READ, sizeof(topo_meta_t));
    ctx->host_verts = md_gpu_malloc(s, MD_GPU_MEM_HOST_READ, vert_cap * 4 * sizeof(float));
    ctx->host_types = md_gpu_malloc(s, MD_GPU_MEM_HOST_READ, vert_cap * sizeof(uint32_t));
    ctx->host_edges = md_gpu_malloc(s, MD_GPU_MEM_HOST_READ, ctx->edge_cap * 2 * sizeof(uint32_t));

    if (!ctx->ascending || !ctx->descending || !ctx->voxel_types || !ctx->voxel_to_vert ||
        !ctx->meta || !ctx->grid_args || !ctx->indices || !ctx->verts || !ctx->types || !ctx->edges ||
        !ctx->host_meta.cpu || !ctx->host_verts.cpu || !ctx->host_types.cpu || !ctx->host_edges.cpu) {
        MD_LOG_ERROR("md_topo_gpu_context_create: allocation failed: %s", md_gpu_last_error());
        md_topo_gpu_context_destroy((md_topo_gpu_context_t*)ctx);
        return NULL;
    }
    return (md_topo_gpu_context_t*)ctx;
}

void md_topo_gpu_context_destroy(md_topo_gpu_context_t* context) {
    if (!context) return;
    struct md_topo_gpu_context* ctx = (struct md_topo_gpu_context*)context;
    // Non-blocking: freed at the end of the stream the context last recorded
    // into, so the memory is reused only once that work has completed.
    md_gpu_stream_t s = ctx->stream;
    if (s) {
        const md_gpu_addr_t all[] = {
            ctx->ascending, ctx->descending, ctx->voxel_types, ctx->voxel_to_vert, ctx->meta, ctx->grid_args,
            ctx->indices, ctx->verts, ctx->types, ctx->edges,
            ctx->host_meta.gpu, ctx->host_verts.gpu, ctx->host_types.gpu, ctx->host_edges.gpu,
        };
        for (size_t i = 0; i < sizeof(all) / sizeof(all[0]); ++i) md_gpu_free(s, all[i]);
    }
    md_free(md_get_heap_allocator(), ctx, sizeof(*ctx));
}

void md_topo_gpu_record(md_gpu_stream_t stream, md_topo_gpu_context_t* context,
                        md_gpu_texture_t volume, const md_grid_t* grid, float scalar_threshold) {
    if (!stream || !context || !grid) return;
    struct md_topo_gpu_context* ctx = (struct md_topo_gpu_context*)context;

    if (!k_bidirectional_manifold || !k_path_compression || !k_critical_points ||
        !k_critical_point_compaction || !k_vertex_edge_extraction) {
        MD_LOG_ERROR("md_topo_gpu_record: kernels not initialized");
        return;
    }
    ctx->stream = stream;

    md_gpu_float4x4 i2w;
    index_to_world_matrix((float(*)[4])i2w.m, grid);
    const md_gpu_uint4 dims = { grid->dim[0], grid->dim[1], grid->dim[2], 0 };

    const md_gpu_storage_tex_t vol = md_gpu_texture_storage(volume, 0);
    if (!vol.handle) {
        MD_LOG_ERROR("md_topo_gpu_record: the volume texture needs MD_GPU_TEX_STORAGE usage");
        return;
    }
    const size_t voxel_bytes = (size_t)ctx->num_points * sizeof(uint32_t);

    /* No barriers anywhere below: everything issued into `stream` runs in
       order and observes the previous step's writes. */

    // Per-call resets.
    md_gpu_memset(stream, ctx->voxel_to_vert, 0xFF, voxel_bytes);   // = -1
    md_gpu_memset(stream, ctx->meta, 0, sizeof(topo_meta_t));
    md_gpu_memset(stream, ctx->types, 0, ctx->vert_cap * sizeof(uint32_t));

    // Step 1: bidirectional manifold.
    topo_manifold_args_t ma = {0};
    ma.index_to_world = i2w; ma.dims = dims; ma.scalar_threshold = scalar_threshold;
    ma.ascending  = ctx->ascending;
    ma.descending = ctx->descending;
    ma.vol_tex    = vol;
    md_gpu_launch(stream, k_bidirectional_manifold, md_gpu_grid_for(k_bidirectional_manifold, dims.x, dims.y, dims.z), &ma, sizeof(ma));

    // Step 2: path compression, iterated with a GPU-side early-exit flag.
    uint32_t iterations = 0;
    {
        uint32_t max_dim = (uint32_t)MD_MAX(grid->dim[0], MD_MAX(grid->dim[1], grid->dim[2]));
        while (max_dim > (1U << iterations)) iterations++;
        iterations *= 2;
    }
    md_gpu_memset(stream, ctx->meta + offsetof(topo_meta_t, changed_read), 0xFF, 4);

    topo_path_args_t pa = {0};
    pa.index_to_world = i2w; pa.dims = dims; pa.scalar_threshold = scalar_threshold;
    pa.ascending  = ctx->ascending;
    pa.descending = ctx->descending;
    pa.meta       = ctx->meta;
    const md_gpu_grid_t path_grid = md_gpu_grid_for(k_path_compression, dims.x, dims.y, dims.z);
    for (uint32_t i = 0; i < iterations; ++i) {
        md_gpu_launch(stream, k_path_compression, path_grid, &pa, sizeof(pa));
        md_gpu_copy(stream, ctx->meta + offsetof(topo_meta_t, changed_read),
                            ctx->meta + offsetof(topo_meta_t, changed_write), 4);
        md_gpu_memset(stream, ctx->meta + offsetof(topo_meta_t, changed_write), 0, 4);
    }

    // Step 3: critical-point detection.
    topo_critical_args_t ca = {0};
    ca.index_to_world = i2w; ca.dims = dims; ca.scalar_threshold = scalar_threshold;
    ca.ascending  = ctx->ascending;
    ca.descending = ctx->descending;
    ca.types      = ctx->voxel_types;
    ca.meta       = ctx->meta;
    ca.vol_tex    = vol;
    md_gpu_launch(stream, k_critical_points, md_gpu_grid_for(k_critical_points, dims.x, dims.y, dims.z), &ca, sizeof(ca));

    // Step 4: compaction.
    topo_compact_args_t ka = {0};
    ka.index_to_world = i2w; ka.dims = dims; ka.scalar_threshold = scalar_threshold;
    ka.types               = ctx->voxel_types;
    ka.cp_indices          = ctx->indices;
    ka.meta                = ctx->meta;
    ka.voxel_to_vertex_idx = ctx->voxel_to_vert;
    ka.vertex_types        = ctx->types;
    md_gpu_launch(stream, k_critical_point_compaction, md_gpu_grid_for(k_critical_point_compaction, dims.x, dims.y, dims.z), &ka, sizeof(ka));

    /* Step 5: vertex + edge extraction. This used to be dispatched at
       worst-case capacity with a per-thread early-out; the vertex count that
       step 4 produced now drives an indirect launch, so only the compacted
       vertices are covered and the count never reaches the CPU. */
    topo_extract_args_t ea = {0};
    ea.index_to_world = i2w; ea.dims = dims; ea.scalar_threshold = scalar_threshold;
    ea.cp_indices          = ctx->indices;
    ea.vertex_types        = ctx->types;
    ea.vertex_data         = ctx->verts;
    ea.edges               = ctx->edges;
    ea.ascending           = ctx->ascending;
    ea.descending          = ctx->descending;
    ea.voxel_to_vertex_idx = ctx->voxel_to_vert;
    ea.meta                = ctx->meta;
    ea.vol_tex             = vol;

    md_gpu_make_grid(stream, ctx->grid_args, ctx->meta + offsetof(topo_meta_t, vertex_count),
                     k_vertex_edge_extraction);
    md_gpu_launch_indirect(stream, k_vertex_edge_extraction, ctx->grid_args, &ea, sizeof(ea));

    // Mirror the results where the CPU can read them.
    md_gpu_copy(stream, ctx->host_meta.gpu,  ctx->meta,  sizeof(topo_meta_t));
    md_gpu_copy(stream, ctx->host_verts.gpu, ctx->verts, ctx->vert_cap * 4 * sizeof(float));
    md_gpu_copy(stream, ctx->host_types.gpu, ctx->types, ctx->vert_cap * sizeof(uint32_t));
    md_gpu_copy(stream, ctx->host_edges.gpu, ctx->edges, ctx->edge_cap * 2 * sizeof(uint32_t));
}

bool md_topo_gpu_context_extract(md_topo_extremum_graph_t* out_graph, md_topo_gpu_context_t* context) {
    if (!context || !out_graph) return false;
    struct md_topo_gpu_context* ctx = (struct md_topo_gpu_context*)context;

    MD_ASSERT(out_graph->alloc);

    const topo_meta_t* meta = (const topo_meta_t*)ctx->host_meta.cpu;
    if (!meta) return false;

    const uint32_t num_vertices = meta->vertex_count;
    const uint32_t num_edges    = meta->edge_count;

    if (meta->changed_read != 0) {
        MD_LOG_ERROR("md_topo_gpu_context_extract: path compression did not fully converge - results may be approximate");
    }

    MD_LOG_DEBUG("Topology: %u vertices, %u edges", num_vertices, num_edges);

    if (num_vertices == 0) return false;

    md_allocator_i* alloc = out_graph->alloc;
    md_memset(out_graph, 0, sizeof(*out_graph));
    out_graph->alloc        = alloc;
    out_graph->num_vertices = num_vertices;
    out_graph->num_edges    = num_edges;

    out_graph->vertices = (md_topo_vert_t*)md_alloc(alloc, num_vertices * sizeof(md_topo_vert_t));
    out_graph->types    = (md_topo_critical_point_type_t*)md_alloc(alloc, num_vertices * sizeof(md_topo_critical_point_type_t));

    const float* vp = (const float*)ctx->host_verts.cpu;
    for (uint32_t i = 0; i < num_vertices; i++) {
        out_graph->vertices[i].x     = vp[i * 4 + 0];
        out_graph->vertices[i].y     = vp[i * 4 + 1];
        out_graph->vertices[i].z     = vp[i * 4 + 2];
        out_graph->vertices[i].value = vp[i * 4 + 3];
    }

    const uint32_t* tp = (const uint32_t*)ctx->host_types.cpu;
    for (uint32_t i = 0; i < num_vertices; i++) {
        out_graph->types[i] = (md_topo_critical_point_type_t)tp[i];
    }

    if (num_edges > 0) {
        out_graph->edges = (md_topo_edge_t*)md_alloc(alloc, num_edges * sizeof(md_topo_edge_t));
        md_memcpy(out_graph->edges, ctx->host_edges.cpu, num_edges * sizeof(md_topo_edge_t));
    }

    return true;
}

#endif

void md_topo_simplify(md_topo_extremum_graph_t* out_graph, const md_topo_extremum_graph_t* in_graph,
    float threshold, bool do_prune_duplicate_saddles)
{
    MD_ASSERT(out_graph);
    MD_ASSERT(in_graph);

    md_allocator_i* alloc = out_graph->alloc ? out_graph->alloc : md_get_heap_allocator();
    md_topo_extremum_graph_free(out_graph);
    out_graph->alloc = alloc;

    if (!in_graph->vertices || in_graph->num_vertices == 0) return;

    md_temp_scope_t temp_scope = md_temp_begin_avoid(alloc);
    md_allocator_i* temp_alloc = md_temp_allocator(temp_scope);

    // Working copies (may grow during pruning)
    md_array(int)             vertex_type = md_array_create(int,            in_graph->num_vertices, temp_alloc);
    md_array(md_topo_vert_t)  vertex      = md_array_create(md_topo_vert_t, in_graph->num_vertices, temp_alloc);
    md_array(md_topo_edge_t)  edge        = md_array_create(md_topo_edge_t, in_graph->num_edges,    temp_alloc);
    md_array(md_array(int))   vertex_adj  = md_array_create(md_array(int),  in_graph->num_vertices, temp_alloc);

    md_memcpy(vertex_type, in_graph->types,    in_graph->num_vertices * sizeof(int));
    md_memcpy(vertex,      in_graph->vertices, in_graph->num_vertices * sizeof(md_topo_vert_t));
    md_memset(vertex_adj,  0,                  in_graph->num_vertices * sizeof(md_array(int)));
    md_memcpy(edge,        in_graph->edges,    in_graph->num_edges    * sizeof(md_topo_edge_t));

    // Build adjacency
    for (size_t i = 0; i < md_array_size(edge); ++i) {
        md_topo_edge_t e = edge[i];
        md_array_push(vertex_adj[e.from], (int)e.to,   temp_alloc);
        md_array_push(vertex_adj[e.to],   (int)e.from, temp_alloc);
    }

    // Kill vertices below threshold
    if (threshold > 0.0f) {
        for (size_t i = 0; i < md_array_size(vertex); ++i) {
            if (vertex[i].value < threshold) {
                vertex_type[i] = 0;
            }
        }
    }

    // Prune duplicate saddles between maxima pairs
    if (do_prune_duplicate_saddles) {
        // Split multi-connected saddles (3+ adjacencies) into per-pair saddles
        for (size_t i = 0; i < md_array_size(vertex); ++i) {
            if (vertex_type[i] != MD_TOPO_SPLIT_SADDLE) continue;
            size_t num_adj = md_array_size(vertex_adj[i]);
            if (num_adj <= 2) continue;
            for (size_t j = 0; j < num_adj - 1; ++j) {
                for (size_t k = j + 1; k < num_adj; ++k) {
                    int max_a = vertex_adj[i][j];
                    int max_b = vertex_adj[i][k];
                    md_topo_vert_t new_saddle = vertex[i];
                    md_array_push(vertex,      new_saddle,           temp_alloc);
                    md_array_push(vertex_adj,  NULL,                 temp_alloc);
                    md_array_push(vertex_type, MD_TOPO_SPLIT_SADDLE, temp_alloc);
                    int ns = (int)(md_array_size(vertex) - 1);
                    md_array_push(vertex_adj[ns], max_a, temp_alloc);
                    md_array_push(vertex_adj[ns], max_b, temp_alloc);
                    md_topo_edge_t ea = { (uint32_t)max_a, (uint32_t)ns };
                    md_topo_edge_t eb = { (uint32_t)max_b, (uint32_t)ns };
                    md_array_push(edge, ea, temp_alloc);
                    md_array_push(edge, eb, temp_alloc);
                }
            }
            vertex_type[i] = 0;  // Kill original multi-saddle
        }

        // For each maxima pair, keep only the highest-valued connecting saddle
        md_array(int) saddle_list = 0;
        for (size_t i = 0; i < md_array_size(vertex) - 1; ++i) {
            if (vertex_type[i] != MD_TOPO_MAXIMUM) continue;
            for (size_t j = i + 1; j < md_array_size(vertex); ++j) {
                if (vertex_type[j] != MD_TOPO_MAXIMUM) continue;

                md_array_shrink(saddle_list, 0);
                for (size_t k = 0; k < md_array_size(vertex); ++k) {
                    if (vertex_type[k] != MD_TOPO_SPLIT_SADDLE) continue;
                    if (md_array_size(vertex_adj[k]) != 2) continue;
                    bool ci = false, cj = false;
                    for (size_t m = 0; m < 2; ++m) {
                        int v = vertex_adj[k][m];
                        if (v == (int)i) ci = true;
                        if (v == (int)j) cj = true;
                    }
                    if (ci && cj) md_array_push(saddle_list, (int)k, temp_alloc);
                }

                if (md_array_size(saddle_list) > 1) {
                    float best_val = -FLT_MAX;
                    int   best_idx = -1;
                    for (size_t k = 0; k < md_array_size(saddle_list); ++k) {
                        int idx = saddle_list[k];
                        if (vertex[idx].value > best_val) {
                            best_val = vertex[idx].value;
                            best_idx = idx;
                        }
                    }
                    for (size_t k = 0; k < md_array_size(saddle_list); ++k) {
                        int idx = saddle_list[k];
                        if (idx != best_idx) vertex_type[idx] = 0;
                    }
                }
            }
        }
    }

    // Build compact remap: surviving vertices get sequential indices
    uint32_t num_vertices = 0;
    md_array(int) vertex_remap = md_array_create(int, md_array_size(vertex), temp_alloc);
    md_memset(vertex_remap, -1, md_array_bytes(vertex_remap));
    for (size_t i = 0; i < md_array_size(vertex_type); ++i) {
        if (vertex_type[i] == 0) continue;
        vertex_remap[i] = (int)num_vertices++;
    }

    if (num_vertices == 0) {
        goto done;
    }

    out_graph->num_vertices = num_vertices;
    out_graph->vertices     = (md_topo_vert_t*)md_alloc(alloc, num_vertices * sizeof(md_topo_vert_t));
    out_graph->types        = (md_topo_critical_point_type_t*)md_alloc(alloc, num_vertices * sizeof(md_topo_critical_point_type_t));

    for (size_t i = 0; i < md_array_size(vertex_type); ++i) {
        int idx = vertex_remap[i];
        if (idx == -1) continue;
        out_graph->vertices[idx] = vertex[i];
        out_graph->types[idx]    = (md_topo_critical_point_type_t)vertex_type[i];
    }

    // Count surviving edges
    uint32_t num_edges = 0;
    for (size_t i = 0; i < md_array_size(edge); ++i) {
        if (vertex_remap[edge[i].from] != -1 && vertex_remap[edge[i].to] != -1) num_edges++;
    }
    out_graph->num_edges = num_edges;
    out_graph->edges     = (md_topo_edge_t*)md_alloc(alloc, num_edges * sizeof(md_topo_edge_t));

    uint32_t ec = 0;
    for (size_t i = 0; i < md_array_size(edge); ++i) {
        int from = vertex_remap[edge[i].from];
        int to   = vertex_remap[edge[i].to];
        if (from != -1 && to != -1) {
            out_graph->edges[ec].from = (uint32_t)from;
            out_graph->edges[ec].to   = (uint32_t)to;
            ec++;
        }
    }
done:
    md_temp_end(temp_scope);
}

void md_topo_count_vertex_types(uint32_t out_counts[MD_TOPO_NUM_TYPES], const md_topo_extremum_graph_t* graph) {
    if (!graph || !out_counts) return;
    md_memset(out_counts, 0, sizeof(uint32_t) * MD_TOPO_NUM_TYPES);
    for (uint32_t i = 0; i < graph->num_vertices; ++i) {
        md_topo_critical_point_type_t type = graph->types[i];
        if (0 <= type && type < MD_TOPO_NUM_TYPES) {
            out_counts[type]++;
        }
    }
}

void md_topo_extremum_graph_free(md_topo_extremum_graph_t* graph) {
    if (graph && graph->alloc) {
        md_allocator_i* alloc = graph->alloc;
        if (graph->vertices) md_free(alloc, graph->vertices, graph->num_vertices * sizeof(md_topo_vert_t));
        if (graph->types)    md_free(alloc, graph->types,    graph->num_vertices * sizeof(md_topo_critical_point_type_t));
        if (graph->edges)    md_free(alloc, graph->edges,    graph->num_edges    * sizeof(md_topo_edge_t));
        if (graph->vertices_f64) md_free(alloc, graph->vertices_f64, graph->num_vertices * sizeof(md_topo_vert_f64_t));
        md_memset(graph, 0, sizeof(md_topo_extremum_graph_t));
        graph->alloc = alloc;
    }
}

void md_topo_extremum_graph_copy(md_topo_extremum_graph_t* out_graph, const md_topo_extremum_graph_t* src_graph) {
    md_allocator_i* alloc = out_graph->alloc ? out_graph->alloc : md_get_heap_allocator();
    md_memset(out_graph, 0, sizeof(md_topo_extremum_graph_t));
    out_graph->alloc        = alloc;
    out_graph->num_vertices = src_graph->num_vertices;
    out_graph->num_edges    = src_graph->num_edges;

    out_graph->vertices = (md_topo_vert_t*)md_alloc(alloc, src_graph->num_vertices * sizeof(md_topo_vert_t));
    out_graph->types    = (md_topo_critical_point_type_t*)md_alloc(alloc, src_graph->num_vertices * sizeof(md_topo_critical_point_type_t));
    out_graph->edges    = (md_topo_edge_t*)md_alloc(alloc, src_graph->num_edges * sizeof(md_topo_edge_t));

    md_memcpy(out_graph->vertices, src_graph->vertices, src_graph->num_vertices * sizeof(md_topo_vert_t));
    md_memcpy(out_graph->types,    src_graph->types,    src_graph->num_vertices * sizeof(md_topo_critical_point_type_t));
    md_memcpy(out_graph->edges,    src_graph->edges,    src_graph->num_edges    * sizeof(md_topo_edge_t));
    if (src_graph->vertices_f64) {
        out_graph->vertices_f64 = (md_topo_vert_f64_t*)md_alloc(alloc, src_graph->num_vertices * sizeof(md_topo_vert_f64_t));
        md_memcpy(out_graph->vertices_f64, src_graph->vertices_f64, src_graph->num_vertices * sizeof(md_topo_vert_f64_t));
    }
}

// =====================================================================================================
// Certified critical points of a GTO electron density (CPU reference)
// =====================================================================================================
//
// Finds every non-degenerate critical point of
//
//     rho(r) = sum_{mu,nu} D_{mu nu} phi_mu(r) phi_nu(r)
//
// with rho >= rho_min, without sampling the field on a grid. Space is partitioned by an octree of
// cubes and every cube is PROVEN to contain either no critical point, or exactly one. Cubes that reach
// h_min without either proof are reported as unresolved (genuinely near-degenerate topology), grouped
// into clusters with the degree of grad rho on each cluster's box, sampled (a diagnostic, not a proof).
//
// The proofs need rigorous enclosures of grad rho and of the Hessian over a cube. They are built from
// the structure of the basis:
//   * every AO derivative is a product of 1D factors d^a/dx^a [x^i exp(-alpha x^2)] whose supremum over
//     an interval has a closed form (each monomial term peaks at |x| = sqrt(m / 2 alpha)),
//   * each AO is expanded to second order at the cube centre with a rigorous per-AO remainder, and the
//     density matrix only ever multiplies exact centre data, so its (large) core/valence cancellations
//     survive. Only a sixth order term ever sees |D|.
//
// Tests per cube X = c +- h, in this order (g, A, T = grad, Hessian, third derivatives of rho at c):
//   rho bound : rho <= rho_up < rho_min over X => no CP sought there.
//   exclusion : grad rho(c+d) in g + A d + 1/2 T[d,d] +- r over X. No zero if, for some axis k, the
//               component g_k + (A d)_k + 1/2 T_k[d,d] keeps its sign with margin r_k: bounded term by term
//               first (a fast path: the exact test below implies it, up to its 1e-12 margin), then
//               minimised exactly over the box.
//   Newton    : with Y ~ A^-1 (cofactors) and R = I - Y A, ||R|| < 1 puts every zero c + d of grad rho in X
//   distance    within a computable distance of d = -Y g; none in X if that ball misses X in some component.
//   Krawczyk  : on the 1.5x cube X' = c +- 1.5h, with [H] = A +- dH enclosing the Hessian over X':
//               K = c - Y g + (I - Y [H]) (X' - c), g known to within the screened shells' gradient tail.
//               K inside X' => exactly one zero in X', and every matrix in [H] is nonsingular, so the
//               Hessian's inertia (the CP's type) is the same throughout X'. Newton from c polishes it; the
//               cube keeps it if it lies in the cube itself (closed, plus 1e-9: a root on a face is found by
//               every cube sharing it, and deduplicated). Inflating is what catches roots on or near faces:
//               the root lattice is anchored to the world, so symmetric inputs put CPs exactly on its planes,
//               where no cube's own K could lie inside the cube (without it, water in its symmetry frame
//               leaves all 5 CPs unresolved). K disjoint from X' in some component => no zero in X'.
// A cube that splits passes its expansion on: a child that g + A d + 1/2 T[d,d] +- r of the parent excludes
// (by the axes or the Newton distance) already is not evaluated.
//
// The axes' exclusion fails along a soft direction of a near-degenerate CP (a small Hessian eigenvalue): the
// planes where the components of grad rho vanish nearly coincide along it, so all three cross every cube
// near that line, down to a size set by the eigenvalue. The Newton distance and Krawczyk's "no zero" outcome
// exclude those cubes. The CPU sweep alone rarely makes such cubes (it decides the region earlier), but the
// GPU sweep, whose fp32 margins split it finer, escalates them: without the "no zero" outcome they ran to
// h_min unresolved (a stacked benzene dimer).
//
// What the optional tests are worth in the GPU sweep: without the exact quadratic exclusion it evaluates 27%
// more cubes (the test inputs), without the Newton distance 0.7% more (a 72-atom system, infinitene in
// def2-SVP: 489k cubes, 2000 of them escalated to the CPU). Not made, as worth less than their code: exclusion
// along the gradient and the Hessian's eigenvectors (on that system 0.25% of the cubes and 72 escalations,
// for an eigendecomposition per cube) and Krawczyk on the cube itself before the 1.5x cube (52 escalations;
// near a soft CP it certifies cubes whose 1.5x cube it cannot).
//
// Contributions of AOs screened away from a cube are bounded, so screening does not break rigour: those
// of the shells between the cube's local radius and their far radius by their tails at the cube's
// distance, charged to the cube; all the others by one global term. The search domain is derived from
// the same tail bounds (rho <= rho_min outside).
//
// Separatrices (bond paths BCP -> 2 maxima, RCP attractor paths RCP -> CCP) are traced from the saddles
// along their unique eigen-directions with adaptive Dormand-Prince RK45; they become the graph edges
// (from = saddle, to = extremum), exactly the edges the voxel pipeline produces. They are a numerical
// integration, outside the certificate.
//
// Rigour holds up to floating-point rounding: there is no outward rounding here (the GPU sweep has
// rounding margins), and the enclosures carry far more slack than rounding error. mdlib builds with IEEE
// semantics and contracted multiply-adds (-ffp-contract=fast, not -ffast-math).
// Units: Bohr. Multithreaded over cubes (fixed interleaved chunks, results merged in cube order), so the
// output is bit-identical for any thread count. Atomic core zones (estimated at 20-25% during development;
// those notes are not in the tree) are not implemented.

#include <md_gto.h>
#include <md_gto_dmat.h>
#include <core/md_os.h>
#include <core/md_common.h>
#include <core/md_simd.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>

#define CPG_LMAX    MD_GTO_MAX_ANGULAR_MOMENTUM
#define CPG_NMI     35              // multi-indices of order 0..4
#define CPG_NV      20              // centre values: orders 0..3
#define CPG_NDV     20              // D-products: orders 0..3
#define CPG_MAXPRIM 64
#define CPG_SEP_EXTRA 2             // exact centre terms per 1D factor beyond each remainder's order (cpg_shell_rem)
#define CPG_SEP_A   (4 + CPG_SEP_EXTRA + 1)  // 1D derivative orders 0 .. 4 + CPG_SEP_EXTRA
#define CPG_CHUNK   32              // cubes per work chunk
#define CPG_RUNGS   21              // screening rungs: tail thresholds tau 10^(m/2), m = 0..20 (cpg_screen_rung)
#define CPG_SCREEN_TAIL 2.5e-4      // the local radius: the Hessian tail a region may carry, relative to rho_min (cpg_run_init)

typedef struct cpg_shell_t {
    double   A[3];
    double   radius;                // far screening radius: all derivatives (order <= 2) below tau beyond it
    double   radius_trace;          // the separatrices' points: the local radius (cpg_run_init)
    double   tw[3];                 // tail weights: beyond a radius where its AOs are below t, the shell adds at
                                    // most t tw[0] to rho, t tw[1] to grad, t tw[2] to the Hessian (cpg_run_init)
    uint32_t prim_offset;
    uint32_t num_prims;
    uint32_t ao_offset;
    int      l;
    int      ncart;
    int      cls;                   // radial class: the rung radii (ctx->rung_r2)
} cpg_shell_t;

typedef struct cpg_cp_t {
    double x[3];
    double rho;
    double ev[3];
    double evec[3][3];              // columns
    double h;                       // half-width of the owning cube
    int    type;
} cpg_cp_t;

typedef struct cpg_box_t {
    double c[3];
    double h;
} cpg_box_t;

typedef struct cpg_ctx_t {
    md_allocator_i* alloc;
    int nao;
    int nshell;
    cpg_shell_t* shell;
    double* alpha;
    double* coeff;
    int    (*ao_ijk)[3];
    double* ao_nrm;
    // D: the density's tiles (md_gto_dmat_t, symmetric), read through cpg_d. dmap: the entry of the tile pair
    // (min(I, J), max(I, J)) at [I dnt + J] for both orders, -1 where it is not kept (0 in D)
    const md_gto_dmat_t* dm;
    const uint32_t* tao;        // AO (the basis order) -> tiled AO
    int32_t* dmap;
    int      dnt;
    double tail_rho, tail_g, tail_H;    // every shell beyond its far radius, at once (the global tails)
    double tau;
    // Screening by region: a shell is local to a cube or batch within rung_loc's radius; between that and
    // its far radius it is left out and its tail charged to the region (cpg_screen_rung); beyond the far
    // radius it is in the global tails. rung_tau[m] = tau 10^(m/2); rung_r2[cls * CPG_RUNGS + m] the squared
    // radius beyond which a shell of class cls is below rung_tau[m] (descending in m; m = 0: the far radius).
    int     rung_loc;
    int     ncls;
    double  rung_tau[CPG_RUNGS];
    double* rung_r2;
    double eps;
    double kappa[CPG_LMAX + 1][CPG_SEP_A][CPG_LMAX + CPG_SEP_A];  // d^a [x^i E] = sum_m kappa[i][a][m] alpha^((m-i+a)/2) x^m E
    int    mi[CPG_NMI][3];
    int    mi_idx[5][5][5];
    int    m1[3], m2[3][3], m3[3][3][3], m4[3][3][3][3];
} cpg_ctx_t;

// Per-thread scratch; the context above is shared and read-only once set up.
#define CPG_DROWS 8     // rows of D gathered at once (cpg_point_r)

typedef struct cpg_scratch_t {
    int*    L;          // local AO list
    uint32_t* TL;       // its AOs' places in the tiles' order (ctx->tao)
    double* drow;       // [CPG_DROWS * N] rows of D over the local list, gathered from the tiles
    int*    shells;     // local shell list
    double* V;          // [n][CPG_NV]
    double* Dv;         // [n][CPG_NDV]
    double* E;          // per-AO remainder vectors [n][16]
    double* Q;          // |D| products [n][8]
    uint64_t trace_evals;   // separatrices: point evaluations of this worker, and their local AOs summed
    uint64_t trace_aos;
    uint64_t trace_block_aos;   // the AOs of the cached block per evaluation, summed (cpg_point_trace)
    // separatrices: the local AOs of a box around the path and their block of D, kept while the path stays
    // in the box (cpg_point_trace)
    double  tc_c[3];
    int     tc_n, tc_ns;
    bool    tc_valid;
    bool    tc_direct;  // this box goes through cpg_point (its block would be too large)
    int*    tc_L;       // [N]
    int*    tc_shells;  // [nshell]
    double* tc_B;       // [tc_n * tc_n] row-major: B[i n + j] = D[L[i]][L[j]]
    size_t  tc_cap;     // doubles allocated for tc_B
} cpg_scratch_t;

// D between the AOs at tiled places ti and tj (ctx->tao): 0 for a pair the tiles do not keep
static inline double cpg_d(const cpg_ctx_t* ctx, uint32_t ti, uint32_t tj) {
    const uint32_t I = ti >> 4, J = tj >> 4;
    const int32_t e = ctx->dmap[(size_t)I * ctx->dnt + J];
    if (e < 0) return 0.0;
    const double* t = ctx->dm->tiles + 256 * (size_t)e;
    return I <= J ? t[(ti & 15) * 16 + (tj & 15)] : t[(tj & 15) * 16 + (ti & 15)];
}

// The row of D of the AO at tiled place ti over n AOs at tiled places TL: out[j] = D(ti, TL[j]). A local list
// holds a shell's AOs one after the other, together in the tiles' order too: the tile is looked up as it changes.
static inline void cpg_drow(const cpg_ctx_t* ctx, uint32_t ti, const uint32_t* TL, int n, double* out) {
    const uint32_t I = ti >> 4, a = ti & 15;
    const int32_t* m = ctx->dmap + (size_t)I * ctx->dnt;
    const double* tiles = ctx->dm->tiles;
    uint32_t last = UINT32_MAX;
    const double* t = NULL;     // the tile's row a (I <= J), or its column a (I > J)
    uint32_t step = 0;
    for (int j = 0; j < n; ++j) {
        const uint32_t tj = TL[j], J = tj >> 4;
        if (J != last) {
            last = J;
            const int32_t e = m[J];
            t = e < 0 ? NULL : tiles + 256 * (size_t)e + (I <= J ? a * 16 : a);
            step = I <= J ? 1 : 16;
        }
        out[j] = t ? t[(tj & 15) * step] : 0.0;
    }
}

// A cube c +- h and its 1.5x cube c +- 1.5h, from one local AO list screened against the latter.
typedef struct cpg_eval_t {
    double rho, g[3], A[3][3], T[3][3][3];
    double r[3];        // remainder of grad beyond g + A d + 1/2 T[d,d] over the cube
    double quadT[3];    // bound of 1/2 T[d,d] over the cube
    double dH[3][3];    // Hessian enclosure half-width over the 1.5x cube
    double rho_up;      // upper bound of rho over the cube
    double tg;          // the screened shells' gradient tail (per component), over the 1.5x cube
} cpg_eval_t;

// ----------------------------------------------------------------------------------------------- small math

static inline double cpg_powi(double x, int n) {
    double r = 1.0;
    while (n > 0) { if (n & 1) r *= x; x *= x; n >>= 1; }
    return r;
}

static inline double cpg_nrm(int i, int j, int k) {
    double d = 1.0;
    for (int n = 2 * i - 1; n > 1; n -= 2) d *= n;
    for (int n = 2 * j - 1; n > 1; n -= 2) d *= n;
    for (int n = 2 * k - 1; n > 1; n -= 2) d *= n;
    return 1.0 / sqrt(d);
}

static inline double cpg_mono_max(int a, int b, int c) {
    const int L = a + b + c;
    if (L == 0) return 1.0;
    double num = 1.0;
    if (a) num *= pow((double)a, a);
    if (b) num *= pow((double)b, b);
    if (c) num *= pow((double)c, c);
    return sqrt(num / pow((double)L, L));
}

// Jacobi eigen decomposition of a symmetric 3x3 matrix; eigenvalues ascending, eigenvectors in columns.
static void cpg_eigen_sym3(double out_val[3], double out_vec[3][3], double M[3][3]) {
    double a[3][3], v[3][3] = {{1,0,0},{0,1,0},{0,0,1}};
    memcpy(a, M, sizeof(a));
    for (int sweep = 0; sweep < 50; ++sweep) {
        double off = fabs(a[0][1]) + fabs(a[0][2]) + fabs(a[1][2]);
        double scale = fabs(a[0][0]) + fabs(a[1][1]) + fabs(a[2][2]);
        if (off <= 1e-300 || off <= 1e-17 * scale) break;
        for (int p = 0; p < 2; ++p) {
            for (int q = p + 1; q < 3; ++q) {
                if (a[p][q] == 0.0) continue;
                double theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                double t = (theta >= 0 ? 1.0 : -1.0) / (fabs(theta) + sqrt(theta * theta + 1.0));
                double c = 1.0 / sqrt(t * t + 1.0), s = t * c;
                for (int k = 0; k < 3; ++k) {
                    double akp = a[k][p], akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for (int k = 0; k < 3; ++k) {
                    double apk = a[p][k], aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for (int k = 0; k < 3; ++k) {
                    double vkp = v[k][p], vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    int idx[3] = {0, 1, 2};
    for (int i = 0; i < 2; ++i) for (int j = i + 1; j < 3; ++j) if (a[idx[j]][idx[j]] < a[idx[i]][idx[i]]) { int t = idx[i]; idx[i] = idx[j]; idx[j] = t; }
    for (int i = 0; i < 3; ++i) {
        out_val[i] = a[idx[i]][idx[i]];
        for (int k = 0; k < 3; ++k) out_vec[k][i] = v[k][idx[i]];
    }
}

// A^-1 via the eigen decomposition. Returns false if A is (numerically) singular.
static bool cpg_inverse_sym3(double out[3][3], const double val[3], double vec[3][3]) {
    const double amax = fmax(fabs(val[0]), fabs(val[2]));
    for (int i = 0; i < 3; ++i) if (!(fabs(val[i]) > 1e-14 * amax) || amax == 0.0) return false;
    for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) {
        double s = 0.0;
        for (int k = 0; k < 3; ++k) s += vec[r][k] * vec[c][k] / val[k];
        out[r][c] = s;
    }
    return true;
}

// A^-1 by cofactors. Returns false if A is singular (or not finite). Krawczyk forms I - Y A from the Y
// returned, so it need not be the exact inverse.
static bool cpg_inverse3(double Y[3][3], const double A[3][3]) {
    const double c00 = A[1][1] * A[2][2] - A[1][2] * A[2][1];
    const double c01 = A[1][2] * A[2][0] - A[1][0] * A[2][2];
    const double c02 = A[1][0] * A[2][1] - A[1][1] * A[2][0];
    const double det = A[0][0] * c00 + A[0][1] * c01 + A[0][2] * c02;
    if (!(fabs(det) > 0.0) || !isfinite(det)) return false;
    const double s = 1.0 / det;
    Y[0][0] = c00 * s; Y[0][1] = (A[0][2] * A[2][1] - A[0][1] * A[2][2]) * s; Y[0][2] = (A[0][1] * A[1][2] - A[0][2] * A[1][1]) * s;
    Y[1][0] = c01 * s; Y[1][1] = (A[0][0] * A[2][2] - A[0][2] * A[2][0]) * s; Y[1][2] = (A[0][2] * A[1][0] - A[0][0] * A[1][2]) * s;
    Y[2][0] = c02 * s; Y[2][1] = (A[0][1] * A[2][0] - A[0][0] * A[2][1]) * s; Y[2][2] = (A[0][0] * A[1][1] - A[0][1] * A[1][0]) * s;
    return isfinite(s);
}

// ----------------------------------------------------------------------------------------------- setup

static void cpg_init_tables(cpg_ctx_t* ctx) {
    // kappa: d^a/dx^a [x^i E] = sum_m kappa[i][a][m] alpha^((m - i + a) / 2) x^m E, E = exp(-alpha x^2), from
    // d/dx [x^m E] = m x^(m-1) E - 2 alpha x^(m+1) E. The tail bounds use orders a <= 2, the separable
    // remainders a < CPG_SEP_A.
    memset(ctx->kappa, 0, sizeof(ctx->kappa));
    for (int i = 0; i <= CPG_LMAX; ++i) {
        ctx->kappa[i][0][i] = 1.0;
        for (int a = 0; a + 1 < CPG_SEP_A; ++a) {
            for (int m = 0; m <= i + a + 1; ++m) {
                double v = m + 1 <= i + a ? (m + 1) * ctx->kappa[i][a][m + 1] : 0.0;
                if (m >= 1) v -= 2.0 * ctx->kappa[i][a][m - 1];
                ctx->kappa[i][a + 1][m] = v;
            }
        }
    }
    int n = 0;
    for (int o = 0; o <= 4; ++o) {
        for (int i = o; i >= 0; --i) {
            for (int j = o - i; j >= 0; --j) {
                const int k = o - i - j;
                ctx->mi[n][0] = i; ctx->mi[n][1] = j; ctx->mi[n][2] = k;
                ctx->mi_idx[i][j][k] = n++;
            }
        }
    }
    for (int a = 0; a < 3; ++a) {
        int e[3] = {0, 0, 0}; e[a]++;
        ctx->m1[a] = ctx->mi_idx[e[0]][e[1]][e[2]];
        for (int b = 0; b < 3; ++b) {
            int f[3] = {e[0], e[1], e[2]}; f[b]++;
            ctx->m2[a][b] = ctx->mi_idx[f[0]][f[1]][f[2]];
            for (int c = 0; c < 3; ++c) {
                int g[3] = {f[0], f[1], f[2]}; g[c]++;
                ctx->m3[a][b][c] = ctx->mi_idx[g[0]][g[1]][g[2]];
                for (int d = 0; d < 3; ++d) {
                    int q[3] = {g[0], g[1], g[2]}; q[d]++;
                    ctx->m4[a][b][c][d] = ctx->mi_idx[q[0]][q[1]][q[2]];
                }
            }
        }
    }
}

#define M1(a)       (ctx->m1[a])
#define M2(a,b)     (ctx->m2[a][b])
#define M3(a,b,c)   (ctx->m3[a][b][c])
#define M4(a,b,c,d) (ctx->m4[a][b][c][d])

// sup over |x - centre| >= d of |d^(p,q,w) [x^i y^j z^k exp(-alpha r^2)]|, by monomial terms (p, q, w <= 2).
static double cpg_tail_prim(const cpg_ctx_t* ctx, int i, int j, int k, int p, int q, int w, double alpha, double d) {
    double acc = 0.0;
    for (int m1 = 0; m1 <= i + p; ++m1) {
        const double k1 = ctx->kappa[i][p][m1];
        if (k1 == 0.0) continue;
        for (int m2 = 0; m2 <= j + q; ++m2) {
            const double k2 = ctx->kappa[j][q][m2];
            if (k2 == 0.0) continue;
            for (int m3 = 0; m3 <= k + w; ++m3) {
                const double k3 = ctx->kappa[k][w][m3];
                if (k3 == 0.0) continue;
                const int M = m1 + m2 + m3;
                const int apow = ((m1 - i + p) + (m2 - j + q) + (m3 - k + w)) / 2;
                const double ts = fmax(d, sqrt(M / (2.0 * alpha)));
                acc += fabs(k1 * k2 * k3) * cpg_powi(alpha, apow) * cpg_mono_max(m1, m2, m3) * cpg_powi(ts, M) * exp(-alpha * ts * ts);
            }
        }
    }
    return acc;
}

// Max over the shell's AOs and all multi-indices of order <= max_order of the tail bound at distance d.
static double cpg_tail_shell(const cpg_ctx_t* ctx, const cpg_shell_t* s, int max_order, double d) {
    double best = 0.0;
    for (int ci = 0; ci < s->ncart; ++ci) {
        const int* ijk = ctx->ao_ijk[s->ao_offset + ci];
        const double nrm = ctx->ao_nrm[s->ao_offset + ci];
        for (int o = 0; o <= max_order; ++o) {
            for (int p = o; p >= 0; --p) for (int q = o - p; q >= 0; --q) {
                const int w = o - p - q;
                double v = 0.0;
                for (uint32_t ip = 0; ip < s->num_prims; ++ip) {
                    v += fabs(ctx->coeff[s->prim_offset + ip]) * cpg_tail_prim(ctx, ijk[0], ijk[1], ijk[2], p, q, w, ctx->alpha[s->prim_offset + ip], d);
                }
                best = fmax(best, nrm * v);
            }
        }
    }
    return best;
}

// Same, but per AO and for exactly order o (max over multi-indices of that order).
static double cpg_tail_ao(const cpg_ctx_t* ctx, const cpg_shell_t* s, int ci, int o, double d) {
    const int* ijk = ctx->ao_ijk[s->ao_offset + ci];
    double best = 0.0;
    for (int p = o; p >= 0; --p) for (int q = o - p; q >= 0; --q) {
        const int w = o - p - q;
        double v = 0.0;
        for (uint32_t ip = 0; ip < s->num_prims; ++ip) {
            v += fabs(ctx->coeff[s->prim_offset + ip]) * cpg_tail_prim(ctx, ijk[0], ijk[1], ijk[2], p, q, w, ctx->alpha[s->prim_offset + ip], d);
        }
        best = fmax(best, v);
    }
    return best * ctx->ao_nrm[s->ao_offset + ci];
}

// ----------------------------------------------------------------------------------------------- AO evaluation

// 1D tables g[i][a] = d^a/dx^a [x^i exp(-alpha x^2)] for a <= amax, i <= imax - a, by the recurrence
// g[i][a+1] = i g[i-1][a] - 2 alpha g[i+1][a] (imax < CPG_LMAX + CPG_SEP_A, amax < CPG_SEP_A - 1).
static void cpg_tables_1d(double g[CPG_LMAX + CPG_SEP_A][CPG_SEP_A - 1], double x, double alpha, int imax, int amax) {
    const double E = exp(-alpha * x * x);
    double xp = 1.0;
    for (int i = 0; i <= imax; ++i) { g[i][0] = xp * E; xp *= x; }
    for (int a = 0; a < amax; ++a) {
        for (int i = 0; i < imax - a; ++i) {
            double v = -2.0 * alpha * g[i + 1][a];
            if (i >= 1) v += i * g[i - 1][a];
            g[i][a + 1] = v;
        }
    }
}

// Values of all multi-index derivatives up to 'deriv' (<= 3) of the shell's AOs at x. out[ci * stride + mi].
static void cpg_shell_eval(const cpg_ctx_t* ctx, const cpg_shell_t* s, const double x[3], int deriv, double* out, int stride) {
    const int nmi = deriv == 0 ? 1 : deriv == 1 ? 4 : deriv == 2 ? 10 : 20;
    const double dx = x[0] - s->A[0], dy = x[1] - s->A[1], dz = x[2] - s->A[2];
    for (int ci = 0; ci < s->ncart; ++ci) for (int m = 0; m < nmi; ++m) out[ci * stride + m] = 0.0;
    double gx[CPG_LMAX + CPG_SEP_A][CPG_SEP_A - 1], gy[CPG_LMAX + CPG_SEP_A][CPG_SEP_A - 1], gz[CPG_LMAX + CPG_SEP_A][CPG_SEP_A - 1];
    for (uint32_t ip = 0; ip < s->num_prims; ++ip) {
        const double al = ctx->alpha[s->prim_offset + ip];
        const double cf = ctx->coeff[s->prim_offset + ip];
        const int imax = s->l + deriv;
        cpg_tables_1d(gx, dx, al, imax, deriv);
        cpg_tables_1d(gy, dy, al, imax, deriv);
        cpg_tables_1d(gz, dz, al, imax, deriv);
        for (int ci = 0; ci < s->ncart; ++ci) {
            const int* ijk = ctx->ao_ijk[s->ao_offset + ci];
            const double c = cf * ctx->ao_nrm[s->ao_offset + ci];
            double* o = out + ci * stride;
            for (int m = 0; m < nmi; ++m) {
                const int* e = ctx->mi[m];
                o[m] += c * gx[ijk[0]][e[0]] * gy[ijk[1]][e[1]] * gz[ijk[2]][e[2]];
            }
        }
    }
}

// 1D factor of a primitive, X_{i,a}(x) = d^a/dx^a [x^i exp(-alpha x^2)], i <= l, on [xc - h, xc + h]:
// centre values for a <= CPG_SEP_A - 2 (if val is not NULL) and interval sups for 3 <= a <= CPG_SEP_A - 1
// (the orders the remainders below use). A sup adds up the monomial terms of the expansion, each at its
// own maximum on the interval: sup |t|^m exp(-alpha t^2) sits at t = sqrt(m / 2 alpha), where it is
// (m / 2 alpha)^(m/2) exp(-m/2), or at the nearer end of the interval.
static void cpg_sep_1d(const cpg_ctx_t* ctx, int l, double alpha, double xc, double h,
                       double val[CPG_LMAX + 1][CPG_SEP_A], double sup[CPG_LMAX + 1][CPG_SEP_A]) {
    static const double exp_neg_half[CPG_LMAX + CPG_SEP_A] = {
        1.0, 0.60653065971263342, 0.36787944117144233, 0.22313016014842982, 0.13533528323661270,
        0.08208499862389880, 0.04978706836786394, 0.03019738342231850, 0.01831563888873418,
        0.01110899653824231, 0.00673794699908547,
    };
    MD_STATIC_ASSERT(CPG_LMAX + CPG_SEP_A <= 11, "exp(-m/2) table");
    if (val) {
        double g[CPG_LMAX + CPG_SEP_A][CPG_SEP_A - 1];
        cpg_tables_1d(g, xc, alpha, l + CPG_SEP_A - 2, CPG_SEP_A - 2);
        for (int i = 0; i <= l; ++i) for (int a = 0; a < CPG_SEP_A - 1; ++a) val[i][a] = g[i][a];
    }
    // monomial sups Sm[m] = sup over the interval of |t|^m exp(-alpha t^2)
    const double x0 = xc - h, x1 = xc + h, ax0 = fabs(x0), ax1 = fabs(x1);
    const double tlo = (x0 <= 0.0 && x1 >= 0.0) ? 0.0 : fmin(ax0, ax1);
    const double thi = fmax(ax0, ax1);
    const double elo = exp(-alpha * tlo * tlo), ehi = exp(-alpha * thi * thi);
    const int mmax = l + CPG_SEP_A - 1;
    double Sm[CPG_LMAX + CPG_SEP_A], plo = 1.0, phi = 1.0;
    for (int m = 0; m <= mmax; ++m) {
        const double t2 = m / (2.0 * alpha);
        if (t2 <= tlo * tlo)      Sm[m] = plo * elo;
        else if (t2 >= thi * thi) Sm[m] = phi * ehi;
        else                      Sm[m] = pow(t2, 0.5 * m) * exp_neg_half[m];
        plo *= tlo;
        phi *= thi;
    }
    double ap[CPG_LMAX + CPG_SEP_A];       // alpha^n
    ap[0] = 1.0;
    for (int n = 1; n < CPG_LMAX + CPG_SEP_A; ++n) ap[n] = ap[n - 1] * alpha;
    for (int i = 0; i <= l; ++i) {
        for (int a = 3; a < CPG_SEP_A; ++a) {
            double acc = 0.0;
            for (int m = (i + a) & 1; m <= i + a; m += 2) {      // only the parity of i + a occurs
                const double k = ctx->kappa[i][a][m];
                if (k != 0.0) acc += fabs(k) * ap[(m - i + a) / 2] * Sm[m];
            }
            sup[i][a] = acc;
        }
    }
}

// Per-AO remainder bounds, in the layout cpg_box_eval uses: E[0] E1, 1 E2, 2 E3, 3..5 Ea2, 6..8 Ea3,
// 9..14 Eab2 (a <= b). E_K of f = d^beta phi bounds |f(c + d) - T_{K-1} f (d)|, T_{K-1} the Taylor
// polynomial of degree K - 1 at the centre: over the cube c +- h for the slots of rho and grad rho (K = 1, 3),
// over the 1.5x cube c +- hi for those of the Hessian (K = 2).
//
// Each primitive is a product of 1D factors X_k = d^beta_k/dx^beta_k [x^i exp(-alpha x^2)]. Each factor
// is written as its Taylor polynomial at the centre of degree P = K - 1 + CPG_SEP_EXTRA (exact
// coefficients) plus a 1D Lagrange remainder (sup on the interval of the next derivative). Multiplied
// out, the terms of total degree < K are exactly T_{K-1} f, so |f - T_{K-1} f| is at most the sum of
// the absolute values of all the other terms (a remainder counts with degree P + 1). Only the 1D
// remainders use sups; the exact low-order cross terms carry the variation over the cube.
//
// Against a multivariate Lagrange bound (sups of every order-K multi-index derivative over the cube,
// each at its own worst point) this is 3-4x tighter per AO (geometric mean bound / sampled remainder
// 1.6-2.3 instead of 5-8), and a sweep needs 50-60% fewer cubes. Checked against the remainder
// sampled on a 5^3 lattice per cube for 68M (AO, cube, slot) triples (water/cc-pVDZ, acro-xps):
// never below it beyond the sampling's own rounding.
//
// The sum over degrees >= K is formed from suffix sums, without subtracting anything (so it also
// carries over to float with a plain relative error bound): with u_k[m] the absolute degree-m term of
// axis k and S_k[r] = sum over m >= r of u_k[m],
//   sum over m0 + m1 + m2 >= K = sum over m0 of u_0[m0] T12[K - m0],  T12[j] = sum over m1 + m2 >= j,
//   T12[j] = S_1[j] S_2[0] + sum over m1 < j of u_1[m1] S_2[j - m1]   (T12[j <= 0] = S_1[0] S_2[0]).
static void cpg_shell_rem(const cpg_ctx_t* ctx, const cpg_shell_t* s, const double c[3], double h, double hi, double* E, int stride) {
    enum { NBP = 6 };   // (beta, P) per axis: (0,2) (0,3) (1,3) (2,3) (0,4) (1,4)
    static const int bp_beta[NBP] = { 0, 0, 1, 2, 0, 1 }, bp_P[NBP] = { 2, 3, 3, 3, 4, 4 };
    static const int bp_wide[NBP] = { 0, 1, 1, 1, 0, 0 };   // the factors of the K = 2 slots: over c +- hi
    // per slot: K and the (beta, P) index per axis
    static const int slot_K[15] = { 1, 2, 3, 2, 2, 2, 3, 3, 3, 2, 2, 2, 2, 2, 2 };
    static const int slot_bp[15][3] = {
        {0,0,0}, {1,1,1}, {4,4,4},          // E1 E2 E3
        {2,1,1}, {1,2,1}, {1,1,2},          // Ea2
        {5,4,4}, {4,5,4}, {4,4,5},          // Ea3
        {3,1,1}, {2,2,1}, {2,1,2}, {1,3,1}, {1,2,2}, {1,1,3},   // Eab2: xx xy xz yy yz zz
    };
    static const double inv_fact[CPG_SEP_A] = { 1.0, 1.0, 1.0 / 2, 1.0 / 6, 1.0 / 24, 1.0 / 120, 1.0 / 720 };
    MD_STATIC_ASSERT(CPG_SEP_EXTRA == 2 && CPG_SEP_A == 7, "the (beta, P) table assumes two extra terms");
    for (int ci = 0; ci < s->ncart; ++ci) for (int t = 0; t < 15; ++t) E[ci * stride + t] = 0.0;
    double val[CPG_LMAX + 1][CPG_SEP_A], sup[2][CPG_LMAX + 1][CPG_SEP_A], hp[2][CPG_SEP_A];
    double u[3][CPG_LMAX + 1][NBP][CPG_SEP_A], S[3][CPG_LMAX + 1][NBP][CPG_SEP_A + 1];
    hp[0][0] = hp[1][0] = 1.0;
    for (int m = 1; m < CPG_SEP_A; ++m) { hp[0][m] = hp[0][m - 1] * h; hp[1][m] = hp[1][m - 1] * hi; }
    for (uint32_t ip = 0; ip < s->num_prims; ++ip) {
        const double al = ctx->alpha[s->prim_offset + ip];
        const double cf = fabs(ctx->coeff[s->prim_offset + ip]);
        for (int k = 0; k < 3; ++k) {
            cpg_sep_1d(ctx, s->l, al, c[k] - s->A[k], h, val, sup[0]);
            cpg_sep_1d(ctx, s->l, al, c[k] - s->A[k], hi, NULL, sup[1]);
            for (int i = 0; i <= s->l; ++i) {
                for (int b = 0; b < NBP; ++b) {
                    const int be = bp_beta[b], P = bp_P[b], wd = bp_wide[b];
                    double* uu = u[k][i][b];
                    double* SS = S[k][i][b];
                    for (int m = 0; m <= P; ++m) uu[m] = fabs(val[i][be + m]) * hp[wd][m] * inv_fact[m];
                    uu[P + 1] = sup[wd][i][be + P + 1] * hp[wd][P + 1] * inv_fact[P + 1];
                    SS[P + 2] = 0.0;
                    for (int m = P + 1; m >= 0; --m) SS[m] = SS[m + 1] + uu[m];
                }
            }
        }
        for (int ci = 0; ci < s->ncart; ++ci) {
            const int* ijk = ctx->ao_ijk[s->ao_offset + ci];
            const double w = cf * ctx->ao_nrm[s->ao_offset + ci];
            for (int t = 0; t < 15; ++t) {
                const int K = slot_K[t];
                const double* u0 = u[0][ijk[0]][slot_bp[t][0]];
                const double* u1 = u[1][ijk[1]][slot_bp[t][1]];
                const double* S0 = S[0][ijk[0]][slot_bp[t][0]];
                const double* S1 = S[1][ijk[1]][slot_bp[t][1]];
                const double* S2 = S[2][ijk[2]][slot_bp[t][2]];
                double T12[4];
                T12[0] = S1[0] * S2[0];
                for (int j = 1; j <= K; ++j) {
                    double v = S1[j] * S2[0];
                    for (int m1 = 0; m1 < j; ++m1) v += u1[m1] * S2[j - m1];
                    T12[j] = v;
                }
                double bound = S0[K] * T12[0];
                for (int m0 = 0; m0 < K; ++m0) bound += u0[m0] * T12[K - m0];
                E[ci * stride + t] += w * bound;
            }
        }
    }
}

static inline double cpg_box_dist2(const double A[3], const double c[3], double h) {
    double d2 = 0.0;
    for (int k = 0; k < 3; ++k) {
        const double t = fabs(A[k] - c[k]) - h;
        if (t > 0.0) d2 += t * t;
    }
    return d2;
}

// A shell at squared distance d2 from a region: -1 local (within the local radius), 0 far (beyond the far
// radius: in the global tails), m >= 1: left out, its AOs and their derivatives (order <= 2) below
// rung_tau[m] over the region. Conservative: a shell is called near or far only if it surely is.
static inline int cpg_screen_rung(const cpg_ctx_t* ctx, const cpg_shell_t* s, double d2) {
    const double* r2 = ctx->rung_r2 + (size_t)s->cls * CPG_RUNGS;
    const double dl = d2 * (1.0 - 1e-12);
    const int loc = ctx->rung_loc;
    if (dl < r2[loc] * (1.0 + 1e-6)) return -1;                     // most shells of a list: one test
    for (int m = 0; m < loc; ++m) if (dl >= r2[m] * (1.0 + 1e-6)) return m;   // the smallest m with r_m <= d
    return loc;
}

// The cube's local AOs (shells within the local radius) and its tails: the global ones plus those of the
// shells between the local and the far radius. Returns the AO count.
static int cpg_local_aos_region(const cpg_ctx_t* ctx, cpg_scratch_t* sc, const double c[3], double h, int* out_num_shells, double tail[3]) {
    int n = 0, ns = 0;
    double t[3] = { 0.0, 0.0, 0.0 };
    for (int si = 0; si < ctx->nshell; ++si) {
        const cpg_shell_t* s = &ctx->shell[si];
        const int m = cpg_screen_rung(ctx, s, cpg_box_dist2(s->A, c, h));
        if (m < 0) {
            sc->shells[ns++] = si;
            for (int ci = 0; ci < s->ncart; ++ci) { sc->TL[n] = ctx->tao[s->ao_offset + ci]; sc->L[n++] = (int)s->ao_offset + ci; }
        } else if (m > 0) {
            for (int k = 0; k < 3; ++k) t[k] += ctx->rung_tau[m] * s->tw[k];
        }
    }
    tail[0] = ctx->tail_rho + t[0];
    tail[1] = ctx->tail_g + t[1];
    tail[2] = ctx->tail_H + t[2];
    *out_num_shells = ns;
    return n;
}

// Local AO list of a point or a box around a path: the shells whose far screening radius reaches it (the
// polish: CP positions as if nothing were left out), or for the separatrices their local radius (a path's
// direction needs no more than a cube's tests do). Returns count.
static int cpg_local_aos(const cpg_ctx_t* ctx, cpg_scratch_t* sc, const double c[3], double h, int* out_num_shells, bool trace) {
    int n = 0, ns = 0;
    for (int si = 0; si < ctx->nshell; ++si) {
        const cpg_shell_t* s = &ctx->shell[si];
        const double r = trace ? s->radius_trace : s->radius;
        if (cpg_box_dist2(s->A, c, h) < r * r) {
            sc->shells[ns++] = si;
            for (int ci = 0; ci < s->ncart; ++ci) { sc->TL[n] = ctx->tao[s->ao_offset + ci]; sc->L[n++] = (int)s->ao_offset + ci; }
        }
    }
    *out_num_shells = ns;
    return n;
}

// ----------------------------------------------------------------------------------------------- point field

// rho, grad, Hessian at x (deriv 0..2) over all shells within their screening radius (far, or for the
// separatrices local: cpg_local_aos).
static void cpg_point_r(const cpg_ctx_t* ctx, cpg_scratch_t* sc, const double x[3], int deriv, double* rho, double g[3], double H[3][3], bool trace) {
    int ns = 0;
    const int n = cpg_local_aos(ctx, sc, x, 0.0, &ns, trace);
    sc->trace_aos += (uint64_t)n;   // separatrix statistics (read as differences around each path)
    int k = 0;
    for (int t = 0; t < ns; ++t) {
        const cpg_shell_t* s = &ctx->shell[sc->shells[t]];
        cpg_shell_eval(ctx, s, x, deriv, sc->V + (size_t)k * CPG_NV, CPG_NV);
        k += s->ncart;
    }
    // D V for the channels needed (1 for the gradient, 4 for the Hessian). With one channel a row's sum
    // is a single chain of dependent adds; CPG_DROWS rows at a time keep that many chains in flight
    // (separatrices: ~5x in the matrix form). Each row still sums over j in order: the same result. The rows
    // are gathered from the tiles over the local list first.
    const int ndv = deriv >= 2 ? 4 : 1;
    for (int i0 = 0; i0 < n; i0 += CPG_DROWS) {
        const int nr = MD_MIN(CPG_DROWS, n - i0);
        double acc[CPG_DROWS][4] = {{0}};
        const double* row[CPG_DROWS];
        for (int t = 0; t < nr; ++t) cpg_drow(ctx, sc->TL[i0 + t], sc->TL, n, sc->drow + (size_t)t * n);
        for (int t = 0; t < CPG_DROWS; ++t) row[t] = sc->drow + (size_t)MD_MIN(t, nr - 1) * n;
        if (ndv == 1) {
            for (int j = 0; j < n; ++j) {
                const double v0 = sc->V[(size_t)j * CPG_NV];
                for (int t = 0; t < CPG_DROWS; ++t) acc[t][0] += row[t][j] * v0;
            }
        } else {
            for (int j = 0; j < n; ++j) {
                const double* v = sc->V + (size_t)j * CPG_NV;
                for (int t = 0; t < CPG_DROWS; ++t) {
                    const double d = row[t][j];
                    for (int m = 0; m < 4; ++m) acc[t][m] += d * v[m];
                }
            }
        }
        for (int t = 0; t < nr; ++t) for (int m = 0; m < ndv; ++m) sc->Dv[(size_t)(i0 + t) * CPG_NDV + m] = acc[t][m];
    }
    double r = 0.0, gg[3] = {0, 0, 0}, HH[3][3] = {{0}};
    for (int i = 0; i < n; ++i) {
        const double* v = sc->V + (size_t)i * CPG_NV;
        const double* dv = sc->Dv + (size_t)i * CPG_NDV;
        r += v[0] * dv[0];
        if (deriv >= 1) for (int a = 0; a < 3; ++a) gg[a] += 2.0 * v[1 + a] * dv[0];
        if (deriv >= 2) {
            for (int a = 0; a < 3; ++a) for (int b = a; b < 3; ++b) {
                HH[a][b] += 2.0 * (v[M2(a, b)] * dv[0] + v[1 + a] * dv[1 + b]);
            }
        }
    }
    if (rho) *rho = r;
    if (g) for (int a = 0; a < 3; ++a) g[a] = gg[a];
    if (H) for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) H[a][b] = a <= b ? HH[a][b] : HH[b][a];
}

static void cpg_point(const cpg_ctx_t* ctx, cpg_scratch_t* sc, const double x[3], int deriv, double* rho, double g[3], double H[3][3]) {
    cpg_point_r(ctx, sc, x, deriv, rho, g, H, false);
}

// ----------------------------------------------------------------------------------------------- cube enclosures

// The cube c +- h and its 1.5x cube (Krawczyk's) from one local AO list, screened against the 1.5x cube (the
// tails then hold over both): the enclosures of rho and grad rho over the cube, that of the Hessian over the
// 1.5x cube. The GPU sweep's batches are screened the same way, against the union of their children's 1.5x cubes.
static void cpg_box_eval(const cpg_ctx_t* ctx, cpg_scratch_t* sc, const double c[3], double h, cpg_eval_t* ev) {
    const double hi = 1.5 * h;
    int ns = 0;
    double tail[3];
    const int n = cpg_local_aos_region(ctx, sc, c, hi, &ns, tail);
    memset(ev, 0, sizeof(*ev));
    // centre values (orders 0..3) and per-AO remainder bounds
    int k = 0;
    for (int t = 0; t < ns; ++t) {
        const cpg_shell_t* s = &ctx->shell[sc->shells[t]];
        cpg_shell_eval(ctx, s, c, 3, sc->V + (size_t)k * CPG_NV, CPG_NV);
        cpg_shell_rem(ctx, s, c, h, hi, sc->E + (size_t)k * 16, 16);
        k += s->ncart;
    }
    // The rows of rho = sum_ij D_ij phi_i phi_j, per local AO: V (Vr), the remainder vector (Er), Dv = D V
    // and Q = |D| E[0..5].
    const int nr = n;
    const double* Vr = sc->V;
    const double* Er = sc->E;
    {
        // D-products Dv = D V (all 20 channels) and the |D| products Q[i*8 + .]: 0 |D|E1, 1 |D|E2,
        // 2 |D|E3, 3..5 |D|Ea2, in one pass over the local rows of D (each gathered from the tiles over the
        // local list: no n x n copy, which was the per-thread scratch's N^2 for a large basis)
        for (int i = 0; i < n; ++i) {
            double* row = sc->drow;
            cpg_drow(ctx, sc->TL[i], sc->TL, n, row);
            double acc[CPG_NDV] = {0};
            double q[6] = {0};
            for (int j = 0; j < n; ++j) {
                const double d = row[j];
                const double* v = sc->V + (size_t)j * CPG_NV;
                for (int m = 0; m < CPG_NDV; ++m) acc[m] += d * v[m];
                const double ad = fabs(d);
                const double* e = sc->E + (size_t)j * 16;
                q[0] += ad * e[0]; q[1] += ad * e[1]; q[2] += ad * e[2];
                q[3] += ad * e[3]; q[4] += ad * e[4]; q[5] += ad * e[5];
            }
            memcpy(sc->Dv + (size_t)i * CPG_NDV, acc, sizeof(acc));
            memcpy(sc->Q + (size_t)i * 8, q, sizeof(q));
        }
    }
    // DOT[a][b] = V_a . X V_b for a < 20, b < 10
    double DOT[CPG_NV][10];
    memset(DOT, 0, sizeof(DOT));
    for (int i = 0; i < nr; ++i) {
        const double* v = Vr + (size_t)i * CPG_NV;
        const double* dv = sc->Dv + (size_t)i * CPG_NDV;
        for (int a = 0; a < CPG_NV; ++a) {
            const double va = v[a];
            for (int b = 0; b < 10; ++b) DOT[a][b] += va * dv[b];
        }
    }
    ev->rho = DOT[0][0];
    for (int a = 0; a < 3; ++a) ev->g[a] = 2.0 * DOT[M1(a)][0];
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) ev->A[a][b] = 2.0 * (DOT[M2(a, b)][0] + DOT[M1(a)][M1(b)]);
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) for (int cc = 0; cc < 3; ++cc) {
        ev->T[a][b][cc] = 2.0 * (DOT[M3(a, b, cc)][0] + DOT[M2(a, b)][M1(cc)] + DOT[M2(a, cc)][M1(b)] + DOT[M2(b, cc)][M1(a)]);
    }
    // per-AO remainder vectors (cpg_shell_rem above). E[i*16 + .]: 0 E1, 1 E2, 2 E3, 3..5 Ea2, 6..8 Ea3, 9..14 Eab2 (a<=b);
    // E2, Ea2, Eab2 (and so Q[1], Q[3..5]) over the 1.5x cube
    const double h2 = h * h, h3 = h2 * h;
    int ab_idx[3][3];
    { int t = 0; for (int a = 0; a < 3; ++a) for (int b = a; b < 3; ++b) { ab_idx[a][b] = ab_idx[b][a] = t++; } }
    // row sums of the remainder terms
    double rho_lin = 0, rho_quad = 0;
    double err_g[3] = {0}, err_H[6] = {0};
    for (int i = 0; i < nr; ++i) {
        const double* dv = sc->Dv + (size_t)i * CPG_NDV;
        const double* e = Er + (size_t)i * 16;
        const double* q = sc->Q + (size_t)i * 8;
        double ad[CPG_NDV];
        for (int m = 0; m < CPG_NDV; ++m) ad[m] = fabs(dv[m]);
        double sum1 = 0, sum2 = 0;
        for (int p = 0; p < 3; ++p) { sum1 += ad[M1(p)]; for (int r = 0; r < 3; ++r) sum2 += ad[M2(p, r)]; }
        const double W  = ad[0] + h * sum1 + 0.5 * h2 * sum2;
        const double W1 = ad[0] + hi * sum1;
        double Wa[3], W1a[3], W1ab[6];
        for (int a = 0; a < 3; ++a) {
            double s1 = 0, s2 = 0;
            for (int p = 0; p < 3; ++p) { s1 += ad[M2(a, p)]; for (int r = 0; r < 3; ++r) s2 += ad[M3(a, p, r)]; }
            Wa[a]  = ad[M1(a)] + h * s1 + 0.5 * h2 * s2;
            W1a[a] = ad[M1(a)] + hi * s1;
        }
        for (int a = 0; a < 3; ++a) for (int b = a; b < 3; ++b) {
            double s1 = 0;
            for (int p = 0; p < 3; ++p) s1 += ad[M3(a, b, p)];
            W1ab[ab_idx[a][b]] = ad[M2(a, b)] + hi * s1;
        }
        rho_lin  += ad[0] * e[0];
        rho_quad += e[0] * q[0];
        for (int a = 0; a < 3; ++a) err_g[a] += e[6 + a] * W + e[2] * Wa[a] + e[6 + a] * q[2];
        for (int a = 0; a < 3; ++a) for (int b = a; b < 3; ++b) {
            const int t = ab_idx[a][b];
            err_H[t] += e[9 + t] * W1 + W1ab[t] * e[1] + e[9 + t] * q[1] + e[3 + a] * W1a[b] + W1a[a] * e[3 + b] + e[3 + a] * q[3 + b];
        }
    }
    // polynomial terms with exact coefficients
    for (int a = 0; a < 3; ++a) {
        double deg3 = 0, deg4 = 0, quadT = 0;
        for (int p = 0; p < 3; ++p) for (int q = 0; q < 3; ++q) {
            quadT += fabs(ev->T[a][p][q]);
            for (int r = 0; r < 3; ++r) {
                deg3 += fabs(DOT[M3(a, p, q)][M1(r)] + DOT[M2(a, p)][M2(q, r)]);
                for (int s = 0; s < 3; ++s) deg4 += fabs(DOT[M3(a, p, q)][M2(r, s)]);
            }
        }
        ev->r[a] = h3 * deg3 + 0.5 * h2 * h2 * deg4 + 2.0 * err_g[a] + tail[1];
        ev->quadT[a] = 0.5 * h2 * quadT;
    }
    for (int a = 0; a < 3; ++a) for (int b = a; b < 3; ++b) {
        double lin = 0, quad = 0;
        for (int p = 0; p < 3; ++p) {
            lin += fabs(ev->T[a][b][p]);
            for (int q = 0; q < 3; ++q) quad += fabs(DOT[M3(a, b, p)][M1(q)] + DOT[M2(a, p)][M2(b, q)]);
        }
        const double v = hi * lin + 2.0 * hi * hi * quad + 2.0 * err_H[ab_idx[a][b]] + tail[2];
        ev->dH[a][b] = ev->dH[b][a] = v;
    }
    ev->rho_up = ev->rho + 2.0 * rho_lin + rho_quad + tail[0];
    ev->tg = tail[1];
}

// ----------------------------------------------------------------------------------------------- tests

// Range of q(d) = c0 + b.d + 1/2 d^T M d over the box |d_k| <= h, exactly: the extremes of a quadratic
// over a box lie at stationary points of its restriction to the relative interior of some face (the
// box itself, a face, an edge or a corner), so all 27 are tried.
static void cpg_quad_box_range(double c0, const double b[3], double M[3][3], double h, double* out_min, double* out_max) {
    double lo = DBL_MAX, hi = -DBL_MAX;
    for (int pat = 0; pat < 27; ++pat) {
        int st[3] = { pat % 3, (pat / 3) % 3, pat / 9 };   // 0 free, 1 -h, 2 +h
        double d[3] = { 0, 0, 0 };
        int F[3], nf = 0;
        for (int k = 0; k < 3; ++k) {
            if (st[k] == 0) F[nf++] = k;
            else d[k] = st[k] == 1 ? -h : h;
        }
        if (nf > 0) {
            // M_FF x = -(b_F + M_F,fixed d_fixed)
            double r[3], m[3][3];
            for (int i = 0; i < nf; ++i) {
                r[i] = -b[F[i]];
                for (int k = 0; k < 3; ++k) if (st[k] != 0) r[i] -= M[F[i]][k] * d[k];
                for (int j = 0; j < nf; ++j) m[i][j] = M[F[i]][F[j]];
            }
            double x[3];
            double scale = 0.0;
            for (int i = 0; i < nf; ++i) for (int j = 0; j < nf; ++j) scale = fmax(scale, fabs(m[i][j]));
            if (scale == 0.0) continue;
            if (nf == 1) {
                if (fabs(m[0][0]) < 1e-14 * scale) continue;
                x[0] = r[0] / m[0][0];
            } else if (nf == 2) {
                const double det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
                if (fabs(det) < 1e-14 * scale * scale) continue;
                x[0] = (r[0] * m[1][1] - m[0][1] * r[1]) / det;
                x[1] = (m[0][0] * r[1] - r[0] * m[1][0]) / det;
            } else {
                const double det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
                if (fabs(det) < 1e-14 * scale * scale * scale) continue;
                x[0] = (r[0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (r[1] * m[2][2] - m[1][2] * r[2]) + m[0][2] * (r[1] * m[2][1] - m[1][1] * r[2])) / det;
                x[1] = (m[0][0] * (r[1] * m[2][2] - m[1][2] * r[2]) - r[0] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * r[2] - r[1] * m[2][0])) / det;
                x[2] = (m[0][0] * (m[1][1] * r[2] - r[1] * m[2][1]) - m[0][1] * (m[1][0] * r[2] - r[1] * m[2][0]) + r[0] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])) / det;
            }
            bool inside = true;
            for (int i = 0; i < nf; ++i) { if (!(fabs(x[i]) <= h)) inside = false; d[F[i]] = x[i]; }
            if (!inside) continue;
        }
        double q = c0;
        for (int i = 0; i < 3; ++i) {
            q += b[i] * d[i];
            for (int j = 0; j < 3; ++j) q += 0.5 * M[i][j] * d[i] * d[j];
        }
        lo = fmin(lo, q);
        hi = fmax(hi, q);
    }
    *out_min = lo;
    *out_max = hi;
}

// No zero of grad rho in the cube c +- h if some component of it keeps its sign there: over the cube
// grad_k rho(c + d) = g_k + (A d)_k + 1/2 T_k[d,d] + e, |e| <= r_k (A is symmetric). The quadratic is
// first bounded term by term (a fast path: the exact test below implies it, up to its 1e-12 margin), then
// its range over the box is found exactly. Axes only (see the top of this section).
static bool cpg_exclude(const cpg_eval_t* ev, double h) {
    for (int k = 0; k < 3; ++k) {
        double rhs = ev->r[k] + ev->quadT[k];
        for (int j = 0; j < 3; ++j) rhs += fabs(ev->A[j][k]) * h;
        if (fabs(ev->g[k]) > rhs) return true;
        double b[3], M[3][3], qlo, qhi, scale = fabs(ev->g[k]);
        for (int j = 0; j < 3; ++j) {
            b[j] = ev->A[j][k];
            scale += fabs(b[j]) * h;
            for (int l = 0; l < 3; ++l) { M[j][l] = ev->T[k][j][l]; scale += 0.5 * fabs(M[j][l]) * h * h; }
        }
        cpg_quad_box_range(ev->g[k], b, M, h, &qlo, &qhi);
        const double margin = ev->r[k] + 1e-12 * scale;     // the extremes are found by small solves in double
        if (qlo > margin || qhi < -margin) return true;
    }
    return false;
}

// Krawczyk on X' = c +- hk: K = c - Y g + (I - Y [H]) (X' - c), [H] = A +- dH enclosing the Hessian over X',
// and g, the gradient at c, known to within tg per component (the shells screened away). With R = I - Y A,
// K - c lies in -Y g +- (|Y| tg + (|R| + |Y| dH) hk). Returns +1 if that lies inside X' (then X' holds
// exactly one zero of grad rho and every matrix in [H] is nonsingular), -1 if it is disjoint from X' in some
// component (then X' holds no zero), 0 otherwise. R is formed, so Y need not be the exact inverse.
static int cpg_krawczyk(const double g[3], double Y[3][3], const double A[3][3], double dH[3][3], double hk, double tg) {
    bool inside = true, disjoint = false;
    for (int i = 0; i < 3; ++i) {
        double m = 0.0, rad = 0.0;
        for (int j = 0; j < 3; ++j) {
            m -= Y[i][j] * g[j];
            double r = i == j ? 1.0 : 0.0, yd = 0.0;
            for (int k = 0; k < 3; ++k) { r -= Y[i][k] * A[k][j]; yd += fabs(Y[i][k]) * dH[k][j]; }
            rad += (fabs(r) + yd) * hk + fabs(Y[i][j]) * tg;
        }
        if (!(fabs(m) + rad < hk)) inside = false;
        if (fabs(m) - rad > hk) disjoint = true;
    }
    return inside ? 1 : (disjoint ? -1 : 0);
}

// ----------------------------------------------------------------------------------------------- Newton polish

static bool cpg_newton(const cpg_ctx_t* ctx, cpg_scratch_t* sc, double x[3], double* out_rho, double out_val[3], double out_vec[3][3]) {
    double rho, g[3], H[3][3], val[3], vec[3][3], Y[3][3];
    for (int it = 0; it < 60; ++it) {
        cpg_point(ctx, sc, x, 2, &rho, g, H);
        cpg_eigen_sym3(val, vec, H);
        if (!cpg_inverse_sym3(Y, val, vec)) return false;
        double dx[3], n2 = 0.0;
        for (int i = 0; i < 3; ++i) { dx[i] = -(Y[i][0] * g[0] + Y[i][1] * g[1] + Y[i][2] * g[2]); n2 += dx[i] * dx[i]; }
        for (int i = 0; i < 3; ++i) x[i] += dx[i];
        if (sqrt(n2) < 1e-13) break;
        if (it == 59) return false;
    }
    cpg_point(ctx, sc, x, 2, &rho, g, H);
    cpg_eigen_sym3(out_val, out_vec, H);
    *out_rho = rho;
    return true;
}

static int cpg_classify(const double val[3]) {
    int npos = 0;
    for (int i = 0; i < 3; ++i) npos += val[i] > 0.0;
    switch (npos) {
        case 0:  return MD_TOPO_MAXIMUM;
        case 1:  return MD_TOPO_SPLIT_SADDLE;   // (3,-1) bond critical point
        case 2:  return MD_TOPO_JOIN_SADDLE;    // (3,+1) ring critical point
        default: return MD_TOPO_MINIMUM;        // (3,+3) cage critical point
    }
}

// ----------------------------------------------------------------------------------------------- separatrices

// rho and grad rho for the separatrix tracer. The matrix form reads n^2 elements of D per point, and the AOs
// near a point are scattered over D's columns (shells are ordered by l before atom): on a 9636-AO protein
// every evaluation was a gather of ~640k doubles from DRAM (3.7 ms). Here the local AOs of a box
// x +- CPG_TRACE_BOX are taken once with their block of D, contiguous, and used for every point of the path
// inside the box. The box's list holds each point's own list; the AOs of the shells that do not reach the
// point are 0 and skipped. The same sums as cpg_point's up to the order of the terms and D's symmetry (the
// upper triangle is read). A box whose block would exceed CPG_TRACE_BLOCK doubles sends its points to
// cpg_point.
#define CPG_TRACE_BOX   0.5
#define CPG_TRACE_BLOCK (1536u * 1536u)   // 18 MB per worker at most
static void cpg_point_trace(const cpg_ctx_t* ctx, cpg_scratch_t* sc, const double x[3], double* rho, double g[3], md_allocator_i* heap) {
    bool inside = sc->tc_valid;
    for (int k = 0; k < 3 && inside; ++k) inside = fabs(x[k] - sc->tc_c[k]) <= CPG_TRACE_BOX;
    if (inside && sc->tc_direct) {
        cpg_point_r(ctx, sc, x, 1, rho, g, NULL, true);
        return;
    }
    if (!inside) {
        int ns = 0;
        const int n = cpg_local_aos(ctx, sc, x, CPG_TRACE_BOX, &ns, true);
        md_memcpy(sc->tc_c, x, sizeof(double) * 3);
        sc->tc_valid = true;
        sc->tc_direct = (size_t)n * n > CPG_TRACE_BLOCK;
        if (sc->tc_direct) {
            cpg_point_r(ctx, sc, x, 1, rho, g, NULL, true);
            return;
        }
        if ((size_t)n * n > sc->tc_cap) {
            if (sc->tc_B) md_free(heap, sc->tc_B, sizeof(double) * sc->tc_cap);
            sc->tc_cap = MD_MAX((size_t)n * n, (size_t)256 * 256);
            sc->tc_B = (double*)md_alloc(heap, sizeof(double) * sc->tc_cap);
        }
        md_memcpy(sc->tc_L, sc->L, sizeof(int) * n);
        md_memcpy(sc->tc_shells, sc->shells, sizeof(int) * ns);
        for (int i = 0; i < n; ++i) {     // the upper triangle (read as symmetric below)
            double* b = sc->tc_B + (size_t)i * n;
            cpg_drow(ctx, sc->TL[i], sc->TL + i, n - i, b + i);
        }
        sc->tc_n = n;
        sc->tc_ns = ns;
    }
    const int n = sc->tc_n;
    // the AOs of the shells that reach x (cpg_local_aos's test) are the active rows; the others are 0
    int* act = sc->L;
    int k = 0, na = 0;
    for (int t = 0; t < sc->tc_ns; ++t) {
        const cpg_shell_t* s = &ctx->shell[sc->tc_shells[t]];
        double* v = sc->V + (size_t)k * CPG_NV;
        if (cpg_box_dist2(s->A, x, 0.0) < s->radius_trace * s->radius_trace) {
            cpg_shell_eval(ctx, s, x, 1, v, CPG_NV);
            for (int c = 0; c < s->ncart; ++c) act[na++] = k + c;
        } else {
            for (int c = 0; c < s->ncart; ++c) for (int m = 0; m < 4; ++m) v[(size_t)c * CPG_NV + m] = 0.0;
        }
        k += s->ncart;
    }
    sc->trace_aos += (uint64_t)na;
    sc->trace_block_aos += (uint64_t)n;
    // y = B phi for the active rows, B read as its upper triangle (D is symmetric): row i adds its j >= i part
    // to y_i and B_ij phi_i to y_j. Memory-bound at this size, so half the bytes is half the time; each
    // active row once, the inactive ones (phi_i = 0) not at all. Then rho = phi . y, grad = 2 dphi . y.
    double* vv = sc->E;      // phi, contiguous
    double* y  = sc->Dv;
    for (int j = 0; j < n; ++j) { vv[j] = sc->V[(size_t)j * CPG_NV]; y[j] = 0.0; }
    for (int q = 0; q < na; ++q) {
        const int i = act[q];
        const double* b = sc->tc_B + (size_t)i * n;
        const double vi = vv[i];
        double sl[8] = { b[i] * vi, 0, 0, 0, 0, 0, 0, 0 };
        int j = i + 1;
        for (; j + 8 <= n; j += 8) {
            for (int u = 0; u < 8; ++u) { const double bj = b[j + u]; sl[u] += bj * vv[j + u]; y[j + u] += bj * vi; }
        }
        for (; j < n; ++j) { sl[0] += b[j] * vv[j]; y[j] += b[j] * vi; }
        y[i] += ((sl[0] + sl[1]) + (sl[2] + sl[3])) + ((sl[4] + sl[5]) + (sl[6] + sl[7]));
    }
    double r = 0.0, gg[3] = { 0, 0, 0 };
    for (int q = 0; q < na; ++q) {
        const int i = act[q];
        const double* v = sc->V + (size_t)i * CPG_NV;
        r += v[0] * y[i];
        for (int a = 0; a < 3; ++a) gg[a] += 2.0 * v[1 + a] * y[i];
    }
    if (rho) *rho = r;
    for (int a = 0; a < 3; ++a) g[a] = gg[a];
}

static void cpg_unit_grad(const cpg_ctx_t* ctx, cpg_scratch_t* sc, const double x[3], double sign, double out[3], double* rho, double* gnorm) {
    double g[3];
    cpg_point_trace(ctx, sc, x, rho, g, md_get_heap_allocator());
    sc->trace_evals++;
    const double n = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
    *gnorm = n;
    for (int k = 0; k < 3; ++k) out[k] = n > 0 ? sign * g[k] / n : 0.0;
}

// Follows sign * grad rho / |grad rho| from x0 + 1e-3 dir. Returns index of the CP of type 'target'
// it ends in, or -1 (density fell below eps, or path length exhausted). Only the end point is kept,
// and it is found within 'hit' of a CP that attracts the path, so the local error per step (1e-6)
// and the step cap (0.25 Bohr) are loose: on every test input the end points are those of 1e-8 and
// 0.05, at 40% fewer evaluations and a third of the longest path's time.
// rho_stop: the path is abandoned once rho passes it (ascending: above it; descending: below it). rho is
// monotone along the flow, so with rho_stop the highest maximum's density (ascending) or the lowest cage
// point's (descending), with a margin, no target can be reached beyond it: on a protein, 439 of 4450 paths
// reached no CP, the longest after 11947 evaluations.
static int cpg_trace(const cpg_ctx_t* ctx, cpg_scratch_t* sc, const double x0[3], const double dir[3], double sign, const cpg_cp_t* cps, int ncp, int target,
                     double rho_stop) {
    static const double a21 = 1.0/5;
    static const double a31 = 3.0/40, a32 = 9.0/40;
    static const double a41 = 44.0/45, a42 = -56.0/15, a43 = 32.0/9;
    static const double a51 = 19372.0/6561, a52 = -25360.0/2187, a53 = 64448.0/6561, a54 = -212.0/729;
    static const double a61 = 9017.0/3168, a62 = -355.0/33, a63 = 46732.0/5247, a64 = 49.0/176, a65 = -5103.0/18656;
    static const double b1 = 35.0/384, b3 = 500.0/1113, b4 = 125.0/192, b5 = -2187.0/6784, b6 = 11.0/84;
    static const double e1 = 71.0/57600, e3 = -71.0/16695, e4 = 71.0/1920, e5 = -17253.0/339200, e6 = 22.0/525, e7 = -1.0/40;
    double x[3], k1[3], k2[3], k3[3], k4[3], k5[3], k6[3], k7[3], y[3], rho, gn;
    for (int k = 0; k < 3; ++k) x[k] = x0[k] + 1e-3 * dir[k];
    double step = 1e-3, len = 0.0;
    const double tol = 1e-6, hit = 2e-3;
    cpg_unit_grad(ctx, sc, x, sign, k1, &rho, &gn);
    for (int iter = 0; iter < 200000 && len < 40.0; ++iter) {
        for (int k = 0; k < 3; ++k) y[k] = x[k] + step * (a21 * k1[k]);
        cpg_unit_grad(ctx, sc, y, sign, k2, &rho, &gn);
        for (int k = 0; k < 3; ++k) y[k] = x[k] + step * (a31 * k1[k] + a32 * k2[k]);
        cpg_unit_grad(ctx, sc, y, sign, k3, &rho, &gn);
        for (int k = 0; k < 3; ++k) y[k] = x[k] + step * (a41 * k1[k] + a42 * k2[k] + a43 * k3[k]);
        cpg_unit_grad(ctx, sc, y, sign, k4, &rho, &gn);
        for (int k = 0; k < 3; ++k) y[k] = x[k] + step * (a51 * k1[k] + a52 * k2[k] + a53 * k3[k] + a54 * k4[k]);
        cpg_unit_grad(ctx, sc, y, sign, k5, &rho, &gn);
        for (int k = 0; k < 3; ++k) y[k] = x[k] + step * (a61 * k1[k] + a62 * k2[k] + a63 * k3[k] + a64 * k4[k] + a65 * k5[k]);
        cpg_unit_grad(ctx, sc, y, sign, k6, &rho, &gn);
        double xn[3];
        for (int k = 0; k < 3; ++k) xn[k] = x[k] + step * (b1 * k1[k] + b3 * k3[k] + b4 * k4[k] + b5 * k5[k] + b6 * k6[k]);
        cpg_unit_grad(ctx, sc, xn, sign, k7, &rho, &gn);
        double err = 0.0;
        for (int k = 0; k < 3; ++k) {
            const double e = step * (e1 * k1[k] + e3 * k3[k] + e4 * k4[k] + e5 * k5[k] + e6 * k6[k] + e7 * k7[k]);
            err = fmax(err, fabs(e));
        }
        if (err <= tol || step <= 1e-7) {
            for (int k = 0; k < 3; ++k) { x[k] = xn[k]; k1[k] = k7[k]; }
            len += step;
            for (int i = 0; i < ncp; ++i) {
                if (cps[i].type != target) continue;
                const double dx = x[0] - cps[i].x[0], dy = x[1] - cps[i].x[1], dz = x[2] - cps[i].x[2];
                if (dx * dx + dy * dy + dz * dz < hit * hit) return i;
            }
            if (rho < ctx->eps) return -1;
            if (sign > 0.0 ? rho > rho_stop : rho < rho_stop) return -1;
            if (gn < 1e-14) {   // stalled on a critical point: take the nearest one of the right type
                int best = -1; double bd = 1e-2;
                for (int i = 0; i < ncp; ++i) {
                    if (cps[i].type != target) continue;
                    const double d = sqrt((x[0] - cps[i].x[0]) * (x[0] - cps[i].x[0]) + (x[1] - cps[i].x[1]) * (x[1] - cps[i].x[1]) + (x[2] - cps[i].x[2]) * (x[2] - cps[i].x[2]));
                    if (d < bd) { bd = d; best = i; }
                }
                return best;
            }
        }
        const double fac = err > 0 ? 0.9 * pow(tol / err, 0.2) : 4.0;
        step *= fmin(4.0, fmax(0.2, fac));
        step = fmin(step, 0.25);
        step = fmax(step, 1e-7);
    }
    return -1;
}

// ----------------------------------------------------------------------------------------------- degree

static double cpg_solid_angle(const double a[3], const double b[3], const double c[3]) {
    const double bc[3] = { b[1] * c[2] - b[2] * c[1], b[2] * c[0] - b[0] * c[2], b[0] * c[1] - b[1] * c[0] };
    const double num = a[0] * bc[0] + a[1] * bc[1] + a[2] * bc[2];
    const double den = 1.0 + (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) + (b[0] * c[0] + b[1] * c[1] + b[2] * c[2]) + (c[0] * a[0] + c[1] * a[1] + c[2] * a[2]);
    return 2.0 * atan2(num, den);
}

// Degree of grad rho on the boundary of [lo,hi], estimated: the solid angle swept by grad/|grad| over the
// boundary sampled on an n x n grid per face, each triangle taken as the spherical triangle of its corners'
// directions. Exact only where the sampling resolves how grad turns; a diagnostic, not a proof.
static double cpg_degree(const cpg_ctx_t* ctx, cpg_scratch_t* sc, const double lo[3], const double hi[3], int n, double* out_min_grad) {
    double total = 0.0, gmin = DBL_MAX;
    double* grid = (double*)md_alloc(md_get_heap_allocator(), sizeof(double) * 3 * (n + 1) * (n + 1));
    for (int axis = 0; axis < 3; ++axis) {
        const int a = (axis + 1) % 3, b = (axis + 2) % 3;     // e_a x e_b = e_axis
        for (int side = -1; side <= 1; side += 2) {
            for (int u = 0; u <= n; ++u) for (int v = 0; v <= n; ++v) {
                double x[3];
                x[a] = lo[a] + (hi[a] - lo[a]) * u / n;
                x[b] = lo[b] + (hi[b] - lo[b]) * v / n;
                x[axis] = side > 0 ? hi[axis] : lo[axis];
                double rho, g[3];
                cpg_point(ctx, sc, x, 1, &rho, g, NULL);
                const double gn = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
                gmin = fmin(gmin, gn);
                double* d = grid + 3 * (u * (n + 1) + v);
                for (int k = 0; k < 3; ++k) d[k] = gn > 0 ? g[k] / gn : 0.0;
            }
            double face = 0.0;
            for (int u = 0; u < n; ++u) for (int v = 0; v < n; ++v) {
                const double* p00 = grid + 3 * (u * (n + 1) + v);
                const double* p10 = grid + 3 * ((u + 1) * (n + 1) + v);
                const double* p01 = grid + 3 * (u * (n + 1) + v + 1);
                const double* p11 = grid + 3 * ((u + 1) * (n + 1) + v + 1);
                face += cpg_solid_angle(p00, p10, p11) + cpg_solid_angle(p00, p11, p01);
            }
            total += side > 0 ? face : -face;
        }
    }
    md_free(md_get_heap_allocator(), grid, sizeof(double) * 3 * (n + 1) * (n + 1));
    *out_min_grad = gmin;
    return total / (4.0 * 3.14159265358979323846);
}

// ----------------------------------------------------------------------------------------------- driver

static int cpg_cp_cmp(const void* pa, const void* pb) {
    static const int order[5] = {9, 0, 1, 3, 2};   // MAX, SPLIT(BCP), JOIN(RCP), MD_MIN(CCP)
    const cpg_cp_t* a = (const cpg_cp_t*)pa;
    const cpg_cp_t* b = (const cpg_cp_t*)pb;
    if (order[a->type] != order[b->type]) return order[a->type] < order[b->type] ? -1 : 1;
    if (a->rho != b->rho) return a->rho > b->rho ? -1 : 1;
    for (int k = 0; k < 3; ++k) if (a->x[k] != b->x[k]) return a->x[k] < b->x[k] ? -1 : 1;
    return 0;
}

static int cpg_find(int* parent, int i) {
    while (parent[i] != i) { parent[i] = parent[parent[i]]; i = parent[i]; }
    return i;
}

// ----------------------------------------------------------------------------------------------- grid search
// MD_TOPO_GTO_SEARCH_GRID: the critical points without a proof, for a small part of the certified search's work.
//
//   1. rho and grad rho at the points of a lattice of spacing s, in float, by blocks of 8^3 points: those near an
//      atom, and any more that {rho >= rho_min} reaches. All of the search's work that grows with the matrix but
//      step 4's few points; on the GPU where there is one (md_gto_gpu_density_desc_t.blocks).
//   2. Between the points grad rho is taken as its cubic (4 point Lagrange) interpolant. A cell of the lattice where no
//      component of the gradient keeps its sign is cut in 2^3; a sub-cell is six tetrahedra, and one whose corners'
//      gradients enclose 0 holds a zero of their linear interpolant (the degree of grad rho on the tetrahedron, not 0):
//      a start. Two CPs of opposite index in a sub-cell can cancel: one where the gradient is close to 0 without any
//      such tetrahedron is a start at its centre.
//   3. Newton on the interpolant from every start, and what is distinct of where they end: the candidates.
//   4. Newton on the density itself in double, from the candidates and the nuclei. Then what is known to be there is
//      looked for: a maximum at every nucleus, a bond critical point between two atoms with much density all the way
//      between them; where there is none, Newton from places along the bond. (An X-H bond critical point is as little
//      as 0.27 Bohr from the hydrogen's maximum, inside one cell: the pair that cancels.)
//   5. The check. The zeros of the gradient's linear interpolant over the lattice's own tetrahedra have an index each, as a
//      CP has (the sign of its Jacobian's determinant), and where the lattice resolves the density the indices of the zeros
//      near a place and those of the CPs there have the same sum: the degree of grad rho around it. Where they do not,
//      steps 1 to 4 are made again there on a lattice of half the spacing. Equal sums are no proof: a pair of
//      opposite index in one cell that every step missed leaves them as they are.
//
// The edges are traced on the interpolant: only the CP a path ends in is kept.

#define CPG_GB              8       // points per axis of a block (the GPU evaluation's)
#define CPG_GB3             (CPG_GB * CPG_GB * CPG_GB)
#define CPG_GRID_SPACING    0.4     // Bohr
#define CPG_GRID_CUTOFF     1.0e-5  // of the AOs on the lattice: their shells' radii (1e-4 to 1e-6 give the same CPs)
#define CPG_GRID_REACH      4.0     // Bohr: the blocks this close to an atom are evaluated to begin with
#define CPG_GRID_MARGIN     0.1     // a cell is cut unless a gradient component keeps its sign by this part of its range over the corners
#define CPG_GRID_MARGIN_SUB 0.02    // the same for a sub-cell without a zero: a start at its centre
#define CPG_GRID_NEAR       0.25    // an unconverged start is kept where the model puts a zero within this many spacings
#define CPG_GRID_NEAR_START 0.4     // Bohr: and a candidate goes on where the density's own model does so this close
#define CPG_GRID_CORE       0.6     // Bohr: no CP but the maximum this close to the nucleus of a heavier atom, where the lattice does not resolve rho,
#define CPG_GRID_CORE_H     0.2     // and to that of a hydrogen (or a pseudopotential's: any with little density at the nucleus)
#define CPG_GRID_CORE_RHO   2.0     // that is: less than this there (hydrogen some 0.4 a.u., helium 3.6)
#define CPG_GRID_BOND_RHO   0.1     // a pair of atoms with at least this density all the way between them has a bond critical point
#define CPG_GRID_LINK       1.5     // spacings: zeros of the lattice and CPs this close are of one place (the check)
#define CPG_GRID_SLACK      0.7     // of rho_min: the search goes down to this, so that what is about rho_min is seen from both sides
#define CPG_PM              8       // the most points polished together (cpg_polish)

typedef struct cpg_vec3_t { double x[3]; } cpg_vec3_t;
typedef struct cpg_block_t { uint32_t c[4]; } cpg_block_t;      // its place in the lattice of blocks (md_gto_gpu_density_desc_t.blocks)

// Points binned by the block they are in: what is near a point without looking at all of them
typedef struct cpg_bins_t {
    int32_t* head;                      // [blocks of the lattice], -1: none
    md_array(int32_t) next;             // [points]
} cpg_bins_t;

// A zero of the lattice's gradient, linear in each tetrahedron
typedef struct cpg_zero_t {
    double x[3];                        // first: cpg_bins_near
    double rho;
    int    index;                       // as a CP's in the sum of poincare_hopf: 1 for a maximum or a ring critical point's, else -1
} cpg_zero_t;

typedef struct cpg_cand_t {
    double x[3];                        // first: cpg_bins_near
    double dir[3];                      // the Hessian's softest direction
    bool   ok;
    bool   soft;                        // that eigenvalue is small: the interpolant places the CP badly along dir
} cpg_cand_t;

typedef struct cpg_grid_t {
    double   o[3], s;                   // point (i, j, k) at o + s (i, j, k)
    int      nb[3];                     // the lattice in blocks
    size_t   nslot;
    int32_t* slot;                      // [nslot] block -> its place in block and f, -1: not evaluated (rho < rho_min all over it)
    md_array(cpg_block_t) block;        // the evaluated ones
    float  (*f)[4];                     // [blocks][CPG_GB3] grad rho, rho
    double   rho_min;                   // the search's, a little below the caller's (CPG_GRID_SLACK)
    size_t   fcap;                      // blocks f has room for
    size_t   first;                     // the first block of the evaluation under way
    int      num_atoms;
    int      atom_cap;
    cpg_vec3_t* atom;                   // the centres with shells
    double*  core;                      // [num_atoms] the radius without CPs but the maximum
    cpg_bins_t atoms;
    int32_t* order;                     // [nshell] the shells in the order of the density's tiles
    float*   radius;                    // [nshell] their radii at CPG_GRID_CUTOFF
    // steps 2 to 4, an item each
    md_array(cpg_vec3_t) seeds;
    cpg_cand_t* cands;                  // one per seed
    const cpg_vec3_t* starts;           // polished in groups: starts[group[g]] .. starts[group[g + 1] - 1]
    const uint32_t*   group;
    cpg_cp_t* polished;                 // one per start, type 0: none
    double*   rho_start;                // one per start: rho there
    double    near;                     // cpg_polish
    // the edges
    const cpg_cp_t* cps;
    cpg_bins_t maxima, minima;
} cpg_grid_t;

// A worker's buffers for it
typedef struct cpg_grid_buf_t { void* p; size_t size; } cpg_grid_buf_t;
enum { CPG_BUF_D, CPG_BUF_DF, CPG_BUF_V, CPG_BUF_G, CPG_BUF_X, CPG_BUF_Q, CPG_BUF_COUNT };
typedef struct cpg_grid_worker_t {
    cpg_grid_buf_t buf[CPG_BUF_COUNT];
    md_array(cpg_vec3_t) seeds;
    md_array(cpg_zero_t) zeros;
    uint64_t points;                    // of the density evaluated in double
} cpg_grid_worker_t;

static void* cpg_grid_buf(cpg_grid_buf_t* b, size_t size) {
    md_allocator_i* heap = md_get_heap_allocator();
    if (size > b->size) {
        if (b->p) md_free(heap, b->p, b->size);
        b->size = size + size / 4;
        b->p = md_alloc(heap, b->size);
    }
    return b->p;
}

static size_t cpg_grid_index(const cpg_grid_t* G, int x, int y, int z) {
    return ((size_t)z * G->nb[1] + y) * G->nb[0] + x;
}

// The block x is in, along axis k; outside the lattice the nearest
static int cpg_grid_block_of(const cpg_grid_t* G, double x, int k) {
    const double t = floor((x - G->o[k]) / (G->s * CPG_GB));
    return t < 0.0 ? 0 : t >= G->nb[k] ? G->nb[k] - 1 : (int)t;
}

static void cpg_bins_init(const cpg_grid_t* G, cpg_bins_t* b, md_allocator_i* heap) {
    b->head = (int32_t*)md_alloc(heap, sizeof(int32_t) * G->nslot);
    md_memset(b->head, 0xFF, sizeof(int32_t) * G->nslot);
    b->next = NULL;
}

static void cpg_bins_free(const cpg_grid_t* G, cpg_bins_t* b, md_allocator_i* heap) {
    if (b->head) md_free(heap, b->head, sizeof(int32_t) * G->nslot);
    md_array_free(b->next, heap);
    b->head = NULL;
}

// Point i, at x
static void cpg_bins_add(const cpg_grid_t* G, cpg_bins_t* b, int32_t i, const double x[3], md_allocator_i* heap) {
    while ((int32_t)md_array_size(b->next) <= i) md_array_push(b->next, -1, heap);
    int32_t* head = &b->head[cpg_grid_index(G, cpg_grid_block_of(G, x[0], 0), cpg_grid_block_of(G, x[1], 1), cpg_grid_block_of(G, x[2], 2))];
    b->next[i] = *head;
    *head = i;
}

// The points in the blocks that the cube x +- r meets, one after the other: all those within r of x are among them
typedef struct cpg_bins_iter_t { int lo[3], hi[3], c[3]; int32_t next; } cpg_bins_iter_t;

static cpg_bins_iter_t cpg_bins_begin(const cpg_grid_t* G, const cpg_bins_t* b, const double x[3], double r) {
    cpg_bins_iter_t it;
    for (int k = 0; k < 3; ++k) {
        it.lo[k] = it.c[k] = cpg_grid_block_of(G, x[k] - r, k);
        it.hi[k] = cpg_grid_block_of(G, x[k] + r, k);
    }
    it.next = b->head[cpg_grid_index(G, it.c[0], it.c[1], it.c[2])];
    return it;
}

// -1: no more
static int32_t cpg_bins_next(const cpg_grid_t* G, const cpg_bins_t* b, cpg_bins_iter_t* it) {
    while (it->next < 0) {
        int k = 0;
        while (k < 3 && it->c[k] == it->hi[k]) { it->c[k] = it->lo[k]; k++; }
        if (k == 3) return -1;
        it->c[k]++;
        it->next = b->head[cpg_grid_index(G, it->c[0], it->c[1], it->c[2])];
    }
    const int32_t i = it->next;
    it->next = b->next[i];
    return i;
}

static inline double cpg_dist2(const double a[3], const double b[3]) {
    return (a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]);
}

// The nearest of the points (their positions the first member of each stride bytes) within r of x, -1: none. With dir (unit), of
// those seen from x at an angle to it of a cosine of at least cos_min.
static int32_t cpg_bins_near(const cpg_grid_t* G, const cpg_bins_t* b, const void* points, size_t stride, const double x[3], double r,
                             const double* dir, double cos_min) {
    int32_t best = -1;
    double bd = r * r;
    cpg_bins_iter_t it = cpg_bins_begin(G, b, x, r);
    for (int32_t i; (i = cpg_bins_next(G, b, &it)) >= 0;) {
        const double* p = (const double*)((const char*)points + stride * (size_t)i);
        const double d2 = cpg_dist2(p, x);
        // on a tie the first of them, whatever the order they were added in
        if (d2 > bd || (d2 == bd && best >= 0 && i > best)) continue;
        if (dir && (p[0] - x[0]) * dir[0] + (p[1] - x[1]) * dir[1] + (p[2] - x[2]) * dir[2] < cos_min * sqrt(d2)) continue;
        bd = d2;
        best = i;
    }
    return best;
}

// The AOs of the shells whose radius (fine: the separatrices', radius_trace; else the lattice's) reaches the cube c +- h, in
// the order of the density's tiles (G->order), and their block of D, n x n: tile by tile, its transpose with it. Returns n.
static int cpg_grid_local(const cpg_ctx_t* ctx, cpg_scratch_t* sc, cpg_grid_worker_t* w, const cpg_grid_t* G, const double c[3], double h, bool fine,
                          int* out_num_shells, double** out_D) {
    int n = 0, ns = 0;
    for (int i = 0; i < ctx->nshell; ++i) {
        const int si = G->order[i];
        const cpg_shell_t* s = &ctx->shell[si];
        const double r = fine ? s->radius_trace : (double)G->radius[si];
        if (cpg_box_dist2(s->A, c, h) >= r * r) continue;
        sc->shells[ns++] = si;
        for (int ci = 0; ci < s->ncart; ++ci) sc->TL[n++] = ctx->tao[s->ao_offset + ci];
    }
    *out_num_shells = ns;
    double* D = (double*)cpg_grid_buf(&w->buf[CPG_BUF_D], sizeof(double) * MD_MAX((size_t)n * n, 1));
    *out_D = D;
    for (int i0 = 0, i1; i0 < n; i0 = i1) {
        const uint32_t I = sc->TL[i0] >> 4;
        for (i1 = i0 + 1; i1 < n && sc->TL[i1] >> 4 == I;) i1++;
        for (int j0 = i0, j1; j0 < n; j0 = j1) {
            const uint32_t J = sc->TL[j0] >> 4;
            for (j1 = j0 + 1; j1 < n && sc->TL[j1] >> 4 == J;) j1++;
            const int32_t e = ctx->dmap[(size_t)I * ctx->dnt + J];
            const double* t = e < 0 ? NULL : ctx->dm->tiles + 256 * (size_t)e;
            for (int i = i0; i < i1; ++i) {
                const double* r = t ? t + 16 * (sc->TL[i] & 15) : NULL;
                for (int j = j0; j < j1; ++j) {
                    const double d = r ? r[sc->TL[j] & 15] : 0.0;
                    D[(size_t)i * n + j] = d;
                    D[(size_t)j * n + i] = d;
                }
            }
        }
    }
    return n;
}

// C = A B for A n x n and B n x m, row major, in float: 6 rows by 16 columns at a time, over B's columns copied together 16
// wide first (Q [n m]), for 60 rows of A after 60: those stay in the cache while all of B passes
static void cpg_gemm_f32(const float* A, const float* B, float* C, int n, int m, float* Q) {
    MD_ASSERT(m % 16 == 0);
    for (int j = 0; j < n; ++j) for (int c = 0; c < m; c += 16) {
        md_memcpy(Q + (size_t)c * n + 16 * (size_t)j, B + (size_t)j * m + c, sizeof(float) * 16);
    }
    for (int b = 0; b < n; b += 60) for (int c = 0; c < m; c += 16) for (int i0 = b; i0 < MD_MIN(b + 60, n); i0 += 6) {
        const int nr = MD_MIN(6, n - i0);
        const float* a[6];
        md_256 s[6][2];
        for (int t = 0; t < 6; ++t) {
            a[t] = A + (size_t)(i0 + MD_MIN(t, nr - 1)) * n;
            s[t][0] = s[t][1] = md_mm256_setzero_ps();
        }
        const float* q = Q + (size_t)c * n;
        for (int j = 0; j < n; ++j, q += 16) {
            const md_256 q0 = md_mm256_loadu_ps(q), q1 = md_mm256_loadu_ps(q + 8);
            for (int t = 0; t < 6; ++t) {
                const md_256 v = md_mm256_set1_ps(a[t][j]);
                s[t][0] = md_mm256_fmadd_ps(v, q0, s[t][0]);
                s[t][1] = md_mm256_fmadd_ps(v, q1, s[t][1]);
            }
        }
        for (int t = 0; t < nr; ++t) {
            md_mm256_storeu_ps(C + (size_t)(i0 + t) * m + c, s[t][0]);
            md_mm256_storeu_ps(C + (size_t)(i0 + t) * m + c + 8, s[t][1]);
        }
    }
}

// The same in double, m a multiple of 8 and the rows of B and C contiguous: 4 rows of 8 columns
static void cpg_gemm_f64(const double* A, const double* B, double* C, int n, int m) {
    MD_ASSERT(m % 8 == 0);
    for (int i0 = 0; i0 < n; i0 += 4) {
        const int nr = MD_MIN(4, n - i0);
        const double* a[4];
        for (int t = 0; t < 4; ++t) a[t] = A + (size_t)(i0 + MD_MIN(t, nr - 1)) * n;
        for (int c = 0; c < m; c += 8) {
            md_256d s[4][2];
            for (int t = 0; t < 4; ++t) s[t][0] = s[t][1] = md_mm256_setzero_pd();
            const double* q = B + c;
            for (int j = 0; j < n; ++j, q += m) {
                const md_256d q0 = md_mm256_loadu_pd(q), q1 = md_mm256_loadu_pd(q + 4);
                for (int t = 0; t < 4; ++t) {
                    const md_256d v = md_mm256_set1_pd(a[t][j]);
                    s[t][0] = md_mm256_fmadd_pd(v, q0, s[t][0]);
                    s[t][1] = md_mm256_fmadd_pd(v, q1, s[t][1]);
                }
            }
            for (int t = 0; t < nr; ++t) {
                md_mm256_storeu_pd(C + (size_t)(i0 + t) * m + c, s[t][0]);
                md_mm256_storeu_pd(C + (size_t)(i0 + t) * m + c + 4, s[t][1]);
            }
        }
    }
}

// Step 1 on the CPU: rho and grad rho at the points of block b, of one product D_b V (V the AOs' values): rho = V . D_b V,
// grad rho = 2 grad V . D_b V
static void cpg_grid_eval(const cpg_ctx_t* ctx, cpg_scratch_t* sc, cpg_grid_worker_t* w, const cpg_grid_t* G, const uint32_t b[3], float (*out)[4]) {
    double c[3], *Dd;
    const double h = 0.5 * (CPG_GB - 1) * G->s;
    for (int k = 0; k < 3; ++k) c[k] = G->o[k] + b[k] * CPG_GB * G->s + h;
    int ns = 0;
    const int n = cpg_grid_local(ctx, sc, w, G, c, h, false, &ns, &Dd);
    md_memset(out, 0, sizeof(float) * 4 * CPG_GB3);
    if (n == 0) return;
    float* V = (float*)cpg_grid_buf(&w->buf[CPG_BUF_V], sizeof(float) * CPG_GB3 * (size_t)n);
    float* dV = (float*)cpg_grid_buf(&w->buf[CPG_BUF_G], sizeof(float) * CPG_GB3 * (size_t)n * 3);
    float* X = (float*)cpg_grid_buf(&w->buf[CPG_BUF_X], sizeof(float) * CPG_GB3 * (size_t)n);
    float* D = (float*)cpg_grid_buf(&w->buf[CPG_BUF_DF], sizeof(float) * (size_t)n * n);
    float* Q = (float*)cpg_grid_buf(&w->buf[CPG_BUF_Q], sizeof(float) * CPG_GB3 * (size_t)n);
    // the AOs: a product of one factor per axis but for the contraction, so 8 values of each per axis make the block's 512
    int k = 0;
    for (int t = 0; t < ns; ++t) {
        const cpg_shell_t* s = &ctx->shell[sc->shells[t]];
        float d[3][CPG_GB];
        for (int a = 0; a < 3; ++a) for (int i = 0; i < CPG_GB; ++i) d[a][i] = (float)(c[a] - h + i * G->s - s->A[a]);
        float R[CPG_GB3], R1[CPG_GB3];          // the radial part, and its derivative's factor: d/dx R = x R1
        md_memset(R, 0, sizeof(R));
        md_memset(R1, 0, sizeof(R1));
        for (uint32_t p = 0; p < s->num_prims; ++p) {
            const float al = (float)ctx->alpha[s->prim_offset + p], cf = (float)ctx->coeff[s->prim_offset + p];
            float e[3][CPG_GB];
            for (int a = 0; a < 3; ++a) for (int i = 0; i < CPG_GB; ++i) e[a][i] = expf(-al * d[a][i] * d[a][i]);
            for (int z = 0; z < CPG_GB; ++z) for (int y = 0; y < CPG_GB; ++y) {
                const float yz = cf * e[1][y] * e[2][z], yz1 = -2.0f * al * yz;
                float* r = R + (z * CPG_GB + y) * CPG_GB;
                float* r1 = R1 + (z * CPG_GB + y) * CPG_GB;
                for (int x = 0; x < CPG_GB; ++x) { r[x] += yz * e[0][x]; r1[x] += yz1 * e[0][x]; }
            }
        }
        for (int ci = 0; ci < s->ncart; ++ci, ++k) {
            const int* ijk = ctx->ao_ijk[s->ao_offset + ci];
            // per axis: x^i, and the derivative's two terms, i x^(i-1) (of R) and x^(i+1) (of R1)
            float u[3][CPG_GB], u0[3][CPG_GB], u1[3][CPG_GB];
            for (int a = 0; a < 3; ++a) for (int i = 0; i < CPG_GB; ++i) {
                const float x = d[a][i], m = ijk[a] > 0 ? (float)cpg_powi(x, ijk[a] - 1) : 0.0f;
                u[a][i]  = ijk[a] > 0 ? m * x : 1.0f;
                u0[a][i] = (float)ijk[a] * m;
                u1[a][i] = u[a][i] * x;
            }
            const float nrm = (float)ctx->ao_nrm[s->ao_offset + ci];
            float* v = V + (size_t)k * CPG_GB3;
            float* g = dV + (size_t)k * CPG_GB3 * 3;
            for (int z = 0; z < CPG_GB; ++z) for (int y = 0; y < CPG_GB; ++y) {
                const int q = (z * CPG_GB + y) * CPG_GB;
                const float yz = nrm * u[1][y] * u[2][z];
                const float y0 = nrm * u0[1][y] * u[2][z], y1 = nrm * u1[1][y] * u[2][z];
                const float z0 = nrm * u[1][y] * u0[2][z], z1 = nrm * u[1][y] * u1[2][z];
                for (int x = 0; x < CPG_GB; ++x) {
                    const float r = R[q + x], r1 = R1[q + x];
                    v[q + x] = yz * u[0][x] * r;
                    g[q + x] = yz * (u0[0][x] * r + u1[0][x] * r1);
                    g[CPG_GB3 + q + x] = u[0][x] * (y0 * r + y1 * r1);
                    g[2 * CPG_GB3 + q + x] = u[0][x] * (z0 * r + z1 * r1);
                }
            }
        }
    }
    // what is next to nothing as 0: the products of two such are denormal, and those take a CPU far longer than the rest
    const float tiny = 1.0e-18f;
    for (size_t i = 0; i < (size_t)n * n; ++i) D[i] = fabs(Dd[i]) < tiny ? 0.0f : (float)Dd[i];
    for (size_t i = 0; i < (size_t)n * CPG_GB3; ++i) V[i] = fabsf(V[i]) < tiny ? 0.0f : V[i];
    cpg_gemm_f32(D, V, X, n, CPG_GB3, Q);
    float sum[4][CPG_GB3];
    md_memset(sum, 0, sizeof(sum));
    for (int i = 0; i < n; ++i) {
        const float* x = X + (size_t)i * CPG_GB3;
        const float* v = V + (size_t)i * CPG_GB3;
        const float* g = dV + (size_t)i * CPG_GB3 * 3;
        for (int a = 0; a < 3; ++a) for (int p = 0; p < CPG_GB3; ++p) sum[a][p] += g[a * CPG_GB3 + p] * x[p];
        for (int p = 0; p < CPG_GB3; ++p) sum[3][p] += v[p] * x[p];
    }
    for (int p = 0; p < CPG_GB3; ++p) {
        for (int a = 0; a < 3; ++a) out[p][a] = 2.0f * sum[a][p];
        out[p][3] = sum[3][p];
    }
}

// The zeros of the gradient over a cube o + e [0, 1]^3, linear in each of its six tetrahedra between the values g at its
// corners: at most one in each. Returns their number.
static int cpg_grid_zeros(const double g[8][3], const double o[3], double e, cpg_zero_t out[6]) {
    static const int perm[6][3] = { {0, 1, 2}, {1, 2, 0}, {2, 0, 1}, {0, 2, 1}, {2, 1, 0}, {1, 0, 2} };     // the first three even
    for (int k = 0; k < 3; ++k) {
        int np = 0;
        for (int c = 0; c < 8; ++c) np += g[c][k] > 0.0;
        if (np == 0 || np == 8) return 0;
    }
    int n = 0;
    for (int t = 0; t < 6; ++t) {
        const int v[4] = { 0, 1 << perm[t][0], (1 << perm[t][0]) | (1 << perm[t][1]), 7 };
        const double* p[4] = { g[v[0]], g[v[1]], g[v[2]], g[v[3]] };
        // the barycentric coordinates of 0 among the four gradients; their sum before the division has the sign of the
        // Jacobian's determinant times the tetrahedron's orientation
        double l[4], sum = 0.0;
        for (int i = 0; i < 4; ++i) {
            const double* a = p[(i + 1) & 3], *b = p[(i + 2) & 3], *c = p[(i + 3) & 3];
            l[i] = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
            if (i & 1) l[i] = -l[i];
            sum += l[i];
        }
        if (sum == 0.0) continue;
        bool in = true;
        for (int i = 0; i < 4; ++i) { l[i] /= sum; in &= l[i] >= 0.0; }
        if (!in) continue;
        cpg_zero_t* z = &out[n++];
        for (int k = 0; k < 3; ++k) {
            double u = 0.0;
            for (int i = 0; i < 4; ++i) u += l[i] * ((v[i] >> k) & 1);
            z->x[k] = o[k] + e * u;
        }
        z->rho = 0.0;
        z->index = (sum > 0.0) == (t < 3) ? -1 : 1;
    }
    return n;
}

// True where no component of the gradient keeps its sign over the corners by more than margin of its range there
static inline bool cpg_grid_near_zero(const double g[8][3], double margin) {
    for (int k = 0; k < 3; ++k) {
        double lo = g[0][k], hi = g[0][k];
        for (int c = 1; c < 8; ++c) { lo = MD_MIN(lo, g[c][k]); hi = MD_MAX(hi, g[c][k]); }
        const double m = margin * (hi - lo);
        if (lo > m || hi < -m) return false;
    }
    return true;
}

// The interpolant at x: grad rho, optionally its derivatives J[a][b] = d g_a / d x_b, and rho. False where its stencil is
// not all evaluated.
static bool cpg_grid_field(const cpg_grid_t* G, const double x[3], double g[3], double J[3][3], double* rho) {
    double w[3][4], d[3][4];
    int bl[3][4], lc[3][4];
    for (int k = 0; k < 3; ++k) {
        const double t = (x[k] - G->o[k]) / G->s;
        const double c = floor(t), u = t - c;
        if (!(c >= 1.0 && c + 2.0 < (double)G->nb[k] * CPG_GB)) return false;
        for (int i = 0; i < 4; ++i) { const int p = (int)c - 1 + i; bl[k][i] = p / CPG_GB; lc[k][i] = p % CPG_GB; }
        w[k][0] = -u * (u - 1) * (u - 2) / 6;
        w[k][1] = (u + 1) * (u - 1) * (u - 2) / 2;
        w[k][2] = -(u + 1) * u * (u - 2) / 2;
        w[k][3] = (u + 1) * u * (u - 1) / 6;
        d[k][0] = -(3 * u * u - 6 * u + 2) / (6 * G->s);
        d[k][1] = (3 * u * u - 4 * u - 1) / (2 * G->s);
        d[k][2] = -(3 * u * u - 2 * u - 2) / (2 * G->s);
        d[k][3] = (3 * u * u - 1) / (6 * G->s);
    }
    double v[4] = { 0 }, dv[3][3] = { { 0 } };
    for (int z = 0; z < 4; ++z) for (int y = 0; y < 4; ++y) {
        double r[4] = { 0 }, e[3] = { 0 };
        for (int i = 0; i < 4; ++i) {
            const int32_t s = G->slot[cpg_grid_index(G, bl[0][i], bl[1][y], bl[2][z])];
            if (s < 0) return false;
            const float* f = G->f[(size_t)s * CPG_GB3 + (lc[2][z] * CPG_GB + lc[1][y]) * CPG_GB + lc[0][i]];
            for (int k = 0; k < 4; ++k) r[k] += w[0][i] * f[k];
            for (int k = 0; k < 3; ++k) e[k] += d[0][i] * f[k];
        }
        const double yz = w[1][y] * w[2][z], y1 = d[1][y] * w[2][z], z1 = w[1][y] * d[2][z];
        for (int k = 0; k < 4; ++k) v[k] += yz * r[k];
        for (int k = 0; k < 3; ++k) { dv[k][0] += yz * e[k]; dv[k][1] += y1 * r[k]; dv[k][2] += z1 * r[k]; }
    }
    for (int k = 0; k < 3; ++k) g[k] = v[k];
    if (J) md_memcpy(J, dv, sizeof(dv));
    if (rho) *rho = v[3];
    return true;
}

// Step 2 for the cells whose first corner is in evaluated block b: their starts, and the zeros of step 5
static void cpg_grid_seeds(const cpg_grid_t* G, uint32_t b, cpg_grid_worker_t* w, md_allocator_i* heap) {
    // the block with a layer below and two above: the interpolant's stencils. A cell that reaches G->rho_min has its whole
    // stencil evaluated (cpg_run_grid_grow) but at the edge of a lattice made for a few places
    enum { N = CPG_GB + 3, NN = N * N };
    const float* P[N * NN];
    const uint32_t* bc = G->block[b].c;
    for (int z = 0; z < N; ++z) for (int y = 0; y < N; ++y) for (int x = 0; x < N; ++x) {
        const int c[3] = { x - 1, y - 1, z - 1 };
        int n[3], l[3];
        bool in = true;
        for (int k = 0; k < 3; ++k) {
            const int o = c[k] < 0 ? -1 : c[k] >= CPG_GB ? 1 : 0;
            n[k] = (int)bc[k] + o;
            l[k] = c[k] - o * CPG_GB;
            in &= n[k] >= 0 && n[k] < G->nb[k];
        }
        const int32_t s = in ? G->slot[cpg_grid_index(G, n[0], n[1], n[2])] : -1;
        P[z * NN + y * N + x] = s < 0 ? NULL : G->f[(size_t)s * CPG_GB3 + (l[2] * CPG_GB + l[1]) * CPG_GB + l[0]];
    }
    for (int z = 0; z < CPG_GB; ++z) for (int y = 0; y < CPG_GB; ++y) for (int x = 0; x < CPG_GB; ++x) {
        const float* const* c = P + (z + 1) * NN + (y + 1) * N + x + 1;
        double g[8][3], rho = 0.0;
        bool in = true;
        for (int i = 0; i < 8 && in; ++i) {
            const float* v = c[(i >> 2) * NN + ((i >> 1) & 1) * N + (i & 1)];
            in = v != NULL;
            if (!in) break;
            for (int k = 0; k < 3; ++k) g[i][k] = v[k];
            rho = fmax(rho, v[3]);
        }
        if (!in || rho < G->rho_min || !cpg_grid_near_zero(g, CPG_GRID_MARGIN)) continue;
        const float* const* q = c - NN - N - 1;
        for (int i = 0; i < 64 && in; ++i) in = q[(i >> 4) * NN + ((i >> 2) & 3) * N + (i & 3)] != NULL;
        if (!in) continue;
        const int p[3] = { x, y, z };
        double o[3];
        for (int k = 0; k < 3; ++k) o[k] = G->o[k] + G->s * ((double)bc[k] * CPG_GB + p[k]);
        cpg_zero_t zeros[6];
        for (int i = 0, n = cpg_grid_zeros(g, o, G->s, zeros); i < n; ++i) {
            double t[3];
            if (cpg_grid_field(G, zeros[i].x, t, NULL, &zeros[i].rho) && zeros[i].rho >= G->rho_min) md_array_push(w->zeros, zeros[i], heap);
        }
        // the interpolant at the corners of the cell's 2^3 parts: 4 points to 3 an axis at a time
        static const double W[3][4] = { { 0, 1, 0, 0 }, { -0.0625, 0.5625, 0.5625, -0.0625 }, { 0, 0, 1, 0 } };
        double A[4][4][3][3], B[4][3][3][3], C[3][3][3][3];     // [z][y][x][component]
        for (int k2 = 0; k2 < 4; ++k2) for (int k1 = 0; k1 < 4; ++k1) for (int i = 0; i < 3; ++i) for (int k = 0; k < 3; ++k) {
            double t = 0.0;
            for (int m = 0; m < 4; ++m) t += W[i][m] * q[k2 * NN + k1 * N + m][k];
            A[k2][k1][i][k] = t;
        }
        for (int k2 = 0; k2 < 4; ++k2) for (int j = 0; j < 3; ++j) for (int i = 0; i < 3; ++i) for (int k = 0; k < 3; ++k) {
            double t = 0.0;
            for (int m = 0; m < 4; ++m) t += W[j][m] * A[k2][m][i][k];
            B[k2][j][i][k] = t;
        }
        for (int l = 0; l < 3; ++l) for (int j = 0; j < 3; ++j) for (int i = 0; i < 3; ++i) for (int k = 0; k < 3; ++k) {
            double t = 0.0;
            for (int m = 0; m < 4; ++m) t += W[l][m] * B[m][j][i][k];
            C[l][j][i][k] = t;
        }
        const double e = 0.5 * G->s;
        for (int s = 0; s < 8; ++s) {
            const int r[3] = { s & 1, (s >> 1) & 1, s >> 2 };
            double os[3], gs[8][3];
            for (int k = 0; k < 3; ++k) os[k] = o[k] + e * r[k];
            for (int i = 0; i < 8; ++i) md_memcpy(gs[i], C[r[2] + (i >> 2)][r[1] + ((i >> 1) & 1)][r[0] + (i & 1)], sizeof(gs[i]));
            const int n = cpg_grid_zeros(gs, os, e, zeros);
            for (int i = 0; i < n; ++i) {
                cpg_vec3_t m = { { zeros[i].x[0], zeros[i].x[1], zeros[i].x[2] } };
                md_array_push(w->seeds, m, heap);
            }
            if (n == 0 && cpg_grid_near_zero(gs, CPG_GRID_MARGIN_SUB)) {
                cpg_vec3_t m = { { os[0] + 0.5 * e, os[1] + 0.5 * e, os[2] + 0.5 * e } };
                md_array_push(w->seeds, m, heap);
            }
        }
    }
}

// Newton's step -H^-1 g of a symmetric H, with its eigenvalues and vectors; its length, or -1 where H is singular
static double cpg_newton_step(double H[3][3], const double g[3], double val[3], double vec[3][3], double dx[3]) {
    double Y[3][3], n2 = 0.0;
    cpg_eigen_sym3(val, vec, H);
    if (!cpg_inverse_sym3(Y, val, vec)) return -1.0;
    for (int i = 0; i < 3; ++i) { dx[i] = -(Y[i][0] * g[0] + Y[i][1] * g[1] + Y[i][2] * g[2]); n2 += dx[i] * dx[i]; }
    return sqrt(n2);
}

// Whether the model g + H d has its zero within dist of 0 along every axis of H, a soft one (its eigenvalue a small part of
// the largest) with some curvature allowed it
static bool cpg_near_zero(const double val[3], double vec[3][3], const double g[3], double dist) {
    const double lmax = fmax(fabs(val[0]), fmax(fabs(val[1]), fabs(val[2])));
    for (int i = 0; i < 3; ++i) {
        const double gi = vec[0][i] * g[0] + vec[1][i] * g[1] + vec[2][i] * g[2];
        if (fabs(gi) > dist * fmax(fabs(val[i]), 0.05 * lmax)) return false;
    }
    return true;
}

// Step 3 for a start
static void cpg_grid_candidate(const cpg_grid_t* G, const double x0[3], cpg_cand_t* out) {
    out->ok = false;
    const double cap = 0.5 * G->s;
    double x[3], best[3], g[3], J[3][3], val[3], vec[3][3], dx[3], gmin = DBL_MAX;
    md_memcpy(x, x0, sizeof(x));
    md_memcpy(best, x0, sizeof(x));
    bool converged = false;
    for (int it = 0; it < 24 && !converged; ++it) {
        if (!cpg_grid_field(G, x, g, J, NULL)) break;
        const double gn = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        if (gn < gmin) { gmin = gn; md_memcpy(best, x, sizeof(x)); }
        for (int a = 0; a < 3; ++a) for (int b = 0; b < a; ++b) J[a][b] = J[b][a] = 0.5 * (J[a][b] + J[b][a]);
        const double n = cpg_newton_step(J, g, val, vec, dx);
        if (n < 0.0) break;
        for (int k = 0; k < 3; ++k) x[k] += dx[k] * (n > cap ? cap / n : 1.0);
        converged = n < 1e-4;
        if (cpg_dist2(x, x0) > 6.25 * G->s * G->s) break;
    }
    if (!converged) md_memcpy(x, best, sizeof(x));
    const int32_t a = cpg_bins_near(G, &G->atoms, G->atom, sizeof(cpg_vec3_t), x, CPG_GRID_CORE, NULL, 0.0);
    if (a >= 0) {
        if (cpg_dist2(x, G->atom[a].x) < G->core[a] * G->core[a]) return;
    }
    if (!cpg_grid_field(G, x, g, J, NULL)) return;
    for (int i = 0; i < 3; ++i) for (int b = 0; b < i; ++b) J[i][b] = J[b][i] = 0.5 * (J[i][b] + J[b][i]);
    cpg_eigen_sym3(val, vec, J);
    const double lmax = fmax(fabs(val[0]), fmax(fabs(val[1]), fabs(val[2])));
    // the smallest gradient on the way: kept if a zero is near by the model (a pair of CPs which the interpolant does not
    // have, a hair's breadth above 0)
    if (!converged && !cpg_near_zero(val, vec, g, CPG_GRID_NEAR * G->s)) return;
    int m = 0;
    for (int i = 1; i < 3; ++i) if (fabs(val[i]) < fabs(val[m])) m = i;
    out->soft = fabs(val[m]) < 0.05 * lmax;
    for (int k = 0; k < 3; ++k) { out->x[k] = x[k]; out->dir[k] = vec[k][m]; }
    out->ok = true;
}

// Step 4 for a group of starts near each other: Newton on the density in double, all of them at once over one local block
// of D; with the lattice's few AOs until the steps are short, then the separatrices' (radius_trace), of which what is left out
// moves a CP by some 1e-8 Bohr over its softest eigenvalue in a.u. Of starts which meet on the way one goes on. near: a
// start is dropped where the density's own model at it has no zero within that distance along one of its axes (most of the
// interpolant's inventions: one evaluation each).
static void cpg_polish(const cpg_ctx_t* ctx, cpg_scratch_t* sc, cpg_grid_worker_t* w, const cpg_grid_t* G, const cpg_vec3_t* x0, int m, double cap, double near,
                       cpg_cp_t* out, double* rho0) {
    MD_ASSERT(m <= CPG_PM);
    const double margin = 0.15, away = near < 0.5 ? 2.0 * near : 1.0;
    double x[CPG_PM][3];
    int live[CPG_PM], num = m;
    bool gone[CPG_PM] = { false };
    for (int i = 0; i < m; ++i) {
        md_memcpy(x[i], x0[i].x, sizeof(x[i]));
        out[i].type = 0;
        rho0[i] = -1.0;
        live[i] = i;
    }
    for (int fine = 0; fine < 2; ++fine) {
        const int max_steps = fine ? 6 : 9;
        const double end = fine ? 1e-6 : 1e-2;      // the last step's length: the next would be of its square
        int arrived[CPG_PM], num_arrived = 0;
        for (int it = 0; it < max_steps && num > 0;) {
            // the points' box, its AOs and their block of D: until a point leaves it
            double c[3], h = 0.0, *D;
            for (int k = 0; k < 3; ++k) {
                double lo = DBL_MAX, hi = -DBL_MAX;
                for (int t = 0; t < num; ++t) { lo = fmin(lo, x[live[t]][k]); hi = fmax(hi, x[live[t]][k]); }
                c[k] = 0.5 * (lo + hi);
                h = fmax(h, 0.5 * (hi - lo) + margin);
            }
            int ns = 0;
            const int n = cpg_grid_local(ctx, sc, w, G, c, h, fine != 0, &ns, &D);
            bool inside = true;
            for (; it < max_steps && num > 0 && inside; ++it) {
                // V: per AO and point its value, gradient and second derivatives; Q its first four, X = D Q
                const int cols = MD_ALIGN_TO(4 * num, 8);
                double* V = (double*)cpg_grid_buf(&w->buf[CPG_BUF_V], sizeof(double) * 10 * (size_t)num * MD_MAX(n, 1));
                double* Q = (double*)cpg_grid_buf(&w->buf[CPG_BUF_Q], sizeof(double) * (size_t)cols * MD_MAX(n, 1));
                double* X = (double*)cpg_grid_buf(&w->buf[CPG_BUF_X], sizeof(double) * (size_t)cols * MD_MAX(n, 1));
                for (int t = 0; t < num; ++t) {
                    int k = 0;
                    for (int s = 0; s < ns; ++s) {
                        const cpg_shell_t* sh = &ctx->shell[sc->shells[s]];
                        cpg_shell_eval(ctx, sh, x[live[t]], 2, V + ((size_t)k * num + t) * 10, 10 * num);
                        k += sh->ncart;
                    }
                }
                for (int i = 0; i < n; ++i) for (int q = 0; q < cols; ++q) {
                    Q[(size_t)i * cols + q] = q < 4 * num ? V[((size_t)i * num + q / 4) * 10 + q % 4] : 0.0;
                }
                cpg_gemm_f64(D, Q, X, n, cols);
                w->points += (uint64_t)num;
                int keep = 0;
                for (int t = 0; t < num; ++t) {
                    const int id = live[t];
                    double rho = 0.0, g[3] = { 0 }, H[3][3] = { { 0 } }, val[3], vec[3][3], dx[3];
                    for (int i = 0; i < n; ++i) {
                        const double* v = V + ((size_t)i * num + t) * 10;
                        const double* d = X + (size_t)i * cols + 4 * t;
                        rho += v[0] * d[0];
                        for (int a = 0; a < 3; ++a) {
                            g[a] += 2.0 * v[1 + a] * d[0];
                            for (int b = a; b < 3; ++b) H[a][b] += 2.0 * (v[M2(a, b)] * d[0] + v[1 + a] * d[1 + b]);
                        }
                    }
                    for (int a = 0; a < 3; ++a) for (int b = 0; b < a; ++b) H[a][b] = H[b][a];
                    const bool first = rho0[id] < 0.0;
                    if (first) rho0[id] = rho;
                    gone[id] = true;            // unless it goes on, or has arrived
                    if (rho < 0.1 * ctx->eps) continue;
                    const double step = cpg_newton_step(H, g, val, vec, dx);
                    if (step < 0.0 || (first && !cpg_near_zero(val, vec, g, near))) continue;
                    for (int k = 0; k < 3; ++k) x[id][k] += dx[k] * (step > cap ? cap / step : 1.0);
                    if (cpg_dist2(x[id], x0[id].x) > away * away) continue;
                    bool met = false;
                    for (int o = 0; o < m && !met; ++o) {
                        met = o != id && !gone[o] && fabs(x[id][0] - x[o][0]) < 1e-3 && fabs(x[id][1] - x[o][1]) < 1e-3 && fabs(x[id][2] - x[o][2]) < 1e-3;
                    }
                    if (met) continue;
                    gone[id] = false;
                    if (step < end) {
                        arrived[num_arrived++] = id;
                        if (!fine) continue;
                        cpg_cp_t* cp = &out[id];        // rho and the Hessian of the point before this step: the CP's
                        md_memcpy(cp->x, x[id], sizeof(cp->x));
                        cp->rho = rho;
                        md_memcpy(cp->ev, val, sizeof(cp->ev));
                        md_memcpy(cp->evec, vec, sizeof(cp->evec));
                        cp->h = 0.0;
                        cp->type = cpg_classify(val);
                        continue;
                    }
                    for (int k = 0; k < 3; ++k) inside &= fabs(x[id][k] - c[k]) <= h;
                    live[keep++] = id;
                }
                num = keep;
            }
        }
        num = num_arrived;
        md_memcpy(live, arrived, sizeof(int) * (size_t)num);
    }
}

// The CP a path from saddle cp ends in, on the interpolant: up from a bond critical point to a maximum (sign 1), down from
// a ring critical point to a minimum (-1), along the axis dir of the only eigenvalue of its sign; -1: none. The lattice does
// not resolve the density at a heavier nucleus: a path up ends where one is close ahead of it.
static int cpg_grid_trace(const cpg_grid_t* G, const cpg_cp_t* cp, const double dir[3], double sign, double eps, uint64_t* evals) {
    const bool up = sign > 0.0;
    const cpg_bins_t* bins = up ? &G->maxima : &G->minima;
    if (up && cp->rho >= 0.05) {
        // a bond: the atom straight ahead by the CP's own direction, which is in double
        const int hit = cpg_bins_near(G, bins, G->cps, sizeof(cpg_cp_t), cp->x, 2.2, dir, 0.97);
        if (hit >= 0) return hit;
    }
    // off the CP by enough that the gradient is that of the density and not of the interpolant's error: further, the softer
    const double h = 0.1, start = MD_CLAMP(1e-4 / fmax(fabs(cp->ev[up ? 2 : 0]), 1e-12), 0.1, 0.3);
    double x[3];
    for (int k = 0; k < 3; ++k) x[k] = cp->x[k] + start * dir[k];
    for (int it = 0; it < 400; ++it) {
        double u[3], y[3], rho;
        for (int half = 0; half < 2; ++half) {      // the midpoint rule
            const double* p = half ? y : x;
            double g[3];
            (*evals)++;
            if (!cpg_grid_field(G, p, g, NULL, &rho) || rho < eps) return -1;
            const double n = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
            for (int k = 0; k < 3; ++k) u[k] = n > 0.0 ? sign * g[k] / n : 0.0;
            // the path leaves along dir: what turns it back at once is the interpolant, near the nucleus it comes from
            if (it < 8 && u[0] * dir[0] + u[1] * dir[1] + u[2] * dir[2] < 0.2) md_memcpy(u, dir, sizeof(u));
            if (half == 0) {
                int hit = cpg_bins_near(G, bins, G->cps, sizeof(cpg_cp_t), x, 0.3, NULL, 0.0);
                if (hit < 0 && up) {
                    hit = cpg_bins_near(G, bins, G->cps, sizeof(cpg_cp_t), x, 1.2, u, 0.9);
                    if (hit >= 0 && G->cps[hit].rho < CPG_GRID_CORE_RHO) hit = -1;
                }
                if (hit >= 0) return hit;
                for (int k = 0; k < 3; ++k) y[k] = x[k] + 0.5 * h * u[k];
            }
        }
        for (int k = 0; k < 3; ++k) x[k] += h * u[k];
    }
    return cpg_bins_near(G, bins, G->cps, sizeof(cpg_cp_t), x, 0.6, NULL, 0.0);     // it goes to and fro about the interpolant's own
}

// ----------------------------------------------------------------------------------------------- workers

enum { CPG_DISCARD = 0, CPG_SPLIT = 1, CPG_UNRESOLVED = 2, CPG_ROOT = 3 };
#define CPG_KIND(k)            ((k) & 0xFF)
#define CPG_DISCARD_CHILDREN   (CPG_DISCARD | (1 << 16))   // split, but every child is excluded (bit 16: for the statistics)

typedef struct cpg_rootrec_t {
    size_t   box;
    cpg_cp_t cp;
} cpg_rootrec_t;

typedef struct cpg_polish_t {
    int      r;                         // cpg_polish_root's result
    cpg_cp_t cp;
} cpg_polish_t;

// desc->progress. Written by one thread at a time (cpg_run_progress_add holds a lock in a loop), so it never goes
// back. The run gives each part of the search (setup, sweep, polish, separatrices) a span of [0, 1] ending where
// the next part begins; a part maps its own fraction onto what is left of its span.
typedef struct cpg_progress_t {
    volatile float* out;
    float  last;                        // the value last written
    double lo, hi;
} cpg_progress_t;

#define CPG_PROGRESS_SETUP   0.02
#define CPG_PROGRESS_GPU     0.82       // the GPU sweep; its polish to 0.83, the cubes it escalates to 0.85
#define CPG_PROGRESS_POLISH  0.83
#define CPG_PROGRESS_SWEEP   0.85
#define CPG_PROGRESS_SEPARATRICES 0.99  // on a protein 10-20% of the time, on a small molecule next to none

static void cpg_progress_begin(cpg_progress_t* p, double hi) {
    p->lo = p->last;
    p->hi = MD_MAX(hi, p->lo);
}

static void cpg_progress_set(cpg_progress_t* p, double f) {
    if (!p || !p->out) return;
    f = f > 0.0 ? MD_MIN(f, 1.0) : 0.0;
    const float v = (float)(p->lo + (p->hi - p->lo) * f);
    if (v > p->last) {
        p->last = v;
        *p->out = v;
    }
}

// The mean number of cubes the sweep evaluates for a cube of half-width 2^-k Bohr, itself included (its
// subtree), k = 0..9: measured with the CPU sweep on four molecules of 3 to 26 atoms at rho_min 1e-3 to
// 1e-5. It varies by up to a factor 2 between them at k <= 3 and by 10-20% below, where the refinement
// is that around the nuclei, much the same for every atom; a cube twice as large stands for about 3.5
// times as many. Only the progress estimate uses it: a sweep's fraction is the cubes evaluated over
// those plus the subtrees of the cubes yet to come, the cube count standing for time (on the CPU within
// 25% per cube from level to level).
static double cpg_subtree_size(double h) {
    static const double s[10] = { 80.0, 23.0, 4.6, 2.7, 2.9, 1.37, 1.65, 1.08, 1.15, 1.0 };
    const long k = lround(-log2(h));
    return k < 0 ? s[0] * pow(3.5, (double)-k) : k > 9 ? 1.0 : s[k];
}

// What a loop of the run uses on one thread: one per thread_idx of the executor (md_executor.h), its scratch and
// its counts its own, the rest the same in all of them.
enum { CPG_JOB_SWEEP, CPG_JOB_SEPARATRICES, CPG_JOB_POLISH, CPG_JOB_GRID_EVAL, CPG_JOB_GRID_SEEDS, CPG_JOB_GRID_CANDIDATES, CPG_JOB_GRID_POLISH };

typedef struct cpg_worker_t {
    const cpg_ctx_t* ctx;
    cpg_scratch_t sc;
    int job;                            // CPG_JOB_
    volatile int32_t* cancel;
    // sweep
    const cpg_box_t* boxes;
    size_t nboxes;
    uint32_t* kind;                     // one slot per cube, written by exactly one worker
    double h_min;
    md_array(cpg_rootrec_t) roots;      // the certified roots of the cubes this thread took, sorted after the loop
    uint64_t inflated;
    // separatrices: item t traces path traces[t] % 2 of saddle saddles[traces[t] / 2]
    const cpg_cp_t* cps;
    int ncp;
    const int* saddles;
    const int* traces;
    int* ends;                          // two per saddle
    uint64_t sep_evals, sep_aos, sep_block_aos;   // point evaluations of this worker's paths, their local AOs summed, the block's
    uint32_t sep_max_evals, sep_open;   // the most for one path; paths that reached no CP
    double sep_rho_lo, sep_rho_hi;      // the lowest minimum's density and the highest maximum's (cpg_trace)
    // polish
    const cpg_box_t* pboxes;
    cpg_polish_t* pres;
    // grid search
    cpg_grid_t* grid;
    cpg_grid_worker_t gw;
} cpg_worker_t;

// The root of a cube whose 1.5x cube Krawczyk certified (exactly one root there): double Newton from the
// cube centre. Returns 1 if the root belongs to this cube (written to out_cp), 0 if it lies in the 1.5x cube
// but outside this one (a neighbour's) or below rho_min, -1 if Newton failed or ended outside the 1.5x cube.
// The certificate proves convergence of the simplified iteration with Y fixed, not of this full Newton; one
// that ends outside the 1.5x cube has not found the certified root, and discarding the cube would lose it,
// so it stays undecided (split, or escalated by the GPU sweep).
static int cpg_polish_root(const cpg_ctx_t* ctx, cpg_scratch_t* sc, const cpg_box_t* box, cpg_cp_t* out_cp) {
    cpg_cp_t cp = {0};
    md_memcpy(cp.x, box->c, sizeof(cp.x));
    if (!cpg_newton(ctx, sc, cp.x, &cp.rho, cp.ev, cp.evec)) return -1;
    // Ownership is decided on the ROOT, not per cube: a CP on a shared face or corner (common by
    // symmetry, e.g. a ring CP at the origin) is polished by several cubes whose Newton results differ in
    // the last bits, so a half-open test per cube can reject it everywhere. Accept it in the closed cube
    // plus a tolerance and deduplicate afterwards. The Krawczyk certificate makes the root unique in the
    // 1.5x cube, so a duplicate can only be the same CP.
    const double tol = 1e-9, hk = 1.5 * box->h;
    bool inside = true, certified = true;
    for (int k = 0; k < 3; ++k) {
        inside &= (cp.x[k] >= box->c[k] - box->h - tol) && (cp.x[k] <= box->c[k] + box->h + tol);
        certified &= (cp.x[k] >= box->c[k] - hk - tol) && (cp.x[k] <= box->c[k] + hk + tol);
    }
    if (!certified) return -1;
    if (!inside || cp.rho < ctx->eps) return 0;
    cp.h = box->h;
    cp.type = cpg_classify(cp.ev);
    *out_cp = cp;
    return 1;
}

// Newton distance: no zero of grad rho in the cube c +- h if the model puts every zero outside it. A zero
// c + d in the cube solves A d = -(g + e), |e_j| <= quadT_j + r_j (the quadratic term and the remainder over the
// cube; r holds the screened shells' gradient tail). With Y ~ A^-1 and R = I - Y A, ||R||_inf < 1 makes A
// invertible with ||A^-1 - Y||_inf <= zeta = ||Y||_inf ||R||_inf / (1 - ||R||_inf), so with m = -Y g,
// |d_i - m_i| <= zeta max_j |g_j| + sum_j (|Y_ij| + zeta) (quadT_j + r_j). If |m_i| exceeds h by more than that
// for some i, the cube holds no zero. It decides cubes near a soft direction of a near-degenerate CP, which
// the axes' exclusion cannot, without the eigendecomposition its earlier form took.
static bool cpg_newton_dist(const cpg_eval_t* ev, double Y[3][3], double h) {
    double nR = 0.0, nY = 0.0;
    for (int i = 0; i < 3; ++i) {
        double sr = 0.0, sy = 0.0;
        for (int j = 0; j < 3; ++j) {
            double r = i == j ? 1.0 : 0.0;
            for (int k = 0; k < 3; ++k) r -= Y[i][k] * ev->A[k][j];
            sr += fabs(r);
            sy += fabs(Y[i][j]);
        }
        nR = fmax(nR, sr);
        nY = fmax(nY, sy);
    }
    if (!(nR < 0.9)) return false;
    const double zeta = nY * nR / (1.0 - nR);
    const double gmax = fmax(fabs(ev->g[0]), fmax(fabs(ev->g[1]), fabs(ev->g[2])));
    for (int i = 0; i < 3; ++i) {
        double m = 0.0, rad = zeta * gmax;
        for (int j = 0; j < 3; ++j) {
            m -= Y[i][j] * ev->g[j];
            rad += (fabs(Y[i][j]) + zeta) * (ev->quadT[j] + ev->r[j]);
        }
        if (fabs(m) - rad > h) return true;
    }
    return false;
}

// Children of a cube that splits which the cube's own expansion already excludes: g + A d + 1/2 T[d,d]
// re-centred at the child's centre, the quadratic term over the child, and the cube's remainder bound,
// which holds on all of the cube; then the cube's exclusion tests (cpg_exclude, cpg_newton_dist). Returns
// the mask of the children that still need an evaluation (bit s: child s, + side in x if s & 1, y if s & 2,
// z if s & 4).
static uint32_t cpg_child_mask(const cpg_eval_t* P, double h) {
    const double hc = 0.5 * h;
    uint32_t mask = 0;
    for (int s = 0; s < 8; ++s) {
        const double d[3] = { (s & 1) ? hc : -hc, (s & 2) ? hc : -hc, (s & 4) ? hc : -hc };
        cpg_eval_t C;
        md_memset(&C, 0, sizeof(C));
        for (int i = 0; i < 3; ++i) {
            double gi = P->g[i];
            for (int j = 0; j < 3; ++j) {
                gi += P->A[i][j] * d[j];
                for (int l = 0; l < 3; ++l) gi += 0.5 * P->T[i][j][l] * d[j] * d[l];
            }
            C.g[i] = gi;
            for (int j = 0; j < 3; ++j) {
                double a = P->A[i][j];
                for (int l = 0; l < 3; ++l) a += P->T[i][j][l] * d[l];
                C.A[i][j] = a;
            }
            C.quadT[i] = 0.25 * P->quadT[i];      // 1/2 sum |T| hc^2
            C.r[i] = P->r[i];
        }
        md_memcpy(C.T, P->T, sizeof(C.T));           // a quadratic re-centred: the same T (the exact quadratic test uses it)
        if (cpg_exclude(&C, hc)) continue;
        double Y[3][3];
        if (cpg_inverse3(Y, C.A) && cpg_newton_dist(&C, Y, hc)) continue;
        mask |= 1u << s;
    }
    return mask;
}

// Decides one cube. Writes the polished root when the result is CPG_ROOT. A split comes with the mask of
// the children to evaluate in bits 8..15 (cpg_child_mask); a split with no child left is a discard.
static int cpg_process_box(cpg_worker_t* w, const cpg_box_t* box, cpg_cp_t* out_cp) {
    const cpg_ctx_t* ctx = w->ctx;
    cpg_eval_t ev;
    cpg_box_eval(ctx, &w->sc, box->c, box->h, &ev);
    if (ev.rho_up < ctx->eps) return CPG_DISCARD;
    if (cpg_exclude(&ev, box->h)) return CPG_DISCARD;
    double Y[3][3];
    if (cpg_inverse3(Y, ev.A)) {
        if (cpg_newton_dist(&ev, Y, box->h)) return CPG_DISCARD;
        w->inflated++;
        const int kr = cpg_krawczyk(ev.g, Y, ev.A, ev.dH, 1.5 * box->h, ev.tg);
        if (kr == -1) return CPG_DISCARD;
        if (kr == 1) {
            const int r = cpg_polish_root(ctx, &w->sc, box, out_cp);
            if (r == 1) return CPG_ROOT;
            if (r == 0) return CPG_DISCARD;
            // Newton did not reach the certified root (should not happen): the cube stays undecided
        }
    }
    if (box->h <= w->h_min) return CPG_UNRESOLVED;
    const uint32_t children = cpg_child_mask(&ev, box->h);
    return children ? (int)(CPG_SPLIT | (children << 8)) : CPG_DISCARD_CHILDREN;
}

// Item i of the loop the worker is set up for, on the calling thread. Returns the units of progress it was: cubes
// for the sweep, items for the others; 0 when it was cancelled before it began.
static uint32_t cpg_worker_item(cpg_worker_t* w, uint32_t i) {
    if (w->cancel && *w->cancel) return 0;
    switch (w->job) {
    case CPG_JOB_SWEEP: {
        // a chunk of cubes: the result of every cube is independent of which thread computed it
        md_allocator_i* heap = md_get_heap_allocator();
        const size_t beg = (size_t)i * CPG_CHUNK;
        const size_t end = beg + CPG_CHUNK < w->nboxes ? beg + CPG_CHUNK : w->nboxes;
        for (size_t bi = beg; bi < end; ++bi) {
            cpg_rootrec_t rec;
            const int k = cpg_process_box(w, &w->boxes[bi], &rec.cp);
            w->kind[bi] = (uint32_t)k;
            if (CPG_KIND(k) == CPG_ROOT) { rec.box = bi; md_array_push(w->roots, rec, heap); }
        }
        return (uint32_t)(end - beg);
    }
    case CPG_JOB_SEPARATRICES: {
        const int t = (int)i;
        const int s = w->traces[t] / 2, e = w->traces[t] % 2;
        const cpg_cp_t* cp = &w->cps[w->saddles[s]];
        const bool bcp = cp->type == MD_TOPO_SPLIT_SADDLE;
        const int col = bcp ? 2 : 0;                    // the unique eigen-direction
        const double sign = bcp ? 1.0 : -1.0;           // ascend to maxima / descend to minima
        const int target = bcp ? MD_TOPO_MAXIMUM : MD_TOPO_MINIMUM;
        double dir[3];
        for (int k = 0; k < 3; ++k) dir[k] = (e ? -1.0 : 1.0) * cp->evec[k][col];
        if (w->grid) {
            uint64_t ne = 0;
            w->ends[2 * s + e] = cpg_grid_trace(w->grid, cp, dir, sign, w->ctx->eps, &ne);
            w->sep_evals += ne;
            w->sep_max_evals = MD_MAX(w->sep_max_evals, (uint32_t)ne);
            if (w->ends[2 * s + e] < 0) w->sep_open++;
            return 1;
        }
        const uint64_t e0 = w->sc.trace_evals, a0 = w->sc.trace_aos, b0 = w->sc.trace_block_aos;
        w->ends[2 * s + e] = cpg_trace(w->ctx, &w->sc, cp->x, dir, sign, w->cps, w->ncp, target, bcp ? w->sep_rho_hi : w->sep_rho_lo);
        const uint64_t ne = w->sc.trace_evals - e0;
        w->sep_evals += ne;
        w->sep_aos += w->sc.trace_aos - a0;
        w->sep_block_aos += w->sc.trace_block_aos - b0;
        if (ne > w->sep_max_evals) w->sep_max_evals = (uint32_t)MD_MIN(ne, UINT32_MAX);
        if (w->ends[2 * s + e] < 0) w->sep_open++;
        return 1;
    }
    case CPG_JOB_POLISH:
        w->pres[i].r = cpg_polish_root(w->ctx, &w->sc, &w->pboxes[i], &w->pres[i].cp);
        return 1;
    case CPG_JOB_GRID_EVAL: {
        cpg_grid_t* G = w->grid;
        const size_t b = G->first + i;
        cpg_grid_eval(w->ctx, &w->sc, &w->gw, G, G->block[b].c, G->f + b * CPG_GB3);
        return 1;
    }
    case CPG_JOB_GRID_SEEDS:
        cpg_grid_seeds(w->grid, i, &w->gw, md_get_heap_allocator());
        return 1;
    case CPG_JOB_GRID_CANDIDATES: {
        cpg_grid_t* G = w->grid;
        const size_t beg = (size_t)i * CPG_CHUNK, end = MD_MIN(beg + CPG_CHUNK, md_array_size(G->seeds));
        for (size_t c = beg; c < end; ++c) cpg_grid_candidate(G, G->seeds[c].x, &G->cands[c]);
        return 1;
    }
    case CPG_JOB_GRID_POLISH: {
        cpg_grid_t* G = w->grid;
        const uint32_t beg = G->group[i];
        cpg_polish(w->ctx, &w->sc, &w->gw, G, G->starts + beg, (int)(G->group[i + 1] - beg), 0.5 * CPG_GRID_SPACING, G->near, G->polished + beg, G->rho_start + beg);
        return 1;
    }
    default:
        MD_ASSERT(false);
        return 1;
    }
}

static int cpg_rootrec_cmp(const void* pa, const void* pb) {
    const cpg_rootrec_t* a = (const cpg_rootrec_t*)pa;
    const cpg_rootrec_t* b = (const cpg_rootrec_t*)pb;
    return a->box < b->box ? -1 : (a->box > b->box ? 1 : 0);
}

static void cpg_scratch_alloc(cpg_scratch_t* sc, int N, int nshell, md_allocator_i* heap) {
    sc->L      = (int*)md_alloc(heap, sizeof(int) * N);
    sc->TL     = (uint32_t*)md_alloc(heap, sizeof(uint32_t) * N);
    sc->drow   = (double*)md_alloc(heap, sizeof(double) * CPG_DROWS * N);
    sc->shells = (int*)md_alloc(heap, sizeof(int) * (nshell + 1));
    sc->V      = (double*)md_alloc(heap, sizeof(double) * N * CPG_NV);
    sc->Dv     = (double*)md_alloc(heap, sizeof(double) * N * CPG_NDV);
    sc->E      = (double*)md_alloc(heap, sizeof(double) * N * 16);
    sc->Q      = (double*)md_alloc(heap, sizeof(double) * N * 8);
    sc->tc_L      = (int*)md_alloc(heap, sizeof(int) * N);
    sc->tc_shells = (int*)md_alloc(heap, sizeof(int) * (nshell + 1));
    sc->tc_B      = NULL;
    sc->tc_cap    = 0;
    sc->tc_valid  = false;
}

static void cpg_scratch_free(cpg_scratch_t* sc, int N, int nshell, md_allocator_i* heap) {
    if (sc->tc_B) md_free(heap, sc->tc_B, sizeof(double) * sc->tc_cap);
    md_free(heap, sc->tc_shells, sizeof(int) * (nshell + 1));
    md_free(heap, sc->tc_L, sizeof(int) * N);
    md_free(heap, sc->Q,  sizeof(double) * N * 8);
    md_free(heap, sc->E,  sizeof(double) * N * 16);
    md_free(heap, sc->Dv, sizeof(double) * N * CPG_NDV);
    md_free(heap, sc->V,  sizeof(double) * N * CPG_NV);
    md_free(heap, sc->shells, sizeof(int) * (nshell + 1));
    md_free(heap, sc->drow, sizeof(double) * CPG_DROWS * N);
    md_free(heap, sc->TL, sizeof(uint32_t) * N);
    md_free(heap, sc->L,  sizeof(int) * N);
}


// ----------------------------------------------------------------------------------------------- driver
// A run is set up once (basis, screening, search domain, root lattice), swept, then finished (order,
// separatrices, clusters, graph). The sweep is either the CPU level loop below or the GPU one
// (md_topo_compute_extremum_graph_gto_gpu), which hands the cubes fp32 cannot decide to the CPU loop.
// Both feed the same root and unresolved lists, so everything after the sweep is shared.

typedef struct cpg_run_t {
    const md_topo_gto_desc_t* desc;
    md_allocator_i*           heap;
    cpg_ctx_t*                ctx;
    cpg_worker_t*             workers;      // one per thread_idx of the executor
    int                       nthreads;     // its number of thread_idx
    md_mutex_t                prog_mutex;   // over prog, while a loop runs
    volatile uint64_t         prog_done;    // the units of the loop under way done: (prog_base + done) / prog_total
    double                    prog_base, prog_total;
    double                    h_min;
    bool                      ok;
    md_array(cpg_cp_t)        cps;
    md_array(cpg_box_t)       cur;
    md_array(cpg_box_t)       nxt;
    md_array(cpg_box_t)       unres;
    md_array(uint32_t)        kind;
    md_array(cpg_rootrec_t)   roots;
    void*                     gpu;          // GPU sweep: its tables, kept for the separatrices (cpg_gpu_keep_t)
    cpg_grid_t*               grid;         // grid search: its lattice, kept for them
#if MD_ENABLE_GPU
    md_gto_gpu_dmat_t         gpu_dmat;     // GPU sweep: the density's tiles on the device, the caller's (desc->gpu_dmat) or own
    md_gpu_stream_t           gpu_dmat_own; // the stream the run's own were made on (destroyed with the run), NULL: the caller's
    md_gpu_stream_t           grid_stream;  // grid search: where the lattice is evaluated, NULL: on the CPU
#endif
    cpg_progress_t            prog;
    md_topo_gto_info_t        info;
} cpg_run_t;

// A piece of the loop under way, on one of the executor's threads: the worker of its thread_idx
static void cpg_run_piece(void* arg, uint32_t beg, uint32_t end, uint32_t thread_idx) {
    cpg_run_t* R = (cpg_run_t*)arg;
    MD_ASSERT((int)thread_idx < R->nthreads);
    cpg_worker_t* w = &R->workers[thread_idx];
    for (uint32_t i = beg; i < end; ++i) {
        const uint32_t units = cpg_worker_item(w, i);
        if (!units) return;     // cancelled
        const uint64_t done = md_atomic_fetch_add64(&R->prog_done, units) + units;
        // whoever gets the lock: a count missed now is in the next one
        if (R->prog.out && md_mutex_try_lock(&R->prog_mutex)) {
            cpg_progress_set(&R->prog, (R->prog_base + (double)done) / R->prog_total);
            md_mutex_unlock(&R->prog_mutex);
        }
    }
}

// Items [0, count) of the job the workers are set up for, over the executor. Progress from base to total (in the
// units cpg_worker_item counts).
static void cpg_run_loop(cpg_run_t* R, uint32_t count, double prog_base, double prog_total) {
    R->prog_done = 0;
    R->prog_base = prog_base;
    R->prog_total = MD_MAX(prog_total, 1.0);
    if (!md_parallel_for(R->desc->executor, count, 1, cpg_run_piece, R)) R->info.cancelled = true;
}

static bool cpg_run_cancelled(cpg_run_t* R) {
    if (R->desc->cancel && *R->desc->cancel) R->info.cancelled = true;
    return R->info.cancelled;
}

// Accepts a polished root unless it is one already accepted (the same CP reached from another cube).
static void cpg_run_accept(cpg_run_t* R, const cpg_cp_t* cp) {
    for (size_t i = 0; i < md_array_size(R->cps); ++i) {
        const double dx = R->cps[i].x[0] - cp->x[0], dy = R->cps[i].x[1] - cp->x[1], dz = R->cps[i].x[2] - cp->x[2];
        if (dx * dx + dy * dy + dz * dz < 1e-16) return;
    }
    md_array_push(R->cps, *cp, R->heap);
}

// Upper bound of rho at distance >= pad from every centre: T^T |D| T, T_i = cpg_tail_ao(i, order 0, pad).
// With M (K x K, |D| summed over the AO keys, the class's AO offset + Cartesian index), over key pairs;
// without, over AO pairs. T: K or N doubles of scratch.
static double cpg_pad_bound(const cpg_ctx_t* ctx, double pad, const double* M, int K, int ncls, const int* cls_rep,
                           const int* cls_key, double* T) {
    double b = 0.0;
    if (M) {
        for (int c = 0; c < ncls; ++c) {
            const cpg_shell_t* sh = &ctx->shell[cls_rep[c]];
            for (int ci = 0; ci < sh->ncart; ++ci) T[cls_key[c] + ci] = cpg_tail_ao(ctx, sh, ci, 0, pad);
        }
        for (int k = 0; k < K; ++k) {
            if (T[k] == 0.0) continue;
            double s = 0.0;
            for (int l = 0; l < K; ++l) s += M[(size_t)k * K + l] * T[l];
            b += T[k] * s;
        }
    } else {
        for (int si = 0; si < ctx->nshell; ++si) {
            const cpg_shell_t* sh = &ctx->shell[si];
            for (int ci = 0; ci < sh->ncart; ++ci) T[sh->ao_offset + ci] = cpg_tail_ao(ctx, sh, ci, 0, pad);
        }
        // over the kept tiles, an off-diagonal one for both orders
        const md_gto_dmat_t* dm = ctx->dm;
        for (uint32_t I = 0; I < dm->nt; ++I) {
            for (uint64_t e = dm->row_ptr[I]; e < dm->row_ptr[I + 1]; ++e) {
                const uint32_t J = dm->cols[e];
                const double* t = dm->tiles + 256 * e;
                double s = 0.0;
                for (uint32_t a = 0; a < 16; ++a) {
                    const int32_t i = dm->perm[16 * I + a];
                    if (i < 0 || T[i] == 0.0) continue;
                    double u = 0.0;
                    for (uint32_t c = 0; c < 16; ++c) {
                        const int32_t j = dm->perm[16 * J + c];
                        if (j >= 0) u += fabs(t[a * 16 + c]) * T[j];
                    }
                    s += T[i] * u;
                }
                b += I == J ? s : 2.0 * s;
            }
        }
    }
    return b;
}

static void cpg_run_init(cpg_run_t* R, const md_topo_gto_desc_t* desc) {
    md_memset(R, 0, sizeof(*R));
    R->desc = desc;
    R->heap = md_get_heap_allocator();
    R->prog.out = desc->progress;
    if (desc->progress) *desc->progress = 0.0f;
    cpg_progress_begin(&R->prog, CPG_PROGRESS_SETUP);
    md_allocator_i* heap = R->heap;
    const md_gto_basis_t* basis = desc->basis;

    cpg_ctx_t* ctx = (cpg_ctx_t*)md_alloc(heap, sizeof(cpg_ctx_t));
    md_memset(ctx, 0, sizeof(*ctx));
    R->ctx = ctx;
    cpg_init_tables(ctx);
    ctx->eps = desc->rho_min > 0.0 ? desc->rho_min : 1.0e-4;
    R->h_min = desc->h_min > 0.0 ? desc->h_min : 1.0e-4;
    const double h_root = desc->h_root > 0.0 ? desc->h_root : 1.0;
    const size_t stride = desc->atom_xyz_stride ? desc->atom_xyz_stride : sizeof(float) * 3;

    const int nthreads = (int)md_executor_num_threads(desc->executor);
    R->nthreads = nthreads;
    md_mutex_init(&R->prog_mutex);
    R->info.num_threads = (uint32_t)nthreads;

    // --- basis -> shells / AOs (double precision copies)
    ctx->nshell = (int)basis->num_shells;
    ctx->nao = (int)md_gto_basis_num_ao(basis);
    ctx->shell  = (cpg_shell_t*)md_alloc(heap, sizeof(cpg_shell_t) * ctx->nshell);
    ctx->alpha  = (double*)md_alloc(heap, sizeof(double) * basis->num_primitives);
    ctx->coeff  = (double*)md_alloc(heap, sizeof(double) * basis->num_primitives);
    ctx->ao_ijk = (int(*)[3])md_alloc(heap, sizeof(int[3]) * ctx->nao);
    ctx->ao_nrm = (double*)md_alloc(heap, sizeof(double) * ctx->nao);
    for (uint32_t p = 0; p < basis->num_primitives; ++p) { ctx->alpha[p] = basis->alpha[p]; ctx->coeff[p] = basis->coeff[p]; }
    uint32_t ao = 0;
    bool ok = true;
    for (int si = 0; si < ctx->nshell; ++si) {
        const md_gto_shell_t* bs = &basis->shells[si];
        cpg_shell_t* s = &ctx->shell[si];
        if (bs->l > CPG_LMAX || bs->num_primitives > CPG_MAXPRIM) { ok = false; break; }
        const float* xyz = (const float*)((const uint8_t*)desc->atom_xyz + bs->atom_idx * stride);
        s->A[0] = xyz[0]; s->A[1] = xyz[1]; s->A[2] = xyz[2];
        s->l = (int)bs->l;
        s->ncart = (int)md_gto_num_cart_ao(bs->l);
        s->prim_offset = bs->primitive_offset;
        s->num_prims = bs->num_primitives;
        s->ao_offset = ao;
        int ci = 0;
        for (int i = s->l; i >= 0; --i) for (int j = s->l - i; j >= 0; --j) {
            const int k = s->l - i - j;
            ctx->ao_ijk[ao + ci][0] = i; ctx->ao_ijk[ao + ci][1] = j; ctx->ao_ijk[ao + ci][2] = k;
            ctx->ao_nrm[ao + ci] = cpg_nrm(i, j, k);
            ci++;
        }
        ao += s->ncart;
    }
    if (!ok) {
        MD_LOG_ERROR("md_topo_compute_extremum_graph_gto: unsupported shell (l > %d or more than %d primitives)", CPG_LMAX, CPG_MAXPRIM);
    }
    const int N = ctx->nao;
    const int NS = ctx->nshell;
    // D: the tiles, and the map of their tile pairs for reading an entry at once (cpg_d)
    const md_gto_dmat_t* dm = desc->dmat;
    if (ok && (!dm->tiles || (int)dm->num_ao != N || (int)dm->num_shells != NS)) {
        MD_LOG_ERROR("md_topo_compute_extremum_graph_gto: the density's tiles are of another basis (%u AOs, %u shells; the basis %d, %d), or not built",
                     dm->num_ao, dm->num_shells, N, NS);
        ok = false;
    }
    if (ok) {
        ctx->dm = dm;
        ctx->tao = dm->tao;
        ctx->dnt = (int)dm->nt;
        ctx->dmap = (int32_t*)md_alloc(heap, sizeof(int32_t) * (size_t)dm->nt * dm->nt);
        for (size_t k = 0; k < (size_t)dm->nt * dm->nt; ++k) ctx->dmap[k] = -1;
        for (uint32_t I = 0; I < dm->nt; ++I) {
            for (uint64_t e = dm->row_ptr[I]; e < dm->row_ptr[I + 1]; ++e) {
                const uint32_t J = dm->cols[e];
                ctx->dmap[(size_t)I * dm->nt + J] = ctx->dmap[(size_t)J * dm->nt + I] = (int32_t)e;
            }
        }
    }

    R->workers = (cpg_worker_t*)md_alloc(heap, sizeof(cpg_worker_t) * nthreads);
    md_memset(R->workers, 0, sizeof(cpg_worker_t) * nthreads);
    for (int t = 0; t < nthreads; ++t) {
        R->workers[t].ctx = ctx;
        R->workers[t].cancel = desc->cancel;
        R->workers[t].h_min = R->h_min;
        cpg_scratch_alloc(&R->workers[t].sc, N, NS, heap);
    }
    R->ok = ok;
    if (!ok) return;

    // --- radial classes: the tail bounds (cpg_tail_shell, cpg_tail_ao) of a shell depend only on its l and
    //     contraction, which a large system repeats for every atom of an element, so they are computed once
    //     per class. AO key: class AO offset + Cartesian index (the AO maxima and domain pad tails).
    int* shell_cls = (int*)md_alloc(heap, sizeof(int) * NS);
    int* cls_rep   = (int*)md_alloc(heap, sizeof(int) * NS);       // a shell of each class
    int* cls_key   = (int*)md_alloc(heap, sizeof(int) * (NS + 1)); // first AO key of each class
    int ncls = 0;
    {
        uint32_t hcap = 16;
        while (hcap < 2u * (uint32_t)NS) hcap *= 2;
        int* htab = (int*)md_alloc(heap, sizeof(int) * hcap);
        for (uint32_t i = 0; i < hcap; ++i) htab[i] = -1;
        for (int si = 0; si < NS; ++si) {
            const cpg_shell_t* sh = &ctx->shell[si];
            const size_t pb = sizeof(double) * sh->num_prims;
            uint64_t hv = 1469598103934665603ull;
            const uint8_t* bytes[2] = { (const uint8_t*)(ctx->alpha + sh->prim_offset), (const uint8_t*)(ctx->coeff + sh->prim_offset) };
            hv = (hv ^ (uint64_t)sh->l) * 1099511628211ull;
            hv = (hv ^ (uint64_t)sh->num_prims) * 1099511628211ull;
            for (int a = 0; a < 2; ++a) for (size_t b = 0; b < pb; ++b) hv = (hv ^ bytes[a][b]) * 1099511628211ull;
            uint32_t slot = (uint32_t)(hv ^ (hv >> 32)) & (hcap - 1);
            int c = -1;
            for (; htab[slot] >= 0; slot = (slot + 1) & (hcap - 1)) {
                const cpg_shell_t* rs = &ctx->shell[cls_rep[htab[slot]]];
                if (rs->l == sh->l && rs->num_prims == sh->num_prims &&
                    memcmp(ctx->alpha + rs->prim_offset, ctx->alpha + sh->prim_offset, pb) == 0 &&
                    memcmp(ctx->coeff + rs->prim_offset, ctx->coeff + sh->prim_offset, pb) == 0) { c = htab[slot]; break; }
            }
            if (c < 0) { c = ncls++; cls_rep[c] = si; htab[slot] = c; }
            shell_cls[si] = c;
        }
        md_free(heap, htab, sizeof(int) * hcap);
    }
    cls_key[0] = 0;
    for (int c = 0; c < ncls; ++c) cls_key[c + 1] = cls_key[c] + ctx->shell[cls_rep[c]].ncart;
    const int K = cls_key[ncls];
    int* ao_key = (int*)md_alloc(heap, sizeof(int) * N);
    for (int si = 0; si < NS; ++si) {
        const cpg_shell_t* sh = &ctx->shell[si];
        for (int ci = 0; ci < sh->ncart; ++ci) ao_key[sh->ao_offset + ci] = cls_key[shell_cls[si]] + ci;
    }

    // --- global AO maxima (order 0..2) and |D|-weighted row sums -> screening threshold tau
    double* phimax = (double*)md_alloc(heap, sizeof(double) * K * 3);
    for (int c = 0; c < ncls; ++c) {
        const cpg_shell_t* sh = &ctx->shell[cls_rep[c]];
        for (int ci = 0; ci < sh->ncart; ++ci) for (int o = 0; o < 3; ++o) phimax[(cls_key[c] + ci) * 3 + o] = cpg_tail_ao(ctx, sh, ci, o, 0.0);
    }
    // Ri[3 i + o] = sum_j |D_ij| phimax_j^(o). A shell s whose AOs (and their derivatives, order <= 2) are
    // below t at a point adds at most 2 t sum_{i in s} (Ri0, Ri0 + Ri1, Ri0 + 2 Ri1 + Ri2) to rho, grad and
    // the Hessian there (the pairs it is in, both orders): its tail weights tw. Every shell at once, each
    // below tau: the global tails.
    double* Ri = (double*)md_alloc(heap, sizeof(double) * 3 * (size_t)N);
    md_memset(Ri, 0, sizeof(double) * 3 * (size_t)N);
    // over the kept tiles: an entry of an off-diagonal tile is in row i and, as D_ji, in row j
    for (uint32_t I = 0; I < dm->nt; ++I) {
        for (uint64_t e = dm->row_ptr[I]; e < dm->row_ptr[I + 1]; ++e) {
            const uint32_t J = dm->cols[e];
            const double* t = dm->tiles + 256 * e;
            for (uint32_t a = 0; a < 16; ++a) {
                const int32_t i = dm->perm[16 * I + a];
                if (i < 0) continue;
                for (uint32_t c = 0; c < 16; ++c) {
                    const int32_t j = dm->perm[16 * J + c];
                    if (j < 0) continue;
                    const double d = fabs(t[a * 16 + c]);
                    const double* pj = phimax + ao_key[j] * 3;
                    Ri[3 * i + 0] += d * pj[0]; Ri[3 * i + 1] += d * pj[1]; Ri[3 * i + 2] += d * pj[2];
                    if (I != J) {
                        const double* pi = phimax + ao_key[i] * 3;
                        Ri[3 * j + 0] += d * pi[0]; Ri[3 * j + 1] += d * pi[1]; Ri[3 * j + 2] += d * pi[2];
                    }
                }
            }
        }
    }
    md_free(heap, phimax, sizeof(double) * K * 3);
    double Rs[3] = {0, 0, 0};
    for (int si = 0; si < NS; ++si) {
        cpg_shell_t* sh = &ctx->shell[si];
        double R0 = 0.0, R1 = 0.0, R2 = 0.0;
        for (int ci = 0; ci < sh->ncart; ++ci) {
            const double* r = Ri + 3 * ((size_t)sh->ao_offset + ci);
            R0 += r[0]; R1 += r[1]; R2 += r[2];
        }
        sh->tw[0] = 2.0 * R0;
        sh->tw[1] = 2.0 * (R0 + R1);
        sh->tw[2] = 2.0 * (R0 + 2.0 * R1 + R2);
        Rs[0] += R0; Rs[1] += R1; Rs[2] += R2;
        sh->cls = shell_cls[si];
    }
    md_free(heap, Ri, sizeof(double) * 3 * (size_t)N);
    const double tail_target = 1.0e-12;
    ctx->tau = tail_target / (2.0 * (Rs[0] + 2.0 * Rs[1] + Rs[2]) + 1e-300);
    ctx->tail_rho = 2.0 * ctx->tau * Rs[0];
    ctx->tail_g   = 2.0 * ctx->tau * (Rs[0] + Rs[1]);
    ctx->tail_H   = 2.0 * ctx->tau * (Rs[0] + 2.0 * Rs[1] + Rs[2]);
    // rung radii per class, by bisection on the (monotone) tail bound; rung 0 is the far radius
    ctx->ncls = ncls;
    ctx->rung_r2 = (double*)md_alloc(heap, sizeof(double) * (size_t)ncls * CPG_RUNGS);
    for (int m = 0; m < CPG_RUNGS; ++m) ctx->rung_tau[m] = ctx->tau * pow(10.0, 0.5 * m);
    for (int c = 0; c < ncls; ++c) {
        const cpg_shell_t* sh = &ctx->shell[cls_rep[c]];
        double lo = 0.0, hi = 1.0;
        while (cpg_tail_shell(ctx, sh, 2, hi) > ctx->tau && hi < 1e3) hi *= 2.0;
        for (int it = 0; it < 50; ++it) {
            const double mid = 0.5 * (lo + hi);
            if (cpg_tail_shell(ctx, sh, 2, mid) > ctx->tau) lo = mid; else hi = mid;
        }
        ctx->rung_r2[(size_t)c * CPG_RUNGS] = hi * hi;
        // the others down a grid of 1/32 Bohr from the far radius: rung m's radius is the last grid point
        // (from above) where the bound is still below its threshold (the bound is monotone in the distance)
        double d = hi;
        for (int m = 1; m < CPG_RUNGS; ++m) {
            while (d > 0.03125 && cpg_tail_shell(ctx, sh, 2, d - 0.03125) <= ctx->rung_tau[m]) d -= 0.03125;
            ctx->rung_r2[(size_t)c * CPG_RUNGS + m] = d * d;
        }
    }
    for (int si = 0; si < NS; ++si) ctx->shell[si].radius = sqrt(ctx->rung_r2[(size_t)ctx->shell[si].cls * CPG_RUNGS]);
    ctx->rung_loc = 0;          // until the domain is known (below)

    // --- shells that meet: s and t are both in the local list of some cube, batch or point only if
    //     |A_s - A_t| <= r_s + r_t + 2 rho, rho = sqrt(3) e the largest half-diagonal of a region screened
    //     (e = 2.5 h_root: a GPU batch, P +- 2.5 hc with hc <= h_root; a CPU cube's inflated enclosure is
    //     1.5 h). Generous by 1e-6 for the GPU's conservative screen. n_bound: no local list holds more
    //     AOs (every shell of a list meets every other one of it).
    uint32_t n_bound = 0;
    {
        const double rho2 = 2.0 * sqrt(3.0) * 2.5 * h_root;
        uint32_t* nmeet = (uint32_t*)md_alloc(heap, sizeof(uint32_t) * NS);
        for (int si = 0; si < NS; ++si) nmeet[si] = (uint32_t)ctx->shell[si].ncart;
        for (int si = 0; si < NS; ++si) {
            const cpg_shell_t* a = &ctx->shell[si];
            for (int ti = si + 1; ti < NS; ++ti) {
                const cpg_shell_t* b = &ctx->shell[ti];
                const double dx = a->A[0] - b->A[0], dy = a->A[1] - b->A[1], dz = a->A[2] - b->A[2];
                const double lim = (a->radius + b->radius + rho2) * (1.0 + 1e-6);
                if (dx * dx + dy * dy + dz * dz > lim * lim) continue;
                nmeet[si] += (uint32_t)b->ncart;
                nmeet[ti] += (uint32_t)a->ncart;
            }
        }
        for (int si = 0; si < NS; ++si) n_bound = MD_MAX(n_bound, nmeet[si]);
        md_free(heap, nmeet, sizeof(uint32_t) * NS);
    }
    R->info.local_ao_bound = n_bound;

    // --- search domain: outside AABB(atoms) +- pad every point is >= pad from every centre; rho <= T^T |D| T.
    //     T depends only on the AO key, so T^T |D| T = sum over key pairs of T_k T_l M_kl, M_kl the sum of
    //     |D_ij| over AO pairs with those keys: one pass over D, then K^2 per bisection step.
    double amin[3] = { DBL_MAX, DBL_MAX, DBL_MAX }, amax[3] = { -DBL_MAX, -DBL_MAX, -DBL_MAX };
    for (int si = 0; si < NS; ++si) for (int k = 0; k < 3; ++k) { amin[k] = fmin(amin[k], ctx->shell[si].A[k]); amax[k] = fmax(amax[k], ctx->shell[si].A[k]); }
    const bool by_key = (size_t)K * K <= (size_t)N * N && K <= 2048;
    const int NT = by_key ? K : N;
    double* M  = by_key ? (double*)md_alloc(heap, sizeof(double) * (size_t)K * K) : NULL;
    double* T0 = (double*)md_alloc(heap, sizeof(double) * NT);
    if (by_key) {
        md_memset(M, 0, sizeof(double) * (size_t)K * K);
        for (uint32_t I = 0; I < dm->nt; ++I) {
            for (uint64_t e = dm->row_ptr[I]; e < dm->row_ptr[I + 1]; ++e) {
                const uint32_t J = dm->cols[e];
                const double* t = dm->tiles + 256 * e;
                for (uint32_t a = 0; a < 16; ++a) {
                    const int32_t i = dm->perm[16 * I + a];
                    if (i < 0) continue;
                    for (uint32_t c = 0; c < 16; ++c) {
                        const int32_t j = dm->perm[16 * J + c];
                        if (j < 0) continue;
                        const double d = fabs(t[a * 16 + c]);
                        M[(size_t)ao_key[i] * K + ao_key[j]] += d;
                        if (I != J) M[(size_t)ao_key[j] * K + ao_key[i]] += d;
                    }
                }
            }
        }
    }
    double plo = 0.0, phi = 1.0;
    for (;;) {
        const double b = cpg_pad_bound(ctx, phi, M, K, ncls, cls_rep, cls_key, T0);
        if (b < ctx->eps || phi > 1e3) break;
        plo = phi; phi *= 2.0;
    }
    for (int it = 0; it < 40; ++it) {
        const double mid = 0.5 * (plo + phi);
        const double b = cpg_pad_bound(ctx, mid, M, K, ncls, cls_rep, cls_key, T0);
        if (b < ctx->eps) phi = mid; else plo = mid;
    }
    md_free(heap, T0, sizeof(double) * NT);
    if (M) md_free(heap, M, sizeof(double) * (size_t)K * K);
    md_free(heap, ao_key, sizeof(int) * N);
    md_free(heap, cls_key, sizeof(int) * (NS + 1));
    md_free(heap, cls_rep, sizeof(int) * NS);
    md_free(heap, shell_cls, sizeof(int) * NS);
    const double pad = phi;
    R->info.domain_pad = pad;

    // --- the local radius: the highest rung whose region tails stay small. Sampled at points of a lattice
    //     over the domain (at most 16 per axis): at each, the tails a region there would carry with each
    //     rung as the local radius; the rung is the highest with the Hessian tail below CPG_SCREEN_TAIL
    //     rho_min everywhere sampled (a region adds its extent to the distances, so a batch can carry more).
    //     A choice of cost only: every region's tails are computed and charged whatever the rung. On mol
    //     (240 AOs, CPU) targets of 2.5e-7 .. 2.5e-3 rho_min took 150291 .. 148456 cubes, the same CPs: the
    //     shorter lists' remainder sums are tighter, and the tails stay far below what a decision needs. On
    //     a 9636-AO protein, 2.5e-5 and 2.5e-4 took 510 and 471 local AOs per GPU batch (737 with the far
    //     radius everywhere), the same CPs and edges bit for bit (3080, M4, and the CPU in double).
    {
        const double target = CPG_SCREEN_TAIL * ctx->eps;
        double ext = 0.0;
        for (int k = 0; k < 3; ++k) ext = fmax(ext, amax[k] - amin[k] + 2.0 * pad);
        const double sp = fmax(2.0 * h_root, ext / 16.0);
        int np[3];
        for (int k = 0; k < 3; ++k) np[k] = MD_MAX(1, (int)ceil((amax[k] - amin[k] + 2.0 * pad) / sp));
        double worst[CPG_RUNGS] = {0};
        ctx->rung_loc = CPG_RUNGS - 1;     // cpg_screen_rung: every rung
        for (int z = 0; z < np[2]; ++z) for (int y = 0; y < np[1]; ++y) for (int x = 0; x < np[0]; ++x) {
            const double p[3] = { amin[0] - pad + (x + 0.5) * sp, amin[1] - pad + (y + 0.5) * sp, amin[2] - pad + (z + 0.5) * sp };
            double hist[CPG_RUNGS] = {0};
            for (int si = 0; si < NS; ++si) {
                const cpg_shell_t* sh = &ctx->shell[si];
                const double d2 = cpg_box_dist2(sh->A, p, 0.0);
                if (d2 >= ctx->rung_r2[(size_t)sh->cls * CPG_RUNGS]) continue;     // far
                const int m = cpg_screen_rung(ctx, sh, d2);
                if (m > 0) hist[m] += ctx->rung_tau[m] * sh->tw[2];
            }
            double acc = 0.0;
            for (int m = 1; m < CPG_RUNGS; ++m) { acc += hist[m]; worst[m] = fmax(worst[m], acc); }
        }
        int loc = 0;
        while (loc + 1 < CPG_RUNGS && worst[loc + 1] <= target) loc++;
        ctx->rung_loc = loc;
        R->info.screening_tail_sampled = worst[loc];
    }
    R->info.screening_rung = (uint32_t)ctx->rung_loc;
    for (int si = 0; si < NS; ++si) {
        cpg_shell_t* sh = &ctx->shell[si];
        sh->radius_trace = sqrt(ctx->rung_r2[(size_t)sh->cls * CPG_RUNGS + ctx->rung_loc]);
    }
    {
        // the local AO count at the atoms with the local and with the far radius (a point there): what the
        // rung saves where the work is
        uint64_t nl = 0, nf = 0, nat = 0;
        for (int si = 0; si < NS; ++si) {
            const cpg_shell_t* a = &ctx->shell[si];
            if (si > 0 && a->A[0] == ctx->shell[si - 1].A[0] && a->A[1] == ctx->shell[si - 1].A[1] && a->A[2] == ctx->shell[si - 1].A[2]) continue;
            nat++;
            for (int ti = 0; ti < NS; ++ti) {
                const cpg_shell_t* b = &ctx->shell[ti];
                const double d2 = cpg_box_dist2(b->A, a->A, 0.0);
                if (d2 < b->radius * b->radius) nf += (uint64_t)b->ncart;
                if (cpg_screen_rung(ctx, b, d2) < 0) nl += (uint64_t)b->ncart;
            }
        }
        R->info.screening_aos_local = nat ? (double)nl / (double)nat : 0.0;
        R->info.screening_aos_far = nat ? (double)nf / (double)nat : 0.0;
    }
    {
        double rl = 0.0, rf = 0.0;      // the most diffuse class: its local and far radius
        for (int c = 0; c < ncls; ++c) {
            const double f = ctx->rung_r2[(size_t)c * CPG_RUNGS];
            if (f > rf * rf) { rf = sqrt(f); rl = sqrt(ctx->rung_r2[(size_t)c * CPG_RUNGS + ctx->rung_loc]); }
        }
        R->info.screening_radius_local = rl;
        R->info.screening_radius_far = rf;
    }

    // --- root lattice, anchored to world multiples of 2 h_root
    const double w = 2.0 * h_root;
    int64_t i0[3], cnt[3];
    for (int k = 0; k < 3; ++k) {
        i0[k] = (int64_t)floor((amin[k] - pad) / w);
        const int64_t i1 = (int64_t)ceil((amax[k] + pad) / w);
        cnt[k] = i1 - i0[k];
    }
    for (int64_t z = 0; z < cnt[2]; ++z) for (int64_t y = 0; y < cnt[1]; ++y) for (int64_t x = 0; x < cnt[0]; ++x) {
        cpg_box_t b = { { (i0[0] + x + 0.5) * w, (i0[1] + y + 0.5) * w, (i0[2] + z + 0.5) * w }, h_root };
        md_array_push(R->cur, b, heap);
    }
    cpg_progress_set(&R->prog, 1.0);
}

// Level-synchronous sweep of R->cur on the CPU: cubes in parallel, results merged in cube order.
// The cubes need not share a size (the GPU sweep hands over cubes from several levels).
static void cpg_run_sweep_cpu(cpg_run_t* R) {
    md_allocator_i* heap = R->heap;
    cpg_worker_t* workers = R->workers;
    const int nthreads = R->nthreads;
    const md_tick_t t_start = md_tick_now();
    cpg_progress_begin(&R->prog, CPG_PROGRESS_SWEEP);
    double done = 0.0;                  // cubes evaluated by this loop
    while (md_array_size(R->cur) > 0) {
        if (cpg_run_cancelled(R)) break;
        const size_t nb = md_array_size(R->cur);
        md_array_resize(R->kind, nb, heap);
        R->info.num_levels++;
        R->info.num_box_evals += nb;
        double ahead = 0.0, h_prev = -1.0, s = 0.0;   // the cubes to come: these and their subtrees
        for (size_t bi = 0; bi < nb; ++bi) {
            if (R->cur[bi].h != h_prev) { h_prev = R->cur[bi].h; s = cpg_subtree_size(h_prev); }
            ahead += s;
        }
        const double total = done + MD_MAX(ahead, (double)nb);
        for (int t = 0; t < nthreads; ++t) {
            workers[t].job = CPG_JOB_SWEEP;
            workers[t].boxes = R->cur;
            workers[t].nboxes = nb;
            workers[t].kind = R->kind;
            md_array_shrink(workers[t].roots, 0);
        }
        cpg_run_loop(R, (uint32_t)((nb + CPG_CHUNK - 1) / CPG_CHUNK), done, total);
        if (cpg_run_cancelled(R)) break;
        done += (double)nb;
        cpg_progress_set(&R->prog, done / total);

        // roots, in cube order, deduplicated against everything accepted so far
        md_array_shrink(R->roots, 0);
        for (int t = 0; t < nthreads; ++t) {
            md_array_push_array(R->roots, workers[t].roots, md_array_size(workers[t].roots), heap);
            R->info.num_inflated_evals += workers[t].inflated;
            workers[t].inflated = 0;
        }
        if (md_array_size(R->roots) > 1) qsort(R->roots, md_array_size(R->roots), sizeof(cpg_rootrec_t), cpg_rootrec_cmp);
        for (size_t r = 0; r < md_array_size(R->roots); ++r) cpg_run_accept(R, &R->roots[r].cp);

        md_array_shrink(R->nxt, 0);
        for (size_t bi = 0; bi < nb; ++bi) {
            const uint32_t k = R->kind[bi];
            if (k == CPG_DISCARD_CHILDREN) {
                R->info.num_children_skipped += 8;
            } else if (CPG_KIND(k) == CPG_UNRESOLVED) {
                md_array_push(R->unres, R->cur[bi], heap);
            } else if (CPG_KIND(k) == CPG_SPLIT) {
                const cpg_box_t box = R->cur[bi];
                const double hc = 0.5 * box.h;
                for (int o = 0; o < 8; ++o) {
                    if (!(k & (1u << (8 + o)))) { R->info.num_children_skipped++; continue; }
                    cpg_box_t child = { { box.c[0] + ((o & 1) ? hc : -hc), box.c[1] + ((o & 2) ? hc : -hc), box.c[2] + ((o & 4) ? hc : -hc) }, hc };
                    md_array_push(R->nxt, child, heap);
                }
            }
        }
        cpg_box_t* t = R->cur; R->cur = R->nxt; R->nxt = t;
    }
    if (!R->info.cancelled) cpg_progress_set(&R->prog, 1.0);
    const double ms = md_tick_to_milliseconds(md_tick_now() - t_start);
    R->info.ms_sweep_cpu += ms;
    R->info.ms_sweep += ms;
}

#if MD_ENABLE_GPU
// D on the device: the density's tiles (md_gto_gpu_dmat), the caller's (desc->gpu_dmat) if they are of the same tiles as
// desc->dmat, else uploaded from those here and kept for the run
static md_gto_gpu_dmat_t cpg_run_gpu_dmat(cpg_run_t* R, md_gpu_stream_t stream) {
    if (R->gpu_dmat) return R->gpu_dmat;
    const md_gto_dmat_t* dm = R->ctx->dm;
    md_gto_gpu_dmat_t gdm = NULL;
    if (R->desc->gpu_dmat) {
        md_gto_gpu_dmat_info_t gi;
        md_gto_gpu_dmat_info(&gi, R->desc->gpu_dmat);
        if (gi.num_ao == dm->num_ao && gi.num_tiles == dm->num_tiles && gi.cutoff == dm->cutoff && gi.margin == dm->margin) {
            gdm = R->desc->gpu_dmat;
        } else {
            MD_LOG_ERROR("md_topo_compute_extremum_graph_gto_gpu: desc.gpu_dmat is not of desc.dmat's tiles (%zu of %zu AOs' tile pairs at %g, margin %g;"
                         " those %llu of %u at %g, margin %g): uploading those", gi.num_tiles, gi.num_ao, gi.cutoff, gi.margin,
                         (unsigned long long)dm->num_tiles, dm->num_ao, dm->cutoff, dm->margin);
        }
    }
    if (!gdm) {
        gdm = md_gto_gpu_dmat_upload(stream, dm);
        R->gpu_dmat_own = gdm ? stream : NULL;
    }
    R->gpu_dmat = gdm;
    md_gto_gpu_dmat_info_t dinfo = {0};
    if (gdm) md_gto_gpu_dmat_info(&dinfo, gdm);
    R->info.gpu_density_bytes = R->gpu_dmat_own ? dinfo.bytes : 0;
    return gdm;
}
#endif

// ----------------------------------------------------------------------------------------------- grid search, its run

static void cpg_run_grid_loop(cpg_run_t* R, cpg_grid_t* G, int job, uint32_t count) {
    for (int t = 0; t < R->nthreads; ++t) {
        R->workers[t].job = job;
        R->workers[t].grid = G;
    }
    cpg_run_loop(R, count, 0.0, (double)count);
}

typedef struct cpg_order_t { uint64_t key; uint32_t i; } cpg_order_t;

static int cpg_order_cmp(const void* pa, const void* pb) {
    const cpg_order_t* a = (const cpg_order_t*)pa, *b = (const cpg_order_t*)pb;
    return a->key != b->key ? (a->key < b->key ? -1 : 1) : (a->i < b->i ? -1 : a->i > b->i);
}

// The atoms: the centres that have shells
static void cpg_run_grid_atoms(cpg_run_t* R, cpg_grid_t* G) {
    const md_gto_basis_t* basis = R->desc->basis;
    uint32_t na = 0;
    for (uint32_t i = 0; i < basis->num_shells; ++i) na = MD_MAX(na, basis->shells[i].atom_idx + 1);
    G->atom = (cpg_vec3_t*)md_alloc(R->heap, sizeof(cpg_vec3_t) * MD_MAX(na, 1));
    G->core = (double*)md_alloc(R->heap, sizeof(double) * MD_MAX(na, 1));
    G->atom_cap = (int)MD_MAX(na, 1);
    bool* seen = (bool*)md_alloc(R->heap, MD_MAX(na, 1));
    md_memset(seen, 0, MD_MAX(na, 1));
    for (uint32_t i = 0; i < basis->num_shells; ++i) {
        const uint32_t a = basis->shells[i].atom_idx;
        if (seen[a]) continue;
        seen[a] = true;
        md_memcpy(G->atom[G->num_atoms].x, R->ctx->shell[i].A, sizeof(double) * 3);
        G->core[G->num_atoms++] = CPG_GRID_CORE;
    }
    md_free(R->heap, seen, MD_MAX(na, 1));
    // the shells by their places in the tiles
    const int ns = R->ctx->nshell;
    cpg_order_t* order = (cpg_order_t*)md_alloc(R->heap, sizeof(cpg_order_t) * MD_MAX(ns, 1));
    for (int i = 0; i < ns; ++i) order[i] = (cpg_order_t){ R->ctx->tao[R->ctx->shell[i].ao_offset], (uint32_t)i };
    qsort(order, ns, sizeof(cpg_order_t), cpg_order_cmp);
    G->order = (int32_t*)md_alloc(R->heap, sizeof(int32_t) * MD_MAX(ns, 1));
    for (int i = 0; i < ns; ++i) G->order[i] = (int32_t)order[i].i;
    md_free(R->heap, order, sizeof(cpg_order_t) * MD_MAX(ns, 1));
    G->radius = (float*)md_alloc(R->heap, sizeof(float) * MD_MAX(ns, 1));
    md_gto_basis_shell_radii(G->radius, basis, CPG_GRID_CUTOFF);
}

static void cpg_grid_free_lattice(cpg_grid_t* G, md_allocator_i* heap) {
    cpg_bins_free(G, &G->atoms, heap);
    cpg_bins_free(G, &G->maxima, heap);
    cpg_bins_free(G, &G->minima, heap);
    if (G->slot) md_free(heap, G->slot, sizeof(int32_t) * G->nslot);
    if (G->f) md_free(heap, G->f, sizeof(float) * 4 * CPG_GB3 * G->fcap);
    md_array_free(G->block, heap);
}

static void cpg_grid_free(cpg_grid_t* G, int nshell, md_allocator_i* heap) {
    cpg_grid_free_lattice(G, heap);
    if (G->atom) md_free(heap, G->atom, sizeof(cpg_vec3_t) * G->atom_cap);
    if (G->core) md_free(heap, G->core, sizeof(double) * G->atom_cap);
    if (G->order) md_free(heap, G->order, sizeof(int32_t) * MD_MAX(nshell, 1));
    if (G->radius) md_free(heap, G->radius, sizeof(float) * MD_MAX(nshell, 1));
    md_memset(G, 0, sizeof(*G));
}

static void cpg_grid_add_block(cpg_grid_t* G, int x, int y, int z, md_allocator_i* heap) {
    if (x < 0 || y < 0 || z < 0 || x >= G->nb[0] || y >= G->nb[1] || z >= G->nb[2]) return;
    int32_t* slot = &G->slot[cpg_grid_index(G, x, y, z)];
    if (*slot >= 0) return;
    *slot = (int32_t)md_array_size(G->block);
    cpg_block_t b = { { (uint32_t)x, (uint32_t)y, (uint32_t)z, 0 } };
    md_array_push(G->block, b, heap);
}

// The lattice of spacing s over the box of the points widened by pad, its blocks within reach of one of them marked for
// evaluation
static void cpg_run_grid_lattice(cpg_run_t* R, cpg_grid_t* G, double s, const cpg_vec3_t* points, size_t n, double reach, double pad) {
    md_allocator_i* heap = R->heap;
    const double bs = s * CPG_GB, h = 0.5 * (CPG_GB - 1) * s;
    G->s = s;
    G->nslot = 1;
    for (int k = 0; k < 3; ++k) {
        double lo = DBL_MAX, hi = -DBL_MAX;
        for (size_t i = 0; i < n; ++i) { lo = fmin(lo, points[i].x[k]); hi = fmax(hi, points[i].x[k]); }
        // off the atoms and the planes of symmetry through them: a zero on a face of the lattice is found from several
        // cells or, by rounding, from none
        G->o[k] = lo - pad - 0.137 * (k + 1) * s;
        G->nb[k] = (int)ceil((hi + pad - G->o[k]) / bs) + 1;
        G->nslot *= (size_t)G->nb[k];
    }
    G->slot = (int32_t*)md_alloc(heap, sizeof(int32_t) * G->nslot);
    md_memset(G->slot, 0xFF, sizeof(int32_t) * G->nslot);
    cpg_bins_init(G, &G->atoms, heap);
    for (int i = 0; i < G->num_atoms; ++i) cpg_bins_add(G, &G->atoms, i, G->atom[i].x, heap);
    for (size_t i = 0; i < n; ++i) {
        const double* A = points[i].x;
        int lo[3], hi[3];
        for (int k = 0; k < 3; ++k) { lo[k] = cpg_grid_block_of(G, A[k] - reach, k); hi[k] = cpg_grid_block_of(G, A[k] + reach, k); }
        for (int z = lo[2]; z <= hi[2]; ++z) for (int y = lo[1]; y <= hi[1]; ++y) for (int x = lo[0]; x <= hi[0]; ++x) {
            const double c[3] = { G->o[0] + x * bs + h, G->o[1] + y * bs + h, G->o[2] + z * bs + h };
            if (cpg_box_dist2(A, c, h) < reach * reach) cpg_grid_add_block(G, x, y, z, heap);
        }
    }
}

// The neighbours that a cell of blocks [first, ..) reaching rho_min has in its stencil, marked: a point with rho >= rho_min
// needs the 2 points beyond it on every side
static void cpg_run_grid_grow(cpg_run_t* R, cpg_grid_t* G, size_t first) {
    const float eps = (float)G->rho_min;
    const size_t nb = md_array_size(G->block);
    for (size_t b = first; b < nb; ++b) {
        const cpg_block_t bl = G->block[b];
        const float (*f)[4] = (const float (*)[4])G->f + b * CPG_GB3;
        bool need[27] = { 0 };
        for (int p = 0; p < CPG_GB3; ++p) {
            if (f[p][3] < eps) continue;
            int side[3];
            for (int k = 0; k < 3; ++k) {
                const int c = (p >> (3 * k)) & 7;
                side[k] = c < 2 ? -1 : c >= CPG_GB - 2 ? 1 : 0;
            }
            for (int m = 1; m < 8; ++m) {
                const int d[3] = { m & 1 ? side[0] : 0, m & 2 ? side[1] : 0, m & 4 ? side[2] : 0 };
                need[(d[2] + 1) * 9 + (d[1] + 1) * 3 + d[0] + 1] = true;
            }
        }
        for (int d = 0; d < 27; ++d) {
            if (need[d]) cpg_grid_add_block(G, (int)bl.c[0] + d % 3 - 1, (int)bl.c[1] + d / 3 % 3 - 1, (int)bl.c[2] + d / 9 - 1, R->heap);
        }
    }
}

#if MD_ENABLE_GPU
#define CPG_GRID_GPU_BLOCKS 16384u      // blocks per evaluation: 134 MB of values

// Step 1 on the GPU: blocks [first, first + count). False if it could not be done (logged).
static bool cpg_run_grid_eval_gpu(cpg_run_t* R, cpg_grid_t* G, size_t first, size_t count) {
    md_gpu_stream_t stream = R->grid_stream;
    const md_topo_gto_desc_t* desc = R->desc;
    const md_gto_gpu_dmat_t dmat = cpg_run_gpu_dmat(R, stream);
    if (!dmat) return false;
    uint32_t na = 0;
    for (uint32_t i = 0; i < desc->basis->num_shells; ++i) na = MD_MAX(na, desc->basis->shells[i].atom_idx + 1);
    md_gto_gpu_basis_t basis = md_gto_gpu_basis_create(stream, &(md_gto_gpu_basis_desc_t){ .basis = desc->basis, .cutoff = CPG_GRID_CUTOFF });
    const size_t atom_size = md_gto_gpu_atom_buffer_size(na);
    const md_gpu_addr_t atoms = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, atom_size).gpu;
    const size_t cap = MD_MIN(count, CPG_GRID_GPU_BLOCKS), block_size = sizeof(float) * 4 * CPG_GB3;
    const md_gpu_addr_t out = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, cap * block_size).gpu;
    const md_gpu_mem_t  rb  = md_gpu_malloc(stream, MD_GPU_MEM_HOST_READ, cap * block_size);
    void* xyzw = atoms ? md_gpu_upload_begin(stream, atoms, atom_size) : NULL;
    if (xyzw) {
        md_gto_gpu_atom_pack((float*)xyzw, desc->atom_xyz, desc->atom_xyz_stride, na);
        md_gpu_upload_end(stream);
    }
    bool ok = basis && xyzw && out && rb.cpu;
    const md_grid_t grid = {
        .orientation = md_float3x3_ident(),
        .origin  = md_float3_set((float)G->o[0], (float)G->o[1], (float)G->o[2]),
        .spacing = md_float3_set((float)G->s, (float)G->s, (float)G->s),
        .dim     = { G->nb[0] * CPG_GB, G->nb[1] * CPG_GB, G->nb[2] * CPG_GB },
    };
    for (size_t done = 0; ok && done < count && !cpg_run_cancelled(R); done += cap) {
        const size_t n = MD_MIN(cap, count - done);
        // NaN where nothing is written: an evaluation that failed is seen
        ok = md_gpu_memset(stream, out, 0xFF, n * block_size);
        md_gto_gpu_job_t* job = ok ? md_gto_gpu_density_job_begin(stream, &(md_gto_gpu_density_desc_t){
            .basis = basis, .atom_xyz = atoms, .dmat = dmat, .grid = &grid,
            .blocks = (const uint32_t (*)[4])(G->block + first + done), .num_blocks = (uint32_t)n, .out_points = out,
        }) : NULL;
        if (!job) { ok = false; break; }
        while (!md_gto_gpu_job_poll(job, false) && !cpg_run_cancelled(R)) {
            cpg_progress_set(&R->prog, ((double)done + (double)n * md_gto_gpu_job_progress(job)) / (double)count);
            md_thread_sleep(1);
        }
        if (!R->info.cancelled) {
            ok = md_gpu_copy(stream, rb.gpu, out, n * block_size);
            const md_gpu_sync_t sync = md_gpu_stream_record(stream);
            while (!md_gpu_sync_is_complete(sync) && !cpg_run_cancelled(R)) {
                cpg_progress_set(&R->prog, ((double)done + (double)n * md_gto_gpu_job_progress(job)) / (double)count);
                md_thread_sleep(1);
            }
        }
        md_gto_gpu_job_end(job);
        if (!ok || R->info.cancelled) break;
        md_memcpy(G->f + (first + done) * CPG_GB3, rb.cpu, n * block_size);
        for (size_t b = 0; b < n && ok; ++b) ok = isfinite(G->f[(first + done + b) * CPG_GB3][3]);
    }
    if (!ok) {
        const char* why = md_gpu_last_error();
        MD_LOG_ERROR("md_topo_compute_extremum_graph_gto_gpu: the density on the grid failed on the GPU, the CPU evaluates it%s%s", why ? ": " : "", why ? why : "");
    }
    if (rb.gpu) md_gpu_free(stream, rb.gpu);
    if (out) md_gpu_free(stream, out);
    if (atoms) md_gpu_free(stream, atoms);
    if (basis) md_gto_gpu_basis_destroy(stream, basis);
    return ok;
}
#endif

// Step 1: the lattice's blocks evaluated, and with grow those more that {rho >= rho_min} reaches
static void cpg_run_grid_field(cpg_run_t* R, cpg_grid_t* G, bool grow) {
    for (size_t first = 0; first < md_array_size(G->block) && !cpg_run_cancelled(R);) {
        const size_t nb = md_array_size(G->block), count = nb - first;
        const size_t size = sizeof(float) * 4 * CPG_GB3;
        G->f = (float (*)[4])md_realloc(R->heap, G->f, size * G->fcap, size * nb);
        G->fcap = nb;
        bool done = false;
#if MD_ENABLE_GPU
        if (R->grid_stream) {
            done = cpg_run_grid_eval_gpu(R, G, first, count);
            if (!done) R->grid_stream = NULL;       // and not tried again
            R->info.used_gpu = done;
        }
#endif
        if (!done) {
            G->first = first;
            cpg_run_grid_loop(R, G, CPG_JOB_GRID_EVAL, (uint32_t)count);
        }
        if (cpg_run_cancelled(R)) break;
        if (grow) cpg_run_grid_grow(R, G, first);
        first = nb;
    }
    R->info.num_grid_points += (uint64_t)md_array_size(G->block) * CPG_GB3;
}

static int cpg_vec3_cmp(const void* pa, const void* pb) {
    const double* a = ((const cpg_vec3_t*)pa)->x, *b = ((const cpg_vec3_t*)pb)->x;
    for (int k = 0; k < 3; ++k) if (a[k] != b[k]) return a[k] < b[k] ? -1 : 1;
    return 0;
}

// Steps 2 and 3: the candidates, distinct, and those along the soft direction of the soft ones, added to starts; the
// lattice's zeros to zeros
static void cpg_run_grid_candidates(cpg_run_t* R, cpg_grid_t* G, md_array(cpg_vec3_t)* starts, md_array(cpg_zero_t)* zeros) {
    md_allocator_i* heap = R->heap;
    for (int t = 0; t < R->nthreads; ++t) { md_array_shrink(R->workers[t].gw.seeds, 0); md_array_shrink(R->workers[t].gw.zeros, 0); }
    cpg_run_grid_loop(R, G, CPG_JOB_GRID_SEEDS, (uint32_t)md_array_size(G->block));
    md_array(cpg_vec3_t) seeds = 0;
    for (int t = 0; t < R->nthreads; ++t) {
        md_array_push_array(seeds, R->workers[t].gw.seeds, md_array_size(R->workers[t].gw.seeds), heap);
        md_array_push_array(*zeros, R->workers[t].gw.zeros, md_array_size(R->workers[t].gw.zeros), heap);
    }
    const size_t ns = md_array_size(seeds);
    R->info.num_grid_seeds += ns;
    if (ns > 0 && !cpg_run_cancelled(R)) {
        qsort(seeds, ns, sizeof(cpg_vec3_t), cpg_vec3_cmp);     // the same order whichever thread found them
        G->seeds = seeds;
        G->cands = (cpg_cand_t*)md_alloc(heap, sizeof(cpg_cand_t) * ns);
        cpg_run_grid_loop(R, G, CPG_JOB_GRID_CANDIDATES, (uint32_t)MD_DIV_UP(ns, CPG_CHUNK));
        if (!cpg_run_cancelled(R)) {
            cpg_bins_t kept;
            cpg_bins_init(G, &kept, heap);
            for (size_t i = 0; i < ns; ++i) {
                const cpg_cand_t* c = &G->cands[i];
                if (!c->ok || cpg_bins_near(G, &kept, G->cands, sizeof(cpg_cand_t), c->x, 0.05, NULL, 0.0) >= 0) continue;
                cpg_bins_add(G, &kept, (int32_t)i, c->x, heap);
                for (int e = c->soft ? -1 : 0; e <= (c->soft ? 1 : 0); ++e) {
                    cpg_vec3_t p;
                    for (int k = 0; k < 3; ++k) p.x[k] = c->x[k] + 0.25 * e * G->s * c->dir[k];
                    md_array_push(*starts, p, heap);
                }
            }
            cpg_bins_free(G, &kept, heap);
        }
        md_free(heap, G->cands, sizeof(cpg_cand_t) * ns);
        G->cands = NULL;
    }
    md_array_free(seeds, heap);
}

// Step 4: Newton from the starts, and the CPs with rho >= rho_min they end in, those not yet had, into R->cps (found: those
// binned). near: as cpg_polish. rho_start: per start, optional.
static void cpg_run_grid_polish(cpg_run_t* R, cpg_grid_t* G, const cpg_vec3_t* starts, size_t n, double near, cpg_bins_t* found, double* rho_start) {
    if (n == 0 || cpg_run_cancelled(R)) return;
    md_allocator_i* heap = R->heap;
    // together, those of a cell of 1.5 Bohr: they share their AOs' block of D, most of the work for one alone
    const double cell = 1.5;
    cpg_order_t* order = (cpg_order_t*)md_alloc(heap, sizeof(cpg_order_t) * n);
    for (size_t i = 0; i < n; ++i) {
        uint64_t key = 0;
        for (int k = 0; k < 3; ++k) {
            const double t = floor((starts[i].x[k] - G->o[k]) / cell);
            key = (key << 21) | (uint64_t)(t < 0.0 ? 0.0 : fmin(t, 2097151.0));
        }
        order[i] = (cpg_order_t){ key, (uint32_t)i };
    }
    qsort(order, n, sizeof(cpg_order_t), cpg_order_cmp);
    cpg_vec3_t* sorted = (cpg_vec3_t*)md_alloc(heap, sizeof(cpg_vec3_t) * n);
    uint32_t* group = (uint32_t*)md_alloc(heap, sizeof(uint32_t) * (n + 1));
    uint32_t ng = 0;
    for (size_t i = 0; i < n; ++i) {
        sorted[i] = starts[order[i].i];
        if (i == 0 || order[i].key != order[i - 1].key || i - group[ng - 1] == CPG_PM) group[ng++] = (uint32_t)i;
    }
    group[ng] = (uint32_t)n;
    G->starts = sorted;
    G->group = group;
    G->near = near;
    G->polished = (cpg_cp_t*)md_alloc(heap, sizeof(cpg_cp_t) * n);
    G->rho_start = (double*)md_alloc(heap, sizeof(double) * n);
    R->info.num_grid_starts += n;
    cpg_run_grid_loop(R, G, CPG_JOB_GRID_POLISH, ng);
    if (!cpg_run_cancelled(R)) {
        for (size_t i = 0; i < n; ++i) {
            if (rho_start) rho_start[order[i].i] = G->rho_start[i];
            const cpg_cp_t* cp = &G->polished[i];
            if (!cp->type || cp->rho < G->rho_min) continue;
            if (cpg_bins_near(G, found, R->cps, sizeof(cpg_cp_t), cp->x, 1e-4, NULL, 0.0) >= 0) continue;
            md_array_push(R->cps, *cp, heap);
            cpg_bins_add(G, found, (int32_t)md_array_size(R->cps) - 1, cp->x, heap);
        }
    }
    md_free(heap, G->rho_start, sizeof(double) * n);
    md_free(heap, G->polished, sizeof(cpg_cp_t) * n);
    md_free(heap, group, sizeof(uint32_t) * (n + 1));
    md_free(heap, sorted, sizeof(cpg_vec3_t) * n);
    md_free(heap, order, sizeof(cpg_order_t) * n);
}

// rho at x from the lattice, linear in each direction; 0 outside what is evaluated
static double cpg_grid_rho(const cpg_grid_t* G, const double x[3]) {
    int c[3];
    double u[3], rho = 0.0;
    for (int k = 0; k < 3; ++k) {
        const double t = (x[k] - G->o[k]) / G->s;
        c[k] = (int)floor(t);
        u[k] = t - c[k];
        if (c[k] < 0 || c[k] + 1 >= G->nb[k] * CPG_GB) return 0.0;
    }
    for (int i = 0; i < 8; ++i) {
        const int p[3] = { c[0] + (i & 1), c[1] + ((i >> 1) & 1), c[2] + (i >> 2) };
        const int32_t s = G->slot[cpg_grid_index(G, p[0] / CPG_GB, p[1] / CPG_GB, p[2] / CPG_GB)];
        if (s < 0) return 0.0;
        rho += (i & 1 ? u[0] : 1.0 - u[0]) * (i & 2 ? u[1] : 1.0 - u[1]) * (i & 4 ? u[2] : 1.0 - u[2]) *
               G->f[(size_t)s * CPG_GB3 + (p[2] % CPG_GB * CPG_GB + p[1] % CPG_GB) * CPG_GB + p[0] % CPG_GB][3];
    }
    return rho;
}

// Starts for what must be there and is not among R->cps: an atom's maximum, a bond's critical point
static void cpg_run_grid_expected(cpg_run_t* R, cpg_grid_t* G, md_array(cpg_vec3_t)* starts) {
    md_allocator_i* heap = R->heap;
    cpg_bins_t max, bcp;
    cpg_bins_init(G, &max, heap);
    cpg_bins_init(G, &bcp, heap);
    for (size_t i = 0; i < md_array_size(R->cps); ++i) {
        if (R->cps[i].type == MD_TOPO_MAXIMUM) cpg_bins_add(G, &max, (int32_t)i, R->cps[i].x, heap);
        if (R->cps[i].type == MD_TOPO_SPLIT_SADDLE) cpg_bins_add(G, &bcp, (int32_t)i, R->cps[i].x, heap);
    }
    const double reach = 4.5;
    for (int i = 0; i < G->num_atoms; ++i) {
        const double* A = G->atom[i].x;
        int nearest = -1;
        double dn = DBL_MAX;
        cpg_bins_iter_t it = cpg_bins_begin(G, &G->atoms, A, reach);
        for (int32_t j; (j = cpg_bins_next(G, &G->atoms, &it)) >= 0;) {
            if (j == i) continue;
            const double* B = G->atom[j].x;
            const double d = sqrt(cpg_dist2(A, B));
            if (d < dn) { dn = d; nearest = j; }
            if (j < i || d > reach || d < 1e-3) continue;
            bool dense = true;
            for (int t = 0; t < 3 && dense; ++t) {
                double p[3];
                for (int k = 0; k < 3; ++k) p[k] = A[k] + (0.35 + 0.15 * t) * (B[k] - A[k]);
                dense = cpg_grid_rho(G, p) >= CPG_GRID_BOND_RHO;
            }
            if (!dense) continue;
            const double u[3] = { (B[0] - A[0]) / d, (B[1] - A[1]) / d, (B[2] - A[2]) / d };
            if (cpg_bins_near(G, &bcp, R->cps, sizeof(cpg_cp_t), A, 0.98 * d, u, 0.95) >= 0) continue;
            static const double at[7] = { 0.15, 0.25, 0.35, 0.5, 0.65, 0.75, 0.85 };
            for (int t = 0; t < 7; ++t) {
                cpg_vec3_t p;
                for (int k = 0; k < 3; ++k) p.x[k] = A[k] + at[t] * d * u[k];
                md_array_push(*starts, p, heap);
            }
        }
        if (cpg_bins_near(G, &max, R->cps, sizeof(cpg_cp_t), A, 0.5, NULL, 0.0) >= 0 || nearest < 0) continue;
        const double* B = G->atom[nearest].x;
        static const double off[4] = { -0.2, -0.1, 0.1, 0.2 };      // Bohr, along its shortest bond
        for (int t = 0; t < 4; ++t) {
            cpg_vec3_t p;
            for (int k = 0; k < 3; ++k) p.x[k] = A[k] + off[t] / dn * (B[k] - A[k]);
            md_array_push(*starts, p, heap);
        }
    }
    cpg_bins_free(G, &max, heap);
    cpg_bins_free(G, &bcp, heap);
}

// Step 5: the lattice's zeros and the CPs in R->cps, in groups of those near each other (each within the link of another): the
// number of groups whose indices do not add up to the same, of those that reach rho_min and, with places given, have a member
// near one of these; where all of their members are added to open.
static uint32_t cpg_run_grid_check(cpg_run_t* R, cpg_grid_t* G, const cpg_zero_t* zeros, const cpg_vec3_t* places, size_t num_places, md_array(cpg_vec3_t)* open) {
    md_allocator_i* heap = R->heap;
    const double link = CPG_GRID_LINK * G->s, near = 0.5;
    const int nz = (int)md_array_size(zeros), n = nz + (int)md_array_size(R->cps);
    if (n == 0) return 0;
    cpg_zero_t* all = (cpg_zero_t*)md_alloc(heap, sizeof(cpg_zero_t) * n);
    int* parent = (int*)md_alloc(heap, sizeof(int) * n);
    cpg_bins_t bins, pbins;
    cpg_bins_init(G, &bins, heap);
    cpg_bins_init(G, &pbins, heap);
    for (size_t i = 0; i < num_places; ++i) cpg_bins_add(G, &pbins, (int32_t)i, places[i].x, heap);
    for (int i = 0; i < n; ++i) {
        parent[i] = i;
        if (i < nz) {
            all[i] = zeros[i];
        } else {
            const cpg_cp_t* cp = &R->cps[i - nz];
            const int index = cp->type == MD_TOPO_MAXIMUM || cp->type == MD_TOPO_JOIN_SADDLE ? 1 : -1;
            all[i] = (cpg_zero_t){ { cp->x[0], cp->x[1], cp->x[2] }, cp->rho, -index };      // taken off
        }
        cpg_bins_iter_t it = cpg_bins_begin(G, &bins, all[i].x, link);
        for (int32_t j; (j = cpg_bins_next(G, &bins, &it)) >= 0;) {
            if (cpg_dist2(all[i].x, all[j].x) > link * link) continue;
            const int a = cpg_find(parent, i), b = cpg_find(parent, j);
            if (a != b) parent[b] = a;
        }
        cpg_bins_add(G, &bins, i, all[i].x, heap);
    }
    // per group, at its root: the sum, whether it reaches rho_min, whether it is of a place
    typedef struct { int sum; bool dense, here; } group_t;
    group_t* group = (group_t*)md_alloc(heap, sizeof(group_t) * n);
    md_memset(group, 0, sizeof(group_t) * n);
    for (int i = 0; i < n; ++i) {
        group_t* g = &group[cpg_find(parent, i)];
        g->sum += all[i].index;
        g->dense |= all[i].rho >= R->ctx->eps;
        g->here |= !places || cpg_bins_near(G, &pbins, places, sizeof(cpg_vec3_t), all[i].x, near, NULL, 0.0) >= 0;
    }
    uint32_t count = 0;
    for (int i = 0; i < n; ++i) {
        const int r = cpg_find(parent, i);
        const group_t* g = &group[r];
        if (g->sum == 0 || !g->dense || !g->here) continue;
        count += r == i;
        if (open) md_array_push(*open, ((cpg_vec3_t){ { all[i].x[0], all[i].x[1], all[i].x[2] } }), heap);
    }
    md_free(heap, group, sizeof(group_t) * n);
    cpg_bins_free(G, &pbins, heap);
    cpg_bins_free(G, &bins, heap);
    md_free(heap, parent, sizeof(int) * n);
    md_free(heap, all, sizeof(cpg_zero_t) * n);
    return count;
}

// Steps 2 to 4 on G, whose lattice is evaluated: R->cps, and the lattice's zeros
static void cpg_run_grid_find(cpg_run_t* R, cpg_grid_t* G, bool nuclei, double p0, double p1, md_array(cpg_zero_t)* zeros) {
    md_allocator_i* heap = R->heap;
    md_topo_gto_info_t* info = &R->info;
    cpg_bins_t found;
    cpg_bins_init(G, &found, heap);
    for (size_t i = 0; i < md_array_size(R->cps); ++i) cpg_bins_add(G, &found, (int32_t)i, R->cps[i].x, heap);
    md_tick_t t0 = md_tick_now();
    cpg_progress_begin(&R->prog, p0 + 0.2 * (p1 - p0));
    if (nuclei) {
        double* rho = (double*)md_alloc(heap, sizeof(double) * MD_MAX(G->num_atoms, 1));
        cpg_run_grid_polish(R, G, G->atom, (size_t)G->num_atoms, DBL_MAX, &found, rho);
        if (!info->cancelled) for (int i = 0; i < G->num_atoms; ++i) G->core[i] = rho[i] < CPG_GRID_CORE_RHO ? CPG_GRID_CORE_H : CPG_GRID_CORE;
        md_free(heap, rho, sizeof(double) * MD_MAX(G->num_atoms, 1));
        info->ms_grid_polish += md_tick_to_milliseconds(md_tick_now() - t0);
        t0 = md_tick_now();
    }
    md_array(cpg_vec3_t) starts = 0;
    cpg_run_grid_candidates(R, G, &starts, zeros);
    info->ms_grid_candidates += md_tick_to_milliseconds(md_tick_now() - t0);
    t0 = md_tick_now();
    cpg_progress_begin(&R->prog, p1);
    cpg_run_grid_polish(R, G, starts, md_array_size(starts), CPG_GRID_NEAR_START, &found, NULL);
    if (nuclei) {
        md_array_shrink(starts, 0);
        cpg_run_grid_expected(R, G, &starts);
        cpg_run_grid_polish(R, G, starts, md_array_size(starts), DBL_MAX, &found, NULL);
    }
    md_array_free(starts, heap);
    cpg_bins_free(G, &found, heap);
    info->ms_grid_polish += md_tick_to_milliseconds(md_tick_now() - t0);
}

// The grid search: fills R->cps, and leaves the lattice in R->grid for the edges
static void cpg_run_sweep_grid(cpg_run_t* R) {
    md_allocator_i* heap = R->heap;
    md_topo_gto_info_t* info = &R->info;
    const md_tick_t t_start = md_tick_now();
    cpg_grid_t* G = (cpg_grid_t*)md_alloc(heap, sizeof(cpg_grid_t));
    md_memset(G, 0, sizeof(*G));
    R->grid = G;
    cpg_run_grid_atoms(R, G);
    G->rho_min = CPG_GRID_SLACK * R->ctx->eps;
    if (G->num_atoms > 0) {
        const double s = R->desc->grid_spacing > 0.0 ? R->desc->grid_spacing : CPG_GRID_SPACING;
        cpg_run_grid_lattice(R, G, s, G->atom, (size_t)G->num_atoms, CPG_GRID_REACH, R->info.domain_pad + 2.0 * CPG_GB * s);
        cpg_progress_begin(&R->prog, 0.75);
        cpg_run_grid_field(R, G, true);
        info->grid_spacing = s;
        info->ms_grid = md_tick_to_milliseconds(md_tick_now() - t_start);
    }
    md_array(cpg_zero_t) zeros = 0;
    md_array(cpg_vec3_t) places = 0;
    if (G->num_atoms > 0 && !cpg_run_cancelled(R)) cpg_run_grid_find(R, G, true, 0.75, 0.95, &zeros);
    if (!cpg_run_cancelled(R)) info->num_grid_open = info->num_grid_refined = cpg_run_grid_check(R, G, zeros, NULL, 0, &places);
    if (info->num_grid_open > 0 && !info->cancelled) {
        // those places again, on a lattice of half the spacing
        const md_tick_t t0 = md_tick_now();
        const size_t np = md_array_size(places);
        cpg_grid_t F = *G;
        F.block = NULL;
        F.f = NULL;
        F.fcap = 0;
        md_memset(&F.atoms, 0, sizeof(F.atoms));
        md_memset(&F.maxima, 0, sizeof(F.maxima));
        md_memset(&F.minima, 0, sizeof(F.minima));
        cpg_run_grid_lattice(R, &F, 0.5 * G->s, places, np, 1.0, 3.0);
        cpg_run_grid_field(R, &F, false);
        info->ms_grid += md_tick_to_milliseconds(md_tick_now() - t0);
        md_array_shrink(zeros, 0);
        if (!cpg_run_cancelled(R)) cpg_run_grid_find(R, &F, false, 0.95, 0.97, &zeros);
        if (!cpg_run_cancelled(R)) info->num_grid_open = cpg_run_grid_check(R, &F, zeros, places, np, NULL);
        cpg_grid_free_lattice(&F, heap);
    }
    md_array_free(places, heap);
    md_array_free(zeros, heap);
    // what is a little below rho_min was for the check only
    size_t n = 0;
    for (size_t i = 0; i < md_array_size(R->cps); ++i) if (R->cps[i].rho >= R->ctx->eps) R->cps[n++] = R->cps[i];
    md_array_shrink(R->cps, n);
    for (int t = 0; t < R->nthreads; ++t) info->num_grid_point_evals += R->workers[t].gw.points;
    info->ms_sweep = md_tick_to_milliseconds(md_tick_now() - t_start);
}

#if MD_ENABLE_GPU
static bool cpg_trace_gpu(cpg_run_t* R, const cpg_cp_t* cps, int ncp, const int* saddles, const int* traces, int ntr,
                          double rho_lo, double rho_hi, int* ends, md_array(int)* cpu_traces);
static void cpg_gpu_keep_free(cpg_run_t* R);
#endif

static bool cpg_run_finish(cpg_run_t* R, md_topo_extremum_graph_t* out_graph, md_topo_gto_info_t* out_info) {
    if (!R->ok) {
        if (out_info) *out_info = R->info;
        return false;
    }
    md_allocator_i* heap = R->heap;
    cpg_ctx_t* ctx = R->ctx;
    cpg_worker_t* workers = R->workers;
    const int nthreads = R->nthreads;
    const md_topo_gto_desc_t* desc = R->desc;
    md_topo_gto_info_t* info = &R->info;
    cpg_cp_t* cps = R->cps;
    cpg_box_t* unres = R->unres;

    // --- deterministic order
    const int ncp = (int)md_array_size(cps);
    if (ncp > 1) qsort(cps, ncp, sizeof(cpg_cp_t), cpg_cp_cmp);

    // --- separatrices -> edges (from saddle to extremum), traced in parallel
    md_array(md_topo_edge_t) edges = 0;
    md_tick_t t_phase = md_tick_now();
    cpg_progress_begin(&R->prog, CPG_PROGRESS_SEPARATRICES);   // the fraction of the paths taken up
    if (desc->trace_separatrices && !info->cancelled) {
        md_array(int) saddles = 0;
        for (int i = 0; i < ncp; ++i) {
            if (cps[i].type == MD_TOPO_SPLIT_SADDLE || cps[i].type == MD_TOPO_JOIN_SADDLE) md_array_push(saddles, i, heap);
        }
        const int ns = (int)md_array_size(saddles);
        if (ns > 0) {
            int* ends = (int*)md_alloc(heap, sizeof(int) * 2 * ns);
            for (int i = 0; i < 2 * ns; ++i) ends[i] = -1;
            // One work item per path. A path can only end at a CP of its target type, so with none of
            // that type there is nothing to trace (a molecule without cage points: every RCP descent
            // would run out to rho_min, the longest paths of all, and give no edge). Descents first:
            // they are the longer ones, which a queue should start early.
            bool has_max = false, has_min = false;
            for (int i = 0; i < ncp; ++i) {
                has_max |= cps[i].type == MD_TOPO_MAXIMUM;
                has_min |= cps[i].type == MD_TOPO_MINIMUM;
            }
            md_array(int) traces = 0;
            for (int pass = 0; pass < 2; ++pass) {
                for (int i = 0; i < ns; ++i) {
                    const bool bcp = cps[saddles[i]].type == MD_TOPO_SPLIT_SADDLE;
                    if (bcp != (pass == 1) || !(bcp ? has_max : has_min)) continue;
                    md_array_push(traces, 2 * i, heap);
                    md_array_push(traces, 2 * i + 1, heap);
                }
            }
            double rho_lo = DBL_MAX, rho_hi = 0.0;
            for (int i = 0; i < ncp; ++i) {
                if (cps[i].type == MD_TOPO_MINIMUM) rho_lo = fmin(rho_lo, cps[i].rho);
                if (cps[i].type == MD_TOPO_MAXIMUM) rho_hi = fmax(rho_hi, cps[i].rho);
            }
            info->num_separatrix_paths = (uint32_t)md_array_size(traces);
            // the GPU sweep's tables and D are still on the device: the paths go there, in fp32; the CPU
            // takes those the GPU cannot (a local AO list beyond its scratch), or all if it fails
            md_array(int) cpu_traces = traces;
            md_array(int) rest = 0;
#if MD_ENABLE_GPU
            if (R->gpu && md_array_size(traces) > 0 &&
                cpg_trace_gpu(R, cps, ncp, saddles, traces, (int)md_array_size(traces), rho_lo, rho_hi, ends, &rest)) {
                cpu_traces = rest;
                info->separatrices_on_gpu = true;
            }
#endif
            const uint32_t num_cpu_traces = (uint32_t)md_array_size(cpu_traces);
            for (int t = 0; t < nthreads; ++t) {
                workers[t].job = CPG_JOB_SEPARATRICES;
                workers[t].grid = R->grid;
                workers[t].cps = cps;
                workers[t].ncp = ncp;
                workers[t].saddles = saddles;
                workers[t].traces = cpu_traces;
                workers[t].ends = ends;
            }
            if (R->grid) {
                cpg_grid_t* G = R->grid;
                G->cps = cps;
                cpg_bins_init(G, &G->maxima, heap);
                cpg_bins_init(G, &G->minima, heap);
                for (int i = 0; i < ncp; ++i) {
                    if (cps[i].type == MD_TOPO_MAXIMUM) cpg_bins_add(G, &G->maxima, i, cps[i].x, heap);
                    if (cps[i].type == MD_TOPO_MINIMUM) cpg_bins_add(G, &G->minima, i, cps[i].x, heap);
                }
            }
            for (int t = 0; t < nthreads; ++t) {
                workers[t].sep_evals = workers[t].sep_aos = workers[t].sep_block_aos = 0;
                workers[t].sep_max_evals = workers[t].sep_open = 0;
                workers[t].sep_rho_lo = rho_lo * (1.0 - 1e-6);
                workers[t].sep_rho_hi = rho_hi * (1.0 + 1e-6);
            }
            // the GPU's are done
            if (num_cpu_traces > 0) cpg_run_loop(R, num_cpu_traces, (double)(md_array_size(traces) - num_cpu_traces), (double)md_array_size(traces));
            md_array_free(rest, heap);
#if MD_ENABLE_GPU
            if (R->gpu) cpg_gpu_keep_free(R);     // its memory is not needed past here
#endif
            uint64_t sep_aos = 0, sep_block_aos = 0;
            for (int t = 0; t < nthreads; ++t) {
                info->num_separatrix_evals += workers[t].sep_evals;
                sep_aos += workers[t].sep_aos;
                sep_block_aos += workers[t].sep_block_aos;
                info->max_separatrix_evals = MD_MAX(info->max_separatrix_evals, workers[t].sep_max_evals);
                info->num_separatrix_open += workers[t].sep_open;
            }
            const uint64_t cpu_evals = info->num_separatrix_evals - (info->separatrices_on_gpu ? info->num_separatrix_evals_gpu : 0);
            info->separatrix_mean_local_aos = cpu_evals ? (double)sep_aos / (double)cpu_evals : 0.0;
            info->separatrix_mean_block_aos = cpu_evals ? (double)sep_block_aos / (double)cpu_evals : 0.0;
            md_array_free(traces, heap);
            cpg_run_cancelled(R);
            for (int i = 0; i < ns; ++i) {
                for (int e = 0; e < 2; ++e) {
                    const int to = ends[2 * i + e];
                    if (to < 0) continue;
                    if (e == 1 && to == ends[2 * i]) continue;
                    md_topo_edge_t edge = { (uint32_t)saddles[i], (uint32_t)to };
                    md_array_push(edges, edge, heap);
                }
            }
            md_free(heap, ends, sizeof(int) * 2 * ns);
        }
        md_array_free(saddles, heap);
    }

    info->ms_separatrices = md_tick_to_milliseconds(md_tick_now() - t_phase);
    t_phase = md_tick_now();

    // --- unresolved cubes -> clusters with their boundary degree (the box also holds whatever certified CPs
    //     lie in it)
    const int nu = (int)md_array_size(unres);
    info->num_unresolved_boxes = (uint32_t)nu;
    if (nu > 0 && !info->cancelled) {
        int* parent = (int*)md_alloc(heap, sizeof(int) * nu);
        for (int i = 0; i < nu; ++i) parent[i] = i;
        for (int i = 0; i < nu; ++i) for (int j = i + 1; j < nu; ++j) {
            bool touch = true;
            for (int k = 0; k < 3; ++k) touch &= fabs(unres[i].c[k] - unres[j].c[k]) <= unres[i].h + unres[j].h + 1e-12;
            if (touch) { const int a = cpg_find(parent, i), b = cpg_find(parent, j); if (a != b) parent[b] = a; }
        }
        for (int i = 0; i < nu; ++i) {
            if (cpg_find(parent, i) != i) continue;
            if (info->num_clusters >= MD_TOPO_GTO_MAX_CLUSTERS) { info->clusters_truncated = true; break; }
            md_topo_gto_cluster_t* cl = &info->clusters[info->num_clusters++];
            double lo[3] = { DBL_MAX, DBL_MAX, DBL_MAX }, hi[3] = { -DBL_MAX, -DBL_MAX, -DBL_MAX }, hmax = 0.0;
            for (int j = 0; j < nu; ++j) {
                if (cpg_find(parent, j) != i) continue;
                cl->num_boxes++;
                hmax = fmax(hmax, unres[j].h);
                for (int k = 0; k < 3; ++k) { lo[k] = fmin(lo[k], unres[j].c[k] - unres[j].h); hi[k] = fmax(hi[k], unres[j].c[k] + unres[j].h); }
            }
            for (int k = 0; k < 3; ++k) { lo[k] -= hmax; hi[k] += hmax; cl->lo[k] = (float)lo[k]; cl->hi[k] = (float)hi[k]; }
            double gmin = 0.0;
            const double deg = cpg_degree(ctx, &workers[0].sc, lo, hi, 32, &gmin);
            cl->degree = (int32_t)lround(deg);
            cl->degree_residual = (float)fabs(deg - (double)cl->degree);
            cl->min_boundary_grad = (float)gmin;
        }
        md_free(heap, parent, sizeof(int) * nu);
    }
    info->ms_clusters = md_tick_to_milliseconds(md_tick_now() - t_phase);

    // --- output graph (also when cancelled: what was certified so far, flagged incomplete)
    md_allocator_i* galloc = out_graph->alloc ? out_graph->alloc : heap;
    md_topo_extremum_graph_free(out_graph);
    out_graph->alloc = galloc;
    if (ncp > 0) {
        out_graph->num_vertices = (uint32_t)ncp;
        out_graph->vertices = (md_topo_vert_t*)md_alloc(galloc, sizeof(md_topo_vert_t) * ncp);
        out_graph->types = (md_topo_critical_point_type_t*)md_alloc(galloc, sizeof(md_topo_critical_point_type_t) * ncp);
        out_graph->vertices_f64 = (md_topo_vert_f64_t*)md_alloc(galloc, sizeof(md_topo_vert_f64_t) * ncp);
        int count[5] = {0};
        for (int i = 0; i < ncp; ++i) {
            out_graph->vertices[i] = (md_topo_vert_t){ (float)cps[i].x[0], (float)cps[i].x[1], (float)cps[i].x[2], (float)cps[i].rho };
            out_graph->types[i] = (md_topo_critical_point_type_t)cps[i].type;
            md_topo_vert_f64_t* v = &out_graph->vertices_f64[i];
            v->x = cps[i].x[0];
            v->y = cps[i].x[1];
            v->z = cps[i].x[2];
            v->value = cps[i].rho;
            for (int k = 0; k < 3; ++k) {
                v->hessian_eigenvalues[k] = cps[i].ev[k];
                for (int j = 0; j < 3; ++j) v->hessian_eigenvectors[k][j] = cps[i].evec[j][k];   // cpg_eigen_sym3: in columns
            }
            count[cps[i].type]++;
        }
        info->poincare_hopf = count[MD_TOPO_MAXIMUM] - count[MD_TOPO_SPLIT_SADDLE] + count[MD_TOPO_JOIN_SADDLE] - count[MD_TOPO_MINIMUM];
        const size_t ne = md_array_size(edges);
        if (ne > 0) {
            out_graph->num_edges = (uint32_t)ne;
            out_graph->edges = (md_topo_edge_t*)md_alloc(galloc, sizeof(md_topo_edge_t) * ne);
            md_memcpy(out_graph->edges, edges, sizeof(md_topo_edge_t) * ne);
        }
    }
    info->complete = (nu == 0) && !info->cancelled && !R->grid;
    info->consistent = R->grid ? info->num_grid_open == 0 && !info->cancelled : info->complete;
    md_array_free(edges, heap);
    if (!info->cancelled) {
        cpg_progress_begin(&R->prog, 1.0);
        cpg_progress_set(&R->prog, 1.0);
    }
    if (out_info) *out_info = *info;
    return !info->cancelled;
}

static void cpg_run_free(cpg_run_t* R) {
    md_allocator_i* heap = R->heap;
    cpg_ctx_t* ctx = R->ctx;
    const md_gto_basis_t* basis = R->desc->basis;
    const int N = ctx->nao;
    for (int t = 0; t < R->nthreads; ++t) {
        md_array_free(R->workers[t].roots, heap);
        cpg_grid_worker_t* gw = &R->workers[t].gw;
        md_array_free(gw->seeds, heap);
        md_array_free(gw->zeros, heap);
        for (int i = 0; i < CPG_BUF_COUNT; ++i) if (gw->buf[i].p) md_free(heap, gw->buf[i].p, gw->buf[i].size);
        cpg_scratch_free(&R->workers[t].sc, N, ctx->nshell, heap);
    }
    md_free(heap, R->workers, sizeof(cpg_worker_t) * R->nthreads);
    if (R->grid) {
        cpg_grid_free(R->grid, ctx->nshell, heap);
        md_free(heap, R->grid, sizeof(cpg_grid_t));
    }
    md_mutex_destroy(&R->prog_mutex);
    md_array_free(R->roots, heap);
    md_array_free(R->kind, heap);
    md_array_free(R->cps, heap);
    md_array_free(R->cur, heap);
    md_array_free(R->nxt, heap);
    md_array_free(R->unres, heap);
#if MD_ENABLE_GPU
    if (R->gpu) cpg_gpu_keep_free(R);
#endif
#if MD_ENABLE_GPU
    if (R->gpu_dmat_own) md_gto_gpu_dmat_destroy(R->gpu_dmat_own, R->gpu_dmat);    // stream-ordered: after the run's kernels
#endif
    if (ctx->dmap) md_free(heap, ctx->dmap, sizeof(int32_t) * (size_t)ctx->dnt * ctx->dnt);
    md_free(heap, ctx->ao_nrm, sizeof(double) * N);
    md_free(heap, ctx->ao_ijk, sizeof(int[3]) * N);
    md_free(heap, ctx->coeff, sizeof(double) * basis->num_primitives);
    md_free(heap, ctx->alpha, sizeof(double) * basis->num_primitives);
    md_free(heap, ctx->shell, sizeof(cpg_shell_t) * ctx->nshell);
    if (ctx->rung_r2) md_free(heap, ctx->rung_r2, sizeof(double) * (size_t)ctx->ncls * CPG_RUNGS);
    md_free(heap, ctx, sizeof(cpg_ctx_t));
}

static bool cpg_check_desc(const md_topo_gto_desc_t* desc, const char* fn) {
    if (!desc->basis || !desc->atom_xyz || !desc->dmat) {
        MD_LOG_ERROR("%s: basis, atom_xyz and dmat are required", fn);
        return false;
    }
    return true;
}

bool md_topo_compute_extremum_graph_gto(md_topo_extremum_graph_t* out_graph, md_topo_gto_info_t* out_info, const md_topo_gto_desc_t* desc) {
    MD_ASSERT(out_graph);
    MD_ASSERT(desc);
    if (!cpg_check_desc(desc, "md_topo_compute_extremum_graph_gto")) return false;
    cpg_run_t R;
    const md_tick_t t_setup = md_tick_now();
    cpg_run_init(&R, desc);
    R.info.ms_setup = md_tick_to_milliseconds(md_tick_now() - t_setup);
    if (R.ok) {
        if (desc->search == MD_TOPO_GTO_SEARCH_GRID) cpg_run_sweep_grid(&R);
        else cpg_run_sweep_cpu(&R);
    }
    const bool res = cpg_run_finish(&R, out_graph, out_info);
    cpg_run_free(&R);
    return res;
}

bool md_topo_gto_reach(md_topo_gto_reach_t* out, const md_topo_gto_desc_t* desc, md_allocator_i* alloc) {
    MD_ASSERT(out);
    MD_ASSERT(desc);
    MD_ASSERT(alloc);
    md_memset(out, 0, sizeof(*out));
    if (!cpg_check_desc(desc, "md_topo_gto_reach")) return false;
    cpg_run_t R;
    const md_tick_t t0 = md_tick_now();
    cpg_run_init(&R, desc);
    bool ok = R.ok;
    if (ok) {
        const cpg_ctx_t* ctx = R.ctx;
        const int NS = ctx->nshell;
        const double h_root = desc->h_root > 0.0 ? desc->h_root : 1.0;
        out->num_shells = (uint32_t)NS;
        out->radius_local = (double*)md_alloc(alloc, sizeof(double) * MD_MAX(1, NS));
        out->radius_far = (double*)md_alloc(alloc, sizeof(double) * MD_MAX(1, NS));
        // as cpg_run_init's meet test (rho2) and its comment: a GPU batch P +- 2.5 hc, a CPU cube's 1.5x enclosure
        out->region_margin = 2.0 * sqrt(3.0) * 2.5 * h_root;
        out->region_margin_cpu = 2.0 * sqrt(3.0) * 1.5 * h_root;
        out->tau = ctx->tau;
        out->screening_rung = (uint32_t)ctx->rung_loc;
        for (int si = 0; si < NS; ++si) {
            out->radius_local[si] = ctx->shell[si].radius_trace;
            out->radius_far[si] = ctx->shell[si].radius;
        }
    }
    cpg_run_free(&R);
    out->ms_setup = md_tick_to_milliseconds(md_tick_now() - t0);
    return ok;
}

void md_topo_gto_reach_free(md_topo_gto_reach_t* reach, md_allocator_i* alloc) {
    if (!reach || !alloc) return;
    if (reach->radius_local) md_free(alloc, reach->radius_local, sizeof(double) * MD_MAX(1, reach->num_shells));
    if (reach->radius_far) md_free(alloc, reach->radius_far, sizeof(double) * MD_MAX(1, reach->num_shells));
    md_memset(reach, 0, sizeof(*reach));
}

#if MD_ENABLE_GPU
// ----------------------------------------------------------------------------------------------- GPU sweep
// The octree levels run on the GPU (src/shaders/topo/topo_gto_cube.slang, fp32 with rigorous rounding
// margins), in batches of the 8 children of each cube that split; the CPU keeps the parts that need
// double precision or are inherently few:
//   * Newton polish and classification of the root cubes the GPU certified (tens to hundreds);
//   * every cube fp32 cannot decide (its gradient lies inside its own rounding noise, or it reached
//     h_min, or the kernels cannot form its coordinates exactly in float): that cube and its subtree
//     go through the CPU level loop above, in double;
//   * the local shell lists (screened per batch against its parent batch's list), separatrices,
//     clusters and the graph (cpg_run_finish).
// The batch lists live on the host and are rebuilt in batch and child order after every level, so the
// result does not depend on scheduling or on how a level is cut into chunks.

typedef struct cpg_gpu_shell_t {
    float    A[3];
    float    r2;            // the separatrices' screening radius squared, rounded up (trace_main only)
    uint32_t prim_offset;
    uint32_t num_prims;
    uint32_t ao_offset;
    uint32_t l_ncart;       // l | ncart << 8
} cpg_gpu_shell_t;

// Mirrors Batch in topo_gto_cube.slang.
typedef struct cpg_gpu_batch_t {
    float    P_h[4];        // parent centre, child half-width
    uint32_t info[4];       // child mask, local AOs, first row, first local shell
    uint32_t info2[4];      // number of local shells, -, -, -
    float    tail[4];       // rho, grad, Hessian tails over the batch region (cpg_gpu_batch_screen)
} cpg_gpu_batch_t;

// Mirrors RootArgs in topo_gto_cube.slang.
typedef struct cpg_gpu_args_t {
    uint32_t num_batches;
    uint32_t num_shells;
    uint32_t num_ao;
    uint32_t num_row_tiles;
    float    eps;
    float    h_min;
    uint32_t chunk_seq;
    uint32_t pad_seq;
    uint32_t dm_nt;             // D in the density's 16 x 16 tiles (md_gto_gpu_dmat): dm_nt tiles per edge
    uint32_t dm_fmt;            // its index's format (md_gto_gpu_dmat_view_t.map_format)
    // separatrix tracer (trace_main)
    uint32_t tr_num_paths;
    uint32_t tr_num_slots;
    uint32_t tr_steps;
    uint32_t tr_n_cap;
    uint32_t tr_num_targets;
    float    tr_eps;
    float    tr_lo, tr_hi;
    md_gpu_addr_t batches;
    md_gpu_addr_t batch_shells;
    md_gpu_addr_t row_tao;
    md_gpu_addr_t row_tiles;
    md_gpu_addr_t shells;
    md_gpu_addr_t alpha;
    md_gpu_addr_t coeff;
    md_gpu_addr_t ao_nrm;
    md_gpu_addr_t ao_ijk;
    md_gpu_addr_t D;
    md_gpu_addr_t phi;
    md_gpu_addr_t dv;
    md_gpu_addr_t ep;
    md_gpu_addr_t outcome;
    md_gpu_addr_t ao_order;
    md_gpu_addr_t dm_map;       // the entries of the tile pairs (I, J), I <= J, in D (gto_dmat_common.slang, dm_fmt)
    md_gpu_addr_t tr_paths;
    md_gpu_addr_t tr_slots;
    md_gpu_addr_t tr_queue;
    md_gpu_addr_t tr_ao;
    md_gpu_addr_t tr_phi;
    md_gpu_addr_t tr_targets;
    md_gpu_addr_t dm_tao;       // per AO: its tiled index
} cpg_gpu_args_t;

// trace_main's records (topo_gto_cube.slang: TracePath, TraceSlot)
typedef struct cpg_gpu_path_t {
    float   o_sign[4];
    float   dir_type[4];
    int32_t result[4];          // end (index in the targets, -1 none), evaluations, steps, status (1 done, 2 to the CPU)
} cpg_gpu_path_t;
typedef struct cpg_gpu_slot_t {
    float   d_len[4];
    float   k1_step[4];
    int32_t info[4];
} cpg_gpu_slot_t;

// What the GPU sweep leaves on the device for the separatrices: the stream and the tables (D is the density's tiles:
// the caller's, or the run's own, R->gpu_dmat).
typedef struct cpg_gpu_keep_t {
    md_gpu_stream_t stream;
    cpg_gpu_args_t  a;
} cpg_gpu_keep_t;

// Layout constants shared with topo_gto_cube.slang.
#define CPG_GPU_PHI_W          376             // floats per row of phi: 47 channels x 8 children
#define CPG_GPU_DV_W           240             // floats per row of dv: 30 x 8
#define CPG_GPU_EP_W           251             // floats per cube of ep
#define CPG_GPU_GEMM_COLS      256             // gemm_main's columns per group (GCJ x 32 >= CPG_GPU_DV_W)
#define CPG_GPU_TAB_CAP        3584            // floats of 1D tables per chunk of shells (ao_main: TAB_CAP)
#define CPG_GPU_DEC_WG         64              // decide_main group size

#define CPG_GPU_SCRATCH_BUDGET (192u << 20)    // bytes of phi + dv per chunk
#define CPG_GPU_MAX_BATCHES    16384u          // per chunk (grid dimensions stay below 65535)
#define CPG_GPU_MAX_TILES      65535u
#define CPG_GPU_DISPATCH_MS    20.0            // target duration of one chunk (four launches)
#define CPG_GPU_OUT_KIND(o)    ((o) & 0xFu)
#define CPG_GPU_OUT_INFLATED   16u
#define CPG_GPU_WHY_CHILDREN   11u             // discarded: split, but no child survived the parent's expansion

// The four stages of the sweep, and the separatrix tracer.
enum { CPG_K_AO, CPG_K_GEMM, CPG_K_EPI, CPG_K_DECIDE, CPG_K_TRACE, CPG_K_COUNT };
static md_gpu_kernel_t k_topo_gto[CPG_K_COUNT] = {0};
static md_gpu_device_t k_topo_gto_device = NULL;

#define CPG_GPU_GEMM_ROWS 64             // gemm_main: rows per group tile

static const char* const k_topo_gto_name[CPG_K_COUNT] = { "ao_main", "gemm_main", "epi_main", "decide_main", "trace_main" };

static void topo_gto_gpu_release(void) {
    for (int i = 0; i < CPG_K_COUNT; ++i) {
        if (k_topo_gto[i]) md_gpu_kernel_destroy(k_topo_gto[i]);
        k_topo_gto[i] = NULL;
    }
    k_topo_gto_device = NULL;
}

// Created by md_topo_gpu_initialize, or on first use. Not synchronised: run one GTO search at a time
// per process, or initialise first.
static bool topo_gto_gpu_ensure(md_gpu_device_t device) {
    if (k_topo_gto_device == device && k_topo_gto[CPG_K_DECIDE]) return true;
    topo_gto_gpu_release();
    const md_gpu_kernel_desc_t kd[CPG_K_COUNT] = {
        md_shader_topo_gto_cube_ao_main_kernel(),
        md_shader_topo_gto_cube_gemm_main_kernel(),
        md_shader_topo_gto_cube_epi_main_kernel(),
        md_shader_topo_gto_cube_decide_main_kernel(),
        md_shader_topo_gto_cube_trace_main_kernel(),
    };
    for (int i = 0; i < CPG_K_COUNT; ++i) {
        k_topo_gto[i] = md_gpu_kernel_create(device, &kd[i]);
        if (!k_topo_gto[i] && i == CPG_K_TRACE) {     // optional: without it the CPU traces the separatrices
            MD_LOG_ERROR("md_topo: failed to create kernel '%s', the separatrices are traced on the CPU: %s", kd[i].label, md_gpu_last_error());
            continue;
        }
        if (!k_topo_gto[i]) {
            MD_LOG_ERROR("md_topo: failed to create kernel '%s': %s", kd[i].label, md_gpu_last_error());
            topo_gto_gpu_release();
            return false;
        }
    }
    k_topo_gto_device = device;
    return true;
}

uint32_t md_topo_gto_gpu_kernel_count(void) { return CPG_K_COUNT; }

bool md_topo_gto_gpu_kernel_info(md_gpu_device_t device, uint32_t i, const char** out_name, md_gpu_kernel_info_t* out_info) {
    if (i >= CPG_K_COUNT || !device || !topo_gto_gpu_ensure(device)) return false;
    if (!k_topo_gto[i]) return false;
    if (out_name) *out_name = k_topo_gto_name[i];
    return out_info ? md_gpu_kernel_info(k_topo_gto[i], out_info) : true;
}

static float cpg_up_f(double x) {
    float f = (float)x;
    if ((double)f < x) f = nextafterf(f, FLT_MAX);
    return f;
}

// Every buffer the kernels read is padded: a compiler may issue a loop's next load ahead of the exit
// test (llvmpipe does), which must not run off the end of an allocation.
#define CPG_GPU_PAD 4096

static bool cpg_gpu_upload(md_gpu_stream_t s, md_gpu_addr_t* out, const void* src, size_t size) {
    *out = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, size + CPG_GPU_PAD).gpu;
    return *out && (size == 0 || md_gpu_upload(s, *out, src, size));
}

// Grow-only device buffer of 'need' elements of 'elem' bytes.
static bool cpg_gpu_reserve(md_gpu_stream_t s, md_gpu_addr_t* buf, size_t* cap, size_t need, size_t elem) {
    if (*buf && need <= *cap) return true;
    if (*buf) md_gpu_free(s, *buf);
    size_t c = *cap + *cap / 2;
    if (c < need) c = need;
    if (c < 64) c = 64;
    *buf = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, c * elem + CPG_GPU_PAD).gpu;
    *cap = *buf ? c : 0;
    return *buf != 0;
}

// A batch: the 8 children (c = P +- hc per axis, child s on the + side of x if s & 1, y if s & 2,
// z if s & 4) of one cube, those in 'mask' to be evaluated, and its shells: a range of the pool, the
// local ones (within the local radius of the batch region P +- 2.5 hc, the union of the children's
// inflated cubes) then the near ones (beyond it, within the far radius; their tails charged to the
// batch), screened when the batch is made from its parent batch's local and near shells. The region lies
// inside its parent's, so a shell beyond the far radius of the parent's is beyond it for the child too.
typedef struct cpg_hbatch_t {
    double   P[3];
    double   hc;
    uint32_t mask;
    uint32_t level;
    uint32_t lsh_cnt;
    uint32_t nsh_cnt;                   // near shells, after the local ones in the pool
    uint32_t nao;                       // local AOs; UINT32_MAX: the kernels cannot form it, the CPU takes it
    size_t   lsh_off;                   // first local shell, in the pool's numbering (pool index + pool base)
    float    tail[3];                   // rho, grad, Hessian tails over the region, rounded up
} cpg_hbatch_t;

static inline bool cpg_is_float(double x) { return (double)(float)x == x; }

// The kernels form the children, their intervals and the inflated intervals in float: P +- j hc / 2,
// j = -5..5, and 1.5 hc. All must be exact.
static bool cpg_gpu_batch_exact(const cpg_hbatch_t* b) {
    if (!cpg_is_float(b->hc) || !cpg_is_float(1.5 * b->hc)) return false;
    for (int k = 0; k < 3; ++k) {
        for (int j = -5; j <= 5; ++j) if (!cpg_is_float(b->P[k] + 0.5 * j * b->hc)) return false;
    }
    return true;
}

// Screens batch b (P, hc, mask and level set) against the candidates pool[cand_off - pool_base ...],
// cand_cnt of them, appends its local and near shells to the pool and sets its tails.
static void cpg_gpu_batch_screen(const cpg_ctx_t* ctx, cpg_hbatch_t* b, md_array(uint32_t)* pool, size_t pool_base,
                                 size_t cand_off, uint32_t cand_cnt, md_array(int8_t)* rung, md_allocator_i* heap) {
    md_array_ensure(*pool, md_array_size(*pool) + cand_cnt, heap);   // the candidates must not move below
    md_array_resize(*rung, cand_cnt, heap);
    b->lsh_off = pool_base + md_array_size(*pool);
    b->lsh_cnt = b->nsh_cnt = 0;
    if (!cpg_gpu_batch_exact(b)) {
        b->nao = UINT32_MAX;
        return;
    }
    const uint32_t* cand = cand_cnt ? *pool + (cand_off - pool_base) : NULL;
    const double hs = 2.5 * b->hc;
    uint32_t n = 0;
    double t[3] = { 0.0, 0.0, 0.0 };
    // a lower bound of the distance: a shell is local unless it surely is beyond the local radius
    for (uint32_t c = 0; c < cand_cnt; ++c) {       // the local shells first
        const uint32_t s = cand[c];
        const cpg_shell_t* cs = &ctx->shell[s];
        double d2 = 0.0;
        for (int k = 0; k < 3; ++k) {
            const double e = fabs(cs->A[k] - b->P[k]) - hs;
            if (e > 0.0) d2 += e * e;
        }
        const int m = cpg_screen_rung(ctx, cs, d2);
        (*rung)[c] = (int8_t)m;
        if (m < 0) {
            md_array_push_no_grow(*pool, s);
            b->lsh_cnt++;
            n += (uint32_t)cs->ncart;
        }
    }
    for (uint32_t c = 0; c < cand_cnt; ++c) {       // then the near ones
        const int m = (*rung)[c];
        if (m <= 0) continue;
        const cpg_shell_t* cs = &ctx->shell[cand[c]];
        md_array_push_no_grow(*pool, cand[c]);
        b->nsh_cnt++;
        for (int k = 0; k < 3; ++k) t[k] += ctx->rung_tau[m] * cs->tw[k];
    }
    b->nao = n;
    // the GPU adds them in float: rounded up, with a relative margin for the sums' own rounding here
    b->tail[0] = cpg_up_f((ctx->tail_rho + t[0]) * (1.0 + 1e-9));
    b->tail[1] = cpg_up_f((ctx->tail_g + t[1]) * (1.0 + 1e-9));
    b->tail[2] = cpg_up_f((ctx->tail_H + t[2]) * (1.0 + 1e-9));
}

// A chunk: the batches q[q0..q1), 'count' of them for the GPU (the others go to the CPU).
typedef struct cpg_gpu_chunk_t {
    size_t        q0, q1;
    size_t        count;
    bool          full;                 // as many GPU batches as the chunk size allowed
    bool          gpu_idle;             // no other GPU work in flight when it was launched
    int           slot;                 // its readback buffer
    uint32_t      seq;                  // what decide_main writes after its outcomes
    md_gpu_sync_t sync;
    md_tick_t     t_launch;
    double        ms_profiled;          // with profiling: its time, every kernel waited for
} cpg_gpu_chunk_t;

static inline cpg_box_t cpg_child_box(const cpg_hbatch_t* b, int s) {
    cpg_box_t box = { { b->P[0] + ((s & 1) ? b->hc : -b->hc), b->P[1] + ((s & 2) ? b->hc : -b->hc), b->P[2] + ((s & 4) ? b->hc : -b->hc) }, b->hc };
    return box;
}

typedef struct cpg_rootkey_t {
    int64_t  g[3];
    uint32_t bit;
    uint32_t idx;
} cpg_rootkey_t;

static int cpg_u64_cmp(const void* pa, const void* pb) {
    const uint64_t a = *(const uint64_t*)pa, b = *(const uint64_t*)pb;
    return a < b ? -1 : (a > b ? 1 : 0);
}

static int cpg_rootkey_cmp(const void* pa, const void* pb) {
    const cpg_rootkey_t* a = (const cpg_rootkey_t*)pa;
    const cpg_rootkey_t* b = (const cpg_rootkey_t*)pb;
    for (int k = 2; k >= 0; --k) {
        if (a->g[k] != b->g[k]) return a->g[k] < b->g[k] ? -1 : 1;
    }
    return a->bit < b->bit ? -1 : (a->bit > b->bit ? 1 : 0);
}

static inline int64_t cpg_floor_div2(int64_t i) { return i >= 0 ? i / 2 : -((-i + 1) / 2); }

// Sweeps R->cur on the GPU. On return R->cur holds the cubes left to the CPU (escalated ones, or, if
// the GPU failed part way, everything not yet decided). Returns false if the GPU could not be used.
static bool cpg_run_sweep_gpu(cpg_run_t* R, md_gpu_stream_t stream) {
    md_gpu_device_t dev = md_gpu_stream_device(stream);
    if (!dev || !topo_gto_gpu_ensure(dev)) return false;
    const md_tick_t t_start = md_tick_now();
    const cpg_ctx_t* ctx = R->ctx;
    md_allocator_i* heap = R->heap;
    const int N = ctx->nao;
    const uint32_t gemm_rows = CPG_GPU_GEMM_ROWS;
    const int NS = ctx->nshell;
    int NP = 0;
    for (int s = 0; s < NS; ++s) {
        const cpg_shell_t* cs = &ctx->shell[s];
        NP = MD_MAX(NP, (int)(cs->prim_offset + cs->num_prims));
        if (cs->l > 4 || (size_t)cs->num_prims * 6 * (20 * (cs->l + 1) + 2) > CPG_GPU_TAB_CAP) {
            MD_LOG_INFO("md_topo_compute_extremum_graph_gto_gpu: a shell (l = %d, %d primitives) exceeds the GPU kernel's tables, using the CPU", cs->l, (int)cs->num_prims);
            return false;
        }
    }

    // --- tables in float. The basis and the atom positions are float to begin with (exact); the
    //     tails are rounded up; D and the normalisation are rounded, which the kernels' error model
    //     accounts for.
    cpg_gpu_shell_t* sh = (cpg_gpu_shell_t*)md_alloc(heap, sizeof(cpg_gpu_shell_t) * NS);
    for (int s = 0; s < NS; ++s) {
        const cpg_shell_t* cs = &ctx->shell[s];
        for (int k = 0; k < 3; ++k) sh[s].A[k] = (float)cs->A[k];
        sh[s].r2 = cpg_up_f(cs->radius_trace * cs->radius_trace * (1.0 + 1e-6));   // trace_main's screen
        sh[s].prim_offset = cs->prim_offset;
        sh[s].num_prims = cs->num_prims;
        sh[s].ao_offset = cs->ao_offset;
        sh[s].l_ncart = (uint32_t)cs->l | ((uint32_t)cs->ncart << 8);
    }
    float* fa = (float*)md_alloc(heap, sizeof(float) * MD_MAX(NP, 1));
    float* fc = (float*)md_alloc(heap, sizeof(float) * MD_MAX(NP, 1));
    for (int p = 0; p < NP; ++p) { fa[p] = (float)ctx->alpha[p]; fc[p] = (float)ctx->coeff[p]; }
    float* fn = (float*)md_alloc(heap, sizeof(float) * N);
    uint32_t* ijk = (uint32_t*)md_alloc(heap, sizeof(uint32_t) * N);
    for (int i = 0; i < N; ++i) {
        fn[i] = (float)ctx->ao_nrm[i];
        ijk[i] = (uint32_t)ctx->ao_ijk[i][0] | ((uint32_t)ctx->ao_ijk[i][1] << 8) | ((uint32_t)ctx->ao_ijk[i][2] << 16);
    }
    // D: the density's tiles on the device, read by tiled index (dm_tao) as gto_dmat_at reads them, a pair they do not
    // keep 0
    md_gto_gpu_dmat_t gdm = cpg_run_gpu_dmat(R, stream);
    md_gto_gpu_dmat_view_t dv = {0};
    md_gto_gpu_dmat_view(&dv, gdm);

    cpg_gpu_args_t a = {0};
    a.num_shells = (uint32_t)NS;
    a.num_ao = (uint32_t)N;
    a.eps = (float)ctx->eps;            // a threshold, not a rigorous quantity
    a.h_min = (float)R->h_min;
    a.dm_nt = dv.nt;
    a.dm_fmt = dv.map_format;
    a.D = dv.tiles;
    a.dm_map = dv.map;
    a.dm_tao = dv.tao;

    bool ok = gdm && cpg_gpu_upload(stream, &a.shells, sh, sizeof(cpg_gpu_shell_t) * NS)
           && cpg_gpu_upload(stream, &a.alpha, fa, sizeof(float) * NP)
           && cpg_gpu_upload(stream, &a.coeff, fc, sizeof(float) * NP)
           && cpg_gpu_upload(stream, &a.ao_nrm, fn, sizeof(float) * N)
           && cpg_gpu_upload(stream, &a.ao_ijk, ijk, sizeof(uint32_t) * N);
    md_free(heap, ijk, sizeof(uint32_t) * N);
    md_free(heap, fn, sizeof(float) * N);
    md_free(heap, fc, sizeof(float) * MD_MAX(NP, 1));
    md_free(heap, fa, sizeof(float) * MD_MAX(NP, 1));
    md_free(heap, sh, sizeof(cpg_gpu_shell_t) * NS);
    if (!ok) MD_LOG_ERROR("md_topo_compute_extremum_graph_gto_gpu: GPU allocation failed: %s", md_gpu_last_error());

    md_array(cpg_box_t)       esc = 0;        // cubes for the CPU, in the order met
    md_array(cpg_box_t)       proots = 0;     // cubes with a certified root, polished after the sweep
    md_array(cpg_hbatch_t)    q = 0;          // batches, first in first out: level by level, each level in
                                              // the order the previous level's outcomes made it
    md_array(uint32_t)        pool = 0;       // local shells of the batches in q, in the same order
    size_t                    pool_base = 0;  // pool numbering of pool[0]
    md_array(cpg_gpu_batch_t) hb = 0;
    md_array(uint32_t)        hsh = 0;        // the chunk's local shells
    md_array(uint32_t)        htile = 0;      // pairs (batch, first row)
    md_array(uint64_t)        hkey = 0;       // (UINT32_MAX - local AOs) << 32 | batch
    md_array(uint32_t)        hord = 0;       // ao_main's batch order
    md_array(int8_t)          rung = 0;       // cpg_gpu_batch_screen's scratch
    // progress: the cubes decided over those plus the subtrees of the cubes in q not yet decided
    double                    pg_done = 0.0, pg_ahead = 0.0;
    cpg_progress_begin(&R->prog, CPG_PROGRESS_GPU);

    // --- root lattice -> batches of 8, children in the lattice's 2x2x2 groups; candidates: every shell
    for (int s = 0; s < NS; ++s) md_array_push(pool, (uint32_t)s, heap);
    {
        const size_t nr = md_array_size(R->cur);
        cpg_rootkey_t* keys = (cpg_rootkey_t*)md_alloc(heap, sizeof(cpg_rootkey_t) * MD_MAX(nr, 1));
        size_t nk = 0;
        for (size_t i = 0; i < nr; ++i) {
            const cpg_box_t* b = &R->cur[i];
            cpg_rootkey_t key = { {0, 0, 0}, 0, (uint32_t)i };
            bool fits = true;
            for (int k = 0; k < 3; ++k) {
                const int64_t I = (int64_t)floor(b->c[k] / (2.0 * b->h));
                const int64_t G = cpg_floor_div2(I);
                const uint32_t bit = (uint32_t)(I - 2 * G);
                const double P = ((double)G + 0.5) * 4.0 * b->h;
                fits &= (P + (bit ? b->h : -b->h)) == b->c[k];
                key.g[k] = G;
                key.bit |= bit << k;
            }
            if (fits) keys[nk++] = key;
            else md_array_push(esc, *b, heap);
        }
        if (nk > 1) qsort(keys, nk, sizeof(cpg_rootkey_t), cpg_rootkey_cmp);
        for (size_t i = 0; i < nk; ) {
            const cpg_box_t* b0 = &R->cur[keys[i].idx];
            cpg_hbatch_t hbt = { .hc = b0->h };
            for (int k = 0; k < 3; ++k) hbt.P[k] = ((double)keys[i].g[k] + 0.5) * 4.0 * b0->h;
            size_t j = i;
            while (j < nk && keys[j].g[0] == keys[i].g[0] && keys[j].g[1] == keys[i].g[1] && keys[j].g[2] == keys[i].g[2] && R->cur[keys[j].idx].h == b0->h) {
                hbt.mask |= 1u << keys[j].bit;
                j++;
            }
            cpg_gpu_batch_screen(ctx, &hbt, &pool, pool_base, 0, (uint32_t)NS, &rung, heap);
            md_array_push(q, hbt, heap);
            pg_ahead += md_popcnt32(hbt.mask) * cpg_subtree_size(hbt.hc);
            i = j;
        }
        md_free(heap, keys, sizeof(cpg_rootkey_t) * MD_MAX(nr, 1));
        md_array_shrink(R->cur, 0);
    }

    // --- device scratch, grown on demand. One set: the stream orders a chunk's uploads and kernels after
    //     the previous chunk's. Only the readback is double, as the host reads one chunk's outcomes
    //     while the next chunk runs.
    md_gpu_addr_t d_batches = 0, d_pool = 0, d_row_ao = 0, d_tiles = 0, d_phi = 0, d_dv = 0, d_ep = 0, d_out = 0, d_ord = 0;
    size_t c_batches = 0, c_pool = 0, c_row_ao = 0, c_tiles = 0, c_phi = 0, c_dv = 0, c_ep = 0, c_out = 0, c_ord = 0;
    md_gpu_mem_t h_out[2] = { {0}, {0} };
    size_t c_hout[2] = { 0, 0 };
    const size_t float_cap = CPG_GPU_SCRATCH_BUDGET / sizeof(float);   // phi + dv per chunk
    const bool profile = R->desc->profile_gpu_kernels;   // one chunk at a time, every kernel waited for and timed
    // Two chunks in flight: while the GPU runs one, the host reads the other's outcomes, makes and screens
    // the batches they split into, and builds and launches the next chunk. Chunks follow q, so they run
    // on across level boundaries. The order everything is decided in is q's, whatever the chunks.
    const int depth = profile ? 1 : 2;
    cpg_gpu_chunk_t fl[2];
    int nfl = 0, slot = 0;
    size_t chunk = 16;                    // GPU batches per chunk, adapted to CPG_GPU_DISPATCH_MS
    // Chunk numbers: never 0, and different from run to run, so a readback buffer's old or uninitialised
    // contents are not taken for a chunk's (one chance in 2^32).
    uint32_t chunk_seq = (uint32_t)md_tick_now() * 2654435761u | 1u;
    size_t qd = 0, qh = 0;                // q[qd..qh) launched, not yet decided; q[qh..] not launched
    uint32_t num_levels = 0;
    bool have_prev_done = false;          // when the previous GPU chunk completed, if seen to the tick
    md_tick_t t_prev_done = 0;

    while (ok) {
        if (cpg_run_cancelled(R)) break;

        // --- launch while there is room in flight and batches to launch
        while (ok && nfl < depth && qh < md_array_size(q)) {
            const md_tick_t t_form = md_tick_now();
            md_array_shrink(hb, 0);
            md_array_shrink(hsh, 0);
            md_array_shrink(htile, 0);
            const size_t nq = md_array_size(q);
            size_t b = qh, rows = 0, tiles = 0, count = 0;
            for (; b < nq && count < chunk && count < CPG_GPU_MAX_BATCHES; ++b) {
                const cpg_hbatch_t* bt = &q[b];
                if (bt->nao == UINT32_MAX) continue;
                const uint32_t n = bt->nao;
                const size_t nt = (n + gemm_rows - 1) / gemm_rows;
                if (count > 0 && ((rows + n) * (CPG_GPU_PHI_W + CPG_GPU_DV_W) > float_cap || tiles + nt > CPG_GPU_MAX_TILES)) break;
                cpg_gpu_batch_t g = { { (float)bt->P[0], (float)bt->P[1], (float)bt->P[2], (float)bt->hc },
                                      { bt->mask, n, (uint32_t)rows, (uint32_t)md_array_size(hsh) },
                                      { bt->lsh_cnt, 0, 0, 0 },
                                      { bt->tail[0], bt->tail[1], bt->tail[2], 0.0f } };
                R->info.screening_tail_max = fmax(R->info.screening_tail_max, (double)bt->tail[2]);
                md_array_push(hb, g, heap);
                const uint32_t* ls = pool + (bt->lsh_off - pool_base);
                md_array_push_array(hsh, ls, bt->lsh_cnt, heap);   // rows (AO per row) are laid out by ao_main
                for (uint32_t r0 = 0; r0 < n; r0 += gemm_rows) {
                    md_array_push(htile, (uint32_t)count, heap);
                    md_array_push(htile, r0, heap);
                }
                rows += n;
                tiles += nt;
                count++;
                R->info.gpu_gemm_flop += (double)nt * 2.0 * gemm_rows * (double)CPG_GPU_GEMM_COLS * (double)((n + 15) / 16 * 16);
            }
            cpg_gpu_chunk_t ch = { qh, b, count, count == chunk, true, slot, 0, md_gpu_sync_none(), 0, 0.0 };
            for (int i = 0; i < nfl; ++i) ch.gpu_idle &= fl[i].count == 0;
            if (count > 0) {
                R->info.num_gpu_batches += count;
                R->info.num_gpu_rows += rows;
                const size_t nsh = md_array_size(hsh);
                // ao_main's groups take the batches largest first: a dispatch lasts until its slowest
                // group ends, and the small ones fill in behind the large ones
                md_array_resize(hkey, count, heap);
                md_array_resize(hord, count, heap);
                for (size_t i = 0; i < count; ++i) hkey[i] = ((uint64_t)(UINT32_MAX - hb[i].info[1]) << 32) | (uint64_t)i;
                qsort(hkey, count, sizeof(uint64_t), cpg_u64_cmp);
                for (size_t i = 0; i < count; ++i) hord[i] = (uint32_t)(hkey[i] & UINT32_MAX);
                ok = cpg_gpu_reserve(stream, &d_batches, &c_batches, count, sizeof(cpg_gpu_batch_t))
                  && cpg_gpu_reserve(stream, &d_pool, &c_pool, MD_MAX(nsh, 1), sizeof(uint32_t))
                  && cpg_gpu_reserve(stream, &d_row_ao, &c_row_ao, MD_MAX(rows, 1), sizeof(uint32_t))
                  && cpg_gpu_reserve(stream, &d_tiles, &c_tiles, MD_MAX(tiles, 1), 2 * sizeof(uint32_t))
                  && cpg_gpu_reserve(stream, &d_phi, &c_phi, MD_MAX(rows, 1), CPG_GPU_PHI_W * sizeof(float))
                  && cpg_gpu_reserve(stream, &d_dv, &c_dv, MD_MAX(rows, 1), CPG_GPU_DV_W * sizeof(float))
                  && cpg_gpu_reserve(stream, &d_ep, &c_ep, 8 * count, CPG_GPU_EP_W * sizeof(float))
                  && cpg_gpu_reserve(stream, &d_out, &c_out, 8 * count + 1, sizeof(uint32_t))
                  && cpg_gpu_reserve(stream, &d_ord, &c_ord, count, sizeof(uint32_t));
                if (ok && (!h_out[slot].gpu || c_hout[slot] < 8 * count + 1)) {
                    if (h_out[slot].gpu) md_gpu_free(stream, h_out[slot].gpu);
                    c_hout[slot] = MD_MAX(8 * count + 1, c_hout[slot] + c_hout[slot] / 2);
                    h_out[slot] = md_gpu_malloc(stream, MD_GPU_MEM_HOST_READ, c_hout[slot] * sizeof(uint32_t));
                    ok = h_out[slot].gpu && h_out[slot].cpu;
                }
                const md_tick_t tu = md_tick_now();
                ok = ok && md_gpu_upload(stream, d_batches, hb, count * sizeof(cpg_gpu_batch_t))
                        && (nsh == 0 || md_gpu_upload(stream, d_pool, hsh, nsh * sizeof(uint32_t)))
                        && (tiles == 0 || md_gpu_upload(stream, d_tiles, htile, tiles * 2 * sizeof(uint32_t)))
                        && md_gpu_upload(stream, d_ord, hord, count * sizeof(uint32_t));
                if (!ok) break;
                a.num_batches = (uint32_t)count;
                a.num_row_tiles = (uint32_t)tiles;
                a.batches = d_batches;
                a.batch_shells = d_pool;
                a.row_tao = d_row_ao;
                a.row_tiles = d_tiles;
                a.phi = d_phi;
                a.dv = d_dv;
                a.ep = d_ep;
                a.outcome = d_out;
                chunk_seq += 2;                     // stays odd, so never 0
                a.chunk_seq = ch.seq = chunk_seq;
                a.ao_order = d_ord;
                // in order; a zero grid is skipped
                const struct { md_gpu_kernel_t k; md_gpu_grid_t grid; double* ms; } launch[] = {
                    { k_topo_gto[CPG_K_AO],     md_gpu_grid((uint32_t)count, 1, 1),                                      &R->info.ms_gpu_ao },
                    { k_topo_gto[CPG_K_GEMM],   md_gpu_grid((uint32_t)tiles, 1, 1),                                      &R->info.ms_gpu_gemm },
                    { k_topo_gto[CPG_K_EPI],    md_gpu_grid((uint32_t)((count + 1) / 2), 1, 1),                          &R->info.ms_gpu_epilogue },  // two batches per group
                    { k_topo_gto[CPG_K_DECIDE], md_gpu_grid((uint32_t)((8 * count + CPG_GPU_DEC_WG - 1) / CPG_GPU_DEC_WG), 1, 1), &R->info.ms_gpu_decide },
                };
                for (size_t k = 0; k < sizeof(launch) / sizeof(launch[0]) && ok; ++k) {
                    if (launch[k].grid.x == 0) continue;
                    if (profile) md_gpu_stream_sync(stream);      // uploads and the previous kernel are not this kernel's time
                    const md_tick_t tk = md_tick_now();
                    ok = md_gpu_launch(stream, launch[k].k, launch[k].grid, &a, sizeof(a));
                    if (profile && ok) {
                        md_gpu_stream_sync(stream);
                        *launch[k].ms += md_tick_to_milliseconds(md_tick_now() - tk);
                    }
                    R->info.num_gpu_dispatches++;
                }
                ok = ok && md_gpu_copy(stream, h_out[slot].gpu, d_out, (8 * count + 1) * sizeof(uint32_t));
                if (!ok) break;
                ch.sync = md_gpu_stream_record(stream);
                if (profile) {
                    md_gpu_sync_wait(ch.sync);
                    ch.ms_profiled = md_tick_to_milliseconds(md_tick_now() - tu);
                    R->info.ms_sweep_gpu_wait += ch.ms_profiled;
                }
            }
            ch.t_launch = md_tick_now();
            R->info.ms_sweep_host_launch += md_tick_to_milliseconds(ch.t_launch - t_form) - ch.ms_profiled;
            fl[nfl++] = ch;
            slot ^= 1;
            qh = b;
        }
        if (!ok || nfl == 0) break;

        // --- the oldest chunk in flight
        const cpg_gpu_chunk_t c = fl[0];
        if (c.count > 0) {
            const bool was_done = md_gpu_sync_is_complete(c.sync);
            const md_tick_t tw = md_tick_now();
            if (!was_done) md_gpu_sync_wait(c.sync);
            const md_tick_t t1 = md_tick_now();
            if (!profile) R->info.ms_sweep_gpu_wait += md_tick_to_milliseconds(t1 - tw);
            // The chunk size adapts to a target time per chunk on the GPU (TDR on Windows trips at 2 s,
            // and a long chunk starves rendering on the same GPU); results do not depend on it. A chunk's
            // time runs from its launch, or from the previous chunk's completion if it was queued behind
            // it. Had it completed before the host came to wait, that is only an upper bound, enough to
            // grow the chunk but not to shrink it.
            if (c.full) {
                double est;
                bool exact;
                if (profile) {
                    est = c.ms_profiled;
                    exact = true;
                } else {
                    md_tick_t from = c.t_launch;
                    exact = !was_done;
                    if (!c.gpu_idle) {
                        if (have_prev_done && t_prev_done > from) from = t_prev_done;
                        else if (!have_prev_done) exact = false;
                    }
                    est = md_tick_to_milliseconds(t1 - from);
                }
                const double f = est > 0.0 ? CPG_GPU_DISPATCH_MS / est : 2.0;
                if (exact || f > 1.0) chunk = (size_t)MD_CLAMP((double)chunk * MD_CLAMP(f, 0.25, 2.0), 1.0, (double)CPG_GPU_MAX_BATCHES);
            }
            have_prev_done = !was_done && !profile;
            t_prev_done = t1;
        }

        // --- its outcomes in batch and child order: certified roots (polished later), splits, the rest to the CPU
        const uint32_t* out = c.count > 0 ? (const uint32_t*)h_out[c.slot].cpu : NULL;
        // A wait returns on a lost device too (md_gpu_sync_wait cannot fail), and the readback then still
        // holds an older chunk's outcomes, which would be taken for this one's: decided cubes lost, or
        // roots that were never certified. decide_main writes the chunk's number after its outcomes; on a
        // mismatch this chunk and everything after it go to the CPU (q[qd..], below the loop).
        if (out && out[8 * c.count] != c.seq) {
            MD_LOG_ERROR("md_topo_compute_extremum_graph_gto_gpu: a chunk's outcomes did not arrive (device lost?)");
            ok = false;
            break;
        }
        const md_tick_t t_out = md_tick_now();
        size_t gi = 0;
        for (size_t bi = c.q0; bi < c.q1; ++bi) {
            const cpg_hbatch_t bt = q[bi];      // a copy: the children made below grow q
            num_levels = MD_MAX(num_levels, bt.level + 1);
            pg_done += md_popcnt32(bt.mask);
            pg_ahead -= md_popcnt32(bt.mask) * cpg_subtree_size(bt.hc);
            if (bt.nao == UINT32_MAX) {
                for (int s = 0; s < 8; ++s) if (bt.mask & (1u << s)) md_array_push(esc, cpg_child_box(&bt, s), heap);
                continue;
            }
            MD_ASSERT(gi < c.count);
            for (int s = 0; s < 8; ++s) {
                if (!(bt.mask & (1u << s))) continue;
                const cpg_box_t box = cpg_child_box(&bt, s);
                const uint32_t o = out[gi * 8 + s];
                R->info.num_box_evals++;
                R->info.num_gpu_box_evals++;
                if (o & CPG_GPU_OUT_INFLATED) R->info.num_inflated_evals++;
                switch (CPG_GPU_OUT_KIND(o)) {
                case 0:
                    if (((o >> 8) & 0xFFu) == CPG_GPU_WHY_CHILDREN) R->info.num_children_skipped += 8;
                    break;
                case 1:
                    md_array_push(proots, box, heap);
                    break;
                case 2: {
                    // the children the cube's own expansion could not exclude (topo_gto_cube.slang: child_excluded)
                    const uint32_t cm = (o >> 16) & 0xFFu;
                    for (int k = 0; k < 8; ++k) R->info.num_children_skipped += (cm >> k) & 1u ? 0 : 1;
                    if (cm) {
                        cpg_hbatch_t child = { .P = { box.c[0], box.c[1], box.c[2] }, .hc = 0.5 * box.h, .mask = cm, .level = bt.level + 1 };
                        cpg_gpu_batch_screen(ctx, &child, &pool, pool_base, bt.lsh_off, bt.lsh_cnt + bt.nsh_cnt, &rung, heap);
                        md_array_push(q, child, heap);
                        pg_ahead += md_popcnt32(cm) * cpg_subtree_size(child.hc);
                    }
                    break;
                }
                default:
                    md_array_push(esc, box, heap);
                    break;
                }
            }
            gi++;
        }
        R->info.ms_sweep_host_outcomes += md_tick_to_milliseconds(md_tick_now() - t_out);
        cpg_progress_set(&R->prog, pg_done / (pg_done + MD_MAX(pg_ahead, 0.0)));
        qd = c.q1;
        fl[0] = fl[1];
        nfl--;

        // --- drop the decided batches and their shells once they are most of q
        if (qd >= 4096 && 2 * qd >= md_array_size(q)) {
            const size_t nq = md_array_size(q) - qd;
            memmove(q, q + qd, nq * sizeof(cpg_hbatch_t));
            md_array_shrink(q, nq);
            for (int i = 0; i < nfl; ++i) { fl[i].q0 -= qd; fl[i].q1 -= qd; }
            qh -= qd;
            qd = 0;
            const size_t base = nq > 0 ? q[0].lsh_off : pool_base + md_array_size(pool);
            const size_t drop = base - pool_base;
            memmove(pool, pool + drop, (md_array_size(pool) - drop) * sizeof(uint32_t));
            md_array_shrink(pool, md_array_size(pool) - drop);
            pool_base = base;
        }
    }
    if (!ok) {
        const char* why = md_gpu_last_error();
        MD_LOG_ERROR("md_topo_compute_extremum_graph_gto_gpu: GPU sweep failed, the CPU takes over%s%s", why ? ": " : "", why ? why : "");
    }
    if (nfl > 0) md_gpu_stream_sync(stream);     // left with work in flight: let it end before its buffers go
    R->info.num_levels += num_levels;

    // --- the certified roots: Newton in double on every worker, then accepted in the order they were met
    const size_t npr = md_array_size(proots);
    if (npr > 0) {
        const md_tick_t tp = md_tick_now();
        cpg_polish_t* pres = (cpg_polish_t*)md_alloc(heap, sizeof(cpg_polish_t) * npr);
        for (size_t i = 0; i < npr; ++i) pres[i].r = -1;   // left so if cancelled: the CPU takes the cube
        cpg_progress_begin(&R->prog, CPG_PROGRESS_POLISH);
        for (int t = 0; t < R->nthreads; ++t) {
            R->workers[t].job = CPG_JOB_POLISH;
            R->workers[t].pboxes = proots;
            R->workers[t].pres = pres;
        }
        cpg_run_loop(R, (uint32_t)npr, 0.0, (double)npr);
        for (size_t i = 0; i < npr; ++i) {
            if (pres[i].r == 1) cpg_run_accept(R, &pres[i].cp);
            else if (pres[i].r < 0) md_array_push(esc, proots[i], heap);   // Newton failed despite the certificate
        }
        md_free(heap, pres, sizeof(cpg_polish_t) * npr);
        R->info.ms_sweep_polish += md_tick_to_milliseconds(md_tick_now() - tp);
    }

    // whatever is left (escalated, or not reached if the GPU failed or was cancelled) goes to the CPU loop
    R->info.num_escalated_boxes = (uint32_t)md_array_size(esc);
    for (size_t bi = qd; bi < md_array_size(q); ++bi) {
        for (int s = 0; s < 8; ++s) if (q[bi].mask & (1u << s)) md_array_push(esc, cpg_child_box(&q[bi], s), heap);
    }
    md_array_free(R->cur, heap);
    R->cur = esc;

    md_gpu_addr_t bufs[] = { d_batches, d_pool, d_row_ao, d_tiles, d_phi, d_dv, d_ep, d_out, d_ord, h_out[0].gpu, h_out[1].gpu };
    for (size_t i = 0; i < sizeof(bufs) / sizeof(bufs[0]); ++i) if (bufs[i]) md_gpu_free(stream, bufs[i]);
    // the tables and D stay for the separatrices (trace_main), if the sweep ran on the GPU
    {
        cpg_gpu_args_t keep = {0};
        keep.num_shells = a.num_shells;
        keep.num_ao = a.num_ao;
        keep.dm_nt = a.dm_nt;
        keep.dm_fmt = a.dm_fmt;
        keep.shells = a.shells; keep.alpha = a.alpha; keep.coeff = a.coeff; keep.ao_nrm = a.ao_nrm; keep.ao_ijk = a.ao_ijk;
        keep.D = a.D; keep.dm_map = a.dm_map; keep.dm_tao = a.dm_tao;     // the density's tiles: not the keep's
        if (ok && keep.shells && keep.D && k_topo_gto[CPG_K_TRACE] && R->desc->trace_separatrices) {
            cpg_gpu_keep_t* kp = (cpg_gpu_keep_t*)md_alloc(heap, sizeof(cpg_gpu_keep_t));
            kp->stream = stream;
            kp->a = keep;
            R->gpu = kp;
        } else {
            md_gpu_addr_t kb[] = { keep.shells, keep.alpha, keep.coeff, keep.ao_nrm, keep.ao_ijk };
            for (size_t i = 0; i < sizeof(kb) / sizeof(kb[0]); ++i) if (kb[i]) md_gpu_free(stream, kb[i]);
        }
    }
    md_array_free(proots, heap);
    md_array_free(q, heap);
    md_array_free(pool, heap);
    md_array_free(hb, heap);
    md_array_free(hsh, heap);
    md_array_free(htile, heap);
    md_array_free(hkey, heap);
    md_array_free(hord, heap);
    md_array_free(rung, heap);
    R->info.ms_sweep += md_tick_to_milliseconds(md_tick_now() - t_start);
    return ok;
}

// --------------------------------------------------------------------------------------- separatrices
// The sweep's tables, kept on the device for trace_main (D is R->gpu_dmat, freed with the run if its own).
static void cpg_gpu_keep_free(cpg_run_t* R) {
    cpg_gpu_keep_t* G = (cpg_gpu_keep_t*)R->gpu;
    const md_gpu_addr_t kb[] = { G->a.shells, G->a.alpha, G->a.coeff, G->a.ao_nrm, G->a.ao_ijk };
    for (size_t i = 0; i < sizeof(kb) / sizeof(kb[0]); ++i) if (kb[i]) md_gpu_free(G->stream, kb[i]);
    md_free(R->heap, G, sizeof(cpg_gpu_keep_t));
    R->gpu = NULL;
}

#define CPG_TRACE_SLOTS      1024     // paths in flight (one group each)
#ifndef CPG_TRACE_SCRATCH
#define CPG_TRACE_SCRATCH    (64ull << 20)   // bytes of local AO lists and values over all slots
#endif
#define CPG_TRACE_DISPATCH_MS 20.0    // target time per dispatch (CPG_GPU_DISPATCH_MS's reasons)
#define CPG_TRACE_MAX_STEPS  20000    // trace_main's max_steps

// Traces the paths traces[0..ntr) (cpg_run_finish's encoding: 2 saddle + end) with trace_main, the same
// integration as cpg_trace in fp32, and writes their ends. A path whose local AOs exceed a slot's scratch
// is appended to cpu_traces. Returns false if the GPU failed (nothing written; the CPU traces them all).
// Each path's arithmetic is fixed (the slot that traces it and the dispatches it spans do not change it),
// so the result is deterministic on a given device.
static bool cpg_trace_gpu(cpg_run_t* R, const cpg_cp_t* cps, int ncp, const int* saddles, const int* traces, int ntr,
                          double rho_lo, double rho_hi, int* ends, md_array(int)* cpu_traces) {
    cpg_gpu_keep_t* G = (cpg_gpu_keep_t*)R->gpu;
    md_gpu_stream_t stream = G->stream;
    md_allocator_i* heap = R->heap;
    md_gpu_device_t dev = md_gpu_stream_device(stream);
    if (!dev || !topo_gto_gpu_ensure(dev) || !k_topo_gto[CPG_K_TRACE]) return false;

    // the CPs a path can end at, in the order of cps (a path within reach of two takes the first, as cpg_trace does)
    int* tmap = (int*)md_alloc(heap, sizeof(int) * MD_MAX(ncp, 1));
    float* tg = (float*)md_alloc(heap, sizeof(float) * 4 * MD_MAX(ncp, 1));
    int nt = 0;
    for (int i = 0; i < ncp; ++i) {
        if (cps[i].type != MD_TOPO_MAXIMUM && cps[i].type != MD_TOPO_MINIMUM) continue;
        for (int k = 0; k < 3; ++k) tg[4 * nt + k] = (float)cps[i].x[k];
        tg[4 * nt + 3] = (float)cps[i].type;
        tmap[nt++] = i;
    }
    cpg_gpu_path_t* hp = (cpg_gpu_path_t*)md_alloc(heap, sizeof(cpg_gpu_path_t) * ntr);
    for (int t = 0; t < ntr; ++t) {
        const int i = traces[t] / 2, e = traces[t] % 2;
        const cpg_cp_t* cp = &cps[saddles[i]];
        const bool bcp = cp->type == MD_TOPO_SPLIT_SADDLE;
        const int col = bcp ? 2 : 0;                    // as job 1 (cpg_worker_run)
        for (int k = 0; k < 3; ++k) {
            hp[t].o_sign[k] = (float)cp->x[k];
            hp[t].dir_type[k] = (float)((e ? -1.0 : 1.0) * cp->evec[k][col]);
        }
        hp[t].o_sign[3] = bcp ? 1.0f : -1.0f;
        hp[t].dir_type[3] = (float)(bcp ? MD_TOPO_MAXIMUM : MD_TOPO_MINIMUM);
        hp[t].result[0] = -1; hp[t].result[1] = hp[t].result[2] = hp[t].result[3] = 0;
    }
    const uint32_t S = (uint32_t)MD_MIN(ntr, CPG_TRACE_SLOTS);
    // a point's local AOs: at most local_ao_bound; the scratch takes that many per slot if it fits
    uint32_t n_cap = (uint32_t)MD_MIN((uint32_t)R->ctx->nao, MD_MAX(R->info.local_ao_bound, 1u));
    n_cap = (uint32_t)MD_MIN((uint64_t)n_cap, CPG_TRACE_SCRATCH / ((uint64_t)S * (sizeof(uint32_t) + 4 * sizeof(float))));
    cpg_gpu_slot_t* hs = (cpg_gpu_slot_t*)md_alloc(heap, sizeof(cpg_gpu_slot_t) * S);
    md_memset(hs, 0, sizeof(cpg_gpu_slot_t) * S);
    for (uint32_t s = 0; s < S; ++s) hs[s].info[0] = -1;
    const uint32_t q0[2] = { 0, 0 };

    cpg_gpu_args_t a = G->a;
    a.eps = (float)R->ctx->eps;
    a.tr_num_paths = (uint32_t)ntr;
    a.tr_num_slots = S;
    a.tr_n_cap = n_cap;
    a.tr_num_targets = (uint32_t)nt;
    a.tr_eps = (float)R->ctx->eps;
    a.tr_lo = (float)(rho_lo * (1.0 - 1e-6));   // as the workers' sep_rho_lo / hi; a margin far above fp32's rounding
    a.tr_hi = (float)(rho_hi * (1.0 + 1e-6));
    if (rho_lo == DBL_MAX) a.tr_lo = 0.0f;      // no cage point: no descent is traced
    md_gpu_mem_t hq = md_gpu_malloc(stream, MD_GPU_MEM_HOST_READ, 2 * sizeof(uint32_t));
    md_gpu_mem_t hr = md_gpu_malloc(stream, MD_GPU_MEM_HOST_READ, sizeof(cpg_gpu_path_t) * ntr);
    bool ok = hq.gpu && hq.cpu && hr.gpu && hr.cpu
           && cpg_gpu_upload(stream, &a.tr_paths, hp, sizeof(cpg_gpu_path_t) * ntr)
           && cpg_gpu_upload(stream, &a.tr_slots, hs, sizeof(cpg_gpu_slot_t) * S)
           && cpg_gpu_upload(stream, &a.tr_queue, q0, sizeof(q0))
           && cpg_gpu_upload(stream, &a.tr_targets, tg, sizeof(float) * 4 * MD_MAX(nt, 1));
    if (ok) {
        a.tr_ao = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, (size_t)S * n_cap * sizeof(uint32_t) + CPG_GPU_PAD).gpu;
        a.tr_phi = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, (size_t)S * n_cap * 4 * sizeof(float) + CPG_GPU_PAD).gpu;
        ok = a.tr_ao && a.tr_phi;
    }
    md_free(heap, hs, sizeof(cpg_gpu_slot_t) * S);
    md_free(heap, hp, sizeof(cpg_gpu_path_t) * ntr);
    md_free(heap, tg, sizeof(float) * 4 * MD_MAX(ncp, 1));

    // Dispatches of tr_steps steps per slot, sized to a target time, until every path has ended. A slot
    // takes at most ceil(ntr / S) paths of at most CPG_TRACE_MAX_STEPS steps each: past that the GPU is
    // not making progress (a lost device leaves the readback as it was), and the CPU takes over.
    const uint64_t step_budget = ((uint64_t)(ntr + S - 1) / S + 1) * (CPG_TRACE_MAX_STEPS + 1);
    uint64_t steps_issued = 0;
    uint32_t steps = 4, done = 0, dispatches = 0;
    const md_tick_t t_start = md_tick_now();
    const double frac[3] = { 0.5, 0.9, 0.99 };
    int nfrac = 0;
    while (ok) {
        if (cpg_run_cancelled(R)) break;
        a.tr_steps = steps;
        const md_tick_t t0 = md_tick_now();
        ok = md_gpu_launch(stream, k_topo_gto[CPG_K_TRACE], md_gpu_grid(S, 1, 1), &a, sizeof(a))
          && md_gpu_copy(stream, hq.gpu, a.tr_queue, 2 * sizeof(uint32_t));
        if (!ok) break;
        md_gpu_stream_sync(stream);
        dispatches++;
        steps_issued += steps;
        const double ms = md_tick_to_milliseconds(md_tick_now() - t0);
        done = ((const volatile uint32_t*)hq.cpu)[1];
        cpg_progress_set(&R->prog, (double)done / (double)ntr);
        while (nfrac < 3 && (double)done >= frac[nfrac] * ntr)
            R->info.ms_separatrix_gpu_ended[nfrac++] = md_tick_to_milliseconds(md_tick_now() - t_start);
        if (done >= (uint32_t)ntr) break;
        if (steps_issued > step_budget) {
            MD_LOG_ERROR("md_topo_compute_extremum_graph_gto_gpu: the separatrices made no progress on the GPU (device lost?), the CPU traces them");
            ok = false;
            break;
        }
        const double f = ms > 0.0 ? CPG_TRACE_DISPATCH_MS / ms : 2.0;
        steps = (uint32_t)MD_CLAMP((double)steps * MD_CLAMP(f, 0.25, 2.0), 1.0, 4096.0);
    }
    ok = ok && md_gpu_copy(stream, hr.gpu, a.tr_paths, sizeof(cpg_gpu_path_t) * ntr);
    if (ok) md_gpu_stream_sync(stream);
    if (!ok) {
        const char* why = md_gpu_last_error();
        MD_LOG_ERROR("md_topo_compute_extremum_graph_gto_gpu: GPU separatrices failed, the CPU traces them%s%s", why ? ": " : "", why ? why : "");
    } else {
        const cpg_gpu_path_t* res = (const cpg_gpu_path_t*)hr.cpu;
        uint64_t evals = 0;
        for (int t = 0; t < ntr; ++t) {
            const int32_t* r = res[t].result;
            if (r[3] == 2) {
                md_array_push(*cpu_traces, traces[t], heap);
                continue;
            }
            evals += (uint64_t)MD_MAX(r[1], 0);
            if (r[3] != 1) continue;               // cancelled before it ended
            const int end = r[0] >= 0 && r[0] < nt ? tmap[r[0]] : -1;
            ends[traces[t]] = end;
            R->info.max_separatrix_evals = MD_MAX(R->info.max_separatrix_evals, (uint32_t)MD_MAX(r[1], 0));
            if (end < 0) R->info.num_separatrix_open++;
        }
        R->info.num_separatrix_evals += evals;
        R->info.num_separatrix_evals_gpu = evals;
        R->info.num_separatrix_cpu_paths = (uint32_t)md_array_size(*cpu_traces);
        R->info.num_separatrix_dispatches = dispatches;
    }
    const md_gpu_addr_t bufs[] = { a.tr_paths, a.tr_slots, a.tr_queue, a.tr_targets, a.tr_ao, a.tr_phi, hq.gpu, hr.gpu };
    for (size_t i = 0; i < sizeof(bufs) / sizeof(bufs[0]); ++i) if (bufs[i]) md_gpu_free(stream, bufs[i]);
    md_free(heap, tmap, sizeof(int) * MD_MAX(ncp, 1));
    return ok;
}

bool md_topo_compute_extremum_graph_gto_gpu(md_topo_extremum_graph_t* out_graph, md_topo_gto_info_t* out_info, const md_topo_gto_desc_t* desc, md_gpu_stream_t stream) {
    MD_ASSERT(out_graph);
    MD_ASSERT(desc);
    if (!cpg_check_desc(desc, "md_topo_compute_extremum_graph_gto_gpu")) return false;
    cpg_run_t R;
    const md_tick_t t_setup = md_tick_now();
    cpg_run_init(&R, desc);
    R.info.ms_setup = md_tick_to_milliseconds(md_tick_now() - t_setup);
    if (R.ok && desc->search == MD_TOPO_GTO_SEARCH_GRID) {
        R.grid_stream = stream;
        cpg_run_sweep_grid(&R);
    } else if (R.ok) {
        R.info.used_gpu = stream && cpg_run_sweep_gpu(&R, stream);
        cpg_run_sweep_cpu(&R);          // escalated cubes, or everything if the GPU was unavailable
    }
    const bool res = cpg_run_finish(&R, out_graph, out_info);
    cpg_run_free(&R);
    return res;
}
#endif

#undef M1
#undef M2
#undef M3
#undef M4
