#include "md_point_cloud_gpu.h"

#include <core/md_allocator.h>
#include <core/md_common.h>
#include <core/md_log.h>

#include <math.h>

#include "md_point_cloud_shaders.inl"

// Mirror of Args (shaders/analysis/md_point_cloud.slang)
typedef struct pc_args_t {
    md_gpu_float4 g0, g1, g2;
    md_gpu_uint4  dims;
    md_gpu_uint4  bits;
    md_gpu_float4 pad;
    md_gpu_addr_t codes, weights, group_weights, sum, field, src, dst, kern, meta, chan;
    md_gpu_storage_tex_t tex;
    uint32_t beg, end, width, rows;
    float    wmax;
    uint32_t axis;
    int32_t  radius;
    float    norm;
    uint32_t channel;
    uint32_t _pad0, _pad1, _pad2;
} pc_args_t;

enum { SMOOTH_RMAX = 32, KERN_CAP = 1024 };     // the tiled kernels' widest radius; the weights' room

struct md_point_cloud_gpu_t {
    md_gpu_stream_t  stream;
    md_gpu_addr_t    codes, weights;
    md_point_cloud_t pc;                // its codes and weights on the GPU, its offsets and what each frame added here
    uint64_t*        offsets;
    uint32_t*        added;
    double           group_weights[MD_POINT_CLOUD_MAX_GROUPS];
    double           group_sigmas[MD_POINT_CLOUD_MAX_GROUPS];
    float            max_weight;        // of a point's own: 1 without them
};

struct md_point_cloud_field_t {
    md_gpu_stream_t   stream;
    md_point_cloud_field_desc_t desc;
    md_gpu_texture_t  tex;
    md_gpu_addr_t     sum;              // the counts, the fixed point sums, then the floats of a pass
    md_gpu_addr_t     tmp;              // the smoothing's other
    md_gpu_addr_t     acc;              // the passes of a deposit, each sigma's, added
    md_gpu_addr_t     chan;             // the channels, RGBA32F a voxel: what the texture is written from
    md_gpu_addr_t     kern, meta, gw;
    md_gpu_kernel_t   k_count, k_max, k_scale, k_deposit, k_convert, k_smooth, k_smooth_z, k_smooth_xy, k_accumulate, k_store;
};

// ### POINTS ###

md_point_cloud_gpu_t* md_point_cloud_gpu_create(md_gpu_stream_t stream, const md_point_cloud_t* pc) {
    if (!stream || !pc || !pc->offsets || pc->num_frames < 0 || pc->num_groups < 1 || pc->num_groups > MD_POINT_CLOUD_MAX_GROUPS) {
        MD_LOG_ERROR("md_point_cloud_gpu_create: not a point cloud");
        return NULL;
    }
    const size_t nf = (size_t)pc->num_frames;
    const uint64_t np = pc->offsets[nf];
    if (np >= UINT32_MAX) {
        MD_LOG_ERROR("md_point_cloud_gpu_create: %llu points, more than a 32-bit index reaches", (unsigned long long)np);
        return NULL;
    }
    md_allocator_i* heap = md_get_heap_allocator();
    md_point_cloud_gpu_t* g = md_alloc(heap, sizeof(*g));
    md_memset(g, 0, sizeof(*g));
    g->stream = stream;
    g->pc = *pc;
    g->offsets = md_alloc(heap, (nf + 1) * sizeof(uint64_t));
    g->added = md_alloc(heap, (nf ? nf : 1) * sizeof(uint32_t));
    md_memcpy(g->offsets, pc->offsets, (nf + 1) * sizeof(uint64_t));
    for (size_t f = 0; f < nf; ++f) g->added[f] = pc->added ? pc->added[f] : 1;
    for (uint32_t k = 0; k < pc->num_groups; ++k) {
        g->group_weights[k] = pc->group_weights ? pc->group_weights[k] : 1.0;
        g->group_sigmas[k] = pc->group_sigmas ? pc->group_sigmas[k] : 0.0;
    }
    g->pc.codes = NULL;
    g->pc.weights = NULL;
    g->pc.offsets = g->offsets;
    g->pc.added = g->added;
    g->pc.bulk = NULL;
    g->pc.cells = NULL;
    g->pc.group_weights = g->group_weights;
    g->pc.group_sigmas = pc->group_sigmas ? g->group_sigmas : NULL;
    g->max_weight = 1.0f;
    g->codes = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, (np ? np : 1) * sizeof(uint32_t)).gpu;
    if (pc->weights) {
        g->weights = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, (np ? np : 1) * sizeof(float)).gpu;
        float mw = 0.0f;
        for (uint64_t i = 0; i < np; ++i) mw = MD_MAX(mw, pc->weights[i]);
        g->max_weight = mw;
    }
    if (!g->codes || (pc->weights && !g->weights)) {
        MD_LOG_ERROR("md_point_cloud_gpu_create: %llu points do not fit in GPU memory", (unsigned long long)np);
        md_point_cloud_gpu_destroy(g);
        return NULL;
    }
    if (np) {
        md_gpu_upload(stream, g->codes, pc->codes, np * sizeof(uint32_t));
        if (pc->weights) md_gpu_upload(stream, g->weights, pc->weights, np * sizeof(float));
    }
    return g;
}

void md_point_cloud_gpu_destroy(md_point_cloud_gpu_t* g) {
    if (!g) return;
    md_allocator_i* heap = md_get_heap_allocator();
    const size_t nf = (size_t)g->pc.num_frames;
    if (g->codes) md_gpu_free(g->stream, g->codes);
    if (g->weights) md_gpu_free(g->stream, g->weights);
    md_free(heap, g->offsets, (nf + 1) * sizeof(uint64_t));
    md_free(heap, g->added, (nf ? nf : 1) * sizeof(uint32_t));
    md_free(heap, g, sizeof(*g));
}

// ### FIELD ###

static size_t field_voxels(const md_point_cloud_field_t* f) {
    return (size_t)f->desc.dims[0] * f->desc.dims[1] * f->desc.dims[2];
}

// The launch of n threads, a row at most 65535 groups of 256 of them: the least a device may allow (Vulkan's
// maxComputeWorkGroupCount)
static md_gpu_grid_t rows_for(md_gpu_kernel_t k, uint64_t n, uint32_t* width, uint32_t* rows) {
    *width = (uint32_t)MD_MIN(n, (uint64_t)65535 * 256);
    if (*width == 0) *width = 1;
    *rows = (uint32_t)((n + *width - 1) / *width);
    if (*rows == 0) *rows = 1;
    return md_gpu_grid_for(k, *width, *rows, 1);
}

// The field's grid as the kernels index it: d0, d1, d2 its z, y, x
static pc_args_t field_args(const md_point_cloud_field_t* f) {
    pc_args_t a;
    md_memset(&a, 0, sizeof(a));
    a.dims = (md_gpu_uint4){f->desc.dims[2], f->desc.dims[1], f->desc.dims[0], 0};
    a.sum = f->sum;
    a.field = f->sum;
    a.kern = f->kern;
    a.meta = f->meta;
    a.group_weights = f->gw;
    a.tex = md_gpu_texture_storage(f->tex, 0);
    a.chan = f->chan;
    return a;
}

static void store(md_point_cloud_field_t* f, md_gpu_stream_t s, uint32_t channel, md_gpu_addr_t src) {
    pc_args_t a = field_args(f);
    a.channel = channel;
    a.src = src;
    md_gpu_grid_t grid = rows_for(f->k_store, field_voxels(f), &a.width, &a.rows);
    md_gpu_launch(s, f->k_store, grid, &a, sizeof(a));
}

md_point_cloud_field_t* md_point_cloud_field_create(md_gpu_stream_t stream, const md_point_cloud_field_desc_t* desc) {
    if (!stream || !desc || !desc->dims[0] || !desc->dims[1] || !desc->dims[2] || !(desc->voxel > 0.0f)) {
        MD_LOG_ERROR("md_point_cloud_field_create: a field has voxels, more than 0 Å");
        return NULL;
    }
    md_point_cloud_field_t* f = md_alloc(md_get_heap_allocator(), sizeof(*f));
    md_memset(f, 0, sizeof(*f));
    f->stream = stream;
    f->desc = *desc;
    if (f->desc.format == MD_GPU_FORMAT_INVALID) f->desc.format = MD_GPU_FORMAT_RGBA32_FLOAT;
    if (f->desc.format != MD_GPU_FORMAT_RGBA32_FLOAT && f->desc.format != MD_GPU_FORMAT_RGBA16_FLOAT) {
        MD_LOG_ERROR("md_point_cloud_field_create: a field's texture is RGBA32F or RGBA16F");
        md_free(md_get_heap_allocator(), f, sizeof(*f));
        return NULL;
    }
    md_gpu_device_t dev = md_gpu_stream_device(stream);
    md_gpu_kernel_desc_t kd;
    kd = md_shader_md_point_cloud_pc_count_kernel();      f->k_count      = md_gpu_kernel_create(dev, &kd);
    kd = md_shader_md_point_cloud_pc_max_kernel();        f->k_max        = md_gpu_kernel_create(dev, &kd);
    kd = md_shader_md_point_cloud_pc_scale_kernel();      f->k_scale      = md_gpu_kernel_create(dev, &kd);
    kd = md_shader_md_point_cloud_pc_deposit_kernel();    f->k_deposit    = md_gpu_kernel_create(dev, &kd);
    kd = md_shader_md_point_cloud_pc_convert_kernel();    f->k_convert    = md_gpu_kernel_create(dev, &kd);
    kd = md_shader_md_point_cloud_pc_smooth_kernel();     f->k_smooth     = md_gpu_kernel_create(dev, &kd);
    kd = md_shader_md_point_cloud_pc_smooth_z_kernel();   f->k_smooth_z   = md_gpu_kernel_create(dev, &kd);
    kd = md_shader_md_point_cloud_pc_smooth_xy_kernel();  f->k_smooth_xy  = md_gpu_kernel_create(dev, &kd);
    kd = md_shader_md_point_cloud_pc_accumulate_kernel(); f->k_accumulate = md_gpu_kernel_create(dev, &kd);
    kd = md_shader_md_point_cloud_pc_store_kernel();      f->k_store      = md_gpu_kernel_create(dev, &kd);
    const size_t nv = field_voxels(f);
    f->sum  = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, nv * sizeof(float)).gpu;
    f->tmp  = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, nv * sizeof(float)).gpu;
    f->acc  = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, nv * sizeof(float)).gpu;
    f->chan = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, nv * 4 * sizeof(float)).gpu;
    f->kern = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, KERN_CAP * sizeof(float)).gpu;
    f->meta = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, 16).gpu;
    f->gw   = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, MD_POINT_CLOUD_MAX_GROUPS * sizeof(float)).gpu;
    md_gpu_texture_desc_t td = {0};
    td.type = MD_GPU_TEX_3D;
    td.format = f->desc.format;
    td.usage = MD_GPU_TEX_STORAGE | MD_GPU_TEX_SAMPLED;
    td.width = desc->dims[0];
    td.height = desc->dims[1];
    td.depth_or_layers = desc->dims[2];
    td.label = "md_point_cloud field";
    f->tex = md_gpu_texture_create(stream, &td);
    if (!f->k_count || !f->k_max || !f->k_scale || !f->k_deposit || !f->k_convert || !f->k_smooth || !f->k_smooth_z ||
        !f->k_smooth_xy || !f->k_accumulate || !f->k_store || !f->sum || !f->tmp || !f->acc || !f->chan || !f->kern || !f->meta || !f->gw || !f->tex) {
        MD_LOG_ERROR("md_point_cloud_field_create: a field of %u x %u x %u voxels could not be made: %s", desc->dims[0], desc->dims[1],
                     desc->dims[2], md_gpu_last_error());
        md_point_cloud_field_destroy(f);
        return NULL;
    }
    for (uint32_t c = 0; c < 4; ++c) store(f, stream, c, 0);
    return f;
}

void md_point_cloud_field_destroy(md_point_cloud_field_t* f) {
    if (!f) return;
    md_gpu_kernel_t ks[] = {f->k_count, f->k_max, f->k_scale, f->k_deposit, f->k_convert, f->k_smooth, f->k_smooth_z, f->k_smooth_xy, f->k_accumulate, f->k_store};
    for (size_t i = 0; i < MD_COUNTOF(ks); ++i) if (ks[i]) md_gpu_kernel_destroy(ks[i]);
    md_gpu_addr_t bs[] = {f->sum, f->tmp, f->acc, f->chan, f->kern, f->meta, f->gw};
    for (size_t i = 0; i < MD_COUNTOF(bs); ++i) if (bs[i]) md_gpu_free(f->stream, bs[i]);
    if (f->tex) md_gpu_texture_destroy(f->tex);
    md_free(md_get_heap_allocator(), f, sizeof(*f));
}

bool md_point_cloud_field_read(md_point_cloud_field_t* f, md_gpu_stream_t s, float* rgba) {
    if (!f || !s || !rgba) return false;
    const size_t size = field_voxels(f) * 4 * sizeof(float);
    md_gpu_mem_t rb = md_gpu_malloc(s, MD_GPU_MEM_HOST_READ, size);
    if (!rb.cpu) return false;
    const bool ok = md_gpu_copy(s, rb.gpu, f->chan, size);
    if (ok) {
        md_gpu_stream_sync(s);
        md_memcpy(rgba, rb.cpu, size);
    }
    md_gpu_free(s, rb.gpu);
    return ok;
}

md_gpu_texture_t md_point_cloud_field_texture(const md_point_cloud_field_t* f) {
    return f ? f->tex : NULL;
}

const md_point_cloud_field_desc_t* md_point_cloud_field_desc(const md_point_cloud_field_t* f) {
    return f ? &f->desc : NULL;
}

void md_point_cloud_field_clear(md_point_cloud_field_t* f, md_gpu_stream_t s, uint32_t channel) {
    if (!f || channel > 3) return;
    store(f, s, channel, 0);
}

// The smoothing of the grid in place of sum: radius r voxels of sigma s, along each axis; returns where it ends
static md_gpu_addr_t smooth(md_point_cloud_field_t* f, md_gpu_stream_t s, double sv) {
    if (!(sv > 0.0)) return f->sum;
    const int r = (int)MD_MIN(ceil(3.0 * sv), (double)(KERN_CAP - 1) / 2);
    if (r < 1) return f->sum;
    float kern[KERN_CAP];
    double tot = 0.0;
    for (int i = -r; i <= r; ++i) tot += exp(-0.5 * (double)i * i / (sv * sv));
    for (int i = -r; i <= r; ++i) kern[i + r] = (float)(exp(-0.5 * (double)i * i / (sv * sv)) / tot);
    md_gpu_upload(s, f->kern, kern, (size_t)(2 * r + 1) * sizeof(float));
    const uint32_t d[3] = {f->desc.dims[2], f->desc.dims[1], f->desc.dims[0]};     // d0, d1, d2
    md_gpu_addr_t cur = f->sum, other = f->tmp;
    for (uint32_t ax = 0; ax < 3; ++ax) {
        pc_args_t a = field_args(f);
        a.axis = ax;
        a.radius = r;
        a.src = cur;
        a.dst = other;
        if (r > SMOOTH_RMAX) {
            md_gpu_launch(s, f->k_smooth, md_gpu_grid_for(f->k_smooth, d[2], d[1], d[0]), &a, sizeof(a));
        } else if (ax == 2) {
            md_gpu_launch(s, f->k_smooth_z, md_gpu_grid_for(f->k_smooth_z, d[2], d[1], d[0]), &a, sizeof(a));
        } else {
            // Groups of 32 lines along d2 by 64 outputs along the axis, 8 rows of threads; one a line of the other axis
            const uint32_t n = d[ax], o = ax == 0 ? d[1] : d[0];
            md_gpu_launch(s, f->k_smooth_xy, md_gpu_grid_for(f->k_smooth_xy, (d[2] + 31) / 32 * 32, (n + 63) / 64 * 8, o), &a, sizeof(a));
        }
        md_gpu_addr_t t = cur; cur = other; other = t;
    }
    return cur;
}

bool md_point_cloud_field_deposit(md_point_cloud_field_t* f, md_gpu_stream_t s, const md_point_cloud_deposit_desc_t* desc) {
    if (!f || !s || !desc || !desc->points || desc->channel > 3) {
        MD_LOG_ERROR("md_point_cloud_field_deposit: a deposit has points and a channel, 0 to 3");
        return false;
    }
    const md_point_cloud_gpu_t* g = desc->points;
    const md_point_cloud_t* pc = &g->pc;
    const int64_t nf = pc->num_frames;
    const int64_t f0 = MD_CLAMP(desc->frame_beg, 0, nf);
    const int64_t f1 = desc->frame_end > desc->frame_beg ? MD_MIN(desc->frame_end, nf) : nf;
    uint64_t added = 0;
    for (int64_t fr = f0; fr < f1; ++fr) added += pc->added[fr];
    const uint64_t beg = pc->offsets[f0], end = f1 > f0 ? pc->offsets[f1] : beg;
    const double voxel = f->desc.voxel;
    const double scale = desc->scale != 0.0 ? desc->scale : 1.0;
    if (!added || end <= beg) {
        store(f, s, desc->channel, 0);
        return true;
    }
    const double norm = scale / (voxel * voxel * voxel * (double)added);

    // A point's u to the grid's coordinates, rows d0, d1, d2 (z, y, x): u to the cloud's frame (its box), to the field's
    // space (transform), to the grid (origin and voxel), voxel centres whole
    double T[3][4] = {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}};
    if (desc->transform) {
        for (int r = 0; r < 3; ++r) for (int c = 0; c < 4; ++c) T[r][c] = desc->transform->elem[c][r];
    }
    const double fo[3] = {f->desc.origin.x, f->desc.origin.y, f->desc.origin.z};
    double G[3][4];
    for (int r = 0; r < 3; ++r) {
        for (int a = 0; a < 3; ++a) {
            double v = 0.0;
            for (int c = 0; c < 3; ++c) v += T[r][c] * pc->box.axes[a][c];
            G[r][a] = v / voxel;
        }
        double o = T[r][3];
        for (int c = 0; c < 3; ++c) o += T[r][c] * pc->box.origin[c];
        G[r][3] = (o - fo[r]) / voxel - 0.5;
    }
    pc_args_t base = field_args(f);
    base.g0 = (md_gpu_float4){(float)G[2][0], (float)G[2][1], (float)G[2][2], (float)G[2][3]};
    base.g1 = (md_gpu_float4){(float)G[1][0], (float)G[1][1], (float)G[1][2], (float)G[1][3]};
    base.g2 = (md_gpu_float4){(float)G[0][0], (float)G[0][1], (float)G[0][2], (float)G[0][3]};
    base.bits = (md_gpu_uint4){pc->box.bits[0], pc->box.bits[1], pc->box.bits[2], pc->box.bits[3]};
    base.pad = (md_gpu_float4){(float)pc->box.pad[0], (float)pc->box.pad[1], (float)pc->box.pad[2], 0};
    base.codes = g->codes;
    base.weights = g->weights;
    base.beg = (uint32_t)beg;
    base.end = (uint32_t)end;
    base.norm = (float)norm;

    // Each group's weight and smoothing: the desc's, else the cloud's for every group, else each group's own
    const uint32_t ng = pc->num_groups;
    double gw[MD_POINT_CLOUD_MAX_GROUPS], sig[MD_POINT_CLOUD_MAX_GROUPS];
    for (uint32_t k = 0; k < ng; ++k) {
        gw[k] = desc->group_weights ? desc->group_weights[k] : g->group_weights[k];
        sig[k] = desc->sigma_given ? desc->sigma : desc->group_sigmas ? desc->group_sigmas[k] : !isnan(pc->sigma) ? pc->sigma
                                                 : pc->group_sigmas ? g->group_sigmas[k] : 0.0;
        if (!(sig[k] > 0.0)) sig[k] = 0.0;
    }
    // A pass for each distinct sigma, of the groups that weigh something
    uint8_t done[MD_POINT_CLOUD_MAX_GROUPS] = {0};
    uint32_t passes = 0;
    for (uint32_t k0 = 0; k0 < ng; ++k0) {
        if (done[k0] || !(gw[k0] > 0.0)) continue;
        for (uint32_t k = k0; k < ng; ++k) if (sig[k] == sig[k0]) done[k] = 1;
        passes += 1;
    }
    md_memset(done, 0, sizeof(done));
    const size_t nv = field_voxels(f);
    if (passes == 0) {
        store(f, s, desc->channel, 0);
        return true;
    }
    if (passes > 1) md_gpu_memset(s, f->acc, 0, nv * sizeof(float));
    md_gpu_addr_t last = 0;
    for (uint32_t k0 = 0; k0 < ng; ++k0) {
        if (done[k0] || !(gw[k0] > 0.0)) continue;
        float w[MD_POINT_CLOUD_MAX_GROUPS];
        float wmax = 0.0f;
        for (uint32_t k = 0; k < ng; ++k) {
            const bool in = !done[k] && gw[k] > 0.0 && sig[k] == sig[k0];
            w[k] = in ? (float)gw[k] : 0.0f;
            if (in) done[k] = 1;
            wmax = MD_MAX(wmax, w[k]);
        }
        md_gpu_upload(s, f->gw, w, ng * sizeof(float));

        pc_args_t a = base;
        a.wmax = wmax * g->max_weight;
        md_gpu_memset(s, f->sum, 0, nv * sizeof(float));
        md_gpu_memset(s, f->meta, 0, 16);
        const md_gpu_grid_t gp = rows_for(f->k_count, end - beg, &a.width, &a.rows);
        md_gpu_launch(s, f->k_count, gp, &a, sizeof(a));
        {
            // As many threads as fill the GPU a few times over, each striding over the voxels
            pc_args_t m = a;
            const md_gpu_grid_t gm = rows_for(f->k_max, MD_MIN(nv, (size_t)1 << 20), &m.width, &m.rows);
            md_gpu_launch(s, f->k_max, gm, &m, sizeof(m));
        }
        md_gpu_launch(s, f->k_scale, md_gpu_grid(1, 1, 1), &a, sizeof(a));
        md_gpu_memset(s, f->sum, 0, nv * sizeof(float));
        md_gpu_launch(s, f->k_deposit, gp, &a, sizeof(a));
        {
            pc_args_t v = a;
            const md_gpu_grid_t gv = rows_for(f->k_convert, nv, &v.width, &v.rows);
            md_gpu_launch(s, f->k_convert, gv, &v, sizeof(v));
        }
        last = smooth(f, s, md_point_cloud_sigma_voxels(sig[k0], voxel));
        if (passes > 1) {
            pc_args_t c = field_args(f);
            c.src = last;
            c.dst = f->acc;
            const md_gpu_grid_t gc = rows_for(f->k_accumulate, nv, &c.width, &c.rows);
            md_gpu_launch(s, f->k_accumulate, gc, &c, sizeof(c));
        }
    }
    store(f, s, desc->channel, passes > 1 ? f->acc : last);
    return true;
}
