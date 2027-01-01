#include <md_gl_rt.h>
#include <md_gl_surface.h>
#include <md_gl_util.h>

#include <core/md_allocator.h>
#include <core/md_array.h>
#include <core/md_common.h>
#include <core/md_executor.h>
#include <core/md_hash.h>
#include <core/md_log.h>
#include <core/md_vec_math.h>

#include <md_gl_api.h>

#include <float.h>
#include <math.h>
#include <stdio.h>

#include <gl_rt_shaders.inl>

// A texture over a buffer
typedef struct buffer_t {
    GLuint buf, tex;
    size_t size;            // Of its memory, more than is in it where it is given again and again (upload)
} buffer_t;

// Render targets of the size of the G-buffer
typedef struct pair_t {
    GLuint light, visibility, fbo;
} pair_t;

// Of the light of the translucent
typedef struct layers_t {
    GLuint light;           // The sums (RGBA32F)
    GLuint reference;
    GLuint features;
    GLuint result;          // What their image is to be scaled by, less 1 (RGBA16F)
    GLuint fbo;
    GLuint fbo_result;
    GLuint fbo_carry;       // Three textures of others
    GLuint fbo_look;        // Another one
} layers_t;

// The pixels the light is found for: those of the G-buffer, or while the view moves one in so many along either side
typedef struct grid_t {
    int    scale;
    int    width, height;
    GLuint depth, normal;   // Of the surfaces, 0: those of the G-buffer
    GLuint fbo_surfaces;
    pair_t sum;             // Of the samples (RGBA32F)
    pair_t means;           // (RGBA16F, as the rest)
    pair_t guide;           // The first RGBA32F, as it has a depth
    pair_t result;
    pair_t again;           // As the means, while there are few samples (few_samples)
    layers_t layers;
    GLuint surface;         // Of the view the sums are of, for the next one (RG32UI): written with their beginning
    GLuint fbo_begin;       // The sums and it
    struct {
        md_float4x4_t view, proj, proj_still;
        md_float3_t   light_dir;
        float         near_plane;
    } last;                 // That view
} grid_t;

// Of rt_filter.frag
typedef enum {
    FILTER_MEAN, FILTER_FIT, FILTER_CARRY, FILTER_BEGIN, FILTER_SHRINK, FILTER_ENLARGE, FILTER_BESIDE,
    FILTER_LAYERS_MEAN, FILTER_LAYERS_FIT, FILTER_LAYERS_CARRY, FILTER_LAYERS_BEGIN, FILTER_LAYERS_ENLARGE, FILTER_LAYERS_APPLY,
    FILTER_COUNT,
} filter_t;

// What a pass of rt_trace.frag is for
typedef enum {
    TRACE_SURFACES,
    TRACE_LAYERS,
    TRACE_LOOK,             // Of the layers only what these are
    TRACE_COUNT,
} trace_t;

struct md_gl_rt_t {
    bool   failed;
    GLuint vao;
    GLuint trace[2][3][MD_GL_RT_VOLUMES_MAX + 1][TRACE_COUNT];      // With copies, of its kind (kind_of), so many volumes: made when first used
    GLuint filter[FILTER_COUNT];
    GLuint fbo;             // Of a target of others
    bool   rehearsing;      // Draws beside the targets (rehearse)
    bool   rehearsed[2][3][MD_GL_RT_VOLUMES_MAX + 1];               // For scenes of the kinds of 'trace'
    int    units_used;      // Of the textures

    // The scene
    buffer_t nodes, children, solids, normals;
    bool     valid;
    int      root;
    size_t   caps;          // The texel of the solids where they begin
    md_gl_rt_info_t      info;
    md_gl_rt_tolerance_t tolerance;
    float    density[MD_GL_RT_MEDIA_MAX];
    size_t   density_count;
    md_gl_rt_volume_t volumes[MD_GL_RT_VOLUMES_MAX];
    GLuint   bounds[MD_GL_RT_VOLUMES_MAX];
    md_float3_t volumes_box[2];

    int     width, height;
    grid_t  grids[MD_GL_RT_SCALE_MAX];  // Of all pixels, and the coarse ones: made when first used. Each its own, so that the samples go along
                                        // from one to another
    grid_t* grid;           // The one the samples are in
    grid_t* shown;          // The one the result is of: until there is one of a view that stands still, that of the coarse grid
    pair_t  of_beside;      // The result of a view beside that (md_gl_rt_desc_t), made when first used

    uint64_t key;           // Of what the samples are of
    uint64_t lit_key;       // The same but for the view
    int  first;             // Where the samples go on in their sequence, over all views
    int  turn;              // The part next to have samples while the view moves
    int  beside;            // Samples that the views beside had, which have others
    bool lit;               // There is a result, of this view
    int  samples;           // Of each pixel, those carried over from other views not among them
    bool carried;           // There are some of those
    int  part;              // Those of parts [0, part) have more, which are not counted until all have
    int  parts;
    int  part_samples;
    uint64_t resolved;      // What the result is of, and of how many samples
    int  resolved_samples;
};

// ### THE SCENE ###

size_t md_gl_rt_solids_max(void) {
    const size_t most = 20000000;       // Which take 6 GB while they are read back and grouped
    GLint texels = 0;
    glGetIntegerv(GL_MAX_TEXTURE_BUFFER_SIZE, &texels);
    return MD_MIN(most, (size_t)texels / 6);
}

const md_gl_rt_info_t* md_gl_rt_info(const md_gl_rt_t* rt) {
    MD_ASSERT(rt);
    return &rt->info;
}

// Often: in every frame, of about the same size. Memory of the same size is used again, and that of others is kept by the driver
static size_t upload(buffer_t* b, GLenum format, const md_gl_rt_span_t* spans, size_t count, bool often) {
    size_t size = 0, at = 0;
    for (size_t i = 0; i < count; ++i) size += spans[i].size;
    if (!b->buf) {
        glGenBuffers(1, &b->buf);
        glGenTextures(1, &b->tex);
    }
    if (!often) b->size = size;
    else if (size > b->size || size < b->size / 2) b->size = size + size / 4 + 4096;
    glBindBuffer(GL_TEXTURE_BUFFER, b->buf);
    glBufferData(GL_TEXTURE_BUFFER, (GLsizeiptr)b->size, NULL, often ? GL_STREAM_DRAW : GL_STATIC_DRAW);
    for (size_t i = 0; i < count; ++i) {
        glBufferSubData(GL_TEXTURE_BUFFER, (GLintptr)at, (GLsizeiptr)spans[i].size, spans[i].data);
        at += spans[i].size;
    }
    glBindTexture(GL_TEXTURE_BUFFER, b->tex);
    glTexBuffer(GL_TEXTURE_BUFFER, format, b->buf);
    glBindTexture(GL_TEXTURE_BUFFER, 0);
    glBindBuffer(GL_TEXTURE_BUFFER, 0);
    return size;
}

void md_gl_rt_set_scene(md_gl_rt_t* rt, const md_gl_rt_tree_t* tree, const md_gl_rt_tolerance_t* tolerance, bool often) {
    MD_ASSERT(rt);
    rt->valid = tree != NULL;
    if (!tree) {
        rt->info.scene = (md_gl_rt_scene_info_t){0};
        rt->info.bytes = 0;
        return;
    }
    const md_gl_rt_span_t children = {tree->children, tree->node_count * 4 * sizeof(int)};
    rt->info.scene = tree->info;
    // The caps go into the same texture: there may be no more of them than are used
    md_gl_rt_span_t* solids = NULL;
    md_array_push_array(solids, tree->solids, tree->solid_spans, md_get_heap_allocator());
    rt->caps = 0;
    for (size_t i = 0; i < tree->solid_spans; ++i) rt->caps += solids[i].size / (4 * sizeof(float));
    if (tree->caps.size) md_array_push(solids, tree->caps, md_get_heap_allocator());
    rt->info.bytes = upload(&rt->nodes, GL_RGBA32F, tree->nodes, tree->node_spans, often) + upload(&rt->children, GL_RGBA32I, &children, 1, often) +
                     upload(&rt->solids, GL_RGBA32F, solids, md_array_size(solids), often);
    md_array_free(solids, md_get_heap_allocator());
    if (tree->info.translucent || tree->info.hollows) rt->info.bytes += upload(&rt->normals, GL_RGBA32UI, &tree->normals, 1, often);
    rt->root          = tree->root;
    rt->density_count = tree->density_count;
    md_memcpy(rt->density, tree->density, sizeof(rt->density));
    rt->tolerance = tolerance ? *tolerance : (md_gl_rt_tolerance_t){0};
}

// A texture read back, floats. Freed on the heap
static float* texture_read(int dim[3], GLenum target, GLuint tex, int channels) {
    dim[0] = dim[1] = dim[2] = 1;
    glBindTexture(target, tex);
    glGetTexLevelParameteriv(target, 0, GL_TEXTURE_WIDTH,  &dim[0]);
    glGetTexLevelParameteriv(target, 0, GL_TEXTURE_HEIGHT, &dim[1]);
    if (target == GL_TEXTURE_3D) glGetTexLevelParameteriv(target, 0, GL_TEXTURE_DEPTH, &dim[2]);
    float* data = md_alloc(md_get_heap_allocator(), (size_t)dim[0] * (size_t)dim[1] * (size_t)dim[2] * (size_t)channels * sizeof(float));
    glGetTexImage(target, 0, channels == 1 ? GL_RED : GL_RGBA, GL_FLOAT, data);
    glBindTexture(target, 0);
    return data;
}

static void texture_read_free(float* data, const int dim[3], int channels) {
    md_free(md_get_heap_allocator(), data, (size_t)dim[0] * (size_t)dim[1] * (size_t)dim[2] * (size_t)channels * sizeof(float));
}

#define BLOCK 8             // As rt_trace.frag, and
#define SLABS 150.0f

typedef struct bounds_t {
    const md_gl_rt_volume_t* volume;
    const float *values, *transfer;
    int    dim[3], width[3], blocks[3];
    float* most;
} bounds_t;

static float transfer_entry(const bounds_t* b, float v) {
    const float extent = b->volume->range_end - b->volume->range_beg, t = extent != 0.0f ? (v - b->volume->range_beg) / extent : 0.0f;
    return MD_CLAMP(t, 0.0f, 1.0f) * (float)b->width[0] - 0.5f;
}

static void bounds_make(void* arg, uint32_t beg, uint32_t end, uint32_t thread) {
    (void)thread;
    const bounds_t* b = arg;
    for (int z = (int)beg; z < (int)end; ++z) for (int y = 0; y < b->blocks[1]; ++y) for (int x = 0; x < b->blocks[0]; ++x) {
        // With the voxels beside it, which those in it are blended with
        const int at[3] = {x, y, z};
        int from[3], to[3];
        for (int k = 0; k < 3; ++k) {
            from[k] = MD_MAX(at[k] * BLOCK - 1, 0);
            to[k]   = MD_MIN(at[k] * BLOCK + BLOCK, b->dim[k] - 1);
        }
        float least = FLT_MAX, most = -FLT_MAX;
        for (int k = from[2]; k <= to[2]; ++k) for (int j = from[1]; j <= to[1]; ++j) {
            const float* row = b->values + (size_t)b->dim[0] * ((size_t)j + (size_t)b->dim[1] * (size_t)k);
            for (int i = from[0]; i <= to[0]; ++i) {
                least = MD_MIN(least, row[i]);
                most  = MD_MAX(most,  row[i]);
            }
        }
        const float e0 = transfer_entry(b, least), e1 = transfer_entry(b, most);
        const int first = MD_MAX((int)floorf(MD_MIN(e0, e1)), 0), last = MD_MIN((int)floorf(MD_MAX(e0, e1)) + 1, b->width[0] - 1);
        float opacity = 0.0f;
        for (int i = first; i <= last; ++i) opacity = MD_MAX(opacity, b->transfer[(size_t)i * 4 + 3]);
        b->most[(size_t)x + (size_t)b->blocks[0] * ((size_t)y + (size_t)b->blocks[1] * (size_t)z)] = -logf(MD_MAX(1.0f - opacity, 1.0e-6f)) * SLABS;
    }
}

// How much of the light is stopped at most in each block of a volume, per length of the volume (rt_trace.frag, track)
static void bounds_create(GLuint* tex, const md_gl_rt_volume_t* volume, const md_executor_t* ex) {
    bounds_t b = {.volume = volume};
    float* values   = texture_read(b.dim, GL_TEXTURE_3D, volume->values, 1);
    float* transfer = texture_read(b.width, GL_TEXTURE_2D, volume->transfer, 4);
    for (int k = 0; k < 3; ++k) b.blocks[k] = MD_DIV_UP(b.dim[k], BLOCK);
    const size_t size = (size_t)b.blocks[0] * (size_t)b.blocks[1] * (size_t)b.blocks[2] * sizeof(float);
    b.values   = values;
    b.transfer = transfer;
    b.most     = md_alloc(md_get_heap_allocator(), size);
    // Never less than there is: of a loop that was stopped they are not to be used
    if (!md_parallel_for(ex, (uint32_t)b.blocks[2], 1, bounds_make, &b)) bounds_make(&b, 0, (uint32_t)b.blocks[2], 0);

    if (!*tex) glGenTextures(1, tex);
    glBindTexture(GL_TEXTURE_3D, *tex);
    glTexImage3D(GL_TEXTURE_3D, 0, GL_R32F, b.blocks[0], b.blocks[1], b.blocks[2], 0, GL_RED, GL_FLOAT, b.most);
    glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glBindTexture(GL_TEXTURE_3D, 0);
    md_free(md_get_heap_allocator(), b.most, size);
    texture_read_free(values, b.dim, 1);
    texture_read_free(transfer, b.width, 4);
}

void md_gl_rt_set_volumes(md_gl_rt_t* rt, const md_gl_rt_volume_t* volumes, size_t count, const md_executor_t* ex) {
    MD_ASSERT(rt);
    size_t n = 0;
    rt->volumes_box[0] = md_float3_set( FLT_MAX,  FLT_MAX,  FLT_MAX);
    rt->volumes_box[1] = md_float3_set(-FLT_MAX, -FLT_MAX, -FLT_MAX);
    for (size_t i = 0; i < count; ++i) {
        const md_gl_rt_volume_t* v = &volumes[i];
        if (!v->values || !v->transfer) continue;
        if (n == MD_GL_RT_VOLUMES_MAX) {
            MD_LOG_DEBUG("Ray tracing: more than %i volumes, the rest is left out", MD_GL_RT_VOLUMES_MAX);
            break;
        }
        bounds_create(&rt->bounds[n], v, ex);
        rt->volumes[n] = *v;
        rt->volumes[n].plane_count = MD_MIN(v->plane_count, MD_GL_VOLUME_MAX_PLANES);
        n += 1;
        for (int c = 0; c < 8; ++c) {
            const md_float3_t p = md_float3_from_float4(md_float4x4_mul_float4(v->model, md_float4_set((float)(c & 1), (float)(c >> 1 & 1), (float)(c >> 2), 1.0f)));
            rt->volumes_box[0] = md_float3_min(rt->volumes_box[0], p);
            rt->volumes_box[1] = md_float3_max(rt->volumes_box[1], p);
        }
    }
    rt->info.volumes = n;
}

static bool has_layers(const md_gl_rt_t* rt) {
    return rt->info.scene.translucent > 0 || rt->info.volumes > 0;
}

// The box around the translucent and the volumes
static void layers_box(md_float3_t box[2], const md_gl_rt_t* rt) {
    const bool volumes = rt->info.volumes > 0, faces = rt->info.scene.translucent > 0;
    const md_float3_t *a = rt->volumes_box, *b = rt->info.scene.layers;
    box[0] = volumes && faces ? md_float3_min(a[0], b[0]) : volumes ? a[0] : b[0];
    box[1] = volumes && faces ? md_float3_max(a[1], b[1]) : volumes ? a[1] : b[1];
}

// ### PROGRAMS AND TARGETS ###

#define QUAD_VERT MD_STR_LIT( \
    "void main() {\n" \
    "    gl_Position = vec4(vec2(gl_VertexID & 1, gl_VertexID >> 1) * 4.0 - 1.0, 0.0, 1.0);\n" \
    "}\n")

// 0: nothing in the scene is translucent nor a part of a sphere alone, 1: some is, 2: and it encloses what stops light as well
static int kind_of(const md_gl_rt_t* rt) {
    return rt->info.scene.translucent == 0 && rt->info.scene.hollows == 0 ? 0 : rt->density_count > 1 ? 2 : 1;
}

// That for the scene there is, 0 if it failed
static GLuint trace_program(md_gl_rt_t* rt, trace_t what) {
    const int copies = rt->info.scene.copies > 0, kind = kind_of(rt), volumes = what == TRACE_LOOK ? 0 : (int)rt->info.volumes;
    GLuint* program = &rt->trace[copies][kind][volumes][what];
    if (!*program && !rt->failed) {
        char defines[160];
        const int len = snprintf(defines, sizeof(defines), "#define COPIES %i\n#define TRANSLUCENT %i\n#define MEDIA %i\n#define VOLUMES %i\n#define LAYERS %i\n#define LOOK %i\n",
                                 copies, kind > 0, kind > 1, volumes, what != TRACE_SURFACES, what == TRACE_LOOK);
        *program = md_gl_program_create(&(md_gl_program_desc_t){.name = "ray tracing", .vert = {QUAD_VERT}, .frag = {{defines, (size_t)len}, MD_GL_SRC(rt_trace_frag)}});
        rt->failed = !*program;
    }
    return *program;
}

static void texture_create(GLuint* tex, GLenum format, int width, int height) {
    const bool integer = format == GL_RG32UI;
    glDeleteTextures(1, tex);
    glGenTextures(1, tex);
    glBindTexture(GL_TEXTURE_2D, *tex);
    glTexImage2D(GL_TEXTURE_2D, 0, (GLint)format, width, height, 0, integer ? GL_RGBA_INTEGER : GL_RGBA, integer ? GL_UNSIGNED_INT : GL_FLOAT, NULL);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
    glBindTexture(GL_TEXTURE_2D, 0);
}

// Of up to three, 0 after the last
static void fbo_create(GLuint* fbo, GLuint a, GLuint b, GLuint c) {
    static const GLenum buffers[3] = {GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1, GL_COLOR_ATTACHMENT2};
    const GLuint textures[3] = {a, b, c};
    int count = 0;
    glGenFramebuffers(1, fbo);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, *fbo);
    for (; count < 3 && textures[count]; ++count) glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, buffers[count], GL_TEXTURE_2D, textures[count], 0);
    glDrawBuffers(count, buffers);
}

static void pair_create(pair_t* p, GLenum format_light, GLenum format, int width, int height) {
    texture_create(&p->light, format_light, width, height);
    texture_create(&p->visibility, format, width, height);
    fbo_create(&p->fbo, p->light, p->visibility, 0);
}

static void pair_free(pair_t* p) {
    glDeleteTextures(1, &p->light);
    glDeleteTextures(1, &p->visibility);
    glDeleteFramebuffers(1, &p->fbo);
    *p = (pair_t){0};
}

static void layers_free(layers_t* l) {
    const GLuint textures[] = {l->light, l->reference, l->features, l->result}, fbos[] = {l->fbo, l->fbo_result, l->fbo_carry, l->fbo_look};
    glDeleteTextures(MD_COUNTOF(textures), textures);
    glDeleteFramebuffers(MD_COUNTOF(fbos), fbos);
    *l = (layers_t){0};
}

static void grid_free(grid_t* g) {
    pair_free(&g->sum);
    pair_free(&g->means);
    pair_free(&g->guide);
    pair_free(&g->result);
    pair_free(&g->again);
    layers_free(&g->layers);
    const GLuint textures[] = {g->surface, g->depth, g->normal}, fbos[] = {g->fbo_begin, g->fbo_surfaces};
    glDeleteTextures(MD_COUNTOF(textures), textures);
    glDeleteFramebuffers(MD_COUNTOF(fbos), fbos);
    *g = (grid_t){0};
}

static void ensure_size(md_gl_rt_t* rt, int width, int height) {
    if (rt->width == width && rt->height == height) return;
    for (int i = 0; i < MD_GL_RT_SCALE_MAX; ++i) grid_free(&rt->grids[i]);
    pair_free(&rt->of_beside);
    rt->width    = width;
    rt->height   = height;
    rt->grid     = rt->shown = NULL;
    rt->key      = 0;
    rt->resolved = 0;
}

// That of all pixels, or the coarse one. The layers have a place in it while there are any
static grid_t* ensure_grid(md_gl_rt_t* rt, int scale) {
    grid_t* g = &rt->grids[scale - 1];
    if (g->width == 0) {
        g->scale  = scale;
        g->width  = (rt->width  + scale - 1) / scale;
        g->height = (rt->height + scale - 1) / scale;
        pair_create(&g->sum,    GL_RGBA32F, GL_RGBA32F, g->width, g->height);
        pair_create(&g->means,  GL_RGBA16F, GL_RGBA16F, g->width, g->height);
        pair_create(&g->guide,  GL_RGBA32F, GL_RGBA16F, g->width, g->height);
        pair_create(&g->result, GL_RGBA16F, GL_RGBA16F, g->width, g->height);
        texture_create(&g->surface, GL_RG32UI, g->width, g->height);
        fbo_create(&g->fbo_begin, g->sum.light, g->sum.visibility, g->surface);
        if (scale > 1) {
            texture_create(&g->depth,  GL_R32F, g->width, g->height);
            texture_create(&g->normal, GL_RG16, g->width, g->height);
            fbo_create(&g->fbo_surfaces, g->depth, g->normal, 0);
        }
    }
    layers_t* l = &g->layers;
    if (!has_layers(rt)) {
        if (l->fbo) layers_free(l);
    } else if (!l->fbo) {
        texture_create(&l->light,     GL_RGBA32F, g->width, g->height);
        texture_create(&l->reference, GL_RGBA32F, g->width, g->height);
        texture_create(&l->features,  GL_RGBA32F, g->width, g->height);
        texture_create(&l->result,    GL_RGBA16F, g->width, g->height);
        fbo_create(&l->fbo,        l->light, l->reference, l->features);
        fbo_create(&l->fbo_carry,  g->means.light, g->means.visibility, g->guide.visibility);
        fbo_create(&l->fbo_look,   g->guide.light, 0, 0);
        fbo_create(&l->fbo_result, l->result, 0, 0);
        if (g == rt->grid || g == rt->shown) rt->key = 0;       // There are no sums of them yet
    }
    return g;
}

md_gl_rt_t* md_gl_rt_create(void) {
    md_gl_rt_t* rt = md_alloc(md_get_heap_allocator(), sizeof(md_gl_rt_t));
    md_memset(rt, 0, sizeof(md_gl_rt_t));
    rt->parts = rt->part_samples = 1;
    rt->units_used = 6;
    md_gl_rt_set_volumes(rt, NULL, 0, NULL);
    for (int i = 0; i < FILTER_COUNT; ++i) {
        char defines[32], name[32];
        const int len = snprintf(defines, sizeof(defines), "#define PASS %i\n", i);
        snprintf(name, sizeof(name), "ray tracing filter %i", i);
        rt->filter[i] = md_gl_program_create(&(md_gl_program_desc_t){.name = name, .vert = {QUAD_VERT}, .frag = {{defines, (size_t)len}, MD_GL_SRC(rt_filter_frag)}});
        if (!rt->filter[i]) {
            md_gl_rt_destroy(rt);
            return NULL;
        }
    }
    glGenVertexArrays(1, &rt->vao);
    glGenFramebuffers(1, &rt->fbo);
    return rt;
}

void md_gl_rt_destroy(md_gl_rt_t* rt) {
    if (!rt) return;
    // 0 is ignored
    for (int i = 0; i < FILTER_COUNT; ++i) glDeleteProgram(rt->filter[i]);
    const GLuint* programs = &rt->trace[0][0][0][0];
    for (size_t i = 0; i < sizeof(rt->trace) / sizeof(GLuint); ++i) glDeleteProgram(programs[i]);
    const buffer_t buffers[] = {rt->nodes, rt->children, rt->solids, rt->normals};
    for (size_t i = 0; i < MD_COUNTOF(buffers); ++i) {
        glDeleteTextures(1, &buffers[i].tex);
        glDeleteBuffers(1, &buffers[i].buf);
    }
    glDeleteTextures(MD_GL_RT_VOLUMES_MAX, rt->bounds);
    for (int i = 0; i < MD_GL_RT_SCALE_MAX; ++i) grid_free(&rt->grids[i]);
    pair_free(&rt->of_beside);
    glDeleteFramebuffers(1, &rt->fbo);
    glDeleteVertexArrays(1, &rt->vao);
    md_free(md_get_heap_allocator(), rt, sizeof(md_gl_rt_t));
}

// ### PASSES ###

// The program in use
typedef struct program_t {
    GLuint id;
    int    units;
} program_t;

static program_t use(GLuint id) {
    glUseProgram(id);
    return (program_t){.id = id};
}

static GLint loc(const program_t* p, const char* name) { return glGetUniformLocation(p->id, name); }
static void set_int  (const program_t* p, const char* name, int v)                  { glUniform1i(loc(p, name), v); }
static void set_float(const program_t* p, const char* name, float v)                { glUniform1f(loc(p, name), v); }
static void set_vec2 (const program_t* p, const char* name, float x, float y)       { glUniform2f(loc(p, name), x, y); }
static void set_vec3 (const program_t* p, const char* name, md_float3_t v)          { glUniform3f(loc(p, name), v.x, v.y, v.z); }
static void set_vec4 (const program_t* p, const char* name, md_float4_t v)          { glUniform4f(loc(p, name), v.x, v.y, v.z, v.w); }
static void set_mat4 (const program_t* p, const char* name, md_float4x4_t m)        { glUniformMatrix4fv(loc(p, name), 1, GL_FALSE, &m.elem[0][0]); }
static void set_mat3 (const program_t* p, const char* name, md_float3x3_t m)        { glUniformMatrix3fv(loc(p, name), 1, GL_FALSE, &m.elem[0][0]); }
static void set_texture(program_t* p, const char* name, GLenum target, GLuint tex) {
    glUniform1i(loc(p, name), p->units);
    glActiveTexture((GLenum)(GL_TEXTURE0 + p->units++));
    glBindTexture(target, tex);
}

static void draw_into(const md_gl_rt_t* rt, GLuint fbo) {
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, fbo);
    if (rt->rehearsing) glViewport(-2, -2, 1, 1);
    glDrawArrays(GL_TRIANGLES, 0, 3);
}

// What is asked for, as the passes have it
typedef struct frame_t {
    md_gl_rt_desc_t desc;
    md_float4x4_t view, world;          // World to view, and back
    md_float4x4_t proj, proj_still, proj_layers;
    float         near_plane;
    md_directional_light_t key;
    md_float3_t   light_dir;
} frame_t;

#define LAYERS_ROUGHNESS 0.3f       // If it is not said
#define LAYERS_F0 0.04f
// The samples a pixel is to have while the view moves, else it gets some whichever part it is in. More of the translucent, whose light is
// not carried far (CARRY_LAYERS). That costs about a millisecond in a fast turn, so not where the parts are as many as this already, for
// want of time
#define NEEDED 0.5f
#define LAYERS_NEEDED 1.0f
#define PARTS_HURRIED 8

// As surface_shade.glsl has it
static float layers_roughness(const md_gl_rt_desc_t* desc) {
    return desc->layers_roughness > 0.0f ? MD_CLAMP(desc->layers_roughness, 0.04f, 1.0f) : LAYERS_ROUGHNESS;
}

static bool is_perspective(const md_float4x4_t* P) { return P->elem[2][3] != 0.0f; }

// The projection to a grid: as that of the pixels its own are, their middles where its own are
static md_float4x4_t proj_on(const md_gl_rt_t* rt, const grid_t* g, md_float4x4_t P) {
    if (g->scale == 1) return P;
    const float full[2] = {(float)rt->width, (float)rt->height}, coarse[2] = {(float)g->width, (float)g->height};
    for (int i = 0; i < 2; ++i) {
        const float a = coarse[i] * (float)g->scale / full[i], b = a - 1.0f + (1.0f - (float)g->scale) / full[i];
        for (int c = 0; c < 4; ++c) P.elem[c][i] = (P.elem[c][i] - b * P.elem[c][3]) / a;
    }
    return P;
}

static int key_samples(const md_gl_rt_t* rt, const frame_t* f) {
    return f->desc.moving ? f->desc.key_samples : rt->part_samples;
}

static void set_surfaces(program_t* p, const frame_t* f, const grid_t* g) {
    set_texture(p, "u_depth",  GL_TEXTURE_2D, g->depth  ? g->depth  : f->desc.gbuffer->depth);
    set_texture(p, "u_normal", GL_TEXTURE_2D, g->normal ? g->normal : f->desc.gbuffer->normal);
}

// Or of the layers only what there is in each pixel (TRACE_LOOK), into the guide, which has no use until the light is filtered
static void add_samples(md_gl_rt_t* rt, const frame_t* f, trace_t what) {
    const md_gl_rt_desc_t* desc = &f->desc;
    const grid_t* g = rt->grid;
    const bool layers = what != TRACE_SURFACES;
    const GLuint program = trace_program(rt, what);
    if (!program) return;
    program_t p = use(program);
    set_surfaces(&p, f, g);
    set_texture(&p, "u_nodes",    GL_TEXTURE_BUFFER, rt->nodes.tex);
    set_texture(&p, "u_children", GL_TEXTURE_BUFFER, rt->children.tex);
    set_texture(&p, "u_solids",   GL_TEXTURE_BUFFER, rt->solids.tex);
    set_int (&p, "u_root", rt->root);
    set_mat4(&p, "u_clip_to_world", md_float4x4_mul(f->world, md_float4x4_inverse(proj_on(rt, g, layers ? f->proj_layers : f->proj))));
    set_mat3(&p, "u_view_to_world", md_float3x3_from_float4x4(f->world));
    set_vec3(&p, "u_eye", md_float3_from_float4(f->world.col[3]));
    set_vec3(&p, "u_tolerance", md_float3_set(rt->tolerance.error, rt->tolerance.error_distance, rt->tolerance.error_max));
    set_vec3(&p, "u_tolerance_eye", rt->tolerance.eye);
    const md_environment_light_t* surroundings = &desc->shading.lighting.environment;
    set_vec3 (&p, "u_up",  md_float3_normalize(surroundings->up));
    set_vec2 (&p, "u_inv_size", 1.0f / (float)g->width, 1.0f / (float)g->height);
    set_vec3 (&p, "u_light_dir", f->light_dir);
    set_float(&p, "u_light_radius", (float)MD_DEG_TO_RAD(f->key.radius));
    set_vec3 (&p, "u_light_irradiance", f->key.irradiance);
    set_vec3 (&p, "u_sky",    surroundings->sky_radiance);
    set_vec3 (&p, "u_ground", surroundings->ground_radiance);
    set_float(&p, "u_linear_colors", desc->shading.colors == MD_GL_COLORS_LINEAR ? 1.0f : 0.0f);
    set_int  (&p, "u_bounces", desc->bounces);
    set_float(&p, "u_bounce_light", desc->bounce_light);
    set_int  (&p, "u_samples", rt->part_samples);
    set_int  (&p, "u_first_sample", rt->first + rt->samples);
    set_int  (&p, "u_parts", rt->parts);
    set_int  (&p, "u_part", rt->part);
    set_texture(&p, "u_carried_light", GL_TEXTURE_2D, g->means.light);
    set_float(&p, "u_needed", !desc->moving ? 0.0f : layers && rt->parts < PARTS_HURRIED ? LAYERS_NEEDED : NEEDED);
    set_int  (&p, "u_key_samples", key_samples(rt, f));
    set_int  (&p, "u_key_everywhere", desc->moving && !desc->beside ? 1 : 0);
    if (kind_of(rt) > 0) {
        set_texture(&p, "u_normals", GL_TEXTURE_BUFFER, rt->normals.tex);
        set_int(&p, "u_caps", (int)rt->caps);
        if (kind_of(rt) > 1) glUniform1fv(loc(&p, "u_density"), (GLsizei)rt->density_count, rt->density);
    }
    for (size_t i = 0; i < rt->info.volumes && what != TRACE_LOOK; ++i) {
        const md_gl_rt_volume_t* v = &rt->volumes[i];
        const float extent = v->range_end - v->range_beg;
        char name[64];
#define AT(array, k) (snprintf(name, sizeof(name), "%s[%i]", array, (int)(k)), name)
        set_texture(&p, AT("u_volume", i),   GL_TEXTURE_3D, v->values);
        set_texture(&p, AT("u_transfer", i), GL_TEXTURE_2D, v->transfer);
        set_texture(&p, AT("u_bounds", i),   GL_TEXTURE_3D, rt->bounds[i]);
        set_mat4(&p, AT("u_world_to_volume", i), md_float4x4_inverse(v->model));
        set_vec2(&p, AT("u_transfer_range", i), v->range_beg, extent != 0.0f ? 1.0f / extent : 0.0f);
        set_int (&p, AT("u_volume_plane_count", i), (int)v->plane_count);
        for (uint32_t k = 0; k < v->plane_count; ++k) set_vec4(&p, AT("u_volume_planes", i * 8 + k), v->planes[k]);
#undef AT
    }
    if (layers) {
        // As what they are drawn with (md_gl_surface.c)
        const md_gl_basic_shading_t* basic = &desc->shading.basic;
        md_float3_t box[2];
        layers_box(box, rt);
        set_float(&p, "u_roughness", layers_roughness(desc));
        set_float(&p, "u_F0", LAYERS_F0);
        set_float(&p, "u_basic", desc->shading.mode == MD_GL_SHADING_BASIC ? 1.0f : 0.0f);
        set_float(&p, "u_basic_ambient",  MD_CLAMP(basic->ambient, 0.0f, 1.0f));
        set_float(&p, "u_basic_specular", MD_MAX(basic->specular, 0.0f));
        set_float(&p, "u_basic_light",    MD_MAX(basic->light, 0.0f));
        set_float(&p, "u_shadows", desc->shadows ? 1.0f : 0.0f);
        set_vec3 (&p, "u_layers_min", box[0]);
        set_vec3 (&p, "u_layers_max", box[1]);
    }

    if (what == TRACE_LOOK) {
        draw_into(rt, g->layers.fbo_look);
    } else {
        glEnable(GL_BLEND);
        glBlendEquation(GL_FUNC_ADD);
        glBlendFunc(GL_ONE, GL_ONE);
        draw_into(rt, layers ? g->layers.fbo : g->sum.fbo);
        glDisable(GL_BLEND);
    }
    rt->units_used = MD_MAX(rt->units_used, p.units);
}

// View space from the pixel and the depth: x = ((2 px / w - 1) + P20) / P00 * -z, of an orthographic view (.. - P30) / P00
static md_float4_t unproject(const md_gl_rt_t* rt, const grid_t* g, md_float4x4_t proj) {
    const md_float4x4_t P = proj_on(rt, g, proj);
    const float ox = is_perspective(&P) ? P.elem[2][0] : -P.elem[3][0], oy = is_perspective(&P) ? P.elem[2][1] : -P.elem[3][1];
    return md_float4_set(2.0f / ((float)g->width * P.elem[0][0]), 2.0f / ((float)g->height * P.elem[1][1]), (ox - 1.0f) / P.elem[0][0], (oy - 1.0f) / P.elem[1][1]);
}

// A pair of the light and the visibility, and the surfaces they are at
static void set_input(program_t* p, const md_gl_rt_t* rt, const frame_t* f, const grid_t* g, const pair_t* from) {
    const md_float4x4_t* P = &f->proj;
    set_texture(p, "u_light",      GL_TEXTURE_2D, from->light);
    set_texture(p, "u_visibility", GL_TEXTURE_2D, from->visibility);
    set_surfaces(p, f, g);
    // z of view space from that of the device: (P32 - z P33) / (z P23 - P22), where z = 1 - 2 d by the reversed depth d
    set_vec4 (p, "u_linearize", md_float4_set(2.0f * P->elem[3][3], P->elem[3][2] - P->elem[3][3], -2.0f * P->elem[2][3], P->elem[2][3] - P->elem[2][2]));
    set_vec4 (p, "u_unproject", unproject(rt, g, *P));
    set_float(p, "u_perspective", is_perspective(P) ? 1.0f : 0.0f);
}

// ### FROM VIEW TO VIEW ###
//
// The light is at the surfaces, whatever they are seen from: what was found of it is looked up where they were on screen in the last
// view, and the sums of this one begin with it. But the lights turn with the view. How much of what was found is still true then
// was measured (a protein of spheres, a key light of 10 degrees): turned by 16 degrees, what lights the surfaces from all around
// and from each other is off by as much as the mean of 400 samples is. The shadow of the key light is off by as much as that of
// 35 after 2 degrees, and of 3 after 8.
//
// What is seen through the translucent is at many distances at once, and only one of them can be followed (PASS_LAYERS_CARRY): it is
// soon off, by the more the longer it is carried, and has the shortest memory but for the key light.

#define CARRY_LIGHT          15.0f      // Degrees the lights turn until a third (1 / e) of them is left
#define CARRY_LAYERS         3.0f
#define CARRY_KEY            0.07f      // The same for the key light, in radii of it
#define CARRY_KEY_RADIUS_MIN 1.0e-3f
#define CARRY_LIGHT_MOVED    1.0f       // And how far the atoms move until then
#define CARRY_KEY_MOVED      0.3f
#define CARRY_LAYERS_MOVED   1.0f

typedef struct turned_t { float light, key, layers; } turned_t;     // What is left of the samples of each

static turned_t turned(const frame_t* f, const grid_t* from) {
    const float radius = (float)MD_DEG_TO_RAD(f->key.radius);
    const float angle  = acosf(MD_CLAMP(md_float3_dot(f->light_dir, from->last.light_dir), -1.0f, 1.0f));
    const float moved  = f->desc.followed ? f->desc.moved : 0.0f;
    return (turned_t){
        .light  = expf(-angle / (float)MD_DEG_TO_RAD(CARRY_LIGHT) - moved / CARRY_LIGHT_MOVED),
        .key    = expf(-angle / (CARRY_KEY * MD_MAX(radius, CARRY_KEY_RADIUS_MIN)) - moved / CARRY_KEY_MOVED),
        .layers = expf(-angle / (float)MD_DEG_TO_RAD(CARRY_LAYERS) - moved / CARRY_LAYERS_MOVED),
    };
}

// Samples of the one grid to one of the other: a finer one shares each between more pixels
static float worth(const grid_t* to, const grid_t* from) {
    const float r = (float)to->scale / (float)from->scale;
    return MD_MIN(r * r, 1.0f);
}

static void begin_surfaces(const md_gl_rt_t* rt, const frame_t* f, const grid_t* from) {
    const grid_t* g = rt->grid;
    md_gl_section_push("Carry");
    if (from) {
        const turned_t keep = turned(f, from);
        program_t p = use(rt->filter[FILTER_CARRY]);
        set_input(&p, rt, f, g, &from->sum);
        set_texture(&p, "u_last_surface", GL_TEXTURE_2D, from->surface);
        set_mat4 (&p, "u_to_last", md_float4x4_mul(from->last.view, f->world));
        set_mat4 (&p, "u_last_proj", proj_on(rt, from, from->last.proj_still));
        set_mat4 (&p, "u_proj", proj_on(rt, g, f->proj_still));
        set_vec4 (&p, "u_last_unproject", unproject(rt, from, from->last.proj));
        set_float(&p, "u_most", (float)f->desc.carry_most);
        set_vec2 (&p, "u_keep", keep.light, keep.key);
        set_float(&p, "u_worth", worth(g, from));
        set_texture(&p, "u_velocity", GL_TEXTURE_2D, f->desc.gbuffer->velocity);
        set_int  (&p, "u_followed", f->desc.followed ? 1 : 0);
        set_float(&p, "u_moved", f->desc.moved);
        set_int  (&p, "u_scale", g->scale);
        draw_into(rt, g->means.fbo);
    } else {
        // All begins anew: none of any pixel, nor of its layers
        const float none[4] = {0};
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, g->means.fbo);
        glClearBufferfv(GL_COLOR, 0, none);
        glClearBufferfv(GL_COLOR, 1, none);
    }
    program_t p = use(rt->filter[FILTER_BEGIN]);
    set_input(&p, rt, f, g, &g->means);
    draw_into(rt, g->fbo_begin);
    md_gl_section_pop();
}

static void begin_layers(md_gl_rt_t* rt, const frame_t* f, const grid_t* from) {
    const grid_t* g = rt->grid;
    md_gl_section_push("Carry layers");
    if (from) {
        add_samples(rt, f, TRACE_LOOK);
        md_float3_t box[2];
        layers_box(box, rt);
        program_t p = use(rt->filter[FILTER_LAYERS_CARRY]);
        set_texture(&p, "u_light",     GL_TEXTURE_2D, from->layers.light);
        set_texture(&p, "u_reference", GL_TEXTURE_2D, from->layers.reference);
        set_texture(&p, "u_features",  GL_TEXTURE_2D, from->layers.features);
        set_texture(&p, "u_here",      GL_TEXTURE_2D, g->guide.light);
        set_vec4 (&p, "u_unproject", unproject(rt, g, f->proj_still));
        set_vec4 (&p, "u_last_unproject", unproject(rt, from, from->last.proj_still));
        set_float(&p, "u_near", f->near_plane);
        set_float(&p, "u_last_near", from->last.near_plane);
        set_float(&p, "u_perspective", is_perspective(&f->proj) ? 1.0f : 0.0f);
        set_mat4 (&p, "u_to_last", md_float4x4_mul(from->last.view, f->world));
        set_mat4 (&p, "u_last_proj", proj_on(rt, from, from->last.proj_still));
        set_vec3 (&p, "u_middle", md_float4x4_mul_float3(f->view, md_float3_mul1(md_float3_add(box[0], box[1]), 0.5f), 1.0f));
        set_float(&p, "u_most", (float)f->desc.carry_most);
        set_float(&p, "u_keep", turned(f, from).layers);
        set_float(&p, "u_worth", worth(g, from));
        draw_into(rt, g->layers.fbo_carry);
    }
    program_t p = use(rt->filter[FILTER_LAYERS_BEGIN]);
    set_texture(&p, "u_light",     GL_TEXTURE_2D, g->means.light);
    set_texture(&p, "u_reference", GL_TEXTURE_2D, g->means.visibility);
    set_texture(&p, "u_features",  GL_TEXTURE_2D, g->guide.visibility);
    draw_into(rt, g->layers.fbo);
    md_gl_section_pop();
}

// What is written by a fit (u_output of rt_filter.frag)
typedef enum { FIT_GUIDE, FIT_RESULT, FIT_AGAIN } fit_t;

// Without a guide: from all pixels around that are of the same surface
static void fit(const md_gl_rt_t* rt, const frame_t* f, const pair_t* from, const pair_t* guide, int radius, fit_t what, GLuint fbo) {
    // Screen space is off by about a tenth, more where things are thin
    const float SCREEN_SPACE_ERROR = 0.12f;
    const grid_t* g = rt->grid;
    program_t p = use(rt->filter[FILTER_FIT]);
    set_input(&p, rt, f, g, from);
    // Something has to be bound
    set_texture(&p, "u_guide",          GL_TEXTURE_2D, guide ? guide->light : from->light);
    set_texture(&p, "u_guide_variance", GL_TEXTURE_2D, guide ? guide->visibility : from->visibility);
    set_int  (&p, "u_guided", guide ? 1 : 0);
    set_int  (&p, "u_output", what);
    set_float(&p, "u_expected", SCREEN_SPACE_ERROR * SCREEN_SPACE_ERROR);
    set_float(&p, "u_shadows", f->desc.shadows ? 1.0f : 0.0f);
    set_int  (&p, "u_radius", radius);
    set_int  (&p, "u_sparse", f->desc.moving ? 1 : 0);
    set_vec3 (&p, "u_guard", md_float3_set(3.0f, 3.0f, 2.0f));
    draw_into(rt, fbo);
}

// What is left after the wide filter is filtered once more, by a small one: that takes a fifth of it at one sample and a tenth at eight, and
// from there on more of what is to be seen than of the noise
static bool few_samples(const md_gl_rt_t* rt) {
    const int FEW = 8;
    return !rt->carried && !rt->rehearsing && rt->samples <= FEW;
}

// What the samples come to: their means, the noise taken out, and how much of them to use
static void resolve(md_gl_rt_t* rt, const frame_t* f) {
    grid_t* g = rt->grid;
    program_t p = use(rt->filter[FILTER_MEAN]);
    set_input(&p, rt, f, g, &g->sum);
    set_float(&p, "u_even", 0.2f);
    draw_into(rt, g->means.fbo);
    md_gl_section_push("Denoise");
    fit(rt, f, &g->means, NULL, 2, FIT_GUIDE, g->guide.fbo);
    if (few_samples(rt)) {
        if (!g->again.fbo) pair_create(&g->again, GL_RGBA16F, GL_RGBA16F, g->width, g->height);
        fit(rt, f, &g->means, &g->guide, 6, FIT_AGAIN, g->again.fbo);
        fit(rt, f, &g->again, NULL, 2, FIT_RESULT, g->result.fbo);
    } else {
        pair_free(&g->again);
        fit(rt, f, &g->means, &g->guide, 6, FIT_RESULT, g->result.fbo);
    }
    md_gl_section_pop();
}

// The surfaces for the coarse grid
static void shrink_surfaces(const md_gl_rt_t* rt, const frame_t* f) {
    program_t p = use(rt->filter[FILTER_SHRINK]);
    set_texture(&p, "u_depth",  GL_TEXTURE_2D, f->desc.gbuffer->depth);
    set_texture(&p, "u_normal", GL_TEXTURE_2D, f->desc.gbuffer->normal);
    set_int(&p, "u_scale", rt->grid->scale);
    draw_into(rt, rt->grid->fbo_surfaces);
}

// Its result for all pixels
static void enlarge(const md_gl_rt_t* rt, const frame_t* f) {
    const grid_t *g = rt->grid, *all = &rt->grids[0];
    const bool beside = f->desc.beside;
    md_gl_section_push("Enlarge");
    glViewport(0, 0, rt->width, rt->height);
    program_t p = use(rt->filter[beside ? FILTER_BESIDE : FILTER_ENLARGE]);
    if (beside) {
        set_texture(&p, "u_still_light",      GL_TEXTURE_2D, all->result.light);
        set_texture(&p, "u_still_visibility", GL_TEXTURE_2D, all->result.visibility);
        set_texture(&p, "u_last_surface",     GL_TEXTURE_2D, all->surface);
        set_mat4(&p, "u_to_last", md_float4x4_mul(all->last.view, f->world));
        set_mat4(&p, "u_last_proj", all->last.proj);
        set_vec4(&p, "u_last_unproject", unproject(rt, all, all->last.proj));
    }
    set_input(&p, rt, f, all, &g->result);
    set_texture(&p, "u_coarse_depth",  GL_TEXTURE_2D, g->depth);
    set_texture(&p, "u_coarse_normal", GL_TEXTURE_2D, g->normal);
    set_vec4(&p, "u_coarse_unproject", unproject(rt, g, f->proj));
    set_int (&p, "u_scale", g->scale);
    draw_into(rt, beside ? rt->of_beside.fbo : all->result.fbo);
    md_gl_section_pop();
}

static void fit_layers(const md_gl_rt_t* rt, const frame_t* f, const pair_t* from, GLuint guide, int radius, fit_t what, GLuint fbo) {
    // The image has no shadows at all of its own
    const float UNLIT_ERROR = 0.25f;
    const grid_t* g = rt->grid;
    program_t p = use(rt->filter[FILTER_LAYERS_FIT]);
    set_texture(&p, "u_light",     GL_TEXTURE_2D, from->light);
    set_texture(&p, "u_reference", GL_TEXTURE_2D, from->visibility);
    set_texture(&p, "u_features",  GL_TEXTURE_2D, g->layers.features);
    set_texture(&p, "u_guide",     GL_TEXTURE_2D, guide ? guide : from->light);
    set_int  (&p, "u_guided", guide ? 1 : 0);
    set_int  (&p, "u_radius", radius);
    set_int  (&p, "u_sparse", f->desc.moving ? 1 : 0);
    set_int  (&p, "u_output", what);
    set_float(&p, "u_expected", UNLIT_ERROR * UNLIT_ERROR);
    draw_into(rt, fbo);
}

// What the image of the translucent is to be scaled by, from the samples of them. The means and the guide are done with by then
static void resolve_layers(const md_gl_rt_t* rt, const frame_t* f) {
    const grid_t* g = rt->grid;
    md_gl_section_push("Layers");
    program_t p = use(rt->filter[FILTER_LAYERS_MEAN]);
    set_texture(&p, "u_light",     GL_TEXTURE_2D, g->layers.light);
    set_texture(&p, "u_reference", GL_TEXTURE_2D, g->layers.reference);
    set_texture(&p, "u_features",  GL_TEXTURE_2D, g->layers.features);
    set_float(&p, "u_even", 0.2f);
    draw_into(rt, g->means.fbo);
    fit_layers(rt, f, &g->means, 0, 2, FIT_GUIDE, g->guide.fbo);
    if (few_samples(rt)) {          // The surfaces come first, and have made the textures for it
        fit_layers(rt, f, &g->means, g->guide.light, 6, FIT_AGAIN, g->again.fbo);
        fit_layers(rt, f, &g->again, 0, 2, FIT_RESULT, g->layers.fbo_result);
    } else {
        fit_layers(rt, f, &g->means, g->guide.light, 6, FIT_RESULT, g->layers.fbo_result);
    }
    md_gl_section_pop();
}

// The passes of a view that moves, from this one that does not, drawn beside their targets. The driver compiles a program when it is
// first drawn with, and again for other kinds of textures and targets: the first frame of a turn would wait half a second for them
static void rehearse(md_gl_rt_t* rt, const frame_t* still) {
    frame_t f = *still;
    grid_t* const from = rt->grid;
    f.desc.moving = true;
    rt->rehearsing = true;
    rt->grid = ensure_grid(rt, MD_CLAMP(f.desc.moving_scale, 2, MD_GL_RT_SCALE_MAX));
    shrink_surfaces(rt, &f);
    begin_surfaces(rt, &f, from);
    add_samples(rt, &f, TRACE_SURFACES);
    if (has_layers(rt)) {
        begin_layers(rt, &f, from);
        add_samples(rt, &f, TRACE_LAYERS);
    }
    resolve(rt, &f);
    if (has_layers(rt)) resolve_layers(rt, &f);
    enlarge(rt, &f);
    rt->rehearsing = false;
    rt->grid = from;
}

// The light of a view beside the one that stands still, whose samples stay as they are
static md_gl_rt_light_t trace_beside(md_gl_rt_t* rt, const frame_t* f) {
    const int PARTS = 4096;             // All but none, as samples are of what is new
    const int FIRST = 1 << 20;
    grid_t* const still = rt->grid;
    const int parts = rt->parts, part = rt->part, part_samples = rt->part_samples, samples = rt->samples, first = rt->first;
    const bool carried = rt->carried;
    if (!rt->of_beside.fbo) pair_create(&rt->of_beside, GL_RGBA16F, GL_RGBA16F, rt->width, rt->height);
    grid_t* g = ensure_grid(rt, MD_CLAMP(f->desc.moving_scale, 2, MD_GL_RT_SCALE_MAX));
    const bool layers = has_layers(rt);

    rt->grid    = g;
    rt->first   = FIRST + rt->beside;   // Those of the view that stands still go on without a gap
    rt->beside += MD_MAX(f->desc.samples, 1);
    rt->samples = 0;
    rt->carried = true;
    rt->parts   = PARTS;
    rt->part    = 0;
    rt->part_samples = MD_MAX(f->desc.samples, 1);
    glViewport(0, 0, g->width, g->height);
    shrink_surfaces(rt, f);
    begin_surfaces(rt, f, still);
    md_gl_section_push("Trace");
    add_samples(rt, f, TRACE_SURFACES);
    md_gl_section_pop();
    if (layers) {
        begin_layers(rt, f, still);
        md_gl_section_push("Trace layers");
        add_samples(rt, f, TRACE_LAYERS);
        md_gl_section_pop();
    }
    resolve(rt, f);
    if (layers) resolve_layers(rt, f);
    enlarge(rt, f);

    rt->first   = first;
    rt->grid    = still;
    rt->samples = samples;
    rt->carried = carried;
    rt->parts   = parts;
    rt->part    = part;
    rt->part_samples = part_samples;
    return (md_gl_rt_light_t){
        .traced       = {.light = rt->of_beside.light, .visibility = rt->of_beside.visibility},
        .layers       = layers ? g->layers.result : 0,
        .layers_scale = g->scale,
        .samples      = samples,
        .done         = true,
    };
}

void md_gl_rt_drop_beside(md_gl_rt_t* rt) {
    if (rt && rt->of_beside.fbo) pair_free(&rt->of_beside);
}

bool md_gl_rt_between_parts(const md_gl_rt_t* rt) { return rt && rt->part > 0; }

void md_gl_rt_restart(md_gl_rt_t* rt, int first_sample) {
    if (!rt) return;
    rt->key      = 0;
    rt->resolved = 0;
    rt->first    = first_sample;
    rt->turn     = rt->beside = 0;
    rt->samples  = rt->part = 0;
}

static md_float4x4_t matrix_of(const float* m) {
    md_float4x4_t M;
    md_memcpy(&M, m, sizeof(M));
    return M;
}

static bool all_sampled(const md_gl_rt_t* rt, const frame_t* f) {
    return rt->samples >= f->desc.samples_max && !f->desc.moving;
}

// Only between the parts are the sums of as many samples everywhere, but for what was carried over. The result stays until there are a fifth
// more samples than it is of, or all of them: filtering takes as long as a few samples, and what so few add to many is not seen
static bool resolve_due(const md_gl_rt_t* rt, const frame_t* f, uint64_t of) {
    return rt->part == 0 && (of != rt->resolved || (rt->samples > rt->resolved_samples && (all_sampled(rt, f) || rt->samples * 5 >= rt->resolved_samples * 6)));
}

static md_gl_rt_light_t trace(md_gl_rt_t* rt, const frame_t* f) {
    const md_gl_rt_desc_t* desc = &f->desc;
    ensure_size(rt, desc->gbuffer->width, desc->gbuffer->height);
    grid_t* all_pixels = ensure_grid(rt, 1);        // Which has the result of a coarser one too
    grid_t* g = desc->moving && !desc->beside ? ensure_grid(rt, MD_CLAMP(desc->moving_scale, 1, MD_GL_RT_SCALE_MAX)) : all_pixels;
    const bool layers = has_layers(rt);

    // What the samples are of
    const md_environment_light_t* surroundings = &desc->shading.lighting.environment;
    const md_gl_basic_shading_t*  basic = &desc->shading.basic;
    const float lit[] = {
        f->key.irradiance.x, f->key.irradiance.y, f->key.irradiance.z, f->key.radius, (float)desc->bounces, desc->bounce_light,
        surroundings->sky_radiance.x, surroundings->sky_radiance.y, surroundings->sky_radiance.z, surroundings->ground_radiance.x, surroundings->ground_radiance.y, surroundings->ground_radiance.z,
        (float)desc->shading.mode, (float)desc->shading.colors, basic->light, basic->ambient, basic->specular, desc->shadows ? 1.0f : 0.0f,
        layers_roughness(desc),
    };
    const uint64_t lit_key = md_hash64(lit, sizeof(lit), desc->scene_key);
    // Where the lights are is not part of that: they turn with the view, and what was found is worth less by how far (turned)
    const float directions[] = {f->light_dir.x, f->light_dir.y, f->light_dir.z, surroundings->up.x, surroundings->up.y, surroundings->up.z};
    uint64_t key = md_hash64(directions, sizeof(directions), lit_key);
    key = md_hash64(&f->view, sizeof(f->view), key);
    key = md_hash64(&f->proj_still, sizeof(f->proj_still), key);
    key = key ? key : 1;

    glBindVertexArray(rt->vao);
    glViewport(0, 0, g->width, g->height);
    glDisable(GL_DEPTH_TEST);
    glDisable(GL_SCISSOR_TEST);
    glDisable(GL_CULL_FACE);
    glDisable(GL_BLEND);
    glColorMask(1, 1, 1, 1);

    if (desc->beside) {
        if (g == rt->grid && rt->lit && lit_key == rt->lit_key) return trace_beside(rt, f);
        return (md_gl_rt_light_t){.done = true};
    }

    const bool other = key != rt->key || g != rt->grid || desc->moving;                     // than the last frame's
    const bool carry = other && rt->key && (lit_key == rt->lit_key || desc->followed);      // what is seen, but from elsewhere, or as it moves
    // A view that stops is shown as it was while it moved, until each of its pixels has a sample: with those of some parts only, the parts
    // would be seen. Should it go on before that, then so does the light from there, which has more samples to it
    const bool stopped = other && !desc->moving && key == rt->key && rt->lit;
    const grid_t* from = carry ? rt->shown : NULL;
    rt->grid = g;
    if (other && !stopped) rt->shown = g;
    if (g->scale > 1) shrink_surfaces(rt, f);
    if (other) {
        rt->first += rt->samples + (rt->part > 0 ? rt->part_samples : 0);
        rt->samples = rt->part = rt->resolved_samples = 0;
        rt->lit = stopped;
        rt->carried = from != NULL;
        begin_surfaces(rt, f, from);
    }

    const uint64_t of = md_hash64(&desc->shadows, sizeof(desc->shadows), key);
    bool first = true;
    for (bool more = !all_sampled(rt, f); more; first = false) {
        if (desc->moving) {
            rt->parts = MD_MAX(desc->parts, 1);
            rt->part  = rt->turn++ % rt->parts;
            rt->part_samples = MD_MAX(desc->samples, 1);
        } else if (rt->part == 0) {
            rt->parts = MD_MAX(desc->parts, 1);
            rt->part_samples = MD_MAX(desc->samples, 1);
        }
        md_gl_section_push("Trace");
        add_samples(rt, f, TRACE_SURFACES);
        md_gl_section_pop();
        if (layers) {
            if (other && first) begin_layers(rt, f, from);
            md_gl_section_push("Trace layers");
            add_samples(rt, f, TRACE_LAYERS);
            md_gl_section_pop();
        }
        if (desc->moving) {
            // Not all have as many of them: not counted, but those of a view that stands still go on from there
            rt->first += key_samples(rt, f);
            rt->part = 0;
            break;
        }
        if (++rt->part == rt->parts) {
            rt->part = 0;
            rt->samples += rt->part_samples;
        }
        more = desc->more && desc->more(desc->more_user) && !all_sampled(rt, f) && !resolve_due(rt, f, of);
    }
    if (other) {
        rt->key     = key;
        rt->lit_key = lit_key;
        g->last.view       = f->view;
        g->last.proj       = f->proj;
        g->last.proj_still = f->proj_still;
        g->last.light_dir  = f->light_dir;
        g->last.near_plane = f->near_plane;
    }

    if ((carry && !stopped) || resolve_due(rt, f, of)) {
        resolve(rt, f);
        if (layers) resolve_layers(rt, f);
        if (g->scale > 1) enlarge(rt, f);
        rt->resolved = of;
        rt->resolved_samples = rt->samples;
        rt->shown = g;
        rt->lit   = true;
    }

    bool* rehearsed = &rt->rehearsed[rt->info.scene.copies > 0][kind_of(rt)][rt->info.volumes];
    if (!*rehearsed && !desc->moving && rt->shown == g) {
        rehearse(rt, f);
        *rehearsed = true;
    }
    return (md_gl_rt_light_t){
        .traced       = {.light = rt->lit ? all_pixels->result.light : 0, .visibility = rt->lit ? all_pixels->result.visibility : 0},
        .layers       = rt->lit && layers ? rt->shown->layers.result : 0,
        .layers_scale = rt->shown->scale,
        .samples      = rt->samples,
        .done         = all_sampled(rt, f),
    };
}

md_gl_rt_light_t md_gl_rt_trace(md_gl_rt_t* rt, const md_gl_rt_desc_t* desc) {
    MD_ASSERT(desc && desc->gbuffer && desc->camera.view && desc->camera.proj);
    if (!rt || !rt->valid || rt->failed || desc->gbuffer->width <= 0 || desc->gbuffer->height <= 0) return (md_gl_rt_light_t){.done = true};

    frame_t f = {.desc = *desc, .view = matrix_of(desc->camera.view), .proj = matrix_of(desc->camera.proj)};
    f.proj_still  = desc->proj_still  ? matrix_of(desc->proj_still)  : f.proj;
    f.proj_layers = desc->proj_layers ? matrix_of(desc->proj_layers) : f.proj;
    f.world       = md_float4x4_inverse(f.view);
    f.near_plane  = md_gl_near_plane(&f.proj_still);
    // None is one without light, from above
    if (desc->shading.lighting.num_directional_lights > 0) f.key = desc->shading.lighting.directional_lights[0];
    else f.key.direction = desc->shading.lighting.environment.up;
    f.light_dir = md_float3_normalize(f.key.direction);

    const md_gl_state_t state = md_gl_state_save();
    md_gl_section_push("Ray tracing");
    const md_gl_rt_light_t light = trace(rt, &f);
    for (int i = rt->units_used - 1; i >= 0; --i) {
        glActiveTexture((GLenum)(GL_TEXTURE0 + i));
        glBindTexture(GL_TEXTURE_2D, 0);
        glBindTexture(GL_TEXTURE_3D, 0);
        glBindTexture(GL_TEXTURE_BUFFER, 0);
    }
    md_gl_section_pop();
    md_gl_state_restore(&state);
    // A program that is needed for the first time can fail in the middle of it
    return rt->failed ? (md_gl_rt_light_t){.done = true} : light;
}

void md_gl_rt_shade_layers(md_gl_rt_t* rt, const md_gl_rt_light_t* light, uint32_t radiance) {
    if (!rt || !light->layers || !radiance) return;
    const md_gl_state_t state = md_gl_state_save();
    md_gl_section_push("Light layers");
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, rt->fbo);
    glDrawBuffer(GL_COLOR_ATTACHMENT0);
    glBindVertexArray(rt->vao);
    glViewport(0, 0, rt->width, rt->height);
    glDisable(GL_DEPTH_TEST);
    glDisable(GL_SCISSOR_TEST);
    glDisable(GL_CULL_FACE);
    glDisable(GL_BLEND);
    glColorMask(1, 1, 1, 1);
    GLuint layers = light->layers;
    if (light->layers_scale > 1) {
        layers = rt->grids[0].guide.visibility;     // Of no use after its pass
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, layers, 0);
        program_t p = use(rt->filter[FILTER_LAYERS_ENLARGE]);
        set_texture(&p, "u_light",    GL_TEXTURE_2D, light->layers);
        set_texture(&p, "u_radiance", GL_TEXTURE_2D, radiance);
        set_int(&p, "u_scale", light->layers_scale);
        glDrawArrays(GL_TRIANGLES, 0, 3);
        glBindTexture(GL_TEXTURE_2D, 0);            // The last, the other is bound over
    }
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, radiance, 0);
    // What is there and as much of it as the texture says, which may be less than nothing. The coverage stays
    glEnable(GL_BLEND);
    glBlendEquation(GL_FUNC_ADD);
    glBlendFuncSeparate(GL_DST_COLOR, GL_ONE, GL_ZERO, GL_ONE);
    program_t p = use(rt->filter[FILTER_LAYERS_APPLY]);
    set_texture(&p, "u_light", GL_TEXTURE_2D, layers);
    glDrawArrays(GL_TRIANGLES, 0, 3);
    glBindTexture(GL_TEXTURE_2D, 0);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, 0, 0);
    md_gl_section_pop();
    md_gl_state_restore(&state);
}

// ### SURFACES ###

// A texture of colors, read back. The surfaces of a representation share what they are colored by
typedef struct texels_t {
    GLuint tex;
    GLenum target;
    int    dim[3];
    float* data;
} texels_t;

typedef struct captured_t {
    md_gl_surface_t surface;
    size_t    vertex_count, index_count;
    float*    vertices;             // Position, normal
    float*    values;               // and gradient, where it is colored by them. Else NULL
    uint32_t* indices;
    int       colors;               // Of the textures read, -1: none
} captured_t;

struct md_gl_rt_surfaces_t {
    captured_t* surfaces;
    texels_t*   textures;
};

static void* buffer_read(GLuint buffer, size_t offset, size_t size) {
    void* data = md_alloc(md_get_heap_allocator(), size);
    glBindBuffer(GL_COPY_READ_BUFFER, buffer);
    glGetBufferSubData(GL_COPY_READ_BUFFER, (GLintptr)offset, (GLsizeiptr)size, data);
    glBindBuffer(GL_COPY_READ_BUFFER, 0);
    return data;
}

static int colors_read(md_gl_rt_surfaces_t* s, GLenum target, GLuint tex) {
    for (size_t i = 0; i < md_array_size(s->textures); ++i) if (s->textures[i].tex == tex) return (int)i;
    texels_t t = {.tex = tex, .target = target};
    t.data = texture_read(t.dim, target, tex, 4);
    md_array_push(s->textures, t, md_get_heap_allocator());
    return (int)md_array_size(s->textures) - 1;
}

md_gl_rt_surfaces_t* md_gl_rt_surfaces_read(const md_gl_surface_t* surfaces, size_t count) {
    md_allocator_i* heap = md_get_heap_allocator();
    md_gl_rt_surfaces_t* all = md_alloc(heap, sizeof(*all));
    *all = (md_gl_rt_surfaces_t){0};
    for (size_t i = 0; i < count; ++i) {
        const md_gl_surface_t* s = &surfaces[i];
        if (!s->mesh || s->index_count < 3 || s->index_offset + s->index_count > s->mesh->index_count) continue;
        captured_t c = {.surface = *s, .vertex_count = s->mesh->vertex_count, .index_count = s->index_count / 3 * 3, .colors = -1};
        c.vertices = buffer_read(s->mesh->vbo, 0, c.vertex_count * 6 * sizeof(float));
        c.indices  = buffer_read(s->mesh->ibo, s->index_offset * sizeof(uint32_t), c.index_count * sizeof(uint32_t));
        if (s->coloring == MD_GL_SURFACE_COLOR_VOLUME && s->color_volume) {
            c.colors = colors_read(all, GL_TEXTURE_3D, s->color_volume);
        } else if (s->coloring == MD_GL_SURFACE_VERTEX_FIELD && s->mesh->vbo_value && s->field_colormap) {
            c.values = buffer_read(s->mesh->vbo_value, 0, c.vertex_count * 4 * sizeof(float));
            c.colors = colors_read(all, GL_TEXTURE_2D, s->field_colormap);
        }
        md_array_push(all->surfaces, c, heap);
    }
    return all;
}

void md_gl_rt_surfaces_free(md_gl_rt_surfaces_t* s) {
    if (!s) return;
    md_allocator_i* heap = md_get_heap_allocator();
    for (size_t i = 0; i < md_array_size(s->surfaces); ++i) {
        captured_t* c = &s->surfaces[i];
        md_free(heap, c->vertices, c->vertex_count * 6 * sizeof(float));
        md_free(heap, c->indices, c->index_count * sizeof(uint32_t));
        if (c->values) md_free(heap, c->values, c->vertex_count * 4 * sizeof(float));
    }
    for (size_t i = 0; i < md_array_size(s->textures); ++i) texture_read_free(s->textures[i].data, s->textures[i].dim, 4);
    md_array_free(s->surfaces, heap);
    md_array_free(s->textures, heap);
    md_free(heap, s, sizeof(*s));
}

// Linear between the texels, that of the edge past it
static md_float4_t texels_sample(const texels_t* t, float x, float y, float z) {
    const float p[3] = {x, y, z};
    int   lo[3], hi[3];
    float f[3];
    for (int k = 0; k < 3; ++k) {
        const float at = MD_CLAMP(p[k] * (float)t->dim[k] - 0.5f, 0.0f, (float)(t->dim[k] - 1));
        lo[k] = (int)at;
        hi[k] = MD_MIN(lo[k] + 1, t->dim[k] - 1);
        f[k]  = at - (float)lo[k];
    }
    md_float4_t sum = md_float4_set1(0.0f);
    for (int i = 0; i < 8; ++i) {
        const size_t at = (size_t)((i & 1) ? hi[0] : lo[0]) + (size_t)t->dim[0] * ((size_t)((i & 2) ? hi[1] : lo[1]) + (size_t)t->dim[1] * (size_t)((i & 4) ? hi[2] : lo[2]));
        const float w = ((i & 1) ? f[0] : 1.0f - f[0]) * ((i & 2) ? f[1] : 1.0f - f[1]) * ((i & 4) ? f[2] : 1.0f - f[2]);
        for (int c = 0; c < 4; ++c) sum.elem[c] += w * t->data[at * 4 + (size_t)c];
    }
    return sum;
}

static uint32_t color_bits(md_float4_t c) {
    uint32_t bits = 0;
    for (int k = 0; k < 4; ++k) bits |= (uint32_t)(MD_CLAMP(c.elem[k], 0.0f, 1.0f) * 255.0f + 0.5f) << (8 * k);
    return bits;
}

typedef struct placed_t {
    const captured_t* c;
    const texels_t*   texels;
    md_float4x4_t     normal_to_world;
    float *position, *normal;
    uint32_t* color;                // Of each triangle. 0 is of one that is cut out, as an opaque one has an alpha
} placed_t;

static void surface_place(void* arg, uint32_t beg, uint32_t end, uint32_t thread) {
    (void)thread;
    const placed_t* t = arg;
    for (uint32_t v = beg; v < end; ++v) {
        const float* in = t->c->vertices + (size_t)v * 6;
        const md_float4_t p = md_float4x4_mul_float4(t->c->surface.model, md_float4_set(in[0], in[1], in[2], 1.0f));
        const md_float3_t n = md_float3_normalize(md_float3_from_float4(md_float4x4_mul_float4(t->normal_to_world, md_float4_set(in[3], in[4], in[5], 0.0f))));
        md_memcpy(t->position + (size_t)v * 3, p.elem, sizeof(float) * 3);
        md_memcpy(t->normal   + (size_t)v * 3, n.elem, sizeof(float) * 3);
    }
}

#define SURFACE_OPAQUE(s) ((s)->color.w >= 0.999f)

static void surface_colors(void* arg, uint32_t beg, uint32_t end, uint32_t thread) {
    (void)thread;
    const placed_t* t = arg;
    const md_gl_surface_t* s = &t->c->surface;
    const float extent = s->field_range_end - s->field_range_beg;
    for (uint32_t i = beg; i < end; ++i) {
        const uint32_t* v = t->c->indices + (size_t)i * 3;
        md_float4_t c = md_float4_set1(1.0f);
        if (t->texels && !t->c->values) {
            const float* p[3] = {t->position + (size_t)v[0] * 3, t->position + (size_t)v[1] * 3, t->position + (size_t)v[2] * 3};
            const md_float4_t q = md_float4x4_mul_float4(s->world_to_volume, md_float4_set((p[0][0] + p[1][0] + p[2][0]) / 3.0f, (p[0][1] + p[1][1] + p[2][1]) / 3.0f,
                                                                                          (p[0][2] + p[1][2] + p[2][2]) / 3.0f, 1.0f));
            c = texels_sample(t->texels, q.x, q.y, q.z);
            if (SURFACE_OPAQUE(s)) {
                if (c.w < 0.5f) {       // Cut out (surface_pass.frag)
                    t->color[i] = 0;
                    continue;
                }
                c.w = 1.0f;
            }
        } else if (t->texels) {
            const float* values = t->c->values;
            const float  f = (values[(size_t)v[0] * 4] + values[(size_t)v[1] * 4] + values[(size_t)v[2] * 4]) / 3.0f;
            c = texels_sample(t->texels, extent != 0.0f ? MD_CLAMP((f - s->field_range_beg) / extent, 0.0f, 1.0f) : 0.0f, 0.5f, 0.5f);
            c.w = 1.0f;
        }
        t->color[i] = color_bits(md_float4_mul(c, s->color));
    }
}

void md_gl_rt_surfaces_add(md_gl_rt_scene_t* scene, const md_gl_rt_surfaces_t* surfaces, const md_executor_t* ex) {
    MD_ASSERT(scene);
    if (!surfaces) return;
    md_allocator_i* heap = md_get_heap_allocator();
    for (size_t i = 0; i < md_array_size(surfaces->surfaces); ++i) {
        const captured_t* c = &surfaces->surfaces[i];
        const md_gl_surface_t* s = &c->surface;
        const size_t triangle_count = c->index_count / 3;
        placed_t t = {
            .c = c, .texels = c->colors >= 0 ? &surfaces->textures[c->colors] : NULL, .normal_to_world = md_float4x4_transpose(md_float4x4_inverse(s->model)),
            .position = md_alloc(heap, c->vertex_count * 3 * sizeof(float)), .normal = md_alloc(heap, c->vertex_count * 3 * sizeof(float)), .color = md_alloc(heap, triangle_count * sizeof(uint32_t)),
        };
        const uint32_t* index = c->indices;
        uint32_t* kept = NULL;
        size_t kept_count = triangle_count;
        if (md_parallel_for(ex, (uint32_t)c->vertex_count, 8192, surface_place, &t) && md_parallel_for(ex, (uint32_t)triangle_count, 8192, surface_colors, &t)) {
            if (t.texels && !c->values && SURFACE_OPAQUE(s)) {
                // Those that are left of it
                kept = md_alloc(heap, c->index_count * sizeof(uint32_t));
                kept_count = 0;
                for (size_t k = 0; k < triangle_count; ++k) {
                    if (!t.color[k]) continue;
                    t.color[kept_count] = t.color[k];
                    md_memcpy(kept + kept_count * 3, c->indices + k * 3, sizeof(uint32_t) * 3);
                    kept_count += 1;
                }
                index = kept;
            }
            md_gl_rt_scene_add_mesh(scene, &(md_gl_rt_mesh_t){
                .position = t.position, .normal = t.normal, .index = index, .color = t.color, .vertex_count = c->vertex_count, .triangle_count = kept_count,
                .density = SURFACE_OPAQUE(s) ? 0.0f : MD_MAX(s->optical_density, 0.0f) * MD_GL_SURFACE_EXTINCTION,
            }, ex);
        }
        if (kept) md_free(heap, kept, c->index_count * sizeof(uint32_t));
        md_free(heap, t.color, triangle_count * sizeof(uint32_t));
        md_free(heap, t.normal, c->vertex_count * 3 * sizeof(float));
        md_free(heap, t.position, c->vertex_count * 3 * sizeof(float));
    }
}
