#include <md_gl_rt_scene.h>

#include <core/md_allocator.h>
#include <core/md_array.h>
#include <core/md_common.h>
#include <core/md_executor.h>
#include <core/md_log.h>
#include <core/md_sphere_union.h>
#include <core/md_vec_math.h>

#include <float.h>
#include <math.h>

#define LEAF_SIZE     2u
#define LEAF_SIZE_MAX 7         // What the code of a leaf holds, but for that of a door
#define TASK_ITEMS    6000      // A node of no more is built by one thread, with all below it
#define PART_ITEMS    16384     // Of what is done for all items at once
#define BINS          16

// ### BOXES ###

// Of four numbers, as processors take them: the last means nothing
typedef struct box_t { md_float4_t min, max; } box_t;

static box_t box_none(void) {
    return (box_t){ md_float4_set1(FLT_MAX), md_float4_set1(-FLT_MAX) };
}

static void box_add(box_t* a, const box_t* b) {
    a->min = md_float4_min(a->min, b->min);
    a->max = md_float4_max(a->max, b->max);
}

static void box_add_point(box_t* a, md_float4_t p) {
    a->min = md_float4_min(a->min, p);
    a->max = md_float4_max(a->max, p);
}

static float box_half_area(const box_t* b) {
    const float x = b->max.x - b->min.x, y = b->max.y - b->min.y, z = b->max.z - b->min.z;
    return x < 0.0f ? 0.0f : x * y + y * z + z * x;
}

typedef struct item_t {
    box_t       box;
    md_float4_t center;
    uint32_t    solid;
} item_t;

// Of items next to each other: the box about them, and about their centers
typedef struct group_t {
    box_t    box, centers;
    uint32_t count;
} group_t;

static group_t group_none(void) { return (group_t){ box_none(), box_none(), 0 }; }

static void group_add_item(group_t* g, const item_t* item) {
    box_add(&g->box, &item->box);
    box_add_point(&g->centers, item->center);
    g->count += 1;
}

static void group_add(group_t* g, const group_t* other) {
    box_add(&g->box, &other->box);
    box_add(&g->centers, &other->centers);
    g->count += other->count;
}

static int leaf_code(uint32_t first, uint32_t count) {
    return ~(int)(first << 3 | (count - 1));
}

// ### THE BEST HIERARCHY ###

// Of two children, each a node or a leaf
typedef struct node_t {
    box_t box[2];
    int   child[2];
} node_t;

typedef struct binning_t {
    const item_t* items;
    int   axis, bins;
    float least, scale;
    group_t (*bin)[BINS];       // Of each thread
} binning_t;

static inline int bin_of(const item_t* item, int axis, float least, float scale, int bins) {
    const int b = (int)((item->center.elem[axis] - least) * scale);
    return MD_CLAMP(b, 0, bins - 1);
}

static void bin_items(void* arg, uint32_t beg, uint32_t end, uint32_t thread) {
    const binning_t* b = arg;
    for (uint32_t i = beg; i < end; ++i) group_add_item(&b->bin[thread][bin_of(&b->items[i], b->axis, b->least, b->scale, b->bins)], &b->items[i]);
}

// The items of one node into those of two, by the surface area heuristic over bins (Wald 2007), along the longest axis alone where there are many.
// False: they are to stay one leaf. single: one to a leaf. Which items go where is the same with any number of threads. ok: false when ex
// was cancelled
static bool split(item_t* items, const group_t* all, bool single, group_t half[2], const md_executor_t* ex, bool* ok) {
    const uint32_t count = all->count;
    if (count <= (single ? 1u : LEAF_SIZE)) return false;
    const int bins = count < 32 ? BINS / 2 : BINS;

    float extent[3];
    int   longest = 0;
    for (int k = 0; k < 3; ++k) {
        extent[k] = all->centers.max.elem[k] - all->centers.min.elem[k];
        if (extent[k] > extent[longest]) longest = k;
    }

    float best = FLT_MAX;
    int   axis = -1, at = 0;
    for (int k = 0; k < 3; ++k) {
        if (extent[k] < 1.0e-6f || (count > 128 && k != longest)) continue;
        const uint32_t threads = count < 2 * PART_ITEMS ? 1 : md_executor_num_threads(ex);
        md_temp_scope_t temp = md_temp_begin();
        group_t (*bin)[BINS] = md_temp_alloc(temp, threads * sizeof(*bin));
        for (uint32_t t = 0; t < threads; ++t) for (int b = 0; b < BINS; ++b) bin[t][b] = group_none();
        binning_t b = { .items = items, .axis = k, .bins = bins, .least = all->centers.min.elem[k], .scale = (float)bins * 0.9999f / extent[k], .bin = bin };
        *ok = md_parallel_for(threads > 1 ? ex : NULL, count, PART_ITEMS, bin_items, &b) && *ok;
        for (uint32_t t = 1; t < threads; ++t) for (int i = 0; i < bins; ++i) group_add(&bin[0][i], &bin[t][i]);

        group_t above[BINS], below = group_none();      // above: from this one on
        above[bins - 1] = bin[0][bins - 1];
        for (int i = bins - 2; i > 0; --i) {
            above[i] = bin[0][i];
            group_add(&above[i], &above[i + 1]);
        }
        for (int i = 0; i < bins - 1; ++i) {
            group_add(&below, &bin[0][i]);
            if (below.count == 0 || below.count == count) continue;
            const float cost = box_half_area(&below.box) * (float)below.count + box_half_area(&above[i + 1].box) * (float)above[i + 1].count;
            if (cost < best) {
                best    = cost;
                axis    = k;
                at      = i;
                half[0] = below;
                half[1] = above[i + 1];
            }
        }
        md_temp_end(temp);
    }
    if (!*ok) return false;

    if (axis < 0) {
        // All centers in one place: any half
        half[0] = half[1] = group_none();
        for (uint32_t i = 0; i < count; ++i) group_add_item(&half[i >= count / 2], &items[i]);
        return true;
    }
    const float whole = box_half_area(&all->box);
    if (!single && count <= LEAF_SIZE_MAX && best + whole >= whole * (float)count) return false;

    const float least = all->centers.min.elem[axis], scale = (float)bins * 0.9999f / extent[axis];
    for (uint32_t lo = 0, hi = count;;) {
        while (lo < hi && bin_of(&items[lo], axis, least, scale, bins) <= at) ++lo;
        if (lo == hi) break;
        do { --hi; } while (lo < hi && bin_of(&items[hi], axis, least, scale, bins) > at);
        if (lo == hi) break;
        const item_t item = items[lo];
        items[lo++] = items[hi];
        items[hi]   = item;
    }
    return true;
}

// Appends the nodes of the items from first on, which are those of all, and returns the code of the upper one
static int build_below(node_t** nodes, item_t* items, uint32_t first, const group_t* all, bool single, md_allocator_i* alloc) {
    group_t half[2];
    bool ok = true;
    if (!split(items + first, all, single, half, NULL, &ok)) return leaf_code(first, all->count);
    const size_t self = md_array_size(*nodes);
    md_array_push(*nodes, ((node_t){ .box = { half[0].box, half[1].box } }), alloc);
    const int a = build_below(nodes, items, first, &half[0], single, alloc);
    const int b = build_below(nodes, items, first + half[0].count, &half[1], single, alloc);
    (*nodes)[self].child[0] = a;
    (*nodes)[self].child[1] = b;
    return (int)self;
}

// A part of the items that has its place in the hierarchy, and not yet what is below it
typedef struct range_t {
    uint32_t first;
    int      parent, side;
    group_t  all, half[2];
    node_t*  nodes;             // Its own, which begin at 0
    int      root;
    bool     ok;
} range_t;

typedef struct ranges_t {
    range_t* range;
    item_t*  items;
} ranges_t;

static void ranges_split(void* arg, uint32_t beg, uint32_t end, uint32_t thread) {
    (void)thread;
    const ranges_t* r = arg;
    for (uint32_t i = beg; i < end; ++i) split(r->items + r->range[i].first, &r->range[i].all, false, r->range[i].half, NULL, &r->range[i].ok);
}

static void ranges_build(void* arg, uint32_t beg, uint32_t end, uint32_t thread) {
    (void)thread;
    const ranges_t* r = arg;
    for (uint32_t i = beg; i < end; ++i) r->range[i].root = build_below(&r->range[i].nodes, r->items, r->range[i].first, &r->range[i].all, false, md_get_heap_allocator());
}

// Of all of the items. The largest nodes one after the other, each over the threads, then as many at a time as there are, and from
// TASK_ITEMS down each with all below it
static int build(node_t** nodes, item_t* items, const group_t* all, const md_executor_t* ex, md_allocator_i* alloc, bool* ok) {
    if (all->count <= TASK_ITEMS) return build_below(nodes, items, 0, all, false, alloc);
    md_allocator_i* heap = md_get_heap_allocator();
    range_t *level = NULL, *next = NULL, *task = NULL;
    md_array_push(level, ((range_t){ .all = *all, .parent = -1, .ok = true }), heap);
    while (*ok && md_array_size(level) > 0) {
        const uint32_t count = (uint32_t)md_array_size(level);
        if (count * 2 < md_executor_num_threads(ex)) {
            for (uint32_t i = 0; i < count; ++i) split(items + level[i].first, &level[i].all, false, level[i].half, ex, ok);
        } else {
            *ok = md_parallel_for(ex, count, 1, ranges_split, &(ranges_t){ level, items });
        }
        md_array_shrink(next, 0);
        for (uint32_t i = 0; i < count; ++i) {
            const range_t* r = &level[i];
            const int self = (int)md_array_size(*nodes);
            md_array_push(*nodes, ((node_t){ .box = { r->half[0].box, r->half[1].box } }), alloc);
            if (r->parent >= 0) (*nodes)[r->parent].child[r->side] = self;
            for (int side = 0; side < 2; ++side) {
                const range_t below = { .first = side ? r->first + r->half[0].count : r->first, .parent = self, .side = side, .all = r->half[side], .ok = true };
                if (below.all.count > TASK_ITEMS) md_array_push(next, below, heap); else md_array_push(task, below, heap);
            }
        }
        range_t* done = level;
        level = next;
        next  = done;
    }
    *ok = *ok && md_parallel_for(ex, (uint32_t)md_array_size(task), 1, ranges_build, &(ranges_t){ task, items });
    for (size_t i = 0; i < md_array_size(task); ++i) {
        range_t* t = &task[i];
        const int base = (int)md_array_size(*nodes);
        for (size_t k = 0; k < md_array_size(t->nodes); ++k) for (int c = 0; c < 2; ++c) if (t->nodes[k].child[c] >= 0) t->nodes[k].child[c] += base;
        md_array_push_array(*nodes, t->nodes, md_array_size(t->nodes), alloc);
        (*nodes)[t->parent].child[t->side] = t->root >= 0 ? t->root + base : t->root;
        md_array_free(t->nodes, heap);
    }
    md_array_free(level, heap);
    md_array_free(next, heap);
    md_array_free(task, heap);
    return 0;
}

// As it is read: twice as wide, so that a ray takes half the steps
typedef struct wide_t {
    box_t box[4];
    int   child[4];
} wide_t;

static wide_t wide_none(void) {
    wide_t w;
    for (int i = 0; i < 4; ++i) {
        w.box[i]   = box_none();
        w.child[i] = MD_GL_RT_NO_CHILD;
    }
    return w;
}

// Appends the node and those below it, each with its children and, for the largest of them, theirs in its place. Returns how deep it is
static int widen(wide_t** wide, const node_t* nodes, int node, md_allocator_i* alloc) {
    wide_t w = wide_none();
    int count = 2;
    for (int c = 0; c < 2; ++c) {
        w.box[c]   = nodes[node].box[c];
        w.child[c] = nodes[node].child[c];
    }
    while (count < 4) {
        int largest = -1;
        for (int i = 0; i < count; ++i) {
            if (w.child[i] >= 0 && (largest < 0 || box_half_area(&w.box[i]) > box_half_area(&w.box[largest]))) largest = i;
        }
        if (largest < 0) break;
        const node_t* n = &nodes[w.child[largest]];
        w.box[largest]   = n->box[0];
        w.child[largest] = n->child[0];
        w.box[count]     = n->box[1];
        w.child[count++] = n->child[1];
    }
    const size_t self = md_array_size(*wide);
    md_array_push(*wide, w, alloc);
    int depth = 0;
    for (int i = 0; i < count; ++i) {
        if (w.child[i] < 0) continue;
        (*wide)[self].child[i] = (int)md_array_size(*wide);
        const int below = widen(wide, nodes, w.child[i], alloc);
        depth = MD_MAX(depth, below);
    }
    return depth + 1;
}

// ### MODELS ###

// What a triangle has beside its solid where it is of a mesh, or a sphere of a union of them
typedef struct face_t {
    uint32_t normal[3];         // Octahedral, two times 16 bits. Of a sphere: its first cap and past its last one
    uint32_t code;              // 0: opaque, else the opacity, of 255, and the medium << 8
} face_t;

#define FACE_HOLLOW (1u << 16)      // Of the code. Must match rt_trace.frag

// Solids that are grouped by themselves: the meshes, those in the same copies, which are there once, where they are given, and all else
typedef struct model_t {
    md_float4x4_t* copies;      // The transforms from there, none: they are where they are given
    md_gl_solid_t* solids;
    face_t*   faces;            // Of the first of them, those of meshes
    uint32_t* order;            // The solids, from leaf to leaf
    int*      children;         // Four of each node
    // As the shaders read it
    float*    node_texels;      // The least of the four along each axis, then the most
    float*    solid_texels;     // In the order of the leaves
    face_t*   face_texels;
    box_t     box;
} model_t;

struct md_gl_rt_scene_t {
    md_allocator_i* alloc;
    model_t* models;            // The first: what is neither of a mesh nor in copies. More than are used, for their memory
    size_t   used;
    model_t  meshes;            // And all else with them, once it is built: one hierarchy is faster than two
    float    density[MD_GL_RT_MEDIA_MAX];
    size_t   density_count;
    md_float4_t* caps;          // Of the translucent spheres and the hollows
    size_t   translucent, hollows;
    box_t    layers;            // Around those
};

static void model_free(model_t* m, md_allocator_i* alloc) {
    md_array_free(m->copies, alloc);
    md_array_free(m->solids, alloc);
    md_array_free(m->faces, alloc);
    md_array_free(m->order, alloc);
    md_array_free(m->children, alloc);
    md_array_free(m->node_texels, alloc);
    md_array_free(m->solid_texels, alloc);
    md_array_free(m->face_texels, alloc);
    *m = (model_t){0};
}

static void model_clear(model_t* m) {
    md_array_shrink(m->copies, 0);
    md_array_shrink(m->solids, 0);
    md_array_shrink(m->faces, 0);
    md_array_shrink(m->order, 0);
    md_array_shrink(m->children, 0);
}

static box_t solid_box(const model_t* m, size_t i) {
    // A sphere has its center for all three, a capsule its second point for the last. A hollow has a box in the place of the other two
    const md_gl_solid_t* s = &m->solids[i];
    if (i < md_array_size(m->faces) && (m->faces[i].code & FACE_HOLLOW)) {
        return (box_t){ md_float4_set(s->p1[0], s->p1[1], s->p1[2], 0.0f), md_float4_set(s->p2[0], s->p2[1], s->p2[2], 0.0f) };
    }
    const md_float4_t p0 = md_float4_set(s->p0[0], s->p0[1], s->p0[2], 0.0f), p1 = md_float4_set(s->p1[0], s->p1[1], s->p1[2], 0.0f), p2 = md_float4_set(s->p2[0], s->p2[1], s->p2[2], 0.0f);
    const md_float4_t reach = md_float4_set1(fabsf(s->radius) + 1.0e-4f);
    return (box_t){ md_float4_sub(md_float4_min(p0, md_float4_min(p1, p2)), reach), md_float4_add(md_float4_max(p0, md_float4_max(p1, p2)), reach) };
}

static item_t item_of(const box_t* box, size_t solid) {
    return (item_t){ .box = *box, .center = md_float4_mul1(md_float4_add(box->min, box->max), 0.5f), .solid = (uint32_t)solid };
}

typedef struct items_t {
    const model_t* m;
    item_t*  items;
    group_t* all;               // Of each thread
} items_t;

static void items_make(void* arg, uint32_t beg, uint32_t end, uint32_t thread) {
    const items_t* t = arg;
    group_t some = t->all[thread];
    for (uint32_t i = beg; i < end; ++i) {
        const box_t box = solid_box(t->m, i);
        t->items[i] = item_of(&box, i);
        group_add_item(&some, &t->items[i]);
    }
    t->all[thread] = some;
}

static bool group_best(model_t* m, const md_executor_t* ex, md_allocator_i* alloc) {
    md_allocator_i* heap = md_get_heap_allocator();
    const size_t   count   = md_array_size(m->solids);
    const uint32_t threads = md_executor_num_threads(ex);
    items_t t = { .m = m, .items = md_alloc(heap, count * sizeof(item_t)), .all = md_alloc(heap, threads * sizeof(group_t)) };
    for (uint32_t i = 0; i < threads; ++i) t.all[i] = group_none();
    bool ok = md_parallel_for(ex, (uint32_t)count, PART_ITEMS, items_make, &t);
    for (uint32_t i = 1; i < threads; ++i) group_add(&t.all[0], &t.all[i]);

    node_t* nodes = NULL;
    wide_t* wide  = NULL;
    const int root = ok ? build(&nodes, t.items, &t.all[0], ex, heap, &ok) : 0;
    if (ok && root >= 0) {
        md_array_ensure(wide, md_array_size(nodes) / 2 + 1, heap);
        const int depth = widen(&wide, nodes, root, heap);
        // At most three are put aside at each. Too deep a scene is missing things, and does not break
        if (depth * 3 > MD_GL_RT_STACK) MD_LOG_DEBUG("Ray tracing: %i levels, a stack of %i", depth, MD_GL_RT_STACK);
    } else if (ok) {
        md_array_push(wide, wide_none(), heap);
        wide[0].child[0] = root;
    }
    if (ok) {
        md_array_resize(m->order, count, alloc);
        for (size_t i = 0; i < count; ++i) m->order[i] = t.items[i].solid;
        md_array_resize(m->children, md_array_size(wide) * 4, alloc);
        for (size_t i = 0; i < md_array_size(wide); ++i) md_memcpy(&m->children[i * 4], wide[i].child, sizeof(wide[i].child));
    }
    md_array_free(nodes, heap);
    md_array_free(wide, heap);
    md_free(heap, t.all, threads * sizeof(group_t));
    md_free(heap, t.items, count * sizeof(item_t));
    return ok;
}

// ### A QUICK ONE ###

// A solid, and where it is on a Morton curve
typedef struct curve_key_t { uint32_t at, solid; } curve_key_t;
typedef struct key_range_t { uint32_t first, last; } key_range_t;

#define CELL_SHIFT 21                       // Of the curve, 30 bits long
#define CELLS (1 << (30 - CELL_SHIFT))

typedef struct curve_t {
    const md_gl_solid_t* solids;
    box_t*       box;           // Of the centers, of each thread
    md_float4_t  least;
    float        extent;
    curve_key_t *found, *keys;
    uint32_t     cell[CELLS + 1];
    uint32_t*    order;
    // Parts of it that are taken on by one thread
    struct { key_range_t keys; size_t node; int child; int* children; }* part;
} curve_t;

// Three times that
static md_float4_t solid_center(const md_gl_solid_t* s) {
    return md_float4_set(s->p0[0] + s->p1[0] + s->p2[0], s->p0[1] + s->p1[1] + s->p2[1], s->p0[2] + s->p1[2] + s->p2[2], 0.0f);
}

static void curve_box(void* arg, uint32_t beg, uint32_t end, uint32_t thread) {
    const curve_t* c = arg;
    for (uint32_t i = beg; i < end; ++i) box_add_point(&c->box[thread], solid_center(&c->solids[i]));
}

static void curve_place(void* arg, uint32_t beg, uint32_t end, uint32_t thread) {
    (void)thread;
    const curve_t* c = arg;
    for (uint32_t i = beg; i < end; ++i) {
        const md_float4_t center = solid_center(&c->solids[i]);
        uint32_t at = 0;
        for (int k = 0; k < 3; ++k) {
            uint32_t x = (uint32_t)((center.elem[k] - c->least.elem[k]) / c->extent * 1023.0f);
            x = (x | x << 16) & 0x030000FF;
            x = (x | x << 8)  & 0x0300F00F;
            x = (x | x << 4)  & 0x030C30C3;
            x = (x | x << 2)  & 0x09249249;
            at |= x << k;
        }
        c->found[i] = (curve_key_t){ at, i };
    }
}

// In order, where they came in that of the solids: of the bits below those of the cell
static void curve_sort(curve_key_t* keys, curve_key_t* spare, uint32_t count) {
    if (count <= 48) {
        for (uint32_t i = 1; i < count; ++i) {
            const curve_key_t key = keys[i];
            uint32_t k = i;
            for (; k > 0 && keys[k - 1].at > key.at; --k) keys[k] = keys[k - 1];
            keys[k] = key;
        }
        return;
    }
    for (int shift = 0; shift < CELL_SHIFT; shift += 7) {
        uint32_t where[129] = {0};
        for (uint32_t i = 0; i < count; ++i) where[((keys[i].at >> shift) & 127) + 1] += 1;
        for (int d = 0; d < 128; ++d) where[d + 1] += where[d];
        for (uint32_t i = 0; i < count; ++i) spare[where[(keys[i].at >> shift) & 127]++] = keys[i];
        md_memcpy(keys, spare, count * sizeof(curve_key_t));
    }
}

static void curve_sort_cells(void* arg, uint32_t beg, uint32_t end, uint32_t thread) {
    (void)thread;
    const curve_t* c = arg;
    for (uint32_t i = beg; i < end; ++i) {
        const uint32_t first = c->cell[i], last = c->cell[i + 1];
        curve_sort(c->keys + first, c->found + first, last - first);        // What was found is in the keys by now
        for (uint32_t k = first; k < last; ++k) c->order[k] = c->keys[k].solid;
    }
}

// Into up to four, split where the curve changes sides
static int curve_split(key_range_t parts[4], const curve_key_t* keys, key_range_t all) {
    int n = 1;
    parts[0] = all;
    for (; n < 4; ++n) {
        int largest = 0;
        for (int i = 1; i < n; ++i) if (parts[i].last - parts[i].first > parts[largest].last - parts[largest].first) largest = i;
        const key_range_t p = parts[largest];
        if (p.last - p.first <= LEAF_SIZE) break;
        const uint32_t differ = keys[p.first].at ^ keys[p.last - 1].at;
        uint32_t middle = (p.first + p.last) / 2;
        if (differ) {
            const uint32_t bit = 1u << (31 - md_clz32(differ));
            uint32_t lo = p.first, hi = p.last;
            while (lo < hi) {
                const uint32_t m = lo + (hi - lo) / 2;
                if (keys[m].at & bit) hi = m; else lo = m + 1;
            }
            middle = lo;
        }
        for (int i = n; i > largest + 1; --i) parts[i] = parts[i - 1];
        parts[largest]     = (key_range_t){ p.first, middle };
        parts[largest + 1] = (key_range_t){ middle, p.last };
    }
    return n;
}

static size_t children_push(int** children, md_allocator_i* alloc) {
    const size_t at = md_array_size(*children);
    for (int i = 0; i < 4; ++i) md_array_push(*children, MD_GL_RT_NO_CHILD, alloc);
    return at;
}

// Appends the node of the keys and those below it
static void curve_group(int** children, const curve_key_t* keys, key_range_t all, md_allocator_i* alloc) {
    const size_t node = children_push(children, alloc);
    key_range_t parts[4];
    const int n = curve_split(parts, keys, all);
    for (int i = 0; i < n; ++i) {
        const uint32_t count = parts[i].last - parts[i].first;
        (*children)[node + (size_t)i] = count <= LEAF_SIZE ? leaf_code(parts[i].first, count) : (int)(md_array_size(*children) / 4);
        if (count > LEAF_SIZE) curve_group(children, keys, parts[i], alloc);
    }
}

static void curve_group_parts(void* arg, uint32_t beg, uint32_t end, uint32_t thread) {
    (void)thread;
    const curve_t* c = arg;
    for (uint32_t i = beg; i < end; ++i) curve_group(&c->part[i].children, c->keys, c->part[i].keys, md_get_heap_allocator());
}

// The nodes of a part among those of all: where its own begin, and its solids
static void children_place(int** to, const int* children, size_t count, size_t node, size_t solid, md_allocator_i* alloc) {
    const size_t at = md_array_size(*to);
    md_array_resize(*to, at + count, alloc);
    for (size_t i = 0; i < count; ++i) {
        const int child = children[i];
        (*to)[at + i] = child == MD_GL_RT_NO_CHILD ? child : child >= 0 ? child + (int)node : ~(~child + ((int)solid << 3));
    }
}

// Of solids of about the same size, spread evenly, as the triangles of a mesh are: by a Morton curve (Lauterbach 2009)
static bool group_quick(model_t* m, const md_executor_t* ex, md_allocator_i* alloc) {
    md_allocator_i* heap = md_get_heap_allocator();
    const uint32_t count = (uint32_t)md_array_size(m->solids), threads = md_executor_num_threads(ex);
    curve_t* c = md_alloc(heap, sizeof(curve_t));
    md_memset(c, 0, sizeof(curve_t));
    c->solids = m->solids;
    c->box    = md_alloc(heap, threads * sizeof(box_t));
    c->found  = md_alloc(heap, count * sizeof(curve_key_t));
    c->keys   = md_alloc(heap, count * sizeof(curve_key_t));
    for (uint32_t t = 0; t < threads; ++t) c->box[t] = box_none();
    bool ok = md_parallel_for(ex, count, PART_ITEMS, curve_box, c);
    for (uint32_t t = 1; t < threads; ++t) box_add(&c->box[0], &c->box[t]);
    const md_float4_t size = md_float4_sub(c->box[0].max, c->box[0].min);
    c->least  = c->box[0].min;
    c->extent = MD_MAX(MD_MAX(size.x, size.y), MD_MAX(size.z, 1.0e-6f));
    ok = ok && md_parallel_for(ex, count, PART_ITEMS, curve_place, c);

    if (ok) {
        // By the cell of the curve they are in, and then each of these by itself
        uint32_t where[CELLS];
        for (uint32_t i = 0; i < count; ++i) c->cell[(c->found[i].at >> CELL_SHIFT) + 1] += 1;
        for (int i = 0; i < CELLS; ++i) c->cell[i + 1] += c->cell[i];
        md_memcpy(where, c->cell, sizeof(where));
        for (uint32_t i = 0; i < count; ++i) c->keys[where[c->found[i].at >> CELL_SHIFT]++] = c->found[i];
        md_array_resize(m->order, count, alloc);
        c->order = m->order;
        ok = md_parallel_for(count < PART_ITEMS ? NULL : ex, CELLS, 1, curve_sort_cells, c);
    }
    if (ok) {
        // The upper nodes, and what is below them for as many threads. A node comes before what is below it
        md_array_shrink(m->children, 0);
        md_array_ensure(m->children, (size_t)count * 2, alloc);
        typedef struct { key_range_t keys; size_t slot; } open_t;
        open_t* open = NULL;
        const size_t none = SIZE_MAX;
        md_array_push(open, ((open_t){ .keys = { 0, count }, .slot = none }), heap);
        for (size_t i = 0; i < md_array_size(open); ++i) {
            const open_t o = open[i];
            if (o.slot != none) m->children[o.slot] = (int)(md_array_size(m->children) / 4);
            const size_t node = children_push(&m->children, alloc);
            key_range_t parts[4];
            const int n = curve_split(parts, c->keys, o.keys);
            for (int k = 0; k < n; ++k) {
                const uint32_t size_of = parts[k].last - parts[k].first;
                if (size_of <= LEAF_SIZE) {
                    m->children[node + (size_t)k] = leaf_code(parts[k].first, size_of);
                } else if (size_of > TASK_ITEMS) {
                    md_array_push(open, ((open_t){ parts[k], node + (size_t)k }), heap);
                } else {
                    md_array_resize(c->part, md_array_size(c->part) + 1, heap);
                    md_array_back(c->part).keys     = parts[k];
                    md_array_back(c->part).node     = node;
                    md_array_back(c->part).child    = k;
                    md_array_back(c->part).children = NULL;
                }
            }
        }
        md_array_free(open, heap);
        ok = md_parallel_for(ex, (uint32_t)md_array_size(c->part), 1, curve_group_parts, c);
        for (size_t i = 0; i < md_array_size(c->part); ++i) {
            const size_t at = md_array_size(m->children) / 4;
            m->children[c->part[i].node + (size_t)c->part[i].child] = (int)at;
            children_place(&m->children, c->part[i].children, md_array_size(c->part[i].children), at, 0, alloc);
            md_array_free(c->part[i].children, heap);
        }
        md_array_free(c->part, heap);
    }
    md_free(heap, c->keys, count * sizeof(curve_key_t));
    md_free(heap, c->found, count * sizeof(curve_key_t));
    md_free(heap, c->box, threads * sizeof(box_t));
    md_free(heap, c, sizeof(curve_t));
    return ok;
}

// ### THE TEXELS ###

static void fit_solids(void* arg, uint32_t beg, uint32_t end, uint32_t thread) {
    (void)thread;
    model_t* m = arg;
    const size_t face_count = md_array_size(m->faces);
    for (uint32_t i = beg; i < end; ++i) {
        const uint32_t solid = m->order[i];
        const md_gl_solid_t* s = &m->solids[solid];
        const face_t face = solid < face_count ? m->faces[solid] : (face_t){0};
        const uint32_t code = s->radius < 0.0f ? s->color1 & 0xFFFFFF : face.code;
        const bool     cut  = s->radius > 0.0f && code != 0;
        // The colors as numbers: their bits as a float may be none, which need not come through
        const float t[12] = { s->p0[0], s->p0[1], s->p0[2], s->radius,
                              cut ? (float)face.normal[0] : s->p1[0], cut ? (float)face.normal[1] : s->p1[1], s->p1[2], (float)(s->color0 & 0xFFFFFF),
                              s->p2[0], s->p2[1], s->p2[2], (float)code };
        md_memcpy(&m->solid_texels[(size_t)i * 12], t, sizeof(t));
        if (face_count) m->face_texels[i] = face;
    }
}

static void node_set_box(model_t* m, size_t node, size_t child, const box_t* box) {
    float* t = &m->node_texels[node * 24 + child];
    for (size_t k = 0; k < 3; ++k) {
        t[k * 8]     = box->min.elem[k];
        t[k * 8 + 4] = box->max.elem[k];
    }
}

static box_t node_box(const model_t* m, size_t node) {
    box_t all = box_none();
    for (size_t c = 0; c < 4; ++c) {
        const float* t = &m->node_texels[node * 24 + c];
        const box_t  b = { md_float4_set(t[0], t[8], t[16], FLT_MAX), md_float4_set(t[4], t[12], t[20], -FLT_MAX) };
        box_add(&all, &b);
    }
    return all;
}

// The boxes of the leaves. Nothing is within that of none
static void fit_leaves(void* arg, uint32_t beg, uint32_t end, uint32_t thread) {
    (void)thread;
    model_t* m = arg;
    for (uint32_t n = beg; n < end; ++n) for (size_t c = 0; c < 4; ++c) {
        const int child = m->children[(size_t)n * 4 + c];
        box_t box = box_none();
        if (child < 0) {
            const uint32_t first = (uint32_t)~child >> 3, last = first + ((uint32_t)~child & 7);
            for (uint32_t k = first; k <= last; ++k) {
                const box_t b = solid_box(m, m->order[k]);
                box_add(&box, &b);
            }
        }
        node_set_box(m, n, c, &box);
    }
}

// The solids from leaf to leaf, and the boxes about them
static bool fit(model_t* m, const md_executor_t* ex, md_allocator_i* alloc) {
    const size_t count = md_array_size(m->order), nodes = md_array_size(m->children) / 4;
    md_array_resize(m->solid_texels, count * 12, alloc);
    md_array_resize(m->node_texels, nodes * 24, alloc);
    md_array_resize(m->face_texels, md_array_size(m->faces) ? count : 0, alloc);
    if (!md_parallel_for(ex, (uint32_t)count, 8192, fit_solids, m) || !md_parallel_for(ex, (uint32_t)nodes, 4096, fit_leaves, m)) return false;
    // A node comes before those below it
    for (size_t n = nodes; n-- > 0;) for (size_t c = 0; c < 4; ++c) {
        const int child = m->children[n * 4 + c];
        if (child < 0 || child == MD_GL_RT_NO_CHILD) continue;
        const box_t box = node_box(m, (size_t)child);
        node_set_box(m, n, c, &box);
    }
    m->box = node_box(m, 0);
    return true;
}

static bool make(model_t* m, md_gl_rt_build_t how, const md_executor_t* ex, md_allocator_i* alloc) {
    md_array_shrink(m->order, 0);
    md_array_shrink(m->children, 0);
    if (md_array_size(m->solids) == 0) return true;
    return (how == MD_GL_RT_BUILD_QUICK ? group_quick(m, ex, alloc) : group_best(m, ex, alloc)) && fit(m, ex, alloc);
}

// ### THE SCENE ###

md_gl_rt_scene_t* md_gl_rt_scene_create(md_allocator_i* alloc) {
    MD_ASSERT(alloc);
    md_gl_rt_scene_t* s = md_alloc(alloc, sizeof(md_gl_rt_scene_t));
    md_memset(s, 0, sizeof(*s));
    s->alloc = alloc;
    md_array_push(s->models, (model_t){0}, alloc);
    md_gl_rt_scene_clear(s);
    return s;
}

void md_gl_rt_scene_destroy(md_gl_rt_scene_t* s) {
    if (!s) return;
    for (size_t i = 0; i < md_array_size(s->models); ++i) model_free(&s->models[i], s->alloc);
    model_free(&s->meshes, s->alloc);
    md_array_free(s->models, s->alloc);
    md_array_free(s->caps, s->alloc);
    md_free(s->alloc, s, sizeof(*s));
}

void md_gl_rt_scene_clear(md_gl_rt_scene_t* s) {
    MD_ASSERT(s);
    for (size_t i = 0; i < md_array_size(s->models); ++i) model_clear(&s->models[i]);
    model_clear(&s->meshes);
    md_array_shrink(s->caps, 0);
    s->used = 1;
    s->density[0]    = 0.0f;
    s->density_count = 1;
    s->translucent   = 0;
    s->hollows       = 0;
    s->layers        = box_none();
}

void md_gl_rt_scene_add(void* scene, const md_gl_solid_t* solids, size_t count, const md_gl_copies_t* copies) {
    md_gl_rt_scene_t* s = scene;
    MD_ASSERT(s);
    size_t i = 0;
    if (copies) {
        const size_t size = copies->count * sizeof(md_float4x4_t);
        for (i = 1; i < s->used; ++i) {
            if (md_array_size(s->models[i].copies) == copies->count && md_memcmp(s->models[i].copies, copies->transforms, size) == 0) break;
        }
        if (i == s->used) {
            if (++s->used > md_array_size(s->models)) md_array_push(s->models, (model_t){0}, s->alloc);
            md_array_resize(s->models[i].copies, copies->count, s->alloc);
            if (size) md_memcpy(s->models[i].copies, copies->transforms, size);
        }
    }
    md_array_push_array(s->models[i].solids, solids, count, s->alloc);
}

static uint32_t encode_octahedral(const float* n) {
    const float sum = fabsf(n[0]) + fabsf(n[1]) + fabsf(n[2]), inv = sum > 0.0f ? 1.0f / sum : 0.0f;
    float x = n[0] * inv, y = n[1] * inv;
    if (n[2] < 0.0f) {
        const float fx = (1.0f - fabsf(y)) * (x >= 0.0f ? 1.0f : -1.0f);
        y = (1.0f - fabsf(x)) * (y >= 0.0f ? 1.0f : -1.0f);
        x = fx;
    }
    const float bx = (x * 0.5f + 0.5f) * 65535.0f + 0.5f, by = (y * 0.5f + 0.5f) * 65535.0f + 0.5f;
    return (uint32_t)MD_CLAMP(bx, 0.0f, 65535.0f) | (uint32_t)MD_CLAMP(by, 0.0f, 65535.0f) << 16;
}

// The media are few, told apart by their density
static uint32_t medium_of(md_gl_rt_scene_t* s, float density) {
    size_t medium = 0;
    if (density > 0.0f) {
        while (medium < s->density_count && s->density[medium] != density) ++medium;
        if (medium == s->density_count) {
            if (medium < MD_GL_RT_MEDIA_MAX) s->density[s->density_count++] = density; else --medium;
        }
    }
    return (uint32_t)medium;
}

// 0 is an opaque one: nor would light notice what has neither an opacity nor a medium
static uint32_t face_code(uint32_t opacity, uint32_t medium) {
    return opacity == 255 ? 0 : opacity == 0 && medium == 0 ? 1 : (opacity | medium << 8);
}

typedef struct mesh_add_t {
    const md_gl_rt_mesh_t* mesh;
    md_gl_solid_t* solids;
    face_t*   faces;
    uint32_t  medium;
    uint32_t* normals;
    size_t*   translucent;      // Of each thread, and around them
    box_t*    layers;
} mesh_add_t;

static void mesh_normals(void* arg, uint32_t beg, uint32_t end, uint32_t thread) {
    (void)thread;
    const mesh_add_t* a = arg;
    for (uint32_t i = beg; i < end; ++i) a->normals[i] = encode_octahedral(a->mesh->normal + 3 * (size_t)i);
}

static void mesh_triangles(void* arg, uint32_t beg, uint32_t end, uint32_t thread) {
    const mesh_add_t* a = arg;
    for (uint32_t i = beg; i < end; ++i) {
        const uint32_t* v = a->mesh->index + 3 * (size_t)i;
        const uint32_t color = a->mesh->color[i], opacity = color >> 24;
        const bool translucent = opacity < 255;
        md_gl_solid_t solid = { .color0 = color, .color1 = color };
        face_t face = {0};
        float* const corner[3] = { solid.p0, solid.p1, solid.p2 };
        face.code = face_code(opacity, a->medium);
        for (int k = 0; k < 3; ++k) {
            md_memcpy(corner[k], a->mesh->position + 3 * (size_t)v[k], sizeof(float) * 3);
            face.normal[k] = a->normals[v[k]];
            if (translucent) box_add_point(&a->layers[thread], md_float4_set(corner[k][0], corner[k][1], corner[k][2], 0.0f));
        }
        a->translucent[thread] += translucent;
        a->solids[i] = solid;
        a->faces[i]  = face;
    }
}

void md_gl_rt_scene_add_mesh(md_gl_rt_scene_t* s, const md_gl_rt_mesh_t* mesh, const md_executor_t* ex) {
    MD_ASSERT(s);
    MD_ASSERT(mesh);
    if (mesh->triangle_count == 0) return;
    const uint32_t medium = medium_of(s, mesh->density);
    md_allocator_i* heap = md_get_heap_allocator();
    const uint32_t threads = md_executor_num_threads(ex);
    model_t* m = &s->meshes;
    const size_t before = md_array_size(m->solids), all = before + mesh->triangle_count;
    md_array_ensure(m->solids, all, s->alloc);
    md_array_ensure(m->faces, all, s->alloc);
    md_array_resize(m->solids, all, s->alloc);
    md_array_resize(m->faces, all, s->alloc);
    mesh_add_t a = {
        .mesh = mesh, .solids = m->solids + before, .faces = m->faces + before, .medium = medium, .normals = md_alloc(heap, mesh->vertex_count * sizeof(uint32_t)),
        .translucent = md_alloc(heap, threads * sizeof(size_t)), .layers = md_alloc(heap, threads * sizeof(box_t)),
    };
    for (uint32_t t = 0; t < threads; ++t) {
        a.translucent[t] = 0;
        a.layers[t]      = box_none();
    }
    if (md_parallel_for(ex, (uint32_t)mesh->vertex_count, 8192, mesh_normals, &a) && md_parallel_for(ex, (uint32_t)mesh->triangle_count, 8192, mesh_triangles, &a)) {
        for (uint32_t t = 0; t < threads; ++t) {
            s->translucent += a.translucent[t];
            box_add(&s->layers, &a.layers[t]);
        }
    } else {
        // Cancelled: some of them were never written
        md_array_shrink(m->solids, before);
        md_array_shrink(m->faces, before);
    }
    md_free(heap, a.layers, threads * sizeof(box_t));
    md_free(heap, a.translucent, threads * sizeof(size_t));
    md_free(heap, a.normals, mesh->vertex_count * sizeof(uint32_t));
}

// Around the part of hollow i that is there: in front of the three planes through its center, which is a triangle of the sphere. Its corners,
// and the middle of it between those
static box_t hollow_box(const md_sphere_union_t* u, uint32_t i) {
    const md_float4_t h = u->sphere[i];
    const uint32_t* three = u->index + u->index[i];
    const float r = fabsf(h.w);
    md_float3_t d[3], middle = {0};
    float least = 1.0f;
    for (int k = 0; k < 3; ++k) {
        const md_float4_t a = u->sphere[three[k]];
        d[k]   = md_float3_normalize(md_float3_set(a.x - h.x, a.y - h.y, a.z - h.z));
        middle = md_float3_add(middle, d[k]);
    }
    // Within the cap about the sum of the directions to the three. None, if that is not one: all of it
    const float l = md_float3_length(middle);
    if (l > 1.0e-3f) {
        middle = md_float3_mul1(middle, 1.0f / l);
        for (int k = 0; k < 3; ++k) least = MD_MIN(least, md_float3_dot(middle, d[k]));
    } else {
        least = -1.0f;
    }
    box_t box;
    for (int k = 0; k < 3; ++k) {
        // The farthest along an axis: the axis itself where it is in the cap
        const float m = middle.elem[k], side = sqrtf(MD_MAX(1.0f - m * m, 0.0f)) * sqrtf(MD_MAX(1.0f - least * least, 0.0f));
        const float hi = m >= least ? 1.0f : m * least + side, lo = -m >= least ? -1.0f : m * least - side;
        box.min.elem[k] = h.elem[k] + r * lo - 1.0e-3f;
        box.max.elem[k] = h.elem[k] + r * hi + 1.0e-3f;
    }
    box.min.w = box.max.w = 0.0f;
    return box;
}

void md_gl_rt_scene_add_spheres(md_gl_rt_scene_t* s, const md_gl_rt_spheres_t* spheres) {
    MD_ASSERT(s);
    MD_ASSERT(spheres && spheres->surface);
    const md_sphere_union_t* u = spheres->surface;
    if (u->count == 0) return;
    MD_ASSERT(spheres->color);
    const uint32_t medium = medium_of(s, spheres->density), first = (uint32_t)md_array_size(s->caps);
    model_t* m = &s->meshes;
    bool cut = false;
    for (uint32_t i = 0; i < u->count; ++i) {
        const md_float4_t c = u->sphere[i];
        const uint32_t color = spheres->color[i], opacity = color >> 24;
        const bool hollow = c.w < 0.0f;
        md_gl_solid_t solid = { .p0 = {c.x, c.y, c.z}, .radius = fabsf(c.w), .p1 = {c.x, c.y, c.z}, .color0 = color, .p2 = {c.x, c.y, c.z}, .color1 = color };
        // What others would cut from an opaque one is inside of them, and never met
        if (opacity == 255 && !hollow) {
            md_array_push(s->models[0].solids, solid, s->alloc);
            continue;
        }
        const md_float4_t p = md_float4_set(c.x, c.y, c.z, 0.0f), r = md_float4_set1(c.w);
        box_t    box  = { md_float4_sub(p, r), md_float4_add(p, r) };
        uint32_t code = face_code(opacity, medium);
        if (hollow) {
            box  = hollow_box(u, i);
            code = FACE_HOLLOW | (opacity == 255 ? 255 : code);
            md_memcpy(solid.p1, box.min.elem, sizeof(solid.p1));
            md_memcpy(solid.p2, box.max.elem, sizeof(solid.p2));
            s->hollows += 1;
        }
        md_array_push(m->solids, solid, s->alloc);
        md_array_push(m->faces, ((face_t){ .normal = {first + u->cap_offset[i], first + u->cap_offset[i + 1]}, .code = code }), s->alloc);
        cut = true;
        if (opacity == 255) continue;
        box_add(&s->layers, &box);
        s->translucent += 1;
    }
    if (cut) md_array_push_array(s->caps, u->cap, u->cap_count, s->alloc);
}

bool md_gl_rt_scene_build(md_gl_rt_scene_t* s, md_gl_rt_build_t how, const md_executor_t* ex) {
    MD_ASSERT(s);
    model_t *rest = &s->models[0], *meshes = &s->meshes;
    if (md_array_size(meshes->solids) > 0 && md_array_size(rest->solids) > 0) {
        md_array_push_array(meshes->solids, rest->solids, md_array_size(rest->solids), s->alloc);
        md_array_shrink(rest->solids, 0);
    }
    if (!make(meshes, how, ex, s->alloc)) return false;
    for (size_t i = 0; i < s->used; ++i) if (!make(&s->models[i], how, ex, s->alloc)) return false;
    return true;
}

// ### ALL TOGETHER ###

// Around the box where a copy has it
static box_t box_in(const box_t* box, const md_float4x4_t* T) {
    box_t to = box_none();
    for (int k = 0; k < 3; ++k) {
        float center = T->elem[3][k], reach = 0.0f;
        for (int c = 0; c < 3; ++c) {
            center += T->elem[c][k] * 0.5f * (box->min.elem[c] + box->max.elem[c]);
            reach  += fabsf(T->elem[c][k]) * 0.5f * (box->max.elem[c] - box->min.elem[c]);
        }
        to.min.elem[k] = center - reach;
        to.max.elem[k] = center + reach;
    }
    return to;
}

// What is above the models: each where it is, or in each of its copies
typedef struct entry_t {
    box_t box;
    int   code;                 // Its first node
    const md_float4x4_t* copy;
} entry_t;

// The nodes above the entries, after those of the models. A copy is there as a door: a node of its own, the first below which is where a ray goes
// on, and whose boxes are the rows of the transform to there
static void tree_top(md_gl_rt_tree_t* tree, const entry_t* entries, size_t count, md_allocator_i* alloc) {
    md_allocator_i* heap = md_get_heap_allocator();
    item_t* items = md_alloc(heap, count * sizeof(item_t));
    group_t all = group_none();
    for (size_t i = 0; i < count; ++i) {
        items[i] = item_of(&entries[i].box, i);
        group_add_item(&all, &items[i]);
    }
    node_t* nodes = NULL;
    wide_t* wide  = NULL;
    const int root = build_below(&nodes, items, 0, &all, true, heap);
    if (root >= 0) {
        widen(&wide, nodes, root, heap);
    } else {
        md_array_push(wide, wide_none(), heap);
        wide[0].child[0] = root;
        wide[0].box[0]   = all.box;
    }

    const size_t before = md_array_size(tree->children), inner = md_array_size(wide);
    const int    first  = (int)(before / 4);
    size_t copies = 0;
    for (size_t i = 0; i < count; ++i) copies += entries[i].copy != NULL;
    md_array_resize(tree->children, before + (inner + copies) * 4, alloc);
    // Of its own, which goes with the tree
    float* texels = NULL;
    md_array_resize(texels, (inner + copies) * 24, alloc);
    size_t door = inner;
    for (size_t i = 0; i < inner; ++i) for (size_t c = 0; c < 4; ++c) {
        int child = wide[i].child[c];
        if (child >= 0 && child != MD_GL_RT_NO_CHILD) {
            child += first;
        } else if (child < 0) {
            const entry_t* e = &entries[items[(uint32_t)~child >> 3].solid];
            child = e->code;
            if (e->copy) {
                const md_float4x4_t T = md_float4x4_inverse(*e->copy);
                for (size_t k = 0; k < 24; ++k) texels[door * 24 + k] = k < 12 ? T.elem[k % 4][k / 4] : 0.0f;
                for (size_t k = 0; k < 4; ++k) tree->children[before + door * 4 + k] = k == 0 ? e->code : MD_GL_RT_NO_CHILD;
                child = ~((first + (int)door) << 3 | MD_GL_RT_DOOR);
                door += 1;
            }
        }
        tree->children[before + i * 4 + c] = child;
        for (size_t k = 0; k < 3; ++k) {
            texels[i * 24 + k * 8 + c]     = wide[i].box[c].min.elem[k];
            texels[i * 24 + k * 8 + c + 4] = wide[i].box[c].max.elem[k];
        }
    }
    md_array_push(tree->nodes, ((md_gl_rt_span_t){ texels, md_array_bytes(texels) }), alloc);
    tree->root = first;
    md_array_free(wide, heap);
    md_array_free(nodes, heap);
    md_free(heap, items, count * sizeof(item_t));
}

static void tree_add(md_gl_rt_tree_t* tree, entry_t** entries, const model_t* m, size_t* solid_count, md_allocator_i* alloc) {
    if (md_array_size(m->order) == 0) return;
    const int node = (int)(md_array_size(tree->children) / 4);
    children_place(&tree->children, m->children, md_array_size(m->children), (size_t)node, *solid_count, alloc);
    md_array_push(tree->nodes,  ((md_gl_rt_span_t){ m->node_texels,  md_array_bytes(m->node_texels) }),  alloc);
    md_array_push(tree->solids, ((md_gl_rt_span_t){ m->solid_texels, md_array_bytes(m->solid_texels) }), alloc);
    *solid_count += md_array_size(m->order);

    const size_t copies = md_array_size(m->copies);
    if (copies == 0) md_array_push(*entries, ((entry_t){ m->box, node, NULL }), alloc);
    for (size_t i = 0; i < copies; ++i) md_array_push(*entries, ((entry_t){ box_in(&m->box, &m->copies[i]), node, &m->copies[i] }), alloc);

    md_gl_rt_scene_info_t* info = &tree->info;
    info->copies += copies;
    for (size_t i = 0; i < md_array_size(m->solids); ++i) {
        const float r = m->solids[i].radius;
        *(r > 0.0f ? &info->spheres : r < 0.0f ? &info->capsules : &info->triangles) += 1;
    }
}

bool md_gl_rt_tree_init(md_gl_rt_tree_t* tree, const md_gl_rt_scene_t* const* scenes, size_t count, md_allocator_i* alloc) {
    MD_ASSERT(tree);
    MD_ASSERT(alloc);
    *tree = (md_gl_rt_tree_t){ .density_count = 1 };
    entry_t* entries = NULL;
    size_t   solids  = 0;
    box_t    layers  = box_none(), box = box_none();
    for (size_t i = 0; i < count; ++i) {
        const md_gl_rt_scene_t* s = scenes[i];
        if (!s) continue;
        if (md_array_size(s->meshes.order) > 0) {
            if (solids > 0) {
                MD_LOG_ERROR("Ray tracing: only the first of several scenes can have meshes or translucent spheres, those of another are left out");
            } else {
                tree_add(tree, &entries, &s->meshes, &solids, alloc);
                tree->normals = (md_gl_rt_span_t){ s->meshes.face_texels, md_array_bytes(s->meshes.face_texels) };
                tree->caps    = (md_gl_rt_span_t){ s->caps, md_array_bytes(s->caps) };
                tree->info.translucent = s->translucent;
                tree->info.hollows     = s->hollows;
                tree->density_count    = s->density_count;
                md_memcpy(tree->density, s->density, sizeof(tree->density));
                layers = s->layers;
            }
        }
        for (size_t k = 0; k < s->used; ++k) tree_add(tree, &entries, &s->models[k], &solids, alloc);
    }
    const size_t entry_count = md_array_size(entries);
    for (size_t i = 0; i < entry_count; ++i) box_add(&box, &entries[i].box);
    if (entry_count == 1 && !entries[0].copy) {
        tree->root = entries[0].code;
    } else if (entry_count > 0) {
        tree_top(tree, entries, entry_count, alloc);
    }
    md_array_free(entries, alloc);
    tree->node_spans  = md_array_size(tree->nodes);
    tree->solid_spans = md_array_size(tree->solids);
    tree->node_count  = tree->info.nodes = md_array_size(tree->children) / 4;
    tree->info.box[0]    = md_float3_from_float4(box.min);
    tree->info.box[1]    = md_float3_from_float4(box.max);
    tree->info.layers[0] = md_float3_from_float4(layers.min);
    tree->info.layers[1] = md_float3_from_float4(layers.max);
    return solids > 0;
}

void md_gl_rt_tree_free(md_gl_rt_tree_t* tree, md_allocator_i* alloc) {
    if (!tree) return;
    // What is above the models is the one span that is no scene's
    if (tree->node_spans > tree->solid_spans) {
        float* texels = (float*)tree->nodes[tree->node_spans - 1].data;
        md_array_free(texels, alloc);
    }
    md_array_free(tree->nodes, alloc);
    md_array_free(tree->solids, alloc);
    md_array_free(tree->children, alloc);
    *tree = (md_gl_rt_tree_t){0};
}
