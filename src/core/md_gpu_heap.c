/*
md_gpu_heap.c -- the memory behind md_gpu_malloc, md_gpu_free and the temp
scopes, shared by the md_gpu backends. See md_gpu_heap.h.

md_gpu_malloc draws from one heap per memory kind: a TLSF sub-allocator over
chunks the backend makes. Chunks start at MD_GPU_HEAP_CHUNK_MIN and double up
to MD_GPU_HEAP_CHUNK_MAX; a request bigger than that gets a chunk of its own.
So a thousand small buffers cost a handful of driver allocations, not a
thousand -- a driver's allocation limit (Vulkan's maxMemoryAllocationCount,
commonly 4096) is never in reach.

md_gpu_free is stream-ordered. At a point the GPU has already passed, the node
goes straight back to the heap. Otherwise it waits on pending_frees until the
stream gets there (checked at malloc and poll). While it waits, the freeing
stream itself may reuse it for DEVICE memory: stream order puts the new work
after the old, and the backend's reuse_early covers EXPLICIT mode.
Host-visible memory is never reused early, because the CPU would write it at
once.

A chunk whose last allocation is released counts as empty. Empty chunks are
kept, up to cache_limit bytes per kind, and beyond that returned to the
backend. That is safe at once, because a node is released only after the GPU
has passed its free.

Debug memory gives every allocation a chunk of its own, exactly its size, and
never reuses it; the backend makes such chunks however lets its validation
see past their ends.
*/

#include "md_gpu_heap.h"
#include "md_gpu_error.h"

#include <core/md_allocator.h>
#include <core/md_common.h>
#include <core/md_os.h>

/* A registry entry: one live md_gpu_malloc allocation, or one whole temp
   chunk. What md_gpu_heap_resolve checks addresses against. */
typedef struct md_gpu_heap_range_t {
    uint64_t          address;
    uint64_t          size;          /* requested bytes, or the chunk's size    */
    md_gpu_chunk_t*   chunk;
    uint64_t          chunk_offset;  /* of `address` within the chunk           */
    md_tlsf_node_t*   node;          /* heap allocation; NULL for a temp chunk  */
    md_gpu_chunk_t*   own;           /* debug memory: the allocation's own chunk */
    md_gpu_mem_kind_t kind;
} md_gpu_heap_range_t;

/* An allocation freed at a point its stream has not yet reached. */
typedef struct md_gpu_heap_pending_free_t {
    md_tlsf_node_t*   node;          /* a heap allocation, or               */
    md_gpu_chunk_t*   own;           /* a debug memory allocation's chunk   */
    md_gpu_mem_kind_t kind;
    md_gpu_stream_t   stream;
    uint64_t          value;
} md_gpu_heap_pending_free_t;

/* ---- Registry ------------------------------------------------------------------ */

/* Binary search for the range containing `address`. */
static md_gpu_heap_range_t* md_gpu_heap_registry_find_locked(const md_gpu_heap_t* h, uint64_t address) {
    size_t lo = 0, hi = h->registry.size;
    md_gpu_heap_range_t* const* arr = h->registry.data;
    while (lo < hi) {
        const size_t mid = (lo + hi) / 2;
        const md_gpu_heap_range_t* r = arr[mid];
        if (address < r->address)                hi = mid;
        else if (address >= r->address + r->size) lo = mid + 1;
        else                                      return arr[mid];
    }
    return NULL;
}

/* Where `address` goes, or is, in the registry. */
static size_t md_gpu_heap_registry_lower_bound(const md_gpu_heap_t* h, uint64_t address) {
    size_t lo = 0, hi = h->registry.size;
    md_gpu_heap_range_t* const* arr = h->registry.data;
    while (lo < hi) {
        const size_t mid = (lo + hi) / 2;
        if (arr[mid]->address < address) lo = mid + 1; else hi = mid;
    }
    return lo;
}

static bool md_gpu_heap_registry_insert_locked(md_gpu_heap_t* h, md_gpu_heap_range_t* r) {
    return MD_ARRAY_TRY_INSERT(h->registry, md_gpu_heap_registry_lower_bound(h, r->address), r);
}

static void md_gpu_heap_registry_remove_locked(md_gpu_heap_t* h, md_gpu_heap_range_t* r) {
    const size_t at = md_gpu_heap_registry_lower_bound(h, r->address);
    if (at < h->registry.size && h->registry.data[at] == r) MD_ARRAY_REMOVE(h->registry, at);
}

/* The registry is mutated by malloc on other threads, so the lookup takes the
   lock; what it found is copied out before the lock is let go. */
bool md_gpu_heap_resolve(md_gpu_heap_t* h, md_gpu_addr_t addr, uint64_t size, md_gpu_heap_span_t* out, const char* what) {
    md_mutex_lock(&h->mutex);
    const md_gpu_heap_range_t* r = md_gpu_heap_registry_find_locked(h, addr);
    md_gpu_heap_range_t copy = {0};
    if (r) copy = *r;
    md_mutex_unlock(&h->mutex);
    if (!r) return md_gpu_fail("%s: 0x%llx is not a live md_gpu allocation", what, (unsigned long long)addr);
    const uint64_t off = addr - copy.address;
    if (size > copy.size || off > copy.size - size) {
        return md_gpu_fail("%s: range [0x%llx, +%llu) overruns its %llu-byte allocation",
                                what, (unsigned long long)addr, (unsigned long long)size, (unsigned long long)copy.size);
    }
    if (out) {
        out->chunk  = copy.chunk;
        out->offset = copy.chunk_offset + off;
        out->host   = copy.chunk->host ? copy.chunk->host + copy.chunk_offset + off : NULL;
    }
    return true;
}

/* ---- Heaps ---------------------------------------------------------------------- */

void md_gpu_heap_init(md_gpu_heap_t* h, struct md_allocator_i* alloc,
                      const md_gpu_heap_backend_t* backend, uint64_t cache_limit, bool debug) {
    md_memset(h, 0, sizeof(*h));
    md_mutex_init(&h->mutex);
    h->alloc       = alloc;
    h->backend     = *backend;
    h->cache_limit = cache_limit ? cache_limit : MD_GPU_HEAP_CACHE_DEFAULT;
    h->debug       = debug;
    MD_ARRAY_INIT(h->registry, alloc);
    MD_ARRAY_INIT(h->pending_frees, alloc);
    for (uint32_t k = 0; k < MD_GPU_MEM_KIND_COUNT; ++k) {
        md_tlsf_init(&h->kinds[k].tlsf, alloc, MD_GPU_HEAP_ALIGN);
        MD_ARRAY_INIT(h->kinds[k].chunks, alloc);
    }
}

void md_gpu_heap_destroy(md_gpu_heap_t* h) {
    md_mutex_lock(&h->mutex);
    for (size_t i = 0; i < h->registry.size; ++i) md_free(h->alloc, h->registry.data[i], sizeof(md_gpu_heap_range_t));
    for (uint32_t k = 0; k < MD_GPU_MEM_KIND_COUNT; ++k) {
        md_gpu_heap_kind_t* hk = &h->kinds[k];
        for (size_t i = 0; i < hk->chunks.size; ++i) h->backend.chunk_destroy(h->backend.user, hk->chunks.data[i]);
        (void)MD_ARRAY_TRY_FREE(hk->chunks);
        md_tlsf_destroy(&hk->tlsf);
    }
    (void)MD_ARRAY_TRY_FREE(h->registry);
    (void)MD_ARRAY_TRY_FREE(h->pending_frees);
    md_mutex_unlock(&h->mutex);
    md_mutex_destroy(&h->mutex);
}

static uint64_t md_gpu_heap_chunk_size(const md_gpu_heap_kind_t* hk, uint64_t need) {
    uint64_t size = MD_GPU_HEAP_CHUNK_MIN;
    for (size_t i = 0; i < hk->chunks.size && size < MD_GPU_HEAP_CHUNK_MAX; ++i) size *= 2;
    if (need > size) size = MD_ALIGN_TO(need, MD_GPU_HEAP_LARGE_ALIGN);
    return size;
}

/* Give a heap node back to its heap: the GPU is done with it. */
static void md_gpu_heap_release_node_locked(md_gpu_heap_t* h, md_gpu_mem_kind_t kind, md_tlsf_node_t* node) {
    md_gpu_heap_kind_t* hk = &h->kinds[kind];
    md_tlsf_node_t* f = md_tlsf_free(&hk->tlsf, node);
    if (!md_tlsf_region_empty(f)) return;
    md_gpu_chunk_t* c = (md_gpu_chunk_t*)f->region;
    c->empty      = true;
    c->empty_node = f;
    hk->empty_bytes += c->size;
    if (hk->empty_bytes > h->cache_limit) {
        md_tlsf_remove_region(&hk->tlsf, f);
        MD_ARRAY_REMOVE_ITEM(hk->chunks, c);
        hk->empty_bytes -= c->size;
        hk->reserved    -= c->size;
        h->backend.chunk_destroy(h->backend.user, c);
    }
}

/* Give a debug memory allocation's chunk back: the GPU is done with it. */
static void md_gpu_heap_own_release_locked(md_gpu_heap_t* h, md_gpu_mem_kind_t kind, md_gpu_chunk_t* c) {
    md_gpu_heap_kind_t* hk = &h->kinds[kind];
    MD_ARRAY_REMOVE_ITEM(hk->chunks, c);
    hk->reserved -= c->size;
    h->backend.chunk_destroy(h->backend.user, c);
}

static void md_gpu_heap_release_free_locked(md_gpu_heap_t* h, const md_gpu_heap_pending_free_t* pf) {
    if (pf->own) md_gpu_heap_own_release_locked(h, pf->kind, pf->own);
    else         md_gpu_heap_release_node_locked(h, pf->kind, pf->node);
}

static void md_gpu_heap_poll_locked(md_gpu_heap_t* h) {
    for (size_t i = 0; i < h->pending_frees.size;) {
        const md_gpu_heap_pending_free_t pf = h->pending_frees.data[i];
        if (h->backend.stream_completed(pf.stream) >= pf.value) {
            MD_ARRAY_REMOVE(h->pending_frees, i);
            md_gpu_heap_release_free_locked(h, &pf);
        } else {
            ++i;
        }
    }
}

void md_gpu_heap_poll(md_gpu_heap_t* h) {
    md_mutex_lock(&h->mutex);
    md_gpu_heap_poll_locked(h);
    md_mutex_unlock(&h->mutex);
}

void md_gpu_heap_forget_stream(md_gpu_heap_t* h, md_gpu_stream_t s) {
    md_mutex_lock(&h->mutex);
    for (size_t i = 0; i < h->pending_frees.size;) {
        const md_gpu_heap_pending_free_t pf = h->pending_frees.data[i];
        if (pf.stream == s) {
            MD_ARRAY_REMOVE(h->pending_frees, i);
            md_gpu_heap_release_free_locked(h, &pf);
        } else {
            ++i;
        }
    }
    md_mutex_unlock(&h->mutex);
}

/* A node for `need` bytes: the stream's own pending frees first (DEVICE only,
   and only when little of the node would be wasted), then the heap, then a new
   chunk. */
static md_tlsf_node_t* md_gpu_heap_alloc_locked(md_gpu_heap_t* h, md_gpu_stream_t s,
                                                md_gpu_mem_kind_t kind, uint64_t need) {
    md_gpu_heap_kind_t* hk = &h->kinds[kind];
    md_tlsf_node_t* node = NULL;

    if (kind == MD_GPU_MEM_DEVICE) {
        for (size_t i = 0; i < h->pending_frees.size; ++i) {
            const md_gpu_heap_pending_free_t* pf = &h->pending_frees.data[i];
            if (pf->stream != s || pf->kind != kind || pf->own) continue;
            if (pf->node->size < need || pf->node->size > need + need / 4 + MD_GPU_HEAP_ALIGN) continue;
            if (!h->backend.reuse_early(s)) break;
            node = pf->node;
            MD_ARRAY_REMOVE(h->pending_frees, i);
            break;
        }
    }
    if (!node) node = md_tlsf_alloc(&hk->tlsf, need);
    if (!node) {
        const uint64_t size = md_gpu_heap_chunk_size(hk, need);
        md_gpu_chunk_t* c = h->backend.chunk_create(h->backend.user, kind, size);
        if (!c) return NULL;
        const bool listed = MD_ARRAY_TRY_PUSH(hk->chunks, c);
        if (!listed || !md_tlsf_add_region(&hk->tlsf, c, size)) {
            if (listed) MD_ARRAY_POP(hk->chunks);
            h->backend.chunk_destroy(h->backend.user, c);
            md_gpu_fail("out of memory");
            return NULL;
        }
        hk->reserved += size;
        node = md_tlsf_alloc(&hk->tlsf, need);
        if (!node) { md_gpu_fail("md_gpu_malloc: internal error, a fresh chunk did not fit"); return NULL; }
    }
    md_gpu_chunk_t* c = (md_gpu_chunk_t*)node->region;
    if (c->empty) {
        c->empty      = false;
        c->empty_node = NULL;
        hk->empty_bytes -= c->size;
    }
    return node;
}

md_gpu_mem_t md_gpu_heap_malloc(md_gpu_heap_t* h, md_gpu_stream_t s, md_gpu_mem_kind_t kind, size_t size) {
    md_gpu_mem_t out = {0, NULL};
    if (!s) { md_gpu_fail("md_gpu_malloc: null stream"); return out; }
    if ((unsigned)kind >= (unsigned)MD_GPU_MEM_KIND_COUNT) { md_gpu_fail("md_gpu_malloc: invalid memory kind %d", (int)kind); return out; }
    if (size == 0) return out;
    const uint64_t need = MD_ALIGN_TO(size, MD_GPU_HEAP_ALIGN);

    md_gpu_heap_range_t* r = (md_gpu_heap_range_t*)md_alloc(h->alloc, sizeof(md_gpu_heap_range_t));
    if (!r) { md_gpu_fail("out of memory"); return out; }

    md_mutex_lock(&h->mutex);
    md_gpu_heap_poll_locked(h);
    md_gpu_heap_kind_t* hk = &h->kinds[kind];
    md_tlsf_node_t* node = NULL;
    md_gpu_chunk_t* c = NULL;
    if (h->debug) {
        /* Memory of its own, exactly `size`, never reused. */
        c = h->backend.chunk_create(h->backend.user, kind, size);
        if (c && MD_ARRAY_TRY_PUSH(hk->chunks, c)) hk->reserved += size;
        else if (c) { h->backend.chunk_destroy(h->backend.user, c); c = NULL; md_gpu_fail("out of memory"); }
    } else {
        node = md_gpu_heap_alloc_locked(h, s, kind, need);
        c = node ? (md_gpu_chunk_t*)node->region : NULL;
    }
    if (!c) {
        md_mutex_unlock(&h->mutex);
        md_free(h->alloc, r, sizeof(*r));
        return out;
    }
    const uint64_t offset = node ? node->offset : 0;
    r->address      = c->address + offset;
    r->size         = size;
    r->chunk        = c;
    r->chunk_offset = offset;
    r->node         = node;
    r->own          = node ? NULL : c;
    r->kind         = kind;
    if (!md_gpu_heap_registry_insert_locked(h, r)) {
        if (node) md_gpu_heap_release_node_locked(h, kind, node);
        else      md_gpu_heap_own_release_locked(h, kind, c);
        md_mutex_unlock(&h->mutex);
        md_free(h->alloc, r, sizeof(*r));
        md_gpu_fail("out of memory");
        return out;
    }
    hk->in_use += node ? node->size : size;
    if (hk->in_use > hk->peak_in_use) hk->peak_in_use = hk->in_use;
    hk->allocations++;
    md_mutex_unlock(&h->mutex);

    out.gpu = r->address;
    out.cpu = c->host ? c->host + offset : NULL;
    return out;
}

void md_gpu_heap_free(md_gpu_heap_t* h, md_gpu_stream_t s, md_gpu_addr_t addr) {
    if (!addr) return;
    if (!s) { md_gpu_fail("md_gpu_free: a stream is required"); return; }

    md_mutex_lock(&h->mutex);
    md_gpu_heap_range_t* r = md_gpu_heap_registry_find_locked(h, addr);
    if (!r || !(r->node || r->own) || r->address != addr) {
        md_mutex_unlock(&h->mutex);
        md_gpu_fail("md_gpu_free: 0x%llx is not the start of a live md_gpu_malloc allocation", (unsigned long long)addr);
        return;
    }
    md_gpu_heap_registry_remove_locked(h, r);
    md_gpu_heap_kind_t* hk = &h->kinds[r->kind];
    const uint64_t bytes = r->node ? r->node->size : r->size;
    hk->in_use -= bytes;
    hk->allocations--;

    const md_gpu_heap_pending_free_t free_ = {r->node, r->own, r->kind, s, h->backend.stream_position(s)};
    bool queued = false;
    if (free_.value != 0 && h->backend.stream_completed(s) < free_.value) {
        if (!MD_ARRAY_TRY_PUSH(h->pending_frees, free_)) {
            /* Cannot remember it: leak the memory rather than free it under the GPU. */
            md_gpu_fail("out of memory recording a free; %llu bytes leaked", (unsigned long long)bytes);
        }
        queued = true;
    }
    if (!queued) md_gpu_heap_release_free_locked(h, &free_);
    md_mutex_unlock(&h->mutex);
    md_free(h->alloc, r, sizeof(*r));
}

void md_gpu_heap_stats(md_gpu_heap_t* h, md_gpu_mem_kind_t kind, md_gpu_memory_stats_t* out) {
    md_mutex_lock(&h->mutex);
    const md_gpu_heap_kind_t* hk = &h->kinds[kind];
    out->bytes_in_use      = hk->in_use;
    out->bytes_peak_in_use = hk->peak_in_use;
    out->bytes_reserved    = hk->reserved;
    out->bytes_temp        = hk->temp_bytes;
    out->allocations       = hk->allocations;
    out->chunks            = (uint32_t)hk->chunks.size;
    md_mutex_unlock(&h->mutex);
}

/* ---- Temp arenas -----------------------------------------------------------------

   Per stream and per kind, a stack of chunks being filled by the open scopes.
   A chunk belongs to the scope depth that acquired it. Inner scopes bump into
   an outer scope's chunk as well, so a scope remembers where that chunk's
   cursor stood when it began (md_gpu_temp_t.mark_cursor).

   When a scope ends, the chunks it acquired are retired, stamped with the
   stream's position. HOST_WRITE memory is reused only once the GPU has passed
   that point -- the CPU writes it the moment it is handed out -- and what an
   inner scope used of an outer chunk stays used until the outer scope ends.

   DEVICE memory is rewound instead, as a CPU arena is: the outer chunk's
   cursor goes back to the mark and the retired chunks' to their start, so
   later allocations on the same stream take the same memory at once, just as
   md_gpu_free lets the freeing stream reuse a node. Stream order puts their
   work after the old; the backend's reuse_early adds the barrier that EXPLICIT
   mode needs, or refuses (inside a Vulkan render pass), and then the memory is
   left for later. A chunk's `high` is how far work already recorded may have
   used it; memory below it is handed out again only behind such a barrier.
   Once one is placed, everything the stream recorded before is ordered before
   what follows, so every chunk's `high` comes down to its cursor. */

static int md_gpu_heap_temp_index(md_gpu_mem_kind_t kind) {
    return kind == MD_GPU_MEM_DEVICE ? 0 : (kind == MD_GPU_MEM_HOST_WRITE ? 1 : -1);
}

static void md_gpu_heap_temp_chunk_destroy_locked(md_gpu_heap_t* h, md_gpu_chunk_t* c) {
    if (c->range) {
        md_gpu_heap_registry_remove_locked(h, c->range);
        md_free(h->alloc, c->range, sizeof(md_gpu_heap_range_t));
    }
    h->kinds[c->kind].temp_bytes -= c->size;
    h->backend.chunk_destroy(h->backend.user, c);
}

/* `s` is about to hand out DEVICE temp memory below a chunk's `high`. */
static bool md_gpu_heap_temp_reuse_early(md_gpu_heap_t* h, md_gpu_heap_temps_t* t, md_gpu_stream_t s) {
    if (!h->backend.reuse_early(s)) return false;
    md_gpu_chunk_array_t* lists[2] = {&t->arena[0].active, &t->arena[0].spare};
    for (int l = 0; l < 2; ++l) {
        for (size_t i = 0; i < lists[l]->size; ++i) {
            md_gpu_chunk_t* c = lists[l]->data[i];
            c->high = c->cursor;
        }
    }
    return true;
}

static md_gpu_chunk_t* md_gpu_heap_temp_acquire(md_gpu_heap_t* h, md_gpu_heap_temps_t* t, md_gpu_stream_t s,
                                                md_gpu_mem_kind_t kind, uint64_t need) {
    md_gpu_chunk_array_t* active = &t->arena[md_gpu_heap_temp_index(kind)].active;
    md_gpu_chunk_array_t* spare  = &t->arena[md_gpu_heap_temp_index(kind)].spare;
    const uint64_t done = h->backend.stream_completed(s);

    /* 1. A retired chunk the GPU is done with: start it over.
       2. A retired chunk with room left after its cursor that no recorded work
          has touched: carry on filling it. Small scopes (a frame's worth of
          constants) thus share a chunk instead of taking one each.
       3. DEVICE: a rewound chunk the GPU may still be using, behind a barrier.
       4. A new chunk.
       Debug memory takes a new chunk, exactly `need`, every time; the
       retired ones the GPU is done with go back to the backend. */
    md_gpu_chunk_t* c = NULL;
    if (h->debug) {
        md_mutex_lock(&h->mutex);
        for (size_t i = 0; i < spare->size;) {
            md_gpu_chunk_t* sp = spare->data[i];
            if (sp->retire_value <= done) { MD_ARRAY_REMOVE(*spare, i); md_gpu_heap_temp_chunk_destroy_locked(h, sp); }
            else ++i;
        }
        md_mutex_unlock(&h->mutex);
    } else {
        /* An oversized chunk (one allocation's, past MD_GPU_HEAP_TEMP_CHUNK_MIN) is taken again only by another
           oversized allocation; one the GPU is done with that none takes goes back to the backend, as the
           backends' own oversized upload pages do. A scope's upload of a whole system's positions is then held
           while in flight, and reused while one follows a frame, rather than kept for good. */
        const bool big = need > MD_GPU_HEAP_TEMP_CHUNK_MIN;
        for (size_t i = 0; i < spare->size && !c; ++i) {
            md_gpu_chunk_t* sp = spare->data[i];
            if (sp->retire_value <= done && sp->size >= need && (big || sp->size <= MD_GPU_HEAP_TEMP_CHUNK_MIN)) {
                c = sp;
                c->cursor = 0;
                c->high   = 0;
                MD_ARRAY_REMOVE(*spare, i);
            }
        }
        md_mutex_lock(&h->mutex);
        for (size_t i = 0; i < spare->size;) {
            md_gpu_chunk_t* sp = spare->data[i];
            if (sp->size > MD_GPU_HEAP_TEMP_CHUNK_MIN && sp->retire_value <= done) {
                MD_ARRAY_REMOVE(*spare, i);
                md_gpu_heap_temp_chunk_destroy_locked(h, sp);
            } else {
                ++i;
            }
        }
        md_mutex_unlock(&h->mutex);
        for (size_t i = spare->size; i-- > 0 && !c;) {
            md_gpu_chunk_t* sp = spare->data[i];
            if (sp->cursor >= sp->high && sp->cursor + need <= sp->size && (big || sp->size <= MD_GPU_HEAP_TEMP_CHUNK_MIN)) {
                c = sp;
                MD_ARRAY_REMOVE(*spare, i);
            }
        }
        if (!c && kind == MD_GPU_MEM_DEVICE) {
            for (size_t i = spare->size; i-- > 0 && !c;) {
                md_gpu_chunk_t* sp = spare->data[i];
                if (sp->cursor + need > sp->size || (!big && sp->size > MD_GPU_HEAP_TEMP_CHUNK_MIN)) continue;
                if (!md_gpu_heap_temp_reuse_early(h, t, s)) break;
                c = sp;
                MD_ARRAY_REMOVE(*spare, i);
            }
        }
    }
    if (!c) {
        const uint64_t size = h->debug ? need
                            : need > MD_GPU_HEAP_TEMP_CHUNK_MIN ? MD_ALIGN_TO(need, MD_GPU_HEAP_LARGE_ALIGN)
                                                                : MD_GPU_HEAP_TEMP_CHUNK_MIN;
        md_gpu_heap_range_t* r = (md_gpu_heap_range_t*)md_alloc(h->alloc, sizeof(md_gpu_heap_range_t));
        if (!r) { md_gpu_fail("out of memory"); return NULL; }
        md_mutex_lock(&h->mutex);
        c = h->backend.chunk_create(h->backend.user, kind, size);
        bool ok = c != NULL;
        if (ok) {
            md_memset(r, 0, sizeof(*r));
            r->address = c->address;
            r->size    = c->size;
            r->chunk   = c;
            r->kind    = kind;
            ok = md_gpu_heap_registry_insert_locked(h, r);
            if (ok) { c->range = r; h->kinds[kind].temp_bytes += c->size; }
            else    { h->backend.chunk_destroy(h->backend.user, c); md_gpu_fail("out of memory"); }
        }
        md_mutex_unlock(&h->mutex);
        if (!ok) { md_free(h->alloc, r, sizeof(*r)); return NULL; }
    }
    if (!MD_ARRAY_TRY_PUSH(*active, c)) {
        md_mutex_lock(&h->mutex);
        md_gpu_heap_temp_chunk_destroy_locked(h, c);
        md_mutex_unlock(&h->mutex);
        md_gpu_fail("out of memory");
        return NULL;
    }
    c->retire_value = 0;
    c->owner_depth  = t->depth;
    return c;
}

void md_gpu_heap_temps_init(const md_gpu_heap_t* h, md_gpu_heap_temps_t* t) {
    for (uint32_t k = 0; k < MD_GPU_HEAP_TEMP_KINDS; ++k) {
        MD_ARRAY_INIT(t->arena[k].active, h->alloc);
        MD_ARRAY_INIT(t->arena[k].spare,  h->alloc);
    }
    t->depth = 0;
}

md_gpu_temp_t md_gpu_heap_temp_begin(md_gpu_heap_temps_t* t, md_gpu_stream_t s) {
    const md_gpu_chunk_array_t* active = &t->arena[0].active;
    md_gpu_temp_t scope;
    md_memset(&scope, 0, sizeof(scope));
    scope.stream      = s;
    scope.depth       = ++t->depth;
    scope.mark_chunks = (uint32_t)active->size;
    scope.mark_cursor = active->size ? MD_ARRAY_BACK(*active)->cursor : 0;
    return scope;
}

/* The chunk an allocation lands in comes back through `out_chunk`. */
static md_gpu_mem_t md_gpu_heap_temp_alloc_in(md_gpu_heap_t* h, md_gpu_heap_temps_t* t, md_gpu_temp_t scope,
                                              md_gpu_mem_kind_t kind, size_t size, const char* label,
                                              md_gpu_chunk_t** out_chunk) {
    md_gpu_mem_t out = {0, NULL};
    /* Chunks belong to the innermost scope, so memory for an outer one would be
       reclaimed by the inner one's end. */
    if (scope.depth == 0 || scope.depth != t->depth) {
        md_gpu_fail("md_gpu_temp_alloc: stream '%s': the scope (depth %u) is not the innermost open one (%u)",
                         label, scope.depth, t->depth);
        return out;
    }
    const int ti = md_gpu_heap_temp_index(kind);
    if (ti < 0) { md_gpu_fail("md_gpu_temp_alloc: only MD_GPU_MEM_DEVICE and MD_GPU_MEM_HOST_WRITE memory is temporary"); return out; }
    if (size == 0) return out;
    /* Debug memory: every allocation takes a chunk of exactly its size. */
    const uint64_t need = h->debug ? size : MD_ALIGN_TO(size, MD_GPU_HEAP_ALIGN);

    const md_gpu_chunk_array_t* active = &t->arena[ti].active;
    md_gpu_chunk_t* c = active->size ? MD_ARRAY_BACK(*active) : NULL;
    if (c && (c->cursor + need > c->size || h->debug)) c = NULL;
    if (c && c->cursor < c->high && !md_gpu_heap_temp_reuse_early(h, t, scope.stream)) c = NULL;
    if (!c) {
        c = md_gpu_heap_temp_acquire(h, t, scope.stream, kind, need);
        if (!c) return out;
    }
    out.gpu = c->address + c->cursor;
    out.cpu = c->host ? c->host + c->cursor : NULL;
    c->cursor += need;
    if (out_chunk) *out_chunk = c;
    return out;
}

md_gpu_mem_t md_gpu_heap_temp_alloc(md_gpu_heap_t* h, md_gpu_heap_temps_t* t, md_gpu_temp_t scope,
                                    md_gpu_mem_kind_t kind, size_t size, const char* label) {
    return md_gpu_heap_temp_alloc_in(h, t, scope, kind, size, label, NULL);
}

md_gpu_addr_t md_gpu_heap_temp_upload(md_gpu_heap_t* h, md_gpu_heap_temps_t* t, md_gpu_temp_t scope,
                                      const void* src, size_t size, bool can_copy, const char* label) {
    if (size == 0) return 0;
    if (!src) { md_gpu_fail("md_gpu_temp_upload: null source"); return 0; }
    md_gpu_chunk_t* c = NULL;
    const md_gpu_mem_t staged = md_gpu_heap_temp_alloc_in(h, t, scope, MD_GPU_MEM_HOST_WRITE, size, label, &c);
    if (!staged.gpu) return 0;
    md_memcpy(staged.cpu, src, size);
    if (c->device_local || !can_copy) return staged.gpu;

    const md_gpu_mem_t dst = md_gpu_heap_temp_alloc_in(h, t, scope, MD_GPU_MEM_DEVICE, size, label, NULL);
    if (!dst.gpu) return 0;
    if (!md_gpu_copy(scope.stream, dst.gpu, staged.gpu, size)) return 0;
    /* Readable by whatever follows in either ordering mode, as the in-place
       path is: an EXPLICIT region does not order operations by itself. */
    if (md_gpu_stream_ordering(scope.stream) == MD_GPU_ORDER_EXPLICIT) {
        md_gpu_barrier(scope.stream, MD_GPU_STAGE_TRANSFER, MD_GPU_STAGE_ALL);
    }
    return dst.gpu;
}

void md_gpu_heap_temp_end(md_gpu_heap_t* h, md_gpu_heap_temps_t* t, md_gpu_temp_t scope) {
    if (scope.depth == 0 || scope.depth != t->depth) {
        md_gpu_fail("md_gpu_temp_end: scopes must end in reverse order (ending depth %u, innermost open is %u)",
                         scope.depth, t->depth);
        return;
    }
    const uint64_t at = h->backend.stream_position(scope.stream);
    for (uint32_t k = 0; k < MD_GPU_HEAP_TEMP_KINDS; ++k) {
        const bool rewind = k == 0 && !h->debug;
        md_gpu_chunk_array_t* active = &t->arena[k].active;
        while (active->size > 0) {
            md_gpu_chunk_t* c = MD_ARRAY_BACK(*active);
            if (c->owner_depth < scope.depth) break;
            MD_ARRAY_POP(*active);
            c->retire_value = at;
            if (rewind) {
                if (c->cursor > c->high) c->high = c->cursor;
                c->cursor = 0;
            }
            if (!MD_ARRAY_TRY_PUSH(t->arena[k].spare, c)) {
                /* Cannot keep it for reuse, and cannot free it under the GPU: leak. */
                md_gpu_fail("out of memory retiring a temp chunk; %llu bytes leaked", (unsigned long long)c->size);
            }
        }
        /* The outer scope's chunk this one carried on filling. */
        if (rewind && active->size > 0 && active->size == scope.mark_chunks) {
            md_gpu_chunk_t* c = MD_ARRAY_BACK(*active);
            if (c->cursor > c->high) c->high = c->cursor;
            if (scope.mark_cursor < c->cursor) c->cursor = scope.mark_cursor;
        }
    }
    t->depth--;
}

void md_gpu_heap_temps_free(md_gpu_heap_t* h, md_gpu_heap_temps_t* t) {
    md_mutex_lock(&h->mutex);
    for (uint32_t k = 0; k < MD_GPU_HEAP_TEMP_KINDS; ++k) {
        md_gpu_chunk_array_t* active = &t->arena[k].active;
        md_gpu_chunk_array_t* spare  = &t->arena[k].spare;
        for (size_t i = 0; i < active->size; ++i) md_gpu_heap_temp_chunk_destroy_locked(h, active->data[i]);
        for (size_t i = 0; i < spare->size;  ++i) md_gpu_heap_temp_chunk_destroy_locked(h, spare->data[i]);
        (void)MD_ARRAY_TRY_FREE(*active);
        (void)MD_ARRAY_TRY_FREE(*spare);
    }
    md_mutex_unlock(&h->mutex);
    t->depth = 0;
}
