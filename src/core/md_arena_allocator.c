#include <core/md_arena_allocator.h>

#include <core/md_allocator.h>
#include <core/md_log.h>
#include <core/md_array.h>
#include <core/md_os.h>

#define ARENA_MAGIC 0xfdc1728d827856cb
#define DEFAULT_ALIGNMENT (sizeof(void*)*2) // Should be 16 when compiled for x64
#define MIN_PAGE_SIZE MD_KILOBYTES(4)

#define VM_MAGIC 0x87b716a78ccb2813
#define VM_COMMIT_SIZE MD_MEGABYTES(1)

#define VALIDATE_AND_EXTRACT_ARENA(alloc) \
    MD_ASSERT(alloc); \
    MD_ASSERT(alloc->inst); \
    arena_t* arena = (arena_t*)alloc->inst; \
    MD_ASSERT(arena->magic == ARENA_MAGIC);

typedef struct page_t {
    void* mem;
    size_t size;
    size_t curr; // current offset
    struct page_t* prev;
} page_t;

// A LARGE BLOCK, past half a page, is an allocation of the backing of its own, listed apart from the pages: freed, it
// goes back to the backing there and then, and grown, the backing reallocates it. In the pages it would be held until
// the arena is reset, and a growing array would leave each of its sizes behind, the largest of an arena's memory.
// What a large block is, is told by the size it is freed or reallocated with (exactly the size it has, as md_free and
// md_realloc are given), and checked by the header before it.
#define BLOCK_MAGIC 0x3b5e1c27a94d06f1
typedef struct block_t {
    size_t size;
    struct block_t* prev;
    struct block_t* next;
    uint64_t magic;
} block_t;

MD_STATIC_ASSERT(sizeof(block_t) % DEFAULT_ALIGNMENT == 0, "A block's memory is aligned as the backing's");

typedef struct arena_t {
    struct md_allocator_i* backing;
    page_t *curr_page;
    block_t* blocks;
    size_t default_page_size;
    uint64_t magic;
} arena_t;

static inline bool is_large(const arena_t* arena, size_t size) {
    return size > arena->default_page_size / 2;
}

static inline void block_link(arena_t* arena, block_t* b) {
    b->prev = NULL;
    b->next = arena->blocks;
    if (arena->blocks) arena->blocks->prev = b;
    arena->blocks = b;
}

static inline void block_unlink(arena_t* arena, block_t* b) {
    if (b->prev) b->prev->next = b->next; else arena->blocks = b->next;
    if (b->next) b->next->prev = b->prev;
}

static inline void* block_alloc(arena_t* arena, size_t size) {
    block_t* b = md_alloc(arena->backing, sizeof(block_t) + size);
    b->size = size;
    b->magic = BLOCK_MAGIC;
    block_link(arena, b);
    return b + 1;
}

static inline void block_free(arena_t* arena, block_t* b) {
    block_unlink(arena, b);
    b->magic = 0;
    md_free(arena->backing, b, sizeof(block_t) + b->size);
}

// The large block of ptr, given the size it is said to have, else NULL
static inline block_t* block_of(const arena_t* arena, void* ptr, size_t size) {
    if (!is_large(arena, size)) return NULL;
    block_t* b = (block_t*)ptr - 1;
    return (b->magic == BLOCK_MAGIC && b->size == size) ? b : NULL;
}

static inline void arena_reset(arena_t* arena) {
    block_t* b = arena->blocks;
    while (b) {
        block_t* next = b->next;
        b->magic = 0;
        md_free(arena->backing, b, sizeof(block_t) + b->size);
        b = next;
    }
    arena->blocks = NULL;
    page_t* p = arena->curr_page;
    while (p) {
        page_t* prev = p->prev;
        md_free(arena->backing, p, sizeof(page_t) + p->size); // @NOTE: we free the page + its memory
        p = prev;
    }
    arena->curr_page = NULL;
}

static inline page_t* arena_new_page(arena_t* arena, size_t size) {
    // @NOTE: Allocate page + memory
    page_t* page = md_alloc(arena->backing, sizeof(page_t) + size);
    page->mem = (char*)page + sizeof(page_t);
    page->size = size;
    page->curr = 0;
    page->prev = arena->curr_page;
    arena->curr_page = page;
    return page;
}

static inline void* arena_push(arena_t* arena, size_t size, size_t alignment) {
    page_t* p = arena->curr_page;
    if (!p || p->curr + size + alignment > p->size) {
        // We add the alignment here to be conservative in that the new page will have room for the size
        p = arena_new_page(arena, MD_MAX(size + alignment, arena->default_page_size));
    }

    const size_t addr = (size_t)p->mem + p->curr;
    const size_t mod = addr & (alignment - 1);      // modulo: addr % alignment, but fast for power of 2
    const size_t aligned_curr = mod ? p->curr + alignment - mod : p->curr;

    p->curr = aligned_curr + size;
    return (char*)p->mem + aligned_curr;
}

// A large block where it may be one: aligned no more than the backing aligns
static inline void* arena_alloc(arena_t* arena, size_t size, size_t alignment) {
    if (is_large(arena, size) && alignment <= DEFAULT_ALIGNMENT) return block_alloc(arena, size);
    return arena_push(arena, size, alignment);
}

static void* arena_realloc(struct md_allocator_o *inst, void *ptr, size_t old_size, size_t new_size, const char* file, size_t line) {
    (void)file;
    (void)line;
    arena_t* arena = (arena_t*)inst;
    MD_ASSERT(arena && arena->magic == ARENA_MAGIC);

    // Realloc or Free
    if (ptr && old_size) {
        block_t* b = block_of(arena, ptr, old_size);
        if (b) {
            if (new_size == 0) {
                block_free(arena, b);
                return NULL;
            }
            if (is_large(arena, new_size)) {
                block_unlink(arena, b);
                b = md_realloc(arena->backing, b, sizeof(block_t) + old_size, sizeof(block_t) + new_size);
                b->size = new_size;
                block_link(arena, b);
                return b + 1;
            }
            void* new_ptr = arena_push(arena, new_size, DEFAULT_ALIGNMENT);
            md_memcpy(new_ptr, ptr, new_size);
            block_free(arena, b);
            return new_ptr;
        }
        if (new_size == 0) {
            // Free
            return NULL;
        }
        if (!is_large(arena, new_size) && (char*)ptr + old_size == (char*)arena->curr_page->mem + arena->curr_page->curr) {
            // This is the last allocation that occured, then we can shrink or grow that sucker
            const int64_t diff = (int64_t)new_size - (int64_t)old_size;
            int64_t new_curr = (int64_t)arena->curr_page->curr + diff;
            MD_ASSERT(new_curr >= 0);
            if (new_curr < (int64_t)arena->curr_page->size) {
                arena->curr_page->curr = new_curr;
                return ptr;
            }
        }
        if (new_size <= old_size) {
            // Shrinking an allocation which is not the last one: its tail cannot be given back, but it holds
            // new_size bytes where it is, so it stays.
            return ptr;
        }
        size_t alignment = new_size <= 2 ? new_size : DEFAULT_ALIGNMENT;
        // ptr is not the last allocation or the new size did not fit into the existing page.
        void* new_ptr = arena_alloc(arena, new_size, alignment);
        md_memcpy(new_ptr, ptr, old_size);
        return new_ptr;
    }
    // Alloc
    size_t alignment = new_size <= 2 ? new_size : DEFAULT_ALIGNMENT;
    return arena_alloc(arena, new_size, alignment);
}

struct md_allocator_i* md_arena_allocator_create(struct md_allocator_i* backing, size_t page_size) {
    MD_ASSERT(backing);
    arena_t* arena = (arena_t*)md_alloc(backing, sizeof(arena_t) + sizeof(md_allocator_i));
    arena->backing = backing;
    arena->curr_page = NULL;
    arena->blocks = NULL;
    arena->default_page_size = page_size ? MD_MAX(MIN_PAGE_SIZE, page_size) : MD_ARENA_ALLOCATOR_DEFAULT_PAGE_SIZE;
    arena->magic = ARENA_MAGIC;

    md_allocator_i* arena_alloc = (md_allocator_i*)((char*)arena + sizeof(arena_t));
    arena_alloc->inst = (md_allocator_o*)arena;
    arena_alloc->realloc = arena_realloc;

    return arena_alloc;
}

void md_arena_allocator_reset(struct md_allocator_i* alloc) {
    VALIDATE_AND_EXTRACT_ARENA(alloc);
    arena_reset(arena);
}

size_t md_arena_allocator_held(const md_allocator_i* alloc, size_t* out_page_used) {
    VALIDATE_AND_EXTRACT_ARENA(alloc);
    size_t held = 0, used = 0;
    for (const page_t* p = arena->curr_page; p; p = p->prev) { held += sizeof(page_t) + p->size; used += p->curr; }
    for (const block_t* b = arena->blocks; b; b = b->next) held += sizeof(block_t) + b->size;
    if (out_page_used) *out_page_used = used;
    return held;
}

void md_arena_allocator_each_block(const md_allocator_i* alloc, void (*fn)(const void* ptr, size_t size, void* user), void* user) {
    VALIDATE_AND_EXTRACT_ARENA(alloc);
    for (const block_t* b = arena->blocks; b; b = b->next) fn(b + 1, b->size, user);
}

md_allocator_i* md_arena_allocator_backing_of(const md_allocator_i* alloc) {
    if (!alloc || !alloc->inst || alloc->realloc != arena_realloc) return NULL;
    const arena_t* arena = (const arena_t*)alloc->inst;
    return arena->magic == ARENA_MAGIC ? arena->backing : NULL;
}

md_allocator_i* md_arena_allocator_backing(md_allocator_i* alloc) {
    VALIDATE_AND_EXTRACT_ARENA(alloc);
    return arena->backing;
}

void md_arena_allocator_destroy(struct md_allocator_i* alloc) {
    VALIDATE_AND_EXTRACT_ARENA(alloc);
    arena_reset(arena);
    md_free(arena->backing, arena, sizeof(arena_t) + sizeof(md_allocator_i));
}

void* md_arena_allocator_push(struct md_allocator_i* alloc, size_t size) {
    VALIDATE_AND_EXTRACT_ARENA(alloc);
    size_t alignment = size <= 2 ? size : DEFAULT_ALIGNMENT;
    return arena_alloc(arena, size, alignment);
}

void* md_arena_allocator_push_zero(struct md_allocator_i* alloc, size_t size) {
    VALIDATE_AND_EXTRACT_ARENA(alloc);
    size_t alignment = size <= 2 ? size : DEFAULT_ALIGNMENT;
    void* mem = arena_alloc(arena, size, alignment);
    md_memset(mem, 0, size);
    return mem;
}

void* md_arena_allocator_push_aligned(struct md_allocator_i* alloc, size_t size, size_t alignment) {
    VALIDATE_AND_EXTRACT_ARENA(alloc);
    MD_ASSERT(MD_IS_POW2(alignment));
    return arena_alloc(arena, size, alignment);
}

// VM
#define VALIDATE_AND_EXTRACT_VM_ARENA(alloc) \
    MD_ASSERT(alloc); \
    MD_ASSERT(alloc->inst); \
    vm_arena_t* arena = (vm_arena_t*)alloc->inst; \
    MD_ASSERT(arena->magic == VM_MAGIC);
#define MIN_VM_POS (sizeof(vm_arena_t) + sizeof(md_allocator_i))

typedef struct vm_arena_t {
    void* base;   // Base adress of reserved memory space
    size_t size;  // Reservation size
    size_t pos;
    size_t commit_pos;
    size_t align;
    size_t retain;      // Committed memory kept when the position moves back (md_vm_arena_set_retain)
    uint64_t magic;
} vm_arena_t;

static inline void* vm_push(vm_arena_t* arena, size_t size, size_t alignment) {
    MD_ASSERT(MD_IS_POW2(alignment));

    void* mem = 0;
    alignment = MD_MAX(arena->align, alignment);

    size_t pos = arena->pos;
    size_t pos_address = (size_t)arena->base + pos;
    size_t alignment_size = MD_ALIGN_TO(pos_address, alignment) - pos_address;

    if (pos + alignment_size + size <= arena->size) {
        mem = (char*)arena->base + pos + alignment_size;
        size_t new_pos = pos + alignment_size + size;
        arena->pos = new_pos;

        if (new_pos > arena->commit_pos) {
            size_t commit_size = MD_ALIGN_TO(new_pos - arena->commit_pos, VM_COMMIT_SIZE);
            md_vm_commit((char*)arena->base + arena->commit_pos, commit_size);
            arena->commit_pos += commit_size;
        }
    } else {
        MD_LOG_ERROR("Arena: out of its reservation: %zu MB asked at %zu MB of %zu MB", size >> 20, pos >> 20, arena->size >> 20);
    }

    return mem;
}

// Gives back what is committed past keep (rounded up to a commit block)
static inline void vm_decommit_from(vm_arena_t* arena, size_t keep) {
    keep = MD_ALIGN_TO(keep, VM_COMMIT_SIZE);
    if (arena->commit_pos > keep) {
        md_vm_decommit((char*)arena->base + keep, arena->commit_pos - keep);
        arena->commit_pos = keep;
    }
}

// Moving back keeps what was committed (the next push of as much costs nothing), up to the arena's retain limit:
// what it grew to past that, and is no longer in use, goes back to the OS. Not a surplus smaller than
// VM_RELEASE_MIN: a scope opened and ended in a loop, within one which holds more than the limit, would give back
// and fault in its pages every time round.
#define VM_RELEASE_MIN MD_MEGABYTES(64)
static inline void vm_set_pos(vm_arena_t* arena, size_t pos) {
    MD_ASSERT(pos <= arena->pos);
    arena->pos = pos;
    const size_t keep = MD_MAX(pos, arena->retain);
    if (arena->commit_pos > keep && arena->commit_pos - keep >= VM_RELEASE_MIN) {
        vm_decommit_from(arena, keep);
    }
}

static inline void vm_pop(vm_arena_t* arena, size_t size) {
    // Ensure that the new position is not within the meta information of the allocator
    // That would be very bad...
    int64_t new_pos = (int64_t)arena->pos - (int64_t)size;
    MD_ASSERT(new_pos >= (int64_t)MIN_VM_POS);
    vm_set_pos(arena, (size_t)new_pos);
}

static inline bool vm_set_pos_forward(vm_arena_t* arena, size_t pos) {
    if (pos > arena->size) {
        return false;
    }

    if (pos > arena->commit_pos) {
        size_t commit_size = MD_ALIGN_TO(pos - arena->commit_pos, VM_COMMIT_SIZE);
        md_vm_commit((char*)arena->base + arena->commit_pos, commit_size);
        arena->commit_pos += commit_size;
    }

    arena->pos = pos;
    return true;
}

static void* vm_arena_realloc(struct md_allocator_o* inst, void* ptr, size_t old_size, size_t new_size, const char* file, size_t line) {
    (void)file;
    (void)line;
    vm_arena_t* arena = (vm_arena_t*)inst;
    MD_ASSERT(arena);
    MD_ASSERT(arena->magic == VM_MAGIC);

    if (new_size == 0) {
        if ((char*)arena->base + arena->pos == (char*)ptr + old_size) {
            size_t ptr_pos = (size_t)((char*)ptr - (char*)arena->base);
            MD_ASSERT(ptr_pos >= MIN_VM_POS && ptr_pos <= arena->pos);
            vm_set_pos(arena, ptr_pos);
        }
        return NULL;
    }

    if (old_size) {
        MD_ASSERT(ptr);
        if ((char*)arena->base + arena->pos == (char*)ptr + old_size) {
            size_t ptr_pos = (size_t)((char*)ptr - (char*)arena->base);
            size_t new_pos = ptr_pos + new_size;
            MD_ASSERT(ptr_pos >= MIN_VM_POS);
            MD_ASSERT(new_pos <= arena->size);
            return vm_set_pos_forward(arena, new_pos) ? ptr : NULL;
        }
        void* new_ptr = vm_push(arena, new_size, arena->align);
        if (new_ptr) {
            md_memcpy(new_ptr, ptr, MD_MIN(old_size, new_size));
        }
        return new_ptr;
    }

    return vm_push(arena, new_size, arena->align);
}

struct md_allocator_i* md_vm_arena_create(size_t reservation_size) {
    reservation_size = MD_ALIGN_TO(reservation_size, MD_MEGABYTES(1));
    void* base = md_vm_reserve(reservation_size);
    md_vm_commit(base, VM_COMMIT_SIZE);
    vm_arena_t* arena = base;
    arena->base = base;
    arena->size = reservation_size;
    arena->pos = MIN_VM_POS;
    arena->commit_pos = VM_COMMIT_SIZE;
    arena->align = DEFAULT_ALIGNMENT;
    arena->retain = MD_VM_ARENA_RETAIN_DEFAULT;
    arena->magic = VM_MAGIC;
    md_allocator_i* alloc = (md_allocator_i*)((char*)base + sizeof(vm_arena_t));
    alloc->inst = (md_allocator_o*)arena;
    alloc->realloc = vm_arena_realloc;

    return alloc;
}

void md_vm_arena_destroy(struct md_allocator_i* alloc) {
    VALIDATE_AND_EXTRACT_VM_ARENA(alloc)
    md_vm_release(arena->base, arena->size);
}

void* md_vm_arena_push_aligned(struct md_allocator_i* alloc, size_t size, size_t align) {
    VALIDATE_AND_EXTRACT_VM_ARENA(alloc)
    MD_ASSERT(MD_IS_POW2(align));

    void* mem = 0;
    align = MD_MAX(arena->align, align);

    size_t pos = arena->pos;
    size_t pos_address = (size_t)arena->base + pos;
    size_t alignment_size = MD_ALIGN_TO(pos_address, align) - pos_address;

    if (pos + alignment_size + size <= arena->size) {
        mem = (char*)arena->base + pos + alignment_size;
        size_t new_pos = pos + alignment_size + size;
        arena->pos = new_pos;

        if (new_pos > arena->commit_pos) {
            size_t commit_size = MD_ALIGN_TO(new_pos - arena->commit_pos, VM_COMMIT_SIZE);
            md_vm_commit((char*)arena->base + arena->commit_pos, commit_size);
            arena->commit_pos += commit_size;
        }
    }

    return mem;
}

void* md_vm_arena_push(struct md_allocator_i* alloc, size_t size) {
    VALIDATE_AND_EXTRACT_VM_ARENA(alloc)
    return vm_push(arena, size, arena->align);
}

void* md_vm_arena_push_zero(struct md_allocator_i* alloc, size_t size) {
    VALIDATE_AND_EXTRACT_VM_ARENA(alloc)
    void* mem = vm_push(arena, size, arena->align);
    if (mem) md_memset(mem, 0, size);
    return mem;
}

void md_vm_arena_pop(struct md_allocator_i* alloc, size_t size) {
    VALIDATE_AND_EXTRACT_VM_ARENA(alloc)
    vm_pop(arena, size);
}

void md_vm_arena_reset(struct md_allocator_i* alloc) {
    VALIDATE_AND_EXTRACT_VM_ARENA(alloc)
    vm_set_pos(arena, sizeof(vm_arena_t) + sizeof(md_allocator_i));
}

void md_vm_arena_set_pos_back(struct md_allocator_i* alloc, size_t pos) {
    VALIDATE_AND_EXTRACT_VM_ARENA(alloc)
    vm_set_pos(arena, pos);
}

size_t md_vm_arena_get_pos(struct md_allocator_i* alloc) {
    VALIDATE_AND_EXTRACT_VM_ARENA(alloc)
    return arena->pos;
}

void md_vm_arena_trim(struct md_allocator_i* alloc) {
    VALIDATE_AND_EXTRACT_VM_ARENA(alloc)
    vm_decommit_from(arena, arena->pos);
}

void md_vm_arena_set_retain(struct md_allocator_i* alloc, size_t bytes) {
    VALIDATE_AND_EXTRACT_VM_ARENA(alloc)
    arena->retain = bytes;
    if (arena->commit_pos > bytes) vm_decommit_from(arena, MD_MAX(arena->pos, bytes));
}

size_t md_vm_arena_committed(struct md_allocator_i* alloc) {
    VALIDATE_AND_EXTRACT_VM_ARENA(alloc)
    return arena->commit_pos;
}

md_vm_arena_temp_t md_vm_arena_temp_begin(struct md_allocator_i* alloc) {
    VALIDATE_AND_EXTRACT_VM_ARENA(alloc)
    return (md_vm_arena_temp_t) {alloc, arena->pos};
}

void md_vm_arena_temp_end(md_vm_arena_temp_t temp) {
    md_vm_arena_set_pos_back(temp.vm_arena, temp.pos);
}
