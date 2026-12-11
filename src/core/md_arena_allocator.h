#pragma once

#include <stddef.h>

struct md_allocator_i;

#define MD_ARENA_ALLOCATOR_DEFAULT_PAGE_SIZE (64*1024)

typedef struct md_vm_arena_temp_t {
    struct md_allocator_i* vm_arena;
    size_t pos;
} md_vm_arena_temp_t;

#ifdef __cplusplus
extern "C" {
#endif

// This is a simple allocator which does not free any memory until reset or destroy is called, and then all memory is freed at once.
// Internally it allocates memory in pages from a backing allocator to keep up with the demand. All pages are freed upon reset or destroy.
// This composes nicely with other allocators as it uses them as backing allocators

struct md_allocator_i* md_arena_allocator_create(struct md_allocator_i* backing, size_t page_size);
void md_arena_allocator_destroy(struct md_allocator_i* arena);

void* md_arena_allocator_push(struct md_allocator_i* arena, size_t size);
void* md_arena_allocator_push_zero(struct md_allocator_i* arena, size_t size);
void* md_arena_allocator_push_aligned(struct md_allocator_i* arena, size_t size, size_t alignment);

void md_arena_allocator_reset(struct md_allocator_i* arena);

// What the arena holds of its backing: its pages and its large blocks, in bytes, and of the pages what was pushed
// into them (the rest: what was freed in them, and their unused ends). A diagnostic of where memory goes.
size_t md_arena_allocator_held(const struct md_allocator_i* arena, size_t* out_page_used);

// Calls fn with the memory and size of each of the arena's large blocks (those over half a page, each a backing
// allocation of its own), most recent first. A diagnostic of where memory goes.
void md_arena_allocator_each_block(const struct md_allocator_i* arena, void (*fn)(const void* ptr, size_t size, void* user), void* user);

// Get the backing allocator for the arena
struct md_allocator_i* md_arena_allocator_backing(struct md_allocator_i* arena);

// The backing allocator of alloc where it is an arena of md_arena_allocator_create, else NULL: what its memory comes
// from, which a temporary scope avoids as it avoids alloc (md_temp_begin_avoid)
struct md_allocator_i* md_arena_allocator_backing_of(const struct md_allocator_i* alloc);



// Specialized arena allocator which uses resorts to the os virtual memory allocator
// Should be prefered whenever possible over the very generic version above

struct md_allocator_i* md_vm_arena_create(size_t reservation_size);
void md_vm_arena_destroy(struct md_allocator_i* vm_arena);

//void md_vm_arena_init(md_vm_arena_t* vm_arena, size_t reservation_size);
//void md_vm_arena_free(md_vm_arena_t* vm_arena);

void* md_vm_arena_push(struct md_allocator_i* vm_arena, size_t size);
void* md_vm_arena_push_zero(struct md_allocator_i* vm_arena, size_t size);
void* md_vm_arena_push_aligned(struct md_allocator_i* vm_arena, size_t size, size_t align);
void  md_vm_arena_pop(struct md_allocator_i* vm_arena, size_t size);

void  md_vm_arena_reset(struct md_allocator_i* vm_arena);

void   md_vm_arena_set_pos_back(struct md_allocator_i* vm_arena, size_t pos);
size_t md_vm_arena_get_pos(struct md_allocator_i* vm_arena);

// Gives the memory above the current position back to the OS. Popping keeps it committed (the next push of
// as much costs nothing), which an arena that once held a lot and is not about to again pays for in memory.
void   md_vm_arena_trim(struct md_allocator_i* vm_arena);

// The RETAIN LIMIT: what an arena keeps committed above its position when the position moves back (a pop, a reset, a
// temporary scope ended). Up to it, what was committed stays, and the next push of as much costs no page faults; past
// it, what is not in use goes back to the OS then and there. Arenas below it behave as if there were none. An arena
// starts with MD_VM_ARENA_RETAIN_DEFAULT; SIZE_MAX keeps everything (only md_vm_arena_trim gives back), 0 keeps nothing.
// Lowering it gives back at once what is committed past it and not in use.
#ifndef MD_VM_ARENA_RETAIN_DEFAULT
#define MD_VM_ARENA_RETAIN_DEFAULT ((size_t)256 << 20)
#endif
void   md_vm_arena_set_retain(struct md_allocator_i* vm_arena, size_t bytes);

// What the arena has committed: in use, and kept
size_t md_vm_arena_committed(struct md_allocator_i* vm_arena);

// Convenience functions for storing the position upon begin and resetting to that position upon end
md_vm_arena_temp_t md_vm_arena_temp_begin(struct md_allocator_i* vm_arena);
void md_vm_arena_temp_end(md_vm_arena_temp_t temp);

#define md_vm_arena_push_array(arena, type, count) ((type*)md_vm_arena_push(arena, sizeof(type) * count));
#define md_vm_arena_push_zero_array(arena, type, count) ((type*)md_vm_arena_push_zero(arena, sizeof(type) * count));

#ifdef __cplusplus
}
#endif
