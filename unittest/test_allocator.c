#include "utest.h"
#include <string.h>

#include <core/md_allocator.h>
#include <core/md_array.h>
#include <core/md_arena_allocator.h>
#include <core/md_os.h>

#define COMMON_ALLOCATOR_TEST_BODY \
    void* mem = 0; \
    mem = md_alloc(alloc, 16); \
    EXPECT_NE(mem, NULL); \
    md_free(alloc, mem, 16); \
    \
    int64_t* arr = NULL; \
    for (int64_t i = 0; i < 1000; ++i) { \
        md_array_push(arr, i, alloc); \
        md_array_push(arr, i, alloc); \
        md_array_pop(arr); \
    } \
    \
    for (int64_t i = 0; i < 1000; ++i) { \
        ASSERT_EQ(arr[i], i); \
    } \
    md_array_free(arr, alloc); \
    \
    uint32_t size[] = {16, MD_KILOBYTES(1), 1, 2, 7, 3, 2, 4, 11, 12, 13, 14, MD_KILOBYTES(2), 17, 1, 2, 256, 1, 16, 7, 2, MD_KILOBYTES(3), 23, 24, 25, 26, 27, 1, 29, 30, 4, 8}; \
    for (int64_t i = 0; i < MD_COUNTOF(size); ++i) { \
        uint64_t expected_alignment = size[i] > 2 ? 16 : size[i]; \
        mem = md_alloc(alloc, size[i]); \
        EXPECT_EQ((uint64_t)mem % expected_alignment, 0ULL); \
        md_free(alloc, mem, size[i]); \
    }

typedef struct block_t { uint8_t* ptr; size_t size; uint8_t fill; } block_t;

static bool block_is_intact(const block_t* b, size_t size) {
    for (size_t i = 0; i < size; ++i) if (b->ptr[i] != b->fill) return false;
    return true;
}

// Blocks which live at the same time, each filled with a value of its own: allocated, grown, shrunk and freed in between,
// none writes into another, and a block that is resized keeps what fits
static void check_live_blocks(int* utest_result, md_allocator_i* alloc) {
    enum { NUM = 300 };
    block_t blocks[NUM];
    uint32_t rng = 1;
    for (int i = 0; i < NUM; ++i) {
        rng = rng * 1664525u + 1013904223u;
        blocks[i] = (block_t){ .size = (rng >> 16) % 700 + 1, .fill = (uint8_t)(i + 1) };
        blocks[i].ptr = md_alloc(alloc, blocks[i].size);
        ASSERT_TRUE(blocks[i].ptr != NULL);
        if (blocks[i].size > 2) EXPECT_EQ(0u, (uintptr_t)blocks[i].ptr % 16);
        md_memset(blocks[i].ptr, blocks[i].fill, blocks[i].size);
    }
    for (int round = 0; round < 1000; ++round) {
        rng = rng * 1664525u + 1013904223u;
        block_t* b = &blocks[(rng >> 8) % NUM];
        const size_t size = (rng >> 20) % 1400 + 1;
        ASSERT_TRUE(block_is_intact(b, b->size));
        if (round % 4 == 0) {
            md_free(alloc, b->ptr, b->size);
            b->ptr = md_alloc(alloc, size);
            ASSERT_TRUE(b->ptr != NULL);
        } else {
            b->ptr = md_realloc(alloc, b->ptr, b->size, size);
            ASSERT_TRUE(b->ptr != NULL);
            ASSERT_TRUE(block_is_intact(b, MD_MIN(b->size, size)));
        }
        b->size = size;
        md_memset(b->ptr, b->fill, b->size);
    }
    for (int i = 0; i < NUM; ++i) ASSERT_TRUE(block_is_intact(&blocks[i], blocks[i].size));
    for (int i = 0; i < NUM; ++i) md_free(alloc, blocks[i].ptr, blocks[i].size);
}

// COMMON TESTS
UTEST(allocator, default) {
    md_allocator_i* alloc = md_get_heap_allocator();
    COMMON_ALLOCATOR_TEST_BODY
    check_live_blocks(utest_result, alloc);
}

UTEST(allocator, default_temp) {
    md_temp_scope_t temp = md_temp_begin();
    md_allocator_i* alloc = md_temp_allocator(temp);
    COMMON_ALLOCATOR_TEST_BODY
    check_live_blocks(utest_result, alloc);
    md_temp_end(temp);
}

// A mark of a scope: what came after it goes, what came before stays, and the scope goes on (and is ended as usual)
UTEST(allocator, temp_mark) {
    md_temp_scope_t temp = md_temp_begin();
    int* kept = md_temp_alloc_array(temp, int, 16);
    for (int i = 0; i < 16; ++i) kept[i] = i;
    const md_temp_mark_t mark = md_temp_mark(temp);
    char* scratch = md_temp_alloc(temp, 4096);
    memset(scratch, 0xAB, 4096);
    md_temp_reset(temp, mark);
    // The scratch's memory is handed out again, from the mark
    char* again = md_temp_alloc(temp, 4096);
    EXPECT_EQ((void*)scratch, (void*)again);
    for (int i = 0; i < 16; ++i) EXPECT_EQ(i, kept[i]);
    // A reset to the same mark twice, or to a mark at the top, changes nothing
    md_temp_reset(temp, mark);
    md_temp_reset(temp, md_temp_mark(temp));
    EXPECT_EQ((void*)again, md_temp_alloc(temp, 16));
    md_temp_end(temp);
}

UTEST(allocator, arena) {
    md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_ARENA_ALLOCATOR_DEFAULT_PAGE_SIZE);
    COMMON_ALLOCATOR_TEST_BODY
    check_live_blocks(utest_result, alloc);
    md_arena_allocator_destroy(alloc);
}

UTEST(allocator, arena_extended) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_ARENA_ALLOCATOR_DEFAULT_PAGE_SIZE);

    for (int j = 0; j < 1000; ++j) {
        EXPECT_EQ((uint64_t)md_alloc(arena, 16) % 16, 0ULL); // Expect to be aligned to 16 bytes
        EXPECT_EQ((uint64_t)md_alloc(arena, 4)  % 16, 0ULL); // Expect to be aligned to 16 bytes
        EXPECT_EQ((uint64_t)md_alloc(arena, 4)  % 16, 0ULL); // Expect to be aligned to 16 bytes
        EXPECT_EQ((uint64_t)md_alloc(arena, 4)  % 16, 0ULL); // Expect to be aligned to 16 bytes
        EXPECT_EQ((uint64_t)md_alloc(arena, 4)  % 16, 0ULL); // Expect to be aligned to 16 bytes
        EXPECT_EQ((uint64_t)md_alloc(arena, 4)  % 16, 0ULL); // Expect to be aligned to 16 bytes
        EXPECT_EQ((uint64_t)md_alloc(arena, 1)  % 1,  0ULL); // Expect to be aligned to 1 byte
        EXPECT_EQ((uint64_t)md_alloc(arena, 1)  % 1,  0ULL); // Expect to be aligned to 1 byte
        EXPECT_EQ((uint64_t)md_alloc(arena, 1)  % 1,  0ULL); // Expect to be aligned to 1 byte
        EXPECT_EQ((uint64_t)md_alloc(arena, 1)  % 1,  0ULL); // Expect to be aligned to 1 byte
        EXPECT_EQ((uint64_t)md_alloc(arena, 1)  % 1,  0ULL); // Expect to be aligned to 1 byte
        EXPECT_EQ((uint64_t)md_alloc(arena, 2)  % 2,  0ULL); // Expect to be aligned to 2 bytes
        EXPECT_EQ((uint64_t)md_alloc(arena, 1)  % 1,  0ULL); // Expect to be aligned to 1 byte
        EXPECT_EQ((uint64_t)md_alloc(arena, 2)  % 2,  0ULL); // Expect to be aligned to 2 bytes
        EXPECT_EQ((uint64_t)md_alloc(arena, 4)  % 16, 0ULL); // Expect to be aligned to 16 bytes

        EXPECT_NE(md_alloc(arena, 9000), NULL); // Exceeds page size, should still be good

        // Make sure we get some internal pages going.
        for (int i = 0; i < 20; ++i) {
            EXPECT_EQ((uint64_t)md_alloc(arena, 1024) % 16, 0ULL);
        }

        md_arena_allocator_reset(arena);
    }

    md_arena_allocator_destroy(arena);
}

UTEST(allocator, arena_shrink_not_last) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_ARENA_ALLOCATOR_DEFAULT_PAGE_SIZE);

    uint8_t* a = md_alloc(arena, 64);
    ASSERT_NE(a, NULL);
    for (int i = 0; i < 64; ++i) a[i] = (uint8_t)i;

    uint8_t* b = md_alloc(arena, 64);
    ASSERT_NE(b, NULL);
    md_memset(b, 0xCD, 64);

    // a is no longer the last allocation: it is shrunk where it is, keeping what fits
    uint8_t* a_shrunk = md_realloc(arena, a, 64, 16);
    EXPECT_EQ(a, a_shrunk);
    for (int i = 0; i < 16; ++i) EXPECT_EQ((uint8_t)i, a_shrunk[i]);

    // Grown again it moves, carrying the 16 bytes it has
    uint8_t* a_grown = md_realloc(arena, a_shrunk, 16, 128);
    ASSERT_NE(a_grown, NULL);
    for (int i = 0; i < 16; ++i) EXPECT_EQ((uint8_t)i, a_grown[i]);

    for (int i = 0; i < 64; ++i) EXPECT_EQ(0xCD, b[i]);

    md_arena_allocator_destroy(arena);
}

UTEST(allocator, vm_arena) {
    md_allocator_i* arena = md_vm_arena_create(MD_GIGABYTES(4));
    ASSERT_TRUE(arena);

    uint8_t* end = NULL;
    for (uint32_t i = 0; i < 1000; ++i) {
        size_t size = rand() % 63 + 1;
        uint8_t* mem = md_vm_arena_push(arena, size);
        ASSERT_TRUE(mem != NULL);
        EXPECT_GE(mem, end);    // Past the one before
        end = mem + size;
        md_memset(mem, 0, size);   // Important to touch memory in order to validate that it is writable
    }

    md_vm_arena_reset(arena);

    uint8_t* first = NULL;
    for (uint32_t i = 0; i < 1000; ++i) {
        size_t size = rand() % 127 + 1;
        uint8_t* mem = md_vm_arena_push_aligned(arena, size, 32);
        EXPECT_EQ(0u, (uintptr_t)mem % 32);
        if (!first) first = mem;
        EXPECT_LE(mem, first + 32 * 1000);  // Popped again each time, so the arena does not grow by the sizes
        md_memset(mem, 0, size); // Important to touch memory in order to validate that it is writable
        md_vm_arena_pop(arena, size);
    }

    md_vm_arena_destroy(arena);
}

// Trimmed, what was above the position is given back but for the commit granule (1 MB) the position is in;
// what is below stays as it was, and the arena is usable as before
UTEST(allocator, vm_arena_trim) {
    md_allocator_i* arena = md_vm_arena_create(MD_GIGABYTES(4));
    ASSERT_TRUE(arena);
    uint8_t* keep = (uint8_t*)md_vm_arena_push(arena, 1000);
    md_memset(keep, 0x5a, 1000);
    const size_t big = MD_MEGABYTES(8) + 12345;
    uint8_t* mem = (uint8_t*)md_vm_arena_push(arena, big);
    md_memset(mem, 0xab, big);
    md_vm_arena_pop(arena, big);
    md_vm_arena_trim(arena);
    md_vm_arena_trim(arena);    // nothing more to give back
    for (size_t i = 0; i < 1000; ++i) ASSERT_EQ(keep[i], 0x5a);
    uint8_t* again = (uint8_t*)md_vm_arena_push(arena, big);
    ASSERT_EQ(again, mem);
    md_memset(again, 0xcd, big);   // writable again
    md_vm_arena_destroy(arena);
}

UTEST(allocator, temp_trim) {
    md_temp_scope_t outer = md_temp_begin();
    uint32_t* kept = md_temp_alloc_array(outer, uint32_t, 16);
    for (uint32_t i = 0; i < 16; ++i) kept[i] = i;
    {
        md_temp_scope_t inner = md_temp_begin();
        uint8_t* big = (uint8_t*)md_temp_alloc(inner, MD_MEGABYTES(16));
        md_memset(big, 0xff, MD_MEGABYTES(16));
        md_temp_end(inner);
    }
    md_temp_trim();     // within a scope: what the scope holds stays
    for (uint32_t i = 0; i < 16; ++i) ASSERT_EQ(kept[i], i);
    uint8_t* big = (uint8_t*)md_temp_alloc(outer, MD_MEGABYTES(16));
    md_memset(big, 0, MD_MEGABYTES(16));
    md_temp_end(outer);
    md_temp_trim();
}

// The retain limit: popped below it, what was committed stays; past it, a surplus of 64 MB or more not in use goes back
// at once, a smaller one stays (no faulting in and out of a scope opened in a loop)
UTEST(allocator, vm_arena_retain) {
    md_allocator_i* arena = md_vm_arena_create(MD_GIGABYTES(4));
    ASSERT_TRUE(arena);
    md_vm_arena_set_retain(arena, MD_MEGABYTES(16));
    const size_t base = md_vm_arena_committed(arena);

    uint8_t* small = (uint8_t*)md_vm_arena_push(arena, MD_MEGABYTES(8));
    md_memset(small, 1, MD_MEGABYTES(8));
    md_vm_arena_pop(arena, MD_MEGABYTES(8));
    EXPECT_GE(md_vm_arena_committed(arena), base + MD_MEGABYTES(8));     // under the limit: kept

    uint8_t* big = (uint8_t*)md_vm_arena_push(arena, MD_MEGABYTES(100));
    md_memset(big, 2, MD_MEGABYTES(100));
    md_vm_arena_pop(arena, MD_MEGABYTES(100));
    EXPECT_LE(md_vm_arena_committed(arena), (size_t)MD_MEGABYTES(17));   // past it: down to the limit

    uint8_t* keep = (uint8_t*)md_vm_arena_push(arena, MD_MEGABYTES(40));
    md_memset(keep, 3, MD_MEGABYTES(40));
    uint8_t* top = (uint8_t*)md_vm_arena_push(arena, MD_MEGABYTES(20));
    md_memset(top, 4, MD_MEGABYTES(20));
    const size_t before = md_vm_arena_committed(arena);
    md_vm_arena_pop(arena, MD_MEGABYTES(20));
    EXPECT_EQ(md_vm_arena_committed(arena), before);                     // a surplus under 64 MB: kept
    for (size_t i = 0; i < MD_MEGABYTES(40); i += 4096) ASSERT_EQ(keep[i], 3);

    md_vm_arena_set_retain(arena, 0);                                     // lowered: given back at once, above what is in use
    EXPECT_LE(md_vm_arena_committed(arena), md_vm_arena_get_pos(arena) + MD_MEGABYTES(1));
    for (size_t i = 0; i < MD_MEGABYTES(40); i += 4096) ASSERT_EQ(keep[i], 3);
    md_vm_arena_destroy(arena);
}

// Asked of every thread: one which ends a scope afterwards trims there, keeping what its open scopes hold
static void temp_trim_all_worker(void* arg) {
    int* ok = (int*)arg;
    md_temp_scope_t outer = md_temp_begin();
    uint8_t* kept = (uint8_t*)md_temp_alloc(outer, 4096);
    md_memset(kept, 7, 4096);
    {
        md_temp_scope_t inner = md_temp_begin();
        md_memset(md_temp_alloc(inner, MD_MEGABYTES(32)), 1, MD_MEGABYTES(32));
        md_temp_end(inner);
    }
    md_temp_trim_all();                      // this thread now; another at its next md_temp_end
    md_temp_scope_t s = md_temp_begin();
    md_temp_end(s);
    *ok = kept[0] == 7 && kept[4095] == 7;
    md_temp_end(outer);
}

UTEST(allocator, temp_trim_all) {
    int ok = 0;
    md_thread_t* t = md_thread_create(temp_trim_all_worker, &ok);
    ASSERT_TRUE(t);
    md_thread_join(t);
    EXPECT_TRUE(ok);
    md_temp_trim_all();
    md_temp_scope_t s = md_temp_begin();     // the main thread answers at its next scope end as well
    md_temp_end(s);
}

UTEST(allocator, page_generic) {
    md_allocator_i* alloc = md_get_page_allocator();
    ASSERT_TRUE(alloc);
    COMMON_ALLOCATOR_TEST_BODY
    check_live_blocks(utest_result, alloc);
}

// An arena over the page allocator: its pages mappings of their own, unmapped when it is reset or destroyed; a block
// grown within its pages stays where it is, one past them moves with its contents
UTEST(allocator, page_arena) {
    md_allocator_i* page = md_get_page_allocator();
    uint8_t* a = (uint8_t*)md_alloc(page, 1000);
    ASSERT_TRUE(a);
    md_memset(a, 0x11, 1000);
    uint8_t* b = (uint8_t*)md_realloc(page, a, 1000, 2000);
    EXPECT_EQ(a, b);
    uint8_t* c = (uint8_t*)md_realloc(page, b, 2000, MD_MEGABYTES(3));
    ASSERT_TRUE(c);
    for (size_t i = 0; i < 1000; ++i) ASSERT_EQ(c[i], 0x11);
    md_free(page, c, MD_MEGABYTES(3));

    md_allocator_i* arena = md_arena_allocator_create(page, MD_MEGABYTES(1));
    for (int i = 0; i < 8; ++i) md_memset(md_arena_allocator_push(arena, MD_MEGABYTES(2)), i, MD_MEGABYTES(2));
    md_arena_allocator_reset(arena);
    md_memset(md_arena_allocator_push(arena, 100), 1, 100);
    md_arena_allocator_destroy(arena);
}

UTEST(allocator, vm_arena_generic) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(4));
    ASSERT_TRUE(alloc);
    COMMON_ALLOCATOR_TEST_BODY
    check_live_blocks(utest_result, alloc);
    md_vm_arena_destroy(alloc);
}

UTEST(allocator, temp) {
    md_temp_scope_t temp = md_temp_begin();
    uint8_t* end = NULL;

    for (uint32_t i = 0; i < 100000; ++i) {
        uint32_t size = i % 20 + 1;
        uint8_t* mem = md_temp_alloc(temp, size);
        ASSERT_TRUE(mem != NULL);
        ASSERT_GE(mem, end);    // Past the one before
        end = mem + size;
    }

    for (uint32_t i = 0; i < 1000; ++i) {
        uint8_t* mem = md_temp_alloc_aligned(temp, sizeof(uint64_t), 32);
        ASSERT_EQ(0u, (uintptr_t)mem % 32);
        ASSERT_GE(mem, end);
        end = mem + sizeof(uint64_t);
    }

    md_temp_end(temp);
}

UTEST(allocator, temp_scope) {
    md_temp_scope_t outer = md_temp_begin();
    md_allocator_i* outer_alloc = md_temp_allocator(outer);

    uint64_t* outer_data = md_temp_alloc_zero_array(outer, uint64_t, 4);
    outer_data[0] = 0x1234;

    md_allocator_i* conflicts[] = { outer_alloc };
    md_temp_scope_t inner = md_temp_begin_avoid(outer_alloc);
    EXPECT_NE(md_temp_allocator(inner), outer_alloc);

    void* aligned = md_temp_alloc_aligned(inner, 64, 64);
    EXPECT_EQ((uint64_t)aligned % 64, 0ULL);

    uint32_t* zero_data = md_temp_alloc_zero_array(inner, uint32_t, 8);
    for (size_t i = 0; i < 8; ++i) {
        EXPECT_EQ(zero_data[i], 0U);
    }

    md_temp_end(inner);

    EXPECT_EQ(outer_data[0], 0x1234ULL);

    md_temp_end(outer);
}
