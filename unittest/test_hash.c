#include "utest.h"

#include <core/md_hash.h>
#include <core/md_allocator.h>

UTEST(hash, u32) {
    md_hashmap32_t map = {.allocator = md_get_heap_allocator() };
    
    for (uint32_t i = 0; i < 100; ++i) {
        md_hashmap_add(&map, i, i * 2);
    }

    for (uint32_t i = 0; i < 100; ++i) {
        uint32_t *val = md_hashmap_get(&map, i);
        EXPECT_TRUE(val);
        if (val) {
            EXPECT_EQ(2 * i, *val);
        }
    }
    md_hashmap_free(&map);
}


UTEST(hash, u64) {
    md_hashmap64_t map = {.allocator = md_get_heap_allocator() };

    for (uint64_t i = 0; i < 100; ++i) {
        md_hashmap_add(&map, i, i * 2);
    }

    for (uint64_t i = 0; i < 100; ++i) {
        uint64_t *val = md_hashmap_get(&map, i);
        EXPECT_TRUE(val);
        if (val) {
            EXPECT_EQ(2 * i, *val);
        }
    }
    md_hashmap_free(&map);
}

UTEST(hash, custom_type) {
    typedef struct {
        uint32_t a;
        uint32_t b;
    } value_t;

    typedef struct MD_HASHMAP_T(value_t) map_t;
    map_t map = {.allocator = md_get_heap_allocator() };

    for (uint64_t i = 0; i < 100; ++i) {
        value_t val = {1 * i, 2 * i};
        md_hashmap_add(&map, i, val);
    }

    for (uint64_t i = 0; i < 100; ++i) {
        value_t *val = md_hashmap_get(&map, i);
        EXPECT_TRUE(val);
        if (val) {
            EXPECT_EQ(1 * i, val->a);
            EXPECT_EQ(2 * i, val->b);
        }
    }
    md_hashmap_free(&map);
}

// Keys which all fall in one bucket (the hash is the key folded to 32 bits), in tables of up to 1024 of them
UTEST(hash, colliding_keys) {
    md_hashmap32_t map = {.allocator = md_get_heap_allocator() };
    for (uint32_t i = 0; i < 200; ++i) md_hashmap_add(&map, (uint64_t)i * 1024, i);
    EXPECT_EQ(200u, map.num_used);
    for (uint32_t i = 0; i < 200; ++i) {
        const uint32_t* val = md_hashmap_get(&map, (uint64_t)i * 1024);
        ASSERT_TRUE(val != NULL);
        EXPECT_EQ(i, *val);
        EXPECT_TRUE(md_hashmap_get(&map, (uint64_t)i * 1024 + 1) == NULL);
        EXPECT_TRUE(md_hashmap_get(&map, ((uint64_t)i + 200) * 1024) == NULL);
    }
    md_hashmap_free(&map);
}

// Every operation in random order against a plain array of what the map should hold
UTEST(hash, against_an_array) {
    enum { NUM_KEYS = 256 };
    static const uint64_t strides[] = {1, 64, 0x100000001ull};      // in order, colliding, and the two halves alike
    for (size_t s = 0; s < MD_COUNTOF(strides); ++s) {
        md_hashmap64_t map = {.allocator = md_get_heap_allocator() };
        EXPECT_TRUE(md_hashmap_get(&map, 0) == NULL);

        bool     has[NUM_KEYS] = {0};
        uint64_t val[NUM_KEYS] = {0};
        uint32_t rng = 7;
        for (int op = 0; op < 4000; ++op) {
            rng = rng * 1664525u + 1013904223u;
            const uint32_t k = (rng >> 8) % NUM_KEYS;
            const uint64_t key = k * strides[s];
            if ((rng >> 24) % 3) {
                md_hashmap_add(&map, key, rng);     // anew, or another value for one it has
                has[k] = true;
                val[k] = rng;
            } else {
                md_hashmap_remove(&map, key);
                has[k] = false;
            }
            if (op % 97) continue;
            for (uint32_t i = 0; i < NUM_KEYS; ++i) {
                const uint64_t* v = md_hashmap_get(&map, i * strides[s]);
                ASSERT_EQ(has[i], v != NULL);
                if (v) ASSERT_EQ(val[i], *v);
            }
        }

        // The keys are each in the table once
        size_t num = 0, expected = 0;
        for (uint32_t i = 0; i < map.num_buckets; ++i) num += md_hashmap_use_index(&map, i);
        for (uint32_t i = 0; i < NUM_KEYS; ++i) expected += has[i];
        EXPECT_EQ(expected, num);

        // A copy holds the same, and is its own
        md_hashmap64_t copy = {.allocator = md_get_heap_allocator() };
        md_hashmap_copy(&copy, &map);
        md_hashmap_clear(&map);
        for (uint32_t i = 0; i < NUM_KEYS; ++i) {
            EXPECT_TRUE(md_hashmap_get(&map, i * strides[s]) == NULL);
            const uint64_t* v = md_hashmap_get(&copy, i * strides[s]);
            ASSERT_EQ(has[i], v != NULL);
            if (v) EXPECT_EQ(val[i], *v);
        }
        md_hashmap_free(&map);
        md_hashmap_free(&copy);
    }
}
