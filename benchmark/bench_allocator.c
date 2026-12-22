// md_benchmark allocator: the heap allocator (md_get_heap_allocator), small blocks allocated and freed one at a time.
// A run is 1000 rounds over 14 sizes.

#include "bench.h"

#include <core/md_allocator.h>

void bench_allocator(bench_t* b) {
    if (!bench_begin(b)) return;
    md_allocator_i* alloc = md_get_heap_allocator();
    static const uint32_t size[] = {16, 7238, 1, 2, 7, 3, 2, 4, 11, 12, 13, 14, 15, 17};
    while (bench_next(b, "heap alloc and free", 0)) {
        bench_start(b);
        for (int round = 0; round < 1000; ++round) {
            for (size_t i = 0; i < MD_COUNTOF(size); ++i) {
                void* mem = md_alloc(alloc, size[i]);
                bench_keep(mem);
                md_free(alloc, mem, size[i]);
            }
        }
        bench_stop(b);
    }
}
