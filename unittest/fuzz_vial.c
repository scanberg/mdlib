// The fuzzer of VIAL: the front end, the checker, evaluation and the editor's calls, against T. Every input must keep the
// promises of vial_fuzz_check.h; a broken one aborts. It is run by hand, not with the unit tests: what it finds is fixed
// and its input kept in test_vial_robust.c.
//
//   cmake -S . -B build_fuzz -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo -DMD_VIAL_FUZZ=ON
//   ninja -C build_fuzz fuzz_vial
//   build_fuzz/bin/fuzz_vial
//
// That runs until something breaks, on any compiler, by the edits of fuzz_vial_main.c. With clang (-DCMAKE_C_COMPILER=clang,
// not Apple's) it is libFuzzer that makes the inputs, guided by the code they reach, which finds more:
//
//   python3 unittest/vial_fuzz_seeds.py build_fuzz/vial_seeds && mkdir -p build_fuzz/vial_corpus
//   build_fuzz/bin/fuzz_vial -dict=unittest/vial_fuzz.dict -max_len=4096 -timeout=10 -max_total_time=3600 \
//       build_fuzz/vial_corpus build_fuzz/vial_seeds

#include "vial_fuzz_check.h"
#include "vial_test_systems.h"

#include <core/md_arena_allocator.h>
#include <core/md_common.h>

#include <stdio.h>
#include <stdlib.h>

int LLVMFuzzerTestOneInput(const uint8_t* data, size_t size) {
    // A copy of exactly size bytes on the heap, with no NUL after it, so ASan sees any read past the end
    char* buf = malloc(size ? size : 1);
    if (!buf) return 0;
    if (size) memcpy(buf, data, size);
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_KILOBYTES(256));
    const char* err = vial_fuzz_check((md_str_t){buf, size}, vial_test_system('T'), vial_test_state('T'), arena);
    if (err) {
        fprintf(stderr, "vial_fuzz_check: %s\n", err);
        abort();
    }
    md_arena_allocator_destroy(arena);
    free(buf);
    return 0;
}
