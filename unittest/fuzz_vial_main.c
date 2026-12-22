// main() of fuzz_vial where the compiler brings no libFuzzer (MSVC, Apple's clang, GCC): random edits of the reference's
// examples, the golden inputs and the prelude, by the words of vial_fuzz.dict, one input after another. It takes
// libFuzzer's options of the same names:
//
//   fuzz_vial                     until it is stopped or an input breaks a promise
//   fuzz_vial -runs=10000         that many inputs
//   fuzz_vial -seed=7             another sequence of edits
//   fuzz_vial file.vial ...       these inputs, as they are
//
// Each input is written to fuzz_vial_input.vial before it is checked, so whatever ends the program, a crash or a stack
// overflow included, the input is there to be run again by name.

#include "vial_spec.h"

#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_common.h>
#include <core/md_file.h>
#include <core/md_parse.h>
#include <core/md_str.h>

#include <stdio.h>
#include <stdlib.h>

#define INPUT_FILE "fuzz_vial_input.vial"

int LLVMFuzzerTestOneInput(const uint8_t* data, size_t size);

typedef struct rng_t { uint64_t s; } rng_t;

static uint64_t rng_next(rng_t* r) {
    // xorshift64*
    r->s ^= r->s >> 12; r->s ^= r->s << 25; r->s ^= r->s >> 27;
    return r->s * 2685821657736338717ull;
}
static size_t rng_below(rng_t* r, size_t n) { return n ? (size_t)(rng_next(r) % n) : 0; }

// The quoted entries of a libFuzzer dictionary, with \\, \" and \xNN unescaped
static md_array(md_str_t) read_dict(md_str_t text, md_allocator_i* alloc) {
    md_array(md_str_t) words = NULL;
    md_str_t line;
    while (md_parse_next_line(&line, &text)) {
        line = md_str_trim(line);
        if (line.len < 2 || line.ptr[0] != '"' || line.ptr[line.len - 1] != '"') continue;
        char* w = md_alloc(alloc, line.len);
        size_t n = 0;
        for (size_t i = 1; i + 1 < line.len; ++i) {
            char c = line.ptr[i];
            if (c == '\\' && i + 2 < line.len) {
                const char e = line.ptr[++i];
                if (e == 'x' && i + 2 < line.len) {
                    char hex[3] = {line.ptr[i + 1], line.ptr[i + 2], 0};
                    c = (char)strtol(hex, NULL, 16);
                    i += 2;
                } else {
                    c = e;
                }
            }
            w[n++] = c;
        }
        md_array_push(words, ((md_str_t){w, n}), alloc);
    }
    return words;
}

typedef struct buf_t { char* ptr; size_t len; } buf_t;

static void insert(buf_t* b, size_t at, const char* src, size_t n, md_allocator_i* alloc) {
    char* p = md_alloc(alloc, b->len + n);
    md_memcpy(p, b->ptr, at);
    md_memcpy(p + at, src, n);
    md_memcpy(p + at + n, b->ptr + at, b->len - at);
    b->ptr = p;
    b->len += n;
}

static void mutate(buf_t* b, const md_str_t* seeds, const md_str_t* dict, rng_t* r, md_allocator_i* alloc) {
    const size_t num_ops = 1 + rng_below(r, 6);
    for (size_t k = 0; k < num_ops; ++k) {
        const size_t at = rng_below(r, b->len + 1);
        switch (rng_below(r, 8)) {
        case 0:   // a word of the dictionary
        case 1: {
            const md_str_t w = dict[rng_below(r, md_array_size(dict))];
            insert(b, at, w.ptr, w.len, alloc);
            break;
        }
        case 2:   // a random byte
            if (at < b->len) b->ptr[at] = (char)rng_next(r);
            break;
        case 3: { // a byte flipped
            if (at < b->len) b->ptr[at] ^= (char)(1u << rng_below(r, 8));
            break;
        }
        case 4: { // a range deleted
            const size_t n = rng_below(r, 16) + 1;
            const size_t end = at + n < b->len ? at + n : b->len;
            md_memmove(b->ptr + at, b->ptr + end, b->len - end);
            b->len -= end - at;
            break;
        }
        case 5: { // a range duplicated
            if (at >= b->len) break;
            const size_t n = rng_below(r, b->len - at < 64 ? b->len - at : 64) + 1;
            char tmp[64];
            md_memcpy(tmp, b->ptr + at, n);
            insert(b, at, tmp, n, alloc);
            break;
        }
        case 6: { // a piece of another seed
            const md_str_t s = seeds[rng_below(r, md_array_size(seeds))];
            if (s.len == 0) break;
            const size_t beg = rng_below(r, s.len);
            const size_t n = rng_below(r, s.len - beg < 128 ? s.len - beg : 128) + 1;
            insert(b, at, s.ptr + beg, n, alloc);
            break;
        }
        case 7: { // a line indented further, by spaces or a tab
            size_t ls = at;
            while (ls > 0 && b->ptr[ls - 1] != '\n') ls -= 1;
            if (rng_below(r, 4) == 0) insert(b, ls, "\t", 1, alloc);
            else insert(b, ls, "        ", 1 + rng_below(r, 8), alloc);
            break;
        }
        }
    }
}

static void check(md_str_t input) {
    md_file_t file = {0};
    if (md_file_open(&file, MD_STR_LIT(INPUT_FILE), MD_FILE_WRITE | MD_FILE_CREATE | MD_FILE_TRUNCATE)) {
        md_file_write(file, input.ptr, input.len);
        md_file_close(&file);
    }
    LLVMFuzzerTestOneInput((const uint8_t*)input.ptr, input.len);
}

int main(int argc, char** argv) {
    uint64_t runs = UINT64_MAX;
    rng_t rng = {0x5eed5eedull};
    md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));

    int num_files = 0;
    for (int i = 1; i < argc; ++i) {
        const md_str_t arg = md_str_from_cstr(argv[i]);
        if (md_str_begins_with(arg, MD_STR_LIT("-runs="))) { runs = strtoull(argv[i] + 6, NULL, 10); continue; }
        if (md_str_begins_with(arg, MD_STR_LIT("-seed="))) { rng.s = strtoull(argv[i] + 6, NULL, 10) | 1; continue; }
        const md_str_t text = md_load_textfile(arg, alloc);
        if (md_str_empty(text)) { fprintf(stderr, "could not read %s\n", argv[i]); return 1; }
        LLVMFuzzerTestOneInput((const uint8_t*)text.ptr, text.len);
        num_files += 1;
    }
    if (num_files) {
        printf("%d inputs, none broke a promise\n", num_files);
        return 0;
    }

    // The seeds: what the reference shows, the golden inputs and the prelude
    md_array(md_str_t) seeds = NULL;
    vial_spec_t spec = {0};
    vial_spec_read(&spec, md_load_textfile(MD_STR_LIT(MD_UNITTEST_SOURCE_DIR "/../docs/vial_reference.md"), alloc), alloc);
    for (size_t i = 0; i < md_array_size(spec.blocks); ++i) md_array_push(seeds, spec.blocks[i].src, alloc);
    const char* files[] = {
        MD_UNITTEST_SOURCE_DIR "/../src/vial/prelude.vial",
        MD_UNITTEST_SOURCE_DIR "/vial_golden/expressions.vial",
        MD_UNITTEST_SOURCE_DIR "/vial_golden/statements.vial",
        MD_UNITTEST_SOURCE_DIR "/vial_golden/refused.vial",
        MD_UNITTEST_SOURCE_DIR "/vial_golden/errors.vial",
    };
    for (size_t i = 0; i < MD_COUNTOF(files); ++i) md_array_push(seeds, md_load_textfile(md_str_from_cstr(files[i]), alloc), alloc);
    md_array(md_str_t) dict = read_dict(md_load_textfile(MD_STR_LIT(MD_UNITTEST_SOURCE_DIR "/vial_fuzz.dict"), alloc), alloc);
    for (size_t i = 0; i < md_array_size(seeds); ++i) {
        if (md_str_empty(seeds[i])) { fprintf(stderr, "seed %zu could not be read\n", i); return 1; }
        check(seeds[i]);
    }

    md_allocator_i* scratch = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    for (uint64_t n = 1; n <= runs; ++n) {
        const md_str_t s = seeds[rng_below(&rng, md_array_size(seeds))];
        buf_t b = {md_alloc(scratch, s.len + 1), s.len};
        md_memcpy(b.ptr, s.ptr, s.len);
        mutate(&b, seeds, dict, &rng, scratch);
        check((md_str_t){b.ptr, b.len});
        md_arena_allocator_reset(scratch);
        if (n % 1000 == 0) { printf("%llu inputs\n", (unsigned long long)n); fflush(stdout); }
    }
    printf("%llu inputs, none broke a promise\n", (unsigned long long)runs);
    remove(INPUT_FILE);
    md_arena_allocator_destroy(scratch);
    md_arena_allocator_destroy(alloc);
    return 0;
}
