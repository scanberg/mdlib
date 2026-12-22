// md_benchmark parse: what md_parse_f64 and md_parse_i64 cost per number, by the shape the number is written in, and what
// reading a file line by line costs (md_reader.h).
//
//   md_benchmark parse [--count n] [--seed n] [--only fixed,lines,..] [file ...]
//
// Each set is --count random numbers printed the way a format mdlib reads prints them, parsed one after another from
// one buffer, so the lengths and the digits vary as they do in a file and the branch predictor cannot learn the input.
// Each line is a set: best and median ns per number for mdlib's function and for the C library's (strtod, strtoll) on
// the same text, the numbers the two differ in by any bit (must be 0), and a hash of what mdlib's gave. The hash depends
// only on the input, so two builds with the same seed and count must print the same hashes: a change of md_parse that
// keeps them is one that keeps every value.

#include "bench.h"

#include <core/md_allocator.h>
#include <core/md_os.h>
#include <core/md_parse.h>
#include <core/md_reader.h>

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef enum {
    SET_FIXED3,     // "%.3f" in [-1000, 1000): pdb and gro coordinates
    SET_FIXED6,     // "%.6f" in [-100, 100): xyz, mol2, lammps data
    SET_PRMTOP,     // "%.8E" in [-1e3, 1e3] over many decades: amber prmtop and rst7 fields
    SET_CUBE,       // "%.5E" over many decades, about zero: cube file values
    SET_ROUNDTRIP,  // "%.17g" of an arbitrary double: what a JSON writer emits
    SET_INT,        // "%d": an integer field read as a float (csv, a count)
    SET_MIXED,      // all of the above, interleaved at random
    SET_I64,        // "%lld" of 1 to 15 digits, read as an integer: md_parse_i64, strtoll
    SET_COUNT
} set_kind_t;

static const char* set_name[SET_COUNT] = { "fixed %.3f", "fixed %.6f", "prmtop %.8E", "cube %.5E", "roundtrip %.17g", "int %d", "mixed", "integer %lld" };

static uint64_t rng_state;
static uint64_t rng_next(void) {
    // splitmix64
    uint64_t z = (rng_state += UINT64_C(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}
static double rng_unit(void) { return (double)(rng_next() >> 11) * (1.0 / 9007199254740992.0); }    // [0, 1)
static double rng_range(double lo, double hi) { return lo + (hi - lo) * rng_unit(); }

static int print_number(char* buf, size_t cap, set_kind_t kind) {
    switch (kind) {
    case SET_FIXED3:    return snprintf(buf, cap, "%.3f", rng_range(-1000.0, 1000.0));
    case SET_FIXED6:    return snprintf(buf, cap, "%.6f", rng_range(-100.0, 100.0));
    case SET_PRMTOP:    return snprintf(buf, cap, "%.8E", rng_range(-1.0, 1.0) * pow(10.0, floor(rng_range(-6.0, 4.0))));
    case SET_CUBE:      return snprintf(buf, cap, "%.5E", rng_range(-1.0, 1.0) * pow(10.0, floor(rng_range(-12.0, 1.0))));
    case SET_ROUNDTRIP: return snprintf(buf, cap, "%.17g", rng_range(-1.0, 1.0) * pow(10.0, floor(rng_range(-20.0, 20.0))));
    case SET_INT:       return snprintf(buf, cap, "%d", (int)rng_range(-100000.0, 100000.0));
    case SET_I64:       return snprintf(buf, cap, "%lld", (long long)(rng_range(-1.0, 1.0) * pow(10.0, floor(rng_range(1.0, 16.0)))));
    default:            return print_number(buf, cap, (set_kind_t)(rng_next() % SET_MIXED));
    }
}

typedef struct {
    char*     text;     // the numbers, each terminated by a NUL so that the C library can read the same bytes
    md_str_t* tok;      // views of them, without the NUL
    size_t    count;
} number_set_t;

#define STRIDE 32

static void set_init(number_set_t* set, set_kind_t kind, size_t count) {
    set->text  = md_alloc(md_get_heap_allocator(), count * STRIDE);
    set->tok   = md_alloc(md_get_heap_allocator(), count * sizeof(md_str_t));
    set->count = count;
    char* c = set->text;
    for (size_t i = 0; i < count; ++i) {
        const int n = print_number(c, STRIDE, kind);
        set->tok[i] = (md_str_t){ c, (size_t)n };
        c += n + 1;
    }
}

static void set_free(number_set_t* set) {
    md_free(md_get_heap_allocator(), set->text, set->count * STRIDE);
    md_free(md_get_heap_allocator(), set->tok, set->count * sizeof(md_str_t));
}

typedef union {
    double   f64;
    int64_t  i64;
    uint64_t bits;
} value_t;

static double pass_mdlib(const number_set_t* set, bool integers, value_t* out) {
    const md_tick_t t0 = md_tick_now();
    if (integers) for (size_t i = 0; i < set->count; ++i) md_parse_i64(&out[i].i64, set->tok[i]);
    else          for (size_t i = 0; i < set->count; ++i) md_parse_f64(&out[i].f64, set->tok[i]);
    return bench_ms_since(t0);
}

static double pass_libc(const number_set_t* set, bool integers, value_t* out) {
    const md_tick_t t0 = md_tick_now();
    if (integers) for (size_t i = 0; i < set->count; ++i) out[i].i64 = strtoll(set->tok[i].ptr, NULL, 10);
    else          for (size_t i = 0; i < set->count; ++i) out[i].f64 = strtod(set->tok[i].ptr, NULL);
    return bench_ms_since(t0);
}

static void run_numbers(bench_t* b, size_t count, uint64_t seed) {
    md_allocator_i* heap = md_get_heap_allocator();
    value_t* a = md_alloc(heap, count * sizeof(value_t));
    value_t* c = md_alloc(heap, count * sizeof(value_t));
    const double ns = 1.0e6 / (double)count;    // per number, of a pass in ms
    bool heading = false;
    for (int k = 0; k < SET_COUNT; ++k) {
        if (!bench_want(b, set_name[k])) continue;
        if (!heading) {
            printf("%zu numbers per set, %d passes, seed %llu; ns per number\n", count, b->reps, (unsigned long long)seed);
            printf("%-16s %10s %10s   %10s %10s   %8s   %s\n", "set", "mdlib best", "median", "libc best", "median", "differ", "hash");
            heading = true;
        }
        const bool integers = k == SET_I64;
        rng_state = seed * 1000 + (uint64_t)k;
        number_set_t set;
        set_init(&set, (set_kind_t)k, count);

        bench_times_t mdlib = {0}, libc = {0};
        for (int r = -1; r < b->reps; ++r) {
            const double tm = pass_mdlib(&set, integers, a);
            const double tc = pass_libc(&set, integers, c);
            if (r < 0) continue;
            bench_add(b, &mdlib, tm);
            bench_add(b, &libc, tc);
        }

        size_t differ = 0;
        uint64_t hash = UINT64_C(14695981039346656037);     // over whole values, not bytes
        for (size_t i = 0; i < count; ++i) {
            differ += a[i].bits != c[i].bits;
            hash = (hash ^ a[i].bits) * UINT64_C(1099511628211);
        }
        printf("%-16s %10.2f %10.2f   %10.2f %10.2f   %8zu   %016llx\n", set_name[k], ns * bench_best(&mdlib), ns * bench_median(&mdlib),
               ns * bench_best(&libc), ns * bench_median(&libc), differ, (unsigned long long)hash);
        if (differ) bench_error(b, "%s: %zu numbers are not what the C library reads", set_name[k], differ);
        set_free(&set);
    }
    if (heading) printf("\n");
    md_free(heap, a, count * sizeof(value_t));
    md_free(heap, c, count * sizeof(value_t));
}

// The search for the line ends of a file, through a reader of its own buffer
static void run_lines(bench_t* b, const bench_file_t* f) {
    md_file_reader_t fr;
    if (!md_file_reader_open(&fr, f->path, MD_MEGABYTES(1), md_get_heap_allocator())) {
        bench_error(b, "%s: could not be opened", f->name);
        return;
    }
    printf("%s\n", f->name);
    while (bench_next(b, "lines", md_reader_size(&fr.r))) {
        size_t num_lines = 0;
        md_str_t line;
        bench_start(b);
        md_reader_rewind(&fr.r);
        while (md_reader_extract_line(&fr.r, &line)) ++num_lines;
        bench_stop(b);
        bench_keep(&num_lines);
    }
    md_file_reader_close(&fr);
}

void bench_parse(bench_t* b) {
    static const char* defaults[] = { "centered.gro" };
    const int count = bench_opt_int(b, "--count", 1000000, "numbers in each set");
    const int seed  = bench_opt_int(b, "--seed",  1,       "of the generator the numbers are drawn from");
    bench_opt_files(b, "", defaults, MD_COUNTOF(defaults));
    if (!bench_begin(b)) return;
    run_numbers(b, (size_t)MD_MAX(count, 1), (uint64_t)seed);
    for (int i = 0; i < b->num_files && bench_want(b, "lines"); ++i) run_lines(b, &b->files[i]);
}
