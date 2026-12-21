// Inputs no one writes by hand, against what VIAL's front end promises for any text (vial_fuzz_check.h): the extremes,
// and what the fuzzer found, kept so that it stays fixed. The fuzzer itself is a program of its own, fuzz_vial.c.

#include "utest.h"

#include <core/md_arena_allocator.h>
#include <core/md_common.h>
#include <core/md_str.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if !defined(_WIN32)
#include <pthread.h>
#endif

#include "vial_fuzz_check.h"
#include "vial_test_systems.h"

// Checks one input from an exact-size heap copy, so a read past its end is a sanitizer error, not a NUL
static const char* check_copy(const char* ptr, size_t len, md_allocator_i* scratch) {
    char* copy = malloc(len ? len : 1);
    if (len) memcpy(copy, ptr, len);
    const char* err = vial_fuzz_check((md_str_t){copy, len}, vial_test_system('T'), vial_test_state('T'), scratch);
    free(copy);
    return err;
}

// Text no one writes by hand: deep nesting, long chains, many errors. Each must be reported (E0104 where it nests
// too deep) and stay within the stack and time a script gets: compiled on a thread of 1 MB of stack, what Windows gives
// its main thread, so a stage that recurses too deep fails here on every platform and not on Windows alone.
typedef struct { const char* name; const char* head; const char* unit; const char* tail; int count; bool deep; char close; } extreme_t;
static const extreme_t extremes[] = {
    {"parens",          "x = ",  "(",              "",        5000, true},
    {"parens closed",   "x = ",  "(",              "1",       5000, true, ')'},
    {"lists",           "x = ",  "[",              "",        5000, true},
    {"list comps",      "x = ",  "[a for a in ",   "",        2000, true},
    {"unary minus",     "x = ",  "-",              "1",       5000, true},
    {"not",             "x = ",  "not ",           "1",       5000, true},
    {"power",           "x = ",  "a**",            "1",       5000, true},
    {"conditional",     "x = ",  "a if b else ",   "c",       5000, true},
    {"lambda",          "x = ",  "lambda: ",       "1",       5000, true},
    {"starred",         "f(",    "*",              "a)",      5000, true},
    {"one-line ifs",    "",      "if a: ",         "pass",    5000, true},
    {"sum",             "x = a", " + a",           "",        5000, true},
    {"attributes",      "x = a", ".b",             "",        5000, true},
    {"calls",           "x = f", "()",             "",        5000, true},
    {"subscripts",      "x = a", "[1]",            "",        5000, true},
    {"comparisons",     "x = a", " < a",           "",        5000, false},
    {"tuple",           "x = ",  "1, ",            "",        5000, false},
    {"statements",      "",      "x = 1;",         "",        5000, false},
    {"error lines",     "",      "=\n",            "",        5000, false},
    {"lexer errors",    "",      "$ = (\n",        "",        5000, false},
    {"blank lines",     "",      "\n",             "",        5000, false},
    {"v1 calls",        "x = ",  "residue(1:4)",   "",        2000, false},
    {"nested calls",    "x = ",  "f(",             "",        5000, true},
    {"nested subscripts", "x = ", "a[",             "",        5000, true},
    {"calls on lines",  "x = ",  "f(\n",           "",        5000, true},
    {"blank lines in a bracket", "x = (", "\n",     "",      200000, false},   // linear, not one scan per line
    // Within the height the parser allows, so compiled in full: a call of a call's result is said (E0319), and saying
    // it must not take a frame of inference per call
    {"calls within the height",      "x = count", "()",    "", 600, false},
    {"calls of subscripts",          "x = count", "()[0]", "", 300, false},
};

#define NUM_EXTREMES (sizeof(extremes) / sizeof(extremes[0]))

typedef struct extremes_out_t {
    char   err[NUM_EXTREMES][128];
    size_t deep[NUM_EXTREMES];
} extremes_out_t;

static void* extremes_run(void* arg) {
    extremes_out_t* out = (extremes_out_t*)arg;
    md_allocator_i* scratch = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    for (size_t c = 0; c < NUM_EXTREMES; ++c) {
        const extreme_t* e = &extremes[c];
        char* src = NULL;
        md_array_push_array(src, e->head, strlen(e->head), scratch);
        for (int i = 0; i < e->count; ++i) md_array_push_array(src, e->unit, strlen(e->unit), scratch);
        md_array_push_array(src, e->tail, strlen(e->tail), scratch);
        if (e->close) for (int i = 0; i < e->count; ++i) md_array_push(src, e->close, scratch);
        md_array_push(src, '\n', scratch);
        const size_t len = md_array_size(src);

        const char* err = check_copy(src, len, scratch);
        snprintf(out->err[c], sizeof(out->err[c]), "%s", err ? err : "");

        md_vial_program_t* prog = md_vial_compile((md_str_t){src, len}, NULL, scratch);
        const md_vial_diagnostic_t* d = NULL;
        const size_t n = md_vial_diagnostics(prog, &d);
        out->deep[c] = 0;
        for (size_t i = 0; i < n; ++i) out->deep[c] += strcmp(d[i].code, "E0104") == 0;
        md_vial_program_free(prog);
        md_arena_allocator_reset(scratch);
    }
    md_arena_allocator_destroy(scratch);
    return NULL;
}

UTEST(vial_robust, extremes) {
    ASSERT_TRUE(vial_test_system('T') != NULL);     // loaded here, not on the small stack
    static extremes_out_t out;
#if defined(_WIN32)
    extremes_run(&out);     // the main thread's stack is the 1 MB
#else
    // A sanitizer's red zones take several times the stack: it gets more
#if defined(__SANITIZE_ADDRESS__)
    const size_t stack = 8u << 20;
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
    const size_t stack = 8u << 20;
#else
    const size_t stack = 1u << 20;
#endif
#else
    const size_t stack = 1u << 20;
#endif
    pthread_attr_t attr;
    pthread_attr_init(&attr);
    ASSERT_EQ(0, pthread_attr_setstacksize(&attr, stack));
    pthread_t t;
    ASSERT_EQ(0, pthread_create(&t, &attr, extremes_run, &out));
    pthread_join(t, NULL);
    pthread_attr_destroy(&attr);
#endif
    for (size_t c = 0; c < NUM_EXTREMES; ++c) {
        const extreme_t* e = &extremes[c];
        if (out.err[c][0]) printf("%s: %s\n", e->name, out.err[c]);
        EXPECT_TRUE(out.err[c][0] == 0);
        if (e->deep && out.deep[c] != 1) printf("%s: %zu E0104, not 1\n", e->name, out.deep[c]);
        if (e->deep) EXPECT_EQ(1u, out.deep[c]);
        else         EXPECT_EQ(0u, out.deep[c]);
    }
}

// Inputs the fuzzer found, kept: each passes every check
UTEST(vial_robust, found_by_the_fuzzer) {
    static const char* inputs[] = {
        // A return in a top-level loop, whose names are a frame of their own but no def's: it was lowered as the
        // def's return, a yield in the middle of the top level
        "for r in residue(chain='A', kind='amino_acid')[0:3]:\n    return sqrt(sum(w * d2) / sum(w))\n",
        "for i in range(3):\n    return 1\n",
        "for i in range(2):\n    for j in range(2):\n        return j\n",
        // A particle's name in a message as written, and the name of an unclosed string taken on to the quote on the
        // next line: messages of more than one line (W0601, W0609)
        "rs = residue[1:6]\nbb = rs[['N', 'CA', 'C\n        ']]\n",
        "x = residue['''C\nA''']\n",
        "x = residue[['''C\nA''', 'CA']]\n",
        "x = residue[0]['''C\nA''']\n",
        // A number VIAL does not have is a token still: every byte that is not layout belongs to one
        "x = 3j\n",
    };
    md_allocator_i* scratch = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    for (size_t i = 0; i < MD_COUNTOF(inputs); ++i) {
        const char* err = check_copy(inputs[i], strlen(inputs[i]), scratch);
        if (err) printf("found input %zu: %s\n", i, err);
        EXPECT_TRUE(err == NULL);
        md_arena_allocator_reset(scratch);
    }
    md_arena_allocator_destroy(scratch);
}
