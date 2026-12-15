#include "utest.h"
#include "test_executor.h"

#include <core/md_common.h>
#include <md_run.h>
#include <core/md_arena_allocator.h>
#include <core/md_str.h>

#include <stdio.h>
#include <stdlib.h>

#include "vial_spec.h"
#include "../src/vial/volume.h"

#include "vial_test_systems.h"

#define VIAL_REFERENCE_PATH MD_UNITTEST_SOURCE_DIR "/../docs/vial_reference.md"
#define VIAL_GUIDE_PATH     MD_UNITTEST_SOURCE_DIR "/../docs/vial_guide.md"
#define VIAL_PRELUDE_PATH   MD_UNITTEST_SOURCE_DIR "/../src/vial/prelude.vial"

struct vial_spec {
    md_allocator_i* alloc;
    md_str_t text;
    size_t guide_at;        // where the guide starts in text, which is the reference and then the guide
    vial_spec_t spec;
};

UTEST_F_SETUP(vial_spec) {
    utest_fixture->alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    // The reference, and after it the guide, whose examples are held to their results as the reference's are: a line
    // number past the reference's last is the guide's, counted on from there (vial_spec.reads prints where it starts)
    const md_str_t ref   = md_load_textfile(MD_STR_LIT(VIAL_REFERENCE_PATH), utest_fixture->alloc);
    const md_str_t guide = md_load_textfile(MD_STR_LIT(VIAL_GUIDE_PATH), utest_fixture->alloc);
    ASSERT_FALSE(md_str_empty(ref));
    ASSERT_FALSE(md_str_empty(guide));
    char* both = md_alloc(utest_fixture->alloc, ref.len + guide.len + 2);
    memcpy(both, ref.ptr, ref.len);
    both[ref.len] = '\n';
    memcpy(both + ref.len + 1, guide.ptr, guide.len);
    both[ref.len + 1 + guide.len] = '\0';
    utest_fixture->text = (md_str_t){both, ref.len + 1 + guide.len};
    utest_fixture->guide_at = ref.len + 1;
    ASSERT_FALSE(md_str_empty(utest_fixture->text));
    vial_spec_read(&utest_fixture->spec, utest_fixture->text, utest_fixture->alloc);
}

UTEST_F_TEARDOWN(vial_spec) {
    md_arena_allocator_destroy(utest_fixture->alloc);
}

// The reference reads as a test suite: blocks are found, and every comment that starts like an expectation follows
// the grammar of "How to read this reference".
UTEST_F(vial_spec, reads) {
    const vial_spec_t* spec = &utest_fixture->spec;
    const size_t num_blocks = md_array_size(spec->blocks);
    EXPECT_GE(num_blocks, 20);
    EXPECT_EQ(0, spec->num_unparsed);

    // The guide's examples follow the reference's, and a line reported past the reference's last is the guide's
    size_t ref_lines = 0;
    for (size_t i = 0; i < utest_fixture->guide_at; ++i) ref_lines += utest_fixture->text.ptr[i] == '\n';
    printf("vial reference: %zu lines; a line past it is docs/vial_guide.md's, less %zu\n", ref_lines, ref_lines);

    size_t num_result = 0, num_error = 0, num_warning = 0, num_filter_blocks = 0, num_cont = 0;
    size_t by_structure[3] = {0};  // T, P, none
    for (size_t i = 0; i < num_blocks; ++i) {
        const vial_block_t* b = &spec->blocks[i];
        num_filter_blocks += b->mode == VIAL_BLOCK_FILTERS;
        num_cont += b->continues;
        by_structure[b->structure == 'T' ? 0 : b->structure == 'P' ? 1 : 2] += 1;
        for (size_t j = 0; j < md_array_size(b->expects); ++j) {
            switch (b->expects[j].kind) {
            case VIAL_EXPECT_RESULT:  num_result  += 1; break;
            case VIAL_EXPECT_ERROR:   num_error   += 1; break;
            case VIAL_EXPECT_WARNING: num_warning += 1; break;
            default: break;
            }
        }
    }
    printf("vial reference: %zu blocks (%zu on T, %zu on P, %zu other; %zu as filters, %zu continuing the one before)\n",
        num_blocks, by_structure[0], by_structure[1], by_structure[2], num_filter_blocks, num_cont);
    printf("vial reference: %zu expectations: %zu results, %zu errors, %zu with warnings\n",
        num_result + num_error + num_warning, num_result, num_error, num_warning);
    printf("vial reference: %zu codes in the diagnostics table\n", md_array_size(spec->diag_codes));
    EXPECT_GT(num_result, 100);
    EXPECT_GT(num_error, 10);
}

// Every code an example expects is in the diagnostics table
// A block is one script on one structure: a comment that names another structure starts a new block
UTEST_F(vial_spec, one_structure_per_block) {
    const vial_spec_t* spec = &utest_fixture->spec;
    for (size_t i = 0; i < md_array_size(spec->blocks); ++i) {
        const vial_block_t* b = &spec->blocks[i];
        for (size_t j = 0; j < md_array_size(b->expects); ++j) {
            if (b->expects[j].structure == b->structure) continue;
            printf("reference line %d: the block of line %d is on %c, and this line on %c\n", b->expects[j].line, b->line,
                b->structure ? b->structure : '-', b->expects[j].structure ? b->expects[j].structure : '-');
            EXPECT_EQ(b->structure, b->expects[j].structure);
        }
    }
}

UTEST_F(vial_spec, codes_are_listed) {
    const vial_spec_t* spec = &utest_fixture->spec;
    EXPECT_GT(md_array_size(spec->diag_codes), 30);
    for (size_t i = 0; i < md_array_size(spec->blocks); ++i) {
        const vial_block_t* b = &spec->blocks[i];
        for (size_t j = 0; j < md_array_size(b->expects); ++j) {
            const vial_expect_t* e = &b->expects[j];
            for (int k = 0; k < e->num_codes; ++k) {
                const bool listed = vial_spec_has_code(spec, e->codes[k]);
                if (!listed) printf("line %d: %s is not in the diagnostics table\n", e->line, e->codes[k]);
                EXPECT_TRUE(listed);
            }
        }
    }
}

// src/vial/prelude.vial is the prelude the reference prints, character for character
UTEST_F(vial_spec, prelude_matches) {
    const vial_spec_t* spec = &utest_fixture->spec;
    const vial_block_t* prelude = NULL;
    for (size_t i = 0; i < md_array_size(spec->blocks); ++i) {
        if (md_str_eq(spec->blocks[i].section, MD_STR_LIT("The prelude"))) { prelude = &spec->blocks[i]; break; }
    }
    ASSERT_TRUE(prelude != NULL);
    md_str_t file = md_load_textfile(MD_STR_LIT(VIAL_PRELUDE_PATH), utest_fixture->alloc);
    ASSERT_FALSE(md_str_empty(file));
    const bool same = md_str_eq(md_str_trim(file), md_str_trim(prelude->src));
    if (!same) printf("src/vial/prelude.vial differs from the prelude in the reference (line %d)\n", prelude->line);
    EXPECT_TRUE(same);
}

// The grammar of expectations, on the forms the reference uses
UTEST(vial_spec, grammar) {
    vial_expect_t e;

    e = (vial_expect_t){0};
    EXPECT_TRUE(vial_spec__parse_expect(&e, MD_STR_LIT("-> float[433][3] Å, frame: a comment")));
    EXPECT_EQ(VIAL_EXPECT_RESULT, e.kind);
    EXPECT_TRUE(md_str_eq(e.result, MD_STR_LIT("float[433][3] Å")));
    EXPECT_TRUE(md_str_eq(e.note, MD_STR_LIT("frame: a comment")));

    e = (vial_expect_t){0};
    EXPECT_TRUE(vial_spec__parse_expect(&e, MD_STR_LIT("-> 'MET1/A'")));
    EXPECT_TRUE(md_str_eq(e.result, MD_STR_LIT("'MET1/A'")));

    e = (vial_expect_t){0};
    EXPECT_TRUE(vial_spec__parse_expect(&e, MD_STR_LIT("error E0301: [?] and [433] do not broadcast")));
    EXPECT_EQ(VIAL_EXPECT_ERROR, e.kind);
    EXPECT_EQ(1, e.num_codes);
    EXPECT_STREQ("E0301", e.codes[0]);

    e = (vial_expect_t){0};
    EXPECT_TRUE(vial_spec__parse_expect(&e, MD_STR_LIT("warning W0601, W0405 -> float Å | missing: empty on T")));
    EXPECT_EQ(VIAL_EXPECT_WARNING, e.kind);
    EXPECT_EQ(2, e.num_codes);
    EXPECT_STREQ("W0405", e.codes[1]);
    EXPECT_TRUE(md_str_eq(e.result, MD_STR_LIT("float Å | missing")));

    e = (vial_expect_t){0};
    EXPECT_TRUE(vial_spec__parse_expect(&e, MD_STR_LIT("warning W0405; R0101 and a missing value")));
    EXPECT_EQ(1, e.num_codes);
    EXPECT_TRUE(md_str_eq(e.note, MD_STR_LIT("R0101 and a missing value")));

    e = (vial_expect_t){0};
    EXPECT_TRUE(vial_spec__parse_expect(&e, MD_STR_LIT("the CAs of the group's twenty amino acids")));
    EXPECT_EQ(VIAL_EXPECT_NONE, e.kind);

    e = (vial_expect_t){0};
    EXPECT_FALSE(vial_spec__parse_expect(&e, MD_STR_LIT("error: no code")));
    e = (vial_expect_t){0};
    EXPECT_FALSE(vial_spec__parse_expect(&e, MD_STR_LIT("error E0301 -> float")));
}

// ### PHASE 1 ###

#include <vial/vial_internal.h>

// Whether a code is one the front end reports
static bool vial_spec__is_syntax_code(const char* code) {
    static const char* codes[] = {"E0101", "E0102", "E0103", "E0104", "E0502", "E0701", "E0801", "E0803"};
    for (size_t i = 0; i < MD_COUNTOF(codes); ++i) if (strncmp(code, codes[i], 5) == 0) return true;
    return false;
}

static const vial_expect_t* vial_spec__expect_at(const vial_block_t* b, int line_in_block) {
    for (size_t i = 0; i < md_array_size(b->expects); ++i) {
        if (b->expects[i].line_in_block == line_in_block) return &b->expects[i];
    }
    return NULL;
}

static bool vial_spec__expects_code(const vial_expect_t* e, const char* code) {
    if (!e) return false;
    for (int k = 0; k < e->num_codes; ++k) if (strncmp(e->codes[k], code, 5) == 0) return true;
    return false;
}

// Every block lexes, and the lexer reports only what a line expects
UTEST_F(vial_spec, lexes) {
    const vial_spec_t* spec = &utest_fixture->spec;
    size_t num_tokens = 0;
    for (size_t i = 0; i < md_array_size(spec->blocks); ++i) {
        const vial_block_t* b = &spec->blocks[i];
        vial_diags_t diags;
        vial_diags_init(&diags, b->src, utest_fixture->alloc);
        vial_token_t* tokens = vial_lex(b->src, &diags, utest_fixture->alloc);
        num_tokens += md_array_size(tokens);
        for (size_t j = 0; j < md_array_size(diags.items); ++j) {
            const md_vial_diagnostic_t* d = &diags.items[j];
            const int line = (int)vial_line_of(&diags, d->span.beg);
            const bool expected = vial_spec__expects_code(vial_spec__expect_at(b, line), d->code);
            if (!expected) {
                printf("reference line %d: unexpected %s %.*s\n", b->line + line - 1, d->code, (int)d->message.len, d->message.ptr);
            }
            EXPECT_TRUE(expected);
        }
    }
    printf("vial reference: %zu tokens\n", num_tokens);
}

#include <vial/ast.h>

// The phase 1 gate: every block parses, each line gives exactly the syntax codes it expects, and the prelude parses
UTEST_F(vial_spec, parses) {
    const vial_spec_t* spec = &utest_fixture->spec;
    size_t num_checked = 0, num_nodes = 0;
    for (size_t i = 0; i < md_array_size(spec->blocks); ++i) {
        const vial_block_t* b = &spec->blocks[i];
        vial_diags_t diags;
        vial_diags_init(&diags, b->src, utest_fixture->alloc);
        vial_token_t* tokens = vial_lex(b->src, &diags, utest_fixture->alloc);
        vial_tree_t tree = vial_parse(tokens, b->src, &diags, utest_fixture->alloc);
        num_nodes += md_array_size(tree.nodes);

        // Every diagnostic is one its line expects
        for (size_t j = 0; j < md_array_size(diags.items); ++j) {
            const md_vial_diagnostic_t* d = &diags.items[j];
            const int line = (int)vial_line_of(&diags, d->span.beg);
            const bool expected = vial_spec__expects_code(vial_spec__expect_at(b, line), d->code);
            if (!expected) {
                printf("reference line %d: unexpected %s %.*s\n", b->line + line - 1, d->code, (int)d->message.len, d->message.ptr);
            }
            EXPECT_TRUE(expected);
        }
        // Every syntax code a line expects is given on it
        for (size_t j = 0; j < md_array_size(b->expects); ++j) {
            const vial_expect_t* e = &b->expects[j];
            for (int k = 0; k < e->num_codes; ++k) {
                if (!vial_spec__is_syntax_code(e->codes[k])) continue;
                bool found = false;
                for (size_t q = 0; q < md_array_size(diags.items); ++q) {
                    const md_vial_diagnostic_t* d = &diags.items[q];
                    if ((int)vial_line_of(&diags, d->span.beg) == e->line_in_block && strncmp(d->code, e->codes[k], 5) == 0) found = true;
                }
                if (!found) printf("reference line %d: expected %s, not given\n", e->line, e->codes[k]);
                EXPECT_TRUE(found);
                num_checked += 1;
            }
        }
    }

    // The prelude, as the compiler will read it
    md_str_t prelude = md_load_textfile(MD_STR_LIT(VIAL_PRELUDE_PATH), utest_fixture->alloc);
    vial_diags_t diags;
    vial_diags_init(&diags, prelude, utest_fixture->alloc);
    vial_token_t* tokens = vial_lex(prelude, &diags, utest_fixture->alloc);
    vial_parse(tokens, prelude, &diags, utest_fixture->alloc);
    for (size_t j = 0; j < md_array_size(diags.items); ++j) {
        printf("prelude.vial line %u: %s %.*s\n", vial_line_of(&diags, diags.items[j].span.beg), diags.items[j].code,
            (int)diags.items[j].message.len, diags.items[j].message.ptr);
    }
    EXPECT_EQ(0, md_array_size(diags.items));

    printf("vial reference: every block parses into %zu nodes; %zu expected syntax codes given\n", num_nodes, num_checked);
}

// ### PHASE 2 ###

// The codes the checker gives so far; the gate grows with each step
static bool vial_spec__is_checked_code(const char* code) {
    static const char* codes[] = {"E0101", "E0102", "E0103", "E0104", "E0502", "E0701", "E0801", "E0803",
                                  "E0201", "W0201", "E0305", "E0312", "E0802",
                                  "E0202", "E0203", "E0205", "E0206", "E0207", "E0208", "W0601", "W0602", "E0318",
                                  "E0307", "E0309", "E0310", "E0311", "W0603",
                                  "E0302", "W0608", "E0314", "E0313", "E0204", "W0501", "E0304",
                                  "E0301", "W0405", "W0607", "E0315",
                                  "E0317", "W0401", "E0403", "E0404", "E0405", "W0404", "W0406", "E0303", "W0605", "E0306",
                                  "E0320", "E0406", "W0407", "E0321", "W0408", "W0609", "E0319", "W0409", "W0410", "W0504"};
    for (size_t i = 0; i < MD_COUNTOF(codes); ++i) if (strncmp(code, codes[i], 5) == 0) return true;
    return false;
}

// Every block compiles through the API, the prelude with it. Each line gets exactly the codes it expects, among the
// codes the checker gives so far. A block that continues the one before is compiled as one script with it.
UTEST_F(vial_spec, checks) {
    const vial_spec_t* spec = &utest_fixture->spec;
    md_allocator_i* alloc = utest_fixture->alloc;
    size_t num_checked = 0;
    for (size_t i = 0; i < md_array_size(spec->blocks); ++i) {
        const vial_block_t* b = &spec->blocks[i];
        // The script: the blocks this one continues, then this one
        md_str_t src = b->src;
        int first_line = 1;     // the line of this block's first line in src
        if (b->continues && i > 0) {
            const vial_block_t* prev = &spec->blocks[i - 1];
            char* buf = NULL;
            md_array_push_array(buf, prev->src.ptr, prev->src.len, alloc);
            md_array_push(buf, '\n', alloc);
            md_array_push_array(buf, b->src.ptr, b->src.len, alloc);
            src = (md_str_t){buf, md_array_size(buf)};
            for (size_t k = 0; k < prev->src.len; ++k) first_line += prev->src.ptr[k] == '\n';
            first_line += 1;
        }
        // The reference's prelude block is the prelude: it compiles without another one. Filters are evaluated within
        // a group, which the harness cannot give yet: they compile without a system, so W0601 there is not checked.
        const bool filters = b->mode == VIAL_BLOCK_FILTERS;
        const md_vial_compile_desc_t desc = {.flags = md_str_eq(b->section, MD_STR_LIT("The prelude")) ? MD_VIAL_COMPILE_NO_PRELUDE : 0,
            .sys = filters ? NULL : vial_test_system(b->structure)};
        md_vial_program_t* prog = md_vial_compile(src, &desc, alloc);
        ASSERT_TRUE(prog != NULL);
        const md_vial_diagnostic_t* d = NULL;
        const size_t nd = md_vial_diagnostics(prog, &d);
        vial_diags_t lines;
        vial_diags_init(&lines, src, alloc);

        for (size_t j = 0; j < nd; ++j) {
            const int line = (int)vial_line_of(&lines, d[j].span.beg) - first_line + 1;
            if (line < 1) continue;     // in the block before, checked with it
            const bool expected = vial_spec__expects_code(vial_spec__expect_at(b, line), d[j].code);
            if (!expected) {
                printf("reference line %d: unexpected %s %.*s\n", b->line + line - 1, d[j].code, (int)d[j].message.len, d[j].message.ptr);
            }
            EXPECT_TRUE(expected);
        }
        for (size_t j = 0; j < md_array_size(b->expects); ++j) {
            const vial_expect_t* e = &b->expects[j];
            for (int k = 0; k < e->num_codes; ++k) {
                if (!vial_spec__is_checked_code(e->codes[k])) continue;
                if (filters && strncmp(e->codes[k], "W0601", 5) == 0) continue;
                bool found = false;
                for (size_t q = 0; q < nd && !found; ++q) {
                    const int line = (int)vial_line_of(&lines, d[q].span.beg) - first_line + 1;
                    found = line == e->line_in_block && strncmp(d[q].code, e->codes[k], 5) == 0;
                }
                if (!found) printf("reference line %d: expected %s, not given\n", e->line, e->codes[k]);
                EXPECT_TRUE(found);
                num_checked += 1;
            }
        }
        // The prelude compiles clean with every script
        const md_vial_diagnostic_t* pd = NULL;
        const size_t npd = md_vial__prelude_diagnostics(prog, &pd);
        for (size_t j = 0; j < npd && i == 0; ++j) {
            printf("prelude: %s %.*s\n", pd[j].code, (int)pd[j].message.len, pd[j].message.ptr);
        }
        EXPECT_EQ(0, npd);
        md_vial_program_free(prog);
    }
    printf("vial reference: %zu expected codes checked\n", num_checked);
}

// Every result the checker gives a type for is the type the reference writes, with its stage and pass where written,
// and its value where the checker knows it. Results it cannot type yet are counted, not failed.
UTEST_F(vial_spec, types) {
    const vial_spec_t* spec = &utest_fixture->spec;
    md_allocator_i* alloc = utest_fixture->alloc;
    int num_ok = 0, num_untyped = 0, num_failed = 0, num_values = 0;
    const bool verbose = getenv("VIAL_SPEC_VERBOSE") != NULL;     // lists what is not typed yet
    for (size_t i = 0; i < md_array_size(spec->blocks); ++i) {
        const vial_block_t* b = &spec->blocks[i];
        if (b->mode == VIAL_BLOCK_FILTERS) continue;
        md_str_t src = b->src;
        int first_line = 1;
        if (b->continues && i > 0) {
            const vial_block_t* prev = &spec->blocks[i - 1];
            char* buf = NULL;
            md_array_push_array(buf, prev->src.ptr, prev->src.len, alloc);
            md_array_push(buf, '\n', alloc);
            md_array_push_array(buf, b->src.ptr, b->src.len, alloc);
            src = (md_str_t){buf, md_array_size(buf)};
            for (size_t k = 0; k < prev->src.len; ++k) first_line += prev->src.ptr[k] == '\n';
            first_line += 1;
        }
        const md_vial_compile_desc_t desc = {.flags = md_str_eq(b->section, MD_STR_LIT("The prelude")) ? MD_VIAL_COMPILE_NO_PRELUDE : 0,
            .sys = vial_test_system(b->structure)};
        md_vial_program_t* prog = md_vial_compile(src, &desc, alloc);
        for (size_t j = 0; j < md_array_size(b->expects); ++j) {
            const vial_expect_t* e = &b->expects[j];
            vial_result_t want;
            if (md_str_empty(e->result) || !vial_spec_read_result(&want, e)) continue;
            md_vial__result_t got;
            if (!md_vial__line_result(prog, (uint32_t)(e->line_in_block + first_line - 1), &got) || !got.typed) {
                if (verbose) printf("reference line %d: not typed yet: '%.*s'\n", e->line, (int)e->result.len, e->result.ptr);
                num_untyped += 1;
                continue;
            }
            bool ok = true;
            if (want.is_value) {
                if (!got.has_value) {   // typed, its value not known yet
                    if (verbose) printf("reference line %d: value not known yet: '%.*s', typed %s\n", e->line, (int)e->result.len, e->result.ptr, got.types[0]);
                    num_untyped += 1;
                    continue;
                }
                ok = md_str_eq(want.value, md_str_from_cstr(got.value));
                num_values += ok;
            } else {
                ok = want.num_types == got.num_types;
                for (int k = 0; ok && k < want.num_types; ++k) ok = vial_spec_type_matches(want.types[k], md_str_from_cstr(got.types[k]));
            }
            if (ok && want.has_stage) ok = strcmp(want.stage, got.stage) == 0;
            if (ok && want.pass) ok = want.pass == got.pass;
            if (!ok) {
                printf("reference line %d: wanted '%.*s'%s%s, got '%s%s%s%s%s', %s, pass %d\n", e->line, (int)e->result.len, e->result.ptr,
                    want.has_stage ? ", " : "", want.has_stage ? want.stage : "", got.types[0], got.num_types > 1 ? " and " : "",
                    got.num_types > 1 ? got.types[1] : "", got.has_value ? " = " : "", got.has_value ? got.value : "", got.stage, got.pass);
                num_failed += 1;
            } else {
                num_ok += 1;
            }
        }
        md_vial_program_free(prog);
    }
    printf("vial reference: %d results checked, %d of them values; %d not typed yet; %d wrong\n", num_ok, num_values, num_untyped, num_failed);
    EXPECT_EQ(0, num_failed);
}

// Phase 3: every block lowers to an array IR that verifies. What cannot be lowered yet is counted, not failed.
#include "../src/vial/ir.h"

UTEST_F(vial_spec, lowers) {
    const vial_spec_t* spec = &utest_fixture->spec;
    md_allocator_i* alloc = utest_fixture->alloc;
    int num_blocks = 0, num_lowered = 0, num_failures = 0, num_invalid = 0;
    const bool verbose = getenv("VIAL_SPEC_VERBOSE") != NULL;
    for (size_t i = 0; i < md_array_size(spec->blocks); ++i) {
        const vial_block_t* b = &spec->blocks[i];
        if (b->mode == VIAL_BLOCK_FILTERS) continue;
        md_str_t src = b->src;
        if (b->continues && i > 0) {
            const vial_block_t* prev = &spec->blocks[i - 1];
            char* buf = NULL;
            md_array_push_array(buf, prev->src.ptr, prev->src.len, alloc);
            md_array_push(buf, '\n', alloc);
            md_array_push_array(buf, b->src.ptr, b->src.len, alloc);
            src = (md_str_t){buf, md_array_size(buf)};
        }
        const md_vial_compile_desc_t desc = {.flags = md_str_eq(b->section, MD_STR_LIT("The prelude")) ? MD_VIAL_COMPILE_NO_PRELUDE : 0,
            .sys = vial_test_system(b->structure)};
        md_vial_program_t* prog = md_vial_compile(src, &desc, alloc);
        const vial_ir_t* ir = md_vial__ir(prog);
        num_blocks += 1;
        char err[256];
        if (!vial_ir_verify(ir, err, sizeof(err))) {
            printf("reference block at line %d: the IR does not verify: %s\n", b->line, err);
            num_invalid += 1;
        }
        if (md_vial__run_ir(prog) && !vial_ir_verify(md_vial__run_ir(prog), err, sizeof(err))) {
            printf("reference block at line %d: the inlined IR does not verify: %s\n", b->line, err);
            num_invalid += 1;
        }
        const size_t nf = md_array_size(ir->failures);
        if (nf == 0) num_lowered += 1;
        num_failures += (int)nf;
        for (size_t k = 0; verbose && k < nf; ++k) {
            const md_vial_span_t sp = ir->failures[k].span;
            const md_str_t text = {src.ptr + sp.beg, sp.end - sp.beg};
            printf("reference block at line %d: not lowered: %s: '%.*s'\n", b->line, ir->failures[k].what, (int)(text.len < 60 ? text.len : 60), text.ptr);
        }
        if (getenv("VIAL_IR_DUMP")) {
            const md_str_t d = vial_ir_dump(ir, src, alloc);
            printf("---- block at line %d\n%.*s", b->line, (int)d.len, d.ptr);
        }
        md_vial_program_free(prog);
    }
    printf("vial reference: %d of %d blocks lowered; %d places not lowered yet\n", num_lowered, num_blocks, num_failures);
    EXPECT_EQ(0, num_invalid);
}

// Phase 3: every block is evaluated, its static part and its first frames, on its structure's run. What fails is
// counted, not failed, until the interpreter is complete.
#include "../src/vial/interp.h"
#include <core/md_file.h>

// Frames for at(): the run's, or the structure's own coordinates for T
typedef struct vial_spec__frames_t {
    char                structure;
    const md_system_t*  sys;
    int64_t             num_frames;
    md_system_state_t   state;
} vial_spec__frames_t;

static bool vial_spec__load(void* user, int64_t index, vial_frame_t* out) {
    vial_spec__frames_t* f = user;
    if (!f->num_frames) {
        const md_system_state_t* st = vial_test_state(f->structure);
        if (index != 0 || !st) return false;
        *out = (vial_frame_t){.xyz = (const float*)st->xyz, .num_atoms = st->num_atoms, .cell = st->unitcell, .index = 0};
        return true;
    }
    if (index < 0 || index >= f->num_frames) return false;
    const md_str_t paths[] = {MD_STR_LIT("atom/position"), MD_STR_LIT("unitcell")};
    md_system_extract_t* ex = md_system_extract_begin(f->sys, MD_STR_LIT("run"), paths, 2, md_get_heap_allocator());
    const bool ok = ex && md_system_extract_frame(ex, index, &f->state);
    if (ex) md_system_extract_end(ex);
    *out = (vial_frame_t){.xyz = (const float*)f->state.xyz, .num_atoms = f->state.num_atoms, .cell = f->state.unitcell, .index = index, .time = (double)index};
    return ok;
}

// A block's source: with the block before it when it continues that one
static md_str_t vial_spec__block_src(const vial_spec_t* spec, size_t i, md_allocator_i* alloc) {
    const vial_block_t* b = &spec->blocks[i];
    if (!b->continues || i == 0) return b->src;
    const vial_block_t* prev = &spec->blocks[i - 1];
    char* buf = NULL;
    md_array_push_array(buf, prev->src.ptr, prev->src.len, alloc);
    md_array_push(buf, '\n', alloc);
    md_array_push_array(buf, b->src.ptr, b->src.len, alloc);
    return (md_str_t){buf, md_array_size(buf)};
}

// A block compiled and evaluated over every frame of its structure's run, on threads workers when more than 0
#define VIAL_SPEC_MAX_WORKERS 4
typedef struct vial_spec__eval_t {
    md_vial_program_t*  prog;
    const vial_ir_t*    ir;
    vial_sys_t          vs;
    vial_interp_t       in;
    vial_spec__frames_t frames;
    int64_t             num_frames;
    vial_interp_t       workers[VIAL_SPEC_MAX_WORKERS];
    vial_sys_t          worker_vs[VIAL_SPEC_MAX_WORKERS];
    vial_spec__frames_t worker_frames[VIAL_SPEC_MAX_WORKERS];
    md_allocator_i*     worker_arena[VIAL_SPEC_MAX_WORKERS];
    int                 num_workers;
} vial_spec__eval_t;

// False when the block's structure has no system or the block does not inline (ir is then NULL, prog kept)
static bool vial_spec__eval(vial_spec__eval_t* e, md_str_t src, char structure, md_allocator_i* compile_alloc, md_allocator_i* eval_alloc, int threads) {
    memset(e, 0, sizeof(*e));
    const md_system_t* sys = vial_test_system(structure);
    if (!sys) return false;
    e->num_frames = vial_test_run(structure);
    const md_vial_compile_desc_t desc = {.sys = sys};
    e->prog = md_vial_compile(src, &desc, compile_alloc);
    e->ir = md_vial__run_ir(e->prog);
    if (!e->ir) return false;
    vial_sys_init(&e->vs, sys, compile_alloc);
    vial_interp_init(&e->in, e->ir, &e->vs, sys, eval_alloc);
    e->frames = (vial_spec__frames_t){.structure = structure, .sys = sys, .num_frames = e->num_frames, .state = {.alloc = md_get_heap_allocator()}};
    md_system_state_init(&e->frames.state, sys->atom.count);
    e->in.load_frame = vial_spec__load;
    e->in.load_user = &e->frames;
    e->num_workers = threads < VIAL_SPEC_MAX_WORKERS ? threads : VIAL_SPEC_MAX_WORKERS;
    for (int w = 0; w < e->num_workers; ++w) {
        e->worker_arena[w] = md_arena_allocator_create(md_get_heap_allocator(), MD_KILOBYTES(64));
        vial_sys_init(&e->worker_vs[w], sys, e->worker_arena[w]);
        vial_interp_init(&e->workers[w], e->ir, &e->worker_vs[w], sys, md_get_heap_allocator());
        e->worker_frames[w] = (vial_spec__frames_t){.structure = structure, .sys = sys, .num_frames = e->num_frames, .state = {.alloc = e->worker_arena[w]}};
        md_system_state_init(&e->worker_frames[w].state, sys->atom.count);
        e->workers[w].load_frame = vial_spec__load;
        e->workers[w].load_user = &e->worker_frames[w];
    }
    if (e->num_workers) {
        e->in.workers = e->workers;
        e->in.num_workers = (size_t)e->num_workers;
        e->in.executor = test_executor_of_threads((uint32_t)e->num_workers);
    }
    vial_interp_run(&e->in, e->num_frames ? e->num_frames : 1);
    return true;
}

static void vial_spec__eval_free(vial_spec__eval_t* e) {
    for (int w = 0; w < e->num_workers; ++w) {
        vial_interp_free(&e->workers[w]);
        md_arena_allocator_destroy(e->worker_arena[w]);
    }
    if (e->ir) {
        vial_interp_free(&e->in);
        md_system_state_free(&e->frames.state);
    }
    if (e->prog) md_vial_program_free(e->prog);
}

static bool vial_spec__evaluable(const vial_block_t* b) {
    return b->mode != VIAL_BLOCK_FILTERS && (b->structure == 'T' || b->structure == 'P');
}

UTEST_F(vial_spec, evaluates) {
    const vial_spec_t* spec = &utest_fixture->spec;
    md_allocator_i* alloc = utest_fixture->alloc;
    int num_blocks = 0, num_clean = 0, num_errors = 0, num_outputs = 0, num_mismatch = 0;
    const bool verbose = getenv("VIAL_SPEC_VERBOSE") != NULL;
    for (size_t i = 0; i < md_array_size(spec->blocks); ++i) {
        const vial_block_t* b = &spec->blocks[i];
        if (!vial_spec__evaluable(b)) continue;
        const md_str_t src = vial_spec__block_src(spec, i, alloc);
        vial_spec__eval_t e;
        if (!vial_spec__eval(&e, src, b->structure, alloc, md_get_heap_allocator(), 0)) {
            if (e.prog) { printf("reference block at line %d: does not inline\n", b->line); num_blocks += 1; }
            vial_spec__eval_free(&e);
            continue;
        }
        const vial_ir_t* ir = e.ir;

        // Every computed output agrees with its type: dtype, rank, and the extents the check knows
        for (size_t k = 0; k < md_array_size(ir->outputs); ++k) {
            const vial_val_t* v = vial_interp_at(&e.in, ir->outputs[k].value, 0);
            const vial_type_t* t = &ir->values[ir->outputs[k].value].type;
            if (!v || t->dtype == VIAL_DT_TUPLE) continue;
            // A point cloud is its points: its volume, made only when something reads it, has the extents the check knows
            if (t->flags & VIAL_TYPE_POINT_CLOUD) {
                const md_point_cloud_t* pc = vial_volume_cloud(vial_interp_volume(&e.in, ir->outputs[k].value));
                bool ok = pc != NULL;
                for (uint8_t d = 0; ok && d < 3; ++d) ok = t->dims[d].kind != VIAL_EXT_STATIC || t->dims[d].n == pc->dims[d];
                if (!ok) {
                    printf("reference block at line %d: %.*s is a point cloud without its points, or of another grid\n", b->line,
                        (int)ir->outputs[k].name.len, ir->outputs[k].name.ptr);
                    num_mismatch += 1;
                }
                num_outputs += 1;
                continue;
            }
            // A series kept whole, as smooth gives, is one value per frame
            vial_val_t one = *v;
            if (v->flags & VIAL_VAL_FRAMES) { one.ndim -= 1; memmove(one.dims, one.dims + 1, one.ndim * sizeof(uint32_t)); }
            v = &one;
            bool ok = v->dtype == t->dtype && v->ndim == t->ndim;
            for (uint8_t d = 0; ok && d < t->ndim; ++d) ok = t->dims[d].kind != VIAL_EXT_STATIC || t->dims[d].n == v->dims[d];
            if (!ok) {
                char tb[128], vb[160];
                vial_type_print(tb, sizeof(tb), t);
                vial_val_print(vb, sizeof(vb), v, 4);
                printf("reference block at line %d: %.*s is %s but evaluates to dtype %d, rank %u: %s\n", b->line, (int)ir->outputs[k].name.len,
                    ir->outputs[k].name.ptr, tb, v->dtype, v->ndim, vb);
                num_mismatch += 1;
            }
            num_outputs += 1;
        }
        num_blocks += 1;
        const size_t ne = md_array_size(e.in.errors);
        if (!ne) num_clean += 1;
        num_errors += (int)ne;
        for (size_t k = 0; verbose && k < ne; ++k) {
            const md_vial_span_t sp = e.in.errors[k].span;
            const md_str_t text = {src.ptr + sp.beg, sp.end - sp.beg};
            printf("reference block at line %d: %s %s: '%.*s'\n", b->line, e.in.errors[k].code, e.in.errors[k].message, (int)(text.len < 60 ? text.len : 60), text.ptr);
        }
        vial_spec__eval_free(&e);
    }
    printf("vial reference: %d of %d blocks evaluated without an error; %d errors; %d outputs agree with their types, %d do not\n",
        num_clean, num_blocks, num_errors, num_outputs - num_mismatch, num_mismatch);
    EXPECT_EQ(0, num_mismatch);
}

// Determinism: a block compiled and evaluated twice gives the same bits for every output at every frame, and the same
// runtime errors in the same order. The second time compiles and evaluates in fresh arenas, so addresses and the
// contents of memory before it is written differ, and on four threads, so the order frames are computed in differs,
// and what depends on any of it shows.
UTEST_F(vial_spec, deterministic) {
    const vial_spec_t* spec = &utest_fixture->spec;
    md_allocator_i* alloc = utest_fixture->alloc;
    int num_blocks = 0, num_values = 0, num_differ = 0;
    for (size_t i = 0; i < md_array_size(spec->blocks); ++i) {
        const vial_block_t* b = &spec->blocks[i];
        if (!vial_spec__evaluable(b)) continue;
        const md_str_t src = vial_spec__block_src(spec, i, alloc);
        md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_KILOBYTES(64));
        // Dirty the arena's first page, so memory it hands out is not zero
        uint8_t* junk = md_alloc(arena, MD_KILOBYTES(32));
        memset(junk, 0xA5, MD_KILOBYTES(32));
        md_free(arena, junk, MD_KILOBYTES(32));
        vial_spec__eval_t e[2];
        const bool ok0 = vial_spec__eval(&e[0], src, b->structure, alloc, md_get_heap_allocator(), 0);
        // The second on four threads, frames in chunks across them
        const bool ok1 = vial_spec__eval(&e[1], src, b->structure, arena, arena, 4);
        if (ok0 && ok1) {
            num_blocks += 1;
            const vial_ir_t* ir0 = e[0].ir;
            const vial_ir_t* ir1 = e[1].ir;
            EXPECT_EQ(md_array_size(ir0->outputs), md_array_size(ir1->outputs));
            const int64_t nf = e[0].num_frames ? e[0].num_frames : 1;
            for (size_t k = 0; k < md_array_size(ir0->outputs) && k < md_array_size(ir1->outputs); ++k) {
                for (int64_t f = 0; f < nf; ++f) {
                    const vial_val_t* a = vial_interp_at(&e[0].in, ir0->outputs[k].value, f);
                    const vial_val_t* c = vial_interp_at(&e[1].in, ir1->outputs[k].value, f);
                    num_values += 1;
                    if (!a && !c) continue;
                    if (a && c && vial_val_equal(a, c)) continue;
                    if (num_differ < 8) {
                        char va[160] = "(none)", vc[160] = "(none)";
                        if (a) vial_val_print(va, sizeof(va), a, 4);
                        if (c) vial_val_print(vc, sizeof(vc), c, 4);
                        printf("reference block at line %d: %.*s at frame %d differs between evaluations: %s and %s\n", b->line,
                            (int)ir0->outputs[k].name.len, ir0->outputs[k].name.ptr, (int)f, va, vc);
                    }
                    num_differ += 1;
                    break;
                }
            }
            const size_t ne = md_array_size(e[0].in.errors);
            EXPECT_EQ(ne, md_array_size(e[1].in.errors));
            for (size_t k = 0; k < ne && k < md_array_size(e[1].in.errors); ++k) {
                EXPECT_EQ(e[0].in.errors[k].span.beg, e[1].in.errors[k].span.beg);
                EXPECT_STREQ(e[0].in.errors[k].message, e[1].in.errors[k].message);
            }
        }
        vial_spec__eval_free(&e[0]);
        vial_spec__eval_free(&e[1]);
        md_arena_allocator_destroy(arena);
    }
    printf("vial reference: %d blocks evaluated twice; %d of %d values differ\n", num_blocks, num_differ, num_values);
    EXPECT_EQ(0, num_differ);
}

// The reference's index of functions is what md_vial_doc says of every name, character for character: a built-in's
// parameters and its line are declared once (src/vial/builtins.c), a prelude def's are its header and docstring, and
// the index is written from them. VIAL_REFERENCE_UPDATE=1 writes it anew into the reference.
#define VIAL_INDEX_BEGIN "<!-- vial:index:begin, generated from src/vial/builtins.c and src/vial/prelude.vial: VIAL_REFERENCE_UPDATE=1 md_unittest --filter=vial_spec.index_matches -->\n"
#define VIAL_INDEX_END   "<!-- vial:index:end -->"

UTEST_F(vial_spec, index_matches) {
    md_allocator_i* alloc = utest_fixture->alloc;
    const md_str_t text = utest_fixture->text;
    const md_str_t want = md_vial__reference_index(alloc);
    ASSERT_GT(want.len, 4000u);
    const char* b = strstr(text.ptr, VIAL_INDEX_BEGIN);
    const char* e = b ? strstr(b, VIAL_INDEX_END) : NULL;
    ASSERT_TRUE(b != NULL && e != NULL);
    b += strlen(VIAL_INDEX_BEGIN);
    const md_str_t have = md_str_trim((md_str_t){b, (size_t)(e - b)});
    const bool same = md_str_eq(have, md_str_trim(want));
    if (!same && getenv("VIAL_REFERENCE_UPDATE")) {
        FILE* f = fopen(VIAL_REFERENCE_PATH, "wb");
        ASSERT_TRUE(f != NULL);
        fwrite(text.ptr, 1, (size_t)(b - text.ptr), f);
        fwrite("\n", 1, 1, f);
        fwrite(want.ptr, 1, want.len, f);
        fwrite("\n", 1, 1, f);
        fwrite(e, 1, utest_fixture->guide_at - 1 - (size_t)(e - text.ptr), f);    // the reference alone: the guide follows it in text
        fclose(f);
        printf("docs/vial_reference.md: the index of functions written anew\n");
        return;
    }
    if (!same) {
        size_t k = 0;
        const md_str_t w = md_str_trim(want);
        while (k < have.len && k < w.len && have.ptr[k] == w.ptr[k]) ++k;
        size_t ls = k;
        while (ls > 0 && w.ptr[ls - 1] != '\n') --ls;
        size_t le = k;
        while (le < w.len && w.ptr[le] != '\n') ++le;
        printf("the reference's index of functions is not what md_vial_doc says; it first differs at:\n  %.*s\n"
               "write it anew with VIAL_REFERENCE_UPDATE=1 md_unittest --filter=vial_spec.index_matches\n", (int)(le - ls), w.ptr + ls);
    }
    EXPECT_TRUE(same);
}

// Every function a script calls says what it is: its forms, what it gives and a line; and what an editor asks of a name
UTEST(vial_spec, doc) {
    md_str_t names[512];
    const size_t n = md_vial_doc_names(names, 512);
    ASSERT_GT(n, 120u);
    ASSERT_LT(n, 512u);
    for (size_t i = 0; i < n; ++i) {
        md_vial_doc_t d;
        const bool ok = md_vial_doc(names[i], &d);
        EXPECT_TRUE(ok);
        if (!ok || !d.doc.len || !d.group.len) printf("`%.*s` says nothing of itself\n", (int)names[i].len, names[i].ptr);
        EXPECT_GT(d.doc.len, 0u);
        EXPECT_GT(d.group.len, 0u);
    }
    md_vial_doc_t d;
    ASSERT_TRUE(md_vial_doc(MD_STR_LIT("within"), &d));
    EXPECT_STREQ("within(r, of)", d.forms[0]);
    EXPECT_STREQ("", d.forms[1]);
    EXPECT_TRUE(md_str_eq(d.result, MD_STR_LIT("set, frame")));
    ASSERT_TRUE(md_vial_doc(MD_STR_LIT("angle"), &d));
    EXPECT_STREQ("angle(a: point, b: point, c: point)", d.forms[0]);
    EXPECT_STREQ("angle(points)", d.forms[1]);
    ASSERT_TRUE(md_vial_doc(MD_STR_LIT("com"), &d));
    EXPECT_STREQ("com(s: points, weights='mass')", d.forms[0]);
    ASSERT_TRUE(md_vial_doc(MD_STR_LIT("gyration"), &d));     // the prelude's: its header, and its docstring
    EXPECT_STREQ("gyration(p: points, weights='mass')", d.forms[0]);
    EXPECT_TRUE(md_str_eq(d.doc, MD_STR_LIT("The radius of gyration of a group of points, by mass unless weights= says otherwise.")));
    EXPECT_TRUE(md_str_eq(d.group, MD_STR_LIT("Prelude")));
    ASSERT_TRUE(md_vial_doc(MD_STR_LIT("residue"), &d));
    EXPECT_STREQ("residue(name=, kind=, chain=, id=, scope=, role=, gap=, resolved=, ss=)", d.forms[0]);
    EXPECT_FALSE(md_vial_doc(MD_STR_LIT("_between"), &d));
    EXPECT_FALSE(md_vial_doc(MD_STR_LIT("no_such_name"), &d));
    // At a place in a script: the built-in a name reads, a def of the script's own, and nothing for a name it binds
    md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    const char* src = "def twice(v, k=2):\n    \"\"\"v, k times.\"\"\"\n    return v * k\nca = particle(name='CA')\nd = distance(ca[0], ca[1])\nt = twice(d)\n";
    md_vial_program_t* prog = md_vial_compile(md_str_from_cstr(src), NULL, alloc);
    ASSERT_TRUE(prog != NULL);
    ASSERT_TRUE(md_vial_doc_at(prog, (uint32_t)(strstr(src, "distance(") - src) + 2, &d));
    EXPECT_STREQ("distance(a, b=None, between=None)", d.forms[0]);
    ASSERT_TRUE(md_vial_doc_at(prog, (uint32_t)(strstr(src, "twice(d)") - src) + 1, &d));
    EXPECT_STREQ("twice(v, k=2)", d.forms[0]);
    EXPECT_TRUE(md_str_eq(d.doc, MD_STR_LIT("v, k times.")));
    EXPECT_FALSE(md_vial_doc_at(prog, (uint32_t)(strstr(src, "ca[0]") - src), &d));
    md_vial_program_free(prog);
    md_arena_allocator_destroy(alloc);
}
