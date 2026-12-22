#pragma once

// Shared between the stages of the VIAL compiler. Not part of the public API (md_vial.h).

#include <md_vial.h>
#include <core/md_allocator.h>
#include <core/md_str.h>

#include <stdarg.h>

// ### DIAGNOSTICS ###
// Every stage reports through one list. A code's severity is its first letter; its message follows the wording of
// the reference's diagnostics table, filled in for the case at hand.

typedef struct vial_diags_t {
    md_vial_diagnostic_t* items;    // md_array
    md_str_t                 src;      // the source the spans point into
    uint32_t*             line_beg; // md_array: byte offset of each line's start, for line numbers in messages
    uint64_t*             at;       // a bit per byte of src: does a diagnostic start there
    md_allocator_i*       alloc;
} vial_diags_t;

void     vial_diags_init(vial_diags_t* d, md_str_t src, md_allocator_i* alloc);
void     vial_diag(vial_diags_t* d, const char code[6], md_vial_span_t span, const char* fmt, ...);
uint32_t vial_line_of(const vial_diags_t* d, uint32_t offset);   // 1-based
size_t   vial_diag_count(const vial_diags_t* d, const char code[6]);
void     vial_diags_sort(vial_diags_t* d);   // into source order, stable
bool     vial_diag_at(const vial_diags_t* d, uint32_t offset);   // does a diagnostic start at offset
void     vial_diag_set_fix(vial_diags_t* d, size_t index, md_str_t fix);   // copies fix

// Source text as a message quotes it: its first line, at most VIAL_EXCERPT_MAX bytes, cut on a character and ending in
// "…" when cut. Messages are one line, and a string literal or a bracketed expression may span many.
#define VIAL_EXCERPT_MAX 32
md_str_t    vial_excerpt(char* buf, size_t cap, md_str_t text);   // cap of at least VIAL_EXCERPT_MAX + 4

// ### TOKENS ###

typedef enum vial_kw_t {
    VIAL_KW_NONE = 0,
    // Python's keywords, all reserved so that no script changes meaning when a construct arrives
    VIAL_KW_FALSE, VIAL_KW_NONE_, VIAL_KW_TRUE, VIAL_KW_AND, VIAL_KW_AS, VIAL_KW_ASSERT, VIAL_KW_ASYNC, VIAL_KW_AWAIT,
    VIAL_KW_BREAK, VIAL_KW_CLASS, VIAL_KW_CONTINUE, VIAL_KW_DEF, VIAL_KW_DEL, VIAL_KW_ELIF, VIAL_KW_ELSE,
    VIAL_KW_EXCEPT, VIAL_KW_FINALLY, VIAL_KW_FOR, VIAL_KW_FROM, VIAL_KW_GLOBAL, VIAL_KW_IF, VIAL_KW_IMPORT,
    VIAL_KW_IN, VIAL_KW_IS, VIAL_KW_LAMBDA, VIAL_KW_NONLOCAL, VIAL_KW_NOT, VIAL_KW_OR, VIAL_KW_PASS, VIAL_KW_RAISE,
    VIAL_KW_RETURN, VIAL_KW_TRY, VIAL_KW_WHILE, VIAL_KW_WITH, VIAL_KW_YIELD,
    VIAL_KW_COUNT
} vial_kw_t;

typedef enum vial_op_t {
    VIAL_OP_NONE = 0,
    // Brackets and punctuation
    VIAL_OP_LPAREN, VIAL_OP_RPAREN, VIAL_OP_LBRACKET, VIAL_OP_RBRACKET, VIAL_OP_LBRACE, VIAL_OP_RBRACE,
    VIAL_OP_COMMA, VIAL_OP_COLON, VIAL_OP_SEMICOLON, VIAL_OP_DOT, VIAL_OP_RANGE /* .. */, VIAL_OP_ELLIPSIS,
    VIAL_OP_ARROW /* -> */, VIAL_OP_ASSIGN /* = */, VIAL_OP_WALRUS /* := */,
    // Arithmetic and bits
    VIAL_OP_PLUS, VIAL_OP_MINUS, VIAL_OP_STAR, VIAL_OP_SLASH, VIAL_OP_DSLASH, VIAL_OP_PERCENT, VIAL_OP_POW,
    VIAL_OP_AT, VIAL_OP_LSHIFT, VIAL_OP_RSHIFT, VIAL_OP_AMP, VIAL_OP_PIPE, VIAL_OP_CARET, VIAL_OP_TILDE,
    // Comparisons
    VIAL_OP_LT, VIAL_OP_GT, VIAL_OP_LE, VIAL_OP_GE, VIAL_OP_EQ, VIAL_OP_NE,
    // Augmented assignment
    VIAL_OP_PLUS_EQ, VIAL_OP_MINUS_EQ, VIAL_OP_STAR_EQ, VIAL_OP_SLASH_EQ, VIAL_OP_DSLASH_EQ, VIAL_OP_PERCENT_EQ,
    VIAL_OP_POW_EQ, VIAL_OP_AT_EQ, VIAL_OP_AMP_EQ, VIAL_OP_PIPE_EQ, VIAL_OP_CARET_EQ, VIAL_OP_LSHIFT_EQ,
    VIAL_OP_RSHIFT_EQ,
    VIAL_OP_COUNT
} vial_op_t;

// The binary operator of an augmented assignment: += is +
static inline vial_op_t vial_op_of_aug(vial_op_t op) {
    switch (op) {
    case VIAL_OP_PLUS_EQ:    return VIAL_OP_PLUS;    case VIAL_OP_MINUS_EQ:   return VIAL_OP_MINUS;
    case VIAL_OP_STAR_EQ:    return VIAL_OP_STAR;    case VIAL_OP_SLASH_EQ:   return VIAL_OP_SLASH;
    case VIAL_OP_DSLASH_EQ:  return VIAL_OP_DSLASH;  case VIAL_OP_PERCENT_EQ: return VIAL_OP_PERCENT;
    case VIAL_OP_POW_EQ:     return VIAL_OP_POW;     case VIAL_OP_AT_EQ:      return VIAL_OP_AT;
    case VIAL_OP_AMP_EQ:     return VIAL_OP_AMP;     case VIAL_OP_PIPE_EQ:    return VIAL_OP_PIPE;
    case VIAL_OP_CARET_EQ:   return VIAL_OP_CARET;   case VIAL_OP_LSHIFT_EQ:  return VIAL_OP_LSHIFT;
    case VIAL_OP_RSHIFT_EQ:  return VIAL_OP_RSHIFT;
    default: return op;
    }
}

enum {
    VIAL_STR_RAW    = 1 << 0,
    VIAL_STR_BYTES  = 1 << 1,
    VIAL_STR_FORMAT = 1 << 2,   // an f-string, which VIAL does not have
    VIAL_STR_TRIPLE = 1 << 3,
    VIAL_STR_UNCLOSED = 1 << 4,
    VIAL_TOK_REPORTED = 1 << 15,  // the lexer reported this token already (a closer that matched no opener)
};

typedef struct vial_token_t {
    md_vial_token_kind_t kind;
    md_vial_span_t       span;
    uint16_t             sub;       // vial_kw_t for keywords, vial_op_t for operators and punctuation
    uint16_t             flags;     // VIAL_STR_* for strings
} vial_token_t;

// Splits src into tokens, ending with MD_VIAL_TOKEN_EOF. Reports E0101, E0102 and E0103.
vial_token_t* vial_lex(md_str_t src, vial_diags_t* diags, md_allocator_i* alloc);

const char* vial_kw_str(vial_kw_t kw);

// ### UNITS ###
// The names that may follow a number, `10 ns`, and the strings, `1.5 'kJ/mol'`. Both fill unit when it is not NULL.

#include <core/md_unit.h>
bool vial_unit_name(md_str_t name, struct md_unit_t* unit);
bool vial_unit_string(md_str_t text, struct md_unit_t* unit);
// The length of the unit name that starts at pos of src, as one follows a number: the longest of the table, kJ/mol
// before kJ, ending where a word ends; 0 when none does
size_t vial_unit_name_at(md_str_t src, size_t pos);
// The unit values of unit's dimension are held in, and the factor that takes a value in unit to it: true when unit is
// not that one already. A number without a dimension has the factor of its scale, as nm/Å has 10. False for a
// dimension VIAL has no scale of its own for, a pressure's, which stays as it came.
bool vial_unit_canonical(struct md_unit_t unit, struct md_unit_t* canonical, double* factor);
size_t vial_unit_force_text(struct md_unit_t unit, char* buf, size_t cap);
const char* vial_op_str(vial_op_t op);
const char* vial_token_kind_str(md_vial_token_kind_t kind);

// One line per token, "KIND beg..end text", for golden tests
md_str_t vial_tokens_dump(const vial_token_t* tokens, md_str_t src, md_allocator_i* alloc);

// The diagnostics of the prelude compiled with a program: none, unless the prelude has a mistake. For the tests.
size_t md_vial__prelude_diagnostics(const md_vial_program_t* prog, const md_vial_diagnostic_t** out);

// What the checker gives for the statement on a line of a program: the types of the names it binds (or of the
// expression), the stage and pass of the first, and its static value when known. For the spec harness.
typedef struct md_vial__result_t {
    int  num_types;
    char types[4][128];
    bool typed;         // every type is known: none is an error
    char stage[24];
    int  pass;
    bool has_value;
    char value[96];
} md_vial__result_t;
bool md_vial__line_result(const md_vial_program_t* prog, uint32_t line, md_vial__result_t* r);

// The program's array IR, for the tests
struct vial_ir_t;
const struct vial_ir_t* md_vial__ir(const md_vial_program_t* prog);
const struct vial_ir_t* md_vial__run_ir(const md_vial_program_t* prog);   // inlined, for evaluation; NULL when not
// The reference's index of functions as markdown, from what md_vial_doc says of every name: what
// docs/vial_reference.md holds between its two markers. For the tests, and to write it anew.
md_str_t md_vial__reference_index(md_allocator_i* alloc);
// The script's source, and the line, from 1, of an offset into it
md_str_t md_vial__src(const md_vial_program_t* prog);
uint32_t md_vial__line_of(const md_vial_program_t* prog, uint32_t offset);
// The value in md_vial__ir of the expression hover shows at offset, and its span; 0 when it has none
uint32_t md_vial__hover_value(const md_vial_program_t* prog, uint32_t offset, md_vial_span_t* span);
uint32_t md_vial__expr_value(const md_vial_program_t* prog, uint32_t expr);  // its value in the IR as lowered, 0 none
// What hover shows for expr: a literal argument of a selection, or the index into one, is shown as that selection.
// One of a list indexing, 'O' in s[['CA', 'O']], is its column of the sets selected; one of a list argument, 'GLY' in
// residue(['ALA', 'GLY']), is the selection evaluated with the list holding it alone. Anything else is itself.
typedef struct md_vial__pick_t {
    int64_t         col;        // the column of the sets drawn, or -1
    bool            narrow;     // one item of a list argument: the spans below are set
    md_vial_span_t  list, item; // the list, and the item hovered
    md_vial_span_t  call;       // the selection
} md_vial__pick_t;
uint32_t md_vial__expr_target(const md_vial_program_t* prog, uint32_t expr, md_vial__pick_t* pick);
// The script compiled with the list of pick->narrow holding its item alone, against sys and run, and the selection's
// node in it (*expr); NULL when the selection is not there. Freed with md_vial_program_free.
md_vial_program_t* md_vial__narrowed(const md_vial_program_t* prog, const md_vial__pick_t* pick, const struct md_system_t* sys, md_str_t run, uint32_t* expr);
// A value of md_vial__ir's top level as it is in md_vial__run_ir; 0 when it has none there
uint32_t md_vial__run_value(const md_vial_program_t* prog, uint32_t v);
