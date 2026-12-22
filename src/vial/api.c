#include "check.h"

#include <md_system.h>
#include <md_element.h>
#include <md_attributes.h>
#include <md_fragment.h>
#include "infer.h"
#include "ir.h"
#include "builtins.h"
#include "infer_internal.h"
#include "select.h"
#include "accum.h"

#include <core/md_array.h>
#include <core/md_allocator.h>
#include <core/md_os.h>
#include <stdlib.h>

#include <core/md_arena_allocator.h>
#include <core/md_common.h>

#include <string.h>
#include <stdio.h>

struct md_vial_program_t {
    md_allocator_i*  arena;
    md_str_t            src;
    vial_token_t*    tokens;
    md_vial_token_t* pub_tokens;
    vial_diags_t     diags;
    vial_tree_t      tree;
    vial_check_t     check;
    vial_types_t     types;
    vial_ir_t        ir;        // the script lowered
    vial_ir_t        run_ir;    // and inlined, for evaluation; empty when it does not inline
    bool             has_run_ir;
    uint32_t*        run_of;    // by value of ir: its value in run_ir, for the top level
    md_vial_output_t* outputs;  // md_array
    md_vial_mark_t*  marks;     // md_array, made when compiling
    // The prelude, compiled with every script
    md_str_t            prelude_src;
    vial_diags_t     prelude_diags;
    vial_tree_t      prelude;
};

#include <vial_prelude.inl>   // prelude_vial[], prelude_vial_size: src/vial/prelude.vial, embedded when configuring

static md_vial_stage_t public_stage(const vial_type_t* t) {
    switch (t->stage) {
    case VIAL_STAGE_FRAME: return MD_VIAL_STAGE_FRAME;
    case VIAL_STAGE_TRAJECTORY: return (t->flags & VIAL_TYPE_PER_FRAME) ? MD_VIAL_STAGE_TRAJECTORY_PER_FRAME : MD_VIAL_STAGE_TRAJECTORY;
    default: return MD_VIAL_STAGE_STATIC;
    }
}

static uint32_t public_pass(const vial_type_t* t) { return t->stage != VIAL_STAGE_STATIC && t->pass == 0 ? 1 : t->pass; }

static void target_names(const vial_tree_t* t, vial_node_id target, vial_node_id** out, md_allocator_i* alloc);
static void make_marks(md_vial_program_t* prog);

// A name's value in the inlined IR, 0 when it has none
static vial_ssa_t run_output(const md_vial_program_t* prog, md_str_t name) {
    if (!prog->has_run_ir) return 0;
    for (size_t i = 0; i < md_array_size(prog->run_ir.outputs); ++i) {
        if (md_str_eq(prog->run_ir.outputs[i].name, name)) return prog->run_ir.outputs[i].value;
    }
    return 0;
}

// Whether v is a distribution over bins: what histogram() gives, or an element of it, or what rdf() gives
static bool distribution_of(const vial_ir_t* ir, vial_ssa_t v) {
    uint32_t op = ir->values[v].op;
    if (op != VIAL_IR_NO_OP && ir->ops[op].kind == VIAL_IR_BUILTIN && !strcmp(vial_builtin_at(ir->ops[op].aux)->name, "rdf")) return true;
    if (op != VIAL_IR_NO_OP && ir->ops[op].kind == VIAL_IR_ELEM && ir->ops[op].num_args) op = ir->values[ir->args[ir->ops[op].arg_beg]].op;
    return op != VIAL_IR_NO_OP && ir->ops[op].kind == VIAL_IR_BUILTIN && !strcmp(vial_builtin_at(ir->ops[op].aux)->name, "histogram");
}

// The point cloud op v is made by, sdf or density; NULL for another value
static const char* volume_of(const vial_ir_t* ir, vial_ssa_t v) {
    const uint32_t op = ir->values[v].op;
    if (op == VIAL_IR_NO_OP || ir->ops[op].kind != VIAL_IR_BUILTIN) return NULL;
    const char* name = vial_builtin_at(ir->ops[op].aux)->name;
    return vial_volume_builtin(name) ? name : NULL;
}

// Of a volume made of a point cloud, volume(cloud, ...): the cloud's op, sdf or density; NULL for another value
static const char* made_of(const vial_ir_t* ir, vial_ssa_t v) {
    const uint32_t op = ir->values[v].op;
    if (op == VIAL_IR_NO_OP || ir->ops[op].kind != VIAL_IR_BUILTIN || strcmp(vial_builtin_at(ir->ops[op].aux)->name, "volume")) return NULL;
    for (uint32_t i = 0; i < ir->ops[op].num_args; ++i) {
        const char* c = volume_of(ir, ir->args[ir->ops[op].arg_beg + i]);
        if (c) return c;
    }
    return NULL;
}

// What is added up over the frames (accum.h), a volume or an rdf, is at the top level: one inside a map, as a
// comprehension or a def mapped over groups gives, would be an array of them, which is not supported yet (E0406). The
// program is not evaluated.
static bool accums_at_top(md_vial_program_t* prog) {
    const vial_ir_t* ir = &prog->run_ir;
    const uint32_t top = ir->funcs[0].body;
    bool ok = true;
    for (size_t i = 0; i < md_array_size(ir->ops); ++i) {
        const vial_ir_op_t* op = &ir->ops[i];
        if (op->kind != VIAL_IR_BUILTIN || op->parent == top || !vial_accum_builtin(vial_builtin_at(op->aux)->name)) continue;
        if (!vial_diag_at(&prog->diags, op->span.beg)) {
            const char* name = vial_builtin_at(op->aux)->name;
            vial_diag(&prog->diags, "E0406", op->span, "`%s` is added up over the frames at the top level; an array of %s, from a comprehension or a def mapped over groups, is not supported yet",
                name, vial_volume_builtin(name) ? "volumes" : "them");
        }
        ok = false;
    }
    if (!ok) vial_diags_sort(&prog->diags);
    return ok;
}

// The published values: top-level names, bound once each, to what can be published
static void collect_outputs(md_vial_program_t* prog) {
    const vial_tree_t* t = &prog->tree;
    // Fingerprints share what they hash
    const size_t nv = prog->has_run_ir ? md_array_size(prog->run_ir.values) : 0;
    uint64_t* memo = nv ? md_alloc(prog->arena, nv * sizeof(uint64_t)) : NULL;
    if (memo) memset(memo, 0, nv * sizeof(uint64_t));
    const vial_node_id root = t->root;
    for (uint32_t i = 0; i < t->nodes[root].child_count; ++i) {
        const vial_node_id s = vial_child(t, root, i);
        if (t->nodes[s].kind != VIAL_N_ASSIGN || t->nodes[s].child_count < 2) continue;
        vial_node_id* names = NULL;
        for (uint32_t k = 0; k + 1 < t->nodes[s].child_count; ++k) target_names(t, vial_child(t, s, k), &names, prog->arena);
        for (size_t k = 0; k < md_array_size(names); ++k) {
            const vial_node_id nn = names[k];
            const md_vial_span_t sp = t->nodes[nn].span;
            const md_str_t name = {prog->src.ptr + sp.beg, sp.end - sp.beg};
            const vial_type_t* ty = &prog->types.types[nn];
            if (!vial_types_published(name, ty)) continue;
            const bool number = ty->dtype == VIAL_DT_BOOL || ty->dtype == VIAL_DT_INT || ty->dtype == VIAL_DT_FLOAT || ty->dtype == VIAL_DT_FLOAT64;
            const bool set = ty->dtype == VIAL_DT_SET;
            const vial_ssa_t rv = run_output(prog, name);
            const char* vol = rv ? volume_of(&prog->run_ir, rv) : NULL;
            const char* made = rv && !vol ? made_of(&prog->run_ir, rv) : NULL;
            if (!(number && (ty->ndim <= 2 || ((vol || made) && ty->ndim == 3))) && !set) continue;
            md_vial_output_t o = {.name = name, .span = sp, .stage = public_stage(ty), .pass = public_pass(ty), .selection = set};
            vial_type_print(o.type, sizeof(o.type), ty);
            if (o.stage == MD_VIAL_STAGE_FRAME || o.stage == MD_VIAL_STAGE_TRAJECTORY_PER_FRAME) o.flags |= MD_VIAL_OUTPUT_TEMPORAL;
            if (ty->period_end > ty->period_beg) o.flags |= MD_VIAL_OUTPUT_PERIODIC;
            if (vol) o.flags |= MD_VIAL_OUTPUT_POINT_CLOUD | (!strcmp(vol, "sdf") ? MD_VIAL_OUTPUT_SDF : 0);
            if (made) o.flags |= MD_VIAL_OUTPUT_VOLUME | (!strcmp(made, "sdf") ? MD_VIAL_OUTPUT_SDF : 0);
            if (rv && vial_value_is_matrix(&prog->run_ir, rv)) o.flags |= MD_VIAL_OUTPUT_MATRIX;
            if (rv) {
                o.fingerprint = vial_ir_fingerprint(&prog->run_ir, rv, prog->check.sys, prog->check.run, memo);
                if (distribution_of(&prog->run_ir, rv)) o.flags |= MD_VIAL_OUTPUT_DISTRIBUTION;
            }
            md_array_push(prog->outputs, o, prog->arena);
        }
    }
}

// The prelude, lexed, parsed and resolved once for every program: it depends on no script and no system, and it was
// most of what compiling a short script, or a filter, cost. Read only once made; never freed.
static struct {
    volatile uint64_t   ticket;     // the first to take one builds it
    volatile uint64_t   ready;
    md_allocator_i*     arena;
    vial_diags_t        diags;
    vial_tree_t         tree;
    vial_names_t        names;
} shared_prelude;

static void prelude_build(void) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_KILOBYTES(256));
    const md_str_t src = {(const char*)prelude_vial, prelude_vial_size - 1};
    vial_diags_init(&shared_prelude.diags, src, arena);
    vial_token_t* tokens = vial_lex(src, &shared_prelude.diags, arena);
    shared_prelude.tree = vial_parse(tokens, src, &shared_prelude.diags, arena);
    vial_check_prelude(&shared_prelude.tree, src, &shared_prelude.diags, &shared_prelude.names, arena);
    shared_prelude.arena = arena;
}

static void prelude_ensure(void) {
    if (md_atomic_load64(&shared_prelude.ready)) return;
    if (md_atomic_fetch_add64(&shared_prelude.ticket, 1) == 0) {
        prelude_build();
        md_atomic_fetch_add64(&shared_prelude.ready, 1);
        return;
    }
    while (!md_atomic_load64(&shared_prelude.ready)) md_thread_sleep(0);
}

md_vial_program_t* md_vial_compile(md_str_t src, const md_vial_compile_desc_t* desc, md_allocator_i* alloc) {
    (void)desc;
    md_allocator_i* arena = md_arena_allocator_create(alloc, MD_KILOBYTES(64));
    if (!arena) return NULL;
    md_vial_program_t* prog = md_alloc(arena, sizeof(md_vial_program_t));
    memset(prog, 0, sizeof(*prog));
    prog->arena = arena;
    prog->src = md_alloc_str(arena, src);

    vial_diags_init(&prog->diags, prog->src, arena);
    prog->tokens = vial_lex(prog->src, &prog->diags, arena);
    prog->tree = vial_parse(prog->tokens, prog->src, &prog->diags, arena);

    const bool with_prelude = !(desc && (desc->flags & MD_VIAL_COMPILE_NO_PRELUDE));
    if (with_prelude) {
        prelude_ensure();
        prog->prelude_src = (md_str_t){(const char*)prelude_vial, prelude_vial_size - 1};
        prog->prelude_diags = shared_prelude.diags;     // read only: what the prelude itself says, normally nothing
        prog->prelude = shared_prelude.tree;
    }

    prog->check = (vial_check_t){.tree = &prog->tree, .src = prog->src, .diags = &prog->diags,
        .prelude = with_prelude ? &prog->prelude : NULL, .prelude_resolved = with_prelude ? &shared_prelude.names : NULL,
        .prelude_src = prog->prelude_src,
        .prelude_diags = &prog->prelude_diags, .sys = desc ? desc->sys : NULL,
        .num_frames = desc ? desc->num_frames : 0, .run = desc ? md_alloc_str(arena, desc->run) : (md_str_t){0}, .alloc = arena};
    if (desc && desc->num_sets && desc->sets) {
        // The stored selections, copied: those with a name a script may bind
        md_vial_named_set_t* st = md_alloc(arena, desc->num_sets * sizeof(md_vial_named_set_t));
        size_t n = 0;
        for (size_t i = 0; i < desc->num_sets; ++i) {
            const md_vial_named_set_t* s = &desc->sets[i];
            if (!md_vial_name_valid(s->name)) continue;
            if (s->ndim > 2 || (s->ndim && !s->offsets)) continue;
            uint32_t* at = md_alloc(arena, (s->num_atoms ? s->num_atoms : 1) * sizeof(uint32_t));
            if (s->num_atoms) memcpy(at, s->atoms, s->num_atoms * sizeof(uint32_t));
            md_vial_named_set_t c = {.name = md_alloc_str(arena, s->name), .atoms = at, .num_atoms = s->num_atoms, .ndim = s->ndim};
            if (s->ndim) {
                const size_t count = (size_t)s->dims[0] * (s->ndim > 1 ? s->dims[1] : 1);
                if (s->offsets[count] > s->num_atoms) continue;
                uint32_t* off = md_alloc(arena, (count + 1) * sizeof(uint32_t));
                memcpy(off, s->offsets, (count + 1) * sizeof(uint32_t));
                c.dims[0] = s->dims[0];
                c.dims[1] = s->ndim > 1 ? s->dims[1] : 0;
                c.offsets = off;
            }
            st[n++] = c;
        }
        prog->check.stored = st;
        prog->check.num_stored = n;
    }
    if (!prog->check.num_frames && prog->check.sys && !md_str_empty(prog->check.run)) {
        // The run's frame axis
        char path[256];
        snprintf(path, sizeof(path), "%.*s/time", (int)prog->check.run.len, prog->check.run.ptr);
        const md_attribute_t* time = md_attributes_find(&prog->check.sys->attributes, md_str_from_cstr(path));
        if (time && time->format.rank >= 1) prog->check.num_frames = time->format.shape[0];
    }
    vial_ir_init(&prog->ir, arena);
    prog->check.ir = &prog->ir;
    vial_check_names(&prog->check);
    vial_check_types(&prog->check, &prog->types);
    if (!md_array_size(prog->ir.failures)) prog->has_run_ir = vial_ir_inline_map(&prog->ir, &prog->run_ir, arena, &prog->run_of);
    if (prog->has_run_ir && !accums_at_top(prog)) prog->has_run_ir = false;
    if (prog->has_run_ir) {
        vial_ir_pairs(&prog->run_ir, arena);
        vial_ir_contract(&prog->run_ir, arena);
    }

    collect_outputs(prog);
    make_marks(prog);

    const size_t n = md_array_size(prog->tokens);
    md_array_resize(prog->pub_tokens, n, arena);
    for (size_t i = 0; i < n; ++i) {
        prog->pub_tokens[i] = (md_vial_token_t){.kind = prog->tokens[i].kind, .span = prog->tokens[i].span};
    }
    return prog;
}

void md_vial_program_free(md_vial_program_t* prog) {
    if (prog) md_arena_allocator_destroy(prog->arena);
}

size_t md_vial_diagnostics(const md_vial_program_t* prog, const md_vial_diagnostic_t** out) {
    if (!prog) { if (out) *out = NULL; return 0; }
    if (out) *out = prog->diags.items;
    return md_array_size(prog->diags.items);
}

size_t md_vial_tokens(const md_vial_program_t* prog, const md_vial_token_t** out) {
    if (!prog) { if (out) *out = NULL; return 0; }
    if (out) *out = prog->pub_tokens;
    return md_array_size(prog->pub_tokens);
}

size_t md_vial__prelude_diagnostics(const md_vial_program_t* prog, const md_vial_diagnostic_t** out) {
    if (!prog) { if (out) *out = NULL; return 0; }
    if (out) *out = prog->prelude_diags.items;
    return md_array_size(prog->prelude_diags.items);
}

// The names a statement binds, flattened in order
static void target_names(const vial_tree_t* t, vial_node_id target, vial_node_id** out, md_allocator_i* alloc) {
    const vial_node_kind_t k = (vial_node_kind_t)t->nodes[target].kind;
    if (k == VIAL_N_NAME) { md_array_push(*out, target, alloc); return; }
    if (k == VIAL_N_TUPLE || k == VIAL_N_LIST) {
        for (uint32_t i = 0; i < t->nodes[target].child_count; ++i) target_names(t, vial_child(t, target, i), out, alloc);
    }
}

bool md_vial__line_result(const md_vial_program_t* prog, uint32_t line, md_vial__result_t* r) {
    memset(r, 0, sizeof(*r));
    const vial_tree_t* t = &prog->tree;
    const vial_node_id root = t->root;
    for (uint32_t i = 0; i < t->nodes[root].child_count; ++i) {
        const vial_node_id s = vial_child(t, root, i);
        if (vial_line_of(&prog->diags, t->nodes[s].span.beg) != line) continue;
        vial_node_id* nodes = NULL;
        if (t->nodes[s].kind == VIAL_N_ASSIGN) {
            const uint32_t n = t->nodes[s].child_count;
            if (n >= 2) target_names(t, vial_child(t, s, 0), &nodes, prog->arena);
        } else if (t->nodes[s].kind == VIAL_N_EXPR_STMT) {
            md_array_push(nodes, vial_child(t, s, 0), prog->arena);
        }
        if (!md_array_size(nodes)) return false;
        r->num_types = 0;
        r->typed = true;
        for (size_t k = 0; k < md_array_size(nodes) && k < 4; ++k) {
            const vial_type_t* ty = &prog->types.types[nodes[k]];
            if (vial_type_is_error(ty)) r->typed = false;
            vial_type_print(r->types[k], sizeof(r->types[k]), ty);
            r->num_types += 1;
        }
        const vial_type_t* first = &prog->types.types[nodes[0]];
        snprintf(r->stage, sizeof(r->stage), "%s", vial_stage_str(first));
        r->pass = first->stage != VIAL_STAGE_STATIC && first->pass == 0 ? 1 : first->pass;    // frame values are pass 1
        const vial_value_t* v = &prog->types.values[nodes[0]];
        if (vial_value_is_scalar(v)) { r->has_value = true; vial_value_print(r->value, sizeof(r->value), v); }
        return true;
    }
    return false;
}

size_t md_vial_outputs(const md_vial_program_t* prog, const md_vial_output_t** out) {
    if (!prog) { if (out) *out = NULL; return 0; }
    if (out) *out = prog->outputs;
    return md_array_size(prog->outputs);
}

// The smallest expression with a type whose span holds offset, or 0. Expressions inside a def's body are typed per call
// and have no one type: hover shows them at the calls.
// An expression with a type: what hover shows, the editor marks and drawing takes
static bool is_expr(const md_vial_program_t* prog, vial_node_id i) {
    const vial_tree_t* t = &prog->tree;
    if (!i || i >= md_array_size(t->nodes)) return false;
    const vial_node_t* n = &t->nodes[i];
    if (n->kind < VIAL_N_NAME || n->kind == VIAL_N_CMPOP || n->kind == VIAL_N_KWARG || n->kind == VIAL_N_SLICE || n->kind == VIAL_N_UNIT) return false;
    return i < md_array_size(prog->types.typed) && prog->types.typed[i] && !vial_type_is_error(&prog->types.types[i]);
}

static vial_node_id hover_node(const md_vial_program_t* prog, uint32_t offset) {
    const vial_tree_t* t = &prog->tree;
    vial_node_id best = 0;
    uint32_t best_len = UINT32_MAX;
    for (vial_node_id i = 1; i < md_array_size(t->nodes); ++i) {
        const vial_node_t* n = &t->nodes[i];
        if (offset < n->span.beg || offset >= n->span.end) continue;
        if (!is_expr(prog, i)) continue;
        const uint32_t len = n->span.end - n->span.beg;
        if (len < best_len) { best = i; best_len = len; }
    }
    return best;
}

uint32_t md_vial_expr_at(const md_vial_program_t* prog, uint32_t offset) { return prog ? hover_node(prog, offset) : 0; }

bool md_vial_hover(const md_vial_program_t* prog, uint32_t offset, md_vial_hover_t* out) {
    memset(out, 0, sizeof(*out));
    return prog && md_vial_expr_info(prog, hover_node(prog, offset), out);
}

size_t md_vial_marks(const md_vial_program_t* prog, const md_vial_mark_t** out) {
    if (out) *out = prog ? prog->marks : NULL;
    return prog ? md_array_size(prog->marks) : 0;
}

// Every expression with a type, and how many of them hold it
static void make_marks(md_vial_program_t* prog) {
    const vial_tree_t* t = &prog->tree;
    const vial_names_t* nm = &prog->check.names;
    for (vial_node_id i = 1; i < md_array_size(t->nodes); ++i) {
        if (!is_expr(prog, i)) continue;
        uint32_t depth = 0;
        for (vial_node_id p = i < md_array_size(nm->parent) ? nm->parent[i] : 0; p; p = p < md_array_size(nm->parent) ? nm->parent[p] : 0) {
            if (is_expr(prog, p)) ++depth;
        }
        md_vial_mark_t m = {.expr = i, .span = t->nodes[i].span, .depth = depth};
        md_array_push(prog->marks, m, prog->arena);
    }
    // In source order: by start, the outer first
    const size_t n = md_array_size(prog->marks);
    for (size_t i = 1; i < n; ++i) {
        const md_vial_mark_t m = prog->marks[i];
        size_t j = i;
        while (j && (prog->marks[j - 1].span.beg > m.span.beg || (prog->marks[j - 1].span.beg == m.span.beg && prog->marks[j - 1].span.end < m.span.end))) {
            prog->marks[j] = prog->marks[j - 1];
            --j;
        }
        prog->marks[j] = m;
    }
}

// A literal shown through what it selects: 'ALA' in residue('ALA') is those residues, 'CA' in s['CA'] or s.particle('CA')
// those particles, 5 in within(5, of=x) what is within, 'O' in s[['CA', 'C', 'O']] its column of the sets selected and
// 'GLY' in residue(['ALA', 'GLY']) the residues named GLY. The literal, a list of them or a number with a unit or sign,
// as an argument of a call or the index of a subscript that makes a set: that call or subscript, with the column when
// the literal is one of a list indexing and the list and item when it is one of a list argument. A list there, [0, 1, 2]
// in particle[[0, 1, 2]], is the call or subscript, every column. A literal anywhere else, 90 in percentile(x, 90) or
// 2 in x + 2, is itself.
static vial_node_id literal_context(const md_vial_program_t* prog, vial_node_id n, md_vial__pick_t* pick) {
    const vial_tree_t* t = &prog->tree;
    const vial_names_t* nm = &prog->check.names;
    if (!n || n >= md_array_size(nm->parent)) return n;
    switch (t->nodes[n].kind) {
    case VIAL_N_INT: case VIAL_N_FLOAT: case VIAL_N_STRING: case VIAL_N_RANGE: case VIAL_N_LIST: break;
    default: return n;
    }
    vial_node_id c = n, p = nm->parent[c];
    while (p && (t->nodes[p].kind == VIAL_N_QUANTITY || t->nodes[p].kind == VIAL_N_UNARY)) { c = p; p = nm->parent[c]; }
    vial_node_id list = 0, item = c;
    int64_t at = -1;
    if (t->nodes[n].kind != VIAL_N_LIST && p && t->nodes[p].kind == VIAL_N_LIST) {
        for (uint32_t i = 0; i < t->nodes[p].child_count; ++i) if (vial_child(t, p, i) == c) at = i;
        list = p;
        c = p; p = nm->parent[c];
    }
    if (p && t->nodes[p].kind == VIAL_N_KWARG) { c = p; p = nm->parent[c]; }
    if (!p) return n;
    const vial_node_kind_t pk = t->nodes[p].kind;
    const bool arg = pk == VIAL_N_CALL && vial_child(t, p, 0) != c;
    const bool index = pk == VIAL_N_SUBSCRIPT && vial_child(t, p, 1) == c;
    if (!(arg || index) || !is_expr(prog, p) || prog->types.types[p].dtype != VIAL_DT_SET) return n;
    if (index) pick->col = at;
    if (arg && list) {
        pick->narrow = true;
        pick->list = t->nodes[list].span;
        pick->item = t->nodes[item].span;
        pick->call = t->nodes[p].span;
    }
    return p;
}

md_vial_program_t* md_vial__narrowed(const md_vial_program_t* prog, const md_vial__pick_t* pick, const md_system_t* sys, md_str_t run, uint32_t* expr) {
    if (expr) *expr = 0;
    if (!prog || !pick || !pick->narrow || pick->list.end > prog->src.len || pick->item.beg < pick->list.beg || pick->item.end > pick->list.end) return NULL;
    md_allocator_i* alloc = md_get_heap_allocator();
    const md_str_t src = prog->src;
    const size_t len = src.len - (pick->list.end - pick->list.beg) + (pick->item.end - pick->item.beg);
    char* text = md_alloc(alloc, len + 1);
    size_t n = 0;
    md_memcpy(text, src.ptr, pick->list.beg); n += pick->list.beg;
    md_memcpy(text + n, src.ptr + pick->item.beg, pick->item.end - pick->item.beg); n += pick->item.end - pick->item.beg;
    md_memcpy(text + n, src.ptr + pick->list.end, src.len - pick->list.end); n += src.len - pick->list.end;
    text[n] = 0;
    md_vial_program_t* np = md_vial_compile((md_str_t){text, n}, &(md_vial_compile_desc_t){.sys = sys, .run = run}, alloc);
    md_free(alloc, text, len + 1);
    if (!np) return NULL;
    // The selection, where it was: the text before the list is the same, and the call lost the list's other items
    const uint32_t end = pick->call.end - (pick->list.end - pick->list.beg) + (pick->item.end - pick->item.beg);
    for (vial_node_id i = 1; i < md_array_size(np->tree.nodes); ++i) {
        const vial_node_t* nd = &np->tree.nodes[i];
        if (nd->kind != VIAL_N_CALL || nd->span.beg != pick->call.beg || nd->span.end != end || !is_expr(np, i)) continue;
        if (expr) *expr = i;
        return np;
    }
    md_vial_program_free(np);
    return NULL;
}

uint32_t md_vial__expr_target(const md_vial_program_t* prog, uint32_t expr, md_vial__pick_t* pick) {
    md_vial__pick_t pk = {.col = -1};
    if (prog && expr) expr = literal_context(prog, expr, &pk);
    const uint32_t v = md_vial__expr_value(prog, expr);
    if (!v) pk = (md_vial__pick_t){.col = -1};
    if (pick) *pick = pk;
    return v;
}

uint32_t md_vial__expr_value(const md_vial_program_t* prog, uint32_t expr) {
    if (!prog || !is_expr(prog, expr) || expr - prog->types.base >= md_array_size(prog->types.ssa)) return 0;
    const vial_ir_t* ir = &prog->ir;
    const uint32_t top = md_array_size(ir->funcs) ? ir->funcs[0].body : 0;
    // An expression inside a comprehension's body has its value once per element, in the map's own region, which
    // cannot be read on its own: what hover shows and draws for it is the comprehension, every element
    for (vial_node_id n = expr; n && n < md_array_size(prog->types.ssa) + prog->types.base; n = prog->check.names.parent[n]) {
        if (!is_expr(prog, n)) continue;
        const vial_ssa_t v = prog->types.ssa[n - prog->types.base];
        if (!v) continue;
        if (v < md_array_size(ir->values) && ir->values[v].region != top) continue;
        return v;
    }
    return 0;
}

bool md_vial_expr_info(const md_vial_program_t* prog, uint32_t expr, md_vial_hover_t* out) {
    memset(out, 0, sizeof(*out));
    if (!prog || !is_expr(prog, expr)) return false;
    const vial_node_id best = expr;
    const vial_type_t* ty = &prog->types.types[best];
    out->span = prog->tree.nodes[best].span;
    vial_type_print(out->type, sizeof(out->type), ty);
    out->stage = public_stage(ty);
    out->pass = public_pass(ty);
    const vial_value_t* v = &prog->types.values[best];
    if (vial_value_is_scalar(v)) vial_value_print(out->value, sizeof(out->value), v);
    for (size_t i = 0; i < md_array_size(prog->types.notes); ++i) {
        if (prog->types.notes[i].node == best) snprintf(out->note, sizeof(out->note), "%s", prog->types.notes[i].text);
    }
    if (ty->dtype != VIAL_DT_TUPLE && ty->unit_kind == VIAL_UNIT_KNOWN && !md_unit_is_none(ty->unit)) {
        // The type prints its dtype and extents, then a space and the unit: neither of the first has a space
        char u[128];
        const size_t un = vial_unit_print(u, sizeof(u), ty->unit);
        const char* sp = strchr(out->type, ' ');
        if (sp && un && strncmp(sp + 1, u, un) == 0) {
            out->unit = ty->unit;
            out->unit_at = (uint32_t)(sp + 1 - out->type);
            out->unit_len = (uint32_t)un;
            if (v->kind == VIAL_VAL_FLOAT) { out->has_number = true; out->number = v->f; }
            else if (v->kind == VIAL_VAL_INT) { out->has_number = true; out->number = (double)v->i; }
        }
    }
    return true;
}

uint32_t md_vial__hover_value(const md_vial_program_t* prog, uint32_t offset, md_vial_span_t* span) {
    if (!prog) return 0;
    const vial_node_id n = hover_node(prog, offset);
    if (!n || n - prog->types.base >= md_array_size(prog->types.ssa)) return 0;
    if (span) *span = prog->tree.nodes[n].span;
    return prog->types.ssa[n - prog->types.base];
}

const struct vial_ir_t* md_vial__ir(const md_vial_program_t* prog) { return prog ? &prog->ir : NULL; }

md_str_t md_vial__src(const md_vial_program_t* prog) { return prog ? prog->src : (md_str_t){0}; }

uint32_t md_vial__line_of(const md_vial_program_t* prog, uint32_t offset) { return prog ? vial_line_of(&prog->diags, offset) : 0; }

uint32_t md_vial__run_value(const md_vial_program_t* prog, uint32_t v) {
    if (!prog || !prog->has_run_ir || !prog->run_of || v >= md_array_size(prog->ir.values)) return 0;
    return prog->run_of[v];
}
const struct vial_ir_t* md_vial__run_ir(const md_vial_program_t* prog) { return prog && prog->has_run_ir ? &prog->run_ir : NULL; }

// ### EDITOR ###

size_t md_vial_keywords(md_str_t* out, size_t cap) {
    size_t n = 0;
    for (int k = VIAL_KW_NONE + 1; k < VIAL_KW_COUNT; ++k, ++n) {
        if (out && n < cap) out[n] = md_str_from_cstr(vial_kw_str((vial_kw_t)k));
    }
    return n;
}

static bool ident_char(char c) { return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') || c == '_'; }

// The prelude's top-level defs a script calls: those not starting with _, read from its source
static size_t prelude_defs(md_str_t* out, size_t cap) {
    const md_str_t src = {(const char*)prelude_vial, prelude_vial_size - 1};
    size_t n = 0;
    for (size_t i = 0; i + 4 < src.len; ++i) {
        if ((i && src.ptr[i - 1] != '\n') || strncmp(src.ptr + i, "def ", 4)) continue;
        size_t e = i + 4;
        while (e < src.len && ident_char(src.ptr[e])) ++e;
        if (e == i + 4 || src.ptr[i + 4] == '_') continue;
        if (out && n < cap) out[n] = (md_str_t){src.ptr + i + 4, e - i - 4};
        ++n;
    }
    return n;
}

static bool is_prelude_def(md_str_t name) {
    md_str_t defs[64];
    const size_t n = MD_MIN(prelude_defs(defs, 64), 64);
    for (size_t i = 0; i < n; ++i) if (md_str_eq(defs[i], name)) return true;
    return false;
}

size_t md_vial_builtin_names(md_str_t* out, size_t cap) {
    size_t n = 0;
    for (size_t i = 0; i < vial_builtin_count(); ++i) {
        const char* nm = vial_builtin_at(i)->name;
        if (nm[0] == '_') continue;
        if (out && n < cap) out[n] = md_str_from_cstr(nm);
        ++n;
    }
    md_str_t defs[64];
    const size_t nd = MD_MIN(prelude_defs(defs, 64), 64);
    for (size_t i = 0; i < nd; ++i) {
        if (vial_builtin_find(defs[i])) continue;
        if (out && n < cap) out[n] = defs[i];
        ++n;
    }
    return n;
}

static bool is_keyword(md_str_t name) {
    for (int k = VIAL_KW_NONE + 1; k < VIAL_KW_COUNT; ++k) if (md_str_eq(name, md_str_from_cstr(vial_kw_str((vial_kw_t)k)))) return true;
    return false;
}

bool md_vial_name_valid(md_str_t name) {
    if (!name.len || (name.ptr[0] >= '0' && name.ptr[0] <= '9')) return false;
    for (size_t i = 0; i < name.len; ++i) if (!ident_char(name.ptr[i])) return false;
    return !is_keyword(name) && !vial_builtin_find(name) && !is_prelude_def(name);
}

// ### WHAT VIAL SAYS OF A NAME ###

// A def's header and docstring in src, at the def that starts at i ("def name(...):"): the call as written, without
// "def " and the colon, into form; the docstring's first line, the text between its quotes, in *doc
static void def_doc(md_str_t src, size_t i, char* form, size_t cap, md_str_t* doc) {
    size_t e = i + 4;
    while (e < src.len && src.ptr[e] != '\n') ++e;
    size_t h = e;
    while (h > i + 4 && (src.ptr[h - 1] == ' ' || src.ptr[h - 1] == '\r')) --h;
    if (h > i + 4 && src.ptr[h - 1] == ':') --h;
    snprintf(form, cap, "%.*s", (int)MD_MIN(h - i - 4, cap - 1), src.ptr + i + 4);
    *doc = (md_str_t){0};
    size_t b = e < src.len ? e + 1 : e;
    while (b < src.len && (src.ptr[b] == ' ' || src.ptr[b] == '\t')) ++b;
    if (b + 6 <= src.len && !strncmp(src.ptr + b, "\"\"\"", 3)) {
        size_t q = b + 3;
        while (q + 2 < src.len && src.ptr[q] != '\n' && strncmp(src.ptr + q, "\"\"\"", 3)) ++q;
        *doc = (md_str_t){src.ptr + b + 3, q - b - 3};
    }
}

// Where the prelude defines name at its top level: the offset of its "def ", or SIZE_MAX
static size_t prelude_def_at(md_str_t name) {
    const md_str_t src = {(const char*)prelude_vial, prelude_vial_size - 1};
    for (size_t i = 0; i + 4 + name.len < src.len; ++i) {
        if ((i && src.ptr[i - 1] != '\n') || strncmp(src.ptr + i, "def ", 4)) continue;
        if (!strncmp(src.ptr + i + 4, name.ptr, name.len) && src.ptr[i + 4 + name.len] == '(') return i;
    }
    return SIZE_MAX;
}

static uint8_t selector_level(md_str_t name);

bool md_vial_doc(md_str_t name, md_vial_doc_t* out) {
    if (!out || !name.len || name.ptr[0] == '_') return false;
    memset(out, 0, sizeof(*out));
    // The prelude's defs first: distance and gyration are its, and no built-in has their names
    const size_t at = prelude_def_at(name);
    if (at != SIZE_MAX) {
        const md_str_t src = {(const char*)prelude_vial, prelude_vial_size - 1};
        out->name = (md_str_t){src.ptr + at + 4, name.len};
        def_doc(src, at, out->forms[0], sizeof(out->forms[0]), &out->doc);
        out->group = MD_STR_LIT("Prelude");
        return true;
    }
    const vial_builtin_t* b = vial_builtin_find(name);
    if (!b) return false;
    out->name = md_str_from_cstr(b->name);
    out->result = b->result ? md_str_from_cstr(b->result) : (md_str_t){0};
    out->doc = b->doc ? md_str_from_cstr(b->doc) : (md_str_t){0};
    out->group = b->group ? md_str_from_cstr(b->group) : (md_str_t){0};
    if (b->flags & VIAL_BUILTIN_SELECTOR) {
        // A selector: the keywords of its level, each as it is written
        const uint8_t lv = selector_level(name);
        const bool kinded = md_str_eq(name, MD_STR_LIT("atom")) || md_str_eq(name, MD_STR_LIT("bead"));
        size_t n = (size_t)snprintf(out->forms[0], sizeof(out->forms[0]), "%s(", b->name);
        bool first = true;
        for (uint8_t key = VIAL_KEY_NONE + 1; key < VIAL_KEY_COUNT && n + 24 < sizeof(out->forms[0]); ++key) {
            if (key == VIAL_KEY_SERIAL || (key == VIAL_KEY_KIND && kinded) || !vial_select_takes(lv, key)) continue;
            n += (size_t)snprintf(out->forms[0] + n, sizeof(out->forms[0]) - n, "%s%s=", first ? "" : ", ", vial_select_key_word(key));
            first = false;
        }
        snprintf(out->forms[0] + n, sizeof(out->forms[0]) - n, ")");
        return true;
    }
    if (b->flags & VIAL_BUILTIN_FUNC) {
        for (uint32_t f = 0; f < 2; ++f) vial_builtin_signature(b, f, true, out->forms[f], sizeof(out->forms[f]));
    }
    return true;
}

size_t md_vial_doc_names(md_str_t* out, size_t cap) {
    // The built-ins by the heading they are listed under, in the order the table first names each heading; then the prelude
    size_t n = 0;
    const size_t nb = vial_builtin_count();
    for (size_t g = 0; g < nb; ++g) {
        const char* group = vial_builtin_at(g)->group;
        bool seen = false;
        for (size_t k = 0; group && k < g && !seen; ++k) seen = vial_builtin_at(k)->group && !strcmp(vial_builtin_at(k)->group, group);
        if (!group || seen) continue;
        for (size_t i = g; i < nb; ++i) {
            const vial_builtin_t* b = vial_builtin_at(i);
            if (!b->group || strcmp(b->group, group)) continue;
            if (out && n < cap) out[n] = md_str_from_cstr(b->name);
            ++n;
        }
    }
    md_str_t defs[64];
    const size_t nd = MD_MIN(prelude_defs(defs, 64), 64);
    for (size_t i = 0; i < nd; ++i) {
        if (out && n < cap) out[n] = defs[i];
        ++n;
    }
    return n;
}

bool md_vial_doc_at(const md_vial_program_t* prog, uint32_t offset, md_vial_doc_t* out) {
    if (!prog || !out) return false;
    const vial_tree_t* t = &prog->tree;
    for (vial_node_id i = 1; i < md_array_size(t->nodes); ++i) {
        const vial_node_t* nd = &t->nodes[i];
        if (nd->kind != VIAL_N_NAME || offset < nd->span.beg || offset > nd->span.end) continue;
        const md_str_t name = {prog->src.ptr + nd->span.beg, nd->span.end - nd->span.beg};
        const vial_symbol_t* sym = vial_names_symbol(&prog->check.names, i);
        if (sym && sym->kind == VIAL_SYM_DEF && !sym->in_prelude && sym->node) {
            // The script's own def: its header and docstring, as the prelude's
            vial_node_id d = sym->node;
            if (d < md_array_size(t->nodes) && t->nodes[d].kind != VIAL_N_DEF && d < md_array_size(prog->check.names.parent)) d = prog->check.names.parent[d];
            if (!d || d >= md_array_size(t->nodes) || t->nodes[d].kind != VIAL_N_DEF) return false;
            memset(out, 0, sizeof(*out));
            out->name = name;
            def_doc(prog->src, t->nodes[d].span.beg, out->forms[0], sizeof(out->forms[0]), &out->doc);
            return true;
        }
        if (sym && sym->kind != VIAL_SYM_BUILTIN && sym->kind != VIAL_SYM_PRELUDE) return false;   // a name the script binds
        return md_vial_doc(name, out);
    }
    return false;
}

// The reference's index of functions, as markdown: a table under each heading, a row for each name md_vial_doc knows.
// docs/vial_reference.md holds it between two markers, and the tests keep the two the same (vial_spec.index_matches).
md_str_t md_vial__reference_index(md_allocator_i* alloc) {
    char* buf = NULL;
    #define OUT(...) do { char line_[1024]; const int w_ = snprintf(line_, sizeof(line_), __VA_ARGS__); \
                          if (w_ > 0) md_array_push_array(buf, line_, (size_t)MD_MIN(w_, (int)sizeof(line_) - 1), alloc); } while (0)
    md_str_t names[512];
    const size_t n = MD_MIN(md_vial_doc_names(names, 512), 512);
    md_str_t group = {0};
    for (size_t i = 0; i < n; ++i) {
        md_vial_doc_t d;
        if (!md_vial_doc(names[i], &d)) continue;
        if (!md_str_eq(d.group, group)) {
            group = d.group;
            OUT("%s### %.*s\n\n| Written | Gives | What it is |\n| --- | --- | --- |\n", i ? "\n" : "", (int)group.len, group.ptr);
        }
        // As written: its forms, or the name alone for what is not called. A | would end the cell.
        char written[512];
        if (d.forms[0][0] && d.forms[1][0]) snprintf(written, sizeof(written), "`%s`, `%s`", d.forms[0], d.forms[1]);
        else if (d.forms[0][0]) snprintf(written, sizeof(written), "`%s`", d.forms[0]);
        else snprintf(written, sizeof(written), "`%.*s`", (int)d.name.len, d.name.ptr);
        char what[512];
        size_t w = 0;
        for (size_t k = 0; k < d.doc.len && w + 2 < sizeof(what); ++k) {
            if (d.doc.ptr[k] == '|') what[w++] = '\\';
            what[w++] = d.doc.ptr[k];
        }
        what[w] = '\0';
        if (d.result.len) OUT("| %s | `%.*s` | %s |\n", written, (int)d.result.len, d.result.ptr, what);
        else OUT("| %s |  | %s |\n", written, what);
    }
    #undef OUT
    return (md_str_t){buf, md_array_size(buf)};
}

md_str_t md_vial_attr_path(md_str_t run, md_str_t name) {
    if (!run.len || name.len <= run.len + 1 || strncmp(name.ptr, run.ptr, run.len) || name.ptr[run.len] != '/') return (md_str_t){0};
    return (md_str_t){name.ptr + run.len + 1, name.len - run.len - 1};
}

// Completion

typedef struct cmpl_t {
    md_vial_completion_t*   items;  // md_array
    md_str_t                   prefix;
    md_allocator_i*         alloc;
} cmpl_t;

static void cmpl_add(cmpl_t* c, md_str_t label, md_str_t text, md_vial_completion_kind_t kind) {
    if (!label.len || label.len < c->prefix.len || (c->prefix.len && strncmp(label.ptr, c->prefix.ptr, c->prefix.len))) return;
    for (size_t i = 0; i < md_array_size(c->items); ++i) if (md_str_eq(c->items[i].label, label)) return;
    md_vial_completion_t it = {.label = md_alloc_str(c->alloc, label), .text = md_alloc_str(c->alloc, text), .kind = kind};
    md_array_push(c->items, it, c->alloc);
}

static bool tok_op(const vial_token_t* t, vial_op_t op) {
    return (t->kind == MD_VIAL_TOKEN_OPERATOR || t->kind == MD_VIAL_TOKEN_PUNCT) && t->sub == op;
}

static md_str_t tok_text(const md_vial_program_t* prog, const vial_token_t* t) {
    return (md_str_t){prog->src.ptr + t->span.beg, t->span.end - t->span.beg};
}

// The innermost call whose parentheses hold offset, and the name it calls; 0 when none
static vial_node_id call_at(const md_vial_program_t* prog, uint32_t offset, md_str_t callee) {
    const vial_tree_t* t = &prog->tree;
    vial_node_id best = 0;
    uint32_t best_len = UINT32_MAX;
    for (vial_node_id i = 1; i < md_array_size(t->nodes); ++i) {
        const vial_node_t* n = &t->nodes[i];
        if (n->kind != VIAL_N_CALL || offset <= n->span.beg || offset > n->span.end) continue;
        const vial_node_id f = vial_child(t, i, 0);
        if (!f) continue;
        // The callee's name: f, or the name after the dot of x.f
        vial_node_id nm = f;
        if (t->nodes[f].kind == VIAL_N_ATTR) nm = vial_child(t, f, 1);
        if (!nm || t->nodes[nm].kind != VIAL_N_NAME) continue;
        const md_vial_span_t sp = t->nodes[nm].span;
        if (!md_str_eq((md_str_t){prog->src.ptr + sp.beg, sp.end - sp.beg}, callee) || offset <= t->nodes[f].span.end) continue;
        const uint32_t len = n->span.end - n->span.beg;
        if (len < best_len) { best = i; best_len = len; }
    }
    return best;
}

// A parameter as name=, unless the call gives it already
// The level of a selector called by its name: particle, atom, bead, residue, part, polymer, ...; VIAL_LEVEL_NONE when no selector
static uint8_t selector_level(md_str_t name) {
    if (md_str_eq(name, MD_STR_LIT("atom")) || md_str_eq(name, MD_STR_LIT("bead"))) return VIAL_LEVEL_PARTICLE;
    if (md_str_eq(name, MD_STR_LIT("polymer"))) return VIAL_LEVEL_PART;
    for (uint8_t lv = VIAL_LEVEL_PARTICLE; lv <= VIAL_LEVEL_FRAGMENT; ++lv) {
        if (md_str_eq(name, md_str_from_cstr(vial_select_name(lv)))) return lv;
    }
    return VIAL_LEVEL_NONE;
}

static void param_add(cmpl_t* c, md_str_t name, const md_str_t* given, size_t num_given) {
    if (!name.len || name.ptr[0] == '_') return;
    for (size_t g = 0; g < num_given; ++g) if (md_str_eq(given[g], name)) return;
    char buf[128];
    const int len = snprintf(buf, sizeof(buf), "%.*s=", (int)name.len, name.ptr);
    if (len > 0 && len < (int)sizeof(buf)) cmpl_add(c, name, (md_str_t){buf, (size_t)len}, MD_VIAL_COMPLETION_PARAMETER);
}

// The parameters of the call around the cursor: a built-in's as the checker bound it, a def's from its PARAM nodes
static void call_params(cmpl_t* c, const md_vial_program_t* prog, vial_node_id call) {
    const vial_tree_t* t = &prog->tree;
    md_str_t given[32];
    size_t ng = 0;
    for (uint32_t i = 1; i < t->nodes[call].child_count && ng < 32; ++i) {
        const vial_node_id a = vial_child(t, call, i);
        if (!a || t->nodes[a].kind != VIAL_N_KWARG) continue;
        const vial_node_id kn = vial_child(t, a, 0);
        if (kn) given[ng++] = (md_str_t){prog->src.ptr + t->nodes[kn].span.beg, t->nodes[kn].span.end - t->nodes[kn].span.beg};
    }
    if (call < md_array_size(prog->types.sigs) && prog->types.sigs[call].params) {
        const vx_sig_t* sg = &prog->types.sigs[call];
        for (uint32_t k = 0; k < sg->np; ++k) param_add(c, md_str_from_cstr(sg->params[k].name), given, ng);
        return;
    }
    vial_node_id f = vial_child(t, call, 0);
    if (f && t->nodes[f].kind == VIAL_N_ATTR) f = vial_child(t, f, 1);
    // A selector: the keywords of its level
    if (f && t->nodes[f].kind == VIAL_N_NAME) {
        const md_str_t fname = {prog->src.ptr + t->nodes[f].span.beg, t->nodes[f].span.end - t->nodes[f].span.beg};
        const uint8_t lv = selector_level(fname);
        if (lv != VIAL_LEVEL_NONE) {
            const bool kinded = md_str_eq(fname, MD_STR_LIT("atom")) || md_str_eq(fname, MD_STR_LIT("bead"));    // atom() and bead() are a kind
            for (uint8_t key = VIAL_KEY_NONE + 1; key < VIAL_KEY_COUNT; ++key) {
                if (key == VIAL_KEY_SERIAL || (key == VIAL_KEY_KIND && kinded) || !vial_select_takes(lv, key)) continue;    // serial: not supported yet
                param_add(c, md_str_from_cstr(vial_select_key_word(key)), given, ng);
            }
            return;
        }
    }
    // A def: the script's, or the prelude's
    const vial_symbol_t* sym = f ? vial_names_symbol(&prog->check.names, f) : NULL;
    if (sym && sym->kind == VIAL_SYM_BUILTIN && sym->builtin) {
        // A built-in whose call the check has not bound, one still being written: its parameters as the table has
        // them, of every form
        for (uint32_t k = 0; k < VIAL_BUILTIN_MAX_SIGS; ++k) {
            const vial_sig_t* sg = &sym->builtin->sigs[k];
            for (uint32_t q = 0; sg->params && q < sg->np; ++q) param_add(c, md_str_from_cstr(sg->params[q].name), given, ng);
        }
        return;
    }
    if (!sym || (sym->kind != VIAL_SYM_DEF && sym->kind != VIAL_SYM_PRELUDE)) return;
    const vial_tree_t* dt = sym->in_prelude || sym->kind == VIAL_SYM_PRELUDE ? &prog->prelude : t;
    const md_str_t dsrc = dt == t ? prog->src : prog->prelude_src;
    // The symbol's node is the def's, or its name's
    const vial_names_t* dn = dt == t ? &prog->check.names : &prog->check.prelude_names;
    vial_node_id def = sym->node;
    if (def && def < md_array_size(dt->nodes) && dt->nodes[def].kind != VIAL_N_DEF && def < md_array_size(dn->parent)) def = dn->parent[def];
    if (!def || def >= md_array_size(dt->nodes) || dt->nodes[def].kind != VIAL_N_DEF) return;
    const vial_node_id ps = vial_child(dt, def, 1);
    for (uint32_t i = 0; ps && i < dt->nodes[ps].child_count; ++i) {
        const vial_node_id pn = vial_child(dt, ps, i);
        const vial_node_id nm = pn ? vial_child(dt, pn, 0) : 0;
        if (nm) param_add(c, (md_str_t){dsrc.ptr + dt->nodes[nm].span.beg, dt->nodes[nm].span.end - dt->nodes[nm].span.beg}, given, ng);
    }
}

// Whether the scope a symbol is bound in holds offset: the module always, a def, a comprehension or a loop where its
// node's span does
static bool scope_holds(const md_vial_program_t* prog, uint32_t scope, uint32_t offset) {
    const vial_names_t* nm = &prog->check.names;
    while (scope) {
        const vial_node_id n = nm->scopes[scope].node;
        if (n && (offset < prog->tree.nodes[n].span.beg || offset > prog->tree.nodes[n].span.end)) return false;
        const uint32_t up = nm->scopes[scope].parent;
        if (up == scope) break;
        scope = up;
    }
    return true;
}

// The values a selector keyword matches, in the system
static void system_values(cmpl_t* c, const md_system_t* sys, md_str_t callee, md_str_t kw) {
    #define IS(a, b) (md_str_eq(a, MD_STR_LIT(b)))
    const uint8_t level = selector_level(callee);
    const bool particles = level == VIAL_LEVEL_PARTICLE;
    const bool residues = level == VIAL_LEVEL_RESIDUE;
    // The words of a closed set: kinds, roles, gaps, hybridizations
    const char* const* words = NULL;
    const size_t num_words = level != VIAL_LEVEL_NONE && kw.len ? vial_select_words(level, vial_select_key(kw), &words) : 0;
    if (num_words) {
        for (size_t i = 0; i < num_words; ++i) cmpl_add(c, md_str_from_cstr(words[i]), md_str_from_cstr(words[i]), MD_VIAL_COMPLETION_VALUE);
        return;
    }
    if (IS(callee, "group") && IS(kw, "role")) {
        for (int r = 0; r < MD_GROUP_ROLE_COUNT; ++r) {
            const md_str_t n = md_str_from_cstr(md_group_role_name((md_group_role_t)r));
            cmpl_add(c, n, n, MD_VIAL_COMPLETION_VALUE);
        }
        return;
    }
    if (!sys) return;
    if (IS(callee, "group") && (IS(kw, "name") || !kw.len)) {
        for (size_t i = 0; i < sys->group.count; ++i) cmpl_add(c, sys->group.name[i], sys->group.name[i], MD_VIAL_COMPLETION_VALUE);
        return;
    }
    if (particles && (IS(kw, "name") || !kw.len)) {
        for (size_t t = 0; t < sys->atom.type.count; ++t) {
            const md_str_t n = md_particle_type_name(&sys->atom.type, t);
            cmpl_add(c, n, n, MD_VIAL_COMPLETION_VALUE);
        }
    } else if (particles && IS(kw, "type")) {
        for (size_t t = 0; t < sys->atom.type.count; ++t) {
            const md_str_t n = md_particle_type_ff_type(&sys->atom.type, t);
            if (!md_str_empty(n)) cmpl_add(c, n, n, MD_VIAL_COMPLETION_VALUE);
        }
    } else if (particles && IS(kw, "element")) {
        for (size_t t = 0; t < sys->atom.type.count && sys->atom.type.z; ++t) {
            const md_str_t n = md_atomic_number_symbol(sys->atom.type.z[t]);
            cmpl_add(c, n, n, MD_VIAL_COMPLETION_VALUE);
        }
    } else if ((particles && IS(kw, "resname")) || (residues && (IS(kw, "name") || !kw.len))) {
        for (size_t r = 0; r < md_system_residue_count(sys); ++r) {
            const md_str_t n = md_system_residue_name(sys, r);
            cmpl_add(c, n, n, MD_VIAL_COMPLETION_VALUE);
        }
    } else if (IS(kw, "chain") || (IS(callee, "chain") && (IS(kw, "id") || !kw.len))) {
        for (size_t i = 0; i < md_system_chain_count(sys); ++i) {
            const md_str_t n = md_system_chain_id(sys, i);
            cmpl_add(c, n, n, MD_VIAL_COMPLETION_VALUE);
        }
    } else if (level == VIAL_LEVEL_PART && (IS(kw, "name") || !kw.len)) {
        for (size_t i = 0; i < sys->part.count; ++i) {
            const md_str_t n = md_vial_part_name(sys, i);
            cmpl_add(c, n, n, MD_VIAL_COMPLETION_VALUE);
        }
    } else if (IS(callee, "molecule") && (IS(kw, "name") || !kw.len)) {
        for (size_t i = 0; i < md_system_molecule_type_count(sys); ++i) {
            const md_str_t n = md_system_molecule_type_name(sys, i);
            cmpl_add(c, n, n, MD_VIAL_COMPLETION_VALUE);
        }
    } else if (IS(callee, "fragment") && (IS(kw, "name") || !kw.len)) {
        for (size_t i = 0; i < md_system_fragment_type_count(sys); ++i) {
            const md_str_t n = md_fragment_type_name(sys, (md_fragment_type_idx_t)i);
            cmpl_add(c, n, n, MD_VIAL_COMPLETION_VALUE);
        }
    }
    #undef IS
}

static int cmpl_rank(md_vial_completion_kind_t k) {
    switch (k) {
    case MD_VIAL_COMPLETION_PARAMETER: return 0;
    case MD_VIAL_COMPLETION_VALUE:     return 0;
    case MD_VIAL_COMPLETION_PROPERTY:  return 1;
    case MD_VIAL_COMPLETION_VARIABLE:  return 1;
    case MD_VIAL_COMPLETION_FUNCTION:  return 2;
    case MD_VIAL_COMPLETION_CONSTANT:  return 2;
    default:                           return 3;
    }
}

static int cmpl_cmp(const void* a, const void* b) {
    const md_vial_completion_t* x = a;
    const md_vial_completion_t* y = b;
    const int r = cmpl_rank(x->kind) - cmpl_rank(y->kind);
    if (r) return r;
    const size_t n = MD_MIN(x->label.len, y->label.len);
    const int c = strncmp(x->label.ptr, y->label.ptr, n);
    return c ? c : (int)x->label.len - (int)y->label.len;
}

bool md_vial_complete(md_vial_completions_t* out, const md_vial_program_t* prog, uint32_t cursor, md_allocator_i* alloc) {
    if (!out) return false;
    memset(out, 0, sizeof(*out));
    if (!prog || !alloc || cursor > prog->src.len) return false;
    const vial_token_t* toks = prog->tokens;
    const size_t nt = md_array_size(toks);
    cmpl_t c = {.alloc = alloc};
    // The token the cursor is in or at the end of
    size_t ti = SIZE_MAX;
    for (size_t i = 0; i < nt; ++i) {
        const vial_token_t* t = &toks[i];
        if (t->kind == MD_VIAL_TOKEN_EOF) break;
        if (t->span.beg < cursor && cursor <= t->span.end &&
            (t->kind == MD_VIAL_TOKEN_NAME || t->kind == MD_VIAL_TOKEN_KEYWORD || t->kind == MD_VIAL_TOKEN_STRING)) { ti = i; break; }
        if (t->span.beg >= cursor) break;
    }
    md_vial_span_t span = {cursor, cursor};
    bool in_string = false;
    if (ti != SIZE_MAX && toks[ti].kind == MD_VIAL_TOKEN_STRING) {
        // Inside the quotes: the string's contents are replaced
        const vial_token_t* t = &toks[ti];
        const md_str_t text = tok_text(prog, t);
        size_t q = 0;
        while (q < text.len && text.ptr[q] != '\'' && text.ptr[q] != '"') ++q;
        const size_t ql = (t->flags & VIAL_STR_TRIPLE) ? 3 : 1;
        const uint32_t beg = t->span.beg + (uint32_t)(q + ql);
        uint32_t end = t->span.end;
        if (!(t->flags & VIAL_STR_UNCLOSED) && end >= beg + ql) end -= (uint32_t)ql;
        if (cursor < beg || cursor > end) return true;     // on a quote
        span = (md_vial_span_t){beg, end};
        in_string = true;
    } else if (ti != SIZE_MAX) {
        span = toks[ti].span;
    }
    c.prefix = prog->src.ptr ? (md_str_t){prog->src.ptr + span.beg, cursor - span.beg} : (md_str_t){0};
    // The tokens before what is replaced, back to the call around it
    size_t prev = SIZE_MAX;
    for (size_t i = 0; i < nt && toks[i].span.end <= span.beg && toks[i].kind != MD_VIAL_TOKEN_EOF; ++i) {
        if (toks[i].kind == MD_VIAL_TOKEN_COMMENT) continue;
        if (ti != SIZE_MAX && i == ti) break;
        prev = i;
    }
    md_str_t kw = {0}, callee = {0};
    bool subscript = false;     // inside a subscript's brackets, s['|']: a particle's name
    bool after_dot = prev != SIZE_MAX && tok_op(&toks[prev], VIAL_OP_DOT);
    if (prev != SIZE_MAX && prev >= 1 && tok_op(&toks[prev], VIAL_OP_ASSIGN) && toks[prev - 1].kind == MD_VIAL_TOKEN_NAME) {
        kw = tok_text(prog, &toks[prev - 1]);
    }
    {
        int depth = 0;
        for (size_t j = prev; j != SIZE_MAX; --j) {
            const vial_token_t* t = &toks[j];
            if (t->kind == MD_VIAL_TOKEN_NEWLINE || t->kind == MD_VIAL_TOKEN_INDENT || t->kind == MD_VIAL_TOKEN_DEDENT) { if (!depth) break; continue; }
            if (tok_op(t, VIAL_OP_RPAREN) || tok_op(t, VIAL_OP_RBRACKET) || tok_op(t, VIAL_OP_RBRACE)) { ++depth; continue; }
            if (tok_op(t, VIAL_OP_LPAREN) || tok_op(t, VIAL_OP_LBRACKET) || tok_op(t, VIAL_OP_LBRACE)) {
                if (depth) { --depth; continue; }
                if (tok_op(t, VIAL_OP_LPAREN) && j >= 1 && toks[j - 1].kind == MD_VIAL_TOKEN_NAME) callee = tok_text(prog, &toks[j - 1]);
                if (tok_op(t, VIAL_OP_LBRACKET) && j >= 1 && (toks[j - 1].kind == MD_VIAL_TOKEN_NAME || tok_op(&toks[j - 1], VIAL_OP_RBRACKET) ||
                                                             tok_op(&toks[j - 1], VIAL_OP_RPAREN))) subscript = true;
                break;
            }
            if (j == 0) break;
        }
    }
    // A kwarg's value is not the call's own argument when an inner bracket opened since
    if (kw.len && !callee.len) kw = (md_str_t){0};

    if (in_string) {
        if (md_str_eq(callee, MD_STR_LIT("attr")) && prog->check.sys) {
            // attr()'s paths: the run's attributes; and the names of the system's per-atom attributes, below atom/, for
            // attr(name, of=s)
            const md_attributes_t* at = &prog->check.sys->attributes;
            for (size_t i = 0; prog->check.run.len && i < md_array_size(at->attr); ++i) {
                const md_str_t path = md_vial_attr_path(prog->check.run, at->attr[i].path);
                cmpl_add(&c, path, path, MD_VIAL_COMPLETION_VALUE);
            }
            const size_t num_atoms = prog->check.sys->atom.count;
            for (size_t i = 0; i < md_array_size(at->attr); ++i) {
                const md_attribute_t* a = &at->attr[i];
                const md_attribute_format_t* f = &a->format;
                if (a->path.len <= 5 || strncmp(a->path.ptr, "atom/", 5) != 0 || (a->flags & MD_ATTRIBUTE_FLAG_TEMPORAL)) continue;
                if (!md_attribute_type_is_numeric(f->type) || f->rank < 1 || f->rank > 2 || f->shape[f->rank - 1] != num_atoms) continue;
                const md_str_t name = {a->path.ptr + 5, a->path.len - 5};
                cmpl_add(&c, name, name, MD_VIAL_COMPLETION_VALUE);
            }
        } else if (callee.len) {
            system_values(&c, prog->check.sys, callee, kw);
        } else if (subscript) {
            system_values(&c, prog->check.sys, MD_STR_LIT("particle"), MD_STR_LIT("name"));
        }
    } else if (after_dot) {
        for (size_t i = 0; i < vial_builtin_count(); ++i) {
            const vial_builtin_t* b = vial_builtin_at(i);
            if (b->name[0] == '_') continue;
            if (b->flags & VIAL_BUILTIN_PROPERTY) cmpl_add(&c, md_str_from_cstr(b->name), md_str_from_cstr(b->name), MD_VIAL_COMPLETION_PROPERTY);
        }
        // The selectors within each set, for .residue[i] and .particle(...)
        static const char* views[] = {"particle", "atom", "bead", "residue", "ring", "fragment", "part", "polymer", "molecule", "head", "tail",
                                      "group"};
        for (size_t i = 0; i < MD_COUNTOF(views); ++i) cmpl_add(&c, md_str_from_cstr(views[i]), md_str_from_cstr(views[i]), MD_VIAL_COMPLETION_PROPERTY);
    } else {
        // The call's parameters first
        if (callee.len && !kw.len) {
            const vial_node_id call = call_at(prog, cursor, callee);
                    if (call) call_params(&c, prog, call);
        }
        // Names the script binds where the cursor is: top-level names bound before the line it is on, and the
        // parameters, locals and loop variables of what holds it
        const vial_names_t* nm = &prog->check.names;
        // The top-level statement the cursor is in: names it and later ones bind are not bound yet
        uint32_t here = 0;
        {
            const vial_tree_t* t = &prog->tree;
            const vial_node_id root = t->root;
            for (uint32_t k = 0; root && k < t->nodes[root].child_count; ++k) {
                const vial_node_id st = vial_child(t, root, k);
                if (st && t->nodes[st].span.beg < span.beg) here = k;
                else if (st && t->nodes[st].span.beg >= span.beg) break;
            }
            // Past the end of the last statement and on a line of its own: a new statement
            if (root && t->nodes[root].child_count) {
                const vial_node_id st = vial_child(t, root, here);
                if (st && span.beg > t->nodes[st].span.end) {
                    bool newline = false;
                    for (uint32_t q = t->nodes[st].span.end; q < span.beg; ++q) newline |= prog->src.ptr[q] == '\n';
                    if (newline) here += 1;
                }
            }
        }
        for (size_t i = 1; i < md_array_size(nm->symbols); ++i) {
            const vial_symbol_t* s = &nm->symbols[i];
            if (s->in_prelude || s->kind == VIAL_SYM_BUILTIN || s->kind == VIAL_SYM_PRELUDE || !s->name.len) continue;
            if (!scope_holds(prog, s->scope, cursor)) continue;
            if ((s->kind == VIAL_SYM_GLOBAL || s->kind == VIAL_SYM_DEF) && s->stmt >= here) continue;
            cmpl_add(&c, s->name, s->name, s->kind == VIAL_SYM_DEF ? MD_VIAL_COMPLETION_FUNCTION : MD_VIAL_COMPLETION_VARIABLE);
        }
        for (size_t i = 0; i < vial_builtin_count(); ++i) {
            const vial_builtin_t* b = vial_builtin_at(i);
            if (b->name[0] == '_') continue;
            if (b->flags & (VIAL_BUILTIN_FUNC | VIAL_BUILTIN_SELECTOR)) cmpl_add(&c, md_str_from_cstr(b->name), md_str_from_cstr(b->name), MD_VIAL_COMPLETION_FUNCTION);
            else if (b->flags & VIAL_BUILTIN_VALUE) cmpl_add(&c, md_str_from_cstr(b->name), md_str_from_cstr(b->name), MD_VIAL_COMPLETION_CONSTANT);
        }
        // Stored selections
        for (size_t i = 0; i < prog->check.num_stored; ++i) cmpl_add(&c, prog->check.stored[i].name, prog->check.stored[i].name, MD_VIAL_COMPLETION_CONSTANT);
        md_str_t defs[64];
        const size_t nd = MD_MIN(prelude_defs(defs, 64), 64);
        for (size_t i = 0; i < nd; ++i) cmpl_add(&c, defs[i], defs[i], MD_VIAL_COMPLETION_FUNCTION);
        // The keywords a script writes; the others are reserved and E08xx
        static const vial_kw_t kws[] = {VIAL_KW_FALSE, VIAL_KW_NONE_, VIAL_KW_TRUE, VIAL_KW_AND, VIAL_KW_ASSERT, VIAL_KW_DEF, VIAL_KW_ELIF,
                                        VIAL_KW_ELSE, VIAL_KW_FOR, VIAL_KW_IF, VIAL_KW_IN, VIAL_KW_IS, VIAL_KW_NOT, VIAL_KW_OR, VIAL_KW_RETURN};
        for (size_t i = 0; i < MD_COUNTOF(kws); ++i) {
            const md_str_t w = md_str_from_cstr(vial_kw_str(kws[i]));
            cmpl_add(&c, w, w, MD_VIAL_COMPLETION_KEYWORD);
        }
    }
    out->span = span;
    out->prefix = md_alloc_str(alloc, c.prefix);
    out->count = md_array_size(c.items);
    if (out->count) qsort(c.items, out->count, sizeof(*c.items), cmpl_cmp);
    out->items = c.items;
    return true;
}
