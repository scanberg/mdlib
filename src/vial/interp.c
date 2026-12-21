// No contraction: where a multiply and an add fuse is the IR's decision (VIAL_IR_FMA). GCC and Clang get
// -ffp-contract=off for this file from CMake; MSVC's /fp:contract is taken back here, which it allows per file.
#if defined(_MSC_VER) && !defined(__clang__)
#pragma fp_contract(off)
#endif

#include "interp.h"
#include "builtins.h"
#include "ast.h"
#include "infer_internal.h"
#include "accum.h"

#include <md_system.h>
#include <md_hbond.h>
#include <md_interaction.h>
#include <md_contact.h>
#include <core/md_pair_frames.h>

#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_common.h>
#include <core/md_executor.h>

#include <math.h>
#include <stdarg.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

bool vial_rt_fail(vial_kctx_t* k, const char code[6], const char* fmt, ...) {
    vial_interp_t* in = k->in;
    vial_rt_error_t e = {.span = k->op ? k->op->span : (md_vial_span_t){0}, .sweep = in->sweep,
                         .frame = in->frame ? in->frame->index : INT64_MAX, .seq = in->err_seq++};
    memcpy(e.code, code, 5);
    va_list args;
    va_start(args, fmt);
    vsnprintf(e.message, sizeof(e.message), fmt, args);
    va_end(args);
    if (!in->failed) in->error = e;
    in->failed = true;
    // Once each: the same failure at the same place in every frame is one
    for (size_t i = 0; i < md_array_size(in->errors); ++i) {
        const vial_rt_error_t* g = &in->errors[i];
        if (g->span.beg == e.span.beg && g->span.end == e.span.end && !strcmp(g->message, e.message)) return false;
    }
    md_array_push(in->errors, e, in->alloc);
    return false;
}

void vial_rt_note(vial_kctx_t* k, const char code[6], const char* fmt, ...) {
    vial_interp_t* in = k->in;
    vial_rt_error_t e = {.span = k->op ? k->op->span : (md_vial_span_t){0}, .sweep = in->sweep,
                         .frame = in->frame ? in->frame->index : INT64_MAX, .seq = in->err_seq++, .note = true};
    memcpy(e.code, code, 5);
    va_list args;
    va_start(args, fmt);
    vsnprintf(e.message, sizeof(e.message), fmt, args);
    va_end(args);
    // Once per place: the first frame it happens in says where
    for (size_t i = 0; i < md_array_size(in->errors); ++i) {
        const vial_rt_error_t* g = &in->errors[i];
        if (g->span.beg == e.span.beg && g->span.end == e.span.end && !memcmp(g->code, e.code, 5)) return;
    }
    md_array_push(in->errors, e, in->alloc);
}

bool vial_k_room(vial_kctx_t* k, size_t count) {
    const size_t limit = k->in->max_elements ? k->in->max_elements : VIAL_MAX_ELEMENTS;
    if (count <= limit) return true;
    return vial_rt_fail(k, "R0105", "a value of %zu elements; the limit is %zu", count, limit);
}

bool vial_k_make(vial_kctx_t* k, uint8_t dtype, uint8_t ndim, const uint32_t* dims, vial_val_t* out) {
    // The count saturates rather than wrapping: six extents of 2^32 overflow 64 bits
    size_t n = 1;
    for (uint8_t i = 0; i < ndim; ++i) {
        if (dims[i] && n > SIZE_MAX / dims[i]) { n = SIZE_MAX; break; }
        n *= dims[i];
    }
    if (!vial_k_room(k, n)) return false;
    // Not zeroed: every kernel writes every element it makes, and what it marks missing is zeroed by the mask. A
    // debug build fills it with ones bits instead (NaN, -1, True), so a kernel that reads what it did not write
    // shows in the tests' values.
    *out = vial_val_make_uninit(dtype, ndim, dims, k->alloc);
#ifndef NDEBUG
    if (out->data) memset(out->data, 0xFF, vial_val_count(out) * vial_dtype_size(dtype));
#endif
    return true;
}

bool vial_k_make_zero(vial_kctx_t* k, uint8_t dtype, uint8_t ndim, const uint32_t* dims, vial_val_t* out) {
    if (!vial_k_make(k, dtype, ndim, dims, out)) return false;
    if (out->data) memset(out->data, 0, vial_val_count(out) * vial_dtype_size(dtype));
    return true;
}

// The live ops: those that define the roots, their arguments' ops, and in a live op's regions, the yield and what
// it needs. Every op is pure, so an op nothing live reads is not evaluated, in a region as at the top: a map's calls
// skip the witnesses of a built-in that only a drawing, dropped when inlining, would have read.
void vial_interp_only(vial_interp_t* in, const vial_ssa_t* roots, size_t n) {
    const vial_ir_t* ir = in->ir;
    memset(in->live, 0, md_array_size(in->live));
    uint32_t* stack = NULL;
    for (size_t i = 0; i < n; ++i) if (roots[i] && ir->values[roots[i]].op != VIAL_IR_NO_OP) md_array_push(stack, ir->values[roots[i]].op, in->alloc);
    const uint32_t* yields[3];
    while (md_array_size(stack)) {
        const uint32_t op = *md_array_last(stack);
        md_array_pop(stack);
        if (in->live[op]) continue;
        in->live[op] = 1;
        const vial_ir_op_t* o = &ir->ops[op];
        for (uint32_t k = 0; k < o->num_args; ++k) {
            const vial_ssa_t a = ir->args[o->arg_beg + k];
            if (a && ir->values[a].op != VIAL_IR_NO_OP) md_array_push(stack, ir->values[a].op, in->alloc);
        }
        uint32_t nr = 0;
        if (o->kind == VIAL_IR_CALL) yields[nr++] = &ir->funcs[o->aux].body;
        for (int k = 0; k < 2; ++k) if (o->region[k]) yields[nr++] = &o->region[k];
        for (uint32_t k = 0; k < nr; ++k) {
            const vial_ir_region_t* r = &ir->regions[*yields[k]];
            // A region ends in its yield
            const size_t m = md_array_size(r->ops);
            if (m) md_array_push(stack, r->ops[m - 1], in->alloc);
        }
    }
}

bool vial_interp_init(vial_interp_t* in, const vial_ir_t* ir, vial_sys_t* sys, const struct md_system_t* msys, md_allocator_i* alloc) {
    memset(in, 0, sizeof(*in));
    in->at_index = -1;
    in->ir = ir;
    in->sys = sys;
    in->msys = msys;
    in->alloc = md_arena_allocator_create(alloc, MD_MEGABYTES(1));
    // A frame's values: a virtual memory arena, reset per frame and keeping what it committed, so a frame allocates
    // no pages and faults none in after the first
    in->temp = md_vm_arena_create(MD_GIGABYTES(4));
    if (!in->alloc || !in->temp) return false;
    const size_t nv = md_array_size(ir->values);
    md_array_resize(in->vals, nv, in->alloc);
    md_array_resize(in->state, nv, in->alloc);
    memset(in->vals, 0, nv * sizeof(*in->vals));
    memset(in->state, 0, nv);
    // What the outputs need
    const size_t no = md_array_size(ir->ops);
    md_array_resize(in->live, no, in->alloc);
    md_array_resize(in->cell_ext, no, in->alloc);
    if (no) memset(in->cell_ext, 0, no * sizeof(double));
    uint32_t* roots = NULL;
    // What the outputs need, but a hidden name's (_x): nothing reads it but hover, which evaluates for itself, so a
    // matrix bound to _dm and only reduced is never built
    for (size_t i = 0; i < md_array_size(ir->outputs); ++i) {
        if (ir->outputs[i].hidden) continue;
        md_array_push(roots, ir->outputs[i].value, in->alloc);
    }
    vial_interp_only(in, roots, md_array_size(roots));
    return true;
}

// The frame an at() reads: frame=, its second argument, or time=, its third, the frame closest to it on the run's axis as
// the check found it (vial_run_frame_at), in ps where it has no unit
static bool at_frame(vial_interp_t* in, vial_kctx_t* k, const vial_ir_op_t* op, int64_t* index) {
    const vial_ir_t* ir = in->ir;
    const vial_ssa_t fv = op->num_args > 1 ? ir->args[op->arg_beg + 1] : 0;
    const vial_ssa_t tv = op->num_args > 2 ? ir->args[op->arg_beg + 2] : 0;
    if (fv && in->state[fv]) {
        const vial_val_t* f = &in->vals[fv];
        if (f->dtype != VIAL_DT_INT || !f->data) return vial_rt_fail(k, "R0103", "at()'s frame is an int");
        *index = *(const int32_t*)f->data;
        return true;
    }
    if (!tv || !in->state[tv]) return vial_rt_fail(k, "R0103", "at() needs a value and a frame");
    const vial_val_t* t = &in->vals[tv];
    if (!t->data || (t->dtype != VIAL_DT_FLOAT && t->dtype != VIAL_DT_FLOAT64 && t->dtype != VIAL_DT_INT)) {
        return vial_rt_fail(k, "R0103", "at()'s time is a number");
    }
    double ps = t->dtype == VIAL_DT_FLOAT ? *(const float*)t->data : t->dtype == VIAL_DT_FLOAT64 ? *(const double*)t->data : *(const int32_t*)t->data;
    const vial_type_t* tt = &ir->values[tv].type;
    double f = 1.0;
    if (tt->unit_kind == VIAL_UNIT_KNOWN && !md_unit_is_none(tt->unit) && md_unit_conversion_factor(&f, tt->unit, md_unit_picosecond())) ps *= f;
    double at_time;
    if (vial_run_frame_at(in->msys, in->run, ps, index, &at_time) <= 0) {
        return vial_rt_fail(k, "R0104", "at() reads the run at %g ps, which it does not have", ps);
    }
    return true;
}

// at(x, frame=i), at(x, time=t): x as it is at that frame, computed in a step of its own before frames are evaluated
static bool eval_at(vial_interp_t* in, uint32_t opi) {
    const vial_ir_t* ir = in->ir;
    const vial_ir_op_t* op = &ir->ops[opi];
    vial_kctx_t k = {.in = in, .op = op};
    const vial_ssa_t xv = op->num_args > 0 ? ir->args[op->arg_beg] : 0;
    int64_t index = 0;
    if (!xv || !at_frame(in, &k, op, &index)) return xv ? false : vial_rt_fail(&k, "R0103", "at() needs a value and a frame");
    if (!in->load_frame) return vial_rt_fail(&k, "R0103", "at() needs the run's frames");
    vial_frame_t fr;
    if (!in->load_frame(in->load_user, index, &fr)) return vial_rt_fail(&k, "R0104", "at() reads frame %lld, which the run does not have", (long long)index);
    vial_interp_t child;
    if (!vial_interp_init(&child, ir, in->sys, in->msys, md_get_heap_allocator())) return vial_rt_fail(&k, "R0103", "out of memory");
    child.run = in->run;
    // The child computes only what the value needs: the live ops are those of x
    vial_interp_only(&child, &xv, 1);
    child.load_frame = in->load_frame;
    child.load_user = in->load_user;
    const bool ok = vial_interp_frame(&child, &fr);
    const vial_val_t* v = ok ? vial_interp_value(&child, xv) : NULL;
    bool done = false;
    if (v) {
        in->vals[op->result] = vial_val_copy(v, in->alloc);
        done = true;
    } else {
        vial_rt_fail(&k, child.failed ? child.error.code : "R0103", "at(): %s", child.failed ? child.error.message : "the value is not computed");
    }
    vial_interp_free(&child);
    return done;
}

static void free_accums(vial_interp_t* in) {
    for (size_t i = 0; i < md_array_size(in->accums); ++i) {
        if (!in->accums[i]) continue;
        vial_accum_free(in->accums[i]);
        in->accums[i] = NULL;
    }
}

// mcs(*structures): its mappings, of the symmetric ones the bonds allow the one that fits best at frame 0, read in a step
// of its own as at() reads its frame; from the bonds alone where there is no frame to read
static bool eval_mcs(vial_interp_t* in, uint32_t opi) {
    const vial_ir_t* ir = in->ir;
    const vial_ir_op_t* op = &ir->ops[opi];
    vial_kctx_t k = {.in = in, .op = op, .type = &ir->values[op->result].type, .alloc = in->alloc, .map_index = -1};
    const vial_val_t* av[66] = {0};
    if (op->num_args > 66) return vial_rt_fail(&k, "R0103", "mcs with more than 64 structures");
    for (uint32_t i = 0; i < op->num_args; ++i) {
        const vial_ssa_t a = ir->args[op->arg_beg + i];
        if (a && !in->state[a]) return false;
        av[i] = a ? &in->vals[a] : NULL;
    }
    vial_frame_t fr;
    const float* xyz = NULL;
    if (in->load_frame && in->load_frame(in->load_user, 0, &fr) && in->msys && fr.num_atoms == in->msys->atom.count) xyz = fr.xyz;
    return vial_k_mcs(&k, av, op->num_args ? ir->names + op->arg_beg : NULL, op->num_args, xyz, &in->vals[op->result]);
}

static void free_series_pairs(vial_interp_t* in) {
    if (!in->series_pairs_owned) return;
    for (size_t v = 0; v < md_array_size(in->series_pairs); ++v) if (in->series_pairs[v]) md_pair_frames_free(in->series_pairs[v]);
    md_array_free(in->series_pairs, md_get_heap_allocator());
    in->series_pairs = NULL;
    in->series_pairs_owned = false;
}

void vial_interp_free(vial_interp_t* in) {
    free_accums(in);
    free_series_pairs(in);
    if (in->hbond.query) { md_hbond_query_free(in->hbond.query); md_free(md_get_heap_allocator(), in->hbond.query, sizeof(md_hbond_query_t)); }
    if (in->interaction.query) {
        md_interaction_query_free(in->interaction.query);
        md_free(md_get_heap_allocator(), in->interaction.query, sizeof(md_interaction_query_t));
    }
    for (size_t i = 0; i < md_array_size(in->contacts.queries); ++i) {
        md_contact_query_free(in->contacts.queries[i]);
        md_free(md_get_heap_allocator(), in->contacts.queries[i], sizeof(md_contact_query_t));
    }
    md_array_free(in->contacts.queries, md_get_heap_allocator());
    md_array_free(in->contacts.keys, md_get_heap_allocator());
    for (int d = 0; d < VIAL_MAP_SCRATCH_DEPTH; ++d) if (in->map_scratch[d]) md_vm_arena_destroy(in->map_scratch[d]);
    if (in->temp) md_vm_arena_destroy(in->temp);
    if (in->alloc) md_arena_allocator_destroy(in->alloc);
    memset(in, 0, sizeof(*in));
}

void vial_interp_found_bond(vial_interp_t* in, uint32_t a, uint32_t b, uint32_t flags) {
    if (in->found.epoch != in->frame_epoch) {
        // Of a frame before, whose temp is gone
        in->found.pairs = NULL;
        in->found.flags = NULL;
        in->found.epoch = in->frame_epoch;
    }
    md_array_push(in->found.pairs, a, in->temp);
    md_array_push(in->found.pairs, b, in->temp);
    md_array_push(in->found.flags, flags, in->temp);
}

const vial_val_t* vial_interp_value(const vial_interp_t* in, vial_ssa_t v) {
    return v && v < md_array_size(in->state) && in->state[v] ? &in->vals[v] : NULL;
}

// ### REGIONS ###

static bool eval_region(vial_interp_t* in, uint32_t region, const vial_val_t* params, vial_val_t* yields, uint32_t max_yields,
                        uint32_t* num_yields, md_allocator_i* alloc);
static bool eval_op(vial_interp_t* in, uint32_t opi, md_allocator_i* alloc);
static bool eval_region_pub(vial_interp_t* in, uint32_t region, const vial_val_t* params, vial_val_t* yields, uint32_t max_yields,
                            uint32_t* num_yields, md_allocator_i* alloc) {
    return eval_region(in, region, params, yields, max_yields, num_yields, alloc);
}
static bool eval_op_pub(vial_interp_t* in, uint32_t opi, md_allocator_i* alloc) { return eval_op(in, opi, alloc); }

// One element of a value along its leading dimensions: a view of numbers, or the picked set
static vial_val_t element(const vial_val_t* a, uint32_t lead, size_t i, md_allocator_i* alloc) {
    vial_val_t e = *a;
    e.drawn = NULL;     // an element is a value of its own, drawn by its type
    e.ndim = a->ndim - (uint8_t)lead;
    memmove(e.dims, a->dims + lead, e.ndim * sizeof(uint32_t));
    size_t inner = 1;
    for (uint8_t k = 0; k < e.ndim; ++k) inner *= e.dims[k];
    if (a->dtype == VIAL_DT_SET) {
        if (e.ndim == 0) {
            uint32_t pos = (uint32_t)i;
            vial_sets_t* s = vial_sets_pick(a->sets, &pos, 1, alloc);
            s->single = true;
            e.sets = s;
        } else {
            uint32_t* pos = md_alloc(alloc, (inner ? inner : 1) * sizeof(uint32_t));
            for (size_t k = 0; k < inner; ++k) pos[k] = (uint32_t)(i * inner + k);
            e.sets = vial_sets_pick(a->sets, pos, (uint32_t)inner, alloc);
        }
    } else if (a->data) {
        e.data = (uint8_t*)a->data + i * inner * vial_dtype_size(a->dtype);
    }
    e.missing = NULL;
    if (a->missing) {
        for (size_t k = 0; k < inner; ++k) if (vial_val_is_missing(a, i * inner + k)) vial_val_set_missing(&e, k, alloc);
    }
    return e;
}

// Writes element i of a stacked result from one call's value; a conversion of its dtype is made in scratch
static bool place(vial_kctx_t* k, vial_val_t* out, size_t i, const vial_val_t* e, md_allocator_i* scratch) {
    size_t inner = 1;
    for (uint8_t q = out->ndim - e->ndim; q < out->ndim; ++q) inner *= out->dims[q];
    if (vial_val_count(e) != inner) return vial_rt_fail(k, "R0103", "the calls of a map give values of different shapes");
    if (e->dtype != out->dtype) {
        const vial_val_t c = vial_val_as(e, out->dtype, scratch);
        if (c.dtype != out->dtype) return vial_rt_fail(k, "R0103", "the calls of a map give values of different kinds");
        return place(k, out, i, &c, scratch);
    }
    const size_t es = vial_dtype_size(out->dtype);
    if (es && e->data) memcpy((uint8_t*)out->data + i * inner * es, e->data, inner * es);
    if (out->dtype == VIAL_DT_DRAWING && e->data) {
        // Drawings point into the call's scratch, which is reset after it: copied into the result's allocator
        const vial_drawing_t** o = (const vial_drawing_t**)out->data + i * inner;
        for (size_t q = 0; q < inner; ++q) if (o[q]) o[q] = vial_drawing_make(o[q]->prims, o[q]->count, k->alloc);
    }
    if (e->missing) {
        for (size_t q = 0; q < inner; ++q) if (vial_val_is_missing(e, q)) vial_val_set_missing(out, i * inner + q, k->alloc);
    }
    return true;
}

// The scratch arena of a map at the current depth, made on first use. A call of a map is evaluated in it and it is
// reset once the call's value is placed, so a map holds its result and one call's intermediates, not every call's.
// A map in a call is one deeper and has its own, so resetting it leaves the outer call's values alone.
static md_allocator_i* map_scratch(vial_interp_t* in) {
    if (in->map_depth >= VIAL_MAP_SCRATCH_DEPTH) return NULL;
    md_allocator_i** a = &in->map_scratch[in->map_depth];
    if (!*a) *a = md_vm_arena_create(MD_GIGABYTES(4));
    return *a;
}

// The parameter of map region r that value v is, or -1
static int param_of(const vial_ir_t* ir, uint32_t r, vial_ssa_t v) {
    if (!v || ir->values[v].op != VIAL_IR_NO_OP || ir->values[v].region != r) return -1;
    return (int)ir->values[v].index;
}

// A map whose calls are only the distance of closest_pair or farthest_pair between two of its parameters, each one set
// taken as a group, as _between's map over arrays of groups is once inlined: the built-in gets every call at once
// (vial_k_pair_batch), which gives the same bits as the calls one by one without a call's overhead each. -1 when the
// map is not one; otherwise whether it succeeded.
static int eval_map_pairs(vial_interp_t* in, const vial_ir_op_t* op, const vial_val_t* const* av, const uint32_t* mapping,
                          const uint32_t* ldims, uint8_t lnd, size_t count, vial_val_t* out, md_allocator_i* alloc) {
    const vial_ir_t* ir = in->ir;
    if (in->plain || op->sub == VIAL_MAP_FILTERED || in->ir->values[op->result].type.dtype != VIAL_DT_FLOAT) return -1;
    const uint32_t ri = op->region[0];
    const vial_ir_region_t* r = &ir->regions[ri];
    // Its live ops: a kind of each parameter it reads, the built-in, the distance out of its tuple, the yield
    uint32_t kinds[2], nk = 0, bop = VIAL_IR_NO_OP, eop = VIAL_IR_NO_OP, yop = VIAL_IR_NO_OP;
    for (size_t i = 0; i < md_array_size(r->ops); ++i) {
        const uint32_t opi = r->ops[i];
        const vial_ir_op_t* o = &ir->ops[opi];
        if (o->kind != VIAL_IR_YIELD && !in->live[opi]) continue;
        switch (o->kind) {
        case VIAL_IR_KIND:    if (nk == 2) return -1; kinds[nk++] = opi; break;
        case VIAL_IR_BUILTIN: if (bop != VIAL_IR_NO_OP) return -1; bop = opi; break;
        case VIAL_IR_ELEM:    if (eop != VIAL_IR_NO_OP) return -1; eop = opi; break;
        case VIAL_IR_YIELD:   yop = opi; break;
        default:              return -1;
        }
        if (yop != VIAL_IR_NO_OP) break;
    }
    if (bop == VIAL_IR_NO_OP || eop == VIAL_IR_NO_OP || yop == VIAL_IR_NO_OP) return -1;
    const vial_ir_op_t* b = &ir->ops[bop];
    const char* bname = vial_builtin_at(b->aux)->name;
    const bool closest = !strcmp(bname, "closest_pair");
    if (!closest && strcmp(bname, "farthest_pair")) return -1;
    const vial_ir_op_t* e = &ir->ops[eop];
    const vial_ir_op_t* y = &ir->ops[yop];
    if (e->aux != 0 || e->num_args != 1 || ir->args[e->arg_beg] != b->result) return -1;
    if (y->num_args != 1 || ir->args[y->arg_beg] != e->result) return -1;
    // p and q: kinds as groups or points of mapped parameters, each element one set; nothing else given
    int par[2] = {-1, -1};
    for (uint32_t a = 0; a < b->num_args; ++a) {
        const vial_ssa_t v = ir->args[b->arg_beg + a];
        if (!v) continue;
        const md_str_t nm = ir->names[b->arg_beg + a];
        const int which = md_str_eq(nm, MD_STR_LIT("p")) ? 0 : md_str_eq(nm, MD_STR_LIT("q")) ? 1 : -1;
        if (which < 0) return -1;
        const uint32_t ko = ir->values[v].op;
        if (ko == VIAL_IR_NO_OP || ir->ops[ko].kind != VIAL_IR_KIND || (ko != kinds[0] && (nk < 2 || ko != kinds[1]))) return -1;
        if (ir->ops[ko].sub != VX_KIND_POINTS) return -1;
        par[which] = param_of(ir, ri, ir->args[ir->ops[ko].arg_beg]);
    }
    for (int w = 0; w < 2; ++w) {
        if (par[w] < 0 || (uint32_t)par[w] >= op->num_args) return -1;
        const vial_val_t* g = av[par[w]];
        if (g->dtype != VIAL_DT_SET || !g->sets || !mapping[par[w]] || g->ndim != mapping[par[w]] || g->sets->count != vial_val_count(g)) return -1;
    }
    // Which group of each the calls pair, by the map's broadcast
    vial_kctx_t k = {.in = in, .op = b, .type = &ir->values[op->result].type, .alloc = alloc};
    uint32_t* ix[2];
    for (int w = 0; w < 2; ++w) ix[w] = md_alloc(alloc, (count ? count : 1) * sizeof(uint32_t));
    for (size_t i = 0; i < count; ++i) {
        size_t rem = i;
        uint32_t idx[VIAL_MAX_DIMS];
        for (int d = lnd - 1; d >= 0; --d) { idx[d] = (uint32_t)(rem % ldims[d]); rem /= ldims[d]; }
        for (int w = 0; w < 2; ++w) {
            const vial_val_t* g = av[par[w]];
            const uint32_t m = mapping[par[w]];
            size_t lin = 0;
            for (uint32_t d = 0; d < m; ++d) {
                const uint32_t ext = g->dims[d];
                lin = lin * ext + (ext == 1 ? 0 : idx[lnd - m + d]);
            }
            ix[w][i] = (uint32_t)lin;
        }
    }
    vial_val_t o;
    if (!vial_k_make(&k, VIAL_DT_FLOAT, lnd, ldims, &o)) return 0;
    if (!vial_k_pair_batch(&k, closest, av[par[0]]->sets, av[par[1]]->sets, ix[0], ix[1], count, &o)) return 0;
    *out = o;
    return 1;
}

// fold(step, x, init, axis=0): one state stepped along the first dimension of x, in order, and the state after each
// element stacked along a new first dimension. A missing element is skipped unless skip=False: the step is not called,
// and the state carried over.
static bool eval_fold_along(vial_interp_t* in, const vial_ir_op_t* op, const vial_val_t* const* av, vial_val_t* out, md_allocator_i* alloc) {
    vial_kctx_t k = {.in = in, .op = op, .type = &in->ir->values[op->result].type, .alloc = alloc, .map_index = -1};
    const vial_val_t* x = av[0];
    const vial_val_t* init = av[1];
    if (!x || !init || x->ndim == 0) return vial_rt_fail(&k, "R0103", "a fold along a dimension of a value that has none");
    const uint8_t dt = k.type->dtype;
    const size_t es = vial_dtype_size(dt);
    if (!es || init->ndim + 1 > VIAL_MAX_DIMS) return vial_rt_fail(&k, "R0103", "a fold along a dimension keeps a state of numbers");
    const uint32_t n = x->dims[0];
    vial_val_t state = vial_val_as(init, dt, alloc);
    const size_t per = vial_val_count(&state);
    uint32_t dims[VIAL_MAX_DIMS];
    dims[0] = n;
    for (uint8_t d = 0; d < state.ndim; ++d) dims[d + 1] = state.dims[d];
    if (!vial_k_room(&k, (size_t)n * (per ? per : 1))) return false;
    vial_val_t o;
    if (!vial_k_make(&k, dt, (uint8_t)(state.ndim + 1), dims, &o)) return false;
    const bool skip = (op->sub & VIAL_FOLD_SKIP) != 0;
    size_t inner = 1;
    for (uint8_t d = 1; d < x->ndim; ++d) inner *= x->dims[d];
    md_allocator_i* scratch = map_scratch(in);
    md_allocator_i* ea = scratch ? scratch : alloc;
    in->map_depth += 1;
    bool ok = true;
    for (uint32_t i = 0; i < n && ok; ++i) {
        if ((i & 255) == 0 && in->stop && md_atomic_load64(in->stop)) { in->interrupted = true; ok = false; break; }
        const size_t mark = scratch ? md_vm_arena_get_pos(scratch) : 0;
        bool x_missing = false;
        for (size_t q = 0; q < inner && !x_missing; ++q) x_missing = vial_val_is_missing(x, (size_t)i * inner + q);
        if (!(skip && x_missing)) {
            vial_val_t params[2] = {state, element(x, 1, i, ea)};
            vial_val_t next;
            uint32_t ny = 0;
            if (!eval_region(in, op->region[0], params, &next, 1, &ny, ea)) { ok = false; break; }
            if (ny != 1) { ok = vial_rt_fail(&k, "R0103", "a fold's step gave no state"); break; }
            const vial_val_t nx = vial_val_as(&next, dt, ea);
            if (vial_val_count(&nx) != per) { ok = vial_rt_fail(&k, "R0103", "a fold's step gave a state of another shape"); break; }
            // The state outlives the step's scratch: it is kept in the result's row, which the next step reads
            if (per && nx.data) memcpy((uint8_t*)o.data + (size_t)i * per * es, nx.data, per * es);
            for (size_t q = 0; q < per; ++q) if (vial_val_is_missing(&nx, q)) vial_val_set_missing(&o, (size_t)i * per + q, alloc);
        } else {
            if (per && state.data) memcpy((uint8_t*)o.data + (size_t)i * per * es, state.data, per * es);
            for (size_t q = 0; q < per; ++q) if (vial_val_is_missing(&state, q)) vial_val_set_missing(&o, (size_t)i * per + q, alloc);
        }
        // The state for the next step: this row of the result
        vial_val_t row = state;
        row.data = (uint8_t*)o.data + (size_t)i * per * es;
        row.missing = NULL;
        for (size_t q = 0; q < per; ++q) if (vial_val_is_missing(&o, (size_t)i * per + q)) vial_val_set_missing(&row, q, alloc);
        state = row;
        if (scratch) md_vm_arena_set_pos_back(scratch, mark);
    }
    in->map_depth -= 1;
    if (!ok) return false;
    *out = o;
    return true;
}

static bool eval_map(vial_interp_t* in, const vial_ir_op_t* op, const vial_val_t* const* av, vial_val_t* out, md_allocator_i* alloc) {
    vial_kctx_t k = {.in = in, .op = op, .type = &in->ir->values[op->result].type, .alloc = alloc};
    const uint32_t* mapping = op->num_args ? in->ir->ints + op->attr : NULL;
    // The mapped dimensions of every operand, broadcast as NumPy's are, aligned on the right
    uint8_t lnd = 0;
    uint32_t ldims[VIAL_MAX_DIMS] = {0};
    for (uint32_t i = 0; i < op->num_args; ++i) if (mapping[i] > lnd) lnd = (uint8_t)mapping[i];
    for (uint8_t d = 0; d < lnd; ++d) ldims[d] = 1;
    for (uint32_t i = 0; i < op->num_args; ++i) {
        const uint32_t m = mapping[i];
        for (uint32_t d = 0; d < m; ++d) {
            const uint32_t e = av[i]->dims[d];
            uint32_t* dst = &ldims[lnd - m + d];
            if (*dst == 1) *dst = e;
            else if (e != 1 && e != *dst) return vial_rt_fail(&k, "R0103", "a map over extents %u and %u, which do not broadcast", *dst, e);
        }
    }
    size_t count = 1;
    for (uint8_t d = 0; d < lnd; ++d) count *= ldims[d];
    if (!vial_k_room(&k, count)) return false;
    const int batched = in->draw ? -1 : eval_map_pairs(in, op, av, mapping, ldims, lnd, count, out, alloc);
    if (batched >= 0) return batched == 1;
    const vial_ir_region_t* r = &in->ir->regions[op->region[0]];
    const bool filtered = op->sub == VIAL_MAP_FILTERED;
    const vial_type_t* rt = k.type;
    md_allocator_i* scratch = map_scratch(in);
    const vial_drawing_t** drawn = NULL;                                // drawing: each call's, gathered
    md_allocator_i* ea = scratch ? scratch : alloc;
    const size_t entry = scratch ? md_vm_arena_get_pos(scratch) : 0;
    in->map_depth += 1;

    // The result: the loop's dimensions (one, when filtered), then one call's, made when the first call gives its shape
    vial_val_t o = {.dtype = rt->dtype};
    // Filtered: room for every call while they run, of which the kept are the first; cut to them at the end
    if (filtered) { o.ndim = 1; o.dims[0] = (uint32_t)count; }
    else { o.ndim = lnd; memcpy(o.dims, ldims, lnd * sizeof(uint32_t)); }
    const uint8_t outer_nd = o.ndim;
    const bool has_data = o.dtype != VIAL_DT_SET && o.dtype != VIAL_DT_TUPLE && o.dtype != VIAL_DT_NONE;
    bool shaped = false;
    size_t kept = 0;
    uint32_t* set_off = NULL;   // md_array in alloc: an array of sets, gathered call by call
    uint32_t* set_idx = NULL;
    if (o.dtype == VIAL_DT_SET) md_array_push(set_off, 0, alloc);
    vial_val_t* params = md_alloc(alloc, (r->num_params ? r->num_params : 1) * sizeof(vial_val_t));
    bool ok = true;
    for (size_t i = 0; i < count && ok; ++i) {
        // Interruptible within a frame: a map can be most of a frame's work
        if ((i & 255) == 0 && in->stop && md_atomic_load64(in->stop)) { in->interrupted = true; ok = false; break; }
        const size_t mark = scratch ? md_vm_arena_get_pos(scratch) : 0;
        // The element of each operand at loop position i, by its own broadcast position
        size_t rem = i;
        uint32_t idx[VIAL_MAX_DIMS];
        for (int d = lnd - 1; d >= 0; --d) { idx[d] = (uint32_t)(rem % ldims[d]); rem /= ldims[d]; }
        for (uint32_t p = 0; p < op->num_args; ++p) {
            const uint32_t m = mapping[p];
            if (!m) { params[p] = *av[p]; continue; }
            size_t lin = 0;
            for (uint32_t d = 0; d < m; ++d) {
                const uint32_t e = av[p]->dims[d];
                const uint32_t j = e == 1 ? 0 : idx[lnd - m + d];
                lin = lin * e + j;
            }
            params[p] = element(av[p], m, lin, ea);
        }
        vial_val_t ys[2];
        uint32_t ny = 0;
        if (!eval_region(in, op->region[0], params, ys, 2, &ny, ea)) { ok = false; break; }
        if (ny < 1) { ok = vial_rt_fail(&k, "R0103", "a map's call gave no value"); break; }
        bool keep = true;
        if (filtered) {
            if (ny < 2 || ys[1].dtype != VIAL_DT_BOOL || !ys[1].data) { ok = vial_rt_fail(&k, "R0103", "a filter gave no bool"); break; }
            keep = *(const uint8_t*)ys[1].data && !vial_val_is_missing(&ys[1], 0);
        }
        if (keep) {
            const vial_val_t* y = &ys[0];
            if (!shaped) {
                shaped = true;
                for (uint8_t q = 0; q < y->ndim && o.ndim < VIAL_MAX_DIMS; ++q) o.dims[o.ndim++] = y->dims[q];
                if (has_data) {
                    vial_val_t made;
                    if (!vial_k_make(&k, o.dtype, o.ndim, o.dims, &made)) { ok = false; break; }
                    o.data = made.data;
                }
            }
            if (o.dtype == VIAL_DT_SET) {
                // Every call's sets fill the shape the first call gave: an array of sets is not ragged
                size_t inner = 1;
                for (uint8_t q = outer_nd; q < o.ndim; ++q) inner *= o.dims[q];
                const vial_sets_t* e = y->sets;
                if (!e || e->count != inner || vial_val_count(y) != inner) {
                    ok = vial_rt_fail(&k, "R0103", "the calls of a map give values of different shapes");
                    break;
                }
                for (uint32_t q = 0; q < e->count; ++q) {
                    const uint32_t sz = vial_sets_size(e, q);
                    md_array_push_array(set_idx, vial_sets_items(e, q), sz, alloc);
                    md_array_push(set_off, (uint32_t)md_array_size(set_idx), alloc);
                }
            } else if (has_data) {
                if (!place(&k, &o, kept, y, ea)) { ok = false; break; }
            }
            if (in->draw && y->drawn && y->drawn->dtype == VIAL_DT_DRAWING && y->drawn->data) {
                // One drawing per call: what the call's value drew, every element of it
                if (!drawn) {
                    drawn = md_alloc(alloc, count * sizeof(*drawn));
                    memset(drawn, 0, count * sizeof(*drawn));
                }
                // Copied out of the call's scratch, which is reset after it
                const size_t m = vial_val_count(y->drawn);
                drawn[kept] = vial_drawing_concat_n(y->drawn->data, m, alloc);
            }
            kept += 1;
        }
        if (scratch) md_vm_arena_set_pos_back(scratch, mark);
    }
    in->map_depth -= 1;
    if (scratch) md_vm_arena_set_pos_back(scratch, entry);
    if (!ok) return false;
    if (filtered) o.dims[0] = (uint32_t)kept;
    if (!shaped) {
        // No call: the element's shape is the type's, where it is static
        const uint8_t nd = rt->ndim > outer_nd ? rt->ndim - outer_nd : 0;
        for (uint8_t q = 0; q < nd; ++q) o.dims[o.ndim++] = rt->dims[outer_nd + q].kind == VIAL_EXT_STATIC ? rt->dims[outer_nd + q].n : 0;
        if (has_data) {
            vial_val_t made;
            if (!vial_k_make(&k, o.dtype, o.ndim, o.dims, &made)) return false;
            o.data = made.data;
        }
    }
    if (o.dtype == VIAL_DT_SET) {
        // An array of sets: each call's sets, in order
        vial_sets_t* s = md_alloc(alloc, sizeof(vial_sets_t));
        memset(s, 0, sizeof(*s));
        s->count = (uint32_t)md_array_size(set_off) - 1;
        s->offset = set_off;
        s->idx = set_idx ? set_idx : md_alloc(alloc, sizeof(uint32_t));
        if (o.ndim == 0) s->single = true;
        o.sets = s;
    }
    if (drawn) {
        // The calls' drawings, over the map's own dimensions
        vial_val_t* dv = md_alloc(alloc, sizeof(vial_val_t));
        *dv = (vial_val_t){.dtype = VIAL_DT_DRAWING, .ndim = outer_nd, .data = (void*)drawn};
        memcpy(dv->dims, o.dims, outer_nd * sizeof(uint32_t));
        if (filtered) dv->dims[0] = (uint32_t)kept;
        o.drawn = dv;
    }
    *out = o;
    return true;
}

static bool eval_op_raw(vial_interp_t* in, uint32_t opi, md_allocator_i* alloc) {
    const vial_ir_t* ir = in->ir;
    const vial_ir_op_t* op = &ir->ops[opi];
    vial_kctx_t k = {.in = in, .op = op, .type = op->num_results ? &ir->values[op->result].type : NULL, .alloc = alloc};
    const vial_val_t* av[64];
    if (op->num_args > 64) return vial_rt_fail(&k, "R0103", "an op with more than 64 arguments");
    for (uint32_t i = 0; i < op->num_args; ++i) {
        const vial_ssa_t a = ir->args[op->arg_beg + i];
        av[i] = a ? &in->vals[a] : NULL;
    }
    vial_val_t* out = op->num_results ? &in->vals[op->result] : NULL;
    switch (op->kind) {
    case VIAL_IR_CONST:   *out = ir->consts[op->aux]; return true;
    case VIAL_IR_UNARY:   return vial_k_unary(&k, op->sub, av[0], out);
    case VIAL_IR_NOT:     return vial_k_not(&k, av[0], out);
    case VIAL_IR_BINARY:  return vial_k_binary(&k, op->sub, av[0], av[1], out);
    case VIAL_IR_FMA:     return vial_k_fma(&k, av[0], av[1], av[2], out);
    case VIAL_IR_COMPARE: return vial_k_compare(&k, op->sub, av[0], av[1], out);
    case VIAL_IR_LOGIC:   return vial_k_logic(&k, op->sub, av[0], av[1], out);
    case VIAL_IR_SETOP:   return vial_k_setop(&k, op->sub, av[0], av[1], out);
    case VIAL_IR_CONVERT: return vial_k_convert(&k, av[0], k.type->dtype, out);
    case VIAL_IR_KIND:    return vial_k_kind(&k, op->sub, av[0], out);
    case VIAL_IR_INDEX:   return vial_k_index(&k, av[0], ir->index_items + op->aux, op->sub, out);
    case VIAL_IR_LIST: {
        vial_val_t items[64];
        for (uint32_t i = 0; i < op->num_args; ++i) items[i] = *av[i];
        return vial_k_stack(&k, items, op->num_args, out);
    }
    case VIAL_IR_TUPLE: {
        vial_val_t* el = md_alloc(alloc, (op->num_args ? op->num_args : 1) * sizeof(vial_val_t));
        for (uint32_t i = 0; i < op->num_args; ++i) el[i] = *av[i];
        *out = (vial_val_t){.dtype = VIAL_DT_TUPLE, .elems = el, .num_elems = op->num_args};
        return true;
    }
    case VIAL_IR_ELEM:
        if (av[0]->dtype != VIAL_DT_TUPLE || op->aux >= av[0]->num_elems) return vial_rt_fail(&k, "R0103", "an element of what is not a tuple");
        *out = av[0]->elems[op->aux];
        return true;
    case VIAL_IR_BUILTIN: {
        const vial_builtin_t* b = vial_builtin_at(op->aux);
        if (!b) return vial_rt_fail(&k, "R0103", "an unknown built-in");
        return vial_k_builtin(&k, b->name, av, op->num_args ? ir->names + op->arg_beg : NULL, op->num_args, out);
    }
    case VIAL_IR_CALL: {
        const uint32_t body = ir->funcs[op->aux].body;
        vial_val_t params[32];
        for (uint32_t i = 0; i < op->num_args && i < 32; ++i) params[i] = *av[i];
        uint32_t ny = 0;
        if (!eval_region(in, body, params, out, 1, &ny, alloc)) return false;
        if (ny != 1) return vial_rt_fail(&k, "R0103", "a def gave no value");
        return true;
    }
    case VIAL_IR_APPLY: {
        vial_val_t params[32];
        for (uint32_t i = 0; i < op->num_args && i < 32; ++i) params[i] = *av[i];
        uint32_t ny = 0;
        if (!eval_region(in, op->region[0], params, out, 1, &ny, alloc)) return false;
        if (ny != 1) return vial_rt_fail(&k, "R0103", "a def gave no value");
        return true;
    }
    case VIAL_IR_MAP:
        return eval_map(in, op, av, out, alloc);
    case VIAL_IR_PAIRS:
        return vial_k_pairs(&k, op->sub, ir->ints[op->attr], ir->ints[op->attr + 1], av[0], av[1], av[2], out);
    case VIAL_IR_IF: {
        if (av[0]->dtype != VIAL_DT_BOOL || !av[0]->data) return vial_rt_fail(&k, "R0103", "an if without a bool");
        const bool c = *(const uint8_t*)av[0]->data;
        uint32_t ny = 0;
        return eval_region(in, op->region[c ? 0 : 1], NULL, out, op->num_results, &ny, alloc);
    }
    case VIAL_IR_FOLD:
        if (op->sub & VIAL_FOLD_AXIS) return eval_fold_along(in, op, av, out, alloc);
        return vial_rt_fail(&k, "R0103", "a fold is evaluated over the trajectory (vial_interp_run), not one frame alone");
    default:
        return vial_rt_fail(&k, "R0103", "%s is not evaluated yet", vial_ir_kind_str((vial_ir_kind_t)op->kind));
    }
}

// An op, and while drawing, what it does to drawings: shown() attaches one; a name, a call's return, an if's branch
// and a tuple's element keep the drawing of what they pass on; anything else computes a new value, drawn by its type
static bool eval_op(vial_interp_t* in, uint32_t opi, md_allocator_i* alloc) {
    if (!in->draw) return eval_op_raw(in, opi, alloc);
    const vial_ir_t* ir = in->ir;
    const vial_ir_op_t* op = &ir->ops[opi];
    if (op->kind == VIAL_IR_BUILTIN && op->num_args >= 2 && !strcmp(vial_builtin_at(op->aux)->name, "shown")) {
        const vial_ssa_t x = ir->args[op->arg_beg], d = ir->args[op->arg_beg + 1];
        if (!x) return eval_op_raw(in, opi, alloc);
        vial_val_t* out = &in->vals[op->result];
        *out = in->vals[x];
        if (d && in->state[d] && in->vals[d].dtype == VIAL_DT_DRAWING) {
            vial_val_t* dv = md_alloc(alloc, sizeof(vial_val_t));
            *dv = in->vals[d];
            dv->drawn = NULL;
            out->drawn = dv;
        }
        return true;
    }
    if (!eval_op_raw(in, opi, alloc)) return false;
    if (op->kind == VIAL_IR_BUILTIN && op->num_results == 1) {
        const char* bn = vial_builtin_at(op->aux)->name;
        if (!strcmp(bn, "angle") || !strcmp(bn, "dihedral") || !strcmp(bn, "within")) {
            vial_kctx_t k = {.in = in, .op = op, .type = &ir->values[op->result].type, .alloc = alloc, .map_index = -1};
            const vial_val_t* av[64];
            for (uint32_t i = 0; i < op->num_args && i < 64; ++i) av[i] = ir->args[op->arg_beg + i] ? &in->vals[ir->args[op->arg_beg + i]] : NULL;
            vial_val_t d;
            vial_val_t* res = &in->vals[op->result];
            const uint32_t nerr = (uint32_t)md_array_size(in->errors);
            const bool failed = in->failed;
            const vial_rt_error_t first = in->error;
            if (vial_k_builtin_draw(&k, bn, av, op->num_args ? ir->names + op->arg_beg : NULL, op->num_args, res, &d)) {
                vial_val_t* dv = md_alloc(alloc, sizeof(vial_val_t));
                *dv = d;
                res->drawn = dv;
            }
            // What fails to draw is no error of the value's
            if (md_array_size(in->errors) > nerr) md_array_shrink(in->errors, nerr);
            in->failed = failed;
            in->error = first;
            return true;
        }
    }
    const bool keeps = op->kind == VIAL_IR_CALL || op->kind == VIAL_IR_APPLY || op->kind == VIAL_IR_IF || op->kind == VIAL_IR_ELEM ||
                       op->kind == VIAL_IR_MAP;
    if (!keeps) for (uint32_t k = 0; k < op->num_results; ++k) in->vals[op->result + k].drawn = NULL;
    return true;
}

// at(x, frame=k) inside a def: x computed again from the def's own values at frame k, then the frame being evaluated
// again. Only what the def computes can be: a value from outside it that changes per frame is that frame's, so it is
// refused. The frame read is kept, as a def mapped over groups reads it once per group.
static bool region_at(vial_interp_t* in, uint32_t region, size_t at_pos, md_allocator_i* alloc) {
    const vial_ir_t* ir = in->ir;
    const vial_ir_region_t* r = &ir->regions[region];
    const vial_ir_op_t* op = &ir->ops[r->ops[at_pos]];
    vial_kctx_t k = {.in = in, .op = op, .map_index = -1};
    const vial_ssa_t xv = op->num_args > 0 ? ir->args[op->arg_beg] : 0;
    int64_t index = 0;
    if (!xv || !at_frame(in, &k, op, &index)) return xv ? false : vial_rt_fail(&k, "R0103", "at() needs a value and a frame");
    if (!in->load_frame) return vial_rt_fail(&k, "R0103", "at() needs the run's frames");

    // What x needs of the def's ops before it, and nothing from outside that changes per frame
    const size_t nv = md_array_size(ir->values);
    uint8_t* need = md_alloc(in->temp, nv ? nv : 1);
    memset(need, 0, nv ? nv : 1);
    need[xv] = 1;
    for (size_t j = at_pos; j-- > 0;) {
        const vial_ir_op_t* o = &ir->ops[r->ops[j]];
        bool needed = false;
        for (uint32_t q = 0; q < o->num_results; ++q) needed |= need[o->result + q] != 0;
        if (!needed) continue;
        for (uint32_t a = 0; a < o->num_args; ++a) { const vial_ssa_t s = ir->args[o->arg_beg + a]; if (s) need[s] = 1; }
    }
    for (size_t v = 1; v < nv; ++v) {
        if (!need[v]) continue;
        const vial_ir_value_t* iv = &ir->values[v];
        const bool inside = iv->region == region && iv->op != VIAL_IR_NO_OP;
        if (!inside && iv->type.stage == VIAL_STAGE_FRAME) {
            return vial_rt_fail(&k, "R0103", "at() in a def reads a value that changes per frame from outside it; pass it to the def");
        }
    }

    // The frame: kept, else read, which takes the reader's buffer, so the frame being evaluated is copied first
    vial_frame_t* cur = (vial_frame_t*)in->frame;
    if (in->at_index != index) {
        if (cur && cur->xyz) {
            float* keep = md_alloc(in->temp, cur->num_atoms * 3 * sizeof(float));
            memcpy(keep, cur->xyz, cur->num_atoms * 3 * sizeof(float));
            cur->xyz = keep;
        }
        vial_frame_t fr;
        if (!in->load_frame(in->load_user, index, &fr)) return vial_rt_fail(&k, "R0104", "at() reads frame %lld, which the run does not have", (long long)index);
        if (in->at_num_atoms < fr.num_atoms) {
            in->at_xyz = md_alloc(in->alloc, fr.num_atoms * 3 * sizeof(float));
            in->at_num_atoms = fr.num_atoms;
        }
        memcpy(in->at_xyz, fr.xyz, fr.num_atoms * 3 * sizeof(float));
        in->at_frame = fr;
        in->at_frame.xyz = in->at_xyz;
        in->at_index = index;
    }

    // Computed at that frame, then what it overwrote put back
    const vial_frame_t* prev = in->frame;
    vial_val_t* saved = md_alloc(in->temp, nv * sizeof(vial_val_t));
    uint8_t* saved_state = md_alloc(in->temp, nv);
    memcpy(saved, in->vals, nv * sizeof(vial_val_t));
    memcpy(saved_state, in->state, nv);
    in->frame = &in->at_frame;
    bool ok = true;
    for (size_t j = 0; j < at_pos && ok; ++j) {
        const uint32_t oj = r->ops[j];
        const vial_ir_op_t* o = &ir->ops[oj];
        bool needed = false;
        for (uint32_t q = 0; q < o->num_results; ++q) needed |= need[o->result + q] != 0;
        if (!needed || !in->live[oj] || o->kind == VIAL_IR_YIELD) continue;
        ok = eval_op(in, oj, alloc);
        for (uint32_t q = 0; q < o->num_results && ok; ++q) in->state[o->result + q] = 1;
    }
    vial_val_t got = {0};
    if (ok && in->state[xv]) got = vial_val_copy(&in->vals[xv], alloc);
    memcpy(in->vals, saved, nv * sizeof(vial_val_t));
    memcpy(in->state, saved_state, nv);
    in->frame = prev;
    if (!ok) return false;
    in->vals[op->result] = got;
    return true;
}

static bool eval_region(vial_interp_t* in, uint32_t region, const vial_val_t* params, vial_val_t* yields, uint32_t max_yields,
                        uint32_t* num_yields, md_allocator_i* alloc) {
    const vial_ir_t* ir = in->ir;
    const vial_ir_region_t* r = &ir->regions[region];
    for (uint32_t i = 0; i < r->num_params; ++i) {
        in->vals[r->param_beg + i] = params[i];
        in->state[r->param_beg + i] = 1;
    }
    *num_yields = 0;
    for (size_t i = 0; i < md_array_size(r->ops); ++i) {
        const uint32_t opi = r->ops[i];
        const vial_ir_op_t* op = &ir->ops[opi];
        if (op->kind == VIAL_IR_YIELD) {
            for (uint32_t k = 0; k < op->num_args && k < max_yields; ++k) yields[k] = in->vals[ir->args[op->arg_beg + k]];
            *num_yields = op->num_args;
            return true;
        }
        if (!in->live[opi]) continue;
        // Without a frame (a def whose value is static, evaluated before the frames), what changes per frame in it
        // feeds an at() alone, which computes it at its own frame
        if (!in->frame && op->num_results && ir->values[op->result].type.stage == VIAL_STAGE_FRAME) continue;
        if (op->kind == VIAL_IR_BUILTIN && !strcmp(vial_builtin_at(op->aux)->name, "at")) {
            if (!region_at(in, region, i, alloc)) return false;
        } else if (!eval_op(in, opi, alloc)) {
            return false;
        }
        for (uint32_t k = 0; k < op->num_results; ++k) in->state[op->result + k] = 1;
    }
    return true;
}

// ### THE TOP LEVEL ###

static bool is_static(const vial_ir_t* ir, const vial_ir_op_t* op) {
    return op->num_results && ir->values[op->result].type.stage == VIAL_STAGE_STATIC;
}

static bool is_trajectory(const vial_ir_t* ir, const vial_ir_op_t* op) {
    return op->num_results && ir->values[op->result].type.stage == VIAL_STAGE_TRAJECTORY;
}

static bool eval_top(vial_interp_t* in, bool static_only) {
    const vial_ir_t* ir = in->ir;
    const vial_ir_region_t* r = &ir->regions[ir->funcs[0].body];
    bool ok = true;
    for (size_t i = 0; i < md_array_size(r->ops); ++i) {
        const uint32_t opi = r->ops[i];
        const vial_ir_op_t* op = &ir->ops[opi];
        if (op->kind == VIAL_IR_YIELD) break;
        if (!op->num_results || !in->live[opi]) continue;
        const bool st = is_static(ir, op);
        if (st && in->state[op->result] == 2) continue;
        if (static_only && !st) continue;
        if (!st && is_trajectory(ir, op)) continue;
        if (st && op->kind == VIAL_IR_BUILTIN && !strcmp(vial_builtin_at(op->aux)->name, "at")) {
            if (eval_at(in, opi)) in->state[op->result] = 2;
            else ok = false;
            continue;
        }
        if (st && op->kind == VIAL_IR_BUILTIN && !strcmp(vial_builtin_at(op->aux)->name, "mcs")) {
            if (eval_mcs(in, opi)) in->state[op->result] = 2;
            else ok = false;
            continue;
        }
        // A value computed from one that failed is not computed either
        bool ready = true;
        for (uint32_t k = 0; k < op->num_args; ++k) {
            const vial_ssa_t a = ir->args[op->arg_beg + k];
            if (a && !in->state[a]) ready = false;
        }
        if (!ready) {
            // A static value's inputs are static and come before it, so one not ready, with nothing failed, is a
            // value the check staged wrong: said, rather than a run that fails without a word
            if (st && !in->failed) {
                vial_kctx_t k = {.in = in, .op = op};
                vial_rt_fail(&k, "R0103", "a value known when compiling reads one that is not: a mistake in the compiler; please report the script");
            }
            ok = false;
            continue;
        }
        if (!eval_op(in, opi, st ? in->alloc : in->temp)) { ok = false; continue; }
        for (uint32_t k = 0; k < op->num_results; ++k) in->state[op->result + k] = st ? 2 : 1;
    }
    return ok;
}

bool vial_interp_static(vial_interp_t* in) {
    in->frame = NULL;
    return eval_top(in, true);
}

bool vial_interp_frame(vial_interp_t* in, const vial_frame_t* frame) {
    // What the last frame computed goes
    const size_t nv = md_array_size(in->state);
    for (size_t i = 0; i < nv; ++i) if (in->state[i] == 1) in->state[i] = 0;
    md_vm_arena_reset(in->temp);
    in->frame_epoch += 1;
    const bool st = eval_top(in, true);
    in->frame = frame;
    return eval_top(in, false) && st;
}

// ### THE TRAJECTORY ###
// A static op is computed once. A per-frame op runs for each frame, in the sweep its inputs allow: a value that reads
// a whole series, such as ends - mean(ends, axis='frame'), runs in the sweep after the series ends. A once op runs
// after a sweep: one that reads per-frame values as series (mean over frames, smooth, histogram), and one computed from
// whole-trajectory values alone (eigh(C)). A fold is a per-frame op whose state carries from frame to frame.

static bool reads_frames(const vial_ir_t* ir, const vial_ir_op_t* op) {
    for (uint32_t k = 0; k < op->num_args; ++k) {
        const vial_ssa_t a = ir->args[op->arg_beg + k];
        if (!a) continue;
        const vial_type_t* t = &ir->values[a].type;
        if (t->stage == VIAL_STAGE_FRAME || (t->stage == VIAL_STAGE_TRAJECTORY && (t->flags & VIAL_TYPE_PER_FRAME))) return true;
    }
    return false;
}

void vial_interp_classify(vial_interp_t* in);
static void classify(vial_interp_t* in) { vial_interp_classify(in); }

void vial_interp_classify(vial_interp_t* in) {
    const vial_ir_t* ir = in->ir;
    const size_t no = md_array_size(ir->ops);
    md_array_resize(in->op_class, no, in->alloc);
    md_array_resize(in->op_sweep, no, in->alloc);
    memset(in->op_class, 0, no);
    memset(in->op_sweep, 0, no);
    const vial_ir_region_t* r = &ir->regions[ir->funcs[0].body];
    for (size_t i = 0; i < md_array_size(r->ops); ++i) {
        const uint32_t opi = r->ops[i];
        const vial_ir_op_t* op = &ir->ops[opi];
        if (!op->num_results || op->kind == VIAL_IR_YIELD) continue;
        const vial_type_t* t = &ir->values[op->result].type;
        uint8_t cls = VIAL_OP_STATIC;
        if (t->stage == VIAL_STAGE_FRAME) cls = VIAL_OP_PER_FRAME;
        else if (t->stage == VIAL_STAGE_TRAJECTORY) {
            // A window over frames (smooth, derivative) keeps the frame but needs the whole series; every other value
            // that keeps the frame is computed frame by frame, a fold in order
            const char* bname = op->kind == VIAL_IR_BUILTIN ? vial_builtin_at(op->aux)->name : "";
            const bool window = (!strcmp(bname, "smooth") || !strcmp(bname, "derivative")) && reads_frames(ir, op);
            cls = op->kind == VIAL_IR_FOLD && !(op->sub & VIAL_FOLD_AXIS) ? VIAL_OP_PER_FRAME :
                  op->kind == VIAL_IR_BUILTIN && vial_accum_builtin(bname) ? VIAL_OP_ACCUM :
                  window ? VIAL_OP_ONCE :
                  (t->flags & VIAL_TYPE_PER_FRAME) ? VIAL_OP_PER_FRAME : VIAL_OP_ONCE;
        }
        in->op_class[opi] = cls;
        // The sweep: a per-frame op after its per-frame inputs' sweeps and after the sweeps once inputs follow. An
        // accumulated op (accum.h) adds its frames as a per-frame op computes them, and is made, as a once op, after
        // its sweep.
        const bool by_frame = cls == VIAL_OP_PER_FRAME || cls == VIAL_OP_ACCUM;
        uint8_t sweep = cls == VIAL_OP_STATIC ? 0 : 1;
        for (uint32_t k = 0; k < op->num_args; ++k) {
            const vial_ssa_t a = ir->args[op->arg_beg + k];
            if (!a || ir->values[a].op == VIAL_IR_NO_OP) continue;
            const uint32_t src = ir->values[a].op;
            const uint8_t sc = in->op_class[src], ss = in->op_sweep[src];
            uint8_t need = 0;
            if (sc == VIAL_OP_PER_FRAME) need = ss;
            else if (sc == VIAL_OP_ONCE || sc == VIAL_OP_ACCUM) need = by_frame ? ss + 1 : ss;
            if (need > sweep) sweep = need;
        }
        in->op_sweep[opi] = sweep;
    }
}

const vial_val_t* vial_interp_at(const vial_interp_t* in, vial_ssa_t v, int64_t f) {
    if (!v || v >= md_array_size(in->vals)) return NULL;
    const uint32_t op = in->ir->values[v].op;
    if (op != VIAL_IR_NO_OP && in->op_class && in->op_class[op] == VIAL_OP_PER_FRAME) {
        if (!in->series || !in->series[v] || f < 0 || f >= in->num_frames) return NULL;
        return in->series[v][f].dtype || in->series[v][f].ndim ? &in->series[v][f] : NULL;
    }
    return vial_interp_value(in, v);
}

// One frame of a series, made by a once op such as smooth: the value at frame f
static vial_val_t frame_of(const vial_val_t* s, int64_t f, md_allocator_i* alloc) {
    vial_val_t e = *s;
    e.flags &= ~VIAL_VAL_FRAMES;
    e.ndim = s->ndim - 1;
    memmove(e.dims, s->dims + 1, e.ndim * sizeof(uint32_t));
    size_t inner = 1;
    for (uint8_t k = 0; k < e.ndim; ++k) inner *= e.dims[k];
    if (s->data) e.data = (uint8_t*)s->data + (size_t)f * inner * vial_dtype_size(s->dtype);
    e.missing = NULL;
    for (size_t k = 0; k < inner; ++k) if (vial_val_is_missing(s, (size_t)f * inner + k)) vial_val_set_missing(&e, k, alloc);
    return e;
}

// Frame f of a matrix of truths kept as pairs, made from them into alloc; false when the frame was not computed
static bool pairs_frame(const vial_interp_t* in, vial_ssa_t v, int64_t f, md_allocator_i* alloc, vial_val_t* out) {
    const md_pair_frames_t* pf = in->series_pairs && v < md_array_size(in->series_pairs) ? in->series_pairs[v] : NULL;
    if (!pf || f < 0 || !md_pair_frames_has(pf, (uint32_t)f)) return false;
    const uint32_t dims[2] = {md_pair_frames_rows(pf), md_pair_frames_cols(pf)};
    vial_val_t o = vial_val_make(VIAL_DT_BOOL, 2, dims, alloc);
    if (!o.data || !md_pair_frames_frame(o.data, pf, (uint32_t)f)) return false;
    *out = o;
    return true;
}

// Of the frames where mask[f] is nonzero (NULL for every frame), those of a matrix of truths kept as pairs that were
// computed, stacked as the run stacks a series: frames not computed are left out where skip, else missing throughout
static bool pairs_stacked(const vial_interp_t* in, vial_ssa_t a, const uint8_t* mask, bool skip, md_allocator_i* alloc, vial_val_t* out) {
    const md_pair_frames_t* pf = in->series_pairs && a < md_array_size(in->series_pairs) ? in->series_pairs[a] : NULL;
    if (!pf) return false;
    const int64_t nf = in->num_frames;
    const uint32_t rows = md_pair_frames_rows(pf), cols = md_pair_frames_cols(pf);
    int64_t count = 0;
    for (int64_t f = 0; f < nf; ++f) if (!mask || mask[f]) count += !skip || md_pair_frames_has(pf, (uint32_t)f);
    if (!count) return false;
    const uint32_t dims[3] = {(uint32_t)count, rows, cols};
    vial_val_t o = vial_val_make(VIAL_DT_BOOL, 3, dims, alloc);
    o.flags = VIAL_VAL_FRAMES;
    const size_t inner = (size_t)rows * cols;
    int64_t w = 0;
    for (int64_t f = 0; f < nf; ++f) {
        if (mask && !mask[f]) continue;
        const bool have = md_pair_frames_has(pf, (uint32_t)f);
        if (skip && !have) continue;
        if (!have || !md_pair_frames_frame((uint8_t*)o.data + (size_t)w * inner, pf, (uint32_t)f)) {
            for (size_t k = 0; k < inner; ++k) vial_val_set_missing(&o, (size_t)w * inner + k, alloc);
        }
        w++;
    }
    *out = o;
    return true;
}

// A reduction over the frames of a matrix of truths kept as pairs, mean, sum, any or all of it with axis='frame' and
// nothing else, counted from the frames each entry is true in over the frames where mask[f] is nonzero (NULL for every
// frame), so that the matrix is never made at every frame. Frames not computed are left out, as missing ones are; with
// none, the result is missing. False for any other op.
static bool pairs_reduce(const vial_interp_t* in, uint32_t opi, const uint8_t* mask, md_allocator_i* alloc, vial_val_t* out) {
    const vial_ir_t* ir = in->ir;
    const vial_ir_op_t* op = &ir->ops[opi];
    if (op->kind != VIAL_IR_BUILTIN || op->num_args < 2 || !in->series_pairs || !ir->names) return false;
    const char* name = vial_builtin_at(op->aux)->name;
    const int kind = !strcmp(name, "mean") ? 0 : !strcmp(name, "sum") ? 1 : !strcmp(name, "any") ? 2 : !strcmp(name, "all") ? 3 : -1;
    if (kind < 0) return false;
    // The value first, axis= named; any other argument given (by=) is not counted here
    const vial_ssa_t x = ir->args[op->arg_beg];
    vial_ssa_t ax = 0;
    for (uint32_t q = 1; q < op->num_args; ++q) {
        const vial_ssa_t aq = ir->args[op->arg_beg + q];
        if (md_str_eq(ir->names[op->arg_beg + q], MD_STR_LIT("axis"))) ax = aq;
        else if (aq) return false;
    }
    if (!x || !ax || x >= md_array_size(in->series_pairs) || !in->series_pairs[x]) return false;
    const uint32_t aop = ir->values[ax].op;
    if (aop == VIAL_IR_NO_OP || ir->ops[aop].kind != VIAL_IR_CONST) return false;
    const vial_val_t* axis = &ir->consts[ir->ops[aop].aux];
    if (axis->dtype != VIAL_DT_STR || axis->ndim || !md_str_eq(*(const md_str_t*)axis->data, MD_STR_LIT("frame"))) return false;
    const md_pair_frames_t* pf = in->series_pairs[x];
    const uint32_t rows = md_pair_frames_rows(pf), cols = md_pair_frames_cols(pf);
    const size_t n = (size_t)rows * cols;
    const uint8_t dt = ir->values[op->result].type.dtype;
    if ((kind == 0 && dt != VIAL_DT_FLOAT && dt != VIAL_DT_FLOAT64) || (kind == 1 && dt != VIAL_DT_INT) || (kind >= 2 && dt != VIAL_DT_BOOL)) return false;
    md_bitset_t frames = md_bitset_range(0, (uint32_t)in->num_frames);
    if (mask) {
        uint32_t* idx = md_alloc(alloc, ((size_t)in->num_frames + 1) * sizeof(uint32_t));
        size_t ni = 0;
        for (int64_t f = 0; f < in->num_frames; ++f) if (mask[f]) idx[ni++] = (uint32_t)f;
        frames = md_bitset_from_indices(idx, ni, alloc);
    }
    float* frac = md_alloc(alloc, (n ? n : 1) * sizeof(float));
    const size_t num = md_pair_frames_occupancy(frac, pf, frames);
    const uint32_t dims[2] = {rows, cols};
    vial_val_t o = vial_val_make(dt, 2, dims, alloc);
    for (size_t i = 0; i < n; ++i) {
        if (!num) { vial_val_set_missing(&o, i, alloc); continue; }
        const int64_t c = llround((double)frac[i] * (double)num);
        switch (kind) {
        case 0: if (dt == VIAL_DT_FLOAT) ((float*)o.data)[i] = frac[i]; else ((double*)o.data)[i] = (double)c / (double)num; break;
        case 1: ((int32_t*)o.data)[i] = (int32_t)c; break;
        case 2: ((uint8_t*)o.data)[i] = c > 0; break;
        default: ((uint8_t*)o.data)[i] = c == (int64_t)num; break;
        }
    }
    *out = o;
    return true;
}

// A per-frame value's series, stacked: [frames] and its shape, flagged as frames
static bool stacked(vial_interp_t* in, vial_ssa_t a, vial_val_t* out) {
    if (pairs_stacked(in, a, NULL, false, in->alloc, out)) return true;
    const vial_val_t* s = in->series ? in->series[a] : NULL;
    if (!s) return false;
    const int64_t nf = in->num_frames;
    const vial_val_t* first = &s[0];
    vial_val_t o = {.dtype = first->dtype, .ndim = first->ndim + 1, .flags = VIAL_VAL_FRAMES};
    o.dims[0] = (uint32_t)nf;
    memcpy(o.dims + 1, first->dims, first->ndim * sizeof(uint32_t));
    const size_t inner = vial_val_count(first), es = vial_dtype_size(first->dtype);
    const vial_val_t made = vial_val_make(o.dtype, o.ndim, o.dims, in->alloc);
    o.data = made.data;
    for (int64_t f = 0; f < nf; ++f) {
        const vial_val_t* v = &s[f];
        if (vial_val_count(v) != inner || v->dtype != first->dtype) {
            // A frame that was not computed: missing throughout
            for (size_t k = 0; k < inner; ++k) vial_val_set_missing(&o, (size_t)f * inner + k, in->alloc);
            continue;
        }
        if (es && v->data) memcpy((uint8_t*)o.data + (size_t)f * inner * es, v->data, inner * es);
        for (size_t k = 0; k < inner; ++k) if (vial_val_is_missing(v, k)) vial_val_set_missing(&o, (size_t)f * inner + k, in->alloc);
    }
    *out = o;
    return true;
}

// A fold's step for this frame: the state after it, or the state carried over when x is missing and skipped
static bool eval_fold(vial_interp_t* in, uint32_t opi) {
    const vial_ir_t* ir = in->ir;
    const vial_ir_op_t* op = &ir->ops[opi];
    vial_kctx_t k = {.in = in, .op = op, .map_index = -1};
    const vial_ssa_t r = op->result;
    const vial_val_t* x = &in->vals[ir->args[op->arg_beg]];
    const vial_val_t* init = &in->vals[ir->args[op->arg_beg + 1]];
    if (md_array_size(in->fold_state) <= r) {
        const size_t old = md_array_size(in->fold_state);
        md_array_resize(in->fold_state, r + 1, in->alloc);
        md_array_resize(in->fold_has, r + 1, in->alloc);
        memset(in->fold_state + old, 0, (r + 1 - old) * sizeof(vial_val_t));
        memset(in->fold_has + old, 0, r + 1 - old);
    }
    bool x_missing = false;
    for (size_t i = 0; i < vial_val_count(x); ++i) x_missing = x_missing || vial_val_is_missing(x, i);
    const bool skip = (op->sub & VIAL_FOLD_SKIP) != 0;
    if (!in->fold_has[r]) {
        // The initial state: init, taken from the first frame where it is present
        bool init_missing = false;
        for (size_t i = 0; i < vial_val_count(init); ++i) init_missing = init_missing || vial_val_is_missing(init, i);
        if (init_missing) { in->vals[r] = *init; return true; }
        in->fold_state[r] = vial_val_copy(init, in->alloc);
        in->fold_has[r] = 1;
    }
    if (!(skip && x_missing)) {
        vial_val_t params[2] = {in->fold_state[r], *x};
        vial_val_t next;
        uint32_t ny = 0;
        if (!eval_region_pub(in, op->region[0], params, &next, 1, &ny, in->temp)) return false;
        if (ny != 1) return vial_rt_fail(&k, "R0103", "a fold's step gave no state");
        in->fold_state[r] = vial_val_copy(&next, in->alloc);
    }
    in->vals[r] = in->fold_state[r];
    return true;
}

static bool needs_series(const vial_interp_t* in, vial_ssa_t v) {
    const vial_ir_t* ir = in->ir;
    // Outputs, but for those written out as frames finish, which a series would hold a second time, and matrices kept
    // as pairs; what a once op or a later sweep reads is kept apart
    if (in->stream_pairs && in->stream_pairs[v]) return false;
    if (in->stream && in->stream[v]) return false;
    for (size_t i = 0; i < md_array_size(ir->outputs); ++i) if (ir->outputs[i].value == v) return true;
    return false;
}

enum { FRAME_OK = 0, FRAME_FAILED = 1, FRAME_STOP = 2 };

// A value written out at frame f: as many elements as its row holds, NaN for a missing float, nothing when it has
// another shape than the row (the row keeps what it was set to)
static void stream_out(vial_interp_t* main, vial_ssa_t v, int64_t f, const vial_val_t* val) {
    const uint32_t n = main->stream_count[v];
    const uint8_t dt = main->ir->values[v].type.dtype;
    if (val->dtype != dt || vial_val_count(val) != n || !val->data) return;
    const size_t es = vial_dtype_size(dt);
    uint8_t* row = main->stream[v] + (size_t)f * n * es;
    memcpy(row, val->data, n * es);
    if (val->missing) {
        for (uint32_t i = 0; i < n; ++i) {
            if (!vial_val_is_missing(val, i)) continue;
            if (dt == VIAL_DT_FLOAT) ((float*)row)[i] = NAN;
            else if (dt == VIAL_DT_FLOAT64) ((double*)row)[i] = NAN;
        }
    }
    if (main->stream_summary && main->stream_summary[v] && dt == VIAL_DT_FLOAT) vial_summarize(main->stream_summary[v], f, (const float*)row, n);
}

// A matrix of truths at frame f, as the entries true in it; missing ones are not. Nothing when it has another shape.
static void pairs_into(md_pair_frames_t* pf, int64_t f, const vial_val_t* val, md_allocator_i* temp) {
    if (val->dtype != VIAL_DT_BOOL || val->ndim != 2 || !val->data || f < 0) return;
    if (val->dims[0] != md_pair_frames_rows(pf) || val->dims[1] != md_pair_frames_cols(pf)) return;
    const size_t n = (size_t)val->dims[0] * val->dims[1];
    const uint8_t* m = val->data;
    size_t count = 0;
    for (size_t i = 0; i < n; ++i) count += m[i] && !vial_val_is_missing(val, i);
    uint32_t* entries = count ? md_alloc(temp, count * sizeof(uint32_t)) : NULL;
    if (count && !entries) return;
    size_t k = 0;
    for (size_t i = 0; i < n; ++i) if (m[i] && !vial_val_is_missing(val, i)) entries[k++] = (uint32_t)i;
    md_pair_frames_add(pf, (uint32_t)f, entries, count);
}

static int cmp_float(const void* a, const void* b) {
    const float x = *(const float*)a, y = *(const float*)b;
    return (x > y) - (x < y);
}

// As v1's: the mean, variance and extent over the members; for periodic values circular statistics (Mardia & Jupp,
// Directional Statistics): the mean direction, the square of the circular standard deviation sqrt(-2 ln R) capped at
// half the period, and the shortest arc that holds every value, min in [beg, end[ and max past end where it crosses it.
void vial_summarize(const vial_summary_t* s, int64_t f, const float* row, uint32_t n) {
    float mean = NAN, var = NAN, lo = NAN, hi = NAN;
    uint32_t k = 0;
    if (s->period_end > s->period_beg) {
        const double beg = s->period_beg, len = (double)s->period_end - beg, to_angle = 6.283185307179586 / len;
        float stack[256];
        float* sc = n <= 256 ? stack : md_alloc(md_get_heap_allocator(), n * sizeof(float));
        double sc_sum = 0, ss_sum = 0;
        for (uint32_t i = 0; i < n; ++i) {
            if (isnan(row[i])) continue;
            double w = fmod((double)row[i] - beg, len);
            if (w < 0) w += len;
            const float wf = (float)(beg + w);
            sc[k++] = wf < s->period_end ? wf : s->period_beg;
            sc_sum += cos(w * to_angle);
            ss_sum += sin(w * to_angle);
        }
        if (k) {
            sc_sum /= k; ss_sum /= k;
            const double R = sqrt(sc_sum * sc_sum + ss_sum * ss_sum);
            double m = fmod(atan2(ss_sum, sc_sum) / to_angle, len);
            if (m < 0) m += len;
            mean = (float)(beg + m);
            if (mean >= s->period_end) mean = s->period_beg;
            if (R < VIAL_CIRCLE_CANCELS) mean = NAN;    // no mean direction
            const double pi = 3.141592653589793;
            double va = R > 0.0 ? -2.0 * log(R) : pi * pi;
            va = va < 0 ? 0 : va > pi * pi ? pi * pi : va;
            const double sd = sqrt(va) / to_angle;
            var = (float)(sd * sd);
            qsort(sc, k, sizeof(float), cmp_float);
            uint32_t first = 0;
            double gap = (double)sc[0] + len - (double)sc[k - 1];
            for (uint32_t i = 1; i < k; ++i) {
                const double g = (double)sc[i] - (double)sc[i - 1];
                if (g > gap) { gap = g; first = i; }
            }
            lo = sc[first];
            hi = (float)((double)sc[first] + (len - gap));
        }
        if (sc != stack) md_free(md_get_heap_allocator(), sc, n * sizeof(float));
    } else {
        double sum = 0;
        for (uint32_t i = 0; i < n; ++i) {
            if (isnan(row[i])) continue;
            if (!k || row[i] < lo) lo = row[i];
            if (!k || row[i] > hi) hi = row[i];
            sum += row[i];
            ++k;
        }
        if (k) {
            const double m = sum / k;
            double v = 0;
            for (uint32_t i = 0; i < n; ++i) if (!isnan(row[i])) v += ((double)row[i] - m) * ((double)row[i] - m);
            mean = (float)m;
            var = (float)(v / k);
        }
    }
    s->mean[f] = mean;
    s->var[f] = var;
    s->ext[2 * f] = lo;
    s->ext[2 * f + 1] = hi;
}

// An accumulated op's arguments, as the kernels take them
static void accum_args(const vial_interp_t* in, const vial_ir_op_t* op, const vial_val_t** av, uint32_t cap) {
    const vial_ir_t* ir = in->ir;
    for (uint32_t i = 0; i < op->num_args && i < cap; ++i) {
        const vial_ssa_t a = ir->args[op->arg_beg + i];
        av[i] = a && in->state[a] ? &in->vals[a] : NULL;
    }
}

// This frame added to an accumulated op's sum, which main holds, from `in`, main or a worker
static bool add_accum(vial_interp_t* in, vial_interp_t* main, uint32_t opi) {
    const vial_ir_t* ir = in->ir;
    const vial_ir_op_t* op = &ir->ops[opi];
    vial_accum_t* acc = opi < md_array_size(main->accums) ? main->accums[opi] : NULL;
    if (!acc) return false;     // it failed to begin, and said so
    for (uint32_t k = 0; k < op->num_args; ++k) {
        const vial_ssa_t a = ir->args[op->arg_beg + k];
        if (a && !in->state[a]) return false;   // an argument failed at this frame, and said so
    }
    const vial_val_t* av[16] = {0};
    if (op->num_args > 16) return false;
    accum_args(in, op, av, 16);
    vial_kctx_t k = {.in = in, .op = op, .type = &ir->values[op->result].type, .alloc = in->temp, .map_index = -1};
    return vial_accum_add(&k, acc, av, op->num_args ? ir->names + op->arg_beg : NULL, op->num_args);
}

// The accumulated ops of a sweep set up, before its frames: their static arguments, and frame 0 for what a volume takes
// from it (an sdf's reference, a cell's grid)
static bool begin_accums(vial_interp_t* in, uint8_t sweep) {
    const vial_ir_t* ir = in->ir;
    const vial_ir_region_t* top = &ir->regions[ir->funcs[0].body];
    bool ok = true;
    for (size_t i = 0; i < md_array_size(top->ops); ++i) {
        const uint32_t opi = top->ops[i];
        const vial_ir_op_t* op = &ir->ops[opi];
        if (!in->live[opi] || in->op_class[opi] != VIAL_OP_ACCUM || in->op_sweep[opi] != sweep) continue;
        vial_kctx_t k = {.in = in, .op = op, .type = &ir->values[op->result].type, .alloc = in->alloc, .map_index = -1};
        const vial_val_t* av[16] = {0};
        if (op->num_args > 16) { ok = vial_rt_fail(&k, "R0103", "`%s` with more than 16 arguments", vial_builtin_at(op->aux)->name); continue; }
        accum_args(in, op, av, 16);
        vial_frame_t first;
        const bool have_first = in->num_frames > 0 && in->load_frame && in->load_frame(in->load_user, 0, &first);
        vial_accum_t* acc = md_alloc(in->alloc, sizeof(vial_accum_t));
        if (!vial_accum_begin(&k, acc, vial_builtin_at(op->aux)->name, av, op->num_args ? ir->names + op->arg_beg : NULL, op->num_args,
                              have_first ? &first : NULL, in->alloc)) {
            vial_accum_free(acc);
            ok = false;
            continue;
        }
        in->accums[opi] = acc;
    }
    return ok;
}

// The accumulated ops of a sweep made, after its frames: their values, as once ops have theirs
static void end_accums(vial_interp_t* in, uint8_t sweep) {
    const vial_ir_t* ir = in->ir;
    const vial_ir_region_t* top = &ir->regions[ir->funcs[0].body];
    for (size_t i = 0; i < md_array_size(top->ops); ++i) {
        const uint32_t opi = top->ops[i];
        const vial_ir_op_t* op = &ir->ops[opi];
        if (!in->live[opi] || in->op_class[opi] != VIAL_OP_ACCUM || in->op_sweep[opi] != sweep || !in->accums[opi]) continue;
        vial_kctx_t k = {.in = in, .op = op, .type = &ir->values[op->result].type, .alloc = in->alloc, .map_index = -1};
        if (vial_accum_end(&k, in->accums[opi], &in->vals[op->result])) in->state[op->result] = 3;
    }
}

// One frame of a sweep, in `in`, which is main or one of its workers: the per-frame ops of this sweep, and what earlier
// sweeps computed read at this frame. FRAME_FAILED when an op failed, which leaves the rest of the frame computed;
// FRAME_STOP when the frame does not load or the evaluation is interrupted.
static int run_frame(vial_interp_t* in, vial_interp_t* main, uint8_t sweep, int64_t f) {
    const vial_ir_t* ir = in->ir;
    const vial_ir_region_t* top = &ir->regions[ir->funcs[0].body];
    const size_t nv = md_array_size(ir->values);
    if (main->stop && md_atomic_load64(main->stop)) return FRAME_STOP;
    md_atomic_fetch_add64(&main->frames_done, 1);
    in->sweep = sweep;
    in->frame = NULL;
    in->err_seq = 0;
    vial_frame_t fr;
    if (!in->load_frame || !in->load_frame(in->load_user, f, &fr)) {
        vial_frame_t at = {.index = f};
        in->frame = &at;
        vial_kctx_t k = {.in = in, .map_index = -1};
        vial_rt_fail(&k, "R0104", "frame %lld does not load", (long long)f);
        in->frame = NULL;
        return FRAME_STOP;
    }
    main->times[f] = fr.time;
    in->frame = &fr;
    for (size_t v = 0; v < nv; ++v) if (in->state[v] == 1) in->state[v] = 0;
    md_vm_arena_reset(in->temp);
    in->frame_epoch += 1;
    int result = FRAME_OK;
    for (size_t i = 0; i < md_array_size(top->ops); ++i) {
        const uint32_t opi = top->ops[i];
        const vial_ir_op_t* op = &ir->ops[opi];
        if (!op->num_results || !in->live[opi]) continue;
        // Static ops were computed before the sweeps; once ops after an earlier sweep, their series read below
        if (in->op_class[opi] == VIAL_OP_ACCUM) {
            if (in->op_sweep[opi] == sweep && !add_accum(in, main, opi)) result = FRAME_FAILED;
            continue;
        }
        if (in->op_class[opi] != VIAL_OP_PER_FRAME) continue;
        const uint8_t sw = in->op_sweep[opi];
        if (sw > sweep) continue;
        if (sw < sweep) {
            // Computed in an earlier sweep: its value at this frame, when kept
            if (in->series[op->result] && (in->series[op->result][f].dtype || in->series[op->result][f].ndim)) {
                in->vals[op->result] = in->series[op->result][f];
                in->state[op->result] = 1;
            } else if (pairs_frame(in, op->result, f, in->temp, &in->vals[op->result])) {
                in->state[op->result] = 1;
            }
            continue;
        }
        // Inputs that are series made after an earlier sweep are read at this frame
        bool ready = true;
        const vial_val_t* saved_vals[64];
        vial_ssa_t saved_ssa[64];
        uint32_t ns = 0;
        for (uint32_t k = 0; k < op->num_args; ++k) {
            const vial_ssa_t a = ir->args[op->arg_beg + k];
            if (!a) continue;
            if (!in->state[a]) { ready = false; break; }
            if (in->state[a] == 3 && (in->vals[a].flags & VIAL_VAL_FRAMES) && ns < 64) {
                saved_vals[ns] = md_alloc(in->temp, sizeof(vial_val_t));
                *(vial_val_t*)saved_vals[ns] = in->vals[a];
                saved_ssa[ns++] = a;
                in->vals[a] = frame_of(&in->vals[a], f, in->temp);
            }
        }
        bool done = false;
        if (ready) done = op->kind == VIAL_IR_FOLD && !(op->sub & VIAL_FOLD_AXIS) ? eval_fold(in, opi) : eval_op_pub(in, opi, in->temp);
        for (uint32_t q = 0; q < ns; ++q) in->vals[saved_ssa[q]] = *saved_vals[q];
        if (!done) { result = FRAME_FAILED; continue; }
        in->state[op->result] = 1;
        if (in->series[op->result]) in->series[op->result][f] = vial_val_copy(&in->vals[op->result], in->alloc);
        else if (in->series_pairs && in->series_pairs[op->result]) pairs_into(in->series_pairs[op->result], f, &in->vals[op->result], in->temp);
        if (main->stream && main->stream[op->result]) stream_out(main, op->result, f, &in->vals[op->result]);
        if (main->stream_pairs && main->stream_pairs[op->result]) pairs_into(main->stream_pairs[op->result], f, &in->vals[op->result], in->temp);
    }
    if (sweep < 8 && main->frame_done[sweep]) main->frame_done[sweep][f] = 1;
    in->frame = NULL;
    return result;
}

// A sweep's frames in chunks, each taken by a free worker
typedef struct sweep_job_t {
    vial_interp_t*      main;
    uint8_t             sweep;
    int64_t             num_frames;
    int64_t             chunk;
    volatile uint64_t   failed;
    volatile uint64_t   stop;
} sweep_job_t;

// Chunks [c_beg, c_end) of a sweep's frames, on the worker of the executor's thread_idx (one per thread_idx, and no two
// pieces at once share one: md_executor.h)
static void sweep_chunk(void* arg, uint32_t c_beg, uint32_t c_end, uint32_t thread_idx) {
    sweep_job_t* job = arg;
    vial_interp_t* main = job->main;
    MD_ASSERT(thread_idx < main->num_workers);
    vial_interp_t* w = &main->workers[thread_idx];
    for (uint32_t c = c_beg; c < c_end; ++c) {
        const int64_t beg = (int64_t)c * job->chunk, end = MD_MIN(beg + job->chunk, job->num_frames);
        for (int64_t f = beg; f < end && !md_atomic_load64(&job->stop); ++f) {
            const int r = run_frame(w, main, job->sweep, f);
            if (r == FRAME_FAILED) md_atomic_fetch_add64(&job->failed, 1);
            if (r == FRAME_STOP) { md_atomic_fetch_add64(&job->failed, 1); md_atomic_fetch_add64(&job->stop, 1); }
        }
    }
    if (w->load_release) w->load_release(w->load_user);
}

// A worker ready for a sweep: what main holds that is not per frame, static values and what earlier sweeps finished
static void worker_sync(vial_interp_t* w, const vial_interp_t* main) {
    const size_t nv = md_array_size(main->state);
    for (size_t v = 0; v < nv; ++v) {
        if (main->state[v] >= 2) { w->vals[v] = main->vals[v]; w->state[v] = main->state[v]; }
        else w->state[v] = 0;
    }
    w->op_class = main->op_class;
    w->op_sweep = main->op_sweep;
    w->series = main->series;
    w->series_pairs = main->series_pairs;
    w->num_frames = main->num_frames;
    w->times = main->times;
    w->stop = main->stop;
    w->max_elements = main->max_elements;
    w->plain = main->plain;
    memcpy(w->live, main->live, md_array_size(main->live));
}

static int cmp_error(const void* a, const void* b) {
    const vial_rt_error_t* x = a;
    const vial_rt_error_t* y = b;
    if (x->sweep != y->sweep) return x->sweep < y->sweep ? -1 : 1;
    if (x->frame != y->frame) return x->frame < y->frame ? -1 : 1;
    return x->seq < y->seq ? -1 : x->seq > y->seq;
}

// Every interpreter's errors as one: in the order one thread meets them, each failure once
static void merge_errors(vial_interp_t* in) {
    vial_rt_error_t* all = NULL;
    for (size_t i = 0; i < md_array_size(in->errors); ++i) md_array_push(all, in->errors[i], in->alloc);
    for (size_t w = 0; w < in->num_workers; ++w) {
        const vial_interp_t* wk = &in->workers[w];
        for (size_t i = 0; i < md_array_size(wk->errors); ++i) md_array_push(all, wk->errors[i], in->alloc);
    }
    const size_t n = md_array_size(all);
    if (n > 1) qsort(all, n, sizeof(vial_rt_error_t), cmp_error);
    md_array_shrink(in->errors, 0);
    for (size_t i = 0; i < n; ++i) {
        bool seen = false;
        for (size_t j = 0; j < md_array_size(in->errors) && !seen; ++j) {
            const vial_rt_error_t* g = &in->errors[j];
            const bool place = g->span.beg == all[i].span.beg && g->span.end == all[i].span.end;
            // A note once per place and code, the earliest kept: as one thread meets them
            seen = place && (all[i].note ? (g->note && !memcmp(g->code, all[i].code, 5)) : !strcmp(g->message, all[i].message));
        }
        if (!seen) md_array_push(in->errors, all[i], in->alloc);
    }
    // Only what failed fails the run
    for (size_t i = 0; i < md_array_size(in->errors); ++i) {
        if (in->errors[i].note) continue;
        in->failed = true;
        in->error = in->errors[i];
        break;
    }
}

// A size in the units W0404 says it in, of 1024: 22.7 kB, 7.0 GB
static void bytes_text(char* buf, size_t cap, uint64_t n) {
    static const char* unit[] = {"bytes", "kB", "MB", "GB", "TB"};
    double x = (double)n;
    int u = 0;
    while (x >= 1024.0 && u < 4) { x /= 1024.0; ++u; }
    if (u == 0) snprintf(buf, cap, "%llu bytes", (unsigned long long)n);
    else snprintf(buf, cap, "%.1f %s", x, unit[u]);
}

bool vial_interp_run(vial_interp_t* in, int64_t num_frames) {
    const vial_ir_t* ir = in->ir;
    classify(in);
    in->num_frames = num_frames;
    in->times = md_alloc(in->alloc, (num_frames ? num_frames : 1) * sizeof(double));
    in->sweep = 0;
    bool ok = vial_interp_static(in);
    // Which per-frame values are kept: outputs, and those read across sweeps or as series
    const size_t nv = md_array_size(ir->values);
    uint8_t* keep = md_alloc(in->alloc, nv ? nv : 1);
    memset(keep, 0, nv);
    uint8_t max_sweep = 0;
    const vial_ir_region_t* top = &ir->regions[ir->funcs[0].body];
    for (size_t i = 0; i < md_array_size(top->ops); ++i) {
        const uint32_t opi = top->ops[i];
        const vial_ir_op_t* op = &ir->ops[opi];
        if (!op->num_results || !in->live[opi]) continue;
        if (in->op_sweep[opi] > max_sweep) max_sweep = in->op_sweep[opi];
        if (in->op_class[opi] == VIAL_OP_PER_FRAME && needs_series(in, op->result)) keep[op->result] = 1;
        for (uint32_t k = 0; k < op->num_args; ++k) {
            const vial_ssa_t a = ir->args[op->arg_beg + k];
            if (!a || ir->values[a].op == VIAL_IR_NO_OP) continue;
            const uint32_t src = ir->values[a].op;
            if (in->op_class[src] != VIAL_OP_PER_FRAME) continue;
            if (in->op_class[opi] == VIAL_OP_ONCE || in->op_sweep[opi] > in->op_sweep[src]) keep[a] = 1;
        }
    }
    md_array_resize(in->series, nv, in->alloc);
    memset(in->series, 0, nv * sizeof(*in->series));
    free_series_pairs(in);
    // What the series would take, of the values whose shape is known: past the budget, the largest are not kept
    {
        const size_t budget = in->series_budget ? in->series_budget : VIAL_SERIES_BUDGET;
        uint64_t* bytes = md_alloc(in->alloc, (nv ? nv : 1) * sizeof(uint64_t));
        uint64_t total = 0;
        for (size_t v = 0; v < nv; ++v) {
            bytes[v] = 0;
            if (!keep[v]) continue;
            const vial_type_t* t = &ir->values[v].type;
            const bool pairs = t->dtype == VIAL_DT_BOOL && t->ndim == 2 && t->dims[0].kind == VIAL_EXT_STATIC && t->dims[1].kind == VIAL_EXT_STATIC;
            if (pairs || t->dtype == VIAL_DT_SET || t->dtype == VIAL_DT_TUPLE) continue;
            uint64_t n = 1;
            bool known = true;
            for (uint8_t d = 0; d < t->ndim; ++d) { known = known && t->dims[d].kind == VIAL_EXT_STATIC; n *= t->dims[d].n; }
            if (!known) continue;
            bytes[v] = n * vial_dtype_size(t->dtype) * (uint64_t)(num_frames > 0 ? num_frames : 0);
            total += bytes[v];
        }
        while (total > budget) {
            size_t big = 0;
            for (size_t v = 1; v < nv; ++v) if (bytes[v] > bytes[big]) big = v;
            if (!bytes[big]) break;
            const uint32_t bop = ir->values[big].op;
            vial_kctx_t k = {.in = in, .op = bop != VIAL_IR_NO_OP ? &ir->ops[bop] : NULL, .map_index = -1};
            char have[32], keeps[32];
            bytes_text(have, sizeof(have), bytes[big]);
            bytes_text(keeps, sizeof(keeps), budget);
            vial_rt_fail(&k, "R0106", "%s over %lld frames, kept for what reads it over them: more than the %s the evaluation keeps; "
                                      "reduce it per frame first", have, (long long)num_frames, keeps);
            total -= bytes[big];
            bytes[big] = 0;
            keep[big] = 0;
        }
    }
    for (size_t v = 0; v < nv; ++v) {
        if (!keep[v]) continue;
        // A matrix of truths of known shape: the frames each entry is true in
        const vial_type_t* t = &ir->values[v].type;
        if (t->dtype == VIAL_DT_BOOL && t->ndim == 2 && t->dims[0].kind == VIAL_EXT_STATIC && t->dims[1].kind == VIAL_EXT_STATIC && num_frames > 0) {
            md_pair_frames_t* pf = md_pair_frames_create(t->dims[0].n, t->dims[1].n, (uint32_t)num_frames, md_get_heap_allocator());
            if (pf) {
                if (!in->series_pairs) {
                    md_array_resize(in->series_pairs, nv, md_get_heap_allocator());
                    memset(in->series_pairs, 0, nv * sizeof(*in->series_pairs));
                    in->series_pairs_owned = true;
                }
                in->series_pairs[v] = pf;
                continue;
            }
        }
        in->series[v] = md_alloc(in->alloc, (num_frames ? num_frames : 1) * sizeof(vial_val_t));
        memset(in->series[v], 0, (num_frames ? num_frames : 1) * sizeof(vial_val_t));
    }
    // What accumulated ops add to, made per run, and the room for the rdfs' counts per frame handed out again
    free_accums(in);
    in->frame_kept = 0;
    md_array_resize(in->accums, md_array_size(ir->ops), in->alloc);
    memset(in->accums, 0, md_array_size(ir->ops) * sizeof(*in->accums));
    // The sweeps with per-frame ops, and those of them with a fold, whose frames go in order
    uint8_t has_frames[256] = {0}, has_fold[256] = {0};
    for (size_t i = 0; i < md_array_size(top->ops); ++i) {
        const uint32_t opi = top->ops[i];
        if (!in->live[opi] || (in->op_class[opi] != VIAL_OP_PER_FRAME && in->op_class[opi] != VIAL_OP_ACCUM)) continue;
        has_frames[in->op_sweep[opi]] = 1;
        if (ir->ops[opi].kind == VIAL_IR_FOLD && !(ir->ops[opi].sub & VIAL_FOLD_AXIS)) has_fold[in->op_sweep[opi]] = 1;
    }
    int64_t sweeps_with_frames = 0;
    for (uint32_t sweep = 1; sweep <= max_sweep; ++sweep) sweeps_with_frames += has_frames[sweep];
    in->frames_done = 0;
    in->frames_total = (uint64_t)(sweeps_with_frames * num_frames);
    in->interrupted = false;
    bool stopped = false;
    bool executor_stopped = false;
    for (uint32_t sweep = 1; sweep <= max_sweep && !stopped; ++sweep) {
        in->sweep = (uint8_t)sweep;
        if (has_frames[sweep] && num_frames > 0 && !begin_accums(in, (uint8_t)sweep)) ok = false;
        if (has_frames[sweep] && num_frames > 0) {
            if (in->num_workers && in->executor && !has_fold[sweep]) {
                for (size_t w = 0; w < in->num_workers; ++w) worker_sync(&in->workers[w], in);
                // Chunks of a few frames: enough of them that the workers finish together
                const int64_t chunk = MD_MAX((int64_t)1, num_frames / (int64_t)(in->num_workers * 8));
                sweep_job_t job = {.main = in, .sweep = (uint8_t)sweep, .num_frames = num_frames, .chunk = chunk};
                // Not every chunk run (the executor's work was cancelled): stopped, as when interrupted
                const bool all = md_parallel_for(in->executor, (uint32_t)((num_frames + chunk - 1) / chunk), 1, sweep_chunk, &job);
                if (md_atomic_load64(&job.failed)) ok = false;
                if (md_atomic_load64(&job.stop)) stopped = true;
                if (!all) { ok = false; stopped = true; executor_stopped = true; }
            } else {
                for (int64_t f = 0; f < num_frames; ++f) {
                    const int r = run_frame(in, in, (uint8_t)sweep, f);
                    if (r != FRAME_OK) ok = false;
                    if (r == FRAME_STOP) { stopped = true; break; }
                }
            }
        }
        if (stopped) break;
        // After the sweep: its accumulated ops, then the once ops it completes, in program order
        in->frame = NULL;
        in->err_seq = 0;
        end_accums(in, (uint8_t)sweep);
        for (size_t i = 0; i < md_array_size(top->ops); ++i) {
            const uint32_t opi = top->ops[i];
            const vial_ir_op_t* op = &ir->ops[opi];
            if (!op->num_results || !in->live[opi] || in->op_class[opi] != VIAL_OP_ONCE || in->op_sweep[opi] != sweep) continue;
            // A frame reduction of a matrix of truths kept as pairs: counted from them
            if (pairs_reduce(in, opi, NULL, in->alloc, &in->vals[op->result])) {
                in->state[op->result] = 3;
                continue;
            }
            vial_ssa_t replaced[64];
            vial_val_t old[64];
            uint32_t nr = 0;
            bool ready = true;
            for (uint32_t k = 0; k < op->num_args && ready; ++k) {
                const vial_ssa_t a = ir->args[op->arg_beg + k];
                if (!a || ir->values[a].op == VIAL_IR_NO_OP) continue;
                const uint32_t src = ir->values[a].op;
                if (in->op_class[src] == VIAL_OP_PER_FRAME) {
                    vial_val_t st;
                    if (!stacked(in, a, &st)) { ready = false; break; }
                    if (nr < 64) { replaced[nr] = a; old[nr++] = in->vals[a]; }
                    in->vals[a] = st;
                    in->state[a] = 1;
                } else if (!in->state[a]) {
                    ready = false;
                }
            }
            bool done = false;
            if (ready) done = eval_op_pub(in, opi, in->alloc);
            for (uint32_t q = 0; q < nr; ++q) in->vals[replaced[q]] = old[q];
            if (!done) { ok = false; continue; }
            in->state[op->result] = 3;
        }
    }
    in->frame = NULL;
    if (in->load_release) in->load_release(in->load_user);
    merge_errors(in);
    if (stopped && (executor_stopped || (in->stop && md_atomic_load64(in->stop)))) { in->interrupted = true; return false; }
    return ok && !stopped;
}

// ### OVER CHOSEN FRAMES ###
// A value over the trajectory computed again over some frames: its op run on the per-frame series the run kept, cut
// to those frames, in an interpreter of its own, so the evaluation's values are not touched

static bool once_subset(const vial_interp_t* in, vial_interp_t* child, uint32_t opi, const uint8_t* mask, md_allocator_i* alloc) {
    const vial_ir_t* ir = in->ir;
    const vial_ir_op_t* op = &ir->ops[opi];
    if (op->kind == VIAL_IR_ELEM) {
        // An element of a tuple a once op gives
        const vial_ssa_t t = op->num_args ? ir->args[op->arg_beg] : 0;
        const uint32_t src = t ? ir->values[t].op : VIAL_IR_NO_OP;
        if (src == VIAL_IR_NO_OP || !once_subset(in, child, src, mask, alloc)) return false;
        const vial_val_t* tv = &child->vals[t];
        if (tv->dtype != VIAL_DT_TUPLE || op->aux >= tv->num_elems) return false;
        child->vals[op->result] = tv->elems[op->aux];
        child->state[op->result] = 1;
        return true;
    }
    if (!in->op_class || in->op_class[opi] != VIAL_OP_ONCE) return false;
    if (pairs_reduce(in, opi, mask, alloc, &child->vals[op->result])) {
        child->state[op->result] = 1;
        return true;
    }
    const int64_t nf = in->num_frames;
    bool reads_series = false;
    for (uint32_t k = 0; k < op->num_args; ++k) {
        const vial_ssa_t a = ir->args[op->arg_beg + k];
        if (!a) continue;
        const uint32_t src = ir->values[a].op;
        if (src != VIAL_IR_NO_OP && in->op_class[src] == VIAL_OP_PER_FRAME) {
            vial_val_t pv;
            if (pairs_stacked(in, a, mask, true, alloc, &pv)) {
                child->vals[a] = pv;
                child->state[a] = 1;
                reads_series = true;
                continue;
            }
            const vial_val_t* s = in->series ? in->series[a] : NULL;
            if (!s) return false;
            // The kept frames that are chosen, stacked as the run stacks a whole series
            int64_t first = -1, count = 0;
            for (int64_t f = 0; f < nf; ++f) if (mask[f] && (s[f].dtype || s[f].ndim)) { if (first < 0) first = f; count++; }
            if (!count) return false;
            const vial_val_t* proto = &s[first];
            vial_val_t o = {.dtype = proto->dtype, .ndim = proto->ndim + 1, .flags = VIAL_VAL_FRAMES};
            o.dims[0] = (uint32_t)count;
            memcpy(o.dims + 1, proto->dims, proto->ndim * sizeof(uint32_t));
            const size_t inner = vial_val_count(proto), es = vial_dtype_size(proto->dtype);
            const vial_val_t made = vial_val_make(o.dtype, o.ndim, o.dims, alloc);
            o.data = made.data;
            int64_t w = 0;
            for (int64_t f = 0; f < nf; ++f) {
                if (!mask[f] || !(s[f].dtype || s[f].ndim)) continue;
                const vial_val_t* v = &s[f];
                if (vial_val_count(v) != inner || v->dtype != proto->dtype) {
                    for (size_t q = 0; q < inner; ++q) vial_val_set_missing(&o, (size_t)w * inner + q, alloc);
                } else {
                    if (es && v->data) memcpy((uint8_t*)o.data + (size_t)w * inner * es, v->data, inner * es);
                    for (size_t q = 0; q < inner; ++q) if (vial_val_is_missing(v, q)) vial_val_set_missing(&o, (size_t)w * inner + q, alloc);
                }
                w++;
            }
            child->vals[a] = o;
            child->state[a] = 1;
            reads_series = true;
        } else if (!child->state[a]) {
            return false;
        }
    }
    return reads_series && eval_op_pub(child, opi, alloc);
}

bool vial_interp_over_frames(const vial_interp_t* in, vial_ssa_t v, const uint8_t* mask, vial_val_t* out, md_allocator_i* alloc) {
    const vial_ir_t* ir = in->ir;
    if (!v || v >= md_array_size(ir->values) || ir->values[v].op == VIAL_IR_NO_OP) return false;
    vial_interp_t child;
    if (!vial_interp_init(&child, ir, in->sys, in->msys, md_get_heap_allocator())) return false;
    child.run = in->run;
    // What the run computed that is not per frame: static values, and once values of earlier sweeps
    const size_t nv = md_array_size(in->state);
    for (size_t i = 0; i < nv; ++i) if (in->state[i] >= 2) { child.vals[i] = in->vals[i]; child.state[i] = in->state[i]; }
    child.op_class = in->op_class;
    child.op_sweep = in->op_sweep;
    child.num_frames = in->num_frames;
    child.max_elements = in->max_elements;
    const bool ok = once_subset(in, &child, ir->values[v].op, mask, alloc);
    if (ok && child.state[v]) *out = vial_val_copy(&child.vals[v], alloc);
    const bool got = ok && child.state[v];
    child.op_class = NULL;
    child.op_sweep = NULL;
    vial_interp_free(&child);
    return got;
}

// ### ACCUMULATED OPS OVER CHOSEN FRAMES ###
// What an accumulated op keeps of each frame is at most its counts (accum.h), so one over other frames reads them again:
// what its arguments need is computed for each in an interpreter of its own, from what the run computed that is not
// per frame, and added to a sum set up as the run's is, with the same grid, reference or bins

const vial_accum_t* vial_interp_accum(const vial_interp_t* in, vial_ssa_t v) {
    if (!in || !v || v >= md_array_size(in->ir->values)) return NULL;
    const uint32_t op = in->ir->values[v].op;
    return op != VIAL_IR_NO_OP && op < md_array_size(in->accums) ? in->accums[op] : NULL;
}

const vial_volume_t* vial_interp_volume(const vial_interp_t* in, vial_ssa_t v) {
    return vial_accum_volume(vial_interp_accum(in, v));
}

vial_volume_t* vial_interp_volume_rw(vial_interp_t* in, vial_ssa_t v) {
    return (vial_volume_t*)vial_accum_volume(vial_interp_accum(in, v));
}

bool vial_interp_accum_over(const vial_interp_t* in, vial_ssa_t v, const uint8_t* mask, bool (*load)(void* user, int64_t index, vial_frame_t* out),
                            void* load_user, vial_val_t* out, md_allocator_i* alloc) {
    const vial_accum_t* run_acc = vial_interp_accum(in, v);
    if (!run_acc || !load || !mask) return false;
    const vial_ir_t* ir = in->ir;
    const uint32_t opi = ir->values[v].op;
    const vial_ir_op_t* op = &ir->ops[opi];
    if (op->num_args > 16) return false;
    vial_interp_t child;
    if (!vial_interp_init(&child, ir, in->sys, in->msys, md_get_heap_allocator())) return false;
    child.run = in->run;
    const size_t nv = md_array_size(in->state);
    for (size_t i = 0; i < nv; ++i) if (in->state[i] >= 2) { child.vals[i] = in->vals[i]; child.state[i] = in->state[i]; }
    child.max_elements = in->max_elements;
    child.num_frames = in->num_frames;
    child.load_frame = load;
    child.load_user = load_user;
    // Only what its arguments need, frame by frame
    vial_ssa_t roots[16];
    uint32_t nr = 0;
    for (uint32_t k = 0; k < op->num_args; ++k) if (ir->args[op->arg_beg + k]) roots[nr++] = ir->args[op->arg_beg + k];
    vial_interp_only(&child, roots, nr);
    vial_accum_t acc;
    bool ok = vial_accum_like(&acc, run_acc, child.alloc);
    for (int64_t f = 0; ok && f < in->num_frames; ++f) {
        if (!mask[f]) continue;
        // Stopped as the evaluation is (md_vial_eval_interrupt): what it has is not the value asked for
        if (in->stop && md_atomic_load64(in->stop)) { ok = false; break; }
        vial_frame_t fr;
        if (!load(load_user, f, &fr)) { ok = false; break; }
        // A frame where an argument fails is left out, as the run leaves it out
        if (!vial_interp_frame(&child, &fr)) continue;
        child.frame = &fr;
        const vial_val_t* av[16] = {0};
        accum_args(&child, op, av, 16);
        vial_kctx_t k = {.in = &child, .op = op, .type = &ir->values[op->result].type, .alloc = child.temp, .map_index = -1};
        bool ready = true;
        for (uint32_t q = 0; q < op->num_args; ++q) if (ir->args[op->arg_beg + q] && !av[q]) ready = false;
        if (ready) vial_accum_add(&k, &acc, av, op->num_args ? ir->names + op->arg_beg : NULL, op->num_args);
        child.frame = NULL;
    }
    if (ok) {
        vial_kctx_t k = {.in = &child, .op = op, .type = &ir->values[op->result].type, .alloc = alloc, .map_index = -1};
        vial_val_t made;
        ok = vial_accum_end(&k, &acc, &made);
        if (ok) *out = vial_val_copy(&made, alloc);
    }
    vial_accum_free(&acc);
    vial_interp_free(&child);
    return ok;
}
