// The checker, step 7: comprehensions and loops.
//
// A comprehension iterates over an array (its first dimension), a set (its particles, one at a time), range() or
// zip(). Its result has the iterable's extent, with its description, so `[mean(rmsf[r]) for r in residues]` is labelled
// by residue; an `if` gives a new extent. When the iterable's value is known and the element is a set, the
// comprehension is evaluated when compiling, element by element: `[particle(r, name='CA') for r in res_a]` is known to
// hold one particle per set, so it is points.

#include "infer_internal.h"
#include "ir.h"

#include <core/md_common.h>
#include <core/md_array.h>

#include <stdio.h>
#include <string.h>

typedef vial_type_t T;

static T err(void) { return vial_type_error(); }

#define MAX_EVALUATED 4096      // elements a comprehension is evaluated for when compiling

// What iterating gives: the element's type, the extent, and per element its value when known
typedef struct iter_t {
    T               elem;
    vial_extent_t   extent;
    uint8_t         stage;
    // Known values: sets (an array's sets, or a set's particles), or ints from range()
    const vial_sets_t* sets;
    bool            particles;  // sets is one set, iterated particle by particle
    bool            ints;
    int64_t         lo, step;
    uint32_t        count;      // when known
    bool            known;
    // zip(): the parts, each iterated on its own, and the nodes they are written as
    struct iter_t*  parts;      // md_array
    vial_node_id*   part_nodes; // md_array
} iter_t;

static bool callee_is(infer_t* x, vial_node_id node, const char* name) {
    if (!node || vx_kind(x, node) != VIAL_N_CALL) return false;
    const vial_node_id c = vx_child(x, node, 0);
    if (!c || vx_kind(x, c) != VIAL_N_NAME) return false;
    const vial_symbol_t* s = vial_names_symbol(x->n, c);
    return s && s->kind == VIAL_SYM_BUILTIN && s->builtin && strcmp(s->builtin->name, name) == 0;
}

static bool int_value(infer_t* x, vial_node_id n, int64_t* out) {
    const vial_value_t v = vx_value_of(x, n);
    if (v.kind != VIAL_VAL_INT) return false;
    *out = v.i;
    return true;
}

static bool iterate(infer_t* x, vial_node_id it, iter_t* out);

// range(n), range(a, b), range(a, b, step): ints, their count known when the bounds are
static bool iterate_range(infer_t* x, vial_node_id call, iter_t* out) {
    vial_node_id a[3] = {0};
    uint32_t n = 0;
    bool ok = true;
    for (uint32_t i = 1; i < vx_num_children(x, call); ++i) {
        const vial_node_id c = vx_child(x, call, i);
        if (!c) continue;
        if (vx_kind(x, c) == VIAL_N_KWARG || n == 3) {
            vx_diag_fix(x, "E0204", c, NULL, "`range` takes 1 to 3 ints");
            ok = false;
            continue;
        }
        a[n++] = c;
        const T t = vx_infer(x, c);
        if (vial_type_is_error(&t)) { ok = false; continue; }
        if (t.dtype != VIAL_DT_INT || t.ndim) { vx_diag_fix(x, "E0313", c, NULL, "`range` takes ints; this is %s", vx_tstr(&t)); ok = false; }
        if (t.stage > out->stage) out->stage = t.stage;
    }
    if (!ok) return false;
    if (n == 0) { vx_diag_fix(x, "E0204", call, NULL, "`range` takes 1 to 3 ints"); return false; }
    out->elem = vial_type_scalar(VIAL_DT_INT);
    out->elem.stage = out->stage;
    int64_t lo = 0, hi = 0, step = 1;
    const bool known = (n == 1 ? int_value(x, a[0], &hi) : int_value(x, a[0], &lo) && int_value(x, a[1], &hi)) &&
                       (n < 3 || int_value(x, a[2], &step)) && step != 0;
    if (known && out->stage == VIAL_STAGE_STATIC) {
        int64_t c = step > 0 ? (hi - lo + step - 1) / step : (lo - hi - step - 1) / (-step);
        if (c < 0) c = 0;
        out->extent = vial_extent_static((uint32_t)c);
        out->ints = true; out->lo = lo; out->step = step; out->count = (uint32_t)c; out->known = true;
    } else {
        out->extent = (vial_extent_t){.kind = out->stage == VIAL_STAGE_STATIC ? VIAL_EXT_UNKNOWN : VIAL_EXT_DYNAMIC, .id = (uint32_t)call};
    }
    return true;
}

// zip(a, b, ...): a tuple of their elements, which pair in order, so their extents must match
static bool iterate_zip(infer_t* x, vial_node_id call, iter_t* out) {
    uint32_t n = 0;
    T* elems = NULL;
    bool ok = true;
    for (uint32_t i = 1; i < vx_num_children(x, call); ++i) {
        const vial_node_id c = vx_child(x, call, i);
        if (!c) continue;
        if (vx_kind(x, c) == VIAL_N_KWARG) { vx_diag_fix(x, "E0202", c, NULL, "`zip` takes no keywords"); ok = false; continue; }
        iter_t one = {0};
        if (!iterate(x, c, &one)) { ok = false; continue; }
        if (n == 0) {
            out->extent = one.extent;
        } else {
            vial_extent_t e;
            if (!vx_extent_join(out->extent, one.extent, &e) || (out->extent.kind == VIAL_EXT_STATIC && one.extent.kind == VIAL_EXT_STATIC &&
                out->extent.n != one.extent.n)) {
                vx_diag_fix(x, "E0301", c, NULL, "`zip` pairs elements in order, and these have %u and %u", out->extent.n, one.extent.n);
                ok = false;
                continue;
            }
            out->extent = e;
        }
        if (one.stage > out->stage) out->stage = one.stage;
        md_array_push(elems, one.elem, x->alloc);
        md_array_push(out->parts, one, x->alloc);
        md_array_push(out->part_nodes, c, x->alloc);
        n += 1;
    }
    if (!ok) return false;
    if (n < 2) { vx_diag_fix(x, "E0204", call, NULL, "`zip` pairs two or more arrays"); return false; }
    out->elem = vial_type_scalar(VIAL_DT_TUPLE);
    out->elem.elems = elems;
    out->elem.num_elems = n;
    // Known as a whole when every part is, and as many times as the shortest
    out->known = true;
    out->count = UINT32_MAX;
    for (size_t i = 0; i < md_array_size(out->parts); ++i) {
        if (!out->parts[i].known) out->known = false;
        else if (out->parts[i].count < out->count) out->count = out->parts[i].count;
    }
    if (!out->known) out->count = 0;
    return true;
}

static bool iterate(infer_t* x, vial_node_id it, iter_t* out) {
    memset(out, 0, sizeof(*out));
    if (callee_is(x, it, "range")) return iterate_range(x, it, out);
    if (callee_is(x, it, "zip")) return iterate_zip(x, it, out);
    const T a = vx_infer(x, it);
    if (vial_type_is_error(&a)) return false;
    out->stage = a.stage;
    const vial_value_t v = vx_value_of(x, it);
    if (a.dtype == VIAL_DT_SET && a.ndim == 0) {
        // A set's particles, one at a time
        out->elem = vial_type_scalar(VIAL_DT_SET);
        out->elem.flags |= VIAL_TYPE_ONE_PARTICLE;
        out->elem.stage = a.stage;
        if (v.kind == VIAL_VAL_SETS && a.stage == VIAL_STAGE_STATIC) {
            out->count = vial_sets_size(v.sets, 0);
            out->extent = vial_extent_static(out->count);
            out->extent.desc = vx_desc(x, VIAL_LEVEL_PARTICLE, v.sets);
            out->sets = v.sets; out->particles = true; out->known = true;
        } else {
            out->extent = (vial_extent_t){.kind = a.stage == VIAL_STAGE_STATIC ? VIAL_EXT_UNKNOWN : VIAL_EXT_DYNAMIC, .id = a.ident ? a.ident : (uint32_t)it};
        }
        return true;
    }
    if (a.ndim >= 1 && a.dtype != VIAL_DT_TUPLE && a.dtype != VIAL_DT_DEF) {
        out->elem = a;
        out->elem.ndim -= 1;
        memmove(out->elem.dims, a.dims + 1, out->elem.ndim * sizeof(a.dims[0]));
        if (a.dtype == VIAL_DT_SET) {
            out->elem.flags &= ~VIAL_TYPE_EMPTY;
        }
        out->extent = a.dims[0];
        if (a.dtype == VIAL_DT_SET && a.ndim == 1 && v.kind == VIAL_VAL_SETS && a.stage == VIAL_STAGE_STATIC && !v.sets->single) {
            out->sets = v.sets; out->count = v.sets->count; out->known = true;
        } else if (a.dims[0].kind == VIAL_EXT_STATIC) {
            out->count = a.dims[0].n; out->known = true;    // how many, though not which values: elements by position
        }
        return true;
    }
    vx_diag_fix(x, "E0313", it, NULL, "a comprehension iterates over an array, a set, range() or zip(); this is %s", vx_tstr(&a));
    return false;
}

// Binds a comprehension's or loop's target in the frame
static bool bind(infer_t* x, vial_node_id target, const T* t, const vial_value_t* v) {
    if (!target) return false;
    const vial_node_kind_t k = vx_kind(x, target);
    if (k == VIAL_N_NAME) {
        x->out->types[(target) - x->out->base] = *t;
        x->out->typed[(target) - x->out->base] = 1;
        x->out->values[(target) - x->out->base] = v ? *v : (vial_value_t){0};
        const uint32_t sym = x->n->ref[target];
        const vial_value_t none = {0};
        if (sym) vx_frame_set(x, sym, t, v ? v : &none, 0);
        return true;
    }
    if (k == VIAL_N_TUPLE || k == VIAL_N_LIST) {
        const uint32_t n = vx_num_children(x, target);
        if (t->dtype != VIAL_DT_TUPLE || t->num_elems != n) {
            vx_diag_fix(x, "E0319", target, NULL, "%u names, and %s does not unpack into %u", n, vx_tstr(t), n);
            return false;
        }
        bool ok = true;
        for (uint32_t i = 0; i < n; ++i) ok = bind(x, vx_child(x, target, i), &t->elems[i], NULL) && ok;
        return ok;
    }
    return false;
}

// Every node of a subtree, to check it again for another element
static void subtree(infer_t* x, vial_node_id root, vial_node_id** out) {
    vial_node_id* stack = NULL;
    md_array_push(stack, root, x->alloc);
    while (md_array_size(stack)) {
        const vial_node_id n = *md_array_last(stack);
        md_array_pop(stack);
        md_array_push(*out, n, x->alloc);
        for (uint32_t i = 0; i < vx_num_children(x, n); ++i) {
            const vial_node_id c = vx_child(x, n, i);
            if (c) md_array_push(stack, c, x->alloc);
        }
    }
}

static vx_frame_t child_frame(const infer_t* x, vial_node_id at) {
    vx_frame_t f = {.parent = x->frame, .t = x->t, .def = at, .depth = x->frame ? x->frame->depth : 0};
    f.prelude = x->frame && x->frame->prelude;
    f.site = x->frame ? x->frame->site : 0;
    f.syms.allocator = x->alloc;
    return f;
}

T vx_listcomp(infer_t* x, vial_node_id id) {
    const uint32_t nc = vx_num_children(x, id);
    const vial_node_id elem = nc ? vx_child(x, id, 0) : 0;
    if (!elem) return err();
    // The scope of the comprehension and the inference within it, in the compile's arena rather than on the stack: a
    // comprehension nests in another up to VIAL_MAX_NESTING deep, and the two are 1.7 KB a level
    vx_frame_t* f = md_alloc(x->alloc, sizeof(vx_frame_t));
    *f = child_frame(x, id);
    infer_t* y = md_alloc(x->alloc, sizeof(infer_t));
    *y = *x;
    y->frame = f;

    T dims = vial_type_scalar(VIAL_DT_INT);
    uint8_t stage = VIAL_STAGE_STATIC;
    iter_t first = {0};
    uint32_t num_for = 0;
    bool filtered = false, ok = true;
    // Lowering: one for is a map; its filters, an and of the conditions it keeps
    vx_comp_t comp = {0};
    vial_ssa_t keep = 0;
    uint32_t fors = 0;
    for (uint32_t i = 1; i < nc; ++i) fors += vx_child(x, id, i) && vx_kind(x, vx_child(x, id, i)) == VIAL_N_COMP_FOR;
    if (x->ir && fors != 1) { vx_lower_fail(x, id, "a comprehension with several fors"); y->ir = NULL; }
    for (uint32_t i = 1; i < nc; ++i) {
        const vial_node_id cf = vx_child(x, id, i);
        if (!cf || vx_kind(x, cf) != VIAL_N_COMP_FOR) continue;
        const vial_node_id target = vx_child(x, cf, 0), it = vx_child(x, cf, 1);
        iter_t r;
        if (!it || !iterate(y, it, &r)) { ok = false; continue; }
        if (num_for == 0) first = r;
        num_for += 1;
        if (r.stage > stage) stage = r.stage;
        if (!bind(y, target, &r.elem, NULL)) ok = false;
        if (y->ir && ok && !vx_comp_begin(y, it, target, &r.elem, &comp)) { vx_lower_fail(x, id, "a comprehension over this iterable"); y->ir = NULL; }
        // A nested for runs inside the one before: the extents multiply
        if (dims.ndim == 0) vial_type_push_dim(&dims, r.extent);
        else if (dims.dims[0].kind == VIAL_EXT_STATIC && r.extent.kind == VIAL_EXT_STATIC) { dims.dims[0].n *= r.extent.n; dims.dims[0].desc = 0; }
        else dims.dims[0] = (vial_extent_t){.kind = stage == VIAL_STAGE_STATIC ? VIAL_EXT_UNKNOWN : VIAL_EXT_DYNAMIC, .id = (uint32_t)id};
        for (uint32_t k = 2; k < vx_num_children(x, cf); ++k) {
            const vial_node_id c = vx_child(x, cf, k);
            if (!c) continue;
            const T ct = vx_infer(y, c);
            if (vial_type_is_error(&ct)) { ok = false; continue; }
            if (ct.dtype != VIAL_DT_BOOL || ct.ndim) {
                vx_diag_fix(y, "E0303", c, NULL, "a comprehension's if needs one bool; this is `%s`", vx_tstr(&ct));
                ok = false;
                continue;
            }
            if (ct.stage > stage) stage = ct.stage;
            filtered = true;
            if (y->ir && comp.ok) {
                const vial_ssa_t kv = vx_ssa(y, c);
                keep = keep && kv ? vial_ir_op1(y->ir, VIAL_IR_LOGIC, VIAL_KW_AND, 0, (vial_ssa_t[]){keep, kv}, 2, &ct, vx_span(y, c)) : kv;
            }
        }
    }
    if (!ok || num_for == 0) {
        vx_infer(y, elem);
        if (comp.ok) vx_comp_end(y, id, &comp, 0, 0, NULL);
        return err();
    }
    if (filtered) dims.dims[0] = (vial_extent_t){.kind = stage == VIAL_STAGE_STATIC ? VIAL_EXT_UNKNOWN : VIAL_EXT_DYNAMIC, .id = (uint32_t)id};

    const T e = vx_infer(y, elem);
    const vial_ssa_t ev = y->ir && comp.ok ? vx_ssa(y, elem) : 0;
    if (vial_type_is_error(&e) || e.dtype == VIAL_DT_TUPLE || e.dtype == VIAL_DT_DEF || e.dtype == VIAL_DT_NONE || e.dtype == VIAL_DT_RANGE) {
        if (comp.ok) vx_comp_end(y, id, &comp, 0, 0, NULL);
        if (vial_type_is_error(&e)) return err();
        vx_diag_fix(x, "E0319", elem, NULL, "a list holds numbers, strings, sets or drawings; this holds %s", vx_tstr(&e));
        return err();
    }
    T t = e;
    t.ndim = 0;
    vial_type_push_dim(&t, dims.dims[0]);
    for (uint8_t k = 0; k < e.ndim; ++k) {
        if (!vial_type_push_dim(&t, e.dims[k])) {
            vx_diag_fix(x, "E0308", id, NULL, "the result would have 7 dimensions; the limit is 6");
            if (comp.ok) vx_comp_end(y, id, &comp, 0, 0, NULL);
            return err();
        }
    }
    T o = t;
    vx_join_stage(&t, &o, &(T){.stage = stage});
    t.flags &= ~(VIAL_TYPE_ONE_PARTICLE | VIAL_TYPE_EMPTY);
    if (e.dtype == VIAL_DT_SET && (e.flags & VIAL_TYPE_ONE_PARTICLE)) t.flags |= VIAL_TYPE_ONE_PARTICLE;
    if (comp.ok) {
        if (!ev) vx_lower_fail(y, elem, "a comprehension's element");
        vx_comp_end(y, id, &comp, ev, keep, &t);
    }
    y->ir = NULL;    // what follows checks elements one by one: the map above is their IR

    // Evaluated element by element, when everything about it is known: an array of sets
    if (num_for == 1 && !filtered && first.known && first.sets && first.count <= MAX_EVALUATED && e.dtype == VIAL_DT_SET && e.ndim == 0 &&
        e.stage == VIAL_STAGE_STATIC && t.stage == VIAL_STAGE_STATIC) {
        const vial_node_id cf = vx_child(x, id, 1);
        const vial_node_id target = vx_child(x, cf, 0);
        vial_node_id* nodes = NULL;
        subtree(y, elem, &nodes);
        uint32_t* offset = md_alloc(x->alloc, (first.count + 1) * sizeof(uint32_t));
        uint32_t* idx = NULL;
        offset[0] = 0;
        bool all_one = first.count > 0, known = true;
        for (uint32_t k = 0; k < first.count && known; ++k) {
            const vial_sets_t* one;
            if (first.particles) one = vial_sets_one(vial_sets_items(first.sets, 0) + k, 1, x->alloc);
            else one = vial_sets_pick(first.sets, &k, 1, x->alloc), ((vial_sets_t*)one)->single = true;
            const vial_value_t v = {.kind = VIAL_VAL_SETS, .sets = one};
            T et = first.elem;
            et.flags &= ~(VIAL_TYPE_ONE_PARTICLE | VIAL_TYPE_EMPTY);
            if (vial_sets_size(one, 0) == 1) et.flags |= VIAL_TYPE_ONE_PARTICLE;
            if (vx_kind(y, target) != VIAL_N_NAME) { known = false; break; }
            bind(y, target, &et, &v);
            for (size_t q = 0; q < md_array_size(nodes); ++q) y->out->typed[nodes[q] - y->out->base] = 0;
            vx_infer(y, elem);
            const vial_value_t r = vx_value_of(y, elem);
            if (r.kind != VIAL_VAL_SETS || !r.sets->single) { known = false; break; }
            const uint32_t sz = vial_sets_size(r.sets, 0);
            all_one = all_one && sz == 1;
            md_array_push_array(idx, vial_sets_items(r.sets, 0), sz, x->alloc);
            offset[k + 1] = (uint32_t)md_array_size(idx);
        }
        if (known) {
            vial_sets_t* s = md_alloc(x->alloc, sizeof(vial_sets_t));
            memset(s, 0, sizeof(*s));
            s->count = first.count;
            s->offset = offset;
            s->idx = idx ? idx : md_alloc(x->alloc, sizeof(uint32_t));
            // The units the iterable's sets are, when it has them: [particle(r, name='CA') for r in res_a] runs over res_a's residues
            if (!first.particles && first.sets->unit) { s->level = first.sets->level; s->unit = first.sets->unit; }
            vx_set_value(x, id, (vial_value_t){.kind = VIAL_VAL_SETS, .sets = s});
            if (all_one) t.flags |= VIAL_TYPE_ONE_PARTICLE;
        }
        // The element's nodes keep the types of one element; the target, the element type
        bind(y, target, &first.elem, NULL);
    }
    return t;
}

#define VX_UNROLL_MAX 4096      // the turns a loop is unrolled into

// Binds a loop's target to the k-th element of what it iterates: its type, its value when known, and its value in
// the IR. A zip's tuple binds each name to its part's element.
static bool bind_element(infer_t* y, vial_node_id target, vial_node_id it, const iter_t* r, uint32_t k) {
    if (r->parts) {
        const vial_node_kind_t tk = vx_kind(y, target);
        if ((tk != VIAL_N_TUPLE && tk != VIAL_N_LIST) || vx_num_children(y, target) != md_array_size(r->parts)) {
            vx_diag_fix(y, "E0319", target, NULL, "%u names, and %s does not unpack into %u", vx_num_children(y, target), vx_tstr(&r->elem),
                vx_num_children(y, target));
            return false;
        }
        for (size_t i = 0; i < md_array_size(r->parts); ++i) {
            if (!bind_element(y, vx_child(y, target, (uint32_t)i), r->part_nodes[i], &r->parts[i], k)) return false;
        }
        return true;
    }
    T et = r->elem;
    vial_value_t ev = {0};
    vial_ssa_t ssa = 0;
    if (r->ints) {
        ev = (vial_value_t){.kind = VIAL_VAL_INT, .i = r->lo + (int64_t)k * r->step};
        if (y->ir) {
            vial_val_t iv = vial_val_int((int32_t)ev.i, y->ir->alloc);
            ssa = vial_ir_const(y->ir, &iv, &et, (md_str_t){0}, vx_span(y, target));
        }
    } else if (r->sets) {
        const vial_sets_t* one;
        if (r->particles) one = vial_sets_one(vial_sets_items(r->sets, 0) + k, 1, y->alloc);
        else one = vial_sets_pick(r->sets, &k, 1, y->alloc), ((vial_sets_t*)one)->single = true;
        ev = (vial_value_t){.kind = VIAL_VAL_SETS, .sets = one};
        et.flags &= ~(VIAL_TYPE_ONE_PARTICLE | VIAL_TYPE_EMPTY);
        if (vial_sets_size(one, 0) == 1) et.flags |= VIAL_TYPE_ONE_PARTICLE;
        if (y->ir) {
            const vial_val_t sv = vial_val_sets(one);
            ssa = vial_ir_const(y->ir, &sv, &et, (md_str_t){0}, vx_span(y, target));
        }
    } else if (y->ir) {
        // An array whose values are not known when compiling, of a static extent: its k-th along the first dimension
        const T a = vx_infer(y, it);
        const vial_ssa_t av = vx_ssa(y, it);
        if (!av) { vx_lower_fail(y, it, "what a loop runs over"); return false; }
        ssa = vx_unpack(y, target, av, &a, k, &et);
    }
    if (!bind(y, target, &et, &ev)) return false;
    if (y->ir && vx_kind(y, target) == VIAL_N_NAME) {
        const uint32_t sym = y->n->ref[target];
        if (sym) vx_frame_set_ssa(y, sym, ssa);
        vx_set_ssa(y, target, ssa);
    }
    return true;
}

// Diagnostics a later turn of a loop repeats from an earlier one are dropped: the body is one piece of text
static void drop_repeated(vial_diags_t* d, size_t base, size_t from) {
    size_t w = from;
    for (size_t i = from; i < md_array_size(d->items); ++i) {
        bool seen = false;
        for (size_t j = base; j < from && !seen; ++j) {
            seen = memcmp(d->items[j].code, d->items[i].code, 5) == 0 && d->items[j].span.beg == d->items[i].span.beg &&
                   d->items[j].span.end == d->items[i].span.end;
        }
        if (!seen) d->items[w++] = d->items[i];
    }
    md_array_shrink(d->items, w);
}

// A for is unrolled: its body is checked, and lowered, once per element, with the target bound to that element,
// so what the body binds carries from turn to turn and out of the loop. How many turns is known when compiling,
// since the IR has no loop of its own.
bool vx_check_for(infer_t* x, vial_node_id s) {
    const vial_node_id target = vx_child(x, s, 0), it = vx_child(x, s, 1), body = vx_child(x, s, 2);
    vx_frame_t f = child_frame(x, s);
    infer_t y = *x;
    if (!x->frame) y.frame = &f;    // at top level a loop has its own names; in a def they are the def's
    y.loop_depth = (uint8_t)(x->loop_depth + 1);
    y.loop_ctl = 0;
    iter_t r;
    if (!it || !iterate(&y, it, &r)) return false;
    if (!r.known) {
        const bool per_frame = r.extent.kind == VIAL_EXT_DYNAMIC || r.stage != VIAL_STAGE_STATIC;
        char ex[VIAL_EXCERPT_MAX + 4];
        const md_str_t e = vial_excerpt(ex, sizeof(ex), vx_text(x, it));
        vx_diag_fix(x, "E0801", it, NULL, "a for over `%.*s` is not supported yet: how many times it runs is %s, and a loop is unrolled when "
            "compiling; a comprehension, or a reduction, runs over any number", (int)e.len, e.ptr,
            per_frame ? "known only per frame" : "not known when compiling");
        bind(&y, target, &r.elem, NULL);
        infer_t z = y;
        z.ir = NULL;
        vx_check_block(&z, body);   // its names and types, without emitting
        return false;
    }
    if (r.count > VX_UNROLL_MAX) {
        vx_diag_fix(x, "E0801", it, NULL, "a for of %u turns is not supported: a loop is unrolled when compiling, up to %u turns; a "
            "comprehension, or a reduction, runs over any number", r.count, VX_UNROLL_MAX);
        return false;
    }
    vial_node_id* nodes = NULL;
    subtree(&y, body, &nodes);
    subtree(&y, target, &nodes);
    const size_t base = md_array_size(x->diags->items);
    for (uint32_t k = 0; k < r.count; ++k) {
        const size_t from = md_array_size(x->diags->items);
        // Each turn types, and lowers, the body afresh: its nodes forget their type and their value in the IR
        for (size_t q = 0; q < md_array_size(nodes); ++q) {
            y.out->typed[nodes[q] - y.out->base] = 0;
            if (y.out->ssa) y.out->ssa[nodes[q] - y.out->base] = 0;
        }
        y.loop_ctl = 0;
        if (!bind_element(&y, target, it, &r, k)) return false;
        const bool returned = vx_check_block(&y, body);
        if (k) drop_repeated(x->diags, base, from);
        if (returned) return true;    // a return on a static condition: the def is done
        if (y.loop_ctl == VX_LOOP_BREAK) break;
    }
    if (r.count == 0) {
        // Never runs: its names are checked, nothing else
        bind(&y, target, &r.elem, NULL);
        infer_t z = y;
        z.ir = NULL;
        vx_check_block(&z, body);
    }
    return false;
}

// ### FRAMES: fold, frame(), time() ###

static T call_fold(infer_t* x, vial_node_id call) {
    static const vx_param_t params[] = {{"step", VX_KIND_WHOLE, true}, {"x", VX_KIND_WHOLE, true}, {"init", VX_KIND_WHOLE, true},
                                         {"skip", VX_KIND_WHOLE, false}, {"axis", VX_KIND_WHOLE, false}};
    vial_node_id a[5];
    if (!vx_bind(x, call, "fold", params, 5, a)) return err();
    // axis=0: along the first dimension of x, within a frame. Without it, or with axis='frame', over the frames.
    bool along = false;
    if (a[4]) {
        const vial_value_t av = vx_value_of(x, a[4]);
        const T at = x->out->types[(a[4]) - x->out->base];
        const T xt = x->out->types[(a[1]) - x->out->base];
        if (vial_type_is_error(&at)) return err();
        const bool frame = av.kind == VIAL_VAL_STR && md_str_eq(av.s, MD_STR_LIT("frame"));
        const bool first = av.kind == VIAL_VAL_INT && (av.i == 0 || (xt.ndim && av.i == -(int64_t)xt.ndim));
        if (!frame && !first) {
            vx_diag_fix(x, "E0316", a[4], NULL, "`fold` steps over the frames, axis='frame', or along the first dimension of x, axis=0; "
                "for another dimension, move it first, as x.T does");
            return err();
        }
        along = first;
    }
    // The step is a def, named
    const vial_node_id sn = a[0];
    const vial_symbol_t* sym = vx_kind(x, sn) == VIAL_N_NAME ? vial_names_symbol(x->n, sn) : NULL;
    vial_node_id def = sym && sym->kind == VIAL_SYM_DEF ? sym->node : 0;
    if (def && vx_kind(x, def) == VIAL_N_NAME) def = x->n->parent[def];
    if (!def || vx_kind(x, def) != VIAL_N_DEF) {
        const T st = x->out->types[(sn) - x->out->base];
        if (!vial_type_is_error(&st)) vx_diag_fix(x, "E0313", sn, NULL, "`fold`'s step is a def, step(state, value); this is %s", vx_tstr(&st));
        return err();
    }
    const T v = x->out->types[(a[1]) - x->out->base], init = x->out->types[(a[2]) - x->out->base];
    if (vial_type_is_error(&v) || vial_type_is_error(&init)) return err();
    if (along && (v.ndim == 0 || v.dtype == VIAL_DT_TUPLE || v.dtype == VIAL_DT_DEF)) {
        vx_diag_fix(x, "E0313", a[1], NULL, "`fold` along axis=0 steps over the elements of an array; this is %s", vx_tstr(&v));
        return err();
    }
    if (!along && v.stage == VIAL_STAGE_STATIC) {
        vx_diag_fix(x, "E0313", a[1], NULL, "`fold` steps over frames, and %s is static; along its first dimension it is fold(..., axis=0)", vx_tstr(&v));
        return err();
    }
    bool skip = true;
    if (a[3]) {
        const vial_value_t sv = vx_value_of(x, a[3]);
        if (sv.kind != VIAL_VAL_BOOL) { vx_diag_fix(x, "E0313", a[3], NULL, "`skip` is True or False, known when compiling"); return err(); }
        skip = sv.b;
    }
    // One state and one frame's value: the state as init has it, any frame
    T s = init;
    s.stage = VIAL_STAGE_STATIC; s.pass = 0; s.flags &= ~VIAL_TYPE_PER_FRAME;
    T one = v;
    one.flags &= ~VIAL_TYPE_PER_FRAME;
    if (along) {
        // One element of x: its first dimension gone
        for (uint8_t k = 1; k < v.ndim; ++k) one.dims[k - 1] = v.dims[k];
        one.ndim = (uint8_t)(v.ndim - 1);
        if (one.dtype == VIAL_DT_SET && one.ndim == 0) one.flags &= ~VIAL_TYPE_OVERLAP;
    }
    if (!skip) { s.flags |= v.flags & VIAL_TYPE_MISSING; }
    else one.flags &= ~VIAL_TYPE_MISSING;
    const T types[2] = {s, one};
    // Lowering: a fold owns the step's region, its parameters the state and one frame's value
    uint32_t region = 0, saved = 0;
    vial_ssa_t sparams[2] = {0}, stepped = 0;
    if (x->ir) {
        region = vial_ir_region(x->ir, VIAL_IR_NO_OP, x->ir->regions[x->ir->insert].func, types, 2);
        sparams[0] = vial_ir_param(x->ir, region, 0);
        sparams[1] = vial_ir_param(x->ir, region, 1);
        saved = x->ir->insert;
        x->ir->insert = region;
    }
    const T r = vx_call_def_types(x, call, def, types, NULL, 2, sparams, &stepped);
    if (x->ir) {
        vial_ir_yield(x->ir, &stepped, stepped ? 1 : 0, vx_span(x, call));
        x->ir->insert = saved;
    }
    if (vial_type_is_error(&r)) return err();
    // The same dtype and shape; the same unit too, except that an int state, a count, takes an int step's (found by
    // the fuzzer: the int exception once waived the shape as well, so a step returning int[1] on init=0 ran as int)
    bool same = r.dtype == init.dtype && r.ndim == init.ndim;
    for (uint8_t k = 0; same && k < r.ndim; ++k) {
        vial_extent_t e;
        same = vx_extent_join(r.dims[k], init.dims[k], &e) && !(r.dims[k].kind == VIAL_EXT_STATIC && init.dims[k].kind == VIAL_EXT_STATIC &&
               r.dims[k].n != init.dims[k].n);
    }
    // A bare number as init takes the unit the step gives it, as a bare number takes the unit it meets anywhere
    const bool same_unit = init.unit_kind == VIAL_UNIT_OPEN || (r.unit_kind == init.unit_kind &&
                           (r.unit_kind != VIAL_UNIT_KNOWN || md_unit_base_equal(r.unit, init.unit) || (md_unit_is_none(r.unit) && md_unit_is_none(init.unit))));
    if (!same || (!same_unit && !(r.dtype == VIAL_DT_INT && init.dtype == VIAL_DT_INT))) {
        T rr = r, ii = init;
        rr.flags = 0; ii.flags = 0;
        vx_diag_fix(x, "E0315", call, NULL, "the step returns %s; init is %s, and a fold's state keeps its type", vx_tstr(&rr), vx_tstr(&ii));
        return err();
    }
    T t = init;
    if (init.unit_kind == VIAL_UNIT_OPEN) { t.unit_kind = r.unit_kind; t.unit = r.unit; }
    if (along) {
        // The state after each element, stacked along a new first dimension, x's: a value of the frame like any other
        if (init.dtype != VIAL_DT_BOOL && init.dtype != VIAL_DT_INT && init.dtype != VIAL_DT_FLOAT && init.dtype != VIAL_DT_FLOAT64) {
            vx_diag_fix(x, "E0313", a[2], NULL, "`fold` along axis=0 keeps a state of numbers or bools; this is %s", vx_tstr(&init));
            return err();
        }
        if (init.ndim + 1 > VIAL_MAX_DIMS) { vx_diag_fix(x, "E0308", call, NULL, "the result would have 7 dimensions; the limit is 6"); return err(); }
        for (uint8_t k = init.ndim; k > 0; --k) t.dims[k] = init.dims[k - 1];
        t.dims[0] = v.dims[0];
        t.ndim = (uint8_t)(init.ndim + 1);
        vx_join_stage(&t, &v, &r);
        t.flags |= r.flags & VIAL_TYPE_MISSING;
        t.flags &= ~(VIAL_TYPE_PERIODIC | VIAL_TYPE_ONE_PARTICLE | VIAL_TYPE_EMPTY);
    } else {
        t.stage = VIAL_STAGE_TRAJECTORY;
        t.flags |= VIAL_TYPE_PER_FRAME;
        t.flags |= r.flags & VIAL_TYPE_MISSING;
        const uint8_t pv = vx_pass(&v), pi = vx_pass(&init);
        t.pass = pv > pi ? pv : pi;
    }
    if (x->ir) {
        const vial_ssa_t xs = vx_ssa(x, a[1]), is = vx_ssa(x, a[2]);
        if (stepped && xs && is) {
            const uint32_t op = vial_ir_emit(x->ir, &(vial_ir_emit_t){.kind = VIAL_IR_FOLD, .sub = (uint16_t)((skip ? VIAL_FOLD_SKIP : 0) | (along ? VIAL_FOLD_AXIS : 0)),
                                                                     .args = (vial_ssa_t[]){xs, is}, .num_args = 2,
                                                                     .types = &t, .num_results = 1, .span = vx_span(x, call)});
            vial_ir_attach(x->ir, op, 0, region);
            vx_set_ssa(x, call, x->ir->ops[op].result);
        } else {
            vx_lower_fail(x, call, "a fold whose step is not lowered");
        }
    }
    return t;
}

bool vx_call_frames2(infer_t* x, vial_node_id call, const vial_builtin_t* b, T* out);

bool vx_call_frames(infer_t* x, vial_node_id call, const vial_builtin_t* b, T* out) {
    const md_str_t name = md_str_from_cstr(b->name);
    if (md_str_eq(name, MD_STR_LIT("fold"))) { *out = call_fold(x, call); return true; }
    if (vx_call_frames2(x, call, b, out)) return true;
    if (md_str_eq(name, MD_STR_LIT("frame")) || md_str_eq(name, MD_STR_LIT("time"))) {
        const bool time = md_str_eq(name, MD_STR_LIT("time"));
        if (vx_num_children(x, call) > 1) {
            for (uint32_t i = 1; i < vx_num_children(x, call); ++i) if (vx_child(x, call, i)) vx_infer(x, vx_child(x, call, i));
            vx_diag_fix(x, "E0204", call, NULL, "`%s` takes no arguments", b->name);
            *out = err();
            return true;
        }
        T t = vial_type_scalar(time ? VIAL_DT_FLOAT64 : VIAL_DT_INT);
        if (time) vial_unit_name(MD_STR_LIT("ps"), &t.unit);
        t.stage = VIAL_STAGE_FRAME;
        *out = t;
        return true;
    }
    return false;
}

// ### OVER FRAMES: smooth, derivative, histogram, autocorrelation, at ###

static bool static_int(infer_t* x, vial_node_id n, const char* what, int64_t lo, int64_t* out) {
    const vial_value_t v = vx_value_of(x, n);
    if (v.kind != VIAL_VAL_INT || v.i < lo) {
        vx_diag_fix(x, "E0313", n, NULL, "%s is an int of at least %lld, known when compiling", what, (long long)lo);
        return false;
    }
    *out = v.i;
    return true;
}

static bool needs_frames(infer_t* x, vial_node_id n, const T* t, const char* fname) {
    if (t->stage != VIAL_STAGE_STATIC) return true;
    vx_diag_fix(x, "E0313", n, NULL, "`%s` runs over frames, and %s is static", fname, vx_tstr(t));
    return false;
}

// Does a subtree call at()
static bool calls_at(infer_t* x, vial_node_id root) {
    vial_node_id* stack = NULL;
    md_array_push(stack, root, x->alloc);
    while (md_array_size(stack)) {
        const vial_node_id n = *md_array_last(stack);
        md_array_pop(stack);
        if (callee_is(x, n, "at")) return true;
        for (uint32_t i = 0; i < vx_num_children(x, n); ++i) if (vx_child(x, n, i)) md_array_push(stack, vx_child(x, n, i), x->alloc);
    }
    return false;
}

static T call_over_frames(infer_t* x, vial_node_id call, md_str_t name, const char* fname) {
    if (md_str_eq(name, MD_STR_LIT("smooth")) || md_str_eq(name, MD_STR_LIT("derivative"))) {
        const bool smooth = md_str_eq(name, MD_STR_LIT("smooth"));
        static const vx_param_t ps[] = {{"x", VX_KIND_WHOLE, true}, {"n", VX_KIND_WHOLE, true}};
        static const vx_param_t pd[] = {{"x", VX_KIND_WHOLE, true}};
        vial_node_id a[2] = {0};
        if (!vx_bind(x, call, fname, smooth ? ps : pd, smooth ? 2 : 1, a)) return err();
        const T v = x->out->types[(a[0]) - x->out->base];
        if (vial_type_is_error(&v) || !needs_frames(x, a[0], &v, fname)) return err();
        if (smooth) {
            int64_t n;
            if (!static_int(x, a[1], "the window", 1, &n)) return err();
            if (n % 2 == 0) { vx_diag_fix(x, "E0313", a[1], NULL, "a centred window has an odd number of frames; this is %lld", (long long)n); return err(); }
        }
        T t = v;
        t.stage = VIAL_STAGE_TRAJECTORY;
        t.flags |= VIAL_TYPE_PER_FRAME;
        t.pass = vx_pass(&v);
        if (!smooth) {
            md_unit_t ps_unit;
            vial_unit_name(MD_STR_LIT("ps"), &ps_unit);
            if (v.unit_kind == VIAL_UNIT_KNOWN) t.unit = md_unit_div(v.unit, ps_unit);
            t.flags &= ~VIAL_TYPE_PERIODIC;
            if (t.dtype != VIAL_DT_FLOAT64) t.dtype = VIAL_DT_FLOAT;
        }
        return t;
    }
    if (md_str_eq(name, MD_STR_LIT("histogram"))) {
        static const vx_param_t p[] = {{"x", VX_KIND_WHOLE, true}, {"axis", VX_KIND_WHOLE, false}, {"bins", VX_KIND_WHOLE, true},
                                       {"range", VX_KIND_WHOLE, true}, {"density", VX_KIND_WHOLE, false}};
        vial_node_id a[5];
        if (!vx_bind(x, call, fname, p, 5, a)) return err();
        const T v = x->out->types[(a[0]) - x->out->base];
        if (vial_type_is_error(&v)) return err();
        if (a[1]) {
            const vial_value_t av = vx_value_of(x, a[1]);
            if (av.kind != VIAL_VAL_STR || !md_str_eq(av.s, MD_STR_LIT("frame"))) {
                vx_diag_fix(x, "E0316", a[1], NULL, "`histogram` bins over frames, axis='frame'");
                return err();
            }
        }
        if (!needs_frames(x, a[0], &v, fname)) return err();
        int64_t bins;
        if (!static_int(x, a[2], "bins", 1, &bins)) return err();
        const T r = x->out->types[(a[3]) - x->out->base];
        if (vial_type_is_error(&r)) return err();
        if (r.dtype != VIAL_DT_RANGE && (vx_kind(x, a[3]) != VIAL_N_TUPLE || vx_num_children(x, a[3]) != 2)) {
            vx_diag_fix(x, "E0313", a[3], NULL, "range= is lo..hi, or a tuple of two numbers, (lo, hi)");
            return err();
        }
        T t = vial_type_scalar(VIAL_DT_FLOAT);
        vial_type_push_dim(&t, vial_extent_static((uint32_t)bins));
        t.stage = VIAL_STAGE_TRAJECTORY;
        t.pass = vx_pass(&v);
        return t;
    }
    if (md_str_eq(name, MD_STR_LIT("autocorrelation"))) {
        static const vx_param_t p[] = {{"x", VX_KIND_WHOLE, true}, {"max_lag", VX_KIND_WHOLE, true}};
        vial_node_id a[2];
        if (!vx_bind(x, call, fname, p, 2, a)) return err();
        const T v = x->out->types[(a[0]) - x->out->base];
        if (vial_type_is_error(&v) || !needs_frames(x, a[0], &v, fname)) return err();
        int64_t lag;
        if (!static_int(x, a[1], "max_lag", 0, &lag)) return err();
        T t = v;
        t.dtype = VIAL_DT_FLOAT;
        t.unit_kind = VIAL_UNIT_KNOWN; t.unit = md_unit_none();
        t.flags &= ~(VIAL_TYPE_PERIODIC | VIAL_TYPE_PER_FRAME | VIAL_TYPE_MISSING);
        vial_type_push_dim(&t, vial_extent_static((uint32_t)lag + 1));
        t.stage = VIAL_STAGE_TRAJECTORY;
        t.pass = vx_pass(&v);
        return t;
    }
    if (md_str_eq(name, MD_STR_LIT("at"))) {
        static const vx_param_t p[] = {{"x", VX_KIND_WHOLE, true}, {"frame", VX_KIND_WHOLE, false}, {"time", VX_KIND_WHOLE, false}};
        vial_node_id a[3] = {0, 0, 0};
        if (!vx_bind(x, call, fname, p, 3, a)) return err();
        const T v = x->out->types[(a[0]) - x->out->base];
        if (vial_type_is_error(&v)) return err();
        if (v.stage == VIAL_STAGE_TRAJECTORY || calls_at(x, a[0])) {
            vx_diag_fix(x, "E0404", a[0], NULL, v.stage == VIAL_STAGE_TRAJECTORY ? "at() reads one frame, and %s depends on other frames"
                : "at() reads one frame, and this reads another with at()", vx_tstr(&v));
            return err();
        }
        if (!a[1] == !a[2]) {
            vx_diag_fix(x, "E0204", call, NULL, "`at` takes the frame as frame= or as time=, one of them");
            return err();
        }
        // A value that is the same in every frame: at() of it is the value. Of a set it is a mistake worth a word, since
        // rmsd(s, at(s, frame=0)) compares each frame with itself, where at(s.xyz, frame=0) was meant.
        if (v.stage == VIAL_STAGE_STATIC && !x->frame) {
            char ex[VIAL_EXCERPT_MAX + 4], fix[VIAL_EXCERPT_MAX + 16];
            const md_str_t e = vial_excerpt(ex, sizeof(ex), vx_text(x, a[0]));
            if (v.dtype == VIAL_DT_SET) {
                snprintf(fix, sizeof(fix), "%.*s.xyz", (int)e.len, e.ptr);
                vx_diag_fix(x, "W0409", a[0], v.ndim == 0 ? fix : NULL, "a set is the same particles in every frame, so at() of it is the set; "
                    "its positions at that frame are at(%.*s.xyz, ...)", (int)e.len, e.ptr);
            } else {
                vx_diag_fix(x, "W0409", a[0], NULL, "`%.*s` does not change per frame, so at() of it is the value itself", (int)e.len, e.ptr);
            }
        }
        // The frame, by its number or the time closest to it, and the time it has: hover shows both
        const vial_sys_t* vs = x->sys;
        const md_str_t run = x->c->run;
        int64_t k = 0;
        double tk = 0.0;
        bool timed = false;
        if (a[1]) {
            if (!static_int(x, a[1], "frame=", 0, &k)) return err();
            if (x->c->num_frames && (uint64_t)k >= x->c->num_frames) {
                vx_diag_fix(x, "E0405", a[1], NULL, "frame %lld of a run with %llu frames", (long long)k, (unsigned long long)x->c->num_frames);
                return err();
            }
            size_t nf = 0;
            md_temp_scope_t temp = md_temp_begin_avoid(x->alloc);
            const double* times = vs ? vial_run_times(vs->sys, run, md_temp_allocator(temp), &nf) : NULL;
            if (times && (uint64_t)k < nf) { tk = times[k]; timed = true; }
            md_temp_end(temp);
        } else {
            // A time, in ps where it has no unit, as time() gives it
            const vial_value_t tv = vx_value_of(x, a[2]);
            const T tt = x->out->types[(a[2]) - x->out->base];
            double t = tv.kind == VIAL_VAL_FLOAT ? tv.f : (double)tv.i, f = 1.0;
            const bool unitless = tt.unit_kind != VIAL_UNIT_KNOWN || md_unit_is_none(tt.unit);
            if ((tv.kind != VIAL_VAL_FLOAT && tv.kind != VIAL_VAL_INT) || (!unitless && !md_unit_conversion_factor(&f, tt.unit, md_unit_picosecond()))) {
                vx_diag_fix(x, "E0313", a[2], NULL, "time= is a time, known when compiling, such as 10 ns; this is %s", vx_tstr(&tt));
                return err();
            }
            t *= f;
            const int r = vs ? vial_run_frame_at(vs->sys, run, t, &k, &tk) : 0;
            if (r < 0) {
                size_t nf = 0;
                md_temp_scope_t temp = md_temp_begin_avoid(x->alloc);
                const double* times = vial_run_times(vs->sys, run, md_temp_allocator(temp), &nf);
                vx_diag_fix(x, "E0405", a[2], NULL, "%g ps is outside the run, which runs from %g to %g ps", t, times ? times[0] : 0.0,
                    times ? times[nf - 1] : 0.0);
                md_temp_end(temp);
                return err();
            }
            timed = r > 0;
        }
        if (timed || a[1]) {
            vial_note_t note = {.node = call};
            if (timed) snprintf(note.text, sizeof(note.text), "frame %lld, t = %g ps", (long long)k, tk);
            else snprintf(note.text, sizeof(note.text), "frame %lld", (long long)k);
            md_array_push(x->out->notes, note, x->alloc);
        }
        T t = v;
        t.stage = VIAL_STAGE_STATIC;
        t.pass = 0;
        t.flags &= ~VIAL_TYPE_PER_FRAME;
        for (uint8_t q = 0; q < t.ndim; ++q) {
            // An extent that changes per frame is the one frame k has: known when compiling
            if (t.dims[q].kind == VIAL_EXT_DYNAMIC) t.dims[q] = (vial_extent_t){.kind = VIAL_EXT_UNKNOWN, .id = (uint32_t)call, .desc = t.dims[q].desc};
        }
        if (t.dtype == VIAL_DT_SET) t.ident = 0;
        return t;
    }
    return err();
}

bool vx_call_frames2(infer_t* x, vial_node_id call, const vial_builtin_t* b, T* out) {
    static const char* names[] = {"smooth", "derivative", "histogram", "autocorrelation", "at"};
    for (size_t i = 0; i < MD_COUNTOF(names); ++i) {
        if (strcmp(b->name, names[i]) == 0) { *out = call_over_frames(x, call, md_str_from_cstr(b->name), b->name); return true; }
    }
    return false;
}
