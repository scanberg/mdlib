// The checker, step 5: kinds, and the geometry built-ins.
//
// A parameter's kind says how much of an argument one call takes; what is left over on the left is mapped over, and
// the mapped dimensions of all arguments broadcast, as NumPy's generalized ufuncs do. The same split serves defs with
// annotated parameters (step 7). Positions are where a selection turns into coordinates: .xyz, a point or a points
// parameter. A set of several particles never quietly becomes one point (E0302).

#include "infer_internal.h"

#include <core/md_common.h>
#include <core/md_array.h>

#include <md_attributes.h>
#include <md_system.h>
#include <md_element.h>

#include <math.h>
#include <stdio.h>
#include <string.h>

typedef vial_type_t T;

static T err(void) { return vial_type_error(); }

static md_unit_t unit_named(const char* name) {
    md_unit_t u = md_unit_none();
    vial_unit_name(md_str_from_cstr(name), &u);
    return u;
}

static void join_stage(T* out, const T* a) { const T o = *out; vx_join_stage(out, &o, a); }

static bool is_float(const T* t) { return t->dtype == VIAL_DT_FLOAT || t->dtype == VIAL_DT_FLOAT64; }
static bool is_number(const T* t) { return t->dtype == VIAL_DT_INT || is_float(t) || t->dtype == VIAL_DT_BOOL; }

static bool last_is(const T* t, uint32_t n) {
    return t->ndim >= 1 && t->dims[t->ndim - 1].kind == VIAL_EXT_STATIC && t->dims[t->ndim - 1].n == n;
}

static const char* excerpt(char* buf, size_t cap, infer_t* x, vial_node_id node) {
    const md_str_t e = vial_excerpt(buf, cap, vx_text(x, node));
    (void)e;
    return buf;
}

// ### POSITIONS ###

// The smallest and largest set of an array of sets, when its value is known
static bool set_sizes(infer_t* x, vial_node_id node, uint32_t* lo, uint32_t* hi) {
    const vial_value_t v = vx_value_of(x, node);
    if (v.kind != VIAL_VAL_SETS || v.sets->single || v.sets->count == 0) return false;
    *lo = UINT32_MAX; *hi = 0;
    for (uint32_t i = 0; i < v.sets->count; ++i) {
        const uint32_t n = vial_sets_size(v.sets, i);
        if (n < *lo) *lo = n;
        if (n > *hi) *hi = n;
    }
    return true;
}

// The extent of a set's particles: static when its value is known, ? per frame when it changes
static vial_extent_t particle_extent(infer_t* x, const T* s, vial_node_id node);

vial_extent_t vx_particle_extent(infer_t* x, const T* s, vial_node_id node) { return particle_extent(x, s, node); }

static vial_extent_t particle_extent(infer_t* x, const T* s, vial_node_id node) {
    const vial_value_t v = vx_value_of(x, node);
    if (s->stage != VIAL_STAGE_STATIC) return (vial_extent_t){.kind = VIAL_EXT_DYNAMIC, .id = s->ident ? s->ident : (uint32_t)node};
    if (v.kind == VIAL_VAL_SETS && v.sets->single) {
        vial_extent_t e = vial_extent_static(vial_sets_size(v.sets, 0));
        e.desc = vx_desc(x, VIAL_LEVEL_PARTICLE, v.sets);
        return e;
    }
    return (vial_extent_t){.kind = VIAL_EXT_UNKNOWN, .id = (uint32_t)node};
}

// A length in Å, static: a result's stage comes from its arguments
static T length(void) {
    T t = vial_type_scalar(VIAL_DT_FLOAT);
    t.unit = unit_named("angstrom");
    return t;
}

// Positions of particles: Å, frame
static T coords(void) {
    T t = length();
    t.stage = VIAL_STAGE_FRAME;
    return t;
}

// A fix that writes the whole of a node's text inside pre and post; NULL when it would be too long to offer
static const char* fix_around(char* buf, size_t cap, infer_t* x, vial_node_id node, const char* pre, const char* post) {
    const md_str_t t = vx_text(x, node);
    const int n = snprintf(buf, cap, "%s%.*s%s", pre, (int)t.len, t.ptr, post);
    return n > 0 && (size_t)n < cap ? buf : NULL;
}

// .xyz of a set: float[n][3] Å, frame; of an array of one-particle sets, one position each; of other arrays, E0318
static bool positions_of(infer_t* x, vial_node_id node, const T* s, vial_node_id at, T* out) {
    T t = coords();
    join_stage(&t, s);
    if (s->ndim == 0) {
        vial_type_push_dim(&t, particle_extent(x, s, node));
        vial_type_push_dim(&t, vial_extent_static(3));
        *out = t;
        return true;
    }
    if (s->flags & VIAL_TYPE_ONE_PARTICLE) {
        for (uint8_t k = 0; k < s->ndim; ++k) vial_type_push_dim(&t, s->dims[k]);
        if (!vial_type_push_dim(&t, vial_extent_static(3))) {
            vx_diag_fix(x, "E0308", at, NULL, "the result would have 7 dimensions; the limit is 6");
            return false;
        }
        *out = t;
        return true;
    }
    char ex[VIAL_EXCERPT_MAX + 4], buf[256];
    excerpt(ex, sizeof(ex), x, node);
    const char* fix = fix_around(buf, sizeof(buf), x, node, "particle(", ").xyz");
    uint32_t lo, hi;
    // A def's parameter given an array of sets: merging them is rarely what was meant. Annotated as one set, the def
    // is called once for each.
    const vial_symbol_t* psym = x->frame && !x->frame->prelude && vx_kind(x, node) == VIAL_N_NAME ? vial_names_symbol(x->n, node) : NULL;
    if (psym && psym->kind == VIAL_SYM_PARAM) {
        vx_diag_fix(x, "E0318", at, NULL, "`%s` holds several sets, whose positions do not form one array; annotated `%s: set`, the def is "
            "called once for each set", ex, ex);
    } else if (set_sizes(x, node, &lo, &hi) && lo != hi) {
        vx_diag_fix(x, "E0318", at, fix, "`%s` holds %u sets of %u to %u particles; their positions do not form one array", ex,
            s->dims[0].n, lo, hi);
    } else {
        vx_diag_fix(x, "E0318", at, fix, "`%s` holds sets whose sizes may differ; their positions do not form one array", ex);
    }
    return false;
}

// ### KINDS ###

enum {
    VK_WHOLE = VX_KIND_WHOLE,   // unannotated: taken whole
    VK_SET = VX_KIND_SET,
    VK_BODY = VX_KIND_BODY,
    VK_POINT = VX_KIND_POINT,
    VK_POINTS = VX_KIND_POINTS,
    VK_FLOAT = VX_KIND_FLOAT,
    VK_INT = VX_KIND_INT,
    VK_BOOL = VX_KIND_BOOL,
};

// What one call takes of an argument, and what is mapped over
typedef struct split_t {
    T       core;
    T       loop;       // only its dims count
} split_t;

static void set_loop(split_t* s, const T* a, uint8_t ndim) {
    s->loop = vial_type_scalar(VIAL_DT_INT);
    for (uint8_t k = 0; k < ndim; ++k) vial_type_push_dim(&s->loop, a->dims[k]);
}

// The core of an array of sets under points or group: each set's positions, of a size that may change from set to set
static T ragged_positions(infer_t* x, vial_node_id node, const T* a) {
    T t = coords();
    join_stage(&t, a);
    uint32_t lo, hi;
    if (a->flags & VIAL_TYPE_ONE_PARTICLE) vial_type_push_dim(&t, vial_extent_static(1));
    else if (a->stage == VIAL_STAGE_STATIC && set_sizes(x, node, &lo, &hi)) {
        vial_type_push_dim(&t, lo == hi ? vial_extent_static(lo) : (vial_extent_t){.kind = VIAL_EXT_RANGED, .n = lo, .m = hi});
    } else {
        vial_type_push_dim(&t, (vial_extent_t){.kind = VIAL_EXT_DYNAMIC, .id = (uint32_t)node});
    }
    // One of the sets' particles, a different set per call: described as particles, which are not known here
    t.dims[0].desc = vx_desc(x, VIAL_LEVEL_PARTICLE, NULL);
    vial_type_push_dim(&t, vial_extent_static(3));
    return t;
}

static const char* kind_name(uint8_t k) {
    static const char* names[] = {"anything", "set", "body", "point", "points", "float", "int", "bool"};
    return k < MD_COUNTOF(names) ? names[k] : "?";
}

static bool split(infer_t* x, vial_node_id node, const T* a, uint8_t kind, const char* fname, const char* pname, split_t* out) {
    memset(out, 0, sizeof(*out));
    out->loop = vial_type_scalar(VIAL_DT_INT);
    char ex[VIAL_EXCERPT_MAX + 4], buf[256];
    const char* fix = NULL;
    switch (kind) {
    case VK_WHOLE:
        out->core = *a;
        return true;
    case VK_POINT:
        if (is_float(a) && last_is(a, 3)) {
            out->core = *a;
            out->core.ndim = 1;
            out->core.dims[0] = a->dims[a->ndim - 1];
            if (out->core.unit_kind == VIAL_UNIT_OPEN) { out->core.unit_kind = VIAL_UNIT_KNOWN; out->core.unit = unit_named("angstrom"); }
            set_loop(out, a, a->ndim - 1);
            return true;
        }
        if (a->dtype == VIAL_DT_SET && (a->flags & VIAL_TYPE_ONE_PARTICLE)) {
            out->core = coords();
            join_stage(&out->core, a);
            vial_type_push_dim(&out->core, vial_extent_static(3));
            set_loop(out, a, a->ndim);
            return true;
        }
        if (a->dtype == VIAL_DT_SET && a->ndim == 0 && (a->flags & VIAL_TYPE_EMPTY)) {
            // A set known to be empty (W0601 where it was selected) has no position in any frame
            out->core = coords();
            out->core.flags |= VIAL_TYPE_MISSING;
            vial_type_push_dim(&out->core, vial_extent_static(3));
            vx_diag_fix(x, "W0405", node, NULL, "`%s` is empty, so what `%s` gives is missing in every frame", excerpt(ex, sizeof(ex), x, node), fname);
            return true;
        }
        excerpt(ex, sizeof(ex), x, node);
        if (a->dtype == VIAL_DT_SET) {
            fix = fix_around(buf, sizeof(buf), x, node, "", ".com");
            vx_diag_fix(x, "E0302", node, fix, "`%s` needs a point for %s; `%s` %s, so write .com for its centre or between='closest'", fname,
                pname, ex, a->ndim ? "holds sets that may hold several particles" : "may hold several particles");
            return false;
        }
        if (a->dtype == VIAL_DT_INT && a->ndim == 0) {
            fix = fix_around(buf, sizeof(buf), x, node, "particle[", "]");
            vx_diag_fix(x, "E0302", node, fix, "`%s` needs a point for %s; an int is not one", fname, pname);
            return false;
        }
        vx_diag_fix(x, "E0313", node, NULL, "`%s` takes a point for %s, a last dimension of 3 or a set of one particle; this is %s", fname,
            pname, vx_tstr(a));
        return false;
    case VK_POINTS:
    case VK_BODY:
        if (is_float(a) && last_is(a, 3)) {
            if (a->ndim == 1 || kind == VK_BODY) {
                // One point: a group of one location. Under group, every point is a group of its own.
                out->core = *a;
                out->core.ndim = 2;
                out->core.dims[0] = vial_extent_static(1);
                out->core.dims[1] = a->dims[a->ndim - 1];
                set_loop(out, a, a->ndim - 1);
            } else {
                out->core = *a;
                out->core.ndim = 2;
                out->core.dims[0] = a->dims[a->ndim - 2];
                out->core.dims[1] = a->dims[a->ndim - 1];
                set_loop(out, a, a->ndim - 2);
            }
            if (out->core.unit_kind == VIAL_UNIT_OPEN) { out->core.unit_kind = VIAL_UNIT_KNOWN; out->core.unit = unit_named("angstrom"); }
            return true;
        }
        if (a->dtype == VIAL_DT_SET) {
            if (a->ndim == 0) {
                T t = coords();
                join_stage(&t, a);
                vial_type_push_dim(&t, particle_extent(x, a, node));
                vial_type_push_dim(&t, vial_extent_static(3));
                out->core = t;
                return true;
            }
            out->core = ragged_positions(x, node, a);
            set_loop(out, a, a->ndim);
            return true;
        }
        if (a->dtype == VIAL_DT_INT && a->ndim == 0) {
            fix = fix_around(buf, sizeof(buf), x, node, "particle[", "]");
            vx_diag_fix(x, "E0302", node, fix, "`%s` needs %s for %s; an int is not one", fname, kind_name(kind), pname);
            return false;
        }
        vx_diag_fix(x, "E0313", node, NULL, "`%s` takes %s for %s, positions or a set; this is %s", fname, kind_name(kind), pname, vx_tstr(a));
        return false;
    case VK_SET:
        if (a->dtype == VIAL_DT_SET) {
            out->core = *a;
            out->core.ndim = 0;
            set_loop(out, a, a->ndim);
            return true;
        }
        vx_diag_fix(x, "E0313", node, NULL, "`%s` takes a set for %s; this is %s", fname, pname, vx_tstr(a));
        return false;
    case VK_FLOAT:
    case VK_INT:
    case VK_BOOL: {
        const bool fits = kind == VK_BOOL ? a->dtype == VIAL_DT_BOOL : kind == VK_INT ? (a->dtype == VIAL_DT_INT || a->dtype == VIAL_DT_BOOL) : is_number(a);
        if (!fits) {
            vx_diag_fix(x, "E0313", node, NULL, "`%s` takes %s for %s; this is %s", fname, kind_name(kind), pname, vx_tstr(a));
            return false;
        }
        out->core = *a;
        out->core.ndim = 0;
        set_loop(out, a, a->ndim);
        return true;
    }
    default:
        return false;
    }
}

bool vx_split(infer_t* x, vial_node_id node, const T* a, uint8_t kind, const char* fname, const char* pname, T* core, T* loop) {
    split_t s;
    if (!split(x, node, a, kind, fname, pname, &s)) return false;
    *core = s.core;
    *loop = s.loop;
    return true;
}

// ### ARGUMENTS ###

typedef vx_param_t param_t;

// Binds a call's arguments to parameters by position, then by keyword; reports E0202 and E0204. Every argument is typed.
static bool bind(infer_t* x, vial_node_id call, const char* fname, const param_t* params, uint32_t np, vial_node_id* args) {
    vx_record_sig(x, call, params, np);
    bool ok = true;
    uint32_t pos = 0;
    memset(args, 0, np * sizeof(vial_node_id));
    for (uint32_t i = 1; i < vx_num_children(x, call); ++i) {
        const vial_node_id a = vx_child(x, call, i);
        if (!a) continue;
        if (vx_kind(x, a) == VIAL_N_KWARG) {
            const vial_node_id kn = vx_child(x, a, 0), vn = vx_child(x, a, 1);
            if (vn) vx_infer(x, vn);
            const md_str_t kw = kn ? vx_text(x, kn) : MD_STR_LIT("");
            uint32_t k = 0;
            while (k < np && !md_str_eq(kw, md_str_from_cstr(params[k].name))) ++k;
            if (k == np) {
                char names[160] = "";
                size_t n = 0;
                for (uint32_t q = 0; q < np && n < sizeof(names); ++q) n += snprintf(names + n, sizeof(names) - n, "%s%s", q ? ", " : "", params[q].name);
                // A keyword VIAL once spelt otherwise, or that another tool spells so: the fix writes this one
                static const char* const renamed[][2] = {{"by", "match"}, {"label", "text"}, {"weight", "weights"}, {"mass_weighted", "weights"}};
                const char* instead = NULL;
                for (size_t q = 0; q < MD_COUNTOF(renamed) && !instead; ++q) {
                    if (!md_str_eq(kw, md_str_from_cstr(renamed[q][0]))) continue;
                    for (uint32_t r = 0; r < np && !instead; ++r) if (!strcmp(params[r].name, renamed[q][1])) instead = renamed[q][1];
                }
                char fix[200] = "";
                if (instead && vn) {
                    const md_str_t vt = vx_text(x, vn);
                    if (vt.len < 150 && !memchr(vt.ptr, '\n', vt.len) && !memchr(vt.ptr, '\r', vt.len)) snprintf(fix, sizeof(fix), "%s=%.*s", instead, (int)vt.len, vt.ptr);
                }
                if (instead) vx_diag_fix(x, "E0202", a, fix[0] ? fix : NULL, "`%s` takes no keyword `%.*s`; it is %s=", fname, (int)kw.len, kw.ptr, instead);
                else vx_diag_fix(x, "E0202", a, NULL, "`%s` takes no keyword `%.*s`; it takes %s", fname, (int)kw.len, kw.ptr, names);
                ok = false;
                continue;
            }
            if (args[k]) {
                vx_diag_fix(x, "E0204", a, NULL, "`%s` is given %s twice", fname, params[k].name);
                ok = false;
                continue;
            }
            args[k] = vn;
            continue;
        }
        vx_infer(x, a);
        if (pos >= np) {
            vx_diag_fix(x, "E0204", a, NULL, "`%s` takes at most %u arguments", fname, np);
            ok = false;
            continue;
        }
        args[pos++] = a;
    }
    for (uint32_t k = 0; ok && k < np; ++k) {
        if (params[k].required && !args[k]) {
            vx_diag_fix(x, "E0204", call, NULL, "`%s` needs %s", fname, params[k].name);
            ok = false;
        }
    }
    if (ok && x->ir) vx_record_bind(x, call, params, np, args);
    return ok;
}

bool vx_bind(infer_t* x, vial_node_id call, const char* fname, const vx_param_t* params, uint32_t np, vial_node_id* args) {
    return bind(x, call, fname, params, np, args);
}

// The types of bound arguments, split by kind, and their mapped dimensions broadcast. false when an argument failed
// or the mapped dimensions do not broadcast (E0301).
static bool map_args(infer_t* x, vial_node_id call, const char* fname, const param_t* params, uint32_t np, const vial_node_id* args,
                     split_t* splits, T* loop) {
    *loop = vial_type_scalar(VIAL_DT_INT);
    bool ok = true;
    for (uint32_t k = 0; k < np; ++k) {
        if (!args[k]) { memset(&splits[k], 0, sizeof(splits[k])); continue; }
        const T a = x->out->types[(args[k]) - x->out->base];
        if (vial_type_is_error(&a)) { ok = false; continue; }
        if (!split(x, args[k], &a, params[k].kind, fname, params[k].name, &splits[k])) { ok = false; continue; }
        T m;
        vx_check_pairing(x, call, loop, &splits[k].loop);
        if (!vx_broadcast(loop, &splits[k].loop, &m)) {
            vx_diag_fix(x, "E0301", call, NULL, "the dimensions `%s` maps over do not broadcast: `%s` and `%s`", fname, vx_tstr(loop),
                vx_tstr(&splits[k].loop));
            return false;
        }
        loop->ndim = m.ndim;
        memcpy(loop->dims, m.dims, sizeof(m.dims));
        join_stage(loop, &splits[k].core);
        join_stage(loop, &a);
    }
    return ok;
}

// The mapped dimensions, then the core's
static bool with_loop(infer_t* x, vial_node_id call, const T* loop, T core, T* out) {
    T t = core;
    t.ndim = 0;
    for (uint8_t k = 0; k < loop->ndim; ++k) vial_type_push_dim(&t, loop->dims[k]);
    for (uint8_t k = 0; k < core.ndim; ++k) {
        if (!vial_type_push_dim(&t, core.dims[k])) {
            vx_diag_fix(x, "E0308", call, NULL, "the result would have 7 dimensions; the limit is 6");
            return false;
        }
    }
    join_stage(&t, loop);
    *out = t;
    return true;
}

static vial_value_t value(infer_t* x, vial_node_id n) { return n ? vx_value_of(x, n) : (vial_value_t){0}; }

// ### THE BUILT-INS ###

// weights=, the same everywhere: 'mass', None, or one number per point, float[n]. An array pairs with the points of
// one set or one group, so it does not go with an array of sets, whose sizes may differ.
bool vx_weights_ok(infer_t* x, vial_node_id n, const char* fname, const T* points) {
    if (!n) return true;
    const vial_value_t w = value(x, n);
    const T wt = x->out->types[(n) - x->out->base];
    if (vial_type_is_error(&wt)) return false;
    if ((w.kind == VIAL_VAL_STR && md_str_eq(w.s, MD_STR_LIT("mass"))) || wt.dtype == VIAL_DT_NONE) return true;
    const bool num = wt.dtype == VIAL_DT_FLOAT || wt.dtype == VIAL_DT_FLOAT64 || wt.dtype == VIAL_DT_INT || wt.dtype == VIAL_DT_BOOL;
    if (!num || wt.ndim != 1) {
        vx_diag_fix(x, "E0313", n, NULL, "weights= takes 'mass', None, or one number per point, float[n]; this is %s", vx_tstr(&wt));
        return false;
    }
    if (points && points->dtype == VIAL_DT_SET && points->ndim) {
        vx_diag_fix(x, "E0313", n, NULL, "an array of weights pairs with the points of one set, and `%s` is given %s; weights='mass' weighs "
            "each set's particles", fname, vx_tstr(points));
        return false;
    }
    return true;
}

static T call_com(infer_t* x, vial_node_id call, const char* fname, vial_node_id s_node, vial_node_id weights_node) {
    static const param_t params[] = {{"s", VK_POINTS, true}, {"weights", VK_WHOLE, false}};
    vial_node_id args[2] = {s_node, weights_node};
    if (!s_node && !bind(x, call, fname, params, 2, args)) return err();
    if (!vx_weights_ok(x, args[1], fname, args[0] ? &x->out->types[(args[0]) - x->out->base] : NULL)) return err();
    split_t sp[2];
    T loop;
    if (!map_args(x, call, fname, params, 2, args, sp, &loop)) return err();
    T core = length();
    vial_type_push_dim(&core, vial_extent_static(3));
    T t;
    return with_loop(x, call, &loop, core, &t) ? t : err();
}

// weight(p, weights='mass'): one weight per point of p, as weights= means it everywhere: the particles' masses for
// 'mass', ones for None, or the array given, one number per point. What the prelude's defs weigh with.
static T call_weight(infer_t* x, vial_node_id call) {
    static const param_t params[] = {{"p", VK_WHOLE, true}, {"weights", VK_WHOLE, false}};
    vial_node_id args[2];
    if (!bind(x, call, "weight", params, 2, args)) return err();
    const T p = x->out->types[(args[0]) - x->out->base];
    if (vial_type_is_error(&p)) return err();
    const bool coords = is_float(&p) && p.ndim == 2 && p.dims[1].kind == VIAL_EXT_STATIC && p.dims[1].n == 3;
    if (!(p.dtype == VIAL_DT_SET && p.ndim == 0) && !coords) {
        vx_diag_fix(x, "E0313", args[0], NULL, "`weight` takes one set, or one group of points, float[n][3]; this is %s", vx_tstr(&p));
        return err();
    }
    if (!vx_weights_ok(x, args[1], "weight", &p)) return err();
    const T wt = args[1] ? x->out->types[(args[1]) - x->out->base] : vial_type_scalar(VIAL_DT_STR);
    if (wt.ndim == 1) {
        // The array itself, evaluated when its points are: its count is checked against theirs
        T t = wt;
        join_stage(&t, &p);
        return t;
    }
    T t = vial_type_scalar(VIAL_DT_FLOAT);
    if (wt.dtype == VIAL_DT_STR) { t.unit_kind = VIAL_UNIT_KNOWN; t.unit = unit_named("u"); }
    t.stage = p.stage;
    vial_type_push_dim(&t, coords ? p.dims[0] : particle_extent(x, &p, args[0]));
    return t;
}

// mass, charge, element, name, bfactor, and the values of the keywords of particle() that are one per particle (kind,
// type, hybridization, aromatic, metallic, hydrogens, formal_charge): one value per particle of a set
static T call_property(infer_t* x, vial_node_id call, md_str_t name) {
    static const param_t params[] = {{"s", VK_WHOLE, true}};
    vial_node_id args[1];
    char fname[16];
    snprintf(fname, sizeof(fname), "%.*s", (int)name.len, name.ptr);
    if (!bind(x, call, fname, params, 1, args)) return err();
    const T s = x->out->types[(args[0]) - x->out->base];
    if (vial_type_is_error(&s)) return err();
    if (s.dtype != VIAL_DT_SET) {
        vx_diag_fix(x, "E0313", args[0], NULL, "`%s` takes a set; this is %s", fname, vx_tstr(&s));
        return err();
    }
    if (s.ndim) {
        char ex[VIAL_EXCERPT_MAX + 4], buf[256], pre[32];
        excerpt(ex, sizeof(ex), x, args[0]);
        snprintf(pre, sizeof(pre), "%s(particle(", fname);
        const char* fix = fix_around(buf, sizeof(buf), x, args[0], pre, "))");
        vx_diag_fix(x, "E0318", args[0], fix, "`%s` holds sets whose sizes may differ; their particles' %s%s do not form one array", ex, fname,
            fname[strlen(fname) - 1] == 's' ? "es" : "s");
        return err();
    }
    const bool str = md_str_eq(name, MD_STR_LIT("element")) || md_str_eq(name, MD_STR_LIT("name")) || md_str_eq(name, MD_STR_LIT("kind")) ||
                     md_str_eq(name, MD_STR_LIT("type")) || md_str_eq(name, MD_STR_LIT("hybridization"));
    const bool boolean = md_str_eq(name, MD_STR_LIT("aromatic")) || md_str_eq(name, MD_STR_LIT("metallic"));
    const bool integer = md_str_eq(name, MD_STR_LIT("hydrogens")) || md_str_eq(name, MD_STR_LIT("formal_charge"));
    T t = vial_type_scalar(str ? VIAL_DT_STR : boolean ? VIAL_DT_BOOL : integer ? VIAL_DT_INT : VIAL_DT_FLOAT);
    if (md_str_eq(name, MD_STR_LIT("mass")))    t.unit = unit_named("u");
    if (md_str_eq(name, MD_STR_LIT("charge")))  t.unit = unit_named("e");
    if (md_str_eq(name, MD_STR_LIT("type")) && vx_no_ff_types(x)) { vx_report_no_ff_types(x, call); return err(); }
    if (md_str_eq(name, MD_STR_LIT("bfactor"))) {
        t.unit = md_unit_mul(unit_named("angstrom"), unit_named("angstrom"));
        // The B-factors the file gives, as md_pdb and md_mmcif publish them; an atom it gives none (NAN) is missing
        const float* b = x->sys ? md_attribute_view(md_attributes_find(&x->sys->sys->attributes, MD_STR_LIT("atom/b_factor")),
            MD_ATTRIBUTE_TYPE_F32, 1, 1) : NULL;
        if (x->sys && !b) {
            vx_diag_fix(x, "E0208", call, NULL, "the data gives no B-factors; they come from a PDB or mmCIF file, and a column "
                "where every atom has the same value is not kept");
            return err();
        }
        bool gaps = !b;
        for (uint32_t i = 0; b && !gaps && i < x->sys->num_atoms; ++i) gaps = isnan(b[i]);
        if (gaps) t.flags |= VIAL_TYPE_MISSING;
    }
    t.stage = s.stage;
    vial_type_push_dim(&t, particle_extent(x, &s, args[0]));
    return t;
}

static T call_displacement(infer_t* x, vial_node_id call) {
    static const param_t params[] = {{"a", VK_POINT, true}, {"b", VK_POINT, true}};
    vial_node_id args[2];
    split_t sp[2];
    T loop;
    if (!bind(x, call, "displacement", params, 2, args) || !map_args(x, call, "displacement", params, 2, args, sp, &loop)) return err();
    T core = length();
    vial_type_push_dim(&core, vial_extent_static(3));
    T t;
    return with_loop(x, call, &loop, core, &t) ? t : err();
}

// angle(a, b, c) and dihedral(a, b, c, d) on points, or on one argument whose last two dimensions are [n][3], or an
// array of one-particle sets whose last dimension is n
static T call_angle(infer_t* x, vial_node_id call, bool dihedral) {
    const char* fname = dihedral ? "dihedral" : "angle";
    const uint32_t n = dihedral ? 4 : 3;
    static const param_t params4[] = {{"a", VK_POINT, true}, {"b", VK_POINT, true}, {"c", VK_POINT, true}, {"d", VK_POINT, true}};
    vx_record_sig(x, call, params4, n);     // what completion offers while the call is being written
    uint32_t num_pos = 0;
    for (uint32_t i = 1; i < vx_num_children(x, call); ++i) num_pos += vx_child(x, call, i) && vx_kind(x, vx_child(x, call, i)) != VIAL_N_KWARG;
    T loop;
    if (num_pos == 1) {
        static const param_t one[] = {{"points", VK_WHOLE, true}};
        vial_node_id arg;
        if (!bind(x, call, fname, one, 1, &arg)) return err();
        const T a = x->out->types[(arg) - x->out->base];
        if (vial_type_is_error(&a)) return err();
        loop = vial_type_scalar(VIAL_DT_INT);
        const bool rows = is_float(&a) && a.ndim >= 2 && last_is(&a, 3) && a.dims[a.ndim - 2].kind == VIAL_EXT_STATIC && a.dims[a.ndim - 2].n == n;
        const bool sets = a.dtype == VIAL_DT_SET && (a.flags & VIAL_TYPE_ONE_PARTICLE) && last_is(&a, n);
        if (!rows && !sets && a.dtype == VIAL_DT_SET && a.ndim == 0) {
            // One set of the particles: it has no order, they are in the system's, which says nothing of the vertex
            const md_str_t s = vx_text(x, arg);
            vx_diag_fix(x, "E0313", arg, NULL, "`%s` takes its points in order, and a set has none; list its particles %s, %.*s[[%s]]", fname,
                dihedral ? "with the axis second and third" : "with the vertex second", (int)s.len, s.ptr, dihedral ? "i, j, k, l" : "i, j, k");
            return err();
        }
        if (!rows && !sets) {
            vx_diag_fix(x, "E0313", arg, NULL, "`%s` takes %u points, or one array of them, float[%u][3] or set[%u] of single particles; this is %s",
                fname, n, n, n, vx_tstr(&a));
            return err();
        }
        for (uint32_t k = 0; k + (rows ? 2u : 1u) < (uint32_t)a.ndim; ++k) vial_type_push_dim(&loop, a.dims[k]);
        join_stage(&loop, &a);
        if (sets) loop.stage = loop.stage < VIAL_STAGE_FRAME ? VIAL_STAGE_FRAME : loop.stage;
    } else {
        if (num_pos != n && num_pos != 0) {
            for (uint32_t i = 1; i < vx_num_children(x, call); ++i) if (vx_child(x, call, i)) vx_infer(x, vx_child(x, call, i));
            vx_diag_fix(x, "E0204", call, NULL, "`%s` takes %u points; it got %u", fname, n, num_pos);
            return err();
        }
        vial_node_id args[4];
        split_t sp[4];
        if (!bind(x, call, fname, params4, n, args) || !map_args(x, call, fname, params4, n, args, sp, &loop)) return err();
    }
    T core = vial_type_scalar(VIAL_DT_FLOAT);
    core.unit = unit_named("deg");
    if (dihedral) {
        core.flags |= VIAL_TYPE_PERIODIC;
        core.period_beg = -180.0f; core.period_end = 180.0f; core.seam = 180.0f;
    }
    T t;
    return with_loop(x, call, &loop, core, &t) ? t : err();
}

// backbone_angles(r): of the residue each set of r is in, its phi, psi and omega in a frame, float[3] °, each missing
// where the residue has none (md_backbone_segment_dihedrals): phi at the start of a strand or after a gap, psi and
// omega at its end or before one, all three of a residue of no protein backbone or of a CA trace
static T call_backbone_angles(infer_t* x, vial_node_id call) {
    static const param_t params[] = {{"r", VK_SET, true}};
    vial_node_id args[1];
    if (!bind(x, call, "backbone_angles", params, 1, args)) return err();
    split_t sp[1];
    T loop;
    if (!map_args(x, call, "backbone_angles", params, 1, args, sp, &loop)) return err();
    // A set stands for its residue, so it is within one, where the sets are known
    const vial_value_t v = vx_value_of(x, args[0]);
    if (v.kind == VIAL_VAL_SETS && x->sys) {
        for (uint32_t i = 0; i < v.sets->count; ++i) {
            const uint32_t* it = vial_sets_items(v.sets, i);
            const uint32_t n = vial_sets_size(v.sets, i);
            const int32_t r0 = n ? vial_sys_atom_res(x->sys, it[0]) : -1;
            bool one = true;
            for (uint32_t j = 1; j < n && one; ++j) one = vial_sys_atom_res(x->sys, it[j]) == r0;
            if (one) continue;
            char ex[VIAL_EXCERPT_MAX + 4], buf[256];
            excerpt(ex, sizeof(ex), x, args[0]);
            const char* fix = fix_around(buf, sizeof(buf), x, args[0], "backbone_angles(residue(", "))");
            vx_diag_fix(x, "E0313", args[0], fix, "`backbone_angles` takes residues, a set within one residue each, and `%s` holds particles of several", ex);
            return err();
        }
    }
    T core = vial_type_scalar(VIAL_DT_FLOAT);
    core.unit = unit_named("deg");
    core.flags |= VIAL_TYPE_PERIODIC;
    core.period_beg = -180.0f; core.period_end = 180.0f; core.seam = 180.0f;
    vial_type_push_dim(&core, vial_extent_static(3));
    core.stage = VIAL_STAGE_FRAME;
    T t;
    return with_loop(x, call, &loop, core, &t) ? t : err();
}

// pucker(r): of the ring each set of r is, (Q Å, theta °, phi °) in a frame, Cremer and Pople's, theta of a ring of six
// and the phases of a ring whose order its chemistry fixes, else missing; pseudorotation(r): (P °, tau_m °) of a
// furanose, Altona and Sundaralingam's. The phases are periodic in [0, 360), theta runs over [0, 180].
static T call_pucker(infer_t* x, vial_node_id call, bool pseudo) {
    const char* fname = pseudo ? "pseudorotation" : "pucker";
    static const param_t params[] = {{"r", VK_SET, true}};
    vial_node_id args[1];
    if (!bind(x, call, fname, params, 1, args)) return err();
    split_t sp[1];
    T loop;
    if (!map_args(x, call, fname, params, 1, args, sp, &loop)) return err();
    // Rings, where the sets are known: the conventions are of a ring's atoms in their order around it
    const vial_value_t v = vx_value_of(x, args[0]);
    if (v.kind == VIAL_VAL_SETS && v.sets->level != VIAL_LEVEL_RING) {
        char ex[VIAL_EXCERPT_MAX + 4], buf[256], pre[32];
        excerpt(ex, sizeof(ex), x, args[0]);
        snprintf(pre, sizeof(pre), "%s(ring(", fname);
        const char* fix = fix_around(buf, sizeof(buf), x, args[0], pre, "))");
        vx_diag_fix(x, "E0313", args[0], fix, "`%s` takes rings, as ring() gives them, and `%s` is no ring", fname, ex);
        return err();
    }
    T q = length();
    T ang = vial_type_scalar(VIAL_DT_FLOAT);
    ang.unit = unit_named("deg");
    T phase = ang;
    phase.flags |= VIAL_TYPE_PERIODIC;
    phase.period_beg = 0.0f; phase.period_end = 360.0f; phase.seam = 0.0f;
    const T cores_cp[3] = {q, ang, phase};      // Q, theta, phi
    const T cores_as[2] = {phase, ang};         // P, tau_m
    const T* cores = pseudo ? cores_as : cores_cp;
    const uint32_t ne = pseudo ? 2 : 3;
    T* elems = md_alloc(x->alloc, ne * sizeof(T));
    for (uint32_t e = 0; e < ne; ++e) {
        T c = cores[e];
        c.stage = VIAL_STAGE_FRAME;
        if (!with_loop(x, call, &loop, c, &elems[e])) return err();
    }
    T t = vial_type_scalar(VIAL_DT_TUPLE);
    t.elems = elems;
    t.num_elems = ne;
    join_stage(&t, &elems[0]);
    return t;
}

// The particles of the sets of node whose van der Waals radius is no element's: atoms of no known element, which have
// the placeholder radius of element 0, where contacts by surface distance cannot know how near they come. A bead has a
// radius of its own, and a virtual site, the M of a 4 site water, none, and touches nothing as it should.
static uint32_t count_no_radius(infer_t* x, vial_node_id node, uint32_t* total) {
    const vial_value_t v = vx_value_of(x, node);
    if (v.kind != VIAL_VAL_SETS || !x->sys || !x->sys->sys) return 0;
    const md_atom_data_t* atom = &x->sys->sys->atom;
    uint32_t none = 0;
    for (uint32_t i = 0; i < (v.sets->single ? 1u : v.sets->count); ++i) {
        const uint32_t* it = vial_sets_items(v.sets, i);
        const uint32_t n = vial_sets_size(v.sets, i);
        for (uint32_t j = 0; j < n; ++j) none += md_atom_particle_kind(atom, it[j]) == MD_PARTICLE_ATOM && md_atom_atomic_number(atom, it[j]) == 0;
        *total += n;
    }
    return none;
}

// contacts(a, b=None, surface_distance=1.0, cutoff=None, bond_separation=4): per frame, of each set of a and each of b,
// whether two of their particles touch (md_contact_query), bool with the dimensions of a then of b; without b, of a with
// itself, where a set is none with itself; sets joined by a path of at most bond_separation bonds are none
static T call_contacts(infer_t* x, vial_node_id call) {
    static const param_t params[] = {{"a", VK_WHOLE, true}, {"b", VK_WHOLE, false}, {"surface_distance", VK_WHOLE, false}, {"cutoff", VK_WHOLE, false},
                                     {"bond_separation", VK_WHOLE, false}};
    vial_node_id args[5];
    if (!bind(x, call, "contacts", params, 5, args)) return err();
    T ts[5];
    for (int i = 0; i < 5; ++i) {
        ts[i] = args[i] ? x->out->types[(args[i]) - x->out->base] : vial_type_scalar(VIAL_DT_NONE);
        if (vial_type_is_error(&ts[i])) return err();
    }
    const bool self = !args[1] || ts[1].dtype == VIAL_DT_NONE;
    for (int i = 0; i < (self ? 1 : 2); ++i) {
        if (ts[i].dtype != VIAL_DT_SET || ts[i].ndim > 1 || (self && ts[i].ndim != 1)) {
            vx_diag_fix(x, "E0313", args[i], NULL, self ? "`contacts` of a with itself takes an array of sets, as residue() gives; this is %s"
                                                         : "`contacts` takes a set or an array of sets for %s; this is %s",
                self ? vx_tstr(&ts[i]) : (i ? "b" : "a"), vx_tstr(&ts[i]));
            return err();
        }
    }
    for (int i = 2; i <= 3; ++i) {
        if (args[i] && (!is_number(&ts[i]) || ts[i].dtype == VIAL_DT_BOOL || ts[i].ndim ||
                        (ts[i].unit_kind == VIAL_UNIT_KNOWN && !md_unit_base_equal(ts[i].unit, unit_named("angstrom"))))) {
            vx_diag_fix(x, "E0313", args[i], NULL, "`%s` is one length; this is %s", params[i].name, vx_tstr(&ts[i]));
            return err();
        }
    }
    if (args[2] && args[3]) {
        vx_diag_fix(x, "E0313", args[3], NULL, "`surface_distance` and `cutoff` are two ways of saying when sets touch, between the van der Waals "
                                               "surfaces of their particles or between their centres: give one");
        return err();
    }
    uint32_t bond_sep = 4;
    if (args[4]) {
        const vial_value_t v = value(x, args[4]);
        if (ts[4].dtype != VIAL_DT_INT || ts[4].ndim || v.kind != VIAL_VAL_INT || v.i < 0 || v.i > 254) {
            char what[32];
            if (v.kind == VIAL_VAL_INT) snprintf(what, sizeof(what), "%lld", (long long)v.i);
            vx_diag_fix(x, "E0313", args[4], NULL, "`bond_separation` is a count of bonds, 0 to 254, known when compiling; this is %s",
                v.kind == VIAL_VAL_INT ? what : vx_tstr(&ts[4]));
            return err();
        }
        bond_sep = (uint32_t)v.i;
    }
    // Without bonds, nothing is separated by them: neighbours along a chain touch, as coarse-grained beads of a system
    // read without its topology do
    if (bond_sep && x->sys && x->sys->sys && x->sys->sys->bond.count == 0) {
        vx_diag_fix(x, "W0611", call, NULL, "the system has no bonds, so bond_separation leaves nothing out: neighbours along a chain are in contact");
    }
    // By surface distance, a particle needs a radius of its own
    if (!args[3]) {
        uint32_t total = 0;
        uint32_t none = count_no_radius(x, args[0], &total);
        if (!self) none += count_no_radius(x, args[1], &total);
        if (none) {
            vx_diag_fix(x, "W0610", call, NULL, "%u of the %u particles are of no element known, so their van der Waals radius is a "
                                               "placeholder of %.1f Å; `cutoff=` counts a contact between particle centres", none, total,
                                               (double)md_atomic_number_vdw_radius(0));
        }
    }
    // Hover says what touching is: between surfaces or centres, and within what, when it is known in Å
    {
        const int i = args[3] ? 3 : 2;
        const char* what = i == 3 ? "particle centres" : "van der Waals surfaces";
        vial_note_t note = {.node = call};
        const vial_value_t v = args[i] ? value(x, args[i]) : (vial_value_t){.kind = VIAL_VAL_FLOAT, .f = 1.0};
        const bool in_a = !args[i] || ts[i].unit_kind != VIAL_UNIT_KNOWN || md_unit_equal(ts[i].unit, unit_named("angstrom"));
        const double d = v.kind == VIAL_VAL_INT ? (double)v.i : v.f;
        if ((v.kind == VIAL_VAL_FLOAT || v.kind == VIAL_VAL_INT) && in_a) snprintf(note.text, sizeof(note.text), "%s within %g Å", what, d);
        else snprintf(note.text, sizeof(note.text), "between %s", what);
        md_array_push(x->out->notes, note, x->alloc);
    }
    T t = vial_type_scalar(VIAL_DT_BOOL);
    for (uint8_t k = 0; k < ts[0].ndim; ++k) vial_type_push_dim(&t, ts[0].dims[k]);
    const T* tb = self ? &ts[0] : &ts[1];
    for (uint8_t k = 0; k < tb->ndim; ++k) vial_type_push_dim(&t, tb->dims[k]);
    t.stage = VIAL_STAGE_FRAME;
    for (int i = 0; i < 4; ++i) if (ts[i].stage > t.stage) t.stage = ts[i].stage;
    return t;
}

// The descriptions of a points core's point dimension and of the mapped ones, for W0608
static bool shares_units(const split_t* p, const split_t* q) {
    uint32_t dp[VIAL_MAX_DIMS + 1], nq = 0;
    uint32_t n = 0;
    for (uint8_t k = 0; k < p->loop.ndim; ++k) if (p->loop.dims[k].desc) dp[n++] = p->loop.dims[k].desc;
    if (p->core.ndim >= 2 && p->core.dims[0].desc) dp[n++] = p->core.dims[0].desc;
    const uint32_t want = q->core.ndim >= 2 ? q->core.dims[0].desc : 0;
    (void)nq;
    for (uint32_t i = 0; i < n && want; ++i) if (dp[i] == want) return true;
    return false;
}

static T call_pair(infer_t* x, vial_node_id call, bool closest) {
    const char* fname = closest ? "closest_pair" : "farthest_pair";
    static const param_t params[] = {{"p", VK_POINTS, true}, {"q", VK_POINTS, true}, {"distinct", VK_WHOLE, false}};
    vial_node_id args[3];
    split_t sp[3];
    T loop;
    if (!bind(x, call, fname, params, 3, args) || !map_args(x, call, fname, params, 3, args, sp, &loop)) return err();
    bool distinct = false;
    if (args[2]) {
        const vial_value_t v = value(x, args[2]);
        if (v.kind != VIAL_VAL_BOOL) {
            vx_diag_fix(x, "E0313", args[2], NULL, "`distinct` is True or False, known when compiling");
            return err();
        }
        distinct = v.b;
    }
    if (closest && !distinct && shares_units(&sp[0], &sp[1])) {
        const md_str_t t = vx_text(x, call);
        char fix[160] = "";
        if (t.len > 1 && t.len < 120 && t.ptr[t.len - 1] == ')') snprintf(fix, sizeof(fix), "%.*s, distinct=True)", (int)(t.len - 1), t.ptr);
        vx_diag_fix(x, "W0608", call, fix[0] ? fix : NULL, "`%s` pairs every point with itself, so the shortest distance is zero; distinct=True leaves those pairs out", fname);
    }
    T d = length();
    T i = vial_type_scalar(VIAL_DT_INT);
    T* elems = md_alloc(x->alloc, 3 * sizeof(T));
    if (!with_loop(x, call, &loop, d, &elems[0]) || !with_loop(x, call, &loop, i, &elems[1])) return err();
    elems[2] = elems[1];
    T t = vial_type_scalar(VIAL_DT_TUPLE);
    t.elems = elems;
    t.num_elems = 3;
    join_stage(&t, &elems[0]);
    return t;
}

static T call_fit(infer_t* x, vial_node_id call) {
    static const param_t params[] = {{"p", VK_POINTS, true}, {"ref", VK_POINTS, true}, {"on", VK_WHOLE, false}, {"weights", VK_WHOLE, false}};
    vial_node_id args[4];
    split_t sp[4];
    T loop;
    if (!bind(x, call, "fit", params, 4, args) || !map_args(x, call, "fit", params, 4, args, sp, &loop)) return err();
    if (args[2]) {
        const T on = x->out->types[(args[2]) - x->out->base];
        if (on.dtype != VIAL_DT_SET && on.dtype != VIAL_DT_NONE) {
            vx_diag_fix(x, "E0313", args[2], NULL, "`on` takes a set or None; this is %s", vx_tstr(&on));
            return err();
        }
    }
    if (!vx_weights_ok(x, args[3], "fit", &x->out->types[(args[0]) - x->out->base])) return err();
    T core = sp[0].core;
    core.stage = core.stage < VIAL_STAGE_FRAME ? VIAL_STAGE_FRAME : core.stage;
    // Points are taken in Å, as geometry computes them, so the positions it gives are in Å
    if (core.unit_kind == VIAL_UNIT_KNOWN && md_unit_base_equal(core.unit, unit_named("angstrom"))) core.unit = unit_named("angstrom");
    T t;
    if (!with_loop(x, call, &loop, core, &t)) return err();
    join_stage(&t, &sp[1].core);
    return t;
}

bool vx_call_geom(infer_t* x, vial_node_id call, const vial_builtin_t* b, T* out) {
    const md_str_t name = md_str_from_cstr(b->name);
    if (md_str_eq(name, MD_STR_LIT("com")))          { *out = call_com(x, call, "com", 0, 0); return true; }
    if (md_str_eq(name, MD_STR_LIT("weight")))       { *out = call_weight(x, call); return true; }
    if (md_str_eq(name, MD_STR_LIT("mass")) || md_str_eq(name, MD_STR_LIT("charge")) || md_str_eq(name, MD_STR_LIT("element")) ||
        md_str_eq(name, MD_STR_LIT("name")) || md_str_eq(name, MD_STR_LIT("bfactor")) || md_str_eq(name, MD_STR_LIT("kind")) ||
        md_str_eq(name, MD_STR_LIT("type")) || md_str_eq(name, MD_STR_LIT("hybridization")) || md_str_eq(name, MD_STR_LIT("aromatic")) ||
        md_str_eq(name, MD_STR_LIT("metallic")) || md_str_eq(name, MD_STR_LIT("hydrogens")) || md_str_eq(name, MD_STR_LIT("formal_charge"))) { *out = call_property(x, call, name); return true; }
    if (md_str_eq(name, MD_STR_LIT("displacement")))  { *out = call_displacement(x, call); return true; }
    if (md_str_eq(name, MD_STR_LIT("angle")))         { *out = call_angle(x, call, false); return true; }
    if (md_str_eq(name, MD_STR_LIT("dihedral")))      { *out = call_angle(x, call, true); return true; }
    if (md_str_eq(name, MD_STR_LIT("backbone_angles"))) { *out = call_backbone_angles(x, call); return true; }
    if (md_str_eq(name, MD_STR_LIT("pucker")))        { *out = call_pucker(x, call, false); return true; }
    if (md_str_eq(name, MD_STR_LIT("contacts")))      { *out = call_contacts(x, call); return true; }
    if (md_str_eq(name, MD_STR_LIT("pseudorotation"))) { *out = call_pucker(x, call, true); return true; }
    if (md_str_eq(name, MD_STR_LIT("closest_pair")))  { *out = call_pair(x, call, true); return true; }
    if (md_str_eq(name, MD_STR_LIT("farthest_pair"))) { *out = call_pair(x, call, false); return true; }
    if (md_str_eq(name, MD_STR_LIT("fit")))           { *out = call_fit(x, call); return true; }
    return false;
}

bool vx_attr_geom(infer_t* x, vial_node_id attr, vial_node_id on, const T* a, md_str_t name, T* out) {
    if (md_str_eq(name, MD_STR_LIT("com"))) {
        // s.com is com(s)
        vx_infer(x, on);
        *out = call_com(x, attr, "com", on, 0);
        return true;
    }
    if (a->dtype != VIAL_DT_SET) return false;
    const bool comp = md_str_eq(name, MD_STR_LIT("x")) || md_str_eq(name, MD_STR_LIT("y")) || md_str_eq(name, MD_STR_LIT("z"));
    if (!comp && !md_str_eq(name, MD_STR_LIT("xyz"))) return false;     // an unknown name is E0201, from name resolution
    T t;
    if (!positions_of(x, on, a, attr, &t)) { *out = err(); return true; }
    if (comp) t.ndim -= 1;
    *out = t;
    return true;
}
