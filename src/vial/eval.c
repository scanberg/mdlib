// The public evaluation API (md_vial.h): a program evaluated over one run with the interpreter, its published values
// made attributes.

#include "interp.h"
#include "check.h"
#include "infer.h"
#include "accum.h"

#include <md_system.h>
#include <md_run.h>
#include <md_attributes.h>
#include <md_edr.h>
#include <md_element.h>
#include <md_point_cloud.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_common.h>
#include <core/md_executor.h>
#include <core/md_hash.h>
#include <core/md_pair_frames.h>

#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <string.h>

// A worker's own reader of the run, and view of the system
typedef struct eval_worker_t {
    struct md_vial_eval_t*      e;
    md_allocator_i*             arena;      // its own: workers allocate at once
    vial_sys_t                  vs;
    md_system_extract_t*        ex;
    md_system_state_t           state;
} eval_worker_t;

// An output taken over from an earlier evaluation: its attribute as that one published it, renamed
typedef struct eval_held_t {
    md_attribute_desc_t desc;
    char                path[192];
} eval_held_t;

// A matrix of truths per frame, kept as the frames each entry is true in rather than as an attribute: its own, or one
// taken over, a copy of the earlier evaluation's
typedef struct eval_pairs_t {
    md_str_t            name;       // in the arena
    md_pair_frames_t*   pf;         // from the heap
    bool                held;
} eval_pairs_t;

struct md_vial_eval_t {
    md_allocator_i*             arena;
    const md_vial_program_t*    prog;
    const vial_ir_t*            ir;
    const md_system_t*          sys;
    md_str_t                       run;
    vial_sys_t                  vs;
    vial_interp_t               in;
    md_system_extract_t*        ex;
    md_system_state_t           state;
    double*                     times;      // the run's time axis, in ps where it has a unit
    int64_t                     num_frames;
    volatile uint64_t           stop;
    md_attributes_t             attributes;
    md_vial_diagnostic_t*       diags;      // md_array
    volatile uint64_t           done;       // md_vial_eval_run finished every frame: its values may be read
    eval_held_t*                held;       // md_array: outputs taken over, published as they were
    md_attribute_id_t*          streamed;   // md_array: outputs written as frames finish (decided 31 October)
    // Matrices of truths per frame, by output name: an md_array with room for every output from the start, so that it
    // never moves, and num_pairs of it published, each after it is whole. Looked up from any thread (md_vial_eval_pairs),
    // also while a run adds to it.
    eval_pairs_t*               pairs;
    volatile uint64_t           num_pairs;
    // Frames on several threads: one interpreter and one reader each
    vial_interp_t*              workers;
    eval_worker_t*              readers;
    size_t                      num_readers;
    size_t                      num_workers;
    const md_executor_t*        executor;
};

// The matrix of truths per frame kept for output name, or NULL
static eval_pairs_t* eval_pairs_of(const md_vial_eval_t* e, md_str_t name) {
    const size_t n = (size_t)md_atomic_load64(&e->num_pairs);
    for (size_t i = 0; i < n; ++i) if (md_str_eq(e->pairs[i].name, name)) return &e->pairs[i];
    return NULL;
}

// One more, published once whole
static eval_pairs_t* add_pairs(md_vial_eval_t* e, eval_pairs_t np) {
    const size_t n = md_array_size(e->pairs);
    if (n >= md_array_capacity(e->pairs)) return NULL;
    md_array_push_no_grow(e->pairs, np);
    md_atomic_store64(&e->num_pairs, n + 1);
    return &e->pairs[n];
}

const md_pair_frames_t* md_vial_eval_pairs(const md_vial_eval_t* e, md_str_t name) {
    const eval_pairs_t* ep = e ? eval_pairs_of(e, name) : NULL;
    return ep ? ep->pf : NULL;
}

// The run's time axis, <run>/time, in ps where it has a unit, and its number of frames; NULL and 0 when it has none
static double* run_times(const md_system_t* sys, md_str_t run, md_allocator_i* alloc, int64_t* num_frames) {
    *num_frames = 0;
    char path[256];
    snprintf(path, sizeof(path), "%.*s/time", (int)run.len, run.ptr);
    const md_attribute_t* time = md_attributes_find(&sys->attributes, md_str_from_cstr(path));
    if (!time || time->format.rank < 1) return NULL;
    const int64_t n = time->format.shape[0];
    double* times = md_alloc(alloc, (n ? n : 1) * sizeof(double));
    double f;
    const md_unit_t unit = !md_unit_is_none(time->unit) && md_unit_conversion_factor(&f, time->unit, md_unit_picosecond()) ? md_unit_picosecond() : time->unit;
    if (md_attribute_extract_f64(times, (size_t)n, &sys->attributes, time, md_attribute_slice_all(), unit) != (size_t)n) {
        for (int64_t i = 0; i < n; ++i) times[i] = (double)i;
    }
    *num_frames = n;
    return times;
}

static void publish_ranges(md_vial_eval_t* e);
static void publish_held(md_vial_eval_t* e);
static vial_summary_t* summary_attrs(md_vial_eval_t* e, md_str_t name, const vial_type_t* t, uint32_t inner);

static bool read_frame(md_vial_eval_t* e, md_system_extract_t** ex, md_system_state_t* state, md_allocator_i* alloc, int64_t index, vial_frame_t* out) {
    if (index < 0 || index >= e->num_frames) return false;
    if (!*ex) {
        const md_str_t paths[] = {MD_STR_LIT("atom/position"), MD_STR_LIT("unitcell")};
        *ex = md_system_extract_begin(e->sys, e->run, paths, 2, alloc);
        if (!*ex) return false;
    }
    if (!md_system_extract_frame(*ex, index, state)) return false;
    *out = (vial_frame_t){.xyz = (const float*)state->xyz, .num_atoms = state->num_atoms, .cell = state->unitcell, .index = index,
                          .time = e->times ? e->times[index] : (double)index};
    return true;
}

static bool load_frame(void* user, int64_t index, vial_frame_t* out) {
    md_vial_eval_t* e = user;
    return read_frame(e, &e->ex, &e->state, e->arena, index, out);
}

static bool worker_load_frame(void* user, int64_t index, vial_frame_t* out) {
    eval_worker_t* w = user;
    return read_frame(w->e, &w->ex, &w->state, w->arena, index, out);
}

// A reader belongs to one thread at a time, and a worker moves between threads: it ends its reader when a thread is
// done with it, and the next thread begins one
static void worker_release(void* user) {
    eval_worker_t* w = user;
    if (w->ex) { md_system_extract_end(w->ex); w->ex = NULL; }
}

static void main_release(void* user) {
    md_vial_eval_t* e = user;
    if (e->ex) { md_system_extract_end(e->ex); e->ex = NULL; }
}

// The output of prev that out is taken over from: one computed alike, the one of the same name first. NULL for none.
static const md_vial_output_t* held_from(const md_vial_eval_t* prev, const md_vial_output_t* out) {
    if (!prev || !md_atomic_load64(&prev->done) || !out->fingerprint || out->selection) return NULL;
    const md_vial_output_t* po;
    const size_t np = md_vial_outputs(prev->prog, &po);
    const md_vial_output_t* any = NULL;
    for (size_t i = 0; i < np; ++i) {
        if (po[i].fingerprint != out->fingerprint || po[i].selection) continue;
        if (md_str_eq(po[i].name, out->name)) return &po[i];
        if (!any) any = &po[i];
    }
    return any;
}

bool md_vial_eval_plan(md_vial_plan_t* out, size_t cap, const md_vial_eval_t* prev, const md_vial_program_t* prog, size_t num_frames) {
    const md_vial_output_t* o;
    const size_t n = md_vial_outputs(prog, &o);
    if (!prog || cap < n) return false;
    const md_vial_output_t* po = NULL;
    const size_t np = prev ? md_vial_outputs(prev->prog, &po) : 0;
    const bool same_run = prev && (size_t)prev->num_frames == num_frames;
    for (size_t i = 0; i < n; ++i) {
        const md_vial_output_t* h = same_run ? held_from(prev, &o[i]) : NULL;
        md_vial_plan_t p = {.status = MD_VIAL_PLAN_NEW};
        if (h) {
            p.status = MD_VIAL_PLAN_HELD;
            p.from = h->name;
            p.num_frames = (uint32_t)num_frames;
        } else {
            for (size_t k = 0; k < np; ++k) if (md_str_eq(po[k].name, o[i].name)) p.status = MD_VIAL_PLAN_CHANGED;
            p.num_pending = o[i].stage == MD_VIAL_STAGE_STATIC ? 0 : (uint32_t)num_frames;
        }
        out[i] = p;
    }
    return true;
}

md_vial_eval_t* md_vial_eval_create(const md_vial_program_t* prog, const md_vial_eval_desc_t* desc, md_allocator_i* alloc) {
    return md_vial_eval_create_from(NULL, prog, desc, alloc);
}

md_vial_eval_t* md_vial_eval_create_from(const md_vial_eval_t* prev, const md_vial_program_t* prog, const md_vial_eval_desc_t* desc, md_allocator_i* alloc) {
    if (!prog || !desc || !desc->sys) return NULL;
    const vial_ir_t* ir = md_vial__run_ir(prog);
    if (!ir) return NULL;
    const md_vial_diagnostic_t* d;
    const size_t nd = md_vial_diagnostics(prog, &d);
    for (size_t i = 0; i < nd; ++i) if (d[i].severity == MD_VIAL_SEVERITY_ERROR) return NULL;
    md_allocator_i* arena = md_arena_allocator_create(alloc, MD_MEGABYTES(1));
    if (!arena) return NULL;
    md_vial_eval_t* e = md_alloc(arena, sizeof(md_vial_eval_t));
    memset(e, 0, sizeof(*e));
    e->arena = arena;
    e->prog = prog;
    e->ir = ir;
    md_array_ensure(e->pairs, md_array_size(ir->outputs) + 1, arena);
    e->sys = desc->sys;
    e->run = md_alloc_str(arena, desc->run);
    e->attributes.alloc = arena;
    // The run's frames, and their times
    e->times = run_times(desc->sys, e->run, arena, &e->num_frames);
    e->state = (md_system_state_t){.alloc = arena};
    md_system_state_init(&e->state, desc->sys->atom.count);
    vial_sys_init(&e->vs, desc->sys, arena);
    if (!vial_interp_init(&e->in, ir, &e->vs, desc->sys, alloc)) { md_arena_allocator_destroy(arena); return NULL; }
    e->in.run = e->run;
    // What an earlier evaluation of the same run holds: those outputs are published as it published them, and only
    // the others are computed
    if (prev && prev->num_frames == e->num_frames && md_str_eq(prev->run, e->run)) {
        const md_vial_output_t* o;
        const size_t n = md_vial_outputs(prog, &o);
        vial_ssa_t* roots = NULL;
        for (size_t i = 0; i < n; ++i) {
            const md_vial_output_t* h = held_from(prev, &o[i]);
            // A matrix of truths per frame: a copy of the frames prev kept of each entry
            const eval_pairs_t* pp = h ? eval_pairs_of(prev, h->name) : NULL;
            md_pair_frames_t* pf = pp ? md_pair_frames_copy(pp->pf, md_get_heap_allocator()) : NULL;
            if (pf) {
                const eval_pairs_t np = {.name = md_alloc_str(arena, o[i].name), .pf = pf, .held = true};
                if (!add_pairs(e, np)) md_pair_frames_free(pf);
                continue;
            }
            const md_attribute_t* at = NULL;
            char from[160] = "";
            if (h) {
                snprintf(from, sizeof(from), "script/%.*s", (int)h->name.len, h->name.ptr);
                at = md_attributes_find(&prev->attributes, md_str_from_cstr(from));
            }
            if (at && at->data) {
                eval_held_t hd = {0};
                snprintf(hd.path, sizeof(hd.path), "script/%.*s", (int)o[i].name.len, o[i].name.ptr);
                const size_t bytes = md_attribute_byte_size(&at->format);
                void* data = md_alloc(arena, bytes ? bytes : 1);
                memcpy(data, at->data, bytes);
                hd.desc = (md_attribute_desc_t){.format = at->format, .flags = at->flags, .unit = at->unit,
                                                .label = md_alloc_str(arena, o[i].name), .data = data, .byte_size = bytes};
                md_array_push(e->held, hd, arena);
                // And its summary, and a distribution's bin range, as they were
                static const char* leaf[4] = {"/mean", "/variance", "/extent", "/range"};
                for (int s = 0; s < 4; ++s) {
                    char sfrom[192];
                    snprintf(sfrom, sizeof(sfrom), "%s%s", from, leaf[s]);
                    const md_attribute_t* sa = md_attributes_find(&prev->attributes, md_str_from_cstr(sfrom));
                    if (!sa || !sa->data) continue;
                    eval_held_t sh = {0};
                    snprintf(sh.path, sizeof(sh.path), "%s%s", hd.path, leaf[s]);
                    const size_t sb = md_attribute_byte_size(&sa->format);
                    void* sd = md_alloc(arena, sb ? sb : 1);
                    memcpy(sd, sa->data, sb);
                    sh.desc = (md_attribute_desc_t){.format = sa->format, .flags = sa->flags, .unit = sa->unit, .label = hd.desc.label,
                                                    .data = sd, .byte_size = sb};
                    md_array_push(e->held, sh, arena);
                }
                continue;
            }
        }
        // What is live: every output but the hidden ones, the selections and those taken over. A selection is not
        // the evaluation's: it publishes none (attr_type), and a filter reads it from the program. Left live, a
        // script with a selection was never done when everything else was taken over, and had no frames to run to
        // become so
        const size_t num_held = md_array_size(e->held) + md_array_size(e->pairs);
        for (size_t k = 0; num_held && k < md_array_size(ir->outputs); ++k) {
            const md_str_t nm = ir->outputs[k].name;
            if (ir->outputs[k].hidden || ir->values[ir->outputs[k].value].type.dtype == VIAL_DT_SET) continue;
            bool held = eval_pairs_of(e, nm) != NULL;
            for (size_t h = 0; h < md_array_size(e->held) && !held; ++h) held = md_str_eq(e->held[h].desc.label, nm);
            if (!held) md_array_push(roots, ir->outputs[k].value, arena);
        }
        if (num_held) vial_interp_only(&e->in, roots, md_array_size(roots));
        // Everything taken over: nothing is left to compute, and nothing would run to say it is done. A script moved
        // or renamed is this, and it is up to date as it is made
        if (num_held && md_array_size(roots) == 0) md_atomic_fetch_add64(&e->done, 1);
    }
    e->in.max_elements = desc->max_elements;
    e->in.frame_budget = desc->frame_budget ? desc->frame_budget : VIAL_RDF_FRAME_BUDGET;
    e->in.series_budget = desc->series_budget;
    e->in.load_frame = load_frame;
    e->in.load_user = e;
    e->in.load_release = main_release;
    e->in.stop = &e->stop;
    // Frames on several threads: an interpreter, a reader and a view of the system per thread_idx of the executor
    const size_t num_threads = md_executor_num_threads(desc->executor);
    if (num_threads > 1 && e->num_frames > 1) {
        const size_t nw = num_threads;
        e->workers = md_alloc(arena, nw * sizeof(vial_interp_t));
        e->readers = md_alloc(arena, nw * sizeof(eval_worker_t));
        memset(e->workers, 0, nw * sizeof(vial_interp_t));
        memset(e->readers, 0, nw * sizeof(eval_worker_t));
        for (size_t w = 0; w < nw; ++w) {
            eval_worker_t* r = &e->readers[w];
            r->e = e;
            // From the heap, which threads may share, not from alloc, which may be an arena
            r->arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
            if (!r->arena) { md_vial_eval_free(e); return NULL; }
            e->num_readers = w + 1;
            r->state = (md_system_state_t){.alloc = r->arena};
            md_system_state_init(&r->state, desc->sys->atom.count);
            vial_sys_init(&r->vs, desc->sys, r->arena);
            if (!vial_interp_init(&e->workers[w], ir, &r->vs, desc->sys, md_get_heap_allocator())) { md_vial_eval_free(e); return NULL; }
            e->workers[w].run = e->run;
            e->workers[w].load_frame = worker_load_frame;
            e->workers[w].load_user = r;
            e->workers[w].load_release = worker_release;
            e->num_workers = w + 1;
        }
        e->executor = desc->executor;
        e->in.workers = e->workers;
        e->in.num_workers = e->num_workers;
        e->in.executor = e->executor;
    }
    publish_held(e);
    publish_ranges(e);
    return e;
}

void md_vial_eval_free(md_vial_eval_t* e) {
    if (!e) return;
    for (size_t w = 0; w < e->num_workers; ++w) {
        if (e->readers[w].ex) md_system_extract_end(e->readers[w].ex);
        vial_interp_free(&e->workers[w]);
    }
    for (size_t w = 0; w < e->num_readers; ++w) md_arena_allocator_destroy(e->readers[w].arena);
    if (e->ex) md_system_extract_end(e->ex);
    for (size_t i = 0; i < md_array_size(e->pairs); ++i) md_pair_frames_free(e->pairs[i].pf);
    vial_interp_free(&e->in);
    md_arena_allocator_destroy(e->arena);
}

double md_vial_eval_progress(const md_vial_eval_t* e) {
    if (!e) return 0.0;
    const uint64_t total = md_atomic_load64(&e->in.frames_total), done = md_atomic_load64(&e->in.frames_done);
    return total ? (double)done / (double)total : 0.0;
}

void md_vial_eval_interrupt(md_vial_eval_t* e) {
    if (e) md_atomic_fetch_add64(&e->stop, 1);
}

void md_vial_eval_reset_interrupt(md_vial_eval_t* e) {
    if (!e) return;
    e->stop = 0;
    e->in.interrupted = false;
}

size_t md_vial_eval_diagnostics(const md_vial_eval_t* e, const md_vial_diagnostic_t** out) {
    if (!e) { if (out) *out = NULL; return 0; }
    if (out) *out = e->diags;
    return md_array_size(e->diags);
}

const struct md_attributes_t* md_vial_eval_attributes(const md_vial_eval_t* e) { return e ? &e->attributes : NULL; }

// ### PUBLISHING ###

static md_attribute_type_t attr_type(uint8_t dtype) {
    switch (dtype) {
    case VIAL_DT_BOOL:    return MD_ATTRIBUTE_TYPE_U8;
    case VIAL_DT_INT:     return MD_ATTRIBUTE_TYPE_I32;
    case VIAL_DT_FLOAT:   return MD_ATTRIBUTE_TYPE_F32;
    case VIAL_DT_FLOAT64: return MD_ATTRIBUTE_TYPE_F64;
    default:              return MD_ATTRIBUTE_TYPE_NONE;
    }
}

// Before the frames: the frame axis, what was taken over, and the per-frame outputs whose shape the type knows, each
// with its attribute made now, its frames not computed yet NaN (0 for ints), to be written as frames finish
// The frame axis and what is taken over: there from when the evaluation is made, so an evaluation that takes over every
// output needs no run to be read
static void publish_held(md_vial_eval_t* e) {
    md_attributes_t* attrs = &e->attributes;
    const int64_t nf = e->num_frames;
    if (nf > 0 && !md_attributes_find(attrs, MD_STR_LIT("time"))) {
        const md_attribute_desc_t axis = {
            .path = MD_STR_LIT("time"), .format = {.type = MD_ATTRIBUTE_TYPE_F64, .components = 1, .rank = 1, .shape = {(uint32_t)nf}},
            .flags = MD_ATTRIBUTE_FLAG_TEMPORAL, .unit = md_unit_none(), .label = MD_STR_LIT("Frame"),
        };
        const md_attribute_id_t id = md_attributes_create(attrs, &axis);
        double* ord = id ? md_attributes_data(attrs, id, MD_ATTRIBUTE_TYPE_F64) : NULL;
        for (int64_t i = 0; ord && i < nf; ++i) ord[i] = (double)i;
    }
    for (size_t i = 0; i < md_array_size(e->held); ++i) {
        md_attribute_desc_t d = e->held[i].desc;
        d.path = md_str_from_cstr(e->held[i].path);
        if (!md_attributes_find(attrs, d.path)) md_attributes_create(attrs, &d);
    }
}

static void prepare(md_vial_eval_t* e) {
    md_attributes_t* attrs = &e->attributes;
    const int64_t nf = e->num_frames;
    publish_held(e);
    vial_interp_t* in = &e->in;
    vial_interp_classify(in);
    for (int s = 0; s < 8; ++s) {
        if (!in->frame_done[s]) in->frame_done[s] = md_alloc(e->arena, nf > 0 ? (size_t)nf : 1);
        memset(in->frame_done[s], 0, nf > 0 ? (size_t)nf : 1);
    }
    const vial_ir_t* ir = e->ir;
    const size_t nv = md_array_size(ir->values);
    if (!in->stream) {
        in->stream = md_alloc(e->arena, (nv ? nv : 1) * sizeof(uint8_t*));
        in->stream_count = md_alloc(e->arena, (nv ? nv : 1) * sizeof(uint32_t));
        in->stream_summary = md_alloc(e->arena, (nv ? nv : 1) * sizeof(vial_summary_t*));
        in->stream_pairs = md_alloc(e->arena, (nv ? nv : 1) * sizeof(md_pair_frames_t*));
    }
    memset(in->stream, 0, (nv ? nv : 1) * sizeof(uint8_t*));
    memset(in->stream_summary, 0, (nv ? nv : 1) * sizeof(vial_summary_t*));
    memset(in->stream_pairs, 0, (nv ? nv : 1) * sizeof(md_pair_frames_t*));
    md_array_shrink(e->streamed, 0);
    if (nf <= 0) return;
    for (size_t k = 0; k < md_array_size(ir->outputs); ++k) {
        const vial_ir_output_t* o = &ir->outputs[k];
        if (o->hidden) continue;
        const uint32_t op = ir->values[o->value].op;
        if (op == VIAL_IR_NO_OP || !in->live[op] || in->op_class[op] != VIAL_OP_PER_FRAME) continue;
        const vial_type_t* t = &ir->values[o->value].type;
        const md_attribute_type_t at = attr_type(t->dtype);
        if (at == MD_ATTRIBUTE_TYPE_NONE || t->ndim > 2) continue;
        bool known = true;
        uint32_t inner = 1;
        for (uint8_t d = 0; d < t->ndim; ++d) { known = known && t->dims[d].kind == VIAL_EXT_STATIC; inner *= t->dims[d].n; }
        if (!known) continue;
        if (t->dtype == VIAL_DT_BOOL && t->ndim == 2) {
            // A matrix of truths: the frames each entry is true in. Kept over runs, so that what a reader holds stays,
            // and so do the frames an interrupted run added: a frame computed again is the same, and added once
            eval_pairs_t* ep = eval_pairs_of(e, o->name);
            if (ep && ep->held) continue;
            if (!ep) {
                md_pair_frames_t* pf = md_pair_frames_create(t->dims[0].n, t->dims[1].n, (uint32_t)nf, md_get_heap_allocator());
                if (!pf) continue;
                const eval_pairs_t np = {.name = md_alloc_str(e->arena, o->name), .pf = pf};
                ep = add_pairs(e, np);
                if (!ep) { md_pair_frames_free(pf); continue; }
            }
            in->stream_pairs[o->value] = ep->pf;
            continue;
        }
        char path[160];
        snprintf(path, sizeof(path), "script/%.*s", (int)o->name.len, o->name.ptr);
        md_attribute_desc_t desc = {.path = md_str_from_cstr(path), .unit = t->unit_kind == VIAL_UNIT_KNOWN ? t->unit : md_unit_none(),
                                    .label = o->name, .format = {.type = at, .components = 1}, .flags = MD_ATTRIBUTE_FLAG_TEMPORAL};
        desc.format.shape[desc.format.rank++] = (uint32_t)nf;
        for (uint8_t d = 0; d < t->ndim; ++d) desc.format.shape[desc.format.rank++] = t->dims[d].n;
        const md_attribute_id_t id = md_attributes_replace(attrs, &desc);
        uint8_t* dst = id ? md_attributes_data(attrs, id, at) : NULL;
        if (!dst) continue;
        const size_t n = (size_t)nf * inner;
        if (t->dtype == VIAL_DT_FLOAT) for (size_t i = 0; i < n; ++i) ((float*)dst)[i] = NAN;
        else if (t->dtype == VIAL_DT_FLOAT64) for (size_t i = 0; i < n; ++i) ((double*)dst)[i] = NAN;
        else memset(dst, 0, n * vial_dtype_size(t->dtype));
        in->stream[o->value] = dst;
        in->stream_count[o->value] = inner;
        if (t->ndim == 1) in->stream_summary[o->value] = summary_attrs(e, o->name, t, inner);
        md_array_push(e->streamed, id, e->arena);
    }
}

// A per-frame population, float[n] with n > 1 at each frame (the caller tells), gets its summary over the members published beside it, as
// v1's do: <path>/mean, /variance and /extent, made here with every frame NaN until written. NULL for any other.
static vial_summary_t* summary_attrs(md_vial_eval_t* e, md_str_t name, const vial_type_t* t, uint32_t inner) {
    const int64_t nf = e->num_frames;
    if (nf <= 0 || t->dtype != VIAL_DT_FLOAT || inner < 2) return NULL;
    const md_unit_t unit = t->unit_kind == VIAL_UNIT_KNOWN ? t->unit : md_unit_none();
    static const char* leaf[3] = {"mean", "variance", "extent"};
    float* data[3] = {0};
    for (int i = 0; i < 3; ++i) {
        char path[192];
        snprintf(path, sizeof(path), "script/%.*s/%s", (int)name.len, name.ptr, leaf[i]);
        md_attribute_desc_t d = {.path = md_str_from_cstr(path), .unit = i == 1 ? md_unit_mul(unit, unit) : unit, .flags = MD_ATTRIBUTE_FLAG_TEMPORAL,
                                 .format = {.type = attr_type(VIAL_DT_FLOAT), .components = i == 2 ? 2 : 1, .rank = 1, .shape = {(uint32_t)nf}}};
        const md_attribute_id_t id = md_attributes_replace(&e->attributes, &d);
        data[i] = id ? md_attributes_data(&e->attributes, id, attr_type(VIAL_DT_FLOAT)) : NULL;
        if (!data[i]) return NULL;
        for (int64_t k = 0; k < nf * (i == 2 ? 2 : 1); ++k) data[i][k] = NAN;
    }
    vial_summary_t* sm = md_alloc(e->arena, sizeof(vial_summary_t));
    *sm = (vial_summary_t){.mean = data[0], .var = data[1], .ext = data[2]};
    if ((t->flags & VIAL_TYPE_PERIODIC) && t->period_end > t->period_beg) { sm->period_beg = t->period_beg; sm->period_end = t->period_end; }
    return sm;
}

// What places a volume and reads it: <path>/origin and /basis, Å, in the volume's frame; /bulk, in the volume's unit;
// /samples
// One array of a volume's points, <path>/points/<leaf>, copied in; nothing for none
static void publish_points_array(md_vial_eval_t* e, md_str_t name, const char* leaf, md_attribute_type_t type, uint32_t rank,
                                 const uint32_t* shape, const void* data, size_t bytes, md_unit_t unit) {
    for (uint32_t r = 0; r < rank; ++r) if (!shape[r]) return;
    char path[192];
    snprintf(path, sizeof(path), "script/%.*s/points/%s", (int)name.len, name.ptr, leaf);
    md_attribute_desc_t d = {.path = md_str_from_cstr(path), .unit = unit, .data = data, .byte_size = bytes,
                             .format = {.type = type, .components = 1, .rank = rank}};
    for (uint32_t r = 0; r < rank; ++r) d.format.shape[r] = shape[r];
    md_attributes_replace(&e->attributes, &d);
}

// The points a volume was made from, as md_point_cloud_from_attributes reads them (md_point_cloud.h)
static void publish_points(md_vial_eval_t* e, md_str_t name, const vial_volume_t* vol, md_unit_t unit) {
    const md_point_cloud_t* pc = vial_volume_cloud(vol);
    if (!pc) return;
    md_unit_t length, none = md_unit_none();
    vial_unit_name(MD_STR_LIT("angstrom"), &length);
    const uint32_t nf = (uint32_t)pc->num_frames;
    const uint64_t np = pc->offsets[nf];
    const uint32_t s1 = 1, s3 = 3, s4 = 4, s33[2] = {3, 3}, snf1 = nf + 1, snp = (uint32_t)np, snf33[3] = {nf, 3, 3}, sg = pc->num_groups;
    const uint8_t periodic = pc->box.periodic;
    publish_points_array(e, name, "codes", MD_ATTRIBUTE_TYPE_U32, 1, &snp, pc->codes, np * sizeof(uint32_t), none);
    publish_points_array(e, name, "offsets", MD_ATTRIBUTE_TYPE_U64, 1, &snf1, pc->offsets, (nf + 1) * sizeof(uint64_t), none);
    publish_points_array(e, name, "bits", MD_ATTRIBUTE_TYPE_U32, 1, &s4, pc->box.bits, sizeof(pc->box.bits), none);
    publish_points_array(e, name, "origin", MD_ATTRIBUTE_TYPE_F64, 1, &s3, pc->box.origin, sizeof(pc->box.origin), length);
    publish_points_array(e, name, "axes", MD_ATTRIBUTE_TYPE_F64, 2, s33, pc->box.axes, sizeof(pc->box.axes), length);
    publish_points_array(e, name, "pad", MD_ATTRIBUTE_TYPE_F64, 1, &s3, pc->box.pad, sizeof(pc->box.pad), none);
    publish_points_array(e, name, "periodic", MD_ATTRIBUTE_TYPE_U8, 1, &s1, &periodic, 1, none);
    publish_points_array(e, name, "dims", MD_ATTRIBUTE_TYPE_U32, 1, &s3, pc->dims, sizeof(pc->dims), none);
    publish_points_array(e, name, "sigma", MD_ATTRIBUTE_TYPE_F64, 1, &s1, &pc->sigma, sizeof(double), length);
    publish_points_array(e, name, "added", MD_ATTRIBUTE_TYPE_U32, 1, &nf, pc->added, nf * sizeof(uint32_t), none);
    publish_points_array(e, name, "bulk", MD_ATTRIBUTE_TYPE_F64, 1, &nf, pc->bulk, nf * sizeof(double), unit);
    if (pc->cells) publish_points_array(e, name, "cells", MD_ATTRIBUTE_TYPE_F64, 3, snf33, pc->cells, (size_t)nf * 9 * sizeof(double), length);
    if (pc->weights) publish_points_array(e, name, "weights", MD_ATTRIBUTE_TYPE_F32, 1, &snp, pc->weights, np * sizeof(float), none);
    publish_points_array(e, name, "group_weights", MD_ATTRIBUTE_TYPE_F64, 1, &sg, pc->group_weights, sg * sizeof(double), none);
    publish_points_array(e, name, "group_sigmas", MD_ATTRIBUTE_TYPE_F64, 1, &sg, pc->group_sigmas, sg * sizeof(double), length);
    md_str_t groups[MD_POINT_CLOUD_MAX_GROUPS];
    for (uint32_t g = 0; g < sg; ++g) groups[g] = vol->group_of ? md_atomic_number_symbol(vol->group_z[g]) : MD_STR_LIT("");
    publish_points_array(e, name, "groups", MD_ATTRIBUTE_TYPE_STR, 1, &sg, groups, sg * sizeof(md_str_t), none);
}

// Where a volume's voxels are, and what made it: <path>/origin, /basis, /bulk and /samples
static void publish_volume(md_vial_eval_t* e, md_str_t name, const md_point_cloud_grid_t* g, md_unit_t unit) {
    md_unit_t length;
    vial_unit_name(MD_STR_LIT("angstrom"), &length);
    const struct { const char* leaf; uint32_t rank, shape0, shape1; md_unit_t unit; } a[4] = {
        {"origin", 1, 3, 0, length}, {"basis", 2, 3, 3, length}, {"bulk", 1, 1, 0, unit}, {"samples", 1, 1, 0, md_unit_none()},
    };
    for (int i = 0; i < 4; ++i) {
        char path[192];
        snprintf(path, sizeof(path), "script/%.*s/%s", (int)name.len, name.ptr, a[i].leaf);
        md_attribute_desc_t d = {.path = md_str_from_cstr(path), .unit = a[i].unit,
                                 .format = {.type = attr_type(VIAL_DT_FLOAT64), .components = 1, .rank = a[i].rank, .shape = {a[i].shape0, a[i].shape1}}};
        const md_attribute_id_t id = md_attributes_replace(&e->attributes, &d);
        double* dst = id ? md_attributes_data(&e->attributes, id, attr_type(VIAL_DT_FLOAT64)) : NULL;
        if (!dst) continue;
        switch (i) {
        case 0: for (int q = 0; q < 3; ++q) dst[q] = g->origin[q]; break;
        case 1: for (int q = 0; q < 3; ++q) for (int c = 0; c < 3; ++c) dst[3 * q + c] = g->basis[q][c]; break;
        case 2: dst[0] = g->bulk; break;
        case 3: dst[0] = (double)g->added; break;
        }
    }
}

static void publish(md_vial_eval_t* e) {
    md_attributes_t* attrs = &e->attributes;
    const int64_t nf = e->num_frames;
    // What was written as frames finished is complete: a new version, read once
    for (size_t i = 0; i < md_array_size(e->streamed); ++i) md_attributes_touch(attrs, e->streamed[i]);
    const vial_ir_t* ir = e->ir;
    for (size_t k = 0; k < md_array_size(ir->outputs); ++k) {
        const vial_ir_output_t* o = &ir->outputs[k];
        if (o->hidden) continue;
        const vial_type_t* t = &ir->values[o->value].type;
        const md_attribute_type_t at = attr_type(t->dtype);
        // A point cloud is published as its points; a volume made of one as a grid, placed
        const vial_volume_t* vol = vial_interp_volume(&e->in, o->value);
        if (vol) {
            const md_unit_t u = t->unit_kind == VIAL_UNIT_KNOWN ? t->unit : md_unit_none();
            publish_points(e, o->name, vol, u);   // bulk: a density, as the volume is
            continue;
        }
        const uint32_t vop = ir->values[o->value].op;
        const md_point_cloud_t* vpc = NULL;
        md_point_cloud_volume_desc_t vdesc;
        md_point_cloud_grid_t vgrid;
        const bool made = vop != VIAL_IR_NO_OP && vial_volume_op(&e->in, vop, &vpc, &vdesc) && md_point_cloud_grid(&vgrid, vpc, &vdesc);
        if (at == MD_ATTRIBUTE_TYPE_NONE || (t->ndim > 2 && !made)) continue;
        if (eval_pairs_of(e, o->name)) continue;                          // kept as the frames each entry is true in
        const uint32_t op = ir->values[o->value].op;
        const bool per_frame = op != VIAL_IR_NO_OP && e->in.op_class && e->in.op_class[op] == VIAL_OP_PER_FRAME;
        const vial_val_t* first = vial_interp_at(&e->in, o->value, 0);
        if (!first) continue;
        vial_val_t one = *first;
        const bool series_whole = (first->flags & VIAL_VAL_FRAMES) != 0;    // smooth: one value holds every frame
        if (series_whole) { one.ndim -= 1; memmove(one.dims, one.dims + 1, one.ndim * sizeof(uint32_t)); }
        char path[160];
        snprintf(path, sizeof(path), "script/%.*s", (int)o->name.len, o->name.ptr);
        if (e->in.stream && e->in.stream[o->value]) continue;            // written as frames finished
        bool held = false;
        for (size_t h = 0; h < md_array_size(e->held) && !held; ++h) held = md_str_eq(md_str_from_cstr(e->held[h].path), md_str_from_cstr(path));
        if (held) continue;
        md_attribute_desc_t desc = {.path = md_str_from_cstr(path), .unit = t->unit_kind == VIAL_UNIT_KNOWN ? t->unit : md_unit_none(),
                                    .label = o->name, .format = {.type = at, .components = 1}};
        const bool temporal = (per_frame || series_whole) && nf > 0;
        if (temporal) { desc.flags = MD_ATTRIBUTE_FLAG_TEMPORAL; desc.format.shape[desc.format.rank++] = (uint32_t)nf; }
        for (uint8_t d = 0; d < one.ndim; ++d) desc.format.shape[desc.format.rank++] = one.dims[d];
        const md_attribute_id_t id = md_attributes_replace(attrs, &desc);
        uint8_t* dst = id ? md_attributes_data(attrs, id, at) : NULL;
        if (!dst) continue;
        const size_t inner = vial_val_count(&one), es = vial_dtype_size(t->dtype);
        // A missing value is published as NaN for floats and 0 otherwise; the series shows a gap there
        for (int64_t f = 0; f < (temporal ? nf : 1); ++f) {
            const vial_val_t* v = series_whole ? first : (temporal ? vial_interp_at(&e->in, o->value, f) : first);
            uint8_t* row = dst + (size_t)f * inner * es;
            if (!v || !v->data || vial_val_count(v) < (series_whole ? (size_t)(f + 1) * inner : inner)) {
                if (t->dtype == VIAL_DT_FLOAT) for (size_t i = 0; i < inner; ++i) ((float*)row)[i] = NAN;
                continue;
            }
            const size_t base = series_whole ? (size_t)f * inner : 0;
            memcpy(row, (const uint8_t*)v->data + base * es, inner * es);
            for (size_t i = 0; i < inner; ++i) {
                if (!vial_val_is_missing(v, base + i)) continue;
                if (t->dtype == VIAL_DT_FLOAT) ((float*)row)[i] = NAN;
                else if (t->dtype == VIAL_DT_FLOAT64) ((double*)row)[i] = NAN;
            }
        }
        if (temporal && one.ndim == 1) {
            const vial_summary_t* sm = summary_attrs(e, o->name, t, (uint32_t)inner);
            for (int64_t f = 0; sm && f < nf; ++f) vial_summarize(sm, f, (const float*)dst + (size_t)f * inner, (uint32_t)inner);
        }
        if (made) publish_volume(e, o->name, &vgrid, desc.unit);
    }
}

// A periodic output's period and seam, as <path>/period [beg, end] and <path>/seam, in its unit: where a plot of it
// wraps, and where it best cuts the circle its values lie on. Known from the type, so published once, as v1 does.
static void publish_periods(md_vial_eval_t* e) {
    const vial_ir_t* ir = e->ir;
    for (size_t k = 0; k < md_array_size(ir->outputs); ++k) {
        const vial_ir_output_t* o = &ir->outputs[k];
        if (o->hidden) continue;
        const vial_type_t* t = &ir->values[o->value].type;
        if (!(t->flags & VIAL_TYPE_PERIODIC) || !(t->period_end > t->period_beg)) continue;
        const md_unit_t unit = t->unit_kind == VIAL_UNIT_KNOWN ? t->unit : md_unit_none();
        char path[192];
        snprintf(path, sizeof(path), "script/%.*s/period", (int)o->name.len, o->name.ptr);
        md_attribute_desc_t pd = {.path = md_str_from_cstr(path), .unit = unit, .format = {.type = attr_type(VIAL_DT_FLOAT), .components = 1, .rank = 1, .shape = {2}}};
        md_attribute_id_t id = md_attributes_replace(&e->attributes, &pd);
        float* p = id ? md_attributes_data(&e->attributes, id, attr_type(VIAL_DT_FLOAT)) : NULL;
        if (p) { p[0] = t->period_beg; p[1] = t->period_end; }
        snprintf(path, sizeof(path), "script/%.*s/seam", (int)o->name.len, o->name.ptr);
        md_attribute_desc_t sd = {.path = md_str_from_cstr(path), .unit = unit, .format = {.type = attr_type(VIAL_DT_FLOAT), .components = 1, .rank = 1, .shape = {1}}};
        id = md_attributes_replace(&e->attributes, &sd);
        float* sm = id ? md_attributes_data(&e->attributes, id, attr_type(VIAL_DT_FLOAT)) : NULL;
        // In [beg, end[, as v1 keeps it: a seam at the end is the seam at the beginning
        const float len = t->period_end - t->period_beg;
        float seam = t->seam - len * floorf((t->seam - t->period_beg) / len);
        if (seam >= t->period_end) seam = t->period_beg;
        if (sm) sm[0] = seam;
    }
}

// What each index of dimension d of a value of type t is, as labels from alloc, when the dimension runs over the units
// of a selection the checker knows (MET1/A for a residue, CA/MET1/A for a particle); else NULL
static const vial_sets_t* dim_sets(const vial_ir_t* ir, const vial_type_t* t, uint8_t d);

static md_str_t* dim_labels(const vial_ir_t* ir, const vial_type_t* t, uint8_t d, vial_sys_t* vs, md_allocator_i* alloc) {
    // The particles of one set, or the units of an array of them
    const vial_sets_t* ss = dim_sets(ir, t, d);
    if (!ss) return NULL;
    const vial_desc_t* ds = &ir->descs[t->dims[d].desc];
    const uint32_t n = t->dims[d].n;
    md_str_t* labels = md_alloc(alloc, n * sizeof(md_str_t));
    for (uint32_t i = 0; i < n; ++i) {
        char buf[128];
        const size_t len = ss->single ? vial_unit_label(buf, sizeof(buf), vs, VIAL_LEVEL_PARTICLE, vial_sets_items(ss, 0)[i])
                                      : vial_unit_label(buf, sizeof(buf), vs, ds->level, ss->unit[i]);
        labels[i] = md_alloc_str(alloc, (md_str_t){buf, len});
    }
    return labels;
}

// The builtin that gives IR value v, mapped over elements or not; NULL for any other value
static const vial_builtin_t* value_builtin(const vial_ir_t* ir, vial_ssa_t v) {
    uint32_t op = ir->values[v].op;
    if (op != VIAL_IR_NO_OP && ir->ops[op].kind == VIAL_IR_ELEM && ir->ops[op].num_args) op = ir->values[ir->args[ir->ops[op].arg_beg]].op;
    return op != VIAL_IR_NO_OP && ir->ops[op].kind == VIAL_IR_BUILTIN ? vial_builtin_at(ir->ops[op].aux) : NULL;
}

// The names of the components builtin b gives along the last dimension, n of them, from alloc; NULL when it names none
// or n is not their count
static md_str_t* component_labels(const vial_builtin_t* b, uint32_t n, md_allocator_i* alloc) {
    uint32_t count = 0;
    while (b && b->components && b->components[count]) ++count;
    if (!count || count != n) return NULL;
    md_str_t* names = md_alloc(alloc, n * sizeof(md_str_t));
    for (uint32_t i = 0; i < n; ++i) names[i] = md_str_from_cstr(b->components[i]);
    return names;
}

// The sets dimension d of a value of type t runs over, when it runs over the units of a selection the checker knows,
// n of them, as dim_labels labels them; else NULL
static const vial_sets_t* dim_sets(const vial_ir_t* ir, const vial_type_t* t, uint8_t d) {
    if (!ir->descs || d >= t->ndim || t->dtype == VIAL_DT_SET || t->dims[d].kind != VIAL_EXT_STATIC) return NULL;
    const uint32_t dsc = t->dims[d].desc;
    if (!dsc || dsc >= md_array_size(ir->descs)) return NULL;
    const vial_desc_t* ds = &ir->descs[dsc];
    const uint32_t n = t->dims[d].n;
    const vial_sets_t* ss = ds->sets;
    if (!ss || n == 0) return NULL;
    if (ss->single ? vial_sets_size(ss, 0) != n : (ds->level == VIAL_LEVEL_NONE || !ss->unit || ss->count != n)) return NULL;
    return ss;
}

bool vial_value_is_matrix(const vial_ir_t* ir, vial_ssa_t v) {
    if (!ir || !v || v >= md_array_size(ir->values)) return false;
    const vial_type_t* t = &ir->values[v].type;
    const bool number = t->dtype == VIAL_DT_BOOL || t->dtype == VIAL_DT_INT || t->dtype == VIAL_DT_FLOAT || t->dtype == VIAL_DT_FLOAT64;
    if (!number || t->ndim != 2) return false;
    const vial_builtin_t* b = value_builtin(ir, v);
    if (b && b->plot) return b->plot == MD_VIAL_PLOT_HEATMAP;
    return dim_sets(ir, t, 0) && dim_sets(ir, t, 1);
}

size_t md_vial_output_atoms(const md_vial_program_t* prog, md_str_t name, uint8_t dim, uint32_t index, uint32_t* out, size_t cap) {
    const vial_ir_t* ir = prog ? md_vial__run_ir(prog) : NULL;
    if (!ir) return 0;
    for (size_t k = 0; k < md_array_size(ir->outputs); ++k) {
        if (!md_str_eq(ir->outputs[k].name, name)) continue;
        const vial_type_t* t = &ir->values[ir->outputs[k].value].type;
        const vial_sets_t* ss = dim_sets(ir, t, dim);
        if (!ss || index >= t->dims[dim].n) return 0;
        // One set's particles, one each, or a set of the array
        const uint32_t* items = ss->single ? vial_sets_items(ss, 0) + index : vial_sets_items(ss, index);
        const size_t n = ss->single ? 1 : vial_sets_size(ss, index);
        for (size_t i = 0; out && i < MD_MIN(n, cap); ++i) out[i] = items[i];
        return n;
    }
    return 0;
}

// What the members of an output of one or two dimensions are: <path>/labels for its first dimension, its rows, and
// <path>/column_labels for its second, each where dim_labels knows them, and for the last the components its builtin
// names. v1 gave them only for what an attr() pattern matched. Static.
static void publish_labels(md_vial_eval_t* e) {
    const vial_ir_t* ir = e->ir;
    if (!ir->descs) return;
    for (size_t k = 0; k < md_array_size(ir->outputs); ++k) {
        const vial_ir_output_t* o = &ir->outputs[k];
        if (o->hidden) continue;
        const vial_type_t* t = &ir->values[o->value].type;
        if (t->ndim < 1 || t->ndim > 2) continue;
        for (uint8_t d = 0; d < t->ndim; ++d) {
            md_str_t* labels = dim_labels(ir, t, d, &e->vs, e->arena);
            if (!labels && d + 1 == t->ndim && t->ndim == 2 && t->dims[d].kind == VIAL_EXT_STATIC) {
                labels = component_labels(value_builtin(ir, o->value), t->dims[d].n, e->arena);
            }
            if (!labels) continue;
            const uint32_t n = t->dims[d].n;
            char path[192];
            snprintf(path, sizeof(path), d ? "script/%.*s/column_labels" : "script/%.*s/labels", (int)o->name.len, o->name.ptr);
            md_attribute_desc_t ld = {.path = md_str_from_cstr(path), .format = {.type = MD_ATTRIBUTE_TYPE_STR, .components = 1, .rank = 1, .shape = {n}},
                                      .data = labels, .byte_size = n * sizeof(md_str_t)};
            md_attributes_replace(&e->attributes, &ld);
        }
    }
}

// The bin range of a distribution published beside it as <path>/range, which a plot of it takes its axis from: a
// histogram's range=, in the unit of what it counts, static, so also for one taken over; an rdf's distances, Å, as its
// accumulator binned them (one taken over keeps the range it was published with)
static void publish_range(md_vial_eval_t* e, md_str_t name, const double lohi[2], md_unit_t unit) {
    char path[192];
    snprintf(path, sizeof(path), "script/%.*s/range", (int)name.len, name.ptr);
    md_attribute_desc_t desc = {.path = md_str_from_cstr(path), .unit = unit,
                                .format = {.type = attr_type(VIAL_DT_FLOAT64), .components = 1, .rank = 1, .shape = {2}}};
    const md_attribute_id_t id = md_attributes_replace(&e->attributes, &desc);
    double* dst = id ? md_attributes_data(&e->attributes, id, attr_type(VIAL_DT_FLOAT64)) : NULL;
    if (dst) { dst[0] = lohi[0]; dst[1] = lohi[1]; }
}

static double range_end(const vial_val_t* c) {
    return c->dtype == VIAL_DT_FLOAT ? *(const float*)c->data : c->dtype == VIAL_DT_FLOAT64 ? *(const double*)c->data :
           c->dtype == VIAL_DT_INT ? *(const int32_t*)c->data : NAN;
}

// The bins of a distribution, IR value v as in computes it: an rdf's distances, Å, as its accumulator binned them; a
// histogram's range=, in the unit of what it counts, read from the IR when it is a constant, so known before anything
// is computed, else as in computed it, of the first frame of an evaluation, or of the one frame of a point. False for
// any other value.
static bool value_range(const vial_ir_t* ir, const vial_interp_t* in, bool point, vial_ssa_t v, double lohi[2], md_unit_t* unit) {
    if (!v || v >= md_array_size(ir->values)) return false;
    const vial_rdf_t* rdf = vial_accum_rdf(vial_interp_accum(in, v));
    if (rdf) {
        vial_unit_name(MD_STR_LIT("angstrom"), unit);
        lohi[0] = rdf->lo;
        lohi[1] = rdf->hi;
        return true;
    }
    uint32_t op = ir->values[v].op;
    if (op != VIAL_IR_NO_OP && ir->ops[op].kind == VIAL_IR_ELEM && ir->ops[op].num_args) op = ir->values[ir->args[ir->ops[op].arg_beg]].op;
    if (op == VIAL_IR_NO_OP || ir->ops[op].kind != VIAL_IR_BUILTIN || strcmp(vial_builtin_at(ir->ops[op].aux)->name, "histogram")) return false;
    const vial_ir_op_t* h = &ir->ops[op];
    vial_ssa_t rs = 0, xs = 0;
    for (uint32_t a = 0; a < h->num_args; ++a) {
        const md_str_t nm = ir->names ? ir->names[h->arg_beg + a] : (md_str_t){0};
        if (md_str_eq(nm, MD_STR_LIT("range"))) rs = ir->args[h->arg_beg + a];
        else if (md_str_eq(nm, MD_STR_LIT("x")) || (!nm.len && a == 0)) xs = ir->args[h->arg_beg + a];
    }
    const vial_type_t* xt = xs ? &ir->values[xs].type : NULL;
    *unit = xt && xt->unit_kind == VIAL_UNIT_KNOWN ? xt->unit : md_unit_none();
    const uint32_t rop = rs ? ir->values[rs].op : VIAL_IR_NO_OP;
    if (rop != VIAL_IR_NO_OP && ir->ops[rop].kind == VIAL_IR_TUPLE && ir->ops[rop].num_args == 2) {
        bool ok = true;
        for (int i = 0; i < 2 && ok; ++i) {
            const vial_ssa_t a = ir->args[ir->ops[rop].arg_beg + i];
            const uint32_t aop = a ? ir->values[a].op : VIAL_IR_NO_OP;
            const vial_val_t* c = aop != VIAL_IR_NO_OP && ir->ops[aop].kind == VIAL_IR_CONST ? &ir->consts[ir->ops[aop].aux] : NULL;
            ok = c && c->data && !c->ndim;
            if (ok) lohi[i] = range_end(c);
        }
        if (ok) return true;
    }
    const vial_val_t* r = NULL;
    if (rop != VIAL_IR_NO_OP && ir->ops[rop].kind == VIAL_IR_CONST) r = &ir->consts[ir->ops[rop].aux];
    else if (rs && in) r = point ? vial_interp_value(in, rs) : in->state && in->state[rs] ? vial_interp_at(in, rs, 0) : NULL;
    if (!r) return false;
    if (r->dtype == VIAL_DT_TUPLE && r->num_elems == 2 && r->elems[0].data && r->elems[1].data) {
        for (int i = 0; i < 2; ++i) lohi[i] = range_end(&r->elems[i]);
    } else if (r->dtype == VIAL_DT_RANGE && r->data) {
        memcpy(lohi, r->data, 2 * sizeof(double));
    } else if ((r->dtype == VIAL_DT_FLOAT || r->dtype == VIAL_DT_FLOAT64) && vial_val_count(r) == 2 && r->data) {
        for (int i = 0; i < 2; ++i) lohi[i] = r->dtype == VIAL_DT_FLOAT ? ((const float*)r->data)[i] : ((const double*)r->data)[i];
    } else {
        return false;
    }
    return true;
}

static void publish_ranges(md_vial_eval_t* e) {
    publish_periods(e);
    publish_labels(e);
    const vial_ir_t* ir = e->ir;
    for (size_t k = 0; k < md_array_size(ir->outputs); ++k) {
        const vial_ir_output_t* o = &ir->outputs[k];
        if (o->hidden) continue;
        double lohi[2];
        md_unit_t unit = md_unit_none();
        if (value_range(ir, &e->in, false, o->value, lohi, &unit)) publish_range(e, o->name, lohi, unit);
    }
}

bool md_vial_eval_run(md_vial_eval_t* e) {
    if (!e) return false;
    e->done = 0;    // a run again: its values are not read until it has finished
    prepare(e);
    const bool ok = vial_interp_run(&e->in, e->num_frames > 0 ? e->num_frames : 0);
    md_array_shrink(e->diags, 0);
    for (size_t i = 0; i < md_array_size(e->in.errors); ++i) {
        const vial_rt_error_t* r = &e->in.errors[i];
        md_vial_diagnostic_t d = {.severity = MD_VIAL_SEVERITY_RUNTIME, .span = r->span, .message = md_alloc_str(e->arena, md_str_from_cstr(r->message))};
        memcpy(d.code, r->code, 6);
        md_array_push(e->diags, d, e->arena);
    }
    if (!e->in.interrupted) {
        publish(e);
        publish_ranges(e);
        // The points published are the only copy kept: a volume over other frames is made from them
        for (size_t k = 0; k < md_array_size(e->ir->outputs); ++k) {
            vial_volume_t* vol = vial_interp_volume_rw(&e->in, e->ir->outputs[k].value);
            if (vol) vial_volume_drop_points(vol);
        }
        md_atomic_fetch_add64(&e->done, 1);
    }
    return ok && !e->in.interrupted;
}

size_t md_vial_eval_output_frames(const md_vial_eval_t* e, md_str_t name, uint8_t* out, size_t cap) {
    if (!e) return 0;
    const size_t nf = e->num_frames > 0 ? (size_t)e->num_frames : 0;
    if (!out || cap < nf) return nf;
    memset(out, 0, nf);
    char path[160];
    snprintf(path, sizeof(path), "script/%.*s", (int)name.len, name.ptr);
    for (size_t h = 0; h < md_array_size(e->held); ++h) {
        if (md_str_eq(md_str_from_cstr(e->held[h].path), md_str_from_cstr(path))) { memset(out, 1, nf); return nf; }
    }
    const eval_pairs_t* ep = eval_pairs_of(e, name);
    if (ep && ep->held) { memset(out, 1, nf); return nf; }
    const vial_ir_t* ir = e->ir;
    for (size_t k = 0; k < md_array_size(ir->outputs); ++k) {
        if (!md_str_eq(ir->outputs[k].name, name)) continue;
        const uint32_t op = ir->values[ir->outputs[k].value].op;
        const vial_interp_t* in = &e->in;
        if (md_atomic_load64(&e->done)) { memset(out, 1, nf); return nf; }
        if (op == VIAL_IR_NO_OP || !in->op_class || in->op_class[op] != VIAL_OP_PER_FRAME) return nf;
        const uint8_t s = in->op_sweep[op];
        if (s < 8 && in->frame_done[s]) memcpy(out, in->frame_done[s], nf);
        return nf;
    }
    return nf;
}

// A reader of the run of its own, as hover and the volumes over chosen frames read it
typedef struct hover_frames_t {
    const md_system_t*      sys;
    md_str_t                   run;
    const double*           times;
    int64_t                 num_frames;
    md_system_extract_t*    ex;
    md_system_state_t       state;
    md_allocator_i*         alloc;
} hover_frames_t;

static bool hover_load(void* user, int64_t index, vial_frame_t* out) {
    hover_frames_t* h = user;
    if (index < 0 || index >= h->num_frames) return false;
    if (!h->ex) {
        const md_str_t paths[] = {MD_STR_LIT("atom/position"), MD_STR_LIT("unitcell")};
        h->ex = md_system_extract_begin(h->sys, h->run, paths, 2, h->alloc);
        if (!h->ex) return false;
    }
    if (!md_system_extract_frame(h->ex, index, &h->state)) return false;
    *out = (vial_frame_t){.xyz = (const float*)h->state.xyz, .num_atoms = h->state.num_atoms, .cell = h->state.unitcell, .index = index,
                          .time = h->times ? h->times[index] : (double)index};
    return true;
}

size_t md_vial_eval_aggregate(const md_vial_eval_t* e, md_str_t name, const uint8_t* frames, float* out, size_t cap) {
    if (!e || !frames || !md_atomic_load64(&e->done)) return 0;
    const vial_ir_t* ir = e->ir;
    vial_ssa_t v = 0;
    for (size_t k = 0; k < md_array_size(ir->outputs) && !v; ++k) if (md_str_eq(ir->outputs[k].name, name)) v = ir->outputs[k].value;
    if (!v) return 0;
    const vial_accum_t* acc = vial_interp_accum(&e->in, v);
    if (acc) {
        // Its size is known without reading a frame: a caller asking for it does not pay for the frames
        const size_t nv = vial_accum_count(acc);
        if (!out || cap < nv) return nv;
        // An rdf whose counts are kept per frame is summed from them, and nothing is read again
        if (vial_rdf_over(vial_accum_rdf(acc), frames, out)) return nv;
        // A volume is made from its points, published
        if (vial_accum_volume(acc)) {
            char prefix[192];
            snprintf(prefix, sizeof(prefix), "script/%.*s", (int)name.len, name.ptr);
            md_point_cloud_t pc;
            if (md_point_cloud_from_attributes(&pc, &e->attributes, prefix)) {
                return md_point_cloud_volume(out, cap, NULL, &pc, &(md_point_cloud_volume_desc_t){.frames = frames}) == nv ? nv : 0;
            }
        }
        md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
        hover_frames_t h = {.sys = e->sys, .run = e->run, .times = e->times, .num_frames = e->num_frames, .alloc = arena, .state = {.alloc = arena}};
        md_system_state_init(&h.state, e->sys->atom.count);
        vial_val_t r;
        size_t n = 0;
        if (vial_interp_accum_over(&e->in, v, frames, hover_load, &h, &r, arena) && r.dtype == VIAL_DT_FLOAT && vial_val_count(&r) == nv) {
            for (size_t i = 0; i < nv; ++i) out[i] = vial_val_is_missing(&r, i) ? NAN : ((const float*)r.data)[i];
            n = nv;
        }
        if (h.ex) md_system_extract_end(h.ex);
        md_arena_allocator_destroy(arena);
        return n;
    }
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    vial_val_t r;
    size_t n = 0;
    if (vial_interp_over_frames(&e->in, v, frames, &r, arena) && (r.dtype == VIAL_DT_FLOAT || r.dtype == VIAL_DT_FLOAT64 || r.dtype == VIAL_DT_INT) && r.data) {
        n = vial_val_count(&r);
        for (size_t i = 0; out && n <= cap && i < n; ++i) {
            const double x = r.dtype == VIAL_DT_FLOAT ? ((const float*)r.data)[i] : r.dtype == VIAL_DT_FLOAT64 ? ((const double*)r.data)[i] : ((const int32_t*)r.data)[i];
            out[i] = vial_val_is_missing(&r, i) ? NAN : (float)x;
        }
    }
    md_arena_allocator_destroy(arena);
    return n;
}

// ### HOVER ###
// The hovered expression's value at a frame: the script as lowered, before inlining, so every expression written is
// there, evaluated for that value alone in an interpreter of its own, with its own reader of the run and its own view
// of the system. It shares nothing that changes with md_vial_eval_run.

// One value of the IR as lowered, alone: its own interpreter, reader and view of the system
typedef struct point_t {
    md_allocator_i* arena;
    hover_frames_t  h;
    vial_sys_t      vs;
    vial_interp_t   in;
    bool            have_in;
} point_t;

static void point_free(point_t* pt) {
    if (pt->have_in) vial_interp_free(&pt->in);
    if (pt->h.ex) md_system_extract_end(pt->h.ex);
    if (pt->arena) md_arena_allocator_destroy(pt->arena);
    memset(pt, 0, sizeof(*pt));
}

// v at frame of the run, or at the coordinates of state when given, which are then that frame's; at most 16 million
// entries. While drawing, what it draws is attached (vial_val_t.drawn).
static const vial_val_t* point_eval(point_t* pt, const md_vial_program_t* prog, const md_system_t* sys, md_str_t run, const double* times,
                                    int64_t num_frames, int64_t frame, const md_system_state_t* state, vial_ssa_t v, bool draw) {
    memset(pt, 0, sizeof(*pt));
    const vial_ir_t* ir = md_vial__ir(prog);
    pt->arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    pt->h = (hover_frames_t){.sys = sys, .run = run, .times = times, .num_frames = num_frames, .alloc = pt->arena, .state = {.alloc = pt->arena}};
    md_system_state_init(&pt->h.state, sys->atom.count);
    vial_sys_init(&pt->vs, sys, pt->arena);
    if (!vial_interp_init(&pt->in, ir, &pt->vs, sys, md_get_heap_allocator())) return NULL;
    pt->in.run = run;
    pt->have_in = true;
    vial_interp_t* in = &pt->in;
    vial_interp_only(in, &v, 1);
    in->max_elements = (size_t)1 << 24;     // hover computes at most 16 million entries
    in->load_frame = hover_load;
    in->load_user = &pt->h;
    in->draw = draw;
    // Static values first: at() reads its own frame, through the same reader
    bool ok = vial_interp_static(in);
    if (ok && ir->values[v].type.stage != VIAL_STAGE_STATIC) {
        vial_frame_t fr;
        if (state) {
            if (state->num_atoms != sys->atom.count || !state->xyz) return NULL;
            fr = (vial_frame_t){.xyz = (const float*)state->xyz, .num_atoms = state->num_atoms, .cell = state->unitcell, .index = frame,
                                .time = times && frame >= 0 && frame < num_frames ? times[frame] : (double)frame};
        } else if (!hover_load(&pt->h, frame, &fr)) {
            return NULL;
        }
        ok = vial_interp_frame(in, &fr);
    }
    return ok ? vial_interp_value(in, v) : NULL;
}

// A value over the trajectory, from a finished evaluation, at frame when it is a series kept whole: into one
// ### SETS AS HOVER SHOWS THEM ###
// A set, or an array of them, described rather than printed set by set: its shape, then what each set is when they are
// alike, one particle by its name or one whole residue, ring, chain or molecule, and otherwise their sizes.
// "60 × (N, CA, C)", "60 residues ALA, 5 particles each", "880 sets of 4 to 24 particles"

typedef enum set_kind_t { SET_EMPTY = 0, SET_PARTICLE, SET_RESIDUE, SET_RING, SET_CHAIN, SET_MOLECULE, SET_OTHER } set_kind_t;

static const char* set_kind_noun(set_kind_t k, bool plural) {
    switch (k) {
    case SET_PARTICLE: return plural ? "particles" : "particle";
    case SET_RESIDUE:  return plural ? "residues" : "residue";
    case SET_RING:     return plural ? "rings" : "ring";
    case SET_CHAIN:    return plural ? "chains" : "chain";
    case SET_MOLECULE: return plural ? "molecules" : "molecule";
    default:           return plural ? "sets" : "set";
    }
}

typedef struct text_t {
    char*  buf;
    size_t cap;
    size_t len;
} text_t;

static void text_put(text_t* t, const char* fmt, ...) {
    if (t->len + 1 >= t->cap) return;
    va_list args;
    va_start(args, fmt);
    const int n = vsnprintf(t->buf + t->len, t->cap - t->len, fmt, args);
    va_end(args);
    if (n > 0) t->len = MD_MIN(t->len + (size_t)n, t->cap - 1);
}

// Whether the particles a[0, n), ascending, are exactly one ring of the bonds. Rings are looked through when there
// are few enough of them for every set; past that a set of a ring's size is just a set.
static bool set_is_ring(const md_system_t* sys, const uint32_t* a, uint32_t n) {
    if (n < 3 || n > 7) return false;
    const size_t nr = md_ring_data_count(&sys->ring);
    for (size_t r = 0; r < nr; ++r) {
        if (md_ring_size(&sys->ring, r) != n) continue;
        const int32_t* ra = md_ring_atoms(&sys->ring, r);
        bool all = true;
        for (uint32_t k = 0; k < n && all; ++k) {
            bool in = false;
            for (uint32_t q = 0; q < n && !in; ++q) in = a[q] == (uint32_t)ra[k];
            all = in;
        }
        if (all) return true;
    }
    return false;
}

// What one set may be called, a bit per set_kind_t: one particle, or the whole of a residue, ring, chain or molecule.
// One set can be several (an ion is a particle and a residue, a ligand a residue and a chain)
static uint32_t set_kinds_of(const md_system_t* sys, const uint32_t* a, uint32_t n, bool rings) {
    if (n == 0) return 1u << SET_EMPTY;
    uint32_t k = n == 1 ? 1u << SET_PARTICLE : 0;
    const md_residue_idx_t r = md_system_residue_find_by_atom_idx(sys, a[0]);
    if (r >= 0) {
        const md_urange_t ra = md_system_residue_atom_range(sys, (size_t)r);
        if (a[0] == ra.beg && n == ra.end - ra.beg && a[n - 1] + 1 == ra.end) k |= 1u << SET_RESIDUE;
    }
    if (rings && set_is_ring(sys, a, n)) k |= 1u << SET_RING;
    const md_chain_idx_t c = md_system_chain_find_by_atom_idx(sys, a[0]);
    bool whole = c >= 0 && n == md_system_chain_atom_count(sys, (size_t)c);
    for (uint32_t q = 1; q < n && whole; ++q) whole = md_system_chain_find_by_atom_idx(sys, a[q]) == c;
    if (whole) k |= 1u << SET_CHAIN;
    const md_molecule_idx_t m = md_system_molecule_find_by_atom_idx(sys, a[0]);
    whole = m >= 0 && n == md_system_molecule_atom_count(sys, (size_t)m);
    for (uint32_t q = 1; q < n && whole; ++q) whole = md_system_molecule_find_by_atom_idx(sys, a[q]) == m;
    if (whole) k |= 1u << SET_MOLECULE;
    return k;
}

// What sets that may all be called kinds are called: what their dimension runs over, when they may, else the first of
// particle, residue, ring, chain, molecule
static set_kind_t set_kind_pick(uint32_t kinds, uint8_t level) {
    const set_kind_t by_level = level == VIAL_LEVEL_PARTICLE ? SET_PARTICLE : level == VIAL_LEVEL_RESIDUE ? SET_RESIDUE :
                                level == VIAL_LEVEL_RING ? SET_RING : level == VIAL_LEVEL_CHAIN ? SET_CHAIN :
                                level == VIAL_LEVEL_MOLECULE ? SET_MOLECULE : SET_OTHER;
    if (by_level != SET_OTHER && (kinds & (1u << by_level))) return by_level;
    for (int k = SET_PARTICLE; k < SET_OTHER; ++k) if (kinds & (1u << k)) return (set_kind_t)k;
    return SET_OTHER;
}

// "ALA 439", as the tooltips name a residue; "residue 440" for one without a name
static void put_residue(text_t* t, const md_system_t* sys, uint32_t atom) {
    const md_residue_idx_t r = md_system_residue_find_by_atom_idx(sys, atom);
    if (r < 0) { text_put(t, "?"); return; }
    const md_str_t name = md_system_residue_name(sys, (size_t)r);
    if (name.len) text_put(t, "%.*s %d", (int)name.len, name.ptr, (int)md_system_residue_seq_id(sys, (size_t)r));
    else text_put(t, "residue %d", (int)r + 1);
}

static void put_name(text_t* t, const md_system_t* sys, const vial_val_t* v, size_t i) {
    const uint32_t n = vial_val_is_missing(v, i) ? 0 : vial_sets_size(v->sets, (uint32_t)i);
    if (n != 1) { text_put(t, "–"); return; }
    const md_str_t name = md_atom_name(&sys->atom, vial_sets_items(v->sets, (uint32_t)i)[0]);
    if (name.len) text_put(t, "%.*s", (int)name.len, name.ptr);
    else text_put(t, "%u", vial_sets_items(v->sets, (uint32_t)i)[0]);
}

// The one particle of set i, or none for a missing set, an empty one or one of several
static bool one_particle(const vial_val_t* v, size_t i, uint32_t* atom) {
    if (vial_val_is_missing(v, i) || vial_sets_size(v->sets, (uint32_t)i) != 1) return false;
    *atom = vial_sets_items(v->sets, (uint32_t)i)[0];
    return true;
}

// Whether the single particles of sets beg, beg + step, ... (count of them) share one name, which is put in name
static bool one_name(const vial_val_t* v, const md_system_t* sys, size_t beg, size_t step, size_t count, md_str_t* name) {
    *name = (md_str_t){0};
    for (size_t k = 0; k < count; ++k) {
        uint32_t a;
        if (!one_particle(v, beg + k * step, &a)) continue;
        const md_str_t nm = md_atom_name(&sys->atom, a);
        if (!name->ptr) *name = nm;
        else if (!md_str_eq(*name, nm)) return false;
    }
    return true;
}

// Rows of w sets, up to three: each as its residues, or as its particles' names, skipping a row named as one shown
// (85 matches of a ring are mostly alike)
static void put_rows(text_t* t, const vial_val_t* v, const md_system_t* sys, size_t rows, uint32_t w, bool residues) {
    size_t shown[3], num_shown = 0;
    for (size_t r = 0; r < rows && num_shown < 3; ++r) {
        bool seen = false;
        for (size_t q = 0; q < num_shown && !seen && !residues; ++q) {
            seen = true;
            for (uint32_t c = 0; c < w && seen; ++c) {
                uint32_t a, b;
                const bool oa = one_particle(v, r * w + c, &a), ob = one_particle(v, shown[q] * w + c, &b);
                seen = oa == ob && (!oa || md_str_eq(md_atom_name(&sys->atom, a), md_atom_name(&sys->atom, b)));
            }
        }
        if (seen) continue;
        text_put(t, num_shown ? ", (" : "(");
        for (uint32_t c = 0; c < w; ++c) {
            const size_t i = r * w + c;
            if (c) text_put(t, ", ");
            if (vial_val_is_missing(v, i) || !vial_sets_size(v->sets, (uint32_t)i)) text_put(t, "–");
            else if (residues) put_residue(t, sys, vial_sets_items(v->sets, (uint32_t)i)[0]);
            else put_name(t, sys, v, i);
        }
        text_put(t, ")");
        shown[num_shown++] = r;
    }
    if (rows > num_shown) text_put(t, ", …");
}

// The text, or 0 when v is no set (the value is printed as it is). level: what the first dimension runs over, as the
// checker knows it, VIAL_LEVEL_NONE when it does not.
static size_t sets_text(char* buf, size_t cap, const vial_val_t* v, const md_system_t* sys, uint8_t level) {
    if (!buf || !cap || !v || v->dtype != VIAL_DT_SET || !v->sets || !sys) return 0;
    text_t t = {.buf = buf, .cap = cap};
    buf[0] = 0;
    size_t n = 1;
    for (uint8_t d = 0; d < v->ndim; ++d) n *= v->dims[d];
    const bool rings = n * md_ring_data_count(&sys->ring) <= 4000000;

    // What every set may be called, and their sizes
    uint32_t kinds = ~0u;
    size_t num_empty = 0;
    uint32_t lo = UINT32_MAX, hi = 0;
    for (size_t i = 0; i < n; ++i) {
        const uint32_t sz = vial_val_is_missing(v, i) ? 0 : vial_sets_size(v->sets, (uint32_t)i);
        if (!sz) { ++num_empty; continue; }
        kinds &= set_kinds_of(sys, vial_sets_items(v->sets, (uint32_t)i), sz, rings);
        lo = MD_MIN(lo, sz);
        hi = MD_MAX(hi, sz);
    }
    const set_kind_t kind = num_empty == n ? SET_EMPTY : set_kind_pick(kinds, level);

    // One set
    if (v->ndim == 0) {
        const uint32_t* a = num_empty ? NULL : vial_sets_items(v->sets, 0);
        switch (kind) {
        case SET_EMPTY:    text_put(&t, "empty set"); break;
        case SET_PARTICLE: text_put(&t, "particle "); put_name(&t, sys, v, 0); text_put(&t, ", "); put_residue(&t, sys, a[0]); break;
        case SET_RESIDUE:  text_put(&t, "residue "); put_residue(&t, sys, a[0]); text_put(&t, ", %u particles", lo); break;
        case SET_CHAIN: {
            const md_str_t id = md_system_chain_id(sys, (size_t)md_system_chain_find_by_atom_idx(sys, a[0]));
            text_put(&t, "chain %.*s, %u particles", (int)id.len, id.ptr, lo);
            break;
        }
        case SET_RING:     text_put(&t, "ring of %u particles", lo); break;
        case SET_MOLECULE: text_put(&t, "molecule of %u particles", lo); break;
        default:           text_put(&t, "%u particles", lo); break;
        }
        return t.len;
    }

    // The shape: every dimension but the last, then the last, which is what a row holds
    const uint32_t w = v->dims[v->ndim - 1];
    const size_t rows = n / (w ? w : 1);
    char shape[64] = "";
    {
        text_t sh = {.buf = shape, .cap = sizeof(shape)};
        for (uint8_t d = 0; d + 1 < v->ndim; ++d) text_put(&sh, "%u × ", v->dims[d]);
    }
    md_str_t name;
    if (kind == SET_EMPTY) {
        text_put(&t, "%s%u empty sets", shape, w);
    } else if (kind == SET_PARTICLE && v->ndim == 1) {
        // One name for all, "60 × CA"; a few, "(N, H1, H2)"; many, the first few
        if (n > 1 && one_name(v, sys, 0, 1, n, &name)) {
            text_put(&t, "%zu × %.*s", n, (int)name.len, name.ptr);
        } else {
            text_put(&t, n <= 6 ? "(" : "%zu particles: ", n);
            for (size_t i = 0; i < n && i < 6; ++i) { if (i) text_put(&t, ", "); put_name(&t, sys, v, i); }
            text_put(&t, n <= 6 ? ")" : ", …");
        }
    } else if (kind == SET_PARTICLE) {
        // A column of one name in every row is shown once, "60 × (N, CA, C)"; else rows of names
        bool columns = true;
        for (uint32_t c = 0; c < w && columns; ++c) columns = one_name(v, sys, c, w, rows, &name);
        if (columns) {
            text_put(&t, w == 1 ? "%s" : "%s(", shape);
            for (uint32_t c = 0; c < w; ++c) {
                one_name(v, sys, c, w, rows, &name);
                if (c) text_put(&t, ", ");
                if (name.ptr) text_put(&t, "%.*s", (int)name.len, name.ptr);
                else text_put(&t, "–");
            }
            if (w != 1) text_put(&t, ")");
        } else {
            text_put(&t, "%s%u: ", shape, w);
            put_rows(&t, v, sys, rows, w, false);
        }
    } else if (kind == SET_RESIDUE && v->ndim >= 2) {
        text_put(&t, "%s%u residues: ", shape, w);
        put_rows(&t, v, sys, rows, w, true);
    } else {
        // Units, or sets, and their sizes; residues of one name with it, "60 residues ALA"
        const size_t count = v->ndim >= 2 ? w : n - num_empty;
        text_put(&t, "%s%zu %s", v->ndim >= 2 ? shape : "", count, set_kind_noun(kind, count != 1));
        if (kind == SET_RESIDUE) {
            md_str_t first = {0};
            bool same = true;
            for (size_t i = 0; i < n && same; ++i) {
                if (vial_val_is_missing(v, i) || !vial_sets_size(v->sets, (uint32_t)i)) continue;
                const md_residue_idx_t r = md_system_residue_find_by_atom_idx(sys, vial_sets_items(v->sets, (uint32_t)i)[0]);
                const md_str_t nm = r >= 0 ? md_system_residue_name(sys, (size_t)r) : (md_str_t){0};
                if (!first.ptr) first = nm;
                else same = md_str_eq(first, nm);
            }
            if (same && first.len) text_put(&t, " %.*s", (int)first.len, first.ptr);
        }
        if (kind == SET_OTHER) text_put(&t, lo == hi ? " of %u particles" : " of %u to %u particles", lo, hi);
        else if (lo == hi) text_put(&t, lo == 1 ? ", 1 particle each" : ", %u particles each", lo);
        else text_put(&t, ", %u to %u particles each", lo, hi);
    }
    if (num_empty && kind != SET_EMPTY) text_put(&t, "; %zu empty", num_empty);
    return t.len;
}

// The level the first dimension of IR value v runs over, as the checker knows it
static uint8_t value_level(const vial_ir_t* ir, vial_ssa_t v) {
    const vial_type_t* t = &ir->values[v].type;
    const uint32_t d = t->ndim ? t->dims[0].desc : 0;
    return d && ir->descs ? ir->descs[d].level : VIAL_LEVEL_NONE;
}

// A value as hover shows it: sets described, anything else printed as the reference prints values
static size_t hover_print(char* buf, size_t cap, const vial_val_t* val, const md_system_t* sys, uint8_t level, double scale) {
    const size_t len = sets_text(buf, cap, val, sys, level);
    return len ? len : vial_val_print_scaled(buf, cap, val, 6, scale);
}

static bool trajectory_value(const md_vial_eval_t* e, vial_ssa_t v, int64_t frame, vial_val_t* one) {
    if (!e || !md_atomic_load64(&e->done)) return false;
    const vial_ssa_t rv = md_vial__run_value(e->prog, v);
    const vial_val_t* val = rv ? vial_interp_at(&e->in, rv, frame) : NULL;
    if (!val) return false;
    *one = *val;
    if (!(val->flags & VIAL_VAL_FRAMES)) return true;
    // A series kept whole, as smooth gives: its frame
    if (frame < 0 || frame >= (int64_t)val->dims[0] || val->missing) return false;
    one->flags &= ~VIAL_VAL_FRAMES;
    one->ndim -= 1;
    memmove(one->dims, one->dims + 1, one->ndim * sizeof(uint32_t));
    size_t inner = 1;
    for (uint8_t q = 0; q < one->ndim; ++q) inner *= one->dims[q];
    one->data = (uint8_t*)val->data + (size_t)frame * inner * vial_dtype_size(val->dtype);
    return true;
}

bool md_vial_eval_hover(const md_vial_eval_t* e, uint32_t offset, int64_t frame, char* buf, size_t cap) {
    if (buf && cap) buf[0] = 0;
    if (!e || !buf || !cap) return false;
    const vial_ir_t* ir = md_vial__ir(e->prog);
    const vial_ssa_t v = md_vial__hover_value(e->prog, offset, NULL);
    if (!ir || !v || v >= md_array_size(ir->values)) return false;
    // A value over the trajectory needs every frame: the evaluation's, once it has finished and if it computed it
    if (ir->values[v].type.stage == VIAL_STAGE_TRAJECTORY) {
        vial_val_t one;
        if (!trajectory_value(e, v, frame, &one)) return false;
        hover_print(buf, cap, &one, e->sys, value_level(ir, v), 1.0);
        return true;
    }
    point_t pt;
    const vial_val_t* val = point_eval(&pt, e->prog, e->sys, e->run, e->times, e->num_frames, frame, NULL, v, false);
    if (val) hover_print(buf, cap, val, e->sys, value_level(ir, v), 1.0);
    point_free(&pt);
    return val != NULL;
}

// ### DRAWING ###

#define DRAW_MAX_PRIMS 10000
#define DRAW_MAX_SPHERES 1000

typedef struct draw_out_t {
    md_vial_drawing_t*  d;
    md_allocator_i*     alloc;
    int64_t             only;       // the element drawn alone, or -1
    size_t              count;      // primitives and labels so far
    md_vial_prim_t*     spheres;    // held back until every one is known, for draw_spheres to choose from
    int64_t             frame;      // which spheres are drawn of more than DRAW_MAX_SPHERES
    int64_t             col;        // of sets with a last dimension, the column drawn alone, or -1
} draw_out_t;

static bool draw_room(draw_out_t* o) {
    if (o->count >= DRAW_MAX_PRIMS) { o->d->num_omitted += 1; return false; }
    o->count += 1;
    return true;
}

static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdull; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ull; x ^= x >> 33;
    return x;
}

static uint64_t gcd64(uint64_t a, uint64_t b) { while (b) { const uint64_t t = a % b; a = b; b = t; } return a; }

// The spheres held back: every one when there are at most DRAW_MAX_SPHERES, else that many, a different choice for each
// frame. Many spheres say little one by one (within's of a protein overlap into one blob) and cost viamd three circles
// each; the first ones would all be of the first residues. They are taken a stride apart from a start the frame picks,
// the stride near n/φ and prime to n, so they are spread over the indices, and so over space where the indices follow
// it, never twice the same; playing, the choice moves from frame to frame. The same frame draws the same spheres.
static void draw_spheres(draw_out_t* o) {
    const size_t n = md_array_size(o->spheres);
    if (!n) return;
    const size_t m = MD_MIN(n, (size_t)DRAW_MAX_SPHERES);
    size_t start = 0, stride = 1;
    if (m < n) {
        start = (size_t)(mix64((uint64_t)o->frame * 0x9e3779b97f4a7c15ull + 1) % n);
        stride = (size_t)((double)n * 0.6180339887498949) | 1;
        while (gcd64(stride, n) != 1) ++stride;
    }
    for (size_t j = 0, i = start; j < m; ++j, i = (i + stride) % n) {
        if (!draw_room(o)) return;
        md_array_push(o->d->prims, o->spheres[i], o->alloc);
    }
    o->d->num_omitted += n - m;
}


static void draw_label(draw_out_t* o, const float pos[3], uint32_t element, const vial_prim_t* p) {
    if (!draw_room(o)) return;
    md_vial_label_t l = {.pos = {pos[0], pos[1], pos[2]}, .element = element, .text = md_alloc_str(o->alloc, p->text), .value = p->value, .unit = p->unit};
    md_array_push(o->d->labels, l, o->alloc);
}

static void draw_group(draw_out_t* o, uint32_t element, const uint32_t* atoms, uint32_t n) {
    md_vial_group_t g = {.element = element, .beg = (uint32_t)md_array_size(o->d->atoms)};
    if (n) md_array_push_array(o->d->atoms, atoms, n, o->alloc);
    g.end = (uint32_t)md_array_size(o->d->atoms);
    md_array_push(o->d->groups, g, o->alloc);
}

static void draw_prims(draw_out_t* o, const vial_drawing_t* dr, uint32_t element) {
    if (!dr) return;
    for (uint32_t i = 0; i < dr->count; ++i) {
        const vial_prim_t* p = &dr->prims[i];
        switch (p->kind) {
        case VIAL_PRIM_HIGHLIGHT: draw_group(o, element, p->atoms, p->num_atoms); continue;
        case VIAL_PRIM_LABEL:     draw_label(o, p->p[0], element, p); continue;
        default: break;
        }
        static const md_vial_prim_kind_t kinds[] = {
            [VIAL_PRIM_MARKER] = MD_VIAL_PRIM_MARKER, [VIAL_PRIM_LINE] = MD_VIAL_PRIM_LINE, [VIAL_PRIM_ARROW] = MD_VIAL_PRIM_ARROW,
            [VIAL_PRIM_SPHERE] = MD_VIAL_PRIM_SPHERE, [VIAL_PRIM_ARC] = MD_VIAL_PRIM_ARC, [VIAL_PRIM_DISK] = MD_VIAL_PRIM_DISK,
        };
        md_vial_prim_t q = {.kind = kinds[p->kind], .element = element, .r = p->r};
        memcpy(q.p, p->p, sizeof(q.p));
        if (p->kind == VIAL_PRIM_SPHERE && !p->labelled) {
            // Counted when chosen, by draw_spheres
            md_array_push(o->spheres, q, o->alloc);
            continue;
        }
        if (!draw_room(o)) continue;
        md_array_push(o->d->prims, q, o->alloc);
        if (!p->labelled) continue;
        // A line's label at its middle, an arc's inside the angle
        float at[3];
        for (int k = 0; k < 3; ++k) {
            at[k] = p->kind == VIAL_PRIM_ARC ? p->p[0][k] + 0.25f * ((p->p[1][k] - p->p[0][k]) + (p->p[2][k] - p->p[0][k]))
                                             : 0.5f * (p->p[0][k] + p->p[1][k]);
        }
        draw_label(o, at, element, p);
    }
}

// A value by its type: sets as their particles, points (Å, a last dimension of 3) as markers, anything else nothing
static void draw_by_type(draw_out_t* o, const vial_val_t* v, const vial_type_t* t) {
    const size_t n = v->dtype == VIAL_DT_SET ? (v->ndim ? vial_val_count(v) : 1) : vial_val_count(v);
    if (v->dtype == VIAL_DT_SET && v->sets) {
        o->d->num_elements = n;
        const size_t width = o->col >= 0 && v->ndim && v->dims[v->ndim - 1] > (uint32_t)o->col ? v->dims[v->ndim - 1] : 0;
        for (size_t i = 0; i < n; ++i) {
            if (o->only >= 0 && (int64_t)i != o->only) continue;
            if (width && i % width != (size_t)o->col) continue;
            draw_group(o, (uint32_t)i, vial_sets_items(v->sets, (uint32_t)i), vial_sets_size(v->sets, (uint32_t)i));
        }
        return;
    }
    md_unit_t length;
    vial_unit_name(MD_STR_LIT("angstrom"), &length);
    const bool pts = (v->dtype == VIAL_DT_FLOAT || v->dtype == VIAL_DT_FLOAT64) && v->ndim >= 1 && v->dims[v->ndim - 1] == 3 && v->data &&
                     t->unit_kind == VIAL_UNIT_KNOWN && md_unit_base_equal(t->unit, length);
    o->d->num_elements = pts ? n / 3 : n;
    if (!pts) return;
    for (size_t i = 0; i < n / 3; ++i) {
        if (o->only >= 0 && (int64_t)i != o->only) continue;
        md_vial_prim_t q = {.kind = MD_VIAL_PRIM_MARKER, .element = (uint32_t)i};
        bool ok = true;
        for (int k = 0; k < 3; ++k) {
            const size_t at = 3 * i + (size_t)k;
            q.p[0][k] = v->dtype == VIAL_DT_FLOAT ? ((const float*)v->data)[at] : (float)((const double*)v->data)[at];
            ok = ok && !vial_val_is_missing(v, at) && isfinite(q.p[0][k]);
        }
        if (ok && draw_room(o)) md_array_push(o->d->prims, q, o->alloc);
    }
}

static void draw_value(draw_out_t* o, const vial_val_t* v, const vial_type_t* t) {
    // The drawing attached, or the value itself when it is a drawing
    const vial_val_t* d = v->drawn ? v->drawn : v->dtype == VIAL_DT_DRAWING ? v : NULL;
    if (!d) { draw_by_type(o, v, t); return; }
    const size_t n = vial_val_count(d);
    o->d->num_elements = n;
    if (!d->data) return;
    for (size_t i = 0; i < n; ++i) {
        if (o->only >= 0 && (int64_t)i != o->only) continue;
        if (vial_val_is_missing(d, i)) continue;
        draw_prims(o, ((const vial_drawing_t* const*)d->data)[i], (uint32_t)i);
    }
}

static bool draw_done(md_vial_drawing_t* d, bool ok) {
    d->num_prims = md_array_size(d->prims);
    d->num_labels = md_array_size(d->labels);
    d->num_groups = md_array_size(d->groups);
    d->num_poses = md_array_size(d->poses);
    return ok;
}

// The sdf op that makes v, VIAL_IR_NO_OP for another value
static uint32_t sdf_op(const vial_ir_t* ir, vial_ssa_t v) {
    const uint32_t op = ir->values[v].op;
    if (op == VIAL_IR_NO_OP || ir->ops[op].kind != VIAL_IR_BUILTIN || strcmp(vial_builtin_at(ir->ops[op].aux)->name, "sdf")) return VIAL_IR_NO_OP;
    return op;
}

// An sdf drawn: its structures where the frame drawn has them, each with the pose that places the volume on it. What
// places it is set up as the evaluation sets it up, from the static arguments and frame 0, in an interpreter of its
// own; nothing is added, so no evaluation is needed.
static bool draw_sdf(draw_out_t* o, const md_vial_draw_desc_t* desc, const vial_ir_t* ir, uint32_t opi, const double* times, int64_t num_frames) {
    const vial_ir_op_t* op = &ir->ops[opi];
    if (op->num_args > 16) return false;
    point_t pt;
    memset(&pt, 0, sizeof(pt));
    pt.arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    pt.h = (hover_frames_t){.sys = desc->sys, .run = desc->run, .times = times, .num_frames = num_frames, .alloc = pt.arena, .state = {.alloc = pt.arena}};
    md_system_state_init(&pt.h.state, desc->sys->atom.count);
    vial_sys_init(&pt.vs, desc->sys, pt.arena);
    bool ok = vial_interp_init(&pt.in, ir, &pt.vs, desc->sys, md_get_heap_allocator());
    pt.in.run = desc->run;
    pt.have_in = ok;
    vial_interp_t* in = &pt.in;
    // Its static arguments alone: the target and the weights are what frames add
    vial_ssa_t roots[16];
    uint32_t nr = 0;
    for (uint32_t k = 0; ok && k < op->num_args; ++k) {
        const vial_ssa_t a = ir->args[op->arg_beg + k];
        if (a && ir->values[a].type.stage == VIAL_STAGE_STATIC) roots[nr++] = a;
    }
    if (ok) {
        vial_interp_only(in, roots, nr);
        in->load_frame = hover_load;
        in->load_user = &pt.h;
        ok = vial_interp_static(in);
    }
    const vial_val_t* av[16] = {0};
    for (uint32_t k = 0; ok && k < op->num_args; ++k) {
        const vial_ssa_t a = ir->args[op->arg_beg + k];
        av[k] = a && ir->values[a].type.stage == VIAL_STAGE_STATIC && in->state[a] ? &in->vals[a] : NULL;
    }
    vial_volume_t vol;
    memset(&vol, 0, sizeof(vol));
    if (ok) {
        // Frame 0, kept: the next frame read takes the reader's state
        vial_frame_t first;
        float* xyz0 = NULL;
        if (hover_load(&pt.h, 0, &first)) {
            xyz0 = md_alloc(pt.arena, first.num_atoms * 3 * sizeof(float));
            memcpy(xyz0, first.xyz, first.num_atoms * 3 * sizeof(float));
            first.xyz = xyz0;
        }
        vial_kctx_t k = {.in = in, .op = op, .alloc = pt.arena, .map_index = -1};
        ok = vial_volume_begin(&k, &vol, "sdf", av, op->num_args ? ir->names + op->arg_beg : NULL, op->num_args, xyz0 ? &first : NULL, false, pt.arena);
    }
    vial_frame_t fr = {0};
    if (ok) {
        if (desc->state) {
            ok = desc->state->num_atoms == desc->sys->atom.count && desc->state->xyz;
            if (ok) fr = (vial_frame_t){.xyz = (const float*)desc->state->xyz, .num_atoms = desc->state->num_atoms, .cell = desc->state->unitcell};
        } else {
            ok = hover_load(&pt.h, desc->frame, &fr);
        }
    }
    if (ok) {
        o->d->num_elements = 1;
        for (uint32_t s = 0; s < vol.num_structures; ++s) {
            md_float4x4_t M;
            if (!vial_volume_pose(&vol, s, fr.xyz, fr.num_atoms, &fr.cell, &M)) continue;
            uint32_t n;
            const uint32_t* atoms = vial_volume_structure(&vol, s, &n);
            md_vial_pose_t ps = {.beg = (uint32_t)md_array_size(o->d->atoms)};
            md_array_push_array(o->d->atoms, atoms, n, o->alloc);
            ps.end = (uint32_t)md_array_size(o->d->atoms);
            memcpy(ps.m, M.elem, sizeof(ps.m));
            md_array_push(o->d->poses, ps, o->alloc);
        }
    }
    vial_volume_free(&vol);
    point_free(&pt);
    return ok;
}

// The attr op that makes v, VIAL_IR_NO_OP for another value
static uint32_t attr_op(const vial_ir_t* ir, vial_ssa_t v) {
    const uint32_t op = ir->values[v].op;
    if (op == VIAL_IR_NO_OP || ir->ops[op].kind != VIAL_IR_BUILTIN || strcmp(vial_builtin_at(ir->ops[op].aux)->name, "attr")) return VIAL_IR_NO_OP;
    return op;
}

// An attr() drawn: the groups of the system its terms are of (md_edr_term_groups), Coul-SR:Protein-SOL as Protein and
// SOL, each a group of the drawing of its own so that each is told apart, and once only where a group is of several
// terms (attr('edr/coul_sr_*')), as an element of the first member that names it. Of one member of an array drawn alone,
// that member's groups. The groups are known from the
// path alone, which is constant, so nothing is evaluated. False for a path that names no attribute.
static bool draw_attr(draw_out_t* o, const md_vial_draw_desc_t* desc, const vial_ir_t* ir, uint32_t opi) {
    const vial_ir_op_t* op = &ir->ops[opi];
    if (op->num_args < 1 || md_str_empty(desc->run)) return false;
    const vial_ssa_t a = ir->args[op->arg_beg];
    if (!a || ir->values[a].op == VIAL_IR_NO_OP || ir->ops[ir->values[a].op].kind != VIAL_IR_CONST) return false;
    const vial_val_t* pv = &ir->consts[ir->ops[ir->values[a].op].aux];
    if (pv->dtype != VIAL_DT_STR || pv->ndim || !pv->data) return false;
    const md_str_t pattern = *(const md_str_t*)pv->data;
    const md_system_t* sys = desc->sys;

    // The members, as the check found them: one path, or every attribute of the run the pattern matches, in path order
    md_array(md_str_t) terms = 0;
    const md_str_t run = desc->run;
    const bool glob = vial_is_glob(pattern);
    for (md_attribute_iter_t it = md_attributes_iter(&sys->attributes, run); md_attributes_next(&it);) {
        const md_str_t path = it.attr->path;
        if (path.len <= run.len + 1 || path.ptr[run.len] != '/') continue;
        const md_str_t rel = {path.ptr + run.len + 1, path.len - run.len - 1};
        if (glob ? !vial_glob(pattern, rel) : !md_str_eq(pattern, rel)) continue;
        if (!md_attribute_type_is_numeric(it.attr->format.type)) continue;
        md_array_push(terms, md_str_empty(it.attr->label) ? md_attribute_leaf(it.attr) : it.attr->label, o->alloc);
    }
    const size_t n = md_array_size(terms);
    if (!n) return false;
    o->d->num_elements = glob ? n : 1;
    if (!sys->group.count) return true;

    // Each group once, as an element of the first member that names it; of one member drawn alone, its groups
    uint8_t* drawn = md_alloc(o->alloc, sys->group.count);
    memset(drawn, 0, sys->group.count);
    const uint32_t N = (uint32_t)sys->atom.count;
    for (size_t m = 0; m < n; ++m) {
        if (glob && o->only >= 0 && (int64_t)m != o->only) continue;
        md_edr_term_groups_t tg;
        if (!md_edr_term_groups(&tg, sys, terms[m])) continue;
        for (uint32_t k = 0; k < tg.count; ++k) {
            const uint32_t gi = tg.group[k];
            if (gi >= sys->group.count || drawn[gi]) continue;
            drawn[gi] = 1;
            const md_bitset_t g = md_bitset_and(sys->group.atoms[gi], md_bitset_range(0, N), o->alloc);
            const size_t count = md_bitset_count(g);
            uint32_t* atoms = md_alloc(o->alloc, (count ? count : 1) * sizeof(uint32_t));
            md_bitset_extract_indices(atoms, count, g);
            draw_group(o, glob ? (uint32_t)m : 0, atoms, (uint32_t)count);
        }
    }
    return true;
}

bool md_vial_draw(md_vial_drawing_t* out, const md_vial_draw_desc_t* desc, uint32_t expr, md_allocator_i* alloc) {
    if (!out) return false;
    memset(out, 0, sizeof(*out));
    if (!desc || !desc->prog || !desc->sys || !alloc) return false;
    const vial_ir_t* ir = md_vial__ir(desc->prog);
    md_vial__pick_t pick;
    const vial_ssa_t v = md_vial__expr_target(desc->prog, expr, &pick);
    if (!ir || !v || v >= md_array_size(ir->values)) return false;
    if (pick.narrow) {
        // One item of a list argument: the script with the list as that item, and the selection drawn there
        uint32_t ne;
        md_vial_program_t* np = md_vial__narrowed(desc->prog, &pick, desc->sys, desc->run, &ne);
        if (!np) return false;
        md_vial_draw_desc_t nd = *desc;
        nd.prog = np;
        nd.eval = NULL;
        const bool ok = md_vial_draw(out, &nd, ne, alloc);
        md_vial_program_free(np);
        return ok;
    }
    const vial_type_t* t = &ir->values[v].type;
    draw_out_t o = {.d = out, .alloc = alloc, .only = desc->element, .frame = desc->frame, .col = pick.col};
    const uint32_t so = sdf_op(ir, v);
    if (so != VIAL_IR_NO_OP) {
        md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
        int64_t num_frames = 0;
        const double* times = desc->eval ? desc->eval->times : run_times(desc->sys, desc->run, arena, &num_frames);
        if (desc->eval) num_frames = desc->eval->num_frames;
        const bool ok = draw_sdf(&o, desc, ir, so, times, num_frames);
        md_arena_allocator_destroy(arena);
        return draw_done(out, ok);
    }
    const uint32_t ao = attr_op(ir, v);
    if (ao != VIAL_IR_NO_OP) return draw_done(out, draw_attr(&o, desc, ir, ao));
    if (t->stage == VIAL_STAGE_TRAJECTORY) {
        // Over the trajectory: the evaluation's value, drawn by its type
        vial_val_t one;
        if (!trajectory_value(desc->eval, v, desc->frame, &one)) return false;
        one.drawn = NULL;
        draw_value(&o, &one, t);
        draw_spheres(&o);
        return draw_done(out, true);
    }
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    int64_t num_frames = 0;
    const double* times = desc->eval ? desc->eval->times : run_times(desc->sys, desc->run, arena, &num_frames);
    if (desc->eval) num_frames = desc->eval->num_frames;
    point_t pt;
    const vial_val_t* val = point_eval(&pt, desc->prog, desc->sys, desc->run, times, num_frames, desc->frame, desc->state, v, true);
    if (val) { draw_value(&o, val, t); draw_spheres(&o); }
    point_free(&pt);
    md_arena_allocator_destroy(arena);
    return draw_done(out, val != NULL);
}

size_t md_vial_value_text(char* buf, size_t cap, const md_vial_draw_desc_t* desc, uint32_t expr) {
    if (buf && cap) buf[0] = 0;
    if (!buf || !cap || !desc || !desc->prog || !desc->sys) return 0;
    const vial_ir_t* ir = md_vial__ir(desc->prog);
    md_vial__pick_t pick;
    const vial_ssa_t v = md_vial__expr_target(desc->prog, expr, &pick);
    if (!ir || !v || v >= md_array_size(ir->values)) return 0;
    if (pick.narrow) {
        uint32_t ne;
        md_vial_program_t* np = md_vial__narrowed(desc->prog, &pick, desc->sys, desc->run, &ne);
        if (!np) return 0;
        md_vial_draw_desc_t nd = *desc;
        nd.prog = np;
        nd.eval = NULL;
        const size_t len = md_vial_value_text(buf, cap, &nd, ne);
        md_vial_program_free(np);
        return len;
    }
    const double scale = desc->value_scale != 0.0 ? desc->value_scale : 1.0;
    if (ir->values[v].type.stage == VIAL_STAGE_TRAJECTORY) {
        vial_val_t one;
        if (!trajectory_value(desc->eval, v, desc->frame, &one)) return 0;
        return hover_print(buf, cap, &one, desc->sys, value_level(ir, v), scale);
    }
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    int64_t num_frames = 0;
    const double* times = desc->eval ? desc->eval->times : run_times(desc->sys, desc->run, arena, &num_frames);
    if (desc->eval) num_frames = desc->eval->num_frames;
    point_t pt;
    const vial_val_t* val = point_eval(&pt, desc->prog, desc->sys, desc->run, times, num_frames, desc->frame, desc->state, v, false);
    const size_t len = val ? hover_print(buf, cap, val, desc->sys, value_level(ir, v), scale) : 0;
    point_free(&pt);
    md_arena_allocator_destroy(arena);
    return len;
}

#define VALUE_MAX ((size_t)1 << 22)

// val as numbers into out, from alloc, with what its type t of ir knows of them
static bool value_out(md_vial_value_t* out, const vial_val_t* val, const vial_ir_t* ir, const vial_type_t* t, vial_sys_t* vs,
                      md_allocator_i* alloc) {
    if (!val || !val->data || val->ndim > 2 || (val->flags & VIAL_VAL_FRAMES)) return false;
    if (val->dtype != VIAL_DT_BOOL && val->dtype != VIAL_DT_INT && val->dtype != VIAL_DT_FLOAT && val->dtype != VIAL_DT_FLOAT64) return false;
    size_t n = 1;
    for (uint8_t d = 0; d < val->ndim; ++d) n *= val->dims[d];
    if (n > VALUE_MAX) return false;
    out->ndim = val->ndim;
    for (uint8_t d = 0; d < val->ndim; ++d) out->dims[d] = val->dims[d];
    out->truth = val->dtype == VIAL_DT_BOOL;
    out->data = md_alloc(alloc, (n ? n : 1) * sizeof(double));
    for (size_t i = 0; i < n; ++i) out->data[i] = vial_val_is_missing(val, i) ? NAN : vial_arg_num(val, i);
    out->unit = t->unit_kind == VIAL_UNIT_KNOWN ? t->unit : md_unit_none();
    if ((t->flags & VIAL_TYPE_PERIODIC) && t->period_end > t->period_beg) {
        out->has_period = true;
        out->period[0] = t->period_beg;
        out->period[1] = t->period_end;
    }
    // What the checker knows of a dimension is of the value computed when it is as long
    if (t->ndim == val->ndim) {
        for (uint8_t d = 0; d < val->ndim; ++d) if (t->dims[d].n == val->dims[d]) out->labels[d] = dim_labels(ir, t, d, vs, alloc);
    }
    return true;
}

// How out is plotted: the way of the builtin that gives IR value v, mapped over elements or not, else by its shape; none
// when that way does not fit the shape
static void value_plot(md_vial_value_t* out, const vial_ir_t* ir, vial_ssa_t v, md_allocator_i* alloc) {
    const vial_builtin_t* b = value_builtin(ir, v);
    uint8_t plot = b ? b->plot : MD_VIAL_PLOT_NONE;
    if (!plot) {
        if (out->ndim == 1 && !out->truth) plot = MD_VIAL_PLOT_HISTOGRAM;
        else if (out->ndim == 2 && out->labels[0] && out->labels[1]) plot = MD_VIAL_PLOT_HEATMAP;
    }
    bool fits = false;
    switch (plot) {
    case MD_VIAL_PLOT_HISTOGRAM: fits = out->ndim == 1 || out->ndim == 2; break;
    case MD_VIAL_PLOT_BINS:      fits = out->has_range && (out->ndim == 1 || out->ndim == 2); break;
    case MD_VIAL_PLOT_HEATMAP:   fits = out->ndim == 2; break;
    default: break;
    }
    out->plot = fits ? plot : MD_VIAL_PLOT_NONE;
    // Its components, when the value has as many along its last dimension
    if (fits && out->ndim == 2 && !out->labels[1]) out->labels[1] = component_labels(b, out->dims[1], alloc);
}

bool md_vial_value(md_vial_value_t* out, const md_vial_draw_desc_t* desc, uint32_t expr, md_allocator_i* alloc) {
    if (out) memset(out, 0, sizeof(*out));
    if (!out || !alloc || !desc || !desc->prog || !desc->sys) return false;
    const vial_ir_t* ir = md_vial__ir(desc->prog);
    md_vial__pick_t pick;
    const vial_ssa_t v = md_vial__expr_target(desc->prog, expr, &pick);
    if (!ir || !v || v >= md_array_size(ir->values)) return false;
    if (pick.narrow) {
        uint32_t ne;
        md_vial_program_t* np = md_vial__narrowed(desc->prog, &pick, desc->sys, desc->run, &ne);
        if (!np) return false;
        md_vial_draw_desc_t nd = *desc;
        nd.prog = np;
        nd.eval = NULL;
        const bool ok = md_vial_value(out, &nd, ne, alloc);
        md_vial_program_free(np);
        return ok;
    }
    const vial_type_t* t = &ir->values[v].type;
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    vial_sys_t vs;
    vial_sys_init(&vs, desc->sys, arena);
    bool ok = false;
    if (t->stage == VIAL_STAGE_TRAJECTORY) {
        const md_vial_eval_t* e = desc->eval;
        vial_val_t one;
        if (trajectory_value(e, v, desc->frame, &one) && value_out(out, &one, ir, t, &vs, alloc)) {
            ok = true;
            out->has_range = value_range(e->ir, &e->in, false, md_vial__run_value(e->prog, v), out->range, &out->range_unit);
        }
    } else {
        int64_t num_frames = 0;
        const double* times = desc->eval ? desc->eval->times : run_times(desc->sys, desc->run, arena, &num_frames);
        if (desc->eval) num_frames = desc->eval->num_frames;
        point_t pt;
        const vial_val_t* val = point_eval(&pt, desc->prog, desc->sys, desc->run, times, num_frames, desc->frame, desc->state, v, false);
        if (val && value_out(out, val, ir, t, &vs, alloc)) {
            ok = true;
            out->has_range = value_range(ir, &pt.in, true, v, out->range, &out->range_unit);
        }
        point_free(&pt);
    }
    if (ok) value_plot(out, ir, v, alloc);
    md_arena_allocator_destroy(arena);
    return ok;
}

// ### FILTERS ###

#define FILTER_HEAD "_filter = (\n"

// Whether expr reads name: as a word of its own
static bool expr_reads(md_str_t expr, md_str_t name) {
    for (size_t i = 0; name.len && i + name.len <= expr.len; ++i) {
        if (strncmp(expr.ptr + i, name.ptr, name.len)) continue;
        const char a = i ? expr.ptr[i - 1] : ' ', z = i + name.len < expr.len ? expr.ptr[i + name.len] : ' ';
        const bool wa = (a >= 'a' && a <= 'z') || (a >= 'A' && a <= 'Z') || (a >= '0' && a <= '9') || a == '_' || a == '.';
        const bool wz = (z >= 'a' && z <= 'z') || (z >= 'A' && z <= 'Z') || (z >= '0' && z <= '9') || z == '_';
        if (!wa && !wz) return true;
    }
    return false;
}

// A selection of the program as a filter reads it by name: one set, or an array of them of one or two dimensions. copy:
// the value does not outlive the call (a recipe's), so its particles are copied.
static bool named_set_of(md_vial_named_set_t* ns, md_str_t name, const vial_val_t* v, md_allocator_i* arena, bool copy) {
    if (v->dtype != VIAL_DT_SET || !v->sets || v->ndim > 2) return false;
    const vial_sets_t* s = v->sets;
    uint32_t count = 1;
    for (uint8_t d = 0; d < v->ndim; ++d) count *= v->dims[d];
    if (s->count != count || (v->ndim == 0 && count != 1)) return false;
    const uint32_t total = s->offset[count];
    memset(ns, 0, sizeof(*ns));
    ns->name = name;
    ns->num_atoms = total - s->offset[0];
    ns->atoms = ns->num_atoms ? s->idx + s->offset[0] : NULL;     // empty sets have no idx
    if (copy) {
        uint32_t* at = md_alloc(arena, (ns->num_atoms ? ns->num_atoms : 1) * sizeof(uint32_t));
        if (ns->num_atoms) memcpy(at, ns->atoms, ns->num_atoms * sizeof(uint32_t));
        ns->atoms = at;
    }
    if (v->ndim) {
        uint32_t* off = md_alloc(arena, (count + 1) * sizeof(uint32_t));
        for (uint32_t i = 0; i <= count; ++i) off[i] = s->offset[i] - s->offset[0];
        ns->ndim = v->ndim;
        ns->dims[0] = v->dims[0];
        ns->dims[1] = v->ndim > 1 ? v->dims[1] : 0;
        ns->offsets = off;
    }
    return true;
}

// Why a name the filter reads, which the program publishes, is not one of the filter's names: said in place of E0201
typedef struct filter_note_t {
    md_str_t name;
    char     code[6];
    char     why[200];
} filter_note_t;

static void filter_note(filter_note_t** notes, md_allocator_i* arena, md_str_t name, const char code[6], const char* fmt, ...) {
    if (!notes) return;
    filter_note_t n = {.name = name};
    memcpy(n.code, code, 5);
    va_list args;
    va_start(args, fmt);
    vsnprintf(n.why, sizeof(n.why), fmt, args);
    va_end(args);
    md_array_push(*notes, n, arena);
}

// The expression as a statement of its own, with the stored selections and the program's selections as names: its
// static ones, and those it reads that are not known when compiling, evaluated: a recipe at the coordinates given,
// which makes it dynamic, and a static one the check did not compute, such as an array or'ed with an array. Where the
// program publishes a name it reads that it cannot have, why, into notes.
static md_vial_program_t* filter_compile(md_str_t expr, const md_vial_filter_desc_t* desc, md_allocator_i* arena, bool* reads_recipe,
                                         filter_note_t** notes) {
    if (reads_recipe) *reads_recipe = false;
    md_vial_named_set_t* sets = NULL;
    for (size_t i = 0; i < desc->num_sets && desc->sets; ++i) md_array_push(sets, desc->sets[i], arena);
    if (desc->prog) {
        const md_vial_output_t* o;
        const size_t n = md_vial_outputs(desc->prog, &o);
        const vial_ir_t* ir = md_vial__ir(desc->prog);
        for (size_t i = 0; ir && i < n; ++i) {
            const md_str_t name = o[i].name;
            const int nl = (int)name.len;
            bool taken = false;
            for (size_t k = 0; k < md_array_size(sets); ++k) taken |= md_str_eq(sets[k].name, name);
            if (taken) continue;
            const bool read = expr_reads(expr, name);
            if (!o[i].selection) {
                if (read) filter_note(notes, arena, name, "E0313", "`%.*s` in the script is %s, not a selection", nl, name.ptr, o[i].type);
                continue;
            }
            const bool frame = o[i].stage == MD_VIAL_STAGE_FRAME;
            if (!frame && o[i].stage != MD_VIAL_STAGE_STATIC) {
                if (read) filter_note(notes, arena, name, "E0401", "`%.*s` in the script needs the trajectory; a filter picks at one frame", nl, name.ptr);
                continue;
            }
            const vial_ssa_t v = md_vial__hover_value(desc->prog, o[i].span.beg, NULL);
            if (!v || v >= md_array_size(ir->values) || ir->values[v].op == VIAL_IR_NO_OP) {
                if (read) filter_note(notes, arena, name, "R0103", "`%.*s` in the script could not be evaluated", nl, name.ptr);
                continue;
            }
            const vial_ir_op_t* op = &ir->ops[ir->values[v].op];
            md_vial_named_set_t ns;
            if (!frame && op->kind == VIAL_IR_CONST) {
                if (named_set_of(&ns, name, &ir->consts[op->aux], arena, false)) md_array_push(sets, ns, arena);
                continue;
            }
            // Not known when compiling: evaluated as the program evaluates it, only when read
            if (!read) continue;
            if (frame && !desc->state) {
                filter_note(notes, arena, name, "E0401", "`%.*s` in the script depends on the coordinates, and there are none", nl, name.ptr);
                continue;
            }
            point_t pt;
            const vial_val_t* rv = point_eval(&pt, desc->prog, desc->sys, desc->run, NULL, 0, 0, frame ? desc->state : NULL, v, false);
            if (rv && named_set_of(&ns, name, rv, arena, true)) {
                md_array_push(sets, ns, arena);
                if (frame && reads_recipe) *reads_recipe = true;
            } else if (pt.have_in && pt.in.failed) {
                filter_note(notes, arena, name, pt.in.error.code, "`%.*s` in the script could not be evaluated: %s", nl, name.ptr, pt.in.error.message);
            } else {
                filter_note(notes, arena, name, "R0103", "`%.*s` in the script could not be evaluated", nl, name.ptr);
            }
            point_free(&pt);
        }
    }
    const size_t head = sizeof(FILTER_HEAD) - 1;
    char* src = md_alloc(arena, head + expr.len + 3);
    memcpy(src, FILTER_HEAD, head);
    if (expr.len) memcpy(src + head, expr.ptr, expr.len);
    memcpy(src + head + expr.len, "\n)\n", 3);
    const md_vial_compile_desc_t cd = {.sys = desc->sys, .run = desc->run, .sets = sets, .num_sets = md_array_size(sets)};
    return md_vial_compile((md_str_t){src, head + expr.len + 3}, &cd, arena);
}

static bool filter_fail(md_vial_filter_t* out, md_allocator_i* alloc, md_str_t expr, const char code[6], md_vial_span_t span, uint32_t base, const char* fmt, ...) {
    out->ok = false;
    memcpy(out->error.code, code, 5);
    out->error.severity = code[0] == 'R' ? MD_VIAL_SEVERITY_RUNTIME : MD_VIAL_SEVERITY_ERROR;
    // The span in expr; empty where it is about the statement around it
    if (span.beg >= base && span.end <= base + expr.len && span.end >= span.beg) out->error.span = (md_vial_span_t){span.beg - base, span.end - base};
    char buf[256];
    va_list args;
    va_start(args, fmt);
    vsnprintf(buf, sizeof(buf), fmt, args);
    va_end(args);
    out->error.message = md_alloc_str(alloc, md_str_from_cstr(buf));
    return false;
}

// What nothing written picks: every particle, as md_filter takes an empty filter for 'all'. One set, cut to the scope.
static bool filter_all(md_vial_filter_t* out, const md_vial_filter_desc_t* desc, md_allocator_i* alloc) {
    const uint32_t na = (uint32_t)desc->sys->atom.count;
    uint8_t* in_scope = NULL;
    if (desc->scope) {
        in_scope = md_alloc(alloc, na ? na : 1);
        md_memset(in_scope, 0, na);
        for (size_t i = 0; i < desc->num_scope; ++i) if (desc->scope[i] < na) in_scope[desc->scope[i]] = 1;
    }
    uint32_t* offsets = NULL;
    uint32_t* atoms = NULL;
    md_array_push(offsets, 0, alloc);
    for (uint32_t i = 0; i < na; ++i) {
        if (!in_scope || in_scope[i]) md_array_push(atoms, i, alloc);
    }
    md_array_push(offsets, (uint32_t)md_array_size(atoms), alloc);
    if (in_scope) md_free(alloc, in_scope, na ? na : 1);
    out->num_sets = 1;
    out->offsets = offsets;
    out->atoms = atoms ? atoms : md_alloc(alloc, sizeof(uint32_t));
    out->ok = true;
    return true;
}

static inline uint64_t filter_pair_key(uint32_t a, uint32_t b) {
    return ((uint64_t)MD_MIN(a, b) << 32) | MD_MAX(a, b);
}

// The flags of the bond of each pair a filter picks (md_vial_filter_t::pair_flags), atoms two by two: the system's, of
// its graph by the connectivity and of its other bonds (the elastic and metallic ones, the interactions) by their
// pairs; else the one the evaluation computed for the frame (vial_interp_t::found); else none, MD_BOND_FLAG_INACTIVE
static uint32_t* filter_pair_flags(const md_system_t* sys, const vial_interp_t* in, const uint32_t* atoms, size_t num_pairs, md_allocator_i* alloc, md_allocator_i* temp) {
    uint32_t* flags = md_alloc(alloc, MD_MAX(num_pairs, 1) * sizeof(uint32_t));
    md_hashmap32_t other = { .allocator = temp };
    md_hashmap32_t found = { .allocator = temp };
    // Those outside the graph: past the compact ones (md_bond_data_t, COMPACT), which are of it
    {
        md_atom_pair_t p;
        md_bond_flags_t f;
        const size_t total = sys->bond.count + sys->bond.interaction_count;
        for (md_bond_walk_t w = md_bond_walk(&sys->bond, sys->bond.compact_count, total); md_bond_walk_next(&w, &p, &f);) {
            if (md_bond_is_graph(f)) continue;
            md_hashmap_add(&other, filter_pair_key((uint32_t)p.idx[0], (uint32_t)p.idx[1]), (uint32_t)(w.idx - 1));
        }
    }
    const size_t num_found = in && in->found.epoch == in->frame_epoch ? md_array_size(in->found.flags) : 0;
    for (size_t i = 0; i < num_found; ++i) {
        const uint64_t key = filter_pair_key(in->found.pairs[2 * i], in->found.pairs[2 * i + 1]);
        if (!md_hashmap_get(&found, key)) md_hashmap_add(&found, key, (uint32_t)i);
    }
    const uint32_t na = (uint32_t)sys->atom.count;
    for (size_t i = 0; i < num_pairs; ++i) {
        const uint32_t a = atoms[2 * i], b = atoms[2 * i + 1];
        const uint64_t key = filter_pair_key(a, b);
        const md_bond_idx_t bi = a < na && b < na ? md_system_bond_find(sys, (md_atom_idx_t)a, (md_atom_idx_t)b) : -1;
        const uint32_t* o = NULL;
        if (bi >= 0)                                    flags[i] = (uint32_t)md_system_bond_flags(sys, bi);
        else if ((o = md_hashmap_get(&other, key)))     flags[i] = (uint32_t)md_bond_flags(&sys->bond, (md_bond_idx_t)(*o));
        else if ((o = md_hashmap_get(&found, key)))     flags[i] = in->found.flags[*o];
        else                                            flags[i] = (uint32_t)MD_BOND_FLAG_INACTIVE;
    }
    return flags;
}

// A name the filter reads and does not have (E0201) that the program has something to say of: why the filter cannot
// read the name the program publishes (notes); that the script, which writes the name, does not compile and so
// publishes nothing, with its first error; or that the name is private to it. False where it has nothing to say.
static bool filter_undefined(md_vial_filter_t* out, md_allocator_i* alloc, md_str_t expr, const md_vial_diagnostic_t* d, uint32_t base,
                             const md_vial_program_t* prog, const filter_note_t* notes) {
    if (strncmp(d->code, "E0201", 5) || d->span.beg < base || d->span.end > base + expr.len || d->span.end <= d->span.beg) return false;
    const md_str_t name = {expr.ptr + (d->span.beg - base), d->span.end - d->span.beg};
    for (size_t i = 0; i < md_array_size(notes); ++i) {
        if (!md_str_eq(notes[i].name, name)) continue;
        filter_fail(out, alloc, expr, notes[i].code, d->span, base, "%s", notes[i].why);
        return true;
    }
    if (!prog || !expr_reads(md_vial__src(prog), name)) return false;
    const int nl = (int)name.len;
    const md_vial_diagnostic_t* pd;
    const size_t npd = md_vial_diagnostics(prog, &pd);
    for (size_t i = 0; i < npd; ++i) {
        if (pd[i].severity != MD_VIAL_SEVERITY_ERROR) continue;
        filter_fail(out, alloc, expr, "E0201", d->span, base, "`%.*s` is not defined: the script does not compile (line %u, %.5s: %.*s)", nl, name.ptr,
            md_vial__line_of(prog, pd[i].span.beg), pd[i].code, (int)pd[i].message.len, pd[i].message.ptr);
        return true;
    }
    if (name.ptr[0] == '_') {
        filter_fail(out, alloc, expr, "E0201", d->span, base, "`%.*s` is private to the script: filters read its published names, which do not begin with _",
            nl, name.ptr);
        return true;
    }
    return false;
}

bool md_vial_filter(md_vial_filter_t* out, md_str_t expr, const md_vial_filter_desc_t* desc, md_allocator_i* alloc) {
    if (!out) return false;
    memset(out, 0, sizeof(*out));
    const uint32_t base = (uint32_t)(sizeof(FILTER_HEAD) - 1);
    const md_vial_span_t whole = {0, 0};
    if (!desc || !desc->sys || !alloc) return filter_fail(out, alloc ? alloc : md_get_heap_allocator(), expr, "E0101", whole, base, "no system");
    if (md_str_empty(md_str_trim(expr))) return filter_all(out, desc, alloc);
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    bool reads_recipe = false;
    filter_note_t* notes = NULL;
    md_vial_program_t* fp = filter_compile(expr, desc, arena, &reads_recipe, &notes);
    bool ok = false;
    point_t pt = {0};
    if (!fp) { filter_fail(out, alloc, expr, "E0101", whole, base, "out of memory"); goto done; }
    {
        const md_vial_diagnostic_t* dg;
        const size_t nd = md_vial_diagnostics(fp, &dg);
        for (size_t i = 0; i < nd; ++i) {
            if (dg[i].severity != MD_VIAL_SEVERITY_ERROR) continue;
            if (!filter_undefined(out, alloc, expr, &dg[i], base, desc->prog, notes)) {
                filter_fail(out, alloc, expr, dg[i].code, dg[i].span, base, "%.*s", (int)dg[i].message.len, dg[i].message.ptr);
            }
            goto done;
        }
    }
    const vial_ir_t* ir = md_vial__ir(fp);
    const vial_ssa_t v = md_vial__hover_value(fp, 0, NULL);
    if (!ir || !v || v >= md_array_size(ir->values)) { filter_fail(out, alloc, expr, "E0101", whole, base, "the filter has no value"); goto done; }
    const vial_type_t* t = &ir->values[v].type;
    if (t->dtype != VIAL_DT_SET) {
        char ty[128];
        vial_type_print(ty, sizeof(ty), t);
        filter_fail(out, alloc, expr, "E0313", (md_vial_span_t){base, base + (uint32_t)expr.len}, base, "a filter picks particles; this is %s", ty);
        goto done;
    }
    if (t->ndim > 2) { filter_fail(out, alloc, expr, "E0313", whole, base, "a filter gives a set, or an array of sets of one or two dimensions"); goto done; }
    if (t->stage == VIAL_STAGE_TRAJECTORY) { filter_fail(out, alloc, expr, "E0401", whole, base, "a filter picks at one frame; this needs the trajectory"); goto done; }
    out->dynamic = t->stage != VIAL_STAGE_STATIC || reads_recipe;
    if (out->dynamic && !desc->state) { filter_fail(out, alloc, expr, "E0401", whole, base, "it depends on the coordinates, and there are none"); goto done; }
    const vial_val_t* val = point_eval(&pt, fp, desc->sys, desc->run, NULL, 0, 0, desc->state, v, false);
    if (!val || val->dtype != VIAL_DT_SET || !val->sets) {
        if (pt.have_in && pt.in.failed) {
            filter_fail(out, alloc, expr, pt.in.error.code, pt.in.error.span, base, "%s", pt.in.error.message);
        } else {
            filter_fail(out, alloc, expr, "R0103", whole, base, "the filter could not be evaluated");
        }
        goto done;
    }
    {
        // Its sets, cut to the scope
        const uint32_t na = (uint32_t)desc->sys->atom.count;
        uint8_t* in_scope = NULL;
        if (desc->scope) {
            in_scope = md_alloc(arena, na ? na : 1);
            memset(in_scope, 0, na);
            for (size_t i = 0; i < desc->num_scope; ++i) if (desc->scope[i] < na) in_scope[desc->scope[i]] = 1;
        }
        const size_t n = val->ndim ? vial_val_count(val) : 1;
        const size_t inner = val->ndim == 2 ? val->dims[1] : 1;
        uint32_t* offsets = NULL;
        uint32_t* atoms = NULL;
        md_array_push(offsets, 0, alloc);
        size_t rows = 0;
        for (size_t r = 0; r < n / inner; ++r) {
            const size_t mark_a = md_array_size(atoms), mark_o = md_array_size(offsets);
            bool keep = true;
            for (size_t q = 0; q < inner; ++q) {
                const uint32_t si = (uint32_t)(r * inner + q);
                const uint32_t* it = vial_sets_items(val->sets, si);
                const uint32_t sz = vial_sets_size(val->sets, si);
                size_t got = 0;
                for (uint32_t k = 0; k < sz; ++k) {
                    if (in_scope && (it[k] >= na || !in_scope[it[k]])) continue;
                    md_array_push(atoms, it[k], alloc);
                    ++got;
                }
                md_array_push(offsets, (uint32_t)md_array_size(atoms), alloc);
                // An array's set left empty by the scope is dropped, a pair with it
                if (in_scope && val->ndim && !got) keep = false;
            }
            if (!keep) {
                md_array_shrink(atoms, mark_a);
                md_array_shrink(offsets, mark_o);
                continue;
            }
            ++rows;
        }
        out->ndim = val->ndim;
        if (val->ndim >= 1) out->dims[0] = (uint32_t)rows;
        if (val->ndim == 2) out->dims[1] = (uint32_t)inner;
        out->num_sets = md_array_size(offsets) - 1;
        out->offsets = offsets;
        out->atoms = atoms ? atoms : md_alloc(alloc, sizeof(uint32_t));
        // Pairs of one particle each: the bond of each, as the system has it or the evaluation found it
        bool pairs = out->ndim == 2 && out->dims[1] == 2;
        for (size_t k = 0; pairs && k < out->num_sets; ++k) pairs = offsets[k + 1] - offsets[k] == 1;
        if (pairs) out->pair_flags = filter_pair_flags(desc->sys, pt.have_in ? &pt.in : NULL, out->atoms, out->num_sets / 2, alloc, arena);
        out->ok = ok = true;
    }
done:
    point_free(&pt);
    if (fp) md_vial_program_free(fp);
    md_arena_allocator_destroy(arena);
    return ok;
}

bool md_vial_filter_complete(md_vial_completions_t* out, md_str_t expr, uint32_t cursor, const md_vial_filter_desc_t* desc, md_allocator_i* alloc) {
    if (!out) return false;
    memset(out, 0, sizeof(*out));
    if (!desc || !desc->sys || !alloc || cursor > expr.len) return false;
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    md_vial_program_t* fp = filter_compile(expr, desc, arena, NULL, NULL);
    const uint32_t base = (uint32_t)(sizeof(FILTER_HEAD) - 1);
    const bool ok = fp && md_vial_complete(out, fp, base + cursor, alloc);
    if (ok) {
        out->span.beg = out->span.beg >= base ? out->span.beg - base : 0;
        out->span.end = out->span.end >= base ? MD_MIN(out->span.end - base, (uint32_t)expr.len) : 0;
        // The statement's own name is no name to write
        size_t k = 0;
        for (size_t i = 0; i < out->count; ++i) if (!md_str_eq(out->items[i].label, MD_STR_LIT("_filter"))) out->items[k++] = out->items[i];
        out->count = k;
    }
    if (fp) md_vial_program_free(fp);
    md_arena_allocator_destroy(arena);
    return ok;
}
