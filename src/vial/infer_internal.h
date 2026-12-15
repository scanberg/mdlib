#pragma once

// What the parts of the type checker share: infer.c (operators, indexing, statements) and infer_sets.c (selectors, the
// predefined sets, set algebra and the set functions). Later built-ins join the same way.

#include "infer.h"
#include "select.h"

// The results of defs already checked, by the def and its arguments' types
typedef struct vx_memo_t {
    md_hashmap32_t      map;        // key -> index + 1
    vial_type_t*        results;    // md_array
    vial_value_t*       values;
    uint32_t*           funcs;      // lowering: the IR function of each, 0 when none was emitted
} vx_memo_t;

// A call to a def being checked: its own types for the def's nodes and symbols, in the def's tree
typedef struct vx_pending_t {
    uint32_t        outer, then_r, else_r, rest;    // regions: the if's, its branches', and the one going on
    uint32_t        cond;                           // the condition's value
    md_vial_span_t  span;
} vx_pending_t;

typedef struct vx_frame_t {
    struct vx_frame_t*  parent;
    const vial_tree_t*  t;          // the def's tree: the script's or the prelude's
    vial_node_id        def;
    bool                prelude;    // the def is the prelude's: its diagnostics are reported in the script
    vial_node_id        site;       // prelude: the call in the script that led here, where its diagnostics go
    md_hashmap32_t      syms;       // symbol -> slot + 1
    vial_type_t*        sym_types;  // md_array by slot
    vial_value_t*       sym_values;
    vial_node_id*       sym_prov;   // prelude: the script node a parameter's argument was written as, or 0
    uint32_t*           sym_ssa;    // lowering: the symbol's value in the IR
    vial_type_t         result;     // the returned values joined
    vial_value_t        value;      // the value returned, when there is one return and it is known
    bool                has_result;
    uint32_t            depth;
    bool                lower_failed;   // lowering: something in the body was not lowered
    // Lowering: the body's region, and the ifs per frame of which one branch returns and the other goes on. The
    // rest of the body is emitted into the branch that goes on; when it returns, the if is emitted and yields.
    uint32_t            body_region;
    vx_pending_t        pending[16];
    uint32_t            num_pending;
} vx_frame_t;

typedef struct infer_t {
    const vial_tree_t*  t;
    md_str_t               src;
    vial_diags_t*       diags;
    const vial_names_t* n;
    vial_types_t*       out;
    vial_types_t*       top;        // the script's top level: its names' types
    vial_desc_t**       descs;      // what dimensions run over, one array for every frame: the top level's
    vial_sys_t*         sys;        // NULL without a system
    vial_sets_t*        all;        // every particle, the scope of a script, once `not` needs it
    struct { md_str_t name; const vial_sets_t* sets; } predefined[32];    // predefined sets and bare selectors, once per compile
    const vial_check_t* c;          // the script's and the prelude's trees and names
    vx_frame_t*         frame;      // the def being checked, or NULL at top level
    vx_memo_t*          memo;       // a def's result by its arguments' types, shared by every frame
    struct vial_ir_t*   ir;         // lowering: the IR emitted into, or NULL when nothing is emitted
    md_allocator_i*     alloc;
    // Loops are unrolled: a break or continue reached on a static condition stops the body's statements, and the
    // loop's unrolling for a break
    uint8_t             loop_ctl;   // 0, VX_LOOP_BREAK or VX_LOOP_CONTINUE: set by the statement, read by the loop
    uint8_t             loop_depth; // the loops the statement being checked is in
    uint8_t             callee_depth;   // the calls of a value whose callee is being inferred (not_callable): bounded, as each takes frames
    uint8_t             dyn_if;     // the ifs chosen per frame it is in: a break or continue there cannot be unrolled
    // What is known of the point clouds' boxes, by a cloud type's ident - 1 (infer_vol.c)
    struct vx_cloud_t*  clouds;     // md_array, in alloc
} infer_t;

enum { VX_LOOP_BREAK = 1, VX_LOOP_CONTINUE = 2 };

vial_type_t     vx_infer(infer_t* x, vial_node_id id);
// Whether a call makes a point cloud, sdf() or density(): what keeps VIAL_TYPE_POINT_CLOUD (infer_vol.c)
bool            vx_makes_point_cloud(const infer_t* x, vial_node_id call);
void            vx_diag_fix(infer_t* x, const char code[6], vial_node_id at, const char* fix, const char* fmt, ...);
const char*     vx_tstr(const vial_type_t* t);
void            vx_set_value(infer_t* x, vial_node_id id, vial_value_t v);
vial_value_t    vx_value_of(const infer_t* x, vial_node_id id);
md_str_t           vx_text(const infer_t* x, vial_node_id id);

static inline vial_node_kind_t vx_kind(const infer_t* x, vial_node_id id) { return (vial_node_kind_t)x->t->nodes[id].kind; }
static inline vial_node_id vx_child(const infer_t* x, vial_node_id id, uint32_t i) { return vial_child(x->t, id, i); }
static inline uint32_t vx_num_children(const infer_t* x, vial_node_id id) { return x->t->nodes[id].child_count; }

// A description for the dimension of an array of sets; 0 when there is nothing to describe
uint32_t vx_desc(infer_t* x, uint8_t level, const vial_sets_t* sets);

bool vx_broadcast(const vial_type_t* a, const vial_type_t* b, vial_type_t* out);   // NumPy's, shapes only
void vx_join_stage(vial_type_t* out, const vial_type_t* a, const vial_type_t* b);  // stage, pass, missing

// The read over the trajectory in which a value is complete: 0 static, a frame value pass 1 at the earliest
static inline uint8_t vx_pass(const vial_type_t* t) { return t->stage != VIAL_STAGE_STATIC && t->pass == 0 ? 1 : t->pass; }
bool vx_extent_join(vial_extent_t a, vial_extent_t b, vial_extent_t* out);
void vx_check_pairing(infer_t* x, vial_node_id at, const vial_type_t* a, const vial_type_t* b);   // W0605

void vx_unit_join(infer_t* x, vial_node_id at, const char* verb, const vial_type_t* a, const vial_type_t* b, vial_type_t* out);
// Lowering: after a yield of the def's value, the ifs whose remaining branch it ended (vx_frame_t.pending)
void vx_close_pending(infer_t* x);
uint8_t vx_promote(const vial_type_t* a, const vial_type_t* b);    // NumPy 2's dtype of a and b together
uint8_t vx_operand_dtype(const vial_type_t* self, const vial_type_t* other);   // a bare float beside a float64 is one

// infer_geom.c

// What one call takes of an argument under a kind (core) and what it maps over (loop's dims); reports E0302, E0313
bool vx_split(infer_t* x, vial_node_id node, const vial_type_t* a, uint8_t kind, const char* fname, const char* pname,
              vial_type_t* core, vial_type_t* loop);

// The statements of a block; true when it surely returned
bool vx_check_block(infer_t* x, vial_node_id block);

// Binds a call's arguments to parameters, by position and then by keyword, and types each; E0202 and E0204
bool vx_bind(infer_t* x, vial_node_id call, const char* fname, const vx_param_t* params, uint32_t np, vial_node_id* args);

// A call to a geometry built-in, with kinds converting and mapping its arguments; false for other names
bool vx_call_geom(infer_t* x, vial_node_id call, const vial_builtin_t* b, vial_type_t* out);

// .xyz, .x, .y, .z on a set, and .com on a set or points; false when it is not one of them
bool vx_attr_geom(infer_t* x, vial_node_id attr, vial_node_id on, const vial_type_t* a, md_str_t name, vial_type_t* out);

// infer_defs.c

// A call to a def of the script or the prelude: its arguments bound to its parameters, split by their kinds, and its
// body checked for those types, once per distinct set of them
vial_type_t vx_call_def(infer_t* x, vial_node_id call, const vial_tree_t* t, const vial_names_t* n, md_str_t src, bool prelude, vial_node_id def);

// A call to a def given as a value, with the types of its first num arguments: fold's step
vial_type_t vx_call_def_types(infer_t* x, vial_node_id site, vial_node_id def, const vial_type_t* types, const vial_value_t* values, uint32_t num,
                              const uint32_t* ssas, uint32_t* out_ssa);

// shown() and the drawing primitives, until step 9 types drawings fully; false for other names
// A stored selection read by name: a static set of its particles in the system
bool vx_name_stored(infer_t* x, vial_node_id id, uint32_t stored, vial_type_t* out);
bool vx_call_draw(infer_t* x, vial_node_id call, const vial_builtin_t* b, vial_type_t* out);

// A symbol's type and value in the frames of the defs being checked; false when no frame binds it
bool vx_frame_get(const infer_t* x, uint32_t sym, vial_type_t* t, vial_value_t* v);
void vx_frame_set(infer_t* x, uint32_t sym, const vial_type_t* t, const vial_value_t* v, vial_node_id prov);
vial_node_id vx_frame_prov(const infer_t* x, uint32_t sym);

// The value a return gives, joined into the frame's result
void vx_frame_return(infer_t* x, vial_node_id at, const vial_type_t* t);

// infer_comp.c: comprehensions, loops, fold, frame() and time()
vial_type_t vx_listcomp(infer_t* x, vial_node_id id);
bool        vx_check_for(infer_t* x, vial_node_id s);
bool        vx_call_frames(infer_t* x, vial_node_id call, const vial_builtin_t* b, vial_type_t* out);

// infer_vol.c: the volumes, sdf and density; false for other names
bool        vx_call_volume(infer_t* x, vial_node_id call, const vial_builtin_t* b, vial_type_t* out);

// infer_math.c: reductions, math and arrays; false for other names
bool vx_call_math(infer_t* x, vial_node_id call, const vial_builtin_t* b, vial_type_t* out);

// infer_sets.c

// A call to a built-in: true when it is one infer_sets.c types (selectors, len, count, label), with its type in out
bool        vx_call_sets(infer_t* x, vial_node_id call, const vial_builtin_t* b, vial_type_t* out);
// The extent of one value per particle of a set s, the argument at node: static, with the particles it describes, when
// the set is known
vial_extent_t vx_particle_extent(infer_t* x, const vial_type_t* s, vial_node_id node);
// type= and type(s) where the data gives no force-field types, as E0208 has it
bool        vx_no_ff_types(const infer_t* x);
void        vx_report_no_ff_types(infer_t* x, vial_node_id at);

// A built-in written bare: a selector means all its units, a predefined set its particles. False for other names.
bool        vx_name_sets(infer_t* x, vial_node_id id, const vial_builtin_t* b, vial_type_t* out);

// The type and value of a set or an array of sets
vial_type_t vx_sets_type(infer_t* x, const vial_sets_t* s, vial_node_id at);

// Set algebra: the value of `a and b`, `a or b` and `not a` on known sets, or none
vial_value_t vx_sets_boolop(infer_t* x, bool is_and, const vial_value_t* a, const vial_value_t* b);
vial_value_t vx_sets_not(infer_t* x, const vial_value_t* a);

// The value of a subscript on a known set, an array of sets or an array of strings, with one index item; none when
// it is not known
vial_value_t vx_sets_subscript(infer_t* x, const vial_value_t* a, vial_node_id item, uint32_t inner);   // inner: sets per first index

// s['CA']: within each set of s, its particles of that name. A name without * or ? is the one particle of it, so the
// result is known to hold one particle per set; a set without it, or with two, gives an empty set, a missing point.
vial_type_t        vx_named(infer_t* x, vial_node_id id, vial_node_id on, vial_node_id in, const vial_type_t* a);
bool               vx_name_is_glob(md_str_t name);

// s.particle, s.atom, s.residue, ...: a selector within each set, as what a subscript or a call takes. s.particle[i] is
// the particle at position i within each set, s.residue[i] the i-th residue each set touches, with the particles it
// shares with the set; s.particle(name='O') and s.residue(name='HIS') the particles of each set that the selector
// with those keywords gives. Not a value of its own. A view finer than the units of an array of sets only.
bool               vx_is_particles_view(const infer_t* x, vial_node_id n);     // any view
uint8_t            vx_view_level(const infer_t* x, vial_node_id n, uint8_t* particle_kind, md_str_t* name);  // NONE if no view
const vial_sets_t* vx_view_units(infer_t* x, md_str_t name);  // every unit of the selector, or every particle of its kind
vial_type_t        vx_view_at(infer_t* x, vial_node_id id, vial_node_id view, vial_node_id in, const vial_type_t* a);
vial_type_t        vx_view_all(infer_t* x, vial_node_id id, vial_node_id on, const vial_type_t* a);   // s.residue alone, on one set
bool               vx_view_bare(const infer_t* x, vial_node_id id);
bool               vx_weights_ok(infer_t* x, vial_node_id n, const char* fname, const vial_type_t* points);   // weights=: 'mass', None or float[n]   // a view as a value, not the start of a subscript or call
// Positions within each set of what obj gives: one, s.particle[1], or a list, s.particle[[1, 0, 2]] and s[[1, 0, 2]] on
// one set, stacked along a new last dimension in the order listed
vial_type_t        vx_particle_at(infer_t* x, vial_node_id id, vial_node_id obj, vial_node_id in, const vial_type_t* a);
// s[['N', 'CA', 'C']]: the named particles within each set, stacked along a new last dimension
vial_type_t        vx_named_list(infer_t* x, vial_node_id id, vial_node_id on, vial_node_id in, const vial_type_t* a);
vial_type_t        vx_particles_call(infer_t* x, vial_node_id call, vial_node_id view, const vial_type_t* a);
vial_type_t        vx_view_call_at(infer_t* x, vial_node_id id, vial_node_id call, vial_node_id in, const vial_type_t* a);
// A call of a view on an array of sets whose units a position picks one of: rs.ring(...)[i]
bool               vx_is_view_call(const infer_t* x, vial_node_id n);
const vial_sets_t* vx_named_particles(infer_t* x, md_str_t name);     // every particle of the name, NULL without a system

// ### LOWERING (emit.c) ###
// The check emits the array IR as it goes: each checked node gets its value in the IR, a constant when the check knows
// its value. What cannot be lowered yet is recorded in the IR's failures, not reported: the program still checks.

typedef uint32_t vial_ssa_t;

// A built-in call's arguments by parameter, as vx_bind bound them
typedef struct vx_bound_t {
    const vx_param_t*   params;
    uint32_t            np;
    vial_node_id        args[12];
} vx_bound_t;

typedef struct vx_sig_t {
    const vx_param_t*   params;     // NULL when none is recorded
    uint32_t            np;
} vx_sig_t;

void        vx_record_sig(infer_t* x, vial_node_id call, const vx_param_t* params, uint32_t np);
void        vx_record_bind(infer_t* x, vial_node_id call, const vx_param_t* params, uint32_t np, const vial_node_id* args);
vial_ssa_t  vx_ssa(const infer_t* x, vial_node_id id);
void        vx_set_ssa(infer_t* x, vial_node_id id, vial_ssa_t v);
void        vx_emit(infer_t* x, vial_node_id id, const vial_type_t* t);    // the node's value, once it is typed
// The node's value, lowered in the unit of type from, converted to unit to: times the factor, as a float
void        vx_emit_scaled(infer_t* x, vial_node_id id, const vial_type_t* from, md_unit_t to);
void        vx_lower_fail(infer_t* x, vial_node_id id, const char* what);
md_vial_span_t vx_span(const infer_t* x, vial_node_id id);                  // in the script, for an op

// A symbol's value: in the frames of the defs being checked, then the top level
vial_ssa_t  vx_sym_ssa(const infer_t* x, uint32_t sym);
void        vx_frame_set_ssa(infer_t* x, uint32_t sym, vial_ssa_t v);
void        vx_sizes_ssa(infer_t* x, vial_types_t* out, size_t num_nodes, size_t num_syms);   // arrays sized for lowering

// The i-th of what a tuple target unpacks: an element of a tuple, or a position along the first dimension
vial_ssa_t  vx_unpack(infer_t* x, vial_node_id target, vial_ssa_t value, const vial_type_t* t, uint32_t i, const vial_type_t* et);

// Ends the top level: its yield, and the published names
void        vx_emit_finish(infer_t* x);

// A return in a def's body: a yield of its value (or None) that ends the body's function
void        vx_emit_return(infer_t* x, vial_node_id value, vial_node_id at);

// A call of a def's specialization fn, or of a nested def's body region: its arguments converted to the parameters' kinds, called once, or mapped over
// the dimensions the kinds leave
vial_ssa_t  vx_emit_call(infer_t* x, vial_node_id call, uint32_t fn, uint32_t body, const uint8_t* kinds, const uint32_t* argv, const vial_type_t* atypes,
                         const vial_type_t* loops, const vial_type_t* cores, uint32_t np, const vial_type_t* result);

// A comprehension's map, while its element is checked: the region, and what it maps over
typedef struct vx_comp_t {
    uint32_t    region;
    uint32_t    saved;          // the region to return to
    uint32_t    operands[8];
    uint32_t    num;
    bool        ok;
} vx_comp_t;

// Starts the map of a comprehension over it, whose elements are elem, bound to target: emits the iterable's value in
// the enclosing region and enters the region. False when the iterable is not lowered.
bool        vx_comp_begin(infer_t* x, vial_node_id it, vial_node_id target, const vial_type_t* elem, vx_comp_t* c);
// Ends it: yields value (and keep, when filters are given; 0 otherwise) and emits the map, of type t, as id's value
void        vx_comp_end(infer_t* x, vial_node_id id, vx_comp_t* c, uint32_t value, uint32_t keep, const vial_type_t* t);

// What follows a failed static assert never runs: the body ends there, and its def is not evaluated
void        vx_emit_unreachable(infer_t* x);

// What failed to check and was reported makes the def it is in not evaluated, without a lowering failure of its own
void        vx_emit_unreachable_mark(infer_t* x);
