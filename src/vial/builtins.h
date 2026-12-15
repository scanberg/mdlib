#pragma once

// The built-in names of VIAL: functions, selectors, predefined sets, properties and kinds.

#include "vial_internal.h"

enum {
    VIAL_BUILTIN_FUNC     = 1 << 0,     // called: f(x), or as a method or property, x.f
    VIAL_BUILTIN_SELECTOR = 1 << 1,     // a selector: called, or bare for all its units
    VIAL_BUILTIN_VALUE    = 1 << 2,     // a value written bare: a predefined set, or a selector
    VIAL_BUILTIN_PROPERTY = 1 << 3,     // after a dot: .T, .xyz, .x, .y, .z, .com
    VIAL_BUILTIN_KIND     = 1 << 4,     // a kind a parameter may be annotated with
};

// How much of an argument one call takes, a parameter's kind: what a def's annotation says, and a built-in's parameter
enum { VX_KIND_WHOLE = 0, VX_KIND_SET, VX_KIND_POINT, VX_KIND_POINTS, VX_KIND_FLOAT, VX_KIND_INT, VX_KIND_BOOL };

// The unit an argument is taken in: as it is given; a length, in Å; the unit of the call's result, for the values a
// built-in compares or chooses between; or the unit of another parameter of the call, like
enum { VIAL_ARG_AS_GIVEN = 0, VIAL_ARG_LENGTH, VIAL_ARG_RESULT, VIAL_ARG_LIKE };

// A parameter of a built-in: declared once, here, and read by the check that binds a call's arguments, by the lowering
// that converts them, by completion, by what an editor shows of a function, and by the reference's index
typedef struct vx_param_t {
    const char* name;
    uint8_t     kind;       // VX_KIND_*
    bool        required;
    uint8_t     unit;       // VIAL_ARG_*
    const char* like;       // VIAL_ARG_LIKE: the parameter whose unit it takes
    const char* def;        // its default as a script writes it, "None", "'mass'", "4"; NULL when required
} vx_param_t;

typedef struct vial_sig_t {
    const vx_param_t*   params;
    uint8_t             np;
} vial_sig_t;

#define VIAL_BUILTIN_MAX_SIGS 2

typedef struct vial_builtin_t {
    const char* name;
    uint32_t    flags;
    // How what it returns is plotted (md_vial_plot_t), 0 for by its shape, and the names of its components, along its
    // last dimension, NULL-terminated
    uint8_t             plot;
    const char* const*  components;
    // A function's forms: angle(a, b, c) and angle(points). None for what is no function.
    vial_sig_t  sigs[VIAL_BUILTIN_MAX_SIGS];
    const char* result;     // what it gives, as the reference prints a type: "float[3] Å"
    const char* doc;        // one line on what it is
    const char* group;      // the heading it is listed under in the reference's index
} vial_builtin_t;

// The parameters of the form of a built-in that has np of them: what a call is bound against. NULL when it has none.
const vx_param_t* vial_builtin_params(const char* name, uint32_t np);
// A form as a script writes it, "within(r, of)" or "com(s, weights='mass')", its kinds as annotations when kinds is set:
// the length written, the text cut at cap. 0 when the built-in has no such form.
size_t vial_builtin_signature(const vial_builtin_t* b, uint32_t form, bool kinds, char* buf, size_t cap);

const vial_builtin_t* vial_builtin_find(md_str_t name);
size_t                vial_builtin_count(void);
const vial_builtin_t* vial_builtin_at(size_t i);
uint32_t              vial_builtin_index(const vial_builtin_t* b);   // its place in the table, for the IR

// A name v1 had: the message E0701 gives, and the name to write instead
bool        vial_builtin_v1(md_str_t name, const char** message, const char** fix);

// A word that VIAL spells differently, such as centre for com; NULL when there is none
const char* vial_builtin_synonym(md_str_t word);
