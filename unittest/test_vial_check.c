// The checker, step by step

#include "utest.h"

#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_common.h>

#include <stdio.h>
#include <string.h>

#include <md_vial.h>
#include <md_pdb.h>
#include <md_system.h>

struct md_system_t;

// The diagnostics of a script as "CODE line: message | fix", one per line; compiled against sys, which may be NULL
static const char* diags_on(const char* src, const struct md_system_t* sys, md_allocator_i* alloc) {
    const md_vial_compile_desc_t desc = {.sys = sys};
    md_vial_program_t* prog = md_vial_compile(md_str_from_cstr(src), &desc, alloc);
    const md_vial_diagnostic_t* d = NULL;
    const size_t n = md_vial_diagnostics(prog, &d);
    char* out = NULL;
    for (size_t i = 0; i < n; ++i) {
        uint32_t line = 1;
        for (uint32_t k = 0; k < d[i].span.beg; ++k) line += src[k] == '\n';
        char buf[512];
        int len = snprintf(buf, sizeof(buf), "%s %u: %.*s%s%.*s\n", d[i].code, line, (int)d[i].message.len, d[i].message.ptr,
            d[i].fix.len ? " | " : "", (int)d[i].fix.len, d[i].fix.ptr);
        md_array_push_array(out, buf, (size_t)len, alloc);
    }
    md_array_push(out, '\0', alloc);
    md_vial_program_free(prog);
    return out;
}
static const char* diags_of(const char* src, md_allocator_i* alloc) { return diags_on(src, NULL, alloc); }

struct vial_check { md_allocator_i* alloc; };
UTEST_F_SETUP(vial_check) { utest_fixture->alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4)); }
UTEST_F_TEARDOWN(vial_check) { md_arena_allocator_destroy(utest_fixture->alloc); }

#define EXPECT_DIAGS(src, want) do { \
    const char* got_ = diags_of(src, utest_fixture->alloc); \
    if (strcmp(got_, want) != 0) printf("for:\n%s\ngot:\n%s\nwanted:\n%s\n", src, got_, want); \
    EXPECT_STREQ(want, got_); \
} while (0)

UTEST_F(vial_check, top_level_bindings) {
    EXPECT_DIAGS("n = 1\nm = n + 1\n", "");
    EXPECT_DIAGS("n = 1\nn = 2\n", "E0305 2: `n` is already bound on line 1\n");
    EXPECT_DIAGS("n = 1\nn += 1\n", "E0305 2: `n` is already bound on line 1; at top level a name is bound once\n");
    EXPECT_DIAGS("a, b = 1, 2\nb = 3\n", "E0305 2: `b` is already bound on line 1\n");
    // The branches of a static if each bind the name once
    EXPECT_DIAGS("c = True\nif c:\n    x = 1\nelif not c:\n    x = 2\nelse:\n    x = 3\ny = x\n", "");
    EXPECT_DIAGS("c = True\nif c:\n    x = 1\n    x = 2\n", "E0305 4: `x` is already bound on line 3\n");
    EXPECT_DIAGS("x = 0\nc = True\nif c:\n    x = 1\n", "E0305 4: `x` is already bound on line 1\n");
    // A top-level loop's variable belongs to the loop
    EXPECT_DIAGS("for r in range(3):\n    q = r\nfor r in range(4):\n    q = r\n", "");
    // __all__ once chose what is published; the _ a name starts with is the one way now
    EXPECT_DIAGS("x = 1\ny = 2\n__all__ = ['x']\n", "E0803 3: `__all__` is not part of VIAL: every top-level name is published but one that starts with _\n");
}

UTEST_F(vial_check, visibility) {
    // A top-level name is seen from the statement after its binding
    EXPECT_DIAGS("y = x\nx = 1\n", "E0201 1: `x` is used before it is bound, on line 2\n");
    // A def body sees every top-level name: it runs when called
    EXPECT_DIAGS("def f():\n    return k\nk = 2\nv = f()\n", "");
    // Hiding a built-in: the lines above still see it
    EXPECT_DIAGS("a = residue\nresidue = 5\nb = residue\n", "W0201 2: `residue` now names a variable; the built-in is hidden from here on\n");
    EXPECT_DIAGS("def distance(a, b):\n    return 0\n", "W0201 1: `distance` now names a def; the built-in is hidden from here on\n");
    // Locals, parameters, nested defs and comprehensions
    EXPECT_DIAGS("def f(a, b=1):\n    c = a + b\n    def g(x):\n        return x + c\n    return g(c)\nv = f(1)\n", "");
    EXPECT_DIAGS("v = [x * y for x in range(3) for y in range(x)]\nw = x\n", "E0201 2: `x` is not defined\n");
    EXPECT_DIAGS("def f():\n    return z\n", "E0201 2: `z` is not defined\n");
}

UTEST_F(vial_check, unknown_names) {
    EXPECT_DIAGS("c = centre(particle)\n", "E0201 1: `centre` is not defined | com\n");
    EXPECT_DIAGS("c = residuez\n", "E0201 1: `residuez` is not defined | residue\n");
    EXPECT_DIAGS("x = particle[0:zeros(4)]\n", "E0319 1: a slice's start, stop and step are ints; this is float[4]\n");
    // A keyword's range is a..b, both ends: the file's numbers, as v1's resid(1:5) was; a:b is a slice of positions
    EXPECT_DIAGS("p = particle(resid=1:5)\n",
        "E0701 1: `1:5` is v1's range; a keyword's numbers are the file's, and a range of them is a..b with both ends, as v1's: 1..5 | 1..5\n");
    EXPECT_DIAGS("p = residue(id=3:, name='ALA')\n",
        "E0701 1: `3:` is v1's range; a keyword's numbers are the file's, and a range of them is a..b with both ends\n");
    // Names are singular; the plural is a slip, with the name as its fix
    EXPECT_DIAGS("c = residues\n", "E0201 1: `residues` is not defined | residue\n");
    EXPECT_DIAGS("b = bonds(particle)\n", "E0201 1: `bonds` is not defined | bond\n");
    EXPECT_DIAGS("p = coords(particle)\n", "E0201 1: the positions of a set are particle.xyz | particle.xyz\n");
    EXPECT_DIAGS("d = 1.2 * nm\n", "E0201 1: `nm` is a unit, not a name: write it after a number, as 10 nm | 1.2 nm\n");
    EXPECT_DIAGS("c = com(residue)\nxy = c.xy\n", "E0201 2: `.xy` is not defined: VIAL has no swizzles; write c[..., 0:2] | c[..., 0:2]\n");
    EXPECT_DIAGS("c = com(residue)\nxz = c.xz\n", "E0201 2: `.xz` is not defined: VIAL has no swizzles; write c[..., [0, 2]] | c[..., [0, 2]]\n");
    EXPECT_DIAGS("c = residue.cmo\n", "E0201 1: `.cmo` is not a function or property | com\n");
    EXPECT_DIAGS("d = distance_min(residue, residue)\n", "E0701 1: `distance_min` is v1; write distance(a, b, between='closest') | distance\n");
    EXPECT_DIAGS("print(1)\n", "E0803 1: `print` is not part of VIAL; hover shows any value\n");
    // A function's name resolves after a dot, but VIAL has no methods: it calls the function, rather than drop the value
    EXPECT_DIAGS("def twice(x):\n    return 2 * x\nv = (3).twice()\nc = residue.com\n",
        "E0319 3: `.twice` is no property: VIAL calls functions, twice(3, ...)\n");
}

UTEST_F(vial_check, annotations) {
    EXPECT_DIAGS("def f(a: set, b: points, c: float = 1.0):\n    return a\n", "");
    EXPECT_DIAGS("def f(a: str):\n    return a\n",
        "E0312 1: `str` is not a parameter kind; the kinds are set, point, points, float, int and bool\n");
    EXPECT_DIAGS("def f(a) -> float:\n    return a\n", "E0312 1: a def's result is not annotated; it is inferred at each call\n");
}

// A message quotes at most the first line of source text, cut on a character, so it stays one line
UTEST_F(vial_check, quoted_source) {
    EXPECT_DIAGS("x = 1 '''kJ\nmol'''\n", "E0502 1: `'''kJ…` is not a unit\n");
    EXPECT_DIAGS("x = 2 'abcdefghijklmnopqrstuvwxyz\xC3\xA5\xC3\xA4\xC3\xB6" "abc'\n",
        "E0502 1: `'abcdefghijklmnopqrstuvwxyz\xC3\xA5\xC3\xA4…` is not a unit\n");
    EXPECT_DIAGS("def f(a: [1,\n         2]):\n    return a\n",
        "E0312 1: `[1,…` is not a parameter kind; the kinds are set, point, points, float, int and bool\n");
}

UTEST_F(vial_check, recursion) {
    EXPECT_DIAGS("def walk(n):\n    return walk(n - 1)\n", "E0802 2: `walk` calls itself; VIAL has no recursion\n");
    EXPECT_DIAGS("def a(n):\n    return b(n)\ndef b(n):\n    return a(n)\n",
        "E0802 4: `b` calls `a`, which calls `b` again; VIAL has no recursion\n");
    EXPECT_DIAGS("def a(n):\n    return n\ndef b(n):\n    return a(n) + a(1)\nv = b(2)\n", "");
}

#include <vial/vial_internal.h>
#include <vial/select.h>

// The type the checker gives the statement on a line, as "type, stage = value"; compiled against sys, which may be NULL
static const char* type_on(const char* src, uint32_t line, const struct md_system_t* sys, md_allocator_i* alloc) {
    const md_vial_compile_desc_t desc = {.sys = sys};
    md_vial_program_t* prog = md_vial_compile(md_str_from_cstr(src), &desc, alloc);
    md_vial__result_t r;
    static char out[512];
    if (!md_vial__line_result(prog, line, &r)) { snprintf(out, sizeof(out), "(none)"); }
    else {
        int n = 0;
        for (int k = 0; k < r.num_types; ++k) n += snprintf(out + n, sizeof(out) - n, "%s%s", k ? " and " : "", r.types[k]);
        n += snprintf(out + n, sizeof(out) - n, ", %s", r.stage);
        if (r.has_value) snprintf(out + n, sizeof(out) - n, " = %s", r.value);
    }
    md_vial_program_free(prog);
    return out;
}
static const char* type_at(const char* src, uint32_t line, md_allocator_i* alloc) { return type_on(src, line, NULL, alloc); }

#define EXPECT_TYPE(src, line, want) do { \
    const char* got_ = type_at(src, line, utest_fixture->alloc); \
    if (strcmp(got_, want) != 0) printf("for:\n%s\nline %d got:  %s\nwanted:      %s\n", src, line, got_, want); \
    EXPECT_STREQ(want, got_); \
} while (0)

UTEST_F(vial_check, literals_and_units) {
    EXPECT_TYPE("big = 1_000_000\n", 1, "int, static = 1000000");
    EXPECT_TYPE("x = 0x1F\n", 1, "int, static = 31");
    EXPECT_TYPE("f = 2.5e-3\n", 1, "float, static = 0.0025");
    EXPECT_TYPE("t = 10 ns\n", 1, "int ps, static = 10000");
    EXPECT_TYPE("d = 0.5 nm + 2.0\n", 1, "float Å, static = 7.0");
    EXPECT_TYPE(u8"d = 0.5 nm + 3.0 Å\n", 1, "float Å, static = 8.0");
    EXPECT_TYPE(u8"c = 0.5 nm > 3.0 Å\n", 1, "bool, static = True");
    EXPECT_TYPE(u8"r = 3.0 Å / 2 ps\n", 1, u8"float Å/ps, static = 1.5");
    EXPECT_TYPE(u8"a = (3.0 Å)**2\n", 1, u8"float Å², static = 9.0");
    EXPECT_TYPE("e = 1.5 'kJ/mol'\n", 1, "float kJ/mol, static = 1.5");
    EXPECT_TYPE("h = 7 // 2\n", 1, "int, static = 3");
    EXPECT_TYPE("q = 7 / 2\n", 1, "float, static = 3.5");
    EXPECT_TYPE("m = -7 % 3\n", 1, "int, static = 2");
    EXPECT_TYPE("s = 'CA' 'B'\n", 1, "str, static = 'CAB'");
    EXPECT_TYPE("b = not True\n", 1, "bool, static = False");
    EXPECT_TYPE("n = 442\nok = 2 < n <= 500\n", 2, "bool, static = True");
    EXPECT_TYPE("k = 5 in 1..10\n", 1, "bool, static");
    EXPECT_TYPE("n = None\n", 1, "None, static = None");
    EXPECT_DIAGS(u8"x = 1.0 Å + 90 deg\n", u8"W0501 1: adds ° to Å; the result's unit becomes unknown | unitless(...)\n");
    EXPECT_TYPE(u8"x = 1.0 Å + 90 deg\ny = x * 2.0\n", 2, "float ?, static");
    EXPECT_DIAGS("x = 'CA' + 1\n", "E0319 1: `+` takes numbers; this is str and int\n");
    EXPECT_DIAGS("x = 2.0 ** 1 nm\n", "W0501 1: a power of Å; an exponent has no unit | unitless(...)\n");
}

UTEST_F(vial_check, compound_units) {
    // The table has two names with a slash, the molar energies: one unit each, whatever mol is bound to
    EXPECT_TYPE("e = 1.5 kJ/mol\n", 1, "float kJ/mol, static = 1.5");
    EXPECT_TYPE("e = 1.5kJ/mol\n", 1, "float kJ/mol, static = 1.5");
    EXPECT_TYPE("e = 1 kcal/mol\n", 1, "float kJ/mol, static = 4.184");
    EXPECT_TYPE("mol = 2.0\ne = 1.5 kJ/mol\n", 2, "float kJ/mol, static = 1.5");
    EXPECT_TYPE("r = 1.5 kJ/mol in 1.0 kJ/mol..2.0 kJ/mol\n", 1, "bool, static");
    // Any other compound unit is a string
    EXPECT_TYPE("k = 2.0 'kJ/mol/K'\n", 1, "float kJ/(mol*K), static = 2.0");
    EXPECT_TYPE(u8"v = 2.0 'Å/ps'\n", 1, u8"float Å/ps, static = 2.0");
    EXPECT_TYPE("v = 0.5 'nm/ps' > 499.0 'm/s'\n", 1, "bool, static = True");
    EXPECT_TYPE(u8"k = 2 'kJ/(mol*nm^2)'\n", 1, u8"float kJ/(mol*Å²), static = 0.02");
    // A slash after any other unit divides, as it does anywhere: by a name the script binds, or by a number
    EXPECT_TYPE("t = 4.0\nv = 10.0 nm/t\n", 2, u8"float Å, static = 25.0");
    EXPECT_TYPE("n = 4\nv = 10.0 nm//n\n", 2, u8"float Å, static = 25.0");
    EXPECT_TYPE("ps = 2.0\nv = 10 nm/ps\n", 2, u8"float Å, static = 50.0");
    EXPECT_TYPE("def f(K):\n    return 1 kJ/mol/K\nx = f(2.0)\n", 3, "float kJ/mol, static = 0.5");
    // By a unit that is no name here: the fix writes the string
    EXPECT_DIAGS("e = 1.5 kJ / K\n",
        "E0201 1: `K` is a unit, not a name: a unit after a number is one name, and a compound unit is a string, 1.5 'kJ/K' | 1.5 'kJ/K'\n");
    EXPECT_DIAGS("e = 1.5 kJ/mol/K\n",
        "E0201 1: `K` is a unit, not a name: a unit after a number is one name, and a compound unit is a string, 1.5 'kJ/mol/K' | 1.5 'kJ/mol/K'\n");
    EXPECT_DIAGS("e = 1.5 kJ*mol\n",
        "E0201 1: `mol` is a unit, not a name: a unit after a number is one name, and a compound unit is a string, 1.5 'kJ*mol' | 1.5 'kJ*mol'\n");
    EXPECT_DIAGS("v = 10 nm/ps\n",
        "E0201 1: `ps` is a unit, not a name: a unit after a number is one name, and a compound unit is a string, 10 'nm/ps' | 10 'nm/ps'\n");
}

// One scale for each dimension: a value in another unit is scaled where it comes to be, so a ratio of two units of one
// dimension is a number, and nothing is truncated or converted later
UTEST_F(vial_check, canonical_units) {
    EXPECT_TYPE("h = 0.5 nm\n", 1, u8"float Å, static = 5.0");
    EXPECT_TYPE("p = 1 nm\n", 1, u8"int Å, static = 10");
    EXPECT_TYPE("o = 10 ns\n", 1, "int ps, static = 10000");
    EXPECT_TYPE("r = 180 deg\n", 1, u8"int °, static = 180");
    EXPECT_TYPE("a = 1 nm / 1 Å\n", 1, "float, static = 10.0");
    EXPECT_TYPE("a = 1 ns / 1 ps\n", 1, "float, static = 1000.0");
    EXPECT_TYPE("a = 1 kcal/mol / 1 kJ/mol\n", 1, "float, static = 4.184");
    EXPECT_TYPE(u8"c = 1 nm + 5 Å\n", 1, u8"int Å, static = 15");
    EXPECT_TYPE(u8"c = 5 Å + 1 nm\n", 1, u8"int Å, static = 15");
    EXPECT_TYPE(u8"c = 1 nm * 1 Å\n", 1, u8"int Å², static = 10");
    EXPECT_TYPE(u8"m = sqrt(1.0 nm * 10.0 Å)\n", 1, u8"float Å, static");
    EXPECT_TYPE("e = exp(2.0 nm / 1 nm)\n", 1, "float, static");
    // A number without a unit beside a quantity is in VIAL's unit for it
    EXPECT_TYPE("d = 0.5 nm + 2.0\n", 1, u8"float Å, static = 7.0");
    EXPECT_TYPE("u = unitless(3.0 nm)\n", 1, "float, static = 30.0");
    // Per frame: time() in ns is a number, a thousandth of it in ps
    EXPECT_TYPE("b = time() / 1 ns\n", 1, "float64, frame");
    // What VIAL holds no scale for stays as written, and the right converts to the left's, never truncated
    EXPECT_TYPE("u = 1 'eV'\n", 1, "int eV, static = 1");
    EXPECT_TYPE("d = 1 'D'\n", 1, "int D, static = 1");
    EXPECT_TYPE("n = 1 'bar' + 1 'Pa'\n", 1, "float bar, static = 1.00001");
}

// Folding never overflows: a result beyond 32 bits, or a float beyond an int, is typed and not folded
UTEST_F(vial_check, folding_limits) {
    EXPECT_TYPE("x = 2147483647 + 1\n", 1, "int, static");
    EXPECT_TYPE("x = 99999999999999999999 * 3\n", 1, "int, static");
    EXPECT_TYPE("x = 2 ** 40\n", 1, "int, static");
    EXPECT_TYPE("x = 2 ** 30\n", 1, "int, static = 1073741824");
    EXPECT_TYPE("x = int(1e30)\n", 1, "int, static");
    EXPECT_TYPE("x = 1e300 * 1e300\n", 1, "float, static");
    EXPECT_TYPE("x = -2147483647 - 1\n", 1, "int, static = -2147483648");
    EXPECT_TYPE("x = 1 << 40\n", 1, "int, static");
}

UTEST_F(vial_check, shapes) {
    EXPECT_TYPE("ids = [45, 48, 112]\n", 1, "int[3], static");
    EXPECT_TYPE(u8"c = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]\nd = c * 2 Å\n", 2, u8"float[2][3] Å, static");
    EXPECT_TYPE("c = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]\nt = c.T\n", 2, "float[3][2], static");
    EXPECT_TYPE("c = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]\nz = c.z\n", 2, "float[2], static");
    EXPECT_TYPE("c = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]\nr = c[:, None] - c\n", 2, "float[2][2][3], static");
    EXPECT_TYPE("c = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]\nr = c[1:]\n", 2, "float[1][3], static");
    EXPECT_TYPE("c = [1.0, 2.0, 3.0, 4.0, 5.0]\nr = c[::2]\n", 2, "float[3], static");
    EXPECT_TYPE("c = [1.0, 2.0, 3.0, 4.0, 5.0]\nr = c[-3:]\n", 2, "float[3], static");
    EXPECT_TYPE("c = [1.0, 2.0, 3.0, 4.0, 5.0]\nr = c[[3, 0, 1]]\n", 2, "float[3], static");
    EXPECT_TYPE("c = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]\nr = c[..., 2]\n", 2, "float[2], static");
    EXPECT_TYPE("m = [[1.0, 0.0], [0.0, 1.0]]\nv = [1.0, 2.0]\nr = m @ v\n", 3, "float[2], static");
    EXPECT_TYPE("m = [[1.0, 0.0], [0.0, 1.0]]\nr = m @ m\n", 2, "float[2][2], static");
    EXPECT_TYPE("v = [1.0, 2.0]\nr = v @ v\n", 2, "float, static");
    EXPECT_DIAGS("d = [1.0, 2.0]\nc = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]\nbad = d + c\n",
        "E0301 3: `float[2]` and `float[2][3]` do not broadcast | d[:, None]\n");
    EXPECT_DIAGS("c = [1.0, 2.0, 3.0]\nout = c[3]\n", "E0304 2: position 3 is outside `[3]`\n");
    EXPECT_DIAGS("a = [1.0, [2.0]]\n", "E0301 1: the items of a list have one shape; these are `float` and `float[1]`\n");
    EXPECT_DIAGS("c = [1.0, 2.0]\nz = c.z\n", "E0319 2: `.z` takes coordinates, a last dimension of 3, or a set; this is `float[2]`\n");
    EXPECT_DIAGS("a = [[[[[[[1.0]]]]]]]\n", "E0308 1: the result would have 7 dimensions; the limit is 6\n");
}

UTEST_F(vial_check, static_conditions) {
    // The branch a static condition does not take is not type-checked
    EXPECT_TYPE("v = 1.0 if True else 'x' + 1\n", 1, "float, static = 1.0");
    EXPECT_DIAGS("v = 1.0 if True else 'x' + 1\n", "");
    EXPECT_DIAGS("v = 1.0 if [True, False] else 2.0\n", "E0303 1: a conditional needs one bool; this is `bool[2]` | where(...)\n");
    EXPECT_TYPE("c = 3\nv = 1.0 if c > 2 else 2\n", 2, "float, static = 1.0");
}

// ### STEP 4: THE SYSTEM AND THE SELECTORS ###

#include "vial_test_systems.h"

#define EXPECT_TYPE_ON(sys, src, line, want) do { \
    const char* got_ = type_on(src, line, sys, utest_fixture->alloc); \
    if (strcmp(got_, want) != 0) printf("for:\n%s\nline %d got:  %s\nwanted:      %s\n", src, line, got_, want); \
    EXPECT_STREQ(want, got_); \
} while (0)

#define EXPECT_DIAGS_ON(sys, src, want) do { \
    const char* got_ = diags_on(src, sys, utest_fixture->alloc); \
    if (strcmp(got_, want) != 0) printf("for:\n%s\ngot:\n%s\nwanted:\n%s\n", src, got_, want); \
    EXPECT_STREQ(want, got_); \
} while (0)

// What compiles and is not what was meant says so: a call of what is no function, at() of what no frame changes, a
// reduction that reduces nothing, and degrees given to sin as a bare number
UTEST_F(vial_check, silent_mistakes) {
    const md_system_t* P = vial_test_system('P');
    ASSERT_TRUE(P != NULL);
    // A call of a value: once silent, so that the line and all that read it vanished
    EXPECT_DIAGS_ON(P, "foo = 3.0\na = foo(1, 2)\nb = a + 1\n", "E0319 2: `foo` is float, not a function\n");
    EXPECT_DIAGS_ON(P, "ca = particle(name='CA')\nangle = angle(ca[0], ca[1], ca[2])\na2 = angle(ca[1], ca[2], ca[3])\n",
        "W0201 2: `angle` now names a variable; the built-in is hidden from here on\n"
        "E0319 3: `angle` is float here, not a function: line 2 bound the name, which hides the built-in\n");
    EXPECT_DIAGS_ON(P, "a = pi(1)\n", "E0319 1: `pi` is a value, not a function\n");
    EXPECT_DIAGS_ON(P, "a = [1, 2](0)\n", "E0319 1: a call takes a function by its name; this is int\n");
    EXPECT_DIAGS_ON(P, "def sq(v):\n    return v * v\ndef apply(f, v):\n    return f(v)\na = apply(sq, 3.0)\n",
        "E0801 4: calling a def that came as an argument is not supported yet; `fold` takes one as its step\n");
    // at() of a set is the set: rmsd against it compares each frame with itself
    EXPECT_DIAGS_ON(P, "bb = particle(role='backbone')\nr = rmsd(bb, at(bb, frame=0))\n",
        "W0409 2: a set is the same particles in every frame, so at() of it is the set; its positions at that frame are at(bb.xyz, ...) | bb.xyz\n");
    EXPECT_DIAGS_ON(P, "bb = particle(role='backbone')\nr = rmsd(bb, at(bb.xyz, frame=0))\n", "");
    EXPECT_DIAGS_ON(P, "n = 3\nm = at(n, frame=0)\n", "W0409 2: `n` does not change per frame, so at() of it is the value itself\n");
    // The frame is only reduced when named
    EXPECT_DIAGS_ON(P, "ca = particle(name='CA')\nd = distance(ca[0], ca[1])\nm = mean(d)\n",
        "W0410 3: `mean` of one value is the value itself: the frame is only reduced when named, mean(d, axis='frame') | mean(d, axis='frame')\n");
    EXPECT_DIAGS_ON(P, "ca = particle(name='CA')\nd = distance(ca[0], ca[1])\nm = mean(d, axis='frame')\nx = max(ca.x)\n", "");
    // Degrees without a unit; pi and a float whose units cancelled, which are radians elsewhere, are said to be read so
    EXPECT_DIAGS_ON(P, "s = sin(90)\nt = cos(90 deg)\nu = tan(0.5 rad)\nv = [sin(30 * i) for i in range(12)]\nw = cos(linspace(0, 360, 5))\n", "");
#define W0504_SAYS "takes a number without a unit in degrees; for radians multiply it by 1 rad, or by 1 deg to say that degrees are meant"
    EXPECT_DIAGS_ON(P, "s = sin(pi / 2)\n", "W0504 1: `sin` " W0504_SAYS " | (pi / 2) * 1 rad\n");
    EXPECT_DIAGS_ON(P, "s = sin(pi / 2 * 1 rad)\nt = sin(pi / 2 * 1 deg)\n", "");
    EXPECT_DIAGS_ON(P, "ca = particle(name='CA')\nqr = distance(ca[0], ca[1]) * 1.5 '1/Å'\ns = sin(qr) / qr\n", "W0504 3: `sin` " W0504_SAYS " | qr * 1 rad\n");
#undef W0504_SAYS
    // A def's parameter given several sets: the annotation is the fix, not merging them
    EXPECT_DIAGS_ON(P, "def sp(r):\n    return max(r.z)\nb = sp(residue)\n",
        "E0318 2: `r` holds several sets, whose positions do not form one array; annotated `r: set`, the def is called once for each set\n");
    // len is how many sets, count how many particles: one set has no dimension to be the extent of
    EXPECT_DIAGS_ON(P, "n = len(particle(name='CA'))\n",
        "E0313 1: `len` is the extent of an array's first dimension, and one set has none: its particles are count(particle(name='CA')) | count(particle(name='CA'))\n");
    EXPECT_TYPE_ON(P, "n = len(residue)\n", 1, "int, static = 15");
    EXPECT_TYPE_ON(P, "n = count(particle(name='CA'))\n", 1, "int, static = 15");
    // between= takes a group of points each: positions are one group, as a set's particles are
    EXPECT_TYPE_ON(P, "d = distance(residue[0:3].com, residue[14], between='closest')\n", 1, u8"float Å, frame");
    EXPECT_TYPE_ON(P, "d = distance(residue[0:3], residue[14], between='closest')\n", 1, u8"float[3] Å, frame");
    EXPECT_DIAGS_ON(P, "def f(r: body):\n    return r.com\nc = f(residue[0])\n",
        "E0312 1: `body` is not a parameter kind; the kinds are set, point, points, float, int and bool\n");
    EXPECT_DIAGS_ON(P, "a = protein - backbone\n",
        "E0319 1: sets combine with `and`, `or` and `not`, not `-`: what is in one and not the other is `a and not b` | and not\n");
}

// s['CA']: within each set of s, its particle of that name, so a point; a glob gives the particles that match
UTEST_F(vial_check, particle_names) {
    const md_system_t* T = vial_test_system('T');
    const md_system_t* P = vial_test_system('P');
    ASSERT_TRUE(T != NULL && P != NULL);
    EXPECT_TYPE_ON(P, "rs = residue[1:6]\nca = rs['CA']\n", 2, "set[5], static");
    EXPECT_TYPE_ON(P, "rs = residue[1:6]\na = angle(rs['N'], rs['CA'], rs['C'])\n", 2, u8"float[5] °, frame");
    EXPECT_TYPE_ON(P, "rs = residue[1:6]\nphi = dihedral(rs[:-1]['C'], rs[1:]['N'], rs[1:]['CA'], rs[1:]['C'])\n", 2, u8"float[4] °, frame");
    EXPECT_TYPE_ON(P, "one = residue[1]['CA']\nd = distance(one, residue[2]['CA'])\n", 2, u8"float Å, frame");
    EXPECT_TYPE_ON(P, "rs = residue[1:6]\nhs = rs['H*']\n", 2, "set[5], static");
    // In a def the set is not known, and the name still makes a point
    EXPECT_TYPE_ON(P, "def a(r: set):\n    return angle(r['N'], r['CA'], r['C'])\nx = a(residue[1:6])\n", 3, u8"float[5] °, frame");
    // Per frame
    EXPECT_TYPE_ON(P, "near = residue(within(5.0, of=residue[0]))\n_a = angle(near['N'], near['CA'], near['C'])\n", 2, u8"float[?] °, frame");
    // A glob is no point
    // Several positions on one set: the list they were meant as, offered where every item could be a position
    EXPECT_DIAGS_ON(P, "a = angle(particle[1, 0, 2])\n",
        "E0319 1: a set takes one position, a slice or a list of positions; particles in an order are a list, particle[[1, 0, 2]] | particle[[1, 0, 2]]\n");
    EXPECT_DIAGS_ON(P, "i = 4\ns = residue[2][i, 0]\n",
        "E0319 2: a set takes one position, a slice or a list of positions; particles in an order are a list, residue[2][[i, 0]] | residue[2][[i, 0]]\n");
    EXPECT_DIAGS_ON(P, "s = particle[0, :]\n", "E0319 1: a set takes one position, a slice or a list of positions\n");
    // One set to angle or dihedral: it has no order to say which is the vertex. distance needs none
    EXPECT_DIAGS_ON(P, "a = angle(residue[2])\n",
        "E0313 1: `angle` takes its points in order, and a set has none; list its particles with the vertex second, residue[2][[i, j, k]]\n");
    EXPECT_DIAGS_ON(P, "d = dihedral(particle[0:4])\n",
        "E0313 1: `dihedral` takes its points in order, and a set has none; list its particles with the axis second and third, particle[0:4][[i, j, k, l]]\n");
    EXPECT_TYPE_ON(P, "d = distance(particle[0:2])\n", 1, u8"float Å, frame");
    EXPECT_DIAGS_ON(P, "rs = residue[1:6]\na = angle(rs['H*'], rs['N'], rs['CA'])\n",
        "E0302 2: `angle` needs a point for a; `rs['H*']` holds sets that may hold several particles, so write .com for its centre or between='closest' | rs['H*'].com\n");
    // Sets without the name, or with it twice: missing entries, counted
    EXPECT_DIAGS_ON(T, "cb = residue(kind='amino_acid')['CB']\n",
        "W0609 1: a particle named 'CB' is one per set in 802 of 865 sets; 63 have none, and their entries are missing\n");
    EXPECT_TYPE_ON(T, "cb = residue(kind='amino_acid')['CB']\n", 1, "set[865] | missing, static");
    EXPECT_DIAGS_ON(T, "w = water['O']\n",
        "W0609 1: the set has 8 particles named 'O', and a name picks one per set: subscript its units, such as residue(s)['O']\n");
    EXPECT_DIAGS_ON(P, "h = residue['NOPE']\n", "W0601 1: no particle is named 'NOPE'\n");
    EXPECT_DIAGS_ON(P, "h = residue['']\n", "W0601 1: no particle is named ''\n");
    EXPECT_DIAGS_ON(T, "g = residue['GTP']\n",
        "W0601 1: no particle is named 'GTP'; a subscript names particles, and residues of that name are residue('GTP') | residue('GTP')\n");
    EXPECT_DIAGS_ON(P, "n = 'CA'\nc = residue[n]\n", "");
    EXPECT_DIAGS_ON(P, "c = residue[f'C{1}']\n", "E0803 1: f-strings are not part of VIAL\n");
    EXPECT_DIAGS_ON(P, "c = residue[3.0]\n",
        "E0319 1: a position is an int, a slice, a list of ints or a bool mask, or a particle name as a string; this is float\n");
}

// s.particles: within each set, a position, s.particles[i], or a selection, s.particles(element='O'); not a value alone
UTEST_F(vial_check, particles_of_each) {
    const md_system_t* P = vial_test_system('P');
    ASSERT_TRUE(P != NULL);
    EXPECT_TYPE_ON(P, "rs = residue[1:6]\np = rs.particle[1]\n", 2, "set[5], static");
    EXPECT_TYPE_ON(P, "rs = residue[1:6]\na = angle(rs.particle[1], rs.particle[0], rs.particle[2])\n", 2, u8"float[5] °, frame");
    EXPECT_TYPE_ON(P, "def a(r: set):\n    return angle(r.particle[1], r.particle[0], r.particle[2])\nx = a(residue[1:6])\n", 3, u8"float[5] °, frame");
    EXPECT_TYPE_ON(P, "rs = residue[1:6]\no = rs.particle(element='O')\n", 2, "set[5], static");
    EXPECT_TYPE_ON(P, "def b(r: set):\n    return count(r.particle(element='H'))\nx = b(residue[1:6])\n", 3, "int[5], static");
    EXPECT_DIAGS_ON(P, "rs = residue[1:6]\nfar = rs.particle[10]\n",
        "W0609 2: position 10 is outside 5 of 5 sets, which have fewer particles; their entries are missing\n");
    EXPECT_DIAGS_ON(P, "r = residue[1]\nfar = r.particle[10]\n", "W0609 2: position 10 is outside the set of 10 particles, so its point is missing\n");
    EXPECT_DIAGS_ON(P, "rs = residue[1:6]\nb = rs.particle\n",
        "E0319 2: `.particle` on an array of sets picks within each, as .particle[i] or .particle(name=...); all of them as one set is particle(rs) | particle(rs)\n");
    EXPECT_DIAGS_ON(P, "rs = residue[1:6]\nb = rs.particle(1:3)\n", "E0701 2: `rs.particle(1:3)` is v1; positions are subscripts\n");
    EXPECT_TYPE_ON(P, "rs = residue[1:6]\nb = rs.particle('O')\n", 2, "set[5], static");     // a name, as particle('O') takes it
    EXPECT_DIAGS_ON(P, "rs = residue[1:6]\nb = rs.particle[0:2]\n", "E0319 2: `.particle[i]` takes a position, or a list of them, the same within each set\n");
    // Methods are refused, not silently dropped
    EXPECT_DIAGS_ON(P, "rs = residue[1:6]\nc = rs.count\n", "E0319 2: `.count` is no property: VIAL calls functions, count(rs) | count(rs)\n");
    EXPECT_DIAGS_ON(P, "rs = residue[1:6]\nc = rs.count()\n", "E0319 2: `.count` is no property: VIAL calls functions, count(rs, ...)\n");
}

// Stacked: s[['N', 'CA', 'C']], s[[1, 0, 2]] on one set and s.particles[[1, 0, 2]], along a new last dimension, which
// angle, dihedral and distance take as one argument
UTEST_F(vial_check, stacked_particles) {
    const md_system_t* P = vial_test_system('P');
    ASSERT_TRUE(P != NULL);
    EXPECT_TYPE_ON(P, "rs = residue[1:6]\ns = rs[['N', 'CA', 'C']]\n", 2, "set[5][3], static");
    EXPECT_TYPE_ON(P, "rs = residue[1:6][['N', 'CA', 'C']]\np = rs[1:]\n", 2, "set[4][3], static");
    EXPECT_TYPE_ON(P, "rs = residue[1:6][['N', 'CA', 'C']]\na = angle(rs[1:])\n", 2, u8"float[4] °, frame");
    EXPECT_TYPE_ON(P, "a = angle(particle(resid=3)[['N', 'CA', 'C']])\n", 1, u8"float °, frame");
    EXPECT_TYPE_ON(P, "rs = residue[1:6]\na = angle(rs[['N', 'CA', 'C']])\n", 2, u8"float[5] °, frame");
    EXPECT_TYPE_ON(P, "a = angle(particle(resid=3)[[1, 0, 2]])\n", 1, u8"float °, frame");
    EXPECT_TYPE_ON(P, "rs = residue[1:6]\na = angle(rs.particle[[1, 0, 2]])\n", 2, u8"float[5] °, frame");
    EXPECT_TYPE_ON(P, "d = dihedral(residue[['N', 'CA', 'CB', 'HB1']])\n", 1, u8"float[15] °, frame");
    // A residue's phi, psi and omega, of each residue of an array
    EXPECT_TYPE_ON(P, "bb = backbone_angles(residue)\n", 1, u8"float[15][3] °, frame");
    EXPECT_TYPE_ON(P, "bb = backbone_angles(residue[3])\n", 1, u8"float[3] °, frame");
    EXPECT_TYPE_ON(P, "bb = backbone_angles(residue['CA'])\n", 1, u8"float[15][3] °, frame");
    EXPECT_TYPE_ON(P, "bb = backbone_angles(r=residue[0:2])\n", 1, u8"float[2][3] °, frame");
    EXPECT_DIAGS_ON(P, "bb = backbone_angles(protein)\n",
        "E0313 1: `backbone_angles` takes residues, a set within one residue each, and `protein` holds particles of several | backbone_angles(residue(protein))\n");
    EXPECT_DIAGS_ON(P, "bb = backbone_angles(1.0)\n", "E0313 1: `backbone_angles` takes a set for r; this is float\n");
    EXPECT_TYPE_ON(P, "rs = residue[1:6]\nd = distance(rs[['N', 'CA']])\n", 2, u8"float[5] Å, frame");
    EXPECT_TYPE_ON(P, "d = distance(particle(resid=3)[[0, 1]])\n", 1, u8"float Å, frame");
    EXPECT_TYPE_ON(P, "def f(r: set):\n    return angle(r[['N', 'CA', 'C']])\nx = f(residue[1:6])\n", 3, u8"float[5] °, frame");
    EXPECT_TYPE_ON(P, "def g(r: set):\n    return angle(r[[1, 0, 2]])\nx = g(residue[1:6])\n", 3, u8"float[5] °, frame");
    EXPECT_DIAGS_ON(P, "rs = residue[1:6]\nb = rs[['N', 'C*']]\n", "E0319 2: a list names one particle each, as constant strings without * or ?\n");
    EXPECT_DIAGS_ON(P, "rs = residue[1:6]\nd = distance(rs[['N', 'CA', 'C']])\n",
        "E0314 2: distance takes two points, or one array of them, float[2][3] or set[2] of single particles\n");
    EXPECT_DIAGS_ON(P, "rs = residue[1:6]\nfar = rs.particle[[0, 20]]\n",
        "W0609 2: position 20 is outside 5 of 5 sets, which have fewer particles; their entries are missing\n");
    EXPECT_DIAGS_ON(P, "rs = residue[1:6]\nh = rs[['N', 'H']]\n", "");
    EXPECT_DIAGS_ON(P, "h = residue[['N', 'H']]\n",
        "W0609 1: 1 of 15 sets lack a particle of a name, or have it twice, such as 'H'; its entry is missing\n");
}

// A selector after a dot is that selector within each set: s.residue[0] the first residue of each set, s.atom[0] its
// first atom, s.ring(kind='aromatic') its aromatic rings as one set
// A chain id is a label the data files residues under, and a part is what the bonds make: neither is nested in the
// other. A part, a strand or a molecule that holds residues of two chains is of both, not of its first residue's alone.
UTEST_F(vial_check, units_are_not_nested_in_chains) {
    md_system_t* T = (md_system_t*)vial_test_system('T');
    ASSERT_TRUE(T != NULL && T->chain.res_chain != NULL);
    EXPECT_TYPE_ON(T, "n = len(part(chain='B'))\n", 1, "int, static = 6");
    EXPECT_TYPE_ON(T, "n = len(polymer(chain='B'))\n", 1, "int, static = 1");
    EXPECT_TYPE_ON(T, "n = len(molecule(chain='B'))\n", 1, "int, static = 6");
    // The last ten residues of chain A's strand, refiled under chain B: its second segment now holds residues of both
    const md_urange_t seg = md_system_part_residue_range(T, 1);
    ASSERT_GT(seg.end - seg.beg, 20u);
    md_chain_idx_t saved[10];
    const md_chain_idx_t a = T->chain.res_chain[seg.beg], b = T->chain.res_chain[md_system_part_residue_range(T, 2).beg];
    ASSERT_TRUE(a != b && a >= 0 && b >= 0);
    for (uint32_t i = 0; i < 10; ++i) { saved[i] = T->chain.res_chain[seg.end - 10 + i]; T->chain.res_chain[seg.end - 10 + i] = b; }
    EXPECT_TYPE_ON(T, "n = len(part(chain='B'))\n", 1, "int, static = 7");         // and of chain A still
    EXPECT_TYPE_ON(T, "n = len(part(chain='A' and 'B'))\n", 1, "int, static = 0"); // a residue is under one id; the part passes by any
    EXPECT_TYPE_ON(T, "n = len(polymer(chain='B'))\n", 1, "int, static = 2");
    EXPECT_TYPE_ON(T, "n = len(polymer(chain='A'))\n", 1, "int, static = 1");
    EXPECT_TYPE_ON(T, "n = len(molecule(chain='B'))\n", 1, "int, static = 7");
    // The selector within a set is by the particles shared, whatever holds what
    EXPECT_TYPE_ON(T, "n = len(part[1].chain)\n", 1, "int, static = 2");
    EXPECT_TYPE_ON(T, "n = len(chain('B').polymer)\n", 1, "int, static = 2");
    for (uint32_t i = 0; i < 10; ++i) T->chain.res_chain[seg.end - 10 + i] = saved[i];
    EXPECT_TYPE_ON(T, "n = len(part(chain='B'))\n", 1, "int, static = 6");
}

UTEST_F(vial_check, selector_views) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    EXPECT_TYPE_ON(T, "t = chain.residue[0]\n", 1, "set[3], static");
    EXPECT_TYPE_ON(T, "t = chain.residue[[0, -1]]\n", 1, "set[3][2], static");
    EXPECT_TYPE_ON(T, "n = count(chain[0].residue[0])\n", 1, "int, static = 8");
    EXPECT_TYPE_ON(T, "n = count(protein.residue[-1])\n", 1, "int, static = 9");
    EXPECT_TYPE_ON(T, "r = residue('PHE').ring[0]\n", 1, "set[42], static");
    EXPECT_TYPE_ON(T, "n = count(residue('PHE').ring[0])\n", 1, "int[42], static");
    EXPECT_TYPE_ON(T, "a = residue('PHE').atom[0]\n", 1, "set[42], static");
    // One rule: x.sel(args)[i] is sel(scope=x, args)[i]. On one set the units; on an array their particles stack as one
    // set per set, their units do not, and a position picks one of each
    EXPECT_TYPE_ON(T, "h = chain.particle(resname='HIS')\n", 1, "set[3], static");
    EXPECT_TYPE_ON(T, "h = chain[0].residue(name='HIS')\n", 1, "set[13], static");
    EXPECT_TYPE_ON(T, "h = residue(scope=chain[0], name='HIS')\n", 1, "set[13], static");
    EXPECT_TYPE_ON(T, "n = count(chain[0].residue(name='HIS')[0])\n", 1, "int, static = 10");
    EXPECT_TYPE_ON(T, "r = residue('PHE').ring(kind='aromatic')[0]\n", 1, "set[42], static");
    EXPECT_DIAGS_ON(T, "h = chain.residue(name='HIS')\n",
        "E0319 1: `.residue(...)` on an array of sets is the residues within each, whose number differs from set to set; a position after it "
        "picks one of each, .residue(...)[0], and their particles as one set per set are .particle(...) with the particle's keywords\n");
    EXPECT_DIAGS_ON(T, "h = chain[0].residue(name='HIS', scope=protein)\n",
        "E0202 1: the set before the dot is the scope: `s.residue(...)` is `residue(scope=s, ...)`, so it takes no scope=\n");
    EXPECT_TYPE_ON(T, "n = count(part(kind='peptide')[0].residue[0])\n", 1, "int, static = 8");
    EXPECT_TYPE_ON(T, "n = count(chain[0].particle(name='CA'))\n", 1, "int, static = 433");
    EXPECT_TYPE_ON(T, "n = count(chain[0].residue('HIS'))\n", 1, "int[13], static");
    EXPECT_TYPE_ON(T, "n = count(particle(chain[0].residue('HIS')))\n", 1, "int, static = 130");
    // Nothing is nested in anything by rule: any selector within any set, the units that share particles with it
    EXPECT_TYPE_ON(T, "c = residue.chain[0]\n", 1, "set[880], static");
    EXPECT_TYPE_ON(T, "n = count(residue[0].chain[0])\n", 1, "int, static = 8");
    // Alone, a view on an array is no value
    EXPECT_DIAGS_ON(T, "r = chain.residue\n",
        "E0319 1: `.residue` on an array of sets picks within each, as .residue[i] or .residue(name=...); the residues of them all are residue(chain) | residue(chain)\n");
    // Alone on one set: every unit within it, residue(scope=s)
    EXPECT_TYPE_ON(T, "r = protein.residue\n", 1, "set[865], static");
    EXPECT_TYPE_ON(T, "r = chain[0].residue\n", 1, "set[442], static");
    EXPECT_DIAGS_ON(T, "n = count(chain[0].residue[0:2].particle['CA'])\n", "");
    EXPECT_TYPE_ON(T, "n = count(chain[0].residue[0:2].particle['CA'])\n", 1, "int[2], static");
    EXPECT_TYPE_ON(T, "n = len(residue('PHE')[0].ring)\n", 1, "int, static = 1");
    EXPECT_TYPE_ON(T, "a = particle(resname='GTP').atom\n", 1, "set, static");
    EXPECT_TYPE_ON(T, "r = within(5.0, of=particle(resname='GTP')).residue\n", 1, "set[?], frame");
    EXPECT_DIAGS_ON(T, "r = particle(name='MG').ring\n", "W0601 1: `particle(name='MG')` holds no ring\n");
    EXPECT_DIAGS_ON(T, "r = chain.residue[0:2]\n", "E0319 1: `.residue[i]` takes a position, or a list of them, the same within each set\n");
    EXPECT_DIAGS_ON(T, "r = chain.residue[500]\n", "W0609 1: a position is outside 3 of 3 sets, which hold fewer residues; their entries are missing\n");
}

// for r in residue[2]: one set, so its particles one at a time; a position past the first of r is known to be outside
UTEST_F(vial_check, iterating_one_set) {
    const md_system_t* P = vial_test_system('P');
    ASSERT_TRUE(P != NULL);
    EXPECT_TYPE_ON(P, "a = [angle(r[2], r[8], r[9]) for r in residue[2:5]]\n", 1, u8"float[3] °, frame");
    EXPECT_TYPE_ON(P, "a = [angle(r[2], r[8], r[9]) for r in residue[2:3]]\n", 1, u8"float[1] °, frame");
    EXPECT_TYPE_ON(P, "n = len([p for p in residue[2]])\n", 1, "int, static = 10");
    EXPECT_DIAGS_ON(P, "a = [angle(r[2], r[8], r[9]) for r in residue[2]]\n",
        "E0304 1: position 2 is outside `r`, one particle: a for over one set, `residue[2]`, takes its particles one at a time. "
        "Over one unit as an array of one, slice it, as residue[2:3]; or take the positions in it at once, residue[2][[...]]\n");
    EXPECT_TYPE_ON(P, "a = angle(residue[2][[2, 8, 9]])\n", 1, u8"float °, frame");
    // A selector gives an array of units, even of one: a position picks among them, and within each is .particle
    EXPECT_DIAGS_ON(P, "a = residue(id=2)[[2, 8, 9]]\n",
        "E0304 1: position 2 is outside `[1]`: `residue(id=2)` is an array of 1 set, and a position picks among them; within each set it "
        "is residue(id=2).particle[[2, 8, 9]] | residue(id=2).particle[[2, 8, 9]]\n");
    EXPECT_DIAGS_ON(P, "a = residue(id=2)[8]\n",
        "E0304 1: position 8 is outside `[1]`: `residue(id=2)` is an array of 1 set, and a position picks among them; within each set it "
        "is residue(id=2).particle[8] | residue(id=2).particle[8]\n");
    EXPECT_TYPE_ON(P, "a = angle(residue(id=2).particle[[2, 8, 9]])\n", 1, u8"float[1] °, frame");
    EXPECT_TYPE_ON(P, "a = angle(residue(id=2)[0][[2, 8, 9]])\n", 1, u8"float °, frame");
    EXPECT_DIAGS_ON(P, "v = [1.0, 2.0][[0, 5]]\n", "E0304 1: position 5 is outside `[2]`\n");
    // What a for takes is its type's, never how many sets there are: an array of residues, of however many in a frame
    // (one included), gives residues; one set gives particles
    EXPECT_TYPE_ON(P, "d = [distance(r[1], r[2]) for r in residue(within(5.0, of=residue[14]))]\n", 1, u8"float[?] Å, frame");
    EXPECT_TYPE_ON(P, "d = [distance(r[1], r[2]) for r in residue(within(0.5, of=residue[14]))]\n", 1, u8"float[?] Å, frame");
    EXPECT_TYPE_ON(P, "d = [distance(r[1], r[2]) for r in residue[14:15]]\n", 1, u8"float[1] Å, frame");
    EXPECT_TYPE_ON(P, "d = [count(r) for r in residue(within(5.0, of=residue[14]))[0:1]]\n", 1, "int[?], frame");
}

UTEST_F(vial_check, selectors) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    EXPECT_TYPE_ON(T, "n = len(residue)\n", 1, "int, static = 880");
    EXPECT_TYPE_ON(T, "r = residue(chain='A')\n", 1, "set[442], static");
    EXPECT_TYPE_ON(T, "r = residue(id=1..4, chain='A')\n", 1, "set[4], static");
    EXPECT_TYPE_ON(T, "n = len(residue(id=[1, 3, 5], chain='B'))\n", 1, "int, static = 3");
    EXPECT_TYPE_ON(T, "n = count(particle(name='C*', resname='GTP'))\n", 1, "int, static = 10");
    EXPECT_TYPE_ON(T, "n = count(particle(resname=['GTP', 'GDP']))\n", 1, "int, static = 60");
    EXPECT_TYPE_ON(T, "n = count(particle(element='MG'))\n", 1, "int, static = 1");    // elements ignore case
    EXPECT_TYPE_ON(T, "n = count(particle(element=['Mg', 's']))\n", 1, "int, static = 52");     // 51 S, 1 Mg
    EXPECT_TYPE_ON(T, "m = particle(name='MG')\n", 1, "set, static");
    EXPECT_TYPE_ON(T, "n = len(residue(scope=particle(chain='B')))\n", 1, "int, static = 437");
    EXPECT_TYPE_ON(T, "n = len(part(kind='water'))\n", 1, "int, static = 8");
    EXPECT_TYPE_ON(T, "n = len(part(kind='ion'))\n", 1, "int, static = 1");
    EXPECT_TYPE_ON(T, "n = len(molecule('SO*'))\n", 1, "int, static = 3");
    EXPECT_TYPE_ON(T, "n = len(residue(particle(resname='GTP')))\n", 1, "int, static = 1");
    EXPECT_TYPE_ON(T, "n = count(particle(residue(id=1..2, chain='A')))\n", 1, "int, static = 19");     // MET 8, ARG 11
    EXPECT_TYPE_ON(T, "n = count(atom(resname='VLB'))\n", 1, "int, static = 59");
    EXPECT_TYPE_ON(T, "n = count(bead)\n", 1, "int, static = 0");
}

UTEST_F(vial_check, predefined_sets) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    EXPECT_TYPE_ON(T, "n = count(protein)\n", 1, "int, static = 6784");
    EXPECT_TYPE_ON(T, "n = count(water)\n", 1, "int, static = 8");
    EXPECT_TYPE_ON(T, "n = count(ion)\n", 1, "int, static = 1");
    EXPECT_TYPE_ON(T, "n = count(system)\n", 1, "int, static = 6927");
    EXPECT_TYPE_ON(T, "n = count(protein and not backbone and not sidechain)\n", 1, "int, static = 865");
    EXPECT_TYPE_ON(T, "n = count(protein or water)\n", 1, "int, static = 6792");
    EXPECT_TYPE_ON(T, "n = count(not protein)\n", 1, "int, static = 143");
    EXPECT_TYPE_ON(T, "n = count(backbone and particle(chain='A'))\n", 1, "int, static = 1299");
}

UTEST_F(vial_check, set_indexing_and_labels) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    EXPECT_TYPE_ON(T, "s = particle[0]\n", 1, "set, static");
    EXPECT_TYPE_ON(T, "n = count(particle(resname='GTP')[0:3])\n", 1, "int, static = 3");
    // A list of positions: one particle each, in that order, as NumPy gives a list's elements
    EXPECT_TYPE_ON(T, "n = count(particle(resname='GTP')[[0, 5, 5]])\n", 1, "int[3], static");
    EXPECT_TYPE_ON(T, "s = particle(resname='GTP')[[5, 0]]\n", 1, "set[2], static");
    EXPECT_TYPE_ON(T, "r = residue[-3:]\n", 1, "set[3], static");
    EXPECT_TYPE_ON(T, "n = count(residue[0])\n", 1, "int, static = 8");
    EXPECT_TYPE_ON(T, "c = count(residue(id=1..3, chain='A'))\n", 1, "int[3], static");
    EXPECT_TYPE_ON(T, "l = label(chain)[1]\n", 1, "str, static = 'B'");
    EXPECT_TYPE_ON(T, "l = label(part)[3]\n", 1, "str, static = 'GTP501/A'");
    EXPECT_TYPE_ON(T, "l = label(part)[0]\n", 1, "str, static = 'peptide/A'");
    EXPECT_TYPE_ON(T, "l = label(residue(chain='B'))[-1]\n", 1, "str, static = 'HOH603/B'");
    EXPECT_DIAGS_ON(T, "l = label(particle(name='MG'))\n", "E0316 1: `label` takes a dimension of set, which has 0\n");
    EXPECT_DIAGS_ON(T, "s = particle(resname='GTP')[32]\n", "E0304 1: position 32 is outside a set of 32 particles\n");
    EXPECT_DIAGS_ON(T, "s = residue[880]\n", "E0304 1: position 880 is outside `[880]`\n");
}

UTEST_F(vial_check, selector_diagnostics) {
    const md_system_t* T = vial_test_system('T');
    const md_system_t* P = vial_test_system('P');
    ASSERT_TRUE(T != NULL && P != NULL);
    EXPECT_DIAGS_ON(T, "b = chain(name='A')\n", "E0202 1: `chain` takes no keyword `name`; it takes id and scope | id='A'\n");
    EXPECT_DIAGS_ON(T, "b = residue(resname='ALA')\n", "E0202 1: `residue` takes no keyword `resname`; it takes id, name, kind, chain, role, gap, resolved, ss and scope | name='ALA'\n");
    // A bare number: the file's or a position, and v1's from 1; neither is taken without saying
    EXPECT_DIAGS_ON(T, "r = residue(5)\n", "E0205 1: `residue` takes a set or a name; a number is the file's, residue(id=5), or a position, "
        "residue[4], counted from 0, which is v1's residue(5)\n");
    EXPECT_DIAGS_ON(T, "a = atom(12)\n", "E0205 1: `atom` takes a set or a name; a number is the file's, atom(serial=12), or a position, "
        "atom[11], counted from 0, which is v1's atom(12)\n");
    EXPECT_TYPE_ON(T, "r = residue(id=5, chain='A')\n", 1, "set[1], static");
    EXPECT_DIAGS_ON(T, "t = residue(protein, 'LYS')\n", "E0203 1: `residue` takes one positional argument; `'LYS'` is the second | name='LYS'\n");
    EXPECT_DIAGS_ON(T, "n = chain(0)\n", "E0205 1: `chain` takes an id string, not int; positions are subscripts | chain[0]\n");
    // A residue's roles are the ends of its strand, its gaps the breaks of its chain beside it, and resolved that its
    // backbone was found from its bonds
    EXPECT_TYPE_ON(T, "n = len(residue(role='terminus'))\n", 1, "int, static = 4");
    EXPECT_TYPE_ON(T, "n = len(residue(role='n_terminus'))\n", 1, "int, static = 2");
    EXPECT_TYPE_ON(T, "n = len(residue(role='c_terminus'))\n", 1, "int, static = 2");
    EXPECT_TYPE_ON(T, "n = len(residue(gap='before'))\n", 1, "int, static = 1");
    EXPECT_TYPE_ON(T, "n = len(residue(gap='after'))\n", 1, "int, static = 1");
    EXPECT_TYPE_ON(T, "n = len(residue(resolved=False))\n", 1, "int, static = 0");
    EXPECT_TYPE_ON(T, "n = len(residue(resolved=True))\n", 1, "int, static = 865");
    EXPECT_TYPE_ON(P, "n = len(residue(role='n_terminus' or 'c_terminus'))\n", 1, "int, static = 2");
    EXPECT_DIAGS_ON(T, "r = residue(role='backbone')\n", "E0206 1: 'backbone' is not a role of residues; the roles are terminus, n_terminus, c_terminus, 5_terminus and 3_terminus\n");
    EXPECT_DIAGS_ON(T, "r = residue(gap='inside')\n", "E0206 1: 'inside' is no gap of a residue; a gap is before or after it\n");
    EXPECT_DIAGS_ON(T, "r = residue(resolved='no')\n", "E0206 1: `resolved` takes True or False; this is str\n");
    // The secondary structure is of the coordinates, so a selection by it is made per frame
    EXPECT_TYPE_ON(T, "r = residue(ss='helix')\n", 1, "set[?], frame");
    EXPECT_TYPE_ON(T, "r = residue(ss='helix' and not 'helix_pi', chain='A')\n", 1, "set[?], frame");
    EXPECT_TYPE_ON(T, "r = residue(ss=['sheet', 'bridge'])\n", 1, "set[?], frame");
    EXPECT_TYPE_ON(T, "n = len(residue(ss='coil'))\n", 1, "int, frame");
    EXPECT_DIAGS_ON(T, "r = residue(ss='alpha')\n", "E0206 1: 'alpha' is no secondary structure; the secondary structures are helix, "
        "helix_alpha, helix_310, helix_pi, sheet, bridge, turn, bend and coil\n");
    EXPECT_DIAGS_ON(T, "r = residue(ss='H')\n", "E0206 1: 'H' is no secondary structure; the secondary structures are helix, "
        "helix_alpha, helix_310, helix_pi, sheet, bridge, turn, bend and coil\n");
    // A part's name is its type's description, as an mmCIF entity's; a PDB file gives none, and its parts are named by their kinds
    EXPECT_TYPE_ON(T, "p = part('peptide')\n", 1, "set[3], static");
    EXPECT_TYPE_ON(T, "p = polymer(name='peptide')\n", 1, "set[2], static");
    EXPECT_DIAGS_ON(T, "p = part(name='Tubulin*')\n", "W0601 1: `part(name='Tubulin*')` matches nothing in its scope\n");
    EXPECT_DIAGS_ON(T, "r = residue(kind='amino')\n",
        "E0206 1: 'amino' is not a residue kind; the kinds are amino_acid, nucleotide, water, ion, lipid and other | 'amino_acid'\n");
    EXPECT_DIAGS_ON(T, "r = residue(kind='')\n",
        "E0206 1: '' is not a residue kind; the kinds are amino_acid, nucleotide, water, ion, lipid and other\n");
    EXPECT_DIAGS_ON(T, "r = residue(id='12')\n", "E0206 1: `id` takes an int, a range a..b, a list of ints, or and/or/not over them; this is str\n");
    EXPECT_DIAGS_ON(T, "r = residue(id=39..45, chain='A')\n", "W0601 1: `residue(id=39..45, chain='A')` matches nothing in its scope\n");
    EXPECT_DIAGS_ON(T, "p = particle(resid=501)\n",
        "W0602 1: `resid=501` matches residues in chains A and B; the merged set hides which | resid=501, chain='A'\n");
    EXPECT_DIAGS_ON(T, "p = particle(resid=501, chain='B')\nq = particle(resid=1..2)\n",
        "W0602 2: `resid=1..2` matches residues in chains A and B; the merged set hides which | resid=1..2, chain='A'\n");
    EXPECT_DIAGS_ON(P, "c = chain('A')\n",
        "E0207 1: the data gives no chain ids, and chains are never inferred; a strand is found as a part | part(kind='polymer')\n");
    EXPECT_DIAGS_ON(P, "c = particle(chain='A')\n",
        "E0207 1: the data gives no chain ids, and chains are never inferred; a strand is found as a part | part(kind='polymer')\n");
    EXPECT_DIAGS_ON(P, "s = part(kind='peptide')\nn = len(molecule)\n", "");
    // polymer is part narrowed to the strands, as atom is particle narrowed to atoms: positions count among them
    EXPECT_TYPE_ON(T, "s = polymer\n", 1, "set[2], static");
    EXPECT_TYPE_ON(T, "s = polymer(chain='B')\n", 1, "set[1], static");
    EXPECT_TYPE_ON(T, "s = part(kind='polymer', chain='B')\n", 1, "set[1], static");
    EXPECT_TYPE_ON(T, "n = count(chain[0].polymer[0])\n", 1, "int, static = 3393");
    // A chain by one id is one set, everything filed under it; several ids, a set per chain
    EXPECT_TYPE_ON(T, "c = chain('A')\n", 1, "set, static");
    EXPECT_TYPE_ON(T, "c = chain(id='B')\n", 1, "set, static");
    EXPECT_TYPE_ON(T, "n = count(chain('A')) == count(chain[0])\n", 1, "bool, static = True");
    // A position in it is a particle of it: the first particle filed under chain A
    EXPECT_TYPE_ON(T, "n = count(chain('A')[0])\n", 1, "int, static = 1");
    EXPECT_TYPE_ON(T, "b = count(chain('A')[0] and chain[0].particle[0]) == 1\n", 1, "bool, static = True");
    EXPECT_TYPE_ON(T, "c = chain(id=['A', 'B'])\n", 1, "set[2], static");
    EXPECT_TYPE_ON(T, "c = chain\n", 1, "set[3], static");
    EXPECT_DIAGS_ON(T, "s = polymers\n", "E0201 1: `polymers` is not defined | polymer\n");
    // A value whose length changes per frame is not published, and says so; it is no error, and what reads it runs
    EXPECT_DIAGS_ON(T, "near = residue(within(5.0, of=particle(resname='GTP')))\nd = distance(near.com, particle(name='MG'))\nm = min(d)\n",
        "W0401 2: `d` has a different length in each frame, so it is not published: a series needs one shape. Reduce it to publish it; "
        "named _d, it says so itself | _d\n"
        "W0405 3: `min` over an extent that may be empty is missing in the frames where it is\n");
    EXPECT_DIAGS_ON(T, "near = residue(within(5.0, of=particle(resname='GTP')))\n_d = distance(near.com, particle(name='MG'))\n", "");
    EXPECT_TYPE_ON(P, "l = label(residue)[0]\n", 1, "str, static = 'ALA1'");
    EXPECT_TYPE_ON(P, "l = label(part)[0]\n", 1, "str, static = 'peptide1'");
}

// A keyword's value with and, or and not: the values it accepts, combined as sets are; a list is an or of its values
UTEST_F(vial_check, keyword_logic) {
    const md_system_t* T = vial_test_system('T');
    const md_system_t* P = vial_test_system('P');
    ASSERT_TRUE(T != NULL && P != NULL);
    // A list and an or are one thing; positional names take it too
    EXPECT_TYPE_ON(T, "r = residue(name=['ALA', 'GLY'])\n", 1, "set[123], static");
    EXPECT_TYPE_ON(T, "r = residue(name='ALA' or 'GLY')\n", 1, "set[123], static");
    EXPECT_TYPE_ON(T, "r = residue('ALA' or 'GLY')\n", 1, "set[123], static");
    EXPECT_TYPE_ON(T, "r = residue(kind='amino_acid', name=not ('ALA' or 'GLY'))\n", 1, "set[742], static");
    EXPECT_TYPE_ON(T, "r = residue(id=1..10 or 430..440, chain='A')\n", 1, "set[21], static");
    // A ring's kinds are tags: and is all of them, and what they combine to is written so, as no word of its own
    EXPECT_TYPE_ON(T, "r = ring(kind='hetero' and 'aromatic')\n", 1, "set[36], static");
    EXPECT_TYPE_ON(T, "r = ring(kind=not 'aromatic')\n", 1, "set[47], static");
    EXPECT_DIAGS_ON(T, "r = ring(kind='aliphatic')\n", "E0206 1: 'aliphatic' is not a ring kind; the kinds are aromatic, hetero, fused, fused_aromatic and sugar\n");
    // Fused: every ring of TRP's indole, and of the purines of GTP and GDP; those are fused aromatic systems as well
    EXPECT_TYPE_ON(T, "r = ring(particle(resname='TRP'), kind='fused')\n", 1, "set[16], static");
    EXPECT_TYPE_ON(T, "r = ring(particle(resname='TRP'), kind='fused_aromatic')\n", 1, "set[16], static");
    EXPECT_TYPE_ON(T, "r = ring(particle(resname='PHE'), kind='fused')\n", 1, "set[0], static");
    // and/or over sets stay their intersection and union, which scope= takes
    EXPECT_TYPE_ON(T, "r = residue(scope=water or particle(resname='GTP'))\n", 1, "set[9], static");
    // A value the keyword does not take, under and/or/not: reported at that value
    EXPECT_DIAGS_ON(T, "r = residue(id=5 or 'A')\n", "E0206 1: `id` takes an int, a range a..b, a list of ints, or and/or/not over them; this is str\n");
    EXPECT_DIAGS_ON(T, "r = residue(kind=not 'amino')\n",
        "E0206 1: 'amino' is not a residue kind; the kinds are amino_acid, nucleotide, water, ion, lipid and other | 'amino_acid'\n");
    EXPECT_DIAGS_ON(T, "a = atom(hybridization='sp' or 'sp4')\n", "E0206 1: 'sp4' is not a hybridization; the hybridizations are sp, sp2 and sp3\n");
    // Strings have no and/or of their own: outside a keyword's value it stays E0319
    EXPECT_DIAGS_ON(T, "h = 'sp' or 'sp3'\n", "E0319 1: `or` takes bools or sets; this is str\n");
    // A selection made per frame takes and/or/not as the check resolved it
    EXPECT_TYPE_ON(T, "r = residue(scope=water[water.z > 40.0], name=not 'SO4')\n", 1, "set[?], frame");
    EXPECT_TYPE_ON(T, "r = residue(within(5.0, of=particle(resname='GTP')), role='terminus' and not 'n_terminus')\n", 1, "set[?], frame");
    EXPECT_TYPE_ON(T, "r = residue('ALA' or 'GLY', scope=within(5.0, of=particle(resname='GTP')))\n", 1, "set[?], frame");
    EXPECT_DIAGS_ON(T, "r = residue(within(5.0, of=particle(resname='GTP')), role='terminus' and not 'backbone')\n",
        "E0206 1: 'backbone' is not a role of residues; the roles are terminus, n_terminus, c_terminus, 5_terminus and 3_terminus\n");
    // Chemistry: not is among the atoms that have the property, so never a hydrogen for a hybridization
    EXPECT_TYPE_ON(P, "a = atom(hybridization=not 'sp3')\nr = residue(a)\n", 2, "set[15], static");
    EXPECT_DIAGS_ON(P, "n = count(atom(element='H', hybridization=not 'sp3'))\n",
        "W0601 1: `atom(element='H', hybridization=…` matches nothing in its scope\n");
    EXPECT_DIAGS_ON(P, "b = bead(hydrogens=0)\n", "W0601 1: `bead(hydrogens=0)` matches nothing in its scope\n");
    EXPECT_DIAGS_ON(T, "a = atom(aromatic=not True, metallic=False)\nb = atom(aromatic=1)\n",
        "E0206 2: `aromatic` takes True or False; this is int\n");
    // Roles: a particle's, and a group's, each its own
    EXPECT_DIAGS_ON(T, "s = particle(role='sidechain')\n", "E0206 1: 'sidechain' is not a role of particles; the roles are backbone, main, side, base, sugar, "
        "terminus, n_terminus, c_terminus, 5_terminus, 3_terminus and qm\n");
    EXPECT_DIAGS_ON(T, "s = particle(role='energy')\n", "E0206 1: 'energy' is not a role of particles; the roles are backbone, main, side, base, sugar, "
        "terminus, n_terminus, c_terminus, 5_terminus, 3_terminus and qm\n");
    EXPECT_TYPE_ON(T, "r = residue(particle(role='side' and not 'backbone'))\n", 1, "set[802], static");
    EXPECT_TYPE_ON(P, "v = hybridization(particle)\nw = aromatic(particle)\nn = hydrogens(particle)\n", 3, "int[153], static");
    EXPECT_TYPE_ON(P, "v = hybridization(particle)\n", 1, "str[153], static");
    EXPECT_TYPE_ON(P, "w = aromatic(residue[0])\n", 1, "bool[12], static");
    EXPECT_DIAGS_ON(P, "k = kind(residue)\n", "E0318 1: `residue` holds sets whose sizes may differ; their particles' kinds do not form one array | kind(particle(residue))\n");
    // A class of one character in a glob, as Python's fnmatch has it
    EXPECT_TYPE_ON(P, "h = particle(name='HB[123]')\n", 1, "set, static");
    EXPECT_TYPE_ON(P, "n = count(particle(name='HB[123]'))\n", 1, "int, static = 45");
    EXPECT_TYPE_ON(P, "n = count(particle(name='HB[!1]'))\n", 1, "int, static = 30");
    EXPECT_TYPE_ON(T, "n = len(residue(name='GL[NUY]'))\n", 1, "int, static = 159");
    EXPECT_TYPE_ON(T, "n = len(residue(name=['GLN', 'GLU', 'GLY']))\n", 1, "int, static = 159");
    // Fragments, by name: what kind of piece one is follows from what it holds
    EXPECT_TYPE_ON(T, "f = fragment('phenyl')\n", 1, "set[75], static");
    EXPECT_TYPE_ON(T, "n = len(fragment('phen*'))\n", 1, "int, static = 75");
    EXPECT_TYPE_ON(T, "l = label(fragment('phenyl'))[0]\n", 1, "str, static = 'phenyl/TYR24/A'");
    EXPECT_TYPE_ON(P, "n = len(fragment(backbone))\n", 1, "int, static = 31");
    EXPECT_TYPE_ON(P, "l = label(residue[1].fragment)\n", 1, "str[4], static");
    EXPECT_TYPE_ON(P, "l = label(residue[1].fragment)[0]\n", 1, "str, static = 'peptide/ALA1'");
    EXPECT_DIAGS_ON(T, "f = fragment(kind='ring')\n", "E0202 1: `fragment` takes no keyword `kind`; it takes name and scope\n");
    EXPECT_DIAGS_ON(T, "f = fragment(name=1)\n", "E0206 1: `name` takes a string, a list of strings, or and/or/not over strings; this is int\n");
    EXPECT_DIAGS_ON(T, "f = fragments\n", "E0201 1: `fragments` is not defined | fragment\n");
    EXPECT_DIAGS_ON(T, "f = fragment('benzyl')\n", "W0601 1: `fragment('benzyl')` matches nothing in its scope\n");
    // A force field's types come from a topology alone: a PDB has none, so type= and type(s) are E0208 on it rather
    // than matching nothing, and never fall back to the names
    EXPECT_DIAGS_ON(P, "t = particle(type='CT')\n", "E0208 1: the data gives no force-field types; they come from a topology (.tpr, .top, "
        "a LAMMPS data file) and are never inferred: select by name= and element=, or by hybridization=, aromatic= and hydrogens=\n");
    EXPECT_DIAGS_ON(P, "t = type(particle)\n", "E0208 1: the data gives no force-field types; they come from a topology (.tpr, .top, "
        "a LAMMPS data file) and are never inferred: select by name= and element=, or by hybridization=, aromatic= and hydrogens=\n");
    // attr(name, of=s): the system's per-atom attributes, named as a particle's tooltip names them
    EXPECT_TYPE_ON(T, "o = attr('occupancy', of=particle(resname='GTP'))\n", 1, "float[32], static");
    EXPECT_TYPE_ON(T, "b = attr('b_factor', of=particle(resname='GTP'))\n", 1, u8"float[32] Å², static");
    EXPECT_DIAGS_ON(T, "o = attr('atom/occupancy', of=protein)\n", "E0206 1: `attr` of= takes the name below atom/, as a particle's tooltip writes it | 'occupancy'\n");
    EXPECT_DIAGS_ON(T, "o = attr('occ*', of=protein)\n", "E0206 1: `attr` of= takes the name of one attribute; `occ*` is a pattern\n");
    EXPECT_DIAGS_ON(T, "o = attr('polarizability', of=protein)\n",
        "E0206 1: particles have no attribute `polarizability`; they have b_factor, formal_charge, occupancy\n");
    EXPECT_DIAGS_ON(T, "o = attr('occupancy', of=residue)\n",
        "E0318 1: `residue` holds sets whose sizes may differ; their particles' values do not form one array | particle(residue)\n");
    EXPECT_DIAGS_ON(T, "o = attr('occupancy', of=3)\n", "E0313 1: `attr` of= takes a set; this is int\n");
    // B-factors, where the file gives them; P's are all zero, a column that says nothing
    EXPECT_TYPE_ON(T, "b = bfactor(particle(resname='GTP'))\n", 1, u8"float[32] Å², static");
    EXPECT_DIAGS_ON(P, "b = bfactor(particle)\n", "E0208 1: the data gives no B-factors; they come from a PDB or mmCIF file, and a column where "
        "every atom has the same value is not kept\n");
}

// Globs as Python's fnmatch: *, ?, and a class of one character, [abc], [a-z] or [!abc]; [*] is a literal *
UTEST(vial_check, glob) {
    struct { const char* p; const char* t; bool want; } cases[] = {
        {"C*", "CA", true}, {"C*", "C", true}, {"C*", "C*", true}, {"C*", "C*X", true}, {"C*", "NC", false},
        {"C?", "CA", true}, {"C?", "C", false}, {"C?", "CAB", false},
        {"C[*]", "C*", true}, {"C[*]", "CT", false}, {"C[*]", "C", false},
        {"HB[123]", "HB2", true}, {"HB[123]", "HB4", false}, {"HB[1-3]", "HB3", true}, {"HB[1-3]", "HB0", false},
        {"C[AB]", "CA", true}, {"C[AB]", "CB", true}, {"C[AB]", "CG", false},
        {"C[!A]", "CB", true}, {"C[!A]", "CA", false}, {"C[!A]", "C", false},
        {"D[AGCT]", "DT", true}, {"D[AGCT]", "DU", false},
        {"opls_[0-9]*", "opls_135", true}, {"opls_[0-9]*", "opls_x", false},
        {"C?[*]", "C1*", true}, {"C?[*]", "C1'", false},
        {"[[]", "[", true}, {"a[]]b", "a]b", true}, {"[!]]", "x", true}, {"[!]]", "]", false},
        {"[a-]", "-", true}, {"[a-]", "a", true}, {"[a-]", "b", false},
        // A '[' that nothing closes is itself
        {"C[", "C[", true}, {"C[A", "C[A", true}, {"C[A", "CA", false},
        {"*[AB]", "XYZB", true}, {"*[AB]", "XYZC", false}, {"", "", true}, {"*", "", true}, {"?", "", false},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        const bool got = vial_glob(md_str_from_cstr(cases[i].p), md_str_from_cstr(cases[i].t));
        if (got != cases[i].want) printf("vial_glob('%s', '%s') is %d\n", cases[i].p, cases[i].t, got);
        EXPECT_EQ(cases[i].want, got);
    }
    EXPECT_TRUE(vial_is_glob(MD_STR_LIT("C[*]")));
    EXPECT_TRUE(vial_is_glob(MD_STR_LIT("C?")));
    EXPECT_FALSE(vial_is_glob(MD_STR_LIT("C[")));
    EXPECT_FALSE(vial_is_glob(MD_STR_LIT("CA")));
}

// and, or and not on bonds would take each end apart: bond(s, ...) is the bonds with both ends in s, offered where the
// bonds are a call of bond() without a set
UTEST_F(vial_check, bond_logic) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    const char* msg = "on bonds takes each end apart: a bond with one end in the other set keeps that end alone. "
                      "The bonds with both ends in a set are bond(s, ...)";
    char want[512];
    snprintf(want, sizeof(want), "E0319 1: `and` %s | bond(not water, kind='ionic')\n", msg);
    EXPECT_DIAGS_ON(T, "b = bond(kind='ionic') and not water\n", want);
    snprintf(want, sizeof(want), "E0319 1: `and` %s | bond(protein)\n", msg);
    EXPECT_DIAGS_ON(T, "b = protein and bond()\n", want);
    snprintf(want, sizeof(want), "E0319 2: `and` %s\n", msg);
    EXPECT_DIAGS_ON(T, "hb = bond(kind='ionic')\nb = hb and protein\n", want);
    snprintf(want, sizeof(want), "E0319 1: `or` %s\n", msg);
    EXPECT_DIAGS_ON(T, "b = formed() or protein\n", want);
    snprintf(want, sizeof(want), "E0319 1: `not` %s\n", msg);
    EXPECT_DIAGS_ON(T, "b = not bond()\n", want);
    // One end of each, a column, is a set like any other
    EXPECT_DIAGS_ON(T, "b = bond()[:, 0] and protein\n", "");
    EXPECT_TYPE_ON(T, "b = bond(not water, kind='ionic')\n", 1, "set[?][2], frame");
}

// `bond` bare is every bond the system stores, in its order, so bond[i] is its bond i, a pair; bond() is a selection,
// numbered among itself. A function's name as a value is said, not left empty.
UTEST_F(vial_check, bond_numbers) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    char want[64];
    snprintf(want, sizeof(want), "int, static = %zu", T->bond.count + T->bond.interaction_count);
    EXPECT_TYPE_ON(T, "n = len(bond)\n", 1, want);
    EXPECT_TYPE_ON(T, "b = bond\n", 1, "set[7085][2], static");
    EXPECT_TYPE_ON(T, "b = bond[7]\n", 1, "set[2], static");
    EXPECT_TYPE_ON(T, "b = bond[0:3]\n", 1, "set[3][2], static");
    EXPECT_TYPE_ON(T, "b = bond()[1]\n", 1, "set[2], static");
    EXPECT_TYPE_ON(T, "d = distance(bond[7][0], bond[7][1])\n", 1, u8"float Å, frame");
    // bond[i] is the system's bond i: its two particles, both in a set of those two alone
    for (int i = 7; i < 7000; i += 1999) {
        const md_atom_pair_t p = md_bond_pair(&T->bond, (md_bond_idx_t)(i));
        char src[192];
        snprintf(src, sizeof(src), "n = count(particle(bond[%d]) and (particle[%d:%d] or particle[%d:%d]))\n", i, p.idx[0], p.idx[0] + 1,
                 p.idx[1], p.idx[1] + 1);
        EXPECT_TYPE_ON(T, src, 1, "int, static = 2");
    }
    EXPECT_DIAGS_ON(T, "b = bond()[4]\n", "W0612 1: bond() is the covalent bonds, numbered among themselves; the system's bond 4 is bond[4], "
        "and bond(kind='covalent')[4] says the covalent one | bond[4]\n");
    EXPECT_DIAGS_ON(T, "b = bond(kind='covalent')[4]\n", "");
    EXPECT_DIAGS_ON(T, "b = bond()[1:3]\n", "");
    EXPECT_DIAGS("x = len[0]\n", "E0319 1: `len` is a function: call it, len(...)\n");
    EXPECT_DIAGS("x = sqrt\n", "E0319 1: `sqrt` is a function: call it, sqrt(...)\n");
}

// bond(): kind=, order= and origin= with and/or/not; the strong bonds, covalent and coordinate, by default
UTEST_F(vial_check, bond_keywords) {
    const md_system_t* T = vial_test_system('T');
    const md_system_t* P = vial_test_system('P');
    ASSERT_TRUE(T != NULL && P != NULL);
    EXPECT_TYPE_ON(T, "n = len(bond())\n", 1, "int, static = 7085");
    EXPECT_TYPE_ON(T, "n = len(bond(kind='covalent' or 'coordinate'))\n", 1, "int, static = 7085");
    // 'covalent' is the bond graph, the default, the bonds shown: a coordinate bond is a covalent one
    EXPECT_TYPE_ON(T, "n = len(bond(kind='covalent'))\n", 1, "int, static = 7085");
    EXPECT_TYPE_ON(T, "n = len(bond(kind='covalent' and not 'coordinate'))\n", 1, "int, static = 7078");
    EXPECT_TYPE_ON(T, "n = len(bond(kind='coordinate'))\n", 1, "int, static = 7");     // MG and its ligands
    EXPECT_TYPE_ON(T, "n = len(bond(kind='interaction'))\n", 1, "int, frame");   // hydrogen bonds are found per frame
    EXPECT_TYPE_ON(T, "n = len(bond(kind='contact'))\n", 1, "int, static = 0");
    // Ionic and halogen bonds are found per frame too (md_interaction); T has charged groups, and no halogen
    EXPECT_TYPE_ON(T, "n = len(bond(kind=['contact', 'ionic', 'halogen']))\n", 1, "int, frame");
    EXPECT_TYPE_ON(T, "b = bond(kind='ionic')\n", 1, "set[?][2], frame");
    EXPECT_DIAGS_ON(T, "b = bond(kind='ionic')\n", "");
    EXPECT_DIAGS_ON(T, "b = bond(kind='halogen')\n", "W0601 1: `bond(kind='halogen')` finds no halogen bonds: the system has no Cl, Br or I bonded to a C\n");
    EXPECT_DIAGS_ON(T, "b = bond(kind=['hydrogen', 'halogen'])\n", "W0601 1: `bond(kind=['hydrogen', 'halogen'…` finds no hydrogen bonds: the system's N and O "
        "carry no hydrogens; no halogen bonds: the system has no Cl, Br or I bonded to a C\n");
    EXPECT_DIAGS_ON(T, "b = bond(kind='interaction')\n", "");     // the ionic bonds can be found
    EXPECT_TYPE_ON(T, "b = bond(within(8.0, of=particle(resname='GTP')), kind='ionic' or 'hydrogen')\n", 1, "set[?][2], frame");
    // A bond is of one kind: and between two kinds holds for none, whatever the system
    EXPECT_DIAGS_ON(T, "b = bond(kind='hydrogen' and 'ionic')\n", "W0601 1: no bond is of the kind `'hydrogen' and 'ionic'`: a bond is of one kind, "
        "so and between two kinds holds for none\n");
    EXPECT_DIAGS("b = bond(kind='coordinate' and 'elastic')\n", "W0601 1: no bond is of the kind `'coordinate' and 'elastic'`: a bond is of one kind, "
        "so and between two kinds holds for none\n");
    EXPECT_TYPE_ON(T, "b = bond(kind='interaction' and 'ionic')\n", 1, "set[?][2], frame");      // the ionic bonds
    // An order is one value per bond: a resonance's word, else 1 to 3; the coordinate bonds have none
    EXPECT_TYPE_ON(T, "n = len(bond(order=1))\n", 1, "int, static = 5078");
    EXPECT_TYPE_ON(T, "n = len(bond(order=2))\n", 1, "int, static = 946");
    EXPECT_TYPE_ON(T, "n = len(bond(order='aromatic'))\n", 1, "int, static = 681");
    EXPECT_TYPE_ON(T, "n = len(bond(order='delocalized'))\n", 1, "int, static = 373");
    EXPECT_TYPE_ON(T, "n = len(bond(order=not 1))\n", 1, "int, static = 2000");     // 946 + 681 + 373
    EXPECT_TYPE_ON(T, "n = len(bond(order=1..2))\n", 1, "int, static = 6024");
    EXPECT_TYPE_ON(T, "n = len(bond(order=2 or 'aromatic'))\n", 1, "int, static = 1627");
    EXPECT_TYPE_ON(T, "n = len(bond(residue('PHE')[0], order='aromatic'))\n", 1, "int, static = 6");
    EXPECT_TYPE_ON(T, "n = len(bond(particle(resname='ASP'), order='delocalized'))\n", 1, "int, static = 102");   // 51 carboxylates
    EXPECT_TYPE_ON(T, "n = len(bond(origin='file'))\n", 1, "int, static = 151");
    EXPECT_TYPE_ON(T, "n = len(bond(origin='inferred'))\n", 1, "int, static = 6934");
    EXPECT_TYPE_ON(P, "n = len(bond(order='delocalized'))\n", 1, "int, static = 2");
    EXPECT_DIAGS_ON(T, "b = bond(order=5)\n", "E0206 1: 5 is no order of a bond; the orders are 1, 2, 3, 4, 'aromatic' or 'delocalized'\n");
    EXPECT_DIAGS_ON(T, "b = bond(order='double')\n", "E0206 1: 'double' is no order of a bond; the orders are 1, 2, 3, 4, 'aromatic' or 'delocalized'\n");
    EXPECT_DIAGS_ON(T, "n = len(bond(order=4))\n", "W0601 1: `bond(order=4)` matches nothing in its scope\n");
    EXPECT_DIAGS_ON(T, "b = bond(kind='strong')\n", "E0206 1: 'strong' is no kind of bond; the kinds are covalent, coordinate, elastic, metallic, "
        "interaction, contact, hydrogen, ionic and halogen\n");
    EXPECT_DIAGS_ON(T, "b = bond(kind='noncovalent')\n", "E0206 1: 'noncovalent' is no kind of bond; the kinds are covalent, coordinate, elastic, "
        "metallic, interaction, contact, hydrogen, ionic and halogen\n");
    EXPECT_DIAGS_ON(T, "b = bond(origin='pdb')\n", "E0206 1: 'pdb' is no origin of a bond; the origins are file, topology, user and inferred\n");
    EXPECT_DIAGS_ON(T, "b = bond(color='red')\n", "E0202 1: `bond` takes no keyword `color`; it takes s, kind, order and origin\n");
    EXPECT_DIAGS_ON(T, "b = bond(origin=1)\n", "E0206 1: `origin` takes a string, a list of strings, or and/or/not over strings; this is int\n");
    EXPECT_DIAGS_ON(T, "b = particle(order=1)\n", "E0202 1: `particle` takes no keyword `order`; it takes name, serial, element, kind, type, resid, "
        "resname, chain, role, hybridization, aromatic, metallic, hydrogens, formal_charge and scope\n");
    // A set per frame takes and/or/not as the check resolved it, as a selector does
    EXPECT_TYPE_ON(T, "b = bond(within(5.0, of=particle(resname='GTP')), order=not 1)\n", 1, "set[?][2], frame");
    EXPECT_TYPE_ON(T, "b = bond(within(5.0, of=particle(resname='GTP')), order=['aromatic', 'delocalized'])\n", 1, "set[?][2], frame");
    // Hydrogen bonds are found at each frame; T has no hydrogens on its N and O to find them with
    EXPECT_TYPE_ON(P, "h = bond(kind='hydrogen')\n", 1, "set[?][2], frame");
    EXPECT_DIAGS_ON(P, "h = bond(kind='hydrogen')\n", "");
    EXPECT_DIAGS_ON(T, "h = bond(kind='hydrogen')\n", "W0601 1: `bond(kind='hydrogen')` finds no hydrogen bonds: the system's N and O carry no hydrogens\n");
    EXPECT_TYPE_ON(P, "h = bond(kind='hydrogen', origin='user')\n", 1, "set[0][2], static");
    EXPECT_TYPE_ON(P, "h = bond(kind='hydrogen' or 'covalent')\n", 1, "set[?][2], frame");
    EXPECT_TYPE_ON(P, "h = bond(kind='interaction' and not 'contact')\n", 1, "set[?][2], frame");
    EXPECT_DIAGS_ON(P, "h = bond(kind='interaction' and not 'contact')\n", "");
    EXPECT_TYPE_ON(P, "h = bond(kind=['hydrogen', 'ionic', 'halogen'])\n", 1, "set[?][2], frame");
    // The bonds of each frame against the system's, with an atom in s
    EXPECT_TYPE_ON(T, "f = formed(particle(resname='GTP'))\n", 1, "set[?][2], frame");
    EXPECT_TYPE_ON(T, "f = broken(tolerance=0.2, breakable=['file', 'inferred', 'topology'])\n", 1, "set[?][2], frame");
    EXPECT_DIAGS_ON(T, "f = formed(bond())\n", "E0313 1: `formed` takes one set; particle(...) merges an array of them\n");
}

UTEST_F(vial_check, selectors_without_a_system) {
    EXPECT_TYPE("r = residue(id=1..4)\n", 1, "set[n], static");
    EXPECT_TYPE("p = particle(name='CA')\n", 1, "set, static");
    EXPECT_TYPE("n = len(residue)\n", 1, "int, static");
    EXPECT_TYPE("n = count(protein)\n", 1, "int, static");
    EXPECT_TYPE("w = within(5.0, of=protein)\n", 1, "set, frame");
    EXPECT_TYPE("r = residue(within(5.0, of=protein))\n", 1, "set[?], frame");
    EXPECT_DIAGS("w = within(5.0, protein)\n", "E0203 1: `within` takes the radius as its one positional argument; of= is always written, of=protein | of=protein\n");
    EXPECT_DIAGS("w = within(5.0 ns, of=protein)\n", "E0313 1: `within` takes a radius, one length; this is float ps\n");
    // What the data gives is not known: a type is a string, and a B-factor may be missing
    EXPECT_TYPE("t = type(particle(name='CA'))\n", 1, "str[n], static");
    EXPECT_TYPE("b = bfactor(particle(name='CA'))\n", 1, u8"float[n] Å² | missing, static");
    EXPECT_DIAGS("t = particle(type=1)\n", "E0206 1: `type` takes a string, a list of strings, or and/or/not over strings; this is int\n");
}

// ### STEP 5: KINDS AND GEOMETRY ###

UTEST_F(vial_check, positions) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    EXPECT_TYPE_ON(T, "p = particle(resname='GTP').xyz\n", 1, u8"float[32][3] Å, frame");
    EXPECT_TYPE_ON(T, "z = protein.z\n", 1, u8"float[6784] Å, frame");
    EXPECT_TYPE_ON(T, "w = residue(kind='water').xyz\n", 1, u8"float[8][3] Å, frame");
    EXPECT_DIAGS_ON(T, "p = positions(particle(name='MG'))\n", "E0201 1: the positions of a set are particle(name='MG').xyz | particle(name='MG').xyz\n");
    EXPECT_TYPE_ON(T, "n = residue(within(5.0, of=protein)).xyz\n", 1, "error, static");
    EXPECT_TYPE_ON(T, "n = within(5.0, of=protein).xyz\n", 1, u8"float[?][3] Å, frame");
    EXPECT_DIAGS_ON(T, "r = residue(chain='A', kind='amino_acid').xyz\n",
        u8"E0318 1: `residue(chain='A', kind='amino_a…` holds 433 sets of 4 to 14 particles; their positions do not form one array"
        " | particle(residue(chain='A', kind='amino_acid')).xyz\n");
    EXPECT_TYPE_ON(T, "m = mass(particle(resname='GTP'))\n", 1, "float[32] u, static");
    EXPECT_TYPE_ON(T, "e = element(particle(resname='GTP'))\n", 1, "str[32], static");
    EXPECT_TYPE_ON(T, "q = charge(protein)\n", 1, "float[6784] e, static");
}

UTEST_F(vial_check, centres_and_points) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    EXPECT_TYPE_ON(T, "c = particle(resname='GTP').com\n", 1, u8"float[3] Å, frame");
    EXPECT_TYPE_ON(T, "c = com(residue(chain='A', kind='amino_acid'))\n", 1, u8"float[433][3] Å, frame");
    EXPECT_TYPE_ON(T, "c = com(residue(chain='A'), weights=None)\n", 1, u8"float[442][3] Å, frame");
    EXPECT_TYPE_ON(T, "c = [1.0, 2.0, 3.0].com\n", 1, u8"float[3] Å, static");
    EXPECT_DIAGS_ON(T, "c = com(protein, weights='charge')\n", "E0313 1: weights= takes 'mass', None, or one number per point, float[n]; this is str\n");
    // weights= is the same everywhere: 'mass', None, or one number per point; an array pairs with one set's points
    EXPECT_TYPE_ON(T, "c = com(protein, weights=charge(protein))\n", 1, u8"float[3] Å, frame");
    EXPECT_TYPE_ON(T, "c = fit(protein.xyz, at(protein.xyz, frame=0), weights=mass(protein))\n", 1, u8"float[6784][3] Å, frame");
    EXPECT_TYPE_ON(T, "w = weight(protein)\n", 1, "float[6784] u, static");
    EXPECT_TYPE_ON(T, "w = weight(protein, weights=None)\n", 1, "float[6784], static");
    EXPECT_TYPE_ON(T, "w = weight(protein, weights=charge(protein))\n", 1, "float[6784] e, static");
    EXPECT_DIAGS_ON(T, "c = com(residue, weights=mass(protein))\n",
        "E0313 1: an array of weights pairs with the points of one set, and `com` is given set[880]; weights='mass' weighs each set's particles\n");
    EXPECT_DIAGS_ON(T, "c = com(protein, weight=None)\n", "E0202 1: `com` takes no keyword `weight`; it is weights= | weights=None\n");
    EXPECT_DIAGS_ON(T, "a, b = common(residue(chain='A'), residue(chain='B'), by='id')\n",
        "E0202 1: `common` takes no keyword `by`; it is match= | match='id'\n");
    EXPECT_DIAGS_ON(T, "l = line(protein.com, water.com, label='x')\n", "E0202 1: `line` takes no keyword `label`; it is text= | text='x'\n");
    EXPECT_TYPE_ON(T, "d = displacement(particle(name='MG'), particle(resname='GTP').com)\n", 1, u8"float[3] Å, frame");
    EXPECT_TYPE_ON(T, "d = displacement(residue(kind='water'), particle(name='MG'))\n", 1, u8"float[8][3] Å, frame");
    EXPECT_DIAGS_ON(T, "d = displacement(particle(resname='GTP'), particle(name='MG'))\n",
        "E0302 1: `displacement` needs a point for a; `particle(resname='GTP')` may hold several particles, so write .com for its centre"
        " or between='closest' | particle(resname='GTP').com\n");
    EXPECT_DIAGS_ON(T, "d = displacement(12, particle(name='MG'))\n",
        "E0302 1: `displacement` needs a point for a; an int is not one | particle[12]\n");
    EXPECT_DIAGS_ON(T, "d = displacement(residue(id=1..4, chain='A').com, residue(id=1..3, chain='B').com)\n",
        "E0301 1: the dimensions `displacement` maps over do not broadcast: `int[4]` and `int[3]`\n");
}

UTEST_F(vial_check, angles_and_pairs) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    EXPECT_TYPE_ON(T, "a = angle(particle(resname='GTP').com, particle(resname='GDP').com, particle(name='MG'))\n", 1, u8"float °, frame");
    EXPECT_TYPE_ON(T, "a = angle([1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0])\n", 1, u8"float °, static");
    EXPECT_TYPE_ON(T, "c = com(residue(id=1..8, chain='A'))\nt = dihedral(c[0:4])\n", 2, u8"float °, frame");
    EXPECT_TYPE_ON(T, "c = com(residue(id=1..8, chain='A'))\nt = dihedral(c[0], c[1], c[2], c[3:5])\n", 2, u8"float[2] °, frame");
    EXPECT_DIAGS_ON(T, "a = angle(particle(name='MG'), particle(name='MG'))\n", "E0204 1: `angle` takes 3 points; it got 2\n");
    EXPECT_TYPE_ON(T, "d, i, j = closest_pair(particle(resname='GTP'), particle(resname='VLB'))\n", 1, u8"float Å and int and int, frame");
    EXPECT_TYPE_ON(T, "c = com(residue(chain='A', kind='amino_acid'))\nd, i, j = closest_pair(c[:, None], c, distinct=True)\n", 2,
        u8"float[433] Å and int[433] and int[433], frame");
    EXPECT_DIAGS_ON(T, "c = com(residue(chain='A', kind='amino_acid'))\nd, i, j = closest_pair(c[:, None], c)\n",
        "W0608 2: `closest_pair` pairs every point with itself, so the shortest distance is zero; distinct=True leaves those pairs out"
        " | closest_pair(c[:, None], c, distinct=True)\n");
    EXPECT_DIAGS_ON(T, "d, i, j = farthest_pair(protein, protein)\n", "");
    EXPECT_TYPE_ON(T, "f = fit(particle(resname='GTP'), particle(resname='GTP').xyz)\n", 1, u8"float[32][3] Å, frame");
}

// ### STEP 6: REDUCTIONS, MATH AND ARRAYS ###

UTEST_F(vial_check, reductions) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    EXPECT_TYPE_ON(T, "c = com(residue(chain='A'))\ns = sum(c)\n", 2, u8"float Å, frame");
    EXPECT_TYPE_ON(T, "c = com(residue(chain='A'))\ns = mean(c, axis=0)\n", 2, u8"float[3] Å, frame");
    EXPECT_TYPE_ON(T, "c = com(residue(chain='A'))\ns = var(c, axis=-1)\n", 2, u8"float[442] Å², frame");
    EXPECT_TYPE_ON(T, "c = com(residue(chain='A'))\ns = mean(c, axis='frame')\n", 2, u8"float[442][3] Å, trajectory");
    EXPECT_TYPE_ON(T, "c = com(residue(chain='A'))\ns = std(c, axis=(0, 'frame'))\n", 2, u8"float[3] Å, trajectory");
    EXPECT_TYPE_ON(T, "c = com(residue(chain='A'))\ni = argmin(c, axis=0)\n", 2, "int[3], frame");
    EXPECT_TYPE_ON(T, "z = protein.z\nn = sum(z > 10.0)\n", 2, "int, frame");
    EXPECT_TYPE_ON(T, "z = protein.z\nm = min(z, 5.0)\n", 2, u8"float[6784] Å, frame");
    EXPECT_TYPE_ON(T, "b = any(residue(id=501))\n", 1, "set, static");
    EXPECT_TYPE_ON(T, "n = count(any(residue(id=501)))\n", 1, "int, static = 60");
    EXPECT_TYPE_ON(T, "n = count(all(residue(chain='A')[0:2]))\n", 1, "int, static = 0");
    EXPECT_DIAGS_ON(T, "c = com(residue(chain='A'))\ns = sum(c, axis=2)\n",
        u8"E0316 2: axis=2 on `float[442][3] Å`, which has 2 dimensions | axis=1\n");
    EXPECT_DIAGS_ON(T, "s = sum(5.0, axis='frame')\n", "E0316 1: axis='frame' on a static value, which has no frames\n");
    EXPECT_DIAGS_ON(T, "z = protein.z\nm = mean(z, by=residue)\n",
        "W0405 2: the groups with no values are missing\nW0603 2: 15 of 880 groups have no values in `z`\n");
    EXPECT_TYPE_ON(T, "z = protein.z\nm = mean(z, by=residue)\n", 2, u8"float[880] Å | missing, frame");
    EXPECT_DIAGS_ON(T, "m = mean(zeros((10,)), by=residue)\n", "E0311 1: by= groups particles, and `float[10]` has no dimension over particles\n");
    EXPECT_TYPE_ON(T, "n = within(5.0, of=protein).z\nm = max(n)\n", 2, u8"float Å | missing, frame");
}

UTEST_F(vial_check, math) {
    EXPECT_TYPE("d = sqrt(4.0 'Å^2')\n", 1, u8"float Å, static");
    EXPECT_TYPE("a = asin(0.5)\n", 1, u8"float °, static");
    EXPECT_TYPE("s = sin(30 deg)\n", 1, "float, static");
    EXPECT_DIAGS("e = exp(2.0 nm)\n", "W0501 1: `exp` takes a value without a unit; this is float Å | unitless(...)\n");
    EXPECT_TYPE("d = dot([1.0, 0.0, 0.0], [0.0, 1.0, 0.0])\n", 1, "float, static");
    EXPECT_TYPE("c = cross([1.0, 0.0, 0.0] * 1 nm, [0.0, 1.0, 0.0])\n", 1, "float[3] Å, static");
    EXPECT_TYPE("n = norm([[3.0, 4.0, 0.0]] * 1 nm)\n", 1, "float[1] Å, static");
    EXPECT_TYPE("u = normalize([3.0, 4.0, 0.0] * 1 nm)\n", 1, "float[3], static");
    EXPECT_TYPE("w = where([True, False], [1.0, 2.0], 0.0)\n", 1, "float[2], static");
    EXPECT_TYPE("u = unitless(3.0 nm)\n", 1, "float, static = 30.0");
    EXPECT_TYPE("i = int(3.7)\n", 1, "int, static = 3");
    EXPECT_TYPE("a = atan2(1.0 nm, 2.0 nm)\n", 1, u8"float °, static");
}

UTEST_F(vial_check, building_and_joining) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    EXPECT_TYPE_ON(T, "w = zeros(shape(residue(chain='A')))\n", 1, "float[442], static");
    EXPECT_TYPE_ON(T, "n = shape(residue(chain='A'))[0]\n", 1, "int, static = 442");
    EXPECT_TYPE("g = zeros((10, 3))\n", 1, "float[10][3], static");
    EXPECT_TYPE("g = full(4, 2.0 nm)\n", 1, "float[4] Å, static");
    EXPECT_TYPE("g = ones(3, unit='kJ/mol')\n", 1, "float[3] kJ/mol, static");
    EXPECT_TYPE("r = linspace(0.0, 20.0, 81)\n", 1, "float[81], static");
    EXPECT_TYPE("r = arange(0, 10, 3)\n", 1, "float[4], static");
    EXPECT_TYPE("i = eye(3)\n", 1, "float[3][3], static");
    EXPECT_TYPE("r = reshape(zeros((4, 3)), (2, -1))\n", 1, "float[2][6], static");
    EXPECT_DIAGS("r = reshape(zeros((433, 3)), (400, 3))\n", "E0307 1: 1299 values do not fill 1200\n");
    EXPECT_TYPE("f = flatten(zeros((4, 3)))\n", 1, "float[12], static");
    EXPECT_TYPE("d = diff(zeros((4, 3)), axis=0)\n", 1, "float[3][3], static");
    EXPECT_TYPE("c = concatenate([zeros((4, 3)), zeros((2, 3))])\n", 1, "float[6][3], static");
    EXPECT_DIAGS("c = concatenate([zeros((4, 3)), zeros((4, 2))])\n", "E0309 1: `float[4][3]` and `float[4][2]` differ in dimension 1\n");
    EXPECT_TYPE_ON(T, "ab = concatenate([residue(id=1..4, chain='A'), residue(id=1..4, chain='B')])\n", 1, "set[8], static");
    EXPECT_TYPE_ON(T, "a, b = common(residue(chain='A', kind='amino_acid'), residue(chain='B', kind='amino_acid'), match='id')\n", 1,
        "set[424] and set[424], static");
    EXPECT_TYPE("w, v = eigh(eye(3) * 1 nm)\n", 1, "float[3] Å and float[3][3], static");
    EXPECT_DIAGS("d = det(zeros((3, 2)))\n", "E0310 1: `det` needs a square matrix; this is `float[3][2]`\n");
    EXPECT_TYPE("m = missing_where([True, False], [1.0, 2.0])\n", 1, "float[2] | missing, static");
    EXPECT_TYPE("m = filled(missing_where([True, False], [1.0, 2.0]), 0.0)\n", 1, "float[2], static");
}

// ### STEP 7: DEFS ###

UTEST_F(vial_check, defs) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    EXPECT_TYPE("def twice(v):\n    return 2 * v\nd = twice(3.0 nm)\n", 3, "float Å, static = 60.0");
    EXPECT_TYPE("def f(a, b=2.0):\n    return a + b\nd = f(1.0 nm)\n", 3, "float Å, static = 12.0");
    EXPECT_TYPE("def f(a, b=2.0):\n    return a + b\nd = f(b=1 ns, a=2 ns)\ne = f(5 ns, 1 ns)\n", 3, "int ps, static = 3000");
    EXPECT_TYPE("def f(a, b=2.0):\n    return a + b\nd = f(b=1 ns, a=2 ns)\ne = f(5 ns, 1 ns)\n", 4, "int ps, static = 6000");
    EXPECT_TYPE("def f(a, op='sum'):\n    if op == 'sum':\n        return a\n    return a > 0\nd = f(1.0)\ne = f(1.0, op='x')\n", 5, "float, static = 1.0");
    EXPECT_TYPE("def f(a, op='sum'):\n    if op == 'sum':\n        return a\n    return a > 0\nd = f(1.0)\ne = f(1.0, op='x')\n", 6, "bool, static = True");
    EXPECT_DIAGS("def f(op):\n    assert op in ('a', 'b'), \"op= takes 'a' or 'b'\"\n    return 1\nx = f('c')\n",
        "E0314 2: op= takes 'a' or 'b'\n");
    EXPECT_DIAGS("def f(a):\n    return a\nx = f()\ny = f(1, 2)\nz = f(b=1)\n",
        "E0204 3: `f` needs a\nE0204 4: `f` takes 1 argument\nE0202 5: `f` takes no keyword `b`\n");
    EXPECT_TYPE_ON(T, "def size(r: set):\n    return count(r)\nn = size(residue(chain='A'))\n", 3, "int[442], static");
    EXPECT_TYPE_ON(T, "def mid(p: points):\n    return mean(p, axis=0)\nm = mid(residue(chain='A', kind='amino_acid'))\n", 3,
        u8"float[433][3] Å, frame");
    EXPECT_TYPE_ON(T, "def f(a: point, b: point):\n    return norm(b - a)\nd = f(residue(kind='water'), particle(name='MG'))\n", 3,
        u8"float[8] Å, frame");
}

UTEST_F(vial_check, prelude_defs) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    EXPECT_TYPE_ON(T, "d = distance(particle(name='MG'), particle(resname='GTP').com)\n", 1, u8"float Å, frame");
    EXPECT_TYPE_ON(T, "d = distance(particle(resname='GTP'), particle(resname='VLB'), between='closest')\n", 1, u8"float Å, frame");
    EXPECT_TYPE_ON(T, "d = distance(residue(chain='A', kind='amino_acid'), particle(resname='VLB'), between='farthest')\n", 1,
        u8"float[433] Å, frame");
    EXPECT_TYPE_ON(T, "g = gyration(residue(chain='A', kind='amino_acid'))\n", 1, u8"float[433] Å, frame");
    EXPECT_TYPE_ON(T, "c = centroid(particle(resname='GTP'))\n", 1, u8"float[3] Å, frame");
    EXPECT_DIAGS_ON(T, "g = particle(resname='GTP')\nd = distance(g, particle(resname='GDP'))\n",
        "E0302 2: distance: `displacement` needs a point for a; `g` may hold several particles, so write .com for its centre or between='closest' | g.com\n"
        "E0302 2: distance: `displacement` needs a point for b; `particle(resname='GDP')` may hold several particles, so write .com for its centre"
        " or between='closest' | particle(resname='GDP').com\n");
    EXPECT_DIAGS_ON(T, "g = particle(resname='GTP')\nd = distance(g, g, between='closest')\n",
        "W0608 2: distance: `closest_pair` pairs every point with itself, so the shortest distance is zero; distinct=True leaves those pairs out\n");
    EXPECT_DIAGS_ON(T, "d = distance(particle(name='MG'), particle(name='MG'), between='nearest')\n",
        "E0314 1: distance: between= takes 'closest' or 'farthest'\n");
    EXPECT_DIAGS_ON(T, "g = gyration(protein, weights='charge')\n", "E0313 1: gyration: weights= takes 'mass', None, or one number per point, float[n]; this is str\n");
}

UTEST_F(vial_check, comprehensions) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    EXPECT_TYPE_ON(T, "cas = [particle(r, name='CA') for r in residue(chain='A', kind='amino_acid')]\n", 1, "set[433], static");
    EXPECT_TYPE_ON(T, "cas = [particle(r, name='CA') for r in residue(chain='A', kind='amino_acid')]\np = cas.xyz\n", 2,
        u8"float[433][3] Å, frame");
    EXPECT_TYPE_ON(T, "cas = [particle(r, name='CA') for r in residue(chain='A', kind='amino_acid')]\nl = label(cas)[2]\n", 2,
        "str, static = 'GLU3/A'");
    EXPECT_TYPE_ON(T, "m = [count(r) for r in residue(chain='A')]\n", 1, "int[442], static");
    EXPECT_TYPE_ON(T, "m = [count(r) for r in residue(chain='A') if count(r) > 5]\n", 1, "int[n], static");
    EXPECT_TYPE_ON(T, "s = [i * 2 for i in range(10)]\n", 1, "int[10], static");
    EXPECT_TYPE_ON(T, "s = [i for i in range(2, 11, 3)]\n", 1, "int[3], static");
    // Sets indexed by a range: the range's ints are not sets to evaluate element by element (found by fuzzing)
    EXPECT_TYPE_ON(T, "s = [residue[i] for i in range(3)]\n", 1, "set[3], static");
    EXPECT_TYPE_ON(T, "p = [distance(a.com, b.com) for a, b in zip(residue[0:7], residue[8:15])]\n", 1, u8"float[7] Å, frame");
    EXPECT_DIAGS_ON(T, "p = [a for a, b in zip(residue[0:7], residue[8:14])]\n", "E0301 1: `zip` pairs elements in order, and these have 7 and 6\n");
    EXPECT_TYPE_ON(T, "o = [p for p in particle(resname='GTP')]\n", 1, "set[32], static");
    EXPECT_DIAGS_ON(T, "o = [p for p in 5]\n", "E0313 1: a comprehension iterates over an array, a set, range() or zip(); this is int\n");
}

UTEST_F(vial_check, folds_and_loops) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    const char* run =
        "e = distance(particle(name='MG'), particle(resname='GTP').com)\n"
        "def step(s, v):\n"
        "    return where(v > 30.0, s + 1, 0)\n"
        "run = fold(step, e, init=0)\n"
        "top = max(run, axis='frame')\n";
    EXPECT_TYPE_ON(T, run, 4, "int, trajectory, per frame");
    EXPECT_TYPE_ON(T, run, 5, "int, trajectory");
    EXPECT_DIAGS_ON(T, "e = particle(resname='GTP').com\ndef step(s, v):\n    return v\nr = fold(step, e, init=0.0)\n",
        u8"E0315 4: the step returns float[3] Å; init is float, and a fold's state keeps its type\n");
    EXPECT_TYPE_ON(T, "e = distance(particle(name='MG'), particle(resname='GTP').com)\np = previous(e)\n", 2,
        u8"float Å | missing, trajectory, per frame");
    EXPECT_DIAGS_ON(T, "e = distance(particle(name='MG'), particle(resname='GTP').com)\np = previous(e)\nq = p * 2\n",
        "W0405 2: this may be missing in some frames; the series shows gaps there\n");
    EXPECT_TYPE_ON(T, "e = distance(particle(name='MG'), particle(resname='GTP').com)\nc = cumulative(e, op='max')\n", 2,
        u8"float Å, trajectory, per frame");
    EXPECT_TYPE_ON(T, "f = frame()\n", 1, "int, frame");
    EXPECT_TYPE_ON(T, "t = time()\n", 1, "float64 ps, frame");
    // A loop is unrolled, so what it accumulates is known: in a def, and at top level
    EXPECT_TYPE("def total(n):\n    s = 0\n    for i in range(n):\n        s = s + i\n    return s\nx = total(4)\n", 6, "int, static = 6");
    EXPECT_TYPE("t = 0\nfor q in range(4):\n    t += q\nu = t\n", 4, "int, static = 6");
    EXPECT_DIAGS("t = 0\nfor q in range(4):\n    t += q\n", "");
    // Its turns must be known when compiling; a comprehension runs over any number
    EXPECT_DIAGS_ON(T, "ca = particle(name='CA')\nn = 0\nfor r in residue(within(5.0, of=ca)):\n    n += count(r)\n",
        "E0801 3: a for over `residue(within(5.0, of=ca))` is not supported yet: how many times it runs is known only per "
        "frame, and a loop is unrolled when compiling; a comprehension, or a reduction, runs over any number\n");
    EXPECT_DIAGS("s = 0\nfor q in range(4):\n    if frame() > 2:\n        break\n    s += q\n",
        "E0403 4: `break` under a condition that changes per frame: a loop runs the same turns in every frame, so the "
        "condition must be known when compiling; where() chooses a value per frame\n");
    EXPECT_DIAGS("break\n", "E0101 1: `break` outside a loop\n");
    // A return is a def's: at top level, also within a top-level loop, there is nothing to return from, and what
    // follows is still checked
    EXPECT_DIAGS("return 1\nx = y\n", "E0101 1: `return` outside a def\nE0201 2: `y` is not defined\n");
    EXPECT_DIAGS("for q in range(3):\n    return q\n", "E0101 2: `return` outside a def\n");
    EXPECT_DIAGS("def f():\n    for q in range(3):\n        return q\n    return 0\ny = f()\n", "");
}

// pi, prod, median, percentile, cumsum, sort and argsort: their types, and what they refuse
UTEST_F(vial_check, more_builtins) {
    const md_system_t* P = vial_test_system('P');
    ASSERT_TRUE(P != NULL);
    EXPECT_TYPE("t = 2 * pi\n", 1, "float, static = 6.2831855");
    EXPECT_TYPE("p = prod([2, 3, 4])\n", 1, "int, static");
    EXPECT_TYPE("m = median([1.0, 2.0])\n", 1, "float, static");
    EXPECT_TYPE("q = percentile([1, 2, 3, 4], 25)\n", 1, "float, static");
    EXPECT_TYPE("c = cumsum([1, 2, 3])\n", 1, "int[3], static");
    EXPECT_TYPE("s = sort([3.0, 1.0, 2.0])\n", 1, "float[3], static");
    EXPECT_TYPE("i = argsort([3.0, 1.0, 2.0])\n", 1, "int[3], static");
    EXPECT_TYPE_ON(P, "ca = particle(name='CA')\nd = distance(ca.xyz[:, None], ca.xyz)\nm = median(d, axis=1)\n", 3, u8"float[15] Å, frame");
    EXPECT_TYPE_ON(P, "ca = particle(name='CA')\nd = distance(ca.xyz[:, None], ca.xyz)\no = argsort(d, axis=1)\n", 3, "int[15][15], frame");
    EXPECT_DIAGS_ON(P, "ca = particle(name='CA')\nd = distance(ca[0], ca[14])\nq = percentile(d, 90, axis='frame')\n", "");
    EXPECT_TYPE_ON(P, "ca = particle(name='CA')\nd = distance(ca[0], ca[14])\nq = percentile(d, 90, axis='frame')\n", 3, u8"float Å, trajectory");
    EXPECT_DIAGS_ON(P, "ca = particle(name='CA')\nd = distance(ca[0], ca[14])\nc = cumsum(d, axis='frame')\n",
        "E0316 3: `cumsum` runs along an axis of an array; over frames it is cumulative(d) | cumulative(d)\n");
    EXPECT_TYPE_ON(P, "m = median(mass(particle), by=residue)\n", 1, "float[15] u, static");
    EXPECT_DIAGS_ON(P, "p = prod(mass(particle))\n",
        "E0313 1: `prod` takes unitless numbers, since the unit of a product depends on how many there are; this is float[153] u, and "
        "unitless(mass(particle)) drops the unit\n");
    EXPECT_DIAGS("q = percentile([1, 2, 3], 150)\n", "E0313 1: `percentile` takes q from 0 to 100, known when compiling; this is int\n");
    EXPECT_DIAGS("s = sort(3)\n", "E0316 1: `sort` takes an array; this is int\n");
    EXPECT_DIAGS("pi = 3\n", "W0201 1: `pi` now names a variable; the built-in is hidden from here on\n");
}

// A def that returns a tuple is not mapped over arrays yet: said, rather than an IR that does not verify (found by the fuzzer)
// A fold's state keeps its shape, for int states too (found by the fuzzer)
UTEST_F(vial_check, fold_int_shape) {
    const md_system_t* P = vial_test_system('P');
    ASSERT_TRUE(P != NULL);
    EXPECT_DIAGS_ON(P, "ca = particle(name='CA')\nends = distance(ca[0], ca[14])\ndef step(state, x):\n    return [where(x > 30.0, state + 1, 0)]\n"
        "run = fold(step, ends, init=0)\n",
        "E0315 5: the step returns int[1]; init is int, and a fold's state keeps its type\n");
    EXPECT_DIAGS_ON(P, "ca = particle(name='CA')\nends = distance(ca[0], ca[14])\ndef step(state, x):\n    return where(x > 30.0, state + 1, 0)\n"
        "run = fold(step, ends, init=0)\n", "");
}

UTEST_F(vial_check, mapped_tuple) {
    const md_system_t* P = vial_test_system('P');
    ASSERT_TRUE(P != NULL);
    EXPECT_DIAGS_ON(P, "def two(r: points):\n    return (r.com, gyration(r))\nt = two(residue)\n",
        "E0801 3: `two` returns a tuple, and a def that does is not mapped over arrays yet: call it on one group, or return one value and call it "
        "once per value\n");
    EXPECT_DIAGS_ON(P, "def two(r: points):\n    return (r.com, gyration(r))\nc, n = two(residue[0])\n", "");
}

UTEST_F(vial_check, w0607) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    const char* src =
        "res_a = residue(chain='A', kind='amino_acid')\n"
        "cut = full(shape(res_a), 4.0)\n"
        "def near(r: set, cutoff=4.0):\n"
        "    return count(r) > cutoff\n"
        "c = near(res_a, cut)\n"
        "def near2(r: set, cutoff: float = 4.0):\n"
        "    return count(r) > cutoff\n"
        "d = near2(res_a, cut)\n";
    EXPECT_TYPE_ON(T, src, 5, "bool[433][433], static");
    EXPECT_TYPE_ON(T, src, 8, "bool[433], static");
    EXPECT_DIAGS_ON(T, src, "W0607 5: `near` maps over int[433], and cutoff runs over the same units but is passed whole, so the result has both;"
        " annotate it, cutoff: float, to pair them\n");
}

// ### STEP 8: STAGES, PASSES AND OUTPUTS ###

static const char* diags_frames(const char* src, const md_system_t* sys, uint64_t frames, md_allocator_i* alloc) {
    const md_vial_compile_desc_t desc = {.sys = sys, .num_frames = frames};
    md_vial_program_t* prog = md_vial_compile(md_str_from_cstr(src), &desc, alloc);
    const md_vial_diagnostic_t* d = NULL;
    const size_t n = md_vial_diagnostics(prog, &d);
    char* out = NULL;
    for (size_t i = 0; i < n; ++i) {
        uint32_t line = 1;
        for (uint32_t k = 0; k < d[i].span.beg; ++k) line += src[k] == '\n';
        char buf[512];
        int len = snprintf(buf, sizeof(buf), "%s %u\n", d[i].code, line);
        md_array_push_array(out, buf, (size_t)len, alloc);
    }
    md_array_push(out, '\0', alloc);
    md_vial_program_free(prog);
    return out;
}

UTEST_F(vial_check, stages) {
    const md_system_t* P = vial_test_system('P');
    ASSERT_TRUE(P != NULL);
    const char* base = "ca = particle(name='CA')\nends = distance(ca[0], ca[14])\n";
    char src[1024];
#define WITH(tail) (snprintf(src, sizeof(src), "%s%s", base, tail), src)
    EXPECT_TYPE_ON(P, WITH("m = mean(ends, axis='frame')\n"), 3, u8"float Å, trajectory");
    EXPECT_TYPE_ON(P, WITH("m = ends - mean(ends, axis='frame')\n"), 3, u8"float Å, trajectory, per frame");
    EXPECT_TYPE_ON(P, WITH("s = smooth(ends, 5)\n"), 3, u8"float Å, trajectory, per frame");
    EXPECT_TYPE_ON(P, WITH("v = derivative(ends)\n"), 3, u8"float Å/ps, trajectory, per frame");
    EXPECT_TYPE_ON(P, WITH("h = histogram(ends, axis='frame', bins=32, range=(0.0, 50.0))\n"), 3, "float[32], trajectory");
    EXPECT_TYPE_ON(P, WITH("h = histogram(ends, axis='frame', bins=32, range=0.0..50.0)\n"), 3, "float[32], trajectory");
    EXPECT_TYPE_ON(P, WITH("a = autocorrelation(ends, max_lag=10)\n"), 3, "float[11], trajectory");
    EXPECT_TYPE_ON(P, WITH("f = at(ends, frame=0)\n"), 3, u8"float Å, static");
    EXPECT_STREQ("E0405 3\n", diags_frames(WITH("f = at(ends, frame=38)\n"), P, 38, utest_fixture->alloc));
    EXPECT_STREQ("", diags_frames(WITH("f = at(ends, frame=37)\n"), P, 38, utest_fixture->alloc));
    EXPECT_STREQ("E0404 3\n", diags_frames(WITH("f = at(mean(ends, axis='frame'), frame=0)\n"), P, 0, utest_fixture->alloc));
    EXPECT_STREQ("E0404 3\n", diags_frames(WITH("f = at(at(ends, frame=1) + ends, frame=0)\n"), P, 0, utest_fixture->alloc));
    EXPECT_STREQ("E0313 3\n", diags_frames(WITH("s = smooth(ends, 4)\n"), P, 0, utest_fixture->alloc));
    EXPECT_STREQ("E0403 3\n", diags_frames(WITH("if ends < 5.0:\n    pass\n"), P, 0, utest_fixture->alloc));
    // A value per frame is never None, which its type says
    EXPECT_STREQ("", diags_frames(WITH("b = ends is None\n"), P, 0, utest_fixture->alloc));
    EXPECT_TYPE_ON(P, WITH("b = ends is not None\n"), 3, "bool, static = True");
    EXPECT_STREQ("W0401 3\n", diags_frames(WITH("d = distance(within(3.0, of=ca[0]).xyz, ca[0])\n"), P, 0, utest_fixture->alloc));
    EXPECT_STREQ("", diags_frames(WITH("_d = distance(within(3.0, of=ca[0]).xyz, ca[0])\n"), P, 0, utest_fixture->alloc));
    EXPECT_STREQ("W0404 3\n", diags_frames(WITH("dm = distance(particle.xyz[:, None], particle.xyz)\n"), P, 1000, utest_fixture->alloc));
    EXPECT_STREQ("W0406 5\nW0406 6\n", diags_frames(WITH("a = ends - mean(ends, axis='frame')\nb = a - mean(a, axis='frame')\n"
        "c = b - mean(b, axis='frame')\nd = c - mean(c, axis='frame')\n"), P, 0, utest_fixture->alloc));
#undef WITH
}

// ### STEP 9: DRAWINGS ###

UTEST_F(vial_check, drawings) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    EXPECT_TYPE_ON(T, "l = line(particle(resname='GTP').com, particle(name='MG'))\n", 1, "drawing, frame");
    EXPECT_TYPE_ON(T, "l = line(residue(chain='A').com, particle(name='MG'), text=1.0)\n", 1, "drawing[442], frame");
    EXPECT_TYPE_ON(T, "s = sphere(particle(name='MG'), 3.0) + marker([0.0, 0.0, 0.0])\n", 1, "drawing, frame");
    EXPECT_TYPE_ON(T, "a = arrow([0.0, 0.0, 0.0], direction=[0.0, 0.0, 1.0], length=5.0)\n", 1, "drawing, static");
    EXPECT_TYPE_ON(T, "h = highlight(residue(chain='A'))\n", 1, "drawing[442], static");
    EXPECT_TYPE_ON(T, "t = text(particle(name='MG'), 'MG')\n", 1, "drawing, frame");
    EXPECT_TYPE_ON(T, "d = shown(2.0 nm, sphere([0.0, 0.0, 0.0], 1.0))\n", 1, "float Å, static = 20.0");
    EXPECT_DIAGS_ON(T, "s = sphere(particle(name='MG'), 3.0 ps)\n", "E0313 1: `sphere` takes a length for r; this is float ps\n");
    EXPECT_DIAGS_ON(T, "a = arrow([0.0, 0.0, 0.0])\n", "E0204 1: `arrow` runs from a to b, or from a along direction= for length=\n");
    EXPECT_DIAGS_ON(T, "d = shown(2.0, 3.0)\n", "E0313 1: `shown` attaches a drawing, made by a primitive such as line(); this is float\n");
    EXPECT_DIAGS_ON(T, "b = arrow(particle(resname='GTP'), particle(name='MG'))\n",
        "E0302 1: `arrow` needs a point for a; `particle(resname='GTP')` may hold several particles, so write .com for its centre or"
        " between='closest' | particle(resname='GTP').com\n");
}

UTEST_F(vial_check, bonds_spread_and_set_indices) {
    const md_system_t* T = vial_test_system('T');
    const md_system_t* P = vial_test_system('P');
    ASSERT_TRUE(T != NULL && P != NULL);
    EXPECT_TYPE_ON(T, "b = bond(particle(resname='GTP'))\nn = len(b)\n", 2, "int, static = 34");
    EXPECT_TYPE_ON(T, "b = bond(particle(resname='GTP'))\nl = distance(b[:, 0], b[:, 1])\n", 2, u8"float[34] Å, frame");
    EXPECT_TYPE_ON(P, "p = particle.xyz\nz = p[particle(name='CA')]\n", 2, u8"float[15][3] Å, frame");
    EXPECT_DIAGS_ON(P, "z = zeros(4)[particle(name='CA')]\n", "E0311 1: a set picks values by particle, and `float[4]` has no dimension over particles\n");
    EXPECT_TYPE_ON(T, "s = spread(count(residue(chain='A')), residue(chain='A'))\n", 1, "int[3441], static");   // 3393 protein, 32 GTP, 1 MG, 10 SO4, 5 water
    EXPECT_DIAGS_ON(T, "r = residue(chain='A')[0:2]\ns = spread(count(concatenate([r, r])), concatenate([r, r]))\n",
        "E0306 2: the groups share particles, so each of those would get several values; combine= says how | combine='mean'\n");
}

// attr() on a run whose energy terms are attributes, as an energy file gives them
#include <md_attributes.h>

static const char* type_run(const char* src, uint32_t line, const md_system_t* sys, md_allocator_i* alloc, const char** diags) {
    const md_vial_compile_desc_t desc = {.sys = sys, .run = MD_STR_LIT("run/md")};
    md_vial_program_t* prog = md_vial_compile(md_str_from_cstr(src), &desc, alloc);
    static char out[256];
    md_vial__result_t r;
    if (!md_vial__line_result(prog, line, &r)) snprintf(out, sizeof(out), "(none)");
    else snprintf(out, sizeof(out), "%s, %s", r.types[0], r.stage);
    const md_vial_diagnostic_t* d = NULL;
    const size_t n = md_vial_diagnostics(prog, &d);
    static char dbuf[512];
    dbuf[0] = '\0';
    for (size_t i = 0; i < n; ++i) snprintf(dbuf + strlen(dbuf), sizeof(dbuf) - strlen(dbuf), "%s ", d[i].code);
    *diags = dbuf;
    md_vial_program_free(prog);
    return out;
}

UTEST_F(vial_check, attributes) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    md_system_t sys = *T;
    sys.attributes = (md_attributes_t){.alloc = utest_fixture->alloc};
    md_unit_t kj_mol;
    vial_unit_string(MD_STR_LIT("kJ/mol"), &kj_mol);
    const md_attribute_desc_t time = {.path = MD_STR_LIT("run/md/time"), .flags = MD_ATTRIBUTE_FLAG_TEMPORAL,
        .format = {.type = MD_ATTRIBUTE_TYPE_F64, .components = 1, .rank = 1, .shape = {38}}};
    ASSERT_TRUE(md_attributes_create(&sys.attributes, &time) != MD_ATTRIBUTE_INVALID);
    const char* terms[] = {"run/md/edr/Potential", "run/md/edr/coul_sr_a", "run/md/edr/coul_sr_b"};
    for (int i = 0; i < 3; ++i) {
        const md_attribute_desc_t d = {.path = md_str_from_cstr(terms[i]), .flags = MD_ATTRIBUTE_FLAG_TEMPORAL, .unit = kj_mol,
            .format = {.type = MD_ATTRIBUTE_TYPE_F32, .components = 1, .rank = 1, .shape = {38}}};
        ASSERT_TRUE(md_attributes_create(&sys.attributes, &d) != MD_ATTRIBUTE_INVALID);
    }
    const char* diags;
    EXPECT_STREQ("float kJ/mol, frame", type_run("pot = attr('edr/Potential')\n", 1, &sys, utest_fixture->alloc, &diags));
    EXPECT_STREQ("", diags);
    EXPECT_STREQ("float[2] kJ/mol, frame", type_run("c = attr('edr/coul_sr_*')\n", 1, &sys, utest_fixture->alloc, &diags));
    EXPECT_STREQ("float kJ/mol, frame", type_run("c = sum(attr('edr/coul_sr_*'))\n", 1, &sys, utest_fixture->alloc, &diags));
    type_run("p = attr('edr/Kinetic')\n", 1, &sys, utest_fixture->alloc, &diags);
    EXPECT_STREQ("E0206 ", diags);
    // The run's frame axis gives the number of frames
    type_run("e = attr('edr/Potential')\nf = at(e, frame=38)\n", 2, &sys, utest_fixture->alloc, &diags);
    EXPECT_STREQ("E0405 ", diags);
}

// ### STEP 10: PAIRING, OUTPUTS AND HOVER ###

UTEST_F(vial_check, w0605) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    EXPECT_DIAGS_ON(T, "a = residue(id=1..4, chain='A').com\nb = residue(id=1..4, chain='B').com\nd = a - b\n",
        "W0605 3: dimensions of 4 that run over different units are paired by position: 0 is MET1/A against MET1/B;"
        " common(a, b, match='id') pairs them by id\n");
    EXPECT_DIAGS_ON(T, "c = residue(chain='A').com\nd = c[1:5] - c[0:4]\n", "");
    EXPECT_DIAGS_ON(T, "r = residue(id=1..4, chain='A')\ns = residue(id=1..4, chain='A')\nd = r.com - s.com\n", "");
    EXPECT_DIAGS_ON(T, "a, b = common(residue(id=1..4, chain='A'), residue(id=1..4, chain='B'), match='id')\nd = distance(a.com, b.com)\n", "");
    EXPECT_DIAGS_ON(T, "g = particle(resname='GTP')\nd = distance(g[0:3].xyz, g[3:6].xyz)\n", "");
    EXPECT_DIAGS_ON(T, "d = distance(particle(name='CA', resid=1..4, chain='A').xyz, particle(name='CB', resid=1..4, chain='A').xyz)\n",
        "W0605 1: distance: dimensions of 4 that run over different units are paired by position: 0 is CA/MET1/A against CB/MET1/A;"
        " common(a, b, match='id') pairs them by id\n");
}

UTEST_F(vial_check, outputs_and_hover) {
    const md_system_t* P = vial_test_system('P');
    ASSERT_TRUE(P != NULL);
    const char* src =
        "ca    = particle(name='CA')\n"
        "_p    = particle.xyz\n"
        "rmsf  = sqrt(sum(var(_p, axis='frame'), axis=1))\n"
        "ends  = distance(ca[0], ca[14])\n"
        "h     = histogram(ends, axis='frame', bins=32, range=(0.0, 50.0))\n"
        "near  = residue(within(4.0, of=ca[0]))\n"
        "name0 = label(residue)[0]\n"
        "dev   = ends - mean(ends, axis='frame')\n"
        "big   = zeros((2, 2, 2))\n";
    const md_vial_compile_desc_t desc = {.sys = P};
    md_vial_program_t* prog = md_vial_compile(md_str_from_cstr(src), &desc, utest_fixture->alloc);
    const md_vial_output_t* o = NULL;
    const size_t n = md_vial_outputs(prog, &o);
    ASSERT_EQ(6, (int)n);
    EXPECT_TRUE(md_str_eq(o[0].name, MD_STR_LIT("ca")));   EXPECT_TRUE(o[0].selection);  EXPECT_EQ(MD_VIAL_STAGE_STATIC, o[0].stage);
    EXPECT_TRUE(md_str_eq(o[1].name, MD_STR_LIT("rmsf"))); EXPECT_STREQ(u8"float[153] Å", o[1].type); EXPECT_EQ(MD_VIAL_STAGE_TRAJECTORY, o[1].stage);
    EXPECT_TRUE(md_str_eq(o[2].name, MD_STR_LIT("ends"))); EXPECT_EQ(MD_VIAL_STAGE_FRAME, o[2].stage); EXPECT_EQ(1, (int)o[2].pass);
    EXPECT_TRUE(md_str_eq(o[3].name, MD_STR_LIT("h")));    EXPECT_STREQ("float[32]", o[3].type);
    EXPECT_TRUE(md_str_eq(o[4].name, MD_STR_LIT("near"))); EXPECT_TRUE(o[4].selection); EXPECT_EQ(MD_VIAL_STAGE_FRAME, o[4].stage);
    EXPECT_TRUE(md_str_eq(o[5].name, MD_STR_LIT("dev")));  EXPECT_EQ(MD_VIAL_STAGE_TRAJECTORY_PER_FRAME, o[5].stage); EXPECT_EQ(2, (int)o[5].pass);

    // Hover: the innermost expression at an offset
    md_vial_hover_t hv;
    const uint32_t at_ca0 = (uint32_t)(strstr(src, "ca[0], ca[14]") - src) + 1;    // inside `ca` of ca[0]
    ASSERT_TRUE(md_vial_hover(prog, at_ca0, &hv));
    EXPECT_STREQ("set", hv.type);
    const uint32_t at_idx = (uint32_t)(strstr(src, "ca[0], ca[14]") - src) + 3;    // the 0
    ASSERT_TRUE(md_vial_hover(prog, at_idx, &hv));
    EXPECT_STREQ("int", hv.type);
    EXPECT_STREQ("0", hv.value);
    const uint32_t at_name0 = (uint32_t)(strstr(src, "label") - src);
    ASSERT_TRUE(md_vial_hover(prog, at_name0, &hv));
    EXPECT_STREQ("str[15]", hv.type);
    const uint32_t at_dist = (uint32_t)(strstr(src, "distance") - src);
    ASSERT_TRUE(md_vial_hover(prog, at_dist, &hv));
    EXPECT_STREQ(u8"float Å", hv.type);
    EXPECT_EQ(MD_VIAL_STAGE_FRAME, hv.stage);
    // Where the unit is, for an editor showing units of its own; no number for a value known only per frame
    EXPECT_EQ(6u, hv.unit_at);
    EXPECT_EQ(2u, hv.unit_len);     // Å is two bytes
    EXPECT_TRUE(md_unit_base_equal(hv.unit, md_unit_angstrom()));
    EXPECT_FALSE(hv.has_number);
    ASSERT_TRUE(md_vial_hover(prog, at_idx, &hv));
    EXPECT_EQ(0u, hv.unit_len);
    EXPECT_TRUE(md_unit_is_none(hv.unit));
    EXPECT_FALSE(md_vial_hover(prog, 0xFFFFFF, &hv));
    md_vial_program_free(prog);

    // A quantity known when compiling: its unit, where the type prints it, and its value as a number
    const char* q = "v = 10 ns\nm = [1.0 nm, 2.0 nm]\n";
    prog = md_vial_compile(md_str_from_cstr(q), &desc, utest_fixture->alloc);
    ASSERT_TRUE(md_vial_hover(prog, 7, &hv));     // on the unit, which is the quantity's
    EXPECT_STREQ("int ps", hv.type);    // in VIAL's unit for a time
    EXPECT_EQ(4u, hv.unit_at);
    EXPECT_EQ(2u, hv.unit_len);
    EXPECT_TRUE(hv.has_number);
    EXPECT_EQ(10000.0, hv.number);
    double f = 0.0;
    EXPECT_TRUE(md_unit_conversion_factor(&f, hv.unit, md_unit_second()));
    EXPECT_NEAR(1.0e-12, f, 1e-21);
    md_vial_program_free(prog);
}

// ### GROUPS ###

#include <md_tpr.h>
#include <md_ndx.h>

// The nb tpr, energygrps = CHN SOL (atoms 1-15 and 16-19), and from an index file a group across both and two named
// alike: what group() selects, in which order, and what it refuses
UTEST_F(vial_check, groups) {
    md_allocator_i* alloc = utest_fixture->alloc;
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(md_tpr_system_init_from_file(&sys, &state, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/tpr/nb_fswitch_rf.tpr"), NULL));
    md_ndx_data_t ndx = {0};
    ASSERT_TRUE(md_ndx_data_parse_str(&ndx, MD_STR_LIT("[ SOL ]\n16 17 18 19\n[ Ends ]\n1 19\n[ Odd ]\n1 3 5\n[ Odd ]\n2 4\n[ Z_first ]\n16\n"), alloc));
    ASSERT_TRUE(md_ndx_system_supplement(&sys, &ndx));
    // CHN, SOL (merged with the index file's), Ends, Odd, Odd, Z_first
    ASSERT_EQ(6u, sys.group.count);
    // energygrps in reverse, so a role's order and the system's differ
    const uint32_t rev[] = { 1, 0 };
    md_system_group_set_role(&sys, MD_GROUP_ROLE_ENERGY, rev, 2);

    EXPECT_TYPE_ON(&sys, "g = group\n", 1, "set[6], static");
    EXPECT_TYPE_ON(&sys, "n = len(group(role='energy'))\n", 1, "int, static = 2");
    EXPECT_TYPE_ON(&sys, "n = count(group(role='energy')[0])\n", 1, "int, static = 4");     // SOL first: the role's order
    // A group by one name is one set: the particles of every group of that name
    EXPECT_TYPE_ON(&sys, "g = group('CHN')\n", 1, "set, static");
    EXPECT_TYPE_ON(&sys, "n = count(group('CHN'))\n", 1, "int, static = 15");
    EXPECT_TYPE_ON(&sys, "n = count(group(name='CHN'))\n", 1, "int, static = 15");
    EXPECT_TYPE_ON(&sys, "n = count(group('Odd'))\n", 1, "int, static = 5");                  // Both Odd, 1 3 5 and 2 4
    EXPECT_TYPE_ON(&sys, "n = count(group('SOL', role='energy'))\n", 1, "int, static = 4");
    // A pattern, several names, a role or a set: a set per group
    EXPECT_TYPE_ON(&sys, "n = len(group('Od*'))\n", 1, "int, static = 2");
    EXPECT_TYPE_ON(&sys, "n = len(group(name=['CHN', 'SOL']))\n", 1, "int, static = 2");
    EXPECT_TYPE_ON(&sys, "n = len(group('*d*'))\n", 1, "int, static = 3");                   // Ends and both Odd
    EXPECT_TYPE_ON(&sys, "n = len(group(particle(name='S1')))\n", 1, "int, static = 3");      // SOL, Ends, Z_first hold the last atom's
    EXPECT_TYPE_ON(&sys, "n = len(group('Ends').residue)\n", 1, "int, static = 2");                // CHN1 and SON7, each cut to its one atom
    EXPECT_TYPE_ON(&sys, "n = count(group('CHN').group('Ends'))\n", 1, "int, static = 1");
    EXPECT_DIAGS_ON(&sys, "g = group(role='tcoupl')\n",
        "E0206 1: 'tcoupl' is not a role of groups; the roles are tc, energy, acc, freeze, user1, user2, comm, compressed-x, orire-fit and qmmm\n");
    EXPECT_DIAGS_ON(&sys, "g = group(kind='x')\n", "E0202 1: `group` takes no keyword `kind`; it takes name, role and scope\n");
    // The user's groups are selected as the data's are, and a name need not be one a script could bind
    md_bitset_t mine = md_bitset_range(1, 3);
    md_system_group_add(&sys, MD_STR_LIT("my sel-1"), mine, MD_GROUP_ORIGIN_USER);
    EXPECT_TYPE_ON(&sys, "n = count(group('my sel-1'))\n", 1, "int, static = 2");
    md_system_free(&sys);
}

#include <md_gro.h>

// A nucleosome, two DNA strands and eight histones: an inferred strand is named by its kind, as part(kind=) takes it, and
// its molecule by its parts
UTEST_F(vial_check, part_names) {
    md_allocator_i* alloc = utest_fixture->alloc;
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    ASSERT_TRUE(md_gro_system_init_from_file(&sys, &state, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/nucl-dna.gro"), NULL));
    md_system_infer(&sys, &state, NULL);
    ASSERT_TRUE(md_str_eq(md_system_part_type_description(&sys, 0), MD_STR_LIT("dna")));
    EXPECT_TRUE(md_str_eq(md_vial_part_name(&sys, 0), MD_STR_LIT("dna")));
    EXPECT_STREQ("dna", md_vial_part_kind(&sys, 0));
    EXPECT_TYPE_ON(&sys, "n = len(part('dna'))\n", 1, "int, static = 2");
    EXPECT_TYPE_ON(&sys, "n = len(part(name='peptide'))\n", 1, "int, static = 8");
    EXPECT_TYPE_ON(&sys, "n = len(part(kind='nucleic'))\n", 1, "int, static = 2");
    EXPECT_DIAGS_ON(&sys, "p = part('DNA')\n", "W0601 1: `part('DNA')` matches nothing in its scope\n");
    EXPECT_TYPE_ON(&sys, "n = len(molecule('dna'))\n", 1, "int, static = 2");          // the same word for the molecule
    md_system_free(&sys);
}

// contacts(): of each set of a and each of b, per frame, bool with the dimensions of a then of b
UTEST_F(vial_check, contacts) {
    const md_system_t* T = vial_test_system('T');
    const md_system_t* P = vial_test_system('P');
    ASSERT_TRUE(T && P);
    EXPECT_TYPE_ON(P, "c = contacts(residue)\n", 1, "bool[15][15], frame");
    EXPECT_TYPE_ON(P, "c = contacts(residue, cutoff=3.5, bond_separation=7)\n", 1, "bool[15][15], frame");
    EXPECT_TYPE_ON(P, "f = mean(contacts(residue), axis='frame')\n", 1, "float[15][15], trajectory");     // how often
    EXPECT_TYPE_ON(T, "c = contacts(residue(chain='A'), particle(resname='GTP'))\n", 1, "bool[442], frame");
    EXPECT_TYPE_ON(T, "c = contacts(residue(chain='A'), residue(chain='B'))\n", 1, "bool[442][437], frame");
    EXPECT_DIAGS_ON(T, "c = contacts(particle(resname='GTP'))\n",
        "E0313 1: `contacts` of a with itself takes an array of sets, as residue() gives; this is set\n");
    EXPECT_TYPE_ON(T, "c = contacts(residue(chain='A'), residue(chain='B'), bond_separation=0)\n", 1, "bool[442][437], frame");
    EXPECT_DIAGS_ON(P, "c = contacts(residue, cutoff='near')\n", "E0313 1: `cutoff` is one length; this is str\n");
    EXPECT_DIAGS_ON(P, "c = contacts(residue, bond_separation=-1)\n",
        "E0313 1: `bond_separation` is a count of bonds, 0 to 254, known when compiling; this is -1\n");
    // Between surfaces by default, between centres with cutoff=; not both
    EXPECT_TYPE_ON(P, "c = contacts(residue, surface_distance=0.4)\n", 1, "bool[15][15], frame");
    EXPECT_TYPE_ON(P, "c = contacts(residue, surface_distance=0.05 nm)\n", 1, "bool[15][15], frame");
    EXPECT_DIAGS_ON(P, "c = contacts(residue, surface_distance=1.0, cutoff=4.5)\n",
        "E0313 1: `surface_distance` and `cutoff` are two ways of saying when sets touch, between the van der Waals surfaces of their particles or "
        "between their centres: give one\n");
    EXPECT_DIAGS_ON(P, "c = contacts(residue, surface_distance='near')\n", "E0313 1: `surface_distance` is one length; this is str\n");
    // Atoms of no element known have a placeholder radius: by surface distance W0610, and not by cutoff=
    {
        static const char pdb[] =
            "ATOM      1  XX  DUM A   1       0.000   0.000   0.000  1.00  0.00          XX\n"
            "ATOM      2  XX  DUM A   2       1.000   0.000   0.000  1.00  0.00          XX\n"
            "ATOM      3  XX  DUM A   3       2.000   0.000   0.000  1.00  0.00          XX\n"
            "ATOM      4  C1  CAR A   4       3.000   0.000   0.000  1.00  0.00           C\n"
            "END\n";
        md_system_t sys = {.alloc = utest_fixture->alloc};
        md_system_state_t st = {.alloc = utest_fixture->alloc};
        ASSERT_TRUE(md_pdb_system_init_from_str(&sys, &st, (md_str_t){pdb, sizeof(pdb) - 1}, NULL));
        md_system_infer(&sys, &st, NULL);
        // Nor has it bonds: by bond_separation nothing is left out, W0611
        EXPECT_DIAGS_ON(&sys, "c = contacts(residue)\n",
            "W0611 1: the system has no bonds, so bond_separation leaves nothing out: neighbours along a chain are in contact\n"
            "W0610 1: 3 of the 4 particles are of no element known, so their van der Waals radius is a placeholder of 1.0 Å; `cutoff=` counts a "
            "contact between particle centres\n");
        EXPECT_DIAGS_ON(&sys, "c = contacts(residue, cutoff=4.5, bond_separation=0)\n", "");
    }
}

// A ring's pucker, Cremer and Pople's, and a furanose's pseudorotation: a tuple of arrays per frame; and ring(pucker=),
// the kind of its conformation, per frame
UTEST_F(vial_check, ring_pucker) {
    const md_system_t* T = vial_test_system('T');
    ASSERT_TRUE(T != NULL);
    EXPECT_TYPE_ON(T, "p = pucker(ring)\n", 1, u8"(float[168] Å, float[168] °, float[168] °), frame");
    EXPECT_TYPE_ON(T, "q, th, ph = pucker(ring(kind='sugar'))\n", 1, u8"float[2] Å and float[2] ° and float[2] °, frame");
    EXPECT_TYPE_ON(T, "q, th, ph = pucker(ring[0])\n", 1, u8"float Å and float ° and float °, frame");
    EXPECT_TYPE_ON(T, "p, tau = pseudorotation(ring(kind='sugar'))\n", 1, u8"float[2] ° and float[2] °, frame");
    EXPECT_TYPE_ON(T, "q, th, ph = pucker(residue('PRO')[0].ring)\n", 1, u8"float[1] Å and float[1] ° and float[1] °, frame");
    EXPECT_TYPE_ON(T, "q, th, ph = pucker(ring(particle(resname='PRO')))\n", 1, u8"float[40] Å and float[40] ° and float[40] °, frame");   // a proline's ring each
    EXPECT_DIAGS_ON(T, "p = pucker(residue('PRO'))\n",
        "E0313 1: `pucker` takes rings, as ring() gives them, and `residue('PRO')` is no ring | pucker(ring(residue('PRO')))\n");
    EXPECT_TYPE_ON(T, "r = ring(pucker='chair')\n", 1, "set[?], frame");
    EXPECT_TYPE_ON(T, "r = ring(pucker='envelope' or 'twist', size=5)\n", 1, "set[?], frame");
    EXPECT_DIAGS_ON(T, "r = ring(pucker='half chair')\n", "E0206 1: 'half chair' is no conformation of a ring; the conformations are planar, "
        "chair, boat, skew, half_chair, envelope and twist\n");
}
