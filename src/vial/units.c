// Quantity literals: the unit names that may follow a number, as in `10 ns` and `1.5 kJ/mol`, and the unit strings, as
// in `1.5 'kJ/(mol*nm^2)'`. The names are a closed table, so whether a name after a number is a unit never depends on
// what the script binds: `ps` stays free as a variable, and `10 ps` is always ten picoseconds. Two of the names hold a
// slash, kJ/mol and kcal/mol, the energies of a simulation; any other compound unit is a string.
//
// And the scales VIAL holds values in (vial_unit_canonical): one for each dimension, so that two values of one
// dimension always add and compare as they are, and a ratio of them is a number.

#include "vial_internal.h"

#include <core/md_common.h>
#include <core/md_unit.h>

#include <math.h>
#include <stdio.h>
#include <string.h>

typedef struct vial_unit_name_t {
    const char* name;   // as written after a number
    const char* unit;   // as md_unit_parse reads it
} vial_unit_name_t;

// Names outside ASCII are written as their UTF-8 bytes, which every compiler keeps as they are: \xC3\x85 is Å,
// \xC2\xB5 the micro sign and \xCE\xBC the Greek mu, both read as μ
static const vial_unit_name_t vial_unit_names[] = {
    {"\xC3\x85", "\xC3\x85"}, {"angstrom", "\xC3\x85"}, {"nm", "nm"}, {"pm", "pm"},
    {"fs", "fs"}, {"ps", "ps"}, {"ns", "ns"}, {"\xC2\xB5s", "\xCE\xBCs"}, {"\xCE\xBCs", "\xCE\xBCs"}, {"us", "\xCE\xBCs"},
    {"deg", "deg"}, {"rad", "rad"},
    {"K", "K"}, {"e", "e"}, {"u", "u"}, {"kJ", "kJ"}, {"kcal", "kcal"},
    {"kJ/mol", "kJ/mol"}, {"kcal/mol", "kcal/mol"},
};

static bool unit_ident_char(unsigned char c) {
    return c >= 0x80 || c == '_' || (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9');
}

size_t vial_unit_name_at(md_str_t src, size_t pos) {
    size_t best = 0;
    for (size_t i = 0; i < MD_COUNTOF(vial_unit_names); ++i) {
        const size_t len = strlen(vial_unit_names[i].name);
        if (len <= best || pos + len > src.len || memcmp(src.ptr + pos, vial_unit_names[i].name, len) != 0) continue;
        if (pos + len < src.len && unit_ident_char((unsigned char)src.ptr[pos + len])) continue;    // a longer word
        best = len;
    }
    return best;
}

bool vial_unit_name(md_str_t name, md_unit_t* unit) {
    for (size_t i = 0; i < MD_COUNTOF(vial_unit_names); ++i) {
        if (md_str_eq(name, md_str_from_cstr(vial_unit_names[i].name))) {
            if (unit) md_unit_parse(unit, md_str_from_cstr(vial_unit_names[i].unit));
            return true;
        }
    }
    return false;
}

bool vial_unit_string(md_str_t text, md_unit_t* unit) {
    // md_unit spells micro with the Greek mu; accept the micro sign, which keyboards type, as well
    char buf[128];
    size_t n = 0;
    for (size_t i = 0; i < text.len; ++i) {
        if (n + 2 >= sizeof(buf)) return false;
        if ((unsigned char)text.ptr[i] == 0xC2 && i + 1 < text.len && (unsigned char)text.ptr[i + 1] == 0xB5) {
            buf[n++] = (char)0xCE; buf[n++] = (char)0xBC; ++i;
        } else {
            buf[n++] = text.ptr[i];
        }
    }
    const md_str_t s = md_str_trim((md_str_t){buf, n});
    if (md_str_empty(s)) return false;
    md_unit_t u;
    if (!md_unit_parse(&u, s)) return false;
    if (unit) *unit = u;
    return true;
}

// The scale values of a dimension are held in: a product of Å, ps and degrees for what is made of lengths, times and
// angles (Å/ps, Å³, 1/ps, count/Å³; kelvin, moles and counts are as they are), and kJ/mol for a molar energy, with a
// force, kJ/(mol*Å), and a force constant. These are the quantities a simulation writes in more than one unit, nm and
// Å, fs and ns, kcal/mol and kJ/mol. Anything else has no scale of VIAL's and stays in the unit it came in, false: a
// charge or a dipole (e, D), an energy of one particle (eV, hartree), a mass, a pressure.
static bool canonical_unit(md_unit_base_t d, md_unit_t* out) {
    static const char* names[] = {"\xC3\x85", "ps", "deg", "kJ/mol", "mol", "K", "count"};
    static md_unit_t units[MD_COUNTOF(names)];
    static bool parsed = false;
    if (!parsed) {
        for (size_t i = 0; i < MD_COUNTOF(names); ++i) md_unit_parse(&units[i], md_str_from_cstr(names[i]));
        parsed = true;
    }
    if (d.dim.current) return false;
    int length = d.dim.length, time = d.dim.time, mole = d.dim.mole, energy = 0;
    if (d.dim.mass) {
        // A molar energy, over at most a length squared
        const int m = d.dim.mass;
        if (mole != -m || time != -2 * m || length - 2 * m < -2 * (m > 0 ? m : -m) || length - 2 * m > 0) return false;
        energy = m;
        length -= 2 * m;
        time = 0;
        mole = 0;
    }
    const int exps[] = {length, time, d.dim.angle, energy, mole, d.dim.temp, d.dim.count};
    md_unit_t u = {0};
    for (size_t i = 0; i < MD_COUNTOF(exps); ++i) {
        if (exps[i]) u = md_unit_mul(u, md_unit_pow(units[i], exps[i]));
    }
    *out = u;
    return true;
}

// A unit of VIAL's own scales that holds a molar energy over a length, kJ/(mol*Å) and kJ/(mol*Å^2), as text: md_unit
// has no names for these and prints them in SI. 0 for any other unit.
size_t vial_unit_force_text(md_unit_t unit, char* buf, size_t cap) {
    const md_unit_base_t d = unit.base;
    md_unit_t c;
    if (d.dim.mass != 1 || d.dim.temp || d.dim.angle || d.dim.count || !canonical_unit(d, &c) || !md_unit_equal(c, unit)) return 0;
    const int length = d.dim.length - 2;
    if (length != -1 && length != -2) return 0;
    const int n = snprintf(buf, cap, length == -1 ? "kJ/(mol*\xC3\x85)" : "kJ/(mol*\xC3\x85^2)");
    return n > 0 && (size_t)n < cap ? (size_t)n : 0;
}

bool vial_unit_canonical(md_unit_t unit, md_unit_t* canonical, double* factor) {
    md_unit_t c;
    if (!canonical_unit(unit.base, &c) || c.base.raw_bits != unit.base.raw_bits) return false;
    const double f = md_unit_scale(unit) / md_unit_scale(c);
    if (!(f > 0.0) || fabs(f - 1.0) <= 1.0e-9) return false;
    *canonical = c;
    *factor = f;
    return true;
}
