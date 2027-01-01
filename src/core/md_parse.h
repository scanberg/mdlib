#pragma once

#include <core/md_str.h>

// Text parsing primitives: buffered line reading, whitespace and delimiter tokenization, and numbers.
//
// NUMBERS
//
// md_parse_f64 and md_parse_i64 are the two primitives. Each reads the longest PREFIX of its input
// that is a number and returns how many characters that was, 0 when the input does not start with
// one - so the caller decides whether whatever follows is an error. Neither skips leading
// whitespace, and neither reads a byte outside the view it is given.
//
//   float:    [+-]? ( digits ( '.' digits? )? | '.' digits ) ( [eE] [+-]? digits )?
//             [+-]? ( "inf" | "infinity" | "nan" ), any case
//   integer:  [+-]? digits
//
// An exponent marker without digits after it is not part of the number: "1e" reads as 1 with
// one character consumed, the way strtod reads it.
//
// The float value is CORRECTLY ROUNDED - the same double strtod gives - and does not depend on the
// process locale: a decimal comma locale, which a GTK file dialog can switch the process into, does
// not change what "1.5" means. A mantissa of up to ~15 digits with a power of ten of at most 22, the
// exponent included (every fixed width MD format, and %E as prmtop and cube files print it), is one
// exact multiplication or division; up to 19 significant digits with any exponent goes through Eisel-Lemire, as
// fast_float does it; only a longer mantissa whose 19 digit truncation straddles a rounding boundary
// is handed to strtod, in a form without a decimal point. This takes IEEE arithmetic in the default
// round to nearest mode, which is why md_parse.c is compiled without fast math.
//
// md_parse_float, md_parse_int, md_parse_is_float and md_parse_is_int are the conveniences on top:
//   md_parse_float / md_parse_int        skip leading whitespace, read a prefix, and give 0 when there is none
//   md_parse_is_float / md_parse_is_int  whether the WHOLE string is a number, with nothing around it;
//                                        md_parse_is_float accepts the finite forms only, so "inf" and "nan"
//                                        are not floats here (a script identifier named nan must stay one)

#ifdef __cplusplus
extern "C" {
#endif

// The out of line parts of md_parse_f64, below, which is inline: the scan, and the value when it is one
// exact division, are all a reader's loop runs for nearly every number.
//   md_parse_f64_slow     the value of a scanned number that is not one exact division: a positive power of
//                         ten, a mantissa past 2^53, more than 19 digits. From what the scan found - the
//                         mantissa (its first 19 digits), the power of ten, and the digits as written for
//                         the rare number with more - so nothing is read twice.
//   md_parse_f64_special  a number without a digit: "inf", "infinity" or "nan" in any case, or none at all
double md_parse_f64_slow(uint64_t mantissa, int64_t exp10, size_t num_digits, const char* mant_beg, const char* mant_end);
size_t md_parse_f64_special(double* out_value, md_str_t str);

bool md_parse_is_float(md_str_t str);

// 10^0 .. 10^22, every power of ten a double holds exactly
extern const double md_parse_pow10_exact[23];

#ifdef __cplusplus
}
#endif

// When the mantissa is an integer a double holds (up to 2^53) and the power of ten - the written exponent less
// the fraction digits - is 10^0 to 10^-22, the value is one exact IEEE division (Clinger, 1990). That is every
// fixed width decimal, and every %E whose exponent is at most its number of fraction digits: "-12.345",
// "1.23456789E+02" (123456789 / 10^6). Only a division is done here: a multiplication by a positive power,
// inlined, could be fused by -ffp-contract=fast with an addition of the caller's into one FMA, so that the
// same text could read differently at different call sites. md_parse_f64_slow does those, out of line. Like
// md_parse_fixed_f32 this assumes IEEE division, which a TU built with -ffast-math or /fp:fast does not give.
static MD_FORCE_INLINE size_t md_parse_f64(double* out_value, md_str_t str) {
    MD_ASSERT(out_value);
    const char* s   = str.ptr;
    const char* end = str.ptr + str.len;
    const char* c   = s;
    if (!s) return 0;

    bool negative = false;
    if (c < end && (*c == '-' || *c == '+')) {
        negative = (*c == '-');
        ++c;
    }
    // The mantissa: digits, at most one '.', more digits. 'm' holds them all while there are at most 19.
    const char* mant = c;
    uint64_t m = 0;
    while (c < end && (unsigned)(*c - '0') < 10u) {
        m = m * 10 + (unsigned)(*c - '0');
        ++c;
    }
    size_t num_digits = (size_t)(c - mant);
    int64_t exp10 = 0;
    if (c < end && *c == '.') {
        const char* frac = ++c;
        while (c < end && (unsigned)(*c - '0') < 10u) {
            m = m * 10 + (unsigned)(*c - '0');
            ++c;
        }
        exp10 = -(int64_t)(c - frac);
        num_digits += (size_t)(c - frac);
    }
    const char* mant_end = c;

    // The exponent; an 'e' without digits after it is not part of the number. Past 100000 it is 0 or
    // infinity whatever the mantissa, so it stops growing there, but every digit is read. (Without a digit
    // in the mantissa this reads nothing that is used: the number goes to md_parse_f64_special below.)
    if (c < end && (*c | 0x20) == 'e') {
        const char* x = c + 1;
        bool exp_negative = false;
        if (x < end && (*x == '-' || *x == '+')) {
            exp_negative = (*x == '-');
            ++x;
        }
        if (x < end && (unsigned)(*x - '0') < 10u) {
            int64_t w = 0;
            for (; x < end && (unsigned)(*x - '0') < 10u; ++x) {
                if (w < 100000) w = w * 10 + (*x - '0');
            }
            exp10 += exp_negative ? -w : w;
            c = x;
        }
    }

    // num_digits - 1 < 19: 1 to 19 digits, so m holds them all. The signed conversion is one instruction
    // where an unsigned one is a branchy sequence; m < 2^63 here.
    double v;
    if (num_digits - 1 < 19 && m <= (UINT64_C(1) << 53) && -22 <= exp10 && exp10 <= 0) {
        v = (double)(int64_t)m / md_parse_pow10_exact[-exp10];
    } else if (num_digits == 0) {
        return md_parse_f64_special(out_value, str);
    } else {
        v = md_parse_f64_slow(m, exp10, num_digits, mant, mant_end);
    }
    *out_value = negative ? -v : v;
    return (size_t)(c - s);
}

// Saturates to INT64_MIN / INT64_MAX, reading every digit either way. Inline, as it has no floating
// point to keep away from fast math.
static inline size_t md_parse_i64(int64_t* out_value, md_str_t str) {
    MD_ASSERT(out_value);
    if (!str.ptr) return 0;

    const char* c   = str.ptr;
    const char* end = str.ptr + str.len;

    bool negative = false;
    if (c < end && (*c == '-' || *c == '+')) {
        negative = (*c == '-');
        ++c;
    }

    const char* digits = c;
    uint64_t value = 0;

    // 18 digits cannot overflow, so they go in without a check
    const char* unchecked_end = (size_t)(end - c) > 18 ? c + 18 : end;
    while (c < unchecked_end && md_ascii_is_digit(*c)) {
        value = value * 10 + (unsigned)(*c - '0');
        ++c;
    }
    if (c == digits) {
        return 0;
    }

    bool overflow = false;
    for (; c < end && md_ascii_is_digit(*c); ++c) {
        const unsigned d = (unsigned)(*c - '0');
        if (value > UINT64_MAX / 10 || (value == UINT64_MAX / 10 && d > UINT64_MAX % 10)) {
            overflow = true;
        } else if (!overflow) {
            value = value * 10 + d;
        }
    }

    // The magnitude of INT64_MIN is one more than INT64_MAX holds
    const uint64_t limit = negative ? (UINT64_C(1) << 63) : (uint64_t)INT64_MAX;
    if (overflow || value > limit) {
        *out_value = negative ? INT64_MIN : INT64_MAX;
    } else if (negative) {
        *out_value = value == (UINT64_C(1) << 63) ? INT64_MIN : -(int64_t)value;
    } else {
        *out_value = (int64_t)value;
    }
    return (size_t)(c - str.ptr);
}

static inline double md_parse_float(md_str_t str) {
    double value = 0.0;
    md_parse_f64(&value, md_str_trim_beg(str));
    return value;
}

static inline int64_t md_parse_int(md_str_t str) {
    int64_t value = 0;
    md_parse_i64(&value, md_str_trim_beg(str));
    return value;
}

static inline bool md_parse_is_int(md_str_t str) {
    const char* c   = str.ptr;
    const char* end = str.ptr + str.len;
    if (c < end && (*c == '-' || *c == '+')) ++c;
    if (c >= end) return false;
    while (c < end && md_ascii_is_digit(*c)) ++c;
    return c == end;
}

// FIXED WIDTH FIELDS
//
// md_parse_fixed_f32 reads a field of a fixed width column format whose layout the format fixes - the
// "%8.3f" coordinates of gro and pdb: right aligned in the field, leading spaces, an optional '-', at
// least one digit, '.', and exactly 'decimals' digits up to the end of the field. A field laid out that
// way of up to 8 characters is checked and converted as one 64 bit word, with no scan and no branch on
// its characters; a wider one is checked character by character and converted by md_parse_f64.
//
// A field laid out any other way - another number of decimals, an exponent, a '+', trailing spaces,
// even when it is a number - gives false with *out untouched, so the caller decides what that means:
// the field parsed again by md_parse_float (pdb), or the line read another way (gro, whose columns are
// only a convention some writers do not keep to).
//
// The value is the one (float)md_parse_float(field) gives. For a field of up to 8 characters that holds in
// a fast math build as well, where the division below may become a multiplication by an inexact
// reciprocal: the double is then off by at most an ulp or two, while a decimal of at most 7 digits
// lies at least 2^-25 / 10^6 (relative) from every float rounding boundary - and is on one exactly
// only above 2^(24 - decimals), out of reach of 7 digits. So both round to the same float.

#ifdef __cplusplus
extern "C" {
#endif

bool md_parse_fixed_f32_wide(float* out, md_str_t field, size_t decimals);

#ifdef __cplusplus
}
#endif

// The value of eight ASCII digits loaded little endian, the first the most significant. From
// fast_float (parse_eight_digits_unrolled), MIT licensed, see THIRD_PARTY_NOTICES.md.
static inline uint32_t md_parse_eight_digits(uint64_t val) {
    const uint64_t mask = 0x000000FF000000FFull;
    const uint64_t mul1 = 0x000F424000000064ull;   // 100 + (1000000 << 32)
    const uint64_t mul2 = 0x0000271000000001ull;   // 1 + (10000 << 32)
    val -= 0x3030303030303030ull;
    val = (val * 10) + (val >> 8);
    val = (((val & mask) * mul1) + (((val >> 16) & mask) * mul2)) >> 32;
    return (uint32_t)val;
}

// Inline always: a parser calls it for each column of each line, with constant widths and decimals which fold
static MD_FORCE_INLINE bool md_parse_fixed_f32(float* out, md_str_t field, size_t decimals) {
    MD_ASSERT(out);
    const size_t width = field.len;
    // A digit, the dot and the decimals at least
    if (!field.ptr || decimals == 0 || width < decimals + 2) return false;
    if (width > 8) return md_parse_fixed_f32_wide(out, field, decimals);

    // The field right aligned in a word, spaces in front, byte i the i:th character (little endian, as
    // every target). A narrower field from two loads of 4 that overlap, none of them outside the field
    // and no store to forward from.
    uint64_t w;
    if (width == 8) {
        md_memcpy(&w, field.ptr, 8);
    } else if (width >= 4) {
        uint32_t lo, hi;
        md_memcpy(&lo, field.ptr, 4);
        md_memcpy(&hi, field.ptr + width - 4, 4);
        w = ((uint64_t)hi << 32) | ((uint64_t)lo << (8 * (8 - width))) | (0x2020202020202020ull >> (8 * width));
    } else {
        w = 0x2020202020202020ull;
        for (size_t i = 0; i < width; ++i) {
            w = (w & ~(0xFFull << (8 * (8 - width + i)))) | ((uint64_t)(uint8_t)field.ptr[i] << (8 * (8 - width + i)));
        }
    }

    const unsigned dot = 7 - (unsigned)decimals;    // 1..6
    if (((w >> (8 * dot)) & 0xFF) != '.') return false;

    // The dot taken out: what is in front of it moves up a byte, and a space comes in first
    const uint64_t front = (UINT64_C(1) << (8 * dot)) - 1;
    const uint64_t back  = ~((UINT64_C(1) << (8 * (dot + 1))) - 1);
    const uint64_t r = ((w & front) << 8) | (w & back) | 0x20;

    // ASCII only, so no byte below carries into the next
    if (r & 0x8080808080808080ull) return false;
    // 0x80 in every byte that is no digit: below '0', or above '9'
    const uint64_t other = (~(r + 0x5050505050505050ull) | (r + 0x4646464646464646ull)) & 0x8080808080808080ull;
    // Those are in front of the digits, which take in the last character in front of the dot (byte
    // 'dot' now), and they are spaces but for a '-' last
    const uint64_t lead = (other >> 7) * 0xFF;
    if ((lead & (lead + 1)) != 0 || (lead >> (8 * dot)) != 0) return false;
    const uint64_t last = lead ^ (lead >> 8);
    const uint64_t sign = (r ^ 0x2020202020202020ull) & lead;
    if ((sign & ~last) != 0 || (sign != 0 && sign != (0x0D0D0D0D0D0D0D0Dull & last))) return false;     // '-' ^ ' '

    const uint64_t digits = (r & ~lead) | (0x3030303030303030ull & lead);
    static const double pow10[7] = { 1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6 };
    const double v = (double)md_parse_eight_digits(digits) / pow10[decimals];
    *out = (float)(sign ? -v : v);
    return true;
}

// LINES
// Of a string in memory. For a file, or a string read in pieces, see md_reader.h.

// Next, peek and skip agree on what a line is: the text up to a '\n' or the end, without the '\r' of a CRLF,
// and a last line counts whether or not a newline ends it. Inlined, as parsers call them for every line.
static inline bool md_parse_next_line(md_str_t* out_line, md_str_t* in_out_str) {
    MD_ASSERT(out_line);
    MD_ASSERT(in_out_str);
    if (in_out_str->len == 0) return false;

    const char* beg = in_out_str->ptr;
    const char* end = beg + in_out_str->len;
    const char* nl  = (const char*)memchr(beg, '\n', in_out_str->len);
    const char* line_end = nl ? nl     : end;
    const char* next     = nl ? nl + 1 : end;
    if (nl && line_end > beg && line_end[-1] == '\r') --line_end;

    out_line->ptr = beg;
    out_line->len = (size_t)(line_end - beg);
    in_out_str->ptr = next;
    in_out_str->len = (size_t)(end - next);
    return true;
}

static inline bool md_parse_peek_line(md_str_t* out_line, const md_str_t* in_str) {
    MD_ASSERT(in_str);
    md_str_t rest = *in_str;
    return md_parse_next_line(out_line, &rest);
}

static inline bool md_parse_skip_line(md_str_t* in_out_str) {
    MD_ASSERT(in_out_str);
    if (in_out_str->len == 0) return false;
    const char* nl   = (const char*)memchr(in_out_str->ptr, '\n', in_out_str->len);
    const char* next = nl ? nl + 1 : in_out_str->ptr + in_out_str->len;
    in_out_str->len -= (size_t)(next - in_out_str->ptr);
    in_out_str->ptr  = next;
    return true;
}

// TOKENS

// Extracts the next token delimited by whitespace, skipping any whitespace in front of it, and
// consumes the one delimiter character after it. False when only whitespace is left.
static inline bool md_parse_next_token(md_str_t* tok, md_str_t* str) {
    MD_ASSERT(tok);
    MD_ASSERT(str);
    if (md_str_empty(*str)) return false;

    const char* end = str->ptr + str->len;
    const char* c = str->ptr;
    while (c < end && md_ascii_is_whitespace(*c)) ++c;
    if (c >= end) return false;

    const char* tok_beg = c;
    while (c < end && !md_ascii_is_whitespace(*c)) ++c;

    tok->ptr = tok_beg;
    tok->len = c - tok_beg;

    str->ptr = c < end ? c + 1 : end;
    str->len = end - str->ptr;

    return true;
}

// Up to tok_cap whitespace delimited tokens
static inline size_t md_parse_next_tokens(md_str_t tok_arr[], size_t tok_cap, md_str_t* str) {
    MD_ASSERT(tok_arr);
    MD_ASSERT(str);

    size_t num_tokens = 0;
    while (num_tokens < tok_cap && md_parse_next_token(&tok_arr[num_tokens], str)) {
        num_tokens += 1;
    }
    return num_tokens;
}

// Extracts the field up to the next 'delim' (or the end) and consumes the delimiter. No whitespace is
// skipped and empty fields are returned as such: "a,,b" is "a", "" and "b". A delimiter at the very
// end does NOT give a trailing empty field - "a," is the one field "a" - as the input is used up.
static inline bool md_parse_next_token_delim(md_str_t* tok, md_str_t* str, char delim) {
    MD_ASSERT(tok);
    MD_ASSERT(str);
    if (!str->ptr || str->len == 0) return false;

    const char* beg = str->ptr;
    const char* end = str->ptr + str->len;
    const char* c = str->ptr;
    while (c != end && *c != delim) {
        ++c;
    }
    tok->ptr = beg;
    tok->len = c - beg;

    str->ptr = c != end ? c + 1 : end;
    str->len = end - str->ptr;

    return true;
}

// Up to tok_cap fields, see md_parse_next_token_delim
static inline size_t md_parse_next_tokens_delim(md_str_t tok_arr[], size_t tok_cap, md_str_t* str, char delim) {
    MD_ASSERT(tok_arr);
    MD_ASSERT(str);

    size_t num_tokens = 0;
    while (num_tokens < tok_cap && md_parse_next_token_delim(&tok_arr[num_tokens], str, delim)) {
        num_tokens += 1;
    }
    return num_tokens;
}

// NUMBERS FROM TOKENS
// The next whitespace delimited token (md_parse_next_token), read as an integer or a float. False, when there
// is no token or it is not a number of that kind; the token is consumed either way.
#ifdef __cplusplus
extern "C" {
#endif

bool md_parse_next_i32(int32_t* val, md_str_t* in_out_str);
bool md_parse_next_i64(int64_t* val, md_str_t* in_out_str);
bool md_parse_next_f32(float*   val, md_str_t* in_out_str);
bool md_parse_next_f64(double*  val, md_str_t* in_out_str);

#ifdef __cplusplus
}
#endif
