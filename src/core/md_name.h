#pragma once

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#include <core/md_common.h>
#include <core/md_str.h>

// A short name or identifier kept in place rather than behind a pointer: an atom or residue name, a chain id. Up to 8
// characters, the bytes after them zero. With all 8 used there is no terminator, so it is read by its length
// (md_name8_len, md_name8_str) and never as a C string. Its length is where its first zero byte is, found in one 64-bit
// word, and two are equal when their bytes are: it is a 64-bit key (md_name8_key).
typedef struct md_name8_t {
    char buf[8];
#ifdef __cplusplus
    inline operator md_str_t() const;
#endif
} md_name8_t;

// The same for the longer names of a force field's types ('opls_135', 'CG2R61', 'SQ4p'): up to 16 characters
typedef struct md_name16_t {
    char buf[16];
#ifdef __cplusplus
    inline operator md_str_t() const;
#endif
} md_name16_t;

// macro concatenate trick to assert that the input is a valid compile time C-string
#define MD_NAME8(cstr) {cstr""}

// The index of the first zero byte of a little endian word, 8 when it has none. The borrow of a subtraction only runs
// upwards from a zero byte, so the lowest flagged byte is the first zero byte.
static inline size_t md_word_zero_byte(uint64_t v) {
    const uint64_t z = (v - 0x0101010101010101ull) & ~v & 0x8080808080808080ull;
    return z ? (size_t)(md_ctz64(z) >> 3) : 8;
}

static inline uint64_t md_name8_key(md_name8_t name) {
    uint64_t v;
    md_memcpy(&v, name.buf, sizeof(v));
    return v;
}

static inline size_t md_name8_len(const md_name8_t* name) {
    return md_word_zero_byte(md_name8_key(*name));
}

static inline size_t md_name16_len(const md_name16_t* name) {
    uint64_t v[2];
    md_memcpy(v, name->buf, sizeof(v));
    const size_t n = md_word_zero_byte(v[0]);
    return n < 8 ? n : 8 + md_word_zero_byte(v[1]);
}

// A view of the name: valid while the name is where it is
static inline md_str_t md_name8_str(const md_name8_t* name) {
    md_str_t s = {name->buf, md_name8_len(name)};
    return s;
}

static inline md_str_t md_name16_str(const md_name16_t* name) {
    md_str_t s = {name->buf, md_name16_len(name)};
    return s;
}

#define MD_NAME8_STR(name) md_name8_str(&(name))

static inline bool md_name8_eq(md_name8_t a, md_name8_t b) {
    return md_name8_key(a) == md_name8_key(b);
}

static inline bool md_name8_empty(md_name8_t name) {
    return md_name8_key(name) == 0;
}

// The first 8 characters of str
static inline md_name8_t md_name8_make(md_str_t str) {
    md_name8_t name = {0};
    if (str.ptr) {
        md_memcpy(name.buf, str.ptr, MD_MIN(str.len, sizeof(name.buf)));
    }
    return name;
}

// The first 16 characters of str
static inline md_name16_t md_name16_make(md_str_t str) {
    md_name16_t name = {0};
    if (str.ptr) {
        md_memcpy(name.buf, str.ptr, MD_MIN(str.len, sizeof(name.buf)));
    }
    return name;
}

#ifdef __cplusplus
inline md_name8_t::operator md_str_t() const { return md_name8_str(this); }
inline md_name16_t::operator md_str_t() const { return md_name16_str(this); }
inline bool operator==(const md_name8_t& a, const md_name8_t& b) { return md_name8_eq(a, b); }
inline bool operator!=(const md_name8_t& a, const md_name8_t& b) { return !md_name8_eq(a, b); }
#endif
