#pragma once

#include <core/md_name.h>
#include <core/md_str.h>

// STRING SOURCE: many strings to read by index, however they are kept: as an array of md_str_t, as names in place, or
// shared, as atoms share the names of their types. For a function which reads a string of every atom or residue: it is
// written once, and no caller builds an array of md_str_t for it.
//
//   md_str_t buf[64];
//   for (size_t i = 0; i < src.count; i += 64) {
//       const size_t n = md_str_source_extract(buf, src, i, 64);
//       ... buf[0, n[
//   }
//
// A buffer gets the md_str_t alone. The characters stay where the source has them, which is how long the strings are
// valid. So a source cannot give text which it would have to make up first: that is for an array of md_str_t.
//
// A source of text packed in memory, such as names, says so by its stride. Then the bytes of many strings can be taken at
// a time from where they are:
//
//   if (src.stride) hash = md_hash64((const char*)src.data + beg * src.stride, count * src.stride, 0);
//   else            ... extract them, which works for any source

#ifdef __cplusplus
extern "C" {
#endif

typedef struct md_str_source_t {
    // Writes the strings [beg, beg + count[ of src to out. All that a kind of source has to provide, for one of one's own.
    // It is only called within the count of the source and never for none, and from several threads at once.
    void (*extract)(md_str_t out[], const struct md_str_source_t* src, size_t beg, size_t count);
    const void* data;
    size_t      count;

    // Set where data is the text itself, packed: stride bytes for each string, with zeros after a shorter one, so that the
    // same bytes are the same string. 0 for any other source, whose data only extract can read.
    size_t      stride;
} md_str_source_t;

// The strings [beg, beg + count[ of src. Returns how many of them it has: those past its last are empty
static inline size_t md_str_source_extract(md_str_t out[], md_str_source_t src, size_t beg, size_t count) {
    const size_t num = beg < src.count ? MD_MIN(count, src.count - beg) : 0;
    MD_ASSERT(out || count == 0);
    if (num > 0) src.extract(out, &src, beg, num);
    if (num < count) md_memset(out + num, 0, (count - num) * sizeof(md_str_t));
    return num;
}

// One string, empty past the last
static inline md_str_t md_str_source_get(md_str_source_t src, size_t i) {
    md_str_t str;
    md_str_source_extract(&str, src, i, 1);
    return str;
}

// Of an array, which it reads in place. NULL is a source of nothing
md_str_source_t md_str_source(const md_str_t* strs, size_t count);

// Of packed text, stride bytes for each string and zeros after a shorter one: an array of names of any size
md_str_source_t md_str_source_packed(const void* text, size_t count, size_t stride);

static inline md_str_source_t md_name8_source(const md_name8_t* names, size_t count) {
    return md_str_source_packed(names, count, sizeof(md_name8_t));
}

#ifdef __cplusplus
}
#endif
