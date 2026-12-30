#include <core/md_str_source.h>

static void extract_strs(md_str_t out[], const md_str_source_t* src, size_t beg, size_t count) {
    md_memcpy(out, (const md_str_t*)src->data + beg, count * sizeof(md_str_t));
}

static void extract_packed(md_str_t out[], const md_str_source_t* src, size_t beg, size_t count) {
    const char* text = (const char*)src->data + beg * src->stride;
    if (src->stride == sizeof(md_name8_t)) {
        // Its length is found in one word
        for (size_t i = 0; i < count; ++i, text += src->stride) out[i] = md_name8_str((const md_name8_t*)text);
        return;
    }
    for (size_t i = 0; i < count; ++i, text += src->stride) out[i] = md_str_from_cstrn(text, src->stride);
}

md_str_source_t md_str_source(const md_str_t* strs, size_t count) {
    md_str_source_t src = { .extract = extract_strs, .data = strs, .count = strs ? count : 0 };
    return src;
}

md_str_source_t md_str_source_packed(const void* text, size_t count, size_t stride) {
    MD_ASSERT(stride > 0);
    md_str_source_t src = { .extract = extract_packed, .data = text, .count = text ? count : 0, .stride = stride };
    return src;
}
