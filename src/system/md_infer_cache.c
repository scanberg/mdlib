#include "md_infer.h"
#include "md_system.h"
#include "md_system_fields.h"
#include "md_attributes.h"

#include <core/md_file.h>
#include <core/md_hash.h>
#include <core/md_log.h>
#include <core/md_array.h>
#include <core/md_allocator.h>
#include <core/md_str.h>

#include <md_infer_source_hash.h>   // MD_INFER_SOURCE_HASH: of the sources of system and core (cmake/HashSources.cmake)

#include <stdio.h>      // rename, remove
#include <string.h>

// ### A CACHE OF WHAT IS INFERRED ###
//
// What md_system_infer_run writes (DERIVED, md_system_fields.h) is a function of the core of the system, the coordinates
// inferred from, the formal charges the data gives and the code: the key is a hash of all of them, the code's taken when
// it is built (MD_INFER_SOURCE_HASH). A cache of another key is not read; one of the key is what inference would write.
//
// The file: a header, the derived structs whole (their counts and scalars; their arrays' pointers are overwritten), then
// every derived array (bytes, then the bytes) and every array of strings (count, then each string's length and bytes),
// in the order of the lists. Written to a temporary file renamed over the cache: never half of one.

#define CACHE_MAGIC   0x4352464e49444d00ull   // "\0MDINFRC"
#define CACHE_FORMAT  1u

typedef struct cache_header_t {
    uint64_t magic;
    uint32_t format;
    uint32_t pointer_size;
    uint64_t key;
    uint64_t system_size;           // sizeof(md_system_t): of the structs written whole
    uint64_t molecule_versioned;    // whether the molecules' topology_version was the system's (structures known)
    uint64_t reserved[3];
} cache_header_t;

static uint64_t hash_bytes(uint64_t h, const void* ptr, size_t len) {
    return md_hash64_combine(h, len ? md_hash64(ptr, len, len) : 0x5bd1e995ull);
}

uint64_t md_system_infer_cache_key(const md_system_infer_work_t* work) {
    MD_ASSERT(work);
    const md_system_t* sys = &work->sys;
    uint64_t h = md_hash64_combine(MD_INFER_SOURCE_HASH, CACHE_FORMAT);
    h = md_hash64_combine(h, sizeof(md_system_t));
    h = md_hash64_combine(h, sys->atom.count);
    h = md_hash64_combine(h, sys->residue.count);
    h = md_hash64_combine(h, sys->instance.count);
    h = md_hash64_combine(h, sys->atom.type.count);

    // The core, every array and string
#define HASH_ARRAY(f) h = hash_bytes(h, sys->f, md_array_size(sys->f) * sizeof(*sys->f));
#define HASH_STRINGS(f) { const size_t n_ = md_array_size(sys->f); h = md_hash64_combine(h, n_); \
        for (size_t i_ = 0; i_ < n_; ++i_) h = hash_bytes(h, sys->f[i_].ptr, sys->f[i_].len); }
    MD_SYSTEM_CORE_ARRAYS(HASH_ARRAY)
    MD_SYSTEM_CORE_STRINGS(HASH_STRINGS)
#undef HASH_ARRAY
#undef HASH_STRINGS

    // The coordinates and the cell inferred from
    const md_system_state_t* s = &sys->reference;
    h = md_hash64_combine(h, s->num_atoms);
    h = hash_bytes(h, s->xyz, s->xyz ? s->num_atoms * sizeof(*s->xyz) : 0);
    h = hash_bytes(h, &s->unitcell, sizeof(s->unitcell));

    // The formal charges the data gives (md_system_infer_prepare)
    const md_attribute_t* q = md_attributes_find(&sys->attributes, MD_STR_LIT("atom/formal_charge"));
    if (q) {
        const size_t n = md_attribute_slice_count(q, md_attribute_slice_all());
        const float* values = (const float*)md_attribute_view(q, MD_ATTRIBUTE_TYPE_F32, 1, 1);
        h = hash_bytes(h, values, values ? n * sizeof(float) : 0);
    }
    return h ? h : 1;
}

// ### WRITING ###

static bool put(md_file_t f, const void* ptr, size_t len) {
    const char* p = (const char*)ptr;
    while (len) {
        const size_t n = md_file_write(f, p, len);
        if (n == 0) return false;
        p += n;
        len -= n;
    }
    return true;
}

static bool put_u64(md_file_t f, uint64_t v) { return put(f, &v, sizeof(v)); }

bool md_system_infer_cache_write(const md_system_infer_work_t* work, uint64_t key, md_str_t path) {
    MD_ASSERT(work);
    const md_system_t* sys = &work->sys;
    char tmp[4096];
    if (path.len + 8 >= sizeof(tmp)) return false;
    snprintf(tmp, sizeof(tmp), "%.*s.tmp", (int)path.len, path.ptr);
    char dst[4096];
    snprintf(dst, sizeof(dst), "%.*s", (int)path.len, path.ptr);

    md_file_t f = {0};
    if (!md_file_open(&f, md_str_from_cstr(tmp), MD_FILE_WRITE | MD_FILE_CREATE | MD_FILE_TRUNCATE | MD_FILE_SEQUENTIAL)) {
        MD_LOG_DEBUG("The inference cache could not be written: '%s'", tmp);
        return false;
    }
    cache_header_t hdr = {
        .magic = CACHE_MAGIC, .format = CACHE_FORMAT, .pointer_size = (uint32_t)sizeof(void*), .key = key,
        .system_size = sizeof(md_system_t),
        .molecule_versioned = sys->molecule.topology_version != 0 && sys->molecule.topology_version == sys->topology_version,
    };
    bool ok = put(f, &hdr, sizeof(hdr));

#define PUT_STRUCT(f_) ok = ok && put_u64(f, sizeof(sys->f_)) && put(f, &sys->f_, sizeof(sys->f_));
#define PUT_ARRAY(f_) { const size_t n_ = md_array_size(sys->f_) * sizeof(*sys->f_); ok = ok && put_u64(f, n_) && put(f, sys->f_, n_); }
#define PUT_STRINGS(f_) { const size_t n_ = md_array_size(sys->f_); ok = ok && put_u64(f, n_); \
        for (size_t i_ = 0; ok && i_ < n_; ++i_) ok = put_u64(f, sys->f_[i_].len) && put(f, sys->f_[i_].ptr, sys->f_[i_].len); }
    MD_SYSTEM_DERIVED_STRUCTS(PUT_STRUCT)
    MD_SYSTEM_DERIVED_ARRAYS(PUT_ARRAY)
    MD_SYSTEM_DERIVED_STRINGS(PUT_STRINGS)
#undef PUT_STRUCT
#undef PUT_ARRAY
#undef PUT_STRINGS
    ok = ok && put_u64(f, CACHE_MAGIC);

    md_file_close(&f);
    if (!ok || rename(tmp, dst) != 0) {
        remove(tmp);
        MD_LOG_DEBUG("The inference cache could not be written: '%s'", dst);
        return false;
    }
    return true;
}

// ### READING ###

static bool get(md_file_t f, void* ptr, size_t len) {
    char* p = (char*)ptr;
    while (len) {
        const size_t n = md_file_read(f, p, len);
        if (n == 0) return false;
        p += n;
        len -= n;
    }
    return true;
}

static bool get_u64(md_file_t f, uint64_t* v) { return get(f, v, sizeof(*v)); }

bool md_system_infer_cache_read(md_system_infer_work_t* work, uint64_t key, md_str_t path) {
    MD_ASSERT(work);
    md_system_t* sys = &work->sys;
    md_file_t f = {0};
    if (!md_file_open(&f, path, MD_FILE_READ | MD_FILE_SEQUENTIAL)) return false;
    const md_file_offset_t size = md_file_size(f);

    cache_header_t hdr = {0};
    if (!get(f, &hdr, sizeof(hdr)) || hdr.magic != CACHE_MAGIC || hdr.format != CACHE_FORMAT || hdr.pointer_size != sizeof(void*) ||
        hdr.key != key || hdr.system_size != sizeof(md_system_t)) {
        md_file_close(&f);
        return false;
    }

    // Into the work's derived arena, empty but for the reference (md_system_infer_prepare)
    md_allocator_i* dalloc = md_system_derived_alloc(sys);
    bool ok = true;
    uint64_t n = 0;
    // Each length no more than what is left of the file: a cache cut short is no allocation of garbage
#define FITS(len_) ((md_file_offset_t)(len_) <= size - md_file_tell(f))
#define GET_STRUCT(f_) ok = ok && get_u64(f, &n) && n == sizeof(sys->f_) && get(f, &sys->f_, sizeof(sys->f_));
    MD_SYSTEM_DERIVED_STRUCTS(GET_STRUCT)
#undef GET_STRUCT
    // The structs' arrays are the file's pointers until read: none of them is freed or read before
#define NULL_ARRAY(f_) sys->f_ = NULL;
#define NULL_STRINGS(f_) sys->f_ = NULL;
    MD_SYSTEM_DERIVED_ARRAYS(NULL_ARRAY)
    MD_SYSTEM_DERIVED_STRINGS(NULL_STRINGS)
#undef NULL_ARRAY
#undef NULL_STRINGS
#define GET_ARRAY(f_) if (ok) { \
        ok = get_u64(f, &n) && n % sizeof(*sys->f_) == 0 && FITS(n); \
        if (ok && n) { md_array_resize(sys->f_, n / sizeof(*sys->f_), dalloc); ok = get(f, sys->f_, n); } }
#define GET_STRINGS(f_) if (ok) { \
        ok = get_u64(f, &n) && FITS(n * sizeof(uint64_t)); \
        if (ok && n) { md_array_resize(sys->f_, n, dalloc); md_memset(sys->f_, 0, n * sizeof(*sys->f_)); } \
        for (size_t i_ = 0; ok && i_ < n; ++i_) { uint64_t len_ = 0; ok = get_u64(f, &len_) && FITS(len_); \
            if (ok && len_) { char* s_ = (char*)md_alloc(dalloc, len_ + 1); ok = get(f, s_, len_); s_[len_] = '\0'; sys->f_[i_] = (md_str_t){s_, len_}; } } }
    MD_SYSTEM_DERIVED_ARRAYS(GET_ARRAY)
    MD_SYSTEM_DERIVED_STRINGS(GET_STRINGS)
#undef GET_ARRAY
#undef GET_STRINGS
#undef FITS
    uint64_t tail = 0;
    ok = ok && get_u64(f, &tail) && tail == CACHE_MAGIC;
    md_file_close(&f);

    if (!ok) {
        // What was read freed with the arena: inferred instead
        MD_LOG_DEBUG("The inference cache is not whole: '%.*s'", (int)path.len, path.ptr);
        // The reference is of the arena too: kept over it, as md_system_infer_prepare made it
        md_system_state_t ref = {0};
        ref.alloc = md_get_heap_allocator();
        md_system_state_copy(&ref, &sys->reference);
        md_system_derived_free(sys);
        sys->reference.alloc = md_system_derived_alloc(sys);
        md_system_state_copy(&sys->reference, &ref);
        md_system_state_free(&ref);
        return false;
    }
    // Of this system's version, as md_system_infer_run would have it
    md_system_topology_changed(sys);
    sys->molecule.topology_version = hdr.molecule_versioned ? sys->topology_version : 0;
    return true;
}
