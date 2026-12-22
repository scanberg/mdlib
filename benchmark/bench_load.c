// md_benchmark load: how a structure file loads over threads.
//
//   md_benchmark load [--threads a,b,c] [--str | --mmap | --mmap-prefetch] [--reuse-memory] [--phases] [file ...]
//
//   --str            the file read into memory first and loaded from the string: the parse alone, not the reads
//   --reuse-memory   every load into the same memory, reset between loads, so that only the first has pages to fault
//                    in: against a run without it, what the page faults of a load cost
//   --phases         the loader's own account of where the time of the best load of each count went (its debug line)
//   --mmap           the file mapped into memory and loaded from the mapping as a string: no copy out of the OS's cache,
//                    a page fault for every page instead (the mapping and unmapping are timed with the load)
//   --mmap-prefetch  the same, the OS asked to bring the pages in first (PrefetchVirtualMemory on Windows, MAP_POPULATE
//                    elsewhere)
//
// Any structure file mdlib reads (md_io.h); from a string or a mapping gro, pdb, cif, xyz and LAMMPS data. A format whose
// loader does not use the threads takes as long for every count. Each line is a thread count: the best and median wall
// time of a load, the speedup over the first count, the bytes of the file per second and the page faults of the best
// load. The system each count loads is summarized by a hash of its atoms, residues, bonds and types, which every count
// must agree on.

#include "bench.h"

#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_file.h>
#include <core/md_log.h>
#include <core/md_os.h>
#include <md_gro.h>
#include <md_io.h>
#include <md_lammps.h>
#include <md_mmcif.h>
#include <md_pdb.h>
#include <md_system.h>
#include <md_xyz.h>

#include <stdio.h>
#include <string.h>

#if MD_PLATFORM_WINDOWS
#   ifndef WIN32_LEAN_AND_MEAN
#       define WIN32_LEAN_AND_MEAN
#   endif
#   include <windows.h>
#else
#   include <sys/mman.h>
#   include <sys/stat.h>
#   include <fcntl.h>
#   include <unistd.h>
#endif

static uint64_t system_hash(const md_system_t* sys, const md_system_state_t* st) {
    uint64_t h = BENCH_HASH;
    const size_t na = sys->atom.count, nr = sys->residue.count;
    h = bench_hash(h, &na, sizeof(na));
    h = bench_hash(h, st->xyz, na * sizeof(md_float3_t));
    h = bench_hash(h, sys->atom.type_idx, na * sizeof(md_particle_type_idx_t));
    for (size_t t = 0; t < sys->atom.type.count; ++t) {
        const md_str_t name = md_particle_type_name(&sys->atom.type, t);
        h = bench_hash(h, name.ptr, name.len);
        h = bench_hash(h, &sys->atom.type.z[t], sizeof(sys->atom.type.z[t]));
    }
    if (nr) h = bench_hash(h, sys->residue.atom_offset, (nr + 1) * sizeof(uint32_t));
    h = bench_hash(h, sys->residue.seq_id, nr * sizeof(md_sequence_id_t));
    // The pairs of the bonds, of either form (md_bond_data_t, COMPACT)
    {
        enum { CHUNK = 4096 };
        md_atom_pair_t pairs[CHUNK];
        for (size_t i = 0; i < sys->bond.count; i += CHUNK) {
            const size_t n = sys->bond.count - i < CHUNK ? sys->bond.count - i : CHUNK;
            md_bond_get(pairs, NULL, &sys->bond, i, i + n);
            h = bench_hash(h, pairs, n * sizeof(md_atom_pair_t));
        }
    }
    if (sys->instance.count) h = bench_hash(h, sys->instance.res_offset, (sys->instance.count + 1) * sizeof(uint32_t));
    return h;
}

// A file mapped read only, as a string
typedef struct mapped_file_t {
    md_str_t text;
#if MD_PLATFORM_WINDOWS
    HANDLE file, mapping;
#else
    int fd;
#endif
} mapped_file_t;

#if MD_PLATFORM_WINDOWS
typedef struct bench_memory_range_t { void* addr; size_t bytes; } bench_memory_range_t;
typedef BOOL (WINAPI *prefetch_fn)(HANDLE, ULONG_PTR, bench_memory_range_t*, ULONG);
#endif

static bool map_file(mapped_file_t* m, const char* path, bool prefetch) {
    md_memset(m, 0, sizeof(*m));
#if MD_PLATFORM_WINDOWS
    wchar_t wpath[1024];
    if (!MultiByteToWideChar(CP_UTF8, 0, path, -1, wpath, (int)MD_COUNTOF(wpath))) return false;
    m->file = CreateFileW(wpath, GENERIC_READ, FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE, NULL, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, NULL);
    if (m->file == INVALID_HANDLE_VALUE) return false;
    LARGE_INTEGER size;
    if (!GetFileSizeEx(m->file, &size) || size.QuadPart == 0) { CloseHandle(m->file); return false; }
    m->mapping = CreateFileMappingW(m->file, NULL, PAGE_READONLY, 0, 0, NULL);
    if (!m->mapping) { CloseHandle(m->file); return false; }
    void* view = MapViewOfFile(m->mapping, FILE_MAP_READ, 0, 0, 0);
    if (!view) { CloseHandle(m->mapping); CloseHandle(m->file); return false; }
    m->text = (md_str_t){ (const char*)view, (size_t)size.QuadPart };
    if (prefetch) {
        // Windows 8 and later; looked up so that the benchmark builds against any SDK
        static prefetch_fn fn = NULL;
        if (!fn) fn = (prefetch_fn)(void*)GetProcAddress(GetModuleHandleW(L"kernel32.dll"), "PrefetchVirtualMemory");
        bench_memory_range_t range = { view, (size_t)size.QuadPart };
        if (fn) fn(GetCurrentProcess(), 1, &range, 0);
    }
    return true;
#else
    m->fd = open(path, O_RDONLY);
    if (m->fd < 0) return false;
    struct stat st;
    if (fstat(m->fd, &st) != 0 || st.st_size == 0) { close(m->fd); return false; }
    int flags = MAP_PRIVATE;
#   ifdef MAP_POPULATE
    if (prefetch) flags |= MAP_POPULATE;
#   endif
    void* view = mmap(NULL, (size_t)st.st_size, PROT_READ, flags, m->fd, 0);
    if (view == MAP_FAILED) { close(m->fd); return false; }
#   ifndef MAP_POPULATE
    if (prefetch) madvise(view, (size_t)st.st_size, MADV_WILLNEED);
#   endif
    m->text = (md_str_t){ (const char*)view, (size_t)st.st_size };
    return true;
#endif
}

static void unmap_file(mapped_file_t* m) {
#if MD_PLATFORM_WINDOWS
    UnmapViewOfFile(m->text.ptr);
    CloseHandle(m->mapping);
    CloseHandle(m->file);
#else
    munmap((void*)m->text.ptr, m->text.len);
    close(m->fd);
#endif
    md_memset(m, 0, sizeof(*m));
}

typedef bool (*from_str_fn)(md_system_t* sys, md_system_state_t* state, md_str_t str, const md_load_desc_t* desc);

static from_str_fn from_str_of(md_str_t path) {
    switch (md_io_format_from_file(path)) {
    case MD_IO_FORMAT_GRO:         return md_gro_system_init_from_str;
    case MD_IO_FORMAT_PDB:         return md_pdb_system_init_from_str;
    case MD_IO_FORMAT_MMCIF:       return md_mmcif_system_init_from_str;
    case MD_IO_FORMAT_LAMMPS_DATA: return md_lammps_system_init_from_str;
    case MD_IO_FORMAT_XYZ:
    case MD_IO_FORMAT_XMOL:
    case MD_IO_FORMAT_ARC:         return md_xyz_system_init_from_str;
    default:                       return NULL;
    }
}

// The loader's debug line of the load it is made in (--phases): "PDB: ...", "GRO: ..."
static char phases_line[1024];

static void keep_phases(struct md_logger_o* inst, md_log_type_t type, const char* msg) {
    (void)inst;
    if (type == MD_LOG_TYPE_DEBUG && (strstr(msg, "PDB: ") == msg || strstr(msg, "GRO: ") == msg)) {
        snprintf(phases_line, sizeof(phases_line), "%s", msg);
        char* at = strstr(phases_line, " [");       // without the source location the log appends
        if (at) *at = '\0';
    }
}

typedef enum { FROM_FILE, FROM_STR, FROM_MAPPING, FROM_MAPPING_PREFETCHED } source_t;

static const char* source_name[] = {
    "from the file", "from a string (the parse, not the reads)", "from a mapping of the file", "from a mapping of the file, prefetched"
};

static void run_file(bench_t* b, const bench_file_t* f, const int counts[], int num_counts, source_t source, bool reuse, bool phases) {
    md_file_info_t info = {0};
    if (!md_file_info_extract_from_path(f->path, &info)) {
        bench_error(b, "%s: could not be read", f->name);
        return;
    }
    const from_str_fn from_str = from_str_of(f->path);
    if (source != FROM_FILE && !from_str) {
        bench_error(b, "%s: this format does not load from memory", f->name);
        return;
    }
    md_str_t text = {0};
    if (source == FROM_STR) text = md_load_textfile(f->path, md_get_heap_allocator());
    const double mb = (double)info.size / (1024.0 * 1024.0);

    printf("%s (%.1f MB)\n", f->name, mb);
    printf("  threads      best    median   speedup      MB/s    faults   system\n");
    double base = 0;
    uint64_t first_hash = 0;
    for (int c = 0; c < num_counts; ++c) {
        const md_executor_t* ex = bench_executor(b, counts[c]);
        bench_times_t times = {0};
        uint64_t hash = 0, best_faults = 0;
        size_t num_atoms = 0;
        char best_line[1024] = "";
        bool ok = true;
        md_allocator_i* shared = reuse ? md_vm_arena_create(MD_GIGABYTES(64)) : NULL;
        // One untimed load first: the page cache and the allocators as a load after another finds them
        for (int r = -1; r < b->reps && ok; ++r) {
            md_allocator_i* alloc = shared ? shared : md_vm_arena_create(MD_GIGABYTES(64));
            if (shared) md_vm_arena_reset(shared);
            md_system_t sys = { .alloc = alloc };
            md_system_state_t st = { .alloc = alloc };
            phases_line[0] = '\0';
            const uint64_t f0 = bench_page_faults();
            const md_tick_t t0 = md_tick_now();
            if (source >= FROM_MAPPING) {
                // The mapping is part of what is timed: made, read from and unmade by every load
                mapped_file_t m;
                ok = map_file(&m, f->path.ptr, source == FROM_MAPPING_PREFETCHED);
                if (ok) {
                    ok = from_str(&sys, &st, m.text, &(md_load_desc_t){ .executor = ex });
                    unmap_file(&m);
                }
            } else if (source == FROM_STR) {
                ok = from_str(&sys, &st, text, &(md_load_desc_t){ .executor = ex });
            } else {
                ok = bench_load_system(&sys, &st, f->path, ex);
            }
            const double ms = bench_ms_since(t0);
            const uint64_t f1 = bench_page_faults();
            if (ok && r < 0) {
                hash = system_hash(&sys, &st);
                num_atoms = sys.atom.count;
            } else if (ok) {
                bench_add(b, &times, ms);
                if (ms == bench_best(&times)) {
                    best_faults = f1 - f0;
                    md_memcpy(best_line, phases_line, sizeof(best_line));
                }
            }
            if (!shared) md_vm_arena_destroy(alloc);
        }
        if (shared) md_vm_arena_destroy(shared);
        if (!ok) {
            bench_error(b, "%s: failed to load with %d threads", f->name, counts[c]);
            break;
        }
        const double best = bench_best(&times);
        if (c == 0) {
            base = best;
            first_hash = hash;
        }
        printf("  %7d %9.1f %9.1f %8.2fx %9.0f %9llu   %zu atoms %016llx\n", counts[c], best, bench_median(&times), base / best, mb / (best * 1e-3),
            (unsigned long long)best_faults, num_atoms, (unsigned long long)hash);
        if (hash != first_hash) bench_error(b, "%s: %d threads load another system than %d", f->name, counts[c], counts[0]);
        if (phases && best_line[0]) printf("            %s\n", best_line);
    }
    printf("\n");
    if (text.ptr) md_free_str(md_get_heap_allocator(), text);
}

void bench_load(bench_t* b) {
    static const char* defaults[] = {
        "centered.gro", "inside-md-pullout.gro", "dppc64.pdb", "tubulin-A-B.pdb", "8g7u.cif", "40-40-2-ddba-dyna.xmol", "Water_Ethane_Cubic_Init.data",
    };
    int counts[BENCH_MAX_THREADS];
    const int num_counts = bench_opt_threads(b, counts);
    const bool str      = bench_opt_flag(b, "--str",           "load from a string: the parse, not the reads");
    const bool map      = bench_opt_flag(b, "--mmap",          "load from a mapping of the file");
    const bool prefetch = bench_opt_flag(b, "--mmap-prefetch", "the same, its pages asked for first");
    const bool reuse    = bench_opt_flag(b, "--reuse-memory",  "every load into the same memory");
    const bool phases   = bench_opt_flag(b, "--phases",        "the loader's account of its best load");
    bench_opt_files(b, "", defaults, MD_COUNTOF(defaults));
    if (str + map + prefetch > 1) bench_error(b, "--str, --mmap and --mmap-prefetch: one of them");
    if (!bench_begin(b)) return;

    static const md_logger_i phases_logger = { NULL, keep_phases };
    if (phases) md_log_register(&phases_logger);

    const source_t source = str ? FROM_STR : map ? FROM_MAPPING : prefetch ? FROM_MAPPING_PREFETCHED : FROM_FILE;
    printf("%d timed loads per count | %s | %s\n\n", b->reps, source_name[source], reuse ? "into the same memory (faulted in once)" : "into fresh memory each load");
    for (int f = 0; f < b->num_files; ++f) {
        if (bench_want(b, b->files[f].name)) run_file(b, &b->files[f], counts, num_counts, source, reuse, phases);
    }
    if (phases) md_log_unregister(&phases_logger);
}
