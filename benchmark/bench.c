#include "bench.h"
#include "bench_rev.h"      // MD_BENCH_SOURCE_REV, generated at build time by bench_version.cmake

#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_log.h>
#include <core/md_os.h>
#include <core/md_parse.h>
#include <core/md_path.h>
#include <md_io.h>
#include <md_system.h>

#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if MD_PLATFORM_WINDOWS
#   ifndef WIN32_LEAN_AND_MEAN
#       define WIN32_LEAN_AND_MEAN
#   endif
#   include <windows.h>
#   include <psapi.h>
#else
#   include <sys/resource.h>
#endif

// The threads of an executor (mdlib owns none), kept as an application's task system keeps its own. Workers sleep on a
// semaphore of their own between loops; a loop wakes them, takes pieces on the calling thread as well, and waits for
// them. Threads made and joined for every loop would be measured with it: a load runs hundreds of loops.
typedef struct bench_pool_t {
    md_executor_t     ex;
    uint32_t          num_workers;          // threads besides the calling one
    md_thread_t*      thread[BENCH_MAX_THREADS];
    md_semaphore_t    start[BENCH_MAX_THREADS];
    md_semaphore_t    done;
    volatile int32_t  quit;
    // The loop
    uint32_t          count, grain;
    md_range_fn       body;
    void*             arg;
    volatile uint64_t next;
} bench_pool_t;

typedef struct bench_worker_t {
    bench_pool_t* pool;
    uint32_t      idx;
} bench_worker_t;

typedef struct bench_state_t {
    const char*         name;               // the benchmark's
    int                 argc;
    char**              argv;
    bool*               used;               // [argc] the arguments an option has taken
    bool                help;
    bool                begun;
    int                 num_errors;
    int                 num_times;          // taken by any case or table

    // Common options
    int                 reps;               // 0: not given
    const char*         only;
    const char*         data_dir;
    md_array(const char*) cases;            // the names asked about, for a mistaken --only

    // bench_opt_files
    bool                takes_files;
    const char*         folder;
    const char* const*  defaults;
    int                 num_defaults;
    md_array(bench_file_t) files;

    // bench_opt_gpu
    bool                wants_gpu;
    const char*         device_sel;
    md_gpu_device_t     device;

    // The case being timed
    const char*         running;
    int                 run;                // -1: the untimed one
    int                 errors_before;
    bool                timed;              // bench_stop was called in this run
    md_tick_t           t0;
    double              first_ms;
    double              total_ms;
    bench_times_t       times;
    bool                heading;            // the rows' heading is printed

    bench_pool_t        pool;
    bench_worker_t      workers[BENCH_MAX_THREADS];
} bench_state_t;

// ---------------------------------------------------------------------------
// Options
// ---------------------------------------------------------------------------

void bench_error(bench_t* b, const char* fmt, ...) {
    va_list args;
    va_start(args, fmt);
    fflush(stdout);
    fprintf(stderr, "error: ");
    vfprintf(stderr, fmt, args);
    fprintf(stderr, "\n");
    va_end(args);
    b->state->num_errors += 1;
}

static void print_option(const char* name, const char* value, const char* help) {
    char buf[64];
    snprintf(buf, sizeof(buf), "%s%s%s", name, value[0] ? " " : "", value);
    printf("  %-24s %s", buf, help);
}

// The index of the option's value (or, of a flag, of itself), marked as used; 0 when it is not on the command line
static int find_option(bench_t* b, const char* name, bool has_value) {
    bench_state_t* s = b->state;
    MD_ASSERT(!s->begun);
    for (int i = 1; i < s->argc; ++i) {
        if (s->used[i] || strcmp(s->argv[i], name) != 0) continue;
        s->used[i] = true;
        if (!has_value) return i;
        if (i + 1 < s->argc && !s->used[i + 1]) {
            s->used[i + 1] = true;
            return i + 1;
        }
        bench_error(b, "%s: no value given", name);
        return 0;
    }
    return 0;
}

// The whole of str as a number
static bool parse_number(double* out, md_str_t str) {
    return !md_str_empty(str) && md_parse_f64(out, str) == str.len;
}

double bench_opt_f64(bench_t* b, const char* name, double def, const char* help) {
    if (b->state->help) {
        print_option(name, "<x>", help);
        printf(" (%g)\n", def);
        return def;
    }
    const int i = find_option(b, name, true);
    if (!i) return def;
    double v = def;
    if (!parse_number(&v, md_str_from_cstr(b->state->argv[i]))) bench_error(b, "%s %s: not a number", name, b->state->argv[i]);
    return v;
}

int bench_opt_int(bench_t* b, const char* name, int def, const char* help) {
    if (b->state->help) {
        print_option(name, "<n>", help);
        printf(" (%d)\n", def);
        return def;
    }
    const int i = find_option(b, name, true);
    if (!i) return def;
    double v = def;
    if (!parse_number(&v, md_str_from_cstr(b->state->argv[i])) || v != floor(v) || fabs(v) > INT32_MAX) {
        bench_error(b, "%s %s: not an integer", name, b->state->argv[i]);
        return def;
    }
    return (int)v;
}

const char* bench_opt_str(bench_t* b, const char* name, const char* def, const char* help) {
    if (b->state->help) {
        print_option(name, "<s>", help);
        if (def) printf(" (%s)", def);
        printf("\n");
        return def;
    }
    const int i = find_option(b, name, true);
    return i ? b->state->argv[i] : def;
}

bool bench_opt_flag(bench_t* b, const char* name, const char* help) {
    if (b->state->help) {
        print_option(name, "", help);
        printf("\n");
        return false;
    }
    return find_option(b, name, false) != 0;
}

int bench_opt_list(bench_t* b, const char* name, double* values, int num, int cap, const char* help) {
    if (b->state->help) {
        print_option(name, "<x,..>", help);
        for (int i = 0; i < num; ++i) printf("%s%g", i ? "," : " (", values[i]);
        printf("%s\n", num ? ")" : "");
        return num;
    }
    const int i = find_option(b, name, true);
    if (!i) return num;
    md_str_t rest = md_str_from_cstr(b->state->argv[i]), part;
    int n = 0;
    while (md_parse_next_token_delim(&part, &rest, ',')) {
        double v = 0.0;
        if (n == cap || !parse_number(&v, part)) {
            bench_error(b, "%s %s: %s", name, b->state->argv[i], n == cap ? "too many values" : "not numbers with commas between them");
            return num;
        }
        values[n++] = v;
    }
    return n;
}

int bench_opt_threads(bench_t* b, int counts[BENCH_MAX_THREADS]) {
    double v[BENCH_MAX_THREADS];
    int n = 0;
    for (int c = 1; c < b->num_cores && c < BENCH_MAX_THREADS; c *= 2) v[n++] = c;
    v[n++] = MD_MIN(b->num_cores, BENCH_MAX_THREADS);
    n = bench_opt_list(b, "--threads", v, n, BENCH_MAX_THREADS, "thread counts to run with");
    for (int i = 0; i < n; ++i) {
        counts[i] = (int)v[i];
        if (v[i] != counts[i] || counts[i] < 1 || counts[i] > BENCH_MAX_THREADS) {
            bench_error(b, "--threads %g: 1 to %d", v[i], BENCH_MAX_THREADS);
            return 0;
        }
    }
    return n;
}

void bench_opt_files(bench_t* b, const char* folder, const char* const* defaults, int num) {
    b->state->takes_files  = true;
    b->state->folder       = folder;
    b->state->defaults     = defaults;
    b->state->num_defaults = num;
}

void bench_opt_gpu(bench_t* b) {
    b->state->wants_gpu  = true;
    b->state->device_sel = bench_opt_str(b, "--device", NULL, "GPU: an index of 'md_benchmark devices', or a part of its name");
}

// ---------------------------------------------------------------------------
// The beginning and the end
// ---------------------------------------------------------------------------

static void log_errors_only(struct md_logger_o* inst, md_log_type_t type, const char* msg) {
    (void)inst;
    if (type == MD_LOG_TYPE_ERROR) fprintf(stderr, "%s\n", msg);
}
static const md_logger_i quiet_logger = { NULL, log_errors_only };

md_str_t bench_data(bench_t* b, const char* name) {
    return md_alloc_printf(b->arena, "%s/%s", b->state->data_dir, name);
}

static bool is_file(md_str_t path) {
    return md_path_is_valid(path) && !md_path_is_directory(path);
}

static void add_file(bench_t* b, const char* name, bool given) {
    bench_state_t* s = b->state;
    md_str_t path = md_alloc_printf(b->arena, "%s", name);
    if (!is_file(path)) path = bench_data(b, name);
    if (!is_file(path)) path = md_alloc_printf(b->arena, "%s/%s%s", s->data_dir, s->folder, name);
    const char* why = NULL;
    if (!is_file(path)) {
        why = "not found, nor in the data directory";
    } else {
        const md_io_format_t format = md_io_format_from_file(path);
        if (format != MD_IO_FORMAT_UNKNOWN && !md_io_format_available(format)) why = "needs a build with MD_ENABLE_HDF5=ON";
    }
    if (!why) {
        const bench_file_t f = { name, path };
        md_array_push(s->files, f, b->arena);
    } else if (given) {
        bench_error(b, "%s: %s", name, why);
    } else {
        printf("(%s: %s; skipped)\n", name, why);
    }
}

static void print_header(bench_t* b) {
    const bench_state_t* s = b->state;
    printf("md_benchmark %s, mdlib %s\n", s->name, MD_BENCH_SOURCE_REV);
    printf("%s | CPU %d logical cores", MD_RELEASE ? "release" : "DEBUG (these times mean nothing)", b->num_cores);
    if (s->wants_gpu) {
        md_gpu_device_info_t info = {0};
#if MD_ENABLE_GPU
        if (s->device) md_gpu_device_info(s->device, &info);
        else snprintf(info.name, sizeof(info.name), "none (%s)", md_gpu_last_error() ? md_gpu_last_error() : "no adapter");
#else
        snprintf(info.name, sizeof(info.name), "none (MD_ENABLE_GPU=OFF)");
#endif
        printf(" | GPU %s", info.name);
        if (s->device) printf("%s, driver %s%s", info.is_discrete ? "" : " (integrated)", info.driver,
                              info.type == MD_GPU_DEVICE_TYPE_CPU ? " -- A CPU EMULATION: correctness only, these times mean nothing" : "");
    }
    printf("\n");
}

bool bench_begin(bench_t* b) {
    bench_state_t* s = b->state;
    s->reps     = bench_opt_int (b, "--reps",    0, "timed runs; 0: 5 of a table, else as many as take 0.2 s");
    s->only     = bench_opt_str (b, "--only",    NULL, "the cases whose name contains one of these (a,b,..)");
    s->data_dir = bench_opt_str (b, "--data",    MD_BENCHMARK_DATA_DIR, "where the files are looked for");
    b->verbose  = bench_opt_flag(b, "--verbose", "keep mdlib's log");
    if (s->help) {
        if (s->takes_files) {
            printf("  file ...                 by default");
            for (int i = 0; i < s->num_defaults; ++i) printf(" %s", s->defaults[i]);
            printf("\n");
        }
        return false;
    }
    if (s->reps < 0 || s->reps > BENCH_MAX_RUNS) bench_error(b, "--reps %d: 1 to %d", s->reps, BENCH_MAX_RUNS);
    b->reps = s->reps ? s->reps : 5;

    bool given = false;
    for (int i = 1; i < s->argc; ++i) {
        if (s->used[i]) continue;
        if (s->argv[i][0] == '-') {
            bench_error(b, "%s: no such option, or given twice (see md_benchmark %s --help)", s->argv[i], s->name);
        } else if (!s->takes_files) {
            bench_error(b, "%s: %s takes no files", s->argv[i], s->name);
        } else {
            add_file(b, s->argv[i], true);
            given = true;
        }
    }
    s->begun = true;
    if (s->num_errors) return false;

    if (!b->verbose) {
        md_log_unregister(md_default_logger);
        md_log_register(&quiet_logger);
    }
#if MD_ENABLE_GPU
    if (s->wants_gpu) {
        s->device = md_gpu_device_create(&(md_gpu_device_desc_t){ .adapter = s->device_sel, .label = "md_benchmark" });
        if (s->device) b->gpu = md_gpu_stream_default(s->device, MD_GPU_STREAM_COMPUTE);
        else if (s->device_sel) bench_error(b, "--device %s: %s (see md_benchmark devices)", s->device_sel, md_gpu_last_error());
    }
#endif
    print_header(b);
    if (!given) for (int i = 0; i < s->num_defaults; ++i) add_file(b, s->defaults[i], false);
    b->files     = s->files;
    b->num_files = (int)md_array_size(s->files);
    printf("\n");
    return s->num_errors == 0;
}

static void pool_free(bench_pool_t* pool);

int bench_run(const char* name, void (*fn)(bench_t*), int argc, char** argv) {
    static bench_state_t state;
    bench_state_t* s = &state;
    bench_t b = { .state = s, .arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1)) };
    s->name = name;
    s->argc = argc;
    s->argv = argv;
    s->used = md_alloc(b.arena, sizeof(bool) * (size_t)argc);
    md_memset(s->used, 0, sizeof(bool) * (size_t)argc);
    md_os_sys_info_t info = {0};
    md_os_sys_info_query(&info);
    b.num_cores = MD_MAX(info.num_virtual_cores, 1);
    for (int i = 1; i < argc; ++i) s->help |= !strcmp(argv[i], "--help") || !strcmp(argv[i], "-h");

    fn(&b);

    if (!s->help && !s->num_errors && !s->num_times) {
        bench_error(&b, "nothing was timed");
        if (s->only && md_array_size(s->cases)) {
            fprintf(stderr, "--only %s: the cases are", s->only);
            for (size_t i = 0; i < md_array_size(s->cases); ++i) fprintf(stderr, "%s %s", i ? "," : "", s->cases[i]);
            fprintf(stderr, "\n");
        }
    }
    pool_free(&s->pool);
#if MD_ENABLE_GPU
    if (s->device) md_gpu_device_destroy(s->device);
#endif
    md_arena_allocator_destroy(b.arena);
    return s->num_errors ? 1 : 0;
}

// ---------------------------------------------------------------------------
// Times
// ---------------------------------------------------------------------------

double bench_ms_since(int64_t tick) {
    return md_tick_to_milliseconds(md_tick_now() - tick);
}

void bench_add(bench_t* b, bench_times_t* t, double ms) {
    MD_ASSERT(t->num < BENCH_MAX_RUNS);
    t->ms[t->num++] = ms;
    b->state->num_times += 1;
}

static int compare_f64(const void* pa, const void* pb) {
    const double a = *(const double*)pa, b = *(const double*)pb;
    return (a > b) - (a < b);
}

double bench_best(const bench_times_t* t) {
    double best = t->num ? t->ms[0] : 0.0;
    for (int i = 1; i < t->num; ++i) best = MD_MIN(best, t->ms[i]);
    return best;
}

double bench_median(const bench_times_t* t) {
    if (!t->num) return 0.0;
    static double v[BENCH_MAX_RUNS];
    md_memcpy(v, t->ms, sizeof(double) * (size_t)t->num);
    qsort(v, (size_t)t->num, sizeof(double), compare_f64);
    return t->num % 2 ? v[t->num / 2] : 0.5 * (v[t->num / 2 - 1] + v[t->num / 2]);
}

double bench_quantile(const bench_times_t* t, double q) {
    if (!t->num) return 0.0;
    static double v[BENCH_MAX_RUNS];
    md_memcpy(v, t->ms, sizeof(double) * (size_t)t->num);
    qsort(v, (size_t)t->num, sizeof(double), compare_f64);
    const int i = (int)ceil(q * t->num) - 1;
    return v[MD_CLAMP(i, 0, t->num - 1)];
}

const void* volatile bench_kept;
void bench_keep(const void* p) {
    bench_kept = p;
}

bool bench_want(bench_t* b, const char* name) {
    bench_state_t* s = b->state;
    bool known = false;
    for (size_t i = 0; i < md_array_size(s->cases); ++i) known |= !strcmp(s->cases[i], name);
    if (!known) md_array_push(s->cases, md_alloc_printf(b->arena, "%s", name).ptr, b->arena);
    if (!s->only) return true;
    md_str_t rest = md_str_from_cstr(s->only), part;
    while (md_parse_next_token_delim(&part, &rest, ',')) {
        if (!md_str_empty(part) && md_str_contains_str(md_str_from_cstr(name), part)) return true;
    }
    return false;
}

static void format_ms(char buf[32], double ms) {
    if      (ms < 1.0e-3) snprintf(buf, 32, "%.1f ns", ms * 1.0e6);
    else if (ms < 1.0)    snprintf(buf, 32, "%.2f us", ms * 1.0e3);
    else if (ms < 1.0e3)  snprintf(buf, 32, "%.2f ms", ms);
    else                  snprintf(buf, 32, "%.2f s",  ms * 1.0e-3);
}

static void print_row(bench_state_t* s, const char* name, size_t bytes) {
    if (!s->heading) {
        s->heading = true;
        printf("  %-28s %12s %12s %6s %10s\n", "case", "best", "median", "runs", "MB/s");
    }
    const double best = bench_best(&s->times), median = bench_median(&s->times);
    char bs[32], ms[32], rate[32] = "";
    format_ms(bs, best);
    format_ms(ms, median);
    if (bytes) snprintf(rate, sizeof(rate), "%.0f", (double)bytes / (best * 1.0e3));
    printf("  %-28s %12s %12s %6d %10s", name, bs, ms, s->times.num, rate);
    if (median < 1.0e-3) printf("  under 1 us: too short to time, let a run do more");
    if (s->first_ms > 10.0 * median && s->first_ms > 1.0) {
        format_ms(ms, s->first_ms);
        printf("  the untimed first run: %s", ms);
    }
    printf("\n");
    fflush(stdout);
}

bool bench_next(bench_t* b, const char* name, size_t bytes) {
    bench_state_t* s = b->state;
    MD_ASSERT(s->begun);
    if (s->running && strcmp(s->running, name) != 0) {
        bench_error(b, "%s: its loop was left before bench_next ended it", s->running);
        s->running = NULL;
    }
    if (!s->running) {
        if (!bench_want(b, name)) return false;
        s->running       = name;
        s->run           = -1;
        s->errors_before = s->num_errors;
        s->total_ms      = 0.0;
        s->times.num     = 0;
        s->timed         = false;
        return true;
    }
    if (s->num_errors == s->errors_before && !s->timed) bench_error(b, "%s: a run without bench_start and bench_stop", name);
    if (s->num_errors != s->errors_before) {
        printf("  %-28s failed\n", name);
        s->running = NULL;
        return false;
    }
    s->timed = false;
    s->run += 1;
    const int num = s->times.num;
    if (s->reps ? num < s->reps : (num < 5 || (s->total_ms < 200.0 && num < BENCH_MAX_RUNS))) return true;
    print_row(s, name, bytes);
    s->running = NULL;
    return false;
}

void bench_start(bench_t* b) {
    b->state->t0 = md_tick_now();
}

void bench_stop(bench_t* b) {
    const md_tick_t t1 = md_tick_now();
    bench_state_t* s = b->state;
    const double ms = md_tick_to_milliseconds(t1 - s->t0);
    s->timed = true;
    if (s->run < 0) {
        s->first_ms = ms;
    } else {
        bench_add(b, &s->times, ms);
        s->total_ms += ms;
    }
}

// ---------------------------------------------------------------------------
// Threads
// ---------------------------------------------------------------------------

static void pool_run(bench_pool_t* pool, uint32_t thread_idx) {
    const uint64_t num_pieces = ((uint64_t)pool->count + pool->grain - 1) / pool->grain;
    for (;;) {
        const uint64_t p = md_atomic_fetch_add64(&pool->next, 1);
        if (p >= num_pieces) break;
        const uint32_t beg = (uint32_t)(p * pool->grain);
        const uint32_t end = (uint32_t)MD_MIN((p + 1) * pool->grain, (uint64_t)pool->count);
        pool->body(pool->arg, beg, end, thread_idx);
    }
}

static void pool_worker(void* data) {
    const bench_worker_t* w = (const bench_worker_t*)data;
    bench_pool_t* pool = w->pool;
    for (;;) {
        md_semaphore_aquire(&pool->start[w->idx]);
        if (pool->quit) break;
        pool_run(pool, w->idx + 1);
        md_semaphore_release(&pool->done);
    }
}

static bool pool_for(void* user, uint32_t count, uint32_t grain, md_range_fn body, void* arg) {
    bench_pool_t* pool = (bench_pool_t*)user;
    if (count == 0) return true;
    pool->count = count;
    pool->grain = grain ? grain : 1;
    pool->body  = body;
    pool->arg   = arg;
    pool->next  = 0;
    // As many workers as there are pieces beyond the calling thread's
    const uint64_t num_pieces = ((uint64_t)count + pool->grain - 1) / pool->grain;
    const uint32_t woken = (uint32_t)MD_MIN((uint64_t)pool->num_workers, num_pieces - 1);
    for (uint32_t i = 0; i < woken; ++i) md_semaphore_release(&pool->start[i]);
    pool_run(pool, 0);
    for (uint32_t i = 0; i < woken; ++i) md_semaphore_aquire(&pool->done);
    return true;
}

static void pool_free(bench_pool_t* pool) {
    if (!pool->num_workers) return;
    pool->quit = 1;
    for (uint32_t i = 0; i < pool->num_workers; ++i) md_semaphore_release(&pool->start[i]);
    for (uint32_t i = 0; i < pool->num_workers; ++i) {
        md_thread_join(pool->thread[i]);
        md_semaphore_destroy(&pool->start[i]);
    }
    md_semaphore_destroy(&pool->done);
    md_memset(pool, 0, sizeof(*pool));
}

const md_executor_t* bench_executor(bench_t* b, int num_threads) {
    bench_pool_t* pool = &b->state->pool;
    const uint32_t num_workers = (uint32_t)MD_CLAMP(num_threads, 1, BENCH_MAX_THREADS) - 1;
    if (num_workers != pool->num_workers) {
        pool_free(pool);
        if (num_workers) {
            pool->num_workers = num_workers;
            pool->ex = (md_executor_t){ .parallel_for = pool_for, .user = pool, .num_threads = num_workers + 1 };
            md_semaphore_init(&pool->done, 0);
            for (uint32_t i = 0; i < num_workers; ++i) {
                md_semaphore_init(&pool->start[i], 0);
                b->state->workers[i] = (bench_worker_t){ pool, i };
                pool->thread[i] = md_thread_create(pool_worker, &b->state->workers[i]);
            }
        }
    }
    return num_workers ? &pool->ex : NULL;
}

uint64_t bench_page_faults(void) {
#if MD_PLATFORM_WINDOWS
    PROCESS_MEMORY_COUNTERS pmc = { .cb = sizeof(pmc) };
    return GetProcessMemoryInfo(GetCurrentProcess(), &pmc, sizeof(pmc)) ? (uint64_t)pmc.PageFaultCount : 0;
#else
    struct rusage ru;
    return getrusage(RUSAGE_SELF, &ru) == 0 ? (uint64_t)(ru.ru_minflt + ru.ru_majflt) : 0;
#endif
}

// ---------------------------------------------------------------------------
// Results and files
// ---------------------------------------------------------------------------

uint64_t bench_hash(uint64_t h, const void* p, size_t num_bytes) {
    const uint8_t* c = (const uint8_t*)p;
    for (size_t i = 0; i < num_bytes; ++i) { h ^= c[i]; h *= 1099511628211ull; }
    return h;
}

bool bench_load_system(md_system_t* sys, md_system_state_t* state, md_str_t path, const md_executor_t* ex) {
    const md_io_format_info_t* f = md_io_format_info(md_io_format_from_file(path));
    return f->system_init && f->system_init(sys, state, path, &(md_load_desc_t){ .executor = ex });
}
