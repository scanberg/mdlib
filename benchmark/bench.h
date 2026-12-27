#pragma once

// What the benchmarks of md_benchmark are written with: options, timing, files, threads, the GPU.
//
// A benchmark is a function in a bench_*.c, listed in benchmark.c:
//
//   void bench_example(bench_t* b) {
//       const int n = bench_opt_int(b, "--count", 1000, "numbers to sort");     // the options it has
//       if (!bench_begin(b)) return;                                            // --help, a mistake, or the header
//
//       while (bench_next(b, "sort", 0)) {                                      // a case: run until its time is known
//           shuffle(x, n);                                                      // not timed
//           bench_start(b);
//           sort(x, n);
//           bench_stop(b);
//       }
//   }
//
// A run must do the same work every time: what it changes is put back before bench_start. A case whose first, untimed
// run took far longer than the others says so in its row, which is how one that finds its work already done shows.
//
// A benchmark that times several things in one run, or prints a table of its own, keeps a bench_times_t for each and
// adds to them with bench_add, over one untimed run and then b->reps.
//
// A run of md_benchmark in which no time was taken is an error, never a result.

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include <core/md_common.h>
#include <core/md_executor.h>
#include <core/md_gpu.h>
#include <core/md_str.h>

struct md_allocator_i;
struct md_system_t;
struct md_system_state_t;

#define BENCH_MAX_RUNS    1000
#define BENCH_MAX_THREADS 64

typedef struct bench_file_t {
    const char* name;       // as given, or as the benchmark names it
    md_str_t    path;       // where it was found (zero terminated)
} bench_file_t;

typedef struct bench_t {
    int                    reps;            // timed runs, for a table: --reps, or 5
    int                    num_cores;       // logical cores
    bool                   verbose;         // --verbose: mdlib's log is on
    const bench_file_t*    files;           // the files to run (bench_opt_files), all of which exist
    int                    num_files;
    md_gpu_stream_t        gpu;             // the GPU's compute stream (bench_opt_gpu), NULL where there is none
    struct md_allocator_i* arena;           // freed when the benchmark is done
    struct bench_state_t*  state;           // bench.c's
} bench_t;

// ### OPTIONS ###
// Each reads its option from the command line, or gives def. All of them before bench_begin, which rejects what none
// of them asked for. With --help each prints its line instead.
double      bench_opt_f64 (bench_t* b, const char* name, double def, const char* help);
int         bench_opt_int (bench_t* b, const char* name, int def, const char* help);
const char* bench_opt_str (bench_t* b, const char* name, const char* def, const char* help);
bool        bench_opt_flag(bench_t* b, const char* name, const char* help);

// Comma separated numbers, at most cap: values holds the num defaults, and gets those given. Returns how many.
int         bench_opt_list(bench_t* b, const char* name, double* values, int num, int cap, const char* help);

// --threads: the thread counts to run with, by default 1, 2, 4, ... and every logical core. Returns how many.
int         bench_opt_threads(bench_t* b, int counts[BENCH_MAX_THREADS]);

// The benchmark takes files: those given, or the num defaults. One that does not exist as it is named is looked for in
// the data directory, and in its folder ("" or "vlx/"). A default that is not there is skipped, a given one is an error.
void        bench_opt_files(bench_t* b, const char* folder, const char* const* defaults, int num);

// The path of a file of the data directory (--data), for a benchmark that runs on that file and no other
md_str_t    bench_data(bench_t* b, const char* name);

// The benchmark uses the GPU: --device chooses it. b->gpu is NULL after bench_begin where there is none.
void        bench_opt_gpu(bench_t* b);

// Ends the options and prints the header: what is run, from which source, on what. False when there is nothing to run
// (--help, or a mistake on the command line, which it has printed).
bool        bench_begin(bench_t* b);

// ### CASES ###
// Whether --only asks for the case (its name contains one of --only's, or there is no --only). bench_next asks itself;
// for a case whose setup is worth skipping.
bool        bench_want(bench_t* b, const char* name);

// The condition of a case's loop, which only it ends (bench_error to give up, not break). The first run is not timed; then --reps runs, or without it at least 5 and as many as
// take 0.2 s. After the last it prints the case's row: best, median and, with bytes (of a run), the rate.
bool        bench_next (bench_t* b, const char* name, size_t bytes);
void        bench_start(bench_t* b);
void        bench_stop (bench_t* b);

// Prints an error, which makes md_benchmark's exit code 1. Within a case it ends the case, at the next bench_next.
void        bench_error(bench_t* b, const char* fmt, ...) MD_PRINTF_FORMAT(2, 3);

// Keeps the compiler from leaving out the work whose result p points to
void        bench_keep(const void* p);

// ### TIMES ###
// The runs of one thing, for a benchmark with a loop and a table of its own
typedef struct bench_times_t {
    int    num;
    double ms[BENCH_MAX_RUNS];
} bench_times_t;

void   bench_add(bench_t* b, bench_times_t* t, double ms);
double bench_best(const bench_times_t* t);
double bench_median(const bench_times_t* t);
double bench_quantile(const bench_times_t* t, double q);     // the time a share q of the runs were at most
double bench_ms_since(int64_t tick);            // of md_tick_now

// ### MACHINE ###
// num_threads threads as an executor, kept from one loop to the next as an application's are; NULL for 1. Good until it
// is asked for another number of them.
const md_executor_t* bench_executor(bench_t* b, int num_threads);

uint64_t bench_page_faults(void);               // of the process so far, soft and hard

// ### RESULTS ###
// FNV-1a: what a run gave as one number, to compare thread counts, builds and machines by
#define BENCH_HASH 1469598103934665603ull
uint64_t bench_hash(uint64_t h, const void* p, size_t num_bytes);

// Loads any structure file mdlib reads (md_io.h)
bool bench_load_system(struct md_system_t* sys, struct md_system_state_t* state, md_str_t path, const md_executor_t* ex);

// Runs one: benchmark.c's. argv[0] is not read. Returns the exit code.
int bench_run(const char* name, void (*fn)(bench_t*), int argc, char** argv);
