#include <core/md_log.h>
#include <core/md_format.h>
#include <core/md_common.h>
#include <core/md_compiler.h>
#include <core/md_platform.h>
#include <core/md_os.h>
#include <core/md_hash.h>

#if MD_PLATFORM_WINDOWS
#ifndef NOMINMAX
#define NOMINMAX
#endif

#ifndef VC_EXTRALEAN
#define VC_EXTRALEAN
#endif

#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif

#include <Windows.h>
#include <debugapi.h>
#else
#include <unistd.h>
#endif

#include <stdint.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdarg.h>
#include <string.h>
#include <time.h>

#define MAX_LOGGERS 64

// Colors are escape sequences, which are for a terminal: what is written to a file or to another program has none
static bool stderr_takes_colors(void) {
#if MD_PLATFORM_WINDOWS
    // The console takes them since Windows 10, once it is told to
    const HANDLE console = GetStdHandle(STD_ERROR_HANDLE);
    DWORD mode = 0;
    return GetConsoleMode(console, &mode) && SetConsoleMode(console, mode | ENABLE_VIRTUAL_TERMINAL_PROCESSING);
#else
    return isatty(STDERR_FILENO) != 0;
#endif
}

static uint64_t prev_hash = 0;
static md_tick_t prev_time = 0;

static void _log(md_logger_o* inst, md_log_type_t log_type, const char* msg) {
    (void)inst;

    // Prevent spamming the logger with the same message by comparing its hash
    const md_tick_t t = md_tick_now();
    const uint64_t hash = md_hash64(msg, strlen(msg), 0);

    if (md_tick_to_seconds(t - prev_time) < 1.0 && hash == prev_hash) {
        return;
    }
    prev_hash = hash;
    prev_time = t;

    time_t now = time(0);
    struct tm tstruct;
    tstruct = *localtime(&now);

    char time_buf[64];
    time_buf[strftime(time_buf, sizeof(time_buf), "%T", &tstruct)] = '\0';

    const char* label = "";
    const char* color = "";
    switch (log_type) {
    case MD_LOG_TYPE_INFO:  label = "[info]:  "; color = "\x1b[92m"; break;    // Green
    case MD_LOG_TYPE_DEBUG: label = "[debug]: "; color = "\x1b[95m"; break;    // Magenta
    case MD_LOG_TYPE_ERROR: label = "[error]: "; color = "\x1b[91m"; break;    // Red
    default:
        MD_ASSERT(false);
        break;
    }
    static int colors = -1;
    if (colors == -1) colors = stderr_takes_colors();

    // A line at a time, so that those of several threads do not end up in each other
    fprintf(stderr, "[%s]%s%s%s%s\n", time_buf, colors ? color : "", label, colors ? "\x1b[0m" : "", msg);

#if MD_COMPILER_MSVC
    OutputDebugString(msg);
    OutputDebugString("\n");
#endif
}

static struct md_logger_i _default_logger = {
    NULL,
    _log
};

static int num_loggers = 1;
static md_logger_i* loggers[MAX_LOGGERS] = {&_default_logger};
md_logger_i* md_default_logger = &_default_logger;

void md_log_register(const md_logger_i* logger) {
    if (num_loggers < MAX_LOGGERS) {
        loggers[num_loggers++] = (md_logger_i*)logger; // push back
        return;
    }
    MD_LOG_ERROR("Failed to add logger, maximum capacity reached. (%d)", MAX_LOGGERS);
}

void md_log_unregister(const md_logger_i* logger) {
    for (int i = 0; i < num_loggers; ++i) {
        if (loggers[i] == logger) {
            loggers[i] = loggers[--num_loggers]; // swap and pop back
            return;
        }
    }
    MD_LOG_ERROR("Failed to remove logger, logger was not registered.");
}

int md_log(md_log_type_t log_type, const char* msg) {
    for (int i = 0; i < num_loggers; ++i) {
        loggers[i]->log(loggers[i]->inst, log_type, msg);
    }
    return (int)strlen(msg);
}

int md_logf(md_log_type_t log_type, const char* format, ...) {
    char buf[1024];

    va_list args;
    va_start(args, format);
    int res = md_vsnprintf(buf, sizeof(buf), format, args);
    va_end(args);

    for (int i = 0; i < num_loggers; ++i) {
        loggers[i]->log(loggers[i]->inst, log_type, buf);
    }

    return res;
}
